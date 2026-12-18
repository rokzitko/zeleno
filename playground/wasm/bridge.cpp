// SPDX-License-Identifier: GPL-3.0-or-later
// Narrow scalar interface. Each worker owns a small, independent scratchpad.
#include <emscripten/emscripten.h>
#include <zeleno/causality.hpp>
#include <zeleno/spectrum_io.hpp>
#include <zeleno/gf.hpp>
#include <map>
#include <sstream>

namespace {
using namespace zeleno;
std::map<int, Spectrum> spectra;
std::string message, output, notice;
Complex last;

template<typename F>
int checked_call(F fn) {
  try { fn(); return 1; }
  catch (const std::exception& e) { message = e.what(); return 0; }
}
}

extern "C" {
EMSCRIPTEN_KEEPALIVE const char* error_text() { return message.c_str(); }
EMSCRIPTEN_KEEPALIVE double imaginary() { return last.imag(); }
EMSCRIPTEN_KEEPALIVE const char* warning_text() { return notice.c_str(); }
EMSCRIPTEN_KEEPALIVE void clear_spectra() {
  spectra.clear();
  notice.clear();
  warning_handler = [](const std::string &text) { if (notice.empty()) notice = text; };
}
EMSCRIPTEN_KEEPALIVE int put(int id, const char* data) {
  return checked_call([&] {
    std::istringstream input(data);
    spectra.insert_or_assign(id, read_spectrum(input));
  });
}
EMSCRIPTEN_KEEPALIVE int scale(int id, double value) {
  return checked_call([&] { spectra.at(id) = spectra.at(id) * value; });
}
EMSCRIPTEN_KEEPALIVE int impurity(int id, int bath, int self, double level) {
  return checked_call([&] {
    const auto s = (spectra.at(bath) + spectra.at(self)).merge_poles();
    const auto g = (GF::frequency() - level - GF(s)).inverse();
    // Keep bound states separate; very sharp continua may need a finer
    // reconstruction than the interactive point budget allows.
    spectra.insert_or_assign(id, g.decompose_adaptive({}, 2.e-7, 2.e-4, 4096).spectrum());
  });
}
EMSCRIPTEN_KEEPALIVE const char* dump(int id) {
  if (!checked_call([&] {
    std::ostringstream stream;
    write_spectrum(stream, spectra.at(id));
    output = stream.str();
  })) return nullptr;
  return output.c_str();
}
EMSCRIPTEN_KEEPALIVE double sample(int id, int op, double x, double y) {
  if (!checked_call([&] {
    const auto &s = spectra.at(id);
    switch (op) {
      case 0: last = s(Complex{x,y}); break;
      case 1: last = s.continuum(x); break;
      case 2: last = s.moment(static_cast<unsigned>(x)); break;
      case 3: last = s.occupation(1./x,1.e-9); break;
      case 4: last = s.imaginary_time(x,y,1.e-9); break;
      case 5: last = s.weight(x,y); break;
      case 6: last = s.integrate([&](double e) {
        return Complex(-std::sin(x*e),-std::cos(x*e));
      },{},1.e-8); break;
      default: throw std::invalid_argument("Unknown numerical operation");
    }
  })) last = {NAN,NAN};
  return last.real();
}
EMSCRIPTEN_KEEPALIVE double pick(const char* table) {
  double result = NAN;
  checked_call([&] {
    std::istringstream input(table);
    std::vector<Complex> points, values;
    double w, re, im;
    while (input >> w >> re >> im) {
      points.emplace_back(0,w);
      values.emplace_back(re,im);
    }
    const auto test = check_causality(points,values,{},1.e-10);
    result = test.value.value();
    last = {result,static_cast<double>(test.status)};
  });
  return result;
}
}
