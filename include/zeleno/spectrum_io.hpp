// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once

#include "spectrum.hpp"
#include "table.hpp"
#include <iomanip>
#include <map>

namespace zeleno {

using SpectrumMetadata = std::map<std::string,std::string>;

// Each matrix row of the file is a complete sample, in row-major order
// independent of Eigen's internal storage. Dimension one can be a matrix.
template<class Measure>
inline void write_spectrum(std::ostream &output, const Measure &s, const SpectrumMetadata &metadata = {}) {
  constexpr bool scalar = std::is_same_v<Measure,Spectrum>;
  size_t d = 1;
  if constexpr (!scalar) d = s.dimension();
  std::ostringstream text;
  text.imbue(std::locale::classic());
  text << std::setprecision(std::numeric_limits<double>::max_digits10);
  const bool logs = std::any_of(s.bands().begin(),s.bands().end(),
                                [](const auto &b) { return b.left_log || b.right_log; });
  text << (logs ? "zeleno-spectrum-v2 " : "zeleno-spectrum-v1 ") << (scalar ? "scalar " : "matrix ") << d << ' '
       << s.bands().size() << ' ' << s.poles().size() << ' ' << metadata.size() << '\n';
  for (const auto &[key,value] : metadata)
    text << std::quoted(key) << ' ' << std::quoted(value) << '\n';
  auto row = [&](double energy, const auto &v) {
    text << energy;
    const auto entry = [&](Complex x) { text << ' ' << x.real() << ' ' << x.imag(); };
    if constexpr (scalar) entry(v);
    else for (size_t i = 0; i < d; ++i) for (size_t j = 0; j < d; ++j) entry(v(i,j));
    text << '\n';
  };
  for (const auto &b : s.bands()) {
    text << "band " << b.grid.size() << (b.interpolation == Interpolation::linear ? " linear " : " steffen ")
         << b.left_power << ' ' << b.right_power << ' ' << b.window.first << ' ' << b.window.second;
    if (logs) text << ' ' << b.left_log << ' ' << b.right_log;
    text << '\n';
    for (size_t j = 0; j < b.grid.size(); ++j) row(b.grid[j],b.density[j]);
  }
  text << "poles\n";
  for (const auto &p : s.poles()) row(p.energy,p.weight);
  if (!(output << text.view())) throw std::runtime_error("Writing spectrum failed");
}

template<class Measure>
inline void write_spectrum(const std::string &path, const Measure &s, const SpectrumMetadata &metadata = {}) {
  std::ofstream file(path);
  if (!file) throw std::runtime_error(path+": cannot write spectrum");
  write_spectrum(file,s,metadata);
  file.close();
  if (!file) throw std::runtime_error(path+": writing spectrum failed");
}

namespace detail {
struct SpectrumReader {
  std::istream &input;
  std::istringstream fields;
  explicit SpectrumReader(std::istream &in) : input(in) { fields.imbue(std::locale::classic()); }
  void line() {
    std::string text;
    require(bool(std::getline(input,text)),"Truncated spectrum");
    fields.clear();
    fields.str(std::move(text));
  }
  void end() {
    std::string extra;
    require(!(fields >> extra),"Extra field in spectrum");
  }
  std::string token() {
    std::string s;
    require(bool(fields >> s),"Missing field in spectrum");
    return s;
  }
  template<class T = double> T number() {
    T v;
    require(numeric_field(token(),v),"Invalid number in spectrum");
    return v;
  }
  Complex entry() {
    const double re = number();
    return {re,number()};
  }
};
} // namespace detail

template<class Measure = Spectrum>
inline Measure read_spectrum(std::istream &input, SpectrumMetadata *metadata = nullptr) {
  constexpr bool scalar = std::is_same_v<Measure,Spectrum>;
  using B = typename std::decay_t<decltype(std::declval<Measure>().bands())>::value_type;
  using P = typename std::decay_t<decltype(std::declval<Measure>().poles())>::value_type;
  using Value = decltype(P::weight);
  detail::SpectrumReader in(input);
  in.line();
  const auto version = in.token();
  const bool logs = version == "zeleno-spectrum-v2";
  detail::require((logs || version == "zeleno-spectrum-v1") && in.token() == (scalar ? "scalar" : "matrix"),
                  "Invalid spectrum version or measure type");
  const auto d = in.number<size_t>(), nb = in.number<size_t>(), np = in.number<size_t>(), nm = in.number<size_t>();
  in.end();
  detail::require(d && (scalar ? d == 1 : d <= size_t(std::numeric_limits<std::ptrdiff_t>::max())/d/sizeof(Complex)),
                  "Invalid spectral dimension");
  SpectrumMetadata labels;
  for (size_t i = 0; i < nm; ++i) {
    std::string key, value;
    detail::require(bool(input >> std::quoted(key) >> std::quoted(value)) && labels.emplace(key,value).second,
                    "Invalid spectrum metadata");
    in.line();
    in.end();
  }
  const auto row = [&]() -> P {
    in.line();
    const double e = in.number();
    Value value;
    if constexpr (scalar) value = in.entry();
    else {
      detail::require(d*d <= in.fields.view().size()/4,"Truncated matrix sample");
      value.resize(d,d);
      for (size_t i = 0; i < d; ++i) for (size_t j = 0; j < d; ++j) value(i,j) = in.entry();
    }
    in.end();
    return {e,std::move(value)};
  };
  std::vector<B> bands;
  std::vector<P> poles;
  for (size_t i = 0; i < nb; ++i) {
    in.line();
    detail::require(in.token() == "band","Missing band header");
    const auto n = in.number<size_t>();
    const auto method = in.token();
    detail::require(method == "linear" || (scalar && method == "steffen"),"Invalid band interpolation");
    const double p = in.number(), q = in.number();
    const Interval window{in.number(),in.number()};
    const unsigned left_log = logs ? in.number<unsigned>() : 0, right_log = logs ? in.number<unsigned>() : 0;
    in.end();
    std::vector<double> x;
    std::vector<Value> y;
    for (size_t j = 0; j < n; ++j) {
      auto v = row();
      x.push_back(v.energy);
      y.push_back(std::move(v.weight));
    }
    if constexpr (scalar)
      bands.emplace_back(std::move(x),std::move(y),p,q,method == "linear" ? Interpolation::linear : Interpolation::steffen,
                         window,left_log,right_log);
    else bands.emplace_back(std::move(x),std::move(y),p,q,window,left_log,right_log);
  }
  in.line();
  detail::require(in.token() == "poles","Missing pole header");
  in.end();
  for (size_t i = 0; i < np; ++i) poles.push_back(row());
  detail::require((input >> std::ws).eof() && !input.bad(),"Trailing data or read failure in spectrum");
  if (metadata) *metadata = std::move(labels);
  if constexpr (scalar) return Spectrum::from_bands(std::move(bands),std::move(poles));
  else return Measure::from_bands(std::move(bands),std::move(poles),d);
}

template<class Measure = Spectrum>
inline Measure read_spectrum(const std::string &path, SpectrumMetadata *metadata = nullptr) {
  std::ifstream file(path);
  if (!file) throw std::runtime_error(path+": cannot open spectrum");
  return read_spectrum<Measure>(file,metadata);
}

} // namespace zeleno
