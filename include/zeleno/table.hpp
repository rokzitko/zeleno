// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once

#include "common.hpp"
#include <charconv>
#include <fstream>
#include <locale>
#include <sstream>
#include <string>
#include <tuple>
#include <type_traits>

namespace zeleno {
namespace detail {

template<class T>
bool numeric_field(const std::string &token, T &value) {
  if constexpr (std::is_floating_point_v<T> && requires { std::from_chars(token.data(),token.data(),value); }) {
    // Floating stream extraction on libc++ can signal failure for a
    // representable subnormal. from_chars also distinguishes underflow to zero.
    const char *first = token.data(), *last = first+token.size();
    if (first != last && *first == '+') {
      if (++first == last || *first == '-') return false;
    }
    const auto result = std::from_chars(first,last,value);
    return result.ec == std::errc{} && result.ptr == last && std::isfinite(value);
  } else {
    std::istringstream field(token);
    field.imbue(std::locale::classic());
    if constexpr (std::is_unsigned_v<T>) if (token.front() == '-') return false;
    value = T{};
    field >> value;
    if (!field.eof() || !std::isfinite(value)) return false;
    if constexpr (std::is_floating_point_v<T>) {
      // Older libc++ stores the converted subnormal but sets failbit.
      if (std::fpclassify(value) == FP_SUBNORMAL) return true;
      if (value == 0 && token.find_first_of("123456789") < token.find_first_of("Ee")) return false;
    }
    return !field.fail();
  }
}

// One tuple per nonempty line. An extraction from the file stream directly
// would silently borrow a missing field from the following measurement.
template<class... Columns>
inline std::vector<std::tuple<Columns...>> table_rows(std::istream &input, const std::string &path, size_t number) {
  static_assert(sizeof...(Columns) && (std::is_arithmetic_v<Columns> && ...));
  std::vector<std::tuple<Columns...>> rows;
  std::string line;
  while (std::getline(input,line)) {
    ++number;
    std::istringstream fields(line.substr(0,line.find('#')));
    fields.imbue(std::locale::classic());
    if ((fields >> std::ws).eof()) continue;
    const auto error = [&] {
      return std::invalid_argument(path+":"+std::to_string(number)+": expected "+
                                   std::to_string(sizeof...(Columns))+" finite numeric fields of the specified types");
    };
    auto read = [&](auto &value) {
      std::string token;
      if (!(fields >> token) || !numeric_field(token,value)) throw error();
    };
    std::apply([&](auto &...v) { (read(v),...); },rows.emplace_back());
    std::string extra;
    if (fields >> extra) throw error();
  }
  if (input.bad()) throw std::runtime_error(path+": reading table failed");
  if (rows.empty()) throw std::invalid_argument(path+": empty table");
  return rows;
}
} // namespace detail

template<class... Columns>
inline std::vector<std::tuple<Columns...>> read_table(const std::string &path) {
  std::ifstream input(path);
  if (!input) throw std::runtime_error(path+": cannot open table");
  return detail::table_rows<Columns...>(input,path,0);
}

} // namespace zeleno
