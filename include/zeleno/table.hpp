// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once

#include "common.hpp"
#include <fstream>
#include <locale>
#include <sstream>
#include <string>
#include <tuple>
#include <type_traits>

namespace zeleno {
namespace detail {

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
      if (!(fields >> token)) throw error();
      std::istringstream field(token);
      field.imbue(std::locale::classic());
      if ((std::is_unsigned_v<std::decay_t<decltype(value)>> && token.front() == '-') ||
          !(field >> value) || !field.eof() || !std::isfinite(value)) throw error();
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
