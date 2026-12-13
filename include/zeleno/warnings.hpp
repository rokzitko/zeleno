// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <iostream>
#include <limits>
#include <span>
#include <sstream>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace zeleno {

// Replace with a thread-safe callback, or store nullptr to suppress warnings.
inline std::atomic<void (*)(const std::string &)> warning_handler{
    [](const std::string &message) { std::cerr << "Zeleno: " << message << '\n'; }};

namespace detail {
inline constexpr double resolution = 64*std::numeric_limits<double>::epsilon();
inline constexpr size_t no_index = std::numeric_limits<size_t>::max();

struct Notice {
  std::string_view category;
  double severity;
  std::string message;
  size_t count = 1, index = no_index;
};

// Nested operations and parallel workers collect notices. Only the caller
// dispatches them, explicitly, so a warning promoted to an error can throw.
class WarningBatch {
  static inline thread_local WarningBatch *active = nullptr;
  WarningBatch *parent = active;
  std::vector<Notice> notices;

public:
  size_t index = no_index;
  WarningBatch() { active = this; }
  WarningBatch(const WarningBatch &) = delete;
  ~WarningBatch() { active = parent; }

  static void add(Notice n) {
    if (!active) {
      if (auto handler = warning_handler.load()) {
        std::ostringstream text;
        text << n.category << ": ";
        if (n.count > 1) text << n.count << " affected; worst ";
        if (n.index != no_index) text << "index " << n.index << ", ";
        text << n.message;
        handler(text.str());
      }
      return;
    }
    if (n.index == no_index) n.index = active->index;
    for (auto &old : active->notices) if (old.category == n.category) {
      // Several weighted transforms or matrix entries can probe the same
      // input mesh at the same frequency.
      if (n.index == no_index && old.index == no_index && n.message == old.message) return;
      n.count += old.count;
      if (n.severity > old.severity || (n.severity == old.severity && n.index < old.index))
        old = std::move(n);
      else old.count = n.count;
      return;
    }
    active->notices.push_back(std::move(n));
  }

  std::vector<Notice> take() {
    active = parent;
    return std::move(notices);
  }
  void flush() {
    for (auto &n : take()) add(std::move(n));
  }
};

template<class... Args>
void warn(std::string_view category, double severity, const Args &...args) {
  std::ostringstream text;
  text.precision(17);
  (text << ... << args);
  WarningBatch::add({category,severity,text.str()});
}

inline void check_spacing(std::span<const double> grid, bool time) {
  size_t count = 0, worst = 0;
  double minimum = 64;
  for (size_t j = 1; j < grid.size(); ++j) {
    const double a = grid[j-1], b = grid[j], h = b-a;
    const double magnitude = std::max(std::abs(a),std::abs(b));
    if (h > resolution*magnitude && h > 64*std::numeric_limits<double>::denorm_min()) continue;
    const double spacing = std::abs(std::nextafter(a,b)-a);
    const double steps = h/spacing;
    if (steps < 64) {
      ++count;
      if (steps < minimum) { minimum = steps; worst = j; }
    }
  }
  if (!count) return;
  std::ostringstream text;
  text.precision(17);
  text << "knots " << worst-1 << " and " << worst << " (" << grid[worst-1] << ", " << grid[worst]
       << ") are only " << minimum << " floating-point spacings apart. "
       << (time ? "Subtract a common time origin before storing samples." : "Check duplicate energies and input precision.");
  WarningBatch::add({time ? "Time mesh" : "Energy mesh",1/minimum,text.str(),count});
}

inline void check_zero_panel(double a, double b) {
  if (a < 0 && b > 0 && std::min(-a,b) < resolution*(b-a))
    warn("Energy mesh near zero",(b-a)/std::min(-a,b),"interval [",a,", ",b,
         "] is extremely asymmetric. Check whether a knot was intended at zero.");
}
} // namespace detail
} // namespace zeleno
