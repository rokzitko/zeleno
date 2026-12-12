// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once

#include "fourier.hpp"
#include <utility>

namespace zeleno {

enum class TimeWindow { rectangular, hann };

// A one-sided (R or A) or symmetric trace with an explicit knot at s=0.
class RelativeTime {
  std::vector<double> lag_;
  std::vector<Complex> values_;

public:
  RelativeTime(std::vector<double> lag, std::vector<Complex> values)
      : lag_(std::move(lag)), values_(std::move(values)) {
    detail::check_table(lag_,values_);
    detail::require(std::binary_search(lag_.begin(),lag_.end(),0.) &&
                    (lag_.front() == 0 || lag_.back() == 0 || lag_.front() == -lag_.back()),
                    "Expected a zero lag and a one-sided or symmetric window");
  }

  const auto &lag() const { return lag_; }
  const auto &values() const { return values_; }
  double max_lag() const { return std::max(-lag_.front(),lag_.back()); }
  double box_spacing() const { return detail::checked(2*pi/(lag_.back()-lag_.front())).real(); }

  RelativeTime truncated(double cutoff) const {
    detail::require(cutoff > 0 && cutoff <= max_lag(), "Invalid relative-time cutoff");
    const auto first = std::lower_bound(lag_.begin(),lag_.end(),-cutoff);
    const auto last = std::upper_bound(first,lag_.end(),cutoff);
    std::vector<double> lag;
    std::vector<Complex> values;
    auto endpoint = [&](auto right, double s) {
      const size_t j = right-lag_.begin();
      const double u = (s-lag_[j-1])/(lag_[j]-lag_[j-1]);
      lag.push_back(s);
      values.push_back((1-u)*values_[j-1]+u*values_[j]);
    };
    if (first != lag_.begin() && *first > -cutoff) endpoint(first,-cutoff);
    for (auto it = first; it != last; ++it) {
      lag.push_back(*it);
      values.push_back(values_[it-lag_.begin()]);
    }
    if (last != lag_.end() && lag.back() < cutoff) endpoint(last,cutoff);
    return RelativeTime(std::move(lag),std::move(values));
  }

  Complex transform(double omega, TimeWindow window = TimeWindow::rectangular) const {
    auto box = [&](double w) { return detail::fourier_sum(lag_,values_,w,0.); };
    if (window == TimeWindow::rectangular) return box(omega);
    // Apply (1+cos(pi*s/L))/2 to the interpolant, not just the samples.
    const double shift = pi/max_lag();
    detail::Sum sum;
    sum += .5*box(omega);
    sum += .25*box(omega-shift);
    sum += .25*box(omega+shift);
    return sum.value();
  }
};

namespace detail {
// Intersect t1+t2=2*center with the time mesh. Split each rectangle on
// its increasing diagonal: the causal boundary is then a mesh edge and
// stationary samples on a uniform grid interpolate linearly in lag.
template<class Sample>
RelativeTime center_trace(std::span<const double> times, double center, Sample sample,
                          bool positive, bool negative) {
  require(center > times.front() && center < times.back(), "Center must be inside the time interval");
  const double limit = std::min(center-times.front(),times.back()-center);
  size_t i = std::upper_bound(times.begin(),times.end(),center)-times.begin()-1;
  size_t j = std::lower_bound(times.begin(),times.end(),center)-times.begin()-1;
  std::vector<double> lag;
  std::vector<Complex> forward, backward;
  auto append = [&](double x) {
    const double u = std::clamp((x-(times[i]-center))/(times[i+1]-times[i]),0.,1.);
    const double v = std::clamp((-x-(times[j]-center))/(times[j+1]-times[j]),0.,1.);
    auto interpolate = [&](bool transpose) {
      auto at = [&](size_t a, size_t b) { return transpose ? sample(b,a) : sample(a,b); };
      Sum value;
      value += (1-std::max(u,v))*at(i,j);
      value += std::min(u,v)*at(i+1,j+1);
      if (u > v) value += (u-v)*at(i+1,j);
      if (v > u) value += (v-u)*at(i,j+1);
      return value.value();
    };
    lag.push_back(2*x);
    if (positive) forward.push_back(interpolate(false));
    if (negative) backward.push_back(interpolate(true));
  };
  append(0.);
  double x = 0.;
  while (x < limit) {
    const double right = times[i+1]-center, bottom = center-times[j];
    const double next = std::min(right,bottom);
    const double h = times[i+1]-times[i], k = times[j+1]-times[j];
    const double fraction = h > k ? 1/(1+k/h) : (h/k)/(1+h/k);
    const double diagonal = std::lerp(times[i]-center,bottom,fraction);
    if (diagonal > x && diagonal < next) append(diagonal);
    if (next > x) append(next);
    x = next;
    if (x == limit) break;
    if (right == x) ++i;
    if (bottom == x) --j;
  }
  if (!negative) return RelativeTime(std::move(lag),std::move(forward));
  std::vector<double> grid;
  for (auto it = lag.rbegin(); it != lag.rend(); ++it) grid.push_back(-*it);
  std::reverse(backward.begin(),backward.end());
  if (positive) {
    grid.insert(grid.end(),lag.begin()+1,lag.end());
    backward.insert(backward.end(),forward.begin()+1,forward.end());
  }
  return RelativeTime(std::move(grid),std::move(backward));
}
} // namespace detail

enum class Component { lesser, greater, keldysh, retarded, advanced };

// Full square tables in (t1,t2) order. No exchange symmetry is imposed.
class Keldysh {
  std::vector<double> times_;
  std::vector<std::vector<Complex>> lesser_, greater_;
  Statistics statistics_;

public:
  Keldysh(std::vector<double> times, std::vector<std::vector<Complex>> lesser,
          std::vector<std::vector<Complex>> greater, Statistics statistics = Statistics::fermion)
      : times_(std::move(times)), lesser_(std::move(lesser)), greater_(std::move(greater)), statistics_(statistics) {
    detail::check_grid(times_);
    for (const auto *table : {&lesser_,&greater_}) {
      detail::require(table->size() == times_.size(), "Expected one row per time");
      for (const auto &row : *table) {
        detail::require(row.size() == times_.size(), "Expected square two-time data");
        for (auto v : row) detail::require(detail::finite(v), "Nonfinite two-time data");
      }
    }
  }

  const auto &times() const { return times_; }
  Statistics statistics() const { return statistics_; }

  Complex operator()(Component component, size_t i, size_t j) const {
    if (i >= times_.size() || j >= times_.size()) throw std::out_of_range("Time index outside mesh");
    const Complex l = lesser_[i][j], g = greater_[i][j];
    switch (component) {
      case Component::lesser: return l;
      case Component::greater: return g;
      case Component::keldysh: return detail::checked(g+l);
      case Component::retarded: return i < j ? Complex{} : detail::checked(g-l);
      case Component::advanced: return i > j ? Complex{} : detail::checked(l-g);
    }
    throw std::invalid_argument("Unknown two-time component");
  }

  Complex occupation(size_t i) const {
    return Complex(0,statistics_ == Statistics::fermion ? -1 : 1)*(*this)(Component::lesser,i,i);
  }

  RelativeTime wigner_trace(Component component, double center) const {
    return detail::center_trace(times_,center,[&](size_t i, size_t j) { return (*this)(component,i,j); },
                                component != Component::advanced,component != Component::retarded);
  }
};

} // namespace zeleno
