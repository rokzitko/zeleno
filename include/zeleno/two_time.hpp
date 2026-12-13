// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once

#include "wigner.hpp"
#include "spectrum.hpp"

namespace zeleno {

// One term W exp(-i Omega t2) / (z-energy), with t2 the earlier time.
struct Transition {
  double energy;
  double omega;
  Complex weight;
};

class Quench {
  std::vector<Transition> terms_;

public:
  explicit Quench(std::vector<Transition> terms) : terms_(std::move(terms)) {
    for (const auto &term : terms_)
      detail::require(std::isfinite(term.energy) && std::isfinite(term.omega) &&
                      detail::finite(term.weight), "Nonfinite quench transition");
  }

  Spectrum at(double t2) const {
    detail::require(t2 >= 0 && std::isfinite(t2), "Expected a finite post-quench time");
    std::vector<Pole> poles;
    poles.reserve(terms_.size());
    for (auto [e,omega,w] : terms_) poles.push_back({e,w*std::polar(1.,-omega*t2)});
    return Spectrum({}, {}, std::move(poles));
  }

  Spectrum time_average() const {
    std::vector<Pole> poles;
    for (const auto &[e,omega,w] : terms_) if (omega == 0) poles.push_back({e,w});
    return Spectrum({}, {}, std::move(poles));
  }

  Complex retarded(double t1, double t2) const {
    detail::require(t1 >= 0 && t2 >= 0 && std::isfinite(t1) && std::isfinite(t2), "Invalid post-quench times");
    if (t1 < t2) return 0;
    detail::Sum sum;
    for (const auto &[e,omega,w] : terms_) sum += w*std::polar(1., -omega*t2-e*(t1-t2));
    return Complex(0,-1)*sum.value();
  }
};

// Arbitrary retarded two-time data on a common time grid. Store the causal
// triangle by columns: column j contains G^R(t_i,t_j), i=j,...,N-1.
class TwoTime {
  std::vector<double> times_;
  std::vector<std::vector<Complex>> columns_;

public:
  TwoTime(std::vector<double> times, std::vector<std::vector<Complex>> columns)
      : times_(std::move(times)), columns_(std::move(columns)) {
    detail::check_grid(times_);
    detail::require(columns_.size() == times_.size(), "Expected one column per reference time");
    for (size_t j = 0; j < times_.size(); ++j) {
      detail::require(columns_[j].size() == times_.size()-j, "Incomplete retarded triangle");
      for (Complex v : columns_[j]) detail::require(detail::finite(v), "Nonfinite two-time data");
    }
  }

  const auto &times() const { return times_; }

  Complex operator()(size_t i, size_t j) const {
    if (i >= times_.size() || j >= times_.size()) throw std::out_of_range("Time index outside mesh");
    return i < j ? Complex{} : columns_[j][i-j];
  }

  Complex transform(size_t j, double omega) const {
    detail::require(j < times_.size()-1, "Need a nonzero interval after the reference time");
    const auto t = std::span(times_).subspan(j);
    detail::check_spacing(t,true);
    return detail::fourier_sum(t,columns_[j],omega,times_[j]);
  }

  RelativeTime wigner_trace(double center) const {
    return detail::center_trace(times_,center,[&](size_t i, size_t j) { return (*this)(i,j); },true,false);
  }
};

} // namespace zeleno
