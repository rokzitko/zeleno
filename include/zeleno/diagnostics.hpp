// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once

#include "dyson.hpp"
#include "two_time.hpp"
#include <optional>
#include <sstream>
#include <string>

namespace zeleno {

enum class Status { pass, fail, inconclusive, not_applicable };
struct Finding {
  std::string test;
  Status status;
  std::optional<double> value;
  std::optional<double> expected;
  std::optional<double> frequency;
  std::string note;
};
using Report = std::vector<Finding>;

namespace detail {
inline Finding comparison(std::string name, Complex observed, double expected, double atol) {
  require(std::isfinite(expected), "Nonfinite reference value");
  std::ostringstream note;
  note << "Absolute complex discrepancy: " << std::abs(observed-expected);
  return {std::move(name), std::abs(observed-expected) <= atol ? Status::pass : Status::fail,
          observed.real(), expected, {}, note.str()};
}

template<class Result>
Finding worst_cancellation(std::span<const double> omega, std::span<const Result> results, double limit) {
  require(!omega.empty() && omega.size() == results.size() && limit >= 1 && std::isfinite(limit),
          "Invalid cancellation scan or threshold");
  size_t worst = 0;
  for (size_t j = 0; j < results.size(); ++j) {
    require(std::isfinite(omega[j]) && results[j].cancellation >= 0, "Invalid cancellation sample");
    if (results[j].cancellation > results[worst].cancellation) worst = j;
  }
  const double factor = results[worst].cancellation;
  if (!std::isfinite(factor))
    return {"Cancellation",Status::inconclusive,{},limit,omega[worst],"Zero result or unrepresentable factor"};
  return {"Cancellation",factor > limit ? Status::inconclusive : Status::pass,factor,limit,omega[worst],
          "Largest cancellation factor"};
}
} // namespace detail

inline Report diagnose_cancellation(std::span<const double> omega, std::span<const DysonResult> results,
                                    double max_cancellation) {
  return {detail::worst_cancellation(omega,results,max_cancellation)};
}

// For one diagonal, canonical fermion, with energies relative to mu.
inline Report diagnose_fermion(const Spectrum &s, double atol = 1e-8,
                               std::optional<double> first_moment = {},
                               std::optional<double> temperature = {},
                               std::optional<double> measured_occupation = {}) {
  detail::require(atol >= 0 && std::isfinite(atol), "Invalid comparison tolerance");
  detail::require(!measured_occupation || temperature, "Occupation comparison requires temperature");
  Report report{detail::comparison("Spectral normalization",s.moment(0),1,atol)};
  // Distinguish residue and density: they do not have the same dimensions.
  auto positivity = [&](const char *name, size_t count, auto sample) {
    if (!count) return;
    Finding worst{name,Status::pass,{},0.,{},"Nonnegative, real weights required"};
    for (size_t j = 0; j < count; ++j) {
      const auto [e,w] = sample(j);
      if (w.imag() != 0) {
        worst = {name,Status::fail,w.imag(),0.,e,"Nonzero imaginary component"};
        break;
      }
      if (!worst.value || w.real() < *worst.value) {
        worst.value = w.real();
        worst.frequency = e;
        if (w.real() < 0) worst.status = Status::fail;
      }
    }
    report.push_back(std::move(worst));
  };
  positivity("Continuum positivity",s.grid().size(),[&](size_t j) { return Pole{s.grid()[j],s.density()[j]}; });
  positivity("Pole positivity",s.poles().size(),[&](size_t j) { return s.poles()[j]; });
  if (first_moment) report.push_back(detail::comparison("First spectral moment",s.moment(1),*first_moment,atol));
  if (temperature) {
    const auto n = s.occupation(*temperature);
    if (measured_occupation) report.push_back(detail::comparison("Occupation",n,*measured_occupation,atol));
    else report.push_back({"Occupation",Status::inconclusive,n.real(),{},{},"No independent measurement supplied"});
  }
  return report;
}

inline Report diagnose_quench(const Quench &q, double t2, double atol = 1e-8) {
  detail::require(atol >= 0 && std::isfinite(atol), "Invalid comparison tolerance");
  return {detail::comparison("Equal-time anticommutator",q.at(t2).moment(0),1,atol),
          {"Equilibrium positivity",Status::not_applicable,{},{},{},
           "A negative transient spectrum at fixed earlier time need not violate causality"}};
}

// Check the panels intersecting a specified energy window, including a
// possible large central interval on a logarithmic grid without zero.
inline Report diagnose_thermal_mesh(std::span<const double> omega, double sigma, double half_width,
                                    double max_step_ratio = 1.) {
  detail::check_grid(omega);
  detail::require(sigma > 0 && std::isfinite(sigma) && half_width > 0 &&
                  omega.front() <= -half_width && omega.back() >= half_width &&
                  max_step_ratio > 0 && std::isfinite(max_step_ratio), "Invalid width, mesh coverage or step limit");
  double h = 0., center = 0.;
  for (size_t j = 1; j < omega.size(); ++j)
    if (omega[j-1] < half_width && omega[j] > -half_width && omega[j]-omega[j-1] > h) {
      h = omega[j]-omega[j-1];
      center = std::midpoint(omega[j-1],omega[j]);
    }
  const double ratio = detail::checked(h/sigma).real();
  return {{"Thermal mesh spacing",ratio <= max_step_ratio ? Status::pass : Status::inconclusive,
           ratio,max_step_ratio,center,"Widest intersecting panel in units of the thermal width"}};
}

} // namespace zeleno
