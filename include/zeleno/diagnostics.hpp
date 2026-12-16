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

// First-order sensitivity to errors in the terms of a difference,
// independent of how accurately we subtract the stored numbers.
inline double attainable_digits(double cancellation, double relative_error = std::numeric_limits<double>::epsilon()) {
  detail::require(cancellation >= 0 && relative_error >= 0 && std::isfinite(relative_error),
                  "Invalid cancellation factor or relative error");
  const double error = std::max(relative_error,std::numeric_limits<double>::epsilon());
  if (error >= 1. || cancellation >= 1./error) return 0.;
  return -std::log10(error*std::max(1.,cancellation));
}

namespace detail {
inline std::string precision_note(const char *label, double factor) {
  std::ostringstream note;
  note.precision(3);
  note << label << "; estimated " << attainable_digits(factor) << " decimal digits for binary64 inputs";
  return note.str();
}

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
    return {"Cancellation",Status::inconclusive,{},limit,omega[worst],
            precision_note("Zero result or unrepresentable factor",factor)};
  return {"Cancellation",factor > limit ? Status::inconclusive : Status::pass,factor,limit,omega[worst],
          precision_note("Largest cancellation factor",factor)};
}
} // namespace detail

inline Report diagnose_cancellation(std::span<const double> omega, std::span<const DysonResult> results,
                                    double max_cancellation) {
  return {detail::worst_cancellation(omega,results,max_cancellation)};
}

inline Report diagnose_cancellation(std::span<const double> omega, const DysonSeries &series, double max_cancellation) {
  detail::require(series.value.size() == series.cancellation.size(), "Inconsistent Dyson series");
  std::vector<DysonResult> results;
  for (size_t j = 0; j < series.value.size(); ++j) results.push_back({series.value[j],series.cancellation[j]});
  return diagnose_cancellation(omega,results,max_cancellation);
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
  for (const auto &b : s.bands())
    positivity("Continuum positivity",b.grid.size(),[&](size_t j) { return Pole{b.grid[j],b.density[j]}; });
  positivity("Pole positivity",s.poles().size(),[&](size_t j) { return s.poles()[j]; });
  if (first_moment) report.push_back(detail::comparison("First spectral moment",s.moment(1),*first_moment,atol));
  if (temperature) {
    const auto n = s.occupation(*temperature);
    if (measured_occupation) report.push_back(detail::comparison("Occupation",n,*measured_occupation,atol));
    else report.push_back({"Occupation",Status::inconclusive,n.real(),{},{},"No independent measurement supplied"});
  }
  return report;
}

// One-sided imaginary-time endpoints for arbitrary operator pairs.
inline Report diagnose_jump(Complex zero_plus, Complex beta_minus, Complex expected,
                            Statistics statistics = Statistics::fermion, double atol = 1e-8) {
  detail::require(detail::finite(zero_plus) && detail::finite(beta_minus) && detail::finite(expected) &&
                  atol >= 0 && std::isfinite(atol), "Invalid equal-time comparison");
  const bool fermion = statistics == Statistics::fermion;
  const auto measured = -zero_plus+(fermion ? -beta_minus : beta_minus);
  const auto residual = detail::checked(std::abs(measured-expected)).real();
  return {{fermion ? "Anticommutator residual" : "Commutator residual",
           residual <= atol ? Status::pass : Status::fail,residual,0.,{},"Absolute complex endpoint mismatch"}};
}

inline Report diagnose_quench(const Quench &q, double t2, double atol = 1e-8) {
  detail::require(atol >= 0 && std::isfinite(atol), "Invalid comparison tolerance");
  return {detail::comparison("Equal-time anticommutator",q.at(t2).moment(0),1,atol),
          {"Equilibrium positivity",Status::not_applicable,{},{},{},
           "A negative transient spectrum at fixed earlier time need not violate causality"}};
}

// Canonical diagonal element only. A mixed correlator need not have a
// unit jump or a real occupation in the physical range.
inline Report diagnose_equal_time(const Keldysh &data, size_t i, double atol = 1e-8,
                                  std::optional<double> measured_occupation = {}) {
  detail::require(atol >= 0 && std::isfinite(atol), "Invalid comparison tolerance");
  const bool fermion = data.statistics() == Statistics::fermion;
  const auto jump = Complex(0,1)*data(Component::retarded,i,i);
  const auto n = data.occupation(i);
  const double allowed = fermion ? std::clamp(n.real(),0.,1.) : std::max(n.real(),0.);
  Report result{detail::comparison(fermion ? "Equal-time anticommutator" : "Equal-time commutator",jump,1,atol),
                detail::comparison("Imaginary occupation",n.imag(),0,atol),
                detail::comparison("Occupation bounds",n.real(),allowed,atol)};
  if (measured_occupation) result.push_back(detail::comparison("Occupation",n,*measured_occupation,atol));
  return result;
}

inline Report diagnose_window(const RelativeTime &trace, std::span<const double> omega, double shorter,
                              double atol, TimeWindow window = TimeWindow::rectangular,
                              std::optional<double> target_spacing = {}) {
  detail::require(!omega.empty() && shorter < trace.max_lag() && atol >= 0 && std::isfinite(atol),
                  "Expected frequencies, a shorter cutoff and a nonnegative tolerance");
  detail::require(!target_spacing || (*target_spacing > 0 && std::isfinite(*target_spacing)), "Invalid spacing limit");
  const auto restricted = trace.truncated(shorter);
  double drift = 0., where = omega.front();
  for (auto w : omega) {
    const double d = detail::checked(std::abs(trace.transform(w,window)-restricted.transform(w,window))).real();
    if (d > drift) { drift = d; where = w; }
  }
  const double spacing = trace.box_spacing();
  return {{"Window drift",drift <= atol ? Status::pass : Status::inconclusive,drift,atol,where,
           "Largest change on shortening the relative-time interval"},
          {"Rectangular frequency spacing",target_spacing && spacing <= *target_spacing ? Status::pass : Status::inconclusive,
           spacing,target_spacing,{},"2 pi divided by the full lag span, before tapering"}};
}

// For a stationary diagonal component D=G^>-G^<=2i Im G^R. Use the
// bounded inverse form D=tanh(omega/2T) G^K for bosons, even at zero.
inline Report diagnose_fdt(std::span<const double> omega, std::span<const Complex> retarded,
                           std::span<const Complex> lesser, std::span<const Complex> greater,
                           double temperature, Statistics statistics = Statistics::fermion, double atol = 1e-8) {
  detail::require(temperature > 0 && std::isfinite(temperature) && atol >= 0 && std::isfinite(atol),
                  "Expected positive temperature and a nonnegative tolerance");
  for (auto values : {retarded,lesser,greater}) detail::check_table(omega,values);
  auto residual = [&](const char *name, auto evaluate) {
    double worst = 0., where = omega.front();
    for (size_t j = 0; j < omega.size(); ++j) {
      const auto d = Complex(0,2*retarded[j].imag());
      const auto k = detail::checked(greater[j]+lesser[j]);
      const double r = detail::checked(std::abs(evaluate(j,d,k))).real();
      if (r > worst) { worst = r; where = omega[j]; }
    }
    return Finding{name,worst <= atol ? Status::pass : Status::fail,worst,0.,where,"Largest absolute residual"};
  };
  return {residual("Spectral identity",[&](size_t j, Complex d, Complex) { return greater[j]-lesser[j]-d; }),
          residual("Real part of Keldysh component",[](size_t, Complex, Complex k) { return k.real(); }),
          residual("Fluctuation-dissipation relation",[&](size_t j, Complex d, Complex k) {
            const double t = std::tanh((omega[j]/temperature)*.5);
            return statistics == Statistics::fermion ? k-t*d : d-t*k;
          })};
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
