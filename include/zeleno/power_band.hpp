// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once

#include "spectrum.hpp"

namespace zeleno {

// E = edge + width*t, 0 <= t <= 1. Negative width puts the singularity
// at the upper edge. The normalized measure is (p+1)t^p dt.
class PowerBand {
  double edge_, end_, width_, p_;
  Complex weight_;

  template<class Function>
  Complex integrate(Function f, std::vector<double> cuts, double atol) const {
    detail::require(atol > 0 && std::isfinite(atol), "Invalid band quadrature tolerance");
    // Close to p=-1 a single power substitution hides an entire boundary
    // layer near u=1. Resolve it in x=-log(t), with measure exp(-(p+1)x).
    if (p_ < -.75) {
      std::vector<double> points{0.};
      for (double x = 1.; x < 48/(1+p_); x *= 2) points.push_back(x);
      points.push_back(48/(1+p_));
      for (double t : cuts) if (t > 0 && t < 1) points.push_back(-std::log(t));
      std::sort(points.begin(),points.end());
      const auto mapped = [&](double x) {
        const double t = std::exp(-x);
        return weight_*(1+p_)*f(t,std::exp(-(1+p_)*x),t);
      };
      detail::Sum sum;
      for (size_t j = 1; j < points.size(); ++j)
        if (points[j] > points[j-1]) sum += detail::integrate(mapped,points[j-1],points[j],atol/points.size());
      return sum.value();
    }
    // Both the power times the Jacobian and the Jacobian itself vanish
    // at u=0. Form them separately, without evaluating t^p at that edge.
    const double m = std::max(2.,2/(1+p_));
    std::vector<double> points{0.,1.};
    for (double t : cuts) if (t > 0 && t < 1) points.push_back(std::pow(t,1/m));
    std::sort(points.begin(),points.end());
    const auto mapped = [&](double u) -> Complex {
      return weight_*(1+p_)*f(std::pow(u,m),m*std::pow(u,m*(p_+1)-1),m*std::pow(u,m-1));
    };
    detail::Sum sum;
    for (size_t j = 1; j < points.size(); ++j)
      if (points[j] > points[j-1]) sum += detail::integrate(mapped,points[j-1],points[j],atol/points.size());
    return sum.value();
  }

public:
  PowerBand(double edge, double end, double exponent, Complex weight = 1.)
      : edge_(edge), end_(end), width_(end-edge), p_(exponent), weight_(weight) {
    detail::require(std::isfinite(width_) && width_ != 0 && p_ > -1 && p_ <= 16 && detail::finite(weight_),
                    "Invalid band or exponent (expected -1 < p <= 16)");
  }

  Complex continuum(double e) const {
    detail::require(std::isfinite(e), "Nonfinite frequency");
    const double t = (e-edge_)/width_;
    if (t < 0 || t > 1 || weight_ == 0.) return 0.;
    if (t == 0 && p_ < 0) throw std::domain_error("Divergent power-law density");
    return detail::checked(weight_*((p_+1)*std::pow(t,p_)/std::abs(width_)));
  }

  Complex moment(unsigned n) const {
    detail::require(n <= 32, "Moment order must be at most 32");
    // Integrate by parts after writing t^p = (t^(p+1))'/(p+1).
    double m = 1.;
    for (unsigned k = 1; k <= n; ++k)
      m = ((1+p_)*std::pow(end_,int(k))+k*edge_*m)/(1+p_+k);
    return detail::checked(weight_*m);
  }

  Complex operator()(Complex z, double atol = 1e-11) const {
    detail::require(detail::finite(z) && atol > 0 && std::isfinite(atol), "Invalid band transform argument");
    if (weight_ == 0.) return 0.;
    if (z == end_ || (z == edge_ && p_ <= 0)) throw std::domain_error("Divergent power-law band transform");
    if (z == edge_) return detail::checked(-weight_*((1+p_)/p_/width_));
    if (z.imag() == 0) z.imag(0.);
    const Complex q = detail::checked((z-edge_)/width_);
    const Complex right = (z-end_)/width_;
    if (p_ < 0 && std::abs(q) < .5) {
      // Integrate on [0,infinity) by Euler's beta integral and remove
      // [1,infinity) as a convergent series. Avoid cancellation of large
      // logarithms very close to a divergent edge.
      detail::Sum sum;
      const Complex logq = std::log(-q);
      if (p_ > -.125) {
        // Combine the k=0 term with the beta integral before taking
        // p -> 0. Both terms separately have a simple pole.
        const double a = pi*p_, b = a*a;
        const auto v = p_*logq;
        const double sine = std::sin(v.imag()/2);
        const double correction = b < .001 ? b*(1./6-b*(1./120-b*(1./5040-b/362880))) : 1-std::sin(a)/a;
        const Complex difference(std::expm1(v.real())*std::cos(v.imag())-2*sine*sine+correction,
                                 std::exp(v.real())*std::sin(v.imag()));
        sum += difference/(p_*(1-correction));
      } else {
        const double angle = pi*(1+p_);
        Complex term = -pi*std::exp(p_*logq)/std::sin(angle);
        if (q.imag() == 0 && q.real() > 0) {
          const double a = pi*std::pow(q.real(),p_);
          const double cot = p_ == -.5 ? 0. : std::cos(angle)/std::sin(angle);
          term = {a*cot,std::copysign(a,-q.imag())};
        }
        sum += term;
        sum += -1/p_;
      }
      Complex power = q;
      for (int k = 1; k < 64; ++k) {
        sum += power/(k-p_);
        power *= q;
      }
      return detail::checked(weight_*(1+p_)*sum.value()/width_);
    }
    const bool subtract = q.real() > 0 && q.real() < 1.25 && std::abs(q.imag()) < .25;
    const Complex factor = subtract ? std::pow(q,p_) : Complex{};
    const auto kernel = [&](double t, double weighted, double jac) -> Complex {
      const auto delta = t-q;
      if (subtract && std::abs(delta) <= .01*std::abs(q)) {
        // Removable difference quotient of t^p at the complex pole.
        const auto h = delta/q;
        Complex term = p_, series = term;
        for (int j = 2; j <= 16; ++j) {
          term *= h*((p_+1-j)/j);
          series += term;
        }
        return -(factor/q)*series*jac/width_;
      }
      return (factor*jac-weighted)/delta/width_;
    };
    const double r = std::abs(q);
    std::vector<double> cuts;
    for (double v = r; v > 0 && v < 1; v *= 8) cuts.push_back(v);
    const auto integral = integrate(kernel,std::move(cuts),atol);
    if (!subtract) return integral;
    return detail::checked(integral+weight_*((1+p_)/width_)*factor*(std::log(q)-std::log(right)));
  }

  Complex occupation(double temperature, double atol = 1e-11) const {
    detail::require(temperature >= 0 && std::isfinite(temperature) && atol > 0 && std::isfinite(atol),
                    "Invalid temperature or tolerance");
    if (temperature == 0) {
      const double t = std::clamp(-edge_/width_,0.,1.);
      if (width_ > 0) return weight_*std::pow(t,1+p_);
      return t == 0 ? weight_ : -weight_*std::expm1((1+p_)*std::log(t));
    }
    return integrate([&](double t, double y, double) { return y*fermi(std::lerp(edge_,end_,t),temperature); },
                     {(-32*temperature-edge_)/width_,-edge_/width_,(32*temperature-edge_)/width_},atol);
  }

  Complex imaginary_time(double tau, double beta, double atol = 1e-11) const {
    auto cuts = detail::tau_cuts(tau,beta);
    for (double &x : cuts) x = (x-edge_)/width_;
    return integrate([&](double t, double y, double) {
      return y*detail::tau_kernel(std::lerp(edge_,end_,t),tau,beta,Statistics::fermion);
    },std::move(cuts),atol);
  }
};

} // namespace zeleno
