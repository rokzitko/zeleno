// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once

#include "diagnostics.hpp"

namespace zeleno {

enum class SlopeFit { linear, cubic };

struct LowEnergy {
  double half_width;
  size_t points;
  double z;
  double damping;
  double rms_residual;
};

namespace detail {
// Centered regression avoids the normal equations for unscaled energies.
inline std::pair<double,double> line(std::span<const double> x, std::span<const double> y) {
  const double mx = std::accumulate(x.begin(),x.end(),0.)/x.size();
  const double my = std::accumulate(y.begin(),y.end(),0.)/y.size();
  double xx = 0, xy = 0;
  for (size_t j = 0; j < x.size(); ++j) {
    xx += (x[j]-mx)*(x[j]-mx);
    xy += (x[j]-mx)*(y[j]-my);
  }
  if (!(xx > 0)) throw std::domain_error("Singular low-energy fit");
  return {my-mx*(xy/xx),xy/xx};
}

// Four-column QR by Givens rotations. Subtract a common ordinate before
// fitting so that the static self-energy does not obscure a small slope.
inline std::array<double,4> cubic(std::span<const double> x, std::span<const double> y) {
  double r[4][5]{};
  for (size_t i = 0; i < x.size(); ++i) {
    const double u = x[i];
    double row[]{1.,u,u*u,u*u*u,y[i]-y.front()};
    for (int j = 0; j < 4; ++j) {
      const double norm = std::hypot(r[j][j],row[j]);
      if (norm == 0) continue;
      const double c = r[j][j]/norm, s = row[j]/norm;
      r[j][j] = norm;
      for (int k = j+1; k < 5; ++k) {
        const double old = r[j][k];
        r[j][k] = c*old+s*row[k];
        row[k] = c*row[k]-s*old;
      }
    }
  }
  std::array<double,4> p{};
  for (int j = 3; j >= 0; --j) {
    if (r[j][j] <= 64*std::numeric_limits<double>::epsilon()*r[0][0])
      throw std::domain_error("Singular cubic low-energy fit");
    double v = r[j][4];
    for (int k = j+1; k < 4; ++k) v -= r[j][k]*p[k];
    p[j] = checked(v/r[j][j]).real();
  }
  p[0] += y.front();
  return p;
}

inline double residue(double slope) {
  require(std::isfinite(slope), "Nonfinite self-energy slope");
  if (slope == 1) throw std::domain_error("Undefined quasiparticle residue");
  return checked(1./(1-slope)).real();
}
} // namespace detail

// The optional cubic changes only the fit of Re Sigma.
inline LowEnergy low_energy(std::span<const double> omega, std::span<const Complex> sigma, double half_width,
                            SlopeFit fit = SlopeFit::linear) {
  detail::check_table(omega,sigma);
  detail::require(half_width > 0 && std::isfinite(half_width), "Invalid fit width");
  std::vector<double> x, x2, re, gamma;
  for (size_t j = 0; j < omega.size(); ++j) {
    if (std::abs(omega[j]) > half_width) continue;
    x.push_back(omega[j]/half_width);
    x2.push_back(x.back()*x.back());
    re.push_back(sigma[j].real());
    gamma.push_back(-sigma[j].imag());
  }
  detail::require(x.size() >= 3 && x.front() < 0 && x.back() > 0, "Fit needs at least three points spanning zero");
  std::array<double,4> p{};
  if (fit == SlopeFit::cubic) {
    detail::require(x.size() >= 4, "Cubic fit needs at least four points");
    p = detail::cubic(x,re);
  } else {
    const auto [a,b] = detail::line(x,re);
    p = {a,b,0.,0.};
  }
  const auto [c,d] = detail::line(x2,gamma);
  const double z = detail::residue(p[1]/half_width);
  double error = 0;
  for (size_t j = 0; j < x.size(); ++j)
    error += std::norm(Complex(re[j]-p[0]-x[j]*(p[1]+x[j]*(p[2]+x[j]*p[3])), gamma[j]-c-d*x2[j]));
  return {half_width,x.size(),z,detail::checked(c).real(),
          detail::checked(std::sqrt(error/x.size())).real()};
}

struct LowEnergySecant {
  double lower, upper, z, damping;
};

inline LowEnergySecant low_energy_secant(std::span<const double> omega, std::span<const Complex> sigma) {
  detail::check_table(omega,sigma);
  detail::require(omega.front() < 0 && omega.back() > 0, "Secant requires samples on both sides of zero");
  const size_t k = std::lower_bound(omega.begin(),omega.end(),0.)-omega.begin();
  const size_t l = k-1, r = omega[k] == 0. ? k+1 : k;
  const double h = omega[r]-omega[l];
  const double z = detail::residue((sigma[r].real()-sigma[l].real())/h);
  if (k == r) detail::check_zero_panel(omega[l],omega[r]);
  const double im = k == r ? detail::linear(sigma[l].imag(),sigma[r].imag(),-omega[l]/h,omega[r]/h) : sigma[k].imag();
  return {omega[l],omega[r],z,-im};
}

struct LowEnergyScan {
  std::vector<LowEnergy> fits;
  std::optional<LowEnergy> selected;
};

// Select the widest window ending a stable triple. Keep every estimate,
// including when no three consecutive windows agree.
inline LowEnergyScan scan_low_energy(std::span<const double> omega, std::span<const Complex> sigma,
    std::span<const double> half_widths, double z_tolerance, SlopeFit fit = SlopeFit::linear) {
  detail::check_grid(half_widths);
  detail::require(half_widths.size() >= 3 && z_tolerance >= 0 && std::isfinite(z_tolerance),
                  "Expected at least three widths and a finite nonnegative Z tolerance");
  LowEnergyScan scan;
  for (double width : half_widths) {
    const auto f = low_energy(omega,sigma,width,fit);
    const auto n = scan.fits.size();
    detail::require(!n || scan.fits.back().points < f.points, "Fit windows select identical samples");
    if (n >= 2) {
      const auto [lo,hi] = std::minmax({scan.fits[n-2].z,scan.fits[n-1].z,f.z});
      if (hi-lo <= z_tolerance) scan.selected = f;
    }
    scan.fits.push_back(f);
  }
  return scan;
}

// Compare two explicitly selected windows, without certifying a Fermi liquid.
inline Report diagnose_low_energy(std::span<const double> omega, std::span<const Complex> sigma,
                                  double inner, double outer, double z_tolerance, double resolution,
                                  SlopeFit fit = SlopeFit::linear) {
  detail::require(inner < outer && z_tolerance >= 0 && std::isfinite(z_tolerance) &&
                  resolution >= 0 && std::isfinite(resolution), "Invalid fit comparison settings");
  const auto a = low_energy(omega,sigma,inner,fit), b = low_energy(omega,sigma,outer,fit);
  detail::require(a.points < b.points, "Fit windows select identical samples");
  const bool stable = std::abs(a.z-b.z) <= z_tolerance;
  const bool unresolved = std::abs(a.damping) <= std::max(resolution,std::abs(a.damping-b.damping));
  return {{"Quasiparticle weight",stable ? Status::pass : Status::inconclusive,a.z,b.z,{},
           stable ? "Stable between the supplied windows" : "Sensitive to fitting interval"},
          {"Zero-frequency damping",unresolved ? Status::inconclusive : a.damping < 0 ? Status::fail : Status::pass,
           a.damping,b.damping,0.,unresolved ? "Below resolution or window drift" : "Inner and outer estimates"}};
}

// Absolute integrated difference between two real linear interpolants on a common mesh.
inline double spectral_distance(std::span<const double> x, std::span<const double> a, std::span<const double> b) {
  detail::check_grid(x);
  detail::require(a.size() == x.size() && b.size() == x.size(), "Incompatible spectrum lengths");
  detail::Sum sum;
  for (size_t j = 1; j < x.size(); ++j) {
    const double l = a[j-1]-b[j-1], r = a[j]-b[j];
    detail::require(std::isfinite(l) && std::isfinite(r), "Nonfinite spectral difference");
    const double u = std::abs(l), v = std::abs(r);
    double mean = u/2+v/2;
    if ((l < 0) != (r < 0)) {
      const double q = std::min(u,v)/std::max(u,v);
      mean = (std::max(u,v)/2)*(1+q*q)/(1+q);
    }
    sum += (x[j]-x[j-1])*mean;
  }
  return sum.value().real();
}

// Integral of max(-A,0) for a signed linear interpolant. Accumulate the
// negative pieces directly: subtracting the signed from the absolute
// mass can lose a small negative lobe entirely.
inline double negative_weight(std::span<const double> x, std::span<const double> a) {
  detail::check_grid(x);
  detail::require(a.size() == x.size(), "Mesh and data lengths differ");
  for (double y : a) detail::require(std::isfinite(y), "Nonfinite spectral density");
  detail::Sum sum;
  for (size_t j = 1; j < x.size(); ++j) {
    const double n = -std::min(a[j-1],a[j]), b = std::max(a[j-1],a[j]);
    if (n <= 0.) continue;
    // At a crossing the negative triangle spans n/(n+b) of the panel.
    // Combine exponents last: the fraction may underflow or n+b overflow
    // even when the area is representable.
    int ew, en;
    const double w = std::frexp(x[j]-x[j-1],&ew), h = std::frexp(n,&en);
    double area = w*h/2;
    int exponent = ew+en;
    if (b <= 0.) area *= 1-b/n;
    else {
      int e;
      const double scale = std::max(n,b);
      area *= h/(std::frexp(scale,&e)*(1+std::min(n,b)/scale));
      exponent += en-e;
    }
    sum += std::ldexp(area,exponent);
  }
  return sum.value().real();
}

// Connected interval containing zero with A <= cutoff. Missing crossings
// and a resolved center are distinct: neither implies a hard spectral gap.
struct Suppression {
  bool suppressed;
  std::optional<double> left, right;
};

struct PeakInterval {
  double height;
  std::optional<double> left, right;
};

namespace detail {
inline PeakInterval central_interval(std::span<const double> x, std::span<const double> a,
                                     double level, bool peak) {
  detail::check_grid(x);
  detail::require(a.size() == x.size() && x.front() < 0 && x.back() > 0 &&
                  std::isfinite(level) && level >= 0, "Invalid threshold or support");
  for (double y : a) detail::require(y >= 0 && std::isfinite(y), "Expected nonnegative spectral density");
  const size_t k = std::lower_bound(x.begin(),x.end(),0.)-x.begin();
  detail::check_zero_panel(x[k-1],x[k]);
  const double h = x[k]-x[k-1];
  const double center = detail::linear(a[k-1],a[k],-x[k-1]/h,x[k]/h);
  const double cutoff = peak ? level*center : level;
  if (peak) require(cutoff > 0 && cutoff < center, "Need a positive central density and a resolved fraction in (0,1)");
  auto outside = [&](double y) { return peak ? y < cutoff : y > cutoff; };
  PeakInterval result{center,{},{}};
  if (outside(center)) return result;
  auto crossing = [&](size_t j) {
    if (j == k) {
      // Start at the same A(0) used for the threshold test. Interpolating
      // across the full panel can put a near-zero crossing on the wrong side.
      const size_t end = outside(a[k]) ? k : k-1;
      return x[end]*((cutoff-center)/(a[end]-center));
    }
    const double d = a[j]-a[j-1];
    return detail::linear(x[j-1],x[j],(cutoff-a[j-1])/d,(a[j]-cutoff)/d);
  };
  for (size_t j = k; j > 0; --j)
    if (outside(a[j-1])) { result.left = crossing(j); break; }
  for (size_t j = k; j < x.size(); ++j)
    if (outside(a[j])) { result.right = crossing(j); break; }
  return result;
}

inline std::vector<double> real_density(std::span<const Complex> density) {
  std::vector<double> y;
  y.reserve(density.size());
  for (auto a : density) {
    require(a.imag() == 0., "Expected a real density");
    y.push_back(a.real());
  }
  return y;
}
} // namespace detail

inline Suppression suppression(std::span<const double> x, std::span<const double> a, double cutoff) {
  const auto r = detail::central_interval(x,a,cutoff,false);
  return {r.height <= cutoff,r.left,r.right};
}

inline Suppression suppression(std::span<const double> x, std::span<const Complex> a, double cutoff) {
  return suppression(x,detail::real_density(a),cutoff);
}

// Measure relative to A(0), even when a satellite is higher. Do not
// extrapolate a width if a crossing lies outside the sampled interval.
inline PeakInterval central_peak(std::span<const double> x, std::span<const double> a, double fraction = .5) {
  return detail::central_interval(x,a,fraction,true);
}

inline PeakInterval central_peak(std::span<const double> x, std::span<const Complex> a, double fraction = .5) {
  return central_peak(x,detail::real_density(a),fraction);
}

inline double spectral_distance(std::span<const double> x, std::span<const Complex> a, std::span<const Complex> b) {
  return spectral_distance(x,detail::real_density(a),detail::real_density(b));
}

inline double negative_weight(std::span<const double> x, std::span<const Complex> a) {
  return negative_weight(x,detail::real_density(a));
}

} // namespace zeleno
