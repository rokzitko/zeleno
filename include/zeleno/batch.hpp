// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once

#include "spectrum.hpp"
#include <cstdint>
#include <future>

namespace zeleno {

namespace detail {
// Independent output coordinates; never partition a floating-point sum.
template<class F>
void parallel_points(size_t count, size_t workers, F evaluate) {
  require(workers > 0, "Expected a positive worker count");
  workers = std::min(workers,count);
  WarningBatch warnings;
  if (workers <= 1) {
    for (size_t i = 0; i < count; ++i) {
      warnings.index = i;
      evaluate(i);
    }
    warnings.flush();
    return;
  }
  std::vector<std::future<std::vector<Notice>>> tasks;
  for (size_t k = 0; k < workers; ++k)
    tasks.push_back(std::async(std::launch::async,[&,k] {
      WarningBatch local;
      for (size_t i = k; i < count; i += workers) {
        local.index = i;
        evaluate(i);
      }
      return local.take();
    }));
  for (auto &t : tasks) for (auto &n : t.get()) WarningBatch::add(std::move(n));
  warnings.flush();
}
} // namespace detail

// Immutable plan for a fixed scalar measure. Near intervals use the
// original analytic panels. A remote block is replaced by local moments
// in the variable (E-center)/radius, evaluated by Horner's rule.
class TransformPlan {
  static constexpr size_t terms = 20;
  struct Block {
    size_t first, last, right;
    double center, radius;
    std::array<Complex,terms> moment;
  };
  Spectrum spectrum_;
  std::vector<detail::Shape> shapes_;
  std::vector<Block> blocks_;
  std::vector<TransformPlan> children_;
  bool direct_ = false;
  bool real_ = true;
  double radius_ = 0;
  Complex mass_ = 0;
  bool unresolved_ = false;

  size_t build(size_t first, size_t last, std::span<const Complex> d) {
    const auto &x = spectrum_.grid();
    const auto &y = spectrum_.density();
    const double c = std::midpoint(x[first],x[last]), r = std::max(c-x[first],x[last]-c);
    Block node{first,last,0,c,r,{}};
    // A quadrature residual in M0 eventually dominates the physical M1/z²
    // tail. Use the same polynomial integrals as Spectrum for both terms.
    const auto count = last-first+1;
    for (unsigned k = 0; k < 2; ++k)
      node.moment[k] = detail::continuum_moment(std::span(x).subspan(first,count),std::span(y).subspan(first,count),
                                                d.empty() ? d : d.subspan(first,count),k,r,c);
    // Twelve Gauss-Legendre nodes integrate degree 23; the highest
    // product here has degree 19+3. Use local coordinates on thin panels.
    constexpr double u[]{.125233408511468915,.367831498998180194,.587317954286617447,
                         .769902674194304687,.904117256370474857,.981560634246719251};
    constexpr double w[]{.249147045813402785,.233492536538354809,.203167426723065922,
                         .160078328543346226,.106939325995318431,.047175336386511827};
    std::array<detail::Sum,terms> sums;
    for (size_t j = first; j < last; ++j) {
      const double h = x[j+1]-x[j];
      const double mid = std::midpoint(x[j]-c,x[j+1]-c)/r;
      for (size_t p = 0; p < 6; ++p) {
        const double t = (1-u[p])*.5, v = (1+u[p])*.5, offset = (.5*u[p])*(h/r);
        const double l = mid-offset, b = mid+offset;
        Complex left = detail::interpolate(y[j],y[j+1],shapes_[j],t,v)*(h*(.5*w[p])*l*l);
        Complex right = detail::interpolate(y[j],y[j+1],shapes_[j],v,t)*(h*(.5*w[p])*b*b);
        for (size_t k = 2; k < terms; ++k) {
          sums[k] += left+right;
          left *= l;
          right *= b;
        }
      }
    }
    for (size_t k = 2; k < terms; ++k) node.moment[k] = sums[k].value();
    const size_t index = blocks_.size();
    blocks_.push_back(node);
    if (last-first > 8) {
      const size_t mid = std::midpoint(first,last);
      build(first,mid,d);
      const auto right = build(mid,last,d);
      blocks_[index].right = right;
    }
    return index;
  }

  void visit(size_t index, Complex z, detail::Sum &sum) const {
    const auto &node = blocks_[index];
    const Complex delta = z-node.center;
    if (node.radius <= std::abs(delta)/8) {
      const Complex ratio = node.radius/delta;
      Complex series = node.moment.back();
      for (size_t k = terms-1; k > 0; --k) series = node.moment[k-1]+ratio*series;
      sum += series/delta;
    } else if (node.right) {
      visit(index+1,z,sum);
      visit(node.right,z,sum);
    } else {
      const auto &x = spectrum_.grid();
      const auto &y = spectrum_.density();
      for (size_t j = node.first; j < node.last; ++j)
        sum += detail::panel(x[j],x[j+1],y[j],y[j+1],shapes_[j],z,0,0.);
    }
  }

public:
  explicit TransformPlan(Spectrum spectrum) : spectrum_(std::move(spectrum)) {
    const auto &bands = spectrum_.bands();
    if (bands.size() > 1 || (!bands.empty() && (!bands[0].regular() || !bands[0].full()))) {
      double variation = 0;
      for (const auto &b : bands) {
        radius_ = std::max({radius_,std::abs(b.window.first),std::abs(b.window.second)});
        for (auto v : b.density) if (v.imag() != 0.) real_ = false;
        b.panels([&](size_t j, double a, double c) {
          const double bound = std::max(std::abs(b.density[j-1]),std::abs(b.density[j]));
          variation += b.regular() ? (c-a)*bound :
              detail::band_moment(b,{a,c,bound,bound,{}},0,1.,0.).real();
        });
        if (bands.size() > 1) children_.emplace_back(Spectrum::from_bands({b}));
      }
      for (const auto &p : spectrum_.poles()) {
        if (p.weight.imag() != 0.) real_ = false;
        if (p.weight != 0.) radius_ = std::max(radius_,std::abs(p.energy));
        variation += std::abs(p.weight);
      }
      mass_ = spectrum_.moment(0);
      unresolved_ = variation > 0 && std::abs(mass_) <= detail::resolution*variation;
      direct_ = children_.empty();
      return;
    }
    const auto &x = spectrum_.grid();
    const auto &y = spectrum_.density();
    double variation = 0;
    for (auto p : spectrum_.poles()) {
      if (p.weight.imag() != 0) real_ = false;
      if (p.weight != 0.) radius_ = std::max(radius_,std::abs(p.energy));
      variation += std::abs(p.weight);
    }
    for (auto a : y) if (a.imag() != 0) real_ = false;
    const auto d = detail::slopes(x,y,spectrum_.interpolation());
    for (size_t j = 1; j < x.size(); ++j) {
      shapes_.push_back(detail::shape(d,j,x[j]-x[j-1],y[j]-y[j-1]));
      variation += (x[j]-x[j-1])*std::max(std::abs(y[j-1]),std::abs(y[j]));
    }
    if (std::any_of(y.begin(),y.end(),[](Complex a) { return a != 0.; })) {
      build(0,x.size()-1,d);
      radius_ = std::max({radius_,std::abs(x.front()),std::abs(x.back())});
    }
    mass_ = spectrum_.moment(0);
    unresolved_ = variation > 0 && std::abs(mass_) <= detail::resolution*variation;
  }

  Complex operator()(Complex z) const {
    detail::require(detail::finite(z), "Nonfinite frequency");
    if ((direct_ || !children_.empty()) && unresolved_ && radius_ > 0 && std::abs(z)*detail::resolution > radius_) {
      detail::warn("TransformPlan",std::abs(z)/radius_,"unresolved leading spectral moment ",mass_,
                   " at |z|=",std::abs(z)," compared with spectral radius ",radius_,". Check units and higher moments.");
      return spectrum_.tail(z,terms).value;
    }
    if (direct_) return spectrum_(z);
    if (detail::nearby_node(spectrum_.bands(),spectrum_.poles(),z)) return spectrum_(z);
    if (!children_.empty()) {
      for (const auto &b : spectrum_.bands()) {
        const auto [l,r] = b.window;
        if (z == l || z == r || (z.imag() != 0. && std::abs(z.imag()) <
            detail::resolution*std::max(std::abs(z.real()-l),std::abs(z.real()-r)))) return spectrum_(z);
        // Keep the cancelling radial terms of adjacent logarithmic
        // panels in a common compensated sum near a saddle.
        const auto &x = b.grid;
        if ((b.left_log && l == x.front() && std::abs(z-l) < (x[1]-l)/4) ||
            (b.right_log && r == x.back() && std::abs(z-r) < (r-x[x.size()-2])/4)) return spectrum_(z);
      }
      detail::Sum sum;
      for (const auto &child : children_) sum += child(z);
      for (const auto &p : spectrum_.poles()) if (p.weight != 0.) {
        if (p.energy == z) throw std::domain_error("Evaluation at a discrete pole");
        sum += p.weight/(z-p.energy);
      }
      return sum.value();
    }
    const auto &x = spectrum_.grid();
    if (unresolved_ && radius_ > 0 && std::abs(z)*detail::resolution > radius_) {
      detail::warn("TransformPlan",std::abs(z)/radius_,"unresolved leading spectral moment ",mass_,
                   " at |z|=",std::abs(z)," compared with spectral radius ",radius_,". Check units and higher moments.");
      // Combine continuum and pole masses before evaluating inverse powers.
      const double c = blocks_.empty() ? 0. : blocks_.front().center;
      detail::Sum sum;
      sum += mass_;
      if (!blocks_.empty()) {
        const auto &node = blocks_.front();
        const Complex ratio = node.radius/(z-c);
        Complex series = 0;
        for (size_t k = terms-1; k > 0; --k) series = ratio*(node.moment[k]+series);
        sum += series;
      }
      for (const auto &p : spectrum_.poles())
        if (p.weight != 0.) sum += p.weight*((p.energy-c)/(z-p.energy));
      return detail::checked(sum.value()/(z-c));
    }
    if (blocks_.empty() || z == x.front() || z == x.back()) return spectrum_(z);
    if (z.imag() == 0) z.imag(0.);
    // Near a gap zero even the roundoff of two separately grouped blocks
    // can dominate G. Retain the original panel summation order there.
    else if (detail::unresolved_gap(x,spectrum_.density(),z)) return spectrum_(z);
    detail::Sum sum;
    visit(0,z,sum);
    for (const auto &p : spectrum_.poles()) {
      if (p.weight == 0.) continue;
      if (p.energy == z) throw std::domain_error("Evaluation at a discrete pole");
      sum += p.weight/(z-p.energy);
    }
    return sum.value();
  }

  void evaluate_into(std::span<const Complex> z, std::span<Complex> out, size_t workers = 1) const {
    detail::require(z.size() == out.size(), "Invalid batch output size");
    const auto a = reinterpret_cast<std::uintptr_t>(z.data()), b = reinterpret_cast<std::uintptr_t>(out.data());
    detail::require(a == b || (a < b ? b-a : a-b) >= z.size_bytes(), "Partially overlapping arrays");
    detail::parallel_points(z.size(),workers,[&](size_t i) { out[i] = (*this)(z[i]); });
  }

  std::vector<Complex> evaluate(std::span<const Complex> z, size_t workers = 1) const {
    std::vector<Complex> out(z.size());
    evaluate_into(z,out,workers);
    return out;
  }

  [[deprecated("Use KramersKronigPlan with the signed imaginary part, not the spectral density")]]
  std::vector<double> kk(std::span<const double> omega, double constant = 0., size_t workers = 1,
                          KKEndpoint endpoint = KKEndpoint::physical) const {
    return signed_kk(omega,constant,workers,endpoint);
  }

private:
  friend class KramersKronigPlan;
  std::vector<double> signed_kk(std::span<const double> omega, double constant, size_t workers,
                                KKEndpoint endpoint) const {
    detail::require(real_ && std::isfinite(constant), "KK requires real spectral samples and constant");
    const auto &bands = spectrum_.bands();
    std::vector<double> out(omega.size());
    detail::parallel_points(omega.size(),workers,[&](size_t i) {
      const double w = omega[i];
      Complex v;
      if (endpoint == KKEndpoint::subtracted && std::any_of(bands.begin(),bands.end(),[&](const Band &b) {
            return w == b.window.first || w == b.window.second;
          })) {
        detail::Sum sum;
        std::vector<Band> other;
        for (const auto &b : bands) {
          if (w != b.window.first && w != b.window.second) {
            other.push_back(b);
            continue;
          }
          detail::require(b.regular(),"Endpoint subtraction requires regular bands");
          const auto edge = Spectrum::from_bands({b}).continuum(w);
          const auto d = detail::slopes(b.grid,b.density,b.interpolation);
          // Subtract after clipping. Shifting the original knots first
          // can leave a rounding residual at the new logarithmic endpoint.
          b.panels([&](size_t j, double l, double r) {
            const auto p = detail::piece(b,d,j,l,r);
            sum += detail::panel(l,r,p.l-edge,p.r-edge,p.s,w,0,0.);
          });
        }
        sum += Spectrum::from_bands(std::move(other),spectrum_.poles())(w);
        v = sum.value();
      } else v = (*this)(w);
      out[i] = detail::checked(constant-v.real()/pi).real();
    });
    return out;
  }
};

// The stored samples and masses are Im F and -pi times each residue.
class KramersKronigPlan {
  TransformPlan plan_;

public:
  explicit KramersKronigPlan(Spectrum imaginary) : plan_(std::move(imaginary)) {
    detail::require(plan_.real_, "KK requires real signed spectral data");
  }
  KramersKronigPlan(std::vector<double> energy, std::vector<double> imaginary,
                    Interpolation interpolation = Interpolation::linear, std::vector<Pole> signed_poles = {})
      : plan_(Spectrum(std::move(energy),{imaginary.begin(),imaginary.end()},std::move(signed_poles),interpolation)) {
    detail::require(plan_.real_, "KK requires real signed pole masses");
  }

  std::vector<double> evaluate(std::span<const double> omega, double constant = 0., size_t workers = 1,
                               KKEndpoint endpoint = KKEndpoint::physical) const {
    return plan_.signed_kk(omega,constant,workers,endpoint);
  }
};

} // namespace zeleno
