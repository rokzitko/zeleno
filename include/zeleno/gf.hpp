// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once

#include "bath.hpp"
#include "differentiation.hpp"
#include "samples.hpp"
#include "zeros.hpp"
#include <memory>

namespace zeleno {

namespace detail {
template<class Measure> struct GFOperations;

template<> struct GFOperations<Spectrum> {
  using Value = Complex;
  using BandType = Band;
  static int dimension(const Spectrum &) { return 1; }
  static int dimension(Complex) { return 1; }
  static Complex identity(int) { return 1.; }
  static Spectrum empty(int) { return Spectrum(); }
  static Spectrum make(std::vector<Band> b, std::vector<Pole> p, int) {
    return Spectrum::from_bands(std::move(b),std::move(p));
  }
  static void check(Complex v, int) { require(finite(v),"Nonfinite Green function coefficient"); }
  static Complex invert(Complex v) {
    if (v == 0.) throw std::domain_error("Cannot invert a zero Green function");
    return inverse(v);
  }
  static Complex difference(Complex a, Complex b) { return self_energy(a,b).value; }
  static Complex weighted(const Spectrum &s, Complex z, unsigned k, double center) {
    return s.weighted_about(z,k,center);
  }
  static Complex solve_left(Complex g, Complex f) {
    if (g == 0.) throw std::domain_error("Cannot invert a zero Green function");
    return f/g;
  }

  // The bath search normally returns residues of -M0/G. Here keep the
  // original normalization and the sign of the reciprocal itself.
  static std::vector<Pole> poles(const Spectrum &s, std::span<const InverseZero> roots) {
    positive_measure(s);
    const auto levels = gap_levels(s);
    std::vector<Pole> result;
    each_gap(s.support(),[&](double l, double r) {
      if (zero_at(roots,l) || zero_at(roots,r)) return;
      if (auto p = gap_pole(s,levels,1.,l,r)) result.push_back({p->energy,-p->weight});
    });
    return result;
  }
  static Complex density(Complex inv, Complex a) {
    return checked(-(a*std::abs(inv))*std::abs(inv));
  }
  static std::vector<Pole> dyson_poles(Complex c, const Spectrum &s, std::span<const InverseZero> roots) {
    require(c.imag() == 0.,"Dyson decomposition requires a real level");
    const auto bath = s*(-1.);
    positive_measure(bath);
    auto support = bath.support();
    // Bound the arrowhead Hamiltonian by its diagonal plus the norm of
    // the off-diagonal coupling. This also brackets both exterior poles.
    double radius = std::abs(c);
    for (auto [l,r] : support) radius = std::max({radius,std::abs(l),std::abs(r)});
    radius = 2*std::max(1.,radius+std::sqrt(bath.moment(0).real()));
    support.emplace_back(-radius,-radius);
    support.emplace_back(radius,radius);
    const auto levels = gap_levels(bath);
    std::vector<Pole> result;
    each_gap(support,[&](double l, double r) {
      if (zero_at(roots,l) || zero_at(roots,r)) return;
      if (auto p = gap_pole(bath,levels,1.,l,r,-c.real())) result.push_back(*p);
    });
    return result;
  }
};

// A density table covers only the connected continuum components. Never
// interpolate across a gap, or infer the weight of a line from its height.
template<class S, class F>
auto inverse_bands(const S &s, std::span<const double> grid, F evaluate,
                   const std::optional<Accuracy> &adaptive, std::span<const InverseZero> roots, bool dyson) {
  using Ops = GFOperations<S>;
  using V = typename Ops::Value;
  std::vector<typename Ops::BandType> bands;
  if (!grid.empty()) check_grid(grid);
  for (auto [l,r] : s.continuum_support()) {
    require(adaptive || (!grid.empty() && grid.front() <= l && grid.back() >= r),
            "Supply an energy grid covering the inverse continuum");
    std::vector<double> x{l};
    auto first = std::upper_bound(grid.begin(),grid.end(),l);
    auto last = std::lower_bound(first,grid.end(),r);
    require(adaptive || first != last,"Need interior samples in each continuum band");
    x.insert(x.end(),first,last);
    x.push_back(r);
    // A user mesh can skip a pseudogap altogether. Include possible scalar
    // nodes, so evaluation rejects a zero of G instead of silently omitting
    // a singular contribution. An embedded line gives a zero of 1/G.
    if constexpr (std::same_as<S,Spectrum>) {
      for (const auto &b : s.bands()) {
        for (size_t j = 0; j < b.grid.size(); ++j) {
          const double e = b.grid[j];
          if (l < e && e < r && b.window.first <= e && e <= b.window.second &&
              (b.density[j] == 0. || (j == 0 && b.onset(true) > 0) ||
               (j+1 == b.grid.size() && b.onset(false) > 0))) x.push_back(e);
        }
      }
      for (auto p : s.poles()) if (l < p.energy && p.energy < r && p.weight != 0.) x.push_back(p.energy);
      std::sort(x.begin(),x.end());
      x.erase(std::unique(x.begin(),x.end()),x.end());
    }
    auto inverse_at = [&](double e) -> V {
      if constexpr (std::same_as<S,Spectrum>) if (zero_at(roots,e)) return 0.;
      try {
        return evaluate(e);
      } catch (const std::domain_error &) {
        if constexpr (std::same_as<S,Spectrum>) {
          // A jump can also be inside an overlapping continuum. A finite
          // nonzero density excludes a zero of a scalar causal denominator.
          for (const auto &b : s.bands()) if (e == b.window.first || e == b.window.second) {
            try {
              if (s.continuum(e) != 0.) return 0.;
            } catch (const std::domain_error &) { return 0.; }
          }
        }
        throw;
      }
    };
    auto sample = [&](double e) -> V {
      // The scalar inverse tends to zero at a divergent density or
      // logarithmic jump. A zero of G itself is a different singularity.
      if (e == l || e == r) {
        if constexpr (std::same_as<S,Spectrum>) {
          try {
            if (s.continuum(e) != 0.) return 0.;
          } catch (const std::domain_error &) { return 0.; }
        } else {
          const auto edge = s.continuum(e);
          if (!zero(edge)) {
            require(edge.fullPivLu().isInvertible(),"Rank-deficient jump at inverse continuum edge");
            return 0.*edge;
          }
        }
      }
      const V inv = inverse_at(e);
      if constexpr (std::same_as<S,Spectrum>) if (inv == 0.) return 0.;
      return Ops::density(inv,s.continuum(e));
    };
    std::vector<V> y;
    if (adaptive) {
      for (const auto &b : s.bands()) {
        for (auto e : b.grid) if (l < e && e < r) x.push_back(e);
        for (auto e : {b.window.first,b.window.second}) if (l < e && e < r) x.push_back(e);
      }
      for (int j = 1; j < 8; ++j) x.push_back(std::lerp(l,r,j/8.));
      unique_grid(x);
      // Narrow resonances may escape any fixed number of density probes.
      // Seed sign changes of the real part before testing the interpolation.
      if constexpr (std::same_as<S,Spectrum>) {
        const size_t n = x.size();
        // A soft edge is regular, whereas evaluation exactly at a
        // step or divergent edge is undefined. Probe from inside instead.
        auto boundary = [&](double e, double next) {
          try {
            if (s.continuum(e) == 0.) return e;
          } catch (const std::domain_error &) {}
          return std::lerp(e,next,1e-8);
        };
        double prev = boundary(l,x[1]);
        double sign = inverse_at(prev).real();
        for (size_t j = 1; j < n; ++j) {
          const double e = j+1 == n ? boundary(r,x[j-1]) : x[j];
          const double v = inverse_at(e).real();
          if (sign && v && std::signbit(sign) != std::signbit(v)) {
            double a = prev, b = e;
            for (int k = 0; k < 80; ++k) {
              const double m = std::midpoint(a,b);
              if (m == a || m == b) break;
              const double u = inverse_at(m).real();
              if (u == 0) { a = b = m; break; }
              if (std::signbit(u) == std::signbit(sign)) a = m;
              else b = m;
            }
            x.push_back(std::midpoint(a,b));
          }
          prev = e;
          sign = v;
        }
        unique_grid(x);
        std::vector<double> split{l,r};
        for (const auto &q : roots) if (l < q.energy && q.energy < r) split.push_back(q.energy);
        unique_grid(split);
        if (split.size() > 2 || zero_at(roots,l) || zero_at(roots,r)) {
          for (size_t j = 1; j < split.size(); ++j) {
            const double a = split[j-1], b = split[j];
            const auto left = zero_at(roots,a), right = zero_at(roots,b);
            auto segment = [&](double lo, double hi, const InverseZero *root) {
              std::vector<double> seeds{lo,hi};
              for (double v : x) if (lo < v && v < hi) seeds.push_back(v);
              unique_grid(seeds);
              singular_band(bands,s,*root,dyson,std::move(seeds),sample,*adaptive);
            };
            if (left && right) {
              const double m = std::midpoint(a,b);
              segment(a,m,left);
              segment(m,b,right);
            } else segment(a,b,left ? left : right);
          }
          continue;
        }
      }
      auto table = tabulate(x,sample,*adaptive,true);
      x = std::move(table.first);
      y = std::move(table.second);
    } else {
      y.reserve(x.size());
      for (double e : x) y.push_back(sample(e));
    }
    bands.emplace_back(std::move(x),std::move(y));
  }
  return bands;
}
} // namespace detail

// Immutable value type. An expression owns its operands, including temporaries;
// copies of a GF share the (possibly very large) spectral tables.
template<class Measure>
class GreenFunction {
  using Ops = detail::GFOperations<Measure>;
  using Value = typename Ops::Value;
  using Self = GreenFunction;
  static constexpr bool scalar = std::same_as<Measure,Spectrum>;
  enum class Op { spectral, sum, difference, scale, inverse, compose, product, projection };
  struct Representation {
    Measure spectrum;
    Value constant, linear;
  };
  Op op_ = Op::spectral;
  int dim_;
  std::shared_ptr<const Representation> rep_;
  std::shared_ptr<const Self> left_, right_;
  std::shared_ptr<const Value> basis_;
  Complex factor_ = 1.;

  GreenFunction(Op op, const Self &a) : op_(op), dim_(a.dim_), left_(std::make_shared<Self>(a)) {}
  GreenFunction(Op op, const Self &a, const Self &b) : GreenFunction(op,a) {
    detail::require(a.dim_ == b.dim_,"Green function dimensions differ");
    right_ = std::make_shared<Self>(b);
  }
  const Representation &representation() const {
    if (!rep_) throw std::domain_error("Lazy Green function: call decompose() first");
    return *rep_;
  }
  bool proper() const {
    return rep_ && detail::zero(rep_->linear) && detail::zero(rep_->constant);
  }
  Value zero() const { return 0.*Ops::identity(dim_); }
  Value checked(Value v) const { Ops::check(v,dim_); return v; }

  Value projected(const Value &a) const {
    if constexpr (!scalar) return basis_->adjoint()*a*(*basis_);
    else return a;
  }

  enum class Map { transpose, adjoint, reflect };
  Self mapped(Map map) const {
    const bool adj = map == Map::adjoint, reflect = map == Map::reflect;
    if (rep_) {
      auto apply = [&](const Value &v) -> Value {
        if (reflect) return v;
        if constexpr (scalar) return adj ? std::conj(v) : v;
        else if (adj) return v.adjoint();
        else return v.transpose();
      };
      auto s = reflect ? rep_->spectrum.reflected()*(-1.) : rep_->spectrum;
      if (!reflect) {
        auto bands = s.bands();
        auto poles = s.poles();
        for (auto &b : bands) for (auto &v : b.density) v = apply(v);
        for (auto &p : poles) p.weight = apply(p.weight);
        s = Ops::make(std::move(bands),std::move(poles),dim_);
      }
      return Self(std::move(s),apply(rep_->constant),Value((reflect ? -1. : 1.)*apply(rep_->linear)));
    }
    if constexpr (scalar) {
      if (reflect && op_ == Op::compose) return (*left_)(right_->mapped(map));
    }
    auto a = left_->mapped(map);
    if (op_ == Op::scale) return a*(adj ? std::conj(factor_) : factor_);
    if (op_ == Op::inverse) return a.inverse();
    if constexpr (!scalar) if (op_ == Op::projection)
      return a.project(map == Map::transpose ? Value(basis_->conjugate()) : *basis_);
    auto b = right_->mapped(map);
    if (op_ == Op::product && !reflect) return b*a;
    return Self(op_,a,b);
  }

  // A full-rank pole W/(z-e) of the operand gives a removable zero of
  // its inverse. At coincidence the derivative there is W^{-1}.
  std::optional<Value> invertible_residue(Complex z) const {
    if (z.imag() != 0. || !rep_ || rep_->spectrum.poles().empty()) return {};
    if constexpr (scalar) {
      detail::Sum w;
      for (auto p : rep_->spectrum.poles()) if (p.energy == z.real()) w += p.weight;
      if (w.value() != 0.) return w.value();
    } else {
      Value w = zero();
      for (const auto &p : rep_->spectrum.poles()) if (p.energy == z.real()) w += p.weight;
      if (!detail::zero(w) && w.fullPivLu().isInvertible()) return w;
    }
    return {};
  }

  Value spectral_difference(Complex z, Complex w, unsigned order = 0, double center = 0.) const {
    const auto &s = rep_->spectrum;
    if constexpr (scalar) return detail::spectral_difference(s,z,w,order,center);
    else {
      Value v(dim_,dim_);
      for (int i = 0; i < dim_; ++i) for (int j = 0; j < dim_; ++j)
        v(i,j) = detail::spectral_difference(s.element(i,j),z,w,order,center);
      return v;
    }
  }
  Value divided(Complex z, Complex w) const {
    if (rep_) return rep_->linear+spectral_difference(z,w);
    if ((op_ == Op::sum || op_ == Op::difference) && far(z) && far(w)) {
      const auto v = split(z,w);
      return v.linear+v.rest;
    }
    if constexpr (scalar) if (op_ == Op::compose)
      return left_->divided((*right_)(z),(*right_)(w))*right_->divided(z,w);
    if (op_ == Op::inverse) {
      if (auto v = left_->invertible_residue(z)) {
        if (z == w) return Ops::invert(*v);
        return evaluate(w)/(w-z);
      }
      if (left_->invertible_residue(w)) return evaluate(z)/(z-w);
    }
    const Value a = left_->divided(z,w);
    if (op_ == Op::scale) return factor_*a;
    if (op_ == Op::projection) return projected(a);
    if (op_ == Op::inverse) return -evaluate(z)*a*evaluate(w);
    const Value b = right_->divided(z,w);
    if (op_ == Op::product) return a*(*right_)(w)+(*left_)(z)*b;
    return a+(op_ == Op::sum ? 1. : -1.)*b;
  }

  // Integrate F and Q with weights (E-c) and (E-c)^2. For any real c,
  // G^-1 = zA - A M1 A - A (Q - F G^-1 F) A, A=M0^-1. Differentiate
  // the remainder itself: subtracting the two affine slopes loses it.
  Value inverse_tail(Complex z, std::optional<Complex> w, const Value &a, const Value &first, double origin) const {
    const auto &s = rep_->spectrum;
    const Value mean = a*first;
    double c;
    if constexpr (scalar) c = origin+mean.real();
    else c = origin+mean.trace().real()/dim_;
    const Value f = Ops::weighted(s,z,1,c);
    if (!w) {
      const Value q = Ops::weighted(s,z,2,c);
      return -a*(q-f*Ops::solve_left(s(z),f))*a;
    }
    const Value x = f*Ops::invert(s(z)), y = Ops::solve_left(s(*w),Ops::weighted(s,*w,1,c));
    const Value dg = spectral_difference(z,*w), df = spectral_difference(z,*w,1,c);
    const Value dq = spectral_difference(z,*w,2,c);
    return -a*(dq-df*y-x*(df-dg*y))*a;
  }

  // With two arguments, rest is the divided difference of the proper
  // part and linear is its separately accumulated affine slope.
  struct Split { Value linear, constant, rest; };
  Split split(Complex z, std::optional<Complex> other = {}) const {
    if (rep_) return {rep_->linear,rep_->constant,other ? spectral_difference(z,*other) : rep_->spectrum(z)};
    if (op_ == Op::sum || op_ == Op::difference) {
      const auto a = left_->split(z,other), b = right_->split(z,other);
      const double sign = op_ == Op::sum ? 1. : -1.;
      return {a.linear+sign*b.linear,a.constant+sign*b.constant,a.rest+sign*b.rest};
    }
    if (op_ == Op::scale) {
      const auto a = left_->split(z,other);
      return {factor_*a.linear,factor_*a.constant,factor_*a.rest};
    }
    if (op_ == Op::projection) {
      const auto a = left_->split(z,other);
      return {projected(a.linear),projected(a.constant),projected(a.rest)};
    }
    if constexpr (scalar) {
      if (op_ == Op::inverse && left_->op_ == Op::compose && left_->left_->proper()) {
        // G(q(z))^-1: split the argument too, so both q and the static
        // shift can cancel before rounding away the bath tail.
        const auto q = left_->right_->split(z,other);
        const auto w = other ? (*left_->right_)(z) : q.linear*z+q.constant+q.rest;
        const auto u = other ? (*left_->right_)(*other) : w;
        if (left_->left_->far(w) && left_->left_->far(u)) {
          const auto v = left_->left_->inverse().split(w,other ? std::optional{u} : std::nullopt);
          if (other) return {v.linear*q.linear,0.,v.linear*q.rest+v.rest*(q.linear+q.rest)};
          return {v.linear*q.linear,v.linear*q.constant+v.constant,v.linear*q.rest+v.rest};
        }
      }
    }
    auto unsplit = [&]() -> Split { return {zero(),zero(),other ? divided(z,*other) : evaluate(z)}; };
    if (op_ == Op::inverse && left_->proper()) {
      const auto &s = left_->rep_->spectrum;
      const auto m = s.moment(0);
      if constexpr (!scalar) {
        if (!m.fullPivLu().isInvertible()) return unsplit();
      }
      if (!detail::zero(m)) {
        const double c = left_->expansion_center();
        const Value a = Ops::invert(m), first = s.moment_about(1,c);
        return {a,-a*first*a-c*a,left_->inverse_tail(z,other,a,first,c)};
      }
    }
    return unsplit();
  }
  // Use the same origin for a displaced spectrum in the Laurent
  // recurrence and in the test for the high-frequency representation.
  std::pair<double,double> spectral_range() const {
    double l = std::numeric_limits<double>::infinity(), r = -l;
    for (const auto &p : rep_->spectrum.poles()) if (!detail::zero(p.weight)) {
      l = std::min(l,p.energy);
      r = std::max(r,p.energy);
    }
    for (const auto &b : rep_->spectrum.bands()) b.panels([&](size_t j, double a, double u) {
      if (detail::zero(b.density[j-1]) && detail::zero(b.density[j])) return;
      l = std::min(l,a);
      r = std::max(r,u);
    });
    return {l,r};
  }
  double expansion_center() const {
    const auto [l,r] = spectral_range();
    return l <= r ? detail::jacobi_origin(l,r) : 0.;
  }
  bool far(Complex z) const {
    if (rep_) {
      const auto [l,r] = spectral_range();
      if (l > r || std::abs(z)/2 > std::max(std::abs(l),std::abs(r))) return true;
      const double c = detail::jacobi_origin(l,r);
      // Near a displaced pole the affine terms of the inverse itself
      // nearly cancel; keep the local inverse there, even for zero width.
      return c && std::abs(z-c)/2 > std::max({c-l,r-c,std::abs(c)/4});
    }
    return left_->far(z) && (!right_ || right_->far(z));
  }
  // At a threshold the constant parts of z-level and Delta can cancel
  // exactly. Keep the two small variations separate until after summing
  // those constants, even for a lazy linear combination of spectra.
  bool common_node(Complex z, std::optional<double> &node) const requires scalar {
    if (rep_) {
      const auto &s = rep_->spectrum;
      if (s.bands().empty()) return true;
      const auto e = detail::nearby_node(s.bands(),s.poles(),z,true);
      if (!e || (node && node != e)) return false;
      node = e;
      return true;
    }
    if (op_ == Op::scale) return left_->common_node(z,node);
    return (op_ == Op::sum || op_ == Op::difference) && left_->common_node(z,node) && right_->common_node(z,node);
  }
  bool local_sum(Complex z, std::optional<double> e, Complex scale, detail::Sum &sum) const requires scalar {
    if (rep_) {
      const auto &s = rep_->spectrum;
      if (!s.bands().empty() || !s.poles().empty()) {
        if (!e) return false;
        if (s.bands().empty()) for (auto p : s.poles())
          if (p.weight != 0. && std::abs(p.energy-*e) <= 4*std::abs(z-*e)) return false;
        detail::add_node_value(sum,s,*e,scale);
        if (z != *e) sum += scale*(z-*e)*detail::deflated(s.bands(),s.poles(),*e,z);
      }
      sum += scale*rep_->constant;
      sum += scale*rep_->linear*z;
      return true;
    }
    if (op_ == Op::scale) return left_->local_sum(z,e,scale*factor_,sum);
    return left_->local_sum(z,e,scale,sum) && right_->local_sum(z,e,op_ == Op::sum ? scale : -scale,sum);
  }
  Value evaluate(Complex z) const {
    if constexpr (scalar) {
      if ((rep_ && !proper()) || op_ == Op::sum || op_ == Op::difference) {
        detail::Sum sum;
        std::optional<double> e;
        if (common_node(z,e) && local_sum(z,e,1.,sum)) return sum.value();
      }
    }
    if (rep_) return rep_->linear*z+rep_->constant+rep_->spectrum(z);
    if (op_ == Op::product) return left_->evaluate(z)*right_->evaluate(z);
    if (op_ == Op::projection) return projected(left_->evaluate(z));
    if (op_ == Op::scale) return factor_*left_->evaluate(z);
    if (op_ == Op::inverse) {
      if (left_->invertible_residue(z)) return zero();
      return Ops::invert(left_->evaluate(z));
    }
    if constexpr (scalar) {
      if (op_ == Op::compose) return (*left_)((*right_)(z));
    }
    if (far(z)) {
      const auto v = split(z);
      return v.linear*z+v.constant+v.rest;
    }
    if (op_ == Op::difference && left_->op_ == Op::inverse && right_->op_ == Op::inverse &&
        z.imag() != 0.)
      return Ops::difference(left_->left_->evaluate(z),right_->left_->evaluate(z));
    if (op_ == Op::sum) return left_->evaluate(z)+right_->evaluate(z);
    return left_->evaluate(z)-right_->evaluate(z);
  }

  std::vector<Value> spectral_series(unsigned count, double center) const {
    std::vector<Value> r{rep_->linear,rep_->constant};
    const auto &s = rep_->spectrum;
    if (s.bands().empty() && s.poles().empty()) r.resize(count,zero());
    else for (unsigned j = 2; j < count; ++j) r.push_back(s.moment_about(j-2,center));
    return r;
  }

  // Laurent coefficients in descending powers z, 1, 1/z, ... . The
  // recurrence multiplies on the left; matrix coefficients need not commute.
  std::vector<Value> series(unsigned count) const {
    if (rep_) return spectral_series(count,0.);
    if (op_ == Op::inverse) {
      if constexpr (scalar) if (left_->op_ == Op::compose && left_->left_->proper())
        return left_->left_->inverse()(*left_->right_).series(count);
      // Invert a displaced spectrum in powers of 1/(z-c), where powers
      // of the bandwidth are resolved even when c^2 dwarfs the variance.
      const double center = left_->proper() ? left_->expansion_center() : 0.;
      const auto a = center ? left_->spectral_series(count+2,center) : left_->series(count+2);
      unsigned k = 0;
      while (k < 3 && detail::zero(a[k])) ++k;
      if (k == 3) throw std::domain_error("Inverse grows faster than a linear polynomial");
      std::vector<Value> r(count,zero());
      const auto lead = 2-k;
      if (lead >= count) return r;
      r[lead] = Ops::invert(a[k]);
      for (unsigned j = lead+1; j < count; ++j) {
        Value sum = zero();
        for (unsigned i = 1; i <= j-lead; ++i) sum += a[k+i]*r[j-i];
        r[j] = -r[lead]*sum;
      }
      if (center) {
        r[1] -= center*r[0];
        // Pascal translation of only the proper part, in descending
        // index order to keep the previous row intact.
        for (unsigned i = 2; i+1 < count; ++i)
          for (unsigned j = count-1; j > i; --j) r[j] += center*r[j-1];
      }
      return r;
    }
    if (op_ == Op::product) {
      const auto a = left_->series(count+1), b = right_->series(count+1);
      detail::require(detail::zero(Value(a[0]*b[0])),"Product grows faster than a linear polynomial");
      std::vector<Value> r(count,zero());
      for (unsigned j = 0; j < count; ++j)
        for (unsigned k = 0; k <= j+1; ++k) r[j] += a[k]*b[j+1-k];
      return r;
    }
    auto a = left_->series(count);
    if (op_ == Op::projection) {
      for (auto &v : a) v = projected(v);
      return a;
    }
    if (op_ == Op::scale) {
      for (auto &v : a) v *= factor_;
      return a;
    }
    const auto b = right_->series(count);
    if constexpr (scalar) {
      if (op_ == Op::compose) {
        detail::require(b[0] != 0.,"Composition requires an argument linear at infinity");
        const auto inv = right_->inverse().series(count);
        // Horner evaluation of the proper part in powers of 1/argument.
        std::vector<Value> r(count);
        for (unsigned k = count; k > 2; --k) {
          r[1] = a[k-1];
          for (unsigned j = count-1; j >= 2; --j) {
            r[j] = 0.;
            for (unsigned i = 2; i <= j; ++i) r[j] += inv[i]*r[j+1-i];
          }
        }
        r[1] = a[1];
        for (unsigned j = 0; j < count; ++j) r[j] += a[0]*b[j];
        return r;
      }
    }
    for (unsigned j = 0; j < count; ++j) a[j] += (op_ == Op::sum ? 1. : -1.)*b[j];
    return a;
  }

public:
  explicit GreenFunction(Measure spectrum, std::optional<Value> constant = {}, std::optional<Value> linear = {})
      : dim_(Ops::dimension(spectrum)) {
    auto c = constant.value_or(zero()), a = linear.value_or(zero());
    Ops::check(c,dim_);
    Ops::check(a,dim_);
    rep_ = std::make_shared<Representation>(std::move(spectrum),std::move(c),std::move(a));
  }
  explicit GreenFunction(Value constant, std::optional<Value> linear = {})
      : GreenFunction(Ops::empty(Ops::dimension(constant)),constant,std::move(linear)) {}
  static GreenFunction frequency() requires scalar { return Self(Complex{},1.); }
  static GreenFunction frequency(int dimension) requires (!scalar) {
    detail::require(dimension > 0,"Expected a positive orbital count");
    return Self(Ops::empty(dimension),{},Ops::identity(dimension));
  }
  int dimension() const { return dim_; }
  bool is_spectral() const { return bool(rep_); }
  Value linear() const { return representation().linear; }
  Value constant() const { return representation().constant; }
  const Measure &spectrum() const & { return representation().spectrum; }
  Measure spectrum() && { return representation().spectrum; }

  Value operator()(Complex z) const {
    detail::require(detail::finite(z),"Nonfinite frequency");
    return checked(evaluate(z));
  }
  std::vector<Value> operator()(std::span<const Complex> points) const {
    detail::WarningBatch warnings;
    std::vector<Value> result;
    result.reserve(points.size());
    for (auto z : points) {
      warnings.index = result.size();
      result.push_back((*this)(z));
    }
    warnings.flush();
    return result;
  }
  std::vector<Value> operator()(std::span<const double> points) const {
    return (*this)(std::vector<Complex>(points.begin(),points.end()));
  }
  GreenFunction operator()(const GreenFunction &argument) const requires scalar {
    return Self(Op::compose,*this,argument);
  }
  GreenFunction inverse() const {
    return op_ == Op::inverse ? *left_ : Self(Op::inverse,*this);
  }
  Value divided_difference(Complex z, Complex w) const {
    detail::require(detail::finite(z) && detail::finite(w),"Nonfinite divided difference argument");
    if (z.imag() == 0.) z.imag(0.);
    if (w.imag() == 0.) w.imag(0.);
    return checked(divided(z,w));
  }
  Value derivative(Complex z) const { return divided_difference(z,z); }
  GreenFunction adjoint() const { return mapped(Map::adjoint); }
  GreenFunction transpose() const requires (!scalar) { return mapped(Map::transpose); }
  GreenFunction reflected() const { return mapped(Map::reflect); }
  GreenFunction project(const Value &u) const requires (!scalar) {
    detail::require(u.rows() == dim_ && u.cols() && u.cols() <= dim_ && u.allFinite() &&
                    (u.adjoint()*u-Ops::identity(int(u.cols()))).stableNorm() <= 1e-12*dim_,
                    "Projection requires orthonormal columns");
    Self r(Op::projection,*this);
    r.dim_ = int(u.cols());
    r.basis_ = std::make_shared<Value>(u);
    if (!rep_) return r;
    auto bands = spectrum().bands();
    auto poles = spectrum().poles();
    for (auto &b : bands) for (auto &a : b.density) a = r.projected(a);
    for (auto &p : poles) p.weight = r.projected(p.weight);
    return Self(Ops::make(std::move(bands),std::move(poles),r.dim_),r.projected(constant()),r.projected(linear()));
  }
  GreenFunction schur_complement(std::span<const int> keep) const requires (!scalar) {
    // Pad the discarded block by I on the retained subspace. This requires
    // only D to be invertible, even at a zero of A-B D^{-1} C.
    detail::require(!keep.empty() && keep.size() <= size_t(dim_),"Invalid retained block size");
    Value u = Value::Zero(dim_,keep.size()), q = Ops::identity(dim_);
    for (size_t j = 0; j < keep.size(); ++j) {
      const int i = keep[j];
      detail::require(i >= 0 && i < dim_ && q(i,i) != 0.,"Invalid or duplicate orbital");
      u(i,j) = 1.;
      q(i,i) = 0.;
    }
    const Self a(q), p(Value(Ops::identity(dim_)-q));
    return (*this-(*this)*a*(a*(*this)*a+p).inverse()*a*(*this)).project(u);
  }
  GreenFunction operator*(const Self &g) const { return Self(Op::product,*this,g); }
  GreenFunction operator*(const Value &c) const requires (!scalar) { return *this*Self(c); }
  friend Self operator*(const Value &c, const Self &g) requires (!scalar) { return Self(c)*g; }
  GreenFunction operator+(const Self &g) const { return Self(Op::sum,*this,g); }
  GreenFunction operator-(const Self &g) const { return Self(Op::difference,*this,g); }
  GreenFunction operator-() const { return *this*(-1.); }
  GreenFunction operator+(Complex c) const { return *this+Self(Value(c*Ops::identity(dim_))); }
  GreenFunction operator-(Complex c) const { return *this+(-c); }
  GreenFunction operator+(const Value &c) const requires (!scalar) { return *this+Self(c); }
  GreenFunction operator-(const Value &c) const requires (!scalar) { return *this-Self(c); }
  GreenFunction operator*(Complex c) const {
    detail::require(detail::finite(c),"Invalid Green function scale");
    if (c == 1.) return *this;
    if (c == 0.) return Self(zero());
    Self r(Op::scale,*this);
    r.factor_ = c;
    return r;
  }
  GreenFunction operator/(Complex c) const { return *this*detail::inverse(c); }
  friend Self operator+(Complex c, const Self &g) { return g+c; }
  friend Self operator-(Complex c, const Self &g) { return -g+c; }
  friend Self operator*(Complex c, const Self &g) { return g*c; }
  friend Self operator/(Complex c, const Self &g) { return g.inverse()*c; }
  friend Self operator+(const Value &c, const Self &g) requires (!scalar) { return g+c; }
  friend Self operator-(const Value &c, const Self &g) requires (!scalar) { return -g+c; }

  std::vector<Value> high_frequency(unsigned moments = 2) const {
    detail::require(moments <= 33,"At most 33 spectral moments");
    auto a = series(moments+2);
    for (const auto &v : a) Ops::check(v,dim_);
    return a;
  }
  RealFrequencyGF to_real(std::vector<double> omega, double eta = 0.,
                          Statistics statistics = Statistics::fermion) const requires scalar {
    detail::check_grid(omega);
    detail::require(eta >= 0 && std::isfinite(eta),"Invalid retarded offset");
    auto v = detail::sample<double>(omega,[&](double w) { return (*this)(Complex(w,eta)); });
    return RealFrequencyGF(std::move(omega),std::move(v),statistics,eta);
  }
  MatsubaraGF to_iw(int count, double beta, Statistics statistics = Statistics::fermion) const requires scalar {
    const auto iw = matsubara_grid(count,beta,statistics,true);
    std::vector<double> omega;
    for (auto z : iw) omega.push_back(z.imag());
    return MatsubaraGF(omega,(*this)(iw),beta,statistics);
  }

  GreenFunction decompose(std::span<const double> grid = {}) const {
    return decomposition(grid,{});
  }
  GreenFunction decompose_adaptive(std::span<const double> grid = {}, double atol = 1e-8,
                                   double rtol = 1e-5, size_t max_points = 100000) const {
    if (!grid.empty()) detail::check_grid(grid);
    return decomposition(grid,detail::Accuracy(atol,rtol,max_points));
  }

private:
  GreenFunction decomposition(std::span<const double> grid, const std::optional<detail::Accuracy> &adaptive) const {
    if (rep_) return *this;
    if (op_ == Op::product) throw std::domain_error("Products may contain higher-order poles");
    if (op_ == Op::compose) throw std::domain_error("No spectral decomposition of a general composition");
    const auto a = left_->decomposition(grid,adaptive);
    if constexpr (!scalar) if (op_ == Op::projection) return a.project(*basis_);
    if (op_ == Op::scale)
      return Self(a.spectrum()*factor_,Value(a.constant()*factor_),Value(a.linear()*factor_));
    if (op_ == Op::sum || op_ == Op::difference) {
      const auto b = right_->decomposition(grid,adaptive);
      const double sign = op_ == Op::sum ? 1. : -1.;
      return Self((a.spectrum()+b.spectrum()*sign).merge_poles(),
                  Value(a.constant()+sign*b.constant()),Value(a.linear()+sign*b.linear()));
    }
    const auto &s = a.spectrum();
    if (s.bands().empty() && s.poles().empty()) {
      if (detail::zero(a.linear())) return Self(Ops::invert(a.constant()));
      if constexpr (scalar) {
        const auto root = -a.constant()/a.linear();
        detail::require(root.imag() == 0.,"Affine inverse has a non-real pole");
        return Self(Spectrum::from_poles({{root.real(),Ops::invert(a.linear())}}));
      }
    }
    const bool dyson = detail::zero(Value(a.linear()-Ops::identity(dim_)));
    detail::require(a.proper() || dyson,"Expected a pure spectral input or a Dyson denominator");
    const Value slope = dyson ? zero() : Ops::invert(s.moment(0));
    const double origin = dyson ? 0. : a.expansion_center();
    const Value offset = dyson ? zero() : Value(-slope*s.moment_about(1,origin)*slope-origin*slope);
    std::vector<InverseZero> roots;
    auto poles = [&] {
      if constexpr (scalar) {
        if (adaptive) roots = dyson ? embedded_zeros(s*(-1.),-a.constant().real()) : embedded_zeros(s);
        auto p = dyson ? Ops::dyson_poles(a.constant(),s,roots) : Ops::poles(s,roots);
        for (const auto &q : roots) if (q.weight) p.push_back({q.energy,dyson ? q.weight : -q.weight});
        std::sort(p.begin(),p.end(),[](auto p, auto q) { return p.energy < q.energy; });
        return p;
      } else return dyson ? Ops::dyson_poles(a.constant(),s) : Ops::poles(s);
    }();
    const auto inv = a.inverse();
    auto bands = detail::inverse_bands(s,grid,[&](double e) { return inv(e); },adaptive,roots,dyson);
    auto measure = Ops::make(std::move(bands),std::move(poles),dim_);
    if (adaptive && !measure.bands().empty()) {
      // Local probes can miss a very narrow peak. Check the integrated
      // weight independently against the Laurent coefficient.
      Value target = Ops::identity(dim_);
      if (!dyson) {
        // The 1/z coefficient is invariant under translation. Form it
        // about the band center to avoid cancellation of raw O(E^2) terms.
        const Value mean = s.moment(1)*slope;
        double center;
        if constexpr (scalar) center = mean.real();
        else center = mean.trace().real()/dim_;
        const Value first = s.moment_about(1,center);
        target = slope*(first*slope*first-s.moment_about(2,center))*slope;
      }
      double width = 0;
      for (const auto &b : measure.bands()) width += b.window.second-b.window.first;
      const Value error = measure.moment(0)-target;
      if (detail::magnitude(error) > 16*(adaptive->atol*width+
          (adaptive->rtol+detail::resolution)*detail::magnitude(target)))
        throw std::runtime_error("Unresolved inverse spectral weight; seed the mesh near resonances");
    }
    return Self(std::move(measure),offset,slope);
  }
};

using GF = GreenFunction<Spectrum>;

} // namespace zeleno
