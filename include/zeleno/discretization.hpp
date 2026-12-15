// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once

#include "dyson.hpp"

namespace zeleno {

// Each connected nonempty part of a bin gets its own centroid. In
// particular, no representative level is put in an insulating gap.
inline Spectrum discretize(const Spectrum &s, std::span<const double> edges) {
  detail::positive_measure(s);
  detail::check_grid(edges);
  auto lines = s.poles();
  struct Cell {
    double l, r, center;
    detail::Sum mass, first;
  };
  std::vector<Cell> cells;
  for (auto [l,r] : s.continuum_support()) {
    detail::require(edges.front() <= l && edges.back() >= r,"Bins must cover the continuum");
    for (auto it = std::upper_bound(edges.begin(),edges.end(),l); l < r; ++it) {
      const double u = std::min(*it,r);
      cells.push_back({l,u,std::midpoint(l,u),{},{}});
      l = u;
    }
  }
  for (const auto &band : s.bands()) {
    const auto d = detail::slopes(band.grid,band.density,band.interpolation);
    auto it = cells.begin();
    band.panels([&](size_t j, double l, double r) {
      if (band.density[j-1] == 0. && band.density[j] == 0.) return;
      const auto p = detail::piece(band,d,j,l,r);
      while (it != cells.end() && it->r <= l) ++it;
      for (; it != cells.end() && it->l < r; ++it) {
        const auto q = p.clip(std::max(it->l,l),std::min(it->r,r));
        it->mass += detail::band_moment(band,q,0,1.,0.);
        it->first += detail::band_moment(band,q,1,it->r-it->l,it->center);
        if (it->r > r) break;
      }
    });
  }
  for (const auto &c : cells) {
    const double w = c.mass.value().real();
    if (w == 0.) continue;
    const double e = std::fma(c.r-c.l,c.first.value().real()/w,c.center);
    detail::require(w > 0 && c.l <= e && e <= c.r,"Unresolved bath centroid");
    lines.push_back({e,w});
  }
  return Spectrum::from_poles(std::move(lines)).merge_poles();
}

inline std::vector<double> logarithmic_grid(double bandwidth, double lambda, unsigned shells, double twist = 1.) {
  detail::require(bandwidth > 0 && std::isfinite(bandwidth) && lambda > 1 && std::isfinite(lambda) &&
                  shells > 0 && twist > 0 && twist <= 1,"Invalid logarithmic mesh");
  std::vector<double> x{-bandwidth};
  for (unsigned j = 0; j < shells; ++j) {
    const double v = -bandwidth*std::exp(-(j+twist)*std::log(lambda));
    detail::require(x.back() < v && v < 0,"Unresolved logarithmic shell");
    x.push_back(v);
  }
  x.push_back(0);
  for (size_t j = x.size()-1; j > 0; --j) x.push_back(-x[j-1]);
  detail::check_grid(x);
  return x;
}

namespace detail {
// A common offset helps for a narrow displaced band, but subtracting
// a band midpoint from logarithmic levels near zero destroys their spacing.
inline double jacobi_origin(double low, double high) {
  return low > high/2 || high < low/2 ? std::midpoint(low,high) : 0.;
}

// Implicit shifted QL for a real Jacobi matrix. Accumulate only the
// first row of the orthogonal transformation: its squares are the weights.
inline Spectrum jacobi_spectrum(double mass, std::vector<double> a, std::vector<double> b) {
  const size_t n = a.size();
  const auto [low,high] = std::minmax_element(a.begin(),a.end());
  const double center = jacobi_origin(*low,*high);
  double scale = std::max(*high-center,center-*low);
  for (double t : b) scale = std::max(scale,t);
  if (!scale) return Spectrum::from_poles({{center,mass}});
  for (auto &v : a) v = (v-center)/scale;
  for (auto &v : b) v /= scale;
  // Deflate from the small energy scale on a logarithmic chain. Starting
  // at the wide end can perturb the smallest levels by epsilon*bandwidth.
  const bool reverse = !b.empty() && b.back() < b.front();
  if (reverse) {
    std::reverse(a.begin(),a.end());
    std::reverse(b.begin(),b.end());
  }
  b.push_back(0);
  std::vector<double> u(n);
  u[reverse ? n-1 : 0] = 1;
  for (size_t l = 0; l+1 < n; ++l) {
    for (int step = 0;; ++step) {
      size_t r = l;
      while (r+1 < n && std::abs(b[r]) > std::numeric_limits<double>::epsilon()*
                                           (std::abs(a[r])+std::abs(a[r+1]))) ++r;
      if (r == l) break;
      if (step == 80) throw std::runtime_error("Tridiagonal QL iteration failed to converge");
      const double d = (a[l+1]-a[l])/2;
      const double shift = b[l]*(b[l]/(d+std::copysign(std::hypot(d,b[l]),d)));
      double g = (a[r]-a[l])+shift, c = 1, s = 1, correction = 0;
      for (size_t k = r; k > l; --k) {
        const double f = s*b[k-1], h = c*b[k-1];
        b[k] = std::hypot(g,f);
        s = b[k] ? f/b[k] : 0.;
        c = b[k] ? g/b[k] : 1.;
        g = a[k]-correction;
        const double v = (a[k-1]-g)*s+2*c*h;
        correction = s*v;
        a[k] = g+correction;
        g = c*v-h;
        const double old = u[k];
        u[k] = s*u[k-1]+c*old;
        u[k-1] = c*u[k-1]-s*old;
      }
      a[l] -= correction;
      b[l] = g;
      b[r] = 0;
    }
  }
  std::vector<Pole> lines;
  for (size_t i = 0; i < n; ++i) lines.push_back({std::fma(scale,a[i],center),mass*u[i]*u[i]});
  return Spectrum::from_poles(std::move(lines)).merge_poles();
}

// A positive auxiliary quadrature defines the discrete inner product.
// Integrate regular panels through degree 2*n-1 plus the cubic prefactor.
// On singular panels oversample the double-exponential rule to resolve
// oscillations of the orthogonal polynomials as well as the total weight.
inline std::vector<Pole> quadrature_nodes(const Spectrum &s, size_t n) {
  if (s.bands().empty()) return s.merge_poles().poles();
  require(n > 0 && n <= 1024,"Specify 1 to 1024 chain sites for a continuum");
  std::vector<double> off;
  for (double j = 1; j < n+2; ++j) off.push_back(j/std::sqrt(4*j*j-1));
  const auto rule = jacobi_spectrum(2.,std::vector<double>(n+2),off);
  auto nodes = s.poles();
  for (const auto &band : s.bands()) {
    const auto slopes_ = slopes(band.grid,band.density,band.interpolation);
    band.panels([&](size_t j, double l, double r) {
      const auto p = piece(band,slopes_,j,l,r);
      if (band.regular()) {
        for (auto [e,w] : rule.poles()) {
          const double t = (1+e)/2;
          nodes.push_back({std::lerp(l,r,t),w*((r-l)/2)*p.at(t,(1-e)/2)});
        }
      } else {
        std::vector<std::pair<double,double>> table;
        edge_integral(band,l,r,[&](double u, double v, double w, double) {
          return w*p.at(u/(r-l),v/(r-l));
        },0.,0.,0.,1.,0.,std::min(.125,.5/n),&table);
        for (auto [e,w] : table) nodes.push_back({e,w});
      }
    });
  }
  return Spectrum::from_poles(std::move(nodes)).merge_poles().poles();
}
} // namespace detail

class JacobiChain {
  double mass_;
  std::vector<double> onsite_, hopping_;

public:
  JacobiChain(double mass, std::vector<double> onsite, std::vector<double> hopping)
      : mass_(mass), onsite_(std::move(onsite)), hopping_(std::move(hopping)) {
    detail::require(mass > 0 && std::isfinite(mass) && onsite_.size() == hopping_.size()+1,
                    "Expected positive weight, N levels and N-1 hoppings");
    for (double e : onsite_) detail::require(std::isfinite(e),"Nonfinite site energy");
    for (double t : hopping_) detail::require(t > 0 && std::isfinite(t),"Expected positive finite hoppings");
  }
  double mass() const { return mass_; }
  const auto &onsite() const { return onsite_; }
  const auto &hopping() const { return hopping_; }
  Complex operator()(Complex z) const {
    detail::require(detail::finite(z),"Invalid frequency");
    Complex tail = 0.;
    for (size_t k = hopping_.size(); k > 0; --k) {
      const Complex den = z-onsite_[k]-tail;
      if (den == 0.) {
        // A pole of this subchain is a zero one level higher.
        if (k == 1) return 0.;
        --k;
        tail = 0.;
      } else {
        const double t = hopping_[k-1];
        tail = detail::checked(t*(t/den));
      }
    }
    const auto den = z-onsite_.front()-tail;
    if (den == 0.) throw std::domain_error("Pole of continued fraction");
    return detail::checked(mass_/den);
  }
  Spectrum spectrum() const { return detail::jacobi_spectrum(mass_,onsite_,hopping_); }
  JacobiChain truncated(size_t sites) const {
    detail::require(sites && sites <= onsite_.size(),"Invalid chain truncation");
    return {mass_,{onsite_.begin(),onsite_.begin()+sites},{hopping_.begin(),hopping_.begin()+(sites-1)}};
  }
};

inline JacobiChain to_chain(const Spectrum &s, size_t sites = 0) {
  detail::positive_measure(s);
  const auto nodes = detail::quadrature_nodes(s,sites);
  const size_t n = nodes.size();
  if (!sites) sites = n;
  detail::require(sites && sites <= n,"Insufficient distinct levels for requested chain length");
  const double center = detail::jacobi_origin(nodes.front().energy,nodes.back().energy);
  const double scale = std::max(center-nodes.front().energy,nodes.back().energy-center);
  using Vector = std::vector<double>;
  Vector x(n), v(n), a, b;
  detail::Sum mass;
  for (size_t j = 0; j < n; ++j) {
    const auto [e,w] = nodes[j];
    detail::require(w.real() > 0 && w.imag() == 0,"Nonpositive quadrature weight");
    mass += w;
    x[j] = scale ? (e-center)/scale : 0.;
    v[j] = std::sqrt(w.real());
  }
  const double weight = mass.value().real();
  for (auto &t : v) t /= std::sqrt(weight);
  std::vector<Vector> basis;
  // Two passes of modified Gram-Schmidt suppress duplicate Ritz levels
  // when the bath weights or level spacings differ by many decades.
  for (size_t k = 0; k < sites; ++k) {
    basis.push_back(v);
    detail::Sum mean;
    for (size_t j = 0; j < n; ++j) mean += x[j]*v[j]*v[j];
    const double alpha = mean.value().real();
    a.push_back(std::fma(scale,alpha,center));
    if (k+1 == sites) break;
    for (size_t j = 0; j < n; ++j) v[j] *= x[j]-alpha;
    for (int pass = 0; pass < 2; ++pass) for (const auto &q : basis) {
      detail::Sum dot;
      for (size_t j = 0; j < n; ++j) dot += v[j]*q[j];
      const double d = dot.value().real();
      for (size_t j = 0; j < n; ++j) v[j] = std::fma(-d,q[j],v[j]);
    }
    double norm = 0;
    for (double t : v) norm = std::hypot(norm,t);
    if (!(norm > 0)) throw std::runtime_error("Lanczos breakdown: unresolved bath levels");
    b.push_back(scale*norm);
    for (auto &t : v) t /= norm;
  }
  return {weight,std::move(a),std::move(b)};
}

inline Spectrum gauss_quadrature(const Spectrum &s, size_t count) {
  detail::require(count > 0,"Expected a positive quadrature order");
  return to_chain(s,count).spectrum();
}

} // namespace zeleno
