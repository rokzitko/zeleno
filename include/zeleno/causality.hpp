// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once

#include "diagnostics.hpp"
#include "gf.hpp"

namespace zeleno {
namespace detail {

// Cyclic Hermitian Jacobi for the small dense consistency tests. Phase
// the first column of each pair before applying a real plane rotation.
inline double minimum_eigenvalue(std::vector<Complex> a, size_t n, std::span<Complex> direction = {}) {
  double scale = 0.;
  for (auto v : a) scale = std::max(scale,magnitude(v));
  if (!scale) {
    if (!direction.empty()) {
      std::fill(direction.begin(),direction.end(),0.);
      direction[0] = 1.;
    }
    return 0.;
  }
  for (auto &v : a) v /= scale;
  // Store eigenvectors in rows only when a direction is requested.
  std::vector<Complex> vectors;
  if (!direction.empty()) {
    vectors.resize(n*n);
    for (size_t i = 0; i < n; ++i) vectors[i*n+i] = 1.;
  }
  for (int sweep = 0; sweep < 64; ++sweep) {
    bool done = true;
    for (size_t p = 0; p < n; ++p) for (size_t q = p+1; q < n; ++q) {
      const auto z = a[p*n+q];
      const double r = std::abs(z);
      if (r <= std::numeric_limits<double>::epsilon()) continue;
      done = false;
      const auto phase = z/r;
      const double d = (a[q*n+q]-a[p*n+p]).real()/2;
      const double t = r/(d+std::copysign(std::hypot(d,r),d));
      const double c = 1/std::hypot(1.,t), s = t*c;
      for (size_t k = 0; k < n; ++k) if (k != p && k != q) {
        const auto x = a[k*n+p]*phase, y = a[k*n+q];
        a[k*n+p] = c*x-s*y;
        a[k*n+q] = s*x+c*y;
        a[p*n+k] = std::conj(a[k*n+p]);
        a[q*n+k] = std::conj(a[k*n+q]);
      }
      if (!direction.empty()) for (size_t k = 0; k < n; ++k) {
        const auto x = vectors[p*n+k]*phase, y = vectors[q*n+k];
        vectors[p*n+k] = c*x-s*y;
        vectors[q*n+k] = s*x+c*y;
      }
      a[p*n+p] -= t*r;
      a[q*n+q] += t*r;
      a[p*n+q] = a[q*n+p] = 0.;
    }
    if (done) {
      size_t i = 0;
      for (size_t k = 1; k < n; ++k) if (a[k*n+k].real() < a[i*n+i].real()) i = k;
      if (!direction.empty()) {
        double norm = 0.;
        for (size_t k = 0; k < n; ++k) norm += std::norm(vectors[i*n+k]);
        const double inv = 1./std::sqrt(norm);
        for (size_t k = 0; k < n; ++k) direction[k] = vectors[i*n+k]*inv;
      }
      return checked(a[i*n+i].real()*scale).real();
    }
  }
  throw std::runtime_error("Causality eigensystem did not converge");
}

template<class V>
size_t check_data(std::span<const V> values, std::span<const double> errors, double atol) {
  require(!values.empty() && (errors.empty() || errors.size() == values.size()) &&
          atol >= 0 && std::isfinite(atol),"Invalid consistency data, errors or tolerance");
  for (double e : errors) require(e >= 0 && std::isfinite(e),"Expected finite nonnegative absolute errors");
  size_t d = 1;
  if constexpr (!std::same_as<V,Complex>) d = values.front().rows();
  for (const auto &v : values) {
    if constexpr (std::same_as<V,Complex>) require(finite(v),"Nonfinite consistency data");
    else require(d && size_t(v.rows()) == d && size_t(v.cols()) == d && v.allFinite(),
                 "Expected finite square blocks of equal dimension");
  }
  return d;
}

template<class V>
Complex entry(const V &v, size_t i, size_t j) {
  if constexpr (std::same_as<V,Complex>) return v;
  else return v(i,j);
}

// A signed divided difference divided by the 1-norm of its weights on
// -Im G, together with the corresponding weighted magnitudes and errors.
// Only the norm needs an extended exponent range.
struct StieltjesRow {
  double value, scale, error, norm;
  int exponent;
};

inline StieltjesRow stieltjes_step(StieltjesRow a, StieltjesRow b, double lo, double hi) {
  // Left minus right: the shared coefficients reinforce one another.
  // The new norm is (norm_left + norm_right)/(hi^2-lo^2).
  const int e = std::max(a.exponent,b.exponent);
  const double sum = std::ldexp(a.norm,a.exponent-e)+std::ldexp(b.norm,b.exponent-e);
  auto mean = [&](double x, double y) {
    // Apply the exponents last: a tiny relative weight can multiply a
    // large sample. The exact weighted mean lies between the inputs.
    int i, j;
    const double u = std::frexp(x,&i)*(a.norm/sum), v = std::frexp(y,&j)*(b.norm/sum);
    const double r = std::ldexp(u,i+a.exponent-e)+std::ldexp(v,j+b.exponent-e);
    return std::clamp(r,std::min(x,y),std::max(x,y));
  };
  int i, j, k;
  const double gap = std::frexp(hi-lo,&i)*std::frexp(hi,&j)*(1+lo/hi);
  const double norm = std::frexp(sum/gap,&k);
  return {mean(a.value,-b.value),mean(a.scale,b.scale),mean(a.error,b.error),norm,e-i-j+k};
}

inline Finding stieltjes_test(std::span<const double> eta, std::span<const StieltjesRow> row,
                              size_t order, bool product, double atol) {
  size_t worst = 0;
  int severity = -1;
  double tolerance = 0.;
  for (size_t i = 0; i < row.size(); ++i) {
    const auto &r = row[i];
    const double eps = 16.*order*std::numeric_limits<double>::epsilon();
    const double tol = atol+eps*r.scale+eps*r.error+4.*order*std::numeric_limits<double>::denorm_min();
    const int level = r.value < -r.error-tol ? 2 : r.value < r.error-tol ? 1 : 0;
    if (level > severity || (level == severity && r.value < row[worst].value)) {
      worst = i;
      severity = level;
      tolerance = tol;
    }
  }
  const auto status = severity == 2 ? Status::fail : severity == 1 ? Status::inconclusive : Status::pass;
  std::ostringstream note;
  note << "Normalized margin on indices " << worst << " to " << worst+order
       << "; input bound " << row[worst].error << ", numerical tolerance " << tolerance;
  const std::string name = !order ? "Spectral sign" : (product ? "Product " : "Quotient ")+std::to_string(order);
  return {name,status,row[worst].value,0.,eta[worst],note.str()};
}

// A row-sum perturbation bound on the matrix of block norms bounds the
// spectral norm of the entire perturbation, including correlated errors.
template<class F, class E>
Finding positivity(std::string name, size_t count, size_t d, F value, E error, double atol) {
  const size_t n = count*d;
  require(n && n <= std::vector<Complex>().max_size()/n,"Consistency matrix too large");
  std::vector<Complex> a(n*n);
  double bound = 0., formation = 0., norm = 0.;
  for (size_t i = 0; i < count; ++i) {
    double row = 0., rounding = 0.;
    for (size_t j = 0; j < count; ++j) {
      const auto [input,arithmetic] = error(i,j);
      row += input;
      rounding += arithmetic;
      for (size_t p = 0; p < d; ++p) for (size_t q = 0; q < d; ++q)
        a[(i*d+p)*n+j*d+q] = value(i,j,p,q);
    }
    bound = std::max(bound,checked(row).real());
    formation = std::max(formation,checked(rounding).real());
  }
  for (size_t i = 0; i < n; ++i) {
    double row = 0.;
    for (size_t j = 0; j < n; ++j) row += std::abs(a[i*n+j]);
    norm = std::max(norm,checked(row).real());
  }
  const double v = minimum_eigenvalue(std::move(a),n);
  const double tol = atol+32*n*std::numeric_limits<double>::epsilon()*norm;
  // A small *assembled* matrix can be the difference of large terms.
  // In that case a negative result beyond the eigensolver tolerance
  // alone is insufficient evidence of a violation.
  const auto status = v < -bound-formation-tol ? Status::fail : v < bound-tol ? Status::inconclusive : Status::pass;
  std::ostringstream note;
  note << "Minimum eigenvalue; input perturbation bound " << bound << ", formation roundoff " << formation
       << ", numerical tolerance " << tol;
  return {std::move(name),status,v,0.,{},note.str()};
}

template<class V>
size_t check_pick_data(std::span<const Complex> z, std::span<const V> g, std::span<const double> errors, double atol) {
  const auto d = check_data(g,errors,atol);
  require(g.size() == z.size(),"Frequency and sample counts differ");
  for (auto w : z) require(finite(w) && w.imag() > 0,"Pick points must be in the upper half-plane");
  return d;
}

template<class V>
Finding pick_test(std::span<const Complex> z, std::span<const V> g, std::span<const double> errors, double atol) {
  const auto d = check_pick_data(z,g,errors,atol);
  std::vector<double> scale;
  for (const auto &v : g) scale.push_back(4*std::numeric_limits<double>::epsilon()*magnitude(v));
  return positivity("Pick matrix",g.size(),d,[&](size_t i, size_t j, size_t p, size_t q) {
    return (std::conj(entry(g[j],q,p))-entry(g[i],p,q))/(z[i]-std::conj(z[j]));
  },[&](size_t i, size_t j) {
    const double gap = std::abs(z[i]-std::conj(z[j]));
    // On a scalar diagonal the real part cancels identically.
    const double formation = i == j && d == 1 ? 0. : (scale[i]+scale[j])/gap;
    return std::pair{errors.empty() ? 0. : (errors[i]+errors[j])/gap,formation};
  },atol);
}

template<class V>
Report moment_tests(std::span<const V> m, std::optional<Interval> support, std::span<const double> errors, double atol) {
  const auto d = check_data(m,errors,atol), n = m.size();
  auto err = [&](size_t i) { return errors.empty() ? 0. : errors[i]; };
  Report out;
  std::vector<double> scale;
  for (size_t i = 0; i < n; ++i) {
    scale.push_back(4*std::numeric_limits<double>::epsilon()*magnitude(m[i]));
    double defect = 0.;
    for (size_t p = 0; p < d; ++p) for (size_t q = 0; q < d; ++q)
      defect = std::max(defect,std::abs(entry(m[i],p,q)-std::conj(entry(m[i],q,p)))/2);
    if (defect > atol)
      out.push_back({"Hermitian M"+std::to_string(i),defect > atol+err(i) ? Status::fail : Status::inconclusive,
                     defect,0.,{},"Largest anti-Hermitian entry"});
  }
  auto test = [&](std::string name, std::vector<double> poly) {
    out.push_back(positivity(name,(n+2-poly.size())/2,d,[&](size_t i, size_t j, size_t p, size_t q) {
      Sum v;
      for (size_t k = 0; k < poly.size(); ++k) {
        const auto &a = m[i+j+k];
        v += poly[k]*(.5*entry(a,p,q)+.5*std::conj(entry(a,q,p)));
      }
      return v.value();
    },[&](size_t i, size_t j) {
      double v = 0., formation = 0.;
      for (size_t k = 0; k < poly.size(); ++k) {
        v += std::abs(poly[k])*err(i+j+k);
        formation += std::abs(poly[k])*scale[i+j+k];
      }
      return std::pair{v,formation};
    },atol));
  };
  test("Hankel",{1.});
  if (support) {
    const auto [l,r] = *support;
    require(l < r && std::isfinite(r-l),"Expected a finite support interval");
    if (n%2 == 0) {
      test("Lower support",{-l,1.});
      test("Upper support",{r,-1.});
    } else if (n >= 3) test("Bounded support",{-l*r,l+r,-1.});
  }
  return out;
}

// Gram matrix of x^k and 1/(z_i-x) in the measure p(x) dA(x).
// R_k(z) = integral x^k dA(x)/(z-x) = z R_{k-1}(z) - M_{k-1}.
// The same recursion with absolute coefficients propagates norm bounds.
template<class V>
Report joint_tests(std::span<const Complex> z, std::span<const V> g, std::span<const V> m,
                   std::optional<Interval> support, std::span<const double> errors,
                   std::span<const double> moment_errors, double atol) {
  const size_t d = check_data(g,errors,atol);
  require(check_data(m,moment_errors,atol) == d,"Moment and frequency block dimensions differ");
  auto out = moment_tests(m,support,moment_errors,atol);
  out.push_back(pick_test(z,g,errors,atol));
  auto moment = [&](size_t k, size_t a, size_t b) {
    return .5*entry(m[k],a,b)+.5*std::conj(entry(m[k],b,a));
  };
  auto test = [&](std::string name, std::vector<double> p) {
    const size_t degree = p.size()-1, count = (m.size()+1-degree)/2;
    const size_t order = degree+(count ? count-1 : 0);
    auto mixed = [&](size_t i, size_t k, size_t a, size_t b) {
      Complex r = entry(g[i],a,b);
      Sum v;
      for (size_t j = 0; j <= k+degree; ++j) {
        if (j) r = z[i]*r-moment(j-1,a,b);
        if (j >= k) v += p[j-k]*r;
      }
      return v.value();
    };
    auto value = [&](size_t i, size_t j, size_t a, size_t b) {
      if (i < count && j < count) {
        Sum v;
        for (size_t k = 0; k <= degree; ++k) v += p[k]*moment(i+j+k,a,b);
        return v.value();
      }
      if (i < count) return std::conj(mixed(j-count,i,b,a));
      if (j < count) return mixed(i-count,j,a,b);
      i -= count;
      j -= count;
      return (std::conj(mixed(j,0,b,a))-mixed(i,0,a,b))/(z[i]-std::conj(z[j]));
    };
    const double eps = (8.+4.*order)*std::numeric_limits<double>::epsilon();
    auto bound = [&](size_t i, size_t j, bool rounding) {
      auto me = [&](size_t k) {
        return rounding ? eps*magnitude(m[k]) : moment_errors.empty() ? 0. : moment_errors[k];
      };
      auto re = [&](size_t l, size_t k) {
        double r = rounding ? eps*magnitude(g[l]) : errors.empty() ? 0. : errors[l], v = 0.;
        for (size_t h = 0; h <= k+degree; ++h) {
          if (h) r = std::abs(z[l])*r+me(h-1);
          if (h >= k) v += std::abs(p[h-k])*r;
        }
        return v;
      };
      if (i < count && j < count) {
        double v = 0.;
        for (size_t k = 0; k <= degree; ++k) v += std::abs(p[k])*me(i+j+k);
        return v;
      }
      if (i < count) return re(j-count,i);
      if (j < count) return re(i-count,j);
      i -= count;
      j -= count;
      return (re(i,0)+re(j,0))/std::abs(z[i]-std::conj(z[j]));
    };
    out.push_back(positivity(name,count+g.size(),d,value,[&](size_t i, size_t j) {
      return std::pair{bound(i,j,false),bound(i,j,true)};
    },atol));
  };
  test("Joint Gram",{1.});
  if (support) {
    const auto [l,r] = *support;
    test("Joint lower support",{-l,1.});
    test("Joint upper support",{r,-1.});
    if (m.size() >= 2) test("Joint bounded support",{-l*r,l+r,-1.});
  }
  return out;
}

template<class G, class V>
Report sample_tests(const G &g, std::span<const Complex> z, std::span<const V> values,
                    std::span<const double> errors, double atol) {
  const auto d = check_data(values,errors,atol);
  require(values.size() == z.size() && size_t(g.dimension()) == d,"Mismatched reference and samples");
  Report out;
  for (size_t i = 0; i < z.size(); ++i) {
    const V delta = g(z[i])-values[i];
    const double v = magnitude(delta), bound = atol+(errors.empty() ? 0. : errors[i]);
    out.push_back({"Sample "+std::to_string(i),v <= bound ? Status::pass : Status::fail,v,bound,
                   z[i].imag() ? z[i].imag() : z[i].real(),"Absolute discrepancy from supplied GF"});
  }
  return out;
}
} // namespace detail

inline Finding check_causality(std::span<const Complex> points, std::span<const Complex> values,
                               std::span<const double> errors = {}, double atol = 0.) {
  return detail::pick_test(points,values,errors,atol);
}

struct PickDisk {
  Complex center;
  double radius;
};

// Joint Gram test with one unknown scalar sample and a known spectral
// mass. Scale each resolvent by its own height and the measure by 1/M.
inline PickDisk pick_disk(std::span<const Complex> points, std::span<const Complex> values,
                          Complex target, double mass = 1.) {
  detail::require(detail::finite(target) && target.imag() > 0. && std::isfinite(mass) && mass > 0.,
                  "Expected an upper-half-plane target and positive finite mass");
  if (!points.empty() || !values.empty()) detail::check_pick_data(points,values,{},0.);
  const size_t n = points.size()+1;
  detail::require(n && n <= std::vector<Complex>().max_size()/n,"Joint Gram matrix too large");
  const double y = target.imag();
  auto scale = [](Complex x, double num, double den, int exponent = 0) {
    int i, j;
    const double r = std::frexp(num,&i)/std::frexp(den,&j);
    auto part = [&](double v) {
      int k;
      const double m = std::frexp(v,&k);
      return std::ldexp(m*r,i-j+k+exponent);
    };
    return detail::checked({part(x.real()),part(x.imag())});
  };
  std::vector<Complex> s(n), l(n*n);
  for (size_t i = 1; i < n; ++i) {
    s[i] = scale(values[i-1],points[i-1].imag(),mass);
    detail::require(std::norm(s[i]) < -s[i].imag(),"Unresolved or incompatible sample and mass");
  }
  // Form dimensionless gaps before complex division. The sum of the
  // heights can overflow, or rounding products of subnormals can change
  // a ratio of order unity. Subtract nearby coordinates before scaling.
  struct Ratios { Complex left, right; double distance; };
  auto ratios = [](Complex u, Complex v) {
    double x = u.real()-v.real(), a = u.imag(), b = v.imag();
    if (!std::isfinite(x)) {
      x = .5*u.real()-.5*v.real();
      a *= .5;
      b *= .5;
    }
    const double r = std::max({std::abs(x),a,b});
    const Complex gap(x/r,a/r+b/r);
    return Ratios{(a/r)/gap,(b/r)/gap,std::abs(Complex(x/r,(a-b)/r)/gap)};
  };
  auto entry = [&](size_t i, size_t j) -> Complex {
    if (!j) return i ? s[i] : 1.;
    if (i == j) return -s[i].imag();
    const auto gap = ratios(points[i-1],points[j-1]);
    return gap.left*std::conj(s[j])-gap.right*s[i];
  };
  // Require a resolved positive matrix before solving the unshifted
  // problem. A singular Gram matrix need not mean inconsistent data.
  for (double shift : {32*n*std::numeric_limits<double>::epsilon(),0.}) {
    for (size_t i = 0; i < n; ++i) for (size_t j = 0; j <= i; ++j) {
      detail::Sum sum;
      sum += entry(i,j);
      for (size_t k = 0; k < j; ++k) sum += -l[i*n+k]*std::conj(l[j*n+k]);
      if (i == j) {
        const double pivot = sum.value().real()-shift;
        detail::require(pivot > 0.,"Expected a resolved positive definite joint Gram matrix");
        l[i*n+i] = std::sqrt(pivot);
      } else l[i*n+j] = sum.value()/l[j*n+j].real();
    }
  }
  // In units v=2y G(target)/M the last column above the diagonal
  // is a + b conj(v). Solve with the Cholesky factor, never the inverse.
  std::vector<Complex> a(n), b(n);
  b[0] = 1.;
  double product = 1.;
  size_t anchor = 0;
  double nearest = std::sqrt(std::numeric_limits<double>::epsilon());
  for (size_t i = 1; i < n; ++i) {
    const auto z = points[i-1];
    if (z == target) return {values[i-1],0.};
    const auto gap = ratios(z,target);
    if (gap.distance < nearest) {
      if (anchor) product *= nearest;
      anchor = i;
      nearest = gap.distance;
    } else product *= gap.distance;
    b[i] = gap.left;
    a[i] = gap.right;
  }
  // Near z_k subtract the known Gram column before solving. For
  // v_k=2y G(z_k)/M, a+b conj(v_k) equals (2y/Im z_k) A[:,k]
  // plus conj((target-z_k)/Im z_k) times the new right-hand side.
  const auto bk = b[anchor];
  for (size_t i = 1; i < n; ++i) a[i] = 2.*(anchor ? entry(i,anchor) : -s[i])*a[i];
  detail::Sum norm, cross;
  for (size_t i = 0; i < n; ++i) {
    for (size_t j = 0; j < i; ++j) {
      a[i] -= l[i*n+j]*a[j];
      b[i] -= l[i*n+j]*b[j];
    }
    a[i] /= l[i*n+i].real();
    b[i] /= l[i*n+i].real();
    norm += std::norm(b[i]);
    cross += std::conj(b[i])*a[i];
  }
  // The discriminant equals the squared Blaschke product. Taking
  // the difference of two quadratic forms loses it near a data point.
  const double d = norm.value().real();
  if (anchor) {
    // Factor the displacement out of both the center correction and
    // the remaining Blaschke factor. Its ratio to Im z_k can underflow.
    const auto z = points[anchor-1], h = target-z;
    int i, j;
    std::frexp(std::max(std::abs(h.real()),std::abs(h.imag())),&i);
    const auto step = Complex(std::ldexp(h.real(),-i),std::ldexp(h.imag(),-i))/std::frexp(z.imag(),&j);
    const auto change = step*std::conj(Complex(0.,1.)*std::conj(bk)+cross.value());
    const auto center = values[anchor-1]-scale(.5*change/d,mass,y,i-j);
    const auto radius = .5*std::abs(step)*std::abs(bk)*product/d;
    return {detail::checked(center),scale(radius,mass,y,i-j).real()};
  }
  const auto center = std::conj(Complex(0.,1.)-cross.value())/d;
  return {scale(.5*center,mass,y),scale(.5*product/d,mass,y).real()};
}

struct PickWitness {
  std::vector<Complex> direction, coefficients;
  double value, bound, tolerance;
  Status status;
};

// For fixed unit h, h^* P h = Re sum_i coefficients[i] G_i. Bound
// this one quadratic form, not the movement of all eigenvalues.
inline PickWitness pick_witness(std::span<const Complex> points, std::span<const Complex> values,
                                std::span<const double> errors = {}, double atol = 0.) {
  detail::check_pick_data(points,values,errors,atol);
  const size_t n = points.size();
  detail::require(n <= std::vector<Complex>().max_size()/n,"Pick matrix too large");
  auto gap = [&](size_t i, size_t j) { return detail::checked(points[i]-std::conj(points[j])); };
  auto entry = [&](size_t i, size_t j) { return (std::conj(values[j])-values[i])/gap(i,j); };
  std::vector<Complex> a(n*n), h(n), b(n);
  for (size_t i = 0; i < n; ++i) for (size_t j = 0; j < n; ++j) a[i*n+j] = entry(i,j);
  detail::minimum_eigenvalue(std::move(a),n,h);

  // Evaluate the form again at the actual direction, retaining the
  // differences in P to cancel any common real constant. In the error
  // bound collect all occurrences of the same sample before taking abs.
  detail::Sum form;
  double bound = 0., scale = 0., formation = 0.;
  const double eps = std::numeric_limits<double>::epsilon();
  const double tiny = 8*std::numeric_limits<double>::denorm_min();
  for (size_t i = 0; i < n; ++i) {
    const double e = errors.empty() ? 0. : errors[i];
    // At underflow each of the n terms can lose an absolute ulp,
    // both in the form and in the coefficient multiplied by e.
    formation += n*tiny*(1.+e);
    detail::Sum coefficient;
    for (size_t j = 0; j < n; ++j) {
      const auto term = std::conj(h[i])*(entry(i,j)*h[j]);
      const auto r = std::conj(h[i])*(h[j]/gap(i,j));
      form += term;
      coefficient += r;
      scale += std::abs(term)+2*std::abs(r)*e;
      if (i != j) formation += (8*eps*std::abs(values[i])+tiny)*std::abs(r);
    }
    b[i] = detail::checked(-2.*coefficient.value());
    bound += std::abs(b[i])*e;
  }
  const double v = form.value().real();
  const double rounding = 32*n*eps*scale+formation;
  const double tol = detail::checked(atol+rounding).real();
  const auto status = v < -bound-tol ? Status::fail : v+atol >= bound+rounding ? Status::pass : Status::inconclusive;
  return {std::move(h),std::move(b),v,detail::checked(bound).real(),tol,status};
}

// Scalar samples on one vertical line. In x = eta^2, -Im G/eta is a
// Stieltjes transform; -eta Im G has alternating differences starting
// with a nonnegative first difference. No particle-hole symmetry needed.
inline Report check_stieltjes(std::span<const double> eta, std::span<const Complex> values,
                              size_t max_order = 4, std::span<const double> errors = {}, double atol = 0.) {
  detail::check_data(values,errors,atol);
  detail::require(eta.size() == values.size() && max_order <= 64,
                  "Expected one height per sample and a difference order from 0 to 64");
  const size_t last = std::min(max_order,eta.size()-1);
  Report out(2*last+1);
  std::vector<detail::StieltjesRow> row(eta.size());
  for (bool product : {false,true}) {
    for (size_t i = 0; i < eta.size(); ++i) {
      detail::require(std::isfinite(eta[i]) && eta[i] > (i ? eta[i-1] : 0.),
                      "Expected strictly increasing positive imaginary offsets");
      int e;
      const double m = std::frexp(eta[i],&e), v = -values[i].imag();
      row[i] = {product ? -v : v,std::abs(v),errors.empty() ? 0. : errors[i],product ? m : 1/m,product ? e : -e};
    }
    if (!product) out[0] = detail::stieltjes_test(eta,row,0,false,atol);
    for (size_t k = 1; k <= last; ++k) {
      for (size_t i = 0; i < eta.size()-k; ++i)
        row[i] = detail::stieltjes_step(row[i],row[i+1],eta[i],eta[i+k]);
      out[2*k-1+product] = detail::stieltjes_test(eta,std::span(row).first(eta.size()-k),k,product,atol);
    }
  }
  return out;
}
inline Report check_moments(std::span<const Complex> moments, std::optional<Interval> support = {},
                            std::span<const double> errors = {}, double atol = 0.) {
  return detail::moment_tests(moments,support,errors,atol);
}
inline Report check_joint(std::span<const Complex> points, std::span<const Complex> values,
                          std::span<const Complex> moments, std::optional<Interval> support = {},
                          std::span<const double> errors = {}, std::span<const double> moment_errors = {},
                          double atol = 0.) {
  return detail::joint_tests(points,values,moments,support,errors,moment_errors,atol);
}
inline Report check_samples(const GF &g, std::span<const Complex> points, std::span<const Complex> values,
                            std::span<const double> errors = {}, double atol = 1e-10) {
  return detail::sample_tests(g,points,values,errors,atol);
}
} // namespace zeleno
