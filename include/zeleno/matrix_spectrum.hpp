// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once

#include "bath.hpp"
#include "completion.hpp"
#include "matrix.hpp"

namespace zeleno {

struct MatrixPole {
  double energy;
  Matrix weight;
};

struct MatrixBand : detail::BandData<Matrix> {
  MatrixBand(std::vector<double> energy, std::vector<Matrix> density, double left_power = 0., double right_power = 0.,
             std::optional<Interval> window = {}, unsigned left_log = 0, unsigned right_log = 0)
      : BandData(std::move(energy),std::move(density),left_power,right_power,Interpolation::linear,window,left_log,right_log) {}
};

// Linear interpolation uses the same convex coefficients in any orbital
// basis. General correlators need not be positive or even Hermitian.
class MatrixSpectrum {
  using Parts = detail::Parts<MatrixBand,MatrixPole>;
  Parts parts_;
  Eigen::Index dimension_;

  template<std::same_as<Parts> Data>
  explicit MatrixSpectrum(Eigen::Index d, Data parts)
      : parts_(std::move(parts)), dimension_(d) {
    const auto check = [&](const Matrix &v) {
      detail::check_matrix(v);
      if (!dimension_) dimension_ = v.rows();
      detail::require(dimension_ == v.rows(),"Matrix dimensions differ");
    };
    for (const auto &b : parts_.bands) {
      b.validate();
      check(b.density.front());
    }
    for (const auto &p : parts_.poles) {
      detail::require(std::isfinite(p.energy), "Nonfinite matrix pole energy");
      check(p.weight);
    }
    detail::require(dimension_ > 0,"Cannot infer dimension of an empty matrix spectrum");
  }
  void single() const {
    detail::require(parts_.bands.empty() || (parts_.bands.size() == 1 && parts_.bands[0].regular() &&
                    parts_.bands[0].full()),"No single regular density table; use bands");
  }
  template<class F>
  MatrixSpectrum map(F f, bool reflect = false) const {
    auto out = reflect ? parts_.shifted(0,true) : parts_;
    for (auto &b : out.bands) for (auto &y : b.density) y = f(y);
    for (auto &p : out.poles) p.weight = f(p.weight);
    return MatrixSpectrum(dimension_,std::move(out));
  }

  template<class F>
  Matrix apply(const F &f) const {
    Matrix result(dimension(),dimension());
    detail::WarningBatch warnings;
    for (Eigen::Index j = 0; j < dimension(); ++j)
      for (Eigen::Index i = 0; i < dimension(); ++i)
        result(i,j) = f(element(i,j));
    warnings.flush();
    return result;
  }

public:
  explicit MatrixSpectrum(std::vector<double> x = {}, std::vector<Matrix> density = {},
                          std::vector<MatrixPole> poles = {})
      : MatrixSpectrum(0,[&] {
          std::vector<MatrixBand> bands;
          if (!x.empty() || !density.empty()) bands.emplace_back(std::move(x),std::move(density));
          return Parts{std::move(bands),std::move(poles)};
        }()) {}
  static MatrixSpectrum from_bands(std::vector<MatrixBand> bands, std::vector<MatrixPole> poles = {},
                                   Eigen::Index dimension = 0) {
    return MatrixSpectrum(dimension,Parts{std::move(bands),std::move(poles)});
  }
  const auto &grid() const {
    single();
    static const std::vector<double> empty;
    return parts_.bands.empty() ? empty : parts_.bands.front().grid;
  }
  const auto &density() const {
    single();
    static const std::vector<Matrix> empty;
    return parts_.bands.empty() ? empty : parts_.bands.front().density;
  }
  const auto &bands() const { return parts_.bands; }
  const auto &poles() const { return parts_.poles; }
  Eigen::Index dimension() const { return dimension_; }
  std::vector<Interval> support() const { return parts_.support(true); }
  std::vector<Interval> continuum_support() const { return parts_.support(false); }
  std::vector<Interval> gaps() const { return detail::gaps_between(support()); }
  std::vector<Interval> continuum_gaps() const { return detail::gaps_between(continuum_support()); }
  std::vector<MatrixPole> poles_in(double a, double b) const { return parts_.poles_in(a,b); }
  MatrixSpectrum restrict(double a, double b) const { return MatrixSpectrum(dimension_,parts_.restrict(a,b)); }
  MatrixSpectrum without_poles() const { return from_bands(bands(),{},dimension_); }
  MatrixSpectrum only_poles() const { return from_bands({},poles(),dimension_); }
  Matrix weight(double a, double b) const { return restrict(a,b).moment(0); }
  Matrix continuum_weight(double a, double b) const { return restrict(a,b).without_poles().moment(0); }
  Matrix pole_weight(double a, double b) const { return from_bands({},poles_in(a,b),dimension_).moment(0); }
  MatrixSpectrum shifted(double offset) const { return MatrixSpectrum(dimension_,parts_.shifted(offset,false)); }
  MatrixSpectrum reflected() const { return MatrixSpectrum(dimension_,parts_.shifted(0,true)); }
  MatrixSpectrum merge_poles(double tolerance = 0.) const { return MatrixSpectrum(dimension_,parts_.merged(tolerance)); }
  MatrixSpectrum operator+(const MatrixSpectrum &other) const {
    detail::require(dimension_ == other.dimension(),"Matrix dimensions differ");
    auto out = parts_;
    out.bands.insert(out.bands.end(),other.bands().begin(),other.bands().end());
    out.poles.insert(out.poles.end(),other.poles().begin(),other.poles().end());
    return MatrixSpectrum(dimension_,std::move(out));
  }
  MatrixSpectrum operator*(Complex factor) const {
    detail::require(detail::finite(factor),"Invalid scale");
    return map([&](const Matrix &a) { return factor*a; });
  }
  friend MatrixSpectrum operator*(Complex factor, const MatrixSpectrum &s) { return s*factor; }
  MatrixSpectrum nambu_rotated(double phase) const {
    detail::require(dimension_%2 == 0 && std::isfinite(phase),"Invalid Nambu rotation");
    return map([&](const Matrix &a) { return nambu_rotate(a,phase); });
  }
  MatrixSpectrum particle_hole() const {
    detail::require(dimension_%2 == 0,"Expected a full Nambu spinor");
    return map([d=dimension_](const Matrix &a) {
      Matrix m(d,d);
      for (Eigen::Index i = 0; i < d; ++i)
        for (Eigen::Index j = 0; j < d; ++j) m(i,j) = a((j+d/2)%d,(i+d/2)%d);
      return m;
    },true);
  }

  Spectrum element(Eigen::Index i, Eigen::Index j) const {
    detail::require(i >= 0 && i < dimension() && j >= 0 && j < dimension(), "Matrix spectrum index out of range");
    std::vector<Band> result;
    std::vector<Pole> p;
    for (const auto &b : bands()) {
      std::vector<Complex> y;
      y.reserve(b.grid.size());
      for (const auto &a : b.density) y.push_back(a(i,j));
      result.emplace_back(b.grid,std::move(y),b.left_power,b.right_power,Interpolation::linear,b.window,
                          b.left_log,b.right_log);
    }
    for (const auto &level : poles()) p.push_back({level.energy,level.weight(i,j)});
    return Spectrum::from_bands(std::move(result),std::move(p));
  }

  Matrix continuum(double e) const {
    detail::require(std::isfinite(e), "Nonfinite interpolation argument");
    return apply([=](const Spectrum &s) { return s.continuum(e); });
  }

  Matrix operator()(Complex z) const { return apply([=](const Spectrum &s) { return s(z); }); }
  Matrix broadened(double energy, double width) const {
    return apply([=](const Spectrum &s) { return s.broadened(energy,width); });
  }
  Matrix moment(unsigned n) const { return moment_about(n,0.); }
  template<class Kernel>
  Matrix integrate(const Kernel &kernel, std::vector<double> cuts = {}, double atol = 1e-11) const {
    return apply([&](const Spectrum &s) { return s.integrate(kernel,cuts,atol); });
  }
  Matrix moment_about(unsigned n, double origin) const {
    return apply([=](const Spectrum &s) { return s.moment_about(n,origin); });
  }
  Matrix occupation(double temperature, double atol = 1e-11) const {
    return apply([=](const Spectrum &s) { return s.occupation(temperature,atol); });
  }
  Matrix imaginary_time(double tau, double beta, double atol = 1e-11) const {
    return apply([=](const Spectrum &s) { return s.imaginary_time(tau,beta,atol); });
  }
  Matrix boson_time(double tau, double beta, const std::optional<Matrix> &static_weight = {}, double atol = 1e-11) const {
    Matrix result = apply([=](const Spectrum &s) { return s.boson_time(tau,beta,0.,atol); });
    if (static_weight) {
      detail::check_like(result,*static_weight);
      result -= *static_weight;
      detail::check_matrix(result);
    }
    return result;
  }
};

namespace detail {
template<class Thermal>
Matrix completed_matrix_thermal(const MatrixSpectrum &s, std::span<const Matrix> coefficients, Thermal thermal) {
  WarningBatch warnings;
  Matrix result(s.dimension(),s.dimension());
  for (const auto &m : coefficients) check_like(result,m);
  std::vector<Complex> c(coefficients.size());
  for (Eigen::Index j = 0; j < s.dimension(); ++j)
    for (Eigen::Index i = 0; i < s.dimension(); ++i) {
      for (size_t k = 0; k < c.size(); ++k) c[k] = coefficients[k](i,j);
      result(i,j) = thermal(s.element(i,j),c);
    }
  warnings.flush();
  return result;
}
} // namespace detail

inline Matrix matrix_completed_occupation(const MatrixSpectrum &s, double temperature,
    std::span<const Matrix> coefficients, double atol = 1e-11) {
  return detail::completed_matrix_thermal(s,coefficients,[=](const Spectrum &a, const auto &c) {
    return completed_occupation(a,temperature,c,atol);
  });
}

inline Matrix matrix_completed_imaginary_time(const MatrixSpectrum &s, double tau, double beta,
    std::span<const Matrix> coefficients, double atol = 1e-11) {
  return detail::completed_matrix_thermal(s,coefficients,[=](const Spectrum &a, const auto &c) {
    return completed_imaginary_time(a,tau,beta,c,atol);
  });
}

inline Matrix matrix_completed_boson_time(const MatrixSpectrum &s, double tau, double beta,
    std::span<const Matrix> coefficients, const std::optional<Matrix> &static_weight = {}, double atol = 1e-11) {
  auto result = detail::completed_matrix_thermal(s,coefficients,[=](const Spectrum &a, const auto &c) {
    return completed_boson_time(a,tau,beta,c,0.,atol);
  });
  if (static_weight) {
    detail::check_like(result,*static_weight);
    result -= *static_weight;
    detail::check_matrix(result);
  }
  return result;
}

inline CompletedTransform<Matrix> matrix_completed_transform(const MatrixSpectrum &s, Complex z,
    std::span<const Matrix> coefficients, const std::optional<Matrix> &constant = {}) {
  const auto n = s.dimension();
  Matrix value(n,n), exterior(n,n);
  detail::WarningBatch warnings;
  for (const auto &c : coefficients) detail::check_like(value,c);
  if (constant) detail::check_like(value,*constant);
  bool separate = true;
  std::vector<Complex> c(coefficients.size());
  for (Eigen::Index j = 0; j < n; ++j)
    for (Eigen::Index i = 0; i < n; ++i) {
      for (size_t k = 0; k < c.size(); ++k) c[k] = coefficients[k](i,j);
      const auto r = completed_transform(s.element(i,j),z,c,constant ? (*constant)(i,j) : Complex{});
      value(i,j) = r.value;
      if (r.exterior) exterior(i,j) = *r.exterior;
      else separate = false;
    }
  warnings.flush();
  return {std::move(value),separate ? std::optional{std::move(exterior)} : std::nullopt};
}

namespace detail {
inline Matrix hermitian_part(const Matrix &a) { return 0.5*a+0.5*a.adjoint(); }

inline Eigen::SelfAdjointEigenSolver<Matrix> gap_eigen(const Matrix &a, int options = Eigen::ComputeEigenvectors) {
  check_matrix(a);
  Eigen::SelfAdjointEigenSolver<Matrix> eigen(hermitian_part(a),options);
  if (eigen.info() != Eigen::Success || !eigen.eigenvalues().allFinite())
    throw std::runtime_error("Matrix gap eigensystem failed");
  return eigen;
}

// Work with the original G throughout. Normalizing the measure by
// M0^(-1/2) on both sides multiplies the inverse by M0^(1/2) on both sides.
inline Matrix bath_mass_root(const MatrixSpectrum &s, double tolerance, double roundoff, const Matrix *level = nullptr,
                             bool normalize = true) {
  require(tolerance >= 0 && std::isfinite(tolerance), "Invalid normalization tolerance");
  const auto check = [=](const Matrix &a) {
    const double norm = a.stableNorm();
    require(std::isfinite(norm) && (a-a.adjoint()).stableNorm() <= roundoff*norm,
            "Matrix spectral weights must be Hermitian");
    require(gap_eigen(a,Eigen::EigenvaluesOnly).eigenvalues().minCoeff() >= -roundoff*norm,
            "Matrix spectral weights must be positive semidefinite");
  };
  for (const auto &b : s.bands()) for (const auto &a : b.density) check(a);
  for (const auto &p : s.poles()) check(p.weight);
  if (level) {
    check_matrix(*level);
    require(level->rows() == s.dimension() && (*level-level->adjoint()).stableNorm() <= roundoff*level->stableNorm(),
            "Expected Hermitian local Hamiltonian of matching dimension");
    return Matrix::Identity(s.dimension(),s.dimension());
  }
  const auto mass = gap_eigen(s.moment(0));
  if (!normalize) {
    require(mass.eigenvalues().minCoeff() > roundoff*mass.eigenvalues().maxCoeff(),
            "Inverse spectrum requires a positive definite total mass");
    return Matrix::Identity(s.dimension(),s.dimension());
  }
  require(mass.eigenvalues().minCoeff() > roundoff && (mass.eigenvalues().array()-1.).abs().maxCoeff() <= tolerance,
          "Matrix spectrum must have unit mass in every channel");
  return mass.operatorSqrt();
}

// The singular part at an endpoint can have deficient rank. Its range
// counts the diverging eigenvalues; the finite ones live on the kernel.
struct MatrixGapValue {
  Matrix g, slope, divergent;
  double scale, slope_scale;
  bool band_edge = false;
};

inline MatrixGapValue matrix_gap_value(const MatrixSpectrum &s, double lower, GapPoint point,
                                       const Matrix *basis = nullptr, std::optional<double> separate = {},
                                       const Matrix *level = nullptr) {
  const auto n = basis ? basis->cols() : s.dimension();
  MatrixGapValue out{Matrix(n,n),basis ? Matrix(n,n) : Matrix(),Matrix::Zero(n,n),0.,0.};
  std::vector<Sum> g(n*n), slope(n*n);
  if (level) {
    Matrix local = *level;
    for (Eigen::Index i = 0; i < local.rows(); ++i) local(i,i) = -point.distance(local(i,i).real());
    if (basis) local = basis->adjoint()*local*(*basis);
    const Matrix unit = basis ? Matrix(basis->adjoint()*(*basis)) : Matrix::Identity(n,n);
    out.scale = local.stableNorm()+std::abs(point.energy)*unit.stableNorm();
    out.slope_scale = unit.stableNorm();
    for (Eigen::Index i = 0; i < local.size(); ++i) {
      g[i] += local(i);
      if (basis) slope[i] += unit(i);
    }
  }
  const auto add = [&](const Matrix &weight, double factor, double derivative) {
    // At a zero, compress each spectral factor BEFORE accumulating G and
    // -G'. A nearby pole in an orthogonal channel can swamp the derivative.
    Matrix projected;
    if (basis) {
      const auto eig = gap_eigen(weight);
      const double cutoff = 8*s.dimension()*std::numeric_limits<double>::epsilon()*weight.stableNorm();
      const auto rank = (eig.eigenvalues().array() > cutoff).count();
      if (!rank) return;
      const Matrix b = basis->adjoint()*eig.eigenvectors().rightCols(rank);
      projected = b*eig.eigenvalues().tail(rank).asDiagonal()*b.adjoint();
    }
    const Matrix &a = basis ? projected : weight;
    const double norm = a.stableNorm();
    out.scale += std::abs(factor)*norm;
    out.slope_scale += derivative*norm;
    for (Eigen::Index i = 0; i < a.size(); ++i) {
      g[i] += factor*a(i);
      if (basis) slope[i] += derivative*a(i);
    }
  };
  for (const auto &p : s.poles()) {
    if (p.weight.isZero(0.)) continue;
    const double d = point.distance(p.energy);
    if (d == 0. || p.energy == separate) {
      // Retain the actual total residue W for the Schur complement.
      // In the projected sum only the regular part is needed.
      if (!basis) out.divergent += p.weight;
    } else add(p.weight,1/d,(1/d)/d);
  }
  for (const auto &band : s.bands()) band.panels([&](size_t j, double lo, double hi) {
    const auto &x = band.grid;
    const auto &y = band.density;
    if (y[j-1].isZero(0.) && y[j].isZero(0.)) return;
    const bool left = hi <= lower;
    const double sign = left ? 1. : -1., h = x[j]-x[j-1];
    const double d = sign*point.distance(left ? hi : lo);
    const auto at = [&](double e) -> Matrix {
      if (e == x[j]) return y[j];
      if (e == x[j-1]) return y[j-1];
      return ((x[j]-e)/h)*y[j-1]+((e-x[j-1])/h)*y[j];
    };
    const Matrix near = at(left ? hi : lo), far = at(left ? lo : hi);
    const auto a = band_gap_panel(band,lo,hi,left,d,1.,0.,0.,0.,!basis);
    const auto b = band_gap_panel(band,lo,hi,left,d,0.,1.,0.,0.,!basis);
    if (d == 0.) out.band_edge = true;
    if (std::isinf(a.g)) {
      // The constant and logarithmic terms proportional to near vanish
      // after compression onto the kernel of the divergent weights.
      if (basis) throw std::runtime_error("Matrix bath zero on a band edge");
      // Only the joint range matters here. An atom and a density have
      // different units and must be scaled independently.
      const double mass = out.divergent.stableNorm(), density = near.stableNorm();
      if (mass > 0) out.divergent /= mass;
      if (density > 0) out.divergent += near/density;
    } else add(near,sign*a.g,a.minus_derivative);
    add(far,sign*b.g,b.minus_derivative);
  });
  for (Eigen::Index i = 0; i < n*n; ++i) {
    out.g(i) = g[i].value();
    if (basis) out.slope(i) = slope[i].value();
  }
  return out;
}

struct GapSystem {
  Matrix g, transform;
  double scale;
};

// Near a rank-deficient level W/t a direct eigensolve loses O(eps/|t|)
// in the finite block. Keep W separate and scale its large directions
// down to the size of the regular part before adding it. Congruence
// preserves inertia; a zero mode of T^* G T maps back by T.
inline GapSystem gap_system(const MatrixSpectrum &s, double lower, GapPoint point,
                            std::optional<double> level, double roundoff, const Matrix *local) {
  auto v = matrix_gap_value(s,lower,point,nullptr,level,local);
  Matrix t = Matrix::Identity(s.dimension(),s.dimension());
  if (!level) return {std::move(v.g),std::move(t),v.scale};
  const double d = point.distance(*level), norm = v.divergent.stableNorm();
  if (norm <= std::abs(d)*v.scale || s.dimension() == 1) {
    v.g += v.divergent/d;
    return {std::move(v.g),std::move(t),v.scale+norm/std::abs(d)};
  }
  const auto singular = gap_eigen(v.divergent);
  t = singular.eigenvectors();
  Eigen::VectorXd diagonal = singular.eigenvalues();
  for (Eigen::Index k = 0; k < diagonal.size(); ++k) {
    double &w = diagonal(k);
    if (w <= (roundoff/8)*norm) w = 0.;
    else if (w > std::abs(d)*v.scale) {
      t.col(k) *= std::sqrt(std::abs(d)*v.scale/w);
      w = std::copysign(v.scale,d);
    } else w /= d;
  }
  Matrix g = t.adjoint()*v.g*t;
  g.diagonal() += diagonal;
  return {std::move(g),std::move(t),v.scale+diagonal.stableNorm()};
}

struct MatrixGapEdge {
  Eigen::Index negative;
  Matrix modes, mixing;
};

inline MatrixGapEdge matrix_gap_edge(const MatrixSpectrum &s, double lower, double energy,
                                     bool right, double roundoff, const Matrix *local) {
  const auto v = matrix_gap_value(s,lower,energy,nullptr,{},local);
  const auto singular = gap_eigen(v.divergent);
  const auto rank = (singular.eigenvalues().array() > (roundoff/8)*v.divergent.stableNorm()).count();
  const auto nullity = v.g.rows()-rank;
  MatrixGapEdge edge{right ? rank : 0,{},{}};
  if (!nullity) return edge;
  const auto kernel = singular.eigenvectors().leftCols(nullity);
  const auto finite = gap_eigen(kernel.adjoint()*v.g*kernel);
  const double tol = roundoff*v.scale;
  const auto first = (finite.eigenvalues().array() < -tol).count();
  const auto count = (finite.eigenvalues().array().abs() <= tol).count();
  edge.negative += first;
  if (!count) return edge;
  if (local && !rank && !v.band_edge && finite.eigenvalues().segment(first,count).isZero(0.)) {
    if (!right) edge.negative += count;
    return edge;
  }
  if (!rank || v.band_edge)
    throw std::runtime_error("Unresolved matrix Green function sign at a gap boundary");

  // Recheck the candidate kernel without large spectator contributions.
  const Matrix span = kernel*finite.eigenvectors().middleCols(first,count);
  const auto block = matrix_gap_value(s,lower,energy,&span,{},local);
  const auto small = gap_eigen(block.g);
  const double cutoff = roundoff*block.scale;
  const auto below = (small.eigenvalues().array() < -cutoff).count();
  const auto zeros = (small.eigenvalues().array().abs() <= cutoff).count();
  // A finite eigenvalue vanishing here is negative immediately to the
  // right, whereas an eigenvalue diverging as W/(x-energy) is positive.
  edge.negative += below+(right ? 0 : zeros);
  if (right || !zeros) return edge;

  // G = W/t + B - tD + ... . Eliminating ran W adds B W^+ B to D
  // on ker W. Store the mixing term as a factor, without forming W^+.
  edge.modes = span*small.eigenvectors().middleCols(below,zeros);
  edge.mixing = singular.eigenvectors().rightCols(rank).adjoint()*hermitian_part(v.g)*edge.modes;
  for (Eigen::Index k = 0; k < rank; ++k)
    edge.mixing.row(k) /= std::sqrt(singular.eigenvalues()(nullity+k));
  return edge;
}
} // namespace detail

// Each ordered eigenvalue decreases across a gap. A multiple zero gives
// one residue, with the derivative inverted only on the common null space.
namespace detail {
inline std::vector<MatrixPole> matrix_roots(const MatrixSpectrum &s, std::optional<Interval> gap,
                                            double normalization_tolerance, const Matrix *local, bool normalize = true) {
  const double roundoff = 64*s.dimension()*std::numeric_limits<double>::epsilon();
  const Matrix mass_root = detail::bath_mass_root(s,normalization_tolerance,roundoff,local,normalize);

  std::vector<MatrixPole> result;
  const auto append = [&](double energy, const Matrix &u, const detail::MatrixGapValue &projected) {
    const auto slope = detail::gap_eigen(projected.slope);
    if (slope.eigenvalues().minCoeff() <= roundoff*projected.slope_scale)
      throw std::runtime_error("Unresolved derivative on the matrix null space");
    const Matrix factor = mass_root*u*slope.operatorInverseSqrt();
    Matrix weight = factor*factor.adjoint();
    detail::check_matrix(weight);
    if (!result.empty() && energy <= result.back().energy)
      throw std::runtime_error("Unresolved matrix bath pole separation");
    result.push_back({energy,std::move(weight)});
  };
  const auto search = [&](double lower, double upper) {
    detail::require(lower < upper && std::isfinite(upper-lower), "Invalid matrix gap bounds");
    const auto left = detail::matrix_gap_edge(s,lower,lower,false,roundoff,local);
    const auto end = detail::matrix_gap_edge(s,lower,upper,true,roundoff,local).negative;
    auto i = left.negative;
    if (i > end) throw std::runtime_error("Inconsistent matrix gap inertia");
    // Visit each isolated level just once, before the gap to its right.
    // An explicitly requested open interval excludes both endpoints.
    if ((!gap || lower > gap->first) && left.modes.cols()) {
      auto projected = detail::matrix_gap_value(s,lower,lower,&left.modes,{},local);
      const Matrix correction = left.mixing.adjoint()*left.mixing;
      projected.slope += correction;
      projected.slope_scale += correction.stableNorm();
      append(lower,left.modes,projected);
    }
    if (i == end) return;
    // The requested interval can be narrower than the spectral gap.
    std::optional<double> lo, hi;
    for (const auto &p : s.poles()) {
      if (p.weight.isZero(0.)) continue;
      if (p.energy <= lower && (!lo || *lo < p.energy)) lo = p.energy;
      if (p.energy >= upper && (!hi || *hi > p.energy)) hi = p.energy;
    }
    const auto evaluate = [&](detail::GapPoint p) {
      const auto near = !lo || (hi && p.distance(*lo) > -p.distance(*hi)) ? hi : lo;
      return detail::gap_system(s,lower,p,near,roundoff,local);
    };
    while (i < end) {
      // For a candidate common kernel [i,j], minimize the largest
      // absolute eigenvalue by balancing the two extreme eigenvalues.
      // This remains symmetric when the crossing slopes differ greatly.
      detail::GapPoint point(lower);
      Matrix u;
      for (auto j = i; j < end; ++j) {
        const auto candidate = detail::gap_zero(lower,upper,[&](detail::GapPoint p) {
          const auto e = detail::gap_eigen(evaluate(p).g,Eigen::EigenvaluesOnly);
          return 0.5*e.eigenvalues()(i)+0.5*e.eigenvalues()(j);
        });
        const auto v = evaluate(candidate);
        const auto e = detail::gap_eigen(v.g);
        const double tol = roundoff*v.scale;
        if (e.eigenvalues()(i) < -tol || e.eigenvalues()(j) > tol) break;
        const Matrix span = v.transform*e.eigenvectors().middleCols(i,j-i+1);
        if (j > i) {
          // A large spectator eigenvalue must not set the resolution of
          // a much smaller candidate multiplet. Recheck in its own span.
          const auto block = detail::matrix_gap_value(s,lower,candidate,&span,{},local);
          if (detail::gap_eigen(block.g,Eigen::EigenvaluesOnly).eigenvalues().cwiseAbs().maxCoeff()
              > roundoff*block.scale) break;
        }
        point = candidate;
        u = span;
      }
      if (!u.cols()) throw std::runtime_error("Unresolved matrix zero multiplicity");
      auto projected = detail::matrix_gap_value(s,lower,point,&u,{},local);
      if (u.cols() == 1) {
        // One Newton correction using the projected spectral sum, which
        // can resolve a small eigenvalue better than the full eigensystem.
        const double shift = projected.g(0,0).real()/projected.slope(0,0).real();
        if (!(std::abs(shift) < std::min(point.energy-lower,upper-point.energy)/2))
          throw std::runtime_error("Unresolved matrix bath pole displacement");
        point = detail::GapPoint(point.energy,point.low+shift);
        if (!(point.energy > lower && point.energy < upper))
          throw std::runtime_error("Matrix bath pole unresolved at double precision");
        // The zero mode itself can rotate rapidly near a different level.
        const auto v = evaluate(point);
        u = v.transform*detail::gap_eigen(v.g).eigenvectors().col(i);
        projected = detail::matrix_gap_value(s,lower,point,&u,{},local);
      }
      append(point.energy,u,projected);
      i += u.cols();
    }
  };
  if (gap) {
    const auto [lower,upper] = *gap;
    for (const auto &[a,b] : local ? s.continuum_support() : s.support())
      detail::require(b <= lower || a >= upper, "Matrix spectral weight inside the gap");
    double start = lower;
    if (local) for (const auto &[a,b] : s.support()) if (lower < a && a < upper) {
      search(start,a);
      start = a;
    }
    search(start,upper);
  } else {
    detail::each_gap(s.support(),search);
  }
  return result;
}
} // namespace detail

inline std::vector<MatrixPole> matrix_bath_poles(const MatrixSpectrum &s,
    std::optional<std::pair<double,double>> gap = {}, double normalization_tolerance = 1e-10) {
  return detail::matrix_roots(s,gap,normalization_tolerance,nullptr);
}

inline std::vector<MatrixPole> matrix_bound_states(const Matrix &level, const MatrixSpectrum &hybridization,
    double lower, double upper, const std::optional<MatrixSpectrum> &self_energy = {}) {
  if (self_energy) return detail::matrix_roots(hybridization+*self_energy,Interval{lower,upper},0.,&level);
  return detail::matrix_roots(hybridization,Interval{lower,upper},0.,&level);
}

using MatrixBathSeparation = PoleSeparation<MatrixPole,Matrix>;

inline std::vector<MatrixBathSeparation> separate_matrix_bath_poles(std::span<const MatrixPole> inverse,
    std::span<const MatrixPole> self_energy, double energy_tolerance = 0, double resolution = 0) {
  const auto matches = detail::match_poles(inverse,self_energy,energy_tolerance,resolution);
  std::vector<MatrixBathSeparation> result;
  if (inverse.empty()) return result;
  const auto &first = inverse.front().weight;
  const double eps = 64*first.rows()*std::numeric_limits<double>::epsilon();
  const auto scale = [&](const Matrix &a) {
    detail::check_like(first,a);
    const double norm = a.stableNorm();
    detail::require(norm > 0 && std::isfinite(norm) && (a-a.adjoint()).stableNorm() <= eps*norm &&
                    detail::gap_eigen(a,Eigen::EigenvaluesOnly).eigenvalues().minCoeff() >= -eps*norm,
                    "Expected a nonzero Hermitian positive semidefinite residue");
    return norm;
  };
  for (size_t i = 0; i < inverse.size(); ++i) {
    Matrix w = inverse[i].weight;
    double norm = scale(w);
    if (matches[i]) {
      norm = std::max(norm,scale(matches[i]->weight));
      w -= matches[i]->weight;
    }
    const auto eig = detail::gap_eigen(w);
    const auto &d = eig.eigenvalues();
    const double tol = eps*norm;
    const auto status = detail::classify_residue({d.data(),size_t(d.size())},tol,resolution);
    auto &row = result.emplace_back(MatrixBathSeparation{inverse[i],{},std::move(w),status,{}});
    if (matches[i]) row.self_energy = *matches[i];
    if (status == PoleStatus::resolved) {
      // Remove only numerical null modes. Never clip a resolved negative
      // direction, even when the remaining trace would be positive.
      const auto rank = (d.array() > tol).count();
      const auto u = eig.eigenvectors().rightCols(rank);
      row.bath = MatrixPole{inverse[i].energy,u*d.tail(rank).asDiagonal()*u.adjoint()};
    }
  }
  return result;
}

} // namespace zeleno
