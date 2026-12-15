// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once

#include "discretization.hpp"
#include "matrix_gf.hpp"
#include <Eigen/SVD>

namespace zeleno {
namespace detail {
inline double rank_tolerance(int d) { return 64*d*std::numeric_limits<double>::epsilon(); }

inline void check_bath(const MatrixSpectrum &s) {
  const Matrix level = Matrix::Zero(s.dimension(),s.dimension());
  bath_mass_root(s,0.,rank_tolerance(int(s.dimension())),&level);
}

// Factor W = X X^H on its numerical range. Test each energy separately:
// a weak isolated line must not be discarded relative to the whole bath.
inline auto bath_range(const Matrix &w) {
  const auto eig = gap_eigen(w);
  const auto &v = eig.eigenvalues();
  const double tol = rank_tolerance(int(w.rows()))*v.cwiseAbs().maxCoeff();
  require(v.minCoeff() >= -tol,"Negative bath weight");
  const auto rank = (v.array() > tol).count();
  return std::pair{Matrix(eig.eigenvectors().rightCols(rank)),Eigen::VectorXd(v.tail(rank).cwiseSqrt())};
}

inline MatrixSpectrum matrix_nodes(const MatrixSpectrum &s, size_t sites) {
  if (s.bands().empty()) return s;
  require(sites && sites <= 1024,"Specify 1 to 1024 blocks for a continuum");
  auto nodes = s.poles();
  for (const auto &b : s.bands()) {
    const Band weight(b.grid,std::vector<Complex>(b.grid.size(),1.),b.left_power,b.right_power,
                      Interpolation::linear,b.window,b.left_log,b.right_log);
    for (auto [x,w] : quadrature_nodes(Spectrum::from_bands({weight}),sites)) {
      const size_t j = std::lower_bound(b.grid.begin()+1,b.grid.end(),x)-b.grid.begin();
      const double h = b.grid[j]-b.grid[j-1];
      nodes.push_back({x,w*(((b.grid[j]-x)/h)*b.density[j-1]+((x-b.grid[j-1])/h)*b.density[j])});
    }
  }
  return MatrixSpectrum::from_bands({},std::move(nodes),s.dimension()).merge_poles();
}
} // namespace detail

inline MatrixSpectrum matrix_discretize(const MatrixSpectrum &s, std::span<const double> edges) {
  detail::check_grid(edges);
  detail::check_bath(s);
  auto lines = s.poles();
  const auto continuum = s.without_poles();
  for (auto [l,r] : s.continuum_support()) {
    detail::require(edges.front() <= l && edges.back() >= r,"Bins must cover the continuum");
    for (auto it = std::upper_bound(edges.begin(),edges.end(),l); l < r; ++it) {
      const double u = std::min(*it,r), c = std::midpoint(l,u);
      const auto cell = continuum.restrict(l,u);
      const auto [v,d] = detail::bath_range(cell.moment(0));
      detail::require(d.size(),"Unresolved matrix cell weight");
      // Whiten only the supported directions. Center the pencil before
      // integration, so large common energies never enter the eigensolve.
      const Matrix y = v*d.cwiseInverse().asDiagonal();
      const auto eig = detail::gap_eigen(y.adjoint()*cell.moment_about(1,c)*y);
      const Matrix x = v*d.asDiagonal()*eig.eigenvectors();
      for (Eigen::Index j = 0; j < d.size(); ++j) {
        const double t = eig.eigenvalues()(j), tol = 1e-10*(u-l);
        detail::require(t >= l-c-tol && t <= u-c+tol,"Ill-conditioned matrix bath centroid");
        lines.push_back({std::clamp(c+t,l,u),x.col(j)*x.col(j).adjoint()});
      }
      l = u;
    }
  }
  return MatrixSpectrum::from_bands({},std::move(lines),s.dimension()).merge_poles();
}

class MatrixStar {
  std::vector<double> energies_;
  Matrix coupling_;
public:
  MatrixStar(std::vector<double> energies, Matrix coupling)
      : energies_(std::move(energies)), coupling_(std::move(coupling)) {
    detail::require(!energies_.empty() && energies_.size() == size_t(coupling_.rows()) &&
                    coupling_.cols() && coupling_.allFinite(),"Expected one coupling row per level");
    for (double e : energies_) detail::require(std::isfinite(e),"Nonfinite star energy");
  }
  const auto &energies() const { return energies_; }
  const Matrix &coupling() const { return coupling_; }
  MatrixSpectrum spectrum() const {
    std::vector<MatrixPole> lines;
    for (size_t j = 0; j < energies_.size(); ++j)
      lines.push_back({energies_[j],coupling_.row(j).adjoint()*coupling_.row(j)});
    return MatrixSpectrum::from_bands({},std::move(lines)).merge_poles();
  }
  Matrix operator()(Complex z) const { return spectrum()(z); }
};

inline MatrixStar matrix_star(const MatrixSpectrum &s) {
  detail::require(s.bands().empty(),"Discretize the continuum before forming a star");
  detail::check_bath(s);
  const auto star = s.merge_poles();
  std::vector<double> e;
  std::vector<Matrix> rows;
  for (const auto &p : star.poles()) {
    const auto [v,d] = detail::bath_range(p.weight);
    e.insert(e.end(),d.size(),p.energy);
    rows.push_back(d.asDiagonal()*v.adjoint());
  }
  Matrix w(e.size(),s.dimension());
  Eigen::Index i = 0;
  for (const auto &a : rows) {
    w.middleRows(i,a.rows()) = a;
    i += a.rows();
  }
  return MatrixStar(std::move(e),std::move(w));
}

class BlockChain {
  Matrix coupling_;
  std::vector<Matrix> onsite_, hopping_;

  Matrix hamiltonian() const {
    Eigen::Index n = 0, k = 0;
    for (const auto &a : onsite_) n += a.rows();
    Matrix h = Matrix::Zero(n,n);
    for (size_t i = 0; i < onsite_.size(); ++i) {
      const auto d = onsite_[i].rows();
      h.block(k,k,d,d) = onsite_[i];
      if (i) {
        const auto &b = hopping_[i-1];
        h.block(k,k-b.cols(),d,b.cols()) = b;
        h.block(k-b.cols(),k,b.cols(),d) = b.adjoint();
      }
      k += d;
    }
    return h;
  }
public:
  BlockChain(Matrix coupling, std::vector<Matrix> onsite, std::vector<Matrix> hopping)
      : coupling_(std::move(coupling)), onsite_(std::move(onsite)), hopping_(std::move(hopping)) {
    detail::require(onsite_.size() == hopping_.size()+1 && coupling_.cols(),"Invalid block counts");
    for (size_t i = 0; i < onsite_.size(); ++i) {
      auto &a = onsite_[i];
      detail::check_matrix(a);
      const auto &v = i ? hopping_[i-1] : coupling_;
      detail::require((a-a.adjoint()).stableNorm() <= detail::rank_tolerance(int(a.rows()))*a.stableNorm() &&
                      v.rows() == a.rows() && v.allFinite() && (!i || v.cols() == onsite_[i-1].rows()),
                      "Invalid Hermitian block or coupling dimensions");
      a = detail::hermitian_part(a);
    }
  }
  const Matrix &coupling() const { return coupling_; }
  const auto &onsite() const { return onsite_; }
  const auto &hopping() const { return hopping_; }
  BlockChain truncated(size_t sites) const {
    detail::require(sites && sites <= onsite_.size(),"Invalid block truncation");
    return {coupling_,{onsite_.begin(),onsite_.begin()+sites},{hopping_.begin(),hopping_.begin()+(sites-1)}};
  }
  Matrix operator()(Complex z) const {
    detail::require(detail::finite(z),"Invalid frequency");
    Matrix tail;
    for (size_t j = onsite_.size(); j-- > 0;) {
      const auto &v = j ? hopping_[j-1] : coupling_;
      Matrix a = -onsite_[j];
      a.diagonal().array() += z;
      if (tail.size()) a -= tail;
      Eigen::FullPivLU<Matrix> lu(a);
      if (!lu.isInvertible()) {
        // A singular subchain can be a regular zero of the full fraction.
        Matrix full = -hamiltonian();
        full.diagonal().array() += z;
        const auto inverse = detail::GFOperations<MatrixSpectrum>::invert(full);
        const auto d = coupling_.rows();
        return coupling_.adjoint()*inverse.topLeftCorner(d,d)*coupling_;
      }
      tail = v.adjoint()*lu.solve(v);
      detail::check_matrix(tail);
    }
    return tail;
  }
  MatrixSpectrum spectrum() const {
    Matrix h = hamiltonian();
    const double center = detail::jacobi_origin(h.diagonal().real().minCoeff(),h.diagonal().real().maxCoeff());
    h.diagonal().array() -= center;
    const auto eig = detail::gap_eigen(h);
    const Matrix v = eig.eigenvectors().topRows(coupling_.rows()).adjoint()*coupling_;
    const Eigen::VectorXd e = eig.eigenvalues().array()+center;
    return MatrixStar({e.data(),e.data()+e.size()},v).spectrum();
  }
};

inline BlockChain matrix_to_chain(const MatrixStar &star, size_t sites = 0, double rank_tol = 1e-13) {
  detail::require(rank_tol >= 0 && rank_tol < 1,"Invalid relative rank tolerance");
  const auto &e = star.energies();
  const auto [lo,hi] = std::minmax_element(e.begin(),e.end());
  const double c = detail::jacobi_origin(*lo,*hi), scale = std::max(*hi-c,c-*lo);
  Eigen::VectorXd x(e.size());
  for (size_t j = 0; j < e.size(); ++j) x(j) = scale ? (e[j]-c)/scale : 0.;
  Matrix r = star.coupling(), initial;
  std::vector<Matrix> basis, a, b;
  Eigen::Index used = 0;
  while (used < x.size() && (!sites || a.size() < sites)) {
    // Factor the residual directly: diagonalizing r^H r would square its
    // condition number. A rank loss shrinks the next hopping block.
    Eigen::JacobiSVD<Matrix> svd(r,Eigen::ComputeThinU | Eigen::ComputeThinV);
    if (svd.info() != Eigen::Success) throw std::runtime_error("Block Lanczos SVD failed");
    svd.setThreshold(rank_tol);
    const Eigen::Index k = std::min(svd.rank(),x.size()-used);
    if (!k) break;
    Matrix q = svd.matrixU().leftCols(k);
    Matrix h = svd.singularValues().head(k).asDiagonal()*svd.matrixV().leftCols(k).adjoint();
    if (a.empty()) initial = h;
    else b.push_back(scale*h);
    used += k;
    r = x.asDiagonal()*q;
    Matrix onsite = detail::hermitian_part(q.adjoint()*r)*scale;
    onsite.diagonal().array() += c;
    a.push_back(std::move(onsite));
    basis.push_back(std::move(q));
    const double norm = r.stableNorm();
    for (int pass = 0; pass < 2; ++pass)
      for (const auto &u : basis) r -= u*(u.adjoint()*r).eval();
    if (r.stableNorm() <= rank_tol*norm) break;
  }
  detail::require(!a.empty() && (!sites || a.size() == sites),"Insufficient active blocks for requested chain");
  return {std::move(initial),std::move(a),std::move(b)};
}

inline BlockChain matrix_to_chain(const MatrixSpectrum &s, size_t sites = 0, double rank_tol = 1e-13) {
  detail::check_bath(s);
  return matrix_to_chain(matrix_star(detail::matrix_nodes(s,sites)),sites,rank_tol);
}
} // namespace zeleno
