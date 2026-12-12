// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once

#include "diagnostics.hpp"

namespace zeleno {

using TimeTable = std::vector<std::vector<Complex>>;

// Contour units throughout: on two vertical arguments store i times
// the usual Matsubara Green function. The integration measure is -i d tau.
struct ImaginaryBranch {
  std::vector<double> tau;
  TimeTable right, left, vertical; // (t,tau), (tau,t), (tau,tau')
  std::vector<Complex> minus;     // tau=tau'-; vertical stores tau=tau'+
};

class Contour {
  Keldysh real_;
  std::optional<ImaginaryBranch> branch_;

public:
  explicit Contour(Keldysh real, std::optional<ImaginaryBranch> branch = {})
      : real_(std::move(real)), branch_(std::move(branch)) {
    if (!branch_) return;
    const auto &b = *branch_;
    detail::check_grid(b.tau);
    const size_t n = real_.times().size(), m = b.tau.size();
    detail::require(b.tau.front() == 0 && b.minus.size() == m, "Invalid vertical mesh or diagonal");
    for (auto v : b.minus) detail::require(detail::finite(v), "Invalid vertical limit");
    const auto check = [](const TimeTable &a, size_t rows, size_t cols) {
      detail::require(a.size() == rows, "Invalid branch row count");
      for (const auto &row : a) {
        detail::require(row.size() == cols, "Invalid branch column count");
        for (auto v : row) detail::require(detail::finite(v), "Nonfinite contour sample");
      }
    };
    check(b.right,n,m);
    check(b.left,m,n);
    check(b.vertical,m,m);
  }
  const Keldysh &real() const { return real_; }
  const auto &branch() const { return branch_; }
};

namespace detail {
inline TimeTable table(size_t n, size_t m) { return TimeTable(n,std::vector<Complex>(m)); }

inline void same_mesh(const Keldysh &a, const Keldysh &b) {
  require(a.times() == b.times() && a.statistics() == b.statistics(), "Real meshes or statistics differ");
}

template<class F>
Complex trap(const std::vector<double> &x, size_t lo, size_t hi, F f) {
  if (hi <= lo) return 0.;
  Sum sum;
  for (size_t k = lo; k <= hi; ++k)
    sum += (.5*(x[k+(k < hi)]-x[k-(k > lo)]))*f(k);
  return sum.value();
}

// Integrate each panel using its interior limits. Both factors may have
// a discontinuity at the same quadrature node.
template<class F>
Complex vertical_integral(const std::vector<double> &tau, F product) {
  Sum sum;
  for (size_t k = 1; k < tau.size(); ++k)
    sum += Complex(0,-.5*(tau[k]-tau[k-1]))*(product(k-1,true)+product(k,false));
  return sum.value();
}

inline ImaginaryBranch branch_product(const Contour &a, const Contour &b) {
  const auto &t = a.real().times();
  const auto &x = *a.branch(), &y = *b.branch();
  const auto &tau = x.tau;
  const size_t n = t.size(), m = tau.size();
  ImaginaryBranch c{tau,table(n,m),table(m,n),table(m,m),std::vector<Complex>(m)};
  for (size_t i = 0; i < m; ++i) {
    const auto first = [&](size_t k, bool forward) {
      return i == k && forward ? x.minus[i] : x.vertical[i][k];
    };
    for (size_t j = 0; j < m; ++j) {
      c.vertical[i][j] = vertical_integral(tau,[&](size_t k, bool forward) {
        return first(k,forward)*(k == j && !forward ? y.minus[j] : y.vertical[k][j]);
      });
    }
    c.minus[i] = c.vertical[i][i]; // convolution of regular kernels is continuous
    for (size_t j = 0; j < n; ++j) {
      c.left[i][j] = trap(t,0,j,[&](size_t k) { return x.left[i][k]*b.real()(Component::advanced,k,j); })
                   + vertical_integral(tau,[&](size_t k, bool forward) { return first(k,forward)*y.left[k][j]; });
      c.right[j][i] = trap(t,0,j,[&](size_t k) { return a.real()(Component::retarded,j,k)*y.right[k][i]; })
                    + vertical_integral(tau,[&](size_t k, bool forward) {
                        return x.right[j][k]*(k == i && !forward ? y.minus[i] : y.vertical[k][i]);
                      });
    }
  }
  return c;
}

inline Complex initial_term(const Contour &a, const Contour &b, size_t i, size_t j) {
  if (!a.branch()) return 0.;
  const auto &x = *a.branch(), &y = *b.branch();
  return Complex(0,-1)*trap(x.tau,0,x.tau.size()-1,[&](size_t k) { return x.right[i][k]*y.left[k][j]; });
}

inline Complex implicit_step(Complex rhs, Complex coefficient) {
  const auto pivot = checked(1.-coefficient);
  if (std::abs(pivot) <= 64*std::numeric_limits<double>::epsilon())
    throw std::domain_error("Singular implicit Volterra step");
  return checked(rhs/pivot);
}
} // namespace detail

// Solve X^R = B^R + K^R . X^R by forward substitution on each column.
inline TwoTime volterra(const TwoTime &source, const TwoTime &kernel) {
  const auto &t = source.times();
  detail::require(t == kernel.times(), "Volterra meshes differ");
  TimeTable columns(t.size());
  for (size_t j = 0; j < t.size(); ++j) {
    auto &col = columns[j];
    col.resize(t.size()-j);
    col[0] = source(j,j);
    for (size_t i = j+1; i < t.size(); ++i) {
      const auto history = detail::trap(t,j,i,[&](size_t k) { return kernel(i,k)*col[k-j]; });
      col[i-j] = detail::implicit_step(source(i,j)+history,(.5*(t[i]-t[i-1]))*kernel(i,i));
    }
  }
  return TwoTime(t,std::move(columns));
}

inline Contour langreth(const Contour &a, const Contour &b) {
  detail::same_mesh(a.real(),b.real());
  detail::require(a.branch().has_value() == b.branch().has_value() &&
                  (!a.branch() || a.branch()->tau == b.branch()->tau), "Imaginary branches differ");
  const auto &t = a.real().times();
  const size_t n = t.size();
  auto l = detail::table(n,n), g = detail::table(n,n);
  for (size_t i = 0; i < n; ++i)
    for (size_t j = 0; j < n; ++j) {
      const auto initial = detail::initial_term(a,b,i,j);
      const auto product = [&](Component x) {
        return initial + detail::trap(t,0,i,[&](size_t k) {
          return a.real()(Component::retarded,i,k)*b.real()(x,k,j);
        }) + detail::trap(t,0,j,[&](size_t k) {
          return a.real()(x,i,k)*b.real()(Component::advanced,k,j);
        });
      };
      l[i][j] = product(Component::lesser);
      g[i][j] = i == j ? l[i][j] : product(Component::greater);
    }
  std::optional<ImaginaryBranch> branch;
  if (a.branch()) branch = detail::branch_product(a,b);
  return Contour(Keldysh(t,std::move(l),std::move(g),a.real().statistics()),std::move(branch));
}

namespace detail {
// Partial pivoting, shared by all columns on the imaginary branch.
inline void solve_vertical(TimeTable a, TimeTable &rhs) {
  const size_t m = a.size(), cols = rhs.front().size();
  double scale = 1.;
  for (const auto &row : a)
    for (auto v : row) scale = std::max(scale,std::abs(checked(v)));
  for (size_t k = 0; k < m; ++k) {
    size_t pivot = k;
    for (size_t i = k+1; i < m; ++i) if (std::abs(a[i][k]) > std::abs(a[pivot][k])) pivot = i;
    if (std::abs(a[pivot][k]) <= 64*std::numeric_limits<double>::epsilon()*scale)
      throw std::domain_error("Singular vertical Dyson equation");
    std::swap(a[k],a[pivot]);
    std::swap(rhs[k],rhs[pivot]);
    for (size_t i = k+1; i < m; ++i) {
      const auto factor = a[i][k]/a[k][k];
      for (size_t j = k+1; j < m; ++j) a[i][j] -= factor*a[k][j];
      for (size_t j = 0; j < cols; ++j) rhs[i][j] -= factor*rhs[k][j];
    }
  }
  for (size_t i = m; i-- > 0;)
    for (size_t j = 0; j < cols; ++j) {
      Sum v;
      v += rhs[i][j];
      for (size_t k = i+1; k < m; ++k) v += -a[i][k]*rhs[k][j];
      rhs[i][j] = checked(v.value()/a[i][i]);
    }
}

inline ImaginaryBranch dyson_branch(const Contour &bare, const Contour &kernel, const TimeTable &advanced) {
  const auto &b = *bare.branch(), &k = *kernel.branch();
  const auto &t = bare.real().times(), &tau = b.tau;
  const size_t n = t.size(), m = tau.size();
  auto result = b;
  auto a = table(m,m), rhs = table(m,m+n);
  for (size_t i = 0; i < m; ++i) {
    for (size_t j = 0; j < m; ++j) {
      // G^M has the bare jump. Use its plus limit as the unknown, and
      // move the left panel's jump correction to the source.
      const double left = j == 0 ? 0. : (tau[j]-tau[j-1])/2;
      const double right = j+1 == m ? 0. : (tau[j+1]-tau[j])/2;
      const auto v = Complex(0,-1)*k.vertical[i][j];
      a[i][j] = double(i == j)-(left+right)*v;
      rhs[i][j] = b.vertical[i][j]+left*v*(b.minus[j]-b.vertical[j][j]);
    }
    for (size_t j = 0; j < n; ++j)
      rhs[i][m+j] = b.left[i][j]+trap(t,0,j,[&](size_t s) { return k.left[i][s]*advanced[s][j]; });
  }
  solve_vertical(std::move(a),rhs);
  for (size_t i = 0; i < m; ++i) {
    std::copy_n(rhs[i].begin(),m,result.vertical[i].begin());
    std::copy_n(rhs[i].begin()+m,n,result.left[i].begin());
    result.minus[i] += result.vertical[i][i]-b.vertical[i][i];
  }
  for (size_t i = 0; i < n; ++i)
    for (size_t j = 0; j < m; ++j) {
      const auto initial = vertical_integral(tau,[&](size_t s, bool forward) {
        return k.right[i][s]*(s == j && !forward ? result.minus[j] : result.vertical[s][j]);
      });
      result.right[i][j] += initial+trap(t,0,i,[&](size_t s) {
        return kernel.real()(Component::retarded,i,s)*result.right[s][j];
      });
    }
  return result;
}
} // namespace detail

// Cut only the real-time self-energy. The mixed and vertical initial
// correlations, the free propagation and the output retain full support.
inline Contour truncate_memory(const Contour &sigma, double cutoff) {
  detail::require(cutoff >= 0 && std::isfinite(cutoff), "Invalid memory cutoff");
  const auto &a = sigma.real();
  const auto &t = a.times();
  auto l = detail::table(t.size(),t.size()), g = detail::table(t.size(),t.size());
  for (size_t i = 0; i < t.size(); ++i)
    for (size_t j = 0; j < t.size(); ++j)
      if (std::abs(t[i]-t[j]) <= cutoff) {
        l[i][j] = a(Component::lesser,i,j);
        g[i][j] = a(Component::greater,i,j);
      }
  return Contour(Keldysh(t,std::move(l),std::move(g),a.statistics()),sigma.branch());
}

// G = g + K * G, K = g * Sigma. Regular Sigma implies K^R(t,t) =
// K^A(t,t) = 0, hence all real-time recursions are explicit.
inline Contour contour_dyson(const Contour &bare, const Contour &sigma) {
  const auto kernel = langreth(bare,sigma);
  const auto &b = bare.real(), &k = kernel.real();
  const auto &t = b.times();
  const size_t n = t.size();
  auto advanced = detail::table(n,n);
  for (size_t j = 0; j < n; ++j)
    for (size_t i = j+1; i-- > 0;)
      advanced[i][j] = detail::checked(b(Component::advanced,i,j)+detail::trap(t,i,j,[&](size_t s) {
        return k(Component::advanced,i,s)*advanced[s][j];
      }));
  std::optional<ImaginaryBranch> branch;
  if (bare.branch()) branch = detail::dyson_branch(bare,kernel,advanced);
  auto lesser = detail::table(n,n), greater = detail::table(n,n);
  for (size_t i = 0; i < n; ++i)
    for (size_t j = 0; j < n; ++j) {
      Complex initial = 0.;
      if (branch) initial = Complex(0,-1)*detail::trap(branch->tau,0,branch->tau.size()-1,[&](size_t s) {
        return kernel.branch()->right[i][s]*branch->left[s][j];
      });
      const auto solve = [&](Component x, TimeTable &out) {
        out[i][j] = b(x,i,j)+initial
                  + detail::trap(t,0,i,[&](size_t s) { return k(Component::retarded,i,s)*out[s][j]; })
                  + detail::trap(t,0,j,[&](size_t s) { return k(x,i,s)*advanced[s][j]; });
      };
      solve(Component::lesser,lesser);
      solve(Component::greater,greater);
    }
  return Contour(Keldysh(t,std::move(lesser),std::move(greater),b.statistics()),std::move(branch));
}

inline Report diagnose_memory(const Contour &reference, const Contour &shorter, double atol) {
  const auto &a = reference.real(), &b = shorter.real();
  detail::same_mesh(a,b);
  detail::require(atol >= 0 && std::isfinite(atol), "Invalid memory tolerance");
  Report report;
  const auto scan = [&](const char *name, Component x, bool diagonal = false) {
    double drift = 0;
    size_t row = 0, col = 0;
    for (size_t i = 0; i < a.times().size(); ++i)
      for (size_t j = diagonal ? i : 0; j < (diagonal ? i+1 : a.times().size()); ++j) {
        const auto d = detail::checked(std::abs(a(x,i,j)-b(x,i,j))).real();
        if (d > drift) { drift = d; row = i; col = j; }
      }
    std::ostringstream note;
    note << "Maximum absolute change at indices (" << row << ", " << col << ")";
    report.push_back({name,drift <= atol ? Status::pass : Status::inconclusive,drift,atol,{},note.str()});
  };
  scan("Retarded memory drift",Component::retarded);
  scan("Lesser memory drift",Component::lesser);
  scan("Greater memory drift",Component::greater);
  scan("Occupation memory drift",Component::lesser,true);
  return report;
}

} // namespace zeleno
