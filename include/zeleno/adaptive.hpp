// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once

#include "bands.hpp"
#include <numeric>

namespace zeleno {
namespace detail {

inline void unique_grid(std::vector<double> &x) {
  for (double e : x) require(std::isfinite(e),"Nonfinite mesh point");
  std::sort(x.begin(),x.end());
  x.erase(std::unique(x.begin(),x.end()),x.end());
}

inline double magnitude(Complex v) { return std::abs(checked(v)); }
template<class M>
double magnitude(const M &v) {
  require(v.allFinite(),"Nonfinite matrix sample");
  return v.stableNorm();
}

struct Accuracy {
  double atol, rtol;
  size_t limit;
  Accuracy(double a, double r, size_t n) : atol(a), rtol(r), limit(n) {
    require(a >= 0 && r >= 0 && (a > 0 || r > 0) && std::isfinite(a) && std::isfinite(r) && n >= 2,
            "Invalid interpolation tolerance or point limit");
  }
};

// Each input interval is independent. Check the quarters as well as the
// midpoint: an odd distortion of a chord is invisible at its midpoint.
template<class F>
auto tabulate(const std::vector<double> &seeds, F evaluate, Accuracy tol, bool edge_layer = false,
              std::optional<double> singular_edge = {}, double edge_rate = 0.) {
  using V = decltype(evaluate(0.));
  check_grid(seeds);
  std::vector<double> x{seeds.front()};
  std::vector<V> y{evaluate(x.front())};
  magnitude(y.front());
  auto append = [&](auto &self, double a, const V &l, double b, const V &r, int depth) -> void {
    if (x.size() >= tol.limit || depth > 128)
      throw std::runtime_error("Adaptive interpolation exceeded mesh or depth limit");
    const double m = std::midpoint(a,b);
    const double scale = std::max(magnitude(l),magnitude(r));
    if (m > a && m < b) {
      const V mid = evaluate(m);
      auto resolved = [&](double e, const V &v) {
        const double t = (e-a)/(b-a);
        const V residual = v-((1-t)*l+t*r);
        // A hard cutoff can give an inverse vanishing only as 1/log².
        // Resolve its integrated contribution even in the last few ulps.
        const double width = seeds.back()-seeds.front();
        const bool inner = singular_edge && std::abs(e-*singular_edge) <= width/2;
        const double absolute = !edge_layer ? tol.atol : tol.atol*
          (inner ? std::pow(width/(b-a),edge_rate) : std::sqrt(width/(b-a)));
        return magnitude(residual) <= absolute+tol.rtol*std::max(scale,magnitude(v));
      };
      auto check = [&](double e) { return resolved(e,evaluate(e)); };
      if (!resolved(m,mid) || !check(std::midpoint(a,m)) || !check(std::midpoint(m,b))) {
        self(self,a,l,m,mid,depth+1);
        self(self,m,mid,b,r,depth+1);
        return;
      }
    }
    x.push_back(b);
    y.push_back(r);
  };
  for (size_t j = 1; j < seeds.size(); ++j) {
    const V left = y.back(); // recursive appends may reallocate y
    append(append,seeds[j-1],left,seeds[j],evaluate(seeds[j]),0);
  }
  return std::pair{std::move(x),std::move(y)};
}

// Operate on the smooth prefactor, even at a divergent edge. The original
// endpoints determine powers and log scales also for a restricted band.
inline Complex prefactor(const Band &b, std::span<const Complex> d, double e) {
  const auto it = std::lower_bound(b.grid.begin(),b.grid.end(),e);
  const size_t j = it-b.grid.begin();
  if (*it == e) return b.density[j];
  const double a = b.grid[j-1], h = *it-a;
  return piece(b,d,j,a,*it).at((e-a)/h,(*it-e)/h);
}

inline std::vector<double> band_seeds(const Band &b, std::span<const double> cuts, bool retain) {
  const auto [a,c] = b.window;
  std::vector<double> x{a,c};
  for (size_t j = 0; j < b.grid.size(); ++j)
    if (b.grid[j] > a && b.grid[j] < c && (retain || b.density[j] == 0.)) x.push_back(b.grid[j]);
  for (double e : cuts) if (a < e && e < c) x.push_back(e);
  unique_grid(x);
  return x;
}

inline Band replace_table(const Band &b, std::vector<double> x, std::vector<Complex> y) {
  if (x.front() != b.grid.front()) {
    x.insert(x.begin(),b.grid.front());
    y.insert(y.begin(),y.front());
  }
  if (x.back() != b.grid.back()) {
    x.push_back(b.grid.back());
    y.push_back(y.back());
  }
  return Band(std::move(x),std::move(y),b.left_power,b.right_power,Interpolation::linear,
              b.window,b.left_log,b.right_log);
}

// Split at the worst offending knot. For linear input the absolute error
// attains its maximum at a knot. Lock zeros so that no gap gets bridged.
inline Band simplify_band(const Band &b, Accuracy tol) {
  std::vector<size_t> keep{0};
  std::vector<size_t> ends{b.grid.size()-1};
  while (!ends.empty()) {
    const size_t i = keep.back(), j = ends.back();
    double worst = 1;
    size_t split = j;
    for (size_t k = i+1; k < j; ++k) {
      if (b.density[k] == 0. && (b.density[k-1] != 0. || b.density[k+1] != 0.)) {
        split = k;
        break;
      }
      const double h = b.grid[j]-b.grid[i];
      const auto v = linear(b.density[i],b.density[j],(b.grid[k]-b.grid[i])/h,(b.grid[j]-b.grid[k])/h);
      const double error = std::abs(v-b.density[k]);
      const double bound = tol.atol+tol.rtol*std::abs(b.density[k]);
      if (error > worst*bound) {
        worst = bound ? error/bound : std::numeric_limits<double>::infinity();
        split = k;
      }
    }
    if (split != j) ends.push_back(split);
    else {
      keep.push_back(j);
      ends.pop_back();
    }
  }
  std::vector<double> x;
  std::vector<Complex> y;
  for (auto k : keep) { x.push_back(b.grid[k]); y.push_back(b.density[k]); }
  return replace_table(b,std::move(x),std::move(y));
}

} // namespace detail
} // namespace zeleno
