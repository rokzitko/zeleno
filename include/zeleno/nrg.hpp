// SPDX-License-Identifier: GPL-3.0-or-later
// Kernel and mesh conventions: NRG Ljubljana, c++/broadening.hpp and
// tools/broaden/ (Rok Zitko). All energies here are in physical units.
#pragma once

#include "batch.hpp"
#include <array>
#include <fstream>
#include <map>
#include <numeric>
#include <string>

namespace zeleno {

enum class Crossover { peak, output };
enum class Convolution { gaussian, fermi_derivative };

// Average signed masses, not sampled densities. Empty runs still count.
inline std::vector<Pole> z_average(std::span<const std::vector<Pole>> runs) {
  detail::require(!runs.empty(), "At least one twist is required");
  std::map<double,detail::Sum> totals;
  for (const auto &run : runs)
    for (const auto &[e,w] : run) {
      detail::require(std::isfinite(e) && detail::finite(w), "Nonfinite spectral bin");
      totals[e] += w;
    }
  std::vector<Pole> result;
  result.reserve(totals.size());
  for (const auto &[e,total] : totals) result.push_back({e,total.value()/double(runs.size())});
  return result;
}

namespace detail {
inline double log_ratio(double a, double b) {
  if (std::abs(a-b) < b/2) return std::log1p((a-b)/b);
  return std::log(a)-std::log(b);
}

// A line beyond the accumulation point has unit weight on |x| > a in the
// shifted coordinates |x|-a, |e|-a. It contributes nothing to |x| <= a:
// the unshifted kernel there would add spurious weight inside the gap.
inline double nrg_log(double x, double e, double alpha, double accumulation = 0) {
  if (x == 0 || e == 0 || std::signbit(x) != std::signbit(e)) return 0;
  double a = std::abs(x), b = std::abs(e);
  if (b > accumulation && a <= accumulation) return 0;
  if (a > accumulation && b > accumulation) {
    a -= accumulation;
    b -= accumulation;
  }
  const double u = log_ratio(a,b)/alpha-alpha/4;
  return std::exp(-u*u)/std::sqrt(pi)/alpha/a;
}

// Unit-width kernel. The second form avoids overflow in cosh(u).
inline double linear_kernel(double u, Convolution kernel) {
  if (kernel == Convolution::gaussian) return std::exp(-u*u/2)/std::sqrt(2*pi);
  const double a = std::exp(-std::abs(u));
  return a/((1+a)*(1+a));
}

inline double crossover_kernel(double x, double e, double alpha, double omega0, Crossover crossover, double accumulation) {
  const double scale = std::abs(crossover == Crossover::peak ? e : x);
  const double u = scale > 0 ? std::min(0.,log_ratio(scale,omega0)/alpha) :
                               -std::numeric_limits<double>::infinity();
  const double h = std::exp(-u*u);
  double kernel = h == 0 ? 0 : h*nrg_log(x,e,alpha,accumulation);
  if (u != 0) {
    const double v = (x-e)/omega0;
    kernel += -std::expm1(-u*u)*std::exp(-v*v)/std::sqrt(pi)/omega0;
  }
  return kernel;
}
} // namespace detail

inline std::vector<Complex> nrg_broaden(std::span<const Pole> poles, std::span<const double> omega,
                                        double alpha, double omega0, Crossover crossover, double accumulation = 0) {
  detail::require(alpha > 0 && std::isfinite(alpha) && omega0 > 0 && std::isfinite(omega0) &&
                  accumulation >= 0 && std::isfinite(accumulation), "Invalid NRG broadening scales");
  for (const auto &[e,w] : poles)
    detail::require(std::isfinite(e) && detail::finite(w), "Nonfinite spectral bin");
  std::vector<Complex> result;
  result.reserve(omega.size());
  for (double x : omega) {
    detail::require(std::isfinite(x), "Nonfinite frequency");
    detail::Sum sum;
    for (const auto &[e,w] : poles) sum += w*detail::crossover_kernel(x,e,alpha,omega0,crossover,accumulation);
    result.push_back(sum.value());
  }
  return result;
}

// Native double pairs/triples, as in read_bins. Retain the compensated
// accumulators across chunks so file blocking never changes the sums.
inline std::vector<Complex> nrg_broaden_file(const std::string &path, std::span<const double> omega,
    double alpha, double omega0, Crossover crossover, double accumulation = 0., bool complex_weights = false,
    size_t chunk_size = 16384, size_t workers = 1) {
  detail::require(chunk_size && chunk_size <= size_t(std::numeric_limits<std::streamsize>::max())/(3*sizeof(double)) &&
                  workers, "Invalid chunk size or worker count");
  nrg_broaden({},omega,alpha,omega0,crossover,accumulation);
  std::ifstream input(path,std::ios::binary);
  if (!input) throw std::runtime_error("Cannot open spectral bins");
  const size_t columns = complex_weights ? 3 : 2;
  std::vector<double> buffer(chunk_size*columns);
  std::vector<Pole> lines;
  std::vector<detail::Sum> sums(omega.size());
  while (input) {
    input.read(reinterpret_cast<char *>(buffer.data()),std::streamsize(buffer.size()*sizeof(double)));
    if (input.bad() || (input.fail() && !input.eof())) throw std::runtime_error("Reading spectral bins failed");
    const size_t bytes = input.gcount();
    detail::require(bytes%(columns*sizeof(double)) == 0, "Incomplete spectral record");
    lines.clear();
    for (size_t i = 0; i < bytes/sizeof(double); i += columns) {
      const Complex w(buffer[i+1],complex_weights ? buffer[i+2] : 0.);
      detail::require(std::isfinite(buffer[i]) && detail::finite(w), "Nonfinite spectral bin");
      if (w != 0.) lines.push_back({buffer[i],w});
    }
    if (lines.empty()) continue;
    detail::parallel_points(omega.size(),workers,[&](size_t i) {
      for (auto [e,w] : lines) sums[i] += w*detail::crossover_kernel(omega[i],e,alpha,omega0,crossover,accumulation);
    });
  }
  std::vector<Complex> out;
  for (const auto &s : sums) out.push_back(s.value());
  return out;
}

// NRG Ljubljana fixed-width final pass: interior cell quadrature, no
// normalization. This is not a full-domain convolution of an interpolant.
inline std::vector<Complex> nrg_convolve(std::span<const double> omega, std::span<const Complex> density,
                                         double sigma, Convolution kernel) {
  detail::check_table(omega,density);
  detail::require(omega.size() >= 3 && sigma > 0 && std::isfinite(sigma), "Invalid NRG convolution mesh or width");
  std::vector<Complex> result(density.begin(),density.end());
  for (size_t i = 1; i+1 < omega.size(); ++i) {
    if (std::abs(omega[i]) >= 100*sigma) continue;
    detail::Sum sum;
    for (size_t j = 1; j+1 < omega.size(); ++j) {
      const double u = (omega[i]-omega[j])/sigma;
      const double cell = (omega[j+1]-omega[j-1])/2;
      sum += density[j]*(detail::linear_kernel(u,kernel)*cell/sigma);
    }
    result[i] = sum.value();
  }
  return result;
}

// FDM workflow: convolve the linear interpolant with -f', continuing the
// two endpoint values to infinity. Integrate outwards from each output
// knot, so every panel is on one side of the kernel maximum.
inline std::vector<Complex> thermal_convolve(std::span<const double> omega, std::span<const Complex> density,
                                             double sigma) {
  detail::check_table(omega,density);
  detail::require(sigma > 0 && std::isfinite(sigma), "Invalid thermal width");
  std::vector<Complex> result;
  result.reserve(omega.size());
  for (size_t i = 0; i < omega.size(); ++i) {
    detail::Sum sum;
    for (bool right : {false,true}) {
      size_t j = i;
      double tail = 0.5;
      while (right ? j+1 < omega.size() : j > 0) {
        const size_t k = right ? j+1 : j-1;
        const double h = std::abs(omega[k]-omega[j]), t = h/sigma;
        const double next = fermi(std::abs(omega[k]-omega[i]),sigma);
        if (t < 0.0625) {
          // Avoid cancellation of nearly equal Fermi values. Four-point
          // Gauss-Legendre on this short panel is accurate to roundoff.
          constexpr double nodes[] = {0.06943184420297371,0.33000947820757187,0.6699905217924281,0.9305681557970262};
          constexpr double weights[] = {0.17392742256872693,0.32607257743127305,0.32607257743127305,0.17392742256872693};
          const double a = std::abs(omega[j]-omega[i])/sigma;
          for (int p = 0; p < 4; ++p) {
            const double u = nodes[p];
            sum += ((1-u)*density[j]+u*density[k])*
                   (t*weights[p]*detail::linear_kernel(a+u*t,Convolution::fermi_derivative));
          }
        } else {
          // Integration by parts: nodal weights are differences between
          // the endpoint occupations and their panel average.
          const double mean = -(sigma/h)*std::log1p(tail*std::expm1(-t));
          sum += (tail-mean)*density[j];
          sum += (mean-next)*density[k];
        }
        j = k;
        tail = next;
        if (!tail) break;
      }
      sum += tail*density[j];
    }
    result.push_back(sum.value());
  }
  return result;
}

struct AdaptivePole {
  double energy, sensitivity;
  Complex weight;
};

struct AdaptiveRun {
  double z, lambda, temperature, bandrescale;
  std::string name;
  bool imaginary;
  std::vector<AdaptivePole> bins;
  Complex elastic;

  void validate() const {
    detail::require(z > 0 && z <= 1 && lambda > 1 && std::isfinite(lambda) && temperature > 0 &&
                    std::isfinite(temperature) && bandrescale > 0 && std::isfinite(bandrescale) && !name.empty(),
                    "Invalid adaptive NRG metadata");
    detail::require(detail::finite(elastic) && (imaginary || elastic.imag() == 0), "Invalid elastic weight");
    const double cap = std::max(0.01,8*std::log(lambda))*(1+8*std::numeric_limits<double>::epsilon());
    for (const auto &[e,s,w] : bins)
      detail::require(e != 0 && std::isfinite(e) && s >= 0.01 && s <= cap && detail::finite(w) &&
                      (imaginary || w.imag() == 0), "Invalid adaptive bin");
  }
};

struct AdaptiveResult {
  std::vector<Complex> density;
  Complex elastic;
};

namespace detail {
struct AdaptivePeaks {
  std::vector<std::pair<Pole,double>> peaks;
  Complex elastic;
};

inline AdaptivePeaks prepare_adaptive(std::span<const AdaptiveRun> runs, double alpha) {
  require(!runs.empty() && alpha > 0 && std::isfinite(alpha), "Expected twists and a positive width factor");
  const auto &ref = runs.front();
  std::vector<double> twists;
  std::map<std::pair<double,double>,Sum> bins;
  Sum elastic;
  for (const auto &run : runs) {
    run.validate();
    require(run.lambda == ref.lambda && run.temperature == ref.temperature &&
            run.bandrescale == ref.bandrescale && run.name == ref.name && run.imaginary == ref.imaginary,
            "Incompatible adaptive NRG runs");
    twists.push_back(run.z);
    elastic += run.elastic;
    for (const auto &[e,s,w] : run.bins) bins[{e,s}] += w;
  }
  std::sort(twists.begin(),twists.end());
  const double count = double(runs.size()), spacing = 1/count;
  for (size_t i = 0; i < twists.size(); ++i) {
    const double next = i+1 < twists.size() ? twists[i+1] : twists.front()+1;
    require(std::abs(next-twists[i]-spacing) <= 1e-6*spacing, "Expected uniformly spaced twists modulo one");
  }
  AdaptivePeaks result{{},elastic.value()/count};
  for (const auto &[key,total] : bins) {
    const auto weight = total.value()/count;
    if (weight == 0.) continue;
    const double width = (alpha/count)*key.second;
    require(width > 0 && std::isfinite(width*width), "Unrepresentable adaptive width");
    result.peaks.push_back({{key.first,weight},width});
  }
  return result;
}

// Limit each peak to eight log widths, using a sorted index so the caller
// may request irregular, repeated or unsorted evaluation points.
inline std::vector<Complex> adaptive_density(const AdaptivePeaks &data, std::span<const double> omega) {
  std::array<std::vector<std::pair<double,size_t>>,2> points;
  for (size_t i = 0; i < omega.size(); ++i) {
    const double x = omega[i];
    require(std::isfinite(x), "Nonfinite frequency");
    if (x != 0) points[x > 0].emplace_back(std::log(std::abs(x)),i);
  }
  for (auto &side : points) std::sort(side.begin(),side.end());
  std::vector<Sum> sums(omega.size());
  for (const auto &[pole,width] : data.peaks) {
    const auto &side = points[pole.energy > 0];
    const double center = std::log(std::abs(pole.energy))+width*width/4;
    auto it = std::lower_bound(side.begin(),side.end(),std::pair{center-8*width,size_t(0)});
    for (; it != side.end() && it->first <= center+8*width; ++it) {
      const auto i = it->second;
      sums[i] += pole.weight*nrg_log(omega[i],pole.energy,width);
    }
  }
  std::vector<Complex> result;
  result.reserve(omega.size());
  for (const auto &s : sums) result.push_back(s.value());
  return result;
}
} // namespace detail

// A delta peak at exactly zero is a separate measure in the log-only pass.
inline AdaptiveResult adaptive_broaden(std::span<const AdaptiveRun> runs, std::span<const double> omega, double alpha) {
  const auto data = detail::prepare_adaptive(runs,alpha);
  return {detail::adaptive_density(data,omega),data.elastic};
}

// Resolve even a narrow log peak independently of the output mesh. The
// default sampling matches the auxiliary grid of NRG Ljubljana's broaden.
inline std::vector<Complex> adaptive_convolve(std::span<const AdaptiveRun> runs, std::span<const double> omega,
                                              double alpha, double sigma, Convolution kernel, unsigned refinement = 1) {
  const auto data = detail::prepare_adaptive(runs,alpha);
  detail::require(sigma > 0 && std::isfinite(sigma) && refinement > 0, "Invalid convolution width or refinement");
  if (omega.empty()) return {};
  const double cutoff = kernel == Convolution::gaussian ? 8 : 38;
  double extent = 0;
  for (double x : omega) {
    detail::require(std::isfinite(x), "Nonfinite frequency");
    extent = std::max(extent,std::abs(x));
  }
  extent += (cutoff+1)*sigma;
  detail::require(std::isfinite(extent), "Invalid convolution extent");
  double low = std::log(extent), step = std::log(1.01);
  detail::WarningBatch warnings;
  for (size_t j = 0; j < data.peaks.size(); ++j) {
    const auto &[pole,width] = data.peaks[j];
    warnings.index = j;
    const double scale = width*std::abs(pole.energy);
    if (scale <= detail::resolution*sigma)
      detail::warn("Adaptive convolution",sigma/scale,"line at E=",pole.energy," has width ",scale,
                   " far below sigma=",sigma,". Check units and elastic-line classification.");
    low = std::min(low,std::log(std::abs(pole.energy))+width*(width/4-8));
    step = std::min(step,width/4);
  }
  warnings.flush();
  const double high = std::log(extent);
  std::vector<double> grid{0.};
  if (low < high) {
    step /= refinement;
    const double n = 1+std::ceil((high-low)/step)+2;
    // Reject pathological requests before allocating the grid and accumulators.
    if (!(n <= 4000000)) throw std::length_error("Adaptive grid exceeds four million points per half-axis");
    const size_t count = size_t(n);
    grid.resize(2*count+1);
    for (size_t j = 0; j < count; ++j) {
      const double e = std::exp(std::fma(-double(j),step,high));
      grid[j] = -e;
      grid[2*count-j] = e;
    }
    detail::check_grid(grid);
  }
  const auto density = detail::adaptive_density(data,grid);
  std::vector<Complex> result;
  result.reserve(omega.size());
  for (double x : omega) {
    detail::Sum sum;
    sum += data.elastic*(detail::linear_kernel(x/sigma,kernel)/sigma);
    const auto first = std::lower_bound(grid.begin(),grid.end(),x-cutoff*sigma);
    for (size_t j = std::max<size_t>(1,first-grid.begin()); j < grid.size() && grid[j-1]-x < cutoff*sigma; ++j) {
      // Keep the original panel width: both shifted endpoints can round
      // to the same u=(E-x)/sigma for a nearly elastic line. Only clipped
      // panels need the kernel coordinate to locate the integration nodes.
      const double width = grid[j]-grid[j-1];
      const double a = (grid[j-1]-x)/sigma, b = (grid[j]-x)/sigma;
      const bool full = a >= -cutoff && b <= cutoff;
      const double start = std::max(-cutoff,a);
      const double span = full ? width/sigma : std::min(cutoff,b)-start;
      if (span <= 0) continue;
      const int pieces = int(std::ceil(span));
      const double h = span/pieces;
      // Four-point Gauss-Legendre on subintervals at most one sigma wide.
      constexpr double nodes[] = {0.06943184420297371,0.33000947820757187,0.6699905217924281,0.9305681557970262};
      constexpr double weights[] = {0.17392742256872693,0.32607257743127305,0.32607257743127305,0.17392742256872693};
      for (int p = 0; p < pieces; ++p)
        for (int k = 0; k < 4; ++k) {
          const double t = (p+nodes[k])/pieces, v = (pieces-p-nodes[k])/pieces;
          const double u = full && t > .5 ? std::fma(-v,span,b) : std::fma(t,span,start);
          const double right = full ? t : std::clamp(std::fma(u,sigma,x-grid[j-1])/width,0.,1.);
          const double left = full ? v : std::clamp(std::fma(-u,sigma,grid[j]-x)/width,0.,1.);
          sum += (left*density[j-1]+right*density[j])*(h*weights[k]*detail::linear_kernel(u,kernel));
        }
    }
    result.push_back(sum.value());
  }
  return result;
}

} // namespace zeleno
