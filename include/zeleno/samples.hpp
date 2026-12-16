// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once

#include "conventions.hpp"
#include "dyson.hpp"
#include "table.hpp"
#include "thermal.hpp"
#include <iomanip>
#include <variant>

namespace zeleno {

namespace detail {
inline std::vector<Complex> inverse_samples(std::span<const Complex> values) {
  std::vector<Complex> result;
  result.reserve(values.size());
  for (auto v : values) {
    if (v == 0.) throw std::domain_error("Zero Green function at sample "+std::to_string(result.size()));
    result.push_back(inverse(v));
  }
  return result;
}
} // namespace detail

class RealFrequencyGF {
  std::vector<double> omega_;
  std::vector<Complex> values_;
  Statistics statistics_;
  double eta_;
  Conventions conventions_;
  std::vector<double> cancellation_;

  void match(const RealFrequencyGF &other) const {
    conventions_.require_compatible(other.conventions_);
    detail::require(statistics_ == other.statistics_ && eta_ == other.eta_ && omega_ == other.omega_,
                    "Real frequencies, statistics or imaginary offsets differ");
  }
  RealFrequencyGF result(DysonSeries r) const {
    RealFrequencyGF out(omega_,std::move(r.value),statistics_,eta_,conventions_);
    out.cancellation_ = std::move(r.cancellation);
    return out;
  }

public:
  RealFrequencyGF(std::vector<double> omega, std::vector<Complex> values,
                  Statistics statistics = Statistics::fermion, double eta = 0., Conventions conventions = {})
      : omega_(std::move(omega)), values_(std::move(values)), statistics_(statistics), eta_(eta),
        conventions_(std::move(conventions)) {
    detail::check_conventions(conventions_,statistics_);
    detail::check_table(omega_,values_);
    detail::require(eta >= 0 && std::isfinite(eta), "Expected a finite nonnegative retarded offset");
  }
  const auto &omega() const { return omega_; }
  const auto &values() const { return values_; }
  const auto &cancellation() const { return cancellation_; }
  Statistics statistics() const { return statistics_; }
  double eta() const { return eta_; }
  const Conventions &conventions() const { return conventions_; }

  RealFrequencyGF inverse() const {
    return RealFrequencyGF(omega_,detail::inverse_samples(values_),statistics_,eta_,conventions_);
  }
  RealFrequencyGF operator+(const RealFrequencyGF &other) const {
    match(other);
    auto v = values_;
    for (size_t j = 0; j < v.size(); ++j) v[j] += other.values_[j];
    return RealFrequencyGF(omega_,std::move(v),statistics_,eta_,conventions_);
  }
  RealFrequencyGF operator-(const RealFrequencyGF &other) const {
    match(other);
    auto v = values_;
    for (size_t j = 0; j < v.size(); ++j) v[j] -= other.values_[j];
    return RealFrequencyGF(omega_,std::move(v),statistics_,eta_,conventions_);
  }

  // Only for scalar correlations with a real spectral measure.
  Spectrum spectral_density() const {
    std::vector<double> imaginary;
    for (auto v : values_) imaginary.push_back(v.imag());
    return Spectrum::from_imaginary_part(omega_,std::move(imaginary));
  }
  RealFrequencyGF dyson(const RealFrequencyGF &sigma) const {
    match(sigma);
    return result(zeleno::dyson(values_,sigma.values_));
  }
  RealFrequencyGF self_energy(const RealFrequencyGF &g) const {
    match(g);
    return result(zeleno::self_energy(values_,g.values_));
  }
};

class ImaginaryTimeGF;

class MatsubaraGF {
  std::vector<double> omega_;
  std::vector<Complex> values_;
  double beta_;
  Statistics statistics_;
  Conventions conventions_;
  bool conjugation_imposed_;
  std::vector<double> cancellation_;

  void match(const MatsubaraGF &other) const {
    conventions_.require_compatible(other.conventions_);
    detail::require(statistics_ == other.statistics_ && beta_ == other.beta_ && omega_ == other.omega_,
                    "Matsubara frequencies, statistics or inverse temperatures differ");
  }
  MatsubaraGF result(DysonSeries r, bool other_imposed = true) const {
    MatsubaraGF out(omega_,r.value,beta_,statistics_,MatsubaraLayout::full,1e-10,conventions_);
    out.conjugation_imposed_ = conjugation_imposed_ && other_imposed;
    out.cancellation_ = std::move(r.cancellation);
    return out;
  }

public:
  MatsubaraGF(std::span<const double> omega, std::span<const Complex> values, double beta,
              Statistics statistics = Statistics::fermion, MatsubaraLayout layout = MatsubaraLayout::full,
              double rtol = 1e-10, Conventions conventions = {})
      : values_(matsubara_values(omega,values,beta,statistics,layout,rtol)), beta_(beta), statistics_(statistics),
        conventions_(std::move(conventions)), conjugation_imposed_(layout == MatsubaraLayout::positive_conjugate) {
    detail::check_conventions(conventions_,statistics_,beta_);
    // The inverse transform uses the exact grid even for rounded solver files.
    int n = -int(values_.size()/2);
    for (size_t j = 0; j < values_.size(); ++j) omega_.push_back(matsubara(n++,beta,statistics));
  }
  const auto &omega() const { return omega_; }
  const auto &values() const { return values_; }
  const auto &cancellation() const { return cancellation_; }
  double beta() const { return beta_; }
  Statistics statistics() const { return statistics_; }
  const Conventions &conventions() const { return conventions_; }
  bool conjugation_imposed() const { return conjugation_imposed_; }

  MatsubaraGF inverse() const {
    return result({detail::inverse_samples(values_),{}});
  }
  MatsubaraGF operator+(const MatsubaraGF &other) const {
    match(other);
    auto v = values_;
    for (size_t j = 0; j < v.size(); ++j) v[j] += other.values_[j];
    return result({std::move(v),{}},other.conjugation_imposed_);
  }
  MatsubaraGF operator-(const MatsubaraGF &other) const {
    match(other);
    auto v = values_;
    for (size_t j = 0; j < v.size(); ++j) v[j] -= other.values_[j];
    return result({std::move(v),{}},other.conjugation_imposed_);
  }

  MatsubaraGF dyson(const MatsubaraGF &sigma) const {
    match(sigma);
    return result(zeleno::dyson(values_,sigma.values_),sigma.conjugation_imposed_);
  }
  MatsubaraGF self_energy(const MatsubaraGF &g) const {
    match(g);
    return result(zeleno::self_energy(values_,g.values_),g.conjugation_imposed_);
  }
  ImaginaryTimeGF to_tau(std::vector<double> tau, std::span<const Complex> moments = {}, double atol = 1e-12) const;
};

class ImaginaryTimeGF {
  std::vector<double> tau_;
  std::vector<Complex> values_;
  double beta_;
  Statistics statistics_;
  Conventions conventions_;

public:
  ImaginaryTimeGF(std::vector<double> tau, std::vector<Complex> values, double beta,
                  Statistics statistics = Statistics::fermion, Conventions conventions = {})
      : tau_(std::move(tau)), values_(std::move(values)), beta_(beta), statistics_(statistics),
        conventions_(std::move(conventions)) {
    detail::check_conventions(conventions_,statistics_,beta_);
    detail::check_table(tau_,values_);
    detail::require(tau_.front() == 0. && tau_.back() == beta, "Expected both thermal endpoints 0 and beta");
  }
  const auto &tau() const { return tau_; }
  const auto &values() const { return values_; }
  double beta() const { return beta_; }
  Statistics statistics() const { return statistics_; }
  const Conventions &conventions() const { return conventions_; }

  MatsubaraGF to_iw(int count) const {
    const auto iw = matsubara_grid(count,beta_,statistics_,true);
    std::vector<double> omega;
    std::vector<int> indices;
    int n = -count;
    for (auto v : iw) {
      omega.push_back(v.imag());
      indices.push_back(n++);
    }
    return MatsubaraGF(omega,tau_to_iw(tau_,values_,indices,statistics_),beta_,statistics_,
                       MatsubaraLayout::full,1e-10,conventions_);
  }
};

inline ImaginaryTimeGF MatsubaraGF::to_tau(std::vector<double> tau, std::span<const Complex> moments,
                                            double atol) const {
  detail::check_grid(tau);
  detail::require(tau.front() == 0. && tau.back() == beta_, "Expected both thermal endpoints 0 and beta");
  auto values = iw_to_tau_moments(values_,beta_,tau,moments,statistics_,atol);
  return ImaginaryTimeGF(std::move(tau),std::move(values),beta_,statistics_,conventions_);
}

using SampledGF = std::variant<RealFrequencyGF,MatsubaraGF,ImaginaryTimeGF>;

inline SampledGF read_gf(const std::string &path) {
  std::ifstream file(path);
  if (!file) throw std::runtime_error(path+": cannot open samples");
  std::string line, tag, version, domain, kind, extra;
  std::getline(file,line);
  std::istringstream meta(line);
  meta.imbue(std::locale::classic());
  double scale;
  if (!(meta >> tag >> version >> domain >> kind >> extra) || !detail::numeric_field(extra,scale) ||
      tag != "#" || (version != "zeleno-v1" && version != "zeleno-v2") ||
      (kind != "fermion" && kind != "boson"))
    throw std::invalid_argument(path+": invalid Green function header");
  std::map<std::string,std::string> labels;
  if (version == "zeleno-v2") {
    size_t count;
    detail::require(bool(meta >> count) && count,"Missing conventions");
    for (size_t j = 0; j < count; ++j) {
      std::string key, value;
      detail::require(bool(meta >> std::quoted(key) >> std::quoted(value)) && labels.emplace(key,value).second,
                      "Invalid convention record");
    }
  }
  detail::require(!(meta >> extra),"Extra Green function header field");
  const Conventions conventions(std::move(labels));
  const auto statistics = kind == "fermion" ? Statistics::fermion : Statistics::boson;
  std::vector<double> grid;
  std::vector<Complex> values;
  for (auto [x,r,i] : detail::table_rows<double,double,double>(file,path,1)) {
    grid.push_back(x);
    values.emplace_back(r,i);
  }
  if (domain == "real") return RealFrequencyGF(std::move(grid),std::move(values),statistics,scale,conventions);
  if (domain == "iw") return MatsubaraGF(grid,values,scale,statistics,MatsubaraLayout::full,1e-10,conventions);
  if (domain == "tau") return ImaginaryTimeGF(std::move(grid),std::move(values),scale,statistics,conventions);
  throw std::invalid_argument(path+": unknown Green function domain");
}

inline void write_gf(std::ostream &output, const SampledGF &samples) {
  std::ostringstream text;
  text.imbue(std::locale::classic());
  text << std::setprecision(std::numeric_limits<double>::max_digits10);
  std::visit([&](const auto &g) {
    using G = std::decay_t<decltype(g)>;
    constexpr bool real = std::is_same_v<G,RealFrequencyGF>, time = std::is_same_v<G,ImaginaryTimeGF>;
    const auto &labels = g.conventions().labels();
    text << (labels.empty() ? "# zeleno-v1 " : "# zeleno-v2 ") << (real ? "real" : time ? "tau" : "iw")
         << (g.statistics() == Statistics::fermion ? " fermion " : " boson ");
    if constexpr (real) text << g.eta();
    else text << g.beta();
    if (!labels.empty()) {
      text << ' ' << labels.size();
      for (const auto &[k,v] : labels) text << ' ' << std::quoted(k) << ' ' << std::quoted(v);
    }
    text << '\n';
    for (size_t j = 0; j < g.values().size(); ++j) {
      if constexpr (time) text << g.tau()[j];
      else text << g.omega()[j];
      text << ' ' << g.values()[j].real() << ' ' << g.values()[j].imag() << '\n';
    }
  },samples);
  if (!(output << text.view())) throw std::runtime_error("Writing Green function failed");
}

inline void write_gf(const std::string &path, const SampledGF &samples) {
  std::ofstream file(path);
  if (!file) throw std::runtime_error(path+": cannot write samples");
  write_gf(file,samples);
  file.close();
  if (!file) throw std::runtime_error(path+": writing Green function failed");
}

} // namespace zeleno
