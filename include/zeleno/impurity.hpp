// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once

#include "causality.hpp"
#include "sums.hpp"

namespace zeleno {

// Spin-symmetric single-orbital Anderson model. epsilon_d is relative
// to mu and Sigma includes the Hartree term. Occupation is per spin.
struct ImpurityParameters {
  double U, epsilon_d, beta, occupation;
  std::optional<double> double_occupancy;
  double atol = 1e-8;
  bool particle_hole = false;
  std::vector<std::string> imposed;
};

inline Finding check_friedel(Complex g_zero, double gamma, double occupation, double temperature,
                             bool wide_band, bool fermi_liquid, double atol = 1e-8) {
  detail::require(detail::finite(g_zero) && std::isfinite(gamma) && gamma >= 0 &&
                  occupation >= 0 && occupation <= 1 && temperature >= 0 && std::isfinite(temperature) &&
                  atol >= 0 && std::isfinite(atol),"Invalid Friedel inputs");
  if (temperature != 0 || !wide_band || !fermi_liquid || gamma == 0)
    return {"Friedel",Status::not_applicable,{},{},{},
            "Local charge requires T=0, a regular Fermi liquid and a flat wide band with positive Gamma"};
  const double s = std::sin(pi*std::min(occupation,1-occupation));
  return detail::comparison("Friedel",detail::checked(-gamma*g_zero.imag()),s*s,atol);
}

namespace detail {
inline void check_impurity_parameters(const ImpurityParameters &p, bool real = false) {
  require(std::isfinite(p.U) && std::isfinite(p.epsilon_d) && p.beta > 0 && (real || std::isfinite(p.beta)) &&
          p.occupation >= 0 && p.occupation <= 1 && p.atol >= 0 && std::isfinite(p.atol) &&
          (!p.double_occupancy || std::isfinite(*p.double_occupancy)),"Invalid impurity parameters");
}

template<class Mesh>
Report impurity_mesh(const Mesh &g, const Mesh &sigma, const Mesh &delta,
                     const ImpurityParameters &p, const Mesh *other, const Mesh *estimator) {
  constexpr bool real = std::same_as<Mesh,RealFrequencyGF>;
  for (auto f : {&g,&sigma,&delta,other,estimator}) if (f) {
    require(f->statistics() == Statistics::fermion && f->omega() == g.omega(),"Expected one common fermionic mesh");
    if constexpr (real) require(f->eta() == g.eta(),"Different imaginary offsets");
    else require(f->beta() == p.beta,"Different inverse temperatures");
    g.conventions().require_compatible(f->conventions());
    const auto &labels = f->conventions().labels();
    require((!labels.contains("spin") || labels.at("spin") == "per_spin") &&
            (!labels.contains("hartree") || labels.at("hartree") == "included"),
            "Impurity audit requires per-spin data and a full self-energy");
  }
  const auto &a = g.values(), &s = sigma.values(), &d = delta.values();
  const size_t n = a.size();
  if constexpr (real) {
    if (p.particle_hole) for (size_t j = 0; j < n; ++j)
      require(g.omega()[j] == -g.omega()[n-1-j],"Particle-hole comparison requires a reflected mesh");
  }
  Report out;
  auto residual = [&](std::string name, auto error) {
    double worst = 0., where = g.omega().front();
    for (size_t j = 0; j < n; ++j) {
      const auto x = checked(error(j)).real();
      if (x > worst) { worst = x; where = g.omega()[j]; }
    }
    out.push_back({name,worst > p.atol ? Status::fail : Status::pass,worst,0.,where,
                   "Maximum absolute residual on the supplied mesh"});
  };
  residual("Dyson",[&](size_t j) {
    Complex z(0,g.omega()[j]);
    if constexpr (real) z = {g.omega()[j],g.eta()};
    return std::abs((z-p.epsilon_d-d[j]-s[j])*a[j]-1.);
  });
  for (const auto &[name,f] : {std::pair{"G",&g},{"Sigma",&sigma},{"Delta",&delta}}) {
    const auto &v = f->values();
    residual(std::string(name)+" causal sign",[&](size_t j) {
      return (!real && j < n/2 ? -1. : 1.)*v[j].imag();
    });
    if constexpr (!real) {
      residual(std::string(name)+" conjugation",[&](size_t j) {
        return std::abs(v[j]-std::conj(v[n-1-j]));
      });
      if (f->conjugation_imposed() && out.back().status == Status::pass) {
        out.back().status = Status::not_applicable;
        out.back().note = "Conjugation imposed by reflection of positive frequencies";
      }
    }
  }
  if (p.particle_hole) {
    out.push_back(comparison("Symmetric level",p.epsilon_d,-p.U/2,p.atol));
    out.push_back(comparison("Half filling",p.occupation,.5,p.atol));
    auto ph = [&](const auto &v, size_t j, double shift) {
      if constexpr (real) return std::abs(v[j]+std::conj(v[n-1-j])-shift);
      else return std::abs(v[j].real()-shift/2);
    };
    residual("Particle-hole G",[&](size_t j) { return ph(a,j,0.); });
    residual("Particle-hole Sigma",[&](size_t j) { return ph(s,j,p.U); });
    residual("Particle-hole Delta",[&](size_t j) { return ph(d,j,0.); });
  }
  if (other) residual("Spin symmetry",[&](size_t j) { return std::abs(a[j]-other->values()[j]); });
  if (estimator) residual("Estimator",[&](size_t j) { return std::abs(s[j]-estimator->values()[j]); });
  if (p.double_occupancy) {
    out.push_back(comparison("Double occupation bounds",*p.double_occupancy,
      std::clamp(*p.double_occupancy,std::max(0.,2*p.occupation-1),p.occupation),p.atol));
    if (p.U == 0.)
      out.push_back(comparison("Noninteracting double occupation",*p.double_occupancy,
                               p.occupation*p.occupation,p.atol));
  }
  if constexpr (!real)
    out.push_back({"Friedel",Status::not_applicable,{},{},{},"Finite beta; use check_friedel at T=0"});
  return out;
}

inline Report mark_imposed(Report out, const ImpurityParameters &p) {
  for (const auto &name : p.imposed) {
    bool found = false;
    for (auto &f : out) if (f.test == name) {
      found = true;
      if (f.status == Status::pass) f.status = Status::not_applicable;
      f.note = "Imposed constraint, not independent. "+f.note;
    }
    require(found,"Unknown imposed impurity check");
  }
  return out;
}

inline void thermal_test(Report &out, const std::string &name, Complex value, Complex shorter,
                         double target, double atol, const std::string &tail) {
  auto f = comparison(name,checked(value),target,atol);
  const double drift = std::abs(checked(value-shorter));
  if (drift > atol) f.status = Status::inconclusive;
  std::ostringstream s;
  s << f.note << "; " << tail << "; half-cutoff shift " << drift;
  f.note = s.str();
  out.push_back(f);
}
} // namespace detail

inline Report audit_impurity(const GF &g, const GF &sigma, const GF &delta, const ImpurityParameters &p,
                             int count = 256, const GF *other_spin = nullptr, const GF *estimator = nullptr) {
  detail::check_impurity_parameters(p);
  detail::require(count >= 2,"Need at least two positive frequencies");
  std::optional<MatsubaraGF> other, estimate;
  if (other_spin) other = other_spin->to_iw(count,p.beta);
  if (estimator) estimate = estimator->to_iw(count,p.beta);
  auto out = detail::impurity_mesh(g.to_iw(count,p.beta),sigma.to_iw(count,p.beta),delta.to_iw(count,p.beta),
                                   p,other ? &*other : nullptr,estimate ? &*estimate : nullptr);
  const double h = p.U*p.occupation, v = h*p.U*(1-p.occupation);
  const auto a = g.high_frequency(3), s = sigma.high_frequency(1), d = delta.high_frequency(1);
  auto check = [&](const char *name, Complex value, double expected) {
    out.push_back(detail::comparison(name,detail::checked(value),expected,p.atol));
  };
  check("G linear",a[0],0.);
  check("G constant",a[1],0.);
  check("Delta linear",d[0],0.);
  check("Delta constant",d[1],0.);
  check("Sigma linear",s[0],0.);
  check("Hartree",s[1],h);
  check("Sigma M0",s[2],v);
  check("Bath M0 nonnegative",d[2],std::max(0.,d[2].real()));
  check("Second spectral moment",a[4],(p.epsilon_d+h)*(p.epsilon_d+h)+v+d[2].real());
  if (g.is_spectral()) {
    const auto r = diagnose_fermion(g.spectrum(),p.atol,p.epsilon_d+h,1/p.beta,p.occupation);
    out.insert(out.end(),r.begin(),r.end());
  } else {
    check("Spectral normalization",a[2],1.);
    check("First spectral moment",a[3],p.epsilon_d+h);
    out.push_back({"Spectral positivity",Status::not_applicable,{},{},{},"No explicit spectral measure"});
  }
  if (a[0] == 0. && a[1] == 0.) {
    auto n = [&](int k) { return matsubara_sum(g,p.beta,k); };
    detail::thermal_test(out,"Matsubara occupation",n(count),n(count/2),p.occupation,p.atol,"GF tail");
    if (p.double_occupancy && s[0] == 0.) {
      auto u = [&](int k) { return matsubara_sum_product(sigma,g,p.beta,k); };
      detail::thermal_test(out,"Interaction energy",u(count),u(count/2),p.U*(*p.double_occupancy),p.atol,"GF tail");
    }
  }
  return detail::mark_imposed(std::move(out),p);
}

inline Report audit_impurity(const MatsubaraGF &g, const MatsubaraGF &sigma, const MatsubaraGF &delta,
                             const ImpurityParameters &p, const MatsubaraGF *other_spin = nullptr,
                             const MatsubaraGF *estimator = nullptr) {
  detail::check_impurity_parameters(p);
  auto out = detail::impurity_mesh(g,sigma,delta,p,other_spin,estimator);
  const size_t n = g.values().size()/2;
  detail::require(n >= 2,"Need at least two positive frequencies");
  const double h = p.U*p.occupation, v = h*p.U*(1-p.occupation), m1 = p.epsilon_d+h;
  auto thermal = [&](const char *name, std::span<const Complex> values, std::vector<Complex> tail, double target) {
    const auto inner = values.subspan(n-n/2,2*(n/2));
    detail::thermal_test(out,name,matsubara_sum(values,p.beta,tail),matsubara_sum(inner,p.beta,tail),
                         target,p.atol,"Assumed equation-of-motion tail through 1/z^2");
  };
  thermal("Matsubara occupation",g.values(),{1.,m1},p.occupation);
  if (p.double_occupancy) {
    std::vector<Complex> product;
    for (size_t j = 0; j < 2*n; ++j) product.push_back(g.values()[j]*sigma.values()[j]);
    thermal("Interaction energy",product,{h,h*m1+v},p.U*(*p.double_occupancy));
  }
  // Necessary conditions on a small subset including the cutoff; do not
  // fit the same assumed moments back to the data and call that a test.
  auto joint = [&](std::string name, const MatsubaraGF &f, double constant, std::vector<Complex> moments) {
    std::vector<Complex> points, values;
    for (size_t j : {size_t(0),size_t(1),n/2,n-1}) {
      if (!points.empty() && f.omega()[n+j] == points.back().imag()) continue;
      points.emplace_back(0.,f.omega()[n+j]);
      values.push_back(f.values()[n+j]-constant);
    }
    auto finding = check_joint(points,values,moments,{},{},{},p.atol).back();
    finding.test = name;
    finding.note = "Joint Gram test with assumed moments; "+finding.note;
    out.push_back(finding);
  };
  joint("G normalization",g,0.,{1.});
  joint("Sigma moments",sigma,h,{v});
  return detail::mark_imposed(std::move(out),p);
}

inline Report audit_impurity(const RealFrequencyGF &g, const RealFrequencyGF &sigma, const RealFrequencyGF &delta,
                             const ImpurityParameters &p, bool wide_band = false, bool fermi_liquid = false,
                             const RealFrequencyGF *other_spin = nullptr, const RealFrequencyGF *estimator = nullptr) {
  detail::check_impurity_parameters(p,true);
  auto out = detail::impurity_mesh(g,sigma,delta,p,other_spin,estimator);
  const auto &labels = g.conventions().labels();
  if (labels.contains("temperature")) {
    double t;
    detail::require(detail::numeric_field(labels.at("temperature"),t) &&
                    (std::isinf(p.beta) ? t == 0 : std::abs(t*p.beta-1.) <= 8*std::numeric_limits<double>::epsilon()),
                    "Temperature and beta differ");
  }
  const auto it = std::find(g.omega().begin(),g.omega().end(),0.);
  const auto j = size_t(it-g.omega().begin());
  if (it == g.omega().end() || g.eta() != 0. ||
      (labels.contains("artificial_width") && labels.at("artificial_width") != "0"))
    out.push_back({"Friedel",Status::not_applicable,{},{},{},"Need an unbroadened retarded sample at zero"});
  else
    out.push_back(check_friedel(g.values()[j],std::max(0.,-delta.values()[j].imag()),p.occupation,
                                1/p.beta,wide_band,fermi_liquid,p.atol));
  const auto s = g.spectral_density();
  for (auto f : {detail::comparison("Window mass",s.moment(0),1.,p.atol),
                 detail::comparison("Window occupation",s.occupation(1/p.beta),p.occupation,p.atol)}) {
    f.status = Status::inconclusive;
    f.note += "; finite window, linear interpolation, no missing lines or tails restored";
    out.push_back(f);
  }
  return detail::mark_imposed(std::move(out),p);
}
} // namespace zeleno
