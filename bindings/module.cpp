// SPDX-License-Identifier: GPL-3.0-or-later
#include <nanobind/nanobind.h>
#include <nanobind/ndarray.h>
#include <nanobind/stl/complex.h>
#include <nanobind/stl/optional.h>
#include <nanobind/stl/pair.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/vector.h>
#include <zeleno/zeleno.hpp>
#include "arrays.hpp"
#include "bands.hpp"

namespace nb = nanobind;
using namespace nb::literals;
using namespace zeleno;
using Data = std::vector<Complex>;

void bind_nrg(nb::module_ &);
void bind_samples(nb::module_ &);
void bind_gf(nb::module_ &);
void bind_solvers(nb::module_ &);
void bind_spectral(nb::module_ &);
#ifdef ZELENO_WITH_EIGEN
void bind_matrix(nb::module_ &);
#endif

NB_MODULE(_core, m) {
  warning_handler = [](const std::string &message) {
    nb::gil_scoped_acquire acquire;
    nb::object category = nb::module_::import_("zeleno").attr("ZelenoNumericalWarning");
    if (PyErr_WarnEx(category.ptr(),message.c_str(),1)) throw nb::python_error();
  };
  m.attr("__version__") = ZELENO_VERSION;
  m.attr("__compiler__") = ZELENO_COMPILER;
  nb::enum_<Statistics>(m,"Statistics",
    "Fermionic antiperiodicity or bosonic periodicity in imaginary time.")
    .value("fermion",Statistics::fermion).value("boson",Statistics::boson);
  nb::enum_<Interpolation>(m,"Interpolation",
    "Linear segments or shape-preserving Steffen cubics for scalar densities.")
    .value("linear",Interpolation::linear).value("steffen",Interpolation::steffen);
  nb::enum_<Kernel>(m,"Kernel",
    "Normalized line shapes; log_gaussian uses a dimensionless width and preserves sign of energy.")
    .value("gaussian",Kernel::gaussian).value("log_gaussian",Kernel::log_gaussian)
    .value("lorentzian",Kernel::lorentzian);
  m.def("fermi",real_args(&fermi),"energy"_a,"temperature"_a,
        "Return the Fermi factor at energy relative to mu. Temperature is nonnegative; at T=0 the value"
        " at zero is one half.");
  m.def("matsubara",real_args(&matsubara),"n"_a,"beta"_a,"statistics"_a=Statistics::fermion,
        "Return real omega_n in energy units for integer n and positive inverse temperature beta. "
        "Multiply by 1j for the complex argument.");
  m.def("matsubara_grid",[](int n, Real b, Statistics s, bool full) {
    return array_result(matsubara_grid(n,b,s,full));
  },"count"_a,"beta"_a,"statistics"_a=Statistics::fermion,"full"_a=false,
        "Return i omega_n for count positive frequencies plus zero for bosons. Full grids prepend "
        "negative frequencies in increasing order.");
  nb::enum_<MatsubaraLayout>(m,"MatsubaraLayout",
    "Full ordered mesh or nonnegative frequencies with explicit scalar conjugation.")
    .value("full",MatsubaraLayout::full).value("positive_conjugate",MatsubaraLayout::positive_conjugate);
  m.def("matsubara_values",[](const Grid &w, const Data &g, Real beta, Statistics s, MatsubaraLayout l, Real tol) {
    return array_result(matsubara_values(w,g,beta,s,l,tol));
  },"omega"_a,"values"_a,"beta"_a,"statistics"_a=Statistics::fermion,"layout"_a=MatsubaraLayout::full,"rtol"_a=1e-10,
        "Validate real omega_n and paired samples against beta and statistics. Return the full mesh "
        "values; positive_conjugate requires scalar reflection symmetry and a real Bose zero mode.");
  m.def("semicircle",real_args(&semicircle),"z"_a,"D"_a=1.,
        "Evaluate the normalized semicircular resolvent of half-bandwidth D, retarded for real z.");
  m.def("chain",real_args(&chain),"z"_a,"D"_a=1.,
        "Evaluate the normalized 1D nearest-neighbor resolvent with band edges at +/-D. Exact edges are"
        " singular.");
  nb::class_<PowerBand>(m,"PowerBand",
    "Integrable power-law density from edge to end, normalized to the specified integrated weight. "
    "Exponent must exceed -1.")
    .def(nb::init<Real,Real,Real,Complex>(),"edge"_a,"end"_a,"exponent"_a,"weight"_a=1.)
    .def("__call__",real_args(&PowerBand::operator()),"z"_a,"atol"_a=1e-11,
         "Integrate the power-law band at one complex frequency to absolute tolerance atol, using the "
         "retarded boundary on the real axis.")
    .def("as_band",&PowerBand::as_band,"Return this normalized power law as an independent continuum component.")
    .def("continuum",real_args(&PowerBand::continuum),"energy"_a,
         "Evaluate the power-law density at the specified energy.")
    .def("moment",&PowerBand::moment,"n"_a,
         "Return the nth moment of the power-law band. The zeroth moment is its integrated weight.")
    .def("occupation",real_args(&PowerBand::occupation),"temperature"_a,"atol"_a=1e-11,
         "Integrate the Fermi factor against the full measure at nonnegative temperature. For a "
         "canonical diagonal element this is occupation per spin.")
    .def("imaginary_time",real_args(&PowerBand::imaginary_time),"tau"_a,"beta"_a,"atol"_a=1e-11,
         "Evaluate the fermionic Green's function for 0 <= tau <= beta at inverse temperature beta. "
         "Endpoint values are one-sided; atol is the absolute integration tolerance.");
  m.def("hilbert",[](const Grid &x, const Data &y, Complex z, Interpolation method, unsigned order) {
    return hilbert(x,y,z,method,order);
  },"energy"_a,"density"_a,"z"_a,"interpolation"_a=Interpolation::linear,"order"_a=0,
        "Integrate E**order times the interpolated density divided by z-E. Real z selects the upper "
        "boundary, not just its principal value.");
  nb::enum_<KKEndpoint>(m,"KKEndpoint",
    "Physical boundary value or endpoint-only subtraction of the full endpoint ordinate.")
    .value("physical",KKEndpoint::physical).value("subtracted",KKEndpoint::subtracted);
  m.def("kramers_kronig",[](const Grid &x, const Grid &y, const Grid &w, Real c, Interpolation method, KKEndpoint edge) {
    return array_result(kramers_kronig(x,y,w,c,method,edge));
  },"energy"_a,"imaginary"_a,"omega"_a,"constant"_a=0.,"interpolation"_a=Interpolation::linear,
    "endpoint"_a=KKEndpoint::physical,nb::call_guard<nb::gil_scoped_release>(),
        "Reconstruct Re F from the signed imaginary part on an increasing mesh and the real constant "
        "at infinity. A nonzero imaginary part at a sharp cutoff gives a logarithmic divergence there.");
  nb::class_<Pole>(m,"Pole",
    "Discrete transition at a real energy. Its residue is the integrated spectral weight, which may be complex.")
    .def(nb::init<Real,Complex>(),"energy"_a,"weight"_a)
    .def_ro("energy",&Pole::energy).def_ro("weight",&Pole::weight);
  m.def("bin_poles",[](const std::vector<Pole> &p, const Grid &grid) {
    return bin_poles(p,grid);
  },"poles"_a,"grid"_a,
        "Distribute each pole between adjacent mesh points while preserving its weight and first moment. "
        "The result is a discrete spectrum.");
  nb::class_<TailEstimate>(m,"TailEstimate",
    "Moment expansion value and absolute truncation bound, excluding roundoff and data errors.")
    .def_ro("value",&TailEstimate::value).def_ro("truncation_bound",&TailEstimate::truncation_bound);
  band_type<Band>(m,"Band")
    .def(nb::init<Grid,Data,Real,Real,Interpolation,Window,int,int>(),"energy"_a,"density"_a,
         "left_power"_a=0.,"right_power"_a=0.,"interpolation"_a=Interpolation::linear,"window"_a=nb::none(),
         "left_log"_a=0,"right_log"_a=0);
  spectrum_type<Spectrum>(m,"Spectrum",
    "Spectral representation of a scalar Green's function. The constructor from_bands admits "
    "independent meshes, algebraic thresholds and logarithmic singularities. Discrete poles enter "
    "the spectral integral with their residues, without broadening. A real argument selects the "
    "retarded boundary value.")
    .def(nb::init<Grid,Data,std::vector<Pole>,Interpolation>(),"energy"_a=Grid{},"density"_a=Data{},
         "poles"_a=std::vector<Pole>{},"interpolation"_a=Interpolation::linear)
    .def_static("from_bands",&Spectrum::from_bands,"bands"_a,"poles"_a=std::vector<Pole>{},
         "Combine independent continuum bands and discrete poles. Overlapping densities add.")
    .def_static("from_poles",&Spectrum::from_poles,"poles"_a,
         "Build a pure line spectrum from integrated weights without adding a numerical width.")
    .def_static("from_density",[](const Grid &x, const Data &y, Interpolation method) {
      return Spectrum::from_density(x,y,method);
    },"energy"_a,"density"_a,"interpolation"_a=Interpolation::linear,
         "Build a continuum from paired energies and real or complex density samples. No implicit "
         "normalization.")
    .def_static("from_imaginary_part",[](const Grid &x, const Grid &y, Interpolation method) {
      return Spectrum::from_imaginary_part(x,y,method);
    },"energy"_a,"imaginary"_a,"interpolation"_a=Interpolation::linear,
         "Convert real signed Im G^R to density -Im G^R/pi. Requires a scalar real spectral measure; "
         "excludes complex off-diagonal weights.")
    .def_prop_ro("grid",[](const Spectrum &s) { return array_result(s.grid()); },nb::rv_policy::move)
    .def_prop_ro("density",[](const Spectrum &s) { return array_result(s.density()); },nb::rv_policy::move)
    .def_prop_ro("poles",&Spectrum::poles)
    .def_prop_ro("interpolation",&Spectrum::interpolation)
    .def("__call__",[](const Spectrum &s, const Data &z) { return array_result(s(z)); },
         "z"_a,nb::call_guard<nb::gil_scoped_release>(),
         "Evaluate the spectral integral of dA(E)/(z-E) at one or more frequencies. Real arguments "
         "select the retarded limit. Evaluation at a pole or divergent threshold raises an exception.")
    .def("__call__",[](const Spectrum &s, Complex z) { return s(z); },"z"_a,
         "Evaluate the spectral integral of dA(E)/(z-E) at one or more frequencies. Real arguments "
         "select the retarded limit. Evaluation at a pole or divergent threshold raises an exception.")
    .def("continuum",real_args(&Spectrum::continuum),"energy"_a,
         "Evaluate the continuous part of the spectral density, including all threshold factors. "
         "Evaluation at a divergent edge raises an exception.")
    .def("weighted",&Spectrum::weighted,"z"_a,"order"_a,
         "Integrate E**order dA(E)/(z-E), including explicit pole contributions.")
    .def("weighted_about",real_args(&Spectrum::weighted_about),"z"_a,"order"_a,"origin"_a,
         "Integrate (E-origin)**order dA(E)/(z-E) without subtracting large raw moments.")
    .def("tail",&Spectrum::tail,"z"_a,"terms"_a,
         "Evaluate the compact-support moment expansion outside the support radius with an absolute "
         "omitted-tail bound.")
    .def("moment",&Spectrum::moment,"n"_a,
         "Integrate E**n over the continuum and discrete poles. The zeroth moment is the total spectral weight.")
    .def("moment_about",real_args(&Spectrum::moment_about),"n"_a,"origin"_a,
          "Integrate (E-origin)**n directly against the continuum and discrete lines.")
    .def("integrate",[](const Spectrum &s, nb::callable f, const Grid &cuts, Real tol) {
      return s.integrate([&](double e) { return nb::cast<Complex>(f(e)); },cuts,tol);
    },"kernel"_a,"cuts"_a=Grid{},"atol"_a=1e-11,
         "Integrate a finite complex scalar function of energy against poles and bands. Supply extra "
         "breakpoints for discontinuities and narrow features. The kernel is evaluated at every nonzero pole.")
    .def("reweight",[](const Spectrum &s, nb::callable f, const Grid &cuts, Real atol, Real rtol, size_t limit) {
      return s.reweight([&](double e) { return nb::cast<Complex>(f(e)); },cuts,atol,rtol,limit);
    },"kernel"_a,"cuts"_a=Grid{},"atol"_a=1e-8,"rtol"_a=1e-5,"max_points"_a=100000,
         "Multiply the measure by a continuous energy-dependent factor. Poles are exact. Adapt the "
         "linear prefactor per band, retaining the original edge factors. Supply cuts to resolve narrow features.")
    .def("thermal_split",real_args(&Spectrum::thermal_split),"temperature"_a,"atol"_a=1e-8,
         "rtol"_a=1e-5,"max_points"_a=100000,nb::call_guard<nb::gil_scoped_release>(),
         "Return occupied and empty measures, weighted by f(E) and f(-E). At zero temperature split "
         "each zero-energy line equally and restrict bands exactly.")
    .def("refine",real_args(&Spectrum::refine),"atol"_a=1e-8,"rtol"_a=1e-5,"max_points"_a=100000,
         "Linearize each smooth band prefactor adaptively, retaining its active knots and spectral thresholds.")
    .def("simplify",real_args(&Spectrum::simplify),"atol"_a=1e-8,"rtol"_a=1e-5,
         "Reduce the number of linear knots using absolute and relative prefactor errors, retaining gaps.")
    .def("regrid",[](const Spectrum &s, const Grid &x) { return s.regrid(x); },"grid"_a,
         "Resample prefactors on a covering mesh, adding window ends and original zero knots. Keep isolated lines.")
    .def("compress_poles",real_args(&Spectrum::compress_poles),"tolerance"_a,
         "Replace groups of positive lines within a specified energy span by their weighted centroids, "
         "conserving the zeroth and first moments up to roundoff.")
    .def("occupation",real_args(&Spectrum::occupation),"temperature"_a,"atol"_a=1e-11,
         "Integrate the Fermi factor against the full measure at nonnegative temperature. For a "
         "canonical diagonal element this is occupation per spin.")
    .def("imaginary_time",[](const Spectrum &s, const Grid &t, Real b, Real tol) {
      return array_result(s.imaginary_time(t,b,tol));
    },"tau"_a,"beta"_a,"atol"_a=1e-11,nb::call_guard<nb::gil_scoped_release>(),
         "Evaluate the fermionic Green's function for 0 <= tau <= beta at inverse temperature beta. "
         "Endpoint values are one-sided; atol is the absolute integration tolerance.")
    .def("imaginary_time",real_args(nb::overload_cast<double,double,double>(&Spectrum::imaginary_time,nb::const_)),
         "tau"_a,"beta"_a,"atol"_a=1e-11,
         "Evaluate the fermionic Green's function for 0 <= tau <= beta at inverse temperature beta. "
         "Endpoint values are one-sided; atol is the absolute integration tolerance.")
    .def("boson_time",[](const Spectrum &s, const Grid &t, Real b, Complex w, Real tol) {
      return array_result(s.boson_time(t,b,w,tol));
    },"tau"_a,"beta"_a,"static_weight"_a=0.,"atol"_a=1e-11,nb::call_guard<nb::gil_scoped_release>(),
         "Evaluate the bosonic Green's function from the commutator spectrum and subtract static_weight. "
         "A band crossing zero requires a knot of vanishing density there.")
    .def("boson_time",real_args(nb::overload_cast<double,double,Complex,double>(&Spectrum::boson_time,nb::const_)),
         "tau"_a,"beta"_a,"static_weight"_a=0.,"atol"_a=1e-11,
         "Evaluate the bosonic Green's function from the commutator spectrum and subtract static_weight. "
         "A band crossing zero requires a knot of vanishing density there.");
  bind_spectrum_io<Spectrum>(m,"_read_spectrum");
  m.def("bound_states",real_args(&bound_states),"level"_a,"hybridization"_a,"lower"_a,"upper"_a,
        "self_energy"_a=Spectrum(),nb::call_guard<nb::gil_scoped_release>(),
        "Find poles of the local Dyson propagator in an open continuum gap. Include static terms in level; "
        "hybridization and self_energy are nonnegative dynamic spectral measures.");
  m.def("completed_occupation",[](const Spectrum &s, Real t, const Data &c, Real tol) {
    return completed_occupation(s,t,c,tol);
  },"spectrum"_a,"temperature"_a,"coefficients"_a,"atol"_a=1e-11,
        "Include both exterior tails in the Fermi integral. The exterior density must have finite "
        "absolute mass.");
  m.def("completed_imaginary_time",[](const Spectrum &s, Real tau, Real beta, const Data &c, Real tol) {
    return completed_imaginary_time(s,tau,beta,c,tol);
  },"spectrum"_a,"tau"_a,"beta"_a,"coefficients"_a,"atol"_a=1e-11,
        "Return fermionic G(tau) including integrable inverse-power density tails on both sides of the "
        "measured band.");
  m.def("completed_boson_time",[](const Spectrum &s, Real tau, Real beta, const Data &c, Complex w, Real tol) {
    return completed_boson_time(s,tau,beta,c,w,tol);
  },"spectrum"_a,"tau"_a,"beta"_a,"coefficients"_a,"static_weight"_a=0.,"atol"_a=1e-11,
        "Return the Bose thermal integral including integrable exterior density tails and a separate "
        "static correlation.");
  using ComplexArray = nb::ndarray<nb::numpy,Complex,nb::ndim<1>,nb::c_contig,nb::device::cpu>;
  using ConstArray = nb::ndarray<nb::numpy,const Complex,nb::ndim<1>,nb::c_contig,nb::device::cpu>;
  nb::class_<TransformPlan>(m,"TransformPlan",
    "Cached Cauchy transform of a fixed Spectrum. Near panels are integrated directly; distant "
    "blocks use moments.")
    .def(nb::init<Spectrum>(),"spectrum"_a)
    .def("__call__",&TransformPlan::operator(),"z"_a,
         "Evaluate the cached spectral transform at one frequency, using the retarded limit on the real "
         "axis.")
    .def("evaluate",[](const TransformPlan &plan, const Data &z, size_t n) { return array_result(plan.evaluate(z,n)); },
         "z"_a,"workers"_a=1,nb::call_guard<nb::gil_scoped_release>(),
         "Evaluate the complex spectral transform in input order. Positive worker counts partition "
         "output frequencies, not the spectral sum.")
    .def("evaluate_into",[](const TransformPlan &plan, ConstArray z, ComplexArray out, size_t n) {
      plan.evaluate_into({z.data(),z.size()},{out.data(),out.size()},n);
    },"z"_a.noconvert(),"out"_a.noconvert(),"workers"_a=1,nb::call_guard<nb::gil_scoped_release>(),
         "Fill the supplied writable contiguous complex128 output vector, matching the size of the "
         "contiguous complex128 input.")
    .def("kk",[](const TransformPlan &plan, const Grid &w, Real c, size_t n, KKEndpoint edge) {
      if (PyErr_WarnEx(PyExc_FutureWarning,"TransformPlan.kk expects Im F, not A; use KramersKronigPlan instead",1))
        throw nb::python_error();
      nb::gil_scoped_release release;
      return plan.kk(w,c,n,edge);
    },"omega"_a,"constant"_a=0.,"workers"_a=1,"endpoint"_a=KKEndpoint::physical,
         "Deprecated: this plan must contain signed Im F, not a spectral density. Use KramersKronigPlan "
         "instead.");
  nb::class_<KramersKronigPlan>(m,"KramersKronigPlan",
    "Cached dispersion relation for signed Im F and optional masses equal to -pi times real pole "
    "residues.")
    .def(nb::init<Spectrum>(),"imaginary"_a)
    .def(nb::init<Grid,Grid,Interpolation,std::vector<Pole>>(),"energy"_a,"imaginary"_a,
         "interpolation"_a=Interpolation::linear,"signed_poles"_a=std::vector<Pole>{})
    .def("evaluate",[](const KramersKronigPlan &plan, const Grid &w, Real c, size_t n, KKEndpoint edge) {
      return array_result(plan.evaluate(w,c,n,edge));
    },"omega"_a,"constant"_a=0.,"workers"_a=1,"endpoint"_a=KKEndpoint::physical,nb::call_guard<nb::gil_scoped_release>(),
         "Recover the real part from signed imaginary samples with an additive static constant. The "
         "endpoint convention matches kramers_kronig.");
  nb::class_<SpectralFit>(m,"SpectralFit",
    "Nonnegative component weights, iteration count, data chi-square and largest complex residual "
    "in error units. The gap bounds the excess half-objective including the ridge in exact arithmetic.")
    .def_ro("weights",&SpectralFit::weights).def_ro("iterations",&SpectralFit::iterations)
    .def_ro("chi_square",&SpectralFit::chi_square).def_ro("max_pull",&SpectralFit::max_pull)
    .def_ro("gap",&SpectralFit::gap);
  m.def("fit_spectral_weights",[](const std::vector<Data> &basis, const Data &values, Real mass,
                                  const Grid &errors, Real ridge, Real tol, size_t limit) {
    return fit_spectral_weights(basis,values,mass,errors,ridge,tol,limit);
  },"basis"_a,"values"_a,"mass"_a=1.,"errors"_a=Grid{},"ridge"_a=0.,"atol"_a=1e-10,"limit"_a=1000,
    nb::call_guard<nb::gil_scoped_release>(),
    "Fit complex observations with real nonnegative weights summing to mass. Each basis row gives "
    "all responses of one unit-mass component. Errors weight the complex residuals; ridge multiplies "
    "the weights before squaring. The directional stopping tolerance is in weighted residual units.");
  using Repair = Reconstruction<Spectrum>;
  nb::class_<Repair>(m,"Reconstruction",
    "Positive fitted spectrum, iteration count, weighted deviations and moment errors for fixed "
    "line positions.")
    .def_ro("spectrum",&Repair::spectrum).def_ro("iterations",&Repair::iterations)
    .def_ro("chi_square",&Repair::chi_square).def_ro("max_pull",&Repair::max_pull)
    .def_ro("moment_errors",&Repair::moment_errors);
  m.def("reconstruct_spectrum",[](const Spectrum &s, const Grid &mom, const Grid &errors, Real tol, size_t limit) {
    return reconstruct_spectrum(s,mom,errors,tol,limit);
  },"spectrum"_a,"moments"_a,"errors"_a=Grid{},"atol"_a=1e-11,"limit"_a=10000,nb::call_guard<nb::gil_scoped_release>(),
        "Fit nonnegative band prefactors and pole residues at fixed energies subject to moment constraints. "
        "Optional standard errors specify diagonal weights. Infeasibility or nonconvergence raises an exception.");
  nb::class_<CompletedTransform<Complex>>(m,"CompletedTransform",
    "Full complex transform and the contribution from outside the tabulated range. At a matching "
    "point where two singularities cancel, only the full transform is finite.")
    .def_ro("value",&CompletedTransform<Complex>::value).def_ro("exterior",&CompletedTransform<Complex>::exterior);
  m.def("completed_transform",[](const Spectrum &s, Complex z, const Data &c, Complex constant) {
    return completed_transform(s,z,c,constant);
  },"spectrum"_a,"z"_a,"coefficients"_a,"constant"_a=0.,
        "Add signed inverse-energy density tails and a static constant to the Cauchy transform. "
        "Coefficient index k multiplies E**(-k), starting at the constant density k=0.");
  m.def("broaden",[](const std::vector<Pole> &p, const Grid &w, Real width, Kernel k) {
    return array_result(broaden(p,w,width,k));
  },"poles"_a,"omega"_a,"width"_a,"kernel"_a=Kernel::gaussian,nb::call_guard<nb::gil_scoped_release>(),
        "Sum normalized line shapes at the specified frequencies. The Gaussian width is sqrt(2) times "
        "the standard deviation; the Lorentzian width is the half-width at half maximum. Logarithmic "
        "broadening has a dimensionless width and requires nonzero transition energies.");
  bind_nrg(m);
  bind_samples(m);
  m.def("fourier",[](const Grid &t, const Data &v, Real w, Real origin) { return fourier(t,v,w,origin); },
        "time"_a,"values"_a,"omega"_a,"origin"_a=0.,
        "Integrate the linear time interpolant against exp(i omega (time-origin)) over the supplied "
        "interval.");
  m.def("tau_to_iw",[](const Grid &t, const Data &v, const std::vector<int> &n, Statistics s) {
    return array_result(tau_to_iw(t,v,n,s));
  },"tau"_a,"values"_a,"n"_a,"statistics"_a=Statistics::fermion,nb::call_guard<nb::gil_scoped_release>(),
        "Integrate the linear time interpolant from zero to beta=tau[-1] at integer Matsubara indices. "
        "Supply both one-sided endpoints.");
  m.def("tau_to_iw",[](const Grid &t, const Data &v, int n, Statistics s) { return tau_to_iw(t,v,n,s); },
        "tau"_a,"values"_a,"n"_a,"statistics"_a=Statistics::fermion,
        "Integrate the linear time interpolant from zero to beta=tau[-1] at integer Matsubara indices. "
        "Supply both one-sided endpoints.");
  m.def("iw_to_tau",[](const Data &v, Real beta, const Grid &t, Complex m0, Complex m1, Statistics s) {
    return array_result(iw_to_tau(v,beta,t,m0,m1,s));
  },"values"_a,"beta"_a,"tau"_a,"m0"_a=0.,"m1"_a=0.,"statistics"_a=Statistics::fermion,
    nb::call_guard<nb::gil_scoped_release>(),
        "Invert a full ordered Matsubara series with analytic m0/z and m1/z**2 tails. Even fermion or "
        "odd boson length is required. Validate solver coordinates with matsubara_values first.");
  m.def("iw_to_tau",[](const Data &v, Real beta, Real t, Complex m0, Complex m1, Statistics s) {
    return iw_to_tau(v,beta,t,m0,m1,s);
  },"values"_a,"beta"_a,"tau"_a,"m0"_a=0.,"m1"_a=0.,"statistics"_a=Statistics::fermion,
        "Invert a full ordered Matsubara series with analytic m0/z and m1/z**2 tails. Even fermion or "
        "odd boson length is required. Validate solver coordinates with matsubara_values first.");
  m.def("iw_to_tau_moments",[](const Data &v, Real beta, const Grid &t, const Data &mom, Statistics s, Real tol) {
    return array_result(iw_to_tau_moments(v,beta,t,mom,s,tol));
  },"values"_a,"beta"_a,"tau"_a,"moments"_a,"statistics"_a=Statistics::fermion,"atol"_a=1e-12,
    nb::call_guard<nb::gil_scoped_release>(),
        "Invert the full ordered mesh at times in [0,beta], restoring higher inverse-frequency powers "
        "on omitted pairs to absolute tolerance atol.");
  m.def("iw_to_tau_moments",[](const Data &v, Real beta, Real t, const Data &mom, Statistics s, Real tol) {
    return iw_to_tau_moments(v,beta,t,mom,s,tol);
  },"values"_a,"beta"_a,"tau"_a,"moments"_a,"statistics"_a=Statistics::fermion,"atol"_a=1e-12,
        "Invert the full ordered mesh at times in [0,beta], restoring higher inverse-frequency powers "
        "on omitted pairs to absolute tolerance atol.");
  nb::class_<Transition>(m,"Transition",
    "Quench term with pole at energy and residue weight times exp(-i omega t2) at the earlier time "
    "t2.")
    .def(nb::init<Real,Real,Complex>(),"energy"_a,"omega"_a,"weight"_a)
    .def_ro("energy",&Transition::energy).def_ro("omega",&Transition::omega).def_ro("weight",&Transition::weight);
  nb::class_<Quench>(m,"Quench",
    "Discrete post-quench expansion using the earlier time and relative-time frequency.")
    .def(nb::init<std::vector<Transition>>(),"terms"_a)
    .def("at",real_args(&Quench::at),"t2"_a,
         "Return the complex pole spectrum at fixed nonnegative earlier time t2.").def("time_average",&Quench::time_average,
         "Retain only terms with exactly zero earlier-time oscillation frequency.")
    .def("retarded",real_args(&Quench::retarded),"t1"_a,"t2"_a,
         "Evaluate the post-quench retarded function at nonnegative times t1,t2 in that order.");
  nb::enum_<TimeWindow>(m,"TimeWindow",
    "Relative-time weighting before Fourier transformation.")
    .value("rectangular",TimeWindow::rectangular).value("hann",TimeWindow::hann);
  nb::class_<RelativeTime>(m,"RelativeTime",
    "Trace on increasing time lags. The finite extent limits frequency resolution.")
    .def(nb::init<Grid,Data>(),"lag"_a,"values"_a)
    .def_prop_ro("lag",[](const RelativeTime &r) { return array_result(r.lag()); },nb::rv_policy::move)
    .def_prop_ro("values",[](const RelativeTime &r) { return array_result(r.values()); },nb::rv_policy::move)
    .def_prop_ro("max_lag",&RelativeTime::max_lag).def_prop_ro("box_spacing",&RelativeTime::box_spacing)
    .def("truncated",real_args(&RelativeTime::truncated),"cutoff"_a,
         "Return the relative-time trace restricted to the requested cutoff, interpolating the boundary.")
    .def("transform",real_args(&RelativeTime::transform),"omega"_a,"window"_a=TimeWindow::rectangular,
         "Fourier transform the finite lag trace at angular frequency omega with the selected time "
         "window.");
  nb::enum_<Component>(m,"Component",
    "Real-time component derived from the two independent lesser and greater tables.")
    .value("lesser",Component::lesser).value("greater",Component::greater)
    .value("keldysh",Component::keldysh).value("retarded",Component::retarded).value("advanced",Component::advanced);
  nb::class_<Keldysh>(m,"Keldysh",
    "Scalar lesser and greater correlations on a common N by N real-time mesh in first-time, "
    "second-time order.")
    .def(nb::init<Grid,std::vector<Data>,std::vector<Data>,Statistics>(),
         "times"_a,"lesser"_a,"greater"_a,"statistics"_a=Statistics::fermion)
    .def_prop_ro("times",&Keldysh::times).def_prop_ro("statistics",&Keldysh::statistics)
    .def("__call__",&Keldysh::operator(),"component"_a,"i"_a,"j"_a,
         "Read a component at zero-based indices (i,j) on the real-time mesh.")
    .def("occupation",&Keldysh::occupation,"i"_a,
         "Extract the equal-time occupation from the lesser component at mesh index i using the stored "
         "statistics.")
    .def("wigner_trace",real_args(&Keldysh::wigner_trace),"component"_a,"center"_a,
         "Interpolate at fixed center time and return a relative-time trace over the available domain.");
  nb::class_<TwoTime>(m,"TwoTime",
    "Retarded triangle. Column j stores samples at (i,j) for i from j through N-1.")
    .def(nb::init<Grid,std::vector<Data>>(),"times"_a,"columns"_a)
    .def_prop_ro("times",&TwoTime::times)
    .def("__call__",&TwoTime::operator(),"i"_a,"j"_a,
         "Read the retarded value at zero-based time indices i,j, respecting causality.")
    .def("transform",real_args(&TwoTime::transform),"j"_a,"omega"_a,
         "Integrate the retarded column starting at index j over positive lags at angular frequency "
         "omega.")
    .def("wigner_trace",real_args(&TwoTime::wigner_trace),"center"_a,
         "Interpolate at fixed center time and return a relative-time trace over the available domain.");
  nb::class_<ImaginaryBranch>(m,"ImaginaryBranch",
    "Initial correlations on M imaginary times: right N by M, left M by N, vertical M by M in "
    "contour units i times Matsubara G, and M opposite diagonal limits.")
    .def(nb::init<Grid,TimeTable,TimeTable,TimeTable,Data>(),"tau"_a,"right"_a,"left"_a,"vertical"_a,"minus"_a)
    .def_ro("tau",&ImaginaryBranch::tau).def_ro("right",&ImaginaryBranch::right)
    .def_ro("left",&ImaginaryBranch::left).def_ro("vertical",&ImaginaryBranch::vertical)
    .def_ro("minus",&ImaginaryBranch::minus);
  nb::class_<Contour>(m,"Contour",
    "Scalar Keldysh data with an optional imaginary branch for correlated initial states.")
    .def(nb::init<Keldysh,std::optional<ImaginaryBranch>>(),"real"_a,"branch"_a=nb::none())
    .def_prop_ro("real",&Contour::real).def_prop_ro("branch",&Contour::branch);
  m.def("volterra",&volterra,"source"_a,"kernel"_a,nb::call_guard<nb::gil_scoped_release>(),
        "Solve X = source + kernel convolved with X by causal forward substitution on matching time "
        "triangles.");
  m.def("langreth",&langreth,"a"_a,"b"_a,nb::call_guard<nb::gil_scoped_release>(),
        "Convolve scalar contour kernels on identical meshes and branches, including the imaginary "
        "integration measure -i d tau.");
  m.def("contour_dyson",&contour_dyson,"bare"_a,"sigma"_a,nb::call_guard<nb::gil_scoped_release>(),
        "Solve G = bare + bare * sigma * G for regular scalar contour kernels. Branch layouts and "
        "statistics must match.");
  m.def("truncate_memory",real_args(&truncate_memory),"sigma"_a,"cutoff"_a,
        "Zero the real-time self-energy beyond a nonnegative lag cutoff, retaining initial "
        "correlations.");
  m.def("diagnose_memory",real_args(&diagnose_memory),"reference"_a,"shorter"_a,"atol"_a,
        "Compare a shorter-memory solution with the reference at absolute tolerance atol on the common "
        "mesh.");
  nb::class_<DysonResult>(m,"DysonResult",
    "Complex solution and dimensionless cancellation factor. A large factor indicates sensitivity "
    "to input errors.")
    .def_ro("value",&DysonResult::value).def_ro("cancellation",&DysonResult::cancellation);
  nb::class_<DysonSeries>(m,"DysonSeries",
    "Aligned one-dimensional arrays of complex solutions and cancellation factors on the input "
    "mesh.")
    .def_prop_ro("value",[](const DysonSeries &r) { return array_result(r.value); },nb::rv_policy::move)
    .def_prop_ro("cancellation",[](const DysonSeries &r) { return array_result(r.cancellation); },nb::rv_policy::move);
  m.def("dyson",[](const Data &a, const Data &b) { return dyson(a,b); },
        "g0"_a,"sigma"_a,nb::call_guard<nb::gil_scoped_release>(),
        "Compute G = 1/(1/g0 - sigma) and cancellation factors pointwise. Supply two scalars or "
        "matching nonempty vectors. A singular inversion raises an exception.");
  m.def("dyson",nb::overload_cast<Complex,Complex>(&dyson),"g0"_a,"sigma"_a,
        "Compute G = 1/(1/g0 - sigma) and cancellation factors pointwise. Supply two scalars or "
        "matching nonempty vectors. A singular inversion raises an exception.");
  m.def("self_energy",[](const Data &a, const Data &b) { return self_energy(a,b); },
        "g0"_a,"g"_a,nb::call_guard<nb::gil_scoped_release>(),
        "Compute Sigma = 1/g0 - 1/g and cancellation factors pointwise. Subtract nearby inputs before "
        "inversion; zero propagators are singular.");
  m.def("self_energy",nb::overload_cast<Complex,Complex>(&self_energy),"g0"_a,"g"_a,
        "Compute Sigma = 1/g0 - 1/g and cancellation factors pointwise. Subtract nearby inputs before "
        "inversion; zero propagators are singular.");
  m.def("improved_self_energy",&improved_self_energy,"hartree"_a,"g"_a,"left"_a,"right"_a,"composite"_a,
        "Return hartree + composite - left*right/g. Supply the full composite correlator before "
        "subtraction and a nonzero g.");
  m.def("improved_self_energy",&improved_self_energy,"hartree"_a,"g"_a,"left"_a,"right"_a,nb::kw_only(),"irreducible"_a,
        "Return hartree + composite - left*right/g. Supply the full composite correlator before "
        "subtraction and a nonzero g.");
  nb::class_<SelfEnergyScan>(m,"SelfEnergyScan",
    "Raw and damping-corrected samples, violation and clipping counts, minimum original damping and"
    " its frequency.")
    .def_prop_ro("raw",[](const SelfEnergyScan &r) { return array_result(r.raw); },nb::rv_policy::move)
    .def_prop_ro("corrected",[](const SelfEnergyScan &r) { return array_result(r.corrected); },nb::rv_policy::move)
    .def_ro("violations",&SelfEnergyScan::violations).def_ro("clipped",&SelfEnergyScan::clipped)
    .def_ro("minimum_damping",&SelfEnergyScan::minimum_damping).def_ro("frequency",&SelfEnergyScan::frequency);
  nb::class_<EstimatorComparison>(m,"EstimatorComparison",
    "Ratio and symmetric scans with the largest raw disagreement and its frequency.")
    .def_ro("ratio",&EstimatorComparison::ratio).def_ro("symmetric",&EstimatorComparison::symmetric)
    .def_ro("max_difference",&EstimatorComparison::max_difference).def_ro("frequency",&EstimatorComparison::frequency);
  m.def("scan_self_energy",[](const Grid &w, const Data &s, Real floor) {
    return scan_self_energy(w,s,floor);
  },"omega"_a,"sigma"_a,"floor"_a=0.,
        "Report negative retarded damping and its minimum on omega. Apply the nonnegative damping floor"
        " only to a separate copy.");
  m.def("compare_self_energy",[](const Grid &w, Real h, const Data &g, const Data &l, const Data &r,
                                  const Data &c, Real floor) {
    return compare_self_energy(w,h,g,l,r,c,floor);
  },"omega"_a,"hartree"_a,"g"_a,"left"_a,"right"_a,"composite"_a,"floor"_a=0.,
        "Compare ratio and symmetric estimators from aligned propagator and composite samples. Report "
        "the largest disagreement before damping correction.");
  m.def("spectral_self_energy",[](const Grid &w, Real h, const Data &g, const Data &f, const Data &c,
                                   std::pair<Real,Real> crossover, Real floor,
                                   Interpolation method, KKEndpoint edge) {
    return spectral_self_energy(w,h,g,f,c,{crossover.first,crossover.second},floor,method,edge);
  },"omega"_a,"hartree"_a,"g"_a,"f"_a,"composite"_a,"crossover"_a,"floor"_a=0.,
    "interpolation"_a=Interpolation::linear,"endpoint"_a=KKEndpoint::physical,nb::call_guard<nb::gil_scoped_release>(),
        "Reconstruct a scalar retarded self-energy from reciprocal correlators. Below crossover=(lo, hi) "
        "use the spectral Schur complement, above it the symmetric complex estimator, and reconstruct "
        "the real part by dispersion. For exact correlators the Schur complement is "
        "-1/(1/|Im Sigma| + 1/Gamma) with Gamma = Im(1/G) - |Im Sigma|, so lo must lie where "
        "|Im Sigma| << Gamma. The bounds must satisfy 0 < lo < hi.");
  m.def("hybridization",&hybridization,"zeta"_a,"g"_a,
        "Compute Delta = zeta - 1/g with its cancellation factor. Near cancellation form the compensated "
        "residual zeta g - 1 before dividing by g. Include the local self-energy subtraction in zeta.");
  m.def("lattice_hybridization",real_args(&lattice_hybridization),"dos"_a,"z"_a,"normalization_tolerance"_a=1e-10,
        "Extract the centered lattice bath from a real DOS at shifted frequency z. Reject mass outside "
        "normalization_tolerance; report cancellation.");
  m.def("bath_pole",real_args(&bath_pole),"spectrum"_a,"lower"_a,"upper"_a,"normalization_tolerance"_a=1e-10,
        nb::call_guard<nb::gil_scoped_release>(),
        "Find the inverse residue at a zero in a specified open spectral gap. Return None if absent; "
        "weight inside the gap is invalid.");
  m.def("bath_poles",real_args(&bath_poles),"spectrum"_a,"normalization_tolerance"_a=1e-10,
        nb::call_guard<nb::gil_scoped_release>(),
        "Locate inverse-propagator residues in the gaps of a normalized scalar spectral measure.");
  nb::enum_<PoleStatus>(m,"PoleStatus",
    "Classification of a candidate bath residue after removing local self-energy contributions.")
    .value("resolved",PoleStatus::resolved).value("cancelled",PoleStatus::cancelled)
    .value("unresolved",PoleStatus::unresolved).value("inconsistent",PoleStatus::inconsistent);
  nb::class_<BathSeparation>(m,"BathSeparation",
    "Matched inverse and self-energy poles, signed residue difference, status and optional resolved"
    " bath pole.")
    .def_ro("inverse",&BathSeparation::inverse).def_ro("self_energy",&BathSeparation::self_energy)
    .def_ro("difference",&BathSeparation::difference).def_ro("status",&BathSeparation::status)
    .def_ro("bath",&BathSeparation::bath);
  m.def("separate_bath_poles",[](const std::vector<Pole> &inv, const std::vector<Pole> &s, Real tol, Real res) {
    return separate_bath_poles(inv,s,tol,res);
  },"inverse"_a,"self_energy"_a,"energy_tolerance"_a=0.,"resolution"_a=0.,
        "Match energies in the same physical frequency variable, subtract self-energy residues and "
        "classify differences using the absolute residue resolution.");
  nb::enum_<Status>(m,"Status",
    "Physical comparison outcome. Inconclusive denotes insufficient resolution or information.")
    .value("passed",Status::pass).value("failed",Status::fail)
    .value("inconclusive",Status::inconclusive).value("not_applicable",Status::not_applicable);
  nb::class_<Finding>(m,"Finding",
    "One physical test with status, observed and expected values, optional frequency and diagnostic"
    " note.")
    .def_ro("test",&Finding::test).def_ro("status",&Finding::status)
    .def_ro("value",&Finding::value).def_ro("expected",&Finding::expected)
    .def_ro("frequency",&Finding::frequency).def_ro("note",&Finding::note);
  m.def("diagnose_fermion",real_args(&diagnose_fermion),"spectrum"_a,"atol"_a=1e-8,"first_moment"_a=nb::none(),
        "temperature"_a=nb::none(),"measured_occupation"_a=nb::none(),
        "Test unit mass and nonnegative real weights of a canonical diagonal spectrum. Optional "
        "occupation comparison requires temperature.");
  m.def("diagnose_quench",real_args(&diagnose_quench),"quench"_a,"t2"_a,"atol"_a=1e-8,
        "Check the equal-time sum rule at earlier time t2. Equilibrium positivity does not apply to a "
        "transient spectrum.");
  m.def("diagnose_jump",real_args(&diagnose_jump),"zero_plus"_a,"beta_minus"_a,"expected"_a,
        "statistics"_a=Statistics::fermion,"atol"_a=1e-8,
        "Compare the one-sided endpoints with the supplied anticommutator or commutator using absolute "
        "tolerance atol.");
  m.def("diagnose_equal_time",real_args(&diagnose_equal_time),"data"_a,"i"_a,"atol"_a=1e-8,"measured_occupation"_a=nb::none(),
        "Test the canonical jump, occupation bounds and optional measured occupation at mesh index i.");
  m.def("diagnose_window",[](const RelativeTime &trace, const Grid &w, Real h, Real tol,
                             TimeWindow window, std::optional<Real> target) {
    return diagnose_window(trace,w,h,tol,window,target);
  },"trace"_a,"omega"_a,"shorter"_a,"atol"_a,"window"_a=TimeWindow::rectangular,"target_spacing"_a=nb::none(),
    nb::call_guard<nb::gil_scoped_release>(),
        "Compare Fourier results against a shorter available lag and optionally test the frequency "
        "spacing.");
  m.def("diagnose_fdt",[](const Grid &w, const Data &r, const Data &l, const Data &g, Real t, Statistics s, Real tol) {
    return diagnose_fdt(w,r,l,g,t,s,tol);
  },"omega"_a,"retarded"_a,"lesser"_a,"greater"_a,"temperature"_a,"statistics"_a=Statistics::fermion,"atol"_a=1e-8,
        "Test equilibrium lesser and greater samples against retarded data at the same frequencies "
        "relative to mu and the stated temperature.");
  m.def("diagnose_thermal_mesh",[](const Grid &w, Real s, Real h, Real limit) {
    return diagnose_thermal_mesh(w,s,h,limit);
  },"omega"_a,"sigma"_a,"half_width"_a,"max_step_ratio"_a=1.,
        "Compare local frequency steps in the selected energy window with the thermal kernel scale "
        "sigma.");
  m.def("attainable_digits",real_args(&attainable_digits),"cancellation"_a,
        "relative_error"_a=std::numeric_limits<double>::epsilon(),
        "Estimate decimal digits retained after cancellation for a common relative input error, "
        "at least binary64 epsilon. Zero means no relative precision is predicted. This is a "
        "sensitivity estimate, not an error bound.");
  m.def("diagnose_cancellation",[](const Grid &w, const DysonSeries &r, Real limit) {
    return diagnose_cancellation(w,r,limit);
  },"omega"_a,"results"_a,"max_cancellation"_a,
        "Locate the largest cancellation factor and estimate decimal digits for binary64 inputs. "
        "A zero result or a factor above the dimensionless limit is inconclusive.");
  m.def("diagnose_cancellation",[](const Grid &w, const std::vector<DysonResult> &r, Real limit) {
    return diagnose_cancellation(w,r,limit);
  },"omega"_a,"results"_a,"max_cancellation"_a,
        "Locate the largest cancellation factor and estimate decimal digits for binary64 inputs. "
        "A zero result or a factor above the dimensionless limit is inconclusive.");
  nb::enum_<SlopeFit>(m,"SlopeFit",
    "Polynomial model of Re Sigma; the damping fit remains linear in frequency squared.")
    .value("linear",SlopeFit::linear).value("cubic",SlopeFit::cubic);
  nb::class_<LowEnergy>(m,"LowEnergy",
    "Window half-width, point count, residue Z, zero-frequency damping and RMS fit residual in "
    "energy units.")
    .def_ro("half_width",&LowEnergy::half_width).def_ro("points",&LowEnergy::points)
    .def_ro("z",&LowEnergy::z).def_ro("damping",&LowEnergy::damping)
    .def_ro("rms_residual",&LowEnergy::rms_residual);
  nb::class_<LowEnergySecant>(m,"LowEnergySecant",
    "Bracketing frequencies, secant residue and measured or interpolated damping at zero.")
    .def_ro("lower",&LowEnergySecant::lower).def_ro("upper",&LowEnergySecant::upper)
    .def_ro("z",&LowEnergySecant::z).def_ro("damping",&LowEnergySecant::damping);
  nb::class_<LowEnergyScan>(m,"LowEnergyScan",
    "Fits for every width and the widest end of a stable three-window sequence, or None.")
    .def_ro("fits",&LowEnergyScan::fits).def_ro("selected",&LowEnergyScan::selected);
  m.def("low_energy",[](const Grid &w, const Data &s, Real h, SlopeFit fit) { return low_energy(w,s,h,fit); },
        "omega"_a,"sigma"_a,"half_width"_a,"fit"_a=SlopeFit::linear,
        "Fit Re Sigma and -Im Sigma against frequency and frequency squared inside the half-width. "
        "Points must straddle zero. Return residue, damping and residual.");
  m.def("low_energy_secant",[](const Grid &w, const Data &s) { return low_energy_secant(w,s); },
        "omega"_a,"sigma"_a,
        "Use the nearest samples on both sides of zero to estimate Z and the damping at zero without a "
        "polynomial fit.");
  m.def("scan_low_energy",[](const Grid &w, const Data &s, const Grid &widths, Real tol, SlopeFit fit) {
    return scan_low_energy(w,s,widths,tol,fit);
  },"omega"_a,"sigma"_a,"half_widths"_a,"z_tolerance"_a,"fit"_a=SlopeFit::linear,
        "Fit successively wider frequency intervals with distinct sample sets. Select the widest "
        "interval for which the last three estimates of Z agree within z_tolerance.");
  m.def("diagnose_low_energy",[](const Grid &w, const Data &s, Real a, Real b, Real tol, Real res, SlopeFit fit) {
    return diagnose_low_energy(w,s,a,b,tol,res,fit);
  },"omega"_a,"sigma"_a,"inner"_a,"outer"_a,"z_tolerance"_a,"resolution"_a,"fit"_a=SlopeFit::linear,
        "Compare inner and outer residues and test zero-frequency damping against both window drift and"
        " the energy resolution.");
  m.def("spectral_distance",[](const Grid &x, const Grid &a, const Grid &b) { return spectral_distance(x,a,b); },
        "energy"_a,"a"_a,"b"_a,
        "Integrate the absolute difference of real linear interpolants on the same grid, splitting "
        "segments at sign changes.");
  m.def("negative_weight",[](const Grid &x, const Grid &a) { return negative_weight(x,a); },
        "energy"_a,"density"_a,
        "Integrate max(-A, 0) for the real piecewise linear density A on the supplied mesh. "
        "Split panels at zero crossings. The returned weight is nonnegative; no tails are added.");
  nb::class_<Suppression>(m,"Suppression",
    "Whether the central density is below threshold and optional crossing energies on either side.")
    .def_ro("suppressed",&Suppression::suppressed).def_ro("left",&Suppression::left)
    .def_ro("right",&Suppression::right);
  m.def("suppression",[](const Grid &x, const Grid &a, Real c) { return suppression(x,a,c); },
        "energy"_a,"density"_a,"cutoff"_a,
        "Find the connected interval around zero where a nonnegative real density is at or below "
        "cutoff. Missing crossings are None, not evidence for a gap.");
  nb::class_<PeakInterval>(m,"PeakInterval",
    "Density at zero and optional left and right crossing energies of its central peak.")
    .def_ro("height",&PeakInterval::height).def_ro("left",&PeakInterval::left)
    .def_ro("right",&PeakInterval::right);
  m.def("central_peak",[](const Grid &x, const Grid &a, Real f) { return central_peak(x,a,f); },
        "energy"_a,"density"_a,"fraction"_a=.5,
        "Find the connected interval about zero where the linear interpolant of a nonnegative "
        "density is at least fraction times its positive value at zero. Use 0 < fraction < 1. "
        "Unbracketed sides are None. The center need not be the global maximum.");
#ifdef ZELENO_WITH_EIGEN
  bind_matrix(m);
#endif
  bind_gf(m);
  bind_solvers(m);
  bind_spectral(m);
}
