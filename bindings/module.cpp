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

namespace nb = nanobind;
using namespace nb::literals;
using namespace zeleno;
using Data = std::vector<Complex>;

void bind_nrg(nb::module_ &);
#ifdef ZELENO_WITH_EIGEN
void bind_matrix(nb::module_ &);
#endif

NB_MODULE(_core, m) {
  nb::enum_<Statistics>(m,"Statistics")
    .value("fermion",Statistics::fermion).value("boson",Statistics::boson);
  nb::enum_<Interpolation>(m,"Interpolation")
    .value("linear",Interpolation::linear).value("steffen",Interpolation::steffen);
  nb::enum_<Kernel>(m,"Kernel")
    .value("gaussian",Kernel::gaussian).value("log_gaussian",Kernel::log_gaussian)
    .value("lorentzian",Kernel::lorentzian);
  m.def("fermi",&fermi,"energy"_a,"temperature"_a);
  m.def("matsubara",&matsubara,"n"_a,"beta"_a,"statistics"_a=Statistics::fermion);
  m.def("matsubara_grid",[](int n, double b, Statistics s, bool full) {
    return array_result(matsubara_grid(n,b,s,full));
  },"count"_a,"beta"_a,"statistics"_a=Statistics::fermion,"full"_a=false);
  nb::enum_<MatsubaraLayout>(m,"MatsubaraLayout")
    .value("full",MatsubaraLayout::full).value("positive_conjugate",MatsubaraLayout::positive_conjugate);
  m.def("matsubara_values",[](const Grid &w, const Data &g, double beta, Statistics s, MatsubaraLayout l, double tol) {
    return array_result(matsubara_values(w,g,beta,s,l,tol));
  },"omega"_a,"values"_a,"beta"_a,"statistics"_a=Statistics::fermion,"layout"_a=MatsubaraLayout::full,"rtol"_a=1e-10);
  m.def("semicircle",&semicircle,"z"_a,"D"_a=1.);
  m.def("chain",&chain,"z"_a,"D"_a=1.);
  nb::class_<PowerBand>(m,"PowerBand")
    .def(nb::init<double,double,double,Complex>(),"edge"_a,"end"_a,"exponent"_a,"weight"_a=1.)
    .def("__call__",&PowerBand::operator(),"z"_a,"atol"_a=1e-11)
    .def("continuum",&PowerBand::continuum,"energy"_a)
    .def("moment",&PowerBand::moment,"n"_a)
    .def("occupation",&PowerBand::occupation,"temperature"_a,"atol"_a=1e-11)
    .def("imaginary_time",&PowerBand::imaginary_time,"tau"_a,"beta"_a,"atol"_a=1e-11);
  m.def("hilbert",[](const Grid &x, const Data &y, Complex z, Interpolation method, unsigned order) {
    return hilbert(x,y,z,method,order);
  },"energy"_a,"density"_a,"z"_a,"interpolation"_a=Interpolation::linear,"order"_a=0);
  nb::enum_<KKEndpoint>(m,"KKEndpoint")
    .value("physical",KKEndpoint::physical).value("subtracted",KKEndpoint::subtracted);
  m.def("kramers_kronig",[](const Grid &x, const Grid &y, const Grid &w, double c, Interpolation method, KKEndpoint edge) {
    return array_result(kramers_kronig(x,y,w,c,method,edge));
  },"energy"_a,"imaginary"_a,"omega"_a,"constant"_a=0.,"interpolation"_a=Interpolation::linear,
    "endpoint"_a=KKEndpoint::physical,nb::call_guard<nb::gil_scoped_release>());
  nb::class_<Pole>(m,"Pole")
    .def(nb::init<double,Complex>(),"energy"_a,"weight"_a)
    .def_ro("energy",&Pole::energy).def_ro("weight",&Pole::weight);
  m.def("bin_poles",[](const std::vector<Pole> &p, const Grid &grid) {
    return bin_poles(p,grid);
  },"poles"_a,"grid"_a);
  nb::class_<TailEstimate>(m,"TailEstimate")
    .def_ro("value",&TailEstimate::value).def_ro("truncation_bound",&TailEstimate::truncation_bound);
  nb::class_<Spectrum>(m,"Spectrum")
    .def(nb::init<Grid,Data,std::vector<Pole>,Interpolation>(),"energy"_a=Grid{},"density"_a=Data{},
         "poles"_a=std::vector<Pole>{},"interpolation"_a=Interpolation::linear)
    .def_static("from_poles",&Spectrum::from_poles,"poles"_a)
    .def_static("from_density",[](const Grid &x, const Data &y, Interpolation method) {
      return Spectrum::from_density(x,y,method);
    },"energy"_a,"density"_a,"interpolation"_a=Interpolation::linear)
    .def_static("from_imaginary_part",[](const Grid &x, const Grid &y, Interpolation method) {
      return Spectrum::from_imaginary_part(x,y,method);
    },"energy"_a,"imaginary"_a,"interpolation"_a=Interpolation::linear)
    .def_prop_ro("grid",&Spectrum::grid).def_prop_ro("density",&Spectrum::density)
    .def_prop_ro("poles",&Spectrum::poles)
    .def_prop_ro("interpolation",&Spectrum::interpolation)
    .def("__call__",[](const Spectrum &s, const Data &z) { return array_result(s(z)); },
         "z"_a,nb::call_guard<nb::gil_scoped_release>())
    .def("__call__",[](const Spectrum &s, Complex z) { return s(z); },"z"_a)
    .def("continuum",&Spectrum::continuum,"energy"_a)
    .def("weighted",&Spectrum::weighted,"z"_a,"order"_a)
    .def("weighted_about",&Spectrum::weighted_about,"z"_a,"order"_a,"origin"_a)
    .def("tail",&Spectrum::tail,"z"_a,"terms"_a)
    .def("moment",&Spectrum::moment,"n"_a)
    .def("moment_about",&Spectrum::moment_about,"n"_a,"origin"_a)
    .def("occupation",&Spectrum::occupation,"temperature"_a,"atol"_a=1e-11)
    .def("imaginary_time",[](const Spectrum &s, const Grid &t, double b, double tol) {
      return array_result(s.imaginary_time(t,b,tol));
    },"tau"_a,"beta"_a,"atol"_a=1e-11,nb::call_guard<nb::gil_scoped_release>())
    .def("imaginary_time",nb::overload_cast<double,double,double>(&Spectrum::imaginary_time,nb::const_),
         "tau"_a,"beta"_a,"atol"_a=1e-11)
    .def("boson_time",[](const Spectrum &s, const Grid &t, double b, Complex w, double tol) {
      return array_result(s.boson_time(t,b,w,tol));
    },"tau"_a,"beta"_a,"static_weight"_a=0.,"atol"_a=1e-11,nb::call_guard<nb::gil_scoped_release>())
    .def("boson_time",nb::overload_cast<double,double,Complex,double>(&Spectrum::boson_time,nb::const_),
         "tau"_a,"beta"_a,"static_weight"_a=0.,"atol"_a=1e-11);
  m.def("completed_occupation",[](const Spectrum &s, double t, const Data &c, double tol) {
    return completed_occupation(s,t,c,tol);
  },"spectrum"_a,"temperature"_a,"coefficients"_a,"atol"_a=1e-11);
  m.def("completed_imaginary_time",[](const Spectrum &s, double tau, double beta, const Data &c, double tol) {
    return completed_imaginary_time(s,tau,beta,c,tol);
  },"spectrum"_a,"tau"_a,"beta"_a,"coefficients"_a,"atol"_a=1e-11);
  m.def("completed_boson_time",[](const Spectrum &s, double tau, double beta, const Data &c, Complex w, double tol) {
    return completed_boson_time(s,tau,beta,c,w,tol);
  },"spectrum"_a,"tau"_a,"beta"_a,"coefficients"_a,"static_weight"_a=0.,"atol"_a=1e-11);
  using ComplexArray = nb::ndarray<nb::numpy,Complex,nb::ndim<1>,nb::c_contig,nb::device::cpu>;
  using ConstArray = nb::ndarray<nb::numpy,const Complex,nb::ndim<1>,nb::c_contig,nb::device::cpu>;
  nb::class_<TransformPlan>(m,"TransformPlan")
    .def(nb::init<Spectrum>(),"spectrum"_a)
    .def("__call__",&TransformPlan::operator(),"z"_a)
    .def("evaluate",[](const TransformPlan &plan, const Data &z, size_t n) { return array_result(plan.evaluate(z,n)); },
         "z"_a,"workers"_a=1,nb::call_guard<nb::gil_scoped_release>())
    .def("evaluate_into",[](const TransformPlan &plan, ConstArray z, ComplexArray out, size_t n) {
      plan.evaluate_into({z.data(),z.size()},{out.data(),out.size()},n);
    },"z"_a.noconvert(),"out"_a.noconvert(),"workers"_a=1,nb::call_guard<nb::gil_scoped_release>())
    .def("kk",[](const TransformPlan &plan, const Grid &w, double c, size_t n, KKEndpoint edge) {
      if (PyErr_WarnEx(PyExc_FutureWarning,"TransformPlan.kk expects Im F, not A; use KramersKronigPlan instead",1))
        throw nb::python_error();
      nb::gil_scoped_release release;
      return plan.kk(w,c,n,edge);
    },"omega"_a,"constant"_a=0.,"workers"_a=1,"endpoint"_a=KKEndpoint::physical);
  nb::class_<KramersKronigPlan>(m,"KramersKronigPlan")
    .def(nb::init<Grid,Grid,Interpolation,std::vector<Pole>>(),"energy"_a,"imaginary"_a,
         "interpolation"_a=Interpolation::linear,"signed_poles"_a=std::vector<Pole>{})
    .def("evaluate",[](const KramersKronigPlan &plan, const Grid &w, double c, size_t n, KKEndpoint edge) {
      return array_result(plan.evaluate(w,c,n,edge));
    },"omega"_a,"constant"_a=0.,"workers"_a=1,"endpoint"_a=KKEndpoint::physical,nb::call_guard<nb::gil_scoped_release>());
  using Repair = Reconstruction<Spectrum>;
  nb::class_<Repair>(m,"Reconstruction")
    .def_ro("spectrum",&Repair::spectrum).def_ro("iterations",&Repair::iterations)
    .def_ro("chi_square",&Repair::chi_square).def_ro("max_pull",&Repair::max_pull)
    .def_ro("moment_errors",&Repair::moment_errors);
  m.def("reconstruct_spectrum",[](const Spectrum &s, const Grid &mom, const Grid &errors, double tol, size_t limit) {
    return reconstruct_spectrum(s,mom,errors,tol,limit);
  },"spectrum"_a,"moments"_a,"errors"_a=Grid{},"atol"_a=1e-11,"limit"_a=10000,nb::call_guard<nb::gil_scoped_release>());
  nb::class_<CompletedTransform<Complex>>(m,"CompletedTransform")
    .def_ro("value",&CompletedTransform<Complex>::value).def_ro("exterior",&CompletedTransform<Complex>::exterior);
  m.def("completed_transform",[](const Spectrum &s, Complex z, const Data &c, Complex constant) {
    return completed_transform(s,z,c,constant);
  },"spectrum"_a,"z"_a,"coefficients"_a,"constant"_a=0.);
  m.def("broaden",[](const std::vector<Pole> &p, const Grid &w, double width, Kernel k) {
    return array_result(broaden(p,w,width,k));
  },"poles"_a,"omega"_a,"width"_a,"kernel"_a=Kernel::gaussian,nb::call_guard<nb::gil_scoped_release>());
  bind_nrg(m);
  m.def("fourier",[](const Grid &t, const Data &v, double w, double origin) { return fourier(t,v,w,origin); },
        "time"_a,"values"_a,"omega"_a,"origin"_a=0.);
  m.def("tau_to_iw",[](const Grid &t, const Data &v, const std::vector<int> &n, Statistics s) {
    return array_result(tau_to_iw(t,v,n,s));
  },"tau"_a,"values"_a,"n"_a,"statistics"_a=Statistics::fermion,nb::call_guard<nb::gil_scoped_release>());
  m.def("tau_to_iw",[](const Grid &t, const Data &v, int n, Statistics s) { return tau_to_iw(t,v,n,s); },
        "tau"_a,"values"_a,"n"_a,"statistics"_a=Statistics::fermion);
  m.def("iw_to_tau",[](const Data &v, double beta, const Grid &t, Complex m0, Complex m1, Statistics s) {
    return array_result(iw_to_tau(v,beta,t,m0,m1,s));
  },"values"_a,"beta"_a,"tau"_a,"m0"_a=0.,"m1"_a=0.,"statistics"_a=Statistics::fermion,
    nb::call_guard<nb::gil_scoped_release>());
  m.def("iw_to_tau",[](const Data &v, double beta, double t, Complex m0, Complex m1, Statistics s) {
    return iw_to_tau(v,beta,t,m0,m1,s);
  },"values"_a,"beta"_a,"tau"_a,"m0"_a=0.,"m1"_a=0.,"statistics"_a=Statistics::fermion);
  m.def("iw_to_tau_moments",[](const Data &v, double beta, const Grid &t, const Data &mom, Statistics s, double tol) {
    return array_result(iw_to_tau_moments(v,beta,t,mom,s,tol));
  },"values"_a,"beta"_a,"tau"_a,"moments"_a,"statistics"_a=Statistics::fermion,"atol"_a=1e-12,
    nb::call_guard<nb::gil_scoped_release>());
  m.def("iw_to_tau_moments",[](const Data &v, double beta, double t, const Data &mom, Statistics s, double tol) {
    return iw_to_tau_moments(v,beta,t,mom,s,tol);
  },"values"_a,"beta"_a,"tau"_a,"moments"_a,"statistics"_a=Statistics::fermion,"atol"_a=1e-12);
  nb::class_<Transition>(m,"Transition")
    .def(nb::init<double,double,Complex>(),"energy"_a,"omega"_a,"weight"_a)
    .def_ro("energy",&Transition::energy).def_ro("omega",&Transition::omega).def_ro("weight",&Transition::weight);
  nb::class_<Quench>(m,"Quench")
    .def(nb::init<std::vector<Transition>>(),"terms"_a)
    .def("at",&Quench::at,"t2"_a).def("time_average",&Quench::time_average)
    .def("retarded",&Quench::retarded,"t1"_a,"t2"_a);
  nb::enum_<TimeWindow>(m,"TimeWindow")
    .value("rectangular",TimeWindow::rectangular).value("hann",TimeWindow::hann);
  nb::class_<RelativeTime>(m,"RelativeTime")
    .def(nb::init<Grid,Data>(),"lag"_a,"values"_a)
    .def_prop_ro("lag",&RelativeTime::lag).def_prop_ro("values",&RelativeTime::values)
    .def_prop_ro("max_lag",&RelativeTime::max_lag).def_prop_ro("box_spacing",&RelativeTime::box_spacing)
    .def("truncated",&RelativeTime::truncated,"cutoff"_a)
    .def("transform",&RelativeTime::transform,"omega"_a,"window"_a=TimeWindow::rectangular);
  nb::enum_<Component>(m,"Component")
    .value("lesser",Component::lesser).value("greater",Component::greater)
    .value("keldysh",Component::keldysh).value("retarded",Component::retarded).value("advanced",Component::advanced);
  nb::class_<Keldysh>(m,"Keldysh")
    .def(nb::init<Grid,std::vector<Data>,std::vector<Data>,Statistics>(),
         "times"_a,"lesser"_a,"greater"_a,"statistics"_a=Statistics::fermion)
    .def_prop_ro("times",&Keldysh::times).def_prop_ro("statistics",&Keldysh::statistics)
    .def("__call__",&Keldysh::operator(),"component"_a,"i"_a,"j"_a)
    .def("occupation",&Keldysh::occupation,"i"_a)
    .def("wigner_trace",&Keldysh::wigner_trace,"component"_a,"center"_a);
  nb::class_<TwoTime>(m,"TwoTime")
    .def(nb::init<Grid,std::vector<Data>>(),"times"_a,"columns"_a)
    .def_prop_ro("times",&TwoTime::times)
    .def("__call__",&TwoTime::operator(),"i"_a,"j"_a)
    .def("transform",&TwoTime::transform,"j"_a,"omega"_a)
    .def("wigner_trace",&TwoTime::wigner_trace,"center"_a);
  nb::class_<ImaginaryBranch>(m,"ImaginaryBranch")
    .def(nb::init<Grid,TimeTable,TimeTable,TimeTable,Data>(),"tau"_a,"right"_a,"left"_a,"vertical"_a,"minus"_a)
    .def_ro("tau",&ImaginaryBranch::tau).def_ro("right",&ImaginaryBranch::right)
    .def_ro("left",&ImaginaryBranch::left).def_ro("vertical",&ImaginaryBranch::vertical)
    .def_ro("minus",&ImaginaryBranch::minus);
  nb::class_<Contour>(m,"Contour")
    .def(nb::init<Keldysh,std::optional<ImaginaryBranch>>(),"real"_a,"branch"_a=nb::none())
    .def_prop_ro("real",&Contour::real).def_prop_ro("branch",&Contour::branch);
  m.def("volterra",&volterra,"source"_a,"kernel"_a,nb::call_guard<nb::gil_scoped_release>());
  m.def("langreth",&langreth,"a"_a,"b"_a,nb::call_guard<nb::gil_scoped_release>());
  m.def("contour_dyson",&contour_dyson,"bare"_a,"sigma"_a,nb::call_guard<nb::gil_scoped_release>());
  m.def("truncate_memory",&truncate_memory,"sigma"_a,"cutoff"_a);
  m.def("diagnose_memory",&diagnose_memory,"reference"_a,"shorter"_a,"atol"_a);
  nb::class_<DysonResult>(m,"DysonResult")
    .def_ro("value",&DysonResult::value).def_ro("cancellation",&DysonResult::cancellation);
  nb::class_<DysonSeries>(m,"DysonSeries")
    .def_prop_ro("value",[](const DysonSeries &r) { return array_result(r.value); },nb::rv_policy::move)
    .def_prop_ro("cancellation",[](const DysonSeries &r) { return array_result(r.cancellation); },nb::rv_policy::move);
  m.def("dyson",[](const Data &a, const Data &b) { return dyson(a,b); },
        "g0"_a,"sigma"_a,nb::call_guard<nb::gil_scoped_release>());
  m.def("dyson",nb::overload_cast<Complex,Complex>(&dyson),"g0"_a,"sigma"_a);
  m.def("self_energy",[](const Data &a, const Data &b) { return self_energy(a,b); },
        "g0"_a,"g"_a,nb::call_guard<nb::gil_scoped_release>());
  m.def("self_energy",nb::overload_cast<Complex,Complex>(&self_energy),"g0"_a,"g"_a);
  m.def("improved_self_energy",&improved_self_energy,"hartree"_a,"g"_a,"left"_a,"right"_a,"composite"_a);
  m.def("improved_self_energy",&improved_self_energy,"hartree"_a,"g"_a,"left"_a,"right"_a,nb::kw_only(),"irreducible"_a);
  nb::class_<SelfEnergyScan>(m,"SelfEnergyScan")
    .def_ro("raw",&SelfEnergyScan::raw).def_ro("corrected",&SelfEnergyScan::corrected)
    .def_ro("violations",&SelfEnergyScan::violations).def_ro("clipped",&SelfEnergyScan::clipped)
    .def_ro("minimum_damping",&SelfEnergyScan::minimum_damping).def_ro("frequency",&SelfEnergyScan::frequency);
  nb::class_<EstimatorComparison>(m,"EstimatorComparison")
    .def_ro("ratio",&EstimatorComparison::ratio).def_ro("symmetric",&EstimatorComparison::symmetric)
    .def_ro("max_difference",&EstimatorComparison::max_difference).def_ro("frequency",&EstimatorComparison::frequency);
  m.def("scan_self_energy",[](const Grid &w, const Data &s, double floor) {
    return scan_self_energy(w,s,floor);
  },"omega"_a,"sigma"_a,"floor"_a=0.);
  m.def("compare_self_energy",[](const Grid &w, double h, const Data &g, const Data &l, const Data &r,
                                  const Data &c, double floor) {
    return compare_self_energy(w,h,g,l,r,c,floor);
  },"omega"_a,"hartree"_a,"g"_a,"left"_a,"right"_a,"composite"_a,"floor"_a=0.);
  m.def("spectral_self_energy",[](const Grid &w, double h, const Data &g, const Data &f, const Data &c,
                                   std::optional<std::pair<double,double>> crossover, double floor,
                                   Interpolation method, KKEndpoint edge) {
    return spectral_self_energy(w,h,g,f,c,crossover,floor,method,edge);
  },"omega"_a,"hartree"_a,"g"_a,"f"_a,"composite"_a,"crossover"_a=nb::none(),"floor"_a=0.,
    "interpolation"_a=Interpolation::linear,"endpoint"_a=KKEndpoint::physical,nb::call_guard<nb::gil_scoped_release>());
  m.def("hybridization",&hybridization,"zeta"_a,"g"_a);
  m.def("lattice_hybridization",&lattice_hybridization,"dos"_a,"z"_a,"normalization_tolerance"_a=1e-10);
  m.def("bath_pole",&bath_pole,"spectrum"_a,"lower"_a,"upper"_a,"normalization_tolerance"_a=1e-10,
        nb::call_guard<nb::gil_scoped_release>());
  m.def("bath_poles",&bath_poles,"spectrum"_a,"normalization_tolerance"_a=1e-10,
        nb::call_guard<nb::gil_scoped_release>());
  nb::enum_<PoleStatus>(m,"PoleStatus")
    .value("resolved",PoleStatus::resolved).value("cancelled",PoleStatus::cancelled)
    .value("unresolved",PoleStatus::unresolved).value("inconsistent",PoleStatus::inconsistent);
  nb::class_<BathSeparation>(m,"BathSeparation")
    .def_ro("inverse",&BathSeparation::inverse).def_ro("self_energy",&BathSeparation::self_energy)
    .def_ro("difference",&BathSeparation::difference).def_ro("status",&BathSeparation::status)
    .def_ro("bath",&BathSeparation::bath);
  m.def("separate_bath_poles",[](const std::vector<Pole> &inv, const std::vector<Pole> &s, double tol, double res) {
    return separate_bath_poles(inv,s,tol,res);
  },"inverse"_a,"self_energy"_a,"energy_tolerance"_a=0.,"resolution"_a=0.);
  nb::enum_<Status>(m,"Status")
    .value("passed",Status::pass).value("failed",Status::fail)
    .value("inconclusive",Status::inconclusive).value("not_applicable",Status::not_applicable);
  nb::class_<Finding>(m,"Finding")
    .def_ro("test",&Finding::test).def_ro("status",&Finding::status)
    .def_ro("value",&Finding::value).def_ro("expected",&Finding::expected)
    .def_ro("frequency",&Finding::frequency).def_ro("note",&Finding::note);
  m.def("diagnose_fermion",&diagnose_fermion,"spectrum"_a,"atol"_a=1e-8,"first_moment"_a=nb::none(),
        "temperature"_a=nb::none(),"measured_occupation"_a=nb::none());
  m.def("diagnose_quench",&diagnose_quench,"quench"_a,"t2"_a,"atol"_a=1e-8);
  m.def("diagnose_jump",&diagnose_jump,"zero_plus"_a,"beta_minus"_a,"expected"_a,
        "statistics"_a=Statistics::fermion,"atol"_a=1e-8);
  m.def("diagnose_equal_time",&diagnose_equal_time,"data"_a,"i"_a,"atol"_a=1e-8,"measured_occupation"_a=nb::none());
  m.def("diagnose_window",[](const RelativeTime &trace, const Grid &w, double h, double tol,
                             TimeWindow window, std::optional<double> target) {
    return diagnose_window(trace,w,h,tol,window,target);
  },"trace"_a,"omega"_a,"shorter"_a,"atol"_a,"window"_a=TimeWindow::rectangular,"target_spacing"_a=nb::none(),
    nb::call_guard<nb::gil_scoped_release>());
  m.def("diagnose_fdt",[](const Grid &w, const Data &r, const Data &l, const Data &g, double t, Statistics s, double tol) {
    return diagnose_fdt(w,r,l,g,t,s,tol);
  },"omega"_a,"retarded"_a,"lesser"_a,"greater"_a,"temperature"_a,"statistics"_a=Statistics::fermion,"atol"_a=1e-8);
  m.def("diagnose_thermal_mesh",[](const Grid &w, double s, double h, double limit) {
    return diagnose_thermal_mesh(w,s,h,limit);
  },"omega"_a,"sigma"_a,"half_width"_a,"max_step_ratio"_a=1.);
  m.def("diagnose_cancellation",[](const Grid &w, const DysonSeries &r, double limit) {
    return diagnose_cancellation(w,r,limit);
  },"omega"_a,"results"_a,"max_cancellation"_a);
  m.def("diagnose_cancellation",[](const Grid &w, const std::vector<DysonResult> &r, double limit) {
    return diagnose_cancellation(w,r,limit);
  },"omega"_a,"results"_a,"max_cancellation"_a);
  nb::enum_<SlopeFit>(m,"SlopeFit")
    .value("linear",SlopeFit::linear).value("cubic",SlopeFit::cubic);
  nb::class_<LowEnergy>(m,"LowEnergy")
    .def_ro("half_width",&LowEnergy::half_width).def_ro("points",&LowEnergy::points)
    .def_ro("z",&LowEnergy::z).def_ro("damping",&LowEnergy::damping)
    .def_ro("rms_residual",&LowEnergy::rms_residual);
  nb::class_<LowEnergySecant>(m,"LowEnergySecant")
    .def_ro("lower",&LowEnergySecant::lower).def_ro("upper",&LowEnergySecant::upper)
    .def_ro("z",&LowEnergySecant::z).def_ro("damping",&LowEnergySecant::damping);
  nb::class_<LowEnergyScan>(m,"LowEnergyScan")
    .def_ro("fits",&LowEnergyScan::fits).def_ro("selected",&LowEnergyScan::selected);
  m.def("low_energy",[](const Grid &w, const Data &s, double h, SlopeFit fit) { return low_energy(w,s,h,fit); },
        "omega"_a,"sigma"_a,"half_width"_a,"fit"_a=SlopeFit::linear);
  m.def("low_energy_secant",[](const Grid &w, const Data &s) { return low_energy_secant(w,s); },
        "omega"_a,"sigma"_a);
  m.def("scan_low_energy",[](const Grid &w, const Data &s, const Grid &widths, double tol, SlopeFit fit) {
    return scan_low_energy(w,s,widths,tol,fit);
  },"omega"_a,"sigma"_a,"half_widths"_a,"z_tolerance"_a,"fit"_a=SlopeFit::linear);
  m.def("diagnose_low_energy",[](const Grid &w, const Data &s, double a, double b, double tol, double res, SlopeFit fit) {
    return diagnose_low_energy(w,s,a,b,tol,res,fit);
  },"omega"_a,"sigma"_a,"inner"_a,"outer"_a,"z_tolerance"_a,"resolution"_a,"fit"_a=SlopeFit::linear);
  m.def("spectral_distance",[](const Grid &x, const Grid &a, const Grid &b) { return spectral_distance(x,a,b); },
        "energy"_a,"a"_a,"b"_a);
  nb::class_<Suppression>(m,"Suppression")
    .def_ro("suppressed",&Suppression::suppressed).def_ro("left",&Suppression::left)
    .def_ro("right",&Suppression::right);
  m.def("suppression",[](const Grid &x, const Grid &a, double c) { return suppression(x,a,c); },
        "energy"_a,"density"_a,"cutoff"_a);
#ifdef ZELENO_WITH_EIGEN
  bind_matrix(m);
#endif
}
