// SPDX-License-Identifier: GPL-3.0-or-later
#include <nanobind/nanobind.h>
#include <nanobind/stl/complex.h>
#include <nanobind/stl/optional.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/vector.h>
#include <zeleno/zeleno.hpp>

namespace nb = nanobind;
using namespace nb::literals;
using namespace zeleno;
using Grid = std::vector<double>;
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
  m.def("semicircle",&semicircle,"z"_a,"D"_a=1.);
  m.def("chain",&chain,"z"_a,"D"_a=1.);
  m.def("hilbert",[](const Grid &x, const Data &y, Complex z, Interpolation method, unsigned order) {
    return hilbert(x,y,z,method,order);
  },"energy"_a,"density"_a,"z"_a,"interpolation"_a=Interpolation::linear,"order"_a=0);
  m.def("kramers_kronig",[](const Grid &x, const Grid &y, const Grid &w, double c, Interpolation method) {
    return kramers_kronig(x,y,w,c,method);
  },"energy"_a,"imaginary"_a,"omega"_a,"constant"_a=0.,"interpolation"_a=Interpolation::linear,
    nb::call_guard<nb::gil_scoped_release>());
  nb::class_<Pole>(m,"Pole")
    .def(nb::init<double,Complex>(),"energy"_a,"weight"_a)
    .def_ro("energy",&Pole::energy).def_ro("weight",&Pole::weight);
  nb::class_<TailEstimate>(m,"TailEstimate")
    .def_ro("value",&TailEstimate::value).def_ro("truncation_bound",&TailEstimate::truncation_bound);
  nb::class_<Spectrum>(m,"Spectrum")
    .def(nb::init<Grid,Data,std::vector<Pole>,Interpolation>(),"energy"_a=Grid{},"density"_a=Data{},
         "poles"_a=std::vector<Pole>{},"interpolation"_a=Interpolation::linear)
    .def_prop_ro("grid",&Spectrum::grid).def_prop_ro("density",&Spectrum::density)
    .def_prop_ro("poles",&Spectrum::poles)
    .def_prop_ro("interpolation",&Spectrum::interpolation)
    .def("__call__",&Spectrum::operator(),"z"_a)
    .def("continuum",&Spectrum::continuum,"energy"_a)
    .def("weighted",&Spectrum::weighted,"z"_a,"order"_a)
    .def("weighted_about",&Spectrum::weighted_about,"z"_a,"order"_a,"origin"_a)
    .def("tail",&Spectrum::tail,"z"_a,"terms"_a)
    .def("moment",&Spectrum::moment,"n"_a)
    .def("moment_about",&Spectrum::moment_about,"n"_a,"origin"_a)
    .def("occupation",&Spectrum::occupation,"temperature"_a,"atol"_a=1e-11)
    .def("imaginary_time",&Spectrum::imaginary_time,"tau"_a,"beta"_a,"atol"_a=1e-11);
  m.def("broaden",[](const std::vector<Pole> &p, const Grid &w, double width, Kernel k) {
    return broaden(p,w,width,k);
  },"poles"_a,"omega"_a,"width"_a,"kernel"_a=Kernel::gaussian,nb::call_guard<nb::gil_scoped_release>());
  bind_nrg(m);
  m.def("fourier",[](const Grid &t, const Data &v, double w, double origin) { return fourier(t,v,w,origin); },
        "time"_a,"values"_a,"omega"_a,"origin"_a=0.);
  m.def("tau_to_iw",[](const Grid &t, const Data &v, int n, Statistics s) { return tau_to_iw(t,v,n,s); },
        "tau"_a,"values"_a,"n"_a,"statistics"_a=Statistics::fermion);
  m.def("iw_to_tau",[](const Data &v, double beta, double t, Complex m0, Complex m1, Statistics s) {
    return iw_to_tau(v,beta,t,m0,m1,s);
  },"values"_a,"beta"_a,"tau"_a,"m0"_a=0.,"m1"_a=0.,"statistics"_a=Statistics::fermion);
  nb::class_<Transition>(m,"Transition")
    .def(nb::init<double,double,Complex>(),"energy"_a,"omega"_a,"weight"_a)
    .def_ro("energy",&Transition::energy).def_ro("omega",&Transition::omega).def_ro("weight",&Transition::weight);
  nb::class_<Quench>(m,"Quench")
    .def(nb::init<std::vector<Transition>>(),"terms"_a)
    .def("at",&Quench::at,"t2"_a).def("time_average",&Quench::time_average)
    .def("retarded",&Quench::retarded,"t1"_a,"t2"_a);
  nb::class_<TwoTime>(m,"TwoTime")
    .def(nb::init<Grid,std::vector<Data>>(),"times"_a,"columns"_a)
    .def("__call__",&TwoTime::operator(),"i"_a,"j"_a)
    .def("transform",&TwoTime::transform,"j"_a,"omega"_a);
  nb::class_<DysonResult>(m,"DysonResult")
    .def_ro("value",&DysonResult::value).def_ro("cancellation",&DysonResult::cancellation);
  m.def("dyson",&dyson,"g0"_a,"sigma"_a);
  m.def("self_energy",&self_energy,"g0"_a,"g"_a);
  m.def("improved_self_energy",&improved_self_energy,"hartree"_a,"g"_a,"left"_a,"right"_a,"irreducible"_a);
  m.def("hybridization",&hybridization,"zeta"_a,"g"_a);
  m.def("lattice_hybridization",&lattice_hybridization,"dos"_a,"z"_a,"normalization_tolerance"_a=1e-10);
  m.def("bath_pole",&bath_pole,"spectrum"_a,"lower"_a,"upper"_a,"normalization_tolerance"_a=1e-10,
        nb::call_guard<nb::gil_scoped_release>());
  m.def("bath_poles",&bath_poles,"spectrum"_a,"normalization_tolerance"_a=1e-10,
        nb::call_guard<nb::gil_scoped_release>());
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
  m.def("diagnose_cancellation",[](const Grid &w, const std::vector<DysonResult> &r, double limit) {
    return diagnose_cancellation(w,r,limit);
  },"omega"_a,"results"_a,"max_cancellation"_a);
  nb::class_<LowEnergy>(m,"LowEnergy")
    .def_ro("half_width",&LowEnergy::half_width).def_ro("points",&LowEnergy::points)
    .def_ro("z",&LowEnergy::z).def_ro("damping",&LowEnergy::damping)
    .def_ro("rms_residual",&LowEnergy::rms_residual);
  m.def("low_energy",[](const Grid &w, const Data &s, double h) { return low_energy(w,s,h); },
        "omega"_a,"sigma"_a,"half_width"_a);
  m.def("diagnose_low_energy",[](const Grid &w, const Data &s, double a, double b, double tol, double res) {
    return diagnose_low_energy(w,s,a,b,tol,res);
  },"omega"_a,"sigma"_a,"inner"_a,"outer"_a,"z_tolerance"_a,"resolution"_a);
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
