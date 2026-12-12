// SPDX-License-Identifier: GPL-3.0-or-later
#include <nanobind/nanobind.h>
#include <nanobind/stl/complex.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/vector.h>
#include <zeleno/nrg.hpp>
#include "arrays.hpp"

namespace nb = nanobind;
using namespace nb::literals;
using namespace zeleno;
using Data = std::vector<Complex>;
using Runs = std::vector<AdaptiveRun>;

void bind_nrg(nb::module_ &m) {
  nb::enum_<Crossover>(m,"Crossover",
    "Choose the peak energy or the output frequency for the NRG crossover scale.")
    .value("peak",Crossover::peak).value("output",Crossover::output);
  nb::enum_<Convolution>(m,"Convolution",
    "Gaussian of standard deviation sigma or minus the Fermi derivative at temperature sigma.")
    .value("gaussian",Convolution::gaussian).value("fermi_derivative",Convolution::fermi_derivative);
  m.def("z_average",[](const std::vector<std::vector<Pole>> &runs) { return z_average(runs); },
        "runs"_a,nb::call_guard<nb::gil_scoped_release>(),
        "Average integrated masses of equally weighted twist runs. Empty runs contribute zero and still"
        " count.");
  m.def("nrg_broaden",[](const std::vector<Pole> &p, const Grid &w, double alpha, double omega0,
                         Crossover crossover, double accumulation) {
    return array_result(nrg_broaden(p,w,alpha,omega0,crossover,accumulation));
  },"poles"_a,"omega"_a,"alpha"_a,"omega0"_a,"crossover"_a,"accumulation"_a=0.,nb::call_guard<nb::gil_scoped_release>(),
        "Return the NRG crossover density at omega using dimensionless alpha and a positive energy "
        "scale omega0. Choose peak or output crossover explicitly.");
  m.def("nrg_broaden_file",[](const std::string &path, const Grid &w, double alpha, double omega0,
          Crossover crossover, double accumulation, bool complex_weights, size_t chunk, size_t workers) {
    return array_result(nrg_broaden_file(path,w,alpha,omega0,crossover,accumulation,complex_weights,chunk,workers));
  },"path"_a,"omega"_a,"alpha"_a,"omega0"_a,"crossover"_a,"accumulation"_a=0.,"complex_weights"_a=false,
    "chunk_size"_a=16384,"workers"_a=1,nb::call_guard<nb::gil_scoped_release>(),
        "Stream native binary double pairs or complex-weight triples in bounded chunks and evaluate the"
        " NRG kernel at the requested frequencies.");
  m.def("nrg_convolve",[](const Grid &w, const Data &y, double sigma, Convolution kernel) {
    return array_result(nrg_convolve(w,y,sigma,kernel));
  },"omega"_a,"density"_a,"sigma"_a,"kernel"_a,nb::call_guard<nb::gil_scoped_release>(),
        "Smooth data on its original energy grid using NRG cell quadrature with kernel energy scale "
        "sigma.");
  m.def("thermal_convolve",[](const Grid &w, const Data &y, double sigma) {
    return array_result(thermal_convolve(w,y,sigma));
  },"omega"_a,"density"_a,"sigma"_a,nb::call_guard<nb::gil_scoped_release>(),
        "Convolve a linear density with the negative Fermi derivative at temperature sigma on the "
        "original mesh.");
  nb::class_<AdaptivePole>(m,"AdaptivePole",
    "NRG line with energy, logarithmic twist sensitivity and integrated spectral mass.")
    .def(nb::init<double,double,Complex>(),"energy"_a,"sensitivity"_a,"weight"_a)
    .def_ro("energy",&AdaptivePole::energy).def_ro("sensitivity",&AdaptivePole::sensitivity)
    .def_ro("weight",&AdaptivePole::weight);
  nb::class_<AdaptiveRun>(m,"AdaptiveRun",
    "One twist with discretization and temperature metadata, sensitivity bins and a separate "
    "elastic mass.")
    .def(nb::init<double,double,double,double,std::string,bool,std::vector<AdaptivePole>,Complex>(),
         "z"_a,"Lambda"_a,"temperature"_a,"bandrescale"_a,"name"_a,"imaginary"_a,"bins"_a,"elastic"_a=0.)
    .def_ro("z",&AdaptiveRun::z).def_ro("Lambda",&AdaptiveRun::lambda)
    .def_ro("temperature",&AdaptiveRun::temperature).def_ro("bandrescale",&AdaptiveRun::bandrescale)
    .def_ro("name",&AdaptiveRun::name).def_ro("imaginary",&AdaptiveRun::imaginary)
    .def_ro("bins",&AdaptiveRun::bins).def_ro("elastic",&AdaptiveRun::elastic)
    .def("validate",&AdaptiveRun::validate,
         "Check twist metadata, spectral bins and elastic mass before adaptive broadening.");
  nb::class_<AdaptiveResult>(m,"AdaptiveResult",
    "Continuous broadened density on the requested mesh and unbroadened zero-energy mass.")
    .def_prop_ro("density",[](const AdaptiveResult &r) { return array_result(r.density); },nb::rv_policy::move)
    .def_ro("elastic",&AdaptiveResult::elastic);
  m.def("adaptive_broaden",[](const Runs &runs, const Grid &w, double alpha) {
    return adaptive_broaden(runs,w,alpha);
  },"runs"_a,"omega"_a,"alpha"_a,nb::call_guard<nb::gil_scoped_release>(),
        "Average compatible sensitivity-resolved runs. Return the continuous density and the elastic "
        "mass separately.");
  m.def("adaptive_convolve",[](const Runs &runs, const Grid &w, double alpha, double sigma,
                               Convolution kernel, unsigned refinement) {
    return array_result(adaptive_convolve(runs,w,alpha,sigma,kernel,refinement));
  },"runs"_a,"omega"_a,"alpha"_a,"sigma"_a,"kernel"_a,"refinement"_a=1,nb::call_guard<nb::gil_scoped_release>(),
        "Apply adaptive broadening followed by linear smoothing, including the elastic line. Positive "
        "refinement controls internal sampling.");
}
