// SPDX-License-Identifier: GPL-3.0-or-later
#include <nanobind/nanobind.h>
#include "arrays.hpp"
#include <nanobind/stl/filesystem.h>
#include <nanobind/stl/map.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/variant.h>
#include <zeleno/samples.hpp>

using namespace nb::literals;
using namespace zeleno;
using Data = std::vector<Complex>;

template<class G>
void bind_values(nb::class_<G> &cls) {
  cls.def_prop_ro("values",[](const G &g) { return array_result(g.values()); },nb::rv_policy::move)
     .def_prop_ro("conventions",&G::conventions)
     .def_prop_ro("statistics",&G::statistics);
}

template<class G>
void bind_frequency(nb::class_<G> &cls) {
  bind_values(cls);
  cls.def_prop_ro("omega",[](const G &g) { return array_result(g.omega()); },nb::rv_policy::move)
     .def_prop_ro("cancellation",[](const G &g) { return array_result(g.cancellation()); },nb::rv_policy::move)
     .def("inverse",&G::inverse,
          "Return pointwise reciprocals with the same mesh and physical metadata. A zero sample "
          "raises ValueError with its index. The reciprocal is taken in frequency space.")
     .def("__add__",[](const G &a, const G &b) { return a+b; },nb::is_operator())
     .def("__sub__",[](const G &a, const G &b) { return a-b; },nb::is_operator())
     .def("dyson",&G::dyson,"sigma"_a,
          "Return the dressed propagator on the same mesh with pointwise cancellation factors. "
          "Statistics, coordinates and offset or beta must match.")
     .def("self_energy",&G::self_energy,"g"_a,
          "Extract the self-energy and cancellation factors from the bare propagator and the "
          "interacting propagator g on the same frequency mesh.");
}

void bind_samples(nb::module_ &m) {
  using Labels = std::map<std::string,std::string>;
  nb::class_<Conventions>(m,"Conventions",
    "Optional physical conventions as string labels. Numeric labels use the energy unit of the data. "
    "Annotated samples require matching labels for arithmetic; no automatic conversions.")
    .def(nb::init<Labels>(),"labels"_a=Labels{})
    .def_prop_ro("labels",&Conventions::labels)
    .def("__repr__",[](const Conventions &c) {
      return "Conventions("+nb::cast<std::string>(nb::repr(nb::cast(c.labels())))+")";
    })
    .def("require_compatible",&Conventions::require_compatible,"other"_a,
         "Raise ValueError on a differing or missing convention, including a partially annotated pair.");
  nb::class_<RealFrequencyGF> real(m,"RealFrequencyGF",
    "Scalar retarded samples at omega + i eta with increasing real omega relative to mu. "
    "The nonnegative imaginary offset eta has energy units.");
  nb::class_<MatsubaraGF> iw(m,"MatsubaraGF",
    "Scalar Green's function on the full Matsubara mesh. The real input frequencies are checked "
    "against the theoretical values at beta and replaced by them. The positive_conjugate layout "
    "assumes that opposite frequencies give complex conjugates.");
  nb::class_<ImaginaryTimeGF> time(m,"ImaginaryTimeGF",
    "Scalar imaginary-time samples on an increasing, possibly irregular mesh including "
    "one-sided endpoints at zero and beta.");
  bind_frequency(real);
  bind_frequency(iw);
  bind_values(time);
  real.def(nb::init<Grid,Data,Statistics,Real,Conventions>(),"omega"_a,"values"_a,"statistics"_a=Statistics::fermion,
           "eta"_a=0.,"conventions"_a=Conventions{})
      .def_prop_ro("eta",&RealFrequencyGF::eta)
      .def("spectral_density",&RealFrequencyGF::spectral_density,
           "Return a linear Spectrum of -Im G/pi for a scalar real spectral measure. A finite eta "
           "remains in the line shape; this neither deconvolves nor recovers missing tails.");
  iw.def(nb::init<Grid,Data,Real,Statistics,MatsubaraLayout,Real,Conventions>(),"omega"_a,"values"_a,"beta"_a,
         "statistics"_a=Statistics::fermion,"layout"_a=MatsubaraLayout::full,"rtol"_a=1e-10,
         "conventions"_a=Conventions{})
    .def_prop_ro("beta",&MatsubaraGF::beta)
    .def_prop_ro("conjugation_imposed",&MatsubaraGF::conjugation_imposed)
    .def("to_tau",[](const MatsubaraGF &g, const Grid &t, const Data &moments, Real atol) {
      return g.to_tau(t,moments,atol);
    },"tau"_a,"moments"_a=Data{},"atol"_a=1e-12,nb::call_guard<nb::gil_scoped_release>(),
      "Invert the full Fourier series on a grid spanning [0,beta]. Supply moments starting at M0 "
      "to restore omitted inverse-frequency powers. The default is the raw truncated sum.");
  time.def(nb::init<Grid,Data,Real,Statistics,Conventions>(),"tau"_a,"values"_a,"beta"_a,
           "statistics"_a=Statistics::fermion,"conventions"_a=Conventions{})
      .def_prop_ro("beta",&ImaginaryTimeGF::beta)
      .def_prop_ro("tau",[](const ImaginaryTimeGF &g) { return array_result(g.tau()); },nb::rv_policy::move)
      .def("to_iw",&ImaginaryTimeGF::to_iw,"count"_a,nb::call_guard<nb::gil_scoped_release>(),
           "Fourier transform the linear time interpolant at count pairs of opposite Matsubara "
           "frequencies and, for bosons, at zero frequency.");
  m.def("read_gf",[](const std::filesystem::path &path) { return read_gf(path.string()); },"path"_a,
        "Read a scalar table with domain, statistics, eta or beta and optional v2 conventions. "
        "The three columns are coordinate, real part and imaginary part.");
  m.def("write_gf",[](const std::filesystem::path &path, const SampledGF &g) { write_gf(path.string(),g); },
        "path"_a,"samples"_a,
        "Write a scalar table with mesh metadata, using zeleno-v2 for annotated samples and v1 otherwise. "
        "Derived cancellation diagnostics are not serialized.");
}
