// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once

#include "arrays.hpp"
#include <nanobind/stl/optional.h>
#include <nanobind/stl/pair.h>
#include <nanobind/stl/map.h>
#include <nanobind/stl/string.h>
#include <zeleno/spectrum_io.hpp>

namespace {
using namespace nb::literals;
using Window = std::optional<std::pair<Real,Real>>;

template<class S>
void bind_spectrum_io(nb::module_ &m, const char *reader) {
  m.def("_spectrum_text",[](const S &s, const zeleno::SpectrumMetadata &metadata) {
    std::ostringstream out;
    zeleno::write_spectrum(out,s,metadata);
    return out.str();
  });
  m.def(reader,[](const std::string &text) {
    zeleno::SpectrumMetadata metadata;
    std::istringstream input(text);
    auto spectrum = zeleno::read_spectrum<S>(input,&metadata);
    return std::pair{std::move(spectrum),std::move(metadata)};
  });
}

template<class B>
auto band_type(nb::module_ &m, const char *name) {
  nb::class_<B> type(m,name,
    "Continuum on an increasing energy mesh from a to b. The array density tabulates the finite "
    "prefactor of (E-a)**left_power and (b-E)**right_power. The logarithms log((b-a)/(E-a)) "
    "and log((b-a)/(b-E)) enter with powers left_log and right_log, respectively (0, 1 or 2). "
    "The special pair power=-1, log=-2 on one edge denotes 1/[d (1+log((b-a)/d))^2] at distance d. "
    "The window restricts the support without changing the threshold energies or logarithmic scales.");
  type.def_prop_ro("grid",[](const B &b) { return array_result(b.grid); },nb::rv_policy::move)
    .def_prop_ro("density",[](const B &b) { return b.density; })
    .def_prop_ro("left_power",[](const B &b) { return b.left_power; })
    .def_prop_ro("right_power",[](const B &b) { return b.right_power; })
    .def_prop_ro("left_log",[](const B &b) { return b.left_log; })
    .def_prop_ro("right_log",[](const B &b) { return b.right_log; })
    .def_prop_ro("window",[](const B &b) { return b.window; })
    .def_prop_ro("interpolation",[](const B &b) { return b.interpolation; });
  return type;
}

template<class S>
auto spectrum_type(nb::module_ &m, const char *name, const char *doc) {
  nb::class_<S> type(m,name,doc);
  type.def_prop_ro("bands",[](const S &s) { return s.bands(); })
    .def("support",&S::support,"Merged closed support of nonzero components, including isolated levels.")
    .def("continuum_support",&S::continuum_support,"Merged support of nonzero continuum panels alone.")
    .def("gaps",&S::gaps,"Bounded open gaps between support components, split at discrete lines.")
    .def("continuum_gaps",&S::continuum_gaps,"Bounded gaps of the continua, ignoring discrete levels.")
    .def("poles_in",real_args(&S::poles_in),"lower"_a,"upper"_a,"Select lines in [lower, upper) in input order.")
    .def("restrict",real_args(&S::restrict),"lower"_a,"upper"_a,"Restrict the spectrum to [lower, upper) with the original interpolant.")
    .def("weight",real_args(&S::weight),"lower"_a,"upper"_a,"Integrate the full measure on [lower, upper).")
    .def("pole_weight",real_args(&S::pole_weight),"lower"_a,"upper"_a,"Sum residues on [lower, upper).")
    .def("continuum_weight",real_args(&S::continuum_weight),"lower"_a,"upper"_a,"Integrate only the continua on [lower, upper).")
    .def("without_poles",&S::without_poles,"Return the continuum part, retaining the individual meshes.")
    .def("only_poles",&S::only_poles,"Return the discrete part without broadening.")
    .def("broadened",real_args(&S::broadened),"energy"_a,"width"_a,
         "Evaluate the spectral density after convolution with a Lorentzian of positive half-width.")
    .def("shifted",real_args(&S::shifted),"offset"_a,"Translate all energies by offset.")
    .def("reflected",&S::reflected,"Reflect all energies through zero, leaving residues unchanged.")
    .def("merge_poles",real_args(&S::merge_poles),"tolerance"_a=0.,
         "Sum the residues of levels within an absolute tolerance of the lowest energy in each group. "
         "The combined pole lies at that energy.")
    .def("__add__",&S::operator+,nb::is_operator())
    .def("__mul__",&S::operator*,nb::is_operator())
    .def("__rmul__",&S::operator*,nb::is_operator());
  return type;
}
} // namespace
