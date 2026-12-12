// SPDX-License-Identifier: GPL-3.0-or-later
#include <nanobind/nanobind.h>
#include <nanobind/stl/complex.h>
#include <nanobind/stl/vector.h>
#include <nanobind/eigen/dense.h>
#include <zeleno/matrix.hpp>

namespace nb = nanobind;
using namespace nb::literals;
using namespace zeleno;

void bind_matrix(nb::module_ &m) {
  m.def("damping",&damping,"f"_a);
  nb::class_<Projection>(m,"Projection")
    .def_ro("value",&Projection::value).def_ro("minimum_eigenvalue",&Projection::minimum_eigenvalue)
    .def_ro("correction_norm",&Projection::correction_norm);
  m.def("project_damping",&project_damping,"f"_a,"floor"_a=0.);
  nb::class_<MatrixDysonResult>(m,"MatrixDysonResult")
    .def_ro("value",&MatrixDysonResult::value).def_ro("reciprocal_condition",&MatrixDysonResult::reciprocal_condition)
    .def_ro("relative_residual",&MatrixDysonResult::relative_residual);
  m.def("matrix_dyson",&matrix_dyson,"g0"_a,"sigma"_a);
  m.def("nambu_rotate",&nambu_rotate,"f"_a,"phase"_a);
  nb::class_<TailFit>(m,"TailFit")
    .def_ro("moments",&TailFit::moments).def_ro("rms_residual",&TailFit::rms_residual);
  m.def("fit_tail",[](const std::vector<Complex> &z, const std::vector<Complex> &v, unsigned n, Complex c) {
    return fit_tail(z,v,n,c);
  },"z"_a,"values"_a,"count"_a,"constant"_a=0.);
}
