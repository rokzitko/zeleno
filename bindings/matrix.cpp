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
  nb::class_<MatrixEstimate>(m,"MatrixEstimate")
    .def_ro("value",&MatrixEstimate::value).def_ro("reciprocal_condition",&MatrixEstimate::reciprocal_condition)
    .def_ro("relative_residual",&MatrixEstimate::relative_residual).def_ro("cancellation",&MatrixEstimate::cancellation);
  m.def("matrix_self_energy",&matrix_self_energy,"g0"_a,"g"_a);
  m.def("matrix_improved_self_energy",&matrix_improved_self_energy,"hartree"_a,"g"_a,"left"_a,"right"_a,"composite"_a);
  m.def("matrix_hybridization",&matrix_hybridization,"zeta"_a,"g"_a);
  m.def("matrix_lattice_hybridization",&matrix_lattice_hybridization,"g"_a,"left"_a,"right"_a,"second"_a);
  m.def("diagnose_conditioning",[](const std::vector<double> &w, const std::vector<MatrixDysonResult> &r,
                                  double condition, double residual) {
    return diagnose_conditioning(w,r,condition,residual);
  },"omega"_a,"results"_a,"min_rcond"_a,"max_residual"_a);
  m.def("diagnose_conditioning",[](const std::vector<double> &w, const std::vector<MatrixEstimate> &r,
                                  double condition, double residual, double cancellation) {
    return diagnose_conditioning(w,r,condition,residual,cancellation);
  },"omega"_a,"results"_a,"min_rcond"_a,"max_residual"_a,"max_cancellation"_a);
  m.def("nambu_rotate",&nambu_rotate,"f"_a,"phase"_a);
  nb::class_<TailFit>(m,"TailFit")
    .def_ro("moments",&TailFit::moments).def_ro("rms_residual",&TailFit::rms_residual);
  m.def("fit_tail",[](const std::vector<Complex> &z, const std::vector<Complex> &v, unsigned n, Complex c) {
    return fit_tail(z,v,n,c);
  },"z"_a,"values"_a,"count"_a,"constant"_a=0.);
}
