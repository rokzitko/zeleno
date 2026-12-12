// SPDX-License-Identifier: GPL-3.0-or-later
#include <nanobind/nanobind.h>
#include <nanobind/stl/complex.h>
#include <nanobind/stl/optional.h>
#include <nanobind/stl/pair.h>
#include <nanobind/stl/vector.h>
#include <nanobind/eigen/dense.h>
#include <zeleno/matrix_reconstruction.hpp>

namespace nb = nanobind;
using namespace nb::literals;
using namespace zeleno;

void bind_matrix(nb::module_ &m) {
  nb::class_<MatrixPole>(m,"MatrixPole")
    .def(nb::init<double,Matrix>(),"energy"_a,"weight"_a)
    .def_ro("energy",&MatrixPole::energy).def_ro("weight",&MatrixPole::weight);
  nb::class_<MatrixSpectrum>(m,"MatrixSpectrum")
    .def(nb::init<std::vector<double>,std::vector<Matrix>,std::vector<MatrixPole>>(),
         "energy"_a=std::vector<double>{},"density"_a=std::vector<Matrix>{},"poles"_a=std::vector<MatrixPole>{})
    .def_prop_ro("dimension",&MatrixSpectrum::dimension)
    .def_prop_ro("grid",&MatrixSpectrum::grid)
    .def_prop_ro("density",[](const MatrixSpectrum &s) { return s.density(); })
    .def_prop_ro("poles",[](const MatrixSpectrum &s) { return s.poles(); })
    .def("element",&MatrixSpectrum::element,"i"_a,"j"_a)
    .def("__call__",&MatrixSpectrum::operator(),"z"_a)
    .def("continuum",&MatrixSpectrum::continuum,"energy"_a)
    .def("moment",&MatrixSpectrum::moment,"n"_a)
    .def("moment_about",&MatrixSpectrum::moment_about,"n"_a,"origin"_a)
    .def("occupation",&MatrixSpectrum::occupation,"temperature"_a,"atol"_a=1e-11)
    .def("imaginary_time",&MatrixSpectrum::imaginary_time,"tau"_a,"beta"_a,"atol"_a=1e-11)
    .def("boson_time",&MatrixSpectrum::boson_time,"tau"_a,"beta"_a,"static_weight"_a=nb::none(),"atol"_a=1e-11);
  m.def("matrix_completed_occupation",[](const MatrixSpectrum &s, double t, const std::vector<Matrix> &c, double tol) {
    return matrix_completed_occupation(s,t,c,tol);
  },"spectrum"_a,"temperature"_a,"coefficients"_a,"atol"_a=1e-11);
  m.def("matrix_completed_imaginary_time",[](const MatrixSpectrum &s, double t, double b,
                                             const std::vector<Matrix> &c, double tol) {
    return matrix_completed_imaginary_time(s,t,b,c,tol);
  },"spectrum"_a,"tau"_a,"beta"_a,"coefficients"_a,"atol"_a=1e-11);
  m.def("matrix_completed_boson_time",[](const MatrixSpectrum &s, double t, double b,
             const std::vector<Matrix> &c, const std::optional<Matrix> &w, double tol) {
    return matrix_completed_boson_time(s,t,b,c,w,tol);
  },"spectrum"_a,"tau"_a,"beta"_a,"coefficients"_a,"static_weight"_a=nb::none(),"atol"_a=1e-11);
  using Repair = Reconstruction<MatrixSpectrum>;
  nb::class_<Repair>(m,"MatrixReconstruction")
    .def_ro("spectrum",&Repair::spectrum).def_ro("iterations",&Repair::iterations)
    .def_ro("chi_square",&Repair::chi_square).def_ro("max_pull",&Repair::max_pull)
    .def_ro("moment_errors",&Repair::moment_errors);
  m.def("reconstruct_matrix_spectrum",[](const MatrixSpectrum &s, const std::vector<Matrix> &mom,
      const std::vector<double> &errors, bool nambu, double tol, size_t limit) {
    return reconstruct_matrix_spectrum(s,mom,errors,nambu,tol,limit);
  },"spectrum"_a,"moments"_a,"errors"_a=std::vector<double>{},"nambu"_a=false,"atol"_a=1e-11,"limit"_a=10000,
    nb::call_guard<nb::gil_scoped_release>());
  nb::class_<CompletedTransform<Matrix>>(m,"MatrixCompletedTransform")
    .def_ro("value",&CompletedTransform<Matrix>::value).def_ro("exterior",&CompletedTransform<Matrix>::exterior);
  m.def("matrix_completed_transform",[](const MatrixSpectrum &s, Complex z, const std::vector<Matrix> &c,
                                        const std::optional<Matrix> &constant) {
    return matrix_completed_transform(s,z,c,constant);
  },"spectrum"_a,"z"_a,"coefficients"_a,"constant"_a=nb::none());
  m.def("matrix_bath_poles",&matrix_bath_poles,"spectrum"_a,"gap"_a=nb::none(),
        "normalization_tolerance"_a=1e-10,nb::call_guard<nb::gil_scoped_release>());
  nb::class_<MatrixBathSeparation>(m,"MatrixBathSeparation")
    .def_ro("inverse",&MatrixBathSeparation::inverse).def_ro("self_energy",&MatrixBathSeparation::self_energy)
    .def_ro("difference",&MatrixBathSeparation::difference).def_ro("status",&MatrixBathSeparation::status)
    .def_ro("bath",&MatrixBathSeparation::bath);
  m.def("separate_matrix_bath_poles",[](const std::vector<MatrixPole> &inv, const std::vector<MatrixPole> &s,
                                        double tol, double res) {
    return separate_matrix_bath_poles(inv,s,tol,res);
  },"inverse"_a,"self_energy"_a,"energy_tolerance"_a=0.,"resolution"_a=0.);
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
