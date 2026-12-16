// SPDX-License-Identifier: GPL-3.0-or-later
#include <nanobind/nanobind.h>
#include <nanobind/stl/complex.h>
#include <nanobind/stl/optional.h>
#include <nanobind/stl/pair.h>
#include <nanobind/stl/vector.h>
#include <nanobind/eigen/dense.h>
#include <zeleno/matrix_reconstruction.hpp>
#include <zeleno/matrix_lehmann.hpp>
#include "arrays.hpp"
#include "bands.hpp"

namespace nb = nanobind;
using namespace nb::literals;
using namespace zeleno;

void bind_matrix(nb::module_ &m) {
  nb::class_<MatrixPole>(m,"MatrixPole",
    "Discrete level with a square complex matrix residue in the supplied basis.")
    .def(nb::init<Real,Matrix>(),"energy"_a,"weight"_a)
    .def_ro("energy",&MatrixPole::energy).def_ro("weight",&MatrixPole::weight);
  band_type<MatrixBand>(m,"MatrixBand")
    .def(nb::init<Grid,std::vector<Matrix>,Real,Real,Window,int,int>(),"energy"_a,"density"_a,
         "left_power"_a=0.,"right_power"_a=0.,"window"_a=nb::none(),"left_log"_a=0,"right_log"_a=0);
  spectrum_type<MatrixSpectrum>(m,"MatrixSpectrum",
    "Matrix-valued spectral density and pole residues in a common orbital basis. Linear interpolation "
    "preserves positive semidefiniteness and commutes with orbital rotations.")
    .def(nb::init<Grid,std::vector<Matrix>,std::vector<MatrixPole>>(),
         "energy"_a=Grid{},"density"_a=std::vector<Matrix>{},"poles"_a=std::vector<MatrixPole>{})
    .def_static("from_bands",&MatrixSpectrum::from_bands,"bands"_a,"poles"_a=std::vector<MatrixPole>{},"dimension"_a=0,
         "Sum matrix continua and residues in one basis. Supply dimension for an empty measure.")
    .def("particle_hole",&MatrixSpectrum::particle_hole,
         "Reflect energies and transpose with particle and hole blocks exchanged in the full Nambu basis.")
    .def("nambu_rotated",real_args(&MatrixSpectrum::nambu_rotated),"phase"_a,
         "Apply nambu_rotate to each matrix density and residue.")
    .def_prop_ro("dimension",&MatrixSpectrum::dimension)
    .def_prop_ro("grid",[](const MatrixSpectrum &s) { return array_result(s.grid()); },nb::rv_policy::move)
    .def_prop_ro("density",[](const MatrixSpectrum &s) { return s.density(); })
    .def_prop_ro("poles",[](const MatrixSpectrum &s) { return s.poles(); })
    .def("element",&MatrixSpectrum::element,"i"_a,"j"_a,
         "Extract the scalar spectral measure of matrix entry (i,j), including complex off-diagonal "
         "residues.")
    .def("__call__",&MatrixSpectrum::operator(),"z"_a,
         "Evaluate the matrix spectral integral elementwise in the stored orbital basis at a single "
         "complex argument.")
    .def("continuum",real_args(&MatrixSpectrum::continuum),"energy"_a,
         "Evaluate the continuous part of the spectral density, including all threshold factors. "
         "Evaluation at a divergent edge raises an exception.")
    .def("moment",&MatrixSpectrum::moment,"n"_a,
         "Integrate E**n over the continuum and discrete poles. The zeroth moment is the total spectral weight.")
    .def("moment_about",real_args(&MatrixSpectrum::moment_about),"n"_a,"origin"_a,
          "Integrate (E-origin)**n directly against the continuum and discrete lines.")
    .def("integrate",[](const MatrixSpectrum &s, nb::callable f, const Grid &cuts, Real tol) {
      return s.integrate([&](double e) { return nb::cast<Complex>(f(e)); },cuts,tol);
    },"kernel"_a,"cuts"_a=Grid{},"atol"_a=1e-11,
         "Integrate a scalar kernel times a matrix measure to componentwise absolute tolerance.")
    .def("occupation",real_args(&MatrixSpectrum::occupation),"temperature"_a,"atol"_a=1e-11,
         "Integrate the Fermi factor against the full measure at nonnegative temperature. For a "
         "canonical diagonal element this is occupation per spin.")
    .def("imaginary_time",real_args(&MatrixSpectrum::imaginary_time),"tau"_a,"beta"_a,"atol"_a=1e-11,
         "Evaluate the fermionic Green's function for 0 <= tau <= beta at inverse temperature beta. "
         "Endpoint values are one-sided; atol is the absolute integration tolerance.")
    .def("boson_time",real_args(&MatrixSpectrum::boson_time),"tau"_a,"beta"_a,"static_weight"_a=nb::none(),"atol"_a=1e-11,
         "Evaluate the bosonic Green's function from the commutator spectrum and subtract static_weight. "
         "A band crossing zero requires a knot of vanishing density there.");
  nb::class_<MatrixLehmannResult>(m,"MatrixLehmannResult",
    "Matrix of transition measures and the separate equal-energy bosonic correlation matrix.")
    .def_ro("spectrum",&MatrixLehmannResult::spectrum)
    .def_ro("static_weight",&MatrixLehmannResult::static_weight);
  m.def("matrix_lehmann",[](const Grid &e, const std::vector<Matrix> &ops, Real beta, Statistics st) {
    return matrix_lehmann(e,ops,beta,st);
  },"energies"_a,"operators"_a,"beta"_a,"statistics"_a=Statistics::fermion,
    nb::call_guard<nb::gil_scoped_release>(),
    "Construct all operator-pair spectra in the energy eigenbasis, conjugating the second amplitude. "
    "The axes index the supplied operators. Infinite beta gives equal weights within the ground space.");
  m.def("matrix_completed_occupation",[](const MatrixSpectrum &s, Real t, const std::vector<Matrix> &c, Real tol) {
    return matrix_completed_occupation(s,t,c,tol);
  },"spectrum"_a,"temperature"_a,"coefficients"_a,"atol"_a=1e-11,
        "Include integrable matrix density tails in the equal-time fermion correlation matrix at the "
        "supplied temperature.");
  m.def("matrix_completed_imaginary_time",[](const MatrixSpectrum &s, Real t, Real b,
                                             const std::vector<Matrix> &c, Real tol) {
    return matrix_completed_imaginary_time(s,t,b,c,tol);
  },"spectrum"_a,"tau"_a,"beta"_a,"coefficients"_a,"atol"_a=1e-11,
        "Return the fermion correlation matrix at tau including exterior inverse powers of energy.");
  m.def("matrix_completed_boson_time",[](const MatrixSpectrum &s, Real t, Real b,
             const std::vector<Matrix> &c, const std::optional<Matrix> &w, Real tol) {
    return matrix_completed_boson_time(s,t,b,c,w,tol);
  },"spectrum"_a,"tau"_a,"beta"_a,"coefficients"_a,"static_weight"_a=nb::none(),"atol"_a=1e-11,
        "Include matrix commutator tails and subtract an optional static correlation matrix of matching"
        " dimension.");
  using Repair = Reconstruction<MatrixSpectrum>;
  nb::class_<Repair>(m,"MatrixReconstruction",
    "Positive matrix fit, iterations, weighted deviations and moment errors in the input basis.")
    .def_ro("spectrum",&Repair::spectrum).def_ro("iterations",&Repair::iterations)
    .def_ro("chi_square",&Repair::chi_square).def_ro("max_pull",&Repair::max_pull)
    .def_ro("moment_errors",&Repair::moment_errors);
  m.def("reconstruct_matrix_spectrum",[](const MatrixSpectrum &s, const std::vector<Matrix> &mom,
      const Grid &errors, bool nambu, Real tol, size_t limit) {
    return reconstruct_matrix_spectrum(s,mom,errors,nambu,tol,limit);
  },"spectrum"_a,"moments"_a,"errors"_a=Grid{},"nambu"_a=false,"atol"_a=1e-11,"limit"_a=10000,
    nb::call_guard<nb::gil_scoped_release>(),
        "Fit positive semidefinite matrix weights at fixed energies subject to matrix moments. Nambu "
        "mode requires reflection-paired data in particle-then-hole order.");
  nb::class_<CompletedTransform<Matrix>>(m,"MatrixCompletedTransform",
    "Full matrix transform and separate exterior term when finite in isolation.")
    .def_ro("value",&CompletedTransform<Matrix>::value).def_ro("exterior",&CompletedTransform<Matrix>::exterior);
  m.def("matrix_completed_transform",[](const MatrixSpectrum &s, Complex z, const std::vector<Matrix> &c,
                                        const std::optional<Matrix> &constant) {
    return matrix_completed_transform(s,z,c,constant);
  },"spectrum"_a,"z"_a,"coefficients"_a,"constant"_a=nb::none(),
        "Add exterior matrix density coefficients in ascending inverse powers and an optional constant "
        "matrix to the resolvent.");
  bind_spectrum_io<MatrixSpectrum>(m,"_read_matrix_spectrum");
  m.def("matrix_bound_states",real_args(&matrix_bound_states),"level"_a,"hybridization"_a,"lower"_a,"upper"_a,
        "self_energy"_a=nb::none(),nb::call_guard<nb::gil_scoped_release>(),
        "Find isolated Dyson poles and matrix residues in an open continuum gap. Supply a Hermitian local "
        "Hamiltonian including static terms and positive dynamic spectral measures.");
  m.def("matrix_bath_poles",real_args(&matrix_bath_poles),"spectrum"_a,"gap"_a=nb::none(),
        "normalization_tolerance"_a=1e-10,nb::call_guard<nb::gil_scoped_release>(),
        "Find inverse residues of a normalized matrix spectral measure in its gaps, optionally "
        "restricting the search interval.");
  nb::class_<MatrixBathSeparation>(m,"MatrixBathSeparation",
    "Inverse and self-energy residues in the same basis, their difference, status and resolved bath"
    " contribution if any.")
    .def_ro("inverse",&MatrixBathSeparation::inverse).def_ro("self_energy",&MatrixBathSeparation::self_energy)
    .def_ro("difference",&MatrixBathSeparation::difference).def_ro("status",&MatrixBathSeparation::status)
    .def_ro("bath",&MatrixBathSeparation::bath);
  m.def("separate_matrix_bath_poles",[](const std::vector<MatrixPole> &inv, const std::vector<MatrixPole> &s,
                                        Real tol, Real res) {
    return separate_matrix_bath_poles(inv,s,tol,res);
  },"inverse"_a,"self_energy"_a,"energy_tolerance"_a=0.,"resolution"_a=0.,
        "Subtract matched local self-energy residues in the same basis and classify the remaining "
        "matrix bath weight against resolution.");
  m.def("damping",&damping,"f"_a,
        "Return (f.adjoint() - f)/(2i) for a square retarded matrix. Elementwise negative imaginary "
        "parts are insufficient.");
  nb::class_<Projection>(m,"Projection",
    "Corrected matrix, original minimum damping eigenvalue and norm of the change.")
    .def_ro("value",&Projection::value).def_ro("minimum_eigenvalue",&Projection::minimum_eigenvalue)
    .def_ro("correction_norm",&Projection::correction_norm);
  m.def("project_damping",real_args(&project_damping),"f"_a,"floor"_a=0.,
        "Raise damping eigenvalues below floor, preserving the Hermitian part. Return the original "
        "minimum and correction norm.");
  nb::class_<MatrixDysonResult>(m,"MatrixDysonResult",
    "Matrix propagator, reciprocal condition estimate, relative residual and cancellation in I - g0 sigma.")
    .def_ro("value",&MatrixDysonResult::value).def_ro("reciprocal_condition",&MatrixDysonResult::reciprocal_condition)
    .def_ro("relative_residual",&MatrixDysonResult::relative_residual)
    .def_ro("cancellation",&MatrixDysonResult::cancellation);
  m.def("matrix_dyson",&matrix_dyson,"g0"_a,"sigma"_a,
        "Solve (I - g0 sigma) G = g0 in a common orbital basis. The result includes the reciprocal "
        "condition estimate, residual and cancellation factor for I - g0 sigma. A singular system raises an exception.");
  nb::class_<MatrixEstimate>(m,"MatrixEstimate",
    "Matrix result with reciprocal condition, relative solve residual and cancellation factor.")
    .def_ro("value",&MatrixEstimate::value).def_ro("reciprocal_condition",&MatrixEstimate::reciprocal_condition)
    .def_ro("relative_residual",&MatrixEstimate::relative_residual).def_ro("cancellation",&MatrixEstimate::cancellation);
  m.def("matrix_self_energy",&matrix_self_energy,"g0"_a,"g"_a,
        "Solve for inv(g0) - inv(g) in the given orbital order with conditioning and cancellation "
        "diagnostics.");
  m.def("matrix_improved_self_energy",&matrix_improved_self_energy,"hartree"_a,"g"_a,"left"_a,"right"_a,"composite"_a,
        "Compute hartree + composite - left inv(g) right without commuting factors. Supply the full "
        "composite matrix.");
  m.def("matrix_hybridization",&matrix_hybridization,"zeta"_a,"g"_a,
        "Compute Delta = zeta - inv(g) by solving g Delta = g zeta - I with compensated products. "
        "Report conditioning of g, solve residual and cancellation in the inverse difference.");
  m.def("matrix_lattice_hybridization",&matrix_lattice_hybridization,"g"_a,"left"_a,"right"_a,"second"_a,
        "Form second - left inv(g) right from centered lattice correlators. Preserve matrix ordering "
        "and inspect the cancellation factor.");
  m.def("diagnose_conditioning",[](const Grid &w, const std::vector<MatrixDysonResult> &r,
                                  Real condition, Real residual, Real cancellation) {
    return diagnose_conditioning(w,r,condition,residual,cancellation);
  },"omega"_a,"results"_a,"min_rcond"_a,"max_residual"_a,"max_cancellation"_a=detail::cancellation_limit,
        "Check reciprocal condition, relative residual and cancellation across frequencies. "
        "Estimate decimal digits for conditioning and cancellation separately. Forward Dyson "
        "results default to a formation cancellation limit of 2**26.");
  m.def("diagnose_conditioning",[](const Grid &w, const std::vector<MatrixEstimate> &r,
                                  Real condition, Real residual, Real cancellation) {
    return diagnose_conditioning(w,r,condition,residual,cancellation);
  },"omega"_a,"results"_a,"min_rcond"_a,"max_residual"_a,"max_cancellation"_a,
        "Check reciprocal condition, relative residual and cancellation across frequencies. "
        "Estimate decimal digits for conditioning and cancellation separately. Forward Dyson "
        "results default to a formation cancellation limit of 2**26.");
  m.def("nambu_rotate",real_args(&nambu_rotate),"f"_a,"phase"_a,
        "Rotate the particle and hole sectors of an even square matrix by opposite half-angles. Phase "
        "is in radians.");
  nb::class_<TailFit>(m,"TailFit",
    "Complex moments in ascending inverse powers starting at 1/z and RMS residual in units of the "
    "samples.")
    .def_prop_ro("moments",[](const TailFit &r) { return array_result(r.moments); },nb::rv_policy::move)
    .def_ro("rms_residual",&TailFit::rms_residual);
  m.def("fit_tail",[](const std::vector<Complex> &z, const std::vector<Complex> &v, unsigned n, Complex c) {
    return fit_tail(z,v,n,c);
  },"z"_a,"values"_a,"count"_a,"constant"_a=0.,
        "Fit count inverse powers of complex frequency after removing the known constant. Return "
        "moments starting at 1/z and the RMS residual.");
}
