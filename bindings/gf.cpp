// SPDX-License-Identifier: GPL-3.0-or-later
#include <nanobind/nanobind.h>
#include <nanobind/stl/optional.h>
#include <nanobind/stl/string.h>
#include "arrays.hpp"
#include <zeleno/gf.hpp>
#ifdef ZELENO_WITH_EIGEN
#include <nanobind/eigen/dense.h>
#include <zeleno/matrix_gf.hpp>
#endif

using namespace nb::literals;
using namespace zeleno;

namespace {
using Data = std::vector<Complex>;

template<class G>
void algebra(nb::class_<G> &cls) {
  cls.def_prop_ro("dimension",&G::dimension)
     .def_prop_ro("is_spectral",&G::is_spectral)
     .def_prop_ro("linear",&G::linear)
     .def_prop_ro("constant",&G::constant)
     .def_prop_ro("spectrum",[](const G &g) { return g.spectrum(); })
     .def("__repr__",[](const G &g) {
       const std::string type = std::same_as<G,GF> ? "GF" : "MatrixGF";
       return type+"("+(g.is_spectral() ? "spectral" : "lazy")+", dimension="+std::to_string(g.dimension())+")";
     })
     .def("__neg__",[](const G &g) { return -g; },nb::is_operator())
     .def("__add__",[](const G &a, const G &b) { return a+b; },nb::is_operator())
     .def("__sub__",[](const G &a, const G &b) { return a-b; },nb::is_operator())
     .def("__add__",[](const G &a, Complex c) { return a+c; },nb::is_operator())
     .def("__radd__",[](const G &a, Complex c) { return c+a; },nb::is_operator())
     .def("__sub__",[](const G &a, Complex c) { return a-c; },nb::is_operator())
     .def("__rsub__",[](const G &a, Complex c) { return c-a; },nb::is_operator())
     .def("__mul__",[](const G &a, Complex c) { return a*c; },nb::is_operator())
     .def("__mul__",[](const G &a, const G &b) { return a*b; },nb::is_operator())
     .def("__rmul__",[](const G &a, Complex c) { return c*a; },nb::is_operator())
     .def("__truediv__",[](const G &a, Complex c) { return a/c; },nb::is_operator())
     .def("__rtruediv__",[](const G &a, Complex c) { return c/a; },nb::is_operator())
     .def("inverse",&G::inverse,
          "Return a lazy frequency-domain inverse. Singular arguments fail at evaluation. "
          "Matrix inversion solves for the full inverse in the original basis.")
     .def("derivative",&G::derivative,"z"_a,nb::call_guard<nb::gil_scoped_release>(),
          "Analytical frequency derivative, including the retarded boundary on smooth panels.")
     .def("divided_difference",&G::divided_difference,"z"_a,"w"_a,
          nb::call_guard<nb::gil_scoped_release>(),
          "Return (G(z)-G(w))/(z-w), using the derivative at coincidence and ordered product and inverse rules.")
     .def("adjoint",&G::adjoint,"Analytic adjoint G(conj(z)) dagger. Adjoint each spectral coefficient.")
     .def("reflected",&G::reflected,"Return G(-z) off axis. Real input selects the upper rim of the new function.")
     .def("high_frequency",&G::high_frequency,"moments"_a=2,nb::call_guard<nb::gil_scoped_release>(),
          "Return the coefficients of z and 1 followed by the requested number of inverse powers starting at 1/z. "
          "Uses spectral moments and Laurent algebra. An inverse requires a nonsingular leading "
          "coefficient and may need two extra moments (highest available spectral order 32).")
     .def("decompose",[](const G &g, const Grid &grid) { return g.decompose(grid); },
          "grid"_a=Grid{},nb::call_guard<nb::gil_scoped_release>(),
          "Return an explicit GF with linear, constant and spectrum fields. For inverses of positive "
          "spectra, isolated gap residues carry the sign of the inverse. Also accepts causal Dyson "
          "denominators with unit slope. Supply an increasing real energy grid for linearly "
          "interpolated continua. Pure lines need no grid.")
     .def("decompose_adaptive",[](const G &g, const Grid &grid, Real atol, Real rtol, size_t limit) {
       return g.decompose_adaptive(grid,atol,rtol,limit);
     },"grid"_a=Grid{},"atol"_a=1e-8,"rtol"_a=1e-5,"max_points"_a=100000,
          nb::call_guard<nb::gil_scoped_release>(),
          "Decompose supported inverses with adaptive continuum sampling. Optional grid points seed "
          "narrow features. Scalar soft zeros are classified by their one-sided powers, with inverse "
          "lines stored separately. Tolerances control the interpolation estimate, not the pole search.");
}

#ifdef ZELENO_WITH_EIGEN
auto stack(std::vector<Matrix> values, size_t n) {
  auto buffer = std::make_unique<Complex[]>(values.size()*n*n);
  auto *out = buffer.get();
  for (const auto &v : values)
    for (Eigen::Index i = 0; i < v.rows(); ++i)
      for (Eigen::Index j = 0; j < v.cols(); ++j) *out++ = v(i,j);
  nb::gil_scoped_acquire acquire;
  nb::capsule owner(buffer.get(),[](void *p) noexcept { delete[] static_cast<Complex *>(p); });
  return nb::ndarray<nb::numpy,Complex,nb::ndim<3>,nb::c_contig>(buffer.release(),{values.size(),n,n},owner);
}
#endif
} // namespace

void bind_gf(nb::module_ &m) {
  nb::class_<GF> gf(m,"GF",
    "Scalar frequency-domain Green's function: linear times z plus constant plus the transform "
    "of spectrum. Arithmetic and inversion return owning, lazy GFs. Use decompose for an explicit "
    "measure. A real frequency selects the retarded boundary.");
  constexpr auto evaluate = "Evaluate at a frequency or sequence. Supplying another GF composes the two functions.";
  gf.def(nb::init<Spectrum,Complex,Complex>(),
         "spectrum"_a=Spectrum(),"constant"_a=0.,"linear"_a=0.)
    .def(nb::init<Complex,Complex>(),"constant"_a,"linear"_a=0.)
    .def_static("frequency",[] { return GF::frequency(); },"The identity function z, in energy units.")
    .def("__call__",[](const GF &g, const GF &q) { return g(q); },"argument"_a,evaluate)
    .def("__call__",[](const GF &g, const Data &z) { return array_result(g(z)); },
         "z"_a,nb::call_guard<nb::gil_scoped_release>(),evaluate)
    .def("__call__",[](const GF &g, Complex z) { return g(z); },"z"_a,evaluate)
    .def("to_real",[](const GF &g, Grid w, Real eta, Statistics st) {
      return g.to_real(std::move(w),eta,st);
    },"omega"_a,"eta"_a=0.,"statistics"_a=Statistics::fermion,nb::call_guard<nb::gil_scoped_release>(),
       "Sample at omega + i eta on an increasing real mesh and retain the nonnegative offset.")
    .def("to_iw",real_args(&GF::to_iw),"count"_a,"beta"_a,"statistics"_a=Statistics::fermion,
         nb::call_guard<nb::gil_scoped_release>(),
         "Sample both signs of count Matsubara pairs, and zero once for bosons, at inverse temperature beta.");
  algebra(gf);
#ifdef ZELENO_WITH_EIGEN
  using G = MatrixGF;
  constexpr auto matrix_evaluate = "Evaluate at one frequency or an array of frequencies. The frequency index comes first.";
  nb::class_<G> matrix(m,"MatrixGF",
    "Square matrix Green's function in a common orbital basis. Constant and linear coefficients "
    "are matrices. Scalar shifts multiply the identity. Matrix coefficients default to zero.");
  matrix.def(nb::init<MatrixSpectrum,std::optional<Matrix>,std::optional<Matrix>>(),
             "spectrum"_a,"constant"_a=nb::none(),"linear"_a=nb::none())
        .def(nb::init<Matrix,std::optional<Matrix>>(),"constant"_a,"linear"_a=nb::none())
        .def_static("frequency",[](int n) { return G::frequency(n); },"dimension"_a,
                    "Return z times the identity in the given orbital dimension.")
        .def("__add__",[](const G &a, const Matrix &b) { return a+b; },nb::is_operator())
        .def("__sub__",[](const G &a, const Matrix &b) { return a-b; },nb::is_operator())
        .def("__mul__",[](const G &a, const Matrix &b) { return a*b; },nb::is_operator())
        .def("__rmul__",[](const G &a, const Matrix &b) { return b*a; },nb::is_operator())
        .def("transpose",&G::transpose,"Transpose in orbital space without conjugating frequency or coefficients.")
        .def("project",&G::project,"basis"_a,"Return U dagger G U. Orthogonal columns of unit norm select or rotate orbitals.")
        .def("schur_complement",[](const G &g, const std::vector<int> &keep) { return g.schur_complement(keep); },
             "keep"_a,"Eliminate complementary orbitals D to obtain A - B D^-1 C in the given zero-based order.")
        .def("__radd__",[](const G &a, const Matrix &b) { return b+a; },nb::is_operator())
        .def("__rsub__",[](const G &a, const Matrix &b) { return b-a; },nb::is_operator())
        .def("__call__",[](const G &g, const Data &z) { return stack(g(z),g.dimension()); },
             "z"_a,nb::call_guard<nb::gil_scoped_release>(),matrix_evaluate)
        .def("__call__",[](const G &g, Complex z) { return g(z); },"z"_a,matrix_evaluate);
  matrix.attr("__array_priority__") = 1000;
  algebra(matrix);
#endif
}
