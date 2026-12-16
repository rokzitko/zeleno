// SPDX-License-Identifier: GPL-3.0-or-later
#include <nanobind/nanobind.h>
#include <nanobind/stl/optional.h>
#include <nanobind/stl/string.h>
#include <zeleno/convolution.hpp>
#include <zeleno/discretization.hpp>
#include <zeleno/distance.hpp>
#include <zeleno/impurity.hpp>
#include <zeleno/lehmann.hpp>
#include <zeleno/sums.hpp>
#include "arrays.hpp"

using namespace nb::literals;
using namespace zeleno;
using Data = std::vector<Complex>;

void bind_solvers(nb::module_ &m) {
  const nb::call_guard<nb::gil_scoped_release> release;
  m.def("check_friedel",real_args(&check_friedel),"g_zero"_a,"gamma"_a,"occupation"_a,"temperature"_a,
        "wide_band"_a,"fermi_liquid"_a,"atol"_a=1e-8,
        "Compare -Gamma Im G^R(0) with sin(pi n)^2 per spin. Requires a regular zero-temperature "
        "Fermi liquid with positive damping in the wide-band limit and zero display broadening.");
  const char *audit_doc =
    "Check a spin-symmetric Anderson impurity with full Sigma, level relative to mu, per-spin occupation "
    "and optional measured double occupancy. Supply three GF objects or matched MatsubaraGF or RealFrequencyGF "
    "tables. Infinite beta is supported only for retarded tables. "
    "Optional other_spin and estimator refer to G and Sigma respectively. List imposed finding names to "
    "mark dependent checks. Finite-cutoff thermal comparisons report the half-cutoff drift.";
  using Names = std::vector<std::string>;
  m.def("audit_impurity",[](const GF &g, const GF &s, const GF &d, Real u, Real ed, Real beta, Real occ,
                            std::optional<Real> dc, Real atol, bool ph, const GF *other, const GF *estimate,
                            const Names &imposed, int count) {
    return audit_impurity(g,s,d,{u,ed,beta,occ,dc,atol,ph,imposed},count,other,estimate);
  },"G"_a,"Sigma"_a,"Delta"_a,"U"_a,"epsilon_d"_a,"beta"_a,"occupation"_a,"double_occupancy"_a=nb::none(),
    "atol"_a=1e-8,"particle_hole"_a=false,"other_spin"_a=nb::none(),"estimator"_a=nb::none(),
    "imposed"_a=Names{},"count"_a=256,release,audit_doc);
  m.def("audit_impurity",[](const MatsubaraGF &g, const MatsubaraGF &s, const MatsubaraGF &d,
                            Real u, Real ed, Real beta, Real occ, std::optional<Real> dc, Real atol, bool ph,
                            const MatsubaraGF *other, const MatsubaraGF *estimate, const Names &imposed) {
    return audit_impurity(g,s,d,{u,ed,beta,occ,dc,atol,ph,imposed},other,estimate);
  },"G"_a,"Sigma"_a,"Delta"_a,"U"_a,"epsilon_d"_a,"beta"_a,"occupation"_a,"double_occupancy"_a=nb::none(),
    "atol"_a=1e-8,"particle_hole"_a=false,"other_spin"_a=nb::none(),"estimator"_a=nb::none(),
    "imposed"_a=Names{},release,audit_doc);
  m.def("audit_impurity",[](const RealFrequencyGF &g, const RealFrequencyGF &s, const RealFrequencyGF &d,
                            Real u, Real ed, Real beta, Real occ, std::optional<Real> dc, Real atol, bool ph,
                            const RealFrequencyGF *other, const RealFrequencyGF *estimate, const Names &imposed,
                            bool wide, bool fl) {
    return audit_impurity(g,s,d,{u,ed,beta,occ,dc,atol,ph,imposed},wide,fl,other,estimate);
  },"G"_a,"Sigma"_a,"Delta"_a,"U"_a,"epsilon_d"_a,"beta"_a,"occupation"_a,"double_occupancy"_a=nb::none(),
    "atol"_a=1e-8,"particle_hole"_a=false,"other_spin"_a=nb::none(),"estimator"_a=nb::none(),
    "imposed"_a=Names{},"wide_band"_a=false,"fermi_liquid"_a=false,release,audit_doc);
  nb::class_<LehmannResult>(m,"LehmannResult",
    "Transition spectrum and the separate equal-energy bosonic correlation before the overall minus sign.")
    .def_ro("spectrum",&LehmannResult::spectrum)
    .def_ro("static_weight",&LehmannResult::static_weight);
  const char *description =
    "Use eigenenergies of H-mu N and square operator tables in the same eigenbasis. The second "
    "amplitude is conjugated and defaults to the first. Infinite beta gives equal weights within "
    "the ground space. Exactly degenerate bosonic transitions contribute to static_weight.";
  m.def("lehmann",[](const Grid &e, const OperatorTable &a, Real beta, Statistics st) {
    return lehmann(e,a,beta,st);
  },"energies"_a,"a"_a,"beta"_a,"statistics"_a=Statistics::fermion,release,description);
  m.def("lehmann",[](const Grid &e, const OperatorTable &a, const OperatorTable &b, Real beta, Statistics st) {
    return lehmann(e,a,b,beta,st);
  },"energies"_a,"a"_a,"b"_a,"beta"_a,"statistics"_a=Statistics::fermion,release,description);
  const char *sum_doc =
    "Evaluate the equal-time 0-minus Matsubara sum including the factor 1/beta and half the leading "
    "moment. Supply the full ordered mesh and up to 17 moments starting at 1/z, or a GF with automatic "
    "moments. An explicit empty moment list gives the uncorrected symmetric sum.";
  m.def("matsubara_sum",[](const Data &v, Real beta, const Data &mom, Statistics st) {
    return matsubara_sum(v,beta,mom,st);
  },"values"_a,"beta"_a,"moments"_a,"statistics"_a=Statistics::fermion,release,sum_doc);
  m.def("matsubara_sum",[](const MatsubaraGF &g, const Data &mom) {
    return matsubara_sum(g,mom);
  },"g"_a,"moments"_a,release,sum_doc);
  m.def("matsubara_sum",[](const GF &g, Real beta, int count, unsigned moments, Statistics st) {
    return matsubara_sum(g,beta,count,moments,st);
  },"g"_a,"beta"_a,"count"_a=128,"moments"_a=8,"statistics"_a=Statistics::fermion,release,sum_doc);
  m.def("matsubara_sum_product",real_args(&matsubara_sum_product),"a"_a,"b"_a,"beta"_a,"count"_a=128,
        "moments"_a=8,"statistics"_a=Statistics::fermion,release,
        "Sum a(z)b(z) at 0-minus with tail coefficients obtained by multiplying the Laurent expansions. "
        "The product must decay at infinity.");
  m.def("bubble",real_args(&bubble),"a"_a,"b"_a,"beta"_a,"transfer"_a=0,"count"_a=128,"moments"_a=8,release,
        "Return the negative fermionic sum of a(iw)b(iw+i nu), per spin, with integer bosonic transfer "
        "index and tail corrections. Converge count well beyond the transfer and energy scales.");
  m.def("convolve",[](const Spectrum &a, const Spectrum &b, const Grid &grid, Real atol, Real rtol, size_t limit) {
    return convolve(a,b,grid,atol,rtol,limit);
  },"a"_a,"b"_a,"grid"_a=Grid{},"atol"_a=1e-8,"rtol"_a=1e-5,"max_points"_a=100000,release,
        "Convolve two scalar measures by adding energies and multiplying weights, without conjugation. "
        "Lines and translated bands are explicit. Adaptively interpolate the continuum pairs, optionally "
        "seeding additional grid points.");
  m.def("gf_distance",[](const GF &a, const GF &b, const Data &mesh) {
    return gf_distance(a,b,mesh);
  },"a"_a,"b"_a,"mesh"_a,release,"Return the largest absolute complex discrepancy on a nonempty frequency mesh.");
  m.def("moment_distance",real_args(&moment_distance),"a"_a,"b"_a,"orders"_a=4,"scale"_a=1.,"origin"_a=0.,release,
        "Maximum absolute discrepancy in moments of (E-origin)/scale starting at order zero.");
  m.def("wasserstein_distance",real_args(&wasserstein_distance),"a"_a,"b"_a,"atol"_a=1e-10,"mass_tolerance"_a=1e-10,
        release,"Integrate the absolute difference of cumulative weights, including jumps. Inputs must be "
        "nonnegative with unit mass within mass_tolerance and are normalized separately.");
  m.def("discretize",[](const Spectrum &s, const Grid &edges) { return discretize(s,edges); },
        "spectrum"_a,"edges"_a,release,"Discretize a positive continuum at its centroids in each bin and "
        "connected band. Retain the original poles. The bins must cover the continuum.");
  m.def("logarithmic_grid",[](Real d, Real lambda, unsigned n, Real twist) {
    return array_result(logarithmic_grid(d,lambda,n,twist));
  },"bandwidth"_a,"lambda_"_a,"shells"_a,"twist"_a=1.,
        "Symmetric bin edges including zero and +/-bandwidth. Insert shells interior edges per side at "
        "bandwidth times lambda to the power -(j+twist), starting with j=0.");
  nb::class_<JacobiChain>(m,"JacobiChain",
    "Finite Jacobi continued fraction with positive mass, real onsite energies and positive nearest-neighbor hoppings.")
    .def(nb::init<Real,Grid,Grid>(),"mass"_a,"onsite"_a,"hopping"_a)
    .def_prop_ro("mass",&JacobiChain::mass)
    .def_prop_ro("onsite",[](const JacobiChain &c) { return array_result(c.onsite()); },nb::rv_policy::move)
    .def_prop_ro("hopping",[](const JacobiChain &c) { return array_result(c.hopping()); },nb::rv_policy::move)
    .def("__call__",&JacobiChain::operator(),"z"_a,"Evaluate the continued fraction at one frequency, including its mass.")
    .def("spectrum",&JacobiChain::spectrum,release,"Recover the spectral lines by tridiagonal diagonalization.")
    .def("truncated",&JacobiChain::truncated,"sites"_a,"Keep a positive number of sites from the coupled end.");
  m.def("to_chain",&to_chain,"spectrum"_a,"sites"_a=0,release,
        "Lanczos tridiagonalization with two reorthogonalization passes. Specify sites for a continuum; "
        "zero selects all distinct positive-weight levels of a pure pole spectrum.");
  m.def("gauss_quadrature",&gauss_quadrature,"spectrum"_a,"count"_a,release,
        "Construct the positive count-node Gaussian rule from the Jacobi chain. The continuum inner "
        "product is numerical. Individual quadrature nodes need not be physical levels.");
}
