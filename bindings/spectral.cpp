// SPDX-License-Identifier: GPL-3.0-or-later
#include <nanobind/nanobind.h>
#include <nanobind/stl/optional.h>
#include <nanobind/stl/pair.h>
#include <zeleno/bounds.hpp>
#include <zeleno/causality.hpp>
#include <zeleno/compression.hpp>
#include <zeleno/diagrams.hpp>
#include "arrays.hpp"
#ifdef ZELENO_WITH_EIGEN
#include <nanobind/eigen/dense.h>
#include <zeleno/matrix_causality.hpp>
#include <zeleno/matrix_chain.hpp>
#include <zeleno/matrix_diagrams.hpp>
#endif

using namespace nb::literals;
using namespace zeleno;
using Data = std::vector<Complex>;
using Support = std::optional<std::pair<Real,Real>>;

namespace {
template<class V, class G>
void checks(nb::module_ &m, const char *pick, const char *moments, const char *samples, const char *joint) {
  const nb::call_guard<nb::gil_scoped_release> release;
  m.def(pick,[](const Data &z, const std::vector<V> &v, const Grid &err, Real atol) {
    return detail::pick_test<V>(z,v,err,atol);
  },"points"_a,"values"_a,"errors"_a=Grid{},"atol"_a=0.,release,
    "Minimum Pick eigenvalue for upper-half-plane samples. Optional absolute errors are norm bounds "
    "per sample. Inconclusive means that perturbations can affect the decision.");
  m.def(moments,[](const std::vector<V> &v, Support support, const Grid &err, Real atol) {
    return detail::moment_tests<V>(v,support,err,atol);
  },"moments"_a,"support"_a=nb::none(),"errors"_a=Grid{},"atol"_a=0.,release,
    "Check Hermiticity and Hankel positivity from M0 onward. A finite support interval adds "
    "localizing matrices. Use consistent energy scaling for the moments and the interval.");
  m.def(joint,[](const Data &z, const std::vector<V> &v, const std::vector<V> &mom, Support support,
                 const Grid &err, const Grid &me, Real atol) {
    return detail::joint_tests<V>(z,v,mom,support,err,me,atol);
  },"points"_a,"values"_a,"moments"_a,"support"_a=nb::none(),"errors"_a=Grid{},
    "moment_errors"_a=Grid{},"atol"_a=0.,release,
    "Test one positive measure against upper-half-plane values and moments from M0. Remove static "
    "terms first. Absolute norm bounds apply separately to samples and moments. A pass is necessary, "
    "not sufficient; scale energies before forming high orders.");
  m.def(samples,[](const G &g, const Data &z, const std::vector<V> &v, const Grid &err, Real atol) {
    return detail::sample_tests<G,V>(g,z,v,err,atol);
  },"g"_a,"points"_a,"values"_a,"errors"_a=Grid{},"atol"_a=1e-10,release,
    "Compare real and complex samples to one supplied GF. Test the absolute or Frobenius residual "
    "at each point against atol plus its absolute measurement error.");
}
} // namespace

void bind_spectral(nb::module_ &m) {
  const nb::call_guard<nb::gil_scoped_release> release;
  checks<Complex,GF>(m,"check_causality","check_moments","check_samples","check_joint");
  nb::class_<PickDisk>(m,"PickDisk",
    "Center and radius in complex sample units of the disk from the joint mass and frequency test.")
    .def_ro("center",&PickDisk::center)
    .def_ro("radius",&PickDisk::radius);
  m.def("pick_disk",[](const Data &z, const Data &g, Complex target, Real mass) {
    return pick_disk(z,g,target,mass);
  },"points"_a,"values"_a,"target"_a,"mass"_a=1.,release,
    "Constrain one new scalar upper-half-plane value given exact samples and positive spectral mass. "
    "Remove static terms. Empty samples give the mass-only disk. The known joint Gram matrix must be "
    "numerically positive definite; singular or unresolved inputs raise ValueError. The radius does "
    "not include sample uncertainty or roundoff.");
  nb::class_<PickWitness>(m,"PickWitness",
    "Unit direction, complex coefficients, quadratic form, input bound, numerical tolerance and status "
    "for one scalar Pick inequality. The form is the real part of the coefficient dot product with "
    "the samples, without conjugation.")
    .def_ro("direction",&PickWitness::direction)
    .def_ro("coefficients",&PickWitness::coefficients)
    .def_ro("value",&PickWitness::value)
    .def_ro("bound",&PickWitness::bound)
    .def_ro("tolerance",&PickWitness::tolerance)
    .def_ro("status",&PickWitness::status);
  m.def("pick_witness",[](const Data &z, const Data &g, const Grid &err, Real atol) {
    return pick_witness(z,g,err,atol);
  },"points"_a,"values"_a,"errors"_a=Grid{},"atol"_a=0.,release,
    "Test the scalar Pick inequality along a minimum eigenvector of the supplied samples. Absolute "
    "error bounds apply to each complex sample. Failure excludes every allowed correction. A pass "
    "applies only to this direction. The absolute tolerance is in quadratic-form units.");
  m.def("check_stieltjes",[](const Grid &h, const Data &g, size_t k, const Grid &err, Real atol) {
    return check_stieltjes(h,g,k,err,atol);
  },"eta"_a,"values"_a,"max_order"_a=4,"errors"_a=Grid{},"atol"_a=0.,release,
    "Check scalar samples at fixed real part and increasing positive eta. Report the spectral sign, "
    "then consecutive divided differences of -Im G / eta and -eta Im G in eta squared through "
    "max_order (0 to 64) or the last available order. Each finding gives a signed margin in sample "
    "units and the starting eta of the worst window. Errors are absolute bounds per sample.");
  nb::class_<SpectralBounds>(m,"SpectralBounds",
    "Bounds on the central pole, closed window mass, exterior mass and empty half-gap (None if unbounded).")
    .def_ro("pole",&SpectralBounds::pole)
    .def_ro("window",&SpectralBounds::window)
    .def_ro("exterior",&SpectralBounds::exterior)
    .def_ro("gap_upper",&SpectralBounds::gap_upper);
  m.def("spectral_bounds",[](const Grid &h, const Data &g, Real r, const Grid &err, bool isolated,
                             Real mass, std::optional<Real> second, std::optional<Real> support) {
    return spectral_bounds(h,g,r,err,isolated,mass,second,support);
  },"eta"_a,"values"_a,"radius"_a,"errors"_a=Grid{},"isolated"_a=false,"mass"_a=1.,
    "second_moment"_a=nb::none(),"support_radius"_a=nb::none(),
    "Enclose weights for a positive measure sampled at center + i eta. Supply absolute sample error "
    "bounds and optionally an upper bound on the second moment or support radius about center. Set isolated only if "
    "all weight except a possible central line lies at least radius away.");
  m.def("occupation_bounds",[](const Data &g, Real beta, Real second, std::optional<Real> first,
                               const Grid &err, Real mass, Real first_error) {
    return occupation_bounds(g,beta,second,first,err,mass,first_error);
  },"values"_a,"beta"_a,"second_moment"_a,"first_moment"_a=nb::none(),"errors"_a=Grid{},
    "mass"_a=1.,"first_error"_a=0.,
    "Bound occupation from consecutive positive fermionic samples starting at pi/beta and an upper "
    "bound on M2 about the chemical potential. Errors and first_error are absolute bounds.");
  nb::class_<InverseZero>(m,"InverseZero","Soft zero with one-sided input exponents, coefficients and positive inverse pole weight.")
    .def_ro("energy",&InverseZero::energy)
    .def_ro("weight",&InverseZero::weight)
    .def_ro("left_power",&InverseZero::left_power)
    .def_ro("right_power",&InverseZero::right_power)
    .def_ro("left_coefficient",&InverseZero::left_coefficient)
    .def_ro("right_coefficient",&InverseZero::right_coefficient);
  m.def("embedded_zeros",real_args(&embedded_zeros),"spectrum"_a,"level"_a=nb::none(),release,
        "Classify scalar zeros at soft density knots and band edges. Weight refers to -1/G, or "
        "to 1/(z-level-Delta) if a level is supplied. Open gaps are excluded.");
  nb::class_<Compression>(m,"Compression","Centroid measure and absolute compression bounds, excluding integration and rounding errors.")
    .def_ro("spectrum",&Compression::spectrum)
    .def_ro("bounds",&Compression::bounds)
    .def_ro("occupation_bound",&Compression::occupation_bound);
  m.def("compress",[](const Spectrum &s, const Data &z, Real atol, std::optional<Real> t, size_t limit, bool keep) {
    return compress(s,z,atol,t,limit,keep);
  },"spectrum"_a,"mesh"_a,"atol"_a,"temperature"_a=nb::none(),"max_poles"_a=100000,"preserve_poles"_a=true,release,
    "Adaptively replace a positive measure by centroids until every off-axis resolvent and optional "
    "positive-temperature occupation bound is at most atol. Retain all input lines by default.");
  m.def("particle_hole",real_args(&particle_hole),"a"_a,"b"_a,"temperature"_a,
        "atol"_a=1e-8,"rtol"_a=1e-5,"max_points"_a=100000,release,
        "Retarded particle-hole commutator at F-E with weight f(E)-f(F). Equal energies contribute "
        "to static_weight. Its bosonic Matsubara transform has the opposite sign to bubble.");
  m.def("particle_pair",real_args(&particle_pair),"a"_a,"b"_a,"temperature"_a,
        "atol"_a=1e-8,"rtol"_a=1e-5,"max_points"_a=100000,release,
        "Ordered particle-particle commutator at E+F with weight 1-f(E)-f(F) and separate static_weight.");
  m.def("second_order",real_args(&second_order),"a"_a,"b"_a,"c"_a,"interaction"_a,"temperature"_a,
        "atol"_a=1e-8,"rtol"_a=1e-5,"max_points"_a=100000,release,
        "Dynamic second-order self-energy spectrum with transfer E+F-H. Includes interaction squared, "
        "both occupation channels and no static Hartree term.");
  m.def("fermion_boson",real_args(&fermion_boson),"a"_a,"b"_a,"temperature"_a,"static_weight"_a=0.,
        "atol"_a=1e-8,"rtol"_a=1e-5,"max_points"_a=100000,release,
        "Fermion and boson commutator measures at E+F with weight 1+nB(F)-f(E). A static bosonic "
        "correlation contributes static_weight times the fermion spectrum.");
#ifdef ZELENO_WITH_EIGEN
  checks<Matrix,MatrixGF>(m,"matrix_check_causality","matrix_check_moments","matrix_check_samples","matrix_check_joint");
  m.def("matrix_check_symmetry",[](const Grid &w, const std::vector<Matrix> &v, const Matrix &u, Real atol) {
    return matrix_check_symmetry(w,v,u,atol);
  },"omega"_a,"values"_a,"unitary"_a,"atol"_a=1e-10,release,
    "Check a declared orbital or spin symmetry by the largest Frobenius norm of the commutator "
    "with a fixed unitary matrix on the supplied mesh.");
  m.def("matrix_discretize",[](const MatrixSpectrum &s, const Grid &edges) { return matrix_discretize(s,edges); },
        "spectrum"_a,"edges"_a,release,"Match matrix mass and first moment in each connected bin. Retain explicit poles.");
  nb::class_<MatrixStar>(m,"MatrixStar","Independent real bath levels, one complex coupling row per level.")
    .def(nb::init<Grid,Matrix>(),"energies"_a,"coupling"_a)
    .def_prop_ro("energies",[](const MatrixStar &s) { return array_result(s.energies()); },nb::rv_policy::move)
    .def_prop_ro("coupling",[](const MatrixStar &s) { return s.coupling(); })
    .def("__call__",&MatrixStar::operator(),"z"_a,release,"Evaluate V dagger (z-E)^-1 V.")
    .def("spectrum",&MatrixStar::spectrum,release,"Combine the residues of exactly degenerate levels.");
  m.def("matrix_star",&matrix_star,"spectrum"_a,release,"Factor each positive matrix residue on its numerical range.");
  nb::class_<BlockChain>(m,"BlockChain","Finite block continued fraction. Hopping maps a block to the following block.")
    .def(nb::init<Matrix,std::vector<Matrix>,std::vector<Matrix>>(),"coupling"_a,"onsite"_a,"hopping"_a)
    .def_prop_ro("coupling",[](const BlockChain &c) { return c.coupling(); })
    .def_prop_ro("onsite",[](const BlockChain &c) { return c.onsite(); })
    .def_prop_ro("hopping",[](const BlockChain &c) { return c.hopping(); })
    .def("__call__",&BlockChain::operator(),"z"_a,release,"Evaluate the matrix continued fraction including the initial coupling.")
    .def("spectrum",&BlockChain::spectrum,release,"Recover matrix residues from the eigenstates of the finite chain.")
    .def("truncated",&BlockChain::truncated,"sites"_a,"Keep the specified number of blocks from the coupled end.");
  auto chain = [&]<class S>() {
    m.def("matrix_to_chain",[](const S &s, size_t sites, Real tol) { return matrix_to_chain(s,sites,tol); },
          "spectrum"_a,"sites"_a=0,"rank_tol"_a=1e-13,release,
          "Block Lanczos with at least two orthogonalization passes and relative SVD deflation. Supply a star or "
          "matrix spectrum; specify the number of blocks for a continuum.");
  };
  chain.operator()<MatrixSpectrum>();
  chain.operator()<MatrixStar>();
  m.def("matrix_particle_hole",real_args(&matrix_particle_hole),"a"_a,"b"_a,"vertex"_a,"temperature"_a,
        "atol"_a=1e-8,"rtol"_a=1e-5,"max_points"_a=100000,release,
        "Particle-hole correlation with V (A transpose tensor B) V dagger; last orbital index fastest.");
  m.def("matrix_particle_pair",real_args(&matrix_particle_pair),"a"_a,"b"_a,"vertex"_a,"temperature"_a,
        "atol"_a=1e-8,"rtol"_a=1e-5,"max_points"_a=100000,release,
        "Ordered particle-particle correlation with V (A tensor B) V dagger. Include exchange in V.");
  m.def("matrix_second_order",real_args(&matrix_second_order),"a"_a,"b"_a,"c"_a,"vertex"_a,"temperature"_a,
        "atol"_a=1e-8,"rtol"_a=1e-5,"max_points"_a=100000,release,
        "Dynamic diagram with V (A tensor B tensor C transpose) V dagger. Include interaction amplitudes in V.");
  m.def("matrix_fermion_boson",real_args(&matrix_fermion_boson),"a"_a,"b"_a,"vertex"_a,"temperature"_a,
        "static_weight"_a=nb::none(),"atol"_a=1e-8,"rtol"_a=1e-5,"max_points"_a=100000,release,
        "Contract the fermion-boson diagram with V and its adjoint. The static matrix uses the boson basis.");
#endif
}
