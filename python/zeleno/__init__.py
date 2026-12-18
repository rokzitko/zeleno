"""Green's functions for quantum many-body physics."""
from ._core import (
    GF, RealFrequencyGF, MatsubaraGF, ImaginaryTimeGF, Conventions, read_gf, write_gf,
    MatsubaraLayout, matsubara_grid, matsubara_values,
    DysonResult, DysonSeries, Finding, Interpolation, Kernel, Pole, Quench, Spectrum, Statistics, Status, TailEstimate,
    Band, bound_states, Transition, TwoTime, bin_poles, broaden, chain, diagnose_fermion, diagnose_quench,
    Component, Keldysh, RelativeTime, TimeWindow, diagnose_equal_time, diagnose_fdt, diagnose_window,
    Contour, ImaginaryBranch, volterra, langreth, contour_dyson, truncate_memory, diagnose_memory,
    dyson, fermi, fourier, hilbert, improved_self_energy, iw_to_tau,
    SelfEnergyScan, EstimatorComparison, scan_self_energy, compare_self_energy, spectral_self_energy,
    attainable_digits, diagnose_cancellation, hybridization, lattice_hybridization, bath_pole, bath_poles,
    PoleStatus, BathSeparation, separate_bath_poles,
    CompletedTransform, completed_transform,
    completed_occupation, completed_imaginary_time, completed_boson_time, iw_to_tau_moments, diagnose_jump, PowerBand,
    Reconstruction, reconstruct_spectrum, SpectralFit, fit_spectral_weights, TransformPlan, nrg_broaden_file,
    KKEndpoint, KramersKronigPlan, kramers_kronig, matsubara, self_energy, semicircle, tau_to_iw,
    LowEnergy, Suppression, diagnose_low_energy, low_energy, spectral_distance, suppression,
    PeakInterval, central_peak, negative_weight,
    SlopeFit, LowEnergyScan, LowEnergySecant, scan_low_energy, low_energy_secant,
    AdaptivePole, AdaptiveResult, AdaptiveRun, Convolution, Crossover, adaptive_broaden,
    adaptive_convolve, nrg_broaden, nrg_convolve, thermal_convolve, diagnose_thermal_mesh, z_average,
    LehmannResult, lehmann, matsubara_sum, matsubara_sum_product, bubble, convolve,
    gf_distance, moment_distance, wasserstein_distance, discretize, logarithmic_grid,
    JacobiChain, to_chain, gauss_quadrature,
    Compression, compress, check_causality, check_stieltjes, check_moments, check_samples, InverseZero, embedded_zeros,
    PickDisk, pick_disk, PickWitness, pick_witness,
    audit_impurity, check_friedel, check_joint, SpectralBounds, spectral_bounds, occupation_bounds,
    particle_hole, particle_pair, second_order, fermion_boson,
)
from . import _core


class ZelenoNumericalWarning(RuntimeWarning):
    """Unusual numerical scales: check input units, mesh precision and resolution."""


__version__: str = getattr(_core, "__version__")
build_info = {"version": __version__, "compiler": _core.__compiler__, "cxx_standard": 20,
              "eigen": hasattr(_core, "damping")}
from .io import NRGSpectrum, read_nrg_h5, read_tdnrg, read_bins, read_density, report_dict, format_report
from .io import read_spectrum, write_spectrum
from .uncertainty import (
    Jackknife, jackknife, jackknife_mean, jackknife_bath_pole, propagate, propagate_dyson,
    propagate_transform, propagate_low_energy, ResolutionShift, resolution_scan,
)

if hasattr(_core, "damping"):
    from ._core import (
        MatrixGF, MatrixBand, MatrixPole, MatrixSpectrum, matrix_bath_poles, matrix_bound_states,
        MatrixReconstruction, reconstruct_matrix_spectrum,
        MatrixBathSeparation, separate_matrix_bath_poles,
        MatrixCompletedTransform, matrix_completed_transform,
        matrix_completed_occupation, matrix_completed_imaginary_time, matrix_completed_boson_time,
        damping, matrix_dyson, project_damping, fit_tail, nambu_rotate,
        diagnose_conditioning, matrix_self_energy, matrix_improved_self_energy,
        matrix_hybridization, matrix_lattice_hybridization, MatrixEstimate,
        MatrixLehmannResult, matrix_lehmann,
        MatrixStar, BlockChain, matrix_star, matrix_discretize, matrix_to_chain,
        matrix_check_causality, matrix_check_moments, matrix_check_samples,
        matrix_check_joint, matrix_check_symmetry,
        matrix_particle_hole, matrix_particle_pair, matrix_second_order, matrix_fermion_boson,
        MatrixDysonResult, Projection, TailFit,
    )

from ._display import install_reprs as _install_reprs
_install_reprs(_core)
