"""Green's functions for quantum many-body physics."""
from ._core import (
    DysonResult, Finding, Interpolation, Kernel, Pole, Quench, Spectrum, Statistics, Status, TailEstimate,
    Transition, TwoTime, broaden, chain, diagnose_fermion, diagnose_quench,
    dyson, fermi, fourier, hilbert, improved_self_energy, iw_to_tau,
    diagnose_cancellation, hybridization, lattice_hybridization, bath_pole, bath_poles,
    kramers_kronig, matsubara, self_energy, semicircle, tau_to_iw,
    LowEnergy, Suppression, diagnose_low_energy, low_energy, spectral_distance, suppression,
    AdaptivePole, AdaptiveResult, AdaptiveRun, Convolution, Crossover, adaptive_broaden,
    adaptive_convolve, nrg_broaden, nrg_convolve, z_average,
)
from . import _core
from .io import NRGSpectrum, read_nrg_h5, read_tdnrg, read_bins, read_density, report_dict, format_report
from .uncertainty import Jackknife, jackknife, jackknife_bath_pole

if hasattr(_core, "damping"):
    from ._core import (
        MatrixPole, MatrixSpectrum, matrix_bath_poles,
        damping, matrix_dyson, project_damping, fit_tail, nambu_rotate,
        diagnose_conditioning, matrix_self_energy, matrix_improved_self_energy,
        matrix_hybridization, matrix_lattice_hybridization, MatrixEstimate,
        MatrixDysonResult, Projection, TailFit,
    )
