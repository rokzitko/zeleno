# SPDX-License-Identifier: GPL-3.0-or-later
"""Paramagnetic Anderson impurity solvers. Energies are relative to mu, n is per spin."""
from dataclasses import dataclass

import numpy as np
import zeleno as z


@dataclass
class Solution:
    g: z.MatsubaraGF | z.RealFrequencyGF
    sigma: z.MatsubaraGF | z.RealFrequencyGF
    n: float
    n_ref: float             # Hartree term in sigma is U*n_ref
    level: float             # level entering the internal propagator's first moment
    residuals: list[float]


class Matsubara:
    """Full fermionic hybridization mesh and an even number of time panels."""

    def __init__(self, delta: z.MatsubaraGF, panels: int):
        if delta.statistics != z.Statistics.fermion or panels < 2 or panels % 2:
            raise ValueError("Expected fermions and a positive even number of time panels")
        self.omega, self.beta = delta.omega, delta.beta
        d = delta.values
        if not np.allclose(d, d[::-1].conj(), atol=1e-13, rtol=1e-12) or np.any(d.imag*self.omega > 0):
            raise ValueError("Expected a causal, conjugate-symmetric hybridization")
        self.inverse = 1j*self.omega - d
        self.tau = np.linspace(0, self.beta, panels+1)

    def sample(self, values):
        return z.MatsubaraGF(self.omega, values, self.beta)

    def bare(self, level):
        return self.sample(1/(self.inverse-level))

    def occupation(self, g, level):
        # Delta and the dynamic self-energy decay at least as 1/z.
        n = -z.iw_to_tau(g.values, self.beta, self.beta, 1, level).real
        if not 0 <= n <= 1:
            raise ValueError("Unphysical occupation; check the Matsubara cutoff and moments")
        return n

    def diagram(self, g, level):
        """Return the dynamic self-energy divided by U²."""
        t = g.to_tau(self.tau, [1, level]).values
        # Fermionic antiperiodicity: -g(-tau) = g(beta-tau), including one-sided limits.
        p = z.ImaginaryTimeGF(self.tau, t*t*t[::-1], self.beta)
        return p.to_iw(len(self.omega)//2).values


class RealAxis:
    """Continuous spectra on a uniform symmetric mesh, retarded boundary values."""

    def __init__(self, delta: z.RealFrequencyGF, beta: float):
        w = delta.omega
        if delta.statistics != z.Statistics.fermion or delta.eta != 0 or not 0 < beta < np.inf:
            raise ValueError("Expected fermionic boundary values (eta=0) and finite beta > 0")
        m = len(w)//2
        self.h = w[-1]/m
        if len(w) % 2 != 1 or self.h <= 0 or not np.allclose(
                w, self.h*np.arange(-m, m+1), rtol=0, atol=1e-14*w[-1]):
            raise ValueError("Expected a uniform grid from -W to W including zero")
        if np.any(delta.values.imag > 0):
            raise ValueError("Expected a causal hybridization")
        self.omega, self.inverse = w, w - delta.values
        self.f = np.array([z.fermi(e, 1/beta) for e in w])
        self.support = self.h*np.arange(-3*m, 3*m+1)

    def sample(self, values):
        return z.RealFrequencyGF(self.omega, values)

    def bare(self, level):
        if np.any(self.inverse == level):
            raise ValueError("Pole on the mesh; the real-axis solver requires a resolved continuum")
        return self.sample(1/(self.inverse-level))

    def _density(self, g):
        if g.eta != 0 or g.statistics != z.Statistics.fermion or not np.array_equal(g.omega, self.omega):
            raise ValueError("Expected fermionic boundary values on the hybridization mesh")
        a = -g.values.imag/np.pi
        a[[0, -1]] *= .5
        if np.any(a < -1e-13) or abs(self.h*a.sum()-1) > 1e-3:
            raise ValueError("Check causality, mesh, cutoff and missing discrete spectral weight")
        return a

    def occupation(self, g, level):
        # Center the Fermi factor using the canonical sum rule to preserve particle-hole symmetry.
        n = .5 + self.h*np.dot(self._density(g), self.f-.5)
        if not 0 <= n <= 1:
            raise ValueError("Unphysical occupation; refine the real-frequency mesh")
        return n

    def diagram(self, g, level):
        """Two linear convolutions per scattering channel, then the retarded Cauchy transform."""
        a = self._density(g)
        occupied, empty = a*self.f, a*self.f[::-1]

        def channel(x, y):
            return np.convolve(np.convolve(x, x), y[::-1])

        rho = self.h**2*(channel(occupied, empty) + channel(empty, occupied))
        return z.TransformPlan(z.Spectrum(self.support, rho)).evaluate(self.omega)


def _check(ed, U):
    if not np.isfinite(ed) or not 0 <= U < np.inf:
        raise ValueError("Expected finite ed and repulsive U >= 0")


def _noninteracting(axis, ed):
    g = axis.bare(ed)
    n = axis.occupation(g, ed)
    return Solution(g, axis.sample(np.zeros_like(g.values)), n, n, ed, [0.])


def _match(trial):
    # x parametrizes the auxiliary level ed + U*x on the physical branch.
    lo, hi = 0., 1.
    residuals = []
    for _ in range(60):
        x = (lo+hi)/2
        mismatch, value = trial(x)
        residuals.append(abs(mismatch))
        if abs(mismatch) <= 1e-11:
            return value, residuals
        if mismatch > 0:
            lo = x
        else:
            hi = x
    raise RuntimeError("Occupation matching failed on [ed, ed+U]")


def _hartree(axis, ed, U):
    def trial(x):
        level = ed + U*x
        g = axis.bare(level)
        n = axis.occupation(g, level)
        return n-x, (g, n, level)

    return _match(trial)


def sopt(axis, ed, U):
    """One second-order evaluation on self-consistent Hartree lines."""
    _check(ed, U)
    if U == 0:
        return _noninteracting(axis, ed)
    (ref, n0, level), residuals = _hartree(axis, ed, U)
    sigma = axis.sample(U*n0 + U**2*axis.diagram(ref, level))
    g = axis.bare(ed).dyson(sigma)
    return Solution(g, sigma, axis.occupation(g, ed+U*n0), n0, level, residuals)


def _ipt_trial(axis, bare, ed, U, x):
    level = ed + U*x
    ref = axis.bare(level)
    n0 = axis.occupation(ref, level)
    if not 0 < n0 < 1:
        raise ValueError("IPT needs a resolved, partially occupied auxiliary level")
    p = axis.diagram(ref, level)
    # At n=n0 the moment prefactor is one. Match the atomic pole at ed+U*(1-n).
    b = U*(1-n0-x)/(n0*(1-n0))
    sigma = axis.sample(U*n0 + U**2*p/(1-b*p))
    g = bare.dyson(sigma)
    n = axis.occupation(g, ed+U*n0)
    return n0-n, Solution(g, sigma, n, n0, level, [])


def ipt(axis, ed, U):
    """Interpolative self-energy with equal auxiliary and physical occupations."""
    _check(ed, U)
    if U == 0:
        return _noninteracting(axis, ed)
    bare = axis.bare(ed)
    result, residuals = _match(lambda x: _ipt_trial(axis, bare, ed, U, x))
    result.residuals = residuals
    return result


def born(axis, ed, U, mixing=.4, tol=1e-9, max_iter=150):
    """Self-consistent second Born, mixing the self-energy including its static term."""
    if not 0 < mixing <= 1 or not 0 < tol < np.inf or max_iter < 1:
        raise ValueError("Invalid mixing, tolerance or iteration limit")
    _check(ed, U)
    if U == 0:
        return _noninteracting(axis, ed)
    bare = axis.bare(ed)
    (_, n_ref, _), _ = _hartree(axis, ed, U)
    values = np.full_like(bare.values, U*n_ref)
    residuals = []
    for _ in range(max_iter):
        sigma = axis.sample(values)
        g = bare.dyson(sigma)
        level = ed + U*n_ref
        n = axis.occupation(g, level)
        target = U*n + U**2*axis.diagram(g, level)
        error = max(np.max(abs(target-values)), U*abs(n-n_ref))
        residuals.append(error)
        if error <= tol:
            return Solution(g, sigma, n, n_ref, level, residuals)
        values += mixing*(target-values)
        n_ref += mixing*(n-n_ref)
    raise RuntimeError(f"Second Born did not converge; residual {error:g}")
