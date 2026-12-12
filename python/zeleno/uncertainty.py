"""Paired statistical errors and changes under controlled variations of resolution."""
from dataclasses import dataclass
import numpy as np
from . import _core


def _center(rows):
    # An exactly constant result should have zero error even for many bins.
    shifted = rows.astype(np.result_type(rows.dtype, np.float64), copy=False)
    shifted = shifted - shifted[0]
    return shifted - shifted.mean(axis=0)


@dataclass(frozen=True)
class Jackknife:
    """Full estimate, paired delete-one replicas (bin axis first) and componentwise standard errors."""
    value: np.ndarray
    replicas: np.ndarray
    error: np.ndarray

    def covariance(self) -> np.ndarray:
        """Real covariance; flattened real components followed by imaginary ones."""
        n = len(self.replicas)
        rows = self.replicas.reshape(n, -1)
        if np.iscomplexobj(rows):
            rows = np.column_stack((rows.real, rows.imag))
        deviations = _center(rows)
        with np.errstate(over="raise", invalid="raise"):
            return (n-1)/n * (deviations.T @ deviations)


def _evaluate(estimator, inputs, n):
    # Copy results in case the estimator reuses its output buffer.
    value = np.array(estimator(*(f(None) for f in inputs)))
    replicas = np.stack([np.array(estimator(*(f(j) for f in inputs))) for j in range(n)])
    if replicas.shape[1:] != value.shape or not np.isfinite(value).all() or not np.isfinite(replicas).all():
        raise ValueError("Nonfinite or inconsistent estimator output")
    with np.errstate(over="raise", invalid="raise"):
        error = np.sqrt((n-1)/n) * np.hypot.reduce(np.abs(_center(replicas)), axis=0)
    return Jackknife(value, replicas, error)


def _means(bins):
    if np.iscomplexobj(bins):
        real, imag = _means(bins.real), _means(bins.imag)
        return lambda j: real(j) + 1j*imag(j)
    data = bins.astype(np.result_type(bins.dtype, np.float64), copy=False)
    n = len(data)
    # Neumaier summation, retaining the correction through the deletion.
    total = correction = np.zeros(data.shape[1:], dtype=data.dtype)

    def add(x):
        s = total + x
        residual = np.where(np.abs(total) >= np.abs(x), (total-s)+x, (x-s)+total)
        return s, correction + residual

    for row in data:
        total, correction = add(row)

    def mean(j):
        if j is None:
            return (total+correction)/n
        s, c = add(-data[j])
        return (s+c)/(n-1)
    return mean


def jackknife(estimator, *bins) -> Jackknife:
    """Apply estimator to paired bin means, deleting one whole bin at a time."""
    data = [np.asarray(b) for b in bins]
    if not data or any(b.ndim == 0 or len(b) < 2 or len(b) != len(data[0]) for b in data):
        raise ValueError("Supply at least two equally weighted, paired bins per input")
    if any(not np.isfinite(b).all() for b in data):
        raise ValueError("Nonfinite bin value")
    with np.errstate(over="raise", invalid="raise"):
        return _evaluate(estimator, [_means(b) for b in data], len(data[0]))


def jackknife_mean(bins) -> Jackknife:
    """Keep the full and delete-one means for subsequent paired propagation."""
    return jackknife(lambda x: x, bins)


def propagate(estimator, *inputs) -> Jackknife:
    """Apply a function to paired Jackknife results and fixed arguments."""
    counts = {len(x.replicas) for x in inputs if isinstance(x, Jackknife)}
    if len(counts) != 1 or min(counts) < 2:
        raise ValueError("Expected paired Jackknife results with the same number of replicas")

    def sample(x):
        if isinstance(x, Jackknife):
            return lambda j: x.value if j is None else x.replicas[j]
        return lambda j: x
    return _evaluate(estimator, [sample(x) for x in inputs], counts.pop())


def propagate_dyson(g0, other, *, inverse: bool = False, matrix: bool = False) -> Jackknife:
    """Compute G (inverse=False) or Sigma (inverse=True) on a common mesh."""
    if matrix and not hasattr(_core, "matrix_dyson"):
        raise ImportError("Matrix Dyson propagation requires Eigen")
    if matrix:
        solve = _core.matrix_self_energy if inverse else _core.matrix_dyson
    else:
        solve = _core.self_energy if inverse else _core.dyson

    def evaluate(a, b):
        a, b = np.asarray(a), np.asarray(b)
        if a.shape != b.shape or not a.size:
            raise ValueError("Expected matching nonempty Dyson inputs")
        if matrix and (a.ndim not in (2,3) or a.shape[-2] != a.shape[-1]):
            raise ValueError("Expected a square matrix or a trace of square matrices")
        if not matrix and a.ndim > 1:
            raise ValueError("Use matrix=True for matrix Dyson inputs")
        shape = a.shape[:-2] if matrix else a.shape
        out = np.empty(a.shape, complex)
        for i in np.ndindex(shape):
            out[i] = solve(a[i], b[i]).value
        return out
    return propagate(evaluate, g0, other)


def propagate_transform(energy, density, frequencies, *, interpolation=_core.Interpolation.linear,
                        coefficients=None, constant=0.) -> Jackknife:
    """Propagate a scalar continuum and optional exterior density through its Cauchy transform."""
    w = np.asarray(frequencies)
    if w.ndim != 1 or not w.size:
        raise ValueError("Expected a nonempty frequency vector")

    def evaluate(y, tail, static):
        s = _core.Spectrum(energy, y, interpolation=interpolation)
        if tail is None:
            return [static+s(v) for v in w]
        return [_core.completed_transform(s, v, tail, static).value for v in w]
    return propagate(evaluate, density, coefficients, constant)


def propagate_low_energy(omega, sigma, half_width: float, fit=_core.SlopeFit.linear) -> Jackknife:
    """Propagate a fixed-window fit, returning [Z, damping] and their joint statistics."""
    def evaluate(values):
        r = _core.low_energy(omega, values, half_width, fit)
        return [r.z, r.damping]
    return propagate(evaluate, sigma)


@dataclass(frozen=True)
class ResolutionShift:
    """Change from a reference, largest magnitude, its index and optional paired statistical error."""
    shift: np.ndarray
    maximum: float
    index: tuple
    error: np.ndarray | None


def resolution_scan(reference, **variants) -> dict[str, ResolutionShift]:
    """Compare named alternatives to one reference, retaining paired errors of the shifts."""
    def difference(a, b):
        a, b = np.asarray(a), np.asarray(b)
        if a.shape != b.shape or not a.size:
            raise ValueError("Expected nonempty, matching observable shapes")
        return np.subtract(b, a, dtype=np.result_type(a, b, np.float64))

    if not variants:
        raise ValueError("Supply at least one resolution variant")
    results = {}
    for name, alternative in variants.items():
        if isinstance(reference, Jackknife) or isinstance(alternative, Jackknife):
            paired = propagate(difference, reference, alternative)
            shift, error = paired.value, paired.error
        else:
            shift, error = difference(reference, alternative), None
        magnitude = np.abs(shift)
        if not np.isfinite(magnitude).all():
            raise ValueError("Nonfinite resolution shift")
        index = np.unravel_index(magnitude.argmax(), magnitude.shape)
        results[name] = ResolutionShift(shift, float(magnitude[index]), index, error)
    return results


def jackknife_bath_pole(make_spectrum, lower, upper, *bins, normalization_tolerance=1e-10) -> Jackknife:
    """Track [energy, residue] in one fixed gap of each spectrum built from paired bin means."""
    def estimate(*means):
        pole = _core.bath_pole(make_spectrum(*means), lower, upper, normalization_tolerance)
        if pole is None:
            raise ValueError("No isolated bath pole in the specified gap for a jackknife sample")
        return np.array([pole.energy, pole.weight.real])
    return jackknife(estimate, *bins)
