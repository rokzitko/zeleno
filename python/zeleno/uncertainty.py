"""Statistical errors for functions of means of independent bins."""
from dataclasses import dataclass
import numpy as np
from ._core import bath_pole


@dataclass(frozen=True)
class Jackknife:
    value: np.ndarray
    replicas: np.ndarray
    error: np.ndarray

    def covariance(self):
        """Real covariance; flattened real components followed by imaginary ones."""
        n = len(self.replicas)
        rows = self.replicas.reshape(n, -1)
        if np.iscomplexobj(rows):
            rows = np.column_stack((rows.real, rows.imag))
        deviations = rows - rows.mean(axis=0)
        return (n-1)/n * (deviations.T @ deviations)


def jackknife(estimator, *bins):
    """Apply estimator to paired bin means, deleting one whole bin at a time."""
    data = [np.asarray(b) for b in bins]
    if not data or any(b.ndim == 0 or len(b) < 2 or len(b) != len(data[0]) for b in data):
        raise ValueError("Supply at least two equally weighted, paired bins per input")
    if any(not np.isfinite(b).all() for b in data):
        raise ValueError("Nonfinite bin value")
    n = len(data[0])
    means = [b.mean(axis=0, dtype=np.result_type(b.dtype, np.float64)) for b in data]
    value = np.asarray(estimator(*means))
    replicas = np.stack([estimator(*(m + (m-b[j])/(n-1) for m,b in zip(means,data))) for j in range(n)])
    if replicas.shape[1:] != value.shape or not np.isfinite(value).all() or not np.isfinite(replicas).all():
        raise ValueError("Nonfinite or inconsistent estimator output")
    deviations = replicas - replicas.mean(axis=0)
    error = np.sqrt((n-1)/n * np.sum(np.abs(deviations)**2, axis=0))
    return Jackknife(value, replicas, error)


def jackknife_bath_pole(make_spectrum, lower, upper, *bins, normalization_tolerance=1e-10):
    """Track [energy, residue] in one fixed gap of each spectrum built from paired bin means."""
    def estimate(*means):
        pole = bath_pole(make_spectrum(*means), lower, upper, normalization_tolerance)
        if pole is None:
            raise ValueError("No isolated bath pole in the specified gap for a jackknife sample")
        return np.array([pole.energy, pole.weight.real])
    return jackknife(estimate, *bins)
