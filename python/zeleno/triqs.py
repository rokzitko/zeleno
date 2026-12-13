"""Copy single-mesh TRIQS 4 Green functions without interpolation or continuation."""
from copy import deepcopy
from collections.abc import Mapping
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from triqs.gfs import (BlockGf, Gf, MeshImFreq, MeshImTime, MeshReFreq,
                       MeshReFreqLog, MeshReFreqPts)
from h5 import HDFArchive
from ._core import ImaginaryTimeGF, MatsubaraGF, RealFrequencyGF, Statistics


@dataclass
class Samples:
    """Literal mesh and values; trailing dimensions are in the original basis."""
    mesh: object
    data: np.ndarray
    name: str = ""

    def __post_init__(self):
        if not isinstance(self.mesh, (MeshImFreq, MeshImTime, MeshReFreq, MeshReFreqLog, MeshReFreqPts)):
            raise TypeError("Unsupported TRIQS mesh")
        self.mesh = deepcopy(self.mesh)
        self.data = np.array(self.data, copy=True)
        if self.data.ndim not in (1, 3) or len(self.mesh) != len(self.data):
            raise ValueError("Expected a scalar or matrix at each mesh point")
        if self.data.size == 0 or not np.isfinite(self.data).all():
            raise ValueError("Empty or nonfinite samples")
        if self.data.dtype not in (np.float64, np.complex128):
            raise TypeError("Expected double or complex double samples")

    @property
    def points(self):
        return np.array([p.value for p in self.mesh])


def from_triqs(g, *, sampled=False, statistics=None, eta=None, real_metadata=None):
    """Copy a Gf or ordered blocks. With sampled=True return scalar mesh-aware objects.

    Thermal meshes supply beta and statistics. Real meshes require explicit statistics
    and eta in sampled mode because TRIQS does not record these in a real mesh.
    For blocks supply common statistics and eta or a real_metadata mapping from
    every real-frequency block name to its (statistics, eta) pair.
    """
    common = statistics is not None or eta is not None
    if not sampled and (common or real_metadata is not None):
        raise ValueError("Physical metadata requires sampled=True")
    if isinstance(g, BlockGf):
        real = {key for key, block in g if isinstance(block.mesh, (MeshReFreq, MeshReFreqLog, MeshReFreqPts))}
        if real_metadata is not None:
            if common or not isinstance(real_metadata, Mapping) or set(real_metadata) != real:
                raise ValueError("Supply only real_metadata with exactly the real-frequency block names")
        elif common and not real:
            raise ValueError("Thermal metadata comes from the TRIQS mesh")
        result = {}
        for key, block in g:
            if key in real and sampled:
                stat, offset = (statistics, eta) if real_metadata is None else real_metadata[key]
                result[key] = from_triqs(block, sampled=True, statistics=stat, eta=offset)
            else:
                result[key] = from_triqs(block, sampled=sampled)
        return result
    if real_metadata is not None:
        raise ValueError("real_metadata requires a BlockGf")
    if not isinstance(g, Gf):
        raise TypeError("Expected a TRIQS Gf or BlockGf")
    s = Samples(g.mesh, g.data, g.name)
    if not sampled:
        return s
    if s.data.ndim != 1:
        raise ValueError("Sampled functions are scalar; use Samples for matrix targets")
    if isinstance(s.mesh, (MeshImFreq, MeshImTime)):
        if statistics is not None or eta is not None:
            raise ValueError("Thermal metadata comes from the TRIQS mesh")
        stat = {"Fermion": Statistics.fermion, "Boson": Statistics.boson}[str(s.mesh.statistic)]
        if isinstance(s.mesh, MeshImFreq):
            omega = [complex(p.value).imag for p in s.mesh]
            return MatsubaraGF(omega, s.data, s.mesh.beta, stat)
        t = s.points
        if not np.isclose(t[-1], s.mesh.beta, rtol=8*np.finfo(float).eps, atol=0):
            raise ValueError("TRIQS time grid does not reach beta")
        t[-1] = s.mesh.beta
        return ImaginaryTimeGF(t, s.data, s.mesh.beta, stat)
    if statistics is None or eta is None:
        raise ValueError("Real-frequency samples require statistics and eta")
    return RealFrequencyGF(s.points, s.data, statistics, eta)


def to_triqs(samples):
    """Build an owning Gf or BlockGf from Samples or scalar sampled objects without interpolation.

    Imaginary-time meshes must be uniform. A real TRIQS mesh retains the frequencies
    but does not store the imaginary offset or statistics.
    """
    if isinstance(samples, dict):
        types = (Samples, RealFrequencyGF, MatsubaraGF, ImaginaryTimeGF)
        if not samples or not all(isinstance(k, str) and isinstance(v, types) for k, v in samples.items()):
            raise ValueError("Expected a nonempty mapping of block names to samples")
        return BlockGf(name_list=list(samples), block_list=[to_triqs(s) for s in samples.values()],
                       make_copies=False)
    if isinstance(samples, RealFrequencyGF):
        return Gf(mesh=MeshReFreqPts(samples.omega), data=samples.values)
    if isinstance(samples, (MatsubaraGF, ImaginaryTimeGF)):
        stat = "Fermion" if samples.statistics == Statistics.fermion else "Boson"
        data = samples.values
        if isinstance(samples, MatsubaraGF):
            # TRIQS counts zero in the nonnegative half of a bosonic mesh.
            mesh = MeshImFreq(beta=samples.beta, statistic=stat, n_iw=(len(data)+1)//2)
        else:
            mesh = MeshImTime(beta=samples.beta, statistic=stat, n_tau=len(data))
            if not np.allclose(samples.tau, [p.value for p in mesh], rtol=8*np.finfo(float).eps, atol=0):
                raise ValueError("TRIQS MeshImTime requires a uniform time grid")
        return Gf(mesh=mesh, data=data)
    if not isinstance(samples, Samples):
        raise TypeError("Expected Samples or a mapping of blocks")
    s = Samples(samples.mesh, samples.data, samples.name)
    return Gf(mesh=s.mesh, data=s.data, name=s.name)


def read_archive(path, key, *, sampled=False, statistics=None, eta=None, real_metadata=None):
    """Read one native archive key, following the metadata conventions of from_triqs."""
    with HDFArchive(str(path), "r") as archive:
        return from_triqs(archive[key], sampled=sampled, statistics=statistics, eta=eta, real_metadata=real_metadata)


def write_archive(path, key, samples):
    """Create a new HDFArchive with a native Gf or BlockGf at the given key."""
    g = to_triqs(samples)
    if Path(path).exists():
        raise FileExistsError(path)
    with HDFArchive(str(path), "w") as archive:
        archive[key] = g
