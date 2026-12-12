"""Copy single-mesh TRIQS 4 Green functions without interpolation or continuation."""
from copy import deepcopy
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from triqs.gfs import (BlockGf, Gf, MeshImFreq, MeshImTime, MeshReFreq,
                       MeshReFreqLog, MeshReFreqPts)
from h5 import HDFArchive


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


def from_triqs(g):
    """Take an independent copy. Block names and their order are retained."""
    if isinstance(g, BlockGf):
        return {key: from_triqs(block) for key, block in g}
    if not isinstance(g, Gf):
        raise TypeError("Expected a TRIQS Gf or BlockGf")
    return Samples(g.mesh, g.data, g.name)


def to_triqs(samples):
    """Return a new owning Gf or BlockGf."""
    if isinstance(samples, dict):
        if not samples or not all(isinstance(k, str) and isinstance(v, Samples) for k, v in samples.items()):
            raise ValueError("Expected a nonempty mapping of block names to Samples")
        return BlockGf(name_list=list(samples), block_list=[to_triqs(s) for s in samples.values()],
                       make_copies=False)
    if not isinstance(samples, Samples):
        raise TypeError("Expected Samples or a mapping of blocks")
    s = Samples(samples.mesh, samples.data, samples.name)
    return Gf(mesh=s.mesh, data=s.data, name=s.name)


def read_archive(path, key):
    """Read a native TRIQS Green function from an HDFArchive."""
    with HDFArchive(str(path), "r") as archive:
        return from_triqs(archive[key])


def write_archive(path, key, samples):
    """Create a new HDFArchive with a native Gf or BlockGf at the given key."""
    g = to_triqs(samples)
    if Path(path).exists():
        raise FileExistsError(path)
    with HDFArchive(str(path), "w") as archive:
        archive[key] = g
