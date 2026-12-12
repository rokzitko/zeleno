from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
from triqs.gfs import MeshReFreqPts
from zeleno import Pole, Spectrum, RealFrequencyGF
from zeleno.triqs import Samples, from_triqs, to_triqs, read_archive, write_archive

w = np.loadtxt("input.dat")
s = Spectrum(poles=[Pole(0, 1)])
data = np.array([s(x+0.1j) for x in w])[:, None, None]
curve = RealFrequencyGF(w,data[:,0,0],eta=.1)
copy = from_triqs(to_triqs(curve),sampled=True,statistics=curve.statistics,eta=curve.eta)
np.testing.assert_array_equal(copy.values,curve.values)
with TemporaryDirectory() as tmp:
    path = Path(tmp) / "green.h5"
    samples = Samples(MeshReFreqPts(w), data)
    blocks = from_triqs(to_triqs({"up": samples, "down": samples}))
    np.testing.assert_array_equal(blocks["down"].data, data)
    write_archive(path, "G", blocks["up"])
    result = read_archive(path, "G")
    np.testing.assert_array_equal(result.points, w)
    print(len(result.points), np.max(abs(result.data-data)), result.data[2, 0, 0].imag)
