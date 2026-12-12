from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
from triqs.gfs import MeshReFreqPts
from zeleno import Pole, Spectrum
from zeleno.triqs import Samples, read_archive, write_archive

w = np.loadtxt("input.dat")
s = Spectrum(poles=[Pole(0, 1)])
data = np.array([s(x+0.1j) for x in w])[:, None, None]
with TemporaryDirectory() as tmp:
    path = Path(tmp) / "green.h5"
    write_archive(path, "G", Samples(MeshReFreqPts(w), data))
    result = read_archive(path, "G")
    print(len(result.points), np.max(abs(result.data-data)), result.data[2, 0, 0].imag)
