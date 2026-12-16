from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
import zeleno as z

bands = [z.Band([a,b],[y,y]) for a,b,y in np.loadtxt("input.dat")]
s = z.Spectrum.from_bands(bands)
with TemporaryDirectory() as tmp:
    path = Path(tmp)/"bands.txt"
    c = z.Conventions({"unit":"eV","quantity":"density","spin":"per_spin"})
    z.write_spectrum(path, s, metadata=c)
    t, labels = z.read_spectrum(path, with_metadata=True, expected=c)
    assert labels["unit"] == "eV" and t.support() == s.continuum_support()
lo, hi = s.gaps()[0]
v = 1.
p, = z.bound_states(0, v*v*t, lo, hi)
print(lo, hi, s.moment(0).real, s.occupation(0).real, t(.5).real, p.energy, p.weight.real)
