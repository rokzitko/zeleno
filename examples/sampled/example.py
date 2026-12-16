from pathlib import Path
from tempfile import TemporaryDirectory
import sys
import numpy as np
import zeleno as z

bare = z.read_gf("input.dat")
w = bare.omega
sigma = z.RealFrequencyGF(w,.25/(w+1j*bare.eta),eta=bare.eta)
g = bare.dyson(sigma)
np.testing.assert_allclose(bare.self_energy(g).values,sigma.values)
direct = bare.inverse() - g.inverse()
np.testing.assert_allclose(direct.values,sigma.values)
a = g.spectral_density()
print("# mass inside window", a.moment(0).real)

iw = z.matsubara_grid(64,8,full=True)
c = z.Conventions({"unit":"eV","spin":"per_spin","hartree":"absorbed"})
g0 = z.MatsubaraGF(iw.imag,1/iw,8,conventions=c)
gi = g0.dyson(z.MatsubaraGF(iw.imag,.25/iw,8,conventions=c))
np.testing.assert_allclose(g0.self_energy(gi).values,.25/iw)
weiss = (gi.inverse() + g0.self_energy(gi)).inverse()
np.testing.assert_allclose(weiss.values,g0.values)
gt = gi.to_tau(np.linspace(0,8,513),[1,0,.25,0])
with TemporaryDirectory() as tmp:
    path = Path(tmp)/"time.dat"
    z.write_gf(path,gt)
    restored = z.read_gf(path)
    c.require_compatible(restored.conventions)
    back = restored.to_iw(64)
    np.testing.assert_allclose(back.values,gi.values,rtol=0,atol=6e-6)
print("# occupation", -gt.values[-1].real)
np.savetxt(sys.stdout, np.c_[w,np.real(a.density),g.values.real,g.values.imag])
