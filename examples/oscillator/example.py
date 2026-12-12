import sys
import numpy as np
import zeleno as z

e,beta,c = np.loadtxt("input.dat")
s = z.Spectrum.from_poles([z.Pole(-e,-1), z.Pole(e,1)])
t = np.linspace(0,beta,513)
d = s.boson_time(t,beta,c)
b = z.Statistics.boson
iw = z.matsubara_grid(64,beta,b,full=True)
g = s(iw)
g[iw == 0] -= beta*c
back = z.tau_to_iw(t,d,[0,1,2],b)
np.testing.assert_allclose(back,g[64:67],rtol=0,atol=1.1e-5)
restored = z.iw_to_tau_moments(g,beta,t,[0,2*e,0,2*e**3],b)
np.testing.assert_allclose(restored,d,rtol=0,atol=2e-10)
print("# zero mode", g[64].real)
np.savetxt(sys.stdout, np.c_[t,s.boson_time(t,beta).real,d.real])
