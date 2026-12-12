import numpy as np
import zeleno as z

edge = z.PowerBand(0.,1.,-.5)
print("# mass, A(1/4), Im G(1/4):", edge.moment(0).real,
      edge.continuum(.25).real, edge(.25).imag)
for beta, static, omega in np.loadtxt("input.dat"):
    boson = z.Spectrum(poles=[z.Pole(omega,1.),z.Pole(-omega,-1.)])
    mid = boson.boson_time(beta/2,beta,static)
    iw0 = boson(0.)-beta*static
    np.testing.assert_allclose(edge.imaginary_time(beta,beta), -edge.occupation(1/beta))
    print(beta, edge.occupation(1/beta).real, mid.real, iw0.real)
