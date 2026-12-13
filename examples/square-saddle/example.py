import numpy as np
import zeleno as z

for x, n in np.loadtxt("input.dat", ndmin=2):
    theta = np.linspace(0, np.pi, int(n)+1)
    u = x**((1+np.cos(theta))/2)
    f = 2/np.pi**2/np.sqrt((1+u)*(u+x))
    integrand = z.Band(u, f, -.5, -.5, z.Interpolation.steffen)
    rho = z.Spectrum.from_bands([integrand]).moment(0).real
    print(x, rho, 2/np.pi**2*np.log(4/x))
