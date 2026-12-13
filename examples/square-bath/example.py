import numpy as np
import zeleno as z

def square(n):
    x = (1-np.cos(np.linspace(0, np.pi, n+1)))/2
    a, b = np.ones(n), x[1:]
    for _ in range(12):
        a, b = (a+b)/2, np.sqrt(a*b)
    f = np.r_[2/np.pi**2, 1/(np.pi*a*np.log(4/x[1:]))]
    method = z.Interpolation.steffen
    right = z.Spectrum.from_bands([
        z.Band(x, f, interpolation=method, left_log=1),
        z.Band(x, f*np.log(4), interpolation=method)])
    return right + right.reflected()

if __name__ == "__main__":
    dos = square(2048)
    print("# moments", dos.moment(0).real, dos.moment(2).real)
    for w in np.loadtxt("input.dat", ndmin=1):
        g = dos(w)
        delta = z.hybridization(w, g).value
        print(w, dos.continuum(w).real, g.real, -delta.imag)
