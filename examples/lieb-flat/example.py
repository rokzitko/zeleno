import numpy as np
import zeleno as z

def lieb(n):
    v = 1/np.sqrt(2)
    t = (1-np.cos(np.linspace(0, np.pi, n+1)))/2
    bands = []
    for lo, hi in [(0,v), (v,1)]:
        e = lo*(1-t) + hi*t
        x = 2*abs(e-v)*(e+v)
        a, b = np.ones_like(x), x
        for _ in range(12):
            a, b = (a+b)/2, np.sqrt(a*b)
        f = 4*e/3 * (2/np.pi**2)
        i = x > 0
        f[i] = 4*e[i]/(3*np.pi*a[i]*np.log(4/x[i]))
        method = z.Interpolation.steffen
        bands.append(z.Band(e, f, interpolation=method,
                            left_log=int(lo == v), right_log=int(hi == v)))
        bands.append(z.Band(e, f*np.log(2/((hi-lo)*(e+v))), interpolation=method))
    upper = z.Spectrum.from_bands(bands)
    return upper + upper.reflected() + z.Spectrum.from_poles([z.Pole(0, 1/3)])

if __name__ == "__main__":
    dos = lieb(1024)
    print("# moments", dos.moment(0).real, dos.moment(2).real)
    for t in np.loadtxt("input.dat", ndmin=1):
        beta = 1/t
        mobile = dos.without_poles()
        print(t, -mobile.imaginary_time(beta/2, beta).real,
              -dos.imaginary_time(beta/2, beta).real, -np.pi*t*dos(1j*np.pi*t).imag)
