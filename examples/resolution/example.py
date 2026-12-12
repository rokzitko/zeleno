import numpy as np
import zeleno as z

lines = [z.Pole(*row) for row in np.loadtxt("input.dat")]
x = np.arange(-6, 7)/4

def observable(p=lines, width=.5, method=z.Interpolation.linear, tail=False):
    a = z.broaden(p, x, width)
    s = z.Spectrum(x, a, interpolation=method)
    if tail:
        c = [0., 0., a[-1]*x[-1]**2]
        return -z.completed_transform(s, .5j, c).value.imag
    return -s(.5j).imag

ref = observable()
changes = z.resolution_scan(
    ref, binning=observable(z.bin_poles(lines, x)),
    interpolation=observable(method=z.Interpolation.steffen),
    broadening=observable(width=.65), exterior=observable(tail=True))
print(ref, *(r.shift for r in changes.values()))
