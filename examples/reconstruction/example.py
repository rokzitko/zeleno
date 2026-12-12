import numpy as np
import zeleno as z

e, w, sd = np.loadtxt("input.dat").T
raw = z.Spectrum(poles=[z.Pole(x,y) for x,y in zip(e,w)])
fit = z.reconstruct_spectrum(raw, [1.,0.], sd, atol=1e-14)
for p, old, err in zip(fit.spectrum.poles, w, sd):
    print(p.energy, p.weight.real, (p.weight.real-old)/err)
