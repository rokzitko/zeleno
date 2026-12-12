import sys
import numpy as np
import zeleno as z

poles = [z.Pole(e,m) for e,m in np.loadtxt("input.dat")]
w = np.arange(-512,513)/256
out = [w]
for k, width in [(z.Kernel.gaussian,.08), (z.Kernel.lorentzian,.08),
                 (z.Kernel.log_gaussian,.22)]:
    a = z.broaden(poles,w,width,k)
    print("#", k.name, "mass", z.Spectrum(w,a).moment(0).real)
    out.append(a.real)
np.savetxt(sys.stdout, np.column_stack(out))
