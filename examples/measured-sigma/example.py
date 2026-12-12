import numpy as np
import zeleno as z

w,r,i = np.loadtxt("input.dat").T
sigma = r+1j*i
widths = np.arange(1,17)/64
linear = z.scan_low_energy(w,sigma,widths,.001)
cubic = z.scan_low_energy(w,sigma,widths,.001,z.SlopeFit.cubic)
for a,b in zip(linear.fits,cubic.fits):
    print(a.half_width,a.z,b.z,a.damping,b.rms_residual)
for f in z.diagnose_low_energy(w,sigma,.0625,.25,.005,.0015):
    print("#", f.test, f.status.name, f.note)
