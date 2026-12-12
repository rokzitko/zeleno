import numpy as np
import zeleno as z

w, a = np.loadtxt("input.dat").T
width = .2
step, = z.diagnose_thermal_mesh(w, width, half_width=1.)
print("# largest spacing / sigma:", step.value, step.status)
cell = z.nrg_convolve(w, a, width, z.Convolution.fermi_derivative)
smooth = z.thermal_convolve(w, a, width)
for x, y, v in zip(w, cell, smooth):
    print(x, y.real, v.real)
