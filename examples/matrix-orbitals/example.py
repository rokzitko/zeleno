import numpy as np
import zeleno as z

e0,e1,v,eta = np.loadtxt("input.dat")
hopping = np.array([[0,1j*v],[-1j*v,0]])
for w in np.arange(-128,129)/128:
    g0 = np.diag(1/(w+1j*eta-np.array([e0,e1])))
    g = z.matrix_dyson(g0,hopping).value
    a = z.damping(g)/np.pi
    if np.linalg.eigvalsh(a)[0] < -1e-13:
        raise ValueError("Check retarded sign and hopping phases")
    print(w,a[0,0].real,a[1,1].real,a[0,1].imag)
