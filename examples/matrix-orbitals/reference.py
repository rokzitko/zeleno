import numpy as np

e0,e1,v,eta = np.loadtxt("input.dat")
e,u = np.linalg.eigh([[e0,1j*v],[-1j*v,e1]])
w = np.linspace(-1,1,257)
lines = eta/np.pi/((w[:,None]-e)**2+eta**2)
a = (u*lines[:,None,:]) @ u.conj().T
np.savetxt("reference.dat",np.c_[w,a[:,0,0].real,a[:,1,1].real,a[:,0,1].imag],
           header="omega A00 A11 ImA01",fmt="%.16g")
