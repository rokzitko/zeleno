import numpy as np
import zeleno as z

a = np.array([[1,-1j],[1j,1]])
b = np.ones((2,2))
x = z.MatrixSpectrum(poles=[z.MatrixPole(-1,a)])
y = z.MatrixSpectrum(poles=[z.MatrixPole(2,b)])
for q in np.loadtxt("input.dat"):
    v = np.array([[1,0,1j*q,0]])
    u = np.array([[1,1j*q,0,0,0,0,0,0]])
    ph = z.matrix_particle_hole(x,y,v,0)
    pp = z.matrix_particle_pair(y,y,v,0)
    mix = z.matrix_fermion_boson(y,y,v,0)
    sigma = z.matrix_second_order(y,y,x,u,0)
    print(q,*(s.moment(0)[0,0].real for s in (ph.spectrum,pp.spectrum,mix,sigma)))
