import numpy as np
import zeleno as z

a,b,e,w = np.loadtxt("input.dat")
unit = np.eye(4)
q = np.fliplr(np.diag([1.,-1.,-1.,1.]))
p = (unit+q)/2
host = (1-w)*p/(b-a)
right = z.MatrixSpectrum.from_bands([z.MatrixBand([a,b],[host,host])],
                                     [z.MatrixPole(e,w*p)])
s = right + right.particle_hole()
lo,hi = s.continuum_gaps()[0]
assert len(s.support()) == 4 and len(s.continuum_support()) == 2
assert len(s.gaps()) == 3 and len(s.poles_in(lo,hi)) == 2
np.testing.assert_allclose(s.moment(0),unit)
line = s.pole_weight(0,a)
bulk = s.continuum_weight(0,b)
occupied = s.restrict(-b,0)
rotated = s.nambu_rotated(np.pi/2)
print(s.weight(lo,hi)[0,0].real, line[0,3].real, bulk[0,3].real,
      occupied.moment(0)[0,3].real, rotated.pole_weight(0,a)[0,3].imag)
zero = right.only_poles().shifted(-e)
crossing = (zero + zero.particle_hole()).merge_poles()
anomalous = crossing.moment(0)[0,3]
print(len(crossing.poles), crossing.broadened(0,.1)[0,0].real,
      s.without_poles().moment(0)[0,0].real, anomalous.real, anomalous.imag)
