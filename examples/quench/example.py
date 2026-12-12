import numpy as np
from zeleno import Quench, Transition

q = Quench([Transition(*row) for row in np.loadtxt("input.dat")])
g = q.at(np.pi/4)
print(g.moment(0).real, -g(0).imag/np.pi)
