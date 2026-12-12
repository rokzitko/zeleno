import numpy as np
from zeleno import jackknife

g, f = np.loadtxt("input.dat").T
single = jackknife(lambda x: x, g)
ratio = jackknife(lambda x, y: y/x, g, f)
print(single.error, ratio.value, ratio.error)
