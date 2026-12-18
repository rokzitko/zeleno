import numpy as np
import zeleno as z

s = z.Spectrum.from_poles([z.Pole(-1,.5),z.Pole(1,.5)])
moments = [s.moment(k) for k in range(3)]
assert all(p.status == z.Status.passed for p in z.check_moments(moments,(-1,1)))
assert z.check_moments(moments,(-.9,.9))[-1].status == z.Status.failed
d = z.pick_disk([1j],[-.5j],3j)
assert abs(d.center+7j/30) < 1e-15 and abs(d.radius-1/15) < 1e-15
for y, error in np.loadtxt("input.dat"):
    points, values = [1j,3j], [-.5j,1j*y]
    p = z.check_causality(points,values,[error,error])
    w = z.pick_witness(points,values,[error,error])
    assert abs(w.value-p.value) < 1e-15 and (w.status == z.Status.failed) == (y == -.1)
    h = z.check_stieltjes([1,3],values,1,[error,error])[-1]
    assert abs(h.value-(-3*y-.5)/4) < 1e-15 and (h.status == z.Status.failed) == (y == -.1)
    joint = z.check_joint(points,values,moments,errors=[error,error])[-1]
    obs = z.check_samples(z.GF(s),[0,*points],[0,*values])
    print(y,p.value,obs[-1].value,int(p.status == z.Status.failed),
          int(p.status == z.Status.inconclusive),int(joint.status == z.Status.failed))
