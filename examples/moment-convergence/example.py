import numpy as np
import zeleno as z

for e, beta, count, steps in np.loadtxt("input.dat"):
    n = int(count)
    s = z.Spectrum(poles=[z.Pole(e, 1.)])
    tau = np.linspace(0, beta, int(steps)+1)
    gt = [s.imaginary_time(t, beta) for t in tau]
    jump, = z.diagnose_jump(gt[0], gt[-1], 1.)
    assert jump.status == z.Status.passed
    gi = [1/(1j*z.matsubara(j, beta)-e) for j in range(-n, n)]
    forward = z.tau_to_iw(tau, gt, 0)
    two = z.iw_to_tau(gi, beta, 0., 1., e)
    four = z.iw_to_tau_moments(gi, beta, 0., [1., e, e**2, e**3])
    print(n, abs(forward-gi[n]), abs(two-gt[0]), abs(four-gt[0]))
