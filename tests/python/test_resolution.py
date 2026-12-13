"""Regression cases for extreme but representable scales."""
import warnings

import mpmath as mp
import numpy as np
import pytest
import zeleno as z


@pytest.mark.parametrize("kernel", [z.Convolution.gaussian, z.Convolution.fermi_derivative])
def test_nearly_elastic_line(kernel):
    # Unit mass in the logarithmic Gaussian coordinate, b = .02.
    for e in (1e-12, -1e-18, 1e-30):
        run = z.AdaptiveRun(.5,2.,1.,1.,"test",False,[z.AdaptivePole(e,.04,1.)])
        with mp.workdps(45):
            def f(t):
                u = 1-e*mp.exp(mp.mpf(".02")*t+mp.mpf(".0001"))
                k = (mp.exp(-u*u/2)/mp.sqrt(2*mp.pi) if kernel == z.Convolution.gaussian
                     else 1/(2+2*mp.cosh(u)))
                return k*mp.exp(-t*t)/mp.sqrt(mp.pi)
            ref = float(mp.quad(f,[-8,0,8]))
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            v = z.adaptive_convolve([run],[1.],.5,1.,kernel,4)[0]
        # Piecewise-linear auxiliary grid, step .005/4 in log energy.
        assert abs(v/ref-1) < 3e-7
        assert len(caught) == int(abs(e) < 1e-13)
        if caught:
            assert caught[0].category is z.ZelenoNumericalWarning
