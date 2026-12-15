# SPDX-License-Identifier: GPL-3.0-or-later
"""Shared semicircular bath and table format for the six worked cases."""
from pathlib import Path
import sys

import numpy as np
import zeleno as z
import aim


def _integer(x):
    if not np.isfinite(x) or x <= 0 or x != int(x):
        raise ValueError("Expected a positive integer mesh size")
    return int(x)


def matsubara(D, V, beta, count, panels):
    iw = z.matsubara_grid(_integer(count), beta, full=True)
    delta = [V**2*z.semicircle(v, D) for v in iw]
    return aim.Matsubara(z.MatsubaraGF(iw.imag, delta, beta), _integer(panels))


def real_axis(D, V, beta, W, m):
    m = _integer(m)
    w = (W/m)*np.arange(-m, m+1)
    delta = [V**2*z.semicircle(v, D) for v in w]
    return aim.RealAxis(z.RealFrequencyGF(w, delta), beta)


def cases(path, solve):
    for row in np.loadtxt(Path(path).with_name("input.dat"), ndmin=2):
        yield row, solve(*row)


def write(path, solve):
    for row, result in cases(path, solve):
        print("# steps", len(result.residuals), "residual", result.residuals[-1])
        g, s = result.g.values, result.sigma.values
        columns = np.broadcast_arrays(row[3], result.g.omega, g.real, g.imag, s.real, s.imag,
                                       result.n, result.n_ref, result.level)
        np.savetxt(sys.stdout, np.column_stack(columns), fmt="%.16g",
                   header="ed omega ReG ImG ReSigma ImSigma n n_ref level")
