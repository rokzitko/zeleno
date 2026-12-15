"""Build the C++ cases, compare full tables and check the physics on both axes."""
import argparse
from io import StringIO
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

import numpy as np
from numpy.testing import assert_allclose, assert_raises
import zeleno as z

import aim
import demo

root = Path(__file__).resolve().parent
solvers = (aim.sopt, aim.ipt, aim.born)


def limits():
    for axis in (demo.matsubara(1, .25, 16, 64, 256), demo.real_axis(1, .25, 16, 2, 256)):
        for solve in solvers:
            free = solve(axis, .08, 0)
            assert_allclose(free.sigma.values, 0, atol=0)
            assert_allclose(free.g.values, 1/(axis.inverse-.08), rtol=2e-15)
        with assert_raises(RuntimeError):
            aim.born(axis, -.2, .4, max_iter=1)
        with assert_raises(ValueError):
            aim.born(axis, -.2, .4, mixing=0)
    with assert_raises(ValueError):
        aim.RealAxis(z.RealFrequencyGF([-1, 0, 1], [-1j]*3, eta=.01), 16)
    with assert_raises(ValueError):
        aim.RealAxis(z.RealFrequencyGF([-1, .1, 1], [-1j]*3), 16)
    with assert_raises(ValueError):
        aim.sopt(demo.real_axis(1, .25, 16, .1, 64), -.2, .4)

    # Isolated level: the only energy e+e-e has weight f(e)[1-f(e)].
    beta, U = 6., .6
    axis = demo.matsubara(1, 0, beta, 128, 512)
    iw = 1j*axis.omega
    e = .17
    f = 1/(1+np.exp(beta*e))
    assert_allclose(axis.diagram(axis.bare(e), e), f*(1-f)/(iw-e), rtol=0, atol=2e-7)
    for solve in (aim.sopt, aim.ipt):
        atom = solve(axis, -U/2, U)
        assert_allclose(atom.sigma.values, U/2 + U**2/(4*iw), rtol=0, atol=2e-14)
    # Independent Boltzmann sum over the empty, two single and double occupations.
    ed = -.16
    one, two = np.exp(-beta*ed), np.exp(-beta*(2*ed+U))
    n = (one+two)/(1+2*one+two)
    atom = aim.ipt(axis, ed, U)
    assert_allclose(atom.n, n, rtol=0, atol=1e-9)
    assert_allclose(atom.g.values, (1-n)/(iw-ed)+n/(iw-ed-U), rtol=0, atol=1e-8)


def scattering_channels():
    # Enumerate triples directly for an asymmetric line shape with unit area.
    w, h, beta = np.arange(-3, 4)*.5, .5, 3.
    mass = np.array([0, .08, .33, .23, .09, .27, 0])
    f = 1/(1+np.exp(beta*w))
    rho = np.zeros(19)
    for i, j, k in np.ndindex(7, 7, 7):
        weight = f[i]*f[j]*(1-f[k]) + (1-f[i])*(1-f[j])*f[k]
        rho[i+j-k+6] += mass[i]*mass[j]*mass[k]*weight/h
    energies = np.arange(-9, 10)*h
    expected = [z.hilbert(energies, rho, v) for v in w]
    axis = aim.RealAxis(z.RealFrequencyGF(w, np.zeros_like(w)), beta)
    g = axis.sample(z.Spectrum(w, mass/h)(w))
    assert_allclose(axis.diagram(g, 0), expected, atol=2e-15, rtol=2e-14)


def programs(folder, tmp):
    exe = Path(tmp)/folder.name
    subprocess.run([os.environ.get("CXX", "c++"), "-std=c++20", "-O3",
                    "-I../../include", "example.cpp", "-o", exe], cwd=folder, check=True)

    def run(command):
        text = subprocess.check_output(command, cwd=folder, text=True)
        return np.loadtxt(StringIO(text))

    data = run([sys.executable, "example.py"])
    assert_allclose(run([exe]), data, rtol=2e-12, atol=2e-13, err_msg=folder.name)
    return data.reshape(2, -1, 9)


def fields(data):
    return data[:, 2]+1j*data[:, 3], data[:, 4]+1j*data[:, 5]


def check_solution(solve, axis, row, data):
    _, _, U, ed, *_ = row
    g, sigma = fields(data)
    n, n_ref, level = data[0, 6:]
    assert_allclose(data[:, 1], axis.omega, rtol=2e-15)
    assert_allclose(g, 1/(axis.inverse-ed-sigma), atol=2e-14, rtol=2e-14)
    assert_allclose(n, axis.occupation(axis.sample(g), ed+U*n_ref), rtol=0, atol=2e-14)
    if solve == aim.born:
        target = U*n + U**2*axis.diagram(axis.sample(g), level)
        assert_allclose(sigma, target, atol=1e-9, rtol=0)
        assert abs(U*(n-n_ref)) <= 1e-9
    elif solve == aim.ipt:
        assert abs(n-n_ref) <= 1e-11
    else:
        assert abs(level-ed-U*n_ref) <= U*1e-11
    if isinstance(axis, aim.Matsubara):
        assert_allclose(g, g[::-1].conj(), atol=1e-13, rtol=0)
        assert_allclose(sigma, sigma[::-1].conj(), atol=1e-13, rtol=0)
        assert np.all(axis.omega*g.imag <= 0) and np.all(axis.omega*sigma.imag <= 0)
        # The last pair still has O(omega_max^-2) corrections to each estimate.
        assert abs(sigma[-1].real-U*n_ref) < 3e-5
        assert abs(-axis.omega[-1]*sigma[-1].imag-U**2*n_ref*(1-n_ref)) < 6e-5
    else:
        assert max(g.imag.max(), sigma.imag.max()) <= 1e-13
        assert abs(axis.sample(g).spectral_density().moment(0)-1) < 1e-5
        mass = axis.sample(sigma).spectral_density().moment(0)
        assert abs(mass-U**2*n_ref*(1-n_ref)) < 2e-6
    if ed == -U/2:
        assert_allclose(n, .5, rtol=0, atol=1e-12)
        if isinstance(axis, aim.Matsubara):
            assert_allclose(g.real, 0, rtol=0, atol=1e-12)
        else:
            assert_allclose(g, -g[::-1].conj(), rtol=0, atol=1e-12)


def differences(iw, real, U):
    """Direct Matsubara result vs spectral integral over the real-frequency table."""
    w = 1j*iw.g.omega
    first = slice(len(w)//2, len(w)//2+16)
    g = real.g.spectral_density()(w[first])
    s = U*real.n_ref + real.sigma.spectral_density()(w[first])
    return np.array([abs(iw.n-real.n), max(abs(iw.g.values[first]-g)),
                     max(abs(iw.sigma.values[first]-s))])


def check_cases(tmp, refine, write):
    tables, symmetric = {}, {}
    for solve in solvers:
        name = solve.__name__
        results = {}
        for domain in ("iw", "real"):
            folder = root/f"{name}_{domain}"
            rows = np.loadtxt(folder/"input.dat")
            data = programs(folder, tmp)
            m = data.shape[1]//2
            indices = [0, 1, 7, 31] if domain == "iw" else [-128, -32, 0, 32, 128]
            tables[folder] = data[:, m+np.array(indices)].reshape(-1, 9)
            if name == "sopt":
                symmetric[domain] = data[0]
            elif name == "ipt":
                assert_allclose(data[0], symmetric[domain], rtol=0, atol=2e-13)
            make_axis = demo.matsubara if domain == "iw" else demo.real_axis
            results[domain] = []
            for row, block in zip(rows, data, strict=True):
                D, V, U, ed, beta, mesh, size = row
                axis = make_axis(D, V, beta, mesh, size)
                check_solution(solve, axis, row, block)
                g, s = fields(block)
                result = aim.Solution(axis.sample(g), axis.sample(s), *block[0, 6:], [])
                if refine:
                    fine = make_axis(D, V, beta, mesh*2 if domain == "iw" else mesh, size*2)
                    better = solve(fine, ed, U)
                results[domain].append((row[:5], result, better if refine else None))
        for (row, iw, fi), (other, real, fr) in zip(results["iw"], results["real"], strict=True):
            np.testing.assert_array_equal(row, other)
            U, ed = row[2:4]
            err = differences(iw, real, U)
            print(f"{name} ed={ed:g}: |dn|, max|dG|, max|dSigma| = {err}", flush=True)
            assert np.all(err < [6e-6, 6e-4, 7e-6])
            if refine:
                fine_err = differences(fi, fr, U)
                print("  refined:", fine_err, flush=True)
                assert np.all(fine_err < .5*err + 1e-13)
    for folder, table in tables.items():
        path = folder/"reference.dat"
        if write:
            np.savetxt(path, table, fmt="%.16g", header="ed omega ReG ImG ReSigma ImSigma n n_ref level")
        else:
            assert_allclose(table, np.loadtxt(path), rtol=2e-12, atol=2e-13, err_msg=folder.name)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--refine", action="store_true", help="repeat on doubled meshes in Python")
    parser.add_argument("--write", action="store_true", help="regenerate the six regression tables")
    args = parser.parse_args()
    limits()
    scattering_channels()
    with TemporaryDirectory() as tmp:
        check_cases(tmp, args.refine, args.write)
    print("All six cases passed.")
