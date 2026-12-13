"""NRG kernel conventions, independent integrals and versioned raw spectra."""
import os
from pathlib import Path
import subprocess

import h5py
import mpmath as mp
import numpy as np
import pytest
import zeleno as z


@pytest.mark.parametrize("sigma", [.006,.2,1e6])
def test_thermal_continuation_irregular_complex_mesh(sigma):
    w = np.array([-1.,-.2,-.05,-1e-16,0.,1e-16,.05,.6,1.])
    y = np.array([3j,2.,-.3,1.,2j,.7j,2.1,-.4,-1.])
    # Independent high-precision ramp expansion. Double precision slope
    # jumps on either side of the central knots would lose the answer.
    with mp.workdps(55):
        x = list(map(mp.mpf,w))
        f = list(map(mp.mpc,y))
        slopes = [0]+[(b-a)/(r-l) for a,b,l,r in zip(f,f[1:],x,x[1:])]+[0]
        ref = [complex(v+sum((b-a)*sigma*mp.log1p(mp.exp(-abs(u-t)/sigma))
                             for a,b,t in zip(slopes,slopes[1:],x))) for u,v in zip(x,f)]
    np.testing.assert_allclose(z.thermal_convolve(w,y,sigma),ref,atol=2e-15,rtol=2e-15)
    np.testing.assert_allclose(z.thermal_convolve(w,np.ones(len(w)),sigma),1,atol=3e-16,rtol=0)


def test_thermal_mesh_and_cell_quadrature():
    w = [-1.,-.05,.05,1.]
    y = np.ones(4)
    assert z.nrg_convolve(w,y,.006,z.Convolution.fermi_derivative)[1].real > 20
    r, = z.diagnose_thermal_mesh(w,.006,.04)
    assert r.status == z.Status.inconclusive and r.frequency == 0
    assert r.value == pytest.approx(.1/.006)
    assert z.diagnose_thermal_mesh(w,.1,.04)[0].status == z.Status.passed
    with pytest.raises(ValueError):
        z.diagnose_thermal_mesh(w,.1,2)
    with pytest.raises(ValueError):
        z.thermal_convolve(w,y[:-1],.1)


def test_hybrid_area_and_zero_mode():
    # Integrate the output-frequency crossover for a line precisely at zero.
    # In units of omega0 its entire support is [-1, 1].
    with mp.workdps(45):
        area = 2*mp.quad(lambda u: mp.exp(-u*u)*(1-mp.exp(-(mp.log(u)/.4)**2)),
                         [0, 1])/mp.sqrt(mp.pi)
    w = np.linspace(-1., 1., 10001)
    values = z.nrg_broaden([z.Pole(0., 1.)], w, .4, .1, z.Crossover.output)
    assert abs(sum(values)*.0002-float(area)) < 2e-11
    assert .679 < area < .680
    poles = [z.Pole(e, v) for e, v in [(0., .2), (-.03, .4j), (.1, -.3j), (.21, .5)]]
    w = np.linspace(-8., 8., 80001)
    values = z.nrg_broaden(poles, w, .4, .1, z.Crossover.peak)
    assert abs(np.sum(values)*.0002-(.7+.1j)) < 2e-14


def test_shift_and_crossover_boundary():
    p = z.Pole(-.15, 1.+2j)
    w = [-.21, -.1, 0., .21]
    y = z.nrg_broaden([p], w, .5, .08, z.Crossover.peak, accumulation=.1)
    # Only the first frequency is strictly beyond the negative accumulation
    # point. The shifted line contributes nothing at |omega| <= a.
    def line(x, e):
        return p.weight*np.exp(-(np.log(x/e)/.5-.125)**2)/(.5*x*np.sqrt(np.pi))
    np.testing.assert_allclose(y, [line(.11,.05), 0., 0., 0.], rtol=3e-15)
    # Very close to the crossover 1-exp(-u^2) rounds to zero. At an
    # opposite-sign frequency the Gaussian is the only surviving term.
    x = np.nextafter(1., 0.)
    y = z.nrg_broaden([z.Pole(-1., 1.)], [x], .5, 1., z.Crossover.output)
    expected = -np.expm1(-(np.log(x)/.5)**2)*np.exp(-(x+1)**2)/np.sqrt(np.pi)
    np.testing.assert_allclose(y, [expected], rtol=2e-15, atol=0)


@pytest.mark.parametrize("alpha", [.3, .5])
def test_accumulation_shift_keeps_lines_outside_gap(alpha):
    # In the shifted coordinate s=|omega|-a a line at |e|>a is an ordinary
    # log-Gaussian of unit area. Integrate it on a uniform grid in log(s),
    # where the trapezoidal rule converges spectrally. Inside the gap the
    # density must vanish identically, also for a line just above a.
    a = .1
    for e in (a*(1+1e-4), 1.01*a, 1.1*a, -2*a):
        d, sign = abs(e)-a, np.sign(e)
        t = np.linspace(np.log(d)-14*alpha, np.log(d)+14*alpha, 4001)
        y = np.real(z.nrg_broaden([z.Pole(e, 1.)], sign*(a+np.exp(t)), alpha, 1e-6, z.Crossover.peak, a))
        assert abs(np.sum(y*np.exp(t))*(t[1]-t[0])-1) < 1e-12
        gap = sign*np.linspace(0., a, 101)
        np.testing.assert_array_equal(z.nrg_broaden([z.Pole(e, 1.)], gap, alpha, 1e-6, z.Crossover.peak, a), 0.)
    # A line inside the gap keeps the unshifted kernel on its half-axis.
    x = np.array([.03, .05, .2])
    np.testing.assert_allclose(z.nrg_broaden([z.Pole(.05, 1.)], x, alpha, 1e-6, z.Crossover.peak, a),
                               z.nrg_broaden([z.Pole(.05, 1.)], x, alpha, 1e-6, z.Crossover.peak), rtol=1e-15)


@pytest.mark.parametrize("kernel", [z.Convolution.gaussian, z.Convolution.fermi_derivative])
def test_discrete_final_pass(kernel):
    x = np.array([-4., -1., -.02, .01, .04, 1., 2.])
    v = np.array([4, 3, 0, 1+2j, 0, 0, -1])
    result = np.array(z.nrg_convolve(x, v, .01, kernel))
    # Boundary values and both points at exactly 100 sigma are copied.
    np.testing.assert_array_equal(result[[0,1,-2,-1]], v[[0,1,-2,-1]])
    u = (x[2:5]-.01)/.01
    k = (np.exp(-u**2/2)/np.sqrt(2*np.pi) if kernel == z.Convolution.gaussian
         else 1/(4*np.cosh(u/2)**2))
    np.testing.assert_allclose(result[2:5], (1+2j)*3*k, rtol=3e-15)
    with pytest.raises(ValueError):
        z.nrg_convolve(x[::-1], v, .01, kernel)


def write_spectrum(path, twist, imaginary=True):
    with h5py.File(path, "w") as f:
        f["spectrum_version"] = [1]
        f["adaptive"] = [1]
        f["imaginary"] = [int(imaginary)]
        f["averaged_runs"] = [1]
        f["spectrum"] = np.bytes_("test_spectrum")
        f["run"] = [twist, 2., .1, 1.]
        # The lowest ordinary bin includes the exact-zero contribution.
        joint = np.array([[-.16, .32, .35, -.03], [.05, .2, .15, .02], [.05, .8, .25, -.04]])
        joint[:,2:] *= 2*twist
        f["sensitivity/bins"] = joint[:, :3+imaginary]
        f["sensitivity/elastic"] = np.array([.25, .05])[:1+imaginary]
        ordinary = np.array([[1e-10, .25, .05], [.05, .4*2*twist, -.02*2*twist], [-.16, .35*2*twist, -.03*2*twist]])
        f["bins"] = ordinary[:, :2+imaginary]


@pytest.mark.parametrize("imaginary", [False, True])
def test_hdf5_views_and_adaptive_widths(tmp_path, imaginary):
    path = tmp_path/"spec.h5"
    records = []
    for twist in (.25, .75):
        write_spectrum(path, twist, imaginary)
        records.append(z.read_nrg_h5(path))
    assert records[0].name == "test_spectrum"
    assert records[0].run == (.25, 2., .1, 1.)
    assert records[0].imaginary == imaginary
    poles = z.z_average([r.ordinary.poles for r in records])
    assert abs(z.Spectrum(poles=poles).moment(0)-1.) < 2e-16
    runs = [r.adaptive for r in records]
    result = z.adaptive_broaden(runs, [.05, 0., -.16], 1.)
    assert result.elastic == .25+imaginary*.05j
    # At the pole the modified log kernel has height exp(-b^2/16)/(b |e| sqrt(pi)).
    def height(b, e):
        return np.exp(-b*b/16)/(b*e*np.sqrt(np.pi))
    positive = (.15+imaginary*.02j)*height(.1,.05) + (.25-imaginary*.04j)*height(.4,.05)
    negative = (.35-imaginary*.03j)*height(.16,.16)
    np.testing.assert_allclose(result.density, [positive, 0., negative], rtol=2e-15)
    with pytest.raises(ValueError, match="uniformly spaced"):
        z.adaptive_broaden(runs[:1]*2, [0.], 1.)
    with h5py.File(path, "r+") as f:
        f["run"][2] = .2
    with pytest.raises(ValueError, match="Incompatible"):
        z.adaptive_broaden([runs[0], z.read_nrg_h5(path).adaptive], [0.], 1.)


def test_empty_averaged_spectrum(tmp_path):
    path = tmp_path/"avg.h5"
    with h5py.File(path, "w") as f:
        f["spectrum_version"] = [1]
        f["adaptive"] = [0]
        f["imaginary"] = [0]
        f["averaged_runs"] = [8]
        f["spectrum"] = np.bytes_("test_spectrum")
        f["bins"] = np.empty((0, 2))
    record = z.read_nrg_h5(path)
    assert record.averaged_runs == 8
    assert record.ordinary.poles == []
    assert record.adaptive is None and record.run is None


@pytest.mark.parametrize("key, value", [
    ("spectrum_version", [2]), ("adaptive", [2]), ("imaginary", [0]), ("imaginary", [1.5]),
    ("averaged_runs", [2]), ("bins", [[1., np.nan, 0.]]), ("run", None), ("run", [1., 1., .1, 1.]),
    ("sensitivity/bins", [[0., .2, 1., 0.]]), ("sensitivity/bins", [[.3, .001, 1., 0.]]),
    ("sensitivity/bins", [[.3, 6., 1., 0.]]), ("sensitivity/elastic", [0.]),
])
def test_invalid_hdf5(tmp_path, key, value):
    path = tmp_path/"bad.h5"
    write_spectrum(path, .5)
    with h5py.File(path, "r+") as f:
        del f[key]
        if value is not None:
            f[key] = value
    with pytest.raises(ValueError):
        z.read_nrg_h5(path)


@pytest.mark.parametrize("kernel", [z.Convolution.gaussian, z.Convolution.fermi_derivative])
def test_adaptive_convolution_converges_to_continuous_integral(kernel):
    runs = [z.AdaptiveRun(.5, 2., .1, 1., "test", True, [z.AdaptivePole(.1, .04, 1.)], .2j)]
    x = np.array([0., .1, .15])
    # Change variables from energy to the Gaussian coordinate of the log
    # peak; this reference has no discretization in the energy domain.
    with mp.workdps(45):
        sigma, b = mp.mpf(".03"), mp.mpf(".02")
        def k(u):
            if kernel == z.Convolution.gaussian:
                return mp.exp(-u*u/2)/mp.sqrt(2*mp.pi)
            return 1/(2+2*mp.cosh(u))
        def target(w):
            def f(t):
                e = mp.mpf(".1")*mp.exp(b*t+b*b/4)
                return k((w-e)/sigma)*mp.exp(-t*t)/mp.sqrt(mp.pi)
            return complex((mp.quad(f, [-12, 0, 12])+.2j*k(w/sigma))/sigma)
        ref = np.array([target(w) for w in x])
    errors = []
    for refinement in (1, 2, 4):
        y = np.array(z.adaptive_convolve(runs, x, .5, .03, kernel, refinement))
        np.testing.assert_allclose(y.imag, ref.imag, rtol=4e-15)
        errors.append(np.max(abs(y.real-ref.real)))
    # Linear interpolation of a resolved line: halving the log step gives
    # quadratic convergence. The elastic term needs no mesh refinement.
    assert errors[2] < errors[1]/3.99 < errors[0]/3.99**2 < 2e-5


@pytest.mark.skipif("ZELENO_NRG_BROADEN" not in os.environ, reason="optional NRG Ljubljana executable")
def test_against_nrg_ljubljana(tmp_path):
    executable = Path(os.environ["ZELENO_NRG_BROADEN"]).resolve()
    x = np.unique(np.r_[np.linspace(-.3, .3, 121), -.16, -.01, 0., .05, .1])
    np.savetxt(tmp_path/"mesh", np.column_stack((x, np.zeros_like(x))))
    records = []
    for i, twist in enumerate((.25, .75), start=1):
        folder = tmp_path/str(i)
        folder.mkdir()
        write_spectrum(folder/"spec.h5", twist)
        records.append(z.read_nrg_h5(folder/"spec.h5"))
    poles = z.z_average([r.ordinary.poles for r in records])
    runs = [r.adaptive for r in records]

    def check(values, options, *ratio):
        for component, expected in [("-2", np.real(values)), ("-3", np.imag(values))]:
            cmd = [executable, "-L", "mesh", component, *options, "spec.h5", "2", ".4", ".1", *ratio]
            subprocess.run(cmd, check=True, cwd=tmp_path)
            mesh, actual = np.loadtxt(tmp_path/"spec.dat").T
            np.testing.assert_array_equal(mesh, x)
            # Different order of accumulation and log-grid arithmetic.
            np.testing.assert_allclose(actual, expected, rtol=3e-12, atol=3e-13)

    for mode in (z.Crossover.peak, z.Crossover.output):
        flags = ["--fixed-width"] + (["-n"] if mode == z.Crossover.peak else [])
        y = z.nrg_broaden(poles, x, .4, .1, mode)
        check(y, flags, "1")
        check(z.nrg_broaden(poles, x, .4, .1, mode, .02), flags+["-a", ".02"], "1")
        y = z.nrg_convolve(x, y, .03, z.Convolution.gaussian)
        y = z.nrg_convolve(x, y, .05, z.Convolution.fermi_derivative)
        check(y, flags+["-f", ".3", "-x", ".5"], "1")
    check(z.adaptive_broaden(runs, x, .4).density, [])
    for flag, kernel in [("-f", z.Convolution.gaussian), ("-x", z.Convolution.fermi_derivative)]:
        check(z.adaptive_convolve(runs, x, .4, .03, kernel), [flag, ".3"])
