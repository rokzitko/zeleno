"""Independent references, including complex residues and nonuniform meshes."""
import json
import math
import mpmath as mp
import numpy as np
import pytest
import zeleno as z


@pytest.mark.parametrize("frequency", [1e-14j, 0.1+1e-12j, -0.07-0.1j, 1e4j, -1e10+1j])
def test_complex_continuum(frequency):
    x = [-3., -0.07, -1e-12, 0., 1e-10, 0.1, 0.7]
    y = [0., 0.5j, 1., 2.5, 1+0.3j, -0.2j, 0.]
    with mp.workdps(75):
        v = mp.mpc(frequency)
        expected = 0
        for a, b, u, w in zip(x, x[1:], y, y[1:]):
            a, b, u, w = mp.mpf(a), mp.mpf(b), mp.mpc(u), mp.mpc(w)
            slope = (w-u)/(b-a)
            expected += (u+slope*(v-a))*(mp.log(v-a)-mp.log(v-b)) - (w-u)
    assert z.hilbert(x, y, frequency) == pytest.approx(complex(expected), rel=5e-14, abs=1e-24)


def test_semicircular_dos_and_chain_band_edges():
    # E=cos(theta) removes both inverse square-root endpoints.
    with mp.workdps(50):
        for v in [1.01+0.002j, -2+0.2j, -0.32-0.3j]:
            expected = mp.quad(lambda t: 1/(v-mp.cos(t)), [0, mp.pi])/mp.pi
            semi = 2*mp.quad(lambda t: mp.sin(t)**2/(v-mp.cos(t)), [0, mp.pi])/mp.pi
            assert z.chain(v) == pytest.approx(complex(expected), rel=2e-14)
            assert z.semicircle(v) == pytest.approx(complex(semi), rel=2e-14)
    assert z.semicircle(-1) == -2
    with pytest.raises(ValueError):
        z.chain(-1)


def test_thermal_integrals_and_cold_limit():
    # Flat band [-1,2], normalized per spin, with an analytic Fermi integral.
    s = z.Spectrum([-1., 2.], [1/3, 1/3])
    for temp in (0., 1e-8, 0.1, 10.):
        n = (1 + temp*(math.log1p(math.exp(-1/temp))-math.log1p(math.exp(-2/temp))))/3 if temp else 1/3
        assert s.occupation(temp) == pytest.approx(n, abs=2e-13)
    for beta in (2., 1e7):
        # Integral of sech(beta E/2)/2: use separate positive and negative limits.
        expected = -2*(math.pi/2-math.atan(math.exp(-beta/2))-math.atan(math.exp(-beta)))/(3*beta)
        assert s.imaginary_time(beta/2, beta) == pytest.approx(expected, abs=2e-14)


def test_single_level_fourier_convergence_and_moments():
    beta, e = 9., 0.35
    n = 2
    exact = 1/(1j*z.matsubara(n,beta)-e)
    errors = []
    for count in (32, 64, 128):
        t = np.linspace(0, beta, count+1)
        g = -np.exp(-e*t)/(1+np.exp(-beta*e))
        errors.append(abs(z.tau_to_iw(t,g,n)-exact))
    assert errors[2] < errors[1]/3.9 < errors[0]/3.9**2
    values = [1/(1j*z.matsubara(j,beta)-e) for j in range(-256,256)]
    for t in (0., beta/2, beta):
        ref = -math.exp(-t*e)/(1+math.exp(-beta*e))
        assert z.iw_to_tau(values,beta,t,1,e) == pytest.approx(ref, abs=1e-8)
    assert z.iw_to_tau([0.,-beta,0.],beta,1.,statistics=z.Statistics.boson) == -1


def test_interacting_quench_matches_fock_space_evolution():
    c = np.array([[0,1],[0,0]],complex)
    d = np.kron(np.eye(2),c)
    f = np.kron(c,np.diag([1.,-1.]))
    h = d.T@f + f.T@d + 4*(d.T@d)@(f.T@f)
    energies, vectors = np.linalg.eigh(h)

    def evolved(t):
        u = (vectors*np.exp(-1j*energies*t)) @ vectors.conj().T
        return u.conj().T @ d @ u

    # Expand cos(t) cos(t+s) + exp(-4is) sin(t) sin(t+s) into exponentials.
    q = z.Quench([z.Transition(e, w, a) for e,w,a in [
        (-1,0,.25), (1,0,.25), (-1,-2,.25), (1,2,.25),
        (3,0,.25), (5,0,.25), (3,-2,-.25), (5,2,-.25)]])
    for t in (0., np.pi/4, 1.5, 3.2):
        for s in (0., 0.2, 1.8):
            a, b = evolved(t+s), evolved(t).conj().T
            assert abs(q.retarded(t+s,t)+1j*(a@b+b@a)[1,1]) < 4e-15
    t = np.pi/4
    assert -q.at(t)(0.).imag/np.pi == pytest.approx(-8/(15*np.pi), abs=1e-15)
    findings = z.diagnose_quench(q,t)
    assert findings[0].status == z.Status.passed
    assert findings[1].status == z.Status.not_applicable
    json.dumps(z.report_dict(findings), allow_nan=False)


def test_tdnrg_quadratures_and_native_bins(tmp_path):
    path = tmp_path / "example.bin"
    path.write_text("# x Omega ac as bs bc\n1.2 0.3 2 3 4 5\n")
    t = 0.7
    v = -0.2+0.04j
    a = 2*math.cos(.3*t) + 3*math.sin(.3*t)
    b = 4*math.sin(.3*t) + 5*math.cos(.3*t)
    assert z.read_tdnrg(path).at(t)(v) == pytest.approx((a-1j*b)/(v-1.2), abs=1e-14)
    np.array([[0.5, 0.2, -0.1]],dtype=np.float64).tofile(path)
    assert z.read_bins(path,complex_weights=True).moment(0) == 0.2-0.1j
    with pytest.raises(ValueError):
        z.read_bins(path)


def test_broadening_weight_and_lorentzian_identity():
    s = z.Spectrum(poles=[z.Pole(.25,.4), z.Pole(-1,.6)])
    w = np.linspace(-4,4,4001)
    for kernel in (z.Kernel.gaussian,z.Kernel.log_gaussian):
        data = np.asarray(z.broaden(s.poles,w,0.15,kernel))
        assert np.sum(data)*(w[1]-w[0]) == pytest.approx(1.,abs=2e-13)
    actual = z.broaden(s.poles,w,0.1,z.Kernel.lorentzian)
    np.testing.assert_allclose(actual, [-s(x+0.1j).imag/np.pi for x in w], rtol=2e-15)


@pytest.mark.skipif(not hasattr(z, "damping"), reason="requires Eigen")
def test_matrix_projection_and_tail():
    f = np.array([[1-1j,2],[-2,2-1j]])
    original = f.copy()
    p = z.project_damping(f)
    np.testing.assert_array_equal(f,original)
    np.testing.assert_allclose(np.linalg.eigvalsh(z.damping(p.value)),[0,3],atol=2e-15)
    np.testing.assert_allclose(p.value+p.value.conj().T,f+f.conj().T,atol=2e-15)
    v = 1j*np.arange(20,50)
    fit = z.fit_tail(v,1/v+0.2/v**2,2)
    np.testing.assert_allclose(fit.moments,[1,0.2],atol=1e-12)
