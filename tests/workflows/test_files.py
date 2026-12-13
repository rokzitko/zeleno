"""Physical checks across file, transform, diagnostic and observable boundaries."""
from pathlib import Path

import numpy as np
import pytest
import zeleno as z

examples = Path(__file__).resolve().parents[2]/"examples"


def test_density_to_retarded_to_occupation_and_thermal_endpoints(tmp_path):
    s = z.read_density(examples/"read-spectrum/input.dat")
    # Keep the three original knots on this nonuniform measurement grid.
    w = np.unique(np.r_[np.linspace(-1,0,81),np.linspace(0,2,91)])
    path = tmp_path/"retarded.dat"
    z.write_gf(path,z.RealFrequencyGF(w,s(w)))
    g = z.read_gf(path)
    a = g.spectral_density()
    re = z.KramersKronigPlan(w,g.values.imag).evaluate(w)
    np.testing.assert_allclose(re,g.values.real,rtol=0,atol=2e-13)
    checks = z.diagnose_fermion(a,first_moment=1/3,temperature=0.,measured_occupation=1/3)
    assert all(f.status == z.Status.passed for f in checks)
    iw = z.matsubara_grid(96,8,full=True)
    gi = z.MatsubaraGF(iw.imag,a(iw),8)
    gt = gi.to_tau(np.linspace(0,8,257),[a.moment(n) for n in range(6)])
    assert z.diagnose_jump(gt.values[0],gt.values[-1],1.)[0].status == z.Status.passed
    assert -gt.values[-1].real == pytest.approx(.33761352227584723,abs=2e-10)


def test_surface_hybridization_to_bound_state_and_half_filling(tmp_path):
    t,u,n = np.loadtxt(examples/"subgap-state/input.dat")
    a,b = u-t,u+t
    x = np.linspace(a,b,int(n)+1)
    f = np.sqrt((x+a)*(b+x))/(2*np.pi*x)
    right = z.Spectrum.from_bands([z.Band(x,f,.5,.5,z.Interpolation.steffen)])
    bath = right+right.reflected()
    gap, = bath.continuum_gaps()
    states = z.bound_states(0,bath,*gap)
    path = tmp_path/"surface.dat"
    z.write_spectrum(path,(1/u**2)*bath+z.Spectrum.from_poles(states))
    local = z.read_spectrum(path)
    # The normalized end mode decays by -t/u every two sites. The small
    # error in its residue comes from interpolating the smooth prefactor.
    assert local.pole_weight(*gap) == pytest.approx(1-(t/u)**2,abs=2e-7)
    assert local.occupation(0) == pytest.approx(.5,abs=5e-8)
    iw = z.matsubara_grid(12,10)
    np.testing.assert_allclose(local(iw),1/(iw-bath(iw)),atol=2e-7,rtol=0)


def test_solver_file_to_self_energy_and_thermal_occupation():
    w,r,i = np.loadtxt(examples/"iw-roundtrip/input.dat").T
    g = z.MatsubaraGF(w,r+1j*i,8,layout=z.MatsubaraLayout.positive_conjugate)
    bare = z.MatsubaraGF(g.omega,1/(1j*g.omega),8)
    sigma = bare.self_energy(g)
    np.testing.assert_allclose(sigma.values,.5,atol=2e-14,rtol=0)
    t = bare.dyson(sigma).to_tau(np.linspace(0,8,513),[1,.5,.25,.125])
    assert -t.values[-1].real == pytest.approx(1/(1+np.exp(4)),abs=2e-11)
    np.testing.assert_allclose(t.to_iw(64).values,g.values,atol=9e-6,rtol=0)
    with pytest.raises(ValueError):
        z.MatsubaraGF(w,r+1j*i,8)


def test_nrg_binary_twists_to_mass_and_zero_temperature_limit(tmp_path):
    j,e,p = np.loadtxt(examples/"nrg-observables/input.dat").T
    runs = []
    for twist in np.unique(j):
        path = tmp_path/f"twist-{twist}.bin"
        np.c_[e[j == twist],p[j == twist]].tofile(path)
        runs.append(z.read_bins(path).poles)
    lines = z.z_average(runs)
    raw = z.Spectrum.from_poles(lines)
    assert all(f.status == z.Status.passed for f in z.diagnose_fermion(raw))
    assert raw.occupation(0.).real == pytest.approx(.65,abs=1e-14)
    w = np.linspace(-4,4,4097)
    s = z.Spectrum.from_density(w,z.nrg_broaden(lines,w,.25,.02,z.Crossover.peak))
    assert all(f.status == z.Status.passed for f in z.diagnose_fermion(s,atol=1e-7))
    assert s.occupation(0.).real == pytest.approx(.65,abs=1e-7)
    assert abs(s.occupation(.05)-raw.occupation(.05)) < 3e-5


def test_sampled_bethe_band_to_new_impurity_and_half_filling():
    dos = z.read_density(examples/"bethe-step/input.dat")
    iw = z.matsubara_grid(64,32,full=True)
    sigma = .16/iw
    with pytest.raises(ValueError,match="unit weight"):
        z.lattice_hybridization(dos,iw[0]-sigma[0])
    bath = np.array([z.lattice_hybridization(dos,q,3e-4).value for q in iw-sigma])
    assert np.all(bath.imag*iw.imag < 0)
    weiss = z.MatsubaraGF(iw.imag,1/(iw-bath),32)
    g = weiss.dyson(z.MatsubaraGF(iw.imag,sigma,32))
    exact = np.array([z.semicircle(q) for q in iw-sigma])
    np.testing.assert_allclose(g.values,exact,rtol=0,atol=3e-4)
    gt = g.to_tau([0,16,32],[1,0])
    assert -gt.values[-1].real == pytest.approx(.5,abs=1e-13)


def test_measured_damping_to_dressed_spectrum_and_fit_window():
    w,r,i = np.loadtxt(examples/"measured-sigma/input.dat").T
    scan = z.scan_self_energy(w,r+1j*i)
    assert scan.violations == 0
    g0 = z.RealFrequencyGF(w,1/(w+.2j))
    g = g0.dyson(z.RealFrequencyGF(w,scan.raw))
    assert min(g.spectral_density().density.real) > 0
    sigma = g0.self_energy(g)
    z_fit = z.low_energy(w,sigma.values,.125,z.SlopeFit.cubic).z
    assert abs(z_fit-1/3) < 3e-4
    report = z.diagnose_low_energy(w,sigma.values,.0625,.25,.005,.0015)
    assert [f.status for f in report] == [z.Status.inconclusive,z.Status.inconclusive]


def test_oscillator_file_to_static_correlation(tmp_path):
    e,beta,c = np.loadtxt(examples/"oscillator/input.dat")
    s = z.Spectrum.from_poles([z.Pole(-e,-1),z.Pole(e,1)])
    tau = np.linspace(0,beta,1025)
    t = z.ImaginaryTimeGF(tau,s.boson_time(tau,beta,c),beta,z.Statistics.boson)
    path = tmp_path/"oscillator.dat"
    z.write_gf(path,t)
    g = z.read_gf(path).to_iw(8)
    correction = (s(1j*g.omega)-g.values)/beta
    # The static term must not leak into the dynamical modes.
    np.testing.assert_allclose(correction,c*(g.omega == 0),atol=7e-7,rtol=0)


@pytest.mark.skipif(not z.build_info["eigen"],reason="matrix build")
def test_orbital_file_to_normalized_coherent_residues():
    e0,e1,v,eta = np.loadtxt(examples/"matrix-orbitals/input.dat")
    h = np.array([[e0,1j*v],[-1j*v,e1]])
    energies, u = np.linalg.eigh(h)
    lines = [z.MatrixPole(e,np.outer(vec,vec.conj())) for e,vec in zip(energies,u.T)]
    s = z.MatrixSpectrum(poles=lines)
    np.testing.assert_allclose(s.moment(0),np.eye(2),atol=1e-14)
    np.testing.assert_allclose(s.moment(1),h,atol=1e-14)
    n = s.occupation(0.)
    np.testing.assert_allclose(n,[[.8,-.4j],[.4j,.2]],atol=1e-14)
    for w in energies:
        bare = np.diag(1/(w+1j*eta-np.array([e0,e1])))
        sigma = z.matrix_self_energy(bare,s(w+1j*eta))
        np.testing.assert_allclose(sigma.value,h-np.diag([e0,e1]),atol=2e-14)
