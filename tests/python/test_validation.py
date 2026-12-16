"""Independent physical constraints, including inconsistent and underdetermined data."""
import json
from pathlib import Path
import subprocess
import sys

import numpy as np
import pytest
import zeleno as z


def test_joint_certificate_without_reconstruction():
    w, g, m = [1j,3j], [-.5j,-.25j], [1,0,1]
    assert z.check_causality(w,g).status == z.Status.passed
    assert all(f.status == z.Status.passed for f in z.check_moments(m))
    # Jensen: -Im G(3i) >= 3/(9+M2) = .3 for unit mass.
    assert z.check_joint(w,g,m)[-1].status == z.Status.failed
    assert z.check_joint(w,g,m,errors=[0,.05])[-1].status == z.Status.inconclusive
    assert z.check_joint(w,g,m,moment_errors=[0,0,5])[-1].status == z.Status.inconclusive
    for k in range(1,8):
        x = np.array([-.8,.2,1.1])
        a = np.array([.25,.25,.5])
        p = np.array([-.3+.1j,.5j,1+2j])
        r = z.check_joint(p,[a@(1/(v-x)) for v in p],[a@x**j for j in range(k)],support=(-.8,1.1))
        assert all(f.status != z.Status.failed for f in r)
    assert any(f.status == z.Status.failed for f in z.check_joint([1j],[1/(1j-2)],[1],support=(-1,1)))
    for args in [([],[],m), (w,g,[]), (w[:1],g,m), ([0],[-1j],m)]:
        with pytest.raises(ValueError):
            z.check_joint(*args)


@pytest.mark.skipif(not z.build_info["eigen"],reason="Requires Eigen")
def test_joint_complex_matrix():
    x = np.array([-.6,.3,.9])
    v = np.array([[1,.5j],[.2-.3j,1],[.7,1j]])
    w = [.17+.5j,2j]
    # Form each Hermitian residue before multiplying by real powers;
    # two independent BLAS reductions need not be bitwise conjugates.
    residues = [np.outer(row.conj(),row) for row in v]
    residues = [(r+r.conj().T)/2 for r in residues]
    m = [sum(a*r for a,r in zip(x**k,residues)) for k in range(5)]
    g = [v.conj().T@(v/(p-x[:,None])) for p in w]
    assert all(f.status != z.Status.failed for f in z.matrix_check_joint(w,g,m,support=(-.6,.9)))
    # Conjugating all samples preserves their own positivity; it changes the basis.
    assert z.matrix_check_joint(w,[a.T for a in g],m)[-1].status == z.Status.failed
    broken = [a.copy() for a in m]
    broken[0][0,0] += .01j
    assert z.matrix_check_joint(w,g,broken)[0].status == z.Status.failed
    swap = np.eye(2)[::-1].copy()
    assert z.matrix_check_symmetry([1,3],g,swap).status == z.Status.failed
    assert z.matrix_check_symmetry([1],[np.eye(2)*1j],swap).status == z.Status.passed
    with pytest.raises(ValueError):
        z.matrix_check_symmetry([1,3],g,2*swap)
    with pytest.raises(ValueError):
        z.matrix_check_joint(w,g,[np.eye(3)])


def test_spectral_intervals():
    eta = np.array([.01,.1,1.])
    # Impurity in the hard-gap example, including the two outer lines.
    g = -1j/(eta+np.arctan(eta)-np.arctan(eta/2))
    b = z.spectral_bounds(eta,g,1.,isolated=True)
    assert b.pole[0] <= 2/3 <= b.pole[1] and b.pole[1]-b.pole[0] < 4e-5
    assert z.spectral_bounds(eta,g,1.).pole[0] == 0
    for radius in [.1,.45,1.,2.]:
        x, weights = np.array([-.45,.2,1.]), np.array([.2,.3,.5])
        g = [weights@(1/(1j*v-x)) for v in eta]
        b = z.spectral_bounds(eta,g,radius,second_moment=weights@(x*x))
        inside = weights[abs(x)<=radius].sum()
        assert b.window[0]-1e-14 <= inside <= b.window[1]+1e-14
        assert b.exterior[0]-1e-14 <= 1-inside <= b.exterior[1]+1e-14
        assert b.gap_upper >= .2-1e-14
    b = z.spectral_bounds([1],[-.48j],1.,errors=[.02])
    assert b.gap_upper >= 1
    with pytest.raises(ValueError):
        z.spectral_bounds([1],[-1.2j],1.)
    with pytest.raises(ValueError):
        z.spectral_bounds([0],[1],1.)
    with pytest.raises(ValueError):
        z.spectral_bounds([1],[-.1j],.1,support_radius=1.)
    # A line exactly at the outer edge belongs to the closed window,
    # but must not be attributed to the isolated zero mode.
    b = z.spectral_bounds([1],[-.5j],1.,isolated=True,support_radius=1.)
    assert b.window == (1.,1.) and b.pole[1] < 1e-13


def test_occupation_enclosures():
    beta = 11.
    x, w = np.array([-1.3,-.4,.8]), np.array([.2,.3,.5])
    n = w@(1/(1+np.exp(beta*x)))
    widths = []
    for count in (4,32,256):
        iw = 1j*(2*np.arange(count)+1)*np.pi/beta
        g = np.array([w@(1/(v-x)) for v in iw])
        lo, hi = z.occupation_bounds(g,beta,w@(x*x),first_moment=w@x)
        assert lo <= n <= hi
        widths.append(hi-lo)
        lo, hi = z.occupation_bounds(g+.0005,beta,w@(x*x),errors=[.0005]*count)
        assert lo <= n <= hi
    assert widths[2] < widths[1] < widths[0]
    assert z.occupation_bounds([-1j],np.pi,0.) == pytest.approx((.5,.5))
    with pytest.raises(ValueError):
        z.occupation_bounds([],1.,1.)


def test_audit_and_assumptions():
    atom = z.Spectrum.from_poles([z.Pole(-1,.5),z.Pole(1,.5)])
    w = z.GF.frequency()
    g, s, d = z.GF(atom), 1+1/w, z.GF(0.)
    kw = dict(U=2.,epsilon_d=-1.,beta=4.,occupation=.5,double_occupancy=.5/(1+np.exp(4)))
    r = z.audit_impurity(G=g,Sigma=s,Delta=d,**kw,particle_hole=True,other_spin=g,estimator=s)
    assert not any(f.status == z.Status.failed for f in r)
    assert any(f.test == "Interaction energy" and f.status == z.Status.passed for f in r)
    assert any(f.test == "Friedel" and f.status == z.Status.not_applicable for f in r)
    assert json.dumps(z.report_dict(r),allow_nan=False)
    bad = z.audit_impurity(g,s-1,d,**kw,estimator=s,imposed=["Spectral normalization"])
    assert {"Dyson","Hartree","Estimator"} <= {f.test for f in bad if f.status == z.Status.failed}
    assert next(f for f in bad if f.test == "Spectral normalization").status == z.Status.not_applicable
    mesh = [a.to_iw(1024,4.) for a in (g,s,d)]
    r = z.audit_impurity(*mesh,**kw)
    assert all(f.status != z.Status.failed for f in r)
    with pytest.raises(ValueError):
        z.audit_impurity(mesh[0],mesh[1],d.to_iw(4,4.),**kw)
    assert z.check_friedel(-2j,.5,.5,temperature=0,wide_band=True,fermi_liquid=True).status == z.Status.passed
    assert z.check_friedel(-2j,.5,.3,temperature=0,wide_band=True,fermi_liquid=True).status == z.Status.failed
    assert z.check_friedel(-2j,.5,.5,temperature=.1,wide_band=True,fermi_liquid=True).status == z.Status.not_applicable


def test_friedel_requires_a_boundary_value():
    w = np.array([-1.,0.,1.])
    for eta, expected in [(0.,z.Status.passed),(.01,z.Status.not_applicable)]:
        g, s, d = [z.RealFrequencyGF(w,v,eta=eta) for v in
                   (1/(w+1j*(.5+eta)),np.zeros(3),np.full(3,-.5j))]
        report = z.audit_impurity(g,s,d,0.,0.,np.inf,.5,wide_band=True,fermi_liquid=True,particle_hole=True)
        assert next(f for f in report if f.test == "Friedel").status == expected
        assert all(f.status != z.Status.failed for f in report)


def test_imposed_conjugation_and_uncorrelated_limit():
    w = z.matsubara_grid(12,4)
    def reflected(v):
        return z.MatsubaraGF(w.imag,v,4,layout=z.MatsubaraLayout.positive_conjugate)
    g, zero = reflected(1/w), reflected(np.zeros_like(w))
    assert g.inverse().conjugation_imposed and g.dyson(zero).conjugation_imposed
    r = z.audit_impurity(g,zero,zero,0,0,4,.5,.1)
    assert next(f for f in r if f.test == "G conjugation").status == z.Status.not_applicable
    assert {f.test for f in r if f.status == z.Status.failed} == {"Noninteracting double occupation"}
    full = z.MatsubaraGF(g.omega,g.values,4)
    assert not (g+full).conjugation_imposed


def test_public_validation():
    p = subprocess.run([sys.executable,"-m","zeleno.validate","--json"],capture_output=True,text=True)
    assert p.returncode == 0, p.stdout+p.stderr
    r = json.loads(p.stdout)
    assert r["build"] == z.build_info
    assert len(r["checks"]) >= 12 and all(row["passed"] for row in r["checks"])
    assert r["passed"] and r["solvers"]["nrg_positivity"] == "failed"
    assert r["solvers"]["negative_bins"] == 28
    assert r["solvers"]["double_cthyb"] == pytest.approx(.106960625)


def test_validation_rejects_mismatched_measurements(tmp_path):
    directory = Path(z.__file__).parent
    (tmp_path/"nrg.npz").write_bytes((directory/"nrg.npz").read_bytes())
    with np.load(directory/"cthyb.npz") as measurements:
        data = dict(measurements)
    data["iw"] *= 2  # spin sum in place of the per-spin Green function
    def validate():
        np.savez(tmp_path/"cthyb.npz",**data)
        p = subprocess.run([sys.executable,"-m","zeleno.validate","--json","--data-dir",tmp_path],
                           capture_output=True,text=True)
        assert p.returncode != 0
        return json.loads(p.stdout)
    report = validate()
    assert not report["passed"] and any(not c["passed"] and "NRG vs CT-HYB" in c["name"] for c in report["checks"])
    data["beta"] = 64.
    assert "beta" in validate()["error"]


def test_annotated_exchange(tmp_path):
    labels = dict(unit="eV",spin="per_spin",operators='d "up", d dagger',temperature=".25",
                  hartree="included",basis="orbital 1",mu="0.0",frequency="angular")
    c = z.Conventions(labels)
    iw = z.matsubara_grid(4,4,full=True)
    g = z.MatsubaraGF(iw.imag,1/iw,4,conventions=c)
    s = z.MatsubaraGF(iw.imag,1/iw,4,conventions=z.Conventions(dict(labels,mu="-0")))
    for data in [g.inverse(),g+s,g.dyson(s),g.to_tau([0,2,4],[1]).to_iw(4),
                 z.RealFrequencyGF([0,1],[1j,2],conventions=c)]:
        z.write_gf(tmp_path/"data",data)
        read = z.read_gf(tmp_path/"data")
        c.require_compatible(read.conventions)
        assert c.labels == read.conventions.labels
    for mismatch in [dict(labels,spin="summed"),dict(labels,hartree="absorbed"),dict(labels,unit="meV"),{}]:
        h = z.MatsubaraGF(iw.imag,1/iw,4,conventions=z.Conventions(mismatch))
        with pytest.raises(ValueError):
            g.dyson(h)
        with pytest.raises(ValueError):
            h-g
    with pytest.raises(ValueError):
        z.ImaginaryTimeGF([0,2],[0,0],2,conventions=c)
    for key in ["units","temperature","quantity","spin","frequency"]:
        with pytest.raises(ValueError):
            z.Conventions({key:"unknown"})
    (tmp_path/"data").write_text('# zeleno-v2 real fermion 0 2 "mu" "0" "mu" "1"\n0 0 0\n1 0 0\n')
    with pytest.raises(ValueError):
        z.read_gf(tmp_path/"data")


@pytest.mark.parametrize("ext",["txt","h5"])
def test_spectrum_conventions(tmp_path,ext):
    path = tmp_path/f"bands.{ext}"
    c = z.Conventions(dict(unit="meV",mu="0.05",spin="per_spin",quantity="density"))
    s = z.Spectrum([-1,1],[.5,.5])
    z.write_spectrum(path,s,metadata=c)
    a, labels = z.read_spectrum(path,expected=c,with_metadata=True)
    assert labels == c.labels and a.moment(0) == 1
    with pytest.raises(ValueError):
        z.read_spectrum(path,expected=z.Conventions(dict(c.labels,unit="eV")))
    with pytest.raises(ValueError):
        z.read_bins(path,conventions=c)
    np.savetxt(tmp_path/"input",[[-1,.5],[1,.5]])
    assert z.read_density(tmp_path/"input",conventions=c).moment(0) == 1
    for q in ("residue","imaginary","damping"):
        with pytest.raises(ValueError):
            z.read_density(tmp_path/"input",conventions=z.Conventions({"quantity":q}))
