"""Independent checks for disconnected support and local Dyson residues."""
import numpy as np
import mpmath as mp
import pytest
import zeleno as z


def hard():
    return z.Spectrum.from_bands([z.Band([-2,-1],[.4,.4]),z.Band([1,2],[.4,.4])],
                                 [z.Pole(-.25,.1), z.Pole(.25,.1)])


def test_hard_gap():
    s = hard()
    assert s.continuum(0) == s.continuum(.25) == 0
    assert s.continuum_gaps() == [(-1,1)]
    assert s.gaps() == [(-1,-.25),(-.25,.25),(.25,1)]
    assert s.weight(-1,1) == .2 and s.occupation(0) == .5 and s.moment(0) == 1
    assert s.pole_weight(-.25,.25) == .1  # half-open intervals
    assert s.continuum_weight(-1.5,1.5) == .4
    assert s.restrict(-1.5,1.5).moment(0) == pytest.approx(.6)
    assert all(f.status == z.Status.passed for f in z.diagnose_fermion(s))
    with pytest.raises(ValueError):
        _ = s.grid
    q = np.array([-.7,.45+1e-6j,.6j,3.-2j])
    ref = sum(.4*np.log((q-a)/(q-b)) for a,b in [(-2,-1),(1,2)])+.1/(q-.25)+.1/(q+.25)
    np.testing.assert_allclose(z.TransformPlan(s).evaluate(q,2),ref,atol=2e-15)
    assert len(z.bath_poles(s)) == 3
    assert z.bath_poles(s)[1].energy == 0
    assert s.imaginary_time([0,5],5).sum() == pytest.approx(-1)
    assert z.reconstruct_spectrum(.9*s,[1.]).spectrum.continuum(0) == 0
    w = [-1.6,0.,.5,1.75]
    np.testing.assert_allclose(z.KramersKronigPlan(-np.pi*s).evaluate(w),s(w).real,atol=2e-15)
    assert z.completed_occupation(s,0,[0,0,.4]) == pytest.approx(.7)
    full = z.completed_transform(z.Spectrum([-2,2],[.4,.4]),2,[0,0,1.6])
    assert z.completed_transform(s.without_poles(),2,[0,0,1.6]).value == pytest.approx(full.value-.4*np.log(3))


def test_overlap_touching_and_restricted_cubic():
    a = z.Spectrum([-1,0],[1,1])
    b = a.reflected()
    assert (a+b).continuum(0) == 1
    assert (a+b)(0) == z.TransformPlan(a+b)(0) == -1j*np.pi
    with pytest.raises(ValueError):
        (a+2*b)(0)
    assert (a+a).continuum(-.25) == 2
    s = z.Spectrum([-1,0,.6,1],[1j,.5-.3j,2.,-.8j],interpolation=z.Interpolation.steffen)
    t = s.restrict(-.7,.45)
    f = .6+.4j
    for w in (-.6,.2,.4):
        assert t.continuum(w) == s.continuum(w)
        assert (f*t).continuum(w) == pytest.approx(f*s.continuum(w))
    for q in (1j,.3,.4-.02j):
        assert (f*t)(q) == pytest.approx(f*t(q),abs=2e-14)
        assert t(q)+s.restrict(-1,-.7)(q)+s.restrict(.45,1)(q) == pytest.approx(s(q),abs=2e-14)
    assert t.reflected().moment(1) == pytest.approx(-t.moment(1))
    assert t.shifted(1.5).moment(1) == pytest.approx(t.moment(1)+1.5*t.moment(0))
    lines = z.Spectrum(poles=[z.Pole(.25,1j),z.Pole(.25,-1j),z.Pole(.251,2)])
    assert len(lines.merge_poles().poles) == 1
    assert lines.merge_poles(.002).poles[0].energy == .25
    assert lines.broadened(.251,.1) == pytest.approx(20/np.pi)
    with pytest.raises(ValueError):
        lines.merge_poles(-.1)


def test_changing_width():
    q = .25+.25j
    errors = []
    for w in [2.**-n for n in (4,8,12,16)]:
        s = z.Spectrum.from_bands([z.Band([.25-w,.25+w],[.5/w]*2)])
        assert s.moment(0) == 1 and s.moment(1) == .25 and not s.poles
        assert abs(s.occupation(.2)-z.fermi(.25,.2)) < w*w
        assert abs(s.imaginary_time(.7,5)+np.exp(-.175)*z.fermi(-.25,.2)) < w*w
        errors.append(abs(s(q)-1/(q-.25)))
    np.testing.assert_allclose(np.array(errors[:-1])/errors[1:],256,rtol=.04)


@pytest.mark.parametrize("method",[z.Interpolation.linear,z.Interpolation.steffen])
def test_subtraction_at_clipped_edges(method):
    a,b = -.125,.3
    s = z.Spectrum([-1,0,1],[1,1.3,1.6],interpolation=method).restrict(a,b)
    lines = z.Spectrum(poles=[z.Pole(.5,.2)])
    w = np.array([a,b])
    kk = z.KramersKronigPlan(s+lines)
    values = kk.evaluate(w,endpoint=z.KKEndpoint.subtracted)
    # Subtracting either endpoint leaves the same constant slope in
    # the integrand; the line lies outside the clipped band.
    np.testing.assert_allclose(values,(.3*(b-a)+.2/(.5-w))/np.pi,rtol=2e-14)


def test_edge_integrals():
    s = z.Spectrum.from_bands([z.Band([-1,1],[1/np.pi]*2,-.5,-.5)])
    for q in (2., .45, -.7, .125j, .7-.01j, 1+1e-6j):
        np.testing.assert_allclose(s(q),z.chain(q),rtol=2e-11,atol=1e-12)
        np.testing.assert_allclose(s.weighted(q,1),q*z.chain(q)-1,rtol=2e-11,atol=1e-12)
    assert s.occupation(0) == pytest.approx(.5,abs=1e-13)
    assert abs(s.moment(2)-.5) < 1e-13
    assert abs(s.weight(-.5,.5)-1/3) < 1e-13
    with pytest.raises(ValueError):
        s.continuum(1.)
    with pytest.raises(ValueError):
        z.Band([0,1],[1,1],-1.)
    fit = z.reconstruct_spectrum(.9*s,[1.,0.]).spectrum
    assert abs(fit.moment(2)-.5) < 1e-13
    assert abs(s.tail(5j,12).value-s(5j)) <= s.tail(5j,12).truncation_bound


@pytest.mark.parametrize("p",[-.99999,-.5,.1,.5])
def test_oriented_edges(p):
    for a,b in [(0,1),(0,-1)]:
        power = z.PowerBand(a,b,p)
        s = z.Spectrum.from_bands([power.as_band()])
        for w in [b*.999999, b*1e-11, .2*b-1e-10j, b*1e-30+.1j]+([0,1e-20j] if p>0 else []):
            assert s(w) == pytest.approx(power(w),rel=2e-13,abs=1e-14)
        if p < 0:
            with pytest.warns(z.ZelenoNumericalWarning,match="Band threshold"):
                assert s(1e-20j) == pytest.approx(power(1e-20j),rel=2e-13)
        assert abs(s.occupation(.1)-power.occupation(.1)) < 3e-13
        # A clipped window retains the original singularity's origin.
        cut = 1e-25
        exact = -np.expm1((1+p)*np.log(cut))
        assert s.continuum_weight(*sorted([b*cut,b])) == pytest.approx(exact,rel=3e-14)


def test_inverse_root_principal_value_under_coherence_peak():
    # Check quadratures separately: the large imaginary part must not
    # mask a lost finite real part. The last two limits follow by putting
    # E=sin^2(t) in the chain and the asymmetric square-root density.
    for q,limit in [(0.,1.),(-.5,0.),(.5,np.pi/2)]:
        s = z.Spectrum.from_bands([z.Band([0,1],[.5,.5],-.5,q)])
        for sign,measure in [(1,s),(-1,s.reflected())]:
            with pytest.warns(z.ZelenoNumericalWarning,match="Band threshold"):
                value = measure(sign*1e-40)
            assert value.real == pytest.approx(sign*limit,abs=5e-14)
            assert value.imag == pytest.approx(-np.pi*5e19,rel=3e-15)
    chain = z.Spectrum.from_bands([z.Band([0,1],[1/np.pi]*2,-.5,-.5)])
    w = 1e-300+.1j
    assert chain(w) == pytest.approx(1/(np.sqrt(w)*np.sqrt(w-1)),rel=1e-14)


def test_complex_thresholds_against_independent_quadrature():
    s = z.Spectrum.from_bands([z.Band([-2,1],[1-.5j,2+1j],-.5,.5)])
    # E = -2 + 3 sin^2(t) cancels both square roots.
    with mp.workdps(45):
        def integral(kernel):
            return complex(mp.quad(lambda t: 6*mp.cos(t)**2 *
                (1-.5j+(1+1.5j)*mp.sin(t)**2)*kernel(-2+3*mp.sin(t)**2),[0,mp.pi/2]))
        for n in (0,1,7):
            assert s.moment(n) == pytest.approx(integral(lambda e:e**n),rel=2e-14)
        assert s(.4j) == pytest.approx(integral(lambda e:1/(.4j-e)),rel=2e-14)
        assert s.imaginary_time(.2,3) == pytest.approx(
            integral(lambda e:-mp.exp(-.2*e)/(1+mp.exp(-3*e))),rel=2e-14)
        assert s.occupation(.25) == pytest.approx(integral(lambda e:1/(1+mp.exp(4*e))),rel=2e-14)
        assert s.broadened(.2,.3) == pytest.approx(integral(lambda e:.3/mp.pi/((.2-e)**2+.09)),rel=3e-14)


def test_vanishing_prefactor_and_bose_zero():
    p = -.999
    # The same small positive onset exponent can be split between a
    # vanishing linear prefactor and a divergent edge factor.
    a = z.Spectrum.from_bands([z.Band([0,1],[0.,1.],p)])
    b = z.Spectrum.from_bands([z.Band([0,1],[1.,1.],1+p)])
    for s in (a,b):
        assert s(0.) == pytest.approx(-1/(1+p),rel=2e-14)
        assert s.reflected()(0.) == pytest.approx(1/(1+p),rel=2e-14)
        assert s.boson_time(0,1)-s.boson_time(1,1) == pytest.approx(-s.moment(0),abs=1e-12)
    assert a.boson_time(.5,1) == pytest.approx(b.boson_time(.5,1),rel=2e-14)
    for z0 in [1e-14,1e-10+1e-13j]:
        assert a(z0) == pytest.approx(b(z0),rel=3e-13)


def test_bound_states():
    empty = z.Spectrum()
    bath = z.Spectrum.from_poles([z.Pole(0,.25)])
    roots = z.bound_states(0,bath,-1,1)
    np.testing.assert_allclose([(p.energy,p.weight) for p in roots],[[-.5,.5],[.5,.5]])
    assert z.bound_states(0,empty,-1,1)[0].weight == 1
    assert z.bound_states(1e-25,empty,-1,1)[0].energy == 1e-25
    plus = z.Spectrum.from_bands([z.Band([.5,1.,1.5],[.45,.32,.2],.5,.5,z.Interpolation.steffen)])
    zero, = z.bound_states(0,plus+plus.reflected(),-.5,.5)
    assert zero.energy == 0  # Fermi factor at T=0 is exactly one half
    assert not z.bound_states(2,empty,-1,1)
    with pytest.raises(ValueError):
        z.bound_states(0,hard(),-2,2)
    # Two equal flat continua: Delta'(0) = -2 * integral_1^2 dE/E^2.
    p, = z.bound_states(0,2.5*hard().without_poles(),-1,1)
    assert p.energy == 0 and abs(p.weight-.5)<1e-14
    with pytest.raises(ValueError):
        z.bound_states(0,empty,-1,1,-1*bath)
    p, = z.bound_states(0,empty,-1,1,z.Spectrum.from_bands([z.Band([1,2],[1,1],-.5)]))
    assert abs(p.energy+2*np.arctan(1/np.sqrt(1-p.energy))/np.sqrt(1-p.energy)) < 2e-14


def test_joint_weight_errors_and_nonlinear_residue():
    # One independent bin per measured pair; anticorrelations fix total mass.
    def estimate(a,w):
        host = a*hard().without_poles()
        s = host+w*hard().only_poles()
        return [s.moment(0),z.bound_states(0,host,-1,1)[0].weight]
    r = z.jackknife(estimate,np.array([.9,1,1.1]),np.array([1.4,1,.6]))
    assert abs(r.error[0]) < 2e-15
    np.testing.assert_allclose(r.replicas[:,1],1/(1+.4*np.array([1.05,1.,.95])),rtol=1e-14)


@pytest.mark.skipif(not hasattr(z,"MatrixSpectrum"),reason="requires Eigen")
def test_matrix_bands_and_degeneracy():
    eye = np.eye(2)
    s = z.MatrixSpectrum.from_bands([z.MatrixBand([a,b],[.5*eye]*2) for a,b in [(-2,-1),(1,2)]])
    p, = z.matrix_bound_states(0*eye,s,-1,1)
    assert p.energy == 0
    np.testing.assert_allclose(p.weight,eye/1.5,atol=1e-14)
    np.testing.assert_allclose(z.matrix_bath_poles(s)[0].weight,2*eye,atol=1e-14)
    r = z.reconstruct_matrix_spectrum(.9*s,[eye],nambu=True).spectrum
    np.testing.assert_array_equal(r.continuum(0),0*eye)
    np.testing.assert_allclose(r.moment(0),eye,atol=1e-13)
    np.testing.assert_allclose(s.only_poles().moment(0),0*eye)


@pytest.mark.skipif(not hasattr(z,"MatrixSpectrum"),reason="requires Eigen")
def test_matrix_schur_residue_and_covariance():
    # Eliminate a third level at zero. One local state coincides with
    # a pole of the self-energy; its residue includes the mixing term.
    h = np.array([[0,.3j],[-.3j,0]])
    u = np.array([[1,1j],[1j,1]])/np.sqrt(2)
    ref = np.array([[0,.3j,.5],[-.3j,0,0],[.5,0,0]])
    e,v = np.linalg.eigh(ref)
    for basis in [np.eye(2),u]:
        w = basis@np.diag([.25,0])@basis.conj().T
        bath = z.MatrixSpectrum.from_bands([],dimension=2)
        sigma = z.MatrixSpectrum(poles=[z.MatrixPole(0,w)])
        roots = z.matrix_bound_states(basis@h@basis.conj().T,bath,-1,1,sigma)
        np.testing.assert_allclose([p.energy for p in roots],e,atol=2e-14)
        for j,p in enumerate(roots):
            q = basis@v[:2,j]
            np.testing.assert_allclose(p.weight,np.outer(q,q.conj()),atol=2e-14)


@pytest.mark.parametrize("suffix",[".txt",".h5"])
@pytest.mark.parametrize("matrix",[False,True])
def test_spectrum_exchange(tmp_path,suffix,matrix):
    if suffix == ".h5":
        pytest.importorskip("h5py")
    if matrix:
        if not hasattr(z,"MatrixSpectrum"):
            pytest.skip("requires Eigen")
        y = np.array([[1j,1.25],[.5+1j,2]])
        s = z.MatrixSpectrum.from_bands([z.MatrixBand([1,2],[y,2*y],-.5)],[z.MatrixPole(.5,y)])
        measures = [s.only_poles().without_poles(),s.without_poles(),s+s.particle_hole()]
        measures.append(s+z.MatrixSpectrum.from_bands([z.MatrixBand([0,1],[y,y],right_log=2)]))
    else:
        b = z.Band([0,.2,1],[1,.2j,.5],-.25,.5,z.Interpolation.steffen,window=(.1,.9))
        measures = [z.Spectrum(),hard()+z.Spectrum.from_bands([b],[z.Pole(0,5e-324j)])]
        measures.append(hard()+z.Spectrum.from_bands([z.Band([0,1],[1j,2],-.5,left_log=2,right_log=1)]))
    for s in measures:
        path = tmp_path/("measure"+suffix)
        labels = {"unit":"meV","basis":'d↑, "hole"\\↓',"statistics":"fermion"}
        z.write_spectrum(path,s,metadata=labels)
        if suffix == ".txt":
            version = 2 if any(b.left_log or b.right_log for b in s.bands) else 1
            assert path.read_text().startswith(f"zeleno-spectrum-v{version} ")
        t,m = z.read_spectrum(path,with_metadata=True)
        assert m == labels and t.support() == s.support()
        np.testing.assert_array_equal(t(.1j),s(.1j))
        for a,b in zip(s.bands,t.bands,strict=True):
            assert a.interpolation == b.interpolation and a.window == b.window
            assert (a.left_power,a.right_power) == (b.left_power,b.right_power)
            assert (a.left_log,a.right_log) == (b.left_log,b.right_log)
            np.testing.assert_array_equal(a.grid,b.grid)
            np.testing.assert_array_equal(a.density,b.density)
        for a,b in zip(s.poles,t.poles,strict=True):
            assert a.energy == b.energy
            np.testing.assert_array_equal(a.weight,b.weight)
    if suffix == ".txt":
        path.write_text(path.read_text()+"unexpected\n")
        with pytest.raises(ValueError):
            z.read_spectrum(path)
