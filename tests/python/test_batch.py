import numpy as np
import pytest
import zeleno as z


@pytest.mark.parametrize("method",[z.Interpolation.linear,z.Interpolation.steffen])
def test_hierarchical_transform_and_signed_kk(method):
    p = np.geomspace(1e-10,2,193)
    x = np.r_[-p[::-1],0.,p]
    y = (1+.3j)*np.exp(-x*x)+.7j*np.sin(10*x)
    s = z.Spectrum(x,y,[z.Pole(.5,.2j)],method)
    plan = z.TransformPlan(s)
    w = np.array([*x[1:-1:9],1e-18j,.1-1e-16j,-10,100j,1e9],complex)
    expected = [s(v) for v in w]
    actual = plan.evaluate(w)
    np.testing.assert_allclose(actual,expected,rtol=4e-14,atol=2e-14)
    out = np.empty_like(w)
    plan.evaluate_into(w,out,workers=3)
    np.testing.assert_array_equal(out,actual)
    with pytest.raises(ValueError):
        plan.evaluate_into(w[:-1],w[1:])
    with pytest.warns(FutureWarning), pytest.raises(ValueError):
        plan.kk(x)
    with pytest.raises(ValueError):
        plan.evaluate([0.,.5],workers=2)
    with pytest.raises(ValueError):
        plan.evaluate([0.],workers=0)
    raw = z.Spectrum(x,-y.real,interpolation=method)
    plan = z.TransformPlan(raw)
    points = x[::16]
    edge = z.KKEndpoint.subtracted
    expected = z.kramers_kronig(x,-y.real,points,.23,method,edge)
    with pytest.warns(FutureWarning):
        np.testing.assert_allclose(plan.kk(points,.23,2,edge),expected,rtol=0,atol=2e-14)
    with pytest.warns(FutureWarning), pytest.raises(ValueError):
        plan.kk(points)
    signed = z.KramersKronigPlan(x,-y.real,method)
    np.testing.assert_allclose(signed.evaluate(points,.23,2,edge),expected,rtol=0,atol=2e-14)
    poles = z.KramersKronigPlan([],[],signed_poles=[z.Pole(.25,-np.pi)])
    np.testing.assert_allclose(poles.evaluate([-.25,1.25]),[-2.,1.])
    with pytest.raises(ValueError):
        z.KramersKronigPlan([],[],signed_poles=[z.Pole(1,1j)])


@pytest.mark.parametrize("mode",[z.Crossover.peak,z.Crossover.output])
@pytest.mark.parametrize("imaginary",[False,True])
def test_streaming_matches_native_binary_reader(tmp_path,mode,imaginary):
    path = tmp_path/"poles"
    x = np.linspace(-1.,1.,45)
    y = np.array([[0.,.3,1e16],[0.,.1,1.],[0.,.4,-1e16],[-.2,0.,0.],[.7,.3,-.4]])
    y[:,:2+imaginary].tofile(path)
    ref = z.nrg_broaden(z.read_bins(path,complex_weights=imaginary).poles,x,.3,.2,mode,.01)
    for chunk in (1,3,7):
        out = z.nrg_broaden_file(str(path),x,.3,.2,mode,.01,imaginary,chunk,2)
        np.testing.assert_array_equal(out,ref)
    path.write_bytes(b"")
    np.testing.assert_array_equal(z.nrg_broaden_file(str(path),x,.3,.2,mode),0.)
    path.write_bytes(b"broken")
    with pytest.raises(ValueError):
        z.nrg_broaden_file(str(path),x,.3,.2,mode)
