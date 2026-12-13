import numpy as np
import pytest
import zeleno as z


def test_subnormal_round_trip(tmp_path):
    s = z.Spectrum.from_poles([z.Pole(1.,1.)])
    path = tmp_path/"cold.dat"
    v = s.imaginary_time([0.,710.],710.)
    assert 0 < abs(v[-1]) < np.finfo(float).tiny
    z.write_gf(path,z.ImaginaryTimeGF([0.,710.],v,710.))
    np.testing.assert_array_equal(z.read_gf(path).values,v)
    tiny = float.fromhex("0x1p-1074")
    z.write_gf(path,z.RealFrequencyGF([0,1],[tiny,-tiny*1j],eta=tiny))
    assert z.read_gf(path).eta == tiny
    np.testing.assert_array_equal(z.read_gf(path).values,[tiny,-tiny*1j])
    for bad in ("1e-500","+-1","inf","nan","1e500","1.2x"):
        path.write_text(f"# zeleno-v1 real fermion +0\n0 +1 0\n1 {bad} 0\n")
        with pytest.raises(ValueError,match="cold.dat:3:"):
            z.read_gf(path)


def test_real_mesh_keeps_eta_and_dyson_diagnostics(tmp_path):
    x = np.array([-1.,-.3,0.,.4,1.])
    g0 = z.RealFrequencyGF(x,1/(x+.1j),eta=.1)
    sigma = z.RealFrequencyGF(x,.04/(x+.1j-.2),eta=.1)
    g = g0.dyson(sigma)
    np.testing.assert_allclose(g.values,1/(x+.1j-.04/(x+.1j-.2)))
    np.testing.assert_allclose(g0.self_energy(g).values,sigma.values)
    assert g.cancellation.shape == x.shape
    a = g.spectral_density()
    np.testing.assert_allclose(a.density,-g.values.imag/np.pi)
    x[1] = -1.
    g.values[0] = 0.
    assert g.omega[1] == -.3 and g.values[0] != 0.
    for bad in (z.RealFrequencyGF(g.omega,g.values),
                z.RealFrequencyGF(g.omega+.1,g.values,eta=.1),
                z.RealFrequencyGF(g.omega,g.values,z.Statistics.boson,.1)):
        with pytest.raises(ValueError):
            g0.self_energy(bad)
    path = tmp_path/"retarded.dat"
    z.write_gf(path,g)
    copy = z.read_gf(path)
    assert copy.eta == .1 and copy.statistics == g.statistics
    np.testing.assert_array_equal(copy.omega,g.omega)
    np.testing.assert_array_equal(copy.values,g.values)


def test_thermal_objects_preserve_statistics_and_validate_coordinates(tmp_path):
    b = z.Statistics.boson
    beta = 5.
    iw = z.matsubara_grid(24,beta,b)
    values = 2/(iw**2-1)
    values[0] -= beta*.2
    g = z.MatsubaraGF(iw.imag,values,beta,b,z.MatsubaraLayout.positive_conjugate)
    assert len(g.values) == 49 and g.omega[24] == 0.
    t = np.linspace(0,beta,1025)
    gt = g.to_tau(t,[0,2,0,2,0,2])
    np.testing.assert_allclose(gt.values,-.2-np.cosh(t-beta/2)/np.sinh(beta/2),atol=2e-10)
    back = gt.to_iw(24)
    np.testing.assert_allclose(back.values,g.values,rtol=0,atol=4.1e-6)
    for obj in (gt,back):
        path = tmp_path/"thermal.dat"
        z.write_gf(path,obj)
        out = z.read_gf(path)
        assert type(obj) == type(out) and out.beta == beta and out.statistics == b
        np.testing.assert_array_equal(obj.values,out.values)
    with pytest.raises(ValueError):
        g.to_tau(t[:-1])
    with pytest.raises(ValueError):
        z.MatsubaraGF(iw.imag,values,beta,b)
    with pytest.raises(ValueError):
        z.ImaginaryTimeGF(t[::-1],gt.values,beta,b)


def test_complex_full_mesh_requires_no_reflection():
    iw = z.matsubara_grid(12,4,full=True)
    g0 = z.MatsubaraGF(iw.imag,1/iw,4)
    mixed = z.MatsubaraGF(iw.imag,(1+1j)/iw,4)
    np.testing.assert_allclose(mixed.to_tau([0,2,4],[1+1j]).values,[-.5-.5j]*3)
    np.testing.assert_allclose(g0.dyson(g0.self_energy(mixed)).values,mixed.values)
    with pytest.raises(ValueError):
        g0.dyson(z.MatsubaraGF(iw.imag/2,1/iw,8))


@pytest.mark.parametrize("header",["", "# zeleno-v1 real fermi 0", "# zeleno-v1 real fermion -1",
                                   "# zeleno-v1 tau boson 2", "# zeleno-v1 real fermion 0 extra"])
def test_inconsistent_files_fail(tmp_path,header):
    path = tmp_path/"bad.dat"
    path.write_text(header+"\n0 0 0\n1 1 1\n")
    with pytest.raises(ValueError):
        z.read_gf(path)
