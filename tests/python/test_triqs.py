import numpy as np
import pytest
import zeleno as z

pytest.importorskip("triqs")
from triqs.gfs import BlockGf, Gf, MeshImFreq, MeshImTime, MeshReFreqPts
from h5 import HDFArchive
from zeleno.triqs import Samples, from_triqs, read_archive, to_triqs, write_archive


@pytest.mark.parametrize("mesh", [
    MeshReFreqPts(np.array([-3., -1e-8, 0., 0.3, 1.])),
    MeshImFreq(beta=3., statistic="Fermion", n_iw=4),
    MeshImTime(beta=5., statistic="Boson", n_tau=7),
])
def test_native_archive(mesh, tmp_path):
    g = Gf(mesh=mesh, target_shape=[2, 2])
    g.data[:] = np.arange(len(mesh))[:, None, None] + np.array([[1j, 2], [-3j, 4j]])
    block = BlockGf(name_list=["up", "down"], block_list=[g, g.copy()], make_copies=False)
    s = from_triqs(block)
    g.data[:] = 0
    np.testing.assert_array_equal(s["up"].data, block["down"].data)
    np.testing.assert_array_equal(s["up"].points, [p.value for p in mesh])
    path = tmp_path / "test.h5"
    write_archive(path, "G", s)
    with HDFArchive(str(path), "r") as a:
        assert isinstance(a["G"], BlockGf)
    out = read_archive(path, "G")
    assert list(out) == ["up", "down"]
    assert out["up"].mesh == mesh
    np.testing.assert_array_equal(out["up"].data, s["up"].data)
    with pytest.raises(FileExistsError):
        write_archive(path, "G", s)


def test_export_new_data():
    m = MeshReFreqPts(np.array([-1., 0., 2.]))
    s = Samples(m, np.array([1j, 2j, 3j]))
    np.testing.assert_array_equal(to_triqs(s).data, s.data)
    with pytest.raises(ValueError):
        Samples(m, np.ones(2))


def test_annotated_archive(tmp_path):
    a = z.Conventions({"unit":"eV","operators":"d up"})
    t = z.ImaginaryTimeGF([0,2,4],[-.5]*3,4,conventions=a)
    write_archive(tmp_path/"single.h5","G",t)
    a.require_compatible(read_archive(tmp_path/"single.h5","G",sampled=True).conventions)
    write_archive(tmp_path/"blocks.h5","G",{"up":t,"dn":t})
    for mode in (False,True):
        restored = read_archive(tmp_path/"blocks.h5","G",sampled=mode)
        a.require_compatible(restored["up"].conventions)
    with pytest.raises(ValueError):
        from_triqs(to_triqs({"a":t}),conventions={"b":a})
    for wrong in ({"temperature":"0.5"},{"statistics":"boson"},{"quantity":"density"}):
        with pytest.raises(ValueError):
            from_triqs(to_triqs(t),conventions=z.Conventions(wrong))


@pytest.mark.parametrize("stat", [z.Statistics.fermion, z.Statistics.boson])
def test_sampled_thermal_blocks_keep_full_mesh(tmp_path, stat):
    iw = z.matsubara_grid(4,3.,stat,full=True)
    g = z.MatsubaraGF(iw.imag,1/(iw-.4),3.,stat)
    t = g.to_tau(np.linspace(0,3,33),[1.,.4])
    path = tmp_path/"sampled.h5"
    write_archive(path,"G",{"a":g,"b":g})
    result = read_archive(path,"G",sampled=True)["b"]
    assert result.statistics == stat and result.beta == 3.
    np.testing.assert_array_equal(result.values,g.values)
    np.testing.assert_array_equal(result.omega,g.omega)
    np.testing.assert_array_equal(from_triqs(to_triqs(t),sampled=True).values,t.values)
    with pytest.raises(ValueError,match="uniform"):
        to_triqs(g.to_tau([0,.4,3.]))


def test_real_exchange_requires_missing_metadata():
    g = z.RealFrequencyGF([-1,0,2],[1j,2j,3j],eta=.125)
    native = to_triqs(g)
    with pytest.raises(ValueError,match="statistics and eta"):
        from_triqs(native,sampled=True)
    copy = from_triqs(native,sampled=True,statistics=g.statistics,eta=g.eta)
    np.testing.assert_array_equal(copy.omega,g.omega)
    np.testing.assert_array_equal(copy.values,g.values)


def test_mixed_block_metadata(tmp_path):
    a = z.RealFrequencyGF([-1,1],[1j,2j],eta=.125)
    b = z.RealFrequencyGF([-1,1],[2.,3.],z.Statistics.boson,.25)
    t = z.ImaginaryTimeGF([0,4],[-1.,0.],4.)
    blocks = {"a":a,"tau":t,"b":b}
    native = to_triqs(blocks)
    metadata = {"a":(a.statistics,a.eta),"b":(b.statistics,b.eta)}
    path = tmp_path/"mixed.h5"
    write_archive(path,"G",blocks)
    result = read_archive(path,"G",sampled=True,real_metadata=metadata)
    assert list(result) == list(blocks)
    assert result["tau"].beta == t.beta
    for name in metadata:
        assert (result[name].statistics,result[name].eta) == metadata[name]
    same = from_triqs(to_triqs({"a":a,"t":t}),sampled=True,statistics=a.statistics,eta=a.eta)
    assert same["a"].eta == a.eta and same["t"].beta == t.beta
    for invalid in ({"a":metadata["a"]},dict(metadata,tau=metadata["a"]),dict(metadata,x=metadata["b"])):
        with pytest.raises(ValueError):
            from_triqs(native,sampled=True,real_metadata=invalid)
    with pytest.raises(ValueError):
        from_triqs(native,sampled=True,real_metadata=metadata,eta=.2)
