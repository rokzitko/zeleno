"""Small solver conventions on public, synthetic inputs. See CONTRIBUTING.md."""
import os
from pathlib import Path
import subprocess

import numpy as np
import zeleno as z


def test_nrg_bins_and_endpoint_prescription(tmp_path):
    # Native reference columns: NRG Ljubljana 2026.12, mats and analytic kk.
    peaks = np.array([[-.8,.15],[-.2,.25],[.1,.5],[.65,.1]])
    peaks.tofile(tmp_path/"peaks.bin")
    s = z.read_bins(tmp_path/"peaks.bin")
    iw = np.array([z.matsubara(j,8.) for j in range(6)])
    ref = np.array([-.008648266089884241-1.843465431773403j, .022519259243018633-.7798536966051874j,
                    .011400163449764038-.49142317478027225j, .00646797830491549-.3568763603064335j,
                    .004095545460739754-.2796089200353572j, .0028070978694186804-.22964823274524837j])
    w = np.array([-1.,-.6,-.2,-.05,.05,.2,.6,1.])
    im = -np.array([.04,.3,1.2,.95,.8,.42,.3,.06])
    re = [-.3701197421963194,-.6661883733356236,-.08646555366190263,.3367585321824954,
          .4919099579321491,.4797251433525356,.4068078213715352,.3180900371590467]
    np.testing.assert_allclose([s(1j*v) for v in iw], ref, atol=2e-15, rtol=0)
    actual = z.kramers_kronig(w,im,w,interpolation=z.Interpolation.steffen,endpoint=z.KKEndpoint.subtracted)
    np.testing.assert_allclose(actual, re, atol=5e-15, rtol=0)
    if "ZELENO_NRG_TOOLS" in os.environ:
        tools = Path(os.environ["ZELENO_NRG_TOOLS"]).resolve()
        np.savetxt(tmp_path/"im", np.column_stack((w,im)))
        subprocess.run([tools/"mats","-o","-O","mats.dat","peaks.bin","1",".125","6"],cwd=tmp_path,check=True)
        subprocess.run([tools/"kk","-a","analytic","-i","steffen","im","re"],cwd=tmp_path,check=True)
        np.testing.assert_allclose(np.loadtxt(tmp_path/"mats.dat"),np.c_[iw,ref.real,ref.imag],atol=2e-15,rtol=0)
        np.testing.assert_allclose(np.loadtxt(tmp_path/"re"),np.c_[w,re],atol=5e-15,rtol=0)


def test_struktura_dispersion_residual():
    # Struktura 1.0.0 reports H_regular - H_KK_regular, not H_KK itself.
    x = np.array([-2.,-.75,.25,2.])
    gamma = np.array([.03,.36,.25,.02])
    tail = np.array([.15,0.,.34])
    w = np.array([-3.,-.4,0.,.6,3.])
    ref = [.04025135673249801,-.04228016647669094,-.08721141480734683,
           -.11822078965625699,-.02561855949178075]
    s = z.Spectrum(x,gamma/np.pi)
    values = [z.completed_transform(s,v,tail/np.pi,.12).value for v in w]
    np.testing.assert_allclose(.12-np.real(values),ref,atol=2e-15,rtol=0)
    if os.environ.get("ZELENO_STRUKTURA") == "1":
        import struktura as st
        h = np.full((len(x),1,1),.12,complex)
        sigma = st.self_energy(st.frequency_mesh(x,T=0.),hermitian=h,gamma=gamma[:,None,None].astype(complex),copy=True)
        exterior = st.self_energy_tail(np.array([.12,0.,0.],complex)[:,None,None],tail.astype(complex)[:,None,None])
        sigma = st.configure_self_energy(sigma,tail=exterior)
        result = st.kramers_kronig(sigma,st.frequency_mesh(w,T=0.),strict=True)
        np.testing.assert_allclose(result.values[:,0,0],ref,atol=2e-15,rtol=0)


def test_half_filled_impurity_step():
    # Scalar DMFT conventions on the half-filled atom. The same mu and
    # Hartree term must enter the estimator and the impurity reconstruction.
    w = np.array([-3.,-1.,-.25,0.,.25,1.,3.])
    q = w+.125j
    mu = 1.
    g = .5/(q+1)+.5/(q-1)
    f = 1/(q-1)
    result = z.compare_self_energy(w,mu,g,f,f,2*f)
    assert result.ratio.violations == result.symmetric.violations == 0
    for estimator in (result.ratio,result.symmetric):
        np.testing.assert_allclose(estimator.raw,mu+1/q,rtol=3e-15,atol=1e-15)
        impurity = np.array([z.dyson(1/(v+mu),s).value for v,s in zip(q,estimator.raw)])
        np.testing.assert_allclose(-impurity.imag/np.pi,-g.imag/np.pi,rtol=2e-14)
    atom = z.Spectrum(poles=[z.Pole(-1,.5),z.Pole(1,.5)])
    row, = z.separate_bath_poles(z.bath_poles(atom),[z.Pole(0.,1.)])
    assert row.status == z.PoleStatus.cancelled and row.bath is None
    assert abs(2*atom.occupation(.125)-1.) < 2e-15
