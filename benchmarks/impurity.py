"""Generate independent SIAM measurements. Run one solver per environment, serially."""
import argparse
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np


# Half-bandwidth 1, flat Gamma = -Im Delta, full Hartree term in Sigma.
beta, U, gamma = 128., .6, .1
omega = (2*np.arange(8)+1)*np.pi/beta


def nrg(folder):
    twists = np.arange(1,5)/4
    data = {"twists": twists}
    thermo, iw = [], []
    for j, twist in enumerate(twists):
        run = folder/str(j)
        run.mkdir()
        (run/"param").write_text(f"""[param]
model=SIAM
symtype=QS
band=flat
U={U}
Gamma={gamma}
delta=0
Lambda=2
z={twist}
discretization=Z
keep=800
Nmax=26
T={1/beta}
ops=A_d n_d n_d^2
specd=A_d-A_d
fdm=true
fdmmats=true
fdmexpv=true
mats={len(omega)}
savebins=true
bins=300
emin=1e-10
broaden=false
prec_xy=16
width_custom=26
prec_custom=16
""")
        for cmd in ("nrginit++", "nrg"):
            subprocess.run([cmd], cwd=run, check=True)
        # Keep the original integrated bin weights and the independent direct
        # FDM Matsubara measurement, before any averaging or broadening.
        data[f"bins{j}"] = np.fromfile(run/"spec_FDM_dens_A_d-A_d.bin").reshape(-1,2)
        w, re, im = np.loadtxt(run/"spec_FDMmats_dens_A_d-A_d.dat").T
        np.testing.assert_allclose(w,omega,rtol=1e-13)
        iw.append(re+1j*im)
        t, n, n2 = np.loadtxt(run/"customfdm")
        assert t == 1/beta
        thermo.append([n,n2])
    return dict(data, iw=iw, thermo=thermo)


def cthyb():
    from triqs_cthyb import Solver
    from triqs.operators import n
    from triqs.atom_diag import trace_rho_op
    from triqs.gfs import Flat, inverse, iOmega_n
    from triqs.utility import mpi

    if mpi.size != 1:
        raise ValueError("Use one process per independent chain")
    seeds = 83102+7919*np.arange(16)
    iw, thermo, signs = [], [], []
    spins = ["up","dn"]
    double = n("up",0)*n("dn",0)
    for seed in seeds:
        s = Solver(beta=beta, gf_struct=[(b,1) for b in spins], n_iw=512, n_tau=4097)
        for b, g in s.G0_iw:
            g << inverse(iOmega_n+U/2-2*gamma/np.pi*Flat(1.))
            np.testing.assert_allclose(g.data[512:520,0,0],
                1/(1j*omega+U/2+2j*gamma/np.pi*np.arctan(1/omega)),rtol=1e-12)
        s.solve(h_int=U*double, n_cycles=100000, n_warmup_cycles=5000, length_cycle=50,
                random_seed=int(seed), measure_density_matrix=True, use_norm_as_weight=True,
                verbosity=0)
        signs.append(s.average_sign)
        iw.append([s.G_iw_raw[b].data[512:520,0,0].copy() for b in spins])
        thermo.append([trace_rho_op(s.density_matrix,op,s.h_loc_diagonalization)
                       for op in (n("up",0),n("dn",0),double)])
    return dict(seeds=seeds, iw=iw, thermo=thermo, sign=signs)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("solver", choices=("nrg","cthyb"))
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    with TemporaryDirectory() as work:
        results = nrg(Path(work)) if args.solver == "nrg" else cthyb()
    with args.output.open("xb") as f:
        np.savez_compressed(f,beta=beta,U=U,gamma=gamma,omega=omega,**results)
