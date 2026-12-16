"""Run the installed library's scientific validation suite, including archived solver data."""
import argparse
import json
from pathlib import Path
import platform
from zipfile import BadZipFile

import numpy as np
import zeleno as z
from . import _references as ref


def _ed(check):
    ed, u, beta, eb, v = -.26, .8, 9., .18, .32
    e, p, ops, n, double = ref.impurity(ed,u,beta,(eb,v))
    a, _, q = ops
    g = z.GF(z.lehmann(e,a,beta).spectrum)
    f = z.GF(z.lehmann(e,q,a,beta).spectrum)
    delta = v**2/(z.GF.frequency()-eb)
    sigma = f*g.inverse()
    points = [.15j,.25+.35j,-.6+.1j]
    check("ED: thermal propagator",max(abs(g(w)-ref.resolvent(e,p,[a],w)[0,0]) for w in points),2e-13)
    check("ED: per-spin charge",abs(g.spectrum.occupation(1/beta)-n),2e-13)
    check("ED: interaction energy",abs(z.matsubara_sum_product(sigma,g,beta)-u*double),2e-12)
    report = z.audit_impurity(g,sigma,delta,u,ed,beta,n,double)
    check("ED: unresolved or failed identities",
          sum(f.status != z.Status.passed for f in report if f.test != "Friedel"),0)
    check("ED: estimator vs Dyson",max(abs(sigma(w)-z.self_energy(1/(w-ed-delta(w)),g(w)).value)
                                        for w in points),2e-12)
    iw = z.matsubara_grid(16,beta)
    lo, hi = z.occupation_bounds(g(iw),beta,(ed+u*n)**2+v*v+u*u*n*(1-n),first_moment=ed+u*n)
    check("ED: occupation outside bounds",max(lo-n,n-hi,0.),0.)
    bad = z.audit_impurity(g,sigma-u*n,delta,u,ed,beta,n,double)
    failures = {f.test for f in bad if f.status == z.Status.failed}
    check("Missing Hartree: undetected violations",len({"Dyson","Hartree"}-failures),0)
    # At particle-hole symmetry the even singlet is the ground state
    # for |pairing| > U/2. The odd doublet is |pairing|-U/2 above it.
    pair = .48+.36j
    e, p, ops, _, _ = ref.impurity(-u/2,u,200.,pairing=pair)
    s = z.lehmann(e,ops[0],200.).spectrum
    gap = abs(pair)-u/2
    check("Paired dot: excitation gap",abs(e[1]-e[0]-gap),1e-14)
    check("Paired dot: addition residue",abs(s.weight(gap-1e-6,gap+1e-6)-.5),1e-13)
    if z.build_info["eigen"]:
        a = z.matrix_lehmann(e,ops[:2],200.).spectrum
        w = .3j
        check("Paired dot: anomalous phase",abs(a(w)[0,1]-pair/abs(pair)*gap/(w*w-gap*gap)),2e-13)
        e, p, ops, _, _ = ref.impurity(ed,u,beta,(eb,v),pair)
        a = z.matrix_lehmann(e,ops[:2],beta).spectrum
        check("Paired bath: Nambu propagator",
              max(np.linalg.norm(a(w)-ref.resolvent(e,p,ops[:2],w)) for w in points),5e-13)


def _dmft(check):
    # Solve the *lattice* fixed point on the imaginary axis by bracketing
    # -Im G, independently of the direct algebraic impurity solution.
    h = z.GF(z.Spectrum.from_bands([z.Band([-1,1],[2/np.pi]*2,left_power=.5,right_power=.5)]))
    for u in (.6,1.,1.4):
        error = 0.
        for eta in (.002,.02,.2,2.):
            lo, hi = 0., 2.
            for _ in range(60):
                y = (lo+hi)/2
                sigma = (u/2)**2/(1j*(eta+y/4))
                if -h(1j*eta-sigma).imag > y:
                    lo = y
                else:
                    hi = y
            g, s = ref.falicov_kimball(u,1j*eta)
            error = max(error,abs(-1j*y-g),abs(sigma-s)/max(1.,abs(s)))
        check(f"Falicov-Kimball: U={u:g}",error,3e-12)
    def lattice(w):
        _, sigma = ref.falicov_kimball(1.,w)
        return -h(w-sigma).imag/np.pi
    exponent = np.log(lattice(8e-12)/lattice(1e-12))/np.log(8.)
    check("Critical DOS exponent",abs(exponent-1/3),1e-7)
    w = 1e-7j
    g, _ = ref.falicov_kimball(1.4,w)
    residue = w*z.self_energy(1/(w-g/4),g).value
    check("Insulating pole residue",abs(residue-(.7**2-.25)),1e-12)


def _dynamics(check):
    t = np.linspace(0,2,81)
    h = np.array([[-.3,.7j],[-.7j,.5]])
    occ = [.8,.1]
    def level(j, weight):
        phase = weight*np.exp(-1j*h[j,j]*(t[:,None]-t))
        return z.Contour(z.Keldysh(t,1j*occ[j]*phase,-1j*(1-occ[j])*phase))
    g = z.contour_dyson(level(0,1.),level(1,abs(h[0,1])**2)).real
    lesser = np.array([[g(z.Component.lesser,i,j) for j in range(len(t))] for i in range(len(t))])
    check("Quench: two-time lesser function",np.max(abs(lesser-ref.quench(t,h,occ))),3e-4)
    a = z.Spectrum([-1,1],[.5,.5])
    sigma = z.second_order(a,a,a,.4,0.,atol=1e-10,rtol=1e-6)
    check("Second order: continuum integral",
          max(abs(sigma(w)-ref.second_order(w,.4)) for w in [.45j,.85+.4j]),1e-7)


def _solvers(check, directory):
    with np.load(directory/"nrg.npz") as nr, np.load(directory/"cthyb.npz") as ct:
        for data, shapes in [(nr,dict(twists=(4,),iw=(4,8),thermo=(4,2))),
                             (ct,dict(seeds=(16,),iw=(16,2,8),thermo=(16,3),sign=(16,)))]:
            for key, shape in dict(shapes,omega=(8,),U=(),gamma=(),beta=()).items():
                x = data[key]
                if x.shape != shape or not np.isfinite(x).all():
                    raise ValueError(f"Invalid solver data: {key}")
        for key in ("omega","U","gamma","beta"):
            if not np.array_equal(nr[key],ct[key]):
                raise ValueError(f"Different solver parameters: {key}")
        w = nr["omega"]
        if (nr["beta"],nr["U"],nr["gamma"]) != (128.,.6,.1):
            raise ValueError("Unexpected Anderson model parameters")
        if not np.array_equal(nr["twists"],np.arange(1,5)/4):
            raise ValueError("Unexpected NRG twists")
        check("Solver frequency mesh",max(abs(w-z.matsubara_grid(8,128).imag)),2e-15)
        runs = [[z.Pole(x,v) for x,v in nr[f"bins{j}"]] for j in range(len(nr["twists"]))]
        s = z.Spectrum.from_poles(z.z_average(runs))
        g = s(1j*w)
        direct = nr["iw"].mean(axis=0)
        check("NRG: spectral mass",abs(s.moment(0)-1),1e-9)
        # The archived FDM data have small negative bins. Keep their signs:
        # a budget on their sum does not turn them into a positive measure.
        negative = [-p.weight.real for p in s.poles if p.weight.real < 0.]
        positivity = next(f for f in z.diagnose_fermion(s) if f.test == "Pole positivity")
        check("NRG: total negative weight",sum(negative),1e-8)
        check("NRG: incorrect positivity diagnosis",int(bool(negative) != (positivity.status == z.Status.failed)),0)
        check("NRG: bins vs direct FDM, omega |dG|",max(w*abs(g-direct)),1.6e-5)
        check("NRG: worst individual twist, omega |dG|",
              max(np.max(w*abs(z.Spectrum.from_poles(run)(1j*w)-obs)) for run,obs in zip(runs,nr["iw"])),1.6e-5)
        charge, square = nr["thermo"].mean(axis=0)
        double = (square-charge)/2
        check("NRG: spectral vs thermal charge",abs(s.occupation(1/128)-charge/2),1e-9)
        # One independent result per seed; keep both spin channels paired.
        mc = ct["iw"].mean(axis=1)
        thermo = ct["thermo"]
        if len(set(ct["seeds"])) != len(mc) or not np.all(ct["sign"] == 1):
            raise ValueError("Expected distinct seeds and a sign-free impurity")
        def stats(x):
            return x.mean(axis=0),x.std(axis=0,ddof=1)/np.sqrt(len(x))
        n, dn = stats(thermo[:,:2].mean(axis=1))
        d, dd = stats(thermo[:,2])
        im, di = stats(-mc.imag)
        re, dr = stats(mc.real)
        check("CT-HYB: charge symmetry",abs(n-.5),4*dn)
        check("CT-HYB: real part at symmetry",max(abs(re)/dr),4.)
        spin = ct["iw"][:,0]-ct["iw"][:,1]
        for part,x in [("Re",spin.real),("Im",spin.imag)]:
            mean, se = stats(x)
            check(f"CT-HYB: {part} spin difference in SE",np.max(abs(mean)/se),4.)
        check("NRG vs CT-HYB: double occupancy",abs(d-double),.005+4*dd)
        check("NRG vs CT-HYB: Im G / allowance",max(w*abs(im+g.imag)/(.01+4*w*di)),1.)
        return dict(model=dict(half_bandwidth=1.,U=.6,epsilon_d=-.3,gamma=.1,beta=128.),
                    twists=nr["twists"].tolist(),seeds=ct["seeds"].tolist(),
                    nrg_positivity=positivity.status.name,negative_bins=len(negative),
                    negative_weight=sum(negative),occupation_cthyb=float(n),occupation_stderr=float(dn),
                    omega=w.tolist(), nrg=(-g.imag).tolist(), cthyb=im.tolist(), stderr=di.tolist(),
                    double_nrg=float(double),double_cthyb=float(d),double_stderr=float(dd))


def _controls(check):
    m = [1.,0.,1.]
    for value, expected in [(-.30j,z.Status.passed),(-.25j,z.Status.failed)]:
        status = z.check_joint([1j,3j],[-.5j,value],m)[-1].status
        check(f"Joint test: expect {expected.name}",int(status != expected),0)
    w = 1j*2**27
    s = z.Spectrum.from_poles([z.Pole(-1,.5),z.Pole(1,.5)])
    result = z.self_energy(1/w,s(w))
    check("Unresolved Dyson: reported digits",z.attainable_digits(result.cancellation),0)
    check("Spectral Dyson: scaled residual",abs(w*(z.GF.frequency()-z.GF(s).inverse())(w)-1),1e-14)
    for h in (.1,.01):
        g = -1j/(h+np.arctan(h)-np.arctan(h/2))
        lo, hi = z.spectral_bounds([h],[g],1.,isolated=True).pole
        check(f"Gap: pole enclosure eta={h:g}",max(lo-2/3,2/3-hi,0.),0.)


def run(directory=None):
    """Return numerical discrepancies and thresholds, with no network or external executables."""
    checks = []
    def check(name, error, tolerance):
        if not np.isfinite(error) or not np.isfinite(tolerance):
            raise ValueError(f"{name}: nonfinite validation result")
        checks.append(dict(name=name,error=float(error),tolerance=float(tolerance),passed=bool(error<=tolerance)))
    _controls(check)
    _ed(check)
    _dmft(check)
    _dynamics(check)
    solvers = _solvers(check,Path(directory) if directory else Path(__file__).parent)
    return dict(build=z.build_info,platform=platform.platform(),python=platform.python_version(),
                numpy=np.__version__,checks=checks,solvers=solvers,passed=all(row["passed"] for row in checks))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--json",action="store_true",help="emit the report as JSON")
    parser.add_argument("--data-dir",type=Path,help="read regenerated nrg.npz and cthyb.npz here")
    args = parser.parse_args()
    try:
        result = run(args.data_dir)
    except (OSError,ValueError,KeyError,ArithmeticError,RuntimeError,BadZipFile) as exc:
        if args.json:
            print(json.dumps(dict(build=z.build_info,passed=False,error=str(exc))))
            return 1
        parser.error(str(exc))
    if args.json:
        print(json.dumps(result,allow_nan=False,indent=2))
    else:
        print(result["build"],result["platform"],"NumPy",result["numpy"])
        print(f"{'Check':44} {'Discrepancy':>12} {'Limit':>12}")
        for r in result["checks"]:
            print(f"{r['name']:44} {r['error']:12.5g} {r['tolerance']:12.5g}",
                  "PASS" if r["passed"] else "FAIL")
        s = result["solvers"]
        print("NRG strict pole positivity: {} ({} negative bins, weight {:.5g})".format(
            s["nrg_positivity"],s["negative_bins"],s["negative_weight"]))
        print("First -Im G: NRG {:.7f}; CT-HYB {:.7f} +/- {:.7f}".format(
            s["nrg"][0],s["cthyb"][0],s["stderr"][0]))
        print("Double occupancy: NRG {:.7f}; CT-HYB {:.7f} +/- {:.7f}".format(
            s["double_nrg"],s["double_cthyb"],s["double_stderr"]))
    return int(not result["passed"])


if __name__ == "__main__":
    raise SystemExit(main())
