"""Reproducible wall times for the direct and cached scalar paths and native bins."""
import argparse
from pathlib import Path
import platform
import resource
import tempfile
from time import perf_counter

import numpy as np
import zeleno as z


def timed(name, f):
    start = perf_counter()
    value = f()
    print(f"{name}: {perf_counter()-start:.6f} s")
    return value


parser = argparse.ArgumentParser()
parser.add_argument("--points", type=int, default=6310)
parser.add_argument("--bins", type=int, default=100000)
parser.add_argument("--workers", type=int, default=4)
args = parser.parse_args()
if args.points < 4 or args.bins < 1 or args.workers < 1:
    parser.error("need >=4 knots, >=1 bin and >=1 worker")
print(platform.platform(), platform.machine(), args)
x = np.geomspace(1e-9,4,args.points//2)
x = np.r_[-x[::-1], [0.] if args.points%2 else [], x]
y = (1-x*x/16)/(1+100*x*x)
s = z.Spectrum(x,y,interpolation=z.Interpolation.steffen)
w = np.asarray(x,complex)
ref = timed("direct",lambda: np.array([s(v) for v in w]))
plan = timed("build",lambda: z.TransformPlan(s))
out = np.empty_like(w)
timed("cached",lambda: plan.evaluate_into(w,out))
parallel = np.empty_like(w)
timed("parallel",lambda: plan.evaluate_into(w,parallel,args.workers))
np.testing.assert_array_equal(out,parallel)
print("maximum absolute error:",np.max(abs(ref-out)))
np.testing.assert_allclose(out,ref,rtol=5e-13,atol=5e-13)
with tempfile.TemporaryDirectory() as folder:
    path = Path(folder)/"bins"
    with path.open("wb") as stream:
        for i in range(0,args.bins,8192):
            j = np.arange(i,min(args.bins,i+8192))
            np.column_stack((x[j%len(x)],np.full(len(j),1/args.bins))).tofile(stream)
    mesh = x[np.linspace(0,len(x)-1,min(513,len(x)),dtype=int)]
    def broaden(workers):
        return z.nrg_broaden_file(str(path),mesh,.3,.01,z.Crossover.peak,workers=workers)
    serial = timed("streamed",lambda: broaden(1))
    np.testing.assert_array_equal(serial,timed("parallel streamed",lambda: broaden(args.workers)))
rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
print("process peak MiB:",rss/(2**20 if platform.system()=="Darwin" else 1024))
