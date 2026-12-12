from pathlib import Path
from tempfile import TemporaryDirectory

import h5py
import numpy as np
import zeleno as z

rows = np.loadtxt("input.dat")
bins = rows[:, :2]
inelastic = rows[:,0] != 0
with TemporaryDirectory() as tmp:
    binary = Path(tmp)/"spec.bin"
    archive = Path(tmp)/"spec.h5"
    bins.tofile(binary)
    with h5py.File(archive, "w") as f:
        f["spectrum_version"] = [1]
        f["spectrum"] = np.bytes_("local")
        f["adaptive"], f["imaginary"], f["averaged_runs"] = [1], [0], [1]
        f["run"] = [1., 2., .1, 1.]
        f["bins"] = bins
        f["sensitivity/bins"] = rows[inelastic][:, [0,2,1]]
        f["sensitivity/elastic"] = [bins[~inelastic,1].sum()]

    s = z.read_bins(binary)
    record = z.read_nrg_h5(archive)
    run = record.adaptive
    mass = run.elastic+sum(line.weight for line in run.bins)
    args = ([-1., 0., 1.], .4, .1, z.Crossover.peak)
    streamed = z.nrg_broaden_file(str(binary), *args, chunk_size=1, workers=2)
    np.testing.assert_allclose(streamed, z.nrg_broaden(record.ordinary.poles, *args))
    print(s.moment(0).real, record.ordinary.moment(0).real, mass.real,
          s.moment(1).real, streamed[1].real)
