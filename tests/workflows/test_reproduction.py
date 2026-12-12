"""Check that the offline listings suffice to reproduce the tabulated numbers."""
from pathlib import Path
import shutil
import subprocess
import sys

import numpy as np
import pytest

examples = Path(__file__).resolve().parents[2]/"examples"


@pytest.mark.parametrize("directory",sorted(p.parent for p in examples.glob("*/reference.py")),
                         ids=lambda d: d.name)
def test_regenerate_tables(directory,tmp_path):
    generator = directory/"generate.py"
    if generator.exists():
        subprocess.run([sys.executable,generator],cwd=tmp_path,check=True)
        np.testing.assert_allclose(np.loadtxt(tmp_path/"input.dat"),np.loadtxt(directory/"input.dat"),
                                   rtol=2e-15,atol=2e-16)
    else:
        shutil.copyfile(directory/"input.dat",tmp_path/"input.dat")
    subprocess.run([sys.executable,directory/"reference.py"],cwd=tmp_path,check=True)
    np.testing.assert_allclose(np.loadtxt(tmp_path/"reference.dat"),np.loadtxt(directory/"reference.dat"),
                               rtol=2e-12,atol=2e-13)
