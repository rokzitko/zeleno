"""Compare the numerical output of each runnable example with its supplied reference."""
import argparse
from io import StringIO
from pathlib import Path
import subprocess
import sys
import numpy as np

parser = argparse.ArgumentParser()
parser.add_argument("--cpp-dir", type=Path)
parser.add_argument("--matrix", action="store_true")
parser.add_argument("--triqs", action="store_true")
args = parser.parse_args()
for script in sorted(Path(__file__).parent.glob("*/example.py")):
    directory = script.parent
    name = directory.name
    if name in ("matrix", "matrix-bath", "matrix-coincidence", "matrix-poles", "matrix-nambu") and not args.matrix:
        continue
    if name == "triqs" and not args.triqs:
        continue
    commands = [[sys.executable, script.name]]
    if args.cpp_dir and (directory / "example.cpp").exists():
        commands.append([args.cpp_dir.resolve() / f"example_{name}"])
    expected = np.loadtxt(directory / "reference.dat")
    for cmd in commands:
        result = subprocess.check_output(cmd, cwd=directory, text=True)
        actual = np.loadtxt(StringIO(result))
        np.testing.assert_allclose(actual, expected, rtol=2e-12, atol=2e-13, err_msg=name)
        print(name, cmd[0], "OK")
