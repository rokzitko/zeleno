"""Compare the numerical output of each runnable example with its supplied reference."""
import argparse
from io import StringIO
import os
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory
import numpy as np

parser = argparse.ArgumentParser()
parser.add_argument("--cpp-dir", type=Path)
parser.add_argument("--matrix", action="store_true")
parser.add_argument("--hdf5", action="store_true")
parser.add_argument("--triqs", action="store_true")
args = parser.parse_args()
examples = Path(__file__).resolve().parent
for script in sorted(examples.glob("*/example.py")):
    directory = script.parent
    name = directory.name
    if name.startswith("matrix") and not args.matrix:
        continue
    if name == "triqs" and not args.triqs:
        continue
    commands = []
    if name != "nrg-files" or args.hdf5:
        commands.append([sys.executable, script.name])
    if args.cpp_dir and (directory / "example.cpp").exists():
        commands.append([args.cpp_dir.resolve() / f"example_{name}"])
    expected = np.loadtxt(directory / "reference.dat", ndmin=2)
    for cmd in commands:
        result = subprocess.check_output(cmd, cwd=directory, text=True)
        actual = np.loadtxt(StringIO(result), ndmin=2)
        np.testing.assert_allclose(actual, expected, rtol=2e-12, atol=2e-13, err_msg=name)
        print(name, cmd[0], "OK")

# Chapter listings must also work as standalone programs from the project root.
for chapter in [examples.parent/"README.md", *sorted((examples.parent/"docs").glob("*.md"))]:
    if chapter.stem == "exchange" and not args.triqs:
        continue
    text = chapter.read_text()
    for block in re.finditer(r"^```(python|cpp)\n(.*?)^```$", text, re.M | re.S):
        language, source = block.groups()
        if language == "cpp" and not args.cpp_dir:
            continue
        line = text.count("\n", 0, block.start()) + 1
        print(f"{chapter.name}:{line} {language}", flush=True)
        if language == "python":
            subprocess.run([sys.executable, "-"], input=source, cwd=examples.parent,
                           text=True, stdout=subprocess.DEVNULL, check=True)
        else:
            with TemporaryDirectory() as tmp:
                exe = Path(tmp)/"chapter"
                subprocess.run([os.environ.get("CXX", "c++"), "-std=c++20", "-Iinclude",
                                "-x", "c++", "-", "-o", exe], input=source,
                               cwd=examples.parent, text=True, check=True)
                subprocess.run([exe], cwd=examples.parent, stdout=subprocess.DEVNULL, check=True)
