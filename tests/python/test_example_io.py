"""Use the standalone example as a consumer of the C++ text reader."""
from pathlib import Path
import os
import subprocess


def test_headerless_kk_and_damaged_rows(tmp_path):
    root = Path(__file__).resolve().parents[2]
    exe = tmp_path/"kk"
    subprocess.run([os.environ.get("CXX", "c++"), "-std=c++20", "-Iinclude",
                    "examples/kramers-kronig/example.cpp", "-o", exe], cwd=root, check=True)
    path = tmp_path/"input.dat"
    for header in ("", "# symmetric\n\n  # E ImG\n"):
        path.write_text(header+"-2 0\n-1 -1\n0 -2 # peak\n1 -1\n2 0")
        assert abs(float(subprocess.check_output([exe], cwd=tmp_path))) < 1e-14
    for line in ("0", "0 1 2", "0 nan", "0 -2x"):
        path.write_text(f"-2 0\n{line}\n2 0\n")
        result = subprocess.run([exe], cwd=tmp_path, capture_output=True, text=True)
        assert result.returncode != 0 and "input.dat:2:" in result.stderr
