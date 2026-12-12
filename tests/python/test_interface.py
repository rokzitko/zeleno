import ast
from pathlib import Path

import numpy as np
import zeleno as z


def test_installed_backend_and_stubs_agree():
    package = Path(z.__file__).parent
    assert z.__version__ == z.build_info["version"]
    assert z.build_info["compiler"] and z.build_info["cxx_standard"] == 20
    assert z.build_info["eigen"] == hasattr(z, "MatrixSpectrum")
    assert (package/"py.typed").exists()
    stubs = ast.parse((package/"_core.pyi").read_text())
    names = {node.name for node in stubs.body if isinstance(node,(ast.ClassDef,ast.FunctionDef))}
    assert {name for name in vars(z._core) if not name.startswith("_")} <= names
    assert ("MatrixSpectrum" in names) == z.build_info["eigen"]


def test_interactive_results_and_owned_arrays():
    assert "retarded" in z.Spectrum.__doc__
    assert "cancellation" in z.self_energy.__doc__
    assert "full ordered" in z.iw_to_tau.__doc__
    s = z.Spectrum([-1,0,1],[0,1,0])
    assert "density=" in repr(s)
    sample = s.density
    assert isinstance(sample,np.ndarray)
    sample[1] = 0
    assert s.moment(0) == 1
    assert "cancellation=" in repr(z.self_energy(1.,.5))
    assert "frequency=" in repr(z.diagnose_fermion(s)[1])
