"""Population checks: the Fortran module itself and the input checks of the adapter.

What each test checks is described in README.md of this folder.
"""
import shutil
import subprocess

import numpy as np
import pytest

import support as S

Z, NION = 6, 7
NC, NR = S.N_CORE, S.N_CORE + S.N_SOL


@pytest.mark.parametrize("flags", [["-O2", "-fno-automatic"],
                                   ["-O0", "-g", "-fcheck=all", "-ffpe-trap=invalid,zero", "-fno-automatic"]],
                         ids=["release-like", "debug"])
def test_population_module(tmp_path, flags):
    """population_unit.f90 against ../src/aurora_population.f90, compiled with gfortran."""
    if shutil.which("gfortran") is None:
        pytest.skip("gfortran not found")
    exe = tmp_path / "population_unit"
    subprocess.run(["gfortran", *flags, str(S.PACKAGE / "src" / "aurora_population.f90"),
                    str(S.HERE / "population_unit.f90"), "-o", str(exe)],
                   cwd=tmp_path, check=True, capture_output=True)
    run = subprocess.run([str(exe)], cwd=tmp_path, capture_output=True, text=True)
    assert run.returncode == 0 and "PASS" in run.stdout, run.stdout


_CASE = {}


def _call(lib, nz0, entry):
    if "C" not in _CASE:
        _CASE["C"] = S.Case("C", t_end=0.002)
    c = _CASE["C"]
    t = S.Table(lib)
    S.configure(t, c)
    t.put(f"aurora_z{Z}_nz", nz0.copy())
    assert t.call("aurora_nsfsim_init") == (0, "")
    S.plasma(t, c, 1e-9, src=0.0)
    before = t.bufs[f"aurora_z{Z}_nz"].copy()
    e = t.call(entry)
    after = t.bufs[f"aurora_z{Z}_nz"].copy()
    t.free()
    return e, before, after


def _cases():
    base = np.zeros((NR, NION))
    base[:NC, 4], base[:NC, 6] = 1e10, 5e9
    a = base.copy(); a[10, 2] = -1e-8                                   # roundoff of the node
    b = base.copy(); b[10, 2] = -1e5                                    # real undershoot
    c = base.copy(); c[NC + 5, :] = 0.0; c[NC + 5, 3] = -1e-30           # empty node
    d = base.copy(); d[NC + 5, :] = 0.0; d[NC + 5, 3] = 1e-20; d[NC + 5, 2] = -1e-30
    u = 100 * base; u[NC + 5, :] = 0.0; u[NC + 5, :3] = [1e-3, -2e-3, 0.0]
    return [("roundoff -1e-8, node max 1e10", a, True),
            ("undershoot -1e5, node max 1e10", b, False),
            ("empty node, -1e-30", c, False),
            ("node max 1e-20, -1e-30", d, False),
            ("peak 1e12, node [1e-3, -2e-3, 0]", u, False)]


@pytest.mark.parametrize("entry", ["aurora_nsfsim_step", "aurora_nsfsim_sync"])
@pytest.mark.parametrize("name,nz0,accepted", _cases(), ids=[c[0] for c in _cases()])
def test_adapter_input_check(lib, entry, name, nz0, accepted):
    e, before, after = _call(lib, nz0, entry)
    if accepted:
        assert e == (0, ""), e
        assert after[10].sum() == pytest.approx(before[10].sum(), rel=1e-14)  # node total kept
    else:
        assert e == (4, f"aurora_z{Z}_nz"), e
        np.testing.assert_array_equal(after, before)                          # input untouched
