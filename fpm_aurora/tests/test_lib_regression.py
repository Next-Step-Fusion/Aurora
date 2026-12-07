import os

import numpy as np
import pytest

import aurora
import plots as P
import support as S

pytestmark = pytest.mark.regression

IMPURITIES = ["C", "W"]
TOL_NZ = 1e-3      # max |nz - nz_conv| / max |nz_conv|, every step
TOL_N = 1e-4       # core impurity content, relative
TOL_P = 1e-3       # radiated power density, max over the core / peak
_RUNS = {}


def runs(lib, imp, substeps):
    """Library at the tested substeps, converged library, library at 1 substep, base Python."""
    key = (imp, substeps)
    if key not in _RUNS:
        case = S.Case(imp)
        _RUNS[key] = dict(case=case,
                          library=S.run_trace(lib, case, substeps),
                          converged=S.run_trace(lib, case, S.CONVERGED_SUBSTEPS),
                          one=S.run_trace(lib, case, 1),
                          python=case.python_run())
    return _RUNS[key]


def _python_traces(case, nz_t):
    """Core content [particles] and core radiated power [W] of a Python run, per step."""
    a = case.asim
    nzT = np.ascontiguousarray(np.transpose(nz_t, (0, 2, 1)))            # (nt, nion, nr)
    ne = np.repeat(a._ne[:1], len(nz_t), axis=0)
    Te = np.repeat(a._Te[:1], len(nz_t), axis=0)
    rad = aurora.radiation.compute_rad(case.imp, nzT, ne, Te, prad_flag=True,
                                       thermal_cx_rad_flag=False, spectral_brem_flag=False, sxr_flag=False)
    p = rad["line_rad"].sum(1) + rad["cont_rad"].sum(1)                  # (nt, nr) W/cm^3

    def vint(f):
        return aurora.grids_utils.vol_int(f, a.rvol_grid, a.pro_grid, a.Raxis_cm, rvol_max=a.rvol_lcfs)
    return dict(N_core=vint(nz_t.sum(2)), P_rad=vint(p),
                P_line=rad["line_rad"][-1].sum(0) * 1e6, P_cont=rad["cont_rad"][-1].sum(0) * 1e6)


def _lib_traces(run):
    w = run["w_m3"][:S.N_CORE]
    return dict(N_core=run["N_core"], P_rad=(run["P_line"] + run["P_cont"]) @ w)


@pytest.mark.parametrize("imp", IMPURITIES)
def test_trace_matches_converged(lib, imp, substeps, plot_dir):
    r = runs(lib, imp, substeps)
    case, lb, cv = r["case"], r["library"], r["converged"]
    time = case.asim.time_grid[1:]
    errors = {name: S.rel_error(r[name]["nz"], cv["nz"]) for name in ("library", "one")}
    errors["python"] = S.rel_error(r["python"], cv["nz"])
    if plot_dir:
        py = _python_traces(case, r["python"])
        name = f"{imp}_trace"
        P.profiles(plot_dir, name, imp, case.rho,
                   {"library": (case.rho, lb["nz"][-1]), "converged": (case.rho, cv["nz"][-1]),
                    "n_sub=1": (case.rho, r["one"]["nz"][-1]), "python": (case.rho, r["python"][-1])},
                   time[-1])
        xc = case.rho[:S.N_CORE]
        P.radiation(plot_dir, name, xc,
                    {"library": (lb["P_line"][-1], lb["P_cont"][-1]),
                     "converged": (cv["P_line"][-1], cv["P_cont"][-1]),
                     "python": (py["P_line"][:S.N_CORE], py["P_cont"][:S.N_CORE])}, time[-1])
        P.traces(plot_dir, name, time, {"library": _lib_traces(lb), "converged": _lib_traces(cv),
                                        "n_sub=1": _lib_traces(r["one"]), "python": py})
        P.errors(plot_dir, name, time, {"library": errors["library"], "n_sub=1": errors["one"],
                                        "python": errors["python"]})
        P.evolution(plot_dir, name, imp, case.rho, lb["nz"], time, every=2)
        with open(os.path.join(plot_dir, f"summary_{name}.txt"), "w") as f:
            f.write(f"{imp}, {len(time)} steps of {case.dts[0]:g} s; error of nz against the run "
                    f"with {S.CONVERGED_SUBSTEPS} substeps, max over the grid / peak\n")
            for k, e in errors.items():
                label = {"library": f"library, n_sub={substeps}", "one": "library, n_sub=1",
                         "python": "base Python, 1 substep"}[k]
                f.write(f"{label:28s} step 1: {e[0]:.2e}   steps 5..end: {e[4:].max():.2e}   "
                        f"last: {e[-1]:.2e}\n")

    assert errors["library"].max() <= TOL_NZ, f"nz error {errors['library'].max():.2e}"
    eN = np.max(np.abs(lb["N_core"] - cv["N_core"]) / cv["N_core"])
    assert eN <= TOL_N, f"N_core error {eN:.2e}"
    eP = S.rel_error(lb["P_line"] + lb["P_cont"], cv["P_line"] + cv["P_cont"]).max()
    assert eP <= TOL_P, f"radiation error {eP:.2e}"


@pytest.mark.parametrize("imp", IMPURITIES)
def test_populations_non_negative(lib, imp, substeps):
    r = runs(lib, imp, substeps)
    for name in ("library", "one", "converged"):
        assert r[name]["nz"].min() >= 0.0, f"{name}: min nz {r[name]['nz'].min():.3e}"


@pytest.mark.parametrize("imp", IMPURITIES)
def test_outputs_consistent_with_populations(lib, imp, substeps):
    r = runs(lib, imp, substeps)
    case, lb = r["case"], r["library"]
    nz = lb["nz"][-1]
    a, nc = case.asim, S.N_CORE
    Zs = np.arange(nz.shape[1])
    np.testing.assert_allclose(lb["n_Z1"][-1], (nz[:nc] * Zs).sum(1) * 1e6, rtol=1e-12)
    np.testing.assert_allclose(lb["n_Z2"][-1], (nz[:nc] * Zs**2).sum(1) * 1e6, rtol=1e-12)
    rad = aurora.radiation.compute_rad(case.imp, nz.T[None], a._ne[:1], a._Te[:1], prad_flag=True)
    for key, out in (("line_rad", "P_line"), ("cont_rad", "P_cont")):
        ref = rad[key][0].sum(0)[:nc] * 1e6
        err = np.max(np.abs(lb[out][-1] - ref)) / np.max(np.abs(ref))
        assert err <= 1e-10, f"{out}: {err:.2e}"
    N = aurora.grids_utils.vol_int(nz.sum(1), a.rvol_grid, a.pro_grid, a.Raxis_cm, rvol_max=a.rvol_lcfs)
    assert abs(lb["N_core"][-1] - N) <= 1e-11 * N


def test_restart_every_step(lib, substeps):
    """A new table and adapter each step, state handed over in the owner's buffers."""
    r = runs(lib, "C", substeps)
    case = r["case"]
    keys = [f"aurora_z{case.Z}_nz", f"aurora_z{case.Z}_vol_prev", f"aurora_z{case.Z}_reservoirs",
            "aurora_R0_prev"]
    state = {}
    for k, dt in enumerate(case.dts):
        t = S.Table(lib)
        S.configure(t, case, substeps)
        for key, v in state.items():
            t.put(key, v)
        assert t.call("aurora_nsfsim_init") == (0, "")
        S.plasma(t, case, dt)
        assert t.call("aurora_nsfsim_step") == (0, "")
        state = {key: t.get(key) for key in keys}
        t.free()
        np.testing.assert_array_equal(state[keys[0]], r["library"]["nz"][k], err_msg=f"step {k + 1}")


@pytest.mark.parametrize("D,V,dt", [(1.0, 0.0, 1e-3), (1.0, -20.0, 1e-3), (10.0, 0.0, 1e-3),
                                    (0.1, -5.0, 1e-3), (1.0, 0.0, 1e-2)])
def test_trace_positivity_scenarios(lib, D, V, dt):
    """Regimes where one substep of the base scheme goes negative (carbon, 20 steps, n_sub=1)."""
    case = S.Case("C", t_end=20 * dt, dt=dt)
    run = S.run_trace(lib, case, 1, D=D, V=V)
    ref = S.run_trace(lib, case, S.CONVERGED_SUBSTEPS, D=D, V=V)
    assert run["nz"].min() >= 0.0
    e = S.rel_error(run["nz"][-1:], ref["nz"][-1:])[0]
    assert e <= TOL_NZ, f"last-step error {e:.2e}"
