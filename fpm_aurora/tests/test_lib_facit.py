import numpy as np
import pytest

import aurora
import plots as P
import support as S

TOL = 1e-10
_START = {}


def start_state(imp):
    """FACIT needs an impurity profile: the end of the base Python run (clipped at 0, as the base)."""
    if imp not in _START:
        case = S.Case(imp)
        _START[imp] = (case, np.asfortranarray(np.maximum(case.python_run()[-1], 0.0)))
    return _START[imp]


def python_reference(case, nz0, geom, rm):
    """Used D [m^2/s] and V [m/s] on the core grid: anomalous + FACIT, rvol coordinate.

    The library calls FACIT off the axis only; on the axis D is that of the first
    off-axis point and V = 0 (symmetry). It always passes the contours of the keys
    (RV, ZV), so the reference does too. FACIT D, V refer to the midplane radius
    r_mid = (max R - min R)/2 of each contour; the library converts them to rvol:
    D * (d rvol/d r_mid)^2, V * (d rvol/d r_mid).
    """
    a, nc = case.asim, S.N_CORE
    Rc, Zc = geom["plasma_R_contours"], geom["plasma_Z_contours"]
    r_mid = 0.5 * (Rc.max(1) - Rc.min(1))
    Ti = np.maximum(a._Ti[0][:nc], 1.01)
    Te = np.maximum(a._Te[0][:nc], 1.01)
    Ni = geom["plasma_ni_main"]
    drdr = np.gradient(case.rvol[:nc], r_mid * 100, edge_order=2)
    off = slice(1, None)
    D = np.full((nc, case.Z + 1), CASE_D)
    V = np.zeros((nc, case.Z + 1))
    D[:, 0] = 0.0                       # the neutral stage has no anomalous D in the scenario keys
    for z in range(1, case.Z + 1):
        Nz = np.maximum(nz0[:nc, z] * 1e6, S.FACIT_CASE["trace_floor"] * Ni)
        gTi, gNi, gNz = np.gradient(Ti, r_mid), np.gradient(Ni, r_mid), np.gradient(Nz, r_mid)
        py = aurora.FACIT(r_mid[off] / S.A_M, z, a.A_imp, 1, 2, Ti[off].copy(), Ni[off].copy(),
                          Nz[off], geom["plasma_mach_i"][off].copy(), geom["plasma_zeff"][off].copy(),
                          gTi[off], gNi[off], gNz[off], S.A_M / (a.Raxis_cm / 100), S.CASE["Baxis"],
                          a.Raxis_cm / 100, np.abs(geom["plasma_q"][off]), rotation_model=rm,
                          Te_Ti=Te[off] / Ti[off], RV=Rc[off].copy(), ZV=Zc[off].copy())
        D[:, z] += np.r_[py.Dz[0], py.Dz] * drdr**2
        V[:, z] += np.r_[0.0, py.Vconv] * drdr
    return D, V


CASE_D = S.CASE["D_cm2s"] * 1e-4       # anomalous D of the case [m^2/s]


@pytest.mark.parametrize("imp,rm,shaped", [("C", 0, False), ("C", 1, False), ("C", 2, False),
                                           ("W", 0, False), ("W", 1, False), ("W", 2, False),
                                           ("C", 2, True)])
def test_facit_through_keys(lib, imp, rm, shaped, plot_dir):
    case, nz0 = start_state(imp)
    geom = S.facit_geometry(case, shaped=shaped, rotation_model=rm)
    t = S.Table(lib)
    S.configure(t, case, 1, extra={"aurora_facit_on": [1], "aurora_facit_rotation_model": [rm]})
    t.put(f"aurora_z{case.Z}_nz", nz0.copy(order="F"))   # the table borrows the buffer; the step changes it
    assert t.call("aurora_nsfsim_init") == (0, "")
    S.plasma(t, case, case.dts[0])
    for k, v in geom.items():
        t.put(k, v)
    e = t.call("aurora_nsfsim_step")
    assert e == (0, ""), e
    D, V = t.get(f"aurora_z{case.Z}_D"), t.get(f"aurora_z{case.Z}_V")
    t.free()

    D_ref, V_ref = python_reference(case, nz0, geom, rm)
    nc = S.N_CORE
    if plot_dir:
        name = f"{imp}_rm{rm}" + ("_shaped" if shaped else "")
        P.facit(plot_dir, name, imp, case.rho[:nc], D[:nc], V[:nc], D_ref, V_ref)
    for z in range(1, case.Z + 1):
        for what, ref, tst in (("D", D_ref[:, z], D[:nc, z]), ("V", V_ref[:, z], V[:nc, z])):
            err = np.max(np.abs(tst - ref)) / max(np.max(np.abs(ref)), 1e-300)
            assert err <= TOL, f"{imp} z={z} rm={rm} {what}: {err:.2e}"
        assert np.all(D[nc:, z] == CASE_D) and np.all(V[nc:, z] == 0.0), "SOL: anomalous only"
