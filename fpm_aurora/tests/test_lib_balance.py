import numpy as np
import pytest

import aurora
import plots as P
import support as S

EV = S.EV
Z, NION = 6, 7
NC, NR = S.N_CORE, S.N_CORE + S.N_SOL
CUM = np.r_[0.0, np.cumsum(S.IONIZATION_EV["C"])]       # stored ionisation energy per stage [eV]
M_D, M_T = 2.01410177811, 3.01604928199
I_DONOR = 13.6
T0 = {"D": 2.0, "T": 3.0}                               # donor neutral temperatures [eV]
_CASE = {}


def case():
    if "C" not in _CASE:
        _CASE["C"] = S.Case("C", t_end=0.02)
    return _CASE["C"]


def initial_nz():
    nz = np.zeros((NR, NION))
    prof = 1.0 - np.linspace(0, 1, NC) ** 2 + 0.05
    nz[:NC, 6], nz[:NC, 4], nz[:NC, 2] = 1e10 * prof, 3e9 * prof, 1e9 * prof
    return nz


def setup(t, *, balanced=True, cx=True, dual=True, nz0=None, edge=0, n_sub=1, donor_A=2, rate_model=1):
    c = case()
    extra = {"aurora_edge_model": [edge]}
    if balanced:
        extra.update({"aurora_coupling_on": [1], "aurora_feedback": [1],
                      f"aurora_z{Z}_ionization_eV": S.IONIZATION_EV["C"]})
    if cx:
        extra.update({"aurora_cx_on": [1], "aurora_cx_neutral_on": [1], "aurora_cx_rate_model": [rate_model],
                      f"aurora_z{Z}_cx_MH": [2.0]})
        if dual:
            extra.update({"aurora_cx_dual": [1], "aurora_cx_D_I_eV": [I_DONOR], "aurora_cx_T_I_eV": [I_DONOR]})
        else:
            extra.update({"aurora_cx_donor_I_eV": [I_DONOR], "aurora_cx_donor_A": [donor_A]})
    S.configure(t, c, n_sub, extra)
    if cx:
        S.put_adas(t, "C", ("ccd", "prc"))           # ccd96_c, prc96_c: donor mass MH = 2.00
    t.put(f"aurora_z{Z}_nz", (initial_nz() if nz0 is None else nz0).copy())
    e = t.call("aurora_nsfsim_init")
    assert e == (0, ""), e


def plasma(t, dt, *, D=0.0, V=0.0, src=0.0, nD=1e17, nT=1e17, T0_single=T0["D"]):
    c = case()
    S.plasma(t, c, dt, D=D, V=V, src=src)
    nD = np.broadcast_to(nD, NC).astype(float)
    nT = np.broadcast_to(nT, NC).astype(float)
    t.put("plasma_n0", nD + nT)
    t.put("plasma_cx_D_n0", nD)
    t.put("plasma_cx_T_n0", nT)
    t.put("plasma_cx_D_T0", T0["D"] * np.ones(NC))
    t.put("plasma_cx_T_T0", T0["T"] * np.ones(NC))
    t.put("plasma_cx_T0", T0_single * np.ones(NC))
    return nD, nT


def stage_energy(nz):
    """Stored ionisation energy of the impurity on the core nodes [J/m^3]."""
    return (nz[:NC] * CUM[None, :]).sum(1) * 1e6 * EV


@pytest.mark.parametrize("dual", [True, False], ids=["D+T", "single D"])
def test_closed_cell_conservation(lib, dual):
    """No transport, no source: nuclei and total energy are conserved node by node."""
    t = S.Table(lib)
    setup(t, dual=dual)
    dt = 1e-3
    plasma(t, dt, nT=5e16 if dual else 0.0)
    old = t.get(f"aurora_z{Z}_nz")
    assert t.call("aurora_nsfsim_step") == (0, "")
    nz, n0s, u0 = (t.get(f"aurora_z{Z}_{k}") for k in ("nz", "n0_state", "U0_state"))
    if dual:
        ed, et = t.get("aurora_cx_D_consumed"), t.get("aurora_cx_T_consumed")
        events = ed + et
        donor = (I_DONOR * events - 1.5 * T0["D"] * ed - 1.5 * T0["T"] * et) * EV
        assert np.max(np.abs(events - t.get("aurora_cx_consumed")) / np.maximum(events, 1e-300)) <= 1e-14
        PiD, PiT = t.get("aurora_cx_D_P_i"), t.get("aurora_cx_T_P_i")
        Pcx = t.get(f"aurora_z{Z}_P_cx_i")
        assert np.max(np.abs(PiD + PiT - Pcx)) <= 1e-14 * np.max(np.abs(Pcx))
    else:
        events = t.get("aurora_cx_consumed")
        donor = (I_DONOR - 1.5 * T0["D"]) * events * EV
    P_at, P_ti, P_cxi, P_cxr = (t.get(f"aurora_z{Z}_{k}") for k in ("P_atomic", "P_trans_i", "P_cx_i", "P_cx_rad"))
    t.free()
    # the last core node (LCFS) loses particles to parallel losses in Aurora; excluded
    nuclei = np.max(np.abs((nz.sum(1) + n0s * 1e-6 - old.sum(1))[:NC - 1])) / old.sum(1).max()
    dU = stage_energy(nz) - stage_energy(old) + u0[:NC]
    closure = dU + donor - P_at * dt + (P_ti + P_cxi + P_cxr) * dt
    scale = np.max(np.abs(dU)) + np.max(np.abs(P_at * dt))
    assert events.max() > 0
    assert nz.min() >= 0.0
    assert nuclei <= 1e-10, f"nuclei {nuclei:.2e}"
    assert np.max(np.abs(closure[1:NC - 1])) / scale <= 1e-10


@pytest.mark.parametrize("iso", ["D", "T"])
def test_dual_with_one_donor_equals_single(lib, iso):
    def run(dual):
        t = S.Table(lib)
        if dual:
            setup(t, dual=True)
            plasma(t, 1e-3, nD=1e17 if iso == "D" else 0.0, nT=0.0 if iso == "D" else 1e17)
        else:
            setup(t, dual=False, donor_A={"D": 2, "T": 3}[iso])
            plasma(t, 1e-3, nD=1e17, nT=0.0, T0_single=T0[iso])
        assert t.call("aurora_nsfsim_step") == (0, "")
        out = t.get(f"aurora_z{Z}_nz")
        t.free()
        return out
    np.testing.assert_array_equal(run(True), run(False))


def test_tritium_rate_follows_model_1(lib):
    """T/D capture ratio = CCD at T_table = mu_tab (Ti/M_imp + T0/M_donor), linear regime, C6+ only."""
    c = case()
    nz6 = np.zeros((NR, NION))
    nz6[:NC, 6] = 1e10
    t = S.Table(lib)
    setup(t, nz0=nz6)
    plasma(t, 1e-7, nD=1e14, nT=1e14)
    assert t.call("aurora_nsfsim_step") == (0, "")
    ratio = t.get("aurora_cx_T_consumed") / t.get("aurora_cx_D_consumed")
    t.free()
    ccd = aurora.atomic.get_atom_data("C", files={"ccd": None})["ccd"]
    ti, ne = c.asim._Ti[0][:NC], c.asim._ne[0][:NC]
    mu = 2.0 * 12.0 / 14.0                        # table donor MH = 2.00 with carbon (A = 12)

    def rate(m, temp0):
        return aurora.atomic.interp_atom_prof(ccd, np.log10(ne)[None],
                                              np.log10(mu * (ti / 12.0 + temp0 / m))[None],
                                              x_multiply=False)[0][5]
    expect = rate(M_T, T0["T"]) / rate(M_D, T0["D"])
    assert np.max(np.abs(ratio / expect - 1)) <= 1e-5


def test_small_donor_pool_is_bounded(lib):
    t = S.Table(lib)
    setup(t)
    nD, nT = plasma(t, 1e-3, nD=1e9, nT=2e9)
    assert t.call("aurora_nsfsim_step") == (0, "")
    cD, cT = t.get("aurora_cx_D_consumed"), t.get("aurora_cx_T_consumed")
    t.free()
    assert cD.max() > 0.5 * nD.max()
    assert np.all(cD <= nD * (1 + 1e-12)) and np.all(cT <= nT * (1 + 1e-12))


@pytest.mark.parametrize("V", [0.0, -20.0])
def test_source_and_transport_stay_positive(lib, V, plot_dir):
    """60 steps of 1 ms with a source, D = 1 m^2/s, edge reservoirs, D/T CX.

    Donor neutrals peak at the edge and decay inward (5 cm), as n0 of the base case."""
    t = S.Table(lib)
    setup(t, nz0=np.zeros((NR, NION)), edge=1)
    c = case()
    n0 = 5e16 * np.exp((c.rho[:NC] - 1.0) * c.lcfs / 5.0)
    for k in range(60):
        plasma(t, 1e-3, D=1.0, V=V, src=S.CASE["source_rate"], nD=n0, nT=n0)
        e = t.call("aurora_nsfsim_step")
        assert e == (0, ""), f"step {k + 1}: {e}"
        assert t.get(f"aurora_z{Z}_nz").min() >= 0.0, f"step {k + 1}"
    if plot_dir:
        terms = {k: t.get(f"aurora_z{Z}_{k}") for k in ("P_atomic", "P_photon", "P_trans_e", "P_trans_i",
                                                          "P_cx_i", "P_cx_rad")}
        cx = {"D consumed": t.get("aurora_cx_D_consumed"), "T consumed": t.get("aurora_cx_T_consumed")}
        P.balance(plot_dir, f"balance_C_V{V:g}", c.rho, "C", t.get(f"aurora_z{Z}_nz_full"), terms, cx)
    t.free()


def test_restart_from_owner_buffers(lib):
    keys = [f"aurora_z{Z}_{k}" for k in ("nz", "vol_prev", "reservoirs", "n0_state", "U0_state",
                                         "neutral_losses")] + ["aurora_R0_prev"]
    outs = [f"aurora_z{Z}_{k}" for k in ("nz", "n0_state", "P_atomic", "P_photon", "P_cx_i")] + \
           ["aurora_cx_D_consumed", "aurora_cx_T_consumed"]
    kw = dict(D=1.0, src=S.CASE["source_rate"], nD=1e15, nT=1e15)

    def steps(t, n):
        for _ in range(n):
            plasma(t, 1e-4, **kw)
            assert t.call("aurora_nsfsim_step") == (0, "")
    t = S.Table(lib)
    setup(t, nz0=np.zeros((NR, NION)), edge=1)
    steps(t, 4)
    ref = {k: t.get(k) for k in outs}
    t.free()
    t = S.Table(lib)
    setup(t, nz0=np.zeros((NR, NION)), edge=1)
    steps(t, 2)
    saved = {k: t.get(k) for k in keys}
    t.free()
    t = S.Table(lib)
    for k, v in saved.items():
        t.put(k, v)
    setup(t, nz0=saved[keys[0]], edge=1)
    steps(t, 2)
    for k in outs:
        np.testing.assert_array_equal(ref[k], t.get(k), err_msg=k)
    t.free()


def test_trace_after_failed_balanced_step(lib):
    """A failed balanced step must not leave the reaction ledger on for a later trace run."""
    def trace5(t):
        setup(t, balanced=False, cx=False, nz0=np.zeros((NR, NION)), edge=1)
        for _ in range(5):
            plasma(t, 1e-3, D=1.0, src=S.CASE["source_rate"])
            assert t.call("aurora_nsfsim_step") == (0, "")
        return t.get(f"aurora_z{Z}_nz")
    t = S.Table(lib)
    clean = trace5(t)
    t.free()
    t = S.Table(lib)
    setup(t)
    t.put(f"aurora_z{Z}_n0_state", np.zeros(NR + 3))           # wrong size: the step fails
    plasma(t, 1e-3)
    assert t.call("aurora_nsfsim_step")[0] != 0
    lib.aurora_nsfsim_free()                                    # new adapter on the same table
    for k in ("aurora_coupling_on", "aurora_cx_on", "aurora_cx_dual"):
        t.put(k, [0])
    np.testing.assert_array_equal(trace5(t), clean)
    t.free()
