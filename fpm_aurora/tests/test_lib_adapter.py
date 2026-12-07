import numpy as np

import support as S

Z = 6
NC, NR = S.N_CORE, S.N_CORE + S.N_SOL
_CASE = {}


def case():
    if "C" not in _CASE:
        _CASE["C"] = S.Case("C", t_end=0.002)
    return _CASE["C"]


def test_moving_grid_conserves_particles(lib):
    """No transport, no source: changing V(rho) and R0 between steps keeps the core content."""
    c = case()
    t = S.Table(lib)
    S.configure(t, c)
    nz0 = np.zeros((NR, Z + 1))
    nz0[:NC, 3] = 1e10 * (1 - (c.rvol[:NC] / c.lcfs) ** 2)
    t.put(f"aurora_z{Z}_nz", nz0)
    assert t.call("aurora_nsfsim_init") == (0, "")
    totals = []
    R0 = c.asim.Raxis_cm / 100
    for scale, r0 in ((1.0, R0), (1.08, R0 * 1.03), (0.95, R0 * 0.98)):
        S.plasma(t, c, 1e-6, D=0.0, src=0.0)
        t.put("plasma_volume", c.V * scale)
        t.put("plasma_R0", [r0])
        assert t.call("aurora_nsfsim_step") == (0, "")
        totals.append(t.get(f"aurora_z{Z}_N_core")[0])
    t.free()
    np.testing.assert_allclose(totals, totals[0], rtol=1e-12)


def test_error_codes(lib):
    c = case()
    t = S.Table(lib)
    assert t.call("aurora_nsfsim_step") == (5, "aurora_nsfsim_init")          # step before init
    assert t.call("aurora_nsfsim_init") == (1, "aurora_imp_Z")                # missing key
    S.configure(t, c)
    t.put("aurora_n_sol", [7.0])                                              # double, not int
    assert t.call("aurora_nsfsim_init") == (2, "aurora_n_sol")
    t.put("aurora_n_sol", [S.N_SOL])
    assert t.call("aurora_nsfsim_init") == (0, "")
    S.plasma(t, c, 1e-3)
    t.put("plasma_Te", c.asim._Te[0][:NC - 1])                                # wrong length
    assert t.call("aurora_nsfsim_step") == (2, "plasma_Te")
    S.plasma(t, c, 1e-3)
    t.put(f"aurora_z{Z}_D_anom", np.ones((NC, 3)))                            # neither 1 nor Z+1
    assert t.call("aurora_nsfsim_step") == (2, f"aurora_z{Z}_D_anom")
    t.free()
