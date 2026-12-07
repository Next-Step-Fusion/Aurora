import numpy as np

import plots as P
import support as S

TOL_NZ = 1e-3
TOL_ZEFF = 1e-4
# C as in the base case; W ten times lower. With Zeff fed back into FACIT every step the
# W pinch grows with Zeff, and the base 1e21/s drives Zeff on the axis to about 40.
SOURCES = {6: S.CASE["source_rate"], 74: 0.1 * S.CASE["source_rate"]}
_RUNS = {}


def run_multi(lib, n_sub):
    """Both species in one table; Zeff = 1 + sum_species (n_Z2 - n_Z1)/ne fed back every step."""
    if n_sub in _RUNS:
        return _RUNS[n_sub]
    cases = [S.Case("C"), S.Case("W")]
    base = cases[0]
    ne = base.asim._ne[0][:S.N_CORE] * 1e6                       # m^-3
    t = S.Table(lib)
    S.configure(t, cases, n_sub, extra={"aurora_facit_on": [1], "aurora_facit_rotation_model": [2]})
    assert t.call("aurora_nsfsim_init") == (0, "")
    zeff = np.ones(S.N_CORE)
    hist = {"zeff": [], **{c.imp: [] for c in cases}}
    contrib = {}
    for dt in base.dts:
        S.plasma(t, base, dt, src=SOURCES, Zs=[c.Z for c in cases])
        for k, v in S.facit_geometry(base, rotation_model=2, zeff=zeff).items():
            t.put(k, v)
        e = t.call("aurora_nsfsim_step")
        assert e == (0, ""), e
        for c in cases:
            hist[c.imp].append(t.get(f"aurora_z{c.Z}_nz"))
            contrib[c.imp] = (t.get(f"aurora_z{c.Z}_n_Z2") - t.get(f"aurora_z{c.Z}_n_Z1")) / ne
        zeff = 1.0 + sum(contrib.values())                        # Zeff of the next step
        hist["zeff"].append(zeff)
    out = {k: np.array(v) for k, v in hist.items()}
    out["contrib"] = contrib
    out["D"] = {c.imp: t.get(f"aurora_z{c.Z}_D") for c in cases}
    out["cases"] = cases
    t.free()
    _RUNS[n_sub] = out
    return out


def test_multi_species_matches_converged(lib, substeps, plot_dir):
    r = run_multi(lib, substeps)
    ref = run_multi(lib, S.CONVERGED_SUBSTEPS)
    cases = r["cases"]
    if plot_dir:
        x = cases[0].rho[:S.N_CORE]
        D_strong = {}
        for c in cases:
            D = r["D"][c.imp][:S.N_CORE]
            z = int(np.argmax(np.abs(r[c.imp][-1]).max(0)))
            D_strong[c.imp] = (z, D[:, z])
        P.multi_species(plot_dir, "C_W_shared_zeff", x,
                        {"library": r["zeff"][-1], "converged": ref["zeff"][-1]},
                        {imp: {"library": r["contrib"][imp], "converged": ref["contrib"][imp]}
                         for imp in ("C", "W")}, D_strong)
        t_end = cases[0].asim.time_grid[-1]
        for c in cases:
            P.profiles(plot_dir, f"{c.imp}_with_{'W' if c.imp == 'C' else 'C'}_facit", c.imp, c.rho,
                       {"library": (c.rho, r[c.imp][-1]), "converged": (c.rho, ref[c.imp][-1])}, t_end)
    for c in cases:
        e = S.rel_error(r[c.imp], ref[c.imp]).max()
        assert e <= TOL_NZ, f"{c.imp}: nz error {e:.2e}"
        assert r[c.imp].min() >= 0.0
    ez = np.max(np.abs(r["zeff"] - ref["zeff"]))
    assert ez <= TOL_ZEFF, f"Zeff error {ez:.2e}"
    assert np.all(r["zeff"][-1] >= 1.0)
