import os

import numpy as np

import aurora
import helpers as H
import plots as P
import support as S

TOL_NZ = 1e-3
DT, NSTEPS = 1e-3, 100                  # as the base script: 0.1 s in steps of 1 ms
SOURCE = 1e21                           # carbon atoms per second, as the base script
D_ANOM = 1.0                            # m^2/s (1e4 cm^2/s in the base script)
_RUNS = {}


class CentaurCase:
    """What the library needs from the state, plus the base Python run (OMFIT-free path)."""

    def __init__(self):
        self.state = H.load_state(str(S.BASE / "tests" / "data" / "centaur.h5"))
        st = self.state
        self.imp, self.Z = "C", 6
        rvol, rhop, lcfs = H.external_grid_from_state(st)
        nml = H.make_namelist(st, st["rho_pol"], imp="C", rvol_lcfs_cm=lcfs, source_rate=SOURCE,
                              rvol_grid=rvol, rhop_grid=rhop)
        nml["timing"] = {"dt_increase": np.array([1.0, 1.0]), "dt_start": np.array([DT, DT]),
                         "steps_per_cycle": np.array([1, 1]), "times": np.array([0.0, DT * NSTEPS])}
        self.asim = aurora.aurora_sim(nml)
        self.lcfs = lcfs
        self.ncore = len(st["rho_tor"])

    def refined(self, n):
        """The same state on n uniform rho_tor nodes: V interpolated in rho^2, profiles in rho."""
        st, rt = dict(self.state), self.state["rho_tor"]
        r = np.linspace(0.0, 1.0, n)
        st["rho_tor"] = r
        st["volume"] = np.interp(r**2, rt**2, self.state["volume"])
        for k in ("ne", "Te", "Ti"):
            st[k] = np.interp(r, rt, self.state[k])
        other = CentaurCase.__new__(CentaurCase)
        other.__dict__.update(self.__dict__, state=st, ncore=n)
        return other

    def python_run(self):
        a = self.asim
        out = a.run_aurora(D_ANOM * 1e4 * np.ones(len(a.rvol_grid)), np.zeros(len(a.rvol_grid)))
        nz = np.moveaxis(out["nz"], 2, 0)[1:]                                  # (nt, nr, nion)
        ne = np.repeat(a._ne[:1], len(nz), axis=0)
        Te = np.repeat(a._Te[:1], len(nz), axis=0)
        rad = aurora.radiation.compute_rad("C", np.ascontiguousarray(np.transpose(nz, (0, 2, 1))), ne, Te,
                                           prad_flag=True, thermal_cx_rad_flag=False,
                                           spectral_brem_flag=False, sxr_flag=False)

        def vint(f):
            return aurora.grids_utils.vol_int(f, a.rvol_grid, a.pro_grid, a.Raxis_cm, rvol_max=a.rvol_lcfs)
        p = rad["line_rad"].sum(1) + rad["cont_rad"].sum(1)
        return dict(nz=nz, rho=a.rvol_grid / a.rvol_lcfs, N_core=vint(nz.sum(2)), P_rad=vint(p),
                    time=a.time_grid[1:])


def plasma(t, case):
    st = case.state
    t.put("plasma_dt", [DT])
    t.put("plasma_rho", st["rho_tor"])
    t.put("plasma_volume", st["volume"])
    t.put("plasma_R0", [st["rmagx"]])
    t.put("plasma_ne", st["ne"] * 1e19)
    t.put("plasma_Te", st["Te"])
    t.put("plasma_Ti", st["Ti"])
    t.put("aurora_z6_source_rate", [SOURCE])
    t.put("aurora_z6_D_anom", D_ANOM * np.ones(case.ncore))
    t.put("aurora_z6_V_anom", np.zeros(case.ncore))


def run_library(lib, case, n_sub):
    t = S.Table(lib)
    S.configure(t, case, n_sub)
    assert t.call("aurora_nsfsim_init") == (0, "")
    nz, N, Prad = [], [], []
    for _ in range(NSTEPS):
        plasma(t, case)
        e = t.call("aurora_nsfsim_step")
        assert e == (0, ""), e
        w = t.get("aurora_z6_vol_prev")[:case.ncore] * 1e-6
        nz.append(t.get("aurora_z6_nz"))
        N.append(t.get("aurora_z6_N_core")[0])
        Prad.append((t.get("aurora_z6_P_line") + t.get("aurora_z6_P_cont")) @ w)
    rho = t.get("aurora_rho")
    t.free()
    return dict(nz=np.array(nz), N_core=np.array(N), P_rad=np.array(Prad), rho=rho)


def runs(lib, substeps):
    if substeps not in _RUNS:
        case = CentaurCase()
        _RUNS[substeps] = dict(case=case, library=run_library(lib, case, substeps),
                               converged=run_library(lib, case, S.CONVERGED_SUBSTEPS),
                               python=case.python_run())
    return _RUNS[substeps]


def test_centaur_matches_converged(lib, substeps, plot_dir):
    r = runs(lib, substeps)
    lb, cv, py = r["library"], r["converged"], r["python"]
    time = DT * np.arange(1, NSTEPS + 1)
    err = S.rel_error(lb["nz"], cv["nz"])
    if plot_dir:
        name = "centaur_C"
        P.profiles(plot_dir, name, "C", lb["rho"],
                   {"library": (lb["rho"], lb["nz"][-1]), "converged": (cv["rho"], cv["nz"][-1]),
                    "python": (py["rho"], py["nz"][-1])}, time[-1])
        P.traces(plot_dir, name, time, {"library": lb, "converged": cv, "python": py})
        P.errors(plot_dir, name, time, {"library": err})
        P.evolution(plot_dir, name, "C", lb["rho"], lb["nz"], time, every=2)
        with open(os.path.join(plot_dir, f"summary_{name}.txt"), "w") as f:
            f.write(f"Centaur state, carbon, {NSTEPS} steps of {DT:g} s, library on "
                    f"{r['case'].ncore} transport nodes, base Python on {len(py['rho'])} nodes\n")
            f.write(f"library vs converged, nz: max over steps {err.max():.2e}\n")
            for what, key, unit in (("core content", "N_core", "particles"),
                                    ("core radiated power", "P_rad", "W")):
                f.write(f"{what} at the end: library {lb[key][-1]:.4e}, "
                        f"base Python {py[key][-1]:.4e} {unit}\n")
    assert lb["nz"].min() >= 0.0
    assert err.max() <= TOL_NZ, f"nz error {err.max():.2e}"
    eN = np.max(np.abs(lb["N_core"] - cv["N_core"]) / cv["N_core"])
    assert eN <= 1e-4, f"N_core error {eN:.2e}"


GRID_NODES = (24, 48, 96, 192, 384)


def test_centaur_grid_convergence(lib, substeps, plot_dir):
    """Core content and radiated power against the number of transport nodes.

    The library computes on the transport surfaces it is given. With the 24 nodes of the
    Centaur state the edge, where the source neutrals ionise, is under-resolved and the
    core content comes out about 3x the fine-grid value. Refining the same state
    uniformly in rho_tor converges to the base Python run on its own 469-node grid."""
    r = runs(lib, substeps)
    py = r["python"]
    res = {n: run_library(lib, r["case"].refined(n), substeps) for n in GRID_NODES}
    N = np.array([res[n]["N_core"][-1] for n in GRID_NODES])
    Prad = np.array([res[n]["P_rad"][-1] for n in GRID_NODES])
    if plot_dir:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        H.apply_style()
        fig, axs = plt.subplots(1, 2, figsize=(11, 4.0))
        for ax, y, ref, label in ((axs[0], N, py["N_core"][-1], "core content [particles]"),
                                  (axs[1], Prad, py["P_rad"][-1], "core radiated power [W]")):
            ax.semilogx(GRID_NODES, y, "o-", label="library", **{k: v for k, v in P.STYLES["library"].items()
                                                                  if k in ("color",)})
            ax.axhline(ref, label=f"base Python, {len(py['rho'])} nodes", **P.STYLES["python"])
            ax.set_xlabel("transport nodes of the core")
            ax.set_ylabel(label)
            ax.set_xticks(GRID_NODES, [str(n) for n in GRID_NODES])
        axs[0].legend(loc="upper right")
        fig.suptitle("centaur_C: t = 0.1 s against radial resolution", fontsize=12, color=H.C_INK)
        fig.tight_layout(rect=(0, 0, 1, 0.92))
        fig.savefig(os.path.join(plot_dir, "grid_convergence_centaur_C.png"), dpi=140)
        plt.close(fig)
        with open(os.path.join(plot_dir, "summary_grid_convergence_centaur_C.txt"), "w") as f:
            f.write("core nodes   core content [particles]   core radiated power [W]\n")
            for n, a, b in zip(GRID_NODES, N, Prad):
                f.write(f"{n:10d}   {a:24.4e}   {b:22.4e}\n")
            f.write(f"base Python on {len(py['rho'])} nodes: {py['N_core'][-1]:.4e}  {py['P_rad'][-1]:.4e}\n")
    assert np.all(np.diff(N) < 0), "content must decrease monotonically with refinement here"
    assert abs(N[-1] / py["N_core"][-1] - 1) <= 0.1
    assert abs(Prad[-1] / py["P_rad"][-1] - 1) <= 0.1
