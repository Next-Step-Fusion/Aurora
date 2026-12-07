import ctypes as C
import os
import subprocess
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
PACKAGE = HERE.parent                                     # fpm_aurora
BASE = Path(os.environ.get("AURORA_BASE", HERE.parents[2] / "Aurora")).resolve()
os.environ.setdefault("AURORA_ADAS_DIR", str(HERE / "adas_data"))
sys.path.insert(0, str(BASE / "tests"))

import aurora  # noqa: E402
from test_regression import CASE, FACIT_CASE, _namelist  # noqa: E402

EV = 1.602176634e-19
N_CORE, N_SOL, A_M = 101, 7, 0.6     # core nodes, SOL nodes, minor radius [m] of the case
DECAY_T = 1.0                         # cm, SOL decay length of Te and Ti
CONVERGED_SUBSTEPS = 512              # reference: same library, this many substeps per step
ZNUM = {"C": 6, "W": 74}
# NIST ASD successive ionisation energies [eV] (C; W is read from the coupling tree when needed)
IONIZATION_EV = {"C": [11.2602880, 24.383143, 47.88778, 64.49352, 392.09056, 489.99320779]}


# ---------------------------------------------------------------- library
def library_path(given=None):
    """The library to test: --lib / AURORA_COUPLING_LIB, else an fpm release build."""
    p = given or os.environ.get("AURORA_COUPLING_LIB")
    if p:
        return Path(p).resolve()
    build = HERE / "_build"
    subprocess.run(["fpm", "build", "--profile", "release", "--build-dir", str(build)],
                   cwd=PACKAGE, check=True)
    found = [q for q in build.glob("*/libaurora_standalone.*") if q.suffix in (".dylib", ".so")]
    if not found:
        raise FileNotFoundError(f"no libaurora_standalone in {build}")
    return max(found, key=lambda q: q.stat().st_mtime)


class Container(C.Structure):
    _fields_ = [("size_a", C.c_int), ("size_b", C.c_int),
                ("data_type", C.c_char), ("data", C.c_void_p)]


class Table:
    """Python side of the key table. Keeps every registered buffer alive."""

    def __init__(self, lib):
        self.lib = lib
        self.bufs = {}
        lib.nsfsim_data_init()

    @staticmethod
    def key(k):
        b = k.encode("ascii")
        assert len(b) <= 32, k
        return C.create_string_buffer(b.ljust(32, b" "), 32)

    def put(self, k, a):
        a = np.asarray(a)
        if a.dtype.kind in "iu":
            a, t = np.asfortranarray(a, dtype=np.int32), b"i"
        else:
            a, t = np.asfortranarray(a, dtype=np.float64), b"d"
        if a.ndim == 0:
            a = a.reshape(1)
        n, m = (a.shape[0], 1) if a.ndim == 1 else a.shape
        self.bufs[k] = a
        self.lib.nsfsim_data_inputs_insert(self.key(k), C.byref(Container(n, m, t, a.ctypes.data)))
        return a

    def get(self, k):
        """A copy of the array registered under k."""
        c = Container()
        self.lib.nsfsim_data_inputs_get(self.key(k), C.byref(c))
        assert c.data, f"{k} not in the table"
        ctype = C.c_double if c.data_type == b"d" else C.c_int
        flat = np.ctypeslib.as_array(C.cast(c.data, C.POINTER(ctype)), shape=(c.size_a * c.size_b,))
        return (flat.reshape((c.size_a, c.size_b), order="F") if c.size_b > 1 else flat).copy()

    def call(self, fn):
        ierr = C.c_int(-1)
        getattr(self.lib, fn)(C.byref(ierr))
        kb = C.create_string_buffer(32)
        self.lib.aurora_nsfsim_error_key(kb)
        return ierr.value, kb.raw.decode().strip()

    def free(self):
        self.lib.nsfsim_data_free()


def table(adas):
    """ADAS file object -> (logne, logte, logdata) in the Fortran layout (n_ne, n_T, n_stage)."""
    return (np.asarray(adas.logNe, float), np.asarray(adas.logT, float),
            np.asfortranarray(np.transpose(adas.logdata, (2, 1, 0))))


def adas_tables(imp, names=("scd", "acd", "plt", "prb")):
    data = aurora.atomic.get_atom_data(imp, files={n: None for n in names})
    return {n: table(data[n]) for n in names}


class Case:


    def __init__(self, imp, t_end=CASE["t_end"], dt=CASE["dt"]):
        self.imp, self.Z = imp, ZNUM[imp]
        R0 = CASE["Raxis_cm"]
        rho = np.linspace(0.0, 1.0, N_CORE) ** 1.2
        self.V = 2 * np.pi**2 * (R0 / 100.0) * (A_M * rho) ** 2          # m^3
        rvol, pro, qpr, prox, lcfs = aurora.grids_utils.create_radial_grid_from_volume(
            self.V, R0, bound_sep=CASE["bound_sep"], n_sol=N_SOL)
        x = rvol[:N_CORE] / lcfs
        ne = (3.8e14 - 0.14e14) * (1 - x**2) ** 0.5 + 0.14e14
        Te = (2.45e4 - 10.0) * (1 - x**2) ** 1.5 + 10.0
        nml = _namelist(imp)
        nml["rvol_lcfs"] = lcfs
        nml["rvol_grid"] = rvol
        nml["rhop_grid"] = rvol / lcfs
        nml["dr_0"] = rvol[1] - rvol[0]
        for key, vals in (("ne", ne), ("Te", Te), ("Ti", Te), ("n0", 1e10 * np.ones_like(ne))):
            nml["kin_profs"][key]["rhop"] = x
            nml["kin_profs"][key]["vals"] = vals
        nml["kin_profs"]["Te"]["decay"] = [DECAY_T]
        nml["kin_profs"]["Ti"]["decay"] = [DECAY_T]
        nml["timing"] = {"dt_increase": np.array([1.0, 1.0]), "dt_start": np.array([dt, dt]),
                         "steps_per_cycle": np.array([1, 1]), "times": np.array([0.0, t_end])}
        self.asim = aurora.aurora_sim(nml)
        np.testing.assert_array_equal(self.asim.rvol_grid, rvol)
        self.dts = np.diff(self.asim.time_grid)
        self.rvol, self.lcfs = rvol, lcfs
        self.rho = rvol / lcfs                     # volume radius, > 1 in the SOL
        self.nr = len(rvol)

    def python_run(self, D_cm2s=CASE["D_cm2s"]):
        """Base Python Aurora (one substep per step) on the same grid: nz (nt, nr, nion)."""
        out = self.asim.run_aurora(D_cm2s * np.ones(self.nr), CASE["V_cms"] * np.ones(self.nr))
        return np.moveaxis(out["nz"], 2, 0)[1:]    # drop t=0, keep one state per step


def configure(t, cases, n_sub=1, extra=None):
    """Configuration and ADAS keys, as the Python layer would put them.

    cases: one Case or a list of Cases on the same plasma (several impurities)."""
    cases = cases if isinstance(cases, (list, tuple)) else [cases]
    a = cases[0].asim
    t.put("aurora_imp_Z", [c.Z for c in cases])
    t.put("aurora_imp_A", [float(c.asim.A_imp) for c in cases])
    t.put("aurora_main_Z", [1])
    t.put("aurora_main_A", [float(a.main_ion_A)])
    t.put("aurora_n_sol", [N_SOL])
    t.put("aurora_n_substeps", [n_sub])
    t.put("aurora_edge_model", [1])
    for k, v in (("bound_sep", a.bound_sep), ("lim_sep", a.lim_sep),
                 ("decay_length_boundary", a.decay_length_boundary),
                 ("sol_decay_ne", 0.0), ("sol_decay_Te", DECAY_T), ("sol_decay_Ti", DECAY_T),
                 ("clen_divertor", a.namelist["clen_divertor"]),
                 ("clen_limiter", a.namelist["clen_limiter"]), ("SOL_mach", a.namelist["SOL_mach"]),
                 ("wall_recycling", a.wall_recycling), ("div_recomb_ratio", a.div_recomb_ratio),
                 ("div_neut_screen", a.div_neut_screen), ("tau_div_SOL", a.tau_div_SOL_ms * 1e-3),
                 ("tau_pump", a.tau_pump_ms * 1e-3), ("tau_rcl_ret", a.tau_rcl_ret_ms * 1e-3),
                 ("surf_mainwall", a.surf_mainwall_eff), ("surf_divwall", a.surf_divwall_eff),
                 ("source_cm_out_lcfs", a.namelist["source_cm_out_lcfs"])):
        t.put("aurora_" + k, [float(v)])
    for c in cases:
        t.put(f"aurora_z{c.Z}_source_energy", [a.namelist["imp_source_energy_eV"]])
        put_adas(t, c.imp)
    for k, v in (extra or {}).items():
        t.put(k, v)


def put_adas(t, imp, names=("scd", "acd", "plt", "prb")):
    Z = ZNUM[imp]
    for name, (ne, te, data) in adas_tables(imp, names).items():
        nne, nt, nst = data.shape
        t.put(f"aurora_z{Z}_{name}_logne", ne)
        t.put(f"aurora_z{Z}_{name}_logte", te)
        t.put(f"aurora_z{Z}_{name}_logdata", np.reshape(data, (nne * nt, nst), order="F"))


def plasma(t, case, dt, D=CASE["D_cm2s"] * 1e-4, V=0.0, src=CASE["source_rate"], Zs=None):
    """The plasma snapshot of one step in SI, plus the scenario of each impurity.

    src: one source rate [1/s] for every impurity, or a dict Z -> rate."""
    a, nc = case.asim, N_CORE
    t.put("plasma_dt", [dt])
    t.put("plasma_rho", np.sqrt(case.V / case.V[-1]))
    t.put("plasma_volume", case.V)
    t.put("plasma_R0", [a.Raxis_cm / 100])
    t.put("plasma_ne", a._ne[0][:nc] * 1e6)
    t.put("plasma_Te", a._Te[0][:nc])
    t.put("plasma_Ti", a._Ti[0][:nc])
    for Z in (Zs or [case.Z]):
        t.put(f"aurora_z{Z}_source_rate", [src[Z] if isinstance(src, dict) else src])
        t.put(f"aurora_z{Z}_D_anom", D * np.ones(nc))
        t.put(f"aurora_z{Z}_V_anom", V * np.ones(nc))


def facit_geometry(case, shaped=False, rotation_model=0, zeff=FACIT_CASE["Zeff"]):
    """FACIT plasma keys: circular (or shaped) contours with r_mid = A_M * rvol/rvol_lcfs."""
    a, nc = case.asim, N_CORE
    rm = A_M * case.rvol[:nc] / case.lcfs
    th = np.linspace(0, 2 * np.pi, 33 if shaped else 20)
    if shaped:
        R = a.Raxis_cm / 100 + rm[:, None] * np.cos(th + 0.3 * np.sin(th)) + 0.05 * (1 - (rm[:, None] / A_M) ** 2)
        Zc = 1.6 * rm[:, None] * np.sin(th)
    else:
        R = a.Raxis_cm / 100 + rm[:, None] * np.cos(th)
        Zc = rm[:, None] * np.sin(th)
    return {
        "plasma_ni_main": a._ne[0][:nc] * 1e6,
        "plasma_zeff": np.broadcast_to(zeff, nc).astype(float),
        "plasma_q": 1.0 + 2.0 * (rm / A_M) ** 2,
        "plasma_mach_i": (FACIT_CASE["Machi"] if rotation_model else 0.0) * np.ones(nc),
        "plasma_B0": [CASE["Baxis"]],
        "plasma_aminor": [A_M],
        "plasma_R_contours": np.asfortranarray(R),
        "plasma_Z_contours": np.asfortranarray(Zc),
    }


# ---------------------------------------------------------------- running
OUTPUTS = ("nz", "N_core", "P_line", "P_cont", "n_Z1", "n_Z2")


def run_trace(lib, case, n_sub, nsteps=None, D=CASE["D_cm2s"] * 1e-4, V=0.0, extra=None, facit=None):
    """Trace mode, one impurity, the case's time steps. Returns the history of OUTPUTS."""
    t = Table(lib)
    configure(t, case, n_sub, extra)
    e = t.call("aurora_nsfsim_init")
    assert e == (0, ""), e
    hist = {k: [] for k in OUTPUTS}
    for dt in case.dts[:nsteps]:
        plasma(t, case, dt, D=D, V=V)
        for k, v in (facit or {}).items():
            t.put(k, v)
        e = t.call("aurora_nsfsim_step")
        assert e == (0, ""), e
        for k in OUTPUTS:
            hist[k].append(t.get(f"aurora_z{case.Z}_{k}"))
    out = {k: np.array(v) for k, v in hist.items()}
    out["N_core"] = out["N_core"][:, 0]
    out["rvol"] = t.get("aurora_rvol")
    out["w_m3"] = t.get(f"aurora_z{case.Z}_vol_prev") * 1e-6     
    out["D"] = t.get(f"aurora_z{case.Z}_D")
    out["V"] = t.get(f"aurora_z{case.Z}_V")
    t.free()
    return out


def rel_error(test, ref):
    """max |test - ref| / max |ref| for each step (first axis)."""
    test, ref = np.asarray(test), np.asarray(ref)
    ax = tuple(range(1, ref.ndim))
    return np.max(np.abs(test - ref), axis=ax) / np.maximum(np.max(np.abs(ref), axis=ax), 1e-300)
