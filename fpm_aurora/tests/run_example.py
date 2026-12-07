"""Sample standalone Aurora run: every input key of libaurora_standalone, results to HDF5.

The library is called as NSFsim calls it: keys in the shared table, aurora_nsfsim_init
once, aurora_nsfsim_sync for the initial state, aurora_nsfsim_step on every time step.
The plasma is the analytic regression case of the tests (R0 = 2.12 m, a = 0.6 m,
101 core nodes); ADAS tables are read from adas_data/ of this folder. Run from the
folder Aurora with the master branch, next to the folder of this branch (Auroran here),
in its environment:

    uv run python ../Auroran/fpm_aurora/tests/run_example.py

Options: --imp C W (several impurities), --facit (neoclassical transport),
--balance (energy balance, D/T charge exchange, material neutrals, carbon only),
--steps, --dt, --substeps, --out, --restart FILE (continue from the last state of FILE).
Keys left as comments are accepted by the library but are not used by the tests;
the values shown are the library defaults. The HDF5 layout is described in README.md.
"""
import argparse
import datetime
import sys
from pathlib import Path

import h5py
import numpy as np

import support as S          # builds or loads the library, ctypes key table, base Aurora on sys.path
import aurora

ZNUM = {"C": 6, "W": 74}
MASS = {"C": 12.0, "W": 184.0}
SOURCE = {"C": 1e21, "W": 1e20}

# plasma of the regression case, circular cross-section
N_CORE, N_SOL = 101, 7
R0, A_MINOR, B0 = 2.12072, 0.6, 10.9           # m, m, T
D_ANOM, V_ANOM = 1.0, 0.0                      # m^2/s, m/s
I_DONOR, T0_D, T0_T = 13.6, 2.0, 3.0           # eV: donor ionisation energy, D0 and T0 temperatures


def plasma_profiles():
    """Transport nodes as from NSFsim  rho,V(rho), ne, Te, Ti"""
    rho = np.linspace(0.0, 1.0, N_CORE) ** 1.2
    volume = 2 * np.pi**2 * R0 * (A_MINOR * rho) ** 2           # m^3, V[0] = 0
    ne = (3.8e20 - 0.14e20) * (1 - rho**2) ** 0.5 + 0.14e20     # m^-3
    Te = (2.45e4 - 10.0) * (1 - rho**2) ** 1.5 + 10.0           # eV
    return {"rho": rho, "volume": volume, "ne": ne, "Te": Te, "Ti": Te.copy()}


def put_adas(t, imp, names):
    """ADF11 tables of one impurity. Returns the file names, for the HDF5 setup."""
    Z = ZNUM[imp]
    files = aurora.atomic.get_atom_data(imp, files={n: None for n in names})
    for name in names:
        adas = files[name]
        data = np.transpose(adas.logdata, (2, 1, 0))                # (n_ne, n_T, n_stage)
        nne, nt, nst = data.shape
        t.put(f"aurora_z{Z}_{name}_logne", adas.logNe)            # log10 ne [cm^-3]
        t.put(f"aurora_z{Z}_{name}_logte", adas.logT)             # log10 Te [eV]
        t.put(f"aurora_z{Z}_{name}_logdata", data.reshape(nne * nt, nst, order="F"))  # log10 cm^3/s or W cm^3
    return {name: files[name].filename for name in names}


def configure(t, args):
    config = {}

    def put(key, value):
        config[key] = t.put(key, value).copy()

    # impurities and main ions
    put("aurora_imp_Z", [ZNUM[i] for i in args.imp])     # nuclear charges; the keys aurora_z<Z>_* follow them
    put("aurora_imp_A", [MASS[i] for i in args.imp])     # amu
    put("aurora_main_Z", [1])
    put("aurora_main_A", [2.0])                          # amu
    # numerics
    put("aurora_n_sol", [N_SOL])                         # SOL nodes beyond the LCFS, required
    put("aurora_n_substeps", [args.substeps])            # substeps per plasma_dt (default 1)
    # put("aurora_alg_opt", [1])                         # 1 Linder, 0 STRAHL 2018; the balance mode needs 1
    # put("aurora_evolneut", [0])                        # 1 evolves the neutral stage; the balance mode with CX needs 0
    # SOL and edge
    put("aurora_bound_sep", [2.0])                       # cm, SOL width up to the wall
    put("aurora_lim_sep", [1.0])                         # cm, limiter position from the LCFS
    put("aurora_decay_length_boundary", [0.05])          # cm, decay length at the last node
    put("aurora_sol_decay_ne", [0.0])                    # cm, SOL decay lengths of ne, Te, Ti
    put("aurora_sol_decay_Te", [1.0])
    put("aurora_sol_decay_Ti", [1.0])
    put("aurora_edge_model", [1])                        # 0 core only, 1 edge reservoirs (default 0)
    put("aurora_clen_divertor", [17.0])                  # m, connection lengths for parallel losses
    put("aurora_clen_limiter", [0.5])                    # m
    put("aurora_SOL_mach", [0.1])
    put("aurora_wall_recycling", [-1.0])                 # < 0: no return from the divertor
    put("aurora_div_recomb_ratio", [1.0])
    put("aurora_div_neut_screen", [0.0])
    put("aurora_tau_div_SOL", [0.05])                    # s
    put("aurora_tau_pump", [0.5])                        # s
    put("aurora_tau_rcl_ret", [0.05])                    # s
    put("aurora_surf_mainwall", [1e5])                   # cm^2, effective wall areas
    put("aurora_surf_divwall", [1e4])                    # cm^2
    put("aurora_source_cm_out_lcfs", [1.0])              # cm, where the source neutrals are born
    # physical pump chamber; 0 keeps the dimensionless model
    # put("aurora_S_pump", [0.0])                        # cm^3/s
    # put("aurora_vol_div", [0.0])                       # cm^3
    # put("aurora_vol_pump", [0.0])                      # cm^3
    # put("aurora_L_divpump", [0.0])                     # cm^3/s
    # put("aurora_L_leak", [0.0])                        # cm^3/s
    # put("aurora_saw_crash_width", [1.0])               # cm, mixing width of a sawtooth crash

    adas = {}
    for imp in args.imp:
        Z = ZNUM[imp]
        put(f"aurora_z{Z}_source_energy", [3.0])         # eV, energy of the source neutrals; <= 0 means Ti
        adas[imp] = put_adas(t, imp, ("scd", "acd", "plt", "prb"))

    if args.facit:
        put("aurora_facit_on", [1])                      # neoclassical D, V of FACIT added to D_anom, V_anom
        put("aurora_facit_rotation_model", [2])          # 0, 1 or 2 as in facit.py

    if args.balance:
        put("aurora_coupling_on", [1])                   # energy-balance mode together with aurora_feedback = 1
        put("aurora_feedback", [1])                      # default 1
        # put("aurora_atomic_rtol", [1e-4])              # error tolerance of the whole step, 0 < rtol < 0.1
        put("aurora_z6_ionization_eV", S.IONIZATION_EV["C"])   # eV, Z successive ionisation energies
        put("aurora_cx_on", [1])                         # charge exchange on D0/T0 with finite donor pools
        put("aurora_cx_rate_model", [1])                 # 0 table at Ti; 1 table at T_table (needs cx_MH); 2 caller's rates
        put("aurora_z6_cx_MH", [2.0])                    # amu, donor mass of ccd96_c/prc96_c
        adas["C"].update(put_adas(t, "C", ("ccd", "prc")))
        # rate model 2, for each donor H, D, T in use: (n_rho, Z) arrays, column q is X^q -> X^(q-1)
        # put("aurora_z6_cx_D_rate", np.zeros((N_CORE, 6)))    # m^3/s
        # put("aurora_z6_cx_D_prc", np.zeros((N_CORE, 6)))     # W m^3
        # put("aurora_cx_rtol", [1e-6])                  # local step-doubling tolerance of CX
        put("aurora_cx_neutral_on", [1])                 # material impurity neutrals X0 (default 1)
        put("aurora_cx_dual", [1])                       # D0 and T0 donors at the same time
        put("aurora_cx_D_I_eV", [I_DONOR])               # eV
        put("aurora_cx_T_I_eV", [I_DONOR])               # eV
        # one donor instead of the pair, with aurora_cx_dual = 0 (also used by the tests):
        # put("aurora_cx_donor_I_eV", [I_DONOR])         # eV
        # put("aurora_cx_donor_A", [2])                  # 1 H, 2 D, 3 T
    return config, adas


def put_state(t, args):
    """Initial state of each impurity: zero, or the last state saved in --restart."""
    if not args.restart:
        for imp in args.imp:
            Z = ZNUM[imp]
            t.put(f"aurora_z{Z}_nz", np.zeros((N_CORE + N_SOL, Z + 1)))     # cm^-3, (nr, Z+1)
        return 0.0
    with h5py.File(args.restart, "r") as f:
        st = f["history/state"]
        keys = ["aurora_R0_prev"]                                       # cm
        for imp in args.imp:
            Z = ZNUM[imp]
            keys += [f"aurora_z{Z}_nz",                                 # cm^-3
                     f"aurora_z{Z}_vol_prev",                           # cm^3, volume weights of the last grid
                     f"aurora_z{Z}_reservoirs"]                         # 11 edge reservoirs and fluxes
            if args.balance:
                keys += [f"aurora_z{Z}_n0_state",                       # m^-3, material neutrals X0
                         f"aurora_z{Z}_U0_state",                       # J/m^3, their thermal energy
                         f"aurora_z{Z}_neutral_losses"]                 # particles and J lost through the edge
        for k in keys:
            t.put(k, st[k][-1])
        return float(f["time/time"][-1])


def plasma_inputs(prof, dt, zeff, args):
    """Keys of one step: the plasma snapshot and the scenario of each impurity."""
    nc = N_CORE
    inp = {
        "plasma_dt": [dt],                               # s
        "plasma_rho": prof["rho"],                       # normalised toroidal rho of the nodes
        "plasma_volume": prof["volume"],                 # m^3, cumulative; the Aurora grid is built from it
        "plasma_R0": [R0],                               # m, magnetic axis
        "plasma_ne": prof["ne"],                         # m^-3
        "plasma_Te": prof["Te"],                         # eV
        "plasma_Ti": prof["Ti"],                         # eV
        # "plasma_saw_crash": [0],                       # 1: sawtooth crash in this step
        # "plasma_saw_radius": [0.0],                    # m, volume radius of the mixing
    }
    for imp in args.imp:
        Z = ZNUM[imp]
        inp[f"aurora_z{Z}_source_rate"] = [SOURCE[imp]]          # 1/s
        # inp[f"aurora_z{Z}_source_div"] = [0.0]                 # 1/s, straight into the divertor
        inp[f"aurora_z{Z}_D_anom"] = D_ANOM * np.ones(nc)        # m^2/s, (n_rho) or per charge (n_rho, Z+1)
        inp[f"aurora_z{Z}_V_anom"] = V_ANOM * np.ones(nc)        # m/s
    if args.facit:
        r = A_MINOR * prof["rho"]                                # mid-plane radius of each surface
        th = np.linspace(0, 2 * np.pi, 20)
        inp.update({
            "plasma_ni_main": prof["ne"],                        # m^-3
            "plasma_zeff": zeff,                                 # from the previous step
            "plasma_q": 1.0 + 2.0 * (r / A_MINOR) ** 2,
            "plasma_mach_i": 0.25 * np.ones(nc),                 # optional, zero if absent
            "plasma_B0": [B0],                                   # T, on the magnetic axis
            "plasma_aminor": [A_MINOR],                          # m
            "plasma_R_contours": np.asfortranarray(R0 + r[:, None] * np.cos(th)),   # m, (n_rho, n_theta)
            "plasma_Z_contours": np.asfortranarray(r[:, None] * np.sin(th)),        # m
        })
    if args.balance:
        # Donor neutrals peak at the edge. The caller owns them: in a coupled run it removes
        # aurora_cx_D/T_consumed from its pools after each step; here the background is fixed.
        n0 = 5e16 * np.exp((prof["rho"] - 1.0) * A_MINOR / 0.05)     # m^-3
        inp.update({
            "plasma_n0": 2 * n0,                                 # m^-3, D0 + T0
            "plasma_cx_D_n0": n0,                                # m^-3
            "plasma_cx_T_n0": n0,                                # m^-3
            "plasma_cx_D_T0": T0_D * np.ones(nc),                # eV
            "plasma_cx_T_T0": T0_T * np.ones(nc),                # eV
            # "plasma_cx_T0": T0_D * np.ones(nc),                # eV, the one donor of aurora_cx_dual = 0
            # transport of the material neutrals X0; zero by default
            # "aurora_z6_D_neutral": np.zeros(nc),               # m^2/s
            # "aurora_z6_V_neutral": np.zeros(nc),               # m/s, outward positive
            # "aurora_z6_neutral_tau": [0.0],                    # s, escape time at the wall; 0 closes it
        })
    return inp


def output_keys(args):
    """Outputs after each call: the state (also after sync) and the quantities of the step."""
    state, step = ["aurora_rvol", "aurora_rho", "aurora_R0_prev"], []
    for imp in args.imp:
        z = f"aurora_z{ZNUM[imp]}_"
        state += [z + k for k in ("nz", "n_tot", "n_Z1", "n_Z2", "Zmean", "n_ions", "P_line", "P_cont",
                                  "N_core", "vol_prev", "reservoirs")]
        step += [z + k for k in ("D", "V", "edge_fluxes")]
        if args.balance:
            state += [z + k for k in ("nz_full", "n0_state", "U0_state", "neutral_losses")]
            step += [z + k for k in ("P_atomic", "P_photon", "P_trans_e", "P_trans_i", "P_cx_i", "P_cx_rad",
                                     "cx_delta")]
    if args.balance:
        step += ["aurora_cx_consumed", "aurora_cx_D_consumed", "aurora_cx_T_consumed",
                 "aurora_cx_D_P_rad", "aurora_cx_T_P_rad", "aurora_cx_D_P_i", "aurora_cx_T_P_i"]
    return state, step


UNITS = {"nz": "cm^-3", "nz_full": "cm^-3", "n_tot": "m^-3", "n_Z1": "m^-3", "n_Z2": "m^-3", "n_ions": "m^-3",
         "Zmean": "1", "P_line": "W/m^3", "P_cont": "W/m^3", "P_atomic": "W/m^3", "P_photon": "W/m^3",
         "P_trans_e": "W/m^3", "P_trans_i": "W/m^3", "P_cx_i": "W/m^3", "P_cx_rad": "W/m^3", "D": "m^2/s",
         "V": "m/s", "N_core": "particles", "edge_fluxes": "1/s", "cx_delta": "m^-3 per step",
         "vol_prev": "cm^3", "reservoirs": "cm^-1 (N_*), 1/(cm s) (fluxes)", "n0_state": "m^-3",
         "U0_state": "J/m^3", "neutral_losses": "particles, J", "rvol": "cm", "rho": "1", "R0_prev": "cm",
         "cx_consumed": "m^-3 per step", "cx_D_consumed": "m^-3 per step", "cx_T_consumed": "m^-3 per step",
         "cx_D_P_rad": "W/m^3", "cx_T_P_rad": "W/m^3", "cx_D_P_i": "W/m^3", "cx_T_P_i": "W/m^3",
         "source_rate": "1/s", "D_anom": "m^2/s", "V_anom": "m/s",
         "plasma_dt": "s", "plasma_rho": "1", "plasma_volume": "m^3", "plasma_R0": "m", "plasma_ne": "m^-3",
         "plasma_Te": "eV", "plasma_Ti": "eV", "plasma_ni_main": "m^-3", "plasma_zeff": "1", "plasma_q": "1",
         "plasma_mach_i": "1", "plasma_B0": "T", "plasma_aminor": "m", "plasma_R_contours": "m",
         "plasma_Z_contours": "m", "plasma_n0": "m^-3", "plasma_cx_D_n0": "m^-3", "plasma_cx_T_n0": "m^-3",
         "plasma_cx_D_T0": "eV", "plasma_cx_T_T0": "eV"}


COLUMNS = {"edge_fluxes": ["tsu", "dsu", "dsul", "rcld", "rclb", "rcls", "rclp", "rclw"],
           "reservoirs": ["N_div", "N_pump", "N_mainret", "N_divret", "N_mainwall", "N_divwall", "N_out",
                          "tsu", "dsu", "dsul", "rcls"],
           "neutral_losses": ["particles", "energy"]}


def short(key):
    return key.split("_", 2)[2] if key.startswith("aurora_z") else key.removeprefix("aurora_")


def units(key):
    return UNITS.get(key, UNITS.get(short(key), ""))


def write_h5(path, setup, attrs, times, state, step, inputs):
    with h5py.File(path, "w") as f:
        f.attrs.update(attrs)

        def save(group, data):
            for k, v in data.items():
                if isinstance(v, dict):
                    save(group.create_group(k), v)
                elif isinstance(v, str):
                    group.create_dataset(k, data=v)
                else:
                    v = np.asarray(v)
                    group.create_dataset(k, data=v[0] if v.shape == (1,) else v)
        save(f.create_group("setup"), setup)

        tg = f.create_group("time")
        t_all = tg.create_dataset("time", data=np.asarray(times), dtype="float64")
        t_all.make_scale("time")
        t_step = tg.create_dataset("time_step", data=np.asarray(times[1:]), dtype="float64")
        t_step.make_scale("time_step")
        for group, data, scale in (("history/state", state, t_all), ("history/state", step, t_step),
                                   ("history/input", inputs, t_step)):
            for k, rows in data.items():
                d = f.require_group(group).create_dataset(k, data=np.stack(rows), dtype="float64",
                                                          compression="lzf")
                d.dims[0].attach_scale(scale)
                d.attrs["units"] = units(k)
                if short(k) in COLUMNS:
                    d.attrs["columns"] = COLUMNS[short(k)]


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--imp", nargs="+", choices=sorted(ZNUM), default=["C"])
    p.add_argument("--facit", action="store_true", help="FACIT neoclassical transport, rotation model 2")
    p.add_argument("--balance", action="store_true", help="energy balance, D/T charge exchange, material neutrals")
    p.add_argument("--steps", type=int, default=100)
    p.add_argument("--dt", type=float, default=1e-3, help="s")
    p.add_argument("--substeps", type=int, default=4)
    p.add_argument("--lib", help="library; default: fpm build of ../src into tests/_build")
    p.add_argument("--restart", help="HDF5 written by this script: continue from its last state")
    p.add_argument("--out", help="default: outputs/aurora_example_<imp>_<mode>.h5 in this folder")
    args = p.parse_args(argv)
    if args.balance and args.imp != ["C"]:
        p.error("--balance needs ionisation energies; this example has them for C only")

    import ctypes
    lib_path = S.library_path(args.lib)
    t = S.Table(ctypes.CDLL(str(lib_path)))

    def call(fn):
        ierr, key = t.call(fn)
        if ierr:
            raise RuntimeError(f"{fn}: ierr = {ierr}, key {key!r}")

    config, adas = configure(t, args)
    t0 = put_state(t, args)
    call("aurora_nsfsim_init")

    prof = plasma_profiles()
    state_keys, step_keys = output_keys(args)

    def zeff_now():
        # what the owner does with the outputs: Zeff of the next step (main ions Z = 1)
        return 1.0 + sum(t.get(f"aurora_z{ZNUM[i]}_n_Z2") - t.get(f"aurora_z{ZNUM[i]}_n_Z1")
                         for i in args.imp) / prof["ne"]

    for k, v in plasma_inputs(prof, args.dt, np.ones(N_CORE), args).items():
        t.put(k, v)
    call("aurora_nsfsim_sync")                           # outputs of the initial state, no time advance
    zeff = zeff_now()
    times = [t0]
    state = {k: [t.get(k)] for k in state_keys}
    step = {k: [] for k in step_keys}
    hist_in = {}

    for n in range(args.steps):
        inputs = plasma_inputs(prof, args.dt, zeff, args)
        for k, v in inputs.items():
            t.put(k, v)
            hist_in.setdefault(k, []).append(np.asarray(v, float))
        call("aurora_nsfsim_step")
        times.append(times[-1] + args.dt)
        for k in state_keys:
            state[k].append(t.get(k))
        for k in step_keys:
            step[k].append(t.get(k))
        zeff = zeff_now()
    t.free()

    setup = {"config": config, "adas": adas,
             "case": {"R0_m": R0, "a_m": A_MINOR, "B0_T": B0, "n_core": N_CORE, "n_sol": N_SOL,
                      "D_anom_m2s": D_ANOM, "V_anom_ms": V_ANOM, "dt_s": args.dt, "steps": args.steps,
                      "source_rate": {i: SOURCE[i] for i in args.imp}}}
    attrs = {"code": "aurora_standalone", "library": str(lib_path), "command": " ".join(sys.argv),
             "mode": "balance" if args.balance else "trace", "facit": int(args.facit),
             "completed_steps": args.steps, "created": datetime.datetime.now().isoformat(timespec="seconds"),
             "restart_from": args.restart or ""}
    mode = ("balance" if args.balance else "trace") + ("_facit" if args.facit else "")
    out = Path(args.out or S.HERE / "outputs" / f"aurora_example_{'_'.join(args.imp)}_{mode}.h5")
    out.parent.mkdir(parents=True, exist_ok=True)
    write_h5(out, setup, attrs, times, state, step, hist_in)

    print(f"{args.steps} steps of {args.dt:g} s, t = {times[-1]:.4g} s, written to {out}")
    w_m3 = state[f"aurora_z{ZNUM[args.imp[0]]}_vol_prev"][-1][:N_CORE] * 1e-6
    for imp in args.imp:
        z = f"aurora_z{ZNUM[imp]}_"
        p_rad = np.sum((state[z + "P_line"][-1] + state[z + "P_cont"][-1]) * w_m3)
        print(f"  {imp}: core content {state[z + 'N_core'][-1][0]:.4g}, core radiation {p_rad / 1e6:.4g} MW")


if __name__ == "__main__":
    main()
