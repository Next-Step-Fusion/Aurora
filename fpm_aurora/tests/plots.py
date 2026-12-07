import os

import numpy as np

import support  # noqa: F401  (puts the base tests folder on sys.path)
import helpers as H

STYLES = {
    "library": dict(H.STYLE_MINE),
    "converged": dict(H.STYLE_OMFIT),
    "python": dict(color=H.C_MUTED, lw=1.2, ls=":", zorder=4),
    "n_sub=1": dict(color="#009E73", lw=1.2, ls="-.", zorder=3),
}
MAX_PANELS = 7


def _plt():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    H.apply_style()
    return plt


def _save(fig, out, name):
    os.makedirs(out, exist_ok=True)
    p = os.path.join(out, name)
    fig.savefig(p, dpi=140)
    import matplotlib.pyplot as plt
    plt.close(fig)
    return p


def _states(nz):
    """Strongest charge states of nz (..., nion), at most MAX_PANELS, ascending."""
    peak = np.nanmax(np.abs(nz.reshape(-1, nz.shape[-1])), axis=0)
    idx = np.argsort(peak)[::-1][:min(MAX_PANELS, len(peak))]
    return np.sort(idx)


def _panels(plt, n):
    ncol = 4
    nrow = int(np.ceil(n / ncol))
    fig, axs = plt.subplots(nrow, ncol, figsize=(15, 3.8 * nrow))
    axs = np.atleast_1d(axs).ravel()
    for ax in axs[n:]:
        ax.set_visible(False)
    return fig, axs


def profiles(out, name, imp, x, runs, t, xlabel=r"$r_{vol}/r_{vol,LCFS}$"):
    """nz per charge state and total at one time. runs: label -> (x, nz (nr, nion))."""
    plt = _plt()
    first = next(iter(runs.values()))[1]
    states = _states(first)
    fig, axs = _panels(plt, len(states) + 1)
    for k, z in enumerate(states):
        xlim = H.auto_xlim([(xx, np.abs(nz[:, z])) for xx, nz in runs.values()], hard_max=1.05)
        for label, (xx, nz) in runs.items():
            axs[k].plot(xx, nz[:, z], label=label, **STYLES[label])
        axs[k].set_xlim(*xlim)
        axs[k].set_title(f"{imp}$^{{{z}+}}$", color=H.C_INK)
        axs[k].set_xlabel(xlabel)
    axs[0].set_ylabel(r"$n_z$  [cm$^{-3}$]")
    axs[0].legend(loc="best")
    a = axs[len(states)]
    for label, (xx, nz) in runs.items():
        a.plot(xx, nz.sum(1), **STYLES[label])
    a.set_xlim(0, 1.05)
    a.set_title("total", color=H.C_INK)
    a.set_xlabel(xlabel)
    for ax in axs[:len(states) + 1]:
        ax.axvline(1.0, color=H.C_MUTED, lw=0.7, ls=":")
    fig.suptitle(f"{name}: impurity density at t = {t:.4f} s", fontsize=12, color=H.C_INK)
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    return _save(fig, out, f"nz_{name}.png")


def radiation(out, name, x, runs, t):
    """Line, continuum and total radiated power density. runs: label -> (P_line, P_cont) [W/m^3]."""
    plt = _plt()
    fig, axs = plt.subplots(1, 3, figsize=(14, 4.0))
    for label, (pl, pc) in runs.items():
        for ax, y in zip(axs, (pl, pc, pl + pc)):
            ax.plot(x, np.maximum(y, 1e-30), label=label, **STYLES[label])
    for ax, title in zip(axs, ("line (PLT)", "continuum (PRB)", "total")):
        ax.set_yscale("log")
        ax.set_title(title, color=H.C_INK)
        ax.set_xlabel(r"$r_{vol}/r_{vol,LCFS}$")
    axs[0].set_ylabel(r"$P_{rad}$  [W m$^{-3}$]")
    axs[0].legend(loc="lower left")
    fig.suptitle(f"{name}: radiation at t = {t:.4f} s", fontsize=12, color=H.C_INK)
    fig.tight_layout(rect=(0, 0, 1, 0.92))
    return _save(fig, out, f"prad_{name}.png")


def traces(out, name, time, runs):
    """Time traces. runs: label -> dict(N_core [particles], P_rad [W], optional own time)."""
    plt = _plt()
    fig, axs = plt.subplots(1, 2, figsize=(11, 4.0))
    for label, tr in runs.items():
        tt = tr.get("time", time)
        axs[0].plot(tt, tr["N_core"], label=label, **STYLES[label])
        axs[1].plot(tt, tr["P_rad"], label=label, **STYLES[label])
    axs[0].set_ylabel("impurity content of the core [particles]")
    axs[1].set_ylabel("radiated power of the core [W]")
    for ax in axs:
        ax.set_xlabel("time [s]")
    axs[0].legend(loc="lower right")
    fig.suptitle(f"{name}: time traces", fontsize=12, color=H.C_INK)
    fig.tight_layout(rect=(0, 0, 1, 0.92))
    return _save(fig, out, f"traces_{name}.png")


def errors(out, name, time, runs):
    """max |nz - converged| / max |converged| per step, log scale. runs: label -> array."""
    plt = _plt()
    fig, ax = plt.subplots(figsize=(7, 4.0))
    for label, e in runs.items():
        ax.semilogy(time, np.maximum(e, 1e-16), label=label, **STYLES[label])
    ax.set_xlabel("time [s]")
    ax.set_ylabel(r"max$|n_z - n_z^{conv}|$ / max$|n_z^{conv}|$")
    ax.legend(loc="upper right")
    fig.suptitle(f"{name}: error against the converged run", fontsize=12, color=H.C_INK)
    fig.tight_layout(rect=(0, 0, 1, 0.92))
    return _save(fig, out, f"error_{name}.png")


def evolution(out, name, imp, x, nz_t, time, every=1, xlabel=r"$r_{vol}/r_{vol,LCFS}$"):
    """Animated nz per charge state (one panel, all states) over the run, as a gif."""
    import imageio

    plt = _plt()
    states = _states(nz_t)
    ymax = 1.05 * np.nanmax(nz_t[:, :, states])
    fig, ax = plt.subplots(figsize=(8, 5))
    frames = []
    for it in range(0, len(time), every):
        ax.clear()
        for z in states:
            ax.plot(x, nz_t[it, :, z], label=f"{imp}$^{{{z}+}}$")
        ax.set_ylim(0, ymax)
        ax.set_xlim(0, 1.05)
        ax.set_xlabel(xlabel)
        ax.set_ylabel(r"$n_z$  [cm$^{-3}$]")
        ax.set_title(f"{name}: t = {time[it]:.4f} s", color=H.C_INK)
        ax.legend(loc="upper right", ncol=2)
        fig.canvas.draw()
        frames.append(np.asarray(fig.canvas.buffer_rgba())[..., :3].copy())
    plt.close(fig)
    os.makedirs(out, exist_ok=True)
    p = os.path.join(out, f"nz_evolution_{name}.gif")
    imageio.mimsave(p, frames, duration=0.1, loop=0)
    return p


def facit(out, name, imp, x, lib_D, lib_V, ref_D, ref_V):
    """Used D and V (anomalous + FACIT, rvol coordinate) per charge state: library vs Python."""
    plt = _plt()
    peak = np.nanmax(np.abs(lib_D - lib_D[:, :1]), axis=0)
    live = np.where(peak > 1e-6 * np.nanmax(peak))[0]
    live = live[live > 0] if len(live) else np.array([1])
    states = np.unique(live[np.linspace(0, len(live) - 1, min(5, len(live))).astype(int)])
    fig, axs = plt.subplots(2, len(states), figsize=(3.1 * len(states), 6.2), squeeze=False)
    lin = max(np.nanmax(np.abs(lib_V[:, states])) * 1e-3, 1e-6)
    for k, z in enumerate(states):
        a0, a1 = axs[0][k], axs[1][k]
        a0.plot(x, lib_D[:, z], label="library", **STYLES["library"])
        a0.plot(x, ref_D[:, z], label="Python FACIT", **STYLES["converged"])
        a0.set_yscale("log")
        a0.set_title(f"{imp}$^{{{z}+}}$", color=H.C_INK)
        a1.plot(x, lib_V[:, z], **STYLES["library"])
        a1.plot(x, ref_V[:, z], **STYLES["converged"])
        a1.set_yscale("symlog", linthresh=lin)
        a1.set_xlabel(r"$r_{vol}/r_{vol,LCFS}$")
    axs[0][0].set_ylabel(r"$D$  [m$^2$/s]")
    axs[1][0].set_ylabel(r"$V$  [m/s]  (symlog)")
    axs[0][0].legend(loc="upper left")
    fig.suptitle(f"{name}: transport coefficients used (anomalous + FACIT)", fontsize=12, color=H.C_INK)
    fig.tight_layout(rect=(0, 0, 1, 0.93))
    return _save(fig, out, f"facit_{name}.png")


def multi_species(out, name, x, zeff, contrib, D_strong):
    """Shared Zeff, per-species contribution, D of the strongest charge state.
    zeff: label -> array; contrib: imp -> {label: array}; D_strong: imp -> (z, array)."""
    plt = _plt()
    fig, axs = plt.subplots(1, 3, figsize=(14, 4.2))
    for label, y in zeff.items():
        axs[0].plot(x, y, label=label, **STYLES[label])
    axs[0].set_ylabel(r"$Z_{eff}$")
    axs[0].set_title("shared effective charge", color=H.C_INK)
    axs[0].legend(loc="upper left")
    for imp, curves in contrib.items():
        for label, y in curves.items():
            axs[1].plot(x, y, **STYLES[label])
        k = int(np.argmax(curves["library"]))
        axs[1].annotate(imp, (x[k], curves["library"][k]), xytext=(4, 4), textcoords="offset points")
    axs[1].set_ylabel(r"$\Delta Z_{eff}$")
    axs[1].set_title("contribution of each species", color=H.C_INK)
    for imp, (z, y) in D_strong.items():
        axs[2].plot(x, y, **STYLES["library"])
        k = int(np.argmax(y))
        axs[2].annotate(f"{imp}$^{{{z}+}}$", (x[k], y[k]), xytext=(4, 4), textcoords="offset points")
    axs[2].set_yscale("log")
    axs[2].set_ylabel(r"$D$  [m$^2$/s]")
    axs[2].set_title("D used, strongest charge state", color=H.C_INK)
    for ax in axs:
        ax.set_xlabel(r"$r_{vol}/r_{vol,LCFS}$")
        ax.set_xlim(0, 1.0)
    fig.suptitle(f"{name}: C + W in one library call, shared Zeff", fontsize=12, color=H.C_INK)
    fig.tight_layout(rect=(0, 0, 1, 0.92))
    return _save(fig, out, f"{name}.png")


def balance(out, name, x, imp, nz, terms, cx):
    """Energy-balance run: populations, power terms, D/T donor consumption.
    terms: label -> W/m^3; cx: label -> m^-3 per step."""
    plt = _plt()
    fig, axs = plt.subplots(1, 3, figsize=(15, 4.2))
    for z in _states(nz):
        axs[0].plot(x, nz[:, z], label=f"{imp}$^{{{z}+}}$")
    axs[0].set_ylabel(r"$n_z$  [cm$^{-3}$]")
    axs[0].set_title("populations", color=H.C_INK)
    axs[0].legend(loc="upper right", ncol=2)
    lin = max(max(np.nanmax(np.abs(v)) for v in terms.values()) * 1e-4, 1e-6)
    for label, y in terms.items():
        axs[1].plot(x[:len(y)], y, label=label)
    axs[1].set_yscale("symlog", linthresh=lin)
    axs[1].set_ylabel(r"[W m$^{-3}$]  (symlog)")
    axs[1].set_title("energy terms of the step", color=H.C_INK)
    axs[1].legend(loc="best", fontsize=8)
    for label, y in cx.items():
        axs[2].plot(x[:len(y)], y, label=label)
    axs[2].set_ylabel(r"donors consumed per step [m$^{-3}$]")
    axs[2].set_title("CX: D and T donor consumption", color=H.C_INK)
    axs[2].legend(loc="best")
    for ax in axs:
        ax.set_xlabel(r"$r_{vol}/r_{vol,LCFS}$")
        ax.set_xlim(0, 1.05)
    fig.suptitle(f"{name}: energy-balance mode with D/T charge exchange", fontsize=12, color=H.C_INK)
    fig.tight_layout(rect=(0, 0, 1, 0.92))
    return _save(fig, out, f"{name}.png")
