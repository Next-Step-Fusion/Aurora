from __future__ import annotations

import os
import sys
import tkinter as tk
from pathlib import Path
from tkinter import filedialog, messagebox, simpledialog, ttk
from typing import NamedTuple

for _var, _name in (("TCL_LIBRARY", f"tcl{tk.TclVersion}"), ("TK_LIBRARY", f"tk{tk.TkVersion}")):
    _dir = Path(sys.base_prefix, "lib", _name)
    if _var not in os.environ and _dir.is_dir():
        os.environ[_var] = str(_dir)

import h5py
import matplotlib
import numpy as np

matplotlib.use("TkAgg")
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk
from matplotlib.figure import Figure

ELEMENT = {1: "H", 2: "He", 3: "Li", 4: "Be", 5: "B", 6: "C", 7: "N", 8: "O", 10: "Ne", 18: "Ar",
           26: "Fe", 36: "Kr", 42: "Mo", 54: "Xe", 74: "W"}
RADIAL_MIN = 12
MAX_SERIES_PLOTS = 12


class Entry(NamedTuple):
    path: str
    column: int | None   
    name: str
    unit: str


def text(value) -> str:
    return value.decode("utf-8", errors="replace") if isinstance(value, bytes) else str(value)


def sections(h5: h5py.File) -> dict[str, tuple[str, list[Entry]]]:
    """Section label -> (kind, entries): 'profile' follows the step, 'series' is over time."""
    charge, radial, traces = {}, [], []
    for group in ("history/state", "history/input"):
        if group not in h5:
            continue
        prefix = "" if group.endswith("state") else "input: "
        for key, ds in h5[group].items():
            path, unit = f"{group}/{key}", text(ds.attrs.get("units", ""))
            if ds.ndim == 3 and not prefix:
                Z = ds.shape[2] - 1
                el = ELEMENT.get(Z, f"Z{Z}_")
                charge[f"Charge states: {key}"] = ("profile", [Entry(path, q, f"{el}{q}+", unit)
                                                              for q in range(Z + 1)])
            elif ds.ndim == 2 and ds.shape[1] >= RADIAL_MIN:
                radial.append(Entry(path, None, prefix + key, unit))
            elif ds.ndim == 2:
                cols = [text(c) for c in ds.attrs.get("columns", [])]
                for i in range(ds.shape[1]):
                    name = prefix + key + (f": {cols[i]}" if i < len(cols) else f"[{i}]" if ds.shape[1] > 1 else "")
                    traces.append(Entry(path, i, name, unit))
    order = ("_nz", "_nz_full", "_D", "_V")
    out = dict(sorted(charge.items(), key=lambda kv: next((i for i, o in enumerate(order) if kv[0].endswith(o)),
                                                          len(order))))
    if radial:
        out["Radial profiles"] = ("profile", radial)
    if traces:
        out["Time traces"] = ("series", traces)
    return out


def write_dat_table(path: str, headers: list[str], columns: list[np.ndarray]) -> None:
    """Equally sized numeric columns with an uncommented header row, as in the toolkit viewer."""
    arrays = [np.asarray(c).reshape(-1) for c in columns]
    if len({a.size for a in arrays}) != 1:
        raise ValueError("DAT export columns have different lengths")
    with open(path, "w", encoding="utf-8", newline="\n") as out:
        out.write("\t".join(h.replace("\t", " ") for h in headers) + "\n")
        np.savetxt(out, np.column_stack(arrays), delimiter="\t", fmt="%.17g")


class ViewerWindow(tk.Toplevel):
    def __init__(self, parent: tk.Misc | None = None, h5_path: str | None = None):
        super().__init__(parent)
        self.title("Aurora HDF5 viewer")
        self.geometry("1280x800")
        self.minsize(900, 600)
        self._h5: h5py.File | None = None
        self._h5_path: str | None = None
        self._sections: dict[str, tuple[str, list[Entry]]] = {}
        self._kind, self._entries, self._visible = "profile", [], []
        self._time = np.zeros(0)
        self._time_step = np.zeros(0)
        self._plot_after_id: str | None = None
        self._play_after_id: str | None = None
        self._playing = False
        self._build_ui()
        self.protocol("WM_DELETE_WINDOW", self.destroy)
        if h5_path and os.path.isfile(h5_path):
            self._load_h5(h5_path)

    # ------------------------------------------------------------ layout
    def _build_ui(self) -> None:
        bar = ttk.Frame(self, padding=5)
        bar.pack(fill="x")
        ttk.Button(bar, text="Open HDF5", command=self._on_open).pack(side="left")
        ttk.Button(bar, text="Refresh", command=self._refresh).pack(side="left", padx=(5, 0))
        self._path_var = tk.StringVar(value="No file open")
        ttk.Label(bar, textvariable=self._path_var).pack(side="left", padx=10)
        self._status_var = tk.StringVar(value="")
        ttk.Label(bar, textvariable=self._status_var, foreground="#555555").pack(side="right")

        pane = ttk.PanedWindow(self, orient="horizontal")
        pane.pack(fill="both", expand=True, padx=5, pady=(0, 5))
        left = ttk.Frame(pane, width=310, padding=5)
        right = ttk.Frame(pane)
        pane.add(left, weight=0)
        pane.add(right, weight=1)

        ttk.Label(left, text="Data section").pack(anchor="w")
        self._section_var = tk.StringVar()
        self._section_box = ttk.Combobox(left, state="readonly", textvariable=self._section_var)
        self._section_box.pack(fill="x", pady=(2, 7))
        self._section_box.bind("<<ComboboxSelected>>", self._on_section_changed)
        ttk.Label(left, text="Filter").pack(anchor="w")
        self._filter_var = tk.StringVar()
        ttk.Entry(left, textvariable=self._filter_var).pack(fill="x", pady=(2, 7))
        self._filter_var.trace_add("write", lambda *_: self._apply_filter(self._selected_names()))
        frame = ttk.Frame(left)
        frame.pack(fill="both", expand=True)
        scroll = ttk.Scrollbar(frame)
        scroll.pack(side="right", fill="y")
        self._listbox = tk.Listbox(frame, selectmode="extended", exportselection=False, yscrollcommand=scroll.set)
        self._listbox.pack(side="left", fill="both", expand=True)
        scroll.configure(command=self._listbox.yview)
        self._listbox.bind("<<ListboxSelect>>", lambda _e: self._schedule_plot())
        buttons = ttk.Frame(left)
        buttons.pack(fill="x", pady=5)
        ttk.Button(buttons, text="Select all", command=self._select_all).pack(side="left")
        ttk.Button(buttons, text="Clear", command=self._clear_selection).pack(side="left", padx=4)
        self._log_var = tk.BooleanVar(value=False)
        ttk.Checkbutton(left, text="Log scale", variable=self._log_var,
                        command=self._schedule_plot).pack(anchor="w")
        ttk.Button(left, text="Export to DAT", command=self._export_to_dat).pack(fill="x", pady=(4, 0))
        ttk.Label(left, wraplength=285, foreground="#666666",
                  text="Profiles are shown for the selected step against rho = rvol/rvol_lcfs "
                       "(> 1 in the SOL). Quantities of a step (D, V, powers, CX) belong to the "
                       "step that ends at the selected time. Time traces show the whole run."
                  ).pack(fill="x", pady=(8, 0))

        self._figure = Figure(figsize=(8, 6), dpi=100)
        self._canvas = FigureCanvasTkAgg(self._figure, master=right)
        self._canvas.get_tk_widget().pack(fill="both", expand=True)
        nav = NavigationToolbar2Tk(self._canvas, right, pack_toolbar=False)
        nav.update()
        nav.pack(fill="x")
        self._show_message("Open an Aurora HDF5 file")

        bottom = ttk.Frame(self, padding=(8, 2, 8, 7))
        bottom.pack(fill="x")
        ttk.Label(bottom, text="Step:").pack(side="left")
        self._step_var = tk.DoubleVar(value=0)
        self._slider = ttk.Scale(bottom, from_=0, to=0, variable=self._step_var, command=self._on_step_changed)
        self._slider.pack(side="left", fill="x", expand=True, padx=8)
        self._play_button = ttk.Button(bottom, text="▶ Play", command=self._toggle_play)
        self._play_button.pack(side="left", padx=(0, 6))
        ttk.Label(bottom, text="FPS:").pack(side="left")
        self._fps_var = tk.StringVar(value="10")
        ttk.Spinbox(bottom, from_=0.1, to=120.0, increment=1.0, width=5,
                    textvariable=self._fps_var).pack(side="left", padx=(3, 8))
        self._step_label = ttk.Label(bottom, text="—", width=28, anchor="e")
        self._step_label.pack(side="left")

    def _show_message(self, msg: str) -> None:
        self._figure.clear()
        ax = self._figure.add_subplot(111)
        ax.axis("off")
        ax.text(0.5, 0.5, msg, ha="center", va="center", color="#666666", fontsize=12)
        self._canvas.draw_idle()

    # ------------------------------------------------------------ file
    def _on_open(self) -> None:
        path = filedialog.askopenfilename(title="Open Aurora results",
                                          filetypes=(("HDF5", "*.h5 *.hdf5"), ("All files", "*.*")))
        if path:
            self._load_h5(path)

    def _close_h5(self) -> None:
        if self._h5 is not None:
            self._h5.close()
            self._h5 = None

    def _load_h5(self, path: str, keep_selection: bool = False) -> None:
        self._stop_playback()
        selected = self._selected_names() if keep_selection else []
        section, index = self._section_var.get(), self._index()
        try:
            self._close_h5()
            self._h5 = h5py.File(path, "r")
            self._h5_path = os.path.abspath(path)
            self._time = np.asarray(self._h5["time/time"])
            self._time_step = np.asarray(self._h5["time/time_step"])
            self._sections = sections(self._h5)
        except Exception as error:
            self._close_h5()
            messagebox.showerror("Failed to open HDF5", str(error))
            return
        a = self._h5.attrs
        self._path_var.set(os.path.basename(path))
        self._status_var.set(f"{text(a.get('mode', ''))}{', FACIT' if a.get('facit', 0) else ''}; "
                             f"steps: {len(self._time) - 1}")
        self._slider.configure(to=max(0, len(self._time) - 1))
        self._step_var.set(min(index, len(self._time) - 1) if keep_selection else len(self._time) - 1)
        self._section_box.configure(values=list(self._sections))
        self._section_var.set(section if section in self._sections else next(iter(self._sections), ""))
        self._set_section(selected)

    def _refresh(self) -> None:
        if self._h5_path:
            self._load_h5(self._h5_path, keep_selection=True)

    # ------------------------------------------------------------ selection
    def _on_section_changed(self, _event: object = None) -> None:
        self._filter_var.set("")
        self._set_section([])

    def _set_section(self, selected: list[str]) -> None:
        self._kind, self._entries = self._sections.get(self._section_var.get(), ("profile", []))
        self._apply_filter(selected)
        if not self._listbox.curselection() and self._listbox.size():
            if self._section_var.get().startswith("Charge states"):
                self._listbox.selection_set(0, "end")
            else:
                self._listbox.selection_set(0)
        self._update_step_label()
        self._schedule_plot()

    def _apply_filter(self, selected: list[str]) -> None:
        query = self._filter_var.get().strip().lower()
        self._visible = [e for e in self._entries if query in e.name.lower()]
        self._listbox.delete(0, "end")
        for e in self._visible:
            self._listbox.insert("end", e.name + (f"  [{e.unit}]" if e.unit and e.unit != "1" else ""))
        for row, e in enumerate(self._visible):
            if e.name in selected:
                self._listbox.selection_set(row)

    def _selected(self) -> list[Entry]:
        return [self._visible[row] for row in self._listbox.curselection()]

    def _selected_names(self) -> list[str]:
        return [e.name for e in self._selected()]

    def _select_all(self) -> None:
        self._listbox.selection_set(0, "end")
        self._schedule_plot()

    def _clear_selection(self) -> None:
        self._listbox.selection_clear(0, "end")
        self._show_message("Select one or more curves")

    # ------------------------------------------------------------ data
    def _index(self) -> int:
        n = len(self._time)
        return max(0, min(int(round(self._step_var.get())), n - 1)) if n else 0

    def _row(self, ds: h5py.Dataset) -> tuple[int, int]:
        """Row of ds for the selected time, and the index of its time in /time/time."""
        k = self._index()
        if ds.shape[0] == len(self._time):
            return k, k
        j = max(k - 1, 0)                   # quantity of the step that ends at time k
        return j, j + 1

    def _profile(self, e: Entry) -> tuple[np.ndarray, np.ndarray, int]:
        ds = self._h5[e.path]
        row, k = self._row(ds)
        y = np.asarray(ds[row] if e.column is None else ds[row, :, e.column])
        x = np.asarray(self._h5["history/state/aurora_rho"][k])[:y.size]
        return x, y, k

    def _series(self, e: Entry) -> tuple[np.ndarray, np.ndarray]:
        ds = self._h5[e.path]
        t = self._time if ds.shape[0] == len(self._time) else self._time_step
        return t, np.asarray(ds[:, e.column])

    # ------------------------------------------------------------ plots
    def _schedule_plot(self) -> None:
        if self._plot_after_id is not None:
            self.after_cancel(self._plot_after_id)
        self._plot_after_id = self.after(60, self._plot_current)

    def _plot_current(self) -> None:
        self._plot_after_id = None
        if self._h5 is None:
            return
        selected = self._selected()
        if not selected:
            self._show_message("Select one or more curves")
            return
        try:
            self._plot_profiles(selected) if self._kind == "profile" else self._plot_series(selected)
        except Exception as error:
            self._show_message(f"Failed to read data:\n{error}")

    def _plot_profiles(self, selected: list[Entry]) -> None:
        self._figure.clear()
        ax = self._figure.add_subplot(111)
        times = set()
        for e in selected:
            x, y, k = self._profile(e)
            times.add(k)
            ax.plot(x, y, linewidth=1.5, label=e.name)
        if self._log_var.get():
            ax.set_yscale("log", nonpositive="mask")
        units = {e.unit for e in selected}
        ax.set_xlabel("rho = rvol / rvol_lcfs")
        ax.set_ylabel(units.pop() if len(units) == 1 else "value")
        ax.axvline(1.0, color="#999999", linewidth=0.8, linestyle=":")
        ax.set_title(f"{self._section_var.get()}; t = {self._time[max(times)]:.6g} s")
        ax.grid(True, alpha=0.3)
        ax.legend(fontsize=8, ncol=2 if len(selected) > 8 else 1)
        self._figure.tight_layout()
        self._canvas.draw_idle()

    def _plot_series(self, selected: list[Entry]) -> None:
        if len(selected) > MAX_SERIES_PLOTS:
            self._show_message(f"Selected {len(selected)} curves. Maximum: {MAX_SERIES_PLOTS}")
            return
        self._figure.clear()
        cols = 2 if len(selected) > 1 else 1
        rows = (len(selected) + cols - 1) // cols
        for i, e in enumerate(selected):
            ax = self._figure.add_subplot(rows, cols, i + 1)
            t, y = self._series(e)
            ax.plot(t, y, linewidth=1.1)
            ax.axvline(self._time[self._index()], color="#999999", linewidth=0.8, linestyle=":")
            if self._log_var.get():
                ax.set_yscale("log", nonpositive="mask")
            ax.set_title(e.name, fontsize=9)
            ax.set_xlabel("t [s]", fontsize=8)
            ax.set_ylabel(e.unit, fontsize=8)
            ax.tick_params(labelsize=8)
            ax.grid(True, alpha=0.3)
        self._figure.tight_layout()
        self._canvas.draw_idle()

    # ------------------------------------------------------------ export
    def _export_table(self, selected: list[Entry]) -> tuple[list[str], list[np.ndarray], str]:
        if self._h5 is None or not selected:
            raise ValueError("Select one or more curves")
        names = [e.name.replace(" ", "") for e in selected]
        if self._kind == "series":
            # quantities of a step have no value at the initial time: NaN there
            ys = [np.r_[np.full(len(self._time) - len(y), np.nan), y] for _, y in map(self._series, selected)]
            return ["time_s"] + names, [self._time] + ys, "time_traces.dat"
        data = [self._profile(e) for e in selected]
        if len({y.size for _, y, _ in data}) != 1:
            raise ValueError("Core-only and core+SOL profiles have different grids; export them separately")
        k = data[0][2]
        return ["rho"] + names, [data[0][0]] + [y for _, y, _ in data], f"profiles_t{self._time[k]:.6g}s.dat"

    def _export_to_dat(self) -> None:
        try:
            headers, columns, initial = self._export_table(self._selected())
        except (KeyError, ValueError) as error:
            messagebox.showerror("DAT export", str(error))
            return
        folder = os.path.dirname(self._h5_path) if self._h5_path else os.getcwd()
        name = simpledialog.askstring("DAT export", f"File name in directory:\n{folder}",
                                      initialvalue=initial, parent=self)
        if not name or not name.strip():
            return
        name = name.strip()
        if name != os.path.basename(name):
            messagebox.showerror("DAT export", "Enter a file name without a path")
            return
        path = os.path.join(folder, name if name.lower().endswith(".dat") else name + ".dat")
        if os.path.exists(path) and not messagebox.askyesno("DAT export", f"File exists:\n{path}\n\nOverwrite?"):
            return
        try:
            write_dat_table(path, headers, columns)
        except (OSError, ValueError) as error:
            messagebox.showerror("DAT export", str(error))
            return
        self._status_var.set(f"DAT saved: {os.path.basename(path)}")

    # ------------------------------------------------------------ step and playback
    def _on_step_changed(self, _value: str | None = None) -> None:
        self._update_step_label()
        self._schedule_plot()

    def _update_step_label(self) -> None:
        if not len(self._time):
            self._step_label.configure(text="—")
            return
        k = self._index()
        self._step_label.configure(text=f"{k} / {len(self._time) - 1}; t={self._time[k]:.6g} s")

    def _fps(self) -> float:
        try:
            return max(0.1, min(120.0, float(self._fps_var.get().replace(",", "."))))
        except (tk.TclError, ValueError):
            return 10.0

    def _toggle_play(self) -> None:
        if self._playing:
            self._stop_playback()
        elif len(self._time) > 1:
            if self._index() >= len(self._time) - 1:
                self._step_var.set(0)
            self._playing = True
            self._play_button.configure(text="❚❚ Pause")
            self._play_next()

    def _stop_playback(self) -> None:
        self._playing = False
        if self._play_after_id is not None:
            self.after_cancel(self._play_after_id)
            self._play_after_id = None
        if hasattr(self, "_play_button"):
            self._play_button.configure(text="▶ Play")

    def _play_next(self) -> None:
        self._play_after_id = None
        if not self._playing:
            return
        self._update_step_label()
        self._plot_current()
        k = self._index() + 1
        if k >= len(self._time):
            self._stop_playback()
            return
        self._step_var.set(k)
        self._play_after_id = self.after(max(1, int(round(1000.0 / self._fps()))), self._play_next)

    def destroy(self) -> None:
        self._stop_playback()
        if self._plot_after_id is not None:
            self.after_cancel(self._plot_after_id)
        self._close_h5()
        super().destroy()


def main() -> None:
    root = tk.Tk()
    root.withdraw()
    viewer = ViewerWindow(root, h5_path=sys.argv[1] if len(sys.argv) > 1 else None)
    viewer.protocol("WM_DELETE_WINDOW", root.destroy)
    root.mainloop()


if __name__ == "__main__":
    main()
