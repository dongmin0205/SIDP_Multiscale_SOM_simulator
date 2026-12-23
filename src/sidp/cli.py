"""Command-line entry point: ``sidp <protocol> CONFIG [options]``.

Examples
--------
    sidp som configs/single_layer.yaml --cycles 200 --seed 1 --out results/single
    sidp som configs/compositions/In11.yaml --devices 5 --figures --animate
    sidp switching configs/single_layer.yaml --cycles 500 --out results/c2c --figures

Outputs (in ``--out``)
----------------------
config_used.yaml          the exact configuration that was run
vth_set_reset.csv / vth.csv  V_th per cycle (column ``device`` = seed)
summary.json              MW, RWM, mean/std of V_th, ...
--figures  -> defect_grid.png, bond_strength.png, switching_state.png,
              band_bending.png, vth_cdf.png (som) / vth_trace.png (switching)
--animate  -> ramp.gif (path growth during one ramp),
              prob_ramp.gif (activation-probability map during the ramp),
              cycles.gif (cycle-by-cycle path / quench / V_th),
              prob_cycles.gif (read probability map after every write)
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

from .config import load_config, save_config
from .device import SIDPDevice
from .experiments import read_window_margin, memory_window, repeated_switching, som_cycles


def _figures(cfg, seed, out: Path, protocol: str, vth_data) -> list:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from . import plotting as pl

    a_nm = cfg.device.localization_length_nm
    dev = SIDPDevice(cfg, seed)
    saved = []

    def save(fig, name):
        fig.tight_layout()
        fig.savefig(out / name, dpi=150)
        plt.close(fig)
        saved.append(name)

    fig, ax = plt.subplots(figsize=(7, 2.8)); pl.plot_defect_grid(dev.grid, ax, a_nm); save(fig, "defect_grid.png")
    fig, ax = plt.subplots(figsize=(7, 2.8)); pl.plot_bond_strength(dev.grid, ax, a_nm); save(fig, "bond_strength.png")
    dev.form()
    ev = dev.write(+1)
    fig, ax = plt.subplots(figsize=(7, 3.2)); pl.plot_switching_state(dev, ev, ax); save(fig, "switching_state.png")
    fig, ax = plt.subplots(figsize=(5, 3.2)); pl.plot_band_bending(dev, ax)
    ax.set_title(f"after + write: dV_bi(BE) = {dev.built_in_shift(+1):.2f} V"); save(fig, "band_bending.png")
    if protocol == "som":
        s, r = vth_data
        fig, ax = plt.subplots(figsize=(5, 3.5))
        pl.plot_vth_cdf({"SET": s, "RESET": r}, ax, colors={"SET": "C0", "RESET": "C3"})
        ax.set_title(f"MW = {memory_window(s, r):.2f} V, RWM = {read_window_margin(s, r):.2f} V")
        save(fig, "vth_cdf.png")
    else:
        fig, ax = plt.subplots(figsize=(6, 3.2))
        for i, v in enumerate(vth_data):
            ax.plot(np.arange(1, v.size + 1), v, lw=0.8, label=f"device {i}")
        ax.set_xlabel("cycle"); ax.set_ylabel("V_th (V)")
        if len(vth_data) <= 8:
            ax.legend(fontsize=7, frameon=False)
        save(fig, "vth_trace.png")
    return saved


def _animations(cfg, seed, out: Path, protocol: str, n_cycles: int) -> list:
    import matplotlib
    matplotlib.use("Agg")
    from . import plotting as pl

    dev = SIDPDevice(cfg, seed)
    dev.form()
    dev.write(+1)
    pl.save_animation(pl.animate_ramp(dev, +1), out / "ramp.gif")
    pattern = "alternate" if protocol == "som" else "set"
    pl.save_animation(pl.animate_probability_ramp(dev, +1), out / "prob_ramp.gif")
    snaps = pl.record_cycles(dev, min(n_cycles, 60), pattern)
    pl.save_animation(pl.animate_cycles(dev, snapshots=snaps), out / "cycles.gif")
    pl.save_animation(pl.animate_probability_cycles(dev, snapshots=snaps), out / "prob_cycles.gif")
    return ["ramp.gif", "prob_ramp.gif", "cycles.gif", "prob_cycles.gif"]


def main(argv=None) -> int:
    """Run the ``sidp`` command; ``argv`` defaults to ``sys.argv[1:]``. Returns the exit code."""
    ap = argparse.ArgumentParser(prog="sidp", description="SIDP selector-only-memory simulator",
                                 formatter_class=argparse.RawDescriptionHelpFormatter, epilog=__doc__)
    ap.add_argument("protocol", choices=["som", "switching"],
                    help="som: SET/RESET read distributions, MW, RWM; "
                         "switching: repeated same-polarity switching (V_th variability)")
    ap.add_argument("config", help="YAML or JSON config file")
    ap.add_argument("--cycles", type=int, default=100, help="cycles per device (som: per polarity)")
    ap.add_argument("--seed", type=int, default=0, help="seed of the first device")
    ap.add_argument("--devices", type=int, default=1, help="number of devices (seeds seed..seed+N-1)")
    ap.add_argument("--out", default="results", help="output directory")
    ap.add_argument("--figures", "--save-maps", action="store_true", dest="figures",
                    help="also save maps and V_th plots as PNG")
    ap.add_argument("--animate", action="store_true",
                    help="also save ramp/prob_ramp/cycles/prob_cycles GIFs (first device)")
    args = ap.parse_args(argv)

    cfg = load_config(args.config)
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    save_config(cfg, out / "config_used.yaml")
    seeds = list(range(args.seed, args.seed + max(args.devices, 1)))

    if args.protocol == "som":
        res = [som_cycles(cfg, args.cycles, seed=s) for s in seeds]
        rows = [np.column_stack([np.full(r.vth_set.size, s), r.vth_set, r.vth_reset])
                for s, r in zip(seeds, res)]
        np.savetxt(out / "vth_set_reset.csv", np.vstack(rows), delimiter=",",
                   header="device,Vth_SET,Vth_RESET", comments="", fmt=["%d", "%.4f", "%.4f"])
        s = np.concatenate([r.vth_set for r in res])
        r_ = np.concatenate([r.vth_reset for r in res])
        summary = {"Vth_SET_median": float(np.median(s)), "Vth_SET_std": float(np.std(s)),
                   "Vth_RESET_median": float(np.median(r_)), "Vth_RESET_std": float(np.std(r_)),
                   "MW": memory_window(s, r_), "RWM": read_window_margin(s, r_),
                   "MW_per_device": [r.memory_window for r in res]}
        vth_data = (s, r_)
    else:
        vs = [repeated_switching(cfg, args.cycles, seed=s_) for s_ in seeds]
        rows = [np.column_stack([np.full(v.size, s_), np.arange(1, v.size + 1), v]) for s_, v in zip(seeds, vs)]
        np.savetxt(out / "vth.csv", np.vstack(rows), delimiter=",", header="device,cycle,Vth",
                   comments="", fmt=["%d", "%d", "%.4f"])
        allv = np.concatenate(vs)
        summary = {"Vth_mean": float(np.nanmean(allv)), "Vth_std": float(np.nanstd(allv)),
                   "Vth_std_c2c_mean": float(np.mean([np.nanstd(v) for v in vs])),
                   "Vth_std_d2d": float(np.std([np.nanmean(v) for v in vs]))}
        vth_data = vs
    summary.update(protocol=args.protocol, seeds=seeds, n_cycles=args.cycles)
    files = []
    if args.figures:
        files += _figures(cfg, args.seed, out, args.protocol, vth_data)
    if args.animate:
        files += _animations(cfg, args.seed, out, args.protocol, args.cycles)
    if files:
        summary["files"] = files
    (out / "summary.json").write_text(json.dumps(summary, indent=2))
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
