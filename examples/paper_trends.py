"""Reproduce the main SIDP trends and save figures + CSV to ./results/paper_trends.

    python examples/paper_trends.py [--cycles 50] [--devices 3]

1. V_th,SET distribution vs. In composition (cycle-to-cycle variability)
2. SET/RESET V_th, MW and RWM vs. composition (compared with experiment)
3. Multilayer and 10 nm scaling
"""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from sidp import SIDPConfig, single_layer, tri_layer
from sidp import experiments as ex, plotting as sp
from sidp.compositions import DFT_DATA, composition_config

EXP_MW = {6.3: 0.60, 11.0: 0.82, 14.7: 0.59, 21.0: 0.09, 26.0: -0.19}  # TED Fig. 11 (measured); In 26 % inputs are extrapolated


def pooled_som(cfg, cycles, devices):
    r = [ex.som_cycles(cfg, cycles, seed=s) for s in range(1, devices + 1)]
    return np.concatenate([x.vth_set for x in r]), np.concatenate([x.vth_reset for x in r])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cycles", type=int, default=50)
    ap.add_argument("--devices", type=int, default=3)
    ap.add_argument("--out", default="results/paper_trends")
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)

    # 1. variability vs composition
    groups = {}
    pure = composition_config(6.3)
    pure.device.layers = single_layer(1.0)
    for label, cfg in [("Te", pure)] + [(f"In{k:g}", composition_config(k)) for k in DFT_DATA]:
        groups[label] = np.concatenate([ex.repeated_switching(cfg, a.cycles, seed=s)
                                        for s in range(1, a.devices + 1)])
    ax = sp.plot_vth_box(groups)
    ax.set_title("V_th,SET cycle-to-cycle distribution")
    plt.tight_layout(); plt.savefig(out / "vth_variability.png", dpi=200); plt.close()

    # 2. MW / RWM vs composition
    rows = []
    for In in DFT_DATA:
        vs, vr = pooled_som(composition_config(In), a.cycles, a.devices)
        rows.append([In, np.median(vs), vs.std(), np.median(vr), vr.std(),
                     ex.memory_window(vs, vr), EXP_MW[In], ex.read_window_margin(vs, vr)])
    rows = np.array(rows)
    np.savetxt(out / "mw_vs_composition.csv", rows, delimiter=",", fmt="%.4f",
               header="In_pct,Vth_SET_median,Vth_SET_std,Vth_RESET_median,Vth_RESET_std,MW_sim,MW_exp,RWM_sim",
               comments="")
    fig, ax = plt.subplots(figsize=(4, 3))
    ax.plot(rows[:, 0], rows[:, 5], "o-", label="MW (SIDP)")
    ax.plot(rows[:, 0], rows[:, 6], "s--", label="MW (experiment)")
    ax.plot(rows[:, 0], rows[:, 7], "^-", label="RWM (SIDP)")
    ax.axhline(0, color="k", lw=0.5)
    ax.set_xlabel("In (%)"); ax.set_ylabel("V"); ax.legend(frameon=False, fontsize=8)
    plt.tight_layout(); plt.savefig(out / "mw_vs_composition.png", dpi=200); plt.close()

    # 3. design strategies
    base = composition_config(11.0)
    ml = SIDPConfig.from_dict(base.to_dict()); ml.device.layers = tri_layer(0.8, 0.2)
    ml10 = SIDPConfig.from_dict(ml.to_dict()); ml10.device.width_cells = 10
    fig, axs = plt.subplots(1, 3, figsize=(12, 3), sharex=True)
    for ax, (name, cfg) in zip(axs, [("single layer", base), ("multilayer", ml), ("multilayer, 10 nm", ml10)]):
        vs, vr = pooled_som(cfg, a.cycles, a.devices)
        sp.plot_vth_cdf({"SET": vs, "RESET": vr}, ax=ax)
        ax.set_title(f"{name}: MW={ex.memory_window(vs, vr):.2f} V, RWM={ex.read_window_margin(vs, vr):.2f} V")
    plt.tight_layout(); plt.savefig(out / "design_strategies.png", dpi=200); plt.close()
    print(f"saved to {out.resolve()}")


if __name__ == "__main__":
    main()
