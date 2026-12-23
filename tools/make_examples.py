"""Regenerate and execute the example notebooks in examples/.

    python tools/make_examples.py            # all
    python tools/make_examples.py 01 04      # only these

Each notebook loads precomputed results from examples/data/ (large device
ensembles) and also runs a small simulation live, so it can be checked and
changed in a few minutes on a laptop.
"""
import sys
from pathlib import Path

import nbformat as nbf
from nbclient import NotebookClient

ROOT = Path(__file__).resolve().parents[1]
EX = ROOT / "examples"

SETUP = """import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import sidp
from sidp import SIDPDevice
from sidp.compositions import reference_config
from sidp import experiments as ex, plotting as sp

plt.rcParams.update({"figure.dpi": 110, "font.size": 9})
DATA = "data/"
exp = pd.read_csv(DATA + "experiment.csv")
print("sidp", sidp.__version__)"""

BOOKS = {}


def book(key, name):
    cells = []
    BOOKS[key] = (name, cells)
    return (lambda s: cells.append(nbf.v4.new_markdown_cell(s)),
            lambda s: cells.append(nbf.v4.new_code_cell(s)))


# --------------------------------------------------------------------------- 01
md, code = book("01", "01_paper_quantities.ipynb")
md("""# 01 Paper quantities by composition: V$_{th}$, MW, RWM, variability

This notebook puts the simulated quantities of the TED 2026 and IEDM 2025 papers next to the measurements, composition by
composition (pure Te and In 6.3, 11, 14.7, 21, 26 %):

* threshold voltage V$_{th,SET}$,
* memory window MW = median V$_{th,RESET}$ - median V$_{th,SET}$,
* read window margin RWM = min V$_{th,RESET}$ - max V$_{th,SET}$ (per device),
* cycle-to-cycle variability of SET, σ/μ.

Two device geometries are shown:

* **pillar** (the package defaults, the device type of the TED paper): 100 nm wide, 30 nm thick;
* **mushroom** (`reference_config(In, "mushroom")`): 500 nm film on a 100 nm bottom contact.

The large ensembles (pillar 32 devices, mushroom 3,000 devices per composition) are loaded from `data/`. Section 3 runs a
small ensemble live (a few minutes). Measured values are our own data.

| quantity | source of the measurement |
|---|---|
| V$_{th,SET}$ | TED Figs. 7 and 9(b) |
| MW, RWM | TED Fig. 11 (RWM at 11 %: +0.23 V) |
| SET σ/μ | IEDM 2025 Fig. 14(a) |""")
code(SETUP)
md("""## 1. Pillar (package defaults), 32 devices x 300 cycles""")
code("""pc = pd.read_csv(DATA + "pillar_composition.csv")
t = pc[["In", "vth_set", "vth_set_exp", "MW", "MW_exp", "RWM", "cv_set_pct", "cv_set_exp_pct"]].copy()
t.columns = ["In %", "Vth,SET", "Vth,SET expt", "MW", "MW expt", "RWM", "SET σ/μ %", "SET σ/μ expt %"]
t.merge(exp[["In", "rwm_V"]].rename(columns={"In": "In %", "rwm_V": "RWM expt"}), on="In %").round(2)""")
md("""## 2. Mushroom, 3,000 devices per composition

Every device has its own defect map (device seed). The table gives the ensemble mean ± SD; the representative device is
the seed closest to the measurement on all targets after five independent re-runs of its switching
(`studies/seeds/seed_sweep.py`).""")
code("""ms = pd.read_csv(DATA + "mushroom_ensemble_summary.csv")
dev = pd.read_csv(DATA + "mushroom_ensemble_devices.csv.gz")
rep = pd.read_csv(DATA + "mushroom_representative.csv")
g = dev.groupby("In")
summary = pd.DataFrame({
    "Vth,SET": g.vth.mean(), "Vth sd": g.vth.std(),
    "MW": g.mw.mean(), "MW sd": g.mw.std(),
    "RWM": g.rwm.mean(), "RWM sd": g.rwm.std(),
    "SET σ/μ %": 100 * g.cv.mean(),
    "open devices %": 100 * g.rwm.apply(lambda r: (r > 0).mean()),
}).round(3)
summary""")
code("""fig, axs = plt.subplots(2, 2, figsize=(9, 6.2))
x = exp.In
for ax, (col_p, col_m, col_e, lab) in zip(axs.flat, [
        ("vth_set", "vth", "vth_set_V", "V$_{th,SET}$ (V)"),
        ("MW", "mw", "mw_V", "MW (V)"),
        ("RWM", "rwm", "rwm_V", "RWM (V)"),
        ("cv_set_pct", "cv", "set_cv_pct", "SET σ/μ (%)")]):
    k = 100 if col_m == "cv" else 1
    ax.plot(pc.In, pc[col_p], "o-", color="C0", label="pillar, 32 devices")
    ax.errorbar(g[col_m].mean().index, k * g[col_m].mean(), yerr=k * g[col_m].std(), fmt="s-", color="C1",
                capsize=3, label="mushroom, 3,000 devices (mean ± SD)")
    ax.plot(x, exp[col_e], "k*", ms=11, label="measurement")
    ax.set_xlabel("In (%)"); ax.set_ylabel(lab)
    if col_m == "rwm":
        ax.axhline(0, color="0.7", lw=0.8)
axs[0, 0].legend(fontsize=7, frameon=False)
fig.tight_layout()""")
md("""**Reading the comparison**

* Reproduced: V$_{th,SET}$ rises with In up to 14.7 %; MW peaks at 11 % and falls at 21-26 %; SET variability falls
  monotonically from pure Te to In-rich films (Te > 6.3 > 11 > 14.7 > 21 > 26 %).
* Not reproduced: V$_{th,SET}$ saturates near 2.5 V at 21-26 % (measured 2.85-3.1 V); SET σ/μ of
  Te and 6.3 % is about two thirds of the measurement; the per-device RWM is negative or near zero for most compositions
  (the measured RWM is positive only at 11 and 14.7 %). The negative MW at 26 % cannot appear, because the model has only negative
  quenched charge.""")
md("""## 3. Run it yourself (small ensemble, about four minutes)

Same protocol as the precomputed tables: 300 cycles per device, the first 30 left out. Two things depend on the protocol:

* the MW is larger in the first ~100 cycles (about 0.9 V at 11 %) and settles near 0.75 V as re-bonding renews the weak
  bonds;
* the RWM is the lowest RESET minus the highest SET, so it shrinks as more cycles are counted.""")
code("""rows = []
for In in [0.0, 11.0, 21.0]:
    cfg = reference_config(In)                     # pillar; use reference_config(In, "mushroom") for the mushroom cell
    for seed in range(1, 4):
        r = ex.som_cycles(cfg, 300, seed=seed)
        s, rs = r.vth_set[30:], r.vth_reset[30:]   # leave out the first 30 cycles
        rows.append(dict(In=In, seed=seed, vth_set=np.median(s), mw=np.median(rs) - np.median(s),
                         rwm=rs.min() - s.max(), cv=100 * s.std() / s.mean()))
live = pd.DataFrame(rows).groupby("In").mean().drop(columns="seed").round(3)
live.join(exp.set_index("In")[["vth_set_V", "mw_V", "rwm_V", "set_cv_pct"]])""")

# --------------------------------------------------------------------------- 02
md, code = book("02", "02_variability_c2c_d2d.ipynb")
md("""# 02 Variability: cycle-to-cycle (C2C) and device-to-device (D2D)

* **C2C**: the spread of V$_{th}$ of one device over many cycles. In SIDP it comes from re-bonding of the weak Te-Te bonds
  broken at every switching event and from the number of quenched Te$_2^{2-}$ defects left behind.
* **D2D**: the spread of a device's mean V$_{th}$ between devices with different defect maps.

The order Te > 6.3 > 11 > 14.7 > 21 > 26 % (C2C) is a requirement of the model. RESET is more variable than SET
because the number of quenched interface charges changes from cycle to cycle.""")
code(SETUP)
md("""## 1. C2C and D2D by composition (pillar, 32 devices x 300 cycles)""")
code("""pc = pd.read_csv(DATA + "pillar_composition.csv")
fig, axs = plt.subplots(1, 3, figsize=(11, 3.2))
axs[0].plot(pc.In, 1000 * pc.c2c_set, "o-", label="SET")
axs[0].plot(pc.In, 1000 * pc.c2c_reset, "s-", label="RESET")
axs[0].set_ylabel("C2C σ (mV)"); axs[0].legend(frameon=False)
axs[1].plot(pc.In, pc.cv_set_pct, "o-", label="simulation")
axs[1].plot(exp.In, exp.set_cv_pct, "k*", ms=11, label="measurement (IEDM Fig. 14a)")
axs[1].set_ylabel("SET σ/μ (%)"); axs[1].legend(frameon=False, fontsize=7)
axs[2].plot(pc.In, 1000 * pc.d2d_set, "o-", color="C2")
axs[2].set_ylabel("D2D σ of mean V$_{th,SET}$ (mV)")
for ax in axs: ax.set_xlabel("In (%)")
fig.tight_layout()""")
md("""## 2. D2D in a large ensemble (mushroom, 3,000 devices per composition)

Each point of the histogram is one device (its own defect map) cycled 300 times.""")
code("""dev = pd.read_csv(DATA + "mushroom_ensemble_devices.csv.gz")
fig, axs = plt.subplots(1, 3, figsize=(11, 3.2))
for In, d in dev.groupby("In"):
    lab = "Te" if In == 0 else f"{In:g} %"
    axs[0].hist(d.vth, bins=40, histtype="step", label=lab)
    axs[1].hist(d.mw, bins=40, histtype="step")
    axs[2].hist(100 * d.cv, bins=40, histtype="step")
axs[0].set_xlabel("device median V$_{th,SET}$ (V)"); axs[1].set_xlabel("device MW (V)"); axs[2].set_xlabel("device SET σ/μ (%)")
axs[0].set_ylabel("devices"); axs[0].legend(fontsize=7, frameon=False)
fig.tight_layout()
dev.groupby("In")[["vth", "mw", "cv"]].std().rename(columns=lambda c: c + " D2D sd").round(3)""")
md("""## 3. One device per composition, live (pillar, 300 cycles)""")
code("""fig, axs = plt.subplots(1, 2, figsize=(11, 3.4))
groups = {}
for In in [0.0, 6.3, 11.0, 14.7, 21.0]:
    r = ex.som_cycles(reference_config(In), 300, seed=1)
    lab = "Te" if In == 0 else f"In {In:g} %"
    axs[0].plot(r.vth_set, ".", ms=2, label=lab)
    groups[lab] = r.vth_set[20:]
    groups[lab + " RESET"] = r.vth_reset[20:]
axs[0].set_xlabel("cycle"); axs[0].set_ylabel("V$_{th,SET}$ (V)"); axs[0].legend(fontsize=7, frameon=False, ncol=2)
sp.plot_vth_cdf({k: v for k, v in groups.items() if "RESET" not in k}, ax=axs[1])
axs[1].set_title("SET V$_{th}$ distribution (cycles 21-300)")
fig.tight_layout()
pd.DataFrame({k: [v.std() * 1000, 100 * v.std() / v.mean()] for k, v in groups.items()},
             index=["C2C σ (mV)", "σ/μ (%)"]).round(1)""")

# --------------------------------------------------------------------------- 03
md, code = book("03", "03_scaling_and_multilayer.ipynb")
md("""# 03 Design: electrode size, film thickness and multilayer stack

The TED paper proposes two design strategies for SOM: **scaling** the device and a **multilayer** stack with Te-rich
interfaces on an In-rich bulk. This notebook compares the model with the paper:

| figure | what | paper value (simulation in the paper unless noted) |
|---|---|---|
| TED Fig. 10(a) | C2C σ vs bottom-electrode size | grows with the electrode (measurement) |
| TED Fig. 10(c) | activated defects N$_a$ vs size | 0.15 / 0.6 / 0.75 / 1.1 / 3.7 k at 10 / 50 / 100 / 500 / 1000 nm |
| TED Fig. 13(b) | multilayer, interface Te-Te share 20 → 70 % (bulk 20 %) | MW 0.05 → 1.3 V; SET 2.9 → 2.0 V; RESET 3.15 → 3.35 V |
| TED Fig. 14(b) | 10 nm device, interface 80 % / bulk 20 % | SET 2.44 V (σ 93 mV), RESET 6.78 V (σ 432 mV), MW 4.34 V, RWM 2.83 V |

All precomputed points are 32 devices x 300 cycles (In 11 % unless noted).""")
code(SETUP + """
pil = pd.read_csv(DATA + "design_pillar.csv"); mus = pd.read_csv(DATA + "design_mushroom.csv")
paper = pd.read_csv(DATA + "paper_simulation_targets.csv")""")
md("""## 1. Electrode size

Pillar: the whole device is as wide as the electrode. Mushroom: the 500 nm film stays, only the bottom contact shrinks
(the geometry of the measurement, where the top electrode is µm-sized).""")
code("""fig, axs = plt.subplots(1, 3, figsize=(11, 3.2))
for geo, d, m in [("pillar", pil, "o-"), ("mushroom", mus, "s--")]:
    b = d[d.study == "bewidth"]
    for In, q in b.groupby("In"):
        lab = f"{geo}, " + ("Te" if In == 0 else f"{In:g} %")
        q = q.sort_values("be")
        axs[0].plot(q.be, 1000 * q.c2c_set, m, ms=4, label=lab)
        axs[1].plot(q.be, q.mw, m, ms=4)
for ax in axs[:2]:
    ax.set_xscale("log"); ax.set_xlabel("electrode width (nm)")
axs[0].set_ylabel("SET C2C σ (mV)"); axs[1].set_ylabel("MW (V)")
axs[0].legend(fontsize=6, frameon=False, ncol=2)
na = pd.read_csv(DATA + "activated_defects.csv")
for geo, q in na.groupby("geometry"):
    axs[2].plot(q.be, q.act_set, "o-", label=f"model, {geo}")
pp = paper[paper.case == "activated_defects"]
axs[2].plot([int(s.split("_")[1][:-2]) for s in pp.quantity], pp.value, "k*", ms=10, label="TED Fig. 10(c)")
axs[2].set_xscale("log"); axs[2].set_yscale("log"); axs[2].set_xlabel("electrode width (nm)")
axs[2].set_ylabel("activated defects at SET"); axs[2].legend(fontsize=7, frameon=False)
fig.tight_layout()""")
md("""* MW grows as the electrode shrinks in both geometries (the same quenched charge sits on a smaller area).
* N$_a$ agrees with TED Fig. 10(c) within about 25 % at 10-50 nm; at 500 nm the model activates about four times more.
* C2C growing with the electrode size, as measured, appears only at 11 % (pillar) and is weak; this is a known limit.""")
md("""## 2. Film thickness (pillar and mushroom, In 11 %)""")
code("""fig, axs = plt.subplots(1, 2, figsize=(8, 3))
for geo, d, m in [("pillar", pil, "o-"), ("mushroom", mus, "s--")]:
    q = d[d.study == "thickness"].sort_values("L")
    axs[0].plot(q.L, q.vth_set, m, label=f"{geo} SET"); axs[0].plot(q.L, q.vth_reset, m, mfc="none", label=f"{geo} RESET")
    axs[1].plot(q.L, q.mw, m, label=geo)
axs[0].set_ylabel("V$_{th}$ (V)"); axs[1].set_ylabel("MW (V)")
for ax in axs: ax.set_xlabel("film thickness (nm)"); ax.legend(fontsize=7, frameon=False)
fig.tight_layout()""")
md("""## 3. Multilayer: interface Te-Te share (TED Fig. 13b)""")
code("""ml = pd.read_csv(DATA + "multilayer.csv")
fig, axs = plt.subplots(1, 2, figsize=(9, 3.3))
for (run, be), q in ml.groupby(["run", "be"]):
    m = "o-" if run == "pillar" else "s--"
    axs[0].errorbar(100 * q.fi, q.mw, yerr=q.mw_se, fmt=m, capsize=2, label=f"{run}, {be} nm")
    if be == 100:
        axs[1].plot(100 * q.fi, q.vth_set, m, color="C0", label=f"{run} SET")
        axs[1].plot(100 * q.fi, q.vth_reset, m, color="C3", label=f"{run} RESET")
p13 = paper[paper.case == "multilayer_100nm"]
for qty, ax, c in [("mw_V", axs[0], "k"), ("vth_set_V", axs[1], "C0"), ("vth_reset_V", axs[1], "C3")]:
    r = p13[p13.quantity == qty]
    ax.plot(100 * r.fi, r.value, "*", color=c, ms=12, mec="k", label=f"TED Fig. 13(b) {qty[:-2]}")
axs[0].set_ylabel("MW (V)"); axs[1].set_ylabel("V$_{th}$ (V), 100 nm")
for ax in axs: ax.set_xlabel("interface Te-Te share (%), bulk 20 %"); ax.legend(fontsize=6, frameon=False)
fig.tight_layout()""")
md("""* MW rises with the interface Te-Te share as in the paper (70 %: 1.30 V vs 1.3 V in the paper, pillar 100 nm).
* The paper's MW comes from SET falling (2.9 → 2.0 V); in the model SET stays at 2.5 V and RESET rises instead. Giving
  each layer its own DFT bond strengths (`tri_layer_dft`, notebook 05) does not change this.""")
md("""## 4. 10 nm multilayer device (TED Fig. 14b)""")
code("""c10 = pd.read_csv(DATA + "case_10nm_80_20.csv").iloc[0]
pd.DataFrame({
    "model (32 devices)": [c10.set_mean, c10.set_sd_per_device, c10.reset_mean, c10.reset_sd_per_device, c10.mw, c10.rwm_per_device_mean],
    "TED Fig. 14(b)": [c10.paper_set_mean, c10.paper_set_sd, c10.paper_reset_mean, c10.paper_reset_sd, c10.paper_mw, c10.paper_rwm],
}, index=["Vth,SET (V)", "SET σ per device (V)", "Vth,RESET (V)", "RESET σ per device (V)", "MW (V)", "RWM per device (V)"]).round(3)""")
md("""* MW and RWM agree with the paper (4.37 vs 4.34 V, 2.79 vs 2.83 V). These two values were used to choose the
  interface quench ratio R_int = 0.9 (v1.5.0), so their agreement is a calibration, not a prediction.
* V$_{th,SET}$ and V$_{th,RESET}$ are both about 0.27 V higher than in the paper; the RWM shrinks by about 0.2 V each time
  the number of cycles counted doubles (270 here, 500 in the paper).""")
md("""## 5. Run it yourself: 10 nm, interface 80 % / bulk 20 %""")
code("""from sidp import tri_layer
cfg = reference_config(11.0)
cfg.device.layers = tri_layer(0.8, 0.2)       # 3 nm Te-rich interfaces, 24 nm In-rich bulk
cfg.device.width_cells = 10
r = ex.som_cycles(cfg, 200, seed=1)
s, rs = r.vth_set[20:], r.vth_reset[20:]
print(f"SET {np.mean(s):.2f} V (σ {1000*np.std(s):.0f} mV), RESET {np.mean(rs):.2f} V (σ {1000*np.std(rs):.0f} mV)")
print(f"MW {np.median(rs) - np.median(s):.2f} V, RWM {rs.min() - s.max():.2f} V")
fig, ax = plt.subplots(figsize=(6, 3))
sp.plot_vth_cdf({"SET": s, "RESET": rs}, ax=ax); ax.set_title("10 nm, interface 80 % / bulk 20 %")""")

# --------------------------------------------------------------------------- 04
md, code = book("04", "04_animations.ipynb")
md("""# 04 Animations: defect map, activation probability and conduction path

Three maps carry the SIDP mechanism. The animation shows them on the same cycle:

1. **defect map**: the zero-field barrier E$_a$ = |ICOHP| of every site (Te-Te weak, In-Te strong). Bonds broken during
   switching that do not quench re-form with a new barrier, so the map changes from cycle to cycle. Red: quenched
   Te$_2^{2-}$ defects.
2. **activation probability** P of the positive read at its V$_{th}$ (log scale; P > 0.5 is active). Quenched seeds have
   P = 1 (cyan); green is the read path.
3. **write event**: active In-Te and Te-Te sites, the percolation path (black) and the defects it quenches (purple).

The bottom panel is the read V$_{th}$: low after a SET (+) write, high after a RESET (-) write. GIFs are written to
`figures/`.""")
code(SETUP + """
from IPython.display import Image, display
from pathlib import Path
Path("figures").mkdir(exist_ok=True)""")
md("""## 1. Pillar, In 11 %, 30 cycles""")
code("""dev = SIDPDevice(reference_config(11.0), seed=3)
snaps = sp.record_cycles(dev, 30)              # forms the device, then alternates SET (+) / RESET (-)
anim = sp.animate_cycle_panels(dev, snapshots=snaps)
sp.save_animation(anim, "figures/cycles_pillar_In11.gif", fps=2)
display(Image("figures/cycles_pillar_In11.gif"))""")
md("""## 2. Mushroom, In 11 %, 30 cycles (bottom contact 100 nm, centre of the film shown)""")
code("""dev = SIDPDevice(reference_config(11.0, "mushroom"), seed=11580)   # representative device of the 3,000
snaps = sp.record_cycles(dev, 30)
anim = sp.animate_cycle_panels(dev, snapshots=snaps, x_range_nm=(125, 375))
sp.save_animation(anim, "figures/cycles_mushroom_In11.gif", fps=2)
display(Image("figures/cycles_mushroom_In11.gif"))""")
md("""## 3. Pure Te vs In 21 % (pillar)

Te-rich films re-bond often (floppy network), In-rich films rarely (rigid): the defect map of pure Te changes much
more from cycle to cycle, and so does V$_{th}$. Output: [`figures/cycles_pillar_Te.gif`](figures/cycles_pillar_Te.gif),
[`figures/cycles_pillar_In21.gif`](figures/cycles_pillar_In21.gif).""")
code("""for In, name in [(0.0, "Te"), (21.0, "In21")]:
    dev = SIDPDevice(reference_config(In), seed=3)
    anim = sp.animate_cycle_panels(dev, snapshots=sp.record_cycles(dev, 20))
    sp.save_animation(anim, f"figures/cycles_pillar_{name}.gif", fps=2)
print("saved figures/cycles_pillar_Te.gif")  # open it, or display(Image("figures/cycles_pillar_Te.gif"))""")
md("""## 4. One voltage ramp: activation probability as the bias rises

During one ramp the field lowers the barriers until active sites connect TE and BE (V$_{th}$). Output:
[`figures/ramp_probability_In11.gif`](figures/ramp_probability_In11.gif).""")
code("""dev = SIDPDevice(reference_config(11.0), seed=3); dev.form(); dev.write(+1)
sp.save_animation(sp.animate_probability_ramp(dev, +1), "figures/ramp_probability_In11.gif")
print("saved figures/ramp_probability_In11.gif")  # open it, or display(Image("figures/ramp_probability_In11.gif"))""")

# --------------------------------------------------------------------------- 05
md, code = book("05", "05_your_own_material.ipynb")
md("""# 05 Your own composition or DFT values

All composition dependence of the model comes from DFT (see `docs/DFT_INPUTS.md` and `docs/DETAILS.md`, section 4):

| DFT input | field | used for |
|---|---|---|
| Te-Te share of the bonds (species counts × mean coordination numbers) | `te_te_fraction` | which sites are weak (Te-Te) or strong (In-Te) |
| mean \\|ICOHP\\| of Te-Te and In-Te | `icohp_TeTe_eV`, `icohp_InTe_eV` | activation barrier of each site |
| electron charging energy ΔE | `dE_electron_eV` | how many activated Te-Te defects stay quenched (relative to the composition with the smallest ΔE) |

This notebook adds a composition, runs it next to In 11 %, and shows the per-layer option for stacks.""")
code(SETUP + """
from sidp.compositions import DFT_DATA, CompositionData, composition_config, te_te_fraction_estimate
pd.DataFrame([vars(d) for d in DFT_DATA.values()])""")
md("""## 1. Add a composition

Put your DFT values into a `CompositionData` entry. The Te-Te share can come from your structure statistics or from
`te_te_fraction_estimate` (species counts with mean CN In 4, Te 2.5). The values below are an illustration (In 9 %
interpolated), not a DFT result.

The charging energy enters only relative to the smallest ΔE of the table: an entry with a smaller ΔE than all others
becomes the new reference and changes the quench factor of every composition.

The runs in this notebook are short (120 cycles): their MW is higher than the steady value of the tables in notebook 01
(the MW settles after ~100 cycles). Compare them with each other.""")
code("""f9 = te_te_fraction_estimate(0.09)
DFT_DATA[9.0] = CompositionData(in_percent=9.0, te_te_fraction=round(f9, 3),
                                icohp_InTe_eV=3.02, icohp_TeTe_eV=1.82,
                                dE_electron_eV=10.47, dE_hole_eV=10.55)
print(f"Te-Te share {f9:.3f}")
cfg9 = reference_config(9.0)          # pillar defaults + the DFT values of In 9 %
cfg9.material.bond_energy""")
code("""rows = []
for In in [6.3, 9.0, 11.0]:
    for seed in range(1, 5):
        r = ex.som_cycles(reference_config(In), 120, seed=seed)
        s, rs = r.vth_set[20:], r.vth_reset[20:]
        rows.append(dict(In=In, vth_set=np.median(s), mw=np.median(rs) - np.median(s), cv_pct=100 * s.std() / s.mean()))
pd.DataFrame(rows).groupby("In").mean().round(3)""")
md("""## 2. Change one DFT input and see what moves

Here the Te-Te |ICOHP| of In 11 % is lowered by 0.1 eV: V$_{th}$ falls, because the weakest connected path sets it.""")
code("""base = composition_config(11.0)
weak = composition_config(11.0)
weak.material.bond_energy["Te-Te"].mean_eV -= 0.1
for name, c in [("In 11 %", base), ("Te-Te |ICOHP| - 0.1 eV", weak)]:
    r = ex.som_cycles(c, 120, seed=1)
    print(f"{name:24s} Vth,SET {np.median(r.vth_set[20:]):.2f} V,  MW {np.median(r.vth_reset[20:]) - np.median(r.vth_set[20:]):.2f} V")""")
md("""## 3. Stacks: per-layer DFT bond strengths (option)

`tri_layer` gives a stack with its own Te-Te share per layer, all with the film's bond strengths. `tri_layer_dft`
also gives every layer the DFT |ICOHP| of its own Te-Te share (interpolated between the DFT compositions, clamped at
the ends). It is off by default: it does not change the multilayer results much.""")
code("""from sidp import tri_layer
from sidp.compositions import tri_layer_dft, bond_energy_for_te_te
print("interface 80 %:", bond_energy_for_te_te(0.8))
print("bulk 20 %:     ", bond_energy_for_te_te(0.2))
for name, layers in [("same |ICOHP| in all layers", tri_layer(0.7, 0.2)), ("per-layer DFT |ICOHP|", tri_layer_dft(0.7, 0.2))]:
    c = reference_config(11.0); c.device.layers = layers
    r = ex.som_cycles(c, 120, seed=1)
    s, rs = r.vth_set[20:], r.vth_reset[20:]
    print(f"{name:28s} SET {np.median(s):.2f} V, RESET {np.median(rs):.2f} V, MW {np.median(rs) - np.median(s):.2f} V")""")
md("""## 4. Save and reuse a configuration""")
code("""from pathlib import Path
from sidp import save_config, load_config
Path("figures").mkdir(exist_ok=True)
save_config(cfg9, "figures/my_In9.yaml")
print(load_config("figures/my_In9.yaml").name)
# command line:  sidp som figures/my_In9.yaml --cycles 200 --devices 4 --figures --out results/In9""")


def main(keys):
    for key in keys or sorted(BOOKS):
        name, cells = BOOKS[key]
        nb = nbf.v4.new_notebook()
        nb.cells = cells
        nb.metadata["kernelspec"] = {"name": "python3", "display_name": "Python 3", "language": "python"}
        print("executing", name, flush=True)
        NotebookClient(nb, timeout=1800, kernel_name="python3", resources={"metadata": {"path": str(EX)}}).execute()
        nbf.write(nb, EX / name)


if __name__ == "__main__":
    main(sys.argv[1:])
