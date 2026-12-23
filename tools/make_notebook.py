"""Regenerate and execute notebooks/quickstart.ipynb.

    python tools/make_notebook.py
"""
from pathlib import Path

import nbformat as nbf
from nbclient import NotebookClient

ROOT = Path(__file__).resolve().parents[1]
nb = nbf.v4.new_notebook()
C = []
md = lambda s: C.append(nbf.v4.new_markdown_cell(s))
code = lambda s: C.append(nbf.v4.new_code_cell(s))
md("""# SIDP quick start

This notebook runs the DFT-informed **Stochastically Induced Defect Percolation (SIDP)** model end to end:

1. build a device-scale defect grid from DFT bond statistics,
2. look inside one threshold-switching event,
3. cycle-to-cycle $V_{th}$ variability vs. In composition,
4. SOM operation (SET / RESET), memory window (MW) and read window margin (RWM),
5. the two design strategies: multilayer stack and device scaling,
6. band bending of the quenched charge,
7. animations of a voltage ramp and of cycle-to-cycle evolution.

Runtime: about one minute on a laptop. See `docs/MODEL.md` for the equations.""")
code("""import numpy as np
import matplotlib.pyplot as plt
import sidp
from sidp import SIDPConfig, SIDPDevice, tri_layer
from sidp.compositions import composition_config, reference_config, DFT_DATA
from sidp import experiments as ex, plotting as sp

plt.rcParams.update({"figure.dpi": 110, "font.size": 9})
print("sidp", sidp.__version__)""")
md("""## 1. Configuration and defect grid

`composition_config(In%)` fills in the DFT data for that composition (|ICOHP| of Te-Te and In-Te bonds, bond fractions, charging energy). Every parameter is a plain dataclass field and can be edited or saved to YAML.""")
code("""cfg = composition_config(11.0)        # In 11 %, pillar 100 nm x 30 nm, localization length 1 nm
print(cfg.device.layers[0])
print(cfg.material.bond_energy)
print(cfg.activation)

dev = SIDPDevice(cfg, seed=1)
fig, axs = plt.subplots(1, 2, figsize=(10, 2.8))
sp.plot_defect_grid(dev.grid, ax=axs[0]); axs[0].set_title("bond type")
sp.plot_bond_strength(dev.grid, ax=axs[1]); axs[1].set_title("activation barrier Ea = |ICOHP|")
plt.tight_layout()""")
md("""## 2. Inside one switching event

`form()` ramps a pristine device until active defects percolate from TE to BE, then quenches part of the activated Te-Te bonds. A following `write(+1)` starts from those quenched seeds.""")
code("""ev_form = dev.form()
ev_set = dev.write(+1)
fig, axs = plt.subplots(2, 1, figsize=(8, 5.2))
sp.plot_switching_state(dev, ev_form, ax=axs[0]); axs[0].set_title("forming: " + axs[0].get_title())
sp.plot_switching_state(dev, ev_set, ax=axs[1]); axs[1].set_title("2nd switching: " + axs[1].get_title())
plt.tight_layout()
print(f"V_form = {ev_form.vth:.2f} V,  V_th = {ev_set.vth:.2f} V,  quenched now: {dev.quenched.sum()}")""")
md("""## 3. Cycle-to-cycle $V_{th}$ variability vs. composition

Repeated positive switching (3 devices x 50 cycles each). Weak Te-Te bonds break, quench at random positions near the path or re-form with a new barrier every cycle, so Te-rich films are both lower in $V_{th}$ and less stable.""")
code("""groups = {}
for label, In in [("Single Te", None), ("In 6.3%", 6.3), ("In 11%", 11.0), ("In 14.7%", 14.7), ("In 21%", 21.0)]:
    c = reference_config(In or 0.0)      # In 0 = pure Te: Te-Te only, Te-Te |ICOHP| of the Te-richest model
    groups[label] = np.concatenate([ex.repeated_switching(c, 50, seed=s) for s in (1, 2, 3)])
    print(f"{label:10s}  V_th = {np.median(groups[label]):.2f} V   sigma = {groups[label].std():.3f} V")
ax = sp.plot_vth_box(groups); ax.set_title("V_th,SET distribution"); plt.tight_layout()""")
md("""## 4. SOM operation: SET / RESET, MW and RWM

Each cycle: write with polarity $P$ (switching + quenching), then read with a positive ramp. $P=+1$ leaves Te$^{2-}$ at the TE (SET, low $V_{th}$); $P=-1$ leaves it at the BE, i.e. at the electron-injecting cathode during the read, which raises the built-in potential (RESET, high $V_{th}$).

Experimental MW for comparison (TED Fig. 11): 0.60, 0.82, 0.59, 0.09, -0.19 V for In 6.3, 11, 14.7, 21, 26 %. In 26 % has no DFT model; its inputs are extrapolated (see `docs/MODEL.md`).""")
code("""exp_mw = {6.3: 0.60, 11.0: 0.82, 14.7: 0.59, 21.0: 0.09, 26.0: -0.19}
rows = []
fig, axs = plt.subplots(1, 5, figsize=(14, 2.8), sharey=True)
for ax, In in zip(axs, DFT_DATA):
    r = [ex.som_cycles(composition_config(In), 30, seed=s) for s in (1, 2)]
    vs = np.concatenate([x.vth_set for x in r]); vr = np.concatenate([x.vth_reset for x in r])
    sp.plot_vth_cdf({"SET": vs, "RESET": vr}, ax=ax, colors={"SET": "tab:blue", "RESET": "tab:red"})
    mw, rwm = ex.memory_window(vs, vr), ex.read_window_margin(vs, vr)
    ax.set_title(f"In {In:g}%  MW={mw:.2f} V")
    rows.append((In, np.median(vs), np.median(vr), mw, exp_mw[In], rwm))
plt.tight_layout()
print(" In%   Vth,SET  Vth,RESET   MW(sim)  MW(exp)   RWM(sim)")
for r in rows: print("%5.1f   %6.2f   %8.2f   %7.2f  %7.2f   %8.2f" % r)""")
md("""## 5. Design strategies: multilayer and device scaling

* **Multilayer**: Te-rich interfaces (80 % Te-Te, 3 nm) for memory, In-rich bulk (20 % Te-Te) for stable switching.
* **Scaling**: a 10 nm electrode concentrates the same quenched charge on a smaller area, so each Te$^{2-}$ bends the bands more.""")
code("""base = composition_config(11.0)
cases = {"single layer, 100 nm": base}
m = SIDPConfig.from_dict(base.to_dict()); m.device.layers = tri_layer(0.8, 0.2); cases["multilayer, 100 nm"] = m
m10 = SIDPConfig.from_dict(m.to_dict()); m10.device.width_cells = 10; cases["multilayer, 10 nm"] = m10

fig, axs = plt.subplots(1, 3, figsize=(12, 2.8), sharex=True)
for ax, (name, c) in zip(axs, cases.items()):
    r = [ex.som_cycles(c, 40, seed=s) for s in (1, 2, 3)]
    vs = np.concatenate([x.vth_set for x in r]); vr = np.concatenate([x.vth_reset for x in r])
    sp.plot_vth_cdf({"SET": vs, "RESET": vr}, ax=ax, colors={"SET": "tab:blue", "RESET": "tab:red"})
    ax.set_title(f"{name}\\nMW={ex.memory_window(vs, vr):.2f} V, RWM={ex.read_window_margin(vs, vr):.2f} V")
plt.tight_layout()""")
md("""## 6. Band bending of the quenched charge

Potential of the quenched Te$^{2-}$ alone (both electrodes grounded) in the SET and RESET states of the multilayer device.""")
code("""d = SIDPDevice(cases["multilayer, 100 nm"], seed=2); d.form()
fig, ax = plt.subplots(figsize=(5, 3))
for p, name in [(+1, "after SET write"), (-1, "after RESET write")]:
    d.write(p)
    phi = d.band_bending_profile()
    ax.plot(np.arange(phi.size) + 0.5, phi, "-o", ms=3, label=f"{name}: dV_bi(cathode) = {d.built_in_shift(+1):.2f} V")
ax.set_xlabel("depth from TE (nm)"); ax.set_ylabel("potential (V)"); ax.legend(fontsize=7, frameon=False)
plt.tight_layout()""")
md("""## 7. Animations

`animate_ramp` shows how active clusters grow during one ramp until a TE-BE path forms; `animate_cycles` replays SET/RESET writes with the path, the quenched Te$^{2-}$ left behind and the read $V_{th}$. `save_animation` writes GIF (Pillow) or MP4 (ffmpeg). The same files come from the command line with `sidp som CONFIG --animate`.""")
code("""from pathlib import Path
from IPython.display import Image, display
out = Path("results"); out.mkdir(exist_ok=True)
d = SIDPDevice(composition_config(11.0), seed=1); d.form(); d.write(+1)
sp.save_animation(sp.animate_ramp(d, +1, n_frames=30), out / "ramp.gif")
sp.save_animation(sp.animate_cycles(d, n_cycles=20, pattern="alternate"), out / "cycles.gif")
display(Image(filename=str(out / "ramp.gif")))
display(Image(filename=str(out / "cycles.gif")))""")
md("""## Next steps

* Edit any field of the config (or a YAML in `configs/`) and rerun.
* `sidp som configs/multilayer_10nm.yaml --cycles 500 --figures --animate` runs the same protocol from the command line and saves maps and animations.
* `examples/` holds one notebook per topic: the paper quantities by composition (01), C2C and D2D variability (02),
  electrode size, thickness and multilayer (03), animations of the defect map, activation probability and path (04),
  and how to run your own composition or DFT values (05).
* `reference_config(In, "mushroom")` gives the mushroom cell (500 nm film, 100 nm bottom contact).
* `docs/OVERVIEW.md` summarises the model on one page; `docs/DETAILS.md` has the DFT inputs, the comparison with the papers and the known limits; `docs/MODEL.md` lists every equation.""")
nb["cells"] = C
nb["metadata"]["kernelspec"] = {"name": "python3", "display_name": "Python 3", "language": "python"}
NotebookClient(nb, timeout=900, kernel_name="python3",
               resources={"metadata": {"path": str(ROOT / "notebooks")}}).execute()
nbf.write(nb, ROOT / "notebooks" / "quickstart.ipynb")
print("written", ROOT / "notebooks" / "quickstart.ipynb")
