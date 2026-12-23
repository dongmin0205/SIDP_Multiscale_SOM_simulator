# SIDP Multiscale SOM simulator

**DFT-informed Stochastically Induced Defect Percolation (SIDP) model for
ovonic-threshold-switching (OTS) selector-only memory (SOM).**

This package simulates threshold switching, cycle-to-cycle and device-to-device
V<sub>th</sub> variability and the polarity-dependent memory window (MW) and read
window margin (RWM) of chalcogenide SOM devices. It projects atomic-scale bond
statistics from density functional theory (DFT) onto a device-scale defect
network and follows field-driven defect activation, percolation and defect
quenching from cycle to cycle. The reference material is amorphous
In<sub>x</sub>Te<sub>1-x</sub> (pure Te and In 6.3-26 %).

**Author:** Dongmin Kim, Department of Materials Science and Engineering, POSTECH, Republic of Korea
(Prof. Hyunsang Hwang's group). If you use the simulator, please cite the papers below (see `CITATION.cff`).

> D. Kim, Y. Seo, O. Kwon, Y. Park, T. H. Lee, H. Hwang, "Revealing Switching Mechanisms and Design Strategies for
> Selector-Only Memory Devices through Integrated DFT-Stochastic Modeling," *IEDM* 2025,
> [doi:10.1109/IEDM50572.2025.11353566](https://doi.org/10.1109/IEDM50572.2025.11353566).
>
> D. Kim, Y. Seo, O. Kwon, Y. Park, T. Lee, H. Hwang, "DFT-Informed Multiscale Modeling of Switching Mechanisms and
> Design Strategies for Selector-Only Memory Devices," *IEEE Trans. Electron Devices* 73(5), 3124-3131, 2026,
> [doi:10.1109/TED.2026.3679850](https://doi.org/10.1109/TED.2026.3679850).

Start with [`docs/OVERVIEW.md`](docs/OVERVIEW.md) (one page); [`docs/DETAILS.md`](docs/DETAILS.md) has the full
comparison with the papers, the model inputs and the known limits.

---

## Quick start

```bash
git clone https://github.com/dongmin0205/SIDP_Multiscale_SOM_simulator.git
cd SIDP_Multiscale_SOM_simulator
pip install -e ".[dev]"
pytest                                   # about 10 s
jupyter lab notebooks/quickstart.ipynb   # first run, about a minute
```

Python:

```python
from sidp import SIDPDevice, tri_layer
from sidp.compositions import reference_config
from sidp.experiments import som_cycles

cfg = reference_config(11.0)             # In 11 %, pillar 100 x 30 nm (package defaults)
res = som_cycles(cfg, n_cycles=200, seed=1)
print(res.summary())                     # Vth(SET/RESET), MW, RWM

cfg.device.layers = tri_layer(te_te_interface=0.8, te_te_bulk=0.2)   # multilayer
cfg.device.width_cells = 10                                          # 10 nm device
mush = reference_config(11.0, "mushroom")  # 500 nm film, 100 nm bottom contact
```

Command line:

```bash
sidp som configs/compositions/In11.yaml --cycles 300 --devices 4 --figures --animate --out results/In11
sidp switching configs/single_layer.yaml --cycles 500 --seed 1 --out results/c2c
```

| option | output |
|---|---|
| (always) | `config_used.yaml`, `vth_set_reset.csv` or `vth.csv` (per device and cycle), `summary.json` |
| `--figures` | `defect_grid.png`, `bond_strength.png`, `switching_state.png`, `band_bending.png`, `vth_cdf.png` / `vth_trace.png` |
| `--animate` | `ramp.gif`, `prob_ramp.gif`, `cycles.gif`, `prob_cycles.gif` |

A simulation is fully determined by one configuration (YAML/JSON) and one integer seed.

## Examples

| notebook | content |
|---|---|
| [`notebooks/quickstart.ipynb`](notebooks/quickstart.ipynb) | first run: defect map, one switching event, SET/RESET, MW, a multilayer, animations |
| [`examples/01_paper_quantities.ipynb`](examples/01_paper_quantities.ipynb) | V<sub>th</sub>, MW, RWM and SET σ/μ by composition next to the measurement (pillar and mushroom) |
| [`examples/02_variability_c2c_d2d.ipynb`](examples/02_variability_c2c_d2d.ipynb) | cycle-to-cycle and device-to-device variability |
| [`examples/03_scaling_and_multilayer.ipynb`](examples/03_scaling_and_multilayer.ipynb) | electrode size, film thickness, multilayer stack and the 10 nm device vs the paper |
| [`examples/04_animations.ipynb`](examples/04_animations.ipynb) | defect map, activation-probability map and conduction path, cycle by cycle |
| [`examples/05_your_own_material.ipynb`](examples/05_your_own_material.ipynb) | adding a composition or your own DFT values |

The notebooks load precomputed ensembles from `examples/data/` (up to 3,000 devices per composition) and run a small
ensemble live. Regenerate them with `python tools/make_examples.py`.

<p align="center"><img src="examples/figures/cycles_pillar_In11.gif" width="640" alt="defect map, activation probability and conduction path over SET/RESET cycles"></p>

## DFT inputs

Everything that distinguishes one composition from another comes from DFT: the Te-Te share of the bonds (species counts
and mean coordination numbers), the mean |ICOHP| of Te-Te and In-Te bonds, and the electron charging energy. Section 4
of [`docs/DETAILS.md`](docs/DETAILS.md) explains why each value is taken from DFT and where it is used;
[`docs/DFT_INPUTS.md`](docs/DFT_INPUTS.md) gives the numbers and what remains to be extracted (permittivity per
composition, width of the |ICOHP| distribution).

## Model in one page

| Step | Physics | Code |
|---|---|---|
| 1. DFT statistics | Te-Te / In-Te bond fractions and bond-resolved \|ICOHP\| distributions from 300-atom AIMD models | `config.MaterialConfig`, `config.Layer` |
| 2. Device projection | 2D cross-section discretised into cells of one **localization length** *a* (1 nm). Each cell is one defect site; bond type sampled independently with the DFT fractions (layer by layer); barrier E<sub>a</sub> = \|ICOHP\| drawn from that bond type's Gaussian | `grid.build_defect_grid` |
| 3. Single-defect activation (Eq. 1-2) | r = ν<sub>0</sub> exp[-(E<sub>a</sub> - Δφ(E))/kT], P = 1 - exp(-r Δt). Δφ = γ qE·Δz/2 (trap-assisted Poole-Frenkel, Δz = *a*) or γ√(qE/πε) (standard PF, option) | `physics.activation_probability` |
| 4. Neighbour assistance | default (1.2): every active neighbour lowers Ea by ε·exp(−r/ξ) (ε 0.3 eV, r ≤ 2), iterated to self-consistency; legacy Eq. 3 P ← min(P·exp(β·n), 1) with `neighbor_mode: count` | `physics.neighbour_assisted_energy` |
| 5. Threshold switching | A site is active when P > 0.5. V<sub>th</sub> = first ramp voltage at which active sites connect TE and BE (4-connected percolation) | `percolation`, `device.SIDPDevice.ramp` |
| 6. Quenching (Eq. 4) | After the event, activated **Te-Te** sites persist as Te<sup>2-</sup> dimers with P<sub>Q</sub> = R·w(d)/⟨w⟩ · g(f<sub>loc</sub>), w = exp(-d²/2σ²), d = distance to the path; g suppresses quenching where the local Te-Te share f<sub>loc</sub> is below the connectivity threshold (0.5). Interface Te-Te quench only at the write-side electrode. In-Te recovers. Broken, non-quenched Te-Te re-forms with a new E<sub>a</sub> (rebonding) | `quench.select_quenched`, `grid.rebond` |
| 7. Memory (Eq. 5) | Quenched sites start the next ramp active (seed effect). Their charge (-2q each) bends the bands; the screened 1D Poisson equation gives the potential, and the built-in-potential shift ΔV<sub>bi</sub> at the carrier-injecting electrode (cathode) is subtracted from the read bias | `physics.charge_potential`, `device.built_in_shift` |
| 8. SOM protocol | write(±) → quench → positive read → V<sub>th</sub>. Same-polarity write = SET (low V<sub>th</sub>), opposite = RESET (high V<sub>th</sub>). MW = median(V<sub>RESET</sub>) - median(V<sub>SET</sub>), RWM = min(V<sub>RESET</sub>) - max(V<sub>SET</sub>) | `experiments.som_cycles` |

See [`docs/MODEL.md`](docs/MODEL.md) for equations, assumptions, parameter
provenance (DFT value vs. calibration) and known limitations.

---

## Repository layout

```
src/sidp/
  config.py        all parameters (dataclasses <-> YAML/JSON)
  constants.py     physical constants, bond-type codes
  grid.py          DFT statistics -> device defect grid, rebonding
  physics.py       field profile / Poisson, activation, neighbour assistance
  percolation.py   spanning-cluster test and shortest TE-BE path
  quench.py        quenched-defect selection
  device.py        SIDPDevice: state, ramp, form / write / read
  experiments.py   switching, SOM cycling, MW / RWM, composition sweeps
  compositions.py  DFT data per composition, reference configurations
  plotting.py      figures and animations
  sweep.py, cli.py `sidp-sweep` and `sidp` commands
configs/           pillar presets (package defaults) and the mushroom reference
notebooks/         quickstart.ipynb
examples/          example notebooks 01-05, data/ (precomputed results), figures/
studies/           calibration score and seed-ensemble scripts
tests/             unit and physics sanity tests
docs/              OVERVIEW, DETAILS, MODEL, DFT_INPUTS, MUSHROOM_REFERENCE
tools/             regenerate configs and notebooks
```

## Performance

A 100 x 30 device takes about 5-10 ms per voltage ramp (vectorised activation and a bisection search over the ramp, which
is exact because activation is monotonic in V); a SOM cycle with quenching takes about 0.1 s, and the 500 nm mushroom
film about 0.3 s.

## Acknowledgment

The research underlying this software was supported by the National Research Foundation of Korea (NRF) under Grant
2018R1A3B1052693 and the National R&D Program through the NRF funded by the Ministry of Science and ICT
(RS-2024-00405960).

## License

PolyForm Noncommercial License 1.0.0 (see `LICENSE`). Research, teaching and other noncommercial use is free;
commercial use needs the author's permission. Copyright (c) 2026 Dongmin Kim.
