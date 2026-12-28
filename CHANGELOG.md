# Changelog

## 1.5.0 (2026-12-23)

Pillar reference: `quench.R_interface_TeTe` 0.8 -> 0.9. Chosen among 0.8, 0.9
and 1.0 (32 devices each, paired seeds) by the distance to the paper's
multilayer MW at 70 % and the 10 nm MW and RWM (TED Figs. 13b, 14b).
* 10 nm, interface 80 %/bulk 20 %: MW 3.86 -> 4.37 V, RWM 2.10 -> 2.79 V
  (TED Fig. 14b simulation: 4.34, 2.83 V); SET/RESET 2.71/7.05 V
  (2.44/6.78 V). These values were used to choose R_int.
* Multilayer 100 nm, interface 70 %: MW 1.30 V (TED Fig. 13b: 1.3 V).
* Composition results unchanged within the noise (MW 6.3/11/14.7/21 %:
  0.65/0.81/0.74/0.33 V, 32 devices, new seeds); C2C order kept.
* Example data, notebooks and docs regenerated.
* Fix (2026-12-28): `sidp-sweep` runs on Windows (it stopped with "cannot find
  context for 'fork'") and prints a "still working" line every 30 s while it
  has nothing else to report. Results are unchanged.

## 1.4.0 (2026-12-23)

Pillar reference (chosen by a 9,960-run design study):
* `quench.R_interface_TeTe` 0.5 -> 0.8, `quench.sigma_interface_nm` 5 -> 8 nm,
  `quench.R_bulk_TeTe` 0.1 -> 0.05, retention `E0` 0.2 -> 0.3 eV
  (`composition_config`). Eq. 4 normalisation, screening length 6 nm and
  sigma_bulk 3 nm unchanged. Presets in `configs/` regenerated.
* Result (32 devices, In 6.3/11/14.7/21 %): MW 0.58/0.77/0.68/0.31 V
  (expt 0.60/0.82/0.59/0.09); multilayer 100 nm, interface Te-Te 70 %:
  MW 1.24 V (TED Fig. 13b: 1.3 V); 10 nm, interface 80 %/bulk 20 %:
  SET/RESET 2.70/6.55 V, MW 3.86 V, RWM 2.10 V (TED Fig. 14b simulation:
  2.44/6.78, 4.34, 2.83 V).
* Known limits: SET Vth does not fall with the interface Te-Te share
  (RESET rises instead); C2C grows with electrode width only at 11 %;
  21-26 % MW too large and Vth,SET saturates near 2.5 V; Te and 6.3 %
  SET sigma/mu too small.

Mushroom reference (`configs/mushroom_reference.yaml`, film 500 nm, bottom
contact 100 nm): R_int 0.25, sigma_int 8, E0 0.3, R_bulk 0.1; 3,000-device
seed ensemble in `docs/MUSHROOM_REFERENCE.md`.

New options (defaults unchanged)
* `device.be_width_cells` (mushroom geometry), `quench.normalize_bulk`,
  `SIDPDevice(switch_seed=)`.
* `Layer.bond_energy` + `compositions.tri_layer_dft`: per-layer DFT ICOHP
  means interpolated by the layer's Te-Te share. Tested as the cause of the
  missing SET drop: it does not lower SET (+0.04 V), so it stays off.

Examples and tools
* `examples/01-05` notebooks: paper quantities by composition, C2C / D2D
  variability, electrode size / thickness / multilayer, animations, your own
  composition or DFT values; precomputed ensembles in `examples/data/`
  (regenerate with `tools/make_examples.py`).
* `compositions.reference_config(In, "pillar" | "mushroom")`.
* `plotting.animate_cycle_panels`: defect map, read activation-probability
  map and write path on the same cycle, with the read V_th trace.

Licence: PolyForm Noncommercial 1.0.0, Copyright (c) 2026 Dongmin Kim.

## 1.3.0 (2026-12-21)

Memory-window contrast:
* `quench.R_interface_TeTe` 1.0 -> 0.5: interface quenching no longer saturates
  at P = 1 near the path, so the DFT retention factor sets the composition
  contrast again (before, it only narrowed the saturated zone).
* retention `E0` 0.15 -> 0.2 eV (`composition_config`), screening length
  4 -> 6 nm. Interface depth stays 3 nm (depletion layer "a few nm",
  Sung et al., Adv. Sci. 2024); sigma_int stays 5 nm (8 nm raises MW but
  breaks the RESET C2C order).
* Result (16 dev x 300 cyc, Te/6.3/11/14.7/21/26 %): MW -/0.31/0.50/0.40/0.16/0.08 V;
  C2C sigma/mu SET 11.1/8.5/6.0/3.9/2.2/1.1 %, RESET 11.0/9.3/7.1/5.5/3.4/1.9 %.

## 1.2.1 (2026-12-21)

* `quench.rebond_InTe_memory` default 0.97 -> 0.995. Sweeps (32-64
  devices x 300-1,000 cycles) showed In 11 % more variable than 6.3 % at 0.97;
  0.995 keeps C2C Te > 6.3 > 11 > 14.7 > 21 % up to 1,000 cycles
  (0.203 / 0.176 / 0.140 / 0.102 / 0.058 V with sigma_int 8 nm).
  The interface-width change (sigma 5 -> 8 nm) is not adopted yet.

## 1.2.0 (2026-12-20)

New defaults (approved direction: variability decreases monotonically with In)
* `activation.neighbor_mode="energy"`, `neighbor_eps_eV=0.3`, `neighbor_range=2`
  (seed_eps_eV stays 0.05: stronger seeds re-raise In 11 % variability).
* `quench.rebond_rigidity=True`, `quench.rebond_InTe_memory=0.97`.
* Result (4 dev x 100 cyc): Vth,SET 1.73/1.90/2.12/2.32/2.41 V, C2C
  0.17/0.14/0.11/0.08/0.04 V, MW 0.47/0.55/0.54/0.25 V (Te/6.3/11/14.7/21 %).
* `sidp-sweep`: resumable parallel parameter sweeps.

Options
* `activation.neighbor_mode="energy"`: distance-decaying barrier lowering
  eps*exp(-r/xi) from every active neighbour, iterated to a self-consistent
  active set (`neighbor_eps_eV`, `neighbor_xi_nm`, `neighbor_max_iter`).
* `activation.seed_eps_eV`: separate (stronger) coupling for charged quenched seeds.
* `quench.rebond_InTe` (default True): activated In-Te sites are also resampled.
* `quench.rebond_rigidity`: rebonding probability scaled by the local
  Phillips-Thorpe floppy fraction f = max(0, 2 - 5<r>/6), <r> = 2 + 2x;
  `quench.rigidity_InTe_weight` scales it for In-Te sites.
* `quench.rebond_InTe_memory` (rho): a re-formed In-Te barrier takes an AR(1)
  step (keeps rho of its deviation from the mean; distribution conserved).
  rho >= 0.97 restores the monotonic decrease of C2C variability with In.

## 1.1.0 (2026-12-20)

Model
* Te-Te connectivity rule for quench retention (`quench.te_cluster_threshold`,
  default 0.5 over a 3x3 neighbourhood): fixes the MW overestimate at In 21 %.
* Screening length 4 nm (was 3 nm).
* In 26 % as an extrapolated composition (`DFT_DATA[26.0]`, `extrapolated=True`);
  `te_te_fraction_estimate()` for the bond-counting estimate.
* Te-Te rebonding modes `resample` (default, unchanged), `swap` and `hot_zone`;
  optional correlated offset `rebond_offset_std_eV`.
* Optional 3D films (`device.depth_cells`).

Tools
* `animate_ramp`, `animate_cycles`, `record_cycles`, `save_animation` (GIF/MP4).
* CLI: `--devices`, `--figures` (`--save-maps`), `--animate`; per-device CSV output.
* `studies/run_studies.py` (composition, convergence, thickness, electrode size,
  design, ablation, rebond drift, 3D) and a simulation report (not part of the public release).
* `tools/make_configs.py`, `tools/make_notebook.py`; notebook animation section.
* GitHub Actions CI (pytest on Python 3.10 and 3.12, CLI and studies smoke tests).
* Docstrings for the public API; 27 tests.

## 1.0.0 (2026-12-20)

First clean release of the SIDP model (MW / RWM and V_th variability).
