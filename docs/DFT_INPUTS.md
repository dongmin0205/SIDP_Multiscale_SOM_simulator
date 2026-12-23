# DFT inputs: what the model uses and what still has to be extracted

This page lists every quantity that should come from DFT for each
In<sub>x</sub>Te<sub>1-x</sub> composition. For each one it says what the
code uses today and what is still an estimate. Anyone who adds a composition
or a new material system should supply the quantities in section 1. They
should also replace the estimates in section 2 when they can.

For a short explanation of *why* each DFT value is used and *where* it enters the model, see section 4 of
[`DETAILS.md`](DETAILS.md). This page gives the numbers and what is still missing.

The table lives in `src/sidp/compositions.py` (`DFT_DATA`). The material
defaults live in `src/sidp/config.py` (`MaterialConfig`).

## 1. Quantities taken from DFT today

| quantity | used for | where | status |
|---|---|---|---|
| mean \|ICOHP\| of Te-Te and In-Te bonds | activation barrier Ea = \|ICOHP\| of each site | `DFT_DATA[x].icohp_TeTe_eV`, `.icohp_InTe_eV` | per composition (6.3 / 11 / 14.7 / 21 %), 300-atom AIMD models |
| electron (and hole) charging energy ΔE = \|E_neutral − E_injected\| | retention of the quenched Te2- (smaller ΔE gives more retention); trap-depth shift in the `trap` retention model | `DFT_DATA[x].dE_electron_eV`, `.dE_hole_eV` | per composition, read from the DFT summary plot (± 0.01 eV) |

**Charging energy, details.** Source: IEDM 2025, Fig. 9 (total energy of the DFT-calculated system upon electron and
hole injection vs In concentration). ΔE = E(electron injected) − E(neutral), about 10.4-10.6 eV; the code values
(± 0.01 eV) come from the underlying data. The number of injected electrons and any charged-cell correction are not
specified here. The hole values are not used by default and have not been verified against the figure.
Only the differences between compositions enter the model, not the absolute value. That a smaller ΔE leaves more quenched
defects is **a model assumption**, not a DFT result. The model treats the quenched defect as Te<sub>2</sub><sup>2-</sup>
(charge z = 2).
| species counts and mean coordination numbers (In-In < 2 %) | Te-Te bond share, via bond-end counting (section 2.2) | `DFT_DATA[x].te_te_fraction` | per composition, from the AIMD models; code values computed with CN_Te 2.5, CN_In 4 |
| relative permittivity ε<sub>r</sub> | Poisson / band bending of the interface charge, screening | `MaterialConfig.epsilon_r` = 14.5 | **computed for one composition and used for all** (see 2.1) |

## 2. Estimates that should be replaced by DFT values

### 2.1 Permittivity per composition (priority)

ε<sub>r</sub> is fixed at 14.5 for every composition. That value was
computed for a single composition. It can differ between compositions:
* In-Te bonds are more ionic than Te-Te bonds.
* The electronic part of the permittivity scales roughly with the inverse
  square of the band gap.

The permittivity sets how far the band bending of the interface Te2-
charge reaches (the space-charge width). That width controls the size of
the memory window. An ab-initio screening study of Ge-As-Se and Ge-Sb-Se
SOM materials found that the space-charge width correlates strongly with
the measured ΔV<sub>th</sub> across 28 compositions. That study computed
the width from the charged-defect distribution and the DFPT permittivity.

* **To extract:** ε<sub>r</sub> (electronic + ionic, DFPT) for every
  composition, ideally averaged over several amorphous models.
* **Code change needed:** add `epsilon_r` to `CompositionData` and set it in
  `composition_config`. `MaterialConfig.epsilon_r` is already used
  everywhere downstream.

### 2.2 Bond statistics

* **Te-Te share** of (Te-Te + In-Te) bonds: **computed from DFT structure statistics** (no longer a free estimate).
  From the AIMD models (TED 2026, Sec. II-C and Fig. 2): about 300 atoms per model (In about 19 / 33 / 44 / 63 atoms at
  6.3 / 11 / 14.7 / 21.1 %), the coordination-number distributions of Te and In (Fig. 2(b)), and In-In bonds below 2 %
  (neglected). Counting bond ends, every In bond goes to Te and the remaining Te bond ends pair up:

  share(Te-Te) = (N_Te CN_Te - N_In CN_In) / (N_Te CN_Te + N_In CN_In)

  | In (%) | 6.3 | 11 | 14.7 | 21.1 |
  |---|---|---|---|---|
  | mean CN of Te, Fig. 2(b) | 2.7 | 2.5 | 2.5 | 2.5 |
  | mean CN of In, Fig. 2(b) | 4.4 | 4.3 | 4.2 | 4.2 |
  | Te-Te share from these mean CN (%) | 80 | 65 | 55 | 39 |
  | Te-Te share in the code, CN_Te 2.5 / CN_In 4 (%) | 81 | 67 | 57 | 40 |
  | TED Fig. 3(a) (%) | 76 | 60 | 49 | 31 |

  * The code values agree with the mean-CN calculation within 2 points and are kept, because the calibration and the
    seed sweep use them.
  * TED Fig. 3(a) uses integer coordination numbers (Te 2, In 4) in the same formula, which gives somewhat lower
    shares. The simulator uses the mean coordination numbers; the trend is the same.
  * The CN means above are taken from the histograms of Fig. 2(b).
  * Statistics: 6.3 % has only about 19 In atoms per model, so several models should be averaged.
  * **To extract:** the mean CN per element and composition directly from the AIMD models (same cutoff as the ICOHP
    analysis), or the bond counts themselves.
* **Pure Te (In 0 %).** No DFT model. The code uses the In 6.3 % ICOHP means and charging energies with a Te-Te share of 1
  (`sweep.make_config`, In 0). This is one reason why Te has a larger MW than 6.3 %.
  * **To extract:** an a-Te model with its Te-Te |ICOHP| distribution and charging energies.
* **Width of the \|ICOHP\| distribution.** The standard deviation is
  assumed to be 0.4 eV for every bond type and composition. The available
  numbers are standard errors pooled over several models.
  * **To extract:** the per-bond \|ICOHP\| distribution (standard deviation,
    or the full histogram) for each bond type and composition.
* **Coordination numbers in the rigidity rule.** The Phillips-Thorpe rule, ⟨r⟩ = 2 + 2x, assumes In 4-fold and Te
  2-fold. With the DFT means above (Te about 2.5, In about 4.2-4.4) the network becomes rigid at lower In.

### 2.3 Charged defects and trap depths

* **Trap depth of the field-created charged Te2- state.** This is
  relevant to the `quench.retention_model: trap` option. It uses a
  literature mean of 0.57 eV (a-GeTe/GST). Non-volatile retention needs
  ≥ 1.2–1.5 eV, i.e. a structurally relaxed state (trap-depth
  retention model, an option not part of this release).
  * **To extract:** the energy of the relaxed charged dimer relative to the
    neutral configuration, and the barrier to its relaxation.
* **Density of charged defects after first firing.** Together with
  ε<sub>r</sub>, it would give the space-charge (interface) width from
  first principles. It would replace the fixed 3 nm (`quench.interface_cells`;
  the depletion layer is reported to be "a few nanometers", Sung et al.,
  Adv. Sci. 2024).

### 2.4 Extrapolated composition

In 26 % has no DFT model. Its ICOHP and charging energies are copied from
In 21 %, and its Te-Te share comes from bond counting
(`DFT_DATA[26.0].extrapolated = True`).
