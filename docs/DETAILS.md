# SIDP model: results, inputs and limits in detail

Version 1.5.0. The one-page summary is [`OVERVIEW.md`](OVERVIEW.md); the equations are in [`MODEL.md`](MODEL.md).
Measured values are our own data. Figure numbers refer to the IEDM 2025 and TED 2026 papers (see the README).

## 1. What is calibrated and what is predicted

| quantity | status |
|---|---|
| MW vs In content, peak at 11 % In | calibrated at 100 nm |
| Vth,SET vs In content | calibrated (Te-14.7 %); saturates at 21-26 % (section 5) |
| C2C sigma/mu vs In content; RESET more variable than SET | order and magnitude calibrated; RESET > SET follows from the model |
| multilayer MW vs interface Te-Te share; 10 nm device | pillar: the MW at 70 % and the 10 nm MW and RWM were used to choose the reference point (R_int 0.9); the SET/RESET split is predicted |
| C2C vs bottom-electrode size | not fitted (used only to choose the quench rule, section 3) |

## 2. Results

### 2.1 Composition, pillar (package defaults; 32 devices x 300 cycles)

| In % | Te | 6.3 | 11 | 14.7 | 21 | 26 |
|---|---|---|---|---|---|---|
| Vth,SET (V) | 1.77 | 1.98 | 2.26 | 2.43 | 2.48 | 2.51 |
| Vth,SET measured (V) | 1.75 | 2.05 | 2.25 | 2.5 | 2.85 | 3.1 |
| MW (V) | 0.60 | 0.65 | 0.81 | 0.74 | 0.33 | 0.14 |
| MW measured (V) | - | 0.60 | 0.82 | 0.59 | 0.09 | -0.19 |
| SET sigma/mu (%) | 11.2 | 8.4 | 5.9 | 4.3 | 2.0 | 1.1 |
| SET sigma/mu measured (%) | 18.5 | 13 | - | 4.3 | 3.0 | 3.4 |
| C2C sigma SET / RESET (mV) | 198 / 323 | 167 / 274 | 134 / 265 | 103 / 201 | 49 / 105 | 26 / 63 |
| D2D sigma of mean Vth,SET (mV) | 19 | 36 | 42 | 35 | 23 | 35 |
| RWM, mean over devices (V) | -0.61 | -0.40 | -0.11 | +0.03 | -0.03 | -0.05 |
| RWM, all reads pooled (V) | -0.91 | -0.68 | -0.67 | -0.37 | -0.28 | -0.20 |
| RWM measured (V) | - | -0.58 | +0.23 | +0.04 | -0.57 | -0.42 |

Measured: Vth,SET TED Figs. 7 and 9(b); MW and RWM TED Fig. 11 (RWM at 11 %: +0.23 V); sigma/mu IEDM 2025 Fig. 14(a).

### 2.2 Composition, mushroom (3,000 devices per composition, mean ± SD over devices)

| In % | Te | 6.3 | 11 | 14.7 | 21 | 26 |
|---|---|---|---|---|---|---|
| Vth,SET (V) | 1.80 ± 0.02 | 1.99 ± 0.04 | 2.22 ± 0.05 | 2.43 ± 0.04 | 2.49 ± 0.04 | 2.53 ± 0.04 |
| MW (V) | 0.66 ± 0.07 | 0.58 ± 0.06 | 0.83 ± 0.10 | 0.56 ± 0.08 | 0.17 ± 0.05 | 0.06 ± 0.03 |
| SET sigma/mu (%) | 11.8 | 9.0 | 7.4 | 4.5 | 2.2 | 0.9 |
| RWM per device (V) | -0.49 | -0.40 | -0.15 | -0.11 | -0.17 | -0.09 |
| devices with an open window (%) | 0 | 0 | 21 | 20 | 0.2 | 0.1 |

The representative device of each composition (`examples/data/mushroom_representative.csv`) is the seed closest to the
measurement on all targets after five independent re-runs of its switching. Only at 14.7 % does one device hold all targets
under re-runs; at 11 % Vth and MW hold and a positive RWM is partly luck. See [`MUSHROOM_REFERENCE.md`](MUSHROOM_REFERENCE.md).

### 2.3 Design: multilayer and scaling (pillar; paper values are simulations of the TED paper)

| case | model | TED |
|---|---|---|
| multilayer 100 nm, interface Te-Te 20 % (single layer): MW | 0.05 V | 0.05 V (Fig. 13b) |
| multilayer 100 nm, interface 70 % / bulk 20 %: MW | 1.30 V | 1.3 V (Fig. 13b) |
| same: Vth,SET / Vth,RESET | 2.52 / 3.82 V | 2.0 / 3.35 V |
| 10 nm, interface 80 % / bulk 20 %: Vth,SET (sigma) | 2.71 V (18 mV per device) | 2.44 V (93 mV) (Fig. 14b) |
| same: Vth,RESET (sigma) | 7.05 V (482 mV per device) | 6.78 V (432 mV) |
| same: MW / RWM (used to choose R_int) | 4.37 / 2.79 V | 4.34 / 2.83 V |
| activated defects at SET (all bond types) at 10 / 50 / 100 / 500 / 1000 nm | 0.18 / 0.68 / 1.22 / 4.08 / 7.12 k | 0.15 / 0.6 / 0.75 / 1.1 / 3.7 k (Fig. 10c) |

* The MW grows with the interface Te-Te share and as the device shrinks, as in the paper.
* The paper's MW increase comes from Vth,SET falling; in the model Vth,SET stays near 2.5 V and Vth,RESET rises instead.
  Giving each layer the DFT bond strengths of its own Te-Te share (`compositions.tri_layer_dft`) does not change this
  (+0.04 V), so it is an option, off by default.
* The interface quench ratio R_int was chosen among 0.8, 0.9 and 1.0 (32 devices each, paired seeds) by the distance to
  the paper's MW at 70 % and the 10 nm MW and RWM. 0.9 is closest (10 nm MW / RWM: 3.86 / 2.10 V at 0.8, 4.65 / 3.21 V
  at 1.0). The agreement at 10 nm is therefore a calibration. The composition results do not change within the noise.
* At 10 nm, Vth,SET and Vth,RESET are both about 0.27 V higher than in the paper; the MW matches because the two shifts
  cancel. The RWM shrinks by about 0.2 V each time the number of cycles doubles (270 here, 500 in the paper).
* The mushroom cell behaves like the pillar at a 100 nm contact (smaller MW, 0.94 V at 70 %). At a 10 nm contact its
  Vth,SET rises to about 4.3 V and the read window closes (RWM -0.35 V).

## 3. Electrode size

With Eq. 4 the number of quenched defects grows with the number of defects activated at switching, and so with the electrode
area. Without quenched seeds the C2C falls with the contact, so the size trend is carried by the quenched defects.

* Mushroom reference, 100 to 500 nm contact (48 devices): SET C2C sigma x1.18 (Te), x1.34 (6.3 %), x1.14 (11 %),
  x1.04 (14.7 %).
* Pillar reference, 30 to 500 nm: only 11 % grows (x1.17); Te, 6.3 and 14.7 % stay flat or fall slightly.

How this was used: two quench rules scored equally at 100 nm; only the published Eq. 4 gives a C2C that grows with the
contact, as measured (TED Fig. 10a). The trend chose the rule; no parameter value was fitted to it. In 2D, 100 to 500 nm is
a 5x step in area; the measurement spans 30 nm to 1 µm. Only directions can be compared.

## 4. Model inputs: what comes from DFT, why, and where it is used

The model has no free material parameter per composition. Everything that distinguishes one In content from another
comes from DFT (300-atom amorphous In-Te models, TED 2026 Sec. II and [`DFT_INPUTS.md`](DFT_INPUTS.md)). The other
parameters are common to all compositions: they are calibrated once at a 100 nm bottom electrode, or assumed.

"Step" refers to the six steps of [`OVERVIEW.md`](OVERVIEW.md) section 2.

### 4.1 From DFT (per composition)

| DFT quantity | why it is taken from DFT | where it is used in the model |
|---|---|---|
| **Bond types and their shares** (Te-Te vs. In-Te), from the species counts and the mean coordination numbers; In-In < 2 % is neglected | Each grid cell stands for one local bonding unit. Which bonds exist, and how many, is what makes the compositions differ | Every cell of the defect map is assigned Te-Te or In-Te at random with this share (step 1). More Te-Te gives more weak sites, a lower Vth and more variability |
| **Bond strength \|ICOHP\|** of Te-Te and In-Te (mean per composition) | ICOHP measures how strongly a bond is held. Te-Te bonds are weak (lone-pair, homopolar), In-Te bonds are strong (heteropolar) | Activation barrier of each cell, Ea = \|ICOHP\| (step 1-2). The field lowers it (TAPF); Vth is set by the weakest connected path. When a defect re-bonds after switching, a new \|ICOHP\| is drawn |
| **Electron charging energy** ΔE = E(electron injected) - E(neutral) (IEDM 2025, Fig. 9) | It tells how easily the network accepts an extra electron, the charge of the field-created Te<sub>2</sub><sup>2-</sup> defect | Scales the quench fraction R per composition, exp(-(ΔE - ΔE_min)/E0) (step 4); only differences between compositions are used. It puts the MW peak at 11 % In, the composition with the smallest ΔE. *That a smaller ΔE leaves more quenched defects is a model assumption, not a DFT result. Details in DFT_INPUTS.md.* |
| **Localization length** (about 1 nm) | The size of one trap state | Cell size a = 1 nm; the inter-trap distance in the TAPF barrier lowering |
| **Relative permittivity** ε<sub>r</sub> = 14.5 (one composition, used for all) | Sets how far the interface charge bends the bands | Screening of the quenched interface charge, hence the Vth shift between SET and RESET (MW) |

### 4.2 Calibrated (common to all compositions, at 100 nm)

| parameter | pillar (defaults) | mushroom | role |
|---|---|---|---|
| gamma | 52 | 52 | local-field enhancement in the TAPF barrier lowering; sets the absolute Vth |
| neighbour coupling | 0.3 eV, range 2 cells | same | barrier lowering by active neighbours (cluster growth, TED Eq. 3) |
| R_interface / R_bulk (Te-Te) | 0.9 / 0.05 | 0.25 / 0.1 | fraction of activated Te-Te defects that stays quenched (TED Eq. 4) |
| sigma_interface / sigma_bulk | 8 / 3 nm | 8 / 3 nm | width of the quench weight around the conductive path |
| E0 | 0.3 eV | 0.3 eV | how strongly the DFT charging energy scales R |
| screening length | 6 nm | 6 nm | reach of the interface charge |

The pillar point was chosen from 48 candidates by the composition score (MW, Vth,SET, sigma/mu, C2C order) and the
paper's multilayer and 10 nm values; in v1.5.0, R_int was raised from 0.8 to 0.9 on the 10 nm MW and RWM. The mushroom
point was chosen by the composition score of the mushroom cell.

### 4.3 Assumed (to be replaced by DFT or measurement)

| parameter | value | note |
|---|---|---|
| width of the \|ICOHP\| distribution | 0.4 eV for all bonds | the DFT values available are standard errors, not the spread |
| charged interface layer | 3 nm | "a few nm" depletion layer (Sung et al., Adv. Sci. 2024) |
| In-Te re-bonding memory | rho 0.995 | how much an In-Te bond keeps its strength when it re-forms |
| rigidity gate | Phillips-Thorpe, In 4-fold, Te 2-fold | In-rich networks re-bond less |
| In 26 % | ICOHP and ΔE copied from 21 % | no DFT model |
| pure Te | In 6.3 % ICOHP and ΔE, Te-Te share 1 | no DFT model |

### 4.4 Not fitted (outputs)

Composition order of the variability; RESET more variable than SET; the MW peak position (given the charging energies); the
electrode-size trend of C2C (used only to choose the quench rule, section 3); multilayer and scaling trends.

## 5. Known limits

* Vth,SET saturates near 2.5 V at 21-26 % In (measured 2.85-3.1 V).
* Multilayer: the MW grows through a rising Vth,RESET, while in the paper Vth,SET falls.
* RWM is lower than measured at 11 % In and negative or near zero for most compositions.
* 10 nm device: Vth,SET and Vth,RESET are about 0.27 V higher than in the paper.
* Variability depends only weakly on the electrode size, and is too small for Te, 6.3 % and 26 % In.
* MW is too large at 21-26 % In, and the negative MW at 26 % is not reproduced.
* Pure Te and In 26 % use DFT values of neighbouring compositions, and one permittivity is used for all.

## 6. Reproduce

```bash
pip install -e .
jupyter lab examples/                               # notebooks 01-05, a few minutes each
sidp som configs/compositions/In11.yaml --cycles 300 --devices 8 --figures --animate --out results/In11
python studies/seeds/seed_sweep.py run --point configs/mushroom_reference.yaml --n 200
```

| notebook | content |
|---|---|
| `notebooks/quickstart.ipynb` | first run: defect map, one switching event, SET/RESET, MW, a multilayer, animations |
| `examples/01_paper_quantities.ipynb` | Vth, MW, RWM and sigma/mu by composition vs measurement (sections 2.1-2.2) |
| `examples/02_variability_c2c_d2d.ipynb` | C2C and D2D variability |
| `examples/03_scaling_and_multilayer.ipynb` | electrode size, thickness, multilayer and the 10 nm device (sections 2.3, 3) |
| `examples/04_animations.ipynb` | defect map, activation probability and conduction path, cycle by cycle |
| `examples/05_your_own_material.ipynb` | adding a composition or new DFT values |

Every run is reproducible from (configuration, device seed). `SIDPDevice(cfg, seed, switch_seed=...)` changes only the
switching randomness of a device.
