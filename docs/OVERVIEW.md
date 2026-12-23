# SIDP model for In-Te selector-only memory: overview

Version 1.5.0. Measured values are our own data. Full results, model inputs and the complete list of limits are in
[`DETAILS.md`](DETAILS.md); the equations are in [`MODEL.md`](MODEL.md).

The model is described in:

* D. Kim, Y. Seo, O. Kwon, Y. Park, T. H. Lee, H. Hwang, "Revealing Switching Mechanisms and Design Strategies for
  Selector-Only Memory Devices through Integrated DFT-Stochastic Modeling," *2025 IEEE International Electron Devices
  Meeting (IEDM)*, pp. 1-4, 2025. [doi:10.1109/IEDM50572.2025.11353566](https://doi.org/10.1109/IEDM50572.2025.11353566)
* D. Kim, Y. Seo, O. Kwon, Y. Park, T. Lee, H. Hwang, "DFT-Informed Multiscale Modeling of Switching Mechanisms and
  Design Strategies for Selector-Only Memory Devices," *IEEE Transactions on Electron Devices*, vol. 73, no. 5,
  pp. 3124-3131, 2026. [doi:10.1109/TED.2026.3679850](https://doi.org/10.1109/TED.2026.3679850)

## 1. What the model is for

The Stochastically Induced Defect Percolation (SIDP) model links DFT bonding statistics of amorphous In<sub>x</sub>Te<sub>1-x</sub>
to the device behaviour of a selector-only memory (SOM) cell: threshold voltage, cycle-to-cycle (C2C) and device-to-device
(D2D) variability, memory window (MW) and read window margin (RWM), and how they change with composition, electrode size,
film thickness and a multilayer stack. It does not model I-V curves, drift in time, or retention.

Two reference geometries are provided:

| geometry | grid | configuration | use |
|---|---|---|---|
| **pillar** (package defaults) | 100 x 30 nm, electrode = device width | `composition_config(In)` / `reference_config(In)`, `configs/*.yaml` | the device type of the TED paper; composition, multilayer and scaling |
| **mushroom** | 500 x 30 nm film, 100 nm bottom contact | `reference_config(In, "mushroom")`, `configs/mushroom_reference.yaml` | the measured cells: a large top electrode and a shrinking bottom contact |

## 2. How it works (equations in [`MODEL.md`](MODEL.md))

1. **Defect map from DFT.** A 2D film with one bond per cell of 1 nm (the localization length). Each cell is Te-Te or
   In-Te with the composition's Te-Te share. The activation barrier is |ICOHP| of that bond, drawn from a Gaussian around
   the DFT mean.
2. **Activation.** The field lowers the barrier (TAPF, gamma q E a / 2). A cell is active when its rate gives P > 0.5 in the
   pulse time. Active neighbours lower each other's barrier (energy coupling, iterated to self-consistency).
3. **Threshold switching.** Vth is the lowest voltage at which active cells connect the two electrodes (percolation).
4. **Quenching (Eq. 4).** After switching, a fraction R of the activated Te-Te defects stays charged (Te<sub>2</sub><sup>2-</sup>),
   weighted by the distance to the conductive path, w(d) = exp(-d<sup>2</sup>/2 sigma<sup>2</sup>), P = R w / &lt;w&gt;. R is scaled per
   composition by the DFT charging energy. Quenched defects act as seeds of the next path.
5. **Re-bonding.** Broken bonds that did not quench re-form with a new barrier, gated by the network rigidity
   (Phillips-Thorpe floppy fraction): Te-rich, floppy networks re-form often, In-rich, rigid ones rarely.
6. **Memory.** Quenched charge at the interface of the write side shifts the built-in potential (screened 1D Poisson).
   The polarity of the write pulse sets which interface is charged, hence SET and RESET.

## 3. Results by composition (pillar, 32 devices x 300 cycles)

| In % | Te | 6.3 | 11 | 14.7 | 21 | 26 |
|---|---|---|---|---|---|---|
| Vth,SET (V) | 1.77 | 1.98 | 2.26 | 2.43 | 2.48 | 2.51 |
| Vth,SET measured (V) | 1.75 | 2.05 | 2.25 | 2.5 | 2.85 | 3.1 |
| MW (V) | 0.60 | 0.65 | 0.81 | 0.74 | 0.33 | 0.14 |
| MW measured (V) | - | 0.60 | 0.82 | 0.59 | 0.09 | -0.19 |
| SET sigma/mu (%) | 11.2 | 8.4 | 5.9 | 4.3 | 2.0 | 1.1 |
| SET sigma/mu measured (%) | 18.5 | 13 | - | 4.3 | 3.0 | 3.4 |
| RWM, mean over devices (V) | -0.61 | -0.40 | -0.11 | +0.03 | -0.03 | -0.05 |
| RWM, all reads pooled (V) | -0.91 | -0.68 | -0.67 | -0.37 | -0.28 | -0.20 |
| RWM measured (V) | - | -0.58 | +0.23 | +0.04 | -0.57 | -0.42 |

Measured: Vth,SET TED Figs. 7 and 9(b); MW and RWM TED Fig. 11 (RWM at 11 %: +0.23 V); sigma/mu IEDM 2025 Fig. 14(a).

The mushroom cell (3,000 devices per composition), the multilayer stack, the 10 nm device and electrode size are compared
with the papers in [`DETAILS.md`](DETAILS.md) sections 2-3.

## 4. Inputs from DFT

Everything that distinguishes one composition from another comes from DFT: the Te-Te share of the bonds (species counts and
mean coordination numbers), the mean |ICOHP| of Te-Te and In-Te bonds (activation barriers), and the electron charging
energy (how many activated defects stay quenched). The other parameters are common to all compositions. Why each value is
taken from DFT and where it is used: [`DETAILS.md`](DETAILS.md) section 4.

## 5. Main differences from the papers

* Vth,SET saturates near 2.5 V at 21-26 % In (measured 2.85-3.1 V).
* In the multilayer, the MW comes from a rising Vth,RESET; Vth,SET does not fall as in TED Fig. 13(b).
* The per-device RWM is negative or near zero for most compositions (measured +0.23 V at 11 %).
* The 10 nm multilayer device matches the paper's MW and RWM (4.37 / 2.79 V vs 4.34 / 2.83 V) because R_int was chosen
  on these values; its Vth,SET and Vth,RESET are both about 0.27 V higher.
* C2C grows with the electrode size only weakly.

The full list is in [`DETAILS.md`](DETAILS.md) section 5.

## 6. Examples

| notebook | content |
|---|---|
| `notebooks/quickstart.ipynb` | first run: defect map, one switching event, SET/RESET, MW, a multilayer, animations |
| `examples/01_paper_quantities.ipynb` | Vth, MW, RWM and sigma/mu by composition vs measurement |
| `examples/02_variability_c2c_d2d.ipynb` | C2C and D2D variability |
| `examples/03_scaling_and_multilayer.ipynb` | electrode size, thickness, multilayer and the 10 nm device |
| `examples/04_animations.ipynb` | defect map, activation probability and conduction path, cycle by cycle |
| `examples/05_your_own_material.ipynb` | adding a composition or new DFT values |
