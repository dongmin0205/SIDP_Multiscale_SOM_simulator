# Mushroom-cell reference setting

Adopted on 2026-12-22. The package defaults are the pillar cell (v1.5.0); the mushroom setting is
`configs/mushroom_reference.yaml`, also `sidp.compositions.reference_config(In, "mushroom")`.

## Setting (mode B)

Film 500 x 30 nm, top electrode over the full width, bottom electrode (BE) a centred 100 nm contact. Quenching follows
the published SIDP rule Eq. 4 everywhere (`quench.normalize: true`): R is the fraction of the *activated* Te-Te defects
that stays quenched, weighted by the distance to the last percolation path. Hence the number of quenched defects grows with
the number of defects activated at switching, and with the electrode area (TED Fig. 10c).

| parameter | value |
|---|---|
| `quench.R_interface_TeTe` | 0.25 (0.2 until the follow-up of 2026-12-22) |
| `quench.sigma_interface_nm` | 8 |
| `quench.R_bulk_TeTe` | 0.1 |
| `quench.sigma_bulk_nm` | 3 |
| `comp.retention_E0_eV` | 0.3 (was 0.45) |
| `memory.screening_length_nm` | 6 |

## How it was chosen: calibrated vs. predicted

* **Calibrated at BE 100 nm** (`studies/joint/score.py`): MW of 6.3 / 11 / 14.7 %, the 11 % peak and
  the decrease after it; Vth,SET; SET sigma/mu (IEDM 2025, Fig. 14(a)); C2C order for SET and RESET.
* **Not used for the numbers:** the BE-width trend of C2C. No parameter value was fitted to it.
* **Used for the choice of mode:** two modes scored equally at 100 nm (mode A: interface charge per path, bulk by Eq. 4;
  mode B: Eq. 4 everywhere). Only mode B gives a C2C that grows from 100 to 500 nm (SET sigma x1.18 in Te, x1.38 at 6.3 %;
  no clear change at 11 and 14.7 %), as measured (TED Fig. 10a). The width trend therefore **decided between A and B**, but
  it did not set any value. It is not an independent prediction of mode B.

## R_int follow-up

R_int 0.2 / 0.25 / 0.3 x E0 0.3 / 0.45 eV at BE 100 nm, scored as before. R_int sets the MW at 11 % (E0 does not act there,
since 11 % has the lowest DFT charging energy); E0 sets how far the other compositions lie below it. R_int 0.25 with E0 0.3 eV
ranked first and brings 11 % to the measured MW without overshooting 6.3 %. Vth,SET and sigma/mu move by < 0.03 V and < 1 point.

## Device ensemble (3,000 devices per composition, seeds 10001-13000)

Mean +- SD over devices (each device: 300 cycles, the first 30 left out). RWM is per device (lowest RESET minus highest SET).

| In % | Te | 6.3 | 11 | 14.7 | 21 | 26 |
|---|---|---|---|---|---|---|
| Vth,SET (V) | 1.80 +- 0.02 | 1.99 +- 0.04 | 2.22 +- 0.05 | 2.43 +- 0.04 | 2.49 +- 0.04 | 2.53 +- 0.04 |
| Vth,SET measured (V) | 1.75 | 2.05 | 2.25 | 2.5 | 2.85 | 3.1 |
| MW (V) | 0.66 +- 0.07 | 0.58 +- 0.06 | 0.83 +- 0.10 | 0.56 +- 0.09 | 0.17 +- 0.05 | 0.06 +- 0.03 |
| MW measured (V) | - | 0.60 | 0.82 | 0.59 | 0.09 | -0.19 |
| SET sigma/mu (%) | 11.8 +- 0.6 | 9.0 +- 0.8 | 7.4 +- 1.5 | 4.5 +- 0.9 | 2.2 +- 0.6 | 0.9 +- 0.5 |
| SET sigma/mu measured (%) | 18.5 | 13 | - | 4.3 | 3.0 | 3.4 |
| RWM per device (V) | -0.49 +- 0.09 | -0.40 +- 0.09 | -0.15 +- 0.19 | -0.11 +- 0.13 | -0.17 +- 0.06 | -0.09 +- 0.05 |
| devices with RWM > 0 (%) | 0 | 0 | 21 | 20 | 0.2 | 0.1 |
| RWM measured (V, TED Fig. 11b) | - | -0.58 | +0.23 | +0.04 | -0.57 | -0.42 |

**Representative devices** (for single-device figures): of the 20 devices closest to the measurement, the one that stays
closest over 5 other switching seeds: Te 11407, 6.3 % 11085, 11 % 11580, 14.7 % 12588, 21 % 11530, 26 % 12760. Out of reach
for every device: SET sigma/mu of Te and 6.3 % (max 15.4 % and 11.7 %), Vth,SET of 21 and 26 % (max 2.64 and 2.66 V).
An unbiased check of these six devices with new switching seeds is in `examples/data/mushroom_representative.csv`.

## Final validation of the point (64 unused devices, seeds 2001-2064, R_int 0.25, E0 0.3 eV)

| In % | Te | 6.3 | 11 | 14.7 | 21 | 26 |
|---|---|---|---|---|---|---|
| MW (V) | 0.66 | 0.58 | 0.86 | 0.58 | 0.18 | 0.07 |
| MW measured (V) | - | 0.60 | 0.82 | 0.59 | 0.09 | -0.19 |
| Vth,SET (V) | 1.80 | 2.00 | 2.23 | 2.43 | 2.49 | 2.53 |
| Vth,SET measured (V) | 1.75 | 2.05 | 2.25 | 2.5 | 2.85 | 3.1 |
| SET sigma/mu (%) | 11.7 | 8.9 | 7.3 | 4.4 | 2.1 | 0.9 |
| SET sigma/mu measured (%) | 18.5 | 13 | - | 4.3 | 3.0 | 3.4 |
| RWM per device, median (V) | -0.49 | -0.41 | -0.13 | -0.06 | -0.16 | -0.08 |
| RWM measured (V, TED Fig. 11b) | - | -0.58 | +0.23 | +0.04 | -0.57 | -0.42 |

BE width 100 -> 500 nm (48 devices, seeds 101-148), SET sigma ratio: Te 1.18 +- 0.01, 6.3 % 1.34 +- 0.03, 11 % 1.14 +- 0.04,
14.7 % 1.04 +- 0.04 (no clear change; RESET sigma falls, x0.74). C2C order Te > 6.3 > 11 > 14.7 > 21 > 26 holds; the RESET
step 6.3 -> 11 % is not resolved. The read window is best at 11 and 14.7 % (30 / 27 % of devices open, 0.8 % read errors) but
the typical device is closed.

## Earlier validation (64 unused devices, seeds 1001-1064, R_int 0.2, E0 0.45 eV)

| In % | Te | 6.3 | 11 | 14.7 | 21 | 26 |
|---|---|---|---|---|---|---|
| MW (V) | 0.64 | 0.56 | 0.69 | 0.48 | 0.16 | 0.06 |
| MW measured (V) | - | 0.60 | 0.82 | 0.59 | 0.09 | -0.19 |
| Vth,SET (V) | 1.80 | 1.99 | 2.21 | 2.43 | 2.48 | 2.53 |
| Vth,SET measured (V) | 1.75 | 2.05 | 2.25 | 2.5 | 2.85 | 3.1 |
| SET sigma/mu (%) | 12.0 | 9.2 | 7.4 | 4.6 | 2.3 | 0.9 |
| SET sigma/mu measured (%) | 18.5 | 13 | - | 4.3 | 3.0 | 3.4 |

## Known limits

* Vth,SET saturates near 2.5 V at 21-26 %.
* SET sigma/mu of Te and 6.3 % is about two thirds of the measurement; 26 % is far too quiet.
* 100 -> 500 nm in 2D is a 5x area step; the experiment's 100 nm -> 1 um is about 100x. Only directions compare.
* Te has a larger MW than 6.3 % (no DFT charging energy for pure Te).
* The typical device has a closed read window (median RWM < 0 in every composition); measured RWM is positive at 11 and 14.7 %.
* 14.7 %: C2C does not grow with the BE width. At 500 nm the MW nearly vanishes (0.06-0.13 V); cause not yet diagnosed.
