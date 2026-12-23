# SIDP model: equations, assumptions and parameters

This document describes exactly what the code computes. Equation numbers refer
to the TED 2026 paper.

## 1. Geometry

* 2D cross-section of the film: `width_cells` × `thickness_cells` sites
  (default 100 × 30). Row 0 touches the top electrode (TE), the last row the
  bottom electrode (BE).
* Cell edge = **localization length** *a* (default 1 nm), the spatial extent of
  one defect state inferred from DFT. *a* sets the grid spacing, the
  inter-trap distance Δz of the TAPF barrier lowering and the conversion
  from defect counts to charge density.
* Film thickness L = `thickness_cells` · *a*; applied field E = V / L.
* `depth_cells > 1` (default 1) turns the cross-section into a 3D film of
  width × depth × thickness sites (6-connected percolation, 3D neighbourhoods,
  sheet charge per width·depth·a²). The default parameters were calibrated in
  2D; a 3D run needs its own calibration of γ.

## 2. DFT → device projection

For each layer, every site draws its bond type independently from the DFT bond
fractions {Te-Te, In-Te, inert} (no spatial correlation: amorphous phase). Its
barrier is

E<sub>a</sub> = s · |ICOHP|,  |ICOHP| ~ N(μ<sub>b</sub>, σ<sub>b</sub>)

with μ, σ per bond type b and s = `icohp_scale` (1 = DFT value used directly).

DFT input (300-atom AIMD models):

| In % | ⟨\|ICOHP\|⟩ In-Te (eV) | SE | ⟨\|ICOHP\|⟩ Te-Te (eV) | SE |
|---|---|---|---|---|
| 6.3 | 2.910 | 0.047 | 1.787 | 0.022 |
| 11 | 3.097 | 0.033 | 1.847 | 0.024 |
| 14.7 | 3.196 | 0.027 | 1.907 | 0.027 |
| 21 | 3.129 | 0.024 | 1.889 | 0.032 |

The tabulated errors are standard errors of the mean. The distribution width
used by the model is σ = SE·√n<sub>bonds</sub> ≈ 0.4 eV for both bond types
(n<sub>bonds</sub> estimated from the 300-atom cell).

Te-Te bond fractions per composition (`configs/compositions/`) come from the DFT
structure statistics: species counts and mean coordination numbers
(CN<sub>In</sub> = 4, CN<sub>Te</sub> = 2.5, In-In < 2 % neglected), see
`DFT_INPUTS.md` section 2.2.

## 3. Activation

Rate and probability within the observation window Δt (Eq. 1-2):

r = ν<sub>0</sub> exp[-(E<sub>a</sub> - Δφ(E)) / k<sub>B</sub>T],  P = 1 - exp(-r Δt)

Barrier lowering, `activation.barrier_lowering`:

* `tapf` (default) — trap-assisted (trap-limited) Poole-Frenkel,
  Δφ = γ · qE · Δz / 2 with Δz = *a*. Appropriate for the dense defect network of
  the SIDP grid (one defect per localization volume).
* `standard` — isolated-trap Poole-Frenkel, Δφ = γ √(qE / πε).

γ is a local-field enhancement factor and the main calibration parameter for
the absolute V<sub>th</sub>. A reversed field (E < 0) gives no lowering.

Neighbour-assisted activation (Eq. 3): with n the number of active sites
(P > p<sub>th</sub>) within Chebyshev radius R,

P ← min(P · e<sup>β n</sup>, 1).

A site is **active** if P > p<sub>th</sub> = 0.5 (deterministic threshold; the
stochasticity of the model comes from the disordered landscape, quenching and
rebonding).

## 4. Threshold switching

The bias is ramped in steps ΔV (default 10 mV). V<sub>th</sub> is the first
step at which an edge-connected (4-neighbour) cluster of active sites touches
both electrodes. Because activation is monotonic in V, the first step is found
by bisection; this is identical to a linear scan (tested). The shortest TE-BE
chain (breadth-first search) is recorded as the percolation path.

Negative bias is simulated by flipping the device vertically, so the
positively biased electrode is always on top during a ramp.

## 5. Quenching and rebonding (Eq. 4)

After each switching event (forming or write) the previous quenched state is
replaced by a new one:

* Activated **Te-Te** sites quench into Te<sup>2-</sup> dimers with
  P<sub>Q</sub> = clip(R · w / ⟨w⟩, 0, 1), w = exp(-d²/2σ²), d = distance to the
  percolation path. Inside the `interface_cells` rows next to the
  **write-side** electrode (TE for a positive write, BE for a negative write)
  R<sub>int</sub>, σ<sub>int</sub> are used; in the bulk R<sub>bulk</sub>,
  σ<sub>bulk</sub>. Te-Te at the opposite interface relaxes completely.
* **Te-Te connectivity rule.** A Te<sup>2-</sup> dimer is only retained where
  the Te-Te sub-network around it is connected. With f<sub>loc</sub> the Te-Te
  share of the (2r+1)² neighbourhood (r = `te_cluster_range`, default 1),
  P<sub>Q</sub> is multiplied by
  g = 1 / (1 + exp(-(f<sub>loc</sub> - f<sub>c</sub>)/Δf)),
  f<sub>c</sub> = `te_cluster_threshold` = 0.5 (close to the 2D percolation
  threshold), Δf = `te_cluster_width` = 0.05. Te-rich films (f ≈ 0.6-1) are
  barely affected; at In 21 % (f ≈ 0.4) most Te-Te sites are isolated and
  quenching collapses, which reproduces the MW drop at high In content
  (TED Sec. III-B: "the total population of Te-Te defects becomes too small to
  sustain a sufficient accumulation of quenched negative charges"). This
  factor is applied after the normalisation of Eq. 4, so it lowers the number
  of quenched defects. `te_cluster_threshold: null` disables it; a power law
  f<sub>loc</sub><sup>m</sup> (`te_cluster_exponent`) is also available.
* **In-Te** bonds are strong and recover (R<sub>InTe</sub> = 0 by default).
* **Rebonding:** Te-Te sites that were activated but did not quench re-form in
  a new local configuration; their E<sub>a</sub> is redrawn from the Te-Te
  distribution. In-Te bonds recover their original configuration. Because Te-Te
  bonds are weak, a Te-rich film rewrites much of its landscape every cycle, which
  is the origin of the larger cycle-to-cycle variability of Te-rich
  compositions. `rebond_mode` selects how:
  * `resample` (default): new E<sub>a</sub> drawn from the DFT distribution.
    The sites that break are the weakest ones, so redrawing them hardens the
    landscape over many cycles: V<sub>th</sub> drifts up and the
    variability decays after a few hundred cycles. Statistics are therefore quoted over 150 events per
    device, as in the measurements.
  * `swap`: broken Te-Te sites exchange barriers with random Te-Te sites, so
    the Te-Te barrier distribution is conserved exactly (stationary).
  * `hot_zone`: every Te-Te within `rebond_radius_nm` of the path (Joule-heated
    region) is redrawn; spatial rather than energetic selection, nearly
    stationary.
  * `rebond_offset_std_eV` (default 0) adds one common random shift to the
    mean |ICOHP| of all bonds re-formed in an event (the re-quenched region ends
    in a random local structural state). It increases the variability of
    Te-rich films, where most sites re-form.
* `quench.normalize = false` switches to P<sub>Q</sub> = R·w (R = probability
  on the path); the number of quenched defects is then set by the filament
  rather than by the electrode area.

### 5b. Energy-based neighbour coupling, network rigidity, In-Te memory (defaults since 1.2)

`activation.neighbor_mode: energy` replaces the multiplicative count rule by
a barrier lowering from each active neighbour j,
ΔEa_i = Σ_j eps · exp(−r_ij/ξ) (r ≤ `neighbor_range`), with charged quenched
seeds using `seed_eps_eV`. The active set is iterated until it stops
changing (activation is monotonic, so it converges). Motivation: trapping of
an extra carrier weakens neighbouring bonds and lowers nearby trap energies
(Konstantinou et al. 2022, doi:10.1039/D2TC00486K).

`quench.rebond_rigidity: true` lets a broken bond reconfigure only with
probability f/f_Te, where f = max(0, 2 − 5⟨r⟩/6) is the Phillips–Thorpe
floppy-mode fraction of the local network, ⟨r⟩ = 2 + 2x and x the local
In:Te ratio from the In-Te bond share (window `rigidity_range`). Pure Te
(⟨r⟩ = 2) reconfigures freely; the network becomes rigid at ⟨r⟩ = 2.4
(x ≈ 0.2), which is where In-rich films become stable.

`quench.rebond_InTe_memory: rho` makes In-Te reconfiguration a distortion of
the In-centred unit rather than a reassembly: Ea' = μ + ρ(Ea − μ) +
√(1−ρ²)·σ·ξ (in |ICOHP|), which conserves the In-Te distribution (no drift).
With full redraws (ρ = 0) In 11 % is as variable as pure Te because its
percolation path must cross a few In-Te bottleneck sites; ρ = 0.995
(default since 1.2.1; 0.97 was not enough with 64 devices × 300 cycles)
(per-event step ≈ 0.1 eV) restores C2C σ Te > 6.3 > 11 > 14.7 > 21 %.

## 6. Memory: seeds and band bending (Eq. 5)

Quenched sites act on the next ramp in two ways (each can be switched off):

1. **Seed effect** (`memory.seed_effect`): a quenched site is active at any bias.
2. **Band bending** (`memory.band_bending`): each quenched Te-Te site carries
   charge -z q (z = `charge_per_TeTe` = 2). The simulated slice is one *a* deep
   and `width_cells` · *a* wide, so n charged sites in a row give the areal
   density σ = -z q n / (width_cells · a²). A narrower electrode therefore
   gives a larger density per defect (1/A scaling).
   The potential of this charge is obtained from the screened 1D Poisson
   equation, φ'' - φ/λ² = -ρ/ε, φ = 0 at both electrodes, with screening length
   λ = `screening_length_nm` (default 6 nm, role of the interfacial width d
   in Eq. 5). By default only interfacial Te<sup>2-</sup> is charged
   (`charged_region: interface`).

   `band_bending_mode`:
   * `vbi` (default) — the built-in-potential shift at the carrier-injecting
     electrode (cathode: BE for a positive read),
     ΔV<sub>bi</sub> = max(0, -min φ) over the cathode interface rows, is
     subtracted from the read bias: V<sub>film</sub> = V - ΔV<sub>bi</sub>.
     Charge near the anode does not affect injection.
   * `local_field` — the charge field -dφ/dy is added row by row. In this
     purely local-field picture a negative charge near the anode lowers the
     bulk field more than charge near the cathode, which inverts the sign of the
     MW; it is kept for comparison only.

No intrinsic built-in potential (electrode work-function difference) is
included.

## 6b. Composition-dependent retention

`sidp.compositions` holds the DFT data per composition. Besides the |ICOHP|
means it contains the supercell energy change on electron injection,
ΔE<sub>e</sub> = |E<sub>neutral</sub> - E<sub>e-injected</sub>|. A smaller
ΔE<sub>e</sub> means a field-created charged defect is more likely to survive
after the field is removed, so the Te-Te quench probabilities are scaled by
exp(-(ΔE<sub>e</sub> - ΔE<sub>e,min</sub>)/E<sub>0</sub>). ΔE<sub>e</sub> is
smallest at In 11 %, which produces the maximum of the MW near that
composition.

| In % | ΔE<sub>e</sub> (eV) | ΔE<sub>h</sub> (eV) |
|---|---|---|
| 6.3 | 10.58 | 10.83 |
| 11 | 10.39 | 10.335 |
| 14.7 | 10.46 | 10.28 |
| 21 | 10.55 | 10.52 |
| 26 (extrapolated) | 10.55 | 10.52 |

**In 26 %** has no DFT model. `DFT_DATA[26.0]` (flag `extrapolated=True`) uses
the bond-counting Te-Te fraction (0.28, `te_te_fraction_estimate`) and copies
the |ICOHP| means and charging energies of In 21 %. It is not used to define
ΔE<sub>e,min</sub>.

## 7. Protocols

* **Forming:** pristine device, positive ramp, then quench.
* **Repeated switching** (`experiments.repeated_switching`): N writes of the
  same polarity; V<sub>th</sub> of each event (cycle-to-cycle variability).
* **SOM** (`experiments.som_cycles`): write(±) → quench → positive read ramp
  → V<sub>th</sub>. The read only senses the state (no quench update).
  MW = median(V<sub>th,RESET</sub>) - median(V<sub>th,SET</sub>);
  RWM = min(V<sub>th,RESET</sub>) - max(V<sub>th,SET</sub>).
* **Device-to-device** statistics: repeat with different seeds.

## 8. Parameter table

| Parameter | Default | Origin |
|---|---|---|
| a (localization length) | 1 nm | DFT |
| grid | 100 × 30 | device (100 nm BE, 30 nm film) |
| bond fractions | per composition | DFT structure statistics (species counts, mean CN) |
| μ\|ICOHP\| Te-Te / In-Te | 1.847 / 3.097 eV (In 11 %) | DFT |
| σ\|ICOHP\| | 0.4 eV | DFT (SE·√n) |
| ε<sub>r</sub> | 14.5 | material |
| T, ν<sub>0</sub>, Δt | 300 K, 10¹⁵ s⁻¹, 1 ns | standard |
| γ | 52 | calibration (absolute V<sub>th,SET</sub> vs. composition) |
| β, R | 0.2, 3 cells | calibration (cluster growth) |
| R<sub>int</sub>, R<sub>bulk</sub>, σ<sub>int</sub>, σ<sub>bulk</sub> | 0.9, 0.05, 8 nm, 3 nm (pillar, default); 0.25, 0.1, 8 nm, 3 nm (mushroom reference) | calibration (quenching) |
| retention E<sub>0</sub> | 0.3 eV | calibration; scales R by exp(-(ΔE<sub>e</sub>-ΔE<sub>min</sub>)/E<sub>0</sub>) with the DFT electron-charging energy ΔE<sub>e</sub> |
| z, λ | 2, 6 nm | Te<sup>2-</sup> charge; screening (calibration of the MW level) |
| f<sub>c</sub>, Δf, r (Te-Te connectivity) | 0.5, 0.05, 1 cell | f<sub>c</sub> ≈ 2D percolation threshold; calibrated to the MW drop at In 21 % |
| rebond_mode | resample | model choice (see §5) |

## 9. Known limitations

* 2D cross-section by default: percolation thresholds differ from 3D (2D site
  percolation p<sub>c</sub> ≈ 0.59 vs 0.31 in 3D). 3D films are supported but
  not calibrated.
* Deterministic activation threshold: no explicit time or ramp-rate dependence.
* Band bending is evaluated in 1D (row-averaged charge); lateral charge
  inhomogeneity is not resolved.
* Electrostatic MW requires interfacial Te<sup>2-</sup> densities of order
  10¹⁹-10²⁰ cm⁻³. This is below the density of localized (IPR > 0.01) gap
  states found by DFT (~10²¹ cm⁻³), but above DLTS estimates for Se-based
  SOM (~10¹⁷ cm⁻³).
* The negative MW measured at In 26 % (-0.19 V) cannot be produced: the
  model contains only negative (Te<sup>2-</sup>) quenched charge, so MW ≥ 0 up to
  noise. A negative MW would need a second, opposite-sign mechanism (e.g.
  positively charged In-related or hole-trap defects).
* With `rebond_mode: resample` the device is not stationary over thousands of
  cycles (V<sub>th</sub> drifts up, variability decays). With the stationary
  modes the composition dependence of the variability changes: pure Te is
  then no longer the most variable film.
* The |ICOHP| distribution width (0.4 eV) is an estimate pending the original
  DFT statistics. See `DETAILS.md` section 5 for the limits of the calibrated
  references (Vth,SET saturation at 21-26 %, multilayer SET, RWM, size trend).
* Sub-threshold current (I-V) is not modelled in this release.
