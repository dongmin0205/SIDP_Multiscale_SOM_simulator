"""Model configuration.

A simulation is fully specified by one :class:`SIDPConfig` and one integer
seed. Configs are plain dataclasses and round-trip through YAML/JSON
(:func:`load_config`, :meth:`SIDPConfig.to_dict`).

Naming conventions
------------------
* ``a`` / ``localization_length_nm``: edge length of one grid cell. Each cell is
  one effective defect site, so the cell size is the localization length of
  a defect state (1 nm, inferred from DFT).
* Rows run from the top electrode (TE, row 0) to the bottom electrode (BE,
  last row). Columns run laterally across the electrode.
"""
from __future__ import annotations

from dataclasses import asdict, dataclass, field, fields, is_dataclass
from pathlib import Path
from typing import Dict, List, Optional, Tuple, Union

from .constants import BOND_TYPES


# --------------------------------------------------------------------------- #
# Device and material
# --------------------------------------------------------------------------- #
@dataclass
class Layer:
    """A horizontal slab of the chalcogenide film with one composition.

    ``bond_fractions`` are the DFT-derived probabilities of each bond type
    (keys from :data:`sidp.constants.BOND_TYPES`); missing keys count as 0.
    """
    thickness_cells: int
    bond_fractions: Dict[str, float]
    name: str = ""
    #: Optional per-layer |ICOHP| distributions {bond type: BondEnergy}. None: use
    #: ``MaterialConfig.bond_energy`` (one DFT table for the whole film). Set it to
    #: give each layer of a multilayer the bond strengths of its own composition.
    bond_energy: Optional[Dict[str, "BondEnergy"]] = None

    def probabilities(self) -> Tuple[float, ...]:
        """Site probabilities in BOND_TYPES order (Te-Te, In-Te, inert); validates the fractions."""
        unknown = set(self.bond_fractions) - set(BOND_TYPES)
        if unknown:
            raise ValueError(f"layer '{self.name}': unknown bond types {sorted(unknown)}; "
                             f"allowed: {BOND_TYPES}")
        p = tuple(float(self.bond_fractions.get(b, 0.0)) for b in BOND_TYPES)
        if any(v < 0 for v in p) or abs(sum(p) - 1.0) > 1e-6:
            raise ValueError(f"layer '{self.name}': bond fractions must be >= 0 and sum to 1, got {p}")
        return p


def single_layer(te_te_fraction: float = 0.67, thickness_cells: int = 30) -> List[Layer]:
    """Uniform film with the given Te-Te bond fraction (rest In-Te)."""
    return [Layer(thickness_cells, {"Te-Te": te_te_fraction, "In-Te": round(1.0 - te_te_fraction, 12)}, "film")]


def tri_layer(te_te_interface: float, te_te_bulk: float,
              interface_cells: int = 3, total_cells: int = 30) -> List[Layer]:
    """Te-rich interface / In-rich bulk / Te-rich interface multilayer."""
    bulk = total_cells - 2 * interface_cells
    if bulk < 1:
        raise ValueError("film too thin for the requested interface layers")
    fi = {"Te-Te": te_te_interface, "In-Te": round(1.0 - te_te_interface, 12)}
    fb = {"Te-Te": te_te_bulk, "In-Te": round(1.0 - te_te_bulk, 12)}
    return [Layer(interface_cells, fi, "TE interface"),
            Layer(bulk, fb, "bulk"),
            Layer(interface_cells, fi, "BE interface")]


@dataclass
class DeviceConfig:
    """Device geometry. ``depth_cells = 1`` (default) is the 2D cross-section
    of the papers; ``depth_cells > 1`` simulates a 3D film of
    width x depth x thickness sites (electrode area = width * depth * a^2)."""
    width_cells: int = 100                     #: lateral size (electrode width / a)
    localization_length_nm: float = 1.0        #: a, edge length of one defect site
    layers: List[Layer] = field(default_factory=lambda: single_layer(0.67))
    depth_cells: int = 1                       #: second lateral size; 1 = 2D model
    #: Mushroom cell: width of the bottom electrode (BE) contact in cells,
    #: centred under the film; None = pillar (BE spans the full width). The
    #: top electrode always spans the full width. With a narrow BE the field is
    #: the 2D Laplace solution (field crowding at the contact), percolation
    #: must end on the contact, and the BE-side Te2- charge is spread over the
    #: contact width. 2D only.
    be_width_cells: Optional[int] = None

    @property
    def thickness_cells(self) -> int:
        return sum(l.thickness_cells for l in self.layers)

    @property
    def a_m(self) -> float:
        return self.localization_length_nm * 1e-9

    @property
    def thickness_m(self) -> float:
        return self.thickness_cells * self.a_m

    def validate(self) -> None:
        if self.width_cells < 1 or self.depth_cells < 1:
            raise ValueError("width_cells and depth_cells must be >= 1")
        if not self.layers:
            raise ValueError("at least one layer is required")
        for l in self.layers:
            if l.thickness_cells < 1:
                raise ValueError(f"layer '{l.name}' must be at least one cell thick")
            l.probabilities()
        if self.thickness_cells < 2:
            raise ValueError("film must be at least 2 cells thick")
        if self.be_width_cells is not None:
            if not 1 <= self.be_width_cells <= self.width_cells:
                raise ValueError("be_width_cells must be in [1, width_cells]")
            if self.depth_cells != 1:
                raise ValueError("be_width_cells (mushroom cell) is implemented for 2D only")


@dataclass
class BondEnergy:
    """Bond-strength distribution of one bond type, from DFT |ICOHP| [eV]."""
    mean_eV: float
    std_eV: float


@dataclass
class MaterialConfig:
    """DFT-derived energetics.

    The activation barrier of a site is ``Ea = icohp_scale * |ICOHP|`` with
    |ICOHP| drawn from a Gaussian per bond type. ``icohp_scale`` = 1 uses the
    DFT numbers directly; it is the single knob that maps the DFT descriptor
    to an activation barrier.
    """
    bond_energy: Dict[str, BondEnergy] = field(default_factory=lambda: {
        # DFT |ICOHP| means for In 11 % (In-Te 3.097, Te-Te 1.847 eV).
        # std: distribution width = standard error x sqrt(n_bonds) ~ 0.4 eV.
        "Te-Te": BondEnergy(1.84673, 0.4),
        "In-Te": BondEnergy(3.09656, 0.4),
    })
    icohp_scale: float = 1.0
    #: DFT (DFPT) value of one composition, used for all compositions; it can
    #: differ between compositions (see docs/DFT_INPUTS.md).
    epsilon_r: float = 14.5

    def validate(self) -> None:
        for b in ("Te-Te", "In-Te"):
            if b not in self.bond_energy:
                raise ValueError(f"material.bond_energy needs an entry for '{b}'")
            if self.bond_energy[b].std_eV < 0:
                raise ValueError("std_eV must be >= 0")


# --------------------------------------------------------------------------- #
# Physics
# --------------------------------------------------------------------------- #
@dataclass
class ActivationConfig:
    """Field-assisted defect activation (TED Eq. 1-3).

    r = nu0 * exp(-(Ea - dphi(E)) / kT),  P = 1 - exp(-r dt)
    P <- min(P * exp(neighbor_beta * n_active_neighbours), 1)
    A site is *active* when P > p_threshold.

    Barrier lowering dphi(E):
      * "tapf"     (default): trap-assisted / trap-limited Poole-Frenkel,
                   dphi = gamma * q * E * dz / 2 with the inter-trap distance dz
                   equal to the localization length a (linear in E).
      * "standard" : isolated-trap Poole-Frenkel, dphi = gamma * sqrt(q E / (pi eps)).
    gamma is a local-field enhancement factor (calibration parameter).
    """
    barrier_lowering: str = "tapf"
    gamma: float = 52.0                #: local-field enhancement factor (calibration)
    temperature_K: float = 300.0
    nu0_Hz: float = 1e15               #: attempt-to-escape frequency
    dt_s: float = 1e-9                 #: observation window per voltage step
    p_threshold: float = 0.5
    neighbor_beta: float = 0.2         #: strength of neighbour-assisted activation
    neighbor_range: int = 2            #: neighbourhood radius [cells] (3 before 1.2)
    #: "count" (default before 1.2): P <- min(P exp(beta n), 1), one pass.
    #: "energy" (default since 1.2): every active site j lowers the barrier of site i by
    #:   neighbor_eps_eV * exp(-r_ij / neighbor_xi_nm)  (r_ij <= neighbor_range cells),
    #: a quenched (charged Te2-) seed by seed_eps_eV * exp(-r/xi) instead; the
    #: active set is iterated to self-consistency (activation cascade).
    neighbor_mode: str = "energy"
    neighbor_eps_eV: float = 0.3
    neighbor_xi_nm: float = 1.0
    seed_eps_eV: float = 0.05
    neighbor_max_iter: int = 50

    def validate(self) -> None:
        if self.neighbor_mode not in ("count", "energy"):
            raise ValueError("activation.neighbor_mode must be 'count' or 'energy'")
        if self.neighbor_xi_nm <= 0:
            raise ValueError("activation.neighbor_xi_nm must be > 0")
        if self.barrier_lowering not in ("tapf", "standard"):
            raise ValueError("activation.barrier_lowering must be 'tapf' or 'standard'")
        if self.temperature_K <= 0:
            raise ValueError("temperature_K must be > 0")
        if not 0 < self.p_threshold < 1:
            raise ValueError("p_threshold must be in (0, 1)")
        if self.neighbor_range < 0:
            raise ValueError("neighbor_range must be >= 0")


@dataclass
class QuenchConfig:
    """Which activated defects persist after bias removal (TED Eq. 4).

    P_quench = R * w(d) / <w>,  w(d) = exp(-d^2 / (2 sigma^2)),
    d = distance to the percolation path. Te-Te sites inside the interface
    region on the *write* side (TE for a positive write, BE for a negative
    write) use the interface parameters; Te-Te sites at the opposite interface
    relax completely.
    """
    interface_cells: int = 3
    #: True: P = R * w / <w> (Eq. 4 as published). False: P = R * w, i.e. R is
    #: the quench probability on the path and the number of quenched defects
    #: is set by the filament rather than by the electrode area.
    normalize: bool = True
    #: Normalisation of the *bulk* Te-Te quench only. None: follow ``normalize``.
    #: True keeps Eq. 4 in the bulk (a fraction R_bulk of the activated bulk
    #: candidates is quenched, so the number of bulk seeds grows with the number
    #: of defects activated at switching, i.e. with the electrode area, TED
    #: Fig. 10c) while the interface charge can use ``normalize: false``.
    normalize_bulk: Optional[bool] = None
    R_interface_TeTe: float = 0.9     #: 0.8 in 1.4, 0.5 in 1.3, 1.0 before (clipped at P = 1)
    R_bulk_TeTe: float = 0.05
    #: Weak Te-Te bonds that were broken during switching but did not quench
    #: re-form in a new local configuration: their |ICOHP| (hence Ea) is
    #: resampled from the Te-Te distribution after every event. Strong In-Te
    #: bonds recover their original configuration. This is the source of the
    #: Te-Te-driven cycle-to-cycle variability.
    rebond_TeTe: bool = True
    #: Activated, non-quenched In-Te bonds also re-form with a barrier redrawn
    #: from the In-Te distribution (True, default since 1.1). False: In-Te
    #: recovers its original configuration and barrier.
    rebond_InTe: bool = True
    #: How the broken Te-Te bonds re-form:
    #:   "resample" - new barrier drawn from the DFT distribution;
    #:   "swap"     - exchange barriers with random Te-Te sites (distribution conserved);
    #:   "hot_zone" - every Te-Te within rebond_radius_nm of the path is redrawn.
    rebond_mode: str = "resample"
    rebond_radius_nm: float = 3.0
    #: "hot_zone" only: apply the rigidity gate f/f_Te to the sites of the zone
    #: too. Every site near the path may re-form, active or not, so there is no
    #: selection of weak bonds and the landscape does not harden with cycling.
    hot_zone_rigidity: bool = False
    #: Std [eV] of a common shift of the mean |ICOHP| of all Te-Te bonds
    #: re-formed in one event ("resample" / "hot_zone"): the re-quenched
    #: region ends in a random local structural state. 0 = independent bonds.
    rebond_offset_std_eV: float = 0.0
    #: Network rigidity (Phillips-Thorpe constraint counting): a broken bond
    #: re-forms in a new configuration only with probability f/f_Te, where
    #: f = max(0, 2 - 5<r>/6) is the floppy-mode fraction of the local network,
    #: <r> = 2 + 2x the mean coordination (Te 2-fold, In 4-fold) and x the
    #: local In fraction estimated from the In-Te share s of the
    #: (2*rigidity_range+1)^d neighbourhood, x = s / (4 - s). f_Te = 1/3.
    #: Rigid (In-rich, <r> >= 2.4) regions keep their barriers.
    rebond_rigidity: bool = True
    rigidity_range: int = 2
    #: Extra factor on the rigidity-limited rebond probability of In-Te sites.
    rigidity_InTe_weight: float = 1.0
    #: Memory rho of a re-formed In-Te barrier (AR(1) step, 0 = full redraw):
    #: the In-centred unit distorts rather than reassembles.
    rebond_InTe_memory: float = 0.995
    #: In-Te bonds are strong and recover after bias removal; only Te-Te
    #: bonds quench into Te2- dimers (default 0).
    R_InTe: float = 0.0
    sigma_interface_nm: float = 8.0
    sigma_bulk_nm: float = 3.0
    #: Te2- stabilisation needs a Te-rich neighbourhood. f_loc = Te-Te share
    #: of the sites within te_cluster_range cells (bond map, centre included).
    #: The quench probability of a Te-Te site is multiplied by
    #:   f_loc ** te_cluster_exponent                      (power law), and/or
    #:   1 / (1 + exp(-(f_loc - te_cluster_threshold) / te_cluster_width))
    #: (connectivity threshold of the Te-Te sub-network). 0 / None disable them.
    #: Default: threshold 0.5 (Te-Te sub-network connectivity, cf. the 2D
    #: percolation threshold) over a 3x3 window. Calibrated to the MW drop at
    #: In 21 %; see docs/MODEL.md.
    te_cluster_exponent: float = 0.0
    te_cluster_threshold: Optional[float] = 0.5
    te_cluster_width: float = 0.05
    te_cluster_range: int = 1

    def validate(self) -> None:
        if self.rebond_mode not in ("resample", "swap", "hot_zone"):
            raise ValueError("quench.rebond_mode must be 'resample', 'swap' or 'hot_zone'")
        if self.te_cluster_width <= 0:
            raise ValueError("te_cluster_width must be > 0")
        if self.te_cluster_exponent < 0 or self.te_cluster_range < 0:
            raise ValueError("te_cluster_exponent and te_cluster_range must be >= 0")
        for n in ("R_interface_TeTe", "R_bulk_TeTe", "R_InTe"):
            if getattr(self, n) < 0:
                raise ValueError(f"{n} must be >= 0")
        if self.sigma_interface_nm <= 0 or self.sigma_bulk_nm <= 0:
            raise ValueError("sigma must be > 0")


@dataclass
class MemoryConfig:
    """How quenched defects act on the next switching event.

    * ``seed_effect``: a quenched site starts the next ramp already active
      (pre-activated seed for percolation and neighbour assistance).
    * ``band_bending``: quenched Te-Te sites are Te2- dimers carrying charge
      ``-charge_per_TeTe * q``. Their charge is placed in the film and the
      field profile is obtained from the 1D Poisson equation (TED Eq. 5).
    * ``screening_length_nm``: the charge is screened by the surrounding
      trapped carriers (linearised Poisson-Boltzmann, phi'' - phi/lambda^2 =
      -rho/eps). The band bending is then confined to ~lambda from the
      charge, which plays the role of the interfacial width d in Eq. 5.
      ``None`` = unscreened Poisson.
    * ``charged_region``: "interface" (default, as in the paper: only
      interfacial Te2- is considered) charges quenched Te-Te within
      ``quench.interface_cells`` of either electrode; "all" charges every
      quenched Te-Te site.
    """
    seed_effect: bool = True
    band_bending: bool = True
    #: How the band bending enters the read:
    #: "vbi"         (default, TED Eq. 5) the built-in-potential shift at the
    #:               carrier-injecting electrode (cathode) is subtracted from the
    #:               applied bias: V_film = V - dV_bi,cathode.
    #: "local_field" the charge-induced field E_q(y) is added row by row.
    band_bending_mode: str = "vbi"
    charge_per_TeTe: float = 2.0
    screening_length_nm: Optional[float] = 6.0
    charged_region: str = "interface"

    def validate(self) -> None:
        if self.screening_length_nm is not None and self.screening_length_nm <= 0:
            raise ValueError("memory.screening_length_nm must be > 0 or null")
        if self.band_bending_mode not in ("vbi", "local_field"):
            raise ValueError("memory.band_bending_mode must be 'vbi' or 'local_field'")
        if self.charged_region not in ("all", "interface"):
            raise ValueError("memory.charged_region must be 'all' or 'interface'")


@dataclass
class SweepConfig:
    """Voltage ramp used to detect threshold switching."""
    step_V: float = 0.01
    max_V: float = 40.0
    #: Amplitude of the write pulse [V] (experiment: +/-5 V, 1 us). The write
    #: event's active-site map (which sets the quenched defects) is taken at
    #: max(write_V, V_th). ``None`` = take it at V_th.
    write_V: Optional[float] = None


# --------------------------------------------------------------------------- #
# Root
# --------------------------------------------------------------------------- #
@dataclass
class SIDPConfig:
    """Complete simulation input: device, material, activation, quench, memory and sweep sections.

    Every field has a default (In ~11 % single layer, 100 x 30 nm). ``to_dict`` /
    ``from_dict`` and :func:`save_config` / :func:`load_config` round-trip it
    through YAML or JSON; unknown keys raise an error.
    """
    device: DeviceConfig = field(default_factory=DeviceConfig)
    material: MaterialConfig = field(default_factory=MaterialConfig)
    activation: ActivationConfig = field(default_factory=ActivationConfig)
    quench: QuenchConfig = field(default_factory=QuenchConfig)
    memory: MemoryConfig = field(default_factory=MemoryConfig)
    sweep: SweepConfig = field(default_factory=SweepConfig)
    name: str = ""

    def validate(self) -> "SIDPConfig":
        for f in fields(self):
            sub = getattr(self, f.name)
            if hasattr(sub, "validate"):
                sub.validate()
        if 2 * self.quench.interface_cells > self.device.thickness_cells:
            raise ValueError("2 * quench.interface_cells exceeds the film thickness")
        return self

    def to_dict(self) -> dict:
        """Plain nested dict (YAML/JSON serialisable)."""
        return asdict(self)

    @classmethod
    def from_dict(cls, d: dict) -> "SIDPConfig":
        """Build and validate a config from a nested dict; missing keys keep their defaults."""
        return _build(cls, d).validate()


# --------------------------------------------------------------------------- #
# (de)serialisation helpers
# --------------------------------------------------------------------------- #
_NESTED = {
    (DeviceConfig, "layers"): ("list", Layer),
    (Layer, "bond_energy"): ("dict", BondEnergy),
    (MaterialConfig, "bond_energy"): ("dict", BondEnergy),
}


def _build(dc, d):
    if not isinstance(d, dict):
        raise TypeError(f"expected a mapping for {dc.__name__}, got {type(d).__name__}")
    names = {f.name: f for f in fields(dc)}
    unknown = set(d) - set(names)
    if unknown:
        raise ValueError(f"unknown keys for {dc.__name__}: {sorted(unknown)}")
    kwargs = {}
    for key, val in d.items():
        nested = _NESTED.get((dc, key))
        if nested is not None:
            kind, sub = nested
            if val is None:
                pass
            elif kind == "list":
                val = [_build(sub, v) if isinstance(v, dict) else v for v in val]
            else:
                val = {k: _build(sub, v) if isinstance(v, dict) else v for k, v in val.items()}
        else:
            default = names[key].default_factory  # type: ignore[attr-defined]
            if isinstance(val, dict) and callable(default):
                proto = default()
                if is_dataclass(proto):
                    val = _build(type(proto), val)
        kwargs[key] = val
    return dc(**kwargs)


def load_config(path: Union[str, Path]) -> SIDPConfig:
    """Read a YAML or JSON config file."""
    path = Path(path)
    text = path.read_text(encoding="utf-8")
    if path.suffix.lower() == ".json":
        import json
        data = json.loads(text)
    else:
        import yaml
        data = yaml.safe_load(text)
    return SIDPConfig.from_dict(data or {})


def save_config(cfg: SIDPConfig, path: Union[str, Path]) -> None:
    """Write ``cfg`` to ``path``; the format follows the extension (.yaml/.yml or .json)."""
    path = Path(path)
    data = cfg.to_dict()
    if path.suffix.lower() == ".json":
        import json
        path.write_text(json.dumps(data, indent=2), encoding="utf-8")
    else:
        import yaml
        path.write_text(yaml.safe_dump(data, sort_keys=False, allow_unicode=True), encoding="utf-8")
