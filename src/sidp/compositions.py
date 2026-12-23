"""DFT data for amorphous In_xTe_(1-x) and composition-specific configs.

Values come from 300-atom AIMD models (PBE, HSE06 gaps). |ICOHP| in eV.
``dE_electron_eV`` / ``dE_hole_eV`` are |E_neutral - E_injected| of the
supercell after electron / hole injection (read from the DFT summary plot,
+/- 0.01 eV). A smaller value means a field-created charged defect is more
likely to survive when the field is removed. Quenched Te2- dimers are formed by
electron capture, so the electron value is used by default.
``te_te_fraction`` is the Te-Te share of (Te-Te + In-Te) bonds, from the DFT
structure statistics: species counts and mean coordination numbers
(CN_In = 4, CN_Te = 2.5), f = (N_Te CN_Te - N_In CN_In) / (N_Te CN_Te + N_In CN_In),
In-In (< 2 %) neglected. TED Fig. 3(a) uses integer CN (Te 2, In 4) and shows
somewhat lower shares (0.76/0.60/0.49/0.31); see docs/DFT_INPUTS.md.
"""
from __future__ import annotations

import copy
from dataclasses import dataclass
from typing import Dict, Optional

import numpy as np

from .config import BondEnergy, SIDPConfig, single_layer


@dataclass(frozen=True)
class CompositionData:
    """DFT-derived inputs of one In_x Te_(1-x) composition (see module docstring)."""
    in_percent: float
    te_te_fraction: float          # estimated, see module docstring
    icohp_InTe_eV: float
    icohp_TeTe_eV: float
    dE_electron_eV: float
    dE_hole_eV: float
    #: True: no DFT model exists; values are extrapolated (see EXTRAPOLATED_NOTE)
    extrapolated: bool = False


DFT_DATA: Dict[float, CompositionData] = {
    6.3: CompositionData(6.3, 0.81, 2.91031, 1.78709, 10.58, 10.83),
    11.0: CompositionData(11.0, 0.67, 3.09656, 1.84673, 10.39, 10.335),
    14.7: CompositionData(14.7, 0.57, 3.19571, 1.90668, 10.46, 10.28),
    21.0: CompositionData(21.0, 0.40, 3.12926, 1.88855, 10.55, 10.52),
    # No DFT model for In 26 %: Te-Te fraction from the same bond counting,
    # ICOHP and charging energies copied from In 21 %.
    26.0: CompositionData(26.0, 0.28, 3.12926, 1.88855, 10.55, 10.52, extrapolated=True),
}

EXTRAPOLATED_NOTE = ("In 26 % has no DFT model: its Te-Te fraction is the bond-counting "
                     "estimate and ICOHP / charging energies are copied from In 21 %.")


def te_te_fraction_estimate(in_fraction: float, cn_in: float = 4.0, cn_te: float = 2.5) -> float:
    """Te-Te share of (Te-Te + In-Te) bonds of In_x Te_(1-x) by bond counting:
    every In bond goes to Te, the remaining Te bond ends pair up as Te-Te."""
    in_te = cn_in * in_fraction
    te_ends = cn_te * (1.0 - in_fraction) - in_te
    te_te = max(te_ends, 0.0) / 2.0
    return te_te / (te_te + in_te) if te_te + in_te > 0 else 1.0


def retention_factor(in_percent: float, E0_eV: Optional[float], carrier: str = "electron") -> float:
    """exp(-(dE - dE_min) / E0): 1 for the composition with the smallest
    charging energy, smaller otherwise. ``E0_eV=None`` -> 1."""
    if E0_eV is None or E0_eV <= 0:
        return 1.0
    key = {"electron": "dE_electron_eV", "hole": "dE_hole_eV"}[carrier]
    dmin = min(getattr(d, key) for d in DFT_DATA.values() if not d.extrapolated)
    return float(np.exp(-(getattr(DFT_DATA[in_percent], key) - dmin) / E0_eV))


def composition_config(in_percent: float, base: Optional[SIDPConfig] = None,
                       icohp_std_eV: float = 0.4, retention_E0_eV: Optional[float] = 0.3,
                       te_te_fraction: Optional[float] = None,
                       carrier: str = "electron",
                       icohp_std_InTe_eV: Optional[float] = None) -> SIDPConfig:
    """Config for a uniform In_xTe film using the DFT table.

    The Te-Te quench probabilities of ``base`` are multiplied by
    :func:`retention_factor` (set ``retention_E0_eV=None`` to disable).
    """
    if in_percent not in DFT_DATA:
        raise KeyError(f"no DFT data for In {in_percent} %; available: {sorted(DFT_DATA)}")
    d = DFT_DATA[in_percent]
    cfg = copy.deepcopy(base) if base is not None else SIDPConfig()
    f = d.te_te_fraction if te_te_fraction is None else te_te_fraction
    cfg.device.layers = single_layer(f, cfg.device.thickness_cells)
    cfg.material.bond_energy = {"Te-Te": BondEnergy(d.icohp_TeTe_eV, icohp_std_eV),
                                "In-Te": BondEnergy(d.icohp_InTe_eV, icohp_std_eV if icohp_std_InTe_eV is None
                                                    else icohp_std_InTe_eV)}
    k = retention_factor(in_percent, retention_E0_eV, carrier)
    cfg.quench.R_interface_TeTe *= k
    cfg.quench.R_bulk_TeTe *= k
    cfg.name = f"In{in_percent:g}"
    return cfg.validate()


def bond_energy_for_te_te(te_te_fraction: float, icohp_std_eV: float = 0.4) -> Dict[str, BondEnergy]:
    """|ICOHP| table for a film region with the given Te-Te share: linear interpolation of the DFT means between the
    compositions with DFT models (by their Te-Te share), clamped outside them (no extrapolation)."""
    pts = sorted((d.te_te_fraction, d.icohp_TeTe_eV, d.icohp_InTe_eV) for d in DFT_DATA.values() if not d.extrapolated)
    f = [p[0] for p in pts]
    x = min(max(te_te_fraction, f[0]), f[-1])
    tete = float(np.interp(x, f, [p[1] for p in pts]))
    inte = float(np.interp(x, f, [p[2] for p in pts]))
    return {"Te-Te": BondEnergy(tete, icohp_std_eV), "In-Te": BondEnergy(inte, icohp_std_eV)}


def tri_layer_dft(te_te_interface: float, te_te_bulk: float, interface_cells: int = 3, total_cells: int = 30,
                  icohp_std_eV: float = 0.4):
    """:func:`sidp.config.tri_layer` with each layer carrying the DFT bond strengths of its own Te-Te share
    (:func:`bond_energy_for_te_te`). The retention factor stays the film's (set by ``composition_config``)."""
    from .config import tri_layer
    layers = tri_layer(te_te_interface, te_te_bulk, interface_cells, total_cells)
    for layer in layers:
        layer.bond_energy = bond_energy_for_te_te(layer.bond_fractions["Te-Te"], icohp_std_eV)
    return layers


#: Mushroom-cell reference (film 500 nm, bottom contact 100 nm), as sweep-style overrides for
#: :func:`sidp.sweep.make_config`; same as ``configs/mushroom_reference.yaml``.
MUSHROOM_REFERENCE = {
    "device.width_cells": 500,
    "device.be_width_cells": 100,
    "quench.normalize": True,
    "quench.R_interface_TeTe": 0.25,
    "quench.sigma_interface_nm": 8.0,
    "quench.R_bulk_TeTe": 0.1,
    "quench.sigma_bulk_nm": 3.0,
    "memory.screening_length_nm": 6.0,
    "comp.retention_E0_eV": 0.3,
}


def reference_config(in_percent: float, geometry: str = "pillar") -> SIDPConfig:
    """Reference configuration for one composition.

    ``geometry="pillar"``: the package defaults (100 x 30 nm pillar, the device type of the TED paper).
    ``geometry="mushroom"``: 500 nm film with a 100 nm bottom contact (:data:`MUSHROOM_REFERENCE`).
    ``in_percent=0`` gives pure Te (Te-Te share 1, In 6.3 % bond energies and charging energy).
    """
    from .sweep import make_config
    point = {"pillar": {}, "mushroom": MUSHROOM_REFERENCE}[geometry]
    return make_config(dict(point), in_percent)
