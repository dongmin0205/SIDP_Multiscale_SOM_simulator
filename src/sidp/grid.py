"""Device-scale defect grid: statistical projection of the DFT bond statistics."""
from __future__ import annotations

from dataclasses import dataclass
from typing import Optional

import numpy as np

from .config import DeviceConfig, MaterialConfig
from .constants import BOND_TYPES, INERT, IN_TE, TE_TE


@dataclass(frozen=True)
class DefectGrid:
    """Immutable defect landscape of one device.

    Attributes
    ----------
    bond : (ny, nx) int8
        Bond-type code per site (see :data:`sidp.constants.BOND_TYPES`).
    Ea_eV : (ny, nx) float
        Zero-field activation barrier per site. Inert sites hold ``inf``.
    a_m : float
        Localization length (cell edge) [m].
    mu_eV, sd_eV : (ny, nx) float, optional
        Per-site mean and std of the |ICOHP| distribution of the site's bond type, set only when a layer has its own
        ``bond_energy``. Re-formed bonds are drawn from these; None means the film-wide ``MaterialConfig.bond_energy``.
    """
    bond: np.ndarray
    Ea_eV: np.ndarray
    a_m: float
    mu_eV: Optional[np.ndarray] = None
    sd_eV: Optional[np.ndarray] = None

    @property
    def shape(self):
        return self.bond.shape

    @property
    def ny(self) -> int:
        return self.bond.shape[0]

    @property
    def nx(self) -> int:
        return self.bond.shape[1]

    @property
    def lateral_sites(self) -> int:
        """Sites per row (width, or width x depth in 3D)."""
        return int(np.prod(self.bond.shape[1:]))

    def fraction(self, bond_code: int) -> float:
        """Share of the sites with the given bond-type code."""
        return float(np.mean(self.bond == bond_code))

    def flipped(self) -> "DefectGrid":
        """Same device seen with TE and BE swapped (used for negative bias)."""
        f = (lambda x: None if x is None else x[::-1].copy())
        return DefectGrid(self.bond[::-1].copy(), self.Ea_eV[::-1].copy(), self.a_m, f(self.mu_eV), f(self.sd_eV))


def build_defect_grid(device: DeviceConfig, material: MaterialConfig,
                      rng: np.random.Generator) -> DefectGrid:
    """Sample a defect grid layer by layer.

    Each site independently receives a bond type with the layer's DFT bond
    fractions (no spatial correlation, as appropriate for an amorphous phase),
    then a barrier ``Ea = icohp_scale * |ICOHP|`` drawn from that bond type's
    Gaussian |ICOHP| distribution.
    """
    device.validate()
    material.validate()
    lateral = (device.width_cells,) if device.depth_cells == 1 else (device.width_cells, device.depth_cells)
    rows = []
    for layer in device.layers:
        p = layer.probabilities()
        rows.append(rng.choice(len(BOND_TYPES), size=(layer.thickness_cells,) + lateral, p=p))
    bond = np.vstack(rows).astype(np.int8)

    Ea = np.full(bond.shape, np.inf)
    if all(layer.bond_energy is None for layer in device.layers):
        for code, name in ((TE_TE, "Te-Te"), (IN_TE, "In-Te")):
            mask = bond == code
            be = material.bond_energy[name]
            icohp = rng.normal(be.mean_eV, be.std_eV, size=int(mask.sum()))
            Ea[mask] = material.icohp_scale * np.abs(icohp)
        assert np.all(np.isinf(Ea[bond == INERT]))
        return DefectGrid(bond=bond, Ea_eV=Ea, a_m=device.a_m)
    # Per-layer bond energies: per-site mean and std, then one draw per site.
    mu = np.zeros(bond.shape)
    sd = np.zeros(bond.shape)
    y = 0
    for layer in device.layers:
        table = layer.bond_energy or material.bond_energy
        sl = slice(y, y + layer.thickness_cells)
        for code, name in ((TE_TE, "Te-Te"), (IN_TE, "In-Te")):
            m = bond[sl] == code
            mu[sl][m] = table[name].mean_eV
            sd[sl][m] = table[name].std_eV
        y += layer.thickness_cells
    act = bond != INERT
    Ea[act] = material.icohp_scale * np.abs(mu[act] + sd[act] * rng.standard_normal(int(act.sum())))
    return DefectGrid(bond=bond, Ea_eV=Ea, a_m=device.a_m, mu_eV=mu, sd_eV=sd)


def rebond(grid: DefectGrid, broken: np.ndarray, material: MaterialConfig,
           rng: np.random.Generator, offset_std_eV: float = 0.0,
           bond_types=("Te-Te",), memory=None) -> DefectGrid:
    """Return a grid in which the sites in ``broken`` (activated during the
    last event and not quenched) of the given bond types have re-formed with a
    barrier freshly sampled from their own DFT distribution. Bond types and
    all other sites are unchanged.

    ``offset_std_eV``: one common random shift of the mean of every re-formed
    bond (local structural state of the re-quenched region).

    ``memory``: optional {bond type: rho}. A re-formed bond of that type keeps
    a fraction rho of its deviation from the mean (AR(1) step,
    x' = mu + rho (x - mu) + sqrt(1 - rho^2) sigma xi), which conserves the
    distribution but makes each reconfiguration a small distortion."""
    memory = memory or {}
    codes = {"Te-Te": TE_TE, "In-Te": IN_TE}
    Ea = None
    shift = rng.normal(0.0, offset_std_eV) if offset_std_eV > 0 else 0.0
    for name in bond_types:
        mask = broken & (grid.bond == codes[name])
        n = int(mask.sum())
        if n == 0:
            continue
        be = material.bond_energy[name]
        if Ea is None:
            Ea = grid.Ea_eV.copy()
        rho = float(memory.get(name, 0.0))
        if grid.mu_eV is None:
            mu, sd = be.mean_eV + shift, be.std_eV
        else:
            mu, sd = grid.mu_eV[mask] + shift, grid.sd_eV[mask]
        if rho > 0:
            x = grid.Ea_eV[mask] / material.icohp_scale
            new = mu + rho * (x - mu) + np.sqrt(1.0 - rho ** 2) * sd * rng.standard_normal(n)
        elif grid.mu_eV is None:
            new = rng.normal(mu, sd, size=n)
        else:
            new = mu + sd * rng.standard_normal(n)
        Ea[mask] = material.icohp_scale * np.abs(new)
    if Ea is None:
        return grid
    return DefectGrid(bond=grid.bond, Ea_eV=Ea, a_m=grid.a_m, mu_eV=grid.mu_eV, sd_eV=grid.sd_eV)


def swap_rebond(grid: DefectGrid, broken: np.ndarray, rng: np.random.Generator,
                bond_types=("Te-Te",)) -> DefectGrid:
    """Like :func:`rebond`, but the broken sites exchange their barriers with
    the same number of randomly chosen sites of the same bond type. The set
    of barriers of each type (hence their distribution) is conserved exactly."""
    for name in bond_types[1:]:
        grid = swap_rebond(grid, broken, rng, (name,))
    te = grid.bond == {"Te-Te": TE_TE, "In-Te": IN_TE}[bond_types[0]]
    src = np.flatnonzero(broken & te)
    if src.size == 0:
        return grid
    pool = np.flatnonzero(te & ~broken)
    if pool.size == 0:
        return grid
    dst = rng.choice(pool, size=min(src.size, pool.size), replace=False)
    src = rng.permutation(src)[:dst.size]
    Ea = grid.Ea_eV.copy().ravel()
    a, b = Ea[src].copy(), Ea[dst].copy()
    Ea[dst] = a
    Ea[src] = b
    return DefectGrid(bond=grid.bond, Ea_eV=Ea.reshape(grid.shape), a_m=grid.a_m, mu_eV=grid.mu_eV, sd_eV=grid.sd_eV)
