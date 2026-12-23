"""Physics kernels: field profile, single-defect activation, neighbour assistance.

All functions are pure and vectorised over the grid.
"""
from __future__ import annotations

from typing import Optional

import numpy as np
from scipy import ndimage
from scipy.linalg import solve_banded

from .constants import EPS0, K_B_EV, Q_E


# --------------------------------------------------------------------------- #
# Electrostatics (TED Eq. 5)
# --------------------------------------------------------------------------- #
def charge_potential(sheet_charge: np.ndarray, a_m: float, epsilon_r: float,
                     screening_length_m: Optional[float] = None) -> np.ndarray:
    """Potential [V] at the row centres produced by the fixed charges alone,
    with both electrodes grounded (TED Eq. 5, band bending).

    Solves  phi'' - phi / lambda^2 = -rho / eps  on the row grid
    (rho_i = sheet_charge_i / a), with phi = 0 on the TE and BE faces.
    ``screening_length_m = None`` gives the unscreened Poisson equation.
    The value of ``phi`` next to an electrode is the built-in-potential shift
    that the quenched charge imposes on carriers injected from that electrode.
    """
    sigma = np.asarray(sheet_charge, dtype=float)
    n = sigma.size
    eps = epsilon_r * EPS0
    k2 = 0.0 if not screening_length_m else (a_m / screening_length_m) ** 2
    # tridiagonal: phi_{i-1} - (2 + k2) phi_i + phi_{i+1} = -rho_i a^2 / eps
    # Dirichlet 0 on the faces (half a cell from the first/last centre):
    # ghost value phi_{-1} = -phi_0  ->  diagonal of the end rows is -(3 + k2).
    diag = np.full(n, -(2.0 + k2))
    diag[0] -= 1.0
    diag[-1] -= 1.0
    ab = np.zeros((3, n))
    ab[0, 1:] = 1.0
    ab[1] = diag
    ab[2, :-1] = 1.0
    rhs = -sigma * a_m / eps
    if not np.any(rhs):
        return np.zeros(n)
    return solve_banded((1, 1), ab, rhs)


def field_profile(V: float, sheet_charge: np.ndarray, a_m: float, epsilon_r: float,
                  screening_length_m: Optional[float] = None) -> np.ndarray:
    """Electric field [V/m] in each row for an applied bias V (TE at +V).

    E = V / L + E_q, where E_q = -d(phi)/dy is the field of the quenched
    charge (:func:`charge_potential`). Positive E points from TE to BE.
    Without charge this is the uniform field V / L.
    """
    sigma = np.asarray(sheet_charge, dtype=float)
    n = sigma.size
    L = n * a_m
    phi = charge_potential(sigma, a_m, epsilon_r, screening_length_m)
    padded = np.concatenate(([-phi[0]], phi, [-phi[-1]]))   # ghost points (phi = 0 on faces)
    E_q = -(padded[2:] - padded[:-2]) / (2.0 * a_m)
    return V / L + E_q


def sheet_charge_from_counts(n_charged_per_row: np.ndarray, charge_per_defect: float,
                             width_cells: int, a_m: float) -> np.ndarray:
    """Areal charge density per row [C/m^2] from the number of charged sites.

    The simulated cross-section is a representative slice of the device, one
    localization length deep, so ``n`` charged sites in a row of ``width_cells``
    sites correspond to an areal density n / (width_cells * a^2). A smaller
    electrode (fewer columns) therefore gives a larger density per defect,
    which reproduces the ~1/A scaling of the band bending.
    Te2- dimers carry negative charge, hence the minus sign.
    """
    return -charge_per_defect * Q_E * np.asarray(n_charged_per_row, float) / (width_cells * a_m ** 2)


# --------------------------------------------------------------------------- #
# Activation (TED Eq. 1-3)
# --------------------------------------------------------------------------- #
def barrier_lowering_eV(E: np.ndarray, *, model: str, gamma: float, a_m: float,
                        epsilon_r: float) -> np.ndarray:
    """Field-induced barrier lowering [eV] for E >= 0 (no lowering for E < 0).

    * ``"tapf"``: trap-limited PF, gamma * E * dz / 2 with dz = a (E in V/m -> eV)
    * ``"standard"``: isolated-trap PF, gamma * sqrt(q E / (pi eps))
    """
    E = np.clip(np.asarray(E, float), 0.0, None)
    if model == "tapf":
        return gamma * E * a_m / 2.0
    if model == "standard":
        return gamma * np.sqrt(Q_E * E / (np.pi * epsilon_r * EPS0))
    raise ValueError(f"unknown barrier-lowering model {model!r}")


def activation_probability(Ea_eV: np.ndarray, E_row: np.ndarray, *, model: str, a_m: float,
                           epsilon_r: float, gamma: float, temperature_K: float,
                           nu0_Hz: float, dt_s: float) -> np.ndarray:
    """Single-defect activation probability within dt (Eq. 1-2).

    ``E_row`` is the field per row (shape (ny,)), broadcast across columns.
    """
    kT = K_B_EV * temperature_K
    lowering = barrier_lowering_eV(E_row, model=model, gamma=gamma, a_m=a_m,
                                   epsilon_r=epsilon_r)
    if np.shape(lowering) != np.shape(Ea_eV):          # per-row field
        lowering = lowering.reshape((-1,) + (1,) * (np.ndim(Ea_eV) - 1))
    Ea_eff = np.maximum(Ea_eV - lowering, 0.0)
    with np.errstate(over="ignore", under="ignore", invalid="ignore"):
        rate = nu0_Hz * np.exp(-Ea_eff / kT)
        P = -np.expm1(-rate * dt_s)
    P[~np.isfinite(Ea_eV)] = 0.0
    return P


def neighbour_kernel(radius: int, ndim: int = 2) -> np.ndarray:
    """(2r+1)^ndim kernel of ones with a zero centre: counts the neighbours within Chebyshev radius r."""
    k = np.ones((2 * radius + 1,) * ndim, dtype=np.int32)
    k[(radius,) * ndim] = 0
    return k


def decay_kernel(radius: int, xi_cells: float, ndim: int = 2) -> np.ndarray:
    """exp(-r / xi) for Euclidean distance r <= radius (cells), zero centre."""
    ax = np.arange(-radius, radius + 1)
    grids = np.meshgrid(*([ax] * ndim), indexing="ij")
    r = np.sqrt(sum(g.astype(float) ** 2 for g in grids))
    k = np.where(r <= radius + 1e-9, np.exp(-r / xi_cells), 0.0)
    k[(radius,) * ndim] = 0.0
    return k


def neighbour_assisted_energy(Ea_eV: np.ndarray, P_of: "callable", seeds: np.ndarray,
                              p_threshold: float, eps_eV: float, seed_eps_eV: float,
                              radius: int, xi_cells: float, max_iter: int = 50):
    """Energy-based, distance-decaying neighbour assistance, iterated to a
    self-consistent active set.

    ``P_of(Ea)`` returns the single-defect probability for a barrier map.
    Each active site j lowers the barrier of site i by eps * exp(-r_ij/xi);
    quenched seeds (always active) use ``seed_eps_eV``. Activation is
    monotonic, so the iteration only adds sites and converges.
    Returns (P, active, lowering_eV, iterations).
    """
    k = decay_kernel(radius, xi_cells, Ea_eV.ndim)
    seed_term = seed_eps_eV * ndimage.correlate(seeds.astype(float), k, mode="constant") if seeds.any() else 0.0
    P = P_of(Ea_eV)
    P[seeds] = 1.0
    active = P > p_threshold
    low = np.zeros(Ea_eV.shape)
    for it in range(1, max_iter + 1):
        others = (active & ~seeds).astype(float)
        low = eps_eV * ndimage.correlate(others, k, mode="constant") + seed_term
        P = P_of(Ea_eV - low)
        P[seeds] = 1.0
        new = P > p_threshold
        if np.array_equal(new, active):
            break
        active = new
    return P, active, low, it


def neighbour_assisted(P: np.ndarray, p_threshold: float, beta: float, radius: int) -> np.ndarray:
    """Neighbour-assisted activation (Eq. 3).

    Each already-active neighbour (P > p_threshold) within a Chebyshev radius
    multiplies the site's probability by exp(beta):
    P' = min(P * exp(beta * n_active), 1).
    """
    if radius == 0 or beta == 0:
        return P.copy()
    active = (P > p_threshold).astype(np.int32)
    n_active = ndimage.correlate(active, neighbour_kernel(radius, P.ndim), mode="constant", cval=0)
    return np.minimum(P * np.exp(beta * n_active), 1.0)
