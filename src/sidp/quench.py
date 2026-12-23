"""Quenched-defect selection after bias removal (TED Eq. 4, Fig. 4(d))."""
from __future__ import annotations

import numpy as np
from scipy import ndimage

from .config import QuenchConfig
from .constants import IN_TE, TE_TE
from .constants import INERT as INERT_CODE


def path_distance_nm(path: np.ndarray, a_nm: float) -> np.ndarray:
    """Euclidean distance of every site to the nearest percolation-path site [nm]."""
    if not path.any():
        return np.zeros(path.shape)
    return ndimage.distance_transform_edt(~path) * a_nm


def local_te_te_share(bond: np.ndarray, radius: int) -> np.ndarray:
    """Te-Te share of the (2r+1)^2 neighbourhood of every site (edges use
    only the sites inside the film)."""
    if radius <= 0:
        return (bond == TE_TE).astype(float)
    k = np.ones((2 * radius + 1,) * bond.ndim)
    te = ndimage.correlate((bond == TE_TE).astype(float), k, mode="constant")
    n = ndimage.correlate(np.ones(bond.shape), k, mode="constant")
    return te / n


def floppy_fraction(bond: np.ndarray, radius: int) -> np.ndarray:
    """Local floppy-mode fraction normalised to pure Te (1 = Te, 0 = rigid).

    s = In-Te share of the bonded sites in the (2r+1)^d window,
    x = s / (4 - s) (bond counting with In 4-fold, Te 2-fold),
    <r> = 2 + 2x, f = max(0, 2 - 5<r>/6) / (1/3).
    """
    k = np.ones((2 * radius + 1,) * bond.ndim)
    in_te = ndimage.correlate((bond == IN_TE).astype(float), k, mode="constant")
    bonded = ndimage.correlate((bond != INERT_CODE).astype(float), k, mode="constant")
    s = np.divide(in_te, bonded, out=np.zeros_like(in_te), where=bonded > 0)
    x = s / (4.0 - s)
    r = 2.0 + 2.0 * x
    return np.clip((2.0 - 5.0 * r / 6.0) * 3.0, 0.0, 1.0)


def te_environment_factor(bond: np.ndarray, cfg: QuenchConfig):
    """Multiplier of the Te-Te quench probability from the local Te-Te share
    (see :class:`sidp.config.QuenchConfig`); None when disabled."""
    if cfg.te_cluster_exponent <= 0 and cfg.te_cluster_threshold is None:
        return None
    f = local_te_te_share(bond, cfg.te_cluster_range)
    env = np.ones_like(f)
    if cfg.te_cluster_exponent > 0:
        env *= f ** cfg.te_cluster_exponent
    if cfg.te_cluster_threshold is not None:
        env *= 1.0 / (1.0 + np.exp(-(f - cfg.te_cluster_threshold) / cfg.te_cluster_width))
    return env


def _sample(candidates: np.ndarray, dist_nm: np.ndarray, R: float, sigma_nm: float,
            rng: np.random.Generator, normalize: bool = True,
            env: np.ndarray = None) -> np.ndarray:
    """Quench a subset of ``candidates``.

    normalize=True : P = clip(R * w / <w>, 0, 1)  (Eq. 4; on average a fraction R
                     of the candidates is quenched, so N_Q scales with area)
    normalize=False: P = R * w                     (R is the probability on the
                     path; N_Q is set by the filament, independent of area)
    """
    out = np.zeros(candidates.shape, dtype=bool)
    idx = np.flatnonzero(candidates)
    if idx.size == 0 or R <= 0:
        return out
    w = np.exp(-dist_nm.ravel()[idx] ** 2 / (2.0 * sigma_nm ** 2))
    if normalize:
        w_mean = w.mean()
        p = np.clip(R * w / w_mean, 0.0, 1.0) if w_mean > 0 else np.full(idx.size, min(R, 1.0))
    else:
        p = np.clip(R * w, 0.0, 1.0)
    if env is not None:
        p = p * env.ravel()[idx]
    keep = rng.random(idx.size) < p
    out.ravel()[idx[keep]] = True
    return out


def select_quenched(bond: np.ndarray, active: np.ndarray, path: np.ndarray, polarity: int,
                    cfg: QuenchConfig, a_nm: float, rng: np.random.Generator,
                    be_contact: np.ndarray = None) -> np.ndarray:
    """Return the mask of defects that stay quenched after a write event.

    Parameters
    ----------
    bond : bond-type codes of the device
    active : sites active at the moment of threshold switching
    path : percolation path of that event
    polarity : +1 for a positive write (TE biased), -1 for a negative write
    """
    ny = bond.shape[0]
    n = cfg.interface_cells
    rows = np.arange(ny).reshape((-1,) + (1,) * (bond.ndim - 1))
    top = rows < n
    bottom = rows >= ny - n
    if be_contact is not None:
        # Mushroom cell: the BE interface exists only above the contact; the
        # bottom rows beyond it face the insulator and are treated as bulk.
        bottom = bottom & be_contact.reshape((1, -1))
    write_side = top if polarity > 0 else bottom

    d = path_distance_nm(path, a_nm)
    te = active & (bond == TE_TE)
    in_te = active & (bond == IN_TE)

    env = te_environment_factor(bond, cfg)
    q = _sample(te & write_side, d, cfg.R_interface_TeTe, cfg.sigma_interface_nm, rng, cfg.normalize, env)
    nb = cfg.normalize if cfg.normalize_bulk is None else cfg.normalize_bulk
    q |= _sample(te & ~top & ~bottom, d, cfg.R_bulk_TeTe, cfg.sigma_bulk_nm, rng, nb, env)
    # Te-Te at the opposite interface relaxes completely (no quenching there).
    q |= _sample(in_te, d, cfg.R_InTe, cfg.sigma_bulk_nm, rng, cfg.normalize)
    return q
