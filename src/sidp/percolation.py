"""Percolation between the electrodes (TED Sec. II-C, Fig. 4(c))."""
from __future__ import annotations

from collections import deque
from typing import Optional

import numpy as np
from scipy import ndimage

#: 4-connectivity: two active sites conduct when they share an edge.
_STRUCTURES = {n: ndimage.generate_binary_structure(n, 1) for n in (2, 3)}


def spans(active: np.ndarray, top_contact=None, bottom_contact=None) -> bool:
    """True if an edge-connected cluster of active sites touches both the
    top (row 0) and the bottom (last row) of the film. ``top_contact`` /
    ``bottom_contact``: optional boolean masks of the electrode contact on
    those rows (default: the full row)."""
    t = active[0] if top_contact is None else active[0] & top_contact
    b = active[-1] if bottom_contact is None else active[-1] & bottom_contact
    if not t.any() or not b.any():
        return False
    labels, n = ndimage.label(active, structure=_STRUCTURES[active.ndim])
    if n == 0:
        return False
    top = np.unique(labels[0][t])
    bottom = np.unique(labels[-1][b])
    return np.intersect1d(top, bottom, assume_unique=True).size > 0


def shortest_path(active: np.ndarray, top_contact=None, bottom_contact=None) -> Optional[np.ndarray]:
    """Shortest TE-to-BE chain of active sites (breadth-first search over
    face-sharing neighbours; works for 2D and 3D grids).

    Returns a boolean mask of the path, or ``None`` if the film does not
    percolate. Ties are broken deterministically (first start site in C
    order, then the neighbour order along axis 0, 1, ...).
    """
    shape = active.shape
    flat = active.ravel()
    strides = np.cumprod((1,) + shape[:0:-1])[::-1]       # C-order strides in sites
    n = flat.size
    parent = -np.ones(n, dtype=np.int64)
    seen = np.zeros(n, dtype=bool)
    q: deque = deque()
    start = active[0] if top_contact is None else active[0] & top_contact
    for k in np.flatnonzero(start):
        seen[k] = True
        q.append(int(k))
    last_row_start = (shape[0] - 1) * int(strides[0])
    end = -1
    while q:
        k = q.popleft()
        if k >= last_row_start and (bottom_contact is None
                                    or bottom_contact.ravel()[k - last_row_start]):
            end = k
            break
        rem = k
        for ax in range(len(shape)):
            idx, rem = divmod(rem, int(strides[ax]))
            for d in (-1, 1):
                ni = idx + d
                if 0 <= ni < shape[ax]:
                    nk = k + d * int(strides[ax])
                    if flat[nk] and not seen[nk]:
                        seen[nk] = True
                        parent[nk] = k
                        q.append(nk)
    if end < 0:
        return None
    path = np.zeros(n, dtype=bool)
    k = end
    while k >= 0:
        path[k] = True
        k = parent[k]
    return path.reshape(shape)


def laplace_field(ny: int, nx: int, a_m: float, be_contact: np.ndarray) -> np.ndarray:
    """|E| [V/m] per site for 1 V between a full-width top electrode (row 0
    side, +1 V) and a bottom contact on the columns of ``be_contact`` (0 V).
    The rest of the bottom face and the side walls are insulating (zero
    normal field). 5-point finite differences on the site centres; the
    electrode faces lie half a cell outside the first/last rows."""
    from scipy.sparse import lil_matrix
    from scipy.sparse.linalg import spsolve
    n = ny * nx
    A = lil_matrix((n, n))
    rhs = np.zeros(n)
    idx = lambda i, j: i * nx + j
    for i in range(ny):
        for j in range(nx):
            k = idx(i, j)
            diag = 0.0
            for di, dj in ((-1, 0), (1, 0), (0, -1), (0, 1)):
                ii, jj = i + di, j + dj
                if 0 <= ii < ny and 0 <= jj < nx:
                    A[k, idx(ii, jj)] = 1.0
                    diag -= 1.0
                elif ii < 0:                       # top electrode face, phi = 1
                    diag -= 2.0
                    rhs[k] -= 2.0
                elif ii >= ny and be_contact[j]:   # bottom contact face, phi = 0
                    diag -= 2.0
                # else: insulating wall, zero flux (no term)
            A[k, k] = diag
    phi = spsolve(A.tocsr(), rhs).reshape(ny, nx)
    top = np.vstack([2.0 - phi[:1], phi, np.where(be_contact, -phi[-1:], phi[-1:])])
    Ey = (top[2:] - top[:-2]) / (2.0 * a_m)
    padded = np.hstack([phi[:, :1], phi, phi[:, -1:]])
    Ex = (padded[:, 2:] - padded[:, :-2]) / (2.0 * a_m)
    return np.hypot(Ex, Ey)
