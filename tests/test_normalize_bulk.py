import numpy as np

from sidp.config import QuenchConfig
from sidp.quench import select_quenched, TE_TE


def _setup(width):
    bond = np.full((30, width), TE_TE)
    active = np.ones_like(bond, dtype=bool)
    path = np.zeros_like(active)
    path[:, width // 2] = True
    return bond, active, path


def test_normalize_bulk_scales_with_area():
    n = {}
    for w in (50, 200):
        bond, active, path = _setup(w)
        cfg = QuenchConfig(normalize=False, normalize_bulk=True, R_interface_TeTe=0.0, R_bulk_TeTe=0.1,
                           te_cluster_threshold=None)
        q = select_quenched(bond, active, path, +1, cfg, 1.0, np.random.default_rng(0))
        n[w] = q.sum()
    assert n[200] > 2 * n[50]


def test_normalize_bulk_none_follows_normalize():
    bond, active, path = _setup(100)
    a = QuenchConfig(normalize=False, R_bulk_TeTe=0.1, te_cluster_threshold=None)
    b = QuenchConfig(normalize=False, normalize_bulk=False, R_bulk_TeTe=0.1, te_cluster_threshold=None)
    qa = select_quenched(bond, active, path, +1, a, 1.0, np.random.default_rng(3))
    qb = select_quenched(bond, active, path, +1, b, 1.0, np.random.default_rng(3))
    assert (qa == qb).all()
