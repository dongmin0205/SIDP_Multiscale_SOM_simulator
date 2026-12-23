import numpy as np

from sidp.compositions import composition_config
from sidp.device import SIDPDevice


def test_switch_seed_keeps_map_changes_switching():
    cfg = composition_config(11.0)
    a = SIDPDevice(cfg, 5)
    b = SIDPDevice(cfg, 5, switch_seed=1)
    c = SIDPDevice(cfg, 5, switch_seed=2)
    assert (a.grid.bond == b.grid.bond).all() and np.array_equal(a.grid.Ea_eV, b.grid.Ea_eV)
    for d in (b, c):
        d.form()
    vb = [b.write(+1).vth for _ in range(8)]
    vc = [c.write(+1).vth for _ in range(8)]
    assert vb != vc
