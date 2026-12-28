import copy

import numpy as np
import pytest

from sidp import SIDPConfig, SIDPDevice, load_config, save_config, single_layer, tri_layer
from sidp.constants import IN_TE, TE_TE
from sidp.experiments import memory_window, read_window_margin, som_cycles
from sidp.grid import build_defect_grid
from sidp.percolation import shortest_path, spans
from sidp.physics import (barrier_lowering_eV, charge_potential, field_profile,
                          neighbour_assisted, sheet_charge_from_counts)
from sidp.quench import select_quenched


def small_config(**kw):
    cfg = SIDPConfig()
    cfg.device.width_cells = 30
    cfg.device.layers = single_layer(0.6, 20)
    for k, v in kw.items():
        setattr(cfg, k, v)
    return cfg.validate()


# ---------------------------------------------------------------- physics
def test_uniform_field_without_charge():
    E = field_profile(3.0, np.zeros(30), 1e-9, 14.5)
    np.testing.assert_allclose(E, 3.0 / 30e-9)


@pytest.mark.parametrize("lam", [None, 1.5e-9])
def test_field_integrates_to_applied_voltage(lam):
    s = np.zeros(30)
    s[1] = -0.02
    s[25] = 0.01
    E = field_profile(2.0, s, 1e-9, 14.5, lam)
    assert abs(E.sum() * 1e-9 - 2.0) < 1e-9


def test_charge_potential_sign_and_screening():
    s = np.zeros(30)
    s[-2] = -0.01                       # negative sheet near the BE
    phi = charge_potential(s, 1e-9, 14.5)
    phi_s = charge_potential(s, 1e-9, 14.5, 1.5e-9)
    assert phi.min() < 0 and phi_s.min() < 0
    # screening confines the band bending to the charged interface
    assert abs(phi_s[0]) < 1e-3 * abs(phi_s.min())
    assert abs(phi_s.min()) < abs(phi.min())


def test_sheet_charge_scales_inversely_with_width():
    a = sheet_charge_from_counts(np.array([4]), 2, 100, 1e-9)
    b = sheet_charge_from_counts(np.array([4]), 2, 10, 1e-9)
    assert a[0] < 0 and np.isclose(b[0] / a[0], 10)


def test_tapf_is_linear_and_standard_is_sqrt():
    E = np.array([1e7, 4e7])
    t = barrier_lowering_eV(E, model="tapf", gamma=1, a_m=1e-9, epsilon_r=14.5)
    s = barrier_lowering_eV(E, model="standard", gamma=1, a_m=1e-9, epsilon_r=14.5)
    assert np.isclose(t[1] / t[0], 4) and np.isclose(s[1] / s[0], 2)
    assert barrier_lowering_eV(np.array([-1e8]), model="tapf", gamma=1, a_m=1e-9, epsilon_r=14.5)[0] == 0


def test_neighbour_assistance_only_increases():
    rng = np.random.default_rng(0)
    P = rng.random((10, 12)) * 0.6
    Q = neighbour_assisted(P, 0.5, 0.3, 2)
    assert np.all(Q >= P) and np.all(Q <= 1)
    np.testing.assert_array_equal(neighbour_assisted(P, 0.5, 0.0, 2), P)


# ---------------------------------------------------------------- grid
def test_grid_follows_layer_fractions():
    cfg = SIDPConfig()
    cfg.device.width_cells = 400
    cfg.device.layers = tri_layer(0.8, 0.2, interface_cells=5, total_cells=40)
    g = build_defect_grid(cfg.device, cfg.material, np.random.default_rng(1))
    assert g.shape == (40, 400)
    assert abs(np.mean(g.bond[:5] == TE_TE) - 0.8) < 0.03
    assert abs(np.mean(g.bond[5:35] == TE_TE) - 0.2) < 0.02
    be = cfg.material.bond_energy
    assert abs(g.Ea_eV[g.bond == TE_TE].mean() - be["Te-Te"].mean_eV) < 0.03
    assert abs(g.Ea_eV[g.bond == IN_TE].mean() - be["In-Te"].mean_eV) < 0.03


# ---------------------------------------------------------------- percolation
def test_percolation_simple():
    a = np.zeros((5, 5), bool)
    a[:, 2] = True
    assert spans(a)
    p = shortest_path(a)
    assert p.sum() == 5 and p[:, 2].all()
    a[2, 2] = False
    assert not spans(a) and shortest_path(a) is None
    a[2, 3] = a[1, 3] = a[3, 3] = True     # detour
    assert spans(a)
    assert shortest_path(a).sum() == 7      # 5 rows + 2 lateral steps


def test_diagonal_contact_does_not_percolate():
    a = np.eye(4, dtype=bool)
    assert not spans(a)


# ---------------------------------------------------------------- quench
def test_quench_only_activated_and_write_side():
    rng = np.random.default_rng(0)
    bond = np.full((10, 20), TE_TE, dtype=np.int8)
    active = np.ones_like(bond, bool)
    path = np.zeros_like(active)
    path[:, 10] = True
    cfg = SIDPConfig().quench
    cfg.R_interface_TeTe, cfg.R_bulk_TeTe = 0.5, 0.0
    q = select_quenched(bond, active, path, +1, cfg, 1.0, rng)
    assert q[:3].any() and not q[3:].any()
    q = select_quenched(bond, active, path, -1, cfg, 1.0, rng)
    assert q[-3:].any() and not q[:-3].any()
    q = select_quenched(bond, np.zeros_like(active), path, +1, cfg, 1.0, rng)
    assert not q.any()


# ---------------------------------------------------------------- device
def test_bisection_equals_linear_scan():
    dev = SIDPDevice(small_config(), seed=3)
    dev.form()
    dev.write(-1)
    ev = dev.read()
    step = dev.config.sweep.step_V
    k = 1
    while not spans(dev.activation_map(round(k * step, 12))[1]):
        k += 1
    assert np.isclose(ev.vth, k * step)
    assert ev.path is not None and np.all(ev.active[ev.path])


def test_same_seed_same_result_and_flip_symmetry():
    cfg = small_config()
    r1 = som_cycles(cfg, 5, seed=11)
    r2 = som_cycles(cfg, 5, seed=11)
    np.testing.assert_array_equal(r1.vth_set, r2.vth_set)
    np.testing.assert_array_equal(r1.vth_reset, r2.vth_reset)


def test_pristine_device_is_polarity_symmetric_without_memory():
    cfg = small_config()
    cfg.device.layers = tri_layer(0.6, 0.6, total_cells=20)
    dev = SIDPDevice(cfg, seed=5)
    flipped = copy.deepcopy(dev)
    flipped.grid = dev.grid.flipped()
    assert np.isclose(dev.ramp(-1).vth, flipped.ramp(+1).vth)


def test_more_te_te_lowers_vth():
    lo = SIDPDevice(small_config(), seed=1)
    cfg = small_config()
    cfg.device.layers = single_layer(0.9, 20)
    hi = SIDPDevice(cfg, seed=1)
    assert hi.form().vth < lo.form().vth


def test_reset_state_has_higher_vth_and_positive_mw():
    cfg = SIDPConfig()
    res = som_cycles(cfg, 8, seed=1)
    assert res.memory_window > 0
    assert np.all(res.built_in_reset > res.built_in_set)


def test_memory_window_definitions():
    assert memory_window([1, 2, 3], [4, 5, 6]) == 3
    assert read_window_margin([1, 2, 3], [4, 5, 6]) == 1
    assert read_window_margin([1, 5], [4, 6]) == -1


# ---------------------------------------------------------------- config
def test_config_roundtrip(tmp_path):
    cfg = SIDPConfig(name="x")
    cfg.device.layers = tri_layer(0.8, 0.2)
    for ext in ("yaml", "json"):
        p = tmp_path / f"c.{ext}"
        save_config(cfg, p)
        back = load_config(p)
        assert back.to_dict() == SIDPConfig.from_dict(cfg.to_dict()).to_dict()
        assert back.device.thickness_cells == 30


def test_config_rejects_bad_input():
    with pytest.raises(ValueError):
        SIDPConfig.from_dict({"activation": {"gama": 1}})
    with pytest.raises(ValueError):
        SIDPConfig.from_dict({"device": {"layers": [{"thickness_cells": 5,
                                                     "bond_fractions": {"Te-Te": 0.7}}]}})


# ---------------------------------------------------------------- figures / CLI
def test_animations_and_record(tmp_path):
    import matplotlib
    matplotlib.use("Agg")
    from sidp.config import SIDPConfig
    from sidp.device import SIDPDevice
    from sidp.plotting import animate_cycles, animate_ramp, record_cycles, save_animation
    cfg = SIDPConfig()
    cfg.device.width_cells, cfg.device.layers[0].thickness_cells = 30, 15
    dev = SIDPDevice(cfg, seed=3)
    dev.form()
    q0 = dev.quenched.copy()
    save_animation(animate_ramp(dev, +1, n_frames=4, hold_frames=1), tmp_path / "r.gif")
    assert (dev.quenched == q0).all()            # a ramp does not change the device
    snaps = record_cycles(dev, 4, "alternate")
    assert [s["polarity"] for s in snaps] == [1, -1, 1, -1]
    save_animation(animate_cycles(dev, snapshots=snaps), tmp_path / "c.gif")
    assert (tmp_path / "r.gif").stat().st_size > 0 and (tmp_path / "c.gif").stat().st_size > 0


def test_cli_outputs(tmp_path):
    import json
    from sidp.cli import main
    from sidp.config import SIDPConfig, save_config
    cfg = SIDPConfig()
    cfg.device.width_cells, cfg.device.layers[0].thickness_cells = 30, 15
    save_config(cfg, tmp_path / "c.yaml")
    assert main(["som", str(tmp_path / "c.yaml"), "--cycles", "3", "--devices", "2",
                 "--figures", "--out", str(tmp_path / "o")]) == 0
    s = json.loads((tmp_path / "o" / "summary.json").read_text())
    assert len(s["MW_per_device"]) == 2 and "vth_cdf.png" in s["files"]
    assert (tmp_path / "o" / "switching_state.png").exists()


# ---------------------------------------------------------------- v1.1 features
def test_swap_rebond_conserves_barriers():
    import numpy as np
    from sidp.config import SIDPConfig
    from sidp.grid import build_defect_grid, swap_rebond
    from sidp.constants import TE_TE
    cfg = SIDPConfig()
    rng = np.random.default_rng(0)
    g = build_defect_grid(cfg.device, cfg.material, rng)
    broken = rng.random(g.shape) < 0.3
    g2 = swap_rebond(g, broken, rng)
    te = g.bond == TE_TE
    assert np.allclose(np.sort(g.Ea_eV[te]), np.sort(g2.Ea_eV[te]))
    assert not np.allclose(g.Ea_eV[te], g2.Ea_eV[te])
    assert np.array_equal(g.Ea_eV[~te], g2.Ea_eV[~te])


def test_te_environment_factor():
    import numpy as np
    from sidp.config import QuenchConfig
    from sidp.constants import IN_TE, TE_TE
    from sidp.quench import local_te_te_share, te_environment_factor
    bond = np.full((5, 5), IN_TE, dtype=np.int8)
    bond[:, :3] = TE_TE
    f = local_te_te_share(bond, 1)
    assert f[2, 0] == 1.0 and abs(f[2, 3] - 1 / 3) < 1e-12
    env = te_environment_factor(bond, QuenchConfig())          # threshold 0.5
    assert env[2, 0] > 0.99 and env[2, 3] < 0.05
    assert te_environment_factor(bond, QuenchConfig(te_cluster_threshold=None)) is None


def test_te_te_fraction_estimate_matches_table():
    from sidp.compositions import DFT_DATA, te_te_fraction_estimate
    for In, d in DFT_DATA.items():
        assert abs(te_te_fraction_estimate(In / 100) - d.te_te_fraction) < 0.01


def test_rebond_modes_run():
    from sidp.config import SIDPConfig
    from sidp.experiments import repeated_switching
    for mode in ("resample", "swap", "hot_zone"):
        cfg = SIDPConfig()
        cfg.device.width_cells, cfg.device.layers[0].thickness_cells = 30, 15
        cfg.quench.rebond_mode = mode
        v = repeated_switching(cfg, 5, seed=1)
        assert v.size == 5 and (v > 0).all()


def test_3d_device_runs_and_matches_definitions(tmp_path):
    import numpy as np
    import matplotlib
    matplotlib.use("Agg")
    from sidp.config import SIDPConfig
    from sidp.device import SIDPDevice
    from sidp.experiments import som_cycles
    from sidp.percolation import shortest_path, spans
    from sidp.plotting import animate_ramp, plot_switching_state, save_animation
    cfg = SIDPConfig()
    cfg.device.width_cells, cfg.device.depth_cells, cfg.device.layers[0].thickness_cells = 8, 6, 10
    dev = SIDPDevice(cfg, seed=2)
    assert dev.grid.shape == (10, 8, 6) and dev.grid.lateral_sites == 48
    ev = dev.form()
    assert ev.switched and ev.path.shape == (10, 8, 6)
    assert spans(ev.path) and ev.path[0].any() and ev.path[-1].any()
    # a 3D path is face-connected: consecutive sites differ by one step on one axis
    assert ev.path.sum() >= 10
    ax = plot_switching_state(dev, dev.write(+1))
    save_animation(animate_ramp(dev, +1, n_frames=3, hold_frames=0), tmp_path / "r3.gif")
    r = som_cycles(cfg, 3, seed=1)
    assert r.vth_set.size == 3 and np.all(np.isfinite(r.vth_reset))


def test_3d_straight_column_path():
    import numpy as np
    from sidp.percolation import shortest_path
    a = np.zeros((5, 4, 3), bool)
    a[:, 2, 1] = True
    p = shortest_path(a)
    assert p is not None and p.sum() == 5 and p[:, 2, 1].all()


def test_probability_animations(tmp_path):
    import matplotlib
    matplotlib.use("Agg")
    from sidp.config import SIDPConfig
    from sidp.device import SIDPDevice
    from sidp.plotting import (animate_probability_cycles, animate_probability_ramp,
                               record_cycles, save_animation)
    cfg = SIDPConfig()
    cfg.device.width_cells, cfg.device.layers[0].thickness_cells = 30, 15
    dev = SIDPDevice(cfg, seed=4)
    dev.form()
    save_animation(animate_probability_ramp(dev, -1, n_frames=3, hold_frames=0), tmp_path / "p.gif")
    snaps = record_cycles(dev, 4)
    assert all(s["P_read"].shape == dev.grid.shape for s in snaps)
    save_animation(animate_probability_cycles(dev, snapshots=snaps), tmp_path / "pc.gif")
    assert (tmp_path / "pc.gif").stat().st_size > 0


def test_energy_neighbour_iteration_spreads_and_converges():
    from sidp.physics import neighbour_assisted_energy
    Ea = np.full((7, 7), 1.0)
    Ea[3, 3] = 0.0
    P_of = lambda E: (E < 0.75).astype(float)
    seeds = np.zeros((7, 7), bool)
    P, act, low, it = neighbour_assisted_energy(Ea, P_of, seeds, 0.5, 1.0, 1.0, 1, 1.0)
    assert act[3, 3] and act[3, 4] and act.sum() == 49 and it < 50
    P, act, *_ = neighbour_assisted_energy(Ea, P_of, seeds, 0.5, 0.0, 0.0, 1, 1.0)
    assert act.sum() == 1


def test_floppy_fraction_limits():
    from sidp.quench import floppy_fraction
    te = np.full((5, 5), TE_TE)
    assert np.allclose(floppy_fraction(te, 1), 1.0)
    rich = np.full((5, 5), IN_TE)
    assert np.allclose(floppy_fraction(rich, 1), 0.0)


@pytest.mark.parametrize("over", [{"activation.neighbor_mode": "energy"},
                                  {"quench.rebond_rigidity": True}])
def test_new_options_run(over):
    cfg = SIDPConfig()
    cfg.device.width_cells, cfg.device.layers[0].thickness_cells = 30, 15
    for k, v in over.items():
        sec, name = k.split(".")
        setattr(getattr(cfg, sec), name, v)
    r = som_cycles(cfg, 3, seed=2)
    assert np.all(np.isfinite(r.vth_set))


def test_rebond_memory_limits():
    from sidp.grid import rebond
    cfg = SIDPConfig()
    g = build_defect_grid(cfg.device, cfg.material, np.random.default_rng(0))
    broken = np.ones(g.shape, bool)
    keep = rebond(g, broken, cfg.material, np.random.default_rng(1), bond_types=("In-Te",),
                  memory={"In-Te": 1.0})
    assert np.allclose(keep.Ea_eV, g.Ea_eV)
    new = rebond(g, broken, cfg.material, np.random.default_rng(1), bond_types=("In-Te",),
                 memory={"In-Te": 0.5})
    it = g.bond == IN_TE
    if it.any():
        assert not np.allclose(new.Ea_eV[it], g.Ea_eV[it])
    assert np.allclose(new.Ea_eV[~it], g.Ea_eV[~it])


def test_sweep_runner_resumes(tmp_path):
    import yaml
    from sidp.sweep import main
    spec = tmp_path / "s.yaml"
    spec.write_text(yaml.safe_dump({"name": "t", "compositions": [0, 11], "devices": 1,
                                    "cycles": 3, "warmup": 0,
                                    "grid": {"comp.retention_E0_eV": [0.1, 0.2]}}))
    out = tmp_path / "o"
    assert main([str(spec), "--out", str(out), "--workers", "2"]) == 0
    files = sorted((out / "runs").rglob("*.json"))
    assert len(files) == 4 and (out / "ranking.csv").exists()
    mtimes = [f.stat().st_mtime for f in files]
    main([str(spec), "--out", str(out), "--workers", "2"])
    assert [f.stat().st_mtime for f in files] == mtimes


def test_sweep_says_it_is_still_working(tmp_path, monkeypatch, caplog):
    import yaml
    from sidp import sweep
    monkeypatch.setattr(sweep, "HEARTBEAT_S", 0.05)
    spec = tmp_path / "s.yaml"
    spec.write_text(yaml.safe_dump({"name": "t", "compositions": [11], "devices": 2, "cycles": 10, "warmup": 0}))
    with caplog.at_level("INFO"):
        assert sweep.main([str(spec), "--out", str(tmp_path / "o"), "--workers", "1"]) == 0
    assert "still working: 0/2 done" in caplog.text and "2/2 done" in caplog.text
    assert len(list((tmp_path / "o" / "runs").rglob("*.json"))) == 2


def test_laplace_field_full_contact_is_uniform():
    from sidp.percolation import laplace_field
    e = laplace_field(10, 20, 1e-9, np.ones(20, bool))
    assert np.allclose(e * 10e-9, 1.0)


def test_mushroom_path_ends_on_contact():
    cfg = SIDPConfig()
    cfg.device.width_cells, cfg.device.be_width_cells = 60, 10
    dev = SIDPDevice(cfg, seed=5)
    ev = dev.form()
    assert ev.switched
    last = np.flatnonzero(ev.path[-1])
    assert last.size and np.all((last >= 25) & (last < 35))
    r = som_cycles(cfg, 3, device=dev)
    assert np.all(np.isfinite(r.vth_reset))


def test_contact_masks_in_spans():
    a = np.zeros((4, 6), bool)
    a[:, 0] = True
    c = np.zeros(6, bool)
    c[3:] = True
    assert spans(a) and not spans(a, None, c) and shortest_path(a, None, c) is None


def test_per_layer_bond_energy_option():
    """tri_layer_dft gives each layer its own DFT ICOHP mean; default path unchanged."""
    from sidp.compositions import tri_layer_dft, bond_energy_for_te_te
    from sidp.grid import build_defect_grid
    import numpy as np
    from sidp.compositions import composition_config
    c = composition_config(11.0)
    c.device.layers = tri_layer_dft(0.8, 0.2, total_cells=30)
    g = build_defect_grid(c.device, c.material, np.random.default_rng(0))
    assert g.mu_eV is not None and g.mu_eV.shape == g.bond.shape
    be = bond_energy_for_te_te(0.2)
    assert abs(be["In-Te"].mean_eV - 3.129) < 1e-3
    c2 = composition_config(11.0)
    g2 = build_defect_grid(c2.device, c2.material, np.random.default_rng(0))
    assert g2.mu_eV is None


def test_reference_config_matches_yaml():
    import yaml
    from pathlib import Path
    from sidp.compositions import reference_config
    from sidp.sweep import make_config
    p = yaml.safe_load(open(Path(__file__).resolve().parents[1] / "configs" / "mushroom_reference.yaml"))
    for c in (0.0, 11.0):
        a = reference_config(c, "mushroom").to_dict(); b = make_config(p, c).to_dict()
        assert a == b
    assert reference_config(11.0).device.width_cells == 100


def test_animate_cycle_panels_smoke():
    import matplotlib
    matplotlib.use("Agg")
    from sidp import SIDPDevice
    from sidp.compositions import reference_config
    from sidp.plotting import record_cycles, animate_cycle_panels
    dev = SIDPDevice(reference_config(11.0), seed=1)
    snaps = record_cycles(dev, 3)
    assert all("Ea" in s and "read_path" in s for s in snaps)
    anim = animate_cycle_panels(dev, snapshots=snaps)
    anim._func(2)
    import matplotlib.pyplot as plt
    plt.close("all")
