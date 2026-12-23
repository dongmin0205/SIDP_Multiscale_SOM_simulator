"""Figures. Every function draws on a given (or new) Axes and returns it;
nothing is shown or saved implicitly."""
from __future__ import annotations

from typing import Dict, Optional, Sequence

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import ListedColormap

from .constants import IN_TE, TE_TE

BOND_COLORS = {"Te-Te": "#d62728", "In-Te": "#1f77b4", "inert": "#7f7f7f"}


def _slice(a):
    """2D view of a site array: 3D grids are cut at the middle of the depth axis."""
    a = np.asarray(a)
    return a[..., a.shape[2] // 2] if a.ndim == 3 else a


def _proj(m):
    """2D view of a site mask: 3D masks are projected along the depth axis."""
    m = np.asarray(m)
    return m.any(axis=2) if m.ndim == 3 else m


def _ax(ax):
    return ax if ax is not None else plt.subplots(figsize=(6, 2.6))[1]


def _extent(shape, a_nm):
    ny, nx = shape
    return (0, nx * a_nm, ny * a_nm, 0)


def plot_defect_grid(grid, ax=None, a_nm: float = 1.0):
    """Bond type of every site (TE at the top)."""
    ax = _ax(ax)
    cmap = ListedColormap([BOND_COLORS["Te-Te"], BOND_COLORS["In-Te"], BOND_COLORS["inert"]])
    ax.imshow(_slice(grid.bond), cmap=cmap, vmin=0, vmax=2, interpolation="nearest",
              extent=_extent(grid.shape[:2], a_nm), aspect="auto")
    ax.set_xlabel("lateral position (nm)")
    ax.set_ylabel("depth from TE (nm)")
    from matplotlib.patches import Patch
    ax.legend(handles=[Patch(color=BOND_COLORS[k], label=k) for k in ("Te-Te", "In-Te")],
              loc="upper right", fontsize=8, framealpha=0.9)
    return ax


def plot_bond_strength(grid, ax=None, a_nm: float = 1.0):
    """Activation barrier Ea of every site."""
    ax = _ax(ax)
    Ea = _slice(np.where(np.isfinite(grid.Ea_eV), grid.Ea_eV, np.nan))
    im = ax.imshow(Ea, cmap="viridis", interpolation="nearest",
                   extent=_extent(grid.shape[:2], a_nm), aspect="auto")
    plt.colorbar(im, ax=ax, label="Ea (eV)")
    ax.set_xlabel("lateral position (nm)")
    ax.set_ylabel("depth from TE (nm)")
    return ax


def plot_switching_state(device, event, ax=None):
    """Active sites, quenched seeds and the percolation path of one event."""
    ax = _ax(ax)
    a_nm = device.config.device.localization_length_nm
    img = _state_image(device.grid.bond, event.active, device.quenched, event.path)
    cmap = ListedColormap(["#f2f2f2", "#9ecae1", "#fcae91", "#6a3d9a", "#000000"])
    ax.imshow(img, cmap=cmap, vmin=0, vmax=4, interpolation="nearest",
              extent=_extent(img.shape, a_nm), aspect="auto")
    from matplotlib.patches import Patch
    labels = ["active In-Te", "active Te-Te", "quenched", "percolation path"]
    ax.legend(handles=[Patch(color=c, label=l) for c, l in zip(cmap.colors[1:], labels)],
              loc="upper center", bbox_to_anchor=(0.5, -0.25), ncol=4, fontsize=8, frameon=False)
    title = "no switching" if event.vth is None else f"V_th = {event.vth:.2f} V"
    ax.set_title(f"{'+' if event.polarity > 0 else '-'} polarity, {title}")
    ax.set_xlabel("lateral position (nm)")
    ax.set_ylabel("depth from TE (nm)")
    return ax


def plot_vth_cdf(samples: Dict[str, Sequence[float]], ax=None, colors: Optional[Dict[str, str]] = None):
    """Cumulative distributions of V_th (one curve per label)."""
    ax = _ax(ax)
    for label, v in samples.items():
        v = np.sort(np.asarray(v, float))
        v = v[np.isfinite(v)]
        p = (np.arange(1, v.size + 1) - 0.5) / v.size
        kw = {"color": colors[label]} if colors and label in colors else {}
        ax.plot(v, 100 * p, marker="o", ms=3, lw=1.2, label=label, **kw)
    ax.set_xlabel("V_th (V)")
    ax.set_ylabel("cumulative probability (%)")
    ax.legend(frameon=False)
    return ax


def plot_vth_box(groups: Dict[str, Sequence[float]], ax=None):
    """Box plot of V_th per group (e.g. per composition)."""
    ax = _ax(ax)
    labels = list(groups)
    ax.boxplot([np.asarray(groups[k], float) for k in labels], tick_labels=labels, showfliers=False)
    for i, k in enumerate(labels, start=1):
        v = np.asarray(groups[k], float)
        ax.scatter(np.full(v.size, i) + np.random.default_rng(0).uniform(-0.12, 0.12, v.size),
                   v, s=6, alpha=0.5, color="k")
    ax.set_ylabel("V_th (V)")
    return ax


def plot_band_bending(device, ax=None):
    """Potential of the quenched charge alone across the film."""
    ax = _ax(ax)
    a = device.config.device.localization_length_nm
    phi = device.band_bending_profile()
    y = (np.arange(phi.size) + 0.5) * a
    ax.plot(y, phi, "-o", ms=3)
    ax.axhline(0, color="k", lw=0.5)
    ax.set_xlabel("depth from TE (nm)")
    ax.set_ylabel("charge potential (V)")
    return ax


# ---------------------------------------------------------------------- #
# Animations
# ---------------------------------------------------------------------- #
_STATE_CMAP = ListedColormap(["#f2f2f2", "#9ecae1", "#fcae91", "#6a3d9a", "#000000"])
_STATE_LABELS = ["active In-Te", "active Te-Te", "quenched", "percolation path"]


def _state_image(bond, active, quenched, path):
    """Site-state codes 0-4 (3D: projected along depth, highest code wins)."""
    img = np.zeros(bond.shape, dtype=np.int8)
    img[active & (bond == IN_TE)] = 1
    img[active & (bond == TE_TE)] = 2
    img[quenched] = 3
    if path is not None:
        img[path] = 4
    return img.max(axis=2) if img.ndim == 3 else img


def _state_legend(ax):
    from matplotlib.patches import Patch
    ax.legend(handles=[Patch(color=c, label=l) for c, l in zip(_STATE_CMAP.colors[1:], _STATE_LABELS)],
              loc="upper center", bbox_to_anchor=(0.5, -0.28), ncol=4, fontsize=8, frameon=False)


def animate_ramp(device, polarity: int = +1, n_frames: int = 40, v_start: Optional[float] = None,
                 hold_frames: int = 8, interval_ms: int = 120):
    """Animate one voltage ramp: active clusters grow with |V| until a
    TE-BE percolation path forms at V_th (path drawn in black).

    The device state is not changed (the ramp only senses it).

    Parameters
    ----------
    device : SIDPDevice
        Usually formed (``device.form()``) and written at least once, so the
        quenched seeds of the previous event are visible.
    polarity : +1 or -1
    n_frames : number of voltage steps between ``v_start`` and V_th.
    v_start : first voltage shown (default 40 % of V_th).
    hold_frames : extra frames that hold the final (switched) state.

    Returns
    -------
    matplotlib.animation.FuncAnimation  (save it with :func:`save_animation`).
    """
    from matplotlib.animation import FuncAnimation

    ev = device.ramp(polarity)
    if not ev.switched:
        raise RuntimeError("the device does not switch within sweep.max_V")
    a_nm = device.config.device.localization_length_nm
    bond, quenched = device.grid.bond, device.quenched.copy()
    v0 = 0.4 * ev.vth if v_start is None else v_start
    volts = np.linspace(v0, ev.vth, n_frames)
    frames = []
    for k, V in enumerate(volts):
        _, active = device.activation_map(V, polarity)
        path = ev.path if k == n_frames - 1 else None
        frames.append((V, _state_image(bond, active, quenched, path),
                       int(active.sum())))
    frames += [frames[-1]] * hold_frames

    fig, (ax, axv) = plt.subplots(1, 2, figsize=(9, 3.2), gridspec_kw={"width_ratios": [3, 1]})
    im = ax.imshow(frames[0][1], cmap=_STATE_CMAP, vmin=0, vmax=4, interpolation="nearest",
                   extent=_extent(bond.shape[:2], a_nm), aspect="auto")
    ax.set_xlabel("lateral position (nm)")
    ax.set_ylabel("depth from TE (nm)")
    _state_legend(ax)
    title = ax.set_title("")
    n_act = np.array([f[2] for f in frames[:n_frames]])
    axv.plot(volts, n_act, color="0.6", lw=1)
    dot, = axv.plot([], [], "o", color="C3")
    axv.axvline(ev.vth, color="k", lw=0.6, ls="--")
    axv.set_xlabel("|V| (V)")
    axv.set_ylabel("active sites")
    fig.tight_layout()
    sign = "+" if polarity > 0 else "-"

    def update(i):
        V, img, n = frames[i]
        im.set_data(img)
        done = i >= n_frames - 1
        title.set_text(f"{sign} ramp, |V| = {V:.2f} V" + (f"  ->  switched (V_th = {ev.vth:.2f} V)" if done else ""))
        dot.set_data([V], [n])
        return im, title, dot

    return FuncAnimation(fig, update, frames=len(frames), interval=interval_ms, blit=False)


def record_cycles(device, n_cycles: int, pattern: str = "alternate", read: bool = True):
    """Run ``n_cycles`` writes on ``device`` (forming it first if needed)
    and return one snapshot per write: polarity, write V_th, read V_th,
    active map, path and the quenched state left behind.

    pattern: "alternate" (+,-,+,...), "set" (+ only) or "reset" (- only).
    This *changes* the device state, like any write.
    """
    if not device.formed:
        device.form()
    seq = {"alternate": [+1, -1], "set": [+1], "reset": [-1]}[pattern]
    snaps = []
    for c in range(n_cycles):
        p = seq[c % len(seq)]
        ev = device.write(p)
        rd = device.read(+1) if read else None
        P_read = None
        if rd is not None and rd.switched:
            P_read = device.activation_map(rd.vth, +1)[0]
        snaps.append(dict(cycle=c + 1, polarity=p, vth_write=ev.vth,
                          vth_read=None if rd is None else rd.vth, P_read=P_read,
                          read_path=None if rd is None or rd.path is None else rd.path.copy(),
                          Ea=device.grid.Ea_eV.copy(),
                          active=ev.active.copy(),
                          path=None if ev.path is None else ev.path.copy(),
                          quenched=device.quenched.copy(), bond=device.grid.bond.copy()))
    return snaps


def animate_cycles(device, n_cycles: int = 30, pattern: str = "alternate", interval_ms: int = 400,
                   snapshots=None):
    """Animate cycle-to-cycle evolution: for every write the switching path
    and the quenched defects it leaves (left), and the running V_th trace
    (right: write V_th, plus the positive-read V_th with SET/RESET colours
    for the SOM pattern).

    Pass ``snapshots`` from :func:`record_cycles` to reuse a recorded run;
    otherwise the cycles are run on ``device`` (which changes its state).
    """
    from matplotlib.animation import FuncAnimation

    snaps = snapshots if snapshots is not None else record_cycles(device, n_cycles, pattern)
    a_nm = device.config.device.localization_length_nm
    cyc = np.array([s["cycle"] for s in snaps])
    vw = np.array([np.nan if s["vth_write"] is None else s["vth_write"] for s in snaps])
    vr = np.array([np.nan if s["vth_read"] is None else s["vth_read"] for s in snaps])
    pol = np.array([s["polarity"] for s in snaps])

    fig, (ax, axv) = plt.subplots(1, 2, figsize=(10, 3.4), gridspec_kw={"width_ratios": [2.2, 1.3]})
    im = ax.imshow(_state_image(snaps[0]["bond"], snaps[0]["active"], snaps[0]["quenched"], snaps[0]["path"]),
                   cmap=_STATE_CMAP, vmin=0, vmax=4, interpolation="nearest",
                   extent=_extent(snaps[0]["bond"].shape[:2], a_nm), aspect="auto")
    ax.set_xlabel("lateral position (nm)")
    ax.set_ylabel("depth from TE (nm)")
    _state_legend(ax)
    title = ax.set_title("")
    som = np.isfinite(vr).any() and (pol < 0).any()
    lines = {}
    if som:
        lines["set"], = axv.plot([], [], "o", ms=4, color="C0", label="read after SET (+ write)")
        lines["reset"], = axv.plot([], [], "s", ms=4, color="C3", label="read after RESET (- write)")
        allv = vr
    else:
        lines["w"], = axv.plot([], [], "o-", ms=3, lw=0.8, color="C2", label="write V_th")
        allv = vw
    fin = allv[np.isfinite(allv)]
    pad = 0.1 + 0.05 * (fin.max() - fin.min() if fin.size else 0)
    axv.set_xlim(0.5, cyc[-1] + 0.5)
    if fin.size:
        axv.set_ylim(fin.min() - pad, fin.max() + pad)
    axv.set_xlabel("cycle")
    axv.set_ylabel("V_th (V)")
    axv.legend(fontsize=7, frameon=False, loc="best")
    fig.tight_layout()

    def update(i):
        s = snaps[i]
        im.set_data(_state_image(s["bond"], s["active"], s["quenched"], s["path"]))
        w = "no switching" if s["vth_write"] is None else f"write V_th = {s['vth_write']:.2f} V"
        r = "" if s["vth_read"] is None else f", read V_th = {s['vth_read']:.2f} V"
        title.set_text(f"cycle {s['cycle']}: {'+' if s['polarity'] > 0 else '-'} write, {w}{r}")
        k = slice(0, i + 1)
        if som:
            m = pol[k] > 0
            lines["set"].set_data(cyc[k][m], vr[k][m])
            lines["reset"].set_data(cyc[k][~m], vr[k][~m])
        else:
            lines["w"].set_data(cyc[k], vw[k])
        return (im, title, *lines.values())

    return FuncAnimation(fig, update, frames=len(snaps), interval=interval_ms, blit=False)


_P_FLOOR = 1e-8


def _logP(P):
    return np.log10(np.clip(_slice(P) if np.ndim(P) == 3 else P, _P_FLOOR, 1.0))


def _prob_axes(ax, shape2d, a_nm, p_threshold):
    from matplotlib.colors import ListedColormap as _LC
    im = ax.imshow(np.full(shape2d, np.log10(_P_FLOOR)), cmap="magma", vmin=np.log10(_P_FLOOR), vmax=0,
                   interpolation="nearest", extent=_extent(shape2d, a_nm), aspect="auto")
    cb = plt.colorbar(im, ax=ax, pad=0.01)
    cb.set_label("log10 P (activation)")
    cb.ax.axhline(np.log10(p_threshold), color="c", lw=1.5)
    ov = ax.imshow(np.zeros(shape2d), cmap=_LC([(0, 0, 0, 0), (0.2, 1.0, 1.0, 1.0), (0, 0.9, 0.2, 1.0)]),
                   vmin=0, vmax=2, interpolation="nearest", extent=_extent(shape2d, a_nm), aspect="auto")
    ax.set_xlabel("lateral position (nm)")
    ax.set_ylabel("depth from TE (nm)")
    from matplotlib.patches import Patch
    ax.legend(handles=[Patch(color=(0.2, 1, 1), label="quenched (seed, P = 1)"),
                       Patch(color=(0, 0.9, 0.2), label="percolation path")],
              loc="upper center", bbox_to_anchor=(0.5, -0.25), ncol=2, fontsize=8, frameon=False)
    return im, ov


def _overlay(quenched, path, show_quenched=True):
    o = np.zeros(_proj(quenched).shape, dtype=np.int8)
    if show_quenched:
        o[_proj(quenched)] = 1
    if path is not None:
        o[_proj(path)] = 2
    return o


def animate_probability_ramp(device, polarity: int = +1, n_frames: int = 40,
                             v_start: Optional[float] = None, hold_frames: int = 8,
                             interval_ms: int = 120, show_quenched: bool = True):
    """Animate the continuous activation-probability map P (log scale,
    neighbour assistance included) during one voltage ramp. Sites with
    P > p_threshold (cyan tick on the colour bar) are active; the percolation
    path appears in green at V_th. Quenched seeds (P = 1) are drawn in cyan.

    3D grids show the middle depth slice of P. The device state is not changed.
    """
    from matplotlib.animation import FuncAnimation

    ev = device.ramp(polarity)
    if not ev.switched:
        raise RuntimeError("the device does not switch within sweep.max_V")
    a_nm = device.config.device.localization_length_nm
    pth = device.config.activation.p_threshold
    v0 = 0.4 * ev.vth if v_start is None else v_start
    volts = np.linspace(v0, ev.vth, n_frames)
    frames = []
    for k, V in enumerate(volts):
        P, active = device.activation_map(V, polarity)
        frames.append((V, _logP(P), _overlay(device.quenched, ev.path if k == n_frames - 1 else None,
                                             show_quenched), float(np.mean(P > pth))))
    frames += [frames[-1]] * hold_frames

    fig, (ax, axv) = plt.subplots(1, 2, figsize=(10, 3.3), gridspec_kw={"width_ratios": [3.2, 1]})
    im, ov = _prob_axes(ax, device.grid.shape[:2], a_nm, pth)
    title = ax.set_title("")
    axv.plot(volts, [100 * f[3] for f in frames[:n_frames]], color="0.6", lw=1)
    dot, = axv.plot([], [], "o", color="C3")
    axv.axvline(ev.vth, color="k", lw=0.6, ls="--")
    axv.set_xlabel("|V| (V)")
    axv.set_ylabel("active sites (%)")
    fig.tight_layout()
    sign = "+" if polarity > 0 else "-"

    def update(i):
        V, lp, o, frac = frames[i]
        im.set_data(lp)
        ov.set_data(o)
        done = i >= n_frames - 1
        title.set_text(f"{sign} ramp, |V| = {V:.2f} V" + (f"  ->  switched (V_th = {ev.vth:.2f} V)" if done else ""))
        dot.set_data([V], [100 * frac])
        return im, ov, title, dot

    return FuncAnimation(fig, update, frames=len(frames), interval=interval_ms, blit=False)


def animate_probability_cycles(device, n_cycles: int = 30, pattern: str = "alternate",
                               interval_ms: int = 400, snapshots=None, show_quenched: bool = True):
    """Animate the activation-probability map of the positive read after every
    write, evaluated at that read's V_th: how the quenched Te2- left by SET (+)
    and RESET (-) writes, and the rebonded landscape, change P from cycle to
    cycle. Right: read V_th trace. Uses :func:`record_cycles` snapshots
    (recorded here if not given, which changes the device state)."""
    from matplotlib.animation import FuncAnimation

    snaps = snapshots if snapshots is not None else record_cycles(device, n_cycles, pattern)
    snaps = [s for s in snaps if s.get("P_read") is not None]
    if not snaps:
        raise RuntimeError("no read events to show")
    a_nm = device.config.device.localization_length_nm
    pth = device.config.activation.p_threshold
    cyc = np.array([s["cycle"] for s in snaps])
    vr = np.array([s["vth_read"] for s in snaps])
    pol = np.array([s["polarity"] for s in snaps])

    fig, (ax, axv) = plt.subplots(1, 2, figsize=(10.5, 3.4), gridspec_kw={"width_ratios": [2.4, 1.2]})
    im, ov = _prob_axes(ax, snaps[0]["P_read"].shape[:2], a_nm, pth)
    title = ax.set_title("")
    ls, = axv.plot([], [], "o", ms=4, color="C0", label="read after SET (+)")
    lr, = axv.plot([], [], "s", ms=4, color="C3", label="read after RESET (-)")
    pad = 0.1 + 0.05 * (vr.max() - vr.min())
    axv.set_xlim(0.5, cyc[-1] + 0.5)
    axv.set_ylim(vr.min() - pad, vr.max() + pad)
    axv.set_xlabel("cycle")
    axv.set_ylabel("read V_th (V)")
    axv.legend(fontsize=7, frameon=False)
    fig.tight_layout()

    def update(i):
        s = snaps[i]
        im.set_data(_logP(s["P_read"]))
        ov.set_data(_overlay(s["quenched"], None, show_quenched))
        title.set_text(f"cycle {s['cycle']}: after {'SET (+)' if s['polarity'] > 0 else 'RESET (-)'} write, "
                       f"read P at V_th = {s['vth_read']:.2f} V")
        k = slice(0, i + 1)
        m = pol[k] > 0
        ls.set_data(cyc[k][m], vr[k][m])
        lr.set_data(cyc[k][~m], vr[k][~m])
        return im, ov, title, ls, lr

    return FuncAnimation(fig, update, frames=len(snaps), interval=interval_ms, blit=False)


def animate_cycle_panels(device, n_cycles: int = 30, pattern: str = "alternate", interval_ms: int = 500,
                         snapshots=None, x_range_nm: Optional[Sequence[float]] = None):
    """Animate, cycle by cycle and on the same frame, the three maps that
    carry the SIDP mechanism, plus the read V_th trace:

    1. defect map: zero-field barrier Ea of every site (Te-Te weak, In-Te
       strong; re-formed bonds get new values) with the quenched Te2- seeds;
    2. activation-probability map of the positive read at its V_th
       (log10 P; P > p_threshold is active), with the read path;
    3. switching state of the write: active In-Te / Te-Te sites, the
       percolation path and the quenched defects it leaves.

    ``x_range_nm`` crops the lateral axis (useful for the 500 nm mushroom
    film). Uses :func:`record_cycles` snapshots (recorded here if not given,
    which changes the device state).
    """
    from matplotlib.animation import FuncAnimation
    from matplotlib.colors import ListedColormap as _LC

    snaps = snapshots if snapshots is not None else record_cycles(device, n_cycles, pattern)
    snaps = [s for s in snaps if s.get("P_read") is not None]
    if not snaps:
        raise RuntimeError("no read events to show")
    a_nm = device.config.device.localization_length_nm
    pth = device.config.activation.p_threshold
    shape2d = snaps[0]["bond"].shape[:2]
    ext = _extent(shape2d, a_nm)
    cyc = np.array([s["cycle"] for s in snaps])
    vr = np.array([s["vth_read"] for s in snaps])
    pol = np.array([s["polarity"] for s in snaps])
    fin = [np.nanmax(np.where(np.isfinite(s["Ea"]), s["Ea"], np.nan)) for s in snaps[:1]]
    ea_max = max(fin[0], 3.5)

    def ea_img(s):
        return _slice(np.where(np.isfinite(s["Ea"]), s["Ea"], np.nan))

    q_cmap = _LC([(0, 0, 0, 0), (1.0, 0.1, 0.1, 1.0)])
    p_cmap = _LC([(0, 0, 0, 0), (0.2, 1.0, 1.0, 1.0), (0, 0.9, 0.2, 1.0)])

    fig = plt.figure(figsize=(10, 9))
    gs = fig.add_gridspec(4, 2, width_ratios=[40, 1], height_ratios=[1, 1, 1, 0.9], hspace=0.55, wspace=0.03)
    ax1, ax2, ax3, ax4 = (fig.add_subplot(gs[i, 0]) for i in range(4))
    kw = dict(interpolation="nearest", extent=ext, aspect="auto")
    im1 = ax1.imshow(ea_img(snaps[0]), cmap="viridis", vmin=0.5, vmax=ea_max, **kw)
    q1 = ax1.imshow(_proj(snaps[0]["quenched"]).astype(np.int8), cmap=q_cmap, vmin=0, vmax=1, **kw)
    plt.colorbar(im1, cax=fig.add_subplot(gs[0, 1]), label="Ea (eV)")
    ax1.set_title("1  defect map: barrier Ea per site, red = quenched Te$_2^{2-}$", fontsize=9, loc="left")
    im2 = ax2.imshow(_logP(snaps[0]["P_read"]), cmap="magma", vmin=np.log10(_P_FLOOR), vmax=0, **kw)
    o2 = ax2.imshow(_overlay(snaps[0]["quenched"], snaps[0]["read_path"]), cmap=p_cmap, vmin=0, vmax=2, **kw)
    cb = plt.colorbar(im2, cax=fig.add_subplot(gs[1, 1]), label="log10 P")
    cb.ax.axhline(np.log10(pth), color="c", lw=1.5)
    ax2.set_title("2  activation probability of the + read at V_th (cyan = seed, green = read path)",
                  fontsize=9, loc="left")
    im3 = ax3.imshow(_state_image(snaps[0]["bond"], snaps[0]["active"], snaps[0]["quenched"], snaps[0]["path"]),
                     cmap=_STATE_CMAP, vmin=0, vmax=4, **kw)
    ax3.set_title("3  write event: active sites, percolation path (black), quenched (purple)", fontsize=9, loc="left")
    from matplotlib.patches import Patch
    ax3.legend(handles=[Patch(color=c, label=l) for c, l in zip(_STATE_CMAP.colors[1:], _STATE_LABELS)],
               loc="upper center", bbox_to_anchor=(0.5, -0.32), ncol=4, fontsize=8, frameon=False)
    for ax in (ax1, ax2, ax3):
        ax.set_ylabel("depth (nm)")
        if x_range_nm is not None:
            ax.set_xlim(*x_range_nm)
    ax3.set_xlabel("lateral position (nm)")
    ls, = ax4.plot([], [], "o", ms=4, color="C0", label="read after SET (+)")
    lr, = ax4.plot([], [], "s", ms=4, color="C3", label="read after RESET (-)")
    cur = ax4.axvline(cyc[0], color="0.6", lw=0.8)
    pad = 0.1 + 0.05 * (vr.max() - vr.min())
    ax4.set_xlim(0.5, cyc[-1] + 0.5)
    ax4.set_ylim(vr.min() - pad, vr.max() + pad)
    ax4.set_xlabel("cycle")
    ax4.set_ylabel("read V_th (V)")
    ax4.legend(fontsize=7, frameon=False, loc="center left")
    sup = fig.suptitle("")

    def update(i):
        s = snaps[i]
        im1.set_data(ea_img(s))
        q1.set_data(_proj(s["quenched"]).astype(np.int8))
        im2.set_data(_logP(s["P_read"]))
        o2.set_data(_overlay(s["quenched"], s["read_path"]))
        im3.set_data(_state_image(s["bond"], s["active"], s["quenched"], s["path"]))
        w = "no switching" if s["vth_write"] is None else f"write V_th {s['vth_write']:.2f} V"
        sup.set_text(f"cycle {s['cycle']}: {'SET (+)' if s['polarity'] > 0 else 'RESET (-)'} write, {w}, "
                     f"read V_th {s['vth_read']:.2f} V")
        k = slice(0, i + 1)
        m = pol[k] > 0
        ls.set_data(cyc[k][m], vr[k][m])
        lr.set_data(cyc[k][~m], vr[k][~m])
        cur.set_xdata([s["cycle"], s["cycle"]])
        return im1, q1, im2, o2, im3, ls, lr, cur, sup

    return FuncAnimation(fig, update, frames=len(snaps), interval=interval_ms, blit=False)


def save_animation(anim, path, fps: Optional[int] = None, dpi: int = 90) -> None:
    """Save an animation as GIF (Pillow, no extra install) or MP4 (needs
    ffmpeg), chosen from the file extension. Closes the figure."""
    from pathlib import Path
    path = Path(path)
    fps = fps or max(1, round(1000 / anim._interval))
    if path.suffix.lower() == ".gif":
        from matplotlib.animation import PillowWriter
        anim.save(path, writer=PillowWriter(fps=fps), dpi=dpi)
    else:
        anim.save(path, fps=fps, dpi=dpi)
    plt.close(anim._fig)
