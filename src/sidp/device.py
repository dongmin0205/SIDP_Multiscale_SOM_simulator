"""A single simulated SOM device and its switching cycle.

Site states
-----------
* intact   : bond not activated
* active   : activated under the present bias (P > p_threshold)
* quenched : persisted after the last write; behaves as active at any bias
             (seed effect) and, for Te-Te, carries the Te2- charge that bends
             the bands (band-bending effect).

Polarity convention
-------------------
``polarity = +1`` means the TE is biased positively with respect to the BE.
A negative-polarity event is computed in a flipped frame (BE on top) and the
result is mapped back, so every array returned is in device coordinates
(row 0 = TE).
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Optional, Tuple

import numpy as np

from .config import SIDPConfig
from .constants import IN_TE, TE_TE
from .grid import DefectGrid, build_defect_grid, rebond, swap_rebond
from .percolation import shortest_path, spans
from .physics import (activation_probability, charge_potential, field_profile,
                      neighbour_assisted, neighbour_assisted_energy, sheet_charge_from_counts)
from .quench import select_quenched


@dataclass
class SwitchEvent:
    """Outcome of one voltage ramp."""
    polarity: int
    vth: Optional[float]            #: threshold voltage magnitude [V]; None = no switching
    active: np.ndarray              #: active sites at V = vth (device frame)
    path: Optional[np.ndarray]      #: percolation path (device frame)
    n_active_TeTe: int
    n_active_InTe: int
    n_quenched_before: int          #: quenched sites present when the ramp started

    @property
    def switched(self) -> bool:
        return self.vth is not None


class SIDPDevice:
    """One device: a fixed defect grid plus the evolving quenched-defect state.

    Parameters
    ----------
    config : SIDPConfig
    seed : int or None
        Seeds the device's private random generator (grid sampling and all
        subsequent quenching). The same config + seed reproduces every result.
    grid : DefectGrid, optional
        Use a pre-built grid instead of sampling one.
    switch_seed : int, optional
        If given, the defect map still comes from ``seed`` but every later
        random draw (quenching, re-bonding) uses an independent stream seeded
        by (seed, switch_seed): the same device with other switching luck.
    """

    def __init__(self, config: SIDPConfig, seed: Optional[int] = None,
                 grid: Optional[DefectGrid] = None, switch_seed: Optional[int] = None):
        self.config = config.validate()
        self.rng = np.random.default_rng(seed)
        self.grid = grid if grid is not None else build_defect_grid(config.device, config.material, self.rng)
        if switch_seed is not None:
            # Same defect map (drawn from ``seed``), independent switching randomness.
            self.rng = np.random.default_rng([0 if seed is None else seed, switch_seed])
        self.quenched = np.zeros(self.grid.shape, dtype=bool)
        self.formed = False
        dev = config.device
        self._be_contact = None
        self._e_map = None
        if dev.be_width_cells is not None and dev.be_width_cells < dev.width_cells:
            c = np.zeros(dev.width_cells, dtype=bool)
            lo = (dev.width_cells - dev.be_width_cells) // 2
            c[lo:lo + dev.be_width_cells] = True
            self._be_contact = c
            from .percolation import laplace_field
            self._e_map = laplace_field(self.grid.ny, self.grid.nx, self.grid.a_m, c)

    def _contacts(self, polarity: int):
        """(top, bottom) contact masks in the frame of the biased electrode."""
        if self._be_contact is None:
            return None, None
        return (None, self._be_contact) if polarity > 0 else (self._be_contact, None)

    # ------------------------------------------------------------------ #
    # Electrostatics
    # ------------------------------------------------------------------ #
    def sheet_charge(self, quenched: Optional[np.ndarray] = None) -> np.ndarray:
        """Areal charge per row [C/m^2] from quenched Te-Te (Te2-) sites."""
        mem = self.config.memory
        ny = self.grid.ny
        if not mem.band_bending:
            return np.zeros(ny)
        q = self.quenched if quenched is None else quenched
        charged = q & (self.grid.bond == TE_TE)
        if mem.charged_region == "interface":
            n = self.config.quench.interface_cells
            rows = np.arange(ny)
            iface = (rows < n) | (rows >= ny - n)
            charged = charged & iface.reshape((-1,) + (1,) * (charged.ndim - 1))
            if self._be_contact is not None:   # BE interface only above the contact
                charged[ny - n:] &= self._be_contact
        counts = charged.reshape(ny, -1).sum(axis=1)
        width = np.full(ny, float(self.grid.lateral_sites))
        if self._be_contact is not None:   # BE-side charge sits on the contact
            width[-max(self.config.quench.interface_cells, 1):] = self._be_contact.sum()
        return sheet_charge_from_counts(counts, mem.charge_per_TeTe, width, self.grid.a_m)

    def band_bending_profile(self) -> np.ndarray:
        """Potential [V] at each row produced by the quenched charge alone
        (both electrodes grounded). Values near the electrodes are the
        built-in potential shifts seen by carriers injected there."""
        return charge_potential(self.sheet_charge(), self.grid.a_m, self.config.material.epsilon_r,
                                self._screening_m())

    def _screening_m(self):
        lam = self.config.memory.screening_length_nm
        return None if lam is None else lam * 1e-9

    def built_in_shift(self, polarity: int = +1) -> float:
        """Built-in potential shift dV_bi [V] at the carrier-injecting electrode
        (the cathode: BE for a positive bias, TE for a negative bias).

        It is the height of the band bending that the quenched Te2- charge
        creates within ``quench.interface_cells`` of the cathode, i.e. the
        extra voltage the read has to supply (TED Eq. 5). Charge near the
        anode does not affect injection and gives ~0.
        """
        if not self.config.memory.band_bending:
            return 0.0
        phi = self.band_bending_profile()
        n = max(self.config.quench.interface_cells, 1)
        cathode = phi[-n:] if polarity > 0 else phi[:n]
        return float(max(0.0, -cathode.min()))

    def field(self, V: float, polarity: int = +1) -> np.ndarray:
        """Row-resolved field [V/m] for |V| applied with the given polarity,
        in the frame of the positively biased electrode (row 0 = anode)."""
        mem = self.config.memory
        a, eps_r, L = self.grid.a_m, self.config.material.epsilon_r, self.grid.ny * self.grid.a_m
        if not mem.band_bending:
            if self._e_map is not None:
                return abs(V) * (self._e_map if polarity > 0 else self._e_map[::-1])
            return np.full(self.grid.ny, abs(V) / L)
        if mem.band_bending_mode == "vbi":
            V_film = abs(V) - self.built_in_shift(polarity)
            if self._e_map is not None:
                return V_film * (self._e_map if polarity > 0 else self._e_map[::-1])
            return np.full(self.grid.ny, V_film / L)
        if self._e_map is not None:
            raise NotImplementedError("mushroom cell supports band_bending_mode 'vbi' only")
        sigma = self.sheet_charge()
        if polarity < 0:
            sigma = sigma[::-1]
        return field_profile(abs(V), sigma, a, eps_r, self._screening_m())

    # ------------------------------------------------------------------ #
    # Activation
    # ------------------------------------------------------------------ #
    def _frame(self, polarity: int) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
        Ea, bond, seeds = self.grid.Ea_eV, self.grid.bond, self.quenched
        if polarity < 0:
            Ea, bond, seeds = Ea[::-1], bond[::-1], seeds[::-1]
        return Ea, bond, seeds

    def activation_map(self, V: float, polarity: int = +1) -> Tuple[np.ndarray, np.ndarray]:
        """Activation probability and active mask at bias |V| (device frame)."""
        P, active = self._activation_in_frame(V, polarity)
        if polarity < 0:
            P, active = P[::-1], active[::-1]
        return P, active

    def _activation_in_frame(self, V: float, polarity: int) -> Tuple[np.ndarray, np.ndarray]:
        cfg = self.config
        act = cfg.activation
        Ea, _, seeds = self._frame(polarity)
        E_row = self.field(V, polarity)
        P_of = lambda E_a: activation_probability(
            E_a, E_row, model=act.barrier_lowering, a_m=self.grid.a_m,
            epsilon_r=cfg.material.epsilon_r, gamma=act.gamma, temperature_K=act.temperature_K,
            nu0_Hz=act.nu0_Hz, dt_s=act.dt_s)
        if act.neighbor_mode == "energy":
            sd = seeds if cfg.memory.seed_effect else np.zeros_like(seeds)
            P, active, _, _ = neighbour_assisted_energy(
                Ea, P_of, sd, act.p_threshold, act.neighbor_eps_eV, act.seed_eps_eV,
                act.neighbor_range, act.neighbor_xi_nm / cfg.device.localization_length_nm,
                act.neighbor_max_iter)
            return P, active
        P = P_of(Ea)
        if cfg.memory.seed_effect:
            P[seeds] = 1.0
        P = neighbour_assisted(P, act.p_threshold, act.neighbor_beta, act.neighbor_range)
        return P, P > act.p_threshold

    # ------------------------------------------------------------------ #
    # Ramp / switching
    # ------------------------------------------------------------------ #
    def ramp(self, polarity: int = +1, step_V: Optional[float] = None,
             max_V: Optional[float] = None) -> SwitchEvent:
        """Ramp |V| = step, 2*step, ... up to max_V and return the first
        voltage at which a TE-BE percolation path exists.

        Activation is monotonic in V, so the first switching step is found
        by bisection over the voltage grid (identical to a linear scan).
        """
        sw = self.config.sweep
        step = sw.step_V if step_V is None else step_V
        vmax = sw.max_V if max_V is None else max_V
        n_steps = int(np.floor(vmax / step + 1e-9))
        volt = lambda k: round(k * step, 12)

        def percolates(k: int) -> bool:
            return spans(self._activation_in_frame(volt(k), polarity)[1], *self._contacts(polarity))

        n_q = int(self.quenched.sum())
        if n_steps < 1 or not percolates(n_steps):
            _, active = self.activation_map(volt(max(n_steps, 0)), polarity)
            return self._event(polarity, None, active, None, n_q)
        lo, hi = 0, n_steps                     # percolates(hi) is True
        if percolates(0):
            hi = 0
        while hi - lo > 1:
            mid = (lo + hi) // 2
            if percolates(mid):
                hi = mid
            else:
                lo = mid
        vth = volt(hi)
        _, active = self._activation_in_frame(vth, polarity)
        path = shortest_path(active, *self._contacts(polarity))
        if polarity < 0:
            active, path = active[::-1], path[::-1]
        return self._event(polarity, vth, active, path, n_q)

    def _event(self, polarity, vth, active, path, n_q) -> SwitchEvent:
        bond = self.grid.bond
        return SwitchEvent(
            polarity=int(np.sign(polarity)) or 1, vth=vth, active=active, path=path,
            n_active_TeTe=int(np.sum(active & (bond == TE_TE))),
            n_active_InTe=int(np.sum(active & (bond == IN_TE))),
            n_quenched_before=n_q)

    # ------------------------------------------------------------------ #
    # Operations
    # ------------------------------------------------------------------ #
    def _quench_after(self, event: SwitchEvent) -> None:
        if not event.switched:
            raise RuntimeError(f"no threshold switching up to {self.config.sweep.max_V} V; "
                               "increase sweep.max_V or check the parameters")
        qc = self.config.quench
        self.quenched = select_quenched(self.grid.bond, event.active, event.path, event.polarity,
                                        qc, self.config.device.localization_length_nm, self.rng,
                                        be_contact=self._be_contact)
        types = tuple(t for t, on in (("Te-Te", qc.rebond_TeTe), ("In-Te", qc.rebond_InTe)) if on)
        if types:
            broken = event.active & ~self.quenched
            if qc.rebond_rigidity:
                from .quench import floppy_fraction
                f = floppy_fraction(self.grid.bond, qc.rigidity_range)
                if qc.rigidity_InTe_weight != 1.0:
                    f = np.where(self.grid.bond == IN_TE, f * qc.rigidity_InTe_weight, f)
                broken &= self.rng.random(broken.shape) < f
            if qc.rebond_mode == "swap":
                self.grid = swap_rebond(self.grid, broken, self.rng, types)
                return
            if qc.rebond_mode == "hot_zone":
                from .quench import path_distance_nm
                d = path_distance_nm(event.path, self.config.device.localization_length_nm)
                broken = (d <= qc.rebond_radius_nm) & ~self.quenched
                if qc.hot_zone_rigidity and qc.rebond_rigidity:
                    broken &= self.rng.random(broken.shape) < f
            self.grid = rebond(self.grid, broken, self.config.material, self.rng,
                               qc.rebond_offset_std_eV, types,
                               memory={"In-Te": qc.rebond_InTe_memory})

    def form(self, step_V: Optional[float] = None) -> SwitchEvent:
        """First firing of a pristine device (positive polarity), then quench."""
        self.quenched[:] = False
        ev = self.ramp(+1, step_V=step_V)
        self._quench_after(self._at_write_amplitude(ev))
        self.formed = True
        return ev

    def write(self, polarity: int) -> SwitchEvent:
        """Threshold-switch the device with the given polarity; the quenched
        state is then *replaced* by the defects that persist after this event."""
        if not self.formed:
            raise RuntimeError("call form() before write()")
        ev = self.ramp(polarity)
        ev = self._at_write_amplitude(ev)
        self._quench_after(ev)
        return ev

    def _at_write_amplitude(self, ev: SwitchEvent) -> SwitchEvent:
        """Re-evaluate the active map of a write event at the pulse amplitude."""
        vw = self.config.sweep.write_V
        if not ev.switched or vw is None or vw <= ev.vth:
            return ev
        _, active = self._activation_in_frame(vw, ev.polarity)
        path = shortest_path(active, *self._contacts(ev.polarity))
        if ev.polarity < 0:
            active, path = active[::-1], path[::-1]
        out = self._event(ev.polarity, ev.vth, active, path, ev.n_quenched_before)
        return out

    def read(self, polarity: int = +1) -> SwitchEvent:
        """Measure V_th with a ramp of the given polarity. The quenched state
        is left unchanged (the read only senses the state)."""
        return self.ramp(polarity)
