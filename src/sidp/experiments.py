"""Measurement protocols built on :class:`sidp.device.SIDPDevice`.

* :func:`repeated_switching` - V_th,SET cycle-to-cycle variability (TED Fig. 7)
* :func:`som_cycles`         - SET/RESET read distributions, MW and RWM (Fig. 11, 13, 14)
* :func:`device_ensemble`    - device-to-device statistics over many seeds
* :func:`composition_sweep`  - repeat a protocol over Te-Te bond fractions
"""
from __future__ import annotations

import copy
from dataclasses import dataclass, field
from typing import Callable, Dict, Iterable, List, Optional, Sequence

import numpy as np

from .config import SIDPConfig, single_layer
from .device import SIDPDevice


@dataclass
class SOMResult:
    """Read threshold voltages after SET (same-polarity) and RESET
    (opposite-polarity) writes, read with positive polarity."""
    vth_set: np.ndarray
    vth_reset: np.ndarray
    vth_form: float
    built_in_set: np.ndarray = field(default_factory=lambda: np.empty(0))
    built_in_reset: np.ndarray = field(default_factory=lambda: np.empty(0))

    @property
    def memory_window(self) -> float:
        return memory_window(self.vth_set, self.vth_reset)

    @property
    def read_window_margin(self) -> float:
        return read_window_margin(self.vth_set, self.vth_reset)

    def summary(self) -> Dict[str, float]:
        """Means, standard deviations, MW and RWM as a flat dict."""
        return {
            "Vth_form": self.vth_form,
            "Vth_SET_mean": float(np.mean(self.vth_set)),
            "Vth_SET_std": float(np.std(self.vth_set)),
            "Vth_RESET_mean": float(np.mean(self.vth_reset)),
            "Vth_RESET_std": float(np.std(self.vth_reset)),
            "MW": self.memory_window,
            "RWM": self.read_window_margin,
        }


def memory_window(vth_set: Sequence[float], vth_reset: Sequence[float]) -> float:
    """MW = median(V_th,RESET) - median(V_th,SET)."""
    return float(np.median(vth_reset) - np.median(vth_set))


def read_window_margin(vth_set: Sequence[float], vth_reset: Sequence[float]) -> float:
    """RWM = min(V_th,RESET) - max(V_th,SET); negative means the two read
    distributions overlap (read failures)."""
    return float(np.min(vth_reset) - np.max(vth_set))


def _vth(ev) -> float:
    return float("nan") if ev.vth is None else ev.vth


def repeated_switching(config: SIDPConfig, n_cycles: int, seed: Optional[int] = None,
                       polarity: int = +1, device: Optional[SIDPDevice] = None) -> np.ndarray:
    """Form the device, then switch it ``n_cycles`` times with the same
    polarity. Each switching event inherits the quenched defects of the
    previous one. Returns the V_th of every cycle."""
    dev = device or SIDPDevice(config, seed)
    if not dev.formed:
        dev.form()
    return np.array([_vth(dev.write(polarity)) for _ in range(n_cycles)])


def som_cycles(config: SIDPConfig, n_cycles: int, seed: Optional[int] = None,
               pattern: str = "alternate", device: Optional[SIDPDevice] = None,
               switch_seed: Optional[int] = None) -> SOMResult:
    """SOM write/read protocol (positive read).

    For each cycle: write with polarity P (threshold switching + quenching),
    then read with a positive ramp and record V_th.
    P = +1 gives the SET (low-V_th) state, P = -1 the RESET (high-V_th) state.

    pattern: "alternate" (+,-,+,-,...) or "random" (P drawn uniformly).
    ``n_cycles`` writes of each polarity are performed.
    """
    dev = device or SIDPDevice(config, seed, switch_seed=switch_seed)
    form = dev.form() if not dev.formed else None
    if pattern == "alternate":
        seq = [+1, -1] * n_cycles
    elif pattern == "random":
        seq = [+1] * n_cycles + [-1] * n_cycles
        dev.rng.shuffle(seq)
    else:
        raise ValueError("pattern must be 'alternate' or 'random'")
    out = {+1: [], -1: []}
    vbi = {+1: [], -1: []}
    for p in seq:
        dev.write(p)
        vbi[p].append(dev.built_in_shift(+1))
        out[p].append(_vth(dev.read(+1)))
    return SOMResult(vth_set=np.array(out[+1]), vth_reset=np.array(out[-1]),
                     vth_form=_vth(form) if form is not None else float("nan"),
                     built_in_set=np.array(vbi[+1]), built_in_reset=np.array(vbi[-1]))


def device_ensemble(config: SIDPConfig, seeds: Iterable[int],
                    protocol: Callable[[SIDPConfig, int], object]) -> List[object]:
    """Run ``protocol(config, seed)`` for each seed (one device per seed)."""
    return [protocol(config, s) for s in seeds]


def with_te_te_fraction(config: SIDPConfig, te_te_fraction: float) -> SIDPConfig:
    """Copy of ``config`` with a uniform film of the given Te-Te fraction."""
    cfg = copy.deepcopy(config)
    cfg.device.layers = single_layer(te_te_fraction, cfg.device.thickness_cells)
    return cfg


def composition_sweep(config: SIDPConfig, te_te_fractions: Sequence[float],
                      protocol: Callable[[SIDPConfig], object]) -> Dict[float, object]:
    """Run ``protocol(cfg)`` for uniform films of each Te-Te fraction."""
    return {f: protocol(with_te_te_fraction(config, f)) for f in te_te_fractions}
