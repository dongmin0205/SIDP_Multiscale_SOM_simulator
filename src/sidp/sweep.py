"""Resumable, parallel parameter sweeps.

A sweep is described by a YAML file::

    name: mw_stage1
    compositions: [0, 6.3, 11, 14.7, 21]   # In %, 0 = pure Te
    devices: 8                             # device seeds per composition
    cycles: 150                            # SOM cycles (each = one SET + one RESET)
    warmup: 30                             # cycles discarded before statistics
    seed0: 1
    base:                                  # overrides applied to every run
      memory.screening_length_nm: 4.0
    grid:                                  # Cartesian product of these
      comp.retention_E0_eV: [0.05, 0.1, 0.15]
      quench.sigma_interface_nm: [3, 5, 8]
    # or, instead of grid, an explicit list of override dicts:
    # points:
    #   - {comp.retention_E0_eV: 0.1}

Keys starting with ``comp.`` are arguments of
:func:`sidp.compositions.composition_config` (``retention_E0_eV``,
``icohp_std_eV``, ``carrier``); every other key is a dotted path in
:class:`sidp.config.SIDPConfig`, applied *before* the composition scaling.

One job = (parameter point, composition, device seed): one ``som_cycles``
run. Each job writes ``<out>/runs/<point_id>/In<x>_s<seed>.json``; existing
files are skipped, so an interrupted sweep continues where it stopped.
``<out>/summary.csv`` (per point and composition) and ``<out>/ranking.csv``
(per point, with the acceptance checks) are rebuilt at the end, or at any
time with ``--aggregate-only``.

Run:  sidp-sweep sweeps/mw_stage1.yaml --out results/mw_stage1 --workers 60
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import itertools
import json
import logging
import os
import sys
import time
from multiprocessing import TimeoutError as PoolTimeout, get_context
from pathlib import Path
from typing import Dict, List

import numpy as np
import yaml

#: Acceptance targets. Plausibility windows, not fits.
TARGETS = {
    "vth_set_range": (1.6, 3.0),        # V, median Vth,SET for every composition
    "mw_peak_range": (0.5, 0.9),        # V, maximum MW over the In compositions
    "mw_peak_comps": (6.3, 11.0, 14.7), # the MW maximum must be at one of these
    "c2c_tolerance": 0.01,              # V, allowed inversion in the C2C order
}

#: Print a "still working" line when nothing was printed for this many seconds.
HEARTBEAT_S = 30.0


# ---------------------------------------------------------------- spec / jobs
def load_spec(path: str) -> dict:
    with open(path, encoding="utf-8") as f:
        spec = yaml.safe_load(f)
    spec.setdefault("compositions", [0, 6.3, 11, 14.7, 21])
    spec.setdefault("devices", 8)
    spec.setdefault("cycles", 150)
    spec.setdefault("warmup", 30)
    spec.setdefault("seed0", 1)
    spec.setdefault("base", {})
    if "points" in spec:
        points = [dict(p) for p in spec["points"]]
    else:
        grid = spec.get("grid", {}) or {}
        keys = list(grid)
        points = [dict(zip(keys, vals)) for vals in itertools.product(*(grid[k] for k in keys))]
    spec["_points"] = [{**spec["base"], **p} for p in points] or [dict(spec["base"])]
    return spec


def point_id(point: dict) -> str:
    return hashlib.sha1(json.dumps(point, sort_keys=True).encode()).hexdigest()[:10]


def make_config(point: dict, in_percent: float):
    from .compositions import composition_config
    from .config import SIDPConfig, single_layer
    cfg_over = {k: v for k, v in point.items() if not k.startswith("comp.")}
    comp_args = {k[5:]: v for k, v in point.items() if k.startswith("comp.")}
    d = SIDPConfig().to_dict()
    for path, value in cfg_over.items():
        node = d
        *head, last = path.split(".")
        for h in head:
            node = node[h]
        if last not in node:
            raise KeyError(f"unknown config key {path!r}")
        node[last] = value
    base = SIDPConfig.from_dict(d)
    if float(in_percent) == 0.0:
        cfg = composition_config(6.3, base=base, **comp_args)
        cfg.device.layers = single_layer(1.0, cfg.device.thickness_cells)
        cfg.name = "Te"
    else:
        cfg = composition_config(float(in_percent), base=base, **comp_args)
    return cfg.validate()


def job_path(out: Path, pid: str, in_percent: float, seed: int) -> Path:
    return out / "runs" / pid / f"In{float(in_percent):g}_s{seed}.json"


def _run_job(args):
    out, pid, point, in_percent, seed, cycles = args
    from .experiments import som_cycles
    path = job_path(Path(out), pid, in_percent, seed)
    t0 = time.time()
    try:
        cfg = make_config(point, in_percent)
        r = som_cycles(cfg, cycles, seed=seed)
        rec = {"point_id": pid, "In": in_percent, "seed": seed, "cycles": cycles,
               "vth_form": r.vth_form, "vth_set": [float(x) for x in r.vth_set],
               "vth_reset": [float(x) for x in r.vth_reset],
               "seconds": time.time() - t0, "error": None}
    except Exception as e:  # keep going; the error is recorded and reported
        rec = {"point_id": pid, "In": in_percent, "seed": seed, "cycles": cycles,
               "error": f"{type(e).__name__}: {e}", "seconds": time.time() - t0}
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(rec))
    os.replace(tmp, path)
    return pid, in_percent, seed, rec["seconds"], rec["error"]


def pending_jobs(spec: dict, out: Path) -> List[tuple]:
    jobs = []
    for point in spec["_points"]:
        pid = point_id(point)
        for In in spec["compositions"]:
            for k in range(spec["devices"]):
                seed = spec["seed0"] + k
                if not job_path(out, pid, In, seed).exists():
                    jobs.append((str(out), pid, point, In, seed, spec["cycles"]))
    return jobs


# ---------------------------------------------------------------- aggregation
def _stats(recs: List[dict], warmup: int) -> Dict[str, float]:
    S = [np.asarray(r["vth_set"][warmup:]) for r in recs]
    R = [np.asarray(r["vth_reset"][warmup:]) for r in recs]
    s, rr = np.concatenate(S), np.concatenate(R)
    ok = np.isfinite(s).all() and np.isfinite(rr).all()
    return {
        "n_devices": len(recs),
        "vth_set_med": float(np.nanmedian(s)), "vth_reset_med": float(np.nanmedian(rr)),
        "MW": float(np.nanmedian(rr) - np.nanmedian(s)),
        "MW_dev_sd": float(np.std([np.nanmedian(b) - np.nanmedian(a) for a, b in zip(S, R)])),
        "c2c_set": float(np.mean([np.nanstd(a) for a in S])),
        "c2c_reset": float(np.mean([np.nanstd(b) for b in R])),
        "d2d_set": float(np.std([np.nanmedian(a) for a in S])),
        "RWM": float(np.nanmin(rr) - np.nanmax(s)),
        "drift_set": float(np.nanmedian(np.concatenate([a[-len(a) // 4:] for a in S]))
                           - np.nanmedian(np.concatenate([a[:len(a) // 4] for a in S]))),
        "all_switched": bool(ok),
    }


def evaluate(rows: List[dict]) -> dict:
    """Acceptance checks of one parameter point (rows = its compositions)."""
    by = {r["In"]: r for r in rows}
    comps = sorted(by)
    tol = TARGETS["c2c_tolerance"]
    c2c = [by[c]["c2c_set"] for c in comps]
    inversions = sum(1 for a, b in zip(c2c, c2c[1:]) if b > a + tol)
    lo, hi = TARGETS["vth_set_range"]
    vth_ok = all(lo <= by[c]["vth_set_med"] <= hi for c in comps)
    in_comps = [c for c in comps if c > 0]
    mw = [by[c]["MW"] for c in in_comps]
    res = {"c2c_inversions": inversions, "vth_in_range": vth_ok}
    if mw:
        k = int(np.argmax(mw))
        peak_c, peak = in_comps[k], mw[k]
        after = mw[k:]
        res.update(mw_peak=peak, mw_peak_at=peak_c,
                   mw_peak_ok=(TARGETS["mw_peak_range"][0] <= peak <= TARGETS["mw_peak_range"][1]
                               and peak_c in TARGETS["mw_peak_comps"]),
                   mw_decreasing_after_peak=all(b <= a + 0.02 for a, b in zip(after, after[1:])),
                   mw_last_over_peak=mw[-1] / peak if peak > 0 else float("nan"))
    res["all_switched"] = all(by[c]["all_switched"] for c in comps)
    res["accept"] = bool(res["all_switched"] and inversions == 0 and vth_ok
                         and res.get("mw_peak_ok", False) and res.get("mw_decreasing_after_peak", False))
    # score: lower is better (soft distance to the windows)
    pen = inversions + (0 if vth_ok else 1) + (0 if res.get("mw_peak_ok") else 1) \
        + (0 if res.get("mw_decreasing_after_peak") else 1)
    res["score"] = pen + abs(res.get("mw_peak", 0) - 0.7) + max(0.0, res.get("mw_last_over_peak", 1) - 0.5)
    return res


def aggregate(spec: dict, out: Path) -> None:
    rows, ranking, errors = [], [], []
    for point in spec["_points"]:
        pid = point_id(point)
        prow = []
        for In in spec["compositions"]:
            recs = []
            for k in range(spec["devices"]):
                p = job_path(out, pid, In, spec["seed0"] + k)
                if p.exists():
                    rec = json.loads(p.read_text())
                    (errors if rec.get("error") else recs).append(rec)
            if not recs:
                continue
            row = {"point_id": pid, "In": In, **point, **_stats(recs, spec["warmup"])}
            rows.append(row)
            prow.append(row)
        if len(prow) == len(spec["compositions"]):
            ranking.append({"point_id": pid, **point, **evaluate(prow),
                            **{f"MW_In{r['In']:g}": round(r["MW"], 3) for r in prow},
                            **{f"c2c_In{r['In']:g}": round(r["c2c_set"], 3) for r in prow},
                            **{f"Vset_In{r['In']:g}": round(r["vth_set_med"], 3) for r in prow}})
    ranking.sort(key=lambda r: r["score"])
    for name, data in (("summary.csv", rows), ("ranking.csv", ranking)):
        if data:
            keys = list(dict.fromkeys(k for r in data for k in r))
            with open(out / name, "w", newline="") as f:
                w = csv.DictWriter(f, fieldnames=keys)
                w.writeheader()
                w.writerows(data)
    (out / "errors.json").write_text(json.dumps(
        [{k: e[k] for k in ("point_id", "In", "seed", "error")} for e in errors], indent=1))
    logging.info("aggregated %d rows, %d complete points (%d accepted), %d errors",
                 len(rows), len(ranking), sum(r["accept"] for r in ranking), len(errors))


# ---------------------------------------------------------------- main
def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="sidp-sweep", description=__doc__.split("\n\n")[0])
    ap.add_argument("spec", help="sweep YAML")
    ap.add_argument("--out", help="output folder (default results/<name>)")
    ap.add_argument("--workers", type=int, default=max(1, (os.cpu_count() or 2) - 1))
    ap.add_argument("--aggregate-only", action="store_true")
    ap.add_argument("--dry-run", action="store_true", help="print the job count and exit")
    ap.add_argument("--max-jobs", type=int, default=None, help="run at most N jobs (testing)")
    ap.add_argument("--aggregate-every", type=int, default=600, help="seconds between summaries")
    a = ap.parse_args(argv)

    spec = load_spec(a.spec)
    out = Path(a.out or Path("results") / spec.get("name", Path(a.spec).stem))
    out.mkdir(parents=True, exist_ok=True)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s",
                        handlers=[logging.FileHandler(out / "sweep.log"), logging.StreamHandler()])
    (out / "spec.yaml").write_text(yaml.safe_dump({k: v for k, v in spec.items() if k != "_points"}))
    (out / "points.json").write_text(json.dumps({point_id(p): p for p in spec["_points"]}, indent=1))

    if a.aggregate_only:
        aggregate(spec, out)
        return 0
    jobs = pending_jobs(spec, out)
    total = len(spec["_points"]) * len(spec["compositions"]) * spec["devices"]
    logging.info("%s: %d points x %d compositions x %d devices = %d jobs, %d pending, %d workers",
                 spec.get("name"), len(spec["_points"]), len(spec["compositions"]), spec["devices"],
                 total, len(jobs), a.workers)
    if a.dry_run:
        return 0
    if a.max_jobs:
        jobs = jobs[:a.max_jobs]
    for pid in {j[1] for j in jobs}:
        (out / "runs" / pid).mkdir(parents=True, exist_ok=True)
    os.environ.setdefault("OMP_NUM_THREADS", "1")
    t0 = last = said = time.time()
    done, secs = 0, 0.0
    # "fork" does not exist on Windows and is unsafe on macOS
    ctx = get_context("fork" if sys.platform.startswith("linux") else "spawn")
    with ctx.Pool(a.workers, maxtasksperchild=200) as pool:
        results = pool.imap_unordered(_run_job, jobs, chunksize=1)
        while done < len(jobs):
            try:
                pid, In, seed, s, err = results.next(timeout=max(0.0, said + HEARTBEAT_S - time.time()))
            except PoolTimeout:
                logging.info("still working: %d/%d done, %.1f min so far", done, len(jobs), (time.time() - t0) / 60)
                said = time.time()
                continue
            done += 1
            secs += s
            if err:
                logging.warning("job %s In%g s%d failed: %s", pid, In, seed, err)
            if done % 50 == 0 or done == len(jobs):
                rate = done / (time.time() - t0)
                logging.info("%d/%d done, %.1f s/job, ETA %.1f h", done, len(jobs), secs / done,
                             (len(jobs) - done) / rate / 3600)
                said = time.time()
            if time.time() - last > a.aggregate_every:
                aggregate(spec, out)
                last = time.time()
    aggregate(spec, out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
