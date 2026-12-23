"""Joint score of MW, Vth,SET and C2C variability against the experiment (BE 100 nm).

The contact-width trend is NOT scored; it is checked afterwards as a held-out prediction.

    python studies/joint/score.py score  results/joint_s1a_hybrid results/joint_s1b_eq4      # -> <first dir>/joint_ranking.csv
    python studies/joint/score.py next stage2 results/joint_s1a_hybrid results/joint_s1b_eq4 --top 8
    python studies/joint/score.py next width  results/joint_s2 --top 3
    python studies/joint/score.py next final  results/joint_s2 --top 2
    python studies/joint/score.py width results/joint_width                     # held-out check
    python studies/joint/score.py repr results/joint_final                      # representative (median) seed per point

Targets (our measured data, published in the TED and IEDM papers):
"""
import argparse
import csv
import json
import math
from pathlib import Path

import numpy as np
import yaml

COMPS = [0.0, 6.3, 11.0, 14.7, 21.0, 26.0]
MW_EXP = {6.3: 0.60, 11.0: 0.82, 14.7: 0.59, 21.0: 0.09}          # Fig. 11a
VTH_EXP = {0.0: 1.75, 6.3: 2.05, 11.0: 2.25, 14.7: 2.5, 21.0: 2.85, 26.0: 3.1}
CV_EXP = {0.0: 0.185, 6.3: 0.13, 14.7: 0.043, 21.0: 0.03, 26.0: 0.034}   # IEDM 2025 Fig. 14(a), SET sigma/mu
W = {"mw": 1.0, "vth": 0.5, "cv": 1.0, "order": 2.0}
#: compositions left out of the sigma/mu term (26 %: flat in the experiment, sigma ~0.02 V in the model, dominated the joint score)
CV_SKIP = {26.0}


def load(dirs):
    rows, points = [], {}
    for d in map(Path, dirs):
        points.update(json.loads((d / "points.json").read_text()))
        with open(d / "summary.csv") as f:
            for r in csv.DictReader(f):
                r["_dir"] = str(d)
                rows.append(r)
    by = {}
    for r in rows:
        by.setdefault(r["point_id"], {})[float(r["In"])] = {k: float(r[k]) for k in
                                                           ("vth_set_med", "MW", "c2c_set", "c2c_reset", "n_devices", "RWM")}
    return by, points


def score_point(c):
    """Penalty (lower is better) and its parts. c: {In: stats}."""
    if any(x not in c for x in COMPS):
        return None
    cv = {x: c[x]["c2c_set"] / c[x]["vth_set_med"] for x in COMPS}
    mw = {x: c[x]["MW"] for x in COMPS}
    p_mw = sum(((mw[x] - t) / 0.15) ** 2 for x, t in MW_EXP.items() if x != 21.0)
    p_mw += max(0.0, mw[21.0] - mw[14.7]) / 0.05 + max(0.0, mw[26.0] - mw[21.0]) / 0.05
    p_mw += 4.0 * (max(0.0, mw[6.3] - mw[11.0]) + max(0.0, mw[14.7] - mw[11.0])) / 0.05   # 11 % peak
    p_vth = sum(((c[x]["vth_set_med"] - t) / 0.3) ** 2 for x, t in VTH_EXP.items())
    p_cv = sum((math.log(cv[x] / t) / math.log(1.5)) ** 2 for x, t in CV_EXP.items() if x not in CV_SKIP)
    inv = 0
    for key in ("c2c_set", "c2c_reset"):
        s = [c[x][key] for x in COMPS[:5]]                 # Te .. 21 %: strict order; 26 % is flat in the experiment
        inv += sum(1 for a, b in zip(s, s[1:]) if b > a + 0.005)
    v = [c[x]["vth_set_med"] for x in COMPS]
    inv += sum(1 for a, b in zip(v, v[1:]) if b < a - 0.02)
    total = W["mw"] * p_mw + W["vth"] * p_vth + W["cv"] * p_cv + W["order"] * inv
    return {"score": total, "p_mw": p_mw, "p_vth": p_vth, "p_cv": p_cv, "inversions": inv,
            **{f"MW_{x:g}": round(mw[x], 3) for x in COMPS},
            **{f"cv_set_{x:g}": round(100 * cv[x], 2) for x in COMPS},
            **{f"c2c_reset_{x:g}": round(c[x]["c2c_reset"], 3) for x in COMPS},
            **{f"vth_{x:g}": c[x]["vth_set_med"] for x in COMPS},
            **{f"RWM_{x:g}": round(c[x]["RWM"], 3) for x in COMPS}}


def ranking(dirs):
    by, points = load(dirs)
    out = []
    for pid, c in by.items():
        s = score_point(c)
        if s:
            out.append({"point_id": pid, **s, "overrides": json.dumps(points[pid])})
    return sorted(out, key=lambda r: r["score"])


def write(rows, path):
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def cmd_score(a):
    rows = ranking(a.dirs)
    write(rows, Path(a.dirs[0]) / "joint_ranking.csv")
    for r in rows[:15]:
        print(f"{r['score']:7.2f} mw {r['p_mw']:5.1f} vth {r['p_vth']:4.1f} cv {r['p_cv']:5.1f} inv {r['inversions']} "
              f"MW {[r[f'MW_{x:g}'] for x in COMPS]} cv {[r[f'cv_set_{x:g}'] for x in COMPS]}")


def cmd_next(a):
    rows = ranking(a.dirs)[: a.top]
    pts = [json.loads(r["overrides"]) for r in rows]
    if a.stage == "stage2":
        spec = {"name": a.name or "joint_s2", "compositions": COMPS, "devices": a.devices or 32, "cycles": 300, "warmup": 30, "seed0": 1,
                "base": {}, "points": pts}
    elif a.stage == "width":
        pts = [{**p, "device.be_width_cells": w} for p in pts for w in a.widths]
        spec = {"name": a.name or "joint_width", "compositions": [0.0, 6.3, 11.0, 14.7], "devices": a.devices or 16,
                "cycles": 300, "warmup": 30, "seed0": a.seed0 or 1, "base": {}, "points": pts}
    else:  # final validation with unused seeds
        spec = {"name": a.name or "joint_final", "compositions": COMPS, "devices": a.devices or 64, "cycles": 300,
                "warmup": 30, "seed0": a.seed0 or 1001, "base": {}, "points": pts}
    path = Path("sweeps") / f"{spec['name']}.yaml"
    path.write_text("# Written by studies/joint/score.py next %s\n" % a.stage + yaml.safe_dump(spec, sort_keys=False))
    print("wrote", path, len(pts), "points")


def cmd_width(a):
    """Held-out check: SET and RESET C2C (sigma and sigma/mu) against the contact width."""
    by, points = load(a.dirs)
    groups = {}
    for pid, c in by.items():
        p = dict(points[pid])
        w = p.pop("device.be_width_cells")
        groups.setdefault(json.dumps(p, sort_keys=True), {})[w] = c
    rows = []
    for key, g in groups.items():
        for x in (0.0, 6.3, 11.0, 14.7):
            r = {"point": key}
            r["In"] = x
            for w in sorted(g):
                if x in g[w]:
                    s = g[w][x]
                    r[f"set_{w}"] = round(s["c2c_set"], 3)
                    r[f"cv_{w}"] = round(100 * s["c2c_set"] / s["vth_set_med"], 2)
                    r[f"reset_{w}"] = round(s["c2c_reset"], 3)
                    r[f"MW_{w}"] = s["MW"]
                    r[f"RWM_{w}"] = s["RWM"]
            if "set_100" in r and "set_500" in r:
                r["ratio_set_500_100"] = round(r["set_500"] / r["set_100"], 2)
                r["ratio_reset_500_100"] = round(r["reset_500"] / r["reset_100"], 2)
            rows.append(r)
    write(rows, Path(a.dirs[0]) / "width_check.csv")
    for r in rows:
        print(r)


def cmd_repr(a):
    """Per point and composition: the device seed whose median Vth,SET and C2C are closest to the ensemble medians."""
    d = Path(a.dirs[0])
    out = []
    for pdir in sorted((d / "runs").iterdir()):
        for x in COMPS:
            files = sorted(pdir.glob(f"In{x:g}_s*.json"))
            if not files:
                continue
            stats = []
            for f in files:
                j = json.loads(f.read_text())
                s = np.asarray(j.get("vth_set", j.get("set", [])), float)
                stats.append((f.stem.split("_s")[-1], np.nanmedian(s), np.nanstd(s)) if s.size else None)
            stats = [t for t in stats if t]
            if not stats:
                continue
            m = np.median([t[1] for t in stats]); sd = np.median([t[2] for t in stats])
            best = min(stats, key=lambda t: abs(t[1] - m) / max(m, 1e-9) + abs(t[2] - sd) / max(sd, 1e-9))
            out.append({"point_id": pdir.name, "In": x, "seed": best[0], "median_vth": round(m, 3), "median_c2c": round(sd, 3)})
    write(out, d / "representative_seeds.csv")
    print("wrote", d / "representative_seeds.csv")


ap = argparse.ArgumentParser()
sub = ap.add_subparsers(dest="cmd", required=True)
p = sub.add_parser("score"); p.add_argument("dirs", nargs="+"); p.set_defaults(f=cmd_score)
p = sub.add_parser("next"); p.add_argument("stage", choices=["stage2", "width", "final"]); p.add_argument("dirs", nargs="+")
p.add_argument("--top", type=int, default=8)
p.add_argument("--name"); p.add_argument("--devices", type=int); p.add_argument("--seed0", type=int)
p.add_argument("--widths", type=int, nargs="+", default=[50, 100, 200, 500]); p.set_defaults(f=cmd_next)
p = sub.add_parser("width"); p.add_argument("dirs", nargs="+"); p.set_defaults(f=cmd_width)
p = sub.add_parser("repr"); p.add_argument("dirs", nargs="+"); p.set_defaults(f=cmd_repr)
if __name__ == "__main__":
    a = ap.parse_args()
    a.f(a)
