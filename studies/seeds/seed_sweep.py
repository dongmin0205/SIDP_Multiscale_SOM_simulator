"""Device-seed sweep at a FIXED parameter point: the ensemble of devices, where the measurement lies in it,
and the devices closest to the measurement (per composition).

    python studies/seeds/seed_sweep.py run    --point configs/mushroom_reference.yaml --n 2000 --seed0 10001 --workers 22
    python studies/seeds/seed_sweep.py analyse                 # -> results/seed_sweep/{devices,percentiles,closest}.csv
    python studies/seeds/seed_sweep.py replay --top 20 --k 5   # closest devices again with 5 other switching seeds
    python studies/seeds/seed_sweep.py analyse                 # adds the replay columns
    python studies/seeds/seed_sweep.py figures                 # histograms with the measurement marked

One job = one device (map seed) x one composition, `cycles` SOM cycles; resumable (one JSON per job).
The width trend is NOT used anywhere here. A device is chosen per composition, as each measured composition is its own device.
Per-device numbers (after `warmup` cycles): Vth,SET median, MW = median RESET - median SET, SET sigma/mu, RESET sigma/mu,
RWM = min RESET - max SET.
"""
import argparse
import json
import math
import os
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import yaml

OUT = Path("results/seed_sweep")
COMPS = [0.0, 6.3, 11.0, 14.7, 21.0, 26.0]
# Measurement: Vth TED Figs. 7, 9(b); MW TED Fig. 11; SET sigma/mu IEDM 2025 Fig. 14(a). None = no target.
EXP = {0.0: {"vth": 1.75, "mw": None, "cv": 0.185},
       6.3: {"vth": 2.05, "mw": 0.60, "cv": 0.13},
       11.0: {"vth": 2.25, "mw": 0.82, "cv": None},
       14.7: {"vth": 2.50, "mw": 0.59, "cv": 0.043},
       21.0: {"vth": 2.85, "mw": 0.09, "cv": 0.030},
       26.0: {"vth": 3.10, "mw": None, "cv": 0.034}}   # 26 % MW (-0.19 V) cannot be negative in the model
# Scales of the distance: 0.1 V for Vth and MW, a factor 1.3 for sigma/mu.
SCALE = {"vth": 0.1, "mw": 0.1, "cv": math.log(1.3)}


def _job(point, comp, seed, cycles, switch_seed, path):
    from sidp.experiments import som_cycles
    from sidp.sweep import make_config
    t0 = time.time()
    try:
        r = som_cycles(make_config(point, comp), cycles, seed=seed, switch_seed=switch_seed)
        rec = {"In": comp, "seed": seed, "switch_seed": switch_seed, "vth_set": [float(x) for x in r.vth_set],
               "vth_reset": [float(x) for x in r.vth_reset], "error": None}
    except Exception as e:
        rec = {"In": comp, "seed": seed, "switch_seed": switch_seed, "error": f"{type(e).__name__}: {e}"}
    rec["seconds"] = time.time() - t0
    tmp = Path(path).with_suffix(".tmp")
    tmp.write_text(json.dumps(rec))
    os.replace(tmp, path)
    return path


def _run(jobs, workers):
    os.environ.setdefault("OMP_NUM_THREADS", "1")
    done, t0 = 0, time.time()
    with ProcessPoolExecutor(workers) as ex:
        futs = [ex.submit(_job, *j) for j in jobs]
        for f in as_completed(futs):
            f.result()
            done += 1
            if done % 100 == 0 or done == len(jobs):
                el = time.time() - t0
                print(f"{done}/{len(jobs)} done, ETA {el / done * (len(jobs) - done) / 3600:.1f} h", flush=True)


def cmd_run(a):
    OUT.mkdir(parents=True, exist_ok=True)
    point = yaml.safe_load(Path(a.point).read_text())
    meta = {"point": point, "cycles": a.cycles, "warmup": a.warmup, "source": a.point}
    if (OUT / "meta.json").exists():
        old = json.loads((OUT / "meta.json").read_text())
        if old["point"] != point or old["cycles"] != a.cycles:
            raise SystemExit("results/seed_sweep holds another point or cycle count; move it away first")
    (OUT / "meta.json").write_text(json.dumps(meta, indent=1))
    (OUT / "runs").mkdir(exist_ok=True)
    comps = a.comps or COMPS
    # Interleave seeds so that a cut run still covers every composition equally.
    jobs = [(point, c, s, a.cycles, None, str(OUT / "runs" / f"In{c:g}_s{s}.json"))
            for s in range(a.seed0, a.seed0 + a.n) for c in comps]
    jobs = [j for j in jobs if not Path(j[-1]).exists()]
    print(f"{len(jobs)} jobs pending")
    _run(jobs, a.workers)


def _stats(rec, warmup):
    s = np.asarray(rec["vth_set"][warmup:], float)
    r = np.asarray(rec["vth_reset"][warmup:], float)
    ms, mr = float(np.median(s)), float(np.median(r))
    return {"vth": ms, "mw": mr - ms, "cv": float(np.std(s) / ms), "cv_reset": float(np.std(r) / mr),
            "c2c_set": float(np.std(s)), "c2c_reset": float(np.std(r)), "rwm": float(r.min() - s.max())}


def _distance(st, comp):
    d2, n = 0.0, 0
    for k, t in EXP[comp].items():
        if t is None:
            continue
        if k == "cv" and st[k] <= 0:
            return math.inf  # constant SET read over all cycles: limit of ln(cv / t)
        x = math.log(st[k] / t) if k == "cv" else st[k] - t
        d2 += (x / SCALE[k]) ** 2
        n += 1
    return math.sqrt(d2 / n)


def _load(pattern):
    meta = json.loads((OUT / "meta.json").read_text())
    rows = []
    for f in sorted((OUT / pattern[0]).glob(pattern[1])):
        rec = json.loads(f.read_text())
        if rec.get("error"):
            continue
        st = _stats(rec, meta["warmup"])
        rows.append({"In": rec["In"], "seed": rec["seed"], "switch_seed": rec.get("switch_seed"), **st,
                     "distance": _distance(st, rec["In"])})
    return rows


def _write(rows, name):
    import csv
    if not rows:
        return
    with open(OUT / name, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def cmd_analyse(a):
    dev = _load(("runs", "*.json"))
    _write(dev, "devices.csv")
    rep = _load(("replay", "*.json")) if (OUT / "replay").exists() else []
    perc, closest = [], []
    for c in COMPS:
        g = [r for r in dev if r["In"] == c]
        if not g:
            continue
        row = {"In": c, "devices": len(g)}
        for k in ("vth", "mw", "cv", "cv_reset", "rwm"):
            v = np.array([r[k] for r in g])
            row[f"{k}_mean"], row[f"{k}_sd"] = float(v.mean()), float(v.std())
            row[f"{k}_p5"], row[f"{k}_p50"], row[f"{k}_p95"] = (float(x) for x in np.percentile(v, [5, 50, 95]))
            t = EXP[c].get(k)
            row[f"{k}_exp"] = t
            row[f"{k}_exp_percentile"] = None if t is None else float(100 * np.mean(v <= t))
        perc.append(row)
        g = sorted(g, key=lambda r: r["distance"])
        for rank, r in enumerate(g[: a.top], 1):
            rr = [x for x in rep if x["In"] == c and x["seed"] == r["seed"]]
            out = {"In": c, "rank": rank, "of": len(g), "distance_percentile": 100 * rank / len(g), **r}
            if rr:
                out["replay_n"] = len(rr)
                out["replay_distance_mean"] = float(np.mean([x["distance"] for x in rr]))
                out["replay_distance_max"] = float(np.max([x["distance"] for x in rr]))
                out["replay_distance_percentile"] = float(100 * np.mean([x["distance"] <= out["replay_distance_mean"]
                                                                           for x in g]))
            closest.append(out)
    _write(perc, "percentiles.csv")
    _write(closest, "closest.csv")
    for r in perc:
        print({k: (round(v, 3) if isinstance(v, float) else v) for k, v in r.items()
               if k.endswith(("mean", "sd", "exp", "percentile")) or k in ("In", "devices")})


def cmd_replay(a):
    import csv
    meta = json.loads((OUT / "meta.json").read_text())
    (OUT / "replay").mkdir(exist_ok=True)
    rows = list(csv.DictReader(open(OUT / "closest.csv")))
    jobs = []
    for r in rows:
        if int(r["rank"]) > a.top:
            continue
        c, s = float(r["In"]), int(r["seed"])
        for k in range(1, a.k + 1):
            p = OUT / "replay" / f"In{c:g}_s{s}_w{k}.json"
            if not p.exists():
                jobs.append((meta["point"], c, s, meta["cycles"], k, str(p)))
    print(f"{len(jobs)} replay jobs pending")
    _run(jobs, a.workers)


def cmd_figures(a):
    import csv
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    dev = list(csv.DictReader(open(OUT / "devices.csv")))
    keys = [("vth", "Vth,SET (V)"), ("mw", "MW (V)"), ("cv", "SET sigma/mu"), ("rwm", "RWM per device (V)")]
    fig, ax = plt.subplots(len(COMPS), len(keys), figsize=(13, 2.1 * len(COMPS)))
    for i, c in enumerate(COMPS):
        g = [r for r in dev if float(r["In"]) == c]
        best = min(g, key=lambda r: float(r["distance"])) if g else None
        for j, (k, lab) in enumerate(keys):
            v = [float(r[k]) for r in g]
            if v:
                ax[i, j].hist(v, bins=40, color="0.6")
            t = EXP[c].get(k)
            if t is not None:
                ax[i, j].axvline(t, color="C3", label="measured")
            if best:
                ax[i, j].axvline(float(best[k]), color="C0", ls="--", label="closest device")
            ax[i, j].set_yticks([])
            if i == len(COMPS) - 1:
                ax[i, j].set_xlabel(lab)
            if j == 0:
                ax[i, j].set_ylabel("Te" if c == 0 else f"In {c:g} %")
    ax[0, 0].legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(OUT / "seed_distributions.png", dpi=150)
    print("wrote", OUT / "seed_distributions.png")


ap = argparse.ArgumentParser()
sub = ap.add_subparsers(dest="cmd", required=True)
p = sub.add_parser("run"); p.add_argument("--point", required=True); p.add_argument("--n", type=int, default=2000)
p.add_argument("--seed0", type=int, default=10001); p.add_argument("--cycles", type=int, default=300)
p.add_argument("--warmup", type=int, default=30); p.add_argument("--workers", type=int, default=max(1, (os.cpu_count() or 2) - 2))
p.add_argument("--comps", type=float, nargs="+"); p.set_defaults(f=cmd_run)
p = sub.add_parser("analyse"); p.add_argument("--top", type=int, default=20); p.set_defaults(f=cmd_analyse)
p = sub.add_parser("replay"); p.add_argument("--top", type=int, default=20); p.add_argument("--k", type=int, default=5)
p.add_argument("--workers", type=int, default=max(1, (os.cpu_count() or 2) - 2)); p.set_defaults(f=cmd_replay)
p = sub.add_parser("figures"); p.set_defaults(f=cmd_figures)
if __name__ == "__main__":
    a = ap.parse_args()
    a.f(a)
