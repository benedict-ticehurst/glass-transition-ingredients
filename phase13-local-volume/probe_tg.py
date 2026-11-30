"""Phase 13: local Tg from Voronoi volume and Debye-Waller factor, by distance from each interface.

Input: data/prof_<tag>.dat (fix ave/chunk, 0.5-sigma bins of polymer beads, one block per dT = 0.01 window:
       chunk, coord, count, density, <Voronoi volume>, <dr^2 over 1 tau>) and data/cool_<tag>.dat (step -> T).
Interfaces, per block: the two positions where the bead density crosses half the interior density
("half-density surfaces"). d_b = distance above the bottom one (substrate side for supported films),
d_t = distance below the top one (always a free surface).
Regions: B1 = d_b in [-0.5, 1.5), B2 = [1.5, 3), B3 = [3, 5); T1/T2/T3 the same from the top;
         interior = d_b >= 5 and d_t >= 5.
Per region, count-weighted means of v (Voronoi volume) and u2 (DWF); hinge fit (T <= tmax) -> Tg_v, Tg_u.
Caveat: Voronoi cells at a FREE surface are bounded by the shrink-wrapped box, so v in T1 (and in B1 of the
free film) is biased; those Tg_v are printed in brackets and not used. At the rough substrate the frozen
atoms bound the cells properly; at the smooth wall the cells reach the box bottom = the wall position.
Outputs: table, probe_summary.csv, figures/probe_tg.png
Usage: python probe_tg.py [--tmax 0.8] [--seeds 1 2 ...]
"""
import argparse
import glob
import os
import re
from collections import defaultdict

import numpy as np
import matplotlib.pyplot as plt

ap = argparse.ArgumentParser()
ap.add_argument("--tmax", type=float, default=0.8)
ap.add_argument("--seeds", type=int, nargs="*", default=None)
args = ap.parse_args()
TB_GRID = np.linspace(0.25, 0.75, 501)
EDGE = 0.745
REG = {"B1": ("b", -0.5, 1.5), "B2": ("b", 1.5, 3.0), "B3": ("b", 3.0, 5.0),
       "T3": ("t", 3.0, 5.0), "T2": ("t", 1.5, 3.0), "T1": ("t", -0.5, 1.5)}
ORDER = ["B1", "B2", "B3", "int", "T3", "T2", "T1"]
SYSTEMS = ["free", "smooth ε=2.0", "rough ε=0.235", "rough ε=0.78"]


def hinge(T, y):
    best = (np.inf, None)
    for Tb in TB_GRID:
        x = T - Tb
        A = np.column_stack([np.ones_like(T), x, np.maximum(x, 0)])
        c = np.linalg.lstsq(A, y, rcond=None)[0]
        s = np.sum((A @ c - y) ** 2)
        if s < best[0]:
            best = (s, Tb)
    return best[1]


def blocks(path):
    """Yield (step, array[nbin, 6]) per output block."""
    with open(path) as f:
        lines = [l for l in f if not l.startswith("#")]
    i = 0
    while i < len(lines):
        step, nch, _ = map(int, lines[i].split())
        rows = np.array([list(map(float, l.split())) for l in lines[i + 1:i + 1 + nch]])
        yield step, rows
        i += 1 + nch


def crossings(z, rho):
    """Bottom and top half-density surfaces."""
    inner = rho[rho > 0.7 * rho.max()]
    half = 0.5 * np.median(inner)
    above = np.where(rho >= half)[0]
    lo, hi = above[0], above[-1]
    zb = np.interp(half, [rho[lo - 1], rho[lo]], [z[lo - 1], z[lo]]) if lo > 0 else z[0]
    zt = np.interp(half, [rho[hi + 1], rho[hi]], [z[hi + 1], z[hi]]) if hi + 1 < len(z) else z[-1]
    return zb, zt


def run_profile(tag):
    c = np.loadtxt(f"data/cool_{tag}.dat", comments="#")
    st, Tc = c[:, 0], c[:, 1]
    out = []
    for k, (step, b) in enumerate(blocks(f"data/prof_{tag}.dat")):
        if k == 0 or step > st[-1] + 1:
            continue                                  # first block: dr^2 over ~0 time (junk)
        z, n, rho, v, u2 = b[:, 1], b[:, 2], b[:, 3], b[:, 4], b[:, 5]
        zb, zt = crossings(z, rho)
        db, dt = z - zb, zt - z
        row = [np.interp(step, st, Tc), zt - zb]
        masks = {r: ((db if s == "b" else dt) >= a) & ((db if s == "b" else dt) < e) for r, (s, a, e) in REG.items()}
        masks["int"] = (db >= 5) & (dt >= 5)
        for r in ORDER:
            m = masks[r] & (n > 0)
            w = n[m]
            row += [np.sum(w * v[m]) / w.sum(), np.sum(w * u2[m]) / w.sum()] if w.sum() > 0 else [np.nan, np.nan]
        out.append(row)
    a = np.array(out)
    return a[np.argsort(-a[:, 0])]


runs = defaultdict(dict)                 # system -> seed -> profile
for f in sorted(glob.glob("data/prof_*_r1e-3.dat")):
    tag = os.path.basename(f)[5:-4]
    if not os.path.exists(f"data/glass_{tag}.data"):
        print(f"skip {tag}: still running"); continue
    m = re.match(r"(free|smooth|rough)_h\d+_s(\d+)(?:_e([\d.]+))?_r", tag)
    seed = int(m.group(2))
    if args.seeds and seed not in args.seeds:
        continue
    runs[m.group(1) + (f" ε={m.group(3)}" if m.group(3) else "")][seed] = run_profile(tag)
if not runs:
    raise SystemExit("No finished runs yet.")

col = {r: 2 + 2 * i for i, r in enumerate(ORDER)}          # v column; u2 = +1
biased_v = lambda s, r: r == "T1" or (s == "free" and r == "B1")
res = {}                                                    # (sys, region, obs) -> {seed: Tg}
summary = []
print(f"hinge T <= {args.tmax}; Tg per region (seed mean ± sem), [..] = Voronoi biased at a free surface; * = grid edge")
for s in [x for x in SYSTEMS if x in runs]:
    seeds = sorted(runs[s])
    print(f"\n== {s}  ({len(seeds)} seeds)   film thickness (half-density) at T = 0.44: "
          f"{np.mean([np.interp(0.44, runs[s][k][::-1, 0], runs[s][k][::-1, 1]) for k in seeds]):.2f}")
    print(f"  {'region':>6} {'Tg_v (Voronoi)':>16} {'Tg_u (DWF)':>16}   u2(T=0.44)  per-seed Tg_v | Tg_u")
    for r in ORDER:
        cells = []
        for obs, off in (("v", 0), ("u", 1)):
            vals = {}
            for k in seeds:
                p = runs[s][k]; sel = (p[:, 0] <= args.tmax) & ~np.isnan(p[:, col[r] + off])
                if sel.sum() > 20:
                    vals[k] = hinge(p[sel, 0], p[sel, col[r] + off])
            res[(s, r, obs)] = vals
            x = np.array(list(vals.values()))
            cells.append((x.mean(), x.std(ddof=1) / np.sqrt(len(x)) if len(x) > 1 else np.nan, x))
        u44 = np.mean([np.interp(0.44, runs[s][k][::-1, 0], runs[s][k][::-1, col[r] + 1]) for k in seeds])
        fv = f"{cells[0][0]:.3f}±{cells[0][1]:.3f}"
        fv = f"[{fv}]" if biased_v(s, r) else f" {fv} "
        print(f"  {r:>6} {fv:>16} {cells[1][0]:9.3f}±{cells[1][1]:.3f}   {u44:9.3f}   "
              + " ".join(f"{t:.2f}" + ("*" if t >= EDGE else "") for t in cells[0][2]) + " | "
              + " ".join(f"{t:.2f}" + ("*" if t >= EDGE else "") for t in cells[1][2]))
        summary.append((s, r, cells[0][0], cells[0][1], cells[1][0], cells[1][1], u44, biased_v(s, r)))


def paired(a, b):
    d = np.array([a[k] - b[k] for k in a if k in b])
    return d.mean(), (d.std(ddof=1) / np.sqrt(len(d)) if len(d) > 1 else np.nan), int(np.sum(d > 0)), len(d)


print("\nPaired by seed, region minus the SAME run's interior (cancels seed-to-seed shifts):")
print(f"  {'system':>14} {'region':>6} {'ΔTg_v':>22} {'ΔTg_u':>22}")
for s in [x for x in SYSTEMS if x in runs]:
    for r in ["B1", "B2", "B3", "T3", "T2", "T1"]:
        out = []
        for obs in ("v", "u"):
            m, e, kp, n = paired(res[(s, r, obs)], res[(s, "int", obs)])
            t = f"{m:+.3f}±{e:.3f} ({kp}/{n}+)"
            out.append(f"[{t}]" if obs == "v" and biased_v(s, r) else t)
        print(f"  {s:>14} {r:>6} {out[0]:>22} {out[1]:>22}")
print("\nPaired by seed, substrate-side region minus the free film's bottom region (same film, same seed):")
for s in [x for x in SYSTEMS if x in runs and x != "free"]:
    if "free" not in runs:
        break
    for r in ["B1", "B2"]:
        m, e, kp, n = paired(res[(s, r, "u")], res[("free", r, "u")])
        print(f"  {s:>14} {r}: ΔTg_u = {m:+.3f} ± {e:.3f} ({kp}/{n}+)")
print("\nCross-check, interior Tg_v vs Tg_u vs the global film Tg (Phases 3/10: free 0.449, rough 0.454):")
for s in [x for x in SYSTEMS if x in runs]:
    m, e, kp, n = paired(res[(s, "int", "v")], res[(s, "int", "u")])
    print(f"  {s:>14}: interior Tg_v - Tg_u = {m:+.3f} ± {e:.3f}")

with open("probe_summary.csv", "w") as f:
    f.write("system,region,Tg_v,sem_v,Tg_u,sem_u,u2_T044,v_biased\n")
    for row in summary:
        f.write(",".join(str(x) if isinstance(x, (str, bool, np.bool_)) else f"{x:.4f}" for x in row) + "\n")

# ---- figure: Tg_u (DWF) and Tg_v (Voronoi) by region ----
fig, ax = plt.subplots(1, 2, figsize=(12, 4.5), sharey=True)
colors = {"free": "k", "smooth ε=2.0": "tab:gray", "rough ε=0.235": "tab:purple", "rough ε=0.78": "tab:green"}
x = np.arange(len(ORDER))
for s in [x_ for x_ in SYSTEMS if x_ in runs]:
    S = {r[1]: r for r in summary if r[0] == s}
    for a, (i, j, lab) in zip(ax, ((4, 5, "Debye-Waller ⟨u²⟩"), (2, 3, "Voronoi volume"))):
        y = np.array([S[r][i] for r in ORDER]); e = np.array([S[r][j] for r in ORDER])
        if lab.startswith("Voronoi"):
            ok = np.array([not S[r][7] for r in ORDER])
            y = np.where(ok, y, np.nan)
        a.errorbar(x + 0.06 * SYSTEMS.index(s), y, yerr=e, fmt="o-", color=colors[s], capsize=3, label=s)
        a.set_title(f"local Tg from {lab}")
for a in ax:
    a.axhline(0.466, color="tab:red", lw=0.8, label="bulk (fixed area)")
    a.set_xticks(x, ["0-1.5σ", "1.5-3σ", "3-5σ", "interior", "3-5σ", "1.5-3σ", "0-1.5σ"])
    a.set_xlabel("bottom interface (substrate / free)  →  interior  →  top free surface")
ax[0].set_ylabel("local Tg"); ax[0].legend(fontsize=8)
fig.tight_layout()
os.makedirs("figures", exist_ok=True)
fig.savefig("figures/probe_tg.png", dpi=200)
print("\nSaved figures/probe_tg.png and probe_summary.csv")
