"""Phase 22: grafting substrate. h = 6 films, 30 seeds per arm, graded against the README predictions.

Arms (this phase): g256 / g64 (fast, saturating grafting on 256 / 64 sites), ref / ann (activated grafting on 256
sites, without / with 4000 tau at Ta = 0.52). Paired by seed with Phase 21's plain rough eps 0.78 and free films
(same equilibrated film, same velocity seed). Bulk: Phase 21's 18 fixed-area seeds.
Film Tg: hinge of h(T), T <= 0.8 (as Phase 21). Local: Debye-Waller <u^2> hinge in the substrate layer (B1, z 0-1.5),
the top 1.5 sigma (T1) and the whole film.
Usage: python graft.py [--p1 3e-4]
"""
import argparse
import csv
import glob
import os

import numpy as np
import matplotlib.pyplot as plt
from scipy import stats

os.chdir(os.path.dirname(os.path.abspath(__file__)))
ap = argparse.ArgumentParser()
ap.add_argument("--p1", default="3e-4")
args = ap.parse_args()
P21 = "../phase21-thin-stats"
GRID = np.linspace(0.25, 0.75, 501)
TC = np.round(np.arange(0.21, 0.80, 0.01), 3)
SEEDS = range(1, 31)
NBOOT = 1000
ARMS = {"g256": "g256_fast", "g64": "g64_fast", "ref": f"slow{args.p1}_ref", "ann": f"slow{args.p1}_ann"}
LAB = {"free": "free-standing (Ph. 21)", "plain": "plain rough ε 0.78 (Ph. 21)", "g64": "64 grafts (fast)",
       "g256": "256 grafts (fast)", "ref": "activated grafting", "ann": "activated + anneal"}
TICK = {"free": "free\n(Ph. 21)", "plain": "plain\n(Ph. 21)", "g64": "64 grafts\nfast", "g256": "256 grafts\nfast",
        "ref": "activated\ngrafting", "ann": "activated\n+ anneal"}
NS = {"g256": 256, "g64": 64, "ref": 256, "ann": 256}


def hinge(T, y, grid=GRID):
    best = (np.inf, None)
    for Tb in grid:
        x = T - Tb
        A = np.column_stack([np.ones_like(T), x, np.maximum(x, 0)])
        c = np.linalg.lstsq(A, y, rcond=None)[0]
        s = np.sum((A @ c - y) ** 2)
        if s < best[0]:
            best = (s, Tb)
    return best[1]


def p21(x, s):
    if x == "bulk":
        return f"../phase03-films/data/cool_bulkuni_s{s}.dat" if s <= 6 else f"{P21}/data/cool_bulkuni_s{s}.dat"
    if x == "free":
        return f"../phase03-films/data/cool_h6_s{s}.dat" if s <= 6 else f"{P21}/data/cool_h6_s{s}.dat"
    return (f"../phase08-rough/data/cool_h6_s{s}_e0.78_r1e-3.dat" if s <= 3 else f"../phase17-thin/data/cool_h6_s{s}_e0.78_r1e-3.dat"
            if s <= 6 else f"{P21}/data/cool_h6_s{s}_e0.78_r1e-3.dat")


def curve(d):
    sel = d[:, 1] <= 0.8
    o = np.argsort(d[:, 1])
    return hinge(d[sel, 1], d[sel, 2]), np.interp(TC, d[o, 1], d[o, 2])


def blocks(path):
    out, lines = [], open(path).read().split("\n")
    i = 0
    while i < len(lines):
        p = lines[i].split()
        if len(p) == 3 and not lines[i].startswith("#"):
            nb = int(p[1])
            out.append((int(p[0]), np.array([[float(v) for v in l.split()] for l in lines[i + 1:i + 1 + nb]])))
            i += nb + 1
        else:
            i += 1
    return out


def local(lbl, parts=("1", "2")):
    """DWF per window: T, B1, T1, whole film (count-weighted <u^2>)."""
    rows = []
    for part in parts:
        c = np.loadtxt(f"data/cool_{lbl}_{part}.dat", ndmin=2)
        for k, (step, b) in enumerate(blocks(f"data/prof_{lbl}_{part}.dat")):
            if k == 0:
                continue
            z, n, rho, u2 = b[:, 1], b[:, 2], b[:, 3], b[:, 4]
            top = z[np.nonzero(rho > 0.5 * np.median(rho[n > 0]))[0][-1]] + 0.25
            def w(m):
                m = m & (n > 0)
                return np.sum(n[m] * u2[m]) / n[m].sum()
            rows.append([np.interp(step, c[:, 0], c[:, 1]), w((z > 0) & (z < 1.5)), w(z > top - 1.5), w(z > -9)])
    a = np.array(rows)
    a = a[a[:, 0] <= 0.8]
    return {r: hinge(a[:, 0], a[:, i + 1]) for i, r in enumerate(("B1", "T1", "all"))}


TG, CUR, LOC, GR = {}, {}, {}, {}
for x in ("bulk", "free", "plain"):
    for s in (range(1, 19) if x == "bulk" else SEEDS):
        p = p21(x, s)
        if os.path.exists(p):
            TG[x, s], CUR[x, s] = curve(np.loadtxt(p, comments="#", ndmin=2))
for a, suf in ARMS.items():
    for s in SEEDS:
        lbl = f"h6_s{s}_{suf}"
        if not os.path.exists(f"data/glass_{lbl}.data"):
            continue
        d1, d2 = (np.loadtxt(f"data/cool_{lbl}_{p}.dat", ndmin=2) for p in "12")
        TG[a, s], CUR[a, s] = curve(np.vstack([d1, d2]))
        LOC[a, s] = local(lbl)
        an = np.loadtxt(f"data/anneal_{lbl}.dat", ndmin=2) if a == "ann" else None
        ns = NS[a]
        d = np.vstack([d1, d2])
        g047 = np.interp(0.47, d[::-1, 1], d[::-1, 7])
        GR[a, s] = dict(start=d1[0, 7] / ns, at_Ta=d1[-1, 7] / ns, after_anneal=(an[-1, 4] if an is not None and len(an) else d1[-1, 7]) / ns,
                        end=d2[-1, 7] / ns, below047=(d2[-1, 7] - g047) / max(d2[-1, 7], 1))
        if an is not None and len(an):
            GR[a, s]["trace"] = an[:, [0, 4]]

# post hoc: reheat-cool cycles (0.2 -> 0.80 -> 0.2, grafting off) of the ann / ref glasses; Tg from each branch
for k in ("ann", "ref"):
    for s in SEEDS:
        lbl = f"cyc_s{s}_{k}_Tr0.80"
        if not os.path.exists(f"data/glass_{lbl}.data"):
            continue
        for br in ("c", "h"):
            d = np.loadtxt(f"data/cool_{lbl}_{br}.dat", ndmin=2)
            TG[f"cyc{br}_{k}", s], CUR[f"cyc{br}_{k}", s] = curve(d)
            LOC[f"cyc{br}_{k}", s] = local(lbl, (br,))
        GR[f"cyc_{k}", s] = d[-1, 7] / 256

seeds = lambda x: [s for s in SEEDS if (x, s) in TG]
bulk = np.array([TG["bulk", s] for s in range(1, 19) if ("bulk", s) in TG])
TB, TBe = bulk.mean(), bulk.std(ddof=1) / np.sqrt(len(bulk))
print(f"runs: " + "  ".join(f"{x} {len(seeds(x))}" for x in ("free", "plain", *ARMS)) + f"  bulk {len(bulk)}")
print(f"\nBulk (Phase 21, fixed area): {TB:.4f} ± {TBe:.4f} (n = {len(bulk)})")


def ci(v, extra=0.0):
    v = np.asarray(v); n = len(v)
    se = np.sqrt((v.std(ddof=1) / np.sqrt(n)) ** 2 + extra ** 2)
    t = stats.t.ppf(0.975, n - 1)
    return v.mean(), se, v.mean() - t * se, v.mean() + t * se


def pooled(x, rng):
    ss = seeds(x)
    norm = lambda k: CUR[k] / CUR[k][-1]
    bs = list(range(1, 19))
    def tg(sel, bsel):
        y = np.mean([norm((x, s)) for s in sel], 0); yb = np.mean([norm(("bulk", s)) for s in bsel], 0)
        return hinge(TC, y, np.linspace(0.30, 0.70, 401)) - hinge(TC, yb, np.linspace(0.30, 0.70, 401))
    c = tg(ss, bs)
    boot = [tg(rng.choice(ss, len(ss)), rng.choice(bs, len(bs))) for _ in range(NBOOT)]
    return c, np.percentile(boot, 2.5), np.percentile(boot, 97.5)


rows, R = [], {}
print("\n1. Film Tg − bulk (per-seed fits, 95 %) and pooled curve (bootstrap 95 %)")
rng = np.random.default_rng(22)
for x in ("free", "plain", "g64", "g256", "ref", "ann"):
    if not seeds(x):
        continue
    m, se, lo, hi = ci([TG[x, s] - TB for s in seeds(x)], TBe)
    pc, plo, phi = pooled(x, rng)
    R[x] = (m, lo, hi, pc, plo, phi)
    print(f"  {LAB[x]:>28}: {m:+.4f} ± {se:.4f}  [{lo:+.4f}, {hi:+.4f}]   pooled {pc:+.4f} [{plo:+.4f}, {phi:+.4f}]  (n = {len(seeds(x))})")
    rows.append(dict(quantity=f"{x}-bulk", mean=m, sem=se, lo=lo, hi=hi, pooled=pc, plo=plo, phi=phi, n=len(seeds(x))))

print("\n2. Paired by seed, film Tg")
D = {}
for a, b in (("g256", "plain"), ("g64", "plain"), ("g256", "g64"), ("ref", "plain"), ("ann", "plain"), ("ann", "ref"), ("g256", "ann")):
    ss = [s for s in SEEDS if (a, s) in TG and (b, s) in TG]
    if len(ss) < 3:
        continue
    v = [TG[a, s] - TG[b, s] for s in ss]
    m, se, lo, hi = ci(v)
    D[a, b] = (m, se, lo, hi)
    print(f"  {a:>5} − {b:<6}: {m:+.4f} ± {se:.4f}  [{lo:+.4f}, {hi:+.4f}]  ({sum(np.array(v) > 0)}/{len(ss)} > 0)")
    rows.append(dict(quantity=f"{a}-{b}", mean=m, sem=se, lo=lo, hi=hi, n=len(ss)))

print("\n3. Grafted fraction of sites (mean over seeds)")
for a in ARMS:
    ss = [s for s in SEEDS if (a, s) in GR]
    if not ss:
        continue
    g = {k: np.mean([GR[a, s][k] for s in ss]) for k in ("start", "at_Ta", "after_anneal", "end", "below047")}
    print(f"  {a:>5}: after 1st 10 tau of cooling {g['start']:.3f}   at Ta 0.52 {g['at_Ta']:.3f}   after anneal {g['after_anneal']:.3f}"
          f"   end {g['end']:.3f}   (share formed below T = 0.47: {g['below047']:.3f})")
    for k, v in g.items():
        rows.append(dict(quantity=f"graft_{a}_{k}", mean=v, n=len(ss)))

print("\n4. Local Debye-Waller Tg (paired by seed): substrate layer B1, top layer T1, whole film")
for a, b in (("g256", "g64"), ("ann", "ref"), ("g256", "ref")):
    ss = [s for s in SEEDS if (a, s) in LOC and (b, s) in LOC]
    if len(ss) < 3:
        continue
    out = []
    for r in ("B1", "T1", "all"):
        m, se, lo, hi = ci([LOC[a, s][r] - LOC[b, s][r] for s in ss])
        D[a, b, r] = (m, se, lo, hi)
        out.append(f"{r} {m:+.4f} ± {se:.4f}")
        rows.append(dict(quantity=f"dwf_{r}_{a}-{b}", mean=m, sem=se, lo=lo, hi=hi, n=len(ss)))
    print(f"  {a:>5} − {b:<5}: " + "   ".join(out))
for a in ARMS:
    ss = [s for s in SEEDS if (a, s) in LOC]
    if ss:
        print(f"  {a:>5} absolute: " + "  ".join(f"{r} {np.mean([LOC[a, s][r] for s in ss]):.4f}" for r in ("B1", "T1", "all")))

# ---------- grading ----------
if all(k in R for k in ("g256", "g64", "ref", "ann")) and ("ann", "ref") in D:
    print("\nGrading (README, Phase 22):")
    gref = np.mean([GR["ref", s]["end"] for s in seeds("ref")]); gann = np.mean([GR["ann", s]["end"] for s in seeds("ann")])
    g256 = np.mean([GR["g256", s]["end"] for s in seeds("g256")])
    ok1 = g256 > 0.9 and gann > 1.5 * gref
    print(f"  1. grafts: g256 {g256:.2f} (> 0.9), ann/ref {gann / gref:.2f} (> 1.5) -> {'PASS' if ok1 else 'FAIL'}")
    m, se, lo, hi = D["g256", "plain"]
    ok2 = lo > 0 and m < 0.03
    print(f"  2. g256 − plain {m:+.4f} [{lo:+.4f}, {hi:+.4f}]: > 0 resolved, < 0.03 -> {'PASS' if ok2 else 'FAIL'}")
    above = [x for x in ("g64", "g256", "ref", "ann") if R[x][1] > 0 and R[x][4] > 0]
    print(f"  3. no arm above bulk by the rule (both lower bounds > 0): above = {above or 'none'} -> {'PASS' if not above else 'FAIL'}")
    m, se, lo, hi = D["ann", "ref"]
    ok4 = lo <= 0 <= hi and abs(m) < 0.01
    print(f"  4. ann − ref film Tg {m:+.4f} [{lo:+.4f}, {hi:+.4f}]: |Δ| < 0.01 and CI includes 0 -> {'PASS' if ok4 else 'FAIL'}")
    if ("ann", "ref", "B1") in D:
        m, se, lo, hi = D["ann", "ref", "B1"]
        print(f"  5. ann − ref substrate-layer DWF Tg {m:+.4f} [{lo:+.4f}, {hi:+.4f}]: > 0 resolved -> {'PASS' if lo > 0 else 'FAIL'}")

if ("cycc_ann", 1) in TG:
    print("\nPost hoc: reheat-cool cycle to 0.80 with grafting off (Phase 15 protocol), paired ann − ref")
    ss = [s for s in SEEDS if ("cycc_ann", s) in TG and ("cycc_ref", s) in TG]
    print(f"  grafts kept: ann {np.mean([GR['cyc_ann', s] for s in ss]):.3f}  ref {np.mean([GR['cyc_ref', s] for s in ss]):.3f}  (n = {len(ss)})")
    for br, name in (("c", "cooling branch"), ("h", "heating branch")):
        v = [TG[f"cyc{br}_ann", s] - TG[f"cyc{br}_ref", s] for s in ss]
        m, se, lo, hi = ci(v); D[f"cyc{br}", "film"] = (m, se, lo, hi)
        out = [f"film {m:+.4f} ± {se:.4f} [{lo:+.4f}, {hi:+.4f}] ({sum(np.array(v) > 0)}/{len(ss)} > 0)"]
        rows.append(dict(quantity=f"cyc{br}_film_ann-ref", mean=m, sem=se, lo=lo, hi=hi, n=len(ss)))
        for r in ("B1", "T1", "all"):
            m, se, lo, hi = ci([LOC[f"cyc{br}_ann", s][r] - LOC[f"cyc{br}_ref", s][r] for s in ss])
            D[f"cyc{br}", r] = (m, se, lo, hi)
            out.append(f"{r} {m:+.4f} ± {se:.4f}")
            rows.append(dict(quantity=f"cyc{br}_dwf_{r}_ann-ref", mean=m, sem=se, lo=lo, hi=hi, n=len(ss)))
        print(f"  {name}: " + "   ".join(out))
    m, se, lo, hi = ci([TG["cycc_ref", s] - TG["ref", s] for s in ss])
    print(f"  protocol check, ref after cycle − ref original (film): {m:+.4f} ± {se:.4f}")
    m, se, lo, hi = ci([TG["cycc_ann", s] - TB for s in ss], TBe)
    print(f"  ann after cycle − bulk: {m:+.4f} [{lo:+.4f}, {hi:+.4f}]")

with open("graft_summary.csv", "w", newline="") as f:
    keys = ["quantity", "mean", "sem", "lo", "hi", "pooled", "plo", "phi", "n"]
    w = csv.DictWriter(f, fieldnames=keys); w.writeheader()
    for r in rows:
        w.writerow({k: (f"{r[k]:.5f}" if isinstance(r.get(k), float) else r.get(k, "")) for k in keys})

# ---------- figure ----------
INK, INK2, GRIDC = "#1f1f1e", "#5f5e58", "#e4e2dc"
COL = {"free": "#2a78d6", "plain": "#eda100", "g64": "#1baf7a", "g256": "#008300", "ref": "#e87ba4", "ann": "#eb6834"}
plt.rcParams.update({"font.size": 9, "axes.grid": True, "grid.color": GRIDC, "axes.spines.top": False,
                     "axes.spines.right": False, "legend.frameon": False, "text.color": INK, "axes.labelcolor": INK})
fig, ax = plt.subplots(1, 3, figsize=(17, 5.4), gridspec_kw=dict(width_ratios=[1.5, 1, 1.25]))
xs = [x for x in ("free", "plain", "g64", "g256", "ref", "ann") if x in R]
rj = np.random.default_rng(1)
for i, x in enumerate(xs):
    v = np.array([TG[x, s] for s in seeds(x)]) - TB
    ax[0].scatter(i + rj.uniform(-0.18, 0.18, len(v)), v, s=14, color=COL[x], alpha=0.55, lw=0)
    m, lo, hi, pc, plo, phi = R[x]
    ax[0].errorbar(i - 0.3, m, yerr=[[m - lo], [hi - m]], fmt="o", color=INK, capsize=4, label="per-seed mean, 95 %" if i == 0 else None)
    ax[0].errorbar(i + 0.3, pc, yerr=[[pc - plo], [phi - pc]], fmt="s", color=INK2, mfc="white", capsize=4, label="pooled curve, 95 %" if i == 0 else None)
ax[0].axhspan(-TBe, TBe, color="#9a9890", alpha=0.2, lw=0); ax[0].axhline(0, color=INK2, lw=1)
ax[0].set_xticks(range(len(xs)), [TICK[x] for x in xs], fontsize=8)
ax[0].set_ylabel("film Tg − bulk Tg (h = 6, ≈ 5σ)"); ax[0].legend(loc="lower right", fontsize=8)
ax[0].set_title("a  Film Tg, 30 seeds per arm", loc="left", fontweight="bold")
for a, ls in (("ann", "-"), ("ref", "--"), ("g256", "-"), ("g64", "--")):
    ss = [s for s in SEEDS if (a, s) in GR]
    if not ss:
        continue
    T = []
    for s in ss:
        lbl = f"h6_s{s}_{ARMS[a]}"
        d = np.vstack([np.loadtxt(f"data/cool_{lbl}_{p}.dat", ndmin=2) for p in "12"])
        T.append(np.interp(TC, d[::-1, 1], d[::-1, 7]) / NS[a])
    ax[1].plot(TC, np.mean(T, 0), color=COL[a], label=LAB[a] + (" (both 1.0)" if a == "g64" else ""), lw=2, ls=ls)
ax[1].axvline(0.52, color=INK2, lw=1, ls=":"); ax[1].text(0.525, 0.05, "anneal\nT = 0.52", color=INK2, fontsize=8)
ax[1].set_xlabel("T (on cooling)"); ax[1].set_ylabel("fraction of sites grafted"); ax[1].set_ylim(0, 1.05)
ax[1].set_title("b  Grafted sites vs T on cooling", loc="left", fontweight="bold"); ax[1].legend(fontsize=8, loc="center left")
ax[1].invert_xaxis()
lab2, val = [], []
for k in (("g256", "plain"), ("g64", "plain"), ("g256", "g64"), ("ref", "plain"), ("ann", "ref"),
          ("g256", "g64", "B1"), ("ann", "ref", "B1"), ("cycc", "film"), ("cycc", "B1"), ("cycc", "T1")):
    if k in D:
        lab2.append(("ann − ref after reheat" + ("  (film)" if k[1] == "film" else f"  (local {k[1]}, DWF)")) if k[0] == "cycc"
                    else f"{k[0]} − {k[1]}" + (f"  (local {k[2]}, DWF)" if len(k) == 3 else "  (film)") + ("\n[biased by the anneal step]" if k == ("ann", "ref", "B1") else "")); val.append(D[k])
y = np.arange(len(val))[::-1]
for yi, (m, se, lo, hi) in zip(y, val):
    ax[2].errorbar(m, yi, xerr=[[m - lo], [hi - m]], fmt="o", color=INK, capsize=4)
ax[2].axvline(0, color=INK2, lw=1); ax[2].set_yticks(y, lab2, fontsize=8)
ax[2].set_xlabel("paired difference in Tg (95 %)"); ax[2].set_title("c  Paired by seed", loc="left", fontweight="bold")
fig.tight_layout()
fig.savefig("figures/graft.png", dpi=200)
print("\nSaved figures/graft.png and graft_summary.csv")
