"""Phase 12: grade the pre-registered rate predictions (README, Phase 12).

Same starting film per seed (1-6) at q = 3e-4 / 1e-3 / 1e-2:
  q = 1e-3 data: ../phase10-local-tg ; 3e-4 and 1e-2: this folder.
Per seed and rate (rough eps_ps = 0.78):
  n1(T)   first-layer beads per sigma^2 (z < 1.35), T windows of 0.01 (as layering.py)
  t0 hinge 'Tg' of the slab-0 thickness (as local_tg.py, T <= 0.8)
  global film Tg (hinge of h_eff from the cool file), rough and free
Prediction 1: seed-averaged n1(3e-4) - n1(1e-3) within 0.01 at every T >= 0.60
Prediction 2: at T = 0.47 paired n1(3e-4) > n1(1e-3) in >= 5/6 seeds, n1(1e-2) < n1(1e-3) in >= 5/6
Prediction 3: paired t0-'Tg'(3e-4) - t0-'Tg'(1e-3): |mean| < 0.05
Prediction 4: global film Tg(3e-4) - Tg(1e-3) between -0.02 and 0
Usage: python rate_compare.py
"""
import glob
import os

import numpy as np

NS, Z1, AREA = 8, 1.35, 900.0
TB_GRID = np.linspace(0.25, 0.75, 501)
SEEDS = [1, 2, 3, 4, 5, 6]
DIRS = {"3e-4": ".", "1e-3": "../phase10-local-tg", "1e-2": "."}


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


def frames(path):
    with open(path) as f:
        while True:
            line = f.readline()
            if not line:
                return
            if line.startswith("ITEM: TIMESTEP"):
                step = int(f.readline()); f.readline(); n = int(f.readline())
                for _ in range(4):
                    f.readline()
                col = f.readline().split()[2:].index("z")
                yield step, np.fromiter((float(f.readline().split()[col]) for _ in range(n)), float, n)


def curves(d, tag):
    c = np.loadtxt(f"{d}/data/cool_{tag}.dat", comments="#")
    st, Tc = c[:, 0], c[:, 1]
    rows = []
    for step, z in frames(f"{d}/dumps/z_{tag}.lammpstrj"):
        if step > st[-1] or step < st[0] - 2 * (st[1] - st[0]):
            continue
        zs = np.sort(z); p = np.array_split(zs, NS)
        rows.append([np.interp(step, st, Tc), np.sum(zs < Z1) / AREA, 2 * (p[1][0] - np.median(p[0]))])
    a = np.array(rows)
    w = np.round(a[:, 0] / 0.01).astype(int)
    out = np.array([a[w == k].mean(0) for k in np.unique(w)])
    out = out[np.argsort(-out[:, 0])]
    sel = c[:, 1] <= 0.8
    return out, hinge(c[sel, 1], c[sel, 2])


def tg_global(d, tag):
    c = np.loadtxt(f"{d}/data/cool_{tag}.dat", comments="#")
    sel = c[:, 1] <= 0.8
    return hinge(c[sel, 1], c[sel, 2])


R = {}
for q, d in DIRS.items():
    for s in SEEDS:
        tag = f"rough_h20_s{s}_e0.78_r{q}"
        if not os.path.exists(f"{d}/data/glass_{tag}.data"):
            continue
        prof, tgr = curves(d, tag)
        sel = prof[:, 0] <= 0.8
        ft = f"free_h20_s{s}_r{q}"
        tgf = tg_global(d, ft) if os.path.exists(f"{d}/data/glass_{ft}.data") else np.nan
        R[(q, s)] = dict(T=prof[:, 0], n1=prof[:, 1], t0=prof[:, 2], tg_t0=hinge(prof[sel, 0], prof[sel, 2]),
                         tg_rough=tgr, tg_free=tgf)
rates = [q for q in DIRS if any((q, s) in R for s in SEEDS)]
at = lambda r, key, T: np.interp(T, r["T"][::-1], r[key][::-1])

print("Per rate (rough 0.78 unless stated), mean ± sem over seeds:")
print(f"{'q':>5} {'n':>2} {'Tg free':>13} {'Tg rough':>13} {'t0 Tg':>13}  n1 at T = 0.90 0.70 0.60 0.55 0.50 0.47 0.40 0.30")
ms = lambda v: f"{np.nanmean(v):.3f}±{np.nanstd(v, ddof=1) / np.sqrt(np.sum(~np.isnan(v))):.3f}"
for q in rates:
    rs = [R[(q, s)] for s in SEEDS if (q, s) in R]
    print(f"{q:>5} {len(rs):2d} {ms([r['tg_free'] for r in rs]):>13} {ms([r['tg_rough'] for r in rs]):>13} "
          f"{ms([r['tg_t0'] for r in rs]):>13}  " + " ".join(f"{np.mean([at(r, 'n1', T) for r in rs]):.3f}"
                                                         for T in (0.9, 0.7, 0.6, 0.55, 0.5, 0.47, 0.4, 0.3)))


def paired(qa, qb, f):
    ss = [s for s in SEEDS if (qa, s) in R and (qb, s) in R]
    d = np.array([f(R[(qa, s)]) - f(R[(qb, s)]) for s in ss])
    return d, ss


print("\nGrading (paired by seed vs q = 1e-3):")
if "3e-4" in rates:
    Ts = np.round(np.arange(0.60, 1.0, 0.01), 2)
    dn = [np.mean(paired("3e-4", "1e-3", lambda r: at(r, "n1", T))[0]) for T in Ts]
    w = int(np.argmax(np.abs(dn)))
    print(f"  1. n1(3e-4) - n1(1e-3), T >= 0.60: max |diff| {abs(dn[w]):.4f} at T = {Ts[w]}  -> "
          + ("PASS" if max(np.abs(dn)) < 0.01 else "FAIL"))
for qa, sign, lab in (("3e-4", +1, ">"), ("1e-2", -1, "<")):
    if qa in rates:
        d, ss = paired(qa, "1e-3", lambda r: at(r, "n1", 0.47))
        k = np.sum(sign * d > 0)
        print(f"  2. n1({qa}) {lab} n1(1e-3) at T = 0.47: {d.mean():+.4f} ± {d.std(ddof=1) / np.sqrt(len(d)):.4f} "
              f"({k}/{len(d)} seeds)  -> " + ("PASS" if k >= 5 else "FAIL") + "   per seed " + " ".join(f"{x:+.3f}" for x in d))
for qa in rates:
    if qa == "1e-3":
        continue
    d, _ = paired(qa, "1e-3", lambda r: r["tg_t0"])
    g, _ = paired(qa, "1e-3", lambda r: r["tg_rough"])
    f, _ = paired(qa, "1e-3", lambda r: r["tg_free"])
    print(f"  q = {qa}: slab-0 t0 'Tg' shift {d.mean():+.3f} ± {d.std(ddof=1) / np.sqrt(len(d)):.3f}   "
          f"global Tg shift rough {g.mean():+.3f} ± {g.std(ddof=1) / np.sqrt(len(g)):.3f}, "
          f"free {np.nanmean(f):+.3f} ± {np.nanstd(f, ddof=1) / np.sqrt(len(f)):.3f}")
    if qa == "3e-4":
        print("  3. |t0 'Tg' shift| < 0.05 -> " + ("PASS" if abs(d.mean()) < 0.05 else "FAIL"))
        ok = all(-0.02 <= x.mean() <= 0 for x in (g, f))
        print("  4. global Tg shift in [-0.02, 0] (rough and free) -> " + ("PASS" if ok else "FAIL"))
