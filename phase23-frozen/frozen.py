"""Phase 23: ideal immobilised layer (beads with z < d frozen after the T = 1 relax). h = 10 films, 12 seeds per d.

Film Tg: hinge of the MOBILE-bead thickness h_m(T), T <= 0.8, grid 0.25-0.75 (as Phases 21/22).
Bulk: Phase 21's 18 fixed-area seeds. Paired by seed against d = 0.
Local: DWF <u^2> hinge per region: S1 / S2 = first / second 1.5 sigma of mobile beads above the frozen layer (d = 0: above
the crystal), T1 = top 1.5 sigma (below the density crossing).
Usage: python frozen.py
"""
import csv
import os

import numpy as np
import matplotlib.pyplot as plt
from scipy import stats

os.chdir(os.path.dirname(os.path.abspath(__file__)))
P21 = "../phase21-thin-stats"
GRID = np.linspace(0.25, 0.75, 501)
TC = np.round(np.arange(0.21, 0.80, 0.01), 3)
SEEDS = range(1, 13)
DS = ["0", "1.35", "2.5", "4.0"]
DV = {d: float(d) for d in DS}
NBOOT = 1000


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


def curve(d, col=2):
    sel = d[:, 1] <= 0.8
    o = np.argsort(d[:, 1])
    return hinge(d[sel, 1], d[sel, col]), np.interp(TC, d[o, 1], d[o, col])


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


REGS = ("S1", "S2", "T1")


def local(o, d):
    c = np.loadtxt(f"data/cool_{o}.dat", ndmin=2)
    rows, zb = [], max(d, 0.0)
    for k, (step, b) in enumerate(blocks(f"data/prof_{o}.dat")):
        if k == 0:
            continue
        z, n, rho, u2 = b[:, 1], b[:, 2], b[:, 3], b[:, 4]
        top = z[np.nonzero(rho > 0.5 * np.median(rho[n > 0]))[0][-1]] + 0.25
        def w(m):
            m = m & (n > 0)
            return np.sum(n[m] * u2[m]) / n[m].sum() if n[m].sum() > 0 else np.nan
        rows.append([np.interp(step, c[:, 0], c[:, 1]), w((z > zb) & (z < zb + 1.5)), w((z > zb + 1.5) & (z < zb + 3.0)),
                     w(z > top - 1.5)] + [w((z > zz - 0.25) & (z < zz + 0.25)) for zz in np.arange(-2.25, 12, 0.5)])
    a = np.array(rows)
    a = a[a[:, 0] <= 0.8]
    r = {}
    for i, reg in enumerate(REGS):
        ok = ~np.isnan(a[:, i + 1])
        r[reg] = hinge(a[ok, 0], a[ok, i + 1])
    prof = []
    for j, zz in enumerate(np.arange(-2.25, 12, 0.5)):
        col = a[:, 4 + j]; ok = ~np.isnan(col)
        prof.append(hinge(a[ok, 0], col[ok]) if ok.sum() > 20 else np.nan)
    r["prof"] = np.array(prof)
    return r


def tether(o):
    """From the glass: fraction of mobile beads on chains that contain a frozen bead; frozen beads; chains touched."""
    lines = open(f"data/glass_{o}.data").read().split("\n")
    i = next(k for k, l in enumerate(lines) if l.startswith("Atoms"))
    mol, typ = [], []
    for l in lines[i + 2:]:
        p = l.split()
        if not p:
            break
        mol.append(int(p[1])); typ.append(int(p[2]))
    mol, typ = np.array(mol), np.array(typ)
    poly = (typ == 1) | (typ == 3)
    tethered = set(mol[typ == 3])
    mob = typ == 1
    return dict(frozen=int((typ == 3).sum()), mobile=int(mob.sum()),
                f_mob_tethered=np.isin(mol[mob], list(tethered)).mean() if tethered else 0.0,
                chains_tethered=len(tethered), chains=len(set(mol[poly])))


TG, CUR, LOC, TE = {}, {}, {}, {}
for s in range(1, 19):
    p = f"../phase03-films/data/cool_bulkuni_s{s}.dat" if s <= 6 else f"{P21}/data/cool_bulkuni_s{s}.dat"
    TG["bulk", s], CUR["bulk", s] = curve(np.loadtxt(p, comments="#", ndmin=2))
for d in DS:
    for s in SEEDS:
        o = f"h10_s{s}_d{d}"
        if not os.path.exists(f"data/glass_{o}.data"):
            continue
        TG[d, s], CUR[d, s] = curve(np.loadtxt(f"data/cool_{o}.dat", ndmin=2))
        LOC[d, s] = local(o, DV[d])
        TE[d, s] = tether(o)

seeds = lambda x: [s for s in SEEDS if (x, s) in TG]
bulk = np.array([TG["bulk", s] for s in range(1, 19)])
TB, TBe = bulk.mean(), bulk.std(ddof=1) / np.sqrt(len(bulk))
print("runs: " + "  ".join(f"d{d} {len(seeds(d))}" for d in DS) + f"   bulk {len(bulk)}: {TB:.4f} ± {TBe:.4f}")


def ci(v, extra=0.0):
    v = np.asarray(v); n = len(v)
    se = np.sqrt((v.std(ddof=1) / np.sqrt(n)) ** 2 + extra ** 2)
    t = stats.t.ppf(0.975, n - 1)
    return v.mean(), se, v.mean() - t * se, v.mean() + t * se


def pooled(x, rng):
    ss = seeds(x); bs = list(range(1, 19))
    norm = lambda k: CUR[k] / CUR[k][-1]
    g = np.linspace(0.30, 0.70, 401)
    tg = lambda sel, bsel: hinge(TC, np.mean([norm((x, s)) for s in sel], 0), g) - hinge(TC, np.mean([norm(("bulk", s)) for s in bsel], 0), g)
    boot = [tg(rng.choice(ss, len(ss)), rng.choice(bs, len(bs))) for _ in range(NBOOT)]
    return tg(ss, bs), np.percentile(boot, 2.5), np.percentile(boot, 97.5)


rows, R, D = [], {}, {}
rng = np.random.default_rng(23)
print("\nTethering (mean over seeds): frozen beads, mobile beads, share of mobile beads on chains tied to the frozen layer")
for d in DS[1:]:
    ss = [s for s in SEEDS if (d, s) in TE]
    if ss:
        t = {k: np.mean([TE[d, s][k] for s in ss]) for k in TE[d, ss[0]]}
        print(f"  d = {d:>4}: frozen {t['frozen']:.0f}  mobile {t['mobile']:.0f}  tethered share {t['f_mob_tethered']:.3f}"
              f"  ({t['chains_tethered']:.0f} of {t['chains']:.0f} chains)")
        rows.append(dict(quantity=f"tethered_share_d{d}", mean=t["f_mob_tethered"], n=len(ss)))

print("\n1. Mobile-film Tg − bulk: per-seed fits (95 %) and pooled curve (bootstrap 95 %)")
for d in DS:
    if len(seeds(d)) < 3:
        continue
    m, se, lo, hi = ci([TG[d, s] - TB for s in seeds(d)], TBe)
    pc, plo, phi = pooled(d, rng)
    R[d] = (m, lo, hi, pc, plo, phi, se)
    print(f"  d = {d:>4}: {m:+.4f} ± {se:.4f}  [{lo:+.4f}, {hi:+.4f}]   pooled {pc:+.4f} [{plo:+.4f}, {phi:+.4f}]"
          f"   (n = {len(seeds(d))}, sd {np.std([TG[d, s] for s in seeds(d)], ddof=1):.3f})")
    rows.append(dict(quantity=f"d{d}-bulk", mean=m, sem=se, lo=lo, hi=hi, pooled=pc, plo=plo, phi=phi, n=len(seeds(d))))

print("\n2. Paired by seed vs d = 0 (film Tg; local DWF Tg in S1 = first 1.5σ above the immobile surface, S2, T1 = top)")
for d in DS[1:]:
    ss = [s for s in SEEDS if (d, s) in TG and ("0", s) in TG]
    if len(ss) < 3:
        continue
    v = [TG[d, s] - TG["0", s] for s in ss]
    D[d] = ci(v)
    out = [f"film {D[d][0]:+.4f} ± {D[d][1]:.4f} [{D[d][2]:+.4f}, {D[d][3]:+.4f}] ({sum(np.array(v) > 0)}/{len(ss)} > 0)"]
    rows.append(dict(quantity=f"d{d}-d0_film", mean=D[d][0], sem=D[d][1], lo=D[d][2], hi=D[d][3], n=len(ss)))
    for reg in REGS:
        D[d, reg] = ci([LOC[d, s][reg] - LOC["0", s][reg] for s in ss])
        out.append(f"{reg} {D[d, reg][0]:+.4f} ± {D[d, reg][1]:.4f}")
        rows.append(dict(quantity=f"d{d}-d0_{reg}", mean=D[d, reg][0], sem=D[d, reg][1], lo=D[d, reg][2], hi=D[d, reg][3], n=len(ss)))
    print(f"  d = {d:>4}: " + "   ".join(out))
print("  absolute local Tg_u (DWF; ≈ +0.045 offset vs dilatometric, Phase 13):")
for d in DS:
    ss = [s for s in SEEDS if (d, s) in LOC]
    if ss:
        print(f"    d = {d:>4}: " + "  ".join(f"{r} {np.mean([LOC[d, s][r] for s in ss]):.4f}" for r in REGS))

if all(k in R for k in DS) and all(k in D for k in DS[1:]):
    print("\nGrading (README, Phase 23):")
    m = R["0"][0]
    print(f"  1. d0 − bulk {m:+.4f} (expected −0.006 ± 0.01) -> {'PASS' if abs(m + 0.006) < 0.01 else 'FAIL'}")
    m, se, lo, hi = D["1.35"]
    print(f"  2. d1.35 − d0 {m:+.4f} [{lo:+.4f}, {hi:+.4f}] > 0 resolved -> {'PASS' if lo > 0 else 'FAIL'}")
    a, b, c = D["4.0"][0], D["2.5"][0], D["1.35"][0]
    print(f"  3. d4 {a:+.4f} > d2.5 {b:+.4f} > d1.35 {c:+.4f} -> {'PASS' if a > b > c else 'FAIL'}")
    lo1, lo2 = R["4.0"][1], R["4.0"][4]
    print(f"  4. d4 − bulk lower bounds: per-seed {lo1:+.4f}, pooled {lo2:+.4f} (both > 0) -> {'PASS' if lo1 > 0 and lo2 > 0 else 'FAIL'}")
    above = [d for d in DS if R[d][1] > 0 and R[d][4] > 0]
    print(f"     'above bulk' by the rule: {above or 'none'}")
    m, se, lo, hi = D["2.5", "S1"]
    print(f"  5. d2.5 S1 − d0 B1 (DWF) {m:+.4f} [{lo:+.4f}, {hi:+.4f}] > +0.03 -> {'PASS' if m > 0.03 else 'FAIL'}")

with open("frozen_summary.csv", "w", newline="") as f:
    keys = ["quantity", "mean", "sem", "lo", "hi", "pooled", "plo", "phi", "n"]
    w = csv.DictWriter(f, fieldnames=keys); w.writeheader()
    for r in rows:
        w.writerow({k: (f"{r[k]:.5f}" if isinstance(r.get(k), float) else r.get(k, "")) for k in keys})

# ---------- figure ----------
INK, INK2, GRIDC = "#1f1f1e", "#5f5e58", "#e4e2dc"
COL = {"0": "#2a78d6", "1.35": "#1baf7a", "2.5": "#eda100", "4.0": "#eb6834"}
MK = {"0": "o", "1.35": "s", "2.5": "D", "4.0": "^"}
plt.rcParams.update({"font.size": 9, "axes.grid": True, "grid.color": GRIDC, "axes.spines.top": False,
                     "axes.spines.right": False, "legend.frameon": False, "text.color": INK, "axes.labelcolor": INK})
fig, ax = plt.subplots(1, 3, figsize=(16, 5))
rj = np.random.default_rng(1)
for d in DS:
    if d not in R:
        continue
    x = DV[d]
    v = np.array([TG[d, s] for s in seeds(d)]) - TB
    ax[0].scatter(x + rj.uniform(-0.12, 0.12, len(v)), v, s=14, color=COL[d], alpha=0.55, lw=0)
    m, lo, hi, pc, plo, phi, se = R[d]
    ax[0].errorbar(x - 0.22, m, yerr=[[m - lo], [hi - m]], fmt="o", color=INK, capsize=4, label="per-seed mean, 95 %" if d == "0" else None)
    ax[0].errorbar(x + 0.22, pc, yerr=[[pc - plo], [phi - pc]], fmt="s", color=INK2, mfc="white", capsize=4, label="pooled curve, 95 %" if d == "0" else None)
ax[0].axhspan(-TBe, TBe, color="#9a9890", alpha=0.2, lw=0); ax[0].axhline(0, color=INK2, lw=1)
ax[0].set_xticks([DV[d] for d in DS], ["0\n(control)", "1.35\n(1st layer)", "2.5", "4.0"])
ax[0].set_xlabel("frozen thickness d (σ)"); ax[0].set_ylabel("mobile-film Tg − bulk Tg (h = 10)")
ax[0].set_title("a  Film Tg vs immobilised thickness", loc="left", fontweight="bold"); ax[0].legend(fontsize=8, loc="lower right")
zz = np.arange(-2.25, 12, 0.5)
for d in DS:
    ss = [s for s in SEEDS if (d, s) in LOC]
    if not ss:
        continue
    P = np.array([LOC[d, s]["prof"] for s in ss]); m = np.nanmean(P, 0); n = np.sum(~np.isnan(P), 0)
    ok = n >= max(3, len(ss) // 2)
    ax[1].plot(zz[ok], m[ok], marker=MK[d], color=COL[d], label=f"d = {d}", ms=5, markeredgecolor="white")
    if DV[d] > 0:
        ax[1].axvline(DV[d], color=COL[d], lw=1, ls=":")
ax[1].set_xlabel("height z (σ; crystal top at 0, dotted = top of frozen layer)"); ax[1].set_ylabel("local Tg, Debye–Waller (mobile beads)")
ax[1].set_title("b  Local Tg profile", loc="left", fontweight="bold"); ax[1].legend(fontsize=8)
for d in DS:
    ss = seeds(d)
    if ss:
        ax[2].plot(TC, np.mean([CUR[d, s] / CUR[d, s][-1] for s in ss], 0), color=COL[d], label=f"d = {d}")
ax[2].plot(TC, np.mean([CUR["bulk", s] / CUR["bulk", s][-1] for s in range(1, 19)], 0), "--", color=INK, label="bulk (Lz)")
ax[2].set_xlabel("T"); ax[2].set_ylabel("mobile thickness / value at T = 0.79 (seed mean)")
ax[2].set_title("c  Pooled cooling curves", loc="left", fontweight="bold"); ax[2].legend(fontsize=8)
fig.tight_layout()
fig.savefig("figures/frozen.png", dpi=200)
print("\nSaved figures/frozen.png and frozen_summary.csv")
