"""Phase 19: longer chains (N = 200) vs N = 50, graded against the README predictions.

0. equilibration: mean-square internal distances <R^2(n)>/n of the N = 200 films and melt (dumps every 6000 tau),
   drift between the first and second half of the run, plateau vs the Phase 1 N = 100 melt
1. bulk: fixed-area bulk Tg (hinge of Lz, T <= 0.8), N = 200 here vs N = 50 (../phase03-films)
2. plain cooling (free, rough 0.78, rough 2.0): film Tg, local Tg (Voronoi v, DWF u) in B1 / interior / T1
3. residence during the anneal at 0.52 (first-layer dumps), beads and chains
4. anneal excess n1p at 0.47 (ann - ref), and its survival through the Tr = 0.80 cycle (n1 at 0.47, ann - ref)
N = 50 sources (same seeds, same protocol): Phase 13 (free, rough 0.78 plain), Phase 14 (0.78 anneal),
Phase 15 (0.78 cycles), Phase 16 (2.0 everything, 0.78 residence dumps seeds 1-3).
Usage: python long.py
"""
import glob
import os
import sys

import numpy as np
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
src = open(os.path.join(HERE, "../phase14-anneal/anneal_tg.py")).read()
sys.argv = sys.argv[:1]
exec(src[src.index("TB_GRID = "):src.index("ref, ann, traces = {}")])   # hinge, blocks, crossings, profile, COL
os.chdir(HERE)
SEEDS = [1, 2, 3, 4, 5, 6]
SYSS = ["free", "0.78", "2.0"]
P3, P13, P14, P15, P16 = (f"../{d}/data" for d in ("phase03-films", "phase13-local-volume", "phase14-anneal",
                                                    "phase15-reheat", "phase16-strong"))
ok = lambda *p: all(os.path.exists(x) for x in p)


def local(pairs, tmax, rough=True):
    a, cl = profile(pairs, rough)
    r = {"n1p_047": np.interp(0.47, a[::-1, 0], a[::-1, 1]) if rough else np.nan}
    cs = cl[:, 0] <= tmax
    r["Tg_film"] = hinge(cl[cs, 0], cl[cs, 1])
    sel = a[:, 0] <= tmax
    for reg, c in COL.items():
        for obs, off in (("v", 0), ("u", 1)):
            m = sel & ~np.isnan(a[:, c + off])
            r[f"{reg}_{obs}"] = hinge(a[m, 0], a[m, c + off])
    for obs in ("v", "u"):
        r[f"dB1_{obs}"] = r[f"B1_{obs}"] - r[f"int_{obs}"]
        r[f"dT1_{obs}"] = r[f"T1_{obs}"] - r[f"int_{obs}"]
    return r


def n1_at(path, T=0.47):
    c = np.loadtxt(path, comments="#", ndmin=2)
    o = np.argsort(c[:, 1])
    return np.interp(T, c[o, 1], c[o, 6])


def frames(path, cols=None):
    """Lammps custom dump -> (step, array)."""
    with open(path) as f:
        while True:
            l = f.readline()
            if not l:
                return
            if l.startswith("ITEM: TIMESTEP"):
                step = int(f.readline()); f.readline(); n = int(f.readline())
                for _ in range(5):
                    f.readline()
                yield step, np.array([f.readline().split() for _ in range(n)], float).reshape(n, -1)


def msid(d, N):
    d = d[np.lexsort((d[:, 0], d[:, 1]))]
    r = d[:, 2:5].reshape(-1, N, 3)
    return np.array([np.mean(np.sum((r[:, n:] - r[:, :-n]) ** 2, -1)) / n for n in range(1, N)])


# ---- 0. equilibration ----
EQ = {}
for path in sorted(glob.glob("dumps/equil_*.lammpstrj")):
    fr = [(st, msid(d, 200)) for st, d in frames(path)]
    if len(fr) >= 4:
        EQ[os.path.basename(path)[6:-10]] = fr
ref100 = None
p100 = "../phase01-bulk-melt/dumps/equil_N100_part2.lammpstrj"
if ok(p100):
    *_, (st, d) = frames(p100)
    ref100 = msid(d, 100)

# ---- 1. bulk ----
def bulk_tg(pattern):
    out = []
    for f in sorted(glob.glob(pattern)):
        if not ok(f.replace("/cool_", "/glass_").replace(".dat", ".data")):
            continue                                             # still running
        d = np.loadtxt(f, comments="#", ndmin=2); s = d[:, 1] <= 0.8
        out.append(hinge(d[s, 1], d[s, 2]))
    return np.array(out)


BULK = {50: bulk_tg(f"{P3}/cool_bulkuni_s*.dat"), 200: bulk_tg("data/cool_bulkuni_s*.dat")}

# ---- 2. plain cooling ----
A = {}
for s in SEEDS:
    for N, d in ((50, P13), (200, "data")):
        t = f"free_h20_s{s}_r1e-3"
        if ok(f"{d}/glass_{t}.data"):
            A[(N, "free", s)] = local([(f"{d}/prof_{t}.dat", f"{d}/cool_{t}.dat")], 0.8, rough=False)
    for e in ("0.78", "2.0"):
        t = f"rough_h20_s{s}_e{e}_r1e-3"
        for N, d in ((50, P13 if e == "0.78" else P16), (200, "data")):
            if ok(f"{d}/glass_{t}.data"):
                A[(N, e, s)] = local([(f"{d}/prof_{t}.dat", f"{d}/cool_{t}.dat")], 0.8)

# ---- 3. residence, 4. anneal excess + survival ----
RES, ANN, CYC = {}, {}, {}
for s in SEEDS:
    for e in ("0.78", "2.0"):
        lbl = f"rough_h20_s{s}_e{e}_r1e-3_a0.52_t4000"
        for N, dd, dp in ((50, P14 if e == "0.78" else P16, "../phase16-strong/dumps"), (200, "data", "dumps")):
            if not ok(f"{dd}/glass_{lbl}.data") and not (N == 50 and ok(f"{P16}/glass_{lbl}.data")):
                continue
            if ok(f"{dd}/glass_{lbl}.data"):
                ANN[(N, e, s)] = local([(f"{dd}/prof_{lbl}_{p}.dat", f"{dd}/cool_{lbl}_{p}.dat") for p in (1, 2)], 0.8)
            if ok(f"{dp}/lay_{lbl}.lammpstrj"):
                fr = [(st, set(d[:, 0].astype(int)), set(d[:, 1].astype(int))) for st, d in frames(f"{dp}/lay_{lbl}.lammpstrj")]
                if len(fr) > 1:
                    s0, b0, c0 = fr[0]
                    RES[(N, e, s)] = np.array([[(st - s0) * 0.005, len(b & b0) / len(b0), len(c & c0) / len(c0)] for st, b, c in fr])
        for h in ("ref", "ann"):
            for N, lab, dd in ((50, f"rough_s{s}_{h}_Tr0.80" if e == "0.78" else f"cyc_e{e}_s{s}_{h}_Tr0.80", P15 if e == "0.78" else P16),
                               (200, f"cyc_e{e}_s{s}_{h}_Tr0.80", "data")):
                if ok(f"{dd}/glass_{lab}.data"):
                    CYC[(N, e, h, s)] = {"before": n1_at(f"{dd}/cool_{lab}_h.dat"), "after": n1_at(f"{dd}/cool_{lab}_c.dat")}

nk = lambda D, N: sum(1 for k in D if k[0] == N)
print(f"N = 200 runs: plain {nk(A, 200)}/18, anneal {nk(ANN, 200)}/12, residence {nk(RES, 200)}/12, "
      f"cycles {nk(CYC, 200)}/24, bulk {len(BULK[200])}/6, equil dumps {len(EQ)}/7")


def fmt(d):
    d = np.asarray(d, float)
    if len(d) == 0:
        return "—"
    e = d.std(ddof=1) / np.sqrt(len(d)) if len(d) > 1 else np.nan
    return f"{d.mean():+.4f}±{e:.4f} ({int(np.sum(d > 0))}/{len(d)}+)"


def ms(v):
    v = np.asarray(v, float)
    return f"{v.mean():.4f}±{v.std(ddof=1) / np.sqrt(len(v)):.4f} (n={len(v)})" if len(v) > 1 else "—"


print("\n0. Equilibration, <R²(n)>/n averaged over 50 <= n <= 100 (N = 200), per dump frame (every 6000 τ):")
for k, fr in EQ.items():
    pl = np.array([m[49:100].mean() for _, m in fr]); h = len(pl) // 2
    print(f"  {k:7s} frames {len(pl):2d}: first half {pl[:h].mean():.3f}, second half {pl[h:].mean():.3f}, "
          f"drift {pl[h:].mean() - pl[:h].mean():+.3f}; last frame n=10/50/150: {fr[-1][1][9]:.3f} {fr[-1][1][49]:.3f} {fr[-1][1][149]:.3f}")
if ref100 is not None:
    print(f"  N100 melt (Phase 1, last frame) n=10/50: {ref100[9]:.3f} {ref100[49]:.3f}")

TB = {N: (BULK[N].mean() if len(BULK[N]) else np.nan) for N in (50, 200)}
print(f"\n1. Fixed-area bulk Tg: N = 50 {ms(BULK[50])}   N = 200 {ms(BULK[200])}")

KEYS = ("Tg_film", "dB1_v", "dB1_u", "dT1_u", "n1p_047")
print("\n2. Plain cooling, seed mean ± sem (film Tg − bulk uses each N's own bulk):")
for x in SYSS:
    for N in (50, 200):
        rs = [A[(N, x, s)] for s in SEEDS if (N, x, s) in A]
        if rs:
            print(f"  {x:>4} N={N:<3} " + "  ".join(f"{k} {ms([r[k] for r in rs])}" for k in KEYS if not (x == 'free' and k == 'n1p_047'))
                  + f"  film−bulk {np.mean([r['Tg_film'] for r in rs]) - TB[N]:+.4f}")
    d = [A[(200, x, s)]["Tg_film"] - A[(50, x, s)]["Tg_film"] for s in SEEDS if (200, x, s) in A and (50, x, s) in A]
    if d:
        print(f"       N200 − N50 film Tg (by seed index, different films): {fmt(d)}")

print("\n3. Residence at the end of the anneal (4000 τ at 0.52): beads | chains")
for e in ("0.78", "2.0"):
    for N in (50, 200):
        rs = [RES[(N, e, s)] for s in SEEDS if (N, e, s) in RES]
        if rs:
            print(f"  ε {e} N={N:<3} ({len(rs)} seeds): {np.mean([r[-1, 1] for r in rs]):.3f} | {np.mean([r[-1, 2] for r in rs]):.3f}")

print("\n4. Anneal excess n1p at 0.47 (ann − ref) and survival through the 0.80 cycle (n1, ann − ref):")
EXC, SURV = {}, {}
for e in ("0.78", "2.0"):
    for N in (50, 200):
        EXC[(N, e)] = np.array([ANN[(N, e, s)]["n1p_047"] - A[(N, e, s)]["n1p_047"] for s in SEEDS if (N, e, s) in ANN and (N, e, s) in A])
        pr = [s for s in SEEDS if (N, e, "ann", s) in CYC and (N, e, "ref", s) in CYC]
        b = np.array([CYC[(N, e, "ann", s)]["before"] - CYC[(N, e, "ref", s)]["before"] for s in pr])
        a = np.array([CYC[(N, e, "ann", s)]["after"] - CYC[(N, e, "ref", s)]["after"] for s in pr])
        SURV[(N, e)] = (b, a)
        kept = f"kept {a.mean() / b.mean():.0%}" if len(b) and abs(b.mean()) > 1e-4 else ""
        print(f"  ε {e} N={N:<3} excess {fmt(EXC[(N, e)])}   cycle: before {fmt(b)}  after {fmt(a)}  {kept}")

with open("long_summary.csv", "w") as f:
    f.write("N,system,quantity,mean,sem,n\n")
    w = lambda N, x, q, v: f.write(f"{N},{x},{q},{np.mean(v):.4f},{np.std(v, ddof=1) / np.sqrt(len(v)) if len(v) > 1 else np.nan:.4f},{len(v)}\n") if len(v) else None
    for N in (50, 200):
        w(N, "bulk", "Tg", BULK[N])
        for x in SYSS:
            rs = [A[(N, x, s)] for s in SEEDS if (N, x, s) in A]
            for k in KEYS:
                w(N, x, k, [r[k] for r in rs])
        for e in ("0.78", "2.0"):
            w(N, e, "anneal_excess_n1p", EXC[(N, e)])
            w(N, e, "cycle_before", SURV[(N, e)][0]); w(N, e, "cycle_after", SURV[(N, e)][1])
            rs = [RES[(N, e, s)] for s in SEEDS if (N, e, s) in RES]
            w(N, e, "residence_beads", [r[-1, 1] for r in rs]); w(N, e, "residence_chains", [r[-1, 2] for r in rs])

# ---- grading ----
print("\nGrading (README, Phase 19):")
full = lambda x, N=200: sum(1 for s in SEEDS if (N, x, s) in A) >= 5
if len(BULK[200]) >= 5 and full("0.78") and full("2.0"):
    top = max((np.mean([A[(200, x, s)]["Tg_film"] for s in SEEDS if (200, x, s) in A]) - TB[200], x) for x in ("0.78", "2.0"))
    print(f"  1. highest supported film Tg − N200 bulk: {top[0]:+.4f} (ε {top[1]}) -> " + ("PASS" if top[0] <= 0.01 else "FAIL"))
    res = []
    for x in SYSS:
        if full(x):
            g = lambda N: np.mean([A[(N, x, s)]["Tg_film"] for s in SEEDS if (N, x, s) in A]) - TB[N]
            res.append((x, g(200) - g(50)))
    print("  2. (film − bulk) N200 − N50: " + ", ".join(f"{x} {v:+.4f}" for x, v in res) + " -> "
          + ("PASS" if all(abs(v) < 0.01 for _, v in res) and len(res) == 3 else "FAIL"))
    print(f"  3. bulk N200 − N50: {TB[200] - TB[50]:+.4f} -> " + ("PASS" if abs(TB[200] - TB[50]) < 0.01 else "FAIL"))
    d = lambda N: np.mean([A[(N, '2.0', s)]["dB1_u"] for s in SEEDS if (N, '2.0', s) in A])
    print(f"  4. ε 2.0 ΔTg_B1 (DWF): N200 {d(200):+.4f} vs N50 {d(50):+.4f} -> " + ("PASS" if abs(d(200) - d(50)) < 0.02 else "FAIL"))
r200 = [RES[(200, "0.78", s)] for s in SEEDS if (200, "0.78", s) in RES]
r50 = [RES[(50, "0.78", s)] for s in SEEDS if (50, "0.78", s) in RES]
if len(r200) >= 5 and r50:
    b2, c2, b5 = np.mean([r[-1, 1] for r in r200]), np.mean([r[-1, 2] for r in r200]), np.mean([r[-1, 1] for r in r50])
    print(f"  5. ε 0.78 residence: beads N200 {b2:.3f} vs N50 {b5:.3f}; chains N200 {c2:.3f} -> "
          + ("PASS" if abs(b2 - b5) <= 0.05 and c2 >= 0.99 else "FAIL"))
b, a = SURV[(200, "0.78")]
if len(EXC[(200, "0.78")]) >= 5 and len(b) >= 5:
    ex = EXC[(200, "0.78")].mean(); kept = a.mean() / b.mean() if abs(b.mean()) > 1e-4 else np.nan
    p = ex >= 0.015 and kept >= 0.3 and np.sum(a > 0) >= 5
    print(f"  6. ε 0.78 N200: excess {fmt(EXC[(200, '0.78')])}; cycle before {fmt(b)} after {fmt(a)} (kept {kept:.0%}) -> "
          + ("PASS" if p else "FAIL") + " (forecast FAIL)")

# ---- figure ----
C = {"free": "#2a78d6", "0.78": "#eda100", "2.0": "#008300"}
INK2 = "#5f5e58"
fig, ax = plt.subplots(1, 4, figsize=(18, 4.3))
for k, fr in EQ.items():
    ax[0].plot(np.arange(1, 200), fr[-1][1], color=INK2 if k == "N200" else "#9a9890", lw=2 if k == "N200" else 0.8,
               label="N = 200 melt" if k == "N200" else ("N = 200 films" if k == "h20_s1" else None))
if ref100 is not None:
    ax[0].plot(np.arange(1, 100), ref100, color="#1f1f1e", ls="--", lw=1.5, label="N = 100 melt (Phase 1)")
ax[0].set_xscale("log"); ax[0].set_xlabel("n (beads apart)"); ax[0].set_ylabel("⟨R²(n)⟩ / n (σ²)")
ax[0].set_title("equilibration (end of run)", loc="left"); ax[0].legend(fontsize=8, frameon=False)
xs = np.arange(3)
for i, N in enumerate((50, 200)):
    m, er = [], []
    for x in SYSS:
        v = np.array([A[(N, x, s)]["Tg_film"] for s in SEEDS if (N, x, s) in A]) - TB[N]
        m.append(v.mean() if len(v) else np.nan); er.append(v.std(ddof=1) / np.sqrt(len(v)) if len(v) > 1 else np.nan)
    ax[1].errorbar(xs + 0.12 * (2 * i - 1), m, yerr=er, fmt="o" if N == 200 else "s", mfc="white" if N == 50 else None,
                   color="#1f1f1e" if N == 200 else INK2, capsize=3, ls="", label=f"N = {N}")
ax[1].axhline(0, color=INK2, lw=1); ax[1].set_xticks(xs, ["free", "rough ε 0.78", "rough ε 2.0"])
ax[1].set_ylabel("film Tg − own bulk Tg"); ax[1].set_title("h = 20 film Tg", loc="left"); ax[1].legend(fontsize=8, frameon=False)
for e in ("0.78", "2.0"):
    for N, ls in ((50, "--"), (200, "-")):
        rs = [RES[(N, e, s)] for s in SEEDS if (N, e, s) in RES]
        if rs:
            L = min(len(r) for r in rs); m = np.mean([r[:L] for r in rs], 0)
            ax[2].plot(m[:, 0], m[:, 1], ls, color=C[e], label=f"ε {e}, N = {N}, beads")
            ax[2].plot(m[:, 0], m[:, 2], ls, color=C[e], lw=1, alpha=0.6)
ax[2].set_xlabel("anneal time at T = 0.52 (τ)"); ax[2].set_ylabel("fraction still in the first layer")
ax[2].set_title("residence (thin lines: chains)", loc="left"); ax[2].legend(fontsize=7, frameon=False)
for e in ("0.78", "2.0"):
    for N, ls, mk in ((50, "--", "s"), (200, "-", "o")):
        b, a = SURV[(N, e)]
        if len(b) > 1:
            ax[3].errorbar([0, 1], [b.mean(), a.mean()], yerr=[b.std(ddof=1) / np.sqrt(len(b)), a.std(ddof=1) / np.sqrt(len(a))],
                           fmt=mk + ls, color=C[e], capsize=3, mfc="white" if N == 50 else None, label=f"ε {e}, N = {N}")
ax[3].axhline(0, color=INK2, lw=1); ax[3].set_xticks([0, 1], ["after anneal", "after reheat to 0.80"])
ax[3].set_ylabel("annealed − plain, first-layer beads/σ² at 0.47"); ax[3].set_title("does annealed growth survive?", loc="left")
ax[3].legend(fontsize=7, frameon=False)
fig.tight_layout(); os.makedirs("figures", exist_ok=True); fig.savefig("figures/long.png", dpi=200)
print("\nSaved figures/long.png and long_summary.csv")
