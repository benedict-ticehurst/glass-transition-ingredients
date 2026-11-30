"""Phase 16: stronger adsorption (eps_ps 1.3, 2.0 vs 0.78), graded against the README predictions.

A. plain cooling (ref chains; eps 0.78 = Phase 13): film Tg, local Tg (Voronoi v, DWF u2) in B1 / interior / T1
B. residence during the anneal at 0.52: from dumps/lay_*.lammpstrj (first-layer beads, z < 1.35, every 200 tau):
   C_b(t) = fraction of beads in the layer at the anneal start that are in it at t (snapshot, not continuous);
   C_c(t) = fraction of chains with >= 1 layer bead at the start that still have >= 1 at t
C. anneal excess: n1p (beads/sigma^2, z in [0, 1.5), from the probe bins) at T = 0.47, ann - ref (eps 0.78 = Phase 14 - 13)
D. survival: n1 (z < 1.35, cool files) at T = 0.47 on the cycle's heating leg (= before) and cooling leg (= after),
   ann - ref; eps 0.78 = Phase 15 Tr 0.80
E. Tg on the cycle's cooling leg (T <= 0.78), ann - ref
Usage: python strong.py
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
EPS = ["0.78", "1.3", "2.0"]
P13, P14, P15 = "../phase13-local-volume/data", "../phase14-anneal/data", "../phase15-reheat/data"


def local(pairs, tmax, ncol_n1=None):
    a, cl = profile(pairs, True)
    r = {"n1p_047": np.interp(0.47, a[::-1, 0], a[::-1, 1])}
    cs = cl[:, 0] <= tmax
    r["Tg_film"] = hinge(cl[cs, 0], cl[cs, 1])
    sel = a[:, 0] <= tmax
    for reg, c in COL.items():
        for obs, off in (("v", 0), ("u", 1)):
            ok = sel & ~np.isnan(a[:, c + off])
            r[f"{reg}_{obs}"] = hinge(a[ok, 0], a[ok, c + off])
    for obs in ("v", "u"):
        r[f"dB1_{obs}"] = r[f"B1_{obs}"] - r[f"int_{obs}"]
        r[f"dT1_{obs}"] = r[f"T1_{obs}"] - r[f"int_{obs}"]
    return r


def n1_at(path, T=0.47):
    c = np.loadtxt(path, comments="#", ndmin=2)
    o = np.argsort(c[:, 1])
    return np.interp(T, c[o, 1], c[o, 6])


def ok(*paths):
    return all(os.path.exists(p) for p in paths)


# ---- A. plain cooling ----
A = {}
for e in EPS:
    for s in SEEDS:
        d = P13 if e == "0.78" else "data"
        tag = f"rough_h20_s{s}_e{e}_r1e-3"
        if ok(f"{d}/glass_{tag}.data"):
            A[(e, s)] = local([(f"{d}/prof_{tag}.dat", f"{d}/cool_{tag}.dat")], 0.8)

# ---- B. residence + anneal traces; C. anneal excess ----
def frames(path):
    with open(path) as f:
        while True:
            l = f.readline()
            if not l:
                return
            if l.startswith("ITEM: TIMESTEP"):
                step = int(f.readline()); f.readline(); n = int(f.readline())
                for _ in range(5):
                    f.readline()
                rows = [f.readline().split() for _ in range(n)]
                yield step, {int(r[0]) for r in rows}, {int(r[1]) for r in rows}


RES, TRACE, ANN = {}, {}, {}
for e in EPS:
    for s in SEEDS:
        lbl = f"rough_h20_s{s}_e{e}_r1e-3_a0.52_t4000"
        dp = glob.glob(f"dumps/lay_{lbl}.lammpstrj")
        if dp and ok(f"data/glass_{lbl}.data"):
            fr = list(frames(dp[0]))
            s0, b0, c0 = fr[0]
            RES[(e, s)] = np.array([[(st - s0) * 0.005, len(b & b0) / len(b0), len(c & c0) / len(c0), len(b) / 900.0]
                                    for st, b, c in fr])
        for d in ("data", P14):
            if ok(f"{d}/glass_{lbl}.data"):
                TRACE[(e, s)] = np.loadtxt(f"{d}/anneal_{lbl}.dat", comments="#", ndmin=2)
                ANN[(e, s)] = local([(f"{d}/prof_{lbl}_{p}.dat", f"{d}/cool_{lbl}_{p}.dat") for p in (1, 2)], 0.8)
                break

# ---- D/E. cycles (Tr = 0.80) ----
CYC = {}
for e in EPS:
    for s in SEEDS:
        for h in ("ref", "ann"):
            lbl = f"rough_s{s}_{h}_Tr0.80" if e == "0.78" else f"cyc_e{e}_s{s}_{h}_Tr0.80"
            d = P15 if e == "0.78" else "data"
            if ok(f"{d}/glass_{lbl}.data"):
                r = local([(f"{d}/prof_{lbl}_c.dat", f"{d}/cool_{lbl}_c.dat")], 0.78)
                r["n1_before"] = n1_at(f"{d}/cool_{lbl}_h.dat")
                r["n1_after"] = n1_at(f"{d}/cool_{lbl}_c.dat")
                CYC[(e, h, s)] = r
print(f"runs: plain cooling {len(A)}/18, anneal {len(ANN)}/18, residence dumps {len(RES)}, cycles {len(CYC)}/36")


def fmt(d):
    d = np.asarray(d, float)
    if len(d) == 0:
        return "—"
    e = d.std(ddof=1) / np.sqrt(len(d)) if len(d) > 1 else np.nan
    return f"{d.mean():+.4f}±{e:.4f} ({int(np.sum(d > 0))}/{len(d)}+)"


def ms(v):
    v = np.asarray(v, float)
    return f"{v.mean():.4f}±{v.std(ddof=1) / np.sqrt(len(v)):.4f}" if len(v) > 1 else (f"{v.mean():.4f}" if len(v) else "—")


print("\nA. Plain cooling (q = 1e-3), seed mean ± sem:")
print(f"  {'eps':>5} {'n':>2} {'film Tg':>15} {'int Tg_v':>15} {'int Tg_u':>15} {'ΔTg_B1 v':>15} {'ΔTg_B1 u':>15} {'n1p at 0.47':>15}")
for e in EPS:
    rs = [A[(e, s)] for s in SEEDS if (e, s) in A]
    if rs:
        print(f"  {e:>5} {len(rs):2d} " + " ".join(f"{ms([r[k] for r in rs]):>15}" for k in ("Tg_film", "int_v", "int_u", "dB1_v", "dB1_u", "n1p_047")))
for e in ("1.3", "2.0"):
    for k in ("dB1_v", "dB1_u", "Tg_film"):
        d = [A[(e, s)][k] - A[("0.78", s)][k] for s in SEEDS if (e, s) in A and ("0.78", s) in A]
        print(f"  eps {e} - 0.78, {k}: {fmt(d)}")

print("\nB. Residence during the anneal at 0.52 (seed mean): beads C_b | chains C_c | layer beads/σ² (z < 1.35)")
for e in EPS:
    rs = [RES[(e, s)] for s in SEEDS if (e, s) in RES]
    if rs:
        L = min(len(r) for r in rs); m = np.mean([r[:L] for r in rs], 0)
        pts = [i for i, t in enumerate(m[:, 0]) if round(t) in (200, 1000, 2000) or i == L - 1]
        print(f"  eps {e} ({len(rs)} seeds): " + "  ".join(f"t={m[i, 0]:.0f}: {m[i, 1]:.3f} | {m[i, 2]:.3f} | {m[i, 3]:.3f}" for i in pts))

print("\nC. Anneal excess, n1p (z < 1.5) at 0.47, ann - ref (same seed):")
EXC = {}
for e in EPS:
    d = [ANN[(e, s)]["n1p_047"] - A[(e, s)]["n1p_047"] for s in SEEDS if (e, s) in ANN and (e, s) in A]
    EXC[e] = np.array(d)
    rs = [TRACE[(e, s)] for s in SEEDS if (e, s) in TRACE]
    tr = ""
    if rs:
        L = min(len(r) for r in rs); m = np.mean([r[:L, 3] for r in rs], 0)
        tr = f"   n1 during the anneal: start {m[0]:.4f} -> end {m[-1]:.4f}"
    print(f"  eps {e}: {fmt(d)}{tr}")

print("\nD. Survival through the Tr = 0.80 cycle: n1 (z < 1.35) at 0.47, ann - ref, before (heating) -> after (cooling)")
SURV = {}
for e in EPS:
    b = np.array([CYC[(e, 'ann', s)]["n1_before"] - CYC[(e, 'ref', s)]["n1_before"] for s in SEEDS if (e, 'ann', s) in CYC and (e, 'ref', s) in CYC])
    a = np.array([CYC[(e, 'ann', s)]["n1_after"] - CYC[(e, 'ref', s)]["n1_after"] for s in SEEDS if (e, 'ann', s) in CYC and (e, 'ref', s) in CYC])
    SURV[e] = (b, a)
    if len(b):
        print(f"  eps {e}: before {fmt(b)}  after {fmt(a)}  kept {a.mean() / b.mean():.0%}" if abs(b.mean()) > 1e-4 else f"  eps {e}: before {fmt(b)} after {fmt(a)}")

print("\nE. Tg on the cycle's cooling leg (Tr = 0.80, T <= 0.78), ann - ref:")
TGC = {}
for e in EPS:
    for k in ("Tg_film", "int_v", "int_u", "dB1_v", "dB1_u", "dT1_u"):
        d = np.array([CYC[(e, 'ann', s)][k] - CYC[(e, 'ref', s)][k] for s in SEEDS if (e, 'ann', s) in CYC and (e, 'ref', s) in CYC])
        TGC[(e, k)] = d
    if len(TGC[(e, "Tg_film")]):
        print(f"  eps {e}: " + "  ".join(f"{k} {fmt(TGC[(e, k)])}" for k in ("Tg_film", "dB1_v", "dB1_u", "dT1_u")))

with open("strong_summary.csv", "w") as f:
    f.write("eps,quantity,mean,sem,n\n")
    for e in EPS:
        rs = [A[(e, s)] for s in SEEDS if (e, s) in A]
        for k in ("Tg_film", "int_v", "int_u", "dB1_v", "dB1_u", "dT1_u", "n1p_047"):
            if rs:
                v = np.array([r[k] for r in rs]); f.write(f"{e},plain_{k},{v.mean():.4f},{v.std(ddof=1) / np.sqrt(len(v)) if len(v) > 1 else np.nan:.4f},{len(v)}\n")
        for k in ("Tg_film", "dB1_v", "dB1_u"):
            v = TGC[(e, k)]
            if len(v):
                f.write(f"{e},cycle_change_{k},{v.mean():.4f},{v.std(ddof=1) / np.sqrt(len(v)) if len(v) > 1 else np.nan:.4f},{len(v)}\n")
        if len(EXC[e]):
            f.write(f"{e},anneal_excess_n1p,{EXC[e].mean():.4f},{EXC[e].std(ddof=1) / np.sqrt(len(EXC[e])) if len(EXC[e]) > 1 else np.nan:.4f},{len(EXC[e])}\n")

# ---- grading ----
print("\nGrading (README, Phase 16):")
full = lambda D, e, k=5: sum(1 for key in D if key[0] == e) >= k
if full(A, "2.0") and full(A, "0.78"):
    dv = np.array([A[("2.0", s)]["dB1_v"] - A[("0.78", s)]["dB1_v"] for s in SEEDS if ("2.0", s) in A])
    du = np.array([A[("2.0", s)]["dB1_u"] - A[("0.78", s)]["dB1_u"] for s in SEEDS if ("2.0", s) in A])
    dg = np.array([A[("2.0", s)]["Tg_film"] - A[("0.78", s)]["Tg_film"] for s in SEEDS if ("2.0", s) in A])
    p = all(d.mean() >= 0.02 and np.sum(d > 0) >= 5 for d in (dv, du)) and abs(dg.mean()) < 0.01
    print(f"  1. ΔTg_B1 eps 2.0 - 0.78: Voronoi {fmt(dv)}, DWF {fmt(du)}; film Tg {fmt(dg)} -> " + ("PASS" if p else "FAIL"))
if all(full(RES, e, 3) for e in EPS):
    end = {e: np.mean([RES[(e, s)][-1, 1] for s in SEEDS if (e, s) in RES]) for e in EPS}
    ch = np.mean([RES[("2.0", s)][-1, 2] for s in SEEDS if ("2.0", s) in RES])
    p = end["2.0"] > end["1.3"] > end["0.78"] and ch >= 0.9
    print("  2. bead residence at 4000τ: " + ", ".join(f"eps {e} {v:.3f}" for e, v in end.items())
          + f"; chains still adsorbed at eps 2.0: {ch:.3f} -> " + ("PASS" if p else "FAIL"))
if full(ANN, "2.0") and full(A, "2.0"):
    print(f"  3. anneal excess eps 2.0 {fmt(EXC['2.0'])} vs eps 0.78 {fmt(EXC['0.78'])}: < +0.014 -> "
          + ("PASS" if EXC["2.0"].mean() < 0.014 else "FAIL"))
b, a = SURV["2.0"]
if len(b) >= 5:
    if b.mean() < 0.01:
        print(f"  4. survival at eps 2.0: excess before the cycle {fmt(b)} < +0.01 -> UNGRADEABLE (nothing to survive)")
    else:
        p = a.mean() >= 0.5 * b.mean() and np.sum(a > 0) >= 5
        print(f"  4. survival at eps 2.0: before {fmt(b)}, after {fmt(a)} -> " + ("PASS" if p else "FAIL"))
if len(TGC[("2.0", "Tg_film")]) >= 5 and len(TGC[("1.3", "Tg_film")]) >= 5:
    film = all(abs(TGC[(e, "Tg_film")].mean()) < 0.01 for e in ("1.3", "2.0"))
    dv, du = TGC[("2.0", "dB1_v")], TGC[("2.0", "dB1_u")]
    h1 = all(d.mean() >= 0.02 and np.sum(d > 0) >= 5 for d in (dv, du)); h0 = all(abs(d.mean()) < 0.02 for d in (dv, du))
    print(f"  5. after the cycle: film Tg change eps 1.3 {TGC[('1.3', 'Tg_film')].mean():+.4f}, eps 2.0 {TGC[('2.0', 'Tg_film')].mean():+.4f} -> "
          + ("PASS" if film else "FAIL") + f";  ΔTg_B1 at eps 2.0: Voronoi {fmt(dv)}, DWF {fmt(du)} -> "
          + ("H1" if h1 else "H0" if h0 else "inconclusive") + " (expected H0)")

# ---- figures ----
fig, ax = plt.subplots(1, 3, figsize=(15, 4.2))
cols = {"0.78": "tab:green", "1.3": "tab:orange", "2.0": "tab:red"}
for e in EPS:
    rs = [RES[(e, s)] for s in SEEDS if (e, s) in RES]
    if rs:
        L = min(len(r) for r in rs); m = np.mean([r[:L] for r in rs], 0)
        ax[0].plot(m[:, 0], m[:, 1], "-", color=cols[e], label=f"ε {e} beads")
        ax[0].plot(m[:, 0], m[:, 2], "--", color=cols[e], label=f"ε {e} chains")
ax[0].set_xlabel("anneal time at T = 0.52 (τ)"); ax[0].set_ylabel("fraction still in the first layer")
ax[0].set_title("residence in the adsorbed layer"); ax[0].legend(fontsize=7)
x = np.arange(len(EPS))
for k, lab, mk in (("dB1_v", "ΔTg_B1 Voronoi", "o"), ("dB1_u", "ΔTg_B1 DWF", "s"), ("Tg_film", "film Tg − 0.45", "^")):
    m, er = [], []
    for e in EPS:
        v = np.array([A[(e, s)][k] for s in SEEDS if (e, s) in A]) - (0.45 if k == "Tg_film" else 0)
        m.append(v.mean() if len(v) else np.nan); er.append(v.std(ddof=1) / np.sqrt(len(v)) if len(v) > 1 else np.nan)
    ax[1].errorbar(x, m, yerr=er, fmt=mk + "-", capsize=3, label=lab)
ax[1].axhline(0, color="k", lw=0.6); ax[1].set_xticks(x, [f"ε {e}" for e in EPS]); ax[1].legend(fontsize=8)
ax[1].set_title("plain cooling: substrate-layer Tg shift vs adsorption")
for e in EPS:
    b, a = SURV[e]
    if len(b):
        ax[2].errorbar([0, 1], [b.mean(), a.mean()], yerr=[b.std(ddof=1) / np.sqrt(len(b)), a.std(ddof=1) / np.sqrt(len(a))],
                       fmt="o-", color=cols[e], capsize=3, label=f"ε {e}")
ax[2].axhline(0, color="k", lw=0.6); ax[2].set_xticks([0, 1], ["before cycle", "after Tr = 0.80"])
ax[2].set_ylabel("annealed − plain, first-layer beads/σ² at 0.47"); ax[2].set_title("does the grown layer survive?"); ax[2].legend(fontsize=8)
fig.tight_layout(); fig.savefig("figures/strong.png", dpi=200)
print("\nSaved figures/strong.png and strong_summary.csv")
