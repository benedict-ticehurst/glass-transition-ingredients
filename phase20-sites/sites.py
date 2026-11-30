"""Phase 20: specific strong sites (eps_site 3.0 / 6.0, 64 of 512 top atoms) on the eps 0.78 rough substrate,
paired by seed with the plain eps 0.78 substrate (same Phase 3 films), graded against the README predictions.

A. plain cooling h = 20: film Tg, local Tg (Voronoi v, DWF u) B1 / interior / T1, n1p and site coordination at 0.47
B. site coordination at 0.47, ann - ref (cool file column 7 = mean beads within 1.5 sigma of a site)
C. residence during the anneal at 0.52 (first-layer dumps id mol x y z): all first-layer beads, and site-bound beads
   (z < 1.35 and within 1.5 sigma of a site atom, positions from the glass data file)
D. anneal excess n1p at 0.47 (ann - ref), survival through the 0.80 cycle (n1 col 6, ann - ref)
E. film Tg at h = 20 and h = 6 vs fixed-area bulk 0.466
Controls (eps 0.78, no sites): Phase 13 plain, 14 anneal, 15 cycles, 16 residence dumps (seeds 1-3), 8/17 h = 6.
Usage: python sites.py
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
SYS = ["0.78", "3.0", "6.0"]          # "0.78" = plain substrate (control), others = eps_site
TB = 0.4662
P8, P13, P14, P15, P16, P17 = (f"../{d}/data" for d in ("phase08-rough", "phase13-local-volume", "phase14-anneal",
                                                        "phase15-reheat", "phase16-strong", "phase17-thin"))
ok = lambda *p: all(os.path.exists(x) for x in p)


def local(pairs, tmax):
    a, cl = profile(pairs, True)
    r = {"n1p_047": np.interp(0.47, a[::-1, 0], a[::-1, 1])}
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


def col_at(path, col, T=0.47):
    c = np.loadtxt(path, comments="#", ndmin=2)
    o = np.argsort(c[:, 1])
    return np.interp(T, c[o, 1], c[o, col])


def film_tg(path):
    d = np.loadtxt(path, comments="#", ndmin=2); s = d[:, 1] <= 0.8
    return hinge(d[s, 1], d[s, 2])


def sites_xy(datafile):
    out, on = [], False
    with open(datafile) as f:
        for l in f:
            if l.startswith("Atoms"):
                on = True; next(f); continue
            if on:
                if not l.strip():
                    if out:
                        break
                    continue
                w = l.split()
                if w[2] == "3":
                    out.append([float(w[3]), float(w[4]), float(w[5])])
    return np.array(out)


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
                yield step, np.array([f.readline().split() for _ in range(n)], float).reshape(n, -1)


def bound(d, S, L=30.0):
    """ids of beads (z < 1.35) within 1.5 sigma of any site."""
    dx = d[:, None, 2:4] - S[None, :, :2]
    dx -= L * np.round(dx / L)
    r2 = np.sum(dx ** 2, -1) + (d[:, None, 4] - S[None, :, 2]) ** 2
    return set(d[np.any(r2 < 2.25, 1), 0].astype(int))


# ---- load ----
A, ANN, CYC, RES, H6 = {}, {}, {}, {}, {}
for s in SEEDS:
    t = f"rough_h20_s{s}_e0.78_r1e-3"
    if ok(f"{P13}/glass_{t}.data"):
        A[("0.78", s)] = local([(f"{P13}/prof_{t}.dat", f"{P13}/cool_{t}.dat")], 0.8)
    la = f"{t}_a0.52_t4000"
    if ok(f"{P14}/glass_{la}.data"):
        ANN[("0.78", s)] = local([(f"{P14}/prof_{la}_{p}.dat", f"{P14}/cool_{la}_{p}.dat") for p in (1, 2)], 0.8)
    for h in ("ref", "ann"):
        lab = f"rough_s{s}_{h}_Tr0.80"
        if ok(f"{P15}/glass_{lab}.data"):
            CYC[("0.78", h, s)] = {"before": col_at(f"{P15}/cool_{lab}_h.dat", 6), "after": col_at(f"{P15}/cool_{lab}_c.dat", 6)}
    dp = f"../phase16-strong/dumps/lay_{la}.lammpstrj"
    if ok(dp):
        fr = [(st, set(d[:, 0].astype(int))) for st, d in frames(dp)]
        RES[("0.78", s)] = {"all": len(fr[-1][1] & fr[0][1]) / len(fr[0][1]), "site": np.nan}
    p6 = f"{P8}/cool_h6_s{s}_e0.78_r1e-3.dat" if s <= 3 else f"{P17}/cool_h6_s{s}_e0.78_r1e-3.dat"
    if ok(p6):
        H6[("0.78", s)] = film_tg(p6)
    for e in ("3.0", "6.0"):
        t = f"site_h20_s{s}_es{e}_r1e-3"
        if ok(f"data/glass_{t}.data"):
            A[(e, s)] = local([(f"data/prof_{t}.dat", f"data/cool_{t}.dat")], 0.8)
            A[(e, s)]["occ_047"] = col_at(f"data/cool_{t}.dat", 7)
        la = f"{t}_a0.52_t4000"
        if ok(f"data/glass_{la}.data"):
            ANN[(e, s)] = local([(f"data/prof_{la}_{p}.dat", f"data/cool_{la}_{p}.dat") for p in (1, 2)], 0.8)
            ANN[(e, s)]["occ_047"] = col_at(f"data/cool_{la}_2.dat", 7)
            if ok(f"dumps/lay_{la}.lammpstrj"):
                S = sites_xy(f"data/glass_{la}.data")
                fr = list(frames(f"dumps/lay_{la}.lammpstrj"))
                a0, a1 = set(fr[0][1][:, 0].astype(int)), set(fr[-1][1][:, 0].astype(int))
                b0, b1 = bound(fr[0][1], S), bound(fr[-1][1], S)
                RES[(e, s)] = {"all": len(a0 & a1) / len(a0), "site": len(b0 & b1) / len(b0), "nbound": len(b0)}
        for h in ("ref", "ann"):
            lab = f"cyc_es{e}_s{s}_{h}_Tr0.80"
            if ok(f"data/glass_{lab}.data"):
                CYC[(e, h, s)] = {"before": col_at(f"data/cool_{lab}_h.dat", 6), "after": col_at(f"data/cool_{lab}_c.dat", 6),
                                  "occ_before": col_at(f"data/cool_{lab}_h.dat", 7), "occ_after": col_at(f"data/cool_{lab}_c.dat", 7)}
        p6 = f"data/cool_site_h6_s{s}_es{e}_r1e-3.dat"
        if ok(p6.replace("/cool_", "/glass_").replace(".dat", ".data")):
            H6[(e, s)] = film_tg(p6)
n = lambda D, e: sum(1 for k in D if k[0] == e)
print("runs (ctrl / es3 / es6): plain " + " / ".join(str(n(A, e)) for e in SYS) + ", anneal " + " / ".join(str(n(ANN, e)) for e in SYS)
      + ", cycles " + " / ".join(str(n(CYC, e)) for e in SYS) + ", h6 " + " / ".join(str(n(H6, e)) for e in SYS))


def fmt(d):
    d = np.asarray(d, float)
    if len(d) == 0:
        return "—"
    e = d.std(ddof=1) / np.sqrt(len(d)) if len(d) > 1 else np.nan
    return f"{d.mean():+.4f}±{e:.4f} ({int(np.sum(d > 0))}/{len(d)}+)"


def ms(v):
    v = np.asarray(v, float)
    return f"{v.mean():.4f}±{v.std(ddof=1) / np.sqrt(len(v)):.4f}" if len(v) > 1 else "—"


pair = lambda D, e, k, base="0.78": np.array([D[(e, s)][k] - D[(base, s)][k] for s in SEEDS if (e, s) in D and (base, s) in D])

print("\nA. Plain cooling, h = 20, seed mean ± sem:")
for e in SYS:
    rs = [A[(e, s)] for s in SEEDS if (e, s) in A]
    if rs:
        extra = f"  site coord at 0.47 {ms([r['occ_047'] for r in rs])}" if e != "0.78" else ""
        print(f"  {'plain 0.78' if e == '0.78' else 'site ' + e:>10}: film Tg {ms([r['Tg_film'] for r in rs])}  ΔB1 v {ms([r['dB1_v'] for r in rs])}"
              f"  ΔB1 u {ms([r['dB1_u'] for r in rs])}  n1p {ms([r['n1p_047'] for r in rs])}{extra}")
for e in ("3.0", "6.0"):
    print(f"  site {e} − plain, paired: film Tg {fmt(pair(A, e, 'Tg_film'))}  ΔB1 v {fmt(pair(A, e, 'dB1_v'))}  "
          f"ΔB1 u {fmt(pair(A, e, 'dB1_u'))}  n1p {fmt(pair(A, e, 'n1p_047'))}")

print("\nB. Site coordination at 0.47 (beads within 1.5σ of a site), ann − ref:")
OCC = {}
for e in ("3.0", "6.0"):
    OCC[e] = np.array([ANN[(e, s)]["occ_047"] - A[(e, s)]["occ_047"] for s in SEEDS if (e, s) in ANN and (e, s) in A])
    print(f"  site {e}: {fmt(OCC[e])}")

print("\nC. Residence after 4000τ at 0.52: all first-layer beads | site-bound beads (bound at start, n per run)")
for e in SYS:
    rs = [RES[(e, s)] for s in SEEDS if (e, s) in RES]
    if rs:
        print(f"  {e:>4} ({len(rs)} seeds): {np.mean([r['all'] for r in rs]):.3f} | "
              + (f"{np.mean([r['site'] for r in rs]):.3f} (n ≈ {np.mean([r['nbound'] for r in rs]):.0f})" if e != "0.78" else "—"))

print("\nD. Anneal excess n1p at 0.47 (ann − ref) and survival through the 0.80 cycle (n1, ann − ref):")
EXC, SURV = {}, {}
for e in SYS:
    EXC[e] = np.array([ANN[(e, s)]["n1p_047"] - A[(e, s)]["n1p_047"] for s in SEEDS if (e, s) in ANN and (e, s) in A])
    pr = [s for s in SEEDS if (e, "ann", s) in CYC and (e, "ref", s) in CYC]
    b = np.array([CYC[(e, "ann", s)]["before"] - CYC[(e, "ref", s)]["before"] for s in pr])
    a = np.array([CYC[(e, "ann", s)]["after"] - CYC[(e, "ref", s)]["after"] for s in pr])
    SURV[e] = (b, a)
    kept = f"kept {a.mean() / b.mean():.0%}" if len(b) and abs(b.mean()) > 1e-4 else ""
    print(f"  {e:>4}: excess {fmt(EXC[e])}   cycle before {fmt(b)}  after {fmt(a)}  {kept}")

print("\nE. Film Tg − fixed-area bulk (0.466), seed mean; paired vs plain 0.78:")
for e in SYS:
    v20 = [A[(e, s)]["Tg_film"] for s in SEEDS if (e, s) in A]; v6 = [H6[(e, s)] for s in SEEDS if (e, s) in H6]
    d6 = np.array([H6[(e, s)] - H6[("0.78", s)] for s in SEEDS if (e, s) in H6 and ("0.78", s) in H6]) if e != "0.78" else []
    print(f"  {e:>4}: h20 {np.mean(v20) - TB if v20 else np.nan:+.4f}   h6 {np.mean(v6) - TB if v6 else np.nan:+.4f}"
          + (f"   h6 paired vs plain {fmt(d6)}" if len(d6) else ""))

with open("sites_summary.csv", "w") as f:
    f.write("system,quantity,mean,sem,n\n")
    def w(x, q, v):
        v = np.asarray(v, float)
        if len(v):
            f.write(f"{x},{q},{v.mean():.4f},{v.std(ddof=1) / np.sqrt(len(v)) if len(v) > 1 else np.nan:.4f},{len(v)}\n")
    for e in SYS:
        rs = [A[(e, s)] for s in SEEDS if (e, s) in A]
        for k in ("Tg_film", "dB1_v", "dB1_u", "dT1_u", "n1p_047"):
            w(e, "plain_" + k, [r[k] for r in rs])
        w(e, "h6_Tg", [H6[(e, s)] for s in SEEDS if (e, s) in H6])
        w(e, "anneal_excess_n1p", EXC[e]); w(e, "cycle_before", SURV[e][0]); w(e, "cycle_after", SURV[e][1])
        rr = [RES[(e, s)] for s in SEEDS if (e, s) in RES]
        w(e, "residence_all", [r["all"] for r in rr]); w(e, "residence_site", [r["site"] for r in rr if e != "0.78"])
        if e != "0.78":
            w(e, "site_coord_ann_minus_ref", OCC[e])

# ---- grading ----
print("\nGrading (README, Phase 20):")
full = lambda D, e: n(D, e) >= 5
if all(full(ANN, e) and full(A, e) for e in ("3.0", "6.0")):
    p = all(abs(OCC[e].mean()) < 0.05 for e in OCC)
    print(f"  1. site coordination ann − ref: 3.0 {fmt(OCC['3.0'])}, 6.0 {fmt(OCC['6.0'])} -> " + ("PASS" if p else "FAIL"))
if full(RES, "6.0") and full(RES, "3.0"):
    r6 = np.mean([RES[("6.0", s)]["site"] for s in SEEDS if ("6.0", s) in RES]); r3 = np.mean([RES[("3.0", s)]["site"] for s in SEEDS if ("3.0", s) in RES])
    print(f"  2. site-bound residence: ε 6 {r6:.3f}, ε 3 {r3:.3f} -> " + ("PASS" if r6 >= 0.95 and r3 < r6 else "FAIL"))
b, a = SURV["6.0"]
if len(EXC["6.0"]) >= 5 and len(b) >= 5:
    kept = a.mean() / b.mean() if abs(b.mean()) > 1e-4 else np.nan
    p = EXC["6.0"].mean() >= 0.015 and kept >= 0.3 and np.sum(a > 0) >= 5
    print(f"  3. ε 6: excess {fmt(EXC['6.0'])}; cycle before {fmt(b)} after {fmt(a)} (kept {kept:.0%}) -> " + ("PASS" if p else "FAIL") + " (forecast FAIL)")
if full(A, "6.0"):
    d = pair(A, "6.0", "dB1_u")
    print(f"  4. ε 6 ΔB1 (DWF) − plain: {fmt(d)} -> " + ("PASS" if d.mean() >= 0.02 and np.sum(d > 0) >= 5 else "FAIL"))
if all(full(A, e) and full(H6, e) for e in ("3.0", "6.0")):
    top = max(max(np.mean([A[(e, s)]["Tg_film"] for s in SEEDS if (e, s) in A]), np.mean([H6[(e, s)] for s in SEEDS if (e, s) in H6])) - TB
              for e in ("3.0", "6.0"))
    print(f"  5. highest film Tg − bulk: {top:+.4f} -> " + ("PASS" if top <= 0.01 else "FAIL"))

# ---- figure ----
C = {"0.78": "#eda100", "3.0": "#e87ba4", "6.0": "#008300"}
LAB = {"0.78": "plain ε 0.78", "3.0": "sites ε 3", "6.0": "sites ε 6"}
INK2 = "#5f5e58"
fig, ax = plt.subplots(1, 3, figsize=(15, 4.3))
x = np.arange(3)
for i, (k, lab) in enumerate((("dB1_u", "substrate layer ΔTg (DWF)"), ("dB1_v", "substrate layer ΔTg (Voronoi)"), ("Tg_film", "film Tg − 0.466"))):
    m, er = [], []
    for e in SYS:
        v = np.array([A[(e, s)][k] for s in SEEDS if (e, s) in A]) - (TB if k == "Tg_film" else 0)
        m.append(v.mean() if len(v) else np.nan); er.append(v.std(ddof=1) / np.sqrt(len(v)) if len(v) > 1 else np.nan)
    ax[0].errorbar(x + 0.1 * (i - 1), m, yerr=er, fmt="osD"[i], color=["#1f1f1e", INK2, "#9a9890"][i], capsize=3, label=lab)
ax[0].axhline(0, color=INK2, lw=1); ax[0].set_xticks(x, [LAB[e] for e in SYS]); ax[0].legend(fontsize=8, frameon=False)
ax[0].set_title("h = 20, plain cooling", loc="left")
for e in SYS:
    b, a = SURV[e]
    if len(b) > 1:
        ax[1].errorbar([0, 1], [b.mean(), a.mean()], yerr=[b.std(ddof=1) / np.sqrt(len(b)), a.std(ddof=1) / np.sqrt(len(a))],
                       fmt="o-", color=C[e], capsize=3, label=LAB[e])
ax[1].axhline(0, color=INK2, lw=1); ax[1].set_xticks([0, 1], ["after anneal", "after reheat to 0.80"])
ax[1].set_ylabel("annealed − plain, first-layer beads/σ² at 0.47"); ax[1].set_title("does annealed growth survive?", loc="left")
ax[1].legend(fontsize=8, frameon=False)
for i, e in enumerate(SYS):
    v20 = np.array([A[(e, s)]["Tg_film"] for s in SEEDS if (e, s) in A]) - TB
    v6 = np.array([H6[(e, s)] for s in SEEDS if (e, s) in H6]) - TB
    for j, v in enumerate((v6, v20)):
        if len(v) > 1:
            ax[2].errorbar(j + 0.1 * (i - 1), v.mean(), yerr=v.std(ddof=1) / np.sqrt(len(v)), fmt="o", color=C[e], capsize=3,
                           label=LAB[e] if j == 0 else None)
ax[2].axhline(0, color=INK2, lw=1); ax[2].set_xticks([0, 1], ["h = 6 (≈ 5σ)", "h = 20 (≈ 16σ)"])
ax[2].set_ylabel("film Tg − bulk Tg"); ax[2].set_title("film Tg", loc="left"); ax[2].legend(fontsize=8, frameon=False)
fig.tight_layout(); os.makedirs("figures", exist_ok=True); fig.savefig("figures/sites.png", dpi=200)
print("\nSaved figures/sites.png and sites_summary.csv")
