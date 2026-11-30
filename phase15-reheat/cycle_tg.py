"""Phase 15: reheat-cool cycles of annealed (Phase 14, Ta = 0.52) vs unannealed (Phase 13) glasses, graded against
the README predictions. Paired by seed: ann - ref, same Tr, same system.
Per run and leg (h = heating 0.2 -> Tr, c = cooling Tr -> 0.2): probe profiles (functions from ../phase14-anneal/anneal_tg.py),
n1 = first-layer beads per sigma^2 (z < 1.35, rough, from the cool file), hinge Tg (T <= Tr - 0.02) of film h,
and of Voronoi v / DWF u2 in B1, interior, T1.
Usage: python cycle_tg.py
"""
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
CASES = [("rough", "0.65"), ("rough", "0.80"), ("free", "0.65")]


def analyse(lbl, rough, Tr, leg):
    a, cl = profile([(f"data/prof_{lbl}_{leg}.dat", f"data/cool_{lbl}_{leg}.dat")], rough)
    c = np.loadtxt(f"data/cool_{lbl}_{leg}.dat", comments="#", ndmin=2)
    tmax = float(Tr) - 0.02
    r = {}
    sel = a[:, 0] <= tmax
    cs = cl[:, 0] <= tmax
    r["Tg_film"] = hinge(cl[cs, 0], cl[cs, 1])
    for reg, col in COL.items():
        for obs, off in (("v", 0), ("u", 1)):
            ok = sel & ~np.isnan(a[:, col + off])
            r[f"{reg}_{obs}"] = hinge(a[ok, 0], a[ok, col + off])
            g = (a[:, 0] >= 0.30) & (a[:, 0] <= 0.45)
            r[f"{reg}_{obs}_glass"] = np.mean(a[g, col + off])
    for obs in ("v", "u"):
        r[f"dB1_{obs}"] = r[f"B1_{obs}"] - r[f"int_{obs}"]
        r[f"dT1_{obs}"] = r[f"T1_{obs}"] - r[f"int_{obs}"]
    if rough:
        o = np.argsort(c[:, 1])
        r["n1_047"] = np.interp(0.47, c[o, 1], c[o, 6])
        r["n1_Tr"] = c[np.argmax(c[:, 1]), 6]
        r["n1_curve"] = c[:, [1, 6]]
    return r


R = {}
for sysn, Tr in CASES:
    for s in SEEDS:
        for h in ("ref", "ann"):
            lbl = f"{sysn}_s{s}_{h}_Tr{Tr}"
            if os.path.exists(f"data/glass_{lbl}.data"):
                R[(sysn, Tr, h, s)] = {leg: analyse(lbl, sysn == "rough", Tr, leg) for leg in ("h", "c")}
print(f"finished runs: {len(R)}/36")
if not R:
    raise SystemExit("No finished runs yet.")


def paired(sysn, Tr, leg, key):
    return np.array([R[(sysn, Tr, "ann", s)][leg][key] - R[(sysn, Tr, "ref", s)][leg][key] for s in SEEDS
                     if (sysn, Tr, "ann", s) in R and (sysn, Tr, "ref", s) in R])


def fmt(d):
    if len(d) == 0:
        return "—"
    e = d.std(ddof=1) / np.sqrt(len(d)) if len(d) > 1 else np.nan
    return f"{d.mean():+.4f}±{e:.4f} ({int(np.sum(d > 0))}/{len(d)}+)"


keys = [("n1_047", "n1 at 0.47"), ("n1_Tr", "n1 at Tr"), ("Tg_film", "film Tg"), ("int_v", "interior Tg_v"),
        ("int_u", "interior Tg_u"), ("dB1_v", "ΔTg_B1 Voronoi"), ("dB1_u", "ΔTg_B1 DWF"), ("dT1_u", "ΔTg_T1 DWF"),
        ("B1_v_glass", "B1 v (0.30-0.45)"), ("B1_u_glass", "B1 u2 (0.30-0.45)"), ("int_u_glass", "int u2 (0.30-0.45)")]
rows = []
for leg, name in (("h", "HEATING leg (0.2 -> Tr)"), ("c", "COOLING leg (Tr -> 0.2)")):
    print(f"\n{name}: ann - ref, paired by seed")
    for sysn, Tr in CASES:
        if not any(k[:2] == (sysn, Tr) for k in R):
            continue
        print(f"  {sysn} Tr {Tr}")
        for key, lab in keys:
            if sysn == "free" and (key.startswith("n1") or key in ("dB1_v", "B1_v_glass")):
                continue
            d = paired(sysn, Tr, leg, key)
            print(f"    {lab:>20}: {fmt(d)}")
            rows.append((leg, sysn, Tr, key, d.mean() if len(d) else np.nan, len(d)))
with open("cycle_summary.csv", "w") as f:
    f.write("leg,system,Tr,quantity,mean_ann_minus_ref,nseeds\n")
    for r in rows:
        f.write(",".join(map(str, r[:4])) + f",{r[4]:.5f},{r[5]}\n")

print("\nAbsolute values, cooling leg (seed mean, ref | ann):")
for sysn, Tr in CASES:
    for key in ("Tg_film", "int_u", "dB1_v", "dB1_u"):
        if sysn == "free" and key == "dB1_v":
            continue
        v = [np.mean([R[(sysn, Tr, h, s)]["c"][key] for s in SEEDS if (sysn, Tr, h, s) in R]) for h in ("ref", "ann")]
        print(f"  {sysn} Tr {Tr} {key:>8}: {v[0]:.3f} | {v[1]:.3f}")

print("\nGrading (README, Phase 15):")
full = lambda sysn, Tr: sum(k[:2] == (sysn, Tr) for k in R) >= 10
if full("rough", "0.65") and full("rough", "0.80"):
    a, b = paired("rough", "0.65", "c", "n1_047"), paired("rough", "0.80", "c", "n1_047")
    ok = a.mean() >= 0.014 and np.sum(a > 0) >= 5 and abs(b.mean()) < 0.007
    print(f"  1. n1 excess at 0.47 after the cycle: Tr 0.65 {fmt(a)}, Tr 0.80 {fmt(b)} -> " + ("PASS" if ok else "FAIL"))
if full("rough", "0.65"):
    dv, du = paired("rough", "0.65", "c", "dB1_v"), paired("rough", "0.65", "c", "dB1_u")
    h1 = all(d.mean() >= 0.02 and np.sum(d > 0) >= 5 for d in (dv, du))
    h0 = all(abs(d.mean()) < 0.02 for d in (dv, du))
    print(f"  2. ΔTg_B1 change (cooling, Tr 0.65): Voronoi {fmt(dv)}, DWF {fmt(du)} -> "
          + ("H1" if h1 else "H0" if h0 else "inconclusive") + "  (expected H0)")
ds = {Tr: paired("rough", Tr, "c", "Tg_film").mean() for Tr in ("0.65", "0.80") if full("rough", Tr)}
if ds:
    print("  3. rough film Tg change: " + ", ".join(f"Tr {k} {v:+.4f}" for k, v in ds.items()) + " -> "
          + ("PASS" if all(abs(v) < 0.01 for v in ds.values()) else "FAIL"))
if full("free", "0.65"):
    d = {k: paired("free", "0.65", "c", k).mean() for k in ("Tg_film", "int_v", "int_u", "dT1_u")}
    print("  4. free control: " + ", ".join(f"{k} {v:+.4f}" for k, v in d.items()) + " -> "
          + ("PASS" if all(abs(v) < 0.01 for v in d.values()) else "FAIL"))
if full("rough", "0.65"):
    u = np.concatenate([paired("rough", Tr, "h", "B1_u_glass") for Tr in ("0.65", "0.80")])
    v = np.concatenate([paired("rough", Tr, "h", "B1_v_glass") for Tr in ("0.65", "0.80")])
    ok = np.sum(u < 0) >= 0.8 * len(u) and np.sum(v < 0) >= 0.8 * len(v)
    print(f"  5. heating leg, annealed B1 starts denser/stiffer: u2 {fmt(u)}, v {fmt(v)} (both Tr pooled; need >= 5/6 lower) -> "
          + ("PASS" if ok else "FAIL"))

# ---- figure: n1 through the cycle (seed mean) ----
fig, ax = plt.subplots(1, 2, figsize=(11, 4.2), sharey=True)
for a_, Tr in zip(ax, ("0.65", "0.80")):
    for h, col in (("ref", "k"), ("ann", "tab:green")):
        for leg, ls in (("h", ":"), ("c", "-")):
            cur = [R[("rough", Tr, h, s)][leg]["n1_curve"] for s in SEEDS if ("rough", Tr, h, s) in R]
            if not cur:
                continue
            L = min(len(x) for x in cur)
            a_.plot(np.mean([x[:L, 0] for x in cur], 0), np.mean([x[:L, 1] for x in cur], 0), ls, color=col,
                    label=f"{h} {'heat' if leg == 'h' else 'cool'}")
    a_.set_title(f"rough 0.78: first layer through the cycle, Tr = {Tr}"); a_.set_xlabel("T")
ax[0].set_ylabel("first-layer beads / σ² (z < 1.35)"); ax[0].legend(fontsize=8)
fig.tight_layout(); os.makedirs("figures", exist_ok=True); fig.savefig("figures/cycle.png", dpi=200)
print("\nSaved figures/cycle.png and cycle_summary.csv")
