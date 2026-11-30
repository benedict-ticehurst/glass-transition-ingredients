"""Phase 14: effect of annealing at Ta on the substrate-layer and film Tg; graded against the README predictions.

Reference (ta = 0): Phase 13 runs (../phase13-local-volume), the same films, seeds and probes.
Annealed runs: data/prof_<lbl>_1.dat + _2.dat (before / after the anneal), cool_<lbl>_1/_2.dat, anneal_<lbl>.dat.
The first probe block of each part is dropped (dr^2 over ~0 time). Regions and hinge fits as in probe_tg.py:
half-density surfaces per block; B1 = 0-1.5 sigma above the bottom one, T1 below the top one, interior >= 5 sigma.
n1p = polymer beads per sigma^2 with z in [0, 1.5) above the substrate top (rough only; from the 0.5 bins).
Usage: python anneal_tg.py [--tmax 0.8]
"""
import argparse
import os

import numpy as np
import matplotlib.pyplot as plt

ap = argparse.ArgumentParser()
ap.add_argument("--tmax", type=float, default=0.8)
args = ap.parse_args()
os.chdir(os.path.dirname(os.path.abspath(__file__)))
REF = "../phase13-local-volume"
SEEDS = [1, 2, 3, 4, 5, 6]
TB_GRID = np.linspace(0.25, 0.75, 501)
REG = {"B1": ("b", -0.5, 1.5), "T1": ("t", -0.5, 1.5)}
COND = [("rough", "0.60", "1000"), ("rough", "0.60", "4000"), ("rough", "0.52", "4000"),
        ("free", "0.60", "4000"), ("free", "0.52", "4000")]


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
    with open(path) as f:
        lines = [l for l in f if not l.startswith("#")]
    i = 0
    while i < len(lines):
        step, nch, _ = map(int, lines[i].split())
        yield step, np.array([list(map(float, l.split())) for l in lines[i + 1:i + 1 + nch]])
        i += 1 + nch


def crossings(z, rho):
    half = 0.5 * np.median(rho[rho > 0.7 * rho.max()])
    above = np.where(rho >= half)[0]
    lo, hi = above[0], above[-1]
    zb = np.interp(half, [rho[lo - 1], rho[lo]], [z[lo - 1], z[lo]]) if lo > 0 else z[0]
    zt = np.interp(half, [rho[hi + 1], rho[hi]], [z[hi + 1], z[hi]]) if hi + 1 < len(z) else z[-1]
    return zb, zt


def profile(pairs, rough):
    """pairs: [(prof file, cool file), ...]. Rows: T, n1p, then (v, u2) for B1, int, T1. Plus cool rows (T, h)."""
    out, cool = [], []
    for pf, cf in pairs:
        c = np.loadtxt(cf, comments="#", ndmin=2)
        st, Tc = c[:, 0], c[:, 1]
        cool.append(c[:, 1:3])
        for k, (step, b) in enumerate(blocks(pf)):
            if k == 0 or step > st[-1] + 1:
                continue
            z, n, rho, v, u2 = b[:, 1], b[:, 2], b[:, 3], b[:, 4], b[:, 5]
            zb, zt = crossings(z, rho)
            db, dt = z - zb, zt - z
            row = [np.interp(step, st, Tc), np.sum(n[(z > 0) & (z < 1.5)]) / 900.0 if rough else np.nan]
            masks = {r: ((db if s == "b" else dt) >= a) & ((db if s == "b" else dt) < e) for r, (s, a, e) in REG.items()}
            masks["int"] = (db >= 5) & (dt >= 5)
            for r in ("B1", "int", "T1"):
                m = masks[r] & (n > 0); w = n[m]
                row += [np.sum(w * v[m]) / w.sum(), np.sum(w * u2[m]) / w.sum()] if w.sum() > 0 else [np.nan] * 2
            out.append(row)
    a = np.array(out); a = a[np.argsort(-a[:, 0])]
    cl = np.vstack(cool)
    return a, cl


COL = {"B1": 2, "int": 4, "T1": 6}       # v; u2 = +1


def summarize(a, cl):
    sel = a[:, 0] <= args.tmax
    r = {"n1p_047": np.interp(0.47, a[::-1, 0], a[::-1, 1]), "n1p_Ta": None}
    cs = cl[:, 0] <= args.tmax
    r["Tg_film"] = hinge(cl[cs, 0], cl[cs, 1])
    for reg, c in COL.items():
        for obs, off in (("v", 0), ("u", 1)):
            ok = sel & ~np.isnan(a[:, c + off])
            r[f"{reg}_{obs}"] = hinge(a[ok, 0], a[ok, c + off])
    for obs in ("v", "u"):
        r[f"dB1_{obs}"] = r[f"B1_{obs}"] - r[f"int_{obs}"]
        r[f"dT1_{obs}"] = r[f"T1_{obs}"] - r[f"int_{obs}"]
    return r


ref, ann, traces = {}, {}, {}
for s in SEEDS:
    for sysn, tag in (("rough", f"rough_h20_s{s}_e0.78_r1e-3"), ("free", f"free_h20_s{s}_r1e-3")):
        if os.path.exists(f"{REF}/data/glass_{tag}.data"):
            ref[(sysn, s)] = summarize(*profile([(f"{REF}/data/prof_{tag}.dat", f"{REF}/data/cool_{tag}.dat")], sysn == "rough"))
    for sysn, Ta, ta in COND:
        lbl = (f"rough_h20_s{s}_e0.78_r1e-3" if sysn == "rough" else f"free_h20_s{s}_r1e-3") + f"_a{Ta}_t{ta}"
        if not os.path.exists(f"data/glass_{lbl}.data"):
            continue
        ann[(sysn, Ta, ta, s)] = summarize(*profile([(f"data/prof_{lbl}_{p}.dat", f"data/cool_{lbl}_{p}.dat") for p in (1, 2)],
                                                    sysn == "rough"))
        tr = np.loadtxt(f"data/anneal_{lbl}.dat", comments="#", ndmin=2)
        traces[(sysn, Ta, ta, s)] = tr
print(f"reference runs (Phase 13): {len(ref)}   annealed runs finished: {len(ann)}/30")
if not ann:
    raise SystemExit("No finished Phase 14 runs yet.")


def paired(sysn, Ta, ta, key):
    d = np.array([ann[(sysn, Ta, ta, s)][key] - ref[(sysn, s)][key] for s in SEEDS
                  if (sysn, Ta, ta, s) in ann and (sysn, s) in ref])
    return d


def fmt(d):
    if len(d) == 0:
        return "—"
    e = d.std(ddof=1) / np.sqrt(len(d)) if len(d) > 1 else np.nan
    return f"{d.mean():+.3f}±{e:.3f} ({int(np.sum(d > 0))}/{len(d)}+)"


# ---- anneal traces: n1 (rough) and h during the hold ----
print("\nDuring the anneal (seed mean): rough n1 = first-layer beads/σ² (z < 1.35); free: h")
for sysn, Ta, ta in COND:
    tr = [traces[k] for k in traces if k[:3] == (sysn, Ta, ta)]
    if not tr:
        continue
    j = 3 if sysn == "rough" else 2
    t0 = tr[0][0, 0]
    at = lambda T_: np.mean([np.interp(t0 + T_ / 0.005, x[:, 0], x[:, j]) for x in tr])
    pts = [p for p in (20, 200, 1000, 2000, 4000) if p <= int(ta)]
    print(f"  {sysn:5} Ta {Ta} ta {ta:>4}: " + "  ".join(f"t={p}: {at(p):.4f}" for p in pts))

# ---- paired changes vs ta = 0 ----
keys = [("n1p_047", "n1(z<1.5) at 0.47"), ("Tg_film", "film Tg (h)"), ("int_v", "interior Tg_v"), ("int_u", "interior Tg_u"),
        ("dB1_v", "ΔTg_B1 Voronoi"), ("dB1_u", "ΔTg_B1 DWF"), ("dT1_u", "ΔTg_T1 DWF")]
print("\nChange vs ta = 0 (annealed minus Phase 13, paired by seed):")
print(f"  {'condition':>20} " + " ".join(f"{lab:>24}" for _, lab in keys))
rows = []
for sysn, Ta, ta in COND:
    if not any(k[:3] == (sysn, Ta, ta) for k in ann):
        continue
    cells = []
    for key, _ in keys:
        if sysn == "free" and key in ("n1p_047", "dB1_v"):
            cells.append("—"); continue
        d = paired(sysn, Ta, ta, key); cells.append(fmt(d))
        rows.append((sysn, Ta, ta, key, d.mean() if len(d) else np.nan, len(d)))
    print(f"  {sysn + ' ' + Ta + ' ' + ta:>20} " + " ".join(f"{c:>24}" for c in cells))
print("  (free B1 Voronoi is biased at the free surface; not used)")
with open("anneal_summary.csv", "w") as f:
    f.write("system,Ta,ta,quantity,mean_change,nseeds\n")
    for r in rows:
        f.write(f"{r[0]},{r[1]},{r[2]},{r[3]},{r[4]:.4f},{r[5]}\n")

# ---- grading ----
print("\nGrading (README, Phase 14):")
have = lambda c: sum(k[:3] == c for k in ann) >= 5
if have(("rough", "0.60", "4000")):
    tr = [traces[k] for k in traces if k[:3] == ("rough", "0.60", "4000")]
    t0 = tr[0][0, 0]
    n = lambda T_: np.mean([np.interp(t0 + T_ / 0.005, x[:, 0], x[:, 3]) for x in tr])
    rise_tot, rise_1k = n(4000) - n(20), n(1000) - n(20)
    d4 = paired("rough", "0.60", "4000", "n1p_047"); d1 = paired("rough", "0.60", "1000", "n1p_047")
    ok = rise_tot > 0 and rise_1k >= 0.5 * rise_tot and np.sum(d4 > 0) >= 5
    print(f"  1. n1 rise in anneal {rise_tot:+.4f} (by 1000τ {rise_1k:+.4f}); n1 at 0.47 after 4000τ {fmt(d4)}, "
          f"after 1000τ {fmt(d1)} -> " + ("PASS" if ok else "FAIL"))
if have(("free", "0.60", "4000")):
    ds = {k: paired("free", "0.60", "4000", k).mean() for k in ("Tg_film", "int_v", "int_u")}
    print("  2. free Ta 0.60: " + ", ".join(f"{k} {v:+.3f}" for k, v in ds.items()) + " -> "
          + ("PASS" if all(abs(v) < 0.01 for v in ds.values()) else "FAIL"))
if have(("rough", "0.60", "4000")):
    dv, du = paired("rough", "0.60", "4000", "dB1_v"), paired("rough", "0.60", "4000", "dB1_u")
    h1 = all(d.mean() >= 0.02 and np.sum(d > 0) >= 5 for d in (dv, du))
    h0 = all(abs(d.mean()) < 0.02 for d in (dv, du))
    print(f"  3. rough B1 ΔTg change: Voronoi {fmt(dv)}, DWF {fmt(du)} -> " + ("H1" if h1 else "H0" if h0 else "inconclusive")
          + "  (expected H0)")
c4 = [c for c in COND if c[0] == "rough" and have(c)]
if c4:
    ds = {f"{c[1]}/{c[2]}": paired(*c, "Tg_film").mean() for c in c4}
    print("  4. rough film Tg change: " + ", ".join(f"{k} {v:+.3f}" for k, v in ds.items()) + " -> "
          + ("PASS" if all(abs(v) < 0.01 for v in ds.values()) else "FAIL"))

# ---- figure ----
fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
for (sysn, Ta, ta), col in zip(COND[:3], ("tab:olive", "tab:green", "tab:blue")):
    tr = [traces[k] for k in traces if k[:3] == (sysn, Ta, ta)]
    if tr:
        L = min(len(x) for x in tr)
        y = np.mean([x[:L, 3] for x in tr], 0); t = (tr[0][:L, 0] - tr[0][0, 0]) * 0.005 + 20
        ax[0].plot(t, y, color=col, label=f"Ta {Ta}, {ta}τ")
ax[0].set_xscale("log"); ax[0].set_xlabel("anneal time (τ)"); ax[0].set_ylabel("first-layer beads / σ²")
ax[0].set_title("rough 0.78: layer filling during the anneal"); ax[0].legend(fontsize=8)
labs = [lab for _, lab in keys[1:]]
for i, (sysn, Ta, ta) in enumerate(COND):
    vals = [paired(sysn, Ta, ta, k) for k, _ in keys[1:]]
    if not any(len(v) for v in vals):
        continue
    m = [v.mean() if len(v) and not (sysn == "free" and k == "dB1_v") else np.nan for v, (k, _) in zip(vals, keys[1:])]
    e = [v.std(ddof=1) / np.sqrt(len(v)) if len(v) > 1 else np.nan for v in vals]
    ax[1].errorbar(np.arange(len(labs)) + 0.12 * (i - 2), m, yerr=e, fmt="o", capsize=3, label=f"{sysn} {Ta} {ta}τ")
ax[1].axhline(0, color="k", lw=0.6); ax[1].axhspan(-0.02, 0.02, color="0.9", zorder=0)
ax[1].set_xticks(range(len(labs)), labs, rotation=30, ha="right", fontsize=8)
ax[1].set_ylabel("change vs ta = 0 (paired)"); ax[1].legend(fontsize=7); ax[1].set_title("Tg changes from annealing")
fig.tight_layout(); os.makedirs("figures", exist_ok=True); fig.savefig("figures/anneal.png", dpi=200)
print("\nSaved figures/anneal.png and anneal_summary.csv")
