"""Phase 47: a film over end-tethered brushes (pre-declared, README Phase 47).
Constant grafted mass (sg * Ng = 2 chains·beads/σ², dry thickness ≈ 2.4σ): Ng 10/20/50/100 at sg 0.2/0.1/0.04/0.02;
92 x N = 50 film chains (= the h6 films) on top; rough ε 0.78 crystal; brush mobile (m) or frozen in its T = 1 structure (f);
control = plain h6 film through the same input. 12 seeds, q 1e-3, dt 0.01.
Tg (hinge, T ≤ 0.8) of: pe_f (film beads' PE, primary), U_f = pe_f − E_fb/2 − E_fs/2 (film-internal), E_ff, brush pe (mobile arms).
Structure from melt_*.data (T = 1 after 500τ on the crystal): brush height, overlap fraction, film beads touching the crystal.
Usage: python brush47.py   (SMOKE=1 uses smoke/)
"""
import os, glob
import numpy as np
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

os.chdir(os.path.dirname(os.path.abspath(__file__)))
SMOKE = os.environ.get("SMOKE") == "1"
src = open("../phase32-box/box.py").read()
ns = {"np": np, "stats": stats, "rng": np.random.default_rng(47), "NBOOT": 1000, "os": os}
exec(src[src.index("TC = np.round"):src.index("# ---------------------------------------------------------------- data")], ns)
hinge, welch, coverage = ns["hinge"], ns["welch"], ns["coverage"]
LOG = []
def say(*a): s = " ".join(str(x) for x in a); print(s); LOG.append(s)
D = "smoke/data" if SMOKE else "data"
G = {10: 0.2, 20: 0.1, 50: 0.04, 100: 0.02}; SEEDS = range(1, 13); L = 30.0
say("Phase 47: film over end-tethered brushes" + ("   [SMOKE]" if SMOKE else ""))

BULK = np.array([hinge(c[:, 1], c[:, 5]) for c in (np.loadtxt(f, ndmin=2) for f in sorted(glob.glob("../phase43-rate/data/cool_bulk_m*_r1e-3.dat")))])
say(f"bulk (Phase 43, q 1e-3, dt 0.01, n {len(BULK)}): {BULK.mean():.4f}")

def atoms(f):
    Ls = open(f).read().split("\n"); i = next(k for k, l in enumerate(Ls) if l.startswith("Atoms")); rows = []
    for l in Ls[i + 2:]:
        if not l.strip(): break
        rows.append(l.split()[:6])
    return np.array(rows, float)
def structure(f, ng_beads):
    a = atoms(f); zf = a[a[:, 2] == 1, 5]; zb = a[(a[:, 2] == 3) | (a[:, 2] == 4), 5]
    bins = np.arange(0, 16, 0.5); rf = np.histogram(zf, bins)[0] / (L * L * 0.5); rb = np.histogram(zb, bins)[0] / (L * L * 0.5)
    ov = (np.minimum(rf, rb).sum() * 0.5) / (len(zb) / (L * L)) if len(zb) else np.nan    # fraction of brush mass mixed with film
    return {"hb": 2 * zb.mean() if len(zb) else np.nan, "ov": ov, "nfs": (zf < 1.35).sum() / (L * L), "zf10": np.percentile(zf, 10)}
OBS = {"pef": "film PE (primary)", "uf": "film-internal U_f", "eff": "film pair E_ff"}
def tgs(c):
    T = c[:, 1]
    return {"pef": hinge(T, c[:, 2]), "uf": hinge(T, c[:, 2] - 0.5 * c[:, 4] - 0.5 * c[:, 5]), "eff": hinge(T, c[:, 3]),
            "brush": hinge(T, c[:, 6]) if np.abs(c[:, 6]).max() > 0 else np.nan}
ARMS = [("ctl", None, None)] + [(f"g{g}_{k}", g, k) for g in G for k in ("m", "f")]
R, S = {}, {}
for lab, g, k in ARMS:
    v = {o: [] for o in list(OBS) + ["brush"]}; st = []; nbad = nmiss = 0
    for s in SEEDS:
        out = f"ctl_s{s}" if lab == "ctl" else f"g{g}_s{s}_{k}"
        f = f"{D}/cool_{out}.dat"
        if SMOKE: f = {"ctl": "smoke/data/cool_ctl.dat", "m": "smoke/data/cool_g20_m.dat", "f": "smoke/data/cool_g20_f.dat"}[k or "ctl"]
        gl = f.replace("/cool_", "/glass_").replace(".dat", ".data"); me = f.replace("/cool_", "/melt_").replace(".dat", ".data")
        if not (os.path.exists(f) and os.path.exists(gl)): nmiss += 1; continue
        if coverage(gl, L)[0] > 0: nbad += 1; continue
        t = tgs(np.loadtxt(f, ndmin=2))
        for o in v: v[o].append(t[o])
        if os.path.exists(me): st.append(structure(me, 0))
    if v["pef"]: R[lab] = ({o: np.array(x) for o, x in v.items()}, nbad, nmiss)
    if st: S[lab] = {q: np.array([d[q] for d in st]) for q in st[0]}

say("\n-- structure at T = 1 (melt after 500τ on the crystal; mean ± SD over seeds) --")
say("   arm      brush height 2<z>   overlap (brush mass mixed with film)   film beads in contact /σ²   film 10th-pct z")
for lab, g, k in ARMS:
    if lab not in S: continue
    q = S[lab]; f = lambda x: f"{np.nanmean(x):.3f} ± {np.nanstd(x):.3f}"
    say(f"   {lab:8s} {f(q['hb']):18s} {f(q['ov']):36s} {f(q['nfs']):26s} {f(q['zf10'])}")

for o, name in OBS.items():
    say(f"\n-- Tg by {name}: arm − bulk and arm − control [95 % Welch] (n continuous / dewetted / missing) --")
    for lab, g, k in ARMS:
        if lab not in R: say(f"   {lab:8s} —"); continue
        v, nb, nm = R[lab]; wb = welch(v[o], BULK)
        wc = welch(v[o], R["ctl"][0][o]) if lab != "ctl" and "ctl" in R and len(R["ctl"][0][o]) > 1 and len(v[o]) > 1 else (np.nan,) * 3
        say(f"   {lab:8s} Tg {v[o].mean():.4f}  − bulk {wb[0]:+.4f} [{wb[1]:+.4f}, {wb[2]:+.4f}]  − ctl {wc[0]:+.4f} [{wc[1]:+.4f}, {wc[2]:+.4f}]  ({len(v[o])}/{nb}/{nm})")
say("\n-- brush Tg (mobile arms, brush PE) − bulk --")
for g in G:
    lab = f"g{g}_m"
    if lab in R: b = R[lab][0]["brush"]; b = b[np.isfinite(b)]; w = welch(b, BULK) if len(b) > 1 else (np.nan,) * 3; say(f"   Ng {g:3d}: {b.mean():.4f}  − bulk {w[0]:+.4f} [{w[1]:+.4f}, {w[2]:+.4f}]")

# equilibration drift: brush mean z in the 2nd vs 4th quarter of the WCA run, pooled over seeds
say("\n-- equilibration check: brush <z> (2nd quarter → last quarter of the T = 1 WCA run) --")
for g in G:
    d = []
    for s in SEEDS:
        f = f"{D}/hb_g{g}_s{s}.dat"
        if not os.path.exists(f): continue
        h = np.loadtxt(f, ndmin=2)[:, 1]; n = len(h)
        if n >= 8: d.append((h[n // 4:n // 2].mean(), h[3 * n // 4:].mean()))
    if d: d = np.array(d); say(f"   Ng {g:3d}: {d[:, 0].mean():.3f} → {d[:, 1].mean():.3f} (drift {np.mean(d[:, 1] - d[:, 0]):+.3f}, SD over seeds {d[:, 1].std():.3f}, n {len(d)})")

# ---------------------------------------------------------------- grading
say("\n== Grading (pre-declared, README Phase 47) ==")
def tg(lab, o="pef"): return R[lab][0][o] if lab in R else np.array([])
def ok(x): return "PASS" if x else "FAIL"
if all(f"g{g}_m" in R for g in (10, 100)):
    w = welch(tg("g100_m"), tg("g10_m")); say(f"G1. film Tg rises with graft length (mobile): Ng 100 − Ng 10 lower bound > 0: {w[0]:+.4f} [{w[1]:+.4f}, {w[2]:+.4f}] -> {ok(w[1] > 0)}")
if all(f"g{g}_m" in S for g in G):
    o = [np.nanmean(S[f'g{g}_m']['ov']) for g in G]; say(f"G2. overlap rises monotonically with Ng (mobile): " + " < ".join(f"{x:.3f}" for x in o) + f" -> {ok(all(np.diff(o) > 0))}")
if all(f"g{g}_{k}" in R for g in G for k in 'mf'):
    d = [tg(f'g{g}_f').mean() - tg(f'g{g}_m').mean() for g in G]; say(f"G3. immobility alone does little: frozen − mobile within ±0.015 at every Ng: " + ", ".join(f"Ng {g} {x:+.4f}" for g, x in zip(G, d)) + f" -> {ok(all(abs(x) <= 0.015 for x in d))}")
if all(f"g{g}_{k}" in R for g in G for k in 'mf'):
    d = [(f"Ng {g}{k}", welch(tg(f'g{g}_{k}'), BULK)) for g in G for k in 'mf']; top = max(d, key=lambda z: z[1][1])
    say(f"G4. no arm resolved above bulk (every 95 % lower bound ≤ 0): highest lower bound {top[0]} {top[1][0]:+.4f} [{top[1][1]:+.4f}, {top[1][2]:+.4f}] -> {ok(top[1][1] <= 0)}")
if "ctl" in R:
    p44 = np.array([hinge(c[:, 1], c[:, 6]) for c in (np.loadtxt(f"../phase44-zds/data/cool_h6_s{s}_e0.78_r1e-3.dat", ndmin=2) for s in SEEDS if os.path.exists(f"../phase44-zds/data/cool_h6_s{s}_e0.78_r1e-3.dat"))])
    d = tg("ctl").mean() - p44.mean(); say(f"G5. pipeline: control − Phase 44 h6 ε 0.78 (same sources) within ±0.005: {d:+.4f} -> {ok(abs(d) <= 0.005)}")
if all(f"g{g}_{k}" in R for g in G for k in 'mf'):
    from scipy import stats
    say("\n-- post hoc (not graded): frozen − mobile, paired by seed (same T = 1 melt) [95 % t], by observable --")
    for o in OBS:
        row = []
        for g in G:
            a, b = tg(f'g{g}_f', o), tg(f'g{g}_m', o)
            if len(a) != len(b): row.append(f"Ng {g} n/a"); continue
            d = a - b; h = stats.t.ppf(0.975, len(d) - 1) * d.std(ddof=1) / np.sqrt(len(d))
            row.append(f"Ng {g} {d.mean():+.4f} [{d.mean() - h:+.4f}, {d.mean() + h:+.4f}]")
        say(f"   {o:4s} " + "; ".join(row))
    for o in ("uf", "eff"):
        d = [(f"Ng {g}{k}", welch(tg(f'g{g}_{k}', o), BULK)) for g in G for k in 'mf']; top = max(d, key=lambda z: z[1][1])
        say(f"   G4 recomputed by {o}: highest lower bound {top[0]} {top[1][0]:+.4f} [{top[1][1]:+.4f}, {top[1][2]:+.4f}] -> {'none above bulk' if top[1][1] <= 0 else 'above bulk'}")
open("logs/brush47.out", "w").write("\n".join(LOG) + "\n")

# ---------------------------------------------------------------- figure
fig, ax = plt.subplots(1, 3, figsize=(16, 4.6))
x = np.array(list(G)); cm, cf, cc = "#1f77b4", "#ff7f0e", "#555555"
for o, a, t in (("pef", ax[0], "(a) film-bead PE Tg − bulk"), ("uf", ax[1], "(b) film-internal U_f Tg − bulk")):
    for k, c, nm in (("m", cm, "mobile brush"), ("f", cf, "frozen brush")):
        y = [welch(tg(f'g{g}_{k}', o), BULK) if len(tg(f'g{g}_{k}', o)) > 1 else (np.nan,) * 3 for g in G]
        y = np.array(y); a.errorbar(x * (1.03 if k == "f" else 1), y[:, 0], yerr=[y[:, 0] - y[:, 1], y[:, 2] - y[:, 0]], fmt="o-", color=c, capsize=3, label=nm)
    if len(tg("ctl", o)) > 1:
        w = welch(tg("ctl", o), BULK); a.axhspan(w[1], w[2], color=cc, alpha=0.15); a.axhline(w[0], color=cc, lw=1, label="no brush (h6 on crystal)")
    a.axhline(0, color="k", lw=0.8); a.set_xscale("log"); a.set_xticks(x); a.set_xticklabels([f"{g}\n(σg {G[g]})" for g in G])
    a.set_xlabel("graft length N_g (σg·N_g = 2)"); a.set_ylabel("energy Tg − bulk"); a.set_title(t, fontsize=10, loc="left"); a.legend(fontsize=8)
for k, c, nm in (("m", cm, "mobile"), ("f", cf, "frozen")):
    y = [np.nanmean(S[f'g{g}_{k}']['ov']) if f'g{g}_{k}' in S else np.nan for g in G]; ax[2].plot(x, y, "o-", color=c, label=f"overlap, {nm}")
    y = [np.nanmean(S[f'g{g}_{k}']['nfs']) if f'g{g}_{k}' in S else np.nan for g in G]; ax[2].plot(x, y, "s--", color=c, alpha=0.6, label=f"film beads on crystal /σ², {nm}")
ax[2].set_xscale("log"); ax[2].set_xticks(x); ax[2].set_xticklabels([str(g) for g in G]); ax[2].set_xlabel("graft length N_g")
ax[2].set_title("(c) structure at T = 1", fontsize=10, loc="left"); ax[2].legend(fontsize=8)
plt.tight_layout(); plt.savefig("figures/brush47.png" if not SMOKE else "smoke/brush47.png", dpi=130)
