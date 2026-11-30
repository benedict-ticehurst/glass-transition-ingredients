"""Phase 40 (Track B): films thinner than 4σ. Does a supported film stay at bulk Tg below 4σ, or does the free surface win?
New runs (30 × 30σ² box, N = 50, q = 1e-3, Phase 28 inputs unchanged):
  h3 films (2300 beads, new builds, seeds 1-24) and Phase 26's equilibrated h4 films (3050 beads, seeds 1-24) cooled on
  the rough crystal at ε_ps 1.3; seeds 1-8 of each also cooled free-standing as a rupture check only (the smoke test
  showed free films this thin rupture at T = 1, so no free Tg is fitted).
Existing arms used for comparison: h6 ε 1.3 (Phase 31, seeds 1-30), h6 free (Phase 28, seeds 7-30),
  h4 ε 0.78 (Phase 27, seeds 1-48, continuity-guarded); bulk = Phase 29's 16 melts (melt means).
Observables: total PE per polymer bead (primary, "energy"), poly-poly pair energy ("pair E"), thickness (reported only).
Tg: baseline hinge T <= 0.8 (grid 0.25-0.75) per run + 4 alternative methods + pooled curves (Phase 28-38 code,
exec'd from ../phase32-box/box.py). A per-run hinge at <= 0.255 is censored (pre-declared): it is reported as a bound and
the arm statistic is the median with the censored fraction.
Continuity guard (Phase 26 rule): a glass with any empty 5×5σ² cell (< 25 % of the mean count) is dewetted and excluded.
Adsorption gain at 3.8σ: ε 1.3 − ε 0.78 paired by seed (same Phase 26 film and velocity seed), continuous pairs only.
Usage: python thin40.py      (SMOKE=1: smoke/data, fast-cooled smoke runs, mechanics only)
"""
import os
import numpy as np
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

os.chdir(os.path.dirname(os.path.abspath(__file__)))
SMOKE = os.environ.get("SMOKE") == "1"
src = open("../phase32-box/box.py").read()
ns = {"np": np, "stats": stats, "rng": np.random.default_rng(40), "NBOOT": 1000, "os": os}
exec(src[src.index("TC = np.round"):src.index("# ---------------------------------------------------------------- data")], ns)
hinge, METHODS, BASE, curve, hinge_pooled, welch, coverage, pci = (ns[k] for k in ("hinge", "METHODS", "BASE", "curve", "hinge_pooled", "welch", "coverage", "pci"))
rng = np.random.default_rng(40)
P26, P27, P28, P29, P31 = "../phase26-thinner", "../phase27-ragged", "../phase28-energy", "../phase29-bulkmelts", "../phase31-strong"
LOG = []
def say(*a):
    s = " ".join(str(x) for x in a); print(s); LOG.append(s)
COL = {"rough": {"X": 2, "E": 6, "P": 7}, "free": {"X": 2, "E": 5, "P": 6}, "bulk": {"X": 2, "E": 5, "P": 6}}
OBN = {"X": "thickness", "E": "energy", "P": "pair E"}
CENS = 0.255
DD = "smoke/data" if SMOKE else "data"
NEW = range(101, 103) if SMOKE else range(1, 25)
RATE = "1e-2" if SMOKE else "1e-3"
def g(f): return f.replace("/cool_", "/glass_").replace(".dat", ".data")
SETS = {  # (h, substrate) -> (files, kind)
    (3, "free"): ([f"{DD}/cool_h3_s{s}.dat" for s in (NEW if SMOKE else range(1, 9))], "free"),
    (3, "e1.3"): ([f"{DD}/cool_h3_s{s}_e1.3_r{RATE}.dat" for s in NEW], "rough"),
    (4, "free"): ([f"{DD}/cool_h4_s{s}.dat" for s in ([48] if SMOKE else range(1, 9))], "free"),
    (4, "e1.3"): ([f"{DD}/cool_h4_s{s}_e1.3_r{RATE}.dat" for s in ([48] if SMOKE else NEW)], "rough"),
    (4, "e0.78"): ([f"{P27}/data/cool_h4_s{s}_e0.78_r1e-3.dat" for s in range(1, 49)], "rough"),
    (6, "free"): ([f"{P28}/data/cool_h6_s{s}.dat" for s in range(7, 31)], "free"),
    (6, "e1.3"): ([f"{P31}/data/cool_h6_s{s}_e1.3_r1e-3.dat" for s in range(1, 31)], "rough"),
}
D, DEW, HE = {}, {}, {}
for key, (fs, kind) in SETS.items():
    ok, bad, miss = [], [], 0
    for f in fs:
        if not (os.path.exists(f) and os.path.exists(g(f))): miss += 1; continue
        n0, cv = coverage(g(f), 30)
        (bad if n0 > 0 else ok).append((f, n0, cv))
    D[key] = [np.loadtxt(f, ndmin=2) for f, _, _ in ok]; DEW[key] = (len(ok), bad, miss, len(fs))
    if D[key]: HE[key] = np.mean([np.interp(0.44, np.sort(d[:, 1]), d[np.argsort(d[:, 1]), 2]) for d in D[key]])
BULK = [[np.loadtxt(f"{P29}/data/cool_m{m}_v{v}.dat", ndmin=2) for v in (1, 2)] for m in range(1, 17)]
KEYS = [k for k in SETS if len(D[k]) >= 2 and not (k[0] < 6 and k[1] == "free")]   # thin free films: rupture check only

say("Phase 40: films thinner than 4σ on rough ε 1.3 (energy Tg)" + ("   [SMOKE: fast cooling, mechanics only]" if SMOKE else ""))
say("\n-- continuity guard (5×5σ² cells, < 25 % of mean count) and h_eff at T = 0.44 --")
for key in SETS:
    n, bad, miss, tot = DEW[key]
    say(f"   h{key[0]} {key[1]:6s}: {n}/{tot} continuous, {len(bad)} dewetted" + (f", {miss} missing" if miss else "")
        + (f", h_eff {HE[key]:.2f}σ" if key in HE else "")
        + (" (" + ", ".join(f"{os.path.basename(f).split('_e')[0].replace('cool_', '').replace('.dat', '')} empty {n0} cv {cv:.2f}" for f, n0, cv in bad) + ")" if bad else ""))

TGC = {}
def T_(key, ob, mn=BASE):
    if (key, ob, mn) not in TGC:
        if key == "bulk": v = [np.mean([METHODS[mn](d[:, 1], d[:, COL["bulk"][ob]]) for d in pair]) for pair in BULK]
        else: c = COL[SETS[key][1]][ob]; v = [METHODS[mn](d[:, 1], d[:, c]) for d in D[key]]
        TGC[(key, ob, mn)] = np.array(v)
    return TGC[(key, ob, mn)]
POOL = {}
def pooled(key, ob):
    if (key, ob) not in POOL:
        if key == "bulk": C = np.array([np.mean([curve(d, COL["bulk"][ob], ob) for d in pair], 0) for pair in BULK])
        else: C = np.array([curve(d, COL[SETS[key][1]][ob], ob) for d in D[key]])
        POOL[(key, ob)] = (hinge_pooled(C.mean(0)[None])[0], hinge_pooled(C[rng.integers(0, len(C), (1000, len(C)))].mean(1)))
    return POOL[(key, ob)]

say("\n-- film Tg − bulk: per run Welch [95 %] (sd, censored ≤ 0.255) | median | pooled [95 %] | 5 methods --")
RES = {}
for ob in ("E", "P", "X"):
    b = T_("bulk", ob); pb = pooled("bulk", ob)
    say(f"   {OBN[ob]}: bulk {b.mean():.4f} (pooled {pb[0]:.3f})")
    for key in KEYS:
        if D[key][0].shape[1] <= COL[SETS[key][1]][ob]: continue   # Phase 27 files have no pair-energy column
        a = T_(key, ob); w = welch(a, b); nc = int((a <= CENS).sum()); p = pooled(key, ob); lo, hi = pci(p[1] - pb[1])
        mv = [T_(key, ob, mn).mean() - T_("bulk", ob, mn).mean() for mn in METHODS]
        sg = "all < 0" if max(mv) < 0 else "all > 0" if min(mv) > 0 else "mixed"
        RES[(key, ob)] = dict(w=w, med=np.median(a) - b.mean(), nc=nc, n=len(a), pool=(p[0] - pb[0], lo, hi), sg=sg, sd=a.std(ddof=1))
        say(f"      h{key[0]} {key[1]:6s} {w[0]:+.4f} [{w[1]:+.4f}, {w[2]:+.4f}] (sd {a.std(ddof=1):.3f}, cens {nc}/{len(a)}) | median {RES[(key, ob)]['med']:+.4f}"
            f" | pooled {p[0] - pb[0]:+.4f} [{lo:+.4f}, {hi:+.4f}] | {' '.join(f'{m:+.3f}' for m in mv)} -> {sg}")

say("\n-- thinning on ε 1.3 and the adsorption gain at 3.8σ --")
EXTRA = {}
for h in (3, 4):
    if (h, "e1.3") in KEYS and (6, "e1.3") in KEYS:
        for ob in ("E", "P"):
            w = welch(T_((h, "e1.3"), ob), T_((6, "e1.3"), ob)); EXTRA[(h, ob)] = w
            say(f"   {OBN[ob]:7s} ε 1.3 h{h} − h6: {w[0]:+.4f} [{w[1]:+.4f}, {w[2]:+.4f}]")
if (4, "e1.3") in KEYS and (4, "e0.78") in KEYS:
    ok = {k: {os.path.basename(f).split("_e")[0].replace("cool_", ""): d for f, d in zip([f for f in SETS[k][0] if os.path.exists(f) and os.path.exists(g(f)) and coverage(g(f), 30)[0] == 0], D[k])} for k in [(4, "e1.3"), (4, "e0.78")]}
    common = sorted(set(ok[(4, "e1.3")]) & set(ok[(4, "e0.78")]), key=lambda t: int(t.split("_s")[1]))
    for ob in ("E", "P"):
        if any(ok[(4, "e0.78")][t].shape[1] <= COL["rough"][ob] for t in common): continue
        d = np.array([hinge(ok[(4, "e1.3")][t][:, 1], ok[(4, "e1.3")][t][:, COL["rough"][ob]]) - hinge(ok[(4, "e0.78")][t][:, 1], ok[(4, "e0.78")][t][:, COL["rough"][ob]]) for t in common])
        if len(d) > 1:
            hw = stats.t.ppf(0.975, len(d) - 1) * d.std(ddof=1) / np.sqrt(len(d)); EXTRA[("gain", ob)] = (d.mean(), d.mean() - hw, d.mean() + hw, len(d), (d > 0).sum())
            say(f"   {OBN[ob]:7s} h4 ε 1.3 − ε 0.78, paired (n {len(d)}): {d.mean():+.4f} [{d.mean() - hw:+.4f}, {d.mean() + hw:+.4f}], {(d > 0).sum()}/{len(d)} +   (Phase 31 at h6: energy +0.035, pair E +0.023)")

if not SMOKE:
    say("\n== Grading (pre-declared, README Phase 40) ==")
    nb = {k: len(DEW[k][1]) + DEW[k][2] for k in [(3, "e1.3"), (4, "e1.3")]}
    say(f"P1. supported films stay continuous on ε 1.3 (≤ 2 of 24 excluded per thickness): " + ", ".join(f"h{k[0]} {v}" for k, v in nb.items()) + f" -> {'PASS' if max(nb.values()) <= 2 else 'FAIL'}")
    rup = {h: len(DEW[(h, "free")][1]) for h in (3, 4)}
    say(f"P2. free-standing films this thin rupture: h3 {rup[3]}/8, h4 {rup[4]}/8 fail the guard (≥ 7/8 each) -> {'PASS' if min(rup.values()) >= 7 else 'FAIL'}")
    def r(k, ob="E"): return RES.get((k, ob))
    if r((4, "e1.3")):
        w = r((4, "e1.3"))["w"]; say(f"P3. ε 1.3 holds a 3.8σ film at bulk: energy − bulk {w[0]:+.4f} [{w[1]:+.4f}, {w[2]:+.4f}] (|.| ≤ 0.015) -> {'PASS' if abs(w[0]) <= 0.015 else 'FAIL'}")
    if r((3, "e1.3")):
        w = r((3, "e1.3"))["w"]; say(f"P4. at 3σ the free surface wins: ε 1.3 energy − bulk {w[0]:+.4f} [{w[1]:+.4f}, {w[2]:+.4f}] (≤ −0.015, upper CI < 0) -> {'PASS' if w[0] <= -0.015 and w[2] < 0 else 'FAIL'}")
    if (3, "E") in EXTRA:
        w = EXTRA[(3, "E")]; say(f"P5. Tg falls with thinning on ε 1.3: energy h3 − h6 {w[0]:+.4f} [{w[1]:+.4f}, {w[2]:+.4f}] (≤ −0.010, upper CI < 0) -> {'PASS' if w[0] <= -0.010 and w[2] < 0 else 'FAIL'}")
    if ("gain", "E") in EXTRA:
        G = EXTRA[("gain", "E")]; say(f"P6. adsorption gain at 3.8σ at least the 5σ one: energy ε 1.3 − ε 0.78 {G[0]:+.4f} [{G[1]:+.4f}, {G[2]:+.4f}] (≥ +0.035) -> {'PASS' if G[0] >= 0.035 else 'FAIL'}")
    if r((3, "e1.3"), "P") and r((4, "e1.3"), "P"):
        ok7 = all(r((h, "e1.3"), "P")["w"][2] < 0 for h in (3, 4))
        say(f"P7. pair energy (substrate term removed) below bulk on ε 1.3: h4 {r((4, 'e1.3'), 'P')['w'][0]:+.4f} [.., {r((4, 'e1.3'), 'P')['w'][2]:+.4f}], "
            f"h3 {r((3, 'e1.3'), 'P')['w'][0]:+.4f} [.., {r((3, 'e1.3'), 'P')['w'][2]:+.4f}] (upper CI < 0) -> {'PASS' if ok7 else 'FAIL'}")

# ---------------------------------------------------------------- figure
fig, ax = plt.subplots(1, 3, figsize=(15, 4.4))
cs = {"free": "#c4622d", "e1.3": "#2a6fb0", "e0.78": "#7f9bbf"}
for i, ob in enumerate(("E", "P")):
    a = ax[i]
    for sub in ("free", "e1.3", "e0.78"):
        pts = [(HE[(h, sub)], RES[((h, sub), ob)]) for h in (3, 4, 6) if ((h, sub), ob) in RES]
        if not pts: continue
        x = np.array([p[0] for p in pts]); y = np.array([p[1]["w"][0] for p in pts])
        e = np.array([[p[1]["w"][0] - p[1]["w"][1], p[1]["w"][2] - p[1]["w"][0]] for p in pts]).T
        a.errorbar(x, y, yerr=e, fmt="o-" if sub != "e0.78" else "s", color=cs[sub], mfc=cs[sub] if sub == "e1.3" else "white", capsize=3, label={"free": "free-standing", "e1.3": "rough ε 1.3", "e0.78": "rough ε 0.78"}[sub])
    a.axhline(0, color="k", lw=0.8); a.set_xlabel("film thickness h_eff at T = 0.44 (σ)"); a.set_ylabel(f"film Tg − bulk Tg ({OBN[ob]})")
    a.set_title(f"({'ab'[i]}) {OBN[ob]} Tg vs thickness (per-run mean, 95 %)", loc="left", fontsize=9); a.legend(fontsize=7, frameon=False)
a = ax[2]
bE = T_("bulk", "E").mean()
for j, key in enumerate([(3, "e1.3"), (4, "e1.3"), (6, "e1.3"), (4, "e0.78")]):
    if key in KEYS:
        y = T_(key, "E") - bE; a.plot(np.full(len(y), j) + rng.uniform(-0.15, 0.15, len(y)), y, "o", ms=3, color=cs[key[1]], alpha=0.6)
        a.errorbar(j + 0.25, y.mean(), yerr=stats.t.ppf(0.975, len(y) - 1) * y.std(ddof=1) / np.sqrt(len(y)), fmt="_", color="k", ms=12, capsize=3)
a.axhline(0, color="k", lw=0.8); a.set_xticks(range(4), ["h3 ε1.3", "h4 ε1.3", "h6 ε1.3", "h4 ε0.78"]); a.set_ylabel("energy Tg − bulk, per run")
a.set_title("(c) per-run energy Tg (continuous films)", loc="left", fontsize=9)
fig.tight_layout(); fig.savefig("smoke/thin40_smoke.png" if SMOKE else "figures/thin40.png", dpi=120)
open("smoke/thin40_smoke.out" if SMOKE else "logs/thin40.out", "w").write("\n".join(LOG) + "\n")
