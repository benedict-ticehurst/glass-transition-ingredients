"""Phase 33: depth-resolved energy Tg by bead-count layers (and tracked beads), free vs rough eps 0.78 films.
Reruns of Phase 28's films (h20 s1-9, h10 s1-12, h6 s7-30), with per-bead window-averaged z and PE per window.

Layers (pre-declared, README):
- In each window, beads are ranked by z. Count depth from a surface = (number of beads beyond it) / A, with A = Lx*Ly
  (i.e. 1 unit = one sigma of material at number density 1; ~1.0-1.15 sigma at film densities). The layers keep a
  fixed bead count by construction, so contraction on cooling can't move beads in or out of a layer en masse.
- Free film: depth from the nearer surface; layers L1 [0,1), L2 [1,2), L3 [2,3), interior >= 3 (both surfaces pooled).
- Rough film: S1 [0,1), S2 [1,2) counted from the substrate side (assigned first); then F1, F2, F3 counted from the
  free surface; interior = the rest. Regions with < 400 beads are dropped (h6 rough has no interior).
- Tracked variant: beads labelled by the same rule in the window nearest T = 0.80 and followed thereafter
  (the hinge uses T <= 0.8 only, so every fitted point is after the labelling).
Energy Tg of each region's PE-per-bead curve: hinge T <= 0.8 + 4 alternative methods (Phases 28-32); bulk = the
16 Phase 29 melts. Usage: python layers.py      (STANDIN=1 python layers.py runs on the smoke data)
"""
import os, gzip, filecmp
import numpy as np
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

os.chdir(os.path.dirname(os.path.abspath(__file__)))
P28, P29 = "../phase28-energy", "../phase29-bulkmelts"
STANDIN = os.environ.get("STANDIN") == "1"
rng = np.random.default_rng(33)
LOG = []
def say(*a):
    s = " ".join(str(x) for x in a); print(s); LOG.append(s)

# ---------------------------------------------------------------- fits (identical to Phases 28-32)
def hinge(T, y, lo=0.25, hi=0.75, tmax=0.8, step=0.001):
    m = T <= tmax; T, y = T[m], y[m]; best = (np.inf, None)
    for Tb in np.arange(lo, hi + 1e-9, step):
        x = T - Tb; A = np.column_stack([np.ones_like(T), x, np.maximum(x, 0)])
        c = np.linalg.lstsq(A, y, rcond=None)[0]; r = ((A @ c - y) ** 2).sum()
        if r < best[0]: best = (r, Tb)
    return best[1]
def twoline(T, y, g, l):
    a = np.polyfit(T[(T >= g[0]) & (T <= g[1])], y[(T >= g[0]) & (T <= g[1])], 1)
    b = np.polyfit(T[(T >= l[0]) & (T <= l[1])], y[(T >= l[0]) & (T <= l[1])], 1)
    return (b[1] - a[1]) / (a[0] - b[0])
METHODS = {"hinge T≤0.8": lambda T, y: hinge(T, y, 0.25, 0.75, 0.8),
           "hinge T≤0.7": lambda T, y: hinge(T, y, 0.25, 0.65, 0.7),
           "hinge T≤0.9": lambda T, y: hinge(T, y, 0.25, 0.80, 0.9),
           "2-line .22-.36/.58-.78": lambda T, y: twoline(T, y, (0.22, 0.36), (0.58, 0.78)),
           "2-line .22-.32/.65-.85": lambda T, y: twoline(T, y, (0.22, 0.32), (0.65, 0.85))}
BASE = "hinge T≤0.8"
TRK_OK = {"hinge T≤0.8", "hinge T≤0.7", "2-line .22-.36/.58-.78"}   # methods using only T <= 0.8 (valid for tracked beads)
def welch(a, b):
    va, vb = a.var(ddof=1) / len(a), b.var(ddof=1) / len(b); se = np.sqrt(va + vb)
    df = (va + vb) ** 2 / (va ** 2 / (len(a) - 1) + vb ** 2 / (len(b) - 1)); hw = stats.t.ppf(0.975, df) * se
    m = a.mean() - b.mean(); return m, m - hw, m + hw
def paired(a, b):
    d = a - b; hw = stats.t.ppf(0.975, len(d) - 1) * d.std(ddof=1) / np.sqrt(len(d)); return d.mean(), d.mean() - hw, d.mean() + hw

# ---------------------------------------------------------------- runs
FREE_R = ["L1", "L2", "L3", "int"]
ROUGH_R = ["F1", "F2", "F3", "int", "S2", "S1"]
SEEDS = {"h20": range(1, 10), "h10": range(1, 13), "h6": range(7, 31)}
def runs(kind, h):
    out = []
    for s in SEEDS[h]:
        if STANDIN:   # the two smoke runs (q = 1e-2), standing in for every seed
            t = "smoke/data/atoms_h6_s7" + ("_e0.78_r1e-2" if kind == "rough" else "")
            out.append((s, t + ".txt", t.replace("atoms_", "cool_") + ".dat")); continue
        t = f"h{h[1:]}_s{s}" + ("_e0.78_r1e-3" if kind == "rough" else "")
        out.append((s, f"data/atoms_{t}.txt.gz", f"data/cool_{t}.dat"))
    return [r for r in out if os.path.exists(r[1]) and os.path.exists(r[2])]

def frames(path):
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as f: L = f.read().split("\n")
    i = 0; out = []
    while i < len(L) and L[i].startswith("ITEM: TIMESTEP"):
        step = int(L[i + 1]); n = int(L[i + 3]); xlo, xhi = map(float, L[i + 5].split()[:2]); ylo, yhi = map(float, L[i + 6].split()[:2])
        a = np.array(" ".join(L[i + 9:i + 9 + n]).split(), float).reshape(n, 4)
        out.append((step, (xhi - xlo) * (yhi - ylo), a)); i += 9 + n
    return out

def labels(z, A, kind):
    """region index per bead for one window (index into FREE_R / ROUGH_R), -1 = none"""
    n = len(z); r = np.empty(n, int); r[np.argsort(z, kind="stable")] = np.arange(n)
    dbot, dtop = (r + 0.5) / A, (n - r - 0.5) / A
    lab = np.full(n, -1)
    if kind == "free":
        d = np.minimum(dbot, dtop); lab = np.where(d < 3, np.floor(d).astype(int), 3)
    else:
        lab = np.where(dtop < 3, np.floor(dtop).astype(int), 3)
        lab = np.where(dbot < 2, np.where(dbot < 1, 5, 4), lab)
    return lab

def process(kind, atoms, cool):
    cache = atoms.replace(".txt.gz", "").replace(".txt", "") + ".layers.npz"
    if os.path.exists(cache) and os.path.getmtime(cache) > os.path.getmtime(atoms):
        z = np.load(cache); return dict(z)
    c = np.loadtxt(cool, ndmin=2); T_of = dict(zip(c[:, 0].astype(int), c[:, 1])); film = dict(zip(c[:, 0].astype(int), c[:, 6 if kind == "rough" else 5]))
    F = frames(atoms); NR = len(ROUGH_R if kind == "rough" else FREE_R)
    T, Y, YT, CNT, FILM, REC = [], [], [], [], [], []
    k80 = int(np.argmin([abs(T_of[s] - 0.80) for s, _, _ in F])); lab80 = None
    for k, (s, A, a) in enumerate(F):
        a = a[np.argsort(a[:, 0])]
        lab = labels(a[:, 2], A, kind)
        if k == k80: lab80 = lab.copy()
        T.append(T_of[s]); FILM.append(film[s]); REC.append(a[:, 3].mean())
        Y.append([a[lab == j, 3].mean() if (lab == j).any() else np.nan for j in range(NR)])
        CNT.append([(lab == j).sum() for j in range(NR)])
    for s, A, a in F:
        a = a[np.argsort(a[:, 0])]
        YT.append([a[lab80 == j, 3].mean() if (lab80 == j).any() else np.nan for j in range(NR)])
    d = dict(T=np.array(T), Y=np.array(Y), YT=np.array(YT), CNT=np.array(CNT), FILM=np.array(FILM), REC=np.array(REC))
    np.savez(cache, **d); return d

DATA = {}
for kind in ("free", "rough"):
    for h in SEEDS:
        DATA[(kind, h)] = [(s, process(kind, a, c)) for s, a, c in runs(kind, h)]

say("Phase 33: depth-resolved energy Tg (bead-count layers; tracked beads labelled at T = 0.80)" + ("   [STAND-IN DATA]" if STANDIN else ""))

# ---------------------------------------------------------------- checks
say("\n-- checks --")
if not STANDIN:
    same = tot = 0; diff = []
    for kind in ("free", "rough"):
        for h in SEEDS:
            for s in SEEDS[h]:
                t = f"{h}_s{s}" + ("_e0.78_r1e-3" if kind == "rough" else "")
                f1, f2 = f"data/cool_{t}.dat", f"{P28}/data/cool_{t}.dat"
                if os.path.exists(f1) and os.path.exists(f2):
                    tot += 1
                    if filecmp.cmp(f1, f2, shallow=False): same += 1
                    else: diff.append(t)
    say(f"   reproducibility: {same}/{tot} cool files identical to Phase 28" + (f" (differ: {', '.join(diff[:6])})" if diff else ""))
    REPRO = (same, tot)
mx = max(np.max(np.abs(d["REC"] - d["FILM"])) for v in DATA.values() for _, d in v) if any(DATA.values()) else np.nan
say(f"   per-bead dump vs film PE column: max |difference| over all windows {mx:.2e}")
for (kind, h), v in DATA.items():
    if not v: continue
    C = v[0][1]["CNT"]; R = ROUGH_R if kind == "rough" else FREE_R
    say(f"   {kind:5s} {h:3s}: {len(v)} runs; beads per region (first run, first/last window): " + ", ".join(f"{R[j]} {C[0, j]}/{C[-1, j]}" for j in range(len(R))))

# ---------------------------------------------------------------- bulk
BULK = [[np.loadtxt(f"{P29}/data/cool_m{m}_v{v}.dat", ndmin=2) for v in (1, 2)] for m in range(1, 17)]
TB = {mn: np.array([np.mean([METHODS[mn](d[:, 1], d[:, 5]) for d in pair]) for pair in BULK]) for mn in METHODS}
say(f"   bulk energy Tg (16 melts, {BASE}): {TB[BASE].mean():.4f} ± {TB[BASE].std(ddof=1)/4:.4f}")

def regions(kind, h):
    v = DATA[(kind, h)]
    if not v: return []
    R = ROUGH_R if kind == "rough" else FREE_R; C = v[0][1]["CNT"]
    return [R[j] for j in range(len(R)) if C[:, j].min() >= 400]
TG = {}
def tg(kind, h, reg, mn=BASE, trk=False):
    key = (kind, h, reg, mn, trk)
    if key not in TG:
        j = (ROUGH_R if kind == "rough" else FREE_R).index(reg)
        TG[key] = np.array([METHODS[mn](d["T"], d["YT" if trk else "Y"][:, j]) for _, d in DATA[(kind, h)]])
    return TG[key]
def seeds(kind, h): return [s for s, _ in DATA[(kind, h)]]

# ---------------------------------------------------------------- region - bulk
say("\n-- energy Tg by region − bulk (Welch 95 %, 5-method sign) | tracked-bead version --")
RB = {}
for kind in ("free", "rough"):
    for h in SEEDS:
        for reg in regions(kind, h):
            a = tg(kind, h, reg); w = welch(a, TB[BASE])
            mv = [tg(kind, h, reg, mn).mean() - TB[mn].mean() for mn in METHODS]
            sg = "all < 0" if max(mv) < 0 else "all > 0" if min(mv) > 0 else "mixed"
            at = tg(kind, h, reg, trk=True); wt = welch(at, TB[BASE])
            RB[(kind, h, reg)] = dict(w=w, sg=sg, wt=wt, n=len(a), sd=a.std(ddof=1))
            say(f"   {kind:5s} {h:3s} {reg:3s}: {w[0]:+.4f} [{w[1]:+.4f}, {w[2]:+.4f}] ({sg}, sd {a.std(ddof=1):.3f}, n {len(a)})"
                f" | tracked {wt[0]:+.4f} [{wt[1]:+.4f}, {wt[2]:+.4f}]")

# ---------------------------------------------------------------- rough vs free, same depth below the free surface
say("\n-- rough − free at the same depth below the free surface (paired by seed: same film, same velocity seed) --")
PAIR = {}
for h in SEEDS:
    sr, sf = seeds("rough", h), seeds("free", h); com = sorted(set(sr) & set(sf))
    if len(com) < 3: continue
    for rr, fr in (("F1", "L1"), ("F2", "L2"), ("F3", "L3")):
        if rr not in regions("rough", h) or fr not in regions("free", h): continue
        a = np.array([tg("rough", h, rr)[sr.index(s)] for s in com]); b = np.array([tg("free", h, fr)[sf.index(s)] for s in com])
        p = paired(a, b)
        mv = []
        for mn in METHODS:
            ar = np.array([tg("rough", h, rr, mn)[sr.index(s)] for s in com]); bf = np.array([tg("free", h, fr, mn)[sf.index(s)] for s in com])
            mv.append((ar - bf).mean())
        sg = "all < 0" if max(mv) < 0 else "all > 0" if min(mv) > 0 else "mixed"
        PAIR[(h, rr)] = dict(p=p, sg=sg, n=len(com))
        say(f"   {h:3s} {rr}−{fr}: {p[0]:+.4f} [{p[1]:+.4f}, {p[2]:+.4f}] ({sg}, n {len(com)})")

# ---------------------------------------------------------------- free surface layer vs thickness
say("\n-- free-film outer layer L1 vs thickness (Welch) --")
THK = {}
for h in ("h6", "h10"):
    if DATA[("free", h)] and DATA[("free", "h20")]:
        w = welch(tg("free", h, "L1"), tg("free", "h20", "L1")); THK[h] = w
        say(f"   free L1 {h} − h20: {w[0]:+.4f} [{w[1]:+.4f}, {w[2]:+.4f}]")

# ---------------------------------------------------------------- tracked vs rank
say("\n-- tracked − rank-layer energy Tg, outer layer (paired, same runs; hinge T ≤ 0.8) --")
TRK = {}
for kind, reg in (("free", "L1"), ("rough", "F1")):
    for h in SEEDS:
        if reg in regions(kind, h):
            p = paired(tg(kind, h, reg, trk=True), tg(kind, h, reg)); TRK[(kind, h)] = p
            say(f"   {kind:5s} {h:3s} {reg}: {p[0]:+.4f} [{p[1]:+.4f}, {p[2]:+.4f}]")

# ---------------------------------------------------------------- figure
fig, ax = plt.subplots(1, 3, figsize=(16, 4.8))
COL = {"h20": "#2a6fb0", "h10": "#7a4fa8", "h6": "#c8641e"}
def depth_mid(kind, reg, h):
    if reg == "int": return ({"h20": 5.75, "h10": 3.6} if kind == "free" else {"h20": 9.0, "h10": 4.75}).get(h, np.nan)
    return {"L1": 0.5, "L2": 1.5, "L3": 2.5, "F1": 0.5, "F2": 1.5, "F3": 2.5}.get(reg, np.nan)
for i, kind in enumerate(("free", "rough")):
    for h in SEEDS:
        regs = [r for r in regions(kind, h) if r not in ("S1", "S2")]
        if not regs: continue
        x = [depth_mid(kind, r, h) + {"h20": -0.08, "h10": 0, "h6": 0.08}[h] for r in regs]
        y = [RB[(kind, h, r)]["w"][0] for r in regs]; e = [[y[k] - RB[(kind, h, r)]["w"][1] for k, r in enumerate(regs)], [RB[(kind, h, r)]["w"][2] - y[k] for k, r in enumerate(regs)]]
        ax[i].errorbar(x, y, yerr=e, fmt="o-", color=COL[h], ms=6, lw=2, capsize=3, label=h)
        if kind == "rough":
            for r, xs in (("S1", -0.6), ("S2", -1.6)):
                if (kind, h, r) in RB:
                    w = RB[(kind, h, r)]["w"]; ax[2].errorbar(xs + {"h20": -0.08, "h10": 0, "h6": 0.08}[h], w[0], yerr=[[w[0] - w[1]], [w[2] - w[0]]], fmt="s", color=COL[h], ms=6, capsize=3)
    ax[i].axhline(0, color="k", lw=0.8); ax[i].set_xlabel("depth below free surface (bead-count units ≈ σ)")
    ax[i].set_ylabel("region energy Tg − bulk"); ax[i].set_title(f"({'ab'[i]}) {kind} films (95 %)"); ax[i].legend(frameon=True)
ax[2].set_title("(c) rough films: substrate layers S1/S2 (95 %)"); ax[2].axhline(0, color="k", lw=0.8)
ax[2].set_xticks([-1.6, -0.6]); ax[2].set_xticklabels(["S2 (1–2 from crystal)", "S1 (0–1 from crystal)"]); ax[2].set_ylabel("region energy Tg − bulk")
lo = min(a.get_ylim()[0] for a in ax[:2]); hi = max(a.get_ylim()[1] for a in ax[:2])
for a in ax[:2]: a.set_ylim(lo, hi)
fig.tight_layout(); os.makedirs("figures", exist_ok=True); fig.savefig("figures/layers.png", dpi=110)

# ---------------------------------------------------------------- grading
say("\n== Grading ==")
def ok(c): return "PASS" if c else "FAIL"
def g(k, f, d=None): return k[f] if k is not None else d
if not STANDIN:
    say(f"1. reproducibility: {REPRO[0]}/{REPRO[1]} cool files identical to Phase 28 (need 90/90) -> {ok(REPRO == (90, 90))}")
outer = [(k, RB[k]) for k in RB if k[2] in ("L1", "F1")]
c2 = len(outer) == 6 and all(v["w"][0] <= -0.05 and v["w"][2] < 0 for _, v in outer)
say("2. outer layer (L1/F1) − bulk ≤ −0.05 with 95 % upper bound < 0, all 6 sets: " + "; ".join(f"{k[0]} {k[1]} {v['w'][0]:+.3f}" for k, v in outer) + f" -> {ok(c2)}")
i20 = [RB.get((k, "h20", "int")) for k in ("free", "rough")]
c3 = all(v is not None and abs(v["w"][0]) <= 0.01 and v["w"][1] <= 0 <= v["w"][2] for v in i20)
say("3. h20 interiors at bulk (|Δ| ≤ 0.01, CI ∋ 0): " + "; ".join(f"{k} {v['w'][0]:+.4f} [{v['w'][1]:+.4f}, {v['w'][2]:+.4f}]" for k, v in zip(("free", "rough"), i20) if v) + f" -> {ok(c3)}")
loc = [(k, v) for k, v in PAIR.items() if k[0] in ("h20", "h10")]
nx = sum(not (v["p"][1] <= 0 <= v["p"][2]) for _, v in loc)
c4 = len(loc) == 6 and all(abs(v["p"][0]) <= 0.015 for _, v in loc) and nx <= 1
say(f"4. locality at h20/h10 (rough − free, F1–F3, all |Δ| ≤ 0.015 and ≤ 1 of 6 CIs excluding 0): " + "; ".join(f"{k[0]} {k[1]} {v['p'][0]:+.3f}" for k, v in loc) + f"; {nx} exclude 0 -> {ok(c4)}")
p5 = PAIR.get(("h6", "F1"))
c5 = p5 is not None and p5["p"][1] > 0 and p5["p"][0] <= 0.03
say(f"5. 5σ: substrate lifts the free-surface layer (rough F1 − free L1 in (0, +0.03], lower bound > 0): " + (f"{p5['p'][0]:+.4f} [{p5['p'][1]:+.4f}, {p5['p'][2]:+.4f}]" if p5 else "n/a") + f" -> {ok(c5)}")
c6 = "h6" in THK and abs(THK["h6"][0]) <= 0.015 and THK["h6"][1] <= 0 <= THK["h6"][2]
say(f"6. free surface layer independent of thickness (free L1 h6 − h20, |Δ| ≤ 0.015, CI ∋ 0): " + (f"{THK['h6'][0]:+.4f} [{THK['h6'][1]:+.4f}, {THK['h6'][2]:+.4f}]" if "h6" in THK else "n/a") + f" -> {ok(c6)}")
c7 = len(TRK) == 6 and all(abs(p[0]) <= 0.02 for p in TRK.values())
say(f"7. tracked beads agree with rank layers (outer layer, |mean diff| ≤ 0.02, all 6 sets): " + "; ".join(f"{k[0]} {k[1]} {p[0]:+.3f}" for k, p in TRK.items()) + f" -> {ok(c7)}")
open("logs/layers_analysis.out" if not STANDIN else "logs/layers_standin.out", "w").write("\n".join(LOG) + "\n")
