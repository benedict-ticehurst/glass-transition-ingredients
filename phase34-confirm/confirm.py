"""Phase 34: confirmation, on fresh films, of Phase 33's post hoc layer results. Statistics pre-declared (README).
Films: h20 seeds 101-112 (new), h6 seeds 1-6 + 31-48 (not used in Phase 33); rough eps 0.78 and free, paired by seed.
Layers by bead count (Phase 33 definition): depth = beads beyond / (Lx*Ly). Free: L1-L3 from the nearer surface,
interior >= 3. Rough: S1, S2 from the crystal (assigned first), F1-F3 from the free surface, interior = rest, and
NEW "mid" = rough beads 3 to N/(2A) below the free surface (outside S1-S2): the same depth range as the free interior.
Energy Tg per region from the POOLED curve (mean over runs): hinge T <= 0.8, grid 0.30-0.70 step 0.001; 95 % bootstrap
over runs (and over the 16 Phase 29 melts for bulk), 1000 resamples; rough - free paired by seed.
Slope step = slope(0.55-0.75) - slope(0.22-0.32) of the pooled curve, relative to bulk's.
Usage: python confirm.py      STANDIN=1 python confirm.py   (runs on Phase 33's data: should reproduce posthoc_pooled.py)
"""
import os, gzip
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

os.chdir(os.path.dirname(os.path.abspath(__file__)))
STANDIN = os.environ.get("STANDIN") == "1"
DD = "../phase33-layers/data" if STANDIN else "data"
SEEDS = {"h20": list(range(1, 10)), "h6": list(range(7, 31))} if STANDIN else {"h20": list(range(101, 113)), "h6": list(range(1, 7)) + list(range(31, 49))}
rng = np.random.default_rng(34); NB = 1000
LOG = []
def say(*a):
    s = " ".join(str(x) for x in a); print(s); LOG.append(s)

FREE_R = ["L1", "L2", "L3", "int"]; ROUGH_R = ["F1", "F2", "F3", "int", "S2", "S1", "mid"]

# ---------------------------------------------------------------- per-bead dumps -> region PE curves (cached)
def frames(path):
    with gzip.open(path, "rt") as f: L = f.read().split("\n")
    i = 0; out = []
    while i < len(L) and L[i].startswith("ITEM: TIMESTEP"):
        step = int(L[i + 1]); n = int(L[i + 3]); xlo, xhi = map(float, L[i + 5].split()[:2]); ylo, yhi = map(float, L[i + 6].split()[:2])
        a = np.array(" ".join(L[i + 9:i + 9 + n]).split(), float).reshape(n, 4)
        out.append((step, (xhi - xlo) * (yhi - ylo), a)); i += 9 + n
    return out
def masks(z, A, kind):
    n = len(z); r = np.empty(n, int); r[np.argsort(z, kind="stable")] = np.arange(n)
    dbot, dtop = (r + 0.5) / A, (n - r - 0.5) / A
    if kind == "free":
        d = np.minimum(dbot, dtop); return [(d >= k) & (d < k + 1) for k in range(3)] + [d >= 3]
    S = dbot < 2; F = [(~S) & (dtop >= k) & (dtop < k + 1) for k in range(3)]
    inner = (~S) & (dtop >= 3)
    return F + [inner, (dbot >= 1) & (dbot < 2), dbot < 1, inner & (dtop < n / (2 * A))]
def process(kind, h, s):
    t = f"{h}_s{s}" + ("_e0.78_r1e-3" if kind == "rough" else "")
    atoms, cool, cache = f"{DD}/atoms_{t}.txt.gz", f"{DD}/cool_{t}.dat", f"cache/{'standin_' if STANDIN else ''}{t}.npz"
    if not (os.path.exists(atoms) and os.path.exists(cool)): return None
    if os.path.exists(cache) and os.path.getmtime(cache) > os.path.getmtime(atoms): return dict(np.load(cache))
    c = np.loadtxt(cool, ndmin=2); T_of = dict(zip(c[:, 0].astype(int), c[:, 1])); film = dict(zip(c[:, 0].astype(int), c[:, 6 if kind == "rough" else 5]))
    T, Y, CNT, ERR = [], [], [], []
    for st, A, a in frames(atoms):
        a = a[np.argsort(a[:, 0])]; M = masks(a[:, 2], A, kind)
        T.append(T_of[st]); ERR.append(abs(a[:, 3].mean() - film[st]))
        Y.append([a[m, 3].mean() if m.any() else np.nan for m in M]); CNT.append([m.sum() for m in M])
    d = dict(T=np.array(T), Y=np.array(Y), CNT=np.array(CNT), ERR=np.array(ERR)); np.savez(cache, **d); return d

TC = np.round(np.arange(0.21, 0.80, 0.01), 3); GRID = np.round(np.arange(0.30, 0.7001, 0.001), 3)
m8 = TC <= 0.8 + 1e-9
_P = []
for Tb in GRID:
    x = TC - Tb; A_ = np.column_stack([np.ones_like(TC), x, np.maximum(x, 0)]); _P.append(A_ @ np.linalg.pinv(A_))
_P = np.array(_P)
def hp(Y):
    Y = np.atleast_2d(Y); R = Y[None] - np.einsum("bij,nj->bni", _P, Y); return GRID[np.argmin((R ** 2).sum(-1), axis=0)]
def interp(T, y): o = np.argsort(T); return np.interp(TC, T[o], y[o])
def step(m):
    hi = np.polyfit(TC[(TC >= 0.55) & (TC <= 0.75)], m[(TC >= 0.55) & (TC <= 0.75)], 1)[0]
    lo = np.polyfit(TC[(TC >= 0.22) & (TC <= 0.32)], m[(TC >= 0.22) & (TC <= 0.32)], 1)[0]; return hi - lo
pci = lambda a: np.percentile(a, [2.5, 97.5])

say("Phase 34: confirmation of the Phase 33 layer profile on fresh films" + ("   [STAND-IN: Phase 33 data]" if STANDIN else ""))
B = np.array([np.mean([interp(*np.loadtxt(f"../phase29-bulkmelts/data/cool_m{m}_v{v}.dat", ndmin=2)[:, [1, 5]].T) for v in (1, 2)], 0) for m in range(1, 17)])
TB0 = hp(B.mean(0))[0]; TBb = hp(B[rng.integers(0, 16, (NB, 16))].mean(1)); SB = step(B.mean(0))
say(f"bulk pooled energy Tg {TB0:.3f}; slope step {SB:.2f}")

C, CN = {}, {}
for kind in ("free", "rough"):
    for h in SEEDS:
        R = ROUGH_R if kind == "rough" else FREE_R
        runs = {s: process(kind, h, s) for s in SEEDS[h]}; runs = {s: d for s, d in runs.items() if d is not None}
        if not runs: continue
        mx = max(d["ERR"].max() for d in runs.values())
        say(f"   {kind:5s} {h:3s}: {len(runs)} runs; bead-mean vs film PE max |diff| {mx:.1e}; beads " +
            ", ".join(f"{R[j]} {list(runs.values())[0]['CNT'][-1, j]}" for j in range(len(R))))
        for j, r in enumerate(R):
            if list(runs.values())[0]["CNT"][:, j].min() < 400: continue
            C[(kind, h, r)] = {s: interp(d["T"], d["Y"][:, j]) for s, d in runs.items()}

say("\n-- region − bulk, pooled curve [95 % bootstrap] | slope step / bulk --")
RB = {}
for key, cur in C.items():
    ss = sorted(cur); M = np.array([cur[s] for s in ss]); idx = rng.integers(0, len(ss), (NB, len(ss)))
    v = hp(M.mean(0))[0] - TB0; bs = hp(M[idx].mean(1)) - TBb; st = step(M.mean(0)) / SB
    RB[key] = (v, *pci(bs), st, len(ss))
    say(f"   {key[0]:5s} {key[1]:3s} {key[2]:3s}: {v:+.3f} [{pci(bs)[0]:+.3f}, {pci(bs)[1]:+.3f}] | step {st:.2f} (n {len(ss)})")

def pdiff(k1, k2):
    a, b = C[k1], C[k2]; com = sorted(set(a) & set(b)); A1 = np.array([a[s] for s in com]); B1 = np.array([b[s] for s in com])
    idx = rng.integers(0, len(com), (NB, len(com)))
    v = hp(A1.mean(0))[0] - hp(B1.mean(0))[0]; bs = hp(A1[idx].mean(1)) - hp(B1[idx].mean(1)); return (v, *pci(bs), len(com))
say("\n-- rough − free, paired by seed --")
PD = {}
for h in SEEDS:
    for rr, fr in (("F2", "L2"), ("F3", "L3"), ("mid", "int")):
        if ("rough", h, rr) in C and ("free", h, fr) in C:
            PD[(h, rr)] = pdiff(("rough", h, rr), ("free", h, fr))
            v = PD[(h, rr)]; say(f"   {h:3s} {rr}−{fr}: {v[0]:+.3f} [{v[1]:+.3f}, {v[2]:+.3f}] (n {v[3]})")

# ---------------------------------------------------------------- figure
COL = {"h20": "#2a6fb0", "h6": "#c8641e"}; OFF = {"h20": -0.06, "h6": 0.06}
fig, ax = plt.subplots(1, 3, figsize=(16, 4.8), gridspec_kw={"width_ratios": [1, 1, 0.8]})
X = {"L2": 1.5, "L3": 2.5, "int": 4.0, "F2": 1.5, "F3": 2.5, "mid": 4.0}
for i, kind in enumerate(("free", "rough")):
    for h in SEEDS:
        regs = [r for r in ((["L2", "L3", "int"]) if kind == "free" else ["F2", "F3", "mid"]) if (kind, h, r) in RB]
        if not regs: continue
        v = [RB[(kind, h, r)] for r in regs]
        ax[i].errorbar([X[r] + OFF[h] for r in regs], [a[0] for a in v], yerr=[[a[0] - a[1] for a in v], [a[2] - a[0] for a in v]], fmt="o-", color=COL[h], lw=2, ms=6, capsize=3, label=h)
        if kind == "rough" and ("rough", h, "int") in RB:
            a = RB[("rough", h, "int")]; ax[i].errorbar([5.0 + OFF[h]], [a[0]], yerr=[[a[0] - a[1]], [a[2] - a[0]]], fmt="D", mfc="white", color=COL[h], capsize=3)
    ax[i].axhline(0, color="k", lw=0.8); ax[i].axvspan(0, 1, color="0.9"); ax[i].text(0.5, 0.05, "outer 1σ:\nno fit\n(see step)", ha="center", fontsize=8)
    ax[i].set_xticks([0.5, 1.5, 2.5, 4.0] + ([5.0] if kind == "rough" else []))
    ax[i].set_xticklabels(["0–1", "1–2", "2–3", "3–N/2A" if kind == "rough" else "interior"] + (["all inner"] if kind == "rough" else []))
    ax[i].set_xlim(0, 5.6 if kind == "rough" else 4.6); ax[i].set_ylim(-0.13, 0.09)
    ax[i].set_xlabel("depth below the free surface (bead-count units ≈ σ)"); ax[i].set_ylabel("layer energy Tg − bulk (pooled, 95 %)")
    ax[i].set_title(f"({'ab'[i]}) {kind} films, fresh seeds"); ax[i].legend()
for h in SEEDS:
    for k, r in enumerate(("S2", "S1")):
        if ("rough", h, r) in RB:
            a = RB[("rough", h, r)]; ax[2].errorbar(k + OFF[h] * 2, a[0], yerr=[[a[0] - a[1]], [a[2] - a[0]]], fmt="s", color=COL[h], ms=6, capsize=3, label=h if k == 0 else None)
ax[2].axhline(0, color="k", lw=0.8); ax[2].set_xticks([0, 1]); ax[2].set_xticklabels(["S2 (1–2 from crystal)", "S1 (0–1 from crystal)"]); ax[2].set_xlim(-0.5, 1.5); ax[2].set_ylim(-0.13, 0.09)
ax[2].set_title("(c) rough films: next to the crystal"); ax[2].set_ylabel("layer energy Tg − bulk (pooled, 95 %)"); ax[2].legend()
fig.tight_layout(); os.makedirs("figures", exist_ok=True); fig.savefig("figures/confirm" + ("_standin" if STANDIN else "") + ".png", dpi=110)

# ---------------------------------------------------------------- grading
say("\n== Grading ==")
ok = lambda c: "PASS" if c else "FAIL"
g1 = [(k, RB.get(k)) for k in [(kd, h, r) for h in ("h20", "h6") for kd, rs in (("free", ("L2", "L3")), ("rough", ("F2", "F3"))) for r in rs]]
c1 = all(v is not None and v[2] < 0 and -0.12 <= v[0] <= -0.02 for _, v in g1)
say("1. free-surface gradient: 1–3σ layers, upper bound < 0 and value in [−0.12, −0.02], all 8: " + "; ".join(f"{k[0]} {k[1]} {k[2]} {v[0]:+.3f}" for k, v in g1 if v) + f" -> {ok(c1)}")
g2 = [(k, RB.get(k)) for k in (("free", "h20", "L1"), ("free", "h6", "L1"), ("rough", "h20", "F1"), ("rough", "h6", "F1"))]
c2 = all(v is not None and v[3] <= 0.4 for _, v in g2)
say("2. outer 1σ has no kink: slope step ≤ 0.4 × bulk in all 4: " + "; ".join(f"{k[0]} {k[1]} {v[3]:.2f}" for k, v in g2 if v) + f" -> {ok(c2)}")
v = RB.get(("rough", "h20", "int")); c3 = v is not None and abs(v[0]) <= 0.01 and v[1] <= 0 <= v[2]
say(f"3. rough h20 interior at bulk (|Δ| ≤ 0.01, CI ∋ 0): " + (f"{v[0]:+.3f} [{v[1]:+.3f}, {v[2]:+.3f}]" if v else "n/a") + f" -> {ok(c3)}")
v = RB.get(("free", "h20", "int")); c4 = v is not None and v[2] < 0 and -0.025 <= v[0] <= -0.003
say(f"4. free h20 interior below bulk (upper < 0, value in [−0.025, −0.003]): " + (f"{v[0]:+.3f} [{v[1]:+.3f}, {v[2]:+.3f}]" if v else "n/a") + f" -> {ok(c4)}")
s1 = [RB.get(("rough", h, "S1")) for h in ("h20", "h6")]; c5 = all(v is not None and v[1] > 0 and 0.01 <= v[0] <= 0.05 for v in s1)
say(f"5. adsorbed layer S1 above bulk (lower > 0, value in [+0.01, +0.05], h20 and h6): " + "; ".join(f"{v[0]:+.3f} [{v[1]:+.3f}, {v[2]:+.3f}]" for v in s1 if v) + f" -> {ok(c5)}")
l = [PD.get(("h20", r)) for r in ("F2", "F3")]; c6 = all(v is not None and v[1] <= 0 <= v[2] and abs(v[0]) <= 0.03 for v in l)
say(f"6. locality at 17σ (rough − free at 1–2σ and 2–3σ: CI ∋ 0, |Δ| ≤ 0.03): " + "; ".join(f"{v[0]:+.3f} [{v[1]:+.3f}, {v[2]:+.3f}]" for v in l if v) + f" -> {ok(c6)}")
l = [PD.get(("h6", r)) for r in ("F2", "F3")]; c7 = all(v is not None and v[1] > 0 for v in l)
say(f"7. at 5σ the crystal side beats a second free surface (rough − free at 1–2σ and 2–3σ, lower > 0): " + "; ".join(f"{v[0]:+.3f} [{v[1]:+.3f}, {v[2]:+.3f}]" for v in l if v) + f" -> {ok(c7)}")
v = PD.get(("h20", "mid")); c8 = v is not None and v[1] <= 0 <= v[2] and abs(v[0]) <= 0.015
say(f"8. matched depth: rough mid (3–8.5σ below the free surface) − free interior, CI ∋ 0 and |Δ| ≤ 0.015: " + (f"{v[0]:+.3f} [{v[1]:+.3f}, {v[2]:+.3f}]" if v else "n/a") + f" -> {ok(c8)}")
os.makedirs("logs", exist_ok=True)
open("logs/confirm" + ("_standin" if STANDIN else "") + ".out", "w").write("\n".join(LOG) + "\n")
