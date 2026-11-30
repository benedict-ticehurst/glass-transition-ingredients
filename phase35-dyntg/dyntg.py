"""Phase 35: dynamic local Tg by bead-count layer, free vs rough eps 0.78 h20 films (Phase 3 seeds 1-6).
Per run and time origin (block): beads labelled by their bead-count depth at t0 (Phase 33 rule; depth = beads beyond /
(Lx*Ly)): free: D1..D5 = 0-1 ... 4-5 below the nearer surface, int >= 5; rough: S1, S2 = 0-1, 1-2 from the crystal
(assigned first), D1..D5 below the free surface, int = the rest.
Fs(t) = < J0(q |dr_xy|) >, q = 7.1, per layer; averaged over blocks and seeds (pooled curve); tau_alpha where Fs = 1/e
(log-t interpolation; lower bound = window end if not reached). Bootstrap over seeds (1000).
Dynamic Tg of a layer = T where ln tau_alpha(T) crosses ln 100 (linear interpolation in T between the grid points
that bracket it; a lower bound above 100 still brackets). "< 0.40" if every T is faster, "> Tmax" if every T is slower.
Usage: python dyntg.py      (SMOKE=1 python dyntg.py: mechanics test on the smoke runs)
"""
import os, glob, gzip
import numpy as np
from scipy.special import j0
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

os.chdir(os.path.dirname(os.path.abspath(__file__)))
SMOKE = os.environ.get("SMOKE") == "1"
DD = "smoke/data" if SMOKE else "data"
Q, DT, TAU = 7.1, 0.005, 100.0
TS = {"free": [0.40, 0.43, 0.46, 0.49], "rough": [0.40, 0.43, 0.46, 0.49, 0.53]}
SEEDS = range(1, 7)
if SMOKE: TS, SEEDS = {"free": [0.53], "rough": [0.53]}, [1]
LAY = {"free": ["D1", "D2", "D3", "D4", "D5", "int"], "rough": ["D1", "D2", "D3", "D4", "D5", "int", "S2", "S1"]}
rng = np.random.default_rng(35); NB = 1000
LOG = []
def say(*a):
    s = " ".join(str(x) for x in a); print(s); LOG.append(s)

def read_dump(fn):
    with gzip.open(fn, "rt") as f: L = f.read().split("\n")
    n = int(L[3]); blk = n + 9; steps, pos = [], []; A = None
    for k in range(len(L) // blk):
        S = L[k * blk:(k + 1) * blk]
        if len(S) < blk or not S[0].startswith("ITEM: TIMESTEP"): break
        if A is None:
            x = list(map(float, S[5].split()[:2])); y = list(map(float, S[6].split()[:2])); A = (x[1] - x[0]) * (y[1] - y[0])
        steps.append(int(S[1])); a = np.array(" ".join(S[9:9 + n]).split(), float).reshape(n, 4); pos.append(a[np.argsort(a[:, 0]), 1:])
    return np.array(steps), np.array(pos), A

def labels(z, A, kind):
    n = len(z); r = np.empty(n, int); r[np.argsort(z, kind="stable")] = np.arange(n)
    dbot, dtop = (r + 0.5) / A, (n - r - 0.5) / A
    d = np.minimum(dbot, dtop) if kind == "free" else dtop
    lab = np.where(d < 5, np.floor(d).astype(int), 5)
    if kind == "rough": lab = np.where(dbot < 2, np.where(dbot < 1, 7, 6), lab)
    return lab

def run_fs(kind, s, T):
    o = f"{kind}_h20_s{s}_T{T:.2f}"; fs = sorted(glob.glob(f"{DD}/dump_{o}_b*.gz"))
    cache = f"{DD}/fs_{o}.npz"
    if not fs: return None
    if os.path.exists(cache) and os.path.getmtime(cache) > max(os.path.getmtime(f) for f in fs): d = np.load(cache); return d["t"], d["F"]
    F = []; t = None
    for f in fs:
        st, P, A = read_dump(f); lab = labels(P[0, :, 2], A, kind)
        dr = np.sqrt(((P[:, :, :2] - P[0, None, :, :2]) ** 2).sum(-1)); J = j0(Q * dr)
        F.append([J[:, lab == j].mean(1) for j in range(len(LAY[kind]))]); t = st * DT
    F = np.mean(F, 0); np.savez(cache, t=t, F=F); return t, F

def tau(t, f):
    """Fs = 1/e crossing (log-t interpolation); returns (tau, reached)"""
    e = np.exp(-1); i = np.where(f < e)[0]; i = i[i > 0]
    if not len(i): return t[-1], False
    k = i[0]; lt = np.log(t[k - 1:k + 1]); return float(np.exp(np.interp(e, f[k - 1:k + 1][::-1], lt[::-1]))), True

def tdyn(Ts, lt):
    """ln tau is expected to increase as T decreases. Find the highest-T bracket [T_lo, T_hi] with lt(T_hi) < L <= lt(T_lo)."""
    L = np.log(TAU); Ts = np.asarray(Ts); lt = np.asarray(lt)
    if lt[-1] >= L: return np.inf      # slower than 100 tau even at the top of the grid
    for i in range(len(Ts) - 1, 0, -1):
        if lt[i] < L <= lt[i - 1]: return Ts[i - 1] + (L - lt[i - 1]) * (Ts[i] - Ts[i - 1]) / (lt[i] - lt[i - 1])
    return -np.inf                     # faster than 100 tau even at the bottom of the grid

say("Phase 35: dynamic local Tg (τα = 100τ crossing), bead-count layers, h20 free vs rough ε 0.78" + ("   [SMOKE]" if SMOKE else ""))
DATA = {}
for kind in TS:
    for T in TS[kind]:
        for s in SEEDS:
            r = run_fs(kind, s, T)
            if r is not None: DATA[(kind, T, s)] = r
say(f"runs found: {len(DATA)}")

RES, LB = {}, {}
say("\n-- τα per layer (pooled over seeds and blocks; * = lower bound, Fs never reached 1/e) --")
for kind in TS:
    Ts = [T for T in TS[kind] if any((kind, T, s) in DATA for s in SEEDS)]
    if not Ts: continue
    say(f"   {kind:5s} " + "".join(f"{l:>11s}" for l in LAY[kind]))
    for T in Ts:
        ss = [s for s in SEEDS if (kind, T, s) in DATA]; t = DATA[(kind, T, ss[0])][0]
        Fm = np.mean([DATA[(kind, T, s)][1] for s in ss], 0)
        row = [tau(t, Fm[j]) for j in range(len(LAY[kind]))]
        RES[(kind, T)] = (ss, t, row)
        say(f"   T {T:.2f} " + "".join(f"{v:10.1f}{' ' if ok else '*'}" for v, ok in row) + f"   (n {len(ss)})")

def tdyn_layer(kind, j, seeds=None):
    Ts = [T for T in TS[kind] if (kind, T) in RES]; lt = []
    for T in Ts:
        ss, t, _ = RES[(kind, T)]; use = ss if seeds is None else [s for s in seeds if s in ss] or ss
        Fm = np.mean([DATA[(kind, T, s)][1][j] for s in use], 0); lt.append(np.log(tau(t, Fm)[0]))
    return tdyn(Ts, lt) if len(Ts) >= 2 else np.nan

say("\n-- dynamic Tg (τα = 100τ) per layer [95 % bootstrap over seeds] and shift vs the same film's interior --")
TD = {}
for kind in TS:
    if not any(k[0] == kind for k in RES): continue
    ji = LAY[kind].index("int"); Bi = []
    boots = [rng.choice(list(SEEDS), len(SEEDS)) for _ in range(NB)]
    base = tdyn_layer(kind, ji); bint = np.array([tdyn_layer(kind, ji, b) for b in boots])
    for j, l in enumerate(LAY[kind]):
        v = tdyn_layer(kind, j); bs = np.array([tdyn_layer(kind, j, b) for b in boots])
        fin = np.isfinite(bs) & np.isfinite(bint)
        sh = (v - base, *(np.percentile((bs - bint)[fin], [2.5, 97.5]) if fin.sum() > NB // 2 else (np.nan, np.nan)))
        ci = np.percentile(bs[np.isfinite(bs)], [2.5, 97.5]) if np.isfinite(bs).sum() > NB // 2 else (np.nan, np.nan)
        TD[(kind, l)] = dict(v=v, ci=ci, sh=sh, fbelow=np.mean(bs == -np.inf), fabove=np.mean(bs == np.inf), boot=bs, bint=bint)
        vs = f"{v:.3f}" if np.isfinite(v) else ("n/a" if np.isnan(v) else "< grid" if v < 0 else "> grid")
        say(f"   {kind:5s} {l:3s}: Tdyn {vs} [{ci[0]:.3f}, {ci[1]:.3f}]   vs int {sh[0]:+.3f} [{sh[1]:+.3f}, {sh[2]:+.3f}]"
            f"   (boot below grid {TD[(kind, l)]['fbelow']:.2f}, above {TD[(kind, l)]['fabove']:.2f})")

say("\n-- free vs rough at the same depth (difference of pooled Tdyn; independent bootstrap over seeds) --")
FR = {}
for l in ("D1", "D2", "D3", "D4", "D5", "int"):
    if ("free", l) in TD and ("rough", l) in TD:
        a, b = TD[("rough", l)], TD[("free", l)]; d = a["boot"] - b["boot"][rng.permutation(NB)]; fin = np.isfinite(d)
        v = a["v"] - b["v"]; ci = np.percentile(d[fin], [2.5, 97.5]) if fin.sum() > NB // 2 else (np.nan, np.nan)
        FR[l] = (v, *ci); say(f"   rough − free {l:3s}: {v:+.3f} [{ci[0]:+.3f}, {ci[1]:+.3f}]")

# ---------------------------------------------------------------- figure
fig, ax = plt.subplots(1, 2, figsize=(13, 4.8))
COL = {"free": "#c8641e", "rough": "#2a6fb0"}
for kind in TS:
    for j, l in enumerate(LAY[kind]):
        Ts = [T for T in TS[kind] if (kind, T) in RES]
        if not Ts: continue
        y = [RES[(kind, T)][2][j] for T in Ts]
        if l in ("D1", "D2", "D3", "int", "S1"):
            ls = {"D1": ":", "D2": "--", "D3": "-.", "int": "-", "S1": "-"}[l]; c = "#555" if l == "S1" else COL[kind]
            ax[0].plot(Ts, [v for v, _ in y], ls, color=c, marker="o", ms=4, label=f"{kind} {l}")
            ax[0].plot([T for T, (v, ok) in zip(Ts, y) if not ok], [v for v, ok in y if not ok], "^", color=c, mfc="white")
ax[0].set_yscale("log"); ax[0].axhline(TAU, color="k", lw=0.8); ax[0].set_xlabel("T"); ax[0].set_ylabel("τα (pooled; open ▲ = lower bound)"); ax[0].legend(fontsize=7, ncol=2)
ax[0].set_title("(a) τα by layer")
X = {"D1": 0.5, "D2": 1.5, "D3": 2.5, "D4": 3.5, "D5": 4.5, "int": 6.0}
for kind in TS:
    xs, ys, lo, hi = [], [], [], []
    for l in X:
        if (kind, l) in TD and np.isfinite(TD[(kind, l)]["sh"][0]) and np.isfinite(TD[(kind, l)]["sh"][1]):
            sh = TD[(kind, l)]["sh"]; xs.append(X[l] + (0.06 if kind == "rough" else -0.06)); ys.append(sh[0]); lo.append(sh[0] - sh[1]); hi.append(sh[2] - sh[0])
    if xs: ax[1].errorbar(xs, ys, yerr=[lo, hi], fmt="o-", color=COL[kind], capsize=3, label=kind)
    for l in X:
        if (kind, l) in TD and TD[(kind, l)]["v"] == -np.inf: ax[1].annotate("< grid", (X[l], -0.06), color=COL[kind], ha="center", fontsize=8)
if ("rough", "S1") in TD and np.isfinite(TD[("rough", "S1")]["sh"][0]):
    sh = TD[("rough", "S1")]["sh"]; ax[1].errorbar([-0.6], [sh[0]], yerr=[[sh[0] - sh[1]], [sh[2] - sh[0]]], fmt="s", color="#555", capsize=3, label="rough S1 (at crystal)")
ax[1].axhline(0, color="k", lw=0.8); ax[1].set_xticks([-0.6] + list(X.values())); ax[1].set_xticklabels(["S1", "0–1", "1–2", "2–3", "3–4", "4–5", "int"])
ax[1].set_xlabel("depth below the free surface (bead-count units ≈ σ)"); ax[1].set_ylabel("dynamic Tg − interior (95 %)"); ax[1].legend(); ax[1].set_title("(b) dynamic Tg (τα = 100τ) relative to the interior")
fig.tight_layout(); fig.savefig("figures/dyntg" + ("_smoke" if SMOKE else "") + ".png", dpi=110)

# ---------------------------------------------------------------- grading
say("\n== Grading ==")
ok = lambda c: "PASS" if c else "FAIL"
fi, ri = TD.get(("free", "int")), TD.get(("rough", "int"))
c1 = fi is not None and ri is not None and all(np.isfinite(x["v"]) and 0.44 <= x["v"] <= 0.48 for x in (fi, ri)) and abs(FR.get("int", (9,))[0]) <= 0.01
say(f"1. interiors: Tdyn in [0.44, 0.48] for both, rough − free within ±0.01: " + (f"free {fi['v']:.3f}, rough {ri['v']:.3f}, diff {FR.get('int', (np.nan,))[0]:+.3f}" if fi and ri else "n/a") + f" -> {ok(c1)}")
d1 = [TD.get((k, "D1")) for k in ("free", "rough")]
c2 = all(x is not None and (x["v"] == -np.inf or (np.isfinite(x["v"]) and x["sh"][0] <= -0.05)) for x in d1)
say("2. outer 1σ stays mobile: Tdyn below the grid (< 0.40) or ≥ 0.05 below the interior, free and rough: " + "; ".join(f"{k} {x['v']:.3f} ({x['sh'][0]:+.3f})" if np.isfinite(x["v"]) else f"{k} {'< grid' if x['v'] < 0 else '> grid'}" for k, x in zip(("free", "rough"), d1) if x) + f" -> {ok(c2)}")
g3 = [(k, l, TD.get((k, l))) for k in ("free", "rough") for l in ("D2", "D3")]
c3 = all(x is not None and np.isfinite(x["v"]) and -0.08 <= x["sh"][0] <= -0.02 and x["sh"][2] < 0 for _, _, x in g3)
say("3. 1–3σ layers: shift vs interior in [−0.08, −0.02], upper bound < 0, all 4: " + "; ".join(f"{k} {l} {x['sh'][0]:+.3f}" for k, l, x in g3 if x and np.isfinite(x["v"])) + f" -> {ok(c3)}")
g4 = [(k, TD.get((k, "D4"))) for k in ("free", "rough")]
c4 = all(x is not None and np.isfinite(x["v"]) and x["sh"][0] <= -0.01 and x["sh"][2] < 0 for _, x in g4)
say("4. dynamic reach beyond 3σ: 3–4σ layer ≥ 0.01 below the interior, upper bound < 0, free and rough: " + "; ".join(f"{k} {x['sh'][0]:+.3f} [{x['sh'][1]:+.3f}, {x['sh'][2]:+.3f}]" for k, x in g4 if x and np.isfinite(x["v"])) + f" -> {ok(c4)}")
s1 = TD.get(("rough", "S1"))
c5 = s1 is not None and (s1["v"] == np.inf or (np.isfinite(s1["v"]) and s1["sh"][0] >= 0.02 and s1["sh"][1] > 0))
say("5. layer at the crystal: ≥ +0.02 above the interior, lower bound > 0 (or slower than 100τ at 0.53): " + (f"{s1['v']:.3f} ({s1['sh'][0]:+.3f} [{s1['sh'][1]:+.3f}, {s1['sh'][2]:+.3f}])" if s1 and np.isfinite(s1["v"]) else ("> grid" if s1 and s1["v"] > 0 else "n/a")) + f" -> {ok(c5)}")
g6 = [FR.get(l) for l in ("D2", "D3")]
c6 = all(x is not None and np.isfinite(x[0]) and abs(x[0]) <= 0.015 and x[1] <= 0 <= x[2] for x in g6)
say("6. locality: rough − free at 1–2σ and 2–3σ within ±0.015, CI ∋ 0: " + "; ".join(f"{x[0]:+.3f} [{x[1]:+.3f}, {x[2]:+.3f}]" for x in g6 if x) + f" -> {ok(c6)}")
os.makedirs("logs", exist_ok=True); open("logs/dyntg" + ("_smoke" if SMOKE else "") + ".out", "w").write("\n".join(LOG) + "\n")
