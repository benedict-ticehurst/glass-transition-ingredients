"""Phase 36: dynamic local Tg (tau_alpha = 100 tau) in 5σ films, and the 1–2σ crossing below Phase 35's grid.
Sets:
  h20 free / rough ε 0.78, seeds 1–6: T 0.40–0.49 (0.53 rough) from Phase 35's cached per-run Fs, plus T 0.37 here.
    Layers as Phase 35: D1..D5 = 0–1 ... 4–5 below the (nearer) free surface, int = rest; rough also S2, S1 from the crystal.
  h6 free / rough ε 0.78, 12 seeds (1–6, 31–36): T 0.37–0.49 (0.53 rough).
    Layers by bead-count depth at each time origin (Phase 33 rule; n/A ≈ 5.1 for h6):
      free:  D1 = 0–1, D2 = 1–2 below the nearer surface, mid = the rest (2–2.56); all = every bead.
      rough: S1 = 0–1, S2 = 1–2 from the crystal (assigned first), D1, D2 below the free surface, mid = rest (≈ 2–3.1σ
             from either side); all = every bead.
Fs = <J0(q |dr_xy|)>, q = 7.1, averaged over the 2 time origins per run, then over seeds (pooled). tau_alpha at Fs = 1/e
(lower bound = 500τ if not reached). Dynamic Tg = T where ln tau crosses ln 100 (linear in T between bracketing grid
points); "< grid" / "> grid" otherwise. 95 % bootstrap over seeds (1000), independent resamples between sets.
Usage: python dyn5.py      (SMOKE=1 python dyn5.py: mechanics test on smoke/)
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
P35 = "../phase35-dyntg/data"
Q, DT, TAU = 7.1, 0.005, 100.0
LAY = {("free", "h20"): ["D1", "D2", "D3", "D4", "D5", "int"],
       ("rough", "h20"): ["D1", "D2", "D3", "D4", "D5", "int", "S2", "S1"],
       ("free", "h6"): ["D1", "D2", "mid", "all"],
       ("rough", "h6"): ["D1", "D2", "mid", "S2", "S1", "all"]}
TS = {("free", "h20"): [0.37, 0.40, 0.43, 0.46, 0.49], ("rough", "h20"): [0.37, 0.40, 0.43, 0.46, 0.49, 0.53],
      ("free", "h6"): [0.37, 0.40, 0.43, 0.46, 0.49], ("rough", "h6"): [0.37, 0.40, 0.43, 0.46, 0.49, 0.53]}
SEEDS = {"h20": list(range(1, 7)), "h6": list(range(1, 7)) + list(range(31, 37))}
if SMOKE:
    TS = {("free", "h6"): [0.53], ("rough", "h6"): [0.53]}; SEEDS = {"h6": [1]}
SETS = list(TS)
rng = np.random.default_rng(36); NB = 1000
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

def labels(z, A, kind, h):
    """returns a list of boolean masks in LAY[(kind, h)] order"""
    n = len(z); r = np.empty(n, int); r[np.argsort(z, kind="stable")] = np.arange(n)
    dbot, dtop = (r + 0.5) / A, (n - r - 0.5) / A
    d = np.minimum(dbot, dtop) if kind == "free" else dtop
    if h == "h20":
        lab = np.where(d < 5, np.floor(d).astype(int), 5)
        if kind == "rough": lab = np.where(dbot < 2, np.where(dbot < 1, 7, 6), lab)
        return [lab == j for j in range(len(LAY[(kind, h)]))]
    lab = np.where(d < 2, np.floor(d).astype(int), 2)              # D1, D2, mid
    if kind == "rough": lab = np.where(dbot < 2, np.where(dbot < 1, 4, 3), lab)   # S2 = 3, S1 = 4
    m = [lab == j for j in range(len(LAY[(kind, h)]) - 1)]
    return m + [np.ones(n, bool)]

def run_fs(kind, h, s, T):
    """per-block Fs, shape (blocks, layers, frames); None if missing"""
    o = f"{kind}_{h}_s{s}_T{T:.2f}"
    fs = sorted(glob.glob(f"{DD}/dump_{o}_b*.gz"))
    if not fs and h == "h20" and not SMOKE:        # Phase 35 cache (block-averaged; per-block in its fsb_ cache)
        for c in (f"{P35}/fsb_{o}.npz", f"{P35}/fs_{o}.npz"):
            if os.path.exists(c):
                d = np.load(c); F = d["F"]; return d["t"], (F if F.ndim == 3 else F[None])
        return None
    if not fs: return None
    cache = f"{DD}/fsb_{o}.npz"
    if os.path.exists(cache) and os.path.getmtime(cache) > max(os.path.getmtime(f) for f in fs):
        d = np.load(cache); return d["t"], d["F"]
    F = []
    for f in fs:
        st, P, A = read_dump(f); M = labels(P[0, :, 2], A, kind, h)
        J = j0(Q * np.sqrt(((P[:, :, :2] - P[0, None, :, :2]) ** 2).sum(-1)))
        F.append([J[:, m].mean(1) for m in M]); t = st * DT
    F = np.array(F); np.savez(cache, t=t, F=F); return t, F

def tau(t, f):
    e = np.exp(-1); i = np.where(f < e)[0]; i = i[i > 0]
    if not len(i): return t[-1], False
    k = i[0]; lt = np.log(t[k - 1:k + 1]); return float(np.exp(np.interp(e, f[k - 1:k + 1][::-1], lt[::-1]))), True

def tdyn(Ts, lt):
    L = np.log(TAU); Ts = np.asarray(Ts); lt = np.asarray(lt)
    if lt[-1] >= L: return np.inf
    for i in range(len(Ts) - 1, 0, -1):
        if lt[i] < L <= lt[i - 1]: return Ts[i - 1] + (L - lt[i - 1]) * (Ts[i] - Ts[i - 1]) / (lt[i] - lt[i - 1])
    return -np.inf

def fmt(x):
    return "< grid" if x == -np.inf else ("> grid" if x == np.inf else f"{x:.3f}")

say("Phase 36: dynamic local Tg (τα = 100τ) in 5σ films (h6) + h20 at T 0.37" + ("   [SMOKE]" if SMOKE else ""))
DATA, T0 = {}, None
for st in SETS:
    kind, h = st
    for T in TS[st]:
        for s in SEEDS[h]:
            r = run_fs(kind, h, s, T)
            if r is None: continue
            t, F = r
            if T0 is None: T0 = t
            DATA[(st, T, s)] = F
if os.environ.get("STANDIN") == "1":   # mechanics test: synthetic Fs with known crossings (ln τ = ln 100 + 40 (Tg_l − T))
    TRUE = {"D1": 0.30, "D2": 0.39, "D3": 0.42, "D4": 0.44, "D5": 0.45, "int": 0.456, "mid": 0.41, "S2": 0.475, "S1": 0.51, "all": 0.43}
    T0 = np.unique(np.round(np.logspace(np.log10(0.05), np.log10(500), 46), 2)); DATA = {}
    for st in SETS:
        for T in TS[st]:
            for s in SEEDS[st[1]]:
                tl = np.array([min(np.exp(np.log(100) + 40 * (TRUE[l] + (0.01 if st == ("rough", "h6") and l in ("D2", "all") else 0) - T)), 1e5) * np.exp(rng.normal(0, 0.05)) for l in LAY[st]])
                F = np.exp(-(T0[None, :] / tl[:, None]) ** 0.6); DATA[(st, T, s)] = np.array([F, F])
say(f"runs found: {len(DATA)}  ({', '.join(f'{k[0]} {k[1]}: {sum(1 for d in DATA if d[0] == k)}' for k in SETS)})")
t = T0

def curves(st, idx):
    """pooled Fs per T for the seeds idx -> array (T, layers, frames); T missing -> None"""
    out = []
    for T in TS[st]:
        Fs = [DATA[(st, T, s)].mean(0) for s in idx if (st, T, s) in DATA]
        if not Fs: return None
        out.append(np.mean(Fs, 0))
    return np.array(out)

def taus(C):
    return np.array([[tau(t, C[i, j]) for j in range(C.shape[1])] for i in range(C.shape[0])], dtype=object)

TD, TAUT = {}, {}
for st in SETS:
    seeds = SEEDS[st[1]]; C = curves(st, seeds)
    if C is None: say(f"  {st}: incomplete, skipped"); continue
    tt = taus(C); TAUT[st] = tt
    pt = [tdyn(TS[st], [np.log(tt[i, j][0]) for i in range(len(TS[st]))]) for j in range(len(LAY[st]))]
    B = np.empty((NB, len(LAY[st])))
    for b in range(NB):
        Cb = curves(st, list(rng.choice(seeds, len(seeds))))
        for j in range(len(LAY[st])):
            B[b, j] = tdyn(TS[st], [np.log(tau(t, Cb[i, j])[0]) for i in range(len(TS[st]))])
    for j, l in enumerate(LAY[st]): TD[(st, l)] = {"pt": pt[j], "boot": B[:, j]}

def ci(x):
    f = x[np.isfinite(x)]
    if len(f) < 0.9 * len(x): return np.nan, np.nan
    return np.percentile(f, 2.5), np.percentile(f, 97.5)

def diff(a, b):
    """point and 95 % CI of TD a − TD b (independent resample)"""
    A, B = TD[a], TD[b]; d = A["boot"] - B["boot"][rng.permutation(NB)]
    with np.errstate(invalid="ignore"): lo, hi = ci(d)
    return A["pt"] - B["pt"], lo, hi

say("\n-- τα per layer (pooled over seeds and the 2 origins; * = lower bound) --")
for st in TAUT:
    say(f"   {st[0]:5s} {st[1]:3s} " + "".join(f"{l:>9s}" for l in LAY[st]))
    for i, T in enumerate(TS[st]):
        say(f"   T {T:.2f}    " + "".join(f"{TAUT[st][i, j][0]:8.1f}{'' if TAUT[st][i, j][1] else '*'}" for j in range(len(LAY[st]))))

say("\n-- dynamic Tg per layer [95 % bootstrap]; shift vs the h20 interior of the same kind --")
for st in TAUT:
    ref = ((st[0], "h20"), "int")
    for l in LAY[st]:
        d = TD[(st, l)]; lo, hi = ci(d["boot"])
        sh = diff((st, l), ref) if ref in TD and np.isfinite(d["pt"]) else (np.nan, np.nan, np.nan)
        say(f"   {st[0]:5s} {st[1]:3s} {l:4s}: {fmt(d['pt'])} [{lo:.3f}, {hi:.3f}]   vs h20 int {sh[0]:+.3f} [{sh[1]:+.3f}, {sh[2]:+.3f}]"
            f"   (boot <grid {np.mean(d['boot'] == -np.inf):.2f}, >grid {np.mean(d['boot'] == np.inf):.2f})")

say("\n-- aging: τα origin 1 / origin 2 (pooled over seeds) --")
for st in TAUT:
    for T in TS[st]:
        Fs = [DATA[(st, T, s)] for s in SEEDS[st[1]] if (st, T, s) in DATA]
        if not Fs or min(F.shape[0] for F in Fs) < 2: continue
        row = []
        for j, l in enumerate(LAY[st]):
            a = tau(t, np.mean([F[0, j] for F in Fs], 0)); b = tau(t, np.mean([F[1, j] for F in Fs], 0))
            row.append(f"{l} {a[0]:.0f}{'' if a[1] else '*'}/{b[0]:.0f}{'' if b[1] else '*'}")
        say(f"   {st[0]:5s} {st[1]:3s} T {T:.2f}: " + "  ".join(row))

# ---------------- grading ----------------
if not SMOKE:
    say("\n== Grading ==")
    F20, R20, F6, R6 = ("free", "h20"), ("rough", "h20"), ("free", "h6"), ("rough", "h6")
    g = lambda c: "PASS" if c else "FAIL"
    # P1
    sf, sr = diff((F20, "D2"), (F20, "int")), diff((R20, "D2"), (R20, "int")); rf = diff((R20, "D2"), (F20, "D2"))
    fin = all(np.isfinite(TD[(k, "D2")]["pt"]) for k in (F20, R20))
    c = fin and all(-0.08 <= x[0] <= -0.05 for x in (sf, sr)) and abs(rf[0]) <= 0.015
    say(f"1. h20 1–2σ measured: crossing on the grid, shift vs own interior in [−0.08, −0.05], rough − free within ±0.015: "
        f"free {fmt(TD[(F20, 'D2')]['pt'])} ({sf[0]:+.3f}), rough {fmt(TD[(R20, 'D2')]['pt'])} ({sr[0]:+.3f}), "
        f"rough − free {rf[0]:+.3f} [{rf[1]:+.3f}, {rf[2]:+.3f}] -> {g(c)}")
    # P2
    d1 = {st: TAUT[st][0, LAY[st].index("D1")] for st in (F20, R20, F6, R6)}
    c = all(v[1] and v[0] < 100 for v in d1.values())
    say(f"2. outer 1σ never arrests: D1 τα < 100τ at 0.37 in all four: " + ", ".join(f"{k[0]} {k[1]} {v[0]:.1f}" for k, v in d1.items()) + f" -> {g(c)}")
    # P3
    m = diff((F6, "mid"), (F20, "int"))
    c = -0.08 <= m[0] <= -0.03 and m[2] < 0
    say(f"3. 5σ free film centre (2–2.6σ) vs h20 free interior in [−0.08, −0.03], upper < 0: {m[0]:+.3f} [{m[1]:+.3f}, {m[2]:+.3f}] -> {g(c)}")
    # P4
    m = diff((F6, "D2"), (F20, "D2"))
    c = m[0] <= -0.01 and m[2] < 0
    say(f"4. two surfaces add: h6 free D2 ≥ 0.01 below h20 free D2, upper < 0: {m[0]:+.3f} [{m[1]:+.3f}, {m[2]:+.3f}] -> {g(c)}")
    # P5
    a, b = diff((R6, "D2"), (F6, "D2")), diff((R6, "all"), (F6, "all"))
    c = a[0] >= 0.02 and a[1] > 0 and b[0] >= 0.03 and b[1] > 0
    say(f"5. crystal beats a 2nd free surface at 5σ: rough − free D2 ≥ +0.02 and whole film ≥ +0.03, lower > 0: "
        f"D2 {a[0]:+.3f} [{a[1]:+.3f}, {a[2]:+.3f}], all {b[0]:+.3f} [{b[1]:+.3f}, {b[2]:+.3f}] -> {g(c)}")
    # P6
    m = diff((R6, "S1"), (R20, "S1"))
    c = np.isfinite(TD[(R6, "S1")]["pt"]) and abs(m[0]) <= 0.02
    say(f"6. adsorbed layer independent of thickness: h6 S1 − h20 S1 within ±0.02: "
        f"h6 {fmt(TD[(R6, 'S1')]['pt'])}, h20 {fmt(TD[(R20, 'S1')]['pt'])}, diff {m[0]:+.3f} [{m[1]:+.3f}, {m[2]:+.3f}] -> {g(c)}")
    # P7
    m = diff((R6, "mid"), (R20, "int"))
    c = -0.05 <= m[0] <= -0.01
    say(f"7. 5σ supported film centre (≈ 2–3σ from both sides) vs h20 rough interior in [−0.05, −0.01]: {m[0]:+.3f} [{m[1]:+.3f}, {m[2]:+.3f}] -> {g(c)}")

# ---------------- figure ----------------
fig, ax = plt.subplots(1, 2, figsize=(14, 5))
col = {"free": "#c8641e", "rough": "#2a6fb0"}; ls = {"h20": "-", "h6": "--"}
for st in TAUT:
    if st[1] != "h6": continue
    for j, l in enumerate(LAY[st]):
        if l not in ("D2", "mid", "S1", "all"): continue
        y = [TAUT[st][i, j][0] for i in range(len(TS[st]))]
        ax[0].plot(TS[st], y, ls={"D2": ":", "mid": "--", "S1": "-.", "all": "-"}[l], marker="o", color=col[st[0]], label=f"{st[0]} 5σ {l}")
ax[0].axhline(100, color="k", lw=0.8); ax[0].set_yscale("log"); ax[0].set_xlabel("T"); ax[0].set_ylabel("τα (pooled; 500 = lower bound)")
ax[0].set_title("(a) τα in 5σ films"); ax[0].legend(fontsize=7, ncol=2)
for st in TAUT:
    ref = ((st[0], "h20"), "int")
    if ref not in TD: continue
    xs, ys, el, eh, labs = [], [], [], [], []
    GL = ["S1", "S2", "D1", "D2", "D3", "D4", "D5", "mid", "int", "all"]
    for l in [l for l in GL if l in LAY[st]]:
        k = GL.index(l)
        d = diff((st, l), ref)
        if not np.isfinite(d[0]): continue
        xs.append(k); ys.append(d[0]); el.append(d[0] - d[1] if np.isfinite(d[1]) else 0); eh.append(d[2] - d[0] if np.isfinite(d[2]) else 0)
    off = {("free", "h20"): -0.15, ("rough", "h20"): -0.05, ("free", "h6"): 0.05, ("rough", "h6"): 0.15}[st]
    ax[1].errorbar(np.array(xs) + off, ys, yerr=[el, eh], ls=ls[st[1]], marker="o", color=col[st[0]], capsize=3,
                   label=f"{st[0]} {'17σ' if st[1] == 'h20' else '5σ'}")
    ax[1].set_xticks(range(10)); ax[1].set_xticklabels(["S1", "S2", "D1", "D2", "D3", "D4", "D5", "mid", "int", "all"])
ax[1].axhline(0, color="k", lw=0.8); ax[1].set_ylabel("dynamic Tg − 17σ interior of the same kind")
ax[1].set_title("(b) dynamic Tg by layer (95 %)"); ax[1].legend(fontsize=8)
fig.tight_layout(); fig.savefig("smoke/dyn5_smoke.png" if SMOKE else "figures/dyn5.png", dpi=110)
open("smoke/dyn5_smoke.out" if SMOKE else "logs/dyn5.out", "w").write("\n".join(LOG) + "\n")
