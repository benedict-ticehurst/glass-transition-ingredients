"""Phase 48 B: string-like cooperative motion (the ZDS mechanism) in 5σ films on ε 0.5-2.0. Analysis only, Phase 44 dumps
(h6, seeds 1-6, two time origins b1/b2, T 0.40-0.58, unwrapped xyz on a log grid, dt 0.005).
Per region (S1 = lowest 900 beads at t0, i.e. 1 bead/σ²; rest = all others), per dump:
  tau_alpha: in-plane Fs(q = 7.1, t) = 1/e crossing (as Phases 35-44);
  strings: mobile = top 6.5 % of |r(t) − r(0)| within the region; mobile i, j are in one string if
           min(|r_i(t) − r_j(0)|, |r_j(t) − r_i(0)|) < 0.43σ (x, y periodic); L(t) = Σn²P(n)/ΣnP(n) over the region's
           mobile beads; L* = max over t.
Pooled over seeds and origins per (ε, T, region). Tests the string-model relation ln τα = A + B·L*/T across ε and regions,
and whether L* above the first bead layer depends on ε (ZDS 'cloaking' says it should not).
Usage: python strings48.py   (SMOKE=1: one ε, two T, one seed)   -> logs/strings48.out
"""
import os, glob, gzip, numpy as np
from scipy.spatial import cKDTree
from scipy.special import j0
os.chdir(os.path.dirname(os.path.abspath(__file__)))
SMOKE = os.environ.get("SMOKE") == "1"
P44 = "../phase44-zds/data"; LBOX = 30.0; Q = 7.1; FMOB = 0.065; RC = 0.43; DT = 0.005
LOG = []; rng = np.random.default_rng(482)
def say(*a): s = " ".join(str(x) for x in a); print(s); LOG.append(s)

def read_dump(f):
    L = gzip.open(f, "rt").read().split("\n"); i, steps, frames = 0, [], []
    while i < len(L):
        if L[i].startswith("ITEM: TIMESTEP"):
            steps.append(int(L[i + 1])); n = int(L[i + 3])
            a = np.array(" ".join(L[i + 9:i + 9 + n]).split(), float).reshape(n, 4); a = a[np.argsort(a[:, 0])]
            frames.append(a[:, 1:]); i += 9 + n
        else: i += 1
    return np.array(steps), np.array(frames)
def fs_inplane(d):
    """isotropic in-plane self-scattering: <J0(q |Δr_xy|)>"""
    return j0(Q * np.sqrt((d[:, :2] ** 2).sum(1))).mean()
def string_L(r0, rt, mob):
    idx = np.where(mob)[0]
    if len(idx) < 2: return np.nan
    a0 = r0[idx].copy(); at = rt[idx].copy(); a0[:, :2] %= LBOX; at[:, :2] %= LBOX
    z0 = min(a0[:, 2].min(), at[:, 2].min()) - 1; a0[:, 2] -= z0; at[:, 2] -= z0
    bs = [LBOX, LBOX, 1e4]; t0 = cKDTree(a0, boxsize=bs)
    par = np.arange(len(idx))
    def find(x):
        while par[x] != x: par[x] = par[par[x]]; x = par[x]
        return x
    for j, nb in enumerate(t0.query_ball_point(at, RC)):
        for i in nb:
            if i != j:
                ri, rj = find(i), find(j)
                if ri != rj: par[ri] = rj
    roots = np.array([find(i) for i in range(len(idx))]); n = np.bincount(roots); n = n[n > 0]
    return (n ** 2).sum() / n.sum()
def analyse(f):
    steps, X = read_dump(f); t = (steps - steps[0]) * DT; r0 = X[0]
    S1 = np.zeros(len(r0), bool); S1[np.argsort(r0[:, 2])[:900]] = True
    out = {}
    for name, m in (("S1", S1), ("rest", ~S1)):
        Fs, Ls = [], []
        for k in range(1, len(t)):
            d = X[k][m] - r0[m]; Fs.append(fs_inplane(d))
            dr = np.sqrt((d ** 2).sum(1)); mob = np.zeros(len(r0), bool); mi = np.where(m)[0]
            mob[mi[dr >= np.quantile(dr, 1 - FMOB)]] = True; Ls.append(string_L(r0, X[k], mob))
        out[name] = (np.array(Fs), np.array(Ls))
    return t[1:], out
def tau_of(t, F):
    if F[-1] > 1 / np.e: return np.nan
    k = np.argmax(F < 1 / np.e); return np.exp(np.interp(1 / np.e, [F[k], F[k - 1]], np.log([t[k], t[k - 1]])))

EPS = ["1.3"] if SMOKE else ["0.5", "0.78", "1.0", "1.3", "2.0"]
say("Phase 48 B: strings and tau_alpha by region, h6 films (Phase 44 dumps)" + ("   [SMOKE]" if SMOKE else ""))
ROWS = []
for e in EPS:
    Ts = sorted({os.path.basename(f).split("_T")[1].split("_")[0] for f in glob.glob(f"{P44}/dump_a_h6_e{e}_s*_T*_b*.gz")})
    if SMOKE: Ts = Ts[:1] + Ts[-1:]
    for T in Ts:
        fs = sorted(glob.glob(f"{P44}/dump_a_h6_e{e}_s*_T{T}_b*.gz"))
        if SMOKE: fs = fs[:1]
        acc = {"S1": [], "rest": []}; tt = None
        for f in fs:
            tt, o = analyse(f)
            for k in acc: acc[k].append(o[k])
        ok = tt >= 1.0
        def stat(FF, LL):
            F = FF.mean(0); Lm = np.nanmean(LL, 0); j = int(np.where(ok)[0][np.nanargmax(Lm[ok])])
            return tau_of(tt, F), Lm[j], tt[j]
        for k in acc:
            FF = np.array([a[0] for a in acc[k]]); LL = np.array([a[1] for a in acc[k]])
            tau, Ls, ts = stat(FF, LL); n = len(fs)
            bt = np.array([stat(FF[i], LL[i])[:2] for i in rng.integers(0, n, (300, n))]) if n > 1 else np.full((1, 2), np.nan)
            Llo, Lhi = np.nanpercentile(bt[:, 1], [2.5, 97.5]); ROWS.append((e, float(T), k, tau, Ls, ts, n, Llo, Lhi))
            say(f"  ε{e:4s} T{T} {k:4s} n{n:2d}  tau_alpha {tau:9.1f}  L* {Ls:.2f} [{Llo:.2f}, {Lhi:.2f}] at t* {ts:8.1f}")
np.save("logs/strings48_rows.npy", np.array(ROWS, dtype=object), allow_pickle=True)
open("logs/strings48" + ("_smoke" if SMOKE else "") + ".out", "w").write("\n".join(LOG) + "\n")
