"""Phase 44: the Zhang-Douglas-Starr test (pre-declared, README Phase 44).
E (energy, dt 0.01, q 1e-3): film − bulk energy Tg vs thickness (h3/h4/h6/h10) and eps_ps (0.5/0.78/1.0/1.3/2.0), plus free h6/h10.
   Three energies per run: total PE per bead (incl. half the polymer-substrate pair energy, as in Phases 28-43),
   U_int = PE − E_ps/2 (polymer-internal: polymer pair + bonded, no substrate term), and E_pp (polymer pair only).
   Bulk = Phase 43's 12 melts at q 1e-3 (dt 0.01). Continuity guard (Phase 32 coverage) on every film.
D (motion, dt 0.005): h6 on each eps, seeds 1-6, T 0.40-0.58; dynamic Tg (pooled tau_alpha = 100 tau) for S1 (lowest 1 bead/σ²),
   rest, all (Phase 41 D code, unchanged); reference = Phase 35's 17σ rough interior.
Usage: python zds44.py   (SMOKE=1: smoke files stand in for every run)
"""
import os, glob, gzip
import numpy as np
from scipy import stats
from scipy.special import j0
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

os.chdir(os.path.dirname(os.path.abspath(__file__)))
SMOKE = os.environ.get("SMOKE") == "1"
src = open("../phase32-box/box.py").read()
ns = {"np": np, "stats": stats, "rng": np.random.default_rng(44), "NBOOT": 1000, "os": os}
exec(src[src.index("TC = np.round"):src.index("# ---------------------------------------------------------------- data")], ns)
hinge, welch, coverage = ns["hinge"], ns["welch"], ns["coverage"]
rng = np.random.default_rng(44)
P35, P43 = "../phase35-dyntg/data", "../phase43-rate/data"
LOG = []
def say(*a): s = " ".join(str(x) for x in a); print(s); LOG.append(s)
def g(f): return f.replace("/cool_", "/glass_").replace(".dat", ".data")
EPS = ["0.5", "0.78", "1.0", "1.3", "2.0"]; HS = ["h3", "h4", "h6", "h10"]; SEEDS = range(1, 13)
SKIP = {("h3", "0.5"), ("h3", "0.78"), ("h4", "0.5")}
say("Phase 44: Zhang-Douglas-Starr test" + ("   [SMOKE]" if SMOKE else ""))

# ---------------------------------------------------------------- E: energy
def fcool(H, e, s):
    if SMOKE: return "smoke/cool_smk_free_h10.dat" if e == "free" else f"smoke/cool_smk_{'h3' if H == 'h3' else 'h4'}_e0.5_r1e-2.dat"
    if e == "free": return f"{P43}/cool_free_h6_s{s}_r1e-3.dat" if H == "h6" else f"data/cool_free_h10_s{s}_r1e-3.dat"
    if e == "1.3" and H != "h10": return f"{P43}/cool_{H}_s{s}_e1.3_r1e-3.dat"
    return f"data/cool_{H}_s{s}_e{e}_r1e-3.dat"
def tgs(c, free):
    T = c[:, 1]
    if free: return {"tot": hinge(T, c[:, 5]), "int": hinge(T, c[:, 5]), "pp": hinge(T, c[:, 6])}
    return {"tot": hinge(T, c[:, 6]), "int": hinge(T, c[:, 6] - 0.5 * c[:, 8]), "pp": hinge(T, c[:, 7])}
BULK = {"tot": [], "int": [], "pp": []}
for m in range(1, 13):
    f = "../speedup/data/cool_dt01_m1_v1.dat" if SMOKE else f"{P43}/cool_bulk_m{m}_r1e-3.dat"
    if not os.path.exists(f): continue
    c = np.loadtxt(f, ndmin=2); t = hinge(c[:, 1], c[:, 5]); BULK["tot"].append(t); BULK["int"].append(t); BULK["pp"].append(hinge(c[:, 1], c[:, 6]))
BULK = {k: np.array(v) for k, v in BULK.items()}
say(f"bulk (Phase 43, q 1e-3, dt 0.01, n {len(BULK['tot'])}): total/internal {BULK['tot'].mean():.4f}, pair {BULK['pp'].mean():.4f}")
OBS = {"tot": "total PE", "int": "U_int (no substrate term)", "pp": "polymer pair E"}
R = {}   # (H, e) -> {obs: array}, n_dewet
for e in EPS + ["free"]:
    for H in HS:
        if (H, e) in SKIP or (e == "free" and H not in ("h6", "h10")): continue
        vals = {k: [] for k in OBS}; nbad = 0; nmiss = 0
        for s in SEEDS:
            f = fcool(H, e, s)
            if not (os.path.exists(f) and os.path.exists(g(f))): nmiss += 1; continue
            if coverage(g(f), 30.0)[0] > 0: nbad += 1; continue
            t = tgs(np.loadtxt(f, ndmin=2), e == "free")
            for k in OBS: vals[k].append(t[k])
        if vals["tot"]: R[(H, e)] = ({k: np.array(v) for k, v in vals.items()}, nbad, nmiss)
for k, lab in OBS.items():
    say(f"\n-- energy Tg by {lab}: film − bulk [95 % Welch] (n continuous / dewetted) --")
    for e in EPS + ["free"]:
        row = []
        for H in HS:
            if (H, e) not in R: row.append(f"{H} —"); continue
            v, nb, nm = R[(H, e)]; w = welch(v[k], BULK[k])
            row.append(f"{H} {w[0]:+.4f} [{w[1]:+.4f}, {w[2]:+.4f}] ({len(v[k])}/{nb})")
        say(f"   ε {e:5s}: " + " | ".join(row))
def thin(e):
    for H in HS:
        if (H, e) in R and len(R[(H, e)][0]["tot"]) >= 8: return H
    return None
TR = {}
say("\n-- thinning trend: Tg(thinnest film with ≥ 8 continuous) − Tg(h10) [95 % Welch] --")
for e in EPS + ["free"]:
    H = thin(e)
    if H is None or ("h10", e) not in R or H == "h10": continue
    TR[e] = {k: welch(R[(H, e)][0][k], R[("h10", e)][0][k]) for k in OBS}; TR[e]["H"] = H
    say(f"   ε {e:5s} ({H} − h10): " + " | ".join(f"{OBS[k]} {TR[e][k][0]:+.4f} [{TR[e][k][1]:+.4f}, {TR[e][k][2]:+.4f}]" for k in OBS))

# ---------------------------------------------------------------- D: motion (Phase 41 D code)
say("\n-- D. dynamic Tg (τα = 100τ) of h6 films by eps; S1 = lowest 1 bead/σ², rest, all --")
Q, DT, TAU = 7.1, 0.005, 100.0
TS = [0.58] if SMOKE else [0.40, 0.43, 0.46, 0.49, 0.52, 0.55, 0.58]
DS = [1] if SMOKE else list(range(1, 7))
LAYD = ["S1", "rest", "all"]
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
def run_fs(e, s, T):
    o = "smk_a" if SMOKE else f"a_h6_e{e}_s{s}_T{T:.2f}"; d0 = "smoke" if SMOKE else "data"
    fs = sorted(glob.glob(f"{d0}/dump_{o}_b*.gz"))
    if not fs: return None
    cache = f"{d0}/fsb_{o}.npz"
    if os.path.exists(cache) and os.path.getmtime(cache) > max(os.path.getmtime(f) for f in fs):
        d = np.load(cache); return d["t"], d["F"]
    F = []
    for f in fs:
        st, P, A = read_dump(f); z = P[0, :, 2]; n = len(z)
        r = np.empty(n, int); r[np.argsort(z, kind="stable")] = np.arange(n); dbot = (r + 0.5) / A
        M = [dbot < 1, dbot >= 1, np.ones(n, bool)]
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
def fmt(x): return "< grid" if x == -np.inf else ("> grid" if x == np.inf else f"{x:.3f}")
def dyn(data, Ts, seeds, nl, t0, NB=1000):
    def cur(idx): return np.array([np.mean([data[(T, s)].mean(0) for s in idx], 0) for T in Ts])
    C = cur(seeds); tt = [[tau(t0, C[i, j]) for j in range(nl)] for i in range(len(Ts))]
    pt = [tdyn(Ts, [np.log(tt[i][j][0]) for i in range(len(Ts))]) for j in range(nl)]
    Bt = np.empty((NB, nl))
    for b in range(NB):
        Cb = cur(list(rng.choice(seeds, len(seeds))))
        for j in range(nl): Bt[b, j] = tdyn(Ts, [np.log(tau(t0, Cb[i, j])[0]) for i in range(len(Ts))])
    return np.array(pt), Bt, tt
def ci(x):
    f = x[np.isfinite(x)]
    return (np.nan, np.nan) if len(f) < 0.9 * len(x) else tuple(np.percentile(f, [2.5, 97.5]))
DY = {}
for e in EPS:
    data, t0 = {}, None
    for T in TS:
        for s in DS:
            r = run_fs(e, s, T)
            if r is not None: t0 = r[0]; data[(T, s)] = r[1]
    if len(data) == len(TS) * len(DS): DY[e] = dyn(data, TS, DS, 3, t0)
    else: say(f"   ε {e}: {len(data)}/{len(TS) * len(DS)} runs, skipped")
REF = None
TRf = [0.40, 0.43, 0.46, 0.49, 0.53]; ref = {}
for T in TRf:
    for s in range(1, 7):
        c = f"{P35}/fsb_rough_h20_s{s}_T{T:.2f}.npz"
        if os.path.exists(c): d = np.load(c); F = d["F"]; F = F if F.ndim == 3 else F[None]; ref[(T, s)] = F[:, [5]]; t0r = d["t"]
if len(ref) == 30: REF = dyn(ref, TRf, list(range(1, 7)), 1, t0r); lo, hi = ci(REF[1][:, 0]); say(f"   reference 17σ rough interior (Phase 35): {fmt(REF[0][0])} [{lo:.3f}, {hi:.3f}]")
DV = {}
for e in DY:
    pt, Bt, tt = DY[e]
    say(f"   ε {e} τα (pooled, S1/rest/all, * = lower bound): " + "; ".join(f"{T:.2f} " + "/".join(f"{tt[i][j][0]:.0f}{'' if tt[i][j][1] else '*'}" for j in range(3)) for i, T in enumerate(TS)))
    for j, l in enumerate(LAYD):
        lo, hi = ci(Bt[:, j]); sh = (np.nan,) * 3
        if REF is not None and np.isfinite(pt[j]):
            d = Bt[:, j] - REF[1][rng.permutation(len(REF[1])), 0]
            with np.errstate(invalid="ignore"): sh = (pt[j] - REF[0][0],) + ci(d)
        elif REF is not None: sh = (np.inf if pt[j] > 0 else -np.inf, np.nan, np.nan)
        DV[(e, l)] = (pt[j], sh)
        say(f"   ε {e:4s} {l:4s}: {fmt(pt[j])} [{lo:.3f}, {hi:.3f}]   vs 17σ interior {sh[0]:+.3f} [{sh[1]:+.3f}, {sh[2]:+.3f}]")

# ---------------------------------------------------------------- grading
def G(ok): return "PASS" if ok else "FAIL"
if not SMOKE and len(TR) >= 4 and len(DY) == 5 and REF is not None:
    say("\n== Grading (pre-declared, README Phase 44) ==")
    ok1 = all(TR[e]["int"][0] <= 0 for e in TR if e != "free")
    say("E1. ZDS without the substrate term: U_int Tg falls (or is flat) with thinning at every ε, thinnest − h10 ≤ 0: " + ", ".join(f"ε {e} {TR[e]['int'][0]:+.4f}" for e in TR if e != "free") + f" -> {G(ok1)}")
    ok2 = all(e in TR and TR[e]["tot"][1] > 0 for e in ("1.3", "2.0"))
    say("E2. the substrate term carries the rise: total-PE thinnest − h10 lower bound > 0 at ε 1.3 and 2.0: " + ", ".join(f"ε {e} {TR[e]['tot'][0]:+.4f} [{TR[e]['tot'][1]:+.4f}, {TR[e]['tot'][2]:+.4f}]" for e in ("1.3", "2.0") if e in TR) + f" -> {G(ok2)}")
    ok3 = all(e in TR and TR[e]["tot"][2] < 0 for e in ("0.5", "0.78"))
    say("E3. weak substrates are in the ZDS regime even by total PE: thinnest − h10 upper bound < 0 at ε 0.5 and 0.78: " + ", ".join(f"ε {e} {TR[e]['tot'][0]:+.4f} [{TR[e]['tot'][1]:+.4f}, {TR[e]['tot'][2]:+.4f}]" for e in ("0.5", "0.78") if e in TR) + f" -> {G(ok3)}")
    ok4 = "1.0" in TR and abs(TR["1.0"]["tot"][0]) <= 0.015
    say(f"E4. ε 1.0 sits at the crossover: total-PE thinnest − h10 within ±0.015: {TR['1.0']['tot'][0]:+.4f} ({TR['1.0']['H']}) -> {G(ok4)}" if "1.0" in TR else "E4. no ε 1.0 trend -> FAIL")
    a = {e: DV[(e, "all")][1][0] for e in EPS}
    ok5 = a["0.5"] < 0 and a["0.78"] < 0 and a["1.3"] > 0 and a["2.0"] > 0
    say("D1. dynamic whole-film Tg − 17σ interior < 0 at ε 0.5, 0.78 and > 0 at ε 1.3, 2.0: " + ", ".join(f"ε {e} {a[e]:+.3f}" for e in EPS) + f" -> {G(ok5)}")
    rs = [DV[(e, "rest")][0] for e in ("1.0", "1.3", "2.0")]
    ok6 = all(np.isfinite(rs)) and max(rs) - min(rs) <= 0.010
    say(f"D2. cloaking: 'rest' dynamic Tg spans ≤ 0.010 across ε 1.0 / 1.3 / 2.0: " + " / ".join(fmt(x) for x in rs) + f" -> {G(ok6)}")
    s1 = [DV[(e, "S1")][0] for e in ("0.5", "0.78", "1.0", "1.3")]
    ok7 = all(s1[i] < s1[i + 1] or (s1[i] == np.inf and s1[i + 1] == np.inf) for i in range(3))
    say("D3. S1 dynamic Tg rises with ε 0.5 → 1.3 (above-grid counts as highest): " + " < ".join(fmt(x) for x in s1) + f" -> {G(ok7)}")
    ok8 = all(a[e] > 0 and ("h6", e) in R and welch(R[("h6", e)][0]["int"], BULK["int"])[0] < 0 for e in ("1.3", "2.0"))
    say("D4. the ZDS split at 5σ: at ε 1.3 and 2.0 dynamic whole-film Tg is above the interior while U_int film − bulk is below 0: "
        + ", ".join(f"ε {e} dyn {a[e]:+.3f} / U_int {welch(R[('h6', e)][0]['int'], BULK['int'])[0]:+.4f}" for e in ("1.3", "2.0") if ("h6", e) in R) + f" -> {G(ok8)}")

# ---------------------------------------------------------------- figure
fig, ax = plt.subplots(1, 3, figsize=(15, 4.4))
HV = {"h3": 2.7, "h4": 3.4, "h6": 5.0, "h10": 8.0}
cols = {"0.5": "#fdae6b", "0.78": "#e6550d", "1.0": "#9ecae1", "1.3": "#3182bd", "2.0": "#08519c", "free": "#777777"}
for j, k in enumerate(("tot", "int")):
    for e in EPS + ["free"]:
        xs, ys, es = [], [], []
        for H in HS:
            if (H, e) in R:
                w = welch(R[(H, e)][0][k], BULK[k]); xs.append(HV[H]); ys.append(w[0]); es.append(w[0] - w[1])
        if xs: ax[j].errorbar(xs, ys, yerr=es, fmt="o-", color=cols[e], capsize=3, label=f"ε {e}" if e != "free" else "free")
    ax[j].axhline(0, color="k", lw=0.8); ax[j].set_xlabel("film thickness (σ)"); ax[j].legend(fontsize=7, frameon=False)
ax[0].set_ylabel("energy Tg − bulk"); ax[0].set_title("(a) total PE per bead (incl. substrate term)", loc="left", fontsize=9)
ax[1].set_title("(b) U_int = PE − E_ps/2 (polymer-internal)", loc="left", fontsize=9)
ex = [float(e) for e in EPS]
for j, l in enumerate(LAYD):
    ys = [DV[(e, l)][1][0] if (e, l) in DV else np.nan for e in EPS]
    ys = [0.15 if y == np.inf else y for y in ys]
    ax[2].plot(ex, ys, "o-", label=l + (" (0.15 = above grid)" if l == "S1" else ""))
ax[2].axhline(0, color="k", lw=0.8); ax[2].set_xlabel("ε_ps"); ax[2].set_ylabel("dynamic Tg − 17σ interior")
ax[2].set_title("(c) h6 dynamic Tg by region (τα = 100τ)", loc="left", fontsize=9); ax[2].legend(fontsize=7, frameon=False)
fig.tight_layout(); fig.savefig("smoke/zds44_smoke.png" if SMOKE else "figures/zds44.png", dpi=120)
open("smoke/zds44_smoke.out" if SMOKE else "logs/zds44.out", "w").write("\n".join(LOG) + "\n")
