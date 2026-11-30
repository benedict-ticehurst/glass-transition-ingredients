"""Phase 41: confirmation of Phase 40 (2.7σ / 3.4σ films on rough ε 1.3 above bulk by energy). N = 50 throughout.
  A box:    fresh h3 / h4 films in a 60×60σ² box, seeds 1-8, ε 1.3, q 1e-3   vs Phase 40's 30σ films and Phase 29 bulk
  B rate:   Phase 40 films (seeds 1-12) at q 3e-4, paired with their q 1e-3 runs; bulk = Phase 30's 16 melts (v1) at both rates
  C ε 2.0:  Phase 40 films (seeds 1-24) at ε 2.0, paired with ε 1.3
  D motion: Phase 40 films (seeds 1-6), isothermal τα runs (Phase 36 schedule), T 0.43-0.58; layers by bead-count height
            above the crystal: S1 = lowest 1 bead per σ² (≈ 1σ), rest = the others, all = every bead. Dynamic Tg where
            pooled τα = 100τ; reference = Phase 35's 17σ rough-film interior (cached Fs, seeds 1-6), and Phase 36's 5σ
            ε 0.78 whole film for context. Bootstrap over seeds.
Energy Tg: baseline hinge (Phases 28-40 code, exec'd from ../phase32-box/box.py), 4 alternative methods, pooled curves.
Continuity guard: Phase 26 rule (any empty 5×5σ² cell), cells scaled to the box.
Usage: python confirm41.py      (SMOKE=1: smoke/ outputs, mechanics only)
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
ns = {"np": np, "stats": stats, "rng": np.random.default_rng(41), "NBOOT": 1000, "os": os}
exec(src[src.index("TC = np.round"):src.index("# ---------------------------------------------------------------- data")], ns)
hinge, METHODS, BASE, curve, hinge_pooled, welch, coverage, pci = (ns[k] for k in ("hinge", "METHODS", "BASE", "curve", "hinge_pooled", "welch", "coverage", "pci"))
rng = np.random.default_rng(41)
P29, P30, P35, P36, P40 = "../phase29-bulkmelts", "../phase30-rate", "../phase35-dyntg/data", "../phase36-dyn5/data", "../phase40-thin3"
DD = "smoke/data" if SMOKE else "data"
LOG = []
def say(*a):
    s = " ".join(str(x) for x in a); print(s); LOG.append(s)
def g(f): return f.replace("/cool_", "/glass_").replace(".dat", ".data")
def tci(d):
    d = np.asarray(d); hw = stats.t.ppf(0.975, len(d) - 1) * d.std(ddof=1) / np.sqrt(len(d)); return d.mean(), d.mean() - hw, d.mean() + hw
def load(fs, L):
    """continuous runs only: {tag: array}, dewetted list, missing count"""
    ok, bad, miss = {}, [], 0
    for tag, f in fs:
        if not (os.path.exists(f) and os.path.exists(g(f))): miss += 1; continue
        n0, cv = coverage(g(f), L)
        if n0 > 0: bad.append((tag, n0, cv))
        else: ok[tag] = np.loadtxt(f, ndmin=2)
    return ok, bad, miss
E = 6  # rough files: total PE per polymer bead; pair E = 7
def tgE(d, col=E, mn=BASE): return METHODS[mn](d[:, 1], d[:, col])
say("Phase 41: confirmation of Phase 40 (thin films on rough ε 1.3)" + ("   [SMOKE: mechanics only]" if SMOKE else ""))

# ---------------------------------------------------------------- bulk references
B13 = [[np.loadtxt(f"{P29}/data/cool_m{m}_v{v}.dat", ndmin=2) for v in (1, 2)] for m in range(1, 17)]
def bulk_tg(col=5, mn=BASE): return np.array([np.mean([METHODS[mn](d[:, 1], d[:, col]) for d in p]) for p in B13])
def bulk_pooled(col=5):
    C = np.array([np.mean([curve(d, col, "E") for d in p], 0) for p in B13])
    return hinge_pooled(C.mean(0)[None])[0], hinge_pooled(C[rng.integers(0, len(C), (1000, len(C)))].mean(1))
BE, BP = bulk_tg(5), bulk_tg(6)
say(f"bulk (Phase 29, q 1e-3): energy {BE.mean():.4f}, pair E {BP.mean():.4f}")

def arm_vs_bulk(runs, label, col=E, bcol=5):
    a = np.array([tgE(d, col) for d in runs.values()]); b = bulk_tg(bcol); w = welch(a, b)
    C = np.array([curve(d, col, "E") for d in runs.values()]); pb = bulk_pooled(bcol)
    p0 = hinge_pooled(C.mean(0)[None])[0]; pbt = hinge_pooled(C[rng.integers(0, len(C), (1000, len(C)))].mean(1)); lo, hi = pci(pbt - pb[1])
    mv = [np.mean([tgE(d, col, mn) for d in runs.values()]) - bulk_tg(bcol, mn).mean() for mn in METHODS]
    sg = "all > 0" if min(mv) > 0 else "all < 0" if max(mv) < 0 else "mixed"
    say(f"   {label:28s} {w[0]:+.4f} [{w[1]:+.4f}, {w[2]:+.4f}] (n {len(a)}, sd {a.std(ddof=1):.3f}) | pooled {p0 - pb[0]:+.4f} [{lo:+.4f}, {hi:+.4f}] | {sg}")
    return dict(w=w, pool=(p0 - pb[0], lo, hi), a=a, sg=sg)

R = {}
# ---------------------------------------------------------------- A: 60σ box
say("\n-- A. 60 × 60σ² box (fresh films, ε 1.3, q 1e-3): energy Tg − bulk; vs Phase 40's 30σ films --")
P40F = {}
for H in (3, 4):
    P40F[H], _, _ = load([(f"s{s}", f"{P40}/data/cool_h{H}_s{s}_e1.3_r1e-3.dat") for s in range(1, 25)], 30)
    seeds = [99] if SMOKE else range(1, 9)
    rate = "1e-2" if SMOKE else "1e-3"
    ok, bad, miss = load([(f"s{s}", f"{DD}/cool_L60_h{H}_s{s}_e1.3_r{rate}.dat") for s in seeds], 60)
    say(f"   h{H} L60: {len(ok)} continuous, {len(bad)} dewetted" + (f", {miss} missing" if miss else "") + ("" if not bad else " (" + ", ".join(f"{t} empty {n} cv {c:.2f}" for t, n, c in bad) + ")"))
    R[("A", H, "bad")] = len(bad) + miss
    if len(ok) >= 2:
        R[("A", H)] = arm_vs_bulk(ok, f"h{H} L60 energy")
        r30 = arm_vs_bulk(P40F[H], f"h{H} L30 energy (Phase 40)")
        d = welch(R[("A", H)]["a"], r30["a"]); R[("A", H, "d")] = d
        say(f"   {'':28s} L60 − L30 {d[0]:+.4f} [{d[1]:+.4f}, {d[2]:+.4f}]")

# ---------------------------------------------------------------- B: slower cooling
say("\n-- B. q 3e-4 vs 1e-3 (paired by seed; bulk paired by melt, Phase 30 v1) --")
BR = {r: np.array([tgE(np.loadtxt(f"{P29}/data/cool_m{m}_v1.dat" if r == "1e-3" else f"{P30}/data/cool_m{m}_v1_r3e-4.dat", ndmin=2), 5) for m in range(1, 17)]) for r in ("1e-3", "3e-4")}
dB = BR["3e-4"] - BR["1e-3"]; mB = tci(dB)
say(f"   bulk rate shift (3e-4 − 1e-3): {mB[0]:+.4f} [{mB[1]:+.4f}, {mB[2]:+.4f}]; bulk at 3e-4 {BR['3e-4'].mean():.4f}")
for H in (3, 4):
    if SMOKE: break
    slow, _, _ = load([(f"s{s}", f"{DD}/cool_h{H}_s{s}_e1.3_r3e-4.dat") for s in range(1, 13)], 30)
    common = [t for t in slow if t in P40F[H]]
    if len(common) < 2: continue
    ds = np.array([tgE(slow[t]) - tgE(P40F[H][t]) for t in common]); a3 = np.array([tgE(slow[t]) for t in common])
    w3 = welch(a3, BR["3e-4"]); mf = tci(ds)
    # change of (film − bulk) with rate: film shift − bulk shift, bootstrap over seeds and melts
    bt = np.array([ds[rng.integers(0, len(ds), len(ds))].mean() - dB[rng.integers(0, 16, 16)].mean() for _ in range(10000)])
    ch = (ds.mean() - dB.mean(), *pci(bt))
    R[("B", H)] = dict(w3=w3, ch=ch)
    say(f"   h{H} (n {len(common)}): film shift {mf[0]:+.4f} [{mf[1]:+.4f}, {mf[2]:+.4f}] | film − bulk at 3e-4 {w3[0]:+.4f} [{w3[1]:+.4f}, {w3[2]:+.4f}]"
        f" | change of film − bulk {ch[0]:+.4f} [{ch[1]:+.4f}, {ch[2]:+.4f}]")

# ---------------------------------------------------------------- C: ε 2.0
say("\n-- C. ε 2.0 vs ε 1.3 (paired by seed, q 1e-3) --")
for H in (3, 4):
    if SMOKE: break
    e2, bad, miss = load([(f"s{s}", f"{DD}/cool_h{H}_s{s}_e2.0_r1e-3.dat") for s in range(1, 25)], 30)
    if len(e2) < 2: continue
    r2 = arm_vs_bulk(e2, f"h{H} ε 2.0 energy")
    rp = arm_vs_bulk(e2, f"h{H} ε 2.0 pair E", col=7, bcol=6)
    common = [t for t in e2 if t in P40F[H]]
    d = tci([tgE(e2[t]) - tgE(P40F[H][t]) for t in common])
    R[("C", H)] = dict(r2=r2, d=d, n=len(common), bad=len(bad) + miss)
    say(f"   {'':28s} ε 2.0 − ε 1.3 paired (n {len(common)}): {d[0]:+.4f} [{d[1]:+.4f}, {d[2]:+.4f}]; excluded {len(bad)}, missing {miss}")

# ---------------------------------------------------------------- D: dynamics
say("\n-- D. dynamic Tg (τα = 100τ), layers by bead-count height above the crystal --")
Q, DT, TAU = 7.1, 0.005, 100.0
TS = [0.58] if SMOKE else [0.43, 0.46, 0.49, 0.52, 0.55, 0.58]
SEEDS = [1] if SMOKE else list(range(1, 7))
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
def run_fs(H, s, T):
    o = f"rough_{H}_s{s}_T{T:.2f}"; fs = sorted(glob.glob(f"{DD}/dump_{o}_b*.gz"))
    if not fs: return None
    cache = f"{DD}/fsb_{o}.npz"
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
def dyn(data, Ts, seeds, nl, NB=1000):
    """data[(T, s)] = F (blocks, layers, frames) -> point Tg per layer, bootstrap (NB, layers), tau table"""
    def cur(idx): return np.array([np.mean([data[(T, s)].mean(0) for s in idx], 0) for T in Ts])
    C = cur(seeds); tt = [[tau(T0, C[i, j]) for j in range(nl)] for i in range(len(Ts))]
    pt = [tdyn(Ts, [np.log(tt[i][j][0]) for i in range(len(Ts))]) for j in range(nl)]
    Bt = np.empty((NB, nl))
    for b in range(NB):
        Cb = cur(list(rng.choice(seeds, len(seeds))))
        for j in range(nl): Bt[b, j] = tdyn(Ts, [np.log(tau(T0, Cb[i, j])[0]) for i in range(len(Ts))])
    return np.array(pt), Bt, tt
def ci(x):
    f = x[np.isfinite(x)]
    return (np.nan, np.nan) if len(f) < 0.9 * len(x) else tuple(np.percentile(f, [2.5, 97.5]))
DY, T0 = {}, None
for H in ("h3", "h4"):
    data = {}
    for T in TS:
        for s in SEEDS:
            r = run_fs(H, s, T)
            if r is not None: T0 = r[0]; data[(T, s)] = r[1]
    if len(data) == len(TS) * len(SEEDS): DY[H] = dyn(data, TS, SEEDS, 3)
    else: say(f"   {H}: {len(data)}/{len(TS) * len(SEEDS)} runs, skipped")
# reference: Phase 35 17σ rough interior (layer 'int' = index 5 in its rough layer list), seeds 1-6, T 0.40-0.53
REF = {}
TR = [0.40, 0.43, 0.46, 0.49, 0.53]
ref = {}
for T in TR:
    for s in range(1, 7):
        c = f"{P35}/fsb_rough_h20_s{s}_T{T:.2f}.npz"
        if os.path.exists(c):
            d = np.load(c); F = d["F"]; F = F if F.ndim == 3 else F[None]; ref[(T, s)] = F[:, [5]]; T0r = d["t"]
if len(ref) == len(TR) * 6 and T0 is not None:
    T0s, T0 = T0, T0r; REF["int"] = dyn(ref, TR, list(range(1, 7)), 1); T0 = T0s
# context: Phase 36 5σ ε 0.78 whole film ('all' = index 5), seeds 1-6 + 31-36, T 0.37-0.53
ctx = {}
for T in (0.37, 0.40, 0.43, 0.46, 0.49, 0.53):
    for s in list(range(1, 7)) + list(range(31, 37)):
        c = f"{P36}/fsb_rough_h6_s{s}_T{T:.2f}.npz"
        if os.path.exists(c): d = np.load(c); ctx[(T, s)] = d["F"][:, [5]]; T0c = d["t"]
if len(ctx) == 72 and T0 is not None:
    T0s, T0 = T0, T0c; REF["h6all"] = dyn(ctx, [0.37, 0.40, 0.43, 0.46, 0.49, 0.53], list(range(1, 7)) + list(range(31, 37)), 1); T0 = T0s
for k, lab in (("int", "17σ rough interior (Phase 35)"), ("h6all", "5σ ε 0.78 whole film (Phase 36)")):
    if k in REF: lo, hi = ci(REF[k][1][:, 0]); say(f"   reference {lab}: {fmt(REF[k][0][0])} [{lo:.3f}, {hi:.3f}]")
def vs_ref(H, j):
    pt, Bt, _ = DY[H]; rp, rb, _ = REF["int"]
    d = Bt[:, j] - rb[rng.permutation(len(rb)), 0]
    with np.errstate(invalid="ignore"): lo, hi = ci(d)
    return pt[j] - rp[0], lo, hi
for H in DY:
    pt, Bt, tt = DY[H]
    say(f"   {H} τα (pooled): " + "; ".join(f"T {T:.2f} " + "/".join(f"{tt[i][j][0]:.0f}{'' if tt[i][j][1] else '*'}" for j in range(3)) for i, T in enumerate(TS)) + "   (S1/rest/all, * = lower bound)")
    for j, l in enumerate(LAYD):
        lo, hi = ci(Bt[:, j]); sh = vs_ref(H, j) if "int" in REF and np.isfinite(pt[j]) else (np.nan,) * 3
        say(f"   {H} {l:4s}: {fmt(pt[j])} [{lo:.3f}, {hi:.3f}]   vs 17σ interior {sh[0]:+.3f} [{sh[1]:+.3f}, {sh[2]:+.3f}]")

# ---------------------------------------------------------------- grading
if not SMOKE:
    say("\n== Grading (pre-declared, README Phase 41) ==")
    G = lambda c: "PASS" if c else "FAIL"
    if all(("A", H) in R for H in (3, 4)):
        c = all(R[("A", H, "bad")] <= 1 for H in (3, 4)) and R[("A", 3)]["w"][1] > 0 and all(abs(R[("A", H, "d")][0]) <= 0.015 for H in (3, 4))
        say(f"P1. box: ≤ 1/8 excluded per thickness ({R[('A', 3, 'bad')]}, {R[('A', 4, 'bad')]}); h3 L60 lower bound > 0 ({R[('A', 3)]['w'][1]:+.4f}); "
            f"|L60 − L30| ≤ 0.015 (h3 {R[('A', 3, 'd')][0]:+.4f}, h4 {R[('A', 4, 'd')][0]:+.4f}) -> {G(c)}")
    if all(("B", H) in R for H in (3, 4)):
        c = all(abs(R[("B", H)]["ch"][0]) <= 0.015 for H in (3, 4)) and R[("B", 3)]["w3"][1] > 0
        say(f"P2. rate: change of film − bulk within ±0.015 (h3 {R[('B', 3)]['ch'][0]:+.4f}, h4 {R[('B', 4)]['ch'][0]:+.4f}); h3 at 3e-4 lower bound > 0 ({R[('B', 3)]['w3'][1]:+.4f}) -> {G(c)}")
    if all(("C", H) in R for H in (3, 4)):
        c = all(abs(R[("C", H)]["d"][0]) <= 0.015 for H in (3, 4)) and R[("C", 3)]["r2"]["w"][1] > 0
        say(f"P3. ε 2.0: paired ε 2.0 − ε 1.3 within ±0.015 (h3 {R[('C', 3)]['d'][0]:+.4f}, h4 {R[('C', 4)]['d'][0]:+.4f}); h3 ε 2.0 − bulk lower bound > 0 ({R[('C', 3)]['r2']['w'][1]:+.4f}) -> {G(c)}")
    if all(H in DY for H in ("h3", "h4")) and "int" in REF:
        s1 = [vs_ref(H, 0) for H in ("h3", "h4")]
        say(f"P4. motion, adsorbed layer: S1 ≥ +0.04 above the 17σ interior at both: h3 {s1[0][0]:+.3f}, h4 {s1[1][0]:+.3f} -> {G(all(np.isfinite(x[0]) and x[0] >= 0.04 for x in s1))}")
        a3, a4 = vs_ref("h3", 2), vs_ref("h4", 2)
        say(f"P5. motion, whole film: h3 above the 17σ interior (point > 0): {a3[0]:+.3f} [{a3[1]:+.3f}, {a3[2]:+.3f}]; h4 within ±0.03: {a4[0]:+.3f} [{a4[1]:+.3f}, {a4[2]:+.3f}] -> "
            f"{G(np.isfinite(a3[0]) and a3[0] > 0 and np.isfinite(a4[0]) and abs(a4[0]) <= 0.03)}")
        r4 = vs_ref("h4", 1); fin = np.isfinite(DY["h4"][0][1])
        below = (DY["h4"][0][1] == -np.inf) or (fin and np.isfinite(r4[2]) and r4[2] < 0)
        say(f"P6. motion, the rest of the 3.4σ film is below the 17σ interior (upper bound < 0, or below the grid): {fmt(DY['h4'][0][1])}, {r4[0]:+.3f} [{r4[1]:+.3f}, {r4[2]:+.3f}] -> {G(below)}")

# ---------------------------------------------------------------- figure
fig, ax = plt.subplots(1, 3, figsize=(15, 4.4))
a = ax[0]; xs, labs = 0, []
for key, lab in [(("A", 3), "h3 L60"), (("A", 4), "h4 L60"), (("C", 3), "h3 ε2.0"), (("C", 4), "h4 ε2.0"), (("B", 3), "h3 q3e-4"), (("B", 4), "h4 q3e-4")]:
    if key not in R: continue
    w = R[key]["w"] if key[0] == "A" else (R[key]["r2"]["w"] if key[0] == "C" else R[key]["w3"])
    a.errorbar(xs, w[0], yerr=[[w[0] - w[1]], [w[2] - w[0]]], fmt="o", color="#2a6fb0" if "3" in lab[:2] else "#7a5aa6", capsize=3); labs.append(lab); xs += 1
a.axhline(0, color="k", lw=0.8); a.set_xticks(range(len(labs)), labs, fontsize=8); a.set_ylabel("energy Tg − bulk (95 %)")
a.axhline(0.039, color="#2a6fb0", ls=":", lw=1); a.axhline(0.021, color="#7a5aa6", ls=":", lw=1)
a.set_title("(a) energy Tg − bulk; dotted = Phase 40 (30σ, ε 1.3, q 1e-3)", loc="left", fontsize=9)
for i, H in enumerate(("h3", "h4")):
    if H not in DY: continue
    a = ax[1 + i]; tt = DY[H][2]
    for j, (l, c) in enumerate(zip(LAYD, ("#2a6fb0", "#c4622d", "k"))):
        a.plot(TS, [tt[k][j][0] for k in range(len(TS))], "o-", color=c, label=l)
    if "int" in REF: a.axvline(REF["int"][0][0], color="grey", ls="--", lw=1, label="17σ interior Tg_dyn")
    a.axhline(100, color="k", lw=0.8); a.set_yscale("log"); a.set_xlabel("T"); a.set_ylabel("τα (pooled; 500 = bound)")
    a.set_title(f"({'bc'[i]}) {H} on ε 1.3: τα by region", loc="left", fontsize=9); a.legend(fontsize=7, frameon=False)
fig.tight_layout(); fig.savefig("smoke/confirm41_smoke.png" if SMOKE else "figures/confirm41.png", dpi=120)
open("smoke/confirm41_smoke.out" if SMOKE else "logs/confirm41.out", "w").write("\n".join(LOG) + "\n")
