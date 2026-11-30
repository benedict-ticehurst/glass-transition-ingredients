"""Phase 45: desorption of the annealed layer on heating (Kissinger), and first-layer residence times (pre-declared, README Phase 45).
A: excess first-layer beads per σ² Δ(T) = nL(annealed) − nL(reference), per seed (paired), on heating 0.2 -> 1.2 at 4 rates.
   E0 = mean Δ over T 0.25-0.40; T_d from a fit of the seed-mean Δ(T) to E0' / (1 + exp((T − T_d)/w)) on T 0.25-1.2.
   Kissinger: ln(q / T_d²) vs 1/T_d, slope = −E_a (k_B = 1). Bootstrap over seeds (2000).
B: intermittent residence correlation of first-layer membership, φ(t) = (C(t) − f)/(1 − f), C(t) = <h_i(0) h_i(t)>/<h_i(0)>,
   f = layer fraction; τ_res where the seed-mean φ = 1/e (censored if not reached by 1000 τ); Arrhenius over measured T.
Usage: python desorb45.py   (SMOKE=1: smoke files)
"""
import os, gzip
import numpy as np
from scipy.optimize import curve_fit
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

os.chdir(os.path.dirname(os.path.abspath(__file__)))
SMOKE = os.environ.get("SMOKE") == "1"
LOG = []
def say(*a): s = " ".join(str(x) for x in a); print(s); LOG.append(s)
rng = np.random.default_rng(45)
EA = ["0.78", "1.0"]; QS = ["1e-2", "3e-3", "1e-3", "3e-4"]; SEEDS = [1] if SMOKE else list(range(1, 17))
def qeff(q, nev=50, dt=0.01): q = float(q); return 0.01 / (nev * round(0.01 / (q * dt * nev)) * dt)
TG = np.round(np.arange(0.205, 1.196, 0.01), 3)
def curve(f):
    c = np.loadtxt(f, comments="#", ndmin=2); o = np.argsort(c[:, 1]); return np.interp(TG, c[o, 1], c[o, 6])
def hf(e, s, ta, q): return "smoke/heat_smk.dat" if SMOKE else f"data/heat_h6_s{s}_e{e}_t{ta}_q{q}.dat"
say("Phase 45: desorption of the annealed layer on heating, and first-layer residence" + ("   [SMOKE]" if SMOKE else ""))
def sig(T, a, Td, w): return a / (1 + np.exp((T - Td) / w))
def tdfit(D):
    m = TG >= 0.25
    try: p, _ = curve_fit(sig, TG[m], D[m], p0=[max(D[(TG < 0.4) & m].mean(), 1e-3), 0.7, 0.05], bounds=([0, 0.3, 0.005], [1, 1.3, 0.5]), maxfev=5000); return p
    except Exception: return np.array([np.nan] * 3)
A = {}
say("\n-- A. annealed-layer excess on heating: E0 (T 0.25-0.40), fitted T_d and width, per rate [95 % bootstrap over seeds] --")
for e in EA:
    for q in QS:
        D = []
        for s in SEEDS:
            fa, fr = hf(e, s, 4000, q), hf(e, s, 0, q)
            if os.path.exists(fa) and os.path.exists(fr): D.append(curve(fa) - (0 if SMOKE else curve(fr)))
        if not D: continue
        D = np.array(D); e0 = D[:, (TG >= 0.25) & (TG <= 0.40)].mean(1); p = tdfit(D.mean(0))
        bt = np.array([tdfit(D[rng.integers(0, len(D), len(D))].mean(0))[1] for _ in range(300 if SMOKE else 2000)])
        A[(e, q)] = dict(D=D, e0=e0, p=p, bt=bt)
        say(f"   ε {e:4s} q {q:5s}: n {len(D)}, E0 {e0.mean():+.4f} ± {e0.std(ddof=1) / np.sqrt(len(e0)) if len(e0) > 1 else 0:.4f} ({(e0 > 0).sum()}/{len(e0)} +), "
            f"T_d {p[1]:.3f} [{np.nanpercentile(bt, 2.5):.3f}, {np.nanpercentile(bt, 97.5):.3f}], width {p[2]:.3f}")
KI = {}
say("\n-- Kissinger: ln(q/T_d²) vs 1/T_d --")
for e in EA:
    qs = [q for q in QS if (e, q) in A]
    if len(qs) < 3: continue
    x = np.array([qeff(q) for q in qs]); Td = np.array([A[(e, q)]["p"][1] for q in qs])
    sl = np.polyfit(1 / Td, np.log(x / Td ** 2), 1)[0]
    B = np.array([A[(e, q)]["bt"] for q in qs]).T
    bs = np.array([np.polyfit(1 / b, np.log(x / b ** 2), 1)[0] if np.all(np.isfinite(b)) else np.nan for b in B])
    KI[e] = (-sl, np.nanpercentile(-bs, [2.5, 97.5]))
    say(f"   ε {e}: E_a = {-sl:.2f} [{KI[e][1][0]:.2f}, {KI[e][1][1]:.2f}] (ε units); T_d by rate " + ", ".join(f"{q} {t:.3f}" for q, t in zip(qs, Td)))

# ---------------------------------------------------------------- B: residence
say("\n-- B. first-layer residence time τ_res (φ = 1/e; > = censored at 1000 τ) --")
EB = ["0.78", "1.3", "2.0"]; TB = ["0.7", "0.8", "0.9", "1.0", "1.1", "1.2"]; SB = [1] if SMOKE else [1, 2, 3, 4]
def read_ids(f):
    fr, cur, mode = [], None, None
    with gzip.open(f, "rt") as h:
        for l in h:
            if l.startswith("ITEM: ATOMS"): mode = "a"; cur = []; fr.append(cur); continue
            if l.startswith("ITEM:"): mode = None; continue
            if mode == "a": cur.append(int(l))
    return fr
def npoly(log):
    import re
    m = re.findall(r"with (\d+) atoms", open(log).read()); return int(m[-1]) - 1536
def phi(f, log, maxlag=1000, every=10):
    fr = read_ids(f); N = npoly(log); nmax = max(max(x) for x in fr if x) + 1
    H = np.zeros((len(fr), nmax), bool)
    for i, x in enumerate(fr): H[i, x] = True
    fpar = H.sum(1).mean() / N; L = min(maxlag, len(fr) - 1); C = np.zeros(L + 1); n = 0
    for o in range(0, len(fr) - L, every):
        h0 = H[o]; C += (H[o:o + L + 1] & h0).sum(1) / h0.sum(); n += 1
    return (C / n - fpar) / (1 - fpar)
RS = {}
for e in EB:
    row = []
    for T in TB:
        P = []
        for s in SB:
            o = f"smk_e1.3_T0.8" if SMOKE else f"h6_s{s}_e{e}_T{T}"; f = f"{'smoke' if SMOKE else 'data'}/res_{o}.gz"
            lg = "smoke/log.resid" if SMOKE else f"logs/log.res_{o}"
            if os.path.exists(f): P.append(phi(f, lg, maxlag=10 if SMOKE else 1000))
        if not P: row.append(f"T {T} —"); continue
        m = min(len(p) for p in P); ph = np.mean([p[:m] for p in P], 0); t = np.arange(m) * 1.0
        i = np.where(ph < np.exp(-1))[0]
        tr = (np.interp(np.exp(-1), ph[i[0] - 1:i[0] + 1][::-1], t[i[0] - 1:i[0] + 1][::-1]), True) if len(i) and i[0] > 0 else (t[-1], False)
        RS[(e, T)] = (tr, ph); row.append(f"T {T} {'' if tr[1] else '>'}{tr[0]:.0f}τ")
    say(f"   ε {e:4s}: " + ", ".join(row))
EAR = {}
for e in EB:
    pts = [(float(T), RS[(e, T)][0][0]) for T in TB if (e, T) in RS and RS[(e, T)][0][1]]
    if len(pts) >= 3:
        x = np.array(pts); EAR[e] = np.polyfit(1 / x[:, 0], np.log(x[:, 1]), 1)[0]
        say(f"   ε {e}: Arrhenius E_a (from {len(pts)} T) = {EAR[e]:.2f}")

def G(ok): return "PASS" if ok else "FAIL"
if not SMOKE and all((e, q) in A for e in EA for q in QS) and "0.78" in EAR:
    say("\n== Grading (pre-declared, README Phase 45) ==")
    a = A[("0.78", "1e-3")]["e0"]; b = A[("1.0", "1e-3")]["e0"]
    lb = b.mean() - 2.131 * b.std(ddof=1) / np.sqrt(len(b))
    say(f"A1. annealing grows the layer (q 1e-3 glasses): ε 0.78 E0 ≥ +0.015 with ≥ 12/16 + ({a.mean():+.4f}, {(a > 0).sum()}/16); ε 1.0 lower bound > 0 ({b.mean():+.4f}, lower {lb:+.4f}) -> {G(a.mean() >= 0.015 and (a > 0).sum() >= 12 and lb > 0)}")
    d = A[("0.78", "1e-2")]["bt"] - A[("0.78", "3e-4")]["bt"]; dd = A[("0.78", "1e-2")]["p"][1] - A[("0.78", "3e-4")]["p"][1]
    say(f"A2. desorption is rate dependent: T_d(1e-2) − T_d(3e-4) at ε 0.78 lower bound > 0: {dd:+.3f} [{np.nanpercentile(d, 2.5):+.3f}, {np.nanpercentile(d, 97.5):+.3f}] -> {G(np.nanpercentile(d, 2.5) > 0)}")
    t = A[("0.78", "1e-3")]["p"][1]
    say(f"A3. T_d at q 1e-3, ε 0.78, in [0.50, 0.80] (Phases 15/39 lose the excess by 0.80): {t:.3f} -> {G(0.50 <= t <= 0.80)}")
    r = KI["0.78"][0] / EAR["0.78"] if "0.78" in KI else np.nan
    say(f"A4. one process: Kissinger E_a / residence E_a at ε 0.78 in [0.5, 2]: {KI.get('0.78', (np.nan,))[0]:.2f} / {EAR['0.78']:.2f} = {r:.2f} -> {G(0.5 <= r <= 2)}")
    ok5 = all(A[("1.0", q)]["p"][1] > A[("0.78", q)]["p"][1] for q in QS)
    say(f"A5. T_d(ε 1.0) > T_d(ε 0.78) at every rate: " + ", ".join(f"{q} {A[('1.0', q)]['p'][1]:.3f} vs {A[('0.78', q)]['p'][1]:.3f}" for q in QS) + f" -> {G(ok5)}")
    ok6 = all(RS[("0.78", T)][0][0] < RS[("1.3", T)][0][0] < RS[("2.0", T)][0][0] or (not RS[("2.0", T)][0][1] and RS[("0.78", T)][0][0] < RS[("1.3", T)][0][0]) for T in TB if all((e, T) in RS for e in EB))
    say(f"B1. residence grows with ε at every T (censored ε 2.0 counts as longest): -> {G(ok6)}")
    if "2.0" in EAR:
        rr = EAR["2.0"] / EAR["0.78"]
        say(f"B2. residence E_a(2.0) / E_a(0.78) in [1.5, 4]: {EAR['2.0']:.2f} / {EAR['0.78']:.2f} = {rr:.2f} -> {G(1.5 <= rr <= 4)}")
    else:
        pts = [(float(T), RS[("2.0", T)][0][0]) for T in TB if ("2.0", T) in RS and RS[("2.0", T)][0][1]]
        say(f"B2. residence E_a(2.0) / E_a(0.78) in [1.5, 4]: ε 2.0 has only {len(pts)} uncensored T (≥ 3 pre-declared) -> FAIL (not measurable as registered)")
        if len(pts) == 2:
            (T1, t1), (T2, t2) = pts; e2 = np.log(t1 / t2) / (1 / T1 - 1 / T2)
            say(f"    post hoc, 2-point E_a(2.0) = {e2:.2f} (T {T1}-{T2}; τ at 1.1 is near the 1000τ ceiling), ratio {e2 / EAR['0.78']:.2f}")

fig, ax = plt.subplots(1, 3, figsize=(15, 4.4))
cq = {"1e-2": "#fdae6b", "3e-3": "#e6550d", "1e-3": "#3182bd", "3e-4": "#08519c"}
for e, ls in (("0.78", "-"), ("1.0", "--")):
    for q in QS:
        if (e, q) in A: ax[0].plot(TG, A[(e, q)]["D"].mean(0), ls, color=cq[q], label=f"ε {e} q {q}")
ax[0].axhline(0, color="k", lw=0.8); ax[0].set_xlabel("T (heating)"); ax[0].set_ylabel("excess first-layer beads per σ² (ann − ref)")
ax[0].set_title("(a) loss of the annealed excess on heating", loc="left", fontsize=9); ax[0].legend(fontsize=6, frameon=False, ncol=2)
for e, m in (("0.78", "o"), ("1.0", "s")):
    qs = [q for q in QS if (e, q) in A]
    if qs:
        Td = np.array([A[(e, q)]["p"][1] for q in qs]); ax[1].plot(1 / Td, np.log(np.array([qeff(q) for q in qs]) / Td ** 2), m + "-", label=f"ε {e}" + (f", E_a {KI[e][0]:.1f}" if e in KI else ""))
ax[1].set_xlabel("1 / T_d"); ax[1].set_ylabel("ln(q / T_d²)"); ax[1].set_title("(b) Kissinger plot", loc="left", fontsize=9); ax[1].legend(fontsize=7, frameon=False)
for e, c in zip(EB, ("#e6550d", "#3182bd", "#08519c")):
    pts = [(1 / float(T), np.log(RS[(e, T)][0][0]), RS[(e, T)][0][1]) for T in TB if (e, T) in RS]
    for x, y, ok in pts: ax[2].plot(x, y, "o", color=c, mfc=c if ok else "white")
    if pts: ax[2].plot([p[0] for p in pts], [p[1] for p in pts], "-", color=c, label=f"ε {e}" + (f", E_a {EAR[e]:.1f}" if e in EAR else ""))
ax[2].set_xlabel("1 / T"); ax[2].set_ylabel("ln τ_res"); ax[2].set_title("(c) first-layer residence (open = censored)", loc="left", fontsize=9); ax[2].legend(fontsize=7, frameon=False)
fig.tight_layout(); fig.savefig("smoke/desorb45_smoke.png" if SMOKE else "figures/desorb45.png", dpi=120)
open("smoke/desorb45_smoke.out" if SMOKE else "logs/desorb45.out", "w").write("\n".join(LOG) + "\n")
