"""Phase 38: N = 1000 films (h = 6 build, 60 x 60 sigma^2, 18 chains x 1000) vs Phase 32's N = 50 films in the same box.
Validation (pre-declared, README): chains rebuilt from bonds in every snapshot (chains.py), MSID(n) = <R^2(n)>/n.
  V1 topology; V2 short scales vs Phase 32's N = 50 films; V3 stationarity (last 2 vs previous 2 snapshots).
Tg: identical fits to Phases 28-37 (from ../phase32-box/box.py: baseline hinge T <= 0.8 + 4 alternatives, pooled curves).
  N1000 - N50 (Welch, per run), film - bulk (N = 50 bulk: Phase 29; N = 1000 bulk: Phase 37), substrate effect
  rough - free at each N, continuity guard (Phase 26/32 rule), adsorbed energy per bead at T = 0.44.
Usage: python film38.py      (STANDIN=1: Phase 32's films stand in for N = 1000 and smoke snapshots for validation)
"""
import os, glob, re
import numpy as np
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import chains as C

os.chdir(os.path.dirname(os.path.abspath(__file__)))
STANDIN = os.environ.get("STANDIN") == "1"
P32, P29, P37 = "../phase32-box", "../phase29-bulkmelts", "../phase37-longN"
src = open(f"{P32}/box.py").read()
ns = {"np": np, "stats": stats, "rng": np.random.default_rng(38), "NBOOT": 1000}
exec(src[src.index("TC = np.round"):src.index("# ---------------------------------------------------------------- data")], ns)
TC, METHODS, BASE, hinge_pooled, curve, pci, welch, coverage = (ns[k] for k in
    ("TC", "METHODS", "BASE", "hinge_pooled", "curve", "pci", "welch", "coverage"))
rng = np.random.default_rng(38); NB = 1000
LOG = []
def say(*a):
    s = " ".join(str(x) for x in a); print(s); LOG.append(s)
SEEDS = range(1, 9)
say("Phase 38: N = 1000 films (60σ box, h6 build) vs N = 50 (Phase 32)" + ("   [STANDIN]" if STANDIN else ""))

# ---------------------------------------------------------------- validation
NS = np.unique(np.round(np.logspace(0, np.log10(999), 45)).astype(int))
def msid(fn, nmax=None):
    d = C.read_data(fn); ch = C.chains(d["ids"], d["bonds"]); N = len(ch[0]); lens = {len(c) for c in ch}
    idx = np.empty(d["ids"].max() + 1, int); idx[d["ids"]] = np.arange(len(d["ids"]))
    P = np.array([C.unwrap_chain(d["pos"][idx[c]], d["L"]) for c in ch])
    n_ = NS[NS < (nmax or N)]
    pc = np.array([np.mean(np.sum((P[:, n:] - P[:, :-n]) ** 2, -1), 1) / n for n in n_]).T          # (chains, n)
    ree = P[:, -1] - P[:, 0]
    return dict(v=pc.mean(0), pc=pc, n=n_, nc=len(ch), lens=lens, rxy=np.mean(np.sum(ree[:, :2] ** 2, -1)), rz=np.mean(ree[:, 2] ** 2))
REF = [msid(f"{P32}/data/equil_L60_h6_s{s}.data") for s in SEEDS]
ref = np.mean([r["v"] for r in REF], 0); nref = REF[0]["n"]
say(f"reference: Phase 32 N = 50 films (8), MSID at n = 5, 20, 40: " + ", ".join(f"{ref[np.argmin(abs(nref - n))]:.3f}" for n in (5, 20, 40)))
SN = {}
for s in (["sm"] if STANDIN else SEEDS):
    dd = "smoke" if STANDIN else "data"
    fs = sorted(glob.glob(f"{dd}/snap_s{s}_*.data" if not STANDIN else f"{dd}/snap_sm_*.data"), key=lambda x: int(re.search(r"_(\d+)\.data$", x).group(1)))
    if fs: SN[s] = [msid(f) for f in fs]
BINS = [(5, 30), (30, 100), (100, 300), (300, 1000)]
def binmean(v, n, lo, hi): m = (n >= lo) & (n < hi); return v[m].mean()
VAL = {}
if SN:
    K = min(len(v) for v in SN.values()); n = SN[next(iter(SN))][0]["n"]
    topo = all(r["lens"] == {1000} and r["nc"] == 18 for v in SN.values() for r in v) if not STANDIN else all(len(r["lens"]) == 1 for v in SN.values() for r in v)
    mc = [np.mean([SN[s][k]["v"] for s in SN], 0) for k in range(K)]
    say(f"\n-- chain statistics: {len(SN)} films, {K} snapshots each --")
    say("   snap " + "".join(f"  n {lo}–{hi - 1}" for lo, hi in BINS) + "   Ree²_xy  Ree²_z (per bond)")
    for k in range(K):
        say(f"   {k:4d} " + "".join(f"{binmean(mc[k], n, lo, hi):10.3f}" for lo, hi in BINS)
            + f"   {np.mean([SN[s][k]['rxy'] for s in SN]) / 999:.3f}  {np.mean([SN[s][k]['rz'] for s in SN]) / 999:.4f}")
    for s in SN:
        lg = f"logs/log.equil_s{s}"
        if os.path.exists(lg):
            acc, last = 0, None
            for l in open(lg):
                if re.match(r"^\s+\d+\s+[\d.]+\s+", l): last = l.split()
                if l.startswith("Loop time") and last is not None and len(last) == 7: acc += int(last[5]); last = None
            say(f"   film s{s}: accepted swaps {acc} ({acc / 18:.1f} per chain)")
    if K >= 4:
        last = np.mean(mc[-2:], 0); prev = np.mean(mc[-4:-2], 0)
        say("\n== Validation (pre-declared) ==")
        VAL["V1"] = topo
        say(f"V1 topology: every snapshot 18 linear chains of 1000 -> {'PASS' if topo else 'FAIL'}")
        m = (n >= 5) & (n < 50); dev = np.max(np.abs(last[m] / np.interp(n[m], nref, ref) - 1)); VAL["V2"] = dev <= 0.03
        say(f"V2 short scales: final MSID at 5 ≤ n < 50 within 3 % of the N = 50 films: max |dev| {100 * dev:.1f} % -> {'PASS' if VAL['V2'] else 'FAIL'}")
        allpc = np.vstack([np.mean([SN[s][k]["pc"] for k in (K - 2, K - 1)], 0) for s in SN])     # chains x n (last 2 snaps)
        bs = allpc[rng.integers(0, len(allpc), (1000, len(allpc)))].mean(1)
        ok, rows = True, []
        for lo, hi in BINS:
            a, b = binmean(last, n, lo, hi), binmean(prev, n, lo, hi); se = np.std([binmean(x, n, lo, hi) for x in bs])
            good = abs(a / b - 1) <= 0.03 or (lo >= 300 and abs(a - b) <= 2 * se); ok &= good
            rows.append(f"n {lo}–{hi - 1}: {100 * (a / b - 1):+.1f} % (2 SE {200 * se / b:.1f} %)")
        VAL["V3"] = ok
        say("V3 stationarity, 8-film mean, last 2 vs previous 2 snapshots (≤ 3 %; n ≥ 300 also within 2 chain-bootstrap SE): "
            + "; ".join(rows) + f" -> {'PASS' if ok else 'FAIL'}")

# ---------------------------------------------------------------- Tg
def g(f): return f.replace("/cool_", "/glass_").replace(".dat", ".data")
NEWD = P32 if STANDIN else "data"
SETS = {("rough", 1000): ([f"{NEWD}/data/cool_L60_h6_s{s}_e0.78_r1e-3.dat" if STANDIN else f"data/cool_s{s}_e0.78_r1e-3.dat" for s in SEEDS], {"X": 2, "E": 6}),
        ("free", 1000):  ([f"{NEWD}/data/cool_L60_h6_s{s}.dat" if STANDIN else f"data/cool_s{s}.dat" for s in SEEDS], {"X": 2, "E": 5}),
        ("rough", 50):   ([f"{P32}/data/cool_L60_h6_s{s}_e0.78_r1e-3.dat" for s in SEEDS], {"X": 2, "E": 6}),
        ("free", 50):    ([f"{P32}/data/cool_L60_h6_s{s}.dat" for s in SEEDS], {"X": 2, "E": 5})}
D, DEW = {}, {}
say("\n-- continuity guard (5×5σ² cells, < 25 % of mean count) --")
for key, (fs, cols) in SETS.items():
    ok, bad = [], []
    for f in fs:
        if not (os.path.exists(f) and os.path.exists(g(f))): continue
        n0, cv = coverage(g(f), 60); (bad if n0 > 0 else ok).append(f)
    D[key] = [np.loadtxt(f, ndmin=2) for f in ok]; DEW[key] = (len(ok), bad)
    say(f"   {key[0]:5s} N {key[1]:4d}: {len(ok)} continuous, {len(bad)} dewetted" + (f" ({', '.join(os.path.basename(b) for b in bad)})" if bad else ""))
BULK = {50: [[np.loadtxt(f"{P29}/data/cool_m{m}_v{v}.dat", ndmin=2) for v in (1, 2)] for m in range(1, 17)]}
b37 = [[f"{P37}/data/cool_N1000_m{m}_v{v}.dat" for v in (1, 2)] for m in range(1, 5)]
if all(os.path.exists(f) for p in b37 for f in p): BULK[1000] = [[np.loadtxt(f, ndmin=2) for f in p] for p in b37]
BC = {"X": 2, "E": 5}; OBN = {"X": "thickness", "E": "energy"}
def tg(key, ob, mn=BASE): c = SETS[key][1][ob]; return np.array([METHODS[mn](d[:, 1], d[:, c]) for d in D[key]])
def tgb(N, ob, mn=BASE): return np.array([np.mean([METHODS[mn](d[:, 1], d[:, BC[ob]]) for d in p]) for p in BULK[N]])
def pooled(key, ob):
    Cv = np.array([curve(d, SETS[key][1][ob], ob) for d in D[key]])
    return hinge_pooled(Cv.mean(0)[None])[0], hinge_pooled(Cv[rng.integers(0, len(Cv), (NB, len(Cv)))].mean(1))
RES = {}
say("\n-- Tg: N1000 − N50 per run (Welch 95 %), pooled curves (bootstrap 95 %), 5-method signs; film − bulk --")
for sysn in ("rough", "free"):
    for ob in ("X", "E"):
        a, b = tg((sysn, 1000), ob), tg((sysn, 50), ob)
        if len(a) < 2: say(f"   {sysn} {OBN[ob]}: too few N1000 runs ({len(a)})"); continue
        w = welch(a, b); pa, pb = pooled((sysn, 1000), ob), pooled((sysn, 50), ob); lo, hi = pci(pa[1] - pb[1])
        mv = [tg((sysn, 1000), ob, mn).mean() - tg((sysn, 50), ob, mn).mean() for mn in METHODS]
        sg = "all > 0" if min(mv) > 0 else "all < 0" if max(mv) < 0 else "mixed"
        RES[(sysn, ob)] = dict(w=w, p=(pa[0] - pb[0], lo, hi), sg=sg, mv=mv, n=(len(a), len(b)), a=a, b=b)
        fb = {N: welch(a if N == 1000 else b, tgb(N, ob)) for N in BULK}
        RES[(sysn, ob)]["fb"] = fb
        say(f"   {sysn:5s} {OBN[ob]:9s}: N1000 {a.mean():.4f} (sd {a.std(ddof=1):.4f}, n {len(a)})  N50 {b.mean():.4f} (sd {b.std(ddof=1):.4f})  "
            f"diff {w[0]:+.4f} [{w[1]:+.4f}, {w[2]:+.4f}] | pooled {pa[0] - pb[0]:+.4f} [{lo:+.4f}, {hi:+.4f}] | methods {sg} ({', '.join(f'{x:+.4f}' for x in mv)})")
        for N, f_ in fb.items():
            say(f"        film − bulk (same N = {N}): {f_[0]:+.4f} [{f_[1]:+.4f}, {f_[2]:+.4f}]" if N == 1000 else
                f"        film − bulk: N50 film vs N50 bulk {f_[0]:+.4f} [{f_[1]:+.4f}, {f_[2]:+.4f}]")
SUB = {}
say("\n-- substrate effect rough − free (difference of means, bootstrap over runs) --")
for ob in ("X", "E"):
    if ("rough", ob) not in RES or ("free", ob) not in RES: continue
    r1, f1, r0, f0 = RES[("rough", ob)]["a"], RES[("free", ob)]["a"], RES[("rough", ob)]["b"], RES[("free", ob)]["b"]
    bs = lambda x, n: x[rng.integers(0, len(x), (n, len(x)))].mean(1); Bn = 10000
    dd = (bs(r1, Bn) - bs(f1, Bn)) - (bs(r0, Bn) - bs(f0, Bn))
    SUB[ob] = (r1.mean() - f1.mean(), r0.mean() - f0.mean(), (r1.mean() - f1.mean()) - (r0.mean() - f0.mean()), *pci(dd))
    say(f"   {OBN[ob]:9s}: N1000 {SUB[ob][0]:+.4f}   N50 {SUB[ob][1]:+.4f}   change {SUB[ob][2]:+.4f} [{SUB[ob][3]:+.4f}, {SUB[ob][4]:+.4f}]")
say("\n-- film structure --")
for key in SETS:
    if not D[key]: continue
    h44 = np.array([np.interp(0.44, np.sort(d[:, 1]), d[np.argsort(d[:, 1]), 2]) for d in D[key]])
    extra = ""
    if key[0] == "rough":
        e44 = np.array([np.interp(0.44, np.sort(d[:, 1]), d[np.argsort(d[:, 1]), 8]) for d in D[key]])
        extra = f", polymer–substrate energy per bead at 0.44 {e44.mean():.4f} ± {e44.std(ddof=1) / np.sqrt(len(e44)):.4f}"
        RES[("eps", key[1])] = e44
    RES[("h", key)] = h44
    say(f"   {key[0]:5s} N {key[1]:4d}: h at T = 0.44 {h44.mean():.3f} ± {h44.std(ddof=1) / np.sqrt(len(h44)):.3f}" + extra)

# ---------------------------------------------------------------- grading
if not STANDIN and all(k in RES for k in (("rough", "E"), ("free", "E"))):
    say("\n== Grading (pre-declared, README Phase 38) ==")
    vok = all(VAL.get(k, False) for k in ("V1", "V2", "V3"))
    say(f"P1. equilibration: V1–V3 all pass -> {'PASS' if vok else 'FAIL'}")
    for i, sysn in enumerate(("rough", "free")):
        w = RES[(sysn, "E")]["w"]
        say(f"P{2 + i}. {sysn} energy Tg N1000 − N50 within ±0.010: {w[0]:+.4f} [{w[1]:+.4f}, {w[2]:+.4f}] -> {'PASS' if abs(w[0]) <= 0.010 else 'FAIL'}")
    if "E" in SUB:
        say(f"P4. substrate effect (rough − free, energy) changes by ≤ 0.015: {SUB['E'][2]:+.4f} [{SUB['E'][3]:+.4f}, {SUB['E'][4]:+.4f}] -> {'PASS' if abs(SUB['E'][2]) <= 0.015 else 'FAIL'}")
    nd = sum(len(DEW[(s_, 1000)][1]) for s_ in ("rough", "free"))
    say(f"P5. all N1000 films stay continuous: {nd} dewetted -> {'PASS' if nd == 0 else 'FAIL'}")
    ok = all(RES[(s_, "X")]["w"][1] <= 0 <= RES[(s_, "X")]["w"][2] for s_ in ("rough", "free") if (s_, "X") in RES)
    say("P6. thickness Tg N1000 − N50, 95 % interval includes 0 (both): " + "; ".join(f"{s_} {RES[(s_, 'X')]['w'][0]:+.4f} [{RES[(s_, 'X')]['w'][1]:+.4f}, {RES[(s_, 'X')]['w'][2]:+.4f}]" for s_ in ("rough", "free") if (s_, "X") in RES) + f" -> {'PASS' if ok else 'FAIL'}")

# ---------------------------------------------------------------- figure
fig, ax = plt.subplots(1, 3, figsize=(15, 4.4))
ax[0].plot(nref, ref, color="#5f5e58", lw=2, label="N = 50 films (Phase 32)")
if SN:
    cols = plt.cm.viridis(np.linspace(0, 0.9, K))
    for k in range(K): ax[0].plot(n, mc[k], color=cols[k], lw=1.2, label=f"N = 1000 films, snapshot {k}" if k in (0, K - 1) else None)
ax[0].set_xscale("log"); ax[0].set_xlabel("n (bonds apart)"); ax[0].set_ylabel("⟨R²(n)⟩ / n  (σ²)"); ax[0].legend(fontsize=7, frameon=False)
ax[0].set_title("(a) internal distances in the films", loc="left", fontsize=9)
cs = {"rough": "#eda100", "free": "#2a78d6"}
for i, ob in enumerate(("E", "X")):
    a_ = ax[1 + i]
    for j, sysn in enumerate(("rough", "free")):
        if (sysn, ob) not in RES: continue
        r = RES[(sysn, ob)]
        for k, (N, arr) in enumerate(((50, r["b"]), (1000, r["a"]))):
            x = j + (k - 0.5) * 0.35
            a_.plot(x + rng.uniform(-0.05, 0.05, len(arr)), arr, "o", ms=4, mfc="white" if N == 50 else cs[sysn], color=cs[sysn], alpha=0.8)
            a_.errorbar(x + 0.1, arr.mean(), yerr=stats.t.ppf(0.975, len(arr) - 1) * arr.std(ddof=1) / np.sqrt(len(arr)), fmt="_", ms=14, color="k", capsize=3)
    for N, ls in ((50, ":"), (1000, "--")):
        if N in BULK: a_.axhline(tgb(N, ob).mean(), color="#5f5e58", ls=ls, lw=1, label=f"bulk N = {N}")
    a_.set_xticks([-0.175, 0.175, 0.825, 1.175]); a_.set_xticklabels(["rough\nN 50", "rough\nN 1000", "free\nN 50", "free\nN 1000"])
    a_.set_ylabel(f"film Tg ({OBN[ob]})"); a_.legend(fontsize=7, frameon=False)
    a_.set_title(f"({'bc'[i]}) {OBN[ob]} Tg per film (open N = 50, filled N = 1000; 95 %)", loc="left", fontsize=9)
fig.tight_layout(); fig.savefig("smoke/film38_standin.png" if STANDIN else "figures/film38.png", dpi=120)
open("smoke/film38_standin.out" if STANDIN else "logs/film38.out", "w").write("\n".join(LOG) + "\n")
