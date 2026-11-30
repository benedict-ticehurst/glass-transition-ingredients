"""Phase 50: films at experimental thickness (ε 1.3 rough crystal; h20 / h40 / h80 builds ≈ 17 / 32 / 64σ; q 1e-3 and 1e-4).
Energy Tg (total PE per bead, same pooled hinge as Phases 28-49) of
  * whole films vs the Phase 43 bulk melts at the same rate,
  * bead-count layers (900 beads = one monolayer, ≈ 0.95σ) counted from the crystal (B) and from the free surface (T),
    grouped in bands L1, L2, L3, L4-6, L7-12, vs the h80 interior (beads more than 12 layers from both interfaces).
Thin films h3 / h4 / h6 (Phase 43) and h10 (Phase 44 at 1e-3, Phase 50 at 1e-4) complete the thickness series.
Bootstrap over seeds (films, melts) for every difference. Usage: python thick50.py  (SMOKE=1: existing data only)
-> logs/thick50.out, figures/thick50.png
"""
import os, numpy as np
from scipy import stats
HERE = os.path.dirname(os.path.abspath(__file__)); os.chdir(HERE)
SMOKE = os.environ.get("SMOKE") == "1"
src = open("../phase32-box/box.py").read()
ns = {"np": np, "stats": stats, "rng": np.random.default_rng(50), "NBOOT": 1000, "os": os}
exec(src[src.index("TC = np.round"):src.index("# ---------------------------------------------------------------- data")], ns)
TC, hinge_pooled, coverage = ns["TC"], ns["hinge_pooled"], ns["coverage"]
rng = np.random.default_rng(50); NB = 1000; L1 = 900.0; KI = 12
P43, P44, P50 = "../phase43-rate/data", "../phase44-zds/data", "data"
LOG = []
def say(*a): s = " ".join(str(x) for x in a); print(s); LOG.append(s)
pci = lambda a: np.percentile(a, [2.5, 97.5])

BANDS = [("L1", 0, 1), ("L2", 1, 2), ("L3", 2, 3), ("L4-6", 3, 6), ("L7-12", 6, 12)]
def read_lay(f):
    L = open(f).read().splitlines(); i, out = 0, []
    while i < len(L):
        p = L[i].split()
        if len(p) == 3 and not L[i].startswith("#"):
            n = int(p[1]); out.append((int(p[0]), np.array([l.split() for l in L[i + 1:i + 1 + n]], float))); i += n + 1
        else: i += 1
    return out
def take(c, pe, n0, n1):
    cum = np.concatenate([[0], np.cumsum(c)]); w = np.clip(np.minimum(cum[1:], n1) - np.maximum(cum[:-1], n0), 0, None)
    return (w * pe).sum() / w.sum() if w.sum() > 0 else np.nan
def load_one(cool, lay):
    d = np.loadtxt(cool); o = np.argsort(d[:, 1])
    out = {"film": np.interp(TC, d[o, 1], d[o, 6]), "uint": np.interp(TC, d[o, 1], d[o, 6] - d[o, 8] / 2), "h": d[o[0], 2]}
    tmap = dict(zip(d[:, 0].astype(int), d[:, 1])); T, rows = [], []
    for ts, r in read_lay(lay):
        if ts not in tmap: continue
        c, pe = r[:, 1], r[:, 3]; N = c.sum(); ct, pt = c[::-1], pe[::-1]; row = []
        for _, a, b in BANDS: row += [take(c, pe, a * L1, b * L1), take(ct, pt, a * L1, b * L1)]
        row.append(take(c, pe, KI * L1, N - KI * L1) if N > 2 * KI * L1 + L1 else np.nan)
        rows.append(row); T.append(tmap[ts])
    T = np.array(T); o = np.argsort(T); R = np.array(rows)[o]; j = 0
    for b, *_ in BANDS: out["B" + b] = np.interp(TC, T[o], R[:, j]); out["T" + b] = np.interp(TC, T[o], R[:, j + 1]); j += 2
    out["int"] = np.interp(TC, T[o], R[:, j]); out["N"] = N
    return out

SEEDS = {"h3": range(1, 13), "h4": range(1, 13), "h6": range(1, 13), "h10": range(1, 13),
         "h20": range(101, 113), "h40": range(1, 9), "h80": range(1, 7)}
def path(H, s, q):
    d = P43 if H in ("h3", "h4", "h6") else (P44 if (H == "h10" and q == "1e-3") else P50)
    return f"{d}/cool_{H}_s{s}_e1.3_r{q}.dat", f"{d}/lay_{H}_s{s}_e1.3_r{q}.dat"
DATA, DEWET = {}, {}
for H in SEEDS:
    for q in ("1e-3", "1e-4"):
        L, nd = [], 0
        for s in SEEDS[H]:
            c, l = path(H, s, q); g = c.replace("/cool_", "/glass_").replace(".dat", ".data")
            if not (os.path.exists(c) and os.path.exists(l) and os.path.exists(g)): continue
            if H in ("h3", "h4", "h6") and coverage(g, 30.0)[0] > 0: nd += 1; continue
            L.append(load_one(c, l))
        if L: DATA[(H, q)] = L; DEWET[(H, q)] = nd
def bulk(q):
    B = []
    for m in range(1, 13):
        d = np.loadtxt(f"{P43}/cool_bulk_m{m}_r{q}.dat"); o = np.argsort(d[:, 1]); B.append(np.interp(TC, d[o, 1], d[o, 5]))
    return np.array(B)
BULK = {q: bulk(q) for q in ("1e-3", "1e-4")}

def tg(y): return hinge_pooled((y - y[-1])[None])[0]
def boots(Y):
    Y = np.asarray(Y); n = len(Y); M = Y[rng.integers(0, n, (NB, n))].mean(1); return hinge_pooled(M - M[:, -1:])
def stack(H, q, k): return np.array([d[k] for d in DATA[(H, q)]])
def diff(Ya, Yb):
    """Tg(mean Ya) − Tg(mean Yb), 95 % bootstrap CI; Ya, Yb independent seed sets"""
    m = tg(Ya.mean(0)) - tg(Yb.mean(0)); b = boots(Ya) - boots(Yb); lo, hi = pci(b); return m, lo, hi, b
def ddiff(Ya, Yb, Yc, Yd):
    """[Tg(a) − Tg(b)] − [Tg(c) − Tg(d)] (rate change of a difference), all independent"""
    m = (tg(Ya.mean(0)) - tg(Yb.mean(0))) - (tg(Yc.mean(0)) - tg(Yd.mean(0)))
    b = (boots(Ya) - boots(Yb)) - (boots(Yc) - boots(Yd)); lo, hi = pci(b); return m, lo, hi
f3 = lambda t: f"{t[0]:+.4f} [{t[1]:+.4f}, {t[2]:+.4f}]"

say("Phase 50: films at experimental thickness, rough ε 1.3, energy Tg (total PE)" + ("  [SMOKE]" if SMOKE else ""))
say("")
say("Sets (n films used / dewetted), mean glass thickness at T 0.2, monolayers (900 beads):")
NL = {}
for (H, q), L in sorted(DATA.items(), key=lambda x: (int(x[0][0][1:]), x[0][1])):
    NL[(H, q)] = np.mean([d["N"] for d in L]) / L1
    say(f"  {H:4s} q {q}: n {len(L):2d} / {DEWET[(H, q)]}  h {np.mean([d['h'] for d in L]):6.2f}σ  {NL[(H, q)]:5.1f} layers")

say("\nA: whole film − bulk (Phase 43 melts, same q) [95 % bootstrap]; total PE | U_int (no substrate term)")
WF = {}
for (H, q) in sorted(DATA, key=lambda x: (int(x[0][1:]), x[1])):
    WF[(H, q)] = diff(stack(H, q, "film"), BULK[q]); u = diff(stack(H, q, "uint"), BULK[q])
    say(f"  {H:4s} q {q}: {f3(WF[(H, q)])} | {f3(u)}")

REF = {q: stack("h80", q, "int") for q in ("1e-3", "1e-4") if ("h80", q) in DATA}
if not REF:   # smoke: no h80 yet; use the bulk melts as the stand-in reference
    REF = {q: BULK[q] for q in BULK}; say("\n[SMOKE] no h80 data: bands referenced to bulk melts")
PRO = {}
say("\nB: band Tg − reference (h80 interior, same q) [95 %]; B = from the crystal, T = from the free surface")
for (H, q) in sorted(DATA, key=lambda x: (int(x[0][1:]), x[1])):
    for side in "BT":
        parts = []
        for b, a0, a1 in BANDS:
            if NL[(H, q)] < 2 * a1: continue
            PRO[(H, q, side + b)] = diff(stack(H, q, side + b), REF[q]); parts.append(f"{b} {PRO[(H, q, side + b)][0]:+.3f}±{(PRO[(H, q, side + b)][2] - PRO[(H, q, side + b)][1]) / 2:.3f}")
        if parts: say(f"  {H:4s} q {q} {side}: " + "  ".join(parts))
    if NL[(H, q)] > 2 * KI + 1 and H != "h80":
        PRO[(H, q, "int")] = diff(stack(H, q, "int"), REF[q]); say(f"  {H:4s} q {q} interior − h80 interior: {f3(PRO[(H, q, 'int')])}")
INT_B = {}
for q in REF:
    if ("h80", q) in DATA: INT_B[q] = diff(REF[q], BULK[q]); say(f"  h80 interior − bulk, q {q}: {f3(INT_B[q])}")

say("\nC: film − reference vs 1/n (n = monolayers): Δ = a + J/n, weighted fit over h10-h80 (bootstrap)")
FIT = {}
for q in ("1e-3", "1e-4"):
    Hs = [H for H in ("h10", "h20", "h40", "h80") if (H, q) in DATA]
    if len(Hs) < 2 or q not in REF: continue
    reps = {H: boots(stack(H, q, "film")) - boots(REF[q]) for H in Hs}
    pts = {H: tg(stack(H, q, "film").mean(0)) - tg(REF[q].mean(0)) for H in Hs}
    x = np.array([1 / NL[(H, q)] for H in Hs]); w = 1 / np.array([reps[H].var() for H in Hs])
    def fit(y): A = np.column_stack([np.ones_like(x), x]) * np.sqrt(w)[:, None]; return np.linalg.lstsq(A, y * np.sqrt(w), rcond=None)[0]
    a, J = fit(np.array([pts[H] for H in Hs])); B = np.array([fit(np.array([reps[H][i] for H in Hs])) for i in range(NB)])
    FIT[q] = (a, pci(B[:, 0]), J, pci(B[:, 1]), Hs)
    say(f"  q {q} ({', '.join(Hs)}): a {a:+.4f} [{pci(B[:,0])[0]:+.4f}, {pci(B[:,0])[1]:+.4f}]  J {J:+.3f} [{pci(B[:,1])[0]:+.3f}, {pci(B[:,1])[1]:+.3f}] (Tg × monolayers)")
    for H in Hs: say(f"      {H}: Δ {pts[H]:+.4f}  n·Δ {pts[H] * NL[(H, q)]:+.3f}")

# ---------------------------------------------------------------- grading
say("")
G = []
def grade(tag, ok, txt): G.append((tag, ok)); say(f"{tag} {txt} -> {'PASS' if ok else 'FAIL'}")
thick = [(H, q) for H in ("h20", "h40", "h80") for q in ("1e-3", "1e-4") if (H, q) in WF]
if len(thick) == 6:
    grade("P1", all(abs(WF[k][0]) <= 0.010 for k in thick), "whole film − bulk within ±0.010 at h20/h40/h80 × both q: " + ", ".join(f"{H} {q} {WF[(H, q)][0]:+.4f}" for H, q in thick))
if len(INT_B) == 2:
    grade("P2", all(abs(INT_B[q][0]) <= 0.008 for q in INT_B), "h80 interior − bulk within ±0.008 at both q: " + ", ".join(f"{q} {INT_B[q][0]:+.4f}" for q in INT_B))
k3 = [(H, q, s + "L7-12") for H in ("h40", "h80") for q in ("1e-3", "1e-4") for s in "BT"]
if all(k in PRO for k in k3):
    grade("P3", all(abs(PRO[k][0]) <= 0.010 for k in k3), "short reach: band L7-12 from each interface within ±0.010 of the h80 interior (h40, h80, both q): " + ", ".join(f"{k[0]} {k[1]} {k[2][0]} {PRO[k][0]:+.4f}" for k in k3))
near = ["BL1", "BL2", "BL3", "BL4-6", "TL3", "TL4-6"]   # outer two free-surface layers excluded: their energy hinge is unstable (Phase 48: T1/T2 0.31-0.65)
if all((H, q, k) in PRO for H in ("h20", "h40", "h80") for q in ("1e-3", "1e-4") for k in near):
    md = {(H, q): np.mean([abs(PRO[(H, q, k)][0] - PRO[("h80", q, k)][0]) for k in near]) for H in ("h20", "h40") for q in ("1e-3", "1e-4")}
    grade("P4", all(v <= 0.010 for v in md.values()), "transferable near-interface profile: mean |band(h) − band(h80)| over B L1-L4-6 and T L3, L4-6 ≤ 0.010: " + ", ".join(f"{H} {q} {v:.4f}" for (H, q), v in md.items()))
if len(FIT) == 2:
    grade("P5", all(abs(FIT[q][0]) <= 0.005 for q in FIT), "1/n scaling: offset |a| ≤ 0.005 at both q: " + ", ".join(f"{q} a {FIT[q][0]:+.4f}" for q in FIT))
if all((H, q, s + b) in PRO for H in ("h40", "h80") for q in ("1e-3", "1e-4") for s in "BT" for b in ("L1", "L2", "L3")):
    ch = {}
    for H in ("h40", "h80"):
        for s in "BT":
            Y = {q: np.array([(d[s + "L1"] + d[s + "L2"] + d[s + "L3"]) / 3 for d in DATA[(H, q)]]) for q in ("1e-3", "1e-4")}
            ch[(H, s)] = ddiff(Y["1e-4"], REF["1e-4"], Y["1e-3"], REF["1e-3"])
    ok = all(ch[(H, "B")][0] > 0 and ch[(H, "T")][0] < 0 for H in ("h40", "h80"))
    grade("P6", ok, "rate: per decade slower, first 3 layers at the crystal rise and at the free surface fall (vs interior): " + ", ".join(f"{H} {s} {f3(ch[(H, s)])}" for (H, s) in ch))
if ("h80", "1e-3") in WF and ("h80", "1e-4") in WF:
    m, lo, hi = ddiff(stack("h80", "1e-4", "film"), BULK["1e-4"], stack("h80", "1e-3", "film"), BULK["1e-3"])
    grade("P7", abs(m) <= 0.005, f"h80 film − bulk changes by ≤ 0.005 per decade slower: {m:+.4f} [{lo:+.4f}, {hi:+.4f}]")
if G: say(f"\nGrade: {sum(o for _, o in G)}/{len(G)}  (" + ", ".join(f"{t} {'✓' if o else '✗'}" for t, o in G) + ")")

# ---------------------------------------------------------------- extrapolation (not graded)
if FIT:
    say("\n(not graded) Composition extrapolation Δ(h) = a + J/n to experimental thicknesses; 1 monolayer ≈ "
        f"{np.mean([np.mean([d['h'] for d in DATA[k]]) / NL[k] for k in DATA if k[0] in ('h40', 'h80')] or [np.nan]):.3f}σ")
    lay_s = np.mean([np.mean([d['h'] for d in DATA[k]]) / NL[k] for k in DATA if k[0] in ("h20", "h40", "h80")] or [0.95])
    for q, (a, ac, J, Jc, _) in FIT.items():
        for snm in (0.5, 1.0, 1.5):
            row = []
            for hnm in (18, 40, 80):
                n = hnm / snm / lay_s; row.append(f"{hnm} nm: {J / n:+.4f} [{Jc[0] / n:+.4f}, {Jc[1] / n:+.4f}] ≈ {800 * J / n:+.1f} K")
            say(f"  q {q}, σ = {snm} nm: J/n  " + "  ".join(row) + "   (offset a not added; 800 K per unit)")

# ---------------------------------------------------------------- post hoc (added after grading, 2026-11-30)
say("\n(post hoc) P4 split by side: mean |band(h) − band(h80)|, crystal side B L1-L4-6 | free side T L3, L4-6; band CI half-widths for scale")
for H in ("h20", "h40"):
    for q in ("1e-3", "1e-4"):
        if not all((X, q, k) in PRO for X in (H, "h80") for k in near): continue
        b = np.mean([abs(PRO[(H, q, k)][0] - PRO[("h80", q, k)][0]) for k in near[:4]])
        t = np.mean([abs(PRO[(H, q, k)][0] - PRO[("h80", q, k)][0]) for k in near[4:]])
        hw = np.mean([(PRO[(X, q, k)][2] - PRO[(X, q, k)][1]) / 2 for X in (H, "h80") for k in near])
        say(f"  {H} q {q}: B {b:.4f} | T {t:.4f}   (mean CI half-width {hw:.4f})")
say("(post hoc) whole film − bulk, change per decade slower (q 1e-3 → 1e-4):")
for H in ("h10", "h20", "h40", "h80"):
    if (H, "1e-3") in DATA and (H, "1e-4") in DATA:
        say(f"  {H}: {f3(ddiff(stack(H, '1e-4', 'film'), BULK['1e-4'], stack(H, '1e-3', 'film'), BULK['1e-3']))}")

# ---------------------------------------------------------------- figure
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt, matplotlib.ticker
fig, ax = plt.subplots(1, 3, figsize=(13, 4.2))
col = {"1e-3": "#2a6fdb", "1e-4": "#d1495b"}
HM = {H: np.mean([np.mean([d["h"] for d in DATA[k]]) for k in DATA if k[0] == H]) for H in SEEDS if any(k[0] == H for k in DATA)}
ax[0].axvspan(18, 80, color="0.92", zorder=0); ax[0].text(38, 0.074, "experiments\n18–80 nm\n(σ = 1 nm)", ha="center", va="top", fontsize=7, color="0.35")
for q, dx in (("1e-3", 0.97), ("1e-4", 1.03)):
    ks = [k for k in WF if k[1] == q]; ks.sort(key=lambda k: HM[k[0]])
    x = [HM[k[0]] * dx for k in ks]; y = [WF[k][0] for k in ks]; e = np.array([[WF[k][0] - WF[k][1], WF[k][2] - WF[k][0]] for k in ks]).T
    ax[0].errorbar(x, y, yerr=e, fmt="o-", color=col[q], ms=4.5, lw=1.5, capsize=2, label=f"q = {q}")
ax[0].set_xscale("log"); ax[0].set_xticks([3, 5, 10, 20, 40, 70]); ax[0].set_xticklabels(["3", "5", "10", "20", "40", "70"]); ax[0].xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter()); ax[0].set_xlim(2.2, 95)
ax[0].axhline(0, color="0.5", lw=0.8); ax[0].set_xlabel("film thickness (σ)"); ax[0].set_ylabel("film − bulk energy $T_g$"); ax[0].legend(frameon=False, loc="upper right", bbox_to_anchor=(1.0, 0.75))
ax[0].set_title("(a) whole film on the ε 1.3 crystal", fontsize=10)
for i, side in enumerate("BT"):
    for H, mk in (("h20", "s"), ("h40", "^"), ("h80", "o")):
        for q in ("1e-3", "1e-4"):
            pts = [((a0 + a1) / 2, PRO[(H, q, side + b)]) for b, a0, a1 in BANDS
                   if (H, q, side + b) in PRO and not (side == "T" and b in ("L1", "L2"))]
            if not pts: continue
            xs = np.array([p[0] for p in pts]) + {"h20": -0.15, "h40": 0, "h80": 0.15}[H]
            ax[i + 1].errorbar(xs, [p[1][0] for p in pts], yerr=np.array([[p[1][0] - p[1][1], p[1][2] - p[1][0]] for p in pts]).T,
                               fmt=mk + "-", color=col[q], ms=4, lw=1, capsize=2, alpha=0.9, label=f"{H.replace('h', 'h = ')}, q = {q}")
    ax[i + 1].axhline(0, color="0.5", lw=0.8); ax[i + 1].axhspan(-0.01, 0.01, color="0.92", zorder=0)
    ax[i + 1].set_xlabel("monolayers from the " + ("crystal" if side == "B" else "free surface")); ax[i + 1].set_ylim(-0.12, 0.155); ax[i + 1].set_xlim(0, 9.6)
ax[1].set_title("(b) layers near the crystal", fontsize=10); ax[2].set_title("(c) layers near the free surface (outer two omitted)", fontsize=10)
ax[1].set_ylabel("layer − film interior energy $T_g$"); ax[1].legend(frameon=False, fontsize=7, ncol=2)
fig.tight_layout(); fig.savefig("figures/thick50" + ("_smoke" if SMOKE else "") + ".png", dpi=150)
open("logs/thick50" + ("_smoke" if SMOKE else "") + ".out", "w").write("\n".join(LOG) + "\n")
