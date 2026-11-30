"""Phase 48 grading (criteria as pre-registered in README Phase 48) and figure. Run after compose48.py and strings48.py."""
import os, numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
os.chdir(os.path.dirname(os.path.abspath(__file__)))
RES = list(np.load("logs/compose48_res.npy", allow_pickle=True))
ROWS = list(np.load("logs/strings48_rows.npy", allow_pickle=True))
LOG = []
def say(*a): s = " ".join(str(x) for x in a); print(s); LOG.append(s)
P = lambda ok: "PASS" if ok else "FAIL"
get = lambda H, e, q="1e-3": next((r for r in RES if r["H"] == H and r["e"] == e and r["q"] == q), None)
say("Phase 48 grading")
# A1
a1 = [r for r in RES if r["H"] == "h6"]
say(f"A1 h6 in-sample |model−meas| ≤ 0.005: " + ", ".join(f"ε{r['e']} {r['d']:+.4f}" for r in a1) + f"  -> {P(all(abs(r['d']) <= 0.005 for r in a1))}")
# A2, A3
thin = [r for r in RES if r["H"] in ("h3", "h4") and r["q"] == "1e-3"]
nf = sum(abs(r["d"]) > 0.010 for r in thin)
say(f"A2 thin sets |model−meas| ≤ 0.010 ({len(thin)} sets): " + ", ".join(f"{r['H']} ε{r['e']} {r['d']:+.3f}" for r in thin) + f"  fails {nf} -> {P(nf <= 1)}")
mae_m = np.mean([abs(r["d"]) for r in thin]); mae_0 = np.mean([abs(r["n0"] - r["meas"]) for r in thin]); mae_1 = np.mean([abs(r["n1"] - r["meas"]) for r in thin])
say(f"A3 MAE model {mae_m:.4f} vs N0 {mae_0:.4f} (N1 {mae_1:.4f}); need model ≤ N0/2 -> {P(mae_m <= mae_0 / 2)}")
# A4
a4 = [r for r in RES if r["H"] == "h10"]
say(f"A4 h10 |model−meas| ≤ 0.010: " + ", ".join(f"ε{r['e']} {r['d']:+.3f}" for r in a4) + f"  -> {P(all(abs(r['d']) <= 0.010 for r in a4))}")
# A5
ok5 = True
for H in ("h3", "h4"):
    rs = [get(H, "1.3", q) for q in ("3e-3", "1e-3", "3e-4", "1e-4")]; rs = [r for r in rs if r]
    x = -np.log10([float(r["q"]) for r in rs]); sm = np.polyfit(x, [r["meas"] for r in rs], 1)[0]; ss = np.polyfit(x, [r["syn"] for r in rs], 1)[0]
    ok5 &= abs(ss - sm) <= 0.010
    say(f"A5 {H} ε1.3 slope per decade slower: measured {sm:+.4f}, model {ss:+.4f}, diff {ss - sm:+.4f}")
say(f"A5 -> {P(ok5)}")
# A6
a6 = [get(H, e) for H in ("h3", "h4") for e in ("1.3", "2.0")]; a6 = [r for r in a6 if r]
nb = sum(r["n1"] < r["meas"] for r in a6)
say(f"A6 N1 below measured: " + ", ".join(f"{r['H']} ε{r['e']} N1 {r['n1']:+.3f} meas {r['meas']:+.3f}" for r in a6) + f"  {nb}/{len(a6)} -> {P(nb >= 3)}")
# B
R = [dict(e=r[0], T=r[1], reg=r[2], tau=r[3], L=r[4], ts=r[5], n=r[6], lo=r[7], hi=r[8]) for r in ROWS]
rb = lambda e, T: next((r for r in R if r["e"] == e and abs(r["T"] - T) < 1e-6 and r["reg"] == "rest"), None)
ok1 = True
for T in (0.43, 0.46):
    a, b = rb("2.0", T), rb("0.78", T)
    if a is None or b is None: ok1 = False; say(f"B1 T{T}: missing"); continue
    ok1 &= a["lo"] > b["hi"]
    say(f"B1 T{T}: rest L* ε2.0 {a['L']:.2f} [{a['lo']:.2f}, {a['hi']:.2f}] vs ε0.78 {b['L']:.2f} [{b['lo']:.2f}, {b['hi']:.2f}]")
say(f"B1 -> {P(ok1)}")
F = [r for r in R if np.isfinite(r["tau"])]
x = np.array([r["L"] / r["T"] for r in F]); y = np.log([r["tau"] for r in F]); rr = np.corrcoef(x, y)[0, 1]
say(f"B2 r(ln τα, L*/T) over {len(F)} points = {rr:.3f}; need ≥ 0.8 -> {P(rr >= 0.8)}")
for reg in ("S1", "rest"):
    G = [r for r in F if r["reg"] == reg]
    if len(G) > 2: say(f"   (post hoc) {reg} only: r = {np.corrcoef([r['L'] / r['T'] for r in G], np.log([r['tau'] for r in G]))[0, 1]:.3f} over {len(G)}")
rat = np.array([r["ts"] / r["tau"] for r in F if r["reg"] == "rest"])
say(f"B3 rest t*/τα: min {rat.min():.3f}, max {rat.max():.3f} over {len(rat)}; need all in [0.05, 1] -> {P(((rat >= 0.05) & (rat <= 1)).all())}")
say("\nrest L* by ε and T:")
for e in ("0.5", "0.78", "1.0", "1.3", "2.0"):
    say(f"   ε{e:4s} " + "  ".join(f"T{r['T']:.2f} {r['L']:.2f}" for r in sorted([r for r in R if r['e'] == e and r['reg'] == 'rest'], key=lambda r: r['T'])))
say("S1 L* by ε and T:")
for e in ("0.5", "0.78", "1.0", "1.3", "2.0"):
    say(f"   ε{e:4s} " + "  ".join(f"T{r['T']:.2f} {r['L']:.2f}" for r in sorted([r for r in R if r['e'] == e and r['reg'] == 'S1'], key=lambda r: r['T'])))
open("logs/grade48.out", "w").write("\n".join(LOG) + "\n")

# ---------------------------------------------------------------- figure
fig, ax = plt.subplots(1, 3, figsize=(13.5, 4.2))
col = {"h3": "#c0392b", "h4": "#e67e22", "h6": "#7f8c8d", "h10": "#2471a3"}; lab = {"h3": "2.7σ", "h4": "3.4σ", "h6": "5σ (in-sample)", "h10": "8σ"}
for r in RES:
    m = "o" if r["q"] == "1e-3" else "s"
    ax[0].plot(r["meas"], r["syn"], m, color=col[r["H"]], ms=6, mec="white", mew=0.6)
    ax[0].plot(r["meas"], r["n0"], m, mfc="none", color=col[r["H"]], ms=5, alpha=0.6)
lim = [-0.06, 0.09]; ax[0].plot(lim, lim, "k-", lw=0.8); ax[0].fill_between(lim, np.array(lim) - 0.01, np.array(lim) + 0.01, color="0.9")
ax[0].set_xlim(lim); ax[0].set_ylim(lim); ax[0].set_xlabel("measured film − bulk energy $T_g$"); ax[0].set_ylabel("predicted")
for H in col: ax[0].plot([], [], "o", color=col[H], label=lab[H])
ax[0].plot([], [], "o", mfc="none", color="k", label="N0: 5σ shift"); ax[0].plot([], [], "s", color="k", label="other rates")
ax[0].legend(fontsize=7, loc="upper left"); ax[0].set_title("(a) layer-transfer model vs measured", fontsize=10)
for r in RES:
    if r["q"] != "1e-3": continue
    ax[1].plot(r["fB"], r["meas"], "o", color=col[r["H"]], ms=6, mec="white", mew=0.6)
    ax[1].plot(r["fB"], r["syn"], "x", color="k", ms=5)
ax[1].axhline(0, color="k", lw=0.6); ax[1].set_xlabel("bound share (B1 + B2 beads) / N"); ax[1].set_ylabel("film − bulk energy $T_g$")
ax[1].plot([], [], "x", color="k", label="model"); ax[1].legend(fontsize=7); ax[1].set_title("(b) excess vs bound share, all ε", fontsize=10)
ce = {"0.5": "#9b59b6", "0.78": "#2471a3", "1.0": "#16a085", "1.3": "#e67e22", "2.0": "#c0392b"}
if os.path.exists("logs/posthoc48_bands.npy"):
    PB = [p for p in np.load("logs/posthoc48_bands.npy", allow_pickle=True) if np.isfinite(p[3])]
    mk = {"S2": "o", "S3": "s", "top": "^"}
    for p in PB: ax[2].plot(p[4] / p[1], np.log(p[3]), mk[p[2]], color=ce[p[0]], ms=5, mec="white", mew=0.5)
    for e in ce: ax[2].plot([], [], "o", color=ce[e], label=f"ε {e}")
    for b, lb in (("S2", "2nd bead layer"), ("S3", "3rd bead layer"), ("top", "top 1 bead/σ²")): ax[2].plot([], [], mk[b], color="k", label=lb)
    Q = [p for p in PB if p[2] in ("S2", "S3")]; xq = np.array([p[4] / p[1] for p in Q]); yq = np.log([p[3] for p in Q])
    c = np.polyfit(xq, yq, 1); xx = np.linspace(xq.min(), xq.max(), 10); ax[2].plot(xx, np.polyval(c, xx), "k--", lw=0.8)
    ax[2].set_title(f"(c) strings by height (post hoc): S2+S3 r = {np.corrcoef(xq, yq)[0, 1]:.2f}", fontsize=10)
    ax[2].legend(fontsize=6.5, ncol=2)
ax[2].set_xlabel("$L^*/T$"); ax[2].set_ylabel(r"ln $\tau_\alpha$")
plt.tight_layout(); plt.savefig("figures/compose48.png", dpi=150)
