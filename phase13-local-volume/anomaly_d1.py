"""Track D1: is the rough ε 0.235 substrate-layer Voronoi Tg (+0.16, Phase 13) an artefact?
(a) fixed bins referenced to the frozen substrate (top atom plane z = 0): F1 = z < 1, F2 = 1-2, F3 = 2-3,
    interior = 6-11 (film top ≈ 17); count-weighted Voronoi volume v and DWF u2 per region, hinge T <= 0.8,
    paired by seed against the same run's interior.  Rough ε 0.78 as control.
(b) per-bead Voronoi volume vs height in the saved T = 0.2 glasses (d1/vor_*.dump, from d1/in.vor0).
Usage: python anomaly_d1.py   -> logs/anomaly_d1.out, figures/anomaly_d1.png
"""
import os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
os.chdir(os.path.dirname(os.path.abspath(__file__)))
sys.argv = ["probe_tg.py"]
src = open("probe_tg.py").read()
ns = {}; exec(src[:src.index("def run_profile")], ns)          # hinge(), blocks()
hinge, blocks = ns["hinge"], ns["blocks"]
LOG = []
def say(*a):
    s = " ".join(str(x) for x in a); print(s); LOG.append(s)

REG = {"F1": (-1.0, 1.0), "F2": (1.0, 2.0), "F3": (2.0, 3.0), "int": (6.0, 11.0)}
EPS = ("0.235", "0.78"); SEEDS = range(1, 7)

def profile(e, s):
    tag = f"rough_h20_s{s}_e{e}_r1e-3"
    c = np.loadtxt(f"data/cool_{tag}.dat", comments="#"); st, Tc = c[:, 0], c[:, 1]
    out = []
    for k, (step, b) in enumerate(blocks(f"data/prof_{tag}.dat")):
        if k == 0 or step > st[-1] + 1: continue
        z, n, v, u2 = b[:, 1], b[:, 2], b[:, 4], b[:, 5]
        row = [np.interp(step, st, Tc)]
        for lo, hi in REG.values():
            m = (z >= lo) & (z < hi) & (n > 0); w = n[m]
            row += [np.sum(w * v[m]) / w.sum(), np.sum(w * u2[m]) / w.sum(), w.sum()]
        out.append(row)
    a = np.array(out); return a[np.argsort(-a[:, 0])]

say("Track D1: weak-rough substrate-layer Voronoi anomaly (Phase 13 data, fixed substrate-referenced bins)")
P = {(e, s): profile(e, s) for e in EPS for s in SEEDS}
TG = {}
for (e, s), p in P.items():
    sel = p[:, 0] <= 0.8
    for i, r in enumerate(REG):
        TG[(e, s, r, "v")] = hinge(p[sel, 0], p[sel, 1 + 3 * i]); TG[(e, s, r, "u")] = hinge(p[sel, 0], p[sel, 2 + 3 * i])
say("\n-- (a) Tg per region, fixed bins; Δ = region − same run's interior; mean ± sem (n positive / 6), per-seed values --")
D = {}
for e in EPS:
    say(f"  rough ε {e}: interior Tg_v {np.mean([TG[(e, s, 'int', 'v')] for s in SEEDS]):.3f}, Tg_u {np.mean([TG[(e, s, 'int', 'u')] for s in SEEDS]):.3f}")
    for r in ("F1", "F2", "F3"):
        for o, nm in (("v", "Voronoi"), ("u", "DWF")):
            d = np.array([TG[(e, s, r, o)] - TG[(e, s, "int", o)] for s in SEEDS]); D[(e, r, o)] = d
            raw = [TG[(e, s, r, o)] for s in SEEDS]
            say(f"    {r} ΔTg_{o} ({nm:7s}) {d.mean():+.3f} ± {d.std(ddof=1) / np.sqrt(6):.3f} ({(d > 0).sum()}/6)   "
                f"per seed Tg {' '.join(f'{t:.2f}' for t in raw)} (range {max(raw) - min(raw):.2f})")
# beads per region at T = 0.44 and 0.8
say("\n  mean bead count per region (all seeds) at T = 0.8 / 0.44:")
for e in EPS:
    say(f"    ε {e}: " + "; ".join(f"{r} {np.mean([np.interp(0.8, P[(e, s)][::-1, 0], P[(e, s)][::-1, 3 + 3 * i]) for s in SEEDS]):.0f} / "
                                   f"{np.mean([np.interp(0.44, P[(e, s)][::-1, 0], P[(e, s)][::-1, 3 + 3 * i]) for s in SEEDS]):.0f}"
                                   for i, r in enumerate(REG)))

say("\n-- (b) per-bead Voronoi volume in the T = 0.2 glass (beads only) --")
Vb = {}
for e in EPS:
    rows = []
    for s in SEEDS:
        d = np.loadtxt(f"d1/vor_e{e}_s{s}.dump", skiprows=9); d = d[d[:, 1] == 1]
        z, v = d[:, 2], d[:, 3]
        rows.append([v[z < 1].mean(), v[(z >= 1) & (z < 2)].mean(), v[(z >= 2) & (z < 3)].mean(), v[(z >= 6) & (z < 11)].mean(),
                     np.percentile(v[z < 1], 95), (z < 1).sum(), z[z < 1].mean()])
        Vb[(e, s)] = (z, v)
    r = np.array(rows); Vb[e] = r
    say(f"  ε {e}: mean v  F1 {r[:, 0].mean():.4f}  F2 {r[:, 1].mean():.4f}  F3 {r[:, 2].mean():.4f}  interior {r[:, 3].mean():.4f};  "
        f"F1 95th pct {r[:, 4].mean():.3f}; beads in F1 {r[:, 5].mean():.0f}, their mean z {r[:, 6].mean():.3f}")
g = Vb["0.235"][:, 0] / Vb["0.78"][:, 0] - 1; gi = Vb["0.235"][:, 0] / Vb["0.235"][:, 3] - 1
say(f"  F1 volume, ε 0.235 vs 0.78 (seed-paired): {100 * g.mean():+.1f} % (range {100 * g.min():+.1f} to {100 * g.max():+.1f}); "
    f"ε 0.235 F1 vs its interior {100 * gi.mean():+.1f} %")

say("\n== Grading (pre-declared, README Track D1) ==")
say(f"1. gap volume: F1 v at ε 0.235 ≥ 3 % above ε 0.78 and above its interior: {100 * g.mean():+.1f} %, {100 * gi.mean():+.1f} % -> "
    f"{'PASS' if g.mean() >= 0.03 and gi.mean() > 0 else 'FAIL'}")
d = D[("0.235", "F1", "v")]; raw = [TG[("0.235", s, "F1", "v")] for s in SEEDS]
say(f"2. fixed bins remove the anomaly: F1 ΔTg_v at ε 0.235 {d.mean():+.3f} (need |.| ≤ 0.05), seed range {max(raw) - min(raw):.2f} (need < 0.32) -> "
    f"{'PASS' if abs(d.mean()) <= 0.05 and max(raw) - min(raw) < 0.32 else 'FAIL'}")
c = D[("0.78", "F1", "v")]
say(f"3. control: F1 ΔTg_v at ε 0.78 {c.mean():+.3f} positive and within 0.03 of +0.041 -> {'PASS' if c.mean() > 0 and abs(c.mean() - 0.041) <= 0.03 else 'FAIL'}")

# ---- post hoc sensitivity (added after seeing the grading): boundary of the first fixed region ----
say("\n-- post hoc sensitivity: first region z < zc (the ε 0.235 first layer peaks at z ≈ 1.1, panel c) --")
REG0 = REG
for zc in (1.0, 1.5, 2.0):                          # bins are 0.5σ wide with edges on multiples of 0.5
    REG = {"F1": (-1.0, zc), "int": (6.0, 11.0)}
    for e in EPS:
        d, raw = [], []
        for s in SEEDS:
            p = profile(e, s); sel = p[:, 0] <= 0.8
            t1, ti = hinge(p[sel, 0], p[sel, 1]), hinge(p[sel, 0], p[sel, 4]); d.append(t1 - ti); raw.append(t1)
        d = np.array(d)
        say(f"   z < {zc:.2f}  ε {e:5s}: ΔTg_v {d.mean():+.3f} ± {d.std(ddof=1) / np.sqrt(6):.3f} ({(d > 0).sum()}/6), seed range {max(raw) - min(raw):.2f}")

REG = REG0
# figure
fig, ax = plt.subplots(1, 3, figsize=(14, 4.2))
cols = {"0.235": "#7a4fbf", "0.78": "#2f8f5b"}
for e in EPS:
    T = np.mean([P[(e, s)][:, 0] for s in SEEDS], 0) if len({len(P[(e, s)]) for s in SEEDS}) == 1 else None
    for i, (r, ls) in enumerate((("F1", "-"), ("int", ":"))):
        j = list(REG).index(r)
        for s in SEEDS:
            p = P[(e, s)]; y = p[:, 1 + 3 * j] / np.interp(0.8, p[::-1, 0], p[::-1, 1 + 3 * j])
            ax[0].plot(p[:, 0], y, color=cols[e], ls=ls, lw=0.8, alpha=0.7, label=f"ε {e} {'z < 1σ' if r == 'F1' else 'interior'}" if s == 1 else None)
ax[0].set_xlabel("T"); ax[0].set_ylabel("Voronoi volume / value at T = 0.8"); ax[0].set_title("(a) per-bead volume vs T, each seed", loc="left", fontsize=9)
ax[0].legend(fontsize=7, frameon=False)
for k, e in enumerate(EPS):
    for r, mk in (("F1", "o"), ("F2", "s"), ("F3", "^")):
        for o, off in (("v", -0.1), ("u", 0.1)):
            d = D[(e, r, o)]; x = ["F1", "F2", "F3"].index(r) + off + 0.03 * k
            ax[1].plot(np.full(6, x), d, mk, color=cols[e], mfc=cols[e] if o == "v" else "white", ms=5, alpha=0.8,
                       label=f"ε {e}, {'Voronoi' if o == 'v' else 'DWF'}" if r == "F1" else None)
ax[1].axhline(0, color="k", lw=0.8); ax[1].set_xticks([0, 1, 2], ["z < 1σ", "1–2σ", "2–3σ"])
ax[1].set_ylabel("Tg(region) − Tg(interior), per seed"); ax[1].set_title("(b) fixed-bin local Tg (filled Voronoi, open DWF)", loc="left", fontsize=9)
ax[1].legend(fontsize=7, frameon=False)
zb = np.arange(-0.5, 8, 0.25)
for e in EPS:
    z = np.concatenate([Vb[(e, s)][0] for s in SEEDS]); v = np.concatenate([Vb[(e, s)][1] for s in SEEDS])
    idx = np.digitize(z, zb); m = [v[idx == i].mean() if (idx == i).sum() > 20 else np.nan for i in range(1, len(zb))]
    ax[2].plot(zb[:-1] + 0.125, m, color=cols[e], marker="o", ms=3, label=f"ε {e}")
ax[2].set_xlabel("bead height z above the substrate top plane (σ)"); ax[2].set_ylabel("mean Voronoi volume (σ³)")
ax[2].set_title("(c) T = 0.2 glass: volume per bead vs height", loc="left", fontsize=9); ax[2].legend(fontsize=7, frameon=False)
fig.tight_layout(); os.makedirs("figures", exist_ok=True); fig.savefig("figures/anomaly_d1.png", dpi=120)
os.makedirs("logs", exist_ok=True); open("logs/anomaly_d1.out", "w").write("\n".join(LOG) + "\n")
