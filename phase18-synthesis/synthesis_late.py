"""Second summary figure for project 06 (Phases 28–38), built only from the saved analysis outputs of those phases.

Panels (LJ units):
 a  film Tg − bulk vs film thickness, by thickness (open) and by potential energy (filled): free vs rough ε 0.78,
    plus the 5σ film on a frozen polymer layer (Phase 28, logs/energy_analysis.out; per-seed mean, 95 %).
    Diamonds: N = 1000 5σ films vs N = 1000 bulk (Phase 38, logs/film38.out), drawn 0.35σ left of h so they don't hide the N = 50 points.
    Reference: the 18-seed fixed-area bulk of Phase 28; Phase 29's 16 independent melts move these by ≤ 0.004.
 b  energy Tg by bead-count layer in 17σ films, free vs rough (Phase 34 fresh films, logs/confirm.out; pooled, 95 %).
    The outer 1σ has no energy kink and is not plotted.
 c  dynamic Tg (τα = 100τ) by layer, 17σ and 5σ films, relative to the 17σ interior of the same kind
    (Phases 35–36, phase36-dyn5/logs/dyn5.out). Values below the 0.37 grid floor are shown as open markers at the
    post hoc extrapolation (logs/posthoc_extrap.out) with a downward arrow.
Colours follow synthesis.py (free = slot 1, rough ε 0.78 = slot 4), plus marker shape per system; 17σ solid, 5σ dashed.
Usage: python synthesis_late.py  -> figures/summary_late.png (+ .pdf)
"""
import os, re
import numpy as np
import matplotlib.pyplot as plt

os.chdir(os.path.dirname(os.path.abspath(__file__)))
B = ".."
INK, INK2, GRID = "#1f1f1e", "#5f5e58", "#e4e2dc"
SYS = {"free": ("#2a78d6", "o", "free-standing"), "rough": ("#eda100", "^", "rough ε 0.78"),
       "under": (INK2, "X", "on a frozen polymer layer")}
plt.rcParams.update({"font.size": 9, "text.color": INK, "axes.labelcolor": INK, "axes.edgecolor": INK2,
                     "xtick.color": INK2, "ytick.color": INK2, "axes.grid": True, "grid.color": GRID,
                     "grid.linewidth": 0.6, "axes.axisbelow": True, "lines.linewidth": 2, "lines.markersize": 7,
                     "legend.frameon": False, "axes.spines.top": False, "axes.spines.right": False})
NUM = r"([+-]?\d+\.\d+)"

# ---- a: Phase 28 film − bulk ----
A = {}
for line in open(f"{B}/phase28-energy/logs/energy_analysis.out"):
    m = re.match(r"\s+(free|rough|under)\s+h(\d+)\s+\(h_eff\s+" + NUM + r"\)\s+(thick|energy)\s+" + NUM + r" \[" + NUM + ", " + NUM + r"\]", line)
    if m:
        k, _, he, obs, v, lo, hi = m.groups(); A[(k, obs, float(he))] = (float(v), float(lo), float(hi))
# ---- b: Phase 34 energy layers ----
E = {}
for line in open(f"{B}/phase34-confirm/logs/confirm.out"):
    m = re.match(r"\s+(free|rough)\s+h20 (\w+)\s*: " + NUM + r" \[" + NUM + ", " + NUM + r"\] \| step", line)
    if m:
        k, l, v, lo, hi = m.groups(); E[(k, l)] = tuple(map(float, (v, lo, hi)))
# ---- c: Phase 36 dynamic layers ----
D = {}
for line in open(f"{B}/phase36-dyn5/logs/dyn5.out"):
    m = re.match(r"\s+(free|rough)\s+(h20|h6)\s+(\w+)\s*: (.+?)\s+vs h20 int " + NUM + r" \[" + NUM + ", " + NUM + r"\]", line)
    if m:
        k, h, l, tg, v, lo, hi = m.groups(); D[(k, h, l)] = tuple(map(float, (v, lo, hi)))
    m = re.match(r"\s+(free|rough)\s+(h20|h6)\s+(\w+)\s*: < grid", line)
    if m: D[(m.group(1), m.group(2), m.group(3))] = None
# ---- a (added in the final write-up): Phase 38 N = 1000 5σ films, energy Tg − N = 1000 bulk ----
L38 = {}; cur = None
for line in open(f"{B}/phase38-longfilm/logs/film38.out"):
    m = re.match(r"\s+(free|rough)\s+energy\s+:", line)
    if m: cur = m.group(1); continue
    m = re.match(r"\s+film − bulk \(same N = 1000\): " + NUM + r" \[" + NUM + ", " + NUM + r"\]", line)
    if m and cur: L38[cur] = tuple(map(float, m.groups())); cur = None
H38 = {"rough": 4.98, "free": 5.0}   # rough: h at T = 0.44 (film38.out); free: nominal 5σ
X = {}
for line in open(f"{B}/phase36-dyn5/logs/posthoc_extrap.out"):
    m = re.match(r"free 5σ (\w+): extrapolated Tdyn " + NUM + r" \[" + NUM + ", " + NUM + r"\]  \(vs 17σ free int 0.456: " + NUM, line)
    if m: X[("free", "h6", m.group(1))] = float(m.group(5))
assert A and E and D, "missing inputs"

fig, ax = plt.subplots(1, 3, figsize=(15, 4.6), gridspec_kw={"width_ratios": [1, 1, 1.25]})
# a
for k in ("free", "rough", "under"):
    c, mk, lab = SYS[k]
    for obs, fill, ls in (("energy", c, "-"), ("thick", "white", ":")):
        pts = sorted((h, *A[(kk, o, h)]) for (kk, o, h) in A if kk == k and o == obs)
        if not pts: continue
        h, v, lo, hi = map(np.array, zip(*pts))
        ax[0].errorbar(h, v, yerr=[v - lo, hi - v], color=c, marker=mk, mfc=fill, ls=ls if len(h) > 1 else "none", capsize=3,
                       label=f"{lab}, {'energy' if obs == 'energy' else 'thickness'}")
for k, (v, lo, hi) in L38.items():
    c, mk, lab = SYS[k]
    ax[0].errorbar([H38[k] - 0.35], [v], yerr=[[v - lo], [hi - v]], color=c, marker="D", mfc=c, mec=INK, ls="none", capsize=3,
                   label=f"{lab}, energy, N = 1000 (Phase 38)")
ax[0].axhline(0, color=INK, lw=0.8); ax[0].axhspan(-0.015, 0.015, color=GRID, alpha=0.6, lw=0)
ax[0].text(17.5, 0.017, "fit-method band ±0.015", color=INK2, fontsize=7, ha="right")
ax[0].set_xlabel("film thickness h_eff (σ)"); ax[0].set_ylabel("film Tg − bulk Tg")
ax[0].set_title("(a) whole films: thickness vs energy (Phases 28, 38)", loc="left", fontsize=9)
ax[0].legend(fontsize=7, loc="lower right")
# b
xb = {"S1": 0, "S2": 1, "L2": 3, "F2": 3, "L3": 4, "F3": 4, "int": 5}
for k, lays in (("free", ["L2", "L3", "int"]), ("rough", ["S1", "S2", "F2", "F3", "int"])):
    c, mk, lab = SYS[k]; off = -0.08 if k == "free" else 0.08
    for grp in ([l for l in lays if l.startswith("S")], [l for l in lays if not l.startswith("S")]):
        if not grp: continue
        x = np.array([xb[l] for l in grp]) + off; v = np.array([E[(k, l)] for l in grp])
        ax[1].errorbar(x, v[:, 0], yerr=[v[:, 0] - v[:, 1], v[:, 2] - v[:, 0]], color=c, marker=mk, capsize=3,
                       label=lab if grp[-1] == "int" else None)
ax[1].axhline(0, color=INK, lw=0.8)
ax[1].set_xticks([0, 1, 2, 3, 4, 5]); ax[1].set_xticklabels(["0–1σ\ncrystal", "1–2σ\ncrystal", "0–1σ\nsurface", "1–2σ", "2–3σ", "interior"])
ax[1].text(2, 0.0, "no energy\nkink", color=INK2, fontsize=7, ha="center", va="bottom")
ax[1].set_ylabel("layer energy Tg − bulk Tg"); ax[1].set_title("(b) energy Tg by layer, 17σ films (Phase 34)", loc="left", fontsize=9)
ax[1].legend(fontsize=7, loc="lower left")
# c
order = ["S1", "S2", "D1", "D2", "D3", "D4", "D5", "mid", "int", "all"]
for (k, h) in (("free", "h20"), ("rough", "h20"), ("free", "h6"), ("rough", "h6")):
    c, mk, lab = SYS[k]; ls = "-" if h == "h20" else "--"
    off = {("free", "h20"): -0.15, ("rough", "h20"): -0.05, ("free", "h6"): 0.05, ("rough", "h6"): 0.15}[(k, h)]
    xs, vs, lo, hi = [], [], [], []
    for l in order:
        if (k, h, l) not in D: continue
        d = D[(k, h, l)]
        if d is None:
            if (k, h, l) in X:
                x = order.index(l) + off; ax[2].plot(x, X[(k, h, l)], marker=mk, mfc="white", color=c, ls="none")
                ax[2].annotate("", xy=(x, X[(k, h, l)] - 0.012), xytext=(x, X[(k, h, l)] - 0.002),
                               arrowprops=dict(arrowstyle="->", color=c, lw=1))
            continue
        xs.append(order.index(l) + off); vs.append(d[0]); lo.append(d[0] - d[1]); hi.append(d[2] - d[0])
    ax[2].errorbar(xs, vs, yerr=[lo, hi], color=c, marker=mk, ls=ls, capsize=3, label=f"{lab}, {'17σ' if h == 'h20' else '5σ'}")
ax[2].axhline(0, color=INK, lw=0.8)
ax[2].set_xticks(range(len(order)))
ax[2].set_xticklabels(["0–1σ\ncrystal", "1–2σ\ncrystal", "0–1σ\nsurface", "1–2σ", "2–3σ", "3–4σ", "4–5σ", "5σ film\ncentre", "17σ\ninterior", "whole\n5σ film"], fontsize=7)
ax[2].text(2, 0.035, "never\narrests", color=INK2, fontsize=7, ha="center", va="top")
ax[2].set_ylim(-0.128, 0.065)
ax[2].set_ylabel("dynamic Tg − 17σ interior (same kind)")
ax[2].set_title("(c) dynamic Tg (τα = 100τ) by layer (Phases 35–36)", loc="left", fontsize=9)
ax[2].legend(fontsize=7, loc="upper right")
fig.text(0.5, -0.01, "Open markers with arrows in (c): below the 0.37 grid floor, shown at a post hoc extrapolation. "
         "Intervals are 95 % bootstrap over seeds (too narrow for single layers: see RESULTS method lessons).",
         ha="center", color=INK2, fontsize=7)
fig.tight_layout()
os.makedirs("figures", exist_ok=True)
fig.savefig("figures/summary_late.png", dpi=130, bbox_inches="tight"); fig.savefig("figures/summary_late.pdf", bbox_inches="tight")
print("wrote figures/summary_late.png")
