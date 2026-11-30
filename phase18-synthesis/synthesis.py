"""Phase 18: one summary figure for project 06, built only from the saved results of earlier phases.

Panels (all LJ units):
 a  film Tg minus fixed-area bulk vs thickness: free-standing vs rough substrate (Phase 17 thin_summary.csv)
 b  relaxation time of the interfacial layers / bulk vs T (Phase 8 rough_layers_summary.csv)
 c  local Tg shift profile across the h = 20 film, Debye-Waller probe (Phase 13 probe_summary.csv)
 d  substrate-layer local Tg shift vs adsorption strength (Phase 16 strong_summary.csv)
 e  residence in the adsorbed layer during 4000 tau at T = 0.52 vs adsorption strength (Phase 16, README table)
 f  annealing-grown layer excess before vs after a reheat to 0.80 (Phase 16, README table)
Colours: reference categorical palette slots 1-6 in fixed order, one per system, plus a marker shape per
system (secondary encoding, so identity never rests on colour alone). Text stays in neutral ink.
Usage: python synthesis.py  -> figures/summary.png (+ .pdf)
"""
import csv
import os

import numpy as np
import matplotlib.pyplot as plt

os.chdir(os.path.dirname(os.path.abspath(__file__)))
B = ".."
INK, INK2, GRID = "#1f1f1e", "#5f5e58", "#e4e2dc"
SYS = {  # entity -> (colour, marker, label); fixed order = palette slots 1-6
    "free": ("#2a78d6", "o", "free-standing / free surface"),
    "smooth": ("#eb6834", "s", "smooth wall ε 2.0"),
    "r0.235": ("#1baf7a", "D", "rough ε 0.235 (weak)"),
    "r0.78": ("#eda100", "^", "rough ε 0.78"),
    "r1.3": ("#e87ba4", "v", "rough ε 1.3"),
    "r2.0": ("#008300", "P", "rough ε 2.0"),
}
plt.rcParams.update({"font.size": 9, "text.color": INK, "axes.labelcolor": INK, "axes.edgecolor": INK2,
                     "xtick.color": INK2, "ytick.color": INK2, "axes.grid": True, "grid.color": GRID,
                     "grid.linewidth": 0.6, "axes.axisbelow": True, "lines.linewidth": 2, "lines.markersize": 7,
                     "legend.frameon": False, "axes.spines.top": False, "axes.spines.right": False})


def rd(path):
    with open(path) as f:
        return list(csv.DictReader(f))


def style(k):
    c, m, l = SYS[k]
    return dict(color=c, marker=m, label=l, markeredgecolor="white", markeredgewidth=1.0, capsize=3, elinewidth=1)


fig, ax = plt.subplots(2, 3, figsize=(15, 8.6))
ax = ax.ravel()

# a: film Tg vs thickness
HEFF = {6: 5.14, 8: 6.68, 10: 8.33, 20: 16.51}           # h_eff at T = 0.44 (thin.py output)
TB, TBe = 0.4662, 0.0040
T17 = rd(f"{B}/phase17-thin/thin_summary.csv")
for key, name in (("free", "free"), ("r0.78", "0.78"), ("r2.0", "2.0")):
    r = sorted((HEFF[int(x["h"])], float(x["Tg"]) - TB, float(x["sem"])) for x in T17 if x["system"] == name)
    h, y, e = map(np.array, zip(*r))
    ax[0].errorbar(h, y, yerr=e, **style(key))
ax[0].axhspan(-TBe, TBe, color="#9a9890", alpha=0.18, lw=0)
ax[0].axhline(0, color=INK2, lw=1)
ax[0].text(16.8, 0.003, "bulk (fixed area) ± sem", color=INK2, ha="right", va="bottom", fontsize=8)
ax[0].set_xlabel("film thickness at T = 0.44 (σ)"); ax[0].set_ylabel("film Tg − bulk Tg")
ax[0].set_title("a  Supported films stay at bulk Tg; free films drop", loc="left", fontweight="bold")
ax[0].legend(fontsize=8, loc="lower right")

# b: interfacial relaxation time / bulk vs T
L8 = rd(f"{B}/phase08-rough/rough_layers_summary.csv")
for key, eps, col in (("r0.78", "0.78", "sub_over_bulk"), ("r0.235", "0.235", "sub_over_bulk"), ("free", None, "top_over_bulk")):
    rows = [x for x in L8 if eps is None or x["eps_ps"] == eps]
    if eps is None:      # free surface: average the two films' top layers at each T
        Ts = sorted({float(x["T"]) for x in rows})
        pts = [(T, np.nanmean([float(x[col]) for x in rows if float(x["T"]) == T])) for T in Ts]
    else:
        pts = sorted((float(x["T"]), float(x[col])) for x in rows)
    T, y = map(np.array, zip(*pts))
    st = style(key); st.pop("capsize"); st.pop("elinewidth")
    if key == "r0.78":
        st["label"] = "substrate layer, rough ε 0.78"
    elif key == "r0.235":
        st["label"] = "substrate layer, rough ε 0.235"
    else:
        st["label"] = "free-surface layer"
    ok = ~np.isnan(y)
    ax[1].plot(T[ok], y[ok], **st)
    if key == "r0.78":   # T = 0.47: correlator had not decayed in 1500 tau -> lower bound > 18
        ax[1].annotate("", xy=(0.47, 40), xytext=(0.47, 18), arrowprops=dict(arrowstyle="->", color=SYS[key][0], lw=2))
        ax[1].plot([0.47], [18], marker=SYS[key][1], color=SYS[key][0], markeredgecolor="white", ms=7, ls="")
        ax[1].text(0.476, 14, "> 18× (lower bound)", color=INK2, fontsize=8)
ax[1].axhline(1, color=INK2, lw=1); ax[1].set_yscale("log"); ax[1].set_ylim(5e-3, 80)
ax[1].set_xlabel("T"); ax[1].set_ylabel("layer relaxation time / bulk")
ax[1].set_title("b  Rough + sticky substrate makes a slow layer", loc="left", fontweight="bold")
ax[1].legend(fontsize=8, loc="lower right")

# c: local Tg profile (DWF), region minus interior
P13 = rd(f"{B}/phase13-local-volume/probe_summary.csv")
REG = ["B1", "B2", "B3", "int", "T3", "T2", "T1"]
for i, (key, name) in enumerate((("free", "free"), ("smooth", "smooth ε=2.0"), ("r0.235", "rough ε=0.235"), ("r0.78", "rough ε=0.78"))):
    d = {x["region"]: x for x in P13 if x["system"] == name}
    base = float(d["int"]["Tg_u"])
    y = [float(d[r]["Tg_u"]) - base for r in REG]; e = [float(d[r]["sem_u"]) for r in REG]
    ax[2].errorbar(np.arange(7) + 0.07 * (i - 1.5), y, yerr=e, **style(key))
ax[2].axhline(0, color=INK2, lw=1)
ax[2].set_xticks(range(7), ["0–1.5σ", "1.5–3σ", "3–5σ", "interior", "3–5σ", "1.5–3σ", "0–1.5σ"], fontsize=8)
ax[2].set_xlabel("← bottom interface (substrate)            top free surface →")
ax[2].set_ylabel("local Tg − interior (Debye–Waller)")
ax[2].set_title("c  Local Tg across a 20σ film", loc="left", fontweight="bold")
ax[2].legend(fontsize=7.5, loc="lower center")

# d: substrate-layer local Tg vs eps
S16 = rd(f"{B}/phase16-strong/strong_summary.csv")
g = lambda e, q: next((float(x["mean"]), float(x["sem"])) for x in S16 if x["eps"] == e and x["quantity"] == q)
eps = ["0.78", "1.3", "2.0"]; xe = np.array([0.78, 1.3, 2.0])
for q, lab, m, off in (("plain_dB1_u", "Debye–Waller probe", "o", -0.02), ("plain_dB1_v", "Voronoi-volume probe", "s", 0.02)):
    y, e = zip(*[g(x, q) for x in eps])
    ax[3].errorbar(xe + off, y, yerr=e, color=INK2 if m == "s" else INK, marker=m, label=lab, capsize=3,
                   markeredgecolor="white", ls="-" if m == "o" else "--")
ax[3].axhline(0, color=INK2, lw=1)
ax[3].set_xlabel("polymer–substrate attraction ε_ps"); ax[3].set_ylabel("substrate layer (0–1.5σ) Tg − interior")
ax[3].set_title("d  Stickier substrate: slower layer, saturating", loc="left", fontweight="bold")
ax[3].legend(fontsize=8, loc="upper left"); ax[3].set_ylim(-0.005, 0.115)

# e: residence (Phase 16, README table)
res_b = [0.642, 0.915, 0.974]; res_c = [0.958, 0.985, 0.996]
ax[4].plot(xe, res_b, "o-", color=INK, markeredgecolor="white", label="beads still in the layer")
ax[4].plot(xe, res_c, "s--", color=INK2, markeredgecolor="white", label="chains still adsorbed")
ax[4].set_ylim(0.5, 1.02); ax[4].set_xlabel("polymer–substrate attraction ε_ps")
ax[4].set_ylabel("fraction after 4000τ at T = 0.52")
ax[4].set_title("e  …and a permanent one", loc="left", fontweight="bold"); ax[4].legend(fontsize=8, loc="lower right")

# f: anneal excess before / after reheat (Phase 16, README table)
before = [(0.0283, 0.0035), (0.0208, 0.0024), (0.0024, 0.0009)]
after = [(-0.0027, 0.0039), (0.0054, 0.0020), (0.0018, 0.0005)]
for data, lab, m, ls, c in ((before, "after annealing (4000τ at 0.52)", "o", "-", INK), (after, "after reheating to 0.80", "s", "--", INK2)):
    y, e = zip(*data)
    ax[5].errorbar(xe, y, yerr=e, marker=m, ls=ls, color=c, label=lab, capsize=3, markeredgecolor="white")
ax[5].axhline(0, color=INK2, lw=1)
ax[5].set_xlabel("polymer–substrate attraction ε_ps"); ax[5].set_ylabel("extra first-layer beads/σ² (vs not annealed)")
ax[5].set_title("f  Annealed growth: lost, or no room to grow", loc="left", fontweight="bold")
ax[5].legend(fontsize=8, loc="upper right")
for a in ax[3:]:
    a.set_xticks(xe, ["0.78", "1.3", "2.0"])

fig.tight_layout(h_pad=2.2)
os.makedirs("figures", exist_ok=True)
fig.savefig("figures/summary.png", dpi=200); fig.savefig("figures/summary.pdf")
print("Saved figures/summary.png and figures/summary.pdf")
