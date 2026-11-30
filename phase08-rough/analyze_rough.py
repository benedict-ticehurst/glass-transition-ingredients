"""Phase 8a: Tg of films on the ROUGH substrate vs the matched SMOOTH wall (Phase 6).

Same hinge fit of h_eff(T), T <= 0.8, q = 1e-3, as Phases 3 and 6. Pairs with the same
adsorption energy per area at T = 1 (from the calibration):
    rough eps_ps = 0.235  <->  smooth eps_w = 0.5
    rough eps_ps = 0.78   <->  smooth eps_w = 2.0
References: fixed-area bulk (Phase 3 control) and free-standing films (Phase 3).
Also checks the calibration: E_ad/area in the first cooling windows (T ~ 1).
Outputs: table, rough_summary.csv, figures/rough_tg.png
"""
import glob
import re
from collections import defaultdict

import numpy as np
import matplotlib.pyplot as plt

FIT_TMAX = 0.8
TB_GRID = np.linspace(0.25, 0.70, 451)
T_LABEL = 0.44
MATCH = {0.235: 0.5, 0.78: 2.0}
P3, P6 = "../phase03-films/data/", "../phase06-supported/data/"


def hinge_fit(T, y):
    best = None
    for Tb in TB_GRID:
        x = T - Tb
        A = np.column_stack([np.ones_like(T), x, np.maximum(x, 0)])
        coef = np.linalg.lstsq(A, y, rcond=None)[0]
        sse = np.sum((A @ coef - y) ** 2)
        if best is None or sse < best[0]:
            best = (sse, Tb)
    return best[1]


def load(f):
    d = np.loadtxt(f, comments="#")
    if d.ndim == 1 or len(d) < 70:
        return None
    T, h = d[:, 1], d[:, 2]
    sel = T <= FIT_TMAX
    return dict(tg=hinge_fit(T[sel], h[sel]), h=np.interp(T_LABEL, T[::-1], h[::-1]), d=d)


def stats(rs):
    v = np.array([r["tg"] for r in rs])
    se = v.std(ddof=1) / np.sqrt(len(v)) if len(v) > 1 else 0.0
    return v.mean(), se, len(v), np.mean([r["h"] for r in rs]), v


bulk = [r for r in (load(f) for f in glob.glob(P3 + "cool_bulkuni_s*.dat")) if r]
tg_b, tg_b_se, nb, _, _ = stats(bulk)
print(f"Bulk, fixed area: Tg = {tg_b:.3f} ± {tg_b_se:.3f} ({nb} seeds)")

groups = defaultdict(list)          # (kind, eps, h) -> runs ; kind in rough/smooth/free
for f in glob.glob("data/cool_h*_s*_e*_r1e-3.dat"):
    m = re.search(r"cool_h(\d+)_s\d+_e([\d.]+)_r", f)
    r = load(f)
    if r:
        groups[("rough", float(m.group(2)), int(m.group(1)))].append(r)
HS = sorted({h for _, _, h in groups})
for e_r, e_s in MATCH.items():
    for h in HS:
        for f in glob.glob(P6 + f"cool_h{h}_s[123]_e{e_s}_r1e-3.dat"):
            r = load(f)
            if r:
                groups[("smooth", e_r, h)].append(r)
for h in HS:
    for f in glob.glob(P3 + f"cool_h{h}_s[0-9].dat"):
        r = load(f)
        if r:
            groups[("free", None, h)].append(r)

# ---- calibration check: E_ad/area averaged over the first 5 windows (T ~ 0.98) ----
print("\nAdsorption energy per area near T = 1 (calibration check):")
for e_r, e_s in MATCH.items():
    rough = [r["d"][:5, 5].mean() for k, v in groups.items()          # column already per area
             if k[0] == "rough" and k[1] == e_r for r in v]
    smooth = [(r["d"][:5, 5] / r["d"][:5, 3]).mean() for k, v in groups.items()
              if k[0] == "smooth" and k[1] == e_r for r in v if r["d"].shape[1] > 5]
    if rough and smooth:
        print(f"  rough eps_ps = {e_r}: {np.mean(rough):.3f}    smooth eps_w = {e_s}: {np.mean(smooth):.3f}")

# ---- table ----
rows = []
print(f"\n{'h':>3} {'h(0.44)':>8} {'system':>22} {'n':>2} {'Tg':>7} {'sem':>6} {'dTg':>7}   seeds")
for h in HS:
    keys = [("free", None, h)] + [(k, e, h) for e in MATCH for k in ("smooth", "rough")]
    for k in keys:
        if k not in groups:
            continue
        tg, se, n, hh, v = stats(groups[k])
        lab = "free-standing" if k[0] == "free" else (
            f"rough eps_ps={k[1]}" if k[0] == "rough" else f"smooth eps_w={MATCH[k[1]]}")
        print(f"{h:3d} {hh:8.2f} {lab:>22} {n:2d} {tg:7.3f} {se:6.3f} {tg - tg_b:+7.3f}   "
              + " ".join(f"{x:.3f}" for x in v))
        rows.append((k[0], k[1] if k[1] is not None else "", h, hh, n, tg, se, tg - tg_b))
with open("rough_summary.csv", "w") as out:
    out.write("kind,eps_rough_match,h_nom,h_T044,n,Tg,sem,dTg\n")
    for r in rows:
        out.write(",".join(f"{x:.4f}" if isinstance(x, float) else str(x) for x in r) + "\n")

# ---- figure ----
fig, ax = plt.subplots(figsize=(7, 5))
ax.axhline(tg_b, color="tab:red", lw=1, label=f"bulk (fixed area) {tg_b:.3f}")
ax.axhspan(tg_b - tg_b_se, tg_b + tg_b_se, color="tab:red", alpha=0.15)
style = {("free", None): ("k", "s", "-", "free-standing")}
cols = {0.235: "tab:purple", 0.78: "tab:green"}
for e in MATCH:
    style[("smooth", e)] = (cols[e], "o", ":", f"smooth ε_w = {MATCH[e]}")
    style[("rough", e)] = (cols[e], "D", "-", f"rough ε_ps = {e} (matched)")
for (kind, e), (c, mk, ls, lab) in style.items():
    sel = [r for r in rows if r[0] == kind and (r[1] == (e if e is not None else ""))]
    if sel:
        ax.errorbar([r[3] for r in sel], [r[5] for r in sel], yerr=[r[6] for r in sel],
                    fmt=mk, ls=ls, color=c, capsize=3, label=lab, mfc="none" if kind == "smooth" else c)
ax.set_xlabel("film thickness h at T = 0.44 (σ)")
ax.set_ylabel("Tg (LJ)")
ax.set_title("Rough vs smooth substrate (same adsorption energy), q = 1e-3")
ax.legend(fontsize=8)
fig.tight_layout()
fig.savefig("figures/rough_tg.png", dpi=200)
print("\nSaved figures/rough_tg.png and rough_summary.csv")
