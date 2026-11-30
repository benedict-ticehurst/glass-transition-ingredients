"""Phase 6: supported films (attractive substrate below, free surface on top).

Tg from the same hinge fit of h_eff(T), T <= 0.8, as Phase 3.
References (same protocol, same rate q = 1e-3):
  - bulk at fixed area (../phase03-films/data/cool_bulkuni_s*.dat)   -> Tg_bulk
  - free-standing films (../phase03-films/data/cool_h*_s*.dat)        -> two free surfaces
Simple layer picture: dTg is proportional to (number of free surfaces) / h,
so a supported film on a *neutral* substrate should have about half the
free-standing dTg at the same h. An attractive substrate pushes Tg up.

PS mapping (rough, for orientation only):
  temperature: Tg_PS(bulk) = 373 K  ->  dT[K] = dTg / Tg_bulk * 373
  length: KG Kuhn length l_K = <R^2(n)>/(n b) ~ 1.72/0.97 = 1.77 sigma (Phase 1);
          PS Kuhn length ~ 1.8 nm  ->  sigma ~ 1.0 nm
  The MD cooling rate is orders of magnitude faster than experiment, so compare trends, not numbers.

Outputs: table, supp_summary.csv, figures/supported.png
"""
import glob
import re
from collections import defaultdict

import numpy as np
import matplotlib.pyplot as plt

FIT_TMAX = 0.8
TB_GRID = np.linspace(0.25, 0.70, 451)
T_LABEL = 0.44
TG_PS = 373.0           # K
SIGMA_NM = 1.0          # rough KG -> PS length unit
RATE = "1e-3"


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
    return hinge_fit(T[sel], h[sel]), np.interp(T_LABEL, T[::-1], h[::-1]), d


def msem(v):
    v = np.asarray(v)
    return v.mean(), (v.std(ddof=1) / np.sqrt(len(v)) if len(v) > 1 else 0.0)


# ---- references ----
bulk = [load(f)[0] for f in glob.glob("../phase03-films/data/cool_bulkuni_s*.dat") if load(f)]
tg_b, tg_b_se = msem(bulk)
print(f"Bulk, fixed area (Phase 3 control, {len(bulk)} seeds): Tg = {tg_b:.3f} ± {tg_b_se:.3f}")

free = defaultdict(list)
for f in glob.glob("../phase03-films/data/cool_h*_s*.dat"):
    r = load(f)
    if r:
        free[int(re.search(r"cool_h(\d+)_", f).group(1))].append(r[:2])

# ---- supported films ----
supp = defaultdict(list)          # (eps, h) -> [(Tg, h_at_TLABEL, data)]
for f in glob.glob(f"data/cool_h*_s*_e*_r{RATE}.dat"):
    m = re.search(r"cool_h(\d+)_s(\d+)_e([\d.]+)_r", f)
    r = load(f)
    if r:
        supp[(float(m.group(3)), int(m.group(1)))].append(r)
if not supp:
    raise SystemExit("No finished supported films yet.")
EPS = sorted({e for e, _ in supp})
HS = sorted({h for _, h in supp} | set(free))

rows = []
print(f"\n{'system':>10} {'h_nom':>5} {'h(0.44)':>8} {'n':>2} {'Tg':>7} {'sem':>6} {'dTg':>7} "
      f"{'dT[K]':>6} {'dTg/dTg_free':>12}")
for h in HS:
    if h in free:
        tg, se = msem([t for t, _ in free[h]])
        hh = np.mean([x for _, x in free[h]])
        rows.append(("free", h, hh, len(free[h]), tg, se))
    for e in EPS:
        if (e, h) in supp:
            tg, se = msem([r[0] for r in supp[(e, h)]])
            hh = np.mean([r[1] for r in supp[(e, h)]])
            rows.append((f"eps={e}", h, hh, len(supp[(e, h)]), tg, se))
freeD = {r[1]: r[4] - tg_b for r in rows if r[0] == "free"}
with open("supp_summary.csv", "w") as out:
    out.write("system,h_nom,h_T044,n,Tg,sem,dTg,dT_K_PS,h_nm_PS\n")
    for s, h, hh, n, tg, se in rows:
        d = tg - tg_b
        ratio = f"{d / freeD[h]:12.2f}" if s != "free" and h in freeD and abs(freeD[h]) > 0.005 else " " * 12
        print(f"{s:>10} {h:5d} {hh:8.2f} {n:2d} {tg:7.3f} {se:6.3f} {d:+7.3f} {d / tg_b * TG_PS:+6.1f} {ratio}")
        out.write(f"{s},{h},{hh:.3f},{n},{tg:.4f},{se:.4f},{d:.4f},{d / tg_b * TG_PS:.2f},{hh * SIGMA_NM:.2f}\n")

# substrate adsorption energy per unit area in the glass (T ~ 0.2)
print("\nSubstrate energy per area at T = 0.2 (more negative = stronger adsorption):")
for e in EPS:
    vals = [r[2][-1, 5] / r[2][-1, 3] for h in HS if (e, h) in supp for r in supp[(e, h)]
            if r[2].shape[1] > 5]
    if vals:
        print(f"  eps_w = {e}: {np.mean(vals):.3f} per sigma^2")

# ---- figure ----
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5))
styles = {"free": ("k", "s", "free-standing (2 free surfaces)")}
cmap = plt.cm.viridis(np.linspace(0.15, 0.85, len(EPS)))
for e, c in zip(EPS, cmap):
    styles[f"eps={e}"] = (c, "o", f"supported, ε_w = {e}")
for s, (c, mk, lab) in styles.items():
    sel = [r for r in rows if r[0] == s]
    if not sel:
        continue
    H = np.array([r[2] for r in sel]); TG = np.array([r[4] for r in sel]); SE = np.array([r[5] for r in sel])
    ax1.errorbar(H, TG, yerr=SE, fmt=mk + "-", color=c, capsize=3, label=lab)
    ax2.errorbar(H * SIGMA_NM, (TG - tg_b) / tg_b * TG_PS, yerr=SE / tg_b * TG_PS,
                 fmt=mk + "-", color=c, capsize=3, label=lab)
ax1.axhline(tg_b, color="tab:red", lw=1, label=f"bulk (fixed area) {tg_b:.3f}")
ax1.axhspan(tg_b - tg_b_se, tg_b + tg_b_se, color="tab:red", alpha=0.15)
ax1.set_xlabel("film thickness h at T = 0.44 (σ)")
ax1.set_ylabel("Tg (LJ)")
ax1.set_title(f"Supported vs free-standing films (q = {RATE})")
ax1.legend(fontsize=8)
ax2.axhline(0, color="gray", lw=0.8)
ax2.set_xlabel(f"h (nm, σ ≈ {SIGMA_NM} nm)")
ax2.set_ylabel("ΔTg (K, scaled to Tg_PS = 373 K)")
ax2.set_title("Rough PS units (trend only; MD rates are far faster)")
ax2.legend(fontsize=8)
fig.tight_layout()
fig.savefig("figures/supported.png", dpi=200)
print("\nSaved figures/supported.png and supp_summary.csv")
