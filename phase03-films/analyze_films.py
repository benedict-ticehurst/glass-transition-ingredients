"""Phase 3: Tg of free-standing films vs thickness.

Reads data/cool_h<h>_s<seed>.dat (columns: step, T, h_eff, area, volume).
Tg per film from the hinge fit of h_eff(T) (area is fixed, so h ~ volume).
Compares with bulk N=50 Tg from phase2 and fits Keddie's form
    Tg(h) = Tg_bulk * (1 - (h0/h)^delta)
with Tg_bulk fixed to the Phase 2 value.
"""
import glob
import re
from collections import defaultdict
import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit

FIT_TMAX = 0.8
TB_GRID = np.linspace(0.25, 0.70, 451)
T_LABEL = 0.44            # report film thickness at this T (about bulk Tg)


def hinge_fit(T, y):
    best = None
    for Tb in TB_GRID:
        x = T - Tb
        A = np.column_stack([np.ones_like(T), x, np.maximum(x, 0)])
        coef = np.linalg.lstsq(A, y, rcond=None)[0]
        sse = np.sum((A @ coef - y) ** 2)
        if best is None or sse < best[0]:
            best = (sse, Tb, coef)
    return best[1], best[2]


# ---- bulk reference (Phase 2, N = 50) ----
bulk = np.loadtxt("../phase02-bulk-tg/tg_vs_N.csv", delimiter=",", skiprows=1,
                  usecols=(0, 3))
b50 = bulk[bulk[:, 0] == 50, 1]
tg_bulk, tg_bulk_se = b50.mean(), b50.std(ddof=1) / np.sqrt(len(b50))
print(f"Bulk N=50, isotropic NPT (Phase 2): Tg = {tg_bulk:.3f} ± {tg_bulk_se:.3f}")

# ---- matched control: bulk at fixed area, z-barostat only (in.bulk_uniaxial) ----
# Same mechanical constraint and same observable (a length vs T) as the films,
# so this is the right reference. Falls back to isotropic bulk if not run yet.
ctrl = []
for f in sorted(glob.glob("data/cool_bulkuni_s*.dat")):
    d = np.loadtxt(f, comments="#")
    if d.ndim == 2 and len(d) >= 70:
        sel = d[:, 1] <= FIT_TMAX
        ctrl.append(hinge_fit(d[sel, 1], d[sel, 2])[0])
if len(ctrl) >= 2:
    ctrl = np.array(ctrl)
    tg_bulk, tg_bulk_se = ctrl.mean(), ctrl.std(ddof=1) / np.sqrt(len(ctrl))
    print(f"Bulk N=50, fixed area (control, {len(ctrl)} seeds): Tg = {tg_bulk:.3f} ± {tg_bulk_se:.3f}"
          "  <- used as reference")
else:
    print("No fixed-area control yet -> using isotropic bulk (method mismatch!)")

# ---- films ----
films = defaultdict(list)
for f in sorted(glob.glob("data/cool_h*_s*.dat")):
    h_nom = int(re.search(r"cool_h(\d+)_", f).group(1))
    d = np.loadtxt(f, comments="#")
    if d.ndim == 1 or len(d) < 70:
        print(f"skip {f}: unfinished")
        continue
    films[h_nom].append(d)
if not films:
    raise SystemExit("No finished films yet.")

rows = []
for h_nom in sorted(films):
    tgs, hs = [], []
    for d in films[h_nom]:
        T, h = d[:, 1], d[:, 2]
        sel = T <= FIT_TMAX
        tgs.append(hinge_fit(T[sel], h[sel])[0])
        hs.append(np.interp(T_LABEL, T[::-1], h[::-1]))
    tgs = np.array(tgs)
    se = tgs.std(ddof=1) / np.sqrt(len(tgs)) if len(tgs) > 1 else 0.0
    rows.append((h_nom, np.mean(hs), tgs.mean(), se, len(tgs), tgs))
rows = np.array(rows, dtype=object)
H = np.array([r[1] for r in rows], float)
TG = np.array([r[2] for r in rows], float)
SE = np.array([r[3] for r in rows], float)

print()
print(f"{'h_nom':>5} {'h(T=0.44)':>9} {'n':>2} {'Tg':>7} {'sem':>6} {'dTg':>7}   seeds")
for r in rows:
    print(f"{r[0]:5d} {r[1]:9.2f} {r[4]:2d} {r[2]:7.3f} {r[3]:6.3f} {r[2]-tg_bulk:+7.3f}   "
          + " ".join(f"{t:.3f}" for t in r[5]))

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5))
cols = plt.cm.viridis(np.linspace(0, 0.85, len(films)))
for (h_nom, ds), c in zip(sorted(films.items()), cols):
    for i, d in enumerate(ds):
        ax1.plot(d[:, 1], d[:, 2] / d[0, 2], color=c, lw=1, alpha=0.7,
                 label=f"h ≈ {h_nom}" if i == 0 else None)
ax1.set_xlabel("Temperature (LJ)")
ax1.set_ylabel("h(T) / h(T=1)")
ax1.set_title("Film thickness on cooling (fixed area)")
ax1.legend(fontsize=8)

ax2.errorbar(H, TG, yerr=SE, fmt="o", capsize=3, color="k", label="free-standing films")
ax2.axhline(tg_bulk, color="tab:red", lw=1, label=f"bulk reference: {tg_bulk:.3f}")
ax2.axhspan(tg_bulk - tg_bulk_se, tg_bulk + tg_bulk_se, color="tab:red", alpha=0.15)
if len(H) >= 3:
    try:
        keddie = lambda h, h0, dl: tg_bulk * (1 - (h0 / h) ** dl)
        (h0, dl), _ = curve_fit(keddie, H, TG, p0=[2.0, 1.5],
                                sigma=np.maximum(SE, 2e-3), maxfev=20000)
        hh = np.linspace(H.min() * 0.8, H.max() * 1.3, 100)
        ax2.plot(hh, keddie(hh, h0, dl), "--", color="tab:blue",
                 label=f"Keddie: h0 = {h0:.2f}σ, δ = {dl:.2f}")
        print(f"\nKeddie fit (Tg_bulk fixed): h0 = {h0:.2f} sigma, delta = {dl:.2f}")
        print("Hsu & Kremer 2023 (different model): free-standing h0 = 2.55 sigma, delta = 2.0")
        kfree = lambda h, tinf, h0, dl: tinf * (1 - (h0 / h) ** dl)
        (ti, h0f, dlf), cov = curve_fit(kfree, H, TG, p0=[tg_bulk, 2.0, 2.0],
                                        sigma=np.maximum(SE, 2e-3), maxfev=20000)
        ax2.plot(hh, kfree(hh, ti, h0f, dlf), ":", color="tab:green",
                 label=f"Keddie, Tg∞ free: {ti:.3f}, h0 = {h0f:.2f}σ, δ = {dlf:.2f}")
        print(f"Keddie fit (Tg_inf free): Tg_inf = {ti:.3f}, h0 = {h0f:.2f} sigma, delta = {dlf:.2f}")
    except RuntimeError:
        print("Keddie fit did not converge")
ax2.set_xlabel("film thickness h at T = 0.44 (σ)")
ax2.set_ylabel("Tg (LJ)")
ax2.set_title("Tg vs film thickness")
ax2.legend(fontsize=8)
fig.tight_layout()
fig.savefig("figures/tg_vs_h.png", dpi=200)
print("Saved figures/tg_vs_h.png")
