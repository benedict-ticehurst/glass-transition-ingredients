"""Phase 33 post hoc: look at the pooled layer PE curves (mean over runs) and their slopes dE/dT,
for rank layers and tracked beads; pooled hinge Tg per layer. Usage: python posthoc_curves.py"""
import glob, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
import os; os.chdir(os.path.dirname(os.path.abspath(__file__)))
FREE_R = ["L1", "L2", "L3", "int"]; ROUGH_R = ["F1", "F2", "F3", "int", "S2", "S1"]
def hinge(T, y, lo=0.25, hi=0.75, tmax=0.8, step=0.001):
    m = T <= tmax; T, y = T[m], y[m]; best = (np.inf, None)
    for Tb in np.arange(lo, hi + 1e-9, step):
        x = T - Tb; A = np.column_stack([np.ones_like(T), x, np.maximum(x, 0)])
        c = np.linalg.lstsq(A, y, rcond=None)[0]; r = ((A @ c - y) ** 2).sum()
        if r < best[0]: best = (r, Tb)
    return best[1]
TC = np.round(np.arange(0.21, 0.99, 0.01), 3)
def pool(files, key, j):
    C = []
    for f in files:
        d = np.load(f); o = np.argsort(d["T"]); C.append(np.interp(TC, d["T"][o], d[key][o, j]))
    return np.array(C)
fig, ax = plt.subplots(2, 3, figsize=(16, 8))
for col, (kind, h) in enumerate((("free", "h20"), ("rough", "h20"), ("free", "h6"))):
    pat = f"data/atoms_{h}_s*_e0.78_r1e-3.layers.npz" if kind == "rough" else f"data/atoms_{h}_s*.layers.npz"
    fs = [f for f in glob.glob(pat) if (kind == "rough") == ("_e0.78" in f)]
    R = ROUGH_R if kind == "rough" else FREE_R
    for j, r in enumerate(R):
        for key, ls, row in (("Y", "-", 0), ("YT", "--", 1)):
            C = pool(fs, key, j)
            if np.isnan(C).any(): continue
            m = C.mean(0); s = np.gradient(m, TC)
            ax[row, col].plot(TC, s, ls, label=f"{r} (Tg {hinge(TC, m):.3f})")
            if row == 0 and r in ("L1", "F1", "int"):
                print(f"{kind} {h} {r:3s} rank: pooled hinge {hinge(TC, m):.3f}   slope at 0.25/0.40/0.55/0.70/0.85: " + " ".join(f"{np.interp(t, TC, s):.2f}" for t in (0.25, 0.4, 0.55, 0.7, 0.85)))
            if row == 1 and r in ("L1", "F1", "L2", "F2", "int"):
                print(f"{kind} {h} {r:3s} trk : pooled hinge {hinge(TC, m):.3f}   slope at 0.25/0.40/0.55/0.70/0.85: " + " ".join(f"{np.interp(t, TC, s):.2f}" for t in (0.25, 0.4, 0.55, 0.7, 0.85)))
        ax[0, col].set_title(f"{kind} {h}: rank layers, dE/dT (pooled)"); ax[1, col].set_title(f"{kind} {h}: tracked (labelled at 0.80), dE/dT")
    for row in (0, 1): ax[row, col].axvline(0.429, color="k", lw=0.8); ax[row, col].legend(fontsize=7); ax[row, col].set_xlabel("T")
fig.tight_layout(); fig.savefig("figures/posthoc_curves.png", dpi=100)
