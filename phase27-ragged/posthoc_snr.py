"""Phase 27 POST HOC: is the thickness hinge of thin plain films simply poorly determined? Per seed, fit the two-line hinge
at the arm's pooled Tg and report the slope change (melt − glass, relative to the level at 0.79) and the residual noise;
SNR = |slope change| * 0.3 / residual sd (0.3 = half the fitted T range). Thickness and energy, all arms incl. Phase 25 5σ."""
import numpy as np, io, contextlib
with contextlib.redirect_stdout(io.StringIO()):
    import ragged as R
out = []
def say(s): print(s); out.append(s)
def fit(T, y, Tb):
    x = T - Tb; A = np.column_stack([np.ones_like(T), x, np.maximum(x, 0)]); c, *_ = np.linalg.lstsq(A, y, rcond=None)
    return c, (y - A @ c).std(ddof=3)
P25 = "../phase25-under/data/"
extra = {"plain 5σ": [f"{P25}cool_h6_s{s}_e0.78_r1e-3.dat" for s in range(31, 49)],
         "under 5σ": [f"{P25}cool_h9.5_s{s}_under.dat" for s in range(1, 49)]}
rows = []
for lab, x, col in [("bulk", "bulk", 2), ("plain 3.8σ", "plain", 2), ("under 3.8σ", "under", 2)]:
    rows.append((lab, [f"data/cool_{R.name(x, s)}.dat" for s in R.S(x)], col, R.COLE[x]))
for lab, fs in extra.items(): rows.append((lab, fs, 2, None))
for lab, fs, cx, ce in rows:
    for kind, col in (("thickness", cx), ("energy", ce)):
        if col is None: continue
        r = []
        for f in fs:
            d = np.loadtxt(f, ndmin=2); d = d[d[:, 1] <= 0.8]; y = d[:, col]; o = np.argsort(d[:, 1])
            y = y / np.interp(0.79, d[o, 1], y[o]) if kind == "thickness" else y - np.interp(0.79, d[o, 1], y[o])
            c, sd = fit(d[:, 1], y, 0.45 if kind == "thickness" else 0.40)
            r.append((c[2], sd, abs(c[2]) * 0.3 / sd))
        r = np.array(r)
        say(f"{lab:11s} {kind:9s}: slope change {np.median(r[:,0]):+.4f}, residual sd {np.median(r[:,1]):.5f}, SNR median {np.median(r[:,2]):5.1f}")
open("logs/posthoc_snr.out", "w").write("\n".join(out) + "\n")
