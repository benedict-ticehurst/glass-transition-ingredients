"""Post-hoc (not pre-registered): replace the step-prone single top-slab statistic of energy.py P6 with a
count-weighted 'outer region' = all filled slabs within 3 sigma of the free surface (complement of the interior
on the free side). Same hinge/bootstrap machinery as energy.py."""
import numpy as np, os, sys
sys.argv = ["x"]
src = open("energy.py").read().split("# ---------------------------------------------------------------- grading")[0]
import builtins, io, contextlib
with contextlib.redirect_stdout(io.StringIO()): exec(src)
def outer_curves(arm, s):
    d = RAW[(arm, "h20", s)]; blocks = read_lay(f"data/lay_{RAW_NAME(arm, s)}.dat")
    tmap = dict(zip(d[:, 0].astype(int), d[:, 1])); T, I, O, F = [], [], [], []
    for ts, r in blocks:
        if ts not in tmap: continue
        cnt, pe = r[:, 1], r[:, 3]; occ = np.where(cnt > 0)[0]
        filled = np.where(cnt >= 0.25 * np.median(cnt[occ]))[0]; top, bot = filled.max(), filled.min()
        if arm == "rough": bot = 0
        ii = [k for k in occ if k - bot >= 3 and top - k >= 3]
        oo = [k for k in occ if k > top - 3]
        T.append(tmap[ts]); I.append(np.average(pe[ii], weights=cnt[ii])); O.append(np.average(pe[oo], weights=cnt[oo]))
        F.append(cnt[oo].sum() / cnt[occ].sum())
    T = np.array(T); o = np.argsort(T)
    f = lambda y: np.interp(TC, T[o], np.array(y)[o])
    return f(I), f(O), f(F)
print("h20 energy Tg − bulk energy Tg (pooled, bootstrap 95 %), post hoc")
for arm in ("free", "rough"):
    ss = [s for s in S(arm, "h20") if os.path.exists(f"data/lay_{RAW_NAME(arm, s)}.dat")]
    I, O, F = map(np.array, zip(*[outer_curves(arm, s) for s in ss]))
    for name, Y in (("interior", I), ("outer 3σ at free surface", O)):
        Y = Y - Y[:, -1:]; t = hinge_pooled(Y.mean(0)[None])[0]
        b = hinge_pooled(Y[rng.integers(0, len(Y), (NBOOT, len(Y)))].mean(1)); ci = pci(b - tbE[1])
        print(f"  {arm:5s} {name:26s} {t - tbE[0]:+.4f} [{ci[0]:+.4f}, {ci[1]:+.4f}]")
    print(f"  {arm:5s} outer-region bead fraction: T=0.79 {F.mean(0)[-1]:.3f}, T=0.21 {F.mean(0)[0]:.3f}")
