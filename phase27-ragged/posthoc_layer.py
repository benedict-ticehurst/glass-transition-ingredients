"""Phase 27 POST HOC (after grading): do the high thickness hinges of the plain 3.8 sigma films come from the substrate
layer filling (Phases 12-14: freezes out near T ~ 0.6) rather than from holes?
Per snapshot: fraction of polymer beads in the first layer (z < z1), and the variance-based h. Per seed: hinge of n1(T),
and the correlation of the thickness hinge with it. Same for the under films (first layer above the frozen cut)."""
import gzip, numpy as np, io, contextlib
from scipy import stats
with contextlib.redirect_stdout(io.StringIO()):
    import ragged as R
out = []
def say(s): print(s); out.append(s)
def zframes(f):
    with gzip.open(f, "rt") as g:
        while True:
            l = g.readline()
            if not l: return
            ts = int(g.readline()); g.readline(); n = int(g.readline()); g.readline(); g.readline(); g.readline(); g.readline(); g.readline()
            yield ts, np.loadtxt([g.readline() for _ in range(n)], ndmin=2)[:, 4]
def layer(x, s, z1):
    d = np.loadtxt(f"data/cool_{R.name(x, s)}.dat", ndmin=2); o = np.argsort(d[:, 0]); r = []
    zc = None
    for ts, z in zframes(f"dumps/snap_{R.name(x, s)}.gz"):
        T = np.interp(ts, d[o, 0], d[o, 1]) if ts >= d[o, 0][0] else 1.0
        zb = z.min() if zc is None else zc; zc = zb                 # bottom of the mobile film at T = 1 (fixed per run)
        r.append((T, ((z - zb) < z1).mean(), np.sqrt(12 * z.var()), np.percentile(z, 99) - np.percentile(z, 1)))
    return np.array(r)
res = {}
for x in ("plain", "under"):
    for s in R.S(x):
        L = layer(x, s, 1.0 if x == "plain" else 1.0)
        sel = L[:, 0] <= 0.8
        res[(x, s)] = (L, R.hinge(L[sel, 0], L[sel, 1]))
for x in ("plain", "under"):
    ss = R.S(x); hx = np.array([R.TX[(x, s)] for s in ss]); hn = np.array([res[(x, s)][1] for s in ss])
    n1 = np.array([res[(x, s)][0][:, 1] for s in ss])
    T = res[(x, ss[0])][0][:, 0]
    rho = stats.spearmanr(hx, hn)
    say(f"{x}: first-layer fraction at T = 1 {n1[:, 0].mean():.3f}, at 0.2 {n1[:, -1].mean():.3f}; hinge of n1(T) median {np.median(hn):.3f}")
    say(f"   Spearman(thickness hinge, n1 hinge) {rho[0]:+.2f} (p {rho[1]:.3f})")
    if x == "plain":
        hi = [i for i, s in enumerate(ss) if R.TX[(x, s)] > 0.55]
        say(f"   high-hinge seeds: thickness hinge {hx[hi].round(3)}, n1 hinge {hn[hi].round(3)}")
        # growth of the first layer between T = 0.8 and 0.5, high vs other seeds
        g = lambda i: np.interp(0.5, T[::-1], n1[i][::-1]) - np.interp(0.8, T[::-1], n1[i][::-1])
        oth = [i for i in range(len(ss)) if i not in hi]
        say(f"   first-layer gain 0.8 -> 0.5: high {np.mean([g(i) for i in hi]):+.4f}, other {np.mean([g(i) for i in oth]):+.4f}")
# how much does an n1 change move h? a bead moved from the film middle to z ~ 0.5 changes var(z)
open("logs/posthoc_layer.out", "w").write("\n".join(out) + "\n")
