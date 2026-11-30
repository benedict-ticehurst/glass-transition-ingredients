"""Phase 26 POST HOC (after grading): does lateral non-uniformity (partial dewetting) of the plain h4 films drive their Tg?
Per film: bead-count cv over 5x5 sigma^2 cells in the glass, Tg; Spearman correlation; Tg of the most uniform films."""
import numpy as np, io, contextlib
from scipy import stats
with contextlib.redirect_stdout(io.StringIO()):
    import thin as T
out = []
def say(s): print(s); out.append(s)
for x in ("plain", "under"):
    ks = [k for k in T.CV if k[0] == x]
    cv = np.array([T.CV[k] for k in ks]); tg = np.array([T.TG.get(k, np.nan) for k in ks]); ok = ~np.isnan(tg)
    r, p = stats.spearmanr(cv[ok], tg[ok])
    say(f"{x}: n {ok.sum()}, cv quartiles {np.percentile(cv[ok],[25,50,75]).round(3)}, Spearman(cv, Tg) {r:+.2f} (p {p:.3f})")
    for lo, hi in [(0, 0.12), (0.12, 0.2), (0.2, 1)]:
        m = ok & (cv >= lo) & (cv < hi)
        if m.sum() > 1: say(f"   cv {lo:.2f}-{hi:.2f}: n {m.sum():2d}  Tg − bulk {tg[m].mean()-T.tb.mean():+.4f} ± {tg[m].std(ddof=1)/np.sqrt(m.sum()):.4f} (sd {tg[m].std(ddof=1):.3f})")
# uniform-only comparison: same cv cut (0.15, the h6 range is 0.06-0.10, smoke h4 0.09-0.11) on both arms
cut = 0.15
sel = lambda x: np.array([T.TG[k] for k in T.CV if k[0] == x and k in T.TG and T.CV[k] < cut])
a, b = sel("under"), sel("plain"); d = T.welch(a, b)
say(f"cv < {cut}: under n {len(a)}, plain n {len(b)}: under − plain {d[0]:+.4f} [{d[2]:+.4f}, {d[3]:+.4f}]; plain − bulk {b.mean()-T.tb.mean():+.4f}; under − bulk {a.mean()-T.tb.mean():+.4f}")
# h at T = 1 start vs end of the T = 1 relax? use first and last points of cooling file: h(1.0) of plain vs h6 ratio
h1 = [np.loadtxt(T.path("plain", s), ndmin=2)[0, 2] for s in range(1, 49)]
say(f"plain h(T=1, first sample) mean {np.mean(h1):.2f}, sd {np.std(h1):.2f} (h at 0.79 {T.h79p.mean():.2f})")
open("logs/posthoc_morph.out", "w").write("\n".join(out) + "\n")
