"""Phase 12: model-free view of each slab's thermal expansion, alpha_k(T) = d t_k / dT.
Local linear fits of the seed-averaged t_k(T) in windows of +-0.05, normalised by the melt value
(T = 0.85-0.95). A glass transition shows a step from 1 to the glass value (~0.3-0.5 for h_eff) centred
at Tg; T_half = where alpha crosses halfway between its melt and glass (T = 0.25-0.35) values.
Usage: python expansivity.py [--dir ../phase10-local-tg] [--rate 1e-3]
"""
import sys
sys.argv = [sys.argv[0]] + [a for a in sys.argv[1:]]
exec(open(__file__.replace("expansivity.py", "model_check.py")).read().split("print(f\"q = {args.rate}")[0])
order = [s for s in ["free", "smooth 2.0", "rough 0.235", "rough 0.78"] if s in runs]
grid = np.round(np.arange(0.30, 0.91, 0.05), 2)
print(f"q = {args.rate}: alpha(T)/alpha_melt (seed-averaged), T_half = midpoint of the melt -> glass step")
print(f"{'system':>12} {'curve':>7} {'a_melt':>7} {'glass/melt':>10} {'T_half':>6}  " + " ".join(f"{t:5.2f}" for t in grid))
for s in order:
    rs = runs[s]; nw = min(len(r) for r in rs); P = np.array([r[:nw] for r in rs]); T = P[0, :, 0]
    for k, name in [(NS + 1, "global"), (1, "slab 0"), (2, "slab 1"), (4, "slab 3"), (NS, "slab 7")]:
        y = P[:, :, k].mean(0)
        def a(t0, w=0.05):
            m = abs(T - t0) <= w + 1e-9
            return np.polyfit(T[m], y[m], 1)[0]
        am, ag = a(0.90), a(0.30)
        al = np.array([a(t) for t in grid]) / am
        fine = np.arange(0.30, 0.901, 0.005); af = np.array([a(t) for t in fine])
        half = (am + ag) / 2
        i = np.where(af > half)[0]
        th = fine[i[0]] if len(i) else np.nan
        print(f"{s:>12} {name:>7} {am:7.3f} {ag / am:10.2f} {th:6.3f}  " + " ".join(f"{x:5.2f}" for x in al))
