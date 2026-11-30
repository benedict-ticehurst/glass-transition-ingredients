"""Post hoc (not pre-registered; written after seeing thin40.py's grading): where is the above-bulk energy Tg of the
3σ / 3.8σ films on ε 1.3? Phase 31's region split, reused unchanged: 1σ slab files (slabs counted up from the crystal
top), 'adsorbed' = slabs 1-2, 'rest' = slabs >= 3, count-weighted PE per bead; pooled hinge over runs, bootstrap 95 %;
compared with the pooled bulk energy Tg (Phase 29, 0.428). Same for Phase 31's 5σ ε 1.3 films.
Usage: python posthoc_regions.py   -> logs/posthoc_regions.out"""
import os, numpy as np
os.chdir(os.path.dirname(os.path.abspath(__file__)))
src = open("../phase31-strong/posthoc_layers.py").read()
ns = {"np": np, "os": os}
exec(src[src.index("TC = np.round"):src.index("def files(e, s):")], ns)
region_curves, hp, rng = ns["region_curves"], ns["hp"], np.random.default_rng(401)
TC = ns["TC"]
BULK = 0.428
out = []
def say(s): print(s); out.append(s)
say("Post hoc: pooled energy Tg by region on ε 1.3 (adsorbed = slabs 1–2, rest = slabs ≥ 3) minus pooled bulk 0.428")
sets = {"h3 (2.7σ)": [(f"data/cool_h3_s{s}_e1.3_r1e-3.dat", f"data/lay_h3_s{s}_e1.3_r1e-3.dat") for s in range(1, 25)],
        "h4 (3.4σ)": [(f"data/cool_h4_s{s}_e1.3_r1e-3.dat", f"data/lay_h4_s{s}_e1.3_r1e-3.dat") for s in range(1, 25)],
        "h6 (5.0σ)": [(f"../phase31-strong/data/cool_h6_s{s}_e1.3_r1e-3.dat", f"../phase31-strong/data/lay_h6_s{s}_e1.3_r1e-3.dat") for s in range(1, 31)]}
for name, fs in sets.items():
    R = [region_curves(c, l) for c, l in fs]; n = len(R)
    line = f"   {name}:"
    for reg, j in (("adsorbed", 0), ("rest", 1)):
        Y = np.array([r[j] for r in R]); Y = Y - Y[:, -1:]
        tg = hp(Y.mean(0)[None])[0]; bt = hp(Y[rng.integers(0, n, (1000, n))].mean(1)); lo, hi = np.percentile(bt, [2.5, 97.5])
        line += f"  {reg} {tg - BULK:+.3f} [{lo - BULK:+.3f}, {hi - BULK:+.3f}]"
    F = np.array([r[2] for r in R]).mean(0)
    say(line + f"  | adsorbed bead fraction {F[-1]:.2f} (T 0.79) -> {F[0]:.2f} (T 0.21)")
open("logs/posthoc_regions.out", "w").write("\n".join(out) + "\n")
