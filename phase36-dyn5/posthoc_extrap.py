"""Phase 36 post hoc (written after seeing dyn5.py output): free 5σ D2 and whole film cross 100τ below the 0.37 grid
floor. Extrapolate ln τ linearly in T through 0.37 and 0.40 (as Phase 35's post hoc D2), bootstrap over seeds."""
import os, numpy as np
os.chdir(os.path.dirname(os.path.abspath(__file__)))
src = open("dyn5.py").read().split('TD, TAUT = {}, {}')[0]
ns = {"__file__": os.path.abspath("dyn5.py")}; exec(src, ns)
curves, tau, t, TS, LAY = ns["curves"], ns["tau"], ns["t"], ns["TS"], ns["LAY"]
rng = np.random.default_rng(361); out = []
def say(s): print(s); out.append(s)
F6, R6, F20, R20 = ("free", "h6"), ("rough", "h6"), ("free", "h20"), ("rough", "h20")
def ext(st, l, idx):
    C = curves(st, idx); j = LAY[st].index(l); i0, i1 = TS[st].index(0.37), TS[st].index(0.40)
    a, b = np.log(tau(t, C[i0, j])[0]), np.log(tau(t, C[i1, j])[0])
    return 0.37 - (np.log(100) - a) / ((a - b) / 0.03)   # ln τ rises as T falls
S6 = ns["SEEDS"]["h6"]
for l in ("D2", "all"):
    pt = ext(F6, l, S6); bs = np.array([ext(F6, l, list(rng.choice(S6, 12))) for _ in range(1000)])
    say(f"free 5σ {l}: extrapolated Tdyn {pt:.3f} [{np.percentile(bs, 2.5):.3f}, {np.percentile(bs, 97.5):.3f}]  "
        f"(vs 17σ free int 0.456: {pt - 0.456:+.3f}; vs 17σ free D2 0.390: {pt - 0.390:+.3f}; rough 5σ {l}: {'0.391' if l == 'D2' else '0.420'})")
open("logs/posthoc_extrap.out", "w").write("\n".join(out) + "\n")
