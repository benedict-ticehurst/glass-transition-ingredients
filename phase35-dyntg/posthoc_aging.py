"""Phase 35 post hoc (written after seeing dyntg.py output):
(a) aging: tau_alpha per time origin (block 1 vs block 2), pooled over seeds, for each layer and T;
(b) D2 extrapolation below the grid: ln tau linear in T through the two lowest grid points (0.40, 0.43),
    per seed-resampled pooled curve -> crossing of 100 tau; and rough/free tau ratio at fixed T."""
import importlib.util, sys, os, glob
import numpy as np
os.chdir(os.path.dirname(os.path.abspath(__file__)))
src = open("dyntg.py").read().split('say("Phase 35')[0]
ns = {"__file__": os.path.abspath("dyntg.py")}; exec(src, ns)
read_dump, labels, tau, LAY, TS, Q, DT, j0 = ns["read_dump"], ns["labels"], ns["tau"], ns["LAY"], ns["TS"], ns["Q"], ns["DT"], ns["j0"]
out = []
def say(s): print(s); out.append(s)

def blocks(kind, s, T):
    cache = f"data/fsb_{kind}_h20_s{s}_T{T:.2f}.npz"
    if os.path.exists(cache): d = np.load(cache); return d["t"], d["F"]
    F = []
    for f in sorted(glob.glob(f"data/dump_{kind}_h20_s{s}_T{T:.2f}_b*.gz")):
        st, P, A = read_dump(f); lab = labels(P[0, :, 2], A, kind)
        J = j0(Q * np.sqrt(((P[:, :, :2] - P[0, None, :, :2]) ** 2).sum(-1)))
        F.append([J[:, lab == j].mean(1) for j in range(len(LAY[kind]))]); t = st * DT
    F = np.array(F); np.savez(cache, t=t, F=F); return t, F

say("(a) aging: τα block 1 / block 2 (pooled over seeds; * = lower bound)")
B = {}
for kind in TS:
    for T in TS[kind]:
        R = [blocks(kind, s, T) for s in range(1, 7)]; t = R[0][0]; B[(kind, T)] = (t, np.array([r[1] for r in R]))
        row = []
        for j, l in enumerate(LAY[kind]):
            a, ra = tau(t, R and np.mean([r[1][0, j] for r in R], 0)); b, rb = tau(t, np.mean([r[1][1, j] for r in R], 0))
            row.append(f"{l} {a:6.1f}{'' if ra else '*'}/{b:6.1f}{'' if rb else '*'}")
        say(f"  {kind:5s} T {T:.2f}: " + "  ".join(row))

say("\n(b) D2 (1–2σ) below the grid: ln τ linear in T through 0.40 and 0.43, bootstrap over seeds")
rng = np.random.default_rng(351); est = {}
for kind in TS:
    vals = []
    for it in range(1001):
        idx = np.arange(6) if it == 0 else rng.integers(0, 6, 6)
        lt = []
        for T in (0.40, 0.43):
            t, F = B[(kind, T)]; lt.append(np.log(tau(t, F[idx][:, :, 1].mean((0, 1)))[0]))
        slope = (lt[1] - lt[0]) / 0.03; vals.append(0.40 + (np.log(100) - lt[0]) / slope)
    est[kind] = np.array(vals)
    say(f"  {kind:5s}: D2 Tdyn ≈ {vals[0]:.3f} [{np.percentile(vals[1:], 2.5):.3f}, {np.percentile(vals[1:], 97.5):.3f}]")
d = est["rough"][1:] - est["free"][1:][rng.permutation(1000)]
say(f"  rough − free D2 ≈ {est['rough'][0] - est['free'][0]:+.3f} [{np.percentile(d, 2.5):+.3f}, {np.percentile(d, 97.5):+.3f}]")
say("  shift vs interior (free int 0.456, rough int 0.459): free %+.3f, rough %+.3f" % (est['free'][0] - 0.456, est['rough'][0] - 0.459))
say("\n  τα(rough D2) / τα(free D2) at fixed T:")
for T in TS["free"]:
    r = [tau(*[B[(k, T)][0], B[(k, T)][1][:, :, 1].mean((0, 1))])[0] for k in ("rough", "free")]
    say(f"    T {T:.2f}: {r[0]:.1f} / {r[1]:.1f} = {r[0]/r[1]:.2f}")
open("logs/posthoc_aging.out", "w").write("\n".join(out) + "\n")
