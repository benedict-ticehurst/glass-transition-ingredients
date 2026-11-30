"""Phase 29 equilibration check of the 16 new melts, against the Phase 1 N = 50 melt (the old bulk reference).
Same statistics as ../phase01-bulk-melt/msid.py: mid-n MSID (N/4 <= n <= N/2) per frame, drift = 2nd-half mean minus
1st-half mean (frame 0 excluded), err = chain-to-chain sd / sqrt(chains). Also <Ree^2>/(N-1) of the final frame.
Usage: python msid_check.py"""
import glob, os, re
import numpy as np
os.chdir(os.path.dirname(os.path.abspath(__file__)))
N = 50
def frames(path):
    with open(path) as f:
        while True:
            l = f.readline()
            if not l: return
            if l.startswith("ITEM: TIMESTEP"):
                f.readline(); f.readline(); n = int(f.readline())
                for _ in range(5): f.readline()
                d = np.loadtxt([f.readline() for _ in range(n)]); yield d[np.argsort(d[:, 0])]
def stats_of(path):
    mid, err, ree = [], [], None
    for d in frames(path):
        r = d[:, 2:5].reshape(-1, N, 3)
        pc = np.mean([np.sum((r[:, n:] - r[:, :-n]) ** 2, axis=2).mean(axis=1) / n for n in range(N // 4, N // 2 + 1)], axis=0)
        mid.append(pc.mean()); err.append(pc.std() / np.sqrt(len(pc)))
        ree = np.mean(np.sum((r[:, -1] - r[:, 0]) ** 2, axis=1)) / (N - 1)
    mid = np.array(mid); h = len(mid) // 2
    return mid[1:h].mean(), mid[h:].mean(), np.mean(err), ree, len(mid)
rows = [("phase1 N50 (old reference)", "../phase01-bulk-melt/dumps/equil_N50.lammpstrj")] + \
       [(f"m{m}", f"dumps/equil_m{m}.lammpstrj") for m in range(1, 17)]
print(f"{'melt':28s} {'mid-n 1st':>9} {'2nd':>7} {'err':>6} {'drift/err':>9} {'Ree2/(N-1)':>10} frames  verdict")
OUT = []
for name, p in rows:
    if not os.path.exists(p): print(f"{name:28s} missing"); continue
    a1, a2, e, ree, nf = stats_of(p)
    ok = abs(a2 - a1) < e and nf >= 20
    OUT.append((name, a2, ree, ok))
    print(f"{name:28s} {a1:9.3f} {a2:7.3f} {e:6.3f} {(a2 - a1) / e:+9.2f} {ree:10.3f} {nf:6d}  {'OK' if ok else 'DRIFTING'}")
new = [o for o in OUT if o[0].startswith("m")]
if new:
    m2 = np.array([o[1] for o in new]); ref = OUT[0][1]
    print(f"\nnew melts: {sum(o[3] for o in new)}/{len(new)} pass drift; mid-n MSID {m2.mean():.3f} ± {m2.std(ddof=1):.3f} "
          f"(range {m2.min():.3f}–{m2.max():.3f}); old reference {ref:.3f}; max |new − ref| / ref = {np.abs(m2 - ref).max() / ref:.1%}")
