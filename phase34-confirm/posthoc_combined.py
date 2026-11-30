"""Phase 34 post hoc: S1/S2 (and the main layers) from Phase 33 + Phase 34 runs combined (cache/*.npz), pooled hinge,
bootstrap over runs; per-phase values for comparison. Usage: python posthoc_combined.py"""
import os, glob, numpy as np
os.chdir(os.path.dirname(os.path.abspath(__file__)))
src = open("confirm.py").read()
ns = {}; exec(src[:src.index('say("Phase 34')].replace('os.chdir(os.path.dirname(os.path.abspath(__file__)))', ''), ns)
hp, interp, TC = ns["hp"], ns["interp"], ns["TC"]; rng = np.random.default_rng(341); NB = 1000
B = np.array([np.mean([interp(*np.loadtxt(f"../phase29-bulkmelts/data/cool_m{m}_v{v}.dat", ndmin=2)[:, [1, 5]].T) for v in (1, 2)], 0) for m in range(1, 17)])
TB0 = hp(B.mean(0))[0]; TBb = hp(B[rng.integers(0, 16, (NB, 16))].mean(1))
R = ["F1", "F2", "F3", "int", "S2", "S1", "mid"]
for h in ("h20", "h6"):
    for reg in ("S1", "S2", "F2", "F3"):
        j = R.index(reg); out = []
        for lab, pat in (("P33", f"cache/standin_{h}_s*_e0.78_r1e-3.npz"), ("P34", f"cache/{h}_s*_e0.78_r1e-3.npz")):
            C = []
            for f in sorted(glob.glob(pat)):
                if lab == "P34" and "standin" in f: continue
                d = np.load(f); C.append(interp(d["T"], d["Y"][:, j]))
            out.append((lab, np.array(C)))
        out.append(("both", np.vstack([c for _, c in out])))
        print(f"rough {h:3s} {reg}: " + "   ".join(f"{lab} {hp(C.mean(0))[0]-TB0:+.3f} [{np.percentile(hp(C[rng.integers(0,len(C),(NB,len(C)))].mean(1))-TBb,2.5):+.3f}, {np.percentile(hp(C[rng.integers(0,len(C),(NB,len(C)))].mean(1))-TBb,97.5):+.3f}] (n {len(C)})" for lab, C in out))
