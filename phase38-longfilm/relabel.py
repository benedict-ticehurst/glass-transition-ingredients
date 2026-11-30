"""Phase 37: turn a bond-swapped snapshot into a conventional KG data file: atoms renumbered consecutively along each
chain (chain c = IDs c*N+1 ... (c+1)*N), molecule ID = chain index, image flags rebuilt so every bond is a minimum-image
bond. Usage: python relabel.py data/snap_m1_8.data data/equil_N1000_m1.data"""
import sys, numpy as np
import chains as C
src, dst = sys.argv[1:3]
d = C.read_data(src); ch = C.chains(d["ids"], d["bonds"]); N = len(ch[0]); assert all(len(c) == N for c in ch)
idx = {a: k for k, a in enumerate(d["ids"])}; L, lo = d["L"], d["lo"]
with open(dst, "w") as f:
    f.write(f"KG melt N={N}, relabelled from {src}\n\n{len(d['ids'])} atoms\n{len(ch) * (N - 1)} bonds\n1 atom types\n1 bond types\n\n")
    for k, ax in enumerate("xyz"): f.write(f"{lo[k]:.6f} {lo[k] + L[k]:.6f} {ax}lo {ax}hi\n")
    f.write("\nMasses\n\n1 1.0\n\nAtoms # bond\n\n")
    new = 0
    for c, chain in enumerate(ch):
        p = C.unwrap_chain(d["pos"][[idx[a] for a in chain]], L)
        img = np.floor((p - lo) / L).astype(int); w = p - img * L
        for i in range(N):
            new += 1; f.write(f"{new} {c + 1} 1 {w[i, 0]:.6f} {w[i, 1]:.6f} {w[i, 2]:.6f} {img[i, 0]} {img[i, 1]} {img[i, 2]}\n")
    f.write("\nBonds\n\n"); b = 0
    for c in range(len(ch)):
        for i in range(N - 1):
            b += 1; f.write(f"{b} 1 {c * N + i + 1} {c * N + i + 2}\n")
print(f"{dst}: {len(ch)} chains x {N}")
