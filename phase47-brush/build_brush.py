"""Phase 47: build a KG film (N = 50) over an end-tethered brush, as a LAMMPS data file.

Atom types: 1 film bead, 2 (substrate, created later by in.brush_cool), 3 anchor (first brush bead, never integrated),
4 brush bead (same interactions as type 1). Anchors sit at z = 0.7 above randomly chosen 4-fold hollow sites of the
rough FCC(100) crystal that in.brush_cool creates (a = 1.875, top layer at z = 0; 512 hollows in a 30 x 30 box).
Brush: n_g = round(sg * Lxy^2) chains of Ng beads, first bond straight up. Film: M = 92 chains of N = 50 (= the h6 films).
All beads are grown in the slab [0.9, H] (H from density 0.85 over film + brush), mirrored at the slab faces as in
../phase23-frozen/build_film.py. Overlaps are removed by the soft push-off in in.brush_equil.
Usage: python build_brush.py --Ng 20 --sg 0.1 --seed 1 -o data/brush_g20_s1.data
"""
import argparse
import numpy as np

p = argparse.ArgumentParser()
p.add_argument("--Ng", type=int, required=True)
p.add_argument("--sg", type=float, required=True, help="grafting density, chains per sigma^2")
p.add_argument("--N", type=int, default=50)
p.add_argument("--M", type=int, default=92, help="film chains (92 x 50 = the h6 films)")
p.add_argument("--seed", type=int, default=1)
p.add_argument("-o", "--out", required=True)
a = p.parse_args()
rng = np.random.default_rng(1000 * a.Ng + a.seed)
A, L, RHO, BOND, COS, ZA = 1.875, 30.0, 0.85, 0.97, 0.28, 0.7
hol = np.array([((i + 0.5) * A, j * A) for i in range(16) for j in range(16)] + [(i * A, (j + 0.5) * A) for i in range(16) for j in range(16)])
ng = int(round(a.sg * L * L))
anc = hol[rng.choice(len(hol), ng, replace=False)]
ntot = a.M * a.N + ng * a.Ng
zlo, zhi = 0.9, 0.9 + ntot / (RHO * L * L)

def unit():
    v = rng.normal(size=3); return v / np.linalg.norm(v)
def next_bond(prev):
    c = np.clip(COS + rng.uniform(-0.3, 0.3), -1, 1); s = np.sqrt(1 - c * c)
    e1 = np.cross(prev, unit()); e1 /= np.linalg.norm(e1); e2 = np.cross(prev, e1)
    phi = rng.uniform(0, 2 * np.pi)
    return c * prev + s * (np.cos(phi) * e1 + np.sin(phi) * e2)
def reflect(z):
    while z < zlo or z > zhi: z = 2 * zlo - z if z < zlo else 2 * zhi - z
    return z
def grow(r, b, n, first):
    out = [r.copy()] if first else []
    while len(out) < n:
        if out: b = next_bond(b)
        new = r + BOND * b; zr = reflect(new[2])
        if zr != new[2]: b[2] = -b[2]; new[2] = zr
        r = new; out.append(r.copy())
    return out

pos, typ, mol = [], [], []
for k in range(ng):                       # brush chains first (molecules 1..ng)
    r0 = np.array([anc[k, 0], anc[k, 1], ZA])
    ch = [r0] + grow(r0, np.array([0, 0, 1.0]), a.Ng - 1, False)
    pos += ch; typ += [3] + [4] * (a.Ng - 1); mol += [k + 1] * a.Ng
for m in range(a.M):                      # film chains
    r0 = np.array([rng.uniform(0, L), rng.uniform(0, L), rng.uniform(zlo, zhi)])
    pos += grow(r0, unit(), a.N, True); typ += [1] * a.N; mol += [ng + m + 1] * a.N
pos = np.array(pos); img = np.floor(pos[:, :2] / L).astype(int); w = pos.copy(); w[:, :2] -= img * L
chains = [(0, a.Ng)] * ng + [(0, a.N)] * a.M
nb = ng * (a.Ng - 1) + a.M * (a.N - 1)
with open(a.out, "w") as f:
    f.write(f"KG film over brush: Ng={a.Ng} sg={a.sg} ({ng} chains), film M={a.M} N={a.N}, seed={a.seed}\n\n")
    f.write(f"{len(pos)} atoms\n{nb} bonds\n4 atom types\n1 bond types\n\n")
    f.write(f"0 {L:.6f} xlo xhi\n0 {L:.6f} ylo yhi\n0 {zhi + 1:.6f} zlo zhi\n\nMasses\n\n1 1.0\n2 1.0\n3 1.0\n4 1.0\n\nAtoms # bond\n\n")
    for i in range(len(pos)):
        f.write(f"{i+1} {mol[i]} {typ[i]} {w[i,0]:.6f} {w[i,1]:.6f} {w[i,2]:.6f} {img[i,0]} {img[i,1]} 0\n")
    f.write("\nBonds\n\n"); bid = 0; start = 0
    for n in [a.Ng] * ng + [a.N] * a.M:
        for i in range(n - 1):
            bid += 1; f.write(f"{bid} 1 {start + i + 1} {start + i + 2}\n")
        start += n
print(f"Wrote {a.out}: {ng} brush chains x {a.Ng} + {a.M} x {a.N} film = {len(pos)} beads, slab top {zhi:.2f}")
