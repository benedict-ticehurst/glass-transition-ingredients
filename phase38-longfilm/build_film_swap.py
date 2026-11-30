"""Phase 38 copy of ../phase03-films/build_film.py. Only change: molecule ID = mirrored position along the chain,
min(i, N-1-i) + 1, so that fix bond/swap makes only length-conserving inter-chain double bridges (Phase 37).

Build a Kremer-Grest polymer film (slab) as a LAMMPS data file.

Same chain statistics as phase01-bulk-melt/build_melt.py, but chains are grown
inside a slab z in [1, h+1] (box z in [0, h+2]). Any step that would leave the
slab is mirrored back in, which keeps every bond length exact.
The box is periodic in x, y; z is closed by walls in in.film_equil.

Usage: python build_film.py --N 50 --h 10 --Lxy 30 --seed 1 -o data/film_h10_s1.data
"""
import argparse
import numpy as np

p = argparse.ArgumentParser()
p.add_argument("--N", type=int, default=50)
p.add_argument("--h", type=float, required=True, help="slab thickness (sigma)")
p.add_argument("--Lxy", type=float, default=30.0, help="lateral box size")
p.add_argument("--rho", type=float, default=0.85)
p.add_argument("--bond", type=float, default=0.97)
p.add_argument("--cos", type=float, default=0.28)
p.add_argument("--seed", type=int, default=1)
p.add_argument("-o", "--out", required=True)
a = p.parse_args()

rng = np.random.default_rng(a.seed)
zlo, zhi = 1.0, 1.0 + a.h
M = max(1, round(a.rho * a.Lxy ** 2 * a.h / a.N))
n_tot = M * a.N


def unit():
    v = rng.normal(size=3)
    return v / np.linalg.norm(v)


def next_bond(prev):
    c = np.clip(a.cos + rng.uniform(-0.3, 0.3), -1, 1)
    s = np.sqrt(1 - c * c)
    e1 = np.cross(prev, unit()); e1 /= np.linalg.norm(e1)
    e2 = np.cross(prev, e1)
    phi = rng.uniform(0, 2 * np.pi)
    return c * prev + s * (np.cos(phi) * e1 + np.sin(phi) * e2)


def reflect(z):
    while z < zlo or z > zhi:
        z = 2 * zlo - z if z < zlo else 2 * zhi - z
    return z


pos = np.empty((n_tot, 3))
k = 0
for m in range(M):
    r = np.array([rng.uniform(0, a.Lxy), rng.uniform(0, a.Lxy), rng.uniform(zlo, zhi)])
    b = unit()
    for i in range(a.N):
        pos[k] = r; k += 1
        b = next_bond(b)
        new = r + a.bond * b
        zr = reflect(new[2])
        if zr != new[2]:            # mirrored: flip z of the bond direction
            b[2] = -b[2]
            new[2] = zr
        r = new

img = np.floor(pos[:, :2] / a.Lxy).astype(int)
wrapped = pos.copy()
wrapped[:, :2] -= img * a.Lxy
with open(a.out, "w") as f:
    f.write(f"KG film: M={M} chains, N={a.N}, h={a.h}, Lxy={a.Lxy}, seed={a.seed}\n\n")
    f.write(f"{n_tot} atoms\n{M * (a.N - 1)} bonds\n1 atom types\n1 bond types\n\n")
    f.write(f"0 {a.Lxy:.6f} xlo xhi\n0 {a.Lxy:.6f} ylo yhi\n0 {zhi + 1:.6f} zlo zhi\n\n")
    f.write("Masses\n\n1 1.0\n\nAtoms # bond\n\n")
    for i in range(n_tot):
        x, y, z = wrapped[i]
        f.write(f"{i+1} {min(i % a.N, a.N - 1 - i % a.N) + 1} 1 {x:.6f} {y:.6f} {z:.6f} {img[i,0]} {img[i,1]} 0\n")
    f.write("\nBonds\n\n")
    bid = 0
    for m in range(M):
        for i in range(a.N - 1):
            bid += 1
            j = m * a.N + i + 1
            f.write(f"{bid} 1 {j} {j+1}\n")
print(f"Wrote {a.out}: {M} chains x {a.N} = {n_tot} beads, slab h = {a.h}, Lxy = {a.Lxy}")
