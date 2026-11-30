"""Build a Kremer-Grest polymer melt as a LAMMPS data file.

Chains are freely-rotating random walks whose stiffness matches the
equilibrium statistics of the KG melt (C_inf ~ 1.8), so they start close to
the right size. Beads overlap at first; in.equil removes the overlaps
gently ("push-off").

Usage: python build_melt.py --N 50 --beads 10000 --seed 1 -o data/melt_N50.data

Phase 37 change: molecule ID = mirrored position along the chain, min(i, N-1-i) + 1, as fix bond/swap requires for
length-conserving inter-chain swaps (double bridging). Chains are re-identified from bonds afterwards (relabel.py).
"""
import argparse
import numpy as np

p = argparse.ArgumentParser()
p.add_argument("--N", type=int, required=True, help="beads per chain")
p.add_argument("--beads", type=int, default=10000, help="approx total beads")
p.add_argument("--rho", type=float, default=0.85, help="bead number density")
p.add_argument("--bond", type=float, default=0.97, help="KG bond length")
p.add_argument("--cos", type=float, default=0.28,
               help="<cos theta> between successive bonds; C_inf=(1+c)/(1-c)")
p.add_argument("--seed", type=int, default=1)
p.add_argument("-o", "--out", required=True)
a = p.parse_args()

rng = np.random.default_rng(a.seed)
M = max(1, round(a.beads / a.N))          # number of chains
n_tot = M * a.N
L = (n_tot / a.rho) ** (1 / 3)


def random_unit():
    v = rng.normal(size=3)
    return v / np.linalg.norm(v)


def next_bond(prev):
    """New unit vector at fixed <cos> to prev, random azimuth."""
    # sample cos from a distribution with mean a.cos (uniform window, clipped)
    c = np.clip(a.cos + rng.uniform(-0.3, 0.3), -1, 1)
    s = np.sqrt(1 - c * c)
    perp = np.cross(prev, random_unit())
    perp /= np.linalg.norm(perp)
    phi = rng.uniform(0, 2 * np.pi)
    perp2 = np.cross(prev, perp)
    return c * prev + s * (np.cos(phi) * perp + np.sin(phi) * perp2)


pos = np.empty((n_tot, 3))
k = 0
for m in range(M):
    r = rng.uniform(0, L, 3)
    b = random_unit()
    for i in range(a.N):
        pos[k] = r
        k += 1
        b = next_bond(b)
        r = r + a.bond * b

img = np.floor(pos / L).astype(int)
wrapped = pos - img * L

with open(a.out, "w") as f:
    f.write(f"Kremer-Grest melt: M={M} chains, N={a.N}, rho={a.rho}, seed={a.seed}\n\n")
    f.write(f"{n_tot} atoms\n{M * (a.N - 1)} bonds\n1 atom types\n1 bond types\n\n")
    f.write(f"0 {L:.6f} xlo xhi\n0 {L:.6f} ylo yhi\n0 {L:.6f} zlo zhi\n\n")
    f.write("Masses\n\n1 1.0\n\nAtoms # bond\n\n")
    for i in range(n_tot):
        x, y, z = wrapped[i]
        ix, iy, iz = img[i]
        f.write(f"{i+1} {min(i % a.N, a.N - 1 - i % a.N) + 1} 1 {x:.6f} {y:.6f} {z:.6f} {ix} {iy} {iz}\n")
    f.write("\nBonds\n\n")
    bid = 0
    for m in range(M):
        for i in range(a.N - 1):
            bid += 1
            j = m * a.N + i + 1
            f.write(f"{bid} 1 {j} {j+1}\n")

print(f"Wrote {a.out}: {M} chains x {a.N} beads = {n_tot}, box L = {L:.3f}")
