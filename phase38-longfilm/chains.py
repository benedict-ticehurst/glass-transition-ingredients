"""Chain topology helpers for Phase 37 (atom IDs are not consecutive along chains after bond swaps).
read_data(fn)      -> dict with ids, pos (wrapped), box lengths, bonds (E, 2), mol, image
chains(ids, bonds) -> list of int arrays: atom IDs in order along each linear chain (asserts linear, no rings)
unwrap_chain(...)  -> positions along a chain made continuous by minimum-image bond vectors
"""
import numpy as np

def read_data(fn):
    L = open(fn).read().split("\n"); out = {}
    box = []
    for l in L[:40]:
        if "xlo xhi" in l or "ylo yhi" in l or "zlo zhi" in l: box.append(tuple(map(float, l.split()[:2])))
    out["lo"] = np.array([b[0] for b in box]); out["L"] = np.array([b[1] - b[0] for b in box])
    def section(name):
        i = [k for k, l in enumerate(L) if l.startswith(name)][0] + 2; rows = []
        while i < len(L) and L[i].strip(): rows.append(L[i].split()); i += 1
        return rows
    A = np.array(section("Atoms"), float); o = np.argsort(A[:, 0]); A = A[o]
    out["ids"] = A[:, 0].astype(int); out["mol"] = A[:, 1].astype(int); out["pos"] = A[:, 3:6]
    out["image"] = A[:, 6:9].astype(int) if A.shape[1] >= 9 else np.zeros((len(A), 3), int)
    out["bonds"] = np.array(section("Bonds"), int)[:, 2:4]
    return out

def chains(ids, bonds):
    n = ids.max() + 1; nb = [[] for _ in range(n)]
    for a, b in bonds: nb[a].append(b); nb[b].append(a)
    deg = np.array([len(x) for x in nb]); assert deg.max() <= 2, "branched or duplicated bonds"
    seen = np.zeros(n, bool); out = []
    for e in ids[deg[ids] == 1]:
        if seen[e]: continue
        c = [e]; seen[e] = True; prev = -1; cur = e
        while True:
            nx = [x for x in nb[cur] if x != prev]
            if not nx: break
            prev, cur = cur, nx[0]; c.append(cur); seen[cur] = True
        out.append(np.array(c))
    assert seen[ids].all(), "rings present (beads not on any linear chain)"
    return out

def unwrap_chain(pos, L):
    d = np.diff(pos, axis=0); d -= L * np.round(d / L)
    return np.vstack([pos[:1], pos[:1] + np.cumsum(d, 0)])
