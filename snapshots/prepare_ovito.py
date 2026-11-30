"""Export curated snapshots for OVITO (LAMMPS dump text, one or more frames; OVITO maps the extra columns to properties).
Columns: id type mol x y z role [region] [disp]
  type 1 polymer (film) | 2 substrate crystal | 3 brush anchor | 4 brush bead
  role 0 film, 1 crystal, 2 anchor, 3 brush (same as type, kept for colouring presets)
  region (films on a crystal): 1 = S1, the lowest 900 beads (1 bead/σ², the bound layer); 2 = the rest; 0 = crystal
  disp: displacement |r(t) − r(0)| in σ since the first frame (mobility runs only)
Usage: python snapshots/prepare_ovito.py [--new]   (writes report/draft/ovito/*.dump[.gz], creating the folder if needed; --new: only files 10-12 and 15-17)
"""
import os, gzip
import numpy as np
# This script lives in snapshots/; it works from report/draft so outputs land in report/draft/ovito, where make_figures.py reads them.
os.chdir(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "report", "draft"))
os.makedirs("ovito", exist_ok=True)
B = "../.."  # project folder (06-thin-films), relative to report/draft

def read_data(f):
    L = open(f).read().split("\n"); box = {}
    for l in L[:40]:
        for ax in "xyz":
            if l.endswith(f"{ax}lo {ax}hi"): box[ax] = tuple(map(float, l.split()[:2]))
    i = next(k for k, l in enumerate(L) if l.startswith("Atoms")); rows = []
    for l in L[i + 2:]:
        if not l.strip(): break
        rows.append(l.split()[:9])
    a = np.array(rows, float); a = a[np.argsort(a[:, 0])]
    # unwrap x, y with image flags when present so chains are whole
    if a.shape[1] >= 9:
        a[:, 3] += a[:, 6] * (box["x"][1] - box["x"][0]); a[:, 4] += a[:, 7] * (box["y"][1] - box["y"][0])
    return a, box

def write(fname, frames, box, cols, names):
    op = gzip.open if fname.endswith(".gz") else open
    with op(fname, "wt") as f:
        for step, C in frames:
            zlo = min(box["z"][0], C[:, 5].min() - 0.5); zhi = max(box["z"][1], C[:, 5].max() + 0.5)
            f.write(f"ITEM: TIMESTEP\n{step}\nITEM: NUMBER OF ATOMS\n{len(C)}\nITEM: BOX BOUNDS pp pp ff\n")
            f.write(f"{box['x'][0]} {box['x'][1]}\n{box['y'][0]} {box['y'][1]}\n{zlo} {zhi}\n")
            f.write("ITEM: ATOMS " + " ".join(names) + "\n")
            np.savetxt(f, C[:, :len(names)], fmt=cols)
    print("wrote", fname)

def snapshot(src, out, wrap=True):
    import shutil; shutil.copy(src, f"ovito/{out}.data"); print("copied", f"ovito/{out}.data (bonded topology)")
    a, box = read_data(src)
    typ = a[:, 2]; role = np.select([typ == 1, typ == 2, typ == 3, typ == 4], [0, 1, 2, 3])
    reg = np.zeros(len(a)); poly = np.where(typ == 1)[0]
    if (typ == 2).any():
        Lxy = (box["x"][1] - box["x"][0]) * (box["y"][1] - box["y"][0]); nS1 = int(round(Lxy))
        order = poly[np.argsort(a[poly, 5])]; reg[order[:nS1]] = 1; reg[order[nS1:]] = 2
    xyz = a[:, 3:6].copy()
    if wrap:
        for k, ax in enumerate("xy"): lo, hi = box[ax]; xyz[:, k] = lo + np.mod(xyz[:, k] - lo, hi - lo)
    C = np.column_stack([a[:, 0], typ, a[:, 1], xyz, role, reg])
    write(f"ovito/{out}.dump", [(0, C)], box, "%d %d %d %.4f %.4f %.4f %d %d", ["id", "type", "mol", "x", "y", "z", "role", "region"])

def mobility(tag, out, tmax=None):
    """Trajectory of an isothermal tau_alpha run (Phase 44 D, dt 0.005): crystal + film, coloured by displacement."""
    D = f"{B}/phase44-zds/data"; a, box = read_data(f"{D}/final_{tag}.data")
    sub = a[a[:, 2] == 2]; poly = a[a[:, 2] == 1]
    Lxy = (box["x"][1] - box["x"][0]) * (box["y"][1] - box["y"][0])
    frames = []; r0 = None; step = None
    with gzip.open(f"{D}/dump_{tag}_b1.gz", "rt") as f:
        L = f.read().split("ITEM: TIMESTEP\n")[1:]
    for blk in L:
        ls = blk.split("\n"); step = int(ls[0]); n = int(ls[2]); X = np.array([l.split() for l in ls[8:8 + n]], float)
        if r0 is None:
            r0 = X.copy(); reg = np.where(np.argsort(np.argsort(X[:, 3])) < round(Lxy), 1, 2)
        d = np.linalg.norm(X[:, 1:4] - r0[:, 1:4], axis=1)
        P = np.column_stack([X[:, 0], np.ones(n), np.zeros(n), X[:, 1:4], np.zeros(n), reg, d])
        S = np.column_stack([sub[:, 0], sub[:, 2], np.zeros(len(sub)), sub[:, 3:6], np.ones(len(sub)), np.zeros(len(sub)), np.zeros(len(sub))])
        frames.append((step, np.vstack([S, P])))
        if tmax and step * 0.005 > tmax: break
    write(f"ovito/{out}.dump.gz", frames, box, "%d %d %d %.4f %.4f %.4f %d %d %.4f", ["id", "type", "mol", "xu", "yu", "zu", "role", "region", "disp"])

from scipy.spatial import cKDTree

def poly_xyz(src):
    a, box = read_data(src); xyz = a[:, 3:6].copy()
    for k, ax in enumerate("xy"): lo, hi = box[ax]; xyz[:, k] = lo + np.mod(xyz[:, k] - lo, hi - lo)
    return a, box, xyz

# Files 10-12, 15-17 are made to read correctly with NO modifiers: the colour category is the particle TYPE
# (OVITO defaults: 1 red, 2 blue, 3 yellow, 4 purple), and side views are pre-cut to a 6-sigma slab (y in [12, 18]).
YCUT = (12.0, 18.0)
def _cut(C, side):
    return C[(C[:, 4] >= YCUT[0]) & (C[:, 4] < YCUT[1])] if side else C

def thick(src, out, side=True):
    """Phase 50 thick film. type: 2 crystal, 3 crystal-side monolayers 1-3 (lowest 2700 beads), 4 free-side monolayers 1-6
    (top 5400 beads), 1 interior. mono = monolayer (900 beads) from the nearer interface."""
    a, box, xyz = poly_xyz(src); typ = a[:, 2]; poly = np.where(typ == 1)[0]
    rank = np.empty(len(poly), int); rank[np.argsort(xyz[poly, 2])] = np.arange(len(poly)); n = len(poly)
    zone = np.zeros(len(a)); mono = np.zeros(len(a)); t = typ.copy()
    zone[poly] = np.where(rank < 2700, 1, np.where(rank >= n - 5400, 3, 2)); mono[poly] = np.minimum(rank // 900, (n - 1 - rank) // 900) + 1
    t[poly] = np.select([zone[poly] == 1, zone[poly] == 3], [3, 4], 1)
    C = np.column_stack([a[:, 0], t, a[:, 1], xyz, zone, mono])
    write(f"ovito/{out}.dump", [(0, _cut(C, side))], box, "%d %d %d %.4f %.4f %.4f %d %d", ["id", "type", "mol", "x", "y", "z", "zone", "mono"])

def thin_slice(src, out):
    """Thin film side slice: type 3 = bound layer (lowest 900 beads), 1 = rest, 2 = crystal."""
    a, box, xyz = poly_xyz(src); typ = a[:, 2]; poly = np.where(typ == 1)[0]; t = typ.copy()
    t[poly[np.argsort(xyz[poly, 2])[:900]]] = 3
    C = np.column_stack([a[:, 0], t, a[:, 1], xyz])
    write(f"ovito/{out}.dump", [(0, _cut(C, True))], box, "%d %d %d %.4f %.4f %.4f", ["id", "type", "mol", "x", "y", "z"])

def bound_layer(src, out, thr=0.5):
    """Bound layer only (lowest 900 beads) + crystal if any, for a TOP view. type 3 = ordered (|psi6| >= 0.5),
    1 = disordered, 2 = crystal. psi6 column kept for colour coding."""
    a, box, xyz = poly_xyz(src); typ = a[:, 2]; poly = np.where(typ == 1)[0]; L = box["x"][1] - box["x"][0]
    s1 = poly[np.argsort(xyz[poly, 2])[:900]]
    xy = xyz[s1, :2] - box["x"][0]; tr = cKDTree(xy % L, boxsize=[L, L]); psi = np.zeros(len(a))
    for k, nb in enumerate(tr.query_ball_point(xy % L, 1.4)):
        nb = [j for j in nb if j != k]
        if len(nb) < 2: continue
        d = xy[nb] - xy[k]; d -= L * np.round(d / L); psi[s1[k]] = abs(np.exp(6j * np.arctan2(d[:, 1], d[:, 0])).mean())
    keep = np.concatenate([s1, np.where(typ == 2)[0]]); t = typ.copy(); t[s1] = np.where(psi[s1] >= thr, 3, 1)
    C = np.column_stack([a[:, 0], t, a[:, 1], xyz, psi])[keep]
    write(f"ovito/{out}.dump", [(0, C)], box, "%d %d %d %.4f %.4f %.4f %.3f", ["id", "type", "mol", "x", "y", "z", "psi6"])
    print(f"   <|psi6|> of S1 = {psi[s1].mean():.3f}; ordered (>= {thr}) {np.mean(psi[s1] >= thr):.0%}")

def mobility_frame(tag, out, t_show, thr=0.5):
    """Single frame of a Phase 44 D run at t_show (tau), side slab. type 1 = moved >= 0.5 sigma since t = 0, 3 = moved less,
    2 = crystal. disp and region (1 = bound layer) kept."""
    D = f"{B}/phase44-zds/data"; a, box = read_data(f"{D}/final_{tag}.data"); sub = a[a[:, 2] == 2]; L = box["x"][1] - box["x"][0]
    with gzip.open(f"{D}/dump_{tag}_b1.gz", "rt") as f: blocks = f.read().split("ITEM: TIMESTEP\n")[1:]
    fr = []
    for blk in blocks:
        ls = blk.split("\n"); n = int(ls[2]); X = np.array([l.split() for l in ls[8:8 + n]], float); fr.append((int(ls[0]), X[np.argsort(X[:, 0])]))
    s0, X0 = fr[0]; st, X = min(fr, key=lambda f: abs((f[0] - s0) * 0.005 - t_show)); n = len(X0)
    reg = np.where(np.argsort(np.argsort(X0[:, 3])) < 900, 1, 2); d = np.linalg.norm(X[:, 1:4] - X0[:, 1:4], axis=1)
    xyz = X[:, 1:4].copy(); xyz[:, :2] = box["x"][0] + np.mod(xyz[:, :2] - box["x"][0], L)
    P = np.column_stack([X[:, 0], np.where(d >= thr, 1, 3), np.zeros(n), xyz, reg, d])
    sx = sub[:, 3:6].copy(); sx[:, :2] = box["x"][0] + np.mod(sx[:, :2] - box["x"][0], L)
    S = np.column_stack([sub[:, 0], sub[:, 2], np.zeros(len(sub)), sx, np.zeros(len(sub)), np.zeros(len(sub))])
    write(f"ovito/{out}.dump", [(st, _cut(np.vstack([S, P]), True))], box, "%d %d %d %.4f %.4f %.4f %d %.4f", ["id", "type", "mol", "x", "y", "z", "region", "disp"])
    print(f"   t = {(st - s0) * 0.005:.0f} tau; moved >= {thr} sigma: bound layer {np.mean(d[reg == 1] >= thr):.0%}, rest {np.mean(d[reg == 2] >= thr):.0%}")

def old():
    snapshot(f"{B}/phase44-zds/data/glass_h6_s1_e0.78_r1e-3.data", "01_film5sigma_eps0.78_glass")
    snapshot(f"{B}/phase43-rate/data/glass_h3_s1_e1.3_r1e-4.data" if os.path.exists(f"{B}/phase43-rate/data/glass_h3_s1_e1.3_r1e-4.data") else f"{B}/phase44-zds/data/glass_h3_s1_e2.0_r1e-3.data", "02_film2.7sigma_eps1.3_glass_aboveBulk")
    snapshot(f"{B}/phase44-zds/smoke/glass_smk_h3_e0.5_r1e-2.data", "03_film2.7sigma_eps0.5_dewetted")
    snapshot(f"{B}/phase43-rate/data/glass_free_h6_s1_r1e-3.data", "04_freestanding5sigma_glass")
    snapshot(f"{B}/phase47-brush/smoke/data/melt_g20_m.data", "05_brush_Ng20_film_melt_T1_SMOKE")
    snapshot(f"{B}/phase47-brush/data/melt_g20_s1_m.data", "08_brush_Ng20_film_melt_T1")
    snapshot(f"{B}/phase47-brush/data/melt_g100_s1_m.data", "09_brush_Ng100_film_melt_T1")
    mobility("a_h6_e0.5_s1_T0.46", "06_mobility_5sigma_eps0.5_T0.46")
    mobility("a_h6_e1.3_s1_T0.46", "07_mobility_5sigma_eps1.3_T0.46")

def new():
    P50, P49, P44, P43 = f"{B}/phase50-thick/data", f"{B}/phase49-smooth/data", f"{B}/phase44-zds/data", f"{B}/phase43-rate/data"
    thick(f"{P50}/glass_h80_s1_e1.3_r1e-4.data", "10_film64sigma_eps1.3_glass_thick")
    thin_slice(f"{P43}/glass_h3_s1_e1.3_r1e-4.data", "17_film2.7sigma_eps1.3_slice")
    bound_layer(f"{P44}/glass_h6_s1_e2.0_r1e-3.data", "11_boundlayer_rough_eps2.0")
    bound_layer(f"{P49}/glass_h6_s1_w6.36_r1e-3.data", "12_boundlayer_smooth_epsw6.36")
    mobility_frame("a_h6_e0.5_s1_T0.46", "15_mobility_frame_eps0.5_T0.46_t50", 50)
    mobility_frame("a_h6_e1.3_s1_T0.46", "16_mobility_frame_eps1.3_T0.46_t50", 50)

if __name__ == "__main__":
    import sys
    if "--new" in sys.argv: new()
    else: old(); new()
