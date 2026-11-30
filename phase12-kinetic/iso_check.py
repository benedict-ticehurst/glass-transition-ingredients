"""Phase 12: is the adsorbed layer in equilibrium during cooling? Cooling state vs long isothermal runs.

Same starting film (h20_s1). Isothermal runs (Phase 8 rough 0.78, Phase 4 free): quench 1.0 -> T in 100 tau,
hold neq, then 4 blocks (dumps at log-spaced times; we use each block's first and last frame).
Cooling runs (Phase 10, q = 1e-3, seed 1): frames within +-0.005 of T.
If the cooling state at T equals the long-time isothermal state, the slab was in equilibrium at T during
cooling, so its 'Tg' cannot be a kinetic freezing at that T. Quantities: t0 = slab-0 thickness (8 equal-count
slabs, as local_tg.py), n1 = first-layer beads per sigma^2 (z < 1.35 above the substrate; rough only),
f_low = fraction of them at z < 0.85 (hollow sites).
Usage: python iso_check.py
"""
import glob
import numpy as np

NS, Z1, ZL, AREA = 8, 1.35, 0.85, 900.0


def frames(path, want=None):
    with open(path) as f:
        k = 0
        while True:
            line = f.readline()
            if not line:
                return
            if line.startswith("ITEM: TIMESTEP"):
                step = int(f.readline()); f.readline(); n = int(f.readline())
                for _ in range(4):
                    f.readline()
                cols = f.readline().split()[2:]
                c = cols.index("zu") if "zu" in cols else cols.index("z")
                if want is None or k in want:
                    yield step, np.fromiter((float(f.readline().split()[c]) for _ in range(n)), float, n)
                else:
                    for _ in range(n):
                        f.readline()
                k += 1


def meas(z, rough):
    zs = np.sort(z); p = np.array_split(zs, NS)
    t0 = 2 * (p[1][0] - np.median(p[0]))
    t7 = 2 * (np.median(p[-1]) - p[-2][-1])
    if not rough:
        return t0, t7, np.nan, np.nan
    L1 = zs[zs < Z1]
    return t0, t7, len(L1) / AREA, np.mean(L1 < ZL)


def cooling(dump, cool, T, rough):
    c = np.loadtxt(cool, comments="#"); st, Tc = c[:, 0], c[:, 1]
    v = [meas(z, rough) for s, z in frames(dump) if abs(np.interp(s, st, Tc) - T) <= 0.005]
    return np.mean(v, 0), len(v)


def nframes(path):
    return sum(1 for l in open(path) if l.startswith("ITEM: TIMESTEP"))


print("t0 = slab-0 thickness, t7 = top slab, n1 = layer-1 beads/sigma^2, f_low = hollow fraction")
for sysname, rough, iso_pat, dump, cool in [
        ("rough 0.78", True, "../phase08-rough/dumps/h20_s1_e0.78_T{T:.2f}_b{b}.lammpstrj",
         "../phase10-local-tg/dumps/z_rough_h20_s1_e0.78_r1e-3.lammpstrj", "../phase10-local-tg/data/cool_rough_h20_s1_e0.78_r1e-3.dat"),
        ("free", False, "../phase04-layers/dumps/h20_s1_T{T:.2f}_b{b}.lammpstrj",
         "../phase10-local-tg/dumps/z_free_h20_s1_r1e-3.lammpstrj", "../phase10-local-tg/data/cool_free_h20_s1_r1e-3.dat")]:
    print(f"\n== {sysname} (h20_s1)")
    print(f"{'T':>5} {'state':>22} {'t0':>6} {'t7':>6} {'n1':>6} {'f_low':>6}")
    for T in (0.60, 0.55, 0.50, 0.47):
        files = [iso_pat.format(T=T, b=b) for b in range(1, 5)]
        if not all(glob.glob(f) for f in files):
            continue
        m, n = cooling(dump, cool, T, rough)
        print(f"{T:5.2f} {'cooling q=1e-3 (%d fr)' % n:>22} " + " ".join(f"{x:6.3f}" for x in m))
        for b, f in zip(range(1, 5), files):
            nf = nframes(f)
            for lab, idx in (("start", 0), ("end", nf - 1)):
                v = [meas(z, rough) for _, z in frames(f, {idx})][0]
                print(f"{'':5} {'iso block %d %s' % (b, lab):>22} " + " ".join(f"{x:6.3f}" for x in v))
