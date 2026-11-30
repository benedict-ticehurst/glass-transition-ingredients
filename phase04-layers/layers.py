"""Phase 4: layer-resolved relaxation in free-standing films.

For each run (tag = h<h>_s<seed>_T<T> or bulk_T<T>) and each production block:
  - depth of each bead below the nearest surface, from its position at t = 0:
        d = h/2 - |z - z_c|,  h = sqrt(12 var z)  (same h as Phase 3)
  - in-plane self-intermediate scattering function per depth layer
        Fs(q, t) = < [cos(q dx) + cos(q dy)] / 2 >,  q = 7.0 (first S(q) peak)
  - tau_alpha = time at which Fs drops to 1/e
Blocks (independent time origins) are averaged.

Mobile-layer width: fit  ln tau(d) = ln tau_c - A exp(-d / xi)  for each T.

Usage: python layers.py              (all dumps)
       python layers.py --film h20_s1
"""
import argparse
import glob
import re
from collections import defaultdict

import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit

Q = 7.0
DT = 0.005
DBIN = 1.5            # layer width (sigma)

ap = argparse.ArgumentParser()
ap.add_argument("--film", default=None, help="only this film prefix, e.g. h20_s1")
args = ap.parse_args()


def read_frames(path):
    with open(path) as f:
        while True:
            line = f.readline()
            if not line:
                return
            if line.startswith("ITEM: TIMESTEP"):
                step = int(f.readline())
                f.readline(); n = int(f.readline())
                for _ in range(5):
                    f.readline()
                d = np.loadtxt([f.readline() for _ in range(n)])
                yield step, d[np.argsort(d[:, 0]), 1:4]


def tau_from(t, fs):
    """First crossing of 1/e, interpolated in log t. NaN if not reached."""
    target = np.exp(-1)
    below = np.where(fs < target)[0]
    below = below[below > 0]
    if len(below) == 0:
        return np.nan
    i = below[0]
    lt = np.interp(target, [fs[i], fs[i - 1]], [np.log(t[i]), np.log(t[i - 1])])
    return np.exp(lt)


def analyze_block(path, is_film):
    frames = list(read_frames(path))
    steps = np.array([s for s, _ in frames])
    r0 = frames[0][1]
    if is_film:
        z = r0[:, 2]
        zc = z.mean()
        h = np.sqrt(12 * z.var())
        depth = h / 2 - np.abs(z - zc)
        layer = np.clip((depth // DBIN).astype(int), 0, None)
    else:
        h = np.nan
        layer = np.zeros(len(r0), int)
    nl = layer.max() + 1
    fs = np.zeros((nl, len(frames)))
    msd = np.zeros((nl, len(frames)))
    for k, (_, r) in enumerate(frames):
        dr = r - r0
        c = 0.5 * (np.cos(Q * dr[:, 0]) + np.cos(Q * dr[:, 1]))
        m = dr[:, 0] ** 2 + dr[:, 1] ** 2
        for L in range(nl):
            sel = layer == L
            fs[L, k] = c[sel].mean()
            msd[L, k] = m[sel].mean()
    counts = np.bincount(layer, minlength=nl)
    return steps * DT, fs, msd, counts, h


# ---- collect runs ----
runs = defaultdict(list)
for f in sorted(glob.glob("dumps/*_b*.lammpstrj")):
    tag = re.sub(r"_b\d+\.lammpstrj$", "", f.split("/")[-1])
    if tag == "test" or tag.startswith("test"):
        continue
    if args.film and not (tag.startswith(args.film + "_T") or tag.startswith("bulk_T")):
        continue
    runs[tag].append(f)
if not runs:
    raise SystemExit("No dumps found in dumps/.")

results = {}     # tag -> dict
for tag, files in sorted(runs.items()):
    is_film = not tag.startswith("bulk")
    T = float(re.search(r"_T([\d.]+)$", tag).group(1))
    blocks = [analyze_block(f, is_film) for f in files]
    nl = min(b[1].shape[0] for b in blocks)
    t = blocks[0][0]
    nfr = min(len(b[0]) for b in blocks)
    fs = np.mean([b[1][:nl, :nfr] for b in blocks], axis=0)
    msd = np.mean([b[2][:nl, :nfr] for b in blocks], axis=0)
    counts = np.sum([b[3][:nl] for b in blocks], axis=0)
    h = np.mean([b[4] for b in blocks]) if is_film else np.nan
    t = t[:nfr]
    taus = np.array([tau_from(t[1:], fs[L, 1:]) for L in range(nl)])
    depth = (np.arange(nl) + 0.5) * DBIN
    results[tag] = dict(T=T, film=is_film, t=t, fs=fs, msd=msd, tau=taus,
                        depth=depth, counts=counts, h=h, nblk=len(blocks))

# ---- print ----
bulk_tau = {r["T"]: r["tau"][0] for r in results.values() if not r["film"]}
rows = []
for tag, r in sorted(results.items(), key=lambda kv: (kv[1]["film"], kv[0])):
    if not r["film"]:
        print(f"{tag:<22} bulk                      tau = {r['tau'][0]:8.2f}  ({r['nblk']} blocks)")
        continue
    print(f"\n{tag}  (h = {r['h']:.2f}, {r['nblk']} blocks)")
    print(f"  {'depth':>6} {'beads':>6} {'tau_alpha':>10} {'tau/tau_bulk':>13}")
    tb = bulk_tau.get(r["T"], np.nan)
    for d, n, tau in zip(r["depth"], r["counts"], r["tau"]):
        print(f"  {d:6.2f} {n // r['nblk']:6d} {tau:10.2f} {tau / tb:13.3f}")
    # mobile-layer width
    ok = np.isfinite(r["tau"]) & (r["counts"] > 0.02 * r["counts"].sum())
    xi = np.nan
    if ok.sum() >= 4:
        try:
            fn = lambda d, lnc, A, xi: lnc - A * np.exp(-d / xi)
            p, _ = curve_fit(fn, r["depth"][ok], np.log(r["tau"][ok]),
                             p0=[np.log(np.nanmax(r["tau"])), 2.0, 1.5], maxfev=20000)
            xi = p[2]
            r["fit"] = p
        except RuntimeError:
            pass
    r["xi"] = xi
    # model-free: depth where tau reaches half the bulk value
    ratio = r["tau"] / tb
    dh = np.nan
    above = np.where(ok & (ratio >= 0.5))[0]
    if len(above) and above[0] > 0:
        i = above[0]
        dh = np.interp(0.5, ratio[i - 1:i + 1], r["depth"][i - 1:i + 1])   # first crossing
    r["dhalf"] = dh
    print(f"  mobile-layer width xi = {xi:.2f} sigma   d(tau = tau_bulk/2) = {dh:.2f} sigma"
          f"   centre tau/tau_bulk = {ratio[ok][-1]:.2f}")
    rows.append((tag, r["T"], r["h"], xi, dh, np.nanmax(r["tau"]), tb))

with open("layers_summary.csv", "w") as out:
    out.write("tag,T,h,xi,d_half,tau_center,tau_bulk\n")
    for row in rows:
        out.write(",".join(str(round(v, 4)) if isinstance(v, float) else str(v) for v in row) + "\n")

# ---- figures ----
films = [r for r in results.values() if r["film"]]
Ts = sorted({r["T"] for r in films})
fig, axes = plt.subplots(1, 3, figsize=(16, 4.8))
# (a) Fs per layer at the lowest T of the first film
if films:
    r = min(films, key=lambda r: r["T"])
    cols = plt.cm.plasma(np.linspace(0, 0.85, len(r["depth"])))
    for L, c in enumerate(cols):
        axes[0].semilogx(r["t"][1:], r["fs"][L, 1:], color=c, label=f"d = {r['depth'][L]:.1f}")
    bk = [b for b in results.values() if not b["film"] and b["T"] == r["T"]]
    if bk:
        axes[0].semilogx(bk[0]["t"][1:], bk[0]["fs"][0, 1:], "k--", label="bulk")
    axes[0].axhline(np.exp(-1), color="gray", lw=0.8)
    axes[0].set_title(f"Fs(q=7, t) by depth, T = {r['T']}")
    axes[0].set_xlabel("t (τ)")
    axes[0].set_ylabel("Fs")
    axes[0].legend(fontsize=7)
# (b) tau vs depth for every T
cT = dict(zip(Ts, plt.cm.coolwarm(np.linspace(0, 1, len(Ts)))[::-1]))
for r in films:
    axes[1].semilogy(r["depth"], r["tau"], "o-", color=cT[r["T"]], ms=4, label=f"T = {r['T']}")
    if "fit" in r:
        dd = np.linspace(0, r["depth"].max(), 100)
        lnc, A, xi = r["fit"]
        axes[1].semilogy(dd, np.exp(lnc - A * np.exp(-dd / xi)), ":", color=cT[r["T"]])
    if r["T"] in bulk_tau:
        axes[1].axhline(bulk_tau[r["T"]], color=cT[r["T"]], ls="--", lw=0.8)
axes[1].set_xlabel("depth below surface d (σ)")
axes[1].set_ylabel("τ_α (τ)")
axes[1].set_title("Relaxation time vs depth (dashed: bulk)")
axes[1].legend(fontsize=7)
# (c) xi vs T
for i, r in enumerate(sorted(films, key=lambda r: r["T"])):
    axes[2].plot(r["T"], r["xi"], "o", color="tab:blue", label="ξ (exp fit)" if i == 0 else None)
    axes[2].plot(r["T"], r["dhalf"], "s", color="tab:red", label="d where τ = τ_bulk/2" if i == 0 else None)
axes[2].set_xlabel("T")
axes[2].set_ylabel("mobile-layer width (σ)")
axes[2].legend(fontsize=8)
axes[2].set_title("Does the mobile layer grow on cooling?")
fig.tight_layout()
fig.savefig("figures/layers.png", dpi=200)
print("\nSaved figures/layers.png and layers_summary.csv")
