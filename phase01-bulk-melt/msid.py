"""Check equilibration of KG melts with mean-square internal distances.

<R^2(n)>/n = mean squared distance between beads n apart along a chain, over n.
For an equilibrated melt it rises and then flattens at a plateau (~1.7-1.8 for
flexible KG at rho = 0.85; Auhl et al., J. Chem. Phys. 119, 12718 (2003)).
Signs of NOT equilibrated: the curve still changes between frames, or it has
a bump/dip at intermediate n.

Drift test: average MSID over N/4 <= n <= N/2 for each frame, then compare the
first and second half of the run. Error = chain-to-chain scatter / sqrt(chains).
(Using only n = N-1 is too noisy: one sample per chain.)

Usage: python msid.py            (all dumps/equil_N*.lammpstrj)
"""
import glob
import re
import numpy as np
import matplotlib.pyplot as plt


def read_frames(path):
    """Yield (timestep, array[id, mol, xu, yu, zu] sorted by id)."""
    with open(path) as f:
        while True:
            line = f.readline()
            if not line:
                return
            if line.startswith("ITEM: TIMESTEP"):
                step = int(f.readline())
                f.readline(); n = int(f.readline())
                for _ in range(4): f.readline()
                f.readline()                       # ITEM: ATOMS ...
                d = np.loadtxt([f.readline() for _ in range(n)])
                yield step, d[np.argsort(d[:, 0])]


def msid(d, N):
    r = d[:, 2:5].reshape(-1, N, 3)        # chains x beads x xyz
    out = np.empty(N - 1)
    for n in range(1, N):
        out[n - 1] = np.mean(np.sum((r[:, n:] - r[:, :-n]) ** 2, axis=2)) / n
    return out


files = sorted(glob.glob("dumps/equil_N*.lammpstrj"),
               key=lambda f: (int(re.search(r"N(\d+)", f).group(1)), f))
if not files:
    raise SystemExit("No dumps yet. Run ./run_equil.sh first.")

fig, axes = plt.subplots(1, len(files), figsize=(4.5 * len(files), 4), squeeze=False)
print(f"{'file':<34} {'<Ree^2>/(N-1)':>13} {'mid-n 1st half':>15} {'2nd half':>9} {'err':>6}  verdict")
for ax, f in zip(axes[0], files):
    N = int(re.search(r"N(\d+)", f).group(1))
    frames = list(read_frames(f))
    cmap = plt.cm.viridis(np.linspace(0, 1, len(frames)))
    curves = []
    for (step, d), c in zip(frames, cmap):
        m = msid(d, N)
        curves.append(m)
        ax.plot(np.arange(1, N), m, color=c, lw=1)
    curves = np.array(curves)
    lo, hi = max(1, N // 4), max(2, N // 2)
    mid, err = [], []
    for step, d in frames:
        r = d[:, 2:5].reshape(-1, N, 3)
        per_chain = np.mean([np.sum((r[:, n:] - r[:, :-n]) ** 2, axis=2).mean(axis=1) / n
                             for n in range(lo, hi + 1)], axis=0)
        mid.append(per_chain.mean())
        err.append(per_chain.std() / np.sqrt(len(per_chain)))
    mid = np.array(mid)
    h = len(mid) // 2
    a1 = mid[1:h].mean() if h > 1 else np.nan
    a2, e = mid[h:].mean(), np.mean(err)
    ok = "OK" if abs(a2 - a1) < e else "DRIFTING - run longer"
    if len(mid) < 6:
        a1, ok = np.nan, f"only {len(mid)} frames - still running?"
    name = f.split("/")[-1].replace(".lammpstrj", "")
    print(f"{name:<34} {curves[-1, -1]:13.3f} {a1:15.3f} {a2:9.3f} {e:6.3f}  {ok}")
    ax.axhspan(1.7, 1.8, color="gray", alpha=0.2, label="KG plateau (Auhl 2003)")
    ax.set_xscale("log")
    ax.set_xlabel("n (beads apart)")
    ax.set_title(f"{name}\n(dark = early, yellow = late)", fontsize=10)
    ax.set_ylim(0.8, 2.2)
axes[0, 0].set_ylabel(r"$\langle R^2(n)\rangle / n$")
axes[0, 0].legend(fontsize=8, loc="lower right")
fig.tight_layout()
fig.savefig("figures/msid.png", dpi=150)
print("Saved figures/msid.png  (OK = 1st/2nd-half change smaller than the error)")
