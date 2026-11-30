"""Phase 37: equilibration check of the N = 1000 melts (pre-declared criteria V1–V5, README).
MSID(n) = <|r_{i+n} − r_i|²>/n over all chains and i, chains rebuilt from bonds in each snapshot (chains.py).
Reference at short scales: the Phase 1 N = 100 melt (equilibrated by brute-force MD, 4M+ steps).
Usage: python msid37.py            (SMOKE=1: smoke/data/snap_s_*.data, mechanics only)
"""
import os, glob, re
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import chains as C

os.chdir(os.path.dirname(os.path.abspath(__file__)))
SMOKE = os.environ.get("SMOKE") == "1"
DD = "smoke/data" if SMOKE else "data"
MELTS = ["s"] if SMOKE else ["m1", "m2", "m3", "m4"]
LOG = []
def say(*a):
    s = " ".join(str(x) for x in a); print(s); LOG.append(s)

def msid(fn, ns):
    d = C.read_data(fn); ch = C.chains(d["ids"], d["bonds"]); N = len(ch[0])
    lens = {len(c) for c in ch}
    idx = np.empty(d["ids"].max() + 1, int); idx[d["ids"]] = np.arange(len(d["ids"]))
    P = np.array([C.unwrap_chain(d["pos"][idx[c]], d["L"]) for c in ch])            # (chains, N, 3)
    pc = np.array([np.mean(np.sum((P[:, n:] - P[:, :-n]) ** 2, -1), 1) / n for n in ns if n < N]).T   # (chains, n)
    ree = np.mean(np.sum((P[:, -1] - P[:, 0]) ** 2, -1)) / (N - 1)
    return pc.mean(0), ree, len(ch), lens, pc

def snaps(m):
    f = glob.glob(f"{DD}/snap_{m}_*.data")
    return sorted(f, key=lambda x: int(re.search(r"_(\d+)\.data$", x).group(1)))

NS = np.unique(np.round(np.logspace(0, np.log10(999), 45)).astype(int))
NS100 = NS[NS < 100]
ref, _, _, _, _ = msid("../phase01-bulk-melt/data/equil_N100.data", NS100)
say("Phase 37: equilibration check, N = 1000 melts" + ("   [SMOKE]" if SMOKE else ""))
say("reference: Phase 1 N = 100 melt, MSID at n = 5, 20, 50: " + ", ".join(f"{ref[np.argmin(abs(NS100 - n))]:.3f}" for n in (5, 20, 50)))

R, PC = {}, {}
topo_ok = True
for m in MELTS:
    fs = snaps(m); R[m] = []
    for f in fs:
        v, ree, nc, lens, pc = msid(f, NS); R[m].append((v, ree)); PC[m] = pc
        if lens != {1000} and not SMOKE: topo_ok = False
        if SMOKE and len(lens) != 1: topo_ok = False
    say(f"  {m}: {len(fs)} snapshots; chains {nc}, lengths {sorted(lens)}; final Ree²/(N−1) {R[m][-1][1]:.3f}")
    # swaps from the log: last thermo line before each Loop time
    lg = f"{'smoke/log.eqsmoke' if SMOKE else f'logs/log.equil_{m}'}"
    if os.path.exists(lg):
        acc, last = 0, None
        for l in open(lg):
            if re.match(r"^\s+\d+\s+[\d.]+\s+", l): last = l.split()
            if l.startswith("Loop time") and last is not None and len(last) == 7: acc += int(last[5]); last = None
        say(f"       accepted swaps {acc} ({acc / nc:.1f} per chain)")

BINS = [(5, 30), (30, 100), (100, 300), (300, 1000)]
def binmean(v, lo, hi):
    s = (NS >= lo) & (NS < hi); return v[s[:len(v)]].mean()

say("\n-- MSID by n-bin per snapshot (mean over melts) --")
K = min(len(R[m]) for m in MELTS)
mean_curve = [np.mean([R[m][k][0] for m in MELTS], 0) for k in range(K)]
say("   snap " + "".join(f"  n {lo}–{hi - 1}" for lo, hi in BINS) + "   Ree²/(N−1)")
for k in range(K):
    say(f"   {k:4d} " + "".join(f"{binmean(mean_curve[k], lo, hi):10.3f}" for lo, hi in BINS) + f"   {np.mean([R[m][k][1] for m in MELTS]):.3f}")

if K >= 4:
    last = np.mean(mean_curve[-2:], 0); prev = np.mean(mean_curve[-4:-2], 0)
    say("\n== Validation (pre-declared) ==")
    say(f"V1 topology: every snapshot 64 linear chains of 1000 -> {'PASS' if topo_ok else 'FAIL'}")
    dev = np.max(np.abs(last[:len(ref)][NS100 >= 5] / ref[NS100 >= 5] - 1))
    say(f"V2 short scales: final MSID at 5 ≤ n < 100 within 3 % of the N = 100 melt: max |dev| {100 * dev:.1f} % -> {'PASS' if dev <= 0.03 else 'FAIL'}")
    ch = [abs(binmean(last, lo, hi) / binmean(prev, lo, hi) - 1) for lo, hi in BINS]
    per = [max(abs(binmean(np.mean([R[m][k][0] for k in (K - 2, K - 1)], 0), lo, hi) /
                   binmean(np.mean([R[m][k][0] for k in (K - 4, K - 3)], 0), lo, hi) - 1) for lo, hi in BINS) for m in MELTS]
    say(f"V3 stationarity: last 2 vs previous 2 snapshots, per n-bin (melt mean ≤ 2 %, each melt ≤ 4 %): "
        + ", ".join(f"{100 * c:.1f} %" for c in ch) + f"; worst melt {100 * max(per):.1f} % -> {'PASS' if max(ch) <= 0.02 and max(per) <= 0.04 else 'FAIL'}")
    base = binmean(last, 50, 100); allpc = np.vstack([PC[m] for m in MELTS])          # final snapshot, all chains
    rng = np.random.default_rng(37); bs = allpc[rng.integers(0, len(allpc), (1000, len(allpc)))].mean(1)
    ok = True; rows = []
    for lo, hi in BINS[2:]:
        v = binmean(last, lo, hi); se = np.std([binmean(b, lo, hi) for b in bs]); dv = v / base - 1
        good = abs(dv) <= 0.05 or abs(v - base) <= 2 * se; ok &= good
        rows.append(f"n {lo}–{hi - 1}: {v:.3f} ({100 * dv:+.1f} %, SE {se:.3f})")
    say(f"V4 shape: MSID at n ≥ 100 within ±5 % (or 2 chain-bootstrap SE) of its 50–99 mean {base:.3f}: " + "; ".join(rows) + f" -> {'PASS' if ok else 'FAIL'}")

fig, ax = plt.subplots(figsize=(7, 4.5))
ax.plot(NS100, ref, color="#5f5e58", lw=2, label="N = 100 melt (Phase 1)")
cols = plt.cm.viridis(np.linspace(0, 0.9, K))
for k in range(K):
    ax.plot(NS[:len(mean_curve[k])], mean_curve[k], color=cols[k], lw=1.2, label=f"N = 1000, snapshot {k}" if k in (0, K - 1) else None)
ax.set_xscale("log"); ax.set_xlabel("n (bonds apart)"); ax.set_ylabel("⟨R²(n)⟩ / n  (σ²)"); ax.legend(fontsize=8, frameon=False)
ax.set_title("Phase 37: internal distances, mean over melts")
fig.tight_layout(); fig.savefig("smoke/msid_smoke.png" if SMOKE else "figures/msid37.png", dpi=120)
open("smoke/msid_smoke.out" if SMOKE else "logs/msid37.out", "w").write("\n".join(LOG) + "\n")
