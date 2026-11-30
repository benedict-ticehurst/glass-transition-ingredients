"""Phase 48 A: layer-transfer (composition) model of thin-film energy Tg. Analysis only, existing data (Phases 43-44).
A film's total-PE curve is exactly the bead-weighted sum of its layers' curves. The model asks whether layers measured
in 5σ films (h6, same ε, same rate) are TRANSFERABLE: build a synthetic film of N_X beads from
  B1, B2 = lowest 900 + next 900 beads (1 bead/σ² each, counted up from the crystal)  [from h6, same ε, same q]
  T1, T2 = top 900 + next 900 beads (counted down from the free surface)              [from h6, same ε, same q]
  interior = bulk melt per-bead PE (same q)                                           [Phase 43 melts]
filled bottom-up B1, B2, then top-down T1, T2, then interior; fit the synthetic seed-mean curve with the same pooled hinge
as the measured film's seed-mean curve. Prediction error = Tg(synthetic) − Tg(measured); bootstrap over seeds of both.
Layers are bead-count layers built from the 1σ slab files with fractional slab allocation (uniform PE within a slab).
Null models: N0 'no composition' = measured h6 film − bulk at the same ε (thickness-independent shift);
             N1 'linear mixing' = bead-weighted mean of the layers' own hinge Tgs.
Usage: python compose48.py   (SMOKE=1 for 3 seeds per set)   -> logs/compose48.out
"""
import os, numpy as np
from scipy import stats
os.chdir(os.path.dirname(os.path.abspath(__file__)))
SMOKE = os.environ.get("SMOKE") == "1"
src = open("../phase32-box/box.py").read()
ns = {"np": np, "stats": stats, "rng": np.random.default_rng(48), "NBOOT": 1000, "os": os}
exec(src[src.index("TC = np.round"):src.index("# ---------------------------------------------------------------- data")], ns)
TC, hinge_pooled, coverage = ns["TC"], ns["hinge_pooled"], ns["coverage"]
rng = np.random.default_rng(48); NB = 1000; L1 = 900.0
P43, P44 = "../phase43-rate/data", "../phase44-zds/data"
LOG = []
def say(*a): s = " ".join(str(x) for x in a); print(s); LOG.append(s)

def read_lay(f):
    L = open(f).read().splitlines(); i, out = 0, []
    while i < len(L):
        p = L[i].split()
        if len(p) == 3 and not L[i].startswith("#"):
            n = int(p[1]); out.append((int(p[0]), np.array([l.split() for l in L[i + 1:i + 1 + n]], float))); i += n + 1
        else: i += 1
    return out
def take(c, pe, n0, n1):
    """mean PE of beads n0..n1 counted along the slab order (fractional slabs, uniform PE within a slab)"""
    cum = np.concatenate([[0], np.cumsum(c)]); w = np.clip(np.minimum(cum[1:], n1) - np.maximum(cum[:-1], n0), 0, None)
    return (w * pe).sum() / w.sum() if w.sum() > 0 else np.nan
def layers(cool, lay):
    d = np.loadtxt(cool); tmap = dict(zip(d[:, 0].astype(int), d[:, 1])); T, rows = [], []
    for ts, r in read_lay(lay):
        if ts not in tmap: continue
        c, pe = r[:, 1], r[:, 3]; N = c.sum(); ct, pt = c[::-1], pe[::-1]
        rows.append([take(c, pe, 0, L1), take(c, pe, L1, 2 * L1), take(ct, pt, 0, L1), take(ct, pt, L1, 2 * L1),
                     (c * pe).sum() / N, N]); T.append(tmap[ts])
    T = np.array(T); o = np.argsort(T); R = np.array(rows)[o]
    return {k: np.interp(TC, T[o], R[:, j]) for j, k in enumerate(["B1", "B2", "T1", "T2", "film", "N"])}
def fpath(H, e, s, q):
    d = P43 if (e == "1.3" and H != "h10") else P44
    return f"{d}/cool_{H}_s{s}_e{e}_r{q}.dat", f"{d}/lay_{H}_s{s}_e{e}_r{q}.dat"
def load_set(H, e, q):
    out = []
    for s in (range(1, 4) if SMOKE else range(1, 13)):
        c, l = fpath(H, e, s, q); g = c.replace("/cool_", "/glass_").replace(".dat", ".data")
        if not (os.path.exists(c) and os.path.exists(l) and os.path.exists(g)): continue
        if coverage(g, 30.0)[0] > 0: continue
        out.append(layers(c, l))
    return out
def bulk(q):
    B = []
    for m in range(1, 13):
        f = f"{P43}/cool_bulk_m{m}_r{q}.dat"
        if os.path.exists(f):
            d = np.loadtxt(f); o = np.argsort(d[:, 1]); B.append(np.interp(TC, d[o, 1], d[o, 5]))
    return np.array(B)
def weights(N):
    """bead counts per component for a film of N beads: B1, B2 bottom-up, then T1, T2 top-down, rest interior"""
    w = {}; left = N
    for k in ("B1", "B2", "T1", "T2"): w[k] = min(L1, max(left, 0)); left -= w[k]
    w["int"] = max(left, 0); return w
def synth(ref, bk, N):
    w = weights(N); y = sum(w[k] * ref[k] for k in ("B1", "B2", "T1", "T2")) + w["int"] * bk
    return y / N
tg = lambda y: hinge_pooled((y - y[-1])[None])[0]
def tg_boot(Y):
    n = len(Y); idx = rng.integers(0, n, (NB, n)); M = Y[idx].mean(1); return hinge_pooled(M - M[:, -1:])

SETS = [("h6", e, "1e-3") for e in ("0.5", "0.78", "1.0", "1.3", "2.0")] + [("h3", e, "1e-3") for e in ("1.0", "1.3", "2.0")] + [("h4", e, "1e-3") for e in ("0.78", "1.0", "1.3", "2.0")] + \
       [("h10", e, "1e-3") for e in ("0.5", "0.78", "1.0", "1.3", "2.0")] + \
       [(H, "1.3", q) for H in ("h3", "h4") for q in ("3e-3", "3e-4", "1e-4")]
if SMOKE: SETS = [("h3", "1.3", "1e-3"), ("h10", "0.78", "1e-3")]
say("Phase 48 A: layer-transfer composition model" + ("   [SMOKE]" if SMOKE else ""))
REF, BK, RES = {}, {}, []
for H, e, q in SETS:
    if (e, q) not in REF: REF[(e, q)] = load_set("h6", e, q)
    if q not in BK: BK[q] = bulk(q)
    tgt, ref, bk = load_set(H, e, q), REF[(e, q)], BK[q]
    if len(tgt) < 3: say(f"  {H} ε{e} q{q}: only {len(tgt)} continuous films, skipped"); continue
    N = np.mean([t["N"].mean() for t in tgt])
    Ymeas = np.array([t["film"] for t in tgt]); tg_meas = tg(Ymeas.mean(0)); bt_meas = tg_boot(Ymeas)
    R = {k: np.array([r[k] for r in ref]) for k in ("B1", "B2", "T1", "T2", "film")}
    ysyn = synth({k: R[k].mean(0) for k in R}, bk.mean(0), N); tg_syn = tg(ysyn)
    # bootstrap: resample reference films, bulk melts and target films independently
    bt_syn = []
    for b in range(NB // 5):
        ir, ib = rng.integers(0, len(ref), len(ref)), rng.integers(0, len(bk), len(bk))
        bt_syn.append(tg(synth({k: R[k][ir].mean(0) for k in R}, bk[ib].mean(0), N)))
    bt_syn = np.array(bt_syn); d = tg_syn - tg_meas
    dlo, dhi = np.percentile(bt_syn - bt_meas[:len(bt_syn)], [2.5, 97.5])
    tg_bulk = tg(bk.mean(0)); tg_h6 = tg(R["film"].mean(0))
    w = weights(N); lay_tg = {k: tg(R[k].mean(0)) for k in ("B1", "B2", "T1", "T2")}
    n1 = (sum(w[k] * lay_tg[k] for k in lay_tg) + w["int"] * tg_bulk) / N
    RES.append(dict(H=H, e=e, q=q, n=len(tgt), N=N, meas=tg_meas - tg_bulk, syn=tg_syn - tg_bulk, d=d, lo=dlo, hi=dhi,
                    n0=tg_h6 - tg_bulk, n1=n1 - tg_bulk, fB=(w["B1"] + w["B2"]) / N))
    r = RES[-1]
    say(f"  {H:3s} ε{e:4s} q{q:5s} n{r['n']:2d} N{N:6.0f} bound share {r['fB']:.2f} | meas {r['meas']:+.3f}  model {r['syn']:+.3f}"
        f"  model−meas {d:+.3f} [{dlo:+.3f}, {dhi:+.3f}] | N0 {r['n0']:+.3f}  N1 {r['n1']:+.3f}")
np.save("logs/compose48_res.npy", RES, allow_pickle=True)
open("logs/compose48" + ("_smoke" if SMOKE else "") + ".out", "w").write("\n".join(LOG) + "\n")
