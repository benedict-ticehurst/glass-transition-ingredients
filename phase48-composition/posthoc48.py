"""Phase 48 post hoc (written after grade48.py; not pre-registered).
(1) Where does layer transfer fail? Pooled hinge Tg of each bead-count layer (B1, B2, T1, T2) in h3/h4/h10 vs the same layer in
    h6 at the same ε and q: positive = the layer freezes higher in the thinner film. Also B1 per-bead PE at T 0.21 vs h6.
(2) Strings: fit ln τα = A + B·L*/T to the 'rest' points; mean residual by ε (slowing not carried by string length).
"""
import os, numpy as np
os.chdir(os.path.dirname(os.path.abspath(__file__)))
os.environ["SMOKE"] = "0"
src = open("compose48.py").read()
ns = {"__file__": os.path.abspath("compose48.py")}
exec(src[:src.index("SETS = [")], ns)
load_set, tg, TC = ns["load_set"], ns["tg"], ns["TC"]
LOG = []
def say(*a): s = " ".join(str(x) for x in a); print(s); LOG.append(s)
say("Phase 48 post hoc (1): layer Tg in thinner film minus the same layer in h6 (pooled hinge), and B1 PE at T 0.21")
cache = {}
def L(H, e, q):
    if (H, e, q) not in cache: cache[(H, e, q)] = load_set(H, e, q)
    return cache[(H, e, q)]
def layer_tg(S, k): return tg(np.mean([s[k] for s in S], 0))
for H, e, q in [("h3", e, "1e-3") for e in ("1.0", "1.3", "2.0")] + [("h4", e, "1e-3") for e in ("0.78", "1.0", "1.3", "2.0")] + \
               [("h3", "1.3", q) for q in ("3e-3", "3e-4", "1e-4")] + [("h10", e, "1e-3") for e in ("0.78", "1.3")]:
    S, R = L(H, e, q), L("h6", e, q)
    if len(S) < 3: continue
    parts = []
    for k in ("B1", "B2", "T1"):
        if H == "h3" and k == "T1": continue   # h3 has only 500 beads above B2: T1 overlaps B2
        parts.append(f"{k} {layer_tg(S, k) - layer_tg(R, k):+.3f}")
    dpe = np.mean([s["B1"][0] for s in S]) - np.mean([s["B1"][0] for s in R])
    say(f"  {H:3s} ε{e:4s} q{q:5s}: " + "  ".join(parts) + f"   | B1 PE(0.21) − h6: {dpe:+.4f}")
say("  h6 layer Tgs (absolute): " + "; ".join(f"ε{e} " + " ".join(f"{k} {layer_tg(L('h6', e, '1e-3'), k):.3f}" for k in ('B1', 'B2', 'T1', 'T2'))
                                             for e in ("0.78", "1.3", "2.0")))
say("\nPhase 48 post hoc (2): string-model residuals, rest region")
ROWS = list(np.load("logs/strings48_rows.npy", allow_pickle=True))
R = [r for r in ROWS if r[2] == "rest" and np.isfinite(r[3])]
x = np.array([r[4] / r[1] for r in R]); y = np.log([r[3] for r in R]); B, A = np.polyfit(x, y, 1); res = y - (A + B * x)
say(f"  fit ln τα = {A:.2f} + {B:.2f} L*/T over {len(R)} points; residual SD {res.std():.3f}")
for e in ("0.5", "0.78", "1.0", "1.3", "2.0"):
    m = np.array([r[0] == e for r in R]); say(f"   ε{e:4s} mean residual {res[m].mean():+.3f} (n {m.sum()})  -> τα factor ×{np.exp(res[m].mean()):.2f} beyond strings")
say("  rest τα at T 0.46 by ε: " + "  ".join(f"ε{r[0]} {r[3]:.0f}" for r in R if abs(r[1] - 0.46) < 1e-6))
say("  rest L* at T 0.46 by ε: " + "  ".join(f"ε{r[0]} {r[4]:.2f}" for r in R if abs(r[1] - 0.46) < 1e-6))
open("logs/posthoc48.out", "w").write("\n".join(LOG) + "\n")

# (3) connectivity: rest beads on chains with ≥ 1 bead in S1 ('tethered') vs chains with none ('free'), tau_alpha by group
import glob
s2 = open("strings48.py").read(); ns2 = {"__file__": os.path.abspath("strings48.py")}
exec(s2[:s2.index("EPS = [")], ns2); read_dump, fs_inplane, tau_of = ns2["read_dump"], ns2["fs_inplane"], ns2["tau_of"]
say("\nPhase 48 post hoc (3): rest beads on S1-anchored chains vs on free chains (h6, Phase 44 dumps, 12 files per point)")
for T in ("0.46", "0.49", "0.52"):
    line = f"  T{T}:"
    for e in ("0.5", "0.78", "1.0", "1.3", "2.0"):
        Ft, Ff, fr = [], [], []
        for f in sorted(glob.glob(f"../phase44-zds/data/dump_a_h6_e{e}_s*_T{T}_b*.gz")):
            steps, X = read_dump(f); t = (steps - steps[0]) * 0.005; r0 = X[0]
            S1 = np.zeros(len(r0), bool); S1[np.argsort(r0[:, 2])[:900]] = True
            ch = np.arange(len(r0)) // 50; anch = np.isin(ch, np.unique(ch[S1])); teth = anch & ~S1; free = ~anch
            Ft.append([fs_inplane(X[k][teth] - r0[teth]) for k in range(1, len(t))]); Ff.append([fs_inplane(X[k][free] - r0[free]) for k in range(1, len(t))])
            fr.append(teth.sum() / (~S1).sum())
        tt = t[1:]; a, b = tau_of(tt, np.mean(Ft, 0)), tau_of(tt, np.mean(Ff, 0))
        line += f"  ε{e} teth {a:5.1f} free {b:5.1f} (×{a / b:.2f}, teth share {np.mean(fr):.2f})"
    say(line)
open("logs/posthoc48.out", "w").write("\n".join(LOG) + "\n")

# (3b) same split at matched height: within S2 (beads 900-1800 by z0) and S3 (1800-2700)
say("\nPhase 48 post hoc (3b): matched height — tethered vs free within S2 and S3, T 0.46")
for band, (lo, hi) in (("S2", (900, 1800)), ("S3", (1800, 2700))):
    line = f"  {band}:"
    for e in ("0.5", "0.78", "1.0", "1.3", "2.0"):
        Ft, Ff, fr, dz = [], [], [], []
        for f in sorted(glob.glob(f"../phase44-zds/data/dump_a_h6_e{e}_s*_T0.46_b*.gz")):
            steps, X = read_dump(f); t = (steps - steps[0]) * 0.005; r0 = X[0]; o = np.argsort(r0[:, 2])
            S1 = np.zeros(len(r0), bool); S1[o[:900]] = True; B = np.zeros(len(r0), bool); B[o[lo:hi]] = True
            ch = np.arange(len(r0)) // 50; anch = np.isin(ch, np.unique(ch[S1])); teth = anch & B; free = ~anch & B
            Ft.append([fs_inplane(X[k][teth] - r0[teth]) for k in range(1, len(t))]); Ff.append([fs_inplane(X[k][free] - r0[free]) for k in range(1, len(t))])
            fr.append(teth.sum() / B.sum()); dz.append(r0[teth, 2].mean() - r0[free, 2].mean())
        tt = t[1:]; a, b = tau_of(tt, np.mean(Ft, 0)), tau_of(tt, np.mean(Ff, 0))
        line += f"  ε{e} teth {a:5.1f} free {b:5.1f} (×{a / b:.2f}; share {np.mean(fr):.2f}; Δz {np.mean(dz):+.2f})"
    say(line)
open("logs/posthoc48.out", "w").write("\n".join(LOG) + "\n")

# (4) strings at matched height: mobile = top 6.5 % within S2 / S3 band; L* and tau_alpha per band, T 0.46 and 0.49
string_L = ns2["string_L"]
say("\nPhase 48 post hoc (4): strings and tau_alpha within height bands (B1's rest L* was dominated by surface beads)")
BANDS = {"S2": (900, 1800), "S3": (1800, 2700), "top": (3700, 4600)}
PTS = []
for T in ("0.46", "0.49", "0.52"):
    for band, (lo, hi) in BANDS.items():
        line = f"  T{T} {band:3s}:"
        for e in ("0.5", "0.78", "1.0", "1.3", "2.0"):
            FF, LL = [], []
            for f in sorted(glob.glob(f"../phase44-zds/data/dump_a_h6_e{e}_s*_T{T}_b*.gz")):
                steps, X = read_dump(f); t = (steps - steps[0]) * 0.005; r0 = X[0]; o = np.argsort(r0[:, 2])
                B = np.zeros(len(r0), bool); B[o[lo:hi]] = True; bi = np.where(B)[0]; Fr, Lr = [], []
                for k in range(1, len(t)):
                    d = X[k][B] - r0[B]; Fr.append(fs_inplane(d)); dr = np.sqrt((d ** 2).sum(1))
                    mob = np.zeros(len(r0), bool); mob[bi[dr >= np.quantile(dr, 0.935)]] = True; Lr.append(string_L(r0, X[k], mob))
                FF.append(Fr); LL.append(Lr)
            tt = t[1:]; tau = tau_of(tt, np.mean(FF, 0)); Lm = np.nanmean(LL, 0); ok = tt >= 1; Ls = Lm[ok].max()
            PTS.append((e, float(T), band, tau, Ls)); line += f"  ε{e} τ {tau:6.1f} L* {Ls:.2f}"
        say(line)
P = [p for p in PTS if np.isfinite(p[3])]
x = np.array([p[4] / p[1] for p in P]); y = np.log([p[3] for p in P]); B_, A_ = np.polyfit(x, y, 1); res = y - (A_ + B_ * x)
say(f"  bands pooled: r(ln τα, L*/T) = {np.corrcoef(x, y)[0, 1]:.3f} over {len(P)}; residual by ε: " +
    "  ".join(f"ε{e} {res[np.array([p[0] == e for p in P])].mean():+.2f}" for e in ("0.5", "0.78", "1.0", "1.3", "2.0")))
np.save("logs/posthoc48_bands.npy", np.array(PTS, dtype=object), allow_pickle=True)
open("logs/posthoc48.out", "w").write("\n".join(LOG) + "\n")
