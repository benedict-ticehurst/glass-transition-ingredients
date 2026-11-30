"""Phase 49 analysis and grading (README Phase 49): smooth 9-3 walls ε_w 2.0 / 3.70 / 6.36 vs rough ε 0.78 / 1.3 / 2.0.
E: per-film energy Tg (total PE, U_int = PE − Eps/2, polymer pair) by the Phase 32 hinge, continuity guard, minus the Phase 43
   bulk melts (q 1e-3, dt 0.01); Welch 95 %. Rough comparison sets as Phase 44 (eps 1.3 h3/h4/h6 from Phase 43).
D: τα (in-plane Fs, q 7.1) and string length L* by bead-count band (S1 0-900, S2 900-1800, S3 1800-2700, top 3700-4600 by z0),
   pooled over 6 seeds × 2 origins; the rough line ln τα = A + B L*/T from Phase 48 post hoc (4) (S2 + S3).
Post hoc extra (labelled): Phase 48 layer-transfer model applied to smooth h3/h4.
Usage: python smooth49.py   -> logs/smooth49.out, figures/smooth49.png
"""
import os, glob, numpy as np
from scipy import stats
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__)); os.chdir(HERE)
src = open("../phase32-box/box.py").read()
ns = {"np": np, "stats": stats, "rng": np.random.default_rng(49), "NBOOT": 1000, "os": os}
exec(src[src.index("TC = np.round"):src.index("# ---------------------------------------------------------------- data")], ns)
hinge, welch, coverage = ns["hinge"], ns["welch"], ns["coverage"]
s48 = open("../phase48-composition/strings48.py").read(); n48 = {"__file__": os.path.abspath("../phase48-composition/strings48.py")}
exec(s48[:s48.index("EPS = [")], n48); os.chdir(HERE); read_dump, fs_inplane, tau_of, string_L = n48["read_dump"], n48["fs_inplane"], n48["tau_of"], n48["string_L"]
P43, P44 = "../phase43-rate/data", "../phase44-zds/data"
W = ["2.0", "3.70", "6.36"]; MATCH = {"2.0": "0.78", "3.70": "1.3", "6.36": "2.0"}; TARGET = {"2.0": -1.267, "3.70": -2.844, "6.36": -5.694}
LOG = []; GR = []
def say(*a): s = " ".join(str(x) for x in a); print(s); LOG.append(s)
def grade(name, ok, txt): GR.append((name, ok)); say(f"{name} {txt} -> {'PASS' if ok else 'FAIL'}")
g = lambda f: f.replace("/cool_", "/glass_").replace(".dat", ".data")
say("Phase 49: smooth strongly attractive walls")

# ---------------------------------------------------------------- E
BULK = {"tot": [], "int": [], "pp": []}
for m in range(1, 13):
    c = np.loadtxt(f"{P43}/cool_bulk_m{m}_r1e-3.dat"); t = hinge(c[:, 1], c[:, 5])
    BULK["tot"].append(t); BULK["int"].append(t); BULK["pp"].append(hinge(c[:, 1], c[:, 6]))
BULK = {k: np.array(v) for k, v in BULK.items()}
def tgs(c): T = c[:, 1]; return {"tot": hinge(T, c[:, 6]), "int": hinge(T, c[:, 6] - 0.5 * c[:, 8]), "pp": hinge(T, c[:, 7])}
def fset(kind, H, x):
    out, bad = [], 0
    for s in range(1, 13):
        if kind == "smooth": f = f"data/cool_{H}_s{s}_w{x}_r1e-3.dat"
        else: f = f"{P43 if (x == '1.3' and H != 'h10') else P44}/cool_{H}_s{s}_e{x}_r1e-3.dat"
        if not (os.path.exists(f) and os.path.exists(g(f))): continue
        if coverage(g(f), 30.0)[0] > 0: bad += 1; continue
        out.append(tgs(np.loadtxt(f, ndmin=2)))
    return {k: np.array([o[k] for o in out]) for k in ("tot", "int", "pp")}, bad, len(out)
E = {}
say("\nE: energy Tg − bulk (per film, Welch 95 %); smooth wall vs the rough crystal of equal E_ad")
for H in ("h6", "h4", "h3"):
    for w in W:
        sm, bs, ns_ = fset("smooth", H, w); ro, br, nr = fset("rough", H, MATCH[w]); E[(H, w)] = (sm, bs, ns_, ro, br, nr)
        line = f"  {H} ε_w {w:4s} (n {ns_:2d}, dewet {bs})"
        if ns_ >= 2:
            for k in ("tot", "int", "pp"):
                m, lo, hi = welch(sm[k], BULK[k]); line += f" | {k} {m:+.3f} [{lo:+.3f}, {hi:+.3f}]"
        line += f"   || rough ε {MATCH[w]} (n {nr}, dewet {br})"
        if nr >= 2:
            m, lo, hi = welch(ro["tot"], BULK["tot"]); line += f" tot {m:+.3f}"
            if ns_ >= 2: d = welch(sm["tot"], ro["tot"]); line += f"; smooth − rough tot {d[0]:+.3f} [{d[1]:+.3f}, {d[2]:+.3f}]"
        say(line)
# Q1
ead = {}
for w in W:
    v = []
    for s in range(1, 13):
        f = f"data/cool_h6_s{s}_w{w}_r1e-3.dat"
        if os.path.exists(f): c = np.loadtxt(f, ndmin=2); v.append(c[c[:, 1] >= 0.95, 5].mean())
    ead[w] = np.mean(v) if v else np.nan
grade("Q1", all(abs(ead[w] / TARGET[w] - 1) <= 0.03 for w in W),
      "E_ad/area at T ≥ 0.95 (h6): " + ", ".join(f"ε_w {w} {ead[w]:.3f} vs {TARGET[w]} ({100 * (ead[w] / TARGET[w] - 1):+.1f} %)" for w in W))
# Q5, Q6, Q7
q5, q6, txt5, txt6 = True, True, [], []
for w in ("3.70", "6.36"):
    sm, bs, ns_, ro, br, nr = E[("h3", w)]
    if ns_ < 2 or nr < 2: q5 = q6 = False; txt5.append(f"ε_w {w}: n {ns_}"); continue
    ds = welch(sm["tot"], BULK["tot"])[0]; dr = welch(ro["tot"], BULK["tot"])[0]; q5 &= (dr - ds) >= 0.02
    txt5.append(f"ε_w {w}: smooth {ds:+.3f} vs rough {dr:+.3f} (gap {dr - ds:+.3f})")
    m, lo, hi = welch(sm["int"], BULK["int"]); q6 &= lo <= 0; txt6.append(f"ε_w {w}: U_int {m:+.3f} [{lo:+.3f}, {hi:+.3f}]")
grade("Q5", q5, "h3 total-PE Tg − bulk, smooth below rough by ≥ 0.02: " + "; ".join(txt5))
grade("Q6", q6, "h3 smooth not above bulk by U_int: " + "; ".join(txt6))
nd = sum(E[("h3", w)][1] for w in ("3.70", "6.36")); grade("Q7", nd == 0, f"h3 dewetted on ε_w 3.70 / 6.36: {nd} of {sum(E[('h3', w)][1] + E[('h3', w)][2] for w in ('3.70', '6.36'))}")

# ---------------------------------------------------------------- D
BANDS = {"S1": (0, 900), "S2": (900, 1800), "S3": (1800, 2700), "top": (3700, 4600)}
D = {}
say("\nD: τα and L* by band (smooth walls; 6 seeds × 2 origins)")
for w in W:
    for T in ("0.40", "0.43", "0.46", "0.49", "0.52", "0.55", "0.58"):
        fs = sorted(glob.glob(f"data/dump_a_h6_w{w}_s*_T{T}_b*.gz"))
        if not fs: continue
        acc = {b: ([], []) for b in BANDS}
        for f in fs:
            steps, X = read_dump(f); t = (steps - steps[0]) * 0.005; r0 = X[0]; o = np.argsort(r0[:, 2])
            for b, (lo, hi) in BANDS.items():
                B = np.zeros(len(r0), bool); B[o[lo:hi]] = True; bi = np.where(B)[0]; Fr, Lr = [], []
                for k in range(1, len(t)):
                    d = X[k][B] - r0[B]; Fr.append(fs_inplane(d)); dr = np.sqrt((d ** 2).sum(1))
                    mob = np.zeros(len(r0), bool); mob[bi[dr >= np.quantile(dr, 0.935)]] = True; Lr.append(string_L(r0, X[k], mob))
                acc[b][0].append(Fr); acc[b][1].append(Lr)
        tt = t[1:]; ok = tt >= 1; line = f"  ε_w {w:4s} T{T} (n {len(fs):2d}):"
        for b in BANDS:
            tau = tau_of(tt, np.mean(acc[b][0], 0)); Lm = np.nanmean(acc[b][1], 0); Ls = Lm[ok].max()
            D[(w, float(T), b)] = (tau, Ls); line += f"  {b} τ {tau:7.1f} L* {Ls:.2f}"
        say(line)
if D:
    s1 = [D.get((w, 0.52, "S1"), (np.nan,))[0] for w in W]
    grade("Q2", all(np.isfinite(x) and x < 500 for x in s1), "S1 τα at T 0.52: " + ", ".join(f"ε_w {w} {x:.1f}" for w, x in zip(W, s1)))
    a, b = D.get(("3.70", 0.46, "S3"), (np.nan,))[0], D.get(("6.36", 0.46, "S3"), (np.nan,))[0]
    grade("Q3", np.isfinite(a) and np.isfinite(b) and b / a <= 1.5, f"S3 τα at T 0.46: ε_w 3.70 {a:.1f}, 6.36 {b:.1f} (×{b / a:.2f}; rough 1.3→2.0 ×3.5)")
    PB = [p for p in np.load("../phase48-composition/logs/posthoc48_bands.npy", allow_pickle=True) if np.isfinite(p[3]) and p[2] in ("S2", "S3")]
    Bf, Af = np.polyfit([p[4] / p[1] for p in PB], np.log([p[3] for p in PB]), 1)
    sm = [(k, v) for k, v in D.items() if k[2] in ("S2", "S3") and np.isfinite(v[0])]
    res = np.array([np.log(v[0]) - (Af + Bf * v[1] / k[1]) for k, v in sm])
    grade("Q4", len(res) > 0 and np.abs(res).mean() <= 0.5, f"smooth S2+S3 vs rough line (ln τα = {Af:.2f} + {Bf:.2f} L*/T): mean |res| {np.abs(res).mean():.2f}, mean res {res.mean():+.2f} over {len(res)}")

# ---------------------------------------------------------------- post hoc: layer transfer on smooth walls
c48 = open("../phase48-composition/compose48.py").read(); n2 = {"__file__": os.path.abspath("../phase48-composition/compose48.py")}
exec(c48[:c48.index("SETS = [")], n2); os.chdir(HERE); layers, synth, tgp, TCc = n2["layers"], n2["synth"], n2["tg"], n2["TC"]
def lset(H, w):
    out = []
    for s in range(1, 13):
        c, l = f"data/cool_{H}_s{s}_w{w}_r1e-3.dat", f"data/lay_{H}_s{s}_w{w}_r1e-3.dat"
        if os.path.exists(c) and os.path.exists(l) and coverage(g(c), 30.0)[0] == 0: out.append(layers(c, l))
    return out
bk = []
for m in range(1, 13):
    d = np.loadtxt(f"{P43}/cool_bulk_m{m}_r1e-3.dat"); o = np.argsort(d[:, 1]); bk.append(np.interp(TCc, d[o, 1], d[o, 5]))
bk = np.mean(bk, 0); tgb = tgp(bk)
say("\n(post hoc) Phase 48 layer-transfer model on smooth walls (layers from smooth h6, same ε_w):")
for w in W:
    ref = lset("h6", w)
    if len(ref) < 3: continue
    R = {k: np.mean([r[k] for r in ref], 0) for k in ("B1", "B2", "T1", "T2")}
    for H in ("h3", "h4"):
        tg_ = lset(H, w)
        if len(tg_) < 3: continue
        N = np.mean([t["N"].mean() for t in tg_]); meas = tgp(np.mean([t["film"] for t in tg_], 0)) - tgb; mod = tgp(synth(R, bk, N)) - tgb
        say(f"   ε_w {w} {H}: measured {meas:+.3f}  model {mod:+.3f}  model − measured {mod - meas:+.3f}")

# ---------------------------------------------------------------- check (not graded): in-plane order of the first layer
from scipy.spatial import cKDTree
def psi6(f, L=30.0):
    Ls = open(f).read().split("\n"); i = next(k for k, l in enumerate(Ls) if l.startswith("Atoms")); rows = []
    for l in Ls[i + 2:]:
        if not l.strip(): break
        rows.append(l.split()[:6])
    a = np.array(rows, float); p_ = a[a[:, 2] == 1][:, 3:6]; p_ = p_[np.argsort(p_[:, 2])[:900]]; xy = p_[:, :2] % L
    t = cKDTree(xy, boxsize=[L, L]); out = []
    for k, nb in enumerate(t.query_ball_point(xy, 1.4)):
        nb = [j for j in nb if j != k]
        if len(nb) < 2: continue
        d = xy[nb] - xy[k]; d -= L * np.round(d / L); out.append(abs(np.exp(6j * np.arctan2(d[:, 1], d[:, 0])).mean()))
    return np.mean(out)
say("\n(check, not graded) S1 in-plane bond order <|ψ6|> in h6 glasses at T 0.2 (random liquid-like layer ≈ 0.3–0.4; hexagonal order → 1):")
for w in W:
    sm = [psi6(f) for f in sorted(glob.glob(f"data/glass_h6_s*_w{w}_r1e-3.data"))[:6]]
    ro = [psi6(f) for f in sorted(glob.glob(f"{P43 if MATCH[w] == '1.3' else P44}/glass_h6_s*_e{MATCH[w]}_r1e-3.data"))[:6]]
    say(f"   smooth ε_w {w}: {np.mean(sm) if sm else np.nan:.3f} (n {len(sm)})   rough ε {MATCH[w]}: {np.mean(ro) if ro else np.nan:.3f} (n {len(ro)})")
say(f"\nGrade: {sum(o for _, o in GR)}/{len(GR)}  (" + ", ".join(f"{n} {'✓' if o else '✗'}" for n, o in GR) + ")")
open("logs/smooth49.out", "w").write("\n".join(LOG) + "\n")

# ---------------------------------------------------------------- figure
fig, ax = plt.subplots(1, 3, figsize=(13.5, 4.2)); cw = {"2.0": "#2471a3", "3.70": "#e67e22", "6.36": "#c0392b"}
HT = {"h3": 2.7, "h4": 3.4, "h6": 5.0}
for w in W:
    for kind, mk, off in (("smooth", "o", -0.06), ("rough", "s", 0.06)):
        xs, ys, es = [], [], []
        for H in ("h3", "h4", "h6"):
            sm, bs, ns_, ro, br, nr = E[(H, w)]; arr, n = (sm, ns_) if kind == "smooth" else (ro, nr)
            if n >= 2: m, lo, hi = welch(arr["tot"], BULK["tot"]); xs.append(HT[H] + off); ys.append(m); es.append([[m - lo], [hi - m]])
        if xs: ax[0].errorbar(xs, ys, yerr=np.hstack(es), fmt=mk + ("-" if kind == "smooth" else "--"), color=cw[w], mfc=cw[w] if kind == "smooth" else "white", ms=6, capsize=2, lw=1)
for w in W: ax[0].plot([], [], "o-", color=cw[w], label=f"smooth ε_w {w} (= ε {MATCH[w]})")
ax[0].plot([], [], "s--", color="k", mfc="white", label="rough crystal, same E_ad"); ax[0].axhline(0, color="k", lw=0.6)
ax[0].set_xlabel("film thickness (σ)"); ax[0].set_ylabel("film − bulk energy $T_g$ (total PE)"); ax[0].legend(fontsize=7); ax[0].set_title("(a) energy $T_g$", fontsize=10)
RB = {(p[0], p[1], p[2]): p[3] for p in np.load("../phase48-composition/logs/posthoc48_bands.npy", allow_pickle=True)}
for b, mk in (("S2", "o"), ("S3", "s"), ("top", "^")):
    xr = [float(e) for e in ("0.78", "1.3", "2.0")]
    ax[1].plot(xr, [RB.get((e, 0.46, b), np.nan) for e in ("0.78", "1.3", "2.0")], mk + "--", color="0.5", mfc="white")
    ax[1].plot(xr, [D.get((w, 0.46, b), (np.nan,))[0] for w in W], mk + "-", color="k", label=b)
ax[1].set_yscale("log"); ax[1].set_xlabel("matched rough ε"); ax[1].set_ylabel(r"$\tau_\alpha$ at T 0.46 ($\tau$)")
ax[1].plot([], [], "-", color="k", label="smooth (filled)"); ax[1].plot([], [], "--", color="0.5", label="rough (open)"); ax[1].legend(fontsize=7)
ax[1].set_title("(b) relaxation by height", fontsize=10)
if D:
    xx = np.linspace(2.4, 3.6, 10); ax[2].plot(xx, Af + Bf * xx, "k--", lw=0.8, label="rough S2+S3 line")
    for p in PB: ax[2].plot(p[4] / p[1], np.log(p[3]), "o", color="0.75", ms=4)
    for (w, T, b), (tau, L) in D.items():
        if b in ("S2", "S3") and np.isfinite(tau): ax[2].plot(L / T, np.log(tau), "o" if b == "S2" else "s", color=cw[w], ms=5, mec="white", mew=0.5)
    ax[2].legend(fontsize=7)
ax[2].set_xlabel("$L^*/T$"); ax[2].set_ylabel(r"ln $\tau_\alpha$"); ax[2].set_title("(c) strings: smooth (colour) vs rough (grey)", fontsize=10)
plt.tight_layout(); plt.savefig("figures/smooth49.png", dpi=150)
