#!/usr/bin/env python3
"""Phase 24: z-resolved alpha relaxation next to a frozen polymer layer (d = 4) vs the plain crystal (d = 0).

For each run (data/dump_<tag>_d<d>_T<T>_b<k>.gz, one time origin per block):
  Fs(q, t; zeta) = < J0(q |dr_xy|) > over mobile beads whose INITIAL height above the immobile surface is zeta
  (zeta = z0 - d; the immobile surface is the crystal top layer at z = 0 for d = 0, the frozen layer top z = d for d = 4).
  tau_alpha(zeta): Fs = 1/e (log-t interpolation); if not reached within B, a lower bound (flagged).
  u2(zeta) = in-plane MSD at t = 1 tau (the Phase 13/23 probe timescale) -> compared with tau_alpha.
Seeds are averaged in log tau; errors are the spread over seeds (t-based 95 %).
Usage: python alpha.py [--pilot]
"""
import glob, gzip, re, sys, os
import numpy as np
from scipy.special import j0
from scipy import stats

Q = 7.1           # first peak of S(q) (KG melt), in-plane
BW = 0.5          # bin width in zeta
ZMAX = 20.0
MID = (5.0, 8.0)  # 'film interior' reference window in zeta (>= 5 sigma from both interfaces)
DT = 0.005
OUT = 'logs/alpha_analysis.out'


def read_dump(fn):
    with gzip.open(fn, 'rt') as f:
        lines = f.read().split('\n')
    n = int(lines[3])
    blk = n + 9
    nfr = len(lines) // blk
    steps, pos = [], []
    for k in range(nfr):
        L = lines[k * blk:(k + 1) * blk]
        if len(L) < blk or not L[0].startswith('ITEM: TIMESTEP'):
            break
        steps.append(int(L[1]))
        a = np.array(' '.join(L[9:9 + n]).split(), dtype=float).reshape(n, 4)
        pos.append(a[np.argsort(a[:, 0]), 1:])
    return np.array(steps), np.array(pos)


def tau_cross(t, f, level):
    """first crossing of f below level, log-t interpolation; (tau, reached)"""
    i = np.where(f < level)[0]
    i = i[i > 0]
    if len(i) == 0:
        return t[-1], False
    i = i[0]
    lt = np.interp(level, [f[i], f[i - 1]], [np.log(t[i]), np.log(t[i - 1])])
    return float(np.exp(lt)), True


def analyse_run(files, d):
    """returns dict: zc (bin centres), Fs[t-index, bin], t, tau, reached, u2, counts"""
    edges = np.arange(0, ZMAX + BW, BW)
    nb = len(edges) - 1
    acc = None
    for fn in files:
        steps, P = read_dump(fn)
        t = steps * DT
        z0 = P[0][:, 2] - d
        ib = np.digitize(z0, edges) - 1
        ok = (ib >= 0) & (ib < nb)
        dr = P[:, :, :2] - P[0][None, :, :2]
        F = j0(Q * np.sqrt((dr ** 2).sum(-1)))           # (nt, natom)
        M = (dr ** 2).sum(-1)
        cnt = np.bincount(ib[ok], minlength=nb)
        Fb = np.array([np.bincount(ib[ok], weights=F[k, ok], minlength=nb) for k in range(len(t))])
        Mb = np.array([np.bincount(ib[ok], weights=M[k, ok], minlength=nb) for k in range(len(t))])
        if acc is None:
            acc = dict(t=t, F=Fb, M=Mb, c=cnt.astype(float), nb=1)
        else:
            m = min(len(t), len(acc['t']))
            acc['t'] = acc['t'][:m]; acc['F'] = acc['F'][:m] + Fb[:m]; acc['M'] = acc['M'][:m] + Mb[:m]
            acc['c'] += cnt; acc['nb'] += 1
    c = np.where(acc['c'] > 0, acc['c'], np.nan)
    Fs = acc['F'] / c; MSD = acc['M'] / c
    t = acc['t']
    good = acc['c'] / acc['nb'] >= 40          # bins with enough beads (interfaces thin out)
    tau = np.full(nb, np.nan); reached = np.zeros(nb, bool); u2 = np.full(nb, np.nan)
    tp = t[1:]
    for j in range(nb):
        if not good[j]:
            continue
        tau[j], reached[j] = tau_cross(tp, Fs[1:, j], np.exp(-1))
        u2[j] = np.exp(np.interp(np.log(1.0), np.log(tp), np.log(MSD[1:, j])))
    return dict(zc=0.5 * (edges[1:] + edges[:-1]), t=t, Fs=Fs, MSD=MSD, tau=tau, reached=reached, u2=u2,
                n=acc['c'] / acc['nb'], nblk=acc['nb'])


def runs(prefix):
    groups = {}
    for fn in sorted(glob.glob(f'data/dump_{prefix}*_b*.gz')):
        m = re.match(r'data/dump_(.+)_d([\d.]+)_T([\d.]+)_b(\d+)\.gz', fn)
        if m:
            groups.setdefault((m.group(1), float(m.group(2)), m.group(3)), []).append(fn)
    return groups


def pilot():
    for (tag, d, T), files in sorted(runs('pilot').items()):
        r = analyse_run(files, d)
        print(f'\n{tag} d={d} T={T}: blocks {r["nblk"]}, t_max {r["t"][-1]:.0f}')
        for j in range(len(r['zc'])):
            if np.isfinite(r['tau'][j]):
                print(f'  zeta {r["zc"][j]:5.2f}  n {r["n"][j]:5.0f}  tau {r["tau"][j]:9.2f}{"" if r["reached"][j] else " (>)"}'
                      f'  u2(1tau) {r["u2"][j]:.4f}  Fs(end) {r["Fs"][-1, j]:.3f}')


TS = ['0.47', '0.50', '0.55', '0.60', '0.70']
DS = [4.0, 0.0]
SEEDS = range(1, 7)
LOG = []


def say(*a):
    line = ' '.join(str(x) for x in a)
    print(line); LOG.append(line)


def cached(s, d, T):
    tag = f'h20_s{s}_d{d if d else 0}_T{T}'.replace('d0.0', 'd0')
    files = sorted(glob.glob(f'data/dump_{tag}_b*.gz'))
    if not files or not os.path.exists(f'data/final_{tag}.data'):
        return None
    cf = f'data/cache_{tag}.npz'
    if os.path.exists(cf) and os.path.getmtime(cf) > max(os.path.getmtime(f) for f in files):
        z = np.load(cf); return {k: z[k] for k in z.files}
    r = analyse_run(files, d)
    np.savez(cf, **{k: np.asarray(v) for k, v in r.items()})
    return r


def ci(x):
    x = np.asarray(x, float); x = x[np.isfinite(x)]; n = len(x)
    if n < 2:
        return (np.nan,) * 3 + (n,)
    m = x.mean(); h = stats.t.ppf(0.975, n - 1) * x.std(ddof=1) / np.sqrt(n)
    return m, m - h, m + h, n


def reach(zc, ratio, start=0.5):
    """first bin centre >= start (going up from the wall) where ratio < 1.2"""
    for z, r in zip(zc, ratio):
        if z >= start and np.isfinite(r) and r < 1.2:
            return z
    return np.nan


def expfit(zc, lnR, ok):
    from scipy.optimize import curve_fit
    m = ok & (zc >= 0.5) & (zc <= 6.0) & np.isfinite(lnR)
    if m.sum() < 4:
        return np.nan, np.nan
    try:
        p, _ = curve_fit(lambda z, A, xi: A * np.exp(-z / xi), zc[m], lnR[m], p0=(2.0, 1.0),
                         bounds=([0, 0.05], [50, 20]))
        return p
    except Exception:
        return np.nan, np.nan


def vft_fit(Tv, lt):
    from scipy.optimize import curve_fit
    f = lambda T, a, B, T0: a + B / (T - T0)
    p, _ = curve_fit(f, Tv, lt, p0=(-1, 1, 0.35), bounds=([-10, 0.01, 0.0], [10, 50, 0.46]))
    return p


def main():
    R = {}
    for d in DS:
        for T in TS:
            rs = [cached(s, d, T) for s in SEEDS]
            R[(d, T)] = [r for r in rs if r is not None]
    zc = next(r for v in R.values() for r in v)['zc']
    mid = (zc >= MID[0]) & (zc <= MID[1])
    P = {}   # per (d, T): per-seed arrays
    say('Phase 24: z-resolved alpha relaxation (q = 7.1, in-plane Fs; tau at 1/e)')
    say(f'runs found: ' + ', '.join(f'd{d:g}/T{T}: {len(R[(d, T)])}' for d in DS for T in TS))
    for d in DS:
        for T in TS:
            rs = R[(d, T)]
            if not rs:
                continue
            lt = np.array([np.log(r['tau']) for r in rs])
            reached = np.array([r['reached'] for r in rs])
            lu = np.array([np.log(r['u2']) for r in rs])
            ltm = np.nanmean(lt[:, mid], 1); lum = np.nanmean(lu[:, mid], 1)
            lnR = lt - ltm[:, None]; lnU = lum[:, None] - lu
            fits = np.array([expfit(zc, lnR[i], reached[i]) for i in range(len(rs))])
            P[(d, T)] = dict(lt=lt, reached=reached, ltm=ltm, lnR=lnR, lnU=lnU, fits=fits, nblk=[r['nblk'] for r in rs],
                             n=np.array([r['n'] for r in rs]))
    # ---- per (d, T) summary ----
    say('\n== Profiles: R = tau/tau_mid (seed geometric mean; "*" = some seeds not reached, lower bound) ==')
    show = [0.25, 0.75, 1.25, 1.75, 2.25, 2.75, 3.25, 3.75, 4.25]
    for d in DS:
        for T in TS:
            if (d, T) not in P: continue
            p = P[(d, T)]
            m = np.nanmean(p['lnR'], 0); mu = np.nanmean(p['lnU'], 0)
            nr = (~p['reached']).any(0)
            cells = []
            for z in show:
                j = np.argmin(abs(zc - z))
                cells.append('   -  ' if not np.isfinite(m[j]) else f'{np.exp(m[j]):6.2f}{"*" if nr[j] else " "}')
            say(f'd{d:g} T{T} tau_mid {np.exp(p["ltm"].mean()):7.2f} | R ' + ' '.join(cells))
            say(f'{"":28s}u2_mid/u2 ' + ' '.join(
                '   -  ' if not np.isfinite(mu[np.argmin(abs(zc - z))]) else f'{np.exp(mu[np.argmin(abs(zc - z))]):6.2f} ' for z in show))
            lt_ = reach(zc, np.exp(m)); lu_ = reach(zc, np.exp(mu))
            xi = ci(p['fits'][:, 1]); A = ci(p['fits'][:, 0])
            p.update(lt_reach=lt_, lu_reach=lu_, mR=m, mU=mu)
            say(f'{"":28s}reach l_tau {lt_:.2f}  l_u {lu_:.2f}  xi {xi[0]:.2f} [{xi[1]:.2f}, {xi[2]:.2f}]  A {A[0]:.2f}  (n {xi[3]})')
    # free surface side (top of film): tau in the top occupied bins / tau_mid
    say('\n== Free surface: tau in the top 1 sigma (by initial height) / tau_mid ==')
    for d in DS:
        for T in TS:
            if (d, T) not in P: continue
            p = P[(d, T)]; vals = []
            for i in range(len(p['lt'])):
                occ = np.where(p['n'][i] >= 200)[0]; top = occ[-2:]
                vals.append(np.nanmean(p['lt'][i, top]) - p['ltm'][i])
            c = ci(vals); say(f'd{d:g} T{T}: {np.exp(c[0]):.2f} [{np.exp(c[1]):.2f}, {np.exp(c[2]):.2f}]')
    # ---- aging check: block 1 vs last block for tau_mid ----
    say('\n== Grading ==')
    # P1
    say('P1: R(0.75) d4 / R(0.75) d0, paired by seed (geometric mean, 95 %):')
    j = np.argmin(abs(zc - 0.75)); ok1 = True
    for T in ['0.55', '0.50']:
        a, b = P[(4.0, T)], P[(0.0, T)]
        n = min(len(a['lnR']), len(b['lnR']))
        c = ci(a['lnR'][:n, j] - b['lnR'][:n, j])
        lb = (~a['reached'][:n, j]).any()
        say(f'   T {T}: {np.exp(c[0]):.2f} [{np.exp(c[1]):.2f}, {np.exp(c[2]):.2f}]{" (d4 partly lower bound)" if lb else ""}')
        ok1 &= np.exp(c[0]) >= 3 and np.exp(c[1]) > 1
    say('   ->', 'PASS' if ok1 else 'FAIL')
    # P2
    ok2 = True
    for T in ['0.55', '0.50']:
        p = P[(4.0, T)]; say(f'P2: d4 T {T}: l_tau {p["lt_reach"]:.2f} (need >= 2.5), l_u {p["lu_reach"]:.2f} (need <= 1.5)')
        ok2 &= p['lt_reach'] >= 2.5 and p['lu_reach'] <= 1.5
    say('   ->', 'PASS' if ok2 else 'FAIL')
    # P3
    a, b = P[(4.0, '0.47')], P[(4.0, '0.60')]
    dl = a['lt_reach'] - b['lt_reach']
    n = min(len(a['fits']), len(b['fits']))
    dxi = ci(a['fits'][:n, 1] - b['fits'][:n, 1])
    say(f'P3: l_tau(0.47) - l_tau(0.60) = {dl:.2f} (need >= 1); xi(0.47) - xi(0.60) paired {dxi[0]:+.2f} [{dxi[1]:+.2f}, {dxi[2]:+.2f}]')
    say('   ->', 'PASS' if (dl >= 1 and dxi[1] > 0) else 'FAIL')
    # P4
    ok4 = True
    for T in TS:
        a, b = P[(4.0, T)], P[(0.0, T)]; n = min(len(a['ltm']), len(b['ltm']))
        c = ci(a['ltm'][:n] - b['ltm'][:n])
        say(f'P4: T {T}: tau_mid d4/d0 {np.exp(c[0]):.3f} [{np.exp(c[1]):.3f}, {np.exp(c[2]):.3f}]   tau_mid d4 {np.exp(a["ltm"].mean()):.2f}, d0 {np.exp(b["ltm"].mean()):.2f}')
        ok4 &= 0.8 <= np.exp(c[0]) <= 1.25
    say('   ->', 'PASS' if ok4 else 'FAIL')
    # P5
    Tv = np.array([float(T) for T in TS])
    out5 = {}
    for d in DS:
        lt = np.array([P[(d, T)]['ltm'].mean() for T in TS])
        pv = vft_fit(Tv, lt)
        a_, B_, T0 = pv
        p = P[(d, '0.50')]
        def Tprime(l):   # inverse VFT; l > a_
            return T0 + B_ / (l - a_) if l > a_ else np.nan
        dT = 0.50 - np.array([[Tprime(l) for l in row] for row in (p['ltm'][:, None] * 0 + (a_ + B_ / (0.50 - T0)) + p['lnR'])])
        out5[d] = dict(pv=pv, dT=dT, lt=lt)
        sel = (zc >= 0.5) & (zc <= 3.0)
        per = np.nanmean(dT[:, sel], 1)
        c = ci(per)
        lb = (~p['reached'][:, sel]).any()
        say(f'P5: d{d:g} VFT: ln tau0 {a_:.2f}, B {B_:.3f}, T0 {T0:.3f}; tau_mid fit residuals '
            + ' '.join(f'{x:+.2f}' for x in lt - (a_ + B_ / (Tv - T0))))
        say(f'    mean dT over zeta 0.5-3: {c[0]:+.3f} [{c[1]:+.3f}, {c[2]:+.3f}]{" (some bins lower bounds)" if lb else ""};  per bin '
            + ' '.join(f'{z:.2f}:{x:+.3f}' for z, x in zip(zc[sel], np.nanmean(dT[:, sel], 0))))
        if d == 4.0:
            say('   ->', 'PASS' if c[0] >= 0.03 else 'FAIL')
    # ---- figure + csv ----
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    cols = {'0.47': '#08306b', '0.50': '#2171b5', '0.55': '#4292c6', '0.60': '#6baed6', '0.70': '#9ecae1'}
    fig, ax = plt.subplots(2, 2, figsize=(11, 8.5))
    for d, ls in [(4.0, '-'), (0.0, '--')]:
        for T in TS:
            p = P[(d, T)]
            ok = np.isfinite(p['mR'])
            ax[0, 0].plot(zc[ok], np.exp(p['mR'][ok]), ls, color=cols[T], marker='o' if d else None, ms=3, lw=2,
                          label=f'T {T}' if d else None)
            ax[0, 1].plot(zc[ok], np.exp(p['mU'][ok]), ls, color=cols[T], marker='o' if d else None, ms=3, lw=2)
    for a in ax[0]:
        a.set_yscale('log'); a.axhline(1.2, color='0.6', lw=1, ls=':'); a.set_xlim(0, 17.5)
        a.set_xlabel('ζ = initial height above the immobile surface (σ)')
    ax[0, 0].set_ylabel('τα(ζ) / τα(interior)'); ax[0, 0].set_title('(a) α-relaxation (solid: frozen layer d4, dashed: crystal d0)')
    ax[0, 1].set_ylabel('u²(interior) / u²(ζ)   [1τ probe]'); ax[0, 1].set_title('(b) 1τ rattle probe, same runs')
    ax[0, 0].legend(fontsize=8)
    for d, mk, lab in [(4.0, 'o', 'd4 interior'), (0.0, 's', 'd0 interior')]:
        lt = out5[d]['lt']; pv = out5[d]['pv']
        ax[1, 0].plot(1 / Tv, np.exp(lt), mk, color='#2171b5' if d else '0.4', label=lab)
        tt = np.linspace(0.465, 0.72, 100); ax[1, 0].plot(1 / tt, np.exp(pv[0] + pv[1] / (tt - pv[2])), '-', color='#2171b5' if d else '0.4', lw=1)
    j = np.argmin(abs(zc - 0.75))
    for d, mk, c_ in [(4.0, '^', '#2171b5'), (0.0, 'v', '0.4')]:
        ax[1, 0].plot(1 / Tv, [np.exp(P[(d, T)]['lt'][:, j].mean()) for T in TS], mk + '--', color=c_, label=f'd{d:g}, ζ = 0.75')
    ax[1, 0].set_yscale('log'); ax[1, 0].set_xlabel('1/T'); ax[1, 0].set_ylabel('τα (τ)'); ax[1, 0].legend(fontsize=8)
    ax[1, 0].set_title('(c) τα vs 1/T, VFT fits to the interior')
    for d, c_, lab in [(4.0, '#2171b5', 'frozen layer d4'), (0.0, '0.4', 'crystal d0')]:
        dT = out5[d]['dT']; m = np.nanmean(dT, 0); ok = np.isfinite(m) & (zc < 17.5)
        ax[1, 1].plot(zc[ok], m[ok], 'o-', color=c_, ms=3, label=lab)
    ax[1, 1].axhline(0, color='0.6', lw=1); ax[1, 1].axhline(0.03, color='0.6', lw=1, ls=':')
    ax[1, 1].set_xlabel('ζ (σ)'); ax[1, 1].set_ylabel('ΔT(ζ) at T = 0.50'); ax[1, 1].set_xlim(0, 17.5); ax[1, 1].set_ylim(-0.15, 0.08)
    ax[1, 1].set_title('(d) local shift implied by τα (interior VFT)'); ax[1, 1].legend(fontsize=8)
    fig.tight_layout(); fig.savefig('figures/alpha.png', dpi=130)
    with open('alpha_summary.csv', 'w') as f:
        f.write('d,T,zeta,R_geo_mean,frac_not_reached,u2ratio_geo_mean,dT_at_0.50\n')
        for d in DS:
            for T in TS:
                p = P[(d, T)]
                for jj, z in enumerate(zc):
                    if np.isfinite(p['mR'][jj]):
                        dtv = np.nanmean(out5[d]['dT'][:, jj]) if T == '0.50' else np.nan
                        f.write(f'{d:g},{T},{z:.2f},{np.exp(p["mR"][jj]):.4f},{(~p["reached"][:, jj]).mean():.2f},'
                                f'{np.exp(p["mU"][jj]):.4f},{dtv:.4f}\n')
    open(OUT, 'w').write('\n'.join(LOG) + '\n')

if __name__ == '__main__':
    if '--pilot' in sys.argv:
        pilot(); sys.exit()
    main()
