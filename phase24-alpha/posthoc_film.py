#!/usr/bin/env python3
"""Phase 24 POST HOC (written after seeing the graded results): do the tau_alpha profiles account for the
film-Tg results of Phases 21/23? Crude additive model at T = 0.50:
  dT_film(L) = mean over a film of thickness L of [ dT_wall(zeta) + dT_surf(delta) ],  delta = distance below the free surface,
with dT_wall from the lower half of the h20 profile and dT_surf from the upper half (each ~0 in the interior).
dT is the local shift from mapping tau(zeta, 0.50) onto the interior VFT curve (as in prediction 5)."""
import numpy as np, alpha as A
from scipy import stats
TS = A.TS; Tv = np.array([float(t) for t in TS])
out = []
def say(s): print(s); out.append(s)
res = {}
for d, dd in [(4.0, 'd4.0'), (0.0, 'd0')]:
    rs = {T: [A.cached(s, d, T) for s in A.SEEDS] for T in TS}
    zc = rs['0.50'][0]['zc']; mid = (zc >= A.MID[0]) & (zc <= A.MID[1])
    ltm = np.array([np.mean([np.nanmean(np.log(r['tau'][mid])) for r in rs[T]]) for T in TS])
    a, B, T0 = A.vft_fit(Tv, ltm)
    per = []
    for r in rs['0.50']:
        lt = np.log(r['tau']); lnR = lt - np.nanmean(lt[mid])
        l = a + B / (0.50 - T0) + lnR
        dT = np.where(l > a, 0.50 - (T0 + B / np.maximum(l - a, 1e-9)), np.nan)
        dT[r['n'] < 40] = np.nan
        occ = np.where(r['n'] >= 0.5 * np.nanmean(r['n'][mid]))[0]
        ztop = zc[occ[-1]] + 0.25                      # upper edge of the last half-filled bin
        per.append((dT, ztop))
    res[d] = (zc, per)
    say(f'd{d:g}: film top at zeta {np.mean([p[1] for p in per]):.2f} (sd {np.std([p[1] for p in per]):.2f})')
def film(d, L, Lsurf_from=None):
    """per-seed film-average dT for a mobile film of thickness L above the immobile surface of type d"""
    zc, per = res[d]; vals = []
    for dT, ztop in per:
        wall = lambda z: np.interp(z, zc, np.nan_to_num(dT, nan=0.0)) if z < ztop / 2 else 0.0
        surf = lambda dl: np.interp(ztop - dl, zc, np.nan_to_num(dT, nan=0.0)) if dl < ztop / 2 else 0.0
        zz = np.linspace(0.25, L - 0.25, 200)
        vals.append(np.mean([wall(z) + surf(L - z) for z in zz]))
    v = np.array(vals); h = stats.t.ppf(0.975, len(v) - 1) * v.std(ddof=1) / np.sqrt(len(v))
    return v.mean(), h, v
say('\nAdditive estimate of film Tg shift vs interior (bulk-like) at T = 0.50:')
for lab, d, L in [('Phase 23 d0  (h10, mobile 8.3)', 0.0, 8.3), ('Phase 23 d4  (h10, mobile 4.3)', 4.0, 4.3),
                  ('Phase 21 plain (h6, 5.0; measured -0.004)', 0.0, 5.0), ('h20 d0 (16.5)', 0.0, 16.5)]:
    m, h, _ = film(d, L); say(f'  {lab:32s} {m:+.3f} +- {h:.3f}')
m4 = film(4.0, 4.3)[2]; m0 = film(0.0, 8.3)[2]
dd = m4 - m0; h = stats.t.ppf(0.975, 5) * dd.std(ddof=1) / np.sqrt(6)
say(f'  Phase 23 d4 - d0 predicted: {dd.mean():+.3f} +- {h:.3f}   (measured +0.013 +- 0.010; d0 - bulk measured -0.011, d4 - bulk +0.001)')
say('  Wall part alone, dT_wall(zeta) averaged over zeta < L (no surface term):')
for lab, d, L in [('d4, 4.3', 4.0, 4.3), ('d0, 8.3', 0.0, 8.3)]:
    zc, per = res[d]
    v = [np.mean(np.interp(np.linspace(0.25, L - 0.25, 200), zc, np.nan_to_num(p[0], nan=0.0))) for p in per]
    say(f'    {lab}: {np.mean(v):+.3f}')
open('logs/posthoc_film.out', 'w').write('\n'.join(out) + '\n')
