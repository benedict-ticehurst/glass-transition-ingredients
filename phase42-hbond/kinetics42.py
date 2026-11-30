"""Phase 42 prediction aid: first-order bond kinetics through the protocol, rates from the smoke calibration
(smoke/log.cal_*): per check (nev = 20 steps = 0.1 tau) a free site bonds with prob c(T)*pon, a bond breaks with prob
P(T)*poff; c = 0.68 / 0.90 and P = 0.51 / 0.37 at T = 1.0 / 0.52, linear in T, held at the 0.52 values below 0.52.
Gives the bound fraction ann and ref at T = 0.47 on the reheat (before) and recool (after) legs."""
import numpy as np
def cP(T):
    T = max(min(T, 1.0), 0.52); w = (T - 0.52) / 0.48
    return 0.90 + w * (0.68 - 0.90), 0.37 + w * (0.51 - 0.37)
def sched(ta):
    s = [(1.0, 1.0, 500)]; s.append((1.0, 0.52, 480))
    if ta: s.append((0.52, 0.52, ta))
    s += [(0.52, 0.2, 320), (0.2, 0.8, 600), (0.8, 0.2, 600)]; return s
def run(pon, poff, ta, dt=0.1):
    f, t, rec = 0.0, 0.0, {}
    for leg, (T0, T1, d) in enumerate(sched(ta)):
        n = int(d / dt)
        for i in range(n):
            T = T0 + (T1 - T0) * i / n; c, P = cP(T)
            f += c * pon * (1 - f) - P * poff * f
            if T1 != T0 and abs(T - 0.47) < (abs(T1 - T0) / n) / 2 + 1e-12:
                rec[("h" if T1 > T0 else "c") if T0 in (0.2, 0.8) else "x"] = f
    return rec
if __name__ == "__main__":
    A = 900.0
    for name, pon, poff in (("S1", 0.01, 0.01), ("M1", 5e-4, 5e-4), ("L1", 5e-5, 5e-5), ("M5", 2.5e-3, 5e-4), ("L5", 2.5e-4, 5e-5)):
        a, r = run(pon, poff, 4000), run(pon, poff, 0)
        eb, ea = (a["h"] - r["h"]) * 256 / A, (a["c"] - r["c"]) * 256 / A
        tau52 = 0.1 / (0.37 * poff)
        print(f"{name}: lifetime(0.52) {tau52:7.0f} tau | bound ref {r['h']:.2f} ann {a['h']:.2f} (before) | excess bonds/σ² before {eb:+.4f} after {ea:+.4f} kept {ea / eb if abs(eb) > 1e-6 else float('nan'):.0%}")
