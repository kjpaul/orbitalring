#!/usr/bin/env python3
"""
Round 53, Part A: how the coils of the LSM's stator are fed, and what each way leaves standing in the cold.
Book: Orbital Ring Engineering, Volume III: Sections 9.10, 9.11 and 14.5, Table 9.5 (a study; no default is changed).
Run: python tools/round53_feed.py [part ...]     parts: CHK DUTY LEAD WAYS (default: all, in that order)
Formulas: docs/round53_derivations_2026-12.md (A1 to A7).  Logs: runs/round53_logs/feed_*.
Looked-up figures: runs/round53_logs/materials.json (copied by hand from lookup_materials.md and lookup_feed.md, each with its source).

The lead is run in time: a copper conductor from the casing to the cold, one dimension along its length, with copper's own
conductivity, resistivity and heat capacity at every place, through days of launches.
"""
import os as _os, sys as _sys
ROOT = _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))
_sys.path.insert(0, ROOT); _sys.path.insert(0, _os.path.join(ROOT, 'tools'))
import json
import math
import os
import sys
import time

import numpy as np
from scipy.linalg import solve_banded

import round53_bar as rb
r48 = rb.r48
LOGS = rb.LOGS
MAT = json.load(open(os.path.join(LOGS, 'materials.json'), encoding='utf-8'))
I_PK = rb.I_PK; I_RMS = I_PK / math.sqrt(2)
COILS_M = r48.COILS_M
DENS = MAT['cu_density']
T_COLD = 70.0
DAY_S = 86400.0


def _tab(name):
    t = np.array(MAT[name], float)
    return lambda T: np.interp(T, t[:, 0], t[:, 1])


rho_cu = _tab('cu_rho'); k_cu = _tab('cu_k'); c_cu = _tab('cu_c')         # ohm m, W/m/K, J/kg/K


# ----------------------------------------------------------------------------------------------------------------------
# WHEN A PLACE CARRIES CURRENT (A1), from the kept run of lsm_simulation.py
# ----------------------------------------------------------------------------------------------------------------------
def coast_s(L):
    """The coast that brings the empty sled's braking to its end at the loading place (round 44, round 48's Q8)."""
    Lr = L['L_RING']; tot = L['launch']['x'] + L['brake']['distance_m']
    gap = (1.0 - (tot / Lr) % 1.0) * Lr
    return gap, gap / L['launch']['v']


def passes(x0, L):
    """(start s, length s, share of the full current) of every pass over a place x0 meters from where the sled's tail stands."""
    Lr = L['L_RING']; gap, tc = coast_s(L); out = []
    for t, x, v in ((L['t'], L['x'], L['v']), (L['bt'] + tc, L['bx'] + gap, L['bv'])):
        for n in range(int(math.floor((x[0] - x0) / Lr)) - 1, int(math.ceil((x[-1] + 1e4 - x0) / Lr)) + 1):
            X = x0 + n * Lr                                                # the sled covers X while its tail is between X - 10 km and X
            a, b = max(X - 1e4, x[0]), min(X, x[-1])
            if b <= a + 0.01:
                continue
            ta, tb = np.interp(a, x, t), np.interp(b, x, t)
            if tb <= ta:
                continue
            m = (t > ta) & (t < tb); tt = np.r_[ta, t[m], tb]; vv = np.interp(tt, t, v)
            i2 = np.minimum(1.0, 5000.0 / np.maximum(vv, 1.0)) ** 1.2
            q = float(np.trapezoid(i2, tt)); out.append((float(ta), float(tb - ta), math.sqrt(q / (tb - ta)), float(vv.mean())))
    return sorted(out)


def part_duty():
    log = rb.Log('feed_duty.txt'); L = r48.all_launches()['design44']; out = {}
    log('When a coil carries current (SIM, the kept run of lsm_simulation.py; A1).  The design launch, its coast and its braking back to the loading place.')
    log('"Full-current seconds": the time at 2,088 A that would heat a conductor as much.')
    log('  %12s %7s %9s %9s %9s %10s %10s' % ('km from it', 'passes', 'longest s', 'all, s', 'full s', 'most A', 'most kV'))
    Lr = L['L_RING']; V = lambda v: 82983.0 * np.interp(v, [0, 5e3, 1e4, 2e4, 3e4], [0, 28.0 / 83, 43.0 / 83, 65.0 / 83, 1.0])
    for x0 in (0.0, 5e3, 1e4, 2e4, 5e4, 1e5, 3e5, 1e6, 1.35e6, 3e6, 1e7, Lr / 2, 3e7, 4e7, Lr - 1e6, Lr - 1e5, Lr - 1e4):
        p = passes(x0, L); q = sum(d * c * c for _, d, c, _ in p); im = max(c for _, _, c, _ in p); vm = max(V(v) for _, _, _, v in p)
        log('  %12.0f %7d %9.2f %9.2f %9.2f %10.0f %10.0f' % (x0 / 1e3, len(p), max(d for _, d, _, _ in p), sum(d for _, d, _, _ in p), q, im * I_PK, vm / 1e3))
        out['%.0f' % x0] = dict(n=len(p), longest=max(d for _, d, _, _ in p), full=q, Imax=im * I_PK, V=vm)
    xs = np.r_[np.geomspace(1e3, 2e7, 60), Lr - np.geomspace(1e3, 2e7, 60)[::-1]]; xs.sort()
    qs = np.array([sum(d * c * c for _, d, c, _ in passes(x, L)) for x in xs]); ims = np.array([max(c for _, _, c, _ in passes(x, L)) for x in xs])
    mean = lambda y: float(np.trapezoid(np.interp(np.linspace(0, Lr, 200001), xs, y), np.linspace(0, Lr, 200001)) / Lr)
    log('  mean around the ring: %.2f full-current seconds a launch; the largest current a coil ever carries, as a mean, %.0f A (%.2f of the full)' % (mean(qs), mean(ims) * I_PK, mean(ims)))
    for lim in (1.0, 2.0, 5.0, 10.0, 20.0):
        g = np.interp(np.linspace(0, Lr, 2000001), xs, qs); log('     longer than %4.0f full-current seconds: %.0f km of ring' % (lim, (g > lim).mean() * Lr / 1e3)); out['over%.0f' % lim] = (g > lim).mean() * Lr / 1e3
    out.update(mean_full=mean(qs), mean_I=mean(ims) * I_PK); rb.jsave(out, 'feed_duty.json'); log.close()


# ----------------------------------------------------------------------------------------------------------------------
# THE LEAD IN TIME (A2, A3)
# ----------------------------------------------------------------------------------------------------------------------
class Lead:
    def __init__(self, A, Len, Tw, n=48, ac=1.0):
        self.A, self.Len, self.Tw, self.n, self.ac = A, Len, Tw, n, ac
        self.dx = Len / n; self.T = np.linspace(T_COLD, Tw, n + 1)
        self.hist = []

    def step(self, dt, I):
        """One implicit step; the heat that reaches the cold end in it (J)."""
        T = self.T; n = self.n; k = k_cu(0.5 * (T[1:] + T[:-1])) * self.A / self.dx
        C = DENS * c_cu(T) * self.A * self.dx; J = self.ac * I * I * rho_cu(T) / self.A * self.dx
        ab = np.zeros((3, n + 1)); rhs = T.copy()
        ab[1] = 1.0
        a = dt / C
        ab[1, 1:n] = 1 + a[1:n] * (k[:-1] + k[1:]); ab[0, 2:n + 1] = -a[1:n] * k[1:]; ab[2, 0:n - 1] = -a[1:n] * k[:-1]
        rhs[1:n] = T[1:n] + a[1:n] * J[1:n]; rhs[0] = T_COLD; rhs[n] = self.Tw
        self.T = solve_banded((1, 1), ab, rhs)
        return (k[0] * (self.T[1] - self.T[0]) + 0.5 * J[0]) * dt

    def steady(self, I=0.0):
        for _ in range(400):
            old = self.T.copy(); self.step(1e7, I)
            if self.T.max() > 2000 or np.abs(self.T - old).max() < 1e-6:
                break
        return self.step(1.0, I)


def run_days(A, Len, Tw, sched, days=8, launches=7, ac=1.0):
    """Days of launches at even spacing on one lead.  Returns the mean heat into the cold over the last day (W), the hottest
    the lead gets (K), and the heat with no current (W)."""
    ld = Lead(A, Len, Tw, ac=ac); q0 = ld.steady(0.0)
    period = DAY_S / launches; ev = []
    for d in range(launches * days):
        ev += [(d * period + t, dt, c) for t, dt, c, _ in sched]
    ev.sort(); t = 0.0; Q = 0.0; Tm = 0.0; t_end = days * DAY_S; t_last = t_end - DAY_S
    ev = [e for e in ev if e[0] < t_end]
    for a, d, c in ev + [(t_end, 0, 0)]:
        gap = a - t
        if gap > 0:
            ns = max(1, min(12, int(gap / 60) + 1))
            g = np.geomspace(1, 8, ns); g *= gap / g.sum()
            for h in g:
                q = ld.step(h, 0.0); t += h
                if t > t_last:
                    Q += q
        if d > 0:
            m = max(3, int(d / 2) + 1)
            for _ in range(m):
                q = ld.step(d / m, c * I_RMS)
                if t > t_last:
                    Q += q
            t = max(t, a + d); Tm = max(Tm, ld.T.max())
            if ld.T.max() > 900:
                return float('inf'), ld.T.max(), q0
    return Q / DAY_S, Tm, q0


def best_for_mass(m, Tw, sched, Tmax=350.0, launches=7, days=8):
    """The conductor of mass m (kg) that puts the least mean heat into the cold and stays below Tmax."""
    best = None
    for A in np.geomspace(4e-6, 6e-4, 22):
        Len = m / (DENS * A)
        if Len > 12.0 or Len < 0.15:
            continue
        q, T, q0 = run_days(A, Len, Tw, sched, launches=launches, days=days)
        if T <= Tmax and (best is None or q < best[0]):
            best = (q, T, q0, A, Len)
    return best


def hold_time(A, Len, Tw, limit=400.0):
    ld = Lead(A, Len, Tw); ld.steady(0.0); t = 0.0; dt = 0.25
    while ld.T.max() < limit and t < 3600:
        ld.step(dt, I_RMS); t += dt
    return t


def part_chk():
    log = rb.Log('feed_checks.txt'); out = {}
    log('The lead model against the known answer for a steady lead (A2).')
    for Tw in (300.0,):
        best = None
        for x in np.geomspace(1e6, 8e6, 40):                                  # I L / A
            ld = Lead(1e-4, x * 1e-4 / 1000.0, Tw); q = ld.steady(1000.0)
            if ld.T.max() < 1500 and (best is None or q < best[0]):
                best = (q, x, ld.T.max(), Lead(1e-4, x * 1e-4 / 1000.0, Tw).steady(0.0))
        log('  from %.0f K to 70 K: the least heat for a kiloampere is %.1f W, at I L / A = %.2e A/m; with no current the same lead brings %.1f W (%.2f of it).' % (Tw, best[0], best[1], best[3], best[3] / best[0]))
        log('  the square root of L0 (Th^2 - Tc^2) gives %.1f W; looked up: %s' % (1000 * math.sqrt(2.44e-8 * (Tw ** 2 - 70 ** 2)), MAT['lead_source']))
        out.update(q_kA=best[0], ILA=best[1], zero=best[3] / best[0])
    ld = Lead(5e-5, 1.0, 300.0); ld.T[:] = 250.0; e = DENS * 5e-5
    Ld = Lead(5e-5, 50.0, 250.0); Ld.T[:] = 250.0; mid = Ld.n // 2
    for _ in range(200):
        Ld.step(0.01, 1000.0)
    j = 1000.0 / 5e-5; th = 250.0;
    for _ in range(2000):
        th += 1e-3 * j * j * float(rho_cu(th)) / (DENS * float(c_cu(th)))
    log('  a long lead of 50 mm2 from 250 K at 1,000 A for 2 s: middle %.2f K; with no conduction, summed by itself, %.2f K' % (Ld.T[mid], th)); out['adiabatic'] = (Ld.T[mid], th)
    a = run_days(6e-5, 3.0, 254.0, passes(1e7, r48.all_launches()['design44']), days=8); b = run_days(6e-5, 3.0, 254.0, passes(1e7, r48.all_launches()['design44']), days=14)
    log('  a lead of 60 mm2 and 3 m after 8 days %.3f W, after 14 days %.3f W as the mean of the last day' % (a[0], b[0]))
    rb.jsave(out, 'feed_checks.json'); log.close()


PLACES = (('ring', 'most of the ring (10,000 km from the loading place)', 1e7), ('near', '1,000 km after the loading place', 1e6), ('100km', '100 km after it', 1e5), ('10km', '10 km after it', 1e4), ('load', 'at the loading place', 0.0))


def part_lead():
    log = rb.Log('feed_lead.txt'); L = r48.all_launches()['design44']; out = {}
    log('A lead sized for seconds (SIM, A3): copper, 7 of the heaviest launches a day, each with its braking; the mean heat into the cold over the last of 8 days.')
    log('1. Round 48\'s lead: rated for a fifth of the current, at the best I L / A for that.  Its length is free, so its mass is.  What the passes do to it (warm end 254 K):')
    ch = rb.jload('feed_checks.json'); I5 = 0.2 * I_RMS
    for Len in (0.3, 1.0, 3.0):
        A = I5 * Len / ch['ILA']
        for key, nm, x0 in (PLACES[0], PLACES[-1]):
            q, T, q0 = run_days(A, Len, 254.0, passes(x0, L), days=3)
            log('     %.1f m long, %5.1f mm2, %6.3f kg, %-52s: idle %.2f W, hottest %s' % (Len, A * 1e6, A * Len * DENS, nm, q0, '%.0f K' % T if T < 900 else 'over 900 K: it burns out')); out['fifth|%.1f|%s' % (Len, key)] = (q, T, q0)
    log('2. Sized for the passes themselves: for each mass the conductor with the least heat that stays below 350 K.')
    log('   %-52s %6s %5s | %7s %7s | %8s %8s %7s | %s' % ('where', 'wall K', 'kg', 'mm2', 'm', 'mean W', 'idle W', 'hottest', 'full current from cold to 400 K, s'))
    for key, nm, x0 in PLACES:
        sc = passes(x0, L)
        for Tw in (254.0, 300.0) if key != 'ring' else (254.0, 300.0, 335.0):
            for m in (0.5, 1.0, 2.0, 5.0, 10.0, 20.0):
                b = best_for_mass(m, Tw, sc, Tmax=350.0 if Tw < 320 else 385.0)
                if b is None:
                    log('   %-52s %6.0f %5.1f | none stays below the limit' % (nm, Tw, m)); continue
                h = hold_time(b[3], b[4], Tw)
                log('   %-52s %6.0f %5.1f | %7.1f %7.2f | %8.3f %8.3f %7.0f | %.1f' % (nm, Tw, m, b[3] * 1e6, b[4], b[0], b[2], b[1], h))
                out['%s|%.0f|%.1f' % (key, Tw, m)] = dict(q=b[0], T=b[1], idle=b[2], A=b[3], L=b[4], hold=h); rb.jsave(out, 'feed_lead.json')
    log.close()


PARTS = dict(CHK=part_chk, DUTY=part_duty, LEAD=part_lead)
if __name__ == '__main__':
    for p in [a.upper() for a in sys.argv[1:]] or list(PARTS):
        t0 = time.time(); PARTS[p](); print('   part %s: %.1f min' % (p, (time.time() - t0) / 60), flush=True)
