#!/usr/bin/env python3
"""
Round 51: the parts that read the kept runs and write the logs (the runs are made by tools/round51_lunar_cable.py).
Book: Orbital Ring Engineering, Volume I: Section 17.2 (a study; no default is changed, the book is not edited).
Run: python tools/round51_parts.py [A B C D F G]     (default: all).  Environment: none of its own; numba as in tools/round51_chain.py.

Report: docs/round51_lunar_cable_long_pieces_2026-12.md.  Formulas: docs/round51_derivations_2026-12.md.  Logs: runs/round51_logs/.
"""
import os as _os, sys as _sys
ROOT = _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))
_sys.path.insert(0, ROOT)
_sys.path.insert(0, _os.path.join(ROOT, 'tools'))
import json
import math
import os
import sys
import time
import warnings

import numpy as np

import round38_lunar_rings as r38
import round46_lunar_failure as r46
import round51_chain as ch
import round51_lunar_cable as rc
from round51_lunar_cable import BREAKS, DAY, G0, GM_E, GM_M, KM, LG, LOGS, LONG, MARKS, R_M, TNT, facts, jsave, limit, pct, ring, rod, tag_of

ALL = ('whole', 'halves', '3000', '1000', '300', '100', '60', '30', '20', '10', 'points')
KD = math.pi * R_M / 180 / KM                  # km to a degree on the ground


class Log(rc.Log):
    def __init__(self, name):
        self.path = os.path.join(LOGS, name)
        self.f = open(self.path, 'w', encoding='utf-8')
        self('%s   (tools/round51_parts.py, %s)' % (name, time.strftime('%Y-%m-%d %H:%M')))


def nm_of(D, L):
    if L == 'whole':
        return 'the whole cable'
    if L == 'points':
        return 'points'
    return ('halves, ' if L == 'halves' else '') + '{:,.0f} km'.format(float(D['length']) / KM)


_MEMO = {}


def case(name, L, kind=''):
    k = (name, L, kind)
    if k not in _MEMO:
        D = ch.kept(tag_of(name, L, kind))
        if D is None:
            return None, None
        _MEMO[k] = (D, facts(D, ring(name)))
    return _MEMO[k]


def lens_of(name):
    return ALL if name in ('fast100', 's15') else LONG


# ---------------------------------------------------------------------------------------------------------------- Part A
def table_leave(log, res, name, kind=''):
    log('   %-18s %5s | %8s %-16s %8s | %6s %6s %6s | %8s %10s | %7s %8s %6s' % ('pieces', 'days', 'left the', 'least to most', 'first', 'top', '99%', 'best', 'could', 'the best', 'peak', 'peak, Mt', 'parted'))
    log('   %-18s %5s | %8s %-16s %8s | %6s %6s %6s | %8s %10s | %7s %8s %6s' % ('', '', 'Moon', 'of the breaks', 'after, d', 'm/s', 'under', 'as', 'leave', 'mass, J/kg', 'GPa', 'sea level', 'by pull'))
    for L in lens_of(name):
        D, F = case(name, L, kind)
        if D is None:
            continue
        res.setdefault(name + ('_' + kind if kind else ''), {})[L] = F
        log('   %-18s %5.0f | %8s %-16s %8s | %6.0f %6.0f %6.0f | %8s %+10.0f | %7.2f %8.2f %6d' % (nm_of(D, L), F['days'], pct(F['left'], 1), '%s to %s' % (pct(F['left_range'][0], 1), pct(F['left_range'][1], 1)), '%.1f' % F['t_left_first'] if F['t_left_first'] else '-',
            F['vmax'], F['v99'], F['veq'], pct(F['over'], 1), F['Cmax'], F['stress'] / 1e9, F['T'] / G0 / 1e9, F['breaks']))


def leavers(tags, log, res, t_follow=r46.YEAR):
    """Round 46's three tests on what has left the Moon (its own integrator, its own counts)."""
    eph = r46.ephemeris()
    log('   %-10s %-24s %8s | %10s %10s %10s %10s %10s %10s' % ('ring', 'pieces', 'left', '(1) meets', '(2g) geo-', '(2e) ele-', '(3) in', 'left both', 'back at'))
    log('   %-10s %-24s %8s | %10s %10s %10s %10s %10s %10s' % ('', '', 'the Moon', 'the Earth', 'synchr.', 'vators', 'orbit', '', 'the Moon'))
    for nm, L, kind in tags:
        tg = tag_of(nm, L, kind); D = ch.kept(tg)
        if D is None:
            continue
        k = np.where(D['st'] == ch.LEFT)[0]
        if not len(k):
            continue
        M = D['m'].sum()
        path = os.path.join(LOGS, 'left_%s.npz' % tg)
        if os.path.exists(path):
            R = dict(np.load(path))
        else:
            qn = np.repeat(np.arange(len(D['c0'])), D['c1'] - D['c0'])
            t = D['epochs'][D['ep'][qn[k]]] + D['dn'][k, 0]
            mo, mv = eph.moon_pv(t)
            R = r46.fly(eph, t, mo + D['d'][k], mv + D['w'][k], t_follow, ds=0.1)
            np.savez_compressed(path, **R)
        w = D['m'][k] / M; f = R['fate']; rm = R['rmin_e']
        q = [float(w[x].sum()) for x in (f == r46.EARTH, rm < r46.R_GEO, rm < r46.R_ELEV, f == r46.E_ORBIT, f == r46.AWAY, (f == r46.MOON) | (f == r46.M_ORBIT))]
        res.setdefault('tests', {})[tg] = [float(w.sum())] + q
        log('   %-10s %-24s %8s | %10s %10s %10s %10s %10s %10s' % (nm, nm_of(D, L) + (' (%s)' % kind if kind else ''), pct(w.sum(), 1), *[pct(x, 2) for x in q]))


def part_a():
    log = Log('partA_can_anything_leave.txt'); res = {}
    log('Part A.  Can anything leave the Moon?  (SIM: chains; eight breaks of each cable, four places at each of round 46\'s two times.)')
    log('"Left the Moon": more than 100,000 km from it (round 46\'s own figure).  "Top": the greatest speed about the Moon that any mass of any piece reached; "99% under": 99% of the cable never passed this.')
    log('"Best as": the speed against the Moon\'s orbit at the ring\'s height that has the same Jacobi constant as the best mass at its best moment; the limit stands in the ring\'s line.  "Could leave": the share of')
    log('the cable that at some moment stood above the gate at L1, so that it would be free to go if it came loose just then.  "The best mass": its Jacobi constant against the gate.  "Parted by pull": links that')
    log('passed the cable\'s strength.  Pieces of 304 km and less are run softer than the cable is (K4), so their peak pull in a jerk is low by the root of that; the checks have them at the true stiffness.')
    log()
    for nm in ('fast100', 's15', 's10', 's06', 'fast50', 'steel', 'titanium'):
        d = ring(nm); lim = limit(d['alt']); vf = d['v_cable'] + d['u']
        log('%s: %.0f kg/m at %.0f m/s, recoil %.0f; the fast half %.0f m/s, the limit %.0f m/s: %.0f m/s, %.0f kJ/kg under it.  Working stress %.1f GPa, strength %.2f GPa, %.0f GN (%.0f Mt at sea level).  Ring %.0f Mt.' % (
            d['title'][0].upper() + d['title'][1:], d['m'], d['v_cable'], d['u'], vf, lim, lim - vf, 0.5 * (lim ** 2 - vf ** 2) / 1e3, d['sigma'] / 1e9, d['strength'] / 1e9, d['strength'] * d['area'] / 1e9, d['strength'] * d['area'] / G0 / 1e9, d['M_ring'] / 1e9))
        log('  the ground takes the end that touches it and lets the rest go (the main case, K7):')
        table_leave(log, res, nm)
        if any(ch.kept(tag_of(nm, L, 'hold')) is not None for L in lens_of(nm)):
            log('  the ground holds what touches it (the other bound):'); table_leave(log, res, nm, 'hold')
        if ch.kept(tag_of(nm, '1000', 'weak')) is not None:
            log('  the cable only twice as strong as its working stress (%.1f GPa), the ground taking the end:' % (2 * d['sigma'] / 1e9)); table_leave(log, res, nm, 'weak')
        log()
    log('A piece that parts by itself at the worst moment (SIM): the same runs, each piece cut a quarter of its length from its better end at the moment when that end stood highest, in the first 60 days and before')
    log('its first touch of the ground.  Share of the cable that had left the Moon after 180 days, with the cut and without.')
    log('   %-10s %-12s %12s %12s' % ('ring', 'pieces', 'with the cut', 'without'))
    for nm, L in LG:
        D, F = case(nm, L, 'letgo'); D0, F0 = case(nm, L)
        if D is None or D0 is None:
            continue
        w0 = float(D0['m'][(D0['st'] == ch.LEFT) & (D0['dn'][:, 0] <= 180 * DAY)].sum() / D0['m'].sum())
        res.setdefault('letgo', {})[nm + '_' + L] = [F['left'], w0]
        log('   %-10s %-12s %12s %12s' % (nm, nm_of(D, L), pct(F['left'], 2), pct(w0, 2)))
    log()
    log('What has left, by round 46\'s three tests (SIM, round 46\'s own integrator and counts, one year from leaving), as shares of the whole cable:')
    leavers([(n, L, k) for n in ('fast100', 's15', 's10', 's06', 'fast50', 'steel', 'titanium') for k in ('', 'hold') for L in lens_of(n)], log, res)
    log()
    log('How long may a piece be so that no mass of it ever stands above the gate, so that nothing can come free wherever and whenever it parts?  Read between the runs: the best mass\'s gain over what points reach,')
    log('taken as a power of the length.  "Holds for": the days that the shorter runs went on.')
    log('   %-34s %10s %10s %14s %16s %10s' % ('ring', 'cable', 'fast half', 'margin', 'longest piece', 'pieces'))
    for nm in ('fast100', 's15', 's10', 's06', 'fast50', 'steel', 'titanium'):
        d = ring(nm); x = []
        base = -0.5 * (limit(d['alt']) ** 2 - (d['v_cable'] + d['u']) ** 2)
        for L in ('10', '20', '30', '60', '100', '300', '1000'):
            D, F = case(nm, L)
            if D is not None:
                x.append((float(D['length']), F['Cmax']))
        _, FP = case(nm, 'points')
        if not x or FP is None:
            continue
        c0 = FP['Cmax']; safe = None
        for a, b in zip(x[:-1], x[1:]):
            if a[1] < 0 <= b[1] and a[1] > c0:
                k = math.log((b[1] - c0) / (a[1] - c0)) / math.log(b[0] / a[0]); safe = a[0] * (-c0 / (a[1] - c0)) ** (1 / k); break
        txt = '%.0f km' % (safe / KM) if safe else ('under %.0f km' % (x[0][0] / KM) if x[0][1] >= 0 else '-')
        res.setdefault('safe', {})[nm] = dict(safe=safe, base=base, points=c0, data=x)
        log('   %-34s %6.0f m/s %6.0f m/s %8.0f kJ/kg %16s %10s' % (d['title'][:34], d['v_cable'], d['v_cable'] + d['u'], -base / 1e3, txt, '%.0f' % (d['C'] / safe) if safe else '-'))
        log('      best mass against the gate, kJ/kg: points %+.0f; %s' % (c0 / 1e3, '; '.join('%.0f km %+.0f' % (a / KM, b / 1e3) for a, b in x)))
    jsave(res, 'partA.json'); log.close()


# ------------------------------------------------------------------------------------------------------ Parts B, D and F
def table_down(log, res, name, kind=''):
    log('   %-18s %7s | %s | %-14s %8s %8s | %8s %8s' % ('pieces', 'first h', ' '.join('%6s' % ('%d d' % m) for m in MARKS), 'least to most', 'left', 'still up', 'half at', '90% at'))
    for L in lens_of(name):
        D, F = case(name, L, kind)
        if D is None:
            continue
        res.setdefault(name + ('_' + kind if kind else ''), {})[L] = F
        log('   %-18s %7s | %s | %-14s %8s %8s | %8s %8s' % (nm_of(D, L), '%.2f' % F['first_h'] if 'first_h' in F else '-', ' '.join('%6s' % pct(x) for x in F['down']), '%s to %s' % (pct(F['down_range'][0]), pct(F['down_range'][1])), pct(F['left'], 1), pct(F['up'], 1),
            '%.2f d' % F['t50'] if F['t50'] else 'never', '%.0f d' % F['t90'] if F['t90'] else 'never'))


def table_where(log, name, kind=''):
    log('   %-18s | %11s %11s | %-17s %6s | %-16s | %8s %8s | %-26s %-34s %-14s' % ('pieces', '95% within', 'furthest', 'm/s, 5/50/95%', 'top', 'deg below level', 'J/m', 't TNT/m', 'still up: low point, km', 'high point, km', 'tilt, deg'))
    for L in lens_of(name):
        D, F = case(name, L, kind)
        if D is None:
            continue
        a = '%8.0f km %8.0f km' % (F['lat95'] * KD, F['latmax'] * KD) if 'lat95' in F else '%23s' % '-'
        sp = lambda k: '%.0f to %.0f (half < %.0f)' % (F[k][0], F[k][2], F[k][1]) if k in F else '-'
        log('   %-18s | %s | %-17s %6s | %-16s | %8s %8s | %-26s %-34s %-14s' % (nm_of(D, L), a, '/'.join('%.0f' % x for x in F['v_ground']) if 'v_ground' in F else '-', '%.0f' % F['vmax_ground'] if 'v_ground' in F else '-', '/'.join('%.0f' % x for x in F['ang']) if 'ang' in F else '-',
            '%.1e' % F['e_per_m'] if 'e_per_m' in F else '-', '%.1f' % (F['e_per_m'] / TNT) if 'e_per_m' in F else '-', sp('peri'), sp('apo'), '%.1f, top %.1f' % tuple(F['inc']) if 'inc' in F else '-'))


def attitude(log, res, name, lens=('3000', '1000', '300', '100', '30')):
    log('   %-10s %6s | %18s | %22s | %22s | %s' % ('pieces', 'n', 'straight after', 'turns a day against', 'least of ends over', 'up to its first touch of the ground or 5 days'))
    log('   %-10s %6s | %18s | %22s | %22s |' % ('', '', 'minutes, median', 'the vertical, median', 'length, median'))
    for L in lens:
        D = ch.kept(tag_of(name, L, 'shape'))
        if D is None:
            continue
        S = D['samples']; n = S.shape[1]; tu, st, fo, fl = [], [], [], []; turn = 0
        for q in range(n):
            ok = np.isfinite(S[:, q, 3]) & (S[:, q, 4] > 0.999)
            m = int(ok.argmin()) if not ok.all() else len(ok)
            if m < 3:
                continue
            th = np.unwrap(S[:m, q, 3].astype(float)); e = S[:m, q, 2]; t = S[:m, q, 0]
            w = np.where(e > 0.95)[0]
            st.append(t[w[0]] * 1440 if len(w) else np.nan); fo.append(e[w[0]:].min() if len(w) else np.nan)
            tu.append(abs(th[-1] - th[0]) / 2 / math.pi / (t[m - 1] - t[0])); fl.append(t[m - 1])
            turn += int(abs(th - th[0]).max() > 2 * math.pi)
        res.setdefault('attitude', {}).setdefault(name, {})[L] = dict(n=len(tu), straight=float(np.nanmedian(st)), turns=float(np.nanmedian(tu)), fold=float(np.nanmedian(fo)), turn=turn, flight=float(np.median(fl)))
        log('   %-10s %6d | %18.0f | %22.1f | %22.2f | %d of %d went right round; followed %.1f days as a median' % (nm_of(D, L), len(tu), np.nanmedian(st), np.nanmedian(tu), np.nanmedian(fo), turn, len(tu), np.median(fl)))


def b_like(log, res, name):
    d = ring(name)
    hi = [(2 * (-GM_M / (2 * (0.5 * v * v - GM_M / d['r']))) - d['r'] - R_M) / KM for v in (d['v_cable'] - d['u'], d['v_cable'] + d['u'])]
    log('%s.  %.0f kg/m at %.0f m/s; the first orbits of its two halves as points: %.0f by %.0f km and %.0f by %.0f km.' % (d['title'][0].upper() + d['title'][1:], d['m'], d['v_cable'], d['alt'] / KM, hi[0], d['alt'] / KM, hi[1]))
    log(' a. How a piece moves (SIM: one break, looked at every 10 minutes for 5 days).')
    attitude(log, res, name)
    log(' b. The share of the cable on the ground, the ground taking the end that touches it (the main case).  "Left": gone from the Moon.')
    table_down(log, res, name)
    log(' c. The same with the ground holding what touches it (180 days).')
    table_down(log, res, name, 'hold')
    log(' d. Where and how hard (main case).  J/m and TNT: on each meter of the equator, for the share that comes down.')
    table_where(log, name)
    log(' e. The same with the ground holding.')
    table_where(log, name, 'hold')
    log()


def part_b():
    log = Log('partB_the_long_pieces.txt'); res = {}
    log('Part B.  The long pieces in flight (SIM).')
    b_like(log, res, 'fast100')
    D = r46.moon_done('slow_cable'); dn = D['fate'] == r46.MOON
    res['r46'] = [float((dn & (D['t'] <= m * DAY)).mean()) for m in MARKS]
    log('Round 46\'s own point pieces (720, a third of them at each of three speeds, two times): down after %s.' % ', '.join('%d d %s' % (m, pct(x)) for m, x in zip(MARKS, res['r46'])))
    log()
    log('A stiff rod by the second method (scipy), one body, let go along the ring: its turns against the vertical in one orbit and in five.')
    for nm, GM, r, v in (('the fast half, 100 km', GM_M, 1.8374e6, 2220.7), ('the slow half, 100 km', GM_M, 1.8374e6, 2083.5), ('steel, 50 km', GM_M, 1.7874e6, 1703.0), ('titanium, 50 km', GM_M, 1.7874e6, 1738.0), ('the Earth ring, 700 km', GM_E, 7078137.0, 8331.0)):
        for L in (100e3, 1000e3):
            a = 1 / (2 / r - v * v / GM); Th = 2 * math.pi * math.sqrt(a ** 3 / GM) / 3600
            t, y, lo = rod(L, v, r, 5 * Th, GM)
            th = np.unwrap(y[4] - np.arctan2(y[1], y[0])); i1 = int(Th * 3600 / 30); sp = y[5]
            res.setdefault('rod', []).append([nm, L, Th, float((th[i1] - th[0]) / 2 / math.pi), float((th[-1] - th[0]) / 2 / math.pi), float(sp.max()), v / r])
            log('   %-24s %5.0f km: orbit %5.1f h; %+6.2f turns in the first orbit, %+6.2f in five; fastest turn %.2e rad/s (the ring\'s own rate %.2e)' % (nm, L / KM, Th, res['rod'][-1][3], res['rod'][-1][4], sp.max(), v / r))
    jsave(res, 'partB.json'); log.close()


def part_d():
    log = Log('partD_steel_and_titanium.txt'); res = {}
    log('Part D.  The steel and titanium rings of round 38 (SIM).')
    b_like(log, res, 'steel'); b_like(log, res, 'titanium')
    jsave(res, 'partD.json'); log.close()


def part_f():
    log = Log('partF_the_fast_ring_at_50_km.txt'); res = {}
    a, b = ring('fast100'), ring('fast50')
    log('Part F.  The fast ring at 50 km (FORMULA: round 38\'s sizing; SIM: the pieces).')
    log('   %-28s %14s %14s' % ('', '100 km', '50 km'))
    for k, u, f in (('Working stress, GPa', 'sigma', 1e9), ('Cable with plates, kg/m', 'm', 1), ('Cable speed, m/s', 'v_cable', 1), ('Recoil, m/s', 'u', 1), ('Tension, GN', 'T', 1e9), ('Built at, km up', 'alt_build', 1e3), ('Cable side, m', 'side', 1), ('Ring, Mt', 'M_ring', 1e9)):
        log('   %-28s %14.2f %14.2f' % (k, a[u] / f, b[u] / f)); res[u] = [a[u] / f, b[u] / f]
    res['limit'] = [limit(100e3), limit(50e3)]
    log('   %-28s %14.0f %14.0f' % ('Limit at L1, m/s', *res['limit']))
    log('   %-28s %14.1f %14.1f' % ('Fast half under it, m/s', limit(100e3) - a['v_cable'] - a['u'], limit(50e3) - b['v_cable'] - b['u']))
    log()
    b_like(log, res, 'fast50')
    jsave(res, 'partF.json'); log.close()


# ---------------------------------------------------------------------------------------------------------------- Part C
HOURS = (1, 3, 6, 12, 24, 72, 240, 1440)


def struck(D):
    """For each break and each pair of opposite crossing places (36) the hour at which a ring at each height is first struck, and
    the speed.  inf: not struck in the time of the run."""
    t = np.where(D['hit_t'] < 0, np.inf, D['hit_t']) / 3600; v = D['hit_v']
    nb = len(D['breaks']); nh, nl = t.shape[1], t.shape[2]
    T = np.full((nb, nh, nl), np.inf); V = np.zeros((nb, nh, nl))
    for b in range(nb):
        k = np.where(D['ib'] == b)[0]; i = t[k].argmin(0)
        T[b] = np.take_along_axis(t[k], i[None], 0)[0]; V[b] = np.take_along_axis(v[k], i[None], 0)[0]
    h = nl // 2; i = T[:, :, h:] < T[:, :, :h]
    S = np.where(D['sp_t'] < 0, np.inf, D['sp_t']) / 3600
    sp = np.stack([S[D['ib'] == b].min(0) for b in range(nb)])
    return np.where(i, T[:, :, h:], T[:, :, :h]), np.where(i, V[:, :, h:], V[:, :, :h]), sp


def part_c():
    log = Log('partC_the_other_rings.txt'); res = {}
    log('Part C.  The other lunar rings.')
    log('1. How far apart two rings have to be at a crossing (FORMULA, with round 38\'s own movements: its logs partA2 and partE).')
    s1 = 370 + 136 + 100; res['apart'] = dict(one=s1, two=2 * s1)
    log('   Off-center by the uneven gravity: up to 246 m on the equator and 370 m on any circle listed there.  Pushed in and out: up to 136 m.  A launch at 30 km/s turns the path of the CNT ring by 55 microradians, about 100 m.')
    log('   Added up for one ring %.0f m, for two %.0f m.  With casings some tens of meters across, 2 km from center to center does for two rings that run.  A ring being deployed rises through the heights under it:' % (s1, 2 * s1))
    log('   the fast ring by %.1f km, steel by %.1f km, titanium by %.1f km.' % (ring('fast100')['rise'] / KM, ring('steel')['rise'] / KM, ring('titanium')['rise'] / KM))
    log()
    log('2. Is a ring struck (SIM: what the links of the pieces sweep, against the crossing places, K9)?  Another ring crosses the broken one\'s plane at two opposite points.  36 such pairs, for every break run: the share')
    log('   of them at which a ring at the given height has been struck by the given time, and the hour by which half are.  Last: a ring in the same plane, the hour it is first struck, for each break.')
    H = ch.HEIGHTS
    long_ = ('whole', 'halves', '3000', '1000', '300:all', '100:all', '30:all')
    jobs = [('fast100', long_ + ('10:all',), (30e3, 50e3, 80e3, 110e3, 200e3, 500e3)), ('fast50', long_, (20e3, 30e3, 40e3, 60e3, 100e3, 500e3)), ('steel', long_, (20e3, 30e3, 40e3, 60e3, 100e3, 200e3)),
            ('titanium', long_, (20e3, 30e3, 40e3, 60e3, 100e3, 200e3)), ('s10', long_, (30e3, 50e3, 80e3, 110e3, 200e3, 500e3))]
    for nm, Ls, hs in jobs:
        d = ring(nm)
        for kind in ('', 'hold'):
            head = False
            for Lk in Ls:
                L, _, k2 = Lk.partition(':')
                if kind and k2:
                    continue
                D = ch.kept(tag_of(nm, L, kind or k2))
                if D is None:
                    continue
                if not head:
                    log(); log('   %s breaks%s' % (d['title'], ', the ground holding' if kind else '')); head = True
                    log('   %-20s %6s %5s | %s | %8s | %s' % ('pieces', 'height', 'days', ' '.join('%5s' % ('%d h' % h if h < 72 else '%d d' % (h / 24)) for h in HOURS), 'half by', 'the same plane, hours'))
                T, V, sp = struck(D)
                for h in hs:
                    b = int(np.argmin(np.abs(H - h))); t = T[:, b].ravel(); f = np.sort(t); md = f[(len(f) - 1) // 2]
                    r = [float((t <= x).mean()) if x <= float(D['days']) * 24 else None for x in HOURS]
                    fin = np.isfinite(t)
                    res.setdefault('struck', {}).setdefault(nm + ('_hold' if kind else ''), {}).setdefault(L, {})['%.0f' % (h / KM)] = dict(share=r, half=float(md) if np.isfinite(md) else None, first=float(f[0]) if np.isfinite(f[0]) else None, all=float(fin.mean()),
                                                                                                                                   v=float(np.median(V[:, b].ravel()[fin])) if fin.any() else None, plane=[float(x) if np.isfinite(x) else None for x in sp[:, b]])
                    log('   %-20s %3.0f km %5.0f | %s | %8s | %s' % (nm_of(D, L), h / KM, float(D['days']), ' '.join('%5s' % pct(x) for x in r), '%.1f h' % md if np.isfinite(md) else 'not', ' '.join('%.1f' % x if np.isfinite(x) else 'not' for x in sp[:, b])))
    log()
    log('3. What a strike does (FORMULA K10; no collision was modeled).')
    for nm in ('fast100', 'steel', 'titanium'):
        d = ring(nm); M = r38.MATERIALS[d['mat']]; c0 = math.sqrt(M['E'] / M['rho']); el = d['strength'] / M['E']
        sm = c0 * math.sqrt(2 * el * math.sqrt(el * (1 + el)) - el * el); al = d['strength'] / (M['rho'] * c0); wk = 0.5 * d['strength'] * el / M['rho']
        res.setdefault('strike', {})[nm] = dict(smith=sm, along=al, work=wk)
        log('   %-9s a crosswise blow that breaks the cable at once (Smith\'s formula, an upper limit; %.1f%% stretch): %.0f m/s.  A jerk along it: %.0f m/s.  Work to break a kilogram by pulling: %.2f MJ.' % (d['mat'], 100 * el, sm, al, wk / 1e6))
    d = ring('fast100'); q = ring('steel')
    for nm, a, b, v in (('a piece of the fast ring\'s cable on a steel ring', d, q, 2220.0), ('a piece of a steel cable on the fast ring', q, d, 1718.0)):
        vr = math.hypot(v, b['v_cable']); ma, mb = a['m'] * b['side'], (b['m'] + r46.CASING) * a['side']; E = 0.5 * ma * mb / (ma + mb) * vr * vr
        res['strike'][nm] = [E, E / (ma + mb), vr, ma, mb]
        log('   %s, crossing it square at %.0f m/s: the two cables pass each other at %.1f km/s; where they overlap %.0f t meets %.0f t, %.1e J, %.2f MJ for each kg of both, %.0f t of TNT.' % (nm, v, vr / 1e3, ma / 1e3, mb / 1e3, E, E / (ma + mb) / 1e6, E / TNT))
    jsave(res, 'partC.json'); log.close()


# ---------------------------------------------------------------------------------------------------------------- Part G
def part_g():
    log = Log('partG_one_table.txt'); res = {}
    log('Part G.  One table (SIM).  Half and nine tenths of the whole cable on the ground, in days.  First figure: the ground takes the end that touches it and lets the rest go.  Second: the ground holds it.')
    for nm in ('fast100', 'fast50', 'steel', 'titanium'):
        log(); log(ring(nm)['title'])
        log('   %-18s | %-18s | %-18s | %-22s | %-16s | %-10s' % ('pieces', 'half down', '90% down', 'up, 730 d / 180 d', 'left the Moon', 'could leave'))
        for L in lens_of(nm):
            D, F = case(nm, L); D2, F2 = case(nm, L, 'hold')
            if D is None:
                continue
            g = lambda F, k: '-' if F is None else ('%.2f' % F[k] if F[k] is not None else 'never')
            pf = lambda F, k: '-' if F is None else pct(F[k], 1)
            log('   %-18s | %-18s | %-18s | %-22s | %-16s | %-10s' % (nm_of(D, L), '%s / %s' % (g(F, 't50'), g(F2, 't50')), '%s / %s' % (g(F, 't90'), g(F2, 't90')), '%s / %s' % (pf(F, 'up'), pf(F2, 'up')), '%s / %s' % (pf(F, 'left'), pf(F2, 'left')), pf(F, 'over')))
            res.setdefault(nm, {})[L] = dict(takes=F, holds=F2)
    jsave(res, 'partG.json'); log.close()


PARTS = dict(A=part_a, B=part_b, C=part_c, D=part_d, F=part_f, G=part_g)

if __name__ == '__main__':
    for name in [a.upper() for a in sys.argv[1:]] or list(PARTS):
        t0 = time.time()
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            PARTS[name]()
        print('part %s done in %.0f s' % (name, time.time() - t0), flush=True)
