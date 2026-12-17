#!/usr/bin/env python3
"""
Round 51: a broken lunar cable as long pieces, and what it does to the other lunar rings.
Book: Orbital Ring Engineering, Volume I: Section 17.2 (a study; no default is changed, the book is not edited).
Run: python tools/round51_lunar_cable.py [part ...]
     RUN     every long run, kept one by one (a run that is kept is not made again); LETGO: pieces that part by themselves
     CHK     the checks of the chain; BREAK: the first two hours of the whole cable
     The parts A B C D F G, which read the kept runs and write the logs, are in tools/round51_parts.py.
Environment: none of its own.  Needs numba (see tools/round51_chain.py for its own environment).

Brief: Vol_III/Claude_Code_instructions_round51_lunar_cable_long_pieces_2026-12-16.md.
Report: docs/round51_lunar_cable_long_pieces_2026-12.md.  Formulas: docs/round51_derivations_2026-12.md (K1 to K12).
Logs: runs/round51_logs/ (one text log and one json a part, the kept runs chain_*.npz, lookup_notes.md).

Continues round 46 and uses its Moon, its orbit of the Moon, its gravity grid, its limit at L1 and its three tests by import, and
round 38's ring sizing and terrain by import.  New here: a piece is a chain (tools/round51_chain.py).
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

LOGS = ch.LOGS
DAY, KM, TNT, GM_M, GM_E, R_M = r46.DAY, r46.KM, r46.TNT, r46.GM_M, r46.GM_E, r46.R_M
G0 = 9.80665                                    # m/s2, standard gravity (for forces given as the mass they would hold at sea level)
STRENGTH = {'CNT': 25e9,                        # Pa, the book's Section 3.2 (an assumption of the book about a yarn of the future)
            'steel': 1.86e9,                    # Pa, Grade 270 prestressing strand (Bekaert's sheet, lookup_notes.md item 7)
            'titanium': 1.137e9}                # Pa, Ti-6Al-4V aged, under half an inch, the least (TIMET's sheet, item 7)
MARKS = (1, 3, 10, 30, 180, 365, 730)           # days
BREAKS = tuple((0, x) for x in (0.0, 90.0, 180.0, 270.0)) + tuple((1, x) for x in (45.0, 135.0, 225.0, 315.0))     # (epoch, longitude of the break)
EPOCHS = (0.0, 7 * DAY)                         # round 46's two times, a week apart
MOON_A = (356.4e6, 384.4e6, 406.7e6)            # m, the Moon's least, mean and greatest distance (round 46)


class Log:
    def __init__(self, name):
        self.path = os.path.join(LOGS, name)
        self.f = open(self.path, 'w', encoding='utf-8')
        self('%s   (tools/round51_lunar_cable.py, %s)' % (name, time.strftime('%Y-%m-%d %H:%M')))

    def __call__(self, s=''):
        print(s, flush=True)
        self.f.write(s + '\n'); self.f.flush()

    def close(self):
        self.f.close()


def jsave(obj, name):
    json.dump(obj, open(os.path.join(LOGS, name), 'w'), indent=1, default=float)


# ----------------------------------------------------------------------------------------------------------------------
# The rings (round 38's and round 46's own functions)
# ----------------------------------------------------------------------------------------------------------------------
def limit(alt):
    """Round 46's limit for a cable that runs against the Moon's orbit: the least of the Moon's three distances."""
    return min(r46.jacobi_limit(alt, a)['against'] for a in MOON_A)


_RING = {}


def ring(name):
    if name in _RING:
        return _RING[name]
    if name == 'fast100':
        d = r46.slow_ring(100e3, r46.LEAD_SIGMA); t = 'the fast ring, CNT at 2.0 GPa, 100 km up'
    elif name == 'fast50':
        lead = ring('fast100')
        v_top = limit(50e3) - (limit(100e3) - lead['v_cable'] - lead['u'])            # the same margin under the limit
        d = r46.slow_ring(50e3, r46.sigma_for(50e3, v_top)); t = 'the fast ring at 50 km'
    elif name in ('s15', 's10', 's06'):
        d = r46.slow_ring(100e3, dict(s15=1.5e9, s10=1.0e9, s06=0.6e9)[name]); t = 'CNT at %.1f GPa, 100 km up' % (d['sigma'] / 1e9)
    elif name in ('f15', 'f10'):
        d = r46.slow_ring(50e3, dict(f15=1.5e9, f10=1.0e9)[name]); t = 'CNT at %.1f GPa, 50 km up' % (d['sigma'] / 1e9)
    elif name in ('steel', 'titanium'):
        d = r38.body_ring(50e3, name, r46.CASING); t = 'round 38\'s %s ring, 50 km up' % name
    d = dict(d)
    M = r38.MATERIALS[d['mat']]
    d.update(u=r46.recoil(d), E=M['E'], m=d['m_cable'], strength=STRENGTH[d['mat']], title=t, name=name, C=2 * math.pi * d['r'])
    d['c'] = math.sqrt(d['E'] * d['area'] / d['m'])                                     # the wave along the cable, with its plates
    _RING[name] = d
    return d


def v_equal(C, alt=100e3):
    """The speed against the Moon's orbit at the ring's height that has the Jacobi constant C above (or below) the gate."""
    lim = limit(alt); nr = 2.665e-6 * (R_M + alt)
    return math.sqrt(max((lim + nr) ** 2 + 2 * C, 0.0)) - nr


# the lengths, the length of a link, and how much softer the cable is made (K4) for a light alloy of cost and truth
LEN = {'whole': None, 'halves': None, '3000': 3000e3, '1000': 1000e3, '300': 300e3, '100': 100e3, '60': 60e3, '30': 30e3, '20': 20e3, '10': 10e3, 'points': 0.0}
LINK = {'whole': 60e3, 'halves': 60e3, '3000': 60e3, '1000': 50e3, '300': 30e3, '100': 20e3, '60': 15e3, '30': 10e3, '20': 6.6e3, '10': 3.3e3}
SOFT = {'whole': 1, 'halves': 1, '3000': 1, '1000': 1, '300': 10, '100': 30, '60': 60, '30': 100, '20': 200, '10': 400}
EVERY = {'300': 2, '100': 4, '60': 6, '30': 8, '20': 12, '10': 24}                         # the long runs follow only every second, fourth ... piece


def lay(d, L, breaks=BREAKS, every=1, ell=None, n_pts=45):
    """The pieces of broken cables: for each break, its epoch and the longitude where the cable parted.  Returns the pieces, for
    each piece its break and its half (+1 the fast one, -1 the slow one), and the length of a piece."""
    eph = r46.ephemeris()
    r, C = d['r'], d['C']
    P, ib, half = [], [], []
    deg = 180 / math.pi
    for b, (e, lon) in enumerate(breaks):
        t0 = EPOCHS[e]
        if L == 'whole':
            N = int(round(C / (ell or LINK[L])))
            s = math.radians(lon) - (np.arange(N) + 0.5) * 2 * math.pi / N              # from the break on, the way the cable runs (against the Moon's turn)
            X, Y, _ = ch.ring_axes(eph, t0)
            p = dict(d=r * (np.cos(s)[:, None] * X + np.sin(s)[:, None] * Y), w=-d['v_cable'] * (-np.sin(s)[:, None] * X + np.cos(s)[:, None] * Y), l0=2 * r * math.sin(math.pi / N) / (1 + d['strain']), ep=e, lon0=lon)
            P.append(p); ib.append(b); half.append(0)
            l = C
            continue
        n = {'halves': 1, 'points': n_pts}.get(L) or max(1, int(round(C / 2 / LEN[L])))
        l = C / 2 / n
        N = 1 if L == 'points' else max(3, int(round(l / (ell or LINK[L]))) + 1)
        for sg in (1, -1):
            for q in range((b * 3) % every, n, every):
                off = (q + 0.5) * l / r * deg
                p = ch.arc(eph, t0, r, lon - off if sg > 0 else lon + off, 0.0 if L == 'points' else l / (1 + d['strain']), N, d['v_cable'] + sg * d['u'], ep=e)
                if L == 'points':
                    p['mass'] = d['m'] * l
                P.append(p); ib.append(b); half.append(sg)
    return P, np.array(ib), np.array(half), (0.0 if L == 'points' else l)


def soft_of(d, L):
    """Steel and titanium are ten times softer along the cable for their mass than CNT already."""
    s = SOFT.get(L, 1)
    return s if d['mat'] == 'CNT' else max(1, s / 10)


def tag_of(name, L, kind=''):
    return '%s_%s%s' % (name, L, '_' + kind if kind else '')


def make(name, L, days, kind='', breaks=BREAKS, every=None, hold=False, strength=None, ell=None, soft=None, zeta=0.1, H=8.0, hits=None, sample=None, tcut=None, quiet=False, **kw):
    """One kept run."""
    tag = tag_of(name, L, kind)
    if ch.kept(tag) is not None:
        return ch.kept(tag)
    d = ring(name)
    every = EVERY.get(L, 1) if every is None else every
    P, ib, half, l = lay(d, L, breaks, every, ell)
    soft = soft_of(d, L) if soft is None else soft
    C = ch.Chains(P, d, EPOCHS, soft=soft, zeta=zeta, hold=hold, strength=strength, links=L != 'points', hits=(every == 1 and L != 'points') if hits is None else hits)
    if tcut is not None:
        tcut(C)
    C.run(days * DAY, H=H, chunk=0.5 * DAY if sample is None else max(sample, 8 * H), sample=1e30 if sample is None else sample, quiet=quiet, label=tag, **kw)
    C.keep(tag, ib=ib, half=half, length=l, every=every, days=days, breaks=np.array(breaks), lon0=np.array([p['lon0'] for p in P]), strength=strength or d['strength'])
    return ch.kept(tag)


# ----------------------------------------------------------------------------------------------------------------------
# What is read from a kept run
# ----------------------------------------------------------------------------------------------------------------------
def bits(D):
    """The parts of the pieces that are still flying and still joined: for each its mass, its center of mass, its length, its state."""
    out = []
    for q in range(len(D['c0'])):
        i = int(D['c0'][q]); end = int(D['c1'][q])
        while i < end:
            if D['st'][i] != ch.FLYING:
                i += 1; continue
            j = i
            while j < end - 1 and D['lk'][j] and D['st'][j + 1] == ch.FLYING:
                j += 1
            m = D['m'][i:j + 1]
            out.append((q, m.sum(), (m[:, None] * D['d'][i:j + 1]).sum(0) / m.sum(), (m[:, None] * D['w'][i:j + 1]).sum(0) / m.sum(), float(D['l0'][i:j].sum()) if j > i else 0.0))
            i = j + 1
    return out


def facts(D, d):
    """The figures of one case."""
    m = D['m']; M = m.sum(); st = D['st']; t = D['dn'][:, 0] / DAY
    qn = np.repeat(np.arange(len(D['c0'])), D['c1'] - D['c0'])
    down = st == ch.DOWN; left = st == ch.LEFT
    F = dict(days=float(D['days']), n=len(D['c0']), nodes=len(m), length=float(D['length']))
    F['down'] = [float(m[down & (t <= x)].sum() / M) if x <= F['days'] + 1e-6 else None for x in MARKS]
    ib = D['ib'][qn]
    per = []
    for b in range(int(ib.max()) + 1):
        k = ib == b
        per.append([float(m[k & down].sum() / m[k].sum()), float(m[k & left].sum() / m[k].sum())])
    per = np.array(per)
    F['down_range'] = [float(per[:, 0].min()), float(per[:, 0].max())]; F['left'] = float(m[left].sum() / M); F['left_range'] = [float(per[:, 1].min()), float(per[:, 1].max())]
    F['up'] = float(m[st == ch.FLYING].sum() / M)
    h = D['half'][qn]
    for nm, sg in (('fast', 1), ('slow', -1)):
        k = h == sg
        if k.any():
            F[nm] = dict(down=float(m[k & down].sum() / m[k].sum()), left=float(m[k & left].sum() / m[k].sum()), up=float(m[k & (st == 0)].sum() / m[k].sum()))
    o = np.argsort(np.where(down, t, np.inf)); cs = np.cumsum(m[o]) / M
    for nm, x in (('t50', 0.5), ('t90', 0.9)):
        i = np.searchsorted(cs, x)
        F[nm] = float(t[o][i]) if i < len(o) and down[o][i] else None
    if down.any():
        la = D['dn'][down, 1]; v = D['dn'][down, 3]; an = D['dn'][down, 4]; md = m[down]
        oo = np.argsort(np.abs(la)); c2 = np.cumsum(md[oo]) / md.sum()
        F.update(first_h=float(t[down].min() * 24), lat95=float(np.abs(la)[oo][np.searchsorted(c2, 0.95)]), latmax=float(np.abs(la).max()), v_ground=[float(np.percentile(v, p)) for p in (5, 50, 95)], vmax_ground=float(v.max()),
                 ang=[float(np.percentile(an, p)) for p in (5, 50, 95)], e_kg=float((md * v * v).sum() / md.sum() / 2))
        F['e_per_m'] = F['e_kg'] * d['m'] * d['C'] / (2 * math.pi * R_M) * md.sum() / M                  # J on each meter of the equator from the share that is down
    F['t_left_first'] = float(t[left].min()) if left.any() else None
    F['T'] = float(D['Tm'].max()); F['stress'] = F['T'] / d['area']; F['breaks'] = int(np.isfinite(D['brk'][:, 0]).sum())
    F['vmax'] = float(D['vmx'].max())
    c99 = np.argsort(D['vmx']); F['v99'] = float(D['vmx'][c99][np.searchsorted(np.cumsum(m[c99]) / M, 0.99)])
    F['Cmax'] = float(D['Cmx'].max()); F['over'] = float(m[D['Cmx'] > 0].sum() / M); F['veq'] = v_equal(F['Cmax'], d['alt'])
    B = [x for x in bits(D) if x[1] > 0]
    if B and F['up'] > 0:
        mm = np.array([x[1] for x in B]); dd = np.array([x[2] for x in B]); ww = np.array([x[3] for x in B]); ll = np.array([x[4] for x in B])
        en = 0.5 * (ww ** 2).sum(1) - GM_M / r46.norm(dd)
        ok = en < 0
        if ok.any():
            q, Q, hh = r46.elements_moon(dd[ok], ww[ok])
            eph = r46.ephemeris()
            Z = eph.frame(D['epochs'][D['ep'][np.array([x[0] for x in B])[ok]]] + float(D['t']))[2]
            inc = np.degrees(np.arccos(np.clip(np.abs((hh * Z).sum(1)), 0, 1)))

            def wp(x, p):
                oo = np.argsort(x); c = np.cumsum(mm[ok][oo]) / mm[ok].sum(); return float(x[oo][min(np.searchsorted(c, p), len(x) - 1)])
            F['peri'] = [(wp(q, p) - R_M) / KM for p in (0.0, 0.5, 1.0)]; F['apo'] = [(wp(Q, p) - R_M) / KM for p in (0.0, 0.5, 1.0)]; F['inc'] = [wp(inc, p) for p in (0.5, 1.0)]
            F['bit_len'] = [float(np.min(ll[ok]) / KM), float(np.median(ll[ok]) / KM), float(np.max(ll[ok]) / KM)]
    F['tiltmax'] = float(np.degrees(np.arcsin(min(1.0, D['zmax'].max()))))
    return F


def pct(x, nd=0):
    return '-' if x is None else ('%.*f%%' % (nd, 100 * x))


# ----------------------------------------------------------------------------------------------------------------------
# RUN: every long run, one after another, each kept
# ----------------------------------------------------------------------------------------------------------------------
LONG = ('whole', 'halves', '3000', '1000', '300', '100', '30', 'points')
TWO = (BREAKS[0], BREAKS[6])


def run_list():
    out = []
    for nm in ('fast100', 'fast50', 'steel', 'titanium'):
        for L in LONG:
            out.append((nm, L, 730, '', {}))
    for nm in ('fast100', 'fast50', 'steel', 'titanium'):
        for L in ('whole', 'halves', '3000', '1000', '300', '100', '30'):
            out.append((nm, L, 180, 'hold', dict(hold=True, soft=1)))                     # the jerk on a caught end is what parts it, so the true stiffness
    for L in ('60', '20', '10'):
        out.append(('fast100', L, 365, '', {}))
    for nm in ('s15', 's10', 's06'):
        for L in LONG:
            out.append((nm, L, 180, '', {}))
    for nm in ('fast100', 'fast50', 'steel', 'titanium', 's10'):
        for L in ('300', '100', '30'):
            out.append((nm, L, 60, 'all', dict(breaks=TWO, every=1)))                  # every piece of two cables, for the other rings
    out.append(('fast100', '10', 60, 'all', dict(breaks=TWO, every=1)))
    for nm in ('fast100', 'fast50', 'steel', 'titanium'):                                 # how a piece turns, looked at every 10 minutes
        for L in ('3000', '1000', '300', '100', '30'):
            out.append((nm, L, 5, 'shape', dict(breaks=(BREAKS[0],), every=4 if L in ('100', '30') else 1, sample=600.0, hits=False)))
    for nm, sg in (('fast100', 4e9), ('steel', 1.2e9), ('titanium', 1.2e9)):              # a cable only twice as strong as its working stress
        for L in ('whole', 'halves', '3000', '1000', '300'):
            out.append((nm, L, 180, 'weak', dict(strength=sg)))
    out.append(('s15', '60', 180, '', {}))                                                # the lengths that are put forward, and the ground holding for them
    for nm, L in (('s15', '30'), ('s15', '60'), ('s15', '100'), ('fast100', '10'), ('s10', '100'), ('s10', '30')):
        out.append((nm, L, 60, 'hold', dict(hold=True, soft=1)))
    return out


def part_run():
    L = run_list(); t_w = time.time(); n = 0
    only = [a for a in os.environ.get('R51_ONLY', '').split(',') if a]
    for nm, ln, days, kind, kw in L:
        if only and nm not in only:
            continue
        if ch.kept(tag_of(nm, ln, kind)) is not None:
            continue
        make(nm, ln, days, kind, **kw); n += 1
    print('RUN: %d runs made, %d in all, %.0f s' % (n, len(L), time.time() - t_w), flush=True)


PARTS = dict(RUN=part_run)


# ----------------------------------------------------------------------------------------------------------------------
# CHK: the checks
# ----------------------------------------------------------------------------------------------------------------------
def still(a=3.844e8):
    """The Moon alone: it stands still and does not turn."""
    return r46.CircEph(a=a, n=0.0, spin=0.0)


def rod(L, v, r0, hours, GM=GM_M, ng=24):
    """The second method: a stiff straight rod in the plane of its orbit, pulled by one body along its whole length (Gauss points),
    carried through time by scipy.  Shares no code with the chain.  Let go along the ring, turning once a lap of the ring."""
    from scipy.integrate import solve_ivp
    x, wg = np.polynomial.legendre.leggauss(ng); s = x * L / 2; wg = wg / 2

    def f(t, y):
        c, sn = math.cos(y[4]), math.sin(y[4])
        px = y[0] + s * c; py = y[1] + s * sn; q = -GM * (px * px + py * py) ** -1.5
        return [y[2], y[3], (wg * q * px).sum(), (wg * q * py).sum(), y[5], (wg * s * (c * q * py - sn * q * px)).sum() * 12 / (L * L)]
    te = np.arange(0.0, hours * 3600 + 1, 30.0)
    q = solve_ivp(f, (0, te[-1]), [r0, 0, 0, v, math.pi / 2, v / r0], rtol=1e-10, atol=1e-6, max_step=200, t_eval=te)
    lo = np.minimum(np.hypot(q.y[0] + L / 2 * np.cos(q.y[4]), q.y[1] + L / 2 * np.sin(q.y[4])), np.hypot(q.y[0] - L / 2 * np.cos(q.y[4]), q.y[1] - L / 2 * np.sin(q.y[4])))
    return q.t, q.y, lo


def jacobi_nodes(D, d, w, e, a):
    """The Jacobi constant of masses at d, w from the Moon's center, the Earth at e, above the gate at L1 (K8)."""
    n = math.sqrt((GM_E + GM_M) / a ** 3); pole = np.array([0, 0, 1.0])
    b = d - e * GM_E / (GM_E + GM_M)
    vt = w - n * np.cross(pole, d)
    return 0.5 * (vt ** 2).sum(1) - GM_E / r46.norm(d - e) - GM_M / r46.norm(d) - 0.5 * n * n * (b[:, 0] ** 2 + b[:, 1] ** 2)


def straight(d, mid, along, vmid, om, L, N, ep=0):
    """A straight piece with its middle at mid, along the unit vector `along`, turning at the vector om."""
    s = (np.arange(N) / (N - 1.0) - 0.5) * L
    P = mid + s[:, None] * along
    return dict(d=P, w=vmid + np.cross(om, s[:, None] * along), l0=L / (N - 1.0), ep=ep, lon0=0.0)


def part_chk():
    log = Log('partCHK_checks.txt'); res = {}
    eph = r46.ephemeris(); d = ring('fast100')
    log('The checks of the chain (the brief\'s Part E).')
    log()
    # 1 points
    sp = r46.d_case('slow_cable')[1]
    dd, ww, tt, lab = r46.make_ring(eph, EPOCHS, R_M + 100e3, sp, 120)()
    P = [dict(d=dd[i:i + 1], w=ww[i:i + 1], l0=1.0, mass=1.0, ep=int(tt[i] > 0)) for i in range(len(dd))]
    D = r46.moon_done('slow_cable')
    C = ch.Chains(P, d, EPOCHS, links=False); rows = []
    log('1. The links cut: round 46\'s own 720 pieces of the slower cable, started from round 46\'s own function, flown by this round\'s engine (8 s steps), piece by piece.')
    log('   %6s %14s %14s %24s' % ('days', 'round 46 down', 'here down', 'same end, piece by piece'))
    quick = bool(os.environ.get('R51_QUICK'))                      # a short form for working on the checks themselves
    for days in (3,) if quick else (3, 10, 30, 60, 180, 360, 720):
        C.run(days * DAY)
        a = (D['fate'] == r46.MOON) & (D['t'] <= days * DAY); b = C.st == ch.DOWN
        rows.append((days, int(a.sum()), int(b.sum()), int((a == b).sum())))
        log('   %6d %14d %14d %18d of 720' % rows[-1])
    k = (D['fate'] == r46.MOON) & (C.st == ch.DOWN) & (D['t'] < 60 * DAY)
    dt = np.abs(D['t'] - C.dn[:, 0])[k]
    log('   Of those down in both within 60 days: the moment of the fall differs by %.0f s as a median, the place by %.3f degrees of latitude, the speed by %.2f m/s.  None left the Moon here or there (%d, %d).' % (
        np.median(dt), np.median(np.abs(D['lat'] - C.dn[:, 1])[k]), np.median(np.abs(D['v_end'] - C.dn[:, 3])[k]), int((C.st == 2).sum()), int((D['fate'] == r46.LEFT_MOON).sum())))
    res['points'] = rows
    # 2 free chain
    log()
    log('2. A free chain far from everything (no body pulls).  1,000 km of the fast ring\'s cable, 21 masses, let go as the ring lets it go, with a wave of 50 m/s put on it across and along, no damping, one day.')
    p = ch.arc(still(), 0.0, d['r'], 0.0, 1000e3, 21, d['v_cable']); x = np.linspace(-1, 1, 21)
    p['w'] = p['w'] + 50.0 * np.sin(3 * x)[:, None] * np.array([0.3, 0.5, 0.8]) - p['w'].mean(0)
    for nin in (8, 16, 32):
        C = ch.Chains([p], d, [0.0], zeta=0.0)
        a0 = C.energy(); C.run(DAY, eph=still(), field=False, terrain=False, gm=(0.0, 0.0, 0.0), r_smooth=0.0, nin=nin); a1 = C.energy()
        E0 = a0[0] + a0[1]; E1 = a1[0] + a1[1]
        r = (nin, 8.0 / nin, (E1 - E0) / E0, float(np.linalg.norm(a1[2] - a0[2]) / (C.m.sum() * 1000.0)), float(np.linalg.norm(a1[3] - a0[3]) / np.linalg.norm(a0[3])))
        res.setdefault('free', []).append(r)
        log('   step %.2f s: energy changed by %+.1e of itself, momentum by %.1e of (mass x 1 km/s), angular momentum by %.1e of itself' % r[1:])
    # 3 swing
    log()
    log('3. The swing about the vertical.  A hanging 50 km piece on a circle 100 km over the Moon as a point, pushed 3 degrees off the vertical.  The textbook (NASA, Tethers in Space Handbook, 1986,')
    log('   page 2-9): the swing in the plane of the orbit goes sqrt(3) = 1.732 times faster than the orbit, across it 2 times.')
    r0 = 1.8374e6; n = math.sqrt(GM_M / r0 ** 3); ep = still()
    for nm, tilt in (('in the plane', np.array([1.0, 0, 0]) * math.cos(0.0524) + np.array([0, 1.0, 0]) * math.sin(0.0524)), ('across the plane', np.array([1.0, 0, 0]) * math.cos(0.0524) + np.array([0, 0, 1.0]) * math.sin(0.0524))):
        C = ch.Chains([straight(d, np.array([r0, 0, 0.0]), tilt, np.array([0, n * r0, 0.0]), np.array([0, 0, n]), 50e3, 11)], d, [0.0], soft=10)
        A = []
        for j in range(1, 1200):
            C.run(j * 40.0, eph=ep, field=False, terrain=False, gm=(0.0, GM_M, 0.0), r_smooth=0.0)
            b = C.d[-1] - C.d[0]; c = (C.m[:, None] * C.d).sum(0); up = c / np.linalg.norm(c); fw = np.cross([0, 0, 1.0], up)
            A.append((C.t, math.atan2(b @ fw, b @ up) if nm == 'in the plane' else math.asin(b[2] / np.linalg.norm(b))))
        A = np.array(A); z = np.where((A[:-1, 1] < 0) & (A[1:, 1] >= 0))[0]
        tz = A[z, 0] - A[z, 1] * 40.0 / (A[z + 1, 1] - A[z, 1]); T = np.diff(tz).mean(); want = 2 * math.pi / n / (math.sqrt(3) if nm == 'in the plane' else 2.0)
        res['swing_' + nm.split()[0]] = [T, want]
        log('   %-17s period %.1f s over %d swings; the formula %.1f s; off by %+.2f%%' % (nm, T, len(tz) - 1, want, 100 * (T / want - 1)))
    # 4 Section 4.4
    log()
    GE = r46.GM_E; rp = 7078137.0; vp = 8331.0; mE = 103569.0
    earth = dict(E=500e9, area=683e9 / 12.5e9, m=mE, strength=25e9)
    L = 1000e3; w = vp / rp
    C = ch.Chains([straight(earth, np.array([rp, 0, 0.0]), np.array([1.0, 0, 0]), np.array([0, vp, 0.0]), np.array([0, 0, w]), L, 41)], earth, [0.0], zeta=1.0)
    # start it at the stretch that the pull gives, so that no wave is left in it
    s = (np.arange(40) + 0.5) / 40 - 0.5; T0 = (w * w + 2 * GE / rp ** 3) * mE * L * L / 8 * (1 - 4 * s ** 2)
    g = C.l0[:40] * (1 + T0 / C.EA); xx = np.concatenate(([0], np.cumsum(g))); xx -= xx[20]
    C.d[:, 0] = rp + xx; C.w[:, 1] = vp + w * xx
    C.run(40.0, H=1.0, eph=still(), field=False, terrain=False, gm=(0.0, GE, 0.0), r_smooth=0.0)
    res['s44'] = [float(C.Tm.max()), float((w * w + 2 * GE / rp ** 3) * mE * L * L / 8)]
    log('4. Section 4.4\'s 47 GN: a hanging 1,000 km piece of the Earth ring\'s cable (103,569 kg/m) at its low point, 7,078 km, 8,331 m/s: the chain %.1f GN, FORMULA K6 %.1f GN, the book "about 47 GN".' % (res['s44'][0] / 1e9, res['s44'][1] / 1e9))
    log('   (47 GN is the weight of %.1f million tonnes at sea level.)' % (47e9 / G0 / 1e9))
    # 5 rod
    log()
    log('5. A second method: a stiff straight rod worked by scipy (no shared code), the Moon alone as a point, against the chain.  Let go along the ring 100 km up.')
    log('   %8s %9s | %-34s | %-34s' % ('length', 'speed', 'first end at the ground, hours', 'turns in space after one orbit'))
    for L, v in ((1000e3, 2083.5), (1000e3, 2220.7), (300e3, 2083.5), (300e3, 2220.7), (100e3, 2152.1), (30e3, 2152.1)):
        a = 1 / (2 / r0 - v * v / GM_M); Th = 2 * math.pi * math.sqrt(a ** 3 / GM_M) / 3600
        tr, y, lo = rod(L, v, r0, 1.2 * Th)
        hit = np.where(lo < R_M)[0]; t1 = tr[hit[0]] / 3600 if len(hit) else None
        N = 21
        p = straight(d, np.array([r0, 0, 0.0]), np.array([0, 1.0, 0]), np.array([0, v, 0.0]), np.array([0, 0, v / r0]), L, N)
        C = ch.Chains([p], d, [0.0], soft=1 if L > 2e5 else 30); ang = [math.pi / 2]; tt2 = [0.0]; tc = None; D60 = 120.0
        while C.t < 1.2 * Th * 3600 and (C.st == 1).sum() == 0:
            C.run(C.t + D60, eph=still(), field=False, terrain=False, gm=(0.0, GM_M, 0.0))
            b = C.d[-1] - C.d[0]; ang.append(math.atan2(b[1], b[0])); tt2.append(C.t)
        if (C.st == 1).any():
            tc = np.nanmin(C.dn[:, 0]) / 3600
        ang = np.unwrap(ang); te = min(tt2[-2], 0.97 * Th * 3600)
        n1 = (np.interp(te, tt2, ang) - ang[0]) / 2 / math.pi; n2 = (np.interp(te, tr, y[4]) - y[4, 0]) / 2 / math.pi
        res.setdefault('rod', []).append([L, v, t1, tc, n2, n1])
        log('   %5.0f km %5.0f m/s | rod %-10s chain %-12s | rod %.2f   chain %.2f  (up to hour %.1f)' % (L / KM, v, '%.2f' % t1 if t1 else 'not', '%.2f' % tc if tc else 'not', n2, n1, te / 3600))
    # 6 Jacobi
    log()
    log('6. The Jacobi constant of a whole piece.  The Earth and the Moon on circles, no Sun, no ground: the mean over the piece, with the stretch in its links, should not rise, while single')
    log('   masses in it trade energy.  Two pieces at the slow half\'s speed, 2 days, over which neither goes deep into the point that stands for the Moon.')
    log('   With the damping of the runs the mean may fall a little and must not rise.  With no damping at all the links\' own step of the runs feeds a slack and snapping chain; half that step cures it.')
    ce = r46.CircEph(a=384.4e6)
    for L, N in ((300e3, 16), (1000e3, 21)):
        for H, z, f in ((8.0, 0.1, 1), (4.0, 0.1, 1), (8.0, 0.1, 2), (8.0, 0.0, 1), (8.0, 0.0, 2)):
            p = ch.arc(ce, 0.0, d['r'], 30.0, L, N, d['v_cable'] - d['u'])
            C = ch.Chains([p], d, [0.0], zeta=z); nin = f * max(1, int(math.ceil(H / min(2.0, 0.5 * L / (N - 1) / C.c))))
            def mean():
                e = -ce.moon_pv(np.array([C.t]))[0][0]
                J = jacobi_nodes(None, C.d, C.w, e, ce.a); M = C.m.sum()
                return float((C.m * J).sum() / M + C.energy()[1] / M), J
            J0, j0 = mean(); lim = r46.jacobi_limit(100e3, ce.a)['phi_L1']; worst = [0.0, 0.0]; top = -1e30
            for j in range(1, 97):
                C.run(j * 1800.0, eph=ce, field=False, terrain=False, gm=(GM_E, GM_M, 0.0), r_smooth=0.0, H=H, nin=nin)
                J1, j1 = mean(); worst = [min(worst[0], J1 - J0), max(worst[1], J1 - J0)]; top = max(top, j1.max())
            res.setdefault('jacobi', []).append([L, H, z, H / nin, J0 - lim, worst, top - lim])
            log('   %5.0f km, kicks %.0f s, links %.2f s, damping %.1f: the piece stands %.0f J/kg under the gate; its mean moves between %+.0f and %+.0f J/kg; its best mass reaches %+.0f J/kg against the gate; nearest to the center %.0f km' % (L / KM, H, H / nin, z, lim - J0, *worst, top - lim, C.rlow.min() / KM))
    # 7 sensitivity
    log()
    log('7. The number of masses, the step, the stiffness and the damping.  The fast ring\'s cable after 60 days, all eight breaks (round 51\'s runs), the ground taking the end that touches.')
    log('   %-34s %7s %6s | %8s %8s %8s | %10s %9s %8s' % ('', 'masses', 'step s', 'down', 'left', 'up', 'first h', 'GPa', 'top m/s'))
    for Ln in () if quick else ('whole', 'halves', '3000', '1000', '300', '100'):
        b = LINK[Ln]; so = SOFT[Ln]; n0 = None
        for nm, kw in (('as run', {}), ('links half as long', dict(ell=b / 2)), ('links a quarter as long', dict(ell=b / 4)), ('gravity every 4 s', dict(H=4.0)), ('the cable %s' % ('at its true stiffness' if so > 1 else '10 times softer'), dict(soft=1 if so > 1 else 10)),
                       ('damping a fifth', dict(zeta=0.02)), ('damping five times', dict(zeta=0.5)), ('half the step of the links', dict(nin=2))):
            if 'nin' in kw:
                kw = dict(nin=2 * n0)
            D = make('fast100', Ln, 60, 'chk_' + nm.replace(' ', '_'), hits=False, quiet=True, **kw)
            F = facts(D, d)
            n0 = n0 or int(D['nin'])
            res.setdefault('sens', []).append([Ln, nm, F['nodes'], float(D['H']) / int(D['nin']), 1 - F['left'] - F['up'], F['left'], F['up'], F.get('first_h'), F['stress'] / 1e9, F['vmax']])
            log('   %-7s %-26s %7d %6.2f | %8s %8s %8s | %10.2f %9.2f %8.0f' % (Ln, nm, F['nodes'], float(D['H']) / int(D['nin']), pct(1 - F['left'] - F['up'], 1), pct(F['left'], 1), pct(F['up'], 1), F.get('first_h') or 0, F['stress'] / 1e9, F['vmax']))
    # 8 recoil
    log()
    n = 401; l0 = 15e3; e = d['strain']
    p = dict(d=np.stack((np.arange(n) * l0 * (1 + e), np.zeros(n) + 5e7, np.zeros(n)), 1), w=np.zeros((n, 3)), l0=l0, ep=0, lon0=0.0)
    C = ch.Chains([p], d, [0.0], zeta=0.1); C.run(120.0, H=1.0, eph=still(), field=False, terrain=False, gm=(0.0, 0.0, 0.0), r_smooth=0.0)
    T = C.EA * np.maximum(r46.norm(np.diff(C.d, axis=0)) / l0 - 1, 0); fr = np.where(T > 0.5 * d['T'])[0].min() * l0 / 120.0; u = float(np.median(C.w[5:80, 0]))
    res['recoil'] = [u, d['u'], float(fr), d['c']]
    log('8. The recoil.  6,000 km of the cable laid straight at its working tension, both ends let go: behind the relief it moves at %.1f m/s (the book\'s Equation 4.3 as round 46 uses it: %.1f; with the mass of its plates: %.1f),' % (u, d['u'], d['T'] / d['m'] / d['c']))
    log('   and the relief runs at %.0f m/s (FORMULA, with the plates: %.0f).  It is round the ring in %.0f s.' % (fr, d['c'], d['C'] / 2 / d['c']))
    jsave(res, 'partCHK.json'); log.close()


# ----------------------------------------------------------------------------------------------------------------------
# BREAK: the first hours of the whole cable after it has parted in one place
# ----------------------------------------------------------------------------------------------------------------------
def part_break():
    log = Log('partBREAK_the_first_hours.txt'); res = {}
    d = ring('fast100')
    log('The cable parts in one place (Part B item 1).  SIM: the whole cable, stretched as it runs, one link cut, nothing else holding it (the casing has let go).  Links of 15 km at the true stiffness.')
    P, ib, half, l = lay(d, 'whole', breaks=((0, 0.0),), ell=15e3)
    C = ch.Chains(P, d, EPOCHS, zeta=0.1)
    N = C.N; th = -(np.arange(N) + 0.5) * 2 * math.pi / N
    rows = []
    for t in (30, 60, 120, 200, 300, 340, 400, 600, 900, 1200, 1800, 2700, 3600, 5400, 7200):
        C.run(float(t), H=2.0)
        fl = C.st == ch.FLYING
        rr = r46.norm(C.d); e1 = C.d / rr[:, None]
        s = r46.norm(np.diff(C.d, axis=0)); T = np.where(C.lk[:-1] > 0, np.maximum(s - C.l0[:-1], 0) / C.l0[:-1] * C.EA, 0)
        u = np.diff(C.d, axis=0) / s[:, None]
        cs = (u[1:] * u[:-1]).sum(1); ok = (C.lk[:-2] > 0) & (C.lk[1:-1] > 0)
        fold = int((cs[ok] < 0).sum())
        sp = r46.norm(C.w)
        n4 = N // 8
        rows.append(dict(t=t, fast=float(np.median(sp[:n4])), slow=float(np.median(sp[-n4:])), T=float(T.max()), slack=float((T[C.lk[:-1] > 0] <= 0).mean()), folds=fold, low=float((rr[fl].min() - R_M) / KM), high=float((rr[fl].max() - R_M) / KM), down=C.share(1), vmax=float(sp[fl].max())))
    log('   %6s %10s %10s %9s %8s %7s %9s %9s %7s %9s' % ('s', 'fast end', 'slow end', 'tension', 'links', 'sharp', 'lowest', 'highest', 'down', 'fastest'))
    log('   %6s %10s %10s %9s %8s %7s %9s %9s %7s %9s' % ('', 'm/s', 'm/s', 'GN', 'slack', 'folds', 'km', 'km', '', 'm/s'))
    for q in rows:
        log('   %6d %10.0f %10.0f %9.1f %8s %7d %9.0f %9.0f %7s %9.0f' % (q['t'], q['fast'], q['slow'], q['T'] / 1e9, pct(q['slack']), q['folds'], q['low'], q['high'], pct(q['down']), q['vmax']))
    res['rows'] = rows
    log('   The tension does not stay away.  Once the casing has let go, the cable\'s own excess speed has nothing but the cable to hold it, and it pulls itself taut again: FORMULA K5, m (v^2 - g r) = %.1f GN for a' % (
        d['m'] * (d['v_cable'] ** 2 - d['g'] * d['r']) / 1e9))
    log('   cable still lying on its circle, against the %.1f GN it runs at with its casing.  The most in the first two hours was %.0f GN (the weight of %.1f million tonnes at sea level), %.1f GPa.' % (
        d['T'] / 1e9, C.Tm.max() / 1e9, C.Tm.max() / G0 / 1e9, C.Tm.max() / d['area'] / 1e9))
    res['Tmax'] = float(C.Tm.max())
    log()
    g = d['g']; vr = d['v_cable'] ** 2 / d['r']; mk = r46.CASING; mc = d['m']
    a_free = vr - g; a_pair = (d['T'] / d['r']) / (mc + mk)
    res.update(a_free=a_free, a_pair=a_pair, lev0=mk * d['g_net'], lev1=mk * (d['g_net'] + a_pair), t_gap=math.sqrt(2 * 0.1 / a_free), t_round=d['C'] / 2 / d['c'])
    log('The cable and its casing (FORMULA K5).  With the tension gone the cable pushes outward with m (v^2/r - g) = %.1f kN on each meter (%.0f t at sea level).  Set free of the casing it leaves at %.2f m/s2 and' % (mc * a_free / 1e3, mc * a_free / G0 / 1e3, a_free))
    log('   crosses the 100 mm gap in %.2f s.  If the levitation holds on, cable and casing rise together at %.2f m/s2, and the levitation has to carry %.1f kN/m in place of %.1f (%.0f%% more).  By the time the relief has' % (
        res['t_gap'], a_pair, res['lev1'] / 1e3, res['lev0'] / 1e3, 100 * (res['lev1'] / res['lev0'] - 1)))
    log('   gone round (%.0f s) the pair would be %.0f km up from the ring and rising at %.0f m/s.  Which of the two happens is not known and was not run.' % (res['t_round'], 0.5 * a_pair * res['t_round'] ** 2 / KM, a_pair * res['t_round']))
    e_b = d['strength'] / d['E']; res['fold_r'] = d['side'] / 2 / e_b
    log('   A fold breaks the cable when it is tighter than half its thickness over its breaking strain (%.0f%%): %.2f m / 2 / %.2f = %.0f m.' % (100 * e_b, d['side'], e_b, res['fold_r']))
    jsave(res, 'partBREAK.json'); log.close()


# ----------------------------------------------------------------------------------------------------------------------
# LETGO: a piece that parts by itself at the worst moment.  The kept run says when the end of each piece stood highest against the
# gate; the same run is made again (it is the same to the last digit) with the piece cut a quarter of its length from that end then.
# ----------------------------------------------------------------------------------------------------------------------
LG = (('fast100', '1000'), ('fast100', '300'), ('fast100', '100'), ('fast100', '60'), ('fast100', '30'), ('fast100', '20'), ('fast100', '10'), ('s15', '300'), ('s15', '100'), ('s15', '60'), ('s15', '30'), ('s10', '300'), ('s10', '100'), ('fast50', '100'), ('fast50', '30'))


def part_letgo():
    for nm, L in LG:
        K = ch.kept(tag_of(nm, L))
        if K is None:
            print('no kept run %s %s' % (nm, L)); continue
        span = 60.0

        def cut(C, K=K):
            for q in range(len(C.c0)):
                i0, i1 = C.c0[q], C.c1[q]; n = i1 - i0
                tq = np.where(K['CmxT'][i0:i1] < span * DAY, K['Cmx'][i0:i1], -1e30)
                # a mass that the ground had already cut loose does not count: only the two ends of the piece, before its first touch
                t1 = np.nanmin(K['dn'][i0:i1, 0]) if np.isfinite(K['dn'][i0:i1, 0]).any() else 1e30
                best = None
                for e in (0, n - 1):
                    if K['CmxT'][i0 + e] < t1 - 60 and (best is None or tq[e] > tq[best]):
                        best = e
                if best is None:
                    continue
                k = i0 + max(1, (n - 1) // 4) - 1 if best == 0 else i1 - 1 - max(1, (n - 1) // 4)
                C.tcut[k] = K['CmxT'][i0 + best]
        make(nm, L, 180, 'letgo', tcut=cut, hits=False)


# ----------------------------------------------------------------------------------------------------------------------
# HOLD: check 7 again for the runs in which the ground holds what touches it
# ----------------------------------------------------------------------------------------------------------------------
def part_hold():
    log = Log('partHOLD_check_of_the_ground_holding.txt'); res = []
    d = ring('fast100')
    log('Check 9.  The runs in which the ground holds what touches it: the number of masses, the step and the damping.  The fast ring, 20 days, all eight breaks, true stiffness.')
    log('   %-34s %7s %6s | %8s %8s %8s | %10s %9s %8s %7s' % ('', 'masses', 'step s', 'down', 'left', 'up', 'first h', 'GPa', 'top m/s', 'parted'))
    for Ln in ('whole', '3000', '1000', '300', '100'):
        b = LINK[Ln]; n0 = None
        for nm, kw in (('as run', {}), ('links half as long', dict(ell=b / 2)), ('links a quarter as long', dict(ell=b / 4)), ('half the step', dict(nin=2)), ('damping five times', dict(zeta=0.5))):
            if 'nin' in kw:
                kw = dict(nin=2 * n0)
            D = make('fast100', Ln, 20, 'chkhold_' + nm.replace(' ', '_'), hold=True, soft=1, hits=False, quiet=True, **kw)
            n0 = n0 or int(D['nin']); F = facts(D, d)
            res.append([Ln, nm, F['nodes'], float(D['H']) / int(D['nin']), 1 - F['left'] - F['up'], F['left'], F['up'], F.get('first_h'), F['stress'] / 1e9, F['vmax'], F['breaks']])
            log('   %-7s %-26s %7d %6.2f | %8s %8s %8s | %10.2f %9.2f %8.0f %7d' % (Ln, nm, F['nodes'], res[-1][3], pct(res[-1][4], 1), pct(F['left'], 1), pct(F['up'], 1), F.get('first_h') or 0, F['stress'] / 1e9, F['vmax'], F['breaks']))
    jsave(res, 'partHOLD.json'); log.close()


PARTS.update(CHK=part_chk, BREAK=part_break, LETGO=part_letgo, HOLD=part_hold)


def main():
    todo = [a.upper() for a in sys.argv[1:]] or [p for p in PARTS if p not in ('RUN', 'LETGO')]
    for name in todo:
        if name not in PARTS:
            raise SystemExit('no part %s; parts: %s' % (name, ' '.join(PARTS)))
        t0 = time.time()
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            PARTS[name]()
        print('part %s done in %.0f s' % (name, time.time() - t0), flush=True)


if __name__ == '__main__':
    main()
