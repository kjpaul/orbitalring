#!/usr/bin/env python3
"""
Round 44: Paul's fed floor carried further, its cold, the mixed arrangement beside it, and the release.
Book: Orbital Ring Engineering, Volume I: Chapters 7 and 10 (a study; no default is changed, the book is not edited).
Run: python tools/round44_fed_floor.py [part ...]
     parts: A B C D E F G (default: all of these, in that order; each reads what the ones before it kept)
            BRUN  the runs in time of the winding's cross-section for Part B (kept; B reads them)
            DRUN  the launch from the orbital velocity to the release under the track's control (kept; D reads it)
            FRUN  round 35's release runs for Part F (kept; F reads them)
Environment: ORBITAL_RING_ALT_KM, ORBITAL_RING_CABLE, ORBITAL_RING_HW_KGM (the ring, through ring_altitude.py)

Brief: Vol_III/Claude_Code_instructions_round44_fed_floor_cold_and_release_2026-12-15.md.
Report: docs/round44_fed_floor_cold_and_release_2026-12.md.  Formulas: docs/round44_derivations_2026-12.md (R1 to R7).
Logs: runs/round44_logs/.

Continues round 43 and uses its tool as it stands (Pair, winding, the tapes, the launch helpers of rounds 40 and 37, the
ladder of round 42, round 35's fine model of a release).  New here:
  the floor with its width free     the same two rows of windings with no iron, with the width, the pole pitch, the coil
                                    sides' width and the split of the ampere-turns between sled and track all free (R1)
  the winding's cross-section       the track's winding as bundles of tape, each tape a strip of superconductor with its
  in time                           copper beside it, in the field of the craft's front and tail (SIM, R2 and R3)
  the cold                          looked-up figures for plants, insulation and supports (R4)
  the gap's control from the track  the craft over lengths of conductor that are each set ahead of it (SIM, R5)
  the lift and the hand-over        the sled on the floor and on round 42's ladders together (SIM, R6)
  releases that are not as planned  round 35's release_case with the craft's hold given its own time and share (SIM, R7)
Nothing of a launch's thrust or profile is assumed: every speed, acceleration and time is read from a run of lsm_simulation.py.
"""
import os as _os, sys as _sys
ROOT = _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))
_sys.path.insert(0, ROOT)
_sys.path.insert(0, _os.path.join(ROOT, 'tools'))
import json
import math
import os
import pickle
import sys
import time
import warnings

import numpy as np

import round43_track_coils as r43

r42, r40, r37 = r43.r42, r43.r40, r43.r37
LOGS = os.path.join(ROOT, 'runs', 'round44_logs')
os.makedirs(LOGS, exist_ok=True)
MU0, G0 = r43.MU0, r43.G0
M_SC, L_SLED, L_RING = r43.M_SC, r43.L_SLED, r43.L_RING
M_REST, L_CRAFT, ZONE, U_REL, V_ZERO = r43.M_REST, r43.L_CRAFT, r43.ZONE, r43.U_REL, r43.V_ZERO
TAPE_G, HALF, RATE, EXTRA = r43.TAPE_G, r43.HALF, r43.RATE, r43.EXTRA
WALLS, CLEAR = r43.WALLS, r43.CLEAR
a_at, series = r43.a_at, r43.series
M_CASING0 = 12000.0                 # kg/m, the book's casing with no track on it
trapz = getattr(np, 'trapezoid', None) or np.trapz


class Log(r37.Log):
    def __init__(self, name):
        self.path = os.path.join(LOGS, name)
        self.f = open(self.path, 'w', encoding='utf-8')
        self('%s   (tools/round44_fed_floor.py, %s)' % (name, time.strftime('%Y-%m-%d %H:%M')))


def jsave(obj, name):
    json.dump(obj, open(os.path.join(LOGS, name), 'w'), indent=1, default=float)


def jload(name, folder=None):
    return json.load(open(os.path.join(folder or LOGS, name)))


# ----------------------------------------------------------------------------------------------------------------------
# THE TAPES at any temperature (R1).  Tape A as round 42 has it at 20 and 30 K.  Between 30 and 70 K it falls as the
# repository's 2019 sample was measured to fall (30, 50, 60, 70 K) [ASSUMED: the same fall for tape A], and from 70 K
# to the critical temperature in a straight line [ASSUMED].  The casing's own tape is round 40's, at 70 K only.
# ----------------------------------------------------------------------------------------------------------------------
T_CRIT = 92.0            # K, where a REBCO tape stops carrying (looked up; see the report's sources)
_S19 = {}


def _s19(T, B):
    if T not in _S19:
        _S19[T] = r42.Tape42(int(T), '2019')
    return _S19[T](max(B, 0.5))


def tape_a(T):
    """Tape A at the temperature T (K): a function of the field (T) that gives amperes for 12 mm."""
    def ic(B):
        if T <= 20.0:
            return r42.SST_20(B)
        if T <= 30.0:
            u = (T - 20.0) / 10.0
            return math.exp((1 - u) * math.log(r42.SST_20(B)) + u * math.log(r42.SST_30(B)))
        base = r42.SST_30(B) / _s19(30.0, B)
        if T >= 70.0:
            return max(base * _s19(70.0, B) * (T_CRIT - T) / (T_CRIT - 70.0), 1e-6)
        grid = (30.0, 50.0, 60.0, 70.0)
        j = max(k for k in range(3) if grid[k] <= T)
        u = (T - grid[j]) / (grid[j + 1] - grid[j])
        return base * math.exp((1 - u) * math.log(_s19(grid[j], B)) + u * math.log(_s19(grid[j + 1], B)))
    return ic


def tape_for(name):
    return r42.Tape42(70, 'ap') if name == 'casing 70 K' else tape_a(float(name.split()[1]))


# ----------------------------------------------------------------------------------------------------------------------
# THE FLOOR WITH ITS WIDTH FREE (R1)
# ----------------------------------------------------------------------------------------------------------------------
KAPPA = 3.0              # the floor's design figure: the current the sled's magnets take off a closed track coil, over the current left in it (R1)
K_MIN = 3.0              # the least of that figure the sled is let ride at


def self_energy(P):
    """Field energy of the track's row by itself for each square meter of track (J/m2): the sum over its waves of
    mu0 K^2 / (8 k).  Round 43's Pair.energy has 4 where the 8 belongs, so this is half of it (see the report)."""
    return 0.5 * P.energy()


def shared(P, dg=0.0):
    """The energy the two rows share for each square meter (J/m2) with the gap opened by dg: the sum of p_n / k."""
    return float(np.sum(P.p_n / P.k * np.exp(-P.k * dg)))


def size(q, W, tau, g, tape_s, tape_t, wcf=0.6, kappa=KAPPA, ratio=1.0, rate=RATE):
    """Two rows that pull q (N on each meter of track) on a floor W wide, a pole every tau, coil sides wcf x tau wide.
    kappa: the track's lengths are closed for the pass; the sled's magnets take kappa x the track's working current
    off it, so it is charged beforehand to (1 + kappa) x that.  kappa None: the track's current is held by its supply,
    and `ratio` is the sled's ampere-turns over the track's.
    The currents returned are the working ones at this load.  The tape is sized for sqrt(rate) more on each side (so
    that the pair can give `rate` times the load), at half of its limit at the field it then lies in."""
    ds = dt = 0.03
    wc = wcf * tau
    mg = math.sqrt(rate)
    for _ in range(100):
        P1 = r43.Pair(tau, 1e6, 1e6, ds, dt, g, wc)
        prod = q / W / P1.pull()
        ck = shared(P1) / (2 * self_energy(P1))
        r = ratio if kappa is None else kappa / ck
        NIs = 1e6 * math.sqrt(prod * r); NIt = 1e6 * math.sqrt(prod / r)
        P = r43.Pair(tau, NIs, NIt, ds, dt, g, wc)
        Bs, Bt, at_t, at_s = P.fields()
        kap = ck * NIs / NIt
        NI0 = NIt * (1 + kap) if kappa is not None else NIt
        B0 = (Bt - at_t) * NI0 / NIt                          # the track's own field before the craft arrives
        ns = mg * NIs / (HALF * tape_s(mg * Bs))
        nt = max(mg * NIt / (HALF * tape_t(mg * Bt)), mg * NI0 / (HALF * tape_t(mg * B0)))
        ds_new = ns * 0.012 * r37.TAPE_T / 0.5 / wc; dt_new = nt * 0.012 * r37.TAPE_T / 0.5 / wc
        if abs(ds_new - ds) + abs(dt_new - dt) < 1e-5:
            break
        ds, dt = 0.5 * (ds + ds_new), 0.5 * (dt + dt_new)
        if ds > 2 * tau or dt > 2 * tau:
            return None
    else:
        return None
    return dict(P=P, tau=tau, g=g, W=W, wc=wc, NIs=NIs, NIt=NIt, NI0=NI0, kap=kap, ck=ck, Bs=Bs, Bt=Bt, B0=B0, at_t=at_t, at_s=at_s, ns=ns, nt=nt, ds=ds, dt=dt,
                kg_s=ns * TAPE_G / tau * W, kg_t=nt * TAPE_G / tau * W, energy=self_energy(P) * W, energy0=self_energy(P) * W * (NI0 / NIt) ** 2, shared=shared(P) * W, closed=kappa is not None)


def pull_at(d, dg=0.0, load_share=None, ni0=None):
    """The pull on each meter of track (N/m) with the gap opened by dg.  Closed lengths keep their flux: the track's
    current under the craft is what it was charged to, less what the sled's magnets take off it at this gap."""
    P = d['P']
    base = P.pull(dg) * d['W']
    if not d['closed']:
        return base
    ni0 = d['NI0'] if ni0 is None else ni0
    it = ni0 / d['NIt'] - d['kap'] * shared(P, dg) / shared(P)
    return base * it


def stiffness(d, dg=0.0, ni0=None):
    """How fast the pull grows as the gap opens (N/m for each meter of track): plus holds the gap, minus lets it run."""
    e = 1e-4
    return (pull_at(d, dg + e, ni0=ni0) - pull_at(d, dg - e, ni0=ni0)) / (2 * e)


def charge_for(d, share, dg):
    """The ampere-turns a closed length is charged to beforehand so that the pull is `share` of the design load with the
    gap opened by dg, and the figure kappa there (the current the sled takes off, over the current left)."""
    P = d['P']
    under = share * P.pull() / P.pull(dg)                      # the track's current under the craft, in units of the design's
    off = d['kap'] * shared(P, dg) / shared(P)
    return (under + off) * d['NIt'], (off / under if abs(under) > 1e-9 else float('inf'))


def floor(W=8.0, tau=2.0, wcf=0.6, kappa=KAPPA, ratio=1.0, clear=CLEAR, sled='A 20', track='casing 70 K', a=None, load_kgm=None, rate=RATE):
    """Paul's floor sized for the load at the acceleration a (the release if not given)."""
    a = a_at(U_REL) if a is None else a
    load_kgm = M_SC / L_CRAFT + M_REST if load_kgm is None else load_kgm
    m = 0.0
    for _ in range(8):
        q = (load_kgm + m) * a
        d = size(q, W, tau, clear + WALLS, tape_for(sled), tape_for(track), wcf, kappa, ratio, rate)
        if d is None:
            return None
        m = d['kg_s'] * EXTRA
    st = stiffness(d)
    d.update(q=q, m_sled=m, m_track=d['kg_t'] * EXTRA, clear=clear, sled=sled, track=track, ratio=ratio, wcf=wcf, load_kgm=load_kgm, a=a, rows=W / tau, stiff=st,
             side=d['P'].stiff() * W, t_run=(math.sqrt((load_kgm + m) / -st) if st < 0 else None), f_b=(math.sqrt(st / (load_kgm + m)) / (2 * math.pi) if st > 0 else None))
    return d


def room_at(d, v):
    """The room (m) the sled can ride at, at the speed v above the orbital velocity.  Closed lengths: the largest room
    at which the figure kappa is still K_MIN and the charge is no more than the release's.  Held current: the room at
    which the release currents' pull equals the load."""
    share = abs(a_at(v)) / d['a']
    lo, hi = (0.0 if d['closed'] else -0.09), 6.0          # a closed floor rides no closer than its design room
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if d['closed']:
            ni0, kap = charge_for(d, share, mid)
            ok = kap >= K_MIN - 1e-6 and ni0 <= d['NI0'] * 1.0001
        else:
            ok = d['P'].pull(mid) / d['P'].pull() > share / RATE
        if ok:
            lo = mid
        else:
            hi = mid
    return d['clear'] + lo


def side_forces(d, I_t=None, sled=True):
    """Force on each coil side of the track's row (N on each meter of track): across the track (plus: toward +y) and
    toward the sled, from the other coil sides of the track and from the sled's.  Each coil side is a block of straight
    filaments, endless along the track (R1).  I_t: the track's ampere-turns in a coil side (the working ones if None)."""
    n = int(round(d['rows']))
    tau, wc, g = d['tau'], d['wc'], d['g']
    I_t = d['NIt'] if I_t is None else I_t
    ny, nz = 24, 4

    def block(yc, z0, depth, cur):
        y = yc + (np.arange(ny) + 0.5) / ny * wc - wc / 2
        z = z0 + (np.arange(nz) + 0.5) / nz * depth
        Y, Z = np.meshgrid(y, z)
        return Y.ravel(), Z.ravel(), np.full(Y.size, cur / Y.size)
    yc = (np.arange(n) - (n - 1) / 2.0) * tau
    trk = [block(yc[i], -d['dt'], d['dt'], (-1) ** i * I_t) for i in range(n)]            # the track's faces at z = 0, windings below
    sld = [block(yc[i], g, d['ds'], (-1) ** i * d['NIs']) for i in range(n)] if sled else []
    out = []
    for i in range(n):
        fy = fz = 0.0
        yi, zi, ci = trk[i]
        for j, (yj, zj, cj) in enumerate(trk + sld):
            if j == i:
                continue
            dy = yi[:, None] - yj[None, :]; dz = zi[:, None] - zj[None, :]
            f = MU0 / (2 * math.pi) * ci[:, None] * cj[None, :] / (dy * dy + dz * dz)          # parallel currents attract
            fy += float(-(f * dy).sum()); fz += float(-(f * dz).sum())
        out.append(dict(y=float(yc[i]), fy=fy, fz=fz))
    return out


LAYOUTS = (                                   # name, width, pole pitch, coil side's width over the pitch, kappa (None: the current held, equal ampere-turns)
    ('round 43: 4 m, a pole every 1 m, current held', 4.0, 1.0, 0.6, None),
    ('4 m, a pole every 1 m, closed', 4.0, 1.0, 0.6, KAPPA),
    ('4 m, a pole every 2 m, closed', 4.0, 2.0, 0.6, KAPPA),
    ('8 m, a pole every 1 m, closed', 8.0, 1.0, 0.6, KAPPA),
    ('8 m, a pole every 2 m, current held', 8.0, 2.0, 0.6, None),
    ('8 m, a pole every 2 m, closed, kappa 1.5', 8.0, 2.0, 0.6, 1.5),
    ('8 m, a pole every 2 m, closed', 8.0, 2.0, 0.6, KAPPA),
    ('8 m, a pole every 2 m, closed, kappa 2', 8.0, 2.0, 0.6, 2.0),
    ('8 m, a pole every 2 m, closed, wide coil sides', 8.0, 2.0, 0.8, KAPPA),
    ('8 m, a pole every 4 m, closed', 8.0, 4.0, 0.6, KAPPA),
    ('12 m, a pole every 2 m, closed', 12.0, 2.0, 0.6, KAPPA),
    ('12 m, a pole every 3 m, closed', 12.0, 3.0, 0.6, KAPPA),
    ('20 m, a pole every 2 m, closed', 20.0, 2.0, 0.6, KAPPA),
    ('20 m, a pole every 5 m, closed', 20.0, 5.0, 0.6, KAPPA),
)
CARRY = dict(W=8.0, tau=2.0, wcf=0.6, kappa=KAPPA)          # the layout carried through the round (Part A item 2 says why)


def carried(**kw):
    a = dict(CARRY); a.update(kw)
    return floor(**a)


def part_a():
    log = Log('partA_floor.txt')
    D = series()
    aR, a0 = a_at(U_REL), r40.a_rest()
    log('Part A.  The floor of Paul\'s arrangement with its width free.  FORMULA R1 (round 43\'s Q1 with the width, the pole pitch and the coil sides\' width')
    log('free, and with the track\'s lengths closed on themselves for the pass).  The craft on %.0f m at the release, %.1f g.  %.0f mm of room and %.0f mm of' % (L_CRAFT, aR / G0, CLEAR * 1e3, WALLS * 1e3))
    log('cryostat walls between the windings [ASSUMED].  Tape sized so that the pair can give %.2f times the load, at half of its limit; mass = tape x %.1f' % (RATE, EXTRA))
    log('[ASSUMED, round 37\'s rule].')
    log()
    # ---- a correction to round 43, and what follows from it
    d43 = floor(4.0, 1.0, kappa=None)
    P = d43['P']
    log('0. A CORRECTION TO ROUND 43, AND WHAT IT CHANGES.  Round 43\'s tool took the field energy of a row as the sum of mu0 K^2 / (4 k).  The field of a sheet')
    log('   K cos(k y) is mu0 K / 2 on each side, so its energy is mu0 K^2 / (8 k): half.  The run in time of Part B confirms it (a closed length\'s current')
    log('   dips by the share this formula gives).  For round 43\'s floor at its working currents (4 m, a pole every 1 m):')
    log('      field energy of the track\'s coils          %.2f MJ on each meter (round 43: 1.81 at the tape\'s rating), %.0f TJ around the ring' % (d43['energy'] / 1e6, d43['energy'] * L_RING / 1e12))
    log('      the sled\'s flux in a track coil, over the coil\'s own   %.2f (round 43: 0.34)' % d43['ck'])
    log('   The second line is the one that matters.  A length of the track\'s conductor that is closed on itself keeps its flux, so when the sled\'s magnets')
    log('   arrive over it its current falls by that share of the sled\'s ampere-turns.  Call kappa the current the sled takes off, over the current left.')
    log('   With the gap opened by a little, the sled takes less off, so the current left GROWS while the reach of the pull falls.  The pull on the sled')
    log('   changes as  -(pi / pitch) x pull x (1 - kappa)  for the first wave: with kappa above 1 the pull grows as the gap opens, and the gap holds itself.')
    log('   Round 43 had kappa = 0.34 and wrote that a closed coil does not hold the gap.  With the right energy it is %.2f for equal ampere-turns, and it is' % (d43['ck'] * RATE))
    log('   above 1 as soon as the sled carries a little more of the ampere-turns than the track.  So the floor can be laid out to hold its own gap, with no')
    log('   control, above the orbital velocity as well as below it.  The rest of this part sizes it that way, and keeps the held current beside it.')
    log()
    c = carried()
    ch = carried(kappa=None)
    # ---- item 1: forces
    log('1. THE FORCES ON THE TRACK\'S COIL SIDES.  Kilonewtons on each meter of track; "across": plus is toward the last coil side; "up": toward the sled.')
    F = {}
    for name, dd, cur, sl in (('round 43\'s floor, held, at the release, track alone', d43, None, False), ('round 43\'s floor, held, at the release, with the sled', d43, None, True),
                              ('the carried floor, closed, at the release', c, None, True), ('the carried floor, charged, before the craft arrives', c, c['NI0'], False),
                              ('the carried floor, at rest (the weight)', c, charge_for(c, -a0 / aR, 0.0)[0] - c['kap'] * c['NIt'], True)):
        f = side_forces(dd, cur, sl)
        F[name] = f
        log('   %-54s | %s' % (name, '  '.join('%7.0f across %6.0f up' % (x['fy'] / 1e3, x['fz'] / 1e3) for x in f)))
    hand = MU0 * d43['NIt'] ** 2 / (2 * math.pi)
    log('   The hand figure for round 43\'s floor, two long wires 1 m apart with %.2f MA: %.0f kN/m between neighbours and %.0f kN/m outward on the outer ones.' % (d43['NIt'] / 1e6, hand / 1e3, hand * (1 - 0.5 + 1.0 / 3) / 1e3))
    f43 = F['round 43\'s floor, held, at the release, track alone']
    log('   With the windings\' real width the outer ones are pushed outward with %.0f kN/m and the inner ones with %.0f kN/m, track alone.  Every coil side is' % (abs(f43[0]['fy']) / 1e3, abs(f43[1]['fy']) / 1e3))
    log('   pushed away from the middle of the floor.')
    fb = F['the carried floor, charged, before the craft arrives']
    tie = sum(abs(x['fy']) for x in fb[:len(fb) // 2])
    log('   WHAT CARRIES THEM.  Ties across the floor, cold, from winding to winding.  The largest pull in them is at the middle of the floor while the lengths')
    log('   stand charged with no craft over them: %.0f kN on each meter for the carried floor.  In stainless steel at 200 MPa [ASSUMED] that is a plate %.1f mm' % (tie / 1e3, tie / 200e6 * 1e3))
    log('   thick, %.0f kg on each meter of ring.  The ties take no room between the rows and bring no heat in, PROVIDED the rows sit in one cold box.  What' % (tie / 200e6 * c['W'] * 7900))
    log('   crosses from cold to warm is then only the pull toward the sled, %.0f kN on each meter at the release (Part C sizes those supports).' % (c['q'] / 1e3))
    log()
    # ---- item 2: layouts
    log('2. THE FLOOR LAID OUT AGAIN.  The sled\'s tape A at 20 K, the track\'s tape the casing\'s at 70 K (Part C takes up the track\'s temperature).')
    log('   %-48s | %4s %7s %7s %7s | %5s %5s %6s | %8s %8s %8s | %15s | %8s %7s | %7s' % ('layout', 'rows', 'sled MA', 'trk MA', 'charged', 'sledT', 'trk T', 'at trk', 'sled kg', 'tape kg', 'track kg',
                                                                                        'the gap', '200 to', '3 g mm', 'ring Mt'))
    rows = {}
    for name, W, tau, wcf, kap in LAYOUTS:
        d = floor(W, tau, wcf, kap)
        if d is None:
            log('   %-48s | the windings do not close' % name); continue
        v200 = float(D['v'][-1])
        for v in np.arange(U_REL, V_ZERO, -100.0):
            if room_at(d, float(v)) >= 0.2:
                v200 = float(v); break
        g3 = room_at(d, 15800.0)
        rg = r37.ring_for(M_CASING0 + d['m_track'])
        gap = ('runs in %.0f ms' % (1e3 * d['t_run'])) if d['t_run'] else ('holds, %.1f Hz' % d['f_b'])
        rows[name] = dict({k_: v for k_, v in d.items() if k_ != 'P'}, v200=v200, g3=g3, ring=float(rg['M_ring']), m_ring=float(rg['m_ring']), t200=float(np.interp(v200, D['v'], D['t'])))
        log('   %-48s | %4.0f %7.2f %7.2f %7.2f | %5.1f %5.1f %6.2f | %8.0f %8.0f %8.0f | %15s | %5.1f km/s %6.0f | %7.0f' % (name, d['rows'], d['NIs'] / 1e6, d['NIt'] / 1e6, d['NI0'] / 1e6, d['Bs'], max(d['Bt'], d['B0']), d['at_t'],
                                                                                                               d['m_sled'], d['kg_t'], d['m_track'], gap, v200 / 1e3, g3 * 1e3, rg['M_ring'] / 1e9))
    log('   (MA: working ampere-turns in a coil side at the release, and what a closed length is charged to before the craft arrives; T: the largest field')
    log('   in each winding, and the sled\'s field at the track\'s winding; kg on each meter: the magnets under the craft, the track\'s tape, the track in all;')
    log('   "the gap": the time in which a gap error grows by e, or the sled\'s bounce on a gap that holds itself, at the release; "200 to": the speed up to')
    log('   which the sled can ride at 200 mm; "3 g mm": the room at 3 g; ring: the whole ring with this track on a 12,000 kg/m casing.)')
    log()
    log('   WHAT THE TABLE SAYS.  Closing the lengths costs tape on the ring: a length has to be charged to (1 + kappa) times its working current, and kappa')
    log('   has to be above 1.  Against the held current the carried floor has %.1f times the track\'s tape and %.1f times the sled\'s magnets.  What it buys is a' % (c['kg_t'] / ch['kg_t'], c['m_sled'] / ch['m_sled']))
    log('   gap that holds itself at every speed, and no supply that has to stand the volts of a pass (item 3).  A longer pole pitch buys room: the pull dies')
    log('   out over pitch / pi.  A wider floor lowers the field and raises the tape, about as the root of the width.  A larger kappa makes the gap stiffer and')
    log('   asks more of the sled\'s magnets; the charge on the track hardly moves with it.')
    log('   HOW MUCH MORE THAN THE PLANNED LOAD A CLOSED FLOOR HOLDS.  As the gap opens the pull first grows and then falls: it has a largest value, and a load')
    log('   above that pulls the sled away.  For the first wave the largest pull is (1 + kappa)^2 / (4 kappa) times the working pull.  From the windings:')
    for kk in (1.5, 2.0, 3.0, 4.0):
        dd = floor(CARRY['W'], CARRY['tau'], CARRY['wcf'], kk)
        pm = max(pull_at(dd, x_) for x_ in np.linspace(0.0, 1.5, 600)) / dd['q']
        log('      kappa %.1f: the floor holds %.0f %% more than the planned load; sled magnets %.0f kg/m, track %.0f kg/m at 70 K' % (kk, 100 * (pm - 1), dd['m_sled'], dd['m_track']))
        rows['margin %.1f' % kk] = dict(margin=pm - 1)
    log('   That margin is why kappa %.0f is carried, and why the sled rides at the design\'s kappa and not below it.' % KAPPA)
    cn = '%.0f m, a pole every %.0f m, lengths closed, kappa %.1f' % (CARRY['W'], CARRY['tau'], KAPPA)
    log('   THE LAYOUT CARRIED: %s, coil sides %.1f m wide.  %d rows.  At the release: %.2f MA-turns in a coil side of the sled, %.2f MA-turns' % (cn, c['wc'], c['rows'], c['NIs'] / 1e6, c['NIt'] / 1e6))
    log('   left in the track\'s under the craft, charged to %.2f MA-turns beforehand.  %.1f T in the sled\'s winding, %.1f T in the track\'s.  Magnets %.0f kg/m' % (c['NI0'] / 1e6, c['Bs'], max(c['Bt'], c['B0']), c['m_sled']))
    log('   under the craft; track %.0f kg/m at 70 K.  The gap holds itself with %.1f MN/m for each meter and the sled bounces on it at %.1f Hz; across the' % (c['m_track'], c['stiff'] / 1e6, c['f_b']))
    log('   track the sled is centered with %.1f MN/m.  It is the narrowest floor with a pole every 2 m and four rows.' % (c['side'] / 1e6))
    log()
    # ---- the programme through the launch
    log('   THE CHARGE THROUGH THE LAUNCH (the carried floor).  Each length is charged before the craft reaches it, for the load the craft will have there.')
    log('   %10s %9s %10s | %9s %12s %12s %8s | %12s %10s' % ('speed m/s', 'time min', 'load kN/m', 'room mm', 'charged MA', 'under MA', 'kappa', 'gap MN/m', 'bounce Hz'))
    prog = []
    for v in (0.0, 3000.0, 6000.0, V_ZERO, 8000.0, 10000.0, 12000.0, 15800.0, 20000.0, 25000.0, 27500.0, 30000.0):
        share = a_at(max(v, 1.0)) / aR
        room = room_at(c, v) if v > V_ZERO + 200 else 0.2
        room = min(room, 0.2)
        dg = room - c['clear']
        ni0, kap = charge_for(c, share, dg)
        st = stiffness(c, dg, ni0)
        m_ = c['load_kgm'] + c['m_sled']
        prog.append(dict(v=v, share=share, room=room, ni0=ni0, under=ni0 - c['kap'] * c['NIt'] * shared(c['P'], dg) / shared(c['P']), kap=kap, stiff=st))
        log('   %10.0f %9.1f %10.0f | %9.0f %12.2f %12.2f %8s | %12.2f %10.1f' % (v, float(np.interp(v, D['v'], D['t'])) / 60, m_ * a_at(max(v, 1.0)) / 1e3, room * 1e3, ni0 / 1e6, prog[-1]['under'] / 1e6,
                                                                              ('%.1f' % kap) if abs(kap) < 99 else 'large', st / 1e6, math.sqrt(max(st, 0.0) / m_) / (2 * math.pi)))
    log('   (the room is held at 200 mm while kappa stays at %.1f or more, then brought in; "under": the current left under the craft, minus while the track' % K_MIN)
    log('   pushes.)  The charge never changes its direction: it is the sled\'s magnets that turn the current under the craft around.  So nothing is switched')
    log('   at the orbital velocity, and the gap holds itself there too, with %.2f MN/m.  Below the orbital velocity the sled still slides off across the track' % (prog[3]['stiff'] / 1e6))
    log('   (round 43 Part W: the motors by control, then ladders in the walls).')
    log()
    # ---- item 3: lengths of conductor
    W0 = c['energy0']
    flux = 2 * c['shared'] / (c['rows'] * c['NIt'])                    # Wb through one turn for each meter, from the sled's magnets
    phi0 = 2 * W0 / (c['rows'] * c['NI0'])                             # Wb for each meter linked by one turn when charged
    log('3. THE ROWS AS CONDUCTORS THAT RUN ON, CUT INTO LENGTHS.  Each coil side is a bundle of tapes that runs along the track with no end legs.  A length is')
    log('   fed at one end through a pair of leads that lie together, and its coil sides are joined across the track at its two ends, under the floor.')
    log('   Charged for the release it holds %.2f MJ on each meter of ring, %.0f TJ around the ring.  One turn links %.2f Wb for each meter of its length from' % (W0 / 1e6, W0 * L_RING / 1e12, phi0))
    log('   its own current and %.2f Wb from the craft\'s magnets.' % flux)
    log('   WHAT A PASS ASKS OF A SUPPLY THAT HOLDS THE CURRENT.  While the craft\'s front crosses a length, one turn sees %.0f kV (%.2f Wb/m x 30 km/s), and' % (flux * U_REL / 1e3, flux))
    log('   the same the other way at the tail.  For a row that is %.0f GW in and out.  So a length is CLOSED on itself for the pass, through a switch at its' % (flux * U_REL * ch['NIt'] / 1e9))
    log('   feed point, and then there are no volts at the leads.')
    log('   HOW LONG A LENGTH CAN BE.  It has to be SHORT beside the craft.  A closed length shares one current along itself, so a length that the craft only')
    log('   partly covers pulls too hard on the part that is over it.  The pull then swings as the craft\'s ends cross from length to length, by about')
    log('   kappa x length / (4 x 240 m) of the load at the most:')
    for Lc in (10.0, 25.0, 50.0, 100.0, 240.0):
        E = W0 * Lc
        log('      %5.0f m: holds %6.1f MJ; the craft\'s front crosses it in %5.2f ms; the pull swings by up to %4.1f %% at %5.0f Hz; to charge it in 20 minutes takes' % (
            Lc, E / 1e6, Lc / U_REL * 1e3, 100 * c['kap'] * Lc / (4 * ZONE), U_REL / Lc))
        log('               %.1f kW and %.2f V for each turn.' % (E / 1200.0 / 1e3, phi0 * Lc / 1200.0))
    log('   A swing at hundreds of hertz does not move the gap (the craft\'s mass does not follow it), and the sled\'s frame has to take it.  So: lengths of')
    log('   about 25 m, each with a switch and a small supply: %.1f million lengths around the ring.  A supply has 26 minutes or more between passes.' % (L_RING / 25.0 / 1e6))
    log('   WHAT THE SLED\'S MAGNETS SEE AT A FEED POINT.  The conductors run on, so two lengths with the same current look like one.  Under the craft their')
    log('   currents are the same.  At the craft\'s two ends a length that is partly covered carries more than its neighbour under the craft, by up to kappa')
    log('   times the working current, and the sled\'s end magnets see that step of the track\'s field (up to %.2f T) as they cross it.  It is a step in a' % (c['at_s'] * c['kap']))
    log('   steady field that moves with the craft\'s end, not a pulse at each feed point.')
    jsave(dict(rows=rows, carried={k_: v for k_, v in c.items() if k_ != 'P'}, held={k_: v for k_, v in ch.items() if k_ != 'P'}, forces=F, prog=prog, flux=flux, phi0=phi0, W0=W0, tie=tie,
               d43=dict(energy=d43['energy'], ck=d43['ck'])), 'partA.json')
    log.close()


# ----------------------------------------------------------------------------------------------------------------------
# PART B: the heat left in the track's tape when the craft passes.  The winding's cross-section, run in time (R2, R3)
# ----------------------------------------------------------------------------------------------------------------------
W_TAPE = 0.012           # m
T_TAPE = r37.TAPE_T      # m, one tape's thickness (the repository's figure)
BUNDLE_FILL = 0.8        # tapes fill this share of a bundle's height [ASSUMED]
BUNDLE_H = 0.010         # m, a bundle of tapes stacked face to face [ASSUMED]
CELL = 0.016             # m, the room one bundle takes in the winding, each way [ASSUMED]
N_POWER = 25.0           # the tape's voltage rises as (current / critical current) to this power [ASSUMED, a usual figure]
E_CRIT = 1e-4            # V/m, the voltage at the critical current (the usual 1 microvolt for a centimeter)
CU_T = 20e-6             # m of copper on a tape, both faces together [ASSUMED for the repository's 80 um tape; makers' usual tape has 40 um on 95 um]
CU_MASS_SHARE = 0.25     # copper's share of a tape's mass [ASSUMED: its share of the thickness]
CU_RHO = {20.0: 0.32e-9, 50.0: 0.86e-9, 77.0: 2.27e-9}                                  # ohm m, copper of RRR 50 [looked up, UNVERIFIED: see lookup_sc.md S12]
CP_CU = {20.0: 7.51, 30.0: 26.5, 50.0: 96.3, 70.0: 172.8, 77.0: 195.9, 90.0: 232.5}       # J/kg/K, copper [looked up: NIST fit, S10]
CP_HAST = {20.0: 12.1, 30.0: 30.5, 40.0: 58.7, 50.0: 95.7, 60.0: 136.9, 80.0: 215.3, 100.0: 275.5}   # J/kg/K, stainless steel standing in for Hastelloy [S11]; 20 K carried down from 30 and 40 K [ASSUMED]
BRUN = os.path.join(LOGS, 'brun')
os.makedirs(BRUN, exist_ok=True)


def rho_cu(T):
    """Copper's resistivity (ohm m) at T, for the tape's copper [looked up: see CU_RHO]."""
    Ts = sorted(CU_RHO)
    return float(np.exp(np.interp(T, Ts, [math.log(CU_RHO[t]) for t in Ts])))


def cp_tape(T):
    """Heat capacity of a tape (J/kg/K) at T: its copper and its Hastelloy by mass [looked up: see CP_CU, CP_HAST]."""
    def at(tab):
        Ts = sorted(tab)
        return float(np.exp(np.interp(math.log(T), [math.log(x) for x in Ts], [math.log(tab[x]) for x in Ts])))
    return CU_MASS_SHARE * at(CP_CU) + (1 - CU_MASS_SHARE) * at(CP_HAST)


def warm_to(T0, q):
    """The temperature a tape reaches from T0 when it takes q (J/kg), all of it staying in the tape."""
    T, left = T0, q
    while left > 0 and T < 300.0:
        c = cp_tape(T)
        dT = min(1.0, left / c)
        left -= c * dT; T += dT
        if dT < 1.0:
            break
    return T


class Section:
    """One coil side of the track's winding as bundles of tape, and the same coil side repeated every pole pitch with
    the current's sign turned (R2).  Each bundle is cut into elements across the tape's width and into layers; the
    tapes of one layer of one bundle are one block and carry one current in all.
    lay 'flat': the tapes' faces lie along the floor.  'field': each bundle is turned so that its tapes' faces lie
    along the first wave of the sled's field at that place."""

    def __init__(self, d, T, lay='flat', n_w=4, n_h=1, w_tape=W_TAPE, free=False, bundle_h=BUNDLE_H, phi=None):
        self.d, self.T, self.lay = d, T, lay
        tau, wc = d['tau'], d['wc']
        self.tau = 1e6 if free else tau
        k1 = math.pi / tau
        n_b = max(1, int(bundle_h * BUNDLE_FILL / T_TAPE))                 # tapes in a bundle
        scale_w = W_TAPE / w_tape                                           # narrower tapes: more of them for the same current
        nt = d['nt'] * scale_w
        cell_y = CELL * w_tape / W_TAPE if w_tape < W_TAPE else CELL
        ny = max(1, int(wc / cell_y))
        rows = max(1, int(math.ceil(nt / (ny * n_b))))
        n_bund = int(math.ceil(nt / n_b))
        ys, zs = [], []
        per_row = int(math.ceil(n_bund / rows))
        for r_ in range(rows):
            m = per_row if r_ < rows - 1 else n_bund - per_row * (rows - 1)
            ys += list((np.arange(m) + 0.5) / m * wc - wc / 2)
            zs += [-(r_ + 0.5) * CELL] * m
        self.yb, self.zb = np.array(ys), np.array(zs)
        self.nb_tapes = nt / len(ys)                                        # tapes in each bundle (evened out)
        self.phi = (np.zeros(len(ys)) if lay == 'flat' else k1 * self.yb) if phi is None else np.asarray(phi, dtype=float)
        self.depth = rows * CELL
        self.w_tape, self.n_w, self.n_h = w_tape, n_w, n_h
        # the elements
        u = ((np.arange(n_w) + 0.5) / n_w - 0.5) * w_tape                   # across the tape's width
        h = ((np.arange(n_h) + 0.5) / n_h - 0.5) * bundle_h                 # through the stack
        U, H = np.meshgrid(u, h)
        U, H = U.ravel(), H.ravel()
        c, s = np.cos(self.phi)[:, None], np.sin(self.phi)[:, None]
        self.y = (self.yb[:, None] + U[None, :] * c - H[None, :] * s).ravel()
        self.z = (self.zb[:, None] + U[None, :] * s + H[None, :] * c).ravel()
        self.N = self.y.size
        blk = (np.arange(len(ys))[:, None] * n_h + (np.arange(n_w * n_h) // n_w)[None, :]).ravel()
        self.blk = blk
        self.NB = len(ys) * n_h
        self.C = np.zeros((self.N, self.NB)); self.C[np.arange(self.N), blk] = 1.0
        self.tapes_el = self.nb_tapes / n_h / n_w                           # tapes' worth of conductor in one element
        self.tapes_blk = self.nb_tapes / n_h
        self.cu_area = self.tapes_el * w_tape * CU_T                        # m2 of copper in an element
        ea, eb = w_tape / n_w, bundle_h / n_h
        # each element is as wide as a share of the tape and as tall as its share of the stack; its inductances are means
        # over points spread along its taller side, so that neighbours are not taken as points (R2)
        ns = max(1, int(round(eb / ea))) if eb > ea else 1
        nw_ = max(1, int(round(ea / eb))) if ea > eb else 1
        su = ((np.arange(nw_) + 0.5) / nw_ - 0.5) * ea
        sh = ((np.arange(ns) + 0.5) / ns - 0.5) * eb
        ce, se = np.repeat(np.cos(self.phi), n_w * n_h), np.repeat(np.sin(self.phi), n_w * n_h)
        pts = [(self.y + a_ * ce - b_ * se) + 1j * (self.z + a_ * se + b_ * ce) for a_ in su for b_ in sh]
        rg = 0.2235 * (ea / nw_ + eb / ns)
        M = np.zeros((self.N, self.N))
        for pa in range(len(pts)):
            for pb in range(len(pts)):
                dz = pts[pa][:, None] - pts[pb][None, :]
                if pa == pb:
                    np.fill_diagonal(dz, rg)
                M += -MU0 / (2 * math.pi) * np.log(np.abs(np.tan(math.pi * dz / (2 * self.tau))))
        self.M = M / len(pts) ** 2                                                               # Wb/m for an ampere, with the neighbours' images
        # the sled's field as a vector potential, for the sled's full current at the room `clear`
        self.n_, self.k_ = r42.k_waves(tau, 59)
        self.Ks = r42.sheet_amp(d['NIs'], tau, wc, self.n_, self.k_) * (1 - np.exp(-self.k_ * d['ds'])) / (self.k_ * d['ds'])

    def a_sled(self, y, z, room=None):
        """The sled's vector potential (Wb/m) at places of the section; the sled's winding face is g above z = 0."""
        g = self.d['g'] + ((room - self.d['clear']) if room is not None else 0.0)
        return np.sum(MU0 * self.Ks[None, :] / (2 * self.k_[None, :]) * np.cos(self.k_[None, :] * y[:, None]) * np.exp(-self.k_[None, :] * (g - z[:, None])), axis=1)

    def b_at(self, y, z, I_el, room=None, sled=True):
        """The field (T) at places, from the elements' currents and from the sled: across the track and toward the sled."""
        e = 5e-4

        def A(yy, zz):
            dzt = (yy + 1j * zz)[:, None] - (self.y + 1j * self.z)[None, :]
            a = -MU0 / (2 * math.pi) * np.log(np.abs(np.tan(math.pi * dzt / (2 * self.tau)))) @ I_el
            return a + (self.a_sled(yy, zz, room) if sled else 0.0)
        return (A(y, z + e) - A(y, z - e)) / (2 * e), -(A(y + e, z) - A(y - e, z)) / (2 * e)


def run_pass(S, tape, I_turn, v, room, closed=True, sc=True, cu=True, passes=2, ramp_t=None, quiet=True, ext=None, uniform=None):
    """The craft's front and tail pass over the section `passes` times (SIM, R3).  I_turn: the current of one tape
    before the craft arrives (A).  Returns for each pass the heat in the copper and in the superconductor (J for each
    meter of track, for this one coil side), the largest heat in one bundle (J/kg) and the current's dip.
    ext: in place of the sled, a field across the tapes that swings with this amplitude (T) for one cycle (the check
    against the formulas)."""
    N, NB = S.N, S.NB
    T = S.T
    G = (S.cu_area / rho_cu(T)) * np.ones(N) if cu else np.zeros(N)                # S m: copper's conductance for a meter
    # the critical current of each element, at the field where it lies (the track's own and the sled's)
    I0 = np.full(N, I_turn * S.tapes_el)
    if uniform is not None:
        Ic = np.full(N, uniform * S.tapes_el)
    else:
        by, bz = S.b_at(S.yb, S.zb, I0, room)
        Bb = np.sqrt(by * by + bz * bz)
        Ic = np.repeat(np.array([tape(max(b, 0.3)) for b in Bb]), S.n_w * S.n_h) * S.tapes_el * (S.w_tape / W_TAPE)
    nvec = np.full(NB, I_turn * S.tapes_blk)                                        # each block's share of the turn current, for i_t = 1
    a_full = S.a_sled(S.y, S.z, room) if ext is None else None
    g_eff = S.d['g'] + (room - S.d['clear'])
    t_ramp = (16.0 * g_eff / v) if ramp_t is None else ramp_t
    t_dwell = ZONE / v

    def shape(t):
        """The share of the sled's field that is there at the time t after the front's start."""
        if ext is not None:
            return math.sin(2 * math.pi * t / ext[1])
        def rise(tt):
            x = (tt / t_ramp - 0.5) * 16.0
            return 0.5 * (1 + x / math.sqrt(x * x + 1.0))
        r0, r1 = rise(0.0), rise(t_ramp)
        if t <= t_ramp:
            return (rise(t) - r0) / (r1 - r0)
        if t <= t_dwell:
            return 1.0
        if t <= t_dwell + t_ramp:
            return 1.0 - (rise(t - t_dwell) - r0) / (r1 - r0)
        return 0.0

    def a_ext(t):
        if ext is not None:
            return -ext[0] * shape(t) * S.y
        return a_full * shape(t)

    # the times of one pass
    if ext is not None:
        ts = list(np.linspace(0.0, ext[1] * ext[2], int(160 * ext[2]) + 1)[1:])
        t_pass = ext[1] * ext[2]
    else:
        ts, t = [], 0.0
        for seg0, seg1 in ((0.0, t_dwell), (t_dwell, t_dwell + max(t_dwell, 5 * t_ramp))):
            n1 = 24
            ts += list(seg0 + (np.arange(n1) + 1.0) / n1 * t_ramp)
            t, dt = seg0 + t_ramp, t_ramp / n1
            while t < seg1 - 1e-12:
                dt = min(dt * 1.35, seg1 - t)
                t += dt; ts.append(t)
        t_pass = ts[-1]
    s = I0.copy()                                   # the superconductor's current in each element
    i_t = 1.0
    out = []
    A_prev = a_ext(0.0)

    bad = 0

    def law(s_):
        if not sc:
            return s_ * 1e3, np.full(N, 1e3)              # copper alone: the superconductor taken out
        x = np.abs(s_) / Ic
        E = E_CRIT * np.sign(s_) * x ** N_POWER
        dE = E_CRIT * N_POWER * x ** (N_POWER - 1) / Ic
        return E, dE

    L_ref = MU0 / (2 * math.pi)
    I_ref = float(np.median(Ic))
    LI = L_ref * I_ref
    nb_ref = float(nvec.mean())
    Mr = S.M / L_ref
    Jm = np.zeros((N + NB + 1, N + NB + 1))
    Jm[:N, N:N + NB] = -S.C
    Jm[N:N + NB, -1] = -nvec / I_ref
    if closed:
        Jm[-1, N:N + NB] = nvec / nb_ref
    else:
        Jm[-1, -1] = 1.0
    for p in range(passes):
        q_cu = q_sc = 0.0
        q_b = np.zeros(len(S.yb))
        dip = 1.0
        t_old = 0.0
        for tn in ts:
            dt = tn - t_old
            A_new = a_ext(tn)
            dA = (A_new - A_prev) / dt
            E_old, _ = law(s)
            It_old = s + G * E_old
            U = np.zeros(NB)
            s_new, it_new = s.copy(), i_t
            dA_ = A_new - A_prev
            for it in range(80):
                E, dE = law(s_new)
                Dm = 1.0 + G * dE
                It = s_new + G * E
                # every line in units of its own size: flux in L_ref x I_ref, current in I_ref, the blocks' volts in L_ref x I_ref / dt
                F1 = (S.M @ (It - It_old) + dA_ + (E - S.C @ U) * dt) / LI
                F2 = (S.C.T @ It - nvec * it_new) / I_ref
                F3 = (nvec @ U) * dt / (LI * nb_ref) if closed else it_new - 1.0
                res = max(float(np.abs(F1).max()), float(np.abs(F2).max()), abs(F3))
                if res < 1e-9:
                    break
                Jm[:N, :N] = Mr * Dm[None, :]
                Jm[np.arange(N), np.arange(N)] += dE * dt / L_ref
                Jm[N:N + NB, :N] = S.C.T * Dm[None, :]
                step = np.linalg.solve(Jm, -np.concatenate([F1, F2, [F3]]))
                ds_ = step[:N] * I_ref
                lim = float(np.max(np.abs(ds_) / Ic))
                al = min(1.0, 0.25 / lim) if lim > 0 else 1.0
                s_new = s_new + al * ds_; U = U + al * step[N:N + NB] * LI / dt; it_new = it_new + al * step[-1]
            else:
                bad += 1
            E, _ = law(s_new)
            pc = G * E * E * dt; ps = s_new * E * dt
            q_cu += float(pc.sum()); q_sc += float(ps.sum())
            q_b += (pc + ps).reshape(len(S.yb), -1).sum(axis=1)
            s, i_t, A_prev, t_old = s_new, it_new, A_new, tn
            dip = min(dip, i_t)
        kg_b = S.nb_tapes * TAPE_G * (S.w_tape / W_TAPE)
        out.append(dict(q_cu=q_cu, q_sc=q_sc, q=q_cu + q_sc, q_kg_max=float(q_b.max() / kg_b), q_kg_mean=float(q_b.sum() / (kg_b * len(S.yb))), dip=float(dip), i_end=float(i_t), bad=bad, steps=len(ts)))
        A_prev = a_ext(0.0)
        if not quiet:
            print('   pass %d: copper %.3g J/m, superconductor %.3g J/m, dip %.3f' % (p + 1, q_cu, q_sc, dip), flush=True)
    return out


def copper_alone(S, room, t_ramp, t_end, n=400):
    """The same section with the superconductor taken out: the sled's field comes on in t_ramp and the copper's currents
    die away.  Returns the copper's heat (J for each meter, this coil side) and the energy of the currents that would
    keep the field out of every tape altogether (the most a sudden front can leave).  The check of the run (R3)."""
    N, NB = S.N, S.NB
    G = np.full(N, S.cu_area / rho_cu(S.T))
    a = S.a_sled(S.y, S.z, room)
    K = np.zeros((N + NB, N + NB)); K[:N, :N] = S.M; K[:N, N:] = -S.C; K[N:, :N] = S.C.T
    I0 = np.linalg.solve(K, np.concatenate([-a, np.zeros(NB)]))[:N]
    W = 0.5 * float(I0 @ S.M @ I0)
    ts = np.concatenate([np.linspace(0, t_ramp, 21)[1:], t_ramp + np.geomspace(t_ramp / 20, t_end, n)])
    E = np.zeros(N); q = 0.0; t_old = 0.0; s_old = 0.0
    for tn in ts:
        dt = tn - t_old
        s_new = min(1.0, tn / t_ramp)
        A = np.zeros((N + NB, N + NB))
        A[:N, :N] = S.M * (G / dt)[None, :]; A[np.arange(N), np.arange(N)] += 1.0
        A[:N, N:] = -S.C; A[N:, :N] = S.C.T * G[None, :]
        rhs = np.concatenate([S.M @ (G * E) / dt - a * (s_new - s_old) / dt, np.zeros(NB)])
        E = np.linalg.solve(A, rhs)[:N]
        q += float((G * E * E).sum()) * dt
        t_old, s_old = tn, s_new
    return q, W


MISALIGN = math.radians(3.0)      # how well a bundle can be laid along the field's change [ASSUMED]
STACK_X = (0.05, 0.08, 0.12, 0.24, 0.48, 1.0, 2.0)        # the swing over the stack's penetration field
STACK_F = (8.9, 8.9, 8.7, 7.1, 4.9, 2.5, 1.5)             # a bundle 12 mm by 10 mm by itself over the slab formula (SIM, part B's check; the last two ASSUMED)


def slab_loss(Ba, Bp):
    """Heat for each cubic meter and each cycle of a slab of half width a in a field along its faces that swings by Ba
    each way; Bp = mu0 Jc a (Grilli et al. 2014, Eq. 35, in tesla)."""
    return 2 * Ba ** 3 / (3 * MU0 * Bp) if Ba < Bp else Bp / (3 * MU0) * (6 * Ba - 4 * Bp)


def state_of(d, v, room, share):
    """The current of one tape before the craft arrives and under it, for this share of the design load."""
    dg = room - d['clear']
    if d['closed']:
        ni0 = charge_for(d, share, dg)[0]
        under = ni0 - d['kap'] * d['NIt'] * shared(d['P'], dg) / shared(d['P'])
    else:
        ni0 = under = share * d['NIt'] * d['P'].pull() / d['P'].pull(dg)
    return ni0 / d['nt'], under / d['nt']


def lay_angles(S, lay, I_before, I_under, room):
    """The angle of each bundle's tapes to the floor.  'flat': none.  'field': along the first wave of the sled's field.
    'net': along the change of the whole field at the bundle as the craft arrives (the sled's field coming on and
    the winding's own current falling)."""
    if lay == 'flat':
        return np.zeros(len(S.yb))
    if lay == 'field':
        return math.pi / S.d['tau'] * S.yb
    one = np.full(S.N, S.tapes_el)
    by0, bz0 = S.b_at(S.yb, S.zb, one * I_before, room, sled=False)
    by1, bz1 = S.b_at(S.yb, S.zb, one * I_under, room, sled=True)
    return np.arctan2(bz1 - bz0, by1 - by0)


def sc_loss(d, track, lay, v, room, share, wmm=12):
    """The superconductor's heat for one pass (J for each meter of track, one coil side), by the slab formula on the
    field's change at each bundle, times what a bundle by itself loses over a slab (FORMULA R3 on the model's field)."""
    T = 70.0 if track == 'casing 70 K' else float(track.split()[1])
    tape = tape_for(track)
    I_b, I_u = state_of(d, v, room, share)
    I_b, I_u = I_b * wmm / 12.0, I_u * wmm / 12.0            # a narrower tape carries its share of a 12 mm tape's current
    S0 = Section(d, T, 'flat', n_w=2, n_h=1, w_tape=wmm * 1e-3)
    phi = lay_angles(S0, lay, I_b, I_u, room)
    one = np.full(S0.N, S0.tapes_el)
    by0, bz0 = S0.b_at(S0.yb, S0.zb, one * I_b, room, sled=False)
    by1, bz1 = S0.b_at(S0.yb, S0.zb, one * I_u, room, sled=True)
    dby, dbz = by1 - by0, bz1 - bz0
    perp = np.abs(-dby * np.sin(phi) + dbz * np.cos(phi))
    if lay != 'flat':
        perp = np.sqrt(perp ** 2 + (np.hypot(dby, dbz) * math.sin(MISALIGN)) ** 2)
    Ba = perp / 2.0
    Bmax = np.maximum(np.hypot(by0, bz0), np.hypot(by1, bz1))
    w = wmm * 1e-3
    Ic = np.array([tape(max(b, 0.3)) for b in Bmax]) * w / W_TAPE
    Bp = MU0 * Ic / (w * T_TAPE / BUNDLE_FILL) * w / 2
    vol = w * S0.nb_tapes * T_TAPE / BUNDLE_FILL
    q = np.array([slab_loss(a_, p_) * float(np.interp(a_ / p_, STACK_X, STACK_F)) for a_, p_ in zip(Ba, Bp)]) * vol
    kg_b = S0.nb_tapes * TAPE_G * w / W_TAPE
    i_frac = max(I_b, abs(I_u)) / Ic
    over = bool(np.any(Ba > Bp * (1 - np.minimum(i_frac, 0.99))))
    return dict(q=float(q.sum()), q_kg_max=float((q / kg_b).max()), q_kg_mean=float(q.sum() / (kg_b * len(q))), Ba_max=float(Ba.max()), Ba_rms=float(np.sqrt(np.mean(Ba ** 2))), Bp_min=float(Bp.min()),
                i_max=float(np.max(i_frac)), over=over, bundles=len(q), I_before=I_b, I_under=I_u, dB=float(np.hypot(dby, dbz).max()), phi=phi)


def b_case(key):
    """One kept run in time for Part B (the copper's heat, and the check of the current's dip).  key: (track's tape, lay,
    speed m/s, room m, share of the release load (minus: the track pushes), tape width mm, kappa (None: held))."""
    track, lay, v, room, share, wmm, kappa = key
    name = 'b_%s_%s_v%05d_r%03d_s%+04d_w%02d_k%s.json' % (track.replace(' ', ''), lay, v, round(room * 1e3), round(share * 100), wmm, 'held' if kappa is None else '%02d' % round(kappa * 10))
    p = os.path.join(BRUN, name)
    if os.path.exists(p):
        return json.load(open(p))
    d = carried(track=track, kappa=kappa)
    T = 70.0 if track == 'casing 70 K' else float(track.split()[1])
    I_b, I_u = state_of(d, v, room, share)
    S = Section(d, T, 'flat', n_w=4 if wmm == 12 else 3, n_h=1, w_tape=wmm * 1e-3)
    if lay != 'flat':
        S = Section(d, T, 'flat', n_w=4 if wmm == 12 else 3, n_h=1, w_tape=wmm * 1e-3, phi=lay_angles(S, lay, I_b, I_u, room))
    t0 = time.time()
    r = run_pass(S, tape_for(track), I_b, v, room, closed=kappa is not None)
    o = dict(key=list(key), passes=r, rows=d['rows'], nt=d['nt'], kg_t=d['kg_t'], N=S.N, bundles=len(S.yb), depth=S.depth, wall=time.time() - t0, I_before=I_b, I_under=I_u, T=T)
    json.dump(o, open(p, 'w'))
    return o


def b_states():
    """The states of the launch at which a pass is worked out: speed, the room the sled rides at (200 mm while the
    floor allows it, then closer), and the share of the release load (minus below the orbital velocity)."""
    c = carried()
    aR = a_at(U_REL)
    out = []
    for v in (1000.0, 4000.0, 8000.0, 12000.0, 15800.0, 20000.0, 25000.0, 27500.0, 30000.0):
        room = min(0.2, room_at(c, v)) if v > V_ZERO + 200 else 0.2
        out.append((v, round(room, 3), round(a_at(v) / aR, 3)))
    return out


B_TRACKS = ('casing 70 K', 'A 50', 'A 30', 'A 20')


def b_cases():
    st = b_states()
    rel = st[-1]
    cases = []
    for track in B_TRACKS:
        for lay in ('flat', 'net'):
            cases.append((track, lay, rel[0], rel[1], rel[2], 12, KAPPA))
    for track in ('A 30',):
        for v, room, share in st[:-1:2]:
            cases.append((track, 'flat', v, room, share, 12, KAPPA))
        cases.append((track, 'flat', rel[0], rel[1], rel[2], 12, None))
    return cases


def part_brun():
    from multiprocessing import Pool
    cases = b_cases()
    t0 = time.time()
    with Pool(2) as pool:
        for i, o in enumerate(pool.imap(b_case, cases)):
            r = o['passes'][-1]
            print('   %2d of %d  %s  %.0f s  pass 2: copper %.3g, superconductor %.3g J/m, dip %.3f, bad %d' % (i + 1, len(cases), o['key'], o['wall'], r['q_cu'], r['q_sc'], r['dip'], r['bad']), flush=True)
    print('BRUN %.0f min' % ((time.time() - t0) / 60), flush=True)


def part_b():
    log = Log('partB_tape_heat.txt')
    c = carried()
    st = b_states()
    rel = st[-1]
    log('Part B.  The heat left in the track\'s tape when the craft passes.  The carried floor (8 m, a pole every 2 m, lengths closed, kappa %.1f).' % KAPPA)
    log('The winding of one coil side is taken as bundles of tape: 12 mm wide, %.0f mm high (%d tapes face to face), each in a cell of %.0f mm, the bundles' % (BUNDLE_H * 1e3, int(BUNDLE_H * BUNDLE_FILL / T_TAPE), CELL * 1e3))
    log('joined in series [ASSUMED layout].  Two things are worked out.  SIM (R2, R3): the cross-section of the winding run in time as the craft\'s front and')
    log('tail pass, each tape\'s superconductor with its copper beside it (%.0f um), the bundles\' currents tied to the length\'s one current, the length closed.' % (CU_T * 1e6))
    log('That gives the copper\'s heat and the current\'s dip.  FORMULA (R3, looked up): the superconductor\'s own heat, by the slab formula on the change of')
    log('the field across each bundle\'s tapes, times what one bundle by itself loses over a slab (SIM).  The run in time cannot give that part: the field')
    log('enters a bundle by a fraction of a millimeter, which its elements do not resolve.')
    log()
    log('1. CHECKS (SIM against FORMULA).')
    dchk = dict(tau=1.0, wc=0.012, nt=1.0, NIs=1.0, ds=0.01, g=0.1, clear=0.06)
    S1 = Section(dchk, 70.0, 'flat', n_w=80, n_h=1, free=True, bundle_h=T_TAPE)
    Ic1 = 300.0
    for Ba, per in ((0.02, 20.0), (0.1, 20.0), (0.1, 0.02)):
        r = run_pass(S1, None, 1e-3, 1.0, 0.06, closed=False, cu=False, passes=2, ext=(Ba, per, 1.0), uniform=Ic1)
        x = Ba / MU0 / (Ic1 / (math.pi * 0.012))
        f = 0.012 * Ic1 * Ba * ((2 / x) * math.log(math.cosh(x)) - math.tanh(x))
        log('   one tape by itself, %.0f A, a field across it swinging by %.2f T in %.2f s: the run %.4g J/m a cycle; Brandt and Indenbom\'s strip %.4g J/m (%.2f)' % (Ic1, Ba, per, r[-1]['q_sc'], f, r[-1]['q_sc'] / f))
    log('   (the last is a fast swing: the tape\'s voltage law, power %.0f, lets it carry more than its critical current, and the heat is higher for it.)' % N_POWER)
    nb = int(BUNDLE_H * BUNDLE_FILL / T_TAPE)
    dchk = dict(tau=1.0, wc=0.016, nt=float(nb), NIs=1.0, ds=0.01, g=0.1, clear=0.06)
    S2 = Section(dchk, 70.0, 'flat', n_w=24, n_h=6, free=True)
    for Ic2, Ba in ((200.0, 0.15), (200.0, 0.3), (200.0, 0.6), (600.0, 0.3)):
        r = run_pass(S2, None, 1e-3, 1.0, 0.06, closed=False, cu=False, passes=2, ext=(Ba, 20.0, 1.0), uniform=Ic2)
        Bp = MU0 * Ic2 / (0.012 * T_TAPE / BUNDLE_FILL) * 0.006
        f = slab_loss(Ba, Bp) * 0.012 * nb * T_TAPE / BUNDLE_FILL
        log('   one bundle by itself, %.0f A a tape, swing %.2f T (it would be full at %.2f T): the run %.3g J/m a cycle; the slab formula %.3g J/m (%.1f times)' % (Ic2, Ba, Bp, r[-1]['q_sc'], f, r[-1]['q_sc'] / f))
    log('   A bundle that is about as high as it is wide loses 5 to 9 times what an endless slab does, because the field crowds in at its corners.  The')
    log('   table of those ratios is what the formula below is multiplied by.')
    for track in ('A 30', 'casing 70 K'):
        T = 70.0 if track == 'casing 70 K' else 30.0
        S3 = Section(carried(track=track), T, 'flat')
        q, W = copper_alone(S3, 0.1, 1e-7, 0.05)
        log('   the winding at %.0f K with its superconductor taken out, a sudden front: the copper\'s heat %.4g J/m; the energy of the currents that keep the field' % (T, q))
        log('      out of every tape %.4g J/m (%.3f).' % (W, q / W))
    log()
    # ---- item 1 and 2: the loss for a pass
    log('2. ONE PASS AT THE RELEASE (room %.0f mm), for each coil side and for the %d coil sides of a meter of ring.  "flat": the tapes\' faces along the floor.' % (rel[1] * 1e3, c['rows']))
    log('   "net": each bundle turned so that its faces lie along the change of the field there, to %.0f degrees [ASSUMED].' % math.degrees(MISALIGN))
    log('   %-12s %-5s | %7s %8s %9s | %9s %8s %9s | %12s %12s | %11s %9s' % ('track', 'lay', 'tapes', 'A before', 'A under', 'change T', 'across T', 'full at T', 'supercond.', 'copper', 'J/m of ring', 'warms K'))
    res = {}
    for track in B_TRACKS:
        d = carried(track=track)
        T = 70.0 if track == 'casing 70 K' else float(track.split()[1])
        for lay in ('flat', 'field', 'net'):
            s = sc_loss(d, track, lay, *rel)
            p = os.path.join(BRUN, 'b_%s_%s_v%05d_r%03d_s%+04d_w%02d_k%02d.json' % (track.replace(' ', ''), lay, rel[0], round(rel[1] * 1e3), round(rel[2] * 100), 12, round(KAPPA * 10)))
            cu = json.load(open(p))['passes'][-1] if os.path.exists(p) else None
            q_ring = (s['q'] + (cu['q_cu'] if cu else 0.0)) * d['rows']
            warm = warm_to(T, s['q_kg_max']) - T
            res['%s|%s' % (track, lay)] = dict(sc=s['q'], cu=(cu['q_cu'] if cu else None), dip=(cu['dip'] if cu else None), ring=q_ring, warm=warm, q_kg_max=s['q_kg_max'], Ba=s['Ba_max'], Bp=s['Bp_min'], over=s['over'], nt=d['nt'])
            log('   %-12s %-5s | %7.0f %8.0f %9.0f | %9.2f %8.3f %9.2f | %8.1f J/m %12s | %11.1f %9.3f%s' % (track, lay, d['nt'], s['I_before'], s['I_under'], s['dB'], 2 * s['Ba_max'], s['Bp_min'], s['q'],
                                                                                           ('%.2g J/m' % cu['q_cu']) if cu else 'not run', q_ring, warm, '  (past the threshold: see item 3)' if s['over'] else ''))
    log('   (tapes in a coil side; the current of one tape before the craft arrives and under it; the largest change of the field at a bundle, the largest')
    log('   part of it across the tapes, and the field at which the weakest bundle would be full; the superconductor\'s heat by the formula; the copper\'s by')
    log('   the run; both for a meter of ring; how far the hottest bundle warms if the heat stays in it.)')
    k0 = 'casing 70 K|flat'
    log('   Round 43\'s figure was 65 kJ on each meter for a pass, for single tapes with the whole field across them.  For the winding as bundles it is %.2f kJ' % (res[k0]['ring'] / 1e3))
    log('   at 70 K with the tapes flat and %.3f kJ at 30 K.  Three things make the difference.  Tapes stacked face to face screen each other: the field' % (res['A 30|flat']['ring'] / 1e3))
    log('   gets into a bundle only from its edges, and a colder tape, which carries more, keeps it out better.  A closed length cancels most of the change')
    log('   itself: its own current falls as the sled\'s field arrives, so the field in the winding changes far less than the sled\'s field alone.  And while')
    log('   the superconductor is not full it carries the screening current, so the copper beside it carries next to none.')
    log('   Laying the tapes along the sled\'s field ("field") is WORSE than flat: it turns them across the winding\'s own field, which changes as the')
    log('   current dips.  What counts is the change of the whole field, and "net" follows that.')
    log()
    # ---- the launch and the day
    log('3. A LAUNCH AND A DAY.  The sled rides at 200 mm while the floor allows it.  One pass at each state of the launch, tapes flat:')
    log('   %10s %8s %8s | %s' % ('speed m/s', 'room mm', 'load', ' '.join('%14s' % t_ for t_ in B_TRACKS)))
    per_state = {t_: [] for t_ in B_TRACKS}
    for v, room, share in st:
        row = []
        for track in B_TRACKS:
            d = carried(track=track)
            s = sc_loss(d, track, 'flat', v, room, share)
            per_state[track].append(s['q'] * d['rows'])
            row.append('%10.1f J/m%s' % (s['q'] * d['rows'], '*' if s['over'] else ' '))
        log('   %10.0f %8.0f %8.2f | %s' % (v, room * 1e3, share, ' '.join(row)))
    log('   (* the swing passes the threshold above which a tape that carries a steady current also shows a resistance (Jiang et al. 2018); the heat of that')
    log('   is not in the figure.)  The speed does not enter: the superconductor\'s heat is for each swing, however fast.')
    lau = {}
    D = series()
    vv = np.array([s_[0] for s_ in st])
    for track in B_TRACKS:
        d = carried(track=track)
        T = 70.0 if track == 'casing 70 K' else float(track.split()[1])
        q_x = np.interp(D['v'], vv, np.array(per_state[track]))
        per_launch = float(trapz(q_x, D['x'])) / L_RING
        lau[track] = dict(launch=per_launch, day=7 * per_launch, W_m=7 * per_launch / 86400.0, kg_t=d['kg_t'])
        log('   %-12s a launch leaves %7.1f J on each meter of ring (%.1f passes), %6.2f GJ around the ring; a day of seven launches %7.1f J/m, %.4f W on a meter' % (
            track, per_launch, float(D['x'][-1]) / L_RING, per_launch * L_RING / 1e9, 7 * per_launch, 7 * per_launch / 86400.0))
    log('   Round 43 had 14 TJ into the cold for a launch.')
    log()
    # ---- what lowers it, what raises it
    d30 = carried(track='A 30')
    log('4. WHAT LOWERS IT, AND WHAT DOES NOT.')
    s12 = sc_loss(d30, 'A 30', 'flat', *rel); s4 = sc_loss(d30, 'A 30', 'flat', rel[0], rel[1], rel[2], 4)
    log('   Narrower tapes: NO.  While a bundle keeps the field out, its heat goes as (swing)^3 / (width): at 30 K, %.1f J/m for a coil side with 12 mm tape' % s12['q'])
    log('   and %.1f J/m with 4 mm tape.  Narrow tapes and filaments help only where the field fills the tape, which is round 43\'s case and not this one.' % s4['q'])
    s200 = sc_loss(d30, 'A 30', 'flat', rel[0], 0.2, 0.5)
    log('   A larger gap while the load is light: yes, as the cube of the field.  At half the load and 200 mm: %.2f J/m for a coil side.' % s200['q'])
    sh = sc_loss(carried(track='A 30', kappa=None), 'A 30', 'flat', *rel)
    log('   A length whose current is held by its supply in place of closed: %.1f J/m for a coil side (the winding\'s own field then does not change, and the' % sh['q'])
    log('   whole of the sled\'s field does).')
    Bn = c['at_t']
    k1 = math.pi / c['tau']
    W_img = Bn ** 2 / (2 * MU0 * k1) * c['W']
    log('   A SHIELD: NO.  A sheet of metal between the sled and the track takes the front itself.  If its currents last longer than the front takes to')
    log('   pass (%.0f microseconds at 30 km/s), it keeps the field out at first and then lets it in, and the heat it takes is the energy of the currents' % (16 * c['g'] / U_REL * 1e6))
    log('   that kept it out: B^2 / (2 mu0 k) on each square meter for the first wave, %.1f MJ on each meter of ring for each front, with %.2f T from the sled.' % (W_img / 1e6, Bn))
    log('   Front and tail, %.1f passes: %.0f TJ for a launch, a drag on the sled.  A sheet lets the front through without that only if its currents die in' % (float(D['x'][-1]) / L_RING, 2 * W_img * float(D['x'][-1]) / 1e12))
    for name, rho, th in (('stainless steel 1 mm', 7.2e-7, 1e-3), ('stainless steel 0.1 mm', 7.2e-7, 1e-4), ('aluminium 1 mm at 70 K', 2.5e-9, 1e-3)):
        tau_s = MU0 * th / (2 * rho * k1)
        log('      %-24s its currents last %.3g ms%s' % (name, tau_s * 1e3, ' [resistivity ASSUMED, handbook order]'))
    log('   much less than that.  So the cold box\'s walls, its heat shields and the sled\'s cryostat face are to be of glass fibre, or of metal cut into')
    log('   strips across the track.  The insulation\'s foils are thin enough (tens of nanometers of aluminium).')
    log()
    log('5. HOW FAR A PASS WARMS THE TAPE.  Heat capacity of a tape [looked up: copper by NIST\'s fit; stainless steel standing in for Hastelloy]:')
    log('   %s' % '   '.join('%.0f K: %.0f J/kg/K' % (T_, cp_tape(T_)) for T_ in (20.0, 30.0, 50.0, 70.0, 90.0)))
    for track in B_TRACKS:
        r_ = res['%s|flat' % track]
        log('   %-12s the hottest bundle takes %.3g J/kg in a pass at the release and warms by %.3g K; the mean over the winding is far less.' % (track, r_['q_kg_max'], r_['warm']))
    jsave(dict(res=res, per_state=per_state, launch=lau, states=st, W_img=W_img, passes=float(D['x'][-1]) / L_RING), 'partB.json')
    log.close()


# ----------------------------------------------------------------------------------------------------------------------
# PART D: the gap from the track's side, run in time (R5)
# ----------------------------------------------------------------------------------------------------------------------
D_CELL = 5.0             # m, the craft's length is cut into pieces this long
D_ZETA = 0.5             # the damping the track's trimming is set for, as a share of critical
DRUN = os.path.join(LOGS, 'drun_launch.json')


def a_net(v):
    return (v + r42.V_CAS) ** 2 / r42.R - r42.G_LOC


class Floor44:
    """The carried floor as the run in time needs it: the pull's reach and the sled's flux against the gap, as tables."""

    def __init__(self, c):
        self.c = c
        P = c['P']
        self.dg = np.linspace(-0.099, 3.0, 800)
        self.base = np.array([P.pull(x) * c['W'] for x in self.dg])               # N/m for the design's working current under the craft
        self.w = np.array([shared(P, x) / shared(P) for x in self.dg])            # the sled's flux in a track coil, over its value at the design gap
        self.m = c['load_kgm'] + c['m_sled']
        self.aR = c['a']
        self.closed = c['closed']

    def plan(self, v):
        """The room planned for the speed v, the charge of a length (in units of the design's working current) and the
        gain of the trimming (the same units, for a meter a second of the gap's opening)."""
        c = self.c
        share = a_net(v) / self.aR
        room = min(0.2, room_at(c, v)) if v > V_ZERO + 200 else 0.2
        dg = room - c['clear']
        b = float(np.interp(dg, self.dg, self.base))
        if self.closed:
            ni0 = charge_for(c, share, dg)[0] / c['NIt']
            ks = stiffness(c, dg, ni0 * c['NIt'])
            ka = 2 * D_ZETA * math.sqrt(max(ks, 1.0) * self.m) / b
            kp = 0.0
        else:
            ni0 = share * c['P'].pull() / c['P'].pull(dg)
            ku = -(float(np.interp(dg + 1e-4, self.dg, self.base)) - float(np.interp(dg - 1e-4, self.dg, self.base))) / 2e-4 * ni0
            wc = 2.0 * math.sqrt(max(ku, 1.0) / self.m)
            kp = (ku + self.m * wc * wc) / b
            ka = 2 * 0.7 * wc * self.m / b
        return room, ni0, ka, kp


def d_run(F, v0, t_end=20.0, dt=2e-4, Lc=25.0, late=0.02, trim=True, waves=((3e-3, None, 0.0),), charge_err=0.0, load_off=0.0, gap_off=0.0, seed=1, launch=None, rec=None, tilt=True):
    """The craft's 240 m over the floor (SIM, R5).  It moves toward and away from the floor and tips nose up or down.
    Lc: the length of a closed conductor (None: very short lengths).  late: how long before the craft's nose reaches a
    length its charge is fixed.  trim: the track trims the charge of the lengths ahead against the gap's rate.
    waves: the floor's waves (height, length or None for the length that meets the sled's own bounce, phase).
    launch: (t, v) of a launch to follow in place of the steady speed v0.
    Returns the gap's largest swing about its plan (m), the pull's largest swing as a share of the load, the largest
    trim as a share of the charge, and whether the gap was held."""
    c = F.c
    n = int(round(ZONE / D_CELL))
    xp = (np.arange(n) + 0.5) * D_CELL - ZONE / 2                    # places along the craft, nose at +
    M = F.m * ZONE
    J = M * ZONE ** 2 / 12.0
    rng = np.random.default_rng(seed)
    v = v0
    room, ni0, ka, kp = F.plan(v)
    m_ = F.m
    fb = math.sqrt(max(stiffness(c, room - c['clear'], ni0 * c['NIt']), 1.0) / m_) / (2 * math.pi) if F.closed else 1.0 / (2 * math.pi * 0.067)
    wv = [(A, (v / fb if lam is None else lam), ph) for A, lam, ph in waves]
    if Lc is not None and F.closed and launch is None:
        # a closed length that the craft only partly covers pulls harder; the plan's charge allows for it (the mean over a length's passing)
        dg0 = room - c['clear']
        b0, w0 = float(np.interp(dg0, F.dg, F.base)), float(np.interp(dg0, F.dg, F.w))
        off = 0.0
        for ph_ in np.arange(8) / 8.0 * Lc:
            j_ = np.floor((ph_ + xp) / Lc).astype(int) + 100
            cov = np.bincount(j_, weights=np.full(n, w0 * D_CELL / Lc))
            off += float((b0 * c['kap'] * cov[j_]).sum()) * D_CELL / 8.0
        ni0 = (m_ * a_net(v) * ZONE + off) / (b0 * ZONE)
    z, zd, th, thd = room + gap_off, 0.0, 0.0, 0.0
    x = 0.0
    hist = []                                                         # (time, trim) as the track knew it
    nL = 0 if Lc is None else int((v * t_end * 1.05 + 2 * ZONE) / Lc) + 400
    if launch is not None:
        nL = 0; Lc = None
        launch = (np.asarray(launch[0], dtype=float), np.asarray(launch[1], dtype=float), launch[2])
    q0 = {}                                                           # the charge each length was given (by its number)
    err = {}
    e_max = p_max = u_max = g_max = 0.0
    steps = int(t_end / dt)
    t_settle = 0.25 * t_end
    held = True
    e_prev = 0.0
    out_rec = []
    v_all = np.interp(launch[2] + np.arange(steps) * dt, launch[0], launch[1]) if launch is not None else None
    for i in range(steps):
        t = i * dt
        if launch is not None:
            v = float(v_all[i])
            if i % 250 == 0:
                room, ni0, ka, kp = F.plan(v)
        load = m_ * a_net(v) * (1 + load_off)
        X = x + xp
        h = sum(A * np.sin(2 * math.pi * X / lam + ph) for A, lam, ph in wv) if wv else 0.0
        gap = z + th * xp - h                                         # the room at each place along the craft
        e = float(gap.mean()) - room
        ed = (e - e_prev) / dt if i else 0.0
        e_prev = e
        u_now = (ka * ed + kp * e) if trim else 0.0
        hist.append((t, u_now))
        dg = gap - c['clear']
        if dg.min() <= -0.098 or abs(e) > 0.8 * room + 0.2:
            held = False
            break
        base = np.interp(dg, F.dg, F.base)
        wl = np.interp(dg, F.dg, F.w)
        if Lc is None:
            # very short lengths: each place has the charge the track fixed `late` before
            k_late = max(0, len(hist) - 1 - int(late / dt))
            u = hist[k_late][1]
            cur = (ni0 + u - c['kap'] * wl) if F.closed else (ni0 + u) * np.ones(n)
        else:
            j = np.floor(X / Lc).astype(int) + 200
            for jj in np.unique(j):
                if jj not in q0:
                    k_late = max(0, len(hist) - 1 - int(late / dt))
                    q0[jj] = ni0 + hist[k_late][1] + (rng.normal(0.0, charge_err) * ni0 if charge_err else 0.0)
            ch = np.array([q0[jj] for jj in j])
            if F.closed:
                cover = np.bincount(j, weights=wl * D_CELL / Lc)
                cur = ch - c['kap'] * cover[j]
            else:
                cur = ch
            u = float(ch.mean()) - ni0
        p = base * cur                                                # N on each meter
        pull = float(p.sum()) * D_CELL
        zdd = (load * ZONE - pull) / M
        thdd = -float((p * xp).sum()) * D_CELL / J
        zd += zdd * dt; z += zd * dt
        if tilt:
            thd += thdd * dt; th += thd * dt
        x += v * dt
        if t > t_settle or launch is not None:
            e_max = max(e_max, abs(e)); u_max = max(u_max, abs(u) / max(abs(ni0), 1e-6))
            g_max = max(g_max, abs(pull - load * ZONE) / M / G0)
            if abs(load) > 1.0:
                p_max = max(p_max, abs(pull / (load * ZONE) - 1.0))
        if rec is not None and i % rec == 0:
            out_rec.append((t, v, room, e, pull / (m_ * F.aR * ZONE), u / max(abs(ni0), 1e-6)))
        if len(hist) > 5000:
            hist = hist[-2500:]
    return dict(held=held, e=e_max, p=p_max, g=g_max, u=u_max, t=i * dt, fb=fb, room=room, rec=out_rec)


def part_drun():
    """The launch from just above the orbital velocity to the release, the track's lengths closed and trimmed."""
    if os.path.exists(DRUN):
        return
    D = series()
    F = Floor44(carried())
    i0 = int(np.searchsorted(D['v'], V_ZERO + 300.0))
    t0 = float(D['t'][i0])
    t_end = float(D['t'][-1]) - t0
    rng = np.random.default_rng(7)
    waves = tuple((1e-3, lam, float(rng.uniform(0, 6.28))) for lam in (300.0, 1e3, 3e3, 1e4, 3e4, 1e5, 3e5, 1e6))
    w0 = time.time()
    r = d_run(F, float(D['v'][i0]), t_end=t_end, dt=2e-3, Lc=None, late=0.02, waves=waves, launch=(D['t'], D['v'], t0), rec=2500)
    r['wall'] = time.time() - w0; r['t0'] = t0; r['waves'] = waves
    json.dump(r, open(DRUN, 'w'))
    print('DRUN %.0f s, held %s, gap %.1f mm, load swing %.3f g' % (r['wall'], r['held'], r['e'] * 1e3, r['g']), flush=True)


def part_d():
    log = Log('partD_gap_in_time.txt')
    c = carried(); ch = carried(kappa=None)
    F, Fh = Floor44(c), Floor44(ch)
    aR = a_at(U_REL)
    log('Part D.  The gap of the carried floor, run in time (SIM, R5).  The craft\'s 240 m as one stiff body, %.0f kg on each meter, that moves toward and away' % F.m)
    log('from the floor and tips.  The floor\'s conductors are lengths of 25 m, each charged before the craft reaches it and closed for the pass.  A closed')
    log('length keeps its flux, so its current under the craft follows the gap at once (Part A item 0).  The track is told the gap (the mean under the craft)')
    log('and trims the charge of the lengths AHEAD of the craft against the gap\'s rate, to damp the bounce: a length\'s charge is fixed %.0f ms before the' % 20.0)
    log('craft\'s nose reaches it.  Nothing is done to a length while the craft is over it.  The floor is not flat: a wave 3 mm high [ASSUMED], of the length')
    log('given.  The casing\'s own movement under the craft travels with the sled and is 0.03 mm off its plan (round 43, SIM), so it is left out.')
    log()
    states = (('at the release, 30 km/s, 12.6 g', U_REL), ('at the crewed limit, 15.8 km/s, 3 g', 15800.0), ('just above the orbital velocity, 8 km/s', 8000.0))
    for name, v in states:
        room, ni0, ka, kp = F.plan(v)
        ks = stiffness(c, room - c['clear'], ni0 * c['NIt'])
        log('   %-42s room %3.0f mm; charge %.2f of the release\'s; the gap holds itself with %5.2f MN/m; the sled bounces at %.2f Hz; trim %.1f %% of the charge for 0.1 m/s' % (
            name, room * 1e3, ni0 / (1 + c['kap']), ks / 1e6, math.sqrt(ks / F.m) / (2 * math.pi), 100 * ka * 0.1 / ni0))
    log()
    tests = [
        ('as designed: lengths of 25 m, fixed 20 ms ahead, wave at the bounce', dict()),
        ('no trimming at all (the closed lengths alone)', dict(trim=False)),
        ('no trimming, wave 300 m long', dict(trim=False, waves=((3e-3, 300.0, 0.0),))),
        ('no trimming, wave 10 km long', dict(trim=False, waves=((3e-3, 1e4, 0.0),))),
        ('wave 300 m long', dict(waves=((3e-3, 300.0, 0.0),))),
        ('wave 1 km long', dict(waves=((3e-3, 1e3, 0.0),))),
        ('wave 10 km long', dict(waves=((3e-3, 1e4, 0.0),))),
        ('wave 100 km long', dict(waves=((3e-3, 1e5, 0.0),), t_end=40.0)),
        ('charges fixed 5 ms ahead', dict(late=0.005)),
        ('charges fixed 50 ms ahead', dict(late=0.05)),
        ('charges fixed 100 ms ahead', dict(late=0.1)),
        ('charges fixed 200 ms ahead', dict(late=0.2)),
        ('charges fixed 500 ms ahead', dict(late=0.5)),
        ('lengths of 10 m', dict(Lc=10.0)),
        ('lengths of 50 m', dict(Lc=50.0)),
        ('lengths of 100 m', dict(Lc=100.0)),
        ('lengths of 240 m', dict(Lc=240.0)),
        ('each length\'s charge 1 % off, at random', dict(charge_err=0.01)),
        ('each length\'s charge 3 % off, at random', dict(charge_err=0.03)),
        ('the load 1 % more than planned', dict(load_off=0.01, waves=())),
        ('the load 5 % more than planned', dict(load_off=0.05, waves=())),
        ('the gap 20 % off at the start', dict(gap_off=-0.2, waves=())),
    ]
    log('THE CLOSED FLOOR.  For each test: the gap\'s largest swing about its plan (mm), the swing of the craft\'s load (g), the largest trim (% of the')
    log('charge).  "NOT HELD": the sled touched the floor or left the plan by most of the room.')
    log('   %-66s | %s' % ('test', ' | '.join('%-30s' % s[0][:30] for s in states)))
    out = {}
    dkeep = os.path.join(LOGS, 'drun_tests.json')
    kept = json.load(open(dkeep)) if os.path.exists(dkeep) else {}
    for name, kw in tests:
        cells = []
        for sn, v in states:
            a = dict(kw)
            if 'gap_off' in a:
                a['gap_off'] = a['gap_off'] * F.plan(v)[0]
            key = '%s|%s' % (name, sn)
            if key not in kept:
                r = d_run(F, v, **a)
                kept[key] = {k_: r[k_] for k_ in ('held', 'e', 'p', 'g', 'u', 'fb', 't')}
                json.dump(kept, open(dkeep, 'w'))
            r = kept[key]
            out['%s|%s' % (name, sn)] = {k_: r[k_] for k_ in ('held', 'e', 'p', 'g', 'u', 'fb')}
            cells.append('%-30s' % ('NOT HELD at %.1f s' % r['t'] if not r['held'] else '%6.1f mm %6.3f g %6.2f %%' % (r['e'] * 1e3, r['g'], r['u'] * 100)))
        log('   %-66s | %s' % (name, ' | '.join(cells)))
    log()
    log('THE SAME FLOOR WITH THE CURRENT HELD BY ITS SUPPLY (round 43\'s arrangement: the gap runs away in %.0f ms at the release).  The track sets the current' % (1e3 * ch['t_run']))
    log('of the lengths ahead against the gap and its rate.')
    tests_h = [('lengths set 5 ms ahead', dict(late=0.005)), ('lengths set 10 ms ahead', dict(late=0.010)), ('lengths set 20 ms ahead', dict(late=0.020)), ('lengths set 40 ms ahead', dict(late=0.040)),
               ('set 10 ms ahead, wave 1 km long', dict(late=0.010, waves=((3e-3, 1e3, 0.0),))), ('set 10 ms ahead, the load 1 % more than planned', dict(late=0.010, load_off=0.01, waves=())),
               ('the craft kept from tipping, lengths set 5 ms ahead', dict(late=0.005, tilt=False)), ('the craft kept from tipping, set 20 ms ahead', dict(late=0.020, tilt=False)),
               ('the craft kept from tipping, set 40 ms ahead', dict(late=0.040, tilt=False))]
    for name, kw in tests_h:
        cells = []
        for sn, v in states:
            a = dict(kw)
            key = 'held|%s|%s' % (name, sn)
            if key not in kept:
                r = d_run(Fh, v, **a)
                kept[key] = {k_: r[k_] for k_ in ('held', 'e', 'p', 'g', 'u', 'fb', 't')}
                json.dump(kept, open(dkeep, 'w'))
            r = kept[key]
            out['held|%s|%s' % (name, sn)] = {k_: r[k_] for k_ in ('held', 'e', 'p', 'g', 'u')}
            cells.append('%-30s' % ('NOT HELD at %.2f s' % r['t'] if not r['held'] else '%6.1f mm %6.3f g %6.2f %%' % (r['e'] * 1e3, r['g'], r['u'] * 100)))
        log('   %-66s | %s' % (name, ' | '.join(cells)))
    log()
    W0 = c['energy0']
    log('THE POWER.  A length\'s charge is trimmed before the craft reaches it and let back after: for a trim of 1 %% of the charge that is %.0f kJ on each meter,' % (2 * 0.01 * W0 / 1e3))
    log('%.2f GW at 30 km/s in ahead of the craft and the same out behind it.  The tests above ask for the trims shown, so the power is that many times %.2f GW.' % (2 * 0.01 * W0 * U_REL / 1e9, 2 * 0.01 * W0 * U_REL / 1e9))
    log()
    if os.path.exists(DRUN):
        r = json.load(open(DRUN))
        rec = np.array(r['rec'])
        log('THE LAUNCH FROM THE ORBITAL VELOCITY TO THE RELEASE (SIM, %.0f s of computing): %.0f minutes with the charge following the plan, the room 200 mm' % (r['wall'], rec[-1, 0] / 60))
        log('and then brought in, very short lengths, a floor with eight waves of 1 mm each from 300 m to 1,000 km [ASSUMED].  %s.  The gap\'s largest swing' % ('The gap was held all the way' if r['held'] else 'NOT HELD after %.0f s' % r['t']))
        log('about its plan %.1f mm, the swing of the craft\'s load %.3f g, the largest trim %.2f %% of the charge.' % (r['e'] * 1e3, r['g'], r['u'] * 100))
        log('   %10s %10s %10s %14s' % ('time min', 'speed m/s', 'room mm', 'gap error mm'))
        for k_ in np.linspace(0, len(rec) - 1, 12).astype(int):
            log('   %10.1f %10.0f %10.0f %14.2f' % ((rec[k_, 0] + r['t0']) / 60, rec[k_, 1], rec[k_, 2] * 1e3, rec[k_, 3] * 1e3))
        out['launch'] = {k_: r[k_] for k_ in ('held', 'e', 'p', 'g', 'u', 'wall')}
    else:
        log('THE LAUNCH FROM THE ORBITAL VELOCITY TO THE RELEASE: not run (part DRUN).')
    jsave(out, 'partD.json')
    log.close()


# ----------------------------------------------------------------------------------------------------------------------
# PART F: the release, and the cable's bearing (R7).  Round 35's release_case, with the craft's hold given its own time
# ----------------------------------------------------------------------------------------------------------------------
FRUN = os.path.join(LOGS, 'frun')
os.makedirs(FRUN, exist_ok=True)
GAP_CABLE, GAP_PROTECT = 0.100, 0.015          # m: the gap of the casing's bearing on the cable, and where its protection acts (the repository's figures)
_REL = {}


def release_x():
    """Round 35's release_case as it stands, with four things added and nothing else changed (the source is read, the
    lines below are put in, and the result is run in round 35's own module):
      par['late']         s: the craft is let go this long after the moment the plan has (minus: before it)
      par['frac']         the share of the craft that is let go (0: the hold does not open at all)
      par['spread']       s: the craft's pull is let go evenly over this time
      par['spread_plan']  s: the plan is made for a release spread over this time
      par['ref_shift']    s: the tracks follow the craft as it really is, and only the reference is made for a release this much earlier
    The plan, the tracks' command and the reference stay as round 35 has them."""
    if 'f' in _REL:
        return _REL['f']
    import inspect
    import round35_plan as r35
    src = inspect.getsource(r35.release_case)

    def sub(a, b, n=1, first=False):
        nonlocal src
        if src.count(a) != n:
            raise SystemExit('round 35 has changed: %d of %r' % (src.count(a), a[:60]))
        src = src.replace(a, b, 1) if first else src.replace(a, b)
    sub("def release_case(par):", "def release_case_x(par):")
    sub("    delay = par.get('delay', 0.0)\n", """    delay = par.get('delay', 0.0)
    _late, _frac, _Ta, _Tp = par.get('late', 0.0), par.get('frac', 1.0), par.get('spread', 0.0), par.get('spread_plan', 0.0)
    _np = max(1, int(round(_Tp / 0.2)))          # the reference in steps of 0.2 s, each a whole number of the model's pieces along the track
    _rs = par.get('ref_shift', 0.0)

    def _hold(tau):
        s_ = 0.0 if tau < _late - 1e-9 else (1.0 if _Ta <= 0 else min(1.0, (tau - _late) / _Ta))
        return 1.0 - _frac * s_

    def _hold_plan(tau):
        return (0.0 if tau >= -1e-9 else 1.0) if _Tp <= 0 else 1.0 - min(1.0, max(0.0, tau / _Tp))

    def _one(tau, back):
        # the reference for a release that comes `back` seconds before the planned moment: earlier in time, and that much farther back along the track
        f_ = step.fields(tau + back)
        k_ = int(round(V * back / d))
        return [np.roll(np.asarray(x_, dtype=float), k_) for x_ in f_] if k_ else f_

    def _fields(tau):
        if _Tp <= 0:
            return _one(tau, _rs)
        acc = None
        for i_ in range(_np):
            f_ = _one(tau, _rs - (i_ + 0.5) * _Tp / _np)
            acc = [np.array(x_, dtype=float) for x_ in f_] if acc is None else [a_ + b_ for a_, b_ in zip(acc, f_)]
        return [a_ / _np for a_ in acc]
""")
    sub("    w_node[near] = bef[near] / tot[near].max()\n", "    w_node[near] = bef[near] / tot[near].max()\n    if _Tp > 0:\n        w_node = np.clip(1.0 - (x_r - xk) / (V * _Tp), 0.0, 1.0)\n")
    sub("        c, ct, ctt, cx = step.fields(-t_r)\n", "        c, ct, ctt, cx = _fields(-t_r)\n")
    sub("        c, ct, ctt, cx = step.fields(t - t_r)\n", "        c, ct, ctt, cx = _fields(t - t_r)\n")
    sub("            q = own + (0.0 if released else 1.0) * qc\n", "            q = own + _hold(t - t_r) * qc\n", n=2, first=True)
    sub("            a_new = (cmd - q) / M_CASING\n", "            a_new = (cmd - (own + _hold_plan(t - t_r) * qc)) / M_CASING\n")
    sub("            state['R'] = cc * (w_node - (0.0 if released else 1.0))\n", "            state['R'] = cc * (w_node - _hold_plan(t - t_r))\n")
    ns = r35.__dict__
    exec(compile(src, 'round35_release_case_x', 'exec'), ns)
    _REL['f'] = ns['release_case_x']
    return _REL['f']


F_SNAPS = tuple(float(x) for x in np.round(np.arange(-3.0, 7.61, 0.1), 2))
F_CASES = {
    'planned': dict(),
    'hold stays shut': dict(frac=0.0),
    'late 0.01 s': dict(late=0.01),
    'late 0.1 s': dict(late=0.1),
    'late 1 s': dict(late=1.0),
    'half let go': dict(frac=0.5),
    'tracks follow, plan 0.01 s off': dict(ref_shift=0.01),
    'tracks follow, plan 0.1 s off': dict(ref_shift=0.1),
    'tracks follow, plan 1 s off': dict(ref_shift=1.0),
    'spread 1 s, planned': dict(spread=1.0, spread_plan=1.0),
    'spread 3 s, planned': dict(spread=3.0, spread_plan=3.0),
    'no plan, known after 10 ms': dict(mode='unplanned', delay=0.01),
    'no plan, known after 100 ms': dict(mode='unplanned', delay=0.1),
    'no plan, 10 ms, tracks 3 x': dict(mode='unplanned', delay=0.01, _rate=3.0),
    'no plan, 10 ms, tracks 10 x': dict(mode='unplanned', delay=0.01, _rate=10.0),
    'no plan, 1 ms, tracks 10 x': dict(mode='unplanned', delay=0.001, _rate=10.0),
}


def f_case(name):
    p = os.path.join(FRUN, name.replace(' ', '_').replace(',', '') + '.pkl')
    if os.path.exists(p):
        return pickle.load(open(p, 'rb'))
    import round35_plan as r35
    import round33_factory as r33
    c = carried()
    extra = (c['m_sled'] - 5.0) * ZONE
    par = dict(V=U_REL, snaps=F_SNAPS, t_pre=3.2)
    kw = dict(F_CASES[name])
    rate = kw.pop('_rate', 1.0)
    par.update(kw)
    keep = (r35.CRAFT_KG, r35.CRAFT_LEN, r35.SLED_KGM, r33.RATE_COMP)
    try:
        r35.CRAFT_KG, r35.CRAFT_LEN, r35.SLED_KGM = M_SC + extra, L_CRAFT, M_REST + 5.0
        r33.RATE_COMP = keep[3] * rate
        r = release_x()(par)
    finally:
        r35.CRAFT_KG, r35.CRAFT_LEN, r35.SLED_KGM, r33.RATE_COMP = keep
    # keep the gap error against the place from the sled, every tenth of a second, on a coarse grid (the full fields are large)
    xi = np.arange(-150e3, 150e3 + 1, 40.0)
    ts = np.array(sorted(r['snaps']))
    E = np.zeros((len(ts), len(xi)), dtype=np.float32)
    for i, t_ in enumerate(ts):
        s_ = r['snaps'][t_]
        ok = s_['inner']
        E[i] = np.interp(xi, (s_['x'] - s_['xs'])[ok], s_['err'][ok], left=0.0, right=0.0)
    o = dict(name=name, par={k_: v for k_, v in par.items() if k_ != 'snaps'}, t_r=r['t_r'], f_craft=r['f_craft'], peak_before=r['peak_before'], peak_after=r['peak_after'], stopped=r['stopped'], names=r['names'],
             series={k_: np.asarray(v, dtype=np.float32) for k_, v in r['series'].items()}, ts=ts, xi=xi, E=E, wall=r['wall'], zone=r['zone'])
    pickle.dump(o, open(p, 'wb'))
    return o


def part_frun():
    from multiprocessing import Pool
    t0 = time.time()
    with Pool(2) as pool:
        for o in pool.imap(f_case, list(F_CASES)):
            s = o['series']
            print('   %-32s %4.0f s  largest gap error %.2f mm%s' % (o['name'], o['wall'], 1e3 * float(np.nanmax(s['err'])), '' if o['stopped'] is None else '  STOPPED at %.2f s' % o['stopped']), flush=True)
    print('FRUN %.0f min' % ((time.time() - t0) / 60), flush=True)


# ----------------------------------------------------------------------------------------------------------------------
# PART E: the mixed arrangement: round 42's aluminium ladders around the ring, Paul's fed floor at the loading places (R6)
# ----------------------------------------------------------------------------------------------------------------------
E_V1, E_V2 = 80.0, 120.0        # m/s: the floor hands the weight to the ladders between these speeds [chosen: round 42 lets the sled down at 100 m/s]
E_REST = 0.060                  # m: how far below the ladders' middle line the magnets sit while the sled rests on the floor [ASSUMED]


def lad_table(d, T):
    """Round 42's ladders at low speed: the push back toward the middle line and the drag (N for each meter under the
    craft, all walls) against the speed and the magnets' offset."""
    vs = np.array([1.0, 3.0, 10.0, 20.0, 30.0, 50.0, 70.0, 90.0, 110.0, 130.0, 160.0, 200.0])
    zs = np.array([0.0, 0.001, 0.002, 0.003, 0.005, 0.0075, 0.010, 0.015, 0.020, 0.030, 0.045, 0.060, 0.075])
    L = np.zeros((len(vs), len(zs))); Dr = np.zeros_like(L)
    for i, v in enumerate(vs):
        for j, z in enumerate(zs):
            if z == 0:
                continue
            o = T.solve(float(v), float(z))
            L[i, j] = o['lift'] * d['n_fin']; Dr[i, j] = o['drag'] * d['n_fin']
    return vs, zs, L, Dr


def interp2(vs, zs, A, v, z):
    v = min(max(v, vs[0]), vs[-1]); az = min(abs(z), zs[-1])
    i = min(max(int(np.searchsorted(vs, v)) - 1, 0), len(vs) - 2)
    u = (v - vs[i]) / (vs[i + 1] - vs[i])
    return (1 - u) * float(np.interp(az, zs, A[i])) + u * float(np.interp(az, zs, A[i + 1]))


def e_run(fl, d, T, tab, m, w, D, dt=5e-4):
    """The lift, the run on the floor and the hand-over to the ladders (SIM, R6), for each meter under the craft:
    mass m (kg), weight w (N).  The magnets' place s is how far they sit toward the Earth from the ladders' middle line.
    The floor pushes outward: its share of the weight is set by the track, and its push grows as the sled sinks toward
    it.  Returns the record (time, speed, distance, the floor's share, s, the ladders' load, the ladders' drag)."""
    vs, zs, L, Dr = tab
    P = fl['P']
    t_lift = 3.0

    def share(t, v):
        if t < 0:
            return max(0.0, min(1.0, (t + t_lift) / 2.0))
        return max(0.0, min(1.0, (E_V2 - v) / (E_V2 - E_V1)))
    s, sd = E_REST, 0.0
    rec = []
    t = -t_lift
    c_d = 2 * 0.3 * math.sqrt(P.stiff() * fl['W'] * (w / fl['q']) * m)            # a damper on the sled, 0.3 of critical on the floor's own spring (round 43 Part C)
    while True:
        v = float(np.interp(max(t, 0.0), D['t'], D['v'])) if t > 0 else 0.0
        x = float(np.interp(max(t, 0.0), D['t'], D['x'])) if t > 0 else 0.0
        sh = share(t, v)
        # the floor's push for this share at the planned height, and how it grows as the sled sinks (the gap closes by s)
        push = sh * w * P.pull(-min(max(s, -0.5), 0.09)) / P.pull(0.0)
        lad = math.copysign(interp2(vs, zs, L, v, s), s) if v > 0 else 0.0
        drag = interp2(vs, zs, Dr, v, s) if v > 0 else 0.0
        rest = 0.0
        if s >= E_REST and push + lad < w:
            rest = w - push - lad                                              # the sled still sits on the floor
        sdd = (w - push - lad - rest - c_d * sd) / m
        sd += sdd * dt; s += sd * dt
        if s > E_REST:
            s, sd = E_REST, 0.0
        rec.append((t, v, x, sh, s, lad / w, drag))
        t += dt
        if v > 200.0 or t > 40.0:
            break
    return np.array(rec)


def part_e():
    log = Log('partE_mixed_arrangement.txt')
    D = series()
    aR, a0 = a_at(U_REL), r40.a_rest()
    d, T = r43.ladder()
    D42 = jload('partD.json', r42.LOGS)
    m_lad, m_lad_bare = d['m_mag'], D42['bare']['m_mag']
    fl = floor(kappa=None, a=a0, load_kgm=M_SC / L_CRAFT + M_REST + m_lad)
    flb = floor(kappa=None, a=a0, load_kgm=M_REST + m_lad_bare)
    log('Part E.  The mixed arrangement (round 43\'s row 4): round 42\'s aluminium ladders in two walls around the ring, and Paul\'s fed floor at the loading places.')
    log('The floor here only ever pushes, with its current held by its supply: that is the way a floor of held current is stable in the gap.  FORMULA R1 for')
    log('the floor, round 42\'s circuit model for the ladders, and a run in time of the two together (SIM, R6).')
    log()
    log('1. THE SLED WITH BOTH SETS OF MAGNETS (kilograms on each meter).')
    log('   %-28s %16s %16s %12s' % ('', 'for the ladders', 'for the floor', 'together'))
    log('   %-28s %16.0f %16.1f %12.0f' % ('under the craft (240 m)', m_lad, fl['m_sled'], m_lad + fl['m_sled']))
    log('   %-28s %16.0f %16.1f %12.0f' % ('along the rest (9,760 m)', m_lad_bare, flb['m_sled'], m_lad_bare + flb['m_sled']))
    extra = D42['extra'] + (fl['m_sled'] - flb['m_sled']) * ZONE
    sled_kgm = D42['sled_kgm'] + flb['m_sled']
    Lr = r40.launch(U_REL, sled_kgm=sled_kgm, extra_t=extra / 1e3, brake=True)
    sled = sled_kgm * L_SLED + extra
    log('   The ladders\' magnets are round 42\'s (tape A at 20 K, 9.3 T).  The floor\'s magnets carry the weight only: %.0f kA-turns in a coil side under the craft' % (fl['NIs'] / 1e3))
    log('   and %.0f kA-turns along the rest, %.1f T.  Sled %.0f t, loaded %.0f t; launch %.1f min, braking %.1f min over %.0f km (SIM) [%s].' % (
        flb['NIs'] / 1e3, fl['Bs'], sled / 1e3, (sled + M_SC) / 1e3, Lr['minutes'], Lr['b_min'], Lr['b_km'], Lr['log']))
    log('   THE FLOOR at a loading place, the same layout as Part A\'s (8 m, a pole every 2 m), the casing\'s tape at 70 K: %.0f kA-turns in a coil side, %.0f kg' % (fl['NIt'] / 1e3, fl['m_track']))
    log('   on each meter where the craft stands and runs, and %.0f kA-turns, %.1f kg on each meter under the rest of the sled.' % (flb['NIt'] / 1e3, flb['m_track']))
    log()
    # ---- the run in time
    tab = lad_table(d, T)
    m = M_SC / L_CRAFT + M_REST + m_lad + fl['m_sled']
    w = m * a0
    R = e_run(fl, d, T, tab, m, w, D)
    log('2. THE LIFT, THE RUN ON THE FLOOR AND THE HAND-OVER (SIM), for each meter under the craft: %.0f kg, weight %.0f kN.  The sled rests on the floor with its' % (m, w / 1e3))
    log('   magnets %.0f mm below the ladders\' middle line.  The floor\'s current is run up over 2 s and lifts the sled to the middle line, where the ladders' % (E_REST * 1e3))
    log('   carry no current.  The motors start.  Between %.0f and %.0f m/s the floor\'s current is run down, and the ladders take the weight.' % (E_V1, E_V2))
    log('   %8s %8s %8s | %12s %12s %14s %12s %16s' % ('time s', 'm/s', 'm', 'floor share', 'magnets mm', 'ladders carry', 'drag kN', 'ladder warms K'))
    out = []
    marks = [-3.0, -2.0, -1.0, -0.01] + [float(np.interp(v_, D['v'], D['t'])) for v_ in (10.0, 50.0, 80.0, 90.0, 100.0, 110.0, 120.0, 150.0, 190.0)]
    for tm in marks:
        k_ = int(np.argmin(abs(R[:, 0] - tm)))
        t_, v_, x_, sh_, s_, ll_, dr_ = R[k_]
        warm = dr_ * ZONE / (d['coil_kgm'] * 900.0)
        out.append(dict(t=t_, v=v_, x=x_, share=sh_, s=s_, lad=ll_, drag=dr_ * ZONE, warm=warm))
        log('   %8.1f %8.0f %8.0f | %12.2f %12.1f %13.0f %% %12.1f %16.1f' % (t_, v_, x_, sh_, s_ * 1e3, 100 * ll_, dr_ * ZONE / 1e3, warm))
    moving = R[R[:, 0] > 0]
    worst = float((moving[:, 6] * ZONE / (d['coil_kgm'] * 900.0)).max())
    log('   (magnets: how far they sit below the middle line; drag: of the ladders, on the craft\'s 240 m; warms: what the pass leaves in a meter of ladder,')
    log('   aluminium at 900 J/kg/K.)  The largest warming of the ladder anywhere in the hand-over is %.0f K, against round 42\'s 15 K for a sled let down from' % worst)
    x2 = float(np.interp(E_V2, D['v'], D['x']))
    log('   wheels at 100 m/s.  The floor is needed to %.0f m/s, %.0f m and %.1f s from the start.  The sled is %.0f m long and all of it rests on the floor, so' % (E_V2, x2, float(np.interp(E_V2, D['v'], D['t'])), L_SLED))
    log('   the floor is %.0f m long: the heavy floor under the craft\'s %.0f m and the %.0f m it runs, the light floor under the other %.0f m.  (Round 43 wrote' % (L_SLED + x2, ZONE, x2, L_SLED - ZONE))
    log('   615 m and 93 t for a loading place.  That left out the sled\'s own length.)')
    log('   ACROSS THE TRACK the floor pushes the sled off the middle while it carries the weight (round 43 Part W: %.2f MN/m for each meter under the craft).' % (fl['P'].stiff() * fl['W'] / 1e6))
    log('   The motors hold it by control from rest; the ladders\' own hold sideways comes up with the speed.  NOT RUN here.')
    log()
    # ---- the empty sled
    lap = L_RING / 1e3
    stop = (Lr['km'] + Lr['b_km']) / lap
    log('3. THE EMPTY SLED COMING BACK.  The launch covers %.0f km and the braking %.0f km: left to itself the sled stops %.2f laps from its start, %.2f of a lap' % (Lr['km'], Lr['b_km'], stop, stop % 1.0))
    log('   past the loading place.  The ladders do not carry a sled below about %.0f m/s, so it has to come to rest over a fed floor.  The braking is timed for' % E_V1)
    coast = (1.0 - stop % 1.0) * lap
    log('   that: the sled coasts for %.0f km before it brakes (%.1f minutes at 30 km/s), and then stops at the loading place it left.  From %.0f m/s down the' % (coast, coast / 30.0 / 60, E_V2))
    log('   floor takes the weight back from the ladders, the reverse of item 2.  At rest the floor\'s current is run down over a few seconds and the sled is')
    log('   set down on the floor.  So the sled needs no way of its own to get to a loading place, and the cycle is launch %.0f + coast %.0f + braking %.0f min.' % (Lr['minutes'], coast / 30.0 / 60, Lr['b_min']))
    log()
    # ---- loading places
    heavy = (ZONE + x2) * fl['m_track']; light = (L_SLED - ZONE) * flb['m_track']
    per = 2 * (fl['W'] + 0.2)
    log('4. HOW MANY LOADING PLACES.  Round 34\'s day of seven launches has them 3.43 hours apart from ONE starting place: each loaded sled stands there 3 to 3.5')
    log('   hours, and each empty sled is taken off the track within 40 minutes of stopping.  With the braking timed as in item 3 the empty sled stops at that')
    log('   same place.  So the ring needs one fed floor, %.1f km long.  A second one, for a spare or for sleds taken off elsewhere, is the same again.' % ((L_SLED + x2) / 1e3))
    log('   One floor: %.0f t under the craft\'s stretch and %.0f t under the rest, %.0f t in all, against %.0f t of casing over the same length.  Its cold:' % (heavy / 1e3, light / 1e3, (heavy + light) / 1e3, M_CASING0 * (L_SLED + x2) / 1e3))
    log('   %.0f m2 of cold box on each meter, about %.0f W into the cold on each meter at 1 W/m2 (Part C), %.0f kW for the floor.  On the ring\'s scale that is' % (per, per, per * (L_SLED + x2) / 1e3))
    log('   nothing: the ring that carries the mixed arrangement is round 42\'s, 115,759 kg/m and 5,148 Mt.')
    log('   NOT LOOKED AT: with launches 3.43 hours apart and a cycle of %.1f hours, two sleds are on the one track at once.  Round 34 has that too.' % ((Lr['minutes'] + coast / 30.0 / 60 + Lr['b_min']) / 60))
    log()
    log('5. WHAT IS STILL NOT SHOWN FOR THE LADDERS (round 42\'s list), AND WHAT HAS BEEN SETTLED SINCE.')
    log('   Settled: the sled\'s motion on the ladders\' spring with dampers (round 43 Part C: a soft spring and a passive eddy-current damper); the wheels (not')
    log('   needed: this part); what holds the sled sideways near the orbital velocity (round 43 Part D: the motors).')
    log('   Still open: a field calculation of the ladder in three dimensions (the circuit model is checked only against the SCMaglev at 139 m/s); currents in')
    log('   the walls, the cryostats and the deck; the magnets at 9 T and 20 K with the whole load carried through them; joints in the ladders\' rails (200 kA')
    log('   crosses them); the rails as thin strips at 7.5 kHz; the 3 kV on the rungs in the thin plasma; the motor beside magnets that alternate at 7.5 kHz')
    log('   (round 43 Part D: estimates only); the wall straight enough for a crewed launch (round 43 Part C).')
    jsave(dict(m_lad=m_lad, m_lad_bare=m_lad_bare, fl={k_: v for k_, v in fl.items() if k_ != 'P'}, flb={k_: v for k_, v in flb.items() if k_ != 'P'}, sled=sled, loaded=sled + M_SC, minutes=Lr['minutes'],
               b_min=Lr['b_min'], b_km=Lr['b_km'], km=Lr['km'], marks=out, worst_warm=worst, x2=x2, floor_len=L_SLED + x2, heavy=heavy, light=light, coast=coast, stop=stop), 'partE.json')
    log.close()


# ----------------------------------------------------------------------------------------------------------------------
# PART C: the cold (R4).  Every figure of a plant, of insulation and of a support is looked up: runs/round44_logs/lookup_cryo.md
# ----------------------------------------------------------------------------------------------------------------------
T_SINK_BOOK, EFF_BOOK = 400.0, 0.05            # the repository's rule (lim_config.py: CRYO_EFF, T_RADIATOR_HOT): 5 % of Carnot against a 400 K radiator
PLANT = {70.0: 0.30, 50.0: 0.35, 30.0: 0.30, 20.0: 0.206}     # share of Carnot that large plants reach [looked up at 70, 40 and 20 K; 50 and 30 K ASSUMED between]
MLI_WARM = 1.0             # W/m2 from 300 K to a wall at 50 to 75 K through 30 layers, as measured on the LHC [Parma 2014]
MLI_COLD = 0.05            # W/m2 from a 50 to 75 K shield to the cold through 10 layers, as measured on the LHC [Parma 2014]
MLI_DIRECT = 1.2           # W/m2 from 290 K straight to the cold through 30 layers, with no shield [Parma 2014, by formula]
K_INT = {70.0: 151.5, 50.0: 158.0, 30.0: 163.0, 20.0: 165.0}  # W/m: a glass and epoxy band's conductivity summed from T to 300 K [Hust 1984, summed]
K_INT_77 = {50.0: 9.0, 30.0: 14.0, 20.0: 16.0}                # W/m: the same from T to 77 K
STRAP_STRESS = 0.25 * 1100e6      # Pa: a quarter of the strength of glass and epoxy along the fibre [Kasen 1980: 20 to 30 % in practice; Reed and McColskey 1994: 1100 MPa]
STRAP_LEN = 0.30           # m, the length of a strap between cold and warm [ASSUMED]
LEAD_W_KA = 45.0           # W for a kiloampere for each lead, room temperature to 77 K, conduction-cooled, at the least [Ballarino 2014]
BOX_SIDE = 0.2             # m of cold box beyond the outer coil sides, each side, and 0.3 m of depth [ASSUMED]
REFRIG = {70.0: 'nitrogen, liquid below its boiling point (77.4 K)', 50.0: 'helium gas (neon gas would also serve)', 30.0: 'helium gas, or liquid neon (boils at 27.1 K)', 20.0: 'liquid hydrogen (boils at 20.4 K), or helium gas'}


def ww(T, rule):
    """Watts of compressor for a watt taken out at T.  'book': the repository's rule.  'plants 300', 'plants 400': the
    share of Carnot that large plants reach, against a sink at 300 K or at the book's 400 K radiator."""
    if rule == 'book':
        return (T_SINK_BOOK - T) / T / EFF_BOOK
    sink = 300.0 if rule.endswith('300') else 400.0
    return (sink - T) / T / PLANT[T]


def share_temp(I, B):
    """The temperature at which tape A at the field B carries no more than I: above it the tape shares its current."""
    lo, hi = 4.0, T_CRIT
    for _ in range(50):
        mid = 0.5 * (lo + hi)
        if tape_a(mid)(B) > I:
            lo = mid
        else:
            hi = mid
    return lo


def cold_of(track, shield, tape_x=1.0, q_b=0.0):
    """The heat into the cold for each meter of ring for the carried floor with its track at this temperature: at the
    nitrogen level and at the winding's own."""
    d = carried(track=track)
    T = 70.0 if track == 'casing 70 K' else float(track.split()[1])
    area = 2 * (d['W'] + 2 * BOX_SIDE) + 2 * 0.3
    A_strap = RATE * d['q'] / STRAP_STRESS
    I_turn = d['NI0'] / (d['nt'] * tape_x)
    leads = 2 * LEAD_W_KA * I_turn / 1e3 / 25.0                      # a pair of leads for each length of 25 m
    if T >= 70.0:
        q70 = MLI_WARM * area + A_strap / STRAP_LEN * K_INT[70.0] + leads + q_b
        qT = 0.0
    elif shield:
        q70 = MLI_WARM * area + A_strap / STRAP_LEN * 149.0 + leads                      # the strap is held at 77 K part way, and runs as far again to the winding
        qT = MLI_COLD * area + A_strap / STRAP_LEN * K_INT_77[T] + q_b
    else:
        q70 = 0.0
        qT = MLI_DIRECT * area + A_strap / STRAP_LEN * K_INT[T] + leads * 1.0 + q_b
    return dict(T=T, area=area, A_strap=A_strap, leads=leads, q70=q70, qT=qT, kg_t=d['kg_t'] * tape_x, m_track=d['kg_t'] * tape_x * EXTRA, I_turn=I_turn, d=d)


def part_c():
    log = Log('partC_cold.txt')
    B = jload('partB.json')
    c = carried()
    log('Part C.  The cold for the carried floor (8 m wide, lengths closed).  Every figure for a plant, for insulation and for a support is looked up; the')
    log('sources are in the report and in runs/round44_logs/lookup_cryo.md.  FORMULA R4.')
    log()
    log('1. THE COMPRESSOR WORK FOR A WATT.  The repository\'s rule is lim_config.py\'s: the cold plant reaches %.0f %% of the ideal (Carnot) figure, and gives its' % (EFF_BOOK * 100))
    log('   heat up at the radiators\' %.0f K.  The repository does not say where the %.0f %% comes from.  Large plants that exist do better [looked up]:' % (T_SINK_BOOK, EFF_BOOK * 100))
    log('      20 K: 66 to 70 W for a watt, measured on an 18 kW helium plant (Homan et al. 2013): 21 % of the ideal against 300 K.')
    log('      40 K: 40 % of the ideal, reached by 50 kW turbo-Brayton plants (Millet and Tavian 2019): 16 W for a watt.')
    log('      69 K: 13 W for a watt for a 2 kW neon machine (Ishii et al. 2022), 25 % of the ideal; makers of larger ones give "above 40 %" (Gondrand 2019).')
    log('      4.5 K: 220 to 230 W for a watt at the LHC (Koettig et al. 2024), about 29 %.')
    log('      30 K and 50 K: no plant figure found; taken between the 20 K and the 40 K figures [ASSUMED].')
    log('   %8s | %12s | %12s %14s %14s | %10s' % ('at', 'ideal, 300 K', 'book\'s rule', 'plants, 300 K', 'plants, 400 K', 'share used'))
    for T in (70.0, 50.0, 30.0, 20.0):
        log('   %6.0f K | %12.1f | %12.0f %14.0f %14.0f | %9.0f %%' % (T, (300 - T) / T, ww(T, 'book'), ww(T, 'plants 300'), ww(T, 'plants 400'), 100 * PLANT[T]))
    log('   ("plants, 400 K": the same share of the ideal, with the heat given up at the book\'s 400 K radiators [ASSUMED that the share holds there].)')
    log('   So Paul\'s "at least 20 to 1" is about right at nitrogen\'s temperature for a plant in space, and at 20 K it is about 90 to 1.  The book\'s rule is')
    log('   6 times worse than that at 70 K and 4 times worse at 20 K.  Both are carried below.')
    log()
    log('2. THE HEAT LEAK.  One cold box around all the rows (Part A item 1): %.1f m2 on each meter of ring for the 8 m floor.' % cold_of('casing 70 K', False)['area'])
    log('   Insulation [looked up, Parma 2014, measured on the LHC]: %.1f W/m2 from 300 K to a wall at 50 to 75 K through 30 layers; %.2f W/m2 from such a wall to' % (MLI_WARM, MLI_COLD))
    log('   the cold through 10 layers; %.1f W/m2 from 290 K straight to the cold with no shield (by formula).  The book\'s 1.25 W/m2 is right for the first.' % MLI_DIRECT)
    a = cold_of('casing 70 K', False)
    log('   Supports: the winding is pulled toward the sled with %.0f kN on each meter at the release, and the straps are sized for %.2f times that.  Glass and' % (c['q'] / 1e3, RATE))
    log('   epoxy bands at %.0f MPa (a quarter of 1,100 MPa [looked up; the strength is for E-glass at room temperature, UNVERIFIED for the band]): %.0f cm2 on each' % (STRAP_STRESS / 1e6, a['A_strap'] * 1e4))
    log('   meter, %.2f m long [ASSUMED].  They leak %.1f W on each meter from 300 K to 70 K (conductivity summed along the band, Hust 1984).  While the track' % (STRAP_LEN, a['A_strap'] / STRAP_LEN * K_INT[70.0]))
    log('   pushes, at rest, the same straps have to be stiff the other way, or posts are added; NOT SIZED.')
    log('   Current leads: each length of 25 m has a pair, for one tape\'s current.  At the least %.0f W for a kiloampere for each lead to 77 K (Ballarino 2014).' % LEAD_W_KA)
    log()
    log('3. A COLD WINDING INSIDE A SHIELD COOLED WITH NITROGEN, and 4. THE BALANCE.  Heat into the cold on each meter of ring, and the compressor power for it,')
    log('   on each meter and around the ring.  Part B\'s heat is in (a day of seven launches, as a mean).')
    log('   %-34s | %8s %9s | %8s %8s %8s %8s | %8s %8s | %10s %10s | %10s %10s' % ('track', 'tape kg', 'track kg', 'box W', 'straps W', 'leads W', 'passes W', 'at 70 K', 'at T', 'book W/m', 'book GW', 'plants W/m', 'plants GW'))
    rows = {}
    for track, shield, tx in (('casing 70 K', False, 1.0), ('A 50', False, 1.0), ('A 50', True, 1.0), ('A 30', False, 1.0), ('A 30', True, 1.0), ('A 30', True, 2.0), ('A 20', False, 1.0), ('A 20', True, 1.0), ('A 20', True, 2.0), ('A 20', True, 3.0)):
        qb = B['launch'][track]['W_m']
        o = cold_of(track, shield, tx, qb)
        T = o['T']
        pb = o['q70'] * ww(70.0, 'book') + (o['qT'] * ww(T, 'book') if T < 70 else 0.0)
        pp = o['q70'] * ww(70.0, 'plants 400') + (o['qT'] * ww(T, 'plants 400') if T < 70 else 0.0)
        name = '%s%s%s' % ('70 K, the casing\'s tape' if T >= 70 else 'tape A at %.0f K' % T, '' if T >= 70 else (', nitrogen shield' if shield else ', no shield'), '' if tx == 1.0 else ', %.0f x the tape' % tx)
        box = (MLI_WARM if (T >= 70 or shield) else MLI_DIRECT) * o['area']
        straps = o['q70'] + o['qT'] - box - o['leads'] - qb - (MLI_COLD * o['area'] if (shield and T < 70) else 0.0)
        rows[name] = dict(T=T, shield=shield, tx=tx, kg_t=o['kg_t'], m_track=o['m_track'], q70=o['q70'], qT=o['qT'], book_W=pb, book_GW=pb * L_RING / 1e9, plants_W=pp, plants_GW=pp * L_RING / 1e9, leads=o['leads'], I_turn=o['I_turn'],
                          ring=float(r37.ring_for(M_CASING0 + o['m_track'])['M_ring']))
        log('   %-34s | %8.0f %9.0f | %8.1f %8.1f %8.2f %8.4f | %8.1f %8.2f | %10.0f %10.1f | %10.0f %10.1f' % (name, o['kg_t'], o['m_track'], box, straps, o['leads'], qb, o['q70'], o['qT'], pb, pb * L_RING / 1e9, pp, pp * L_RING / 1e9))
    log('   (box: the insulation\'s leak; straps and leads as item 2; passes: Part B; "at 70 K" and "at T": the heat taken out at nitrogen\'s level and at the')
    log('   winding\'s own; then the compressor power by the book\'s rule and by the plants\' figures with the heat given up at 400 K.)')
    log('   The ring\'s own cold plant, by the book\'s rule: 3.5 kW on each meter, 156 GW.')
    log('   DOES THE HAND REASONING HOLD?  Yes.  Behind a shield at 70 K the insulation lets %.2f W/m2 through to the winding in place of %.1f, so the winding\'s' % (MLI_COLD, MLI_DIRECT))
    log('   own plant is left with the straps\' last stretch and the passes\' heat.  A cold track then costs about what a 70 K track costs for the leak, a')
    log('   little more for the cold end of the straps, and a great deal less tape.  With no shield a 20 K winding takes the whole leak at 20 K, at 6 times')
    log('   the price.')
    log()
    log('5. PAUL\'S MARGIN.  A winding at 20 or 30 K with more tape than the least.  For each: the share of its limit a tape works at when the length stands')
    log('   charged, the temperature at which it would begin to share its current with its copper, and the heat that takes it there (J/kg), beside what one')
    log('   pass at the release puts into the hottest bundle (Part B).')
    log('   %-22s %10s %10s | %10s %12s %14s | %14s %16s' % ('track', 'tape kg/m', 'track kg/m', 'share', 'shares at K', 'room J/kg', 'a pass J/kg', 'passes to fill'))
    marg = {}
    for track in ('A 50', 'A 30', 'A 20'):
        T = float(track.split()[1])
        d = carried(track=track)
        qk = B['res']['%s|flat' % track]['q_kg_max']
        for tx in (1.0, 2.0, 3.0):
            I = d['NI0'] / (d['nt'] * tx)
            Bf = max(d['Bt'], d['B0'])
            Ts = share_temp(I, Bf)
            room_j = sum(cp_tape(T + 0.5 + k_) for k_ in range(int(max(Ts - T, 0)))) if Ts > T else 0.0
            marg['%s|%.0f' % (track, tx)] = dict(kg_t=d['kg_t'] * tx, I=I, share=I / tape_a(T)(Bf), Ts=Ts, room=room_j, q=qk / tx)
            log('   %-22s %10.0f %10.0f | %10.2f %12.1f %14.0f | %14.3g %16.0f' % ('tape A at %.0f K, %.0f x' % (T, tx), d['kg_t'] * tx, d['kg_t'] * tx * EXTRA, I / tape_a(T)(Bf), Ts, room_j, qk / tx, room_j / max(qk / tx, 1e-12)))
    log('   (the least tape is sized at half of its limit with %.2f in hand on the pull, so it works at about %.2f of its limit.)  A pass warms the hottest' % (RATE, HALF / math.sqrt(RATE)))
    log('   bundle by less than a tenth of a kelvin, and there are 26 minutes or more between passes for the plant to take it out.  So a pass, a launch and a day')
    log('   of seven launches all stay inside the least tape\'s margin, at 20 K as well as at 30 K.  More tape than the least buys margin against things this')
    log('   round did not size (a fault, a length that loses its cooling), not against the passes.')
    log()
    best = 'tape A at 30 K, nitrogen shield'
    b = rows[best]; r70 = rows['70 K, the casing\'s tape']
    log('6. THE ONE TO CARRY: tape A at 30 K inside a shield cooled with nitrogen, the winding itself cooled with helium gas or with neon.  Track %.0f kg on each' % b['m_track'])
    log('   meter of ring, against %.0f kg at 70 K.  Compressor power %.2f kW on each meter and %.0f GW around the ring by the plants\' figures (%.1f kW and %.0f GW' % (r70['m_track'], b['plants_W'] / 1e3, b['plants_GW'], b['book_W'] / 1e3, b['book_GW']))
    log('   by the book\'s rule), against %.2f kW and %.0f GW (%.1f kW and %.0f GW) at 70 K.  At 20 K the tape is a third less again and the winding\'s own plant costs' % (r70['plants_W'] / 1e3, r70['plants_GW'], r70['book_W'] / 1e3, r70['book_GW']))
    log('   twice as much for each watt; hydrogen would do it, and there is little to choose.  At 50 K the tape is twice that of 30 K for the same power.')
    log('   The ring that carries it: %.0f Mt, against %.0f Mt with the 70 K track and 5,140 Mt with none.' % (b['ring'] / 1e9, r70['ring'] / 1e9))
    jsave(dict(rows=rows, margin=marg, best=best, ww={str(T): dict(book=ww(T, 'book'), p300=ww(T, 'plants 300'), p400=ww(T, 'plants 400')) for T in (70.0, 50.0, 30.0, 20.0)}), 'partC.json')
    log.close()


def f_peak(o):
    """The largest gap error of a run (m), when it came (s after the planned moment) and where."""
    s = o['series']
    k = int(np.nanargmax(s['err']))
    pa = o['peak_after']
    where = max(pa, key=lambda n_: pa[n_])
    return float(s['err'][k]), float(s['t'][k]), where


def f_first(o, lim):
    """The first time after the planned moment at which the gap error is over lim (m), or None."""
    s = o['series']
    i = np.nonzero((s['t'] >= -0.5) & (s['err'] > lim))[0]
    return float(s['t'][i[0]]) if i.size else None


def part_f():
    log = Log('partF_release.txt')
    have = {n_: pickle.load(open(os.path.join(FRUN, n_.replace(' ', '_').replace(',', '') + '.pkl'), 'rb')) for n_ in F_CASES
            if os.path.exists(os.path.join(FRUN, n_.replace(' ', '_').replace(',', '') + '.pkl'))}
    aR = a_at(U_REL)
    Fc = M_SC * aR
    log('Part F.  The release, and the cable\'s bearing.  SIM: round 35\'s fine model of the release (tools/round35_plan.release_case as it stands: 400 km of')
    log('casing and cable in 20 m pieces, the sled at 30 km/s), with the craft\'s hold given its own time and share (R7).  "The gap" is the gap of the casing\'s')
    log('own bearing on the cable, %.0f mm.  "Gap error" is how far it is from what the plan has for it.  The bearing\'s protection acts at %.0f mm.' % (GAP_CABLE * 1e3, GAP_PROTECT * 1e3))
    log()
    if 'planned' not in have:
        log('The release runs have not been made (part FRUN).'); log.close(); return
    P = have['planned']
    log('1. WHAT THE CABLE\'S BEARING SEES IN THE PLANNED RELEASE (the craft\'s pull %.0f MN, let go at once, at the moment and place the plan has).' % (-P['f_craft'] / 1e6))
    log('   %-42s %12s %12s' % ('largest gap error, mm', 'before', 'after'))
    for n_ in P['names']:
        log('   %-42s %12.2f %12.2f' % (n_, 1e3 * P['peak_before'][n_], 1e3 * P['peak_after'][n_]))
    pk = f_peak(P)
    log('   The largest anywhere is %.2f mm, %.1f %% of the %.0f mm at which the protection acts and %.1f %% of the gap.  Around the whole ring, round 35\'s ring model' % (pk[0] * 1e3, 100 * pk[0] / GAP_PROTECT, GAP_PROTECT * 1e3, 100 * pk[0] / GAP_CABLE))
    log('   has 1 to 2.5 mm for the same release when the ring has leaned into it for 30 to 45 minutes (not run again here).')
    log()
    log('2. HOW WRONG A RELEASE MAY BE.  Each of these is a run of its own unless it says "by adding": the plan is the same in all of them, and only what the')
    log('   craft\'s hold really does is changed.')
    log('   %-46s | %12s %10s %-40s | %10s %10s' % ('what the hold does', 'largest, mm', 'at, s', 'where', '5 mm at s', '15 mm at s'))
    res = {}

    def line(name, o, note=''):
        e, t_, wh = f_peak(o)
        t5, t15 = f_first(o, 0.005), f_first(o, GAP_PROTECT)
        res[name] = dict(e=e, t=t_, where=wh, t5=t5, t15=t15, stopped=o['stopped'])
        log('   %-46s | %12.2f %10.2f %-40s | %10s %10s%s' % (name, e * 1e3, t_, wh, '' if t5 is None else '%.2f' % t5, '' if t15 is None else '%.2f' % t15,
                                                         ('  (the run stopped at %.2f s: the gap was lost)' % o['stopped'] if o['stopped'] is not None else '') + note))
    line('as planned', P)
    for n_ in ('late 0.01 s', 'late 0.1 s', 'late 1 s', 'hold stays shut', 'half let go'):
        if n_ in have:
            line({'hold stays shut': 'the hold does not open at all', 'half let go': 'half of the craft let go'}.get(n_, 'let go ' + n_.replace('late ', '') + ' late'), have[n_])
    for n_ in ('tracks follow, plan 0.01 s off', 'tracks follow, plan 0.1 s off', 'tracks follow, plan 1 s off'):
        if n_ in have:
            line('let go ' + n_.split('plan ')[1].replace(' off', '') + ' late, the tracks following the craft', have[n_])
    # by adding: the craft's mass off, and parts let go, from the planned run and the run in which the hold stays shut
    if 'hold stays shut' in have:
        Fz = have['hold stays shut']
        e_p, e_f = res['as planned']['e'], f_peak(Fz)[0]
        log('   by adding (the model is a sum of parts while nothing is at a limit): a craft that is off by the share x gives at the most the planned run\'s')
        log('   error plus x times the sum of the two runs above; a hold that lets go only the share f gives at the most f times the planned run\'s error plus')
        log('   (1 - f) times the shut hold\'s.  The run "half of the craft let go" checks it: %.1f mm by adding, %.1f mm in the run.' % ((0.5 * e_p + 0.5 * e_f) * 1e3, res['half of the craft let go']['e'] * 1e3 if 'half of the craft let go' in res else float('nan')))
        for x in (0.01, 0.05, 0.20):
            e = e_p + x * (e_p + e_f)
            res['mass %.0f %%' % (100 * x)] = dict(e=e)
            log('   %-46s | %12.2f' % ('the craft %.0f %% heavier or lighter than planned' % (100 * x), e * 1e3))
        for f_ in (0.99, 0.9):
            e = f_ * e_p + (1 - f_) * e_f
            res['part %.0f %%' % (100 * f_)] = dict(e=e)
            log('   %-46s | %12.2f' % ('%.0f %% of the craft let go, the rest held' % (100 * f_), e * 1e3))
        unit = e_p + e_f
        log('   ("the tracks following the craft": the compensation tracks take the craft\'s push from what is really on the sled, and only the reference is on')
        log('   the clock.)  All of these peaks are within the 7.6 s after the planned moment that a run covers; the slow ones are still growing at its end.')
        log('   An early release is the same as a late one with the sign turned: for the time between the two moments the tracks pull as if the craft were')
        log('   there, or as if it were gone, and it is not so.')
        late = [(0.01, res.get('let go 0.01 s late')), (0.1, res.get('let go 0.1 s late')), (1.0, res.get('let go 1 s late'))]
        late = [(a_, b_['e']) for a_, b_ in late if b_]
        tol = {}
        for lim in (0.005, GAP_PROTECT):
            xs = [0.0] + [a_ for a_, _ in late]; ys = [res['as planned']['e']] + [b_ for _, b_ in late]
            t_ok = None
            for i_ in range(1, len(xs)):
                if ys[i_] > lim >= ys[i_ - 1]:
                    t_ok = xs[i_ - 1] + (xs[i_] - xs[i_ - 1]) * (lim - ys[i_ - 1]) / (ys[i_] - ys[i_ - 1])
            if t_ok is None and ys[-1] <= lim:
                t_ok = xs[-1]
            tol[lim] = t_ok
        res['tol'] = {str(k_): v for k_, v in tol.items()}
        x5 = (0.005 - res['as planned']['e']) / unit; x15 = (GAP_PROTECT - res['as planned']['e']) / unit
        log('   THE TOLERANCE.  In time: the gap error stays under 5 mm for a release that is off by up to %s, and under 15 mm up to %s (read between the runs).' % (
            'under 0.01 s' if tol[0.005] is None else '%.3f s' % tol[0.005], 'under 0.01 s' if tol[GAP_PROTECT] is None else '%.3f s' % tol[GAP_PROTECT]))
        log('   In the craft\'s mass, or in the share that is let go: under 5 mm for %.1f %% off, under 15 mm for %.1f %% off.' % (100 * x5, 100 * x15))
    log()
    log('3. EVERY WAY TO MAKE THE RELEASE GENTLE OR SAFE.')
    log('   (a) THE PLAN ALONE.  Item 1 and item 2: under a millimeter when it goes as planned, and the tolerance above when it does not.  The release has to be')
    log('       a commanded event, timed to the plan, and the craft\'s mass has to be known.  The load on the sled\'s bearing gives the mass for three hours.')
    log()
    log('   (b) PAUL\'S LINES ON SPOOLS, AS A SPREAD OF THE PULL, now as releases of their own (the plan made for the spread):')
    for n_ in ('spread 1 s, planned', 'spread 3 s, planned'):
        if n_ in have:
            e, t_, wh = f_peak(have[n_])
            res[n_] = dict(e=e, t=t_, where=wh)
            log('       %-28s largest gap error %.2f mm at %.2f s, %s.  (Round 43, by adding up: %s mm.)' % (n_, e * 1e3, t_, wh, '0.57' if '1 s' in n_ else '0.24'))
    log('       The spools, with looked-up figures.  Superconducting machines that have been BUILT AND TESTED give 0.5 kW for a kilogram (36.5 MW ship motor)')
    log('       to 8.8 kW (1.3 MW at 10,000 turns a minute); designs on paper give 16 to 40 (Haran et al. 2017; Jansen et al. 2019).  Round 43 took 20.')
    for Tt in (1.0, 3.0):
        Pk = Fc * aR * Tt * 2.0 / 27.0
        E = Fc * aR * Tt ** 2 / 24.0
        log('       A spread of %.0f s: peak %.1f GW, %.1f GJ.  Motors: %.0f t at 8.8 kW/kg, %.0f t at 25 kW/kg.  A friction brake of carbon at 1.64 MJ/kg (the limit for a' % (Tt, Pk / 1e9, E / 1e9, Pk / 8.8e3 / 1e3, Pk / 25e3 / 1e3))
        log('          brake that is used again, Bok 1973): %.1f t of carbon, which is also the heat store.' % (E / 1.64e6 / 1e3))
    log('       HOW LONG A SPREAD FOR A RELEASE WITH NO PREPARATION.  The preparation is the ring leaning into the release: its long shapes grow by e in 290 to')
    log('       1,000 s (round 35), which is why it takes 30 to 45 minutes.  A spread stands in for it only if it is as long.  The line paid out is a T^2 / 6:')
    log('       %.0f km for 60 s, %.0f thousand km for 30 minutes.  So a spread cannot stand in for the preparation.  The hand reasoning is right.' % (aR * 3600 / 6 / 1e3, aR * 1800.0 ** 2 / 6 / 1e6))
    log()
    A_line = Fc * 1.5 / 12.5e9
    log('   (c) THE SAME LINES AS A SECOND HOLD.  The spools stay locked.  Lines for 1.5 times the craft\'s %.0f MN at 12.5 GPa: %.0f cm2 of line, %.0f kg for each' % (Fc / 1e6, A_line * 1e4, A_line * 1700.0))
    log('       meter of their length [density 1,700 kg/m3 ASSUMED]; 5 m of them is %.1f t.  If the main hold lets go at the wrong moment the lines keep the craft' % (A_line * 1700.0 * 5 / 1e3))
    log('       on the sled, and nothing reaches the ring.  No power and no heat store.  It makes an EARLY release impossible.  It does not help a release that')
    if 'hold stays shut' in res or 'the hold does not open at all' in res:
        r_ = res.get('the hold does not open at all') or dict(e=float('nan'), stopped=None)
        log('       comes LATE or not at all: the plan then runs without the craft leaving, and that is the run "the hold does not open" above, %.0f mm%s.' % (r_['e'] * 1e3, ' and the gap lost' if r_['stopped'] is not None else ''))
    log('       So the two holds in a row guard against opening early, and each of them needs two openers side by side to guard against not opening.')
    log('       What the sled and the ring do when a release is called off in time: the sled is braked with the craft on it.  lsm_simulation.py brakes the')
    log('       empty sled only, so that was NOT RUN.')
    log()
    log('   (d) A RELEASE IN PARTS, some seconds apart (by adding up the planned run, each part with its own plan):')
    E0 = P['E'].astype(float); ts = P['ts']
    for n_parts, gap_s in ((2, 1.0), (4, 1.0), (4, 2.0), (8, 0.5)):
        sh = int(round(gap_s / 0.1))
        acc = np.zeros_like(E0)
        for i_ in range(n_parts):
            k_ = np.clip(np.arange(len(ts)) - i_ * sh, 0, len(ts) - 1)
            acc += E0[k_]
        e = float(np.abs(acc / n_parts).max())
        res['parts %d x %.1f' % (n_parts, gap_s)] = dict(e=e)
        log('       %d parts, %.1f s apart: largest gap error %.2f mm (one release: %.2f).  A part let go at the wrong moment does 1/%d of the harm of item 2.' % (n_parts, gap_s, e * 1e3, float(np.abs(E0).max()) * 1e3, n_parts))
    log('       It takes a craft that comes apart, or several craft on one sled, each with its own hold.  The whole pull is still lost within seconds, so')
    log('       the preparation is the same.')
    log()
    log('   (e) MORE REACH FOR WHAT ANSWERS ON THE RING, for a release with no plan at all.  Round 35\'s unplanned release: the tracks pull as if the craft')
    log('       were there until the controllers know, then bring the casing back with their rated force (574 kN/m for the pair).')
    for n_ in ('no plan, known after 100 ms', 'no plan, known after 10 ms', 'no plan, 10 ms, tracks 3 x', 'no plan, 10 ms, tracks 10 x', 'no plan, 1 ms, tracks 10 x'):
        if n_ in have:
            o = have[n_]
            e, t_, wh = f_peak(o)
            t15 = f_first(o, GAP_PROTECT)
            res[n_] = dict(e=e, t=t_, where=wh, t15=t15, stopped=o['stopped'])
            log('       %-30s largest gap error %8.1f mm at %.2f s, %s; over 15 mm from %s%s' % (n_, e * 1e3, t_, wh, 'never' if t15 is None else '%.2f s' % t15, '' if o['stopped'] is None else '; the run stopped at %.2f s' % o['stopped']))
    log('       The first 15 mm come from the craft\'s own passing: each meter of casing gets its push from the tracks for a craft that is no longer there,')
    log('       1.7 m/s, within a few milliseconds.  What stops that is knowing at once, not force.  What comes after is the ring\'s long shapes, and no force')
    log('       at the sled answers those (round 35: the lean takes 30 to 45 minutes).  The launch lines near the place of release were not run here.')
    log()
    log('4. MY READING is in the report.')
    jsave(res, 'partF.json')
    log.close()


# ----------------------------------------------------------------------------------------------------------------------
# PART G: one table
# ----------------------------------------------------------------------------------------------------------------------
def part_g():
    log = Log('partG_one_table.txt')
    A, C, E = jload('partA.json'), jload('partC.json'), jload('partE.json')
    c = carried()
    extra = (c['m_sled'] - 5.0) * ZONE
    Lr = r40.launch(U_REL, sled_kgm=M_REST + 5.0, extra_t=extra / 1e3, brake=True)
    sled = (M_REST + 5.0) * L_SLED + extra
    A42, D42 = jload('partA.json', r42.LOGS)['cases']['W35_15_70'], jload('partD.json', r42.LOGS)
    best = C['rows'][C['best']]; r70 = C['rows']['70 K, the casing\'s tape']
    log('Part G.  One table.  Kilograms on each meter; the craft of 5,000 t on 200 m at 30 km/s.  The cold is the compressor power for the track\'s own cold,')
    log('on each meter of ring and around the ring, by the plants\' looked-up figures and (in brackets) by the book\'s rule.')
    log()
    hdr = ('', 'track kg/m', 'ring kg/m', 'ring Mt', 'cold W/m', 'cold GW', 'under craft', 'loaded sled t', 'launch min', 'what holds the gap', 'run in time')
    log('   %-52s | %10s %10s %8s | %16s %14s | %11s %13s %10s | %-34s %-12s' % hdr)
    rows = []

    def row(name, track, cold_w, cold_gw, under, loaded, minutes, gap, run):
        rg = r37.ring_for(M_CASING0 + track)
        rows.append(dict(name=name, track=track, m_ring=float(rg['m_ring']), M_ring=float(rg['M_ring']), cold_w=cold_w, cold_gw=cold_gw, under=under, loaded=loaded, minutes=minutes, gap=gap, run=run))
        log('   %-52s | %10.0f %10.0f %8.0f | %16s %14s | %11.0f %13.0f %10.1f | %-34s %-12s' % (name, track, rg['m_ring'], rg['M_ring'] / 1e9, cold_w, cold_gw, under, loaded / 1e3, minutes, gap, run))
    row('Paul\'s fed floor, lengths closed, winding at 30 K', best['m_track'], '%.0f (%.0f)' % (best['plants_W'], best['book_W']), '%.0f (%.0f)' % (best['plants_GW'], best['book_GW']), c['m_sled'], sled + M_SC, Lr['minutes'],
        'itself, at every speed', 'yes (Part D)')
    row('the same, winding at 70 K', r70['m_track'], '%.0f (%.0f)' % (r70['plants_W'], r70['book_W']), '%.0f (%.0f)' % (r70['plants_GW'], r70['book_GW']), c['m_sled'], sled + M_SC, Lr['minutes'],
        'itself, at every speed', 'yes (Part D)')
    row('mixed: aluminium ladders, a fed floor to load', 21.2, 'none', 'none', E['m_lad'] + E['fl']['m_sled'], E['loaded'], E['minutes'], 'itself (the ladders are a spring)', 'the hand-over (Part E)')
    row('round 42 A: attraction to a steel rail', A42['rail_wide'], 'none', 'none', A42['m_zone'], A42['loaded'], A42['minutes'], 'a control on the sled, 3 ms', 'yes (round 40)')
    log('   (ring: the whole ring that carries a 12,000 kg/m casing and this track; with no track 115,569 kg/m and 5,140 Mt.  The sled\'s own cold is carried on')
    log('   the sled and is not in the table.  The mixed arrangement\'s floor is cold over %.1f km at each loading place only.)' % (E['floor_len'] / 1e3))
    log()
    log('   The sled for Paul\'s floor: magnets %.0f kg/m under the craft (%.0f t), sled %.0f t, loaded %.0f t; launch %.1f min, braking %.1f min (SIM) [%s].' % (
        c['m_sled'], c['m_sled'] * ZONE / 1e3, sled / 1e3, (sled + M_SC) / 1e3, Lr['minutes'], Lr['b_min'], Lr['log']))
    jsave(dict(rows=rows, sled=sled, loaded=sled + M_SC, minutes=Lr['minutes'], b_min=Lr['b_min']), 'partG.json')
    log.close()


PARTS = dict(A=part_a, BRUN=part_brun, B=part_b, C=part_c, DRUN=part_drun, D=part_d, E=part_e, FRUN=part_frun, F=part_f, G=part_g)


def main():
    todo = [a.upper() for a in sys.argv[1:]] or [p for p in PARTS if len(p) == 1]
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
