#!/usr/bin/env python3
"""
Round 50: the null-flux ladder at a margin of 1.5 to 2.0 on the Theva AP tape, with round 45's changes in.
Book: Orbital Ring Engineering, Volume III (a study; no default is changed, the book is not edited).
Run: python tools/round50_ladder_margin.py [part ...]
     parts: CHK A B C D L KEY (default: all, in that order; each long result is kept under runs/round50_logs/ and read
     again by a second run)
The tape part of the round (the measured tapes, their checks and the table of the best tape) is tools/tapes_measured.py.

Brief: Vol_III/Claude_Code_instructions_round50_ladder_margin_2026-12-16.md.
Report: docs/round50_ladder_margin_2026-12.md.  Formulas: docs/round50_derivations_2026-12.md (M1 to M9).
Logs: runs/round50_logs/.

It uses the earlier rounds' tools as they stand:
  round 42 (tools/round42_sled_ems_eds.py)        design(): the sizing of the ladder's magnets; magnet_peak's geometry; b_seg
  round 45 (tools/round45_ladder_check.py)        the ladder wave by wave (fill_ladder, offset_for, strand_heat), e_run()
  round 45 (tools/round45_cold_and_heaviest.py)   heat_in(): the heat into the cold; the looked-up hydrogen and nitrogen
  round 40 (tools/round40_sled_rail_options.py)   launch(): one run of lsm_simulation.py
A margin, a tape or a layout is passed as an argument.  Where an earlier tool reads a module value (round 42's RATIO,
round 45's kept design and curve, round 40's log folder) it is set inside try/finally and put back.
Every launch is a run of lsm_simulation.py.  One process; nothing runs in parallel.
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

import round45_ladder_check as r45
import round45_cold_and_heaviest as cold
import tapes_measured as tm

r44, r43, r42, r40, r37 = r45.r44, r45.r43, r45.r42, r45.r40, r45.r37
LOGS = os.path.join(ROOT, 'runs', 'round50_logs')
os.makedirs(LOGS, exist_ok=True)
MU0, G0 = r45.MU0, r45.G0
M_SC, L_SLED, M_REST, L_CRAFT, ZONE, U_REL = r45.M_SC, r45.L_SLED, r45.M_REST, r45.L_CRAFT, r45.ZONE, r45.U_REL
AL = r42.AL
RAIL = 2 * r42.D_AC             # m2: rails of twice round 42's section, 1,000 mm2 (round 45 Part C)
T_OP = 20.0                     # K: hydrogen
MARGINS = (1.5, 1.75, 2.0)
HEIGHTS = (0.5, 0.8)
WALLS = (2, 4)
H_EXTRA = 1.0                   # m: a third height, tried for the Theva AP tape with two walls
DECK_CLEAR = r45.H_FOOT + 0.5 * r42.D_HC * r42.D_HM - 0.5 * r42.D_HM      # m: the magnets' lower edge above the deck in round 42's layout (0.175 m), kept for taller magnets [ASSUMED]
CARRY = dict(tape='theva_ap', margin=2.0, hm=0.8, n_fin=2)                  # the row that is carried (see the report's reading)


class Log(r37.Log):
    def __init__(self, name):
        self.path = os.path.join(LOGS, name)
        self.f = open(self.path, 'w', encoding='utf-8')
        self('%s   (tools/round50_ladder_margin.py, %s)' % (name, time.strftime('%Y-%m-%d %H:%M')))


def jsave(obj, name):
    json.dump(obj, open(os.path.join(LOGS, name), 'w'), indent=1, default=float)


def jload(name, folder=None):
    return json.load(open(os.path.join(folder or LOGS, name)))


_KEEP_FILE = os.path.join(LOGS, 'kept_results.json')
_KEPT = json.load(open(_KEEP_FILE)) if os.path.exists(_KEEP_FILE) else {}


def kept(key, fn):
    """A long result, made once and kept as json."""
    if key not in _KEPT:
        t0 = time.time()
        _KEPT[key] = fn()
        json.dump(_KEPT, open(_KEEP_FILE, 'w'), default=float)
        print('   [made %s in %.0f s]' % (key, time.time() - t0), flush=True)
    return _KEPT[key]


# ----------------------------------------------------------------------------------------------------------------------
# The tapes
# ----------------------------------------------------------------------------------------------------------------------
class Scaled:
    """A tape whose limit is k times another's at every field (used to size with the field's real direction, M3)."""

    def __init__(self, base, k):
        self.base, self.k = base, k

    def __call__(self, B):
        return self.k * self.base(B)

    def name(self):
        return self.base.name()


def tape_of(tape, T, src):
    if tape == 'tapeA':
        return r42.SST_20
    if tape == 'tapeB':
        return r42.FF_20
    return tm.tape12(tape, T, None, src)


TAPE_NAMES = {'theva_ap': 'Theva AP', 'faraday_ybco': 'Faraday Factory YBCO', 'superpower_hm': 'SuperPower HM', 'tapeA': 'round 45\'s tape A', 'tapeB': 'round 45\'s tape B',
              'eastsuper_mf': 'Eastsuper MF'}


# ----------------------------------------------------------------------------------------------------------------------
# Round 42's sizing at a margin (its own design(), with its rule for the margin set for the call and put back)
# ----------------------------------------------------------------------------------------------------------------------
def design_at(tape, margin, **kw):
    keep = r42.RATIO
    try:
        r42.RATIO = margin
        return r42.design(tape, **kw)
    finally:
        r42.RATIO = keep


def keepd(d):
    return None if d is None else {k: (float(v) if isinstance(v, (float, np.floating)) else v) for k, v in d.items() if k not in ('T', 'zs', 'L')}


def track_of(d):
    """The Track of a kept design (round 42's wall() with the design's own numbers)."""
    T = r42.wall(d['NI'], d['clear'], d['hm'], d['tau'], d['ac'], d['wm'], AL, r42.D_PER_POLE, 2, True, d['wmy'], r42.D_HC, r42.D_KIND, r42.D_AR)
    T.NI = d['NI']
    return T


# ----------------------------------------------------------------------------------------------------------------------
# The field in the winding as a vector, and the tape's limit with the field's real direction (M2, M3)
# ----------------------------------------------------------------------------------------------------------------------
def winding_field(T, wm, wmy, NI, n_p=6, n_y=4, m_range=3):
    """The field (T, three parts) at the same places of one magnet's winding that round 42's magnet_peak looks at: the
    middle of each long bar and of the upright bar, across the winding's section.  Returns the places, the field there,
    and for each place which bar it is on ('long': the current runs along the track, x; 'upright': along the wall's
    height, z).  Round 42's own filaments and rows; its largest size is round 42's B_peak."""
    tau, lm, gy, parts = T.tau, T.lm, T.gy, T.parts
    op = ((np.arange(n_p) + 0.5) / n_p - 0.5) * wm
    oy = ((np.arange(n_y) + 0.5) / n_y - 0.5) * wmy
    cp = np.linspace(-wm / 2, wm / 2, n_p + 1); cy = np.linspace(-wmy / 2, wmy / 2, n_y + 1)
    pts, kinds, where = [], [], []
    for ps, pz, ph in parts:
        for q in cp:
            for y in cy:
                pts.append([0.0, y, pz + ph / 2 + q]); kinds.append('long'); where.append((q, y))
        for q in cp:
            for y in cy:
                pts.append([0.0, y, pz - ph / 2 + q]); kinds.append('long'); where.append((q, y))
        for q in cp:
            for y in cy:
                pts.append([lm / 2 + q, y, pz]); kinds.append('upright'); where.append((q, y))
    P = np.array(pts)
    Bt = np.zeros_like(P)
    for y_row in (0.0, 2.0 * gy):
        for m in range(-m_range, m_range + 1):
            sg = 1.0 if m % 2 == 0 else -1.0
            for ps, pz, ph in parts:
                for q in op:
                    hl, hh = lm / 2 + q, ph / 2 + q
                    for y in oy:
                        c = [np.array([m * tau - hl, y_row + y, pz - hh]), np.array([m * tau + hl, y_row + y, pz - hh]), np.array([m * tau + hl, y_row + y, pz + hh]),
                             np.array([m * tau - hl, y_row + y, pz + hh])]
                        for a_ in range(4):
                            Bt += sg * ps * (NI / (n_p * n_y)) * r42.b_seg(P, c[a_], c[(a_ + 1) % 4])
    return P, Bt, kinds, where


def directions(T, wm, wmy, NI):
    """For each place of winding_field: the field's size, its angle to the tape's normal in the plane across the current
    (degrees, 0 = across the tape, 90 = along its face), and its part along the current.
    How the tape lies (M2): the winding is a flat coil wound around the axis that points through the wall (y).  A tape
    can only be bent the easy way, about its width, so its width lies along y and its face looks along the coil's
    radius: z on a long bar, x on an upright bar."""
    P, B, kinds, where = winding_field(T, wm, wmy, NI)
    mag = np.linalg.norm(B, axis=-1)
    out = []
    for i in range(len(P)):
        if kinds[i] == 'long':
            perp, par, along = B[i, 2], B[i, 1], B[i, 0]
        else:
            perp, par, along = B[i, 0], B[i, 1], B[i, 2]
        out.append((float(mag[i]), float(math.degrees(math.atan2(abs(par), abs(perp)))), float(along), kinds[i], where[i][0], where[i][1]))
    return out


def real_limit(tape, T, src, pts, base):
    """The tape's limit (A for 12 mm) with the field's real direction: the least, over the places in the winding, of the
    tape's current at that place's field and angle.  A Theva tape is not the same on the two sides of its normal and
    both signs occur in a winding, so the lower of the two is taken.  Returns the limit and the place that sets it."""
    best = None
    for mag, ang, along, kind, q, y in pts:
        v = [tm.ic_cm(tape, T, mag, a, src) for a in (ang, 180.0 - ang)]
        if not all(x == x for x in v):
            # beyond every source at this place: the angle's share at the source's last field, on the lowest-angle curve
            bt = base.top()
            w = [tm.ic_cm(tape, T, bt, a, src) for a in (ang, 180.0 - ang)]
            v = [x / tm.ic_cm(tape, T, bt, None, src) * base(mag) / 1.2 for x in w]
        ic = 1.2 * min(v)
        if best is None or ic < best[0]:
            best = (ic, mag, ang, kind, q, y)
    return best


# ----------------------------------------------------------------------------------------------------------------------
# One layout, sized and carried through: magnets, ladder, track, launch (M1, M4 to M6)
# ----------------------------------------------------------------------------------------------------------------------
def wall_for(d, PF, hm, n_fin):
    """The glass wall of one layout, sized as round 45 Part A sizes it: against buckling below the lower rail with twice
    the peak load in hand (Euler, held at the foot and free above), and for the pull at a quarter of the glass's
    strength; the thicker of the two.  Returns thickness, free height, height, and kg on a meter of ring (all walls)."""
    hc = r42.D_HC * hm
    h_foot = DECK_CLEAR + 0.5 * hm - 0.5 * hc
    wgt = (M_SC / L_CRAFT + M_REST + d['m_mag']) * r40.a_rest()
    t_bk = (2 * PF * wgt / n_fin * 12 * (2 * h_foot) ** 2 / (math.pi ** 2 * r45.GL_E)) ** (1.0 / 3)
    t_pull = PF * d['load'] / n_fin / (r45.GL_SHARE * r45.GL_TENS)
    t = max(t_bk, t_pull)
    return dict(t=t, t_bk=t_bk, t_pull=t_pull, h_foot=h_foot, height=h_foot + hc, kgm=n_fin * (h_foot + hc) * t * r45.GL_DENS, wgt=wgt)


def offset_at(Lf, v, load_wall, hi, n_poles=12):
    """The offset at which one wall's ladder pushes back with load_wall (N on each meter under the magnets): round 45's
    offset_for(), which looks up to 74 mm, with the upper end set to the offset of this layout's greatest push (taller
    magnets ride further out than 74 mm)."""
    lo = 0.0
    if Lf.solve(v, hi, n_poles)['Fz'] / (n_poles * Lf.T.tau) < load_wall:
        return None
    for _ in range(30):
        mid = 0.5 * (lo + hi)
        if Lf.solve(v, mid, n_poles)['Fz'] / (n_poles * Lf.T.tau) < load_wall:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def ladder_at_release(d, n_fin, length):
    """This layout's ladder under these magnets at the release, by round 45's second method (as its heat_for does it)."""
    T = track_of(d)
    Lt = r45.fill_ladder(T, 1 << 12)
    z = offset_at(Lt, U_REL, d['load'] / n_fin, d['z_peak'])
    if z is None:
        return None
    o = Lt.solve(U_REL, z, 12)
    cv = AL['dens'] * AL['c']
    k_ = length / o['L_row'] / cv
    pr, pg = r45.strand_heat(T, r45.STRAND, U_REL)
    return dict(z=z, I_rail=o['I_rail'], I_rung=o['I_rung'], I_rail_max=o['I_rail_max'], PF=r45.peak_factor(o), rail_load=float(o['e_rail'].max() * k_), rung_load=float(o['e_rung'].max() * k_),
                rail_eddy=pr * length / U_REL / cv, rung_eddy=pg * length / U_REL / cv, drag=n_fin * o['drag'] / o['L_row'] * length,
                strand_drag=n_fin * (pr * 2 * T.ac + pg * T.ar * T.hc / T.pitch) / U_REL * length, gy=T.gy, hc=T.hc, coil_kgm=d['coil_kgm'])


def launch(sled_kgm, extra_t, brake=False):
    """One run of lsm_simulation.py through round 40's launch(), kept under this round's logs."""
    keep = r40.LOGS
    try:
        r40.LOGS = LOGS
        L = r40.launch(U_REL, sled_kgm=sled_kgm, extra_t=extra_t, brake=brake)
    finally:
        r40.LOGS = keep
    return {k: v for k, v in L.items() if not k.startswith('s_')}


def craft_design(tape, src, margin, hm, n_fin, T, k=1.0):
    """Round 42's design() for the magnets under the spacecraft, kept.  k: the tape's limit times k (M3)."""
    def make():
        base = tape_of(tape, T, src)
        return keepd(design_at(base if k == 1.0 else Scaled(base, k), margin, ac=RAIL, hm=hm, n_fin=n_fin))
    return kept('design|%s|%s|%.2f|%.1f|%d|%g|%.3f' % (tape, src, margin, hm, n_fin, T, k), make)


def rest_design(tape, src, margin, hm, n_fin, T):
    """Round 42's design() for the magnets along the rest of the sled (the sled's own 355 kg on a meter), kept.  Their
    field is a few tesla, inside every tape's data, so the source beyond the data does not matter to them."""
    def make():
        return keepd(design_at(tape_of(tape, T, src), margin, ac=RAIL, hm=hm, n_fin=n_fin, load_kgm=r42.M_SLED_REST))
    return kept('rest|%s|%s|%.2f|%.1f|%d|%g' % (tape, 'slope' if src == 'slope' else 'any', margin, hm, n_fin, T), make)


def layout(tape, src='design', sizing='lowest', margin=1.5, hm=0.5, n_fin=2, T=T_OP, rest_margin=None, brake=False):
    """One row: the magnets under the spacecraft and along the rest of the sled, the ladder at the release, the track,
    and the launch.  sizing 'lowest': the tape's lowest value over the angles at the largest field in the winding.
    sizing 'real': the field's real direction at each place of the winding (M3)."""
    rest_margin = margin if rest_margin is None else rest_margin
    key = '%s|%s|%s|%.2f|%.1f|%d|%g|%.2f' % (tape, src, sizing, margin, hm, n_fin, T, rest_margin)

    def make():
        base = tape_of(tape, T, src)
        d = craft_design(tape, src, margin, hm, n_fin, T)
        if d is None:
            return dict(closes=False)
        out = dict(closes=True)
        k_fac, iters = 1.0, 0
        if sizing == 'real':
            for iters in range(1, 6):
                lim = real_limit(tape, T, src, directions(track_of(d), d['wm'], d['wmy'], d['NI']), base)
                k_new = round(lim[0] / base(d['B_peak']), 3)
                if abs(k_new / k_fac - 1) < 0.004:
                    break
                k_fac = k_new
                d2 = craft_design(tape, src, margin, hm, n_fin, T, k_fac)
                if d2 is None:
                    break
                d = d2
        pts = directions(track_of(d), d['wm'], d['wmy'], d['NI']) if tape not in ('tapeA', 'tapeB') else None
        if pts is not None:
            lim = real_limit(tape, T, src, pts, base)
            pk = max(pts, key=lambda q: q[0])
            out.update(real_limit=lim[0], real_at=lim[1:], real_over_lowest=lim[0] / base(d['B_peak']), peak_angle=pk[1], peak_kind=pk[3], peak_where=(pk[4], pk[5]), map_peak=pk[0],
                       k_used=k_fac, iters=iters, share_real=r42.HALF * d['Ic'] / lim[0], lowest_at_peak=base(d['B_peak']))
        dk = d
        out['d'] = dk
        out['status'] = base.status(d['B_peak']) if hasattr(base, 'status') else 'round 42\'s table (database to 8 T, one point at 19 T)'
        out['inside'] = bool(tm.inside(tape, T, d['B_peak'])) if tape in tm.TAPES else None
        # the rest of the sled, on the same tape at its lowest value over the angles
        db = rest_design(tape, src, rest_margin, hm, n_fin, T)
        out['db'] = db
        if db is None:
            return out
        c = ladder_at_release(dk, n_fin, ZONE); r = ladder_at_release(out['db'], n_fin, L_SLED - ZONE)
        out['craft'], out['rest'] = c, r
        if c is None or r is None:
            return out
        lap_load, _ = r42.lap_sum(2.0, -1.0); lap_eddy, _ = r42.lap_sum(0.0, 1.0)
        out.update(rail_pass=c['rail_load'] + c['rail_eddy'] + r['rail_load'] + r['rail_eddy'], rung_pass=c['rung_load'] + c['rung_eddy'] + r['rung_load'] + r['rung_eddy'],
                   rail_launch=(c['rail_load'] + r['rail_load']) * lap_load + (c['rail_eddy'] + r['rail_eddy']) * lap_eddy,
                   rung_launch=(c['rung_load'] + r['rung_load']) * lap_load + (c['rung_eddy'] + r['rung_eddy']) * lap_eddy,
                   drag_all=c['drag'] + c['strand_drag'] + r['drag'] + r['strand_drag'])
        w = wall_for(dk, c['PF'], hm, n_fin)
        out['wall'] = w
        out['track'] = dk['coil_kgm'] * (1 + r45.POT) + w['kgm']
        # the field that the ladder's own current puts back on the nearest tape (round 45 Part D item 2's formula)
        dist = c['gy'] - dk['wmy'] / 2
        out['B_back'] = MU0 * c['I_rail_max'] / (2 * math.pi * dist)
        sled_kgm = M_REST + db['m_mag']; extra = (d['m_mag'] - db['m_mag']) * ZONE
        out.update(sled_kgm=sled_kgm, extra=extra, loaded=sled_kgm * L_SLED + extra + M_SC)
        return out

    row = kept(key, make)
    if row.get('closes') and row.get('db') and 'sled_kgm' in row:
        L = kept('launch|%d|%d|%d' % (round(row['sled_kgm']), round(row['extra'] / 1e3), int(brake)), lambda: launch(row['sled_kgm'], row['extra'] / 1e3, brake))
        row = dict(row, launch=L)
    return row


def cells(row):
    """A row's figures as the table prints them."""
    d = row['d']
    c = row.get('craft')
    L = row.get('launch')
    return dict(NI=d['NI'] / 1e6, B=d['B_peak'], km=d['tape_km'] * ZONE, mag=d['m_mag'], track=row.get('track', float('nan')), wall_mm=row['wall']['t'] * 1e3 if 'wall' in row else float('nan'),
                loaded=row.get('loaded', float('nan')) / 1e3, minutes=L['minutes'] if L else float('nan'), z=c['z'] * 1e3 if c else float('nan'), I=c['I_rail'] / 1e3 if c else float('nan'),
                drag=row.get('drag_all', float('nan')) / 1e3, pass_K=max(row.get('rail_pass', float('nan')), row.get('rung_pass', float('nan'))),
                launch_K=max(row.get('rail_launch', float('nan')), row.get('rung_launch', float('nan'))), A_tape=r42.HALF * d['Ic'], wm=d['wm'] * 1e3, wmy=d['wmy'] * 1e3)


HEAD = ('   %-44s | %5s %5s %-9s | %7s %6s | %5s %5s | %7s %6s | %5s %5s %6s %5s %5s' % ('', 'MA-', 'field', 'inside', 'tape', 'magn.', 'wall', 'track', 'loaded', 'launch', 'rides', 'rail', 'drag', 'pass', 'lau.'),
        '   %-44s | %5s %5s %-9s | %7s %6s | %5s %5s | %7s %6s | %5s %5s %6s %5s %5s' % ('', 'turns', 'T', 'the data', 'km', 'kg/m', 'mm', 'kg/m', 't', 'min', 'mm', 'kA', 'kN', 'K', 'K'))


def line(log, name, row, mark=''):
    if not row.get('closes'):
        log('   %-44s | the winding outgrows the magnet: this tape does not make this magnet' % name); return
    if 'sled_kgm' not in row:
        log('   %-44s | %5.2f %5.1f | magnets %.0f kg/m; the ladder cannot be carried through (%s)' % (name, row['d']['NI'] / 1e6, row['d']['B_peak'], row['d']['m_mag'],
                                                                                         'the rest of the sled does not close' if not row.get('db') else 'no offset holds the load')); return
    q = cells(row)
    ins = {True: 'yes', False: 'NO', None: 'table'}[row.get('inside')]
    log('   %-44s | %5.2f %5.1f %-9s | %7.0f %6.0f | %5.1f %5.0f | %7.0f %6.1f | %5.1f %5.0f %6.0f %5.1f %5.1f %s' % (
        name, q['NI'], q['B'], ins, q['km'], q['mag'], q['wall_mm'], q['track'], q['loaded'], q['minutes'], q['z'], q['I'], q['drag'], q['pass_K'], q['launch_K'], mark))


# ----------------------------------------------------------------------------------------------------------------------
# PART CHK
# ----------------------------------------------------------------------------------------------------------------------
def part_chk():
    log = Log('partCHK_checks.txt')
    ok = []

    def must(name, cond, detail=''):
        ok.append(bool(cond))
        log('   %-78s %s %s' % (name, 'PASS' if cond else 'FAIL', detail))

    log('Part CHK.  The checks of this round\'s tool, each on a case with a known answer.')
    log()
    log('1. ROUND 45\'S OWN ROW (Part G: tape A at 20 K, a margin of 1.5, rails of 1,000 mm2, the rest of the sled\'s magnets at round 42\'s 1.25), made again by this')
    log('   tool\'s own path, with a fresh run of lsm_simulation.py:')
    row = layout('tapeA', margin=1.5, rest_margin=1.25)
    q = cells(row)
    log('   magnets %.0f kg on each meter under the spacecraft, %.1f T, %.2f MA-turns; loaded sled %.0f t; launch %.1f min   [%s]' % (q['mag'], q['B'], q['NI'], q['loaded'], q['minutes'], row['launch']['log']))
    must('round 45: 1,068 kg/m, 10.9 T, 9,094 t, 168.3 min', abs(q['mag'] - 1068) < 0.6 and abs(q['B'] - 10.9) < 0.05 and abs(q['loaded'] - 9094) < 0.6 and abs(q['minutes'] - 168.3) < 0.06)
    log()
    log('2. THE HEAT AND THE DRAG.  Round 45\'s heat_for() for rails of 1,000 mm2 (tape A, margin 1.25 under the spacecraft and along the rest), against this tool\'s')
    log('   layout() for the same case:')
    H2 = jload('heat_for.json', r45.LOGS)['%g' % RAIL]
    row = layout('tapeA', margin=1.25, rest_margin=1.25)
    for nm in ('rail_pass', 'rung_pass', 'rail_launch', 'rung_launch', 'drag_all'):
        log('      %-12s round 45 %10.2f, this tool %10.2f' % (nm, H2[nm], row[nm]))
    must('the four warmings and the drag agree to 1 part in 1,000', all(abs(row[nm] / H2[nm] - 1) < 1e-3 for nm in ('rail_pass', 'rung_pass', 'rail_launch', 'rung_launch', 'drag_all')))
    log()
    log('3. THE FIELD IN THE WINDING AS A VECTOR.  This tool\'s winding_field() against round 42\'s magnet_peak() (which gives the largest size only):')
    d = row['d']
    pts = directions(track_of(d), d['wm'], d['wmy'], d['NI'])
    pk = max(pts, key=lambda p: p[0])
    log('      largest field: round 42 %.4f T, this tool %.4f T.' % (d['B_peak'], pk[0]))
    must('the two largest fields are the same', abs(pk[0] / d['B_peak'] - 1) < 1e-9)
    log('      WHERE IT IS.  On %s bar, at the winding\'s %s edge (%.0f mm from the middle of its width) and %.0f mm from the middle of its thickness, and it makes' % (
        'a long' if pk[3] == 'long' else 'the upright', 'inner' if pk[4] < 0 else 'outer', pk[4] * 1e3, pk[5] * 1e3))
    log('      %.0f degrees with the tape\'s normal: the largest field runs ALONG the tape\'s face, through the coil\'s opening, as in any coil.' % pk[1])
    must('the largest field is at the inner edge, mid-thickness, within 10 degrees of the tape\'s face', pk[1] > 80.0 and abs(pk[5]) < 1e-9 and abs(abs(pk[4]) - d['wm'] / 2) < 1e-9)
    # a long straight bar of the winding's section, by hand (M8): at the middle of its wide face the field runs along the face, which is across the tape
    J = d['NI'] / (d['wm'] * d['wmy'])
    b_face = MU0 * J / (2 * math.pi) * (2 * d['wmy'] * math.atan(d['wm'] / (2 * d['wmy'])) + d['wm'] / 2 * math.log(1 + (2 * d['wmy'] / d['wm']) ** 2))
    face = [p_ for p_ in pts if p_[3] == 'long' and abs(p_[4]) < 1e-9 and abs(abs(p_[5]) - d['wmy'] / 2) < 1e-9]
    log('      THE FIELD ACROSS THE TAPE.  A single long straight bar of this section alone has, at the middle of its wide face, %.2f T along the face (M8), which is' % b_face)
    log('      across the tape.  The winding has there, on its four long bars and two faces: ' + ', '.join('%.2f T at %.0f deg' % (p_[0], p_[1]) for p_ in face) + '.')
    must('at the middle of a wide face the field is within 40 degrees of the tape\'s normal, and 0.9 to 1.5 of a lone bar\'s', all(p_[1] < 40.0 and 0.9 < p_[0] / b_face < 1.5 for p_ in face))
    log()
    log('4. THE WALL.  Round 45 Part A\'s wall (round 42\'s magnets of 683 kg/m, load factor along the track %.2f): %.1f mm and %.1f kg/m.  This tool\'s wall_for() on the' % (
        jload('partA.json', r45.LOGS)['PF'], jload('partA.json', r45.LOGS)['t_wall'] * 1e3, jload('partA.json', r45.LOGS)['wall_kgm']))
    A45 = jload('partA.json', r45.LOGS)
    D42 = jload('partD.json', r42.LOGS)['designs']['carry']
    w = wall_for(dict(m_mag=D42['m_mag'], load=D42['load']), A45['PF'], 0.5, 2)
    log('   same magnets and factor: %.1f mm and %.1f kg/m (free height %.3f m, wall %.3f m high).' % (w['t'] * 1e3, w['kgm'], w['h_foot'], w['height']))
    must('the wall is round 45\'s', abs(w['t'] / A45['t_wall'] - 1) < 1e-6 and abs(w['kgm'] / A45['wall_kgm'] - 1) < 1e-6)
    log()
    log('5. THE HYDROGEN.  Round 45 Part F item 2, case c (a shield cooled with nitrogen): %.3f t of hydrogen and %.2f t of nitrogen.  The same from its heat_in(),' % (
        jload('partF2.json', r45.LOGS)['cases']['c']['h2'] / 1e3, jload('partF2.json', r45.LOGS)['cases']['c']['n2'] / 1e3))
    F2 = jload('partF2.json', r45.LOGS)
    dd, ddb = kept('r42_carry', lambda: [keepd(r42.design(r42.SST_20)), keepd(r42.design(r42.SST_20, load_kgm=M_REST))])
    hy = hydrogen(dd, ddb, 1.25, F2['t_run'])
    log('   called by this tool on round 42\'s design with the same %.0f minutes: %.3f t and %.2f t.' % (F2['t_run'] / 60, hy['c']['h2'] / 1e3, hy['c']['n2'] / 1e3))
    must('44 kg of hydrogen and 1.75 t of nitrogen', abs(hy['c']['h2'] / F2['cases']['c']['h2'] - 1) < 1e-6 and abs(hy['c']['n2'] / F2['cases']['c']['n2'] - 1) < 1e-6)
    log()
    log('6. THE RUN IN TIME.  Round 45 Part E, still walls and a steady load, largest offset: %.1f, %.1f and %.1f mm at margins of 1.25, 1.5 and 2.0.  Its e_run() with' % tuple(
        jload('partE.json', r45.LOGS)['still walls, steady load|%.2f' % m]['worst'] * 1e3 for m in (1.25, 1.5, 2.0)))
    log('   this tool\'s own curve and design put in its place for round 42\'s design (the way Part B below runs each layout):')
    E45 = jload('partE.json', r45.LOGS)
    cv = curve_for('r42_carry', dd)
    got = []
    for m in (1.25, 1.5, 2.0):
        r_ = run_e(dd, cv, m, dict(waves=()))
        got.append(r_['worst'] * 1e3)
    log('   %.1f, %.1f and %.1f mm.  The same with walls waving 3 mm at the bounce\'s own length at 1.5: %.1f mm (round 45: %.1f).' % (
        got[0], got[1], got[2], run_e(dd, cv, 1.5, dict())['worst'] * 1e3, E45['walls waving 3 mm at the bounce\'s own length|1.50']['worst'] * 1e3))
    must('the three offsets agree with round 45 to 0.2 mm', all(abs(g - E45['still walls, steady load|%.2f' % m]['worst'] * 1e3) < 0.2 for g, m in zip(got, (1.25, 1.5, 2.0))))
    log()
    log('7. TAPES.  The module\'s Shanghai Superconductor and Faraday Factory samples against the points round 42 took from the same database by hand:')
    log('      tape A at 5 and 8 T: %.1f and %.1f A for 12 mm; module (shanghai_hflt, field across the tape): %.1f and %.1f' % (r42.SST_20(5.0), r42.SST_20(8.0), 1.2 * tm.ic_cm('shanghai_hflt', 20, 5.0, 0.0),
                                                                                                                         1.2 * tm.ic_cm('shanghai_hflt', 20, 8.0, 0.0)))
    log('      tape B at 5 and 8 T: %.1f and %.1f A for 12 mm; module (faraday_ybco, lowest over the angles): %.1f and %.1f' % (r42.FF_20(5.0), r42.FF_20(8.0), 1.2 * tm.ic_cm('faraday_ybco', 20, 5.0),
                                                                                                                         1.2 * tm.ic_cm('faraday_ybco', 20, 8.0)))
    must('they are the same points', abs(r42.SST_20(8.0) - 1.2 * tm.ic_cm('shanghai_hflt', 20, 8.0, 0.0)) < 0.5 and abs(r42.FF_20(8.0) - 1.2 * tm.ic_cm('faraday_ybco', 20, 8.0)) < 0.5)
    log('   Above 8 T the two differ: round 42 joined the 8 T point to ONE point at 19 T from another sample (tape A 360 A/cm, tape B 590 A/cm, Senatore and others 2024).')
    log('   At 11 T: tape A %.0f A, tape B %.0f A for 12 mm; the module\'s Faraday Factory sample carried on with a measured fall: %.0f (design) and %.0f (lower).' % (
        r42.SST_20(11.0), r42.FF_20(11.0), 1.2 * tm.ic_cm('faraday_ybco', 20, 11.0, None, 'design'), 1.2 * tm.ic_cm('faraday_ybco', 20, 11.0, None, 'lower')))
    log()
    log('SUMMARY: %d of %d checks pass.' % (sum(ok), len(ok)))
    jsave(dict(passed=int(sum(ok)), of=len(ok)), 'partCHK.json')
    log.close()


# ----------------------------------------------------------------------------------------------------------------------
# The hydrogen (round 45's heat_in, with the straps sized for this row's margin)
# ----------------------------------------------------------------------------------------------------------------------
def hydrogen(d, db, margin, t_run):
    keep = cold.RATIO
    try:
        cold.RATIO = margin
        H = cold.heat_in(d, db)
    finally:
        cold.RATIO = keep
    A = H['all']
    H2, N2 = cold.H2, cold.N2
    out = dict(heat=H, t_run=t_run)
    out['a'] = dict(h2=A['bare'] * t_run / H2['h_fg'], n2=0.0, Q20=A['bare'], Q77=0.0)
    out['b'] = dict(h2=A['bare'] * t_run / (H2['h_fg'] + H2['dh_70']), n2=0.0, Q20=A['bare'], Q77=0.0)
    out['c'] = dict(h2=A['cold'] * t_run / H2['h_fg'], n2=A['shield'] * t_run / N2['h_fg'], Q20=A['cold'], Q77=A['shield'])
    out['d'] = dict(h2=max(A['shield'] * t_run / H2['dh_70'], A['cold'] * t_run / H2['h_fg']), n2=0.0, Q20=A['cold'], Q77=A['shield'])
    return out


# ----------------------------------------------------------------------------------------------------------------------
# The sled on the ladders in time (round 45's e_run, with this layout's own magnets and push-back curve)
# ----------------------------------------------------------------------------------------------------------------------
def curve_for(name, d):
    """The push back of this layout's ladders (N on each meter, all walls) against the offset, out to 300 mm, at
    30 km/s, by round 45's second method, and a cell's time: what round 45's push_curve() makes for round 42's design."""
    def make():
        T = track_of(d)
        Lf = r45.fill_ladder(T, 1 << 12)
        z = np.arange(0.0, 0.3001, 0.005)
        F = [0.0] + [d['n_fin'] * Lf.solve(U_REL, float(z_), 12)['Fz'] / (12 * T.tau) for z_ in z[1:]]
        o = T.solve(U_REL, d['z_eq'])
        tauc = o['Le'] / T.R_at(2 * math.pi * d['f1'], math.pi * T.pitch / T.tau)
        return dict(z=z.tolist(), F=[float(f) for f in F], tauc=float(tauc))
    return kept('curve|' + name, make)


def run_e(d, cv, margin, kw):
    """One run of round 45's e_run() for a layout: its kept design and its curve file are set for the call and put back."""
    path = os.path.join(LOGS, '_curve_for_e_run.json')
    json.dump(cv, open(path, 'w'))
    keep_d, keep_c = dict(r45._DESIGN), r45.CURVE
    dd = dict(d)
    dd['T'] = track_of(d) if 'T' not in d else d['T']
    try:
        r45._DESIGN['d'] = dd
        r45.CURVE = path
        return r45.e_run(margin=margin, **kw)
    finally:
        r45._DESIGN.clear(); r45._DESIGN.update(keep_d)
        r45.CURVE = keep_c


TESTS = [('still walls, steady load', dict(waves=())),
         ('walls waving 3 mm at the bounce\'s own length', dict()),
         ('the same, no dampers', dict(damp=False)),
         ('walls waving 3 mm, 1 km long', dict(waves=((3e-3, 1e3, 0.0),))),
         ('the load swinging 3 %', dict(waves=(), load_swing=0.03)),
         ('the load swinging 10 %', dict(waves=(), load_swing=0.10)),
         ('walls waving 3 mm and the load swinging 10 %', dict(load_swing=0.10)),
         ('a fifth of the magnets lost at the release', dict(waves=(), lose=(2.0, 0.2))),
         ('a tenth of the magnets lost', dict(waves=(), lose=(2.0, 0.1))),
         ('a third of the magnets lost', dict(waves=(), lose=(2.0, 1.0 / 3))),
         ('25 m of ladder open', dict(waves=(), open_len=25.0)),
         ('100 m of ladder open', dict(waves=(), open_len=100.0)),
         ('300 m of ladder open', dict(waves=(), open_len=300.0)),
         ('1 km of ladder open', dict(waves=(), open_len=1000.0)),
         ('the walls out of line by 10 mm', dict(waves=(), step=0.010)),
         ('the walls out of line by 30 mm', dict(waves=(), step=0.030))]


# ----------------------------------------------------------------------------------------------------------------------
# PART A: the table (item 1)
# ----------------------------------------------------------------------------------------------------------------------
def rows_a():
    """Every row of item 1, as (group, name, call)."""
    rows = []
    rows.append(('cmp', 'round 45\'s own row: tape A, 1.5, rest of sled at 1.25', dict(tape='tapeA', margin=1.5, rest_margin=1.25)))
    rows.append(('cmp', 'tape A, 1.5', dict(tape='tapeA', margin=1.5)))
    rows.append(('cmp', 'tape B, 1.5', dict(tape='tapeB', margin=1.5)))
    for tape in ('theva_ap', 'faraday_ybco', 'superpower_hm'):
        for n_fin in WALLS:
            if n_fin == 4 and tape != 'theva_ap':
                continue
            for hm in HEIGHTS:
                for mg in MARGINS:
                    rows.append((tape, '%s, %d walls, %.1f m, %.2f' % (TAPE_NAMES[tape], n_fin, hm, mg), dict(tape=tape, margin=mg, hm=hm, n_fin=n_fin)))
        if tape == 'theva_ap':
            for mg in MARGINS:              # one more way into the measured 8 T with two walls: magnets 1.0 m high
                rows.append((tape, '%s, 2 walls, %.1f m, %.2f' % (TAPE_NAMES[tape], H_EXTRA, mg), dict(tape=tape, margin=mg, hm=H_EXTRA, n_fin=2)))
    return rows


def part_a():
    log = Log('partA_margin_table.txt')
    aR = r45.a_at(U_REL)
    log('Part A.  The ladder at a margin of 1.5 to 2.0, with round 45\'s changes in: cables of 0.1 mm strands, rails of 1,000 mm2, glass walls sized against')
    log('buckling, 50 mm of room, the whole sled\'s heat and drag.  Hydrogen at 20 K.  The load at the release: %.1f g on the 5,000 t spacecraft on 200 m.' % (aR / G0))
    log('SIZING: round 42\'s own design(), the tape at half of its limit and filling half of the winding.  The rest of the sled\'s magnets are sized on the same tape')
    log('at the same margin (round 45 left them at round 42\'s 1.25).  Every launch is a run of lsm_simulation.py (SIM).  The ladder at the release is round 45\'s')
    log('second method (SIM); the strands\' eddy heat and the wall are FORMULA (round 45\'s L4 and L5).')
    log()
    log('COLUMNS.  MA-turns in one winding.  Field: the largest in the winding (T).  Inside the data: is that field inside what was measured on the tape\'s own')
    log('sample (8 T).  Tape: km of 12 mm tape under the spacecraft.  Magnets: kg on each meter under the spacecraft.  Wall: thickness of each glass wall (mm).')
    log('Track: kg on each meter of ring (cables, their potting, the walls; the foot, seats and joints are NOT SIZED, as in round 45).  Loaded sled, launch (SIM).')
    log('Rides: the offset at the release.  Rail: current, rms.  Drag: the whole sled at the release.  Pass, launch: the hottest cable\'s warming.')
    log()
    out = {}
    res = {}
    groups = (('cmp', 'FOR COMPARISON: round 45\'s two tapes, as that round\'s tool has them (2 walls, magnets 0.5 m high)', (('design', 'lowest'),)),
              ('theva_ap', 'THE THEVA AP TAPE (sample THV202 of the Robinson database, made November 2023)', (('design', 'lowest'), ('lower', 'lowest'), ('design', 'real'))),
              ('faraday_ybco', 'THE BEST MEASURED TAPE AT 20 K: Faraday Factory Japan YBCO (sample FDY003, measured 2022)', (('design', 'lowest'),)),
              ('superpower_hm', 'THE SUPERPOWER HM TAPE (sample SP108; beyond 8 T the model of Babouche and others 2026)', (('design', 'lowest'),)))
    for g, title, variants in groups:
        for src, sizing in variants:
            if g == 'cmp':
                log(title)
            else:
                how = 'the tape\'s LOWEST value over the angles (the safe figure)' if sizing == 'lowest' else 'the field\'s REAL DIRECTION at each place in the winding (M9)'
                beyond = {'design': 'beyond 8 T: the best published figure ("design")', 'lower': 'beyond 8 T: the independent measurement\'s fall ("lower")'}[src]
                if g == 'superpower_hm':
                    beyond = 'beyond 8 T: the Babouche model\'s fall'
                log('%s' % title)
                log('   sized with %s; %s' % (how, beyond))
            for h in HEAD:
                log(h)
            for grp, name, kw in rows_a():
                if grp != g:
                    continue
                key = '%s|%s|%s' % (name, src, sizing)
                first = res.get('%s|design|lowest' % name)
                if src == 'lower' and first is not None and first.get('closes') and first.get('inside'):
                    log('   %-44s | inside the measured 8 T: the same row as with "design"' % name)
                    res[key] = first
                    continue
                row = layout(src=src, sizing=sizing, **kw)
                mark = ''
                if row.get('closes') and row.get('inside') is False:
                    mark = '<- beyond 8 T'
                line(log, name, row, mark)
                res[key] = row
            log()
    # ---- the three tapes side by side in the carried layout, both sizings and both sources
    log('THE THREE TAPES SIDE BY SIDE, %d walls and magnets %.1f m high: sized on the lowest value and with the field\'s real direction, and the Faraday Factory' % (CARRY['n_fin'], CARRY['hm']))
    log('tape with the lower source beyond 8 T as well.')
    for h in HEAD:
        log(h)
    for mg in (1.5, 2.0):
        for tape in ('theva_ap', 'superpower_hm', 'faraday_ybco'):
            for src, sizing in (('design', 'lowest'), ('design', 'real')) + ((('lower', 'lowest'),) if tape == 'faraday_ybco' else ()):
                row = layout(tape, src=src, sizing=sizing, margin=mg, hm=CARRY['hm'], n_fin=CARRY['n_fin'])
                name = '%s, %.2f, %s%s' % (TAPE_NAMES[tape], mg, 'real direction' if sizing == 'real' else 'lowest', ', lower' if src == 'lower' else '')
                line(log, name, row, '<- beyond 8 T' if (row.get('closes') and row.get('inside') is False) else '')
                res['side|%s|%.2f|%s|%s' % (tape, mg, src, sizing)] = row
    log()
    # ---- the direction of the field
    log('THE FIELD\'S REAL DIRECTION AT THE TAPE (M8, M9).  The winding is a flat coil wound around the axis that points through the wall.  A tape bends only')
    log('about its width, so its width lies along that axis and its face looks along the coil\'s radius.  The largest field in the winding is at its inner edge,')
    log('half way through its thickness, and there it runs along the coil\'s axis, which is ALONG the tape\'s face (90 degrees).  On the winding\'s two wide faces')
    log('the field is smaller and runs ACROSS the tape.  For each layout sized on the lowest value: the angle at the largest field, the place where the tape is')
    log('nearest its limit, and what the real direction gives over the lowest-angle figure at the largest field.')
    log('   %-34s | %6s %9s | %-30s | %12s %12s | %s' % ('', 'field', 'angle at', 'nearest its limit at', 'limit there', 'lowest-angle', 'real over'))
    log('   %-34s | %6s %9s | %-30s | %12s %12s | %s' % ('', 'T', 'the peak', '(field, angle, bar)', 'A / 12 mm', 'A / 12 mm', 'lowest'))
    for tape in ('theva_ap', 'faraday_ybco', 'superpower_hm'):
        for grp, name, kw in rows_a():
            if grp != tape:
                continue
            row = res.get('%s|design|lowest' % name)
            if not row or not row.get('closes') or 'real_limit' not in row:
                continue
            ra = row['real_at']
            log('   %-34s | %6.1f %7.0f d | %5.1f T, %3.0f deg, %-12s | %12.0f %12.0f | %.3f' % (name, row['d']['B_peak'], row['peak_angle'], ra[0], ra[1], ra[2] + ' bar', row['real_limit'],
                                                                                      row['d']['Ic'], row['real_over_lowest']))
    log()
    jsave({k: v for k, v in res.items()}, 'partA.json')
    log.close()
    return res


# ----------------------------------------------------------------------------------------------------------------------
# PART B: the fault table for the carried row (item 2)
# ----------------------------------------------------------------------------------------------------------------------
def carried(margin=None, src='design', sizing='lowest', brake=True):
    c = dict(CARRY)
    if margin is not None:
        c['margin'] = margin
    return layout(src=src, sizing=sizing, brake=brake, **c)


def part_b():
    log = Log('partB_faults.txt')
    log('Part B.  Round 45 Part E\'s fault table again (SIM, round 45\'s L8 and its own e_run()), for the carried layout: %s, %d walls, magnets %.1f m high; and' % (
        TAPE_NAMES[CARRY['tape']], CARRY['n_fin'], CARRY['hm']))
    log('beside it the same tape with magnets 0.5 m high, round 45\'s layout.  Each margin has ITS OWN magnets and its own push-back curve from round 45\'s')
    log('second method (round 45 scaled one curve).  The dampers are round 45\'s: %.3g N s/m for each meter between the magnets\' carriers and the frame, and a' % r45.E_C2)
    log('spring as stiff as the ladders.  At the release (30 km/s, 12.6 g), 10 s each.  The largest offset of any carrier from the middle line.')
    log('"LOST": a carrier went past the end of the curve.  "past peak": it passed the offset of the greatest push and came back.')
    log()
    out = {}
    for hm in (CARRY['hm'], 0.5):
        tag = '%.1f' % hm
        log('MAGNETS %.1f m HIGH%s' % (hm, ' (the carried layout)' if hm == CARRY['hm'] else ' (round 45\'s layout, for comparison)'))
        cvs = {}
        for mg in MARGINS:
            row = layout(CARRY['tape'], margin=mg, hm=hm, n_fin=CARRY['n_fin'], brake=True)
            d = row['d']
            cv = curve_for('%s|%.2f|%.1f|%d' % (CARRY['tape'], mg, hm, CARRY['n_fin']), d)
            cvs[mg] = (d, cv)
            F = np.array(cv['F']); z = np.array(cv['z'])
            k = int(np.argmax(F))
            zero = z[k + int(np.argmax(F[k:] < 0))] if (F[k:] < 0).any() else float('nan')
            log('   margin %.2f: magnets %.0f kg/m, %.2f MA-turns.  Push back, kN/m, at 0, 25, ... 300 mm: %s' % (mg, d['m_mag'], d['NI'] / 1e6, ' '.join('%.0f' % (f / 1e3) for f in F[::5])))
            log('                greatest %.0f kN/m at %.0f mm, which is %.2f times the release load of %.0f kN/m; it turns the wrong way beyond %.0f mm.  Stiffness at' % (
                F[k] / 1e3, z[k] * 1e3, F[k] / d['load'], d['load'] / 1e3, zero * 1e3))
            log('                the release %.0f MN/m for each meter.' % (d['stiff'] / 1e6))
            out['curve|%s|%.2f' % (tag, mg)] = dict(z=cv['z'], F=cv['F'], peak=float(F[k]), z_peak=float(z[k]), ratio=float(F[k] / d['load']), stiff=d['stiff'], m_mag=d['m_mag'])
        log()
        log('   %-50s | %18s %18s %18s' % ('', 'margin 1.5', 'margin 1.75', 'margin 2.0'))
        for name, kw in TESTS:
            cs = []
            for mg in MARGINS:
                d, cv = cvs[mg]
                key = 'erun|%s|%.2f|%.1f|%d|%s' % (CARRY['tape'], mg, hm, CARRY['n_fin'], name)
                r_ = kept(key, lambda: {k_: v_ for k_, v_ in run_e(d, cv, mg, kw).items() if k_ != 'rec'})
                out['%s|%s|%.2f' % (tag, name, mg)] = r_
                cs.append('%18s' % ('LOST at %.2f s' % r_['lost_at'] if r_['lost_at'] is not None else ('%.1f mm%s' % (r_['worst'] * 1e3, '' if r_['inside'] else ' past peak'))))
            log('   %-50s | %s' % (name, ' '.join(cs)))
        log('   (the push is greatest at %s mm for the three margins; the bounce is at %s Hz.)' % (
            ', '.join('%.0f' % (out['%s|still walls, steady load|%.2f' % (tag, mg)]['z_top'] * 1e3) for mg in MARGINS),
            ', '.join('%.1f' % out['%s|still walls, steady load|%.2f' % (tag, mg)]['fb'] for mg in MARGINS)))
        log()
    jsave(out, 'partB.json')
    log.close()
    return out


# ----------------------------------------------------------------------------------------------------------------------
# PART C: the hydrogen for the carried row (item 3)
# ----------------------------------------------------------------------------------------------------------------------
def part_c():
    log = Log('partC_hydrogen.txt')
    F2 = jload('partF2.json', r45.LOGS)
    log('Part C.  The sled\'s hydrogen for the carried row, behind a shield cooled with nitrogen (FORMULA: round 45\'s V2, its heat_in() with its looked-up')
    log('insulation and straps; the launch and the braking are SIM).  Round 45 Part F had %.3f t of hydrogen and %.2f t of nitrogen for round 42\'s magnets.' % (F2['cases']['c']['h2'] / 1e3, F2['cases']['c']['n2'] / 1e3))
    log()
    out = {}
    log('   %-32s | %7s %7s | %9s %9s | %8s %8s %8s | %8s %8s | %8s %8s' % ('', 'launch', 'braking', 'cold wall', 'straps', 'no shld', 'to 20 K', 'to shld', 'H2 no', 'H2 with', 'N2 with', 'H2 by'))
    log('   %-32s | %7s %7s | %9s %9s | %8s %8s %8s | %8s %8s | %8s %8s' % ('', 'min', 'min', 'm2', 'cm2/m', 'kW', 'kW', 'kW', 'shield t', 'shield kg', 'shield t', 'vapor t'))
    for mg in MARGINS:
        row = carried(mg)
        L = row['launch']
        t_run = (L['minutes'] + L['b_min']) * 60.0
        hy = hydrogen(row['d'], row['db'], mg, t_run)
        A = hy['heat']['all']
        out['%.2f' % mg] = dict(minutes=L['minutes'], b_min=L['b_min'], t_run=t_run, area=A['area'], area_craft=hy['heat']['under the craft']['area'], area_rest=hy['heat']['along the rest']['area'],
                                strap_cm2_m=hy['heat']['under the craft']['A_strap'] / ZONE * 1e4, Q_bare=A['bare'], Q_cold=A['cold'], Q_shield=A['shield'],
                                h2_a=hy['a']['h2'], h2_b=hy['b']['h2'], h2_c=hy['c']['h2'], n2_c=hy['c']['n2'], h2_d=hy['d']['h2'], heat=hy['heat'],
                                E_bare=A['bare'] * t_run, E_cold=A['cold'] * t_run, E_shield=A['shield'] * t_run)
        log('   %-32s | %7.1f %7.1f | %9.0f %9.0f | %8.1f %8.2f %8.1f | %8.2f %8.0f | %8.2f %8.2f' % ('%s, %.2f' % (TAPE_NAMES[CARRY['tape']], mg), L['minutes'], L['b_min'], A['area'],
                                                                                                hy['heat']['under the craft']['A_strap'] / ZONE * 1e4, A['bare'] / 1e3, A['cold'] / 1e3, A['shield'] / 1e3,
                                                                                                hy['a']['h2'] / 1e3, hy['c']['h2'], hy['c']['n2'] / 1e3, hy['d']['h2'] / 1e3))
    o = out['%.2f' % CARRY['margin']]
    log()
    log('   The carried row (margin %.2f): the cryostats show %.0f m2 to the warm side (%.0f m2 under the spacecraft, %.0f m2 along the rest).  In the %.0f minutes of' % (
        CARRY['margin'], o['area'], o['area_craft'], o['area_rest'], o['t_run'] / 60))
    log('   the launch and the braking the cold takes %.1f GJ with no shield, or %.2f GJ at 20 K and %.1f GJ at the shield with one.' % (o['E_bare'] / 1e9, o['E_cold'] / 1e9, o['E_shield'] / 1e9))
    log('   Parts of the heat with a shield, kW (walls and straps): under the spacecraft %.3f and %.3f to 20 K, %.2f and %.2f to the shield; along the rest %.3f and' % (
        o['heat']['under the craft']['cold_wall'] / 1e3, o['heat']['under the craft']['cold_strap'] / 1e3, o['heat']['under the craft']['shield_wall'] / 1e3, o['heat']['under the craft']['shield_strap'] / 1e3,
        o['heat']['along the rest']['cold_wall'] / 1e3))
    log('   %.3f to 20 K, %.2f and %.2f to the shield.' % (o['heat']['along the rest']['cold_strap'] / 1e3, o['heat']['along the rest']['shield_wall'] / 1e3, o['heat']['along the rest']['shield_strap'] / 1e3))
    log('   Liquid on the sled for it: %.2f m3 of hydrogen and %.1f m3 of nitrogen.' % (o['h2_c'] / cold.H2['rho_liq'], o['n2_c'] / cold.N2['rho_liq']))
    jsave(out, 'partC.json')
    log.close()
    return out


# ----------------------------------------------------------------------------------------------------------------------
# PART D: the same tape at the other temperatures (item 4)
# ----------------------------------------------------------------------------------------------------------------------
def part_d():
    log = Log('partD_temperatures.txt')
    log('Part D.  The Theva AP tape at the other temperatures its data has, for the carried layout (%d walls, magnets %.1f m high, margin %.2f, rails of 1,000 mm2).' % (
        CARRY['n_fin'], CARRY['hm'], CARRY['margin']))
    log('Round 42\'s own design() with the tape\'s lowest value over the angles at that temperature.  Inside the data to 8 T the tape is MEASURED.  Beyond 8 T there is')
    log('a published curve at 20 K only; at the other temperatures the figure is carried on with the slope of the sample\'s last two measured fields [ASSUMED], and')
    log('the row is marked.  The launches are SIM.')
    log()
    log('   The tape itself (A/cm, lowest over the angles, MEASURED):')
    log('   %8s | %s' % ('', ' '.join('%7s' % ('%g T' % b) for b in (0.5, 1.0, 2.0, 3.0, 5.0, 7.0, 8.0))))
    for T in (20.0, 30.0, 40.0, 50.0, 65.0, 70.0, 77.5):
        log('   %6.1f K | %s' % (T, ' '.join('%7.0f' % tm.ic_cm('theva_ap', T, b) for b in (0.5, 1.0, 2.0, 3.0, 5.0, 7.0, 8.0))))
    log()
    out = {}
    for h in HEAD:
        log(h)
    for T in (20.0, 30.0, 40.0, 65.0):
        src = 'design' if T == 20.0 else 'slope'
        row = layout(CARRY['tape'], src=src, sizing='lowest', margin=CARRY['margin'], hm=CARRY['hm'], n_fin=CARRY['n_fin'], T=T)
        name = 'Theva AP at %g K' % T
        mark = ''
        if row.get('closes'):
            mark = '' if row.get('inside') else '<- beyond 8 T: %s' % ('the maker\'s curve' if T == 20.0 else 'ASSUMED slope')
        line(log, name, row, mark)
        out['%g' % T] = row
    log()
    log('   The same for other layouts at the temperatures where the carried one does not close or leaves the data (magnets, kg/m under the spacecraft; field, T):')
    for T in (30.0, 40.0, 65.0):
        cs = []
        for n_fin, hm in ((2, 0.5), (2, 0.8), (4, 0.5), (4, 0.8)):
            row = layout(CARRY['tape'], src='slope', sizing='lowest', margin=CARRY['margin'], hm=hm, n_fin=n_fin, T=T)
            out['%g|%d|%.1f' % (T, n_fin, hm)] = row
            cs.append('%d walls %.1f m: %s' % (n_fin, hm, ('%.0f kg/m, %.1f T%s' % (row['d']['m_mag'], row['d']['B_peak'], '' if row.get('inside') else ' (beyond 8 T)')) if row.get('closes') else 'does not close'))
        log('   %4g K: %s' % (T, '; '.join(cs)))
    jsave(out, 'partD.json')
    log.close()
    return out


# ----------------------------------------------------------------------------------------------------------------------
# PART L: the low-speed end for the carried layout (round 45 Part C item 3 again)
# ----------------------------------------------------------------------------------------------------------------------
def low_speed(row, n_fin):
    """The hottest cable after the whole sled has passed once at a steady low speed, carrying the weight (SIM, round
    45's second method, the current filling the cables; the strands' eddy heat is small at these speeds and is left out,
    as in round 45)."""
    d, db = row['d'], row['db']
    cv = AL['dens'] * AL['c']
    a0 = r40.a_rest()
    Lc = r45.fill_ladder(track_of(d), 1 << 12); Lb = r45.fill_ladder(track_of(db), 1 << 12)
    wgt = (M_SC / L_CRAFT + M_REST + d['m_mag']) * a0
    wgt_b = (M_REST + db['m_mag']) * a0
    out = {}
    for v in (60.0, 80.0, 100.0, 120.0, 150.0, 200.0, 300.0):
        f = abs(r45.a_at(v)) / a0
        z = offset_at(Lc, v, f * wgt / n_fin, d['z_peak']); zb = offset_at(Lb, v, f * wgt_b / n_fin, db['z_peak'])
        if z is None or zb is None:
            out['%g' % v] = None; continue
        o, ob = Lc.solve(v, z, 12), Lb.solve(v, zb, 12)
        kk = ZONE / o['L_row'] / cv; kb = (L_SLED - ZONE) / ob['L_row'] / cv
        out['%g' % v] = dict(z=z, zb=zb, rail=float(o['e_rail'].max() * kk + ob['e_rail'].max() * kb), rung=float(o['e_rung'].max() * kk + ob['e_rung'].max() * kb),
                             rail_craft=float(o['e_rail'].max() * kk), rung_craft=float(o['e_rung'].max() * kk), I=o['I_rail'],
                             drag=n_fin * o['drag'] * ZONE / o['L_row'] + n_fin * ob['drag'] * (L_SLED - ZONE) / ob['L_row'])
    return out


def part_l():
    log = Log('partL_low_speed.txt')
    log('Part L.  The low-speed end (round 45 Part C item 3 again, SIM).  Below the orbital velocity the ladders carry the weight, and their heat for a pass')
    log('rises as the speed falls.  The hottest cable after the whole sled has passed once at a steady speed: the warmer of a rail and a rung, with the')
    log('spacecraft\'s %.0f m and the other %.0f m of sled both counted.  Round 45 had, for tape A\'s magnets on round 42\'s rails of 500 mm2: 42 K at 80 m/s,' % (ZONE, L_SLED - ZONE))
    log('31 K at 100 m/s, 25 K at 120 m/s (a rail), and by formula a quarter of that in rails of 1,000 mm2, where the rungs are then the hottest: 19 K and 14 K.')
    log()
    cases = (('round 45\'s magnets: tape A, 0.5 m, 1.5, rest at 1.25', dict(tape='tapeA', margin=1.5, rest_margin=1.25)),
             ('Theva AP, 2 walls, 0.5 m, 2.0', dict(tape='theva_ap', margin=2.0, hm=0.5, n_fin=2)),
             ('Theva AP, 2 walls, 0.8 m, 1.5', dict(tape='theva_ap', margin=1.5, hm=0.8, n_fin=2)),
             ('Theva AP, 2 walls, 0.8 m, 2.0 (carried)', dict(tape='theva_ap', margin=2.0, hm=0.8, n_fin=2)),
             ('Theva AP, 4 walls, 0.8 m, 2.0', dict(tape='theva_ap', margin=2.0, hm=0.8, n_fin=4)))
    out = {}
    log('   %-52s | %s' % ('the hottest cable, K (the offset under the spacecraft, mm)', ' '.join('%14s' % ('%g m/s' % v) for v in (60, 80, 100, 120, 150, 200, 300))))
    for name, kw in cases:
        row = layout(**kw)
        lo = kept('low|' + name, lambda: low_speed(row, kw.get('n_fin', 2)))
        out[name] = lo
        cs = []
        for v in (60, 80, 100, 120, 150, 200, 300):
            q = lo.get('%g' % v)
            cs.append('%14s' % ('not held' if q is None else '%.1f (%.1f)' % (max(q['rail'], q['rung']), q['z'] * 1e3)))
        log('   %-52s | %s' % (name, ' '.join(cs)))
    log()
    log('   %-52s | %s' % ('drag of the whole sled, kN', ' '.join('%14s' % ('%g m/s' % v) for v in (60, 80, 100, 120, 150, 200, 300))))
    for name, kw in cases:
        lo = out[name]
        log('   %-52s | %s' % (name, ' '.join('%14s' % ('not held' if lo.get('%g' % v) is None else '%.0f' % (lo['%g' % v]['drag'] / 1e3)) for v in (60, 80, 100, 120, 150, 200, 300))))
    jsave(out, 'partL.json')
    log.close()
    return out


# ----------------------------------------------------------------------------------------------------------------------
# KEY: the figures round 48 reads
# ----------------------------------------------------------------------------------------------------------------------
def part_key():
    C = jload('partC.json')
    out = dict(made='tools/round50_ladder_margin.py, %s' % time.strftime('%Y-%m-%d %H:%M'), note='Every mass in kg on a meter under the spacecraft unless it says otherwise. Launches are runs of lsm_simulation.py.', rows={})

    def entry(tape, margin, hm, n_fin, src, sizing, label):
        row = layout(tape, src=src, sizing=sizing, margin=margin, hm=hm, n_fin=n_fin, brake=True)
        if not row.get('closes') or 'launch' not in row:
            return None
        d, db, L = row['d'], row['db'], row['launch']
        t_run = (L['minutes'] + L['b_min']) * 60.0
        hy = hydrogen(d, db, margin, t_run)
        A = hy['heat']['all']
        return dict(label=label, tape_key=tape, tape=TAPE_NAMES[tape], temperature_K=T_OP, margin=margin, magnet_height_m=hm, walls=n_fin, source_beyond_8T=src, sizing=sizing,
                    ampere_turns=d['NI'], field_in_winding_T=d['B_peak'], inside_measured_data=row.get('inside'), status=row.get('status'),
                    tape_km_under_spacecraft=d['tape_km'] * ZONE, tape_km_per_m=d['tape_km'], tape_kg_per_m=d['tape_km'] * 1e3 * r42.TAPE_KGM, magnets_kg_per_m=d['m_mag'],
                    amperes_in_a_tape=r42.HALF * d['Ic'], tapes_in_a_winding=d['n_tape'], winding_mm=[d['wm'] * 1e3, d['wmy'] * 1e3],
                    rest_of_sled=dict(ampere_turns=db['NI'], field_T=db['B_peak'], magnets_kg_per_m=db['m_mag'], tape_km_per_m=db['tape_km'], tape_kg_per_m=db['tape_km'] * 1e3 * r42.TAPE_KGM),
                    tape_km_whole_sled=d['tape_km'] * ZONE + db['tape_km'] * (L_SLED - ZONE), magnets_t_whole_sled=(d['m_mag'] * ZONE + db['m_mag'] * (L_SLED - ZONE)) / 1e3,
                    track_kg_per_m_of_ring=row['track'], wall_mm=row['wall']['t'] * 1e3, loaded_sled_t=row['loaded'] / 1e3, launch_min=L['minutes'], braking_min=L['b_min'], launch_log=L['log'],
                    offset_at_release_mm=row['craft']['z'] * 1e3, rail_current_kA_rms=row['craft']['I_rail'] / 1e3, drag_whole_sled_kN=row['drag_all'] / 1e3,
                    hottest_cable_pass_K=max(row['rail_pass'], row['rung_pass']), hottest_cable_launch_K=max(row['rail_launch'], row['rung_launch']),
                    cold_surface_m2=A['area'], cold_surface_under_spacecraft_m2=hy['heat']['under the craft']['area'], cold_surface_rest_m2=hy['heat']['along the rest']['area'],
                    heat_no_shield_kW=A['bare'] / 1e3, heat_to_20K_with_shield_kW=A['cold'] / 1e3, heat_to_shield_kW=A['shield'] / 1e3,
                    heat_in_launch_and_braking_GJ=dict(no_shield_to_20K=A['bare'] * t_run / 1e9, with_shield_to_20K=A['cold'] * t_run / 1e9, with_shield_to_shield=A['shield'] * t_run / 1e9),
                    launch_and_braking_min=t_run / 60, hydrogen_kg_no_shield=hy['a']['h2'], hydrogen_kg_with_nitrogen_shield=hy['c']['h2'], nitrogen_kg_with_shield=hy['c']['n2'],
                    hydrogen_kg_shield_on_vapor=hy['d']['h2'])

    out['rows']['carried'] = entry(CARRY['tape'], CARRY['margin'], CARRY['hm'], CARRY['n_fin'], 'design', 'lowest', 'the row the report carries')
    out['rows']['theva_ap'] = out['rows']['carried'] if CARRY['tape'] == 'theva_ap' else entry('theva_ap', CARRY['margin'], CARRY['hm'], CARRY['n_fin'], 'design', 'lowest', 'the Theva AP row')
    out['rows']['theva_ap_real_direction'] = entry('theva_ap', CARRY['margin'], CARRY['hm'], CARRY['n_fin'], 'design', 'real', 'the Theva AP row, sized with the field\'s real direction')
    out['rows']['best_tape'] = entry('faraday_ybco', CARRY['margin'], CARRY['hm'], CARRY['n_fin'], 'design', 'lowest', 'the best measured tape at 20 K, same layout')
    out['rows']['theva_ap_0.5m_same_margin'] = entry('theva_ap', CARRY['margin'], 0.5, 2, 'design', 'lowest', 'Theva AP with magnets 0.5 m high (round 45\'s layout): its field is beyond the measured 8 T')
    for mg in MARGINS:
        if mg != CARRY['margin']:
            out['rows']['theva_ap_margin_%.2f' % mg] = entry('theva_ap', mg, CARRY['hm'], CARRY['n_fin'], 'design', 'lowest', 'Theva AP at a margin of %.2f, same layout' % mg)
    out['rows']['theva_ap_lower_source'] = entry('theva_ap', CARRY['margin'], CARRY['hm'], CARRY['n_fin'], 'lower', 'lowest', 'the Theva AP row with the independent paper\'s fall beyond 8 T in place of the maker\'s curve')
    out['rows']['theva_ap_inside_8T_4_walls'] = entry('theva_ap', CARRY['margin'], 0.8, 4, 'design', 'lowest', 'Theva AP inside the measured 8 T: four walls, magnets 0.8 m high')
    out['rows']['superpower_hm'] = entry('superpower_hm', CARRY['margin'], CARRY['hm'], CARRY['n_fin'], 'design', 'lowest', 'SuperPower HM, same layout')
    out['constants'] = dict(tape_kg_per_m_of_12mm=r42.TAPE_KGM, tape_thickness_m=r37.TAPE_T, tape_density=r37.TAPE_RHO, cryostat_share=r37.CRYO, carrier_share=r37.STRUCT, half_of_limit=r42.HALF,
                            fill=r42.FILL, zone_m=ZONE, sled_m=L_SLED, rails_m2=RAIL, room_m=r42.D_CLEAR, rest_of_sled_kg_per_m_without_magnets=M_REST)
    jsave(out, 'sled_magnets_key.json')
    print('sled_magnets_key.json written: carried row %s' % {k: out['rows']['carried'][k] for k in ('tape', 'margin', 'magnet_height_m', 'walls', 'magnets_kg_per_m', 'field_in_winding_T', 'loaded_sled_t', 'launch_min')})
    return out


PARTS = dict(CHK=part_chk, A=part_a, B=part_b, C=part_c, D=part_d, L=part_l, KEY=part_key)


def main():
    todo = [a.upper() for a in sys.argv[1:]] or list(PARTS)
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
