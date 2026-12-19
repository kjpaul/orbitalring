#!/usr/bin/env python3
"""
Round 57, Part A items 3 to 5: the ways to wind the LSM's stator flat, each with its thrust, the height of its face and its tape.
Book: Orbital Ring Engineering, Volume III: Sections 9.10, 9.11, 10.4, Table 9.5, Equation 10.2 (a study; no default is changed, the book is not edited).
Run: python tools/round57_ways.py [--noflux]

Report: docs/round57_lsm_stator_flat_winding_2026-12.md.  Formulas: docs/round57_derivations_2026-12.md (A3 to A8).  Logs: runs/round57_logs/A3_*.
Everything is built on tools/round57_winding.py: the FORCE method over every turn of a winding (from the sled's field kept on a grid), and the FLUX
method (Neumann's integral over the whole closed turn) on four turns of each winding as the check.

A turn is given by its length S along the track and by the route of a quarter of it in the plane across the track: a list of corners (y, z) from the
middle of the face (y = 0 at z = 0) to the place of its end run.  The turn is that route above and below the middle, at both ends.
"""
import os as _os, sys as _sys
ROOT = _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))
_sys.path.insert(0, ROOT); _sys.path.insert(0, _os.path.join(ROOT, 'tools'))
import math
import sys
import time

import numpy as np

import round53_bar as rb
import round57_winding as w

TAU, FAC, F_BOOK = w.TAU, w.FAC, w.F_BOOK
P_TURN = 1.0 / rb.LOOPS_M                       # m of track from one turn's start to the next, one side: 80.8 mm
TAPE_KG_M = rb.r48.TAB['tape_kg_per_m_ring'] / (2 * rb.LOOPS_M * 20.0 * 30)     # kg for a meter of the 3 mm tape (Table 9.5's 31.7 kg is 30 tapes in 20 m turns)
TG, RIB = w.T_GROUND, w.RIB_SAME
N = 17
OVER_NEST = 6                                   # whole nested coils, 7.29 m long and 1.374 m apart, need six places for their end runs
_G = {}


def grid():
    if 'C' not in _G:
        By, Bz, C = w.field_grid(); _G['C'] = C
        _G['J'] = np.concatenate([np.zeros((1, Bz.shape[1]), complex), np.cumsum(0.5 * (Bz[1:] + Bz[:-1]) * np.diff(w.GY)[:, None], axis=0)])        # the integral of B_z from the face back to each depth
    return _G


def _bil(A, z0, y, z):
    fy = min(max(y / 0.008, 0.0), A.shape[0] - 1 - 1e-9); i = int(fy); u = fy - i; fz = min(max((z - z0) / 0.01, 0.0), A.shape[1] - 1 - 1e-9); j = int(fz); v = fz - j
    return (1 - u) * (1 - v) * A[i, j] + u * (1 - v) * A[i + 1, j] + (1 - u) * v * A[i, j + 1] + u * v * A[i + 1, j + 1]


def half(route):
    """The FORCE method on a quarter of a turn: the sum of (dl x B) . x along the route, from the grid (A1).  Pieces up the wall take minus B_y, pieces that go back take B_z."""
    g = grid(); out = 0j
    for (ya, za), (yb, zb) in zip(route[:-1], route[1:]):
        if abs(ya - yb) < 1e-12:
            out += _bil(g['C'], 0.0, ya, zb) - _bil(g['C'], 0.0, ya, za)
        else:
            out += _bil(g['J'], w.GZ[0], yb, za) - _bil(g['J'], w.GZ[0], ya, za)
    return out


def half_direct(route):
    p = [(0.0, y, z) for y, z in route]; P, D = w._cut(p, 0.01, closed=False); B = w.sled_field(P)
    return complex((D[:, 1] * B[:, 2] - D[:, 2] * B[:, 1]).sum())


def k_turn(t):
    S, route = t; h = half(route) if max(y for y, z in route) <= w.GY[-1] else half_direct(route)
    return 4 * abs(h) * math.sin(math.pi * S / (2 * TAU))


def path(t):
    """The whole closed turn in three dimensions, for the FLUX method."""
    S, r = t; up = [(0.0, y, z) for y, z in r]; dn = [(0.0, y, -z) for y, z in r]; a = dn[::-1][:-1] + up; b = [(S, y, z) for x, y, z in a][::-1]; p = a + b
    return [q for i, q in enumerate(p) if q != p[i - 1]]


def _flux(p):
    return w.k_flux(p, 0.1)


def length(t):
    S, r = t; return 4 * sum(abs(a[0] - b[0]) + abs(a[1] - b[1]) for a, b in zip(r[:-1], r[1:])) + 2 * S


def route(zt, ye, ys=0.0, zj=None, y0=0.0):
    """Up the face at y0 to zj, back to the plane ys, up to zt, back (or forward) to the end run at ye.  With no zj the side stands in the plane ys all the way."""
    r = [(y0, 0.0)] if zj is not None else [(ys, 0.0)]
    if zj is not None and abs(ys - y0) > 1e-9:
        r += [(y0, zj), (ys, zj)]
    r += [(ys, zt)]
    if abs(ye - ys) > 1e-9:
        r += [(ye, zt)]
    return r


# ---------------------------------------------------------------------------------------------------------------------- the windings
def lap_one(z0, k, lay, way, S=TAU, n=24):
    """Lap turns, sides in the face, every end run at its own height in one layer behind the sides."""
    cu, cw = w.channel(k, lay); hz, dy = (cw, cu) if way == 'upright' else (cu, cw); H = w.band_height(k, lay, way, 1, runs=S * rb.LOOPS_M)[0]; ye = cw / 2 + TG + dy / 2
    return [(S, route(z0 + (i + 0.5) / n * H, ye)) for i in range(n)], H, ye + dy / 2


def lap_two(z0, k, lay, way, S=TAU, n=24):
    """Lap turns with end runs on both sides of the plane of the sides: one layer in the face, the sides' upper ends behind it, the second layer behind them.
    Below the band the sides stand in the face."""
    cu, cw = w.channel(k, lay); hz, dy = (cw, cu) if way == 'upright' else (cu, cw); H = w.band_height(k, lay, way, 2, runs=S * rb.LOOPS_M)[0]; ys = dy / 2 + TG + cw / 2; yb = ys + cw / 2 + TG + dy / 2
    return [(S, route(z0 + (i + 0.5) / n * H, ye, ys, z0 - 0.03)) for ye in (0.0, yb) for i in range(n)], H, yb + dy / 2


def nested_bundles(z0, k, lay, way, nd, nh, S=TAU, zones=1):
    """Nested coils with the sides in the face and each coil's 17 end runs in a bundle nd deep and nh high (thin ribs inside, the wall for the whole voltage round it):
    the outermost turn the highest and the farthest from the plane of the sides.  Six bundles pass any place.  zones 1: all six one above the other behind the sides.
    zones 2: three in front of the sides' upper ends and three behind."""
    cu, cw = w.channel(k, lay); hz, dy = (cw, cu) if way == 'upright' else (cu, cw); Hb = nh * hz + (nh - 1) * RIB; Db = nd * dy + (nd - 1) * RIB; out = []; rows = OVER_NEST // zones
    for zone in range(zones):
        if zones == 1:
            ys = 0.0; y_near = cw / 2 + TG + dy / 2; sgn = 1.0                    # the bundle's column nearest the sides, and deeper from there
        elif zone == 0:
            ys = Db - dy / 2 + TG + cw / 2; y_near = Db - dy; sgn = -1.0          # in front: the outermost turn lies in the face
        else:
            ys = Db - dy / 2 + TG + cw / 2; y_near = ys + cw / 2 + TG + dy / 2; sgn = 1.0
        for s in range(rows):
            zs = z0 + s * (Hb + TG)
            for i in range(N):
                r, c = i // nd, i % nd; zt = zs + (nh - 1 - r) * (hz + RIB) + hz / 2; ye = y_near + sgn * (nd - 1 - c) * (dy + RIB)
                out.append((S + (N - 1 - 2 * i) * P_TURN, route(zt, ye, ys, z0 - 0.03 if zones == 2 else None)))
    H = rows * Hb + (rows - 1) * TG; deep = max(max(y for y, z in t[1]) for t in out) + dy / 2
    return out, H, deep


def nested_planes(z0, k, lay, way, S=TAU, forward=True, tiers=OVER_NEST):
    """Whole flat coils: the 17 turns nested in one plane, coil behind coil in as many planes as coils overlap.  forward: below the bundle the sides stand in the face."""
    cu, cw = w.channel(k, lay); hz, dy = (cw, cu) if way == 'upright' else (cu, cw); pt = dy + TG; out = []
    for t in range(tiers):
        for i in range(N):
            zt = z0 + (N - 1 - i) * (hz + RIB) + hz / 2; out.append((S + (N - 1 - 2 * i) * P_TURN, route(zt, t * pt, t * pt, z0 - 0.03 if forward and t else None)))
    return out, N * hz + (N - 1) * RIB, (tiers - 1) * pt + dy / 2


def best(make, lo=0.55, hi=1.25, step=0.01):
    """The band's lower edge that gives the most thrust."""
    f = lambda z: float(np.mean([k_turn(t) for t in make(z)[0]])); zs = np.arange(lo, hi, 0.04); z1 = float(zs[int(np.argmax([f(z) for z in zs]))]); zs = np.arange(z1 - 0.03, z1 + 0.031, step); return float(zs[int(np.argmax([f(z) for z in zs]))])


def main():
    log = w.Log('A3_the_ways_to_wind_it.txt'); out = {}; rows = []
    log('Part A items 3 to 5.  The ways to wind the stator flat (SIM).  2,088 A at the peak, 60 degrees, the sled\'s field at 0.10 T.  Thrust by the FORCE method over every turn of the winding;')
    log('the FLUX method on four turns of each as the check, at the end.  "Face": from the lowest end run to the highest.  Tape: m of 3 mm tape and kg on a meter of ring, both sides.')
    log('The book has 83.3 MN (Equation 10.2), a face of 2 m and 31.7 kg of tape (30 tapes in turns of 20 m).  A run\'s figure is not the design\'s.')
    log(''); log('WHAT IS COMMON TO ALL OF THEM.')
    log('   %.2f turns begin on each meter of a side.  Each has two upright sides and two end runs, so %.1f end runs pass any one place above the face and as many below.' % (rb.LOOPS_M, w.RUNS))
    log('   An end run gives no thrust and takes none: it runs along the track.  What counts is WHERE it lies, because the turn links the sled\'s flux that passes inside it.')
    zb = w.jload('A1.json')['z_best'] if _os.path.exists(_os.path.join(w.LOGS, 'A1.json')) else 1.032; k0 = 4 * abs(half(route(zb, 0.0)))
    log('   The best place for an end run is in the face, %.3f m above the middle, where the sled\'s field through the face turns over.  A turn that ends there gives %.1f MN.' % (zb, k0 * FAC / 1e6))
    log('   What a turn loses, in percent of that, with its end run moved away from that place (rows: m behind the face; columns: m higher or lower):')
    dz = (-0.3, -0.2, -0.1, -0.05, 0.0, 0.05, 0.1, 0.2, 0.3, 0.5); log('   %8s | ' % 'm back' + ' '.join('%+6.2f' % q for q in dz)); out['loss'] = {}
    for d in (0.0, 0.02, 0.04, 0.06, 0.08, 0.1, 0.15, 0.2, 0.3):
        v = [100 * (1 - 4 * abs(half(route(zb + q, d))) / k0) for q in dz]; out['loss']['%g' % d] = v; log('   %8.2f | ' % d + ' '.join('%6.1f' % x for x in v))
    log('   So near the pole\'s edge a centimeter costs about one percent, in any direction.  The 74 end runs with their channels and their walls for 83 kV fill 0.03 to 0.07 m2')
    log('   of section, which cannot all lie at the best place.  The windings below differ in how they pack that section, and in what they have to cross to reach it.')
    chk = [route(1.0, 0.0), route(1.25, 0.05), route(1.1, 0.12, 0.0256), route(0.95, 0.128, 0.128), route(1.1, 0.2, 0.06, 0.8)]
    log('   The grid of the sled\'s field against the same quarter turn worked out place by place (N for an ampere and an ampere-turn x 10^9): ' + '; '.join('%.3f %.3f' % (abs(half(c)) * 1e9, abs(half_direct(c)) * 1e9) for c in chk))
    fx = w.k_flux(w.turn_path(1.0, S=5.0)) / w.k_flux(w.turn_path(1.0))
    log('   A coil shorter or longer than its pole keeps sin(pi S / 12 m) of the thrust: for 5 m the FLUX method gives %.4f, the formula %.4f.' % (fx, math.sin(math.pi * 5 / 12))); out['span5'] = fx
    log('   CROSSINGS.  Two lap turns that overlap along the track cannot lie in one plane: one\'s side crosses the other\'s end run.  So lap turns need the sides in one plane and')
    log('   the end runs in another, and each end run its own height: a piece that went back to a second layer would cross the runs of the first.  The turns of a NESTED coil')
    log('   (each inside the next, as a racetrack coil is wound) never cross one another, so their 17 end runs can lie in a tight bundle, with only thin ribs between them.')

    def add(code, name, made, tapes, note, buildable=True, k=4, lay=9.0, way='', S=TAU, spec=None):
        turns, H, deep = made; F = FAC * float(np.mean([k_turn(t) for t in turns])); L = float(np.mean([length(t) for t in turns])); m = 2 * rb.LOOPS_M * L * tapes; zt = [t[1][-1][1] for t in turns]; idx = np.unique(np.linspace(0, len(turns) - 1, 4).round().astype(int))
        r = dict(code=code, name=name, F=F, share=F / F_BOOK, face=2 * max(zt), turn=L, tape_m=m, tape_kg=m * TAPE_KG_M, tapes=tapes, depth=deep, H=H, zlo=min(zt), zhi=max(zt), note=note, buildable=buildable, k=k, lay=lay, way=way, S=S, sample=[turns[i] for i in idx], turns=turns, spec=spec)
        rows.append(r); log('   %-5s %-64s | %5.1f MN %5.3f | face %4.2f m | runs %4.2f to %4.2f m up, to %3.0f mm back | turn %5.2f m | %2d tapes %6.0f m %4.1f kg | %s' % (code, name, F / 1e6, F / F_BOOK, r['face'], r['zlo'], r['zhi'], deep * 1e3, L, tapes, m, m * TAPE_KG_M, note)); return r

    log(''); log('0. WHAT THE ROUNDS HAD')
    add('0a', 'the book\'s flat coil, all end runs on one line', ([(TAU, route(1.0, 0.0))], 0.0, 0.0), 30, 'cannot be built: 74 end runs in one place', False)
    zs = 0.5 + (np.arange(24) + 0.5) / 24
    add('0b', 'rounds 11 to 53: end runs 1 m back, 0.5 to 1.5 m up', ([(TAU, route(float(z), 1.0)) for z in zs], 1.0, 1.0), 30, 'with the sides going on up the face; with rounds 11 to 53\'s straight legs 31.6 (A1)')
    add('0c', 'round 54\'s nearest: 0.1 m back, 1 to 1.5 m up', ([(TAU, route(1.0 + (i + 0.5) / 48, 0.1)) for i in range(24)], 0.5, 0.1), 34, 'with straight legs 63.6 (A1)')

    log(''); log('1. LAP TURNS (the plain winding: every turn 6 m long, one step of 80.8 mm along the track from the last).  Sides in the face, end runs in one layer behind them, each at its own height.')
    for nm, k, lay in (('4 x 9', 4, 9.0), ('9 x 4', 9, 4.0)):
        for way in ('upright', 'level'):
            mk = lambda z: lap_one(z, k, lay, way); z0 = best(mk); add('1%s%s' % ('t' if k == 9 else '', way[0]), 'lap, %s stacks, end runs %s, one layer' % (nm, way), mk(z0), int(k * lay), 'thin stacks: the sides, 40.4 mm apart, leave %.1f mm of wall where 83 kV needs 16.6' % ((1 / rb.TURNS_M - w.channel(k, lay)[0]) * 1e3) if k == 9 else '', k == 4, k, lay, way, spec=('lap_one', z0))
    log('   1x. The same with end runs on both sides of the plane of the sides\' upper ends (one layer in the face, one behind): the only way to give lap turns two layers without a crossing.')
    for way in ('upright', 'level'):
        mk = lambda z: lap_two(z, 4, 9.0, way); z0 = best(mk); add('1x' + way[0], 'lap, 4 x 9 stacks, end runs %s, a layer in front and one behind' % way, mk(z0), 36, '', True, 4, 9.0, way, spec=('lap_two', z0))

    log(''); log('2. NESTED COILS WITH THE SIDES IN THE FACE AND A TIGHT BUNDLE OF END RUNS.  The 17 turns of a coil lie inside one another: the outermost 7.29 m long, the innermost 4.71 m.')
    log('   Its end runs lie nd deep and nh high.  A whole coil is 7.29 m long and coils begin 1.374 m apart, so %.1f overlap and six bundles pass any place, one above the other, 16.6 mm of wall between them.' % ((TAU + 16 * P_TURN) / w.COIL_PITCH))
    log('   The shorter and longer turns of a nested coil keep %.4f of a 6 m turn\'s thrust as a mean (FORMULA: the mean of sin(pi S / 12 m)).' % float(np.mean([math.sin(math.pi * (TAU + (N - 1 - 2 * i) * P_TURN) / 12) for i in range(N)])))
    res = {}
    for nm, k, lay in (('4 x 9', 4, 9.0), ('9 x 4', 9, 4.0)):
        for way in ('upright', 'level'):
            for nd, nh in ((1, 17), (2, 9), (3, 6), (4, 5), (5, 4), (6, 3), (9, 2), (17, 1)):
                mk = lambda z: nested_bundles(z, k, lay, way, nd, nh)
                if mk(1.0)[2] > w.GY[-1]:
                    continue                                                   # deeper than the grid of the sled's field (0.32 m): far from the best place, not worked out
                z0 = best(mk); m = mk(z0); res[(nm, way, nd, nh)] = (float(np.mean([k_turn(t) for t in m[0]])), z0)
            (nd, nh), (kk, z0) = max(((q[2:], v) for q, v in res.items() if q[:2] == (nm, way)), key=lambda a: a[1][0])
            log('      %s, %s: thrust in MN for bundles deep x high: %s' % (nm, way, ', '.join('%dx%d %.1f' % (q[2], q[3], v[0] * FAC / 1e6) for q, v in res.items() if q[:2] == (nm, way))))
            add('2%s%s' % ('t' if k == 9 else '', way[0]), 'nested, %s stacks, end runs %s, bundles %d deep x %d high' % (nm, way, nd, nh), nested_bundles(z0, k, lay, way, nd, nh), int(k * lay),
                ('thin stacks: sides 40.4 mm apart leave %.1f mm of wall where 83 kV needs 16.6' % ((1 / rb.TURNS_M - w.channel(k, lay)[0]) * 1e3) if k == 9 else '') + ('' if way == 'level' else ('; ' if k == 9 else '') + 'a quarter twist of the tape at each corner'), k == 4, k, lay, way, spec=('nested_bundles', z0, nd, nh, 1))
    log('   2x. The same with three bundles in front of the sides\' upper ends and three behind (below the bundles the sides stand in the face):')
    for way in ('upright', 'level'):
        best2 = None
        for nd, nh in ((2, 9), (3, 6), (4, 5), (5, 4), (6, 3), (9, 2)):
            mk = lambda z: nested_bundles(z, 4, 9.0, way, nd, nh, zones=2)
            if mk(1.0)[2] > w.GY[-1]:
                continue
            z0 = best(mk); v = float(np.mean([k_turn(t) for t in mk(z0)[0]]))
            if best2 is None or v > best2[0]:
                best2 = (v, nd, nh, z0)
        v, nd, nh, z0 = best2; add('2x' + way[0], 'nested, 4 x 9, end runs %s, bundles %d x %d, three in front and three behind' % (way, nd, nh), nested_bundles(z0, 4, 9.0, way, nd, nh, zones=2), 36, '' if way == 'level' else 'a quarter twist at each corner', True, 4, 9.0, way, spec=('nested_bundles', z0, nd, nh, 2))

    log(''); log('3. WHOLE FLAT COILS, ONE BEHIND ANOTHER.  Each coil is wound flat in one plane as a racetrack coil, its 17 turns nested, and nothing in it leaves its plane.  Six coils overlap,')
    log('   so they lie in six planes, each a channel and a wall behind the last.  The sides of the coils in the back planes are farther from the sled.  Tape level in the end runs:')
    log('   no twist anywhere, only bends the easy way.  "Sides forward": below the bundle every side is brought forward into the face, which the walls between sides allow for 4 x 9.')
    for nm, k, lay in (('4 x 9', 4, 9.0), ('9 x 4', 9, 4.0), ('8 x 5', 8, 5.0)):
        for way in ('level', 'upright'):
            for fw in (False, True):
                if fw and k != 4:
                    continue
                mk = lambda z: nested_planes(z, k, lay, way, forward=fw); z0 = best(mk)
                add('3%s%s%s' % ({4: '', 9: 't', 8: 'u'}[k], way[0], 'f' if fw else ''), 'flat coils in six planes, %s stacks, end runs %s%s' % (nm, way, ', sides forward' if fw else ''), mk(z0), int(k * lay), ('thin stacks fit: only one coil\'s sides lie in a plane' if k != 4 else '') + ('' if way == 'level' else '; a quarter twist at each corner'), True, k, lay, way, spec=('nested_planes', z0, fw))

    log(''); log('4. A WINDING IN TWO LAYERS, as most machines are wound: a coil\'s sides in a front plane or in the plane behind, coil by coil in turn.  That is way 3 with two planes in')
    log('   place of six: the coils of one plane still overlap three deep, so their end runs need three heights, and the band is three bundles high.')
    for nm, k, lay in (('4 x 9', 4, 9.0), ('9 x 4', 9, 4.0)):
        cu, cw = w.channel(k, lay)

        def mk(z, cu=cu, cw=cw):
            Hb = N * cw + (N - 1) * RIB; pt = cu + TG; t = []
            for plane in range(2):
                for s in range(3):
                    for i in range(N):
                        t.append((TAU + (N - 1 - 2 * i) * P_TURN, route(z + s * (Hb + TG) + (N - 1 - i) * (cw + RIB) + cw / 2, plane * pt, plane * pt)))
            return t, 3 * Hb + 2 * TG, pt + cu / 2
        z0 = best(mk); add('4' + ('t' if k == 9 else ''), 'two planes of nested coils, %s stacks, end runs upright' % nm, mk(z0), int(k * lay), 'a quarter twist at each corner', True, k, lay, 'upright')

    log(''); log('5. A WAVE WINDING.  A conductor goes up one side, along the top for a pole, down the next side, along the bottom for a pole, and on along the track (the Transrapid\'s stator is')
    log('   wound so).  Each side still has 6 m of end run; half of the conductors are on top at any place and half below, so the same %.1f end runs pass every place, and overlapping' % w.RUNS)
    log('   conductors cross as lap turns do.  The thrust, the face and the tape are those of way 1.  What changes is the coil: 34 sides in series reach over 204 m of track in place')
    log('   of 7.4 m, so a coil is not all under the sled at the sled\'s ends, and a fault takes 204 m.  No gain in thrust.  Not carried.')

    log(''); log('6. LONGER UPRIGHT SIDES, so that the end runs lie beyond the sled\'s poles.  Way 1 (4 x 9, upright, one layer) with its band begun higher:')
    for z0 in (1.0, 1.25, 1.5, 2.0):
        add('6', 'lap, one layer, band begun %.2f m up' % z0, lap_one(z0, 4, 9.0, 'upright'), 36, 'the field beyond the pole points the other way')
    if _os.path.exists(_os.path.join(w.LOGS, 'A1.json')):
        ki = w.jload('A1.json')['k_inf']; log('   With endless sides the thrust is %.1f MN, %.3f of the flat coil (A1).  Longer sides only lose.' % (ki / 1e6, ki / F_BOOK))

    log(''); log('7. SHORTER COILS (a variant, not chosen: Part D).  A coil S long has S x 12.37 end runs past a place and keeps sin(pi S / 12 m) of the thrust for an ampere.')
    for S in (5.0, 4.0):
        mk = lambda z: lap_one(z, 4, 9.0, 'upright', S=S); z0 = best(mk); add('7a', 'lap, coil %.0f m long, 4 x 9, upright, one layer' % S, mk(z0), 36, '%.0f end runs' % (S * rb.LOOPS_M), True, 4, 9.0, 'upright', S)
    (nd, nh) = max(((q[2:], v) for q, v in res.items() if q[:2] == ('4 x 9', 'upright')), key=lambda a: a[1][0])[0]
    mk = lambda z: nested_bundles(z, 4, 9.0, 'upright', nd, nh, S=5.0); z0 = best(mk); add('7b', 'nested, coil 5 m as a mean, 4 x 9, upright, bundles %d x %d' % (nd, nh), mk(z0), 36, 'six bundles kept, though 5.3 coils overlap', True, 4, 9.0, 'upright', 5.0, spec=('nested_bundles', z0, nd, nh, 1))
    mk = lambda z: nested_planes(z, 4, 9.0, 'level', S=5.0, forward=True); z0 = best(mk); add('7c', 'flat coils in six planes, coil 5 m as a mean, 4 x 9, level, sides forward', mk(z0), 36, '', True, 4, 9.0, 'level', 5.0, spec=('nested_planes', z0, True))

    log(''); log('8. OTHER WAYS A MOTOR BUILDER KNOWS, and why they are not rows above.')
    hb = N * w.channel(4, 9.0)[1] + (N - 1) * RIB; a = math.asin((hb + TG) / w.COIL_PITCH)
    log('   - Diamond coils, whose end runs climb at a slant so that coil lies beside coil: a bundle of 17 runs %.2f m high and coils %.2f m apart climb at %.0f degrees, %.2f m over half a coil.' % (hb, w.COIL_PITCH, math.degrees(a), 3 * math.tan(a)))
    log('     The band is as high as way 1\'s.  In a round machine the slant saves length along the shaft; here height is what costs.')
    log('   - Tooth coils (each coil round one tooth, none overlapping): they need iron teeth, and this stator has no iron.  As air coils 4 m long they are row 7a.')
    log('   - A ring (Gramme) winding, whose return runs lie behind the face: the return is then in the sled\'s field too.  It is rounds 11 to 53\'s fault in another form.')
    log('   - Fewer end runs in the same section: fewer turns in a coil with more current in each (not looked at: it changes Table 9.5\'s 17 turns and 2,088 A).')
    out['rows'] = rows; w.jsave(out, 'A3.json')
    if '--noflux' not in sys.argv:
        log(''); log('THE CHECK BY THE SECOND METHOD.  Four turns of each winding (the first, the last and two between): the FLUX method (Neumann\'s integral over the whole closed turn) and the FORCE method on the same four, MN.')
        from concurrent.futures import ProcessPoolExecutor
        jobs = [path(t) for r in rows for t in r['sample']]; t0 = time.time()
        with ProcessPoolExecutor(6) as ex:
            fl = list(ex.map(_flux, jobs, chunksize=2))
        n = 0; worst = 0.0
        for r in rows:
            m = len(r['sample']); a = FAC * float(np.mean(fl[n:n + m])); b = FAC * float(np.mean([k_turn(t) for t in r['sample']])); n += m; r['F_flux4'], r['F_force4'] = a, b; worst = max(worst, abs(a - b) / F_BOOK)
            log('   %-5s %-64s | FLUX %6.2f  FORCE %6.2f | %+.2f%% of 83.3' % (r['code'], r['name'], a / 1e6, b / 1e6, 100 * (a - b) / F_BOOK))
        log('   The two methods differ by at most %.2f%% of the flat coil\'s thrust.  (%.0f s)' % (100 * worst, time.time() - t0)); out['rows'] = rows; out['worst'] = worst; w.jsave(out, 'A3.json')
    log.close()


if __name__ == '__main__':
    t0 = time.time(); main(); print('done in %.0f s' % (time.time() - t0), flush=True)
