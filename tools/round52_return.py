#!/usr/bin/env python3
"""
Round 52, Parts C and D: the empty sled on its way back, the landing strip, several landing zones, a missed zone, a parked
sled moved aside; and the sled's magnets that face the floor.
Book: Orbital Ring Engineering, Volume III: Chapters 7 and 10 (a study; no default is changed, the book is not edited).
Run: runs/round51_logs/_venv/Scripts/python tools/round52_return.py [D C]     (D first: C reads its magnets)

The sled, the engine, the launch and the log folder are tools/round52_carried_sled.py's.
Report: docs/round52_carried_sled_loading_place_2026-12.md.  Formulas: docs/round52_derivations_2026-12.md.
"""
import os as _os, sys as _sys
ROOT = _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))
_sys.path.insert(0, ROOT)
_sys.path.insert(0, _os.path.join(ROOT, 'tools'))
import math
import os
import sys
import time
import warnings

import numpy as np

import round52_body as bd
import round52_carried_sled as c
from round52_carried_sled import (AL, FLOOR_TAPE, G0, L_CRAFT, L_RING, L_SLED, LOGS, M_REST, M_SC, MU0, SLED_TAPE, U_REL, V1, V2, WAVES, ZONE, Log, a_out, chain, cold, cr, damper, designs, floor_table, floors, jload,
                                  jsave, kept, ladder_model, ladders, launch, lift_run, lp, many, motor, on_ladders, outcome, r37, r40, r42, r44, r50, shape, steady, t_sea, tm)

import json

VG = (5., 10., 15., 20., 25., 30., 40., 50., 60., 80., 100., 120., 150., 200., 250., 300., 400., 500., 600., 700., 800., 1000., 1500., 2000.)
H2, N2 = cold.H2, cold.N2
WALLS = ((1e-3, 300.0, 0.4), (3e-4, 30.0, 1.3), (1e-4, 10.0, 2.2), (5e-5, 5.0, 3.0))       # waves in the ladders' walls toward the floor, for the sled on its way back [ASSUMED]


def key50():
    return json.load(open(os.path.join(ROOT, 'runs', 'round50_logs', 'sled_magnets_key.json')))['rows']['carried']


def growth(m_f, m_c, k2, c2, kinf, tau_c, vs=VG):
    """The fastest-growing bounce at each speed (round 48's bounce_growth: the roots of frame, carrier and ladder), 1/s."""
    return np.array([lp.bounce_growth(m_f, m_c, k2, c2, kinf, tau_c, v)[0] for v in vs])


def stand_off():
    """The heavy magnets moved away from the ladders by s on each side: the one-circuit model again (SIM)."""
    d = designs()['craft']
    return {s: ladder_model(d, T=r50.track_of(dict(d, clear=d['clear'] + s)), full=False) for s in (0.0, 0.05, 0.10, 0.15, 0.20, 0.30, 0.40, 0.60)}


def back_run(M, v0, hold=10.0, v1=V1, v2=V2, dec=None, **kw):
    """The empty sled braking from v0 to rest, the floor taking the weight between v2 and v1, and the set-down."""
    L = launch(csv=True); a_b = L['b_g'] * G0 if dec is None else dec; F = a_b * L['sled']; ts = v0 / a_b; M['rest_before'] = False
    tt = np.linspace(0.0, ts, 800); vv = v0 - a_b * tt; xx = v0 * tt - a_b * tt ** 2 / 2; Te = ts + hold + 2.0 + 8.0
    x2 = float(np.interp(-v2, -vv, xx)); zc, z, cur = on_ladders(M, v0)

    def sh(t, v):
        return max(0.0, min(1.0, (v2 - v) / (v2 - v1))) if t < ts else max(0.0, min(1.0, 1.0 - (t - ts - hold) / 2.0))
    kw.setdefault('waves_y', WAVES); kw.setdefault('waves_z', WALLS)
    r = bd.body(M, np.append(tt, Te), np.append(vv, 0.0), np.append(xx, xx[-1]), np.append(np.full(800, F), 0.0), a_out, sh, 0.0, Te, x_lo=x2, z_start=z, zc_start=zc, a_start=cur, **kw)
    r.update(ts=ts, a_b=a_b, x2=x2, x_stop=float(xx[-1]) - x2)
    return r


def magnets_field():
    """The heavy magnets' winding: the field across the tapes as a mean over the places looked at, and the energy of the row
    (half the ampere-turns times the flux through them, from the whole row; SIM: straight filaments)."""
    d = designs()['craft']; T = d['T']; pts = r50.directions(T, d['wm'], d['wmy'], d['NI']); B = np.array([p[0] for p in pts]); an = np.radians([p[1] for p in pts])
    n_p, n_y = 4, 3; op = ((np.arange(n_p) + 0.5) / n_p - 0.5) * d['wm']; oy = ((np.arange(n_y) + 0.5) / n_y - 0.5) * d['wmy']; lm = T.lm; q = 24; w = []
    for ps, pz, ph in T.parts:
        for a in op:
            for b in oy:
                hl, hh = lm / 2 + a, ph / 2 + a
                gx = ((np.arange(q) + 0.5) / q - 0.5) * 2 * hl; gz = pz + ((np.arange(q) + 0.5) / q - 0.5) * 2 * hh; X, Z = np.meshgrid(gx, gz)
                P = np.stack([X.ravel(), np.full(X.size, b), Z.ravel()], axis=-1); By = np.zeros(P.shape[0])
                for yr in (0.0, 2 * T.gy):
                    for m in range(-3, 4):
                        sg = 1.0 if m % 2 == 0 else -1.0
                        for ps2, pz2, ph2 in T.parts:
                            for a2 in op:
                                for b2 in oy:
                                    h2, v2 = lm / 2 + a2, ph2 / 2 + a2; y2 = yr + b2 + (1e-4 if abs(b2 - b) < 1e-9 else 0.0)
                                    k = [np.array([m * T.tau - h2, y2, pz2 - v2]), np.array([m * T.tau + h2, y2, pz2 - v2]), np.array([m * T.tau + h2, y2, pz2 + v2]), np.array([m * T.tau - h2, y2, pz2 + v2])]
                                    for e in range(4):
                                        By += sg * ps2 * d['NI'] / (n_p * n_y) * r42.b_seg(P, k[e], k[(e + 1) % 4])[:, 1]
                w.append(abs(ps * float(np.mean(By)) * 4 * hl * hh) * d['NI'] / (n_p * n_y))
    return dict(B=float(B.max()), across=float(np.mean(B * np.cos(an))), across_max=float((B * np.cos(an)).max()), E=0.5 * sum(w) * 4 * ZONE / T.tau)


def ramp_heat(x0, x1, mf):
    """J in all the heavy magnets' tape when their current goes from x0 to x1 of the launch's (N6): a strip full of its critical
    current in a field across it that moves by dB takes Ic w dB / 4 on each meter."""
    d = designs()['craft']; tape = tm.tape12('theva_ap', 20.0, None, 'design'); xs = np.linspace(x0, x1, 60)
    Ic = np.array([tape(max(x * mf['B'], 0.1)) for x in xs])
    return float(np.sum(0.5 * (Ic[1:] + Ic[:-1]) * np.abs(np.diff(xs)) * mf['across']) * 0.012 / 4 * d['tape_km'] * 1e3 * ZONE)


def go_around(D):
    """The empty sled that has missed a zone at 120 m/s: it speeds up over half the distance to the next and brakes over the other
    half, with the motor's thrust up to 5 km/s and its power above (FORMULA, stepped).  Seconds, and the greatest speed."""
    m = launch(csv=True)['sled']; F0 = motor()['F']; v, x, t = V2, 0.0, 0.0
    while x < D / 2 and v < U_REL:
        v += F0 * min(1.0, 5000.0 / v) / m * 0.5; x += v * 0.5; t += 0.5
    return 2 * t, v


def part_d():
    log = Log('partD_floor_facing_magnets.txt'); out = {}; d = designs(); L = launch(csv=True); x2 = float(np.interp(V2, L['s_v'], L['s_x'])); keep = r44.tape_for; a0 = r40.a_rest(); b50 = key50()
    laps = (L['km'] + L['b_km']) * 1e3 / L_RING; t_f = (L['minutes'] + L['b_min']) * 60 + (1 - laps % 1.0) * L_RING / U_REL
    log('Part D.  The sled\'s magnets that face the floor, on the Theva AP tape at 20 K (its lowest value over the angles), sized for the pull and for the cold.  FORMULA: round 44\'s floor() with the coil sides\' width free;')
    log('   the cryostat\'s wall 20 mm from the winding (round 42\'s count); heat with round 44\'s figures for walls and straps, as round 50 used them.  The heaviest launch: %.0f minutes in flight with one loading place.' % (t_f / 60))
    log('   %-28s | %8s %8s | %8s %8s | %8s | %9s %9s | %8s %8s | %7s %7s' % ('pole pitch, side\'s width', 'craft', 'rest', 'all', 'floor', 'surface', 'to 20 K', 'to shield', 'H2 kg', 'N2 kg', 'sled T', 'floor T'))
    log('   %-28s | %8s %8s | %8s %8s | %8s | %9s %9s |' % ('', 'kg/m', 'kg/m', 't', 't', 'm2/m', 'kW', 'kW')); rows = {}
    for tau in (2.0, 4.0):
        for wcf in (0.6, 0.4, 0.3, 0.2, 0.15, 0.10, 0.07, 0.05):
            try:
                r44.tape_for = cr.tape_of
                a = r44.floor(tau=tau, wcf=wcf, kappa=None, a=a0, load_kgm=M_SC / L_CRAFT + M_REST + d['craft']['m_mag'], track=FLOOR_TAPE, sled=SLED_TAPE)
                b = r44.floor(tau=tau, wcf=wcf, kappa=None, a=a0, load_kgm=M_REST + d['rest']['m_mag'], track=FLOOR_TAPE, sled=SLED_TAPE)
            finally:
                r44.tape_for = keep
            if a is None or b is None or not np.isfinite(a['m_sled'] * b['m_sled'] * a['m_track'] * b['m_track']):
                log('   %-28s | the tape does not make it' % ('%g m, %.2f m' % (tau, wcf * tau))); continue
            area = sum((8.0 / tau) * (2 * (f['wc'] + f['ds']) + 8 * r42.CRYO_WALL) * n for f, n in ((a, ZONE), (b, L_SLED - ZONE)))
            As = r44.RATE * (M_SC + L['sled']) * a0 / r44.STRAP_STRESS
            q20 = r44.MLI_COLD * area + As / r44.STRAP_LEN * r44.K_INT_77[20.0]; q77 = r44.MLI_WARM * area + As / r44.STRAP_LEN * cold.K_77_300
            o = dict(tau=tau, wc=wcf * tau, craft=a['m_sled'], rest=b['m_sled'], t=(a['m_sled'] * ZONE + b['m_sled'] * (L_SLED - ZONE)) / 1e3, floor=(a['m_track'] * (ZONE + x2) + b['m_track'] * (L_SLED - ZONE)) / 1e3, area=area, q20=q20, q77=q77,
                     h2=q20 * t_f / H2['h_fg'], n2=q77 * t_f / N2['h_fg'], B=a['Bs'], Bt=a['Bt'], NI=a['NIs'], NIb=b['NIs'], straps=As, stiff=-a['stiff'])
            rows['%g m, %.2f m' % (tau, wcf * tau)] = o
            log('   %-28s | %8.1f %8.2f | %8.1f %8.0f | %8.2f | %9.2f %9.1f | %8.0f %8.0f | %7.2f %7.2f' % ('%g m, %.2f m' % (tau, wcf * tau), o['craft'], o['rest'], o['t'], o['floor'], area / L_SLED, q20 / 1e3, q77 / 1e3, o['h2'], o['n2'], o['B'], o['Bt']))
    out['rows'] = rows; w = rows['2 m, 1.20 m']
    log('   (floor: the loading place\'s own coils for that layout, %.0f m, in nitrogen.  The bearing\'s magnets beside it: %.2f kW and %.1f kW, 24,318 m2, 2.43 m2 on a meter.)' % (L_SLED + x2, b50['heat_to_20K_with_shield_kW'], b50['heat_to_shield_kW']))
    pk = min((o for o in rows.values() if o['floor'] <= 1.25 * w['floor'] and o['tau'] == 2.0), key=lambda o: o['q77']); p4 = min((o for o in rows.values() if o['tau'] == 4.0 and o['floor'] <= 1.25 * w['floor']), key=lambda o: o['q77'])
    log(); log('   NARROWER COIL SIDES (the least cold for a floor no more than a quarter heavier).  From 1.2 m to %.2f m: the sled\'s magnets %.0f t in place of %.0f t, the floor %.0f t in place of %.0f t, the cold surface %.0f m2 in place of %.0f.' % (pk['wc'], pk['t'], w['t'], pk['floor'], w['floor'], pk['area'], w['area']))
    log('   FEWER CRYOSTATS.  A pole every 4 m has half as many sides: the best is %.2f m wide, %.0f m2, %.0f t on the sled and %.0f t of floor.  It holds the gap with %.0f%% of the stiffness and pushes off the middle with the same.' % (p4['wc'], p4['area'], p4['t'], p4['floor'], 100 * p4['stiff'] / pk['stiff']))
    log('   ONE FLAT CRYOSTAT under the whole 8 m: %.0f m2, more than %.0f.' % (2 * 8.1 * L_SLED, pk['area']))
    cm = pk['t'] * 1e3 / (1 + r37.STRUCT); Qw = cm * 4.08e3
    log('   LET WARM ONCE THE LADDERS HAVE THE WEIGHT, and cooled again for the landing: %.0f t of cold mass from 70 K to 20 K takes %.0f MJ (4.08 kJ/kg, round 45), %.0f kg of hydrogen if only its boiling is used.  Kept cold they take %.0f kg in the whole flight.  Letting them' % (cm / 1e3, Qw / 1e6, Qw / H2['h_fg'], pk['h2']))
    log('      warm would pay only past %.1f hours of flight, and the shield\'s nitrogen boils either way.' % (Qw / pk['q20'] / 3600)); out['warm'] = dict(Q=Qw, h2=Qw / H2['h_fg'], hours=Qw / pk['q20'] / 3600)
    a, b = b50['heat_to_20K_with_shield_kW'] * 1e3, b50['heat_to_shield_kW'] * 1e3
    log(); log('THE SLED\'S COLD FOR THE HEAVIEST LAUNCH, %.0f minutes in flight, behind a shield cooled with nitrogen:' % (t_f / 60)); log('   %-58s | %9s %10s | %9s %9s' % ('', 'to 20 K', 'to shield', 'H2 kg', 'N2 kg')); out['total'] = {}
    for nm, p, q in (('the bearing\'s magnets alone (round 50)', a, b), ('with the floor-facing magnets as laid out (1.2 m wide)', a + w['q20'], b + w['q77']), ('with them %.2f m wide' % pk['wc'], a + pk['q20'], b + pk['q77']), ('with a pole every 4 m, %.2f m wide' % p4['wc'], a + p4['q20'], b + p4['q77'])):
        out['total'][nm] = [p, q, p * t_f / H2['h_fg'], q * t_f / N2['h_fg']]; log('   %-58s | %6.2f kW %7.1f kW | %9.0f %9.0f' % (nm, p / 1e3, q / 1e3, *out['total'][nm][2:]))
    out.update(carry=pk, t_f=t_f, wide=w, pk4=p4); jsave(out, 'partD.json'); log.close()


def part_c():
    log = Log('partC_the_way_back.txt'); out = {}; L = launch(csv=True); d = designs(); lad = ladders(); fl, flb, fle = floors(); mo = motor(); a0 = r40.a_rest()
    mfz = M_REST + fl['m_sled']; mcz = d['craft']['m_mag']; mfr = M_REST + flb['m_sled']; mcr = d['rest']['m_mag']; kc, kr = d['craft']['stiff'], d['rest']['stiff']; cc, crr = damper(); lc, lr = lad['craft'], lad['rest']
    log('Part C.  The empty sled on its way back.  In the spacecraft\'s place: %.0f kg of magnets on %.0f kg of frame on each meter (round 48: 1,068 on 368).  Along the rest: %.0f on %.0f.  Sled %.0f t.' % (mcz, mfz, mcr, mfr, L['sled'] / 1e3))
    # ---- 1a
    log(); log('1a. STAYING UP (SIM for the ladder; the load at each speed from the launch).  The whole sled on its ladders at a steady speed.')
    log('   %8s %8s | %10s %10s | %9s %10s %12s' % ('m/s', 'load g', 'heavy mm', 'rest mm', 'drag kN', 'motor MW', 'K, hottest')); rows = []; hot = [max(l['hot'][l['v'].index(100.0)]) for l in (lc, lr)]
    for v in (3., 4., 5., 7., 10., 15., 20., 30., 50., 80., 100., 120., 150., 200., 300., 500., 700., 1000., 2000., 4000., 10000.):
        g = abs(float(a_out(v))); r = []; P = 0.0; K = 0.0; ok = True
        for l, m, n, ht in ((lc, mfz + mcz, ZONE, hot[0]), (lr, mfr + mcr, L_SLED - ZONE, hot[1])):
            zf, gg, gp = shape(l); Pz = l['kinf'] * gg * gp * lp.one_pole(v / l['vc']); k = int(np.argmax(Pz))
            if Pz[k] < m * g:
                ok = False; r.append(None); continue
            z = float(np.interp(m * g, Pz[:k + 1], zf[:k + 1])); p = l['Dp'] * float(np.interp(z, zf, gg)) ** 2 * lp.one_pole(v / l['vc']); P += p * n; r.append(z); K += p * n / v / (l['kgm'] * AL['c']) * ht
        rows.append([v, g / G0, r[0], r[1], P / v if ok else None, P if ok else None, K if ok else None])
        log('   %8.0f %8.3f | %10s %10s | %9s %10s %12s' % (v, g / G0, *['%.1f' % (x * 1e3) if x is not None else 'NOT HELD' for x in r], *(('%.1f' % (P / v / 1e3), '%.2f' % (P / 1e6), '%.1f' % K) if ok else ('-', '-', '-'))))
    out['steady'] = rows; lo = []
    for l, m in ((lc, mfz + mcz), (lr, mfr + mcr)):
        zf, gg, gp = shape(l); lo.append(l['vc'] / math.sqrt(float((l['kinf'] * gg * gp).max()) / (m * a0) - 1))
    q = [(x[6], x[0]) for x in rows if x[6] is not None and x[0] >= 10]; v20 = float(np.interp(-20.0, [-a for a, b in q], [b for a, b in q]))
    log('   The ladders carry the heavy magnets\' place down to %.1f m/s and the rest of the sled down to %.1f m/s, with the magnets at the place of the greatest push (FORMULA).  The ladders\' heat sets a higher limit: 20 K a pass (round 42\'s rule) at %.0f m/s.' % (*lo, v20)); out['v_lost'] = lo; out['v20'] = v20
    # ---- 1b
    log(); log('1b. THE BOUNCE (FORMULA: the roots of a meter of frame, its magnets and the ladder\'s circuit).  Growth in a second; minus: it dies.  The doubling time is 0.693 over the growth.')
    vf = np.geomspace(5, 5000, 700); G = lambda mf_, k_, c_, ki, ta: growth(mf_, mcz, k_, c_, ki, ta, vf); folds = lambda g, v0=1000.0: float(np.trapezoid(np.where(vf <= v0, np.maximum(g, 0.0), 0.0), vf) / (L['b_g'] * G0)) / math.log(2); gh = growth(mfz, mcz, kc, cc, lc['kinf'], lc['tau_c']); gr = growth(mfr, mcr, kr, crr, lr['kinf'], lr['tau_c'])
    log('   %-34s %s' % ('m/s', ' '.join('%6.0f' % v for v in VG))); log('   %-34s %s' % ('heavy magnets, as launched', ' '.join('%6.1f' % x for x in gh))); log('   %-34s %s' % ('the rest of the sled', ' '.join('%6.1f' % x for x in gr)))
    gf = G(mfz, kc, cc, lc['kinf'], lc['tau_c']); s = np.where(gf > 0)[0]; out['bounce'] = dict(v=VG, heavy=gh.tolist(), rest=gr.tolist(), range=None)
    if len(s):
        out['bounce']['range'] = [float(vf[s[0]]), float(vf[s[-1]]), float(vf[int(np.argmax(gf))]), float(gf.max())]
        out['folds'] = folds(gf); log('   As launched it grows from %.0f to %.0f m/s, fastest at %.0f m/s: %.1f in a second, a doubling time of %.3f s.  Braking through that band at %.1f m/s2 the bounce doubles %.0f times over.' % (*out['bounce']['range'], math.log(2) / gf.max(), L['b_g'] * G0, folds(gf)))
        log('   "Doublings" below: how many times over the bounce doubles while the sled brakes from 1,000 m/s to rest (2 is 4 times as large, 10 is a thousand times).')
    log(); log('   REMEDY 1: THE HEAVY MAGNETS\' CURRENT RUN DOWN.  The largest growth at any speed from 5 to 5,000 m/s.'); R1 = []
    for m in (1.0, 0.8, 0.6, 0.5, 0.4, 0.3, 0.2, 0.1, 0.05):
        g = G(mfz, kc, cc, lc['kinf'] * m * m, lc['tau_c']); zf, gg, gp = shape(lc); P = lc['kinf'] * m * m * gg * gp * lp.one_pole(200 / lc['vc']); k = int(np.argmax(P)); z = float(np.interp((mfz + mcz) * a0, P[:k + 1], zf[:k + 1])) if P[k] > (mfz + mcz) * a0 else None
        R1.append([m, float(g.max()), float(vf[int(np.argmax(g))]), z, folds(g)]); log('      %3.0f%% of the current: %+6.2f /s, at %4.0f m/s; %5.1f doublings; at 200 m/s they ride %s' % (100 * m, g.max(), vf[int(np.argmax(g))], folds(g), '%.1f mm low' % (z * 1e3) if z else 'NOWHERE: not held'))
    log('   REMEDY 2: THE HEAVY MAGNETS MOVED AWAY FROM THE LADDERS, on both faces of each wall (SIM for the ladder).'); so = kept('standoff', stand_off); R2 = []
    for st, l in so.items():
        g = G(mfz, kc, cc, l['kinf'], l['tau_c']); x = l['kinf'] / lc['kinf']; R2.append([st, x, l['tau_c'], float(g.max()), float(vf[int(np.argmax(g))]), l['kap'], l['kinf'], folds(g)])
        log('      %3.0f mm further: the ladder\'s push falls to %5.1f%%, as with %3.0f%% of the current; %+6.2f /s, at %4.0f m/s; %5.1f doublings; at 200 m/s they ride %.1f mm low' % (st * 1e3, 100 * x, 100 * math.sqrt(x), g.max(), vf[int(np.argmax(g))], folds(g), (mfz + mcz) * a0 / l['kinf'] / lp.one_pole(200 / 21.2) * 1e3))
    log('   REMEDY 3: A WEIGHT IN THE SPACECRAFT\'S PLACE.'); R3 = []
    for w in (0., 200., 400., 600., 1000., 2000., 4000.):
        g = G(mfz + w, kc, cc, lc['kinf'], lc['tau_c']); R3.append([w, float(g.max()), float(vf[int(np.argmax(g))]), folds(g)]); log('      %5.0f kg on a meter, %4.0f t: %+6.2f /s, at %4.0f m/s; %5.1f doublings' % (w, w * ZONE / 1e3, g.max(), vf[int(np.argmax(g))], folds(g)))
    log('   REMEDY 4: THE SAME DAMPER AND SPRING SET SOFTER FOR THE WAY BACK.  They are set for 25 t on a meter.  On the empty sled they tie the light frame fast to the magnets, and the two bounce as one.  Set softer, the frame swings against the magnets and takes their bounce out.'); R4 = []
    cs = (1.0, 0.5, 0.3, 0.2, 0.15, 0.1, 0.07, 0.05, 0.03, 0.02); log('      largest growth, /s.  Across: the damper over the launch\'s %.2f MN s/m.  Down: the spring over the launch\'s %.0f MN/m.' % (cc / 1e6, kc / 1e6)); log('      %8s | %s' % ('spring', ' '.join('%7.2f' % x for x in cs)))
    for k2 in (1.0, 0.7, 0.5, 0.35, 0.25, 0.15, 0.1):
        row = [float(G(mfz, kc * k2, cc * x, lc['kinf'], lc['tau_c']).max()) for x in cs]; R4.append([k2] + row); log('      %8.2f | %s' % (k2, ' '.join('%+7.1f' % x for x in row)))
    xs = np.geomspace(0.015, 1.0, 60); E1 = np.array([G(mfz, kc, cc * x, lc['kinf'], lc['tau_c']).max() for x in xs]); i = int(np.argmin(E1)); out.update(R1=R1, R2=R2, R3=R3, R4=dict(c=cs, rows=R4))
    log('      The damper alone, with the spring as it is: at best %+.1f /s (at %.2f of the launch\'s damper).  Not enough.' % (E1[i], xs[i]))
    gs = [(float(G(mfz, kc * k2, cc * x, lc['kinf'], lc['tau_c']).max()), k2, x) for k2 in (0.30, 0.25, 0.20, 0.15) for x in np.geomspace(0.02, 0.1, 25)]; g0, k2b, cb_ = min(gs, key=lambda q: (round(q[0], 1), -q[1])); cb = cc * cb_; kb = kc * k2b
    okc = [x for g_, k2, x in gs if k2 == k2b and g_ < 0]; gl = G(M_SC / ZONE + mfz, kb, cb, lc['kinf'], lc['tau_c']); l1 = G(M_SC / ZONE + mfz, kc, cc, lc['kinf'], lc['tau_c'])
    out['soft'] = dict(k2=k2b, c=cb_, k=kb, cc=cb, empty=g0, loaded=float(gl.max()), loaded_as=float(l1.max()), ok=[float(min(okc)), float(max(okc))] if okc else None, sag=(mfz) * a0 / kb, sag_loaded=(M_SC / ZONE + mfz) * 12.6 * G0 / kb)
    log('      Both: a spring of %.2f of the launch\'s (%.1f MN/m) with a damper of %.3f (%.0f kN s/m): %+.1f /s at the worst speed, so it dies at every speed.  With that spring any damper from %.3f to %.3f does.' % (k2b, kb / 1e6, cb_, cb / 1e3, g0, min(okc), max(okc)))
    log('      Under the loaded sled the soft setting gives %+.2f /s (the launch\'s own %+.2f), and the spring would give %.0f mm at the release.  So it is a setting for the way back only: two settings, changed when the spacecraft has gone.' % (gl.max(), l1.max(), out['soft']['sag_loaded'] * 1e3))
    # ---- 1c
    E = lambda **k: chain(False, **k)
    jobs = {'C_as': lambda: back_run(E(), 1000.0), 'C_damp': lambda: back_run(E(c_craft=cb, k2_craft=kb), 1000.0), 'C_damp_half': lambda: back_run(E(c_craft=cb, k2_craft=kb), 1000.0, dt=2.5e-4), 'C_damp_push': lambda: back_run(E(c_craft=cb, k2_craft=kb), 1000.0, kmot_sign=-1.0), 'C_damp_5km': lambda: back_run(E(c_craft=cb, k2_craft=kb), 5000.0),
            'C_load_soft': lambda: lift_run(chain(c_craft=cb, k2_craft=kb)), 'C_damp_wave': lambda: back_run(E(c_craft=cb, k2_craft=kb), 1000.0, waves_z=tuple((10 * A, l_, f_) for A, l_, f_ in WALLS))}
    for m in (0.5, 0.3, 0.1):
        jobs['C_mag_%g' % m] = lambda m=m: back_run(E(mag=m), 1000.0)
    for st in (0.1, 0.2, 0.3, 0.4):
        jobs['C_so_%g' % st] = lambda st=st: back_run(E(craft_lad=so[st]), 1000.0)
    for w in (600., 2000., 4000.):
        jobs['C_w_%g' % w] = lambda w=w: back_run(E(weight=w), 1000.0)
    jobs['C_as_half'] = lambda: back_run(E(), 1000.0, dt=2.5e-4)
    jobs['C_comb'] = lambda: back_run(E(craft_lad=so[0.2], c_craft=cb * so[0.2]['kinf'] / lc['kinf'], k2_craft=kb * so[0.2]['kinf'] / lc['kinf']), 1000.0)
    HV = (150., 200., 300., 500., 700., 1000., 2000.)
    for v in HV:
        jobs['C_hold_as_%g' % v] = lambda v=v: steady(E(), v, 30.0, F=0.0, waves_z=((1e-5, 7.0, 0.0),)); jobs['C_hold_damp_%g' % v] = lambda v=v: steady(E(c_craft=cb, k2_craft=kb), v, 30.0, F=0.0, waves_z=((1e-5, 7.0, 0.0),))
    r = many(jobs)

    def say(nm, k):
        q = r[k]; b = q['big']; log('      %-72s | heavy %6.1f mm, rest %5.1f mm, across %5.2f mm | %s' % (nm, b['zc_zone'] * 1e3, b['zc_rest'] * 1e3, max(b['y_zone'], b['y_rest']) * 1e3, outcome(q))); out.setdefault('runs', {})[k] = dict(big=b, o=outcome(q))
    log(); log('1c. THE SAME IN TIME (SIM).  The empty sled brakes from 1,000 m/s at %.1f m/s2 to rest; the floor takes it from 120 to 80 m/s; it stands 10 s and is set down.  Waves in the walls: 1 mm at 300 m, 0.3 at 30 m, 0.1 at 10 m, 0.05 at 5 m [ASSUMED].  Largest offsets.' % (L['b_g'] * G0))
    for nm, k in (('as launched', 'C_as'), ('   the same, half the time step', 'C_as_half'), ('heavy magnets at 50% of their current', 'C_mag_0.5'), ('at 30%', 'C_mag_0.3'), ('at 10%', 'C_mag_0.1'), ('moved 100 mm away', 'C_so_0.1'), ('moved 200 mm away', 'C_so_0.2'), ('moved 300 mm away', 'C_so_0.3'), ('moved 400 mm away', 'C_so_0.4'),
                  ('600 kg on a meter in the spacecraft\'s place', 'C_w_600'), ('2,000 kg on a meter', 'C_w_2000'), ('4,000 kg on a meter', 'C_w_4000'), ('spring and damper set soft', 'C_damp'), ('   the same, half the time step', 'C_damp_half'), ('   the same, the walls\' waves ten times as large', 'C_damp_wave'),
                  ('   the same, from 5,000 m/s', 'C_damp_5km'), ('   the same, the motor pushes to the middle', 'C_damp_push'), ('THE LOADED sled\'s lift and hand-over, left at that soft setting', 'C_load_soft')):
        say(nm, k)
    log('   HELD AT A STEADY SPEED for 30 s, with a wave of 0.01 mm every 7 m in the walls to start it:')
    for v in HV:
        a, b = r['C_hold_as_%g' % v], r['C_hold_damp_%g' % v]; log('      %5.0f m/s: as launched %-28s; set soft %s' % (v, outcome(a) + ' (%.1f mm)' % (a['big']['zc_zone'] * 1e3), outcome(b) + ' (%.1f mm)' % (b['big']['zc_zone'] * 1e3))); out.setdefault('hold', {})['%g' % v] = [outcome(a), outcome(b)]
    # ---- 1d
    log(); log('1d. WHAT RUNNING THE CURRENT DOWN COSTS (SIM for the field, FORMULA N6 for the tape\'s heat).'); mf = kept('magfield', magnets_field); cm = mcz * ZONE / (1 + r37.STRUCT); out['ramp'] = dict(mf)
    log('   The heavy magnets hold %.2f GJ of field.  The field across their tapes is %.1f T as a mean over the places looked at (%.1f T at the most), in %.0f km of tape.' % (mf['E'] / 1e9, mf['across'], mf['across_max'], d['craft']['tape_km'] * ZONE))
    for x in (0.5, 0.3, 0.1):
        Q = ramp_heat(1.0, x, mf); out['ramp']['%g' % x] = Q
        log('   Down to %2.0f%%: the tape takes %.0f MJ, which boils %.0f kg of hydrogen, and as much again on the way up.  Left in the magnets\' %.0f t it is %.1f kJ on each kilogram; 4.08 kJ/kg warms them from 20 K to 70 K (round 45).' % (100 * x, Q / 1e6, Q / H2['h_fg'], cm / 1e3, Q / cm / 1e3))
    # ---- 2
    log(); log('2. THE STOP, AND THE STRIP.'); ab = L['b_g'] * G0; stop = V2 ** 2 / (2 * ab); x2 = float(np.interp(V2, L['s_v'], L['s_x'])); n1, n2 = L_SLED + stop, L_SLED + x2; strip = 1.5 * max(n1, n2)
    log('   The stop: the floor has to be under the whole sled from 120 m/s on, and the sled runs %.0f m more at %.1f m/s2: %.0f m.  The launch: the sled runs %.0f m to 120 m/s: %.0f m.  1.5 times the longer: %.0f m.' % (stop, ab, n1, x2, n2, strip))
    log('   A strip of that length leaves %.0f m to stop in: %.0f times what the motor needs, or a stop at %.2f m/s2.' % (strip - L_SLED, (strip - L_SLED) / stop, V2 ** 2 / 2 / (strip - L_SLED)))
    q = floor_table(FLOOR_TAPE, SLED_TAPE, x2); heavy = 1.5 * (ZONE + x2); S = {}
    for nm, seg in (('a launch facility (launches and landings)', (('heavy', heavy), ('empty', strip - heavy))), ('a landing strip only', (('empty', strip),))):
        a = np.sum([(q[k]['kgm'] * n, q[k]['tape'] * n, q[k]['q70'] * n) for k, n in seg], axis=0); S[nm] = a.tolist() + [a[2] * cr.ww(70.0, w) for w in ('book', 'plants 400', 'plants 300')]
        log('   %-42s %s: %.0f t, %.0f t of it tape; heat %.0f kW at 70 K; compressors %.1f MW by the book\'s rule, %.2f and %.2f MW by plants as built at 400 and 300 K.  Spread over the ring %.4f kg on a meter.' % (
            nm, ' + '.join('%.0f m at %.1f kg/m' % (n, q[k]['kgm']) for k, n in seg), a[0] / 1e3, a[1] / 1e3, a[2] / 1e3, *[x / 1e6 for x in S[nm][3:]], a[0] / L_RING))
    log('   (The empty sled may stop anywhere on the strip, so all of it but the launch\'s own heavy length is sized for the heavy magnets\' place on the empty sled, %.0f kg on a meter: coils of %.1f kg/m.)' % (mfz + mcz, q['empty']['kgm'])); out['strip'] = dict(stop=stop, n1=n1, n2=n2, strip=strip, heavy=heavy, S=S, x2=x2, empty=q['empty'])
    # ---- 3
    J = jload('partD.json'); b50 = key50(); q20 = b50['heat_to_20K_with_shield_kW'] * 1e3 + J['carry']['q20']; q77 = b50['heat_to_shield_kW'] * 1e3 + J['carry']['q77']
    log(); log('3. WHAT SEVERAL LANDING ZONES SAVE.  Evenly spaced.  The sled coasts at its release speed and brakes into the next zone (round 44\'s rule).  Cold: %.2f kW at 20 K and %.1f kW at the shield, the bearing\'s magnets and the floor-facing ones as Part D leaves them.' % (q20 / 1e3, q77 / 1e3)); out['zones'] = {}
    for nm, vs, m in (('Cargo, 30 km/s over the casing, 5,000 t', None, 5000.0), ('Transfer to the Moon, 500 t', 10.5e3, 500.0), ('Transfer to geosynchronous orbit, 500 t', 9.8e3, 500.0)):
        v = U_REL if vs is None else vs - r40.V_CAS; LL = launch(v, m); D = (LL['km'] + LL['b_km']) * 1e3; log('   %s: launch %.1f min, braking %.1f min, %.2f laps in the two (SIM).' % (nm, LL['minutes'], LL['b_min'], D / L_RING)); log('      %6s %10s | %9s %11s %9s | %9s %9s' % ('zones', 'apart, km', 'coast min', 'in flight', 'of one', 'H2 kg', 'N2 kg')); zz = []
        for n in (1, 2, 3, 4, 6, 8, 12, 24):
            g = L_RING / n; t = (math.ceil(D / g - 1e-9) * g - D) / v / 60.0; tf = LL['minutes'] + LL['b_min'] + t; zz.append([n, g / 1e3, t, tf, tf * 60 * q20 / H2['h_fg'], tf * 60 * q77 / N2['h_fg']])
            log('      %6d %10.0f | %9.1f %7.1f min %8.0f%% | %9.0f %9.0f' % (n, g / 1e3, t, tf, 100 * tf / zz[0][3], zz[-1][4], zz[-1][5]))
        out['zones'][nm] = zz
    log('   (The Anomaly\'s sector, 117 W to 2 W, is %.0f km of the ring.  A zone in it is a landing strip with no people.)' % (115.0 / 360 * L_RING / 1e3))
    # ---- 4
    log(); log('4. A SLED THAT MISSES A ZONE, or finds it not ready.  If it has not yet handed over it is still on its ladders, and goes on to the next.  (a) Held at a steady speed.  (b) Sped up and braked again (FORMULA on the motor\'s thrust and power).')
    log('      %6s %10s | %s | %s' % ('zones', 'apart, km', ' '.join('%19s' % ('held at %g m/s' % v) for v in (300, 1000, 5000)), '(b)')); out['miss'] = []
    for n in (1, 2, 3, 4, 6, 8, 12, 24):
        g = L_RING / n; t2, vt = go_around(g); k = [(g / v / 60, g / v * q20 / H2['h_fg']) for v in (300., 1000., 5000.)]; out['miss'].append([n, g / 1e3, k, t2 / 60, vt, t2 * q20 / H2['h_fg']])
        log('      %6d %10.0f | %s | %5.0f min, %4.0f kg of hydrogen, up to %.1f km/s' % (n, g / 1e3, ' '.join('%8.0f min, %4.0f kg' % x for x in k), t2 / 60, t2 * q20 / H2['h_fg'], vt / 1e3))
    pw = {x[0]: x[5] for x in rows}; out['per_hour'] = [3600 * q20 / H2['h_fg'], 3600 * q77 / N2['h_fg']]
    log('   Holding it up costs the motor %.1f MW at 300 m/s, %.1f MW at 1,000 m/s and %.1f MW at 4,000 m/s.  What runs out is the sled\'s cold: each hour takes %.0f kg of hydrogen and %.0f kg of nitrogen.' % (pw[300.] / 1e6, pw[1000.] / 1e6, pw[4000.] / 1e6, *out['per_hour']))
    # ---- 5
    log(); log('5. MOVING A PARKED SLED ASIDE (FORMULA on Part A\'s floor).'); kf = -fl['stiff'] / fl['q']; hw = 0.775 + 0.05; k_, w_ = lp.floor_waves(fl); R = float((w_ * np.exp(-k_ * hw)).sum())
    log('   a. LIFTED OVER THE WALLS.  The walls are 0.775 m high (round 50) and the magnets reach down both faces, so the sled has to rise %.2f m.  There the floor pushes with %.2f of what it does at the middle line, so its coils and the sled\'s would need %.1f times the ampere-turns each (%.1f times the product).' % (hw, R, math.sqrt(1 / R), 1 / R))
    log('   b. THE FLOOR AS A SLOW MOTOR.  The floor\'s coils run along the track, a pole every 2 m across it.  If neighboring coils are fed apart, the pattern can be moved sideways and the sled goes with it.  The push across is the weight times tan(the angle by which the sled trails).'); rr = []
    for ang in (2.0, 5.0, 10.0):
        a = a0 * math.tan(math.radians(ang)); rr.append([ang, a, fl['q'] * math.tan(math.radians(ang)), [2 * math.sqrt(W / a) for W in (12.0, 20.0)]])
        log('      %4.0f degrees, %3.0f mm behind: %.2f m/s2; %.1f kN on each meter under the spacecraft, %.2f along the rest; %.1f MN on a loaded sled (%.0f t at sea level).  12 m in %.0f s, 20 m in %.0f s, speeding up half the way and slowing down the other half.' % (
            ang, math.radians(ang) * 2.0 / math.pi * 1e3, a, rr[-1][2] / 1e3, flb['q'] * math.tan(math.radians(ang)) / 1e3, a * (L['sled'] + M_SC) / 1e6, t_sea(a * (L['sled'] + M_SC)), *rr[-1][3]))
    td = math.log(2) / math.sqrt(a0 * kf); tape_m = {k: q[k]['tape'] / r42.TAPE_KGM for k in ('heavy', 'light')}; ql = {}
    for k in tape_m:
        Ba = q[k]['B']; ic = float(cr.tape_of(FLOOR_TAPE)(Ba)); x = Ba / MU0 / (ic / (math.pi * 0.012)); ql[k] = 0.012 * ic * Ba * ((2 / x) * (x - math.log(2) + math.log1p(math.exp(-2 * x))) - math.tanh(x))
    Qm = 3.0 * (ql['heavy'] * tape_m['heavy'] * ZONE + ql['light'] * tape_m['light'] * (L_SLED - ZONE)); Qs = S['a launch facility (launches and landings)'][2]
    log('      The sled runs off a standing pattern with a doubling time of %.2f s, so the pattern has to follow the sled\'s measured place, by control.  Each coil\'s current turns over once for every 4 m: over 12 m the tape under a loaded sled takes at most %.0f MJ (FORMULA: a strip in a' % (td, Qm / 1e6))
    log('      field across it, round 48\'s T1), %.0f kg of nitrogen, what the strip\'s standing heat brings in %.0f minutes.' % (Qm / N2['h_fg'], Qm / Qs / 60)); out['aside'] = dict(R=R, rows=rr, td=td, Q=Qm)
    log('   c. ENDWISE, AS A TRAIN LEAVES A LINE.  A side track that leaves at a small angle, the sled moving along itself on the floor.  Frame across the track: E I = %.2e N m2, its edges 4 m from the middle.  12 m sideways by two equal curves:' % lp.frame_ei()[1])
    for Rr in (5e3, 20e3, 50e3):
        ang = math.sqrt(12.0 / Rr); Ls = 2 * Rr * ang; op = 10.0 / ang; out['aside']['R%g' % Rr] = [Ls, op, 4.0 / Rr]
        log('      curves of %2.0f km: over %4.0f m; the frame\'s edge is strained %.3f%%; it leaves the line at up to %.1f degrees, so each wall it crosses is open over about %.0f m [a sled 10 m wide, ASSUMED]; at 10 m/s a sled of 10 km is clear in %.0f minutes.' % (Rr / 1e3, Ls, 400.0 / Rr, math.degrees(ang), op, (L_SLED + Ls) / 10.0 / 60))
    log('      Round 50: 300 m of open ladder is held at 30 km/s at every margin, 1 km is not.')
    jsave(out, 'partC.json'); log.close()


PARTS = dict(D=part_d, C=part_c)

if __name__ == '__main__':
    for name in [a.upper() for a in sys.argv[1:]] or list(PARTS):
        t0 = time.time()
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            PARTS[name]()
        print('part %s done in %.0f s' % (name, time.time() - t0), flush=True)
