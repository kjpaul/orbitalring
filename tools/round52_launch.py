#!/usr/bin/env python3
"""
Round 52, Parts E and F: what round 50 left for the carried layout (the whole launch on the ladders in time, the deck's
drag, the motor next door, the voltage in a stator coil, the fault table with the damper sized for this sled), and two
questions on round 45.
Book: Orbital Ring Engineering, Volume III: Chapters 7 and 10 (a study; no default is changed, the book is not edited).
Run: runs/round51_logs/_venv/Scripts/python tools/round52_launch.py [E F]     (E's launches take about half an hour the first time)

The sled, the engine, the launch and the log folder are tools/round52_carried_sled.py's.
Report: docs/round52_carried_sled_loading_place_2026-12.md.  Formulas: docs/round52_derivations_2026-12.md.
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

import round48_stator as s48
import round52_body as bd
from round52_carried_sled import (AL, G0, L_CRAFT, L_RING, L_SLED, M_REST, M_SC, MU0, TAU, U_REL, V_ZERO, WAVES, ZONE, Log, chain, damper, designs, floors, jsave, kept, ladders, launch, lp, many, motor, outcome, r40, r42, r43, r45, r50, ride,
                                  soft_gains)

WALL8 = tuple((1e-3, lam, float(ph)) for lam, ph in zip((300.0, 1e3, 3e3, 1e4, 3e4, 1e5, 3e5, 1e6), np.random.default_rng(7).uniform(0, 6.28, 8)))      # round 45's eight waves of 1 mm in the walls' middle line


def best_damper():
    """The damper between the heavy magnets and the frame that takes the loaded sled's bounce out fastest at its slowest speed,
    with the spring as it is (FORMULA: round 48's bounce_growth)."""
    d = designs()['craft']; l = ladders()['craft']; fl = floors()[0]; mf = M_SC / ZONE + M_REST + fl['m_sled']; vs = np.geomspace(100, 30000, 60)
    g = lambda c: max(lp.bounce_growth(mf, d['m_mag'], d['stiff'], c, l['kinf'], l['tau_c'], v)[0] for v in vs)
    cs = np.geomspace(0.1e6, 6e6, 80); gs = [g(c) for c in cs]; i = int(np.argmin(gs))
    return float(cs[i]), float(gs[i]), float(g(lp.E_C2))


def field_coil(T, y, z_lo, h=2.0, w=6.0, N=17):
    """What a row of the bearing's magnets puts into one stator coil w long and h high, y from the wall (peak volts at 30 km/s,
    the coil's two sides 6 m apart): the first wave of the field through the coil's plane, summed over its area."""
    zs = np.linspace(z_lo, z_lo + h, 17); k = math.pi / T.tau; ph = 0.0
    for z in zs:
        By = s48.magnet_field(r42, T, y, float(z), n=24, m_range=30)[:, 1]
        b1 = 2 * np.fft.rfft(By)[1] / len(By); ph += b1 * (zs[1] - zs[0]) * (0.5 if z in (zs[0], zs[-1]) else 1.0)
    flux = abs(ph) * 2 / k * abs(math.sin(k * w / 2))
    return N * 2 * math.pi * U_REL / (2 * T.tau) * flux, flux


def part_e():
    log = Log('partE_the_rest_of_round_50.txt'); out = {}; L = launch(csv=True); d = designs(); lad = ladders(); floors(); mo = motor(); Dc, Dr = d['craft'], d['rest']
    cb, gb, g0 = best_damper(); c0 = lp.E_C2
    log('Part E.  What round 50 left for the carried layout.')
    log(); log('1. THE DAMPER SIZED FOR THIS SLED (FORMULA).  The heavy magnets\' damper that takes the loaded sled\'s bounce out fastest at its worst speed (100 m/s to the release), with a spring as stiff as the ladders: %.2f MN s/m on each meter, %.1f /s.  Round 45\'s, as round 50 used it: %.2f MN s/m, %.1f /s.' % (
        cb / 1e6, -gb, c0 / 1e6, -g0)); out['damper'] = dict(best=cb, rate=gb, r45=c0, rate45=g0)
    M1 = chain(); M2 = chain(c_craft=cb); kp, kd = soft_gains(M1)
    jobs = {'E_launch': lambda: ride(M1, 120.0, 29990.0, waves_z=WALL8, kp_abs=kp, kd_abs=kd, rec=1.0), 'E_launch_c': lambda: ride(M2, 120.0, 29990.0, waves_z=WALL8, kp_abs=kp, kd_abs=kd, rec=1.0, kmot_sign=-1.0)}
    r = many(jobs)
    log(); log('2. THE WHOLE LAUNCH ON THE LADDERS IN TIME (SIM: the chain of 1,000 pieces, both ways across at once), from 120 m/s to 29,990 m/s, %.0f minutes.  Waves of 1 mm in the walls\' line toward the casing (eight, 300 m to 1,000 km, round 45\'s) and across the track (six, 300 m to 100 km).' % ((np.interp(29990., L['s_v'], L['s_t']) - np.interp(120., L['s_v'], L['s_t'])) / 60))
    for nm, k in (('round 45\'s damper, the motor pulls, control on', 'E_launch'), ('the damper sized here, the motor pushes, control on', 'E_launch_c')):
        q = r[k]; t, v = bd.col(q, 't'), bd.col(q, 'v'); A = {n: bd.col(q, n) for n in ('zc_zone', 'zc_zone_max', 'zc_rest_max', 'y_zone', 'y_rest', 'fc_zone', 'fc_rest', 'drag')}
        log('   %s: %s.  Largest offset from the middle line: %.1f mm under the spacecraft, %.1f mm along the rest (the push is greatest at %.0f mm); across the track %.2f and %.2f mm; the control uses %.2f kN on a meter at the most.' % (
            nm, outcome(q), q['big']['zc_zone'] * 1e3, q['big']['zc_rest'] * 1e3, Dc['z_peak'] * 1e3, q['big']['y_zone'] * 1e3, q['big']['y_rest'] * 1e3, max(q['big']['f_ctrl_zone'], q['big']['f_ctrl_rest']) / 1e3))
        log('      %9s %9s | %9s %9s %9s | %9s %9s | %9s %9s' % ('min', 'm/s', 'craft mm', 'most', 'rest most', 'across', 'rest', 'control N', 'drag kN')); rows = []
        for vq in (200., 500., 1000., 2000., 3500., 5000., 6000., V_ZERO, 8000., 10000., 12000., 15000., 20000., 25000., 29900.):
            i = int(np.argmin(np.abs(v - vq))); a, b = max(0, i - 20), i + 21; rows.append([t[i] / 60, v[i]] + [float(np.abs(A[n][a:b]).max()) for n in ('zc_zone', 'zc_zone_max', 'zc_rest_max', 'y_zone', 'y_rest')] + [float(max(A['fc_zone'][a:b].max(), A['fc_rest'][a:b].max())), float(A['drag'][a:b].max())])
            x = rows[-1]; log('      %9.1f %9.0f | %9.2f %9.2f %9.2f | %9.2f %9.2f | %9.1f %9.1f' % (x[0], x[1], *[y * 1e3 for y in x[2:7]], x[7], x[8] / 1e3))
        out[k] = dict(big=q['big'], o=outcome(q), rows=rows)
    log('      (the largest within 20 s of that moment.  Drag without the strands\' own eddy currents.)')
    # ---- the deck
    log(); log('3. THE DECK (FORMULA, round 45\'s L6).  The magnets\' lower edge stays 0.175 m above the deck (round 50).'); F = float(L['s_F'][-1]); k1 = math.pi / TAU; dl = math.sqrt(AL['rho'] / (math.pi * (U_REL / (2 * TAU)) * MU0)); out['deck'] = {}
    for nm, D, n in (('under the spacecraft', Dc, ZONE), ('along the rest', Dr, L_SLED - ZONE)):
        T = D['T']; zd = -(D['hm'] / 2 + r50.DECK_CLEAR); ys = np.linspace(-0.8, 0.8, 33); B = np.array([math.sqrt((r45.field_yz(T, float(y), zd)[:, 2] ** 2).mean()) for y in ys]); dr = 2 * float(np.trapezoid(2 * B ** 2 / MU0 * k1 * dl, ys))
        out['deck'][nm] = dict(B=float(B.max()), drag=dr, all=dr * n); log('   %-22s %.3f T at the most (root mean square) through the deck; a thick aluminum deck brakes with %.1f N on each meter for the two walls, %.1f kN, %.2f%% of the %.1f MN of thrust at the release.' % (nm, B.max(), dr, dr * n / 1e3, 100 * dr * n / F, F / 1e6))
    log('   Round 45 had 0.445 T and 400 N on a meter for magnets 0.5 m high.')
    # ---- the motor next door
    log(); log('4. THE MOTOR NEXT DOOR (SIM: straight filaments, 61 poles, round 48\'s S10; its heat in the stator\'s tape from round 48\'s kept runs).  The stator\'s 2 m of height from the deck up.')
    Ls = s48.all_launches()['design44']; tape = s48.jload('partB1.json')['rows']['the turn as a bundle, critical state']; turn_m = s48.TURNS_M * sum(s48.REG_LEN.values()); sgr = np.geomspace(1 / 6.0, 1.0, 25); F48 = json.load(open(os.path.join(ROOT, 'runs', 'round48_logs', 'partB3_field.json')))
    log('   %8s | %12s %12s %12s | %10s %12s | %12s %12s | %12s' % ('m', 'craft, T', 'round 48\'s', 'rest, T', 'tape heat', 'limit down', 'volts, craft', 'volts, rest', 'round 43')); out['stator'] = []

    def fields():
        res = []
        for y in (1.0, 1.5, 2.0, 2.5, 3.0, 4.0):
            row = [y]
            for D in (Dc, Dr):
                T = D['T']; z_lo = -(D['hm'] / 2 + r50.DECK_CLEAR); zs = np.linspace(z_lo, z_lo + 2.0, 9); amp = np.array([np.abs(s48.magnet_field(r42, T, y, float(z))).max(axis=0) for z in zs]); sz = np.sqrt((amp ** 2).sum(axis=1)); row += [float(sz.max()), float(sz.mean()), field_coil(T, y, z_lo)[0]]
            res.append(row)
        return res
    for row in kept('E_stator_field', fields):
        y, zm, za, ev, rm, ra, er = row; epg = np.array([s48.SIDES * turn_m * (s48.dq_bearing(za, q) * 240.0 / (2 * TAU) + s48.dq_bearing(ra, q) * (s48.L_ACT - 240.0) / (2 * TAU)) for q in sgr])
        e = s48.over_launch(Ls, lambda v: 0.0 if v <= 0 else float(np.interp(s48.s_of(v), sgr, epg)) * v); sh = (e[0] + e[1]) / (tape['launch'] + tape['brake']); bu = s48.region_state('act', 1.0)['Bu'][0]; dn = 1 - s48.ic_cm(70.0, bu + zm) / s48.ic_cm(70.0, bu)
        old = next((q['size_max'] for q in F48['zone']['rows'] if abs(q['y'] - y) < 1e-6), float('nan')); out['stator'].append(dict(y=y, craft=zm, rest=rm, r48=old, share=sh, down=dn, v=ev, v_rest=er))
        log('   %8.1f | %12.5f %12.5f %12.6f | %9.2f%% %11.1f%% | %10.0f V %10.0f V | %12s' % (y, zm, old, rm, 100 * sh, 100 * dn, ev, er, {3.0: '22,000 V', 4.0: ''}.get(y, '')))
    log('   (tape heat: what the bearing\'s magnets add to the stator tape\'s own heat for the heaviest launch and its braking.  limit down: how much the largest swing lowers a tape\'s critical current.  volts: the peak in one coil of 17 turns at 30 km/s, at 7.5 kHz, beside the coil\'s own 83 kV.)')
    # ---- faults
    log(); log('5. THE FAULT TABLE with each damper (SIM: round 45\'s e_run through round 50\'s run_e; margin 2.0, 30 km/s, 12.6 g, 10 s each).  The largest offset of any carrier; the push is greatest at 125 mm.'); KK = json.load(open(os.path.join(ROOT, 'runs', 'round50_logs', 'kept_results.json')))
    cv = KK['curve|theva_ap|2.00|0.8|2']; tests = dict(r50.TESTS); names = ['still walls, steady load', 'walls waving 3 mm at the bounce\'s own length', 'the load swinging 10 %', 'walls waving 3 mm and the load swinging 10 %', 'a fifth of the magnets lost at the release', 'a third of the magnets lost', '100 m of ladder open', '300 m of ladder open', '1 km of ladder open']
    tests['two fifths of the magnets lost'] = dict(waves=(), lose=(2.0, 0.4)); tests['a third lost, walls waving 3 mm'] = dict(lose=(2.0, 1 / 3)); names[6:6] = ['a third lost, walls waving 3 mm', 'two fifths of the magnets lost']; out['faults'] = {}

    def faults():
        res = {}; keep = r45.E_C2; kl = r50.LOGS
        try:
            from round52_carried_sled import LOGS as LG
            r50.LOGS = LG
            for nm, cc in (('r45', c0), ('best', cb), ('half', 0.5 * cb)):
                r45.E_C2 = cc
                for t in names:
                    q = r50.run_e({a: b for a, b in Dc.items() if a != 'T'}, cv, 2.0, tests[t]); res['%s|%s' % (nm, t)] = {a: q[a] for a in ('worst', 'z_top', 'lost_at', 'inside')}
        finally:
            r45.E_C2 = keep; r50.LOGS = kl
        return res
    R = kept('E_faults', faults); log('   %-50s | %20s %20s %20s' % ('', 'round 45\'s, %.2f' % (c0 / 1e6), 'sized here, %.2f' % (cb / 1e6), 'half of that')); fm = lambda q: 'LOST at %.2f s' % q['lost_at'] if q['lost_at'] is not None else '%.1f mm%s' % (q['worst'] * 1e3, '' if q['inside'] else ' past peak')
    for t in names:
        out['faults'][t] = [R['%s|%s' % (n, t)] for n in ('r45', 'best', 'half')]; log('   %-50s | %20s %20s %20s' % (t, *[fm(q) for q in out['faults'][t]]))
    jsave(out, 'partE.json'); log.close()


def part_f():
    log = Log('partF_two_questions.txt'); out = {}
    log('Part F.  Two questions on round 45.')
    log(); log('1. HOW MANY JOINTS.  Round 42\'s ladder has %d rungs for each POLE, and a pole is %.0f m: a rung every %.0f mm, 40 on a meter.  Each rung meets each rail once: 40 joints on a meter of each rail, 80 on a meter of a ladder, 160 on a meter of ring for the two walls.' % (r42.D_PER_POLE, r42.D_TAU, r42.D_TAU / r42.D_PER_POLE * 1e3))
    log('   Round 45\'s "80 joints on each meter of each rail" is wrong.  80 is the number for each pole, or for both rails of one ladder.  It changes no other figure: the joints are not in any sum.')
    log(); log('2. THE STRAND.  Round 45 uses pi^2 (B d f)^2 / (6 rho): a flat piece in a field along its face, B the part of the field through the wall, as one sine of the frequency v / 4 m.  Looked up this time (Sullivan 1999; Zhu and')
    log('      others 2026): a round wire takes pi^2 (B d f)^2 / (8 rho) in a field across it, whichever way across, and half of that in a field along it.  So for the same field and one sine a round strand takes three quarters of the formula.')
    log('      But the field is not one sine.  Seen from the ladder it is nearly a square wave, and each of its higher waves counts with the square of its frequency.  "Waves": the sum of n^2 B_n^2 over the sum of B_n^2.  And the rail\'s own current puts a field')
    log('      into its own strands.  All three parts of the field are worked out from the windings\' real section, as a mean over the cable\'s section.')
    rows = {}
    log('   %-46s | %8s %8s | %8s %8s %8s | %9s %9s %7s' % ('(T, root mean square, at the release)', 'through', 'waves', 'up', 'along', 'own', 'tool', 'all of it', 'ratio'))
    d42, T42 = r45.design(); Dc = designs()['craft']; Dr = designs()['rest']
    for nm, T, z0, I in (('round 45\'s: round 42\'s ladder, magnets level', T42, 0.0, d42['I']), ('the carried ladder, the spacecraft', Dc['T'], Dc['z_eq'], Dc['I']), ('the carried ladder, the rest of the sled', Dr['T'], Dr['z_eq'], Dr['I'])):
        f = U_REL / (2 * T.tau); tot = {}
        for part, zz, Ac, Ic in (('rail', T.hc / 2, T.ac, I), ('rung, its middle', 0.0, T.ar, None), ('rung, its ends', T.hc / 2 * 0.98, T.ar, None)):
            ra = math.sqrt(Ac / 0.5 / math.pi); q, w = [], []                                    # a cable half metal
            for sd in (1.0, -1.0):                                                              # both rails, or both ends: the sled rides low
                for yo, zo in ((0.0, 0.0), (0.6 * ra, 0.0), (0.0, 0.6 * ra), (0.0, -0.6 * ra)):
                    m, n2 = waves3(T, yo, sd * zz + z0 + zo); q.append(m); w.append(n2)
            m = np.mean(q, axis=0); n2 = np.mean(w, axis=0); bx, by, bz = m                        # mean squares; n2 the same with each wave times its number squared
            own = 0.5 * (MU0 * Ic / (2 * math.pi * ra)) ** 2 if part == 'rail' else 0.0             # an even current in a round cable: half of the square at its face, as a mean
            if part == 'rail':
                eff = (n2[1] + n2[2] + own) / 8 + n2[0] / 16
            else:
                eff = (n2[0] + n2[1]) / 8 + n2[2] / 16
            K = math.pi ** 2 * (1e-4 * f) ** 2 * 2 / AL['rho']; tool = K * by / 6; real = K * eff; rows['%s|%s' % (nm, part)] = dict(by=by ** 0.5, waves=n2[1] / by, bz=bz ** 0.5, bx=bx ** 0.5, own=own ** 0.5, tool=tool, real=real)
            log('   %-46s | %8.2f %8.2f | %8.2f %8.2f %8.2f | %9.3g %9.3g %7.2f' % ('%s: %s' % (nm, part) if part == 'rail' else '      ' + part, by ** 0.5, n2[1] / by, bz ** 0.5, bx ** 0.5, own ** 0.5, tool, real, real / tool))
            tot[part] = (tool, real)
        vr, vg = 2 * T.ac, T.ar * T.hc / T.pitch; g = lambda i: tot['rail'][i] * vr + 0.5 * (tot['rung, its middle'][i] + tot['rung, its ends'][i]) * vg
        dr = [2 * g(i) / U_REL for i in (0, 1)]; w = [tot['rail'][i] * ZONE / U_REL / (AL['dens'] * AL['c']) for i in (0, 1)]; rows[nm] = dict(drag=dr, warm=w); log('      the strands\' drag on a meter of sled: %.0f N by the tool\'s formula, %.0f N with all of it; a rail warms by %.1f K and %.1f K in a pass of 240 m' % (*dr, *w))
    out['rows'] = rows; x = rows['round 45\'s: round 42\'s ladder, magnets level']; y = rows['the carried ladder, the spacecraft']
    log(); log('   THE CHECK.  Round 45 ran a flat strip 1 mm thick by its own ladder and got 1.50 times the formula for a strip 0.5 mm high.  Made again with 40 magnets in the row in place of 8:')
    Tt = r42.Track.__new__(r42.Track); rms, _ = r45.field_rms(T42, T42.hc / 2); m, n2 = waves3(T42, 0.0, T42.hc / 2, nf=2); out['strip'] = []
    for tz in (0.5e-3, 1e-3, 2e-3):
        rr = []
        for v in (U_REL, 3e3):
            Tt.__dict__.update(T42.__dict__); Tt.ac = 1e-3 * tz; Ls = r45.Ladder(Tt, rail=('strips', {'ns': 1, 't': 1e-3, 'nz': 16}), rung=(1, 1), N=1 << 13); Ls.R_rung[:] = 1e3; o = Ls.solve(v, 0.0, n_poles=40)
            rr.append(o['P'] / (2 * 1e-3 * tz * o['L_row']) / (math.pi ** 2 / (6 * AL['rho']) * (math.sqrt(2) * rms * tz * v / (2 * T42.tau)) ** 2))
        out['strip'].append([tz] + rr); log('      %.1f mm high: %.2f times the formula at 30 km/s, %.2f at 3 km/s, where the skin\'s depth no longer matters' % (tz * 1e3, *rr))
    out['pred'] = n2[1] / rms ** 2; lb = waves3(T42, 0.0, T42.hc / 2, nf=2, bars=(0, 2))[1][1] / rms ** 2; out['pred_long'] = lb
    log('      From the field\'s waves: %.2f with all four bars of each magnet, %.2f with its two long bars alone.  The run agrees with the second: inside a strip it counts the flux of the long bars only, and leaves out the upright bars at the magnets\' ends,' % (out['pred'], lb))
    log('      where the field turns over sharply.  So the formula is low by %.1f times for a flat strip, and round 45\'s run was low as well.  Neither is "both parts of the field": up the wall there is none at the rail\'s middle.' % out['pred'])
    log(); log('   THE ANSWER.  The formula is NOT on the cautious side for a round strand.  The strand\'s roundness takes a quarter off; the field\'s shape and the rail\'s own current put more than that back on.')
    log('      Round 45\'s strands: %.0f N on a meter and %.1f K a pass by its formula, %.0f N and %.1f K with everything counted.  The carried ladder: %.0f N and %.1f K, and %.0f N and %.1f K.' % (x['drag'][0], x['warm'][0], x['drag'][1], x['warm'][1], y['drag'][0], y['warm'][0], y['drag'][1], y['warm'][1]))
    K5 = json.load(open(os.path.join(ROOT, 'runs', 'round50_logs', 'kept_results.json')))['theva_ap|design|lowest|2.00|0.8|2|20|2.00']; C, Q = K5['craft'], K5['rest']; nmz = ('the carried ladder, the spacecraft', 'the carried ladder, the rest of the sled')
    fr = [rows[n + '|rail']['real'] / rows[n + '|rail']['tool'] for n in nmz]; fg = [0.5 * (rows[n + '|rung, its middle']['real'] + rows[n + '|rung, its ends']['real']) / (0.5 * (rows[n + '|rung, its middle']['tool'] + rows[n + '|rung, its ends']['tool'])) for n in nmz]; fd = [rows[n]['drag'][1] / rows[n]['drag'][0] for n in nmz]
    ll, le = r42.lap_sum(2.0, -1.0)[0], r42.lap_sum(0.0, 1.0)[0]; out['carried'] = {}
    log('   WHAT IT DOES TO ROUND 50\'S CARRIED ROW (its load heat as it stands, its strands\' heat times what the table gives):'); log('      %-22s | %12s %12s | %12s %12s | %14s' % ('strands', 'rail, a pass', 'a launch', 'rung, a pass', 'a launch', 'drag, kN'))
    for nm, k in (('round 50, 0.1 mm', 0.0), ('0.1 mm, all counted', 1.0), ('0.07 mm, all counted', 0.49), ('0.05 mm, all counted', 0.25), ('0.03 mm, all counted', 0.09)):
        e = lambda a, f: a * (f * k if k else 1.0); rp = [C['rail_load'] + Q['rail_load'], e(C['rail_eddy'], fr[0]) + e(Q['rail_eddy'], fr[1])]; gp = [C['rung_load'] + Q['rung_load'], e(C['rung_eddy'], fg[0]) + e(Q['rung_eddy'], fg[1])]; dg = C['drag'] + Q['drag'] + e(C['strand_drag'], fd[0]) + e(Q['strand_drag'], fd[1])
        out['carried'][nm] = [sum(rp), rp[0] * ll + rp[1] * le, sum(gp), gp[0] * ll + gp[1] * le, dg]; log('      %-22s | %10.1f K %10.1f K | %10.1f K %10.1f K | %14.0f' % (nm, sum(rp), rp[0] * ll + rp[1] * le, sum(gp), gp[0] * ll + gp[1] * le, dg / 1e3))
    log('      So the strand has to be about 0.05 mm, not 0.1 mm, for round 50\'s figures to stand.  Round 45 has a maker\'s list of Litz wire that goes down to 0.03 mm.')
    jsave(out, 'partF.json'); log.close()


def waves3(T, y0, z, nf=4, n=160, bars=(0, 1, 2, 3)):
    """The magnets' field at y0 from the ladder's plane and z above their middle line, along a pole pair, from windings of their real
    section: the mean square of its three parts (along the track, through the wall, up), and the same with each wave's square
    times its number squared."""
    x = np.arange(n) / n * 2 * T.tau; P = np.stack([x, np.full_like(x, y0), np.full_like(x, z)], axis=-1); B = np.zeros_like(P); op = ((np.arange(nf) + 0.5) / nf - 0.5) * T.wm; oy = ((np.arange(nf) + 0.5) / nf - 0.5) * T.wmy
    for yr in (-T.gy, T.gy):
        for m in range(-6, 7):
            sg = 1.0 if m % 2 == 0 else -1.0
            for ps, pz, ph in T.parts:
                for a in op:
                    for b in oy:
                        hl, hh = T.lm / 2 + a, ph / 2 + a; y = yr + b; c = [np.array([m * T.tau - hl, y, pz - hh]), np.array([m * T.tau + hl, y, pz - hh]), np.array([m * T.tau + hl, y, pz + hh]), np.array([m * T.tau - hl, y, pz + hh])]
                        for q in bars:
                            B += sg * ps * T.NI / nf ** 2 * r42.b_seg(P, c[q], c[(q + 1) % 4])
    F = np.fft.rfft(B, axis=0) / n; k = np.arange(F.shape[0]); p = 2 * np.abs(F) ** 2; p[0] /= 2; p[-1] /= 2
    return p.sum(axis=0), (p * (k ** 2)[:, None]).sum(axis=0)


PARTS = dict(E=part_e, F=part_f)

if __name__ == '__main__':
    for name in [a.upper() for a in sys.argv[1:]] or list(PARTS):
        t0 = time.time()
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            PARTS[name]()
        print('part %s done in %.0f s' % (name, time.time() - t0), flush=True)
