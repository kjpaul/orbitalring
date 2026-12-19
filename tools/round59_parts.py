#!/usr/bin/env python3
"""
Round 59, the parts of the report: where the four thrust models part (A), the bench rig's predictions (D).
Book: Orbital Ring Engineering, Volume I: Chapter 9 (a study of tests; nothing is changed).
Run: python tools/round59_parts.py A | D | PLOTS | DRAW      (logs and pictures in runs/round59_logs/)
"""
import json
import math
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT); sys.path.insert(0, os.path.join(ROOT, 'tools'))
import numpy as np
import round59_rig as G
from round59_rig import rig, Model4, FH123, model1_time, best_slip, METALS, MU0, LOGS

G0 = 9.80665
AMPS = 100.0                                   # A peak in each coil for every figure of the rig (40 turns: 4,000 ampere-turns)
# The rig of Part D.  MAIN: the strip that keeps the ring's numbers; SMALL: round 49's strip, for a workshop.
MAIN = dict(metal='al6061', w_strip=0.120, t_strip=0.030, pitch=0.5, poles=3, w_coil=0.200, band=0.060, turns=40, gap=0.020, spread=0.5 / 3, track=2 * math.pi)
SMALL = dict(MAIN, w_strip=0.060, t_strip=0.010, w_coil=0.100, band=0.030, gap=0.015)
V_TOP = 150.0                                  # m/s, the rim's highest speed
_M4 = {}


def m4(r):
    key = json.dumps({k: (v if not isinstance(v, dict) else sorted(v.items())) for k, v in sorted(r.items())}, default=str)
    if key not in _M4:
        _M4[key] = Model4(r)
    return _M4[key]


def F(model, r, v, vs, amps=AMPS, temp=293.0):
    return m4(r).FH(v, vs, amps, temp) if model == 4 else FH123(model, r, v, vs, amps, temp)


class Log:
    def __init__(self, name):
        import time
        self.f = open(os.path.join(LOGS, name), 'w', encoding='utf-8')
        self('%s   (tools/round59_parts.py, %s)' % (name, time.strftime('%Y-%m-%d %H:%M')))

    def __call__(self, s=''):
        print(s, flush=True); self.f.write(s + '\n'); self.f.flush()


def kgf(n):
    return n / G0


def numbers(L_lim, v, T, poles, pitch, w_plate, gap, t_plate, rho):
    """the numbers without units of Part A3"""
    vs1 = pitch / (math.pi * T)                                   # the slip at which (slip frequency) x 2 pi x T = 1
    delta = math.sqrt(rho / (math.pi * MU0 * (vs1 / (2 * pitch))))
    return dict(transit_ms=1e3 * L_lim / v, T_ms=1e3 * T, n1=L_lim / (v * T), poles=poles, n3=pitch / w_plate, n4=gap / pitch, gap_w=gap / w_plate, vs1=vs1, slip_ratio=vs1 / v, rm=v * T / pitch,
                n6=t_plate / delta, delta=delta)


# ------------------------------------------------------------------------------------------------ Part A
def part_a():
    log = Log('partA_where_the_models_part.txt')
    log('Part A.  Where the four thrust models part, in things that can be measured.  FORMULA throughout: models 1 to 3 are lim_physics.calc_thrust_model1/2/3 as they stand;')
    log('   model 4 is round 55\'s field calculation (tools/lim_field_table.py, tools/round56_field.py) as it stands.  Nothing says here which is right.')
    store = {}
    # ---- A1 for the rig
    r = rig(**MAIN)
    log(); log('A1.  THE SAME LIM BY EACH MODEL: the bench rig of Part D (strip %g x %g mm of %s, pole pitch %g m, %d poles, coils %g mm wide, gap %g mm, ends spread over a third of the pitch), %g A in 40 turns, strip at 293 K.' % (
        1e3 * r['w_strip'], 1e3 * r['t_strip'], METALS[r['metal']]['name'], r['pitch'], r['poles'], 1e3 * r['w_coil'], 1e3 * r['gap'], AMPS))
    M = m4(r)
    log('   the time the strip\'s currents take to die: model 1\'s loop L/R = %.1f ms; model 4 %.2f ms; models 2 and 3 have no such time (model 2\'s factor has the time mu0 d / (rho k): %.1f ms).' % (
        1e3 * model1_time(r), 1e3 * M.T(), 1e3 * MU0 * r['t_strip'] / (METALS[r['metal']]['rho'] * math.pi / r['pitch'])))
    rows = {}
    for model in (1, 2, 3, 4):
        q = {}
        for v in (0.0, 30.0, 75.0, V_TOP):
            q['best_%g' % v] = best_slip(lambda a, b: F(model, r, a, b)[0], v, 0.3, 300.0, 240)
        q['F_v'] = {v: F(model, r, v, 15.0) for v in (0.0, 30.0, 75.0, V_TOP)}
        q['heat_per_N'] = {vs: (lambda fh: fh[1] / fh[0] if fh[0] > 0 else float('nan'))(F(model, r, 75.0, vs)) for vs in (5.0, 15.0, 50.0)}
        q['poles_same_len'] = F(model, rig(**dict(MAIN, pitch=0.25, poles=6, spread=0.25 / 3)), 30.0, 15.0)[0] / F(model, r, 30.0, 15.0)[0]
        q['len'] = F(model, rig(**dict(MAIN, poles=8)), 75.0, 15.0)[0] / F(model, r, 75.0, 15.0)[0]
        q['flat'] = {v: F(model, rig(**dict(MAIN, spread=0.0)), v, 5.0)[0] for v in (0.0, 30.0, 75.0)}
        q['spread'] = {v: F(model, r, v, 5.0)[0] for v in (0.0, 30.0, 75.0)}
        q['narrow'] = F(model, rig(**dict(MAIN, w_strip=0.060)), 0.0, 15.0)[0] / F(model, r, 0.0, 15.0)[0]
        q['pitch'] = {p: best_slip(lambda a, b: F(model, rig(**dict(MAIN, pitch=p, spread=p / 3)), a, b)[0], 0.0, 0.3, 300.0, 240) for p in (0.25, 0.5, 1.0)}
        rows[model] = q
        log(); log('   MODEL %d' % model)
        log('      slip of most thrust, and the thrust there: ' + '; '.join('strip at %g m/s: %.1f m/s, %.1f N' % (v, *q['best_%g' % v]) for v in (0.0, 30.0, 75.0, V_TOP)))
        log('      thrust at 15 m/s of slip against the strip\'s speed: ' + ', '.join('%g m/s: %.1f N' % (v, q['F_v'][v][0]) for v in q['F_v']) + '  (at the top speed %.2f of the thrust at standstill)' % (q['F_v'][V_TOP][0] / q['F_v'][0.0][0]))
        log('      heat left in the strip for each newton at 75 m/s (W/N; thrust x slip speed alone would be the slip speed): ' + ', '.join('slip %g m/s: %.1f' % kv for kv in q['heat_per_N'].items()))
        log('      the same 1.5 m of LIM with 6 poles of 0.25 m in place of 3 of 0.5 m (30 m/s, slip 15 m/s): thrust x %.2f' % q['poles_same_len'])
        log('      the LIM 8 poles long in place of 3 (4.0 m in place of 1.5 m; 75 m/s, slip 15 m/s): thrust x %.2f (in proportion would be 2.67)' % q['len'])
        log('      flat ends against spread ends at 5 m/s of slip: ' + ', '.join('%g m/s: flat %.1f N, spread %.1f N' % (v, q['flat'][v], q['spread'][v]) for v in q['flat']))
        log('      a strip half as wide (60 mm) under the same coils, standstill, slip 15 m/s: thrust x %.2f' % q['narrow'])
        log('      pole pitch 0.25, 0.5, 1.0 m with 3 poles each, standstill: ' + ', '.join('%g m: most %.1f N at %.1f m/s (%.1f Hz)' % (p, q['pitch'][p][1], q['pitch'][p][0], q['pitch'][p][0] / (2 * p)) for p in q['pitch']))
    store['rig'] = dict(rig=r, rows=rows, T4=M.T(), T1=model1_time(r))
    # ---- A1 for the ring: the book's design and sets B and A, from round 56's tables and lim_physics
    import lim_config as cfg, lim_physics as phys, round56_lim as R56
    _tp = R56.table_path                                   # tables: round 56's, then round 58's, are read where they are; a new one goes to this round's folder
    def _path(case):
        for d in (_tp(case), os.path.join(ROOT, 'runs', 'round58_logs', 'tables', R56.hkey(case) + '.npz')):
            if os.path.exists(d):
                return d
        os.makedirs(os.path.join(LOGS, 'tables'), exist_ok=True)
        return os.path.join(LOGS, 'tables', R56.hkey(case) + '.npz')
    R56.table_path = _path
    BOOK = dict(w_coil=2.0, edge='mean', w_plate=1.2)
    ring_sets = (('the book\'s design (pitch 100 m, plate 1.2 m, flat ends)', dict(BOOK, spread=0.0)), ('the book\'s design with the ends spread over 33 m', dict(BOOK)),
                 ('set B (pitch 12.5 m, plate 1.2 m)', dict(BOOK, pitch=12.5)), ('set A (pitch 12.5 m, plate 2.2 m)', dict(pitch=12.5)))
    log(); log('A1, THE RING\'S LIMS by each model (FORMULA; model 4 from round 55\'s and 56\'s tables), 100 A, plate at 300 K.  Thrust of one LIM in N.')
    store['ring'] = {}
    for lab, s in ring_sets:
        S = R56.full(s); t = R56.table_of(s)
        tab = R56.Tab(t); met = R56.metal_of(S['metal']); rr = 1.0 / (1.0 + met['alpha'] * 7.0)
        cfg.configure(**R56.overrides(S)); prm = cfg.get_physics_params(); p = S['pitch']
        T4 = t['tau'] / (1.0 + met['alpha'] * 7.0) * 1.0
        T1 = MU0 * S['t_plate'] * S['w_coil'] * math.log(p / S['w_coil']) / (math.pi * met['rho'] * (1 + met['alpha'] * 7.0))
        f = {1: lambda v, vs: phys.calc_thrust(vs / (2 * p), (v + vs) / (2 * p), 100.0, 300.0, prm, 1), 2: lambda v, vs: phys.calc_thrust(vs / (2 * p), (v + vs) / (2 * p), 100.0, 300.0, prm, 2),
             3: lambda v, vs: phys.calc_thrust(vs / (2 * p), (v + vs) / (2 * p), 100.0, 300.0, prm, 3), 4: lambda v, vs: tab(v, vs, rr)[0] * 1e4}
        h4 = lambda v, vs: tab(v, vs, rr)[1] * 1e4
        log(); log('   %s: the plate\'s time: model 1\'s L/R %.0f ms, model 4 %.1f ms; a piece of plate is under the LIM for %.1f ms at 8,847 m/s' % (lab, 1e3 * T1, 1e3 * T4, 1e3 * S['lim_len'] / 8847.0))
        rec = dict(T1=T1, T4=T4, models={})
        for model in (1, 2, 3, 4):
            b = {v: best_slip(f[model], v, 5.0, 200.0, 120) for v in (10.0, 1000.0, 8847.0)}
            fv = {v: f[model](v, 37.0) for v in (10.0, 1000.0, 8847.0)}
            hpn = (h4(8847.0, 37.0) / fv[8847.0]) if model == 4 and fv[8847.0] > 0 else (37.0 if model != 4 else float('nan'))
            rec['models'][model] = dict(best=b, F37=fv, heat_per_N=hpn)
            log('      model %d: slip of most thrust within 5 to 200 m/s, and the thrust: %s | thrust at 37 m/s of slip: %s | heat for each newton at 8,847 m/s and 37 m/s of slip: %s W/N' % (
                model, '; '.join('%g m/s: %.0f m/s, %.0f N' % (v, *b[v]) for v in b), ', '.join('%g m/s: %.0f N' % kv for kv in fv.items()), '%.0f' % hpn if hpn == hpn else 'thrust below zero'))
        store['ring'][lab] = rec
    cfg.configure(**R56.overrides(R56.full(dict(BOOK))))
    # ---- A3 the numbers without units
    log(); log('A3.  THE NUMBERS WITHOUT UNITS (FORMULA T2).  T is model 4\'s time of the plate\'s main current at 293 K.  "Transit" is the LIM\'s length over the plate\'s speed.')
    log('   n1 = transit / T.  n3 = pole pitch / plate width.  n4 = gap / pole pitch.  slip1 = the slip at which the slip frequency x 2 pi x T = 1 (pitch / (pi T)).  Rm = speed x T / pitch.  n6 = plate thickness / the depth the field reaches at slip1.')
    cases = []
    for lab, s in (('the book\'s design', dict(BOOK, spread=0.0)), ('set B', dict(BOOK, pitch=12.5)), ('set A', dict(pitch=12.5))):
        S = R56.full(s); t = R56.table_of(s); met = R56.metal_of(S['metal'])
        cases.append((lab + ', 8,847 m/s', numbers(S['lim_len'], 8847.0, t['tau'], S['pitch_count'], S['pitch'], S['w_plate'], S['gap'], S['t_plate'], met['rho'])))
    for lab, rr_, v in (('rig, main strip 120 x 30 mm, 3 poles, 150 m/s', rig(**MAIN), 150.0), ('rig, main strip, 3 poles, 60 m/s', rig(**MAIN), 60.0), ('rig, main strip, 3 poles of 0.25 m, 150 m/s', rig(**dict(MAIN, pitch=0.25, spread=0.25 / 3)), 150.0),
                        ('rig, main strip, 12 poles, 150 m/s', rig(**dict(MAIN, poles=12)), 150.0), ('rig, main strip, 24 poles of 0.25 m, 150 m/s', rig(**dict(MAIN, pitch=0.25, poles=24, spread=0.25 / 3)), 150.0),
                        ('rig, round 49\'s strip 60 x 10 mm, 3 poles, 60 m/s', rig(**SMALL), 60.0), ('rig, copper strip 120 x 30 mm, 3 poles, 150 m/s', rig(**dict(MAIN, metal='copper')), 150.0)):
        Mx = m4(rr_)
        cases.append((lab, numbers(rr_['poles'] * rr_['pitch'], v, Mx.T(), rr_['poles'], rr_['pitch'], rr_['w_strip'], rr_['gap'], rr_['t_strip'], METALS[rr_['metal']]['rho'])))
    log('   %-52s %9s %8s %6s %6s %6s %7s %7s %9s %7s %6s' % ('', 'transit ms', 'T ms', 'n1', 'poles', 'n3', 'n4', 'gap/w', 'slip1 m/s', 'Rm', 'n6'))
    for lab, n in cases:
        log('   %-52s %9.1f %8.2f %6.2f %6g %6.1f %7.4f %7.3f %9.1f %7.1f %6.2f' % (lab, n['transit_ms'], n['T_ms'], n['n1'], n['poles'], n['n3'], n['n4'], n['gap_w'], n['vs1'], n['rm'], n['n6']))
    store['numbers'] = cases
    json.dump(store, open(os.path.join(LOGS, 'partA.json'), 'w'), default=float, indent=1)



# ------------------------------------------------------------------------------------------------ Part D: the rig's predictions
SLIPS = (1.0, 3.0, 5.0, 10.0, 15.0, 30.0, 50.0, 100.0)
SPEEDS = (0.0, 30.0, 75.0, 150.0)
NAMES = {1: 'model 1', 2: 'model 2', 3: 'model 3', 4: 'model 4'}


def model1_field(r, amps=AMPS):
    return 1.5 * 2 * MU0 * r['turns'] * amps / (math.pi * r['w_coil']) * math.atan(r['w_coil'] / (2 * r['gap']))


def part_d():
    log = Log('partD_predictions.txt')
    r = rig(**MAIN); flat = rig(**dict(MAIN, spread=0.0)); met = METALS[r['metal']]
    log('Part D4.  The predictions for the rig, written down before any measurement (FORMULA: each model as it stands).  %g A peak in each coil of 40 turns; strip at 293 K.  Thrust in N; a thrust below zero is a drag.' % AMPS)
    log('   The rig: strip %s %g x %g mm on a wheel of 1 m radius; coils %g mm wide (middle turn), %g m long, turns in a band %g mm wide, %g mm from the strip\'s face; 3 coils to a pole; ends spread over a third of a pole unless "flat".' % (
        met['name'], 1e3 * r['w_strip'], 1e3 * r['t_strip'], 1e3 * r['w_coil'], r['pitch'], 1e3 * r['band'], 1e3 * r['gap']))
    log('   The travelling field at the middle of the strip\'s face with no strip there: model 1 %.1f mT, model 4 %.1f mT (a check of the coils before any strip is put in).' % (1e3 * model1_field(r), 1e3 * m4(r).field_mid(AMPS)))
    store = dict(rig=r)
    # 1 thrust against slip at several rim speeds
    log(); log('1. THRUST AGAINST THE SLIP at rim speeds of 0, 30, 75 and 150 m/s, 3 poles, ends spread.  Slip in m/s; with 0.5 m poles the frequency in Hz is (rim speed + slip) / 1 m.')
    tab = {}
    for model in (1, 2, 3, 4):
        for v in SPEEDS:
            tab['%d|%g' % (model, v)] = [F(model, r, v, s)[0] for s in SLIPS]
            b = best_slip(lambda a, c: F(model, r, a, c)[0], v, 0.3, 300.0, 240)
            log('   %-8s %5g m/s | ' % (NAMES[model], v) + ' '.join('%7.1f' % x for x in tab['%d|%g' % (model, v)]) + ' | most %6.1f N at %5.1f m/s of slip' % (b[1], b[0]))
            tab['best%d|%g' % (model, v)] = b
        if model == 1:
            log('   %-8s %5s     | ' % ('slip:', '') + ' '.join('%7g' % s for s in SLIPS))
    store['thrust_slip'] = tab
    # 2 thrust against speed at a set slip
    log(); log('2. THRUST AGAINST THE RIM\'S SPEED at 15 m/s of slip (and at each model\'s own best slip at rest), 3 poles, ends spread.')
    vv = (0.0, 15.0, 30.0, 50.0, 75.0, 100.0, 125.0, 150.0); tab = {}
    log('   %-8s %-22s | ' % ('', 'rim speed m/s:') + ' '.join('%7g' % v for v in vv))
    for model in (1, 2, 3, 4):
        s0 = store['thrust_slip']['best%d|0' % model][0]
        tab['%d|15' % model] = [F(model, r, v, 15.0)[0] for v in vv]; tab['%d|own' % model] = [F(model, r, v, s0)[0] for v in vv]
        log('   %-8s %-22s | ' % (NAMES[model], 'slip 15 m/s') + ' '.join('%7.1f' % x for x in tab['%d|15' % model]))
        log('   %-8s %-22s | ' % ('', 'slip %.1f m/s (its own)' % s0) + ' '.join('%7.1f' % x for x in tab['%d|own' % model]))
    store['thrust_speed'] = dict(v=vv, tab=tab)
    # 3 heat for each newton
    log(); log('3. HEAT LEFT IN THE STRIP FOR EACH NEWTON (W/N).  Models 1 to 3: the slip speed, by their own rule (heat = thrust x slip speed).  Model 4: its own figure; "-" where the thrust is not above zero.')
    log('   %-22s | ' % 'slip m/s:' + ' '.join('%7g' % s for s in SLIPS)); tab = {}
    for v in SPEEDS:
        row_ = []
        for s in SLIPS:
            f, h = F(4, r, v, s); row_.append(h / f if f > 0.05 else float('nan'))
        tab['%g' % v] = row_
        log('   %-22s | ' % ('model 4, %g m/s' % v) + ' '.join('%7.1f' % x if x == x else '%7s' % '-' for x in row_))
    log('   %-22s | ' % 'models 1, 2 and 3' + ' '.join('%7.1f' % s for s in SLIPS))
    log('   The strip\'s heat itself (W) at 75 m/s: model 4 ' + ', '.join('slip %g: %.0f' % (s, F(4, r, 75.0, s)[1]) for s in SLIPS) + '; model 1 ' + ', '.join('slip %g: %.0f' % (s, F(1, r, 75.0, s)[1]) for s in SLIPS))
    store['heat_per_N'] = tab
    # 4 flat against spread
    log(); log('4. FLAT ENDS AGAINST SPREAD ENDS, 3 poles (models 1, 2 and 3 have no place for the ends: the same figure for both).')
    tab = {}
    for s in (3.0, 15.0, 30.0):
        for v in SPEEDS:
            tab['%g|%g' % (s, v)] = (F(4, flat, v, s)[0], F(4, r, v, s)[0], F(1, r, v, s)[0])
        log('   slip %4g m/s | ' % s + ' | '.join('%g m/s: model 4 flat %6.1f, spread %6.1f; model 1 %6.1f' % ((v,) + tab['%g|%g' % (s, v)]) for v in SPEEDS))
    store['ends'] = tab
    # 5 poles
    log(); log('5. THE NUMBER OF POLES (the LIM\'s length): 3, 8 and 12 poles of 0.5 m (1.5, 4.0 and 6.0 m of the wheel\'s 6.28 m), ends spread.  Thrust, and thrust for each pole.')
    tab = {}
    for v, s in ((0.0, 15.0), (75.0, 15.0), (150.0, 15.0), (150.0, 30.0)):
        out = []
        for model in (1, 4):
            fs = [F(model, rig(**dict(MAIN, poles=n)), v, s)[0] for n in (3, 8, 12)]
            tab['%d|%g|%g' % (model, v, s)] = fs
            out.append('%s: %s (for each pole %s)' % (NAMES[model], ', '.join('%.1f' % x for x in fs), ', '.join('%.2f' % (x / n) for x, n in zip(fs, (3, 8, 12)))))
        log('   %5g m/s, slip %g m/s | ' % (v, s) + ' | '.join(out))
    log('   flat ends, 75 m/s, slip 3 m/s: model 4: ' + ', '.join('%d poles %.1f N' % (n, F(4, rig(**dict(MAIN, poles=n, spread=0.0)), 75.0, 3.0)[0]) for n in (3, 8, 12)) + '; model 1: ' + ', '.join('%d poles %.1f N' % (n, F(1, rig(**dict(MAIN, poles=n)), 75.0, 3.0)[0]) for n in (3, 8, 12)))
    store['poles'] = tab
    # 6 pole pitch
    log(); log('6. A SHORT POLE AGAINST A LONG ONE: pole pitch 0.25, 0.5 and 1.0 m, 3 poles each, ends spread over a third of the pole.  The most thrust and the slip (frequency) where it lies.')
    tab = {}
    for v in (0.0, 75.0, 150.0):
        for model in (1, 2, 3, 4):
            b = [best_slip(lambda a, c: F(model, rig(**dict(MAIN, pitch=p, spread=p / 3)), a, c)[0], v, 0.3, 300.0, 240) for p in (0.25, 0.5, 1.0)]
            tab['%d|%g' % (model, v)] = b
            log('   %5g m/s %-8s | ' % (v, NAMES[model]) + ' | '.join('%g m: %7.1f N at %5.1f m/s (%5.1f Hz)' % (p, q[1], q[0], (v + q[0]) / (2 * p)) for p, q in zip((0.25, 0.5, 1.0), b)) + ' | 0.25 m over 1.0 m: x %.2f' % (b[0][1] / b[2][1]))
    store['pitch'] = tab
    # 7 strips
    log(); log('7. OTHER STRIPS UNDER THE SAME COILS (to move the strip\'s time by known factors), at rest, 3 poles, ends spread: the strip\'s time, and the most thrust with its frequency.')
    tab = {}
    for lab, kw in (('aluminum 6061, 120 x 30 mm (the main strip)', {}), ('aluminum 6061, 120 x 15 mm', dict(t_strip=0.015)), ('aluminum 6061, 60 x 30 mm', dict(w_strip=0.060)), ('aluminum 6061, 60 x 10 mm (round 49\'s) under the 200 mm coils', dict(w_strip=0.060, t_strip=0.010)),
                    ('aluminum 6061, 60 x 10 mm under 100 mm coils at 15 mm (round 49\'s rig)', dict(SMALL)), ('aluminum 1100, 120 x 30 mm', dict(metal='al1100')), ('copper, 120 x 30 mm', dict(metal='copper')), ('brass, 120 x 30 mm', dict(metal='brass')),
                    ('stainless steel 304, 120 x 30 mm', dict(metal='ss304')), ('titanium alloy Ti-6Al-4V, 120 x 30 mm', dict(metal='ti6al4v')), ('aluminum 6061, 120 x 30 mm, the strip at 333 K (40 K warmer)', dict(_temp=333.0))):
        temp = kw.pop('_temp', 293.0) if '_temp' in kw else 293.0
        kw = {k: v for k, v in kw.items() if k != '_temp'}
        rr = rig(**dict(MAIN, **kw)) if 'pitch' not in kw else rig(**kw)
        b4 = best_slip(lambda a, c: F(4, rr, a, c, AMPS, temp)[0], 0.0, 0.05, 400.0, 300); b1 = best_slip(lambda a, c: F(1, rr, a, c, AMPS, temp)[0], 0.0, 0.05, 400.0, 300)
        T4 = m4(rr).T(temp); T1 = model1_time(rr, temp)
        tab[lab] = dict(T4=T4, T1=T1, b4=b4, b1=b1)
        log('   %-72s | model 1: %6.1f ms, most %7.1f N at %6.2f Hz | model 4: %6.2f ms, most %6.1f N at %6.1f Hz' % (lab, 1e3 * T1, b1[1], b1[0] / (2 * rr['pitch']), 1e3 * T4, b4[1], b4[0] / (2 * rr['pitch'])))
    store['strips'] = tab
    # 8 the gap: the three phases' coils lie on each other and cannot all be at one distance
    log(); log('8. THE GAP.  The models take every coil at one distance from the strip.  Three coils overlap everywhere; if they lie on each other, each 6 mm thick, their middles are 6 mm apart.  The thrust against the gap (3 poles, ends spread):')
    for g in (0.014, 0.020, 0.026):
        rr = rig(**dict(MAIN, gap=g))
        log('   gap %2.0f mm | at rest, slip 15 m/s: model 1 %6.1f N, model 4 %6.1f N | 150 m/s, slip 15 m/s: model 1 %6.1f N, model 4 %6.1f N' % (1e3 * g, F(1, rr, 0.0, 15.0)[0], F(4, rr, 0.0, 15.0)[0], F(1, rr, 150.0, 15.0)[0], F(4, rr, 150.0, 15.0)[0]))
    json.dump(store, open(os.path.join(LOGS, 'partD.json'), 'w'), default=float, indent=1)
    part_d5(log)


def part_d5(log=None):
    """the few runs that settle it: where models 1 and 4 differ by the largest factor against the measurement's error"""
    log = log or Log('partD5_the_few_runs.txt')
    r = rig(**MAIN); flat = rig(**dict(MAIN, spread=0.0))
    ERR = 0.05; FLOOR = 0.5       # a thrust is taken as read to 5% and no better than 0.5 N (a load cell of 0.1 N under vibration) [ASSUMED]
    log(); log('D5.  THE FEW RUNS THAT SETTLE IT.  A thrust is taken as read to %.0f%% or %.1f N, whichever is more [ASSUMED]; "sure by" is the gap between the two predictions over that error.' % (100 * ERR, FLOOR))
    runs = []

    def add(name, a, b, note=''):
        e = max(ERR * max(abs(a), abs(b)), FLOOR); runs.append(dict(name=name, m1=a, m4=b, by=abs(a - b) / e, note=note))
        log('   %-96s | model 1 %8.1f | model 4 %8.1f | sure by %5.0f times the error %s' % (name, a, b, abs(a - b) / e, note))
    add('1. strip at rest, 3 Hz, thrust (N)', F(1, r, 0, 3.0)[0], F(4, r, 0, 3.0)[0])
    b1 = best_slip(lambda a, c: F(1, r, a, c)[0], 0.0, 0.3, 300, 300); b4 = best_slip(lambda a, c: F(4, r, a, c)[0], 0.0, 0.3, 300, 300)
    log('   %-96s | model 1 %8.1f | model 4 %8.1f | a peak is found to about 10%% of its frequency: sure by %.0f times' % ('1b. strip at rest, frequency of most thrust (Hz)', b1[0], b4[0], abs(math.log(b4[0] / b1[0])) / 0.1))
    n = rig(**dict(MAIN, w_strip=0.060))
    add('2. strip at rest, 15 Hz: thrust with a strip 60 mm wide over the thrust with the 120 mm strip (x 100)', 100 * F(1, n, 0, 15.0)[0] / F(1, r, 0, 15.0)[0], 100 * F(4, n, 0, 15.0)[0] / F(4, r, 0, 15.0)[0], '(a ratio of two readings)')
    add('3. rim at 150 m/s over rim at rest, thrust at 15 m/s of slip (x 100)', 100 * F(1, r, 150, 15.0)[0] / F(1, r, 0, 15.0)[0], 100 * F(4, r, 150, 15.0)[0] / F(4, r, 0, 15.0)[0])
    add('4. flat ends, rim at 75 m/s, 3 m/s of slip, thrust (N; below zero is a drag)', F(1, flat, 75, 3.0)[0], F(4, flat, 75, 3.0)[0])
    add('5. 8 poles over 3 poles, rim at 75 m/s, 15 m/s of slip (x 100)', 100 * F(1, rig(**dict(MAIN, poles=8)), 75, 15.0)[0] / F(1, r, 75, 15.0)[0], 100 * F(4, rig(**dict(MAIN, poles=8)), 75, 15.0)[0] / F(4, r, 75, 15.0)[0])
    f4, h4 = F(4, r, 75, 5.0)
    add('6. rim at 75 m/s, 5 m/s of slip: heat in the strip for each newton (W/N)', 5.0, h4 / f4, '(heat read to 15 in 100: sure by %.0f)' % (abs(h4 / f4 - 5.0) / (0.15 * h4 / f4)))
    json.dump(runs, open(os.path.join(LOGS, 'partD5.json'), 'w'), default=float, indent=1)


def part_plots():
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    r = rig(**MAIN); flat = rig(**dict(MAIN, spread=0.0))
    col = {1: '#1f77b4', 2: '#7f7f7f', 3: '#bcbd22', 4: '#d62728'}
    s = np.geomspace(0.5, 200.0, 90)
    fig, ax = plt.subplots(2, 2, figsize=(11, 8))
    for a, v in zip(ax.ravel(), SPEEDS):
        for model in (1, 2, 3, 4):
            a.plot(s, [F(model, r, v, x)[0] for x in s], color=col[model], lw=2.2 if model in (1, 4) else 1.0, label=NAMES[model])
        a.plot(s, [F(4, flat, v, x)[0] for x in s], color=col[4], lw=1.2, ls='--', label='model 4, flat ends')
        a.axhline(0, color='k', lw=0.5); a.set_xscale('log'); a.set_ylim(-30, 140); a.set_title('rim at %g m/s' % v); a.set_xlabel('slip, m/s'); a.set_ylabel('thrust, N'); a.grid(alpha=0.3)
    ax[0, 0].legend(fontsize=8)
    fig.suptitle('Round 59: the rig\'s thrust against the slip, by each model (predictions; 3 poles, 100 A x 40 turns, strip 120 x 30 mm 6061)')
    fig.tight_layout(); fig.savefig(os.path.join(LOGS, 'plot1_thrust_against_slip.png'), dpi=130); plt.close(fig)
    fig, ax = plt.subplots(1, 3, figsize=(15, 4.6))
    v = np.linspace(0, 150, 31)
    for model in (1, 2, 3, 4):
        ax[0].plot(v, [F(model, r, x, 15.0)[0] for x in v], color=col[model], lw=2.2 if model in (1, 4) else 1.0, label=NAMES[model])
    ax[0].plot(v, [F(4, flat, x, 15.0)[0] for x in v], color=col[4], ls='--', label='model 4, flat ends')
    ax[0].set_xlabel('rim speed, m/s'); ax[0].set_ylabel('thrust at 15 m/s of slip, N'); ax[0].set_ylim(-10, 140); ax[0].legend(fontsize=8); ax[0].grid(alpha=0.3); ax[0].set_title('thrust against the rim\'s speed')
    f = np.geomspace(0.5, 150, 80)
    for model in (1, 4):
        for p, ls in ((0.25, ':'), (0.5, '-'), (1.0, '--')):
            rr = rig(**dict(MAIN, pitch=p, spread=p / 3))
            ax[1].plot(f, [F(model, rr, 0.0, x * 2 * p)[0] for x in f], color=col[model], ls=ls, label='%s, pole %g m' % (NAMES[model], p))
    ax[1].set_xscale('log'); ax[1].set_yscale('log'); ax[1].set_ylim(1, 500); ax[1].set_xlabel('frequency, Hz (strip at rest)'); ax[1].set_ylabel('thrust, N'); ax[1].legend(fontsize=7); ax[1].grid(alpha=0.3); ax[1].set_title('the strip at rest: thrust against frequency')
    for vv_, ls in ((0.0, ':'), (75.0, '-'), (150.0, '--')):
        hp = []
        for x in s:
            ff, hh = F(4, r, vv_, x); hp.append(hh / ff if ff > 0.05 else np.nan)
        ax[2].plot(s, hp, color=col[4], ls=ls, label='model 4, rim at %g m/s' % vv_)
    ax[2].plot(s, s, color=col[1], lw=2.2, label='models 1, 2, 3 (the slip speed)')
    ax[2].set_xscale('log'); ax[2].set_yscale('log'); ax[2].set_xlabel('slip, m/s'); ax[2].set_ylabel('heat in the strip for each newton, W/N'); ax[2].legend(fontsize=8); ax[2].grid(alpha=0.3); ax[2].set_title('heat for each newton')
    fig.tight_layout(); fig.savefig(os.path.join(LOGS, 'plot2_speed_frequency_heat.png'), dpi=130); plt.close(fig)
    print('plots written')


def part_draw():
    """one drawing of the rig with its main sizes"""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.patches import Circle, Rectangle, Wedge, FancyArrowPatch
    fig, (a, b) = plt.subplots(1, 2, figsize=(15, 7.5), gridspec_kw=dict(width_ratios=[1.25, 1]))
    # side view
    a.add_patch(Wedge((0, 0), 1.0, 0, 360, width=0.03, color='#c0392b'))
    a.add_patch(Wedge((0, 0), 0.97, 0, 360, width=0.07, color='#bbbbbb'))
    a.add_patch(Circle((0, 0), 0.12, color='#666666'))
    for ang in range(0, 360, 45):
        a.plot([0.12 * math.cos(math.radians(ang)), 0.9 * math.cos(math.radians(ang))], [0.12 * math.sin(math.radians(ang)), 0.9 * math.sin(math.radians(ang))], color='#999999', lw=3)
    arc = 1.5 / 1.0 * 180 / math.pi
    a.add_patch(Wedge((0, 0), 1.05, 90 - arc / 2, 90 + arc / 2, width=0.03, color='#e67e22'))
    a.add_patch(Wedge((0, 0), 1.12, 90 - arc / 2 - 3, 90 + arc / 2 + 3, width=0.06, color='#2c3e50'))
    a.add_patch(Rectangle((-1.45, 1.02), 0.5, 0.06, color='#27ae60')); a.text(-1.45, 1.12, 'load cell: the push\non the coils', fontsize=9)
    a.plot([-0.95, -0.80], [1.05, 0.98], color='#27ae60', lw=2)
    a.add_patch(Rectangle((-1.35, -1.45), 2.7, 0.12, color='#888888')); a.plot([0, 0], [-1.33, -0.12], color='#888888', lw=8)
    a.add_patch(Rectangle((0.25, -1.33), 0.5, 0.3, color='#34495e')); a.text(0.8, -1.25, 'drive motor, 30 kW,\nwith a torque meter', fontsize=9)
    a.add_patch(Wedge((0, 0), 1.35, 200, 340, width=0.02, color='#7f8c8d', alpha=0.6)); a.add_patch(Wedge((0, 0), 1.35, 130, 200, width=0.02, color='#7f8c8d', alpha=0.6)); a.add_patch(Wedge((0, 0), 1.35, -20, 50, width=0.02, color='#7f8c8d', alpha=0.6))
    a.text(1.0, 0.95, 'guard ring\n(steel, 20 mm)', fontsize=9, color='#555555')
    a.annotate('strip: aluminum 6061,\n120 x 30 mm, a ring\n2.0 m across at its middle', xy=(0.70, -0.70), xytext=(0.15, -0.55), fontsize=9, arrowprops=dict(arrowstyle='->'))
    a.annotate('coils: 9 for 3 poles (1.5 m of rim),\neach 0.5 m long, 200 mm wide, 40 turns;\nup to 36 for 12 poles (6.0 m)', xy=(0.3, 1.06), xytext=(-0.55, 1.33), fontsize=9, arrowprops=dict(arrowstyle='->'))
    a.annotate('frame of glass fiber\n(no metal near the coils)', xy=(-0.5, 1.03), xytext=(-1.5, 0.55), fontsize=9, arrowprops=dict(arrowstyle='->'))
    a.annotate('', xy=(0.55, 0.55), xytext=(0.75, 0.25), arrowprops=dict(arrowstyle='->', lw=2, connectionstyle='arc3,rad=0.3')); a.text(0.35, 0.25, '0 to 1,430 turns\na minute:\n0 to 150 m/s\nat the rim', fontsize=9)
    a.plot([0, 1.0], [0, 0], color='k', lw=0.8); a.text(0.4, 0.03, 'radius 1.0 m', fontsize=9)
    a.set_xlim(-1.6, 1.6); a.set_ylim(-1.5, 1.6); a.set_aspect('equal'); a.axis('off'); a.set_title('Side view')
    # cross-section at the coils (mm)
    b.add_patch(Rectangle((-60, 0), 120, 30, color='#c0392b')); b.text(-55, 10, 'strip 120 x 30', color='w', fontsize=10)
    b.add_patch(Rectangle((-75, -70), 150, 70, color='#bbbbbb')); b.text(-70, -40, 'rim of the wheel: glass fiber or\naluminum spokes well below the strip', fontsize=8)
    for k, c in enumerate(('#e67e22', '#f39c12', '#d35400')):
        z = 41 + 6 * k
        b.add_patch(Rectangle((70, z), 60, 6, color=c)); b.add_patch(Rectangle((-130, z), 60, 6, color=c))
    b.text(66, 12, 'three coils on each other,\neach 60 x 6 mm of copper', fontsize=8)
    b.add_patch(Rectangle((-150, 62), 300, 14, color='#2c3e50', alpha=0.85)); b.text(-145, 80, 'coil frame (glass fiber), on a load cell', fontsize=9)
    b.annotate('', xy=(-100, 100), xytext=(100, 100), arrowprops=dict(arrowstyle='<->')); b.text(-50, 104, 'middle turn 200 mm wide', fontsize=9)
    b.annotate('', xy=(0, 30), xytext=(0, 50), arrowprops=dict(arrowstyle='<->')); b.text(4, 36, '20 mm to the\nmiddle of the coils', fontsize=9)
    b.annotate('', xy=(-60, -8), xytext=(60, -8), arrowprops=dict(arrowstyle='<->', color='w')); b.text(-18, -20, '120 mm', color='k', fontsize=9)
    b.text(-150, -95, 'Hall probes on the frame at the entry, the middle and the exit;\nthermocouples and an infrared sensor on the strip;\ncurrent and voltage of each phase; a counter on the shaft.', fontsize=9)
    b.set_xlim(-170, 170); b.set_ylim(-110, 125); b.set_aspect('equal'); b.axis('off'); b.set_title('Cross-section at the coils (mm)')
    fig.suptitle('Round 59: the bench rig for the test of the thrust models (a design on paper, 19 December 2026)')
    fig.tight_layout(); fig.savefig(os.path.join(LOGS, 'rig_drawing.png'), dpi=140); plt.close(fig)
    print('drawing written')


if __name__ == '__main__':
    for a in sys.argv[1:]:
        globals()['part_' + a.lower()]()
