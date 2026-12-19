#!/usr/bin/env python3
"""
Round 56, the parts of the report (called by tools/round56_lim.py; see there).
Book: Orbital Ring Engineering, Volume I: Chapter 9 (a study; nothing is changed).
Run: python tools/round56_lim.py A B1 B2 ... B12 C D E
"""
import json
import math
import os

import numpy as np

import round56_lim as R
from round56_lim import Log, Model, full, sid, kg

SPEEDS = (1.0, 100.0, 1000.0, 8847.0)
TWO_YEARS = 730.0


def days_txt(J):
    if J.get('error'):
        return J['error']
    if J['days'] is None:
        return 'never (no thrust at %.0f m/s)' % J['stuck']
    return '%.0f' % J['days']


def binds_txt(J):
    b = J.get('bind_share') or {}
    return ', '.join('%s %.0f%%' % (k, 100 * v) for k, v in sorted(b.items(), key=lambda q: -q[1]) if v >= 0.005)


HEAD1 = ('   Each line: the thrust (N) and the plate\'s heat (kW) of ONE LIM at 1, 100, 1,000 and 8,847 m/s past the casing, with the coil at its limits (the tape\'s current or the\n'
         '   voltage), at the best slip inside the slip limits, the plate at 250 K, before any limit on heat or power (FORMULA, thrust model 4, as round 55\'s tables).\n'
         '   Then LEAST: the least time in days that any controller could get inside ALL limits (FORMULA Y1), with the bearing\'s leak following the cable\'s temperature,\n'
         '   and the share of that time under each limit.  QUICK: a quick deployment run (SIM) where the least time is under two years.\n'
         '   Then what it costs: tape in a LIM (kg) and on each meter of ring; both plates on each meter of cable and all hardware (the book\'s rule is 10,686 kg);\n'
         '   the site\'s largest cold load (kW) and compressors (MW); the site\'s largest power (MW); the largest voltage (kV) and current (A).')


def table(log, items, name, cold300=True, runs=True):
    """items: (label, set).  Prints the table, makes the quick runs where the least time is under two years, stores partB json"""
    sets = [s for _, s in items]
    res = R.least_many(sets, cold300, log)
    log('   %-34s %s | %-7s %-7s | %-38s | %s' % ('', ''.join('%20s' % ('%g m/s: N, kW, slip' % v) for v in SPEEDS), 'LEAST', 'QUICK', 'time under each limit', 'tape kg/LIM kg/m | plates hardware kg/m | cold kW comp MW | site MW | kV    A'))
    specs = [(i, R.run_spec(s, cold300=cold300)) for i, (s, J) in enumerate(zip(sets, res)) if runs and J.get('days') and J['days'] < TWO_YEARS]
    quick = {}
    if specs:
        out = R.run_many([r for _, r in specs], True, lambda *_: None)
        quick = {i: J for (i, _), J in zip(specs, out)}
    store = []
    for i, ((lab, s), J) in enumerate(zip(items, res)):
        q = quick.get(i)
        qt = '' if q is None else ('%.0f' % q['days'] if q.get('days') else 'no end')
        if J.get('error'):
            log('   %-34s %s' % (lab, J['error'])); store.append(dict(label=lab, set=s, J=J)); continue
        log('   %-34s %s | %-7s %-7s | %-38s | %6.0f %5.2f | %6.0f %6.0f | %5.1f %5.2f | %5.2f | %5.1f %5.1f' % (
            lab, ''.join('%8.0f %6.0f %4.0f' % (f, h / 1e3, vs) for f, h, vs, _ in J['lim']), days_txt(J)[:7], qt, binds_txt(J)[:38],
            J['tape_lim_kg'], J['tape_ring_kg_m'], J['plates_kg_m'], J['hardware_kg_m'], J['q_cold_max'] / 1e3, J['cryo_max'] / 1e6, J['P_max'] / 1e6, J['volts_max'] / 1e3, J['I_max']))
        store.append(dict(label=lab, set=s, J=J, quick=None if q is None else {k: q.get(k) for k in ('days', 'why', 'final_thrust_N', 'thrust_max_N', 'p_eddy_max_kW', 'plate_t_max_K', 'wall_temp_max_K', 'q_cryo_cold_max_kW', 'p_cryo_max_MW', 'site_power_max_MW', 'volts_max_V', 'current_max_A', 'radiator_width_max_m', 'M_HARDWARE', 'tape_kg_m')}))
    json.dump(store, open(os.path.join(R.LOGS, name + '.json'), 'w'), default=float)
    return store


def never_lines(log, store):
    for q in store:
        J = q['J']
        if not J.get('error') and J['days'] is None:
            log('      %s: %s' % (q['label'], days_txt(J)))


# ------------------------------------------------------------------------------------------------ Part A
def part_a():
    log = Log('partA_budget.txt')
    log('Part A.  What holds model 4 back, for round 55\'s leading case: plate 2.2 m, the coil\'s outer edge at 2 m, 165 turns, pole pitch 100 m, LIM 300 m, ends spread over 33 m, each site on its own.')
    for cold, txt in ((True, 'THE BEARING\'S LEAK FOLLOWS THE CABLE\'S TEMPERATURE (LEV_COIL_T_REF = 300.0), the main figures'), (False, 'THE TOOL AS IT IS (the leak is 10 kW a site at every temperature)')):
        m = Model({}, cold); t = m.least_time(); S = m.S
        log(); log('   ' + txt)
        log('   The limits: tape %.1f A | voltage %.0f kV | site %.0f MW | plate %.0f K, which is %.0f kW of heat in each plate | slip 5 to %.0f m/s.  The plate\'s main current dies in %.1f ms at 293 K.' % (m.i_tape, S['volts'] / 1e3, S['power'] / 1e6, S['t_max'], m.heat_max() / 1e3, S['slip_max'], 1e3 * m.t['tau']))
        log('   At each speed the slip and the current that give the most thrust inside all the limits (FORMULA Y1).  %% is the share of each limit that is used.  SHARE: the share of the settled push that a')
        log('   LIM gets before the plate has left it (round 55\'s X6).  The last column is the limit that stops the current from rising.')
        log('   %9s %9s %8s | %6s %5s | %6s %5s | %6s %5s | %6s %5s | %7s %5s %5s | %5s | %6s | %s' % ('v, m/s', 'thrust N', '(kg)', 'slip', '%', 'amps', '%', 'kV', '%', 'MW', '%', 'heat kW', '%', 'K', 'share', 'cold kW', 'binds'))
        rows = []
        for v in (1.0, 10.0, 100.0, 300.0, 1000.0, 2000.0, 3000.0, 5000.0, 7000.0, m.v_end):
            st = m.best(v); tau = m.t['tau'] * m.r(st['T']); Q = S['lim_len'] / (v * tau); share = 1 - (1 - math.exp(-Q)) / Q
            rows.append(dict(v=v, share=share, **{k: st[k] for k in ('F', 'vs', 'I', 'volts', 'P', 'heat', 'T', 'q_cold', 'binds', 'slip_at', 'cryo', 'hyst', 'wall')}))
            log('   %9.0f %9.0f %8.1f | %6.0f %5.0f | %6.1f %5.0f | %6.1f %5.0f | %6.2f %5.0f | %7.0f %5.0f %5.0f | %5.2f | %6.1f | %s%s' % (
                v, st['F'], kg(st['F']), st['vs'], 100 * st['vs'] / S['slip_max'], st['I'], 100 * st['I'] / m.i_tape, st['volts'] / 1e3, 100 * st['volts'] / S['volts'], st['P'] / 1e6, 100 * st['P'] / S['power'],
                st['heat'] / 1e3, 100 * st['heat'] / m.heat_max(), st['T'], share, st['q_cold'] / 1e3, st['binds'], ', slip at its top' if st['slip_at'] == 'top' else ''))
        log('   Least time: %.0f days.  Share of it under each limit: %s.  Half of the time is spent above %.0f m/s.' % (t, ', '.join('%s %.0f%%' % kv for kv in sorted(((k, 100 * v) for k, v in m.bind_share.items()), key=lambda q: -q[1])),
                                                                                                         float(np.interp(0.5, np.cumsum(np.gradient(m.vg) / (np.interp(m.vg, m.vk, m.K) * np.array([q['F'] for q in m.st]))) / np.sum(np.gradient(m.vg) / (np.interp(m.vg, m.vk, m.K) * np.array([q['F'] for q in m.st]))), m.vg))))
        json.dump(dict(days=t, rows=rows, heat_max=m.heat_max(), tau=m.t['tau']), open(os.path.join(R.LOGS, 'partA_%s.json' % ('cold300' if cold else 'tool')), 'w'), default=float)
    # A2: what each limit is worth: take one limit away at a time
    log(); log('   WHAT EACH LIMIT IS WORTH: the least time with one limit taken away (FORMULA Y1), the leak following the cable.')
    for lab, s in (('all limits as they are', {}), ('no limit on the plate\'s heat (plate to 3,000 K)', dict(t_max=3000.0)), ('no limit on the site\'s power (1,000 MW)', dict(power=1e9)), ('no limit on the voltage (10 MV)', dict(volts=1e7)),
                   ('slip to 1,000 m/s', dict(slip_max=1000.0)), ('no heat and no power limit', dict(t_max=3000.0, power=1e9)), ('no heat, power or voltage limit, slip to 1,000', dict(t_max=3000.0, power=1e9, volts=1e7, slip_max=1000.0))):
        t, m = R.least(s); e = m.st[-1]
        log('      %-50s %7s days | at the end %5.0f N, %5.1f A, slip %4.0f m/s, heat %6.0f kW, site %6.1f MW | %s' % (lab, '%.0f' % t if t else 'never', e['F'], e['I'], e['vs'], e['heat'] / 1e3, e['P'] / 1e6, ', '.join('%s %.0f%%' % (k, 100 * v) for k, v in sorted(m.bind_share.items(), key=lambda q: -q[1]))))
    # the waves: where the heat and the thrust come from at the end
    import round56_field as F
    c = R.case_of({}); f = R._field(c)
    log(); log('   WHERE THE THRUST AND THE HEAT COME FROM AT 8,847 m/s, 200 m/s of slip, 104.8 A, plate at 293 K (FORMULA): by the length of the waves that the coils\' field is made of.')
    bands = ((0.0, 0.5), (0.5, 0.9), (0.9, 1.0226), (1.0226, 1.1), (1.1, 1.5), (1.5, 4.0), (4.0, 1e9))
    out = f.split(8847.0, 200.0, 1.0, bands)
    log('      A wave runs at (coil frequency) / (its wave number).  The main wave (1.00) runs 200 m/s faster than the plate.  Waves up to 1.0226 times the main wave number run faster than the plate and push it; shorter ones run slower and hold it back.')
    for (lo, hi), (fo, he) in zip(bands, out):
        log('      wave number %6.4g to %-8.4g x the main: %8.1f N %8.1f kW' % (lo, hi, fo * 104.8 ** 2, he * 104.8 ** 2 / 1e3))
    log('      waves that run the other way and the rest:   %8.1f N %8.1f kW' % (out[-1][0] * 104.8 ** 2, out[-1][1] * 104.8 ** 2 / 1e3))
    tot = f.site(8847.0, 200.0, 1.0); log('      all: %.1f N, %.1f kW' % (tot[0] * 104.8 ** 2, tot[1] * 104.8 ** 2 / 1e3))


# ------------------------------------------------------------------------------------------------ Part B
def _b(n, title, items, note=''):
    log = Log('partB%s.txt' % n)
    log('Part B%s.  %s  One item changed, the rest as round 55\'s leading case (plate 2.2 m, outer edge 2 m, 165 turns of 3 mm tape in 2 layers, pole pitch 100 m, LIM 300 m in 500 m, ends spread over 33 m, 200 mm titanium aluminide, gap 200 mm, 70 K, 100 kV, 12 MW, slip 5 to 200 m/s, each site on its own).' % (n, title))
    log(HEAD1)
    if note:
        log('   ' + note)
    st = table(log, items, 'partB%s' % n.split('_')[0])
    never_lines(log, st)
    return log, st


def part_b1():
    items = []
    for w in (0.5, 1.0, 1.5, 2.0, 2.5, 3.0):
        n = min(165, int(w / 2 / 0.00406 + 1e-9))
        items.append(('outer edge %.1f m, plate %.1f m%s' % (w, w + 0.2, '' if n == 165 else ', %d turns' % n), dict(w_coil=w, turns=n)))
    _b('1_coil_width', 'The coil\'s width: its outer edge at 0.5 to 3.0 m, the plate 100 mm wider on each side.', items,
       '165 turns of 3 mm tape side by side are 0.67 m wide and a coil has two sides, so a coil of 165 turns cannot be narrower than 1.34 m.  At 0.5 and 1.0 m the most turns that fit are taken (61 and 123).')


def part_b2():
    items = []
    for p in (12.5, 25.0, 50.0, 100.0, 200.0):
        items.append(('pitch %g m, LIM 300 m (%g pitches)' % (p, 300 / p), dict(pitch=p)))
    for p in (12.5, 25.0, 50.0, 100.0):
        if p != 100.0:
            items.append(('pitch %g m, LIM %g m (3 pitches)' % (p, 3 * p), dict(pitch=p, lim_len=3 * p)))
    items.append(('pitch 200 m, LIM 500 m (2.5 pitches)', dict(pitch=200.0, lim_len=500.0)))
    log, st = _b('2_pole_pitch', 'The coil\'s length, which is the pole pitch.', items,
                 'The ends are spread over a third of the pole pitch.  A LIM of 300 m with a 200 m pitch is 1.5 pitches: 4 whole coils and one with half the turns.  Three pitches of 200 m are 600 m and do not fit in 500 m; 500 m (2.5 pitches, no gap between the LIMs) is given instead.')
    log(); log('   THE SUPPLY THAT FOLLOWS, at 8,847 m/s and 200 m/s of slip: frequency = (plate + slip) / (2 x pitch); the coil\'s voltage by the tool\'s formula, 2 pi f mu0 N^2 pitch I, does not depend on the pitch, because a coil half as long has half the inductance and runs at twice the frequency.')
    for q in st:
        S = full(q['set']); J = q['J']
        if not J.get('error'):
            log('      %-38s %6.1f Hz | %3.0f coils in a LIM | 100 kV is reached at %5.1f A at the end; the least-time current at the end is %5.1f A, %5.1f kV at most | hysteresis at most %5.2f kW a LIM' % (q['label'], 9047.0 / (2 * S['pitch']), 3 * S['pitch_count'], 100e3 / (2 * math.pi * 9047.0 / (2 * S['pitch']) * R.MU0 * 165 ** 2 * S['pitch']), J['I_end'], J['volts_max'] / 1e3, J['hyst_max'] / 1e3))


def part_b3():
    items = [('flat (all turns cross side by side)', dict(spread=0.0))]
    items += [('spread over %g m' % p, dict(spread=p)) for p in (10.0, 20.0, 33.0, 50.0, 66.0, 90.0)]
    items += [('flat, turned down %.1f m' % d, dict(spread=0.0, drop=d)) for d in (0.2, 0.5, 1.0)]
    items += [('spread 33 m, turned down %.1f m' % d, dict(drop=d)) for d in (0.2, 0.5, 1.0)]
    items += [('spread 33 m, end coils with half the turns', dict(grade=(0.5,))), ('spread 33 m, end coils 1/3 and 2/3', dict(grade=(1 / 3.0, 2 / 3.0))), ('flat, end coils 1/3 and 2/3', dict(spread=0.0, grade=(1 / 3.0, 2 / 3.0))),
              ('spread 33 m, coils 5/6 of a pitch long', dict(chord=5 / 6.0)), ('spread 33 m, coils 2/3 of a pitch long', dict(chord=2 / 3.0)), ('flat, coils 5/6 of a pitch long', dict(spread=0.0, chord=5 / 6.0)),
              ('spread 33 m, 5/6, graded, down 0.5 m', dict(chord=5 / 6.0, grade=(1 / 3.0, 2 / 3.0), drop=0.5))]
    _b('3_coil_ends', 'The design of the coil\'s ends.', items,
       '"Spread over p": each turn crosses over a little farther along the ring than its neighbor, so the 165 crossings lie over p meters.  "Turned down by h": the ends of the turns are bent away from the plate by h before they cross.  '
       '"End coils with fewer turns": the first and the last coils of a LIM have that share of the turns (or of the current).  "Coils 5/6 of a pitch long": a short-pitched winding in two layers.')


def part_b4():
    items = [('plate %.2f m (%s)' % (w, t), dict(w_plate=w)) for w, t in ((1.0, '0.5 of the coil'), (1.5, '0.75 of the coil'), (2.0, 'the coil\'s outer edge'), (2.2, '100 mm more each side, the rule'), (2.4, '200 mm more'), (2.8, '400 mm more'))]
    _b('4_plate_width', 'The plate\'s width for the leading coil (outer edge 2 m).', items)


def part_b5():
    _b('5_plate_thickness', 'The plate\'s thickness.', [('%g mm' % (1000 * d), dict(t_plate=d)) for d in (0.025, 0.05, 0.1, 0.2, 0.3)])


def part_b7():
    items = []
    for n in (50, 100, 165, 208, 300, 400):
        sheet = n * 0.00406
        if 2 * sheet <= 2.0:
            items.append(('%d turns (winding %.2f m wide)' % (n, sheet), dict(turns=n)))
        else:
            w = round(2 * sheet + 0.2, 2)
            items.append(('%d turns: outer edge %.2f m, plate %.2f' % (n, w, w + 0.2), dict(turns=n, w_coil=w)))
    log, st = _b('7_turns', 'The turns.', items, 'The winding is the turns side by side, 4.06 mm each.  300 and 400 turns are 1.22 and 1.62 m wide and do not fit in a coil whose outer edge is at 2 m; they are given with the outer edge at twice the winding\'s width and 0.2 m more, and the plate 100 mm wider on each side.')
    log(); log('   THE TAPE\'S LIMIT of each winding in its own field at 70 K, by the 50% rule (round56_tape.py from "70K angle dependences.xlsx"), and the current at which 100 kV is reached at the end (9,047 m/s of wave):')
    import round56_tape as tp
    for n in (50, 100, 165, 208, 300, 400):
        W = tp.winding(n, 2, 3, 70.0)
        log('      %3d turns: coil limit %6.1f A (worst tape %6.1f A at %.3f T, %4.1f degrees from its normal); ampere-turns at the limit %6.1f kA; 100 kV at %6.1f A' % (n, W['I_lim'], W['ic_worst'], W['B_worst'], W['theta_worst'], n * W['I_lim'] / 1e3, 100e3 / (2 * math.pi * 9047.0 / 200 * R.MU0 * n ** 2 * 100)))


def part_b8():
    import round56_tape as tp
    items = [('3 mm, 2 layers, 165 turns (the book)', {}), ('3 mm, 1 layer, 165 turns', dict(layers=1)), ('3 mm, 4 layers, 165 turns', dict(layers=4)),
             ('6 mm, 1 layer, 95 turns (same width)', dict(tape=6, layers=1, turns=95)), ('6 mm, 2 layers, 95 turns', dict(tape=6, layers=2, turns=95)),
             ('12 mm, 1 layer, 51 turns (same width)', dict(tape=12, layers=1, turns=51)), ('12 mm, 2 layers, 51 turns', dict(tape=12, layers=2, turns=51)),
             ('6 mm, 2 layers, 165 turns, outer 2.53 m', dict(tape=6, layers=2, turns=165, w_coil=2.53)), ('12 mm, 1 layer, 165 turns, outer 4.51 m', dict(tape=12, layers=1, turns=165, w_coil=4.51))]
    log, st = _b('8_tape', 'The tape: 3, 6 or 12 mm.', items,
                 'A turn takes the tape\'s width and 1.06 mm of insulation.  165 turns of 6 mm tape are 1.16 m wide and of 12 mm tape 2.15 m, which does not fit in a coil with its outer edge at 2 m.  So each wider tape is given twice: with the turns that make the winding as wide as the book\'s 0.67 m (95 and 51), and with 165 turns in a wider coil.')
    log(); log('   THE WINDINGS (FORMULA on the measured tape, 70 K, "70K angle dependences.xlsx"; the 50% rule):')
    log('      %-28s %8s %10s %22s %12s %12s %14s %14s %16s' % ('', 'width m', 'coil A', 'worst tape A, T, deg', 'kA-turns', 'A per mm', 'kV at the end', 'tape kg/LIM', 'loss at limit J/m'))
    for lab, s in items:
        S = full(s); W = tp.winding(S['turns'], S['layers'], S['tape'], 70.0); I = 183.1 if not s else W['I_lim']
        log('      %-28s %8.2f %10.1f %9.1f %6.3f %5.1f %12.1f %12.1f %14.1f %14.0f %16.4g' % (lab[:28], S['sheet'], I, W['ic_worst'], W['B_worst'], W['theta_worst'], S['turns'] * I / 1e3, I / (S['tape'] + 1.06),
                                                                                    2 * math.pi * 9047.0 / 200 * R.MU0 * S['turns'] ** 2 * 100 * I / 1e3, 2 * (S['w_coil'] + 100) * S['turns'] * 9 * S['layers'] * S['tape'] / 1000 * 8e-5 * 8890, tp.q_loss(W, I)))
    log('      The voltage in the "kV at the end" column is what the full current would need at 9,047 m/s of wave; the coil is held to 100 kV, so the current is cut there.')


COLD = ((70.0, 'nitrogen at 0.4 atm, the book'), (68.0, 'nitrogen, as cold as taken here'), (50.0, 'helium or hydrogen gas'), (40.0, 'helium or hydrogen gas'), (30.0, 'helium or hydrogen gas'), (20.0, 'helium gas; hydrogen boils at 20.4 K'))


def part_b9():
    import round56_tape as tp
    items = []
    for T, txt in COLD:
        items.append(('%g K, %s' % (T, 'the book\'s cold plant'), dict(t_coil=T)))
    for T, txt in COLD:
        items.append(('%g K, plants of today' % T, dict(t_coil=T, cryo='plants')))
    log, st = _b('9_cold', 'The cold: the coils\' temperature.', items,
                 'The bearing\'s coils stay on nitrogen in every line; only the LIM\'s coils are colder.  "The book\'s cold plant": 5% of the ideal, heat given up at 400 K (Equation 14.1; the tool lifts from 77.4 K at 70 K, 83 W for a watt).  "Plants of today": the share of the ideal that built plants reach (round 44\'s lookups).')
    log(); log('   THE TAPE\'S LIMIT IN THE WINDING\'S OWN FIELD (165 turns, 2 layers of 3 mm, flat), from the measured data (D:/AST/ORE/Superconductors/Theva_data/"<T>K angle dependences.xlsx"), and the cold plant:')
    log('      %-44s %10s %10s %24s %16s %14s %12s' % ('', 'no field A', 'coil A', 'worst tape A, T, deg', 'x the 70 K limit', 'book W/W', 'plants W/W'))
    for T, txt in COLD:
        W = tp.winding(165, 2, 3, T); I = 183.1 if T == 70.0 else W['I_lim']
        log('      %5.1f K  %-34s %10.0f %10.1f %10.1f %6.3f %5.1f %16.2f %14.1f %12.1f   file: %s' % (T, txt, W['ic0'], I, W['ic_worst'], W['B_worst'], W['theta_worst'], I / 183.1, R.watts_per_watt(T, 'book'), R.watts_per_watt(T, 'plants'),
                                                                                             tp.fname(T) if T in tp.FILES else 'between "%s" and "%s"' % (tp.fname(65), tp.fname(70))))
    log('      The leak into the LIM coils\' cold boxes is %.1f kW a site in every line (the tool\'s 0.1%% of the sunlight and the Earth\'s heat on the cold boxes\' area).  A colder box behind a nitrogen shield was not sized.' % (Model({}).q_env_coil / 1e3))


def part_b10():
    log, st = _b('10_voltage', 'The voltage limit.', [('%g kV' % (v / 1e3), dict(volts=v)) for v in (50e3, 100e3, 150e3, 200e3, 300e3)])
    m = Model({}); m.least_time()
    log(); log('   DOES THE VOLTAGE BIND?  In the leading case at 100 kV the largest voltage on the least-time path is %.1f kV, at %.0f m/s; the tape\'s 183.1 A would need %.0f kV at the end.' % (max(q['volts'] for q in m.st) / 1e3, m.vg[int(np.argmax([q['volts'] for q in m.st]))], m.i_tape / m.i_volt(m.v_end, 200.0) * 100))


def part_b11():
    log, st = _b('11_power', 'The power of a site.', [('%g MW' % (p / 1e6), dict(power=p)) for p in (8e6, 12e6, 25e6, 50e6, 100e6)])
    log(); log('   WHERE THE POWER GOES at 1,000 and at the end, on the least-time path (FORMULA): into thrust (thrust x speed), into the plates\' heat, into the cold plant, into the losses of the inverters and the motor (10% and 5%).')
    for p in (8e6, 12e6, 25e6, 50e6, 100e6):
        m = Model(dict(power=p)); m.least_time()
        for v in (1000.0, m.v_end):
            q = m.best(v)
            log('      %5.0f MW, %6.0f m/s: site draws %6.2f MW | thrust %6.2f MW (%4.0f N a LIM) | plates\' heat %5.2f MW | cold plant %5.2f MW | hysteresis %5.3f MW | losses %5.2f MW | %s' % (
                p / 1e6, v, q['P'] / 1e6, 2 * q['F'] * v / 1e6, q['F'], 2 * q['heat'] / 1e6, q['cryo'] / 1e6, 2 * q['hyst'] / 1e6, (q['P'] - 2 * q['F'] * v - 2 * q['heat'] - q['cryo'] - 2 * q['hyst']) / 1e6, q['binds']))
    log('   THE RING\'S TOTAL: sites x power: ' + ', '.join('%g MW: %.0f GW' % (p / 1e6, p * R.N_SITES / 1e9) for p in (8e6, 12e6, 25e6, 50e6, 100e6)))


def part_b12():
    items = [('LIM %g m in 500 m' % l, dict(lim_len=l)) for l in (300.0, 400.0, 500.0)]
    items += [('gap %g mm' % (1000 * g), dict(gap=g)) for g in (0.1, 0.15, 0.2)]
    items += [('slip to %g m/s' % s, dict(slip_max=s)) for s in (200.0, 300.0, 500.0)]
    items += [('plate limit %g K' % t, dict(t_max=t)) for t in (400.0, 500.0, 600.0, 700.0)]
    items += [('cable radiates from the plates\' 4.4 m2, e 0.6', dict(a_cable=4.4, em_cable=0.6)), ('warm radiators 1.5 m2 a meter', dict(a_rad=1.5)), ('warm radiators 3.0 m2 a meter', dict(a_rad=3.0)),
              ('limit 700 K and radiators 3.0 m2', dict(t_max=700.0, a_rad=3.0)), ('four LIMs at a site', dict(per_side=2)), ('four LIMs at a site, 24 MW', dict(per_side=2, power=24e6))]
    _b('12_other', 'Other parameters (the book session\'s reading of "any other parameters", and two of mine: the warm radiators and the two together).', items,
       'The tool lets the cable\'s whole 7.5 m2 on each meter radiate to the casing wall at an emissivity of 0.85, and the wall gives the heat to 0.75 m2 of warm radiator on each meter of ring.  The radiators, not the plates\' own surface, are what hold the plates at 500 K: see Part A.')


METAL_TXT = (('gamma_titanium', 'titanium aluminide (the book)'), ('al6061', 'aluminum alloy 6061-T6'), ('copper', 'copper'), ('ti6al4v', 'titanium alloy Ti-6Al-4V'), ('ss304', 'stainless steel 304'))


def part_b6():
    items = [('%g x 10^-8 ohm m' % r, dict(metal='rho_%ge-08' % r)) for r in (2, 5, 10, 20, 40, 75, 120, 200)]
    for k, txt in METAL_TXT:
        m = R.METALS[k]
        items.append(('%s, limit %g K' % (txt[:22], m['t_max']), dict(metal=k)))
        if m['t_max'] > 500.0:
            items.append(('%s, held to 500 K' % txt[:22], dict(metal=k, t_max=500.0)))
    items.append(('titanium aluminide to its own 1,000 K', dict(t_max=1000.0)))
    items += [('slit along into %d strips' % n, dict(strips=n)) for n in (2, 4, 8)]
    items += [('bars across, %g m long' % b, dict(across=b)) for b in (0.1, 0.3, 0.6, 1.0)]
    log, st = _b('6_plate_material', 'The plate\'s material and construction.', items,
                 'First the resistivity as a number, with titanium aluminide\'s density and the tool\'s 500 K limit.  Then real metals, each with its own looked-up resistivity, density and highest temperature for years (runs/round56_logs/lookup_round56.md).  '
                 'Then the construction, in titanium aluminide: slit ALONG the ring into strips (no current from strip to strip), and cut ACROSS into separate bars of that length along the ring.')
    log(); log('   THE METALS as carried (LOOKED UP unless marked; sources in lookup_round56.md):')
    for k, txt in METAL_TXT:
        m = R.METALS[k]
        log('      %-30s %7.2f x 10^-8 ohm m at 293 K, %7.2f at 500 K (line through the looked-up points) | %5.0f kg/m3 | limit %5.0f K | bare metal radiates %.2f | both plates 2.2 m x 200 mm: %6.0f kg/m' % (
            txt, m['rho'] * 1e8, m['rho'] * 1e8 * (1 + m['alpha'] * 207), m['dens'], m['t_max'], m['em'], 2 * m['dens'] * 2.2 * 0.2))
    log(); log('   THE TIME in which the plate\'s main current dies (293 K), which is what the construction changes:')
    for q in st:
        if not q['J'].get('error'):
            log('      %-40s %8.1f ms (halved every %.1f ms)' % (q['label'], 1e3 * q['J']['tau'], 693 * q['J']['tau']))


# ------------------------------------------------------------------------------------------------ Part C: the search
PITCHES = (5.0, 6.25, 10.0, 12.5, 20.0, 25.0, 50.0)


def _line(log, lab, s, J, extra=''):
    if J.get('error') or J['days'] is None:
        log('   %-4s %-78s %s' % (lab, sid(s)[:78], days_txt(J))); return
    log('   %-4s %-78s %6.1f d | end %4.0f N %5.1f A slip %3.0f | heat most %4.0f kW, plate %3.0f K | cold %5.1f kW, %4.2f MW | %5.1f kV | tape %5.0f kg/LIM | hardware %6.0f | %5.0f Hz | %s%s' % (
        lab, sid(s)[:78], J['days'], J['F_end'], J['I_end'], J['vs_end'], J['heat_most'] / 1e3, J['T_max'], J['q_cold_max'] / 1e3, J['cryo_max'] / 1e6, J['volts_max'] / 1e3, J['tape_lim_kg'], J['hardware_kg_m'], J['f_end_hz'], binds_txt(J)[:30], extra))


def part_c1():
    """the grid over the items that matter most, inside the book's limits of power, voltage, cold, tape, slip, gap and plate temperature"""
    log = Log('partC1_grid.txt')
    grid = [dict(pitch=p, lim_len=l, w_coil=w, t_plate=d, turns=n) for p in PITCHES for l in (300.0, 400.0, 500.0) for w in (1.5, 2.0, 2.5) for d in (0.05, 0.1, 0.2) for n in (100, 165)]
    log('Part C1.  The search, first step: every combination of pole pitch (%s m), LIM length (300, 400, 500 m in 500 m), coil outer edge (1.5, 2.0, 2.5 m; plate 100 mm wider each side), plate thickness (50, 100, 200 mm)' % ', '.join('%g' % p for p in PITCHES))
    log('   and turns (100, 165): %d sets.  Held at the book\'s values: titanium aluminide, 3 mm tape in 2 layers, 70 K, 100 kV, 12 MW, slip 5 to 200 m/s, gap 200 mm, plate limit 500 K, two LIMs a site, ends spread over a third of the pitch, each site on its own.' % len(grid))
    log('   The screen is the least time any controller could get (FORMULA Y1), the bearing\'s leak following the cable\'s temperature.')
    res = R.least_many(grid, True, log)
    order = sorted(range(len(grid)), key=lambda i: res[i]['days'] if res[i].get('days') else 1e9)
    json.dump([dict(set=grid[i], J=res[i]) for i in order], open(os.path.join(R.LOGS, 'partC1.json'), 'w'), default=float)
    n400 = sum(1 for J in res if J.get('days') and J['days'] < 400); n730 = sum(1 for J in res if J.get('days') and J['days'] < 730)
    log('   %d sets: %d under 400 days, %d under 730 days, %d with no end.  All of them, the shortest first:' % (len(grid), n400, n730, sum(1 for J in res if not J.get('days'))))
    for r_, i in enumerate(order):
        _line(log, '%d' % (r_ + 1), grid[i], res[i])
    log(); log('   HOW MUCH EACH ITEM MATTERS IN THIS GRID: the shortest time with the item held at each value (the other four free), and the median.')
    for k, vals in (('pitch', PITCHES), ('lim_len', (300.0, 400.0, 500.0)), ('w_coil', (1.5, 2.0, 2.5)), ('t_plate', (0.05, 0.1, 0.2)), ('turns', (100, 165))):
        log('      %-8s ' % k + ' | '.join('%g: best %s, median %s' % (v, *(lambda d: ('%.0f' % min(d), '%.0f' % float(np.median(d))) if d else ('never', 'never'))([res[i]['days'] for i in range(len(grid)) if grid[i][k] == v and res[i].get('days')])) for v in vals))


TIER1 = dict(pitch=PITCHES, lim_len=(300.0, 400.0, 500.0), w_coil=(1.5, 2.0, 2.5, 3.0), over=(0.0, 0.1, 0.2, 0.4), t_plate=(0.025, 0.05, 0.1, 0.2, 0.3), turns=(50, 100, 130, 165, 208),
             spread_f=(0.0, 1 / 6.0, 1 / 3.0, 2 / 3.0), drop=(0.0, 0.5), grade=((), (0.5,), (1 / 3.0, 2 / 3.0)), chord=(1.0, 5 / 6.0, 2 / 3.0))
TIER2 = dict(TIER1, metal=('gamma_titanium', 'rho_2e-07', 'rho_4e-07', 'rho_1.2e-06', 'rho_2e-06', 'al6061', 'copper', 'ti6al4v', 'ss304'), strips=(1, 2, 4), gap=(0.1, 0.15, 0.2), slip_max=(200.0, 300.0, 500.0),
             a_rad=(0.75, 1.5, 3.0), per_side=(1, 2))
TIER3 = dict(TIER2, power=(8e6, 12e6, 16e6, 25e6, 50e6), volts=(100e3, 200e3, 300e3), t_coil=(70.0, 68.0, 50.0, 30.0, 20.0), tape_w=((3, 2, 1.0), (3, 1, 1.0), (3, 4, 1.0), (6, 1, 0.575), (6, 2, 0.575), (12, 1, 0.31), (12, 2, 0.31)))


def _apply(s, k, v):
    s = dict(s)
    if k == 'spread_f':
        s['spread'] = round(v * s.get('pitch', 100.0), 3); s['_sf'] = v
    elif k == 'tape_w':                       # tape width, layers, and the turns that keep the winding's width
        s['tape'], s['layers'] = v[0], v[1]; s['turns'] = int(round(s.get('_n3', s.get('turns', 165)) * v[2])); s['_tw'] = v
    elif k == 'pitch':
        s['pitch'] = v
        if '_sf' in s:
            s['spread'] = round(s['_sf'] * v, 3)
    elif k == 'turns':
        s['turns'] = v; s['_n3'] = v
    else:
        s[k] = v
    if k == 'metal' and 't_max' in s:
        del s['t_max']
    return s


def _clean(s):
    return {k: v for k, v in s.items() if not k.startswith('_')}


def descend(log, start, moves, rounds=4):
    """one item at a time to its best value, again and again until nothing gains half a day"""
    s = dict(start); t = R.least_many([_clean(s)], True, lambda *_: None)[0]['days'] or 1e9
    for rd in range(rounds):
        gained = False
        for k, vals in moves.items():
            cand = [_apply(s, k, v) for v in vals]
            res = R.least_many([_clean(c) for c in cand], True, lambda *_: None)
            d = [J['days'] if J.get('days') else 1e9 for J in res]
            i = int(np.argmin(d))
            log('      %-9s %s' % (k, ' | '.join('%s: %s' % (('%g' % v) if isinstance(v, float) else str(v).replace(' ', ''), '%.1f' % x if x < 1e9 else 'no') for v, x in zip(vals, d))))
            if d[i] < t - 0.5:
                s, t = cand[i], d[i]; gained = True
        log('      after pass %d: %.1f days  %s' % (rd + 1, t, sid(_clean(s))))
        if not gained:
            break
    return _clean(s), t


def part_c2():
    log = Log('partC2_descent.txt')
    top = json.load(open(os.path.join(R.LOGS, 'partC1.json')))[0]['set']
    log('Part C2.  The search, second step: from the grid\'s best set, one item at a time is moved to its best value, and that is done again until nothing gains half a day (FORMULA Y1).  Each line gives the least time in days for every value tried.')
    log('   "spread_f" is the spread of the ends as a share of the pole pitch.  "tape_w" is (tape mm, layers, turns as a share of the 3 mm winding\'s, so that the winding stays as wide).  "rho_x" is titanium aluminide with another resistivity.')
    out = {}
    for name, moves, txt in (('tier1', TIER1, 'TIER 1: only the coils and the plate\'s size are open (pitch, LIM length, coil width, plate width, thickness, turns, ends).  The book\'s titanium aluminide, tape, 70 K, 100 kV, 12 MW, slip to 200 m/s, gap, two LIMs, 500 K.'),
                             ('tier2', TIER2, 'TIER 2: also the plate\'s metal and slits, the gap, the slip to 500 m/s, the warm radiators and four LIMs a site.  Still 12 MW, 100 kV, 70 K and the book\'s tape.'),
                             ('tier3', TIER3, 'TIER 3: everything on the list, with the power to 50 MW, the voltage to 300 kV, the cold to 20 K and the tape to 12 mm.')):
        log(); log('   ' + txt)
        s, t = descend(log, out['tier1']['set'] if name != 'tier1' and 'tier1' in out else top, moves)
        out[name] = dict(set=s, days=t)
        json.dump(out, open(os.path.join(R.LOGS, 'partC2.json'), 'w'), default=float)
    log(); log('   THE BEST OF EACH TIER')
    for name in out:
        J = R.least_many([out[name]['set']], True, lambda *_: None)[0]
        _line(log, name[-1], out[name]['set'], J)


# ------------------------------------------------------------------------------------------------ Part E: how sure
def lead_sets():
    """the leading sets of the report: name -> set (from the search's files)"""
    p = os.path.join(R.LOGS, 'leading_sets.json')
    return json.load(open(p)) if os.path.exists(p) else {}


def part_e():
    import lim_field_table as L, round56_field as F, lim_physics as phys
    from round49_plate import Sheets
    log = Log('partE_how_sure.txt')
    log('Part E3.  How sure model 4 is for the leading sets (FORMULA).')
    rng = np.random.default_rng(56); store = {}
    for name, s in lead_sets().items():
        rec = store[name] = {}
        S = full(s); c = R.case_of(s); c1 = dict(c, rho_293K=R.RHO_REF); sc = c['rho_293K'] / R.RHO_REF
        m = Model(s); m.least_time(); e = m.st[-1]; I = e['I']; r = 1.0 / m.r(e['T']) * sc
        log(); log('   SET %s: %s' % (name, sid(s)))
        log('   at the end of the deployment on the least-time path: %.0f m/s, slip %.0f m/s, %.1f A, plate %.0f K' % (m.v_end, e['vs'], I, e['T']))
        if F.extras(c)['across'] or F.extras(c)['strips'] > 1:
            log('   (a slit plate: the finer cut is not made for it)'); continue
        # 1. a finer cut
        base = F.Field56(c1, F.sheets56(c1))
        ny = 2 * max(12, math.ceil(12 * S['w_plate'] / 1.2 - 1e-9))
        fine = F.Field56(c1, Sheets(S['w_plate'], S['t_plate'], R.RHO_REF, 2 * ny, 12, 0.005, 0.0025), n_b=24, nodes=480, kmax=32.0)
        long_ = F.Field56(c1, base.sh, lam_own=12000.0) if S['sites'] == 'own' else None
        log('   1. A FINER CUT: the plate in %d x 12 cells in place of %d x 8, the winding in 24 bundles in place of 12, waves down to 0.2 m in place of 0.39 m, 480 wave numbers in place of 320; and the LIM alone on 12 km of plate in place of 6 km.' % (2 * ny, ny))
        for v in (1.0, 100.0, 1000.0, 3000.0, m.v_end):
            b = m.best(v); rr = 1.0 / m.r(b['T']) * sc; A2 = b['I'] ** 2
            x, y = base.site(v, b['vs'], rr), fine.site(v, b['vs'], rr); z = long_.site(v, b['vs'], rr) if long_ else (float('nan'),) * 2
            rec.setdefault('fine', []).append(dict(v=v, dF=100 * (y[0] / x[0] - 1), dH=100 * (y[1] / x[1] - 1), F=x[0] * A2, H=x[1] * A2))
            log('      %6.0f m/s, slip %3.0f, %5.1f A: as run %7.1f N %7.1f kW | finer %7.1f N %7.1f kW (%+.1f%%, %+.1f%%) | 12 km of plate %7.1f N %7.1f kW' % (v, b['vs'], b['I'], x[0] * A2, x[1] * A2 / 1e3, y[0] * A2, y[1] * A2 / 1e3, 100 * (y[0] / x[0] - 1), 100 * (y[1] / x[1] - 1), z[0] * A2, z[1] * A2 / 1e3))
        # 2. random phases
        if S['sites'] == 'own':
            sh = Sheets(S['w_plate'], S['t_plate'], R.RHO_REF, ny, 5, 0.015, 0.0)
            one = np.array(F.Field56(c1, sh, nodes=160).site(m.v_end, e['vs'], r)) * I * I
            rows = np.array([F.Field56(c1, sh, nodes=160, phases=rng.uniform(0, 2 * math.pi, 20)).site(m.v_end, e['vs'], r) for _ in range(24)]) * I * I
            step = np.array(F.Field56(dict(c1, sites='step'), sh, nodes=160).site(m.v_end, e['vs'], r)) * I * I
            rec['rand'] = dict(mean=float(rows[:, 0].mean()), err=float(rows[:, 0].std(ddof=1) / 24 ** .5), sd=float(rows[:, 0].std(ddof=1)), alone=float(one[0]), step=float(step[0]), heat_alone=float(one[1]), heat_step=float(step[1]))
            log('   2. RANDOM PHASES at the end: 24 rows of 20 sites with phases drawn at random: %.0f +- %.0f N a LIM, %.0f +- %.0f kW; one LIM alone (the table\'s way): %.0f N, %.0f kW; one row differs from the next by %.0f N a LIM (one standard deviation).  All sites in step: %.0f N, %.0f kW.' % (
                rows[:, 0].mean(), rows[:, 0].std(ddof=1) / 24 ** .5, rows[:, 1].mean() / 1e3, rows[:, 1].std(ddof=1) / 24 ** .5 / 1e3, one[0], one[1] / 1e3, rows[:, 0].std(ddof=1), step[0], step[1] / 1e3))
        # 3. model 1 beside model 4 for this set, at walking pace and at the end: the slip of most thrust
        p1 = dict(n_turns=S['turns'], w_coil=S['w_coil'], gap=S['gap'], tau_p=S['pitch'], rho_293K=m.rho, alpha=m.alpha, material='x', v_slip_min=5.0, t_plate=S['t_plate'], l_active=S['lim_len'], thrust_efficiency=1.0)
        log('   3. MODEL 1 BESIDE MODEL 4 for this set, 100 A in the coils, plate at 300 K: thrust (N) against the slip (m/s).')
        sl = (2, 5, 10, 20, 37, 60, 100, 150, 200, 300, 500)
        log('      %-28s' % 'slip' + ''.join('%8g' % q for q in sl))
        m5 = Model(dict(s, slip_max=max(500.0, S['slip_max'])))
        for v in (10.0, 1000.0, 8847.0):
            log('      %-28s' % ('%g m/s: model 1' % v) + ''.join('%8.0f' % phys.calc_thrust_model1(q / (2 * S['pitch']), (v + q) / (2 * S['pitch']), 100.0, 300.0, p1) for q in sl))
            log('      %-28s' % '          model 4' + ''.join('%8.0f' % (m5.tab(v, float(q), m5.r(300.0))[0] * 1e4) for q in sl))
        f1 = [phys.calc_thrust_model1(q / (2 * S['pitch']), (10 + q) / (2 * S['pitch']), 100.0, 300.0, p1) for q in np.geomspace(1, 700, 200)]
        f4 = [m5.tab(10.0, float(q), m5.r(300.0))[0] for q in np.geomspace(5, 700, 200)]
        rec.update(slip1=float(np.geomspace(1, 700, 200)[int(np.argmax(f1))]), slip4=float(np.geomspace(5, 700, 200)[int(np.argmax(f4))]), tau=m.t['tau'], end=dict(v=m.v_end, vs=e['vs'], I=I, T=e['T']))
        json.dump(store, open(os.path.join(R.LOGS, 'partE.json'), 'w'), default=float)
        log('      slip of most thrust at 10 m/s: model 1 %.0f m/s, model 4 %.0f m/s; the plate\'s main current dies in %.1f ms (halved every %.1f ms) at 293 K' % (np.geomspace(1, 700, 200)[int(np.argmax(f1))], np.geomspace(5, 700, 200)[int(np.argmax(f4))], 1e3 * m.t['tau'], 693 * m.t['tau']))


# ------------------------------------------------------------------------------------------------ Part C3: the runs
BOOK_PLATE = dict(w_coil=2.0, edge='mean', w_plate=1.2)          # Table 9.1's plate, with the coil's 2 m as its middle turn (the tool's reading)


def named_sets():
    """the sets carried through Parts C, D and E"""
    n = {'A pitch only': dict(pitch=12.5),
         'B Table 9.1, pitch only': dict(BOOK_PLATE, pitch=12.5),
         'C pitch 12.5, LIM 500': dict(pitch=12.5, lim_len=500.0)}
    g = os.path.join(R.LOGS, 'partC1.json')
    if os.path.exists(g):
        n['D grid best'] = json.load(open(g))[0]['set']
    t = os.path.join(R.LOGS, 'partC2.json')
    if os.path.exists(t):
        for k, lab in (('tier1', 'E tier 1 best'), ('tier2', 'F tier 2 best'), ('tier3', 'G tier 3 best')):
            J = json.load(open(t))
            if k in J:
                n[lab] = J[k]['set']
    return n


def run_line(log, lab, s, J, least=None):
    if J is None:
        log('   %-26s not run' % lab); return
    if not J.get('days'):
        log('   %-26s %s' % (lab, J.get('why', '?')[:150])); return
    log('   %-26s %7.1f d%s | thrust most %5.0f N (day %3.0f), end %4.0f N (%4.1f kg) | most %5.1f A, %5.1f kV | heat %4.0f kW, plate %3.0f K, wall %3.0f K | cold %5.1f kW, %4.2f MW, radiator %5.2f m | site %5.2f MW | hardware %6.0f, tape %5.2f kg/m' % (
        lab, J['days'], '' if least is None else ' (least %.0f)' % least, J['thrust_max_N'], J['thrust_max_day'], J['final_thrust_N'], kg(J['final_thrust_N']), J['current_max_A'], J['volts_max_V'] / 1e3, J['p_eddy_max_kW'], J['plate_t_max_K'], J['wall_temp_max_K'],
        J['q_cryo_cold_max_kW'], J['p_cryo_max_MW'], J['radiator_width_max_m'], J['site_power_max_MW'], J['M_HARDWARE'], J['tape_kg_m']))


def part_c3():
    log = Log('partC3_runs.txt')
    log('Part C3.  The deployment runs of the search\'s best sets (SIM).  Quick: steps of 10 s on the first day and 100 s after it.  Long: the tool\'s full time step, 1 s and 10 s.')
    log('   Every run: each site on its own, the bearing\'s leak following the cable\'s temperature (LEV_COIL_T_REF = 300.0), the cable sized again for the plates, the slip aimed at the least-time calculation\'s best slip, unless the line says otherwise.')
    grid = json.load(open(os.path.join(R.LOGS, 'partC1.json')))
    ten = [(('grid %d' % (i + 1)), q['set'], q['J']['days']) for i, q in enumerate(grid[:10])]
    names = [(k, s, None) for k, s in named_sets().items()]
    allsets = ten + names
    log(); log('   QUICK RUNS')
    quick = R.run_many([R.run_spec(s) for _, s, _ in allsets], True, lambda *_: None)
    least = R.least_many([s for _, s, _ in allsets], True, lambda *_: None)
    for (lab, s, _), J, Lz in zip(allsets, quick, least):
        run_line(log, lab, s, J, Lz.get('days')); log('   %-26s    %s' % ('', sid(s)))
    todo = [(lab, s) for (lab, s, _), J in zip(allsets, quick) if J and J.get('days') and J['days'] < TWO_YEARS]
    log(); log('   LONG RUNS of those that finish within two years')
    long_ = R.run_many([R.run_spec(s) for _, s in todo], False, lambda *_: None)
    for (lab, s), J in zip(todo, long_):
        run_line(log, lab, s, J)
    # beside them, for the named sets: the tool's leak as it is; the sites in step; the tool's own slip rule
    nm = [(lab, s) for lab, s in todo if not lab.startswith('grid')]
    log(); log('   THE SAME NAMED SETS WITH THE TOOL AS IT IS (the bearing\'s leak 10 kW a site at every temperature), long runs')
    for (lab, s), J in zip(nm, R.run_many([R.run_spec(s, cold300=False) for _, s in nm], False, lambda *_: None)):
        run_line(log, lab, s, J)
    log(); log('   THE SAME NAMED SETS WITH ALL SITES IN STEP (a comparison only), long runs')
    for (lab, s), J in zip(nm, R.run_many([R.run_spec(dict(s, sites='step')) for _, s in nm], False, lambda *_: None)):
        run_line(log, lab, s, J)
    log(); log('   THE SAME NAMED SETS WITH THE TOOL\'S OWN SLIP RULE "best" (the slip of most thrust for an ampere, which is not the best slip once the power binds), quick runs')
    for (lab, s), J in zip(nm, R.run_many([R.run_spec(s, rule='best') for _, s in nm], True, lambda *_: None)):
        run_line(log, lab, s, J)
    log(); log('   THE SAME NAMED SETS WITH THE HARDWARE HELD AT 10,686 kg ON EACH METER OF CABLE (the plate\'s size in the motor only), quick runs')
    for (lab, s), J in zip(nm, R.run_many([R.run_spec(s, hw='held') for _, s in nm], True, lambda *_: None)):
        run_line(log, lab, s, J)
    json.dump({lab: s for lab, s in nm}, open(os.path.join(R.LOGS, 'leading_sets.json'), 'w'))


# ------------------------------------------------------------------------------------------------ Part D: what the leading sets cost
def part_d():
    log = Log('partD_costs.txt')
    log('Part D.  What the leading sets cost, beside the book\'s design.  Long runs (SIM) with the bearing\'s leak following the cable\'s temperature, each site on its own, the cable sized again for the plates; costs by FORMULA Y9.')
    rows = [('The book (model 1)', None, R.result(R.run_spec(model=1, rule='optimal', cold300=True), False))]
    for lab, s in lead_sets().items():
        rows.append((lab, s, R.result(R.run_spec(s), False)))
    L_ring = 44473e3
    out = []
    for lab, s, J in rows:
        if not J or not J.get('days'):
            log('   %s: no long run' % lab); continue
        S = full(s) if s is not None else full(dict(BOOK_PLATE, spread=0.0))
        d = R.folder(R.run_spec(s), False) if s is not None else R.folder(R.run_spec(model=1, rule='optimal', cold300=True), False)
        z = np.load(os.path.join(d, 'series.npz')); t = z['data_time']; F = z['data_thrust'] / 2
        n = S['n_lim']; coils = 3 * S['pitch_count']
        tape_lim = J['tape_kg_lim']; plates = 2 * J['M_LIM_PLATE'] * S['per_side']
        q = dict(label=lab, sid='Table 9.1' if s is None else sid(s), days=J['days'], F_day1=float(np.interp(1.0, t, F)), F_day10=float(np.interp(10.0, t, F)), F_max=J['thrust_max_N'], F_max_day=J['thrust_max_day'], F_end=J['final_thrust_N'],
                 tape_lim_kg=tape_lim, tape_lim_km=tape_lim / (S['tape'] / 1000.0 * 8e-5 * 8890.0) / 1000.0, tape_ring_kg_m=J['tape_kg_m'], tape_ring_t=J['tape_kg_m'] * L_ring / 1e3, plates_kg_m=plates, hardware=J['M_HARDWARE'], over=J['M_HARDWARE'] - R.HW_BOOK,
                 cable_struct=J['M_CABLE_STRUCTURAL'], cold_kW=J['q_cryo_cold_max_kW'], comp_MW=J['p_cryo_max_MW'], cold_rad_m=J['radiator_width_max_m'], warm_W_m=n * J['p_eddy_max_kW'] * 1e3 / 500 + 100.55,
                 site_MW=J['site_power_max_MW'], ring_GW=J['site_power_max_MW'] * R.N_SITES / 1e3, volts_kV=J['volts_max_V'] / 1e3, amps=J['current_max_A'], plate_K=J['plate_t_max_K'], wall_K=J['wall_temp_max_K'], heat_kW=J['p_eddy_max_kW'], hyst_kW=J['p_hyst_max_kW'],
                 f_end=J['final_f_supply_Hz'], coils=coils, sheet=S['sheet'], w_plate=S['w_plate'], t_plate=S['t_plate'], pitch=S['pitch'], lim_len=S['lim_len'], turns=S['turns'], v_end=J['final_v_rel_m_s'], E_site=J['E_site_TJ'], slip_end=J['final_slip_pct'])
        out.append(q)
        log(); log('   %s   [%s]' % (lab, q['sid']))
        log('      deployment %.1f days | thrust of a LIM: day 1 %.0f N, day 10 %.0f N, most %.0f N (%.0f kg) on day %.0f, end %.0f N (%.1f kg)' % (q['days'], q['F_day1'], q['F_day10'], q['F_max'], kg(q['F_max']), q['F_max_day'], q['F_end'], kg(q['F_end'])))
        log('      tape: %.0f kg and %.0f km in a LIM, %.2f kg on each meter of ring, %.0f t around the ring | %g coils in a LIM, winding %.2f m wide, %.0f Hz at the end' % (q['tape_lim_kg'], q['tape_lim_km'], q['tape_ring_kg_m'], q['tape_ring_t'], q['coils'], q['sheet'], q['f_end']))
        log('      on each meter of cable: plates %.0f kg, all hardware %.0f kg, which is %+.0f kg against the ruled 10,686; structural cable %.0f kg; end speed past the casing %.0f m/s' % (q['plates_kg_m'], q['hardware'], q['over'], q['cable_struct'], q['v_end']))
        log('      a site: cold load %.1f kW, compressors %.2f MW, cold radiator %.2f m wide over 450 m | warm radiators %.0f W on each meter of ring | most hysteresis %.2f kW a LIM' % (q['cold_kW'], q['comp_MW'], q['cold_rad_m'], q['warm_W_m'], q['hyst_kW']))
        log('      power: %.2f MW a site at most, %.0f GW around the ring (the book: 12 MW, 1,067 GW) | largest voltage %.1f kV, current %.1f A | hottest plate %.0f K, casing wall %.0f K, most heat in a plate %.0f kW' % (q['site_MW'], q['ring_GW'], q['volts_kV'], q['amps'], q['plate_K'], q['wall_K'], q['heat_kW']))
    json.dump(out, open(os.path.join(R.LOGS, 'partD.json'), 'w'), default=float)
    log(); log('   ROOM ON THE CABLE: the cable\'s cross-section in the runs (A_m2 of each summary) as the side of a square: ' + ', '.join('%s %.2f m' % (lab.split()[0], R.result(R.run_spec(s) if s is not None else R.run_spec(model=1, rule='optimal', cold300=True), False)['A_m2'] ** 0.5) for lab, s, J in rows if J and J.get('days')))
