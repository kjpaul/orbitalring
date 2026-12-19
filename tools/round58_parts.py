#!/usr/bin/env python3
"""
Round 58, the parts of the report (called by tools/round58_lim.py; see there).
Book: Orbital Ring Engineering, Volume I: Chapter 9 (a study; nothing is changed).
Run: python tools/round58_lim.py A AL B1 B3 B4 B5 B6 C
"""
import json
import math
import os

import numpy as np

import round56_lim as R
import round58_lim as Q
from round58_lim import Log, spec, row, kg, binds_txt, SET_A, SET_B, BOOK_PLATE, F_BOOK

PITCHES = (100.0, 50.0, 25.0, 20.0, 12.5, 10.0, 6.25, 5.0)
LEAK = ((True, 'leak follows the cable'), (False, 'the tool as it is'))


def line(q):
    """one run as a line of a log"""
    if q is None:
        return 'not run'
    if not q.get('days'):
        return 'no end: ' + q.get('why', '?')[:120]
    return ('%7.1f d | LIM thrust: first day %6.0f N, most %6.0f N (%4.0f kg) on day %5.1f, end %5.0f N (%4.1f kg) | most %5.1f A, %5.1f kV; end %5.1f A, %5.1f kV | plate %3.0f K, wall %3.0f K | cold %5.1f kW, compressors %5.2f MW, cold radiator %5.2f m | '
            'heat in a plate most %4.0f kW | %5.1f Hz at the end, slip %5.1f m/s | site %5.2f MW | at its limits: %s' % (
                q['days'], q['F_first'], q['F_max'], kg(q['F_max']), q['F_max_day'], q['F_end'], kg(q['F_end']), q['I_max'], q['V_max'] / 1e3, q['I_end'], q['V_end'] / 1e3, q['T_max'], q['wall_max'], q['q_cold_max'] / 1e3,
                q['cryo_max'] / 1e6, q['rad_max'], q['heat_max'] / 1e3, q['f_end'], q['slip_end'], q['P_max'] / 1e6, binds_txt(q)))


def when(q):
    """the tool's own count of the days at each limit"""
    if not q or not q.get('days'):
        return ''
    f = lambda x: 'none' if x is None else '%.1f' % x
    return 'days at the voltage limit %s (from day %s), at the tape\'s current %s (last on day %s), at the site\'s power %s (day %s to %s)' % (f(q['d_volt']), f(q['volt_day']), f(q['d_tape']), f(q['tape_last']), f(q['d_power']), f(q['power_first']), f(q['power_last']))


# ------------------------------------------------------------------------------------------------ Part A: the short coil by model 1
A_SETS = (('The book\'s design (Table 9.1, pitch 100 m)', None), ('B: Table 9.1, pitch 12.5 m', SET_B), ('A: plate 2.2 m, coil\'s outer edge 2 m, pitch 12.5 m', SET_A))


def _a_specs(model):
    out = []
    for lab, s in A_SETS:
        for cold, ctxt in LEAK:
            ss = s if (s is not None or model == 1) else dict(BOOK_PLATE)        # models 2 and 3 have no run of the book's design in round 56: Table 9.1 as a set
            out.append((lab, ctxt, spec(ss, model=model, cold300=cold)))
    return out


def part_a():
    log = Log('partA_model1_short_coil.txt')
    log('Part A.  The short coil by model 1 (SIM).  Quick runs: steps of 10 s on the first day and 100 s after it.  The long runs are in partA_long.txt.')
    log('   The book: 368.0 days and 401 N for a LIM at the end, by model 1.  Sets B and A are round 56\'s; each site on its own.')
    log()
    log('   CHECK: Table 9.1 put in as a set (through lim_config.configure, as sets A and B are) must give what the book\'s design gives with nothing put in.')
    chk = [spec(None, model=1, cold300=False), spec(dict(BOOK_PLATE), model=1, cold300=False)]
    Q.run_many(chk, True)
    for lab, r in zip(('the book\'s design, nothing put in', 'Table 9.1 as a set'), chk):
        log('      %-36s %s' % (lab, line(row(r, True))))
    store = {}
    for model in (1, 2, 3):
        sp = _a_specs(model)
        Q.run_many([r for _, _, r in sp], True)
        log(); log('   MODEL %d, quick runs' % model)
        for lab, ctxt, r in sp:
            q = row(r, True); store['m%d|%s|%s' % (model, lab, ctxt)] = q
            log('      %-52s %-24s %s' % (lab, ctxt, line(q)))
            if q and q.get('days'):
                log('      %-52s %-24s    %s' % ('', '', when(q)))
    json.dump(store, open(os.path.join(Q.LOGS, 'partA_quick.json'), 'w'), default=float, indent=1)
    part_a3()


def part_al():
    log = Log('partA_long.txt')
    log('Part A, long runs (SIM): the tool\'s full time step, 1 s on the first day and 10 s after it.  Model 1.')
    sp = _a_specs(1)
    Q.run_many([r for _, _, r in sp], False)
    store = {}
    for lab, ctxt, r in sp:
        q = row(r, False); store['m1|%s|%s' % (lab, ctxt)] = q
        log('      %-52s %-24s %s' % (lab, ctxt, line(q)))
        if q and q.get('days'):
            log('      %-52s %-24s    %s' % ('', '', when(q)))
    json.dump(store, open(os.path.join(Q.LOGS, 'partA_long.json'), 'w'), default=float, indent=1)


def part_a3():
    log = Log('partA3_pole_pitch.txt')
    log('Part A3.  The pole pitch with the rest as Table 9.1 (plate 1.2 m by 200 mm, the coil\'s 2 m as its middle turn, 165 turns, LIM 300 m in 500 m, 12 MW, 100 kV, 70 K, slip 5 to 200 m/s, each site on its own).')
    log('   Model 1: quick runs (SIM).  Model 4: the least time any controller could get (FORMULA, round 56\'s Y1) and a quick run (SIM), the coils\' ends spread over a third of the pole pitch.')
    sets = [dict(BOOK_PLATE, pitch=p) for p in PITCHES]
    Q.make_tables(sets, log)
    m1 = [spec(s, model=1, cold300=c) for s in sets for c in (True, False)]
    Q.run_many(m1, True)
    lt = Q.least_many([(s, True, None, 0.0) for s in sets])
    m4 = [spec(s, model=4) for s, J in zip(sets, lt) if J.get('days') and J['days'] < 3000]
    Q.run_many(m4, True)
    store = []
    log('   %7s %6s %8s | %-52s | %-40s | %-38s' % ('pitch m', 'coils', 'Hz, end', 'MODEL 1: days (leak follows the cable; tool as it is)', 'MODEL 4: least time; quick run, days', 'model 1: what binds; most A, kV; end N'))
    for p, s, J in zip(PITCHES, sets, lt):
        a, b = row(spec(s, model=1, cold300=True), True), row(spec(s, model=1, cold300=False), True)
        c = row(spec(s, model=4), True) if (J.get('days') and J['days'] < 3000) else None
        t4 = ('%.0f' % J['days']) if J.get('days') else ('never (no thrust at %.0f m/s)' % J['stuck'] if J.get('stuck') else 'never')
        c4 = 'not run' if c is None else ('%.1f' % c['days'] if c.get('days') else 'no end')
        f1 = lambda q: ('%.1f' % q['days']) if q and q.get('days') else 'no end'
        log('   %7g %6g %8.0f | %-25s %-26s | %-18s %-21s | %s; %.1f A, %.1f kV; %.0f N' % (p, 3 * 300 / p, 9047.0 / (2 * p), f1(a), f1(b), t4, c4, binds_txt(a) if a.get('days') else '', a.get('I_max', 0), a.get('V_max', 0) / 1e3, a.get('F_end', 0)))
        store.append(dict(pitch=p, m1_cold300=a, m1_tool=b, m4_least=J if not J.get('path') else {k: v for k, v in J.items() if k != 'path'}, m4_quick=c))
    log()
    log('   MODEL 1, each pitch in full (leak follows the cable):')
    for q in store:
        log('      %5g m  %s' % (q['pitch'], line(q['m1_cold300'])))
        log('               %s' % when(q['m1_cold300']))
    log(); log('   MODEL 4, each pitch in full (quick runs):')
    for q in store:
        log('      %5g m  %s' % (q['pitch'], line(q['m4_quick'])))
    json.dump(store, open(os.path.join(Q.LOGS, 'partA3.json'), 'w'), default=float, indent=1)
    part_a4()


def part_a4():
    """what model 1 does with the pole pitch, as numbers: thrust for an ampere against the slip, the slip of most thrust, the voltage"""
    import lim_config as cfg, lim_physics as phys
    log = Log('partA4_model1_and_pitch.txt')
    log('Part A4.  What the three older models do with the pole pitch (FORMULA: lim_physics.calc_thrust_model1, 2 and 3 as they are, called here; nothing changed).')
    log('   Table 9.1\'s coil and plate, 100 A in the coils, the plate at 300 K.  Thrust of ONE LIM of 300 m in newtons.')
    sl = (2, 5, 10, 20, 37, 60, 100, 150, 200)
    for model in (1, 2, 3):
        log(); log('   MODEL %d: thrust at 100 A against the slip (m/s), the plate passing at 1,000 m/s' % model)
        log('      %-10s' % 'pitch' + ''.join('%9g' % q for q in sl) + '   slip of most thrust | thrust there | supply frequency at the end (9,047 m/s of wave)')
        for p in PITCHES:
            cfg.configure(**R.overrides(R.full(dict(BOOK_PLATE, pitch=p)))); prm = cfg.get_physics_params()
            F = [phys.calc_thrust(q / (2 * p), (1000.0 + q) / (2 * p), 100.0, 300.0, prm, model) for q in sl]
            g = np.geomspace(1.0, 200.0, 400); Fg = [phys.calc_thrust(q / (2 * p), (1000.0 + q) / (2 * p), 100.0, 300.0, prm, model) for q in g]; k = int(np.argmax(Fg))
            log('      %-10s' % ('%g m' % p) + ''.join('%9.0f' % q for q in F) + '   %6.1f m/s | %8.0f N | %6.1f Hz' % (g[k], Fg[k], 9047.0 / (2 * p)))
    log(); log('   THE VOLTAGE of a coil by the tool (calc_coil_voltage: 2 pi f mu0 N^2 I tau, with f = wave speed / (2 tau), so the pitch drops out): at 9,047 m/s of wave and 183.1 A it is %.0f kV at every pitch; 100 kV is %.1f A.' % (
        2 * math.pi * 9047.0 / 2 * R.MU0 * 165 ** 2 * 183.1 / 1e3, 100e3 / (2 * math.pi * 9047.0 / 2 * R.MU0 * 165 ** 2)))
    log('   MODEL 1\'s plate circuit for each pole (Section 9.3): resistance R = rho tau / (d w), inductance L = mu0 tau / pi x ln(tau / w); the slip of most thrust is where 2 pi f_slip L = R.')
    for p in PITCHES:
        rho = 75e-8 * (1 + 0.0012 * 7); Rr = rho * p / (0.2 * 2.0); L = R.MU0 * p / math.pi * math.log(p / 2.0)
        log('      %5g m: R %.3e ohm, L %.3e H, ln(tau/w) %.3f, R = X at %.1f m/s of slip; poles under the 300 m LIM: %g' % (p, Rr, L, math.log(p / 2.0), Rr / (2 * math.pi * abs(L)) * 2 * p, 300 / p))
    cfg.configure(**R.overrides(R.full(dict(BOOK_PLATE))))


# ------------------------------------------------------------------------------------------------ Part B: how much power
POWERS = (8e6, 12e6, 16e6, 20e6, 24e6, 36e6, 48e6, 58e6)
QUICK = bool(os.environ.get('R58_QUICK'))
PANEL = lambda p: p / (500.0 * 291.0)          # m of panel for each meter of ring: Chapter 8's 291 W/m2 around the clock and 500 m between sites (83 m for 12 MW, 400 m for 58 MW)
SETS = (('B', SET_B), ('A', SET_A))


def _suffix():
    return '_quick' if QUICK else ''


def _run(specs):
    Q.run_many(specs, QUICK)
    return [row(r, QUICK) for r in specs]


def _least(jobs):
    out = Q.least_many(jobs)
    return [{k: v for k, v in J.items() if k != 'path'} for J in out], out


def _lt(J):
    if not J.get('days'):
        return 'never'
    return '%.1f' % J['days']


def _share(J):
    b = J.get('bind_share') or {}
    return ', '.join('%s %.0f%%' % (k, 100 * v) for k, v in sorted(b.items(), key=lambda q: -q[1]) if v >= 0.005)


HEAD_B = ('   Each run: SIM, %s, thrust model 4, each site on its own, the bearing\'s leak following the cable\'s temperature (LEV_COIL_T_REF = 300.0), the slip aimed at the least-time calculation\'s best slip (as round 56).\n'
          '   LEAST is the least time any controller could get inside all the limits (FORMULA, round 56\'s Y1) and the share of that time under each limit.\n'
          '   "at its limits" is the share of the run\'s time at each limit (a moment can be at two).  "first day" is the most thrust in the first 24 hours; the tool\'s own "most" counts from the second day.')


def part_b1():
    log = Log('partB1_power%s.txt' % _suffix())
    log('Part B1.  Sets B and A by model 4 at 8 to 58 MW a site.')
    log(HEAD_B % ('quick runs (10 s and 100 s steps)' if QUICK else 'long runs (the tool\'s full time step, 1 s and 10 s)'))
    store = {}
    for name, s in SETS:
        sets = [dict(s, power=p) for p in POWERS]
        lt, _ = _least([(q, True, None, 0.0) for q in sets])
        rows = _run([spec(q) for q in sets])
        log(); log('   SET %s' % name)
        prev = None
        for p, J, q in zip(POWERS, lt, rows):
            log('      %2.0f MW, panel %3.0f m | LEAST %6s d (%s) | %s' % (p / 1e6, PANEL(p), _lt(J), _share(J), line(q)))
            if q and q.get('days'):
                log('              warm radiators carry %4.0f W on each meter of ring; hysteresis most %4.1f kW a LIM; %s%s' % (q['warm_W_m'], q['hyst_max'] / 1e3, when(q),
                                                                                                                '' if prev is None else '; %.1f days saved for each MW from %.0f MW' % ((prev[1] - q['days']) / ((p - prev[0]) / 1e6), prev[0] / 1e6)))
                prev = (p, q['days'])
            store['%s|%g' % (name, p / 1e6)] = dict(power=p, panel=PANEL(p), least=J, run=q)
    json.dump(store, open(os.path.join(Q.LOGS, 'partB1%s.json' % _suffix()), 'w'), default=float, indent=1)


def part_b2():
    """where the power stops binding, on the least-time path: what binds at each speed for each power"""
    log = Log('partB2_what_binds.txt')
    log('Part B2.  Where the power stops being what binds, and what binds after it (FORMULA: the least-time path, round 56\'s Y1; the leak following the cable).')
    log('   At each speed past the casing: the thrust of a LIM, the current, the slip, the plate, the site\'s draw, and the limit that stops the current from rising.')
    store = {}
    for name, s in SETS:
        for p in POWERS + (80e6, 100e6, 150e6, 1e9):
            t, m = Q.least(dict(s, power=p))
            log(); log('   SET %s, %g MW: least time %s days; share of the time under each limit: %s' % (name, p / 1e6, '%.1f' % t if t else 'never', ', '.join('%s %.0f%%' % (k, 100 * v) for k, v in sorted(m.bind_share.items(), key=lambda q: -q[1]))))
            rows = []
            for v in (1.0, 10.0, 100.0, 300.0, 1000.0, 2000.0, 3000.0, 5000.0, 7000.0, m.v_end):
                st = m.best(v)
                rows.append(dict(v=v, **{k: st[k] for k in ('F', 'I', 'vs', 'T', 'P', 'volts', 'heat', 'binds', 'slip_at', 'q_cold', 'cryo')}))
                log('      %6.0f m/s: %6.0f N (%5.0f kg) | %5.1f A of %.1f | slip %5.1f m/s%s | %5.1f kV | plate %3.0f K, %4.0f kW | site %6.2f MW | binds: %s' % (
                    v, st['F'], kg(st['F']), st['I'], m.i_tape, st['vs'], ' (top)' if st['slip_at'] == 'top' else '', st['volts'] / 1e3, st['T'], st['heat'] / 1e3, st['P'] / 1e6, st['binds']))
            store['%s|%g' % (name, p / 1e6)] = dict(days=t, share=m.bind_share, rows=rows, P_max=max(q['P'] for q in m.st))
    json.dump(store, open(os.path.join(Q.LOGS, 'partB2.json'), 'w'), default=float, indent=1)


def part_b3():
    log = Log('partB3_held_thrust%s.txt' % _suffix())
    log('Part B3.  The first days: the thrust of a LIM held to the book\'s largest (1,230 N), to twice and to four times that.')
    log(HEAD_B % ('quick runs' if QUICK else 'long runs'))
    log('   The tool has no setting for a held thrust.  It is put in from outside (tools/round58_lim.py, simulate): the coil carries the controller\'s current or the current of the held thrust, whichever is less.')
    store = {}
    for name, s in SETS:
        jobs = [(p, c) for p in POWERS for c in (None, F_BOOK, 2 * F_BOOK, 4 * F_BOOK)]
        lt, _ = _least([(dict(s, power=p), True, c, 0.0) for p, c in jobs])
        rows = _run([spec(dict(s, power=p), cap=c) for p, c in jobs])
        log(); log('   SET %s' % name)
        free = {}
        for (p, c), J, q in zip(jobs, lt, rows):
            if c is None:
                free[p] = q
            cost = '' if (c is None or not q or not q.get('days') or not free[p] or not free[p].get('days')) else ' | costs %5.1f days (%4.1f%%); held for %5.1f days' % (q['days'] - free[p]['days'], 100 * (q['days'] / free[p]['days'] - 1), q['days_held'])
            log('      %2.0f MW, %-14s | LEAST %6s d | %s%s' % (p / 1e6, 'not held' if c is None else 'held to %.0f N' % c, _lt(J), line(q), cost))
            store['%s|%g|%s' % (name, p / 1e6, 'free' if c is None else '%.0f' % c)] = dict(power=p, cap=c, least=J, run=q)
    json.dump(store, open(os.path.join(Q.LOGS, 'partB3%s.json' % _suffix()), 'w'), default=float, indent=1)


def part_b4():
    log = Log('partB4_four_lims%s.txt' % _suffix())
    log('Part B4.  Four LIMs at a site (two plates on each side of the cable), beside two LIMs at the same site power.')
    log(HEAD_B % ('quick runs' if QUICK else 'long runs'))
    log('   Four LIMs: twice the plates on the cable (the cable is sized again for them), twice the coils and their cold; the site\'s power is shared by four.')
    store = {}
    for name, s in SETS:
        jobs = [(p, n) for p in (12e6, 24e6, 48e6) for n in (1, 2)]
        sets = [dict(s, power=p, per_side=n) for p, n in jobs]
        lt, _ = _least([(q, True, None, 0.0) for q in sets])
        rows = _run([spec(q) for q in sets])
        log(); log('   SET %s' % name)
        for (p, n), J, q in zip(jobs, lt, rows):
            log('      %2.0f MW a site, %d LIMs (%4.1f MW for each LIM) | LEAST %6s d (%s) | %s' % (p / 1e6, 2 * n, p / 2e6 / n, _lt(J), _share(J), line(q)))
            if q and q.get('days'):
                log('              hardware on each meter of cable %.0f kg; thrust of the site at the end %.0f N' % (q['hardware'], 2 * n * q['F_end']))
            store['%s|%g|%d' % (name, p / 1e6, 2 * n)] = dict(power=p, lims=2 * n, least=J, run=q)
    json.dump(store, open(os.path.join(Q.LOGS, 'partB4%s.json' % _suffix()), 'w'), default=float, indent=1)


def part_b5():
    log = Log('partB5_warm_radiators%s.txt' % _suffix())
    log('Part B5.  The warm radiators outside the casing: 0.75 m2 on each meter of ring (the tool\'s), 1.5 and 3.0 m2.')
    log(HEAD_B % ('quick runs' if QUICK else 'long runs'))
    store = {}
    for name, s in SETS:
        jobs = [(p, a) for p in POWERS for a in (0.75, 1.5, 3.0)]
        sets = [dict(s, power=p, a_rad=a) for p, a in jobs]
        lt, full = _least([(q, True, None, 0.0) for q in sets])
        runs = [(p, a) for (p, a), J in zip(jobs, lt) if p >= 16e6 or a == 0.75]         # the runs: every power at 0.75 m2 (Part B1's), and 16 MW and more at 1.5 and 3.0 m2
        rr = dict(zip(runs, _run([spec(dict(s, power=p, a_rad=a)) for p, a in runs])))
        log(); log('   SET %s.  T MOST is the hottest plate on the least-time path; "500 K for" is the share of the least time with the plate at its limit.' % name)
        for (p, a), J in zip(jobs, lt):
            q = rr.get((p, a))
            hot = (J.get('bind_share') or {}).get('heat', 0.0) + (J.get('bind_share') or {}).get('heat+power', 0.0)
            log('      %2.0f MW, %4.2f m2 | LEAST %6s d, T MOST %3.0f K, 500 K for %3.0f%% (%s) | %s' % (p / 1e6, a, _lt(J), J.get('T_max', 0), 100 * hot, _share(J), line(q) if q is not None else 'no run (below 16 MW the plates stay under 500 K)'))
            store['%s|%g|%g' % (name, p / 1e6, a)] = dict(power=p, a_rad=a, least=J, run=q)
    json.dump(store, open(os.path.join(Q.LOGS, 'partB5%s.json' % _suffix()), 'w'), default=float, indent=1)


def part_b6():
    log = Log('partB6_model1_power%s.txt' % _suffix())
    log('Part B6.  The book\'s design by model 1 against the power (SIM, %s).  Section 9.8 has 536 days at 8 MW, 368 at 12 MW, 339 at 16 MW and 337 at 20 or 24 MW, with the tool as it is.' % ('quick runs' if QUICK else 'long runs'))
    store = {}
    for cold, ctxt in ((False, 'the tool as it is (the book\'s basis)'), (True, 'leak follows the cable')):
        ps = POWERS
        sp = [spec(None if p == 12e6 else dict(BOOK_PLATE, power=p), model=1, cold300=cold) for p in ps]
        rows = _run(sp)
        log(); log('   %s' % ctxt)
        prev = None
        for p, q in zip(ps, rows):
            log('      %2.0f MW, panel %3.0f m | %s' % (p / 1e6, PANEL(p), line(q)))
            if q and q.get('days'):
                log('              %s%s' % (when(q), '' if prev is None else '; %.1f days saved for each MW from %.0f MW' % ((prev[1] - q['days']) / ((p - prev[0]) / 1e6), prev[0] / 1e6)))
                prev = (p, q['days'])
            store['%s|%g' % ('tool' if not cold else 'cold300', p / 1e6)] = dict(power=p, run=q)
    # sets B and A by model 1 against the power, for the verdict
    for name, s in SETS[:1]:
        sp = [spec(dict(s, power=p), model=1, cold300=True) for p in POWERS]
        rows = _run(sp)
        log(); log('   SET %s by model 1, leak follows the cable (model 1 does not see the plate\'s width, so set A is the same within a day)' % name)
        for p, q in zip(POWERS, rows):
            log('      %2.0f MW | %s' % (p / 1e6, line(q)))
            store['%s_m1|%g' % (name, p / 1e6)] = dict(power=p, run=q)
    json.dump(store, open(os.path.join(Q.LOGS, 'partB6%s.json' % _suffix()), 'w'), default=float, indent=1)


def part_b2x():
    """the floor: the least time megawatt by megawatt from 16 to 34 MW, and with more warm radiator"""
    log = Log('partB2x_floor.txt')
    log('Part B2, the floor.  The least time (FORMULA, round 56\'s Y1; the leak following the cable) megawatt by megawatt, the most the site draws on that path, and the share of the time with the plate at 500 K.')
    store = {}
    for name, s in SETS:
        for a in (0.75, 1.5, 3.0):
            ps = [p * 1e6 for p in (16, 18, 20, 22, 24, 25, 26, 27, 28, 29, 30, 32, 34, 40, 48, 58, 70, 85, 100, 150)]
            lt = Q.least_many([(dict(s, power=p, a_rad=a), True, None, 0.0) for p in ps])
            log(); log('   SET %s, warm radiators %.2f m2 on each meter of ring' % (name, a))
            for p, J in zip(ps, lt):
                hot = (J.get('bind_share') or {}).get('heat', 0.0) + (J.get('bind_share') or {}).get('heat+power', 0.0)
                log('      %5.0f MW: %6.1f days | the site draws %6.2f MW at the most | plate at 500 K for %3.0f%% of the time, hottest %3.0f K | tape for %2.0f%% | most %5.1f A, %5.1f kV | end %4.0f N' % (
                    p / 1e6, J['days'], J['P_max'] / 1e6, 100 * hot, J['T_max'], 100 * (J.get('bind_share') or {}).get('tape', 0.0), J['I_max'], J['volts_max'] / 1e3, J['F_end']))
                store['%s|%g|%g' % (name, a, p / 1e6)] = {k: v for k, v in J.items() if k != 'path'}
    json.dump(store, open(os.path.join(Q.LOGS, 'partB2x.json'), 'w'), default=float, indent=1)


def part_a6():
    """model 1 with the short coil and the tool's rule "best": the slip goes to the plate's best slip within hours, in place of the book's rule that starts at 200 m/s and comes down over weeks"""
    log = Log('partA6_model1_start%s.txt' % _suffix())
    log('Part A6.  Model 1 with the tool\'s slip rule "best" (ORBITAL_RING_SLIP_RULE=best: the slip goes to the slip of most thrust at all times, within hours) beside the book\'s rule "optimal" (the slip starts at 200 m/s and comes down as a limit comes near).  SIM, %s runs, the leak following the cable.' % ('quick' if QUICK else 'long'))
    items = [('The book\'s design, rule "optimal" (the book)', spec(None, model=1)), ('The book\'s design, rule "best"', spec(dict(BOOK_PLATE), model=1, rule='best')),
             ('Set B, rule "optimal"', spec(SET_B, model=1)), ('Set B, rule "best"', spec(SET_B, model=1, rule='best'))]
    rows = _run([r for _, r in items]); store = {}
    for (lab, r), q in zip(items, rows):
        log('      %-44s %s' % (lab, line(q)))
        if q and q.get('days'):
            log('      %-44s    plate after day 10 at most %.0f K, on average %.0f K, at the end %.0f K; cold load at the end %.1f kW; %s' % ('', q['T_after10'], q['T_mean'], q['T_end'], q['q_cold_end'] / 1e3, when(q)))
        store[lab] = q
    json.dump(store, open(os.path.join(Q.LOGS, 'partA6%s.json' % _suffix()), 'w'), default=float, indent=1)


def part_b6c():
    """the check against the book as long runs: the book's design by model 1 at 16 and 24 MW"""
    log = Log('partB6_long_check.txt')
    log('Part B6, the check as long runs (SIM, the tool\'s full time step): the book\'s design by model 1 at 16 and 24 MW.  Section 9.8 has 339 and 337 days.')
    store = {}
    for cold, ctxt in ((False, 'the tool as it is (the book\'s basis)'), (True, 'leak follows the cable')):
        sp = [spec(dict(BOOK_PLATE, power=p), model=1, cold300=cold) for p in (16e6, 24e6)]
        Q.run_many(sp, False)
        for p, r in zip((16e6, 24e6), sp):
            q = row(r, False)
            log('      %-38s %2.0f MW | %s' % (ctxt, p / 1e6, line(q)))
            log('      %-38s          %s' % ('', when(q)))
            store['%s|%g' % ('tool' if not cold else 'cold300', p / 1e6)] = q
    json.dump(store, open(os.path.join(Q.LOGS, 'partB6_long_check.json'), 'w'), default=float, indent=1)
