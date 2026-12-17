#!/usr/bin/env python3
"""
Round 55, the parts of the report (called by tools/round55_lim.py; see there).
Book: Orbital Ring Engineering, Volume I: Chapter 9 (a study; nothing is changed).
Run: python tools/round55_lim.py B1 B2 B3 B4 B5 B6 C D
"""
import json
import math
import os

import numpy as np

import round55_lim as r
from round55_lim import GEOS, Lim, Log, WIDTHS, geo, gname, result

SPEEDS = (1.0, 10.0, 100.0, 1000.0, 8847.0)
MU0 = 4e-7 * math.pi


def have(g):
    import lim_field_table as L
    return os.path.exists(L.path_of(r.case_of(g)))


def lim_table(log, rows):
    """rows: (name, geometry).  Best thrust within 5 to 200 m/s of slip with the plate's heat and the slip, then the thrust at 36.7 m/s"""
    log('   %-34s' % 'plate past the casing, m/s' + ''.join('%38g' % v for v in SPEEDS))
    log('   %-34s' % '' + ''.join('%38s' % 'best N    kW slip   A | 36.7: N   kW' for v in SPEEDS))
    x = Lim(geo())
    log('   %-34s' % 'MODEL 1 (any width of plate)' + ''.join('  %7.0f %5.0f %4.0f %4.0f | %6.0f %5.0f' % (x.best1(v)[0], x.best1(v)[0] * x.best1(v)[1] / 1e3, x.best1(v)[1], x.amps(v, x.best1(v)[1]), x.model1(v, 36.7), x.model1(v, 36.7) * .0367) for v in SPEEDS))
    out = {}
    for nm, g in rows:
        if not have(g):
            log('   %-34s no table' % nm); continue
        x = Lim(g); s = '   %-34s' % nm; o = []
        for v in SPEEDS:
            f, h, I, sl = x.best(v); f2, h2, _ = x.at(v, 36.7)
            o.append((v, f, h, sl, I, f2, h2)); s += '  %7.0f %5.0f %4.0f %4.0f | %6.0f %5.0f' % (f, h / 1e3, sl, I, f2, h2 / 1e3)
        out[gname(g)] = o; log(s)
    return out


HEAD = ('Thrust (N) and heat in the plate (kW) of one LIM, 300 m long, 165 turns, gamma titanium aluminide 200 mm thick at 250 K, pole pitch 100 m, each site on its own, with the coil at its limits\n'
        '   (183.1 A or 100 kV).  FORMULA: the tables of thrust model 4.  The best slip is the best of 5 to 200 m/s.')


def part_b1():
    log = Log('partB1_plate_width.txt'); log('Part B1.  The plate\'s width, with the middle turn of the coil 2.0 m wide (the coil\'s outer edge at 2.67 m).  ' + HEAD)
    out = {}
    for s in (0.0, 33.0):
        log(); log('   ENDS OF THE TURNS %s' % ('FLAT' if s == 0 else 'SPREAD OVER 33 m'))
        out[s] = lim_table(log, [('plate %.2f m' % w, geo(w, 'mean', s)) for w in WIDTHS])
    json.dump(out, open(os.path.join(r.LOGS, 'partB1.json'), 'w'))


def part_b2():
    import lim_field_table as L
    log = Log('partB2_outer_edge.txt'); log('Part B2.  The same with the coil\'s OUTER EDGE at 2.0 m (the middle turn 1.33 m wide).  ' + HEAD)
    for s in (0.0, 33.0):
        log(); log('   ENDS OF THE TURNS %s' % ('FLAT' if s == 0 else 'SPREAD OVER 33 m'))
        lim_table(log, [('plate %.2f m' % w, geo(w, 'outer', s)) for w in WIDTHS])
    log(); log('   THE TRAVELING WAVE ACROSS THE PLATE at 104.8 A, in mT, in the middle of the plate\'s thickness (0.3 m from the coil).  The model has %.2f mT everywhere.' % (1e3 * 1.5 * 2 * MU0 * 165 * 104.8 / (math.pi * 2) * math.atan(5)))
    y = np.array([0, 0.2, 0.4, 0.6, 0.8, 1.0, 1.1, 1.2, 1.33, 1.43])
    log('   %-46s' % 'm from the plate\'s middle' + ''.join('%8.2f' % a for a in y))
    for e in ('mean', 'outer'):
        c = r.case_of(geo(1.2, e)); f = L.LimField.__new__(L.LimField); f.case = c; f.k0 = math.pi / 100
        f.a = c['w_mean_turn'] / 2 + ((np.arange(165) + 0.5) / 165 * 2 - 1) * c['sheet'] / 2
        log('   %-46s' % ('the middle turn 2.0 m wide' if e == 'mean' else 'the outer edge 2.0 m wide') + ''.join('%8.2f' % (1e3 * 104.8 * b) for b in f.field_across(y, 0.3)))
    log(); log('   THE COIL\'S VOLTAGE by the winding\'s own inductance (three phases, end turns left out), as a share of the model\'s:')
    for e in ('mean', 'outer'):
        c = r.case_of(geo(1.2, e)); a = c['w_mean_turn'] / 2 + ((np.arange(165) + 0.5) / 165 * 2 - 1) * c['sheet'] / 2; M = 0.0
        for i, ai in enumerate(a):
            d = np.abs(a - ai); d[i] = 0.2235 * 0.0031; M += np.sum(np.log((a + ai) / d))
        log('      %-28s %.2f' % ('middle turn 2.0 m' if e == 'mean' else 'outer edge 2.0 m', MU0 / math.pi * M * 4 / 3 / (MU0 * 165 ** 2)))


def part_b3():
    log = Log('partB3_ends_of_the_turns.txt'); log('Part B3.  The ends of the turns.  ' + HEAD)
    lim_table(log, [('%.2f m, %s, %s' % (w, 'middle turn 2 m' if e == 'mean' else 'outer edge 2 m', 'flat' if s == 0 else 'spread %g m' % s), geo(w, e, s)) for w, e in ((2.2, 'outer'), (2.87, 'mean')) for s in (0.0, 10.0, 20.0, 33.0)])
    log(); log('   TAPE: a turn whose ends stand e farther out on both sides is 4 e longer, and a turn whose ends stand e farther in is 4 e shorter; laid out evenly about the mean the sum is the same, 2 x (100 + width) m a turn on the mean.')


def part_b4():
    import lim_field_table as L
    log = Log('partB4_sites.txt'); log('Part B4.  Each site on its own, and all the sites in step.  ' + HEAD)
    lim_table(log, [('%.2f m, %s, %s, %s' % (w, 'mid 2 m' if e == 'mean' else 'edge 2 m', 'flat' if s == 0 else 'spread', k), geo(w, e, s, k)) for w, e in ((1.2, 'mean'), (2.2, 'outer'), (2.87, 'mean')) for s in (0.0, 33.0) for k in ('own', 'step')])
    log(); log('   CHECK: rows of 20 sites with phases drawn at random, against one LIM alone (which is what the table of a site on its own is).  104.8 A, 8,847 m/s, 200 m/s of slip, ends spread.')
    rng = np.random.default_rng(55)
    for w, e in ((1.2, 'mean'), (2.2, 'outer'), (2.87, 'mean')):
        c = r.case_of(geo(w, e, 33.0)); sh = L.sheets_of(c, dict(ny=2 * math.ceil(12 * w / 1.2), nz=5, y1=0.015, z1=0.0))
        one = np.array(L.LimField(c, sh).site(r.V_END, 200.0, 0.948)) * 104.8 ** 2
        a = np.array([L.LimField(c, sh, phases=rng.uniform(0, 2 * math.pi, 20)).site(r.V_END, 200.0, 0.948) for _ in range(40)]) * 104.8 ** 2
        log('      plate %.2f m: 40 rows %.0f +- %.0f N, %.0f +- %.0f kW; one LIM alone %.0f N, %.0f kW; one row of 20 differs from the next by %.0f N a LIM (one standard deviation)'
            % (w, a[:, 0].mean(), a[:, 0].std(ddof=1) / 40 ** .5, a[:, 1].mean() / 1e3, a[:, 1].std(ddof=1) / 40 ** .5 / 1e3, one[0], one[1] / 1e3, a[:, 0].std(ddof=1)))

    log(); log('   IN STEP, BUT NOT EXACTLY: the same rows with every site off its place in the one wave by a random amount (one standard deviation given).  Thrust of a LIM, N, the mean of 12 rows of 20.')
    log('      %-14s' % '' + ''.join('%12s' % q for q in ('in step', '0.1 rad', '0.3 rad', '1 rad', 'any phase')))
    for w, e in ((2.2, 'outer'), (2.87, 'mean')):
        c = r.case_of(geo(w, e, 33.0, 'step')); sh = L.sheets_of(c, dict(ny=2 * math.ceil(12 * w / 1.2), nz=5, y1=0.015, z1=0.0)); base = -math.pi / 100 * 500.0 * np.arange(20); row = []
        for sd in (0.0, 0.1, 0.3, 1.0, None):
            row.append(np.mean([L.LimField(c, sh, phases=rng.uniform(0, 2 * math.pi, 20) if sd is None else base + sd * rng.normal(0, 1, 20)).site(r.V_END, 200.0, 0.948)[0] for _ in range(1 if sd == 0 else 12)]) * 104.8 ** 2)
        log('      plate %.2f m ' % w + ''.join('%12.0f' % q for q in row))


def part_b5():
    log = Log('partB5_thickness.txt'); log('Part B5.  The plate\'s thickness, ends spread over 33 m.  ' + HEAD.replace(' 200 mm thick', ''))
    lim_table(log, [('%.2f m, %s, %g mm' % (w, 'mid 2 m' if e == 'mean' else 'edge 2 m', 1000 * d), geo(w, e, 33.0, 'own', d)) for w, e in ((2.2, 'outer'), (2.87, 'mean')) for d in (0.1, 0.2, 0.3)])


def line(log, nm, J, extra=''):
    if J is None:
        log('   %-40s not run' % nm)
    elif J['days'] is None:
        log('   %-40s %s' % (nm, J['why']))
    else:
        log('   %-40s %8.1f d | thrust end %5.0f N, most %5.0f N on day %4.0f | %5.1f A, %5.1f kV at the end | heat in a plate %4.0f kW | plate %3.0f K, wall %3.0f K | cold %4.1f kW, %4.2f MW, %4.2f m | site %5.2f MW | plates %5.0f, hardware %6.0f kg/m%s'
            % (nm, J['days'], J['final_thrust_N'], J['thrust_max_N'], J['thrust_max_day'], J['final_current_A'], J['final_volts_V'] / 1e3, J['p_eddy_max_kW'], J['plate_t_max_K'], J['wall_temp_max_K'], J['q_cryo_cold_max_kW'],
               J['p_cryo_max_MW'], J['radiator_width_max_m'], J['site_power_max_MW'], 2 * J['M_LIM_PLATE'], J['M_HARDWARE'], extra))


def part_runs():
    for q in (True, False):
        names = [n for n in r.RUNS if result(n, q) is not None]
        if names:
            log = Log('partC_%s_runs.txt' % ('quick' if q else 'full')); log('Part C.  The deployment runs (SIM), %s.' % ('--quick: steps of 10 s on the first day, 100 s to five years, 500 s after that' if q else 'the tool\'s full time step'))
            for n in names:
                line(log, n, result(n, q))


def plate_temp(heat, phys, cfg):
    """the plate's temperature (K) for the heat in one plate (W), by the tool's two-node model"""
    return phys.calc_two_node_thermal(heat, cfg.LIMS_PER_SITE, cfg.LIM_SITES, cfg.CABLE_EMISSIVITY, cfg.CABLE_RADIATING_AREA_PER_M, cfg.CASING_WALL_EMISSIVITY,
                                      cfg.WARM_RADIATOR_AREA_PER_M, cfg.WARM_RADIATOR_EMISSIVITY, cfg.Q_ABSORBED_PER_M)[0]


def least_time(g, heat_limit=True, slip_max=200.0, cryo=2.5e6):
    """The shortest deployment that any controller could get (FORMULA X9): at each speed the slip and the current that give the most thrust inside
    183.1 A, 100 kV, 12 MW a site and 500 K in the plate.  How fast the speed grows for each newton is read from model 1's run."""
    import csv
    import lim_config as cfg, lim_physics as phys
    rows = list(csv.DictReader(open(os.path.join(r.folder('model1', True), 'rising_radius_daily.csv'))))
    day, vr, F = (np.array([float(q[k]) for q in rows]) for k in ('day', 'v_rel_m_s', 'lim_thrust_total_MN'))
    dv = np.gradient(vr, day * 86400.0); ok = (F > 0) & (vr > 50) & (np.arange(len(vr)) < len(vr) - 3); K, vk = dv[ok] / (F[ok] * 1e6), vr[ok]
    x = Lim(g); vg = np.geomspace(1.0, 8840.0, 70); best = []
    for v in vg:
        b = (-1e9, 0, 0, 0)
        for s in np.geomspace(5.0, slip_max, 24):
            T = 400.0
            for _ in range(6):
                f, h = phys.field_plate(v, s, T, x.p); I2 = x.amps(v, s) ** 2
                if heat_limit:
                    I2 = min(I2, 508e3 / h)
                p = (2 * I2 * (f * v + h) / cfg.LIM_EFF + cryo) / cfg.INV_EFF
                if p > 12e6:
                    I2 *= (12e6 * cfg.INV_EFF - cryo) / (p * cfg.INV_EFF - cryo)
                T = plate_temp(I2 * h, phys, cfg) if heat_limit else 250.0
            if f * I2 > b[0]:
                b = (f * I2, s, h * I2, I2 ** 0.5)
        best.append(b)
    F = np.array([b[0] for b in best])
    if F.min() <= 0:
        return None, vg, best
    return float(np.trapezoid(1.0 / (np.interp(vg, vk, K) * F * r.N_LIM), vg) / 86400.0), vg, best


def part_b6():
    log = Log('partB6_least_time.txt')
    log('Part B6.  The plate that the coils need.  The shortest deployment any controller could get inside 183.1 A, 100 kV, 12 MW a site, 500 K and 5 to 200 m/s of slip (FORMULA X9), beside the quick runs (SIM).')
    out = {}
    for n, g in GEOS.items():
        if not have(g):
            continue
        t, vg, best = least_time(g); J = result(n, True); out[n] = t
        t2 = least_time(g, heat_limit=False)[0]
        log('   %-26s plates %5.0f kg/m, hardware %6.0f | least time %s d; without the plate\'s limit on heat %s d | quick run %s | thrust at 100, 1,000, 3,000, 8,840 m/s %s N at slips %s' % (
            n, r.plates_mass(g['W_PLATE'], g['T_PLATE']), r.hardware(g['W_PLATE'], g['T_PLATE']), '%6.0f' % t if t else ' never', '%6.0f' % t2 if t2 else ' never',
            'not run' if J is None else ('%.0f d' % J['days'] if J['days'] else J['why'][:42]),
            ', '.join('%.0f' % np.interp(v, vg, [b[0] for b in best]) for v in (100, 1000, 3000, 8840)), ', '.join('%.0f' % np.interp(v, vg, [b[1] for b in best]) for v in (100, 1000, 3000, 8840))))
    json.dump(out, open(os.path.join(r.LOGS, 'partB6.json'), 'w'))


def part_d():
    import lim_field_table as L
    from round49_plate import Coil
    log = Log('partD_for_the_book.txt'); v, I, T, vs = 8847.0, 104.7, 262.0, 36.7
    import lim_config as cfg, lim_physics as phys
    cfg.configure(**r.DESIGN); p = cfg.get_physics_params()
    B = phys.calc_b_field_at_plate(I, 165, 2.0, 0.2); rho = phys.calc_resistivity(T, p['rho_293K'], p['alpha'], p['material']); w = 2 * math.pi * vs / 200
    E = 4 / math.pi * vs * B * 2; R = rho * 100 / (0.2 * 2); X = w * phys.calc_loop_inductance(100.0, 2.0); Ie = E / math.hypot(R, X); P = 3 * Ie ** 2 * R
    log('Part D1.  MODEL 1 at the end of the deployment: 8,847 m/s, %.1f A, plate %.0f K, slip %.1f m/s (FORMULA, lim_physics.calc_thrust_model1)' % (I, T, vs))
    log('   field %.2f mT; voltage around the loop %.3f V; resistance %.4g ohm; reactance %.4g ohm; current in the plate %.0f A; heat of three loops %.2f kW; thrust %.0f N (the function: %.0f N)' % (
        1e3 * B, E, R, X, Ie, P / 1e3, P / vs, phys.calc_thrust_model1(vs / 200, (v + vs) / 200, I, T, p)))
    log(); log('MODEL 4 at the same speed, current and temperature (FORMULA).  Its plate dies in tau, a LIM passes in 300 m / 8,847 m/s = %.1f ms.' % (3e5 / v))
    out = {}
    for wp, e in ((1.2, 'mean'), (2.2, 'outer'), (2.87, 'mean')):
        c = r.case_of(geo(wp, e, 33.0)); sh = L.sheets_of(c); k0 = math.pi / 100; s = rho / p['rho_293K']
        tau, V = sh.modes(k0); a = c['w_mean_turn'] / 2 + (np.arange(12) + 0.5 - 6) / 6 * c['sheet'] / 2
        cn = (V.T @ Coil.flux(sh, k0, a, 0.2).mean(axis=1)) * 165 * 1.5 * 4 / math.pi * I
        share = cn ** 2 / np.sum(cn ** 2); t1 = float(np.sort(tau)[-1] / s); i1 = int(np.argmax(cn ** 2))
        log('   plate %.2f m, %s: slowest time %.1f ms (halved every %.1f ms); the current that counts most: %.1f ms, %.0f%% of the answer' % (wp, 'middle turn 2 m' if e == 'mean' else 'outer edge 2 m', 1e3 * t1, 693 * t1, 1e3 * tau[i1] / s, 100 * share[i1]))
        Q = 300 / v / (tau[i1] / s)
        for sl in (36.7, 200.0):
            om = k0 * sl; end = 300 * 0.5 * np.sum(cn ** 2 / s * om ** 2 / (1 + (om * tau / s) ** 2)) / sl
            log('      slip %5.1f m/s: an endless LIM would give %6.0f N for 300 m (the ceiling); share of the currents built up under one LIM %.2f (FORMULA X6)' % (sl, end, 1 - (1 - math.exp(-Q)) / Q))
            for si in ('own', 'step'):
                x = Lim(geo(wp, e, 33.0, si), T); f, h, _ = x.at(v, sl, I)
                log('         sites %-4s: net thrust %5.0f N (%.1f kg); heat in the plate %4.0f kW, where thrust x slip would be %3.0f kW; %2.0f%% of the power that crosses the gap becomes thrust' % (si, f, f / 9.80665, h / 1e3, f * sl / 1e3, 100 * f * v / (f * v + h)))
    log(); log('Part D2.  THRUST AGAINST SLIP, N, the coil at its limits, plate at 250 K, ends spread over 33 m')
    sl = (5, 10, 20, 36.7, 60, 100, 150, 200)
    for nm, gs in (('plate 2.87 m, middle turn 2 m', dict(w=2.87, edge='mean')), ('plate 2.2 m, outer edge 2 m', dict(w=2.2, edge='outer'))):
        log('   ' + nm); log('      %-34s' % 'slip, m/s' + ''.join('%9g' % q for q in sl))
        for vv in (100.0, 1000.0, 8847.0):
            x = Lim(geo(spread=33.0, **gs)); y = Lim(geo(spread=33.0, sites='step', **gs))
            log('      %-34s' % ('%g m/s: model 1' % vv) + ''.join('%9.0f' % x.model1(vv, q) for q in sl))
            log('      %-34s' % '        model 4, each on its own' + ''.join('%9.0f' % x.at(vv, q)[0] for q in sl))
            log('      %-34s' % '        model 4, in step' + ''.join('%9.0f' % y.at(vv, q)[0] for q in sl))


def part_pairs():
    """the long runs beside the quick runs of the same cases"""
    log = Log('partC_long_beside_quick.txt'); log('Part C4.  Each long run beside the quick run of the same case (SIM).  Heat, temperatures, cold load, compressors, radiator: the tool\'s maxima after the first day.')
    for n in r.RUNS:
        if result(n, False) is None:
            continue
        for q in (True, False):
            J = result(n, q)
            if not J or not J['days']:
                continue
            S = np.load(os.path.join(r.folder(n, q), 'series.npz')); k = len(S['data_current']); t = S['data_time'][-k:]; F = S['data_thrust'] / 2
            log('   %-30s %-5s %7.1f d | thrust on day 1 %5.0f N, day 10 %5.0f, most %5.0f (day %3.0f), end %4.0f | most %5.1f A, %5.1f kV | heat %4.0f kW | plate %3.0f, wall %3.0f K | cold %5.1f kW, %4.2f MW, %5.2f m | warm radiator %5.0f W/m | site %5.2f MW | tape %.1f, hardware %.0f kg/m'
                % (n, 'quick' if q else 'long', J['days'], np.interp(1, t, F), np.interp(10, t, F), F.max(), t[int(np.argmax(F))], J['final_thrust_N'], S['data_current'].max(), S['data_voltage'].max() / 1e3, J['p_eddy_max_kW'], J['plate_t_max_K'], J['wall_temp_max_K'],
                   J['q_cryo_cold_max_kW'], J['p_cryo_max_MW'], J['radiator_width_max_m'], 2 * J['p_eddy_max_kW'] * 1e3 / 500 + 100.55, J['site_power_max_MW'], J['tape_kg_m'], J['M_HARDWARE']))
