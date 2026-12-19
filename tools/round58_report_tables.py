#!/usr/bin/env python3
"""
Round 58: the report's tables as markdown, from the parts' result files (so that no figure is copied by hand).
Book: Orbital Ring Engineering, Volume I: Chapter 9 (a study; nothing is changed).
Run: python tools/round58_report_tables.py      writes runs/round58_logs/report_tables.md
"""
import json
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
LOGS = os.path.join(ROOT, 'runs', 'round58_logs')
G0 = 9.80665
out = []


def J(name):
    p = os.path.join(LOGS, name)
    return json.load(open(p)) if os.path.exists(p) else None


def n0(x):
    return '{:,.0f}'.format(x)


def N(f):
    return '%s N (%s kg)' % (n0(f), n0(f / G0))


def d1(q):
    return '%.1f' % q['days'] if q and q.get('days') else ('not run' if q is None else 'no end')


def share(sh, names=(('power', 'power'), ('heat', 'plate\'s 500 K'), ('heat+power', 'power and 500 K'), ('tape', 'tape'), ('volts', 'voltage'), ('held', 'held thrust'))):
    s = [(n, sh.get(k, 0.0)) for k, n in names if sh.get(k, 0.0) >= 0.005]
    return ', '.join('%s %.0f%%' % (n, 100 * v) for n, v in s) or 'none'


def run_share(q):
    return share(q['share'], (('power', 'power'), ('volts', 'voltage'), ('tape', 'tape'), ('heat', 'plate\'s 500 K'), ('held', 'held thrust')))


def P(s=''):
    out.append(s)


def table(head, rows):
    P('| ' + ' | '.join(head) + ' |'); P('|' + '---|' * len(head))
    for r in rows:
        P('| ' + ' | '.join(str(x) for x in r) + ' |')
    P()


# ---------------------------------------------------------------- Part A
aq, al = J('partA_quick.json'), J('partA_long.json')
SETL = ('The book\'s design (Table 9.1, pitch 100 m)', 'B: Table 9.1, pitch 12.5 m', 'A: plate 2.2 m, coil\'s outer edge 2 m, pitch 12.5 m')
SHORT = ('The book\'s design, 100 m', 'Set B, 12.5 m', 'Set A, 12.5 m')
LK = ('leak follows the cable', 'the tool as it is')
if aq:
    P('## A1. Model 1: days, quick and long'); P()
    rows = []
    for lab, sh in zip(SETL, SHORT):
        r = [sh]
        for lk in LK:
            r.append(d1(aq.get('m1|%s|%s' % (lab, lk)))); r.append(d1((al or {}).get('m1|%s|%s' % (lab, lk))))
        rows.append(r)
    table(['Set', 'Leak follows the cable: quick', 'long', 'The tool as it is: quick', 'long'], rows)
    for src, nm in ((al, 'long'), (aq, 'quick')):
        if not src:
            continue
        P('## A1. Model 1 in full (%s runs, leak follows the cable; then the tool as it is)' % nm); P()
        for lk in LK:
            cols = [src.get('m1|%s|%s' % (lab, lk)) for lab in SETL]
            if not all(c and c.get('days') for c in cols):
                continue
            P('*%s*' % lk); P()
            f = lambda fn: [fn(c) for c in cols]
            table([''] + list(SHORT), [
                ['Deployment'] + f(lambda c: '%.1f days' % c['days']),
                ['Most thrust of a LIM'] + f(lambda c: '%s on day %.0f' % (N(c['F_max']), c['F_max_after1_day'] if c['F_max_after1'] >= 0.999 * c['F_max'] else c['F_max_day'])),
                ['Thrust at the end'] + f(lambda c: N(c['F_end'])),
                ['Most current, at the end'] + f(lambda c: '%.0f A, %.0f A' % (c['I_max'], c['I_end'])),
                ['Most voltage'] + f(lambda c: '%.0f kV' % (c['V_max'] / 1e3)),
                ['Days at the tape\'s current'] + f(lambda c: '%.0f' % (c['d_tape'] or 0)),
                ['Days at the site\'s power'] + f(lambda c: '%.0f (day %.0f to %.0f)' % (c['d_power'] or 0, c['power_first'] or 0, c['power_last'] or 0)),
                ['Days at the voltage limit'] + f(lambda c: ('%.0f (from day %.0f)' % (c['d_volt'], c['volt_day'])) if c['d_volt'] else '0'),
                ['Hottest plate, casing wall'] + f(lambda c: '%.0f K, %.0f K' % (c['T_max'], c['wall_max'])),
                ['Most heat in a plate'] + f(lambda c: '%.0f kW' % (c['heat_max'] / 1e3)),
                ['Cold load, compressors, most'] + f(lambda c: '%.1f kW, %.2f MW' % (c['q_cold_max'] / 1e3, c['cryo_max'] / 1e6)),
                ['Cold radiator\'s width'] + f(lambda c: '%.1f m' % c['rad_max']),
                ['Most hysteresis in a LIM'] + f(lambda c: '%.1f kW' % (c['hyst_max'] / 1e3)),
                ['Frequency at the end, slip'] + f(lambda c: '%.0f Hz, %.1f m/s' % (c['f_end'], c['slip_end'])),
            ])
    P('## A2. Models 2 and 3 (quick runs)'); P()
    rows = []
    for m in (2, 3):
        for lab, sh in zip(SETL, SHORT):
            for lk in LK:
                c = aq.get('m%d|%s|%s' % (m, lab, lk))
                if c and c.get('days'):
                    rows.append(['Model %d' % m, sh, lk, '%.1f' % c['days'], N(c['F_first']), N(c['F_end']), '%.0f A, %.0f kV' % (c['I_max'], c['V_max'] / 1e3), '%.0f K' % c['T_max'], '%.1f kW, %.2f MW' % (c['q_cold_max'] / 1e3, c['cryo_max'] / 1e6), run_share(c)])
    table(['Model', 'Set', 'Leak', 'Days', 'Most thrust, first day', 'End', 'Most current, voltage', 'Hottest plate', 'Cold load, compressors', 'Share of the time at each limit'], rows)

a3 = J('partA3.json')
if a3:
    P('## A3. The pole pitch'); P()
    rows = []
    for q in a3:
        a, b, c, L4 = q['m1_cold300'], q['m1_tool'], q['m4_quick'], q['m4_least']
        rows.append(['%g m' % q['pitch'], '%g' % (900 / q['pitch']), '%.0f Hz' % (9047 / 2 / q['pitch']), d1(a), d1(b), '%.0f' % L4['days'] if L4.get('days') else 'never', d1(c),
                     '%.0f A, %.0f kV' % (a['I_max'], a['V_max'] / 1e3), '%.0f K' % a['T_max'], N(a['F_max']), ('%.0f A, %.0f kV' % (c['I_max'], c['V_max'] / 1e3)) if c and c.get('days') else '', ('%.0f K' % c['T_max']) if c and c.get('days') else ''])
    table(['Pole pitch', 'Coils in a LIM', 'Frequency at the end', 'Model 1, quick run', 'Model 1, the tool as it is', 'Model 4, least time', 'Model 4, quick run', 'Model 1: most current, voltage', 'Model 1: hottest plate', 'Model 1: most thrust', 'Model 4: most current, voltage', 'Model 4: hottest plate'], rows)

# ---------------------------------------------------------------- Part B
for suf, nm in (('', 'long runs'), ('_quick', 'quick runs')):
    b1 = J('partB1%s.json' % suf)
    if b1:
        for S in ('B', 'A'):
            P('## B1. Set %s against the power (%s)' % (S, nm)); P()
            rows = []; prev = None
            for k, q in b1.items():
                if not k.startswith(S + '|'):
                    continue
                c, L = q['run'], q['least']
                if not c or not c.get('days'):
                    rows.append(['%g MW' % (q['power'] / 1e6), '%.0f m' % q['panel'], d1(c)]); continue
                sv = '' if prev is None else '%.1f' % ((prev[1] - c['days']) / ((q['power'] - prev[0]) / 1e6))
                prev = (q['power'], c['days'])
                rows.append(['%g MW' % (q['power'] / 1e6), '%.0f m' % q['panel'], '%.1f' % c['days'], sv, '%.1f MW' % (c['P_max'] / 1e6), N(c['F_first']), N(c['F_day1']), N(c['F_end']), '%.0f A, %.0f kV' % (c['I_max'], c['V_max'] / 1e3),
                             '%.0f K, %.0f K' % (c['T_max'], c['wall_max']), '%.0f kW, %.1f MW, %.1f m' % (c['q_cold_max'] / 1e3, c['cryo_max'] / 1e6, c['rad_max']), '%s W' % n0(c['warm_W_m']), '%.0f' % L['days'], share(L.get('bind_share', {}))])
            table(['Site power', 'Panel width', 'Days', 'Days saved for each MW', 'Most the site draws', 'Most thrust in the first day', 'Thrust after one day', 'Thrust at the end', 'Most current, voltage', 'Hottest plate, wall', 'Cold load, compressors, cold radiator', 'Warm radiators, each meter of ring', 'Least time, days', 'Share of the least time under each limit'], rows)
    b3 = J('partB3%s.json' % suf)
    b3q = J('partB3_quick.json')
    if b3:
        for S in ('B', 'A'):
            P('## B3. Set %s with the thrust held (%s)' % (S, nm)); P()
            rows = []
            pw = sorted({q['power'] for k, q in b3.items() if k.startswith(S + '|')})
            for p in pw:
                g = lambda c: b3.get('%s|%g|%s' % (S, p / 1e6, c), {}).get('run')
                fr = g('free'); r = ['%g MW' % (p / 1e6), d1(fr), N(fr['F_first']) if fr and fr.get('days') else '']
                for c in ('1230', '2460', '4920'):
                    q = g(c)
                    if q and q.get('days') and fr and fr.get('days'):
                        r.append('%s (+%.1f), held %.0f days' % (d1(q), q['days'] - fr['days'], q['days_held']))
                    else:                                  # the long run was stopped by the tool's own check: the quick run and the least time stand in
                        qq = (b3q or {}).get('%s|%g|%s' % (S, p / 1e6, c), {}); L = b3.get('%s|%g|%s' % (S, p / 1e6, c), {}).get('least', {})
                        r.append('stopped; quick run %s, least time %.0f' % (d1(qq.get('run')), L.get('days', float('nan'))))
                rows.append(r)
            table(['Site power', 'Not held: days', 'Not held: most thrust in the first day', 'Held to 1,230 N (125 kg): days (cost), time held', 'Held to 2,460 N (251 kg)', 'Held to 4,920 N (502 kg)'], rows)
    b4 = J('partB4%s.json' % suf)
    if b4:
        P('## B4. Four LIMs at a site (%s)' % nm); P()
        rows = []
        for k, q in b4.items():
            c, L = q['run'], q['least']
            S = k.split('|')[0]
            if c and c.get('days'):
                rows.append([S, '%g MW' % (q['power'] / 1e6), q['lims'], '%.1f' % c['days'], '%.0f' % L['days'], N(c['F_first']), N(c['F_end']), '%.0f A, %.0f kV' % (c['I_max'], c['V_max'] / 1e3), '%.0f K, %.0f K' % (c['T_max'], c['wall_max']),
                             '%.0f kW, %.1f MW' % (c['q_cold_max'] / 1e3, c['cryo_max'] / 1e6), '%.1f MW' % (c['P_max'] / 1e6), '%s kg' % n0(c['hardware']), share(L.get('bind_share', {}))])
            else:
                rows.append([S, '%g MW' % (q['power'] / 1e6), q['lims'], d1(c), ('%.0f' % L['days'] if L.get('days') else 'never')])
        table(['Set', 'Site power', 'LIMs', 'Days', 'Least time', 'Most thrust of a LIM, first day', 'Thrust of a LIM at the end', 'Most current, voltage', 'Hottest plate, wall', 'Cold load, compressors', 'Most the site draws', 'Hardware on each meter of cable', 'Share of the least time under each limit'], rows)
    b5 = J('partB5%s.json' % suf)
    if b5:
        for S in ('B', 'A'):
            P('## B5. Set %s, the warm radiators (%s)' % (S, nm)); P()
            rows = []
            pw = sorted({q['power'] for k, q in b5.items() if k.startswith(S + '|')})
            for p in pw:
                r = ['%g MW' % (p / 1e6)]
                for a in (0.75, 1.5, 3.0):
                    q = b5['%s|%g|%g' % (S, p / 1e6, a)]; L = q['least']; c = q['run']
                    hot = L.get('bind_share', {}).get('heat', 0) + L.get('bind_share', {}).get('heat+power', 0)
                    r.append(('%s days (least time %.0f); at 500 K for %.0f%%' % (d1(c), L['days'], 100 * hot)) if c is not None else ('least time %.0f; at 500 K for %.0f%%' % (L['days'], 100 * hot)))
                rows.append(r)
            table(['Site power', '0.75 m² (the book\'s)', '1.5 m²', '3.0 m²'], rows)
    b6 = J('partB6%s.json' % suf)
    if b6:
        P('## B6. The book\'s design by model 1 against the power (%s)' % nm); P()
        rows = []
        pw = sorted({q['power'] for q in b6.values()})
        for p in pw:
            a, b, c = (b6.get('%s|%g' % (k, p / 1e6), {}).get('run') for k in ('tool', 'cold300', 'B_m1'))
            rows.append(['%g MW' % (p / 1e6), d1(a), ('%.0f' % a['volt_day']) if a and a.get('volt_day') else 'never', '%.1f MW' % (a['P_max'] / 1e6) if a and a.get('days') else '', d1(b), d1(c), ('%.1f MW' % (c['P_max'] / 1e6)) if c and c.get('days') else '',
                         ('%.0f K' % c['T_max']) if c and c.get('days') else '', run_share(c) if c and c.get('days') else ''])
        table(['Site power', 'The book\'s design, the tool as it is: days', '100 kV from day', 'Most the site draws', 'The book\'s design, leak follows the cable', 'Set B by model 1: days', 'Most the site draws', 'Hottest plate', 'Share of the time at each limit'], rows)

# ---------------------------------------------------------------- Part C
c1 = J('partC1.json')
if c1:
    P('## C1. The copper\'s loss'); P()
    rows = []
    for lab, q in c1.items():
        e, m = q['end'], q['most']
        rows.append([lab, '%.0f A, %.0f Hz' % (e['I'], e['f']), '%s W' % n0(e['hyst_lim']), '%s W' % n0(e['unshielded_lim']), '%.1f W' % e['shielded_lim'], '%.3f W' % e['along_lim'],
                     '%.2f kW' % (q['n_lim'] * e['unshielded_lim'] / 1e3), '%.1f kW' % (q['q_cold_end'] / 1e3), '%s W on day %.0f' % (n0(m['unshielded_lim']), m['day']), '%s W' % n0(q['most_hyst']['hyst_lim'])])
    table(['Coil', 'At the end', 'Hysteresis in a LIM (the tool)', 'Eddy, no shielding', 'Eddy, with shielding', 'Eddy, field along the face', 'A site, eddy with no shielding', 'A site\'s cold load at the end', 'Most eddy, no shielding', 'Most hysteresis'], rows)
for suf, nm in (('', 'long runs'), ('_quick', 'quick runs')):
    c2 = J('partC2%s.json' % suf)
    if c2:
        P('## C2. The cold and the days with the copper\'s loss (%s)' % nm); P()
        rows = []
        for k, q in c2.items():
            c, L = q['run'], q['least']
            rows.append(k.split('|') + ['%.1f' % c['days'], '%.1f' % L['days'], '%.2f kW' % (L['cu_end'] / 1e3), '%.1f kW, %.1f kW' % (c['q_cold_max'] / 1e3, c['q_cold_end'] / 1e3), '%.2f MW, %.2f MW' % (c['cryo_max'] / 1e6, c['cryo_end'] / 1e6), '%.1f m' % c['rad_max'], N(c['F_end'])])
        table(['Set', 'Copper\'s loss', 'Days', 'Least time', 'Copper\'s loss in a LIM at the end', 'Cold load: most, at the end', 'Compressors: most, at the end', 'Cold radiator', 'Thrust at the end'], rows)

open(os.path.join(LOGS, 'report_tables.md'), 'w', encoding='utf-8').write('\n'.join(out) + '\n')
print('\n'.join(out))
