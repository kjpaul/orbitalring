#!/usr/bin/env python3
"""
Round 56: the tables of Part B and of the grid as markdown, from the parts' own files (runs/round56_logs/partB*.json, partC1.json, partD.json).
Book: Orbital Ring Engineering, Volume I: Chapter 9 (a study; nothing is changed).
Run: python tools/round56_report_tables.py            writes runs/round56_logs/report_tables.json (name -> markdown), which the report was put together from
"""
import json
import os

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
LOGS = os.path.join(ROOT, 'runs', 'round56_logs')


def n(x, d=0):
    return ('{:,.%df}' % d).format(x)


def days(J):
    if J.get('error'):
        return 'Does not fit'
    if J['days'] is None:
        return 'Never (stuck at %s m/s)' % n(J['stuck'])
    return n(J['days'])


def table_b(k, short=None):
    st = json.load(open(os.path.join(LOGS, 'partB%d.json' % k)))
    out = ['| Value | 1 m/s | 100 m/s | 1,000 m/s | 8,847 m/s | Least time, days | Quick run, days | Tape in a LIM | Plates, all hardware, kg/m | Cold load, compressors | Site power |', '|---|---|---|---|---|---|---|---|---|---|---|']
    for q in st:
        J = q['J']; lab = (short or {}).get(q['label'], q['label'])
        if J.get('error'):
            out.append('| %s | | | | | Does not fit | | | | | |' % lab); continue
        cells = ['%s N, %s kW' % (n(f), n(h / 1e3)) for f, h, vs, I in J['lim']]
        qk = q.get('quick'); qt = '' if not qk else (n(qk['days']) if qk.get('days') else 'No end')
        out.append('| %s | %s | %s | %s | %s kg | %s, %s | %s kW, %s MW | %s MW |' % (lab, ' | '.join(cells), days(J), qt, n(J['tape_lim_kg']), n(J['plates_kg_m']), n(J['hardware_kg_m']), n(J['q_cold_max'] / 1e3), n(J['cryo_max'] / 1e6, 1), n(J['P_max'] / 1e6, 1)))
    return '\n'.join(out)


if __name__ == '__main__':
    T = {'B%d' % k: table_b(k) for k in range(1, 13)}
    json.dump(T, open(os.path.join(LOGS, 'report_tables.json'), 'w'), indent=1)
    for k, v in T.items():
        print(k); print(v); print()


def _runs():
    """partC3_runs.txt's blocks: heading -> {label: days}"""
    import re
    out = {}; head = None
    for ln in open(os.path.join(LOGS, 'partC3_runs.txt'), encoding='utf-8'):
        t = ln.strip()
        for key, h in (('LONG RUNS', 'long'), ('TOOL AS IT IS', 'tool'), ('ALL SITES IN STEP', 'step'), ('OWN SLIP RULE', 'best'), ('HARDWARE HELD', 'held'), ('QUICK RUNS', 'quick')):
            if t.startswith(key) or ('THE SAME NAMED SETS' in t and key in t):
                head = h
        m = re.match(r'^   (\S.*?)\s+([\d.]+) d', ln)
        if m and head:
            out.setdefault(head, {})[m.group(1).strip()] = float(m.group(2))
    return out


SETS = (('A pitch only', 'A. Round 55\'s leading case, pitch 12.5 m'), ('B Table 9.1, pitch only', 'B. Table 9.1, pitch 12.5 m'), ('C pitch 12.5, LIM 500', 'C. As A, LIM 500 m'), ('D grid best', 'D. The grid\'s best'),
        ('E tier 1 best', 'E. Tier 1\'s best'), ('F tier 2 best', 'F. Tier 2\'s best (3.0 m² of radiator)'), ('G tier 3 best', 'G. Tier 3\'s best (50 MW)'))


def table_c5():
    r = _runs()
    out = ['| Set | On its own, days | The tool\'s leak as it is | In step | The tool\'s own slip rule (quick) | Hardware held at 10,686 kg (quick) |', '|---|---|---|---|---|---|']
    for k, lab in SETS:
        g = lambda h: n(r[h][k], 1) if k in r.get(h, {}) else ''
        out.append('| %s | **%s** | %s | %s | %s | %s |' % (lab, g('long'), g('tool'), g('step'), g('best'), g('held')))
    return '\n'.join(out)


def table_d():
    D = json.load(open(os.path.join(LOGS, 'partD.json')))
    cols = [D[0]] + [next(q for q in D if q['label'] == k) for k, _ in SETS if any(q['label'] == k for q in D)]
    names = ['The book, by model 1'] + [k.split()[0] for k, _ in SETS if any(q['label'] == k for q in D)]
    rows = [('Pole pitch, LIM length', lambda q: '%g m, %g m' % (q['pitch'], q['lim_len'])), ('Turns; plate', lambda q: '%d; %.1f m by %g mm' % (q['turns'], q['w_plate'], 1000 * q['t_plate'])),
            ('**Deployment, days**', lambda q: '**%s**' % n(q['days'], 1)), ('Thrust of a LIM on day 1', lambda q: '%s N' % n(q['F_day1'])), ('On day 10', lambda q: '%s N' % n(q['F_day10'])),
            ('Most', lambda q: '%s N (%s kg), day %s' % (n(q['F_max']), n(q['F_max'] / 9.80665), n(q['F_max_day']))), ('At the end', lambda q: '%s N (%s kg)' % (n(q['F_end']), n(q['F_end'] / 9.80665))),
            ('Tape in a LIM', lambda q: '%s kg, %s km' % (n(q['tape_lim_kg']), n(q['tape_lim_km']))), ('Tape on each meter of ring', lambda q: '%s kg' % n(q['tape_ring_kg_m'], 1)), ('Tape around the ring', lambda q: '%s t' % n(round(q['tape_ring_t'], -3))),
            ('Coils in a LIM; frequency at the end', lambda q: '%s; %s Hz' % (n(q['coils']), n(q['f_end']))),
            ('Plates on each meter of cable', lambda q: '%s kg' % n(q['plates_kg_m'])), ('All hardware, counted', lambda q: '%s kg' % n(q['hardware'])), ('Against the ruled 10,686 kg', lambda q: '%+d kg' % round(q['over'])),
            ('Structural cable on each meter', lambda q: '%s kg' % n(q['cable_struct'])),
            ('Cold load of a site', lambda q: '%s kW' % n(q['cold_kW'], 1)), ('Compressors', lambda q: '%s MW' % n(q['comp_MW'], 2)), ('Cold radiator\'s width', lambda q: '%s m' % n(q['cold_rad_m'], 1)), ('Warm radiators, on each meter of ring', lambda q: '%s W' % n(q['warm_W_m'])),
            ('Most hysteresis in a LIM', lambda q: '%s kW' % n(q['hyst_kW'], 1)),
            ('Site power, most', lambda q: '%s MW' % n(q['site_MW'], 1)), ('The ring\'s total', lambda q: '%s GW' % n(q['ring_GW'])), ('Largest voltage', lambda q: '%s kV' % n(q['volts_kV'], 1)), ('Largest current', lambda q: '%s A' % n(q['amps'])),
            ('Most heat in a plate', lambda q: '%s kW' % n(q['heat_kW'])), ('Hottest plate, casing wall', lambda q: '%s K, %s K' % (n(q['plate_K']), n(q['wall_K'])))]
    out = ['| | ' + ' | '.join(names) + ' |', '|---|' + '---|' * len(names)]
    for lab, f in rows:
        out.append('| %s | ' % lab + ' | '.join(f(q) for q in cols) + ' |')
    return '\n'.join(out)


def table_e():
    E = json.load(open(os.path.join(LOGS, 'partE.json')))
    out = ['| Set | End of the deployment: slip, current, plate | Finer cut: thrust, heat, the largest change at five speeds | Random phases, 24 rows of 20 sites | One LIM alone (the tables) | One row to the next | In step | Slip of most thrust at 10 m/s: model 1, model 4 | Plate\'s main time (halving time) |', '|---|---|---|---|---|---|---|---|---|']
    for k, lab in SETS:
        if k not in E or 'fine' not in E[k]:
            continue
        q = E[k]; r = q.get('rand')
        out.append('| %s | %s m/s, %s A, %s K | %.1f%%, %.1f%% | %s | %s | %s | %s | %s m/s, %s m/s | %s ms (%s ms) |' % (
            lab.split('.')[0], n(q['end']['vs']), n(q['end']['I'], 1), n(q['end']['T']), max(abs(x['dF']) for x in q['fine']), max(abs(x['dH']) for x in q['fine']),
            '%s ± %s N' % (n(r['mean']), n(r['err'])) if r else '', '%s N' % n(r['alone']) if r else '', '%s N' % n(r['sd']) if r else '', '%s N' % n(r['step']) if r else '', n(q['slip1']), n(q['slip4']), n(1e3 * q['tau']), n(693 * q['tau'])))
    return '\n'.join(out)


def fill():
    T = json.load(open(os.path.join(LOGS, 'report_tables.json')))
    T.update(C5=table_c5(), D=table_d(), E=table_e())
    s = open(os.path.join(LOGS, 'report_template.md'), encoding='utf-8').read()
    for k, v in T.items():
        s = s.replace('{{%s}}' % k, v)
    if '{{' in s:
        raise SystemExit('a table is missing')
    open(os.path.join(ROOT, 'docs', 'round56_ring_lim_what_makes_model4_work_2026-12.md'), 'w', encoding='utf-8').write(s)


if __name__ == '__main__':
    import sys
    if 'FILL' in sys.argv:
        fill()
