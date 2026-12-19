#!/usr/bin/env python3
"""
Round 58: puts the tables and the figures of the result files into the report's text (runs/round58_logs/report_template.md), so that none is copied by hand.
Book: Orbital Ring Engineering, Volume I: Chapter 9 (a study; nothing is changed).
Run: python tools/round58_report_tables.py; python tools/round58_report_build.py      writes docs/round58_ring_lim_short_coil_model1_and_power_2026-12.md
A long run's figure is taken where there is one, a quick run's where there is not; the text then says "quick runs".
"""
import json
import os
import re
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
LOGS = os.path.join(ROOT, 'runs', 'round58_logs')
tabs = open(os.path.join(LOGS, 'report_tables.md'), encoding='utf-8').read()
tpl = open(os.path.join(LOGS, 'report_template.md'), encoding='utf-8').read()


def J(name):
    for suf in ('', '_quick'):
        p = os.path.join(LOGS, name + suf + '.json')
        if os.path.exists(p):
            return json.load(open(p)), ('long runs' if not suf else 'quick runs')
    raise SystemExit('no result file ' + name)


def section(head, nth=0):
    """the nth table under the first header that starts with `head` (long runs before quick runs)"""
    for kind in (' (long runs)', ' (quick runs)', ''):
        i = tabs.find('## ' + head + kind)
        if i >= 0:
            body = tabs[i:].split('\n## ')[0]
            t = re.findall(r'((?:^\|.*\n)+)', body, flags=re.M)
            return t[nth].rstrip('\n')
    raise SystemExit('no table ' + head)


def cols(table, keep):
    """some columns of a markdown table"""
    out = []
    for ln in table.split('\n'):
        c = ln.strip().strip('|').split('|')
        out.append('| ' + ' | '.join(c[k].strip() for k in keep) + ' |')
    return '\n'.join(out)


b6c = json.load(open(os.path.join(LOGS, 'partB6_long_check.json')))
b3, k3 = J('partB3'); b4, k4 = J('partB4'); b5, k5 = J('partB5'); b6, k6 = J('partB6'); c2, kc = J('partC2'); a6, ka = J('partA6')
run = lambda d, k: d[k]['run']
cost = lambda S, p, c: run(b3, '%s|%g|%s' % (S, p, c))['days'] - run(b3, '%s|%g|free' % (S, p))['days']
d0 = lambda x: '%.0f' % x
d58 = sorted((run(b5, 'A|58|3')['days'], run(b5, 'B|58|3')['days']))
extra = [n for n, k in (('Long runs of Part B3 (the held thrust)', k3), ('Long runs of Part B4 (four LIMs)', k4), ('Long runs of Part B5 (the warm radiators)', k5), ('Long runs of model 1 against the power at 8, 20, 36, 48 and 58 MW (Part B6; the long runs at 12, 16 and 24 MW agree with the quick ones within 0.1 days)', k6), ('Long runs of Part C2', kc), ('A long run of model 1 with the rule "best"', ka)) if k != 'long runs']
val = {
    'A1_DAYS': section('A1. Model 1: days, quick and long'),
    'A1_LONG': section('A1. Model 1 in full (long runs', 0),
    'A1_LONG_TOOL': section('A1. Model 1 in full (long runs', 1),
    'A2': cols(section('A2. Models 2 and 3'), (0, 1, 2, 3, 4, 5, 6, 7, 8)),
    'A3': cols(section('A3. The pole pitch'), (0, 1, 2, 3, 4, 5, 6, 7, 10)),
    'B1_B': section('B1. Set B against the power'), 'B1_A': section('B1. Set A against the power'),
    'B3_B': section('B3. Set B with the thrust held'), 'B3_A': section('B3. Set A with the thrust held'),
    'B4': section('B4. Four LIMs at a site'),
    'B5_B': section('B5. Set B, the warm radiators'), 'B5_A': section('B5. Set A, the warm radiators'),
    'B6': section('B6. The book\'s design by model 1 against the power'),
    'C1': section('C1. The copper\'s loss'), 'C2': section('C2. The cold and the days with the copper\'s loss'),
    'D58_3': '%.0f to %.0f' % tuple(d58), 'B5_B58': d0(run(b5, 'B|58|3')['days']), 'B5_A58': d0(run(b5, 'A|58|3')['days']),
    'B4_24_4': d0(run(b4, 'B|24|4')['days']), 'B4_24_2': d0(run(b4, 'B|24|2')['days']),
    'H12_B': d0(cost('B', 12, '1230')), 'H12_A': d0(cost('A', 12, '1230')), 'H12_B2': d0(cost('B', 12, '2460')), 'H12_A2': d0(cost('A', 12, '2460')),
    'H24_B': d0(cost('B', 24, '1230')), 'H24_A': d0(cost('A', 24, '1230')), 'D12_B_H': d0(run(b3, 'B|12|1230')['days']),
    'C2_B': '%.1f' % run(c2, 'B|unshielded')['days'], 'C2_A': '%.1f' % run(c2, 'A|unshielded')['days'],
    'C2_B4': d0(run(c2, 'B|unshielded x 4')['days'] - run(c2, 'B|not counted (round 56)')['days']), 'C2_B10': d0(run(c2, 'B|unshielded x 10')['days'] - run(c2, 'B|not counted (round 56)')['days']),
    'A6_B': '%.1f' % a6['Set B, rule "best"']['days'], 'A6_BOOK': '%.1f' % a6['The book\'s design, rule "best"']['days'],
    'A6_T10': d0(a6['Set B, rule "best"']['T_after10']), 'A6_F': '{:,.0f} N ({:,.0f} kg)'.format(a6['Set B, rule "best"']['F_first'], a6['Set B, rule "best"']['F_first'] / 9.80665), 'RUNKIND_A6': ka,
    'B6C_16': '%.1f' % b6c['tool|16']['days'], 'B6C_24': '%.1f' % b6c['tool|24']['days'],
    'RUNKIND_B5': k5.capitalize(), 'RUNKIND_B3': k3.capitalize(), 'RUNKIND_B4': k4.capitalize(), 'RUNKIND_B6': k6, 'RUNKIND_C2': kc.capitalize(),
    'NOTRUN_EXTRA': ('; '.join(extra) + '. The quick runs are given.') if extra else 'Nothing else that the brief asked for',
}
out = tpl
for k, v in val.items():
    out = out.replace('<<%s>>' % k, v)
left = re.findall(r'<<[A-Z0-9_]+>>', out)
if left:
    raise SystemExit('not filled: ' + ', '.join(sorted(set(left))))
p = os.path.join(ROOT, 'docs', 'round58_ring_lim_short_coil_model1_and_power_2026-12.md')
open(p, 'w', encoding='utf-8').write(out)
print('written', p, len(out.split('\n')), 'lines;', {k: v for k, v in val.items() if len(v) < 40})
