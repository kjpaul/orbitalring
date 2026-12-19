#!/usr/bin/env python3
"""
Round 56: the tape limit and the hysteresis of a LIM coil at any temperature, from the measured data of the Theva AP tape.
Book: Orbital Ring Engineering, Volume I: Chapter 9 (a study; nothing is changed).
Run: imported by tools/round56_lim.py; python tools/round56_tape.py prints the limits (to runs/round56_logs/partB8_B9_tape.txt through round56_lim.py)

The data: D:/AST/ORE/Superconductors/Theva_data/"<T>K angle dependences.xlsx" (Pantoja and Strickland 2024, THEVA Pro-Line Advanced Pinning,
sample TPL4622-AP, figshare 10.6084/m9.figshare.25893079.v2; the folder's Description.txt).  One file for each temperature; one sheet for each
field from 0 to 8 T; in each, the critical current for each cm of width against the angle between the field and the tape's normal.
data/THEVA_Robinson_70K_angle_dependence.csv, which lim_hysteresis.py reads, is the 70 K file of the same set (checked here).

The winding and the rule are lim_hysteresis.py's, unchanged: the turns lie flat, edge to edge, 1.06 mm of insulation between them; every tape
is held to half of its measured limit at its own field and angle; the loss is Brandt and Indenbom's strip loss of every tape plus Norris's.
Only the function that reads the tape's limit is replaced, for the time of one calculation, by one that reads another temperature's file.
A temperature between two files (68 K) is read on a straight line in the logarithm of the current, as tools/tapes_measured.py does.
"""
import contextlib
import json
import math
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT); sys.path.insert(0, os.path.join(ROOT, 'tools'))
import numpy as np
import lim_hysteresis as lh

THEVA = r'D:\AST\ORE\Superconductors\Theva_data'
LOGS = os.path.join(ROOT, 'runs', 'round56_logs')
CACHE = os.path.join(LOGS, 'cache')
FILES = (12.5, 15, 17.5, 20, 22.5, 25, 27.5, 30, 32.5, 35, 37.5, 40, 45, 50, 55, 60, 65, 70, 75, 77.5, 80, 82.5, 85)
_DATA = {}


def fname(T):
    return '%gK angle dependences.xlsx' % T


def read_T(T):
    """{field: (angles, Ic/w A/cm)} of one temperature's file"""
    if T in _DATA:
        return _DATA[T]
    os.makedirs(CACHE, exist_ok=True)
    p = os.path.join(CACHE, 'theva_%gK.json' % T)
    if os.path.exists(p):
        raw = json.load(open(p))
    else:
        import openpyxl
        wb = openpyxl.load_workbook(os.path.join(THEVA, fname(T)), read_only=True, data_only=True)
        raw = {}
        for ws in wb.worksheets:
            rows = list(ws.iter_rows(values_only=True)); head = rows[0]
            ia, ii, ib = head.index('Set angle (°)'), head.index('Ic/w (A/cm)'), head.index('Set field (T)')
            pts = {}
            for r in rows[1:]:
                if r[ii] is None or r[ia] is None:
                    continue
                pts.setdefault((float(r[ib]), float(r[ia])), []).append(float(r[ii]))
            for (b, a), v in pts.items():
                raw.setdefault('%g' % b, []).append((a, sum(v) / len(v)))
        json.dump(raw, open(p, 'w'))
    d = {float(b): (np.array([q[0] for q in sorted(v)]), np.array([q[1] for q in sorted(v)])) for b, v in raw.items()}
    _DATA[T] = d
    return d


def _ic_one(T, B, theta_deg, w):
    """lim_hysteresis.ic_tape for the file of the temperature T"""
    rob = read_T(T); Bs = np.array(sorted(rob))
    th = np.abs(np.asarray(theta_deg, float)); th = np.where(th > 90.0, 180.0 - th, th)
    B = np.asarray(B, float)
    per_B = np.array([np.minimum(np.interp(th, *rob[b]), np.interp(180.0 - th, *rob[b])) for b in Bs])
    Bc = np.clip(B, Bs[0], Bs[-1]); k = np.clip(np.searchsorted(Bs, Bc) - 1, 0, len(Bs) - 2)
    t = (Bc - Bs[k]) / (Bs[k + 1] - Bs[k]); rows = np.arange(len(np.atleast_1d(th)))
    return (per_B[k, rows] * (1 - t) + per_B[k + 1, rows] * t) * w * 100.0


def ic_at(T):
    """a function like lim_hysteresis.ic_tape(B, theta, w) for the temperature T (K)"""
    if T in FILES:
        return lambda B, th, w: _ic_one(T, B, th, w)
    lo = max(t for t in FILES if t < T); hi = min(t for t in FILES if t > T); x = (T - lo) / (hi - lo)
    return lambda B, th, w: np.exp((1 - x) * np.log(_ic_one(lo, B, th, w)) + x * np.log(_ic_one(hi, B, th, w)))


@contextlib.contextmanager
def at(T):
    """lim_hysteresis reads the tape at T inside this block (70 K: its own file, untouched)"""
    if abs(T - 70.0) < 1e-9:
        yield
        return
    old = lh.ic_tape; lh.ic_tape = ic_at(T)
    try:
        yield
    finally:
        lh.ic_tape = old


_WIND = {}


def winding(N, layers, w_mm, T=70.0):
    """the coil's current limit (A), the worst tape, and the loss table of the flat winding of N turns of `layers` tapes w_mm wide at T"""
    key = '%d_%d_%g_%g' % (N, layers, w_mm, T)
    if key in _WIND:
        return _WIND[key]
    p = os.path.join(CACHE, 'winding_%s.json' % key)
    if os.path.exists(p):
        J = json.load(open(p))
    else:
        w = w_mm / 1000.0
        with at(T):
            I, wt = lh.coil_limit('flat', N, layers, w, I0=160.0 * layers * w_mm / 6.0)
            tab = lh.loss_table('flat', N, layers, w, 1.05 * I)
            ic0 = float(lh.ic_tape(np.array([0.0]), np.array([0.0]), w)[0])
        J = dict(I_lim=float(I), ic_worst=float(wt['ic']), B_worst=float(wt['B']), theta_worst=float(wt['theta']), ic0=ic0, width=float(lh.winding_width('flat', N, layers, w)),
                 I=[float(x) for x in tab['I']], q=[float(x) for x in tab['q']], q_perp=[float(x) for x in tab['q_perp']], q_norris=[float(x) for x in tab['q_norris']])
        os.makedirs(CACHE, exist_ok=True); json.dump(J, open(p, 'w'))
    J['Ia'] = np.array(J['I']); J['qa'] = np.array(J['q'])
    _WIND[key] = J
    return J


def q_loss(W, I):
    """J for each meter of turn and each cycle at the coil current I (lim_hysteresis.q_from_table)"""
    Ia, qa = W['Ia'], W['qa']
    return float(np.interp(abs(I), Ia, qa, right=qa[-1] * (abs(I) / Ia[-1]) ** 2))


def check(log=print):
    import csv
    r = list(csv.reader(open(lh.ROBINSON_CSV, encoding='utf-8-sig')))[1:]
    d = read_T(70); worst = 0.0; n = 0
    for b, a, i in r:
        ang, cur = d[float(b)]; j = np.flatnonzero(np.abs(ang - float(a)) < 1e-6)
        if len(j):
            worst = max(worst, abs(cur[j[0]] - float(i))); n += 1
    log('   check: data/THEVA_Robinson_70K_angle_dependence.csv against "%s": %d points, largest difference %.4f A/cm' % (fname(70), n, worst))
    W = winding(165, 2, 3, 70.0)
    log('   check: 165 turns, 2 layers of 3 mm at 70 K by this file: coil limit %.1f A, worst tape %.1f A at %.3f T, %.1f degrees (lim_config.py has 183.1 A, 183.1 A, 0.072 T, 7.6 degrees)' % (W['I_lim'], W['ic_worst'], W['B_worst'], W['theta_worst']))


if __name__ == '__main__':
    check()
