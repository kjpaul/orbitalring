#!/usr/bin/env python3
"""
Round 57, Part C: the leading windings of the flat stator in the cold: at 70 K on liquid nitrogen, and colder on helium or hydrogen gas.
Book: Orbital Ring Engineering, Volume III: Sections 9.10, 9.11, 14.3, 14.5, Table 9.5, Equation 14.1 (a study; no default is changed, the book is not edited).
Run: python tools/round57_cold.py [part ...]     parts: TAPE HEAT C1 C2B COLD KEEP (default: all, in that order; hours in all)
Environment: R57_CACHE names the file in runs/round57_logs that keeps the heat runs (default C_heat.json), so that two parts can run side by side.
As run for the report: C2B was stopped before its last seven cases, and COLD works the heat and the gas for L1 and L3 with two stacks only.

Report: docs/round57_lsm_stator_flat_winding_2026-12.md.  Formulas: docs/round57_derivations_2026-12.md (C1 to C8).  Logs: runs/round57_logs/C*.

The turn's heat is round 53's (tools/round53_bar.py: the critical state as a least-energy problem, stacks side by side with liquid between them) and the pass,
the still liquid, the pumped flow and the gases are round 54's (tools/round54_cooling.py), all by import and unchanged.  New here: the field at every place of
a turn of each leading winding (tools/round57_geom.py), the launch of that winding (tools/round57_motor.py, lsm_simulation.py with WINDING_SHARE), and the
corner speed 5 km/s / share, up to which the full current flows.
The tape: THEVA Pro-Line Advanced Pinning, the measured set in D:/AST/ORE/Superconductors/Theva_data (one file "<T>K angle dependences.xlsx" for each
temperature), read through tools/tapes_measured.py, whose cache is the same figshare set 25893079; part TAPE checks the two against each other.
"""
import os as _os, sys as _sys
ROOT = _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))
_sys.path.insert(0, ROOT); _sys.path.insert(0, _os.path.join(ROOT, 'tools'))
for _k in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'):
    _os.environ[_k] = '1'
import json
import math
import os
import sys
import time

import numpy as np

import round53_bar as rb
import round57_winding as w
import round57_geom as g3

r48 = rb.r48
GAP, FULL, TAPE = w.GAP, 0.97, 'theva_ap'
SG = (1.0, 0.5, 0.25, 1 / 6.0)
TT = (50.0, 60.0, 66.0, 68.0, 70.0, 71.0, 72.0, 73.0, 74.0, 75.0, 76.0, 77.0, 77.5, 78.0, 79.0)       # round 54's
CYC = r48.CYCLES_PASS
L_PASS = 9750.0
THEVA = r'D:\AST\ORE\Superconductors\Theva_data'
STACKS = ((4, 9.0), (9, 4.0), (8, 5.0))
_SP = {}


def one(a):
    """One run of a turn's heat, for a pool: (stacks, tapes in each, the outside field, temperature) -> J for a meter of turn and cycle (None past 0.97 of the turn's
    critical current), the worst hundredth of a tape's share of its limit, the whole turn's share."""
    k, lay, st, T = a
    if (k, lay) not in _SP:
        _SP[(k, lay)] = rb.Split(k, lay, GAP)
    S = _SP[(k, lay)]; sh = S.share(st, TAPE, T)
    if sh[1] >= FULL:
        return None, float(sh[0]), float(sh[1]), 0
    for steps in (60, 90, 120, 180):                 # round 53's solver with its 60 steps a cycle; finer if a step at the cycle's end does not settle
        try:
            h, bad = S.heat(st, TAPE, T, steps=steps)
        except IndexError:
            continue
        if bad <= steps // 10:
            return float(h), float(sh[0]), float(sh[1]), int(bad)
    return None, float(sh[0]), float(sh[1]), -1          # the solver does not settle: taken as past the limit, and counted


def share_only(a):
    k, lay, st, T = a
    if (k, lay) not in _SP:
        _SP[(k, lay)] = rb.Split(k, lay, GAP)
    sh = _SP[(k, lay)].share(st, TAPE, T); return float(sh[0]), float(sh[1])


_POOL = {}


def pool(fn, jobs):
    from concurrent.futures import ProcessPoolExecutor
    if 'ex' not in _POOL:
        _POOL['ex'] = ProcessPoolExecutor(8)
    return list(_POOL['ex'].map(fn, jobs, chunksize=4))


def sample_loops(W):
    """Turns that between them lie in every layer or bundle and at every phase of a belt."""
    if W.nested:
        return [c * g3.N + i for c in range(6) for i in (0, 8, 16)]
    return [0, 15, 30, 45, 59, 7, 22, 37, 52, 67]


_PL = {}


def placed(code, k, lay, S=w.TAU, W=None):
    """The winding with the field at its places (SIM, G1, G2).  code: a leading winding, or any name with the winding W given."""
    key = (code, k, lay, S)
    if key not in _PL:
        W = W or g3.lead(code, k, lay, S); pts = g3.places(W, sample_loops(W)); rot, f = g3.fields(W, pts)
        for p in pts:
            p['wt'] = p['L'] * (2.0 if p['kind'] == 'end' else 4.0)                 # a whole turn is four such half sides and two such end runs
        _PL[key] = (W, pts, rot, f)
    return _PL[key]


def key_of(code, k, lay, Ix=1.0, T0=70.0, S=w.TAU, turned=False):
    return '%s_%dx%g%s%s%s%s' % (code, k, lay, '' if Ix == 1.0 else '_I%.3f' % Ix, '' if T0 == 70.0 else '_%gK' % T0, '' if S == w.TAU else '_S%g' % S, '_turned' if turned else '')


def turn_to_field(pts, rot):
    """A copy of the places with the tape of every end run turned about the run so that its faces lie along the field there: the direction across the track in which
    the field through the faces, the winding's own and the sled's together at full current, is least (C2).  The sides stay on edge."""
    out = []
    for p in pts:
        q = dict(p)
        if p['kind'] == 'end':
            I, Nn = rb.I_PK, rb.AT_POLE; b = np.array([p['su'] * I + p['fu'] * rot * Nn, p['sw'] * I + p['fw'] * rot * Nn]); M = np.real(np.outer(b, b.conj())); val, vec = np.linalg.eigh(M); c, sn = vec[:, 0]      # least through the faces
            q['su'], q['fu'] = c * p['su'] + sn * p['sw'], c * p['fu'] + sn * p['fw']; q['sw'], q['fw'] = -sn * p['su'] + c * p['sw'], -sn * p['fu'] + c * p['fw']; q['tilt'] = math.degrees(math.atan2(sn, c))
        out.append(q)
    return out


def heat_of(code, k, lay, Ix=1.0, T0=70.0, temps=TT, S=w.TAU, log=None, turned=False, W=None):
    """Everything about one winding with one turn: the mean and the worst place at full current, the mean heat at four states of the launch, and the tables of heat against
    temperature and state at the two places.  Kept in C_heat.json."""
    path = os.path.join(w.LOGS, os.environ.get('R57_CACHE', 'C_heat.json')); J = json.load(open(path)) if os.path.exists(path) else {}; key = key_of(code, k, lay, Ix, T0, S, turned)
    if key in J:
        return J[key]
    t0 = time.time(); W, pts, rot, f = placed(code, k, lay, S, W); wt = np.array([p['wt'] for p in pts]); n = len(pts)
    if turned:
        pts = turn_to_field(pts, rot)
    v = pool(one, [(k, lay, g3.state(p, rot, 1.0, Ix), T0) for p in pts]); q = np.array([x[0] if x[0] is not None else np.nan for x in v]); sh_place = np.array([x[1] for x in v]); sh_turn = np.array([x[2] for x in v])
    inner = np.array([p['dist'] > 0.15 for p in pts]); qq = np.where(np.isnan(q), np.inf, q); kw = int(np.argmax(np.where(inner, qq, -1))); mean = float(np.nansum(q * wt) / wt[~np.isnan(q)].sum()); km = int(np.argmin(np.abs(np.where(np.isnan(q), 1e9, q) - mean)))
    sub = list(range(0, n, 3)); qs = [mean]
    for s in SG[1:]:
        u = pool(one, [(k, lay, g3.state(pts[i], rot, s, Ix), T0) for i in sub]); a = np.array([x[0] if x[0] is not None else np.nan for x in u]); ws = wt[sub]; b = np.array([q[i] for i in sub])
        ok = ~np.isnan(a) & ~np.isnan(b); qs.append(mean * float((a[ok] * ws[ok]).sum() / (b[ok] * ws[ok]).sum()))           # the mean at this state, by the ratio on a third of the places
    by = {kd: float(np.nansum(np.where([p['kind'] == kd for p in pts], q * wt, 0)) / max(1e-12, sum(x for x, p in zip(wt, pts) if p['kind'] == kd))) for kd in ('side', 'jog', 'end')}
    r = dict(code=code, k=k, lay=lay, Ix=Ix, T0=T0, S=S, turned=turned, unsettled=int(sum(1 for x in v if x[3] != 0)), share=W.share, turn=W.turn_m, face=W.face, z0=W.z0, area=k * lay * rb.PITCH * rb.W_TAPE, per=k * 2 * (lay * rb.PITCH + rb.W_TAPE), q=qs, by=by, n_over=int(np.isnan(q).sum()),
             zlo=min(t[1][-1][1] for t in W.tpl), zhi=max(t[1][-1][1] for t in W.tpl), deep=W.deep, share_place=float(sh_place[inner].max()), share_turn=float(sh_turn[inner].max()), share_turn_mean=float((sh_turn * wt).sum() / wt.sum()), worst_kind=pts[kw]['kind'], worst_at=[float(x) for x in pts[kw]['P']], mean_kind=pts[km]['kind'],
             fields={kd: [float(np.mean([g3.state(p, rot, 1.0, Ix)[c][0] for p in pts if p['kind'] == kd])) for c in ('Bu', 'Bw')] + [float(max(g3.state(p, rot, 1.0, Ix)[c][0] for p in pts if p['kind'] == kd)) for c in ('Bu', 'Bw')] for kd in ('side', 'jog', 'end') if any(p['kind'] == kd for p in pts)}, face_fields=f)
    for pn, i in (('mean', km), ('worst', kw)):
        u = pool(one, [(k, lay, g3.state(pts[i], rot, s, Ix), T) for T in temps for s in SG]); m = len(SG)
        r[pn] = [[x[0] for x in u[c * m:(c + 1) * m]] for c in range(len(temps))]; r[pn + '_share'] = [u[c * m][2] for c in range(len(temps))]; r[pn + '_unsettled'] = int(sum(1 for x in u if x[3] == -1))
    r['temps'] = list(temps); J = json.load(open(path)) if os.path.exists(path) else {}; J[key] = r; json.dump(J, open(path, 'w'), indent=1, default=float)
    if log:
        log('   [%s: %d places, %.0f s]' % (key, n, time.time() - t0))
    return r


class Turn:
    """One kept turn at one place: q(T, s), its metal, its limit (round 54's Turn, with the table's own temperatures)."""

    def __init__(self, r, pn):
        self.area, self.per, self.k = r['area'], r['per'], r['k']; T = np.array(r['temps']); tab = r[pn]; sh = np.array(r[pn + '_share'])
        self.lim = float(np.interp(FULL, sh, T)) if sh[-1] >= FULL else float(T[-1]); self.lim_known = bool(sh[-1] >= FULL); self.cols = []
        for c in range(len(SG)):
            ok = [i for i in range(len(T)) if tab[i][c] is not None]; self.cols.append((T[ok], np.log([tab[i][c] for i in ok])))
        self.ls = np.log(SG[::-1])

    def q(self, T, s=1.0):
        v = [np.interp(T, *c) for c in self.cols][::-1]
        return math.exp(np.interp(math.log(min(1.0, max(s, 1 / 6.0))), self.ls, v))


# ----------------------------------------------------------------------------------------------------------------------
def part_tape():
    log = w.Log('C0_the_tape_data.txt'); import tapes_measured as tm
    log('The tape data (LOOKED UP).  Folder D:\\AST\\ORE\\Superconductors\\Theva_data: THEVA Pro-Line Advanced Pinning, sample TPL4622-AP, measured at the Robinson Research Institute')
    log('   in April and May 2024 (the folder\'s Description.txt; figshare 25893079).  One file for each temperature, "<T>K angle dependences.xlsx", a sheet for each field, the critical')
    log('   current for a cm of width against the angle between the field and the tape\'s normal.  The tools read the same set through tools/tapes_measured.py (data/tapes_measured).')
    log('   Check: the folder\'s files read directly here against the module, A for a cm of width (the lower of the two sides of the normal, as round 53 takes it):')
    import openpyxl
    for T in (70.0, 50.0, 40.0, 30.0, 20.0):
        fn = '%gK angle dependences.xlsx' % T; wb = openpyxl.load_workbook(os.path.join(THEVA, fn), read_only=True, data_only=True); got = []
        for ws in wb.worksheets:
            rows = list(ws.iter_rows(values_only=True)); head = rows[0]; ia, ii, ib = head.index('Set angle (°)'), head.index('Ic/w (A/cm)'), head.index('Set field (T)')
            for B, ang in ((0.1, 0.0), (0.2, 0.0), (0.3, 90.0), (0.1, 45.0)):
                for sgn in (1.0, -1.0):
                    vals = [float(r[ii]) for r in rows[1:] if r[ii] is not None and abs(float(r[ib]) - B) < 1e-6 and abs(float(r[ia]) - sgn * ang) < 0.26]
                    if vals:
                        got.append((B, ang, sgn, float(np.mean(vals))))
        out = []
        for B, ang in ((0.1, 0.0), (0.2, 0.0), (0.3, 90.0), (0.1, 45.0)):
            f = [x[3] for x in got if x[0] == B and x[1] == ang]; m = [float(tm.ic_cm(TAPE, T, B, angle=s * ang, source='measured')) for s in (1.0, -1.0)]; m = [x for x in m if x == x]
            if f and m:
                out.append('%.2f T at %.0f deg: file %.0f, module %.0f' % (B, ang, min(f), min(m)))
        log('      %-30s %s' % (fn, '; '.join(out)))
    log('   The SuperPower HM set (folder SuperPowerHM, figshare 30184966) is in the same module as superpower_hm; the book\'s tape is the Theva AP tape, and nothing here is on another tape.')
    log.close()


def part_heat():
    log = w.Log('C_heat_runs.txt')
    log('The turn\'s heat on each leading winding at 70 K (SIM): its places, its share of the tape\'s limit, its heat at the mean and the worst place.  2,088 A at the peak.')
    log('   Field at a place: the winding\'s own turns and the sled\'s poles, at 60 degrees (G1, G2).  "through" the tapes\' faces and "along" them, T, mean and largest.')
    for code, k, lay, tn in [(c, 4, 9.0, t) for t in (False, True) for c, _, _ in g3.LEAD] + [(c, k, lay, True) for c, _, _ in g3.LEAD for k, lay in STACKS[1:]] + [(c, k, lay, False) for c, _, _ in g3.LEAD for k, lay in STACKS[1:]]:
        if True:
            r = heat_of(code, k, lay, log=log, turned=tn); m, wo = Turn(r, 'mean'), Turn(r, 'worst')
            log('   %s, %d stacks of %g%s: share of 83.3 MN %.3f, face %.2f m, turn %.2f m.  Field at the sides: through %.3f (most %.3f), along %.3f (most %.3f); at the end runs: through %.3f (most %.3f), along %.3f (most %.3f)' % (
                code, k, lay, ', END RUNS\' TAPE TURNED TO THE FIELD' if tn else '', r['share'], r['face'], r['turn'], r['fields']['side'][0], r['fields']['side'][2], r['fields']['side'][1], r['fields']['side'][3], r['fields']['end'][0], r['fields']['end'][2], r['fields']['end'][1], r['fields']['end'][3]))
            log('        share of the limit at 70 K: worst hundredth of a tape %.2f, worst place of the turn %.2f, mean %.2f.  Heat, J for a meter of turn and cycle: mean %.3f (sides %.3f, end runs %.3f), worst place %.3f (%s, %.2f m up, %.0f mm back); at 30 km/s mean %.4f.  Limit: mean place %.1f K, worst %.1f K.  %d of the places past their limit at 70 K; %d runs with steps that did not settle.' % (
                r['share_place'], r['share_turn'], r['share_turn_mean'], r['q'][0], r['by']['side'], r['by']['end'], wo.q(70.0), r['worst_kind'], r['worst_at'][2], r['worst_at'][1] * 1e3, r['q'][3], m.lim, wo.lim, r['n_over'], r['unsettled'] + r['mean_unsettled'] + r['worst_unsettled']))
    log.close()


# ----------------------------------------------------------------------------------------------------------------------
# PART C items 1 and 2: the pass and the whole launch at 70 K
# ----------------------------------------------------------------------------------------------------------------------
def cool_tools():
    import round54_cooling as c54, round53_feed as rf, round57_motor as mot
    return c54, rf, mot


def heat_fn(r, vc):
    """W in the stator under the sled at the speed v: the mean place's heat for a meter of turn and cycle, the turn's length on a meter of track, both sides."""
    ls, lq = np.log(np.array(SG[::-1])), np.log(np.array(r['q'][::-1])); per_m = rb.LOOPS_M * r['turn']

    def p(v):
        if v <= 0:
            return 0.0
        s = max(min(1.0, vc / v), SG[-1]); return float(np.exp(np.interp(math.log(s), ls, lq))) * per_m * v / (2 * w.TAU) * 2 * L_PASS
    return p


def launch_heat(r, L):
    vc = 5000.0 / r['share']; fn = heat_fn(r, vc); e = [float(np.sum(np.array([fn(float(q)) for q in v]) * np.gradient(t))) for t, v in ((L['t'], L['v']), (L['bt'], L['bv']))]
    return e, (e[0] + e[1]) / (L['L_RING'] / 500.0), (e[0] + e[1]) / L['L_RING']


CASES_C1 = [(c, 4, 9.0, False) for c, _, _ in g3.LEAD] + [(c, 9, 4.0, False) for c, _, _ in g3.LEAD] + [(c, 4, 9.0, True) for c, _, _ in g3.LEAD] + [(c, k, lay, True) for c, _, _ in g3.LEAD for k, lay in STACKS[1:]]
V_PUMP = 0.41                      # m/s, round 54's pumped flow
SPARE_KW, STAND_KW, OTHER_J = 11.9, 4.8, 6.7e3        # a site's spare (Table 14.2), what stands on the stator at a site (round 53), a launch's other heat on a meter (round 48)


def a_case(r, L, c54, rf, log=None):
    """One winding with one turn through the hard pass and through the whole launch with its braking."""
    N2 = c54.N2; vc = 5000.0 / r['share']; m, wo = Turn(r, 'mean'), Turn(r, 'worst'); hp = c54.flow_of(wo, V_PUMP, N2)[0]; out = dict(lim=[m.lim, wo.lim], vc=vc, q=[m.q(70.0), wo.q(70.0)], h_pump=hp)
    vs = (1000.0, 2000.0, 5000.0, vc); res = []
    for t in (m, wo):
        res.append([[c54.a_pass(t, v, film=rb.film, s=1.0)[0] for v in vs], [c54.a_pass_still(t, v, s=1.0)[0] for v in vs], [c54.a_pass(t, v, h=hp, flow=(V_PUMP, r['turn']), s=1.0)[0] for v in vs]])
    out['pass'] = res
    # any speed of the launch: above the corner the pass is shorter and the current lower, but the frequency is higher
    vsc = np.concatenate([np.linspace(500.0, vc, 8), np.geomspace(vc * 1.05, 30e3, 22)]); anyv = []
    for t in (m, wo):
        row = []
        for fn in (lambda v, s: c54.a_pass(t, v, film=rb.film, s=s)[0], lambda v, s: c54.a_pass_still(t, v, s=s)[0], lambda v, s: c54.a_pass(t, v, h=hp, flow=(V_PUMP, r['turn']), s=s)[0]):
            x = [fn(float(v), min(1.0, vc / float(v))) for v in vsc]; i = int(np.argmax(x)); row.append((float(x[i]), float(vsc[i])))
        anyv.append(row)
    out['any'] = anyv
    # the flow that keeps the worst place 3 K under its limit in the hard pass, if any up to 3 m/s
    def top(u):
        h = c54.flow_of(wo, u, N2)[0]; return max(c54.a_pass(wo, float(v), h=h, flow=(u, r['turn']), s=min(1.0, vc / float(v)))[0] for v in vsc)
    if top(3.0) <= wo.lim - 3.0:
        lo, hi = 0.02, 3.0
        for _ in range(24):
            x = 0.5 * (lo + hi); lo, hi = (lo, x) if top(x) <= wo.lim - 3.0 else (x, hi)
        g = c54.flow_of(wo, hi, N2); out['need'] = dict(v=hi, h=g[0], bar=g[1] * 17 * r['turn'] / 1e5, W_m=g[1] * c54.free_section(wo) * hi / 0.63 * 2 * rb.LOOPS_M * r['turn'])
    else:
        out['need'] = None
    # the whole launch, place by place
    turn_m = 2 * rb.LOOPS_M * r['turn']; kg = c54.free_section(m) * turn_m * N2['rho'] + 16.0; out['kg_liquid'] = kg; rows = []
    for x0 in (5e3, 1e5, 1e6, 1.35e6, 1.6e6, 2.0e6, 1e7, L['L_RING'] / 2):
        ps = rf.passes(x0, L); tops = [[0.0, 0.0, 0.0], [0.0, 0.0, 0.0]]; Tb = 70.0
        for ta, d, c, v in ps:
            s = min(1.0, vc / max(v, 1.0)); ve = L_PASS / d if d > 0 else v
            for i, t in enumerate((m, wo)):
                for j, x in enumerate((c54.a_pass(t, ve, film=rb.film, T0=Tb, s=s)[0], c54.a_pass_still(t, ve, T0=Tb, s=s)[0], c54.a_pass(t, ve, h=hp, flow=(V_PUMP, r['turn']), T0=Tb, s=s)[0])):
                    tops[i][j] = max(tops[i][j], x)
            Tb += m.q(70.0, s) * CYC * turn_m / (kg * N2['cp'])
        rows.append(dict(x0=x0, passes=len(ps), longest=max(p[1] for p in ps), tops=tops, warm=Tb - 70.0))
    out['launch'] = rows; e, site, jm = launch_heat(r, L); out['E'], out['site'], out['jm'] = e, site, jm
    out['per_day'] = (SPARE_KW - STAND_KW) * 1e3 * 86400.0 / (site + OTHER_J * 500.0); out['pass_J'] = [m.q(70.0) * CYC, wo.q(70.0) * CYC]
    return out


def fm(x):
    return ' over' if x == float('inf') else '%5.1f' % x


def part_c1():
    log = w.Log('C1_at_70_K_on_liquid_nitrogen.txt'); c54, rf, mot = cool_tools(); s44 = r48.sled_figures()[0]; out = {}
    log('Part C items 1 and 2.  Each leading winding at 70 K on liquid nitrogen under pressure, 2,088 A at the most (SIM: round 54\'s Part A on this round\'s fields).')
    log('   The book has the stator at 70 K on nitrogen; Table 9.5 has one solid bar of 30 tapes.  A run\'s figure is not the design\'s.')
    log('   The hard pass is now the one at the corner speed, 5 km/s / share: full current at a higher frequency.  Limit: the temperature at which the turn carries 0.97 of what its tape can (round 53).')
    log('   Three ways for the liquid: (a) round 53\'s film by natural convection, (b) standing still, by conduction alone, (c) pumped at %.2f m/s (round 54).  "over": past its limit.' % V_PUMP)
    log('   For comparison, rounds 11 to 53\'s winding with four stacks (round 54): 0.144 J for a meter of turn and cycle at the mean place, 0.294 at the worst; limits 78.1 and 77.4 K; 20.2 MJ a site for a launch with its braking.')
    for code, k, lay, tn in CASES_C1:
        r = heat_of(code, k, lay, turned=tn); L = mot.launch('C_%s' % key_of(code, k, lay), r['share'], s44); c = a_case(r, L, c54, rf); key = key_of(code, k, lay, turned=tn); out[key] = dict(c, share=r['share'], k=k, lay=lay, turned=tn, code=code, tapes=int(k * lay), share_lim=r['share_turn'], unsettled=r['unsettled'] + r['mean_unsettled'] + r['worst_unsettled'])
        log(''); log('   %s, %d stacks of %g (%d tapes)%s.  Thrust %.1f MN; the corner at %.2f km/s.  Worst place at %.2f of its limit at 70 K.' % (code, k, lay, k * lay, ', the end runs\' tape turned to the field' if tn else ', tape upright or level as laid', r['share'] * w.F_BOOK / 1e6, c['vc'] / 1e3, r['share_turn']))
        log('      heat for a meter of turn and cycle at 70 K: mean place %.3f J, worst %.3f J; a pass leaves %.0f and %.0f J on a meter of turn.  Limits %.1f and %.1f K.' % (c['q'][0], c['q'][1], c['pass_J'][0], c['pass_J'][1], c['lim'][0], c['lim'][1]))
        for i, nm in enumerate(('mean place', 'worst place')):
            log('      %-11s hottest in one pass at 1, 2, 5 km/s and the corner: (a) %s | (b) %s | (c) %s' % (nm, ' '.join(fm(x) for x in c['pass'][i][0]), ' '.join(fm(x) for x in c['pass'][i][1]), ' '.join(fm(x) for x in c['pass'][i][2])))
        for i, nm in enumerate(('mean place', 'worst place')):
            log('      %-11s hottest in one pass at any speed of the launch: %s.  To spare under its limit: (a) %s (b) %s (c) %s K' % (nm, ' | '.join('(%s) %s' % ('abc'[j], 'over from %.1f km/s up' % (c['any'][i][j][1] / 1e3) if c['any'][i][j][0] == float('inf') else '%.1f K at %.1f km/s' % (c['any'][i][j][0], c['any'][i][j][1] / 1e3)) for j in range(3)),
                *['none' if c['any'][i][j][0] == float('inf') else '%.1f' % (c['lim'][i] - c['any'][i][j][0]) for j in range(3)]))
        log('      the flow that keeps the worst place 3 K under its limit: %s' % ('%.2f m/s (film %.0f W/m2/K, %.1f bar along a coil, pumps %.0f W on a meter of ring while they run)' % (c['need']['v'], c['need']['h'], c['need']['bar'], c['need']['W_m']) if c['need'] else 'none up to 3 m/s'))
        log('      the whole launch with its braking, the hottest moment at each place, K: mean place (a) (b) (c) | worst place (a) (b) (c) | the liquid warms')
        for q in c['launch']:
            log('         %8.0f km, %d passes, longest %5.1f s: %s | %s | %.2f K' % (q['x0'] / 1e3, q['passes'], q['longest'], ' '.join(fm(x) for x in q['tops'][0]), ' '.join(fm(x) for x in q['tops'][1]), q['warm']))
        log('      the tape\'s heat for a launch with its braking: %.1f MJ a site, %.1f kJ on a meter of ring (launch %.2f x 10^12 J, braking %.2f).  On the plant\'s spare (%.1f kW less the %.1f kW that stands) that is %.1f of the heaviest launches a day.' % (c['site'] / 1e6, c['jm'] / 1e3, c['E'][0] / 1e12, c['E'][1] / 1e12, SPARE_KW, STAND_KW, c['per_day']))
        w.jsave(out, 'C1.json')
    log.close()


# ----------------------------------------------------------------------------------------------------------------------
# PART C item 2, further: where the end runs would have to lie for the winding to hold at 70 K
# ----------------------------------------------------------------------------------------------------------------------
BACK = (0.03, 0.06, 0.10, 0.15, 0.20, 0.30)


def band_winding(d, layers, k, lay):
    """Lap turns with the end runs upright in a band behind the sides: `layers` layers, the first d behind the face, placed in height for the most thrust."""
    import round57_ways as ways
    H, pd = w.band_height(k, lay, 'upright', layers); depths = tuple(d + i * pd for i in range(layers)); mk = lambda z: ([(w.TAU, ways.route(z + (i + 0.5) / 24 * H, q)) for q in depths for i in range(24)], H, max(depths))
    z0 = ways.best(mk, lo=0.55, hi=1.45); W = g3.Winding3('band', z0, k, lay, 'upright', H=H, depths=depths, name='band_%d_%g' % (layers, d)); W.z0 = z0; zt = [t[1][-1][1] for t in W.tpl]; W.face = 2 * (max(zt) + 0.0045); return W


def part_c2b():
    log = w.Log('C2_where_the_end_runs_hold_at_70_K.txt'); c54, rf, mot = cool_tools(); s44 = r48.sled_figures()[0]; out = {}
    log('Part C item 2, further.  The same end runs moved back from the sled\'s pole edge, to find where a winding holds at 70 K (SIM).  Lap turns, the end runs upright in one layer 0.88 m high')
    log('   or two layers 0.44 m high (two layers behind the sides need nested coils; the heat is the same question).  The tape of every end run turned to the field.  2,088 A at the most.')
    log('   Hottest moment in one pass at any speed of the launch: (a) round 53\'s film, (b) the liquid standing still, (c) pumped at %.2f m/s.' % V_PUMP)
    log('   %-7s %-6s %-6s | %6s %6s %-13s | %7s %7s | %6s %6s | %-17s | %-17s | %6s %7s' % ('layers', 'back', 'stacks', 'MN', 'of 83.3', 'runs, m up', 'J mean', 'J worst', 'lim', 'share', 'mean (a) (b) (c)', 'worst (a) (b) (c)', 'MJ/site', 'a day'))
    for layers in (1, 2):
        for k, lay in ((4, 9.0), (9, 4.0)):
            for d in BACK:
                W = band_winding(d, layers, k, lay); name = 'band%d_%g' % (layers, d); r = heat_of(name, k, lay, turned=True, W=W); L = mot.launch('C_%s_%dx%g' % (name, k, lay), r['share'], s44); c = a_case(r, L, c54, rf)
                out['%s_%dx%g' % (name, k, lay)] = dict(c, share=r['share'], zlo=r['zlo'], zhi=r['zhi'], face=W.face, k=k, lay=lay, d=d, layers=layers, share_lim=r['share_turn'])
                log('   %-7d %4.0f mm %d x %g | %6.1f %6.3f %5.2f to %5.2f | %7.3f %7.3f | %6.1f %6.2f | %-17s | %-17s | %6.1f %7.1f' % (layers, d * 1e3, k, lay, r['share'] * w.F_BOOK / 1e6, r['share'], r['zlo'], r['zhi'], c['q'][0], c['q'][1], c['lim'][1], r['share_turn'],
                    ' '.join(fm(c['any'][0][j][0]) for j in range(3)), ' '.join(fm(c['any'][1][j][0]) for j in range(3)), c['site'] / 1e6, c['per_day']))
                w.jsave(out, 'C2.json')
    log.close()


# ----------------------------------------------------------------------------------------------------------------------
# PART C item 3: colder, on helium or hydrogen gas
# ----------------------------------------------------------------------------------------------------------------------
T_COLD = (50.0, 40.0, 30.0, 20.0)
T_TABLE = {70.0: TT, 50.0: (50.0, 55.0, 60.0, 65.0, 70.0, 75.0), 40.0: (40.0, 45.0, 50.0, 55.0, 60.0, 65.0, 70.0), 30.0: (30.0, 32.5, 35.0, 37.5, 40.0, 45.0, 50.0, 55.0, 60.0), 20.0: (20.0, 22.5, 25.0, 27.5, 30.0, 32.5, 35.0, 40.0, 45.0, 50.0)}
HAST_C = ([20, 30, 40, 50, 60, 70, 80, 90, 100, 120], [7.8, 20, 43, 75, 108, 150, 185, 212, 240, 280])       # J/kg/K, round 53's lookup M3 (Lu, Choi and Zhou 2008, from the CryoSoft table)
EFF_BOOK = 0.05                    # Equation 14.1: 5 % of the ideal, radiators at 400 K
PLANT = {70.0: 0.30, 50.0: 0.35, 40.0: 0.325, 30.0: 0.30, 20.0: 0.206}      # share of the ideal that large plants reach (tools/round44_fed_floor.py: looked up at 70 and 20 K; 50 and 30 K ASSUMED there; 40 K ASSUMED here, between)
RAD = 0.9 * 5.670374e-8 * 400.0 ** 4       # W/m2, the book's radiator


def c_vol(T):
    return 8890.0 * float(np.interp(T, *HAST_C))


def gpass(t, m, fl, u, h, T0, vpass, Lturn, Al, s=1.0):
    """Round 54's pass in gas, with the metal's heat capacity down to 20 K: the gas comes in at T0 and runs along one turn at u; the worst place is put at the far end."""
    te = L_PASS / vpass; n = 2000; dt = te / n; T = T0; Tm = T0; C = Al * fl['rho'] * fl['cp']; Tb = T0; f = vpass / (2 * w.TAU)
    for i in range(n):
        if T > t.lim:
            return float('inf'), Tb
        P = t.q(T, s) * f; q = h * t.per * (T - Tb); T += (P - q) * dt / (t.area * c_vol(T)); Pm = m.q(min(T, m.lim), s) * f; x = min(Lturn, u * (i + 1) * dt); Tb = T0 + Pm * x / u / C; Tm = max(Tm, T)
    return Tm, Tb


def tapes_for_half(code, T0, turned=True):
    """The fewest whole tapes, in 4, 2 or 1 stacks, that keep the worst place of the turn at half of its limit or less at T0, in the winding's own field (the 4 x 9 winding's places)."""
    W, pts, rot, f = placed(code, 4, 9.0); pts = turn_to_field(pts, rot) if turned else pts; inner = [p for p in pts if p['dist'] > 0.15]; out = {}
    for k in (4, 2, 1):
        for lay in range(1, 41):
            sh = pool(share_only, [(k, float(lay), g3.state(p, rot, 1.0), T0) for p in inner]); worst = max(x[1] for x in sh)
            if worst <= 0.5:
                out[k] = (lay, worst); break
    return out


def part_cold():
    log = w.Log('C3_colder_on_helium_or_hydrogen_gas.txt'); c54, rf, mot = cool_tools(); s44 = r48.sled_figures()[0]; out = {}; r44 = r48.r44m()
    hull = rb.jload('box.json')['box']['hull']; stand70 = 8.2
    log('Part C item 3.  What a colder stator would buy and cost (SIM for the tape and the turn, FORMULA for the plant).  The book has the stator at 70 K on liquid nitrogen; colder is a question, not a change.')
    log('   The tape: the measured set of the Theva AP tape (C0), in each winding\'s own field, the end runs\' tape turned to the field, 2,088 A at the most.  Never liquid helium, nothing at 4 K.')
    log('   The rule for the cold plant.  The book (Equation 14.1): 5 %% of the ideal between T and radiators at 400 K, so (400 - T) / T / 0.05 watts of compressor for a watt.  The tool (tools/round44_fed_floor.py, PLANT):')
    log('   the share of the ideal that large plants reach, 0.30 at 70 K and 0.206 at 20 K looked up, 0.35 at 50 K and 0.30 at 30 K assumed there, 0.325 at 40 K assumed here.  W of compressor for a W:')
    log('      ' + '; '.join('%.0f K: book %.0f, plants as built %.0f' % (T, (400 - T) / T / EFF_BOOK, (400 - T) / T / PLANT[T]) for T in (70.0,) + T_COLD))
    for code, _, text in g3.LEAD:
        log(''); log('   %s: %s' % (code, text)); base = heat_of(code, 4, 9.0, turned=True); L70 = mot.launch('C_%s' % key_of(code, 4, 9.0), base['share'], s44); e70 = launch_heat(base, L70); out[code] = {}
        for T0 in (70.0,) + T_COLD:
            need = tapes_for_half(code, T0); row = dict(need={k: v for k, v in need.items()})
            log('      %.0f K: tapes for half of the limit at the worst place: %s' % (T0, '; '.join('%d stack%s of %d (%d tapes, worst place %.2f)' % (k, '' if k == 1 else 's', v[0], k * v[0], v[1]) for k, v in need.items())))
            if T0 == 70.0:
                out[code]['70'] = row; continue
            geo = {}
            for k in (4, 2, 1):
                Wk = g3.lead(code, k, float(need[k][0])); geo[k] = (Wk.share, Wk.face, Wk.zlo, Wk.zhi, Wk.deep)
            row['geo'] = geo
            log('            thrust with those tapes (the channels are smaller, so the end runs pack tighter): %s; with 4 x 9 at 70 K %.1f MN' % ('; '.join('%d stack%s %.1f MN, face %.2f m' % (k, '' if k == 1 else 's', geo[k][0] * w.F_BOOK / 1e6, geo[k][1]) for k in (4, 2, 1)), base['share'] * w.F_BOOK / 1e6))
            if code not in ('L1', 'L3'):
                out[code]['%g' % T0] = row; w.jsave(out, 'C3.json'); continue
            for k in (2,):
                lay = float(need[k][0]); r = heat_of(code, k, lay, T0=T0, temps=T_TABLE[T0], turned=True); Ls = mot.launch('C_%s' % key_of(code, k, lay), r['share'], s44); e, site, jm = launch_heat(r, Ls); m, wo = Turn(r, 'mean'), Turn(r, 'worst'); vc = 5000.0 / r['share']
                Al = c54.free_section(wo); kg = k * lay * 2 * rb.LOOPS_M * r['turn'] * rb.r48.TAB['tape_kg_per_m_ring'] / (2 * rb.LOOPS_M * 20.0 * 30)
                q_stand = stand70 * r48.mli_scale(254.0, T0) / r48.mli_scale(254.0, 70.0) + 1.4; Q = q_stand + 7 * (jm + OTHER_J) / 86400.0
                row['%d' % k] = dict(lay=lay, tapes=k * lay, share=r['share'], F=r['share'] * w.F_BOOK, face=r['face'], kg=kg, q=[m.q(T0), wo.q(T0)], lim=[m.lim, wo.lim], lim_known=wo.lim_known, site=site, jm=jm, Q=Q, q_stand=q_stand,
                                     comp=[Q * (400 - T0) / T0 / EFF_BOOK, Q * (400 - T0) / T0 / PLANT[T0]], rad=[Q * (1 + (400 - T0) / T0 / EFF_BOOK) / RAD, Q * (1 + (400 - T0) / T0 / PLANT[T0]) / RAD], gas=[])
                log('         %d stacks of %g: tape %.1f kg on a meter of ring.  Heat for a meter of turn and cycle: mean %.3f J, worst %.3f J.  Limit at the worst place %s%.1f K, so a range of %.0f K.' % (
                    k, lay, kg, m.q(T0), wo.q(T0), '' if wo.lim_known else 'over ', wo.lim, wo.lim - T0))
                log('            the tape\'s heat for a launch with its braking: %.1f MJ a site at %.0f K (at 70 K with 4 x 9: %.1f MJ).  With what stands on the box (%.1f W on a meter with no shield) and seven launches a day: %.1f W on a meter of ring;' % (site / 1e6, T0, e70[1] / 1e6, q_stand, Q))
                log('            compressors %.0f W on a meter by the book\'s rule (%.2f MW a site), %.0f W as plants are built; radiators at 400 K %.2f m2 on a meter by the book\'s rule (%.2f m wide along 450 m of a site), %.2f m2 as built.' % (row['%d' % k]['comp'][0], row['%d' % k]['comp'][0] * 500 / 1e6, row['%d' % k]['comp'][1], row['%d' % k]['rad'][0], row['%d' % k]['rad'][0] * 500 / 450, row['%d' % k]['rad'][1]))
                gas_rows(m, wo, r, T0, c54, log, row['%d' % k])
            out[code]['%g' % T0] = row; w.jsave(out, 'C3.json')
    log(''); log('   THE GAS AS AN INSULATOR (LOOKED UP in round 54, lookup L2; nothing new was opened).  Round 53 takes 3.8 kV/mm for liquid nitrogen and 5 kV/mm for glass fiber.  Helium gas at 77 K between smooth plates')
    log('   breaks down at 2.3 kV/mm at 5 bar, 4.3 at 10 bar and 7.5 at 20 bar; along a glass fiber surface it gives way at 2.5 to 4 times less.  A gas holds off voltage in step with its density, so the same')
    log('   pressure at 50 K is worth about 77 / 50 = 1.5 times as much and at 30 K about 2.6 times [ASSUMED: Paschen\'s law, not a measurement at these temperatures].  Pure cold hydrogen gas: NOT FOUND.')
    log('   The coil\'s voltage is 74 to 77 kV at 30 km/s on these windings (B1).  The 3 mm of coolant round a stack is not what holds it: the glass fiber walls are (16.6 mm).  But every channel\'s surface is a')
    log('   path along glass fiber in the gas, and a channel in gas at 10 bar holds about a third of what the same channel holds in the liquid.  NOT WORKED OUT for this box.')
    log.close()


T_KEEP = {50.0: (50.0, 55.0, 60.0, 65.0, 70.0, 72.0, 74.0, 75.0, 76.0, 77.0, 78.0, 79.0), 40.0: (40.0, 45.0, 50.0, 55.0, 60.0, 65.0, 70.0, 74.0, 76.0, 77.0, 78.0, 79.0),
          30.0: (30.0, 35.0, 40.0, 50.0, 60.0, 70.0, 74.0, 76.0, 77.0, 78.0, 79.0), 20.0: (20.0, 25.0, 30.0, 40.0, 50.0, 60.0, 70.0, 74.0, 76.0, 77.0, 78.0, 79.0)}


def gas_rows(m, wo, r, T0, c54, log, row):
    """The turn in helium and in hydrogen gas that comes in at T0 (C8): the slowest flow of 1 to 40 m/s that keeps the worst place 3 K under its limit in the hottest pass."""
    vc = 5000.0 / r['share']; Al = c54.free_section(wo)
    for gname, fname in (('helium', 'helium'), ('hydrogen', 'parahydrogen')):
        for bar in (10.0, 20.0):
            if fname == 'parahydrogen' and T0 < {10.0: 31.3, 20.0: 33.0}[bar]:
                log('            %-8s at %2.0f bar: not a gas at %.0f K (hydrogen is liquid below %.1f K at this pressure)' % (gname, bar, T0, {10.0: 31.2, 20.0: 32.9}[bar])); row['gas'].append([gname, bar, None]); continue
            fl = c54.gas(fname, T0, bar); best = None
            for u in (1.0, 2.0, 5.0, 10.0, 20.0, 40.0):
                Nu, ff = c54.gni(fl['rho'] * u * 2 * GAP / fl['mu'], fl['mu'] * fl['cp'] / fl['k']); h = Nu * fl['k'] / (2 * GAP); dp = ff / (2 * GAP) * fl['rho'] * u * u / 2
                a = gpass(m, m, fl, u, h, T0, vc, r['turn'], Al); b = max((gpass(wo, m, fl, u, h, T0, float(vv), r['turn'], Al, min(1.0, vc / float(vv))) for vv in np.geomspace(vc, 30e3, 10)), key=lambda z: z[0])
                P = dp * r['turn'] * Al * u / 0.63; cand = [gname, bar, u, h, dp * r['turn'] / 1e5, P, P / (m.q(T0) * vc / 12 * r['turn']), a[0], b[0], b[1]]
                if b[0] <= wo.lim - 3.0 and dp * r['turn'] < 0.3 * bar * 1e5:
                    best = cand; break
            if best is None:
                log('            %-8s at %2.0f bar: nothing up to 40 m/s keeps the worst place 3 K under its limit within a third of the pressure' % (gname, bar)); row['gas'].append([gname, bar, None])
            else:
                row['gas'].append(best); log('            %-8s at %2.0f bar, in at %.0f K: %4.0f m/s, film %5.0f W/m2/K, %.2f bar along a turn; worst place %.1f K (mean place %.1f K), %.1f K under its limit; the gas leaves at %.1f K; the blower takes %.0f W for a turn, %.0f%% of the turn\'s heat while it runs' % (
                    gname, bar, T0, best[2], best[3], best[4], best[8], best[7], wo.lim - best[8], best[9], best[5], 100 * best[6]))


def part_keep():
    log = w.Log('C4_colder_with_the_same_tape.txt'); c54, rf, mot = cool_tools(); s44 = r48.sled_figures()[0]; out = {}; stand70 = 8.2
    log('Part C item 3, the other way to use the cold.  The same turn as at 70 K (36 tapes in four stacks of 9, or in nine of 4), the gas colder: the tape is then far from its limit (SIM, FORMULA for the plant).')
    log('   The book has 70 K on liquid nitrogen; this is what colder would buy, not a change.  The end runs\' tape turned to the field, 2,088 A at the most.  Gas through round 53\'s channels (3 mm on every side of every stack).')
    for code, _, text in g3.LEAD:
        log(''); log('   %s: %s' % (code, text)); out[code] = {}
        for k, lay in ((4, 9.0), (9, 4.0)):
            b70 = heat_of(code, k, lay, turned=True); L = mot.launch('C_%s' % key_of(code, k, lay), b70['share'], s44); e70 = launch_heat(b70, L); m70, w70 = Turn(b70, 'mean'), Turn(b70, 'worst')
            log('      %d stacks of %g, thrust %.1f MN.  At 70 K in liquid nitrogen: %.3f J for a meter of turn and cycle at the mean place, %.3f at the worst; limit %.1f K; %.1f MJ a site for a launch with its braking.' % (k, lay, b70['share'] * w.F_BOOK / 1e6, m70.q(70.0), w70.q(70.0), w70.lim, e70[1] / 1e6))
            for T0 in T_COLD:
                r = heat_of(code, k, lay, T0=T0, temps=T_KEEP[T0], turned=True); e, site, jm = launch_heat(r, L); m, wo = Turn(r, 'mean'), Turn(r, 'worst'); q_stand = stand70 * r48.mli_scale(254.0, T0) / r48.mli_scale(254.0, 70.0) + 1.4; Q = q_stand + 7 * (jm + OTHER_J) / 86400.0
                row = dict(T0=T0, k=k, lay=lay, q=[m.q(T0), wo.q(T0)], lim=wo.lim, share=r['share_turn'], site=site, jm=jm, Q=Q, comp=[Q * (400 - T0) / T0 / EFF_BOOK, Q * (400 - T0) / T0 / PLANT[T0]], rad=[Q * (1 + (400 - T0) / T0 / EFF_BOOK) / RAD, Q * (1 + (400 - T0) / T0 / PLANT[T0]) / RAD], gas=[])
                log('         in at %.0f K: worst place at %.2f of its limit; heat %.3f J mean, %.3f J worst; limit %.1f K, a range of %.0f K; a launch with its braking %.1f MJ a site.  With what stands (%.1f W) and seven launches a day %.1f W on a meter of ring:' % (T0, r['share_turn'], m.q(T0), wo.q(T0), wo.lim, wo.lim - T0, site / 1e6, q_stand, Q))
                log('            compressors %.0f W on a meter by the book\'s rule (%.2f MW a site), %.0f W as plants are built; radiators at 400 K %.2f m2 on a meter by the book\'s rule (%.2f m wide along 450 m of a site), %.2f m2 as built.' % (row['comp'][0], row['comp'][0] * 500 / 1e6, row['comp'][1], row['rad'][0], row['rad'][0] * 500 / 450, row['rad'][1]))
                gas_rows(m, wo, r, T0, c54, log, row); out[code]['%dx%g|%g' % (k, lay, T0)] = row; w.jsave(out, 'C4.json')
            Q70 = stand70 + 1.4 + 7 * (e70[2] + OTHER_J) / 86400.0
            log('         for comparison at 70 K: %.1f W on a meter of ring with seven launches a day; compressors %.0f W by the book\'s rule (%.2f MW a site), %.0f W as built; radiators %.2f m2 on a meter by the book\'s rule (%.2f m wide), %.2f as built.' % (Q70, Q70 * (400 - 70) / 70 / EFF_BOOK, Q70 * (400 - 70) / 70 / EFF_BOOK * 500 / 1e6, Q70 * (400 - 70) / 70 / PLANT[70.0], Q70 * (1 + 330 / 70 / EFF_BOOK) / RAD, Q70 * (1 + 330 / 70 / EFF_BOOK) / RAD * 500 / 450, Q70 * (1 + 330 / 70 / PLANT[70.0]) / RAD))
            out[code]['%dx%g|70' % (k, lay)] = dict(Q=Q70, site=e70[1], q=[m70.q(70.0), w70.q(70.0)], lim=w70.lim)
    log.close()


PARTS = dict(TAPE=part_tape, HEAT=part_heat, C1=part_c1, C2B=part_c2b, COLD=part_cold, KEEP=part_keep)



if __name__ == '__main__':
    for p in [a.upper() for a in sys.argv[1:]] or list(PARTS):
        t0 = time.time(); PARTS[p](); print('part %s done in %.0f s' % (p, time.time() - t0), flush=True)
