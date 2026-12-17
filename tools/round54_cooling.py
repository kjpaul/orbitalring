#!/usr/bin/env python3
"""
Round 54, Part A: a winding for the LSM's stator that stays cold in liquid nitrogen at 70 K.
Book: Orbital Ring Engineering, Volume III: Sections 9.10, 9.11, 14.5, Table 9.5 (a study; no default is changed, the book is not edited).
Run: python tools/round54_cooling.py [part ...]     parts: HEAT FILM PUMP THIN LIMIT LAUNCH OTHER (default: all, in that order)

Brief: Vol_III/Claude_Code_instructions_round54_lsm_stator_cooling_inverters_and_coil_span_2026-12-16.md.
Report: docs/round54_lsm_stator_cooling_inverters_and_coil_span_2026-12.md.  Formulas: docs/round54_derivations_2026-12.md (A1 to A8).
Logs: runs/round54_logs/.  Looked-up figures: runs/round54_logs/lookup_notes.md (L1 to L12) and round 53's lookups.

The turn, its fields, its tape and its heat are round 53's (tools/round53_bar.py: the critical state as a least-energy problem in
the winding's field in three dimensions), by import.  New: the turn's temperature in a pass against a film that is given, against
the liquid beside it by conduction alone, and against a pumped flow; thinner stacks; the limit against the current; the passes of a
whole launch one after another; hydrogen, and cold gases.
"""
import os as _os, sys as _sys
ROOT = _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))
_sys.path.insert(0, ROOT); _sys.path.insert(0, _os.path.join(ROOT, 'tools'))
for _k in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'):
    _os.environ[_k] = '1'                           # several cases side by side, one thread each
import csv
import json
import math
import os
import sys
import time

import numpy as np

import round53_bar as rb
import round53_box_loop as bl
import round53_feed as rf

r48 = rb.r48
LOGS = os.path.join(ROOT, 'runs', 'round54_logs')
os.makedirs(LOGS, exist_ok=True)
N2 = bl.N2                                         # 70 K, 0.5 MPa (round 53's lookup N1)
GAP = 3e-3                                         # m of coolant on every side of every stack (round 53)
CYC = r48.CYCLES_PASS                              # cycles of the supply in a pass: 9,750 m over 12 m
TURN_M = bl.TURN_M                                 # m of turn on a meter of ring, both sides
TURN_L, COIL_L = 20.0, 340.0                       # m, one turn and a whole coil's 17
COILS_SITE = 500.0 * r48.COILS_M
H_FG_N2 = 199.18e3
TT = (50.0, 60.0, 66.0, 68.0, 70.0, 71.0, 72.0, 73.0, 74.0, 75.0, 76.0, 77.0, 77.5, 78.0, 79.0)
SG = (1.0, 0.5, 0.25, 1 / 6.0)
SPLITS = {'4 x 8.5': (4, 8.5), '6 x 5.67': (6, 34 / 6.0), '8 x 4.25': (8, 4.25)}
FULL = 0.97                                        # the share of its critical current at which a turn is taken as gone (round 53)


class Log:
    def __init__(self, name):
        self.f = open(os.path.join(LOGS, name), 'w', encoding='utf-8')
        self('%s   (tools/%s, %s)' % (name, os.path.basename(sys.argv[0]), time.strftime('%Y-%m-%d %H:%M')))

    def __call__(self, s=''):
        print(s, flush=True); self.f.write(s + '\n'); self.f.flush()

    def close(self):
        self.f.close()


def jsave(o, name):
    json.dump(o, open(os.path.join(LOGS, name), 'w'), indent=1, default=float)


def jload(name):
    return json.load(open(os.path.join(LOGS, name)))


# ----------------------------------------------------------------------------------------------------------------------
# HEAT: the heat of the turn at its mean and its worst place, against temperature and the launch's state (SIM, round 53's method)
# ----------------------------------------------------------------------------------------------------------------------
_SP = {}


def one_case(a):
    """One run of the turn's heat, for a pool: (stacks, tapes in each, place, state, temperature, tape) -> J/m, share of the worst tape, share of the turn."""
    k, lay, i, s, T, tape = a
    if (k, lay) not in _SP:
        _SP[(k, lay)] = rb.Split(k, lay, GAP)
    S = _SP[(k, lay)]; st = rb.turned(rb.winding3d()['pts'][i], s); sh = S.share(st, tape, T); return (S.heat(st, tape, T)[0] if sh[1] < FULL else None), float(sh[0]), float(sh[1])


def pool(jobs, n=4):
    from concurrent.futures import ProcessPoolExecutor
    with ProcessPoolExecutor(n) as ex:
        return list(ex.map(one_case, jobs, chunksize=4))


def places(k, lay, tape='theva_ap', T=70.0, step=4):
    """The mean and the worst place along the turn at full current, and the mean heat along it at four states."""
    pts = rb.winding3d()['pts']; L = np.array([p['L'] for p in pts]); sel = list(range(0, len(pts), step)); Ls = L[sel]; v = pool([(k, lay, i, s, T, tape) for s in SG for i in sel]); n = len(sel); qs = []
    for c in range(len(SG)):
        q = np.array([x[0] if x[0] is not None else np.nan for x in v[c * n:(c + 1) * n]]); qs.append(float((q * Ls).sum() / Ls.sum()))
        if c == 0:
            inner = np.array([pts[i]['dist'] > 0.15 for i in sel]); kw = int(np.argmax(np.where(inner, q, 0))); km = int(np.argmin(np.abs(q - qs[0]))); sh = max(x[1] for x, y in zip(v[:n], inner) if y)
    return sel[km], sel[kw], qs, sh


def table(k, lay, i, tape='theva_ap', temps=TT):
    """J for a meter of turn and cycle: rows of temperature, columns of the state; nothing where the turn is past its limit.  And the turn's share of its critical current at full current."""
    v = pool([(k, lay, i, s, T, tape) for T in temps for s in SG]); m = len(SG); return [[x[0] for x in v[q * m:(q + 1) * m]] for q in range(len(temps))], [v[q * m][2] for q in range(len(temps))]


def part_heat():
    log = Log('A_heat_tables.txt'); out = jload('A_heat.json') if os.path.exists(os.path.join(LOGS, 'A_heat.json')) else {}; pts = rb.winding3d()['pts']
    log('The turn\'s heat, J for each meter of turn and cycle of the supply (SIM: round 53\'s least-energy critical state, Theva AP, 34 tapes in all, the tape on edge all round, 3 mm between the stacks).')
    log('Rows: temperature.  Columns: the launch\'s state, 1 at 5 km/s and below, 1/6 at 30 km/s.  "-": the turn is past %.2f of its critical current.' % FULL)
    for nm, (k, lay) in SPLITS.items():
        if nm not in out:
            t0 = time.time(); km, kw, qs, sh = places(k, lay); r = dict(share=sh, k=k, lay=lay, q=qs, area=k * lay * rb.PITCH * rb.W_TAPE, per=k * 2 * (lay * rb.PITCH + rb.W_TAPE))
            for pn, i in (('mean', km), ('worst', kw)):
                r[pn], r[pn + '_share'] = table(k, lay, i); r[pn + '_where'], r[pn + '_i'] = rb.REG_NAME[pts[i]['kind']], i
            out[nm] = r; jsave(out, 'A_heat.json'); print('   [%s in %.0f s]' % (nm, time.time() - t0), flush=True)
        r = out[nm]
        for pn in ('mean', 'worst'):
            log('  %s, the %s place (%s):' % (nm, pn, r[pn + '_where']))
            for T, row, sh in zip(TT, r[pn], r[pn + '_share']):
                log('     %5.1f K  %s   share %.2f' % (T, ' '.join('%9.4f' % x if x is not None else '%9s' % '-' for x in row), sh))
    log.close()


class Turn:
    """One kept turn at one place: q(T, s), its metal, its limit."""

    def __init__(self, r, pn):
        self.area, self.per, self.k = r['area'], r['per'], r['k']; T = np.array(TT); tab = r[pn]; self.lim = float(np.interp(FULL, r[pn + '_share'], T))
        self.cols = []
        for c in range(len(SG)):
            ok = [i for i in range(len(T)) if tab[i][c] is not None]; self.cols.append((T[ok], np.log([tab[i][c] for i in ok])))
        self.ls = np.log(SG[::-1])

    def q(self, T, s=1.0):
        v = [np.interp(T, *c) for c in self.cols][::-1]
        return math.exp(np.interp(math.log(min(1.0, max(s, 1 / 6.0))), self.ls, v))


def turn(nm, pn):
    return Turn(jload('A_heat.json')[nm], pn)


def free_section(t, gap=GAP):
    """The liquid beside a meter of turn (m2): round 53's channel, 3 mm on every side of every stack."""
    u = t.area / rb.W_TAPE + (t.k - 1) * gap
    return (u + 2 * gap) * (rb.W_TAPE + 2 * gap) - t.area


def a_pass(t, v, h=None, film=None, T0=70.0, s=None, n=1200, flow=None, t_extra=0.0):
    """The turn in one pass at the speed v (A1).  h: a coefficient that is given; film: a function of the temperature difference.
    The liquid beside the turn warms by what it takes; flow: it is renewed, at this many m/s over this length (m).  Returns the
    hottest moment, the heat (J/m), and the liquid's own rise."""
    s = min(1.0, 5000.0 / v) if s is None else s; f = v / (2 * rb.TAU); te = rb.L_PASS / v; dt = te / n; T, Tb, Tm, E = T0, T0, T0, 0.0; Al = free_section(t); C = Al * N2['rho'] * N2['cp']
    for _ in range(n):
        if T > t.lim:
            return float('inf'), E, Tb - T0
        P = t.q(T, s) * f; E += P * dt; hh = h if h is not None else film(T - Tb); Q = hh * t.per * (T - Tb)
        T += (P - Q) * dt / (t.area * float(rb.c_vol(T))); Tb += Q * dt / C - ((Tb - T0) * flow[0] / flow[1] * dt if flow else 0.0); Tm = max(Tm, T)
    return Tm, E, Tb - T0


def a_pass_still(t, v, T0=70.0, gap=GAP, s=None, nx=30, n=3000):
    """The same with the liquid beside the turn taken as standing still: it takes heat by conduction alone, to the middle of the gap (A2).
    This needs no weight and no movement, so no film can be worse than this in a pass."""
    s = min(1.0, 5000.0 / v) if s is None else s; f = v / (2 * rb.TAU); te = rb.L_PASS / v; n = max(n, int(te / (0.4 * (gap / 2 / nx) ** 2 / (N2['k'] / N2['rho'] / N2['cp']))) + 1); dt = te / n; dx = gap / 2 / nx; a = N2['k'] / N2['rho'] / N2['cp']
    U = np.full(nx, T0); T = T0; Tm = T0; E = 0.0
    for _ in range(n):
        if T > t.lim:
            return float('inf'), E
        P = t.q(T, s) * f; E += P * dt; q = N2['k'] * (T - U[0]) / (dx / 2)
        T += (P - q * t.per) * dt / (t.area * float(rb.c_vol(T))); d = np.empty(nx); d[1:-1] = U[2:] - 2 * U[1:-1] + U[:-2]; d[0] = U[1] - U[0]; d[-1] = U[-2] - U[-1]; U = U + a * dt / dx ** 2 * d; U[0] += q * dt / (N2['rho'] * N2['cp'] * dx); Tm = max(Tm, T)
    return Tm, E


def fm(x, lim=None):
    return ' over' if x == float('inf') else '%5.1f' % x


VS = (1000.0, 2000.0, 5000.0)


def part_film():
    log = Log('A1_the_film.txt'); out = {}; mean, worst = turn('4 x 8.5', 'mean'), turn('4 x 8.5', 'worst')
    log('Part A item 1.  The carried turn (four stacks of 8.5 tapes of Theva AP, on edge all round) in one pass at full current, nitrogen at 70 K (SIM).  The hottest moment, K; "over": past its limit, and nothing brings it back.')
    log('   The limit: %.1f K at the mean place, %.1f K at the worst.  At 5 km/s a pass leaves %.0f J on a meter of turn at the mean place and %.0f J at the worst; that is %.1f and %.1f kW on each m2 of its surface while it lasts.' % (
        mean.lim, worst.lim, mean.q(70.) * CYC, worst.q(70.) * CYC, mean.q(70.) * 5000 / 12 / mean.per / 1e3, worst.q(70.) * 5000 / 12 / worst.per / 1e3))
    log('   %-44s | %-26s | %-26s' % ('film, W/m2/K', 'mean place, 1, 2, 5 km/s', 'worst place, 1, 2, 5 km/s'))
    rows = [('%g' % h, dict(h=float(h))) for h in (10, 30, 100, 300, 500, 700, 1000, 1500, 2000)] + [('round 53\'s formula (%.0f at 2 K, %.0f at 5 K)' % (rb.film(2.), rb.film(5.)), dict(film=rb.film)), ('measured on a 25 mm sphere (210 at 2 K, 430 at 5.6 K)', dict(film=lambda d: np.interp(d, [0, 2.2, 2.8, 3.3, 3.9, 4.4, 5.6, 13.9], [150, 210, 280, 310, 330, 380, 430, 550])))]
    for nm, kw in rows:
        r = [[a_pass(t, v, **kw)[0] for v in VS] for t in (mean, worst)]; out[nm] = [[None if x == float('inf') else x for x in a] for a in r]; log('   %-44s | %-26s | %-26s' % (nm, '  '.join(fm(x) for x in r[0]), '  '.join(fm(x) for x in r[1])))
    r = [[a_pass_still(t, v)[0] for v in VS] for t in (mean, worst)]; out['still'] = [[None if x == float('inf') else x for x in a] for a in r]
    log('   %-44s | %-26s | %-26s' % ('the liquid standing still, by conduction alone', '  '.join(fm(x) for x in r[0]), '  '.join(fm(x) for x in r[1])))
    log('   What standing liquid does in so short a time (FORMULA: k / sqrt(pi a t)): %s W/m2/K as a mean over a pass at 1, 2 and 5 km/s.  So for a pass the 10 to 100 that the source calls usual, which is for a steady state, is not the floor.' % ', '.join('%.0f' % (2 * N2['k'] / math.sqrt(math.pi * N2['k'] / N2['rho'] / N2['cp'] * rb.L_PASS / v)) for v in VS))
    log('   Gravity: round 53\'s formula has 7.96 m/s2.  On the casing it is 7.918: the film falls by %.2f%%.  It also acts along the gap only where the gap stands upright; in the end bands the stacks\' faces lie level.' % (100 * (1 - (7.918 / 7.96) ** 0.258)))
    for nm, t in (('mean', mean), ('worst', worst)):
        need = {}
        for v in VS + (10e3, 30e3):
            lo, hi = 10.0, 2e4
            for _ in range(40):
                m = math.sqrt(lo * hi); x = a_pass(t, v, h=m)[0]; lo, hi = (lo, m) if x <= t.lim - 3.0 else (m, hi)
            need['%g' % v] = hi
        out['need_' + nm] = need; log('   The film that keeps the %s place 3 K under its limit: %s W/m2/K' % (nm, ', '.join('%.0f at %g km/s' % (h, float(v) / 1e3) for v, h in need.items())))
    jsave(out, 'A1.json'); log.close()


def gni(Re, Pr, d_over_L=0.0):
    """Nusselt number: laminar between two heated plates 8.235, Gnielinski above 3,000, a straight line between (lookup L1); Darcy friction factor."""
    f = 96.0 / Re if Re < 2300 else (0.790 * math.log(Re) - 1.64) ** -2
    g = lambda r: (lambda ff: ff / 8 * (r - 1000) * Pr / (1 + 12.7 * math.sqrt(ff / 8) * (Pr ** (2 / 3.0) - 1)))((0.790 * math.log(r) - 1.64) ** -2)
    Nu = 8.235 if Re < 2300 else (g(Re) if Re > 3000 else 8.235 + (g(3000.0) - 8.235) * (Re - 2300) / 700)
    return Nu, f


def flow_of(t, v, fl, gap=GAP):
    """Film, pressure drop on a meter and Reynolds number in the gaps (two plates a gap apart, the width across is twice the gap)."""
    Dh = 2 * gap; Re = fl['rho'] * v * Dh / fl['mu']; Pr = fl['mu'] * fl['cp'] / fl['k']; Nu, f = gni(Re, Pr); return Nu * fl['k'] / Dh, f / Dh * fl['rho'] * v * v / 2, Re


def part_pump():
    log = Log('A2_pumped_flow.txt'); out = {}; mean, worst = turn('4 x 8.5', 'mean'), turn('4 x 8.5', 'worst'); Al = free_section(worst); n_site = TURN_M * 500.0
    log('Part A item 2.  Nitrogen pumped along the channels, past every stack, at 70 K (FORMULA: Gnielinski, Filonenko, and the laminar values between plates, lookup L1; SIM for the turn in the pass).')
    log('   A gap of 3 mm counts as two plates, 6 mm of hydraulic diameter.  %.0f mm2 of liquid beside a turn.  Measured on liquid nitrogen in a 5.4 mm tube (Tatsumoto and others): about 1,500, 4,500 and 10,000 W/m2/K at 0.37, 0.91 and 2.2 m/s; this formula gives %s.' % (Al * 1e6, ', '.join('%.0f' % flow_of(worst, v, N2)[0] for v in (0.37, 0.91, 2.2))))
    log('   %6s %8s %9s | %9s %11s | %22s %22s | %12s %12s' % ('m/s', 'Reynolds', 'film', 'Pa on 1 m', 'bar, a coil', 'worst, 1, 2, 5 km/s', 'mean, 1, 2, 5 km/s', 'pumps, W/m', 'kW a site')); rows = []
    for v in (0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.7, 1.0, 1.5, 2.0):
        h, g, Re = flow_of(worst, v, N2); r = [[a_pass(t, x, h=max(h, 0), flow=(v, TURN_L))[0] for x in VS] for t in (worst, mean)]; pw = g * Al * v / 0.63; rows.append([v, Re, h, g, g * COIL_L, r[0], r[1], pw * TURN_M, pw * n_site])
        log('   %6.2f %8.0f %9.0f | %9.0f %11.2f | %22s %22s | %12.1f %12.2f' % (v, Re, h, g, g * COIL_L / 1e5, ' '.join(fm(x) for x in r[0]), ' '.join(fm(x) for x in r[1]), pw * TURN_M, pw * n_site / 1e3))
    out['rows'] = [[None if isinstance(x, float) and x == float('inf') else ([None if y == float('inf') else y for y in x] if isinstance(x, list) else x) for x in r] for r in rows]
    lo, hi = 0.05, 3.0
    for _ in range(40):
        m = 0.5 * (lo + hi); h = flow_of(worst, m, N2)[0]; ok = max(a_pass(worst, x, h=h, flow=(m, TURN_L))[0] for x in VS) <= worst.lim - 3.0; lo, hi = (lo, m) if ok else (m, hi)
    v = hi; h, g, Re = flow_of(worst, v, N2); pw = g * Al * v / 0.63; out['need'] = dict(v=v, h=h, dp_m=g, bar=g * COIL_L / 1e5, W_m=pw * TURN_M, site=pw * n_site, lps=Al * v * 1e3)
    log('   THE FLOW THAT KEEPS THE WORST PLACE 3 K UNDER ITS LIMIT: %.2f m/s, %.0f W/m2/K.  %.2f liters a second through each coil; %.2f bar along a coil\'s 340 m; %.1f W of pump on a meter of ring and %.1f kW at a site while it runs, all of it heat in the nitrogen.' % (v, h, Al * v * 1e3, g * COIL_L / 1e5, pw * TURN_M, pw * n_site / 1e3))
    # how long it has to run
    L = r48.all_launches()['design44']; ps = rf.passes(1e7, L); tot = sum(p[1] for p in ps); tau = worst.area * float(rb.c_vol(72.0)) / (h * worst.per); out['tau'] = tau; Qp = pw * n_site
    log('   DOES IT HAVE TO RUN ALL DAY?  No.  The turn follows its film in %.2f s.  A place in the middle of the ring is under the sled %d times in a launch with its braking, %.1f s in all.  The flow has to stand when a pass begins.' % (tau, len(ps), tot)); out['duty'] = {}
    for nm, tr in (('only as the passes come, 10 s each', 10.0 * len(ps) * 7), ('30 s for each pass', 30.0 * len(ps) * 7), ('through the launches (seven of 4.3 hours would be all day)', 86400.0), ('all day at a tenth of the speed, full speed for 10 s a pass', None)):
        e = Qp * tr if tr is not None else Qp * 10.0 * len(ps) * 7 + pwr(worst, 0.1 * v) * n_site * 86400.0
        out['duty'][nm] = e / 86400.0; log('      %-62s: %.3f kW at a site as a mean of the day, %.1f%% of the 11.9 kW that a site has to spare' % (nm, e / 86400.0 / 1e3, 100 * e / 86400.0 / 11.9e3))
    Ah = math.pi * bl.HEADER_D ** 2 / 4
    log('   WHERE THE FLOW COMES FROM.  Through round 53\'s headers the coils of a site together would need %.2f m3/s, %.1f m/s in a 0.10 m header: too much to send from the plant.  A small circulator at each coil that moves the coil\'s own liquid round needs %.0f W, and no flow in the headers beyond the plant\'s.' % (Al * v * COILS_SITE, Al * v * COILS_SITE / (2 * Ah), pw * COIL_L))
    log('   With the 17 turns side by side in place of one after another, the same speed needs 1/17 of the pressure and 17 times the flow: the same power.')
    mass = N2['rho'] * Al * COIL_L; log('   To set %.0f kg of liquid in a coil moving at %.2f m/s in 5 s takes %.3f bar beside the friction.' % (mass, v, N2['rho'] * COIL_L * v / 5.0 / 1e5))
    jsave(out, 'A2.json'); log.close()


def pwr(t, v):
    return flow_of(t, v, N2)[1] * free_section(t) * v / 0.63


def box_mass(nm):
    """Round 53's box for another turn (its B1, B2): kg on a meter of ring of glass fiber, nitrogen and tape."""
    r = jload('A_heat.json')[nm]; k, lay = r['k'], r['lay']; u = k * lay * rb.PITCH + (k - 1) * GAP; cu, cw = u + 2 * GAP, rb.W_TAPE + 2 * GAP; tg = bl.V_PK / bl.E_FRP; pf, pb = 1 / rb.TURNS_M, 1 / 74.0
    ribs = {'face': (1 - cu / pf) * cw, 'leg': (1 - cu / pf) * cw, 'band': max(0.0, 1 - cu / pb) * cw}; area = {'face': 2.1, 'leg': 2.1, 'band': 2.1}; layers = math.ceil(cu / pb + 0.2) if cu > pb else 1
    frp = 2 * sum(area[q] * (tg + 5e-3 + ribs[q]) for q in area) * bl.RHO_FRP; n2 = (cu * cw - r['area']) * bl.TURN_M * N2['rho']; tape = k * lay / 30 * r48.TAB['tape_kg_per_m_ring']
    return dict(frp=frp, n2=n2, tape=tape, all=frp + n2 + tape, cu=cu, pitch=pf, band=pb, layers=layers)


def part_thin():
    log = Log('A3_thinner_stacks.txt'); out = {}; J = jload('A_heat.json'); v0 = jload('A2.json')['need']['v']
    log('Part A item 3.  The same 34 tapes in six and in eight stacks, on edge all round (SIM).  Film by round 53\'s formula, half of it, the liquid standing still, and a pumped flow of %.2f m/s.  The hottest moment of a pass at 5 km/s, nitrogen at 70 K.' % v0)
    log('   %-10s | %8s %8s | %9s %9s | %-34s | %-34s | %7s' % ('', 'J/m mean', 'worst', 'limit K', 'heat MJ', 'mean place: formula, half, still, pumped', 'worst place: the same', 'pump need'))
    for nm in SPLITS:
        r = J[nm]; m, w = turn(nm, 'mean'), turn(nm, 'worst'); hp = flow_of(w, v0, N2)[0]; res = []
        for t in (m, w):
            res.append([max(a_pass(t, v, film=rb.film)[0] for v in VS), max(a_pass(t, v, film=lambda d: 0.5 * rb.film(d))[0] for v in VS), max(a_pass_still(t, v)[0] for v in VS), max(a_pass(t, v, h=hp, flow=(v0, TURN_L))[0] for v in VS)])
        lo, hi = 0.0, 3.0
        for _ in range(30):
            x = 0.5 * (lo + hi); h = max(flow_of(w, max(x, 1e-3), N2)[0], 0); ok = max(a_pass(w, v, h=h, flow=(x, TURN_L))[0] for v in VS) <= w.lim - 3; lo, hi = (lo, x) if ok else (x, hi)
        e, site, jm = rb.launch_sum(list(SG), [q * rb.LOOPS_M * sum(p['L'] for p in rb.winding3d()['pts']) / 5 for q in r['q']]); b = box_mass(nm)
        out[nm] = dict(q=r['q'], worst=w.q(70.0), lim=[m.lim, w.lim], site=site, jm=jm, res=[[None if x == float('inf') else x for x in a] for a in res], v_need=hi, h_need=flow_of(w, max(hi, 1e-3), N2)[0], box=b)
        log('   %-10s | %8.3f %8.3f | %4.1f %4.1f | %9.1f | %-34s | %-34s | %.2f m/s' % (nm, r['q'][0], w.q(70.0), m.lim, w.lim, site, '  '.join(fm(x) for x in res[0]), '  '.join(fm(x) for x in res[1]), hi))
    log('   (heat: the tape alone for a launch with its braking, at a site.  pump need: the flow that keeps the worst place 3 K under its limit; at 0.00 the laminar film does it.)')
    log('   THE BOX, kg on a meter of ring (round 53\'s B1 and B2):')
    for nm in SPLITS:
        b = out[nm]['box']; log('      %-10s tape %.1f, glass fiber %.0f, nitrogen %.0f: %.0f; a channel %.1f mm wide in a pitch of %.1f mm at the face; in the end bands the turns lie %.1f mm apart, so the band is %d layers deep' % (nm, b['tape'], b['frp'], b['n2'], b['all'], b['cu'] * 1e3, b['pitch'] * 1e3, b['band'] * 1e3, b['layers']))
    jsave(out, 'A3.json'); log.close()


def part_limit():
    log = Log('A4_the_limit.txt'); out = {}; pts = rb.winding3d()['pts']; S = rb.Split(4, 8.5, GAP); km, kw = (jload('A_heat.json')['4 x 8.5'][q] for q in ('mean_i', 'worst_i'))
    log('Part A item 4.  Where the limit comes from (SIM of the field, the tape\'s measured critical current).  A turn is gone when its current reaches the critical current of all its tape together in the field it sits in.  That current falls as the tape warms.')
    T = np.arange(66.0, 86.1, 0.5); log('   The temperature at which the turn\'s current reaches its critical current, and 0.97 of it:')
    log('   %12s | %18s %18s | %18s' % ('share of 2,088 A', 'mean place', 'worst place', 'worst, the worst tape')); rows = []
    for x in (0.4, 0.6, 0.8, 1.0, 1.2, 1.4):
        r = [x]
        for i in (km, kw):
            st = rb.turned(pts[i], 1.0); st = dict(st, I=st['I'] * x, Bu=(st['Bu'][0] * x, st['Bu'][1]), Bw=(st['Bw'][0] * x, st['Bw'][1])); sh = np.array([S.share(st, 'theva_ap', float(t)) for t in T if t <= 80.0]); tt = T[T <= 80.0]
            r += [float(np.interp(1.0, sh[:, 1], tt)) if sh[-1, 1] > 1 else None, float(np.interp(FULL, sh[:, 1], tt)) if sh[-1, 1] > FULL else None, float(np.interp(1.0, sh[:, 0], tt)) if sh[-1, 0] > 1 else None]
        rows.append(r); f = lambda a: '%.1f' % a if a is not None else 'over 80'
        log('   %12.2f | %8s %9s %8s %9s | %18s' % (x, f(r[1]), f(r[2]), f(r[4]), f(r[5]), f(r[6])))
    out['rows'] = rows
    # where it runs away: the heat at T against what the film takes, steady
    w = turn('4 x 8.5', 'worst'); log('   WHERE IT RUNS AWAY.  The heat grows as the turn warms, so there is a temperature from which the film no longer catches it, below the limit itself.  At 5 km/s, worst place, liquid at 70 K:'); out['run'] = []
    for h in (500., 800., 1000., 1500., 2000., 3000.):
        Ts = np.linspace(70.0, w.lim, 400); P = np.array([w.q(x) for x in Ts]) * 5000 / 12; Q = h * w.per * (Ts - 70.0); ok = Q >= P; i = np.where(ok)[0]
        st, un = (float(Ts[i[0]]), float(Ts[i[-1]])) if len(i) else (None, None); out['run'].append([h, st, un]); log('      film %5.0f: %s' % (h, 'settles at %.1f K if the pass lasts; from %.1f K up it runs away' % (st, un) if st else 'never settles: a long pass would lose it'))
    g = (w.q(75.) / w.q(70.)) ; log('      The worst place makes %.2f times as much heat at 75 K as at 70 K.' % g); out['growth'] = g
    log('   THE MARGIN TO CARRY.  Three things eat into it: the plant\'s return liquid is up to 2 K warmer than its supply (round 53\'s loop), a tape\'s critical current varies along its length and from batch to batch [by how much is NOT KNOWN for this tape; a tenth less moves the limit by %.1f K],' % abs((rows[3][5] or 0) - np.interp(1.1, [q[0] for q in rows], [q[5] or 80 for q in rows])))
    log('   and the field model.  So: design for the hottest place of the winding never above 74 K with liquid at 70 K, 3 K or more under the limit of %.1f K.' % w.lim); out['lim'] = w.lim
    jsave(out, 'A4.json'); log.close()


def part_launch():
    log = Log('A5_the_whole_launch.txt'); out = {}; L = r48.all_launches()['design44']; v0 = jload('A2.json')['need']['v']; J = jload('A_heat.json')
    log('Part A item 5.  The whole launch with its braking, pass after pass (SIM).  Places along the ring from where the sled\'s tail stands at the start.  Between passes the liquid beside the turn mixes with the box\'s; the box\'s liquid (78 kg on a meter) keeps what it takes, plant off.')
    log('   Film: (a) round 53\'s formula, (b) the liquid standing still by conduction alone, (c) pumped at %.2f m/s during the passes.' % v0); Lr = L['L_RING']
    for nm in SPLITS:
        log('   %s' % nm); log('      %12s %7s %9s %9s | %9s | %-24s | %-24s' % ('km', 'passes', 'longest', 'slowest', 'box warms', 'mean place (a), (b), (c)', 'worst place (a), (b), (c)')); m, w = turn(nm, 'mean'), turn(nm, 'worst')
        for x0 in (5e3, 2e4, 1e5, 3e5, 1e6, 1.35e6, 3e6, 1e7, Lr / 2, 4e7, Lr - 3e5):
            ps = rf.passes(x0, L); r = []
            for t in (m, w):
                tops = [0.0, 0.0, 0.0]; Tb = 70.0; h = flow_of(t, v0, N2)[0]
                for ta, d, c, v in ps:
                    s = min(1.0, 5000.0 / max(v, 1.0)); ve = rb.L_PASS / d if d > 0 else v; kw = dict(T0=Tb, s=s)
                    for i, q in enumerate((a_pass(t, ve, film=rb.film, **kw)[0], a_pass_still(t, ve, **kw)[0], a_pass(t, ve, h=h, flow=(v0, TURN_L), **kw)[0])):
                        tops[i] = max(tops[i], q)
                    Tb += m.q(70.0, s) * CYC * TURN_M / (94.0 * N2['cp'])
                r.append(tops)
            out['%s|%.0f' % (nm, x0 / 1e3)] = [[None if x == float('inf') else x for x in a] for a in r] + [Tb - 70.0]
            log('      %12.0f %7d %7.1f s %7.0f/s | %7.2f K | %-24s | %-24s' % (x0 / 1e3, len(ps), max(p[1] for p in ps), min(p[3] for p in ps), Tb - 70.0, '  '.join(fm(x) for x in r[0]), '  '.join(fm(x) for x in r[1])))
    log('   (the loading place\'s long pass is gentle: the supply turns over the same %.0f times, but in 46 seconds, so the heat has time to leave.  The hottest passes are those at 5 km/s, about 1,350 km from the start.)' % CYC)
    jsave(out, 'A5.json'); log.close()


_ISO = {}


def gas(name, T, bar):
    """rho, cp, mu, k of a gas at T and bar from the NIST tables kept beside the lookup notes."""
    if name not in _ISO:
        rows = list(csv.reader(open(os.path.join(LOGS, 'nist_%s_isobars.csv' % name), encoding='utf-8'))); H = rows[0]; ix = [next(i for i, h in enumerate(H) if h.startswith(q)) for q in ('Temperature', 'Pressure', 'Density', 'Cp', 'Viscosity', 'Therm')]
        A = [[float(r[i]) for i in ix] for r in rows[1:] if len(r) > 6 and r[0][:1].isdigit() and 'liquid' not in r[-1]]; _ISO[name] = np.array(A)
    A = _ISO[name]; B = A[np.abs(A[:, 1] - bar / 10.0) < 1e-6]; B = B[np.argsort(B[:, 0])]; f = lambda c: float(np.interp(T, B[:, 0], B[:, c])); return dict(rho=f(2), cp=f(3) * 1e3, mu=f(4) * 1e-6, k=f(5))


def part_other():
    log = Log('A6_other_coolants.txt'); out = {}; pts = rb.winding3d()['pts']; w, m = turn('4 x 8.5', 'worst'), turn('4 x 8.5', 'mean'); Al = free_section(w)
    import round48_cryogens as cr
    ww = lambda T, rule: cr.ww(T, rule)
    log('Part A item 6.  Other coolants, as a comparison only.')
    log(); log('(a) LIQUID HYDROGEN AT 20 K behind a shield cooled with nitrogen (SIM for the tape\'s heat, FORMULA for the rest).  The same turn with the tapes it needs at 20 K, half of its limit at the worst place.')
    Lps = np.array([p['L'] for p in pts]); sel = list(range(0, len(pts), 6)); Ls = Lps[sel]; res = {}; cases = ((1, 3.0), (1, 4.0), (1, 5.0), (1, 6.0), (2, 2.5), (2, 3.0)); keep = out.setdefault('h2', {})
    for k, lay in cases:
        _, _, qs, sh = places(k, lay, T=20.0, step=6)
        e, site, jm = rb.launch_sum(list(SG), [q * rb.LOOPS_M * Lps.sum() / 5 for q in qs]); kg = k * lay / 30 * r48.TAB['tape_kg_per_m_ring']; keep['%d x %.1f' % (k, lay)] = dict(share=sh, kg=kg, q=qs, jm=jm, site=site)
        log('   %d stack(s) of %.1f tapes, %.1f kg on a meter of ring: worst place at %.2f of its limit; %.4f J/m a cycle at full current; a launch with its braking %.1f kJ on a meter, %.2f MJ a site' % (k, lay, kg, sh, qs[0], jm / 1e3, site))
    pick = min((v for v in keep.values() if v['share'] <= 0.5), key=lambda v: v['kg']); J53 = rb.jload('budget.json'); hull = rb.jload('box.json')['box']['hull']
    r44 = cr.r44; q_sh = r44.MLI_WARM * r48.mli_scale(254.0) * hull; q20 = r44.MLI_COLD * hull; lead = 1.29; N = 7; SITES = bl.SITES; out['pick'] = pick
    for nm, Q20, Q70 in (('hydrogen at 20 K, seven launches a day', q20 + 0.1 * lead + N * pick['jm'] / 86400, q_sh + lead), ('nitrogen at 70 K, the carried turn, seven a day', 0.0, 9.6 + N * (rb.jload('bar_edge.json')[bl.CARRY]['m'] + bl.OTHER_M) / 86400)):
        P = {r: (Q20 * ww(20.0, r) + Q70 * ww(70.0, r)) * 500 * SITES / 1e9 for r in ('book', 'plants 400', 'plants 300')}; out[nm] = dict(Q20=Q20, Q70=Q70, P=P)
        log('   %-48s: %.2f W at 20 K and %.1f W at 70 K on a meter; compressors around the ring %.0f GW by the book\'s rule, %.1f and %.1f GW by plants as built at 400 and 300 K' % (nm, Q20, Q70, P['book'], P['plants 400'], P['plants 300']))
    log('   On the %.1f m2 of surface on each meter the foils behind a shield let %.2f W through to 20 K, %.1f kW at a site and %.0f MW around the ring, before any launch.  (Leads: a tenth of their heat is taken to reach 20 K [ASSUMED].)' % (hull, q20, q20 * 500 / 1e3, q20 * 500 * SITES / 1e6))
    # gases
    log(); log('(b) COLD HELIUM GAS, AND COLD HYDROGEN GAS, pumped through the same channels (FORMULA: Gnielinski; properties NIST; SIM for the turn in the pass, with the heat table from 50 K up).  The gas comes in cold and runs along one turn of 20 m.')
    log('   What has to be carried away at the worst moment: %.0f W on a meter of turn at the mean place, %.0f at the worst, for %.1f s.' % (m.q(70.) * 5000 / 12, w.q(70.) * 5000 / 12, rb.L_PASS / 5000)); log('   A liter of coolant takes, for each kelvin: nitrogen 1,688 J; ' + '; '.join('%s at %g bar and 50 K %.0f J' % (g, b, (lambda q: q['rho'] * q['cp'] / 1e3)(gas(f, 50., b))) for g, f in (('helium', 'helium'), ('hydrogen', 'parahydrogen')) for b in (5., 10., 20.)))
    log('   %-10s %5s %5s | %7s %8s | %8s %10s %10s | %9s | %-12s %-12s | %11s' % ('gas', 'bar', 'in, K', 'm/s', 'film', 'Pa on 1 m', 'bar, a turn', 'W, a turn', 'of heat', 'mean, top K', 'worst', 'gas leaves at')); out['gas'] = []

    def gpass(t, fl, v, h, T0):
        # the worst place lies at the far end of the turn: the gas there has come along the turn and is warmer by what the mean place gave it
        te = rb.L_PASS / 5000; n = 1500; dt = te / n; T = T0; Tm = T0; C = Al * fl['rho'] * fl['cp']; Tb = T0
        for i in range(n):
            if T > t.lim:
                return float('inf'), Tb
            P = t.q(T) * 5000 / 12; q = h * t.per * (T - Tb); T += (P - q) * dt / (t.area * float(rb.c_vol(T))); Pm = m.q(min(T, m.lim)) * 5000 / 12; x = min(TURN_L, v * (i + 1) * dt); Tb = T0 + Pm * x / v / C; Tm = max(Tm, T)
        return Tm, Tb
    for g, f in (('helium', 'helium'), ('hydrogen', 'parahydrogen')):
        for bar in (1., 5., 10., 20.):
            for T0 in (50.0, 66.0):
                fl = gas(f, T0, bar); best = None
                for v in (2., 5., 10., 20., 30., 50., 80.):
                    Nu, ff = gni(fl['rho'] * v * 2 * GAP / fl['mu'], fl['mu'] * fl['cp'] / fl['k']); h = Nu * fl['k'] / (2 * GAP); dp = ff / (2 * GAP) * fl['rho'] * v * v / 2; a, b = gpass(m, fl, v, h, T0), gpass(w, fl, v, h, T0); P = dp * TURN_L * Al * v / 0.63; row = [g, bar, T0, v, h, dp, dp * TURN_L / 1e5, P, P / (m.q(70.) * 5000 / 12 * TURN_L), a[0], b[0], b[1]]
                    if b[0] <= w.lim - 3.0 and dp * TURN_L < 0.3 * bar * 1e5:
                        best = row; break
                if best is None:
                    log('   %-10s %5.0f %5.0f | nothing up to 80 m/s keeps the worst place 3 K under its limit within a third of the pressure' % (g, bar, T0)); out['gas'].append([g, bar, T0, None]); continue
                out['gas'].append([None if isinstance(x, float) and x == float('inf') else x for x in best])
                log('   %-10s %5.0f %5.0f | %7.0f %8.0f | %8.0f %10.2f %10.0f | %8.0f%% | %-12s %-12s | %9.1f K' % (*best[:4], best[4], best[5], best[6], best[7], 100 * best[8], fm(best[9]), fm(best[10]), best[11]))
    log('   (of heat: the blower\'s power over the heat that the turn makes at that moment; all of it ends in the gas.  It need run only around a pass.)')
    log('   THE RANGE OF TEMPERATURE.  Nitrogen is liquid from 63.1 K, so 7 K lie under 70 K and about %.0f K over it.  Gas can come in at any temperature: at 50 K there are %.0f K up to the limit.' % (w.lim - 70, w.lim - 50))
    log('   THE VOLTAGE.  Round 53 takes 3.8 kV/mm for liquid nitrogen.  Helium gas at 77 K breaks down at 2.3 kV/mm at 5 bar, 4.3 at 10 bar and 7.5 at 20 bar between smooth plates; along a G-10 surface it flashes over at 2.5 to 4 times less (lookup L2).  Pure cold hydrogen gas: NOT FOUND.')
    jsave(out, 'A6.json'); log.close()


PARTS = dict(HEAT=part_heat, FILM=part_film, PUMP=part_pump, THIN=part_thin, LIMIT=part_limit, LAUNCH=part_launch, OTHER=part_other)
if __name__ == '__main__':
    for p in [a.upper() for a in sys.argv[1:]] or list(PARTS):
        t0 = time.time(); PARTS[p](); print('part %s done in %.0f s' % (p, time.time() - t0), flush=True)
