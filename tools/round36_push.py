"""Round 36: the push along the ring and the LIMs' power, the number of line stations, and
the launch lines at 30 m.

Brief: Vol_III/Claude_Code_instructions_round36_push_stations_launch_lines_2026-12-13.md.
Report: docs/round36_push_stations_launch_lines_2026-12.md. Derivations: docs/round36_derivations_2026-12.md (U1 to ...).

    python tools/round36_push.py <part>

Builds on round 35's ring run (round35_plan.ring_case), to which it adds, through that run's
hook: the motor's push along the ring for every launch, the reaction lines as a spring on the
casing as a whole (Section 11.6), the LIMs in one of three arrangements, and the records of the
LIMs' force, power and energy. Nothing of rounds 32 to 35 is changed in its defaults.

Signs. In the particle ring a force along the ring is positive eastward (prograde). The cable
runs westward past the casing at 8,847 m/s. A LIM force that is positive on the casing pushes
the cable westward, along its travel: the LIM drives the cable and draws power, force x 8,847.
A negative one brakes the cable and gives power back.
"""
from __future__ import annotations

import math
import os
import pickle
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from round32_sim import CIRC, G_RING, M_CABLE, M_CASING, OMEGA_E, R_RING, T_BOOK, V_CASING, V_REL  # noqa: E402
import round33_factory as r33  # noqa: E402
import round34_launch as r34  # noqa: E402
import round35_plan as r35  # noqa: E402
from round35_plan import T0, _plan_la, heavy_kw, held35  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
LOGS = os.path.join(os.environ.get('ORBITAL_RING_OUT', os.path.join(ROOT, 'runs')), 'round36_logs')
os.makedirs(LOGS, exist_ok=True)
HOOK = 'round36_push:Push36'

KR = 14400.0                                 # N for each meter the casing moves along the ring: the reaction lines (Section 11.6)
M_CAS = M_CASING * CIRC                      # kg, the whole casing
CD_CRIT = 2.0 * math.sqrt(KR * M_CAS)        # N s/m, the damping at the critical rate (Section 11.6)
N_SITES = 88946                              # LIM sites, one every 500 m
CAP = 1.605                                  # N/m, the LIMs' limit of rounds 33 to 35
GAP_T = 86400.0 / 7                          # s between the starts of seven launches a day
COP_COLD = 0.0120                            # the cold plant's W of heat lifted from 77 K for each W of compressor power (lim_config.py)


def lim_heat(f):
    """Heat at one LIM site (W) for a LIM force of f N on each meter of ring, from the repository's LIM model at the full
    relative speed, design of the deployment (165 turns, 12 MW): tools/round36_lim.py, log partA1_lim_model.txt. Reaction
    plates: thrust x slip speed, the slip 35.5 m/s at 50 N a site and 36.7 m/s at 803 N. Cold windings: 28 W at 50 N,
    5,780 W at 803 N, which is the thrust to the power 1.92. A braking LIM is taken as the mirror of a driving one."""
    fs = np.abs(f) * 500.0
    return fs * (35.4 + 1.6 * fs / 803.0), 5780.0 * (fs / 803.0) ** 1.92


class Log(r33.Log):
    def __init__(self, name):
        self.path = os.path.join(LOGS, name)
        self.f = open(self.path, 'w', encoding='utf-8')


def save(name, obj):
    with open(os.path.join(LOGS, name), 'wb') as f:
        pickle.dump(obj, f)


def load(name):
    with open(os.path.join(LOGS, name), 'rb') as f:
        return pickle.load(f)


# =====================================================================================
# The motor's push and the casing as a whole along the ring (FORMULA, derivation U1)
# =====================================================================================
def motor_push(las, t):
    """N, eastward on the sleds (so westward on the casing), of all the launches at the times t."""
    t = np.atleast_1d(np.asarray(t, dtype=float))
    hh = 0.05
    f = np.zeros_like(t)
    for la in las:
        f += la.state(t)[2] * (la.state(t + hh)[0] - la.state(t - hh)[0]) / (2 * hh)
    return f


def lim0(arr, y, v, k=0.1, c=69.0, cap=CAP, cd=CD_CRIT, pmax=None):
    """The LIMs' force on the casing as a whole, N for each meter of ring, in the direction
    in which y (the casing's place along the ring) is counted.
    hold: the hold of rounds 33 to 35 (spring k, brake c on every meter).
    free: nothing. damp: a brake on the casing's speed along the ring, cd N s/m for the whole
    casing, inside the power pmax (W)."""
    if arr == 'hold':
        g = -k * y - c * v
    elif arr == 'damp':
        g = -cd * v / CIRC
        if pmax:
            lim = pmax / (V_REL * CIRC)
            g = min(max(g, -lim), lim)
    else:
        g = 0.0
    return min(max(g, -cap), cap)


def push_plan(las, t_end, c0=30.0, arr='hold', k=0.1, c=69.0, cap=CAP, cd=CD_CRIT, pmax=None, kr=KR, h=1.0, t_start=None, y0=0.0):
    """What the motor's push along the ring does to the ring as a whole (the shape of no
    waves), from the equations of round 33's R1 with the gap held (r34.reduced_matrix for
    shape 0: z = (X, Yc, Yk, dX, dYc, dYk), X the mean radius, Yc and Yk the cable's and the
    casing's place along the ring, counted along the cable's travel, westward). Added here:
    the push on the casing, (push) / C on every meter, westward while the sled speeds up;
    the reaction lines, -kr Yk on the whole casing; the LIMs' force of the arrangement, on
    the casing and the other way on the cable. Time is counted from t_start (default: the
    start of the first launch). Returns the plan's addition in the form r35.WithDelta takes,
    and the casing's and the cable's movement."""
    rm = r34.ring_modes(lim=dict(k=0.0, c=0.0))
    A, _ = r34.reduced_matrix(rm, 0, c0=c0)
    A = A.real.copy()
    mk, mc = rm.mk, rm.mc
    t_start = las[0].t0 if t_start is None else t_start
    n = int(math.ceil(t_end / h))
    t = h * np.arange(n + 1)
    p0 = motor_push(las, t_start + t) / CIRC
    pm = motor_push(las, t_start + t[:-1] + 0.5 * h) / CIRC
    Z = np.zeros((n + 1, 6))
    G = np.zeros(n + 1)
    acc = np.zeros(n + 1)
    A3, A4, A5 = A[3].copy(), A[4].copy(), A[5].copy()

    def rhs(z, p):
        g = lim0(arr, z[2], z[5], k, c, cap, cd, pmax)
        return np.array([z[3], z[4], z[5], A3 @ z, A4 @ z - g / mc, A5 @ z + (p - kr * z[2] / CIRC + g) / mk]), g
    z = np.zeros(6)
    z[2] = y0                                            # m, where the casing stands along the ring at the start
    Z[0] = z
    for i in range(n):
        k1, g = rhs(z, p0[i])
        G[i] = g
        acc[i] = k1[3]
        k2, _ = rhs(z + 0.5 * h * k1, pm[i])
        k3, _ = rhs(z + 0.5 * h * k2, pm[i])
        k4, _ = rhs(z + h * k3, p0[i + 1])
        z = z + h / 6.0 * (k1 + 2 * k2 + 2 * k3 + k4)
        Z[i + 1] = z
    k1, g = rhs(z, p0[n])
    G[n], acc[n] = g, k1[3]
    out = {key: np.zeros((n + 1, 1), dtype=np.complex64) for key in ('X', 'dX', 'ddXm', 'ddXp')}
    out['X'][:, 0] = Z[:, 0]
    out['dX'][:, 0] = Z[:, 3]
    out['ddXm'][:, 0] = acc
    out['ddXp'][:, 0] = acc
    out.update(t=t, t_know=0.0, h=h, nmax=0, short=np.zeros(1), x=Z[:, 0], yc=Z[:, 1], yk=Z[:, 2], vc=Z[:, 4], vk=Z[:, 5], g=G, push=p0 * CIRC)
    return out


def plan_figures(d, a=None, b=None):
    """From a push_plan: the largest values between the times a and b (s from its start)."""
    t = d['t']
    m = np.ones(t.size, dtype=bool) if a is None else (t >= a) & (t <= b)
    f = -d['g'] * CIRC                                   # N, positive: the LIMs drive the cable
    p = f * V_REL
    dt = d['h']
    return dict(travel=float(np.abs(d['yk'][m]).max()), travel_end=float(d['yk'][m][-1]), speed=float(np.abs(d['vk'][m]).max()),
                f_max=float(np.abs(f[m]).max()), p_max=float(p[m].max()), p_min=float(p[m].min()),
                e_drive=float(np.sum(np.maximum(p[m], 0.0)) * dt), e_back=float(-np.sum(np.minimum(p[m], 0.0)) * dt),
                react=float(KR * np.abs(d['yk'][m]).max()), x_max=float(d['x'][m].max()), x_min=float(d['x'][m].min()),
                v_cable=float(-np.sum(d['g'][m]) * dt / M_CABLE))        # m/s, from the impulse the LIMs gave the cable


V_BRAKE = 0.1                                # m/s: the casing's speed along the ring at which a brake of a stated power is at that power


def brake(pmax):
    """Arrangement (c) inside the power pmax: the brake's rate is such that it is at pmax when the casing moves
    at V_BRAKE (a little above the speeds of a steady day), and no more than the critical rate. Above that speed
    the brake stays at pmax. A brake that is at its limit most of the time pushes longer one way than the other
    and so changes the cable's speed day after day; one that works below its limit does not (U1)."""
    return dict(arr='damp', pmax=pmax, cd=min(CD_CRIT, pmax / (V_REL * V_BRAKE)))


ARRS = (('(a) the LIMs hold the casing', dict(arr='hold')),
        ('(b) the LIMs do not answer the push', dict(arr='free')),
        ('(c) the LIMs brake the swing within 10 GW', brake(10e9)),
        ('(c) within 50 GW', brake(50e9)),
        ('(c) within 179 GW', brake(179e9)))


def day_launches(n=7, gap=GAP_T, **kw):
    return [heavy_kw(t0=T0 + i * gap, unload=600.0, **kw) for i in range(n)]


def part_f0():
    """Part A item 1: the arithmetic, and the casing as a whole by formula (U1)."""
    log = Log('partA1_arithmetic_and_formula.txt')
    la = _plan_la(heavy_kw())
    m, ms = la.m, la.m_sled
    log('Part A, item 1 (FORMULA). The design launch of the ring runs: %.0f t on the sled, %.1f MN up to %.0f m/s, then %.0f GW, release at %.0f m/s over the casing after %.1f s;'
        % (m / 1e3, la.thrust / 1e6, la.v1, la.power / 1e9, la.v_end, la.t_rel))
    log('the empty sled (%.0f t) is braked at the same power and stands after %.1f s.' % (ms / 1e3, la.t_stop))
    log('')
    log('The arithmetic of the brief:')
    log('   the cable passes the casing at %.1f m/s, so a LIM force F on the cable along its travel is a power F x %.1f m/s' % (V_REL, V_REL))
    log('   the limit of rounds 33 to 35, %.3f N/m: %.2f MN around the ring, %.0f GW, %.2f MW at each of %d sites (%.0f N a site)'
        % (CAP, CAP * CIRC / 1e6, CAP * CIRC * V_REL / 1e9, CAP * CIRC * V_REL / N_SITES / 1e6, N_SITES, CAP * CIRC / N_SITES))
    log('   the motor\'s %.1f MN passed to the cable: %.0f GW (the motor itself gives the sled %.1f MN x its speed, %.0f GW at most)' % (la.thrust / 1e6, la.thrust * V_REL / 1e9, la.thrust / 1e6, la.power / 1e9))
    imp, imp_b = m * la.v_end, ms * la.v_end
    log('   impulse of the launch %.3e N s, of the braking %.3e N s the other way, left over %.3e N s' % (imp, imp_b, imp - imp_b))
    log('   energy into the cable if the LIMs pass all of it: %.0f TJ in the launch, %.0f TJ back in the braking, %.0f TJ left in the cable' % (imp * V_REL / 1e12, imp_b * V_REL / 1e12, (imp - imp_b) * V_REL / 1e12))
    log('   the launch itself: %.0f TJ into the spacecraft, %.0f TJ into the sled (kinetic energy over the casing)' % (0.5 * la.m_craft * la.v_end**2 / 1e12, 0.5 * ms * la.v_end**2 / 1e12))
    mean = 7 * (imp - imp_b) / 86400.0
    log('   seven braked launches a day: mean push %.2f MN, which the LIMs pass with %.0f GW; the casing rests %.2f km along the ring on the reaction lines\' %.0f N/m' % (mean / 1e6, mean * V_REL / 1e9, mean / KR / 1e3, KR))
    log('   Section 11.6\'s 27 MN and 40 MN: %.0f GW and %.0f GW' % (27e6 * V_REL / 1e9, 40e6 * V_REL / 1e9))
    log('   the casing: %.3e kg, period on the reaction lines %.0f s (%.2f h), critical damping %.3e N s/m; %.2f m/s after the launch, %.2f m/s after the braking, if nothing holds it'
        % (M_CAS, 2 * math.pi * math.sqrt(M_CAS / KR), 2 * math.pi * math.sqrt(M_CAS / KR) / 3600.0, CD_CRIT, imp / M_CAS, (imp - imp_b) / M_CAS))
    log('   the cable: %.3e kg; %.4f m/s for the launch\'s impulse, %.4f m/s for what is left after the braking' % (M_CABLE * CIRC, imp / (M_CABLE * CIRC), (imp - imp_b) / (M_CABLE * CIRC)))
    log('')
    log('The casing as a whole along the ring, by formula U1 (shape 0 of the ring with the gap held, the push, the reaction lines, the LIMs). Lines\' brake on the mean radius 30 N s/m2.')
    cases = ARRS + (('(c) at the critical rate, no limit on the power (Section 11.6)', dict(arr='damp', pmax=None, cap=1e9)),
                    ('(c) at the critical rate, within 10 GW', dict(arr='damp', pmax=10e9)),
                    ('(c) within 10 GW, the casing started at its mean place', dict(brake(10e9), y0=7 * (la.m - la.m_sled) * la.v_end / 86400.0 / KR)),
                    ('(c) within 3 GW, started at its mean place', dict(brake(3e9), y0=7 * (la.m - la.m_sled) * la.v_end / 86400.0 / KR)),
                    ('(c) within 1 GW, started at its mean place', dict(brake(1e9), y0=7 * (la.m - la.m_sled) * la.v_end / 86400.0 / KR)),
                    ('(b) no LIMs, started at its mean place', dict(arr='free', y0=7 * (la.m - la.m_sled) * la.v_end / 86400.0 / KR)),
                    ('(a) with no limit on the LIMs', dict(arr='hold', cap=1e9)),
                    ('(a) without the reaction lines (round 35 Part F)', dict(arr='hold', kr=0.0)))
    hdr = '   %-62s %9s %8s %9s %9s %9s %10s %10s %9s %9s %9s' % ('', 'travel', 'speed', 'LIMs', 'draw', 'give', 'drawn', 'given', 'reaction', 'mean r', 'mean r')
    hd2 = '   %-62s %9s %8s %9s %9s %9s %10s %10s %9s %9s %9s' % ('', 'm', 'm/s', 'MN', 'GW', 'GW', 'TJ', 'TJ', 'lines MN', 'release', 'largest')
    log('One design launch with its braking, followed for 24 hours:')
    log(hdr)
    log(hd2)
    keep = {}
    for name, kw in cases:
        d = push_plan([la], 86400.0, **kw)
        f = plan_figures(d)
        i_rel = int(round(la.t_rel / d['h']))
        keep[name] = dict(d=dict(t=d['t'][::20], yk=d['yk'][::20], vk=d['vk'][::20], g=d['g'][::20], x=d['x'][::20]), f=f, x_rel=float(d['x'][i_rel]))
        log('   %-62s %9.1f %8.3f %9.2f %9.1f %9.1f %10.1f %10.1f %9.2f %+9.2f %+9.2f'
            % (name, f['travel'], f['speed'], f['f_max'] / 1e6, f['p_max'] / 1e9, -f['p_min'] / 1e9, f['e_drive'] / 1e12, f['e_back'] / 1e12, f['react'] / 1e6, d['x'][i_rel], f['x_max']))
    log('   (travel: the farthest the casing goes along the ring. LIMs: their largest force on the casing as a whole. draw, give: the largest power the LIMs take to drive the')
    log('    cable and the largest they give back when they brake it. mean r: what the push adds to the mean radius; the sled\'s outward pull adds its own +39 m at the release.)')
    log('')
    days = 10
    las = [r34.heavy(t0=i * GAP_T, **r35.LEAD) for i in range(7 * days)]
    log('Seven design launches a day for %d days (launches %.2f h apart, the casing\'s period on the lines %.1f h). Largest values on day 1 and on day %d:' % (days, GAP_T / 3600.0, 2 * math.pi * math.sqrt(M_CAS / KR) / 3600.0, days))
    log('   %-62s %19s %15s %15s %15s %17s %19s %15s' % ('', 'casing travel m', 'speed m/s', 'LIMs MN', 'draw / give GW', 'drawn / given TJ', 'reaction lines MN', 'mean r m'))
    for name, kw in cases:
        d = push_plan(las, days * 86400.0, **kw)
        a = plan_figures(d, 0.0, 86400.0)
        b = plan_figures(d, (days - 1) * 86400.0, days * 86400.0)
        t = d['t']
        mb = t >= (days - 1) * 86400.0
        keep[name]['day'] = dict(first=a, last=b, mean_last=float(d['yk'][mb].mean()), swing_last=float(d['yk'][mb].max() - d['yk'][mb].min()), x_last=float(d['x'][mb].mean()), vc_end=float(-np.sum(d['g']) * d['h'] / M_CABLE))
        log('   %-62s %8.0f / %8.0f %6.3f / %6.3f %6.2f / %6.2f %4.0f %4.0f/%4.0f %4.0f %7.0f %7.0f | %6.2f / %6.2f | %+7.1f / %+7.1f'
            % (name, a['travel'], b['travel'], a['speed'], b['speed'], a['f_max'] / 1e6, b['f_max'] / 1e6, a['p_max'] / 1e9, -a['p_min'] / 1e9, b['p_max'] / 1e9, -b['p_min'] / 1e9,
               b['e_drive'] / 1e12, b['e_back'] / 1e12, a['react'] / 1e6, b['react'] / 1e6, a['x_max'], b['x_max']))
        gain = float(-np.sum(d['g'][mb]) * d['h'] / M_CABLE)
        keep[name]['day']['gain_last'] = gain
        log('   %-62s on day %d the casing sits %.0f m along the ring on the average and swings over %.0f m; the LIMs have given the cable %+.4f m/s in all, %+.5f m/s on that day; mean radius %+.1f m on the average'
            % ('', days, keep[name]['day']['mean_last'], keep[name]['day']['swing_last'], keep[name]['day']['vc_end'], gain, keep[name]['day']['x_last']))
    save('partA1_results.pkl', keep)
    log.close()


# =====================================================================================
# The ring run's additions (SIM)
# =====================================================================================
class Push36:
    """Round 36's additions to round 35's ring run (par['push36']):
      arr       'hold', 'free' or 'damp' (see lim0); the LIMs' work for the ring's shapes (every
                shape of one wave and more) is the hold of rounds 33 to 35 in all three
      pmax, cd  for 'damp'
      kr        the reaction lines' spring on the casing as a whole (N/m)
      kr_local  True: every stretch of casing is held by its own reaction lines (the same spring, place by place)
      push      False: no motor push (the LIMs' records are still kept)
      plan      False: the push is not in the plan
      lines_known  True: the levitation is told what the holding lines pull
      no_stations (a, b) degrees: the line stations between these angles are missing
      carry     EA in N: the casing carries force along its own length with this stiffness
      zone_point  True: each of the zone's places pulls on one casing mass (default: spread over the masses beside it)
      zone_places  N: the zone's pull comes onto the casing at N even places (known to the bearing
                unless zone_known is False)"""

    def __init__(self, rg, di, law, lines, par):
        p = dict(par.get('push36') or {})
        self.arr, self.pmax, self.cd, self.kr = p.get('arr', 'hold'), p.get('pmax'), p.get('cd', CD_CRIT), p.get('kr', KR)
        lim = par['lim']
        self.k, self.c, self.cap = lim['k'], lim['c'], lim.get('cap', CAP)
        self.kr_local = p.get('kr_local', False)
        self.rg, self.nk = rg, rg.nk
        self.th0 = np.arctan2(rg.yk, rg.xk).copy()
        self.t0 = rg.t
        self.las = [L_['la'] for L_ in di.launches] if p.get('push', True) else []
        self.t_seen = None
        self.t_last = rg.t
        self.e = dict(net=0.0, drive=0.0, back=0.0, plate=0.0, hyst=0.0)
        self.now = dict(ds0=0.0, v0=0.0, f_net=0.0, push=0.0)
        self._reset()
        if p.get('carry'):
            # the casing carries force along its own length (round 32's joints that carry), with no force in it at this moment
            ddx, ddy = np.roll(rg.xk, -1) - rg.xk, np.roll(rg.yk, -1) - rg.yk
            self.ea, self.lk0 = float(p['carry']), np.sqrt(ddx * ddx + ddy * ddy)
        else:
            self.ea = None
        self.ten_max = 0.0
        rg.lim = self.lim
        base_hold = rg.hold

        def hold(r):
            fr, ft = base_hold(r)
            ds, sl = self.where(r)
            push = float(motor_push(self.las, r.t)[0]) if self.las else 0.0
            self.now['push'] = push
            if lines is not None:
                sp = lines.station_pull
                self.mx['st_max'] = max(self.mx['st_max'], float(sp.max()))
                self.mx['st_min'] = min(self.mx['st_min'], float(sp.min()))
            if self.ea is not None:
                ddx, ddy = np.roll(r.xk, -1) - r.xk, np.roll(r.yk, -1) - r.yk
                lk = np.sqrt(ddx * ddx + ddy * ddy)
                tk = self.ea / self.lk0 * (lk - self.lk0)
                self.ten_max = max(self.ten_max, float(np.abs(tk).max()))
                gx, gy = tk * ddx / lk, tk * ddy / lk
                fx, fy = gx - np.roll(gx, 1), gy - np.roll(gy, 1)
                rk_ = np.sqrt(r.xk * r.xk + r.yk * r.yk)
                ux, uy = r.xk / rk_, r.yk / rk_
                fr = fr + fx * ux + fy * uy
                ft = ft - fx * uy + fy * ux
            if self.kr_local:
                return fr, ft + (-push - self.kr * ds) / self.nk
            return fr, ft + (-push - self.kr * float(ds.mean())) / self.nk
        rg.hold = hold
        if p.get('lines_known') and lines is not None:
            # the controllers that command the lines tell the levitation what the lines pull (the pull of the step before)
            inner_update = di.update

            def update_known(r):
                fresh = r.t != di.t_cache
                inner_update(r)
                if fresh and getattr(r, 'f_lines', None) is not None:
                    law.f_plan = law.f_plan - r.f_lines / r.dlk
            di.update = update_known
        if self.las and p.get('plan', True):
            la0 = di.launches[0]['la']
            t_end = max(la.t0 + la.t_done for la in self.las) - la0.t0 + 3600.0 + par.get('t_after', 0.0)
            d = push_plan(self.las, t_end, c0=(par['lines'] or {}).get('c0', 30.0), arr=self.arr, k=self.k, c=self.c, cap=self.cap, cd=self.cd, pmax=self.pmax, kr=self.kr)
            di.launches[0]['plan'] = r35.WithDelta(di.launches[0]['plan'], d)
        if p.get('no_stations') and lines is not None:
            a, b = p['no_stations']
            ang = np.degrees(2 * math.pi * (lines.idx + 0.5) / self.nk)
            gone = ((ang >= a) & (ang < b)) if a <= b else ((ang >= a) | (ang < b))
            lines.wgt[lines.idx[gone]] = 0.0
            self.gone = int(gone.sum())
        if p.get('zone_places'):
            npl = int(p['zone_places'])
            place = (np.round((np.arange(npl) + 0.5) * self.nk / npl - 0.5).astype(int)) % self.nk
            seg = np.floor(np.arange(self.nk) * npl / self.nk).astype(int)
            known = p.get('zone_known', True)
            sm = r34.footprint(np.arange(self.nk // 2 + 1), self.nk, rg.r0, par.get('foot'))
            if p.get('zone_point'):
                sm = np.ones(self.nk // 2 + 1)                   # each place's pull on one casing mass
            base_update = di.update

            def update(r):
                fresh = r.t != di.t_cache
                base_update(r)
                if fresh:
                    lump = np.zeros(self.nk)
                    lump[place] = np.bincount(seg, weights=di.f_zone, minlength=npl)
                    lump = np.fft.irfft(np.fft.rfft(lump) * sm, self.nk)
                    diff = lump - di.f_zone
                    di.f_out = di.f_out + diff
                    di.f_zone = lump
                    if known:
                        law.f_plan = law.f_plan - diff / r.dlk
            di.update = update

    def _reset(self):
        self.mx = dict(f_net=0.0, p_drive=0.0, p_back=0.0, f_loc=0.0, v0=0.0, st_max=-1e30, st_min=1e30, slide_rel=0.0)

    def where(self, r):
        if r.t != self.t_seen or self._ds is None:
            self._ds = ((r._thk - self.th0 - OMEGA_E * (r.t - self.t0) + np.pi) % (2 * np.pi) - np.pi) * r.r0
            self._sl = r._tdk * r._rk - r.v_casing * r._rk / r.r0
            self.t_seen = r.t
        return self._ds, self._sl

    _ds = None

    def lim(self, r):
        ds, sl = self.where(r)
        r.lim_ds = ds
        raw = -self.k * ds - self.c * sl
        if self.arr == 'hold':
            f = raw
        else:
            f = raw - raw.mean()
            if self.arr == 'damp':
                g = -self.cd * float(sl.mean()) / CIRC
                if self.pmax:
                    lim = self.pmax / (V_REL * CIRC)
                    g = min(max(g, -lim), lim)
                f = f + g
        f = np.clip(f, -self.cap, self.cap)
        F = f * r.dlk
        net = float(F.sum())
        drive = float(F[F > 0].sum()) * V_REL
        back = float(-F[F < 0].sum()) * V_REL
        dt = r.t - self.t_last
        if dt > 0:
            self.e['net'] += net * V_REL * dt
            self.e['drive'] += drive * dt
            self.e['back'] += back * dt
            hp, hh = lim_heat(f)
            self.e['plate'] += float(hp.sum()) * r.dlk / 500.0 * dt
            self.e['hyst'] += float(hh.sum()) * r.dlk / 500.0 * dt
            self.t_last = r.t
        mx = self.mx
        mx['f_net'] = max(mx['f_net'], abs(net))
        mx['p_drive'] = max(mx['p_drive'], drive)
        mx['p_back'] = max(mx['p_back'], back)
        mx['f_loc'] = max(mx['f_loc'], float(np.abs(f).max()))
        mx['v0'] = max(mx['v0'], abs(float(sl.mean())))
        self.now.update(ds0=float(ds.mean()), v0=float(sl.mean()), f_net=net)
        mx['slide_rel'] = max(mx['slide_rel'], float(np.abs(ds - ds.mean()).max()))
        return F

    def record(self):
        mx, now = self.mx, self.now
        out = dict(ds0=now['ds0'], v0=now['v0'], v0_max=mx['v0'], f_net=now['f_net'], f_net_max=mx['f_net'], p_drive_max=mx['p_drive'], p_back_max=mx['p_back'],
                   f_loc_max=mx['f_loc'], e_net=self.e['net'], e_drive=self.e['drive'], e_back=self.e['back'], e_plate=self.e['plate'], e_hyst=self.e['hyst'], push=now['push'], f_react=-self.kr * now['ds0'], st_max=mx['st_max'], st_min=mx['st_min'], slide_rel=mx['slide_rel'], ten_casing=self.ten_max)
        self._reset()
        return out

    def finish(self):
        return dict(stations_gone=getattr(self, 'gone', 0))


def case36(push36=None, **kw):
    par = held35(**kw)
    par['hook'] = HOOK
    par['push36'] = dict(push36 or {})
    return par


def run36(log, cases, pkl):
    seen = set()
    for _, par in cases:
        key = repr(sorted((k, repr(v)) for k, v in r35.with_aligned_plan(par).items() if k in ('launches', 'loads', 'n', 'plan', 'foot', 'lim', 'lines', 'zone', 'ease')))
        if key not in seen:
            r35.prepare(par)
            seen.add(key)
    t0 = time.time()
    res = r35.pmap(r35.ring_case, [par for _, par in cases])
    save(pkl, [(name, r) for (name, _), r in zip(cases, res)])
    log('(%.0f min of computing: %s)' % ((time.time() - t0) / 60.0, ', '.join('%.0f' % (r['wall'] / 60.0) for r in res)))
    log('')
    return res


def span(r, key, a, b, f=np.max, absolute=True):
    m = (r['t'] > a + 1e-6) & (r['t'] <= b + 1e-6)
    if not m.any():
        return float('nan')
    v = r[key][m]
    return float(f(np.abs(v) if absolute else v))


def at(r, key, t):
    i = int(np.argmin(np.abs(r['t'] - t)))
    return r[key][i]


def launch_lines(log, name, r, a, rel, b, tension=True):
    """The figures of one launch of a run: a its start, rel its release, b the end of its span."""
    ok = '' if r['ok'] else '   STOPPED at %.0f s' % r['t_stop']
    log('   %s%s' % (name, ok))
    log('      gap error away from the sleds, mm (near them): launch up to 10 min before the release %.2f (%.2f) | around the release %.2f (%.2f) | after it %.2f (%.2f)'
        % (1e3 * span(r, 'gap_far', a, rel - 600), 1e3 * span(r, 'gap_near', a, rel - 600), 1e3 * span(r, 'gap_far', rel - 600, rel + 600), 1e3 * span(r, 'gap_near', rel - 600, rel + 600),
           1e3 * span(r, 'gap_far', rel + 600, b), 1e3 * span(r, 'gap_near', rel + 600, b)))
    log('      line stations %.3f MN | casing along the ring: farthest %.1f m, fastest %.3f m/s | reaction lines %.2f MN'
        % (span(r, 'fl', a, b) / 1e6, span(r, 'ds0', a, b), span(r, 'v0_max', a, b), span(r, 'f_react', a, b) / 1e6))
    m = (r['t'] > a) & (r['t'] <= b)
    e = {k: (r[k][m][-1] - r[k][m][0]) / 1e12 for k in ('e_net', 'e_drive', 'e_back')}
    floc = span(r, 'f_loc_max', a, b)
    log('      LIMs: on the casing as a whole up to %.2f MN | driving the cable up to %.1f GW, braking it up to %.1f GW (all sites added) | energy drawn %.1f TJ, given back %.1f TJ'
        % (span(r, 'f_net_max', a, b) / 1e6, span(r, 'p_drive_max', a, b) / 1e9, span(r, 'p_back_max', a, b) / 1e9, e['e_drive'], e['e_back']))
    log('      LIMs at one place: up to %.3f N/m, which is %.2f MW at a site' % (floc, floc * CIRC / N_SITES * V_REL / 1e6))
    if 'e_plate' in r:
        ep, eh = (r['e_plate'][m][-1] - r['e_plate'][m][0]), (r['e_hyst'][m][-1] - r['e_hyst'][m][0])
        log('      heat by the LIM model: reaction plates %.2f TJ (%.1f MJ at a site), cold windings %.3f TJ (%.2f MJ at a site), which takes %.1f TJ of compressor work'
            % (ep / 1e12, ep / N_SITES / 1e6, eh / 1e12, eh / N_SITES / 1e6, eh / COP_COLD / 1e12))
    c = r['modes']
    i = int(np.argmin(np.abs(r['t'] - rel)))
    ten = r['ten'][i] - r['tension0']
    log('      the ring at the release: mean radius %+.2f m (plan %+.2f), off-center %.2f m, oval %.2f m, 3 waves %.2f m | cable tension %+.1f MN (%+.4f%%)'
        % (c[i, 0], r['plan_modes'][i, 0], c[i, 1], c[i, 2], c[i, 3], ten / 1e6, 100 * ten / r['tension0']))
    return dict(gap_far=(span(r, 'gap_far', a, rel - 600), span(r, 'gap_far', rel - 600, rel + 600), span(r, 'gap_far', rel + 600, b)), fl=span(r, 'fl', a, b),
                mean_r=float(c[i, 0]), off=float(c[i, 1]), oval=float(c[i, 2]), ten=float(ten))


def part_a2(quick=False):
    """Part A item 2: one design launch in the three arrangements."""
    log = Log('partA2_one_launch_three_arrangements.txt')
    la = _plan_la(heavy_kw())
    tr = T0 + la.t_rel
    te = (T0 + 900.0) if quick else T0 + la.t_stop + 3600.0
    base = dict(launches=[heavy_kw()], t_end=te, windows=[(tr - 660.0, tr + 1260.0, 5.0)], rec=20.0)
    cases = [('no push along the ring (round 34 Part A)', case36(dict(push=False), **base)),
             ('(a) without the reaction lines (round 35 Part F)', case36(dict(arr='hold', kr=0.0), **base))]
    cases += [(name, case36(dict(kw), **base)) for name, kw in ARRS]
    if quick:
        cases = cases[1:4]
    log('Part A, item 2 (SIM, 720 masses): one design launch and the braking of its sled, followed until an hour after the sled stands. The motor\'s push is on the casing,')
    log('(push) / C on every meter. The reaction lines are a spring of %.0f N/m on the casing as a whole. The push is in the plan in every case. The LIMs\' work for the' % KR)
    log('ring\'s shapes is the hold of rounds 33 to 35 in every case (spring 0.1 N/m2, brake 69 N s/m2, inside %.3f N/m at every place).' % CAP)
    res = run36(log, cases, 'partA2_results.pkl')
    for (name, _), r in zip(cases, res):
        launch_lines(log, name, r, T0, tr, r['t'][-1])
        log('')
    log.close()


def part_a3(quick=False):
    """Part A: what the LIMs' work for the ring's shapes costs, and a weaker hold."""
    log = Log('partA3_the_hold_for_the_shapes.txt')
    la = _plan_la(heavy_kw())
    tr = T0 + la.t_rel
    te = (T0 + 900.0) if quick else T0 + la.t_stop + 3600.0
    base = dict(launches=[heavy_kw()], t_end=te, windows=[(tr - 660.0, tr + 1260.0, 5.0)], rec=20.0)
    cases = [('hold for the shapes at a tenth (0.01 N/m2, 6.9 N s/m2)', case36(dict(BEST), lim=dict(k=0.01, c=6.9), **base)),
             ('at a hundredth', case36(dict(BEST), lim=dict(k=0.001, c=0.69), **base)),
             ('at a hundredth, every stretch of casing on its own reaction lines', case36(dict(BEST, kr_local=True), lim=dict(k=0.001, c=0.69), **base)),
             ('at a tenth, the LIMs allowed 5 N/m', case36(dict(BEST), lim=dict(k=0.01, c=6.9, cap=5.0), **base))]
    if quick:
        cases = cases[1:3]
    log('Part A (SIM, 720 masses): the design launch in arrangement (c) within 10 GW, with the LIMs\' hold of every stretch of casing at its place (the work for the ring\'s')
    log('shapes) made weaker. Rounds 33 to 35 and Part A item 2 have it at 0.1 N/m2 and 69 N s/m2.')
    res = run36(log, cases, 'partA3_results.pkl')
    for (name, _), r in zip(cases, res):
        launch_lines(log, name, r, T0, tr, r['t'][-1])
        log('      a stretch of casing slides up to %.1f m from the place of the casing as a whole' % float(r['slide_rel'].max()) if 'slide_rel' in r else '')
        log('')
    log.close()


def part_a4(quick=False):
    """Part A: the casing carries force along its own length, in place of the LIMs' hold for the shapes."""
    log = Log('partA4_a_casing_that_carries.txt')
    la = _plan_la(heavy_kw())
    tr = T0 + la.t_rel
    te = (T0 + 900.0) if quick else T0 + la.t_stop + 3600.0
    base = dict(launches=[heavy_kw()], t_end=te, windows=[(tr - 660.0, tr + 1260.0, 5.0)], rec=20.0)
    cases = [('casing carries (EA 1e11 N), LIMs\' hold for the shapes as in item 2', case36(dict(BEST, carry=1e11), **base)),
             ('casing carries (EA 1e11 N), hold at a tenth', case36(dict(BEST, carry=1e11), lim=dict(k=0.01, c=6.9), **base)),
             ('casing carries (EA 1e11 N), hold at a hundredth', case36(dict(BEST, carry=1e11), lim=dict(k=0.001, c=0.69), **base)),
             ('casing carries (EA 1e10 N), hold at a hundredth', case36(dict(BEST, carry=1e10), lim=dict(k=0.001, c=0.69), **base))]
    if quick:
        cases = cases[1:3]
    log('Part A (SIM, 720 masses): the design launch in arrangement (c) within 10 GW, with a casing that carries force along its own length (springs between neighboring')
    log('casing masses, with no force in them when the launch starts). The plan is unchanged: it is worked out for a casing that carries nothing along itself.')
    res = run36(log, cases, 'partA4_results.pkl')
    for (name, _), r in zip(cases, res):
        launch_lines(log, name, r, T0, tr, r['t'][-1])
        log('      a stretch of casing slides up to %.1f m from the place of the casing as a whole' % float(r['slide_rel'].max()) if 'slide_rel' in r else '')
        log('      largest force carried along the casing %.2f MN' % (float(np.max(r['ten_casing'])) / 1e6))
        log('')
    log.close()


def part_a2d(quick=False):
    """Part A item 2: a day of seven design launches in the three arrangements."""
    log = Log('partA2d_a_day_three_arrangements.txt')
    n_l = 2 if quick else 7
    la = _plan_la(heavy_kw(unload=600.0))

    def day(p36):
        p = case36(p36, launches=day_launches(n_l), loads=[dict(d, t0=9000.0) for d in r34.SIX], t_after=3600.0, lines=dict(delay=40.8, c0=70.0), rec=20.0)
        if quick:
            p['t_end'] = T0 + 900.0
        return p
    cases = [('no push along the ring', day(dict(push=False)))] + [(name, day(dict(kw))) for name, kw in ARRS]
    if quick:
        cases = cases[1:3]
    log('Part A, item 2 (SIM, 720 masses): the day of round 35 Part E with %d design launches %.2f h apart, six spacecraft of 5,000 t standing, lines 40.8 s late,' % (n_l, GAP_T / 3600.0))
    log('brake on the mean radius 70 N s/m2. The push of every launch and of every braking is on the casing and in the plan.')
    res = run36(log, cases, 'partA2d_results.pkl')
    for (name, _), r in zip(cases, res):
        log('   ==== %s' % name)
        for i in range(n_l):
            a, rel, b = T0 + i * GAP_T, T0 + i * GAP_T + la.t_rel, T0 + (i + 1) * GAP_T
            if r['t'][-1] > rel:
                launch_lines(log, 'launch %d' % (i + 1), r, a, rel, min(b, r['t'][-1]))
        m = r['t'] > T0
        log('      the whole day: casing along the ring %.1f to %.1f m | LIMs drive up to %.1f GW, brake up to %.1f GW | drawn %.1f TJ, given back %.1f TJ | mean radius off its plan up to %.2f m'
            % (r['ds0'][m].min(), r['ds0'][m].max(), r['p_drive_max'][m].max() / 1e9, r['p_back_max'][m].max() / 1e9, (r['e_drive'][m][-1] - r['e_drive'][m][0]) / 1e12,
               (r['e_back'][m][-1] - r['e_back'][m][0]) / 1e12, np.abs(r['modes'][m, 0] - r['plan_modes'][m, 0]).max()))
        log('')
    log.close()


# =====================================================================================
# Part B: how many stations of vertical lines (SIM)
# =====================================================================================
BEST = brake(10e9)                          # the arrangement of Part A that the later parts carry (set after Part A)


def day_case(n, n_l, lines=None, p36=None, gap=GAP_T, loads=None, **kw):
    """The day of round 35 Part E on a ring of n masses with n_l launches."""
    p = case36(dict(BEST, **(p36 or {})), launches=day_launches(n_l, gap=gap), loads=[dict(d, t0=9000.0) for d in r34.SIX] if loads is None else loads, t_after=3600.0,
               lines=dict(dict(delay=40.8, c0=70.0), **(lines or {})), rec=20.0, n=n, **kw)
    if n > 720:
        p['plan'] = dict(nmax=500)
    return p


def day_table(log, cases, res, n_l):
    la = _plan_la(heavy_kw(unload=600.0))
    out = {}
    for (name, _), r in zip(cases, res):
        t_ = r['t']
        log('   %s%s' % (name, '' if r['ok'] else '   STOPPED at %.0f s' % r['t_stop']))
        log('      launch | gap error away from the sleds, mm (near them): launch up to 10 min before its release | around its release | from then to the next start | line stations MN | swing of a station\'s pull MN | mean radius off its plan m')
        worst = 0.0
        starts = [L_['t0'] for L_ in r['par']['launches']]
        gap = (starts[1] - starts[0]) if len(starts) > 1 else GAP_T
        for i in range(n_l):
            a, rel, b = T0 + i * gap, T0 + i * gap + la.t_rel, T0 + (i + 1) * gap
            cells = []
            for x, y in ((a, rel - 600.0), (rel - 600.0, rel + 600.0), (rel + 600.0, b)):
                m = (t_ > x) & (t_ <= y)
                cells.append('%7.2f (%5.2f)' % (1e3 * r['gap_far'][m].max(), 1e3 * r['gap_near'][m].max()) if m.any() else '      -')
            m = (t_ > a) & (t_ <= b)
            if m.any():
                worst = max(worst, 1e3 * r['gap_far'][m].max())
                log('      %d   %s | %7.3f | %7.3f | %.3f' % (i + 1, ' | '.join(cells), r['fl'][m].max() / 1e6, (r['st_max'][m].max() - r['st_min'][m].min()) / 1e6 if 'st_max' in r else float('nan'),
                                                            np.abs(r['modes'][m, 0] - r['plan_modes'][m, 0]).max()))
        m = t_ > T0 + gap
        log('      largest gap error away from the sleds: %.2f mm in all, %.2f mm from the second launch on%s' % (worst, 1e3 * r['gap_far'][m].max() if m.any() else float('nan'),
                                                                                                     (' | %d stations missing' % r['stations_gone']) if r.get('stations_gone') else ''))
        out[name] = worst
    return out


def part_b(tag, n, n_l, sets, quick=False):
    log = Log('partB%s_stations.txt' % tag)
    cases = []
    for s_ in sets:
        kw = dict(s_[3]) if len(s_) > 3 else {}
        if kw.get('zone') == 'book':
            hv = classes()[-1]
            kw['zone'] = 8 * hv['D'] * X_BOOK / hv['F']       # the book's launch lines in the heaviest launch (Part C)
        if kw.get('snaps') == 'releases':
            tr_ = _plan_la(heavy_kw(unload=600.0)).t_rel
            kw['snaps'] = tuple(T0 + i * kw.get('gap', GAP_T) + tr_ + x for i in range(n_l) for x in (-60.0, 30.0, 60.0, 120.0, 300.0, 600.0))
        cases.append((s_[0], day_case(n, n_l, lines=s_[1], p36=s_[2], **kw)))
    if quick:
        cases = cases[:2]
        for _, p in cases:
            p['t_end'] = T0 + 600.0
    log('Part B (SIM): the day of round 35 Part E on the ring of %d masses with %d design launches %.2f h apart, six spacecraft standing, the motor\'s push on the casing and' % (n, n_l, GAP_T / 3600.0))
    log('in the plan (arrangement: %s), brake on the mean radius 70 N s/m2. Lines 40.8 s late unless said.' % BEST)
    res = run36(log, cases, 'partB%s_results.pkl' % tag)
    day_table(log, cases, res, 1 if quick else n_l)
    log.close()


B_SETS = {
    # the first look, on 1,440 masses: what the gap error of a day comes from
    '1': (1440, 3, [('48 stations', dict(stations=48), None), ('192 stations', dict(stations=192), None),
                    ('48 stations, the lines not late', dict(stations=48, delay=0.0), None),
                    ('48 stations, the levitation told what the lines pull', dict(stations=48), dict(lines_known=True)),
                    ('96 stations', dict(stations=96), None), ('384 stations', dict(stations=384), None),
                    ('48 stations, each pull spread over 370 km', dict(stations=48, spread=370e3), None),
                    ('192 stations, the levitation told what the lines pull', dict(stations=192), dict(lines_known=True))]),
    # the finer ring: how much of what is left with 96 stations and more is the ring's spacing
    '2': (2880, 3, [('96 stations', dict(stations=96), None), ('192 stations', dict(stations=192), None)]),
    # a whole day of seven launches
    '3': (1440, 7, [('96 stations', dict(stations=96), None)]),
    # a quarter of the stations missing, around the place of release (the release is at 0 degrees)
    '4': (1440, 3, [('96 stations, none from 315 to 45 degrees (the release is at 0)', dict(stations=96), dict(no_stations=(315.0, 45.0)))]),
    # between 48 and 96
    '5': (1440, 3, [('72 stations', dict(stations=72), None)]),
    # the launch lines of Part C in the day, and the holding work done at the launch lines' places
    '8': (1440, 3, [('launch lines in a zone of 31,500 km, and 96 stations', dict(stations=96), None, dict(zone='book')),
                    ('launch lines in a zone of 31,500 km, and the stations\' work at every mass (31 km apart)', dict(stations=1440), None, dict(zone='book'))]),
    '56': (1440, 3, [('72 stations', dict(stations=72), None), ('96 stations, none from 135 to 225 degrees (far from the release)', dict(stations=96), dict(no_stations=(135.0, 225.0)))]),
    # what the later releases' gap error comes from: launches twice as far apart, and no spacecraft standing
    '9': (1440, 2, [('96 stations, the two launches 6.86 h apart', dict(stations=96), None, dict(gap=2 * GAP_T)),
                    ('96 stations, launches 3.43 h apart, no spacecraft standing', dict(stations=96), None, dict(loads=[]))]),
    # the same two launches with pictures of the gap around the ring at both releases
    '10': (1440, 2, [('96 stations, with pictures at the releases', dict(stations=96), None, dict(snaps='releases'))]),
    # the launches 12,340 s apart, so that every launch starts on the plan's own time grid (86,400 / 7 s does not)
    '11': (1440, 7, [('96 stations, launches 12,340 s apart', dict(stations=96), None, dict(gap=12340.0))]),
    '12': (2880, 3, [('96 stations, launches 12,340 s apart', dict(stations=96), None, dict(gap=12340.0))]),
    '13': (1440, 2, [('96 stations, launches 12,340 s apart', dict(stations=96), None, dict(gap=12340.0))]),
    '14': (1440, 3, [('48 stations, launches 12,340 s apart', dict(stations=48), None, dict(gap=12340.0)),
                     ('72 stations, launches 12,340 s apart', dict(stations=72), None, dict(gap=12340.0))]),
    '6': (1440, 3, [('96 stations, none from 135 to 225 degrees (far from the release)', dict(stations=96), dict(no_stations=(135.0, 225.0)))]),
}


def part_b1(quick=False):
    part_b('1', *B_SETS['1'], quick=quick)


# =====================================================================================
# Part C: the launch lines at 30 m (FORMULA U3, SIM)
# =====================================================================================
X_BOOK = 30.0                                # m, the movement the book's launch lines allow in the heaviest launch
KG_PER_N = 0.151                             # kg of tapered line for each N of swing (round 35, T6)


def classes():
    """The six launches of Table 10.1 from lsm_simulation.py (round 35's md_launch): name, speed over the casing, mass, pull at release, D."""
    out = []
    for name, vs in r35.CLASSES:
        md = r35.md_launch(vs)
        V = md['v']
        F = md['mass'] * ((V + V_CASING) ** 2 / R_RING - G_RING)
        out.append(dict(name=name, V=V, mass=md['mass'], F=F, D=r35.stiff(V), minutes=md['minutes']))
    return out


def zone_shape(v, F, Z, edge=0.0, nmax=300, npts=2880):
    """The casing's movement around the ring (m, outward positive) for the sled's pull F (N) at the angle 0, travelling at v over the
    casing, with an even pull down of F / Z over the length Z centered on the sled (edge: each end of the zone rises over this length).
    Every shape of one wave and more, each with its own answer to a push that travels at v (r34.quasi_steady); the mean radius is not
    moved, because the lines pull down as hard as the sled pulls out."""
    th = 2 * math.pi * np.arange(npts) / npts
    u = np.zeros(npts)
    for n in range(1, nmax + 1):
        q = r34.quasi_steady(v, F, n)
        fac = 1.0
        if Z:
            x = 0.5 * n * Z / R_RING
            fac = np.sin(x) / x
            if edge:
                y = 0.5 * n * edge / R_RING
                fac *= np.sin(y) / y
            fac = 1.0 - fac
        u += (q * fac * np.exp(-1j * n * th)).real
    return th, u


def part_c0():
    """Part C items 2 and 3 by formula, and the reels."""
    log = Log('partC0_launch_lines_formula.txt')
    cl = classes()
    hv = cl[-1]
    Z30 = 8 * hv['D'] * X_BOOK / hv['F']
    p0 = hv['F'] / Z30
    tl = r35.taper_line()
    k15 = r34.A_15MM / tl['a_top']
    log('Part C (FORMULA). The book\'s launch lines: the cargo launch at %.0f m/s over the casing held within %.0f m. Pull at the release %.1f MN, D = %.4e N,' % (hv['V'], X_BOOK, hv['F'] / 1e6, hv['D']))
    log('zone 8 D X / F = %.0f km (%.1f%% of the ring; 8 D / F = %.0f km for each meter), %.2f N on each meter of ring, %.2f kg/m of tapered line at %.4f kg/N,' % (Z30 / 1e3, 100 * Z30 / CIRC, 8 * hv['D'] / hv['F'] / 1e3, p0, p0 * tl['kg'], tl['kg']))
    log('%.0f lines of the trolley size (swing %.3f MN each), one every %.1f km. At %.0f m/s the sled laps the ring in %.1f min and a place is in the zone for %.1f min.'
        % (p0 * CIRC / k15, k15 / 1e6, k15 / p0 / 1e3, hv['V'], CIRC / hv['V'] / 60.0, Z30 / hv['V'] / 60.0))
    log('')
    log('Item 2. The formula F Z / (8 D) is for a straight stretch with the zone short beside the ring. On the ring (U3: every shape with its own answer to a push that travels with the sled):')
    log('   %-34s %9s %9s | %9s %9s %9s %9s %9s | %12s' % ('', 'zone km', 'of ring', 'F Z/(8D)', 'at sled', 'outward', 'inward', 'no lines', 'off-center'))
    keep = {}
    for c in cl:
        Z = c['F'] / p0
        th, u = zone_shape(c['V'], c['F'], Z)
        th, u0 = zone_shape(c['V'], c['F'], 0.0)
        q1 = abs(r34.quasi_steady(c['V'], c['F'], 1))
        x1 = 0.5 * Z / R_RING
        keep[c['name']] = dict(Z=Z, u=u, u0=u0, straight=c['F'] * Z / (8 * c['D']))
        log('   %-34s %9.0f %8.1f%% | %9.2f %9.2f %9.2f %9.2f %9.2f | %5.2f of %5.2f'
            % (c['name'], Z / 1e3, 100 * Z / CIRC, c['F'] * Z / (8 * c['D']), u[0], u.max(), u.min(), np.abs(u0).max(), q1 * (1 - math.sin(x1) / x1), q1))
    log('   (m. zone: the length over which the book\'s lines, pulling %.1f N/m, take the whole pull. at sled, outward, inward: the casing\'s movement at the sled and its largest' % p0)
    log('    either way around the ring, with the lines. no lines: the largest without them, the mean radius left out. off-center: how much of the one-wave shape the lines leave.)')
    log('')
    log('   The heaviest launch with other zones (the same total pull):')
    for Z, edge, name in ((Z30, 0.0, 'the book\'s zone, even'), (Z30, 1224e3, 'ends that rise over 1,224 km (41 s)'), (Z30, 3000e3, 'ends that rise over 3,000 km (100 s)'),
                          (0.5 * Z30, 0.5 * Z30, 'a triangle of the same length (twice the pull at the sled)'), (CIRC, 0.0, 'the whole ring, even'), (0.5 * Z30, 0.0, 'half the zone (twice the line)')):
        th, u = zone_shape(hv['V'], hv['F'], Z, edge)
        log('      %-58s zone %6.0f km, %6.1f N/m at most: at the sled %+7.2f m, largest outward %+7.2f m, inward %+7.2f m' % (name, (Z + edge) / 1e3, hv['F'] / Z, u[0], u.max(), u.min()))
    log('')
    log('Item 1, the reels (FORMULA T6, T7). A slow tapered line takes in %.2f km at its top for its whole swing, and with the line eased its weight hangs %.3f N on the casing for each N of swing:' % (tl['reel'] / 1e3, tl['stand']))
    log('   the eased launch lines hang %.1f N on each meter of ring (%.2f GN around the ring; the casing weighs 95.0 kN/m), against the %.1f N/m they pull at the release.' % (tl['stand'] * p0, tl['stand'] * p0 * CIRC / 1e9, p0))
    for edge in (1224e3, 3000e3, 0.5 * Z30):
        dt_ = edge / hv['V']
        sp = tl['reel'] / dt_
        log('   pull that rises over %5.0f km of zone (%4.0f s at the release speed): the reel runs at %5.1f m/s; a line\'s reel peaks at %.1f MW; all the lines that are changing their pull, %.1f GW'
            % (edge / 1e3, dt_, sp, k15 * sp / 1e6, 2 * (p0 * edge) * sp / 2 / 1e9))
    log('   (a line\'s pull cannot change faster than the 41 s a wave takes down the line. At the release the spacecraft\'s share of the pull, %.0f of %.0f MN, goes at once.)'
        % (5.0e6 * ((hv['V'] + V_CASING) ** 2 / R_RING - G_RING) / 1e6, hv['F'] / 1e6))
    log('')
    log('Item 3. Table 11.4\'s last column by the straight formula and on the ring:')
    log('   %-34s %10s %12s %14s %12s %12s' % ('', 'pull MN', 'line for 1 m', 'book column m', 'F Z/(8 D) m', 'on the ring m'))
    for c in cl:
        per1 = c['F'] ** 2 / (8 * c['D']) * tl['kg']
        k_ = keep[c['name']]
        log('   %-34s %10.1f %12.2f %14.2f %12.2f %12.2f' % (c['name'], c['F'] / 1e6, per1, per1 / (p0 * tl['kg']), k_['straight'], max(k_['u'].max(), -k_['u'].min())))
    save('partC0_results.pkl', dict(keep=keep, Z30=Z30, p0=p0, classes=cl))
    log.close()


def part_c1(quick=False, which='1'):
    """Part C items 1, 3 and 4 on the ring."""
    log = Log('partC1_launch_lines_on_the_ring.txt' if which == '1' else 'partC2_launch_lines_at_single_places.txt')
    cl = classes()
    hv, cr = cl[-1], cl[-2]
    Z30 = 8 * hv['D'] * X_BOOK / hv['F']
    p0 = hv['F'] / Z30
    la = _plan_la(heavy_kw())
    tr = T0 + la.t_rel
    ld_c = dict(kind='crewed', ang0=0.0, t0=T0, **r35.LEAD)
    lc = _plan_la(ld_c)
    Fc = lc.m * ((lc.v_end + V_CASING) ** 2 / R_RING - G_RING)
    Zc = Fc / p0
    ln = dict(delay=40.8, c0=70.0)

    def hvy(n=720, **kw):
        p = case36(dict(BEST, **kw.pop('p36', {})), launches=[heavy_kw()], t_end=(T0 + 600.0) if quick else T0 + la.t_stop + 3600.0, windows=[(tr - 660.0, tr + 1260.0, 5.0)], rec=20.0, lines=ln, n=n, snaps=(tr - 600.0, tr - 5.0), **kw)
        if n > 720:
            p['plan'] = dict(nmax=500)
        return p
    crew = dict(launches=[ld_c], t_end=(T0 + 600.0) if quick else T0 + lc.t_stop + 3600.0, windows=[(T0 + lc.t_rel - 660.0, T0 + lc.t_rel + 1260.0, 5.0)], rec=20.0, lines=ln, snaps=(T0 + lc.t_rel - 600.0, T0 + lc.t_rel - 5.0))
    cases = [('cargo launch at 30 km/s, no launch lines', hvy(), la),
             ('cargo launch, launch lines in a zone of %.0f km' % (Z30 / 1e3), hvy(zone=Z30), la),
             ('the same on 1,440 masses', hvy(n=1440, zone=Z30), la),
             ('cargo launch, the zone\'s pull at 96 places', hvy(zone=Z30, p36=dict(zone_places=96)), la),
             ('cargo launch, the zone\'s pull at 48 places', hvy(zone=Z30, p36=dict(zone_places=48)), la),
             ('cargo launch, the zone\'s pull at 24 places', hvy(zone=Z30, p36=dict(zone_places=24)), la),
             ('at 48 places, the levitation not told of them', hvy(zone=Z30, p36=dict(zone_places=48, zone_known=False)), la),
             ('crewed limit, no launch lines', case36(dict(BEST), **crew), lc),
             ('crewed limit, the same lines: a zone of %.0f km' % (Zc / 1e3), case36(dict(BEST), zone=Zc, **crew), lc)]
    if which == '2':
        # the zone's pull at single casing masses of the ring of 1,440 masses, with nothing spread between them
        cases = [('cargo launch on 1,440 masses, the zone\'s pull at every mass (31 km apart)', hvy(n=1440, zone=Z30), la)]
        cases += [('the zone\'s pull at %d single places, %.0f km apart' % (k_, CIRC / k_ / 1e3), hvy(n=1440, zone=Z30, p36=dict(zone_places=k_, zone_point=True)), la) for k_ in (720, 360, 180)]
        if quick:
            cases = cases[1:3]
    elif quick:
        cases = [cases[1], cases[4]]
    log('Part C (SIM, 720 masses unless said): launch lines that pull down with the sled\'s whole outward pull, evenly over a zone centered on the sled. The book\'s lines pull %.1f N/m' % p0)
    log('at most. Motor\'s push on the casing and in the plan (%s). Holding lines at 48 stations, 40.8 s late, brake on the mean radius 70 N s/m2.' % BEST)
    res = run36(log, [(c[0], c[1]) for c in cases], 'partC%s_results.pkl' % which)
    for (name, par, l_), r in zip(cases, res):
        rel = T0 + l_.t_rel
        launch_lines(log, name, r, T0, rel, r['t'][-1])
        m = (r['t'] > T0) & (r['t'] <= rel + 60.0)
        c = r['modes']
        i = int(np.argmin(np.abs(r['t'] - rel)))
        log('      shapes at the release, m: ' + ' '.join('%d: %.2f' % (j, c[i, j]) for j in range(c.shape[1])))
        log('      largest through the launch, m: mean radius %+.2f to %+.2f | ' % (c[m, 0].min(), c[m, 0].max()) + ' '.join('%d: %.2f' % (j, c[m, j].max()) for j in range(1, c.shape[1])))
        log('      zone\'s pull at most %.1f N/m | casing off its plan %.1f mm' % (r['fzone'][m].max() / (CIRC / r['nk']), 1e3 * r['dep_far'][m].max()))
        s = r['snaps']
        for ts_ in sorted(s):
            u = s[ts_]['u']
            log('      at %+.0f s from the release: casing %.2f to %+.2f m from the design circle; less the mean %.2f to %+.2f m' % (ts_ - rel, u.min(), u.max(), (u - u.mean()).min(), (u - u.mean()).max()))
        log('')
    log.close()


def part_a2s(quick=False):
    """Part A item 2 (FORMULA U1): the casing's swing on the reaction lines against the time between design launches."""
    log = Log('partA2s_launch_spacing_formula.txt')
    period = 2 * math.pi * math.sqrt(M_CASING * CIRC / KR)
    days = 2 if quick else 15
    log('Part A, item 2 (FORMULA U1): design launches at even times, each with its sled braked. The casing as a whole on the reaction lines (%.0f N/m, own period %.2f h).' % (KR, period / 3600.0))
    log('Casing\'s place along the ring (km, plus is westward, as in push_plan; the ring runs count eastward as plus) and its largest speed, on days 1, 5, 10 and 15.')
    for gh in (GAP_T / 3600.0, period / 7200.0, 8.0, 9.6, 10.2, period / 3600.0, 11.0, 12.0):
        gap = gh * 3600.0
        las = [r34.heavy(t0=i * gap, **r35.LEAD) for i in range(int((days + 1) * 86400.0 / gap) + 1)]
        log('   launches %.2f h apart' % gh)
        for name, kw in (('(b) the LIMs do nothing', dict(arr='free')), ('(c) brake within 10 GW', BEST), ('(c) within 50 GW', brake(50e9)), ('(c) within 179 GW', brake(179e9))):
            d = push_plan(las, days * 86400.0, **kw)
            t, y = d['t'], d['yk']
            out = []
            for a_ in (0, 4, 9, 14):
                m = (t >= a_ * 86400.0) & (t < (a_ + 1) * 86400.0)
                if m.any():
                    out.append('day %d: %.2f to %.2f km, %.2f m/s' % (a_ + 1, y[m].min() / 1e3, y[m].max() / 1e3, np.abs(d['vk'][m]).max()))
            log('      %-24s %s' % (name, ' | '.join(out)))
    log.close()


def part_b10p(quick=False):
    """Part B item 2: where the gap error sits around the ring at the two releases (reads the pictures of part B10)."""
    log = Log('partB10_pictures.txt')
    name, r = load('partB10_results.pkl')[0]
    nk, tr = r['nk'], _plan_la(heavy_kw(unload=600.0)).t_rel
    ang = (np.arange(nk) + 0.5) * 360.0 / nk
    log('Part B, item 2 (SIM, from the run of part B10: %s): the gap error around the ring at the two releases. The release is at 0 degrees; the sled goes toward larger angles.' % name)
    for ts_ in sorted(r['snaps']):
        g = np.asarray(r['snaps'][ts_]['gap'])
        i = 0 if ts_ < T0 + GAP_T else 1
        G = np.abs(np.fft.rfft(g)) / nk * 2
        P = G ** 2
        j = int(np.argmax(np.abs(g)))
        log('   launch %d, %+4.0f s from its release (to the nearest record): largest %.2f mm at %.1f degrees | around the ring (rms) %.2f mm | share of it in shapes of 1 to 12 waves %.0f%%, 13 to 50 %.0f%%, 51 to 200 %.0f%%, more %.0f%%'
            % (i + 1, ts_ - (T0 + i * GAP_T + tr), 1e3 * np.abs(g).max(), ang[j], 1e3 * g.std(), *(100 * P[a_:b_].sum() / P[1:].sum() for a_, b_ in ((1, 13), (13, 51), (51, 201), (201, nk // 2 + 1)))))
    log.close()


def _b(tag):
    def run(quick=False):
        if os.path.exists(os.path.join(LOGS, '_skip_B%s' % tag)):      # this part's cases were run under another name
            return
        part_b(tag, *B_SETS[tag], quick=quick)
    return run


PARTS = {'A2s': part_a2s, 'B10p': part_b10p, 'B2': _b('2'), 'B3': _b('3'), 'B4': _b('4'), 'B5': _b('5'), 'B6': _b('6'), 'B14': _b('14'), 'B11': _b('11'), 'B12': _b('12'), 'B13': _b('13'), 'B10': _b('10'), 'B9': _b('9'), 'B56': _b('56'), 'B8': _b('8'), 'F0': part_f0, 'A2': part_a2, 'A2d': part_a2d, 'A3': part_a3, 'A4': part_a4, 'B1': part_b1, 'C0': part_c0, 'C1': part_c1, 'C2': lambda quick=False: part_c1(quick=quick, which='2')}

if __name__ == '__main__':
    args = [a for a in sys.argv[1:] if not a.startswith('--')]
    quick = '--quick' in sys.argv
    for a in args:
        if a in ('F0', 'C0'):
            PARTS[a]()
        else:
            PARTS[a](quick=quick)
