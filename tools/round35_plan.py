"""Round 35: the gap at the sled with the plan, the release, and a launch that does not
go to plan (2026-12-12).

The models are the particle models of round 32 (round32_sim.py) with the arrangement of
round 33 (round33_factory.py) and the planned movement of round 34 (round34_launch.py).
New in this round:

  pair        the planned movement of round 34's S2 written for a straight stretch
              (derivations T1 to T3): the cable and the casing moving together under a
              push that travels, and under a push that changes at a known moment.
  pass_case   the fine straight model (20 m masses, the real bearing stiffness, the 10 km
              sled with the spacecraft on its last 124 m) with that movement as the
              reference of the law and the commanded support of round 34's S3.
  ring        round 34's ring runs with a release that falls on the plan's time grid, a
              release that was not planned, and a plan that is corrected as the launch goes.
  lines       the tapered line that carries its own weight and a swing of pull (T6).

Each part writes a log under runs/round35_logs/.

    python tools/round35_plan.py A1 ...   (see the list at the bottom)

Nothing here comes from rounds 26 to 31 or from the launch loop literature.
Book: Orbital Ring Engineering, Volume I (report only, nothing is written to the book).
"""
from __future__ import annotations

import math
import os
import pickle
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from round32_sim import (CIRC, EA_CABLE, G_NET, G_RING, GM, M_CABLE, M_CASING, R_RING,  # noqa: E402
                         T_BOOK, V_CABLE, V_CASING, V_ORBIT, V_REL, FollowFine, Stretch)
import round33_factory as r33  # noqa: E402
import round34_launch as r34  # noqa: E402
from round33_factory import CRAFT_KG, CRAFT_LEN, SLED_KGM, SLED_LEN  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
LOGS = os.path.join(os.environ.get('ORBITAL_RING_OUT', os.path.join(ROOT, 'runs')), 'round35_logs')
FIGS = os.path.join(ROOT, 'docs', 'round35_figures')
os.makedirs(LOGS, exist_ok=True)
os.makedirs(FIGS, exist_ok=True)
NPROC = int(os.environ.get('R35_NPROC', '2'))      # on this machine three runs side by side are slower in all than two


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


def pmap(func, jobs):
    from multiprocessing import Pool
    if len(jobs) == 1 or NPROC == 1:
        return [func(j) for j in jobs]
    with Pool(min(NPROC, len(jobs))) as pool:
        return pool.map(func, jobs, chunksize=1)


# =====================================================================================
# The cable and the casing as a pair on a straight stretch (FORMULA, derivations T1)
# =====================================================================================
M_PAIR = M_CABLE + M_CASING
A_PAIR = M_CABLE * V_REL / M_PAIR                                                   # 7,928 m/s: the pair's motions travel with the cable at this speed
B_PAIR = math.sqrt(M_CABLE * M_CASING * V_REL**2 - M_PAIR * T_BOOK) / M_PAIR       # 1,172 m/s: and grow or die at this speed times the wavenumber
MK_CRIT = M_CABLE * T_BOOK / (M_CABLE * V_REL**2 - T_BOOK)                          # 9,530 kg/m: a casing lighter than this would make the pair carry waves


def stiff(V, mk=M_CASING):
    """D of S1: m_c U^2 + m_k V^2 - T, for a push that travels at V over the casing against the cable."""
    return M_CABLE * (V + V_REL) ** 2 + mk * V * V - T_BOOK


def push_per_kg(V):
    """The push toward the Earth of each kg that rides at V over the casing (m/s2; negative: it pulls outward)."""
    return G_RING - (V + V_CASING) ** 2 / R_RING


def _box(x, lo, hi):
    return ((x >= lo) & (x < hi)).astype(float)


def _smear(f, dxi, width):
    """f averaged over a window of this width (m), on its own grid."""
    n = int(round(width / dxi))
    if n <= 1:
        return f
    c = np.concatenate([[0.0], np.cumsum(f)])
    lo = np.clip(np.arange(f.size) - n // 2, 0, f.size)
    hi = np.clip(lo + n, 0, f.size)
    return (c[hi] - c[lo]) / n


class SledShape:
    """The sled's push and the commanded support as they travel with the sled at the fixed
    speed V, and the steady shapes that go with them (T1). xi is counted from the middle of
    the spacecraft along the model's x: the sled runs toward falling x, so xi > 0 is behind
    the spacecraft and the 10 km of sled lie at xi < 0.

    Q  the push on the casing (N/m, toward the Earth positive): the spacecraft on its
       124 m and the sled's own 525 kg/m.
    C  the commanded support (N/m): the spacecraft's push met by a pull spread over a zone
       of 75 ms at any one place with ends of one coil rise time, the sled's own met where
       it is (Section 7.7, as in round 33 Part D).
    Y  the path of the pair: D Y'' = -C, nothing ahead of the sled. Behind it the path is a
       straight line that leaves the old one at the corner F / D.
    G  the casing's planned movement in the gap: m_k V^2 G'' = C - Q.
    `smear` (m): both are averaged over this length (a casing mass of the model and the
    sled's travel in one step), so that the plan is the plan of what the model is given."""

    def __init__(self, V, zone_time=0.075, rise=0.010, dxi=1.0, smear=(), scale=1.0, craft=1.0, mk=M_CASING):
        self.V = V
        acc = push_per_kg(V)
        self.f_craft = CRAFT_KG * acc * scale * craft
        self.q_sled = SLED_KGM * acc * scale
        self.zone = max(zone_time * V, CRAFT_LEN)
        self.edge = max(25.0, rise * V)
        pad = 400.0 + sum(smear)
        xi = np.arange(-(SLED_LEN + pad), self.zone / 2 + self.edge + pad + dxi, dxi)
        trap = r33.trapezoid(xi, self.zone / 2 + self.edge / 2, max(self.zone / 2 - self.edge / 2, 0.0))
        c_craft = self.f_craft * trap / (trap.sum() * dxi)
        q_craft = self.f_craft * _box(xi, -CRAFT_LEN / 2, CRAFT_LEN / 2) / CRAFT_LEN
        own = self.q_sled * _box(xi, CRAFT_LEN / 2 - SLED_LEN, CRAFT_LEN / 2)
        for w in smear:
            c_craft, q_craft, own = _smear(c_craft, dxi, w), _smear(q_craft, dxi, w), _smear(own, dxi, w)
        self.D = stiff(V, mk)
        self.xi, self.dxi = xi, dxi
        self.c_craft, self.q_craft, self.own = c_craft, q_craft, own
        self.C = c_craft + own
        self.Q = q_craft + own
        self.ddY = -self.C / self.D
        self.dY = np.cumsum(self.ddY) * dxi
        self.Y = np.cumsum(self.dY) * dxi
        self.ddG = (c_craft - q_craft) / (mk * V * V)
        self.dG = np.cumsum(self.ddG) * dxi
        self.G = np.cumsum(self.dG) * dxi
        self.corner = float(self.dY[-1])              # rad, the whole turn of the path at the sled

    def at(self, name, x):
        a = getattr(self, name)
        if name == 'Y':
            out = np.interp(x, self.xi, a, left=0.0)
            far = x > self.xi[-1]
            return np.where(far, a[-1] + self.dY[-1] * (x - self.xi[-1]), out)
        if name == 'dY':
            return np.interp(x, self.xi, a, left=0.0, right=a[-1])
        return np.interp(x, self.xi, a, left=0.0, right=0.0)


class FollowFine35(FollowFine):
    """Round 33's following law for the fine stretch, with the reference, its rate, the casing's
    planned movement in the gap (plan) and the cable's planned movement off the reference
    (cable_plan) all set from outside before each step."""

    def __init__(self, **kw):
        super().__init__(**kw)
        self.ref_rate = 0.0
        self.cable_plan = None
        self._mc, self._v = kw.get('mc', M_CABLE), kw.get('v', V_REL)
        self.alive = None                       # 0 where the track gives no force at all (a dead stretch), 1 elsewhere

    def __call__(self, st, gap, gapdot, t):
        yk = st.yk - st.yref
        vk = st.vyk - self.ref_rate
        yc = yk - gap
        vc = st.vyk - gapdot - self.ref_rate
        if self.plan is not None:
            yk = yk - self.plan[0]
            vk = vk - self.plan[1]
        if self.cable_plan is not None:
            yc = yc - self.cable_plan[0]
            vc = vc - self.cable_plan[1]
        dydx = np.gradient(yk, st.dk)
        s_in = self.k * (yc - self.tau * (vk + self.u * dydx)) + self.c * vc
        fb = self._smooth(st, s_in) - self.gam * (self.k * yk + self.c * vk)
        self.f_feedback = fb
        if self.alive is not None:
            return (st.ff + fb + st.extra) * self.alive
        return st.ff + fb + st.extra


BANDS = (('at the spacecraft', None), ('along the sled', None), ('0 to 10 km behind', (0.0, 10e3)), ('10 to 30 km behind', (10e3, 30e3)),
         ('30 to 60 km behind', (30e3, 60e3)), ('60 to 100 km behind', (60e3, 100e3)), ('100 to 250 km behind', (100e3, 250e3)),
         ('250 to 600 km behind', (250e3, 600e3)), ('ahead of the sled', None))
BAND_HEADS = ('craft', 'sled', '0-10', '10-30', '30-60', '60-100', '100-250', '250-600', 'ahead')


def pass_case(par):
    """One pass of the design sled at the fixed speed V over the fine stretch, started in the
    steady state that travels with the sled (T1). The law's reference is the pair's planned
    path Y, the commanded support carries the casing's own share (S3: C + m_k d2Y/dt2), and
    the casing's planned movement in the gap is taken out of what the law holds it to.

    par: V; span (m, 130e3); d (m, 20); x0 (m from the far end of the stretch where the
    spacecraft starts, 25e3); know (the plan's idea of the sled's and spacecraft's mass,
    1.0 = exact); late (s: the sled is this late against the plan); zone_follows (the
    tracks' commanded zone goes with the sled as it really is, and only the reference is
    late); plan ('pair': this
    round; 'cable': round 33's idea of the path, a cable alone, and its support);
    t_max (s); track (dict, Part A item 4: the track's own periods)."""
    V = par['V']
    span = par.get('span', 130e3)
    d = par.get('d', 20.0)
    dt = par.get('dt', 0.8e-3 * d / 20.0)
    c0, c1 = 5e3, span - 5e3
    lawp = dict(k=1e7, gam=1.5, tau=1.0, lf=5e3, ref='known')
    lawp.update(par.get('law', {}))
    law = FollowFine35(**lawp)
    st = Stretch(span=span, guide=10e3, d=d, v=V_REL, casing=True, dk=d, casing_from=c0, casing_to=c1, law=law, ei=par.get('ei', 0.0))
    xk = st.xk
    sweep = V * dt
    smear = (st.dk, sweep)
    real = SledShape(V, smear=smear, scale=par.get('mass', 1.0), craft=par.get('craft', 1.0))               # what the sled does
    kind = par.get('plan', 'pair')
    plan = SledShape(V, smear=smear, scale=par.get('know', 1.0), craft=par.get('craft', 1.0), mk=(M_CASING if kind == 'pair' else 0.0))   # what the controllers were told
    late = par.get('late', 0.0)
    zone_follows = par.get('zone_follows', False)
    margin = 3 * lawp['lf']
    x_start = span - par.get('x0', 25e3)
    x_stop = c0 + margin + SLED_LEN + 1e3
    t_end = min((x_start - x_stop) / V, par.get('t_max', 1e9))
    inner = (xk > c0 + margin) & (xk < c1 - margin)
    gp = np.zeros((2, st.nk))
    state = dict(t=0.0, a=np.zeros(st.nk))
    share = 1.0 - (M_CASING * V * V / plan.D if kind == 'pair' else 0.0)   # the cable's share of the commanded pull (S3)
    track = par.get('track')
    tr = None
    if track:
        # Part A item 4: the track is not the same at every place. coil (m): the commanded support is the
        # same along each coil of this length (its mean there). site (m), site_len (m), site_mass (kg/m):
        # every `site` meters the casing carries this much more mass over site_len. site_gain: the support
        # that the tracks give there is this share of what is commanded (a stretch where they are weaker).
        tr = {}
        if track.get('coil'):
            tr['coil'] = np.floor((xk - c0) / track['coil']).astype(int)
            tr['ncoil'] = int(tr['coil'].max()) + 1
            tr['cnt'] = np.bincount(tr['coil'], minlength=tr['ncoil'])
        if track.get('site'):
            s_ = (xk - c0 - track.get('site_at', 0.0)) % track['site']
            at_site = s_ < track.get('site_len', st.dk)
            st.mk_line = st.mk_line + track.get('site_mass', 0.0) * at_site
            tr['gain'] = np.where(at_site, track.get('site_gain', 1.0), 1.0)
            if track.get('site_dead'):
                # no force at all between the casing and the cable there: no commanded pull and no law
                law.alive = np.where(at_site, 0.0, 1.0)

    def mover(s, t):
        xc_p = x_start - V * t                         # where the plan has the spacecraft
        xc_r = x_start - V * (t - late)                # where it is
        xr_p, xr_r = xk - xc_p, xk - xc_r
        q = real.at('Q', xr_r)
        xr_z = xr_r if zone_follows else xr_p
        cmd = plan.at('C', xr_z)
        s.yref = plan.at('Y', xr_p)
        law.ref_rate = V * plan.at('dY', xr_p)
        dt_ = t - state['t']
        a_new = (cmd - plan.at('Q', xr_z)) / M_CASING
        if dt_ > 0:
            gp[0] += dt_ * gp[1] + 0.5 * dt_ * dt_ * state['a']
            gp[1] += 0.5 * dt_ * (state['a'] + a_new)
        state['a'] = a_new
        state['t'] = t
        state['xc'] = xc_r
        ff = cmd - (1.0 - share) * plan.at('C', xr_p)
        if tr is not None:
            if 'coil' in tr:
                ff = (np.bincount(tr['coil'], weights=ff, minlength=tr['ncoil']) / np.maximum(tr['cnt'], 1))[tr['coil']]
            if 'gain' in tr:
                ff = ff * tr['gain']
        return q, ff

    # the start: the steady state that travels with the sled
    xr0 = xk - x_start
    # the casing's planned movement in the gap, worked out with the rule of the model's own step from the
    # moment the zone came onto the casing at its far end (so that it does not drift afterward)
    n_pre = int(math.ceil((c1 - x_start + plan.zone / 2 + plan.edge + CRAFT_LEN + 200.0) / sweep))
    for j in range(n_pre, -1, -1):
        xr_ = xk - (x_start + V * j * dt + (V * late if zone_follows else 0.0))
        a_new = (plan.at('C', xr_) - plan.at('Q', xr_)) / M_CASING
        if j < n_pre:
            gp[0] += dt * gp[1] + 0.5 * dt * dt * state['a']
            gp[1] += 0.5 * dt * (state['a'] + a_new)
        state['a'] = a_new
    # (the pair starts on the path that the real sled makes; where the plan is wrong, the law finds that out)
    x_real = x_start + V * late
    st.yk = real.at('Y', xk - x_real) + gp[0]
    st.vyk = V * real.at('dY', xk - x_real) + gp[1]
    xm = st.x % st.ltot
    fade = 1.0 - np.clip((xm - span) / 2e3, 0.0, 1.0)                  # in the guide the cable is brought back to the axis
    st.y = real.at('Y', xm - x_real) * fade
    st.vy = (V + V_REL) * real.at('dY', xm - x_real) * fade
    law.plan = gp
    st.moving.append(mover)
    st._acc()

    zone_half = plan.zone / 2 + plan.edge
    peak = {b[0]: 0.0 for b in BANDS}
    peak.update(fb=0.0, pull=0.0, plan_gap=0.0, yk=0.0)
    ts, gmax = [], []
    snap = {}

    def rec(s):
        e = np.abs(s.gap - gp[0])
        xr = xk - state['xc']
        for name, rng in BANDS:
            if name == 'at the spacecraft':
                m = np.abs(xr) <= zone_half
            elif name == 'along the sled':
                m = (xr < -zone_half) & (xr >= CRAFT_LEN / 2 - SLED_LEN)
            elif name == 'ahead of the sled':
                m = xr < CRAFT_LEN / 2 - SLED_LEN
            else:
                m = (xr > zone_half + rng[0]) & (xr <= zone_half + rng[1])
            m = m & inner
            if m.any():
                peak[name] = max(peak[name], float(e[m].max()))
        peak['fb'] = max(peak['fb'], float(np.abs(law.f_feedback[inner]).max()))
        peak['pull'] = max(peak['pull'], float(np.abs(s.fb_last[inner]).max()))
        peak['plan_gap'] = max(peak['plan_gap'], float(np.abs(gp[0]).max()))
        peak['yk'] = max(peak['yk'], float(np.abs(s.yk[inner]).max()))
        ts.append(s.t)
        gmax.append(float(e[inner].max()))
        if 'mid' not in snap and s.t >= 0.5 * t_end:
            snap['mid'] = dict(t=s.t, xr=xr.copy(), err=(s.gap - gp[0]).copy(), yk=s.yk.copy(), ref=s.yref.copy(), fb=law.f_feedback.copy(), inner=inner.copy())

    t0 = time.time()
    st.run(t_end, dt, rec_every=par.get('rec', max(4 * dt, 20.0 / V)), rec=rec)
    return dict(par=par, V=V, peak=peak, t=np.array(ts), gmax=np.array(gmax), snap=snap, corner=plan.corner, D=plan.D, f_craft=real.f_craft,
                zone=plan.zone, t_end=t_end, travel=x_start - (x_start - V * t_end), share=share, wall=time.time() - t0,
                final=dict(xr=xk - state['xc'], err=st.gap - gp[0], inner=inner))


def _band_row(r):
    return ' '.join('%9.3f' % (1e3 * r['peak'][b[0]]) for b in BANDS)


def part_a1(quick=False):
    """Part A items 1 and 2: the pass in the fine model with the pair's plan, and the stretch's length."""
    log = Log('partA1_fine_model_with_the_plan.txt')
    speeds = (30e3,) if quick else (1e3, 10e3, 20e3, 30e3)
    log('Part A, items 1 and 2 (SIM): the design sled passes over the fine straight stretch (20 m masses, bearing 1e7 N/m2, the 10 km sled')
    log('with the spacecraft on its last 124 m). The run starts in the steady state that travels with the sled: the pair\'s planned path (T1)')
    log('is the law\'s reference, and the commanded support carries the casing\'s own share (S3).')
    log('')
    log('FORMULA T1: the pair\'s own motions travel with the cable at %.0f m/s over the casing and grow or die at %.0f m/s x the wavenumber;' % (A_PAIR, B_PAIR))
    log('the casing would have to weigh less than %.0f kg/m for the pair to carry waves (it weighs %.0f).' % (MK_CRIT, M_CASING))
    log('')
    cases = []
    for V in speeds:
        cases.append(('%2.0f km/s, 130 km stretch, the pair\'s plan' % (V / 1e3), dict(V=V)))
    if not quick:
        for V in speeds:
            cases.append(('%2.0f km/s, 130 km stretch, round 33\'s reference (a cable alone), same start' % (V / 1e3), dict(V=V, plan='cable')))
        for V in (10e3, 30e3):
            cases.append(('%2.0f km/s, 250 km stretch, the pair\'s plan' % (V / 1e3), dict(V=V, span=250e3)))
            cases.append(('%2.0f km/s, 250 km stretch, started 100 km from its far end' % (V / 1e3), dict(V=V, span=250e3, x0=100e3)))
        cases.append(('30 km/s, 640 km stretch, the pair\'s plan', dict(V=30e3, span=640e3)))
        cases.append(('30 km/s, 640 km stretch, bearing 3e6 N/m2', dict(V=30e3, span=640e3, law=dict(k=3e6))))
        cases.append(('30 km/s, 130 km stretch, bearing 3e7 N/m2, step 0.4 ms', dict(V=30e3, law=dict(k=3e7), dt=0.4e-3)))
        cases.append(('30 km/s, 130 km stretch, step 0.4 ms', dict(V=30e3, dt=0.4e-3)))
        cases.append(('30 km/s, 130 km stretch, 10 m masses', dict(V=30e3, d=10.0)))
    res = pmap(pass_case, [c[1] for c in cases])
    save('partA1_results.pkl', [(c[0], r) for c, r in zip(cases, res)])
    log('Largest gap error off the plan during the pass (mm), by place. "Behind" is counted from the end of the commanded zone.')
    log('  %-78s %s' % ('', ' '.join('%9s' % s for s in BAND_HEADS)))
    for (name, _), r in zip(cases, res):
        log('  %-78s %s' % (name, _band_row(r)))
    log('')
    log('What goes with it:')
    log('  %-78s %10s %10s %10s %10s %10s %10s' % ('', 'corner', 'craft', 'planned', 'track', 'law adds', 'casing'))
    log('  %-78s %10s %10s %10s %10s %10s %10s' % ('', 'urad', 'push MN', 'gap mm', 'pull kN/m', 'kN/m', 'moved m'))
    for (name, _), r in zip(cases, res):
        p = r['peak']
        log('  %-78s %10.3f %10.1f %10.2f %10.1f %10.2f %10.3f' % (name, 1e6 * r['corner'], r['f_craft'] / 1e6, 1e3 * p['plan_gap'], p['pull'] / 1e3, p['fb'] / 1e3, p['yk']))
    log('')
    log('(the pass lasts %s s; computing %s s)' % (', '.join('%.1f' % r['t_end'] for r in res), ', '.join('%.0f' % r['wall'] for r in res)))
    log.close()

def part_cf(quick=False):
    """Part C at the sled: the fine model with a plan that is wrong."""
    log = Log('partCf_wrong_plan_fine_model.txt')
    log('Part C, at the sled (SIM): the pass of Part A item 1 on a stretch of 640 km with a plan that is wrong and is not corrected. The pair starts on the path that')
    log('the real sled makes. "Heavier": the sled and the spacecraft weigh more than the plan says. "Reference late": the tracks under the sled are commanded from')
    log('where the sled is (Section 7.7), and the reference of the law is read from a plan that has the sled further on by V x (the time). "All late": the tracks\'')
    log('commanded zone is late as well.')
    log('')
    cases = [('30 km/s, plan exact', dict(V=30e3, span=640e3))]
    for m_ in ((1.01,) if quick else (1.001, 1.01, 1.05)):
        cases.append(('30 km/s, %g%% heavier than planned' % (100 * (m_ - 1)), dict(V=30e3, span=640e3, mass=m_)))
    if not quick:
        for dl in (0.01, 0.1, 1.0):
            cases.append(('30 km/s, reference %g s late' % dl, dict(V=30e3, span=640e3, late=-dl, zone_follows=True)))
        for dl in (0.0002, 0.001, 0.003, 0.01):
            cases.append(('30 km/s, all %g ms late' % (1e3 * dl), dict(V=30e3, late=-dl)))
        cases.append(('10 km/s, 1% heavier than planned', dict(V=10e3, span=640e3, mass=1.01, t_max=25.0)))
        cases.append(('10 km/s, reference 0.1 s late', dict(V=10e3, span=640e3, late=-0.1, zone_follows=True, t_max=25.0)))
    res = pmap(pass_case, [c[1] for c in cases])
    save('partCf_results.pkl', [(c[0], r) for c, r in zip(cases, res)])
    log('Largest gap error off the plan (mm), by place:')
    log('  %-44s %s' % ('', ' '.join('%9s' % s for s in BAND_HEADS)))
    for (name, _), r in zip(cases, res):
        log('  %-44s %s' % (name, _band_row(r)))
    log('')
    q = corner_of(30e3)
    log('FORMULA T1: a reference that is wrong by e shows as e / 3 in the gap. A sled that is heavier by the share s turns the path more by s x %.2f microradians' % (1e6 * q))
    log('(30 km/s), so the reference is wrong by s x %.2f mm for each km behind the sled, and the gap by a third of it: %.3f mm for each km and each percent.' % (1e3 * q * 1e3, 1e3 * q * 1e3 * 0.01 / 3))
    log('A reference that is late by t has its corner V t further on, so it is wrong by q V t = %.0f mm for each second all along the path behind the sled: gap %.0f mm for each second.' % (1e3 * q * 30e3, 1e3 * q * 30e3 / 3))
    log.close()


def corner_of(V):
    return abs(SledShape(V).corner)


# =====================================================================================
# Part G: lines that take the outward pull to the ground (FORMULA, derivations T5 to T7)
# =====================================================================================
R_EARTH = R_RING - 700e3
E_CNT, RHO_CNT, SIGMA_LINE, L_LINE = r34.E_CNT, r34.RHO_CNT, r34.SIGMA_LINE, r34.L_LINE
OMEGA_SID = r33.OMEGA_SID


def g_line(z):
    """Net gravity on a piece of a line that turns with the Earth, z m above the ground (m/s2)."""
    r = R_EARTH + z
    return GM / r**2 - OMEGA_SID**2 * r


def _cum(f, z):
    return np.concatenate([[0.0], np.cumsum(0.5 * (f[1:] + f[:-1]) * np.diff(z))])


def taper_line(mode='slow', sigma=SIGMA_LINE, t_min=0.0, n=7001, length=L_LINE):
    """The line from the ground to the ring that carries its own weight and a swing of pull of
    1 N at the casing, with the cross-section at each height chosen so that the stress is
    the working stress everywhere at the moment of the largest pull (T6).

    slow: the swing lasts longer than the wave's 81.6 s there and back, so the change of
    tension is the same all along the line. A(z) sigma = T(z), T(0) = t_min + 1.
    fast: the swing is a wave that runs down the line. In a line that gets thinner the
    wave's force falls as the square root of the cross-section (its power stays the same),
    so the lower part can be thinner still: A sigma = T_standing + sqrt(A / A_top).
    t_min: the tension kept at the ground end when the line is eased (N for each N of swing).
    Returns kg for each N of swing, the cross-section at the top and at the ground (m2 for
    each N), the standing pull on the casing with the line eased (N for each N), and the
    length that a reel has to take in for the whole swing (m, slow only)."""
    z = np.linspace(0.0, length, n)
    g = g_line(z)
    if mode == 'slow':
        T = (t_min + 1.0) * np.exp(RHO_CNT * _cum(g, z) / sigma)
        A = T / sigma
        stand = T[-1] - 1.0
    else:
        def climb(a_top):
            A = np.empty(n)
            T = t_min
            for i in range(n):
                b = 1.0 / math.sqrt(a_top)
                rootA = (b + math.sqrt(b * b + 4 * sigma * T)) / (2 * sigma)
                A[i] = rootA * rootA
                if i < n - 1:
                    # one step of the midpoint rule for dT/dz = rho g A
                    Tm = T + 0.5 * (z[i + 1] - z[i]) * RHO_CNT * g[i] * A[i]
                    rm = (b + math.sqrt(b * b + 4 * sigma * Tm)) / (2 * sigma)
                    T = T + (z[i + 1] - z[i]) * RHO_CNT * 0.5 * (g[i] + g[i + 1]) * rm * rm
            return A, T
        lo, hi = 1.0 / sigma, 20.0 / sigma
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            A, T = climb(mid)
            if A[-1] > mid:
                lo = mid
            else:
                hi = mid
        A, T = climb(0.5 * (lo + hi))
        stand = T
    mass = RHO_CNT * float(np.sum(0.5 * (A[1:] + A[:-1]) * np.diff(z)))
    reel = float(np.sum(0.5 * (1 / A[1:] + 1 / A[:-1]) * np.diff(z))) / E_CNT
    return dict(kg=mass, a_top=float(A[-1]), a_ground=float(A[0]), stand=float(stand), reel=reel)


def md_launch(v_space):
    """One launch from the mass driver simulation (lsm_simulation.py, run as it stands with
    --v_launch and --brake): the mass on the sled, the time and the distance of the launch,
    the release velocity. Nothing of the profile is assumed here."""
    import re
    import subprocess
    out_dir = os.path.join(LOGS, 'md')
    os.makedirs(out_dir, exist_ok=True)
    cache = os.path.join(out_dir, 'launch_%d.txt' % round(v_space))
    if not os.path.exists(cache):
        env = dict(os.environ, ORBITAL_RING_OUT=out_dir)
        v = v_space - V_CASING
        txt = subprocess.run([sys.executable, os.path.join(ROOT, 'lsm_simulation.py'), '--v_launch=%.1f' % v, '--brake'], env=env, capture_output=True, text=True, cwd=ROOT).stdout
        with open(cache, 'w', encoding='utf-8') as f:
            f.write(txt)
    txt = open(cache, encoding='utf-8').read()

    def num(label, k=0):
        m = re.findall(label + r'\s*([-\d,\.]+)', txt)
        return float(m[k].replace(',', ''))
    d = dict(v=num('Final velocity:'), minutes=num('Total time:'), km=num('Distance traveled:'), v_space=num('Release in space:'), g_net=num('Net outward there:'),
             thrust=num('Peak thrust:'), power=num('Peak power:'), brake_min=num('Braking time:'), sled=num('Sled mass:'))
    m = re.search(r'[Tt]otal mass[^\d]*([\d,\.]+)', txt)
    d['mass'] = float(m.group(1).replace(',', '')) if m else d['sled'] + 5.0e6
    return d


CLASSES = (('Transfer to geosynchronous orbit', 9.8e3), ('Transfer to the Moon', 10.5e3), ('Mars, minimum energy', 11.0e3), ('Mars, fast transit', 12.0e3),
           ('Crewed limit of 3 g', 16.3e3), ('Cargo, 30 km/s over the casing', 30e3 + V_CASING))


def part_g1():
    """Part G items 1 to 3 and 5: the least line, the tapered line, and the table by launch class."""
    log = Log('partG1_lines_to_the_ground.txt')
    log('Part G, items 1 to 3 (FORMULA T5 to T7).')
    log('')
    log('Item 2. The line that carries its own weight and a swing of pull. CNT yarn: %.0f GPa, %.0f kg/m3, working stress %.1f GPa, %.0f km.' % (E_CNT / 1e9, RHO_CNT, SIGMA_LINE / 1e9, L_LINE / 1e3))
    z = np.linspace(0.0, L_LINE, 7001)
    phi = float(_cum(g_line(z), z)[-1])
    own = RHO_CNT * phi
    log('   An even line carries %.2f GPa at its top from its own weight, which leaves %.2f GPa for a swing: %.4f kg for each N of swing.' % (own / 1e9, (SIGMA_LINE - own) / 1e9, RHO_CNT * L_LINE / (SIGMA_LINE - own)))
    log('   An even line whose weight is not counted (round 34\'s tables): %.4f kg for each N.' % (RHO_CNT * L_LINE / SIGMA_LINE))
    log('')
    log('   %-64s %10s %10s %10s %12s %10s' % ('tapered line, the stress at 12.5 GPa everywhere at the largest pull', 'kg / N', 'top/ground', 'top, mm2/kN', 'stands, N/N', 'reel, km'))
    rows = {}
    for name, kw in (('slow swing (longer than 82 s), slack at the ground when eased', dict(mode='slow')),
                     ('slow swing, a tenth of the swing kept at the ground', dict(mode='slow', t_min=0.1)),
                     ('slow swing, a quarter of the swing kept at the ground', dict(mode='slow', t_min=0.25)),
                     ('fast swing (a wave), slack at the ground when eased', dict(mode='fast')),
                     ('fast swing, a quarter of the swing kept at the ground', dict(mode='fast', t_min=0.25))):
        r = taper_line(**kw)
        rows[name] = r
        log('   %-64s %10.4f %10.3f %10.4f %12.3f %10.2f' % (name, r['kg'], r['a_top'] / r['a_ground'], r['a_top'] * 1e9, r['stand'], r['reel'] / 1e3))
    slow = rows['slow swing (longer than 82 s), slack at the ground when eased']
    fast = rows['fast swing (a wave), slack at the ground when eased']
    log('   For other working stresses (slow swing, slack when eased): ' + ', '.join('%.1f GPa %.4f kg/N' % (s_ / 1e9, taper_line(sigma=s_)['kg']) for s_ in (10e9, 12.5e9, 15e9, 20e9)))
    k15 = r34.A_15MM / slow['a_top']
    log('   The book\'s trolley line (10 mm at the ground, 15 mm at the ring, 148 t, 100 t at its lower end): 0.151 kg/N. The slow tapered line')
    log('   that is 15 mm at the ring swings %.3f MN and weighs %.0f t: the same line. Round 34\'s "about twice" becomes %.2f times.' % (k15 / 1e6, slow['kg'] * k15 / 1e3, slow['kg'] / (RHO_CNT * L_LINE / SIGMA_LINE)))
    log('')
    KG = slow['kg']
    log('Item 3. By launch class. Mass and profile from lsm_simulation.py as it stands (5,000 t spacecraft on the 5,250 t sled, 83.3 MN, 416 GW).')
    log('   Pull at release F = m ((v + 516)^2 / R - g). D = m_c U^2 + m_k V^2 - T (S1). Lines for the mean radius alone: F spread around the ring.')
    log('   Lines that hold the ring still to X = 1 m: an even pull F / Z over a zone Z centered on the sled leaves a dip F Z / (8 D) (S1), so Z = 8 D X / F,')
    log('   and every meter of ring needs lines for F / Z = F^2 / (8 D X). Tapered line %.4f kg for each N of swing; a trolley line swings %.3f MN.' % (KG, k15 / 1e6))
    log('')
    log('   %-34s %8s %8s %8s %8s %9s %9s | %7s %7s %7s | %8s %7s %8s %8s %8s' % ('', 'release', 'launch', 'dist', 'mass', 'pull', 'D', 'mean r', 'lines', 'kg/m', 'zone', 'lasts', 'pull', 'kg/m', 'kg/m'))
    log('   %-34s %8s %8s %8s %8s %9s %9s | %7s %7s %7s | %8s %7s %8s %8s %8s' % ('', 'km/s', 'min', 'km', 't', 'MN', '1e13 N', 'm', '15 mm', '', 'km', 's', 'N/m', 'within', '+-1 m'))
    out = []
    for name, vs in CLASSES:
        md = md_launch(vs)
        V = md['v']
        F = md['mass'] * ((V + V_CASING) ** 2 / R_RING - G_RING)
        D = stiff(V)
        Z = 8 * D * 1.0 / F
        Zc = min(Z, CIRC)
        per_m = F / Zc
        mean_r = 1.3786 * F / CIRC
        out.append(dict(name=name, md=md, V=V, F=F, D=D, Z=Z, per_m=per_m))
        log('   %-34s %8.2f %8.1f %8.0f %8.0f %9.1f %9.3f | %7.2f %7.0f %7.3f | %8.0f %7.0f %8.1f %8.2f %8.2f'
            % (name, md['v_space'] / 1e3, md['minutes'], md['km'], md['mass'] / 1e3, F / 1e6, D / 1e13, mean_r, F / k15, F * KG / CIRC,
               Zc / 1e3, Zc / V, per_m, per_m * KG, F / min(2 * Z, CIRC) * KG))
    log('')
    log('   ("within": the casing stays between the circle and 1 m inside it. "+-1 m": it may be 1 m to either side, so the zone is twice as long.')
    log('    A zone that passes in less than 82 s is a fast swing, and the fast tapered line is %.4f kg/N in place of %.4f.)' % (fast['kg'], KG))
    log('   The book\'s anchor system is about 5 to 7 kg for each meter of ring (Chapter 11).')
    log('')
    log('   The same for other limits on the casing\'s movement (kg of line for each meter of ring, zone centered, slow tapered line):')
    log('   %-34s %s' % ('', ' '.join('%9s' % ('%g m' % x) for x in (0.1, 0.3, 1.0, 3.0, 10.0, 30.0))))
    for o in out:
        log('   %-34s %s' % (o['name'], ' '.join('%9.2f' % (o['F'] / min(8 * o['D'] * x / o['F'], CIRC) * KG) for x in (0.1, 0.3, 1.0, 3.0, 10.0, 30.0))))
    log('')
    log('Item 1. The least line.')
    hv = out[-1]
    log('   Heaviest launch: F = %.0f MN, D = %.3e N. Lines under the 10 km sled alone (no movement at all): %.0f kN/m, %.0f kg/m.' % (hv['F'] / 1e6, hv['D'], hv['F'] / 10e3 / 1e3, hv['F'] / 10e3 * KG))
    for zl in (100e3, 400e3, 1000e3):
        log('   zone %5.0f km: %7.1f N/m, dip %.3f m, tapered line %7.1f kg/m (round 34, even line without weight: %7.1f kg/m)' % (zl / 1e3, hv['F'] / zl, hv['F'] * zl / (8 * hv['D']), hv['F'] / zl * KG, hv['F'] / zl * RHO_CNT * L_LINE / SIGMA_LINE))
    log('   the reel at the top of a line that swings through the whole 12.5 GPa at its ground end: %.1f km of line for the slow line' % (slow['reel'] / 1e3))
    log('')
    log('Item 5. Down against up, by the same rule (T5): a load or a pull of 39.6 MN (one spacecraft\'s weight) at one place, standing or moving over the casing.')
    log('   %-34s %10s %10s %12s %10s %10s %10s' % ('', 'D', 'corner', 'zone for', 'pull', 'line', 'pull lasts'))
    log('   %-34s %10s %10s %12s %10s %10s %10s' % ('', '1e13 N', 'urad', '1 m, km', 'N/m', 'kg/m', 's'))
    F1 = 39.6e6
    for V in (0.0, 5e3, 10e3, 20e3, 30e3):
        D = stiff(V)
        Z = min(8 * D / F1, CIRC)
        log('   %-34s %10.3f %10.3f %12.0f %10.2f %10.3f %10s' % ('standing' if V == 0 else 'moving at %.0f km/s over the casing' % (V / 1e3), D / 1e13, 1e6 * F1 / D, Z / 1e3, F1 / Z, F1 / Z * KG,
                                                                 'always' if V == 0 else '%.0f' % (Z / V)))
    log('   (a load that presses down can be met by lines only by easing a pull that the lines had before: the line in the table is then line that stands pulling.')
    log('    A pull outward can be met by lines that stand slack and pull when the sled comes.)')
    log('   The heaviest launch\'s pull is %.0f times one spacecraft\'s weight, and the line needed goes with the square of the pull over D:' % (hv['F'] / F1))
    log('   %.0f^2 x (%.3f / %.3f) = %.0f times the standing spacecraft\'s %.2f kg/m.' % (hv['F'] / F1, stiff(0.0) / 1e13, hv['D'] / 1e13, (hv['F'] / F1) ** 2 * stiff(0.0) / hv['D'], F1 / min(8 * stiff(0.0) / F1, CIRC) * KG))
    log('   One trolley line of the book (15 mm at the ring) swings %.3f MN. Lines for each launch class, within 1 m: one such line every %s km.'
        % (k15 / 1e6, ', '.join('%.1f' % (k15 / o['per_m'] / 1e3) for o in out)))
    save('partG1_results.pkl', dict(rows=rows, classes=out, kg=KG, k15=k15))
    log.close()


# =====================================================================================
# The ring: a release on the plan's grid, flights that leave the plan, a plan put right
# =====================================================================================
from round32_sim import Ring  # noqa: E402

LEAD = dict(t_load=600.0, ramp_load=1800.0)      # the loaded sled comes on over 30 min and stands 10 min (round 34: 30 min and 3 h)
T0 = 11400.0                                     # s, the start of a launch in this round's runs: the plan leans into the coming of the
                                                 # sled's weight for well over an hour (the off-center shape grows by e in 1,000 s), so the
                                                 # ring is started at rest 9,000 s before the weight begins to come on, as in round 34


def aligned_pre(la, base=9000.0, h=1.0, at=None):
    """The plan's lead time `pre` for which the moment `at` (s after the start of the launch; the
    release if not given) falls on a point of the plan's time grid."""
    at = la.t_rel if at is None else at
    x = (at + la.lead + base) / h
    return base + (math.ceil(x - 1e-9) - x) * h


class OnGrid:
    """Round 34's plan of a launch (PlanFile) read correctly through the release. The release
    is a step in the sled's push, so the planned acceleration jumps there. With the release
    on a point of the plan's grid (aligned_pre), the step before it is read with the
    acceleration just before the release and the step after it with the one just after."""

    def __init__(self, base, foot=None, hat=True, zone=None, m_pair=None):
        self.base = base
        self.__dict__.update({k: getattr(base, k) for k in ('launch', 't', 'h', 'nmax', 'npad', 'stat0', 'stat1', 'lam', 'coef', 't0')})
        la = base.launch
        self.k = int(round((la.t_rel - base.t[0]) / base.h))
        assert abs(base.t[self.k] - la.t_rel) < 1e-6, 'the release is not on the plan\'s grid'
        self.k0 = int(round((la.t_rel - base.t0[0]) / base.h))
        n = np.arange(self.nmax + 1)
        nk = 2 * (self.nmax + self.npad)
        R = R_RING
        shape = r34.footprint(n, nk, R, foot) if (hat or foot) else np.ones(n.size)
        amp = shape / (math.pi * R)
        amp[0] = shape[0] / (2 * math.pi * R)
        f_a, th, _ = la.force(la.t_rel - 1e-7)
        f_b = la.force(la.t_rel + 1e-7)[0]
        self.jump = (float(f_b[0]) - float(f_a[0])) * amp * np.exp(1j * n * float(th[0])) / (m_pair or M_PAIR)
        if zone is not None:
            # lines in a zone at the sled take the same share of the step as of the pull (round 34 Part C)
            x = 0.5 * np.maximum(n, 1) * (0.0 if zone == 'ring' else zone) / R
            zn = np.where(n == 0, 1.0, 0.0 if zone == 'ring' else np.sin(x) / np.where(x > 0, x, 1.0))
            self.jump = self.jump * (1.0 - zn)
        self.left = float(la.state(base.t[self.k])[2][0]) > la.m_sled + 1.0      # the stored value at the release is the one just before it

    def eval(self, tau):
        X, dX, ddX = self.base.eval(tau)
        b, h = self.base, self.h
        x = (tau - b.t[0]) / h
        k = int(x)
        if k in (self.k - 1, self.k) and 0 <= k < b.t.size - 1:
            s = x - k
            a0 = b.ddX[k].astype(complex)
            a1 = b.ddX[k + 1].astype(complex)
            if k == self.k - 1 and not self.left:
                a1 = a1 - self.jump
            if k == self.k and self.left:
                a0 = a0 + self.jump
            h00, h10, h01, h11 = (1 + 2 * s) * (1 - s) ** 2, s * (1 - s) ** 2, s * s * (3 - 2 * s), s * s * (s - 1)
            n1 = self.nmax + 1
            dX[:n1] = h00 * b.dX[k] + h10 * h * a0 + h01 * b.dX[k + 1] + h11 * h * a1
            ddX[:n1] = (1 - s) * a0 + s * a1
            # the mean radius has its own long series
            x0 = (tau - b.t0[0]) / h
            k0 = int(x0)
            s0 = x0 - k0
            c0, c1 = b.ddX0[k0], b.ddX0[k0 + 1]
            if k0 == self.k0 - 1 and not self.left:
                c1 = c1 - self.jump[0].real
            if k0 == self.k0 and self.left:
                c0 = c0 + self.jump[0].real
            h00, h10, h01, h11 = (1 + 2 * s0) * (1 - s0) ** 2, s0 * (1 - s0) ** 2, s0 * s0 * (3 - 2 * s0), s0 * s0 * (s0 - 1)
            dX[0] = h00 * b.dX0[k0] + h10 * h * c0 + h01 * b.dX0[k0 + 1] + h11 * h * c1
            ddX[0] = (1 - s0) * c0 + s0 * c1
        return X, dX, ddX


class Flight(r34.Launch):
    """A launch that may leave its plan (Parts C and D). It is Chapter 10's launch (the motor's
    thrust up to the power of the supply, then that power) with any of these:
      release_at  the spacecraft is let go this many seconds after the start, before the
                  planned speed is reached, and the empty sled is braked from there;
      lost_at     the motor's power is lost at this time; the sled coasts with the spacecraft
                  on it for `coast` seconds and is then braked with the spacecraft on it
                  (then_release: the spacecraft is let go at the end of the coasting and the
                  empty sled is braked);
      heavier     the sled and the spacecraft weigh this many times what was planned (the
                  motor holds the planned course);
      late        the whole launch runs this many seconds late;
      shed_at, shed_kg  this much mass leaves the sled at this time and the motor holds the
                  planned course (a step in the pull and nothing else)."""

    def __init__(self, release_at=None, lost_at=None, coast=0.0, heavier=1.0, late=0.0, shed_at=None, shed_kg=0.0, then_release=False, **kw):
        super().__init__(**kw)
        self.heavier, self.late = heavier, late
        self.shed_at, self.shed_kg = shed_at, shed_kg
        self.release_at, self.lost_at = release_at, lost_at
        segs = []
        st = dict(t=0.0, v=0.0, s=0.0)
        vc = self.power / self.thrust

        def add(kind, dur, mass_dyn, sign, on):
            t_a, v_a, s_a = st['t'], st['v'], st['s']
            segs.append((t_a, t_a + dur, kind, v_a, s_a, mass_dyn, sign, on))
            v_b, s_b = self._seg(segs[-1], t_a + dur)
            st.update(t=t_a + dur, v=float(v_b), s=float(s_b))

        def drive(sign, mass, on, v_to, t_to=None):
            """Drive (sign +1) or brake (-1) to the speed v_to, or until the time t_to if that comes first."""
            for _ in range(4):
                v = st['v']
                if abs(v - v_to) < 1e-6:
                    return
                if sign > 0:
                    lin = v < vc - 1e-9
                    v_seg = min(vc, v_to) if lin else v_to
                else:
                    lin = v <= vc + 1e-9
                    v_seg = v_to if lin else max(vc, v_to)
                dur = abs(v_seg - v) * mass / self.thrust if lin else abs(v_seg**2 - v * v) * mass / (2 * self.power)
                if t_to is not None and st['t'] + dur >= t_to - 1e-9:
                    add('lin' if lin else 'pow', t_to - st['t'], mass, sign, on)
                    return
                add('lin' if lin else 'pow', dur, mass, sign, on)

        m = self.m
        if lost_at is not None:
            drive(+1, m, m, self.v_end, t_to=lost_at)
            add('const', coast, m, 0, m)
            self.t_event = lost_at
            self.t_rel = st['t']                 # no release: the moment the braking starts
            self.v_rel = st['v']
            if then_release:
                drive(-1, self.m_sled, self.m_sled, 0.0)
            else:
                drive(-1, m, m, 0.0)
        else:
            drive(+1, m, m, self.v_end, t_to=release_at)
            self.t_rel = st['t']
            self.t_event = self.t_rel
            self.v_rel = st['v']
            drive(-1, self.m_sled, self.m_sled, 0.0)
        self.t_stop, self.s_stop = st['t'], st['s']
        self.segs = segs
        self.t_starts = np.array([g[0] for g in segs])
        self.m_end = segs[-1][7]

    def _seg(self, g, t):
        t_a, t_b, kind, v_a, s_a, mass, sign, on = g
        tau = np.clip(t - t_a, 0.0, t_b - t_a)
        if kind == 'lin':
            a = sign * self.thrust / mass
            return v_a + a * tau, s_a + v_a * tau + 0.5 * a * tau * tau
        if kind == 'pow':
            v = np.sqrt(np.maximum(v_a * v_a + 2 * sign * self.power * tau / mass, 0.0))
            return v, s_a + sign * mass * (v**3 - v_a**3) / (3 * self.power)
        return v_a + 0.0 * tau, s_a + v_a * tau

    def state(self, t):
        tau = np.atleast_1d(np.asarray(t, dtype=float)) - self.t0 - self.late
        v = np.zeros_like(tau)
        s = np.zeros_like(tau)
        mass = np.full_like(tau, self.m)
        idx = np.searchsorted(self.t_starts, tau, side='left') - 1          # a moment that is a boundary belongs to the piece before it
        for i, g in enumerate(self.segs):
            mk_ = (idx == i) & (tau > 0)
            if mk_.any():
                v[mk_], s[mk_] = self._seg(g, tau[mk_])
                mass[mk_] = g[7]
        after = tau > self.t_stop
        v[after] = 0.0
        s[after] = self.s_stop
        mass[after] = self.m_end
        if self.shed_at is not None:
            gone = (tau > self.shed_at) & (tau <= self.t_rel)
            mass[gone] -= self.shed_kg
        return v, s, mass * self.heavier


def flight(**kw):
    return Flight(**kw)


r34.LAUNCHES.setdefault('flight', flight)       # so that round 34's Director can build one by name (nothing existing is changed)


def delta_plan(la_old, la_new, t_know, t_from, t_grid=None, nk=720, h=1.0, foot=185e3, c0=30.0, lim=None, nmax=None, post=3600.0, t_calm=300.0, zone=None, ring=None, free=None, grow_tol=1e-7):
    """What has to be added to the plan of la_old when the launch turns out to be la_new, from
    the moment t_know at which the controllers know it (T4). All times in s after the start
    of the launch; both launches with t0 = 0 and ang0 = 0.

    For each shape the bounded answer to the difference of the two pushes is worked out as
    in S2 (the dying motions forward from t_from, where the difference begins, the growing
    one backward from the end). Up to t_know the ring was held to the old plan, so at
    t_know it is short of this answer by the answer's own state at that moment. The dying
    part of that shortfall is left to die (it is a motion the pair makes by itself). The
    growing part cannot be left: it is taken out over a time 1 / nu, nu the larger of the
    motion's own growth rate and 1 / t_calm, as (1 + (growth + nu) tau) exp(-nu tau). That
    last part is not a motion the pair makes by itself. Something has to supply the force
    for it: the lines for the long shapes, the gap for the others.

    free: for this many seconds after t_know the growing part is left to grow as the pair
    itself makes it grow (the casing copies the cable fully in that time and the gap is
    held); it is taken out from then on. ring: the ring's own figures (round 33's RINGS).

    Returns the grid (from just before t_know) and X, dX and the acceleration just before
    (ddXm) and just after (ddXp) each grid point."""
    from scipy.linalg import expm
    from scipy.signal import lfilter
    rm = r34.ring_modes(lim=lim, **(ring or {}))
    nmax = nmax or nk // 2
    t_grid = t_know if t_grid is None else t_grid          # the grid passes through this moment (the step in the push)
    t_a = min(t_from, t_know)
    j_a = int(math.floor((t_a - t_grid) / h)) - 1
    t_end = max(la_old.t_done, la_new.t_done) + post
    j_b = int(math.ceil((t_end - t_grid) / h)) + 1
    t = t_grid + h * np.arange(j_a, j_b + 1)
    nt = t.size
    GX, GW = r34._GAUSS_X, r34._GAUSS_W
    sg = 0.5 * h * (1 + GX)
    tg = t[:-1, None] + sg[None, :]
    eps = 1e-7

    def push(tt):
        fo, tho, _ = la_old.force(tt)
        fn, thn, _ = la_new.force(tt)
        return fo, tho, fn, thn
    Pg = [a.reshape(tg.shape) for a in push(tg.ravel())]
    Pm = push(t - eps)
    Pp = push(t + eps)
    k_know = int(math.floor((t_know - t[0]) / h + 1e-9))       # the grid point at or just before t_know
    frac = t_know - t[k_know]
    keep = slice(k_know, nt)
    tt = t[keep]
    out = {k: np.zeros((tt.size, nmax + 1), dtype=np.complex64) for k in ('X', 'dX', 'ddXm', 'ddXp')}
    tau = tt - t_know
    R = rm.R
    short = np.zeros(nmax + 1)
    for n in range(0, nmax + 1):
        A, b = r34.reduced_matrix(rm, n, c0=c0)
        shape = float(r34.footprint(n, nk, R, foot))
        amp = shape / (2 * math.pi * R) if n == 0 else shape / (math.pi * R)

        zn = 0.0
        if zone is not None:
            # lines in a zone at the sled pull down with the sled's whole outward pull, where the sled really is
            xz = 0.5 * n * (0.0 if zone == 'ring' else zone) / R
            zn = 1.0 if n == 0 else (0.0 if zone == 'ring' else math.sin(xz) / xz)

        def g_of(P):
            fo, tho, fn, thn = P
            return amp * ((fn - zn * np.maximum(fn, 0.0)) * np.exp(1j * n * thn) - (fo - zn * np.maximum(fo, 0.0)) * np.exp(1j * n * tho))
        g_g, g_m, g_p = g_of(Pg), g_of(Pm), g_of(Pp)
        if n == 0:
            # the mean radius has no motion that grows: forward from the moment the controllers know, from the
            # old plan's own state (what the difference did to the mean radius before that is left to the brake)
            E = expm(A * h)
            Eg = [expm(A * (h - x_)) @ b * w_ * 0.5 * h for x_, w_ in zip(sg, GW)]
            z = np.zeros(6, dtype=complex)
            x = np.zeros((tt.size, 6), dtype=complex)
            gr = g_g.real
            for i in range(tt.size - 1):
                k = k_know + i
                if t[k] + 0.5 * h >= t_know:
                    z = E @ z
                    for q_ in range(4):
                        z = z + Eg[q_] * gr[k, q_]
                x[i + 1] = z
            out['X'][:, 0] = x[:, 0]
            out['dX'][:, 0] = x[:, 3]
            out['ddXm'][:, 0] = x @ A[3] + b[3] * g_m[keep].real
            out['ddXp'][:, 0] = x @ A[3] + b[3] * g_p[keep].real
            continue
        lam, V = np.linalg.eig(A)
        W = np.linalg.inv(V)
        beta = W @ b
        q = np.empty((nt, 6), dtype=complex)
        qk = np.empty(6, dtype=complex)
        for j in range(6):
            lj = lam[j]
            ck = beta[j] * 0.5 * h * (g_g * (np.exp(lj * (h - sg)) * GW)[None, :]).sum(axis=1)
            if lj.real <= grow_tol:
                a = np.exp(lj * h)
                y = lfilter([1.0], [1.0, -a], ck, zi=[0.0])[0]
                q[0, j] = 0.0
                q[1:, j] = y
            else:
                a = np.exp(-lj * h)
                qn = -beta[j] * g_m[-1] / lj
                d = -a * ck[::-1]
                y = lfilter([1.0], [1.0, -a], d, zi=[a * qn])[0]
                q[-1, j] = qn
                q[:-1, j] = y[::-1]
            # the state at t_know itself, which may lie inside a step
            if frac < 1e-9:
                qk[j] = q[k_know, j]
            else:
                sgf = 0.5 * frac * (1 + GX)
                gf = g_of(push(t[k_know] + sgf))
                qk[j] = np.exp(lj * frac) * q[k_know, j] + beta[j] * 0.5 * frac * np.sum(gf * np.exp(lj * (frac - sgf)) * GW)
        x = q[keep] @ V.T
        ddm = x @ A[3] + b[3] * g_m[keep]
        ddp = x @ A[3] + b[3] * g_p[keep]
        X, dX = x[:, 0].copy(), x[:, 3].copy()
        tq = np.maximum(tau, -h)
        for j in range(6):
            lj = lam[j]
            c = qk[j] * V[0, j]
            f2p = None
            if lj.real <= grow_tol:
                e = np.exp(lj * tq)
                f0, f1, f2 = e, lj * e, lj * lj * e
            elif free is not None:
                nu = max(lj.real, 1.0 / t_calm)
                w = 1j * lj.imag
                kk = lj.real + nu
                grow = np.exp(lj * np.minimum(tq, free))
                t2 = np.maximum(tq - free, 0.0)
                e = np.exp((w - nu) * t2)
                pre = tq < free - 1e-9
                f0 = np.where(pre, grow, grow * (1 + kk * t2) * e)
                f1 = np.where(pre, lj * grow, grow * (kk + (w - nu) * (1 + kk * t2)) * e)
                late = grow * (2 * kk * (w - nu) + (w - nu) ** 2 * (1 + kk * t2)) * e
                f2p = np.where(pre, lj * lj * grow, late)                       # just after each grid point
                f2 = np.where(tq < free + 1e-9, lj * lj * grow, late)           # just before it
                short[n] = abs(c)
            else:
                nu = max(lj.real, 1.0 / t_calm)
                w = 1j * lj.imag
                kk = lj.real + nu
                e = np.exp((w - nu) * tq)
                f0 = (1 + kk * tq) * e
                f1 = (kk + (w - nu) * (1 + kk * tq)) * e
                f2 = (2 * kk * (w - nu) + (w - nu) ** 2 * (1 + kk * tq)) * e
                short[n] = abs(c)
            X -= c * f0
            dX -= c * f1
            ddm -= c * f2
            ddp -= c * (f2 if f2p is None else f2p)
        out['X'][:, n], out['dX'][:, n], out['ddXm'][:, n], out['ddXp'][:, n] = X, dX, ddm, ddp
    out.update(t=tt, t_know=t_know, h=h, short=short, nmax=nmax)
    return out


class WithDelta:
    """A plan and what is added to it from the moment the controllers know better."""

    def __init__(self, base, delta):
        self.base, self.d = base, delta
        self.launch = base.launch

    def eval(self, tau):
        X, dX, ddX = self.base.eval(tau)
        d = self.d
        if tau < d['t_know']:
            return X, dX, ddX
        t, h = d['t'], d['h']
        x = (min(tau, t[-1] - 1e-9) - t[0]) / h
        k = min(int(x), t.size - 2)
        s = x - k
        h00, h10, h01, h11 = (1 + 2 * s) * (1 - s) ** 2, s * (1 - s) ** 2, s * s * (3 - 2 * s), s * s * (s - 1)
        a0, a1 = d['ddXp'][k].astype(complex), d['ddXm'][k + 1].astype(complex)
        n1 = d['nmax'] + 1
        X = X.copy()
        dX = dX.copy()
        ddX = ddX.copy()
        X[:n1] += h00 * d['X'][k] + h10 * h * d['dX'][k] + h01 * d['X'][k + 1] + h11 * h * d['dX'][k + 1]
        dX[:n1] += h00 * d['dX'][k] + h10 * h * a0 + h01 * d['dX'][k + 1] + h11 * h * a1
        ddX[:n1] += (1 - s) * a0 + s * a1
        return X, dX, ddX


TEST_N = os.environ.get('R35_N')                 # for a trial of the tool on a coarse ring: every ring run takes this many masses
SFX = ('_n' + TEST_N) if TEST_N else ''


def held35(**kw):
    """Round 34's arrangement (held34) with a release on the plan's grid."""
    par = r34.held34(**kw)
    par.setdefault('grid_release', True)
    if TEST_N:
        par['n'] = int(TEST_N)
        par['plan'] = {k: v for k, v in par.get('plan', {}).items() if k != 'nmax'}
    return par


def heavy_kw(**kw):
    d = dict(kind='heavy', ang0=0.0, t0=T0, **LEAD)
    d.update(kw)
    return d


def _plan_la(ld):
    """The launch as the plan has it, started at 0 at the angle 0."""
    d = {k: v for k, v in ld.items() if k not in ('kind', 'know', 'late', 't0', 'ang0')}
    return r34.LAUNCHES[ld.get('kind', 'heavy')](**d)


def with_aligned_plan(par):
    """The case with the plan's lead set so that the release of its first launch is on the plan's grid."""
    if not (par.get('grid_release') and par['launches']) or 'pre' in par.get('plan', {}):
        return par
    par = dict(par)
    la = _plan_la(par['launches'][0])
    par['plan'] = dict(par.get('plan', {}), pre=aligned_pre(la))
    return par


def ring_case(par):
    """One run of the particle ring (round 34's launch_case, with this round's additions).
    par as for round 34's held34, and:
      grid_release  the plan is read correctly through the release (OnGrid);
      actual        dict for Flight: what the sled really does (the plan is that of par['launches'][0]);
      know_at       s after the start of the launch at which the controllers know what the sled
                    really does and the plan is put right (None: never);
      t_calm        s, see delta_plan;
      thrust        dict(reaction=...): the motor's push along the ring (Part F);
      windows       list of (t_a, t_b, rec): parts of the run that are recorded more finely."""
    par_in = par
    par = with_aligned_plan(par)
    rg = Ring(n=par.get('n', 720), kb=1e4, **r33.ring_kw(par))
    dt = par['dt']
    nk = rg.nk
    lim = par.get('lim')
    ring_ = par.get('plan', {}).get('ring')
    S = r34.static_response(nk, lim=dict(k=lim['k'], c=lim['c']) if lim else None, ring=ring_)
    kappa = 1.0 / S.real
    law = r34.FollowRing34(rg, **par['law'])
    rg.law = law
    lines = r34.Lines34(rg, kappa, dt=dt, **par['lines']) if par.get('lines') else None
    if lim:
        rg.lim = r33.lim_hold(rg, **lim)
    di = r34.Director(rg, law, lines, par, S)
    law.owner = di
    rg.hold = di.hold
    info = dict(t_15mm=None, t_stop=None, short=None)
    for i, (L_, ld) in enumerate(zip(di.launches, par['launches'])):
        if par.get('grid_release'):
            L_['plan'] = OnGrid(L_['plan'], foot=par.get('foot'), zone=par.get('zone'), m_pair=rg.mc + rg.mk0)
        if i == 0 and par.get('late_fix'):
            L_['plan'] = Shifted(L_['plan'], par['late_fix']['late'], par['late_fix']['at'])
        if i == 0 and par.get('thrust') and par['thrust'].get('plan', True):
            L_['plan'] = WithDelta(L_['plan'], thrust_plan(_plan_la(ld), nk, (par['lines'] or {}).get('c0', 30.0), dict(k=lim['k'], c=lim['c']) if lim else None))
        if i == 0 and par.get('actual'):
            kw = {k: v for k, v in ld.items() if k not in ('kind', 'know', 'late')}
            L_['la'] = Flight(**dict(kw, **par['actual']))
            if par.get('know_at') is not None:
                kw0 = dict(kw, t0=0.0, ang0=0.0)
                old0 = r34.LAUNCHES[ld.get('kind', 'heavy')](**kw0)
                new0 = Flight(**dict(kw0, **par['actual']))
                a = par['actual']
                step = a.get('release_at', a.get('lost_at', a.get('shed_at')))
                t_from = step if step is not None else (-old0.lead if a.get('heavier', 1.0) != 1.0 else 0.0)
                d = delta_plan(old0, new0, par['know_at'], t_from, t_grid=(step if step is not None else old0.t_rel), nk=nk, foot=par.get('foot'),
                               c0=(par['lines'] or {}).get('c0', 30.0), lim=dict(k=lim['k'], c=lim['c']) if lim else None,
                               nmax=par.get('plan', {}).get('nmax'), t_calm=par.get('t_calm', 300.0), zone=par.get('zone'), ring=ring_, free=par.get('copy'), grow_tol=par.get('plan', {}).get('grow_tol', 1e-7))
                L_['plan'] = WithDelta(L_['plan'], d)
                info['short'] = d['short']
    if par.get('copy') and par.get('know_at') is not None:
        # for `copy` seconds from the moment the controllers know, the casing copies the cable fully in every shape
        t_ca = di.launches[0]['la'].t0 + par['know_at']
        t_cb = t_ca + par['copy']
        gam_keep, u_keep = law.gam_n.copy(), law.u
        u_full = rg.mc * (rg.v_cable + rg.v_casing) / (rg.mc + rg.mk0)

        def law_window(r, gap, gapdot):
            if t_ca - 1e-9 <= r.t < t_cb - 1e-9:
                law.gam_n[:] = 1.0
                law.u = u_full
            else:
                law.gam_n[:] = gam_keep
                law.u = u_keep
            return law(r, gap, gapdot)
        rg.law = law_window
    react = dict(f=0.0)
    thrust = par.get('thrust')
    if thrust:
        # Part F: the motor's push along the ring. The sled is pushed eastward with m dv/dt, so the casing is
        # pushed westward with the same force. The casing passes it along its own length (Section 11.6), so
        # every casing mass gets the same share. The LIMs' hold passes it on to the cable.
        base_hold = rg.hold
        la0 = di.launches[0]['la']

        def hold_with_thrust(r):
            fr, ft = base_hold(r)
            hh = 0.05
            v1 = float(la0.state(r.t + hh)[0][0])
            v0 = float(la0.state(r.t - hh)[0][0])
            m_ = float(la0.state(r.t)[2][0])
            push = m_ * (v1 - v0) / (2 * hh)                     # N, eastward on the sled
            react['f'] = push
            react['max'] = max(react.get('max', 0.0), abs(push))
            return fr, ft - push / nk
        rg.hold = hold_with_thrust
    hook = None
    if par.get('hook'):
        # a later round's additions to the run: 'module:function', called with the parts of the run; it gives back
        # an object with record() (values to keep at each record) and finish() (values for the result)
        mod_, fn_ = par['hook'].split(':')
        hook = getattr(__import__(mod_), fn_)(rg=rg, di=di, law=law, lines=lines, par=par)
    if par.get('start'):
        with open(os.path.join(LOGS, par['start']), 'rb') as f:
            r34.set_state(rg, law, lines, pickle.load(f))
    rg._acc()
    e0, l0 = rg.energy() - rg.work_bearing - rg.work_outside - rg.work_mass, rg.ang_momentum()
    t_last = max([L_['la'].t0 + L_['la'].t_done for L_ in di.launches], default=0.0)
    t_end = par.get('t_end', t_last + par['t_after'])
    t_end = dt * round(t_end / dt)
    windows = par.get('windows', ())
    out = {k: [] for k in ('t', 'gap', 'gap_far', 'gap_near', 'dep_far', 'fl', 'lim', 'slide', 'ten', 'e_resid', 'modes', 'plan_modes', 'sled', 'react', 'fzone')}
    snaps = {}
    snap_t = sorted(par.get('snaps', ()))
    saves = sorted(par.get('saves', ()))                 # (time, file name)
    nmodes = par.get('nmodes', 12)
    ok = True
    prog_next, wall0 = rg.t + 1800.0, time.time()
    while rg.t < t_end - 0.5 * dt:
        # (every time is counted in whole steps: a mark that falls inside a step belongs to the step's end)
        step = par['rec']
        for a_, b_, r_ in windows:
            if a_ - 0.5 * dt <= rg.t < b_ - 0.5 * dt:
                step = r_
        t1 = min(rg.t + step, t_end)
        for a_, b_, r_ in windows:
            if rg.t < a_ - 0.5 * dt < t1:
                t1 = a_
        if saves and rg.t >= saves[0][0] - 0.5 * dt:
            with open(os.path.join(LOGS, saves.pop(0)[1]), 'wb') as f:
                pickle.dump(r34.get_state(rg, law, lines), f)
        if saves and rg.t < saves[0][0] - 0.5 * dt < t1:
            t1 = saves[0][0]
        t1 = max(dt * round(t1 / dt), dt * (round(rg.t / dt) + 1))
        di.reset_max()
        lim_max = 0.0
        nsub = max(1, int(round((t1 - rg.t) / min(step, 10.0))))
        for ts_ in np.linspace(rg.t, t1, nsub + 1)[1:]:
            rg.run(ts_, dt)
            if rg.lim is not None:
                lim_max = max(lim_max, float(np.abs(rg.f_lim).max() / rg.dlk))
        mx = di.mx
        out['t'].append(rg.t)
        for k in ('gap', 'gap_far', 'gap_near', 'dep_far', 'fl', 'fzone'):
            out[k].append(mx[k])
        out['lim'].append(lim_max)
        out['slide'].append(float(np.abs(getattr(rg, 'lim_ds', np.zeros(1))).max()))
        out['ten'].append(float(rg.ten.mean()))
        out['e_resid'].append(rg.energy() - rg.work_bearing - rg.work_outside - rg.work_mass - e0)
        out['modes'].append(rg.shape_modes('casing', nmodes))
        uh = np.fft.rfft(di.u_ref) / nk
        pm = 2 * np.abs(uh[:nmodes + 1])
        pm[0] = uh[0].real
        out['plan_modes'].append(pm)
        out['sled'].append(di.sled[0] if di.sled else (0.0, 0.0, 0.0))
        out['react'].append(react.get('f', 0.0))
        if hook is not None:
            for k_, v_ in hook.record().items():
                out.setdefault(k_, []).append(v_)
        if info['t_15mm'] is None and mx['gap_far'] > 0.015:
            info['t_15mm'] = rg.t
        if rg.t >= prog_next:
            print('   [%d] %5.2f h of %5.2f h, %4.0f min of computing: gap far %.2f mm, near %.2f mm, line stations %.3f MN'
                  % (os.getpid(), rg.t / 3600.0, t_end / 3600.0, (time.time() - wall0) / 60.0, 1e3 * mx['gap_far'], 1e3 * mx['gap_near'], mx['fl'] / 1e6), flush=True)
            prog_next += 1800.0
        while snap_t and rg.t >= snap_t[0] - 1e-6:
            ts_ = snap_t.pop(0)
            rk, thk = rg.polar_casing()
            snaps[ts_] = dict(t=rg.t, u=rk - rg.r0, ref=rg.rref - rg.r0, plan=di.u_ref.copy(), gap=rg.gap.copy(), sled=list(di.sled),
                              f_lines=(lines.station_pull.copy() if lines is not None else None))
        if mx['gap'] > par.get('gap_stop', 1.0) or not np.isfinite(mx['gap']):
            ok = False
            info['t_stop'] = rg.t
            break
    res = {k: np.array(v) for k, v in out.items()}
    res.update(par=par_in, ok=ok, snaps=snaps, t_15mm=info['t_15mm'], t_stop=info['t_stop'], short=info['short'], tension0=rg.tension0, e0=e0,
               l_change=rg.ang_momentum() - l0, l0=l0, wall=time.time() - wall0, nk=nk,
               launches=[dict(t0=L_['la'].t0, t_rel=L_['la'].t0 + L_['la'].t_rel, t_stop=L_['la'].t0 + L_['la'].t_stop, ang0=L_['la'].ang0, name=L_['la'].name,
                              t_event=L_['la'].t0 + getattr(L_['la'], 't_event', L_['la'].t_rel)) for L_ in di.launches],
               react_max=react.get('max', 0.0))
    if hook is not None:
        res.update(hook.finish())
    return res


def prepare(par):
    """Work out the plans of a case ahead (so that runs side by side do not write the same file)."""
    r34.prepare_plans(with_aligned_plan(par))


def spans_row(r, spans):
    """Largest values in each span (t_a, t_b): gap far mm, gap near mm, casing off plan mm, station MN, LIM N/m."""
    t = r['t']
    rows = []
    for a, b in spans:
        m = (t > a + 1e-6) & (t <= b + 1e-6)
        if not m.any():
            rows.append(None)
            continue
        rows.append((1e3 * r['gap_far'][m].max(), 1e3 * r['gap_near'][m].max(), 1e3 * r['dep_far'][m].max(), r['fl'][m].max() / 1e6, r['lim'][m].max()))
    return rows


def run_ring(log, cases, pkl):
    seen = set()
    for _, par in cases:
        key = repr(sorted((k, repr(v)) for k, v in with_aligned_plan(par).items() if k in ('launches', 'loads', 'n', 'plan', 'foot', 'lim', 'lines', 'zone', 'ease')))
        if key not in seen:
            prepare(par)
            seen.add(key)
    t0 = time.time()
    res = pmap(ring_case, [par for _, par in cases])
    save(pkl, [(name, r) for (name, _), r in zip(cases, res)])
    log('(%.0f min of computing: %s)' % ((time.time() - t0) / 60.0, ', '.join('%.0f' % (r['wall'] / 60.0) for r in res)))
    log('')
    return res


def release_table(log, cases, res, t_rel, t_start=T0):
    spans = [(t_start, t_rel - 600.0), (t_rel - 600.0, t_rel - 60.0), (t_rel - 60.0, t_rel + 60.0), (t_rel + 60.0, t_rel + 600.0), (t_rel + 600.0, t_rel + 1200.0)]
    log('  largest in each part of the run: gap error away from the sled, mm (near the sled in brackets) | line stations MN | LIMs N/m')
    log('  %-58s %15s %15s %15s %15s %15s | %6s | %6s' % ('', 'launch', '10 to 1 min', '1 min before', '1 to 10 min', '10 to 20 min', '', ''))
    log('  %-58s %15s %15s %15s %15s %15s | %6s | %6s' % ('', 'to 10 min before', 'before', 'to 1 min after', 'after', 'after', '', ''))
    for (name, _), r in zip(cases, res):
        rows = spans_row(r, spans)
        cells = ' '.join(('%7.2f (%5.2f)' % (x[0], x[1])) if x else '%15s' % '-' for x in rows)
        ok = [x for x in rows if x]
        log('  %-58s %s | %6.2f | %6.3f%s' % (name[:58], cells, max(x[3] for x in ok), max(x[4] for x in ok), '' if r['ok'] else '   STOPPED at %.0f s' % r['t_stop']))


def part_b2(quick=False):
    """Part B item 2: the ring model's figure at the release, taken to where it has settled."""
    log = Log('partB2_release_on_the_ring.txt')
    la = _plan_la(heavy_kw())
    tr = T0 + la.t_rel
    te = (T0 + 300.0) if quick else tr + 1200.0
    win = [(tr - 660.0, tr + 1260.0, 5.0)]
    base = dict(launches=[heavy_kw()], t_end=te, windows=win, rec=20.0)
    cases = [
        ('720 masses, round 34\'s reading of the plan', held35(grid_release=False, **base)),
        ('720 masses, the release on the plan\'s grid', held35(**base)),
        ('720 masses, on the grid, LIMs\' hold allowed 5 N/m', held35(lim=dict(cap=5.0), **base)),
        ('1,440 masses, on the grid', held35(n=1440, plan=dict(nmax=500), **base)),
    ]
    if not quick:
        cases += [
            ('1,440 masses, on the grid, LIMs\' hold allowed 5 N/m', held35(n=1440, plan=dict(nmax=500), lim=dict(cap=5.0), **base)),
            ('2,880 masses, on the grid', held35(n=2880, plan=dict(nmax=500), **base)),
            ('2,880 masses, on the grid, LIMs\' hold allowed 5 N/m', held35(n=2880, plan=dict(nmax=500), lim=dict(cap=5.0), **base)),
        ]
    else:
        cases = cases[:2]
    log('Part B, item 2 (SIM): the heavy launch on the ring as in round 34 Part A item 2, up to 20 min after the release at %.1f s.' % tr)
    log('The loaded sled comes on over 30 min and stands 10 min before the launch (round 34: 3 h). The push is spread over 185 km as in round 34.')
    res = run_ring(log, cases, 'partB2_results.pkl')
    release_table(log, cases, res, tr)
    log.close()


# =====================================================================================
# The release in the fine model (Part B item 1, Part D item 1): FORMULA T2 and SIM
# =====================================================================================
class PairStep:
    """The bounded answer of the pair on a straight stretch to a pull that travels with the
    sled and stops at a known moment (T2). The pull f0(x) (N/m, the commanded support of the
    spacecraft as it lies at the moment of release) travels toward falling x at V and is
    taken away at tau = 0. For each wavenumber k the pair has one motion that grows,
    exp((b k - i a k) tau), and one that dies. Before the release only the growing one is
    there, at the size that leaves nothing growing afterward; after it the shape that
    travels with the missing pull, and the dying one. Worked out on a grid of N points d
    apart that closes on itself (the mean is the whole pair's even acceleration).

    causal: the answer that starts from nothing at the release (the release was not known
    ahead): the same less the growing motion, P exp(ikV tau) + Am exp(s- tau) - Ap exp(s+ tau).
    For a cable on which the pair carries waves (s+ and s- are then -i (a -+ s) k) this is
    the pair's true answer: two fronts leave the place of release at a - s and a + s. For the
    present cable it grows at every wavelength and is of no use as it stands."""

    def __init__(self, V, f0, d, mk=M_CASING, causal=False):
        N = f0.size
        self.N, self.d, self.V = N, d, V
        k = 2 * np.pi * np.fft.rfftfreq(N, d)
        F = np.fft.rfft(f0)
        M = M_CABLE + mk
        a = M_CABLE * V_REL / M
        q_ = M_CABLE * mk * V_REL**2 - M * T_BOOK
        D = stiff(V, mk)
        k1 = np.where(k > 0, k, 1.0)
        P = -F / (k1 * k1 * D)
        if causal and q_ >= 0 and math.sqrt(q_) / M < 0.01 * a:
            # a cable at the edge: the two motions differ by a few m/s. The answer that starts at the release is worked out
            # with that difference taken as two wave speeds (for the cable at the edge 12 m/s to either side of a), which
            # changes nothing at wavelengths of over a kilometer within a minute and keeps the short ones from growing
            q_ = -q_
        if q_ >= 0:
            b = math.sqrt(q_) / M
            sp = (b - 1j * a) * k
            sm = (-b - 1j * a) * k
        else:
            s_ = math.sqrt(-q_) / M
            sp = -1j * (a - s_) * k
            sm = -1j * (a + s_) * k
        self.causal = causal
        den = np.where(k > 0, sp - sm, 1.0)
        self.Ap = np.where(k > 0, P * (1j * k * V - sm) / den, 0.0)
        self.Am = np.where(k > 0, P * (1j * k * V - sp) / den, 0.0)
        self.P = np.where(k > 0, P, 0.0)
        self.k, self.sp, self.sm = k, sp, sm
        self.acc0 = F[0].real / N / M             # the even acceleration of the pair after the release
        self.ikV = 1j * k * V

    def fields(self, tau):
        """c, dc/dt, d2c/dt2, dc/dx on the grid at the time tau after the release (m, m/s, m/s2, rad)."""
        if tau < 0:
            e = self.Ap * (0.0 if self.causal else 1.0) * np.exp(self.sp * tau)
            c, ct, ctt = e, self.sp * e, self.sp**2 * e
            m0 = (0.0, 0.0, 0.0)
        else:
            e1 = self.P * np.exp(self.ikV * tau)
            e2 = self.Am * np.exp(self.sm * tau)
            c, ct, ctt = e1 + e2, self.ikV * e1 + self.sm * e2, self.ikV**2 * e1 + self.sm**2 * e2
            if self.causal:
                e3 = -self.Ap * np.exp(self.sp * tau)
                c, ct, ctt = c + e3, ct + self.sp * e3, ctt + self.sp**2 * e3
            m0 = (0.5 * self.acc0 * tau * tau, self.acc0 * tau, self.acc0)
        N = self.N
        out = [np.fft.irfft(x, N) + m for x, m in zip((c, ct, ctt), m0)]
        out.append(np.fft.irfft(1j * self.k * c, N))
        return out


class _Blown(Exception):
    pass


def _set_gam(law, gam):
    """Change how much of the cable's departure the casing copies (1 / gam) in mid-run."""
    law.c = law.c * math.sqrt(law.gam / gam)
    law.gam = gam
    law.u = gam * law._mc * law._v / (gam * law._mc + M_CASING)


def _with_cable(cab, func, par):
    """Run func(par) with another cable in place of the present one (this module's figures only, put back afterward)."""
    g = globals()
    old = {k: g[k] for k in ('M_CABLE', 'V_REL', 'T_BOOK', 'EA_CABLE')}
    g.update(M_CABLE=cab['mc'], V_REL=cab['v'], T_BOOK=cab['tension'], EA_CABLE=cab['ea'])
    try:
        return func(par)
    finally:
        g.update(old)


def release_case(par):
    """The design sled passes over a long fine stretch at the fixed speed V and lets the
    spacecraft go at the place x_r.

    mode 'planned': the release is in the plan. The reference is the steady path of the
    loaded sled plus the bounded answer to the loss of the spacecraft's pull (PairStep),
    which reaches the stretch before the release. The support is commanded for the
    spacecraft only on the casing that the spacecraft will really pass over. What that
    changes for the cable against the reference is worked out ahead (a cable alone under
    the difference, as round 33 worked out its reference) and is part of the plan.
    mode 'unplanned': the controllers hold the plan of a sled that keeps its spacecraft.
    They learn of the release `delay` seconds after it. Until then the tracks go on pulling
    as if the spacecraft were there. From then on the support is commanded for what is on
    the track, and the casing that was moved in the gap for a spacecraft that did not come
    is brought back with the tracks' rated force. The reference stays the old plan.

    par: V, span (400e3), x_r (m, 260e3), t_pre (s the run starts before the release), mode, delay.

    The addition of 13 December (unplanned mode):
      cable    dict(mc, v, tension, ea): another cable than the present one;
      ref_new  the reference from the moment the controllers know (None: the old plan stays).
               'pair': the old plan plus the pair's own answer to the loss of the spacecraft's
               pull, started at the release (PairStep, causal; for a cable on which the pair
               carries waves). 'own': the empty sled's steady path, and the bend the spacecraft
               had made at the place of release kept as a smooth standing shape. A casing that
               copies fully takes from its reference only what is sharper than the law's
               smoothing length, so 'own' tells it nothing but the empty sled's own bend.
      copy     s: from the moment the controllers know, the casing copies the cable fully (gam 1,
               riding brake copy_tau, default none) for this long, with the reference 'own'. The
               two-thirds law then comes back, about the path the smoothed cable is found on at
               that moment, carried on at the rate it has there (keep_rate, default) or held
               still, with the empty sled's steady path added as the sled goes on."""
    cab = par.get('cable')
    if cab and not par.get('_cable_set'):
        return _with_cable(cab, release_case, dict(par, _cable_set=True))
    V = par['V']
    span = par.get('span', 400e3)
    d = par.get('d', 20.0)
    dt = par.get('dt', 0.8e-3)
    mode = par.get('mode', 'planned')
    delay = par.get('delay', 0.0)
    c0, c1 = 5e3, span - 5e3
    lawp = dict(k=1e7, gam=1.5, tau=1.0, lf=5e3, ref='known')
    lawp.update(par.get('law', {}))
    law = FollowFine35(mc=M_CABLE, v=V_REL, **lawp)
    st = Stretch(span=span, guide=10e3, d=d, v=V_REL, tension=T_BOOK, mc=M_CABLE, ea=EA_CABLE, casing=True, dk=d, casing_from=c0, casing_to=c1, law=law)
    xk = st.xk
    nk = st.nk
    sweep = V * dt
    sh = SledShape(V, smear=(st.dk, sweep))
    sh_own = SledShape(V, smear=(st.dk, sweep), craft=0.0)       # the empty sled
    copy = par.get('copy')
    ref_new = par.get('ref_new', 'own' if copy is not None else None)
    tau_keep = lawp['tau']
    margin = 3 * lawp['lf']
    x_r = par.get('x_r', 0.65 * span)
    n_pre = int(round(par.get('t_pre', 3.0) / dt))
    x_start = min(x_r + V * n_pre * dt, c1 - margin - 2e3)
    n_pre = int(round((x_start - x_r) / sweep))
    x_start = x_r + n_pre * sweep
    t_r = n_pre * dt
    x_stop = c0 + margin + SLED_LEN + 1e3
    t_end = min((x_start - x_stop) / V, t_r + par.get('t_post', 1e9))
    inner = (xk > c0 + margin) & (xk < c1 - margin)
    share = 1.0 - M_CASING * V * V / sh.D
    U = V + V_REL
    # the share of the spacecraft's impulse that each casing mass gets before the release
    w_node = (xk > x_r).astype(float)
    jj = np.arange(-int((CRAFT_LEN + 400.0) / sweep) - 2, int((CRAFT_LEN + 400.0) / sweep) + 3)
    tot = np.zeros(nk)
    bef = np.zeros(nk)
    for j in jj:
        qj = sh.at('q_craft', xk - (x_r - j * sweep))          # the spacecraft's push at the step j after the release
        tot += qj
        if j < 0:
            bef += qj
    near = np.abs(xk - x_r) < CRAFT_LEN + 300.0
    w_node[near] = bef[near] / tot[near].max()
    # the plan
    step = None
    lin = np.zeros(3)
    if mode == 'planned':
        N = 1 << int(math.ceil(math.log2((span + 10e3 + 60e3) / d)))
        m0 = int(round((c0 + 12e3) / d))
        x_org = xk[0] - m0 * d                         # the casing masses are points of the grid
        xg = x_org + d * np.arange(N)
        f0 = np.interp(xg - x_r, sh.xi, sh.c_craft, left=0.0, right=0.0)
        step = PairStep(V, f0, d)
        xw = xg[:m0 + nk + int(8e3 / d)]               # the window that is used: from 12 km before the casing to 3 km past the stretch's end
        ir = int(round((x_r - x_org) / d))
        c, ct, ctt, cx = step.fields(-t_r)
        lin[:] = (c[ir], cx[ir], ct[ir])               # a straight line in x and t is a path the pair, the cable and the casing all keep; taken out

    def plan_at(t):
        """The release's part of the reference on the window: c, its rate at a fixed place, its acceleration, its slope."""
        c, ct, ctt, cx = step.fields(t - t_r)
        nw = xw.size
        L = lin[0] + lin[1] * (xw - x_r) + lin[2] * t
        return c[:nw] - L, ct[:nw] - lin[2], ctt[:nw], cx[:nw] - lin[1]

    step_c, sl_c, yc_keep = None, None, None
    if ref_new == 'pair':
        N = 1 << int(math.ceil(math.log2((span + 10e3 + 60e3) / d)))
        m0 = int(round((c0 + 12e3) / d))
        xg = xk[0] - m0 * d + d * np.arange(N)
        step_c = PairStep(V, np.interp(xg - x_r, sh.xi, sh.c_craft, left=0.0, right=0.0), d, causal=True)
        sl_c = slice(m0, m0 + nk)
    if ref_new == 'own':
        yc_keep = law._smooth(st, sh.at('Y', xk - x_r) - sh_own.at('Y', xk - x_r))
    shadow = None
    if mode == 'planned':
        shadow = Stretch(span=span, guide=10e3, d=d, v=V_REL, tension=T_BOOK, mc=M_CABLE, ea=EA_CABLE)
    gp = np.zeros((2, nk))
    state = dict(t=0.0, a=np.zeros(nk), R=np.zeros(nk), eps=np.zeros(nk), know=False, cur=None, phase=0, ref0=None, rate0=None, t_sw=None, stop=None)
    a_max = r33.RATE_COMP / M_CASING
    w_rec = par.get('w_rec', 60.0)
    ltot = st.ltot
    g_blend = 6e3

    def cable_plan_at(xm, t, cur):
        """The planned path of the cable at the places xm (within the stretch and its guide) and the rate of a piece of cable there."""
        xc = x_start - V * t
        y = sh.at('Y', xm - xc)
        vy = U * sh.at('dY', xm - xc)
        if cur is not None:
            c, ct, ctt, cx = cur
            y = y + np.interp(xm, xw, c)
            vy = vy + np.interp(xm, xw, ct) + V_REL * np.interp(xm, xw, cx)
        return y, vy

    def guide_force(s, xm):
        """In the guide the cable is brought from where the plan has it at the far end to where the plan has it at the near end."""
        f = np.zeros(s.n)
        ing = xm > s.span
        if not ing.any():
            return f
        xi = xm[ing]
        ramp = np.minimum(1.0, np.minimum(xi - s.span, s.ltot - xi) / s.ramp_len)
        u = np.clip((xi - s.span) / g_blend, 0.0, 1.0)
        w = u * u * (3 - 2 * u)
        dw = 6 * u * (1 - u) / g_blend
        y1, v1 = cable_plan_at(xi, s.t, state['cur'])
        y2, v2 = cable_plan_at(xi - s.ltot, s.t, state['cur'])
        yt = (1 - w) * y1 + w * y2
        vt = (1 - w) * v1 + w * v2 + V_REL * dw * (y2 - y1)
        f[ing] = s.m * ramp * (s.wg**2 * yt + 2 * s.zg * s.wg * vt)
        return f
    st.cable_force = guide_force
    if shadow is not None:
        shadow.cable_force = lambda s_, xm: -np.interp(xm, xk, state['R'], left=0.0, right=0.0) * s_.d

    def mover(s, t):
        xc = x_start - V * t
        xr = xk - xc
        own = sh.at('own', xr)
        cc = sh.at('c_craft', xr)
        qc = sh.at('q_craft', xr)
        dt_ = t - state['t']
        released = t >= t_r - 1e-9
        yref = sh.at('Y', xr)
        rate = V * sh.at('dY', xr)
        acc = V * V * sh.at('ddY', xr)
        if mode == 'planned':
            cur = plan_at(t)
            state['cur'] = cur
            sl = slice(m0, m0 + nk)
            yref = yref + cur[0][sl]
            rate = rate + cur[1][sl]
            acc = acc + cur[2][sl] - (0.0 if released else 0.0)
            # the loaded sled's steady path has the spacecraft's pull in it for all time; after the release the answer to its loss takes it out
            q = own + (0.0 if released else 1.0) * qc
            cmd = own + cc * w_node
            a_new = (cmd - q) / M_CASING
            state['R'] = cc * (w_node - (0.0 if released else 1.0))
            if dt_ > 0:
                shadow.step(dt_)
                xs_, ys_ = shadow.profile()
                eps = np.interp(xk, xs_, ys_)
                law.cable_plan = (eps, (eps - state['eps']) / dt_)
                state['eps'] = eps
        else:
            know = t >= t_r + delay - 1e-9
            q = own + (0.0 if released else 1.0) * qc
            if not know:
                cmd = own + cc
                a_new = (cmd - (own + qc)) / M_CASING             # what the controllers believe
            else:
                if not state['know']:
                    # they learn: the casing's planned movement in the gap is put to where the casing really is
                    gp[0] = s.gap.copy()
                    gp[1] = s.gapdot.copy()
                    state['know'] = True
                a_new = np.clip(-w_rec**2 * gp[0] - 2 * w_rec * gp[1], -a_max, a_max)
                cmd = own + M_CASING * a_new
                if ref_new == 'pair':
                    cur_ = step_c.fields(t - t_r)
                    yref = yref + cur_[0][sl_c]
                    rate = rate + cur_[1][sl_c]
                    acc = acc + cur_[2][sl_c]
                elif ref_new == 'own':
                    yref = sh_own.at('Y', xr) + yc_keep
                    rate = V * sh_own.at('dY', xr)
                    acc = V * V * sh_own.at('ddY', xr)
                if copy is not None:
                    full = t < t_r + delay + copy - 1e-9
                    if full and state['phase'] == 0:
                        _set_gam(law, 1.0)
                        law.tau = par.get('copy_tau', 0.0)
                        state['phase'] = 1
                    if not full and state['phase'] == 1:
                        _set_gam(law, lawp['gam'])
                        law.tau = tau_keep
                        state['phase'] = 2
                        state['ref0'] = law._smooth(s, s.yk - s.gap) - sh_own.at('Y', xr)
                        if par.get('keep_rate', True):
                            state['rate0'] = law._smooth(s, s.vyk - s.gapdot) - V * sh_own.at('dY', xr)
                        state['t_sw'] = t
                    if state['phase'] == 2:
                        yref = state['ref0'] + sh_own.at('Y', xr)
                        rate = V * sh_own.at('dY', xr)
                        acc = V * V * sh_own.at('ddY', xr)
                        if state['rate0'] is not None:
                            yref = yref + state['rate0'] * (t - state['t_sw'])
                            rate = rate + state['rate0']
        if dt_ > 0:
            gp[0] += dt_ * gp[1] + 0.5 * dt_ * dt_ * state['a']
            gp[1] += 0.5 * dt_ * (state['a'] + a_new)
        state['a'] = a_new
        state['t'] = t
        state['xc'] = xc
        s.yref = yref
        law.ref_rate = rate
        return q, cmd + M_CASING * acc

    # the start: the steady state that travels with the loaded sled, and the release's part of the plan as it is then
    n_gp = int(math.ceil((c1 - x_start + sh.zone / 2 + sh.edge + CRAFT_LEN + 200.0) / sweep))
    for j in range(n_gp, -1, -1):
        xr_ = xk - (x_start + V * j * dt)
        a_new = (sh.at('c_craft', xr_) * w_node - sh.at('q_craft', xr_)) / M_CASING if mode == 'planned' else (sh.at('c_craft', xr_) - sh.at('q_craft', xr_)) / M_CASING
        if j < n_gp:
            gp[0] += dt * gp[1] + 0.5 * dt * dt * state['a']
            gp[1] += 0.5 * dt * (state['a'] + a_new)
        state['a'] = a_new
    cur = plan_at(0.0) if mode == 'planned' else None
    state['cur'] = cur
    xr0 = xk - x_start
    yk0 = sh.at('Y', xr0)
    vk0 = V * sh.at('dY', xr0)
    if cur is not None:
        yk0 = yk0 + cur[0][m0:m0 + nk]
        vk0 = vk0 + cur[1][m0:m0 + nk]
    st.yk = yk0 + gp[0]
    st.vyk = vk0 + gp[1]
    xm = st.x % ltot
    y1, v1 = cable_plan_at(xm, 0.0, cur)
    y2, v2 = cable_plan_at(xm - ltot, 0.0, cur)
    u = np.clip((xm - span) / g_blend, 0.0, 1.0)
    w = u * u * (3 - 2 * u)
    st.y = (1 - w) * y1 + w * y2
    st.vy = (1 - w) * v1 + w * v2 + V_REL * (6 * u * (1 - u) / g_blend) * (y2 - y1)
    law.plan = gp
    st.moving.append(mover)
    st._acc()

    zone_half = sh.zone / 2 + sh.edge
    names = ('at the spacecraft', 'along the sled', 'within 5 km of the place of release', 'elsewhere behind the sled', 'ahead of the sled')
    series = {k: [] for k in ('t', 'err', 'gap', 'err_rel', 'gap_rel', 'eps', 'gp', 'ref', 'fb', 'pull', 'move')}
    peak_before = {n_: 0.0 for n_ in names}
    peak_after = {n_: 0.0 for n_ in names}
    snaps = {}
    snap_t = sorted(par.get('snaps', ()))

    def rec(s):
        eps = state['eps']
        e = np.abs(s.gap - (gp[0] - eps))
        xr = xk - state['xc']
        peak = peak_after if s.t >= t_r - 1e-9 else peak_before
        at_rel = np.abs(xk - x_r) <= 5e3
        masks = (np.abs(xr) <= zone_half, (xr < -zone_half) & (xr >= CRAFT_LEN / 2 - SLED_LEN), at_rel, (xr > zone_half) & ~at_rel, xr < CRAFT_LEN / 2 - SLED_LEN)
        for n_, m in zip(names, masks):
            m = m & inner
            if m.any():
                peak[n_] = max(peak[n_], float(e[m].max()))
        series['t'].append(s.t - t_r)
        series['err'].append(float(e[inner].max()))
        series['gap'].append(float(np.abs(s.gap[inner]).max()))
        m = at_rel & inner
        series['err_rel'].append(float(e[m].max()))
        series['gap_rel'].append(float(np.abs(s.gap[m]).max()))
        series['eps'].append(float(np.abs(eps[inner]).max()))
        series['gp'].append(float(np.abs(gp[0][inner]).max()))
        series['ref'].append(float(np.abs((s.yref - sh.at('Y', xr))[inner]).max()))
        series['fb'].append(float(np.abs(law.f_feedback[inner]).max()))
        series['pull'].append(float(np.abs(s.fb_last[inner]).max()))
        series['move'].append(float(np.abs(s.yk - sh.at('Y', xr))[inner].max()))
        if not math.isfinite(series['gap'][-1]) or series['gap'][-1] > par.get('gap_stop', 5.0):
            raise _Blown()
        while snap_t and s.t - t_r >= snap_t[0] - 1e-9:
            ts_ = snap_t.pop(0)
            snaps[ts_] = dict(x=xk - x_r, xs=state['xc'] - x_r, gap=s.gap.copy(), err=(s.gap - (gp[0] - eps)).copy(), ref=(s.yref - sh.at('Y', xr)).copy(), yk=s.yk.copy(), inner=inner.copy())

    t0 = time.time()
    try:
        st.run(t_end, dt, rec_every=par.get('rec', 0.004), rec=rec)
    except _Blown:
        state['stop'] = st.t - t_r
    return dict(par=par, V=V, t_r=t_r, x_r=x_r, t_end=t_end, f_craft=sh.f_craft, corner=sh.corner, zone=sh.zone, peak_before=peak_before, peak_after=peak_after, stopped=state['stop'], D=sh.D,
                series={k: np.array(v) for k, v in series.items()}, snaps=snaps, wall=time.time() - t0, names=names, lin=lin)


def _first_over(t, y, lim):
    i = np.nonzero((t >= 0) & (y > lim))[0]
    return float(t[i[0]]) if i.size else None


def part_b1(quick=False):
    """Part B item 1: the planned release of the spacecraft at 30 km/s in the fine model."""
    log = Log('partB1_release_in_the_fine_model.txt')
    log('Part B, item 1 (SIM, FORMULA T2): the design sled at 30 km/s over a fine straight stretch of 400 km (20 m masses, bearing 1e7 N/m2) lets the')
    log('spacecraft go 3 s into the run. The release is in the plan: the reference is the steady path of the loaded sled plus the pair\'s bounded')
    log('answer to the loss of the spacecraft\'s pull, which is on the stretch before the release.')
    log('')
    cases = [('30 km/s, release planned', dict(V=30e3, snaps=(-2.0, -1.0, -0.2, 0.2, 1.0, 3.0, 6.0)))]
    if not quick:
        cases += [('20 km/s, release planned', dict(V=20e3, snaps=(-2.0, -0.2, 0.2, 1.0, 3.0, 6.0))),
                  ('10 km/s, release planned', dict(V=10e3, snaps=(-2.0, -0.2, 0.2, 1.0, 3.0, 6.0))),
                  ('30 km/s, release planned, stretch of 250 km', dict(V=30e3, span=250e3, snaps=(-2.0, -0.2, 0.2, 1.0, 3.0)))]
    res = pmap(release_case, [c[1] for c in cases])
    save('partB1_results.pkl', [(c[0], r) for c, r in zip(cases, res)])
    for (name, _), r in zip(cases, res):
        s = r['series']
        log('  %s: spacecraft\'s pull %.1f MN, the run covers %.2f s before the release and %.2f s after it (%.0f s of computing)' % (name, -r['f_craft'] / 1e6, r['t_r'], r['t_end'] - r['t_r'], r['wall']))
        log('     the release\'s part of the reference moves the casing on the stretch by up to %.3f m before the release and %.3f m in the run;' % (s['ref'][s['t'] < 0].max(), s['ref'].max()))
        log('     the cable\'s planned movement off the reference (tracks that do not pull where no spacecraft will pass) is up to %.2f mm; the casing\'s planned movement in the gap %.2f mm' % (1e3 * s['eps'].max(), 1e3 * s['gp'].max()))
        log('     largest gap error off the plan, mm:  %s' % ' | '.join(r['names']))
        log('        before the release                %s' % ' | '.join('%.3f' % (1e3 * r['peak_before'][n_]) for n_ in r['names']))
        log('        after the release                 %s' % ' | '.join('%.3f' % (1e3 * r['peak_after'][n_]) for n_ in r['names']))
        log('     the tracks\' largest pull %.0f kN/m, of which the law adds %.1f kN/m' % (s['pull'].max() / 1e3, s['fb'].max() / 1e3))
        for ts_ in sorted(r['snaps']):
            sn = r['snaps'][ts_]
            xs = (-100e3, -50e3, -20e3, -10e3, -5e3, -2e3, 0.0, 2e3, 5e3, 10e3, 20e3, 50e3, 100e3)
            ok = [x for x in xs if sn['x'][sn['inner']].min() <= x <= sn['x'][sn['inner']].max()]
            log('     %+5.1f s (sled %+6.1f km from the place of release); km from that place: %s' % (ts_, sn['xs'] / 1e3, ' '.join('%8.0f' % (x / 1e3) for x in ok)))
            log('         release\'s part of the reference, m:                      %s' % ' '.join('%8.3f' % np.interp(x, sn['x'], sn['ref']) for x in ok))
            log('         gap error off the plan, mm:                              %s' % ' '.join('%8.3f' % (1e3 * np.interp(x, sn['x'], sn['err'])) for x in ok))
        log('')
    log.close()


def part_d1f(quick=False):
    """Part D item 1 in the fine model: a release that was not planned."""
    log = Log('partD1f_unplanned_release_fine_model.txt')
    log('Part D, item 1, at the sled (SIM): the design sled over a fine straight stretch of 400 km lets the spacecraft go when the plan has it')
    log('staying on. The controllers learn of it at once, or 0.1 s or 1 s late. Until they know, the tracks pull as if the spacecraft were there.')
    log('From then on the support is commanded for what is on the track, and the casing that was moved in the gap for a spacecraft that did not')
    log('come is brought back with the tracks\' rated pull. The law\'s reference stays the path that was planned for the loaded sled.')
    log('')
    speeds = (29e3,) if quick else (10e3, 20e3, 29e3)
    cases = []
    for V in speeds:
        for dl in ((0.0,) if quick else (0.0, 0.1, 1.0)):
            cases.append(('%2.0f km/s, known %s' % (V / 1e3, 'at once' if dl == 0 else 'after %.1f s' % dl), dict(V=V, mode='unplanned', delay=dl, t_pre=1.0, snaps=(0.5, 2.0, 5.0))))
    if not quick:
        # the same with the law set differently: does any setting hold the gap?
        for nm, lw in (('riding brake off (tau 0)', dict(tau=0.0)), ('riding brake a third (tau 0.3 s)', dict(tau=0.3)), ('casing copies less (gam 2)', dict(gam=2.0)),
                       ('casing copies more (gam 1.3)', dict(gam=1.3)), ('bearing three times as stiff', dict(k=3e7)), ('tau 0, gam 2', dict(tau=0.0, gam=2.0)),
                       ('tau 0, gam 1.3', dict(tau=0.0, gam=1.3))):
            cases.append(('29 km/s, at once, %s' % nm, dict(V=29e3, mode='unplanned', delay=0.0, t_pre=1.0, law=lw, dt=(0.4e-3 if 'k' in lw else 0.8e-3))))
    res = pmap(release_case, [c[1] for c in cases])
    save('partD1f_results.pkl', [(c[0], r) for c, r in zip(cases, res)])
    log('  FORMULA T3: the cable that passes the sled after the release is turned less, by dq = (spacecraft\'s pull) / D. The casing can copy only part of')
    log('  what the cable then does (the pair cannot carry the change away as a wave), so the gap opens at about dq (V + v) / 3 with the law as it is.')
    log('')
    log('  %-48s %9s %9s %11s | %s' % ('', 'pull', 'dq', 'dq(V+v)/3', 'largest change of the gap on the stretch, mm, at 0.05, 0.1, 0.2, 0.5, 1, 2, 3, 5 s after the release | first over 15 mm at, s | over 100 mm at, s'))
    log('  %-48s %9s %9s %11s |' % ('', 'MN', 'urad', 'mm/s'))
    for (name, _), r in zip(cases, res):
        s = r['series']
        V = r['V']
        dq = -r['f_craft'] / stiff(V)
        cells = []
        for ts_ in (0.05, 0.1, 0.2, 0.5, 1.0, 2.0, 3.0, 5.0):
            m = (s['t'] >= 0) & (s['t'] <= ts_)
            cells.append('%7.1f' % (1e3 * s['gap'][m].max()) if (m.any() and s['t'].max() >= ts_ - 0.01) else '      -')
        t15, t100 = _first_over(s['t'], s['gap'], 0.015 + 1e3 * 0 + (s['gp'][s['t'] < 0].max() if (s['t'] < 0).any() else 0.0)), _first_over(s['t'], s['gap'], 0.100)
        log('  %-48s %9.1f %9.3f %11.1f | %s | %s | %s' % (name, -r['f_craft'] / 1e6, 1e6 * dq, 1e3 * dq * (V + V_REL) / 3, ' '.join(cells),
                                                           '-' if t15 is None else '%.2f' % t15, '-' if t100 is None else '%.2f' % t100))
    log('')
    log('  ("first over 15 mm": the gap\'s change is more than 15 mm over the casing\'s planned movement in the gap of a normal pass.)')
    for (name, _), r in zip(cases, res):
        for ts_ in sorted(r['snaps']):
            sn = r['snaps'][ts_]
            xs = (-150e3, -100e3, -50e3, -20e3, -5e3, 0.0, 5e3, 10e3, 20e3, 30e3, 50e3, 80e3)
            ok = [x for x in xs if sn['x'][sn['inner']].min() <= x <= sn['x'][sn['inner']].max()]
            log('  %s, %.1f s after (sled %+6.1f km from the place of release); km from that place: %s' % (name, ts_, sn['xs'] / 1e3, ' '.join('%8.0f' % (x / 1e3) for x in ok)))
            log('         change of the gap, mm:   %s' % ' '.join('%8.2f' % (1e3 * np.interp(x, sn['x'], sn['gap'])) for x in ok))
    log.close()


# =====================================================================================
# Parts B (items 3 and 4), C, D, E, F and G item 4 on the ring
# =====================================================================================
class Shifted:
    """A plan read later by `late` seconds from the moment t_a on (the change is made over `ramp`
    seconds): the plan's clock is tied to where the sled is, not to the time of day."""

    def __init__(self, base, late, t_a, ramp=10.0):
        self.base, self.late, self.t_a, self.ramp = base, late, t_a, ramp
        self.launch = base.launch

    def eval(self, tau):
        u = min(1.0, max(0.0, (tau - self.t_a) / self.ramp))
        s = self.late * u * u * (3 - 2 * u)
        s1 = self.late * 6 * u * (1 - u) / self.ramp
        s2 = self.late * 6 * (1 - 2 * u) / self.ramp**2 if 0.0 < u < 1.0 else 0.0
        X, dX, ddX = self.base.eval(tau - s)
        return X, dX * (1 - s1), ddX * (1 - s1) ** 2 - dX * s2


def thrust_plan(la, nk, c0, lim, h=1.0, post=3600.0):
    """Part F: what the motor's push along the ring adds to the plan. The casing passes the push
    along the ring, so every meter of casing is pushed westward with (push) / C. The LIMs'
    hold passes it to the cable, the cable runs faster, and the mean radius grows. Only the
    mean radius is planned (the shape of no waves): forward from the start of the launch."""
    from scipy.linalg import expm
    rm = r34.ring_modes(lim=lim)
    A, b = r34.reduced_matrix(rm, 0, c0=c0)
    bt = np.zeros(6, dtype=complex)
    bt[5] = 1.0 / rm.mk                                   # along the cable's travel (westward) on the casing
    t = h * np.arange(0, int((la.t_done + post) / h) + 2)
    GX, GW = r34._GAUSS_X, r34._GAUSS_W
    sg = 0.5 * h * (1 + GX)

    def push(tt):
        hh = 0.05
        return la.state(tt)[2] * (la.state(tt + hh)[0] - la.state(tt - hh)[0]) / (2 * hh) / CIRC
    E = expm(A * h)
    Eg = [expm(A * (h - x_)) @ bt * w_ * 0.5 * h for x_, w_ in zip(sg, GW)]
    pg = push((t[:-1, None] + sg[None, :]).ravel()).reshape(t.size - 1, 4)
    pt = push(t)
    z = np.zeros(6, dtype=complex)
    x = np.zeros((t.size, 6), dtype=complex)
    for i in range(t.size - 1):
        z = E @ z
        for q_ in range(4):
            z = z + Eg[q_] * pg[i, q_]
        x[i + 1] = z
    out = {k: np.zeros((t.size, 1), dtype=np.complex64) for k in ('X', 'dX', 'ddXm', 'ddXp')}
    out['X'][:, 0] = x[:, 0]
    out['dX'][:, 0] = x[:, 3]
    acc = x @ A[3]
    out['ddXm'][:, 0] = acc
    out['ddXp'][:, 0] = acc
    out.update(t=t, t_know=0.0, h=h, nmax=0, short=np.zeros(1), cable=x[:, 4].real, casing=x[:, 5].real)
    return out


def t_at_speed(la, v):
    """s after the start of the launch at which the loaded sled has the speed v over the casing."""
    return la.t1 + la.m * (v * v - la.v1**2) / (2 * la.power) if v > la.v1 else v / la.a1


def event_time(la, v):
    """The moment near the speed v that lies a whole number of seconds before the planned release (so that
    both are points of one time grid)."""
    return la.t_rel - round(la.t_rel - t_at_speed(la, v))


def after_table(log, cases, res, t_ev, t_rel_plan=None):
    spans = [(t_ev - 60.0, t_ev), (t_ev, t_ev + 10.0), (t_ev + 10.0, t_ev + 60.0), (t_ev + 60.0, t_ev + 300.0), (t_ev + 300.0, t_ev + 900.0), (t_ev + 900.0, t_ev + 1800.0)]
    log('  largest gap error anywhere on the ring, mm (away from the sled in brackets), in each part of the run | line stations MN | first over 15 mm, over 100 mm (s after)')
    log('  %-44s %17s %17s %17s %17s %17s %17s | %6s |' % ('', 'last min before', '0 to 10 s', '10 to 60 s', '1 to 5 min', '5 to 15 min', '15 to 30 min', ''))
    for (name, _), r in zip(cases, res):
        t = r['t']
        cells = []
        fl = 0.0
        for a, b in spans:
            m = (t > a + 1e-6) & (t <= b + 1e-6)
            if m.any():
                cells.append('%8.1f (%6.1f)' % (1e3 * r['gap'][m].max(), 1e3 * r['gap_far'][m].max()))
                if a >= t_ev - 1e-6:
                    fl = max(fl, r['fl'][m].max() / 1e6)
            else:
                cells.append('%17s' % '-')
        m = t > t_ev
        t15 = t[m][r['gap'][m] > 0.015]
        t100 = t[m][r['gap'][m] > 0.100]
        log('  %-44s %s | %6.2f | %s, %s%s' % (name[:44], ' '.join(cells), fl, '-' if not t15.size else '%.0f' % (t15[0] - t_ev), '-' if not t100.size else '%.0f' % (t100[0] - t_ev),
                                            '' if r['ok'] else '   STOPPED %.0f s after (gap error over %.0f m)' % (r['t_stop'] - t_ev, r['par'].get('gap_stop', 1.0))))


D_SPEEDS = (10e3, 20e3, 29e3)


def part_d0(quick=False):
    """The planned launch up to 1,000 s before each event of Part D, with the ring's state kept there."""
    log = Log('partD0_states.txt')
    la = _plan_la(heavy_kw())
    tu = [event_time(la, v) for v in D_SPEEDS]
    saves = [(T0 + t_ - 1000.0, 'state_v%d%s.pkl' % (round(v / 1e3), SFX)) for t_, v in zip(tu, D_SPEEDS)]
    te = T0 + tu[-1] - 990.0
    cases = [('planned launch, no zone', held35(launches=[heavy_kw()], saves=saves, t_end=te, rec=20.0))]
    if not quick:
        for z in (1000e3, 400e3):
            cases.append(('planned launch, zone of %.0f km' % (z / 1e3), held35(launches=[heavy_kw()], zone=z, saves=[(T0 + tu[-1] - 1000.0, 'state_v29_z%d%s.pkl' % (round(z / 1e3), SFX))], t_end=te, rec=20.0)))
    log('Part D, the start (SIM): the planned heavy launch on the ring of 720 masses, kept at 1,000 s before each event.')
    log('events (s after the start of the launch): ' + ', '.join('%.0f km/s at %.3f s' % (v / 1e3, t_) for v, t_ in zip(D_SPEEDS, tu)))
    res = run_ring(log, cases, 'partD0_results.pkl')
    for (name, _), r in zip(cases, res):
        log('  %-40s gap error away from the sled through the launch so far %.2f mm, line stations %.3f MN' % (name, 1e3 * r['gap_far'][r['t'] > T0].max(), r['fl'][r['t'] > T0].max() / 1e6))
    log.close()


def _event_case(v, actual, know_at, t_after=1800.0, zone=None, early=False, **kw):
    la = _plan_la(heavy_kw())
    t_ev = actual.get('release_at', actual.get('lost_at', actual.get('shed_at')))
    start = 'state_v%d%s%s%s.pkl' % (round(v / 1e3), '' if zone is None else '_z%d' % round(zone / 1e3), '_early' if early else '', SFX)
    return held35(launches=[heavy_kw()], actual=actual, know_at=know_at, start=start, zone=zone, t_end=T0 + t_ev + t_after, rec=10.0,
                  windows=[(T0 + t_ev - 60.0, T0 + t_ev + 300.0, 1.0)], gap_stop=3.0, **kw)


def part_d1(quick=False):
    """Part D item 1 on the ring: the spacecraft is released at a moment that was not planned."""
    log = Log('partD1_unplanned_release_on_the_ring.txt')
    la = _plan_la(heavy_kw())
    log('Part D, item 1, on the ring (SIM, 720 masses): the spacecraft is let go at a moment that was not planned. "Not told": the controllers keep the old plan.')
    log('"Told": from that moment the plan is put right as in T4: the bounded answer to what the sled now does is added, less what the ring could not')
    log('have done before it was told (the part that dies is left to die, the part that grows is taken out over 300 s or its own growth time).')
    log('')
    allres = {}
    for v in ((29e3,) if quick else D_SPEEDS):
        tu = event_time(la, v)
        act = dict(release_at=tu)
        f_c = la.m_craft * ((t_speed(la, tu) + V_CASING) ** 2 / R_RING - G_RING)
        cases = [('not told', _event_case(v, act, None)), ('told at once', _event_case(v, act, tu))]
        if not quick:
            cases += [('told 0.1 s late', _event_case(v, act, tu + 0.1)), ('told 1 s late', _event_case(v, act, tu + 1.0)), ('told 10 s late', _event_case(v, act, tu + 10.0))]
        log('Release at %.1f km/s over the casing, %.0f s into the launch; the spacecraft\'s pull that goes: %.1f MN' % (t_speed(la, tu) / 1e3, tu, f_c / 1e6))
        res = pmap(ring_case, [c[1] for c in cases])
        allres[v] = [(c[0], r) for c, r in zip(cases, res)]
        after_table(log, cases, res, T0 + tu)
        for (name, _), r in zip(cases, res):
            if r['short'] is not None:
                sh_ = r['short']
                log('     %-18s what the ring could not have done before it was told, by shape (m): 1 wave %.2f | 2: %.2f | 5: %.3f | 12: %.3f | 20: %.3f | 30: %.4f | 50: %.4f | 100: %.5f; all shapes over 20 waves together %.3f'
                    % (name, sh_[1], sh_[2], sh_[5], sh_[12], sh_[20], sh_[30], sh_[50], sh_[100], sh_[21:].sum()))
        log('')
    save('partD1_results.pkl', allres)
    log.close()


def t_speed(la, tau):
    return float(la.state(tau + la.t0)[0][0])


def part_d3(quick=False):
    """Part D item 3: a release with notice, and a zone of lines under an unplanned release."""
    log = Log('partD3_notice_and_zone.txt')
    la = _plan_la(heavy_kw())
    v = 29e3
    tu = event_time(la, v)
    act = dict(release_at=tu)
    log('Part D, items 3 and 4 (SIM, 720 masses): the release at %.1f km/s, %.0f s into the launch, when the controllers are told some time ahead that it will come' % (t_speed(la, tu) / 1e3, tu))
    log('(the plan is put right from the moment they are told, as in T4), and the same release, not told at all, with lines that pull down in a zone at the sled.')
    log('')
    cases = [('told 10 s ahead', _event_case(v, act, tu - 10.0)), ('told 1 min ahead', _event_case(v, act, tu - 60.0))]
    if not quick:
        cases += [('told 3 min ahead', _event_case(v, act, tu - 180.0)), ('told 5 min ahead', _event_case(v, act, tu - 300.0)), ('told 10 min ahead', _event_case(v, act, tu - 600.0)),
                  ('told 15 min ahead', _event_case(v, act, tu - 900.0)),
                  ('told 5 min ahead, growing part taken out over 60 s', _event_case(v, act, tu - 300.0, t_calm=60.0)),
                  ('told at once, growing part taken out over 60 s', _event_case(v, act, tu, t_calm=60.0)),
                  ('told at once, over 1,000 s', _event_case(v, act, tu, t_calm=1000.0)),
                  ('zone of 1,000 km, not told (lines let go)', _event_case(v, act, None, zone=1000e3)),
                  ('zone of 400 km, not told (lines let go)', _event_case(v, act, None, zone=400e3))]
    t0 = time.time()
    res = pmap(ring_case, [c[1] for c in cases])
    save('partD3_results.pkl', [(c[0], r) for c, r in zip(cases, res)])
    log('(%.0f min of computing)' % ((time.time() - t0) / 60))
    after_table(log, cases, res, T0 + tu)
    for (name, _), r in zip(cases, res):
        if r['short'] is not None:
            sh_ = r['short']
            log('     %-44s shortfall by shape (m): 1 wave %.3f | 2: %.3f | 5: %.3f | 12: %.4f | 20: %.4f | 30: %.4f | 50: %.5f; over 20 waves together %.4f'
                % (name[:44], sh_[1], sh_[2], sh_[5], sh_[12], sh_[20], sh_[30], sh_[50], sh_[21:].sum()))
    log.close()


def part_d2(quick=False):
    """Part D item 2: the motor's power is lost in mid-launch."""
    log = Log('partD2_power_lost.txt')
    la = _plan_la(heavy_kw())
    v = 20e3
    tl = event_time(la, v)
    log('Part D, item 2 (SIM, 720 masses): the motor\'s power is lost at %.1f km/s, %.0f s into the launch. The sled coasts with the spacecraft on it, and is then braked' % (t_speed(la, tl) / 1e3, tl))
    log('with the spacecraft on it at 416 GW. "Told": the controllers know from then on what the sled will do, and the plan is put right as in T4.')
    log('')
    cases = []
    for coast in ((300.0,) if quick else (300.0, 1200.0)):
        act = dict(lost_at=tl, coast=coast)
        cases += [('coasts %.0f min, not told' % (coast / 60), _event_case(v, act, None)), ('coasts %.0f min, told at once' % (coast / 60), _event_case(v, act, tl))]
        if not quick:
            cases += [('coasts %.0f min, told 10 s late' % (coast / 60), _event_case(v, act, tl + 10.0)), ('coasts %.0f min, told 60 s late' % (coast / 60), _event_case(v, act, tl + 60.0))]
    t0 = time.time()
    res = pmap(ring_case, [c[1] for c in cases])
    save('partD2_results.pkl', [(c[0], r) for c, r in zip(cases, res)])
    log('(%.0f min of computing)' % ((time.time() - t0) / 60))
    after_table(log, cases, res, T0 + tl)
    for (name, _), r in zip(cases, res):
        if r['short'] is not None:
            sh_ = r['short']
            log('     %-34s shortfall by shape (m): 1 wave %.3f | 2: %.3f | 5: %.4f | 12: %.5f | 20: %.5f; over 20 waves together %.5f' % (name[:34], sh_[1], sh_[2], sh_[5], sh_[12], sh_[20], sh_[21:].sum()))
    log.close()


def part_c(quick=False):
    """Part C: a plan that is corrected while the launch goes."""
    log = Log('partC_plan_corrected.txt')
    la = _plan_la(heavy_kw())
    tr = T0 + la.t_rel
    te = (T0 + 600.0) if quick else tr + 1200.0
    win = [(tr - 660.0, tr + 1260.0, 5.0)]
    base = dict(launches=[heavy_kw()], t_end=te, windows=win, rec=20.0)
    cases = [('plan exact', held35(**base))]
    for hv in ((1.01,) if quick else (1.001, 1.01, 1.05)):
        pc = '%g%%' % (100 * (hv - 1))
        cases.append(('%s heavier, plan fixed' % pc, held35(actual=dict(heavier=hv), **base)))
        cases.append(('%s heavier, corrected when the weight has come on' % pc, held35(actual=dict(heavier=hv), know_at=-la.t_load, **base)))
        cases.append(('%s heavier, corrected at the start of the launch' % pc, held35(actual=dict(heavier=hv), know_at=0.0, **base)))
    if not quick:
        cases.append(('1% heavier, corrected 10 min before the release', held35(actual=dict(heavier=1.01), know_at=float(round(la.t_rel - 600.0)), **base)))
        for dl in (0.01, 0.1, 1.0):
            cases.append(('%g s late, plan fixed' % dl, held35(actual=dict(late=dl), **base)))
            cases.append(('%g s late, plan\'s clock tied to the sled from 10 s on' % dl, held35(actual=dict(late=dl), late_fix=dict(late=dl, at=10.0), **base)))
    log('Part C (SIM, 720 masses): the heavy launch with a plan that is wrong, fixed and corrected. "Heavier": the sled and the spacecraft weigh more than')
    log('planned and the motor holds the planned course, so the pull is larger by that share. Corrected: from the moment named the plan is put right as in')
    log('T4 (the tracks weigh the sled as it stands and as it passes). "Late": the whole launch runs late; corrected: the plan is read by where the sled is.')
    res = []
    for _, par in cases[:1]:
        prepare(par)
    t0 = time.time()
    res = pmap(ring_case, [c[1] for c in cases])
    save('partC_results.pkl', [(c[0], r) for c, r in zip(cases, res)])
    log('(%.0f min of computing)' % ((time.time() - t0) / 60))
    log('')
    release_table(log, cases, res, tr)
    log.close()


def part_b34(quick=False):
    """Part B items 3 and 4: a plan that asks less of the LIMs' hold, and the release of the lighter launches."""
    log = Log('partB34_gentler_plan_and_other_launches.txt')
    la = _plan_la(heavy_kw())
    tr = T0 + la.t_rel
    win = [(tr - 660.0, tr + 1260.0, 5.0)]
    base = dict(launches=[heavy_kw()], t_end=tr + 1200.0, windows=win, rec=20.0)
    nn = dict(n=1440, plan=dict(nmax=500))
    cases = [('heavy, LIMs\' hold as in round 33 (0.1 N/m2, 69 N s/m2)', held35(**nn, **base)),
             ('heavy, hold half as hard in the plan and on the ring', held35(lim=dict(k=0.05, c=34.5), **nn, **base)),
             ('heavy, hold a quarter as hard', held35(lim=dict(k=0.025, c=17.25), **nn, **base)),
             ('heavy, hold a tenth as hard', held35(lim=dict(k=0.01, c=6.9), **nn, **base))]
    if quick:
        cases = cases[:2]
        for _, p_ in cases:
            p_['t_end'] = T0 + 300.0
    log('Part B, item 3 (SIM, 1,440 masses): the plan of round 34 asks the LIMs\' hold along the ring for more than its 1.605 N/m at the release. The same launch')
    log('with a hold that is set softer, in the plan and on the ring, so that the casing is let slide along the ring where the plan\'s wave is steep.')
    res = run_ring(log, cases, 'partB3_results.pkl')
    release_table(log, cases, res, tr)
    for (name, _), r in zip(cases, res):
        m = (r['t'] > tr - 600) & (r['t'] <= tr + 600)
        log('     %-58s casing slides along the ring by up to %.2f m around the release (%.2f m through the launch before)' % (name[:58], r['slide'][m].max(), r['slide'][(r['t'] > T0) & (r['t'] <= tr - 600)].max()))
    log('')
    log('Part B, item 4 (SIM, 1,440 masses): the release of the lighter launches of Table 10.1.')
    out = []
    for kind in ('mars', 'crewed'):
        ld = dict(kind=kind, ang0=0.0, t0=T0, **LEAD)
        lk = _plan_la(ld)
        trk = T0 + lk.t_rel
        par = held35(launches=[ld], t_end=(T0 + 300.0) if quick else trk + 1200.0, windows=[(trk - 660.0, trk + 1260.0, 5.0)], rec=20.0, **nn)
        r = run_ring(log, [(kind, par)], 'partB4_%s.pkl' % kind)[0]
        f_c = lk.m_craft * ((lk.v_end + V_CASING) ** 2 / R_RING - G_RING)
        log('  %s: release at %.2f km/s over the casing, %.0f s into the launch; the spacecraft\'s pull that goes: %.1f MN' % (kind, lk.v_end / 1e3, lk.t_rel, f_c / 1e6))
        release_table(log, [(kind, par)], [r], trk)
        out.append((kind, f_c, r, trk))
        log('')
    log.close()


def part_g4(quick=False):
    """Part G item 4: the fast Mars launch with the lines of item 3 that hold the ring still."""
    log = Log('partG4_mars_with_zone_lines.txt')
    ld = dict(kind='mars', ang0=0.0, t0=T0, **LEAD)
    lk = _plan_la(ld)
    tr = T0 + lk.t_rel
    F = lk.m * ((lk.v_end + V_CASING) ** 2 / R_RING - G_RING)
    Z = 8 * stiff(lk.v_end) / F
    base = dict(launches=[ld], t_end=(T0 + 300.0) if quick else T0 + lk.t_stop + 3600.0, windows=[(tr - 660.0, tr + 1260.0, 5.0)], rec=20.0, lines=dict(delay=40.8, c0=100.0))
    cases = [('no zone (the cable carries the launch)', held35(**base)),
             ('zone of %.0f km (casing within 1 m inside the circle)' % (Z / 1e3), held35(zone=Z, **base)),
             ('zone of %.0f km (within 1 m to either side)' % (2 * Z / 1e3), held35(zone=2 * Z, **base))]
    if quick:
        cases = cases[:2]
    log('Part G, item 4 (SIM, 720 masses): the fast Mars launch (5,000 t to 12.0 km/s in space, pull at release %.1f MN) with lines that pull the casing down in a zone' % (F / 1e6))
    log('that travels with the sled, sized as in item 3. The holding lines of round 33 are 40.8 s late and brake the mean radius with 100 N s/m2.')
    res = run_ring(log, cases, 'partG4_results.pkl')
    release_table(log, cases, res, tr)
    log('')
    for (name, par), r in zip(cases, res):
        m = (r['t'] > T0) & (r['t'] <= T0 + lk.t_stop)
        c = r['modes']
        z = par.get('zone')
        log('  %-52s mean radius %+.2f to %+.2f m | off-center up to %.2f m | oval %.2f m | 3 waves %.2f m | casing off its plan %.1f mm'
            % (name[:52], c[m, 0].min(), c[m, 0].max(), c[m, 1].max(), c[m, 2].max(), c[m, 3].max(), 1e3 * r['dep_far'][m].max()))
        if z:
            KG = taper_line()['kg']
            reel = taper_line()['reel']
            log('     the zone\'s lines: %.1f N for each meter of ring at the release, %.2f kg/m of tapered line; the zone passes a place in %.0f s; a line sized for just this'
                % (F / z, F / z * KG, z / lk.v_end))
            log('     swing takes in %.1f km at its top in half that time, %.0f m/s; the same pull on the book\'s 6 kg/m of line is a swing of %.0f%% of its rating, %.0f m/s. Power at the release %.2f GW and %.2f GW.'
                % (reel / 1e3, reel / (0.5 * z / lk.v_end), 100 * F / z * KG / 6.0, reel * (F / z * KG / 6.0) / (0.5 * z / lk.v_end), F * reel / (0.5 * z / lk.v_end) / 2 / 1e9,
                   F * reel * (F / z * KG / 6.0) / (0.5 * z / lk.v_end) / 2 / 1e9))
    log.close()


def part_e(quick=False):
    """Part E: a day on a finer ring."""
    log = Log('partE_a_day_on_a_finer_ring.txt')
    n_l = 2 if quick else 3
    gap_t = 86400.0 / 7
    la = _plan_la(heavy_kw(unload=600.0))

    def day(n, c0, **kw):
        ls = [heavy_kw(t0=T0 + i * gap_t, unload=600.0) for i in range(n_l)]
        p = held35(launches=ls, loads=[dict(d, t0=9000.0) for d in r34.SIX], t_after=3600.0, lines=dict(delay=40.8, c0=c0), rec=20.0, n=n, **kw)
        if n > 720:
            p['plan'] = dict(nmax=500)
        if quick:
            p['t_end'] = T0 + 600.0
        return p
    cases = [('720 masses, brake on the mean radius 50 N s/m2', day(720, 50.0)), ('720 masses, 70 N s/m2', day(720, 70.0)), ('720 masses, 100 N s/m2', day(720, 100.0)),
             ('720 masses, 150 N s/m2', day(720, 150.0))]
    if not quick:
        cases += [('1,440 masses, 70 N s/m2', day(1440, 70.0)), ('2,880 masses, 70 N s/m2', day(2880, 70.0))]
    log('Part E (SIM): six spacecraft of 5,000 t stand at even places, and %d heavy launches start from the same place 3.43 h apart, each while the sled before it' % n_l)
    log('is still being braked (round 34 Part F, with the loaded sled coming on over 30 min and standing 10 min). Lines 40.8 s late.')
    res = run_ring(log, cases, 'partE_results.pkl')
    for (name, _), r in zip(cases, res):
        t_ = r['t']
        log('   %s%s' % (name, '' if r['ok'] else '   STOPPED at %.0f s' % r['t_stop']))
        log('      launch | gap far mm: its launch up to 10 min before its release | around its release | from then to the next start | line stations MN | LIMs N/m | mean radius m | mean radius off its plan m')
        for i in range(n_l):
            a, rel, b = T0 + i * gap_t, T0 + i * gap_t + la.t_rel, T0 + (i + 1) * gap_t
            cells = []
            for x, y in ((a, rel - 600.0), (rel - 600.0, rel + 600.0), (rel + 600.0, b)):
                m = (t_ > x) & (t_ <= y)
                cells.append('%7.2f' % (1e3 * r['gap_far'][m].max()) if m.any() else '      -')
            m = (t_ > a) & (t_ <= b)
            if m.any():
                log('      %d   %s | %7.3f | %6.3f | %+.1f to %+.1f | %.3f' % (i + 1, ' | '.join(cells), r['fl'][m].max() / 1e6, r['lim'][m].max(), r['modes'][m, 0].min(), r['modes'][m, 0].max(),
                                                                          np.abs(r['modes'][m, 0] - r['plan_modes'][m, 0]).max()))
    log.close()


def part_e2(quick=False):
    """Part E, second set: the same day with the stations' pull at 192 places."""
    log = Log('partE2_a_day_with_192_stations.txt')
    n_l = 2 if quick else 5
    gap_t = 86400.0 / 7
    la = _plan_la(heavy_kw(unload=600.0))

    def day(n, c0, st):
        ls = [heavy_kw(t0=T0 + i * gap_t, unload=600.0) for i in range(n_l)]
        p = held35(launches=ls, loads=[dict(d, t0=9000.0) for d in r34.SIX], t_after=3600.0, lines=dict(delay=40.8, c0=c0, stations=st), rec=20.0, n=n, plan=dict(nmax=500))
        if quick:
            p['t_end'] = T0 + 600.0
        return p
    cases = [('1,440 masses, 48 stations, brake on the mean radius 70 N s/m2', day(1440, 70.0, 48)), ('1,440 masses, the same lines at 192 stations, 70 N s/m2', day(1440, 70.0, 192))]
    log('Part E, second set (SIM): the day of Part E on the ring of 1,440 masses with %d launches, with the lines at 48 stations and at 192. Lines 40.8 s late.' % n_l)
    res = run_ring(log, cases, 'partE2_results.pkl')
    for (name, _), r in zip(cases, res):
        t_ = r['t']
        log('   %s%s' % (name, '' if r['ok'] else '   STOPPED at %.0f s' % r['t_stop']))
        log('      launch | gap far mm (near): its launch up to 10 min before its release | around its release | from then to the next start | line stations MN | LIMs N/m | mean radius off its plan m')
        for i in range(n_l):
            a, rel, b = T0 + i * gap_t, T0 + i * gap_t + la.t_rel, T0 + (i + 1) * gap_t
            cells = []
            for x, y in ((a, rel - 600.0), (rel - 600.0, rel + 600.0), (rel + 600.0, b)):
                m = (t_ > x) & (t_ <= y)
                cells.append('%7.2f (%.2f)' % (1e3 * r['gap_far'][m].max(), 1e3 * r['gap_near'][m].max()) if m.any() else '      -')
            m = (t_ > a) & (t_ <= b)
            if m.any():
                log('      %d   %s | %7.3f | %6.3f | %.3f' % (i + 1, ' | '.join(cells), r['fl'][m].max() / 1e6, r['lim'][m].max(), np.abs(r['modes'][m, 0] - r['plan_modes'][m, 0]).max()))
    log.close()


def part_f(quick=False):
    """Part F: the motor's push along the ring."""
    log = Log('partF_motor_push_along_the_ring.txt')
    la = _plan_la(heavy_kw())
    tr = T0 + la.t_rel
    te = (T0 + 900.0) if quick else T0 + la.t_stop + 3600.0
    base = dict(launches=[heavy_kw()], t_end=te, windows=[(tr - 660.0, tr + 1260.0, 5.0)], rec=20.0)
    cases = [('no push along the ring (round 34 Part A)', held35(**base)),
             ('push along the ring, in the plan', held35(thrust=dict(reaction='cable', plan=True), **base)),
             ('push along the ring, not in the plan', held35(thrust=dict(reaction='cable', plan=False), **base)),
             ('push in the plan, LIMs\' hold allowed 5 N/m', held35(thrust=dict(reaction='cable', plan=True), lim=dict(cap=5.0), **base))]
    if quick:
        cases = cases[:2]
    log('Part F (SIM, 720 masses; FORMULA): the motor pushes the sled eastward with m dv/dt (83.3 MN up to 5 km/s, then 416 GW / v; the brake pushes the other way).')
    log('The casing gets the same push westward. It passes the push along its own length (Section 11.6), so in the run every meter of casing is pushed')
    log('with (push) / C. The reaction lines are left out here (they are a soft spring, 14,400 N for each meter the casing moves, Section 11.6), so the')
    log('LIMs\' hold passes the push to the cable. With the push in the plan, the plan carries what that does to the cable\'s speed and the mean radius.')
    for _, par in cases[:1]:
        prepare(par)
    t0 = time.time()
    res = pmap(ring_case, [c[1] for c in cases])
    save('partF_results.pkl', [(c[0], r) for c, r in zip(cases, res)])
    log('(%.0f min of computing)' % ((time.time() - t0) / 60))
    log('')
    release_table(log, cases, res, tr)
    log('')
    for (name, _), r in zip(cases, res):
        t_ = r['t']
        c = r['modes']
        a = (t_ > T0) & (t_ <= T0 + 700.0)
        b = (t_ > T0) & (t_ <= tr)
        e = t_ > T0 + la.t_stop
        log('  %-46s LIMs in the first 700 s %.3f N/m, slide %.2f m | mean radius at the release %+.2f m (plan %+.2f) | after the sled has stopped %+.2f to %+.2f m | casing slides up to %.1f m | push %.1f MN'
            % (name[:46], r['lim'][a].max() if a.any() else 0, r['slide'][a].max() if a.any() else 0, c[b, 0][-1] if b.any() else 0, r['plan_modes'][b, 0][-1] if b.any() else 0,
               c[e, 0].min() if e.any() else 0, c[e, 0].max() if e.any() else 0, r['slide'].max(), r['react_max'] / 1e6))
    log.close()


# =====================================================================================
# Part A item 4: the track's own periods (FORMULA T8, SIM)
# =====================================================================================
def in_step(V, p):
    """A track that repeats every p meters, under a pattern that travels at V against the cable.
    A part of the pattern of wavelength L_s, cut up by the track's period, acts on the cable as
    a force of wavelength 1 / (1/p - 1/L_s) that travels with the cable at V L' / L_s. It is
    in step with a wave of the cable (speed w over the casing, between v - c and v + c) when
    L_s = p (V + w) / w. Returns the pattern's wavelengths and the cable waves' (m) for the
    slowest and the fastest wave."""
    c = math.sqrt(T_BOOK / M_CABLE)
    out = []
    for w in (V_REL - c, V_REL + c):
        out.append((p * (V + w) / w, p * (V + w) / V, w))
    return out


def part_a4(quick=False):
    """Part A item 4: does a sled that crosses the track's own periods in step with a wave in the cable matter?"""
    log = Log('partA4_track_periods.txt')
    log('Part A, item 4 (FORMULA T8, SIM): the track repeats every 25 m (a compensation coil) and every 500 m (a LIM site).')
    log('')
    log('FORMULA T8. The part of the sled\'s pattern that the track\'s period turns into a force in step with a wave of the cable:')
    log('  %-10s %-8s %34s %34s' % ('sled', 'period', 'pattern wavelength (slow to fast wave)', 'the cable wave it feeds'))
    for V in (10e3, 20e3, 30e3):
        for p in (25.0, 500.0):
            a, b = in_step(V, p)
            sh = SledShape(V)
            log('  %-10s %-8s %34s %34s   (commanded zone %.0f m with ends of %.0f m; spacecraft 124 m)'
                % ('%.0f km/s' % (V / 1e3), '%.0f m' % p, '%.0f to %.0f m' % (b[0], a[0]), '%.0f to %.0f m' % (b[1], a[1]), sh.zone, sh.edge))
    log('')
    cases = [('30 km/s, even track', dict(V=30e3)),
             ('30 km/s, 5 t more casing on 20 m every 500 m', dict(V=30e3, track=dict(site=500.0, site_len=20.0, site_mass=250.0))),
             ('30 km/s, 20 t more on 20 m every 500 m', dict(V=30e3, track=dict(site=500.0, site_len=20.0, site_mass=1000.0))),
             ('30 km/s, tracks give half the commanded support on 20 m every 500 m', dict(V=30e3, track=dict(site=500.0, site_len=20.0, site_gain=0.5))),
             ('30 km/s, tracks give no support on 20 m every 500 m', dict(V=30e3, track=dict(site=500.0, site_len=20.0, site_gain=0.0))),
             ('30 km/s, no support on 20 m and 20 t more, every 500 m', dict(V=30e3, track=dict(site=500.0, site_len=20.0, site_gain=0.0, site_mass=1000.0)))]
    if not quick:
        for V in (10e3, 20e3):
            cases.append(('%.0f km/s, even track' % (V / 1e3), dict(V=V)))
            cases.append(('%.0f km/s, no support on 20 m and 20 t more, every 500 m' % (V / 1e3), dict(V=V, track=dict(site=500.0, site_len=20.0, site_gain=0.0, site_mass=1000.0))))
        cases += [('30 km/s, 5 m masses, even track', dict(V=30e3, d=5.0)),
                  ('30 km/s, 5 m masses, support the same along each 25 m coil', dict(V=30e3, d=5.0, track=dict(coil=25.0))),
                  ('30 km/s, 5 m masses, coils of 25 m and no support on 20 m every 500 m', dict(V=30e3, d=5.0, track=dict(coil=25.0, site=500.0, site_len=20.0, site_gain=0.0))),
                  ('10 km/s, 5 m masses, even track', dict(V=10e3, d=5.0, t_max=4.0)),
                  ('10 km/s, 5 m masses, support the same along each 25 m coil', dict(V=10e3, d=5.0, t_max=4.0, track=dict(coil=25.0)))]
    else:
        cases = cases[:2]
    res = pmap(pass_case, [c[1] for c in cases])
    save('partA4_results.pkl', [(c[0], r) for c, r in zip(cases, res)])
    log('SIM: the pass of Part A item 1 with a track that is not the same everywhere. The plan knows nothing of it. Largest gap error off the plan, mm:')
    log('  %-74s %s' % ('', ' '.join('%9s' % s for s in BAND_HEADS)))
    for (name, _), r in zip(cases, res):
        log('  %-74s %s   (law adds %.1f kN/m)' % (name[:74], _band_row(r), r['peak']['fb'] / 1e3))
    log('')
    log('(computing %s s)' % ', '.join('%.0f' % r['wall'] for r in res))
    log.close()


# =====================================================================================
# Part G item 2, a check: a pull that runs down a tapered line as a wave (SIM of one line)
# =====================================================================================
def taper_profile(mode='fast', sigma=SIGMA_LINE, t_min=0.0, n=1401):
    """The cross-section of taper_line's line at n heights (m2 for each N of swing)."""
    z = np.linspace(0.0, L_LINE, n)
    g = g_line(z)
    if mode == 'slow':
        return z, (t_min + 1.0) * np.exp(RHO_CNT * _cum(g, z) / sigma) / sigma
    a_top = taper_line('fast', sigma=sigma, t_min=t_min)['a_top']
    A = np.empty(n)
    T = t_min
    b = 1.0 / math.sqrt(a_top)
    for i in range(n):
        rootA = (b + math.sqrt(b * b + 4 * sigma * T)) / (2 * sigma)
        A[i] = rootA * rootA
        if i < n - 1:
            Tm = T + 0.5 * (z[i + 1] - z[i]) * RHO_CNT * g[i] * A[i]
            rm = (b + math.sqrt(b * b + 4 * sigma * Tm)) / (2 * sigma)
            T = T + (z[i + 1] - z[i]) * RHO_CNT * 0.5 * (g[i] + g[i + 1]) * rm * rm
    return z, A


def taper_chain(z, A, dur, rise, bottom='absorb', t_end=None):
    """A line of masses and springs with the cross-section A(z), z = 0 at the ground. A reel at the
    top raises its pull by 1 N over `rise` seconds, holds it, and lets go, `dur` seconds in all.
    The ground end either takes the wave up (it gives way at the wave's own speed) or is fixed.
    Returns the largest change of tension in each piece (N for each N at the top)."""
    n = z.size
    dz = z[1] - z[0]
    Am = 0.5 * (A[1:] + A[:-1])
    ks = E_CNT * Am / dz
    m = RHO_CNT * dz * np.concatenate([[0.5 * A[0]], 0.5 * (A[1:-1] * 2), [0.5 * A[-1]]])
    c = math.sqrt(E_CNT / RHO_CNT)
    dt = 0.4 * dz / c
    t_end = t_end or dur + 2.2 * L_LINE / c
    u = np.zeros(n)
    v = np.zeros(n)
    z0 = A[0] * math.sqrt(E_CNT * RHO_CNT)
    peak = np.zeros(n - 1)
    peak_first = np.zeros(n - 1)
    t = 0.0
    t_first = dur + L_LINE / c - 0.5          # before anything can have come back from the ground

    def pull(tt):
        up = min(1.0, max(0.0, tt / rise))
        dn = min(1.0, max(0.0, (dur - tt) / rise))
        w = min(up, dn)
        return w * w * (3 - 2 * w)
    while t < t_end:
        ten = ks * (u[1:] - u[:-1])
        f = np.zeros(n)
        f[:-1] += ten
        f[1:] -= ten
        f[-1] += pull(t)
        if bottom == 'absorb':
            f[0] -= z0 * v[0]
        v += dt * f / m
        if bottom == 'fixed':
            v[0] = 0.0
        u += dt * v
        t += dt
        np.maximum(peak, np.abs(ten), out=peak)
        if t < t_first:
            np.maximum(peak_first, np.abs(ten), out=peak_first)
    return peak, peak_first, Am


def part_g2(quick=False):
    """Part G item 2, a check of T6's fast line by a line of masses and springs."""
    log = Log('partG2_wave_in_a_tapered_line.txt')
    log('Part G, item 2, a check (SIM of one line, 1,400 pieces): a reel at the top of a tapered line raises its pull by 1 N (rise 2 s), holds it and lets go.')
    log('T6 says the wave\'s force falls as the square root of the cross-section on its way down. Largest change of tension at five heights, N for each N at the top,')
    log('and the largest change of stress anywhere against the stress change at the top.')
    log('')
    for mode in ('fast', 'slow'):
        z, A = taper_profile(mode)
        zm = 0.5 * (z[1:] + z[:-1])
        idx = [int(np.argmin(np.abs(zm - h))) for h in (690e3, 525e3, 350e3, 175e3, 10e3)]
        wkb = np.sqrt(0.5 * (A[1:] + A[:-1]) / A[-1])
        log('  the %s line of T6 (top %.2f times the ground):  at 690, 525, 350, 175, 10 km above the ground' % (mode, A[-1] / A[0]))
        log('     %-44s %s' % ('T6, a wave (sqrt of the cross-section)', ' '.join('%7.3f' % wkb[i] for i in idx)))
        for dur in ((10.0,) if quick else (10.0, 35.0, 80.0, 240.0)):
            for bottom in ('absorb', 'fixed'):
                pk, pk1, Am = taper_chain(z, A, dur, 2.0, bottom=bottom)
                s_top = 1.0 / Am[-1]
                log('     %-44s %s   largest stress change %.3f of the top\'s (before anything returns: %.3f)'
                    % ('pull of %3.0f s, ground end %s' % (dur, 'takes the wave up' if bottom == 'absorb' else 'fixed'), ' '.join('%7.3f' % pk[i] for i in idx),
                       (pk / Am).max() / s_top, (pk1 / Am).max() / s_top))
        log('')
    log.close()


def part_b2x(quick=False):
    """Part B item 2, one more spacing: the release on a ring of 5,760 masses."""
    log = Log('partB2x_release_on_the_finest_ring.txt')
    la = _plan_la(heavy_kw())
    tr = T0 + la.t_rel
    win = [(tr - 660.0, tr + 1260.0, 5.0)]
    base = dict(launches=[heavy_kw()], t_end=(T0 + 300.0) if quick else tr + 1200.0, windows=win, rec=20.0)
    cases = [('5,760 masses, on the grid', held35(n=5760, plan=dict(nmax=500), **base)),
             ('5,760 masses, on the grid, LIMs\' hold allowed 5 N/m', held35(n=5760, plan=dict(nmax=500), lim=dict(cap=5.0), **base))]
    log('Part B, item 2, one more spacing (SIM): the heavy launch on a ring of 5,760 masses (7.7 km apart), the push spread over 185 km as before.')
    res = run_ring(log, cases, 'partB2x_results.pkl')
    release_table(log, cases, res, tr)
    log.close()


def part_b2s(quick=False):
    """Part B item 2: what is left after the release on the fine ring, and where it comes from."""
    log = Log('partB2s_after_the_release.txt')
    la = _plan_la(heavy_kw())
    tr = T0 + la.t_rel
    win = [(tr - 660.0, tr + 1260.0, 5.0)]
    base = dict(launches=[heavy_kw()], t_end=(T0 + 300.0) if quick else tr + 1200.0, windows=win, rec=20.0, n=2880, plan=dict(nmax=500))
    cases = [('2,880 masses, 48 line stations (Part B item 2)', None),
             ('the same lines at 192 stations', held35(lines=dict(stations=192), **base)),
             ('no brake on the mean radius (in the plan and on the ring)', held35(lines=dict(c0=0.0), **base)),
             ('48 stations, their pulls spread over 370 km', held35(lines=dict(spread=370e3), **base)),
             ('brake on the mean radius 100 N s/m2', held35(lines=dict(c0=100.0), **base))]
    log('Part B, item 2, what is left after the release (SIM, 2,880 masses): on the fine ring the gap error away from the sled is larger in the 20 min after the')
    log('release than at it, and it rises and falls with the pull of the line stations. The stations brake the swing of the mean radius, each with its pull at one')
    log('place. The plan has that brake as an even pull around the ring. The same run with the stations\' pull changed:')
    old = dict(load('partB2_results.pkl'))['2,880 masses, on the grid']
    run = [c for c in cases if c[1] is not None]
    if quick:
        run = run[:2]
    res = run_ring(log, run, 'partB2s_results.pkl')
    release_table(log, [cases[0]] + run, [old] + res, tr)
    log.close()


def part_d4(quick=False):
    """Part D items 3 and 4, second set: a zone of lines that is told, a step with the course kept, and long notice."""
    log = Log('partD4_zone_told_step_only_long_notice.txt')
    la = _plan_la(heavy_kw())
    v = 29e3
    tu = event_time(la, v)
    act = dict(release_at=tu)
    lead_s = 5600.0
    log('Part D, items 3 and 4, second set (SIM, 720 masses). The release at %.1f km/s, %.0f s into the launch, that was not planned.' % (t_speed(la, tu) / 1e3, tu))
    log('')
    # the planned launch kept at two more places
    base = [('planned launch, kept %.0f s before the event' % lead_s, held35(launches=[heavy_kw()], saves=[(T0 + tu - lead_s, 'state_v29_early%s.pkl' % SFX)], t_end=T0 + tu - lead_s + 10.0, rec=20.0)),
            ('planned launch, zone of 100 km', held35(launches=[heavy_kw()], zone=100e3, saves=[(T0 + tu - 1000.0, 'state_v29_z100%s.pkl' % SFX)], t_end=T0 + tu - 990.0, rec=20.0))]
    run_ring(log, base, 'partD4_base.pkl')
    # (a) lines in a zone at the sled: they pull with what the sled really pulls, where it really is
    log('(a) Lines that pull down in a zone at the sled with the sled\'s whole outward pull (round 34 Part C item 3). The lines follow the sled as it really is.')
    log('    "Not told": the references keep the old plan, with the planned zone in it. "Told": the references are put right from that moment (T4).')
    cases = []
    for z in ((1000e3,) if quick else (1000e3, 400e3, 100e3)):
        cases.append(('zone of %.0f km, told at once' % (z / 1e3), _event_case(v, act, tu, zone=z)))
        if not quick:
            cases.append(('zone of %.0f km, told 1 s late' % (z / 1e3), _event_case(v, act, tu + 1.0, zone=z)))
    if not quick:
        cases.append(('zone of 100 km, not told', _event_case(v, act, None, zone=100e3)))
    res = pmap(ring_case, [c[1] for c in cases])
    save('partD4a_results.pkl', [(c[0], r) for c, r in zip(cases, res)])
    after_table(log, cases, res, T0 + tu)
    for (name, _), r in zip(cases, res):
        if r['short'] is not None:
            sh_ = r['short']
            log('     %-34s shortfall by shape (m): 1 wave %.3f | 2: %.3f | 5: %.3f | 12: %.4f | 20: %.4f | 30: %.4f | 50: %.5f | 100: %.5f; over 20 waves together %.4f'
                % (name[:34], sh_[1], sh_[2], sh_[5], sh_[12], sh_[20], sh_[30], sh_[50], sh_[100], sh_[21:].sum()))
    log('')
    if quick:
        log.close()
        return
    # (b) a step in the pull with the course kept
    log('(b) A step in the pull and nothing else: mass leaves the sled and the motor holds the planned course (no early braking). No zone.')
    cases = []
    for vv, kg in ((29e3, 5.0e6), (29e3, 0.5e6), (10e3, 5.0e6)):
        t_ = event_time(la, vv)
        f_ = kg * ((t_speed(la, t_) + V_CASING) ** 2 / R_RING - G_RING)
        cases.append(('%.0f t leave at %.0f km/s (%.1f MN), not told' % (kg / 1e3, vv / 1e3, f_ / 1e6), _event_case(vv, dict(shed_at=t_, shed_kg=kg), None), t_))
        cases.append(('%.0f t leave at %.0f km/s (%.1f MN), told at once' % (kg / 1e3, vv / 1e3, f_ / 1e6), _event_case(vv, dict(shed_at=t_, shed_kg=kg), t_), t_))
    res = pmap(ring_case, [c[1] for c in cases])
    save('partD4b_results.pkl', [(c[0], r) for c, r in zip(cases, res)])
    for i in range(0, len(cases), 2):
        after_table(log, [c[:2] for c in cases[i:i + 2]], res[i:i + 2], T0 + cases[i][2])
        sh_ = res[i + 1]['short']
        log('     shortfall by shape (m): 1 wave %.3f | 2: %.3f | 5: %.3f | 12: %.4f | 20: %.4f | 30: %.4f | 50: %.5f; over 20 waves together %.4f' % (sh_[1], sh_[2], sh_[5], sh_[12], sh_[20], sh_[30], sh_[50], sh_[21:].sum()))
    log('')
    # (c) long notice
    log('(c) The release told a long time ahead (no zone). The growing part of the shortfall is taken out over 300 s or over 3,000 s (T4).')
    cases = []
    for mins in (20.0, 30.0, 45.0, 60.0, 90.0):
        for tc in (300.0, 3000.0):
            cases.append(('told %.0f min ahead, taken out over %.0f s' % (mins, tc), _event_case(v, act, tu - 60.0 * mins, early=True, t_calm=tc)))
    cases.append(('told 15 min ahead, taken out over 3000 s', _event_case(v, act, tu - 900.0, t_calm=3000.0)))
    res = pmap(ring_case, [c[1] for c in cases])
    save('partD4c_results.pkl', [(c[0], r) for c, r in zip(cases, res)])
    log('  largest gap error anywhere on the ring, mm (away from the sled in brackets) | line stations MN')
    log('  %-48s %17s %17s %17s %17s | %8s | %s' % ('', 'told to 1 min before', 'last min before', 'first 5 min after', '5 to 30 min after', 'stations', 'shortfall, m: 1 wave | 12 | 13 to 20 together | over 20 together'))
    for (name, par), r in zip(cases, res):
        t = r['t']
        tk = T0 + par['know_at']
        te = T0 + tu
        cells = []
        for a, b in ((tk, te - 60.0), (te - 60.0, te), (te, te + 300.0), (te + 300.0, te + 1800.0)):
            m = (t > a + 1e-6) & (t <= b + 1e-6)
            cells.append('%8.1f (%6.1f)' % (1e3 * r['gap'][m].max(), 1e3 * r['gap_far'][m].max()) if m.any() else '%17s' % '-')
        sh_ = r['short']
        log('  %-48s %s | %8.2f | %.3f | %.4f | %.4f | %.5f%s' % (name[:48], ' '.join(cells), r['fl'][t > tk].max() / 1e6, sh_[1], sh_[12], sh_[13:21].sum(), sh_[21:].sum(),
                                                            '' if r['ok'] else '   STOPPED at %.0f s after the release' % (r['t_stop'] - te)))
    log.close()

# =====================================================================================
# The addition of 13 December: is the loss of the gap at an unplanned release a property
# of the present cable? (heavier cables with the casing copying fully; the present cable
# with the casing copying fully for a while)
# =====================================================================================
CABLES5 = (('plus1', '1% above the edge (151,259 kg/m)'), ('october', 'at the edge (125,691 kg/m)'))


def cable_of(name):
    """The straight model's figures for one of round 33's rings: mass, speed over the casing, tension, stiffness."""
    ring = r33.RINGS[name]
    return dict(mc=ring['mc'], v=ring['v_cable'] + V_CASING, tension=r33.ring_tension(ring), ea=ring['ea'])


def pair_speeds(mc, v, tension, mk=M_CASING):
    """T1 for any cable: the speed a the pair's motions travel at with the cable, and what is added to and taken
    from it. waves True: two real wave speeds a - s and a + s. waves False: no wave, the motions grow or die at s k."""
    M = mc + mk
    a = mc * v / M
    q = mc * mk * v * v - M * tension
    return a, math.sqrt(abs(q)) / M, q < 0, mc * tension / (mc * v * v - tension)


def _fine_long(V, t_post, **kw):
    """A long run of the fine model on a coarser grid (50 m masses, bearing 3e6 N/m2, step 2 ms)."""
    x_r = V * t_post + 42e3
    span = x_r + V * 1.0 + 9.4e3 * t_post + 55e3
    d = dict(V=V, mode='unplanned', delay=0.0, t_pre=1.0, t_post=t_post, span=span, x_r=x_r, d=50.0, dt=2e-3, rec=0.02, law=dict(k=3e6))
    law = dict(d['law'], **kw.pop('law', {}))
    d.update(kw)
    d['law'] = law
    return d


def _fine_row(log, name, r, times):
    s = r['series']
    cells, moves = [], []
    for ts_ in times:
        m = (s['t'] >= 0) & (s['t'] <= ts_)
        ok = m.any() and s['t'].max() >= ts_ - 0.03
        cells.append('%8.1f' % (1e3 * s['gap'][m].max()) if ok else '       -')
        moves.append('%8.2f' % s['move'][m].max() if ok else '       -')
    gp0 = s['gp'][s['t'] < 0].max() if (s['t'] < 0).any() else 0.0
    t15, t100 = _first_over(s['t'], s['gap'], 0.015 + gp0), _first_over(s['t'], s['gap'], 0.100)
    log('  %-58s %s | %6s | %6s |%s' % (name[:58], ' '.join(cells), '-' if t15 is None else '%.2f' % t15, '-' if t100 is None else '%.2f' % t100,
                                        '' if r.get('stopped') is None else ' STOPPED %.2f s after (gap over 5 m)' % r['stopped']))
    log('  %-58s %s | tracks\' largest pull after the release %.0f kN/m' % ('     casing off the old path, m', ' '.join(moves), s['pull'][s['t'] >= 0].max() / 1e3))


def part_d5f(quick=False):
    """The addition, in the fine straight model."""
    log = Log('partD5f_other_cables_and_full_copy_fine_model.txt')
    log('The addition of 13 December, at the sled (SIM, fine straight model). The unplanned release of Part D item 1, the controllers told at once:')
    log('the support is commanded for what is on the track from that moment. The reference from then on is either the old plan plus the pair\'s own')
    log('answer to the loss of the pull, started at the release ("told": FORMULA T2 without the part that needs knowledge ahead, for the cables on')
    log('which the pair carries waves), or nothing but the empty sled\'s own bend ("copies only": the casing copies the smoothed cable and is told nothing).')
    log('')
    log('FORMULA T1 for each cable (casing 12,000 kg/m):')
    cabs = {n_: cable_of(n_) for n_, _ in CABLES5}
    cabs['present'] = dict(mc=M_CABLE, v=V_REL, tension=T_BOOK, ea=EA_CABLE)
    for n_, label in (('present', 'present cable (103,569 kg/m)'),) + CABLES5:
        c = cabs[n_]
        a, s_, waves, mk_crit = pair_speeds(c['mc'], c['v'], c['tension'])
        log('  %-36s %.1f kg/m at %.1f m/s over the casing, %.1f GN: with the gap held the pair %s; a casing lighter than %.0f kg/m makes it carry waves'
            % (label, c['mc'], c['v'], c['tension'] / 1e9, ('carries waves at %.0f and %.0f m/s over the casing' % (a - s_, a + s_)) if waves else
               ('carries no wave: its motions travel at %.0f m/s and grow or die at %.0f m/s x the wavenumber' % (a, s_)), mk_crit))
    log('')
    speeds = (29e3,) if quick else D_SPEEDS
    cases = []
    # (0) the coarser grid of the long runs checked against Part D item 1
    cases.append(('CHECK present cable, 2/3 law, old reference, 29 km/s, coarser grid', _fine_long(29e3, 5.0, ref_new=None)))
    # (1) the heavier cables, the casing copying fully
    for n_, label in CABLES5:
        for V in speeds:
            for nm, lw, rf in (('told', dict(gam=1.0), 'pair'), ('copies only', dict(gam=1.0, tau=0.0), 'own')):
                cases.append(('%s, copies fully, %s, %2.0f km/s' % (label.split(' (')[0], nm, V / 1e3),
                              dict(V=V, mode='unplanned', delay=0.0, t_pre=1.0, t_post=9.0, cable=cabs[n_], law=lw, ref_new=rf, snaps=(1.0, 5.0))))
    if not quick:
        for n_, label in CABLES5:
            cases.append(('%s, copies fully, 29 km/s, 60 s, coarser grid' % label.split(' (')[0], _fine_long(29e3, 60.0, cable=cabs[n_], law=dict(gam=1.0), ref_new='pair', snaps=(10.0, 30.0, 60.0))))
        cases.append(('1% above the edge, 2/3 law, old reference, 29 km/s', dict(V=29e3, mode='unplanned', delay=0.0, t_pre=1.0, t_post=9.0, cable=cabs['plus1'])))
        cases.append(('1% above the edge, 2/3 law, told, 29 km/s', dict(V=29e3, mode='unplanned', delay=0.0, t_pre=1.0, t_post=9.0, cable=cabs['plus1'], ref_new='pair')))
        for n_, label in CABLES5:
            for lf in (2e3, 1e3):
                cases.append(('%s, copies only, smoothing %.0f km, 29 km/s' % (label.split(' (')[0], lf / 1e3),
                              dict(V=29e3, mode='unplanned', delay=0.0, t_pre=1.0, t_post=9.0, cable=cabs[n_], law=dict(gam=1.0, tau=0.0, lf=lf), ref_new='own')))
        for lf in (2e3, 1e3):
            cases.append(('present cable, copies fully throughout, smoothing %.0f km, 29 km/s' % (lf / 1e3),
                          dict(V=29e3, mode='unplanned', delay=0.0, t_pre=1.0, t_post=9.0, copy=1e9, law=dict(lf=lf))))
    # (2) the present cable: the casing copies fully for a while, then the two-thirds law about the cable's new path
    cases.append(('present cable, copies fully throughout, 29 km/s', dict(V=29e3, mode='unplanned', delay=0.0, t_pre=1.0, t_post=9.0, copy=1e9, snaps=(1.0, 3.0, 5.0, 8.0))))
    for V in speeds:
        for T in ((10.0,) if quick else (10.0, 30.0, 60.0)):
            cases.append(('present cable, copies fully for %2.0f s, %2.0f km/s' % (T, V / 1e3), _fine_long(V, T + 10.0, copy=T, snaps=(T - 0.5, T + 1.0, T + 5.0))))
    if not quick:
        cases.append(('present cable, fully for 10 s, 29 km/s, new path held still', _fine_long(29e3, 20.0, copy=10.0, keep_rate=False)))
        cases.append(('present cable, fully for 10 s, 29 km/s, riding brake kept', _fine_long(29e3, 20.0, copy=10.0, copy_tau=1.0)))
        cases.append(('present cable, fully for 3 s, 29 km/s', _fine_long(29e3, 13.0, copy=3.0)))
        cases.append(('present cable, fully for 1 s, 29 km/s', _fine_long(29e3, 11.0, copy=1.0)))
    t0 = time.time()
    res = pmap(release_case, [c[1] for c in cases])
    save('partD5f_results.pkl', [(c[0], r) for c, r in zip(cases, res)])
    log('(%.0f min of computing: %s)' % ((time.time() - t0) / 60.0, ', '.join('%.0f' % (r['wall'] / 60.0) for r in res)))
    log('')
    times = (0.5, 1.0, 2.0, 5.0, 8.0, 10.0, 12.0, 15.0, 20.0, 30.0, 32.0, 35.0, 40.0, 60.0, 62.0, 65.0, 70.0)
    log('  largest change of the gap on the stretch, mm, up to each time after the release (s); below it how far the casing is from the path of the old plan, m')
    log('  %-58s %s | %6s | %6s |' % ('', ' '.join('%8g' % x for x in times), '15 mm', '100 mm'))
    for (name, _), r in zip(cases, res):
        _fine_row(log, name, r, times)
    log('')
    log('  ("15 mm": the first moment, s after the release, at which the gap has changed by 15 mm more than the planned movement of a normal pass.)')
    for (name, _), r in zip(cases, res):
        for ts_ in sorted(r['snaps']):
            sn = r['snaps'][ts_]
            xs = (-600e3, -300e3, -150e3, -50e3, -20e3, -5e3, 0.0, 5e3, 20e3, 50e3, 100e3, 200e3, 400e3)
            ok = [x for x in xs if sn['x'][sn['inner']].min() <= x <= sn['x'][sn['inner']].max()]
            log('  %s, %.1f s after (sled %+7.1f km from the place of release); km from that place: %s' % (name, ts_, sn['xs'] / 1e3, ' '.join('%8.0f' % (x / 1e3) for x in ok)))
            log('         change of the gap, mm:   %s' % ' '.join('%8.2f' % (1e3 * np.interp(x, sn['x'], sn['gap'])) for x in ok))
    log.close()


def ring5_kw(name):
    """Round 33 Part B4's arrangement for one of its rings: the casing copies the cable fully in every shape."""
    ring = r33.RINGS[name]
    a = pair_speeds(ring['mc'], ring['v_cable'] + V_CASING, 1.0)[0]
    # (on these rings most shapes are waves with a growth of less than 1e-5 1/s that comes from the LIMs' hold; the plan treats
    # a motion as growing, and works it out backward in time, only above 1e-4 1/s)
    return dict(law=dict(gam=1.0), lines=dict(u_ride=a, adv=a), plan=dict(ring=ring, grow_tol=1e-4), **ring)


def _event5(v, t_ev, know_at, start, t_after=1800.0, **kw):
    return held35(launches=[heavy_kw()], actual=dict(release_at=t_ev), know_at=know_at, start=start, t_end=T0 + t_ev + t_after, rec=10.0,
                  windows=[(T0 + t_ev - 60.0, T0 + t_ev + 300.0, 1.0)], gap_stop=3.0, **kw)


def _short_line(log, name, r):
    if r['short'] is not None:
        sh_ = r['short']
        log('     %-40s shortfall by shape (m): 1 wave %.3f | 2: %.3f | 5: %.3f | 12: %.4f | 20: %.4f | 30: %.4f | 50: %.5f; over 20 waves together %.4f'
            % (name[:40], sh_[1], sh_[2], sh_[5], sh_[12], sh_[20], sh_[30], sh_[50], sh_[21:].sum()))


def _moved(r, t_ev):
    """How far the casing's shapes have moved off the plan after the event: the largest sum of the first shapes' sizes off the planned ones, m."""
    m = r['t'] > t_ev
    if not m.any():
        return 0.0
    d = np.abs(r['modes'][m][:, 1:] - r['plan_modes'][m][:, 1:])
    return float(d.sum(axis=1).max())


def part_d5(quick=False):
    """The addition, on the ring."""
    log = Log('partD5_other_cables_and_full_copy_on_the_ring.txt')
    la = _plan_la(heavy_kw())
    speeds = (29e3,) if quick else D_SPEEDS
    tu = {v: event_time(la, v) for v in D_SPEEDS}
    log('The addition of 13 December, on the ring (SIM, 720 masses).')
    log('')
    log('(1) The unplanned release on the rings of round 33 Part B4, the casing copying the cable fully in every shape, the controllers told at once.')
    log('    The plan of the launch is worked out for each ring. "Told": the plan is put right from that moment as in T4.')
    log('')
    # the planned launch on each ring, kept 1,000 s before each event
    base = []
    for n_, label in CABLES5:
        saves = [(T0 + tu[v] - 1000.0, 'state5_%s_v%d%s.pkl' % (n_, round(v / 1e3), SFX)) for v in speeds]
        base.append(('planned launch, ' + label, held35(launches=[heavy_kw()], saves=saves, t_end=T0 + tu[speeds[-1]] - 990.0, rec=20.0, **ring5_kw(n_))))
    res0 = run_ring(log, base, 'partD5_base.pkl')
    for (name, _), r in zip(base, res0):
        log('  %-52s gap error away from the sled through the launch so far %.2f mm (near the sled %.2f mm), line stations %.3f MN, tension %.1f GN%s'
            % (name, 1e3 * r['gap_far'][r['t'] > T0].max(), 1e3 * r['gap_near'][r['t'] > T0].max(), r['fl'][r['t'] > T0].max() / 1e6, r['tension0'] / 1e9, '' if r['ok'] else '   STOPPED at %.0f s' % r['t_stop']))
    log('')
    for n_, label in CABLES5:
        cases = []
        for v in speeds:
            st_ = 'state5_%s_v%d%s.pkl' % (n_, round(v / 1e3), SFX)
            cases.append(('%2.0f km/s, told at once' % (v / 1e3), _event5(v, tu[v], tu[v], st_, **ring5_kw(n_)), v))
        if not quick:
            v = 29e3
            st_ = 'state5_%s_v29%s.pkl' % (n_, SFX)
            cases.append(('29 km/s, not told', _event5(v, tu[v], None, st_, **ring5_kw(n_)), v))
            cases.append(('29 km/s, told 10 s late', _event5(v, tu[v], tu[v] + 10.0, st_, **ring5_kw(n_)), v))
        res = pmap(ring_case, [c[1] for c in cases])
        save('partD5_%s.pkl' % n_, [(c[0], r) for c, r in zip(cases, res)])
        log('  %s' % label)
        for v in speeds:
            sel = [i for i, c in enumerate(cases) if c[2] == v]
            after_table(log, [cases[i][:2] for i in sel], [res[i] for i in sel], T0 + tu[v])
            for i in sel:
                _short_line(log, cases[i][0], res[i])
                log('     %-40s the casing\'s first 12 shapes off the plan after the event: up to %.2f m together' % (cases[i][0], _moved(res[i], T0 + tu[v])))
        log('')
    # (2) the present cable: the casing copies fully for a while
    log('(2) The present cable. From the moment the controllers are told (at once), the casing copies the cable fully in every shape for 10, 30 or 60 s.')
    log('    The plan in that time is the path the pair then takes by itself, with the part that grows left to grow. After it the two-thirds law is back and')
    log('    the growing part is taken out as in T4 (over 300 s or its own growth time).')
    log('')
    for v in speeds:
        cases = [('%2.0f km/s, fully for %2.0f s' % (v / 1e3, T), _event_case(v, dict(release_at=tu[v]), tu[v], copy=T)) for T in ((10.0,) if quick else (10.0, 30.0, 60.0))]
        if not quick and v == 29e3:
            cases.append(('29 km/s, fully for 300 s', _event_case(v, dict(release_at=tu[v]), tu[v], copy=300.0)))
            cases.append(('29 km/s, fully for 600 s (to the end of this run)', _event_case(v, dict(release_at=tu[v]), tu[v], copy=600.0, t_after=600.0)))
        res = pmap(ring_case, [c[1] for c in cases])
        save('partD5_copy_v%d.pkl' % round(v / 1e3), [(c[0], r) for c, r in zip(cases, res)])
        after_table(log, cases, res, T0 + tu[v])
        for (name, _), r in zip(cases, res):
            _short_line(log, name, r)
            log('     %-40s the casing\'s first 12 shapes off the plan after the event: up to %.2f m together' % (name, _moved(r, T0 + tu[v])))
        log('')
    log.close()

def part_d6(quick=False):
    """The addition, item 3: what can be done after the motor is cut, on the present cable."""
    log = Log('partD6_coast_then_brake_or_release.txt')
    la = _plan_la(heavy_kw())
    log('The addition of 13 December, item 3 (SIM, 720 masses, present cable). The motor is cut in mid-launch and the controllers are told. The sled coasts')
    log('with the spacecraft on it. Then either it is braked to a stop with the spacecraft on it, or the spacecraft is let go at the end of the coasting')
    log('(a moment the controllers have known since the cut) and the empty sled is braked. Each run goes to 30 min after the sled has stopped.')
    log('')
    kw0 = {k: v for k, v in heavy_kw().items() if k != 'kind'}
    cases = []
    for v in ((20e3,) if quick else (20e3, 29e3)):
        tl = event_time(la, v)
        todo = [('braked with the spacecraft on after 5 min', dict(lost_at=tl, coast=300.0), tl)]
        if not quick:
            todo += [('the same, told 10 s late', dict(lost_at=tl, coast=300.0), tl + 10.0),
                     ('spacecraft let go after 45 min of coasting', dict(lost_at=tl, coast=2700.0, then_release=True), tl),
                     ('spacecraft let go after 30 min of coasting', dict(lost_at=tl, coast=1800.0, then_release=True), tl),
                     ('spacecraft let go after 15 min of coasting', dict(lost_at=tl, coast=900.0, then_release=True), tl)]
            if v == 29e3:
                todo += [('spacecraft let go after 60 min of coasting', dict(lost_at=tl, coast=3600.0, then_release=True), tl),
                         ('spacecraft let go after 5 min of coasting', dict(lost_at=tl, coast=300.0, then_release=True), tl)]
        for nm, act, know in todo:
            fl = Flight(**dict(kw0, t0=0.0, **act))
            cases.append(('%2.0f km/s, %s' % (v / 1e3, nm), _event_case(v, act, know, t_after=fl.t_stop - tl + 1800.0), tl, fl))
    t0 = time.time()
    res = pmap(ring_case, [c[1] for c in cases])
    save('partD6_results.pkl', [(c[0], r) for c, r in zip(cases, res)])
    log('(%.0f min of computing: %s)' % ((time.time() - t0) / 60.0, ', '.join('%.0f' % (r['wall'] / 60.0) for r in res)))
    log('')
    log('  largest gap error anywhere on the ring, mm (away from the sled in brackets), in each part of the run | line stations MN')
    log('  %-58s %17s %17s %17s %17s %17s %17s | %8s | %s' % ('', 'first 5 min', '5 min to end of', 'end of coasting', 'from then', 'last 10 min', '30 min after', 'stations', 'coasting ends, sled stops (min after the cut)'))
    log('  %-58s %17s %17s %17s %17s %17s %17s |' % ('', 'after the cut', 'coasting less 1 min', '+- 1 min', 'to 10 min before stop', 'before the stop', 'the stop'))
    for (name, par, tl, fl), r in zip(cases, res):
        t = r['t']
        te, tc, ts = T0 + tl, T0 + fl.t_rel, T0 + fl.t_stop
        cells = []
        for a, b in ((te, te + 300.0), (te + 300.0, tc - 60.0), (tc - 60.0, tc + 60.0), (tc + 60.0, ts - 600.0), (ts - 600.0, ts), (ts, ts + 1800.0)):
            m = (t > a + 1e-6) & (t <= b + 1e-6)
            cells.append('%8.1f (%6.1f)' % (1e3 * r['gap'][m].max(), 1e3 * r['gap_far'][m].max()) if m.any() else '%17s' % '-')
        log('  %-58s %s | %8.2f | %.0f, %.0f%s' % (name[:58], ' '.join(cells), r['fl'][t > te].max() / 1e6, (fl.t_rel - tl) / 60.0, (fl.t_stop - tl) / 60.0,
                                                  '' if r['ok'] else '   STOPPED %.0f s after the cut' % (r['t_stop'] - te)))
    log('')
    for (name, par, tl, fl), r in zip(cases, res):
        _short_line(log, name, r)
    log.close()

def part_d7(quick=False):
    """The addition, item 3, second set: the motor is cut at a stated time before the planned release."""
    log = Log('partD7_cut_before_the_planned_release.txt')
    la = _plan_la(heavy_kw())
    log('The addition of 13 December, item 3, second set (SIM, 720 masses, present cable). The plan leans into the planned release for most of an hour')
    log('before it. The motor is cut at a stated speed, which is a stated time before the planned release, and the controllers are told at once. Then')
    log('either the sled coasts 5 min and is braked with the spacecraft on it, or it coasts and lets the spacecraft go at the planned moment of release.')
    log('')
    new_v = (28e3,) if quick else (25e3, 27e3, 28e3, 29.5e3)
    tu = {v: event_time(la, v) for v in new_v + (29e3,)}
    saves = [(T0 + tu[v] - 1000.0, 'state_v%d%s.pkl' % (round(v / 1e3), SFX)) for v in new_v]
    base = [('planned launch', held35(launches=[heavy_kw()], saves=saves, t_end=T0 + tu[max(new_v)] - 990.0, rec=20.0))]
    run_ring(log, base, 'partD7_base.pkl')
    kw0 = {k: v for k, v in heavy_kw().items() if k != 'kind'}
    cases = []
    for v in sorted(tu):
        tl = tu[v]
        todo = [('let go at the planned moment', dict(lost_at=tl, coast=la.t_rel - tl, then_release=True))]
        if v != 29e3:
            todo.insert(0, ('braked with the spacecraft on after 5 min', dict(lost_at=tl, coast=300.0)))
        for nm, act in todo:
            fl = Flight(**dict(kw0, t0=0.0, **act))
            cases.append(('%4.1f km/s, %4.1f min before, %s' % (v / 1e3, (la.t_rel - tl) / 60.0, nm), _event_case(v, act, tl, t_after=fl.t_stop - tl + 1800.0), tl, fl))
    t0 = time.time()
    res = pmap(ring_case, [c[1] for c in cases])
    save('partD7_results.pkl', [(c[0], r) for c, r in zip(cases, res)])
    log('(%.0f min of computing: %s)' % ((time.time() - t0) / 60.0, ', '.join('%.0f' % (r['wall'] / 60.0) for r in res)))
    log('')
    log('  largest gap error anywhere on the ring, mm (away from the sled in brackets), in each part of the run | line stations MN')
    log('  %-62s %17s %17s %17s %17s %17s %17s | %8s | %s' % ('', 'first 5 min', '5 min to end of', 'end of coasting', 'from then', 'last 10 min', '30 min after', 'stations', 'coasting ends, sled stops (min after the cut)'))
    log('  %-62s %17s %17s %17s %17s %17s %17s |' % ('', 'after the cut', 'coasting less 1 min', '+- 1 min', 'to 10 min before stop', 'before the stop', 'the stop'))
    for (name, par, tl, fl), r in zip(cases, res):
        t = r['t']
        te, tc, ts = T0 + tl, T0 + fl.t_rel, T0 + fl.t_stop
        cells = []
        for a, b in ((te, te + 300.0), (te + 300.0, tc - 60.0), (tc - 60.0, tc + 60.0), (tc + 60.0, ts - 600.0), (ts - 600.0, ts), (ts, ts + 1800.0)):
            m = (t > a + 1e-6) & (t <= b + 1e-6)
            cells.append('%8.1f (%6.1f)' % (1e3 * r['gap'][m].max(), 1e3 * r['gap_far'][m].max()) if m.any() else '%17s' % '-')
        log('  %-62s %s | %8.2f | %.0f, %.0f%s' % (name[:62], ' '.join(cells), r['fl'][t > te].max() / 1e6, (fl.t_rel - tl) / 60.0, (fl.t_stop - tl) / 60.0,
                                                  '' if r['ok'] else '   STOPPED %.0f s after the cut' % (r['t_stop'] - te)))
    log('')
    for (name, par, tl, fl), r in zip(cases, res):
        _short_line(log, name, r)
    log.close()


def part_a5(quick=False):
    """A stretch of track that gives no force at all, passed by the sled (for Part D and the addition's item 3)."""
    log = Log('partA5_dead_stretch.txt')
    log('A dead stretch of track (SIM, fine straight model, 20 m masses, present cable). One stretch gives no force at all between the casing and the cable:')
    log('no commanded pull and no law. The plan knows nothing of it. The model\'s casing has no stiffness of its own, so nothing but the track holds a piece')
    log('of casing in its place; a real casing spreads the kick to its neighbors by an amount the book does not give.')
    log('')
    log('FORMULA: a piece of casing that the spacecraft passes gets the kick (pull) / V for each meter, and the sled\'s own 10 km give it (525 kg/m x 10 km x')
    log('the outward acceleration) / V more. With no pull back the piece moves off at that kick / 12,000 kg/m.')
    cases = []
    for V in ((29e3,) if quick else (29e3, 20e3, 10e3)):
        for L in ((20.0,) if quick else (20.0, 100.0, 500.0)):
            cases.append(('%2.0f km/s, %3.0f m dead' % (V / 1e3, L), dict(V=V, span=130e3, track=dict(site=1e9, site_at=60e3, site_len=L, site_dead=True), rec=0.002), V, L))
    if not quick:
        cases.append(('29 km/s,  20 m dead, empty sled', dict(V=29e3, span=130e3, mass=1.0, know=1.0, track=dict(site=1e9, site_at=60e3, site_len=20.0, site_dead=True), rec=0.002, craft=0.0), 29e3, 20.0))
    res = pmap(pass_case, [c[1] for c in cases])
    save('partA5_results.pkl', [(c[0], r) for c, r in zip(cases, res)])
    log('')
    log('  %-34s %12s %12s | %s' % ('', 'kick, craft', 'sled', 'largest gap error on the stretch, mm: when the spacecraft reaches the dead stretch (the sled\'s 10 km have passed it by then), and 2, 5, 10, 20, 50, 100, 200, 400 ms later | over 15 mm at, ms (before -, after +)'))
    log('  %-34s %12s %12s |' % ('', 'm/s', 'm/s'))
    for (name, par, V, L), r in zip(cases, res):
        acc = -push_per_kg(V)
        k_c = CRAFT_KG * acc / V / M_CASING
        k_s = SLED_KGM * SLED_LEN * acc / V / M_CASING
        x_dead = 5e3 + 60e3 + L                       # the spacecraft (running toward falling x) reaches this end first
        t_hit = (130e3 - 25e3 - x_dead) / V
        t, g = r['t'] - t_hit, r['gmax']
        cells = ['%8.1f' % (1e3 * g[t <= 0].max())]
        for ms in (2, 5, 10, 20, 50, 100, 200, 400):
            m = t <= ms / 1e3
            cells.append('%8.1f' % (1e3 * g[m].max()) if t.max() >= ms / 1e3 - 0.003 else '       -')
        over = t[g > 0.015]
        log('  %-34s %12.2f %12.2f | %s | %s' % (name, k_c, k_s, ' '.join(cells), '-' if not over.size else '%.0f' % (1e3 * over[0])))
    log.close()


PARTS = {'A1': part_a1, 'Cf': part_cf, 'G1': part_g1, 'B2': part_b2, 'B1': part_b1, 'D1f': part_d1f, 'D0': part_d0, 'D1': part_d1, 'D2': part_d2, 'D3': part_d3, 'C': part_c, 'B34': part_b34, 'G4': part_g4, 'E': part_e, 'E2': part_e2, 'F': part_f, 'A4': part_a4, 'G2': part_g2, 'B2x': part_b2x, 'B2s': part_b2s, 'D4': part_d4, 'D5f': part_d5f, 'D5': part_d5, 'D6': part_d6, 'D7': part_d7, 'A5': part_a5}

if __name__ == '__main__':
    which = sys.argv[1] if len(sys.argv) > 1 else ''
    quick = 'quick' in sys.argv[2:]
    if which not in PARTS:
        print('parts:', ' '.join(PARTS))
        sys.exit(0)
    PARTS[which](quick) if PARTS[which].__code__.co_argcount else PARTS[which]()
