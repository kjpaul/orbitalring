"""Round 33: the factory on the ring, the open points and Paul's adjustments (2026-12-09).

The runs of the round. The models are the particle models of round 32
(round32_sim.py, extended), and the per-shape formula of the ring in
round33_modes.py is used to choose settings before the particle runs test them.
Each part writes a log under runs/round33_logs/ and figures under
docs/round33_figures/.

    python tools/round33_factory.py A1 ...   (see the list at the bottom)

Book: Orbital Ring Engineering, Volume I (report only, nothing is written to the book).
"""
from __future__ import annotations

import json
import math
import os
import pickle
import sys
import time
from multiprocessing import Pool

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from round32_sim import (CIRC, EA_CABLE, G_NET, G_RING, GM, M_CABLE, M_CASING, OMEGA_E, R_RING,  # noqa: E402
                         T_BOOK, V_CABLE, V_CASING, V_ORBIT, V_REL, FollowFine, Ring, Stretch)

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
LOGS = os.path.join(os.environ.get('ORBITAL_RING_OUT', os.path.join(ROOT, 'runs')), 'round33_logs')
FIGS = os.path.join(ROOT, 'docs', 'round33_figures')
os.makedirs(LOGS, exist_ok=True)
os.makedirs(FIGS, exist_ok=True)
NPROC = int(os.environ.get('R33_NPROC', '4'))   # more processes than this run slower on this machine, not faster

# the three standing loads of round 32: weight N, length m, mass kg
SHIP = (39.6e6, 124.0, 5.0e6)
STATION = (63.3e6, 1000.0, 8.0e6)
HEAVY = (69.7e6, 100.0, 8.8e6)
LOADS = {'spacecraft 39.6 MN on 124 m': SHIP, 'station 63.3 MN on 1 km': STATION, 'station 69.7 MN on 100 m': HEAVY}

W_CASING = M_CASING * G_NET          # 95.0 kN/m
RATE_SUPPORT = 2 * 341e3             # N/m, the two casing support tracks at their rating
CAP_SUPPORT = 2 * 245.5e3            # N/m, the two at the book's cap (a parked spacecraft)
RATE_COMP = 2 * 287e3                # N/m, a pair of compensation tracks at their rating


class Log:
    def __init__(self, name):
        self.path = os.path.join(LOGS, name)
        self.f = open(self.path, 'w', encoding='utf-8')

    def __call__(self, *a):
        s = ' '.join(str(x) for x in a)
        print(s, flush=True)
        self.f.write(s + '\n')
        self.f.flush()

    def close(self):
        self.f.close()


def plt_setup():
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({'font.size': 15, 'axes.titlesize': 17, 'axes.labelsize': 16,
                         'legend.fontsize': 13, 'lines.linewidth': 2.2, 'figure.dpi': 110})
    return plt


def save(name, obj):
    with open(os.path.join(LOGS, name), 'wb') as f:
        pickle.dump(obj, f)


def load(name):
    with open(os.path.join(LOGS, name), 'rb') as f:
        return pickle.load(f)


def pmap(func, jobs):
    if len(jobs) == 1:
        return [func(jobs[0])]
    with Pool(min(NPROC, len(jobs))) as pool:
        return pool.map(func, jobs, chunksize=1)


# =====================================================================================
# The fine straight stretch with the following law (Parts A and D)
# =====================================================================================
def load_density(x, x0, a, shape):
    """Share of a load for each meter (1/m, whole = 1): 'square', or 'ramp' with the
    force rising over a quarter of the length at each end."""
    s = np.abs(x - x0)
    if shape == 'square':
        return np.where(s <= a / 2, 1.0 / a, 0.0)
    return np.clip((a / 2 - s) / (a / 4), 0.0, 1.0) / (0.75 * a)


def node_share(xk, dk, x0, a, shape='square', sub=16):
    """Share of the load that stands on each casing mass (sums to 1)."""
    w = np.zeros_like(xk)
    for o in (np.arange(sub) + 0.5) / sub - 0.5:
        w += load_density(xk + o * dk, x0, a, shape)
    return w / w.sum()


def smoothstep(s):
    s = min(1.0, max(0.0, s))
    return s * s * (3 - 2 * s)


def fine_case(par):
    """One run of the fine stretch: the cable runs through, the casing rides on it with
    the following law, a load stands on the casing. Returns the settled profiles."""
    span = par.get('span', 200e3)
    guide = par.get('guide', 10e3)
    d = par.get('d', 20.0)
    c0, c1 = par.get('casing', (10e3, span - 10e3))
    x0 = par.get('x0', 0.4 * span)
    lawp = dict(k=1e7, gam=1.5, tau=1.0, lf=5e3, ref='flat', ti=20.0)
    lawp.update(par.get('law', {}))
    mc, ten, ea, v = par.get('mc', M_CABLE), par.get('tension', T_BOOK), par.get('ea', EA_CABLE), par.get('v', V_REL)
    law = FollowFine(mc=mc, v=v, **lawp)
    st = Stretch(span=span, guide=guide, d=d, v=v, tension=ten, mc=mc, ea=ea, casing=True, dk=d,
                 casing_from=c0, casing_to=c1, law=law, ei=par.get('ei', 0.0))
    F, a, mass = par['load']
    shape = par.get('shape', 'square')
    t_ramp = par.get('t_ramp', 5.0)
    t_off = par.get('t_off')                         # take the load off again from this time
    w = node_share(st.xk, st.dk, x0, a, shape)

    def frac(t):
        f = smoothstep(t / t_ramp)
        if t_off is not None:
            f -= smoothstep((t - t_off) / t_ramp)
        return f
    st.mk_line = st.mk_line + mass * w / st.dk
    know = par.get('know', 1.0)                      # the load the bearing is told of / the true load
    pat = par.get('pattern')                         # (length, shape): the support is spread over this length
    wf = w if pat is None else node_share(st.xk, st.dk, x0 + (pat[2] if len(pat) > 2 else 0.0), pat[0], pat[1])
    st.loads.append((w, lambda t: F * frac(t), know * wf / st.dk))
    dmom = mc * v * v - ten
    if lawp['ref'] == 'known':
        # the corner a known load makes in the cable's path: y'' = -(push for each meter) / (m v^2 - T)
        slope = -np.cumsum(know * F * wf) / dmom
        corner = np.cumsum(slope) * st.dk
        law.ref_fn = lambda s, t: frac(t) * corner
    dt = par.get('dt', 0.8e-3)
    t_end = par.get('t_end', 60.0)
    e0 = st.energy()
    inner = (st.xk > c0 + 3 * lawp['lf']) & (st.xk < c1 - 3 * lawp['lf'])
    near = np.abs(st.xk - x0) <= max(a, 500.0)
    ts, gmax, gnear, fbmax = [], [], [], []
    late = np.zeros(st.nk)
    fb_peak = np.zeros(st.nk)
    t_late = par.get('t_late', t_end - 10.0)

    def rec(s):
        ts.append(s.t)
        g = np.abs(s.gap)
        gmax.append(float(g[inner].max()))
        gnear.append(float(g[near].max()))
        fbmax.append(float(np.abs(law.f_feedback[inner]).max()))
        np.maximum(fb_peak, np.abs(law.f_feedback), out=fb_peak)
        if s.t >= t_late:
            np.maximum(late, g, out=late)
    st.run(t_end, dt, rec_every=par.get('rec', 0.25), rec=rec)
    xc, yc = st.profile()
    up = (xc > x0 - 15e3) & (xc < x0 - a / 2 - 1e3)
    dn = (xc > x0 + a / 2 + 1e3) & (xc < x0 + 15e3)
    s_up = np.polyfit(xc[up], yc[up], 1)[0]
    s_dn = np.polyfit(xc[dn], yc[dn], 1)[0]
    under = (xc >= x0 - a / 2) & (xc <= x0 + a / 2)
    xu, yu = xc[under], yc[under]
    chord = yu[0] + (yu[-1] - yu[0]) * (xu - xu[0]) / max(xu[-1] - xu[0], 1e-9)
    bow = float(np.abs(yu - chord).max())
    out = dict(par={k: v_ for k, v_ in par.items()}, xk=st.xk.copy(), gap=st.gap.copy(), yk=st.yk.copy(), yref=np.array(st.yref, copy=True),
               ycab=(st.yk - st.gap), ff=st.ff.copy(), fb=law.f_feedback.copy(), fb_peak=fb_peak, late=late, inner=inner,
               t=np.array(ts), gmax=np.array(gmax), gnear=np.array(gnear), fbmax=np.array(fbmax),
               turn=s_dn - s_up, turn_formula=-F / dmom, bow=bow, x0=x0, a=a,
               e_resid=st.energy() - e0 - st.work_bearing - st.work_load - st.work_guide, work_load=st.work_load,
               work_bearing=st.work_bearing, work_guide=st.work_guide, ten_change=st.tension_mean() - ten)
    if st.ei > 0:
        out['moment'] = st.moment.copy()
    return out


def gap_summary(r, km=(1.0, 5.0, 10.0, 20.0, 40.0)):
    """Gap error at the load and at set distances after it (mm), from the settled profile."""
    x, g = r['xk'] - r['x0'], r['gap']
    at = float(np.abs(g[np.abs(x) <= max(r['a'], 200.0)]).max())
    win = np.abs(x) <= 10e3
    w10 = float(np.abs(g[win]).max())
    out = [1e3 * at, 1e3 * w10]
    for k in km:
        out.append(1e3 * float(np.interp(k * 1e3, x, g)))
    return out


def part_a1(quick=False):
    """Part A items 1 and 2: the gap all along the fine stretch, the three loads, four smoothings,
    with the reference flat, following the casing slowly, and carrying the known corner."""
    log = Log('partA1_gap_at_the_load.txt')
    lfs = [2e3, 5e3, 10e3, 20e3]
    jobs, names = [], []
    for lname, ld in LOADS.items():
        for lf in lfs:
            span = 120e3 if lf <= 5e3 else (170e3 if lf <= 10e3 else 300e3)
            for ref in ('flat', 'follow', 'known'):
                p = dict(load=ld, span=span, law=dict(lf=lf, ref=ref, ti=5.0), t_end=30.0 if quick else (50.0 if ref == 'flat' else 70.0))
                if ref == 'known':
                    p['t_ramp'] = 15.0
                jobs.append(p)
                names.append((lname, lf, ref))
    if quick:
        jobs, names = jobs[:3], names[:3]
    t0 = time.time()
    res = pmap(fine_case, jobs)
    log('Part A, items 1 and 2: the fine straight stretch with the following law (SIM).')
    log('Cable masses 20 m apart, step 0.8 ms, bearing stiffness 1e7 N/m2, casing asked to stand at 1/1.5 of the smoothed cable shape,')
    log('tau 1 s. The load stands on the casing at 40% of the stretch and is put on over 5 s (15 s with the known corner).')
    log('Reference: flat = the line the cable arrives on; follow = moves to where the casing stands with a time of 5 s (shortened so that the run can show the end state);')
    log('known = carries the corner that the known load makes in the cable path. Stretch 120 km (smoothing 2 and 5 km), 170 km (10 km), 300 km (20 km).')
    log('Gap error in mm: at the load, the largest within 10 km of it, and at 1, 5, 10, 20, 40 km after the load. (%.0f s of computing)' % (time.time() - t0))
    log('')
    log('%-28s %6s %-7s %9s %9s %8s %8s %8s %8s %8s   %10s %9s %9s' % ('load', 'smooth', 'ref', 'at load', '+-10 km', '1 km', '5 km', '10 km', '20 km', '40 km', 'turn urad', 'formula', 'fb kN/m'))
    for (lname, lf, ref), r in zip(names, res):
        gs = gap_summary(r)
        log('%-28s %4.0f km %-7s %9.3f %9.3f %8.3f %8.3f %8.3f %8.3f %8.3f   %10.4f %9.4f %9.3f'
            % (lname, lf / 1e3, ref, gs[0], gs[1], gs[2], gs[3], gs[4], gs[5], gs[6], 1e6 * r['turn'], 1e6 * r['turn_formula'],
               1e-3 * float(np.abs(r['fb'][r['inner']]).max())))
    log('')
    log('Energy left over after the work of the load, the bearing and the guide at the far end, as a share of the largest of the three')
    log('(the leftover arises in the guide, where the turned cable is pulled back to the axis, and falls by four with half the step):')
    worst = max(abs(r['e_resid']) / max(abs(r['work_load']), abs(r['work_bearing']), abs(r['work_guide']), 1.0) for r in res)
    log('   worst case %.2e' % worst)
    save('partA1_results.pkl', [(n, {k: v for k, v in r.items() if k not in ('late',)}) for n, r in zip(names, res)])
    log.close()


def part_a1b(quick=False):
    """Part A item 1 again with the reference that is driven by the gap itself (round 32's
    slow return): d(ref)/dt = -gap / ti. The reference that follows the casing (part_a1,
    'follow') brings only the smoothed gap to zero and leaves a pattern shorter than the
    smoothing; this one brings the gap to zero at every place."""
    log = Log('partA1b_gap_driven_reference.txt')
    jobs, names = [], []
    for lname, ld in LOADS.items():
        for lf in [2e3, 5e3, 10e3, 20e3]:
            span = 120e3 if lf <= 5e3 else (170e3 if lf <= 10e3 else 300e3)
            jobs.append(dict(load=ld, span=span, law=dict(lf=lf, ref='gap', ti=5.0), t_end=20.0 if quick else 90.0, t_late=0.0))
            names.append((lname, lf, 'gap'))
    if quick:
        jobs, names = jobs[:2], names[:2]
    res = pmap(fine_case, jobs)
    log('Part A, item 1, with the reference driven by the gap itself, d(ref)/dt = -gap / ti, ti = 5 s here so that the run can show the end (SIM).')
    log('Gap error in mm at the end of 90 s: at the load, the largest within 10 km, and at 1, 5, 10, 20, 40 km after the load;')
    log('then the largest anywhere at any time while the load came on over 5 s and the reference caught up.')
    log('')
    log('%-28s %6s %9s %9s %8s %8s %8s %8s %8s   %12s' % ('load', 'smooth', 'at load', '+-10 km', '1 km', '5 km', '10 km', '20 km', '40 km', 'largest ever'))
    for (lname, lf, ref), r in zip(names, res):
        gs = gap_summary(r)
        log('%-28s %4.0f km %9.3f %9.3f %8.3f %8.3f %8.3f %8.3f %8.3f   %12.2f'
            % (lname, lf / 1e3, gs[0], gs[1], gs[2], gs[3], gs[4], gs[5], gs[6], 1e3 * r['gmax'].max()))
    save('partA1b_results.pkl', [(n, {k: v for k, v in r.items() if k not in ('late',)}) for n, r in zip(names, res)])
    log.close()


def part_a1c(quick=False):
    """Part A: the assumed figures of the law swept (stiffness, the share the casing copies,
    tau), for the spacecraft with a smoothing of 5 km, and the load known 5% wrong."""
    log = Log('partA1c_law_figures_swept.txt')
    variants = [('as in item 1 (1e7 N/m2, 1/1.5, tau 1 s)', {}, {}),
                ('stiffness 3e6 N/m2', dict(k=3e6), {}),
                ('stiffness 2e7 N/m2', dict(k=2e7), dict(dt=0.4e-3)),
                ('casing copies 1/1.3', dict(gam=1.3), {}),
                ('casing copies 1/2', dict(gam=2.0), {}),
                ('tau 0.3 s', dict(tau=0.3), {}),
                ('tau 2 s', dict(tau=2.0), dict(dt=0.4e-3)),
                ('load known 5% too small', {}, dict(know=0.95)),
                ('load known 20% too small', {}, dict(know=0.80))]
    jobs, names = [], []
    for name, lw, extra in variants:
        for ref in ('flat', 'known'):
            if 'know' in extra and ref == 'flat':
                continue
            jobs.append(dict(load=SHIP, span=120e3, law=dict(lf=5e3, ref=ref, **lw), t_ramp=5.0 if ref == 'flat' else 15.0,
                             t_end=15.0 if quick else 50.0, **extra))
            names.append((name, ref))
    if quick:
        jobs, names = jobs[:2], names[:2]
    res = pmap(fine_case, jobs)
    log('Part A: the assumed figures of the law swept, spacecraft 39.6 MN on 124 m, smoothing 5 km (SIM).')
    log('Gap error in mm: at the load, the largest within 10 km of it, and at 1, 5, 10, 20, 40 km after the load.')
    log('')
    log('%-44s %-7s %9s %9s %8s %8s %8s %8s %8s' % ('', 'ref', 'at load', '+-10 km', '1 km', '5 km', '10 km', '20 km', '40 km'))
    for (name, ref), r in zip(names, res):
        gs = gap_summary(r)
        log('%-44s %-7s %9.3f %9.3f %8.3f %8.3f %8.3f %8.3f %8.3f' % (name, ref, gs[0], gs[1], gs[2], gs[3], gs[4], gs[5], gs[6]))
    save('partA1c_results.pkl', [(n, {k: v for k, v in r.items() if k not in ('late',)}) for n, r in zip(names, res)])
    log.close()


def part_a3(quick=False):
    """Part A item 3: Paul's pattern. The support for the spacecraft is spread ahead of and
    behind it; the law, the truss and the gap share what the pattern leaves at the load."""
    log = Log('partA3_pattern_ahead_and_behind.txt')
    jobs, names = [], []
    for ei in (0.0, 2e12, 2e14):
        for pat in (None, (250.0, 'square'), (1000.0, 'square'), (1000.0, 'ramp')):
            p = dict(load=SHIP, span=120e3, law=dict(lf=5e3, ref='known'), t_ramp=15.0, t_end=20.0 if quick else 50.0, ei=ei)
            if pat:
                p['pattern'] = pat
            jobs.append(p)
            names.append((ei, pat))
    res = pmap(fine_case, jobs)
    log('Part A, item 3: the support for the 39.6 MN spacecraft (124 m) spread ahead of and behind it (SIM).')
    log('Law as in item 1 with a smoothing of 5 km; the reference carries the path that the commanded pattern makes in the cable.')
    log('"Push at the load" is what the bearing really pushes under the spacecraft (commanded + the law\'s own part), for each meter.')
    log('')
    log('%-12s %-22s %12s %14s %14s %16s %14s %12s' % ('truss EI', 'commanded pattern', 'gap at load', 'commanded', 'law adds', 'push at load', 'truss moment', 'path bow'))
    log('%-12s %-22s %12s %14s %14s %16s %14s %12s' % ('N m2', '', 'mm', 'kN/m', 'kN/m', 'kN/m', 'MN m', 'mm'))
    for (ei, pat), r in zip(names, res):
        x = r['xk'] - r['x0']
        under = np.abs(x) <= 62.0
        gl = 1e3 * float(np.abs(r['gap'][np.abs(x) <= 600.0]).max())
        ffm = 1e-3 * float(r['ff'][under].mean())
        fbm = 1e-3 * float(r['fb'][under].mean())
        mom = 1e-6 * float(np.abs(r['moment']).max()) if 'moment' in r else 0.0
        log('%-12s %-22s %12.3f %14.1f %14.1f %16.1f %14.2f %12.4f'
            % ('none' if ei == 0 else '%.0e' % ei, 'under the load' if pat is None else '%g m, %s' % pat, gl, ffm, fbm, ffm + fbm, mom, 1e3 * r['bow']))
    save('partA3_results.pkl', list(zip(names, res)))
    log.close()


def shape_bow(F, a, shape, dmom, n=4001):
    """Bow of the cable's path across a load of length a (m): the largest distance of the
    path from the chord across the load, from y'' = -(push for each meter) / (m v^2 - T)."""
    x = np.linspace(-a / 2, a / 2, n)
    q = F * load_density(x, 0.0, a, shape)
    slope = -np.cumsum(q) * (x[1] - x[0]) / dmom
    y = np.cumsum(slope) * (x[1] - x[0])
    chord = y[0] + (y[-1] - y[0]) * (x - x[0]) / a
    return float(np.abs(y - chord).max())


def part_a5(quick=False):
    """Part A item 5: the factory spread out. The same 39.6 MN on 124 m, 1, 2, 5 and 10 km,
    with square ends and with a ramp over a quarter of the length at each end."""
    log = Log('partA5_factory_spread_out.txt')
    F, _, mass = SHIP
    dmom = M_CABLE * V_REL**2 - T_BOOK
    jobs, names = [], []
    for a in (124.0, 1e3, 2e3, 5e3, 10e3):
        for shape in ('square', 'ramp'):
            for ref in ('flat', 'known'):
                jobs.append(dict(load=(F, a, mass), shape=shape, span=120e3, law=dict(lf=5e3, ref=ref), t_ramp=5.0 if ref == 'flat' else 15.0,
                                 t_end=20.0 if quick else 50.0))
                names.append((a, shape, ref))
    if quick:
        jobs, names = jobs[:4], names[:4]
    res = pmap(fine_case, jobs)
    log('Part A, item 5: the same 39.6 MN spread over a longer stretch of casing (SIM, with FORMULA beside it).')
    log('Law of item 1, smoothing 5 km. "ramp": the force for each meter rises over a quarter of the length at each end.')
    log('Tracks: the two casing support tracks carry the casing (95.0 kN/m) and the standing load: cap 491 kN/m, rating 682 kN/m for the pair.')
    log('')
    log('%-8s %-7s %10s %10s %10s %10s %10s %11s %11s %10s %12s %12s' % ('length', 'ends', 'turn', 'formula', 'bow', 'formula', 'load', 'support', 'share of', 'time under', 'gap at load', 'gap at load'))
    log('%-8s %-7s %10s %10s %10s %10s %10s %11s %11s %10s %12s %12s' % ('m', '', 'urad', 'urad', 'mm', 'mm', 'kN/m', 'pair kN/m', 'the cap', 'the load s', 'flat ref mm', 'known mm'))
    by = {n: r for n, r in zip(names, res)}
    for a in (124.0, 1e3, 2e3, 5e3, 10e3):
        for shape in ('square', 'ramp'):
            if (a, shape, 'flat') not in by:
                continue
            rf, rk = by[(a, shape, 'flat')], by[(a, shape, 'known')]
            peak = F * (1.0 / a if shape == 'square' else 1.0 / (0.75 * a))
            gf = 1e3 * float(np.abs(rf['gap'][np.abs(rf['xk'] - rf['x0']) <= max(a / 2, 200.0)]).max())
            gk = 1e3 * float(np.abs(rk['gap'][np.abs(rk['xk'] - rk['x0']) <= max(a / 2, 200.0)]).max())
            log('%-8.0f %-7s %10.4f %10.4f %10.4f %10.4f %10.1f %11.1f %10.0f%% %10.3f %12.3f %12.3f'
                % (a, shape, 1e6 * rk['turn'], 1e6 * rk['turn_formula'], 1e3 * rk['bow'], 1e3 * shape_bow(F, a, shape, dmom), peak / 1e3,
                   (peak + W_CASING) / 1e3, 100 * (peak + W_CASING) / CAP_SUPPORT, a / V_REL, gf, gk))
    save('partA5_results.pkl', list(zip(names, res)))
    log.close()


# =====================================================================================
# Part D: one pass of the design sled over the fine stretch
# =====================================================================================
SLED_LEN = 10e3            # m
SLED_KGM = 525.0           # kg/m of sled hardware (Chapter 10)
CRAFT_KG = 5.0e6           # the spacecraft, on the last CRAFT_LEN of the sled
CRAFT_LEN = 124.0


def trapezoid(x, half_base, half_top):
    """A shape that is 1 inside +-half_top and falls to 0 at +-half_base."""
    return np.clip((half_base - np.abs(x)) / max(half_base - half_top, 1e-9), 0.0, 1.0)


def sled_case(par):
    """One pass of the sled at a fixed speed V over the casing, against the cable's travel.
    The sled's push on the casing (along the radius) is its mass for each meter times
    (g - v^2 / r), v its speed in space; negative = it pulls the casing outward. The
    tracks are commanded ahead: the spacecraft's push is met by a pull spread over a zone
    that travels with the sled (75 ms long at any one place, not shorter than the
    spacecraft), the light sled's own push is met where it is. The casing's movement that
    this plan makes is known in advance and is left out of what the law holds the casing to."""
    V = par['V']
    span = par.get('span', 130e3)
    d = par.get('d', 20.0)
    c0, c1 = 5e3, span - 5e3
    lawp = dict(k=1e7, gam=1.5, tau=1.0, lf=5e3, ref='flat')
    lawp.update(par.get('law', {}))
    law = FollowFine(**lawp)
    st = Stretch(span=span, guide=10e3, d=d, v=V_REL, casing=True, dk=d, casing_from=c0, casing_to=c1, law=law, ei=par.get('ei', 0.0))
    v_space = V + V_CASING
    acc = G_RING - v_space**2 / R_RING                 # m/s2, push toward the Earth for each kg (negative: outward)
    f_craft = CRAFT_KG * acc                           # N
    q_sled = SLED_KGM * acc                            # N/m
    # the stretch of casing that the sled's push and the commanded support act on: all of it from
    # x_to to x_from, fading out over `fade` beyond (the stretch model has no room for a whole launch)
    x_from, x_to = par.get('x_from', 85e3), par.get('x_to', 45e3)
    fade = par.get('fade', 5e3)
    zone = max(par.get('zone_time', 0.075) * V, CRAFT_LEN)
    edge = max(25.0, par.get('rise', 0.010) * V)       # coils of 25 m, current rise 10 ms
    x_start = x_from + fade + zone                     # where the spacecraft's middle is at t = 0
    t_pass = (x_start - (x_to - fade - zone)) / V + par.get('t_wait', 0.0)      # when the spacecraft has left the stretch
    ahead = par.get('ahead', True)
    plan_on = par.get('plan', True)
    xk = st.xk
    dt = par.get('dt', 0.8e-3)
    plan = np.zeros((2, st.nk))
    state = dict(t=0.0, a=np.zeros(st.nk))
    sub = (np.arange(16) + 0.5) / 16 - 0.5
    # round 34: a load that stands on the casing while the sled passes (dict F, a, mass, x, t_ramp), and a
    # wait before the sled starts, so that the standing load has settled. Without them nothing changes.
    stand = par.get('stand')
    t_wait = par.get('t_wait', 0.0)
    stand_ff = np.zeros(st.nk)
    fac = np.zeros(st.nk, dtype=bool)
    if stand:
        w_s = node_share(st.xk, st.dk, stand['x'], stand['a'])
        st.mk_line = st.mk_line + stand.get('mass', 0.0) * w_s / st.dk
        st.loads.append((w_s, lambda t: stand['F'] * smoothstep(t / stand.get('t_ramp', 5.0)), w_s / st.dk))
        stand_ff = stand['F'] * w_s / st.dk
        fac = np.abs(st.xk - stand['x']) <= max(stand['a'], 500.0)
    gfac = []
    sweep = V * dt                                     # the sled's travel in one step

    def boxavg(func):
        out = np.zeros(st.nk)
        for o in sub:
            out += func(xk + o * st.dk)
        return out / 16

    def swept_box(x, mid, length):
        """A box of this length and unit area, averaged over the sled's travel during one
        step, so that every casing mass gets the right impulse as the box passes it."""
        hb, ht = 0.5 * (length + sweep), 0.5 * abs(length - sweep)
        return trapezoid(x - mid, hb, ht) / max(length, sweep)

    window = boxavg(lambda x: np.array([smoothstep(v_) for v_ in (x - (x_to - fade)) / fade]) * np.array([smoothstep(v_) for v_ in ((x_from + fade) - x) / fade]))
    # the planned path of the cable: a second cable with no casing, pushed by the commanded support alone.
    # The launch is planned ahead, so this path is known, and it is the reference of the law.
    shadow = None
    if par.get('shadow', True):
        shadow = Stretch(span=span, guide=10e3, d=d, v=V_REL, mc=par.get('shadow_mass', M_CABLE))
        shadow.cable_force = lambda sh, xm: -np.interp(xm, xk, state['cmd'], left=0.0, right=0.0) * sh.d
        law.ref = 'known'
        law.ref_fn = lambda s, t: state['ref']
    state['cmd'] = np.zeros(st.nk)
    state['ref'] = np.zeros(st.nk)

    def mover(s, t):
        xc = x_start - V * max(t - t_wait, 0.0)        # middle of the spacecraft
        rear = xc + CRAFT_LEN / 2
        # the push: spacecraft on its 124 m, the sled's own mass over 10 km ahead of the rear (toward falling x)
        own = boxavg(lambda x: q_sled * SLED_LEN * swept_box(x, rear - SLED_LEN / 2, SLED_LEN))
        q = window * (boxavg(lambda x: f_craft * swept_box(x, xc, CRAFT_LEN)) + own)
        if ahead:
            w = boxavg(lambda x: trapezoid(x - xc, zone / 2 + edge / 2, max(zone / 2 - edge / 2, 0.0)))
            cmd = window * (f_craft * w / max(w.sum() * s.dk, 1e-30) + own)
        else:
            cmd = q.copy()
        # the planned movement of the casing: (commanded support - push) / casing mass, integrated in time
        # with the same rule as the step of the model
        dt_ = t - state['t']
        if plan_on:
            a_new = (cmd - q) / s.mk_line
            if dt_ > 0:
                plan[0] += dt_ * plan[1] + 0.5 * dt_ * dt_ * state['a']
                plan[1] += 0.5 * dt_ * (state['a'] + a_new)
            state['a'] = a_new
        state['cmd'] = cmd + stand_ff * smoothstep(t / stand.get('t_ramp', 5.0)) if stand else cmd
        if shadow is not None and dt_ > 0:
            shadow.step(dt_)
            xs_, ys_ = shadow.profile()
            state['ref'] = np.interp(xk, xs_, ys_)
        state['t'] = t
        return q, cmd
    st.moving.append(mover)
    if plan_on:
        law.plan = plan
    t_after = par.get('t_after', 60.0)
    t_end = t_pass + t_after
    e0 = st.energy()
    l0 = st.ten / st.ks + st.l0
    marks = [t_pass + x for x in par.get('marks', (1.0, 10.0, 60.0)) if x <= t_after + 1e-9]
    account = []
    ts, gmax, gplan, ykmax, vkmax = [], [], [], [], []
    peak = dict(gap=0.0, off=0.0, yk=0.0, vk=0.0, fb=0.0, ff=0.0, dten_hi=0.0, dten_lo=0.0, curv=0.0, curv_k=0.0)
    ten_hi = np.full(st.n, -1e30)
    ten_lo = np.full(st.n, 1e30)
    inner = (xk > c0 + 3 * lawp['lf']) & (xk < c1 - 3 * lawp['lf'])
    snap = {}

    def parts(s):
        ke_cy = 0.5 * s.m * float(np.sum(s.vy**2))
        ke_cx = 0.5 * s.m * float(np.sum((s.vx - s.v0) ** 2)) + s.m * s.v0 * float(np.sum(s.vx - s.v0))
        ln = s.ten / s.ks + s.l0
        pe = 0.5 * s.ks * float(np.sum((ln - s.l0) ** 2 - (s.d - s.l0) ** 2))
        pe2 = 0.5 * s.ks * float(np.sum((ln - l0) ** 2))            # the part that swings (second order in the change)
        ke_k = 0.5 * float(np.sum(s.mk_line * s.dk * s.vyk**2))
        return dict(t=s.t, cable_sideways=ke_cy, cable_along=ke_cx, stretch=pe, stretch_swing=pe2, casing=ke_k,
                    push=s.work_load, bearing=s.work_bearing, guide=s.work_guide,
                    resid=s.energy() - e0 - s.work_bearing - s.work_load - s.work_guide)

    def rec(s):
        g = np.abs(s.gap[inner])
        off = np.abs((s.yk - plan[0])[inner] - (s.yk - s.gap)[inner])      # gap error with the planned movement taken out
        peak['gap'] = max(peak['gap'], float(g.max()))
        peak['off'] = max(peak['off'], float(off.max()))
        peak['yk'] = max(peak['yk'], float(np.abs(s.yk[inner]).max()))
        peak['vk'] = max(peak['vk'], float(np.abs(s.vyk[inner]).max()))
        peak['fb'] = max(peak['fb'], float(np.abs(law.f_feedback[inner]).max()))
        peak['ff'] = max(peak['ff'], float(np.abs(s.ff[inner]).max()))
        np.maximum(ten_hi, s.ten, out=ten_hi)
        np.minimum(ten_lo, s.ten, out=ten_lo)
        yc = s.yk - s.gap
        cv = np.abs(np.gradient(np.gradient(yc, s.dk), s.dk))[inner]
        peak['curv'] = max(peak['curv'], float(cv.max()))
        ck = np.abs(np.gradient(np.gradient(s.yk, s.dk), s.dk))[inner]
        peak['curv_k'] = max(peak['curv_k'], float(ck.max()))
        ts.append(s.t)
        gmax.append(float(g.max()))
        gplan.append(float(off.max()))
        ykmax.append(float(np.abs(s.yk[inner]).max()))
        if stand:
            gfac.append(float(np.abs((s.gap - plan[0])[fac]).max()))
        if marks and s.t >= marks[0] - 0.05:
            marks.pop(0)
            account.append(parts(s))
        tm = x_start - V * max(s.t - t_wait, 0.0)
        if 'mid' not in snap and tm <= 0.5 * (x_from + x_to):
            snap['mid'] = dict(t=s.t, xk=xk.copy(), gap=s.gap.copy(), yk=s.yk.copy(), plan=plan[0].copy(), ff=s.ff.copy(), fb=law.f_feedback.copy(), xc=tm)
    account.append(parts(st))
    if t_wait > 0:
        st.run(t_wait, dt, rec_every=0.25, rec=rec)
    st.run(t_pass, dt, rec_every=par.get('rec', 0.004 if V >= 5e3 else 0.02), rec=rec)
    account.append(parts(st))
    if t_after > 0:
        st.run(t_end, dt, rec_every=0.1, rec=rec)
    dten = ten_hi - ten_lo
    ea = EA_CABLE
    return dict(par=par, V=V, v_space=v_space, acc=acc, f_craft=f_craft, q_sled=q_sled, zone=zone, edge=edge, t_pass=t_pass,
                peak=peak, account=account, t=np.array(ts), gmax=np.array(gmax), goff=np.array(gplan), ykmax=np.array(ykmax), snap=snap,
                strain_swing=float(dten.max() / ea), swing_energy=float(np.sum(0.5 * (dten / 2) ** 2 / ea * st.d)),
                plan_end=float(np.abs(plan[0]).max()), plan_peak=None, n_inner=int(inner.sum()), gfac=np.array(gfac), t_wait=t_wait,
                final=dict(xk=xk.copy(), gap=st.gap.copy(), yk=st.yk.copy(), plan=plan[0].copy(), vyk=st.vyk.copy(), vy_cable=st.vy_cable_at.copy()))


PARTS_D_SPEEDS = (1e3, 5e3, 10e3, 20e3, 30e3)


def part_d(quick=False):
    log = Log('partD_sled_pass.txt')
    jobs = [dict(V=V, t_after=5.0 if quick else 60.0) for V in PARTS_D_SPEEDS]
    jobs += [dict(V=V, t_after=2.0, ahead=False, plan=False) for V in ((30e3,) if quick else PARTS_D_SPEEDS)]
    jobs += [dict(V=V, t_after=5.0, shadow=False) for V in ((30e3,) if quick else (1e3, 10e3, 30e3))]
    if quick:
        jobs = jobs[3:]
    t0 = time.time()
    res = pmap(sled_case, jobs)
    save('partD_results.pkl', res)
    log('Part D: one pass of the design sled over 40 km of the fine stretch, at a fixed speed, against the cable\'s travel (SIM). %.0f s of computing.' % (time.time() - t0))
    log('Sled: 10 km, 525 kg/m, with the 5,000 t spacecraft on its last 124 m. Push along the radius = mass x (g - v^2/r), v in space.')
    log('Law of Part A (1e7 N/m2, smoothing 5 km, flat reference). Tracks commanded ahead: a pull spread over a zone that travels with the sled.')
    log('')
    for r in res:
        p = r['par']
        pk = r['peak']
        log('Sled at %.0f km/s over the casing (%.0f m/s in space, %.0f m/s past the cable): spacecraft push %+.1f MN (%+.0f kN/m on 124 m), sled alone %+.2f kN/m.'
            % (r['V'] / 1e3, r['v_space'], r['V'] + V_REL, r['f_craft'] / 1e6, r['f_craft'] / CRAFT_LEN / 1e3, r['q_sled'] / 1e3))
        if p.get('ahead', True):
            log('   tracks commanded ahead: zone %.0f m with ends of %.0f m, pull %.1f kN/m (a compensation pair is rated %.0f kN/m)'
                % (r['zone'], r['edge'], abs(r['f_craft']) / r['zone'] / 1e3, RATE_COMP / 1e3))
        else:
            log('   tracks NOT commanded ahead and no planned movement: the support is commanded where the push is')
        log('   reference of the law: %s' % ('the planned path of the cable (a cable alone, pushed by the commanded support)' if p.get('shadow', True) else 'flat (the path of the cable is not predicted)'))
        U = r['V'] + V_REL
        total = r['f_craft'] + r['q_sled'] * SLED_LEN
        log('   FORMULA R6: the cable leaves turned by %+.2f urad by the spacecraft and %+.2f urad by the whole sled, moving sideways at %+.3f and %+.3f m/s'
            % (-1e6 * r['f_craft'] / (M_CABLE * U**2 - T_BOOK), -1e6 * total / (M_CABLE * U**2 - T_BOOK), -r['f_craft'] / (M_CABLE * U), -total / (M_CABLE * U)))
        sn = r['snap'].get('mid')
        if sn is not None:
            xr = sn['xk'] - sn['xc']                      # distance from the spacecraft; the sled body lies at negative xr, the wake at positive
            offp = sn['gap'] - sn['plan']
            def at(lo, hi):
                m_ = (xr >= lo) & (xr <= hi)
                return 1e3 * float(np.abs(offp[m_]).max()) if m_.any() else float('nan')
            log('   SIM, sled at mid-stretch: gap by plan at the spacecraft %+.2f mm; gap error off the plan: at the spacecraft %.2f mm, under the sled body %.2f mm,'
                % (1e3 * float(sn['plan'][np.argmin(np.abs(xr))]), at(-r['zone'] / 2, r['zone'] / 2), at(-SLED_LEN, -r['zone'] / 2)))
            log('        behind the sled within 1 km %.2f mm, 1 to 5 km %.2f mm, 5 to 10 km %.2f mm; ahead of the sled %.3f mm; cable moved %.1f mm at the spacecraft, casing %.1f mm'
                % (at(r['zone'] / 2, 1e3), at(1e3, 5e3), at(5e3, 10e3), at(-SLED_LEN - 5e3, -SLED_LEN - 200.0),
                   1e3 * float((sn['yk'] - sn['gap'])[np.argmin(np.abs(xr))]), 1e3 * float(sn['yk'][np.argmin(np.abs(xr))])))
        tt = r['t'] - r['t_pass']
        marks_ = [x for x in (0.0, 0.5, 1.0, 2.0, 5.0, 10.0, 30.0, 60.0) if x <= tt[-1] + 1e-6]
        ii = np.clip(np.searchsorted(tt, marks_), 0, len(tt) - 1)
        log('   SIM, after the sled has left the stretch: largest gap error off the plan anywhere on the stretch (mm) at ' + ', '.join('%+g s: %.1f' % (m_, 1e3 * r['goff'][i_]) for m_, i_ in zip(marks_, ii)))
        log('        largest casing movement (m) at ' + ', '.join('%+g s: %.3f' % (m_, r['ykmax'][i_]) for m_, i_ in zip(marks_, ii)))
        log('   largest gap change %.2f mm, of which off the plan %.3f mm; casing moves up to %.2f mm at up to %.3f m/s; largest commanded support %.0f kN/m; the law adds up to %.1f kN/m'
            % (1e3 * pk['gap'], 1e3 * pk['off'], 1e3 * pk['yk'], pk['vk'], pk['ff'] / 1e3, pk['fb'] / 1e3))
        log('   cable: largest swing of strain %.2e (of 2.5e-2), largest curvature of its path %.2e /m; casing: largest curvature %.2e /m'
            % (r['strain_swing'], pk['curv'], pk['curv_k']))
        log('   energy (J): time after the pass | work of the push on the casing | bearing (law and tracks) | cable sideways | cable along | stretch | stretch that swings | casing | left through the far guide | left over')
        for a in r['account']:
            log('      t = %7.2f s (%+6.1f s)  push %+.3e  bearing %+.3e  cable sideways %.3e  along %+.3e  stretch %+.3e  swing %.3e  casing %.3e  guide %+.3e  left over %+.2e'
                % (a['t'], a['t'] - r['t_pass'], a['push'], a['bearing'], a['cable_sideways'], a['cable_along'], a['stretch'], a['stretch_swing'], a['casing'], a['guide'], a['resid']))
        log('')
    log.close()


def part_d5():
    """Part D items 4 and 5: the speeds of the waves, and what outruns what (FORMULA)."""
    log = Log('partD5_wave_speeds.txt')
    c_side = math.sqrt(T_BOOK / M_CABLE)
    c_bare = math.sqrt(E_CNT / RHO_CNT)
    c_hw = math.sqrt((EA_CABLE + T_BOOK) / M_CABLE)
    h = 7.39
    log('Part D, items 4 and 5 (FORMULA, derivations R7 and R9).')
    log('')
    log('Waves on the cable, measured along the cable:')
    log('   sideways (a bend):                 %7.0f m/s   sqrt(T / m), 683.0 GN and 103,569 kg/m' % c_side)
    log('   stretch, bare CNT:                 %7.0f m/s   sqrt(E / rho), 500 GPa and 1,700 kg/m3 (the figure of the book)' % c_bare)
    log('   stretch, cable with its hardware:  %7.0f m/s   sqrt(EA (1 + strain) / m): the plates add mass and no stiffness' % c_hw)
    log('   through the cross-section:         not given: the book has no figure for the stiffness of the cable across its fibers')
    log('')
    log('What passes over the cable, and how fast, set against these:')
    log('%-44s %10s %14s %16s %18s' % ('', 'past cable', 'against bend', 'against stretch', 'time over one'))
    log('%-44s %10s %14s %16s %18s' % ('', 'm/s', '2,568 m/s', '%.0f m/s' % c_hw, 'place of cable'))
    rows = [('a load standing on the casing, 124 m', V_REL, 124.0)]
    for a in (1e3, 2e3, 5e3, 10e3):
        rows.append(('the same load spread over %g km' % (a / 1e3), V_REL, a))
    for V in PARTS_D_SPEEDS:
        rows.append(('spacecraft on the sled at %g km/s, 124 m' % (V / 1e3), V + V_REL, 124.0))
    for V in PARTS_D_SPEEDS:
        z = max(0.075 * V, CRAFT_LEN)
        rows.append(('   its commanded zone, %.0f m' % z, V + V_REL, z))
    for name, u, a in rows:
        log('%-44s %10.0f %14s %16s %15.1f ms' % (name, u, 'faster x%.1f' % (u / c_side), ('faster x%.2f' % (u / c_hw)) if u > c_hw else ('slower x%.2f' % (u / c_hw)), 1e3 * a / u))
    log('')
    log('Across the cable (%.2f m thick if square, the working shape of the book): a push on one face reaches the other after %.2f m / c_across.' % (h, h))
    log('For the push to cross the cable once in the time it lasts (it takes several crossings before the cable moves as one piece), the speed across would have to be at least:')
    for name, u, a in rows:
        if name.startswith('   '):
            continue
        log('   %-44s %9.0f m/s  (stiffness across of %.2f GPa at 1,700 kg/m3)' % (name, h * u / a, RHO_CNT * (h * u / a) ** 2 / 1e9))
    log('')
    log('News along the casing. By bending (ASSUMED stiffness of the frame, swept): the energy of a wave of length L travels at 2 (2 pi / L) sqrt(EI / m_k).')
    log('%-14s %16s %16s %16s' % ('EI, N m2', 'L = 250 m', 'L = 2 km', 'L = 20 km'))
    for ei in (2e11, 2e12, 2e13, 2e14):
        log('%-14.0e %12.0f m/s %12.0f m/s %12.1f m/s' % (ei, *[2 * (2 * math.pi / L) * math.sqrt(ei / M_CASING) for L in (250.0, 2e3, 2e4)]))
    log('   The sled at 1 km/s outruns every bending wave longer than %.0f m (EI 2e12) or %.0f m (2e14).'
        % (4 * math.pi * math.sqrt(2e12 / M_CASING) / 1e3, 4 * math.pi * math.sqrt(2e14 / M_CASING) / 1e3))
    log('By stretch: the book does not say what the casing is made of (Chapter 4 calls it metal), and gives it an expansion joint of 12.2 m at each of the')
    log('   88,946 LIM sites, 500 m apart. A wave of stretch does not pass a joint that slides. Inside one 500 m piece it would run at about 5,000 m/s')
    log('   for steel, aluminum or titanium (ASSUMED, sqrt(E / rho) of the metal); the sled is faster than that from 5 km/s up.')
    log('By the cable: a bend in the cable travels only with the cable (at 8,847 - 2,568 = 6,279 m/s or more past the casing), and the sled runs against')
    log('   the cable. So the cable that arrives under the sled has not met the sled, and it carries no news ahead of the sled either.')
    log.close()


# =====================================================================================
# The ring with the arrangement of round 33 (Parts A.4, B, C, E, F, G)
# =====================================================================================
def held33(**kw):
    """The arrangement of round 33. The bearing's law is round 32's with the casing copying
    the cable fully for shapes of fewer than 13 waves, and its reference is the casing's own
    standing shape (the shape worked out for the known loads plus a slow trim). The lines
    act on the shapes of up to 20 waves and their reference follows the standing shape. The
    LIMs hold the casing along the ring as in round 32."""
    par = dict(law=dict(k=3e4, gam=1.5, tau=3.0, lf=2e5, n_low=13, gam_low=1.0, tau_low=0.0, h_low=True, ti=5e3, t2=600.0, ref='feed'),
               lines=dict(k=1.0, modes=20, c_ride=100.0, u_ride=7928.0, stations=48, tl=12 * 3600.0, follow=True, ride_ref=True,
                          delay=0.0, adv=7928.0),
               lim=dict(k=0.1, c=69.0, cap=1.605), feed=True, n=720, dt=0.08, nmax=40, gap_stop=1.0, rec=300.0, fast=10.0)
    for key in ('law', 'lines', 'lim'):
        if key in kw:
            v = kw.pop(key)
            par[key] = None if v is None else dict(par[key], **v)
    par.update(kw)
    return par


def ring_kw(par):
    return dict(radius=par.get('radius', R_RING), v_cable=par.get('v_cable', V_CABLE), v_casing=par.get('v_casing', V_CASING),
                mc=par.get('mc', M_CABLE), mk=par.get('mk', M_CASING), ea=par.get('ea', EA_CABLE))


def node_weights(rg, ang_deg):
    """Share of a load at an angle (degrees along the casing) on the two casing masses beside it."""
    x = ang_deg / 360.0 * rg.nk - 0.5
    j = int(math.floor(x))
    f = x - j
    w = np.zeros(rg.nk)
    w[j % rg.nk] += 1 - f
    w[(j + 1) % rg.nk] += f
    return w


class LinesHold:
    """Vertical lines with spools at stations around the ring (an outside radial force on
    the casing). The controller works on the ring's shapes of up to `modes` waves:
      pull = -k (u - ref) - c_ride (du/dt + u_ride du/ds)     for each meter of ring,
    u the casing's height above the design radius, s along the cable's travel. The
    reference is the standing shape worked out for the known loads (set_feed) plus a trim
    that moves slowly toward the shape at which the lines pull nothing: d(trim)/dt =
    g_n (u - ref) / tl with g_n = 1 + k / kappa_n limited to +-1, kappa_n the ring's own
    standing stiffness for shape n (negative for n >= 1, from round33_modes.py).
    delay: the pull acts this many seconds after it is commanded (a spool on the ground);
    the controller then shifts the measured shape along the cable's travel by adv * delay.
    meas_every, meas_res, meas_pts: the shape is measured only every so many seconds, to
    this resolution, at this many places; its rate is the difference of two measurements.
    meas_ride: the two measurements are compared in the frame that rides with the shape at
    u_ride (the part of the shape that is not the reference is turned back by the angle the
    shape has travelled before the difference is taken, and turned forward again between
    measurements). Without it a rate taken from two samples of a travelling shape is wrong."""

    def __init__(self, rg, kappa, k=1.0, modes=20, c_ride=100.0, u_ride=7928.0, stations=48, tl=12 * 3600.0, follow=True,
                 delay=0.0, adv=7928.0, fmax=None, meas_every=None, meas_res=None, meas_pts=None, c=0.0, dt=0.08, skip0=False, meas_ride=False, ride_ref=False):
        nk = rg.nk
        self.nk, self.k, self.modes, self.c_ride, self.u_ride, self.tl = nk, k, modes, c_ride, u_ride, tl
        self.c = c
        if stations:
            idx = (np.round((np.arange(stations) + 0.5) * nk / stations - 0.5).astype(int)) % nk
            self.wgt = np.zeros(nk)
            np.add.at(self.wgt, idx, CIRC / stations)
            self.idx = idx
        else:
            self.wgt = np.full(nk, rg.dlk)
            self.idx = np.arange(nk)
        self.nn = np.arange(nk // 2 + 1)
        self.sel = self.nn <= modes
        if skip0:
            self.sel[0] = False          # the lines pay out freely with the mean radius (the topping up)
        g = np.zeros(nk // 2 + 1)
        g[:modes + 1] = np.clip(1.0 + k / kappa[:modes + 1], -1.0, 1.0)
        self.gain = g if follow else 0.0 * g
        self.trim = np.zeros(nk // 2 + 1, dtype=complex)
        self.feed = np.zeros(nk // 2 + 1, dtype=complex)
        self.t_last = rg.t
        self.fmax = fmax
        self.delay = delay
        self.nd = int(round(delay / dt))
        self.buf = []
        self.meas_ride = meas_ride
        self.ride_ref = ride_ref
        self.a_m = None
        self.adot = np.zeros(nk // 2 + 1, dtype=complex)
        self.shift = np.exp(1j * self.nn * adv * (delay + (1.5 * meas_every if (meas_every and not meas_ride) else 0.0)) / rg.r0) if (delay or meas_every) else None
        self.meas_every, self.meas_res, self.meas_pts = meas_every, meas_res, meas_pts
        self.t_meas = -1e30
        self.uh_m = None
        self.vh_m = np.zeros(nk // 2 + 1, dtype=complex)
        self.r0 = rg.r0

    def set_feed(self, u_ff):
        self.feed = np.fft.rfft(u_ff)

    def measure(self, r):
        nk = self.nk
        if self.meas_every is None:
            return np.fft.rfft(r._rk - self.r0), np.fft.rfft(r._rdk)
        if r.t >= self.t_meas + self.meas_every - 1e-9:
            u = r._rk - self.r0
            if self.meas_res:
                u = np.round(u / self.meas_res) * self.meas_res
            if self.meas_pts:
                step = nk // self.meas_pts
                sub = np.fft.rfft(u[::step]) * step
                uh = np.zeros(nk // 2 + 1, dtype=complex)
                m = min(sub.size - 1, self.modes + 1)
                uh[:m] = sub[:m]
            else:
                uh = np.fft.rfft(u)
            if self.meas_ride:
                a = (uh - np.where(self.sel, self.feed + self.trim, 0.0)) * np.exp(-1j * self.nn * self.u_ride * r.t / self.r0)
                if self.a_m is not None:
                    self.adot = (a - self.a_m) / (r.t - self.t_meas)
                self.a_m = a
            elif self.uh_m is not None:
                self.vh_m = (uh - self.uh_m) / (r.t - self.t_meas)
            self.uh_m = uh
            self.t_meas = r.t
        if self.meas_ride:
            rot = np.exp(1j * self.nn * self.u_ride * r.t / self.r0)
            dev = self.a_m * rot
            return np.where(self.sel, self.feed + self.trim, 0.0) + dev, 1j * self.nn * self.u_ride / self.r0 * dev + self.adot * rot
        return self.uh_m, self.vh_m

    def __call__(self, r):
        nk = self.nk
        uh, vh = self.measure(r)
        dt = r.t - self.t_last
        self.t_last = r.t
        ref = self.feed + self.trim
        if dt > 0:
            self.trim += dt * self.gain * (uh - ref) / self.tl
        # the cable travels toward falling angle: d/ds along its travel = -(1/r) d/dtheta
        if self.ride_ref:
            # the brake rides on the departure from the reference: a shape that stands at its reference is not braked
            dref = self.gain * (uh - ref) / self.tl
            cmd = -self.k * (uh - ref) - self.c * vh - self.c_ride * (vh - dref + self.u_ride * (-(1j * self.nn) * (uh - ref) / self.r0))
        else:
            cmd = -self.k * (uh - ref) - self.c * vh - self.c_ride * (vh + self.u_ride * (-(1j * self.nn) * uh / self.r0))
        cmd = np.where(self.sel, cmd, 0.0)
        if self.shift is not None:
            cmd = cmd * self.shift
        if self.nd:
            self.buf.append(cmd)
            cmd = self.buf.pop(0) if len(self.buf) > self.nd else 0.0 * cmd
        f = np.fft.irfft(cmd, nk) * self.wgt
        if self.fmax is not None:
            f = np.clip(f, -self.fmax, self.fmax)
        r.f_lines = f
        return f, np.zeros(nk)


def lim_hold(rg, k=0.1, c=69.0, cap=1.605):
    """The LIMs hold each stretch of casing at its place along the ring (a force between the
    casing and the cable), inside their 1.6 N/m."""
    th0 = np.arctan2(rg.yk, rg.xk).copy()
    t0 = rg.t

    def limhold(r):
        ds = ((r._thk - th0 - OMEGA_E * (r.t - t0) + np.pi) % (2 * np.pi) - np.pi) * r.r0
        slide = r._tdk * r._rk - r.v_casing * r._rk / r.r0
        r.lim_ds = ds
        return np.clip(-k * ds - c * slide, -cap, cap) * r.dlk
    return limhold


def load_fraction(ld, t):
    """How much of a load is on at time t: it comes on from t_on over `ramp` seconds and,
    if t_off is given, goes off again over the same time."""
    ramp = ld.get('ramp', 0.0)

    def up(tt):
        if ramp <= 0:
            return 1.0 if tt >= 0 else 0.0
        return min(1.0, max(0.0, tt / ramp))
    f = up(t - ld.get('t_on', 0.0))
    if ld.get('t_off') is not None:
        f -= up(t - ld['t_off'])
    return f


def ring33_case(par):
    """One run of the ring with the arrangement of round 33 (or parts of it)."""
    from round32_sim import FollowRing
    from round33_modes import standing_table
    kw = ring_kw(par)
    rg = Ring(n=par.get('n', 720), kb=par.get('kb', 1e4), cb=par.get('cb', 0.0), **kw)
    dt = par['dt']
    nk = rg.nk
    lim = par.get('lim')
    S = standing_table(nk // 2, lim=dict(k=lim['k'], c=lim['c']) if lim else None,
                       radius=kw['radius'], v_cable=kw['v_cable'], v_casing=kw['v_casing'], mc=kw['mc'], mk=kw['mk'], ea=kw['ea'])
    kappa = 1.0 / S.real
    law = None
    if par.get('law'):
        law = FollowRing(rg, **par['law'])
        rg.law = law
    lines = None
    if par.get('lines'):
        lines = LinesHold(rg, kappa, dt=dt, **par['lines'])
        rg.hold = lines
    if lim:
        rg.lim = lim_hold(rg, **lim)
    top = par.get('topup')
    tstate = dict(f=0.0, L=0.0, react=0.0)
    extra_series = []
    if top:
        # the LIMs push the cable (and the casing the other way) with tstate['f'] N for each meter of casing;
        # reaction lines to the ground hold the casing in its place along the ring (an outside force)
        base_lim = rg.lim
        rg.lim = (lambda r: base_lim(r) + tstate['f'] * r.dlk) if base_lim is not None else (lambda r: np.full(r.nk, tstate['f'] * r.dlk))
        th0r = np.arctan2(rg.yk, rg.xk).copy()
        base_hold = rg.hold

        def hold_with_reaction(r, k=top.get('k_r', 1.0), c=top.get('c_r', 110.0)):
            fr = base_hold(r)[0] if base_hold is not None else np.zeros(r.nk)
            ds = ((r._thk - th0r - OMEGA_E * r.t + np.pi) % (2 * np.pi) - np.pi) * r.r0
            slide = r._tdk * r._rk - r.v_casing * r._rk / r.r0
            ft = -(k * ds + c * slide) * r.dlk
            tstate['react'] = float(-ft.mean() / r.dlk)
            return fr, ft
        rg.hold = hold_with_reaction
    loads = par.get('loads', [])
    wts = [node_weights(rg, ld['ang']) for ld in loads]
    know = par.get('know', 1.0)
    # the standing shape of the casing for each load, from the ring's standing answer (round33_modes)
    # (or, with par['influence'], from the shape this same model settled into under one load: see part_cal)
    shapes = []
    infl = None
    infl_name = par.get('influence')
    if infl_name == 'auto':
        infl_name = None
        if all(k not in par for k in ('radius', 'v_cable', 'mc', 'ea')) and os.path.exists(os.path.join(LOGS, 'influence_present_%d.npy' % nk)):
            infl_name = 'influence_present_%d.npy' % nk
    if infl_name:
        infl = np.load(os.path.join(LOGS, infl_name))
        assert infl.size == nk
    for ld, w in zip(loads, wts):
        if infl is not None:
            sh = np.zeros(nk)
            for j in np.nonzero(w)[0]:
                sh += w[j] * np.roll(infl, j) * ld['kg'] / 5.0e6
            shapes.append(sh)
            continue
        push = -ld['kg'] * rg.g_net * w / rg.dlk                 # N/m, inward
        ph = np.fft.rfft(push) * np.conj(S)
        if par.get('feed_nmax'):
            ph[par['feed_nmax'] + 1:] = 0.0
        shapes.append(np.fft.irfft(ph, nk))
    if par.get('disturb'):
        from round32_factory import disturb
        disturb(rg, 'all', par.get('amp', 1e-4), par.get('mode', 40))
    rg._acc()
    e0, l0 = rg.energy(), rg.ang_momentum()
    nmax = par.get('nmax', 40)
    ts, mk_, gp, gr, tn, en, fl, fl_rate, lm, sl, vst = [], [], [], [], [], [], [], [], [], [], []
    run_max = dict(gap=0.0, gapf=0.0, fl=0.0, lim=0.0, rate=0.0, vst=0.0)
    # the casing masses more than 2 masses away from every load: the coarse ring cannot resolve the corner at the load itself
    far = np.ones(nk, dtype=bool)
    for w_ in wts:
        for j_ in np.nonzero(w_)[0]:
            far[(j_ + np.arange(-2, 3)) % nk] = False
    gpf = []
    prev_f = [None, None]
    info = dict(t_15mm=None, t_stop=None)
    t_end, rec_dt, fast = par['t_end'], par.get('rec', 300.0), par.get('fast', 10.0)
    gap_stop = par.get('gap_stop', 1.0)
    state = dict(frac=None)

    def apply_loads(t):
        fr = tuple(load_fraction(ld, t) for ld in loads)
        if fr != state['frac']:
            m = np.zeros(nk)
            uff = np.zeros(nk)
            for f, ld, w, sh in zip(fr, loads, wts, shapes):
                m += f * ld['kg'] * w
                uff += f * know * sh
            rg.set_load(m)
            if par.get('feed', True):
                if law is not None and law.ref_mode in ('casing', 'feed'):
                    law.ff_ref = uff
                if lines is not None:
                    lines.set_feed(uff)
            rg._acc()
            state['frac'] = fr

    def fast_rec(r):
        g = float(np.abs(r.gap).max())
        run_max['gap'] = max(run_max['gap'], g)
        run_max['gapf'] = max(run_max['gapf'], float(np.abs(r.gap[far]).max()))
        if info['t_15mm'] is None and g > 0.015:
            info['t_15mm'] = r.t
        if lines is not None:
            f = r.f_lines[lines.idx]
            run_max['fl'] = max(run_max['fl'], float(np.abs(f).max()))
            if prev_f[0] is not None:
                run_max['rate'] = max(run_max['rate'], float(np.abs(f - prev_f[0]).max() / (r.t - prev_f[1])))
            prev_f[0], prev_f[1] = f.copy(), r.t
            run_max['vst'] = max(run_max['vst'], float(np.abs(r._rdk[lines.idx]).max()))
        if rg.lim is not None:
            run_max['lim'] = max(run_max['lim'], float(np.abs(r.f_lim).max() / r.dlk))

    nrec = int(round(t_end / rec_dt))
    nfast = max(1, int(round(rec_dt / fast)))
    ok = True
    for i in range(nrec):
        for j in range(nfast):
            t1 = rec_dt * i + rec_dt * (j + 1) / nfast
            apply_loads(0.5 * (rg.t + t1))
            if top:
                rbar = float(rg._rk.mean())
                # the commanded support is the casing's weight at the radius where it now stands
                rg.g_net = rg.gm / rbar**2 - (rg.v_casing / rg.r0) ** 2 * rbar
                arm = rg.dlk * float(rg._rk.sum())                       # torque on the whole ring for 1 N/m
                left = top['L_target'] - tstate['L']
                f_new = 0.0
                if rg.t >= top.get('t_on', 600.0):
                    f_new = min(top['f0'] * smoothstep((rg.t - top.get('t_on', 600.0)) / 1800.0), left / (arm * top.get('t_close', 1800.0)))
                tstate['f'] = max(f_new, 0.0)
                tstate['L'] += tstate['f'] * arm * (t1 - rg.t)
                rg._acc()
            rg.run(t1, dt)
            fast_rec(rg)
        ts.append(rg.t)
        mk_.append(rg.shape_modes('casing', nmax))
        gp.append(run_max['gap'])
        gpf.append(run_max['gapf'])
        gr.append(float(np.sqrt(np.mean(rg.gap**2))))
        fl.append(run_max['fl'])
        fl_rate.append(run_max['rate'])
        vst.append(run_max['vst'])
        lm.append(run_max['lim'])
        sl.append(float(np.abs(getattr(rg, 'lim_ds', np.zeros(1))).max()))
        tn.append(float(rg.ten.mean()))
        en.append(rg.energy() - e0 - rg.work_bearing - rg.work_outside - rg.work_mass)
        if top:
            rc = np.hypot(rg.xc, rg.yc)
            vc = np.abs(rg.xc * rg.vyc - rg.yc * rg.vxc) / rc
            extra_series.append((rg.t, float(rg._rk.mean()), float(vc.mean()), float(rg.ten.mean()), tstate['f'], tstate['react'], tstate['L'],
                                 abs(rg.ang_momentum() - l0), float(rc.mean())))
        for key in run_max:
            run_max[key] = 0.0
        if gp[-1] > gap_stop or not np.isfinite(gp[-1]) or not np.isfinite(gr[-1]):
            ok = False
            info['t_stop'] = rg.t
            break
    rk, thk = rg.polar_casing()
    final = dict(u_casing=rk - rg.r0, gap=rg.gap.copy(), fb=rg.fb / rg.dlk,
                 f_lines=(rg.f_lines[lines.idx] if lines is not None else None),
                 ref=(rg.rref - rg.r0), slide=getattr(rg, 'lim_ds', None))
    return dict(par=par, ok=ok, t=np.array(ts), casing=np.array(mk_), gap=np.array(gp), gap_far=np.array(gpf), gap_rms=np.array(gr), ten=np.array(tn),
                e_resid=np.array(en), e0=e0, l_change=rg.ang_momentum() - l0, l0=l0, tension0=rg.tension0,
                f_lines=np.array(fl), f_rate=np.array(fl_rate), v_station=np.array(vst), lim=np.array(lm), slide=np.array(sl),
                t_15mm=info['t_15mm'], t_stop=info['t_stop'], final=final, kappa=kappa[:41], topup=np.array(extra_series),
                l0_cable=rg.l0 * rg.n / (2 * math.pi))


def growth_table(res, modes, frac=0.35):
    """Growth rate (1/s) of each listed shape of the casing over the later part of a run."""
    t, a = res['t'], res['casing']
    sel = t > frac * t[-1]
    out = []
    for n in modes:
        y = a[:, n]
        okk = sel & (y > 0)
        out.append(float(np.polyfit(t[okk], np.log(y[okk]), 1)[0]) if okk.sum() > 5 else float('nan'))
    return out


def report33(log, name, r, tail_h=6.0):
    t, g = r['t'], r['gap']
    last = t > t[-1] - tail_h * 3600.0
    c = r['casing']
    log('  %s' % name)
    gf = r.get('gap_far')
    log('     ran %.2f days%s. Gap error: largest ever %.1f mm%s, largest in the last %g h %.2f mm.'
        % (t[-1] / 86400.0, '' if r['ok'] else ' (STOPPED: gap error over %.1f m)' % r['par'].get('gap_stop', 1.0), 1e3 * g.max(),
           '' if r['t_15mm'] is None else ' (first over 15 mm at %.2f h)' % (r['t_15mm'] / 3600.0), tail_h, 1e3 * g[last].max()))
    if gf is not None and r['par'].get('loads'):
        log('     more than 2 masses (124 km at 720 masses) away from every load: largest ever %.2f mm, largest in the last %g h %.3f mm.' % (1e3 * gf.max(), tail_h, 1e3 * gf[last].max()))
    log('     casing shapes at the end (m): mean radius %+.3f, off-center %.3f, oval %.3f, 3: %.3f, 4: %.3f, 6: %.3f, 12: %.3f, 24: %.4f'
        % (c[-1, 0], c[-1, 1], c[-1, 2], c[-1, 3], c[-1, 4], c[-1, 6], c[-1, 12], c[-1, 24]))
    u = r['final']['u_casing']
    log('     the casing stands between %.2f m inside and %.2f m outside the design circle; tension change %+.2f MN'
        % (-u.min(), u.max(), (r['ten'][-1] - r['tension0']) / 1e6))
    if r['f_lines'].size and r['f_lines'].max() > 0:
        log('     line stations: largest pull change ever %.3f MN, in the last %g h %.4f MN, at the end %.4f MN; fastest change %.2f kN/s; casing speed at a station up to %.2f mm/s'
            % (r['f_lines'].max() / 1e6, tail_h, r['f_lines'][last].max() / 1e6, r['f_lines'][-1] / 1e6, r['f_rate'].max() / 1e3, 1e3 * r['v_station'].max()))
    log('     LIMs: largest %.3f N/m (last %g h %.3f); casing slide: largest %.2f m' % (r['lim'].max(), tail_h, r['lim'][last].max(), r['slide'].max()))
    log('     energy left over after the work of the bearing, the lines, the LIMs and the loads: %.2e J of %.2e J; angular momentum change %.1e of the whole'
        % (r['e_resid'][-1], abs(r['e0']), r['l_change'] / abs(r['l0'])))


def part_cal(quick=False, keys=('present_720',)):
    """The standing shape of this model's ring under one 5,000 t load, taken from a settled run
    (the load on one casing mass, put on over 12 h, 2.5 days). The ring's formula gives the
    same shape for the long waves; for waves of a few masses the particle ring answers a
    little differently from the formula of the continuous ring, and the reference of the
    bearing's law has to be the shape of the model it is used in."""
    tag = '' if keys == ('present_720',) else '_' + '_'.join(k.split('_')[-1] for k in keys)
    log = Log('partCAL%s_standing_shape.txt' % tag)
    t_end = (0.5 if quick else 2.5) * 86400.0
    j0 = {720: 180, 1440: 360}
    cases = []
    for key, nn, extra in (('present_720', 720, {}), ('present_1440', 1440, dict(law=dict(lf=1e5)))):
        if key not in keys:
            continue
        ang = (j0[nn] + 0.5) * 360.0 / nn
        cases.append((key, nn, held33(n=nn, loads=[dict(ang=ang, kg=5.0e6, t_on=600.0, ramp=(2 if quick else 12) * 3600.0)], t_end=t_end,
                                      feed_nmax=60, influence=None, **extra)))
    res = pmap(ring33_case, [c[2] for c in cases])
    log('The standing shape of the model ring under one 5,000 t load (SIM), beside the formula of round33_modes.py (FORMULA).')
    from round33_modes import standing_table
    for (key, nn, p), r in zip(cases, res):
        u = np.roll(r['final']['u_casing'], -j0[nn])
        np.save(os.path.join(LOGS, 'influence_%s.npy' % key), u)
        report33(log, key, r)
        S = standing_table(12)
        c = r['casing'][-1]
        amp = [(-5.0e6 * G_NET / (math.pi * R_RING) * S[n]).real if n else (-5.0e6 * G_NET / (2 * math.pi * R_RING) * S[0]).real for n in range(9)]
        log('     shapes 0 to 8 (m), SIM:     ' + ' '.join('%8.3f' % (c[n] if n else c[0]) for n in range(9)))
        log('     shapes 0 to 8 (m), FORMULA: ' + ' '.join('%8.3f' % abs(a) if n else '%8.3f' % a for n, a in enumerate(amp)))
        log('     at the load the casing stands %.3f m outside the design circle, opposite it %.3f m inside; gap error at the end: largest %.3f mm'
            % (u[0], -u[nn // 2], 1e3 * np.abs(r['final']['gap']).max()))
        log('')
    save('partCAL%s_results.pkl' % tag, [(k, r) for (k, _, _), r in zip(cases, res)])
    log.close()


def part_r0(quick=False):
    """The growth of each shape with the arrangement of round 33, set beside the formula of
    round33_modes.py and beside round 32's held ring (3 h runs from every shape at 0.1 mm)."""
    from round33_modes import RingModes
    log = Log('partR0_growth_of_shapes.txt')
    modes = (1, 2, 3, 4, 6, 8, 10, 12, 16, 20, 24, 32, 40)
    base = dict(disturb=True, amp=1e-4, mode=40, t_end=3600.0 if quick else 10800.0, rec=60.0, fast=60.0)
    cases = [
        ('round 33 arrangement', held33(**base)),
        ('the same, step 0.04 s', held33(dt=0.04, **base)),
        ('the same, step 0.10 s', held33(dt=0.10, **base)),
        ('the same, 1,440 masses', held33(n=1440, **base)),
        ('lines 40.8 s late, shape shifted', held33(lines=dict(delay=40.8), **base)),
        ('lines 40.8 s late, not shifted', held33(lines=dict(delay=40.8, adv=0.0), **base)),
        ('lines: reference fixed', held33(lines=dict(follow=False), **base)),
    ]
    res = pmap(ring33_case, [p for _, p in cases])
    log('Growth of each shape, 1/1000 s (negative: dies). 720 masses in each body, step 0.08 s unless said, %g h.' % (base['t_end'] / 3600))
    log('%-36s' % '' + ''.join('%7d' % m for m in modes) + '   gap max mm')
    for (name, p), r in zip(cases, res):
        log('%-36s' % name + ''.join('%7.2f' % (1e3 * x) for x in growth_table(r, modes)) + '   %.3f%s' % (1e3 * r['gap'].max(), '' if r['ok'] else ' (stopped at %.0f s)' % r['t'][-1]))
    save('partR0_results.pkl', [(n, r) for (n, _), r in zip(cases, res)])
    log.close()


# =====================================================================================
# Part B: the ring topped up from the ground (the calculation)
# =====================================================================================
OMEGA_SID = 7.2921159e-5
E_CNT = 500e9
RHO_CNT = 1700.0
SIGMA_BREAK = 25e9
N_REACTION = 3558
PULL_REACTION = 245e3          # N along the ring for each reaction line (Chapter 11)
LIM_OPERATING = 71e6           # N, the LIMs' thrust in operation (Chapters 11 and 12)
LIM_PEAK = 218e6               # N, their peak thrust during the deployment (Chapter 9)


def ring_state(r, v_k, m_c, m_k, area, r_design, r0, v_c=None, L=None):
    """The ring at radius r. m_c, m_k are the masses for each meter at the design radius
    r_design (so each radian holds m r_design); r0 is the radius at which the cable is slack.
    Give the cable's speed v_c, or the angular momentum L for each radian (retrograde
    positive) and it is found. Returns the tension the cable's stretch gives, the tension
    the balance of the hoop asks for, the speeds and L."""
    mu_c, mu_k = m_c * r_design, m_k * r_design
    if v_c is None:
        v_c = (L / r + mu_k * v_k) / mu_c
    t_stretch = E_CNT * area * (r / r0 - 1.0)
    t_balance = (mu_c * v_c**2 + mu_k * v_k**2) / r - (mu_c + mu_k) * GM / r**2
    return dict(r=r, v_c=v_c, v_k=v_k, t_stretch=t_stretch, t_balance=t_balance,
                L=r * (mu_c * v_c - mu_k * v_k), v_mom=(mu_c * v_c - mu_k * v_k) / (mu_c + mu_k), v_orbit=math.sqrt(GM / r))


def solve_radius(func, lo, hi):
    from scipy.optimize import brentq
    return brentq(func, lo, hi, xtol=1e-6)


def topup_design(m_c, area, m_k=M_CASING, r_design=R_RING, strain=0.025, r_end=None):
    """The sequence of Part B for one cable: built slack on the circular orbit r0, spun up on
    its own angular momentum until the casing stands still over the ground, attached, and
    then given the rest from the ground. r_end = None ends at the design radius; otherwise
    the end radius is found where the momentum velocity equals the orbital velocity."""
    r0 = r_design / (1.0 + strain)
    mu = (m_c + m_k) * r_design
    L_free = mu * math.sqrt(GM * r0)

    def gap_attach(r):
        s = ring_state(r, OMEGA_SID * r, m_c, m_k, area, r_design, r0, L=L_free)
        return s['t_balance'] - s['t_stretch']
    r_a = solve_radius(gap_attach, r0 + 1.0, r_design * 1.2)
    att = ring_state(r_a, OMEGA_SID * r_a, m_c, m_k, area, r_design, r0, L=L_free)

    def end_state(r):
        # the cable's speed that the hoop's balance asks for at radius r with the tension of the stretch
        t = E_CNT * area * (r / r0 - 1.0)
        mu_c, mu_k = m_c * r_design, m_k * r_design
        v_k = OMEGA_SID * r
        v_c = math.sqrt((t * r + (mu_c + mu_k) * GM / r - mu_k * v_k**2) / mu_c)
        return ring_state(r, v_k, m_c, m_k, area, r_design, r0, v_c=v_c)
    if r_end is None:
        r_e = r_design
    elif r_end == 'edge':
        r_e = solve_radius(lambda r: end_state(r)['v_mom'] - end_state(r)['v_orbit'], r_a, r_design * 1.3)
    else:
        r_e = r_end
    end = end_state(r_e)
    return dict(r0=r0, attach=att, end=end, dL=end['L'] - L_free, L_free=L_free, end_state=end_state, m_c=m_c, m_k=m_k, area=area)


def part_b1():
    """Part B items 1 to 3: the end states from ring_altitude.py called with arguments, and the
    sequence built slack -> spun up -> attached -> topped up, as a calculation."""
    sys.path.insert(0, ROOT)
    import ring_altitude as ra
    log = Log('partB1_topped_up_ring_calculation.txt')
    log('Part B, items 1 to 3 (FORMULA: the balance of the hoop, the stretch of the cable, angular momentum; derivations file, section R2).')
    log('ring_altitude.py is called with arguments; no default is changed.')
    log('')
    v_orb = ra.V_ORBIT
    rows = []
    present = ra.design(quadratic='rising')
    rows.append(('present design (rising quadratic)', present['m_struct'], present['m_cable'], present['v_cable'], present['tension'], present['v_mom']))
    octo = ra.design(quadratic='fixed')
    rows.append(('momentum velocity = orbital (October 2026)', octo['m_struct'], octo['m_cable'], octo['v_cable'], octo['tension'], octo['v_mom']))
    for pct in (1.0, 2.0):
        vm = v_orb * (1 + pct / 100.0)
        dv = vm + ra.V_GROUND_SYNC
        ms = ra.cable_mass_structural(delta_v=dv, v_mom=vm)
        mc = ms + ra.M_HARDWARE_M
        vc = ra.cable_velocity(mc, delta_v=dv, v_mom=vm)
        rows.append(('momentum velocity %g%% above orbital' % pct, ms, mc, vc, ra.SIGMA_CABLE * ms / ra.RHO_CNT, vm))
    log('Item 1. The ring that stands at 700 km and 12.5 GPa (orbital velocity there %.1f m/s):' % v_orb)
    log('%-44s %10s %10s %9s %9s %9s %8s %9s %7s %9s %12s' % ('', 'cable str.', 'with hw', 'speed', 'past csg', 'tension', 'area', 'ring', 'ratio', 'v_mom', 'T - mu v^2'))
    log('%-44s %10s %10s %9s %9s %9s %8s %9s %7s %9s %12s' % ('', 'kg/m', 'kg/m', 'm/s', 'm/s', 'GN', 'm2', 'Mt', '', 'm/s', 'GN'))
    designs = []
    for name, ms, mc, vc, ten, vm in rows:
        vrel = vc + ra.V_GROUND_SYNC
        mu = mc * M_CASING / (mc + M_CASING)
        log('%-44s %10.0f %10.0f %9.1f %9.1f %9.1f %8.2f %9.0f %7.2f %9.1f %+12.1f'
            % (name, ms, mc, vc, vrel, ten / 1e9, ms / ra.RHO_CNT, (mc + M_CASING) * ra.L_RING / 1e9, mc / M_CASING, vm, (ten - mu * vrel**2) / 1e9))
        designs.append(dict(name=name, m_c=mc, area=ms / ra.RHO_CNT, v_c=vc, tension=ten, v_mom=vm))
    log('')
    log('Item 2. The sequence for each of these cables: built slack on the circular orbit at 527.4 km (radius 6,905.5 km), spun up on its own')
    log('angular momentum until the casing stands still over the ground, attached, then topped up by the LIMs with the lines holding the casing.')
    one_way = N_REACTION / 2 * PULL_REACTION
    out = []
    for dsg in designs:
        td = topup_design(dsg['m_c'], dsg['area'])
        a, e = td['attach'], td['end']
        log('')
        log('  %s' % dsg['name'])
        log('    at attaching: altitude %.1f km, cable %.1f m/s in space (%.1f past the casing), casing %.1f m/s with the ground,'
            % ((a['r'] - ra.R_EARTH_EQ) / 1e3, a['v_c'], a['v_c'] + a['v_k'], a['v_k']))
        log('       tension %.1f GN, stress %.2f GPa (strain %.3f%%), momentum velocity %.1f m/s against orbital %.1f m/s there'
            % (a['t_stretch'] / 1e9, a['t_stretch'] / dsg['area'] / 1e9, 100 * (a['r'] / td['r0'] - 1), a['v_mom'], a['v_orbit']))
        log('    at the end: altitude %.1f km, cable %.1f m/s (ring_altitude.py: %.1f), tension %.1f GN, stress %.2f GPa, momentum velocity %.1f against orbital %.1f m/s'
            % ((e['r'] - ra.R_EARTH_EQ) / 1e3, e['v_c'], dsg['v_c'], e['t_stretch'] / 1e9, e['t_stretch'] / dsg['area'] / 1e9, e['v_mom'], e['v_orbit']))
        dl = td['dL'] * 2 * math.pi                   # kg m2/s for the whole ring
        imp = dl / R_RING                             # N s at the ring's radius
        log('    from the ground: angular momentum %.3e kg m2/s (%.2f%% of the ring\'s), which is %.3e N s at the ring; the ring rises %.1f km while the lines pay out'
            % (dl, 100 * td['dL'] / td['L_free'], imp, (e['r'] - a['r']) / 1e3))
        for label, days in (('30 days', 30.0), ('6 months', 182.6), ('a year', 365.25)):
            f = imp / (days * 86400.0)
            log('       done in %-9s: %7.1f MN along the ring (%.2f N for each meter), %5.1f%% of what the %d reaction lines leaning one way are built for (%.0f MN), %5.1f kN a line;'
                % (label, f / 1e6, f / ra.L_RING, 100 * f / one_way, N_REACTION // 2, one_way / 1e6, f / (N_REACTION / 2) / 1e3)
                + ' LIM thrust: %.0f%% of the 71 MN of operation, %.0f%% of the 218 MN deployment peak' % (100 * f / LIM_OPERATING, 100 * f / LIM_PEAK))
        log('       the shortest time at the LIMs\' 71 MN: %.0f days; at 218 MN: %.0f days; at the lines\' %.0f MN: %.0f days'
            % (imp / LIM_OPERATING / 86400, imp / LIM_PEAK / 86400, one_way / 1e6, imp / one_way / 86400))
        out.append((dsg, {k: v for k, v in td.items() if k != 'end_state'}))
    log('')
    log('Item 3. The present cable (103,569 kg/m, 54.64 m2) topped up without re-sizing. Tension and radius are tied by the stretch, so more')
    log('angular momentum raises the ring. The end is where the momentum velocity equals the orbital velocity at the new radius, and 1% and 2% above.')
    pres = designs[0]
    td0 = topup_design(pres['m_c'], pres['area'])
    for label, target in (('to the edge', 0.0), ('1% above', 0.01), ('2% above', 0.02)):
        es = td0['end_state']
        r_e = solve_radius(lambda r: es(r)['v_mom'] - (1 + target) * es(r)['v_orbit'], R_RING, R_RING * 1.3)
        e = es(r_e)
        sig = e['t_stretch'] / pres['area']
        dl = (e['L'] - td0['L_free']) * 2 * math.pi
        log('  %-12s altitude %.1f km (rise %.1f km above 700), cable %.1f m/s, tension %.1f GN, stress %.2f GPa, factor of safety %.2f, strain %.2f%%; from the ground %.3e N s at the ring (%.0f days at 71 MN)'
            % (label, (r_e - ra.R_EARTH_EQ) / 1e3, (r_e - R_RING) / 1e3, e['v_c'], e['t_stretch'] / 1e9, sig / 1e9, SIGMA_BREAK / sig,
               100 * (r_e / td0['r0'] - 1), dl / r_e, dl / r_e / LIM_OPERATING / 86400))
        out.append((dict(name='present cable ' + label, m_c=pres['m_c'] * R_RING / r_e, area=pres['area'], v_c=e['v_c'], tension=e['t_stretch'], r=r_e), None))
    save('partB1_designs.pkl', out)
    log.close()


# the rings of Part B, item 1 (ring_altitude.py called with arguments, see partB1 log)
RINGS = {
    'present': dict(),
    'october': dict(mc=125691.0, v_cable=8270.0, ea=E_CNT * 67.65),
    'plus1': dict(mc=151259.0, v_cable=8221.6, ea=E_CNT * 82.69),
    'plus2': dict(mc=188647.0, v_cable=8174.1, ea=E_CNT * 104.68),
}
RING_NAMES = {'present': 'present ring (683 GN)', 'october': 'topped up to the edge (846 GN)', 'plus1': '1% above the edge (1,034 GN)', 'plus2': '2% above the edge (1,308 GN)'}


def ring_tension(ring):
    from round33_modes import RingModes
    return RingModes(**ring).T0


def box_case33(par):
    """Round 32's rider in a straight box with no ends, for any cable: a spring bearing or
    the following law, started from a random shape of 1 micrometer."""
    from round32_sim import FollowStretch
    from round32_factory import pair_roots, growth_rate
    ring = par.get('ring', {})
    mc, ea = ring.get('mc', M_CABLE), ring.get('ea', EA_CABLE)
    v = ring.get('v_cable', V_CABLE) + V_CASING
    ten = par['tension']
    box, d, t_max = par['box'], par['d'], par['t_max']
    kb = par.get('kb', 1e6)
    law = None
    if par.get('law'):
        law = FollowStretch(mc=mc, v=v, **par['law'])
    st = Stretch(span=box, guide=0.0, d=d, v=v, tension=ten, mc=mc, ea=ea, casing=True, dk=d, kb=kb, law=law)
    rng = np.random.default_rng(12345)
    nh = np.fft.rfft(rng.standard_normal(st.nk))
    m = np.arange(nh.size)
    nh[m > st.nk // 8] = 0.0
    nh[0] = 0.0
    noise = np.fft.irfft(nh, st.nk)
    noise *= 1e-6 / np.abs(noise).max()
    st.yk += noise
    st.y += np.interp(st.x % st.ltot, st.xk, noise, period=st.ltot)
    st._acc()
    c_ax = math.sqrt(ea / mc)
    if law is None:
        wb = math.sqrt(kb * (1 / M_CASING + 1 / mc))
        dt = min(0.5 * st.d / c_ax, 0.15 / wb)
    else:
        lw = par['law']
        dt = min(0.5 * st.d / c_ax, 0.15 / math.sqrt(lw['k'] * lw.get('gam', 1.0) / M_CASING), 0.5 * M_CASING / (lw['k'] * max(lw.get('tau', 0.0), 1e-9)))
    tt, amp = [], []
    blown = False
    for i in range(200):
        st.run(t_max * (i + 1) / 200, dt)
        tt.append(st.t)
        amp.append(float(np.sqrt(np.mean(st.yk**2))))
        if amp[-1] > 1e-2 or not np.isfinite(amp[-1]):
            blown = True
            break
    tt, amp = np.array(tt), np.array(amp)
    rate = growth_rate(tt, amp, max(20 * amp[0], 2e-5), 5e-3) if blown else float('nan')
    best, lam_best = 0.0, float('nan')
    if law is None:
        for mm in range(1, st.nk // 8 + 1):
            k = 2 * math.pi * mm / st.ltot
            g = pair_roots(k, kb, ten, v, mc=mc).imag.max()
            if g > best:
                best, lam_best = g, st.ltot / mm
    return dict(par=par, blown=blown, rate=rate, f_rate=best, f_lam=lam_best, amp0=float(amp[0]), amp_end=float(amp[-1]), amp_max=float(amp.max()), t_end=float(tt[-1]), dt=dt)


def part_b4a(quick=False):
    """Part B item 4, the rider: round 32's box on the topped-up rings."""
    log = Log('partB4a_rider_on_topped_up_ring.txt')
    jobs, names = [], []
    for rn in ('october', 'plus1', 'plus2'):
        ring = RINGS[rn]
        ten = ring_tension(ring)
        for kb in (1e4, 1e5, 1e6, 1e7):
            long_box = kb < 1e6
            jobs.append(dict(ring=ring, tension=ten, kb=kb, box=400e3 if long_box else 60e3, d=100.0 if long_box else 15.0,
                             t_max=(20.0 if quick else 120.0) if long_box else (10.0 if quick else 40.0)))
            names.append((rn, 'spring %.0e N/m2' % kb))
    for rn in ('present', 'october', 'plus1', 'plus2'):
        ring = RINGS[rn]
        ten = ring_tension(ring)
        for gam in ((1.0, 1.5) if rn == 'present' else (1.0,)):
            jobs.append(dict(ring=ring, tension=ten, law=dict(k=1e7, gam=gam, tau=1.0, lf=5e3), box=120e3, d=30.0, t_max=10.0 if quick else 60.0))
            names.append((rn, 'following law, casing copies %s' % ('fully' if gam == 1.0 else '2/3')))
    res = pmap(box_case33, jobs)
    log('Part B, item 4: the rider of round 32 (a casing riding on the running cable in a straight box with no ends, started from a')
    log('random shape of 1 micrometer) on the topped-up rings (SIM, with FORMULA D4 beside it).')
    log('')
    log('%-32s %-38s %-22s %12s %12s %14s' % ('ring', 'bearing', 'result', 'growth 1/s', 'formula 1/s', 'wavelength km'))
    for (rn, bn), r in zip(names, res):
        if r['blown']:
            what = 'grows'
        else:
            what = 'keeps its shape (x%.1f)' % (r['amp_max'] / r['amp0'])
        log('%-32s %-38s %-22s %12s %12s %14s' % (RING_NAMES[rn], bn, what, '%.4f' % r['rate'] if r['blown'] else '-',
                                                   '%.4f' % r['f_rate'] if r['f_rate'] > 0 else ('0' if r['par'].get('law') is None else ''),
                                                   '%.2f' % (r['f_lam'] / 1e3) if r['f_rate'] > 0 else ''))
    save('partB4a_results.pkl', list(zip(names, res)))
    log.close()


def part_b4b(quick=False):
    """Part B item 4 on the ring: which shapes still grow on the topped-up rings, tool by tool
    (formula and particle runs), and round 32's spring bearing on a ring above the edge."""
    from round33_modes import RingModes
    log = Log('partB4b_topped_up_ring_shapes.txt')
    modes = (1, 2, 3, 4, 6, 8, 10, 12, 16, 20, 24, 32, 40)
    lim = dict(k=0.1, c=69.0)
    lines_m = dict(k=1.0, modes=20, c_ride=100.0)
    log('Part B, item 4: the growth of each shape on the topped-up rings, 1/1000 s (negative: dies).')
    log('First the formula of round33_modes.py (FORMULA), then the particle runs for the rows marked SIM.')
    log('')
    for rn in ('present', 'october', 'plus1', 'plus2'):
        ring = RINGS[rn]
        log('%s' % RING_NAMES[rn])
        log('%-52s' % '   FORMULA' + ''.join('%8d' % m for m in modes))
        rows = [
            ('spring bearing 1e4 alone', dict(bearing=dict(kind='spring', kb=1e4))),
            ('casing copies the smoothed cable fully, alone', dict(bearing=dict(kind='follow', k=3e4, gam=1.0, tau=3.0, lf=2e5))),
            ('the same + LIM hold', dict(bearing=dict(kind='follow', k=3e4, gam=1.0, tau=3.0, lf=2e5), lim=lim)),
            ('the same + LIM hold + lines', dict(bearing=dict(kind='follow', k=3e4, gam=1.0, tau=3.0, lf=2e5), lim=lim, lines=lines_m)),
        ]
        for name, kw in rows:
            rm = RingModes(**ring, **kw)
            vals = []
            for m in modes:
                ev = rm.rates(m)
                ev = ev[np.abs(ev) > 1e-10]
                vals.append(1e3 * ev.real.max())
            log('   %-49s' % name + ''.join('%8.3f' % x for x in vals))
        # the highest shape that still grows with the casing copying fully and no lines
        rm = RingModes(**ring, bearing=dict(kind='follow', k=1e7, gam=1.0, tau=1.0, lf=5e3), lim=lim)
        top = 0
        for n in range(1, 200):
            ev = rm.rates(n)
            if ev.real.max() > 1e-6:
                top = n
        log('   with a real bearing (1e7 N/m2, smoothing 5 km, casing copies fully) and the LIM hold, no lines: shapes 1 to %d grow' % top)
        log('')
    base = dict(disturb=True, amp=1e-4, mode=40, t_end=3600.0 if quick else 10800.0, rec=60.0, fast=60.0)
    full = dict(k=3e4, gam=1.0, tau=3.0, lf=2e5, n_low=0)
    cases = []
    for rn in ('october', 'plus1'):
        cases.append((rn, 'casing copies fully + LIM hold (no lines)', held33(law=full, lines=None, **RINGS[rn], **base)))
        cases.append((rn, 'casing copies fully + LIM hold + lines', held33(law=full, **RINGS[rn], **base)))
    # round 32's spring bearing on a ring above the edge: soft springs, so that the band of
    # wavelengths that grows is long enough for the ring's masses to hold (1,440 masses)
    for kb in (30.0, 100.0):
        cases.append(('plus1', 'spring bearing %g N/m2 + LIM hold + lines' % kb,
                      dict(held33(law=None, n=1440, nmax=300, kb=kb, **RINGS['plus1']), disturb=True, amp=1e-4, mode=300,
                           t_end=3600.0 if quick else 7200.0, rec=60.0, fast=60.0, dt=0.1)))
    res = pmap(ring33_case, [c[2] for c in cases])
    log('SIM: particle runs, every shape started at 0.1 mm, 3 h (spring bearing: 2 h, 1,440 masses, shapes to 300 waves).')
    log('%-34s %-44s' % ('ring', 'tools') + ''.join('%8d' % m for m in modes) + '   gap max mm')
    for (rn, name, p), r in zip(cases, res):
        if p.get('law') is None:
            continue
        log('%-34s %-44s' % (RING_NAMES[rn], name) + ''.join('%8.2f' % (1e3 * x) for x in growth_table(r, modes))
            + '   %.3f%s' % (1e3 * r['gap'].max(), '' if r['ok'] else ' (stopped at %.0f s)' % r['t'][-1]))
    log('')
    log('Spring bearing on the ring 1% above the edge (the long shapes held by the lines): fastest-growing shapes, SIM against FORMULA.')
    for (rn, name, p), r in zip(cases, res):
        if p.get('law') is not None:
            continue
        t, a = r['t'], r['casing']
        sel = (t > 0.3 * t[-1])
        rates = np.array([np.polyfit(t[sel], np.log(np.maximum(a[sel, n], 1e-30)), 1)[0] for n in range(1, a.shape[1])])
        top = np.argsort(-rates)[:5] + 1
        rm = RingModes(**RINGS[rn], bearing=dict(kind='spring', kb=p['kb']), lim=dict(k=0.1, c=69.0), lines=dict(k=1.0, modes=20, c_ride=100.0))
        log('   %s: ran %.0f s%s, gap error at the end %.1f mm' % (name, t[-1], '' if r['ok'] else ' (stopped: gap over 1 m)', 1e3 * r['gap'][-1]))
        for n in top:
            ev = rm.rates(int(n))
            log('      shape %3d (%.0f km): SIM %.3f /1000 s, FORMULA %.3f /1000 s' % (n, CIRC / n / 1e3, 1e3 * rates[n - 1], 1e3 * ev.real.max()))
    save('partB4b_results.pkl', [(a, b, r) for (a, b, _), r in zip(cases, res)])
    log.close()


def part_b2s(quick=False):
    """Part B item 2, simulated: the ring at the moment of attaching, then the LIMs push the
    cable while reaction lines hold the casing, until the angular momentum of the
    calculation has come in. The months are shortened to days."""
    sys.path.insert(0, ROOT)
    import ring_altitude as ra
    log = Log('partB2s_topping_up_simulated.txt')
    days_push = 0.5 if quick else 2.0
    cases = []
    octo = ra.design(quadratic='fixed')
    pres = ra.design(quadratic='rising')
    for name, dsg, r_end in (('October cable (125,691 kg/m), attached at 666.7 km, topped up to 700 km', octo, None),
                             ('present cable (103,569 kg/m), attached at 700 km, topped up to the edge', pres, 'edge')):
        td = topup_design(dsg['m_cable'], dsg['area'], r_end=r_end)
        a, e = td['attach'], td['end']
        ring = dict(radius=a['r'], v_cable=a['v_c'], v_casing=a['v_k'], mc=dsg['m_cable'] * R_RING / a['r'], mk=M_CASING * R_RING / a['r'],
                    ea=E_CNT * dsg['area'])
        L_target = td['dL'] * 2 * math.pi
        f0 = L_target / (a['r'] * 2 * math.pi * a['r'] * days_push * 86400.0)      # N/m that brings it in over days_push
        par = held33(lines=dict(skip0=True), t_end=(days_push * 1.35 + 0.5) * 86400.0, rec=600.0, fast=20.0,
                     topup=dict(L_target=L_target, f0=f0), **ring)
        cases.append((name, par, td))
    res = pmap(ring33_case, [c[1] for c in cases])
    log('Part B, item 2, simulated (SIM beside FORMULA R2). The ring starts as the calculation says it stands at the moment of attaching.')
    log('The LIMs then push the cable with an even force around the ring, reaction lines hold the casing over the ground (ASSUMED: 1 N/m for each')
    log('meter of ring and each meter of slide), the vertical lines pay out with the mean radius and hold the shapes, the law of the bearing is that of')
    log('round 33. The push lasts about %.1f days here in place of months; 720 masses, step 0.08 s.' % days_push)
    log('')
    for (name, par, td), r in zip(cases, res):
        a, e = td['attach'], td['end']
        tu = r['topup']
        log('  %s' % name)
        log('     start: the balance of the model asks for %.2f GN (calculation %.2f GN); the cable is slack at radius %.2f km (calculation %.2f km)'
            % (r['tension0'] / 1e9, a['t_stretch'] / 1e9, r['l0_cable'] / 1e3, td['r0'] / 1e3))
        log('     push: up to %.1f N/m for %.2f days; angular momentum brought in %.4e kg m2/s by the push, %.4e by the count of the ring itself (calculation %.4e)'
            % (tu[:, 4].max(), (tu[:, 4] > 0.01 * tu[:, 4].max()).sum() * 600.0 / 86400.0, tu[-1, 6], tu[-1, 7], td['dL'] * 2 * math.pi))
        log('     reaction lines: largest pull along the ring %.1f N/m (the push is %.1f N/m)' % (np.abs(tu[:, 5]).max(), tu[:, 4].max()))
        last = slice(-36, None)
        log('     end (mean of the last 6 h): casing radius %.3f km above the start (calculation %.3f km), altitude %.2f km (calculation %.2f);'
            % ((tu[last, 1].mean() - a['r']) / 1e3, (e['r'] - a['r']) / 1e3, (tu[last, 1].mean() - 6378137.0) / 1e3, (e['r'] - 6378137.0) / 1e3))
        log('         cable speed %.2f m/s (calculation %.2f); tension %.2f GN (calculation %.2f)'
            % (tu[last, 2].mean(), e['v_c'], tu[last, 3].mean() / 1e9, e['t_stretch'] / 1e9))
        report33(log, 'the shape and the gap during the rise', r)
        log('')
    save('partB2s_results.pkl', [(n, r) for (n, _, _), r in zip(cases, res)])
    log.close()


def day_load(ang, kg=5.0e6, t_on=3600.0, ramp=86400.0, t_off=None):
    return dict(ang=ang, kg=kg, t_on=t_on, ramp=ramp, t_off=t_off)


def run_cases(log, cases, pkl, tail_h=6.0):
    t0 = time.time()
    res = pmap(ring33_case, [p for _, p in cases])
    log('(%.0f min of computing)' % ((time.time() - t0) / 60))
    log('')
    for (name, _), r in zip(cases, res):
        report33(log, name, r, tail_h)
        log('')
    save(pkl, [(n, r) for (n, _), r in zip(cases, res)])
    return res


def part_c1(quick=False):
    """Parts A.4 and C.1: the ring with the references following the standing shape. One
    spacecraft, six, and the quiet ring; with and without the shape worked out ahead."""
    log = Log('partC1_lines_reference_follows.txt')
    days = 0.5 if quick else 2.0
    ramp = 3 * 3600.0 if quick else 43200.0
    six = [day_load(30.0 + 60.0 * i, ramp=ramp) for i in range(6)]
    one = [day_load(90.0, ramp=ramp)]
    kw = dict(t_end=days * 86400.0)
    cases = [
        ('one spacecraft, references carry the worked-out standing shape', held33(loads=one, **kw)),
        ('six spacecraft at even places, the same', held33(loads=six, **kw)),
        ('one spacecraft, references only follow (nothing worked out ahead)', held33(loads=one, feed=False, **kw)),
        ('one spacecraft, round 32\'s fixed line reference (lines hold the old circle)', held33(loads=one, feed=False, lines=dict(follow=False), **kw)),
        ('the quiet ring, every shape started at 10 mm', held33(disturb=True, amp=1e-2, mode=40, **kw)),
        ('one spacecraft, the load known 5% too small', held33(loads=one, know=0.95, **kw)),
        ('one spacecraft, lines 40.8 s late (spools on the ground), shape shifted', held33(loads=one, lines=dict(delay=40.8), **kw)),
        ('one spacecraft, the brake rides on the whole shape and not on its departure from the reference', held33(loads=one, lines=dict(ride_ref=False), **kw)),
        ('six spacecraft, lines 40.8 s late, shape shifted', held33(loads=six, lines=dict(delay=40.8), **kw)),
    ]
    log('Parts A.4 and C.1: the ring with the arrangement of round 33 (SIM). 720 masses in each body, step 0.08 s, %.1f days;' % days)
    log('each load is put on evenly over %.0f h starting at 1 h. Line stations: 48, each standing for 927 km of ring.' % (ramp / 3600))
    run_cases(log, cases, 'partC1_results.pkl')
    log.close()


def part_c3(quick=False):
    """Parts C.2 to C.4: the delay of the lines, the number of stations, and what the brake
    that rides with the shape needs to have measured."""
    log = Log('partC3_lines_delay_stations_measurement.txt')
    modes = (1, 2, 3, 4, 6, 8, 10, 12, 16, 20, 24, 32, 40)
    base = dict(disturb=True, amp=1e-4, mode=40, t_end=3600.0 if quick else 10800.0, rec=60.0, fast=60.0)
    d = 40.8
    cases = [
        ('no delay, 48 stations', held33(**base)),
        ('40.8 s late, shape shifted, 48 stations', held33(lines=dict(delay=d), **base)),
        ('40.8 s late, not shifted', held33(lines=dict(delay=d, adv=0.0), **base)),
        ('81.6 s late, shape shifted', held33(lines=dict(delay=2 * d), **base)),
        ('40.8 s late, shifted, 24 stations', held33(lines=dict(delay=d, stations=24), **base)),
        ('40.8 s late, shifted, 30 stations', held33(lines=dict(delay=d, stations=30), **base)),
        ('40.8 s late, shifted, 36 stations', held33(lines=dict(delay=d, stations=36), **base)),
        ('40.8 s late, shifted, 90 stations', held33(lines=dict(delay=d, stations=90), **base)),
        ('measured every 10 s to 1 mm at 48 places', held33(lines=dict(delay=d, meas_every=10.0, meas_res=1e-3, meas_pts=48), **base)),
        ('measured every 30 s to 1 mm at 48 places', held33(lines=dict(delay=d, meas_every=30.0, meas_res=1e-3, meas_pts=48), **base)),
        ('measured every 60 s to 1 mm at 48 places', held33(lines=dict(delay=d, meas_every=60.0, meas_res=1e-3, meas_pts=48), **base)),
        ('measured every 120 s to 1 mm at 48 places', held33(lines=dict(delay=d, meas_every=120.0, meas_res=1e-3, meas_pts=48), **base)),
        ('measured every 30 s to 10 mm at 48 places', held33(lines=dict(delay=d, meas_every=30.0, meas_res=1e-2, meas_pts=48), **dict(base, amp=1e-2))),
        ('measured every 30 s to 1 mm at 45 places', held33(lines=dict(delay=d, meas_every=30.0, meas_res=1e-3, meas_pts=45), **base)),
        ('measured every 30 s to 1 mm at 36 places', held33(lines=dict(delay=d, meas_every=30.0, meas_res=1e-3, meas_pts=36), **base)),
        ('measured every 30 s to 1 mm at 90 places', held33(lines=dict(delay=d, meas_every=30.0, meas_res=1e-3, meas_pts=90), **base)),
    ]
    if quick:
        cases = cases[:4]
    res = pmap(ring33_case, [p for _, p in cases])
    log('Parts C.2 to C.4 (SIM): growth of each shape, 1/1000 s (negative: dies), with the lines\' pull acting late, with fewer or more stations,')
    log('and with the shape measured only now and then. Every shape started at 0.1 mm (10 mm in the run measured to 10 mm), %g h.' % (base['t_end'] / 3600))
    log('%-44s' % '' + ''.join('%7d' % m for m in modes) + '   gap max mm   largest station pull kN')
    for (name, p), r in zip(cases, res):
        log('%-44s' % name + ''.join('%7.2f' % (1e3 * x) for x in growth_table(r, modes))
            + '   %9.3f %s   %10.2f' % (1e3 * r['gap'].max(), '' if r['ok'] else '(stopped at %.0f s)' % r['t'][-1], r['f_lines'].max() / 1e3))
    save('partC3_results.pkl', [(n, r) for (n, _), r in zip(cases, res)])
    log.close()


def part_b4c(quick=False):
    """Part B item 4: the held ring with loads on the topped-up rings, the casing copying the cable fully."""
    log = Log('partB4c_loaded_topped_up_ring.txt')
    days = 0.5 if quick else 2.0
    ramp = 3 * 3600.0 if quick else 43200.0
    one = [day_load(90.0, ramp=ramp)]
    six = [day_load(30.0 + 60.0 * i, ramp=ramp) for i in range(6)]
    kw = dict(t_end=days * 86400.0)
    full = dict(gam=1.0)
    cases = [
        ('1% above the edge, one spacecraft, casing copies fully', held33(loads=one, law=full, **RINGS['plus1'], **kw)),
        ('1% above the edge, six spacecraft, casing copies fully', held33(loads=six, law=full, **RINGS['plus1'], **kw)),
        ('topped up to the edge, one spacecraft, casing copies fully', held33(loads=one, law=full, **RINGS['october'], **kw)),
        ('1% above the edge, one spacecraft, casing copies fully, nothing worked out ahead', held33(loads=one, law=full, feed=False, **RINGS['plus1'], **kw)),
    ]
    log('Part B, item 4 (SIM): loads on the topped-up rings with the arrangement of round 33, but the casing asked to copy the smoothed cable')
    log('fully at every wavelength (no two-thirds rule). 720 masses, step 0.08 s, %.1f days, loads put on over %.0f h.' % (days, ramp / 3600))
    run_cases(log, cases, 'partB4c_results.pkl')
    log.close()


def part_c4(quick=False):
    """Part C item 4 again, with the measurements compared in the frame that rides with the shape."""
    log = Log('partC4_measurement_riding_frame.txt')
    modes = (1, 2, 3, 4, 6, 8, 10, 12, 16, 20, 24, 32, 40)
    base = dict(disturb=True, amp=1e-4, mode=40, t_end=3600.0 if quick else 10800.0, rec=60.0, fast=60.0)
    d = 40.8

    def ms(every, res, pts, delay=d):
        return dict(delay=delay, meas_every=every, meas_res=res, meas_pts=pts, meas_ride=True)
    one = [day_load(90.0, ramp=3600.0)]
    cases = [
        ('every 10 s to 1 mm at 90 places', held33(lines=ms(10.0, 1e-3, 90), **base)),
        ('every 30 s to 1 mm at 90 places', held33(lines=ms(30.0, 1e-3, 90), **base)),
        ('every 60 s to 1 mm at 90 places', held33(lines=ms(60.0, 1e-3, 90), **base)),
        ('every 120 s to 1 mm at 90 places', held33(lines=ms(120.0, 1e-3, 90), **base)),
        ('every 300 s to 1 mm at 90 places', held33(lines=ms(300.0, 1e-3, 90), **base)),
        ('every 30 s to 1 mm at 48 places (the stations)', held33(lines=ms(30.0, 1e-3, 48), **base)),
        ('every 30 s to 1 mm at 60 places', held33(lines=ms(30.0, 1e-3, 60), **base)),
        ('every 30 s to 1 mm at 180 places', held33(lines=ms(30.0, 1e-3, 180), **base)),
        ('every 30 s to 10 mm at 90 places', held33(lines=ms(30.0, 1e-2, 90), **base)),
        ('every 30 s to 10 mm at 90 places, shapes start at 10 mm', held33(lines=ms(30.0, 1e-2, 90), **dict(base, amp=1e-2))),
        ('every 30 s to 1 mm at 90 places, lines not late', held33(lines=ms(30.0, 1e-3, 90, delay=0.0), **base)),
        ('every 60 s to 1 mm at 90 places, one spacecraft put on over 1 h', held33(lines=ms(60.0, 1e-3, 90), loads=one, t_end=base['t_end'], rec=60.0, fast=60.0)),
        ('every 120 s to 10 mm at 90 places, one spacecraft put on over 1 h', held33(lines=ms(120.0, 1e-2, 90), loads=one, t_end=base['t_end'], rec=60.0, fast=60.0)),
    ]
    if quick:
        cases = cases[:4]
    res = pmap(ring33_case, [p for _, p in cases])
    log('Part C.4 (SIM): the shape for the lines measured only now and then, to a coarse resolution, at a limited number of places,')
    log('with two measurements compared in the frame that rides with the shape at 7,928 m/s. Lines 40.8 s late (shape shifted) unless said.')
    log('Growth of each shape, 1/1000 s (negative: dies). Every shape started at 0.1 mm unless said, %g h.' % (base['t_end'] / 3600))
    log('%-66s' % '' + ''.join('%7d' % m for m in modes) + '   gap max mm   largest station pull kN')
    for (name, p), r in zip(cases, res):
        log('%-66s' % name + ''.join('%7.2f' % (1e3 * x) for x in growth_table(r, modes))
            + '   %9.3f %s   %10.2f' % (1e3 * r['gap'].max(), '' if r['ok'] else '(stopped at %.0f s)' % r['t'][-1], r['f_lines'].max() / 1e3))
    save('partC4_results.pkl', [(n, r) for (n, _), r in zip(cases, res)])
    log.close()


def part_e(quick=False):
    """Part E items 1 and 2: a spacecraft put on and taken off at different speeds."""
    log = Log('partE_load_on_and_off.txt')
    cases = []
    hold = 2 * 3600.0 if quick else 6 * 3600.0
    for name, T in (('1 minute', 60.0), ('10 minutes', 600.0), ('1 hour', 3600.0), ('6 hours', 6 * 3600.0), ('a day', 86400.0)):
        if quick and T > 3600:
            continue
        ld = [dict(ang=90.0, kg=5.0e6, t_on=3600.0, ramp=T, t_off=3600.0 + T + hold)]
        t_end = 3600.0 + 2 * T + 2 * hold
        cases.append(('on over %s, stands %g h, off over %s' % (name, hold / 3600, name), held33(loads=ld, t_end=t_end, rec=120.0, fast=4.0)))
    for name, T in (('1 minute', 60.0),):
        ld = [dict(ang=90.0, kg=5.0e6, t_on=3600.0, ramp=T, t_off=3600.0 + T + hold)]
        t_end = 3600.0 + 2 * T + 2 * hold
        cases.append(('%s, finer ring: 1,440 masses, smoothing 100 km' % name, held33(loads=ld, t_end=t_end, rec=120.0, fast=4.0, n=1440, law=dict(lf=1e5))))
        cases.append(('%s, lines off the long shapes only later: no worked-out shape' % name, held33(loads=ld, t_end=t_end, rec=120.0, fast=4.0, feed=False)))
        cases.append(('%s, casing copies fully up to 40 waves' % name, held33(loads=ld, t_end=t_end, rec=120.0, fast=4.0, law=dict(n_low=41))))
    log('Part E, items 1 and 2 (SIM): one 5,000 t spacecraft put on and taken off, with the arrangement of round 33.')
    log('720 masses unless said. The gap is looked at every 4 s.')
    res = run_cases(log, cases, 'partE_results.pkl')
    log('Summary: largest gap error (mm) while the load comes on, while it stands (last 2 h before it leaves), and while it goes off and after:')
    for (name, p), r in zip(cases, res):
        ld = p['loads'][0]
        t, g = r['t'], r['gap']
        on = (t > ld['t_on']) & (t <= ld['t_on'] + ld['ramp'] + 3600.0)
        st_ = (t > ld['t_off'] - 7200.0) & (t <= ld['t_off'])
        off = t > ld['t_off']
        log('   %-66s on %8.2f   standing %8.3f   off %8.2f   line station pull, largest %7.3f MN' %
            (name, 1e3 * g[on].max() if on.any() else float('nan'), 1e3 * g[st_].max() if st_.any() else float('nan'),
             1e3 * g[off].max() if off.any() else float('nan'), r['f_lines'].max() / 1e6))
    log.close()


def part_e3(quick=False):
    """Part E item 3: a factory built while five others stand; and six at different stages."""
    log = Log('partE3_build.txt')
    d = 86400.0
    scale = 0.25 if quick else 0.5
    five = [dict(ang=30.0 + 60.0 * i, kg=5.0e6, t_on=3600.0, ramp=d * scale) for i in range(5)]
    sixth = dict(ang=330.0, kg=5.0e6, t_on=3600.0 + 2 * d * scale, ramp=3 * d * scale)
    stages = [dict(ang=30.0 + 60.0 * i, kg=5.0e6, t_on=3600.0 + i * 0.75 * d * scale, ramp=1.5 * d * scale) for i in range(6)]
    uneven = [dict(ang=30.0 + 60.0 * i, kg=5.0e6 * f, t_on=3600.0, ramp=d * scale) for i, f in enumerate((1.0, 0.8, 0.6, 0.4, 0.2, 0.0))]
    cases = [
        ('five spacecraft stand (put on over %g h); the sixth is built from day %g to day %g' % (24 * scale, 2 * scale, 5 * scale), held33(loads=five + [sixth], t_end=7 * d * scale)),
        ('six sites started %g h apart, each built over %g h' % (18 * scale, 36 * scale), held33(loads=stages, t_end=7 * d * scale)),
        ('six sites left at 100, 80, 60, 40, 20 and 0% of a spacecraft', held33(loads=uneven, t_end=4 * d * scale)),
    ]
    log('Part E, item 3 (SIM): a build in which the loads are uneven for a time. The months of a real build are shortened to days;')
    log('Part E items 1 and 2 show how slow is slow enough for the ring.')
    run_cases(log, cases, 'partE3_results.pkl')
    log.close()


def part_f(quick=False):
    """Part F: placement."""
    log = Log('partF_placement.txt')
    days = 0.5 if quick else 2.0
    ramp = 3 * 3600.0 if quick else 43200.0
    kw = dict(t_end=days * 86400.0)
    ship = 5.0e6
    even = lambda m, kg=ship: [day_load((i + 0.5) * 360.0 / m, kg=kg, ramp=ramp) for i in range(m)]
    six = even(6)
    km = 360.0 / (CIRC / 1e3)                     # degrees for each km along the ring

    def moved(dist_km):
        ld = [dict(x) for x in six]
        ld[0]['ang'] += dist_km * km
        return ld
    cases = [
        ('2 equal loads at even places', held33(loads=even(2), **kw)),
        ('3 equal loads at even places', held33(loads=even(3), **kw)),
        ('6 equal loads at even places', held33(loads=six, **kw)),
        ('12 equal loads at even places', held33(loads=even(12), **kw)),
        ('24 equal loads at even places', held33(loads=even(24), **kw)),
        ('6 at even places, unequal: 2,500 to 7,500 t', held33(loads=[dict(x, kg=ship * f) for x, f in zip(six, (0.5, 1.0, 1.5, 1.0, 0.5, 1.5))], **kw)),
        ('6 loads, one moved 100 km from its even place', held33(loads=moved(100.0), **kw)),
        ('6 loads, one moved 1,000 km from its even place', held33(loads=moved(1000.0), **kw)),
    ]
    if quick:
        cases = cases[:4]
    log('Part F (SIM): placement. Loads of 5,000 t unless said, put on over %.0f h, %.1f days, arrangement of round 33.' % (ramp / 3600, days))
    run_cases(log, cases, 'partF_results.pkl')
    log.close()


def part_e2(quick=False):
    """Part E item 2: is the limit on how fast a load may come on set by the coarse ring?
    The 1-hour case of Part E again on a ring of 1,440 masses, with the same smoothing and
    with half of it."""
    log = Log('partE2_one_hour_finer_ring.txt')
    T, hold = 3600.0, 3 * 3600.0
    ld = [dict(ang=90.0, kg=5.0e6, t_on=3600.0, ramp=T, t_off=3600.0 + T + hold)]
    t_end = 3600.0 + 2 * T + 2 * hold
    cases = [
        ('on over 1 hour, 1,440 masses, smoothing 200 km', held33(loads=ld, t_end=t_end, rec=120.0, fast=4.0, n=1440)),
        ('on over 1 hour, 1,440 masses, smoothing 100 km', held33(loads=ld, t_end=t_end, rec=120.0, fast=4.0, n=1440, law=dict(lf=1e5))),
    ]
    log('Part E, item 2 (SIM): one 5,000 t spacecraft put on over 1 hour, stands 3 h, taken off over 1 hour, on a ring of 1,440 masses.')
    log('The same case with 720 masses and 200 km of smoothing is in partE_load_on_and_off.txt.')
    res = run_cases(log, cases, 'partE2_results.pkl')
    log('Summary: largest gap error (mm) more than 2 masses from the load, while the load comes on and for an hour after, and while it goes off and after:')
    for (name, p), r in zip(cases, res):
        l0 = p['loads'][0]
        t, g = r['t'], r['gap_far']
        on = (t > l0['t_on']) & (t <= l0['t_on'] + l0['ramp'] + 3600.0)
        off = t > l0['t_off']
        log('   %-52s on %8.2f   off %8.2f   line station pull, largest %7.3f MN' % (name, 1e3 * g[on].max(), 1e3 * g[off].max(), r['f_lines'].max() / 1e6))
    log.close()


def part_c5(quick=False):
    """Part C: the assumed figures of the lines swept with a load on the ring. One spacecraft
    put on over 12 h, 2 days, as in Part C item 1."""
    log = Log('partC5_lines_figures_swept.txt')
    days = 0.5 if quick else 2.0
    ramp = 3 * 3600.0 if quick else 43200.0
    one = [day_load(90.0, ramp=ramp)]
    kw = dict(t_end=days * 86400.0)
    cases = [
        ('24 stations, lines 40.8 s late, shape shifted', held33(loads=one, lines=dict(stations=24, delay=40.8), **kw)),
        ('lines\' spring 0.5 N/m2 (1 in the arrangement)', held33(loads=one, lines=dict(k=0.5), **kw)),
        ('lines\' spring 2 N/m2', held33(loads=one, lines=dict(k=2.0), **kw)),
        ('lines\' brake 50 N s/m2 (100 in the arrangement)', held33(loads=one, lines=dict(c_ride=50.0), **kw)),
        ('lines\' brake 200 N s/m2', held33(loads=one, lines=dict(c_ride=200.0), **kw)),
        ('lines\' reference follows over 3 h (12 h in the arrangement)', held33(loads=one, lines=dict(tl=3 * 3600.0), **kw)),
    ]
    log('Part C (SIM): the assumed figures of the lines swept, one 5,000 t spacecraft put on over %.0f h, %.1f days.' % (ramp / 3600, days))
    log('The same run with the arrangement itself is the first case of partC1_lines_reference_follows.txt.')
    run_cases(log, cases, 'partC5_results.pkl')
    log.close()


def lines_formula_rates(k=1.0, c=100.0, tl=43200.0, delay=40.8, modes=range(1, 21)):
    """FORMULA R1 for the arrangement of round 33 with the lines' figures changed: for each
    shape the largest growth rate (1/s) and its frequency (rad/s). The cable's own wave at
    n x 1.0733e-3 rad/s, which nothing in the arrangement brakes or feeds (its rate stays
    under 3e-7 1/s either way), is left out."""
    from round33_modes import RingModes, standing_table
    law = dict(kind='follow', k=3e4, gam=1.5, tau=3.0, lf=2e5, n_low=13, gam_low=1.0, tau_low=0.0, h_low=True)
    lim = dict(k=0.1, c=69.0)
    kappa = 1.0 / standing_table(40, lim=lim).real
    out = {}
    for m in modes:
        gain = float(np.clip(1.0 + k / kappa[m], -1.0, 1.0))
        ln = dict(k=k, modes=20, c_ride=c, u_ride=7928.0, ref='follow', tl=tl, gain=gain, ride_ref=True)
        if delay:
            ln.update(delay=delay, adv=7928.0)
        ev = RingModes(bearing=law, lim=lim, lines=ln).rates(m)
        ev = ev[~((np.abs(ev.imag - m * 1.0733e-3) < 2e-5 * m) & (np.abs(ev.real) < 3e-7))]
        j = int(np.argmax(ev.real))
        out[m] = (float(ev[j].real), float(ev[j].imag))
    return out


def part_c6(quick=False):
    """Part C: the lines' assumed figures swept with the lines 40.8 s late (spools on the
    ground), where formula R1 says the room is narrower than with lines that act at once.
    The quiet ring, every shape started at 0.1 mm, 2 days, set beside the formula."""
    log = Log('partC6_lines_figures_with_delay.txt')
    days = 0.25 if quick else 2.0
    modes = (1, 2, 3, 4, 8, 12, 16, 20)
    base = dict(disturb=True, amp=1e-4, mode=40, t_end=days * 86400.0, rec=300.0, fast=20.0, dt=0.10)
    sets = [
        ('the arrangement (spring 1, brake 100, 12 h)', dict()),
        ('brake 50 N s/m2', dict(c_ride=50.0)),
        ('brake 200 N s/m2', dict(c_ride=200.0)),
        ('spring 2 N/m2', dict(k=2.0)),
        ('spring 0.85 N/m2', dict(k=0.85)),
        ('reference follows over 3 h', dict(tl=3 * 3600.0)),
    ]
    cases = [(name, held33(lines=dict(delay=40.8, **d), **base)) for name, d in sets]
    t0 = time.time()
    res = pmap(ring33_case, [p for _, p in cases])
    log('Part C (SIM beside FORMULA R1): the lines\' figures with the lines 40.8 s late and the shape shifted. The quiet ring,')
    log('every shape started at 0.1 mm, %.1f days, step 0.10 s. Growth of each shape, 1/1000 s (negative: dies), fitted over the last 65%% of the run.' % days)
    log('(%.0f min of computing)' % ((time.time() - t0) / 60))
    log('')
    log('%-46s' % '' + ''.join('%8d' % m for m in modes) + '   gap max mm   casing shape 1 at the end, mm')
    for (name, p), r, (_, d) in zip(cases, res, sets):
        log('%-46s' % ('SIM  ' + name) + ''.join('%8.3f' % (1e3 * x) for x in growth_table(r, modes))
            + '   %.3f%s   %.4f' % (1e3 * r['gap'].max(), '' if r['ok'] else ' (stopped at %.0f s)' % r['t'][-1], 1e3 * r['casing'][-1, 1]))
        fr = lines_formula_rates(k=d.get('k', 1.0), c=d.get('c_ride', 100.0), tl=d.get('tl', 43200.0))
        log('%-46s' % 'FORMULA' + ''.join('%8.3f' % (1e3 * fr[m][0]) for m in modes))
    log('')
    log('FORMULA R1, the fastest-growing shape for each setting (lines 40.8 s late, shape shifted; then lines that act at once):')
    for delay in (40.8, 0.0):
        log('  delay %.1f s' % delay)
        grid = [(k, 100.0, 12.0) for k in (0.8, 0.85, 0.9, 1.0, 1.2, 1.5, 2.0, 4.0)] + [(1.0, c, 12.0) for c in (25.0, 50.0, 75.0, 150.0, 200.0, 400.0)] + [(1.0, 100.0, h) for h in (1.0, 3.0, 6.0, 24.0, 48.0)]
        for k, c, h in grid:
            fr = lines_formula_rates(k=k, c=c, tl=h * 3600.0, delay=delay)
            m = max(fr, key=lambda q: fr[q][0])
            g, w = fr[m]
            log('    spring %.2f N/m2, brake %3.0f N s/m2, reference over %2.0f h: shape %2d, %+.2e 1/s (%s, time constant %.0f h; period %.0f s)'
                % (k, c, h, m, g, 'GROWS' if g > 0 else 'dies', 1.0 / abs(g) / 3600.0, 2 * math.pi / abs(w) if w else 0.0))
    save('partC6_results.pkl', [(n, r) for (n, _), r in zip(cases, res)])
    log.close()


def part_g(quick=False):
    """Part G: thirty days."""
    log = Log('partG_thirty_days.txt')
    days = 2.0 if quick else 30.0
    kw = dict(t_end=days * 86400.0, rec=600.0, fast=20.0, dt=0.10)
    kw10 = dict(kw, t_end=days / 3.0 * 86400.0)
    six = [day_load(30.0 + 60.0 * i) for i in range(6)]
    cases = [
        ('one spacecraft, 30 days', held33(loads=[day_load(90.0)], **kw)),
        ('six spacecraft at even places, 30 days', held33(loads=six, **kw)),
        ('one spacecraft, 10 days, lines 40.8 s late (spools on the ground)', held33(loads=[day_load(90.0)], lines=dict(delay=40.8), **kw10)),
    ]
    log('Part G (SIM): the arrangement of round 33 for %.0f days. 720 masses in each body, step 0.10 s (0.08 s in the other parts;' % days)
    log('Part R0 shows the same growth table with both steps; the arrangement does not run with steps of 0.12 s or more). Loads put on over the first day.')
    run_cases(log, cases, 'partG_results.pkl', tail_h=24.0)
    log.close()


def part_g2(quick=False):
    """Part G, check of the step: the six-spacecraft case of Part G again for 4 days with the
    step of the other parts (0.08 s) and a smaller one (0.05 s). The 30-day run at 0.10 s
    shows a ripple of 102 waves in the gap that builds up over the first 5 days."""
    log = Log('partG2_six_loads_step.txt')
    days = 0.5 if quick else 4.0
    six = [day_load(30.0 + 60.0 * i) for i in range(6)]
    kw = dict(t_end=days * 86400.0, rec=600.0, fast=20.0)
    cases = [
        ('six spacecraft at even places, step 0.08 s', held33(loads=six, dt=0.08, **kw)),
        ('six spacecraft at even places, step 0.05 s', held33(loads=six, dt=0.05, **kw)),
    ]
    log('Part G, check of the step (SIM): the six-spacecraft case of Part G for %.1f days with smaller steps. Loads put on over the first day.' % days)
    res = run_cases(log, cases, 'partG2_results.pkl', tail_h=24.0)
    log('Largest shapes of the gap error around the ring at the end, and the gap error away from the loads day by day:')
    for (name, _), r in zip(cases, res):
        g = r['final']['gap']
        amp = 2 * np.abs(np.fft.rfft(g)) / g.size
        top = np.argsort(-amp)[:5]
        d = r['t'] / 86400.0
        log('  %s: %s' % (name, ', '.join('%d waves %.3f mm' % (k, 1e3 * amp[k]) for k in top)))
        log('     day by day, mm: ' + ' '.join('%.2f' % (1e3 * r['gap_far'][(d > a) & (d <= a + 1)].max()) for a in range(int(math.ceil(d[-1]))) if ((d > a) & (d <= a + 1)).any()))
    log.close()


def part_g3(quick=False):
    """Part G, the six-spacecraft case for 30 days again with the step of the other parts
    (0.08 s) and a smaller one (0.05 s), after Part G2 showed that the ripple of 102 waves
    in the 30-day run at 0.10 s belongs to that step."""
    log = Log('partG3_six_loads_thirty_days.txt')
    days = 0.5 if quick else 30.0
    six = [day_load(30.0 + 60.0 * i) for i in range(6)]
    kw = dict(t_end=days * 86400.0, rec=600.0, fast=20.0)
    cases = [
        ('six spacecraft at even places, 30 days, step 0.08 s', held33(loads=six, dt=0.08, **kw)),
        ('six spacecraft at even places, 30 days, step 0.05 s', held33(loads=six, dt=0.05, **kw)),
    ]
    log('Part G, six spacecraft with smaller steps (SIM): the six-spacecraft case of Part G for %.1f days. Loads put on over the first day.' % days)
    res = run_cases(log, cases, 'partG3_results.pkl', tail_h=24.0)
    log('Largest shapes of the gap error around the ring at the end, and the gap error away from the loads in windows of 5 days:')
    for (name, _), r in zip(cases, res):
        g = r['final']['gap']
        amp = 2 * np.abs(np.fft.rfft(g)) / g.size
        top = np.argsort(-amp)[:5]
        d = r['t'] / 86400.0
        log('  %s: %s' % (name, ', '.join('%d waves %.3f mm' % (k, 1e3 * amp[k]) for k in top)))
        log('     windows of 5 days, mm: ' + ' '.join('%.2f' % (1e3 * r['gap_far'][(d > a) & (d <= a + 5)].max()) for a in range(0, int(math.ceil(d[-1])), 5) if ((d > a) & (d <= a + 5)).any()))
    log.close()


def part_cal2(quick=False):
    part_cal(quick, ('present_1440',))


PARTS = {'A1': part_a1, 'A1b': part_a1b, 'A1c': part_a1c, 'A3': part_a3, 'A5': part_a5, 'D': part_d, 'D5': part_d5, 'R0': part_r0, 'B1': part_b1, 'B2s': part_b2s, 'B4a': part_b4a, 'B4b': part_b4b, 'B4c': part_b4c,
         'CAL': part_cal, 'CAL2': part_cal2, 'C1': part_c1, 'C3': part_c3, 'C4': part_c4, 'C5': part_c5, 'C6': part_c6, 'E': part_e, 'E2': part_e2, 'E3': part_e3, 'F': part_f, 'G': part_g, 'G2': part_g2, 'G3': part_g3}

if __name__ == '__main__':
    which = sys.argv[1] if len(sys.argv) > 1 else ''
    quick = 'quick' in sys.argv[2:]
    if which not in PARTS:
        print('parts:', ' '.join(PARTS))
        sys.exit(0)
    PARTS[which](quick) if PARTS[which].__code__.co_argcount else PARTS[which]()
