"""Round 32: a factory on the ring, from first principles (2026-12-09).

The runs of the round. Each part writes a log under runs/round32_logs/ and
its figures under docs/round32_figures/. The models are in round32_sim.py.

    python tools/round32_factory.py A1      the guitar string
    python tools/round32_factory.py A2      the string running
    python tools/round32_factory.py A3      the rider
    python tools/round32_factory.py B ...   the ring
    (see the list at the bottom)

Book: Orbital Ring Engineering, Volume I (report only).
"""
from __future__ import annotations

import json
import math
import os
import sys
import time
from multiprocessing import Pool

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from round32_sim import (CIRC, EA_CABLE, G_NET, G_RING, GM, M_CABLE, M_CASING, OMEGA_E, R_RING,  # noqa: E402
                         T_BOOK, V_CABLE, V_CASING, V_ORBIT, V_REL, Ring, Stretch, overlap)

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
LOGS = os.path.join(os.environ.get('ORBITAL_RING_OUT', os.path.join(ROOT, 'runs')), 'round32_logs')
FIGS = os.path.join(ROOT, 'docs', 'round32_figures')
os.makedirs(LOGS, exist_ok=True)
os.makedirs(FIGS, exist_ok=True)

F_SHIP = 39.6e6      # N, the 5,000 t spacecraft
A_SHIP = 124.0       # m
M_SHIP = 5.0e6       # kg
F_STATION = 63.3e6   # N, 20,000 kg/m over 1 km, above the casing it replaces
A_STATION = 1000.0
M_STATION = 8.0e6
F_HEAVY = 69.7e6     # N, 100,000 kg/m over 100 m
A_HEAVY = 100.0
M_HEAVY = 8.8e6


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


# =====================================================================================
# Part A, steps 1 and 2: the string, at rest and running
# =====================================================================================
def string_case(args):
    """One run of the string between two eyelets with the 39.6 MN load at mid-span.
    Returns the settled shape and the checks."""
    v, span, d, dt_fac, t_ramp, t_end, eta = args
    guide = 0.2 * span
    st = Stretch(span=span, guide=guide, d=d, v=v)
    c_ax = math.sqrt(EA_CABLE / M_CABLE)
    dt = dt_fac * st.d / c_ax
    x0 = span / 2
    st.set_cable_load(x0, A_SHIP, lambda t: F_SHIP * min(1.0, t / t_ramp))
    c = math.sqrt(T_BOOK / M_CABLE)
    st.eta = eta if v < c else 0.0      # a slow string is let come to rest; a fast one clears itself
    e0 = st.energy()
    hist = []

    def rec(s):
        xs, ys = s.profile()
        j = np.searchsorted(xs, x0)
        hist.append((s.t, ys[j], ys.min(), ys.max()))
    st.run(t_end, dt, rec_every=t_end / 400, rec=rec)
    xs, ys = st.profile()
    e1 = st.energy()
    return dict(v=v, x=xs, y=ys, hist=np.array(hist), dt=dt, d=st.d, n=st.n,
                energy_change=e1 - e0, work_load=st.work_load, work_guide=st.work_guide,
                tension=st.tension_mean(), span=span, x0=x0)


def static_shape(x, span, x0, a, f, t_eff):
    """Shape of a string of tension t_eff, fixed at 0 and span, under a load f spread
    evenly over [x0 - a/2, x0 + a/2] (downward). From T y'' = load per meter."""
    q = f / a
    lo, hi = x0 - a / 2, x0 + a / 2
    # reaction at the left end: moments about the right end
    ra = f * (span - x0) / span
    y = np.where(x <= lo, ra * x,
                 np.where(x >= hi, ra * x - f * (x - x0),
                          ra * x - 0.5 * q * (x - lo) ** 2))
    return -y / t_eff


def part_a12(quick=False):
    log = Log('partA_steps1_2_string.txt')
    plt = plt_setup()
    span = 20e3
    c = math.sqrt(T_BOOK / M_CABLE)
    log('Part A, steps 1 and 2: the string between two eyelets %.0f km apart, tension %.1f GN,' % (span / 1e3, T_BOOK / 1e9))
    log('%.0f kg/m, the %.1f MN load over %.0f m at mid-span.' % (M_CABLE, F_SHIP / 1e6, A_SHIP))
    log('Speed of a bend along the string at rest, sqrt(T/m): %.1f m/s' % c)
    speeds = [0.0, 1000.0, 2000.0, 2400.0, 2700.0, 4000.0, 8847.0]
    d = 10.0
    jobs = []
    for v in speeds:
        if v < c:
            cm = (c * c - v * v) / c            # slowest crossing speed of the span, both ways combined
            t_cross = span / cm
            t_ramp, t_end, eta = 2 * t_cross, 14 * t_cross, 6.0 / (6 * t_cross)
        else:
            t_cross = span / (v - c)
            t_ramp, t_end, eta = 0.5 * t_cross, 3.5 * t_cross, 0.0
        if quick:
            t_end *= 0.5
        jobs.append((v, span, d, 0.5, t_ramp, t_end, eta))
    with Pool(min(7, len(jobs))) as pool:
        res = pool.map(string_case, jobs)
    log('')
    log('%8s %10s %12s %12s %12s %12s %12s %10s' % ('v m/s', 'm v^2-T GN', 'y at load', 'formula', 'y far up', 'y far down', 'turn urad', 'formula'))
    out = {}
    for r in res:
        v = r['v']
        x, y = r['x'], r['y']
        p = M_CABLE * v * v - T_BOOK
        x0 = r['x0']
        j0 = np.searchsorted(x, x0)
        yl = y[j0]
        # upstream and downstream quarter points
        yu = y[np.searchsorted(x, 0.25 * span)]
        yd = y[np.searchsorted(x, 0.75 * span)]
        # the turn of the path across the load: slope after less slope before
        sel_b = (x > x0 - 2000) & (x < x0 - 500)
        sel_a = (x > x0 + 500) & (x < x0 + 2000)
        sb = np.polyfit(x[sel_b], y[sel_b], 1)[0]
        sa = np.polyfit(x[sel_a], y[sel_a], 1)[0]
        turn = sa - sb
        if v < c:
            form_y = static_shape(np.array([x0]), span, x0, A_SHIP, F_SHIP, -p)[0]
        else:
            form_y = -F_SHIP * A_SHIP / (8 * p)          # the dip under the load itself
        form_turn = -F_SHIP / p          # the same formula on both sides of the wave speed
        log('%8.0f %10.1f %12.5f %12.5f %12.5f %12.5f %12.3f %10.3f' % (v, p / 1e9, yl, form_y, yu, yd, turn * 1e6, form_turn * 1e6))
        out[v] = r
    log('')
    log('Checks: energy. Change of the energy of the masses and springs against the work of the load')
    log('and of what takes energy out (the drag that lets a slow string settle, and the guide).')
    for r in res:
        log('  v=%6.0f  dE=%+.4e J  work of load=%+.4e  work of drag and guide=%+.4e  left over=%+.2e (%.2e of the load''s work)'
            % (r['v'], r['energy_change'], r['work_load'], r['work_guide'],
               r['energy_change'] - r['work_load'] - r['work_guide'],
               abs(r['energy_change'] - r['work_load'] - r['work_guide']) / max(abs(r['work_load']), 1.0)))
    # figure: shapes
    fig, axs = plt.subplots(2, 1, figsize=(13, 11))
    ax = axs[0]
    for v in [0.0, 1000.0, 2000.0, 2400.0]:
        r = out[v]
        ax.plot(r['x'] / 1e3, r['y'], label='%.0f m/s' % v)
    xx = np.linspace(0, span, 400)
    ax.plot(xx / 1e3, static_shape(xx, span, span / 2, A_SHIP, F_SHIP, T_BOOK), 'k:', lw=1.5, label='statics, at rest')
    ax.set_xlim(0, span / 1e3)
    ax.set_title('Below 2,568 m/s: the string sags on both sides of the load, more as it runs faster')
    ax.set_ylabel('cable position, m')
    ax.legend(loc='lower left', ncol=3)
    ax.grid(alpha=0.3)
    ax = axs[1]
    for v in [2700.0, 4000.0, 8847.0]:
        r = out[v]
        ax.plot(r['x'] / 1e3, r['y'], label='%.0f m/s' % v)
    ax.set_xlim(0, span / 1e3)
    ax.set_yscale('symlog', linthresh=0.01)
    ax.set_title('Above 2,568 m/s: straight up to the load, turned at the load, straight after it')
    ax.set_xlabel('distance along the string, km (the cable runs left to right; the load is at 10 km)')
    ax.set_ylabel('cable position, m')
    ax.legend(loc='lower left')
    ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(os.path.join(FIGS, 'figA1_string_shapes.png'))
    np.savez_compressed(os.path.join(LOGS, 'partA_steps1_2_shapes.npz'),
                        **{('x_%d' % r['v']): r['x'] for r in res}, **{('y_%d' % r['v']): r['y'] for r in res},
                        **{('h_%d' % r['v']): r['hist'] for r in res})
    log.close()
    return out



# =====================================================================================
# Part A, step 3: the rider
# =====================================================================================
def pair_roots(k, kb, tension, v, mc=M_CABLE, mk=M_CASING, cb=0.0):
    """The four frequencies of a bend of wavenumber k on the pair cable + casing joined by a
    spring bearing (kb, N/m for each meter and each meter of gap) and a damper on the gap's
    rate (cb), from the two equations of motion derived in the report. Complex; a positive
    imaginary part is growth."""
    a = np.poly1d([mc, -2 * mc * v * k, (mc * v * v - tension) * k * k])
    b = np.poly1d([mk, 0.0, 0.0])
    kk = np.poly1d([-1j * cb, kb])
    return np.roots((a * b - kk * (a + b)).coeffs)


def pair_box_case(args):
    """Cable and casing all the way around a straight periodic box, joined by a spring
    bearing, started with a small random shape. Returns the fastest growth seen."""
    v, tension, kb, box, d, t_max = args
    st = Stretch(span=box, guide=0.0, d=d, v=v, tension=tension, casing=True, dk=d, kb=kb)
    rng = np.random.default_rng(12345)
    noise = rng.standard_normal(st.nk)
    # leave out the shapes shorter than 8 masses
    nh = np.fft.rfft(noise)
    m = np.arange(nh.size)
    nh[m > st.nk // 8] = 0.0
    nh[0] = 0.0
    noise = np.fft.irfft(nh, st.nk)
    noise *= 1e-6 / np.abs(noise).max()
    st.yk += noise
    # the cable starts with the same shape
    xm = st.x % st.ltot
    st.y += np.interp(xm, st.xk, noise, period=st.ltot)
    st._acc()
    c_ax = math.sqrt(EA_CABLE / M_CABLE)
    wb = math.sqrt(kb * (1 / M_CASING + 1 / M_CABLE))
    dt = min(0.5 * st.d / c_ax, 0.15 / wb)
    e0, p0 = st.energy(), st.momentum_y()
    tt, amp = [], []

    def rec(s):
        tt.append(s.t)
        amp.append(float(np.sqrt(np.mean(s.yk**2))))
    n_rec = 200
    blown = False
    for i in range(n_rec):
        st.run(t_max * (i + 1) / n_rec, dt)
        rec(st)
        if amp[-1] > 1e-2:
            blown = True
            break
    tt, amp = np.array(tt), np.array(amp)
    a0 = amp[0]
    rate = growth_rate(tt, amp, max(20 * a0, 2e-5), 5e-3) if blown else float('nan')
    spec = np.abs(np.fft.rfft(st.yk))
    spec[0] = 0
    mdom = int(np.argmax(spec))
    lam_dom = st.ltot / mdom if mdom > 0 else float('inf')
    # the formula's fastest growth among the shapes that fit the box and the masses
    best, lam_best = 0.0, float('nan')
    for mm in range(1, st.nk // 8 + 1):
        k = 2 * math.pi * mm / st.ltot
        g = pair_roots(k, kb, tension, v).imag.max()
        if g > best:
            best, lam_best = g, st.ltot / mm
    e1 = st.energy()
    return dict(v=v, tension=tension, kb=kb, box=box, d=st.d, dt=dt, blown=blown, rate=rate, lam=lam_dom,
                f_rate=best, f_lam=lam_best, amp_end=float(amp[-1]), t_end=float(tt[-1]), amp0=float(a0),
                e_left=e1 - e0 - st.work_bearing, e_scale=abs(st.work_bearing) + 1.0,
                p_change=st.momentum_y() - p0)


def rider_load_case(args):
    """The stretch between eyelets with the casing riding and the spacecraft put on it."""
    v, tension, kb, span, d, t_ramp, t_end, noise_amp = args
    st = Stretch(span=span, guide=0.2 * span, d=d, v=v, tension=tension, casing=True, dk=d, kb=kb,
                 casing_from=0.1 * span, casing_to=0.9 * span)
    if noise_amp:
        rng = np.random.default_rng(7)
        nz = rng.standard_normal(st.nk)
        from scipy.ndimage import gaussian_filter1d
        nz = gaussian_filter1d(nz, 8.0)
        nz *= noise_amp / np.abs(nz).max()
        st.yk += nz
        st._acc()
    if t_ramp is not None:
        st.add_casing_load(span / 2, A_SHIP, lambda t: F_SHIP * min(1.0, t / t_ramp), mass=M_SHIP)
    c_ax = math.sqrt(EA_CABLE / M_CABLE)
    wb = math.sqrt(kb * (1 / M_CASING + 1 / M_CABLE))
    dt = min(0.5 * st.d / c_ax, 0.15 / wb)
    e0 = st.energy()
    hist = []
    for i in range(100):
        st.run(t_end * (i + 1) / 100, dt)
        hist.append((st.t, float(np.abs(st.gap).max()), float(np.abs(st.yk).max()), float(np.abs(st.y).max())))
        if hist[-1][2] > 50.0:
            break
    xs, ys = st.profile()
    return dict(v=v, tension=tension, kb=kb, hist=np.array(hist), x=xs, y=ys, xk=st.xk.copy(), yk=st.yk.copy(),
                gap=st.gap.copy(), e_left=st.energy() - e0 - st.work_bearing - st.work_load - st.work_guide,
                e_scale=abs(st.work_load) + abs(st.work_guide) + abs(st.work_bearing) + 1.0, loaded=t_ramp is not None)


def part_a3(quick=False):
    log = Log('partA_step3_rider.txt')
    plt = plt_setup()
    mu = M_CABLE * M_CASING / (M_CABLE + M_CASING)
    log('Part A, step 3: the rider. A casing of %.0f kg/m that does not run and has no tension rides on the' % M_CASING)
    log('running cable (%.0f kg/m) through a spring bearing. No gravity, no curve: a straight stretch.' % M_CABLE)
    log('')
    log('Formula for an exactly held gap (derived in the report): the pair keeps its shape if')
    log('   T >= m_c m_k / (m_c + m_k) * v^2 = %.0f kg/m * v^2,' % mu)
    log('and if not, a bend of wavelength L grows at the rate (2 pi / L) sqrt(m_c m_k v^2 - (m_c + m_k) T) / (m_c + m_k).')
    for t in (683e9, 842e9, 1000e9):
        log('   T = %.0f GN: holds its shape up to v = %.0f m/s; at 8,847 m/s it needs T >= %.1f GN' % (t / 1e9, math.sqrt(t / mu), mu * 8847.0**2 / 1e9))
    log('')
    # ------------------------------------------------------------------ (a) the periodic box
    log('(a) A box with no ends (what leaves on the right comes in on the left), cable and casing started with the')
    log('    same small random shape (1 micrometer). The fastest growth seen, against the formula of the pair with a')
    log('    spring bearing of the same stiffness (two equations, derived in the report).')
    speeds = [0.0, 1000.0, 2000.0, 2400.0, 2700.0, 4000.0, 8847.0]
    tensions = [683e9, 842e9, 1000e9]
    boxes = {1e4: (400e3, 100.0), 1e5: (130e3, 32.5), 1e6: (40e3, 10.0), 1e7: (13e3, 4.0)}
    jobs = []
    for kb in (1e4, 1e5, 1e6, 1e7):
        box, d = boxes[kb]
        for t in tensions:
            for v in speeds:
                # long enough for a growth of 1e4 at the formula's rate, or 40 crossings of the bounce period
                g = max(pair_roots(2 * math.pi * m / box, kb, t, v).imag.max() for m in range(1, int(box / d) // 8 + 1))
                wb = math.sqrt(kb / M_CASING)
                t_max = 14.0 / g if g > 1e-6 else 300.0 / wb
                t_max = min(t_max, 4000.0 / wb)
                if quick:
                    t_max = min(t_max, 60.0 / wb)
                jobs.append((v, t, kb, box, d, t_max))
    with Pool(7) as pool:
        res = pool.map(pair_box_case, jobs, chunksize=1)
    log('')
    log('%9s %7s %7s | %11s %10s | %11s %10s | %10s %9s' % ('kb N/m2', 'T GN', 'v m/s', 'growth 1/s', 'at L km', 'formula', 'at L km', 'ran s', 'shape'))
    for r in res:
        if r['blown']:
            verdict = 'GROWS'
        else:
            verdict = 'keeps' if r['amp_end'] < 30 * r['amp0'] else 'grows slowly'
        log('%9.0e %7.0f %7.0f | %11s %10s | %11.4f %10s | %10.1f %9s'
            % (r['kb'], r['tension'] / 1e9, r['v'],
               ('%.4f' % r['rate']) if r['blown'] and r['rate'] == r['rate'] else ('%.1ex' % (r['amp_end'] / r['amp0'])),
               ('%.2f' % (r['lam'] / 1e3)) if r['blown'] else '-',
               r['f_rate'], ('%.2f' % (r['f_lam'] / 1e3)) if r['f_rate'] > 0 else '-', r['t_end'], verdict))
    log('  (where the shape keeps, the growth column gives how many times larger the casing''s shape was at the end.)')
    worst = max(abs(r['e_left']) / r['e_scale'] for r in res)
    log('  Energy: change of the masses'' and springs'' energy less the work of the bearing, worst case %.1e of the work.' % worst)
    log('  Sideways momentum of the pair: worst change %.2e kg m/s (it starts at 0 and nothing outside pushes).' % max(abs(r['p_change']) for r in res))
    np.save(os.path.join(LOGS, 'partA_step3_box.npy'), np.array([[r['kb'], r['tension'], r['v'], r['rate'] if r['blown'] else 0.0, r['lam'], r['f_rate'], r['f_lam']] for r in res]))
    # ------------------------------------------------------------------ (b) between eyelets, with the load
    log('')
    log('(b) Between two eyelets 30 km apart, the casing over the middle 24 km, bearing 1e6 N/m per meter per meter of gap.')
    log('    First quiet with a small random shape (0.1 mm), then with the 5,000 t spacecraft put on over 5 s.')
    span, d = 30e3, 15.0
    jobs = []
    for t in tensions:
        for v in speeds:
            jobs.append((v, t, 1e6, span, d, None, 20.0 if not quick else 5.0, 1e-4))
            jobs.append((v, t, 1e6, span, d, 5.0, 40.0 if not quick else 8.0, 0.0))
    with Pool(7) as pool:
        res2 = pool.map(rider_load_case, jobs, chunksize=1)
    log('')
    log('%7s %7s | %28s | %40s' % ('T GN', 'v m/s', 'quiet: casing shape at end, m', 'loaded: gap max mm, casing max m, at time s'))
    keep = {}
    for i in range(0, len(res2), 2):
        q, l = res2[i], res2[i + 1]
        hq, hl = q['hist'], l['hist']
        log('%7.0f %7.0f | %28s | %14.2f %12.4f %10.1f  %s'
            % (q['tension'] / 1e9, q['v'], '%.2e (%s)' % (hq[-1, 2], 'GROWS' if hq[-1, 2] > 1e-2 else 'keeps'),
               hl[-1, 1] * 1e3, hl[-1, 2], hl[-1, 0], 'GROWS' if hl[-1, 2] > 20.0 or hl[-1, 1] > 0.1 else ''))
        keep[(q['tension'], q['v'])] = (q, l)
    worst = max(abs(r['e_left']) / r['e_scale'] for r in res2)
    log('  Energy: worst case left over %.1e of the work done.' % worst)
    # figure: the loaded shapes at 8,847 m/s for the three tensions, and at 2,000 m/s
    fig, axs = plt.subplots(2, 1, figsize=(13, 11))
    ax = axs[0]
    for v in (0.0, 2000.0, 2400.0):
        l = keep[(683e9, v)][1]
        ax.plot(l['xk'] / 1e3, l['yk'], label='%.0f m/s' % v)
    ax.set_title('Casing riding on the cable, spacecraft on it, T = 683 GN, slow cable: a steady sag')
    ax.set_ylabel('casing position, m')
    ax.legend()
    ax.grid(alpha=0.3)
    ax = axs[1]
    for t in tensions:
        l = keep[(t, 8847.0)][1]
        ax.plot(l['xk'] / 1e3, l['yk'], label='T = %.0f GN, after %.0f s' % (t / 1e9, l['hist'][-1, 0]))
    ax.set_yscale('symlog', linthresh=0.01)
    ax.set_title('The same at 8,847 m/s, for three tensions')
    ax.set_xlabel('distance along the stretch, km (the cable runs left to right)')
    ax.set_ylabel('casing position, m')
    ax.legend()
    ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(os.path.join(FIGS, 'figA3_rider_shapes.png'))
    log.close()


# =====================================================================================
# Part B: the ring
# =====================================================================================
def disturb(rg, kind, amp=1.0, mode=2):
    """Move the ring off its circle by a small amount: both bodies together."""
    if kind == 'none':
        return
    if kind == 'all':
        # every shape from 1 to `mode` at once, each of size amp, with phases by chance
        rng = np.random.default_rng(321)
        ph = rng.uniform(0, 2 * np.pi, mode + 1)
        for (x, y) in ((rg.xc, rg.yc),) + (((rg.xk, rg.yk),) if rg.casing else ()):
            th = np.arctan2(y, x)
            du = sum(amp * np.cos(k * th + ph[k]) for k in range(1, mode + 1))
            f = 1.0 + du / rg.r0
            x *= f
            y *= f
        rg._acc()
        return
    for (x, y) in ((rg.xc, rg.yc),) + (((rg.xk, rg.yk),) if rg.casing else ()):
        if kind == 'offcenter':
            x += amp
        else:
            th = np.arctan2(y, x)
            f = 1.0 + amp * np.cos(mode * th) / rg.r0
            x *= f
            y *= f
    rg._acc()


def ring_case(par):
    """One run of the ring. par is a dict; returns a dict of time series and checks."""
    kw = dict(n=par.get('n', 1440), kb=par.get('kb', 1e4), cb=par.get('cb', 0.0),
              joints=par.get('joints', 'slide'), v_cable=par.get('v_cable', V_CABLE),
              mk=par.get('mk', M_CASING), mc=par.get('mc', M_CABLE), casing=par.get('casing', True),
              ea=par.get('ea', EA_CABLE))
    if 'nk' in par:
        kw['nk'] = par['nk']
    rg = Ring(**kw)
    setup = par.get('setup')
    if setup:
        SETUPS[setup](rg, par)
    disturb(rg, par.get('disturb', 'none'), par.get('amp', 1.0), par.get('mode', 2))
    dt = par['dt']
    t_end = par['t_end']
    nmax = par.get('nmax', 24)
    e0 = rg.energy()
    l0 = rg.ang_momentum()
    ts, mc_, mk_, gp, tn, en, lm = [], [], [], [], [], [], []
    extra = []
    gap_stop = par.get('gap_stop', 1.0)
    info = {'t_15mm': None, 't_100mm': None}
    watch = par.get('watch')

    def rec(r):
        ts.append(r.t)
        mc_.append(r.shape_modes('cable', nmax))
        if r.casing:
            mk_.append(r.shape_modes('casing', nmax))
            g = float(np.abs(r.gap).max())
            gp.append(g)
            if info['t_15mm'] is None and g > 0.015:
                info['t_15mm'] = r.t
            if info['t_100mm'] is None and g > 0.100:
                info['t_100mm'] = r.t
        tn.append((r.ten.mean(), r.ten.min(), r.ten.max()))
        en.append(r.energy() - e0 - r.work_bearing - r.work_outside - r.work_mass)
        lm.append(r.ang_momentum() - l0)
        if watch:
            extra.append(WATCH[watch](r, par))

    def stop(r):
        return r.casing and gp and gp[-1] > gap_stop

    sched = par.get('schedule')
    if sched:
        SCHEDULES[sched](rg, par, dt, rec, stop)
    else:
        rg.run(t_end, dt, rec_every=par.get('rec', t_end / 400), rec=rec, stop=stop)
    out = dict(par=par, t=np.array(ts), cable=np.array(mc_), casing=np.array(mk_), gap=np.array(gp),
               ten=np.array(tn), e_resid=np.array(en), e0=e0, l_change=np.array(lm), l0=l0,
               tension0=rg.tension0, t_15mm=info['t_15mm'], t_100mm=info['t_100mm'], extra=np.array(extra))
    if par.get('final'):
        out['final'] = FINALS[par['final']](rg, par)
    return out


def load_masses(rg, loads):
    """Masses on the casing masses for a list of (angle in degrees along the casing, kg)."""
    m = np.zeros(rg.nk)
    for ang, kg in loads:
        j = int(round(ang / 360.0 * rg.nk - 0.5)) % rg.nk
        m[j] += kg
    return m


def setup_ring(rg, par):
    """Everything a run can ask for beyond the bare ring: the bearing's law, loads that
    are there from the start, holds to the ground, the LIMs."""
    from round32_sim import FollowRing
    if par.get('law'):
        rg.law = FollowRing(rg, **par['law'])
    if par.get('loads') and not par.get('ramp'):
        rg.set_load(load_masses(rg, par['loads']))
        if par.get('settled_start', False):
            pass
    vl = par.get('vertical_lines')          # dict: k (N/m per m of ring per m of height), c, stations
    if vl:
        kv, cv, ns = vl['k'], vl.get('c', 0.0), vl.get('stations')
        if ns:
            idx = (np.round((np.arange(ns) + 0.5) * rg.nk / ns - 0.5).astype(int)) % rg.nk
            wgt = np.zeros(rg.nk)
            np.add.at(wgt, idx, CIRC / ns)
        else:
            wgt = np.full(rg.nk, rg.dlk)
        fmax = vl.get('fmax')                # N for each station (or each casing mass): the line's working range, +-
        nlow = vl.get('modes')               # answer only the shapes up to this number (a filter in the controller)

        cu = vl.get('c_ride', 0.0)           # N s/m2: a brake on the shape's speed as seen by an observer who
        u_ride = vl.get('u_ride', 7928.0)    # rides along the casing at u_ride with the cable's travel (m/s)
        nn = np.arange(rg.nk // 2 + 1)

        def vhold(r, wgt=wgt, kv=kv, cv=cv, fmax=fmax, nlow=nlow, cu=cu, u_ride=u_ride, nn=nn):
            u = r._rk - r.r0
            ud = r._rdk
            if nlow or cu:
                uh = np.fft.rfft(u)
                vh = np.fft.rfft(ud)
                if nlow:
                    uh[nlow + 1:] = 0.0
                    vh[nlow + 1:] = 0.0
                u = np.fft.irfft(uh, r.nk)
                ud = np.fft.irfft(vh, r.nk)
            f = -(kv * u + cv * ud)
            if cu:
                # the cable travels toward falling angle: d/ds along its travel = -(1/r) d/dtheta
                duds = np.fft.irfft(-(1j * nn) * uh, r.nk) / r.r0
                f = f - cu * (ud + u_ride * duds)
            f = f * wgt
            if fmax is not None:
                f = np.clip(f, -fmax, fmax)
            r.f_lines = f
            return f, np.zeros(r.nk)
        rg.hold = vhold
    hold_t = par.get('hold_along')          # N/m for each meter of ring and each meter of shift along the ring
    damp_t = par.get('lim_damp')            # N s/m for each meter of ring: the LIMs brake the casing's slide
    if hold_t:
        th0 = np.arctan2(rg.yk, rg.xk).copy()
        prev = rg.hold

        def hold(r, th0=th0, k=hold_t, prev=prev):
            th = r._thk
            ds = ((th - th0 - OMEGA_E * r.t + np.pi) % (2 * np.pi) - np.pi) * r.r0
            fr = np.zeros(r.nk)
            if prev is not None:
                fr = prev(r)[0]
            return fr, -k * r.dlk * ds
        rg.hold = hold
    lh = par.get('lim_hold')                 # dict k, c: the LIMs hold each stretch of casing at its place along the ring
    if lh:
        th0 = np.arctan2(rg.yk, rg.xk).copy()
        cap = lh.get('cap', 1.605)            # N/m, 71.4 MN around the ring

        def limhold(r, th0=th0, k=lh['k'], c=lh.get('c', 0.0), cap=cap):
            ds = ((r._thk - th0 - OMEGA_E * r.t + np.pi) % (2 * np.pi) - np.pi) * r.r0
            slide = r._tdk * r._rk - r.v_casing * r._rk / r.r0
            r.lim_ds = ds
            return np.clip(-k * ds - c * slide, -cap, cap) * r.dlk
        rg.lim = limhold
    if damp_t:
        lim_cap = par.get('lim_cap', 1.605)   # N/m, 71.4 MN around the ring

        def lim(r, c=damp_t, cap=lim_cap):
            slide = r._tdk * r._rk - r.v_casing * r._rk / r.r0     # m/s faster than the Earth turns
            return np.clip(-c * slide, -cap, cap) * r.dlk
        rg.lim = lim
    rg._acc()


def sched_ramp(rg, par, dt, rec, stop):
    """Put the loads on evenly over par['ramp'] seconds starting at par['t_on'], then run on."""
    masses = load_masses(rg, par['loads'])
    t_on, ramp, t_end = par.get('t_on', 0.0), par['ramp'], par['t_end']
    rec_dt = par.get('rec', t_end / 400)
    nrec = int(round(t_end / rec_dt))
    for i in range(nrec):
        t1 = rec_dt * (i + 1)
        tm = 0.5 * (rg.t + t1)
        frac = min(1.0, max(0.0, (tm - t_on) / ramp)) if ramp > 0 else (1.0 if tm >= t_on else 0.0)
        if frac * masses.sum() != rg.load_mass.sum():
            rg.set_load(frac * masses)
            rg._acc()
        rg.run(t1, dt)
        rec(rg)
        if stop(rg):
            break


def final_shape(rg, par):
    rk, thk = rg.polar_casing()
    rc, thc = rg.polar_cable()
    ang = (thk - OMEGA_E * rg.t) % (2 * np.pi)       # the casing's own angle (it turns with the Earth)
    o = np.argsort(ang)
    oc = np.argsort(thc)
    return dict(ang=ang[o], u_casing=(rk - rg.r0)[o], gap=rg.gap[o], fb=(rg.fb / rg.dlk)[o],
                th_cable=((thc - OMEGA_E * rg.t) % (2 * np.pi))[oc], u_cable=(rc - rg.r0)[oc], ten=rg.ten[oc],
                slide=(((thk - OMEGA_E * rg.t) - (2 * np.pi * (np.arange(rg.nk) + 0.5) / rg.nk) + np.pi) % (2 * np.pi) - np.pi)[o] * rg.r0)


def watch_held(rg, par):
    """Largest pull change of a line station (N), largest LIM force (N/m), largest slide of the casing (m)."""
    fl = float(np.abs(getattr(rg, 'f_lines', np.zeros(1))).max())
    lim = float(np.abs(getattr(rg, 'f_lim', np.zeros(1))).max() / rg.dlk)
    ds = float(np.abs(getattr(rg, 'lim_ds', np.zeros(1))).max())
    return (fl, lim, ds)


SETUPS = {'ring': setup_ring}
SCHEDULES = {'ramp': sched_ramp}
WATCH = {'held': watch_held}
FINALS = {'shape': final_shape}


def growth_rate(t, a, lo, hi):
    """Rate of exponential growth of a(t) while it is between lo and hi (1/s)."""
    sel = (a > lo) & (a < hi)
    if sel.sum() < 4:
        return float('nan')
    return float(np.polyfit(t[sel], np.log(a[sel]), 1)[0])


def rigid_gap_rate(k, mc=M_CABLE, mk=M_CASING, v=V_REL, t=None):
    """Growth rate of a bend of wavenumber k when the gap is held exactly (1/s), from
    the equations of the pair derived in the report; 0 if it does not grow."""
    t = T_BOOK if t is None else t
    d = mc * mk * v * v - (mc + mk) * t
    return k * math.sqrt(d) / (mc + mk) if d > 0 else 0.0


def mode_rates(res, modes, lo=None, hi=None, which='casing'):
    """Growth rate (1/s) of each listed shape from a ring run that was started with all
    shapes at once: a straight line through log(amplitude) over the second half of the run."""
    t = res['t']
    a = res[which]
    out = {}
    sel = t > 0.35 * t[-1]
    for n in modes:
        y = a[:, n]
        ok = sel & (y > 0)
        out[n] = float(np.polyfit(t[ok], np.log(y[ok]), 1)[0]) if ok.sum() > 5 else float('nan')
    return out


def mode_scan(cases, t_end=7200.0, n=720, dt=0.08, modes=(1, 2, 3, 4, 6, 8, 10, 12, 16, 20, 24, 32, 40), amp=1e-4, log=None, extra=None):
    """Run each case (a dict of ring options with a 'name') from a start with every shape
    present, and print the growth rate of each shape."""
    jobs = []
    for c in cases:
        par = dict(n=n, dt=dt, t_end=t_end, rec=60.0, nmax=max(modes), disturb='all', amp=amp, mode=max(modes),
                   setup='ring', gap_stop=1.0)
        par.update(c)
        jobs.append(par)
    with Pool(min(7, len(jobs))) as pool:
        res = pool.map(ring_case, jobs, chunksize=1)
    pr = log or print
    pr('%-46s' % 'growth of each shape, 1/1000 s (negative: dies)' + ''.join('%7d' % m for m in modes) + '   gap max mm')
    for c, r in zip(cases, res):
        rates = mode_rates(r, modes)
        pr('%-46s' % c['name'][:46] + ''.join('%7.2f' % (1e3 * rates[m]) for m in modes)
           + '   %.2f%s' % (1e3 * r['gap'].max(), '' if r['t'][-1] > 0.99 * t_end else ' (stopped at %.0f s)' % r['t'][-1]))
    return res


def part_b1():
    log = Log('partB1_checks.txt')
    log('Part B, step 1: checks with known answers.')
    log('')
    # ---- (a) masses in orbit with no tension
    log('(a) Masses in orbit, no springs, no casing. 720 masses on the circle at the orbital speed,')
    log('    then the same set moved 1 km off-center. Each mass is alone under gravity.')
    period = 2 * math.pi * math.sqrt(R_RING**3 / GM)
    for dt in (1.0, 0.5):
        rg = Ring(n=720, casing=False, v_cable=V_ORBIT, ea=1e-30)
        x0, y0 = rg.xc.copy(), rg.yc.copy()
        e0, l0 = rg.energy(), rg.ang_momentum()
        nst = int(round(period / dt))
        for _ in range(nst):
            rg.step(dt)
        rem = period - nst * dt
        err = np.hypot(rg.xc + rem * rg.vxc - x0, rg.yc + rem * rg.vyc - y0).max()
        log('    circular, dt=%.2f s: after one period (%.2f s) the masses are back within %.3e m; energy %+.1e, ang. momentum %+.1e (relative)'
            % (dt, period, err, (rg.energy() - e0) / abs(e0), (rg.ang_momentum() - l0) / abs(l0)))
    for dt in (1.0, 0.5):
        rg = Ring(n=720, casing=False, v_cable=V_ORBIT, ea=1e-30)
        rg.xc += 1000.0
        rg._acc()
        r = np.hypot(rg.xc, rg.yc)
        v2 = rg.vxc**2 + rg.vyc**2
        a = 1.0 / (2.0 / r - v2 / GM)                 # each mass's own orbit
        per = 2 * np.pi * np.sqrt(a**3 / GM)
        x0, y0 = rg.xc.copy(), rg.yc.copy()
        # follow each mass for its own period: run to the longest and compare by interpolation in time
        tmax = per.max()
        nst = int(math.ceil(tmax / dt)) + 1
        best = np.full(rg.n, np.inf)
        for i in range(nst):
            rg.step(dt)
            near = np.abs(rg.t - per) <= dt
            if near.any():
                rem = per - rg.t
                dd = np.hypot(rg.xc + rem * rg.vxc + 0.5 * rem**2 * rg.ax - x0, rg.yc + rem * rg.vyc + 0.5 * rem**2 * rg.ay - y0)
                best = np.where(near, np.minimum(best, dd), best)
        log('    1 km off-center, dt=%.2f s: each mass returns to its start after its own period (%.2f to %.2f s) within %.3e m'
            % (dt, per.min(), per.max(), best.max()))
    log('    Formula used: period = 2 pi sqrt(a^3 / GM), a from 1/a = 2/r - v^2/GM (derived in the report).')
    log('')
    # ---- (b) a stiff hoop at rest around the Earth
    log('(b) A stiff hoop at rest around the Earth, moved off-center by 1 m and let go.')
    log('    The hoop keeps its shape; the force on it is the sum of gravity on its 720 masses.')
    rate = math.sqrt(G_RING / (2 * R_RING))
    log('    Formula (derived in the report): the shift grows as cosh(t sqrt(g / 2R)), rate %.5e /s, e-fold %.1f s' % (rate, 1 / rate))
    th = 2 * np.pi * np.arange(720) / 720
    px, py = R_RING * np.cos(th), R_RING * np.sin(th)
    for dt in (2.0, 1.0):
        cx, cy, vx, vy = 1.0, 0.0, 0.0, 0.0

        def acc(cx, cy):
            x, y = px + cx, py + cy
            r3 = (x * x + y * y) ** 1.5
            return -GM * np.mean(x / r3), -GM * np.mean(y / r3)
        ax, ay = acc(cx, cy)
        t = 0.0
        rows = []
        while t < 6000.0 - 1e-9:
            vx += 0.5 * dt * ax
            vy += 0.5 * dt * ay
            cx += dt * vx
            cy += dt * vy
            ax, ay = acc(cx, cy)
            vx += 0.5 * dt * ax
            vy += 0.5 * dt * ay
            t += dt
            if abs(t % 1500.0) < 1e-6 or abs(t % 1500.0 - 1500.0) < 1e-6:
                rows.append((t, cx, math.cosh(rate * t)))
        log('    dt=%.1f s: ' % dt + '; '.join('t=%.0f s: %.4f m (formula %.4f)' % r for r in rows))
    log('')
    # ---- (c) the cable alone as a spinning hoop: its breathing period
    log('(c) The cable alone (no casing), spinning at the book''s speed, radius moved in by 10 m and let go.')
    rg = Ring(n=720, casing=False)
    eps = rg.tension0 / EA_CABLE
    w2 = 3 * V_CABLE**2 / R_RING**2 - 2 * G_RING / R_RING + EA_CABLE * (1 + eps) / (M_CABLE * R_RING**2)
    log('    Tension the balance asks for with no casing to carry: %.1f GN. Formula for the breathing period' % (rg.tension0 / 1e9))
    log('    (derived in the report): 2 pi / sqrt(3 v^2/R^2 - 2 g/R + EA (1 + strain) / (m R^2)) = %.2f s' % (2 * math.pi / math.sqrt(w2)))
    for (n, dt) in ((720, 0.5), (720, 0.25), (1440, 0.25)):
        rg = Ring(n=n, casing=False)
        f = 1 - 10.0 / R_RING
        rg.xc *= f
        rg.yc *= f
        # keep each mass's angular momentum as on the circle (it is moved in, not pushed along)
        rg.vxc /= f
        rg.vyc /= f
        rg._acc()
        e0, l0 = rg.energy(), rg.ang_momentum()
        tt, rr = [], []
        nst = int(round(3 * 2 * math.pi / math.sqrt(w2) / dt))
        for i in range(nst):
            rg.step(dt)
            tt.append(rg.t)
            rr.append(np.hypot(rg.xc, rg.yc).mean() - R_RING)
        tt, rr = np.array(tt), np.array(rr)
        # times of the minima
        j = [i for i in range(1, len(rr) - 1) if rr[i] < rr[i - 1] and rr[i] <= rr[i + 1]]
        per = (tt[j[-1]] - tt[j[0]]) / (len(j) - 1) if len(j) > 1 else float('nan')
        log('    n=%d, dt=%.2f s: period %.2f s; swing of the radius %.3f to %.3f m; energy %+.1e, ang. momentum %+.1e (relative)'
            % (n, dt, per, rr.min(), rr.max(), (rg.energy() - e0) / abs(e0), (rg.ang_momentum() - l0) / abs(l0)))
    log('')
    # ---- (d) the tension the ring finds
    rg = Ring(n=1440)
    log('(d) The ring with the casing, started on the circle at the book''s speeds: the balance of one cable mass')
    log('    asks for a tension of %.2f GN (book 683.0), a strain of %.4f %% (book 2.5).' % (rg.tension0 / 1e9, 100 * rg.tension0 / EA_CABLE))
    log('    Momentum speed (m_c v_c - m_k v_k) / (m_c + m_k) = %.1f m/s; orbital speed at 700 km %.1f m/s.'
        % ((M_CABLE * V_CABLE - M_CASING * V_CASING) / (M_CABLE + M_CASING), V_ORBIT))
    log.close()


def part_b2(quick=False):
    log = Log('partB2_quiet_ring_spring_bearing.txt')
    n = 720
    lam_min = CIRC / (n / 2)
    log('Part B, step 2: the quiet ring with a spring bearing (force = casing weight - kb * gap error - cb * its rate).')
    log('%d masses in each body, %.1f km apart. The masses can hold a ripple down to 2 masses a wave (%.0f km);' % (n, CIRC / n / 1e3, lam_min / 1e3))
    log('a ripple is held well from about 8 masses a wave (%.0f km).' % (8 * CIRC / n / 1e3))
    log('Runs end when the gap error passes 100 mm (the casing touches the cable) or after 6 h.')
    log('')
    jobs, names = [], []
    t_end = 6 * 3600.0 if not quick else 1800.0
    for kb in (1e2, 1e3, 1e4, 1e5):
        wb = math.sqrt(kb * (1 / M_CASING + 1 / M_CABLE))
        dt = min(0.25, 0.2 / wb)
        for start, kw in (('circle', dict(disturb='none')), ('off-center 1 m', dict(disturb='offcenter', amp=1.0)),
                          ('oval 1 m', dict(disturb='mode', amp=1.0, mode=2)), ('ripple 494 km, 1 mm', dict(disturb='mode', amp=1e-3, mode=90))):
            for zeta in (0.0, 0.5):
                cb = 2 * zeta * math.sqrt(kb * M_CASING)
                jobs.append(dict(n=n, kb=kb, cb=cb, dt=dt, t_end=t_end, rec=10.0, nmax=180, gap_stop=0.1, **kw))
                names.append((kb, zeta, start))
    jobs.append(dict(n=n, kb=1e4, dt=0.2, t_end=t_end, rec=10.0, nmax=180, gap_stop=0.1, joints='carry'))
    names.append((1e4, 0.0, 'circle, joints carry load'))
    jobs.append(dict(n=2 * n, kb=1e4, dt=0.2, t_end=t_end, rec=10.0, nmax=360, gap_stop=0.1))
    names.append((1e4, 0.0, 'circle, twice the masses'))
    jobs.append(dict(n=n, kb=1e4, dt=0.1, t_end=t_end, rec=10.0, nmax=180, gap_stop=0.1))
    names.append((1e4, 0.0, 'circle, half the step'))
    with Pool(7) as pool:
        res = pool.map(ring_case, jobs, chunksize=1)
    log('%9s %6s %-28s | %10s %10s | %12s %12s | %s' % ('kb N/m2', 'damp', 'start', 'to 15 mm s', 'to 100 mm s', 'worst shape', 'its length km', 'energy left / L change'))
    for (kb, zeta, start), r in zip(names, res):
        c = r['casing'][-1].copy()
        c[0] = 0
        m = int(np.argmax(c))
        log('%9.0e %6.1f %-28s | %10s %10s | %12d %12.0f | %.1e J, %.1e'
            % (kb, zeta, start, '%.0f' % r['t_15mm'] if r['t_15mm'] else 'never', '%.0f' % r['t_100mm'] if r['t_100mm'] else 'never',
               m, CIRC / m / 1e3, r['e_resid'][-1], r['l_change'][-1] / abs(r['l0'])))
    log('')
    log('For scale: the formula for an exactly held gap gives a growth of %.4f /s at 494 km and %.4f /s at 124 km.'
        % (rigid_gap_rate(2 * math.pi / 494e3, t=682.93e9), rigid_gap_rate(2 * math.pi / 124e3, t=682.93e9)))
    log.close()


def part_d1():
    """Patterns of pull along the casing near the load (Part D.1): the statics of the running
    cable and of the casing's truss (formulas derived in the report), and two checks by simulation."""
    log = Log('partD1_patterns.txt')
    p_eff = M_CABLE * V_REL**2 - 682.93e9
    log("Part D, step 1: patterns of pull near the load. The spacecraft, %.1f MN on %.0f m." % (F_SHIP / 1e6, A_SHIP))
    log("Formulas (derived in the report): the cable's path bends as  d2y/dx2 = -f / (m v^2 - T),  f the bearing's push on it;")
    log("the casing's truss bends as  EI d4y/dx4 = f - w,  w the load.  m v^2 - T = %.1f GN." % (p_eff / 1e9))
    log("The casing is not held by anything else, so the pattern must give the same total push as the load and at the same place")
    log("(no net force and no net turning moment on the casing). Past the pattern the cable's path is therefore the same straight")
    log("line whatever the pattern: turned by F / (m v^2 - T) = %.3f microradians about the middle of the load." % (1e6 * F_SHIP / p_eff))
    log("")
    ei = 2e12
    dx = 1.0
    x = np.arange(-6000.0, 6000.0 + dx, dx)
    w = np.where(np.abs(x) <= A_SHIP / 2, F_SHIP / A_SHIP, 0.0)
    w *= F_SHIP / (w.sum() * dx)

    def analyse(name, f):
        f = f * F_SHIP / (f.sum() * dx)
        slope = -np.cumsum(f) * dx / p_eff
        yc = np.cumsum(slope) * dx
        after = slope[-1] * x
        dev = np.abs(yc - np.minimum(0.0, after)).max()
        q = f - w
        shear = np.cumsum(q) * dx
        mom = np.cumsum(shear) * dx
        th = np.cumsum(mom) * dx / ei
        yk = np.cumsum(th) * dx
        sel = np.abs(q) > 0
        if sel.any():
            i0, i1 = np.nonzero(sel)[0][[0, -1]]
            line = yk[i0] + (yk[i1] - yk[i0]) * (x - x[i0]) / max(x[i1] - x[i0], dx)
            bend = np.abs((yk - line)[i0:i1 + 1]).max()
        else:
            bend = 0.0
        log("%-42s | push on bearing %7.1f to %6.1f kN/m | truss moment %8.2e N m, chords %7.1f MN at 10 m depth | truss bends %9.2f mm (EI for 15 mm: %.1e N m2) | cable turn %.3f urad, largest bow from its two straight lines %.3f mm"
            % (name, (f.min() + 95020.0) / 1e3, (f.max() + 95020.0) / 1e3, np.abs(mom).max(), np.abs(mom).max() / 10.0 / 1e6, 1e3 * bend, ei * bend / 0.015,
               -1e6 * slope[-1], 1e3 * dev))
        return f

    def box(lo, hi):
        return ((x >= lo) & (x <= hi)).astype(float)
    log("(the push on the bearing includes the casing's own 95.0 kN/m; the support tracks' cap is 491 kN/m, the pair of load compensation")
    log(" tracks adds up to 574 kN/m more, the pair of lift compensation tracks can take up to 574 kN/m off; truss EI = 2e12 N m2, ASSUMED)")
    analyse('support right under the load', box(-62, 62))
    analyse('spread evenly over 250 m', box(-125, 125))
    analyse('spread evenly over 500 m', box(-250, 250))
    analyse('spread evenly over 1 km', box(-500, 500))
    analyse('spread evenly over 2 km', box(-1000, 1000))
    q_up = 200e3
    for l_side in (250.0, 500.0):
        up = q_up * (box(-62 - l_side, -62.5) + box(62.5, 62 + l_side))
        tot_up = up.sum() * dx
        f = box(-62, 62) * (F_SHIP + tot_up) / (box(-62, 62).sum() * dx) - up
        analyse('up-pull 200 kN/m, %.0f m ahead and behind' % l_side, f)
    log("")
    log("Every pattern leaves the same turn. Spreading lowers the push on the bearing and costs truss: the moment grows with the")
    log("length, and the truss's own bending opens and closes the gap. An up-pull ahead and behind asks the middle to carry more,")
    log("bends the truss more, and changes nothing past the pattern.")
    log("")
    log("The turn itself was simulated in Part A, step 2 (5.335 microradians at 8,847 m/s). The truss figures here are from the")
    log("formulas only; they were not simulated.")
    log.close()


# =====================================================================================
# Parts C and D: the factory on the held ring
# =====================================================================================
def held(**kw):
    """The arrangement of Part D.4 that keeps the ring's shape: the following law in the
    bearing, vertical lines with spools at 48 stations for the long shapes, and the LIMs
    holding the casing in its place along the ring."""
    law = dict(k=3e4, gam=1.5, tau=3.0, lf=2e5, n_low=17, gam_low=1.0, ti=5e3, t2=600.0)
    law.update(kw.pop('law', {}))
    par = dict(setup='ring', law=law,
               vertical_lines=dict(k=2.0, modes=20, c_ride=100.0, stations=48),
               lim_hold=dict(k=0.1, c=69.0), n=720, dt=0.08, watch='held', final='shape', nmax=40, gap_stop=1.0)
    par.update(kw)
    return par


def report_ring_run(log, name, r):
    t = r['t']
    par = r['par']
    g = r['gap']
    ex = r['extra']
    last = t > t[-1] - 6 * 3600.0
    log('  %s' % name)
    log('     ran %.2f days%s. Gap error: largest ever %.1f mm, largest in the last 6 h %.2f mm.'
        % (t[-1] / 86400.0, '' if t[-1] > 0.99 * par['t_end'] else ' (STOPPED: gap error over %.1f m)' % par.get('gap_stop', 1.0),
           1e3 * g.max(), 1e3 * g[last].max()))
    c = r['casing']
    log('     casing shapes at the end (m): mean radius %+.3f, off-center %.3f, oval %.3f, 3: %.3f, 6: %.3f, 12: %.3f, 24: %.4f, 40: %.4f'
        % (c[-1, 0], c[-1, 1], c[-1, 2], c[-1, 3], c[-1, 6], c[-1, 12], c[-1, 24], c[-1, 40]))
    log('     the same over the last 6 h, smallest to largest: off-center %.3f to %.3f, oval %.3f to %.3f, 6: %.3f to %.3f'
        % (c[last, 1].min(), c[last, 1].max(), c[last, 2].min(), c[last, 2].max(), c[last, 6].min(), c[last, 6].max()))
    tn = r['ten']
    log('     tension: start %.3f GN, end %.3f GN (change %+.1f MN); along the ring at the end %.3f to %.3f GN'
        % (r['tension0'] / 1e9, tn[-1, 0] / 1e9, (tn[-1, 0] - r['tension0']) / 1e6, tn[-1, 1] / 1e9, tn[-1, 2] / 1e9))
    if ex.size:
        log('     line stations: largest change of pull %.2f MN (last 6 h %.2f MN); LIMs: largest %.3f N/m (last 6 h %.3f); casing slide: largest %.1f m'
            % (ex[:, 0].max() / 1e6, ex[last, 0].max() / 1e6, ex[:, 1].max(), ex[last, 1].max(), ex[:, 2].max()))
    log('     energy left over after the work of the bearing, the lines and the loads: %.2e J (the ring holds %.2e J); angular momentum change %.1e of the whole'
        % (r['e_resid'][-1], abs(r['e0']), r['l_change'][-1] / abs(r['l0'])))


def part_c(quick=False):
    import pickle
    log = Log('partC_factory_on_held_ring.txt')
    days = 0.25 if quick else 3.0
    t_end = days * 86400.0
    rec = 300.0
    t_on = 3600.0
    ramp = 24 * 3600.0 if not quick else 3600.0
    ship, station, heavy = 5.0e6, 8.0e6, 8.8e6
    cases = [
        ('one spacecraft (39.6 MN), put on over a day', held(loads=[(90.0, ship)], schedule='ramp', ramp=ramp, t_on=t_on)),
        ('one spacecraft, put on at once', held(loads=[(90.0, ship)], schedule='ramp', ramp=0.0, t_on=t_on)),
        ('one station of 20,000 kg/m over 1 km (63.3 MN), over a day', held(loads=[(90.0, station)], schedule='ramp', ramp=ramp, t_on=t_on)),
        ('one station of 100,000 kg/m over 100 m (69.7 MN), over a day', held(loads=[(90.0, heavy)], schedule='ramp', ramp=ramp, t_on=t_on)),
        ('six spacecraft at even places, over a day', held(loads=[(30.0 + 60.0 * i, ship) for i in range(6)], schedule='ramp', ramp=ramp, t_on=t_on)),
        ('one spacecraft and an equal counterweight opposite, over a day', held(loads=[(90.0, ship), (270.0, ship)], schedule='ramp', ramp=ramp, t_on=t_on)),
        ('one spacecraft, the faster cable (8,480 m/s, casing follows fully), over a day',
         held(loads=[(90.0, ship)], schedule='ramp', ramp=ramp, t_on=t_on, v_cable=8480.0, law=dict(gam=1.0))),
    ]
    for _, p in cases:
        p['t_end'] = t_end
        p['rec'] = rec
    log('Part C: the factory on the held ring (the arrangement of Part D.4), %d masses in each body, step %.2f s, %.2f days.' % (720, 0.08, days))
    log('The load is mass on one casing mass (62 km of casing); the bearing is told of it (its commanded support rises with the load).')
    log('')
    with Pool(7) as pool:
        res = pool.map(ring_case, [p for _, p in cases], chunksize=1)
    for (name, _), r in zip(cases, res):
        report_ring_run(log, name, r)
        log('')
    with open(os.path.join(LOGS, 'partC_results.pkl'), 'wb') as f:
        pickle.dump([(n, r) for (n, _), r in zip(cases, res)], f)
    log.close()


def part_d4():
    """What makes the ring keep its shape: the growth of each shape, tool by tool."""
    log = Log('partD4_what_holds_the_shape.txt')
    h = held()
    law = dict(h['law'], ti=None)
    law_all = dict(law, n_low=1)
    modes = (1, 2, 3, 4, 6, 8, 10, 12, 16, 20, 24, 32, 40)
    log('Part D, step 4: the growth of each shape of the ring (1 = off-center, 2 = oval, ...), one tool added at a time.')
    log('Each run starts with every shape from 1 to 40 present at 0.1 mm and lasts 3 h; 720 masses in each body.')
    log('')
    cases = [
        dict(name='spring bearing 1e4 N/m2 alone', kb=1e4, dt=0.2, setup=None),
        dict(name='following law alone', law=law_all),
        dict(name='law + lines, brake fixed to the ground', law=law_all, vertical_lines=dict(k=1.0, c=240.0)),
        dict(name='law + lines, no brake', law=law_all, vertical_lines=dict(k=1.0, modes=16)),
        dict(name='law + lines with the riding brake', law=law_all, vertical_lines=dict(k=1.0, modes=16, c_ride=100.0)),
        dict(name='the held ring: law + lines + LIM hold', law=law, vertical_lines=h['vertical_lines'], lim_hold=h['lim_hold']),
        dict(name='held ring with the faster cable (8,480 m/s)', law=dict(law, gam=1.0), vertical_lines=h['vertical_lines'], lim_hold=h['lim_hold'], v_cable=8480.0),
    ]
    res = mode_scan(cases, t_end=10800.0, modes=modes, log=log)
    out = {c['name']: [mode_rates(r, modes)[m] for m in modes] for c, r in zip(cases, res)}
    with open(os.path.join(LOGS, 'partD4_rates.json'), 'w') as f:
        json.dump(dict(modes=modes, rates=out, t_end=[float(r['t'][-1]) for r in res]), f)
    log.close()


def figures():
    """The figures of the report that are made from saved results."""
    import pickle
    plt = plt_setup()
    # ---- what holds the shape
    pj = os.path.join(LOGS, 'partD4_rates.json')
    if os.path.exists(pj):
        d = json.load(open(pj))
        modes = d['modes']
        fig, ax = plt.subplots(figsize=(13, 7.5))
        for name, style in (('following law alone', 'o-'), ('law + lines, no brake', 's--'), ('the held ring: law + lines + LIM hold', 'D-')):
            if name in d['rates']:
                ax.plot(range(len(modes)), [1e3 * r for r in d['rates'][name]], style, ms=9, label=name)
        ax.axhline(0.0, color='k', lw=1)
        ax.set_xticks(range(len(modes)))
        ax.set_xticklabels([str(m) for m in modes])
        ax.set_xlabel('shape of the ring (1 = off-center, 2 = oval, 3 = three-cornered, ...)')
        ax.set_ylabel('growth, per 1,000 s (below zero: the shape dies away)')
        ax.set_title('Which shapes of the ring grow, and what stops them')
        ax.legend()
        ax.grid(alpha=0.3)
        fig.tight_layout()
        fig.savefig(os.path.join(FIGS, 'figD4_what_holds_the_shape.png'))
    # ---- the factory on the held ring
    pc = os.path.join(LOGS, 'partC_results.pkl')
    if os.path.exists(pc):
        res = pickle.load(open(pc, 'rb'))
        fig, axs = plt.subplots(2, 1, figsize=(13, 11))
        ax = axs[0]
        for (name, r), lab in zip(res[:1] + res[4:5], ('one spacecraft', 'six spacecraft at even places')):
            f = r['final']
            ax.plot(np.degrees(f['ang']), f['u_casing'], label=lab)
        ax.set_xlim(0, 360)
        ax.set_xlabel('place around the ring, degrees (the single spacecraft stands at 90)')
        ax.set_ylabel('casing radius less 7,078,137 m, in m')
        ax.set_title('The ring with the load on it, after 3 days')
        ax.legend()
        ax.grid(alpha=0.3)
        ax = axs[1]
        for (name, r), lab in zip(res[:2], ('put on over a day', 'put on at once')):
            ax.plot(r['t'] / 3600.0, r['casing'][:, 1], label='off-center, ' + lab)
            ax.plot(r['t'] / 3600.0, r['casing'][:, 2], '--', label='oval, ' + lab)
        ax.set_xlabel('time, hours')
        ax.set_ylabel('size of the shape, m')
        ax.set_title('One spacecraft: how the ring takes up its new shape')
        ax.legend(ncol=2)
        ax.grid(alpha=0.3)
        fig.tight_layout()
        fig.savefig(os.path.join(FIGS, 'figC_factory_on_the_ring.png'))


if __name__ == '__main__':
    cmd = sys.argv[1] if len(sys.argv) > 1 else ''
    quick = '--quick' in sys.argv
    if cmd == 'A12':
        part_a12(quick)
    elif cmd == 'A3':
        part_a3(quick)
    elif cmd == 'B1':
        part_b1()
    elif cmd == 'scan1':
        L15 = dict(k=3e4, gam=1.5, tau=3.0, lf=2e5, n_low=1, gam_low=1.0)
        L15t = dict(k=3e4, gam=1.5, tau=10.0, lf=2e5, n_low=1, gam_low=1.0)
        mode_scan([
            dict(name='lines all around k=1 c=0, shapes<=16', law=L15, vertical_lines=dict(k=1.0, c=0.0, modes=16)),
            dict(name='lines all around k=2 c=0, shapes<=16', law=L15, vertical_lines=dict(k=2.0, c=0.0, modes=16)),
            dict(name='lines all around k=1 c=0, all shapes', law=L15, vertical_lines=dict(k=1.0, c=0.0)),
            dict(name='lines all around k=1 c=20, shapes<=16', law=L15, vertical_lines=dict(k=1.0, c=20.0, modes=16)),
            dict(name='tau=10; lines k=1 c=0, shapes<=16', law=L15t, vertical_lines=dict(k=1.0, c=0.0, modes=16)),
            dict(name='48 stations k=1 c=0, shapes<=16', law=L15, vertical_lines=dict(k=1.0, c=0.0, modes=16, stations=48)),
            dict(name='lines k=4 c=0, shapes<=16', law=L15, vertical_lines=dict(k=4.0, c=0.0, modes=16)),
        ])
    elif cmd == 'scan2':
        L15 = dict(k=3e4, gam=1.5, tau=3.0, lf=2e5, n_low=1, gam_low=1.0)
        L15s = dict(k=1e4, gam=1.5, tau=10.0, lf=2e5, n_low=1, gam_low=1.0)
        L10 = dict(k=3e4, gam=1.0, tau=3.0, lf=2e5)
        VL = dict(k=1.0, c=0.0, modes=16)
        mode_scan([
            dict(name='K=1e4 tau=10; lines k=1', law=L15s, vertical_lines=VL),
            dict(name='lines k=1 + LIM brake 0.02', law=L15, vertical_lines=VL, lim_damp=0.02),
            dict(name='lines k=1 + LIM brake 0.5', law=L15, vertical_lines=VL, lim_damp=0.5),
            dict(name='lines k=1, joints carry', law=L15, vertical_lines=VL, joints='carry'),
            dict(name='lines k=0.7', law=L15, vertical_lines=dict(k=0.7, c=0.0, modes=16)),
            dict(name='lines k=1.4', law=L15, vertical_lines=dict(k=1.4, c=0.0, modes=16)),
            dict(name='fast cable 8480 gam=1, lines k=1', law=L10, v_cable=8480.0, vertical_lines=VL),
        ], t_end=10800.0)
    elif cmd == 'scan3':
        L15 = dict(k=3e4, gam=1.5, tau=3.0, lf=2e5, n_low=1, gam_low=1.0)
        L10 = dict(k=3e4, gam=1.0, tau=3.0, lf=2e5)
        mode_scan([
            dict(name='lines k=1, riding brake 20', law=L15, vertical_lines=dict(k=1.0, modes=16, c_ride=20.0)),
            dict(name='lines k=1, riding brake 100', law=L15, vertical_lines=dict(k=1.0, modes=16, c_ride=100.0)),
            dict(name='lines k=1, riding brake 300', law=L15, vertical_lines=dict(k=1.0, modes=16, c_ride=300.0)),
            dict(name='lines k=0, riding brake 100', law=L15, vertical_lines=dict(k=0.0, modes=16, c_ride=100.0)),
            dict(name='lines k=0.5, riding brake 100', law=L15, vertical_lines=dict(k=0.5, modes=16, c_ride=100.0)),
            dict(name='48 stations k=1, riding brake 100', law=L15, vertical_lines=dict(k=1.0, modes=16, c_ride=100.0, stations=48)),
            dict(name='fast cable, lines k=1, riding brake 100', law=L10, v_cable=8480.0, vertical_lines=dict(k=1.0, modes=16, c_ride=100.0)),
        ], t_end=10800.0)
    elif cmd == 'scan4':
        L15 = dict(k=3e4, gam=1.5, tau=3.0, lf=2e5, n_low=1, gam_low=1.0)
        L10 = dict(k=3e4, gam=1.0, tau=3.0, lf=2e5)
        VL = dict(k=1.0, modes=16, c_ride=100.0)
        mode_scan([
            dict(name='lines + LIM hold k=0.01', law=L15, vertical_lines=VL, lim_hold=dict(k=0.01, c=22.0)),
            dict(name='lines + LIM hold k=0.1', law=L15, vertical_lines=VL, lim_hold=dict(k=0.1, c=69.0)),
            dict(name='lines + LIM hold k=1', law=L15, vertical_lines=VL, lim_hold=dict(k=1.0, c=220.0)),
            dict(name='lines, joints carry', law=L15, vertical_lines=VL, joints='carry'),
            dict(name='lines, joints carry + LIM hold 0.1', law=L15, vertical_lines=VL, joints='carry', lim_hold=dict(k=0.1, c=69.0)),
            dict(name='lines k=2 + LIM hold k=0.1', law=L15, vertical_lines=dict(k=2.0, modes=16, c_ride=100.0), lim_hold=dict(k=0.1, c=69.0)),
            dict(name='fast cable, lines + LIM hold 0.1', law=L10, v_cable=8480.0, vertical_lines=VL, lim_hold=dict(k=0.1, c=69.0)),
        ], t_end=10800.0)
    elif cmd == 'scan5':
        def L(**kw):
            d = dict(k=3e4, gam=1.5, tau=3.0, lf=2e5, n_low=1, gam_low=1.0)
            d.update(kw)
            return d
        VL = dict(k=1.0, modes=16, c_ride=100.0)
        VLs = dict(k=1.0, modes=16, c_ride=100.0, stations=48)
        VL2 = dict(k=2.0, modes=24, c_ride=100.0)
        LH = dict(k=0.1, c=69.0)
        mode_scan([
            dict(name='held ring, gap return 20000 s', law=L(ti=2e4, t2=600.0), vertical_lines=VL, lim_hold=LH),
            dict(name='held ring, gap return 5000 s', law=L(ti=5e3, t2=600.0), vertical_lines=VL, lim_hold=LH),
            dict(name='gam=1 below shape 17, lines k=2 to 24', law=L(n_low=17), vertical_lines=VL2, lim_hold=LH),
            dict(name='same, gap return 20000 s', law=L(n_low=17, ti=2e4, t2=600.0), vertical_lines=VL2, lim_hold=LH),
            dict(name='fast cable gam=1, gap return 20000 s', law=L(gam=1.0, ti=2e4, t2=600.0), v_cable=8480.0, vertical_lines=VL, lim_hold=LH),
            dict(name='held ring, 48 stations, gap return 2e4', law=L(ti=2e4, t2=600.0), vertical_lines=VLs, lim_hold=LH),
            dict(name='held ring, twice the masses', law=L(), vertical_lines=VL, lim_hold=LH, n=1440),
        ], t_end=10800.0)
    elif cmd == 'C':
        part_c(quick)
    elif cmd == 'scan6':
        h = held()
        mode_scan([
            dict(name='the held ring as used in Part C', law=h['law'], vertical_lines=h['vertical_lines'], lim_hold=h['lim_hold']),
            dict(name='the same with the faster cable, gam=1', law=dict(h['law'], gam=1.0), vertical_lines=h['vertical_lines'], lim_hold=h['lim_hold'], v_cable=8480.0),
            dict(name='the same, twice the masses', law=h['law'], vertical_lines=h['vertical_lines'], lim_hold=h['lim_hold'], n=1440),
            dict(name='the same, half the step', law=h['law'], vertical_lines=h['vertical_lines'], lim_hold=h['lim_hold'], dt=0.04),
        ], t_end=10800.0)
    elif cmd == 'D4':
        part_d4()
    elif cmd == 'figs':
        figures()
    elif cmd == 'B2':
        part_b2(quick)
    elif cmd == 'D1':
        part_d1()
    elif cmd == 'scan0':
        L15 = dict(k=3e4, gam=1.5, tau=3.0, lf=2e5, n_low=1, gam_low=1.0)
        L10 = dict(k=3e4, gam=1.0, tau=3.0, lf=2e5)
        mode_scan([
            dict(name='book ring, law, no hold', law=L15),
            dict(name='law + lines all around k=0.5', law=L15, vertical_lines=dict(k=0.5, c=240.0)),
            dict(name='law + lines all around k=2', law=L15, vertical_lines=dict(k=2.0, c=480.0)),
            dict(name='law + 12 stations k=2', law=L15, vertical_lines=dict(k=2.0, c=480.0, stations=12)),
            dict(name='law + 24 stations k=2', law=L15, vertical_lines=dict(k=2.0, c=480.0, stations=24)),
            dict(name='law + 48 stations k=2', law=L15, vertical_lines=dict(k=2.0, c=480.0, stations=48)),
            dict(name='fast cable 8480, law gam=1, no hold', law=L10, v_cable=8480.0),
        ])
    else:
        print(__doc__)
