"""Round 33: the figures of the report, drawn from the saved results of round33_factory.py.

    python tools/round33_figures.py            every figure whose results are there
    python tools/round33_figures.py A1 C1      only these

Nothing is simulated here.
"""
from __future__ import annotations

import os
import pickle
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
LOGS = os.path.join(os.environ.get('ORBITAL_RING_OUT', os.path.join(ROOT, 'runs')), 'round33_logs')
FIGS = os.path.join(ROOT, 'docs', 'round33_figures')
os.makedirs(FIGS, exist_ok=True)


def plt_setup():
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({'font.size': 15, 'axes.titlesize': 17, 'axes.labelsize': 16,
                         'legend.fontsize': 13, 'lines.linewidth': 2.2, 'figure.dpi': 110})
    return plt


def load(name):
    path = os.path.join(LOGS, name)
    if not os.path.exists(path):
        return None
    with open(path, 'rb') as f:
        return pickle.load(f)


def done(fig, name):
    fig.tight_layout()
    fig.savefig(os.path.join(FIGS, name))
    print('wrote', name)


def fig_a1():
    res = load('partA1_results.pkl')
    if res is None:
        return
    plt = plt_setup()
    d = {n: r for n, r in res}
    ship = 'spacecraft 39.6 MN on 124 m'
    fig, ax = plt.subplots(1, 2, figsize=(17, 6.5))
    for lf, col in ((2e3, 'tab:blue'), (5e3, 'tab:green'), (10e3, 'tab:orange'), (20e3, 'tab:red')):
        r = d[(ship, lf, 'flat')]
        x = (r['xk'] - r['x0']) / 1e3
        m = (x > -30) & (x < 45)
        ax[0].plot(x[m], 1e3 * r['gap'][m], color=col, label='smoothing %g km' % (lf / 1e3))
    xx = np.linspace(0, 45, 50)
    ax[0].plot(xx, 5.3347e-6 * xx * 1e3 * (1 - 1 / 1.5) * 1e3 + 19.5, 'k--', lw=1.4, label='formula R5')
    ax[0].axhspan(-15, 15, color='0.88', zorder=0)
    ax[0].set_title('Reference flat: the gap is lost after the load')
    ax[0].set_xlabel('distance after the load, km (the cable runs to the right)')
    ax[0].set_ylabel('gap error, mm')
    ax[0].legend(loc='upper left')
    ax[0].grid(alpha=0.3)
    for lf, col in ((2e3, 'tab:blue'), (5e3, 'tab:green'), (10e3, 'tab:orange'), (20e3, 'tab:red')):
        r = d[(ship, lf, 'known')]
        x = (r['xk'] - r['x0']) / 1e3
        m = (x > -30) & (x < 45)
        ax[1].plot(x[m], 1e3 * r['gap'][m], color=col, label='known corner, smoothing %g km' % (lf / 1e3))
    for lf, col in ((5e3, 'tab:green'), (20e3, 'tab:red')):
        r = d[(ship, lf, 'follow')]
        x = (r['xk'] - r['x0']) / 1e3
        m = (x > -30) & (x < 45)
        ax[1].plot(x[m], 1e3 * r['gap'][m], color=col, ls=':', label='reference only follows the casing, %g km' % (lf / 1e3))
    ax[1].axhspan(-15, 15, color='0.88', zorder=0)
    ax[1].set_ylim(-17, 17)
    ax[1].set_title('Reference carries the corner: 0.1 mm')
    ax[1].set_xlabel('distance after the load, km')
    ax[1].set_ylabel('gap error, mm')
    ax[1].legend(loc='lower right', fontsize=11)
    ax[1].grid(alpha=0.3)
    fig.suptitle('Part A: gap error along the fine straight stretch, 5,000 t spacecraft on 124 m (grey band: the 15 mm limit)', fontsize=16)
    done(fig, 'figA1_gap_along_the_stretch.png')


def fig_d():
    res = load('partD_results.pkl')
    if res is None:
        return
    plt = plt_setup()
    ahead = [r for r in res if r['par'].get('ahead', True) and r['par'].get('shadow', True)]
    fig, ax = plt.subplots(1, 3, figsize=(22, 6.5))
    r30 = [r for r in ahead if abs(r['V'] - 30e3) < 1][0]
    sn = r30['snap']['mid']
    xr = (sn['xk'] - sn['xc']) / 1e3
    m = (xr > -14) & (xr < 14)
    ax[0].plot(xr[m], 1e3 * sn['gap'][m], color='tab:blue', label='gap change (SIM)')
    ax[0].plot(xr[m], 1e3 * sn['plan'][m], 'k--', lw=1.3, label='planned')
    ax[0].plot(xr[m], 1e3 * (sn['gap'] - sn['plan'])[m], color='tab:red', label='off the plan')
    ax[0].axhspan(-15, 15, color='0.88', zorder=0)
    ax[0].set_title('30 km/s: the gap around the sled')
    ax[0].set_xlabel('km from the spacecraft (sled body to the left, wake to the right)')
    ax[0].set_ylabel('mm')
    ax[0].legend(loc='lower left')
    ax[0].grid(alpha=0.3)
    ax[1].plot(xr[m], 1e3 * (sn['yk'] - sn['gap'])[m], color='tab:green', label='cable')
    ax[1].plot(xr[m], 1e3 * sn['yk'][m], color='tab:orange', ls='--', label='casing')
    ax[1].set_title('30 km/s: the cable does not come back')
    ax[1].set_xlabel('km from the spacecraft')
    ax[1].set_ylabel('movement outward, mm')
    ax[1].legend(loc='upper left')
    ax[1].grid(alpha=0.3)
    for r, col in zip(ahead, ('tab:blue', 'tab:green', 'tab:olive', 'tab:orange', 'tab:red')):
        tt = r['t'] - r['t_pass']
        k = (tt > -0.5 * r['t_pass']) & (tt < 8)
        ax[2].semilogy(tt[k], np.maximum(1e3 * r['goff'][k], 1e-3), color=col, label='%g km/s' % (r['V'] / 1e3))
    ax[2].axhline(15, color='k', lw=1, ls=':')
    ax[2].set_title('Gap error off the plan, largest on the stretch')
    ax[2].set_xlabel('seconds after the sled has left the stretch')
    ax[2].set_ylabel('mm (dotted: 15 mm)')
    ax[2].legend(loc='lower right')
    ax[2].grid(alpha=0.3, which='both')
    fig.suptitle('Part D: one pass of the sled over the fine straight stretch, tracks commanded ahead (grey band: the 15 mm limit)', fontsize=16)
    done(fig, 'figD_sled_pass.png')


def ring_fig(pkl, name, title, pick=None, days=False, labels=None):
    """Left: gap error more than 2 masses away from every load (the whole ring where there
    is no load). Middle: gap error anywhere, which includes the loaded mass of the coarse
    ring. Right: the largest change of pull at a line station. Legend below."""
    res = []
    for one in ((pkl,) if isinstance(pkl, str) else pkl):
        got = load(one)
        if got is None:
            return
        res += [(x[0], x[-1]) for x in got]
    plt = plt_setup()
    if pick is not None:
        res = [res[i] for i in pick]
    fig, ax = plt.subplots(1, 3, figsize=(22, 7.5))
    cols = ('tab:blue', 'tab:red', 'tab:green', 'tab:orange', 'tab:purple', 'tab:brown', 'tab:olive', 'tab:cyan', 'k')
    hs = []
    for i, (nm, r) in enumerate(res):
        t = r['t'] / (86400.0 if days else 3600.0)
        lab = labels[i] if labels else nm
        far = r.get('gap_far')
        if far is None or not np.any(np.asarray(far) > 0):
            far = r['gap']
        ax[0].semilogy(t, np.maximum(1e3 * np.asarray(far), 1e-2), color=cols[i % 9], lw=1.4)
        ax[1].semilogy(t, np.maximum(1e3 * r['gap'], 1e-2), color=cols[i % 9], lw=1.4)
        h, = ax[2].semilogy(t, np.maximum(r['f_lines'] / 1e6, 1e-4), color=cols[i % 9], label=lab, lw=1.4)
        hs.append(h)
    for a in ax[:2]:
        a.axhline(15, color='k', lw=1, ls=':')
    ax[0].set_title('gap error away from the loads, mm')
    ax[1].set_title('gap error anywhere (with the coarse ring\'s loaded mass), mm')
    ax[2].set_title('largest change of pull at a line station, MN')
    ax[2].axhline(11.3, color='k', lw=1, ls=':')
    for a in ax:
        a.set_xlabel('days' if days else 'hours')
        a.grid(alpha=0.3, which='both')
    fig.legend(handles=hs, loc='lower center', ncol=2 if len(hs) > 3 else len(hs), fontsize=12, frameon=False)
    fig.suptitle(title + ' (dotted: 15 mm; 11.3 MN)', fontsize=16)
    fig.tight_layout(rect=(0, 0.03 + 0.04 * ((len(hs) + 1) // 2 if len(hs) > 3 else 1), 1, 0.95))
    fig.savefig(os.path.join(FIGS, name))
    print('wrote', name)


def fig_c1():
    ring_fig('partC1_results.pkl', 'figC1_ring_with_loads.png', 'Parts A.4 and C.1: the ring with one and six spacecraft',
             pick=(0, 1, 2, 3, 4, 7),
             labels=('one spacecraft, the arrangement of round 33', 'six spacecraft, the same', 'one spacecraft, standing shape not worked out ahead',
                     'one spacecraft, lines hold the old circle (round 32)', 'quiet ring, every shape started at 10 mm',
                     'one spacecraft, brake on the whole shape'))


def fig_e():
    ring_fig('partE_results.pkl', 'figE_load_on_and_off.png', 'Part E: one spacecraft put on and taken off', pick=range(5),
             labels=('on and off over 1 minute (gap lost)', 'over 10 minutes', 'over 1 hour', 'over 6 hours', 'over a day'))


def fig_g():
    ring_fig(('partG_results.pkl', 'partG3_results.pkl'), 'figG_thirty_days.png', 'Part G: thirty days', days=True,
             labels=('one spacecraft, step 0.10 s', 'six spacecraft, step 0.10 s (the ripple is the step\'s)',
                     'one spacecraft, lines 40.8 s late, step 0.10 s', 'six spacecraft, step 0.08 s', 'six spacecraft, step 0.05 s'))


def fig_b2():
    res = load('partB2s_results.pkl')
    if res is None:
        return
    plt = plt_setup()
    fig, ax = plt.subplots(1, 3, figsize=(22, 6.5))
    for i, x in enumerate(res):
        nm, r = x[0], x[-1]
        tp = r['topup']
        if tp.size == 0:
            continue
        td = tp[:, 0] / 86400.0
        col = ('tab:blue', 'tab:red')[i % 2]
        ax[0].plot(td, (tp[:, 1] - 6378137.0) / 1e3, color=col, label=nm[:28])
        ax[1].plot(td, tp[:, 3] / 1e9, color=col)
        ax[2].semilogy(r['t'] / 86400.0, np.maximum(1e3 * r['gap'], 1e-3), color=col)
    ax[0].set_ylabel('altitude of the casing, km')
    ax[1].set_ylabel('tension, GN')
    ax[2].set_ylabel('largest gap error, mm')
    ax[2].axhline(15, color='k', lw=1, ls=':')
    for a in ax:
        a.set_xlabel('days (the push is shortened from months to days)')
        a.grid(alpha=0.3, which='both')
    ax[0].legend(loc='lower right', fontsize=12)
    fig.suptitle('Part B: the ring attached and then topped up from the ground (SIM)', fontsize=16)
    done(fig, 'figB2_topping_up.png')


FIGURES = {'A1': fig_a1, 'D': fig_d, 'C1': fig_c1, 'E': fig_e, 'G': fig_g, 'B2': fig_b2}

if __name__ == '__main__':
    which = sys.argv[1:] or list(FIGURES)
    for w in which:
        FIGURES[w]()
