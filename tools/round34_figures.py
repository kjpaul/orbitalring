"""Round 34: figures from the saved results of round34_launch.py.

    python tools/round34_figures.py            all figures whose results exist
    python tools/round34_figures.py A C1 F     some of them

Book: Orbital Ring Engineering, Volume I (report only).
"""
from __future__ import annotations

import os
import pickle
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from round32_sim import CIRC  # noqa: E402
import round34_launch as L  # noqa: E402

LOGS, FIGS = L.LOGS, L.FIGS
T0 = L.T0


def plt_setup():
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({'font.size': 15, 'axes.titlesize': 16, 'axes.labelsize': 15, 'legend.fontsize': 12, 'lines.linewidth': 1.8, 'figure.dpi': 110})
    return plt


def load(name):
    path = os.path.join(LOGS, name)
    if not os.path.exists(path):
        return None
    with open(path, 'rb') as f:
        return pickle.load(f)


def marks(ax, r, unit=60.0):
    for x in r['launches']:
        for key, ls in (('t0', ':'), ('t_rel', '--'), ('t_stop', ':')):
            ax.axvline((x[key] - T0) / unit, color='gray', lw=0.8, ls=ls)


def fig_a():
    """Part A: the launch with round 33's references and with the planned movement."""
    res = load('partA_results.pkl')
    if res is None:
        return
    plt = plt_setup()
    fig, ax = plt.subplots(2, 3, figsize=(23, 12))
    cols = ('tab:red', 'tab:blue', 'tab:green', 'tab:orange', 'tab:purple', 'tab:brown')
    labels = ['round 33\'s references (standing shape only)', 'references carry the planned movement', 'the same, lines 40.8 s late',
              'the same, sled 1% heavier than planned', 'the same, 5% heavier', 'the same, launch 1 s late']
    for i, (name, r) in enumerate(res):
        t = (r['t'] - T0) / 60.0
        m = t > -240
        lab = labels[i] if i < len(labels) else name[:40]
        ax[0, 0].semilogy(t[m], np.maximum(1e3 * r['gap_far'][m], 1e-2), color=cols[i % 6], label=lab)
        ax[0, 1].semilogy(t[m], np.maximum(1e3 * r['gap_near'][m], 1e-2), color=cols[i % 6])
        ax[0, 2].semilogy(t[m], np.maximum(r['fl'][m] / 1e6, 1e-3), color=cols[i % 6])
        if i in (0, 1):
            ax[1, 0].plot(t[m], r['modes'][m, 0], color=cols[i], label=lab)
            ax[1, 1].plot(t[m], r['modes'][m, 1], color=cols[i], label='off-center' if i == 1 else None)
            if i == 1:
                ax[1, 0].plot(t[m], r['plan_modes'][m, 0], color='k', lw=0.8, ls='--', label='the plan')
                ax[1, 1].plot(t[m], r['modes'][m, 2], color='tab:cyan', label='oval')
                ax[1, 1].plot(t[m], r['modes'][m, 3], color='tab:olive', label='3 waves')
                ax[1, 1].plot(t[m], r['plan_modes'][m, 1], color='k', lw=0.8, ls='--', label='the plan')
        ax[1, 2].semilogy(t[m], np.maximum(1e3 * r['dep_far'][m], 1e-2), color=cols[i % 6])
    for a in ax[0, :2]:
        a.axhline(15, color='k', lw=1, ls=':')
    ax[0, 2].axhline(11.3, color='k', lw=1, ls=':')
    ax[0, 0].set_title('gap error more than 620 km from the sled, mm')
    ax[0, 1].set_title('gap error within 620 km of the sled (coarse ring), mm')
    ax[0, 2].set_title('largest change of pull at a line station, MN')
    ax[1, 0].set_title('mean radius of the casing, m from the design circle')
    ax[1, 1].set_title('the long shapes of the casing, m')
    ax[1, 2].set_title('casing off its reference, away from the sled, mm')
    for a in ax.ravel():
        a.set_xlabel('minutes from the start of the launch')
        a.grid(alpha=0.3, which='both')
        marks(a, res[1][1])
    ax[1, 1].legend(loc='upper right')
    ax[1, 0].legend(loc='upper left')
    fig.legend(*ax[0, 0].get_legend_handles_labels(), loc='lower center', ncol=3, frameon=False)
    fig.suptitle('Part A: the heavy launch on the ring (dashed line: release; dotted: start and the sled stopped; 15 mm and 11.3 MN)', fontsize=17)
    fig.tight_layout(rect=(0, 0.06, 1, 0.96))
    fig.savefig(os.path.join(FIGS, 'figA_launch_on_the_ring.png'))
    print('wrote figA_launch_on_the_ring.png')
    # the shape around the ring
    r = res[1][1]
    fig, ax = plt.subplots(1, 2, figsize=(20, 7))
    for ts_, col in zip(sorted(r['snaps']), ('k', 'tab:blue', 'tab:green', 'tab:red', 'tab:orange', 'tab:gray')):
        s = r['snaps'][ts_]
        if not s['sled']:
            continue
        nk = s['u'].size
        f, th, v = s['sled'][0]
        x = (th / (2 * np.pi) * nk - 0.5) % nk
        j0 = int(round(x))
        km = (np.arange(nk) - nk // 2) * CIRC / nk / 1e3
        u = np.roll(s['u'], nk // 2 - j0)
        p = np.roll(s['plan'], nk // 2 - j0)
        g = np.roll(s['gap'], nk // 2 - j0)
        lab = '%+.0f min: sled at %.1f km/s, push %+.0f MN' % ((s['t'] - T0) / 60, v / 1e3, f / 1e6)
        ax[0].plot(km, u, color=col, label=lab)
        ax[0].plot(km, p, color=col, lw=0.7, ls='--')
        ax[1].plot(km, 1e3 * g, color=col, label=lab)
    ax[0].set_title('where the casing stands around the ring (dashed: the plan), m')
    ax[1].set_title('gap error around the ring, mm')
    for a in ax:
        a.set_xlabel('km along the ring, ahead of the sled (behind: negative)')
        a.grid(alpha=0.3)
    ax[1].set_ylim(-30, 30)
    ax[0].legend(loc='lower center', fontsize=11)
    fig.suptitle('Part A: the shape that travels with the sled (references carry the planned movement)', fontsize=17)
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    fig.savefig(os.path.join(FIGS, 'figA_shape_with_the_sled.png'))
    print('wrote figA_shape_with_the_sled.png')


def fig_c1():
    """Part C: one line as a chain. The pull at the top and at the ground."""
    res = load('partC1_chain.pkl')
    if res is None:
        return
    plt = plt_setup()
    fig, ax = plt.subplots(1, 3, figsize=(22, 6.5), sharey=True)
    titles = {'a': 'reel at the top, ground end fixed', 'b': 'reel at the top, ground end gives way (a brake)', 'c': 'no reel at the top; reel on the ground, run 40.8 s ahead'}
    for a_, (key, r) in zip(ax, [x for x in res if x[0] in titles]):
        a_.plot(r['t'], r['f_top'] / 1e6, color='tab:blue', label='pull at the top (on the casing)')
        a_.plot(r['t'], r['f_bot'] / 1e6, color='tab:red', label='pull at the ground')
        a_.set_title(titles[key])
        a_.set_xlabel('seconds')
        a_.grid(alpha=0.3)
    ax[0].set_ylabel('change of pull, MN (15 mm line, 1 GPa asked for)')
    ax[0].legend(loc='upper right')
    fig.suptitle('Part C: a 700 km line as a chain of masses and springs (SIM). A pull of 10 s made three ways', fontsize=17)
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    fig.savefig(os.path.join(FIGS, 'figC1_one_line.png'))
    print('wrote figC1_one_line.png')


def series(pkl, name, title, pick=None, labels=None, unit=60.0, xlabel='minutes from the start of the first launch', mean=True):
    res = load(pkl)
    if res is None:
        return
    plt = plt_setup()
    if pick is not None:
        res = [res[i] for i in pick]
    fig, ax = plt.subplots(1, 4 if mean else 3, figsize=(27 if mean else 22, 7))
    cols = ('tab:blue', 'tab:red', 'tab:green', 'tab:orange', 'tab:purple', 'tab:brown', 'tab:olive', 'k')
    hs = []
    for i, (nm, r) in enumerate(res):
        t = (r['t'] - T0) / unit
        m = t > -240 * 60.0 / unit
        lab = labels[i] if labels else nm[:70]
        h, = ax[0].semilogy(t[m], np.maximum(1e3 * r['gap_far'][m], 1e-2), color=cols[i % 8], label=lab)
        hs.append(h)
        ax[1].semilogy(t[m], np.maximum(1e3 * r['gap_near'][m], 1e-2), color=cols[i % 8])
        ax[2].semilogy(t[m], np.maximum(r['fl'][m] / 1e6, 1e-3), color=cols[i % 8])
        if mean:
            ax[3].plot(t[m], r['modes'][m, 0], color=cols[i % 8])
    for a in ax[:2]:
        a.axhline(15, color='k', lw=1, ls=':')
    ax[2].axhline(11.3, color='k', lw=1, ls=':')
    ax[0].set_title('gap error away from the sled and the loads, mm')
    ax[1].set_title('gap error near them (coarse ring), mm')
    ax[2].set_title('largest change of pull at a line station, MN')
    if mean:
        ax[3].set_title('mean radius of the casing, m')
    for a in ax:
        a.set_xlabel(xlabel)
        a.grid(alpha=0.3, which='both')
    fig.legend(handles=hs, loc='lower center', ncol=2 if len(hs) > 3 else len(hs), frameon=False)
    fig.suptitle(title, fontsize=17)
    fig.tight_layout(rect=(0, 0.04 + 0.04 * ((len(hs) + 1) // 2 if len(hs) > 3 else 1), 1, 0.95))
    fig.savefig(os.path.join(FIGS, name))
    print('wrote', name)


def fig_c3():
    series('partC3_results.pkl', 'figC3_zone.png', 'Part C: the launch with lines that pull down in a zone that travels with the sled')


def fig_d2():
    series('partD2_results.pkl', 'figD2_lims.png', 'Part D: the launch with the LIMs slowing the cable')


def fig_f():
    a, b = load('partF_results.pkl'), load('partF_results_brake30.pkl')
    if a is None:
        return
    both = [('brake on the mean radius 100 N s/m2', a[0][1])] + ([('brake 30 N s/m2 (too weak for late lines)', b[0][1])] if b else [])
    with open(os.path.join(LOGS, '_figF_tmp.pkl'), 'wb') as f:
        pickle.dump(both, f)
    series('_figF_tmp.pkl', 'figF_a_day.png', 'Part F: a day with six spacecraft standing and seven heavy launches (lines 40.8 s late)', unit=3600.0, xlabel='hours from the start of the first launch')
    os.remove(os.path.join(LOGS, '_figF_tmp.pkl'))


def fig_b2():
    series('partB2_results.pkl', 'figB2_factories.png', 'Part B: the launch past standing spacecraft', pick=(0, 1, 2, 3))


def fig_l():
    res = load('partL_results.pkl')
    if res is None:
        return
    plt = plt_setup()
    fig, ax = plt.subplots(1, 3, figsize=(22, 6.5))
    cols = ('tab:blue', 'tab:green', 'tab:orange', 'tab:purple', 'tab:red')
    for i, (nm, r) in enumerate(res):
        t = (r['t'] - 9000.0) / 60.0
        m = t > -20
        ax[0].semilogy(t[m], np.maximum(1e3 * r['gap_far'][m], 1e-2), color=cols[i % 5], label=nm[:80])
        ax[1].semilogy(t[m], np.maximum(r['fl'][m] / 1e6, 1e-3), color=cols[i % 5])
        ax[2].plot(t[m], r['modes'][m, 1], color=cols[i % 5])
    ax[0].axhline(15, color='k', lw=1, ls=':')
    ax[0].set_title('gap error away from the load, mm')
    ax[1].set_title('largest change of pull at a line station, MN')
    ax[2].set_title('off-center shape of the casing, m')
    for a in ax:
        a.set_xlabel('minutes from the moment the load starts to come on')
        a.grid(alpha=0.3, which='both')
        a.set_xlim(-20, 240)
    fig.legend(*ax[0].get_legend_handles_labels(), loc='lower center', ncol=2, frameon=False, fontsize=11)
    fig.suptitle('A spacecraft that comes on fast, with its planned movement in the references', fontsize=17)
    fig.tight_layout(rect=(0, 0.14, 1, 0.95))
    fig.savefig(os.path.join(FIGS, 'figL_load_comes_on_fast.png'))
    print('wrote figL_load_comes_on_fast.png')


FIGURES = {'A': fig_a, 'C1': fig_c1, 'C3': fig_c3, 'D2': fig_d2, 'F': fig_f, 'B2': fig_b2, 'L': fig_l}

if __name__ == '__main__':
    for w in (sys.argv[1:] or list(FIGURES)):
        FIGURES[w]()
