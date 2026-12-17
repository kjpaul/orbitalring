#!/usr/bin/env python3
"""
The table that thrust model 4 reads: the thrust and the plate's heat of one LIM, for the plate and the coil that lim_config.py describes.
Book: Orbital Ring Engineering, Volume I: Chapter 9 (a study; model 1 is the default and does not use this).
Run: python tools/lim_field_table.py                                  the table for lim_config.py as it stands
     python tools/lim_field_table.py N_TURNS=165 W_PLATE=2.2 COIL_WIDTH_IS=outer COIL_END_SPREAD=33      for other settings
     python tools/lim_field_table.py CHECK                            this file's solver against round 49's
Environment: ORBITAL_RING_ALT_KM, ORBITAL_RING_CABLE, ORBITAL_RING_HW_KGM (the ring, through ring_altitude.py)

The table goes to data/lim_field_tables/<name>.json; lim_config.field_case() gives the name and everything the table depends on, and
lim_physics.py refuses a table whose case is not the configuration's.  The method is round 49's (tools/round49_plate.py: the plate
as stacked sheets seen from above, the coils' field taken apart into waves along the ring), docs/round49_derivations_2026-12.md,
V1 to V6, with three things done differently here (docs/round55_derivations_2026-12.md, X1 to X3):

  - the turns of a bundle are laid out evenly along the ring and not heaped in one place (round 49 took the 165 turns as 12 heaps,
    and with the ends spread that left a staircase of 12 steps in the field, each of which drags on the plate);
  - a site on its own (SITES_PHASE "own") is one LIM alone on a long plate: with phases that have nothing to do with each other,
    what one site leaves in the plate helps the next one as often as it hinders it, and the mean is that of a LIM alone;
  - the plate's currents are worked out at 320 wave numbers and read between them in a straight line.
"""
import json
import math
import os
import sys
import time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT); sys.path.insert(0, os.path.join(ROOT, 'tools'))
import numpy as np
from round49_plate import Sheets, Coil

TABLES = os.path.join(ROOT, 'data', 'lim_field_tables')
KMAX = 16.0             # 1/m, the shortest wave kept is 0.39 m long
N_NODES = 320           # wave numbers at which the plate is solved
N_RUNGS = 48            # times onto which the plate's modes are sorted
N_BUNDLES = 12          # bundles of turns across the width of the winding
LAMBDA_OWN = 6000.0     # m, the length of plate that a LIM on its own has to itself
CUT = dict(ny=24, nz=8, y1=0.01, z1=0.005)      # round 49's cut of a plate 1.2 m wide; a wider one gets more cells across (sheets_of)


def sheets_of(case, cut=None):
    cut = cut or dict(CUT, ny=2 * max(12, math.ceil(12 * case['w_plate'] / 1.2 - 1e-9)))      # 24 cells on 2.4 m are too coarse for the shortest waves
    return Sheets(case['w_plate'], case['t_plate'], case['rho_293K'], cut['ny'], cut['nz'], cut['y1'], cut['z1'])


class LimField:
    """One LIM of a case (the dictionary of lim_config.field_case()).  site(v, v_slip, s) gives the thrust (N) and the heat in its plate (W)
    for 1 A in the coils: the plate at v past the casing, the wave ahead of it by v_slip, s = resistivity of the plate / its value at 293 K."""

    def __init__(self, case, sheets=None, n_b=N_BUNDLES, nodes=N_NODES, phases=None):
        c = self.case = case
        sh = self.sh = sheets or sheets_of(case)
        tau_p, n_p, S = c['tau_p'], c['pitch_count'], c['lim_spacing']
        self.k0 = math.pi / tau_p
        # ---- the waves
        if phases is not None:                                           # a row of sites with the phases given (rad), for checks
            n_sites = len(phases); Lam = n_sites * S
        elif c['sites'] == 'own':
            Lam, n_sites = LAMBDA_OWN, 1
        else:
            for n_sites in range(1, 41):
                x = n_sites * S / (2 * tau_p)
                if abs(x - round(x)) < 1e-9:
                    break
            else:
                raise SystemExit('the sites in step: no whole number of waves in 40 sites')
            Lam = n_sites * S
        n = np.arange(1, int(KMAX * Lam / (2 * math.pi)) + 1)
        k = np.concatenate([n, -n]) * 2 * math.pi / Lam
        site = sum(np.exp(1j * (k * m * S + (phases[m] if phases is not None else -self.k0 * m * S))) for m in range(n_sites)) + 0j
        keep_k = np.abs(site) > 1e-9 * n_sites
        k, site = k[keep_k], site[keep_k] * np.ones(int(keep_k.sum()))
        self.k = k; self.per_lim = Lam / n_sites                        # from a mean over the plate's length to one LIM
        # ---- the coils: turn x from -1 (inner) to +1 (outer), its half-width a and its ends e farther out than the mean turn's
        x = (np.arange(n_b) + 0.5) / n_b * 2 - 1
        sheet, spread = c['sheet'], max(c['end_spread'], c['sheet'])
        self.a = c['w_mean_turn'] / 2 + x * sheet / 2
        e = x * spread / 2
        nc = 3 * n_p; full = int(math.floor(nc + 1e-9))
        taper = np.array([1.0] * full + ([nc - full] if nc - full > 1e-6 else []))
        j = np.arange(len(taper))
        row = np.exp(1j * np.outer(k, j * tau_p / 3)) @ (taper * np.exp(-1j * j * math.pi / 3))
        ln = tau_p + 2 * e
        amp = (site * row * np.exp(1j * k * tau_p / 2))[:, None] * ln * np.sinc(np.outer(k, ln) / (2 * math.pi)) / Lam * (c['n_turns'] / n_b)
        amp *= np.sinc(k * spread / n_b / (2 * math.pi))[:, None]        # the turns of a bundle laid out evenly over spread / n_b
        self.amp = amp
        # ---- the plate at the nodes
        ak = np.abs(k)
        kn = np.geomspace(ak.min() * 0.999, ak.max() * 1.001, nodes); self.kn = kn
        tau, proj = self._nodes(kn)
        if tau.min() <= 0:
            raise SystemExit('the plate is cut too coarsely for the shortest waves (a current with a time below zero)')
        i = np.clip(np.searchsorted(kn, ak) - 1, 0, nodes - 2)
        t = np.log(ak / kn[i]) / np.log(kn[i + 1] / kn[i])
        # every mode's drive goes to two rungs of a ladder of times, so that its answer to a slow field (c2) and to a fast one (c2 / tau^2) both stay exact
        lad = np.geomspace(tau.min() * 0.999, tau.max() * 1.001, N_RUNGS); g = 1.0 / lad ** 2
        m = np.clip(np.searchsorted(lad, tau) - 1, 0, N_RUNGS - 2)
        wl = (1.0 / tau ** 2 - g[m + 1]) / (g[m] - g[m + 1])
        c2 = np.zeros(len(k) * N_RUNGS); at = np.arange(len(k))[:, None] * N_RUNGS
        for ii, w in ((i, 1 - t), (i + 1, t)):
            q = np.abs(np.einsum('kms,ks->km', proj[ii], amp)) ** 2 * w[:, None]
            for rung, part in ((m[ii], q * wl[ii]), (m[ii] + 1, q * (1 - wl[ii]))):
                c2 += np.bincount((at + rung).ravel(), part.ravel(), minlength=len(c2))
        self.c2, self.ts, self.kk = c2.reshape(len(k), N_RUNGS).astype(np.float32), lad, k

    def _nodes(self, kn):
        """the plate's times and its modes' hold on the turns at each node, kept on the sheets for the next coil of the same widths"""
        key = (round(float(kn[0]), 12), round(float(kn[-1]), 12), len(kn))
        st = self.sh.__dict__.setdefault('_nodes55', {})
        if key not in st:
            st[key] = dict(modes=[self.sh.modes(q) for q in kn], proj={})
        g = st[key]; ak = tuple(np.round(self.a, 9)) + (self.case['gap'],)
        if ak not in g['proj']:
            g['proj'][ak] = np.array([V.T @ Coil.flux(self.sh, q, self.a, self.case['gap']) for q, (_, V) in zip(kn, g['modes'])])
        return np.array([m[0] for m in g['modes']]), g['proj'][ak]

    def site(self, v, v_slip, s=1.0):
        w = self.k0 * (v + v_slip)
        wp = w - self.kk * v
        w2 = (wp * wp)[:, None].astype(np.float32)
        t2 = ((self.ts / s) ** 2).astype(np.float32); q = np.empty(len(wp))
        for a in range(0, len(wp), 2048):                               # in pieces that fit in the processor's cache
            b = slice(a, a + 2048)
            q[b] = np.einsum('km,km->k', self.c2[b], 1.0 / (1.0 + w2[b] * t2))
        pk = 0.5 / s * wp * wp * q
        f = np.divide(pk * self.kk, wp, out=np.zeros_like(pk), where=np.abs(wp) > 1e-12)
        return float(f.sum()) * self.per_lim, float(pk.sum()) * self.per_lim

    def field_across(self, y, z):
        """The size of the travelling wave (T, for 1 A) at the places y across the plate, z from the coil, for an endless LIM: 1.5 times the
        first wave of one phase (round 49, Part A4)."""
        from round49_plate import bz_of_loop
        b = sum(bz_of_loop(self.k0, np.asarray(y, float), z, a) for a in self.a) / len(self.a) * self.case['n_turns']
        return 1.5 * 4 / math.pi * b


def grids(case):
    """speeds and slip speeds of the table: the resistivity's rule of scaling reads it at up to 1.45 times the speeds of a run (a plate at 70 K)
    and down to 0.75 times (a plate at 570 K)"""
    v = np.concatenate([[0.0], np.geomspace(0.05, 1.35e4, 110)])
    s = np.geomspace(0.7 * case['v_slip_min'], 1.45 * case['v_slip_max'], int(round(math.log(1.45 * case['v_slip_max'] / (0.7 * case['v_slip_min'])) / 0.13)) + 1)
    return v, s


def path_of(case):
    return os.path.join(TABLES, case['name'] + '.json')


def make(case, field=None, log=print):
    """makes the table of a case if it is not there; returns its path"""
    p = path_of(case)
    if os.path.exists(p) and json.load(open(p))['case'] == case:
        return p
    t0 = time.time(); os.makedirs(TABLES, exist_ok=True)
    f = field or LimField(case)
    v, s = grids(case)
    T = np.array([[f.site(a, b) for b in s] for a in v])
    if not np.isfinite(T).all():
        raise SystemExit('the table has places with no number in them')
    r6 = lambda A: [[float('%.6g' % x) for x in row] for row in A]
    with open(p + '.part', 'w') as fh:
        json.dump(dict(what='thrust (N) and heat in the plate (W) of one LIM for 1 A in its coils; rows: the plate\'s speed past the casing v (m/s), columns: the slip speed vs (m/s); '
                            'plate at 293 K; made by tools/lim_field_table.py', case=case, v=[float(x) for x in v], vs=[float(x) for x in s], F=r6(T[:, :, 0]), H=r6(T[:, :, 1])), fh)
    os.replace(p + '.part', p)
    log('table %s: %.0f s' % (case['name'], time.time() - t0), flush=True)
    return p


def case_for(**over):
    """the case of lim_config.py with the settings `over`; lim_config is put back as it was"""
    import lim_config as cfg
    old = {k: getattr(cfg, k) for k in over}
    cfg.configure(**over)
    try:
        return cfg.field_case()
    finally:
        cfg.configure(**old)


def check():
    """this file's solver against round 49's (its 165 turns in 48 heaps, every wave solved for itself)"""
    import round49_lim_check as r
    out = []
    for spread, wave in ((0.0, 'sharp'), (100 / 3.0, 'spread')):
        c = case_for(N_TURNS=165, COIL_END_SPREAD=spread, SITES_PHASE='step')
        f = LimField(c); sh = sheets_of(c)
        for nb in (12, 48):
            st = r.stator_of(r.case(mat='tial', wave=wave), sh, n_b=nb)
            for v in (3.0, 30.0, 1000.0, 8847.0):
                for s in (36.7, 200.0):
                    a, b = st.site(v, s, 1.0, 104.8), [z * 104.8 ** 2 for z in f.site(v, s)]
                    print('%-7s round 49 with %2d heaps | v %6.0f slip %5.1f | %8.1f N %7.1f kW | here %8.1f N %7.1f kW' % (wave, nb, v, s, a[0], a[1] / 1e3, b[0], b[1] / 1e3), flush=True)


if __name__ == '__main__':
    a = sys.argv[1:]
    if a and a[0] == 'CHECK':
        check()
    else:
        import lim_config as cfg
        over = {}
        for x in a:
            k, v = x.split('=', 1)
            old = getattr(cfg, k)
            over[k] = v if isinstance(old, str) else type(old)(float(v))
        print(make(case_for(**over)))
