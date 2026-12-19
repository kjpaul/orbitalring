#!/usr/bin/env python3
"""
Round 56: thrust model 4's field calculation with the things a search over the ring's LIMs needs and tools/lim_field_table.py has no place for.
Book: Orbital Ring Engineering, Volume I: Chapter 9 (a study; model 1 stays the default, the book is not edited).
Run: imported by tools/round56_lim.py; python tools/round56_field.py runs its checks (to runs/round56_logs/check_field56.txt)

The method is round 49's and round 55's unchanged (tools/round49_plate.py, tools/lim_field_table.py; docs/round55_derivations_2026-12.md,
X1 to X5): the plate as stacked sheets seen from above, the coils' field taken apart into waves along the ring.  A case is the dictionary
of lim_config.field_case() with any of these further keys (docs/round56_derivations_2026-12.md, Y2 to Y5):

  end_drop   m; the ends of every turn are bent away from the plate by this much before they cross over ("turned down")
  chord      the length of a coil as a share of the pole pitch (1: a full-pitch coil; 5/6 or 2/3: a short-pitched winding in two layers)
  grade      weights of the first coils of a LIM, mirrored at its other end ((0.5,): the end coils have half the turns, or half the current)
  strips     the plate is slit ALONG the ring into this many strips of equal width, with no current from one strip to the next
  across     m; the plate is slit ACROSS the ring into strips this long along the ring (a row of separate bars), see Across below

With none of them the class Field56 is lim_field_table.LimField to the last digit (the check).
"""
import json
import math
import os
import sys
import time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT); sys.path.insert(0, os.path.join(ROOT, 'tools'))
import numpy as np
from scipy.special import k0 as K0
from round49_plate import Sheets, Coil, MU0, bz_of_loop
import lim_field_table as L

EXTRA = dict(end_drop=0.0, chord=1.0, grade=(), strips=1, across=0.0)
N_RUNGS = L.N_RUNGS


def extras(case):
    return {k: case.get(k, v) for k, v in EXTRA.items()}


def flux56(sh, k, halves, z0, drop=0.0, n_sub=61):
    """round49_plate.Coil.flux with the cross currents (the ends of the turns) `drop` farther from the plate than the sides.  A turn whose ends
    are bent straight away from the plate has its two sides at z0 for its whole length, two short legs that run away from the plate and
    make no flux in the plate's sheets (their vector potential is along z and the sheets' currents are in the plane), and the crossing at z0 + drop."""
    halves = np.atleast_1d(np.asarray(halves, float))
    dz = sh.Z + z0; Y = sh.Y
    g1 = K0(k * np.hypot(Y[:, None] + halves, dz[:, None])) - K0(k * np.hypot(Y[:, None] - halves, dz[:, None]))
    x, wx = np.polynomial.legendre.leggauss(n_sub)
    dz2 = dz + drop
    g2 = np.stack([(K0(k * np.hypot(Y[:, None] - a * x, dz2[:, None])) * wx).sum(axis=1) * a for a in halves], axis=1)
    return MU0 / (2 * math.pi) * (sh.DD.T @ g1 + k * k * (sh.SS.T @ g2))


def sheets56(case, cut=None):
    """the plate's sheets; slit along the ring into case['strips'] strips if asked (the stream function is held at zero on every slit)"""
    n_s = int(case.get('strips', 1))
    if n_s <= 1:
        return L.sheets_of(case, cut)
    w = case['w_plate']
    per = max(8, int(math.ceil(24 * (w / n_s) / 1.2)) + 2)                 # cells across one strip
    ny = per * n_s
    sh = Sheets(w, case['t_plate'], case['rho_293K'], ny, 8, 0.0, 0.005)
    n = ny - 1
    D = np.zeros((ny, n)); S = np.zeros((ny, n))
    for e in range(ny):
        if e > 0:
            D[e, e - 1] = -1.0; S[e, e - 1] = 0.5 * sh.hy[e]
        if e < n:
            D[e, e] = 1.0; S[e, e] = 0.5 * sh.hy[e]
    slit = set(i * per - 1 for i in range(1, n_s))                         # node j lies between the cells j and j + 1
    cols = []
    for j in range((n + 1) // 2):
        if j in slit or (n - 1 - j) in slit:
            continue
        c = np.zeros(n); c[j] = 1.0; c[n - 1 - j] = 1.0
        cols.append(c)
    P = np.array(cols).T
    sh.D, sh.S, sh.m = D @ P, S @ P, P.shape[1]
    sh.DD = np.kron(np.eye(sh.nz), sh.D); sh.SS = np.kron(np.eye(sh.nz), sh.S)
    return sh


class Field56(L.LimField):
    """One LIM of a case with the further keys above.  site(v, v_slip, s) as lim_field_table.LimField."""

    def __init__(self, case, sheets=None, n_b=L.N_BUNDLES, nodes=L.N_NODES, phases=None, kmax=L.KMAX, lam_own=L.LAMBDA_OWN):
        c = self.case = case; x_ = extras(case)
        if x_['across']:
            raise SystemExit('a plate slit across the ring is the class Across')
        sh = self.sh = sheets or sheets56(case)
        tau_p, n_p, S = c['tau_p'], c['pitch_count'], c['lim_spacing']
        self.k0 = math.pi / tau_p
        k, site, Lam, n_sites = waves(c, phases, kmax, lam_own)
        self.k = k; self.per_lim = Lam / n_sites
        amp, self.a = coil_waves(c, k, site, Lam, n_b)
        self.amp = amp
        ak = np.abs(k)
        kn = np.geomspace(ak.min() * 0.999, ak.max() * 1.001, nodes); self.kn = kn
        tau, proj = self._nodes56(kn, x_['end_drop'])
        if tau.min() <= 0:
            raise SystemExit('the plate is cut too coarsely for the shortest waves (a current with a time below zero)')
        self.tau_nodes = tau
        self.c2, self.ts = ladder(k, kn, tau, lambda ii: np.abs(np.einsum('kms,ks->km', proj[ii], amp)) ** 2)
        self.kk = k

    def _nodes56(self, kn, drop):
        key = (round(float(kn[0]), 12), round(float(kn[-1]), 12), len(kn))
        st = self.sh.__dict__.setdefault('_nodes55', {})
        if key not in st:
            st[key] = dict(modes=[self.sh.modes(q) for q in kn], proj={})
        g = st[key]; ak = tuple(np.round(self.a, 9)) + (self.case['gap'], round(drop, 6))
        if ak not in g['proj']:
            g['proj'][ak] = np.array([V.T @ flux56(self.sh, q, self.a, self.case['gap'], drop) for q, (_, V) in zip(kn, g['modes'])])
        return np.array([m[0] for m in g['modes']]), g['proj'][ak]

    def split(self, v, v_slip, s=1.0, bands=((0.5, 1.5),)):
        """thrust (N) and heat (W) for 1 A of one LIM, taken apart by the wave's length: `bands` are ranges of |k| / k0; returns the list for
        the bands, then what is left below and above them"""
        w = self.k0 * (v + v_slip); wp = w - self.kk * v
        q = np.einsum('km,km->k', self.c2.astype(float), 1.0 / (1.0 + (wp * wp)[:, None] * (self.ts / s) ** 2))
        pk = 0.5 / s * wp * wp * q
        f = np.divide(pk * self.kk, wp, out=np.zeros_like(pk), where=np.abs(wp) > 1e-12)
        r = np.abs(self.kk) / self.k0; out = []; used = np.zeros(len(r), bool)
        for lo, hi in bands:
            m = (r >= lo) & (r < hi) & (self.kk > 0); used |= m
            out.append((float(f[m].sum()) * self.per_lim, float(pk[m].sum()) * self.per_lim))
        out.append((float(f[~used].sum()) * self.per_lim, float(pk[~used].sum()) * self.per_lim))
        return out


def waves(c, phases=None, kmax=L.KMAX, lam_own=L.LAMBDA_OWN):
    """the wave numbers of a case and each one's sum over the sites (lim_field_table.LimField, unchanged)"""
    tau_p, S = c['tau_p'], c['lim_spacing']; k0 = math.pi / tau_p
    if phases is not None:
        n_sites = len(phases); Lam = n_sites * S
    elif c['sites'] == 'own':
        Lam, n_sites = lam_own, 1
    else:
        for n_sites in range(1, 81):
            x = n_sites * S / (2 * tau_p)
            if abs(x - round(x)) < 1e-9:
                break
        else:
            raise SystemExit('the sites in step: no whole number of waves in 80 sites')
        Lam = n_sites * S
    n = np.arange(1, int(kmax * Lam / (2 * math.pi)) + 1)
    k = np.concatenate([n, -n]) * 2 * math.pi / Lam
    site = sum(np.exp(1j * (k * m * S + (phases[m] if phases is not None else -k0 * m * S))) for m in range(n_sites)) + 0j
    keep = np.abs(site) > 1e-9 * n_sites
    return k[keep], site[keep] * np.ones(int(keep.sum())), Lam, n_sites


def coil_waves(c, k, site, Lam, n_b):
    """the size of every wave for 1 A, bundle by bundle, and the bundles' half-widths: lim_field_table.LimField with the coil's length a share
    `chord` of the pole pitch and the first and last coils weighted by `grade`"""
    x_ = extras(c); tau_p, n_p = c['tau_p'], c['pitch_count']
    x = (np.arange(n_b) + 0.5) / n_b * 2 - 1
    sheet, spread = c['sheet'], max(c['end_spread'], c['sheet'])
    a = c['w_mean_turn'] / 2 + x * sheet / 2
    e = x * spread / 2
    nc = 3 * n_p; full = int(math.floor(nc + 1e-9))
    taper = np.array([1.0] * full + ([nc - full] if nc - full > 1e-6 else []))
    for i, g in enumerate(x_['grade']):
        taper[i] *= g; taper[len(taper) - 1 - i] *= g
    j = np.arange(len(taper))
    row = np.exp(1j * np.outer(k, j * tau_p / 3)) @ (taper * np.exp(-1j * j * math.pi / 3))
    ln = x_['chord'] * tau_p + 2 * e
    if ln.min() <= 0:
        raise SystemExit('the ends are spread over more than the coil is long')
    amp = (site * row * np.exp(1j * k * tau_p / 2))[:, None] * ln * np.sinc(np.outer(k, ln) / (2 * math.pi)) / Lam * (c['n_turns'] / n_b)
    amp *= np.sinc(k * spread / n_b / (2 * math.pi))[:, None]
    return amp, a


def ladder(k, kn, tau, drive):
    """lim_field_table.LimField's sorting of every mode's drive onto a ladder of N_RUNGS times; drive(ii) gives |c|^2 of the modes at the nodes ii"""
    ak = np.abs(k); nodes = len(kn)
    i = np.clip(np.searchsorted(kn, ak) - 1, 0, nodes - 2)
    t = np.log(ak / kn[i]) / np.log(kn[i + 1] / kn[i])
    lad = np.geomspace(tau.min() * 0.999, tau.max() * 1.001, N_RUNGS); g = 1.0 / lad ** 2
    m = np.clip(np.searchsorted(lad, tau) - 1, 0, N_RUNGS - 2)
    wl = (1.0 / tau ** 2 - g[m + 1]) / (g[m] - g[m + 1])
    c2 = np.zeros(len(k) * N_RUNGS); at = np.arange(len(k))[:, None] * N_RUNGS
    for ii, w in ((i, 1 - t), (i + 1, t)):
        q = drive(ii) * w[:, None]
        for rung, part in ((m[ii], q * wl[ii]), (m[ii] + 1, q * (1 - wl[ii]))):
            c2 += np.bincount((at + rung).ravel(), part.ravel(), minlength=len(c2))
    return c2.reshape(len(k), N_RUNGS).astype(np.float32), lad


class Across(Field56):
    """The plate slit ACROSS the ring into bars `across` m long along the ring and as long as the plate is wide (docs/round56_derivations, Y5).
    Each bar is taken as a strip with a current that runs out along one of its long edges and back along the other, driven by the field
    through it where it lies; the bars are taken one by one, with no account of the field of a bar's currents at its neighbors [ASSUMED], and
    as long strips (the turn of the current at the two ends of a bar, within about `across` of the plate's edges, is left out).  Good for
    bars much shorter than the plate is wide and than the waves that count."""

    def __init__(self, case, n_b=L.N_BUNDLES, nodes=L.N_NODES, phases=None, kmax=L.KMAX, lam_own=L.LAMBDA_OWN, ny=10):
        c = self.case = case; b = extras(case)['across']
        self.k0 = math.pi / c['tau_p']
        k, site, Lam, n_sites = waves(c, phases, kmax, lam_own)
        self.k = self.kk = k; self.per_lim = Lam / n_sites
        amp, self.a = coil_waves(c, k, site, Lam, n_b)
        # one bar: its own currents in an even field through it (round 49's first check)
        bar = self.sh = Sheets(b, c['t_plate'], c['rho_293K'], 24, 8, min(0.01, b / 60.0), min(0.005, c['t_plate'] / 20.0))
        tau, V = bar.modes(1e-6)
        cm2 = (V.T @ bar.flux_uniform()) ** 2 / b            # heat for each m2 of plate is 1/2 sum cm2 w^2 / (1 + w^2 tau^2) B^2
        keep = cm2 > 1e-9 * cm2.max()
        tau, cm2 = tau[keep], cm2[keep]
        if tau.min() <= 0:
            raise SystemExit('the bar is cut too coarsely')
        self.tau_nodes = tau[None, :]
        # the coils' field through the plate, wave by wave, at ny places across the plate's half and the middle of its thickness
        ak = np.abs(k); kn = np.geomspace(ak.min() * 0.999, ak.max() * 1.001, nodes)
        yy = (np.arange(ny) + 0.5) / ny * c['w_plate'] / 2; z = c['gap'] + c['t_plate'] / 2
        drop = extras(case)['end_drop']
        Bn = np.array([[self._bz(q, yy, z, a, drop) for a in self.a] for q in kn])           # node, bundle, place
        i = np.clip(np.searchsorted(kn, ak) - 1, 0, nodes - 2)
        t = np.log(ak / kn[i]) / np.log(kn[i + 1] / kn[i])
        B = np.einsum('kb,kby->ky', amp, Bn[i]) * (1 - t)[:, None] + np.einsum('kb,kby->ky', amp, Bn[i + 1]) * t[:, None]
        drive = (np.abs(B) ** 2).sum(axis=1) * (c['w_plate'] / ny)                           # integral of |B|^2 across the plate, for each wave
        lad = np.geomspace(tau.min() * 0.999, tau.max() * 1.001, N_RUNGS); g = 1.0 / lad ** 2
        m = np.clip(np.searchsorted(lad, tau) - 1, 0, N_RUNGS - 2)
        wl = (1.0 / tau ** 2 - g[m + 1]) / (g[m] - g[m + 1])
        rung = np.zeros(N_RUNGS)
        np.add.at(rung, m, cm2 * wl); np.add.at(rung, m + 1, cm2 * (1 - wl))
        self.c2, self.ts = (drive[:, None] * rung[None, :]).astype(np.float32), lad

    @staticmethod
    def _bz(k, y, z, a, drop):
        """Bz of a loop of half-width a with 1 A (round49_plate.bz_of_loop), its crossings `drop` farther away"""
        if not drop:
            return bz_of_loop(k, y, z, a)
        e = 1e-4; y = np.asarray(y, float); ys = (np.arange(401) + 0.5) * (2 * a / 401) - a
        Ax = lambda yy: MU0 / (2 * math.pi) * (K0(k * np.hypot(yy + a, z)) - K0(k * np.hypot(yy - a, z)))
        Ay = MU0 / (2 * math.pi) * K0(k * np.hypot(y[..., None] - ys, z + drop)).sum(axis=-1) * (2 * a / 401)
        return k * k * Ay - (Ax(y + e) - Ax(y - e)) / (2 * e)


def field_of(case, sheets=None, **kw):
    return Across(case, **kw) if extras(case)['across'] else Field56(case, sheets, **kw)


def table(case, field=None, coarse=False):
    """the table of a case as a dictionary (lim_field_table.make's, not written): coarse = a third of the speeds and half of the slips"""
    f = field or field_of(case)
    v, s = L.grids(case)
    if coarse:
        v = np.concatenate([[0.0], np.geomspace(0.05, 1.35e4, 44)]); s = np.geomspace(s[0], s[-1], (len(s) + 1) // 2)
    T = np.array([[f.site(a, b) for b in s] for a in v])
    if not np.isfinite(T).all():
        raise SystemExit('the table has places with no number in them')
    return dict(case=case, v=[float(x) for x in v], vs=[float(x) for x in s], F=T[:, :, 0].tolist(), H=T[:, :, 1].tolist())


def write(tab, path):
    r6 = lambda A: [[float('%.6g' % x) for x in row] for row in A]
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path + '.part', 'w') as fh:
        json.dump(dict(what='thrust (N) and heat in the plate (W) of one LIM for 1 A in its coils; rows: the plate\'s speed past the casing v (m/s), columns: the slip speed vs (m/s); '
                            'plate at 293 K; made by tools/round56_field.py', case=tab['case'], v=tab['v'], vs=tab['vs'], F=r6(tab['F']), H=r6(tab['H'])), fh)
    os.replace(path + '.part', path)


def checks():
    out = open(os.path.join(ROOT, 'runs', 'round56_logs', 'check_field56.txt'), 'w', encoding='utf-8')

    def log(s=''):
        print(s, flush=True); out.write(s + '\n'); out.flush()
    log('check_field56.txt   (tools/round56_field.py, %s)' % time.strftime('%Y-%m-%d %H:%M'))
    log('1. Field56 with no further keys against lim_field_table.LimField: thrust N and heat kW of one LIM at 104.8 A, plate 2.2 m, outer edge 2 m, ends spread over 33 m')
    c = L.case_for(N_TURNS=165, W_PLATE=2.2, COIL_WIDTH_IS='outer', COIL_END_SPREAD=33.0)
    sh = L.sheets_of(c); a = L.LimField(c, sh); b = Field56(c, sh)
    for v in (1.0, 100.0, 1000.0, 8847.0):
        for s in (36.7, 200.0):
            p, q = a.site(v, s), b.site(v, s)
            log('   v %6.0f slip %5.1f | LimField %9.2f N %8.2f kW | Field56 %9.2f N %8.2f kW' % (v, s, p[0] * 104.8 ** 2, p[1] * 104.8 ** 2 / 1e3, q[0] * 104.8 ** 2, q[1] * 104.8 ** 2 / 1e3))
    log('2. A plate slit along the ring into strips against separate plates: 2 strips of a 2.2 m plate; and the 1-strip mesh of sheets56 (even cells) against the graded one')
    c1 = dict(c, strips=1); sh_even = Sheets(2.2, 0.2, c['rho_293K'], 44, 8, 0.0, 0.005); e = Field56(c, sh_even)
    c2 = dict(c, strips=2); f2 = Field56(c2)
    for v in (100.0, 8847.0):
        p, q, r = b.site(v, 200.0), e.site(v, 200.0), f2.site(v, 200.0)
        log('   v %6.0f slip 200 | graded %8.1f N %7.1f kW | even cells %8.1f N %7.1f kW | slit in two %8.1f N %7.1f kW' % (v, *(x * 104.8 ** 2 / y for z in (p, q, r) for x, y in zip(z, (1, 1e3)))))
    log('   slowest time of the plate\'s currents at the main wave: whole %.1f ms, slit in two %.1f ms, in four %.1f ms' % tuple(1e3 * np.sort(s_.modes(math.pi / 100)[0])[-1] for s_ in (sh, f2.sh, sheets56(dict(c, strips=4)))))
    log('3. Bars across the ring (class Across) against the whole plate where the two must agree: a bar as long as the wave is NOT such a case; the check is the')
    log('   slow limit of one bar: heat for each m2 in a slowly changing even field, d b^2 (dB/dt)^2 / (12 rho) (textbook)')
    for bb in (0.1, 0.3, 0.6):
        ac = Across(dict(c, across=bb), nodes=40)
        bar = ac.sh; tau, V = bar.modes(1e-6); cm = (V.T @ bar.flux_uniform()) ** 2
        log('   bar %.1f m: sum of the modes %.6g against %.6g; slowest time %.2f ms' % (bb, cm.sum() / bb, 0.2 * bb ** 2 / (12 * c['rho_293K']), 1e3 * tau.max()))


if __name__ == '__main__':
    checks()
