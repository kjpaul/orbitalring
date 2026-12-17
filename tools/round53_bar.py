#!/usr/bin/env python3
"""
Round 53, the turn of the LSM's stator by a second way: the tapes in a turn, the heat of a launch, and what round 48 left open.
Book: Orbital Ring Engineering, Volume III: Chapters 9, 10 and 14 (a study; no default is changed, the book is not edited).
Run: python tools/round53_bar.py [part ...]      parts: CHK FIELD COUNT HEAT SOLDER HARM TEMP (default: all, in that order)
Brief: Vol_III/Claude_Code_instructions_round53_lsm_stator_feed_and_cold_budget_2026-12-16.md, Parts D and G.
Formulas: docs/round53_derivations_2026-12.md (D1 to D9).  Logs: runs/round53_logs/bar_*.

What is taken from round 48 (imported, nothing in it changed): the winding's figures, region_state() (the outside field that a
turn sees in each region of the winding, from rounds 11 to 13) and the kept launch of lsm_simulation.py.
What is new, and shares no code with round 48's Bundle:
  Bar        the bar's cross-section in the CRITICAL STATE, solved as Prigozhin's variational problem: at every step the currents
             that cost the least magnetic energy, with no element above its critical current.  No voltage law, no exponent.
             The inductances are the closed-form potential of a rectangle with even current, not mean distances.  The critical
             current follows the field in the bar at each moment, where round 48 fixes it at the peak of an even current.
  winding3d  the stator's turns and the sled's loops as filaments in three dimensions (Biot and Savart), for the field each
             turn sees along its whole length, corners and end bands with it.
"""
import os as _os, sys as _sys
for _k in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'):
    _os.environ.setdefault(_k, '2')
ROOT = _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))
_sys.path.insert(0, ROOT)
_sys.path.insert(0, _os.path.join(ROOT, 'tools'))
import json
import math
import os
import sys
import time

import numpy as np

import round48_stator as r48
import tapes_measured as tm

LOGS = os.path.join(ROOT, 'runs', 'round53_logs')
os.makedirs(LOGS, exist_ok=True)
MU0 = 4e-7 * math.pi
REGS = ('act', 'end', 'leg')
REG_NAME = r48.REG_NAME
PITCH, W_TAPE = r48.PITCH, r48.W_TAPE
I_PK, ALPHA, TURNS_M = r48.I_PK, r48.ALPHA, r48.TURNS_M


class Log:
    def __init__(self, name):
        self.f = open(os.path.join(LOGS, name), 'w', encoding='utf-8')
        self('%s   (tools/%s, %s)' % (name, os.path.basename(sys.argv[0]), time.strftime('%Y-%m-%d %H:%M')))

    def __call__(self, s=''):
        print(s, flush=True)
        self.f.write(s + '\n'); self.f.flush()

    def close(self):
        self.f.close()


def jsave(obj, name):
    json.dump(obj, open(os.path.join(LOGS, name), 'w'), indent=1, default=float)


def jload(name):
    return json.load(open(os.path.join(LOGS, name)))


# ----------------------------------------------------------------------------------------------------------------------
# THE TAPE: a table of A for a cm against field and angle, so that a run can ask for it at every step
# ----------------------------------------------------------------------------------------------------------------------
B_GRID = np.array([0.0, 0.005, 0.01, 0.02, 0.03, 0.05, 0.07, 0.1, 0.15, 0.2, 0.25, 0.3, 0.4, 0.5, 0.7, 1.0])
A_GRID = np.linspace(0.0, 90.0, 19)
_TAB = {}


def tape_table(tape, T):
    """A for a cm of width on B_GRID x A_GRID (degrees from the tape's normal); the lower of the two sides of the normal, as round 48."""
    key = (tape, round(T, 3))
    if key not in _TAB:
        def one(b, a):
            v = [float(tm.ic_cm(tape, T, b, angle=s * a, source='measured')) for s in (1.0, -1.0)]
            v = [x for x in v if x == x]
            return min(v) if v else float('nan')
        t = np.array([[one(b, a) for a in A_GRID] for b in B_GRID])
        if np.isnan(t).any():
            # the module gives nothing at some temperatures between the sample's own at low field: a straight line of the logarithm
            # between the two whole tables on either side, which is the module's own rule between temperatures
            A_T = (65.0, 70.0, 75.0, 77.5, 80.0); lo = [x for x in A_T if x < T]; hi = [x for x in A_T if x > T]
            if not lo or not hi:
                raise ValueError('outside the measured data: %s at %.1f K' % (tape, T))
            u = (T - lo[-1]) / (hi[0] - lo[-1]); t = np.exp((1 - u) * np.log(tape_table(tape, lo[-1])) + u * np.log(tape_table(tape, hi[0])))
        _TAB[key] = t
    return _TAB[key]


def ic_of(tab, bu, bw):
    """A for a cm at the field (bu through the faces, bw along them), arrays."""
    B = np.hypot(bu, bw); th = np.degrees(np.arctan2(np.abs(bw), np.abs(bu)))
    i = np.clip(np.searchsorted(B_GRID, B) - 1, 0, len(B_GRID) - 2); u = np.clip((B - B_GRID[i]) / (B_GRID[i + 1] - B_GRID[i]), 0, 1)
    j = np.clip((th / 5.0).astype(int), 0, len(A_GRID) - 2); v = th / 5.0 - j
    return (1 - u) * ((1 - v) * tab[i, j] + v * tab[i, j + 1]) + u * ((1 - v) * tab[i + 1, j] + v * tab[i + 1, j + 1])


# ----------------------------------------------------------------------------------------------------------------------
# THE BAR IN THE CRITICAL STATE (D1 to D3)
# ----------------------------------------------------------------------------------------------------------------------
def _G(x, y):
    """The double integral of ln(x^2 + y^2) (D1)."""
    r2 = x * x + y * y
    with np.errstate(divide='ignore', invalid='ignore'):
        a = np.where(r2 > 0, x * y * np.log(np.where(r2 > 0, r2, 1.0)), 0.0)
        b = np.where(x != 0, x * x * np.arctan(y / np.where(x != 0, x, 1.0)), 0.0)
        c = np.where(y != 0, y * y * np.arctan(x / np.where(y != 0, y, 1.0)), 0.0)
    return a - 3 * x * y + b + c


def _rect(f, du, dw, eu, ew):
    """A function of the corners summed over a rectangle eu x ew seen from the distance (du, dw)."""
    xp, xm, yp, ym = du + eu / 2, du - eu / 2, dw + ew / 2, dw - ew / 2
    return f(xp, yp) - f(xm, yp) - f(xp, ym) + f(xm, ym)


def _Hx(x, y):
    """The double integral of x / (x^2 + y^2)."""
    r2 = np.maximum(x * x + y * y, 1e-40)
    return 0.5 * y * np.log(r2) + x * np.arctan2(y, np.where(x == 0, 1e-30, np.abs(x))) * 1.0


class Bar:
    """nu x nw elements, thin at the surface.  u: through the tapes' faces.  w: across the tapes' width."""

    def __init__(self, du, dw, nu, nw, grade=2.0):
        def edges(d, n):
            q = 2 * np.arange(n + 1) / n - 1.0
            return 0.5 * d * np.sign(q) * (1 - (1 - np.abs(q)) ** grade)
        eu_, ew_ = edges(du, nu), edges(dw, nw)
        self.nu, self.nw, self.N = nu, nw, nu * nw
        U, W = np.meshgrid(0.5 * (eu_[1:] + eu_[:-1]), 0.5 * (ew_[1:] + ew_[:-1]), indexing='ij')
        EU, EW = np.meshgrid(np.diff(eu_), np.diff(ew_), indexing='ij')
        self.u, self.w, self.eu, self.ew = U.ravel(), W.ravel(), EU.ravel(), EW.ravel()
        self.area = self.eu * self.ew
        self.layer = np.repeat(np.arange(nu), nw)
        g = np.array([-math.sqrt(0.6), 0.0, math.sqrt(0.6)]) / 2; gw = np.array([5.0, 8.0, 5.0]) / 18
        M = np.zeros((self.N, self.N)); self.Gu = np.zeros_like(M); self.Gw = np.zeros_like(M)
        c = -MU0 / (4 * math.pi)
        for a in range(3):
            for b in range(3):
                d1 = (self.u + g[a] * self.eu)[:, None] - self.u[None, :]; d2 = (self.w + g[b] * self.ew)[:, None] - self.w[None, :]
                M += gw[a] * gw[b] * c * _rect(_G, d1, d2, self.eu[None, :], self.ew[None, :]) / self.area[None, :]
        self.M = 0.5 * (M + M.T)
        # the field at each element's middle for an ampere in each element: B = curl A, so Bu = dA/dw and Bw = -dA/du, by the
        # closed integral's own derivative taken as a centered difference of the potential over a hundredth of the element
        for s, G in ((0, 'Gu'), (1, 'Gw')):
            h = 0.01 * (self.ew if s == 0 else self.eu)
            d1 = self.u[:, None] - self.u[None, :]; d2 = self.w[:, None] - self.w[None, :]
            hp = h[:, None]
            if s == 0:
                v = (_rect(_G, d1, d2 + hp, self.eu[None, :], self.ew[None, :]) - _rect(_G, d1, d2 - hp, self.eu[None, :], self.ew[None, :])) / (2 * hp)
                self.Gu = c * v / self.area[None, :]
            else:
                v = (_rect(_G, d1 + hp, d2, self.eu[None, :], self.ew[None, :]) - _rect(_G, d1 - hp, d2, self.eu[None, :], self.ew[None, :])) / (2 * hp)
                self.Gw = -c * v / self.area[None, :]

    def even_map(self, tab, I, bu, bw):
        """The critical current of each element (A for m2 of bar) with the current spread evenly: round 48's map, by this tool's fields."""
        one = I * self.area / self.area.sum()
        b1 = np.hypot(self.Gu @ one, bu); b2 = np.hypot(self.Gw @ one, bw)
        return ic_of(tab, b1, b2)


def solve_step(M, c, C, d, cap, x0):
    """Least of x'Mx/2 + c'x with Cx = d and |x| <= cap: a primal-dual active set method (D2).  Returns x, the multipliers of
    the bounds (the electric field times the step) and the number of rounds; None if it does not settle."""
    n = len(c); m = len(d)
    act = np.where(x0 >= cap * (1 - 1e-9), 1, np.where(x0 <= -cap * (1 - 1e-9), -1, 0))
    seen = set()
    for it in range(80):
        F = act == 0; A = ~F
        x = np.where(act == 1, cap, np.where(act == -1, -cap, 0.0))
        nf = int(F.sum())
        rhs = np.concatenate([-(c[F] + M[np.ix_(F, A)] @ x[A]), d - C[:, A] @ x[A]])
        K = np.zeros((nf + m, nf + m)); sc = M[0, 0]
        K[:nf, :nf] = M[np.ix_(F, F)]; K[:nf, nf:] = C[:, F].T * sc; K[nf:, :nf] = C[:, F] * sc
        rhs[nf:] *= sc
        K[nf:, nf:] -= np.eye(m) * sc * 1e-12
        try:
            z = np.linalg.solve(K, rhs)
        except np.linalg.LinAlgError:
            return None
        x[F] = z[:nf]; lam = z[nf:] * sc
        g = M @ x + c + C.T @ lam             # zero where free; -E dt where bound
        new = act.copy()
        new[F & (x > cap * (1 + 1e-10))] = 1; new[F & (x < -cap * (1 + 1e-10))] = -1
        new[(act == 1) & (g > 0)] = 0; new[(act == -1) & (g < 0)] = 0
        if np.array_equal(new, act):
            return x, -g, it + 1
        key = new.tobytes()
        if key in seen:                        # it goes round in a circle: change only the worst offenders
            viol = np.where(F, np.maximum(np.abs(x) - cap, 0) / cap, np.where(act * g > 0, np.abs(g) / (np.abs(g).max() + 1e-300), 0))
            k = np.argsort(viol)[-max(1, n // 50):]
            keep = act.copy(); keep[k] = new[k]; new = keep
        seen.add(key); act = new
    return None


def run_bar(bars, caps_of, I_of, ext, weights=None, layer_tied=False, steps=80, cycles=2):
    """The heat of the last cycle.  bars: one Bar for each region.  I_of(th): the turn's current at the phase th.  ext: for each
    region a function th -> (Bu, Bw) outside.  caps_of(r, currents, bu, bw): the elements' critical currents.  weights: the
    length of each region.  layer_tied: each tape keeps its own current along the whole turn, so that nothing crosses the solder
    (D8); otherwise each region shares freely by itself.  Returns the heat for each meter of each region and a note."""
    R = len(bars); weights = weights or [1.0] * R
    if not layer_tied:
        out = []
        for r in range(R):
            out.append(_run([bars[r]], [r], caps_of, I_of, [ext[r]], [1.0], False, steps, cycles))
        return [o[0][0] for o in out], dict(failed=sum(o[1]['failed'] for o in out))
    return _run(bars, list(range(R)), caps_of, I_of, ext, weights, True, steps, cycles)


def _run(bars, ids, caps_of, I_of, ext, weights, tied, steps, cycles):
    R = len(bars); N = bars[0].N; n = R * N
    M = np.zeros((n, n))
    for r, b in enumerate(bars):
        M[r * N:(r + 1) * N, r * N:(r + 1) * N] = weights[r] * b.M
    if tied:
        nu = bars[0].nu
        rows = []
        one = np.zeros(n); one[:N] = 1.0; rows.append(one)
        for r in range(1, R):
            for l in range(nu):
                q = np.zeros(n); q[r * N:(r + 1) * N][bars[r].layer == l] = 1.0; q[:N][bars[0].layer == l] = -1.0; rows.append(q)
        C = np.array(rows)
    else:
        C = np.ones((1, n))
    x = np.zeros(n); failed = 0
    A_prev = None; q = np.zeros(R); qs = []; peak = 0.0
    for k in range(0, cycles * steps + 1):
        th = 2 * math.pi * k / steps - math.pi / 2
        bf = [e(th) for e in ext]
        A = np.concatenate([w * (b[0] * B.w - b[1] * B.u) for w, b, B in zip(weights, bf, bars)])
        if k == 0:
            A_prev = A; continue
        cap = np.concatenate([caps_of(ids[r], x[r * N:(r + 1) * N], bf[r][0], bf[r][1]) for r in range(R)])
        d = np.zeros(len(C)); d[0] = I_of(th)
        x0 = np.clip(x, -cap, cap)
        s = solve_step(M, (A - A_prev) - M @ x, C, d, cap, x0)
        if s is None:
            failed += 1
            # half a step of patience: free the active set and try from nothing
            s = solve_step(M, (A - A_prev) - M @ x, C, d, cap, np.zeros(n))
            if s is None:
                A_prev = A; continue
        xn, Edt, _ = s
        p = xn * Edt
        for r in range(R):
            q[r] += p[r * N:(r + 1) * N].sum() / weights[r]
        x = xn; A_prev = A
        if k % steps == 0:
            qs.append(q.copy()); q[:] = 0
    return [float(v) for v in qs[-1]], dict(failed=failed, first=[float(v) for v in qs[0]])


def state_fns(st):
    return (lambda th: st['I'] * math.cos(th)), (lambda th: (st['Bu'][0] * math.cos(th - st['Bu'][1]), st['Bw'][0] * math.cos(th - st['Bw'][1])))


_BARS = {}


def bar_for(layers, nu=None, nw=14):
    nu = nu or max(8, min(16, int(round(14 * layers / 30))))
    key = (layers, nu, nw)
    if key not in _BARS:
        _BARS[key] = Bar(layers * PITCH, W_TAPE, nu, nw)
    return _BARS[key]


def heat_case(states, layers, tape, T, moving=True, tied=False, weights=None, extra_I=None, steps=80, cycles=2, nu=None, nw=14):
    """J for each meter of turn and cycle in each of the given states.  moving: the critical current follows the field at each
    moment.  extra_I: (share, order) of a harmonic of the turn's current."""
    b = bar_for(layers, nu, nw); tab = tape_table(tape, T)
    scale = b.area / b.area.sum() * layers * W_TAPE * 100.0
    fixed = [b.even_map(tab, s['I'], s['Bu'][0], s['Bw'][0]) * scale for s in states]

    def caps(r, cur, bu, bw):
        if not moving:
            return fixed[r]
        return ic_of(tab, b.Gu @ cur + bu, b.Gw @ cur + bw) * scale
    I0 = states[0]['I']

    def I_of(th):
        v = I0 * math.cos(th)
        if extra_I:
            for sh, n_ in extra_I:
                v += I0 * sh * math.sin(n_ * (th + math.pi / 2))
        return v
    return run_bar([b] * len(states), caps, I_of, [state_fns(s)[1] for s in states], weights, tied, steps, cycles)


# ----------------------------------------------------------------------------------------------------------------------
# CHECKS
# ----------------------------------------------------------------------------------------------------------------------
def part_chk():
    log = Log('bar_checks.txt')
    log('Checks of the second method (the critical state as a least-energy problem, D1 to D3) against formulas.')
    rng = np.random.default_rng(1)
    b = Bar(3.2e-3, 3.0e-3, 14, 14)
    cur = rng.normal(size=b.N)
    # the potential against a fine sum
    k, j = 17, 120
    fu = (np.arange(40) + 0.5) / 40 - 0.5
    P = (b.u[k] + fu * b.eu[k])[:, None] + 1j * (b.w[k] + fu * b.ew[k])[None, :]; Q = (b.u[j] + fu * b.eu[j])[:, None] + 1j * (b.w[j] + fu * b.ew[j])[None, :]
    s = np.mean(-MU0 / (2 * math.pi) * np.log(np.abs(P.ravel()[:, None] - Q.ravel()[None, :])))
    log('  inductance of two elements: tool %.8e, a sum over 40 x 40 points in each %.8e H/m' % (b.M[k, j], s))
    one = b.area / b.area.sum() * 2088.0
    log('  field at the middle of the bar\'s wide edge with 2,088 A spread evenly: largest through the faces %.4f T, along them %.4f T' % (np.abs(b.Gu @ one).max(), np.abs(b.Gw @ one).max()))
    out = {}
    cap = 5800.0
    share = b.area / b.area.sum()
    log('  the bar with its own current only, an even and fixed critical current of %.0f A, against Norris\'s ellipse (round wire):' % cap)
    for i in (0.1, 0.3, 0.5, 0.7, 0.9):
        t0 = time.time()
        q, n = run_bar([b], lambda r, c, x, y: cap * share, lambda th: i * cap * math.cos(th), [lambda th: (0.0, 0.0)])
        f = r48.norris_ellipse(i, cap); old = None
        log('     share %.1f: %.5f J/m, formula %.5f, ratio %.3f  (%d steps not settled, %.0f s)' % (i, q[0], f, q[0] / f, n['failed'], time.time() - t0)); out['tr%.1f' % i] = q[0] / f
    for nn in (10, 20):
        b2 = Bar(3.2e-3, 3.0e-3, nn, nn); sh = b2.area / b2.area.sum()
        q, n = run_bar([b2], lambda r, c, x, y: cap * sh, lambda th: 0.5 * cap * math.cos(th), [lambda th: (0.0, 0.0)])
        log('     share 0.5 with %d x %d elements: %.5f J/m' % (nn, nn, q[0])); out['n%d' % nn] = q[0]
    q, n = run_bar([b], lambda r, c, x, y: cap * share, lambda th: 0.5 * cap * math.cos(th), [lambda th: (0.0, 0.0)], steps=160)
    log('     share 0.5 with 160 steps in place of 80: %.5f J/m' % q[0]); out['s160'] = q[0]
    log('  a slab 1 mm by 30 mm in a field along it, full at mu0 Jc a:')
    sl = Bar(1e-3, 30e-3, 16, 16); Jc = 2e8; Bp = MU0 * Jc * 0.5e-3
    for Ba in (0.25 * Bp, 0.5 * Bp, 1.6 * Bp):
        q, n = run_bar([sl], lambda r, c, x, y: Jc * sl.area, lambda th: 0.0, [lambda th: (0.0, Ba * math.cos(th))])
        f = r48.slab_loss(Ba, Bp) * 3e-5
        log('     field %.3f T (full at %.3f T): %.5f J/m, Bean\'s slab %.5f, ratio %.3f (%d not settled)' % (Ba, Bp, q[0], f, q[0] / f, n['failed'])); out['slab%.2f' % (Ba / Bp)] = q[0] / f
    log('  a strip 12 mm by 0.1 mm carrying an alternating current, 300 A limit, against Norris\'s strip:')
    st = Bar(1e-4, 12e-3, 2, 80)
    for i in (0.5, 0.8):
        q, n = run_bar([st], lambda r, c, x, y: 300.0 * st.area / st.area.sum(), lambda th: i * 300 * math.cos(th), [lambda th: (0.0, 0.0)])
        f = r48.norris_strip(i, 300.0)
        log('     share %.1f: %.3e J/m, formula %.3e, ratio %.3f (%d not settled)' % (i, q[0], f, q[0] / f, n['failed'])); out['strip%.1f' % i] = q[0] / f
    jsave(out, 'bar_checks.json'); log.close()


# ----------------------------------------------------------------------------------------------------------------------
# THE WINDING IN THREE DIMENSIONS (D4): x along the track, y behind the stator's face, z up the wall
# ----------------------------------------------------------------------------------------------------------------------
TAU = 6.0
LOOPS_M = TURNS_M / 2.0                  # loops (turns) that start on a meter of track, one side
DEPTH = 1.0                              # m, how far the end bands are set back (rounds 11 to 13)
BAND = 1.0                               # m, the height of an end band, centered on the active side's end
AT_POLE = r48.TAB['sled_At_per_pole']
B0 = 0.1


def seg_b(P, A, B):
    """Field (T for an ampere) at the points P (n,3) of straight segments A->B (m,3): an array (n, m, 3)."""
    r1 = P[:, None, :] - A[None, :, :]; r2 = P[:, None, :] - B[None, :, :]
    n1 = np.linalg.norm(r1, axis=2); n2 = np.linalg.norm(r2, axis=2)
    cr = np.cross(r1, r2); den = n1 * n2 * (n1 * n2 + np.einsum('ijk,ijk->ij', r1, r2))
    den = np.where(np.abs(den) < 1e-18, np.inf, den)
    return 1e-7 * cr * ((n1 + n2) / den)[:, :, None]


def band_z(j, n_band):
    """The height of loop j's end run within its band: the loops take the places one after the other."""
    return 0.5 + BAND * ((j % n_band) + 0.5) / n_band


def stator_loops(span=36.0):
    """Every turn within span of x = 0 as eight straight segments, with the phase of its current."""
    dx = 1.0 / LOOPS_M; n_band = int(round(TAU / dx))
    J = np.arange(-int(span / dx), int(span / dx) + 1)
    segs, ph = [], []
    for j in J:
        x0 = j * dx; z = band_z(j, n_band); x1 = x0 + TAU
        p = [(x0, 0, -1), (x0, 0, 1), (x0, DEPTH, z), (x1, DEPTH, z), (x1, 0, 1), (x1, 0, -1), (x1, DEPTH, -z), (x0, DEPTH, -z)]
        segs.append([(p[k], p[(k + 1) % 8]) for k in range(8)])
        belt = math.floor(x0 / 2.0)
        ph.append(math.pi * (belt * 2.0 + 1.0) / TAU)          # the belt's middle
    return J, np.array(segs, float), np.array(ph), dx, n_band


KIND = ('act', 'leg', 'end', 'leg', 'act', 'leg', 'end', 'leg')


def sled_segments(span=8):
    """The sled's poles: 13 nested loops for each pole (round 12), 100 mm in front of the stator's face."""
    n = 13; A, Bq, cur = [], [], []
    for pole in range(-span, span + 1):
        sg = 1.0 if pole % 2 == 0 else -1.0
        for j in range(1, n + 1):
            a = TAU / math.pi * math.acos(1.0 - (j - 0.5) / n); h = 1.0 - 0.1 + 0.2 * (j - 0.5) / n
            p = [(pole * TAU - a, -0.1, -h), (pole * TAU + a, -0.1, -h), (pole * TAU + a, -0.1, h), (pole * TAU - a, -0.1, h)]
            for k in range(4):
                A.append(p[k]); Bq.append(p[(k + 1) % 4]); cur.append(sg / n)
    return np.array(A, float), np.array(Bq, float), np.array(cur)


_W3 = {}


def winding3d():
    """For a set of places along five turns of one belt: the field for an ampere in the stator's loops (two parts in the tape's
    own directions, as complex amplitudes against the turn's current) and for the sled's field the same over a cycle."""
    if _W3:
        return _W3
    J, S, ph, dx, n_band = stator_loops()
    mid = [int(np.argmin(np.abs(J * dx - x))) for x in np.linspace(0.05, 1.95, 5)]
    pts = []
    for m_ in mid:
        for k in range(8):
            a, b = S[m_, k]
            L = np.linalg.norm(b - a); kd = KIND[k]
            n = {'act': 7, 'leg': 5, 'end': 12}[kd]
            for q in range(n):
                f = (q + 0.5) / n
                pts.append(dict(loop=m_, k=k, kind=kd, P=a + f * (b - a), L=L / n, t=(b - a) / L, dist=min(f, 1 - f) * L))
    P = np.array([p['P'] for p in pts])
    nrm = {'act': (np.array([1.0, 0, 0]), np.array([0, 1.0, 0])), 'end': (np.array([0, 1.0, 0]), np.array([0, 0, 1.0])), 'leg': (np.array([1.0, 0, 0]), None)}
    Bst = np.zeros((len(pts), 3), complex)
    for j in range(len(J)):
        b = seg_b(P, S[j, :, 0], S[j, :, 1])
        own = np.array([p['loop'] == j for p in pts])
        for i in np.nonzero(own)[0]:
            b[i, pts[i]['k']] = 0.0                       # the piece the point lies on: the bar's own field, which the run of the bar makes
        Bst += b.sum(axis=1) * np.exp(-1j * ph[j])
    # the sled: its poles slide past; the field at each point over a cycle, its first harmonic and the rest
    A, Bq, cur = sled_segments()
    nt = 24; B_t = np.zeros((nt, len(pts), 3))
    for it in range(nt):
        sh = np.array([2 * TAU * it / nt, 0, 0])
        Q = P - sh
        Q[:, 0] = (Q[:, 0] + TAU) % (2 * TAU) - TAU
        B_t[it] = np.einsum('ijk,j->ik', seg_b(Q, A, Bq), cur)
    # phasor with B(t) = Re(F e^{i w t}); the sled moves with +x, as the stator's wave K cos(w t - pi x / tau) does
    w = np.exp(-2j * math.pi * np.arange(nt) / nt)
    F = 2.0 / nt * np.einsum('t,tik->ik', w, B_t)
    peak = np.abs(B_t).max(axis=0)
    for i, p in enumerate(pts):
        u, wdir = nrm[p['kind']]
        if wdir is None:
            wdir = np.cross(p['t'], u)
        turn = np.exp(-1j * ph[p['loop']]) * (1.0 if p['k'] < 4 else 1.0)
        sgn = 1.0
        p.update(su=complex(Bst[i] @ u / turn * sgn), sw=complex(Bst[i] @ wdir / turn * sgn), fu=complex(F[i] @ u / turn), fw=complex(F[i] @ wdir / turn), fpk=float(peak[i] @ np.abs(u)))
    # the load angle: the sled's field through the face at an active side is ahead or behind its current so that the thrust is
    # sin(60 degrees) of its most and the stator's own field is against the sled's
    act = [p for p in pts if p['kind'] == 'act' and p['k'] == 0]
    face = np.mean([p['fw'] for p in act]); own = np.mean([p['sw'] for p in act])
    best = None
    for dlt in (math.pi / 6, -math.pi / 6):
        for fl in (0.0, math.pi):
            rot = np.exp(1j * (dlt + fl - np.angle(face)))
            tot = abs(face * rot * AT_POLE + own * I_PK)
            if best is None or tot < best[0]:
                best = (tot, rot)
    _W3.update(pts=pts, rot=best[1], face_own=abs(own) * I_PK, face_sled=abs(face) * AT_POLE, face_sum=best[0], dx=dx, n_band=n_band)
    return _W3


def state_at(p, s):
    """The outside field at one place of a turn at the launch's state s, as round 48's region_state gives it for a region."""
    W = winding3d()
    I = I_PK * s ** (1 - ALPHA); N = AT_POLE * s ** ALPHA
    bu = p['su'] * I + p['fu'] * W['rot'] * N; bw = p['sw'] * I + p['fw'] * W['rot'] * N
    return dict(I=I, Bu=(abs(bu), -np.angle(bu)), Bw=(abs(bw), -np.angle(bw)))


def part_field():
    log = Log('bar_field3d.txt')
    W = winding3d()
    log('The field outside the bar along a whole turn, by filaments in three dimensions (SIM, D4), beside rounds 11 to 13\'s regions as round 48 used them.')
    log('  %d places on five turns of one belt; %.1f turns begin on each meter of track (one side); %d end runs lie in each 1 m band, %.1f mm apart.' % (len(W['pts']), LOOPS_M, W['n_band'], 1e3 * BAND / W['n_band']))
    log('  through the stator\'s face at the active sides: the winding\'s own %.4f T, the sled\'s %.4f T, the two together %.4f T' % (W['face_own'], W['face_sled'], W['face_sum']))
    out = {}
    for s in (1.0, 1.0 / 6.0):
        log('  at s = %.3f (%.0f km/s), T: mean over the length, and the largest' % (s, 5 / s))
        for kd in REGS:
            q = [(p, state_at(p, s)) for p in W['pts'] if p['kind'] == kd]
            L = np.array([p['L'] for p, _ in q]); bu = np.array([t['Bu'][0] for _, t in q]); bw = np.array([t['Bw'][0] for _, t in q])
            r = r48.region_state(kd, s)
            log('    %-13s %5.2f m of a turn | through the faces %.4f (largest %.4f), round 48 %.4f | along them %.4f (largest %.4f), round 48 %.4f' % (
                REG_NAME[kd], L.sum() / 5, (bu * L).sum() / L.sum(), bu.max(), r['Bu'][0], (bw * L).sum() / L.sum(), bw.max(), r['Bw'][0]))
            out['%s|%.3f' % (kd, s)] = dict(bu=(bu * L).sum() / L.sum(), bu_max=bu.max(), bw=(bw * L).sum() / L.sum(), bw_max=bw.max(), L=L.sum() / 5)
            near = np.array([p['dist'] for p, _ in q]) < 0.15
            if near.any() and (~near).any():
                log('        within 0.15 m of a corner: through %.4f, along %.4f (largest of the whole field %.4f)' % ((bu[near]).mean(), bw[near].mean(), np.hypot(bu, bw)[near].max()))
    jsave(out, 'bar_field3d.json'); log.close()


# ----------------------------------------------------------------------------------------------------------------------
# PART D: the tapes in a turn, and the heat (D5, D6)
# ----------------------------------------------------------------------------------------------------------------------
CASES = (('theva_ap', 30.0), ('theva_ap', 34.0), ('scst_w12', 21.0))


def shares(st, layers, tape, T):
    """With the current spread evenly: the worst element's share (round 48's measure), the worst whole tape's, the turn's."""
    b = bar_for(layers); e = b.even_map(tape_table(tape, T), st['I'], st['Bu'][0], st['Bw'][0]) * W_TAPE * 100
    ew = b.ew.reshape(b.nu, b.nw); per = (e.reshape(b.nu, b.nw) * ew).sum(axis=1) / ew.sum(axis=1)
    i = st['I'] / layers
    return i / e.min(), i / per.min(), i / ((e * b.area).sum() / b.area.sum())


def part_count():
    log = Log('bar_count.txt'); W = winding3d(); out = {}
    log('The tapes in a turn (FORMULA on the measured tape; D5).  Full current, 2,088 A at the peak, 70 K.  Worst place = the worst hundredth of a tape\'s width, round 48\'s')
    log('measure; worst tape = the whole width of the worst tape.  "Round 48\'s field": the active side\'s.  "3-D": the worst place along the whole turn.')
    log('  %-9s %5s | %21s | %30s | %30s' % ('tape', 'tapes', 'round 48\'s own figure', 'round 48\'s field: place tape turn', '3-D field: place tape turn (where)'))
    for tape in ('theva_ap', 'scst_w12'):
        for lay in (21.0, 25.0, 30.0, 32.0, 34.0, 36.0, 38.0, 40.0):
            a = shares(r48.region_state('act', 1.0), lay, tape, 70.0)
            w = max(((shares(state_at(p, 1.0), lay, tape, 70.0), p) for p in W['pts']), key=lambda z: z[0][1])
            S = r48.Bundle(lay * PITCH, W_TAPE, 14, 14, ns=1, grade=2.0); st = r48.region_state('act', 1.0)
            Ic = S.ic_map(70.0, lay, st['I'], st['Bu'][0], tape=tape, Bw_ext=st['Bw'][0]); old = st['I'] / lay / float((Ic / S.area).min() * S.area.sum() / lay)
            log('  %-9s %5.0f | %21.3f | %10.3f %9.3f %9.3f | %10.3f %9.3f %9.3f (%s)' % (tape, lay, old, *a, *w[0], REG_NAME[w[1]['kind']]))
            out['%s|%.0f' % (tape, lay)] = dict(old=old, r48field=a, w3d=w[0], where=w[1]['kind'])
    jsave(out, 'bar_count.json'); log.close()


def q_regions(layers, tape, T, s, steps=80):
    """J for each meter of track and cycle, one side, with round 48's regions and this tool's solver."""
    v = {r: heat_case([r48.region_state(r, s)], layers, tape, T, steps=steps)[0][0] for r in REGS}
    return TURNS_M * sum(r48.REG_LEN[r] * v[r] for r in REGS), v


def q_places(layers, tape, T, s, thin=1):
    """The same with the 3-D field, place by place along five turns."""
    W = winding3d(); tot = 0.0; by = dict.fromkeys(REGS, 0.0); bad = 0
    for p in W['pts'][::thin]:
        q, n = heat_case([state_at(p, s)], layers, tape, T); bad += n['failed']
        by[p['kind']] += q[0] * p['L'] * thin
    by = {k: v / 5 * LOOPS_M for k, v in by.items()}
    return sum(by.values()), by, bad


def launch_sum(sg, q):
    L = r48.all_launches()['design44']
    e = r48.launch_heat(L, r48.heat_fn(sg, q)); n = L['L_RING'] / 500.0
    return e, (e[0] + e[1]) / n / 1e6, (e[0] + e[1]) / L['L_RING']


def part_heat():
    log = Log('bar_heat.txt'); out = {}
    sg = [1.0, 0.5, 0.25, 1.0 / 6.0]
    log('The heat of the design launch with its braking by the second way (SIM, D6): the critical state by least energy, with the critical current following the')
    log('field at every moment.  First with round 48\'s regions (a check of the solver alone), then with the 3-D field along the whole turn (a check of both).')
    log('J for a meter of track and cycle, one side, at 5, 10, 20 and 30 km/s; then the tape alone, launch and braking.')
    for tape, lay in CASES:
        old = r48.q_table(70.0, 'same' if lay == 30 else 'cut', 'cs', tape, layers=lay)[1]
        a = [q_regions(lay, tape, 70.0, s)[0] for s in sg]
        t0 = time.time(); c = [q_places(lay, tape, 70.0, s) for s in sg]
        rows = dict(old=old, regions=a, places=[v[0] for v in c], by=[v[1] for v in c], bad=sum(v[2] for v in c))
        kg = lay / 30.0 * r48.TAB['tape_kg_per_m_ring']
        log('  %s, %.0f tapes, %.1f kg on a meter of ring (%d steps not settled, %.0f s)' % (tape, lay, kg, rows['bad'], time.time() - t0))
        for nm, q in (('round 48', old), ('second way, regions', a), ('second way, 3-D', rows['places'])):
            e, site, m = launch_sum(sg, list(q)); rows['site_' + nm] = site; rows['m_' + nm] = m; rows['E_' + nm] = e
            log('     %-20s %7.2f %7.2f %7.3f %7.3f | %.2f x 10^12 J, %.1f MJ a site, %.1f kJ on a meter; a pass below 5 km/s %.0f kJ' % (nm, *q, sum(e) / 1e12, site, m / 1e3, q[0] * 2 * r48.CYCLES_PASS / 1e3))
        log('     by region at 5 km/s (active, end runs, legs): %.1f, %.1f, %.1f J' % tuple(rows['by'][0][r] for r in REGS))
        out['%s|%.0f' % (tape, lay)] = rows
        jsave(out, 'bar_heat.json')
    log.close()



# ----------------------------------------------------------------------------------------------------------------------
# PART G: the solder between the tapes, and the harmonics of the supply (D8, D9)
# ----------------------------------------------------------------------------------------------------------------------
def part_solder():
    log = Log('bar_solder.txt'); out = {}
    log('The tapes of a turn sharing current through the solder (SIM, D8).  Two ends: the tapes share freely in every region, as round 48 and Part D have it; and nothing')
    log('crosses the solder, so that each tape carries its own current along the whole turn and the tapes meet only at the coil\'s ends.  34 tapes of Theva AP, 70 K, 10 x 10 elements.')
    log('Going round a turn the field along the faces changes its sign from one half to the other, so the turn is run as two halves of three regions each.')
    ln = dict(act=2.0, end=6.0, leg=2.0)
    for s in (1.0, 0.25, 1.0 / 6.0):
        st = []
        for half in (1, -1):
            for r in REGS:
                q = r48.region_state(r, s); st.append(dict(I=q['I'], Bu=q['Bu'], Bw=(half * q['Bw'][0], q['Bw'][1])))
        w = [ln[r] for r in REGS] * 2
        free, n1 = heat_case([dict(x, Bw=(abs(x['Bw'][0]), x['Bw'][1])) for x in st[:3]], 34.0, 'theva_ap', 70.0, nu=10, nw=10)
        t0 = time.time(); tied, n2 = heat_case(st, 34.0, 'theva_ap', 70.0, tied=True, weights=w, nu=10, nw=10, steps=60, cycles=2)
        a = 2 * sum(f * ln[r] for f, r in zip(free, REGS)); b = sum(t * x for t, x in zip(tied, w))
        log('  %2.0f km/s: free %.4f J for a whole turn and cycle, tied %.4f J, ratio %.3f  (%d and %d steps not settled, %.0f s)' % (5 / s, a, b, b / a, n1['failed'], n2['failed'], time.time() - t0))
        log('        by region, free %s; tied %s J/m' % (' '.join('%.4f' % x for x in free), ' '.join('%.4f' % x for x in tied)))
        out['%.3f' % s] = dict(free=a, tied=b, ratio=b / a, bad=n2['failed']); jsave(out, 'bar_solder.json')
    # what crossing the solder costs by itself: the measured time constant of a soldered stack without a copper shell, 140 ms at 4.2 K, brought to
    # 77 K by the stack's own resistance, 32 and 199 nano-ohm m (lookup M4c, M4d), in the coupling formula of M4d
    ntau = 0.140 * 32.0 / 199.0; S_ = 34 * PITCH * W_TAPE
    for v, Bw in ((500.0, 0.0956), (5000.0, 0.0956), (30000.0, 0.0475)):
        f = v / 12.0; w2 = 2 * math.pi * f * ntau; q = Bw ** 2 / (2 * MU0) * S_ * 2 * math.pi * w2 / (1 + w2 ** 2)
        log('  the solder\'s own loss at %4.1f km/s with a time constant of %.1f ms: %.4f J for a meter of turn and cycle (FORMULA; the bar\'s own heat is 0.34 J at full current, 0.013 J at 30 km/s)' % (v / 1e3, ntau * 1e3, q)); out['solder%.0f' % v] = q
    jsave(out, 'bar_solder.json'); log.close()


def part_harm():
    log = Log('bar_harm.txt'); out = {}
    log('Harmonics in the coil\'s current (SIM, D9): the heat of a cycle of the fundamental over the heat with none.  34 tapes of Theva AP at 70 K, round 48\'s regions.')
    cases = [('5th at 5 %', [(0.05, 5)]), ('5th at 10 %', [(0.10, 5)]), ('5th at 20 %', [(0.20, 5)]), ('5th at 20 %, 7th at 14 % (a square voltage, no reactance)', [(0.20, 5), (0.14, 7)]), ('5th at 4 %, 7th at 2 % (a square voltage on a coil that is all reactance)', [(0.04, 5), (0.02, 7)]),
             ('11th at 5 %', [(0.05, 11)]), ('23rd at 2 %', [(0.02, 23)]), ('23rd at 5 %', [(0.05, 23)])]
    for s in (1.0, 1.0 / 6.0):
        def tot(x, steps):
            return sum(r48.REG_LEN[r] * heat_case([r48.region_state(r, s)], 34.0, 'theva_ap', 70.0, extra_I=x, steps=steps)[0][0] for r in REGS)
        b = {k: tot(None, k) for k in (80, 320)}
        log('  %2.0f km/s: no harmonics %.4f J (80 steps), %.4f J (320 steps)' % (5 / s, b[80], b[320]))
        for nm, x in cases:
            k = 320 if x[0][1] > 7 else 160
            q = tot(x, k) / b[320 if k == 320 else 80]
            log('     %-75s %.3f' % (nm, q)); out['%s|%.3f' % (nm, s)] = q; jsave(out, 'bar_harm.json')
    log.close()



# ----------------------------------------------------------------------------------------------------------------------
# THE TURN'S OWN TEMPERATURE IN A PASS (D7)
# ----------------------------------------------------------------------------------------------------------------------
C_VOL = 1.33e6                 # J/m3/K of bar at 70 K: Hastelloy's 150 J/kg/K at 8,890 kg/m3, taken for the solder too (lookup M3)


def c_vol(T):
    return 8890.0 * np.interp(T, [50, 60, 70, 80, 90, 100, 120], [75, 108, 150, 185, 212, 240, 280])


T_STEPS = (66.0, 68.0, 70.0, 72.0, 74.0, 76.0, 77.5, 79.0)


def heat_table(place, layers, tape):
    """J for each meter of turn and cycle against the turn's temperature at full current; beyond the turn's limit: nothing holds it."""
    out = []
    st = state_at(place, 1.0) if isinstance(place, dict) else r48.region_state(place, 1.0)
    for T in T_STEPS:
        sh = shares(st, layers, tape, T)
        if sh[2] >= 0.97:
            out.append((T, float('inf'), sh[2])); continue
        out.append((T, heat_case([st], layers, tape, T, nu=10, nw=10, steps=60)[0][0], sh[2]))
    return out


def pass_temp(tab, layers, v, h, perim, T0=70.0):
    """The turn's hottest moment in one pass at the speed v, with the coefficient h (W/m2/K) from the turn to nitrogen that stays at T0."""
    Ts = np.array([t for t, q, _ in tab if q < 1e9]); q = np.log([q for t, q, _ in tab if q < 1e9]); Tlim = Ts[-1]
    A = layers * PITCH * W_TAPE; f = v / (2 * TAU); t_end = L_PASS / v; dt = min(0.01, t_end / 400); T = T0; t = 0.0; Tm = T0
    while t < t_end:
        if T > Tlim + 0.5:
            return float('inf'), t
        P = math.exp(np.interp(T, Ts, q)) * f - h * perim * (T - T0)
        T += P * dt / (A * float(c_vol(T))); t += dt; Tm = max(Tm, T)
    return Tm, t_end


L_PASS = 9750.0


def part_temp():
    log = Log('bar_temp.txt'); W = winding3d(); out = {}
    log('How warm a turn gets in one pass (SIM, D7): its heat at full current, which grows as it warms, against what leaves it into nitrogen held at the starting temperature.')
    log('h: from the turn\'s metal to the liquid, the turn\'s insulation and the liquid\'s own film together, W/m2/K.  "over": the turn passes its limit and nothing brings it back.')
    vs = (500.0, 1000.0, 2000.0, 3500.0, 5000.0)
    # the place along the turn with the most heat, and round 48's active side
    q = [heat_case([state_at(p, 1.0)], 34.0, 'theva_ap', 70.0, nu=10, nw=10, steps=60)[0][0] for p in W['pts']]
    L = np.array([p['L'] for p in W['pts']]); k = int(np.argmax([x if p_['dist'] > 0.15 else 0.0 for x, p_ in zip(q, W['pts'])])); mean = float((np.array(q) * L).sum() / L.sum()); km = int(np.argmin(np.abs(np.array(q) - mean)))
    o = np.argsort(q); cs = np.cumsum(L[o]) / L.sum()
    log('  the share of a turn\'s length that makes less than: ' + ', '.join('%.0f %%: %.3f J/m' % (100 * x, q[o[int(np.searchsorted(cs, x))]]) for x in (0.5, 0.75, 0.9, 0.95)) + '.  The worst place is taken away from the sharp corners (0.15 m), which a wound coil does not have.')
    log('  34 tapes of Theva AP at 70 K, 5 km/s: mean along the turn %.3f J/m a cycle, most %.3f J/m (%s); a pass leaves %.0f and %.0f J on a meter of turn' % (mean, q[k], REG_NAME[W['pts'][k]['kind']], mean * 812.5, q[k] * 812.5))
    for tape, lay in (('theva_ap', 34.0), ('theva_ap', 45.0), ('theva_ap', 60.0), ('scst_w12', 21.0), ('scst_w12', 34.0)):
        for nm, p in (('the mean place', W['pts'][km]), ('the worst place', W['pts'][k])):
            tab = heat_table(p, lay, tape); per = 2 * (lay * PITCH + W_TAPE)
            for T0 in (70.0, 66.0):
                log('  %s, %.0f tapes, %s, nitrogen at %.0f K: J/m a cycle %s; with no cooling a pass at 5 km/s would warm it by %.1f K at the first rate' % (tape, lay, nm, T0, ' '.join('%.0f K %.3f' % (t, x) for t, x, _ in tab), np.interp(T0, [t for t, _, _ in tab], [min(x, 99) for _, x, _ in tab]) * 812.5 / (lay * PITCH * W_TAPE * float(c_vol(T0)))))
                for h in (0.0, 300.0, 1000.0, 3000.0, 10000.0):
                    r = [pass_temp(tab, lay, v, h, per, T0) for v in vs]
                    log('       h %6.0f | hottest at %s' % (h, ', '.join('%.1f km/s: %s' % (v / 1e3, 'over' if x[0] == float('inf') else '%.1f K' % x[0]) for v, x in zip(vs, r))))
                    out['%s|%.0f|%s|%.0f|%.0f' % (tape, lay, nm, T0, h)] = [x[0] if x[0] < 1e9 else None for x in r]
            jsave(out, 'bar_temp.json')
    log.close()



# ----------------------------------------------------------------------------------------------------------------------
# A TURN SPLIT INTO SEVERAL THIN STACKS WITH LIQUID BETWEEN THEM (D10)
# ----------------------------------------------------------------------------------------------------------------------
class Split:
    """k equal stacks side by side through their faces, gap apart, each carrying the same share of the turn's current at every
    moment (they change places from turn to turn within the coil, so that none is favored)."""

    def __init__(self, k, lay_each, gap, nu=None, nw=12):
        nu = nu or max(4, min(12, int(round(14 * lay_each / 30))) + 2)
        self.k, self.lay, self.one = k, lay_each, Bar(lay_each * PITCH, W_TAPE, nu, nw)
        b = self.one; d = lay_each * PITCH + gap; off = (np.arange(k) - (k - 1) / 2) * d
        self.u = np.concatenate([b.u + o for o in off]); self.w = np.tile(b.w, k); self.eu = np.tile(b.eu, k); self.ew = np.tile(b.ew, k); self.area = self.eu * self.ew
        self.N = len(self.u); self.who = np.repeat(np.arange(k), b.N)
        c = -MU0 / (4 * math.pi); n = b.N; self.M = np.zeros((self.N,) * 2); self.Gu = np.zeros_like(self.M); self.Gw = np.zeros_like(self.M)
        for i in range(k):
            for j in range(k):
                a, e = slice(i * n, (i + 1) * n), slice(j * n, (j + 1) * n)
                if i == j:
                    self.M[a, e], self.Gu[a, e], self.Gw[a, e] = b.M, b.Gu, b.Gw; continue
                d1 = self.u[a][:, None] - self.u[e][None, :]; d2 = self.w[a][:, None] - self.w[e][None, :]; r2 = d1 ** 2 + d2 ** 2
                self.M[a, e] = c * np.log(r2); self.Gu[a, e] = c * 2 * d2 / r2; self.Gw[a, e] = -c * 2 * d1 / r2
        self.M = 0.5 * (self.M + self.M.T)

    def heat(self, st, tape, T, steps=60, cycles=2):
        tab = tape_table(tape, T); scale = self.area / self.one.area.sum() * self.lay * W_TAPE * 100
        C = np.zeros((self.k, self.N)); C[self.who, np.arange(self.N)] = 1.0
        I_of, ext = state_fns(st); x = np.zeros(self.N); A0 = None; q = 0.0; out = []; bad = 0
        for n in range(cycles * steps + 1):
            th = 2 * math.pi * n / steps - math.pi / 2; bu, bw = ext(th); A = bu * self.w - bw * self.u
            if n == 0:
                A0 = A; continue
            cap = ic_of(tab, self.Gu @ x + bu, self.Gw @ x + bw) * scale
            s = solve_step(self.M, (A - A0) - self.M @ x, C, np.full(self.k, I_of(th) / self.k), cap, np.clip(x, -cap, cap))
            A0 = A
            if s is None:
                bad += 1; continue
            x = s[0]; q += float((x * s[1]).sum())
            if n % steps == 0:
                out.append(q); q = 0.0
        return out[-1], bad

    def share(self, st, tape, T):
        one = st['I'] * self.area / self.area.sum(); ic = ic_of(tape_table(tape, T), np.hypot(self.Gu @ one, st['Bu'][0]), np.hypot(self.Gw @ one, st['Bw'][0])) * W_TAPE * 100
        i = st['I'] / self.k / self.lay
        return i / ic.min(), i / float((ic * self.area).sum() / self.area.sum())


def film(dT):
    """W/m2/K of liquid nitrogen by natural convection at a bar 3 mm high, 7.96 m/s2: Nu = 0.615 (Gr Pr)^0.258 (lookup N8), nitrogen at 70 K and 0.5 MPa (N1)."""
    rho, cp, mu, k, beta, L = 839.47, 2011.0, 221.7e-6, 0.160, 5.8e-3, 3e-3
    ra = 7.96 * beta * max(dT, 1e-3) * L ** 3 / ((mu / rho) * (k / rho / cp))
    return 0.615 * ra ** 0.258 * k / L


def pass_split(tab, area, per, v, T0, hfac=1.0, s_now=1.0, film_on=True):
    Ts = np.array([t for t, q in tab if q < 1e9]); q = np.log([q for t, q in tab if q < 1e9]); f = v / (2 * TAU); t_end = L_PASS / v; dt = t_end / 600; T = T0; Tm = T0; E = 0.0
    for _ in range(600):
        if T > Ts[-1] + 0.5:
            return float('inf'), float('nan')
        P = math.exp(np.interp(T, Ts, q)) * f; E += P * dt
        T += (P - hfac * film(T - T0) * per * (T - T0)) * dt / (area * float(c_vol(T))); Tm = max(Tm, T)
    return Tm, E


def part_split():
    log = Log('bar_split.txt'); W = winding3d(); out = {}
    log('The turn split into several thin stacks of tape with liquid nitrogen between them (SIM, D10).  Each stack carries its share of the current; they change places in the coil.')
    log('Heat at full current, for a meter of turn and cycle; then the hottest moment of a pass at 5 km/s with the liquid\'s own film by natural convection, the metal bare to the liquid.')
    log('  film by natural convection: %.0f W/m2/K at 2 K, %.0f at 5 K' % (film(2.0), film(5.0)))
    pts = W['pts']; L = np.array([p['L'] for p in pts]); sel = list(range(0, len(pts), 4)); Ls = L[sel]
    for tape, totals in (('theva_ap', ((1, 34), (2, 17), (4, 8.5), (4, 10), (6, 6), (6, 8))), ('scst_w12', ((1, 21), (4, 5.5), (6, 4), (6, 5)))):
        for k, lay in totals:
            S = Split(k, float(lay), 3e-3); area = k * lay * PITCH * W_TAPE; per = k * 2 * (lay * PITCH + W_TAPE); t0 = time.time()
            q = []; sh = []; bad = 0
            for i in sel:
                h, b = S.heat(state_at(pts[i], 1.0), tape, 70.0); q.append(h); bad += b; sh.append(S.share(state_at(pts[i], 1.0), tape, 70.0))
            q = np.array(q); mean = float((q * Ls).sum() / Ls.sum()); inner = np.array([pts[i]['dist'] > 0.15 for i in sel]); kw = int(np.argmax(np.where(inner, q, 0))); km = int(np.argmin(np.abs(q - mean)))
            q6 = np.mean([S.heat(state_at(pts[i], 1 / 6.0), tape, 70.0)[0] * L[i] for i in sel[::3]]) / np.mean([L[i] for i in sel[::3]])
            log('  %s, %d stacks of %.1f tapes (%.0f in all, %.1f kg on a meter of ring): worst place %.2f of its limit, turn %.2f | heat %.3f J/m mean, %.3f worst, %.4f at 30 km/s (%d steps not settled, %.0f s)' % (
                tape, k, lay, k * lay, k * lay / 30 * r48.TAB['tape_kg_per_m_ring'], max(x[0] for x, y in zip(sh, inner) if y), max(x[1] for x, y in zip(sh, inner) if y), mean, q[kw], q6, bad, time.time() - t0))
            row = dict(k=k, lay=lay, mean=mean, worst=q[kw], q6=q6, share=max(x[0] for x, y in zip(sh, inner) if y), kg=k * lay / 30 * r48.TAB['tape_kg_per_m_ring'], per=per, area=area, pass_kJ=mean * r48.CYCLES_PASS * 2 * LOOPS_M * L.sum() / 5 / 1e3)
            for nm, i in (('mean place', sel[km]), ('worst place', sel[kw])):
                st = state_at(pts[i], 1.0); tab = []
                for T in T_STEPS:
                    tab.append((T, S.heat(st, tape, T)[0] if S.share(st, tape, T)[1] < 0.97 else float('inf')))
                for T0 in (70.0, 66.0):
                    r = {v: pass_split(tab, area, per, v, T0) for v in (1000.0, 2000.0, 5000.0)}
                    row['%s|%.0f' % (nm, T0)] = {v: x[0] if x[0] < 1e9 else None for v, x in r.items()}
                    log('       %-11s nitrogen at %.0f K: hottest at 1, 2 and 5 km/s: %s' % (nm, T0, ', '.join('over its limit' if x[0] == float('inf') else '%.1f K' % x[0] for x in r.values())))
            out['%s|%d|%.1f' % (tape, k, lay)] = row; jsave(out, 'bar_split.json')
    log.close()



def turned(p, s):
    """state_at with the tapes standing on edge in the end bands too: the field through the faces and along them change places."""
    st = state_at(p, s)
    return dict(st, Bu=st['Bw'], Bw=st['Bu']) if p['kind'] == 'end' else st


EDGE_CASES = (('theva_ap', 1, 34.0), ('theva_ap', 2, 17.0), ('theva_ap', 4, 8.5), ('theva_ap', 4, 10.0), ('scst_w12', 4, 5.5), ('scst_w12', 4, 8.0))


def part_edge():
    log = Log('bar_edge.txt'); W = winding3d(); out = {}; pts = W['pts']; L = np.array([p['L'] for p in pts]); sel = list(range(0, len(pts), 4)); Ls = L[sel]; sg = [1.0, 0.5, 0.25, 1 / 6.0]
    log('The end bands\' tapes turned on edge, the tape twisted a quarter turn in the leg (SIM, D10).  Everything else as in bar_split.txt.  1 stack or several, 3 mm of liquid between.')
    for tape, k, lay in EDGE_CASES:
        S = Split(k, lay, 3e-3); area = k * lay * PITCH * W_TAPE; per = k * 2 * (lay * PITCH + W_TAPE); t0 = time.time(); qs = []; by = None
        for s in sg:
            q = np.array([S.heat(turned(pts[i], s), tape, 70.0)[0] for i in sel]); qs.append(float((q * Ls).sum() / Ls.sum()))
            if s == 1.0:
                inner = np.array([pts[i]['dist'] > 0.15 for i in sel]); kw = int(np.argmax(np.where(inner, q, 0))); km = int(np.argmin(np.abs(q - qs[0])))
                by = {r: float(sum(q[j] * Ls[j] for j, i in enumerate(sel) if pts[i]['kind'] == r) / sum(Ls[j] for j, i in enumerate(sel) if pts[i]['kind'] == r)) for r in REGS}
        sh = max(S.share(turned(pts[i], 1.0), tape, 70.0)[0] for i in sel if pts[i]['dist'] > 0.15)
        turn = L.sum() / 5; e, site, m_ = launch_sum(sg, [q * LOOPS_M * turn for q in qs]); kg = k * lay / 30 * r48.TAB['tape_kg_per_m_ring']
        log('  %s, %d x %.1f tapes, %.1f kg on a meter of ring: worst place at %.2f of its limit | %.3f J/m mean, %.3f worst (%s); active %.3f, end runs %.3f, legs %.3f | tape alone %.1f MJ a site, %.1f kJ on a meter, launch and braking (%.0f s)' % (
            tape, k, lay, kg, sh, qs[0], q_max(S, pts, sel[kw], tape), REG_NAME[pts[sel[kw]]['kind']], by['act'], by['end'], by['leg'], site, m_ / 1e3, time.time() - t0))
        row = dict(k=k, lay=lay, kg=kg, share=sh, q=qs, by=by, site=site, m=m_, E=e, per=per, area=area, pass_kJ=qs[0] * r48.CYCLES_PASS * 2 * LOOPS_M * turn / 1e3)
        for nm, i in (('mean place', sel[km]), ('worst place', sel[kw])):
            st = turned(pts[i], 1.0); tab = [(T, S.heat(st, tape, T)[0] if S.share(st, tape, T)[1] < 0.97 else float('inf')) for T in T_STEPS]; row['tab ' + nm] = tab
            for T0 in (70.0, 66.0):
                r = [[pass_split(tab, area, per, v, T0, hf)[0] for v in (1000.0, 2000.0, 5000.0)] for hf in (1.0, 0.5, 0.0)]
                row['%s|%.0f' % (nm, T0)] = [[x if x < 1e9 else None for x in a] for a in r]
                log('       %-11s nitrogen at %.0f K, hottest at 1, 2, 5 km/s: %s; with half that film %s; with none %s' % (nm, T0, *[' '.join('over' if x == float('inf') else '%.1f' % x for x in a) for a in r]))
        out['%s|%d|%.1f' % (tape, k, lay)] = row; jsave(out, 'bar_edge.json')
    log.close()


def q_max(S, pts, i, tape):
    return S.heat(turned(pts[i], 1.0), tape, 70.0)[0]



def main():
    parts = [p.upper() for p in sys.argv[1:]] or list(PARTS)
    for p in parts:
        t0 = time.time(); PARTS[p](); print('   part %s: %.1f min' % (p, (time.time() - t0) / 60), flush=True)


PARTS = dict(CHK=part_chk, FIELD=part_field, COUNT=part_count, HEAT=part_heat, SOLDER=part_solder, HARM=part_harm, TEMP=part_temp, SPLIT=part_split, EDGE=part_edge)

if __name__ == '__main__':
    main()
