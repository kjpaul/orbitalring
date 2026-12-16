"""Round 47, Part D and Part E item 2 only (Paul's ruling of 16 December): the spread release, tried on equal terms.

  python tools/round47_spread_release.py [CHK DRUN D]

  CHK   the smooth reference against the stepped one made in many steps, and the hold function
  DRUN  the release runs (round 35's fine model, 3 processes; each run is kept in runs/round47_logs/drun/)
  D     the tables of Part D and the verdict of Part E item 2, from the kept runs

The release model is round 35's release_case, as round 44 Part F used it and with the same plan: 400 km of casing and
cable in 20 m pieces, the sled at 30 km/s, round 44's carried sled.  Round 35's source is read, a few lines are put in,
and the result is run in round 35's own module.  Nothing in round 35's or round 44's files is changed.

What is put in (derivation D1 to D3 in docs/round47_derivations_2026-12.md):
  par['hold_pts']   what the craft's hold really does: the share of the craft's pull still on the sled against the time
                    after the planned moment, as points joined by straight lines; two points at one time are a jump
  par['plan_pts']   the same for the plan: the tracks' pull for the craft and the casing's planned movement follow it
  par['ref_T']      s: the reference is made for a release spread evenly over this time (0: at once)
  par['ref_mode']   'smooth': the mean over the spread worked out exactly (D2); 'steps': the mean of releases
                    par['ref_dt'] apart, as round 44 made it (0.2 s)
  par['ref_shift']  s: the reference is made for a release this much earlier ("the tracks following the craft")
  par['ref_scale']  the release's part of the reference times this (the reference made for a heavier or lighter craft)
"""
import os as _os, sys as _sys
ROOT = _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))
_sys.path.insert(0, ROOT)
_sys.path.insert(0, _os.path.join(ROOT, 'tools'))
import json
import math
import os
import pickle
import sys
import time

import numpy as np

import round44_fed_floor as r44

r37 = r44.r37
LOGS = os.path.join(ROOT, 'runs', 'round47_logs')
DRUN = os.path.join(LOGS, 'drun')
os.makedirs(DRUN, exist_ok=True)
M_SC, L_CRAFT, ZONE, U_REL, M_REST = r44.M_SC, r44.L_CRAFT, r44.ZONE, r44.U_REL, r44.M_REST
GAP_CABLE, GAP_PROTECT = r44.GAP_CABLE, r44.GAP_PROTECT


class Log(r37.Log):
    def __init__(self, name):
        self.path = os.path.join(LOGS, name)
        self.f = open(self.path, 'w', encoding='utf-8')
        self('%s   (tools/round47_spread_release.py, %s)' % (name, time.strftime('%Y-%m-%d %H:%M')))


def jsave(obj, name):
    json.dump(obj, open(os.path.join(LOGS, name), 'w'), indent=1, default=float)


# ----------------------------------------------------------------------------------------------------------------------
# The hold as a function of time (D1), and the smooth reference of a spread release (D2)
# ----------------------------------------------------------------------------------------------------------------------
class Hold:
    """The share of the craft's pull that is on the sled, against the time after the planned moment.  Points joined by
    straight lines; two points at the same time are a jump.  Before the first point and after the last it stays."""

    def __init__(self, pts):
        pts = [(float(a), float(b)) for a, b in pts]
        self.pts = pts
        self.jumps, tc, hc, off = [], [], [], 0.0
        for i, (t, h) in enumerate(pts):
            if i and t < pts[i - 1][0] - 1e-12:
                raise ValueError('the points of a hold have to follow in time')
            if i and abs(t - pts[i - 1][0]) < 1e-12:
                J = h - pts[i - 1][1]
                self.jumps.append((t, J))
                off += J
                continue
            tc.append(t)
            hc.append(h - off)
        self.tc, self.hc = np.array(tc), np.array(hc)
        self.first = hc[0]
        self.segs = [(tc[i], tc[i + 1], (hc[i + 1] - hc[i]) / (tc[i + 1] - tc[i])) for i in range(len(tc) - 1) if hc[i + 1] != hc[i]]

    def cont(self, tau):
        """The part with no jumps (an array of times)."""
        return np.interp(tau, self.tc, self.hc)

    def __call__(self, tau):
        return float(np.interp(tau, self.tc, self.hc)) + sum(J for tj, J in self.jumps if tau >= tj - 1e-9)


class SpreadRef:
    """Round 35's reference (PairStep) for a release spread evenly over Tp, worked out exactly (D2): the mean over the
    spread of the reference of a release at once, each moved to its own moment and its own place on the track.  For one
    wavenumber the reference of a release at once is Ap exp(s+ tau) before it and P exp(i k V tau) + Am exp(s- tau)
    after it; the mean over starts s in 0..Tp of exp(i k V s) g(tau - s) is a sum of the same exponentials."""

    def __init__(self, step, Tp, rs=0.0):
        self.s, self.Tp, self.rs = step, float(Tp), float(rs)
        k = step.k
        self.ph = np.exp(-step.ikV * rs)
        self.dp = np.where(k > 0, step.ikV - step.sp, 1.0)
        self.dm = np.where(k > 0, step.ikV - step.sm, 1.0)

    def fields(self, tau):
        s, Tp = self.s, self.Tp
        tp = tau + self.rs
        s1 = min(max(tp, 0.0), Tp)
        z = np.zeros(s.k.size, dtype=complex)
        c, ct, ctt = z.copy(), z.copy(), z.copy()
        m0 = (0.0, 0.0, 0.0)
        if s1 < Tp:                                   # the part of the spread that is still to come
            w = s.Ap * (np.exp(s.sp * (tp - Tp) + s.ikV * Tp) - np.exp(s.sp * (tp - s1) + s.ikV * s1)) / self.dp / Tp
            c += w; ct += s.sp * w; ctt += s.sp**2 * w
        if s1 > 0:                                    # the part that has been let go
            e1 = s.P * np.exp(s.ikV * tp) * (s1 / Tp)
            w = s.Am * (np.exp(s.sm * (tp - s1) + s.ikV * s1) - np.exp(s.sm * tp)) / self.dm / Tp
            c += e1 + w; ct += s.ikV * e1 + s.sm * w; ctt += s.ikV**2 * e1 + s.sm**2 * w
            m0 = (s.acc0 / (6 * Tp) * (tp**3 - (tp - s1)**3), s.acc0 / (2 * Tp) * (tp**2 - (tp - s1)**2), s.acc0 * s1 / Tp)
        c, ct, ctt = c * self.ph, ct * self.ph, ctt * self.ph
        N = s.N
        out = [np.fft.irfft(x, N) + m for x, m in zip((c, ct, ctt), m0)]
        out.append(np.fft.irfft(1j * s.k * c, N))
        return out


_REL = {}


def release_y():
    """Round 35's release_case with the hold, the plan and the reference given as the module's head says."""
    if 'f' in _REL:
        return _REL['f']
    import inspect
    import round35_plan as r35
    src = inspect.getsource(r35.release_case)

    def sub(a, b, n=1, first=False):
        nonlocal src
        if src.count(a) != n:
            raise SystemExit('round 35 has changed: %d of %r' % (src.count(a), a[:60]))
        src = src.replace(a, b, 1) if first else src.replace(a, b)
    sub("def release_case(par):", "def release_case_y(par):")
    sub("    delay = par.get('delay', 0.0)\n", """    delay = par.get('delay', 0.0)
    _once = ((0.0, 1.0), (0.0, 0.0))
    _plan = _Hold47(par.get('plan_pts', _once))
    _real = _Hold47(par.get('hold_pts', par.get('plan_pts', _once)))
    _rT, _rs, _rdt, _rsc, _rmode = par.get('ref_T', 0.0), par.get('ref_shift', 0.0), par.get('ref_dt', 0.2), par.get('ref_scale', 1.0), par.get('ref_mode', 'smooth')
    _np = max(1, int(round(_rT / _rdt)))
    _robj = {}

    def _one(tau, back):
        # the reference for a release that comes `back` seconds before the planned moment: earlier in time, and that much farther back along the track
        f_ = step.fields(tau + back)
        k_ = int(round(V * back / d))
        return [np.roll(np.asarray(x_, dtype=float), k_) for x_ in f_] if k_ else f_

    def _fields(tau):
        if _rT <= 0:
            f_ = _one(tau, _rs)
        elif _rmode == 'steps':
            acc = None
            for i_ in range(_np):
                g_ = _one(tau, _rs - (i_ + 0.5) * _rT / _np)
                acc = [np.array(x_, dtype=float) for x_ in g_] if acc is None else [a_ + b_ for a_, b_ in zip(acc, g_)]
            f_ = [a_ / _np for a_ in acc]
        else:
            if 'o' not in _robj:
                _robj['o'] = _SpreadRef47(step, _rT, _rs)
            f_ = _robj['o'].fields(tau)
        return [x_ * _rsc for x_ in f_] if _rsc != 1.0 else f_
""")
    sub("    w_node[near] = bef[near] / tot[near].max()\n", """    w_node[near] = bef[near] / tot[near].max()
    _w0c = 1.0 - w_node                 # the share of the craft's push that a meter of casing does NOT get, for a release at once at x_r
    _C = np.concatenate(([0.0], np.cumsum(0.5 * (_w0c[1:] + _w0c[:-1]) * np.diff(xk))))

    def _Cat(u):
        return np.where(u < xk[0], u - xk[0], np.interp(u, xk, _C))

    w_node = np.full(nk, _plan.first)
    for ta_, tb_, m_ in _plan.segs:                 # a part of the plan that falls evenly: the mean of releases at once through it, each with the craft's own length
        w_node = w_node + (m_ / V) * (_Cat(xk + V * tb_) - _Cat(xk + V * ta_))
    for tj_, J_ in _plan.jumps:
        w_node = w_node + J_ * np.interp(xk + V * tj_, xk, _w0c, left=1.0, right=0.0)
    if par.get('_w_only'):
        return dict(xk=xk, x_r=x_r, w0c=_w0c, w=w_node)
""")
    sub("        c, ct, ctt, cx = step.fields(-t_r)\n", "        c, ct, ctt, cx = _fields(-t_r)\n")
    sub("        c, ct, ctt, cx = step.fields(t - t_r)\n", "        c, ct, ctt, cx = _fields(t - t_r)\n")
    sub("            q = own + (0.0 if released else 1.0) * qc\n", "            q = own + _real(t - t_r) * qc\n", n=2, first=True)
    sub("            a_new = (cmd - q) / M_CASING\n", "            a_new = (cmd - (own + _plan(t - t_r) * qc)) / M_CASING\n")
    sub("            state['R'] = cc * (w_node - (0.0 if released else 1.0))\n", "            state['R'] = cc * (w_node - _plan(t - t_r))\n")
    ns = r35.__dict__
    ns['_Hold47'], ns['_SpreadRef47'] = Hold, SpreadRef
    exec(compile(src, 'round35_release_case_y', 'exec'), ns)
    _REL['f'] = ns['release_case_y']
    return _REL['f']


# ----------------------------------------------------------------------------------------------------------------------
# The cases
# ----------------------------------------------------------------------------------------------------------------------
A_REL = float(r44.a_at(U_REL))          # m/s2: the craft's outward acceleration on the sled at the release
N_LINES = 8                              # the craft held by this many lines, each on its own spool [ASSUMED]
E_LINE, S_WORK, S_BREAK, RHO_LINE = 500e9, 12.5e9, 25e9, 1700.0      # the book's yarn (Chapter 3): modulus [the book's assumption], working stress, strength, density
LINE_MARGIN = 1.5                        # the lines are sized for this many times the craft's pull (round 44)
L_LINE0 = 5.0                            # m of line between a spool and the craft before the release [ASSUMED, round 44's]
LONG = dict(span=700e3, x_r=546e3, t_end=17.0)


def once(late=0.0, frac=1.0):
    return ((late, 1.0), (late, 1.0 - frac))


def ramp(T, late=0.0, frac=1.0):
    return ((late, 1.0), (late + T, 1.0 - frac))


def parts(T, n, late=0.0):
    """n equal parts let go one after another through T, each at the middle of its own step."""
    p = []
    for i in range(n):
        t = late + (i + 0.5) * T / n
        p += [(t, 1.0 - i / n), (t, 1.0 - (i + 1) / n)]
    return tuple(p)


def stuck(T, f, n=N_LINES):
    """One of n spools stops when the share f of its line is paid out.  Its line then takes load as the craft moves on,
    until it parts at the yarn's strength; after that its share is gone (D5).  Returns the points, and what happened."""
    ts = T * f ** (1.0 / 3.0)                           # the line paid out goes as the time cubed
    v_rel = A_REL * ts * ts / (2 * T)
    L = L_LINE0 + A_REL * ts**3 / (6 * T)
    strain_full = (S_WORK / LINE_MARGIN) / E_LINE        # the line's strain when it carries its full share
    top = S_BREAK / (S_WORK / LINE_MARGIN)               # the load at which it parts, over its full share
    rise = top - (1.0 - ts / T)
    dt_b = rise * strain_full * L / v_rel
    h0 = 1.0 - ts / T
    tb = ts + dt_b
    hb = 1.0 - tb / T
    pts = ((0.0, 1.0), (ts, h0), (tb, hb + (top - hb) / n), (tb, hb * (n - 1) / n), (T, 0.0))
    if tb >= T:                                          # the line does not part before the others are done
        pts = ((0.0, 1.0), (ts, h0), (T, (top - rise * (tb - T) / dt_b) / n))
    return pts, dict(t_stick=ts, v_rel=v_rel, line=L, t_part=tb, dt=dt_b, top=top)


def parted(T, t0, n=N_LINES):
    """One of n lines parts at t0 into the spread; the others go on as planned."""
    h0 = 1.0 - t0 / T
    if t0 <= 0:
        return ((0.0, 1.0), (0.0, (n - 1) / n), (T, 0.0))
    return ((0.0, 1.0), (t0, h0), (t0, h0 * (n - 1) / n), (T, 0.0))


def fade(T, phi, m=60):
    """Every brake loses friction as it heats: the pull is the planned one times 1 - phi t / T."""
    t = np.linspace(0.0, T, m + 1)
    return tuple((float(a), float((1 - a / T) * (1 - phi * a / T))) for a in t)


def bounce(t_open, zeta, dt=0.002):
    """The main hold opens t_open before the planned moment, and the lines (spools locked, carrying nothing until then)
    catch the craft: the pull on the sled swings about the craft's own as 1 - cos(w t), then the lines let go as planned."""
    A = LINE_MARGIN * 1.0 / S_WORK                       # m2 of line for each newton of the craft's pull
    w = math.sqrt(E_LINE * A * A_REL / L_LINE0)          # rad/s: sqrt(k / m) with k = E A F / L and F = m a
    t = np.arange(0.0, t_open, dt)
    h = 1.0 - np.exp(-zeta * w * t) * np.cos(w * t)
    pts = [(-t_open - 1e-6, 1.0)] + [(float(a - t_open), float(b)) for a, b in zip(t, h)]
    last = pts[-1][1]
    pts += [(0.0, last), (0.0, 0.0)]
    return tuple(pts), dict(w=w, hz=w / 2 / math.pi, stretch=A_REL / w**2, peak=float(h.max()))


CASES = {}


def _add(name, **kw):
    CASES[name] = kw


# D1: the reference and the pull made the same way
_add('at once')
for T in (0.3, 1.0, 3.0):
    _add('smooth %g s' % T, plan_pts=ramp(T), ref_T=T)
for dtr in (0.2, 0.1):
    _add('1 s, reference in steps of %g s' % dtr, plan_pts=ramp(1.0), ref_T=1.0, ref_mode='steps', ref_dt=dtr)
_add('1 s in 5 parts, all in the same steps', plan_pts=parts(1.0, 5), ref_T=1.0, ref_mode='steps', ref_dt=0.2)
# NOT RUN (each costs an hour or more of this machine, and the two above with the checks of CHK answer the question):
#   '1 s, reference in steps of 0.05 s', '3 s, reference in steps of 0.2 s' (round 44's own run stands for it), '3 s in 15 parts, all in the same steps'
_add('control: no release', plan_pts=((0.0, 1.0), (1.0, 1.0)), ref_scale=0.0)      # the sled keeps its craft and the plan has it so: what the model leaves by itself
_add('long: at once', **LONG)
_add('long: smooth 3 s', plan_pts=ramp(3.0), ref_T=3.0, **LONG)
_add('long: smooth 10 s', plan_pts=ramp(10.0), ref_T=10.0, **LONG)
_add('long: at once, 0.01 s late', hold_pts=once(0.01), **LONG)      # how far a hold that is 10 ms late goes on growing after the 7.6 s of a short run
# checks against round 44's own runs
_add('check: at once, 0.01 s late', hold_pts=once(0.01))
_add('check: at once, 0.01 s late, tracks follow', ref_shift=0.01)
# D2: a spread that is mistimed
LATES = (0.01, 0.1, 1.0, -0.01, -0.1, -1.0)
for T in (1.0, 3.0):
    for la in LATES:
        w = '%g s %s' % (abs(la), 'late' if la > 0 else 'early')
        _add('smooth %g s, %s' % (T, w), plan_pts=ramp(T), hold_pts=ramp(T, late=la), ref_T=T)
        _add('smooth %g s, %s, tracks follow' % (T, w), plan_pts=ramp(T), ref_T=T, ref_shift=la)
for la in (-0.01, -0.1, 0.03, 0.003):
    w = '%g s %s' % (abs(la), 'late' if la > 0 else 'early')
    _add('at once, %s' % w, hold_pts=once(la))
for la in (0.03, 0.003, -0.01):
    w = '%g s %s' % (abs(la), 'late' if la > 0 else 'early')
    _add('at once, %s, tracks follow' % w, ref_shift=la)
# D3: more points for the tolerance in time
for T in (1.0, 3.0):
    for la in (0.03, 0.3):
        _add('smooth %g s, %g s late' % (T, la), plan_pts=ramp(T), hold_pts=ramp(T, late=la), ref_T=T)
        _add('smooth %g s, %g s late, tracks follow' % (T, la), plan_pts=ramp(T), ref_T=T, ref_shift=la)
# D4: what a spread does not help
_add('at once, hold stays shut', hold_pts=once(0.0, frac=0.0))
for T in (1.0, 3.0):
    _add('smooth %g s, hold stays shut' % T, plan_pts=ramp(T), hold_pts=ramp(T, frac=0.0), ref_T=T)
for x in (0.01, 0.03, 0.05):
    # the model is linear in what is out of step, so 3 % is run for each release and 1 % and 5 % for the 1 s spread only, as the proof
    if x == 0.03:
        _add('at once, %g %% of the craft stays' % (100 * x), hold_pts=once(0.0, frac=1 - x))
        _add('at once, reference for a craft %g %% heavier' % (100 * x), ref_scale=1 + x)
    for T in (1.0, 3.0):
        if x == 0.03 or T == 1.0:
            _add('smooth %g s, %g %% of the craft stays' % (T, 100 * x), plan_pts=ramp(T), hold_pts=ramp(T, frac=1 - x), ref_T=T)
            _add('smooth %g s, reference for a craft %g %% heavier' % (T, 100 * x), plan_pts=ramp(T), ref_T=T, ref_scale=1 + x)
# D5: the lines as both
FAULT = {}
for z in (0.0, 0.1):
    p, info = bounce(1.0, z)
    FAULT['main hold opens 1 s early, lines slack, damping %g' % z] = info
    _add('main hold opens 1 s early, lines slack, damping %g' % z, hold_pts=p)
for T in (1.0, 3.0):
    for f in (0.1, 0.5, 0.9):
        p, info = stuck(T, f)
        FAULT['%g s, a spool sticks at %g of its travel' % (T, f)] = info
        _add('%g s, a spool sticks at %g of its travel' % (T, f), plan_pts=ramp(T), hold_pts=p, ref_T=T)
    for t0 in (0.0, 0.5):
        _add('%g s, a line parts at %g of the time' % (T, t0), plan_pts=ramp(T), hold_pts=parted(T, t0 * T), ref_T=T)
    for phi in (0.1, 0.3):
        _add('%g s, brakes fade by %g' % (T, phi), plan_pts=ramp(T), hold_pts=fade(T, phi), ref_T=T)
    _add('%g s, brakes fade by 0.3, tracks follow' % T, plan_pts=fade(T, 0.3), ref_T=T)


# Cases that are defined above and were NOT RUN in this round, for the machine's time.  The model is linear in what is out of step, so an early hold is a late
# one with the sign turned (two early runs are kept as the proof), and 1 % and 5 % follow from 3 % (one 5 % run is kept as the proof).
NOT_RUN = (
    '1 s, brakes fade by 0.1',
    '3 s, a line parts at 0 of the time',
    '3 s, a spool sticks at 0.1 of its travel',
    '3 s, a spool sticks at 0.9 of its travel',
    '3 s, brakes fade by 0.1',
    '3 s, brakes fade by 0.3, tracks follow',
    'at once, 0.003 s late, tracks follow',
    'at once, 0.01 s early, tracks follow',
    'at once, 0.03 s late',
    'at once, 0.03 s late, tracks follow',
    'at once, 0.1 s early',
    'at once, hold stays shut',
    'main hold opens 1 s early, lines slack, damping 0.1',
    'smooth 1 s, 0.01 s early',
    'smooth 1 s, 0.01 s early, tracks follow',
    'smooth 1 s, 0.03 s late, tracks follow',
    'smooth 1 s, 0.1 s early, tracks follow',
    'smooth 1 s, 0.3 s late',
    'smooth 1 s, 0.3 s late, tracks follow',
    'smooth 1 s, 1 % of the craft stays',
    'smooth 1 s, 1 s early',
    'smooth 1 s, 1 s early, tracks follow',
    'smooth 1 s, reference for a craft 1 % heavier',
    'smooth 1 s, reference for a craft 5 % heavier',
    'smooth 3 s, 0.01 s early',
    'smooth 3 s, 0.01 s early, tracks follow',
    'smooth 3 s, 0.03 s late, tracks follow',
    'smooth 3 s, 0.1 s early',
    'smooth 3 s, 0.1 s early, tracks follow',
    'smooth 3 s, 0.3 s late, tracks follow',
    'smooth 3 s, 1 s early',
    'smooth 3 s, 1 s early, tracks follow',
)
for _n in NOT_RUN:
    CASES.pop(_n, None)


def _file(name):
    return os.path.join(DRUN, name.replace(' ', '_').replace(',', '').replace(':', '').replace('%', 'pc') + '.pkl')


def run35(par):
    """Round 35's release with round 44's carried sled on it (the same plan as round 44 Part F)."""
    import round35_plan as r35
    c = r44.carried()
    extra = (c['m_sled'] - 5.0) * ZONE
    keep = (r35.CRAFT_KG, r35.CRAFT_LEN, r35.SLED_KGM)
    try:
        r35.CRAFT_KG, r35.CRAFT_LEN, r35.SLED_KGM = M_SC + extra, L_CRAFT, M_REST + 5.0
        return release_y()(par)
    finally:
        r35.CRAFT_KG, r35.CRAFT_LEN, r35.SLED_KGM = keep


def d_case(name):
    p = _file(name)
    if os.path.exists(p):
        return pickle.load(open(p, 'rb'))
    kw = dict(CASES[name])
    t_end = kw.pop('t_end', 7.6)
    snaps = tuple(float(x) for x in np.round(np.arange(-3.0, t_end + 0.01, 0.1), 2))
    par = dict(V=U_REL, snaps=snaps, t_pre=3.2)
    par.update(kw)
    r = run35(par)
    xi = np.arange(-150e3, 150e3 + 1, 40.0)
    ts = np.array(sorted(r['snaps']))
    E = np.zeros((len(ts), len(xi)), dtype=np.float32)
    s0 = r['snaps'][ts[0]]
    xin = s0['x'][s0['inner']]
    xp = np.arange(40.0 * math.ceil(xin.min() / 40.0), xin.max(), 40.0)       # places along the track from the place of release, all that the model counts
    EP = np.zeros((len(ts), len(xp)), dtype=np.float32)
    for i, t_ in enumerate(ts):
        s_ = r['snaps'][t_]
        ok = s_['inner']
        E[i] = np.interp(xi, (s_['x'] - s_['xs'])[ok], s_['err'][ok], left=0.0, right=0.0)
        EP[i] = np.interp(xp, s_['x'][ok], s_['err'][ok])
    o = dict(name=name, par={k_: v for k_, v in par.items() if k_ != 'snaps'}, t_r=r['t_r'], t_end=r['t_end'], f_craft=r['f_craft'], peak_before=r['peak_before'], peak_after=r['peak_after'],
             stopped=r['stopped'], names=r['names'], series={k_: np.asarray(v, dtype=np.float32) for k_, v in r['series'].items()}, ts=ts, xi=xi, E=E, xp=xp, EP=EP, wall=r['wall'], zone=r['zone'])
    pickle.dump(o, open(p, 'wb'))
    return o


def part_drun(only=None):
    from multiprocessing import Pool
    t0 = time.time()
    todo = [n for n in CASES if not os.path.exists(_file(n)) and (only is None or any(k in n for k in only))]
    def rank(n):
        if n.startswith('check'):
            return 0
        if n in ('long: at once', 'long: smooth 3 s', 'control: no release', 'smooth 1 s', 'smooth 3 s', 'smooth 0.3 s', 'at once'):
            return 1                          # these two say whether the error far from the release belongs to the end of the model's stretch
        if 'early' in n or 'late' in n:
            return 2
        if 'stays' in n or 'heavier' in n or 'shut' in n:
            return 4
        if n.startswith('long'):
            return 5
        return 3
    order = {n: i for i, n in enumerate(CASES)}
    todo.sort(key=lambda n: (rank(n), order[n]))
    print('%d runs to make, %d kept' % (len(todo), len(CASES) - len(todo)), flush=True)
    with Pool(3) as pool:
        for o in pool.imap_unordered(d_case, todo):
            s = o['series']
            print('   %-58s %5.0f s  largest gap error %8.2f mm%s' % (o['name'], o['wall'], 1e3 * float(np.nanmax(s['err'])), '' if o['stopped'] is None else '  STOPPED at %.2f s' % o['stopped']), flush=True)
    print('DRUN %.0f min' % ((time.time() - t0) / 60), flush=True)


# ----------------------------------------------------------------------------------------------------------------------
# CHK
# ----------------------------------------------------------------------------------------------------------------------
def part_chk():
    log = Log('partCHK_checks.txt')
    import round35_plan as r35
    log('1. THE HOLD AS POINTS.  A release at once: before %.0f, after %.0f.  A spread over 1 s at 0.25 s: %.2f.  Five parts through 1 s at 0.45 s: %.1f.'
        % (Hold(once())(-0.1), Hold(once())(0.0), Hold(ramp(1.0))(0.25), Hold(parts(1.0, 5))(0.45)))
    log()
    log('2. THE SMOOTH REFERENCE (D2) against the mean of releases made one after another, for a pull like the craft\'s (625 MN on 200 m, 30 km/s).')
    N, d, V = 32768, 20.0, U_REL
    x = d * np.arange(N)
    f0 = np.where(np.abs(x - 300e3) < 100.0, -625e6 / 200.0, 0.0)
    st = r35.PairStep(V, f0, d)
    log('   %8s %8s | %14s %14s %14s | %12s' % ('spread', 'at, s', 'smooth, mm', '100 steps, mm', '0.2 s steps, mm', 'difference'))
    res = []
    for Tp in (1.0, 3.0):
        sm = SpreadRef(st, Tp)
        for tau in (-1.0, 0.3 * Tp, 0.7 * Tp, Tp + 1.0, Tp + 4.0):
            a = sm.fields(tau)
            out = {}
            n44 = int(round(Tp / 0.2))
            for n in (100, n44):
                acc = None
                for i in range(n):
                    back = -(i + 0.5) * Tp / n
                    g = st.fields(tau + back)
                    k_ = int(round(V * back / d))
                    g = [np.roll(np.asarray(y), k_) for y in g]
                    acc = g if acc is None else [p + q for p, q in zip(acc, g)]
                out[n] = [p / n for p in acc]
            sl = slice(int(150e3 / d), int(450e3 / d))
            amp = float(np.abs(a[0][sl] - a[0][sl].mean()).max())
            d100 = float(np.abs((a[0] - out[100][0])[sl]).max())
            d5 = float(np.abs((a[0] - out[n44][0])[sl]).max())
            res.append(dict(Tp=Tp, tau=tau, amp=amp, d100=d100, d5=d5))
            log('   %8.0f %8.2f | %14.3f %14.3f %14.3f | %9.4f mm' % (Tp, tau, amp * 1e3, float(np.abs(out[100][0][sl] - out[100][0][sl].mean()).max()) * 1e3,
                                                                    float(np.abs(out[n44][0][sl] - out[n44][0][sl].mean()).max()) * 1e3, d100 * 1e3))
    log('   (the size is the reference\'s largest departure from its own mean between 150 and 450 km; the difference is smooth less 100 steps.)')
    log('   Round 44\'s reference in steps of 0.2 s differs from the smooth one by up to %.2f mm for 1 s and %.2f mm for 3 s.' % (
        1e3 * max(r['d5'] for r in res if r['Tp'] == 1.0), 1e3 * max(r['d5'] for r in res if r['Tp'] == 3.0)))
    log()
    log('3. THE TRACKS\' SHARE ALONG A SPREAD (D1).  For a release at once, round 35 gives each meter of casing near the place of release the share of the craft\'s')
    log('   push that it has had.  For a spread the plan here is the mean of that over the spread.')
    w = run35(dict(V=U_REL, _w_only=True, plan_pts=ramp(1.0)))
    xk, x_r, w0c, wr = w['xk'], w['x_r'], w['w0c'], w['w']
    trapz = getattr(np, 'trapezoid', None) or np.trapz
    shift = float(trapz(w0c, xk)) - (x_r - xk[0])
    on = np.nonzero((w0c > 1e-6) & (w0c < 1 - 1e-6))[0]
    sharp = np.clip(1.0 - (x_r - xk) / (U_REL * 1.0), 0.0, 1.0)
    log('   A release at once: the share changes over %.0f m of casing, and its middle lies %.1f m from the planned place.' % (xk[on[-1]] - xk[on[0]] + (xk[1] - xk[0]), shift))
    log('   A spread over 1 s: the share falls over 30 km.  Against a straight fall that ignores the craft\'s length it differs by up to %.4f, which is %.1f m of track,' % (float(np.abs(wr - sharp).max()), float(np.abs(wr - sharp).max()) * U_REL))
    log('   and %.1f ms of the spread.  The tracks\' share at the planned place %.4f, 15 km on %.4f, 30 km on %.4f.' % (
        1e3 * float(np.abs(wr - sharp).max()), float(np.interp(x_r, xk, wr)), float(np.interp(x_r - 15e3, xk, wr)), float(np.interp(x_r - 30e3, xk, wr))))
    res.append(dict(w_shift=shift, w_diff=float(np.abs(wr - sharp).max())))
    jsave(res, 'partCHK.json')
    log.close()


# ----------------------------------------------------------------------------------------------------------------------
# PART D: the tables
# ----------------------------------------------------------------------------------------------------------------------
R44_FRUN = os.path.join(ROOT, 'runs', 'round44_logs', 'frun')
BRAKE_J_KG = 1.64e6                      # J/kg: carbon as a brake's heat store, for a brake that is used again [Bok 1973, K1]
MU_BRAKE = (0.22, 0.37)                  # carbon brake discs, friction at rest: the lowest and highest of three discs [Zhao et al. 2022, K2]
RHO_BRAKE = 1780.0                       # kg/m3, a carbon brake disc [Zhao et al. 2022, K2]
JANAF_T = (298.15, 400.0, 600.0, 800.0, 1000.0, 1200.0, 1300.0, 1400.0, 1600.0, 1800.0, 2000.0)     # K, graphite [NIST-JANAF, K3]
JANAF_H = (0.0, 1.039, 3.943, 7.637, 11.795, 16.240, 18.539, 20.879, 25.658, 30.547, 35.525)        # kJ/mol above 298.15 K
M_CARBON = 12.011e-3                     # kg/mol [the standard atomic weight, not looked up in this round]
DRUM_R = 1.0                             # m, a spool's radius [ASSUMED]
BAND_STRAIN = 0.005                      # the bending strain allowed in the line as it lies on the spool [ASSUMED: a fifth of the yarn's 2.5 % working strain]
EMIS_CARBON = 0.8                        # [ASSUMED, not looked up]
SIGMA_SB = 5.670374e-8                   # W/m2/K4


def got(name):
    p = _file(name)
    if not os.path.exists(p):
        return None
    o = pickle.load(open(p, 'rb'))
    return None if o.get('dummy') else o


def got44(name):
    p = os.path.join(R44_FRUN, name.replace(' ', '_').replace(',', '') + '.pkl')
    return pickle.load(open(p, 'rb')) if os.path.exists(p) else None


def peak(o, t_max=None):
    """Largest gap error (m), when (s after the planned moment), where; up to t_max if given."""
    s = o['series']
    e, t = np.asarray(s['err'], dtype=float), np.asarray(s['t'], dtype=float)
    if t_max is not None:
        e = np.where(t <= t_max + 1e-6, e, 0.0)
    k = int(np.nanargmax(e))
    pa = o['peak_after']
    return float(e[k]), float(t[k]), max(pa, key=lambda n_: pa[n_])


def first_over(o, lim):
    s = o['series']
    i = np.nonzero((s['t'] >= -1.5) & (s['err'] > lim))[0]
    return float(s['t'][i[0]]) if i.size else None


def cross(xs, ys, lim):
    """Where a rising set of points first goes over lim, read in a straight line between the two runs on either side."""
    for i in range(1, len(xs)):
        if ys[i] > lim >= ys[i - 1]:
            return xs[i - 1] + (xs[i] - xs[i - 1]) * (lim - ys[i - 1]) / (ys[i] - ys[i - 1])
    return None if ys[-1] > lim else float('inf')


def t_carbon(j_kg, t0=298.15):
    """Graphite's temperature after taking j_kg from t0 (K), from the NIST-JANAF table."""
    h0 = float(np.interp(t0, JANAF_T, JANAF_H))
    return float(np.interp(h0 + j_kg * M_CARBON / 1e3, JANAF_H, JANAF_T))


def swing(f, T):
    """A part that rings at f (Hz) under a load taken away evenly over T (s): its swing afterward over its deflection under the load (D6)."""
    x = math.pi * f * T
    return 1.0 if x == 0 else abs(math.sin(x)) / x


FAR_ZONE = 150e3                         # m: the part of the model's stretch next to its far end that is counted by itself (item 1 says why)


def measures(o, base=None, t_max=None):
    """From the kept pictures of a run (every 0.1 s, every 40 m): the largest gap error away from the far end of the
    model's stretch and next to it, and, against the planned run `base`, the largest that the fault adds."""
    ts = np.asarray(o['ts'], dtype=float)
    V = o['par']['V']
    x_r = o['par'].get('x_r', 0.65 * o['par'].get('span', 400e3))
    edge = 20e3 - x_r                                   # the far end of what the model counts, from the place of release
    if 'EP' in o:
        A = np.abs(o['EP'].astype(float))
        place = np.broadcast_to(np.asarray(o['xp'], dtype=float)[None, :], A.shape)
        whole = True
    else:                                               # a run kept in the first format: a window of 150 km each way around the sled
        A = np.abs(o['E'].astype(float))
        place = np.asarray(o['xi'], dtype=float)[None, :] - V * ts[:, None]
        whole = False
    if t_max is not None:
        A = A * (ts[:, None] <= t_max + 1e-6)
    far = place < edge + FAR_ZONE
    Am = np.where(far, 0.0, A)
    i, j = np.unravel_index(int(np.argmax(Am)), Am.shape)
    out = dict(main=float(Am[i, j]), main_t=float(ts[i]), main_x=float(place[i, j]), far=float(np.where(far, A, 0.0).max()), whole=whole)
    if base is not None:
        key = 'EP' if ('EP' in o and 'EP' in base and o['EP'].shape == base['EP'].shape) else ('E' if o['E'].shape == base['E'].shape else None)
        if key is not None:
            Dl = np.abs(o[key].astype(float) - base[key].astype(float))
            if t_max is not None:
                Dl = Dl * (ts[:, None] <= t_max + 1e-6)
            i, j = np.unravel_index(int(np.argmax(Dl)), Dl.shape)
            out.update(added=float(Dl[i, j]), added_t=float(ts[i]), added_whole=(key == 'EP'))
    return out


def add_up(P, T, n=None):
    """Round 43's adding up, with each part at its own place: the mean of the release at once begun at each tenth of a
    second through the spread, each moved along the track by the way the sled goes in that time."""
    ts, xp, E0 = np.asarray(P['ts'], dtype=float), np.asarray(P['xp'], dtype=float), P['EP'].astype(float)
    V = P['par']['V']
    return dict(P, EP=shift_mean(E0, ts, xp, V, T).astype(np.float32))


def shift_mean(F, ts, xp, V, T):
    """The mean of the field F (time by place, kept every 0.1 s) begun again at each tenth of a second through T, each time 3 km farther along the track."""
    n = max(1, int(round(T / 0.1)))
    acc = np.zeros_like(F)
    for k in range(n):
        for i in range(len(ts)):
            acc[i] += np.interp(xp + V * k * 0.1, xp, F[max(i - k, 0)], left=0.0, right=0.0)
    return acc / n


def part_d():
    log = Log('partD_spread_release.txt')
    res = {}
    Fc = M_SC * A_REL
    P = got('at once')
    plan = {'at once': P, '0.3 s': got('smooth 0.3 s'), '1 s': got('smooth 1 s'), '3 s': got('smooth 3 s')}
    log('Part D.  The spread release, on equal terms.  SIM: round 35\'s fine model of the release as round 44 Part F used it, with the same plan (400 km of casing and')
    log('cable in 20 m pieces, the sled at 30 km/s, round 44\'s carried sled).  "The gap" is the gap of the casing\'s own bearing on the cable, %.0f mm.  "Gap error" is' % (GAP_CABLE * 1e3))
    log('how far it is from what the plan has for it.  The bearing\'s protection acts at %.0f mm.  The craft\'s pull on the sled at the release: %.0f MN for the craft' % (GAP_PROTECT * 1e3, Fc / 1e6))
    log('alone, %s MN with the magnets under it as the model has it.  Every row is a run of its own unless it says otherwise; a run covers 7.6 s after the planned' % ('%.0f' % (-P['f_craft'] / 1e6) if P else '?'))
    log('moment, the three "long" runs 17 s.')
    log('Columns.  "anywhere": the largest gap error at any place the model counts and any time of the run (every 4 ms), with its time and the part of the track.')
    log('"away from the far end" and "at the far end": the same from the pictures kept every 0.1 s, for the track more than %.0f km from the far end of the' % (FAR_ZONE / 1e3))
    log('model\'s stretch and for the %.0f km next to it.  "added": the largest difference, at any place and kept time, from the planned run of the same release;' % (FAR_ZONE / 1e3))
    log('it is what the fault adds.  A * marks a figure from a run kept in the first format, which has only the 150 km each way around the sled.')
    log()

    def base_of(name):
        if name.startswith('smooth'):
            return plan.get('%s s' % name.split()[1])
        if name.startswith('at once'):
            return P
        if name[:1].isdigit():
            return plan.get('%s s' % name.split()[0])
        return None

    def fm(m, k):
        if m is None or k not in m:
            return ''
        st = '' if m.get('added_whole' if k == 'added' else 'whole', True) else '*'
        return '%.2f%s' % (m[k] * 1e3, st)

    def row(label, o, note='', t_max=None, base=None, must=False):
        if o is None:
            if must:
                log('   %-66s | %9s' % (label, 'not run'))
            return None
        e, t_, wh = peak(o, t_max)
        t15 = first_over(o, GAP_PROTECT)
        m = measures(o, base, t_max) if ('EP' in o or 'E' in o) else None
        res[label] = dict(e=e, t=t_, where=wh, t15=t15, stopped=o['stopped'], m=m)
        log('   %-66s | %9.2f %6.2f  %-36s | %9s %9s | %9s | %8s%s' % (label, e * 1e3, t_, wh, fm(m, 'main'), fm(m, 'far'), fm(m, 'added'), 'never' if t15 is None else '%.2f s' % t15,
                                                                         ('  (the run stopped at %.2f s: the gap was lost)' % o['stopped'] if o['stopped'] is not None else '') + note))
        return e

    hdr = '   %-66s | %9s %6s  %-36s | %9s %9s | %9s | %8s' % ('', 'anywhere', 'at, s', 'where', 'away', 'far end', 'added', '15 mm at')
    # ---- 1
    log('1. THE REFERENCE AND THE PULL MADE THE SAME WAY.  The pull falls evenly over the spread in every row but the one "in parts".  All in mm.')
    log(hdr)
    log('   -- THE TABLE: planned releases, the reference made for the same fall of the pull as the craft\'s (a smooth reference for a smooth pull)')
    row('at once', P)
    for T in (0.3, 1.0, 3.0):
        row('spread over %g s' % T, plan['%g s' % T])
    row('no release at all: the sled keeps its craft, and the plan has it so', got('control: no release'))
    o = got44('planned')
    if o is not None:
        row('at once (round 44\'s own run)', o)
    log('   -- the size of the mismatch by itself: the same spread and the same plan for the tracks, only the reference made in steps')
    row('1 s, reference in steps of 0.2 s (round 44\'s own run)', got44('spread 1 s, planned'))
    for dtr in (0.2, 0.1):
        row('1 s, reference in steps of %g s' % dtr, got('1 s, reference in steps of %g s' % dtr), base=plan['1 s'])
    row('1 s, smooth reference', plan['1 s'])
    row('3 s, reference in steps of 0.2 s (round 44\'s own run)', got44('spread 3 s, planned'))
    row('3 s, smooth reference', plan['3 s'])
    log('   -- both made in the same steps: the craft let go in five equal parts 0.2 s apart, and the tracks, the plan and the reference in those steps')
    row('1 s in 5 parts, all in the same steps', got('1 s in 5 parts, all in the same steps'))
    if P is not None and 'EP' in P:
        log('   -- the same by adding up (round 43\'s way, each part at its own place): the mean of the release at once begun at each tenth of a second through the spread')
        addup = {}
        for T in (0.3, 1.0, 3.0):
            m = measures(add_up(P, T))
            addup[str(T)] = m
            log('   %-66s | %9s %6s  %-36s | %9.2f %9.2f |' % ('spread over %g s, by adding up' % T, '', '', '', m['main'] * 1e3, m['far'] * 1e3))
        res['adding up'] = addup
    log('   -- the long runs (700 km of casing, the far end 526 km from the place of release in place of 240 km): within 7.6 s, and within 17 s')
    for n_, lab in (('long: at once', 'at once'), ('long: smooth 3 s', 'spread over 3 s'), ('long: smooth 10 s', 'spread over 10 s')):
        o = got(n_)
        row('long run, %s, within 7.6 s' % lab, o, t_max=7.6)
        row('long run, %s, within 17 s' % lab, o)
    # where the largest error of a planned run is, by place, in the short and the long stretch
    def by_place(names, bands, tm, head):
        first = True
        for n_ in names:
            o = got(n_)
            if o is None or 'EP' not in o:
                continue
            ts, xp, A = np.asarray(o['ts'], dtype=float), np.asarray(o['xp'], dtype=float), np.abs(o['EP'].astype(float))
            cells = []
            for lo, hi in bands:
                mk = (xp >= lo * 1e3) & (xp < hi * 1e3)
                if not mk.any():
                    cells.append('%14s' % '')
                    continue
                a = A[ts <= tm + 1e-6][:, mk]
                i, j = np.unravel_index(int(np.argmax(a)), a.shape)
                cells.append('%7.2f at %4.1f' % (a[i, j] * 1e3, ts[i]))
            if first:
                log(head)
                log('   %-28s | ' % '' + ' | '.join('%14s' % ('%d to %d' % b) for b in bands))
                first = False
            log('   %-28s | ' % n_ + ' | '.join(cells))
    by_place(('at once', 'smooth 3 s', 'control: no release', 'long: at once', 'long: smooth 3 s', 'long: smooth 10 s'),
             [(-600, -400), (-400, -300), (-300, -240), (-240, -200), (-200, -150), (-150, -100), (-100, -20), (-20, 20), (20, 130)], 7.6,
             '   -- where it is: the largest gap error within 7.6 s by place, in km from the place of release (the sled runs toward the lower figures), mm and the time in s')
    by_place(('long: at once', 'long: smooth 3 s', 'long: smooth 10 s'),
             [(-526, -426), (-426, -326), (-326, -226), (-226, -100), (-100, -20), (-20, 20), (20, 134)], 17.2,
             '   -- the long runs within 17 s, by place (their far end is at -526 km; what the far end leaves reaches farther in as time goes on)')
    log()

    # ---- 2
    log('2. A SPREAD THAT IS MISTIMED.  "On the clock": the tracks, the plan and the reference keep the planned moment, and only the craft\'s hold is off.')
    log('   "Tracks follow": the compensation tracks take the craft\'s push from what is really on the sled, and only the reference is on the clock.')
    cols = (('at once', 'clock'), ('at once', 'follow'), ('1 s', 'clock'), ('1 s', 'follow'), ('3 s', 'clock'), ('3 s', 'follow'))
    tab = {}

    def cell(sp, mode, la):
        w = '%g s %s' % (abs(la), 'late' if la > 0 else 'early')
        if sp == 'at once':
            if mode == 'clock':
                o = got('at once, %s' % w) or (got('check: at once, 0.01 s late') if la == 0.01 else None) or (got44('late %g s' % la) if la > 0 else None)
            else:
                o = got('at once, %s, tracks follow' % w) or (got('check: at once, 0.01 s late, tracks follow') if la == 0.01 else None) or (got44('tracks follow, plan %g s off' % la) if la > 0 else None)
        else:
            T = float(sp.split()[0])
            o = got('smooth %g s, %s%s' % (T, w, '' if mode == 'clock' else ', tracks follow'))
        if o is None:
            return None
        e, t_, wh = peak(o)
        m = measures(o, plan[sp]) if ('E' in o and plan[sp] is not None) else {}
        return dict(e=e, t=t_, where=wh, t15=first_over(o, GAP_PROTECT), stopped=o['stopped'], added=m.get('added'), added_t=m.get('added_t'), added_whole=m.get('added_whole'))
    lates = (0.003, 0.01, 0.03, 0.1, 0.3, 1.0, -0.01, -0.1, -1.0)
    for la in lates:
        for sp, mode in cols:
            tab['%s|%s|%g' % (sp, mode, la)] = cell(sp, mode, la)
    log('   (a) Largest gap error anywhere within 7.6 s after the planned moment, mm (in brackets: when it first goes over 15 mm, s after the planned moment).')
    log('   %-14s | ' % 'the hold is' + ' | '.join('%-22s' % ('%s, %s' % (a, 'on the clock' if b == 'clock' else 'tracks follow')) for a, b in cols))
    for la in lates:
        cells = []
        for sp, mode in cols:
            c = tab['%s|%s|%g' % (sp, mode, la)]
            cells.append('%-22s' % ('' if c is None else '%8.2f (%s)' % (c['e'] * 1e3, 'never' if c['t15'] is None else '%.2f' % c['t15'])))
        log('   %-14s | ' % ('%g ms %s' % (abs(la) * 1e3, 'late' if la > 0 else 'early')) + ' | '.join(cells))
    log('   (b) What the mistiming adds: the largest difference from the planned run of the same release, mm (in brackets: when, s).  The far end of the model\'s')
    log('       stretch is the same in both runs and drops out.')
    log('   %-14s | ' % 'the hold is' + ' | '.join('%-22s' % ('%s, %s' % (a, 'on the clock' if b == 'clock' else 'tracks follow')) for a, b in cols))
    for la in lates:
        cells = []
        for sp, mode in cols:
            c = tab['%s|%s|%g' % (sp, mode, la)]
            cells.append('%-22s' % ('' if (c is None or c.get('added') is None) else '%8.2f%s (%.1f)' % (c['added'] * 1e3, '' if c['added_whole'] else '*', c['added_t'])))
        log('   %-14s | ' % ('%g ms %s' % (abs(la) * 1e3, 'late' if la > 0 else 'early')) + ' | '.join(cells))
    res['mistimed'] = tab
    LL, LB = got('long: at once, 0.01 s late'), got('long: at once')
    if LL is not None and LB is not None:
        tsl, xpl = np.asarray(LL['ts'], dtype=float), np.asarray(LL['xp'], dtype=float)
        Dl = LL['EP'].astype(float) - LB['EP'].astype(float)
        fields = [('at once, 10 ms late (the long run less the planned long run)', np.abs(Dl))]
        for T in (1.0, 3.0):
            fields.append(('spread over %g s, 10 ms late, by D10 from that run' % T, np.abs(shift_mean(Dl, tsl, xpl, LL['par']['V'], T))))
        wins = ((0.0, 0.1), (0.1, 1.0), (1.0, 2.0), (2.0, 4.0), (4.0, 7.6), (7.6, 10.0), (10.0, 13.0), (13.0, 17.2))
        log('   (c) After 7.6 s.  A long run (700 km, 17 s) of the release at once with the hold 10 ms late, the tracks on the clock; and from it, by D10, what the')
        log('       same lateness does to a spread (FORMULA on the SIM field: the mean of that run begun at each tenth of a second through the spread).')
        log('       Largest of what the lateness adds, anywhere, in each stretch of time (pictures every 0.1 s, so the first 0.1 s of the release at once is missed), mm:')
        log('   %-62s | ' % 'seconds after the planned moment' + ' '.join('%9s' % ('%g-%g' % w) for w in wins))
        late = {}
        for lab, A in fields:
            vals = [float(A[(tsl >= a_) & (tsl < b_ + 1e-6)].max()) for a_, b_ in wins]
            late[lab] = vals
            log('   %-62s | ' % lab + ' '.join('%9.2f' % (v * 1e3) for v in vals))
        c_ = tab.get('1 s|clock|0.01')
        if c_ and c_.get('added') is not None:
            log('       Check of D10: the spread over 1 s by this rule has %.2f mm within 7.6 s; the run of its own has %.2f mm.' % (max(late[fields[1][0]][:5]) * 1e3, c_['added'] * 1e3))
        c3 = tab.get('3 s|clock|0.01')
        if c3 and c3.get('added') is not None:
            log('       The spread over 3 s by this rule has %.2f mm within 7.6 s; the run of its own has %.2f mm.' % (max(late[fields[2][0]][:5]) * 1e3, c3['added'] * 1e3))
        res['late long'] = dict(windows=wins, rows=late)
    c1 = tab.get('1 s|clock|0.01')
    shut = got('at once, hold stays shut') or got44('hold stays shut')       # round 44's own run
    if c1 and shut is not None and P is not None:
        e_p, e_f = peak(P)[0], peak(shut)[0]
        log('   The book session\'s hand reasoning: a spread over 1 s that begins 10 ms late leaves 1 % of the pull out of step for one second, and by round 44\'s rule of')
        log('   adding that is under %.1f mm.  The run of its own has %.2f mm anywhere, and %s mm added by the mistiming.  The release at once, 10 ms late, has %.1f mm.' % (
            1e3 * (0.99 * e_p + 0.01 * e_f), c1['e'] * 1e3, '?' if c1.get('added') is None else '%.2f' % (c1['added'] * 1e3), (tab.get('at once|clock|0.01') or dict(e=float('nan')))['e'] * 1e3))
    log()

    # ---- 3
    log('3. THE TOLERANCE IN TIME: how late the hold may be for a gap error of 5 mm and of 15 mm (read in a straight line between the runs on either side).')
    log('   "anywhere" is from table (a), which has the model\'s far end in it; "added" is from table (b).')
    log('   %-36s | %14s %14s | %14s %14s' % ('', '5 mm anywhere', '15 mm anywhere', '5 mm added', '15 mm added'))
    tol = {}
    for sp, mode in cols:
        xs, ys, xa, ya = [0.0], [peak(plan[sp])[0] if plan[sp] is not None else float('nan')], [0.0], [0.0]
        for la in (0.003, 0.01, 0.03, 0.1, 0.3, 1.0):
            c = tab.get('%s|%s|%g' % (sp, mode, la))
            if c:
                xs.append(la); ys.append(c['e'])
                if c.get('added') is not None:
                    xa.append(la); ya.append(c['added'])

        def fmt(v, x_):
            return '' if len(x_) < 2 else ('under %.0f ms' % (x_[1] * 1e3) if v is None else ('over %.0f ms' % (x_[-1] * 1e3) if v == float('inf') else '%.1f ms' % (v * 1e3)))
        t5, t15, a5, a15 = cross(xs, ys, 0.005), cross(xs, ys, GAP_PROTECT), cross(xa, ya, 0.005), cross(xa, ya, GAP_PROTECT)
        tol['%s|%s' % (sp, mode)] = dict(t5=t5, t15=t15, a5=a5, a15=a15, runs=xs)
        log('   %-36s | %14s %14s | %14s %14s   (runs at %s ms)' % ('%s, %s' % (sp, 'on the clock' if mode == 'clock' else 'tracks follow'), fmt(t5, xs), fmt(t15, xs), fmt(a5, xa), fmt(a15, xa),
                                                                    ', '.join('%g' % (x * 1e3) for x in xs[1:])))
    res['tolerance'] = tol
    log('   At 30 km/s, 1 ms is 30 m of track.')
    log()

    # ---- 4
    log('4. WHAT A SPREAD DOES NOT HELP.  All in mm.')
    log(hdr)
    row('at once: the hold does not open', shut, base=P)
    for T in (1.0, 3.0):
        row('spread over %g s: the hold does not open' % T, got('smooth %g s, hold stays shut' % T), base=plan['%g s' % T])
    log('   -- a share of the craft stays on the sled (the plan is for all of it to go); the tracks on the clock')
    for x in (0.01, 0.03, 0.05):
        for lab, key in (('at once', 'at once'), ('spread over 1 s', 'smooth 1 s'), ('spread over 3 s', 'smooth 3 s')):
            o = got('%s, %g %% of the craft stays' % (key, 100 * x))
            if o is not None:
                row('%s: %g %% of the craft stays' % (lab, 100 * x), o, base=base_of(key))
            else:
                o3 = res.get('%s: 3 %% of the craft stays' % lab) or dict(m=None)
                o3 = got('%s, 3 %% of the craft stays' % key)
                if o3 is not None:
                    m3 = measures(o3, base_of(key))
                    if 'added' in m3:
                        log('   %-66s | %9s %6s  %-36s | %9s %9s | %9.2f | by the 3 %% run, in proportion (FORMULA)' % ('%s: %g %% of the craft stays' % (lab, 100 * x), '', '', '', '', '', m3['added'] * 1e3 * x / 0.03))
    log('   -- the craft\'s mass off: the tracks follow the real load on the sled, and the release\'s part of the reference is made for a craft that much heavier')
    for x in (0.01, 0.03, 0.05):
        for lab, key in (('at once', 'at once'), ('spread over 1 s', 'smooth 1 s'), ('spread over 3 s', 'smooth 3 s')):
            o = got('%s, reference for a craft %g %% heavier' % (key, 100 * x))
            if o is not None:
                row('%s: reference for a craft %g %% heavier' % (lab, 100 * x), o, base=base_of(key))
            else:
                o3 = got('%s, reference for a craft 3 %% heavier' % key)
                if o3 is not None:
                    m3 = measures(o3, base_of(key))
                    if 'added' in m3:
                        log('   %-66s | %9s %6s  %-36s | %9s %9s | %9.2f | by the 3 %% run, in proportion (FORMULA)' % ('%s: reference for a craft %g %% heavier' % (lab, 100 * x), '', '', '', '', '', m3['added'] * 1e3 * x / 0.03))
    log()

    # ---- 5
    log('5. THE LINES AS BOTH: the second hold (spools locked until the trigger) and the spread (paying out after it).  %d lines, each on its own spool [ASSUMED].' % N_LINES)
    log('   The yarn is the book\'s: %.0f GPa modulus, %.1f GPa working stress, %.0f GPa strength.  The lines are sized for %.1f times the craft\'s pull, so a line carries' % (E_LINE / 1e9, S_WORK / 1e9, S_BREAK / 1e9, LINE_MARGIN))
    log('   %.1f GPa at its full share and parts at %.1f times its full share.  The tracks are on the clock unless a row says otherwise.  All in mm.' % (S_WORK / LINE_MARGIN / 1e9, S_BREAK / (S_WORK / LINE_MARGIN)))
    log(hdr)
    log('   -- the main hold opens early')
    log('   %-66s | nothing: the lines carry the craft and the pull on the sled does not change (FORMULA)' % 'lines that already share the load with the hold')
    for z in (0.0, 0.1):
        n_ = 'main hold opens 1 s early, lines slack, damping %g' % z
        f_ = FAULT[n_]
        row('lines carrying nothing until then, damping %g of critical' % z, got(n_), note='   [the pull swings at %.1f Hz, up to %.2f times the craft\'s, line stretch %.0f mm]' % (f_['hz'], f_['peak'], f_['stretch'] * 1e3), base=P)
    log('   -- the main hold opens late, or not at all: the spread begins late (item 2) or never (item 4)')
    for T in (1.0, 3.0):
        for la in (0.01, 0.1):
            c = tab.get('%g s|clock|%g' % (T, la))
            if c:
                log('   %-66s | %9.2f %6.2f  %-36s | %9s %9s | %9s | %8s   (item 2)' % ('spread over %g s, the main hold %g ms late' % (T, la * 1e3), c['e'] * 1e3, c['t'], c['where'], '', '',
                                                                                      '' if c.get('added') is None else '%.2f' % (c['added'] * 1e3), 'never' if c['t15'] is None else '%.2f s' % c['t15']))
    for T in (1.0, 3.0):
        log('   -- spread over %g s' % T)
        b_ = plan['%g s' % T]
        for f in (0.1, 0.5, 0.9):
            n_ = '%g s, a spool sticks at %g of its travel' % (T, f)
            f_ = FAULT[n_]
            row('one spool of %d sticks at %g of its travel' % (N_LINES, f), got(n_), note='   [sticks at %.3f s with %.1f m out, the craft leaving at %.0f m/s; the line parts %.0f ms later]' % (f_['t_stick'], f_['line'], f_['v_rel'], f_['dt'] * 1e3), base=b_)
        for t0 in (0.0, 0.5):
            row('one line of %d parts %s' % (N_LINES, 'as the spread begins' if t0 == 0 else 'half way through'), got('%g s, a line parts at %g of the time' % (T, t0)), base=b_)
        for phi in (0.1, 0.3):
            row('every brake fades: %g %% less pull by the end' % (100 * phi), got('%g s, brakes fade by %g' % (T, phi)), base=b_)
        row('every brake fades 30 %, the tracks following the craft', got('%g s, brakes fade by 0.3, tracks follow' % T), base=b_)
    log('   -- for comparison, a release at once with one hold: 10 ms late %.1f mm, not opening %.0f mm.' % (
        (tab.get('at once|clock|0.01') or dict(e=float('nan')))['e'] * 1e3, (res.get('at once: the hold does not open') or dict(e=float('nan')))['e'] * 1e3))
    log()

    # ---- 6
    log('6. THE HARDWARE FOR 1 s AND 3 s (FORMULA: round 43\'s Q8, on looked-up figures).  The craft\'s pull %.0f MN, its acceleration away from the sled %.1f m/s2 (%.1f g).' % (Fc / 1e6, A_REL, A_REL / r44.G0))
    A_line = LINE_MARGIN * Fc / S_WORK
    kgm = A_line * RHO_LINE
    hw = {}
    for T in (1.0, 3.0):
        paid = A_REL * T * T / 6
        v_end = A_REL * T / 2
        E = Fc * A_REL * T * T / 24
        Pk = 2.0 / 27.0 * Fc * A_REL * T
        m_c = E / BRAKE_J_KG
        t_hot = t_carbon(BRAKE_J_KG)
        m_line = kgm * (paid + L_LINE0)
        t_band = 2 * DRUM_R * BAND_STRAIN
        w_band = (A_line / N_LINES) / t_band
        turns = paid / (2 * math.pi * DRUM_R)
        rpm = v_end / DRUM_R * 60 / (2 * math.pi)
        torque = Fc / N_LINES * DRUM_R
        back = 91.0 * 60                                   # s: the coast and the braking of round 44 Part E (17 + 74 min)
        area = E / back / (EMIS_CARBON * SIGMA_SB * 1000.0**4)
        hw[T] = dict(paid=paid, v_end=v_end, E=E, peak=Pk, carbon=m_c, t_hot=t_hot, line=m_line, band_t=t_band, band_w=w_band, turns=turns, rpm=rpm, torque=torque, area=area)
        log('   Spread over %g s:' % T)
        log('      line paid out %.0f m, and the craft leaves the sled at %.0f m/s.  The spools take up %.1f GJ, at up to %.1f GW (two thirds of the way through).' % (paid, v_end, E / 1e9, Pk / 1e9))
        log('      Carbon brake at %.2f MJ/kg [K1]: %.1f t of carbon in all, %.0f kg on each of %d spools.  It ends at about %.0f K from 298 K (graphite\'s table [K3]' % (BRAKE_J_KG / 1e6, m_c / 1e3, m_c / N_LINES, N_LINES, t_hot))
        log('      standing in for the brake\'s carbon [ASSUMED]).  With twice the carbon: %.1f t, ending at about %.0f K.' % (2 * m_c / 1e3, t_carbon(BRAKE_J_KG / 2)))
        log('      The lines: %.0f cm2 in all, %.0f kg for each meter of length; %.0f m of them (the %.0f m paid out and %.0f m to begin with) is %.1f t.  They leave with' % (A_line * 1e4, kgm, paid + L_LINE0, paid, L_LINE0, m_line / 1e3))
        log('      the craft, which is %.2f %% of its 5,000 t.' % (100 * m_line / M_SC))
        log('      A spool [radius %.1f m ASSUMED]: its line as a band %.0f mm thick and %.2f m wide (bending strain %.1f %% [ASSUMED]), %.1f turns paid out, the last at %.0f turns a' % (DRUM_R, t_band * 1e3, w_band, 100 * BAND_STRAIN, turns, rpm))
        log('      minute.  It holds %.0f MN m at rest; with the looked-up friction at rest, %.2f to %.2f [K2], the discs are pressed together with %.1f to %.1f times the' % (torque / 1e6, MU_BRAKE[0], MU_BRAKE[1], 1 / MU_BRAKE[1], 1 / MU_BRAKE[0]))
        log('      friction force they have to give.  The spool, its shaft, the clamp and the discs as a design: NOT DESIGNED, and their mass NOT KNOWN.')
        log('      The sled carries back: the spools, and %.1f t of carbon holding %.1f GJ.  To be cold again in the 91 minutes of its coast and braking it has to shed' % (m_c / 1e3, E / 1e9))
        log('      %.2f MW on the average: %.0f m2 of carbon face at a mean of 1,000 K [emissivity %.1f ASSUMED].' % (E / back / 1e6, area, EMIS_CARBON))
    c = dict(loaded=json.load(open(os.path.join(ROOT, 'runs', 'round44_logs', 'partG.json')))['loaded'])
    log('   Against the sled: 5,000 t of craft on a loaded sled of %.0f t (round 44).  The carbon and the lines add %.1f t for 1 s and %.1f t for 3 s, which is %.2f %% and %.2f %%.' % (
        c['loaded'] / 1e3 if 'loaded' in c else float('nan'), (hw[1.0]['carbon'] + hw[1.0]['line']) / 1e3, (hw[3.0]['carbon'] + hw[3.0]['line']) / 1e3,
        100 * (hw[1.0]['carbon'] + hw[1.0]['line']) / (c['loaded'] if 'loaded' in c else 1), 100 * (hw[3.0]['carbon'] + hw[3.0]['line']) / (c['loaded'] if 'loaded' in c else 1)))
    res['hardware'] = {str(k): v for k, v in hw.items()}
    log()

    # ---- 7
    log('7. WHAT THE SPACECRAFT FEELS (FORMULA D6).  On the sled every part of the craft is pressed or stretched by %.1f g.  When the load goes, each part springs back' % (A_REL / r44.G0))
    log('   and rings at its own frequency.  The swing afterward, as a share of the part\'s deflection under the full load:')
    fs = (0.2, 0.5, 1.0, 2.0, 5.0, 10.0, 20.0)
    log('   %-28s | ' % 'the part rings at' + ' '.join('%8s' % ('%g Hz' % f) for f in fs))
    sw = {}
    for T in (0.0, 0.3, 1.0, 3.0):
        vals = [1.0 if T == 0 else min(1.0, 1 / (math.pi * f * T)) for f in fs]
        sw[str(T)] = vals
        log('   %-28s | ' % ('let go at once' if T == 0 else 'over %g s, at the most' % T) + ' '.join('%8.3f' % v for v in vals))
    log('   ("at the most": the swing is |sin(pi f T)| / (pi f T), which is nothing when the spread is a whole number of the part\'s periods.  A design cannot count')
    log('   on that, so the table has 1 / (pi f T).)  Check: for a load put on over 1.25 periods the formula gives a largest deflection of %.3f times the' % (1 + swing(1.0, 1.25)))
    log('   steady one; the worked solution looked up has 1.18 [K4].')
    log('   Let go at once, a part swings as far the other way as it was bent: a cradle that was pressed by 12.6 g is pulled by as much, less its damping.')
    log('   The craft\'s own frequencies are NOT KNOWN (no craft has been designed).')
    res['swing'] = dict(f=fs, rows=sw)
    jsave(res, 'partD.json')
    log.close()


PARTS = dict(CHK=part_chk, DRUN=part_drun, D=part_d)


def main():
    want = [a.upper() for a in sys.argv[1:]] or ['CHK']
    for p in want:
        if p not in PARTS:
            raise SystemExit('parts: ' + ' '.join(PARTS))
        t0 = time.time()
        PARTS[p]()
        print('part %s done in %.0f s' % (p, time.time() - t0), flush=True)


if __name__ == '__main__':
    main()
