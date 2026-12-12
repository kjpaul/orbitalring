"""Round 34: a launch on the ring, and Paul's tools for it (2026-12-11).

The models are the particle models of round 32 (round32_sim.py) with the
arrangement of round 33 (round33_factory.py). New in this round:

  Launch      the launch of Chapter 10 as a load that moves around the ring:
              where the sled is, how fast, and how hard it pushes or pulls on
              the casing along the radius.
  plan        the ring's planned answer to a launch, worked out ahead from the
              per-shape formula of round33_modes.py (derivations S1 to S3):
              the motion of the cable and casing with the gap held, for the
              known push of the sled. It is the reference of the controllers.
  launch_case the particle ring with a sled that moves, the references, and the
              tools of Parts B, C and D.

Each part writes a log under runs/round34_logs/.

    python tools/round34_launch.py A1 ...   (see the list at the bottom)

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
from round32_sim import (CIRC, EA_CABLE, G_NET, G_RING, GM, M_CABLE, M_CASING, OMEGA_E, R_RING,  # noqa: E402
                         T_BOOK, V_CABLE, V_CASING, V_ORBIT, V_REL, FollowRing, Ring)
from round33_modes import RingModes, standing_table  # noqa: E402
import round33_factory as r33  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
LOGS = os.path.join(os.environ.get('ORBITAL_RING_OUT', os.path.join(ROOT, 'runs')), 'round34_logs')
FIGS = os.path.join(ROOT, 'docs', 'round34_figures')
os.makedirs(LOGS, exist_ok=True)
os.makedirs(FIGS, exist_ok=True)
NPROC = int(os.environ.get('R34_NPROC', '2'))      # on this machine three runs side by side are slower in all than two
if os.path.exists(os.path.join(LOGS, '_nproc.txt')):
    NPROC = int(open(os.path.join(LOGS, '_nproc.txt')).read().strip())

# ---------------------------------------------------------------- the book's figures used here
M_CRAFT = 5.0e6              # kg, the design spacecraft (Chapter 10)
M_SLED = 5.25e6              # kg, the 10 km sled, 525 kg/m (Chapter 10)
THRUST = 83.3e6              # N, the motor's peak thrust (Table 10.2)
POWER = 416e9                # W, the rating of the supply (Chapter 10)
V_END = 30e3                 # m/s over the casing, the design launch
E_CNT = 500e9                # Pa (Chapter 11)
RHO_CNT = 1700.0             # kg/m3
SIGMA_LINE = 12.5e9          # Pa, the working stress of the lines (Chapter 11)
L_LINE = 700e3               # m, a vertical anchor line
C_LINE = math.sqrt(E_CNT / RHO_CNT)        # 17,150 m/s, a wave of stretch in a line
A_15MM = math.pi * 0.0075**2               # m2, a 15 mm line
Z_15MM = A_15MM * math.sqrt(E_CNT * RHO_CNT)   # N s/m, its wave resistance
RATING_15MM = SIGMA_LINE * A_15MM          # N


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
# The launch of Chapter 10 as a load that moves
# =====================================================================================
class Launch:
    """One launch, from Chapter 10's figures. The sled starts at rest on the casing at the
    angle ang0 (degrees along the casing, eastward positive) at the time t0, is pushed
    eastward with the motor's thrust until the power reaches the rating of the supply,
    then at that power until it has v_end over the casing. There the spacecraft is let go.
    The empty sled is then braked at the same power, and below the speed where that would
    take more than the motor's thrust at the thrust, until it stands. It stays where it
    stops.

    The push on the casing along the radius is mass x (v^2 / R - g), v the speed in space
    (the casing's 516 m/s more than the speed over the casing): outward positive. A
    standing sled presses inward with mass x 7.918 m/s2."""

    def __init__(self, m_craft=M_CRAFT, m_sled=M_SLED, thrust=THRUST, power=POWER, v_end=V_END,
                 ang0=0.0, t0=0.0, brake=True, name='heavy', t_load=3 * 3600.0, ramp_load=1800.0, unload=None):
        self.m_craft, self.m_sled, self.thrust, self.power, self.v_end = m_craft, m_sled, thrust, power, v_end
        self.ang0, self.t0, self.brake, self.name = ang0, t0, brake, name
        # the loaded sled's weight comes onto its starting place over ramp_load seconds and is all there
        # t_load seconds before the launch starts (the plan needs a start from an unloaded ring)
        self.t_load, self.ramp_load = t_load, ramp_load
        # unload: the empty sled's weight is taken off the place where it stopped, from this many seconds
        # after it stopped, over ramp_load seconds (it goes back to the loading station; not followed)
        self.unload = unload
        m = m_craft + m_sled
        self.m = m
        self.a1 = thrust / m
        self.v1 = min(power / thrust, v_end)
        self.t1 = self.v1 / self.a1
        self.s1 = 0.5 * self.v1**2 / self.a1
        self.t_rel = self.t1 + m * (v_end**2 - self.v1**2) / (2 * power)
        self.s_rel = self.s1 + m * (v_end**3 - self.v1**3) / (3 * power)
        ms = m_sled
        self.ab = thrust / ms
        self.vb = min(power / thrust, v_end)
        self.t_b1 = self.t_rel + ms * (v_end**2 - self.vb**2) / (2 * power)
        self.s_b1 = self.s_rel + ms * (v_end**3 - self.vb**3) / (3 * power)
        self.t_stop = self.t_b1 + self.vb / self.ab
        self.s_stop = self.s_b1 + 0.5 * self.vb**2 / self.ab
        if not brake:
            self.t_stop = self.t_rel

    def state(self, t):
        """Speed over the casing (m/s), distance along the casing (m), mass on the casing (kg)
        at the times t (s, array or number)."""
        tau = np.atleast_1d(np.asarray(t, dtype=float)) - self.t0
        v = np.zeros_like(tau)
        s = np.zeros_like(tau)
        mass = np.full_like(tau, self.m)
        a = (tau > 0) & (tau <= self.t1)
        v[a] = self.a1 * tau[a]
        s[a] = 0.5 * self.a1 * tau[a] ** 2
        b = (tau > self.t1) & (tau <= self.t_rel)
        v[b] = np.sqrt(self.v1**2 + 2 * self.power * (tau[b] - self.t1) / self.m)
        s[b] = self.s1 + self.m * (v[b] ** 3 - self.v1**3) / (3 * self.power)
        after = tau > self.t_rel
        if self.brake:
            mass[after] = self.m_sled
            c = after & (tau <= self.t_b1)
            v[c] = np.sqrt(np.maximum(self.v_end**2 - 2 * self.power * (tau[c] - self.t_rel) / self.m_sled, 0.0))
            s[c] = self.s_rel + self.m_sled * (self.v_end**3 - v[c] ** 3) / (3 * self.power)
            d = (tau > self.t_b1) & (tau <= self.t_stop)
            v[d] = self.vb - self.ab * (tau[d] - self.t_b1)
            s[d] = self.s_b1 + self.vb * (tau[d] - self.t_b1) - 0.5 * self.ab * (tau[d] - self.t_b1) ** 2
            e = tau > self.t_stop
            s[e] = self.s_stop
        else:
            # the sled is taken off the ring with the spacecraft (not physical; used to see the release alone)
            mass[after] = 0.0
            s[after] = self.s_rel
        return v, s, mass

    def force(self, t):
        """The sled's push on the casing along the radius, outward positive (N), and where it
        acts: the angle along the casing in radians (eastward positive)."""
        v, s, mass = self.state(t)
        f = mass * ((v + V_CASING) ** 2 / R_RING - G_RING)
        tau = np.atleast_1d(np.asarray(t, dtype=float)) - self.t0
        w = np.clip((tau + self.t_load + self.ramp_load) / self.ramp_load, 0.0, 1.0)
        f = f * w * w * (3 - 2 * w)
        if self.unload is not None:
            w = np.clip((tau - self.t_stop - self.unload) / self.ramp_load, 0.0, 1.0)
            f = f * (1 - w * w * (3 - 2 * w))
        return f, math.radians(self.ang0) + s / R_RING, v

    @property
    def t_done(self):
        return self.t_stop + (self.unload + self.ramp_load if self.unload is not None else 0.0)

    @property
    def lead(self):
        return self.t_load + self.ramp_load

    def zone_pull(self, t, ease=None):
        """The pull of the lines of a zone that travels with the sled (N, a positive number pulls
        the casing down). Without `ease`: the sled's whole outward pull, all the time it pulls
        outward. With ease = T: over the last T seconds before the release the lines take up,
        bit by bit, a pull equal to the spacecraft's share of the sled's pull, and at the
        moment of release they let go. The ring then does not feel the release as a step: the
        pull it feels has already come down to the empty sled's when the spacecraft leaves.
        (Lines can only pull down, so they cannot fill in after the release; they can only
        take the step out ahead of it.)"""
        f = self.force(t)[0]
        if ease is None:
            return np.maximum(f, 0.0)
        tau = np.atleast_1d(np.asarray(t, dtype=float)) - self.t0
        step = self.m_craft * ((self.v_end + V_CASING) ** 2 / R_RING - G_RING)
        w = np.clip((tau - (self.t_rel - ease)) / ease, 0.0, 1.0)
        return np.where(tau <= self.t_rel, step * w * w * (3 - 2 * w), 0.0)

    def impulse(self, t_a, t_b, n=200001):
        t = np.linspace(t_a, t_b, n)
        f = self.force(t)[0]
        return float(np.sum(0.5 * (f[1:] + f[:-1]) * np.diff(t)))


def heavy(**kw):
    return Launch(**kw)


def light(**kw):
    """Chapter 10's own light launch: the 83.3 MN on the 5,250 t sled with a light cargo
    (taken as the sled alone), to the 9.8 km/s in space of a transfer to geosynchronous
    orbit, which is 9,284 m/s over the casing. Chapter 10: about 12 minutes and 3,600 km."""
    d = dict(m_craft=0.0, v_end=9.8e3 - V_CASING, name='light')
    d.update(kw)
    return Launch(**d)


def mars(**kw):
    """An ordinary launch from Table 10.1: the 5,000 t spacecraft on the 10 km sled to the
    12.0 km/s in space of a fast transit to Mars."""
    d = dict(v_end=12.0e3 - V_CASING, name='mars')
    d.update(kw)
    return Launch(**d)


def crewed(**kw):
    """Table 10.1's crewed limit: the 5,000 t spacecraft to 16.3 km/s in space."""
    d = dict(v_end=16.3e3 - V_CASING, name='crewed')
    d.update(kw)
    return Launch(**d)


class _NoLead:
    lead = 0.0

    def zone_pull(self, t, ease=None):
        return np.maximum(self.force(t)[0], 0.0)

    @property
    def t_done(self):
        return self.t_stop


class Cruise(_NoLead, Launch):
    """A check case, not a launch: a push that travels eastward at a fixed speed v over the
    casing from the time t0 to t0 + dur. Its size rises smoothly from nothing to f over
    `ramp` seconds and falls the same way at the end."""

    def __init__(self, v=10e3, f=100e6, ramp=3600.0, dur=4 * 3600.0, ang0=0.0, t0=0.0, name='cruise'):
        self.v, self.f, self.ramp, self.dur = v, f, ramp, dur
        self.ang0, self.t0, self.name = ang0, t0, name
        self.t_rel = dur
        self.t_stop = dur
        self.m = 0.0

    def state(self, t):
        tau = np.atleast_1d(np.asarray(t, dtype=float)) - self.t0
        on = (tau > 0) & (tau < self.dur)
        s = self.v * np.clip(tau, 0.0, self.dur)
        return np.where(on, self.v, 0.0), s, np.zeros_like(tau)

    def force(self, t):
        tau = np.atleast_1d(np.asarray(t, dtype=float)) - self.t0
        v, s, _ = self.state(t)
        up = np.clip(tau / self.ramp, 0.0, 1.0)
        dn = np.clip((self.dur - tau) / self.ramp, 0.0, 1.0)
        w = np.minimum(up, dn)
        w = w * w * (3 - 2 * w)
        return self.f * w, math.radians(self.ang0) + s / R_RING, v


class Stand(_NoLead, Launch):
    """A standing load of kg that comes on at one place from the time t0 over `ramp` seconds
    and stays (or, with t_off, goes off again over the same time from t0 + t_off)."""
    def __init__(self, kg=M_CRAFT, ramp=1800.0, t_off=None, ang0=0.0, t0=0.0, name='stand'):
        self.kg, self.ramp, self.t_off = kg, ramp, t_off
        self.ang0, self.t0, self.name = ang0, t0, name
        self.t_rel = ramp if t_off is None else t_off + ramp
        self.t_stop = self.t_rel
        self.m = kg

    def fraction(self, t):
        tau = np.atleast_1d(np.asarray(t, dtype=float)) - self.t0
        w = np.clip(tau / self.ramp, 0.0, 1.0)
        w = w * w * (3 - 2 * w)
        if self.t_off is not None:
            w2 = np.clip((tau - self.t_off) / self.ramp, 0.0, 1.0)
            w = w - w2 * w2 * (3 - 2 * w2)
        return w

    def state(self, t):
        z = np.zeros_like(np.atleast_1d(np.asarray(t, dtype=float)))
        return z, z, self.kg * self.fraction(t)

    def force(self, t):
        w = self.fraction(t)
        return -self.kg * G_NET * w, np.full_like(w, math.radians(self.ang0)), np.zeros_like(w)


LAUNCHES = {'heavy': heavy, 'light': light, 'mars': mars, 'crewed': crewed, 'cruise': Cruise, 'stand': Stand}


# =====================================================================================
# The ring's planned answer to a launch (FORMULA, derivations S1 to S3)
# =====================================================================================
def reduced_matrix(rm, n, c0=0.0):
    """The equations of round 33's R1 for shape n with the gap held (the casing's radial
    movement equal to the cable's): d(z)/dt = A z + b f, z = (X, Yc, Yk, dX, dYc, dYk),
    f a radial push on the casing in N/m (outward positive). rm must have a bearing
    spring of zero, so that its rows hold everything but the bearing's force; the two
    radial rows are then added with the masses as weights, which takes the bearing's
    force out. c0: for shape 0 only, a brake of the lines on the mean radius (N s/m2)."""
    A0 = rm.matrix(n)
    mc, mk = rm.mc, rm.mk
    P = np.zeros((8, 6), dtype=complex)
    P[0, 0] = P[2, 0] = 1.0
    P[1, 1] = 1.0
    P[3, 2] = 1.0
    P[4, 3] = P[6, 3] = 1.0
    P[5, 4] = 1.0
    P[7, 5] = 1.0
    A = np.zeros((6, 6), dtype=complex)
    A[0, 3] = A[1, 4] = A[2, 5] = 1.0
    A[3] = (mc * A0[4] + mk * A0[6]) @ P / (mc + mk)
    A[4] = A0[5] @ P
    A[5] = A0[7] @ P
    if n == 0 and c0:
        A[3, 3] -= c0 / (mc + mk)
    b = np.zeros(6, dtype=complex)
    b[3] = 1.0 / (mc + mk)
    return A, b


def footprint(n, nk, radius, foot=None):
    """How much of shape n a push of 1 N at one place has, by the way it is spread along the
    ring: over the two casing masses beside it (foot = None), or as a bell curve of the
    standard width foot (m)."""
    n = np.asarray(n, dtype=float)
    if foot:
        return np.exp(-0.5 * (n * foot / radius) ** 2)
    x = np.where(n > 0, math.pi * n / nk, 1.0)
    return np.where(n > 0, (np.sin(x) / x) ** 2, 1.0)


def ring_modes(lim=None, **ring):
    return RingModes(bearing=dict(kind='spring', kb=0.0, cb=0.0), lim=lim or dict(k=0.1, c=69.0), **ring)


_GAUSS_X = np.array([-0.8611363115940526, -0.3399810435848563, 0.3399810435848563, 0.8611363115940526])
_GAUSS_W = np.array([0.3478548451374538, 0.6521451548625461, 0.6521451548625461, 0.3478548451374538])


def plan_single(launch, nk=720, h=1.0, pre=3 * 3600.0, post=3 * 3600.0, zone=None, ease=None, hat=True, foot=None, c0=30.0,
                lim=None, lim_prog=None, ring=None, nmax=None, keep=('X', 'dX', 'ddX'), quiet=True, grow_tol=1e-7):
    """The planned movement of the ring for one launch that starts at angle 0 at time 0
    (derivations S2). For each shape n the equations with the gap held are solved for the
    known push of the sled. Each shape has motions that die by themselves and one that
    grows (the one the lines are there to hold). The part of the answer that belongs to
    the dying motions is worked out forward in time from the standing shape before the
    launch. The part that belongs to the growing motion is worked out backward in time
    from the standing shape after the sled has stopped, which is the one answer that
    stays bounded. The launch is planned, so its whole course is known ahead.

    zone: length in m (or 'ring') of a zone that travels with the sled, in which lines
    pull the casing down with the sled's whole outward pull, spread evenly (Part C).
    hat: the push is spread over the two casing masses beside the sled, as in the
    particle ring. foot: instead, the push is spread along the ring as a bell curve of
    this standard width in m (the ring model cannot carry a push shorter than a few of
    its masses). c0: the brake of the lines on the mean radius (N s/m2).
    lim_prog: function(t) -> N/m of ring that the LIMs push the cable back with, the
    reaction on the casing going down the reaction lines (Part D).

    Returns the time grid (s from the start of the launch) and, for each shape 0..nmax
    and each time, the complex size of the casing's radial movement X (m), its rate dX
    and its second rate ddX, such that the movement at the angle th along the casing
    (eastward) is the real part of the sum of X_n exp(-i n th)."""
    ring = ring or {}
    rm = ring_modes(lim=lim, **ring)
    nmax = nmax or nk // 2
    t = np.arange(-pre - launch.lead, getattr(launch, 't_done', launch.t_stop) + post + 0.5 * h, h)
    nt = t.size
    # the push at the Gauss points of each step
    tg = (t[:-1, None] + 0.5 * h * (1 + _GAUSS_X[None, :]))            # (nt-1, 4)
    assert launch.t0 == 0.0 and launch.ang0 == 0.0
    fg, thg, vg = launch.force(tg.ravel())
    fg = fg.reshape(tg.shape)
    thg = thg.reshape(tg.shape)
    f_t, th_t, v_t = launch.force(t)
    if zone is not None:
        zg = launch.zone_pull(tg.ravel(), ease).reshape(tg.shape)      # the pull of the zone's lines, N
        z_t = launch.zone_pull(t, ease)
    out = {k: np.zeros((nt, nmax + 1), dtype=np.complex64) for k in keep}
    R = rm.R
    conts = []
    for n in range(0, nmax + 1):
        A, b = reduced_matrix(rm, n, c0=c0)
        shape = footprint(n, nk, R, foot) if (hat or foot) else 1.0
        net_g, net_t = fg, f_t
        if zone is not None:
            if zone == 'ring':
                zn = 1.0 if n == 0 else 0.0
            else:
                x = 0.5 * n * zone / R
                zn = 1.0 if n == 0 else math.sin(x) / x
            net_g = fg - zn * zg
            net_t = f_t - zn * z_t
        amp = shape / (2 * math.pi * R) if n == 0 else shape / (math.pi * R)
        g_g = amp * net_g * np.exp(1j * n * thg)                      # the push in shape n at the Gauss points
        g_t = amp * net_t * np.exp(1j * n * th_t)
        if n == 0:
            x = _plan_mode0(A, b, g_g.real, g_t.real, h, rm, lim_prog, t)
        else:
            x, cont = _plan_mode(A, b, g_g, g_t, h, grow_tol)
            conts.append(cont)
        if 'X' in out:
            out['X'][:, n] = x[:, 0]
        if 'dX' in out:
            out['dX'][:, n] = x[:, 3]
        if 'ddX' in out:
            out['ddX'][:, n] = x @ A[3] + b[3] * g_t
        if 'Yk' in out:
            out['Yk'][:, n] = x[:, 2]
        if 'dYc' in out:
            out['dYc'][:, n] = x[:, 4]
    out['lam'] = np.array([c['lam'] for c in conts])
    out['coef'] = np.array([c['coef'] for c in conts])
    out['stat1'] = np.array([out['X'][-1, 0]] + [c['stat1'] for c in conts])
    out['stat0'] = np.array([out['X'][0, 0]] + [c['stat0'] for c in conts])
    out['t'] = t
    out['f'] = f_t
    out['th'] = th_t
    out['v'] = v_t
    return out


def _plan_mode(A, b, g_g, g_t, h, grow_tol=1e-7):
    """One shape n >= 1: the bounded answer of dz/dt = A z + b g(t). A motion counts as growing
    (and is worked out backward in time) when its rate of growth is above grow_tol (1/s)."""
    from scipy.signal import lfilter
    lam, V = np.linalg.eig(A)
    W = np.linalg.inv(V)
    beta = W @ b
    nt = g_t.size
    sg = 0.5 * h * (1 + _GAUSS_X)
    q = np.empty((nt, 6), dtype=complex)
    for j in range(6):
        lj = lam[j]
        # the push's part in one step: integral of exp(lam (h - s)) g(t_k + s) ds
        ck = beta[j] * 0.5 * h * (g_g * (np.exp(lj * (h - sg)) * _GAUSS_W)[None, :]).sum(axis=1)
        if lj.real <= grow_tol:
            a = np.exp(lj * h)
            q0 = -beta[j] * g_t[0] / lj
            y = lfilter([1.0], [1.0, -a], ck, zi=[a * q0])[0]
            q[0, j] = q0
            q[1:, j] = y
        else:
            a = np.exp(-lj * h)
            qn = -beta[j] * g_t[-1] / lj
            d = -a * ck[::-1]
            y = lfilter([1.0], [1.0, -a], d, zi=[a * qn])[0]
            q[-1, j] = qn
            q[:-1, j] = y[::-1]
    # after the window the push is steady: every motion that dies goes on dying from where it is
    stat = -beta * g_t[-1] / lam
    free = np.where(lam.real <= grow_tol, q[-1] - stat, 0.0)
    cont = dict(lam=lam, coef=V[0] * free, stat1=complex(np.sum(V[0] * stat)), stat0=complex(np.sum(V[0] * (-beta * g_t[0] / lam))))
    return q @ V.T, cont


def _plan_mode0(A, b, g_g, g_t, h, rm, lim_prog, t):
    """Shape 0 (the mean radius): forward in time from the ring at rest under the standing
    sled. The cable keeps its angular momentum, so its speed changes with the radius."""
    from scipy.linalg import expm
    # the state at rest under a steady push g: X, Yk and the cable's steady drift dYc, with no accelerations
    # (the two rows along the ring add up to: m_c dYc + m_k dYk + 2 (m_c W_c - m_k W_k) X does not change;
    # at rest the casing does not slide, so the cable's drift is tied to the radius)
    ratio = -2.0 * (rm.Oc - rm.mk * rm.Ok / rm.mc)
    z = np.zeros(6, dtype=complex)
    z[0] = -b[3] * g_t[0] / (A[3, 0] + A[3, 4] * ratio)
    z[4] = ratio * z[0]
    E = expm(A * h)
    sg = 0.5 * h * (1 + _GAUSS_X)
    Eg = [expm(A * (h - x)) @ b * w * 0.5 * h for x, w in zip(sg, _GAUSS_W)]
    b2 = None
    if lim_prog is not None:
        # the LIMs push the cable back (toward a lower speed) with p N/m; the casing's reaction goes to the ground
        b2 = np.zeros(6, dtype=complex)
        b2[4] = -1.0 / rm.mc
        Eg2 = [expm(A * (h - x)) @ b2 * w * 0.5 * h for x, w in zip(sg, _GAUSS_W)]
    nt = g_t.size
    out = np.empty((nt, 6), dtype=complex)
    out[0] = z
    for k in range(nt - 1):
        z = E @ z
        for i in range(4):
            z = z + Eg[i] * g_g[k, i]
            if b2 is not None:
                z = z + Eg2[i] * lim_prog(t[k] + sg[i])
        out[k + 1] = z
    return out


def quasi_steady(v, f=1.0, n=1, ring=None, lim=None):
    """The size of shape n of the casing's movement (m, complex) for a push f (N) that
    travels eastward at the fixed speed v over the casing, once everything that dies has
    died (derivations S1): X_n = (i n v / R - A)^-1 b x f / (pi R)."""
    rm = ring_modes(lim=lim, **(ring or {}))
    A, b = reduced_matrix(rm, n)
    w = n * v / rm.R
    amp = f / (2 * math.pi * rm.R) if n == 0 else f / (math.pi * rm.R)
    if n == 0:
        return complex(amp * standing_table(0, **(ring or {}))[0])
    return complex(np.linalg.solve(1j * w * np.eye(6) - A, b)[0] * amp)


def corner_formula(v, f, mc=M_CABLE, mk=M_CASING, tension=None, v_rel=V_REL):
    """The corner that a push f travelling at v over the casing, against the cable, leaves
    in the path of the cable and casing (derivations S1): f / (m_c U^2 + m_k v^2 - T),
    U = v + the cable's speed past the casing."""
    tension = T_BOOK if tension is None else tension
    return f / (mc * (v + v_rel) ** 2 + mk * v * v - tension)


# =====================================================================================
# The plan as files, and the standing shapes
# =====================================================================================
def static_response(nk, lim=None, ring=None):
    """For each shape 0..nk/2: the casing's radial movement (m) for a standing radial push
    of 1 N/m on the casing, with the gap held (round 33's R3; shape 0 as in S2)."""
    rm = ring_modes(lim=lim, **(ring or {}))
    out = np.zeros(nk // 2 + 1, dtype=complex)
    A, b = reduced_matrix(rm, 0)
    ratio = -2.0 * (rm.Oc - rm.mk * rm.Ok / rm.mc)
    out[0] = -b[3] / (A[3, 0] + A[3, 4] * ratio)
    for n in range(1, nk // 2 + 1):
        A, b = reduced_matrix(rm, n)
        out[n] = np.linalg.solve(A, -b)[0]
    return out


class Modal:
    """From the sizes X_n of the shapes to the casing masses: the movement at the angle th
    (eastward along the casing) is the real part of the sum of X_n exp(-i n th), and casing
    mass j sits at th_j = 2 pi (j + 0.5) / nk."""

    def __init__(self, nk, radius=R_RING, foot=None):
        self.nk = nk
        n = np.arange(nk // 2 + 1)
        self.n = n
        self.ph = 0.5 * nk * np.exp(1j * math.pi * n / nk)
        self.ph[0] = nk
        self.ph[-1] = 0.0
        self.hat = footprint(n, nk, radius, foot)
        self.amp = self.hat / (math.pi * radius)
        self.amp[0] = 1.0 / (2 * math.pi * radius)
        self.wn = 2.0 * self.hat / nk
        self.wn[0] = 1.0 / nk
        self.radius = radius

    def spread(self, th, zone=None):
        """The share of a push at the angle th that each casing mass gets (the shares add up
        to 1), and, if a zone is given, the shares of an even pull over that length of ring
        centered on th (m, or 'ring')."""
        e = self.wn * np.exp(1j * self.n * th)
        w = self.nodes(e)
        if zone is None:
            return w, None
        if zone == 'ring':
            return w, np.full(self.nk, 1.0 / self.nk)
        x = 0.5 * self.n[1:] * zone / self.radius
        z = e.copy()
        z[1:] *= np.sin(x) / x
        return w, self.nodes(z)

    def nodes(self, X):
        return np.fft.irfft(np.conj(X) * self.ph, self.nk)

    def point(self, th):
        """The shapes of a push of 1 N at the angle th (spread over the two masses beside it)."""
        return self.amp * np.exp(1j * self.n * th)


class PlanFile:
    """The plan of one launch (plan_single), kept on disk and read as it is needed."""

    def __init__(self, kind='heavy', nk=720, h=1.0, pre=9000.0, post=3600.0, post0=30 * 3600.0, launch_kw=None, **opts):
        import hashlib
        launch_kw = dict(launch_kw or {})
        launch_kw.pop('t0', None)
        launch_kw.pop('ang0', None)
        self.launch = LAUNCHES[kind](**launch_kw)
        key = repr((kind, nk, h, pre, post, sorted(launch_kw.items()), sorted((k, repr(v)) for k, v in opts.items() if k != 'lim_prog' and v is not None),
                    opts.get('lim_tag')))
        self.key = '%s_%s' % (kind, hashlib.md5(key.encode()).hexdigest()[:10])
        base = os.path.join(LOGS, 'plan_' + self.key)
        opts2 = {k: v for k, v in opts.items() if k != 'lim_tag'}
        if not os.path.exists(base + '_meta.pkl'):
            t0 = time.time()
            p = plan_single(self.launch, nk=nk, h=h, pre=pre, post=post, **opts2)
            p0 = plan_single(self.launch, nk=nk, h=h, pre=pre, post=post0, **dict(opts2, nmax=0))
            for k in ('X', 'dX', 'ddX'):
                np.save(base + '_%s.npy' % k, p[k])
            meta = {k: p[k] for k in ('lam', 'coef', 'stat0', 'stat1', 't', 'f', 'th', 'v')}
            meta['t0'] = p0['t']
            for k in ('X', 'dX', 'ddX'):
                meta[k + '0'] = p0[k][:, 0].real.astype(float)
            with open(base + '_meta.pkl', 'wb') as f:
                pickle.dump(meta, f)
            print('plan %s worked out in %.0f s' % (self.key, time.time() - t0), flush=True)
        with open(base + '_meta.pkl', 'rb') as f:
            m = pickle.load(f)
        self.__dict__.update(m)
        self.X = np.load(base + '_X.npy', mmap_mode='r')
        self.dX = np.load(base + '_dX.npy', mmap_mode='r')
        self.ddX = np.load(base + '_ddX.npy', mmap_mode='r')
        self.h = h
        self.nmax = self.X.shape[1] - 1
        self.npad = nk // 2 - self.nmax          # shapes above nmax are not planned (they are left at zero)

    def eval(self, tau):
        """X, dX, ddX of every shape at the time tau (s after the start of the launch)."""
        t, h = self.t, self.h
        if tau <= t[0]:
            X = self.stat0.astype(complex)
            dX = np.zeros_like(X)
            ddX = np.zeros_like(X)
        elif tau >= t[-1]:
            X = self.stat1.astype(complex)
            dX = np.zeros_like(X)
            ddX = np.zeros_like(X)
            # what has not yet died goes on dying; a motion that has fallen below exp(-40) is left out
            # (and an exponential that underflows is very slow to work out)
            ex = self.lam * (tau - t[-1])
            live = (ex.real > -40.0) & (self.coef != 0)      # (the growing motion has no part after the window: its size there is zero)
            e = np.zeros_like(ex)
            e[live] = np.exp(ex[live]) * self.coef[live]
            X[1:] += e.sum(axis=1)
            dX[1:] = (self.lam * e).sum(axis=1)
            ddX[1:] = (self.lam**2 * e).sum(axis=1)
        else:
            x = (tau - t[0]) / h
            k = min(int(x), t.size - 2)
            s = x - k
            h00, h10, h01, h11 = (1 + 2 * s) * (1 - s) ** 2, s * (1 - s) ** 2, s * s * (3 - 2 * s), s * s * (s - 1)
            X = h00 * self.X[k] + h10 * h * self.dX[k] + h01 * self.X[k + 1] + h11 * h * self.dX[k + 1]
            dX = h00 * self.dX[k] + h10 * h * self.ddX[k] + h01 * self.dX[k + 1] + h11 * h * self.ddX[k + 1]
            ddX = (1 - s) * self.ddX[k] + s * self.ddX[k + 1]
            X = X.astype(complex)
            dX = dX.astype(complex)
            ddX = ddX.astype(complex)
        # the mean radius from its own long series
        t0 = self.t0
        if tau <= t0[0]:
            X[0], dX[0], ddX[0] = self.X0[0], 0.0, 0.0
        elif tau >= t0[-1]:
            X[0], dX[0], ddX[0] = self.X0[-1], 0.0, 0.0
        else:
            x = (tau - t0[0]) / h
            k = min(int(x), t0.size - 2)
            s = x - k
            h00, h10, h01, h11 = (1 + 2 * s) * (1 - s) ** 2, s * (1 - s) ** 2, s * s * (3 - 2 * s), s * s * (s - 1)
            X[0] = h00 * self.X0[k] + h10 * h * self.dX0[k] + h01 * self.X0[k + 1] + h11 * h * self.dX0[k + 1]
            dX[0] = h00 * self.dX0[k] + h10 * h * self.ddX0[k] + h01 * self.dX0[k + 1] + h11 * h * self.ddX0[k + 1]
            ddX[0] = (1 - s) * self.ddX0[k] + s * self.ddX0[k + 1]
        if self.npad > 0:
            z = np.zeros(self.npad, dtype=complex)
            return np.concatenate([X, z]), np.concatenate([dX, z]), np.concatenate([ddX, z])
        return X, dX, ddX


# =====================================================================================
# The controllers of round 33 with a reference that moves
# =====================================================================================
class FollowRing34(FollowRing):
    """Round 32's following law on the ring with round 33's reference (the shape worked out
    ahead plus a slow trim driven by the gap), for a reference that moves: the rates are
    counted from the reference's own rate, and a commanded support `f_plan` (N/m on each
    casing mass, outward) is added to the support of the standing weight. The owner sets
    ff_ref (m), ref_rate (m/s) and f_plan before each step."""

    def __init__(self, ring, **kw):
        super().__init__(ring, **kw)
        self.ref_rate = np.zeros(ring.nk)
        self.f_plan = np.zeros(ring.nk)
        self.owner = None

    def __call__(self, rg, gap, gapdot):
        nk = self.nk
        if self.owner is not None:
            self.owner.update(rg)
        dt = rg.t - self.t_last
        if dt > 0 and self.ti is not None:
            if self.owner is not None:
                # no trim within a few casing masses of a known load: the coarse ring's own gap error at a
                # loaded mass would be trimmed there, and left behind as an error when the load moves on
                far = ~self.owner.near
                self.z[far] += dt * (gap[far] - self.z[far]) / self.t2
                self.trim[far] -= dt * self.z[far] / self.ti
            else:
                self.z += dt * (gap - self.z) / self.t2
                self.trim -= dt * self.z / self.ti
        self.t_last = rg.t
        rg.rref = self.r0 + self.ff_ref + self.trim
        u = rg._rk - rg.rref
        uh = np.fft.rfft(u)
        ch = np.fft.rfft(u - gap)
        vh = np.fft.rfft(rg._rdk - self.ref_rate)
        gh = np.fft.rfft(gapdot)
        du = -(1j * self.nn) * uh / self.r0
        eh = self.h * ch - self.gam_n * uh - self.tau_n * self.h * (vh + self.u * du)
        edh = self.h * (vh - gh) - self.gam_n * vh
        ff = (rg.mkn + rg.load_mass) * rg.g_net / rg.dlk + self.f_plan
        return ff + np.fft.irfft(self.k * eh + self.c * edh, nk)


class Lines34:
    """The vertical lines of round 33 (LinesHold) with a reference that moves.

    The controller works on the ring's shapes of up to `modes` waves. For shapes of one
    wave and more:
        pull = -k (u - ref) - c_ride (d(u - ref)/dt + u_ride d(u - ref)/ds),
    the brake riding with the shapes at u_ride on the departure from the reference. The
    reference is the planned shape (set_feed, with its rate) plus round 33's slow trim.
    For the mean radius the brake works on the casing's own rate, -c0 du/dt: the plan is
    worked out with that brake in it.
    delay: the pull acts this many seconds after it is commanded (spools on the ground);
    the controller shifts the shape along the cable's travel by adv x delay, as in round 33.
    z_top: the wave resistance of a station's lines (N s/m). A line whose spool takes up
    the returning wave pulls at its top with the commanded pull (late by the delay) plus
    z_top x the speed of its top, less the planned speed if the spool is told of it.
    fsc: dict(m, k, c): the lines end on a piece of the force spreader cable of mass m (kg)
    that hangs from the casing on hangers of stiffness k (N/m) and damping c (N s/m)."""

    def __init__(self, rg, kappa, k=1.0, modes=20, c_ride=100.0, u_ride=7928.0, stations=48, tl=12 * 3600.0, follow=True,
                 delay=0.0, adv=7928.0, dt=0.08, c0=30.0, z_top=0.0, fsc=None, round33=False, spread=0.0):
        nk = rg.nk
        self.nk, self.k, self.modes, self.c_ride, self.u_ride, self.tl, self.c0 = nk, k, modes, c_ride, u_ride, tl, c0
        self.round33 = round33
        idx = (np.round((np.arange(stations) + 0.5) * nk / stations - 0.5).astype(int)) % nk
        self.wgt = np.zeros(nk)
        np.add.at(self.wgt, idx, CIRC / stations)
        self.idx = idx
        self.nn = np.arange(nk // 2 + 1)
        self.sel = self.nn <= modes
        g = np.zeros(nk // 2 + 1)
        g[:modes + 1] = np.clip(1.0 + k / kappa[:modes + 1], -1.0, 1.0)
        self.gain = g if follow else 0.0 * g
        self.trim = np.zeros(nk // 2 + 1, dtype=complex)
        self.feed = np.zeros(nk // 2 + 1, dtype=complex)
        self.feed_rate = np.zeros(nk // 2 + 1, dtype=complex)
        self.t_last = rg.t
        self.delay = delay
        self.nd = int(round(delay / dt))
        self.buf = []
        self.shift = np.exp(1j * self.nn * adv * delay / rg.r0) if delay else None
        self.r0 = rg.r0
        self.z_top = z_top
        self.v_plan = np.zeros(nk)
        # spread: each station's pull is spread along the casing as a bell curve of this standard width (m), as
        # the sled's push is (a pull at one casing mass shakes the coarse ring's cable; a real line divides)
        self.spread = None
        if spread:
            self.spread = np.exp(-0.5 * (self.nn * spread / rg.r0) ** 2)
        self.station_pull = np.zeros(stations)
        self.fsc = fsc
        if fsc:
            self.uf = np.zeros(stations)
            self.vf = np.zeros(stations)
            self.fsc_peak = dict(travel=0.0, hanger=0.0)

    def set_feed(self, u_ff, rate=None):
        self.feed = np.fft.rfft(u_ff)
        self.feed_rate = np.fft.rfft(rate) if rate is not None else 0.0 * self.feed
        self.v_plan = rate if rate is not None else np.zeros(self.nk)

    def __call__(self, r):
        nk = self.nk
        uh = np.fft.rfft(r._rk - self.r0)
        vh = np.fft.rfft(r._rdk)
        dt = r.t - self.t_last
        self.t_last = r.t
        ref = self.feed + self.trim
        if dt > 0:
            self.trim += dt * self.gain * (uh - ref) / self.tl
        dref = self.gain * (uh - ref) / self.tl + self.feed_rate
        cmd = -self.k * (uh - ref) - self.c_ride * (vh - dref + self.u_ride * (-(1j * self.nn) * (uh - ref) / self.r0))
        if not self.round33:
            cmd[0] = -self.k * (uh[0] - ref[0]) - self.c0 * vh[0]
        cmd = np.where(self.sel, cmd, 0.0)
        if self.shift is not None:
            cmd = cmd * self.shift
        if self.nd:
            self.buf.append(cmd)
            cmd = self.buf.pop(0) if len(self.buf) > self.nd else 0.0 * cmd
        f = np.fft.irfft(cmd, nk) * self.wgt
        if self.z_top:
            # the lines' own wave resistance at their top, on the part of the casing's speed that is not planned
            f[self.idx] -= self.z_top * (r._rdk[self.idx] - self.v_plan[self.idx])
        if self.fsc and dt > 0:
            # the lines pull on a piece of the force spreader cable; the hangers pass it to the casing
            m, kh, ch = self.fsc['m'], self.fsc['k'], self.fsc['c']
            uk = r._rk[self.idx] - self.r0
            vk = r._rdk[self.idx]
            pull = -f[self.idx]                       # N, downward on the piece (the lines' change of pull)
            # implicit step of the piece: m dv = (kh (uk - uf) + ch (vk - vf) - pull) dt
            den = m + ch * dt + kh * dt * dt
            vf = (m * self.vf + dt * (kh * (uk - self.uf) + ch * vk - pull)) / den
            self.uf += dt * vf
            self.vf = vf
            hang = kh * (uk - self.uf) + ch * (vk - vf)   # N, the hangers' change of pull (positive pulls the casing down)
            f = np.zeros(nk)
            f[self.idx] = -hang
            self.fsc_peak['travel'] = max(self.fsc_peak['travel'], float(np.abs(self.uf - uk).max()))
            self.fsc_peak['hanger'] = max(self.fsc_peak['hanger'], float(np.abs(hang).max()))
        self.station_pull = f[self.idx].copy()
        if self.spread is not None:
            f = np.fft.irfft(np.fft.rfft(f) * self.spread, nk)
        r.f_lines = f
        return f


# =====================================================================================
# The particle ring with sleds that move
# =====================================================================================
def held34(**kw):
    """The arrangement of round 33 (r33.held33) with the additions of this round.
    ref: 'plan' (the references carry the planned movement of the launch) or 'standing'
    (round 33 as it is: the standing shape of the loads before the launch, nothing more).
    launches: list of dict(kind, ang0 (degrees), t0 (s), know). The loaded sled's weight
    comes onto its starting place 3.5 to 3 hours before t0, with its own planned movement.
    loads: standing loads, list of dict(ang, kg, t0, ramp): each comes on from t0 over
    `ramp` seconds, with its own planned movement (the ring starts unloaded and at rest).
    foot: the sled's push is spread along the ring as a bell curve of this standard width
    (m); the ring model's masses are 62 km apart and ring with a push at one point."""
    par = r33.held33()
    par['lines'] = dict(k=1.0, modes=20, c_ride=100.0, u_ride=7928.0, stations=48, tl=12 * 3600.0, follow=True, delay=0.0, adv=7928.0, c0=30.0, spread=185e3)
    par.update(ref='plan', launches=[], loads=[], settle=0.0, ramp=0.0, rec=20.0, rec_settle=600.0, foot=185e3,
               plan=dict(), zone=None, ease=None, t_after=6 * 3600.0, snaps=(), start=None, save_state=None)
    for key in ('law', 'lines', 'lim', 'plan'):
        if key in kw:
            v = kw.pop(key)
            par[key] = None if v is None else dict(par[key], **v)
    par.update(kw)
    return par


def _hat_cdf(x):
    """Integral from far left to x of the hat that is 1 at 0 and 0 at -1 and +1."""
    x = np.clip(x, -1.0, 1.0)
    return np.where(x < 0, 0.5 * (1 + x) ** 2, 1.0 - 0.5 * (1 - x) ** 2)


_PLANS = {}


def _plan(kind, launch_kw, par, nk, **extra):
    opts = dict(c0=(par['lines'] or {}).get('c0', 30.0), lim=par.get('lim') and dict(k=par['lim']['k'], c=par['lim']['c']))
    opts.update(par.get('plan', {}))
    if kind == 'stand':
        # the LIMs' program of Part D belongs to a launch, not to a load that stands
        opts.pop('lim_prog', None)
        opts.pop('lim_tag', None)
    opts.update(extra)
    key = repr((kind, nk, sorted(launch_kw.items()), sorted((k, repr(v)) for k, v in opts.items())))
    if key not in _PLANS:
        _PLANS[key] = PlanFile(kind=kind, nk=nk, launch_kw=launch_kw, **opts)
    return _PLANS[key]


def launch_and_plan(ld, par, nk):
    d = dict(ld)
    kind = d.pop('kind', 'heavy')
    know = d.pop('know', 1.0)
    late = d.pop('late', 0.0)
    la = LAUNCHES[kind](**d)
    kw = {k: v for k, v in d.items() if k not in ('t0', 'ang0')}
    return la, _plan(kind, kw, par, nk, zone=par.get('zone'), ease=par.get('ease'), foot=par.get('foot')), know, late


def stand_and_plan(ld, par, nk):
    kw = dict(kg=ld['kg'], ramp=ld.get('ramp', 1800.0))
    if ld.get('t_off') is not None:
        kw['t_off'] = ld['t_off']
    la = Stand(t0=ld.get('t0', 9000.0), ang0=ld['ang'], **kw)
    return la, _plan('stand', kw, par, nk, hat=False, foot=par.get('foot'))


def prepare_plans(par):
    """Work out the plans of a case ahead (so that runs side by side do not write the same file)."""
    nk = par.get('n', 720)
    par, _ = _with_lim(par)
    for ld in par['launches']:
        launch_and_plan(ld, par, nk)
    for ld in par['loads']:
        stand_and_plan(ld, par, nk)


class Director:
    """Knows the launches and the standing loads. Before each step it works out, for the
    time of the step: the sleds' push on the casing masses, the lines' pull in a zone that
    travels with a sled (if asked for), the reference shape with its rate, and the
    commanded support. It hands them to the law and to the lines, and keeps the records
    that have to be taken at every step."""

    def __init__(self, rg, law, lines, par, S):
        self.rg, self.law, self.lines, self.par = rg, law, lines, par
        nk = rg.nk
        self.nk = nk
        self.foot = par.get('foot')
        self.modal = Modal(nk, rg.r0, self.foot)
        self.modal_hat = Modal(nk, rg.r0)
        self.near_w = 2 + (int(math.ceil(2.5 * self.foot / rg.dlk)) if self.foot else 0)
        self.S = S
        self.mode = par['ref']
        self.launches = []
        for ld in par['launches']:
            la, plan, know, late = launch_and_plan(ld, par, nk)
            self.launches.append(dict(la=la, plan=plan, know=know, late=late, rot=np.exp(1j * self.modal.n * math.radians(la.ang0))))
        self.loads = par['loads']
        # a standing load is spread along the ring like the sled's push (the same bell curve), or, with
        # no spread, shared by the two casing masses beside it as in round 33
        if self.foot:
            self.wts = [self.modal.spread(math.radians(ld['ang']))[0] for ld in self.loads]
        else:
            self.wts = [r33.node_weights(rg, ld['ang']) for ld in self.loads]
        # each standing load: a mass on the two casing masses beside it, and the planned movement of a
        # load of that weight that comes on at the middle of each of the two (shares as the weights)
        self.stands = []
        for ld, w in zip(self.loads, self.wts):
            la, plan = stand_and_plan(ld, par, nk)
            if self.foot:
                rots = [(1.0, np.exp(1j * self.modal.n * math.radians(ld['ang'])))]
            else:
                rots = [(w[j], np.exp(1j * self.modal.n * 2 * math.pi * (j + 0.5) / nk)) for j in np.nonzero(w)[0]]
            self.stands.append(dict(la=la, plan=plan, rots=rots, w=w, know=ld.get('know', 1.0)))
        self.fixed_near = np.zeros(nk, dtype=bool)
        self.static_loads = np.zeros(nk)
        for w in self.wts:
            j = int(np.argmax(w))
            self.fixed_near[(j + np.arange(-self.near_w, self.near_w + 1)) % nk] = True
        self.t_cache = None
        self.load_frac = None
        self.frac = 1.0
        self.zone = par.get('zone')
        self.j_arr = np.arange(nk)
        self.reset_max()
        self.f_out = np.zeros(nk)
        self.near = self.fixed_near.copy()
        self.sled = []
        self.lim_extra = 0.0

    def reset_max(self):
        self.mx = dict(gap=0.0, gap_far=0.0, gap_near=0.0, dep_far=0.0, fl=0.0, lim=0.0, vst=0.0, fzone=0.0)

    def fraction(self, t):
        ramp = self.par['ramp']
        return min(1.0, max(0.0, (t - 3600.0) / ramp)) if ramp > 0 else 1.0

    def update(self, r):
        t = r.t
        if t == self.t_cache:
            return
        self.t_cache = t
        nk = self.nk
        frac = self.fraction(t)
        self.frac = frac
        X = np.zeros(nk // 2 + 1, dtype=complex)
        dX = np.zeros(nk // 2 + 1, dtype=complex)
        ddX = np.zeros(nk // 2 + 1, dtype=complex)
        f_out = np.zeros(nk)
        f_zone = np.zeros(nk)
        near = self.fixed_near.copy()
        self.sled = []
        for L_ in self.launches:
            la = L_['la']
            f, th, v = la.force(t)
            f, th, v = float(f[0]) * frac, float(th[0]), float(v[0])
            x = th / (2 * math.pi) * nk - 0.5
            j = int(math.floor(x))
            fz = float(la.zone_pull(t, self.par.get('ease'))[0]) if self.zone is not None else 0.0
            w, wz = self.modal.spread(th, self.zone if fz > 0 else None)
            f_out += f * w
            near[(j + np.arange(-self.near_w, self.near_w + 2)) % nk] = True
            self.sled.append((f, th, v))
            if wz is not None:
                f_zone -= fz * wz
            if self.mode == 'plan':
                a, b, c = L_['plan'].eval(t + L_['late'] - la.t0)
                k = L_['know'] * frac
                X += k * a * L_['rot']
                dX += k * b * L_['rot']
                ddX += k * c * L_['rot']
            else:
                # round 33 as it is: the standing shape of the sled where it stood before the launch, and
                # nothing more (the plan is followed while the weight comes on, and frozen from then on)
                a, b, c = L_['plan'].eval(min(t - la.t0, -0.5 * la.t_load))
                X += a * L_['rot']
                dX += b * L_['rot']
                ddX += c * L_['rot']
        if self.stands:
            fr = tuple(float(S_['la'].fraction(t)[0]) for S_ in self.stands)
            if fr != self.load_frac:
                m = np.zeros(nk)
                for f_, S_ in zip(fr, self.stands):
                    m += f_ * S_['la'].kg * S_['w']
                r.set_load(m)
                self.load_frac = fr
        seen = {}
        for S_ in self.stands:
            if self.mode == 'plan' or self.par.get('stand_plan', True):
                key = (id(S_['plan']), S_['la'].t0)
                if key not in seen:                    # loads of the same kind that came on together share one plan
                    seen[key] = S_['plan'].eval(t - S_['la'].t0)
                a, b, c = seen[key]
            else:
                a = S_['plan'].stat1 * float(S_['la'].fraction(t)[0])
                b = c = 0.0 * a
            for wj, rot in S_['rots']:
                k = wj * S_['know']
                X += k * a * rot
                dX += k * b * rot
                ddX += k * c * rot
        u_ref = self.modal.nodes(X)
        rate = self.modal.nodes(dX)
        acc = self.modal.nodes(ddX)
        self.u_ref, self.rate, self.acc = u_ref, rate, acc
        self.f_out = f_out + f_zone
        self.f_zone = f_zone
        self.near = near
        law = self.law
        law.ff_ref = u_ref
        if self.mode == 'plan':
            law.ref_rate = rate
            law.f_plan = (-self.f_out + r.mkn * acc) / r.dlk - r.mk0 * ((r.v_casing / r.r0) ** 2 + 2 * r.gm / r.r0**3) * u_ref
        else:
            law.ref_rate = rate
            law.f_plan = (-f_out + r.mkn * acc) / r.dlk
        if self.lines is not None:
            self.lines.set_feed(u_ref, rate)

    def hold(self, r):
        """The outside forces on the casing: the lines, the sleds' push, the zone's pull."""
        self.update(r)
        fl = self.lines(r) if self.lines is not None else np.zeros(self.nk)
        g = np.abs(r.gap)
        mx = self.mx
        gm = float(g.max())
        mx['gap'] = max(mx['gap'], gm) if math.isfinite(gm) else float('inf')
        mx['gap_far'] = max(mx['gap_far'], float(g[~self.near].max()))
        mx['gap_near'] = max(mx['gap_near'], float(g[self.near].max()))
        mx['dep_far'] = max(mx['dep_far'], float(np.abs(r._rk - r.rref)[~self.near].max()))
        if self.lines is not None:
            mx['fl'] = max(mx['fl'], float(np.abs(self.lines.station_pull).max()))
            mx['vst'] = max(mx['vst'], float(np.abs(r._rdk[self.lines.idx]).max()))
        mx['fzone'] = max(mx['fzone'], float(np.abs(self.f_zone).max()))
        f = fl + self.f_out
        zz = self.par.get('z_zone')
        if zz:
            # the wave resistance of the zone's lines (N s/m2 of ring) on the part of the casing's speed that is not planned
            f = f - zz * r.dlk * (r._rdk - self.rate)
        return f, np.zeros(self.nk)


def get_state(rg, law, lines, extra=None):
    st = dict(t=rg.t, xc=rg.xc.copy(), yc=rg.yc.copy(), vxc=rg.vxc.copy(), vyc=rg.vyc.copy(), xk=rg.xk.copy(), yk=rg.yk.copy(),
              vxk=rg.vxk.copy(), vyk=rg.vyk.copy(), load_mass=rg.load_mass.copy(), work=(rg.work_bearing, rg.work_outside, rg.work_mass),
              law=dict(trim=law.trim.copy(), z=law.z.copy(), t_last=law.t_last))
    if lines is not None:
        st['lines'] = dict(trim=lines.trim.copy(), t_last=lines.t_last, buf=[b.copy() for b in lines.buf])
        if lines.fsc:
            st['lines'].update(uf=lines.uf.copy(), vf=lines.vf.copy())
    if extra:
        st.update(extra)
    return st


def set_state(rg, law, lines, st):
    rg.t = st['t']
    for k in ('xc', 'yc', 'vxc', 'vyc', 'xk', 'yk', 'vxk', 'vyk', 'load_mass'):
        setattr(rg, k, st[k].copy())
    rg.work_bearing, rg.work_outside, rg.work_mass = st['work']
    law.trim, law.z, law.t_last = st['law']['trim'].copy(), st['law']['z'].copy(), st['law']['t_last']
    if lines is not None and 'lines' in st:
        lines.trim, lines.t_last = st['lines']['trim'].copy(), st['lines']['t_last']
        if len(st['lines']['buf']) <= lines.nd:
            lines.buf = [b.copy() for b in st['lines']['buf']]
        if lines.fsc and 'uf' in st['lines']:
            lines.uf, lines.vf = st['lines']['uf'].copy(), st['lines']['vf'].copy()


def launch_case(par):
    """One run of the particle ring: the loads and the loaded sleds come on, then the launches."""
    par_in = par
    par, prog_tau = _with_lim(par)
    rg = Ring(n=par.get('n', 720), kb=1e4, **r33.ring_kw(par))
    dt = par['dt']
    nk = rg.nk
    lim = par.get('lim')
    S = static_response(nk, lim=dict(k=lim['k'], c=lim['c']) if lim else None)
    kappa = 1.0 / S.real
    law = FollowRing34(rg, **par['law'])
    rg.law = law
    lines = Lines34(rg, kappa, dt=dt, **par['lines']) if par.get('lines') else None
    if lim:
        rg.lim = r33.lim_hold(rg, **lim)
    di = Director(rg, law, lines, par, S)
    law.owner = di
    rg.hold = di.hold
    react = dict(f=0.0)
    if prog_tau is not None:
        # Part D: the LIMs push the cable back with p(t) N for each meter (the cable runs westward, so the push
        # on it is eastward and the push on the casing westward); the casing's share goes down the reaction
        # lines to the ground (an outside force along the ring on the casing, equal and opposite)
        base_lim = rg.lim
        t0_first = di.launches[0]['la'].t0
        base_hold = rg.hold

        t0_all = [L_['la'].t0 for L_ in di.launches]

        def lim_with_push(r):
            p = sum(prog_tau(r.t - t0_) for t0_ in t0_all)
            react['f'] = p
            return base_lim(r) - p * r.dlk

        def hold_with_reaction(r):
            fr, ft = base_hold(r)
            return fr, ft + react['f'] * r.dlk
        rg.lim = lim_with_push
        rg.hold = hold_with_reaction
    t_settle = par['settle']
    if par.get('start'):
        with open(os.path.join(LOGS, par['start']), 'rb') as f:
            set_state(rg, law, lines, pickle.load(f))
    loads, wts = di.loads, di.wts
    state = dict(frac=None)

    def apply_loads(t):
        fr = tuple(float(S_['la'].fraction(t)[0]) for S_ in di.stands)
        if fr != state['frac'] and loads:
            m = np.zeros(nk)
            for f_, ld, w in zip(fr, loads, wts):
                m += f_ * ld['kg'] * w
            if state['frac'] is None and par.get('start'):
                rg.load_mass = m.copy()
            else:
                rg.set_load(m)
        state['frac'] = fr
    rg._acc()
    e0, l0 = rg.energy() - rg.work_bearing - rg.work_outside - rg.work_mass, rg.ang_momentum()
    t_last_launch = max([L_['la'].t0 + L_['la'].t_done for L_ in di.launches], default=t_settle)
    t_end = par.get('t_end', t_last_launch + par['t_after'])
    t_end = dt * round(t_end / dt)                # a whole number of steps, so that the run ends
    rec, rec_settle = par['rec'], par['rec_settle']
    t_fine = par.get('t_fine', min([L_['la'].t0 for L_ in di.launches], default=t_settle) - 1800.0)
    out = {k: [] for k in ('t', 'gap', 'gap_far', 'gap_near', 'dep_far', 'fl', 'lim', 'slide', 'vst', 'ten', 'e_resid', 'modes', 'plan_modes',
                           'sled', 'fzone', 'cable_speed')}
    snaps = {}
    snap_t = sorted(par.get('snaps', ()))
    nmodes = par.get('nmodes', 12)
    ok = True
    info = dict(t_15mm=None, t_stop=None)
    saved = False
    prog_next, wall0 = 3600.0, time.time()
    while rg.t < t_end - 0.5 * dt:
        step = rec_settle if rg.t < t_fine - 1e-6 else rec
        t1 = min(rg.t + step, t_end)
        if rg.t < t_fine - 1e-6 and t1 > t_fine:
            t1 = t_fine
        if par.get('save_state') and not saved and rg.t >= par.get('save_at', t_fine) - 1e-6:
            with open(os.path.join(LOGS, par['save_state']), 'wb') as f:
                pickle.dump(get_state(rg, law, lines), f)
            saved = True
        di.reset_max()
        lim_max = 0.0
        nsub = max(1, int(round((t1 - rg.t) / min(step, 10.0))))
        tt = np.linspace(rg.t, t1, nsub + 1)[1:]
        for ts_ in tt:
            rg.run(ts_, dt)
            if rg.lim is not None:
                lim_max = max(lim_max, float(np.abs(rg.f_lim).max() / rg.dlk))
        mx = di.mx
        out['t'].append(rg.t)
        for k in ('gap', 'gap_far', 'gap_near', 'dep_far', 'fl', 'vst', 'fzone'):
            out[k].append(mx[k])
        out['lim'].append(lim_max)
        out['slide'].append(float(np.abs(getattr(rg, 'lim_ds', np.zeros(1))).max()))
        out['ten'].append(float(rg.ten.mean()))
        out['e_resid'].append(rg.energy() - rg.work_bearing - rg.work_outside - rg.work_mass - e0)
        out['modes'].append(rg.shape_modes('casing', nmodes))
        ur = di.u_ref
        uh = np.fft.rfft(ur) / nk
        pm = 2 * np.abs(uh[:nmodes + 1])
        pm[0] = uh[0].real
        out['plan_modes'].append(pm)
        out['sled'].append(di.sled[0] if di.sled else (0.0, 0.0, 0.0))
        rc = np.hypot(rg.xc, rg.yc)
        out['cable_speed'].append(float((np.abs(rg.xc * rg.vyc - rg.yc * rg.vxc) / rc).mean()))
        if info['t_15mm'] is None and mx['gap_far'] > 0.015:
            info['t_15mm'] = rg.t
        if rg.t >= prog_next:
            # a line of progress in the console file of the part
            print('   [%d] %5.1f h of %5.1f h, %4.0f min of computing: gap far %.2f mm, near %.2f mm, line stations %.3f MN'
                  % (os.getpid(), rg.t / 3600.0, t_end / 3600.0, (time.time() - wall0) / 60.0, 1e3 * mx['gap_far'], 1e3 * mx['gap_near'], mx['fl'] / 1e6), flush=True)
            prog_next += 3600.0
        while snap_t and rg.t >= snap_t[0] - 1e-6:
            ts_ = snap_t.pop(0)
            rk, thk = rg.polar_casing()
            snaps[ts_] = dict(t=rg.t, u=rk - rg.r0, ref=rg.rref - rg.r0, plan=di.u_ref.copy(), gap=rg.gap.copy(), sled=list(di.sled),
                              f_lines=(lines.station_pull.copy() if lines is not None else None), fb=rg.fb / rg.dlk)
        if mx['gap'] > par.get('gap_stop', 1.0) or not np.isfinite(mx['gap']):
            ok = False
            info['t_stop'] = rg.t
            break
    res = {k: np.array(v) for k, v in out.items()}
    rk, thk = rg.polar_casing()
    res.update(par=par_in, ok=ok, snaps=snaps, t_15mm=info['t_15mm'], t_stop=info['t_stop'], tension0=rg.tension0, e0=e0,
               l_change=rg.ang_momentum() - l0, l0=l0, t_settle=t_settle,
               final=dict(u=rk - rg.r0, ref=rg.rref - rg.r0, gap=rg.gap.copy()),
               launches=[dict(t0=L_['la'].t0, t_rel=L_['la'].t0 + L_['la'].t_rel, t_stop=L_['la'].t0 + L_['la'].t_stop, ang0=L_['la'].ang0, name=L_['la'].name) for L_ in di.launches],
               fsc_peak=(lines.fsc_peak if (lines is not None and lines.fsc) else None))
    return res


def lim_program(la, share=1.0, cap=71e6, h=1.0, t_end=None):
    """Part D: the LIMs slow the cable while the sled pulls outward, so that the cable's own
    outward pressure falls by `share` of what the sled adds, averaged around the ring
    (derivations S8): the cable's change of speed is -share x F R / (2 m_c v_c C). After
    the release the aim is the full figure for the sled's pull of the moment. The thrust
    is held inside `cap` (the LIMs' 71 MN). Returns the times (s from the start of the
    launch), the cable's change of speed (m/s) and the thrust on the cable (N, positive
    slows it)."""
    t_end = t_end or la.t_stop + 4 * 3600.0
    t = np.arange(-600.0, t_end, h)
    f = np.maximum(la.force(t + la.t0)[0], 0.0)
    k = R_RING / (2 * M_CABLE * V_CABLE * CIRC)
    target = -f * k * np.where(t < la.t_rel, share, 1.0)
    rate = cap / (M_CABLE * CIRC)
    dv = np.zeros_like(t)
    for i in range(1, t.size):
        dv[i] = dv[i - 1] + min(max(target[i] - dv[i - 1], -rate * h), rate * h)
    thrust = -np.gradient(dv, h) * M_CABLE * CIRC
    return t, dv, thrust, target


def _with_lim(par):
    """A copy of the case with the LIMs' program of Part D (par['lim_prog'] = dict(share, cap))
    put into the plan's options as a function of the time after the start of the launch."""
    spec = par.get('lim_prog')
    if not spec:
        return par, None
    ld = dict(par['launches'][0])
    kind = ld.pop('kind', 'heavy')
    for k in ('know', 'late', 't0', 'ang0'):
        ld.pop(k, None)
    la = LAUNCHES[kind](**ld)
    tt, dv, thrust, target = lim_program(la, **spec)
    per_m = thrust / CIRC

    def prog(tau):
        return float(np.interp(tau, tt, per_m, left=0.0, right=0.0))
    par2 = dict(par)
    par2['plan'] = dict(par.get('plan', {}), lim_prog=prog, lim_tag=repr(sorted(spec.items())))
    return par2, prog


# =====================================================================================
# Running and reporting
# =====================================================================================
T0 = 6 * 3600.0              # s, the start of a launch in the runs: the sled's weight has stood for 3 hours by then


def pmap(func, jobs):
    from multiprocessing import Pool
    if len(jobs) == 1 or NPROC == 1:
        return [func(j) for j in jobs]
    with Pool(min(NPROC, len(jobs))) as pool:
        return pool.map(func, jobs, chunksize=1)


def run_cases(log, cases, pkl, **kw):
    for _, par in cases:
        prepare_plans(par)
    t0 = time.time()
    res = pmap(launch_case, [par for _, par in cases])
    save(pkl, [(name, r) for (name, _), r in zip(cases, res)])
    log('(%.0f min of computing)' % ((time.time() - t0) / 60.0))
    log('')
    for (name, _), r in zip(cases, res):
        report34(log, name, r, **kw)
        log('')
    return res


def _span(r, a, b):
    t = r['t']
    return (t > a + 1e-6) & (t <= b + 1e-6)


def report34(log, name, r, profile=True):
    t = r['t']
    log('  %s' % name)
    if not r['ok']:
        log('     STOPPED at %.0f s (%.2f h): gap error over %.1f m' % (r['t_stop'], r['t_stop'] / 3600.0, r['par'].get('gap_stop', 1.0)))
    ls = r['launches']
    if ls:
        t0, t_rel, t_stop = min(x['t0'] for x in ls), max(x['t_rel'] for x in ls), max(x['t_stop'] for x in ls)
        spans = [('loading and standing', 0.0, t0), ('launch', t0, t_rel), ('braking the sled', t_rel, t_stop)]
        for a in (1.0, 3.0, 6.0, 12.0, 24.0):
            b = (0.0, 1.0, 3.0, 6.0, 12.0)[(1.0, 3.0, 6.0, 12.0, 24.0).index(a)]
            if t[-1] >= t_stop + a * 3600.0 - 1.0:
                spans.append(('%g to %g h after the sled stops' % (b, a), t_stop + b * 3600.0, t_stop + a * 3600.0))
    else:
        spans = [('whole run', 0.0, t[-1])]
        t0 = t_rel = t_stop = None
    log('     %-34s %9s %9s %11s %12s %9s %9s' % ('largest in each part of the run:', 'gap far', 'gap near', 'casing off', 'line station', 'LIMs', 'slide'))
    log('     %-34s %9s %9s %11s %12s %9s %9s' % ('', 'mm', 'mm', 'plan, mm', 'pull, MN', 'N/m', 'm'))
    for nm, a, b in spans:
        m = _span(r, a, b)
        if not m.any():
            continue
        log('     %-34s %9.2f %9.2f %11.1f %12.3f %9.3f %9.2f' % (nm, 1e3 * r['gap_far'][m].max(), 1e3 * r['gap_near'][m].max(), 1e3 * r['dep_far'][m].max(),
                                                                r['fl'][m].max() / 1e6, r['lim'][m].max(), r['slide'][m].max()))
    c, pm = r['modes'], r['plan_modes']
    if ls:
        log('     where the casing stands (m; the plan in brackets):   mean radius | off-center | oval | 3 | 6 | 12 waves')
        marks = [('standing, before the launch', t0 - 20.0)]
        la = LAUNCHES[r['par']['launches'][0].get('kind', 'heavy')](**{k: v for k, v in r['par']['launches'][0].items() if k not in ('kind', 'know', 'late')})
        for v in (5e3, 10e3, 20e3, 30e3):
            if hasattr(la, 'v1') and v <= la.v_end + 1 and v >= la.v1:
                marks.append(('sled at %g km/s' % (v / 1e3), la.t0 + la.t1 + la.m * (v * v - la.v1**2) / (2 * la.power) - (25.0 if v >= la.v_end - 1 else 0.0)))
        marks += [('20 s after release', t_rel + 20.0), ('sled stopped', t_stop + 20.0)]
        for a in (1.0, 3.0, 6.0, 12.0, 24.0):
            if t[-1] >= t_stop + a * 3600.0 - 1.0:
                marks.append(('%g h after the sled stops' % a, t_stop + a * 3600.0))
        for nm, tm in marks:
            i = min(int(np.searchsorted(t, tm)), t.size - 1)
            log('        %-28s %+8.3f (%+8.3f) | %7.3f (%7.3f) | %6.3f (%6.3f) | %6.3f (%6.3f) | %6.3f (%6.3f) | %6.4f (%6.4f)'
                % (nm, c[i, 0], pm[i, 0], c[i, 1], pm[i, 1], c[i, 2], pm[i, 2], c[i, 3], pm[i, 3], c[i, 6], pm[i, 6], c[i, 12], pm[i, 12]))
        m = _span(r, t0, t_stop)
        log('     mean radius through the launch and the braking: %+.2f to %+.2f m; cable tension %+.1f to %+.1f MN; cable speed %+.4f to %+.4f m/s'
            % (c[m, 0].min(), c[m, 0].max(), (r['ten'][m].min() - r['tension0']) / 1e6, (r['ten'][m].max() - r['tension0']) / 1e6,
               r['cable_speed'][m].min() - r['cable_speed'][0], r['cable_speed'][m].max() - r['cable_speed'][0]))
    if r['fzone'].max() > 0:
        log('     the zone: largest pull on one casing mass %.2f MN (%.1f N for each meter of ring)' % (r['fzone'].max() / 1e6, r['fzone'].max() / (CIRC / r['final']['u'].size)))
    if r.get('fsc_peak'):
        log('     force spreader cable: largest travel against the casing %.3f m, largest change of the hangers\' pull at a station %.3f MN' % (r['fsc_peak']['travel'], r['fsc_peak']['hanger'] / 1e6))
    log('     energy left over after the work of the bearing, the lines, the LIMs and the sleds: %.2e J of %.2e J; angular momentum change %.1e of the whole%s'
        % (r['e_resid'][-1], abs(r['e0']), r['l_change'] / abs(r['l0']), '' if r['t_15mm'] is None else '; gap error away from the sled first over 15 mm at %.2f h' % (r['t_15mm'] / 3600.0)))
    if profile and r['snaps']:
        for ts_ in sorted(r['snaps']):
            s = r['snaps'][ts_]
            if not s['sled']:
                continue
            nk = s['u'].size
            f, th, v = s['sled'][0]
            x = (th / (2 * np.pi) * nk - 0.5) % nk
            j0 = int(round(x))
            dl = CIRC / nk / 1e3
            offs = (-240, -120, -60, -30, -16, -8, -4, -2, -1, 0, 1, 2, 4, 8, 16, 30, 60, 120, 240)
            log('     the casing around the sled at t = %.0f s (sled at %.1f km/s, push %+.0f MN); km ahead of the sled (behind: negative), casing m, plan m, gap error mm:' % (s['t'], v / 1e3, f / 1e6))
            log('        km   ' + ' '.join('%8.0f' % (d * dl) for d in offs))
            log('        m    ' + ' '.join('%8.3f' % s['u'][(j0 + d) % nk] for d in offs))
            log('        plan ' + ' '.join('%8.3f' % s['plan'][(j0 + d) % nk] for d in offs))
            log('        gap  ' + ' '.join('%8.2f' % (1e3 * s['gap'][(j0 + d) % nk]) for d in offs))


def launch_snaps(kind='heavy', t0=T0, **kw):
    la = LAUNCHES[kind](t0=t0, **kw)
    out = [t0 - 60.0]
    for v in (10e3, 20e3):
        if v < la.v_end:
            out.append(t0 + la.t1 + la.m * (v * v - la.v1**2) / (2 * la.power))
    out += [t0 + la.t_rel - 30.0, t0 + la.t_rel + 30.0, t0 + la.t_stop + 3600.0]
    return tuple(out)


def part_a(quick=False):
    """Part A: the heavy launch of Chapter 10 on the ring with nothing added."""
    log = Log('partA_launch_on_the_ring.txt')
    after = 1800.0 if quick else 3 * 3600.0
    hv = dict(kind='heavy', ang0=0.0, t0=T0)
    base = dict(launches=[hv], t_after=after, snaps=launch_snaps())
    if quick:
        base['t_end'] = T0 + 2400.0
    cases = [
        ('1. references of round 33 as they are (the standing shape of the sled where it stood; tracks commanded at the sled)',
         held34(ref='standing', lines=dict(round33=True), **base)),
        ('2. references carry the planned movement of the launch', held34(**dict(base, t_after=after if quick else 24 * 3600.0))),
        ('2, with the lines 40.8 s late (spools on the ground)', held34(lines=dict(delay=40.8), **base)),
    ]
    if not quick:
        cases += [
            ('2, the sled and spacecraft 1% heavier than the plan was told', held34(**dict(base, launches=[dict(hv, know=1.0 / 1.01)]))),
            ('2, 5% heavier than the plan was told', held34(**dict(base, launches=[dict(hv, know=1.0 / 1.05)]))),
            ('2, the launch 1 s later than planned', held34(**dict(base, launches=[dict(hv, late=1.0)]))),
        ]
    log('Part A (SIM): the heavy launch of Chapter 10 (10,250 t, 83.3 MN to 5 km/s, then 416 GW to 30 km/s over the casing in 190 min and 5 laps,')
    log('the spacecraft let go, the 5,250 t sled braked at 416 GW in 97 min) as a push that moves around the ring of round 33 (720 masses, step 0.08 s).')
    log('The loaded sled\'s weight comes onto its place 3.5 to 3 h before the launch. Gap far: more than 10 casing masses (620 km) away from the sled; gap near: within that.')
    log('The sled\'s push and each line station\'s pull are spread along the ring as bell curves of 185 km standard width (the model\'s masses are 62 km apart and cannot carry a shorter push).')
    run_cases(log, cases, 'partA_results.pkl')
    log.close()


# =====================================================================================
# Part B, item 1: the impulse of a launch against the weight of the factories (FORMULA)
# =====================================================================================
def part_b1():
    log = Log('partB1_impulse_and_weight.txt')
    S = static_response(720)
    s0 = S[0].real
    ea1 = EA_CABLE + T_BOOK
    w_craft = M_CRAFT * G_NET
    log('Part B, item 1 (FORMULA, derivations S1 and S4): the push of a launch on the ring along the radius, against the weight of standing spacecraft.')
    log('')
    log('One standing spacecraft (5,000 t): %.1f MN inward, %.3e N s in a day. Mean radius %+.3f m, cable tension %+.2f MN (stress %+.3f MPa).'
        % (w_craft / 1e6, w_craft * 86400.0, -s0 * w_craft / CIRC, -ea1 * s0 * w_craft / CIRC / R_RING / 1e6, -ea1 * s0 * w_craft / CIRC / R_RING / 54.64 / 1e6))
    log('(The ring\'s answer to an even push of 1 N/m: %.4f m, and the cable\'s tension changes by EA (1 + strain) / R = %.3f MN for each meter of radius.)' % (s0, ea1 / R_RING / 1e6))
    log('')
    log('%-9s %9s %9s %11s %11s %12s %12s %12s %12s %10s %10s' % ('launch', 'release', 'sled', 'push at', 'after', 'impulse of', 'impulse of', 'launch and', 'days of one', 'radius at', 'tension at'))
    log('%-9s %9s %9s %11s %11s %12s %12s %12s %12s %10s %10s' % ('', 'min', 'stops, min', 'release MN', 'release MN', 'launch N s', 'braking N s', 'braking N s', 'spacecraft', 'release m', 'release MN'))
    rows = {}
    for name in ('heavy', 'crewed', 'mars', 'light'):
        la = LAUNCHES[name]()
        fr = la.force(la.t_rel - 1e-6)[0][0]
        fa = la.force(la.t_rel + 1e-6)[0][0]
        i1 = la.impulse(0.0, la.t_rel)
        i2 = la.impulse(la.t_rel + 1e-6, la.t_stop)
        rows[name] = (la, fr, i1, i2)
        log('%-9s %9.1f %9.1f %+11.1f %+11.1f %+12.3e %+12.3e %+12.3e %12.2f %+10.2f %+10.1f'
            % (name, la.t_rel / 60, la.t_stop / 60, fr / 1e6, fa / 1e6, i1, i2, i1 + i2, (i1 + i2) / (w_craft * 86400.0), s0 * fr / CIRC, ea1 * s0 * fr / CIRC / R_RING / 1e6))
    la, fr, i1, i2 = rows['heavy']
    log('')
    log('The hand figures. "One heavy launch gives the ring 7.0e12 N s outward": %.2e N s for the launch itself. Round 33 took 416 GW from the start;' % i1)
    log('   the motor\'s 83.3 MN holds the sled to 0.83 g until 5 km/s, which changes the time spent at each speed a little. The braking of the empty sled')
    log('   (5,250 t at 30 km/s still pulls outward with %.0f MN, and takes %.0f min to stop) adds %.2e N s. Together %.2e N s outward.'
        % (la.force(la.t_rel + 1e-6)[0][0] / 1e6, (la.t_stop - la.t_rel) / 60, i2, i1 + i2))
    log('   "One standing spacecraft gives 3.4e12 N s inward in a day": %.2e. So a heavy launch with its braking is %.1f days of one spacecraft\'s weight, with the other sign.' % (w_craft * 86400.0, (i1 + i2) / (w_craft * 86400.0)))
    log('   "The pull at the end of the heavy launch is about 1.27 GN": %.3f GN. "The full rating of about 580 lines of 15 mm": %.0f lines at %.2f MN each.' % (fr / 1e9, fr / RATING_15MM, RATING_15MM / 1e6))
    log('')
    log('What mix of launches offsets six spacecraft. Six spacecraft press with %.1f MN all the time, %.2e N s in a day.' % (6 * w_craft / 1e6, 6 * w_craft * 86400.0))
    for name in ('heavy', 'crewed', 'mars', 'light'):
        tot = rows[name][2] + rows[name][3]
        if tot > 0:
            log('   %-7s launches with their braking: %.1f a day would give the same impulse outward (each %.2e N s).' % (name, 6 * w_craft * 86400.0 / tot, tot))
        else:
            log('   %-7s launches: none. This launch spends most of its time below the orbital velocity and presses inward on balance (%.2e N s).' % (name, tot))
    wb = math.sqrt(1.0 / (s0 * (M_CABLE + M_CASING)))
    log('Does it matter? Not for the ring. The mean radius follows the push of the moment: the ring\'s breathing period is %.0f min (S4), so a push that lasts hours is' % (2 * math.pi / wb / 60))
    log('   carried while it lasts and leaves nothing behind. Six spacecraft hold the ring %.1f m small all day. A heavy launch makes it up to %.1f m large for a few hours.'
        % (6 * s0 * w_craft / CIRC, s0 * fr / CIRC))
    log('   At the moment of release the outward pull of the launch is %.0f times the weight of one spacecraft. The two cancel in the mean radius only at the moment when' % (fr / w_craft))
    log('   the sled\'s pull equals the weight of the spacecraft that stand: for six spacecraft that is at %.1f km/s over the casing.'
        % ((math.sqrt((6 * w_craft / la.m + G_RING) * R_RING) - V_CASING) / 1e3))
    log('   The cable\'s tension moves by %.0f MN at the most, %.3f%% of 683 GN. And the shapes do not cancel at all: a factory\'s shape stands still on the casing, the sled\'s travels with the sled.'
        % (ea1 * s0 * fr / CIRC / R_RING / 1e6, 100 * ea1 * s0 * fr / CIRC / R_RING / T_BOOK))
    log.close()


# =====================================================================================
# Part C: what a line can do (FORMULA, and a line of masses and springs as the check)
# =====================================================================================
class LineChain:
    """A vertical line as a chain of masses and springs (Newton's law for each mass), 700 km,
    even cross-section, under a standing tension that is left out (only changes are
    followed; gravity and the taper are not in it). Coordinate: up. The top end is on a
    reel that takes line in at a given speed (top='reel'), or hangs a mass that is pulled
    up with a given force (top='mass': the force spreader cable). The bottom end is fixed
    to the ground, or pays out against a brake of the line's own wave resistance
    (bottom='absorb'), or is on a reel on the ground with a given speed (bottom='reel')."""

    def __init__(self, area=A_15MM, length=L_LINE, n=1400, top='reel', bottom='fixed', m_top=0.0):
        self.n, self.dz = n, length / n
        self.area = area
        self.m = RHO_CNT * area * self.dz
        self.k = E_CNT * area / self.dz
        self.z_wave = area * math.sqrt(E_CNT * RHO_CNT)
        self.s = np.zeros(n + 1)          # displacement of each joint, up (0 = ground end, n = top end)
        self.v = np.zeros(n + 1)
        self.top, self.bottom, self.m_top = top, bottom, m_top
        self.t = 0.0

    def run(self, t_end, dt, top_fn, bottom_fn=None, rec=0.1):
        """top_fn(t): reel speed at the top (m/s, line taken in = the top end moves up), or the
        force on the mass at the top (N, up). bottom_fn(t): reel speed at the ground (m/s,
        line taken in = the ground end moves down)."""
        n, m, k = self.n, self.m, self.k
        out = dict(t=[], f_top=[], f_bot=[], s_top=[], s_bot=[], v_top=[], v_bot=[])
        mass = np.full(n + 1, m)
        mass[0] = mass[n] = 0.5 * m
        if self.top == 'mass':
            mass[n] += self.m_top
        nrec = max(1, int(round(rec / dt)))
        nst = int(round((t_end - self.t) / dt))
        for i in range(nst):
            ten = k * np.diff(self.s)                      # tension change in each piece (n pieces)
            f = np.zeros(n + 1)
            f[:-1] += ten
            f[1:] -= ten
            if self.top == 'mass':
                f[n] += top_fn(self.t)
            if self.bottom == 'absorb':
                f[0] -= self.z_wave * self.v[0]
            a = f / mass
            self.v += dt * a
            if self.top == 'reel':
                self.v[n] = top_fn(self.t + dt)
            if self.bottom == 'fixed':
                self.v[0] = 0.0
            elif self.bottom == 'reel':
                self.v[0] = -bottom_fn(self.t + dt)
            elif self.bottom == 'reel_then_absorb':
                u = bottom_fn(self.t + dt)
                if u is not None:
                    self.v[0] = -u
                else:
                    self.v[0] += -dt * self.z_wave * self.v[0] / mass[0] * 0.0   # (the brake is in f[0] below)
            self.s += dt * self.v
            self.t += dt
            if (i + 1) % nrec == 0:
                ten = k * np.diff(self.s)
                out['t'].append(self.t)
                out['f_top'].append(ten[-1])
                out['f_bot'].append(ten[0])
                out['s_top'].append(self.s[n])
                out['s_bot'].append(self.s[0])
                out['v_top'].append(self.v[n])
                out['v_bot'].append(self.v[0])
        return {k_: np.array(v_) for k_, v_ in out.items()}


def _pulse(t, t0, dur, rise=1.0):
    """A speed that is 1 from t0 to t0 + dur, with smooth ends of `rise` seconds."""
    def up(x):
        x = min(1.0, max(0.0, x))
        return x * x * (3 - 2 * x)
    return up((t - t0) / rise + 0.5) - up((t - t0 - dur) / rise + 0.5)


def line_sizes(force, v, zone, swing, length=L_LINE):
    """Lines that pull the casing down with `force` N in all, spread over a zone of length
    `zone` m that travels at v m/s, with a swing of stress `swing` Pa in the line (even
    line, its own weight not counted). Returns a dict."""
    per_m = force / zone
    area_m = per_m / swing                                 # m2 of line for each meter of ring
    kg_m = RHO_CNT * area_m * length
    u = swing / math.sqrt(E_CNT * RHO_CNT)                 # reel speed at the top for the whole swing at once
    dur = zone / v
    return dict(per_m=per_m, area_m=area_m, kg_m=kg_m, lines15=force / (swing * A_15MM), dur=dur, u_top=u, len_top=u * dur, p_top=force * u,
                u_ground=0.5 * u, len_ground=0.5 * u * dur, p_ground=0.25 * force * u, slow_len=swing / E_CNT * length,
                mass_ring=kg_m * CIRC)


def part_c1():
    """Part C, items 1, 2 and 6: what a line can do, and the sizes (FORMULA), with a line of
    masses and springs as the check of the wave figures (SIM)."""
    log = Log('partC1_what_a_line_can_do.txt')
    zr = math.sqrt(E_CNT * RHO_CNT)
    log('Part C, items 1, 2 and 6 (FORMULA, derivations S5 to S7; SIM of one line as a chain of 1,400 masses and springs).')
    log('')
    log('Item 1. What a line can do. Spun CNT yarn of the book: E = 500 GPa, 1,700 kg/m3, working stress 12.5 GPa (Chapter 11).')
    log('   A wave of stretch runs along a line at sqrt(E / rho) = %.0f m/s: %.1f s for 700 km, %.1f s there and back.' % (C_LINE, L_LINE / C_LINE, 2 * L_LINE / C_LINE))
    log('   At once: a reel at the top that takes line in at u raises the stress at the top by sqrt(E rho) u = %.3e Pa for each m/s.' % zr)
    log('      1 GPa takes %.1f m/s, the whole 12.5 GPa takes %.0f m/s. For a 15 mm line (%.3e m2) that is %.0f N for each m/s, %.2f MN at 429 m/s.'
        % (1e9 / zr, 12.5e9 / zr, A_15MM, Z_15MM, RATING_15MM / 1e6))
    log('      For lines of any size: the wave resistance of the lines on a meter of ring is %.4f N s/m for each kg of line (c / L, an even line).' % (C_LINE / L_LINE))
    log('   Slowly: the line is a spring of E A / L, %.0f N/m for a 15 mm line. At 12.5 GPa it is stretched by %.1f km, so a change of pull by a share of the rating takes that share of %.1f km of reeling.'
        % (E_CNT * A_15MM / L_LINE, SIGMA_LINE / E_CNT * L_LINE / 1e3, SIGMA_LINE / E_CNT * L_LINE / 1e3))
    log('   A hanger of the force spreader cable (the book: hangers about every 50 m, Section 11.2; their length is not fixed, Section 11.6 uses 500 m as an example):')
    log('      %-10s %14s %14s %16s %22s' % ('length', 'spring, 15 mm', 'wave, one way', 'stretch at rating', 'reel for 1 GPa of pull'))
    for hl in (100.0, 300.0, 500.0, 1000.0):
        log('      %-10s %11.2e N/m %11.1f ms %14.1f m %19.2f m' % ('%.0f m' % hl, E_CNT * A_15MM / hl, 1e3 * hl / C_LINE, SIGMA_LINE / E_CNT * hl, 1e9 / E_CNT * hl))
    log('      A hanger is short, so for any pull that lasts longer than a tenth of a second it is a plain spring: its actuator moves centimeters to meters, and the wave plays no part.')
    log('   The force spreader cable: about 4 kg/m, 54 mm, 28 MN of tension, below the casing on the hangers (Section 11.4).')
    log('      A hanger pulls the casing down and the force spreader cable up with the same force. With 4 kg on a meter, a pull of 1 kN/m would lift it at 250 m/s2 if nothing held it.')
    log('      What holds it is the anchor lines below. They answer a moving top with their wave resistance, so the force spreader cable goes up at')
    log('      (pull for each meter) / (wave resistance of the lines on that meter) = (swing of stress in the lines) / sqrt(E rho): the same speed as a reel at the top of the lines.')
    log('      The force spreader cable is the reel. It reaches that speed within (its mass) / (the wave resistance), a fraction of a second, and then moves that fast as long as the pull lasts.')
    log('')
    # ---------------------------------------------------------------- the check with a chain
    log('SIM, one 15 mm line as a chain of 1,400 masses and springs (500 m each, step 0.01 s), no weight, no taper. The pull asked for is 1 GPa in the line = %.3f MN, for 10 s.' % (1e9 * A_15MM / 1e6))
    u1 = 1e9 / zr
    f1 = 1e9 * A_15MM

    def show(name, r, extra=''):
        t = r['t']
        dt = t[1] - t[0]
        imp_top = np.cumsum(r['f_top']) * dt
        imp_bot = np.cumsum(r['f_bot']) * dt
        def at(x):
            return int(np.searchsorted(t, x))
        log('   %s' % name)
        log('      pull at the top (MN) at 5 s: %.3f, 20 s: %.3f, 45 s: %.3f, 86 s: %.3f, 127 s: %.3f, 168 s: %.3f; largest %.3f'
            % tuple([r['f_top'][at(x)] / 1e6 for x in (5.0, 20.0, 45.0, 86.0, 127.0, 168.0)] + [np.abs(r['f_top']).max() / 1e6]))
        log('      pull at the ground (MN) at 5 s: %.3f, 45 s: %.3f, 86 s: %.3f, 127 s: %.3f; largest %.3f'
            % tuple([r['f_bot'][at(x)] / 1e6 for x in (5.0, 45.0, 86.0, 127.0)] + [np.abs(r['f_bot']).max() / 1e6]))
        log('      impulse (MN s) given at the top by 15 s: %.2f, by 60 s: %.2f, by 200 s: %.2f; taken by the ground by 15 s: %.2f, by 60 s: %.2f, by 100 s: %.2f, by 200 s: %.2f'
            % (imp_top[at(15.0)] / 1e6, imp_top[at(60.0)] / 1e6, imp_top[-1] / 1e6, imp_bot[at(15.0)] / 1e6, imp_bot[at(60.0)] / 1e6, imp_bot[at(100.0)] / 1e6, imp_bot[-1] / 1e6))
        log('      line taken in at the top %.1f m (fastest %.1f m/s); the ground end moved %.1f m (fastest %.1f m/s)%s'
            % (r['s_top'][-1], np.abs(r['v_top']).max(), r['s_bot'][-1], np.abs(r['v_bot']).max(), extra))
    cases = []
    ln = LineChain(top='reel', bottom='fixed')
    r = ln.run(200.0, 0.01, lambda t: u1 * _pulse(t, 2.0, 10.0))
    show('a. A reel at the top takes line in at %.1f m/s for 10 s; the ground end is fixed.' % u1, r)
    cases.append(('a', r))
    ln = LineChain(top='reel', bottom='absorb')
    r = ln.run(200.0, 0.01, lambda t: u1 * _pulse(t, 2.0, 10.0))
    show('b. The same reel at the top; the ground end pays out against a brake equal to the line\'s wave resistance (statement 12).', r)
    cases.append(('b', r))
    ln = LineChain(top='reel', bottom='reel')
    r = ln.run(200.0, 0.01, lambda t: 0.0, lambda t: 0.5 * u1 * (_pulse(t, 2.0, 10.0) - _pulse(t, 2.0 + 2 * L_LINE / C_LINE, 10.0)))
    show('c. No reel at the top. A reel on the ground takes line in at %.1f m/s for 10 s, 40.8 s ahead of the time the pull is wanted, and pays the same line out again 81.6 s later, when the wave comes back.' % (0.5 * u1), r)
    cases.append(('c', r))
    ln = LineChain(top='reel', bottom='absorb')
    r = ln.run(200.0, 0.01, lambda t: 0.05 * u1)
    show('d. The reel at the top runs on at %.2f m/s (a steady pull of 0.05 GPa is wanted); the ground end is the brake of case b.' % (0.05 * u1), r,
         '. The pull holds only while both ends keep running: the brake cannot hold a steady pull without giving line for ever.')
    cases.append(('d', r))
    mf = 4.0 * 1000.0
    ln = LineChain(top='mass', bottom='absorb', m_top=mf)
    r = ln.run(200.0, 0.01, lambda t: f1 * _pulse(t, 2.0, 10.0))
    show('e. A piece of the force spreader cable (4 kg/m x 1 km = %.0f kg) on top of the line, pulled up by its hangers with %.3f MN for 10 s; brake at the ground.' % (mf, f1 / 1e6), r,
         '. The piece rises %.0f m in all (FORMULA: u x 10 s = %.0f m).' % (r['s_top'].max(), u1 * 10.0))
    cases.append(('e', r))
    save('partC1_chain.pkl', cases)
    log('   What the chain shows: the pull is at the top at once (a, b); with the ground fixed the wave comes back every 81.6 s and the line rings (a); a brake at the ground takes')
    log('   the whole impulse 40.8 s after it was given, and the line ends where it was, shifted up by what the top took in (b). A reel on the ground that is run ahead of time')
    log('   does the same job with half the speed and no hardware at the top (c): the wave doubles where it turns back at the casing.')
    log('')
    # ---------------------------------------------------------------- the sizes
    hv = heavy()
    f_end = float(hv.force(hv.t_rel - 1e-6)[0][0])
    v_end = hv.v_end
    D = M_CABLE * (v_end + V_REL) ** 2 + M_CASING * v_end**2 - T_BOOK
    log('Item 2. The size of lines that meet the sled\'s whole outward pull at the end of the heavy launch (%.3f GN at 30 km/s), even lines, their own weight not counted (the hand figures\' way).' % (f_end / 1e9))
    log('   %-22s %9s %8s | %-30s | %-30s | %-30s' % ('', 'pull', 'lasts', 'swing 12.5 GPa', 'swing 2 GPa', 'swing 1 GPa'))
    log('   %-22s %9s %8s | %9s %9s %9s  | %9s %9s %9s  | %9s %9s %9s' % ('where the lines pull', 'N/m', 's', 'kg/m', 'reel m', 'GW', 'kg/m', 'reel m', 'GW', 'kg/m', 'reel m', 'GW'))
    zones = [('under the 10 km sled', 10e3), ('zone of 100 km', 100e3), ('zone of 400 km', 400e3), ('zone of 1,000 km', 1000e3), ('zone of 2,450 km', 2450e3)]
    table = {}
    for nm, z in zones:
        row = '   %-22s %9.0f %8.2f |' % (nm, f_end / z, z / v_end)
        for sw in (12.5e9, 2e9, 1e9):
            s = line_sizes(f_end, v_end, z, sw)
            table[(z, sw)] = s
            row += ' %9.0f %9.0f %9.0f  |' % (s['kg_m'], s['len_top'], s['p_top'] / 1e9)
        log(row)
    log('   (kg/m: line for each meter of ring, all around the ring, since the sled passes every place. reel m: line taken in at the top while the zone passes, at %.0f, %.0f and %.0f m/s. GW: the' % (12.5e9 / zr, 2e9 / zr, 1e9 / zr))
    log('    reels\' power at the top, pull x speed. With reels on the ground run ahead of time: half the speed, half the length in and the same length out again, a quarter of the power.)')
    log('   The line\'s own weight. An even line from the ring to the ground carries 10.5 GPa of its own weight at the top (Equation 11.1), so it has 2 GPa left for a swing. A line tapered')
    log('   for less standing stress has more left, but its thin lower end sees the wave larger. Either way the real line is about twice the "12.5 GPa" column, and the book\'s own trolley')
    log('   line is %.3f kg for each newton it holds at the ground (148 t for 0.98 MN) against the %.4f kg/N of that column.' % (148e3 / 0.98e6, RHO_CNT * L_LINE / 12.5e9))
    s_ring = f_end / CIRC
    log('   Around the whole ring the pull is %.1f N/m and changes over hours, so the lines act as springs: %.1f kg/m at a swing of 12.5 GPa (%.0f lines of 15 mm), %.1f km of reeling over the launch,'
        % (s_ring, RHO_CNT * L_LINE * s_ring / 12.5e9, f_end / RATING_15MM, SIGMA_LINE / E_CNT * L_LINE / 1e3))
    log('   %.2f m/s and %.2f GW at the end. With a swing of 2 GPa: %.1f kg/m, %.1f km of reeling, %.2f m/s, %.2f GW.'
        % (17.5e3 / hv.t_rel, f_end * 17.5e3 / hv.t_rel / 1e9, RHO_CNT * L_LINE * s_ring / 2e9, 2.8, 2.8e3 / hv.t_rel, f_end * 2.8e3 / hv.t_rel / 1e9))
    log('   While the zone passes, the cable and casing dip by F Z / (8 (m_c U^2 + m_k V^2 - T)) (S1), U = 38,847 m/s: %.3f m for 100 km, %.3f m for 400 km, %.3f m for 1,000 km.'
        % tuple(f_end * z / (8 * D) for z in (100e3, 400e3, 1000e3)))
    log('   With no zone the ring keeps the corner of %.2f microradians at the sled and the shape that goes with it (Part A).' % (1e6 * f_end / D))
    log('')
    # ---------------------------------------------------------------- statement 8
    log('Item 6. Statement 8: hangers that pull ahead of the sled, the impulse followed to the ground.')
    for la_name in ('heavy', 'crewed', 'mars'):
        la = LAUNCHES[la_name]()
        fe = float(la.force(la.t_rel - 1e-6)[0][0])
        imp = fe / la.v_end
        log('   %s launch at its end: pull %.0f MN at %.1f km/s over the casing. Every meter of track gets the impulse F / V = %.0f N s (S1).' % (la_name, fe / 1e6, la.v_end / 1e3, imp))
        log('      Through the hangers into the force spreader cable, which is thrown upward. What then:')
        log('      (a) Sized by line cross-section. The lines\' wave resistance stops the force spreader cable after it has risen by (impulse) / (wave resistance for each meter),')
        log('          whatever the timing: %s' % ', '.join('%.0f kg/m of lines for %g m' % (imp / (C_LINE / L_LINE * tr), tr) for tr in (10.0, 100.0, 1000.0)))
        log('          The stress swing in the lines is sqrt(E rho) x (rise) / (time the pull lasts): for a rise of 1,000 m, %.2f GPa if the pull lasts %.0f s (a zone of 1,000 km at this speed).' % (zr * 1000.0 / (1e6 / la.v_end) / 1e9, 1e6 / la.v_end))
        log('          With a brake at the ground the ground has the whole impulse 40.8 s after each hanger pulled.')
        log('      (b) Sized by mass in the force spreader cable, with no line to the ground: a mass thrown up comes down again under its weight, 7.92 m/s2.')
        log('          %s' % ', '.join('%.0f kg/m rises %g m and is back after %.0f s' % (imp / math.sqrt(2 * G_NET * tr), tr, 2 * math.sqrt(2 * tr / G_NET)) for tr in (10.0, 100.0, 1000.0)))
        log('          When it comes down the hangers catch it, and the casing gets the impulse after all. A mass alone moves the kick later by those seconds and spreads it; it sends nothing to the ground.')
        log('      (c) Sized by time: the pull spread over more than 81.6 s (a zone longer than %.0f km at this speed), so that the lines act as springs.' % (81.6 * la.v_end / 1e3))
        log('          Then the pull for each meter is F / Z and the lines stretch by (their swing) / E x 700 km. For the whole ring: %.1f N/m, %.1f kg/m of line at a swing of 12.5 GPa, %.1f km of reeling.'
            % (fe / CIRC, RHO_CNT * L_LINE * fe / CIRC / 12.5e9, 17.5))
        log('      Lines for this launch\'s whole pull at 12.5 GPa, counted as 15 mm lines: %.0f.' % (fe / RATING_15MM))
    log('')
    log('Statements 11 and 12, in numbers, for the heavy launch at its end and a zone of 1,000 km (the pull lasts 33 s at any one place):')
    for sw in (12.5e9, 2e9, 1e9):
        s = table[(1000e3, sw)]
        log('   swing %.1f GPa: %.0f kg/m of line (%.1f Mt around the ring); reel at the top %.0f m/s and %.1f km, %.0f GW; or reel at the ground %.0f m/s, %.1f km in and out, %.0f GW;'
            % (sw / 1e9, s['kg_m'], s['mass_ring'] / 1e9, s['u_top'], s['len_top'] / 1e3, s['p_top'] / 1e9, s['u_ground'], s['len_ground'] / 1e3, s['p_ground'] / 1e9))
    log('   In every case the ground has the impulse of each pull 40.8 s after it was made, if the ground end takes the wave up (case b of the chain). After the zone has passed, every line is')
    log('   shifted up by the length its top took in, and has to be run back before the sled comes round again (%.0f s later at the end of the launch). Run back slowly, that takes back' % (CIRC / v_end))
    log('   as much impulse as it gave (the pull at the top is the wave resistance times the reel\'s speed, whichever way it runs). Run back from the ground, with the top giving way, it pulls')
    log('   the casing down a second time. So the reels are either run one way and reset between launches, or the lines are worked from the ground.')
    log('   A preload (statement 11): a line that is held at a standing pull can be eased as well as tightened, so it can act both ways about that pull. It does not make the line stiffer and')
    log('   does not change its wave resistance: the same reeling for the same change of pull. And a standing pull on the casing is weight for the cable to carry: %.1f N/m around the ring'
        % s_ring)
    log('   is %.3f%% of the casing\'s weight and costs the ring %.0f m of radius or %.2f m/s of cable speed. A standing pull the size of a travelling zone (1.3 to 13 kN/m) all around the ring would be'
        % (100 * s_ring / (M_CASING * G_NET), static_response(720)[0].real * s_ring, s_ring * R_RING / (2 * M_CABLE * V_CABLE)))
    log('   1.3% to 13% more casing weight, and the cable would have to be that much heavier.')
    log.close()


# =====================================================================================
# Part D, item 1: the LIMs slow the cable while the sled pulls (FORMULA)
# =====================================================================================
def part_d1():
    log = Log('partD1_lims_slow_the_cable.txt')
    la = heavy()
    s0 = static_response(720)[0].real
    k = R_RING / (2 * M_CABLE * V_CABLE * CIRC)
    f_end = float(la.force(la.t_rel - 1e-6)[0][0])
    f_aft = float(la.force(la.t_rel + 1e-6)[0][0])
    log('Part D, item 1 (FORMULA, derivations S8): the LIMs slow the cable while the sled pulls outward.')
    log('')
    log('A cable that runs slower by dv presses outward less by 2 m_c v_c dv / R for each meter. To take off what the sled adds, averaged around the ring (F / C):')
    log('   dv = F R / (2 m_c v_c C) = %.4e m/s for each newton of the sled\'s pull: %.4f m/s for the %.3f GN at the end of the heavy launch, %.4f m/s for the %.0f MN of the empty sled after release.'
        % (k, k * f_end, f_end / 1e9, k * f_aft, f_aft / 1e6))
    log('   "The LIMs at 71 MN change the cable\'s speed by 0.18 m/s in 190 minutes": %.3f m/s (71 MN on %.3e kg of cable for %.0f s). "43 N/m": %.1f N/m. "The end of the launch, spread around the ring, is 29 N/m": %.1f N/m.'
        % (71e6 * la.t_rel / (M_CABLE * CIRC), M_CABLE * CIRC, la.t_rel, 2 * M_CABLE * V_CABLE * 71e6 * la.t_rel / (M_CABLE * CIRC) / R_RING, f_end / CIRC))
    log('   The thrust it takes is (m_c C) x d(dv)/dt = (R / 2 v_c) x dF/dt = %.1f s x dF/dt. At 416 GW the sled\'s pull rises at about 2 P / R = %.1f kN/s whatever its mass,' % (R_RING / (2 * V_CABLE), 2 * POWER / R_RING / 1e3))
    log('   so the thrust is close to P / v_c = %.1f MN all through the launch, of the LIMs\' 71 MN.' % (POWER / V_CABLE / 1e6))
    log('')
    for share in (1.0, 0.75, 0.5):
        tt, dv, thrust, target = lim_program(la, share=share)
        i = int(np.searchsorted(tt, la.t_rel))
        ib = int(np.searchsorted(tt, la.t_stop))
        mis = (dv - (-np.maximum(la.force(tt)[0], 0.0) * k)) * 2 * M_CABLE * V_CABLE / R_RING        # N/m of outward pressure the cable is short (-) or over (+)
        # the mean radius by the plan, with the brake of the lines on it
        per_m = thrust / CIRC
        pl = plan_single(la, nmax=0, lim_prog=lambda x: float(np.interp(x, tt, per_m, left=0.0, right=0.0)), post=6 * 3600.0, keep=('X',))
        x0 = pl['X'][:, 0].real
        tp = pl['t']
        m1 = (tp >= 0) & (tp <= la.t_rel)
        m2 = (tp > la.t_rel) & (tp <= la.t_stop)
        m3 = tp > la.t_stop
        log('The LIMs take off %.0f%% of the sled\'s mean pull until release, and after release follow the empty sled\'s pull as fast as 71 MN allows:' % (100 * share))
        log('   thrust on the cable during the launch: %.1f to %.1f MN; cable %.4f m/s slow at release, where the empty sled asks for %.4f m/s;'
            % (thrust[(tt > 700) & (tt < la.t_rel - 5)].min() / 1e6, thrust[:i].max() / 1e6, -dv[i - 1], -target[i + 1]))
        back = (tt[np.nonzero(np.abs(dv) > 1e-3)[0][-1]] - la.t_stop) / 60.0
        log('   after release the LIMs push the other way with 71 MN for %.0f min, and the cable is back at its speed %.0f min %s the sled has stopped.'
            % (np.sum(thrust[i:] < -70.9e6) / 60.0, abs(back), 'after' if back > 0 else 'before'))
        log('   mean radius by the plan (S2, with the lines\' brake of 30 N s/m2 on it): %+.1f to %+.1f m during the launch, %+.1f to %+.1f m during the braking, %+.1f to %+.1f m after the sled has stopped.'
            % (x0[m1].min(), x0[m1].max(), x0[m2].min(), x0[m2].max(), x0[m3].min(), x0[m3].max()))
        log('   cable tension: 2 m_c v_c dv = %+.0f MN at release (%.3f%% of 683 GN, %+.2f MPa); the casing\'s reaction on the reaction lines: up to %.0f MN along the ring, %.1f kN on each of the 1,779 that lean that way (built for 245 kN).'
            % (2 * M_CABLE * V_CABLE * dv[i - 1] / 1e6, 100 * abs(2 * M_CABLE * V_CABLE * dv[i - 1]) / T_BOOK, 2 * M_CABLE * V_CABLE * dv[i - 1] / 54.64 / 1e6, np.abs(thrust).max() / 1e6, np.abs(thrust).max() / 1779 / 1e3))
    pl = plan_single(la, nmax=0, post=6 * 3600.0, keep=('X',))
    x0, tp = pl['X'][:, 0].real, pl['t']
    m1 = (tp >= 0) & (tp <= la.t_rel)
    m2 = (tp > la.t_rel) & (tp <= la.t_stop)
    m3 = tp > la.t_stop
    log('With no help from the LIMs: mean radius %+.1f to %+.1f m during the launch, %+.1f to %+.1f m during the braking, %+.1f to %+.1f m after.'
        % (x0[m1].min(), x0[m1].max(), x0[m2].min(), x0[m2].max(), x0[m3].min(), x0[m3].max()))
    log('')
    log('What the LIMs cannot do: they act on the whole cable at once, so they take out the part of the sled\'s pull that is the same all around the ring (the mean radius).')
    log('The part that travels with the sled (the corner at the sled and the off-center, oval and shorter shapes) is not touched. And the release is a step that 71 MN follows only over an hour.')
    log.close()


# =====================================================================================
# Part E: a heavier cable at a lower working stress (FORMULA)
# =====================================================================================
def part_e():
    sys.path.insert(0, ROOT)
    import ring_altitude as ra
    log = Log('partE_lower_working_stress.txt')
    log('Part E (FORMULA): the ring at 700 km built for a lower working stress, on its own angular momentum alone. ring_altitude.py is called with arguments; no default is changed.')
    log('The cable is built slack on a circular orbit at r0 = R / (1 + stress / E) and spun up by the LIMs alone, so its momentum velocity at 700 km is sqrt(GM r0) / R.')
    log('')
    hv = heavy()
    f_end = float(hv.force(hv.t_rel - 1e-6)[0][0])
    w_craft = M_CRAFT * G_NET
    rows = []
    for sig in (12.5e9, 10e9, 7.5e9, 5e9):
        strain = sig / ra.E_CNT
        r0 = ra.R_ORBIT / (1 + strain)
        v_mom = math.sqrt(ra.GM * r0) / ra.R_ORBIT
        dv = v_mom + ra.V_GROUND_SYNC
        ms = ra.cable_mass_structural(delta_v=dv, sigma=sig, v_mom=v_mom)
        mc = ms + ra.M_HARDWARE_M
        vc = ra.cable_velocity(mc, delta_v=dv, v_mom=v_mom)
        area = ms / ra.RHO_CNT
        ten = sig * area
        ring = dict(mc=mc, v_cable=vc, ea=ra.E_CNT * area)
        rm = ring_modes(**ring)
        rows.append(dict(sig=sig, r0=r0, v_mom=v_mom, ms=ms, mc=mc, vc=vc, area=area, ten=ten, ring=ring, rm=rm))
    log('%-10s %9s %10s %10s %9s %9s %8s %9s %9s %10s %10s %12s' % ('working', 'build', 'cable str.', 'with hw', 'ring', 'cable', 'past', 'tension', 'momentum', 'short of', 'half the', 'T - mu v^2'))
    log('%-10s %9s %10s %10s %9s %9s %8s %9s %9s %10s %10s %12s' % ('stress', 'alt. km', 'kg/m', 'kg/m', 'Mt', 'm/s', 'casing', 'GN', 'vel. m/s', 'orbital', 'strain x v', 'GN'))
    for r in rows:
        vrel = r['vc'] + ra.V_GROUND_SYNC
        mu = r['mc'] * M_CASING / (r['mc'] + M_CASING)
        log('%-10s %9.1f %10.0f %10.0f %9.0f %9.1f %8.1f %9.1f %9.1f %10.1f %10.1f %+12.1f'
            % ('%.1f GPa' % (r['sig'] / 1e9), (r['r0'] - ra.R_EARTH_EQ) / 1e3, r['ms'], r['mc'], (r['mc'] + M_CASING) * CIRC / 1e9, r['vc'], vrel, r['ten'] / 1e9,
               r['v_mom'], ra.V_ORBIT - r['v_mom'], 0.5 * r['sig'] / ra.E_CNT * ra.V_ORBIT, (r['ten'] - mu * vrel**2) / 1e9))
    log('(Hand figure: shortfall 92.1, 73.9, 55.7, 37.2 m/s and build altitudes 527, 561, 595, 630 km. The tension that the hoop\'s balance asks for with these masses and speeds: %s GN.)'
        % ', '.join('%.1f' % (r['rm'].T0 / 1e9) for r in rows))
    log('')
    modes = (1, 2, 4, 8, 12, 20, 40, 100)
    log('The shapes that grow with a bearing that copies fully (the gap held), growth for each 1,000 s (round 33\'s R1 with the gap held; S2):')
    log('%-10s' % 'stress' + ''.join('%8d' % n for n in modes) + '   time to double, 1 wave / 12 waves')
    for r in rows:
        g = []
        for n in modes:
            A, b = reduced_matrix(r['rm'], n)
            g.append(float(np.linalg.eigvals(A).real.max()))
        A1, _ = reduced_matrix(r['rm'], 1)
        A12, _ = reduced_matrix(r['rm'], 12)
        log('%-10s' % ('%.1f GPa' % (r['sig'] / 1e9)) + ''.join('%8.2f' % (1e3 * x) for x in g)
            + '   %.0f min / %.1f min' % (math.log(2) / np.linalg.eigvals(A1).real.max() / 60, math.log(2) / np.linalg.eigvals(A12).real.max() / 60))
    log('Every shape still grows at every stress. From 12.5 to 5 GPa the growth of the long shapes hardly changes (4% less at one wave), and that of the short ones falls by a third.')
    log('No stress in this range brings the momentum velocity up to the orbital velocity, so the bearing that does not copy every move, and the lines, are needed at every one of them.')
    log('')
    log('The standing shape under one spacecraft (39.6 MN), and the answer to the heavy launch at its end (%.3f GN at 30 km/s), by formula:' % (f_end / 1e9))
    log('%-10s %9s %10s %7s %9s | %10s %10s %10s %10s %12s' % ('stress', 'mean', 'off-center', 'oval', 'corner', 'mean at', 'corner at', 'off-center', 'oval', 'top to'))
    log('%-10s %9s %10s %7s %9s | %10s %10s %10s %10s %12s' % ('', 'm', 'm', 'm', 'urad', 'release m', 'sled urad', 'm', 'm', 'bottom, m'))
    md = Modal(720)
    for r in rows:
        S = static_response(720, ring=r['ring'])
        vrel = r['vc'] + ra.V_GROUND_SYNC
        X = np.zeros(361, dtype=complex)
        for n in range(1, 200):
            A, b = reduced_matrix(r['rm'], n)
            X[n] = np.linalg.solve(1j * n * 30e3 / R_RING * np.eye(6) - A, b)[0] * f_end / (math.pi * R_RING)
        u = md.nodes(X)
        log('%-10s %+9.3f %10.2f %7.2f %9.2f | %+10.1f %10.2f %10.2f %10.2f %12.1f'
            % ('%.1f GPa' % (r['sig'] / 1e9), -S[0].real * w_craft / CIRC, abs(S[1]) * w_craft / (math.pi * R_RING), abs(S[2]) * w_craft / (math.pi * R_RING),
               1e6 * w_craft / (r['mc'] * vrel**2 - r['rm'].T0), S[0].real * f_end / CIRC,
               1e6 * f_end / (r['mc'] * (30e3 + vrel) ** 2 + M_CASING * 30e3**2 - r['rm'].T0), abs(X[1]), abs(X[2]), u.max() - u.min()))
    log('(The corner is the push divided by (m_c U^2 + m_k V^2 - T), S1. The last column is the height of the shape that travels with the sled, mean radius left out.)')
    log('A cable at 5 GPa is %.1f times the mass of the present one. It moves %.0f%% as far under the same launch.' % (rows[3]['mc'] / rows[0]['mc'], 100 * rows[0]['mc'] / rows[3]['mc']))
    log.close()


# =====================================================================================
# The ring runs of Parts A (items 4 and 5), B, C, D and F
# =====================================================================================
SIX = [dict(ang=30.0 + 60.0 * i, kg=M_CRAFT) for i in range(6)]
UNEVEN = [dict(ang=a, kg=M_CRAFT) for a in (30.0, 75.0, 150.0, 200.0, 290.0, 325.0)]
HV = dict(kind='heavy', ang0=0.0, t0=T0)


def part_a45(quick=False):
    """Part A, items 4 and 5: one light launch, and two heavy launches 180 degrees apart."""
    log = Log('partA45_light_and_two_heavy.txt')
    after = 1800.0 if quick else 6 * 3600.0
    lt = dict(kind='light', ang0=0.0, t0=T0)
    cases = [
        ('4. the light launch of Chapter 10 (the 5,250 t sled alone at 83.3 MN to 9.8 km/s in space in 12 min, then braked)',
         held34(launches=[lt], t_after=after, snaps=launch_snaps('light', m_craft=0.0, v_end=9.8e3 - V_CASING))),
        ('5. two heavy launches started at the same time, 180 degrees apart',
         held34(launches=[HV, dict(HV, ang0=180.0)], t_after=after, snaps=launch_snaps())),
    ]
    if quick:
        for _, par in cases:
            par['t_end'] = T0 + 1500.0
    log('Part A, items 4 and 5 (SIM): the arrangement of Part A item 2 (the references carry the planned movement).')
    run_cases(log, cases, 'partA45_results.pkl')
    log.close()


def part_l(quick=False):
    """A load that comes on fast, with its planned movement (round 33's second condition)."""
    log = Log('partL_load_comes_on_fast.txt')
    cases = []
    for ramp in (60.0, 600.0, 1800.0):
        cases.append(('one spacecraft put on over %g s, with its planned movement in the references' % ramp,
                      held34(loads=[dict(ang=30.0, kg=M_CRAFT, ramp=ramp, t0=9000.0)], t_end=(9000.0 + 3600.0) if quick else 9000.0 + 3 * 3600.0, rec=20.0, t_fine=8000.0, nmodes=24)))
    cases.append(('one spacecraft put on over 60 s and taken off again 2 h later over 60 s',
                  held34(loads=[dict(ang=30.0, kg=M_CRAFT, ramp=60.0, t0=9000.0, t_off=7200.0)], t_end=(9000.0 + 3600.0) if quick else 9000.0 + 3 * 3600.0, rec=20.0, t_fine=8000.0, nmodes=24)))
    cases.append(('one spacecraft put on over 60 s, round 33\'s way (the standing shape in step with the load)',
                  held34(loads=[dict(ang=30.0, kg=M_CRAFT, ramp=60.0, t0=9000.0)], stand_plan=False, ref='standing', lines=dict(round33=True),
                         t_end=9000.0 + 3600.0, rec=20.0, t_fine=8000.0, nmodes=24)))
    log('A load that comes on fast (SIM). Round 33 moved the references to the standing shape as fast as the load came on, and needed hours.')
    log('Here the references carry the movement the ring makes while the load comes on, worked out ahead (S2). The load starts to come on at t = 9,000 s.')
    res = run_cases(log, cases, 'partL_results.pkl')
    for (name, _), r in zip(cases, res):
        t_ = r['t']
        m = t_ > 9000.0
        log('   %s: gap error away from the load, largest %.2f mm; within 620 km of it %.2f mm; line stations %.3f MN' % (name, 1e3 * r['gap_far'][m].max(), 1e3 * r['gap_near'][m].max(), r['fl'][m].max() / 1e6))
    log.close()


def _superpose(log, res, both, alone_launch, alone_loads, label):
    """Is the run with both the sum of the two runs with one each? Compares the casing at the same times."""
    a, b, c = res[both], res[alone_launch], res[alone_loads]
    worst = 0.0
    big = 0.0
    for ts_ in sorted(a['snaps']):
        if ts_ in b['snaps'] and ts_ in c['snaps']:
            d = a['snaps'][ts_]['u'] - b['snaps'][ts_]['u'] - c['snaps'][ts_]['u']
            worst = max(worst, float(np.abs(d).max()))
            big = max(big, float(np.abs(a['snaps'][ts_]['u']).max()))
    log('   %s: the casing with both differs from (launch alone) + (loads alone) by at most %.2f mm at the %d times compared, where it stands up to %.1f m off the design circle.'
        % (label, 1e3 * worst, len(a['snaps']), big))


def part_b2(quick=False):
    """Part B, items 2 and 4: the launch with one and six spacecraft standing, and past standing masses."""
    log = Log('partB2_launch_past_factories.txt')
    after = 1800.0 if quick else 2 * 3600.0
    snaps = launch_snaps()
    one = [dict(ang=90.0, kg=M_CRAFT)]
    cases = [
        ('the launch alone', held34(launches=[HV], t_after=after, snaps=snaps)),
        ('one spacecraft standing at 90 degrees, and the launch', held34(launches=[HV], loads=one, t_after=after, snaps=snaps)),
        ('six spacecraft standing at even places, and the launch', held34(launches=[HV], loads=SIX, t_after=after, snaps=snaps)),
        ('six spacecraft standing at uneven places (30, 75, 150, 200, 290, 325 degrees), and the launch', held34(launches=[HV], loads=UNEVEN, t_after=after, snaps=snaps)),
        ('one spacecraft standing, no launch', held34(loads=one, t_end=T0 + heavy().t_stop + after, snaps=snaps, t_fine=T0 - 1800.0)),
        ('six spacecraft at even places, no launch', held34(loads=SIX, t_end=T0 + heavy().t_stop + after, snaps=snaps, t_fine=T0 - 1800.0)),
        ('six spacecraft at uneven places, no launch', held34(loads=UNEVEN, t_end=T0 + heavy().t_stop + after, snaps=snaps, t_fine=T0 - 1800.0)),
    ]
    if quick:
        for _, par in cases:
            par['t_end'] = T0 + 1500.0
    log('Part B, items 2 and 4 (SIM): the heavy launch of Part A item 2 on a ring that carries standing spacecraft of 5,000 t (each a mass and a weight on the casing).')
    log('The spacecraft come on from t = 9,000 s over 30 min with their planned movement; the launch starts at t = 21,600 s from 0 degrees and passes every place five times.')
    res = run_cases(log, cases, 'partB2_results.pkl', profile=False)
    log('Is the result the sum of the launch alone and the spacecraft alone?')
    _superpose(log, res, 1, 0, 4, 'one spacecraft')
    _superpose(log, res, 2, 0, 5, 'six at even places')
    _superpose(log, res, 3, 0, 6, 'six at uneven places')
    log.close()


def part_c3(quick=False):
    """Part C, item 3: the launch with lines that pull down in a zone that travels with the sled."""
    log = Log('partC3_lines_pull_in_a_zone.txt')
    after = 1800.0 if quick else 3 * 3600.0
    snaps = launch_snaps()
    cases = []
    for z, nm in ((100e3, '100 km'), (400e3, '400 km'), (1000e3, '1,000 km'), ('ring', 'the whole ring')):
        cases.append(('zone of %s' % nm, held34(launches=[HV], zone=z, lines=dict(delay=40.8), t_after=after, snaps=snaps)))
    zl = C_LINE / L_LINE * line_sizes(float(heavy().force(heavy().t_rel - 1e-6)[0][0]), V_END, 1000e3, 2e9)['kg_m']
    cases.append(('zone of 1,000 km, with the wave resistance of its lines (754 kg/m at a swing of 2 GPa: %.1f N s/m2) on the casing\'s unplanned speed' % zl,
                  held34(launches=[HV], zone=1000e3, z_zone=zl, lines=dict(delay=40.8), t_after=after, snaps=snaps)))
    if quick:
        for _, par in cases:
            par['t_end'] = T0 + 2400.0
    log('Part C, item 3 (SIM): the heavy launch with lines that pull the casing down in a zone that travels with the sled. The zone\'s pull is the sled\'s whole outward pull,')
    log('spread evenly over the zone (so each piece of casing and cable ends with no net kick). It acts only while the sled pulls outward (above 7 km/s). The references carry the')
    log('planned movement with the zone in it. The holding lines of round 33 (48 stations) are 40.8 s late, as with spools on the ground. How the zone\'s pull is made (reels at the top,')
    log('reels on the ground run ahead, or hangers) makes no difference to the casing, which gets the same force in each case; what each takes is in the log of Part C item 2.')
    run_cases(log, cases, 'partC3_results.pkl')
    log.close()


def part_c4(quick=False):
    """Part C, item 4: the lines attached to the force spreader cable and not to the casing."""
    log = Log('partC4_lines_on_the_force_spreader_cable.txt')
    t_end = 9000.0 + (3600.0 if quick else 8 * 3600.0)
    ld = [dict(ang=30.0, kg=M_CRAFT, ramp=1800.0, t0=9000.0)]
    foot = 125e3
    m_f = 4.0 * foot
    k_h = (foot / 50.0) * E_CNT * (5.3e3 * 50.0 / SIGMA_LINE) / 500.0
    cases = [('lines on the casing, 40.8 s late (round 33)', held34(loads=ld, lines=dict(delay=40.8), t_end=t_end, t_fine=8000.0, rec=60.0))]
    for hl in (500.0,):
        kh = k_h * 500.0 / hl
        cases.append(('lines on the force spreader cable, hangers of %g m' % hl,
                      held34(loads=ld, lines=dict(delay=40.8, fsc=dict(m=m_f, k=kh, c=0.1 * math.sqrt(kh * m_f)), z_top=5 * Z_15MM), t_end=t_end, t_fine=8000.0, rec=60.0)))
    cases.append(('lines on the force spreader cable, hangers of 500 m with a tenth of the cross-section',
                  held34(loads=ld, lines=dict(delay=40.8, fsc=dict(m=m_f, k=0.1 * k_h, c=0.1 * math.sqrt(0.1 * k_h * m_f)), z_top=5 * Z_15MM), t_end=t_end, t_fine=8000.0, rec=60.0)))
    log('Part C, item 4 (SIM): round 33\'s hold of one standing spacecraft, with every vertical anchor line attached to the force spreader cable and none to the casing.')
    log('Each of the 48 stations\' lines ends on a piece of the force spreader cable (ASSUMED 125 km long, so that five lines sag it as the book\'s example sags it under one: %.0f t),' % (m_f / 1e3))
    log('hung from the casing on hangers every 50 m, each sized for the 265 kN of the book\'s array (%.1e N/m for the whole piece with hangers of 500 m).' % k_h)
    log('The lines pull with their commanded change (40.8 s late) and with their wave resistance on the speed of their top (five 15 mm lines: %.0f N s/m).' % (5 * Z_15MM))
    log('The spacecraft comes on over 30 min from t = 9,000 s.')
    run_cases(log, cases, 'partC4_results.pkl', profile=False)
    log.close()


def part_d2(quick=False):
    """Part D, item 2: the launch with the LIMs slowing the cable."""
    log = Log('partD2_launch_with_lims.txt')
    after = 1800.0 if quick else 3 * 3600.0
    snaps = launch_snaps()
    cases = []
    for share in (1.0, 0.75):
        cases.append(('the LIMs take off %.0f%% of the sled\'s mean pull until release' % (100 * share),
                      held34(launches=[HV], lim_prog=dict(share=share, cap=71e6), t_after=after, snaps=snaps)))
    if quick:
        for _, par in cases:
            par['t_end'] = T0 + 2400.0
    log('Part D, item 2 (SIM): the heavy launch with the LIMs slowing the cable as in item 1 (their thrust within 71 MN, the casing\'s share carried to the ground along the ring).')
    run_cases(log, cases, 'partD2_results.pkl')
    log.close()


def part_ease(quick=False):
    """The release eased by lines: the zone's lines take up the spacecraft's pull at the release and ease it off."""
    log = Log('partEASE_release_eased_by_lines.txt')
    snaps = launch_snaps()
    te = T0 + heavy().t_stop + 3600.0
    cases = [
        ('lines in a zone of 1,000 km take up the spacecraft\'s 618 MN over the last 10 min and let go at the release', held34(launches=[HV], zone=1000e3, ease=600.0, t_end=te, snaps=snaps)),
        ('the same, over the last 2 min', held34(launches=[HV], zone=1000e3, ease=120.0, t_end=te, snaps=snaps)),
        ('the same, over the last 30 min', held34(launches=[HV], zone=1000e3, ease=1800.0, t_end=te, snaps=snaps)),
    ]
    if quick:
        cases = cases[:1]
        for _, par in cases:
            par['t_end'] = 1200.0
    log('The release eased by lines (SIM): Part A item 2, but over the last minutes before the release lines in a zone that travels with the sled take up, bit by bit,')
    log('a downward pull equal to the spacecraft\'s share of the sled\'s pull (618 MN at the end), and let go at the moment of release. The pull the ring feels has then')
    log('already come down to the empty sled\'s when the spacecraft leaves, and the release is no step for the ring. Lines can only pull down, so they cannot fill in afterward.')
    res = run_cases(log, cases, 'partEASE_results.pkl', profile=False)
    tr = T0 + heavy().t_rel
    log('Largest gap error away from the sled (mm): up to 10 min before the release | from 10 min before to 10 min after | 10 to 60 min after; line stations MN; LIMs N/m')
    for (name, _), r in zip(cases, res):
        t_ = r['t']
        a = [1e3 * r['gap_far'][(t_ > x) & (t_ <= y)].max() for x, y in ((T0, tr - 600), (tr - 600, tr + 600), (tr + 600, tr + 3600))]
        m = (t_ > tr - 600) & (t_ <= tr + 3600)
        log('   %-95s %7.2f | %7.2f | %7.2f ; %.3f ; %.3f' % (name[:95], a[0], a[1], a[2], r['fl'][m].max() / 1e6, r['lim'][m].max()))
    log.close()


def part_b3b(quick=False):
    """The join of the two models: round 33's sled pass with the casing's share in the predicted path."""
    log = Log('partB3b_pass_with_the_casing_in_the_prediction.txt')
    speeds = (30e3,) if quick else (1e3, 10e3, 20e3, 30e3)
    jobs, names = [], []
    for V in speeds:
        m_eff = M_CABLE + M_CASING * (V / (V + V_REL)) ** 2
        jobs.append(dict(V=V, t_after=10.0))
        names.append('%g km/s, predicted path of the cable alone (round 33)' % (V / 1e3))
        jobs.append(dict(V=V, t_after=10.0, shadow_mass=m_eff))
        names.append('%g km/s, predicted path with the casing\'s share (S1: %.0f kg/m in place of %.0f)' % (V / 1e3, m_eff, M_CABLE))
    t0 = time.time()
    res = pmap(r33.sled_case, jobs)
    save('partB3b_results.pkl', list(zip(names, res)))
    log('The join of the two models (SIM, the fine straight stretch of round 33 Part D). Round 33 took as the law\'s reference the path of a cable alone under the commanded pull,')
    log('and lost the gap behind the sled where the cable and casing had moved by a meter or two. By S1 the casing that the cable takes along adds m_k V^2 to m_c U^2,')
    log('so the path is that of a cable of m_c + m_k (V / U)^2 for each meter. The same pass with that one change. %.0f min of computing.' % ((time.time() - t0) / 60))
    log('')
    log('%-86s %12s %12s %12s %12s %12s' % ('', 'off plan at', 'anywhere,', 'anywhere,', 'anywhere,', 'casing'))
    log('%-86s %12s %12s %12s %12s %12s' % ('', 'the craft', 'sled on the', '1 s after', '10 s after', 'moves'))
    log('%-86s %12s %12s %12s %12s %12s' % ('', 'mm', 'stretch mm', 'mm', 'mm', 'mm'))
    for nm, r in zip(names, res):
        tt, tp = r['t'], r['t_pass']
        i1 = min(int(np.searchsorted(tt, tp + 1.0)), tt.size - 1)
        i10 = min(int(np.searchsorted(tt, tp + 10.0)), tt.size - 1)
        sn = r['snap'].get('mid')
        at = float('nan')
        if sn is not None:
            xr = sn['xk'] - sn['xc']
            at = 1e3 * float(np.abs((sn['gap'] - sn['plan'])[np.abs(xr) <= r['zone'] / 2]).max())
        log('%-86s %12.3f %12.3f %12.3f %12.3f %12.1f' % (nm, at, 1e3 * r['goff'][tt <= tp].max(), 1e3 * r['goff'][i1], 1e3 * r['goff'][i10], 1e3 * r['peak']['yk']))
    log.close()


def part_chk2(quick=False):
    """One more check of the mesh: the launch on a ring of 2,880 masses, up to 20 min after the release."""
    log = Log('partCHK2_finer_ring.txt')
    te = T0 + heavy().t_rel + 1200.0
    cases = [('2,880 masses (15 km), the same push of 185 km', held34(launches=[HV], n=2880, plan=dict(nmax=500), t_end=te if not quick else 600.0, snaps=launch_snaps()))]
    log('Check of the mesh (SIM): Part A item 2 on a ring of 2,880 masses, up to 20 min after the release. The plan carries the shapes of up to 500 waves.')
    res = run_cases(log, cases, 'partCHK2_results.pkl', profile=False)
    tr = T0 + heavy().t_rel
    for (name, _), r in zip(cases, res):
        t_ = r['t']
        a = []
        for x, y in ((T0, tr - 600), (tr - 600, tr + 600), (tr + 600, tr + 1200)):
            m = (t_ > x) & (t_ <= y)
            a.append('%7.2f' % (1e3 * r['gap_far'][m].max()) if m.any() else '      -')
        log('   %s: largest gap error away from the sled (mm) up to 10 min before the release %s | from 10 min before to 10 min after %s | 10 to 20 min after %s' % (name, a[0], a[1], a[2]))
    log.close()


def part_chk(quick=False):
    """Checks of the ring model: the step, the number of masses, the push at a point, the brake on the mean radius."""
    log = Log('partCHK_checks.txt')
    snaps = launch_snaps()
    te = T0 + heavy().t_rel + 1200.0
    cases = [
        ('step 0.05 s', held34(launches=[HV], dt=0.05, t_end=te, snaps=snaps)),
        ('1,440 masses (31 km), the same push of 185 km', held34(launches=[HV], n=1440, t_end=te, snaps=snaps)),
        ('the push at one point (shared by the two casing masses beside the sled), the stations\' pulls each on one casing mass', held34(launches=[HV], foot=None, lines=dict(spread=0.0), t_end=te, snaps=snaps)),
        ('the LIMs\' hold along the ring allowed 5 N/m in place of 1.605 N/m', held34(launches=[HV], lim=dict(cap=5.0), t_end=te, snaps=snaps)),
        ('the bearing\'s law twice as stiff in the ring model (6e4 N/m2), step 0.04 s', held34(launches=[HV], law=dict(k=6e4), dt=0.04, t_end=te, snaps=snaps)),
    ]
    if quick:
        for _, par in cases:
            par['t_end'] = T0 + 1500.0
    log('Checks (SIM): Part A item 2 again with one thing changed each time, up to 20 min after the release.')
    if os.path.exists(os.path.join(LOGS, 'partCHK_results.pkl')) and 'report' in sys.argv[2:]:
        res = [r for _, r in load('partCHK_results.pkl')]
        log('(from the saved results)')
        log('')
        for (name, _), r in zip(cases, res):
            report34(log, name, r, profile=False)
            log('')
    else:
        res = run_cases(log, cases, 'partCHK_results.pkl', profile=False)
    tr = T0 + heavy().t_rel
    log('Largest gap error away from the sled (mm): up to 10 min before the release | from 10 min before to 10 min after | 10 to 20 min after; and the LIMs\' largest force, N/m')
    for (name, _), r in zip(cases, res):
        t_ = r['t']
        a = []
        for x, y in ((T0, tr - 600), (tr - 600, tr + 600), (tr + 600, tr + 1200)):
            m = (t_ > x) & (t_ <= y)
            a.append('%7.2f' % (1e3 * r['gap_far'][m].max()) if m.any() else '   lost')
        log('   %-100s %s | %s | %s ; %.3f' % (name[:100], a[0], a[1], a[2], r['lim'].max()))
    log.close()


def part_f(quick=False):
    """Part F: a day with six spacecraft standing and seven heavy launches one after another."""
    log = Log('partF_a_day.txt')
    n_l = 2 if quick else 7
    gap_t = 86400.0 / 7
    after = 1800.0 if quick else 2 * 3600.0

    def day(**kw):
        ls = [dict(HV, t0=T0 + i * gap_t, unload=600.0) for i in range(n_l)]
        return held34(launches=ls, loads=SIX, t_after=after, snaps=tuple(T0 + i * gap_t + heavy().t_rel - 30.0 for i in range(n_l)), **kw)
    cases = [
        ('seven heavy launches from 0 degrees, one every 3.43 h, six spacecraft standing; lines 40.8 s late (spools on the ground), brake on the mean radius 100 N s/m2',
         day(lines=dict(delay=40.8, c0=100.0))),
    ]
    if quick:
        for _, par in cases:
            par['t_end'] = T0 + gap_t + 1500.0
    log('Part F (SIM): a day. Six spacecraft of 5,000 t stand at even places. Seven heavy launches (Chapter 10\'s count for a day with one under way at a time) start from the same')
    log('place, one every 24 h / 7 = 3.43 h. Each loaded sled comes onto the starting place 3.5 to 3 h before its launch. Each empty sled is braked, stops 0.56 of a lap on,')
    log('stands 10 min and is then taken off over 30 min (its way back to the loading station is not followed). The references carry the planned movement of all of it.')
    log('(The same day with the brake on the mean radius at 30 N s/m2 is in partF_a_day_brake30.txt: there the mean radius drifts off its plan from launch to launch,')
    log('because the 40.8 s by which the lines\' spring of 1 N/m2 is late take 41 N s/m2 off the brake.)')
    if os.path.exists(os.path.join(LOGS, 'partF_results.pkl')) and 'report' in sys.argv[2:]:
        res = [r for _, r in load('partF_results.pkl')][:len(cases)]
        log('(from the saved results)')
        log('')
        for (name, _), r in zip(cases, res):
            report34(log, name, r, profile=False)
            log('')
    else:
        res = run_cases(log, cases, 'partF_results.pkl', profile=False)
    for (name, _), r in zip(cases, res):
        t_ = r['t']
        log('   %s' % name)
        log('      launch by launch (from its start to the start of the next): gap far mm | gap near mm | casing off the plan mm | line station MN | LIMs N/m | mean radius m')
        for i in range(n_l):
            m = _span(r, T0 + i * gap_t, T0 + (i + 1) * gap_t)
            if m.any():
                log('      %d   %7.2f | %7.2f | %7.1f | %7.3f | %6.3f | %+.1f to %+.1f'
                    % (i + 1, 1e3 * r['gap_far'][m].max(), 1e3 * r['gap_near'][m].max(), 1e3 * r['dep_far'][m].max(), r['fl'][m].max() / 1e6, r['lim'][m].max(), r['modes'][m, 0].min(), r['modes'][m, 0].max()))
    log.close()


def part_b3(quick=False):
    """Part B, item 3 (and statement 9 in the fine model): the sled passes over a standing spacecraft."""
    log = Log('partB3_sled_over_a_factory.txt')
    stand = dict(F=M_CRAFT * G_NET, a=124.0, mass=M_CRAFT, x=65e3, t_ramp=5.0)
    speeds = (30e3,) if quick else (1e3, 10e3, 30e3)
    jobs, names = [], []
    for V in speeds:
        for nm, st_ in (('sled alone', None), ('sled over a standing spacecraft (39.6 MN and 5,000 t on 124 m)', stand),
                        ('sled over a standing mass of 5,000 t that weighs nothing', dict(stand, F=0.0))):
            if quick and nm.startswith('sled over a standing mass'):
                continue
            par = dict(V=V, t_after=10.0, t_wait=40.0)
            if st_ is not None:
                par['stand'] = st_
            jobs.append(par)
            names.append('%g km/s, %s' % (V / 1e3, nm))
    t0 = time.time()
    res = pmap(r33.sled_case, jobs)
    save('partB3_results.pkl', list(zip(names, res)))
    log('Part B, item 3 (SIM, the fine straight stretch of round 33 Part D: 20 m masses, the real bearing stiffness, the tracks commanded ahead as in Section 7.7, the law\'s')
    log('reference the planned path of the cable). A spacecraft stands at the middle of the stretch (its weight comes on in 5 s and has 40 s to settle), and the sled passes over it. %.0f min of computing.' % ((time.time() - t0) / 60))
    log('')
    log('%-78s %10s %10s %12s %12s %12s %12s %12s' % ('', 'gap error', 'gap error', 'at factory', 'at factory', 'anywhere', 'anywhere', 'casing'))
    log('%-78s %10s %10s %12s %12s %12s %12s %12s' % ('', 'off plan,', 'at factory', 'during the', '1 s after', '1 s after', '10 s after', 'moves'))
    log('%-78s %10s %10s %12s %12s %12s %12s %12s' % ('', 'largest mm', 'before mm', 'pass mm', 'mm', 'mm', 'mm', 'mm'))
    for nm, r in zip(names, res):
        tt = r['t']
        tp = r['t_pass']
        i1 = min(int(np.searchsorted(tt, tp + 1.0)), tt.size - 1)
        i10 = min(int(np.searchsorted(tt, tp + 10.0)), tt.size - 1)
        iw = int(np.searchsorted(tt, r['t_wait'])) - 1
        gf = r['gfac']
        if gf.size:
            mp = (tt > r['t_wait']) & (tt <= tp)
            fac = '%10.3f %12.3f %12.3f' % (1e3 * gf[iw], 1e3 * gf[mp].max(), 1e3 * gf[i1])
        else:
            fac = '%10s %12s %12s' % ('', '', '')
        mpass = tt > r['t_wait']
        log('%-78s %10.3f %s %12.3f %12.3f %12.2f' % (nm, 1e3 * r['goff'][mpass].max(), fac, 1e3 * r['goff'][i1], 1e3 * r['goff'][i10], 1e3 * r['peak']['yk']))
    log('')
    log('What the pass leaves behind (the cable\'s and the casing\'s sideways speed over the stretch the sled ran over, 10 s after the pass; FORMULA: the whole sled\'s push / (m_c U)):')
    for nm, r in zip(names, res):
        f = r['final']
        m = (f['xk'] > 50e3) & (f['xk'] < 80e3)
        U = r['V'] + V_REL
        total = r['f_craft'] + r['q_sled'] * r33.SLED_LEN
        log('   %-78s cable %+.4f m/s (formula %+.4f), casing %+.4f m/s; gap error there %.3f mm' % (nm, f['vy_cable'][m].mean(), -total / (M_CABLE * U), f['vyk'][m].mean(), 1e3 * np.abs(f['gap'][m] - f['plan'][m]).max()))
    log.close()


PARTS = {'A': part_a, 'A45': part_a45, 'L': part_l, 'B1': part_b1, 'B2': part_b2, 'B3': part_b3, 'C1': part_c1, 'C3': part_c3, 'C4': part_c4,
         'D1': part_d1, 'D2': part_d2, 'E': part_e, 'F': part_f, 'CHK': part_chk, 'CHK2': part_chk2, 'EASE': part_ease, 'B3b': part_b3b}

if __name__ == '__main__':
    which = sys.argv[1] if len(sys.argv) > 1 else ''
    quick = 'quick' in sys.argv[2:]
    if which not in PARTS:
        print('parts:', ' '.join(PARTS))
        sys.exit(0)
    PARTS[which](quick) if PARTS[which].__code__.co_argcount else PARTS[which]()
