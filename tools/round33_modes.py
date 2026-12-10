"""Round 33: the ring's small motions, one shape at a time (a formula, derived in
docs/round33_derivations_2026-12.md, section R1).

For a shape with n waves around the ring, the small radial and along-the-ring
movements of the cable and of the casing obey four linear equations of second
order, taken from Newton's second law in polar coordinates for a meter of running
cable and a meter of casing (gravity, the cable's tension and stretch, the bearing's
force, the lines, the LIMs). This file builds those equations for any setting of
the bearing's law, the lines and the LIMs, and returns their rates of growth and
their answer to a standing push. It is used to choose settings; the particle runs
of round32_sim.py are the test.

Nothing here comes from rounds 26 to 31 or from the launch loop literature.
Book: Orbital Ring Engineering, Volume I (report only).
"""
from __future__ import annotations

import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from round32_sim import EA_CABLE, GM, M_CABLE, M_CASING, R_RING, V_CABLE, V_CASING  # noqa: E402


class RingModes:
    """The frame turns with the casing. psi is the angle along the cable's travel.
    A field is the real part of X exp(i n psi). Unknowns: Xc, Yc (cable, radial and
    along the ring), Xk, Yk (casing), then extra first-order states of the controllers.

    Settings (all optional):
      bearing  dict(kind='spring', kb, cb)  or
               dict(kind='follow', k, gam, tau, zeta, lf, u, n_low, gam_low, tau_low,
                    ref='none' | 'gap' (ti, t2: round 32's return) | 'casing' (ti))
      lines    dict(k, modes, c=0 (brake fixed to the ground), c_ride, u_ride,
                    ref='fixed' | 'follow' (tl, gain per shape), delay (s), adv (m/s))
      lim      dict(k, c)   the LIMs' hold of the casing along the ring
    """

    def __init__(self, radius=R_RING, v_cable=V_CABLE, v_casing=V_CASING, mc=M_CABLE, mk=M_CASING,
                 ea=EA_CABLE, bearing=None, lines=None, lim=None, gm=GM, tension=None):
        self.R, self.vc, self.vk, self.mc, self.mk = radius, v_cable, v_casing, mc, mk
        self.g = gm / radius**2
        self.w = mk * (self.g - v_casing**2 / radius)                    # N/m, the casing's weight on the bearing
        self.T0 = mc * (v_cable**2 - self.g * radius) - self.w * radius if tension is None else tension
        self.EA1 = ea + self.T0                                          # EA (1 + strain)
        self.Oc, self.Ok = v_cable / radius, v_casing / radius
        self.Or = self.Oc + self.Ok
        self.vrel = v_cable + v_casing
        self.bearing = bearing or dict(kind='spring', kb=1e4, cb=0.0)
        self.lines = lines
        self.lim = lim

    # ---------------------------------------------------------------- the matrix
    def matrix(self, n, with_force=False):
        """A with d(state)/dt = A state [+ b * (a radial push on the casing, N/m)].
        state = (Xc, Yc, Xk, Yk, their four rates, controller states)."""
        R, mc, mk, g, w = self.R, self.mc, self.mk, self.g, self.w
        Oc, Ok, Or = self.Oc, self.Ok, self.Or
        b = self.bearing
        ln = self.lines if (self.lines and n <= self.lines.get('modes', 10**9)) else None
        aux = []                                        # names of controller states
        if b['kind'] == 'follow' and b.get('ref', 'none') == 'gap':
            aux += ['z', 'ref']
        if b['kind'] == 'follow' and b.get('ref', 'none') == 'casing':
            aux += ['ref']
        if ln and ln.get('ref', 'fixed') == 'follow':
            aux += ['lref']
        npade = 0
        if ln and ln.get('delay', 0.0) > 0:
            npade = ln.get('pade', 6)
            aux += ['d%d' % i for i in range(npade)]
        N = 8 + len(aux)
        ix = {name: 8 + i for i, name in enumerate(aux)}

        def var(i):
            e = np.zeros(N, dtype=complex)
            e[i] = 1.0
            return e
        Xc, Yc, Xk, Yk = var(0), var(1), var(2), var(3)
        dXc, dYc, dXk, dYk = var(4), var(5), var(6), var(7)
        i_n = 1j * n
        DXc = dXc + i_n * Or * Xc                        # rate following a piece of cable
        DYc = dYc + i_n * Or * Yc
        A = np.zeros((N, N), dtype=complex)
        # ---- the bearing's force on the casing, outward, N/m (change from the steady support)
        if b['kind'] == 'spring':
            df = -b['kb'] * (Xk - Xc) - b.get('cb', 0.0) * (dXk - dXc)
        else:
            low = n < b.get('n_low', 0)
            gam = b.get('gam_low', b['gam']) if low else b['gam']
            tau = b.get('tau_low', b.get('tau', 0.0)) if low else b.get('tau', 0.0)
            H = 1.0 if (low and b.get('h_low')) else math.exp(-0.5 * (n * b.get('lf', 2e5) / R) ** 2)
            K = b['k']
            C = 2 * b.get('zeta', 0.3) * math.sqrt(K * mk / max(b['gam'], 1.0)) if 'c' not in b else b['c']
            u = b.get('u')
            if u is None:
                u = b['gam'] * mc * self.vrel / (b['gam'] * mc + mk)
            ref = var(ix['ref']) if 'ref' in ix else 0 * Xc
            e = H * (Xc - ref) - gam * (Xk - ref) - tau * H * (dXk + u * i_n / R * (Xk - ref))
            df = K * e + C * (H * dXc - gam * dXk)
            if 'z' in ix:
                z = var(ix['z'])
                A[ix['z']] = ((Xk - Xc) - z) / b.get('t2', 300.0)
                A[ix['ref']] = -z / b['ti']
            elif 'ref' in ix:
                A[ix['ref']] = (Xk - ref) / b['ti']
        # ---- the lines: a radial outside force on the casing, N/m
        fl = 0 * Xc
        if ln:
            lref = var(ix['lref']) if 'lref' in ix else 0 * Xc
            cmd = -ln.get('k', 0.0) * (Xk - lref) - ln.get('c', 0.0) * dXk
            dlref = 0 * Xc
            if 'lref' in ix:
                gain = ln.get('gain', 1.0)
                gain = gain(n) if callable(gain) else gain
                dlref = gain * (Xk - lref) / ln['tl']
                A[ix['lref']] = dlref
            if ln.get('c_ride', 0.0):
                if ln.get('ride_ref'):
                    # the brake rides on the departure from the reference, so a shape that stands at its reference is not braked
                    cmd = cmd - ln['c_ride'] * (dXk - dlref + ln.get('u_ride', 7928.0) * i_n / R * (Xk - lref))
                else:
                    cmd = cmd - ln['c_ride'] * (dXk + ln.get('u_ride', 7928.0) * i_n / R * Xk)
            if npade:
                # the delay of the line, as a chain of all-pass sections (1 - sT) / (1 + sT), T = delay / (2 npade);
                # good while |rate| * delay / npade is below about 1
                if ln.get('adv'):
                    # the controller shifts the shape it has measured along the cable's travel by the
                    # distance a shape riding at speed adv covers during the delay
                    cmd = cmd * np.exp(-1j * n * ln['adv'] * ln['delay'] / R)
                tt = ln['delay'] / (2 * npade)
                prev = cmd
                for i in range(npade):
                    d = var(ix['d%d' % i])
                    A[ix['d%d' % i]] = (prev - d) / tt
                    prev = 2 * d - prev
                fl = prev
            else:
                fl = cmd
        # ---- the LIMs: a force along the ring between casing and cable, N/m on the cable along psi
        flim = 0 * Xc
        if self.lim:
            flim = self.lim.get('k', 0.0) * Yk + self.lim.get('c', 0.0) * dYk
        T0, EA1 = self.T0, self.EA1
        A[0], A[1], A[2], A[3] = dXc, dYc, dXk, dYk
        A[4] = (-2 * i_n * Or * dXc + n * n * Or * Or * Xc + Oc * Oc * Xc + 2 * Oc * DYc + 2 * g / R * Xc
                + (-EA1 * (Xc + i_n * Yc) - T0 * (n * n * Xc + i_n * Yc)) / (mc * R * R)
                - df / mc - w / (mc * R) * i_n * (Yc - Yk))
        A[5] = (-2 * i_n * Or * dYc + n * n * Or * Or * Yc - 2 * Oc * DXc
                + (EA1 * (i_n * Xc - n * n * Yc) + T0 * i_n * Xc) / (mc * R * R)
                + w / (mc * R) * i_n * Xc + flim / mc)
        A[6] = Ok * Ok * Xk - 2 * Ok * dYk + 2 * g / R * Xk + (df + fl) / mk
        A[7] = 2 * Ok * dXk - w / (mk * R) * i_n * Xc - flim / mk
        if with_force:
            bvec = np.zeros(N, dtype=complex)
            bvec[6] = 1.0 / mk
            return A, bvec
        return A

    def rates(self, n):
        """All the rates of shape n (1/s): real part = growth, imaginary part = turning."""
        return np.linalg.eigvals(self.matrix(n))

    def growth(self, n):
        """Largest growth rate of shape n (1/s) and the frequency that goes with it (rad/s)."""
        ev = self.rates(n)
        j = int(np.argmax(ev.real))
        return float(ev[j].real), float(ev[j].imag)

    def standing(self, n, push=1.0):
        """Where shape n stands under a standing radial push on the casing (N/m, outward,
        as cos(n psi)): the complex sizes (Xc, Yc, Xk, Yk) in m, and the lines' pull N/m."""
        A, bvec = self.matrix(n, with_force=True)
        # controller references are frozen for this (their rows are replaced by state = 0)
        N = A.shape[0]
        for j in range(8, N):
            A[j] = 0.0
            A[j, j] = 1.0
        s = np.linalg.lstsq(A, -bvec * push, rcond=None)[0]
        return s[:4]


def standing_table(nmax, lim=None, **ring):
    """The standing answer of the ring with the gap held, for each shape 0..nmax: the casing's
    radial movement for a standing radial push of 1 N/m on the casing (complex, m per N/m; a
    push as cos(n psi) gives the real part of S exp(i n psi)). Shape 0 is taken with the
    cable keeping its angular momentum and the casing kept at the Earth's rate by the LIMs:
    S0 = 1 / (m_c w_b^2 - m_k (Ok^2 + 2 g / R)), w_b the cable's breathing rate."""
    rm = RingModes(bearing=dict(kind='spring', kb=1e9), lim=lim or dict(k=0.1, c=69.0), **ring)
    out = np.zeros(nmax + 1, dtype=complex)
    wb2 = 3 * rm.Oc**2 - 2 * rm.g / rm.R + rm.EA1 / (rm.mc * rm.R**2)
    out[0] = 1.0 / (rm.mc * wb2 - rm.mk * (rm.Ok**2 + 2 * rm.g / rm.R))
    for n in range(1, nmax + 1):
        out[n] = rm.standing(n)[2]
    return out


def cable_alone_breathing(radius=R_RING, v=V_CABLE, mc=M_CABLE, ea=EA_CABLE, gm=GM):
    """Check: the breathing period of the cable alone from the same equations (s)."""
    g = gm / radius**2
    T0 = mc * (v * v - g * radius)
    w2 = 3 * v * v / radius**2 - 2 * g / radius + (ea + T0) / (mc * radius**2)
    return 2 * math.pi / math.sqrt(w2)


if __name__ == '__main__':
    law_all = dict(kind='follow', k=3e4, gam=1.5, tau=3.0, lf=2e5, n_low=1)
    held_law = dict(kind='follow', k=3e4, gam=1.5, tau=3.0, lf=2e5, n_low=17, gam_low=1.0)
    cases = [
        ('spring bearing 1e4 alone', dict(bearing=dict(kind='spring', kb=1e4))),
        ('following law alone', dict(bearing=law_all)),
        ('law + lines, brake fixed to the ground', dict(bearing=law_all, lines=dict(k=1.0, c=240.0))),
        ('law + lines, no brake', dict(bearing=law_all, lines=dict(k=1.0, modes=16))),
        ('law + lines with the riding brake', dict(bearing=law_all, lines=dict(k=1.0, modes=16, c_ride=100.0))),
        ('held ring: law + lines + LIM hold', dict(bearing=held_law, lines=dict(k=2.0, modes=20, c_ride=100.0), lim=dict(k=0.1, c=69.0))),
    ]
    modes = (1, 2, 3, 4, 6, 8, 10, 12, 16, 20, 24, 32, 40)
    print('%-42s' % 'growth of each shape, 1/1000 s' + ''.join('%7d' % m for m in modes))
    for name, kw in cases:
        rm = RingModes(**kw)
        print('%-42s' % name + ''.join('%7.2f' % (1e3 * rm.growth(m)[0]) for m in modes))
    print('breathing period of the cable alone: %.2f s' % cable_alone_breathing())
