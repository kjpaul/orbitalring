#!/usr/bin/env python3
"""
Round 46: the fast lunar ring must not be able to send anything at the Earth.
Book: Orbital Ring Engineering, Volume I: Section 17.2 and Section 10.1 (a study; no default is changed, the book is not edited).
Run: python tools/round46_lunar_failure.py [part ...]
     parts: CHK A B C D E (default: all of these, in that order; each reads what the ones before it kept)
            CHK   the ephemeris and the integrator proved: two-body orbits, the Moon's escape velocity, the Jacobi constant,
                  the Moon's orbit against JPL Horizons, the librations, round 38 Part H's planar counts, the lunar field
            ARUN BRUN DRUN XRUN   the long runs of pieces for Parts A, B, D and the long follows (kept; the parts read them)
Environment: none of its own (ring_altitude.py's are read through tools/round38_lunar_rings.py for the ring sizing)

Brief: Vol_III/Claude_Code_instructions_round46_fast_lunar_ring_failure_2026-12-15.md.
Report: docs/round46_fast_lunar_ring_failure_2026-12.md.  Formulas: docs/round46_derivations_2026-12.md (U1 to U9).
Logs: runs/round46_logs/ (one text log and one json for each part; lookup_notes.md has every outside figure and its source).

Continues round 38 and uses its tool as it stands (body_ring for the sizing, the terrain and the gravity model, part H's
planar model of the Earth and the Moon for the check).  New here:
  the Moon's real orbit          the Sun, the Earth and the Moon as three point masses, started from the state that JPL Horizons
                                 gives for 15 December 2026 and worked forward by this tool; the Moon's equator tilted 1.543
                                 degrees to the ecliptic by Cassini's laws, turning at the mean rate (U1, U2)
  the pieces                     massless pieces under the three bodies in three dimensions, each with its own step that
                                 follows how hard it is being pulled (U3); what counts as meeting the Earth, passing through
                                 the space of the Earth's satellites and elevators, and being left in orbit (U4)
  the pieces that stay           the same with the Moon's uneven gravity (LP165P to degree 100, on a grid) and its terrain (U8)
Every outside constant is looked up (runs/round46_logs/lookup_notes.md).  Constants of the repository's own files are used
as they stand and named where they are used.
"""
import os as _os, sys as _sys
ROOT = _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))
_sys.path.insert(0, ROOT)
_sys.path.insert(0, _os.path.join(ROOT, 'tools'))
import json
import math
import os
import sys
import time
import warnings

import numpy as np
from scipy.integrate._ivp import dop853_coefficients as _dc

import round38_lunar_rings as r38

LOGS = os.path.join(ROOT, 'runs', 'round46_logs')
os.makedirs(LOGS, exist_ok=True)
trapz = getattr(np, 'trapezoid', None) or np.trapz

# ----------------------------------------------------------------------------------------------------------------------
# Looked-up constants (runs/round46_logs/lookup_notes.md has the pages).  SI units.
# ----------------------------------------------------------------------------------------------------------------------
GM_E = 398600.435436e9          # m3/s2, the Earth (JPL Horizons, body 399, DE441)
GM_M = 4902.800066e9            # m3/s2, the Moon (JPL Horizons, body 301)
GM_S = 132712440041.93938e9     # m3/s2, the Sun (JPL Horizons, body 10)
R_E = 6378137.0                 # m, the Earth's equatorial radius (JPL Horizons)
W_E = 7.292115e-5               # rad/s, the Earth's rotation (JPL Horizons)
R_M = 1737400.0                 # m, the Moon's radius (IAU, JPL Horizons; also round 38's R_MOON)
I_EQ = math.radians(1.543)      # the lunar equator to the ecliptic (looked up; round 38 has 1.54)
EPOCH_JD = 2461389.5            # 2026-Dec-15 00:00 TDB, the start of the ephemeris
KM = 1e3
# geocentric states in the ecliptic of J2000 at the epoch, km and km/s (JPL Horizons, geometric, DE441)
MOON0 = (3.368173978296776E+05, -2.162122899158957E+05, 3.420036292519697E+03, 4.913023043008888E-01, 8.416694620703393E-01, 8.625825666033826E-02)
SUN0 = (-1.887339558085847E+07, -1.460416256797366E+08, 9.280905162774026E+03, 3.003329585493579E+01, -3.695799635876661E+00, 1.124413997405593E-03)
# the same from Horizons at later dates, for the check of the ephemeris: JD, Moon, Sun
HORIZONS_LATER = (
    (2461754.5, (-6.504629170141832E+04, 3.588082347297758E+05, 1.245552505603635E+04), (-1.954425101749834E+07, -1.459489326242847E+08, 9.607915487423539E+03)),
    (2463215.5, (5.936171463491202E+03, -3.604390332275933E+05, 2.224918474551413E+04), (-1.961054425220358E+07, -1.459424919101723E+08, 1.095317039032280E+04)),
    (2465041.5, (-2.988330879502625E+05, -2.340419505268011E+05, 3.413138789331697E+04), (-2.034270927279231E+07, -1.458530425118615E+08, 1.290331970839202E+04)),
    (2468184.5, (-2.321680715438471E+05, -3.111929685890601E+05, -3.562244794826854E+04), (-7.586279875098856E+07, 1.316941265626995E+08, -1.326684363763034E+04)),
)
# The three tests (U4)
H_AIR = 120e3                               # m, "the Earth or its air": round 38's own 120 km above the surface [ASSUMED, as round 38]
R_HIT = R_E + H_AIR
R_GEO = (GM_E / W_E ** 2) ** (1.0 / 3.0)    # m, the geosynchronous radius, from the looked-up GM and rotation (42,164 km)
ALT_ELEV = 82000e3                          # m, the upper end of the elevator's tether (the book's Table 13.3: "To 82,000 km")
R_ELEV = R_E + ALT_ELEV
R_FAR = 3e9                                 # m from the Earth: beyond this a piece has left the Earth and the Moon (round 38's 3 million km)
DAY = 86400.0
YEAR = 365.25 * DAY
TNT = 4.184e9                               # J in a tonne of TNT (round 38's own)
# Moon's figures used for the ring come from round 38: r38.GM_MOON (LP165P), r38.R_MOON, r38.W_MOON


class Log:
    def __init__(self, name):
        self.path = os.path.join(LOGS, name)
        self.f = open(self.path, 'w', encoding='utf-8')
        self('%s   (tools/round46_lunar_failure.py, %s)' % (name, time.strftime('%Y-%m-%d %H:%M')))

    def __call__(self, s=''):
        print(s, flush=True)
        self.f.write(s + '\n'); self.f.flush()

    def close(self):
        self.f.close()


def jsave(obj, name):
    json.dump(obj, open(os.path.join(LOGS, name), 'w'), indent=1, default=float)


def jload(name, folder=None):
    return json.load(open(os.path.join(folder or LOGS, name)))


def dot(a, b):
    return np.einsum('ij,ij->i', a, b)


def norm(a):
    return np.sqrt(np.einsum('ij,ij->i', a, a))


# ----------------------------------------------------------------------------------------------------------------------
# THE EPHEMERIS (U1): the Sun, the Earth and the Moon as three point masses, started from Horizons' state at the epoch.
# Fixed 2 hour steps of the 8th-order Dormand-Prince formula (scipy's own table of coefficients).  Kept on the 2 hour
# nodes as position, velocity and acceleration of the Moon and of the Sun from the Earth's center, and read between
# the nodes with a quintic through both ends.
# ----------------------------------------------------------------------------------------------------------------------
_A8 = [np.array(_dc.A[i, :i]) for i in range(12)]
_B8 = np.array(_dc.B)


def _three_body_rhs(y):
    r = y[:9].reshape(3, 3); a = np.zeros((3, 3))
    gm = (GM_E, GM_M, GM_S)
    for i in range(3):
        for j in range(3):
            if i != j:
                d = r[j] - r[i]
                a[i] += gm[j] * d / (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]) ** 1.5
    return np.concatenate((y[9:], a.ravel()))


def _dop_step(f, y, h):
    K = []
    for i in range(12):
        yi = y.copy()
        for j in range(i):
            if _A8[i][j] != 0.0:
                yi = yi + (h * _A8[i][j]) * K[j]
        K.append(f(yi))
    out = y.copy()
    for i in range(12):
        if _B8[i] != 0.0:
            out = out + (h * _B8[i]) * K[i]
    return out


class Eph:
    """The Moon and the Sun from the Earth's center, t in seconds from the epoch (2026-Dec-15 00:00 TDB), meters, the
    ecliptic of J2000.  frame(t) gives the Moon's own axes: x to the mean Earth, z its north pole, y to 90 degrees east."""
    H = 7200.0

    def __init__(self, years=40):
        self.years = years
        path = os.path.join(LOGS, 'ephemeris_%dy.npz' % years)
        if not os.path.exists(path):
            self._build(path)
        z = np.load(path)
        self.T = z['T']; self.n = len(self.T)
        self.t_max = (self.n - 2) * self.H
        self.fit = {k: float(z[k]) for k in ('L0', 'L1', 'Om0', 'Om1')}
        self.basis = z['basis']                      # rows: e1, e2 (in the Earth's orbit plane), k (its pole)
        self.interp_err = float(z['interp_err'])
        self.omega = self.fit['L1']                  # rad/s, the Moon's turn (the mean motion of the run)
        self.has_sun = True

    def _build(self, path):
        t0 = time.time()
        n = int(round(self.years * YEAR / self.H)) + 3
        m = np.array(MOON0) * KM; s = np.array(SUN0) * KM
        r = np.array([[0, 0, 0], m[:3], s[:3]], float); v = np.array([[0, 0, 0], m[3:], s[3:]], float)
        gm = np.array([GM_E, GM_M, GM_S])
        r -= (gm[:, None] * r).sum(0) / gm.sum(); v -= (gm[:, None] * v).sum(0) / gm.sum()
        y = np.concatenate((r.ravel(), v.ravel()))
        T = np.zeros((n, 18)); err = 0.0
        for k in range(n):
            f = _three_body_rhs(y)
            rr = y[:9].reshape(3, 3); vv = y[9:].reshape(3, 3); aa = f[9:].reshape(3, 3)
            T[k, 0:3] = rr[1] - rr[0]; T[k, 3:6] = vv[1] - vv[0]; T[k, 6:9] = aa[1] - aa[0]
            T[k, 9:12] = rr[2] - rr[0]; T[k, 12:15] = vv[2] - vv[0]; T[k, 15:18] = aa[2] - aa[0]
            if k % 5000 == 2500:                                     # a check of the reading between nodes: a 1 hour step from the node
                self.T = T; self.n = n
                ym = _dop_step(_three_body_rhs, y, 0.5 * self.H)
                y1 = _dop_step(_three_body_rhs, ym, 0.5 * self.H)
                T[k + 1, 0:3] = y1[3:6] - y1[0:3]; T[k + 1, 3:6] = y1[12:15] - y1[9:12]
                f1 = _three_body_rhs(y1); T[k + 1, 6:9] = f1[12:15] - f1[9:12]
                T[k + 1, 9:12] = y1[6:9] - y1[0:3]; T[k + 1, 12:15] = y1[15:18] - y1[9:12]; T[k + 1, 15:18] = f1[15:18] - f1[9:12]
                mm, _ = self.bodies(np.array([(k + 0.5) * self.H]))
                err = max(err, float(np.linalg.norm(mm[0] - (ym[3:6] - ym[0:3]))))
            y = _dop_step(_three_body_rhs, y, self.H)
        # the Earth's orbit plane, the Moon's mean longitude and mean node in it (U2)
        hs = np.cross(T[:, 9:12], T[:, 12:15]).mean(0); k_ = hs / np.linalg.norm(hs)
        e1 = np.array([1.0, 0, 0]); e1 -= k_ * e1.dot(k_); e1 /= np.linalg.norm(e1); e2 = np.cross(k_, e1)
        tt = np.arange(n) * self.H
        lam = np.unwrap(np.arctan2(T[:, 0:3] @ e2, T[:, 0:3] @ e1))
        hm = np.cross(T[:, 0:3], T[:, 3:6])
        om = np.unwrap(np.arctan2(hm @ e1, -(hm @ e2)))
        L1, L0 = np.polyfit(tt, lam, 1); O1, O0 = np.polyfit(tt, om, 1)
        np.savez(path, T=T, L0=L0, L1=L1, Om0=O0, Om1=O1, basis=np.array([e1, e2, k_]), interp_err=err)
        print('ephemeris of %d years built in %.0f s' % (self.years, time.time() - t0), flush=True)

    def _w(self, t):
        u = np.asarray(t, float) / self.H
        i = np.clip(np.floor(u).astype(np.int64), 0, self.n - 2)
        x = u - i; x2 = x * x; x3 = x2 * x; x4 = x3 * x; x5 = x4 * x
        return i, x, x2, x3, x4, x5

    def bodies(self, t):
        i, x, x2, x3, x4, x5 = self._w(t)
        h = self.H
        A = self.T[i]; B = self.T[i + 1]
        w0 = (1 - 10 * x3 + 15 * x4 - 6 * x5)[:, None]; w5 = 1.0 - w0
        w1 = (h * (x - 6 * x3 + 8 * x4 - 3 * x5))[:, None]; w4 = (h * (-4 * x3 + 7 * x4 - 3 * x5))[:, None]
        w2 = (h * h * (0.5 * x2 - 1.5 * x3 + 1.5 * x4 - 0.5 * x5))[:, None]; w3 = (h * h * (0.5 * x3 - x4 + 0.5 * x5))[:, None]
        m = w0 * A[:, 0:3] + w1 * A[:, 3:6] + w2 * A[:, 6:9] + w3 * B[:, 6:9] + w4 * B[:, 3:6] + w5 * B[:, 0:3]
        s = w0 * A[:, 9:12] + w1 * A[:, 12:15] + w2 * A[:, 15:18] + w3 * B[:, 15:18] + w4 * B[:, 12:15] + w5 * B[:, 9:12]
        return m, s

    def _pv(self, t, c):
        i, x, x2, x3, x4, x5 = self._w(t)
        h = self.H
        A = self.T[i]; B = self.T[i + 1]
        w0 = (1 - 10 * x3 + 15 * x4 - 6 * x5)[:, None]; w5 = 1.0 - w0
        w1 = (h * (x - 6 * x3 + 8 * x4 - 3 * x5))[:, None]; w4 = (h * (-4 * x3 + 7 * x4 - 3 * x5))[:, None]
        w2 = (h * h * (0.5 * x2 - 1.5 * x3 + 1.5 * x4 - 0.5 * x5))[:, None]; w3 = (h * h * (0.5 * x3 - x4 + 0.5 * x5))[:, None]
        p = w0 * A[:, c:c + 3] + w1 * A[:, c + 3:c + 6] + w2 * A[:, c + 6:c + 9] + w3 * B[:, c + 6:c + 9] + w4 * B[:, c + 3:c + 6] + w5 * B[:, c:c + 3]
        d0 = ((-30 * x2 + 60 * x3 - 30 * x4) / h)[:, None]
        d1 = (1 - 18 * x2 + 32 * x3 - 15 * x4)[:, None]; d4 = (-12 * x2 + 28 * x3 - 15 * x4)[:, None]
        d2 = (h * (x - 4.5 * x2 + 6 * x3 - 2.5 * x4))[:, None]; d3 = (h * (1.5 * x2 - 4 * x3 + 2.5 * x4))[:, None]
        v = d0 * A[:, c:c + 3] + d1 * A[:, c + 3:c + 6] + d2 * A[:, c + 6:c + 9] + d3 * B[:, c + 6:c + 9] + d4 * B[:, c + 3:c + 6] - d0 * B[:, c:c + 3]
        return p, v

    def moon_pv(self, t):
        return self._pv(t, 0)

    def sun_pv(self, t):
        return self._pv(t, 9)

    def frame(self, t):
        t = np.asarray(t, float)
        Om = self.fit['Om0'] + self.fit['Om1'] * t
        F = self.fit['L0'] + self.fit['L1'] * t - Om
        cO, sO, cF, sF = np.cos(Om), np.sin(Om), np.cos(F), np.sin(F)
        cI, sI = math.cos(I_EQ), math.sin(I_EQ)
        o = np.zeros_like(cO)
        nv = np.stack((-cO, -sO, o), 1)                        # where the Moon's equator rises through the ecliptic
        z = np.stack((-sI * sO, sI * cO, o + cI), 1)           # the Moon's north pole (Cassini's laws)
        p = np.stack((cI * sO, -cI * cO, o + sI), 1)           # z x nv
        x = cF[:, None] * nv + sF[:, None] * p                 # to the mean Earth
        y = np.cross(z, x)
        Bm = self.basis
        return x @ Bm, y @ Bm, z @ Bm


class CircEph:
    """Round 38's planar model: the Moon on a circle about the Earth at a_moon, no Sun.  With omega_orbit = 0 the Moon
    stands still (two-body checks); spin is the turn of the Moon's own axes."""

    def __init__(self, a=None, n=None, spin=None):
        self.a = r38.A_MOON if a is None else a
        self.nrate = math.sqrt((GM_E + GM_M) / self.a ** 3) if n is None else n
        self.omega = self.nrate if spin is None else spin
        self.has_sun = False
        self.t_max = 1e30

    def bodies(self, t):
        t = np.asarray(t, float); o = np.zeros_like(t)
        return np.stack((self.a * np.cos(self.nrate * t), self.a * np.sin(self.nrate * t), o), 1), None

    def moon_pv(self, t):
        t = np.asarray(t, float); o = np.zeros_like(t)
        c, s = np.cos(self.nrate * t), np.sin(self.nrate * t)
        return np.stack((self.a * c, self.a * s, o), 1), np.stack((-self.a * self.nrate * s, self.a * self.nrate * c, o), 1)

    def frame(self, t):
        t = np.asarray(t, float); o = np.zeros_like(t)
        c, s = np.cos(self.omega * t), np.sin(self.omega * t)
        return np.stack((-c, -s, o), 1), np.stack((s, -c, o), 1), np.stack((o, o, o + 1.0), 1)


# ----------------------------------------------------------------------------------------------------------------------
# THE MOON'S UNEVEN GRAVITY ON A GRID (U8).  LP165P (round 38's own file and its own recursion) from degree 2 to n_max,
# as the three components of the pull in the Moon's axes and the potential, on a grid of height, latitude and longitude
# within lat_max degrees of the equator.  Read with straight-line interpolation in all three.
# ----------------------------------------------------------------------------------------------------------------------
class LunarField:
    def __init__(self, n_max=100, lat_max=20.0, step=0.5):
        self.n_max, self.lat_max, self.step = n_max, lat_max, step
        alt = np.concatenate((np.arange(-12e3, 120e3, 4e3), np.arange(120e3, 400e3, 10e3), np.arange(400e3, 1000e3, 30e3)))
        top = [1000e3 + R_M]
        while top[-1] < R_M + 12000e3:
            top.append(top[-1] * 1.06)
        self.rl = np.concatenate((alt + R_M, np.array(top)))
        self.r_top = float(self.rl[-1])
        self.lat = np.arange(-lat_max, lat_max + 1e-9, step); self.lon = np.arange(0.0, 360.0 + 1e-9, step)
        path = os.path.join(LOGS, 'lunar_field_n%d_lat%g_step%g.npy' % (n_max, lat_max, step))
        if not os.path.exists(path):
            self._build(path)
        self.G = np.load(path)
        self.G2 = self.G.reshape(-1, 4)
        self.outside = 0

    def _legendre(self, phi):
        """Fully normalised functions P[n, m] and their derivative with latitude, by round 38's recursion and its own
        derivative, at the latitudes phi (radians).  Shapes (N+1, N+1, len(phi))."""
        N = self.n_max
        t, u = np.sin(phi), np.cos(phi)
        P = np.zeros((N + 1, N + 1, len(phi))); D = np.zeros_like(P)
        Pmm = np.ones_like(t); Dmm = np.zeros_like(t)
        for m in range(0, N + 1):
            if m == 1:
                Dmm = math.sqrt(3.0) * (-t); Pmm = math.sqrt(3.0) * u
            elif m > 1:
                c = math.sqrt((2 * m + 1) / (2.0 * m))
                Dmm = c * (-t * Pmm + u * Dmm); Pmm = c * u * Pmm
            P2 = np.zeros_like(t); D2 = np.zeros_like(t); P1 = Pmm; D1 = Dmm
            for n in range(m, N + 1):
                if n == m:
                    Pn, Dn = Pmm, Dmm
                else:
                    a = math.sqrt((4.0 * n * n - 1) / (n * n - m * m))
                    b = math.sqrt(((n - 1.0) ** 2 - m * m) / (4.0 * (n - 1) ** 2 - 1)) if n - 1 > m else 0.0
                    Pn = a * (t * P1 - b * P2); Dn = a * (u * P1 + t * D1 - b * D2)
                    P2, P1, D2, D1 = P1, Pn, D1, Dn
                P[n, m] = Pn; D[n, m] = Dn
        return P, D

    def _build(self, path):
        t0 = time.time()
        Gm = r38.gravity_model()
        N = self.n_max
        C = Gm['C'][:N + 1, :N + 1].copy(); S = Gm['S'][:N + 1, :N + 1].copy()
        C[:2] = 0.0; S[:2] = 0.0
        phi = np.radians(self.lat); lam = np.radians(self.lon)
        P, D = self._legendre(phi)
        q = Gm['R'] / self.rl
        nn = np.arange(N + 1)
        Q = q[:, None] ** nn[None, :]                                     # (nr, N+1)
        Q1 = Q * (nn + 1)[None, :]
        mm = np.arange(N + 1)
        cm = np.cos(mm[:, None] * lam[None, :]); sm = np.sin(mm[:, None] * lam[None, :])
        G = np.zeros((len(self.rl), len(self.lat), len(self.lon), 4), np.float32)
        gr = Gm['GM'] / self.rl; gr2 = Gm['GM'] / self.rl ** 2
        cl, sl = np.cos(lam), np.sin(lam)
        for j in range(len(phi)):
            Pc = P[:, :, j] * C; Ps = P[:, :, j] * S; Dc = D[:, :, j] * C; Ds = D[:, :, j] * S
            T = (Q @ Pc) @ cm + (Q @ Ps) @ sm                               # (nr, nlon)
            ar = -((Q1 @ Pc) @ cm + (Q1 @ Ps) @ sm) * gr2[:, None]
            ap = ((Q @ Dc) @ cm + (Q @ Ds) @ sm) * gr2[:, None]
            al = ((Q @ Ps) @ (mm[:, None] * cm) - (Q @ Pc) @ (mm[:, None] * sm)) * gr2[:, None] / math.cos(phi[j])
            cp, sp = math.cos(phi[j]), math.sin(phi[j])
            G[:, j, :, 0] = ar * (cp * cl) + ap * (-sp * cl) + al * (-sl)
            G[:, j, :, 1] = ar * (cp * sl) + ap * (-sp * sl) + al * cl
            G[:, j, :, 2] = ar * sp + ap * cp
            G[:, j, :, 3] = T * gr[:, None]
        np.save(path, G)
        print('lunar field grid built in %.0f s (%.0f MB)' % (time.time() - t0, G.nbytes / 1e6), flush=True)

    def read(self, db):
        """Pull (m/s2, the Moon's axes) and potential (m2/s2) of the uneven part at the positions db (N, 3) in the Moon's
        axes.  Outside the grid (above its top, below its bottom or beyond its latitudes) it is zero."""
        r = np.sqrt(np.einsum('ij,ij->i', db, db))
        y = (np.arcsin(np.minimum(1.0, np.maximum(-1.0, db[:, 2] / r))) * (180.0 / math.pi) + self.lat_max) / self.step
        x = (np.arctan2(db[:, 1], db[:, 0]) * (180.0 / math.pi) % 360.0) / self.step
        nlat = len(self.lat); nlon = len(self.lon); nr = len(self.rl)
        ok = (r < self.rl[-1]) & (r > self.rl[0]) & (y > 0.0) & (y < nlat - 1.0)
        full = bool(ok.all())
        if not full:
            self.outside += int(np.sum((r < R_M + 1000e3) & ~((y > 0.0) & (y < nlat - 1.0))))
            if not ok.any():
                return np.zeros((len(r), 4))
            r = r[ok]; y = y[ok]; x = x[ok]
        ir = np.minimum(np.maximum(np.searchsorted(self.rl, r) - 1, 0), nr - 2)
        r0 = self.rl[ir]
        fr = ((r - r0) / (self.rl[ir + 1] - r0))[:, None]
        il = np.minimum(y.astype(np.int64), nlat - 2); fl = (y - il)[:, None]
        io = np.minimum(x.astype(np.int64), nlon - 2); fo = (x - io)[:, None]
        G = self.G2
        nll = nlat * nlon
        k0 = (ir * nlat + il) * nlon + io
        go = 1.0 - fo
        c00 = G[k0] * go + G[k0 + 1] * fo
        c01 = G[k0 + nlon] * go + G[k0 + nlon + 1] * fo
        k0 = k0 + nll
        c10 = G[k0] * go + G[k0 + 1] * fo
        c11 = G[k0 + nlon] * go + G[k0 + nlon + 1] * fo
        gl = 1.0 - fl
        val = (c00 * gl + c01 * fl) * (1.0 - fr) + (c10 * gl + c11 * fl) * fr
        if full:
            return val
        out = np.zeros((len(ok), 4))
        out[ok] = val
        return out


_FIELD = None


def lunar_field():
    global _FIELD
    if _FIELD is None:
        _FIELD = LunarField()
    return _FIELD


# ----------------------------------------------------------------------------------------------------------------------
# THE PIECES (U3, U4).  Each piece has its own clock: the step is ds times the time in which the pulls on it would turn
# it through one radian, 1 / sqrt(sum of GM / distance^3).  Fixed ds, the 8th-order Dormand-Prince formula.
# ----------------------------------------------------------------------------------------------------------------------
RUNNING, EARTH, MOON, AWAY, E_ORBIT, M_ORBIT, LEFT_MOON = 0, 1, 2, 3, 4, 5, 6
NEAR_E = 1.5e8       # m: inside this the Earth rules a piece's path over one step, and its low point is read from the two-body formula
NEAR_M = 2.0e7       # m: the same for the Moon
HILL_M = 7.0e7       # m: a piece nearer the Moon than this at the end of its time is counted as being at the Moon (L1 is 54,000 to 61,000 km out, L2 60,000 to 68,000)
FATE = {EARTH: 'meets the Earth', MOON: 'falls on the Moon', AWAY: 'leaves the Earth and the Moon', E_ORBIT: 'in orbit around the Earth',
        M_ORBIT: 'in orbit around the Moon', LEFT_MOON: 'leaves the Moon'}


def _peri(x, v, gm):
    """Two-body low point of the path through (x, v) about a body of gm."""
    r = norm(x); e_ = 0.5 * dot(v, v) - gm / r
    hv = np.cross(x, v); h2 = dot(hv, hv)
    ecc = np.sqrt(np.maximum(1.0 + 2.0 * e_ * h2 / gm ** 2, 0.0))
    return h2 / gm / (1.0 + ecc)


def fly(eph, t0, x0, v0, t_follow, ds=0.1, gm=(GM_E, GM_M, GM_S), indirect=True, field=None, terrain=False, far=R_FAR, moon_far=None,
        r_hit=R_HIT, r_moon=R_M, tau_cap=4.0e5, max_steps=4_000_000, verbose=None, sub=16):
    """Follows massless pieces from the geocentric states (x0, v0) at the times t0 for t_follow seconds each.
    Returns arrays over the pieces: fate, t (seconds after its start), rmin_e and t_rmin (nearest to the Earth's center),
    rmax_m (furthest from the Moon), n_peri (low points passed about the Earth), v_end (the speed 120 km above the Earth
    for one that meets it; the speed past the ground for one that falls on the Moon; the speed left for one that leaves),
    xf, vf, tf (the last state), and for a fall on the Moon with the terrain: lat, lon, ang (degrees below level).
    tau_cap: no step is longer than ds x tau_cap seconds, so that the Moon's monthly pull on the Earth is followed
    also by a piece that is far from both."""
    gE, gM, gS = gm
    cap2 = 1.0 / tau_cap ** 2
    sun = bool(gS) and getattr(eph, 'has_sun', False)
    N = len(x0)
    t0 = np.zeros(N) + np.asarray(t0, float)
    t_end = t0 + t_follow
    R = dict(fate=np.zeros(N, np.int8), t=np.zeros(N), rmin_e=np.full(N, np.inf), t_rmin=np.zeros(N), rmax_m=np.zeros(N), n_peri=np.zeros(N, np.int32),
             v_end=np.zeros(N), xf=np.zeros((N, 3)), vf=np.zeros((N, 3)), tf=np.zeros(N), lat=np.full(N, np.nan), lon=np.full(N, np.nan), ang=np.full(N, np.nan),
             steps=np.zeros(N, np.int64), rmin_m=np.full(N, np.inf))
    idx = np.arange(N)
    x = np.array(x0, float); v = np.array(v0, float); t = t0.copy()
    om = eph.omega

    def rhs(x, v, t):
        m, s = eph.bodies(t)
        d = x - m
        iM3 = dot(d, d) ** -1.5
        a = -(gM * iM3)[:, None] * d
        w2 = gM * iM3 + cap2
        if gE:
            iE3 = dot(x, x) ** -1.5
            a -= (gE * iE3)[:, None] * x
            w2 = w2 + gE * iE3
        if indirect:
            a -= (gM * dot(m, m) ** -1.5)[:, None] * m
        if sun:
            e = x - s
            iS3 = dot(e, e) ** -1.5
            a -= (gS * iS3)[:, None] * e + (gS * dot(s, s) ** -1.5)[:, None] * s
            w2 = w2 + gS * iS3
        if field is not None:
            near = iM3 > field.r_top ** -3
            if near.any():
                X, Y, Z = eph.frame(t[near]); dn = d[near]
                ab = field.read(np.stack((dot(dn, X), dot(dn, Y), dot(dn, Z)), 1))
                a[near] += ab[:, 0:1] * X + ab[:, 1:2] * Y + ab[:, 2:3] * Z
        g = w2 ** -0.5
        return g[:, None] * v, g[:, None] * a, g

    m, md = eph.moon_pv(t)
    d = x - m; w = v - md
    rvE = dot(x, v); rvM = dot(d, w)
    rmin = norm(x); tmin = t.copy(); rmaxM = norm(d); rminM = rmaxM.copy(); nper = np.zeros(N, np.int32); nst = np.zeros(N, np.int64)
    d_prev = d; w_prev = w; t_prev = t.copy()
    step = 0; t_wall = time.time()
    while len(idx):
        step += 1
        Kx, Kv, Kt = [], [], []
        for i in range(12):
            xi, vi, ti = x, v, t
            if i:
                A = _A8[i]
                sx = 0.0; sv = 0.0; st = 0.0
                for j in range(i):
                    if A[j] != 0.0:
                        sx = sx + A[j] * Kx[j]; sv = sv + A[j] * Kv[j]; st = st + A[j] * Kt[j]
                xi = x + ds * sx; vi = v + ds * sv; ti = t + ds * st
            kx, kv, kt = rhs(xi, vi, ti)
            Kx.append(kx); Kv.append(kv); Kt.append(kt)
        g_prev = Kt[0]
        sx = 0.0; sv = 0.0; st = 0.0
        for i in range(12):
            if _B8[i] != 0.0:
                sx = sx + _B8[i] * Kx[i]; sv = sv + _B8[i] * Kv[i]; st = st + _B8[i] * Kt[i]
        x = x + ds * sx; v = v + ds * sv; t = t + ds * st
        nst += 1
        m, md = eph.moon_pv(t)
        d = x - m; w = v - md
        rE = norm(x); rM = norm(d)
        rvE_new = dot(x, v); rvM_new = dot(d, w)
        fate = np.zeros(len(idx), np.int8); vend = np.zeros(len(idx))
        # the Earth
        if gE:
            pe = (rvE < 0) & (rvE_new >= 0)
            nper[pe] += 1
            pe &= rE < NEAR_E                      # the two-body low point is used only where the Earth rules the path
            lo = rE.copy()
            if pe.any():
                lo[pe] = np.minimum(lo[pe], _peri(x[pe], v[pe], gE))
            better = lo < rmin
            rmin = np.where(better, lo, rmin); tmin = np.where(better, t, tmin)
            hit = lo < r_hit
            if hit.any():
                fate[hit] = EARTH
                vend[hit] = np.sqrt(np.maximum(dot(v[hit], v[hit]) - 2 * gE / rE[hit] + 2 * gE / r_hit, 0.0))
            gone = (rE > far) & (fate == 0)
            if gone.any():
                fate[gone] = AWAY
                vend[gone] = np.sqrt(np.maximum(dot(v[gone], v[gone]) - 2 * (gE + gM) / rE[gone], 0.0))
        # the Moon
        rmaxM = np.maximum(rmaxM, rM)
        pm = (rvM < 0) & (rvM_new >= 0) & (rM < NEAR_M)      # and the same for the Moon
        loM = rM.copy()
        if pm.any():
            loM[pm] = np.minimum(loM[pm], _peri(d[pm], w[pm], gM))
        rminM = np.minimum(rminM, loM)
        imp = None
        if terrain:
            cand = (np.minimum(np.minimum(norm(d_prev), rM), loM) < R_M + 25e3) & (fate == 0)
            if cand.any():
                imp = _terrain_pass(eph, d_prev[cand], (g_prev[cand])[:, None] * w_prev[cand], t_prev[cand], d[cand], (Kt_end(rhs, x, v, t, cand))[:, None] * w[cand], t[cand], w_prev[cand], w[cand], ds, sub)
                hitm = np.zeros(len(idx), bool); hitm[np.where(cand)[0][imp['hit']]] = True
                fate[hitm] = MOON
        else:
            hitm = (loM < r_moon) & (fate == 0)
            if hitm.any():
                fate[hitm] = MOON
                vend[hitm] = np.sqrt(np.maximum(dot(w[hitm], w[hitm]) - 2 * gM / rM[hitm] + 2 * gM / r_moon, 0.0))
        if moon_far is not None:
            lm = (rM > moon_far) & (fate == 0)
            fate[lm] = LEFT_MOON
        # the end of the time
        late = (t >= t_end) & (fate == 0)
        if late.any() or step >= max_steps:
            if step >= max_steps:
                late = fate == 0
            bound_m = rM < HILL_M                  # at the end of the time: inside the Moon's own space, or not
            fate[late & bound_m] = M_ORBIT
            fate[late & ~bound_m] = E_ORBIT
        done = fate != 0
        if done.any():
            k = idx[done]
            R['fate'][k] = fate[done]; R['t'][k] = t[done] - t0[k]; R['rmin_e'][k] = rmin[done]; R['t_rmin'][k] = tmin[done] - t0[k]
            R['rmax_m'][k] = rmaxM[done]; R['rmin_m'][k] = rminM[done]; R['n_peri'][k] = nper[done]; R['v_end'][k] = vend[done]
            R['xf'][k] = x[done]; R['vf'][k] = v[done]; R['tf'][k] = t[done]; R['steps'][k] = nst[done]
            if imp is not None and imp['hit'].any():
                kk = idx[np.where(cand)[0][imp['hit']]]
                R['lat'][kk] = imp['lat']; R['lon'][kk] = imp['lon']; R['ang'][kk] = imp['ang']; R['v_end'][kk] = imp['v']; R['t'][kk] = imp['t'] - t0[kk]
            keep = ~done
            idx = idx[keep]; x = x[keep]; v = v[keep]; t = t[keep]; d = d[keep]; w = w[keep]
            rvE_new = rvE_new[keep]; rvM_new = rvM_new[keep]; rmin = rmin[keep]; tmin = tmin[keep]; rmaxM = rmaxM[keep]; rminM = rminM[keep]
            nper = nper[keep]; nst = nst[keep]; t_end = t_end[keep]
        rvE, rvM = rvE_new, rvM_new
        d_prev, w_prev, t_prev = d, w, t.copy()
        if verbose and step % verbose == 0:
            print('   step %d: %d of %d still followed, %.0f s' % (step, len(idx), N, time.time() - t_wall), flush=True)
    return R


def Kt_end(rhs, x, v, t, cand):
    """dt/ds at the end of the step for the candidates (for the reading of the path inside the step)."""
    return rhs(x[cand], v[cand], t[cand])[2]


def _terrain_pass(eph, d0, dp0, t0, d1, dp1, t1, w0, w1, ds, sub):
    """The path of low pieces inside one step, from the Moon's center: a cubic through both ends, read at `sub` points
    and set against the terrain (round 38's own grid from the laser altimeter).  Returns which of them met the ground,
    and where, when, how fast past the ground and at what angle below level."""
    n = len(d0)
    tau = (np.arange(1, sub + 1) / sub)[None, :, None]
    h00 = 2 * tau ** 3 - 3 * tau ** 2 + 1; h10 = tau ** 3 - 2 * tau ** 2 + tau; h01 = -2 * tau ** 3 + 3 * tau ** 2; h11 = tau ** 3 - tau ** 2
    P = h00 * d0[:, None, :] + h10 * ds * dp0[:, None, :] + h01 * d1[:, None, :] + h11 * ds * dp1[:, None, :]          # (n, sub, 3)
    tt = t0[:, None] + tau[:, :, 0] * (t1 - t0)[:, None]
    X, Y, Z = eph.frame(tt.ravel())
    Pf = P.reshape(-1, 3)
    r = norm(Pf)
    lat = np.degrees(np.arcsin(np.clip(dot(Pf, Z) / r, -1, 1))); lon = np.degrees(np.arctan2(dot(Pf, Y), dot(Pf, X))) % 360.0
    alt = (r - R_M - r38.height(lat, lon)).reshape(n, sub)
    below = alt < 0
    hit = below.any(1)
    out = dict(hit=hit)
    if hit.any():
        k = below[hit].argmax(1); rows = np.where(hit)[0]
        f = (k + 1) / sub
        W = w0[rows] * (1 - f)[:, None] + w1[rows] * f[:, None]
        Ph = P[rows, k]; rr = norm(Ph)
        Zh = Z.reshape(n, sub, 3)[rows, k]
        Wrel = W - eph.omega * np.cross(Zh, Ph)
        sp = norm(Wrel)
        out.update(lat=lat.reshape(n, sub)[rows, k], lon=lon.reshape(n, sub)[rows, k], t=tt[rows, k], v=sp,
                   ang=np.degrees(np.arcsin(np.clip(-dot(Ph, Wrel) / (rr * sp), -1, 1))))
    return out


def fly_moon(eph, t0, d0, w0, t_follow, ds=0.05, gm=(GM_E, GM_M, GM_S), field=None, terrain=True, moon_far=1.0e8, tau_cap=4.0e5, max_steps=4_000_000, verbose=None, sub=16,
             r_moon=R_M):
    """Pieces that stay at the Moon (U8), followed from the Moon's center: d0, w0 are position and velocity from the Moon's
    center in axes that do not turn.  The Moon pulls as a point and through `field` (its uneven part on the grid); the
    Earth and the Sun pull by their tides, read from the ephemeris once a step and carried through the step.  With
    `terrain` a piece is down when its path meets the ground of round 38's terrain grid; without, the sphere r_moon.
    Returns arrays: fate (MOON, M_ORBIT at the end of the time, LEFT_MOON beyond moon_far), t, low and high (lowest and
    highest distance from the center), latmax (degrees from the equator), lat, lon, ang, v_end, df, wf, tf."""
    gE, gM, gS = gm
    sun = bool(gS) and getattr(eph, 'has_sun', False)
    cap2 = 1.0 / tau_cap ** 2
    N = len(d0)
    t0 = np.zeros(N) + np.asarray(t0, float)
    t_end = t0 + t_follow
    R = dict(fate=np.zeros(N, np.int8), t=np.zeros(N), low=np.zeros(N), high=np.zeros(N), latmax=np.zeros(N), v_end=np.zeros(N), df=np.zeros((N, 3)), wf=np.zeros((N, 3)), tf=np.zeros(N),
             lat=np.full(N, np.nan), lon=np.full(N, np.nan), ang=np.full(N, np.nan), steps=np.zeros(N, np.int64))
    idx = np.arange(N)
    d = np.array(d0, float); w = np.array(w0, float); t = t0.copy()
    om = eph.omega
    low = norm(d); high = low.copy(); latmax = np.zeros(N); nst = np.zeros(N, np.int64)
    rv = dot(d, w)
    C = {}

    def start(t):
        m, md = eph.moon_pv(t)
        C['t'] = t
        C['e'] = -m; C['ev'] = -md
        acc = -((gE + gM) * dot(m, m) ** -1.5)[:, None] * m
        if sun:
            s, sd = eph.sun_pv(t)
            q = m - s
            acc = acc - gS * ((dot(q, q) ** -1.5)[:, None] * q + (dot(s, s) ** -1.5)[:, None] * s)
            C['s'] = s - m; C['sv'] = sd - md
        C['ea'] = -acc
        C['X'], C['Y'], C['Z'] = eph.frame(t)

    def rhs(d, w, t):
        dt = (t - C['t'])[:, None]
        i3 = dot(d, d) ** -1.5
        a = -(gM * i3)[:, None] * d
        w2 = gM * i3 + cap2
        if gE:
            e = C['e'] + dt * (C['ev'] + 0.5 * dt * C['ea'])
            de = e - d
            j3 = dot(de, de) ** -1.5
            a += gE * (j3[:, None] * de - (dot(e, e) ** -1.5)[:, None] * e)
            w2 = w2 + gE * j3
        if sun:
            s = C['s'] + dt * C['sv']
            dsn = s - d
            a += gS * ((dot(dsn, dsn) ** -1.5)[:, None] * dsn - (dot(s, s) ** -1.5)[:, None] * s)
        if field is not None:
            dl = om * dt
            X = C['X'] + dl * C['Y']; Y = C['Y'] - dl * C['X']; Z = C['Z']
            ab = field.read(np.stack((dot(d, X), dot(d, Y), dot(d, Z)), 1))
            a += ab[:, 0:1] * X + ab[:, 1:2] * Y + ab[:, 2:3] * Z
        g = w2 ** -0.5
        return g[:, None] * w, g[:, None] * a, g

    step = 0; t_wall = time.time()
    while len(idx):
        step += 1
        start(t)
        Kx, Kv, Kt = [], [], []
        for i in range(12):
            xi, vi, ti = d, w, t
            if i:
                A = _A8[i]
                sx = 0.0; sv = 0.0; st = 0.0
                for j in range(i):
                    if A[j] != 0.0:
                        sx = sx + A[j] * Kx[j]; sv = sv + A[j] * Kv[j]; st = st + A[j] * Kt[j]
                xi = d + ds * sx; vi = w + ds * sv; ti = t + ds * st
            kx, kv, kt = rhs(xi, vi, ti)
            Kx.append(kx); Kv.append(kv); Kt.append(kt)
        sx = 0.0; sv = 0.0; st = 0.0
        for i in range(12):
            if _B8[i] != 0.0:
                sx = sx + _B8[i] * Kx[i]; sv = sv + _B8[i] * Kv[i]; st = st + _B8[i] * Kt[i]
        d1 = d + ds * sx; w1 = w + ds * sv; t1 = t + ds * st
        nst += 1
        rho = norm(d1); rv1 = dot(d1, w1)
        lo = rho.copy()
        pm = (rv < 0) & (rv1 >= 0)
        if pm.any():
            lo[pm] = np.minimum(lo[pm], _peri(d1[pm], w1[pm], gM))
        fate = np.zeros(len(idx), np.int8); vend = np.zeros(len(idx)); imp = None
        if terrain:
            cand = np.minimum(np.minimum(norm(d), rho), lo) < R_M + 25e3
            if cand.any():
                # dt/ds at the end of the step, for the cubic through the step: the Moon's pull sets it this low down
                gend = (gM * rho[cand] ** -3 + cap2) ** -0.5
                imp = _terrain_pass(eph, d[cand], Kt[0][cand][:, None] * w[cand], t[cand], d1[cand], gend[:, None] * w1[cand], t1[cand], w[cand], w1[cand], ds, sub)
                hitm = np.zeros(len(idx), bool); hitm[np.where(cand)[0][imp['hit']]] = True
                fate[hitm] = MOON
        else:
            hitm = lo < r_moon
            fate[hitm] = MOON
            vend[hitm] = np.sqrt(np.maximum(dot(w1[hitm], w1[hitm]) - 2 * gM / rho[hitm] + 2 * gM / r_moon, 0.0))
        low = np.minimum(low, lo); high = np.maximum(high, rho)
        latmax = np.maximum(latmax, np.degrees(np.arcsin(np.clip(np.abs(dot(d1, C['Z'])) / rho, 0, 1))))
        gone = (rho > moon_far) & (fate == 0)
        fate[gone] = LEFT_MOON
        late = ((t1 >= t_end) | (step >= max_steps)) & (fate == 0)
        fate[late] = M_ORBIT
        d, w, t, rv = d1, w1, t1, rv1
        done = fate != 0
        if done.any():
            k = idx[done]
            R['fate'][k] = fate[done]; R['t'][k] = t[done] - t0[k]; R['low'][k] = low[done]; R['high'][k] = high[done]; R['latmax'][k] = latmax[done]; R['v_end'][k] = vend[done]
            R['df'][k] = d[done]; R['wf'][k] = w[done]; R['tf'][k] = t[done]; R['steps'][k] = nst[done]
            if imp is not None and imp['hit'].any():
                kk = idx[np.where(cand)[0][imp['hit']]]
                R['lat'][kk] = imp['lat']; R['lon'][kk] = imp['lon']; R['ang'][kk] = imp['ang']; R['v_end'][kk] = imp['v']; R['t'][kk] = imp['t'] - t0[kk]
            keep = ~done
            idx = idx[keep]; d = d[keep]; w = w[keep]; t = t[keep]; rv = rv[keep]; low = low[keep]; high = high[keep]; latmax = latmax[keep]; nst = nst[keep]; t_end = t_end[keep]
        if verbose and step % verbose == 0:
            print('   step %d: %d of %d still up, %.0f s' % (step, len(idx), N, time.time() - t_wall), flush=True)
    return R


def elements_moon(d, w):
    """Two-body low point, high point (from the Moon's center, m) and tilt to the given axis of pieces about the Moon."""
    r = norm(d); en = 0.5 * dot(w, w) - GM_M / r
    hv = np.cross(d, w); h2 = dot(hv, hv)
    ecc = np.sqrt(np.maximum(1.0 + 2.0 * en * h2 / GM_M ** 2, 0.0))
    a = -GM_M / (2 * en)
    return a * (1 - ecc), a * (1 + ecc), hv / np.sqrt(h2)[:, None]


# ----------------------------------------------------------------------------------------------------------------------
# A ring on the Moon and what is let go from it (U5)
# ----------------------------------------------------------------------------------------------------------------------
def ring_points(pole_lat, pole_lon, n, offset=0.0):
    """Unit vectors in the Moon's axes of n points around the great circle with the given pole (degrees), and the unit
    vectors along the circle in the sense that is the Moon's own turn when the pole is the north pole."""
    pl, po = math.radians(pole_lat), math.radians(pole_lon)
    p = np.array([math.cos(pl) * math.cos(po), math.cos(pl) * math.sin(po), math.sin(pl)])
    a = np.array([-math.sin(po), math.cos(po), 0.0]) if abs(pole_lat) < 89.999 else np.array([1.0, 0.0, 0.0])
    a -= p * a.dot(p); a /= np.linalg.norm(a)
    b = np.cross(p, a)
    s = (np.arange(n) + offset) * 2 * math.pi / n
    P = np.outer(np.cos(s), a) + np.outer(np.sin(s), b)
    return p, P, np.cross(p[None, :], P), np.degrees(s)


def release(eph, t0, pole_lat, pole_lon, radius, speed, sense=-1, n=360, tilt=0.0, corot='plane', offset=0.0):
    """Geocentric states of n pieces let go at the time t0 around the ring of the given pole and radius, each moving at
    `speed` along the ring (sense -1 against the turn named in ring_points), turned out of the ring's plane by `tilt`
    degrees toward the pole.  corot 'plane': the ring's plane turns with the Moon, and a cable in it has that part of
    the Moon's turn that is across the plane.  corot 'full': the thing let go rode the casing, which turns with the Moon."""
    p, P, Tn, sdeg = ring_points(pole_lat, pole_lon, n, offset)
    tt = np.zeros(n) + t0
    X, Y, Z = eph.frame(tt)
    m, md = eph.moon_pv(tt)

    def to_space(B):
        return B[:, 0:1] * X + B[:, 1:2] * Y + B[:, 2:3] * Z
    Pi = to_space(P); Ti = to_space(Tn); pi_ = to_space(np.tile(p, (n, 1)))
    ti = math.radians(tilt)
    speed = np.zeros(n) + speed
    vel = (speed * sense * math.cos(ti))[:, None] * Ti + (speed * math.sin(ti))[:, None] * pi_
    co = eph.omega * np.cross(Z, radius * Pi)
    if corot == 'plane':
        vel = vel + dot(co, pi_)[:, None] * pi_
    elif corot == 'full':
        vel = vel + co
    lat = np.degrees(np.arcsin(np.clip(P[:, 2], -1, 1))); lon = np.degrees(np.arctan2(P[:, 1], P[:, 0])) % 360.0
    return m + radius * Pi, md + vel, dict(s=sdeg, lat=lat, lon=lon, d=radius * Pi, w=vel)


def sub_earth(eph, t):
    """Where the Earth stands over the Moon (degrees east and north in the Moon's axes), and its distance (m)."""
    t = np.atleast_1d(np.asarray(t, float))
    m, _ = eph.moon_pv(t)
    X, Y, Z = eph.frame(t)
    e = -m / norm(m)[:, None]
    return np.degrees(np.arctan2(dot(e, Y), dot(e, X))), np.degrees(np.arcsin(dot(e, Z))), norm(m)


_EPH = {}


def ephemeris(years=40):
    if years not in _EPH:
        _EPH[years] = Eph(years)
    return _EPH[years]


def count(R, sel=None):
    """The three tests of the brief over a set of pieces (U4): how many meet the Earth or its air, how many pass inside
    the geosynchronous distance and inside the elevators' height, how many are left in orbit around the Earth."""
    f = R['fate'] if sel is None else R['fate'][sel]; rm = R['rmin_e'] if sel is None else R['rmin_e'][sel]
    return dict(n=int(len(f)), earth=int(np.sum(f == EARTH)), geo=int(np.sum(rm < R_GEO)), elev=int(np.sum(rm < R_ELEV)), orbit=int(np.sum(f == E_ORBIT)),
                moon=int(np.sum(f == MOON)), away=int(np.sum(f == AWAY)), m_orbit=int(np.sum(f == M_ORBIT)), left=int(np.sum(f == LEFT_MOON)))


PARTS = {}


def main():
    todo = [a.upper() for a in sys.argv[1:]] or [p for p in PARTS if len(p) <= 3 and not p.endswith('RUN')]
    for name in todo:
        if name not in PARTS:
            raise SystemExit('no part %s; parts: %s' % (name, ' '.join(PARTS)))
        t0 = time.time()
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            PARTS[name]()
        print('part %s done in %.0f s' % (name, time.time() - t0), flush=True)


# ----------------------------------------------------------------------------------------------------------------------
# CHK: the ephemeris and the integrator proved before they are used
# ----------------------------------------------------------------------------------------------------------------------
def _jd(cal):
    """Julian day of a Horizons date like 2027-Jan-01 00:00 (Gregorian)."""
    mon = dict(Jan=1, Feb=2, Mar=3, Apr=4, May=5, Jun=6, Jul=7, Aug=8, Sep=9, Oct=10, Nov=11, Dec=12)
    d, hm = cal.strip().split(' ')
    y, mo, da = d.split('-'); y = int(y); mo = mon[mo]; da = int(da)
    h, mi = hm.split(':')
    a = (14 - mo) // 12; yy = y + 4800 - a; mm = mo + 12 * a - 3
    jdn = da + (153 * mm + 2) // 5 + 365 * yy + yy // 4 - yy // 100 + yy // 400 - 32045
    return jdn - 0.5 + (int(h) + int(mi) / 60.0) / 24.0


def horizons_librations():
    """The sub-Earth point on the Moon from JPL Horizons (kept in runs/round46_logs/lookups): t (s), east longitude, latitude."""
    out = []
    for name in ('horizons_moon_libration_2027.txt', 'horizons_moon_libration_2036.txt'):
        p = os.path.join(LOGS, 'lookups', name)
        if not os.path.exists(p):
            continue
        on = False
        for ln in open(p, encoding='utf-8'):
            if ln.startswith('$$SOE'):
                on = True; continue
            if ln.startswith('$$EOE'):
                on = False
            if on:
                q = [s.strip() for s in ln.split(',')]
                out.append(((_jd(q[0]) - EPOCH_JD) * DAY, float(q[3]), float(q[4])))
    return np.array(out)


def jacobi(eph, x, v, t, gE, gM):
    """E - n Lz about the common center of the Earth and the Moon on circles: constant for a massless piece."""
    m, md = eph.moon_pv(t)
    mu = gM / (gE + gM)
    X = x - mu * m; V = v - mu * md
    return 0.5 * dot(V, V) - eph.nrate * (X[:, 0] * V[:, 1] - X[:, 1] * V[:, 0]) - gE / norm(x) - gM / norm(x - m)


def r38_planar(ds=0.1):
    """Round 38 Part H item 5 in its own model (the Earth and the Moon on circles, one plane, its own constants), flown
    with this round's integrator."""
    dC = r38.body_ring(100e3, 'CNT', 12000.0)
    rec = 12.5e9 / (1700 * math.sqrt(500e9 / 1700))
    eph = CircEph()
    gm = (r38.GM_EARTH, r38.GM_MOON, 0.0)
    out = {}
    for name, sense, v in (('as it ran, against the Moon\'s motion', -1, dC['v_cable']), ('fast half', -1, dC['v_cable'] + rec), ('slow half', -1, dC['v_cable'] - rec),
                           ('as it ran, with the Moon\'s motion', 1, dC['v_cable'])):
        x0, v0, info = release(eph, 0.0, 90.0, 0.0, dC['r'], v, sense=sense, n=360, corot='none')
        R = fly(eph, 0.0, x0, v0, 120 * DAY, ds=ds, gm=gm, r_hit=6.378e6 + 120e3, r_moon=r38.R_MOON)
        j0 = jacobi(eph, x0, v0, np.zeros(360), gm[0], gm[1]); j1 = jacobi(eph, R['xf'], R['vf'], R['tf'], gm[0], gm[1])
        out[name] = dict(R=R, phi=(info['s'] + 180.0) % 360.0, v=v, dj=np.abs(j1 - j0), j0=j0)
    return out


def part_chk():
    log = Log('partCHK_checks.txt')
    res = {}
    log('CHK.  The ephemeris and the integrator proved before they are used.')
    log()
    # ---- 1. the ephemeris
    eph = ephemeris()
    log('1. The ephemeris (U1): the Sun, the Earth and the Moon as point masses from Horizons\' state of 2026-Dec-15 00:00 TDB, %d years in 2 hour steps.' % eph.years)
    log('   Reading between the 2 hour nodes (a quintic through position, velocity and acceleration at both ends), against a 1 hour step: off by %.2e m at the most.' % eph.interp_err)
    log('   Against Horizons (DE441, which has the planets, the Earth\'s shape and the tides; this run has none of them):')
    log('   %-22s %12s %16s %16s %14s' % ('date', 'years on', 'Moon off by, km', 'Moon off by, deg', 'Sun off by, km'))
    rows = []
    for jd, mh, sh in HORIZONS_LATER:
        t = np.array([(jd - EPOCH_JD) * DAY])
        m, s = eph.bodies(t)
        mh = np.array(mh) * KM; sh = np.array(sh) * KM
        em = float(np.linalg.norm(m[0] - mh)); es = float(np.linalg.norm(s[0] - sh))
        ang = math.degrees(math.acos(min(1.0, float(m[0].dot(mh)) / (np.linalg.norm(m[0]) * np.linalg.norm(mh)))))
        rows.append(dict(jd=jd, years=(jd - EPOCH_JD) / 365.25, moon_km=em / KM, moon_deg=ang, sun_km=es / KM))
        log('   JD %-19.1f %12.2f %16.0f %16.4f %14.0f' % (jd, rows[-1]['years'], em / KM, ang, es / KM))
    T = eph.T
    tt = np.arange(eph.n) * eph.H
    dist = np.linalg.norm(T[:, 0:3], axis=1); spd = np.linalg.norm(T[:, 3:6], axis=1)
    hm = np.cross(T[:, 0:3], T[:, 3:6]); k_ = eph.basis[2]
    inc = np.degrees(np.arccos((hm @ k_) / np.linalg.norm(hm, axis=1)))
    ev = np.cross(T[:, 3:6], hm) / (GM_E + GM_M) - T[:, 0:3] / dist[:, None]
    ecc = np.linalg.norm(ev, axis=1)
    peri_lon = np.unwrap(np.arctan2(ev @ eph.basis[1], ev @ eph.basis[0]))
    aps = 2 * math.pi / np.polyfit(tt, peri_lon, 1)[0] / DAY
    sma = 1.0 / (2.0 / dist - spd ** 2 / (GM_E + GM_M))
    X, Y, Z = eph.frame(tt[::12])
    obl = np.degrees(np.arccos(dot(Z, hm[::12]) / np.linalg.norm(hm[::12], axis=1)))
    month = 2 * math.pi / eph.fit['L1'] / DAY; node = 2 * math.pi / abs(eph.fit['Om1']) / DAY
    log('   The run\'s own Moon, against the looked-up figures:')
    for name, val, ref in (('sidereal month, days', month, '27.321582 (Horizons), 27.3217 (NASA)'), ('the nodes go round in, days', node, '6,798.38 (Horizons), 18.5996 years'),
                           ('the line of apsides goes round in, days', aps, '3,231.50 (Horizons), 8.8504 years'), ('mean distance, km', dist.mean() / KM, '385,000 (Wikipedia, mean distance)'),
                           ('two-body semi-major axis, mean, km', sma.mean() / KM, '384,400 (Horizons), 384,748 (Wikipedia); defined otherwise'),
                           ('nearest and furthest, km', None, '356,400 to 370,400 and 404,000 to 406,700'), ('mean speed, km/s', spd.mean() / KM, '1.022'),
                           ('slowest and fastest, km/s', None, '0.966 to 1.100 (NASA)'),
                           ('mean inclination to the ecliptic, deg', inc.mean(), '5.145'), ('eccentricity, mean and range', None, '0.0549 (0.026 to 0.077)'),
                           ('the Moon\'s equator to its orbit, deg, mean', obl.mean(), '6.68 (NASA), 6.67 (Horizons), 6.688')):
        if name.startswith('nearest'):
            log('   %-44s %10.0f to %-10.0f  looked up: %s' % (name, dist.min() / KM, dist.max() / KM, ref))
        elif name.startswith('slowest'):
            log('   %-44s %10.3f to %-10.3f  looked up: %s' % (name, spd.min() / KM, spd.max() / KM, ref))
        elif name.startswith('eccentricity'):
            log('   %-44s %10.4f (%.3f to %.3f)   looked up: %s' % (name, ecc.mean(), ecc.min(), ecc.max(), ref))
        else:
            log('   %-44s %14.4f             looked up: %s' % (name, val, ref))
    res['ephemeris'] = dict(later=rows, month=month, node=node, apsides=aps, dist_mean=dist.mean(), dist_min=dist.min(), dist_max=dist.max(), inc=inc.mean(),
                            obliquity=obl.mean(), interp_err=eph.interp_err, v_mean=spd.mean(), v_min=spd.min(), v_max=spd.max(), ecc=ecc.mean())
    # ---- 2. the librations
    lo, la, _ = sub_earth(eph, tt[::6])
    log()
    log('2. The Moon\'s axes (U2: Cassini\'s laws with the run\'s own mean longitude and mean node, the equator 1.543 degrees from the ecliptic, a steady turn).')
    log('   Where the Earth stands over the Moon through %d years: longitude %.2f to %+.2f degrees, latitude %.2f to %+.2f degrees.  Looked up: 7 deg 54 min and 6 deg 50 min.' % (
        eph.years, lo.min(), lo.max(), la.min(), la.max()))
    H = horizons_librations()
    if len(H):
        l2, b2, _ = sub_earth(eph, H[:, 0])
        hl = (H[:, 1] + 180.0) % 360.0 - 180.0
        dl = (l2 - hl + 180.0) % 360.0 - 180.0; db = b2 - H[:, 2]
        early = H[:, 0] < 2 * YEAR
        for name, sel in (('2027 Jan 1 to Mar 2', early), ('2036 Jun 1 to Jul 31', ~early)):
            log('   Against Horizons\' sub-Earth point on %d days, %s: longitude off by %.3f deg rms (%.3f at the most), latitude by %.3f deg rms (%.3f at the most).' % (
                int(sel.sum()), name, np.sqrt(np.mean(dl[sel] ** 2)), np.abs(dl[sel]).max(), np.sqrt(np.mean(db[sel] ** 2)), np.abs(db[sel]).max()))
        res['libration'] = dict(lon_min=lo.min(), lon_max=lo.max(), lat_min=la.min(), lat_max=la.max(), dlon_rms=float(np.sqrt(np.mean(dl ** 2))), dlat_rms=float(np.sqrt(np.mean(db ** 2))),
                                dlon_max=float(np.abs(dl).max()), dlat_max=float(np.abs(db).max()))
    # ---- 3. two-body orbits against the closed form
    log()
    log('3. Two-body orbits against the closed form (the Moon alone and standing still; a piece let go level at the radius of the ring 100 km up).')
    still = CircEph(n=0.0, spin=0.0)
    r0 = R_M + 100e3
    gmo = (0.0, GM_M, 0.0)
    res['two_body'] = []
    for ds in (0.2, 0.1, 0.05):
        # an ellipse: 2,000 m/s, 20 times round
        v0 = 2000.0
        a = 1.0 / (2.0 / r0 - v0 * v0 / GM_M); P = 2 * math.pi * math.sqrt(a ** 3 / GM_M)
        x0 = np.array([[still.a + r0, 0.0, 0.0]]); vv = np.array([[0.0, v0, 0.0]])
        R = fly(still, 0.0, x0, vv, 20 * P, ds=ds, gm=gmo, indirect=False, far=1e30)
        tf = R['tf'][0]
        ecc = 1.0 - r0 / a; M = 2 * math.pi * tf / P
        E = M
        for _ in range(60):
            E = E - (E - ecc * math.sin(E) - M) / (1 - ecc * math.cos(E))
        xe = a * (math.cos(E) - ecc); ye = a * math.sqrt(1 - ecc * ecc) * math.sin(E)
        err = math.hypot(R['xf'][0, 0] - still.a - xe, R['xf'][0, 1] - ye)
        e0 = 0.5 * v0 * v0 - GM_M / r0
        d = R['xf'][0] - np.array([still.a, 0, 0]); e1 = 0.5 * R['vf'][0].dot(R['vf'][0]) - GM_M / np.linalg.norm(d)
        # a hyperbola: the CNT cable's 3,401 m/s
        vh = 3401.0
        R2 = fly(still, 0.0, x0, np.array([[0.0, vh, 0.0]]), 40 * DAY, ds=ds, gm=gmo, indirect=False, far=1e30, moon_far=1.0e8)
        d2 = R2['xf'][0] - np.array([still.a, 0, 0]); rr = np.linalg.norm(d2); v2 = R2['vf'][0]
        vex = math.sqrt(vh * vh - 2 * GM_M / r0 + 2 * GM_M / rr)
        eh = r0 * vh * vh / GM_M - 1.0; p = r0 * (1 + eh)
        th = math.acos((p / rr - 1.0) / eh); gam = math.atan2(eh * math.sin(th), 1 + eh * math.cos(th))
        turn_exact = math.degrees(th - gam); turn = math.degrees(math.atan2(-v2[0], v2[1]))
        res['two_body'].append(dict(ds=ds, steps_ellipse=int(R['steps'][0]), err_m=err, de=abs(e1 - e0) / abs(e0), v_far=float(np.linalg.norm(v2)), v_far_exact=vex, turn=turn, turn_exact=turn_exact))
        log('   ds %.2f: an orbit of 100 by %.0f km, 20 times round (%.1f days, %d steps): %.3g m from the closed form, energy changed by %.1e of itself.' % (
            ds, (2 * a - r0 - R_M) / KM, 20 * P / DAY, R['steps'][0], err, abs(e1 - e0) / abs(e0)))
        log('            a piece at 3,401 m/s out to %.0f km: speed %.4f m/s (closed form %.4f), turned by %.5f deg (closed form %.5f).' % (rr / KM, np.linalg.norm(v2), vex, turn, turn_exact))
    # ---- 4. the Moon's escape velocity
    vesc = math.sqrt(2 * GM_M / r0)
    log()
    log('4. The Moon\'s escape velocity at the ring 100 km up: sqrt(2 GM / r) = %.2f m/s (round 38: 2,310.1); at 50 km %.2f (round 38: 2,342.2); at the surface %.1f (looked up: 2.38 km/s).' % (
        vesc, math.sqrt(2 * GM_M / (R_M + 50e3)), math.sqrt(2 * GM_M / R_M)))
    res['escape'] = []
    for f in (0.99, 0.999, 1.001, 1.01):
        v0 = f * vesc
        x0 = np.array([[still.a + r0, 0.0, 0.0]])
        R = fly(still, 0.0, x0, np.array([[0.0, v0, 0.0]]), 400 * DAY, ds=0.1, gm=gmo, indirect=False, far=1e30, moon_far=2.0e9, max_steps=200000)
        if f < 1:
            a = 1.0 / (2.0 / r0 - v0 * v0 / GM_M)
            log('   %.2f m/s (%.4f of it): turns back %.0f km out (closed form %.0f km).' % (v0, f, R['rmax_m'][0] / KM, (2 * a - r0) / KM))
            res['escape'].append(dict(f=f, v=v0, rmax=float(R['rmax_m'][0]), rmax_exact=2 * a - r0))
        else:
            rr = np.linalg.norm(R['xf'][0] - np.array([still.a, 0, 0])); vv = np.linalg.norm(R['vf'][0])
            log('   %.2f m/s (%.4f of it): does not come back; %.0f km out it still moves at %.3f m/s (closed form %.3f; far away %.2f).' % (
                v0, f, rr / KM, vv, math.sqrt(v0 * v0 - vesc * vesc + 2 * GM_M / rr), math.sqrt(v0 * v0 - vesc * vesc)))
            res['escape'].append(dict(f=f, v=v0, v_far=float(vv), v_far_exact=math.sqrt(v0 * v0 - vesc * vesc + 2 * GM_M / rr)))
    # ---- 5 and 6. round 38 Part H in its own model, and the Jacobi constant
    log()
    log('5. Round 38 Part H item 5 in its own model (the Earth and the Moon on circles, one plane, no Sun, its own constants, 360 pieces, 120 days), flown with this')
    log('   round\'s integrator.  Round 38\'s own counts are in brackets.  "The same end" counts the pieces that end as they did in round 38, one by one.')
    old = json.load(open(os.path.join(ROOT, 'runs', 'round38_logs', 'pieces_cnt.json')))
    r38_names = {'Earth': EARTH, 'Moon': MOON, 'away': AWAY, 'in orbit': E_ORBIT}
    log('   %-38s %6s %14s %14s %16s %14s %10s %22s' % ('pieces', 'm/s', 'meet the Earth', 'leave both', 'in orbit, 120 d', 'meet the Moon', 'same end', 'Jacobi constant, worst'))
    res['r38'] = {}
    for ds in (0.1, 0.05):
        out = r38_planar(ds)
        for name, q in out.items():
            R = q['R']
            f = R['fate'].copy(); f[f == M_ORBIT] = E_ORBIT
            c = {k: int(np.sum(f == v_)) for k, v_ in r38_names.items()}
            o = old[name]
            oc = {k: sum(1 for z in o if z['fate'] == k) for k in r38_names}
            byphi = {int(round(p)) % 360: ff for p, ff in zip(q['phi'], f)}
            same = sum(1 for p_ in range(360) if byphi[p_] == r38_names[o[p_]['fate']])
            tE = R['t'][f == EARTH] / DAY
            res['r38']['%s ds %.2f' % (name, ds)] = dict(mine=c, round38=oc, same=same, dj=float(q['dj'].max()), j0=float(np.abs(q['j0']).mean()), t_earth=[float(tE.min()), float(tE.max())] if len(tE) else [],
                                                        v_earth=[float(R['v_end'][f == EARTH].min()), float(R['v_end'][f == EARTH].max())] if len(tE) else [])
            log('   %-38s %6.0f %8d [%3d] %8d [%3d] %10d [%3d] %8d [%3d] %6d/360 %14.1e of %.2e   (ds %.2f)' % (
                name, q['v'], c['Earth'], oc['Earth'], c['away'], oc['away'], c['in orbit'], oc['in orbit'], c['Moon'], oc['Moon'], same, q['dj'].max(), np.abs(q['j0']).mean(), ds))
        if ds == 0.1:
            q = out['as it ran, against the Moon\'s motion']; R = q['R']; e = R['fate'] == EARTH
            log('   The pieces that meet the Earth arrive after %.2f to %.2f days at %.2f to %.2f km/s (round 38: 1.5 to 1.6 days, 11.1 to 11.4 km/s).' % (
                R['t'][e].min() / DAY, R['t'][e].max() / DAY, R['v_end'][e].min() / KM, R['v_end'][e].max() / KM))
    log('   The Jacobi constant (the energy less the turn rate times the angular momentum about the common center, U3) is constant in this model.  The figure is the')
    log('   worst change over a piece\'s whole flight, in m2/s2, beside its size.')
    # ---- 7. the lunar field on its grid
    log()
    log('6. The Moon\'s uneven gravity on its grid (U8), against round 38\'s own sum of the harmonics (LP165P to degree 100) at 3,000 points within 19 degrees of the')
    log('   equator, 15 to 300 km up; and the pull along the surface against the slope of round 38\'s potential (a difference over 0.02 degrees).')
    F = lunar_field()
    rng = np.random.default_rng(46)
    n = 3000
    lat = rng.uniform(-19, 19, n); lon = rng.uniform(0, 360, n); r = R_M + rng.uniform(15e3, 300e3, n)
    cl, sl, cp, sp = np.cos(np.radians(lon)), np.sin(np.radians(lon)), np.cos(np.radians(lat)), np.sin(np.radians(lat))
    db = np.stack((r * cp * cl, r * cp * sl, r * sp), 1)
    g = F.read(db)
    T0, ar0 = r38.gravity_on_circle(lat, lon, r, n_max=100)
    ar = g[:, 0] * cp * cl + g[:, 1] * cp * sl + g[:, 2] * sp
    ap = -g[:, 0] * sp * cl - g[:, 1] * sp * sl + g[:, 2] * cp
    al = -g[:, 0] * sl + g[:, 1] * cl
    de = 0.02
    ap0 = (r38.gravity_on_circle(lat + de, lon, r, n_max=100)[0] - r38.gravity_on_circle(lat - de, lon, r, n_max=100)[0]) / (2 * math.radians(de) * r)
    al0 = (r38.gravity_on_circle(lat, lon + de, r, n_max=100)[0] - r38.gravity_on_circle(lat, lon - de, r, n_max=100)[0]) / (2 * math.radians(de) * r * cp)
    low = r < R_M + 60e3
    log('   %-30s %14s %14s %14s' % ('', 'size, rms', 'off by, rms', 'off by, rms'))
    log('   %-30s %14s %14s %14s' % ('', 'mm/s2', 'all heights', 'below 60 km'))
    res['field'] = {}
    for name, a_, b_ in (('pull outward', ar, ar0), ('pull to the north', ap, ap0), ('pull to the east', al, al0)):
        res['field'][name] = dict(size=float(b_.std()), err=float(np.sqrt(np.mean((a_ - b_) ** 2))), err_low=float(np.sqrt(np.mean((a_[low] - b_[low]) ** 2))))
        log('   %-30s %14.4f %14.5f %14.5f' % (name, b_.std() * 1e3, np.sqrt(np.mean((a_ - b_) ** 2)) * 1e3, np.sqrt(np.mean((a_[low] - b_[low]) ** 2)) * 1e3))
    log('   %-30s %14.3f %14.5f %14.5f   (m2/s2)' % ('potential', T0.std(), np.sqrt(np.mean((g[:, 3] - T0) ** 2)), np.sqrt(np.mean((g[low, 3] - T0[low]) ** 2))))
    # a low orbit in the turning field with nothing else: E - w Lz is constant
    spin = CircEph(n=0.0, spin=r38.W_MOON)
    x0, v0, info = release(spin, 0.0, 90.0, 0.0, R_M + 100e3, 1650.0, sense=-1, n=8, corot='none')
    c = np.array([spin.a, 0, 0])

    def ej(x, v, t):
        d = x - c
        X, Y, Z = spin.frame(t)
        pot = F.read(np.stack((dot(d, X), dot(d, Y), dot(d, Z)), 1))[:, 3]
        return 0.5 * dot(v, v) - GM_M / norm(d) - pot - r38.W_MOON * (d[:, 0] * v[:, 1] - d[:, 1] * v[:, 0])
    for ds in (0.1, 0.05):
        R = fly_moon(spin, 0.0, info['d'], info['w'], 20 * DAY, ds=ds, gm=gmo, field=F, terrain=False, r_moon=R_M - 20e3)
        dj = np.abs(ej(R['df'] + c, R['wf'], R['tf']) - ej(x0, v0, np.zeros(8)))
        res['field']['jacobi ds %.2f' % ds] = float(dj.max())
        log('   Eight pieces in a near-circular orbit 100 km up for 20 days (about 200 times round) in the turning field alone, ds %.2f: the constant of the motion changes by %.2e m2/s2 at the most (the uneven part of the potential is %.0f m2/s2 rms).' % (
            ds, dj.max(), T0.std()))
    # ---- 7. a piece that barely leaves the Moon is not taken for one that meets the Earth
    log()
    log('7. Pieces that barely leave the Moon (360 around the equatorial ring at 2,310 m/s, each way round, the real orbit, 30 days).  A piece let go against the Moon\'s motion')
    log('   is left almost at rest about the Earth while it is still near the Moon.  The two-body low point about the Earth means nothing there, and the tool reads it only')
    log('   within %.0f km of the Earth.  A body at rest at the Moon\'s distance needs pi sqrt(r^3 / 8 GM) = %.2f days to fall to the Earth.' % (NEAR_E / KM, math.pi * math.sqrt(384400e3 ** 3 / (8 * GM_E)) / DAY))
    res['near_escape'] = []
    for sense, nm in ((-1, 'against the Moon\'s turn'), (1, 'with the Moon\'s turn')):
        x0, v0, info = release(eph, 0.0, 90.0, 0.0, R_M + 100e3, 2310.0, sense=sense, n=360)
        R = fly(eph, 0.0, x0, v0, 30 * DAY)
        e = R['fate'] == EARTH
        res['near_escape'].append(dict(sense=sense, earth=int(e.sum()), t_first=float(R['t'][e].min() / DAY) if e.any() else None, moon=int(np.sum(R['fate'] == MOON))))
        log('   The cable %s: %d meet the Earth within 30 days, the first after %s days; %d fall back on the Moon.' % (nm, e.sum(), ('%.2f' % (R['t'][e].min() / DAY)) if e.any() else '-', np.sum(R['fate'] == MOON)))
    jsave(res, 'partCHK.json')
    log.close()


PARTS.update(CHK=part_chk)

# ----------------------------------------------------------------------------------------------------------------------
# The rings of this round, and the kept runs of their pieces
# ----------------------------------------------------------------------------------------------------------------------
MONTH = 27.321582 * DAY          # the Moon's orbit period (JPL Horizons)
NODE = 6798.38 * DAY             # the nodes' period (JPL Horizons)
SYNODIC = 29.53 * DAY            # new Moon to new Moon (NASA fact sheet)
CASING = 12000.0                 # kg/m, round 38's casing for the 30 km/s ring (the quarter-scale launch)


def recoil(d):
    """The speed at which the two halves of a broken cable draw back along the cable: stress / (density x speed of sound)
    (the book's Equation 4.3, as round 38 has it)."""
    M = r38.MATERIALS[d['mat']]
    return d['sigma'] / (M['rho'] * math.sqrt(M['E'] / M['rho']))


def book_ring():
    """The fast ring as the book has it and as round 38 sized it: CNT at 12.5 GPa, 100 km up, casing 12,000 kg/m."""
    return r38.body_ring(100e3, 'CNT', CASING)


def epochs(month, n=28):
    """n times through one month; the months are spread through the 18.6 years of the nodes, twelve to a turn."""
    return month * NODE / 12.0 + np.arange(n) * MONTH / n


def run_pieces(tag, times, pole, radius, speeds, sense=-1, n=360, tilts=(0.0,), t_follow=YEAR, corot='plane', ds=0.1, years=40, far=R_FAR, verbose=400, offset=0.0, **kw):
    """Pieces let go around the ring at each of `times`, at each of `speeds` and `tilts`; kept in runs_<tag>.npz.
    The arrays run over time, then speed, then tilt, then the place around the ring."""
    path = os.path.join(LOGS, 'runs_%s.npz' % tag)
    if os.path.exists(path):
        return dict(np.load(path))
    eph = ephemeris(years)
    X, V, T, it, iv, ik, ss, lo = [], [], [], [], [], [], [], []
    for a, t0 in enumerate(times):
        for b, sp in enumerate(speeds):
            for c, tl in enumerate(tilts):
                x0, v0, info = release(eph, t0, pole[0], pole[1], radius, sp, sense=sense, n=n, tilt=tl, corot=corot, offset=offset)
                X.append(x0); V.append(v0); T.append(np.zeros(n) + t0); it.append(np.zeros(n, np.int32) + a); iv.append(np.zeros(n, np.int32) + b)
                ik.append(np.zeros(n, np.int32) + c); ss.append(info['s']); lo.append(info['lon'])
    X = np.concatenate(X); V = np.concatenate(V); T = np.concatenate(T)
    t_w = time.time()
    R = fly(eph, T, X, V, t_follow, ds=ds, far=far, verbose=verbose, **kw)
    D = dict(R, it=np.concatenate(it), iv=np.concatenate(iv), ik=np.concatenate(ik), s=np.concatenate(ss), lon=np.concatenate(lo), times=np.asarray(times, float),
             speeds=np.asarray(speeds, float), tilts=np.asarray(tilts, float), t0=T, wall=time.time() - t_w)
    np.savez_compressed(path, **D)
    print('   kept %s: %d pieces in %.0f s' % (tag, len(T), time.time() - t_w), flush=True)
    return D


def tally(D, by=('it', 'iv')):
    """Counts of the three tests over the pieces, grouped by the named index arrays: a dict of arrays."""
    shape = tuple(int(D[k].max()) + 1 for k in by)
    key = np.ravel_multi_index(tuple(D[k] for k in by), shape)
    size = int(np.prod(shape))

    def cnt(mask):
        return np.bincount(key[mask], minlength=size).reshape(shape)
    f = D['fate']; rm = D['rmin_e']
    return dict(n=cnt(np.ones(len(f), bool)), earth=cnt(f == EARTH), geo=cnt(rm < R_GEO), elev=cnt(rm < R_ELEV), orbit=cnt(f == E_ORBIT), moon=cnt(f == MOON), away=cnt(f == AWAY),
                m_orbit=cnt(f == M_ORBIT))


A_MONTHS = 12
A_TILTS = (-7.2, -3.6, 3.6, 7.2)
SLED_V = (2.5e3, 3e3, 4e3, 5e3, 7.43e3, 10e3, 14.59e3, 20e3, 30e3)


def part_arun():
    """The kept runs for Part A.  One month of 28 times is one run; start it again and it goes on where it stopped."""
    d = book_ring(); rec = recoil(d)
    sp = (d['v_cable'] - rec, d['v_cable'], d['v_cable'] + rec)
    for k in range(A_MONTHS):
        run_pieces('A1_month%02d' % k, epochs(k), (90.0, 0.0), d['r'], sp)
    run_pieces('A1_with_the_moon', epochs(0), (90.0, 0.0), d['r'], sp, sense=1)
    run_pieces('A2_between', epochs(0), (90.0, 0.0), d['r'], (d['v_cable'] - 0.5 * rec, d['v_cable'] + 0.5 * rec))
    run_pieces('A2_tilted', epochs(0), (90.0, 0.0), d['r'], sp, n=180, tilts=A_TILTS)
    for sense, name in ((1, 'with'), (-1, 'against')):
        run_pieces('A3_sled_%s' % name, epochs(0), (90.0, 0.0), d['r'], SLED_V, sense=sense, n=720, corot='full', t_follow=120 * DAY)
    # the casing let go with no cable: at rest over the ground, the Moon's uneven gravity and its terrain
    run_pieces('A4_casing', [0.0], (90.0, 0.0), d['r'], (0.0,), n=360, corot='full', t_follow=2 * DAY, field=lunar_field(), terrain=True)
    run_pieces('A4_casing_50', [0.0], (90.0, 0.0), R_M + 50e3, (0.0,), n=360, corot='full', t_follow=2 * DAY, field=lunar_field(), terrain=True)


PARTS.update(ARUN=part_arun)


def have(tag):
    return os.path.exists(os.path.join(LOGS, 'runs_%s.npz' % tag))


def kept(tag):
    return dict(np.load(os.path.join(LOGS, 'runs_%s.npz' % tag)))


def arcs(rm, limit):
    """Degrees of the ring from which a thing let go passes inside `limit` of the Earth's center (rm: its nearest
    distance for each place around the ring, evenly spaced), and the middle of the widest such arc as an index."""
    n = len(rm); below = rm < limit
    if not below.any():
        return 0.0, None
    w = 0.0
    for i in np.where(below)[0]:
        for j in ((i - 1) % n, (i + 1) % n):
            if below[j]:
                w += 0.5
            else:
                w += min(1.0, (limit - rm[i]) / max(rm[j] - rm[i], 1e-9)) if np.isfinite(rm[j]) else 0.5
    ang = np.arange(n)[below] * 2 * math.pi / n
    mid = math.degrees(math.atan2(np.sin(ang).mean(), np.cos(ang).mean())) % 360.0
    return w * 360.0 / n, mid


def part_a():
    log = Log('partA_the_ring_as_the_book_has_it.txt')
    eph = ephemeris()
    d = book_ring(); rec = recoil(d)
    cab = d['m_cable'] * d['L']
    sp = (d['v_cable'] - rec, d['v_cable'], d['v_cable'] + rec)
    names = ('the slow half of a break', 'as the cable ran', 'the fast half of a break')
    res = dict(ring=dict(v_cable=d['v_cable'], recoil=rec, m_cable=d['m_cable'], cable_Mt=cab / 1e9, ring_Mt=d['M_ring'] / 1e9, r=d['r']))
    log('Part A.  The ring as the book has it, in three dimensions (SIM unless marked).')
    log('The ring: round 38\'s CNT ring for the 30 km/s mass driver (tools/round38_lunar_rings.body_ring, FORMULA W1 of round 38): over the lunar equator, %.0f km up,' % (d['alt'] / 1e3))
    log('casing %.0f kg/m, cable with plates %.0f kg/m at 12.5 GPa, running at %.1f m/s against the Moon\'s turn; cable %.1f Mt, whole ring %.1f Mt.' % (
        CASING, d['m_cable'], d['v_cable'], cab / 1e9, d['M_ring'] / 1e9))
    log('The two halves of a broken cable draw back along the cable at stress / (density x speed of sound) = %.1f m/s (round 38, the book\'s Equation 4.3): %.0f and %.0f m/s.' % (rec, sp[0], sp[2]))
    log('The Moon\'s escape velocity at the ring is %.1f m/s.' % math.sqrt(2 * GM_M / d['r']))
    log('The three tests (U4): (1) meets the Earth or its air: comes within %.0f km of the surface [round 38\'s own figure]; (2) passes inside the geosynchronous distance,' % (H_AIR / KM))
    log('%.0f km from the Earth\'s center, and inside the height of the elevators\' upper end, %.0f km above the ground (the book\'s Table 13.3), %.0f km from the center;' % (R_GEO / KM, ALT_ELEV / KM, R_ELEV / KM))
    log('(3) left in orbit around the Earth: still within %.0f million km of the Earth a year after the break, and not down on the Earth or the Moon.' % (R_FAR / 1e9))
    log()
    # ---------------- item 1
    months = [k for k in range(A_MONTHS) if have('A1_month%02d' % k)]
    log('1. Pieces let go all around the ring, in the ring\'s own plane: 360 pieces at each of three speeds, at 28 times through each of %d months that are spread' % len(months))
    log('   evenly through the 18.6 years of the Moon\'s nodes (%d times in all, %d pieces).  Each piece is followed for one year.' % (28 * len(months), 28 * len(months) * 1080))
    log('   The Earth, the Moon and the Sun all pull.  "Latitude of the Earth" is how far north or south of the ring\'s plane the Earth stands as seen from the Moon.')
    allT = []; rows = []
    for k in months:
        D = kept('A1_month%02d' % k)
        tl = tally(D)
        lo, la, dist = sub_earth(eph, D['times'])
        for j in range(len(D['times'])):
            rows.append(dict(month=k, t=float(D['times'][j]), lon=float(lo[j]), lat=float(la[j]), dist=float(dist[j]), **{key: [int(x) for x in tl[key][j]] for key in ('earth', 'geo', 'elev', 'orbit', 'moon', 'away')}))
        allT.append(D)
    lat = np.array([r_['lat'] for r_ in rows])
    arr = {key: np.array([r_[key] for r_ in rows]) for key in ('earth', 'geo', 'elev', 'orbit', 'moon', 'away')}       # (times, 3)
    nT = len(rows)
    log()
    log('   The share of the times at which at least one piece fails a test, and the share of the cable that fails it (the mean over all times, and the worst time):')
    log('   %-28s | %-34s | %-34s | %-34s | %-34s' % ('pieces', '(1) meets the Earth', '(2) inside the geosynchronous', '(2) inside the elevators\' height', '(3) in orbit around the Earth'))
    log('   %-28s | %10s %10s %10s | %10s %10s %10s | %10s %10s %10s | %10s %10s %10s' % (('', ) + ('of times', 'mean', 'worst') * 4))
    res['A1'] = {}
    for c in range(3):
        cells = []
        res['A1'][names[c]] = {}
        for key in ('earth', 'geo', 'elev', 'orbit'):
            a = arr[key][:, c]
            cells += ['%.1f%%' % (100.0 * np.mean(a > 0)), '%.2f%%' % (100.0 * a.mean() / 360), '%.1f%%' % (100.0 * a.max() / 360)]
            res['A1'][names[c]][key] = dict(times=float(np.mean(a > 0)), mean=float(a.mean() / 360), worst=float(a.max() / 360), worst_count=int(a.max()))
        log('   %-28s | %10s %10s %10s | %10s %10s %10s | %10s %10s %10s | %10s %10s %10s' % ((names[c],) + tuple(cells)))
    anyf = {key: float(np.mean(arr[key].sum(1) > 0)) for key in ('earth', 'geo', 'elev', 'orbit')}
    res['A1']['any'] = anyf
    log('   Any of the three speeds: (1) at %.1f%% of the times, (2) geosynchronous at %.1f%%, (2) elevators at %.1f%%, (3) at %.1f%%.' % (100 * anyf['earth'], 100 * anyf['geo'], 100 * anyf['elev'], 100 * anyf['orbit']))
    log()
    log('   By the latitude of the Earth over the ring\'s plane at the moment of the break (all %d times; the share of the cable, mean of the times in the row):' % nT)
    log('   %-16s %7s | %-26s | %-26s | %-26s | %-18s' % ('latitude, deg', 'times', '(1) meets the Earth', '(2) inside geosynchronous', '(2) inside elevators', '(3) in orbit'))
    log('   %-16s %7s | %8s %8s %8s | %8s %8s %8s | %8s %8s %8s | %8s' % ('', '', 'slow', 'as ran', 'fast', 'slow', 'as ran', 'fast', 'slow', 'as ran', 'fast', 'slow'))
    res['A1_by_lat'] = []
    for a0 in np.arange(0.0, 7.0, 1.0):
        sel = (np.abs(lat) >= a0) & (np.abs(lat) < a0 + 1.0)
        if not sel.any():
            continue
        row = dict(lat0=float(a0), n=int(sel.sum()), **{key: [float(arr[key][sel, c].mean() / 360) for c in range(3)] for key in ('earth', 'geo', 'elev', 'orbit')},
                   any_earth=float(np.mean(arr['earth'][sel].sum(1) > 0)))
        res['A1_by_lat'].append(row)
        log('   %-16s %7d | %7.2f%% %7.2f%% %7.2f%% | %7.2f%% %7.2f%% %7.2f%% | %7.2f%% %7.2f%% %7.2f%% | %7.2f%%' % (
            '%.0f to %.0f' % (a0, a0 + 1), sel.sum(), *[100 * x for x in row['earth']], *[100 * x for x in row['geo']], *[100 * x for x in row['elev']], 100 * row['orbit'][0]))
    worst_lat = {key: [float(np.abs(lat[arr[key][:, c] > 0]).max()) if (arr[key][:, c] > 0).any() else 0.0 for c in range(3)] for key in ('earth', 'geo', 'elev')}
    res['A1_worst_lat'] = worst_lat
    log('   The largest latitude of the Earth at which a piece still failed: (1) %.2f / %.2f / %.2f degrees (slow / as ran / fast); (2) geosynchronous %.2f / %.2f / %.2f; elevators %.2f / %.2f / %.2f.' % (
        *worst_lat['earth'], *worst_lat['geo'], *worst_lat['elev']))
    log('   The latitude of the Earth over the lunar equator runs from %.2f to %+.2f degrees in these times.' % (lat.min(), lat.max()))
    # the worst time
    jw = int(np.argmax(arr['earth'][:, 1])); rw = rows[jw]
    Dw = allT[months.index(rw['month'])]
    e = (Dw['fate'] == EARTH)
    tE = np.concatenate([D_['t'][D_['fate'] == EARTH] for D_ in allT]) / DAY; vE = np.concatenate([D_['v_end'][D_['fate'] == EARTH] for D_ in allT])
    ivE = np.concatenate([D_['iv'][D_['fate'] == EARTH] for D_ in allT])
    log()
    log('   The worst time for the cable as it ran: month %d, %.1f days in (%.2f years after 15 December 2026), the Earth %.2f degrees from the ring\'s plane, %.0f km away:' % (
        rw['month'], (rw['t'] - rw['month'] * NODE / 12) / DAY, rw['t'] / YEAR, rw['lat'], rw['dist'] / KM))
    log('   %d of 360 pieces meet the Earth (%.1f%% of the cable, %.1f Mt); %d pass inside the geosynchronous distance, %d inside the elevators\' height.  Round 38, in one plane: 9 of 360, 2.5%%, 3.1 Mt.' % (
        rw['earth'][1], rw['earth'][1] / 3.6, rw['earth'][1] / 360 * cab / 1e9, rw['geo'][1], rw['elev'][1]))
    jw0 = int(np.argmax(arr['earth'][:, 0])); jw2 = int(np.argmax(arr['earth'][:, 2])); jo = int(np.argmax(arr['orbit'][:, 0]))
    log('   The slow half at its worst: %d of 360 meet the Earth (round 38: 13); at most %d of 360 are left in orbit around the Earth after a year (round 38: 59 after 120 days).  The fast half: %d (round 38: 7).' % (
        rows[jw0]['earth'][0], rows[jo]['orbit'][0], rows[jw2]['earth'][2]))
    for c in range(3):
        s_ = ivE == c
        if s_.any():
            log('   Pieces that meet the Earth, %s: after %.2f to %.2f days (half of them within %.2f days), at %.2f to %.2f km/s.' % (names[c], tE[s_].min(), tE[s_].max(), np.median(tE[s_]), vE[s_].min() / KM, vE[s_].max() / KM))
    vmean = float(vE[ivE == 1].mean())
    worst_mass = rw['earth'][1] / 360 * cab
    log('   %.1f Mt at %.2f km/s is %.2e J, %.0f Mt of TNT.' % (worst_mass / 1e9, vmean / KM, 0.5 * worst_mass * vmean ** 2, 0.5 * worst_mass * vmean ** 2 / TNT / 1e6))
    res['A1_worst'] = dict(month=rw['month'], t=rw['t'], lat=rw['lat'], dist=rw['dist'], earth=rw['earth'], geo=rw['geo'], elev=rw['elev'], mass_Mt=worst_mass / 1e9, v=vmean,
                           slow_worst_earth=rows[jw0]['earth'][0], slow_worst_orbit=rows[jo]['orbit'][0], fast_worst_earth=rows[jw2]['earth'][2],
                           t_earth=[float(tE.min()), float(np.median(tE)), float(tE.max())])
    late = tE > 30
    log('   Of all the pieces that meet the Earth, %.1f%% do so more than 30 days after the break: they first went into orbit around the Earth.' % (100.0 * late.mean()))
    res['A1_late_share'] = float(late.mean())
    log()
    log('   One month in full (month 0, from 15 December 2026): pieces of 360 that fail each test.')
    log('   %5s %9s %9s %10s | %-21s | %-21s | %-21s | %-9s' % ('day', 'Earth\'s', 'Earth\'s', 'distance', '(1) meets the Earth', '(2) geosynchronous', '(2) elevators', '(3) orbit'))
    log('   %5s %9s %9s %10s | %6s %6s %6s | %6s %6s %6s | %6s %6s %6s | %6s' % ('', 'lat, deg', 'lon, deg', 'km', 'slow', 'as ran', 'fast', 'slow', 'as ran', 'fast', 'slow', 'as ran', 'fast', 'slow'))
    for r_ in rows[:28]:
        log('   %5.1f %9.2f %9.2f %10.0f | %6d %6d %6d | %6d %6d %6d | %6d %6d %6d | %6d' % (r_['t'] / DAY, r_['lat'], r_['lon'], r_['dist'] / KM, *r_['earth'], *r_['geo'], *r_['elev'], r_['orbit'][0]))
    res['A1_rows'] = rows
    if have('A1_with_the_moon'):
        Dp = kept('A1_with_the_moon'); tp = tally(Dp); t0_ = tally(allT[0])
        log()
        log('   The cable run the other way round (with the Moon\'s turn), month 0: the mean share that meets the Earth is %.2f%% / %.2f%% / %.2f%% (slow / as ran / fast),' % tuple(100 * tp['earth'].mean(0) / 360))
        log('   against %.2f%% / %.2f%% / %.2f%% as designed; inside the geosynchronous distance %.2f%% / %.2f%% / %.2f%% against %.2f%% / %.2f%% / %.2f%%.' % (
            *(100 * t0_['earth'].mean(0) / 360), *(100 * tp['geo'].mean(0) / 360), *(100 * t0_['geo'].mean(0) / 360)))
        res['A1_other_way'] = dict(earth=[float(x) for x in tp['earth'].mean(0) / 360], earth_designed=[float(x) for x in t0_['earth'].mean(0) / 360])
    # ---------------- item 2
    log()
    log('2. The spread a break gives.')
    log('   Speeds between the two halves (month 0, 28 times, 360 pieces each): the share of the cable, mean over the month and worst time.')
    log('   %-22s %8s | %9s %9s %9s | %9s %9s | %9s %9s | %9s %9s' % ('speed', 'm/s', '(1) times', 'mean', 'worst', '(2) geo', 'worst', '(2) elev', 'worst', '(3) orbit', 'worst'))
    res['A2_speeds'] = []
    t0_ = tally(allT[0])
    sets = [(sp[0], {k_: t0_[k_][:, 0] for k_ in t0_}), None, (sp[1], {k_: t0_[k_][:, 1] for k_ in t0_}), None, (sp[2], {k_: t0_[k_][:, 2] for k_ in t0_})]
    if have('A2_between'):
        Db = kept('A2_between'); tb = tally(Db)
        sets[1] = (float(Db['speeds'][0]), {k_: tb[k_][:, 0] for k_ in tb}); sets[3] = (float(Db['speeds'][1]), {k_: tb[k_][:, 1] for k_ in tb})
    for q in sets:
        if q is None:
            continue
        v_, t_ = q
        row = dict(v=v_, times=float(np.mean(t_['earth'] > 0)), **{k_: [float(t_[k_].mean() / 360), float(t_[k_].max() / 360)] for k_ in ('earth', 'geo', 'elev', 'orbit')})
        res['A2_speeds'].append(row)
        log('   %-22s %8.0f | %8.0f%% %8.2f%% %8.2f%% | %8.2f%% %8.2f%% | %8.2f%% %8.2f%% | %8.2f%% %8.2f%%' % (
            'cable %+.0f m/s' % (v_ - sp[1]), v_, 100 * row['times'], *[100 * x for x in row['earth']], *[100 * x for x in row['geo']], *[100 * x for x in row['elev']], *[100 * x for x in row['orbit']]))
    if have('A2_tilted'):
        Dt = kept('A2_tilted'); tt_ = tally(Dt, by=('it', 'iv', 'ik'))
        log()
        log('   Pieces thrown out of the ring\'s plane (month 0, 180 pieces at each speed and angle).  The angle is that of the piece\'s whole velocity to the plane.  If all of the')
        log('   recoil\'s %.0f m/s went sideways it would be %.1f degrees [ASSUMED as the outside of the range; nothing in this round says how much goes sideways].' % (rec, math.degrees(math.atan(rec / sp[1]))))
        log('   %-12s | %-32s | %-32s | %-32s' % ('thrown by', '(1) times with a piece / mean share', '(2) geosynchronous, mean share', 'largest latitude of the Earth with (1)'))
        log('   %-12s | %10s %10s %10s | %10s %10s %10s | %10s %10s %10s' % ('degrees', 'slow', 'as ran', 'fast', 'slow', 'as ran', 'fast', 'slow', 'as ran', 'fast'))
        lo_, la_, _ = sub_earth(eph, Dt['times'])
        res['A2_tilt'] = []
        tilts = list(Dt['tilts'])
        base = [('%.0f%% / %.2f%%' % (100 * np.mean(t0_['earth'][:, c] > 0), 100 * t0_['earth'][:, c].mean() / 360)) for c in range(3)]
        for kk, tl_ in enumerate(tilts):
            cells = []; g_ = []; ml = []
            for c in range(3):
                a = tt_['earth'][:, c, kk]
                cells.append('%.0f%% / %.2f%%' % (100 * np.mean(a > 0), 100 * a.mean() / 180))
                g_.append('%.2f%%' % (100 * tt_['geo'][:, c, kk].mean() / 180))
                ml.append('%.2f' % (np.abs(la_[a > 0]).max() if (a > 0).any() else 0.0))
            res['A2_tilt'].append(dict(tilt=float(tl_), earth_times=[float(np.mean(tt_['earth'][:, c, kk] > 0)) for c in range(3)], earth_mean=[float(tt_['earth'][:, c, kk].mean() / 180) for c in range(3)],
                                       geo_mean=[float(tt_['geo'][:, c, kk].mean() / 180) for c in range(3)]))
            log('   %-12s | %10s %10s %10s | %10s %10s %10s | %10s %10s %10s' % ('%+.1f' % tl_, *cells, *g_, *ml))
        log('   %-12s | %10s %10s %10s   (from item 1, 360 pieces)' % ('0', *base))
        log('   A piece thrown toward the Earth\'s side of the plane can reach the Earth at times when a piece in the plane cannot, so the sideways throw widens the times of')
        log('   danger and does not change the share by much.')
    g_tnt = 2.44e3; g_hmx = 2.97e3
    log()
    log('   What cutting charges add (FORMULA U5).  A charge that cuts the cable does not change the speed of the lengths it makes: a length keeps the cable\'s speed, and its two')
    log('   ends draw toward its middle at the recoil speed.  What a charge adds is its own debris.  Explosives throw metal at up to about their Gurney speed, %.2f km/s for TNT' % (g_tnt / KM))
    log('   and %.2f km/s for HMX (looked up), less as the metal is heavier than the charge: for a slab of charge C between two plates of M each, sqrt(2E) / sqrt(2 M / C + 1/3).' % (g_hmx / KM))
    for ratio in (0.5, 2.0, 10.0):
        log('      M / C = %4.1f: %.2f to %.2f km/s' % (ratio, g_tnt / math.sqrt(2 * ratio + 1 / 3) / KM, g_hmx / math.sqrt(2 * ratio + 1 / 3) / KM))
    log('   That is added to the cable\'s %.1f km/s in every direction, also out of the plane.  So the debris of the cuts can leave in any direction at up to about %.1f km/s.' % (sp[1] / KM, (sp[1] + g_hmx / math.sqrt(1 + 1 / 3)) / KM))
    log('   Its mass is of the order of the charges\' own mass [ASSUMED; no cutting charge for a cable of this size was found or designed].')
    # ---------------- item 3
    log()
    log('3. What is released when the mass driver fails: a sled or a load that comes off the track at a speed V over the casing, anywhere around the ring, either way round.')
    log('   720 places around the ring, 28 times through month 0, followed for up to 120 days.  A load released on purpose leaves the same way, so the same places and')
    log('   times are closed to a launch.  "Closed" is the length of the ring, in degrees of its 360, from which a release fails the test.')
    res['A3'] = {}
    for name in ('with', 'against'):
        if not have('A3_sled_%s' % name):
            continue
        Ds = kept('A3_sled_%s' % name)
        nt, nv = len(Ds['times']), len(Ds['speeds'])
        rm = Ds['rmin_e'].reshape(nt, nv, 720); fate = Ds['fate'].reshape(nt, nv, 720); lonr = Ds['lon'].reshape(nt, nv, 720)
        lo_, la_, di_ = sub_earth(eph, Ds['times'])
        log()
        log('   The sled moving %s the Moon\'s turn (%s):' % (name, 'the way a launch along the Moon\'s motion goes on the far side' if name == 'with' else 'the other way'))
        log('   %-10s | %-40s | %-40s | %-40s | %-12s' % ('V, km/s', '(1) meets the Earth', '(2) inside the geosynchronous', '(2) inside the elevators\' height', '(3) in orbit'))
        log('   %-10s | %12s %12s %14s | %12s %12s %14s | %12s %12s %14s | %12s' % ('', 'of the times', 'widest, deg', 'Earth lat up to', 'of the times', 'widest, deg', 'Earth lat up to', 'of the times', 'widest, deg', 'Earth lat up to', 'most, of 720'))
        res['A3'][name] = []
        for b, V in enumerate(Ds['speeds']):
            row = dict(V=float(V))
            cells = []
            for key, lim in (('earth', R_HIT), ('geo', R_GEO), ('elev', R_ELEV)):
                w = np.array([arcs(rm[a, b], lim)[0] for a in range(nt)])
                row[key] = dict(times=float(np.mean(w > 0)), widest=float(w.max()), lat=float(np.abs(la_[w > 0]).max()) if (w > 0).any() else 0.0, widths=[float(x) for x in w])
                cells += ['%.0f%%' % (100 * np.mean(w > 0)), '%.2f' % w.max(), '%.2f' % row[key]['lat']]
            orb = (fate[:, b] == E_ORBIT).sum(1)
            row['orbit'] = int(orb.max()); row['moon'] = int((fate[:, b] == MOON).sum(1).max())
            res['A3'][name].append(row)
            log('   %-10.2f | %12s %12s %14s | %12s %12s %14s | %12s %12s %14s | %12d' % (V / KM, *cells, orb.max()))
        anyc = [((rm[:, b] < R_ELEV) | (fate[:, b] == E_ORBIT) | (fate[:, b] == EARTH)).sum(1) * 0.5 for b in range(nv)]
        res['A3'][name + '_any'] = [dict(V=float(Ds['speeds'][b]), least=float(anyc[b].min()), most=float(anyc[b].max())) for b in range(nv)]
        log('   Closed for any of the three tests, degrees of the ring, least and most through the month: ' + '; '.join('%.1f km/s: %.0f to %.0f' % (Ds['speeds'][b] / KM, anyc[b].min(), anyc[b].max()) for b in range(nv)))
        if name == 'with':
            b30 = nv - 1
            log()
            log('   The load at 30 km/s through month 0 (%s the Moon\'s turn): the closed length of the ring, and where its middle is (east longitude on the Moon).' % name)
            log('   %5s %9s %9s | %12s %10s | %12s %10s | %12s %10s' % ('day', 'Earth lat', 'Earth lon', '(1), deg', 'at deg E', '(2) geo, deg', 'at deg E', '(2) elev, deg', 'at deg E'))
            tab = []
            for a in range(nt):
                cells = []
                for lim in (R_HIT, R_GEO, R_ELEV):
                    w, mid = arcs(rm[a, b30], lim)
                    lonmid = float(lonr[a, b30][int(round(mid / 0.5)) % 720]) if mid is not None else float('nan')
                    cells += ['%.2f' % w, ('%.1f' % lonmid) if mid is not None else '-']
                tab.append(cells)
                log('   %5.1f %9.2f %9.2f | %12s %10s | %12s %10s | %12s %10s' % (Ds['times'][a] / DAY, la_[a], lo_[a], *cells))
            res['A3']['month_30'] = tab
    D_ = 384400e3
    log()
    log('   FORMULA U7 beside it.  A fast load leaves on a nearly straight line in the ring\'s plane, so it can pass within a distance R of the Earth\'s center only while the Earth')
    log('   stands within asin(R / distance) of the plane: %.2f degrees for the Earth and its air, %.2f for the geosynchronous distance, %.2f for the elevators\' height (at 384,400 km).' % (
        math.degrees(math.asin(R_HIT / D_)), math.degrees(math.asin(R_GEO / D_)), math.degrees(math.asin(R_ELEV / D_))))
    log('   The Earth\'s pull bends a slower load toward it and widens these.  The Earth never stands more than %.2f degrees from the lunar equator.' % np.abs(lat).max())
    # ---------------- item 4
    log()
    log('4. The casing and what stands on it, let go with no cable (360 places, the Moon\'s uneven gravity and its terrain, the Earth and the Sun pulling).')
    res['A4'] = {}
    for tag, alt in (('A4_casing', d['alt']), ('A4_casing_50', 50e3)):
        if not have(tag):
            continue
        Dc = kept(tag)
        r_ = R_M + alt
        v_f = math.sqrt(2 * GM_M * (1 / R_M - 1 / r_))
        res['A4'][tag] = dict(alt=alt, moon=int(np.sum(Dc['fate'] == MOON)), t=[float(Dc['t'].min()), float(Dc['t'].max())], v=[float(Dc['v_end'].min()), float(Dc['v_end'].max())],
                              rmax=float(Dc['rmax_m'].max()), lat=float(np.nanmax(np.abs(Dc['lat']))))
        log('   From %.0f km: %d of 360 pieces are on the ground after %.0f to %.0f s (%.1f to %.1f minutes), at %.0f to %.0f m/s, within %.3f degrees of the equator; none rises above %.1f km.' % (
            alt / KM, np.sum(Dc['fate'] == MOON), Dc['t'].min(), Dc['t'].max(), Dc['t'].min() / 60, Dc['t'].max() / 60, Dc['v_end'].min(), Dc['v_end'].max(), np.nanmax(np.abs(Dc['lat'])), (Dc['rmax_m'].max() - R_M) / KM))
        log('      Round 38 (FORMULA W9, level ground): %s, %.0f m/s.  The spread here is the terrain: the ground under the equator stands from %.1f km below to %.1f km above the mean sphere.' % (
            '254 s' if alt < 60e3 else '368 s', v_f, -r38.height(np.zeros(1440), np.arange(1440) * 0.25).min() / KM, r38.height(np.zeros(1440), np.arange(1440) * 0.25).max() / KM))
    vm = d['m_cable'] * d['v_cable'] / (d['m_cable'] + CASING)
    log('   FORMULA: the casing by itself has the Moon\'s turn only, %.1f m/s, against %.0f m/s to stay up and %.0f m/s to leave.  None of it can leave the Moon.' % (d['v_g'], d['v_orb'], math.sqrt(2 * GM_M / d['r'])))
    log('   If the cable meets the casing and the two go on together, they move at (cable mass x cable speed - casing mass x its speed) / (both masses) = %.0f m/s, which is the speed' % ((d['m_cable'] * d['v_cable'] - CASING * d['v_g']) / (d['m_cable'] + CASING)))
    log('   of the orbit the ring was built in (%.0f m/s there): the wreck as a whole stays in a low orbit.  A piece of casing that is struck and thrown ahead of the cable is another' % d['v_mom'])
    log('   matter.  A light piece struck squarely by a much heavier one can leave at up to twice the striker\'s speed, %.1f km/s here.  How much of the casing is thrown, and how fast,' % (2 * d['v_cable'] / KM))
    log('   is NOT shown by this round: it would need a model of the collision.')
    res['A4']['merged'] = (d['m_cable'] * d['v_cable'] - CASING * d['v_g']) / (d['m_cable'] + CASING)
    jsave(res, 'partA.json')
    log.close()


PARTS.update(A=part_a)


# ----------------------------------------------------------------------------------------------------------------------
# The limit below which nothing leaves the Moon (U6), the slower cable, and the map of planes: the kept runs for Part B
# ----------------------------------------------------------------------------------------------------------------------
def jacobi_limit(alt, a_moon):
    """FORMULA U6.  The Earth and the Moon on circles a_moon apart.  In the frame that turns with them a piece keeps
    C = v^2 / 2 + Phi, with Phi = -GM_E / r1 - GM_M / r2 - n^2 (x^2 + y^2) / 2.  The space around the Moon opens to
    the Earth's at the point L1; a piece whose C is below Phi(L1) cannot pass.  Returns the cable speed (about the
    Moon, not turning) below which that holds at every point of the ring, for a cable that runs against the Moon's
    orbit and for one that runs with it, and the distances of L1 and L2 from the Moon."""
    from scipy.optimize import brentq
    n2 = (GM_E + GM_M) / a_moon ** 3; n = math.sqrt(n2)
    mu = GM_M / (GM_E + GM_M)
    xe, xm = -mu * a_moon, (1 - mu) * a_moon

    def phi(x, y):
        return -GM_E / math.hypot(x - xe, y) - GM_M / math.hypot(x - xm, y) - 0.5 * n2 * (x * x + y * y)

    def dphi(x):
        return GM_E * (x - xe) / abs(x - xe) ** 3 + GM_M * (x - xm) / abs(x - xm) ** 3 - n2 * x
    x1 = brentq(dphi, xm - 0.4 * a_moon, xm - 1e6); x2 = brentq(dphi, xm + 1e6, xm + 0.4 * a_moon)
    gate = min(phi(x1, 0.0), phi(x2, 0.0))
    r = R_M + alt
    th = np.radians(np.arange(0.0, 360.0, 1.0))
    top = max(phi(xm + r * math.cos(t), r * math.sin(t)) for t in th)          # the point of the ring where Phi is highest
    vrot = math.sqrt(2 * (gate - top))
    return dict(against=vrot - n * r, with_=vrot + n * r, L1=xm - x1, L2=x2 - xm, n=n, v_escape=math.sqrt(2 * GM_M / r), phi_L1=phi(x1, 0.0), phi_L2=phi(x2, 0.0))


def slow_ring(alt, sigma):
    return r38.body_ring(alt, 'CNT', CASING, sigma=sigma)


def sigma_for(alt, v_top):
    """The working stress at which the fast half of a break of the CNT cable moves at v_top (bisection on round 38's sizing)."""
    lo, hi = 0.3e9, 12.5e9
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        d = slow_ring(alt, mid)
        if d['v_cable'] + recoil(d) > v_top:
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi)


def sigma_for_speed(alt, v_cable):
    lo, hi = 0.05e9, 12.5e9
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if slow_ring(alt, mid)['v_cable'] > v_cable:
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi)


LEAD_SIGMA = 2.0e9               # Pa, the working stress of the slower cable that Part D follows (chosen in Part B item 1)
B1_SPEEDS = np.arange(2230.0, 2321.0, 10.0)
THETAS = (0, 15, 30, 45, 60, 70, 75, 80, 85, 90)
PSIS = tuple(range(0, 360, 30))
FAMILY = (90, 80, 75, 70, 60, 45, 30, 15, 0)         # the angle from the pole of the ring to the mean Earth, for rings through 90 E and 90 W
BETWEEN = (8e9, 6e9, 5e9, 4e9, 3.0e9)                # Pa, CNT cables between the book's and the slower one


def pole_of(theta, psi):
    """Pole of a ring in the Moon's latitude and longitude: theta degrees from the mean Earth (0 N, 0 E), turned psi
    degrees about the line to the Earth from the east (psi 90: toward the north pole)."""
    t, p = math.radians(theta), math.radians(psi)
    v = (math.cos(t), math.sin(t) * math.cos(p), math.sin(t) * math.sin(p))
    return math.degrees(math.asin(max(-1.0, min(1.0, v[2])))), math.degrees(math.atan2(v[1], v[0]))


def map_run(tag, planes, speeds, radius, n=72, sense=-1, t_follow=200 * DAY, corot='plane', times=None):
    """The three tests for rings in many planes: counts by plane, time and speed, kept in map_<tag>.npz (one plane after
    another, so a stopped run goes on where it stopped)."""
    path = os.path.join(LOGS, 'map_%s.npz' % tag)
    times = epochs(0) if times is None else times
    keys = ('n', 'earth', 'geo', 'elev', 'orbit', 'moon', 'away')
    if os.path.exists(path):
        Z = dict(np.load(path))
    else:
        Z = {k: np.zeros((len(planes), len(times), len(speeds)), np.int32) for k in keys}
        Z['done'] = np.zeros(len(planes), bool); Z['rmin'] = np.full((len(planes), len(times), len(speeds), n), np.inf, np.float32)
        Z['planes'] = np.array(planes, float); Z['speeds'] = np.array(speeds, float); Z['times'] = np.array(times, float)
    eph = ephemeris()
    t_w = time.time(); last = time.time()
    for j, (th, ps) in enumerate(planes):
        if Z['done'][j]:
            continue
        pole = pole_of(th, ps)
        X, V, T, it, iv = [], [], [], [], []
        for a, t0 in enumerate(times):
            for b, sp in enumerate(speeds):
                x0, v0, info = release(eph, t0, pole[0], pole[1], radius, sp, sense=sense, n=n, corot=corot)
                X.append(x0); V.append(v0); T.append(np.zeros(n) + t0); it.append(np.zeros(n, np.int32) + a); iv.append(np.zeros(n, np.int32) + b)
        R = fly(eph, np.concatenate(T), np.concatenate(X), np.concatenate(V), t_follow)
        R['it'] = np.concatenate(it); R['iv'] = np.concatenate(iv)
        tl = tally(R)
        for k in keys:
            Z[k][j] = tl[k]
        Z['rmin'][j] = R['rmin_e'].reshape(len(times), len(speeds), n)
        Z['done'][j] = True
        if time.time() - last > 120 or j == len(planes) - 1:
            np.savez_compressed(path, **Z); last = time.time()
            print('   map %s: %d of %d planes, %.0f s' % (tag, j + 1, len(planes), time.time() - t_w), flush=True)
    np.savez_compressed(path, **Z)
    return Z


def part_brun():
    """The kept runs for Part B."""
    # item 1: how fast a piece may be and still not leave the Moon (the Moon as a point with its surface a sphere), one year
    for alt, sense, name in ((100e3, -1, 'against'), (100e3, 1, 'with'), (50e3, -1, 'against')):
        run_pieces('B1_%dkm_%s' % (alt / 1e3, name), epochs(0, 6), (90.0, 0.0), R_M + alt, B1_SPEEDS + (30.0 if alt < 60e3 else 0.0), sense=sense, n=60, t_follow=YEAR)
    # item 2: every great circle, the cable as the book has it
    d = book_ring(); rec = recoil(d)
    sp = (d['v_cable'] - rec, d['v_cable'], d['v_cable'] + rec)
    planes = [(0, 0)] + [(th, ps) for th in THETAS[1:] for ps in PSIS]
    map_run('B2_book_cable', planes, sp, d['r'], n=120, times=epochs(0, 14))
    # item 3: cables between the book's and the slower one, on the rings through 90 E and 90 W
    fam = [(th, 90) for th in FAMILY]
    spb = []
    for s in BETWEEN:
        q = slow_ring(100e3, s); rc = recoil(q)
        spb += [q['v_cable'] - rc, q['v_cable'], q['v_cable'] + rc]
    map_run('B3_book_cable', fam, sp, d['r'], n=120)
    map_run('B3_book_cable_with', fam, sp, d['r'], n=120, sense=1)
    map_run('B3_between', fam, spb, d['r'], n=120, times=epochs(0, 14))
    # the sled and its load let go on those rings
    for sense, name in ((1, 'with'), (-1, 'against')):
        map_run('B3_sled_%s' % name, fam, (2.5e3, 3e3, 5e3, 30e3), d['r'], n=360, sense=sense, corot='full', t_follow=120 * DAY)
    # the slow band on the ring tipped 30 degrees, piece by piece, so that the three tests can be counted together
    run_pieces('B3_tipped30_slow_sled', epochs(0), pole_of(60, 90), d['r'], (2.5e3, 3e3, 4e3, 5e3), sense=1, n=720, corot='full', t_follow=120 * DAY)


PARTS.update(BRUN=part_brun)


def mapped(tag):
    p = os.path.join(LOGS, 'map_%s.npz' % tag)
    return dict(np.load(p)) if os.path.exists(p) else None


def cable_row(d):
    """One line of figures for a sized ring: what a break does with its pieces by the two-body formula (round 38, W9)."""
    rc = recoil(d)
    out = dict(sigma=d['sigma'], alt=d['alt'], m_cable=d['m_cable'], per_casing=d['m_cable'] / d['m_casing'], v=d['v_cable'], rec=rc, T=d['T'], build=d['alt_build'], ring_Mt=d['M_ring'] / 1e9,
               cable_Mt=d['m_cable'] * d['L'] / 1e9, strain=d['strain'], ke=0.5 * d['m_cable'] * d['L'] * d['v_cable'] ** 2, v_esc=math.sqrt(2 * GM_M / d['r']))
    for nm, v in (('slow', d['v_cable'] - rc), ('ran', d['v_cable']), ('fast', d['v_cable'] + rc)):
        en = 0.5 * v * v - GM_M / d['r']
        out['high_' + nm] = (2 * (-GM_M / (2 * en)) - d['r'] - R_M) if en < 0 else float('inf')
    return out


def part_b():
    log = Log('partB_ways_to_meet_it.txt')
    eph = ephemeris()
    res = {}
    book = book_ring()
    log('Part B.  Ways to meet the requirement, each one run.')
    log()
    # ------------------------------------------------------------------ item 1
    log('1. A CABLE THAT RUNS SLOWER THAN THE MOON\'S ESCAPE VELOCITY.')
    log()
    log('1a. How slow is slow enough (FORMULA U6).  With the Earth and the Moon on circles a piece keeps one quantity, the Jacobi constant.  The space around the Moon opens')
    log('    to the rest at one point on the line to the Earth (L1).  A piece with too little of that constant can never pass it, however long it is followed.')
    log('    %-9s %-22s %12s %14s %14s %12s' % ('ring at', 'Moon\'s distance, km', 'escape, m/s', 'cable against', 'cable with', 'L1 from the'))
    log('    %-9s %-22s %12s %14s %14s %12s' % ('', '', '', 'the orbit, m/s', 'the orbit, m/s', 'Moon, km'))
    res['limit'] = []
    for alt in (50e3, 100e3, 200e3):
        for nm, a in (('mean', 384400e3), ('nearest', 356400e3), ('furthest', 406700e3)):
            q = jacobi_limit(alt, a)
            res['limit'].append(dict(alt=alt, a=a, **q))
            log('    %-9s %-22s %12.1f %14.1f %14.1f %12.0f' % ('%.0f km' % (alt / KM), '%s, %.0f' % (nm, a / KM), q['v_escape'], q['against'], q['with_'], q['L1'] / KM))
    lim100 = min(q['against'] for q in res['limit'] if q['alt'] == 100e3)
    lim50 = min(q['against'] for q in res['limit'] if q['alt'] == 50e3)
    lim200 = min(q['against'] for q in res['limit'] if q['alt'] == 200e3)
    log('    The Moon\'s distances are the looked-up mean, least and greatest.  The cable of the ring runs against the Moon\'s turn, which is against its orbit.  So the limit for a piece')
    log('    of cable is %.0f m/s at 100 km, %.0f at 50 km and %.0f at 200 km: about 60 m/s under the escape velocity.  The Moon\'s real orbit is not a circle and the Sun pulls too,' % (lim100, lim50, lim200))
    log('    so the formula is not a proof.  Item 1b checks it with runs.')
    log()
    log('1b. The runs (SIM): 60 pieces around the equatorial ring at each speed, at 6 times through a month, the Earth, the Moon (a point with a smooth surface) and the Sun')
    log('    pulling, one year.  "Leaves the Moon" is a piece that gets more than 100,000 km from it.')
    res['B1'] = {}
    for tag, alt, nm in (('B1_100km_against', 100e3, '100 km, the cable against the Moon\'s turn'), ('B1_100km_with', 100e3, '100 km, the cable with the Moon\'s turn'), ('B1_50km_against', 50e3, '50 km, the cable against the Moon\'s turn')):
        if not have(tag):
            continue
        D = kept(tag)
        left = D['rmax_m'] > 1.0e8
        log('    Ring at %s:' % nm)
        log('    %8s %10s %12s %14s %14s %14s | %-40s' % ('m/s', 'pieces', 'leave the', 'fall on the', 'still round', 'furthest from', 'of those that leave: meet the Earth /'))
        log('    %8s %10s %12s %14s %14s %14s | %-40s' % ('', '', 'Moon', 'Moon in a year', 'the Moon', 'the Moon, km', 'inside geosynchronous / elevators / in orbit'))
        rows = []
        for b, v in enumerate(D['speeds']):
            k = D['iv'] == b
            f = D['fate'][k]; lf = left[k]; rm = D['rmin_e'][k]
            row = dict(v=float(v), n=int(k.sum()), left=int(lf.sum()), moon=int(np.sum((f == MOON) & ~lf)), m_orbit=int(np.sum(((f == M_ORBIT) | (f == E_ORBIT)) & ~lf)), far=float(D['rmax_m'][k][~lf].max()) if (~lf).any() else 0.0,
                       l_earth=int(np.sum(lf & (f == EARTH))), l_geo=int(np.sum(lf & (rm < R_GEO))), l_elev=int(np.sum(lf & (rm < R_ELEV))), l_orbit=int(np.sum(lf & (f == E_ORBIT))), l_moon=int(np.sum(lf & (f == MOON))))
            rows.append(row)
            log('    %8.0f %10d %12d %14d %14d %14s | %d / %d / %d / %d' % (v, row['n'], row['left'], row['moon'], row['m_orbit'], ('%.0f' % (row['far'] / KM)) if row['far'] else '-', row['l_earth'], row['l_geo'], row['l_elev'], row['l_orbit']))
        ok = [r_['v'] for r_ in rows if r_['left'] == 0]; bad = [r_['v'] for r_ in rows if r_['left'] > 0]
        top = max(v for v in ok if not bad or v < min(bad)) if ok else None
        res['B1'][tag] = dict(rows=rows, top=top, first_leaver=min(bad) if bad else None)
        log('    No piece left the Moon up to %s m/s; the first that did was at %s m/s.  FORMULA U6 gives %.0f (against) and %.0f (with).' % (
            '%.0f' % top if top else '-', '%.0f' % min(bad) if bad else '-', min(q['against'] for q in res['limit'] if q['alt'] == alt), min(q['with_'] for q in res['limit'] if q['alt'] == alt)))
        log()
    # ---- the sizing
    log('1c. The cable (FORMULA W1 of round 38: tools/round38_lunar_rings.body_ring, the Earth ring\'s own quadratic, CNT of 1,700 kg/m3 and 500 GPa at a lower working stress;')
    log('    casing %.0f kg/m, the casing round 38 took for the quarter-scale launch at 30 km/s).  A lower working stress is simply more cable.' % CASING)
    log('    "Fast half" is the cable\'s speed plus the recoil of a break, stress / (density x speed of sound).  The high points are those of the pieces\' first orbit (two-body).')
    hdr = ('cable', 'km up', 'stress', 'cable', 'for each', 'cable', 'recoil', 'fast half', 'limit', 'high point', 'high point', 'tension', 'built at', 'cable', 'whole ring', 'cable\'s')
    hd2 = ('', '', 'GPa', 'kg/m', 'kg casing', 'm/s', 'm/s', 'm/s', 'm/s', 'slow, km', 'fast, km', 'GN', 'km', 'Mt', 'Mt', 'energy, J')
    fmt = '    %-34s %6s %7s %9s %9s %8s %7s %10s %8s %11s %11s %8s %9s %8s %10s %10s'
    log(fmt % hdr); log(fmt % hd2)
    res['cables'] = []

    def line(name, d, lim):
        q = cable_row(d); q['name'] = name; q['limit'] = lim; q['stays'] = bool(q['v'] + q['rec'] < lim)
        res['cables'].append(q)
        hs = lambda x: ('%.0f' % (x / KM)) if np.isfinite(x) else 'leaves'
        log(fmt % (name, '%.0f' % (d['alt'] / KM), '%.2f' % (d['sigma'] / 1e9), '%.0f' % q['m_cable'], '%.2f' % q['per_casing'], '%.0f' % q['v'], '%.0f' % q['rec'], '%.0f' % (q['v'] + q['rec']), '%.0f' % lim,
                   hs(q['high_slow']), hs(q['high_fast']), '%.1f' % (q['T'] / 1e9), '%.1f' % (q['build'] / KM), '%.0f' % q['cable_Mt'], '%.0f' % q['ring_Mt'], '%.2e' % q['ke']))
        return q
    line('the book\'s (round 38)', book, lim100)
    for s in (8e9, 5e9, 3e9):
        line('CNT', slow_ring(100e3, s), lim100)
    s_star = {alt: sigma_for(alt, lim) for alt, lim in ((50e3, lim50), (100e3, lim100), (200e3, lim200))}
    qs = line('CNT, the fastest that stays', slow_ring(100e3, s_star[100e3]), lim100)
    ql = line('CNT, THE SLOWER CABLE (lead case)', slow_ring(100e3, LEAD_SIGMA), lim100)
    for s in (1.5e9, 1.0e9, 0.6e9):
        line('CNT, slower still', slow_ring(100e3, s), lim100)
    line('CNT, the fastest that stays', slow_ring(50e3, s_star[50e3]), lim50)
    line('CNT at the lead case\'s stress', slow_ring(50e3, LEAD_SIGMA), lim50)
    line('CNT, the fastest that stays', slow_ring(200e3, s_star[200e3]), lim200)
    line('CNT at the lead case\'s stress', slow_ring(200e3, LEAD_SIGMA), lim200)
    line('titanium at 0.6 GPa (round 38)', r38.body_ring(50e3, 'titanium', CASING), lim50)
    line('steel at 0.6 GPa (round 38)', r38.body_ring(50e3, 'steel', CASING), lim50)
    res['lead'] = ql; res['fastest'] = qs; res['s_star'] = {str(int(k / KM)): v for k, v in s_star.items()}
    dl = slow_ring(100e3, LEAD_SIGMA)
    log('    The momentum balance behind it (round 38, W1): cable speed = v_mom (1 + casing / cable), with v_mom close to the orbital velocity (%.0f m/s at 100 km).  A cable that runs at' % dl['v_orb'])
    log('    %.0f m/s has to be %.2f times its casing whatever it is made of; the book\'s cable is %.2f times.  What the material sets is only whether it carries the tension: %.1f GN in' % (
        dl['v_cable'], dl['m_cable'] / CASING, book['m_cable'] / CASING, dl['T'] / 1e9))
    log('    %.0f kg/m of structural cable is %.2f GPa at 1,700 kg/m3, a strength for its weight of %.2f MJ/kg.  The book\'s CNT at 12.5 GPa has %.1f times that in hand.' % (
        dl['m_struct'], dl['sigma'] / 1e9, dl['sigma'] / 1700 / 1e6, 12.5e9 / dl['sigma']))
    log('    The lead case is taken at %.1f GPa: its fast half runs at %.0f m/s, %.0f m/s under the limit of item 1a.  The stretch of the cable is %.2f%%, so the ring is built %.1f km below its height.' % (
        LEAD_SIGMA / 1e9, ql['v'] + ql['rec'], lim100 - ql['v'] - ql['rec'], 100 * ql['strain'], (100e3 - ql['build']) / KM))
    # the loads of the launch on the heavier cable (round 38's W7)
    log()
    log('1d. Whether the heavier cable still carries the fast ring\'s launch.  Round 38\'s quarter-scale launch (1,250 t on a 2.5 km sled at 30 km/s, a pull of 1,287 MN) by round 38\'s formula W7:')
    res['loads'] = []
    for name, d in (('the book\'s cable', book), ('the slower cable', dl), ('steel (round 38)', r38.body_ring(50e3, 'steel', CASING))):
        Dst = r38.stiff_at(d, 30e3)
        row = dict(name=name, turn=1287e6 / Dst, share=1 - CASING * 9e8 / Dst, dT=1287e6 / (2 * math.pi) / d['T'], margin=d['margin'])
        res['loads'].append(row)
        log('    %-20s the path turns by %.1f microradians at the sled; the tracks pass %.0f%% of the pull to the cable; the tension rises by %.2f%% with no launch line; the cable has %.3f of the tension a bulge needs.' % (
            name, row['turn'] * 1e6, 100 * row['share'], 100 * row['dT'], row['margin']))
    log('    Round 38 ran the pass in round 35\'s fine model for the book\'s cable (tracks 279 kN/m) and for steel (529 kN/m), against a rating of 574 kN/m.  The slower cable lies between:')
    log('    by its share of the pull, about %.0f kN/m [FORMULA, scaled from those two runs; the fine model was NOT run for it in this round].' % (279 + (529 - 279) * (res['loads'][1]['share'] - res['loads'][0]['share']) / (res['loads'][2]['share'] - res['loads'][0]['share'])))
    res['tracks_est'] = 279 + (529 - 279) * (res['loads'][1]['share'] - res['loads'][0]['share']) / (res['loads'][2]['share'] - res['loads'][0]['share'])
    log()
    # ------------------------------------------------------------------ item 2
    log('2. A RING WHOSE PLANE THE EARTH IS NEVER IN.  The cable as the book has it (%.0f m/s, halves at %.0f and %.0f m/s), the ring 100 km up, in every plane.' % (book['v_cable'], book['v_cable'] - recoil(book), book['v_cable'] + recoil(book)))
    log('   A plane is named by its pole, the point of the Moon that the ring\'s axis passes through.  "From the Earth" is the angle between the pole and the middle of the Moon\'s')
    log('   near side (0 N, 0 E).  At 0 degrees the ring is the limb circle (through both poles and 90 E and 90 W): from the Earth it is the rim of the Moon\'s disc.')
    log('   At 90 degrees the ring\'s plane holds the line to the Earth; the equator is one such ring.  "Turned" is where the pole lies around that line: 0 toward 90 E, 90 toward the north pole.')
    Z = mapped('B2_book_cable')
    if Z is not None and Z['done'].all():
        pl = Z['planes']; n_ = Z['n'][0, 0, 0]
        log('   SIM: %d planes, %d pieces around each ring at three speeds, at %d times through month 0, followed 200 days.  Worst time, worst of the three speeds, share of the cable:' % (len(pl), n_, Z['n'].shape[1]))
        log('   %-12s | %-26s | %-26s | %-26s | %-26s' % ('pole from', '(1) meets the Earth', '(2) inside geosynchronous', '(2) inside the elevators', '(3) in orbit after 200 d'))
        log('   %-12s | %8s %8s %8s | %8s %8s %8s | %8s %8s %8s | %8s %8s %8s' % (('the Earth',) + ('best', 'mean', 'worst') * 4))
        log('   %-12s | %-26s | %-26s | %-26s | %-26s' % ('deg', 'turn', 'of turns', 'turn', ''))
        res['map'] = []
        for th in THETAS:
            sel = pl[:, 0] == th
            row = dict(theta=th)
            cells = []
            for key in ('earth', 'geo', 'elev', 'orbit'):
                w = Z[key][sel].max(axis=(1, 2)) / n_                       # worst time and speed, for each turn
                row[key] = dict(best=float(w.min()), mean=float(w.mean()), worst=float(w.max()), by_turn=[float(x) for x in w],
                                mean_all=float(Z[key][sel].mean() / n_))
                cells += ['%.1f%%' % (100 * w.min()), '%.1f%%' % (100 * w.mean()), '%.1f%%' % (100 * w.max())]
            row['rmin'] = float(Z['rmin'][sel].min())
            res['map'].append(row)
            log('   %-12d | %8s %8s %8s | %8s %8s %8s | %8s %8s %8s | %8s %8s %8s' % (th, *cells))
        log()
        log('   The nearest that any piece came to the Earth\'s center, by the pole\'s angle from the Earth (all turns, times and speeds), km:')
        log('   ' + '   '.join('%d deg: %.0f' % (r_['theta'], r_['rmin'] / KM) for r_ in res['map']))
        nm3 = ('the slow half', 'as it ran', 'the fast half')
        log()
        log('   The same for each speed by itself: the largest angle of the pole from the Earth up to which no plane of the map fails at any turn or time ("none": even the limb circle fails).')
        log('   %-16s %22s %22s %22s %22s' % ('pieces', '(1) meets the Earth', '(2) geosynchronous', '(2) elevators', '(3) in orbit'))
        res['map_clean'] = {}
        for b in range(3):
            cells = []; res['map_clean'][nm3[b]] = {}
            for key in ('earth', 'geo', 'elev', 'orbit'):
                bad = [th for th in THETAS if Z[key][pl[:, 0] == th][:, :, b].max() > 0]
                ok_ = [th for th in THETAS if not bad or th < min(bad)]
                res['map_clean'][nm3[b]][key] = max(ok_) if ok_ else None
                cells.append(('%d deg' % max(ok_)) if ok_ else 'none')
            log('   %-16s %22s %22s %22s %22s' % (nm3[b], *cells))
        log('   The planes of the map are at 0, 15, 30, 45, 60, 70, 75, 80, 85 and 90 degrees, so "30" means that the planes at 30 pass and some at 45 do not.')
        log()
        log('   By the turn of the pole, for the angles where it matters (worst time, worst speed; share of the cable that fails):')
        log('   %-10s %-8s %s' % ('from Earth', 'test', ' '.join('%6d' % p_ for p_ in PSIS)))
        for th in (45, 60, 70, 75, 80, 85, 90):
            for key in ('earth', 'geo', 'elev', 'orbit'):
                r_ = [q for q in res['map'] if q['theta'] == th][0]
                log('   %-10d %-8s %s' % (th, key, ' '.join('%5.1f%%' % (100 * x) for x in r_[key]['by_turn'])))
        # the hand reasoning for the limb circle
        d = book; rec = recoil(d)
        log()
        log('   The hand reasoning for the limb circle, checked.  Pieces of the limb ring at the three speeds, 14 times, 200 days: the nearest that they come to the Earth, against the point of release.')
        j0 = int(np.where(pl[:, 0] == 0)[0][0])
        sp = Z['speeds']; times = Z['times']
        rows = []
        for b, v in enumerate(sp):
            vg, r0, rm = [], [], []
            vm_ = math.sqrt(v * v - 2 * GM_M / d['r']); ecc = d['r'] * v * v / GM_M - 1.0
            for a, t0 in enumerate(times):
                x0, v0, info = release(eph, t0, *pole_of(0, 0), d['r'], v, sense=-1, n=int(n_))
                md = eph.moon_pv(np.zeros(int(n_)) + t0)[1]
                ph = info['d'] / d['r']; th_ = info['w'] / norm(info['w'])[:, None]
                asym = -(1.0 / ecc) * ph + math.sqrt(1 - 1 / ecc ** 2) * th_          # the direction it has once it is clear of the Moon (two-body)
                vg.append(norm(md + vm_ * asym)); r0.append(norm(x0)); rm.append(Z['rmin'][j0, a, b])
            vg = np.concatenate(vg); r0 = np.concatenate(r0); rm = np.concatenate(rm)
            vc = np.sqrt(GM_E / r0); ve = math.sqrt(2.0) * vc
            c1 = vg < vc; c2 = (vg >= vc) & (vg < ve); c3 = vg >= ve
            row = dict(v=float(v), n=int(len(vg)), vg=[float(vg.min()), float(vg.max())])
            for nm_, c in (('slower', c1), ('bound', c2), ('free', c3)):
                row[nm_] = dict(n=int(c.sum()), nearest=float(rm[c].min()) if c.any() else None, inside=int(np.sum(c & (rm < 0.99 * r0))))
            rows.append(row)
            f_ = lambda q: ('%d pieces, nearest %.0f km, %d come more than 1%% nearer than their release' % (q['n'], q['nearest'] / KM, q['inside'])) if q['n'] else 'no pieces'
            log('   %5.0f m/s: once clear of the Moon they move around the Earth at %.2f to %.2f km/s (a circular orbit there: %.2f, escape: %.2f).' % (v, vg.min() / KM, vg.max() / KM, vc.mean() / KM, ve.mean() / KM))
            log('      slower than a circular orbit: %s' % f_(row['slower']))
            log('      faster than circular, slower than escape (by themselves these stay in orbit around the Earth): %s' % f_(row['bound']))
            log('      faster than escape: %s' % f_(row['free']))
        res['limb_check'] = rows
    # ------------------------------------------------------------------ item 3
    log()
    log('3. THE RING\'S HEIGHT AND ITS CABLE SPEED AS FREE CHOICES, WITH 1 AND 2.  Rings through 90 E and 90 W, tipped about that line toward the Earth: "tipped 0" is the equator,')
    log('   "tipped 90" the limb circle.  These are the planes that still hold the Moon\'s direction of motion (Part C).  Worst time of month 0, share of the cable that fails.')
    for tag, title in (('B3_book_cable', 'the book\'s cable, against the Moon\'s turn'), ('B3_book_cable_with', 'the book\'s cable, with the Moon\'s turn'), ('B3_between', 'cables between the book\'s and the slower one')):
        Z = mapped(tag)
        if Z is None or not Z['done'].all():
            continue
        n_ = Z['n'][0, 0, 0]; sp = Z['speeds']; pl = Z['planes']
        log()
        log('   %s (%d pieces a ring, %d times, 200 days):' % (title, n_, Z['n'].shape[1]))
        log('   %-22s %-9s %s' % ('speed of the pieces', 'test', ' '.join('%9s' % ('tipped %d' % (90 - th)) for th in pl[:, 0])))
        res[tag] = []
        for b in np.argsort(sp):
            v = sp[b]
            for key in ('earth', 'geo', 'elev', 'orbit'):
                w = Z[key][:, :, b].max(1) / n_
                res[tag].append(dict(v=float(v), test=key, worst=[float(x) for x in w], mean=[float(x) for x in Z[key][:, :, b].mean(1) / n_]))
                log('   %-22s %-9s %s' % ('%.0f m/s (%+.0f over escape)' % (v, v - math.sqrt(2 * GM_M / book['r'])) if key == 'earth' else '', key, ' '.join('%8.1f%%' % (100 * x) for x in w)))
    for name in ('with', 'against'):
        Z = mapped('B3_sled_%s' % name)
        if Z is None or not Z['done'].all():
            continue
        n_ = Z['n'][0, 0, 0]; sp = Z['speeds']; pl = Z['planes']
        log()
        log('   The sled or its load let go on those rings, moving %s the Moon\'s turn (%d places, %d times, 120 days).  Degrees of the ring that are closed at the worst time:' % (name, n_, Z['n'].shape[1]))
        log('   %-22s %-9s %s' % ('speed over the casing', 'test', ' '.join('%9s' % ('tipped %d' % (90 - th)) for th in pl[:, 0])))
        res['sled_' + name] = []
        for b, v in enumerate(sp):
            for key, lim in (('earth', R_HIT), ('geo', R_GEO), ('elev', R_ELEV)):
                w = np.array([max(arcs(Z['rmin'][j, a, b].astype(float), lim)[0] for a in range(Z['n'].shape[1])) for j in range(len(pl))])
                res['sled_' + name].append(dict(v=float(v), test=key, widest=[float(x) for x in w]))
                log('   %-22s %-9s %s' % (('%.1f km/s' % (v / KM)) if key == 'earth' else '', key, ' '.join('%9.2f' % x for x in w)))
            w = Z['orbit'][:, :, b].max(1)
            res['sled_' + name].append(dict(v=float(v), test='orbit', worst=[int(x) for x in w]))
            log('   %-22s %-9s %s' % ('', 'orbit, n', ' '.join('%9d' % x for x in w)))
        # where on the ring the closed stretch of the slowest load is: the angle between the load's heading there and the Moon's own motion
        head = []
        for j in range(len(pl)):
            ws = [arcs(Z['rmin'][j, a, 0].astype(float), R_ELEV) for a in range(Z['n'].shape[1])]
            a_ = int(np.argmax([q[0] for q in ws]))
            if ws[a_][1] is None:
                head.append(float('nan')); continue
            x0, v0, info = release(eph, Z['times'][a_], *pole_of(pl[j, 0], pl[j, 1]), book['r'], sp[0], sense=(1 if name == 'with' else -1), n=int(n_), corot='full')
            i_ = int(round(ws[a_][1] / (360.0 / n_))) % int(n_)
            md = eph.moon_pv(np.array([Z['times'][a_]]))[1][0]
            head.append(math.degrees(math.acos(max(-1.0, min(1.0, float(info['w'][i_].dot(md)) / (np.linalg.norm(info['w'][i_]) * np.linalg.norm(md)))))))
        res['sled_' + name].append(dict(v=float(sp[0]), test='heading', heading=head))
        log('   %-22s %-9s %s' % ('%.1f km/s: the middle of' % (sp[0] / KM), 'heading', ' '.join('%9.0f' % x for x in head)))
        log('   %-22s %-9s (degrees between the load\'s heading as it comes off there and the Moon\'s own motion)' % ('the closed stretch', ''))
        e25 = book['r'] * sp[0] ** 2 / GM_M - 1.0
        log('   The Moon\'s pull turns a load this slow by asin(1 / e) = %.0f degrees more as it leaves (e = r V^2 / GM - 1 = %.2f), so those loads end up moving straight against the Moon\'s' % (math.degrees(math.asin(1 / e25)), e25))
        log('   motion, and leave the Moon with sqrt(V^2 - 2 GM / r) = %.2f km/s, about the Moon\'s own speed.  They are left almost at rest about the Earth and fall to it (U7).' % (math.sqrt(sp[0] ** 2 - 2 * GM_M / book['r']) / KM))
        res['sled_' + name].append(dict(test='turn', turn=math.degrees(math.asin(1 / e25)), vinf=math.sqrt(sp[0] ** 2 - 2 * GM_M / book['r'])))
    if have('B3_tipped30_slow_sled'):
        Ds = kept('B3_tipped30_slow_sled')
        nt, nv = len(Ds['times']), len(Ds['speeds'])
        rm = Ds['rmin_e'].reshape(nt, nv, 720); fate = Ds['fate'].reshape(nt, nv, 720)
        log()
        log('   The slow band on the ring tipped 30 degrees, piece by piece (720 places, 28 times, the sled moving with the Moon\'s turn): degrees of the ring closed, least and most through the month.')
        log('   %-10s %22s %22s %22s %26s' % ('V, km/s', '(1) meets the Earth', '(2) elevators', '(3) in orbit', 'any of the three tests'))
        res['tipped30_slow'] = []
        for b, V in enumerate(Ds['speeds']):
            c1 = (fate[:, b] == EARTH).sum(1) * 0.5; c2 = (rm[:, b] < R_ELEV).sum(1) * 0.5; c3 = (fate[:, b] == E_ORBIT).sum(1) * 0.5
            ca = ((rm[:, b] < R_ELEV) | (fate[:, b] == E_ORBIT) | (fate[:, b] == EARTH)).sum(1) * 0.5
            res['tipped30_slow'].append(dict(V=float(V), earth=[float(c1.min()), float(c1.max())], elev=[float(c2.min()), float(c2.max())], orbit=[float(c3.min()), float(c3.max())], any=[float(ca.min()), float(ca.max())]))
            log('   %-10.1f %22s %22s %22s %26s' % (V / KM, '%.0f to %.0f' % (c1.min(), c1.max()), '%.0f to %.0f' % (c2.min(), c2.max()), '%.0f to %.0f' % (c3.min(), c3.max()), '%.0f to %.0f' % (ca.min(), ca.max())))
    log()
    log('   What a tipped ring costs the ring itself.  Its plane has to turn with the Moon, so the cable has to be pushed sideways with 2 x (the Moon\'s turn) x (momentum velocity)')
    log('   x sin(tilt to the equator) on each kilogram of ring at the points furthest from the equator (FORMULA W6 of round 38).  The terrain is round 38\'s grid along the ring.')
    log('   %-12s %14s %14s | %-30s | %-30s' % ('tipped, deg', 'highest ground', 'mean ground', 'the book\'s cable', 'the slower cable'))
    log('   %-12s %14s %14s | %14s %15s | %14s %15s' % ('', 'under it, m', 'm', 'sideways, N/m', 'of casing weight', 'sideways, N/m', 'of casing weight'))
    res['tipped_cost'] = []
    dslow = slow_ring(100e3, LEAD_SIGMA)
    for th in FAMILY:
        pole = pole_of(th, 90)
        p, P, Tn, s_ = ring_points(pole[0], pole[1], 2880)
        hh = r38.height(np.degrees(np.arcsin(np.clip(P[:, 2], -1, 1))), np.degrees(np.arctan2(P[:, 1], P[:, 0])) % 360.0)
        si = math.sin(math.radians(90 - th))
        fb = 2 * r38.W_MOON * book['v_mom'] * si * book['m_ring']; fs = 2 * r38.W_MOON * dslow['v_mom'] * si * dslow['m_ring']
        wk = CASING * book['g_net']
        res['tipped_cost'].append(dict(tip=90 - th, h_max=float(hh.max()), h_mean=float(hh.mean()), f_book=fb, f_slow=fs, weight=wk))
        log('   %-12d %14.0f %14.0f | %14.1f %14.2f%% | %14.1f %14.2f%%' % (90 - th, hh.max(), hh.mean(), fb, 100 * fb / wk, fs, 100 * fs / wk))
    log('   A sled at 30 km/s on a ring tipped by 90 degrees is pushed sideways with 2 x %.4e x 30,000 = %.3f m/s2 (%.3f g), as round 38 found for a ring over the poles.' % (r38.W_MOON, 2 * r38.W_MOON * 30e3, 2 * r38.W_MOON * 30e3 / 9.807))
    D_ = 384400e3
    lo_, la_, _ = sub_earth(eph, np.arange(0, 40 * YEAR, 6 * 3600.0))
    reach = float(np.sqrt(lo_ ** 2 + la_ ** 2).max())
    log()
    log('   FORMULA U7 for a fast load on any ring.  It leaves on a nearly straight line in the ring\'s plane.  That plane passes the Earth\'s center at (distance) x cos(angle between')
    log('   the pole and the Earth).  The Earth wanders up to %.1f degrees from the middle of the near side (the librations, 40 years of the run).  So a straight path misses the Earth and its air' % reach)
    res['wander'] = reach
    for nm, R_ in (('the Earth and its air', R_HIT), ('the geosynchronous distance', R_GEO), ('the elevators\' height', R_ELEV)):
        a_ = math.degrees(math.asin(R_ / 356400e3))
        log('   %-30s if the pole is within %.1f degrees of the Earth\'s place, so within %.1f degrees of the middle of the near side: a ring tipped by %.1f degrees or more.' % (nm, 90 - a_, 90 - a_ - reach, a_ + reach))
        res['tip_' + nm] = a_ + reach
    # the same for the rings through 90 E and 90 W, with the Earth's place and distance at every 6 hours of the 40 years
    lo_, la_, di_ = sub_earth(eph, np.arange(0, 40 * YEAR, 6 * 3600.0))
    ev = np.stack((np.cos(np.radians(la_)) * np.cos(np.radians(lo_)), np.cos(np.radians(la_)) * np.sin(np.radians(lo_)), np.sin(np.radians(la_))), 1)
    res['tip_family'] = {}
    cells = []
    for nm, R_ in (('the Earth and its air', R_HIT), ('the geosynchronous distance', R_GEO), ('the elevators\' height', R_ELEV)):
        need = None
        for tip in np.arange(0.0, 90.01, 0.1):
            pv = np.array([math.sin(math.radians(tip)), 0.0, math.cos(math.radians(tip))])
            if np.all(np.abs(ev @ pv) * di_ > R_):
                need = float(tip); break
        res['tip_family'][nm] = need
        cells.append('%s: %.1f degrees' % (nm, need))
    log('   For the rings through 90 E and 90 W only the Earth\'s wandering north and south counts in full, and less tip is needed.  The least tip at which the ring\'s plane stays')
    log('   further from the Earth\'s center than each distance at every moment of the 40 years: %s.' % '; '.join(cells))
    # ------------------------------------------------------------------ item 4
    c = math.sqrt(500e9 / 1700.0)
    log()
    log('4. A BREAK THAT IS STEERED (FORMULA; nothing here was run).')
    log('   When a cable parts, the loss of tension travels along it at the speed of sound in it, sqrt(E / density) = %.0f m/s.  It is round the ring\'s %.0f km in %.0f s each way.' % (c, book['L'] / KM, book['L'] / 2 / c))
    log('   A piece with no tension goes straight on along the tangent.  So within about %.0f minutes the whole cable is leaving, each part along its own tangent, in every direction' % (book['L'] / 2 / c / 60))
    log('   of the ring\'s plane.  In that time the Moon turns %.4f degrees and moves %.0f km.  Nothing done after the break can aim the pieces: where a piece goes was fixed by where it was.' % (
        math.degrees(r38.W_MOON * book['L'] / 2 / c), 1.022 * book['L'] / 2 / c))
    log('   Cutting charges, or the cable made in lengths, decide how long the pieces are.  They do not change a piece\'s speed or direction: a length keeps the cable\'s speed, and its')
    log('   ends draw in toward its middle.  Cuts fired all around at once do one useful thing: no long half is left to draw back as a whole, so the spread of the pieces\' speeds falls')
    log('   from plus and minus the recoil (%.0f m/s for the book\'s cable, %.0f m/s for the slower cable) toward zero.  And they do one harmful thing: they throw their own debris at' % (recoil(book), recoil(slow_ring(100e3, LEAD_SIGMA))))
    log('   up to 1 to 3 km/s in every direction (Part A item 2).  On a cable that is meant to stay at the Moon, that debris is the one thing that could leave it.')
    log('   What can be promised: with the slower cable and no explosive cutters, nothing of the cable leaves the Moon.  What cannot: that a faster cable\'s pieces miss the Earth by timing or cutting.')
    # ------------------------------------------------------------------ item 5
    log()
    log('5. ANYTHING ELSE: what becomes, later, of pieces that are not at the Moon (SIM).')
    res['later'] = {}
    if have('X_orbit_20y'):
        D = kept('X_orbit_20y'); f = D['fate']; n = len(f)
        tE = D['t'][f == EARTH] / YEAR; tM = D['t'][f == MOON] / YEAR; tA = D['t'][f == AWAY] / YEAR
        gone_t = np.sort(D['t'][f != E_ORBIT] / YEAR)
        half = float(gone_t[n // 2]) if len(gone_t) > n // 2 else None
        res['later']['orbit'] = dict(n=n, earth=int(np.sum(f == EARTH)), moon=int(np.sum(f == MOON)), away=int(np.sum(f == AWAY)), still=int(np.sum(f == E_ORBIT)), geo=int(np.sum(D['rmin_e'] < R_GEO)),
                                     elev=int(np.sum(D['rmin_e'] < R_ELEV)), half=half)
        log('   a. The %d pieces of the equatorial ring (as the book has it; months 0 to 3 of Part A) that were still in orbit around the Earth a year after the break, followed 20 years more:' % n)
        log('      %d meet the Earth (%.1f%%), %d fall on the Moon (%.1f%%), %d leave (%.1f%%), %d are still in orbit (%.1f%%).  %d of them (%.1f%%) pass inside the geosynchronous distance in those years' % (
            np.sum(f == EARTH), 100 * np.mean(f == EARTH), np.sum(f == MOON), 100 * np.mean(f == MOON), np.sum(f == AWAY), 100 * np.mean(f == AWAY), np.sum(f == E_ORBIT), 100 * np.mean(f == E_ORBIT),
            np.sum(D['rmin_e'] < R_GEO), 100 * np.mean(D['rmin_e'] < R_GEO)))
        log('      and %d (%.1f%%) inside the elevators\' height.  %s' % (np.sum(D['rmin_e'] < R_ELEV), 100 * np.mean(D['rmin_e'] < R_ELEV),
                                                                   ('Half of them are gone from orbit %.1f years after that first year.' % half) if half else 'Fewer than half are gone from orbit in the 20 years.'))
        if len(tE):
            log('      Those that meet the Earth do so %.2f to %.1f years after the first year (half within %.1f years).' % (tE.min(), tE.max(), np.median(tE)))
    for tag, nm in (('X_away_equator', 'the equatorial ring'), ('X_away_limb', 'the limb ring')):
        if not have(tag):
            continue
        D = kept(tag); f = D['fate']; n = len(f); rm = D['rmin_e']
        back = rm < 1.5e9
        res['later'][tag] = dict(n=n, earth=int(np.sum(f == EARTH)), moon=int(np.sum(f == MOON)), back=int(back.sum()), within_moon=int(np.sum(rm < 4.1e8)), geo=int(np.sum(rm < R_GEO)), elev=int(np.sum(rm < R_ELEV)),
                                 t_back=[float(x) for x in np.percentile(D['t_rmin'][back] / YEAR, [0, 50, 100])] if back.any() else [], nearest=float(rm.min()))
        log('   %s. %d pieces of %s that had left the Earth and the Moon (3 million km out), followed %d years more with the Sun, the Earth and the Moon pulling (no other planet):' % ('b' if 'equator' in tag else 'c', n, nm, X_YEARS))
        log('      %d (%.1f%%) come back within 1.5 million km of the Earth, %d (%.1f%%) within the Moon\'s distance, %d inside the elevators\' height, %d inside the geosynchronous distance;' % (
            back.sum(), 100 * back.mean(), np.sum(rm < 4.1e8), 100 * np.mean(rm < 4.1e8), np.sum(rm < R_ELEV), np.sum(rm < R_GEO)))
        log('      %d meet the Earth and %d the Moon in the %d years.  The nearest that any came: %.0f km.%s' % (np.sum(f == EARTH), np.sum(f == MOON), X_YEARS, rm.min() / KM,
                                                                                                     ('  The returns come %.0f to %.0f years after (half by %.0f).' % tuple(res['later'][tag]['t_back'][i] for i in (0, 2, 1))) if back.any() else ''))
    log('   d. Looked up: Castro-Cisneros, Malhotra and Rosengren (2025) followed 6,000 bodies launched from the Moon at 2.38 to 6 km/s for 100,000 years with all the planets:')
    log('      22.6%% met the Earth, half of those within about 10,000 years.  The pieces of the book\'s cable move at %.2f to %.2f km/s at the ring, inside that range of speeds.' % (
        (book['v_cable'] - recoil(book)) / KM, (book['v_cable'] + recoil(book)) / KM))
    log('      So a piece that leaves the Earth and the Moon has not gone for good.  It is on an orbit around the Sun that crosses the Earth\'s.')
    jsave(res, 'partB.json')
    log.close()


PARTS.update(B=part_b)


# ----------------------------------------------------------------------------------------------------------------------
# The pieces that stay at the Moon: the kept runs for Part D
# ----------------------------------------------------------------------------------------------------------------------
def run_long(tag, make, segments, seg_days, eph=None, budget=480.0, **kw):
    """Pieces at the Moon followed in segments of seg_days, kept after each segment in moon_<tag>.npz, so that a run
    that is stopped goes on where it stopped.  make() gives d0, w0, t0 and a dict of labels.  After each segment the
    two-body low and high points and the tilt to the equator of the pieces still up are kept (peri, apo, inc)."""
    path = os.path.join(LOGS, 'moon_%s.npz' % tag)
    eph = ephemeris() if eph is None else eph
    if os.path.exists(path):
        D = dict(np.load(path))
        if D['peri'].shape[0] < segments + 1:                      # a run that is being carried on past its first length
            pad = np.full((segments + 1 - D['peri'].shape[0], D['peri'].shape[1]), np.nan)
            for k in ('peri', 'apo', 'inc'):
                D[k] = np.concatenate((D[k], pad))
    else:
        d0, w0, t0, lab = make()
        N = len(d0)
        D = dict(fate=np.full(N, M_ORBIT, np.int8), t=np.zeros(N), low=norm(d0), high=norm(d0), latmax=np.zeros(N), v_end=np.zeros(N), df=d0.copy(), wf=w0.copy(), tf=np.zeros(N) + t0,
                 lat=np.full(N, np.nan), lon=np.full(N, np.nan), ang=np.full(N, np.nan), t0=np.zeros(N) + t0, seg=np.array(0), wall=np.array(0.0),
                 peri=np.full((segments + 1, N), np.nan), apo=np.full((segments + 1, N), np.nan), inc=np.full((segments + 1, N), np.nan), **lab)
        q, Q, hh = elements_moon(d0, w0)
        Z = eph.frame(D['t0'])[2]
        D['peri'][0], D['apo'][0], D['inc'][0] = q, Q, np.degrees(np.arccos(np.clip(np.abs(dot(hh, Z)), 0, 1)))
    t_w = time.time()
    while int(D['seg']) < segments and time.time() - t_w < budget:
        up = np.where(D['fate'] == M_ORBIT)[0]
        if not len(up):
            D['seg'] = np.array(segments); break
        R = fly_moon(eph, D['tf'][up], D['df'][up], D['wf'][up], seg_days * DAY, **kw)
        D['fate'][up] = R['fate']; D['t'][up] += R['t']; D['low'][up] = np.minimum(D['low'][up], R['low']); D['high'][up] = np.maximum(D['high'][up], R['high'])
        D['latmax'][up] = np.maximum(D['latmax'][up], R['latmax']); D['v_end'][up] = R['v_end']; D['df'][up] = R['df']; D['wf'][up] = R['wf']; D['tf'][up] = R['tf']
        for k in ('lat', 'lon', 'ang'):
            D[k][up] = R[k]
        sg = int(D['seg']) + 1
        still = up[R['fate'] == M_ORBIT]
        if len(still):
            q, Q, hh = elements_moon(D['df'][still], D['wf'][still])
            Z = eph.frame(D['tf'][still])[2]
            D['peri'][sg, still], D['apo'][sg, still], D['inc'][sg, still] = q, Q, np.degrees(np.arccos(np.clip(np.abs(dot(hh, Z)), 0, 1)))
        D['seg'] = np.array(sg); D['wall'] = np.array(float(D['wall']) + time.time() - t_w)
        np.savez_compressed(path, **D)
        print('   %s: segment %d of %d (%g days each) done, %d of %d still up, %.0f s' % (tag, sg, segments, seg_days, len(still), len(D['fate']), time.time() - t_w), flush=True)
    return D, int(D['seg']) >= segments


def moon_done(tag):
    path = os.path.join(LOGS, 'moon_%s.npz' % tag)
    return dict(np.load(path)) if os.path.exists(path) else None


def make_ring(eph, times, radius, speeds, n, sense=-1, pole=(90.0, 0.0)):
    def make():
        dd, ww, tt, iv, lo = [], [], [], [], []
        for a, t0 in enumerate(times):
            for b, sp in enumerate(speeds):
                x0, v0, info = release(eph, t0, pole[0], pole[1], radius, sp, sense=sense, n=n, offset=0.5 * a)
                dd.append(info['d']); ww.append(info['w']); tt.append(np.zeros(n) + t0); iv.append(np.zeros(n, np.int32) + b); lo.append(info['lon'])
        return np.concatenate(dd), np.concatenate(ww), np.concatenate(tt), dict(iv=np.concatenate(iv), lon0=np.concatenate(lo), speeds=np.array(speeds, float))
    return make


D_CASES = ('slow_cable', 'slower_cable', 'steel', 'titanium')
D_SEGS = 6                       # segments of 30 days: 180 days for the cable slower still, twice that for the steel and titanium rings (round 38 had 180 days)


def d_case(name):
    """The rings whose pieces stay at the Moon: the ring sized by round 38's functions, and the three speeds of a break."""
    if name == 'slow_cable':
        d = slow_ring(100e3, LEAD_SIGMA)
    elif name == 'slower_cable':
        d = slow_ring(100e3, 1.0e9)
    elif name == 'steel':
        d = r38.body_ring(50e3, 'steel', CASING)
    else:
        d = r38.body_ring(50e3, 'titanium', CASING)
    rc = recoil(d)
    return d, (d['v_cable'] - rc, d['v_cable'], d['v_cable'] + rc)


def part_drun():
    """The kept runs for Part D.  Each call works for about eight minutes and keeps what it has; call it again until it
    says that every run is complete."""
    eph = ephemeris(); F = lunar_field()
    t_w = time.time(); todo = False
    # round 38's six steel pieces in its own setting: the Moon alone with its uneven gravity, no Earth and no Sun
    spin = CircEph(n=0.0, spin=r38.W_MOON)
    d38 = r38.body_ring(50e3, 'steel', 1000.0); rc38 = 0.6e9 / (7850 * math.sqrt(200e9 / 7850))

    def six():
        x0, v0, info = release(spin, 0.0, 90.0, 0.0, d38['r'], 1.0, sense=-1, n=4, corot='none')
        dd = np.concatenate((info['d'], info['d'][[0, 2]])); sp = np.array([d38['v_cable']] * 4 + [d38['v_cable'] - rc38] * 2)
        return dd, np.concatenate((info['w'], info['w'][[0, 2]])) * sp[:, None], np.zeros(6), dict(iv=np.array([1, 1, 1, 1, 0, 0], np.int32), lon0=np.concatenate((info['lon'], info['lon'][[0, 2]])), speeds=sp)
    def low_rings():
        a = make_ring(eph, (0.0,), R_M + 50e3, d_case('steel')[1], 72)(); b = make_ring(eph, (0.0,), R_M + 50e3, d_case('titanium')[1], 72)()
        return np.concatenate((a[0], b[0])), np.concatenate((a[1], b[1])), np.concatenate((a[2], b[2])), dict(iv=np.concatenate((a[3]['iv'], b[3]['iv'] + 3)), lon0=np.concatenate((a[3]['lon0'], b[3]['lon0'])),
                                                                                                             speeds=np.concatenate((a[3]['speeds'], b[3]['speeds'])))
    for tag, mk, segs, days, kw in (
            ('slow_cable', make_ring(eph, (0.0, 7 * DAY), R_M + 100e3, d_case('slow_cable')[1], 120), 24, 30.0, dict(field=F, ds=0.1)),
            ('low_rings', low_rings, 2 * D_SEGS, 30.0, dict(field=F, ds=0.1)),
            ('slower_cable', make_ring(eph, (0.0,), R_M + 100e3, d_case('slower_cable')[1], 72), D_SEGS, 30.0, dict(field=F, ds=0.1)),
            ('r38_six', six, 2, 30.0, dict(eph=spin, gm=(0.0, r38.GM_MOON, 0.0), field=F, ds=0.05)),
            ('slow_cable_point_moon', make_ring(eph, (0.0, 7 * DAY), R_M + 100e3, d_case('slow_cable')[1], 120), 6, 30.0, dict(field=None, terrain=False, ds=0.1)),
            ('low_rings_ds0.05', low_rings, 1, 30.0, dict(field=F, ds=0.05))):
        left = 480.0 - (time.time() - t_w)
        if left < 30:
            todo = True; break
        D, full = run_long(tag, mk, segs, days, budget=left, **kw)
        todo = todo or not full
    print('DRUN: %s' % ('MORE TO DO, run it again' if todo else 'every run is complete'), flush=True)


PARTS.update(DRUN=part_drun)


def part_d():
    log = Log('partD_pieces_that_stay.txt')
    res = {}
    KMDEG = math.pi * R_M / 180.0 / KM
    log('Part D.  The pieces that stay at the Moon (SIM, U8): pieces let go around an equatorial ring and followed from the Moon\'s center with the Moon\'s uneven gravity')
    log('(LP165P to degree 100 on a grid, within 20 degrees of the equator and up to 12,000 km), its terrain (round 38\'s grid from the laser altimeter), and the pull of the')
    log('Earth and the Sun.  A piece is down when its path meets the ground.  ds 0.1 (a part of it again at 0.05, below).  The pieces are points: a real piece has a length,')
    log('and its ends are not followed.  A piece that goes more than 20 degrees from the equator gets the Moon as a smooth point while it is there.')
    log()
    # round 38's six pieces
    D = moon_done('r38_six')
    if D is not None:
        old = json.load(open(os.path.join(ROOT, 'runs', 'round38_logs', 'pieces_steel.json')))
        log('0. Round 38\'s six steel pieces in round 38\'s own setting (the Moon alone, no Earth and no Sun), flown with this round\'s tools for %d days.  Round 38 worked in the plane' % (int(D['seg']) * 30))
        log('   of the equator with the equator\'s terrain; here the pieces are free to leave that plane and meet whatever terrain is under them.')
        log('   %-10s %-10s | %-44s | %-44s' % ('let go at', 'speed', 'this round', 'round 38 (180 days)'))
        res['six'] = []
        order = [0, 1, 2, 3, 4, 5]
        for i in order:
            o = old[i]
            mine = ('down after %.1f days at %.1f E, %.2f N, %.0f m/s' % (D['t'][i] / DAY, D['lon'][i], D['lat'][i], D['v_end'][i])) if D['fate'][i] == MOON else 'still up; lowest %.1f km, highest %.1f km' % (
                (D['low'][i] - R_M) / KM, (D['high'][i] - R_M) / KM)
            theirs = ('down after %.1f days at %.1f E, %.0f m/s' % (o['t'] / DAY, o['lon'], o['v'])) if o['t'] is not None else 'still up; lowest %.1f km, highest %.1f km' % ((o['r_min'] - R_M) / KM, (o['r_max'] - R_M) / KM)
            res['six'].append(dict(lon0=float(D['lon0'][i]), v=float(D['speeds'][i]), fate=int(D['fate'][i]), t=float(D['t'][i]), low=float(D['low'][i]), high=float(D['high'][i]), r38_t=o['t'], r38_low=o['r_min'], r38_high=o['r_max']))
            log('   %-10.0f %-10.1f | %-44s | %-44s' % (D['lon0'][i], D['speeds'][i], mine, theirs))
        log()
    cases = (('slow_cable', 'THE SLOWER CABLE (the lead case): CNT at %.1f GPa, 100 km up' % (LEAD_SIGMA / 1e9)), ('slower_cable', 'A CABLE SLOWER STILL: CNT at 1.0 GPa, 100 km up'),
             ('steel', 'ROUND 38\'S STEEL RING, 50 km up'), ('titanium', 'ROUND 38\'S TITANIUM RING, 50 km up'))
    names = ('the slow half', 'as the cable ran', 'the fast half')
    for k_, (case, title) in enumerate(cases):
        D = moon_done('low_rings' if case in ('steel', 'titanium') else case)
        if D is None:
            continue
        if case in ('steel', 'titanium'):
            off = 0 if case == 'steel' else 3
            pick = (D['iv'] >= off) & (D['iv'] < off + 3)
            D = {k: (v[pick] if (v.ndim == 1 and len(v) == len(pick)) else (v[pick] if (v.ndim == 2 and v.shape[0] == len(pick)) else (v[:, pick] if (v.ndim == 2 and v.shape[1] == len(pick)) else v))) for k, v in D.items()}
            D['iv'] = D['iv'] - off
        d, sp = d_case(case)
        days = int(D['seg']) * 30
        n_all = len(D['fate'])
        res[case] = dict(days=days, n=n_all, m_cable=d['m_cable'], v=sp, classes=[])
        log('%d. %s.  Cable %.0f kg/m at %.0f m/s, recoil %.0f m/s; the Moon\'s escape velocity there %.0f m/s.  %d pieces, followed %d days.' % (
            k_ + 1, title, d['m_cable'], d['v_cable'], recoil(d), math.sqrt(2 * GM_M / d['r']), n_all, days))
        marks = [m_ for m_ in (1, 3, 10, 30, 90, 180, 360, 540, 720) if m_ <= days]
        log('   %-18s %7s %6s %10s %10s | %s | %8s %8s | %10s' % ('pieces', 'm/s', 'n', 'first low', 'first high', ' '.join('%6s' % ('%dd' % m_) for m_ in marks), 'still up', 'left the', 'half are'))
        log('   %-18s %7s %6s %10s %10s | %s | %8s %8s | %10s' % ('', '', '', 'point, km', 'point, km', ' '.join('%6s' % 'down' for m_ in marks), '', 'Moon', 'down in'))
        for b in range(3):
            k = D['iv'] == b
            f = D['fate'][k]; t = D['t'][k] / DAY
            down = f == MOON
            cnt = [int(np.sum(down & (t <= m_))) for m_ in marks]
            n = int(k.sum())
            half = ('%.1f d' % np.sort(t[down])[n // 2]) if down.sum() > n // 2 else '> %d d' % days
            en = 0.5 * sp[b] ** 2 - GM_M / d['r']
            hi0 = 2 * (-GM_M / (2 * en)) - d['r'] - R_M
            row = dict(name=names[b], v=sp[b], n=n, high0=hi0, down=cnt, marks=marks, up=int(np.sum(f == M_ORBIT)), left=int(np.sum(f == LEFT_MOON)), half=half,
                       t_first=float(t[down].min()) if down.any() else None)
            res[case]['classes'].append(row)
            log('   %-18s %7.0f %6d %10.0f %10.0f | %s | %8d %8d | %10s' % (names[b], sp[b], n, d['alt'] / KM, hi0 / KM, ' '.join('%6d' % c for c in cnt), row['up'], row['left'], half))
        down = D['fate'] == MOON
        if down.any():
            la = D['lat'][down]; lo = D['lon'][down]; v = D['v_end'][down]; an = D['ang'][down]; t = D['t'][down] / DAY
            hist = np.histogram(lo, bins=np.arange(0, 361, 30))[0]
            res[case].update(n_down=int(down.sum()), lat=[float(la.min()), float(la.max())], lat_rms=float(np.sqrt(np.mean(la ** 2))), lat_abs95=float(np.percentile(np.abs(la), 95)), v_ground=[float(v.min()), float(np.median(v)), float(v.max())],
                             ang=[float(an.min()), float(np.median(an)), float(an.max())], lon_hist=[int(x) for x in hist], t=[float(t.min()), float(np.median(t)), float(t.max())])
            log('   The %d that came down (of %d): at latitudes from %+.2f to %+.2f degrees (north positive; %+.0f to %+.0f km from the equator; 95%% within %.2f degrees, %.0f km), after %.2f to %.1f days.' % (
                down.sum(), n_all, la.min(), la.max(), la.min() * KMDEG, la.max() * KMDEG, np.percentile(np.abs(la), 95), np.percentile(np.abs(la), 95) * KMDEG, t.min(), t.max()))
            log('   They meet the ground at %.0f to %.0f m/s (half of them above %.0f).  The steepest came in %.1f degrees below level, half of them under %.1f; %d of them were level or rising when they met higher ground.' % (
                v.min(), v.max(), np.median(v), max(an.max(), 0.0), max(np.median(an), 0.0), int(np.sum(an <= 0))))
            log('   Where, by east longitude in bands of 30 degrees from 0: %s.' % ' '.join('%d' % x for x in hist))
        up = D['fate'] == M_ORBIT
        sg = int(D['seg'])
        res[case].update(latmax=float(D['latmax'].max()), high=float(D['high'].max()), low_up=float(D['low'][up].min()) if up.any() else None, n_up=int(up.sum()), n_left=int(np.sum(D['fate'] == LEFT_MOON)))
        log('   While they were up: the furthest that any piece went from the equator\'s plane was %.2f degrees; the highest that any went was %.0f km above the ground.' % (D['latmax'].max(), (D['high'].max() - R_M) / KM))
        if up.any():
            pe = D['peri'][sg, up]; ap = D['apo'][sg, up]; ic = D['inc'][sg, up]
            res[case].update(up_peri=[float(np.nanmin(pe)), float(np.nanmedian(pe)), float(np.nanmax(pe))], up_apo=[float(np.nanmin(ap)), float(np.nanmedian(ap)), float(np.nanmax(ap))], up_inc=[float(np.nanmin(ic)), float(np.nanmax(ic))])
            log('   The %d still up after %d days: low points %.0f to %.0f km (half below %.0f), high points %.0f to %.0f km, tilted %.2f to %.2f degrees to the equator.' % (
                up.sum(), days, (np.nanmin(pe) - R_M) / KM, (np.nanmax(pe) - R_M) / KM, (np.nanmedian(pe) - R_M) / KM, (np.nanmin(ap) - R_M) / KM, (np.nanmax(ap) - R_M) / KM, np.nanmin(ic), np.nanmax(ic)))
            trend = ['%d d: %.0f km' % (30 * s_, (np.nanmedian(D['peri'][s_, up]) - R_M) / KM) for s_ in range(0, sg + 1, max(1, sg // 6))]
            log('   The low point of those, half of them below: %s.' % '; '.join(trend))
        e_m = d['m_cable'] * d['L'] / (2 * math.pi * R_M) * 0.5 * sp[1] ** 2
        res[case].update(e_per_m=e_m, tnt_t_per_m=e_m / TNT)
        log('   The whole cable along the equator would be %.0f kg on each meter of ground with %.2e J, %.1f t of TNT on each meter (the casing of round 38: 0.2 to 0.4 t).' % (
            d['m_cable'] * d['L'] / (2 * math.pi * R_M), e_m, e_m / TNT))
        log()
    # sensitivity
    A_ = moon_done('low_rings'); B_ = moon_done('low_rings_ds0.05')
    if A_ is not None and B_ is not None and int(B_['seg']) >= 1 and int(A_['seg']) >= 1:
        days = int(B_['seg']) * 30
        a = (A_['fate'] == MOON) & (A_['t'] <= days * DAY); b = (B_['fate'] == MOON) & (B_['t'] <= days * DAY)
        dp = np.abs(A_['peri'][1] - B_['peri'][1]); dp = dp[np.isfinite(dp)]
        res['step'] = dict(days=days, coarse=int(a.sum()), fine=int(b.sum()), same=int(np.sum(a == b)), n=len(a), dperi_med=float(np.median(dp)) if len(dp) else None, dperi_max=float(dp.max()) if len(dp) else None)
        log('Step size: the steel and titanium pieces were followed with ds 0.1.  The same pieces with ds 0.05 for the first %d days: %d of %d down, against %d with ds 0.1; %d of %d have the same end;' % (
            days, b.sum(), len(b), a.sum(), np.sum(a == b), len(a)))
        if len(dp):
            log('   the low points of those still up after %d days differ by %.2f km as a median and %.1f km at the most between the two.' % (days, np.median(dp) / KM, dp.max() / KM))
    A_ = moon_done('slow_cable'); B_ = moon_done('slow_cable_point_moon')
    if A_ is not None and B_ is not None:
        days = min(int(A_['seg']), int(B_['seg'])) * 30
        a = (A_['fate'] == MOON) & (A_['t'] <= days * DAY); b = (B_['fate'] == MOON) & (B_['t'] <= days * DAY)
        res['point_moon'] = dict(days=days, full=int(a.sum()), point=int(b.sum()), n=len(a))
        log('What the uneven gravity and the terrain do: the slower cable\'s pieces with the Moon as a smooth point, %d days: %d of %d down, against %d with the uneven gravity and the terrain.' % (days, b.sum(), len(b), a.sum()))
    jsave(res, 'partD.json')
    log.close()


PARTS.update(D=part_d)


# ----------------------------------------------------------------------------------------------------------------------
# The long follows: what becomes of the pieces that are left in orbit around the Earth, and of those that leave
# ----------------------------------------------------------------------------------------------------------------------
X_YEARS = 100


def follow_on(tag, src, pick, t_more, years=40, n_max=None, **kw):
    path = os.path.join(LOGS, 'runs_%s.npz' % tag)
    if os.path.exists(path):
        return dict(np.load(path))
    X, V, T, iv = [], [], [], []
    for s_ in src:
        D = kept(s_)
        k = D['fate'] == pick
        X.append(D['xf'][k]); V.append(D['vf'][k]); T.append(D['tf'][k]); iv.append(D['iv'][k])
    X = np.concatenate(X); V = np.concatenate(V); T = np.concatenate(T); iv = np.concatenate(iv)
    if n_max and len(T) > n_max:
        k = np.random.default_rng(46).choice(len(T), n_max, replace=False)
        X, V, T, iv = X[k], V[k], T[k], iv[k]
    t_w = time.time()
    R = fly(ephemeris(years), T, X, V, t_more, verbose=4000, **kw)
    R.update(iv=iv, t0=T, r0=norm(X), wall=time.time() - t_w)
    np.savez_compressed(path, **R)
    print('   kept %s: %d pieces in %.0f s' % (tag, len(T), time.time() - t_w), flush=True)
    return R


def part_xrun():
    d = book_ring(); rec = recoil(d)
    sp = (d['v_cable'] - rec, d['v_cable'], d['v_cable'] + rec)
    follow_on('X_orbit_20y', ['A1_month%02d' % k for k in range(4)], E_ORBIT, 20 * YEAR)
    run_pieces('X_limb_ring', epochs(0)[::7], pole_of(0, 0), d['r'], sp, n=360)
    follow_on('X_away_equator', ['A1_month00'], AWAY, X_YEARS * YEAR, years=X_YEARS + 3, n_max=3000, far=1e30, tau_cap=2.0e6)
    follow_on('X_away_limb', ['X_limb_ring'], AWAY, X_YEARS * YEAR, years=X_YEARS + 3, n_max=3000, far=1e30, tau_cap=2.0e6)


PARTS.update(XRUN=part_xrun)


# ----------------------------------------------------------------------------------------------------------------------
# PART C: what each way does to the launches (U7)
# ----------------------------------------------------------------------------------------------------------------------
C_PLANES = ((90, 'over the equator'), (75, 'through 90 E and 90 W, tipped 15 deg'), (60, 'through 90 E and 90 W, tipped 30 deg'), (45, 'through 90 E and 90 W, tipped 45 deg'),
            (30, 'through 90 E and 90 W, tipped 60 deg'), (0, 'the limb circle (tipped 90 deg)'))


def launches(eph, t, theta, psi=90.0, V=30e3, alt=100e3, n_dir=720, incl_max=2.0):
    """FORMULA U7 for a ring whose pole is theta from the mean Earth: at each time t the best speed around the Sun over
    every direction in the ring's plane, and the best among the launches whose orbit around the Sun is within incl_max
    degrees of the Earth's.  The load leaves the Moon with sqrt(V^2 - 2 GM / r), has the Moon's velocity added, leaves
    the Earth with what is left after the Earth's pull at the Moon's distance, and has the Earth's velocity added."""
    r = R_M + alt
    vm = math.sqrt(V * V - 2 * GM_M / r)
    pl = pole_of(theta, psi)
    p, P, Tn, sdeg = ring_points(pl[0], pl[1], n_dir)
    out = {k: [] for k in ('best', 'incl', 'alpha', 'best_ecl', 'n_ecl', 'vinf', 'phase', 'vE', 'vM', 'dirx', 'diry', 'dirz')}
    k_ = eph.basis[2]
    for c0 in range(0, len(t), 256):
        tt = t[c0:c0 + 256]; nt = len(tt)
        X, Y, Z = eph.frame(tt)
        m, md = eph.moon_pv(tt); s, sd = eph.sun_pv(tt)
        D = P[None, :, 0:1] * X[:, None, :] + P[None, :, 1:2] * Y[:, None, :] + P[None, :, 2:3] * Z[:, None, :]          # (nt, n_dir, 3): every direction in the plane
        vg = md[:, None, :] + vm * D
        v2 = np.einsum('ijk,ijk->ij', vg, vg)
        vinf = np.sqrt(np.maximum(v2 - 2 * GM_E / norm(m)[:, None], 0.0))
        vh = -sd[:, None, :] + (vinf / np.sqrt(v2))[:, :, None] * vg
        sp = np.sqrt(np.einsum('ijk,ijk->ij', vh, vh))
        hh = np.cross(np.broadcast_to(-s[:, None, :], vh.shape), vh)
        inc = np.degrees(np.arccos(np.clip((hh @ k_) / np.sqrt(np.einsum('ijk,ijk->ij', hh, hh)), -1, 1)))
        j = sp.argmax(1); ar = np.arange(nt)
        ok = inc <= incl_max
        spe = np.where(ok, sp, 0.0)
        out['best'].append(sp[ar, j]); out['incl'].append(inc[ar, j]); out['alpha'].append(sdeg[j]); out['best_ecl'].append(spe.max(1)); out['n_ecl'].append(ok.sum(1) * 360.0 / n_dir)
        out['vinf'].append(vinf[ar, j]); out['vE'].append(norm(sd)); out['vM'].append(norm(md))
        out['dirx'].append(D[ar, j, 0]); out['diry'].append(D[ar, j, 1]); out['dirz'].append(D[ar, j, 2])
        e1, e2 = eph.basis[0], eph.basis[1]
        out['phase'].append(np.degrees(np.arctan2(m @ e2, m @ e1) - np.arctan2(s @ e2, s @ e1)) % 360.0)
    return {k: np.concatenate(v) for k, v in out.items()}


def launch_sim(eph, t0, theta, direction, V=30e3, alt=100e3, psi=90.0):
    """SIM: a load let go from the ring at the place from which it leaves the Moon in the given direction (a unit
    vector in space, in the ring's plane), flown out past 3 million km; its speed around the Sun brought back to the
    Earth's distance from the Sun at the moment of the launch."""
    r = R_M + alt
    pl = pole_of(theta, psi)
    p, P, Tn, sdeg = ring_points(pl[0], pl[1], 3600)
    X, Y, Z = eph.frame(np.array([t0]))
    Pi = P[:, 0:1] * X + P[:, 1:2] * Y + P[:, 2:3] * Z; Ti = Tn[:, 0:1] * X + Tn[:, 1:2] * Y + Tn[:, 2:3] * Z
    ecc = r * V * V / GM_M - 1.0
    asym = -(1.0 / ecc) * Pi + math.sqrt(1 - 1 / ecc ** 2) * Ti                  # where a load let go at each place ends up heading (two-body)
    j = int(np.argmax(asym @ direction))
    x0, v0, info = release(eph, t0, pl[0], pl[1], r, V, sense=1, n=3600, corot='none')
    R = fly(eph, t0, x0[j:j + 1], v0[j:j + 1], 60 * DAY)
    s1, sd1 = eph.sun_pv(R['tf']); s0, _ = eph.sun_pv(np.array([t0]))
    rh = R['xf'] - s1; vh = R['vf'] - sd1
    en = 0.5 * dot(vh, vh) - GM_S / norm(rh) - GM_E / norm(R['xf'])
    return float(np.sqrt(2 * (en + GM_S / norm(s0)))[0]), R


def part_c():
    log = Log('partC_launches.txt')
    eph = ephemeris()
    res = {}
    log('Part C.  What each way does to the launches (FORMULA U7, with a SIM check of the best launch of each ring).')
    log('A load is released at 30 km/s over the casing from a ring 100 km up.  It leaves the Moon with sqrt(30^2 - 2.31^2) = %.2f km/s in a direction that lies in the ring\'s plane;' % (math.sqrt(9e8 - 2 * GM_M / (R_M + 100e3)) / KM))
    log('any direction in the plane can be had by the choice of the release point.  "Speed around the Sun" is its speed at the Earth\'s distance from the Sun after it has left')
    log('the Earth and the Moon.  The year is the 13 lunar months from 15 December 2026, every 2 hours.  "In the Earth\'s plane" means an orbit around the Sun within 2 degrees of the')
    log('Earth\'s.  The rings: over the equator, and rings through the points 90 E and 90 W of the equator, tipped about that line toward the Earth, to the limb circle at 90 degrees.')
    t = np.arange(0.0, 13 * SYNODIC, 7200.0)
    lun = np.floor(t / SYNODIC).astype(int)
    log()
    log('   %-40s | %8s %8s %8s | %7s %7s %7s %7s | %9s %9s %9s | %10s %11s' % ('ring', 'best of', 'monthly', 'monthly', 'share', 'of the', 'year', 'with', 'in the', 'Earth\'s', 'plane:', 'days a', 'directions'))
    log('   %-40s | %8s %8s %8s | %7s %7s %7s %7s | %9s %9s %9s | %10s %11s' % ('', 'the year', 'best,', 'best,', 'over', 'over', 'over', 'over', 'best of', 'share', 'share', 'month in', 'open at one'))
    log('   %-40s | %8s %8s %8s | %7s %7s %7s %7s | %9s %9s %9s | %10s %11s' % ('', 'km/s', 'lowest', 'mean', '61', '60', '59', '55', 'the year', 'over 60', 'over 59', '0.5 km/s', 'time, deg'))
    res['rings'] = []
    for theta, name in C_PLANES:
        L = launches(eph, t, theta)
        mb = np.array([L['best'][lun == k].max() for k in range(13)])
        near = np.array([np.mean(L['best'][lun == k] >= mb[k] - 500.0) for k in range(13)]) * SYNODIC / DAY
        j = int(L['best'].argmax())
        row = dict(theta=theta, name=name, best=float(L['best'].max()), month_low=float(mb.min()), month_mean=float(mb.mean()), over61=float(np.mean(L['best'] >= 61e3)), over60=float(np.mean(L['best'] >= 60e3)),
                   over59=float(np.mean(L['best'] >= 59e3)), over55=float(np.mean(L['best'] >= 55e3)), worst=float(L['best'].min()),
                   ecl_best=float(L['best_ecl'].max()), ecl60=float(np.mean(L['best_ecl'] >= 60e3)), ecl59=float(np.mean(L['best_ecl'] >= 59e3)), ecl_any=float(np.mean(L['best_ecl'] > 0)),
                   near=float(near.mean()), n_ecl=float(L['n_ecl'].mean()), t_best=float(t[j]), phase_best=float(L['phase'][j]), incl_best=float(L['incl'][j]), vinf_best=float(L['vinf'][j]),
                   vE_best=float(L['vE'][j]), vM_best=float(L['vM'][j]), dir_best=[float(L['dirx'][j]), float(L['diry'][j]), float(L['dirz'][j])],
                   monthly=[float(x) for x in mb], incl_mean=float(L['incl'].mean()), incl_max=float(L['incl'].max()))
        res['rings'].append(row)
        log('   %-40s | %8.2f %8.2f %8.2f | %6.1f%% %6.1f%% %6.1f%% %6.1f%% | %9.2f %8.1f%% %8.1f%% | %10.1f %11.1f' % (
            name, row['best'] / KM, row['month_low'] / KM, row['month_mean'] / KM, 100 * row['over61'], 100 * row['over60'], 100 * row['over59'], 100 * row['over55'], row['ecl_best'] / KM, 100 * row['ecl60'], 100 * row['ecl59'],
            row['near'], row['n_ecl']))
    log('   ("days a month in 0.5 km/s": for how long in a month the best launch is within 0.5 km/s of that month\'s best.  "Directions open at one time": of the 360 degrees of')
    log('   directions in the ring\'s plane, how many give an orbit around the Sun within 2 degrees of the Earth\'s, as a mean over the year.)')
    log()
    log('   The best launch of the year for each ring, and the run that checks it (SIM: the load flown from the ring out past 3 million km with the Earth, the Moon and the Sun pulling):')
    log('   %-40s | %10s %12s %9s %9s %9s %10s | %10s %10s' % ('ring', 'day', 'Moon from', 'Earth', 'Moon', 'leaves the', 'tilt of', 'FORMULA', 'SIM'))
    log('   %-40s | %10s %12s %9s %9s %9s %10s | %10s %10s' % ('', '', 'new, deg', 'km/s', 'km/s', 'Earth at', 'orbit, deg', 'km/s', 'km/s'))
    for row in res['rings']:
        vs, R = launch_sim(eph, row['t_best'], row['theta'], np.array(row['dir_best']))
        row['sim'] = vs; row['sim_rmin'] = float(R['rmin_e'][0])
        log('   %-40s | %10.1f %12.1f %9.2f %9.3f %9.2f %10.2f | %10.2f %10.2f' % (row['name'], row['t_best'] / DAY, row['phase_best'], row['vE_best'] / KM, row['vM_best'] / KM, row['vinf_best'] / KM, row['incl_best'],
                                                                                 row['best'] / KM, vs / KM))
    log('   Round 38 Part G (one plane, the Earth and the Moon on circles): 30.89 km/s on leaving the Earth and the Moon and 30.89 + 29.78 = 60.7 km/s around the Sun at best.')
    log('   The Earth\'s own speed runs from %.2f to %.2f km/s through the year and the Moon\'s from %.3f to %.3f km/s, which is why the best of a month differs from month to month.' % (
        np.linalg.norm(eph.T[:, 12:15], axis=1).min() / KM, np.linalg.norm(eph.T[:, 12:15], axis=1).max() / KM, np.linalg.norm(eph.T[:, 3:6], axis=1).min() / KM, np.linalg.norm(eph.T[:, 3:6], axis=1).max() / KM))
    # through one month for three rings
    log()
    log('   Through one month (the first, day by day): the best speed around the Sun, the tilt of that orbit to the Earth\'s, and the best within 2 degrees of the Earth\'s plane (0 = none).')
    log('   %5s %9s | %-26s | %-26s | %-26s | %-26s' % ('day', 'Moon from', 'over the equator', 'tipped 30 deg', 'tipped 60 deg', 'the limb circle'))
    log('   %5s %9s | %8s %8s %8s | %8s %8s %8s | %8s %8s %8s | %8s %8s %8s' % (('', 'new, deg') + ('best', 'tilt', 'in plane') * 4))
    td = np.arange(0.0, 30.0) * DAY
    Ls = [launches(eph, td, th) for th in (90, 60, 30, 0)]
    res['month'] = []
    for i in range(len(td)):
        cells = []
        for L in Ls:
            cells += ['%.2f' % (L['best'][i] / KM), '%.1f' % L['incl'][i], '%.2f' % (L['best_ecl'][i] / KM)]
        res['month'].append(dict(day=i, phase=float(Ls[0]['phase'][i]), cells=cells))
        log('   %5d %9.1f | %8s %8s %8s | %8s %8s %8s | %8s %8s %8s | %8s %8s %8s' % (i, Ls[0]['phase'][i], *cells))
    # slower releases
    log()
    log('   The same at the cargo ceiling of 14.59 km/s (12 g) and the crewed 7.43 km/s (3 g), best of the year and the share of the year within 1 km/s of it:')
    res['slower'] = []
    for V in (14.59e3, 7.43e3):
        for theta, name in C_PLANES:
            L = launches(eph, t, theta, V=V)
            res['slower'].append(dict(V=V, theta=theta, best=float(L['best'].max()), share=float(np.mean(L['best'] >= L['best'].max() - 1000.0)), worst=float(L['best'].min())))
            log('   %5.2f km/s  %-40s best %6.2f km/s, within 1 km/s of it %5.1f%% of the year, the worst day\'s best %6.2f km/s' % (V / KM, name, L['best'].max() / KM, 100 * res['slower'][-1]['share'], L['best'].min() / KM))
    jsave(res, 'partC.json')
    log.close()


PARTS.update(C=part_c)


# ----------------------------------------------------------------------------------------------------------------------
# PART E: the ways side by side
# ----------------------------------------------------------------------------------------------------------------------
def part_e():
    log = Log('partE_side_by_side.txt')
    A, B, C, Dd = jload('partA.json'), jload('partB.json'), jload('partC.json'), jload('partD.json')
    book = book_ring(); slow = slow_ring(100e3, LEAD_SIGMA)
    fam = list(FAMILY)

    def pct(x):
        return 'none' if x == 0 else ('%.1f%%' % (100 * x))

    def cable_tipped(theta, tag='B3_book_cable'):
        j = fam.index(theta)
        out = {}
        for key in ('earth', 'geo', 'elev', 'orbit'):
            out[key] = max(r_['worst'][j] for r_ in B[tag] if r_['test'] == key)
        return out

    def sled_tipped(theta):
        j = fam.index(theta)
        out = {}
        for key in ('earth', 'geo', 'elev'):
            out[key] = max(r_['widest'][j] for nm in ('sled_with', 'sled_against') for r_ in B[nm] if r_['test'] == key and r_['v'] >= 4.9e3)
        out['slow'] = max(r_['widest'][j] for nm in ('sled_with', 'sled_against') for r_ in B[nm] if r_['test'] == 'elev' and r_['v'] < 2.6e3)
        return out

    def launch(theta):
        r_ = [q for q in C['rings'] if q['theta'] == theta][0]
        return '%.1f km/s; over 60 km/s %.0f%% of the year; in the Earth\'s plane over 60: %.0f%%' % (r_['best'] / KM, 100 * r_['over60'], 100 * r_['ecl60'])

    def deg(x):
        return 'none' if x == 0 else '%.1f deg' % x
    stays = dict(earth=0, geo=0, elev=0, orbit=0)
    eq_book = {key: max(A['A1'][nm][key]['worst'] for nm in ('the slow half of a break', 'as the cable ran', 'the fast half of a break')) for key in ('earth', 'geo', 'elev', 'orbit')}
    eq_sled = {key: max(r_[key]['widest'] for nm in ('with', 'against') for r_ in A['A3'][nm] if r_['V'] >= 4.9e3) for key in ('earth', 'geo', 'elev')}
    eq_sled['slow'] = max(r_['elev']['widest'] for nm in ('with', 'against') for r_ in A['A3'][nm] if r_['V'] < 2.6e3)
    tip = 30
    rows = [('As the book has it: CNT at 12.5 GPa, over the equator', eq_book, eq_sled, book, 90),
            ('THE SLOWER CABLE (CNT at %.1f GPa), over the equator' % (LEAD_SIGMA / 1e9), stays, eq_sled, slow, 90),
            ('The book\'s cable on a ring tipped %d deg toward the Earth' % tip, cable_tipped(90 - tip), sled_tipped(90 - tip), book, 90 - tip),
            ('The book\'s cable on a ring tipped 60 deg', cable_tipped(30), sled_tipped(30), book, 30),
            ('The book\'s cable on the limb circle (tipped 90 deg)', cable_tipped(0), sled_tipped(0), book, 0),
            ('THE SLOWER CABLE on a ring tipped %d deg' % tip, stays, sled_tipped(90 - tip), slow, 90 - tip),
            ('The slower cable on the limb circle', stays, sled_tipped(0), slow, 0)]
    log('Part E.  The ways side by side.  Every figure is from Parts A to D (their logs say SIM or FORMULA).')
    log('"Cable": the share of the cable that fails each test at the worst time found.  "A sled or load": the length of the ring, in degrees of its 360, from which a sled or a load')
    log('that comes off the track at 5 to 30 km/s fails the test at the worst time; and, under "2.5 km/s", the length from which one that comes off at 2.5 km/s passes inside the')
    log('elevators\' height.  Tests: (1) meets the Earth or its air; (2g) passes inside the geosynchronous distance;')
    log('(2e) passes inside the elevators\' height; (3) left in orbit around the Earth.  "Tipped": a ring through 90 E and 90 W of the lunar equator, turned about that line toward the Earth.')
    log()
    fmt = '%-58s | %7s %7s %7s %7s | %9s %9s %9s %9s | %8s %8s | %s'
    log(fmt % ('way', 'cable', '', '', '', 'a sled', 'or load', '', '', 'cable', 'ring', 'best launch around the Sun at 30 km/s'))
    log(fmt % ('', '(1)', '(2g)', '(2e)', '(3)', '(1)', '(2g)', '(2e)', '2.5 km/s', 'Mt', 'Mt', ''))
    res = []
    for name, cb, sl, d, theta in rows:
        res.append(dict(name=name, cable=cb, sled=sl, cable_Mt=d['m_cable'] * d['L'] / 1e9, ring_Mt=d['M_ring'] / 1e9, theta=theta, launch=launch(theta)))
        log(fmt % (name, pct(cb['earth']), pct(cb['geo']), pct(cb['elev']), pct(cb['orbit']), deg(sl['earth']), deg(sl['geo']), deg(sl['elev']), deg(sl['slow']), '%.0f' % (d['m_cable'] * d['L'] / 1e9), '%.0f' % (d['M_ring'] / 1e9), launch(theta)))
    for mat in ('titanium', 'steel'):
        d = r38.body_ring(50e3, mat, CASING)
        res.append(dict(name='%s at 0.6 GPa over the equator, 50 km (round 38)' % mat, cable=stays, sled=eq_sled, cable_Mt=d['m_cable'] * d['L'] / 1e9, ring_Mt=d['M_ring'] / 1e9, theta=90, launch=launch(90)))
        log(fmt % ('%s at 0.6 GPa over the equator, 50 km (round 38)' % mat.capitalize(), 'none', 'none', 'none', 'none', deg(eq_sled['earth']), deg(eq_sled['geo']), deg(eq_sled['elev']), deg(eq_sled['slow']), '%.0f' % (d['m_cable'] * d['L'] / 1e9), '%.0f' % (d['M_ring'] / 1e9), launch(90)))
    log()
    log('The slower cable\'s "none" rests on Part B item 1 (no piece leaves the Moon: FORMULA U6 and the runs) and Part D (where its pieces come down).')
    log('The reading of this table is in the report.')
    jsave(res, 'partE.json')
    log.close()


PARTS.update(E=part_e)
PARTS = {k: PARTS[k] for k in ('CHK', 'ARUN', 'BRUN', 'DRUN', 'XRUN', 'A', 'B', 'C', 'D', 'E')}

# PARTS_BELOW

if __name__ == '__main__':
    main()
