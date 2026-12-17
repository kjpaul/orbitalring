#!/usr/bin/env python3
"""
Round 51: a piece of broken cable as a chain (the engine; the parts are in tools/round51_lunar_cable.py).
Book: Orbital Ring Engineering, Volume I: Section 17.2 (a study; no default is changed, the book is not edited).

A piece is a row of masses joined by links.  A link pulls when it is longer than its own length and never pushes.
The masses are pulled by the Moon as a point, by its uneven gravity on round 46's grid, by the Earth and by the Sun,
all read from round 46's own ephemeris, axes and grid by import.  A mass is down when it is under round 38's terrain.
Formulas: docs/round51_derivations_2026-12.md (K1 to K12).

Needs numba (a compiler for Python).  It is not among the repository's packages, so it lives in its own environment:
    python -m venv --system-site-packages runs/round51_logs/_venv
    runs/round51_logs/_venv/Scripts/python -m pip install numba
Without it the same code runs uncompiled, some hundred times slower.
"""
import os as _os, sys as _sys
ROOT = _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))
_sys.path.insert(0, ROOT)
_sys.path.insert(0, _os.path.join(ROOT, 'tools'))
import math
import os
import time

import numpy as np

import round38_lunar_rings as r38
import round46_lunar_failure as r46

try:
    import numba
    from numba import njit, prange
    HAVE_NUMBA = True
except ImportError:
    HAVE_NUMBA = False
    prange = range

    def njit(*a, **k):
        if a and callable(a[0]):
            return a[0]
        return lambda f: f

LOGS = os.path.join(ROOT, 'runs', 'round51_logs')
os.makedirs(LOGS, exist_ok=True)

GM_E, GM_M, GM_S, R_M = r46.GM_E, r46.GM_M, r46.GM_S, r46.R_M
DAY, KM, TNT = r46.DAY, r46.KM, r46.TNT
FLYING, DOWN, LEFT = 0, 1, 2
R_LEFT = 1.0e8                    # m from the Moon: round 46's own figure for "leaves the Moon"
HEIGHTS = np.array([20e3, 30e3, 40e3, 50e3, 60e3, 70e3, 80e3, 90e3, 100e3, 110e3, 120e3, 150e3, 200e3, 300e3, 500e3])     # m, where another ring could be
N_LON = 72                        # places around the equator at which another ring's plane could cross, every 5 degrees
TERR_TOP = 11000.0                # m: no ground is higher than this (round 38's grid: 10,504 m)


# ----------------------------------------------------------------------------------------------------------------------
# The compiled part
# ----------------------------------------------------------------------------------------------------------------------
@njit(cache=True, fastmath=False)
def _height(H, lat, lon):
    """round38.height for one point (degrees)."""
    y = (89.875 - lat) * 4.0
    x = (lon % 360.0 - 0.125) * 4.0
    y = min(max(y, 0.0), 719 - 1e-9)
    i0 = int(math.floor(y)); fy = y - i0
    j = int(math.floor(x)); fx = x - j
    j0 = j % 1440; j1 = (j0 + 1) % 1440
    i1 = min(i0 + 1, 719)
    return (H[i0, j0] * (1 - fx) + H[i0, j1] * fx) * (1 - fy) + (H[i1, j0] * (1 - fx) + H[i1, j1] * fx) * fy


@njit(cache=True, fastmath=False)
def _pull(dx, dy, dz, e, s, X, Y, Z, use_field, rl, G2, nlat, nlon, lat_max, step, gE, gM, gS, out):
    """The pull of the Moon, its uneven part, the Earth and the Sun on one mass at (dx, dy, dz) from the Moon's center."""
    r2 = dx * dx + dy * dy + dz * dz
    r = math.sqrt(r2)
    q = -gM / (r2 * r)
    ax = q * dx; ay = q * dy; az = q * dz
    if gE > 0.0:
        ux = e[0] - dx; uy = e[1] - dy; uz = e[2] - dz
        u2 = ux * ux + uy * uy + uz * uz
        p = gE / (u2 * math.sqrt(u2))
        e2 = e[0] * e[0] + e[1] * e[1] + e[2] * e[2]
        pe = gE / (e2 * math.sqrt(e2))
        ax += p * ux - pe * e[0]; ay += p * uy - pe * e[1]; az += p * uz - pe * e[2]
    if gS > 0.0:
        ux = s[0] - dx; uy = s[1] - dy; uz = s[2] - dz
        u2 = ux * ux + uy * uy + uz * uz
        p = gS / (u2 * math.sqrt(u2))
        e2 = s[0] * s[0] + s[1] * s[1] + s[2] * s[2]
        pe = gS / (e2 * math.sqrt(e2))
        ax += p * ux - pe * s[0]; ay += p * uy - pe * s[1]; az += p * uz - pe * s[2]
    if use_field and r < rl[-1] and r > rl[0]:
        bx = dx * X[0] + dy * X[1] + dz * X[2]; by = dx * Y[0] + dy * Y[1] + dz * Y[2]; bz = dx * Z[0] + dy * Z[1] + dz * Z[2]
        y = (math.asin(min(1.0, max(-1.0, bz / r))) * 57.29577951308232 + lat_max) / step
        if y > 0.0 and y < nlat - 1.0:
            x = (math.atan2(by, bx) * 57.29577951308232 % 360.0) / step
            lo = 0; hi = len(rl) - 1
            while hi - lo > 1:
                mid = (lo + hi) // 2
                if rl[mid] < r:
                    lo = mid
                else:
                    hi = mid
            ir = lo
            fr = (r - rl[ir]) / (rl[ir + 1] - rl[ir])
            il = min(int(y), nlat - 2); fl = y - il
            io = min(int(x), nlon - 2); fo = x - io
            k0 = (ir * nlat + il) * nlon + io; k1 = k0 + nlat * nlon
            b0 = 0.0; b1 = 0.0; b2 = 0.0
            for c in range(3):
                v00 = G2[k0, c] * (1 - fo) + G2[k0 + 1, c] * fo
                v01 = G2[k0 + nlon, c] * (1 - fo) + G2[k0 + nlon + 1, c] * fo
                v10 = G2[k1, c] * (1 - fo) + G2[k1 + 1, c] * fo
                v11 = G2[k1 + nlon, c] * (1 - fo) + G2[k1 + nlon + 1, c] * fo
                val = (v00 * (1 - fl) + v01 * fl) * (1 - fr) + (v10 * (1 - fl) + v11 * fl) * fr
                if c == 0:
                    b0 = val
                elif c == 1:
                    b1 = val
                else:
                    b2 = val
            ax += b0 * X[0] + b1 * Y[0] + b2 * Z[0]
            ay += b0 * X[1] + b1 * Y[1] + b2 * Z[1]
            az += b0 * X[2] + b1 * Y[2] + b2 * Z[2]
    out[0] = ax; out[1] = ay; out[2] = az


@njit(cache=True, fastmath=False)
def _wrap(a):
    return a - 2 * math.pi * math.floor(a / (2 * math.pi) + 0.5)


@njit(cache=True, fastmath=False)
def _origin_in_quad(u, v):
    """True if the point (0, 0) is inside the four-cornered figure with corners (u[k], v[k]) taken in order."""
    inside = False
    j = 3
    for i in range(4):
        if (v[i] > 0.0) != (v[j] > 0.0):
            if 0.0 < (u[j] - u[i]) * (0.0 - v[i]) / (v[j] - v[i]) + u[i]:
                inside = not inside
        j = i
    return inside


@njit(cache=True, fastmath=False)
def _one_chain(i0, i1, d, w, st, lk, l0, im, kk, cd, Tbr, tab, pole, orb, H, nin, t_start, use_field, rl, G2, nlat, nlon, lat_max, step, terr, have_terr, r_smooth, hold, om, gE, gM, gS, r_left,
               dn, Tm, TmT, vmx, Cmx, CmxT, brk, heights, hit_t, hit_v, hit_n, sp_t, hits_on, rlow, rhigh, zmax, tcut):
    """One chain (masses i0 to i1-1) through all the gravity steps of the tables.  tab rows: the Earth (0:3), the Sun (3:6), the
    Moon's axes X, Y, Z (6:15).  orb rows: distance of the Earth, its circular rate, Phi at L1."""
    nH = tab.shape[0] - 1
    n = i1 - i0
    a = np.zeros((n, 3)); f = np.zeros((n, 3)); out = np.zeros(3)
    h = H / nin
    pr = np.zeros(n); pl = np.zeros(n); pz = np.zeros(n)             # radius, longitude and height off the equator at the last look
    qr = np.zeros(n); ql = np.zeros(n); qz = np.zeros(n)
    uu = np.zeros(4); vv = np.zeros(4)
    r_look = R_M + heights[-1] + 60e3
    have_prev = False
    frac = gE / (gE + gM) if gE > 0.0 else 0.0
    live = 0
    for i in range(i0, i1):
        if st[i] == FLYING:
            live += 1
    if live == 0:
        return
    r_t2 = (R_M + TERR_TOP) ** 2 if have_terr else r_smooth ** 2
    dlon = 2 * math.pi / N_LON
    for k in range(nH + 1):
        e = tab[k, 0:3]; s = tab[k, 3:6]; X = tab[k, 6:9]; Y = tab[k, 9:12]; Z = tab[k, 12:15]
        t = t_start + k * H
        for i in range(i0, i1 - 1):
            if lk[i] and t >= tcut[i]:
                lk[i] = 0
        # ---- the pull at this moment, and what is looked at once a gravity step
        for i in range(i0, i1):
            if st[i] == FLYING:
                _pull(d[i, 0], d[i, 1], d[i, 2], e, s, X, Y, Z, use_field, rl, G2, nlat, nlon, lat_max, step, gE, gM, gS, out)
                a[i - i0, 0] = out[0]; a[i - i0, 1] = out[1]; a[i - i0, 2] = out[2]
        half = 0.5 * H
        if k > 0:
            for i in range(i0, i1):
                if st[i] == FLYING:
                    for c in range(3):
                        w[i, c] += half * a[i - i0, c]
        if True:
            gate = orb[k, 2]; nn = orb[k, 1]
            px, py, pz_ = pole[k, 0], pole[k, 1], pole[k, 2]
            for i in range(i0, i1):
                if st[i] != FLYING:
                    continue
                x, y, z = d[i, 0], d[i, 1], d[i, 2]
                v2 = w[i, 0] ** 2 + w[i, 1] ** 2 + w[i, 2] ** 2
                if v2 > vmx[i]:
                    vmx[i] = v2
                r = math.sqrt(x * x + y * y + z * z)
                if r < rlow[i]:
                    rlow[i] = r
                if r > rhigh[i]:
                    rhigh[i] = r
                zz = abs(x * Z[0] + y * Z[1] + z * Z[2]) / r
                if zz > zmax[i]:
                    zmax[i] = zz
                if gE > 0.0:
                    tx = w[i, 0] - nn * (py * z - pz_ * y); ty = w[i, 1] - nn * (pz_ * x - px * z); tz = w[i, 2] - nn * (px * y - py * x)
                    bx = x - e[0] * frac; by = y - e[1] * frac; bz = z - e[2] * frac
                    bp = bx * px + by * py + bz * pz_
                    rho2 = bx * bx + by * by + bz * bz - bp * bp
                    rE = math.sqrt((x - e[0]) ** 2 + (y - e[1]) ** 2 + (z - e[2]) ** 2)
                    C = 0.5 * (tx * tx + ty * ty + tz * tz) - gE / rE - gM / r - 0.5 * nn * nn * rho2 - gate
                    if C > Cmx[i]:
                        Cmx[i] = C; CmxT[i] = t
                if r > r_left:
                    st[i] = LEFT; live -= 1
                    dn[i, 0] = t
                    if i > i0:
                        lk[i - 1] = 0
                    if i < i1 - 1:
                        lk[i] = 0
        # ---- what the links have swept since the last look: other rings
        if hits_on:
            for i in range(n):
                g = i + i0
                r = math.sqrt(d[g, 0] ** 2 + d[g, 1] ** 2 + d[g, 2] ** 2)
                qr[i] = r
                if r < r_look:
                    ql[i] = math.atan2(d[g, 0] * Y[0] + d[g, 1] * Y[1] + d[g, 2] * Y[2], d[g, 0] * X[0] + d[g, 1] * X[1] + d[g, 2] * X[2])
                    qz[i] = d[g, 0] * Z[0] + d[g, 1] * Z[1] + d[g, 2] * Z[2]
            if have_prev:
                for i in range(n - 1):
                    g = i + i0
                    if lk[g] == 0 or st[g] != FLYING or st[g + 1] != FLYING:
                        continue
                    if qr[i] >= r_look or qr[i + 1] >= r_look or pr[i] >= r_look or pr[i + 1] >= r_look:
                        continue
                    rmin = min(min(qr[i], qr[i + 1]), min(pr[i], pr[i + 1])); rmax = max(max(qr[i], qr[i + 1]), max(pr[i], pr[i + 1]))
                    if rmin > R_M + heights[-1]:
                        continue
                    L0 = pl[i]
                    c1 = _wrap(pl[i + 1] - L0); c2 = _wrap(ql[i + 1] - L0); c3 = _wrap(ql[i] - L0)
                    lo = L0 + min(0.0, min(c1, min(c2, c3))); hi = L0 + max(0.0, max(c1, max(c2, c3)))
                    j0 = int(math.ceil(lo / dlon)); j1 = int(math.floor(hi / dlon))
                    dip = 2.0e3                                             # the middle of a link lies lower than its ends by its sagitta
                    for b in range(len(heights)):
                        R2 = R_M + heights[b]
                        if R2 < rmin - dip or R2 > rmax:
                            continue
                        # a ring in the same plane: both the height and the plane are crossed
                        if sp_t[b] < 0.0:
                            uu[0] = pr[i] - R2; uu[1] = pr[i + 1] - R2; uu[2] = qr[i + 1] - R2; uu[3] = qr[i] - R2
                            vv[0] = pz[i]; vv[1] = pz[i + 1]; vv[2] = qz[i + 1]; vv[3] = qz[i]
                            if _origin_in_quad(uu, vv):
                                sp_t[b] = t
                        for j in range(j0, j1 + 1):
                            lam = j * dlon
                            uu[0] = pr[i] * math.cos(L0 - lam) - R2; vv[0] = pr[i] * math.sin(L0 - lam)
                            uu[1] = pr[i + 1] * math.cos(L0 + c1 - lam) - R2; vv[1] = pr[i + 1] * math.sin(L0 + c1 - lam)
                            uu[2] = qr[i + 1] * math.cos(L0 + c2 - lam) - R2; vv[2] = qr[i + 1] * math.sin(L0 + c2 - lam)
                            uu[3] = qr[i] * math.cos(L0 + c3 - lam) - R2; vv[3] = qr[i] * math.sin(L0 + c3 - lam)
                            if _origin_in_quad(uu, vv):
                                m = j % N_LON
                                hit_n[b, m] += 1
                                if hit_t[b, m] < 0.0:
                                    hit_t[b, m] = t
                                    hit_v[b, m] = math.sqrt(w[g, 0] ** 2 + w[g, 1] ** 2 + w[g, 2] ** 2)
            for i in range(n):
                pr[i] = qr[i]; pl[i] = ql[i]; pz[i] = qz[i]
            have_prev = True
        if k == nH or live == 0:
            break
        for i in range(i0, i1):
            if st[i] == FLYING:
                for c in range(3):
                    w[i, c] += half * a[i - i0, c]
        # ---- the links, in nin short steps (drift, pull, drift)
        for q in range(nin):
            hd = 0.5 * h if q == 0 else h
            for i in range(i0, i1):
                if st[i] == FLYING:
                    d[i, 0] += hd * w[i, 0]; d[i, 1] += hd * w[i, 1]; d[i, 2] += hd * w[i, 2]
                elif st[i] == DOWN and hold:
                    # a mass that the ground holds turns with the Moon
                    vx = om * (Z[1] * d[i, 2] - Z[2] * d[i, 1]); vy = om * (Z[2] * d[i, 0] - Z[0] * d[i, 2]); vz = om * (Z[0] * d[i, 1] - Z[1] * d[i, 0])
                    d[i, 0] += hd * vx; d[i, 1] += hd * vy; d[i, 2] += hd * vz
                    w[i, 0] = vx; w[i, 1] = vy; w[i, 2] = vz
            f[:] = 0.0
            for i in range(i0, i1 - 1):
                if lk[i]:
                    x = d[i + 1, 0] - d[i, 0]; y = d[i + 1, 1] - d[i, 1]; z = d[i + 1, 2] - d[i, 2]
                    s2 = x * x + y * y + z * z
                    if s2 > l0[i] * l0[i]:
                        s1 = math.sqrt(s2)
                        x /= s1; y /= s1; z /= s1
                        T = kk[i] * (s1 - l0[i]) + cd[i] * ((w[i + 1, 0] - w[i, 0]) * x + (w[i + 1, 1] - w[i, 1]) * y + (w[i + 1, 2] - w[i, 2]) * z)
                        if T > 0.0:
                            if T > Tm[i]:
                                Tm[i] = T; TmT[i] = t + (q + 0.5) * h
                            if T > Tbr[i]:
                                lk[i] = 0
                                brk[i, 0] = t + (q + 0.5) * h; brk[i, 1] = T
                                brk[i, 2] = math.sqrt(d[i, 0] ** 2 + d[i, 1] ** 2 + d[i, 2] ** 2)
                            else:
                                j = i - i0
                                f[j, 0] += T * x; f[j, 1] += T * y; f[j, 2] += T * z
                                f[j + 1, 0] -= T * x; f[j + 1, 1] -= T * y; f[j + 1, 2] -= T * z
            for i in range(i0, i1):
                if st[i] == FLYING:
                    g1 = h * im[i]; j = i - i0
                    w[i, 0] += g1 * f[j, 0]; w[i, 1] += g1 * f[j, 1]; w[i, 2] += g1 * f[j, 2]
            if q == nin - 1:
                for i in range(i0, i1):
                    if st[i] == FLYING:
                        d[i, 0] += 0.5 * h * w[i, 0]; d[i, 1] += 0.5 * h * w[i, 1]; d[i, 2] += 0.5 * h * w[i, 2]
                    elif st[i] == DOWN and hold:
                        d[i, 0] += 0.5 * h * w[i, 0]; d[i, 1] += 0.5 * h * w[i, 1]; d[i, 2] += 0.5 * h * w[i, 2]
            # ---- the ground
            for i in range(i0, i1):
                if st[i] == FLYING:
                    r2 = d[i, 0] ** 2 + d[i, 1] ** 2 + d[i, 2] ** 2
                    if r2 < r_t2:
                        r = math.sqrt(r2)
                        tau = (q + 1.0) * h if q == nin - 1 else (q + 0.5) * h
                        fr = om * tau
                        Xx = X[0] + fr * Y[0]; Xy = X[1] + fr * Y[1]; Xz = X[2] + fr * Y[2]
                        Yx = Y[0] - fr * X[0]; Yy = Y[1] - fr * X[1]; Yz = Y[2] - fr * X[2]
                        la = math.asin(min(1.0, max(-1.0, (d[i, 0] * Z[0] + d[i, 1] * Z[1] + d[i, 2] * Z[2]) / r))) * 57.29577951308232
                        lo_ = math.atan2(d[i, 0] * Yx + d[i, 1] * Yy + d[i, 2] * Yz, d[i, 0] * Xx + d[i, 1] * Xy + d[i, 2] * Xz) * 57.29577951308232 % 360.0
                        if (not have_terr) or (r - R_M < _height(terr, la, lo_)):
                            st[i] = DOWN; live -= 1
                            vx = w[i, 0] - om * (Z[1] * d[i, 2] - Z[2] * d[i, 1]); vy = w[i, 1] - om * (Z[2] * d[i, 0] - Z[0] * d[i, 2]); vz = w[i, 2] - om * (Z[0] * d[i, 1] - Z[1] * d[i, 0])
                            sp = math.sqrt(vx * vx + vy * vy + vz * vz)
                            dn[i, 0] = t + tau; dn[i, 1] = la; dn[i, 2] = lo_; dn[i, 3] = sp
                            dn[i, 4] = math.asin(min(1.0, max(-1.0, -(d[i, 0] * vx + d[i, 1] * vy + d[i, 2] * vz) / (r * max(sp, 1e-9))))) * 57.29577951308232
                            if hold:
                                w[i, 0] -= vx; w[i, 1] -= vy; w[i, 2] -= vz
                            else:
                                if i > i0:
                                    lk[i - 1] = 0
                                if i < i1 - 1:
                                    lk[i] = 0


@njit(parallel=True, cache=True, fastmath=False)
def _advance(c0, c1, ep, d, w, st, lk, l0, im, kk, cd, Tbr, tabs, poles, orbs, H, nin, t_start, use_field, rl, G2, nlat, nlon, lat_max, step, terr, have_terr, r_smooth, hold, om, gE, gM, gS, r_left,
             dn, Tm, TmT, vmx, Cmx, CmxT, brk, heights, hit_t, hit_v, hit_n, sp_t, hits_on, rlow, rhigh, zmax, tcut):
    for q in prange(len(c0)):
        e = ep[q]
        _one_chain(c0[q], c1[q], d, w, st, lk, l0, im, kk, cd, Tbr, tabs[e], poles[e], orbs[e], H, nin, t_start, use_field, rl, G2, nlat, nlon, lat_max, step, terr, have_terr, r_smooth, hold, om, gE, gM, gS,
                   r_left, dn, Tm, TmT, vmx, Cmx, CmxT, brk, heights, hit_t[q], hit_v[q], hit_n[q], sp_t[q], hits_on, rlow, rhigh, zmax, tcut)


# ----------------------------------------------------------------------------------------------------------------------
# The gate at L1 for the Earth's distance (round 46's U6, by its own function)
# ----------------------------------------------------------------------------------------------------------------------
_GATE = None


def gate_table():
    global _GATE
    if _GATE is None:
        a = np.linspace(350e6, 412e6, 63)
        q = [r46.jacobi_limit(100e3, x) for x in a]
        _GATE = (a, np.array([min(x['phi_L1'], x['phi_L2']) for x in q]))
    return _GATE


def tables(eph, t0, t1, H, sun=True):
    """The Earth and the Sun from the Moon's center, the Moon's axes, the pole of its orbit, its distance, its circular
    rate and Phi(L1), at the times t0, t0 + H, ... t1."""
    n = int(round((t1 - t0) / H))
    t = t0 + np.arange(n + 1) * H
    m, md = eph.moon_pv(t)
    tab = np.zeros((n + 1, 15)); pole = np.zeros((n + 1, 3)); orb = np.zeros((n + 1, 3))
    tab[:, 0:3] = -m
    if sun and getattr(eph, 'has_sun', False):
        s, _ = eph.sun_pv(t)
        tab[:, 3:6] = s - m
    else:
        tab[:, 3] = 1e12
    X, Y, Z = eph.frame(t)
    tab[:, 6:9], tab[:, 9:12], tab[:, 12:15] = X, Y, Z
    hh = np.cross(m, md); nr = r46.norm(hh)
    pole[:] = hh / np.where(nr > 0, nr, 1.0)[:, None]
    a = r46.norm(m)
    orb[:, 0] = a; orb[:, 1] = np.sqrt((GM_E + GM_M) / a ** 3)
    ga, gv = gate_table()
    orb[:, 2] = np.interp(a, ga, gv)
    return tab, pole, orb


# ----------------------------------------------------------------------------------------------------------------------
# A set of chains
# ----------------------------------------------------------------------------------------------------------------------
class Chains:
    """Pieces of one cable.  Every piece is given by the positions and velocities of its masses from the Moon's center, the
    number of the epoch (its start time) it belongs to, and the natural length of its links."""

    def __init__(self, pieces, cable, epochs, soft=1.0, zeta=0.1, hold=False, strength=None, links=True, hits=False):
        self.epochs = np.asarray(epochs, float)
        self.c0 = np.zeros(len(pieces), np.int64); self.c1 = np.zeros(len(pieces), np.int64); self.ep = np.zeros(len(pieces), np.int64)
        N = sum(len(p['d']) for p in pieces)
        self.N = N
        self.d = np.zeros((N, 3)); self.w = np.zeros((N, 3)); self.m = np.zeros(N)
        self.l0 = np.ones(N); self.lk = np.zeros(N, np.int8); self.kk = np.zeros(N); self.cd = np.zeros(N)
        self.soft, self.zeta, self.hold, self.hits = soft, zeta, hold, hits
        EA = cable['E'] * cable['area'] / soft
        mu = cable['m']
        self.mu = mu; self.EA = EA; self.c = math.sqrt(EA / mu)
        i = 0
        self.node_piece = np.zeros(N, np.int64)
        for q, p in enumerate(pieces):
            n = len(p['d'])
            self.c0[q], self.c1[q], self.ep[q] = i, i + n, p.get('ep', 0)
            self.d[i:i + n] = p['d']; self.w[i:i + n] = p['w']; self.node_piece[i:i + n] = q
            l = np.zeros(n - 1) + p['l0'] if n > 1 else np.zeros(0)
            mm = np.zeros(n)
            if n > 1:
                mm[:-1] += 0.5 * mu * l; mm[1:] += 0.5 * mu * l
                self.l0[i:i + n - 1] = l
                if links:
                    self.lk[i:i + n - 1] = 1
                self.kk[i:i + n - 1] = EA / l
                self.cd[i:i + n - 1] = zeta * EA / self.c          # K3: the shortest wave of the chain loses zeta of its critical damping
            else:
                mm[:] = p['mass']
            self.m[i:i + n] = mm
            i += n
        self.Tbr = np.full(N, (cable['strength'] if strength is None else strength) * cable['area'])
        self.st = np.zeros(N, np.int8)
        self.t = 0.0
        self.dn = np.full((N, 5), np.nan)                           # when, where (latitude, longitude), how fast, at what angle below level
        self.Tm = np.zeros(N); self.TmT = np.zeros(N); self.vmx = np.zeros(N); self.Cmx = np.full(N, -1e30); self.CmxT = np.zeros(N)
        self.brk = np.full((N, 3), np.nan)
        nq = len(pieces)
        self.hit_t = np.full((nq, len(HEIGHTS), N_LON), -1.0, np.float32); self.hit_v = np.zeros((nq, len(HEIGHTS), N_LON), np.float32); self.hit_n = np.zeros((nq, len(HEIGHTS), N_LON), np.int32)
        self.sp_t = np.full((nq, len(HEIGHTS)), -1.0)
        r = r46.norm(self.d)
        self.rlow = r.copy(); self.rhigh = r.copy(); self.zmax = np.zeros(N)
        self.tcut = np.full(N, np.inf)                              # when a link is made to part (for the question of what a part does that is let go)
        self.wall = 0.0
        self.samples = []

    def run(self, t_to, H=8.0, nin=None, eph=None, field=True, terrain=True, gm=(GM_E, GM_M, GM_S), chunk=0.5 * DAY, sample=None, r_smooth=R_M, r_left=R_LEFT, quiet=True, label=''):
        """Carries the chains on to the time t_to (seconds after their start)."""
        eph = r46.ephemeris() if eph is None else eph
        links = bool(self.lk.any())
        if nin is None:
            lmin = self.l0[self.lk > 0].min() if links else 1e30
            h = min(2.0, 0.5 * lmin / self.c) if links else 2.0
            nin = max(1, int(math.ceil(H / h)))
        self.nin, self.H = nin, H
        F = r46.lunar_field()
        terr = r38.lola()
        t_w = time.time()
        sample = chunk if sample is None else sample
        next_s = self.t + sample
        while self.t < t_to - 0.5 * H:
            t1 = min(self.t + chunk, t_to, next_s)
            nH = max(1, int(round((t1 - self.t) / H)))
            T = [tables(eph, e + self.t, e + self.t + nH * H, H, sun=gm[2] > 0) for e in self.epochs]
            tabs = np.stack([x[0] for x in T]); poles = np.stack([x[1] for x in T]); orbs = np.stack([x[2] for x in T])
            live = np.add.reduceat((self.st == FLYING).astype(np.int64), self.c0) > 0
            act = np.where(live)[0]
            if not len(act):
                break
            # the chains still flying, in their own order (the arrays by chain are copied in and out)
            ht, hv, hn, sp = self.hit_t[act], self.hit_v[act], self.hit_n[act], self.sp_t[act]
            _advance(self.c0[act], self.c1[act], self.ep[act], self.d, self.w, self.st, self.lk, self.l0, 1.0 / self.m, self.kk, self.cd, self.Tbr, tabs, poles, orbs, float(H), nin, self.t,
                     bool(field), F.rl, F.G2, len(F.lat), len(F.lon), float(F.lat_max), float(F.step), terr, bool(terrain), float(r_smooth), bool(self.hold), float(eph.omega), float(gm[0]), float(gm[1]),
                     float(gm[2]), float(r_left), self.dn, self.Tm, self.TmT, self.vmx, self.Cmx, self.CmxT, self.brk, HEIGHTS, ht, hv, hn, sp, bool(self.hits), self.rlow, self.rhigh, self.zmax, self.tcut)
            self.hit_t[act], self.hit_v[act], self.hit_n[act], self.sp_t[act] = ht, hv, hn, sp
            self.t += nH * H
            if self.t >= next_s - 0.5 * H:
                self.samples.append(self.shape()); next_s += sample
        self.wall += time.time() - t_w
        if not quiet:
            print('   %s: t = %.1f d, %.1f%% down, %.2f%% left the Moon, %.0f s' % (label, self.t / DAY, 100 * self.share(DOWN), 100 * self.share(LEFT), self.wall), flush=True)
        return self

    def share(self, state, t=None):
        k = self.st == state
        if t is not None:
            k = k & (self.dn[:, 0] <= t)
        return float(self.m[k].sum() / self.m.sum())

    def shape(self):
        """For each piece: the time, the distance of its center of mass from the Moon's center, the distance between its ends over its
        length, the angle of the line between its ends from the vertical at its center of mass (in the plane of its motion), the share still flying."""
        n = len(self.c0)
        out = np.zeros((n, 5), np.float32)
        for q in range(n):
            i0, i1 = self.c0[q], self.c1[q]
            k = self.st[i0:i1] == FLYING
            out[q, 0] = self.t / DAY
            out[q, 4] = self.m[i0:i1][k].sum() / self.m[i0:i1].sum()
            if k.sum() < 2:
                out[q, 1:4] = np.nan; continue
            D = self.d[i0:i1][k]; M = self.m[i0:i1][k]; W = self.w[i0:i1][k]
            cm = (M[:, None] * D).sum(0) / M.sum(); vm = (M[:, None] * W).sum(0) / M.sum()
            r = np.linalg.norm(cm); up = cm / r
            h = np.cross(cm, vm); h /= np.linalg.norm(h)
            fw = np.cross(h, up)
            b = D[-1] - D[0]
            L = self.l0[i0:i1 - 1].sum()
            out[q, 1] = r; out[q, 2] = np.linalg.norm(b) / L; out[q, 3] = math.atan2(b @ fw, b @ up)
        return out

    def energy(self):
        """Kinetic, elastic, momentum, angular momentum (with no pull from outside: the check of a free chain)."""
        ke = 0.5 * float((self.m * np.einsum('ij,ij->i', self.w, self.w)).sum())
        el = 0.0
        for i in range(self.N - 1):
            if self.lk[i]:
                s = np.linalg.norm(self.d[i + 1] - self.d[i]) - self.l0[i]
                if s > 0:
                    el += 0.5 * self.kk[i] * s * s
        return ke, el, (self.m[:, None] * self.w).sum(0), (self.m[:, None] * np.cross(self.d, self.w)).sum(0)

    def keep(self, tag, **more):
        S = np.stack(self.samples) if self.samples else np.zeros((0, len(self.c0), 5), np.float32)
        np.savez_compressed(os.path.join(LOGS, 'chain_%s.npz' % tag), c0=self.c0, c1=self.c1, ep=self.ep, epochs=self.epochs, d=self.d, w=self.w, m=self.m, st=self.st, lk=self.lk, l0=self.l0, dn=self.dn,
                            Tm=self.Tm, TmT=self.TmT, vmx=np.sqrt(self.vmx), Cmx=self.Cmx, CmxT=self.CmxT, brk=self.brk, hit_t=self.hit_t, hit_v=self.hit_v, hit_n=self.hit_n, sp_t=self.sp_t, rlow=self.rlow,
                            rhigh=self.rhigh, zmax=self.zmax, samples=S, t=self.t, wall=self.wall, soft=self.soft, zeta=self.zeta, hold=self.hold, EA=self.EA, mu=self.mu, Tbr=self.Tbr,
                            nin=getattr(self, 'nin', 0), H=getattr(self, 'H', 0.0), **more)


def kept(tag):
    p = os.path.join(LOGS, 'chain_%s.npz' % tag)
    return dict(np.load(p, allow_pickle=False)) if os.path.exists(p) else None


# ----------------------------------------------------------------------------------------------------------------------
# The cable as it leaves (K5): after the relief waves have gone round, one half of it runs faster than the cable ran and
# the other half slower, and it has no tension
# ----------------------------------------------------------------------------------------------------------------------
def ring_axes(eph, t0):
    X, Y, Z = eph.frame(np.array([float(t0)]))
    return X[0], Y[0], Z[0]


def arc(eph, t0, r, lon0, length, n, speed, ep=0, sense=-1):
    """A piece without tension on the ring over the equator: n masses along `length` meters of arc whose middle is at the longitude lon0
    (degrees), all moving along the ring at `speed` (sense -1: against the Moon's turn, as round 46 has it)."""
    X, Y, Z = ring_axes(eph, t0)
    s = (np.arange(n) / (n - 1.0) - 0.5) * length / r + math.radians(lon0) if n > 1 else np.array([math.radians(lon0)])
    P = np.cos(s)[:, None] * X + np.sin(s)[:, None] * Y
    T = -np.sin(s)[:, None] * X + np.cos(s)[:, None] * Y
    v = np.zeros(n) + speed
    return dict(d=r * P, w=sense * v[:, None] * T, l0=length / (n - 1.0) if n > 1 else 1.0, ep=ep, lon0=lon0 % 360.0)
