#!/usr/bin/env python3
"""
Round 38: the lunar rings.  Rings around the Moon sized with the Earth ring's own sizing, their terrain and gravity,
their shape, the mass driver on them, what they launch and what a broken cable does.
Book: Orbital Ring Engineering, Volume I: Sections 10.1, 17.2, 19.2, 19.4 and 19.5 (a study; no default is changed).
Run: python tools/round38_lunar_rings.py [part ...]     parts: A A2 B C D E F G H (default: all, in that order)
Environment: none of its own (ring_altitude.py's are read for the Earth ring's figures that it compares with)

Brief: Vol_III/Claude_Code_instructions_round38_lunar_rings_2026-12-14.md.  Report: docs/round38_lunar_rings_2026-12.md.
Formulas: docs/round38_derivations_2026-12.md (W1 to W9).  Logs: runs/round38_logs/.

What is taken from the repository and not written again here:
  the sizing            ring_altitude.cable_mass_structural, the book's quadratic, called with the Moon's figures
  the launches          lsm_simulation.py, run as it stands with the ring's radius, gravity and length set to the Moon's
                        (lunar/lunar_config.py with its new altitude setting gives the same radius and gravity)
  the Earth ring        ring_altitude.py (the design ring) and the logs of rounds 9, 35, 36 and 37
Data (data/README.md): the Moon's shape from the Lunar Orbiter Laser Altimeter (LDEM_4) and its gravity field from Lunar
Prospector (LP165P), both from NASA's Planetary Data System.
"""
import os as _os, sys as _sys
ROOT = _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))
_sys.path.insert(0, ROOT)
import gzip
import json
import math
import os
import subprocess
import sys
import time

import numpy as np

import ring_altitude as ring

LOGS = os.path.join(ROOT, 'runs', 'round38_logs')
os.makedirs(LOGS, exist_ok=True)

# ----------------------------------------------------------------------------------------------------------------------
# The Moon, the Earth and the Sun
# ----------------------------------------------------------------------------------------------------------------------
GM_MOON = 4902.801056e9             # m3/s2, the constant of the gravity model LP165P (data/lunar_gravity_jgl165p1.sha.gz)
R_MOON = 1_737_400.0                # m, the reference sphere of the terrain data and of lunar/lunar_config.py
T_MOON = 27.321661 * 86400.0        # s, the Moon's rotation (sidereal month)
W_MOON = 2 * math.pi / T_MOON       # 2.6617e-6 rad/s
GM_EARTH = ring.GM                  # 3.986004418e14
A_MOON = 384_399e3                  # m, the Moon's mean distance from the Earth
V_MOON = math.sqrt((GM_EARTH + GM_MOON) / A_MOON)   # 1,024 m/s for a circular orbit at the mean distance (the mean speed is 1,022)
V_EARTH = 29_780.0                  # m/s, the Earth's mean speed around the Sun
INCL_ECLIPTIC = 1.54                # degrees, the lunar equator to the ecliptic
INCL_ORBIT = 6.68                   # degrees, the lunar equator to the plane of the Moon's orbit
G0 = 9.807

# cable materials.  CNT: the book's (ring_altitude.py).  Steel and titanium: the book gives no figures beyond "near 0.6 GPa";
# these are handbook orders of size [ASSUMED], with the working stress swept.
MATERIALS = {
    'steel': dict(rho=7850.0, E=200e9, sigma=0.6e9, name='steel'),
    'titanium': dict(rho=4430.0, E=114e9, sigma=0.6e9, name='titanium'),
    'CNT': dict(rho=ring.RHO_CNT, E=ring.E_CNT, sigma=ring.SIGMA_CABLE, name='CNT'),
}
HW_SHARE = (ring.M_HARDWARE_M / ring.M_LOAD_M)      # plates on the Earth ring's cable for each kg of casing (0.89)
# The plates carry the casing's weight, so on the Moon they are taken in proportion to the weight they carry [ASSUMED]:
HW_PER_CASING = HW_SHARE * (GM_MOON / (R_MOON + 50e3) ** 2) / ring.G_NET     # 0.17 kg of plate for each kg of casing

# the Earth ring's LIMs (the design run, runs/round9_design/...): two LIMs at a site every 500 m, 12 MW a site
LIM_THRUST = 1.23e3                 # N, the peak thrust of one LIM in the design run (runs/round9_logs/casing6000_report.txt)
LIMS_PER_SITE = 2
SITE_POWER = 12e6                   # W


class Log:
    def __init__(self, name):
        self.path = os.path.join(LOGS, name)
        self.f = open(self.path, 'w', encoding='utf-8')
        self('%s   (tools/round38_lunar_rings.py, %s)' % (name, time.strftime('%Y-%m-%d %H:%M')))

    def __call__(self, s=''):
        print(s, flush=True)
        self.f.write(s + '\n'); self.f.flush()

    def close(self):
        self.f.close()


# ----------------------------------------------------------------------------------------------------------------------
# The sizing: the Earth ring's quadratic with another body's figures (FORMULA W1)
# ----------------------------------------------------------------------------------------------------------------------
def body_ring(alt, mat, m_casing, m_hw=None, sigma=None, GM=GM_MOON, R_body=R_MOON, omega=W_MOON, retrograde=True, quadratic='rising'):
    """ring_altitude.design() written out for any body: the same steps, the same quadratic (ring.cable_mass_structural),
    the same energy (ring.deployment_energy's three terms)."""
    M = MATERIALS[mat]
    sigma = M['sigma'] if sigma is None else sigma
    rho, E = M['rho'], M['E']
    m_hw = HW_PER_CASING * m_casing if m_hw is None else m_hw
    r = R_body + alt
    v_orb = math.sqrt(GM / r)
    v_g = omega * r
    g = GM / r ** 2
    g_net = g - v_g ** 2 / r
    strain = sigma / E
    r0 = r / (1.0 + strain)
    v_build = math.sqrt(GM / r0)
    v_mom = math.sqrt(GM * r0) / r if quadratic == 'rising' else v_orb
    dv = v_mom + v_g if retrograde else v_mom - v_g
    m_s = ring.cable_mass_structural(m_casing, m_hw, dv, v_orb, g_net, r, rho=rho, sigma=sigma, v_mom=v_mom)
    m_c = m_s + m_hw
    v_c = v_mom + m_casing * dv / m_c
    v_rel = v_c + v_g if retrograde else v_c - v_g
    L = 2 * math.pi * r
    T = sigma * m_s / rho
    ke = 0.5 * L * (m_c * (v_c ** 2 - v_build ** 2) + m_casing * (v_g ** 2 - v_build ** 2))
    pe = GM * (m_c + m_casing) * L * (1.0 / r0 - 1.0 / r)
    el = 0.5 * T * strain * 2 * math.pi * r0
    D = m_c * v_rel ** 2 - T                                   # the stiffness against a turn of the path (Equation 3.12)
    need = m_c * m_casing * v_rel ** 2 / (m_c + m_casing)      # the tension at which the pair carries a wave (round 35, T1)
    b2 = (m_c * m_casing * v_rel ** 2 - (m_c + m_casing) * T)
    return dict(alt=alt, mat=mat, m_casing=m_casing, m_hw=m_hw, sigma=sigma, strain=strain, r=r, L=L, v_orb=v_orb, v_g=v_g, g=g, g_net=g_net,
                r_build=r0, alt_build=r0 - R_body, rise=r - r0, v_build=v_build, v_mom=v_mom, shortfall=v_orb - v_mom, dv=dv,
                m_struct=m_s, m_cable=m_c, m_ring=m_c + m_casing, v_cable=v_c, v_rel=v_rel, area=m_s / rho, side=math.sqrt(m_s / rho), T=T,
                M_ring=(m_c + m_casing) * L, E_deploy=ke + pe + el, E_parts=dict(kinetic=ke, potential=pe, elastic=el),
                dv_casing=v_build + v_g if retrograde else v_build - v_g, D=D, T_need=need, margin=T / need,
                a_pair=m_c * v_rel / (m_c + m_casing), b_pair=(math.sqrt(b2) / (m_c + m_casing)) if b2 > 0 else 0.0,
                n=math.sqrt(GM / r ** 3))


def earth_ring():
    """The design ring of the book, from ring_altitude.py, in the same form."""
    d = ring.design()
    m_c, m_k, v, T = d['m_cable'], ring.M_LOAD_M, d['v_rel'], d['tension']
    b2 = m_c * m_k * v * v - (m_c + m_k) * T
    return dict(r=d['r'], L=d['L_ring'], g=d['g'], v_orb=d['v_orbit'], m_cable=m_c, m_casing=m_k, m_ring=m_c + m_k, v_cable=d['v_cable'], v_rel=v, T=T,
                D=m_c * v * v - T, margin=T * (m_c + m_k) / (m_c * m_k * v * v), b_pair=math.sqrt(b2) / (m_c + m_k), M_ring=d['M_ring'],
                E_deploy=d['E_deploy'], shortfall=d['v_orbit'] - d['v_mom'], n=math.sqrt(ring.GM / d['r'] ** 3), strain=ring.STRAIN_DESIGN)


def deployment(d, spacing):
    """The deployment with the Earth ring's LIM sites at another spacing (FORMULA W2): the time is the longer of the time the
    thrust needs to take the casing's speed away and the time the site's power needs to supply the energy."""
    per_m = LIMS_PER_SITE * LIM_THRUST / spacing                 # N on each meter of casing
    t_thrust = d['m_casing'] * d['dv_casing'] / per_m
    t_power = (d['E_deploy'] / d['L']) * spacing / SITE_POWER
    t = max(t_thrust, t_power)
    return dict(spacing=spacing, sites=d['L'] / spacing, lims=LIMS_PER_SITE * d['L'] / spacing, t=t, t_thrust=t_thrust, t_power=t_power,
                P_mean=d['E_deploy'] / t, P_peak_site=min(SITE_POWER, LIMS_PER_SITE * LIM_THRUST * d['v_rel']))


# ----------------------------------------------------------------------------------------------------------------------
# The Moon's shape and gravity along a great circle
# ----------------------------------------------------------------------------------------------------------------------
_LOLA = None
_GRAV = None


def lola():
    global _LOLA
    if _LOLA is None:
        raw = gzip.open(os.path.join(ROOT, 'data', 'lola_ldem_4.img.gz'), 'rb').read()
        _LOLA = np.frombuffer(raw, dtype='<i2').reshape(720, 1440).astype(float) * 0.5      # m above 1,737.4 km; line 0 at +89.875 deg, sample 0 at 0.125 deg E
    return _LOLA


def height(lat, lon):
    """Terrain height (m above the 1,737.4 km sphere) at latitude and east longitude in degrees, bilinear."""
    H = lola()
    y = (89.875 - np.asarray(lat, float)) * 4.0
    x = (np.asarray(lon, float) % 360.0 - 0.125) * 4.0
    y = np.clip(y, 0, 719 - 1e-9)
    i0 = np.floor(y).astype(int); fy = y - i0
    j0 = np.floor(x).astype(int); fx = x - j0
    j0 = j0 % 1440; j1 = (j0 + 1) % 1440
    i1 = np.minimum(i0 + 1, 719)
    return (H[i0, j0] * (1 - fx) + H[i0, j1] * fx) * (1 - fy) + (H[i1, j0] * (1 - fx) + H[i1, j1] * fx) * fy


def gravity_model():
    global _GRAV
    if _GRAV is None:
        lines = gzip.open(os.path.join(ROOT, 'data', 'lunar_gravity_jgl165p1.sha.gz'), 'rt').read().split('\n')
        head = [x.strip() for x in lines[0].split(',')]
        Rref = float(head[0]) * 1e3; GM = float(head[1]) * 1e9; N = int(head[3])
        C = np.zeros((N + 1, N + 1)); S = np.zeros((N + 1, N + 1))
        for ln in lines[1:]:
            q = ln.split(',')
            if len(q) < 4:
                continue
            n, m = int(q[0]), int(q[1])
            C[n, m] = float(q[2]); S[n, m] = float(q[3])
        _GRAV = dict(R=Rref, GM=GM, N=N, C=C, S=S)
    return _GRAV


def circle_points(pole_lat, pole_lon, n=1440):
    """Points of the great circle whose pole is at (pole_lat, pole_lon), degrees: unit vectors, latitudes, longitudes and
    the angle s along the circle.  The circle is run in the sense of the Moon's rotation when the pole is the north pole."""
    pl, po = math.radians(pole_lat), math.radians(pole_lon)
    nz = np.array([math.cos(pl) * math.cos(po), math.cos(pl) * math.sin(po), math.sin(pl)])
    a = np.array([-math.sin(po), math.cos(po), 0.0]) if abs(pole_lat) < 89.999 else np.array([1.0, 0.0, 0.0])
    a -= nz * np.dot(a, nz); a /= np.linalg.norm(a)
    b = np.cross(nz, a)
    s = np.arange(n) * 2 * math.pi / n
    P = np.outer(np.cos(s), a) + np.outer(np.sin(s), b)
    lat = np.degrees(np.arcsin(np.clip(P[:, 2], -1, 1))); lon = np.degrees(np.arctan2(P[:, 1], P[:, 0])) % 360.0
    return s, P, lat, lon


def gravity_on_circle(lat, lon, r, n_max=None):
    """The anomaly of the potential T (m2/s2) and of the radial pull, outward positive (m/s2), at radius r at the given points
    (degrees), from degree 2 to n_max of LP165P (FORMULA W3).  Fully normalised Legendre functions by the usual recursion."""
    Gm = gravity_model()
    N = Gm['N'] if n_max is None else min(n_max, Gm['N'])
    phi = np.radians(np.asarray(lat, float)); lam = np.radians(np.asarray(lon, float))
    t, u = np.sin(phi), np.cos(phi)
    q = Gm['R'] / r
    T = np.zeros_like(t); dTdr = np.zeros_like(t)
    cosm = [np.cos(m * lam) for m in range(N + 1)]; sinm = [np.sin(m * lam) for m in range(N + 1)]
    Pmm = np.ones_like(t)                                  # P_00
    for m in range(0, N + 1):
        if m == 1:
            Pmm = math.sqrt(3.0) * u
        elif m > 1:
            Pmm = math.sqrt((2 * m + 1) / (2.0 * m)) * u * Pmm
        Pnm2 = np.zeros_like(t); Pnm1 = Pmm
        for n in range(m, N + 1):
            if n == m:
                Pn = Pmm
            else:
                a = math.sqrt((4.0 * n * n - 1) / (n * n - m * m))
                bb = math.sqrt(((n - 1.0) ** 2 - m * m) / (4.0 * (n - 1) ** 2 - 1)) if n - 1 > m else 0.0
                Pn = a * (t * Pnm1 - bb * Pnm2)
                Pnm2, Pnm1 = Pnm1, Pn
            if n >= 2:
                term = Pn * (Gm['C'][n, m] * cosm[m] + Gm['S'][n, m] * sinm[m]) * q ** n
                T += term; dTdr += -(n + 1) * term
    return Gm['GM'] / r * T, Gm['GM'] / r ** 2 * dTdr


def ring_in_field(pole_lat, pole_lon, r, n_pts=1440):
    """A ring on a great circle at radius r in the Moon's uneven gravity (FORMULA W3): the radial and along-track pulls, the
    standing pull on the whole ring, the off-center place where a rigid ring would balance, and how far the pieces of an
    unstressed ring in orbit are pushed in and out as they go round."""
    s, P, lat, lon = circle_points(pole_lat, pole_lon, n_pts)
    T, ar = gravity_on_circle(lat, lon, r)
    ar = ar - ar.mean()
    Tk = np.fft.rfft(T)
    k = np.arange(len(Tk))
    a_s = np.fft.irfft(1j * k * Tk, n_pts) / r               # (1/r) dT/ds, along the direction of travel
    n = math.sqrt(GM_MOON / r ** 3)
    # the standing pull on the whole ring, for each kg/m of ring: the mean of the pull's vector around the circle
    ax = float(np.mean(ar * np.cos(s) - a_s * np.sin(s))); ay = float(np.mean(ar * np.sin(s) + a_s * np.cos(s)))
    a1 = math.hypot(ax, ay)
    offset = 2 * a1 / n ** 2                                  # a rigid ring balances where M n^2 d / 2 = M a1 (round 26's statics)
    # an orbiting piece: Hill's equations forced at m n, m >= 2
    ark = np.fft.rfft(ar) / n_pts; ask = np.fft.rfft(a_s) / n_pts
    xk = np.zeros_like(ark)
    for m in range(2, len(ark)):
        xk[m] = (ark[m] - (2j / m) * ask[m]) / (n * n * (1 - m * m))
    x = np.fft.irfft(xk * n_pts, n_pts)
    h = height(lat, lon)
    return dict(s=s, lat=lat, lon=lon, ar=ar, a_s=a_s, a1=a1, a1_dir=math.degrees(math.atan2(ay, ax)) % 360, offset=offset, x=x, h=h,
                ar_rms=float(ar.std()), ar_max=float(np.abs(ar).max()), as_max=float(np.abs(a_s).max()), x_max=float(np.abs(x).max()),
                h_max=float(h.max()), h_min=float(h.min()), h_mean=float(h.mean()), lon_hmax=float(lon[h.argmax()]), lat_hmax=float(lat[h.argmax()]))


PARTS = {}


def main():
    want = [a for a in sys.argv[1:] if not a.startswith('-')] or list(PARTS)
    for p in want:
        PARTS[p]()



# ----------------------------------------------------------------------------------------------------------------------
# PART A: the rings
# ----------------------------------------------------------------------------------------------------------------------
ALTS = (50e3, 100e3)
CASINGS = (1000.0, 3000.0, 12000.0)
SUN = 1361.0             # W/m2 at the Moon
CELL = 0.25              # share of the sunlight a panel turns into power [ASSUMED]
LIT = lambda alt: (180.0 + 2 * math.degrees(math.acos(R_MOON / (R_MOON + alt)))) / 360.0    # share of an equatorial ring in sunlight


def part_a():
    log = Log('partA_rings.txt')
    E = earth_ring()
    log('Part A.  Lunar rings sized with the Earth ring\'s own quadratic (FORMULA W1: ring_altitude.cable_mass_structural with the Moon\'s figures).')
    log('The Moon: GM %.6e m3/s2 (LP165P), radius %.1f km, turns once in %.4f days (%.4e rad/s).' % (GM_MOON, R_MOON / 1e3, T_MOON / 86400, W_MOON))
    log('Cable materials: steel %.0f kg/m3, %.0f GPa, working at %.1f GPa; titanium %.0f kg/m3, %.0f GPa, working at %.1f GPa [ASSUMED, handbook orders of size;' % (
        MATERIALS['steel']['rho'], MATERIALS['steel']['E'] / 1e9, MATERIALS['steel']['sigma'] / 1e9, MATERIALS['titanium']['rho'], MATERIALS['titanium']['E'] / 1e9, MATERIALS['titanium']['sigma'] / 1e9))
    log('the book says only "near 0.6 GPa"]; CNT as the Earth ring\'s, %.0f kg/m3, %.0f GPa, working at %.1f GPa.' % (MATERIALS['CNT']['rho'], MATERIALS['CNT']['E'] / 1e9, MATERIALS['CNT']['sigma'] / 1e9))
    log('Plates on the cable: %.3f kg for each kg of casing (the Earth ring\'s %.2f, in proportion to the weight they carry) [ASSUMED; a row with none is given].' % (HW_PER_CASING, HW_SHARE))
    log('The cable runs against the Moon\'s rotation, as the Earth ring\'s does; the other way changes the figures by 0.6 %.')
    out = []
    for alt in ALTS:
        d0 = body_ring(alt, 'steel', 1000.0)
        log('')
        log('=== Ring %.0f km above the Moon: radius %.1f km, circumference %.0f km, gravity %.4f m/s2, orbital velocity %.1f m/s, the casing turns with the Moon at %.2f m/s ===' % (
            alt / 1e3, d0['r'] / 1e3, d0['L'] / 1e3, d0['g'], d0['v_orb'], d0['v_g']))
        log('   %-9s %8s %10s %10s %9s %8s %8s %8s %8s %8s %8s %9s %9s %10s' % ('cable', 'casing', 'structural', 'cable and', 'cable kg', 'cable', 'past the', 'tension', 'stretch', 'built', 'rise', 'cable', 'whole', 'deployment'))
        log('   %-9s %8s %10s %10s %9s %8s %8s %8s %8s %8s %8s %9s %9s %10s' % ('', 'kg/m', 'cable kg/m', 'plates', 'per kg of', 'm/s', 'casing', 'GN', '%', 'at km', 'km', 'side m', 'ring Mt', 'energy EJ'))
        for mat in ('steel', 'titanium', 'CNT'):
            for mk in CASINGS:
                d = body_ring(alt, mat, mk)
                out.append(d)
                log('   %-9s %8.0f %10.0f %10.0f %9.2f %8.1f %8.1f %8.2f %8.2f %8.1f %8.2f %9.2f %9.1f %10.4f' % (
                    mat, mk, d['m_struct'], d['m_cable'], d['m_cable'] / mk, d['v_cable'], d['v_rel'], d['T'] / 1e9, d['strain'] * 100, d['alt_build'] / 1e3, d['rise'] / 1e3, d['side'], d['M_ring'] / 1e9, d['E_deploy'] / 1e18))
    log('')
    log('   The Earth ring for comparison: casing 12,000 kg/m, cable and plates %.0f kg/m (%.2f for each kg of casing), %.1f m/s, %.1f GN, stretch %.1f %%, %.0f Mt, %.2f EJ.' % (
        E['m_cable'], E['m_cable'] / E['m_casing'], E['v_cable'], E['T'] / 1e9, E['strain'] * 100, E['M_ring'] / 1e9, E['E_deploy'] / 1e18))
    log('   Why the steel ring is so heavy: the casing\'s momentum goes into the cable, and that leaves the cable with a tension of about (casing mass) x (orbital velocity)^2.')
    log('   The cable for each kg of casing is then about density x v_orbit^2 / stress: %.1f for steel and %.1f for titanium at 0.6 GPa, %.2f for CNT at 12.5 GPa, %.2f for the Earth ring.' % (
        7850 * d0['v_orb'] ** 2 / 0.6e9, 4430 * d0['v_orb'] ** 2 / 0.6e9, 1700 * d0['v_orb'] ** 2 / 12.5e9, 1700 * E['v_orb'] ** 2 / 12.5e9))
    log('   The book\'s "near 0.6 GPa" is 12.5 GPa x (1,657 / 7,504)^2 = %.3f GPa.  That is the stress of a cable of CNT\'s density with the Earth ring\'s share of cable to casing.' % (12.5 * (d0['v_orb'] / E['v_orb']) ** 2))
    log('   Steel is 4.6 times as dense, so a steel cable at 0.6 GPa has 4.6 times that share.')
    log('')
    log('   What the working stress and the plates do (50 km, casing 1,000 kg/m):')
    log('   %-28s %10s %10s %9s %9s %9s %9s' % ('', 'cable kg/m', 'm/s', 'GN', 'built km', 'rise km', 'ring Mt'))
    for label, mat, kw in (('steel at 0.3 GPa', 'steel', dict(sigma=0.3e9)), ('steel at 0.6 GPa', 'steel', {}), ('steel at 1.0 GPa', 'steel', dict(sigma=1.0e9)), ('steel at 0.6 GPa, no plates', 'steel', dict(m_hw=0.0)),
                           ('titanium at 0.3 GPa', 'titanium', dict(sigma=0.3e9)), ('titanium at 0.6 GPa', 'titanium', {}), ('titanium at 0.8 GPa', 'titanium', dict(sigma=0.8e9)),
                           ('steel, cable with the Moon', 'steel', dict(retrograde=False)),
                           ('CNT at 12.5 GPa', 'CNT', {}), ('CNT at 6 GPa', 'CNT', dict(sigma=6e9)), ('CNT at 3 GPa', 'CNT', dict(sigma=3e9))):
        d = body_ring(50e3, mat, 1000.0, **kw)
        log('   %-28s %10.0f %10.1f %9.2f %9.1f %9.2f %9.1f' % (label, d['m_cable'], d['v_cable'], d['T'] / 1e9, d['alt_build'] / 1e3, d['rise'] / 1e3, d['M_ring'] / 1e9))
    log('')
    log('=== The deployment (FORMULA W2) ===')
    log('The Earth ring\'s LIM sites as they are: %d LIMs a site, %.2f kN a LIM at the most (the design run), %.0f MW a site.  The time is the longer of what the thrust' % (LIMS_PER_SITE, LIM_THRUST / 1e3, SITE_POWER / 1e6))
    log('needs to take the casing\'s speed away and what the site\'s power needs to supply the energy.  Mean power is the deployment energy over that time; losses in the LIMs are not counted.')
    log('Panels: %.0f W/m2 of sunlight, %.0f %% into power [ASSUMED]; a ring %.0f km up has %.1f %% of its length in sunlight at any time; flat panels facing away from the Moon give 2/pi of' % (SUN, CELL * 100, 50, LIT(50e3) * 100))
    log('the sun-facing figure as a mean over the lit part.  "On the ground" is the same panels on the ground under the ring: half of them in sunlight.')
    log('   %-9s %7s %8s %9s %8s %8s %9s %11s %10s %11s %12s %12s' % ('cable', 'casing', 'sites', 'sites', 'LIMs', 'days', 'limited', 'mean power', 'W on each', 'site at the', 'panel on the', 'panel on the'))
    log('   %-9s %7s %8s %9s %8s %8s %9s %11s %10s %11s %12s %12s' % ('', 'kg/m', 'every', '', '', '', 'by', 'GW', 'm of ring', 'end, MW', 'ring, m2/m', 'ground, m2/m'))
    dep = []
    for mat in ('steel', 'titanium'):
        for mk in CASINGS:
            d = body_ring(50e3, mat, mk)
            for sp in (500.0, 5e3, 50e3):
                q = deployment(d, sp)
                w = q['P_mean'] / d['L']
                dep.append(dict(mat=mat, mk=mk, **q))
                log('   %-9s %7.0f %7.1fkm %9.0f %8.0f %8.1f %9s %11.3f %10.1f %11.2f %12.2f %12.2f' % (mat, mk, sp / 1e3, q['sites'], q['lims'], q['t'] / 86400, 'thrust' if q['t_thrust'] >= q['t_power'] else 'power',
                                                                                 q['P_mean'] / 1e9, w, q['P_peak_site'] / 1e6, w / (SUN * CELL * LIT(50e3) * 2 / math.pi), w / (SUN * CELL * 0.5 * 2 / math.pi)))
    log('   The Earth ring: %.0f sites, 368.0 days, %.2f EJ, a mean of %.0f GW (the design run).' % (E['L'] / 500.0, E['E_deploy'] / 1e18, E['E_deploy'] / (368.0 * 86400) / 1e9))
    json.dump([{k: v for k, v in d.items() if not isinstance(v, dict)} for d in out], open(os.path.join(LOGS, 'partA.json'), 'w'), indent=1)
    log.close()


def part_a2():
    log = Log('partA2_terrain_and_gravity.txt')
    log('Part A2.  How low a ring can be: the terrain under it, the Moon\'s uneven gravity, and the room for station keeping (FORMULA W3 on the data).')
    log('Terrain: the laser altimeter\'s grid at 4 points to a degree (7.6 km at the equator), which smooths the sharpest peaks: its highest point is %.0f m where the' % lola().max())
    log('mission\'s own highest point is 10,786 m (5.41 N, 201.37 E) [the second figure from the literature, not from this file].  Gravity: Lunar Prospector LP165P to degree 165.')
    log('')
    log('1. Along great circles, for a ring in orbit at the height given (before the deployment the ring is a ring of pieces in orbit, with no tension in it).')
    log('   "Standing pull" is the mean pull of the uneven field on the whole ring, for each kg of ring.  "Balances" is how far off-center a stiff ring would sit to cancel it')
    log('   (statics, as round 26 did for the Earth: the place is not a stable one).  "In and out" is how far the pieces of the ring are pushed as they go round (shapes of 2 waves and more).')
    log('   %-34s %7s %9s %9s %9s %10s %9s %9s %10s' % ('great circle', 'height', 'terrain', 'terrain', 'uneven', 'standing', 'balances', 'in and', 'highest'))
    log('   %-34s %7s %9s %9s %9s %10s %9s %9s %10s' % ('', 'km', 'highest m', 'mean m', 'pull, max', 'pull', 'off-center', 'out, m', 'terrain at'))
    log('   %-34s %7s %9s %9s %9s %10s %9s %9s %10s' % ('', '', '', '', 'mm/s2', 'mm/s2', 'm', '', ''))
    rows = []
    circles = (('the equator', 90.0, 0.0), ('through the poles, 0 and 180 E', 0.0, 90.0), ('through the poles, 90 and 270 E', 0.0, 0.0), ('through the poles, 45 and 225 E', 0.0, 135.0),
               ('tilted 45 degrees, node at 0 E', 45.0, 270.0), ('tilted 6.68 degrees (the orbit\'s plane)', 90.0 - INCL_ORBIT, 270.0))
    for name, pla, plo in circles:
        for alt in (15e3, 25e3, 45e3, 50e3, 100e3):
            q = ring_in_field(pla, plo, R_MOON + alt)
            rows.append(dict(name=name, alt=alt, **{k: q[k] for k in ('h_max', 'h_mean', 'h_min', 'ar_max', 'ar_rms', 'as_max', 'a1', 'a1_dir', 'offset', 'x_max', 'lon_hmax', 'lat_hmax')}))
            log('   %-34s %7.0f %9.0f %9.0f %9.2f %10.3f %9.0f %9.0f %5.1f N %5.1f E' % (name, alt / 1e3, q['h_max'], q['h_mean'], q['ar_max'] * 1e3, q['a1'] * 1e3, q['offset'], q['x_max'], q['lat_hmax'], q['lon_hmax']))
    log('')
    log('2. The least height.  The ring is built in orbit at the build radius and rises by its stretch, so what has to clear the terrain is the build orbit.')
    room = 2000.0
    log('   Room for station keeping: the pieces are pushed in and out by tens to hundreds of meters and the ring balances a few hundred meters off-center (item 1).')
    log('   Holding it there is an active control (round 27b; Part C).  Taking %.0f m of room, about five times the largest figures above at 15 to 25 km [ASSUMED]:' % room)
    log('   %-12s %-22s %12s %12s %12s' % ('cable', 'great circle', 'terrain, m', 'built at km', 'ring at km'))
    least = []
    for mat, sig in (('steel', 0.6e9), ('steel', 1.0e9), ('titanium', 0.6e9), ('CNT', 12.5e9), ('CNT', 6e9)):
        for cname, hmax in (('the equator', max(r_['h_max'] for r_ in rows if r_['name'] == 'the equator')), ('any plane (10,786 m)', 10786.0)):
            strain = sig / MATERIALS[mat]['E']
            rb = R_MOON + hmax + room
            least.append(dict(mat=mat, sigma=sig, circle=cname, build=rb - R_MOON, final=rb * (1 + strain) - R_MOON))
            log('   %-12s %-22s %12.0f %12.1f %12.1f' % ('%s %.1f GPa' % (mat, sig / 1e9), cname, hmax, (rb - R_MOON) / 1e3, (rb * (1 + strain) - R_MOON) / 1e3))
    log('   So steel and titanium rings clear the terrain from about 16 to 23 km up, and 50 km leaves 30 km to spare.  A CNT cable at 12.5 GPa stretches 2.5 %, which is')
    log('   %.1f km of radius: it cannot be built for a 50 km ring (its build orbit would be at %.1f km), and needs about 55 to 57 km at the least.' % (0.025 / 1.025 * (R_MOON + 50e3) / 1e3, body_ring(50e3, 'CNT', 1000.0)['alt_build'] / 1e3))
    json.dump(dict(rows=rows, least=least, room=room), open(os.path.join(LOGS, 'partA2.json'), 'w'), indent=1)
    log.close()


# ----------------------------------------------------------------------------------------------------------------------
# PART B: built up from the surface
# ----------------------------------------------------------------------------------------------------------------------
def scan_circles(step=3.0, n_pts=1440):
    """Every great circle whose pole is on a grid of `step` degrees: the highest terrain on it, the mean, the lowest."""
    cache = os.path.join(LOGS, 'circle_scan_%g.json' % step)
    if os.path.exists(cache):
        return json.load(open(cache))
    out = []
    for pla in np.arange(0.0, 90.0 + 1e-9, step):
        for plo in (np.arange(0.0, 360.0, step) if pla < 90.0 else [0.0]):
            s, P, lat, lon = circle_points(pla, plo, n_pts)
            h = height(lat, lon)
            out.append((float(pla), float(plo), float(h.max()), float(h.mean()), float(h.min())))
    json.dump(out, open(cache, 'w'))
    return out


def part_b():
    log = Log('partB_from_the_surface.txt')
    log('Part B.  A ring built up from the surface (FORMULA W4 on the terrain data).')
    sc = np.array(scan_circles())
    log('')
    log('1. The terrain along great circles (%d circles, poles every 3 degrees; heights above the 1,737.4 km sphere; the grid smooths peaks by a few hundred meters).' % len(sc))
    tow = sc[:, 2] - sc[:, 3]
    for name, i in (('the equator', int(np.argmin(np.abs(sc[:, 0] - 90.0)))), ('least highest point', int(np.argmin(sc[:, 2]))), ('least mean tower', int(np.argmin(tow))), ('greatest highest point', int(np.argmax(sc[:, 2]))),
                    ('least range, high to low', int(np.argmin(sc[:, 2] - sc[:, 4])))):
        pla, plo, hx, hm, hn = sc[i]
        log('   %-26s pole at %4.0f N %4.0f E (tilted %4.0f degrees to the equator): highest %6.0f m, mean %6.0f m, lowest %6.0f m; a level ring at the highest point stands %5.0f m above the ground as a mean, %5.0f m at the most.' % (
            name, pla, plo, 90 - pla, hx, hm, hn, hx - hm, hx - hn))
    log('   Over all circles: the highest point is between %.0f and %.0f m, and the mean height of the supports between %.0f and %.0f m.' % (sc[:, 2].min(), sc[:, 2].max(), tow.min(), tow.max()))
    log('')
    q = ring_in_field(90.0, 0.0, R_MOON + 9000.0)
    log('2. A ring on supports, brought to speed there.  The casing stands on towers at one radius, just above the highest ground on its circle; the cable is spun up inside it.')
    log('   The LIMs push against a casing that is fixed to the Moon, so the Moon takes the reaction.  The cable does not have to take up the casing\'s momentum, and the sizing')
    log('   quadratic of Part A does not apply.  What ties the cable\'s mass to the casing\'s then is only the force balance: T = m_c (v^2 - g r) - m_k g r.')
    r0 = R_MOON + 9000.0; g = GM_MOON / r0 ** 2; vo = math.sqrt(GM_MOON / r0)
    log('   At 9 km (radius %.1f km): gravity %.4f m/s2, orbital velocity %.1f m/s.' % (r0 / 1e3, g, vo))
    log('   %-10s %8s %10s %10s %10s %10s %12s %12s %12s' % ('cable', 'casing', 'cable', 'speed', 'tension', 'stress', 'rises when', 'weight on', 'tension for'))
    log('   %-10s %8s %10s %10s %10s %10s %12s %12s %12s' % ('', 'kg/m', 'kg/m', 'm/s', 'GN', 'GPa', 'stretched, km', 'towers kN/m', 'a wave, GN'))
    rowsB = []
    for mat in ('steel', 'titanium'):
        M = MATERIALS[mat]
        for mk in (1000.0, 12000.0):
            for ratio in (1.0, 5.0, 33.5 if mat == 'steel' else 19.3):
                mc = ratio * mk
                # run the cable at its working stress: T = sigma m_c / rho
                T = M['sigma'] * mc / M['rho']
                v = math.sqrt(g * r0 + (mk * g * r0 + T) / mc)
                need = mk * g * r0 * (mc + mk) / mc
                rowsB.append(dict(mat=mat, mk=mk, mc=mc, v=v, T=T, need=need))
                log('   %-10s %8.0f %10.0f %10.1f %10.2f %10.2f %12.2f %12.1f %12.2f' % (mat, mk, mc, v, T / 1e9, M['sigma'] / 1e9, M['sigma'] / M['E'] * r0 / 1e3, (mc + mk) * g / 1e3, need / 1e9))
    log('   A light cable at its working stress runs faster and carries the casing with far less mass.  Its tension is far below what the pair needs to carry a wave (Part C),')
    log('   so the cable and casing do not hold their own shape.  On towers they do not have to: the ground holds the casing at every tower.')
    log('   The ring can leave its towers by the cable\'s stretch only, %.1f km for steel and %.1f km for titanium at 0.6 GPa.  It stays a low ring.' % (0.003 * r0 / 1e3, 0.6e9 / 114e9 * r0 / 1e3))
    log('')
    log('3. The towers.  A column of even stress that carries the mass m of each meter of ring at its top, over a height H, in a material of working stress s and density rho,')
    log('   has a mass of m (exp(rho g H / s) - 1) for each meter of ring; its own weight is in that.  Steel towers at 250 MPa [ASSUMED], buckling not checked:')
    i_eq = int(np.argmin(np.abs(sc[:, 0] - 90.0))); i_best = int(np.argmin(tow))
    for name, i in (('the equator', i_eq), ('the circle with the least mean tower', i_best)):
        Hm = sc[i, 2] - sc[i, 3]
        for label, w in (('a light ring, cable = casing = 1,000 kg/m', 2000.0 * g), ('casing 1,000 kg/m with the steel cable of Part A', 34526.0 * g), ('casing 12,000 kg/m, cable = casing', 24000.0 * g)):
            log('   %-38s mean tower %5.0f m, %-48s: %8.0f kg of tower on each meter of ring.' % (name, Hm, label, w / g * (math.exp(7850 * 1.62 * Hm / 250e6) - 1)))
    log('   The highest single tower is the range from high to low on the circle: %.0f m on the equator.  A steel column at 250 MPa on the Moon could stand %.0f km before its own weight used up its strength.' % (
        sc[i_eq, 2] - sc[i_eq, 4], 250e6 / (7850 * 1.62) / 1e3))
    log('')
    log('4. A track on the ground with no cable (what lunar/ models).  The sled is held down by rails against (v^2 / R - g).  At the surface:')
    for v in (1.68e3, 2.38e3, 5e3, 7.4e3, 14.6e3, 30e3):
        a = v * v / R_MOON - GM_MOON / R_MOON ** 2
        log('   %5.2f km/s: %7.1f m/s2 (%5.2f g) outward; a sled of 525 kg/m pulls up on its rails with %7.1f kN/m, and 50 t on a meter with %8.0f kN/m.' % (v / 1e3, a, a / G0, 525 * a / 1e3, 50525 * a / 1e3))
    log('   The ground carries any of this.  What a ground track cannot do is follow the ground: at 14.6 km/s a bend of the track of 1 m over 10 km is %.1f m/s2 across or up and down.' % (8 * 1.0 / 1e8 * 14.6e3 ** 2))
    log('   So a fast ground track is a level viaduct on the same towers as item 3, and the difference from the ring on towers is only whether a cable carries the load or the towers do.')
    json.dump(dict(scan_best=[float(x) for x in sc[i_best]], scan_eq=[float(x) for x in sc[i_eq]], rows=rowsB), open(os.path.join(LOGS, 'partB.json'), 'w'), indent=1)
    log.close()


PARTS.update(A=part_a, A2=part_a2, B=part_b)


# ----------------------------------------------------------------------------------------------------------------------
# PART C: the shape of a lunar ring
# ----------------------------------------------------------------------------------------------------------------------
def ring_modes(d, **kw):
    """Round 33's linear model of the ring's shapes (tools/round33_modes.RingModes) for one of the rings of Part A."""
    sys.path.insert(0, os.path.join(ROOT, 'tools'))
    from round33_modes import RingModes
    M = MATERIALS[d['mat']]
    return RingModes(radius=d['r'], v_cable=d['v_cable'], v_casing=d['v_g'], mc=d['m_cable'], mk=d['m_casing'], ea=M['E'] * d['m_struct'] / M['rho'], gm=GM_MOON, **kw)


def part_c():
    sys.path.insert(0, os.path.join(ROOT, 'tools'))
    from round33_modes import RingModes
    log = Log('partC_shape.txt')
    E = earth_ring()
    log('Part C.  The shape of a lunar ring (FORMULA W5; the growth times are LIN, round 33\'s linear model of the ring\'s shapes with the Moon\'s figures).')
    log('')
    log('1. The shortfall and the tension for the shape (Section 3.8, Equation 3.13).  The ring ends its deployment with the build orbit\'s angular momentum, so taken as a')
    log('   whole it is short of orbital velocity by about half of the cable\'s stretch.  "Needed" is the tension at which a bulge neither grows nor dies with the gap held.')
    log('   %-9s %6s %8s %10s %10s %9s %9s %9s %9s %10s' % ('cable', 'km', 'casing', 'orbital', 'momentum', 'short', 'tension', 'needed', 'share', 'a bulge of'))
    log('   %-9s %6s %8s %10s %10s %9s %9s %9s %9s %10s' % ('', '', 'kg/m', 'm/s', 'm/s', 'm/s', 'GN', 'GN', '', '100 km grows'))
    log('   %-9s %6s %8s %10s %10s %9s %9s %9s %9s %10s' % ('', '', '', '', '', '', '', '', '', 'by e in, s'))
    rows = []
    for alt, mat, mk in ((50e3, 'steel', 1000.0), (50e3, 'steel', 12000.0), (100e3, 'steel', 1000.0), (50e3, 'titanium', 1000.0), (50e3, 'titanium', 12000.0), (100e3, 'CNT', 1000.0), (100e3, 'CNT', 12000.0)):
        d = body_ring(alt, mat, mk)
        t100 = 100e3 / (2 * math.pi * d['b_pair']) if d['b_pair'] > 0 else float('inf')
        rows.append(dict(alt=alt, mat=mat, mk=mk, shortfall=d['shortfall'], T=d['T'], need=d['T_need'], margin=d['margin'], a=d['a_pair'], b=d['b_pair'], t100=t100))
        log('   %-9s %6.0f %8.0f %10.1f %10.1f %9.2f %9.2f %9.2f %9.3f %10.0f' % (mat, alt / 1e3, mk, d['v_orb'], d['v_mom'], d['shortfall'], d['T'] / 1e9, d['T_need'] / 1e9, d['margin'], t100))
    log('   %-9s %6.0f %8.0f %10.1f %10.1f %9.2f %9.2f %9.2f %9.3f %10.0f' % ('Earth ring', 700, 12000, E['v_orb'], E['v_orb'] - E['shortfall'], E['shortfall'], E['T'] / 1e9, E['T'] / E['margin'] / 1e9, E['margin'], 100e3 / (2 * math.pi * E['b_pair'])))
    log('   Every lunar ring is short too, by 2.5 m/s for steel and 4.3 m/s for titanium against the Earth ring\'s 92 m/s, and every one has less tension than a bulge needs.')
    log('   The lunar rings are nearer the edge (0.90 to 0.98 against 0.81), so a short bulge grows more slowly: the speed b of round 35 (formula T1) is %.0f m/s for steel, %.0f for' % (rows[0]['b'], rows[3]['b']))
    log('   titanium and %.0f for CNT, against the Earth ring\'s %.0f m/s.  A bulge of wavelength W grows by e in W / (2 pi b).' % (rows[5]['b'], E['b_pair']))
    log('')
    log('2. The whole-ring shapes with the gap held stiffly (LIN).  Time to grow by e, in minutes; shape 1 is the shift off-center, 2 the oval.')
    log('   %-22s %8s %8s %8s %8s %8s %8s %10s %10s' % ('ring', '1', '2', '3', '4', '6', '12', '20', '100'))
    out2 = []
    for alt, mat, mk in ((50e3, 'steel', 1000.0), (50e3, 'steel', 12000.0), (50e3, 'titanium', 1000.0), (100e3, 'CNT', 1000.0)):
        d = body_ring(alt, mat, mk)
        rm = ring_modes(d, bearing=dict(kind='spring', kb=1e9, cb=0.0))
        ef = [1.0 / rm.growth(n)[0] / 60.0 for n in (1, 2, 3, 4, 6, 12, 20, 100)]
        out2.append(dict(alt=alt, mat=mat, mk=mk, efolds=ef, T0=rm.T0))
        log('   %-22s %s    (the model\'s own tension %.3f GN, the sizing\'s %.3f)' % ('%s, %.0f km, %.0f kg/m' % (mat, alt / 1e3, mk), ' '.join('%8.1f' % x for x in ef[:6]) + ' '.join('%10.2f' % x for x in ef[6:]), rm.T0 / 1e9, d['T'] / 1e9))
    rmE = RingModes(bearing=dict(kind='spring', kb=1e9, cb=0.0))
    efE = [1.0 / rmE.growth(n)[0] / 60.0 for n in (1, 2, 3, 4, 6, 12, 20, 100)]
    log('   %-22s %s' % ('the Earth ring', ' '.join('%8.1f' % x for x in efE[:6]) + ' '.join('%10.2f' % x for x in efE[6:])))
    n_m = math.sqrt(GM_MOON / (R_MOON + 50e3) ** 3)
    log('   A stiff hoop off-center is pulled further off by gravity alone and grows by e in sqrt(2) / n: %.1f min at the Moon (doubling in %.1f min), %.1f min at the Earth (doubling in %.1f).' % (
        math.sqrt(2) / n_m / 60, math.sqrt(2) / n_m / 60 * math.log(2), math.sqrt(2) / E['n'] / 60, math.sqrt(2) / E['n'] / 60 * math.log(2)))
    log('   So a lunar ring\'s shift off-center doubles in about %.0f minutes (the Earth ring\'s in 11), and its short shapes grow several times more slowly than the Earth ring\'s.' % (out2[0]['efolds'][0] * math.log(2)))
    log('')
    log('3. With the Earth ring\'s hold as it stands (LIN): round 33\'s law for the gap (the casing follows two thirds of the smoothed cable, smoothing 200 km), its vertical lines on')
    log('   the shapes of up to 20 waves and its LIM hold along the ring, with the speed at which a shape rides the ring set to the lunar ring\'s.  The gains are forces for each meter')
    log('   of movement, so a ring of another mass needs them in proportion; both are shown.  Nothing else was tuned for the Moon.')
    log('   %-24s %-40s %16s %10s %14s' % ('ring', 'hold', 'fastest growth', 'at shape', 'grows by e in'))
    out3 = []
    for alt, mat, mk in ((50e3, 'steel', 1000.0), (50e3, 'steel', 12000.0), (50e3, 'titanium', 1000.0), (100e3, 'CNT', 1000.0), (100e3, 'CNT', 12000.0)):
        d = body_ring(alt, mat, mk)
        a = d['a_pair']
        for name, lf, sc in (('as on the Earth ring', 2e5, 1.0), ('gains in proportion to the ring\'s mass', 2e5, d['m_ring'] / E['m_ring']), ('the same, smoothing 50 km', 5e4, d['m_ring'] / E['m_ring'])):
            rm = ring_modes(d, bearing=dict(kind='follow', k=3e4 * sc, gam=1.5, tau=3.0, lf=lf, n_low=13, gam_low=1.0), lines=dict(k=1.0 * sc, modes=20, c_ride=100.0 * sc, u_ride=a), lim=dict(k=0.1 * sc, c=69.0 * sc))
            g = [rm.growth(n)[0] for n in range(1, 301)]
            j = int(np.argmax(g))
            out3.append(dict(alt=alt, mat=mat, mk=mk, hold=name, rate=g[j], shape=j + 1))
            tt = 1 / g[j] if g[j] > 0 else 0
            log('   %-24s %-40s %13.2e /s %10d %14s' % ('%s, %.0f km, %.0f kg/m' % (mat, alt / 1e3, mk), name, g[j], j + 1, ('%.0f days' % (tt / 86400) if tt > 2 * 86400 else '%.1f hours' % (tt / 3600)) if g[j] > 0 else 'nothing grows'))
    rm = RingModes(bearing=dict(kind='follow', k=3e4, gam=1.5, tau=3.0, lf=2e5, n_low=13, gam_low=1.0), lines=dict(k=1.0, modes=20, c_ride=100.0, u_ride=7928.0), lim=dict(k=0.1, c=69.0))
    g = [rm.growth(n)[0] for n in range(1, 301)]
    j = int(np.argmax(g))
    log('   %-24s %-40s %13.2e /s %10d %14s' % ('the Earth ring', 'as it is', g[j], j + 1, ('%.0f days' % (1 / g[j] / 86400)) if g[j] > 0 else 'nothing grows'))
    log('   Shapes 1 to 300 only.  This is the linear model, not a run in time, and the law was made for the Earth ring.')
    log('')
    log('4. The lines that hold the long shapes.  A vertical line from a ring 50 km up hangs in 1.5 to 1.6 m/s2.  A line of even section carries only its own weight when it is')
    log('   stress / (density x g) long:')
    for name, sig, rho in (('steel at 0.6 GPa', 0.6e9, 7850.0), ('titanium at 0.6 GPa', 0.6e9, 4430.0), ('carbon fibre at 0.63 GPa (Chapter 12\'s laminate)', 0.633e9, 1582.0), ('CNT at 12.5 GPa', 12.5e9, 1700.0)):
        log('   %-48s %8.0f km on the Moon (%6.0f km at the Earth\'s surface gravity)' % (name, sig / (rho * 1.58) / 1e3, sig / (rho * 9.807) / 1e3))
    log('   So the 50 to 100 km lines of a lunar ring can be made of steel, with some taper, and of any fibre with none.')
    json.dump(dict(rows=rows, stiff=out2, held=out3), open(os.path.join(LOGS, 'partC.json'), 'w'), indent=1)
    log.close()


# ----------------------------------------------------------------------------------------------------------------------
# PART D: any great circle
# ----------------------------------------------------------------------------------------------------------------------
def part_d():
    log = Log('partD_any_great_circle.txt')
    E = earth_ring()
    log('Part D.  A ring in a plane inclined to the lunar equator (FORMULA W6: the book\'s Equations 2.7 and 2.8 with the Moon\'s rate, %.4e rad/s).' % W_MOON)
    log('The casing is held over the same ground, so the ring\'s plane has to turn with the Moon once in 27.3 days.  The cable is a gyroscope and has to be pushed sideways to turn:')
    log('the peak sideways acceleration is 2 x (the Moon\'s rate) x (the ring\'s momentum velocity) x sin(inclination), at the points furthest from the equator (Equation 2.7).')
    log('')
    log('1. The cable.  Sideways force on each meter of ring at those points, and against the casing\'s weight on its bearing.')
    log('   %-22s %10s %s' % ('ring', 'kg/m', ''.join('%22s' % ('tilted %g deg' % i) for i in (5, 30, 60, 90))))
    rows = []
    for alt, mat, mk in ((50e3, 'steel', 1000.0), (50e3, 'steel', 12000.0), (50e3, 'titanium', 1000.0), (100e3, 'CNT', 1000.0), (100e3, 'CNT', 12000.0)):
        d = body_ring(alt, mat, mk)
        w = mk * d['g_net']
        cells = []
        for i in (5, 30, 60, 90):
            a = 2 * W_MOON * d['v_mom'] * math.sin(math.radians(i))
            f = a * d['m_ring']
            cells.append('%10.1f N/m (%5.1f%%)' % (f, f / w * 100))
            rows.append(dict(alt=alt, mat=mat, mk=mk, incl=i, a=a, f=f, share=f / w))
        log('   %-22s %10.0f %s' % ('%s, %.0f km, %.0f' % (mat, alt / 1e3, mk), d['m_ring'], ''.join('%22s' % c for c in cells)))
    aE = 2 * ring.OMEGA_SIDEREAL * (E['v_orb'] - E['shortfall']) * 0.5
    log('   %-22s %10.0f %22s   (Table 2.1: 62.5 kN/m, 66 %%)' % ('the Earth ring, 30 deg', E['m_ring'], '%10.0f N/m (%5.1f%%)' % (aE * E['m_ring'], aE * E['m_ring'] / (12000 * ring.G_NET) * 100)))
    log('   The acceleration is small on any lunar ring, %.4f m/s2 at the most against the Earth ring\'s %.3f at 30 degrees.  The force is that times the whole ring\'s mass,' % (2 * W_MOON * body_ring(50e3, 'steel', 1000.0)['v_mom'], aE))
    log('   and a steel ring has 34 kg of cable for each kg of casing.  So on a steel ring over the poles the sideways force is a fifth of the casing\'s weight, all the time.')
    log('   On a CNT ring it is about 1 %.  On the equator it is zero for any ring.')
    log('')
    log('2. A sled (Equation 2.8): sideways force 2 m x (the Moon\'s rate) x v x sin(inclination), at the points furthest from the equator.')
    log('   %-12s %14s %14s %16s %22s %22s' % ('speed', 'sideways', 'of the outward', 'on the Earth', 'on 10,250 t, MN', 'on 2,562 t, MN'))
    log('   %-12s %14s %14s %16s %22s %22s' % ('', 'm/s2 at 90 deg', 'acceleration', 'ring at 30 deg', '(at 30 / 90 degrees)', '(at 30 / 90 degrees)'))
    r50 = R_MOON + 50e3; g50 = GM_MOON / r50 ** 2
    for v in (7.4e3, 14.6e3, 30e3):
        a = 2 * W_MOON * v
        out = (v + W_MOON * r50) ** 2 / r50 - g50
        log('   %-12s %14.4f %13.3f%% %16.3f %10.2f / %-9.2f %10.2f / %-9.2f' % ('%.1f km/s' % (v / 1e3), a, a / out * 100, 2 * ring.OMEGA_SIDEREAL * v * 0.5, 10.25e6 * a * 0.5 / 1e6, 10.25e6 * a / 1e6, 2.5625e6 * a * 0.5 / 1e6, 2.5625e6 * a / 1e6))
    log('   The book session\'s figures are right: 0.16 m/s2 (0.016 g) at 30 km/s and 1.6 MN on 10,250 t, against %.0f MN outward.' % (10.25e6 * ((30e3 + W_MOON * r50) ** 2 / r50 - g50) / 1e6))
    log('   So the Moon\'s rotation does not put the 30 km/s ring on the equator.  What does is in Part G: only the equator\'s plane keeps its direction in space.')
    log('')
    log('3. How two rings cross, and what limits their number.  Two great circles cross at two opposite points, so two rings have to pass one above the other there.')
    log('   - Each ring has its own height.  The casings are some tens of meters across; the rings also move (Part A2: hundreds of meters before they are held, less after).')
    log('     A kilometer or two between rings is ample.  Between 20 and 100 km there is room for tens of rings.')
    log('   - A ring\'s vertical lines hang straight down, so at a crossing the lines of the upper ring pass the lower ring.  The upper ring has no station of lines there.')
    log('   - Each great circle has its own terrain (Part A2 and Part B): the highest ground on any circle is 10.8 km, and on the lowest circle found 2.7 km.')
    log('   - A released cable of one ring crosses the height of every ring above it (Part H: a steel cable climbs from 50 to about 260 km and returns).')
    log('     A broken ring is therefore a threat to every ring above it and to none below it, until its pieces are brought down.')
    log('   - Steel rings in tilted planes pay the sideways force of item 1.  CNT rings do not.')
    log('   None of these is a limit on the number in the way the Earth\'s rotation limits the Earth to one plane.')
    json.dump(rows, open(os.path.join(LOGS, 'partD.json'), 'w'), indent=1)
    log.close()


# ----------------------------------------------------------------------------------------------------------------------
# PART G: what a lunar ring launches
# ----------------------------------------------------------------------------------------------------------------------
def release_speed(a_g, alt=50e3):
    """The speed over the casing at which the felt outward acceleration is a_g x 9.807 (FORMULA W1)."""
    r = R_MOON + alt
    return math.sqrt((a_g * G0 + GM_MOON / r ** 2) * r) - W_MOON * r


def patched(v_cas, alt=50e3, with_moon=True):
    """Two-body figures (FORMULA W8): leave the Moon from the ring, then the Earth from the Moon's distance, the launch
    along the Moon's motion (with_moon) or against it."""
    r = R_MOON + alt
    v = v_cas + W_MOON * r
    v_inf_m = math.sqrt(max(v * v - 2 * GM_MOON / r, 0.0))
    v_e = V_MOON + v_inf_m if with_moon else abs(V_MOON - v_inf_m)
    v_inf_e = math.sqrt(max(v_e * v_e - 2 * GM_EARTH / A_MOON, 0.0))
    return v_inf_m, v_e, v_inf_e


def three_body(v_cas, phi, alt=50e3, t_max=40 * 86400.0):
    """SIM: a craft released from the ring at the angle phi (from the line Earth to Moon, in the sense of the Moon's motion),
    in the plane of the Moon's orbit, the Earth and the Moon on circles about their common center.  Integrated until it is
    3 million km away; returns its speed there with the pull of the Earth and the Moon taken off (the hyperbolic excess)."""
    from scipy.integrate import solve_ivp
    mu = GM_EARTH + GM_MOON
    n = math.sqrt(mu / A_MOON ** 3)
    rE, rM = A_MOON * GM_MOON / mu, A_MOON * GM_EARTH / mu
    r = R_MOON + alt

    def bodies(t):
        c, s_ = math.cos(n * t), math.sin(n * t)
        return (-rE * c, -rE * s_), (rM * c, rM * s_)

    def f(t, y):
        (xe, ye), (xm, ym) = bodies(t)
        dxe, dye, dxm, dym = y[0] - xe, y[1] - ye, y[0] - xm, y[1] - ym
        de, dm = math.hypot(dxe, dye), math.hypot(dxm, dym)
        return [y[2], y[3], -GM_EARTH * dxe / de ** 3 - GM_MOON * dxm / dm ** 3, -GM_EARTH * dye / de ** 3 - GM_MOON * dym / dm ** 3]
    v = v_cas + W_MOON * r
    y0 = [rM + r * math.cos(phi), r * math.sin(phi), -v * math.sin(phi), rM * n + v * math.cos(phi)]     # the launch goes the way the Moon turns and orbits
    far = lambda t, y: math.hypot(y[0], y[1]) - 3e9
    far.terminal = True
    hit = lambda t, y: math.hypot(y[0] - bodies(t)[0][0], y[1] - bodies(t)[0][1]) - 6.478e6
    hit.terminal = True
    sol = solve_ivp(f, (0, t_max), y0, rtol=1e-10, atol=1e-3, events=(far, hit), max_step=3600.0)
    y = sol.y[:, -1]
    d = math.hypot(y[0], y[1]); v2 = y[2] ** 2 + y[3] ** 2
    e = 0.5 * v2 - mu / d
    return dict(v_inf=math.sqrt(2 * e) if e > 0 else 0.0, t=sol.t[-1], far=len(sol.t_events[0]) > 0, hit_earth=len(sol.t_events[1]) > 0,
                heading=math.degrees(math.atan2(y[3], y[2])) % 360)


def part_g():
    log = Log('partG_what_it_launches.txt')
    log('Part G.  What a lunar ring launches: the hyperbolic excess on leaving the Earth and the Moon together.')
    log('The Moon: %.0f km from the Earth, %.1f m/s around it (a circle at the mean distance; the mean speed is 1,022 m/s).  The Earth: %.2f km/s around the Sun.' % (A_MOON / 1e3, V_MOON, V_EARTH / 1e3))
    log('Lunar escape velocity at the 50 km ring %.1f m/s; the Earth\'s escape velocity at the Moon\'s distance %.1f m/s.' % (math.sqrt(2 * GM_MOON / (R_MOON + 50e3)), math.sqrt(2 * GM_EARTH / A_MOON)))
    log('')
    log('1. Two-body figures (FORMULA W8) and the run with the Earth and the Moon both pulling (SIM, in the plane of the Moon\'s orbit; the release point around the ring is')
    log('   chosen for the largest excess, and the smallest is given beside it).')
    log('   %-10s %10s %10s %12s %12s %14s %14s %12s' % ('felt at', 'over the', 'leaving', 'two-body,', 'two-body,', 'SIM, best', 'SIM, worst', 'around the'))
    log('   %-10s %10s %10s %12s %12s %14s %14s %12s' % ('release', 'casing', 'the Moon', 'with the', 'against the', 'release', 'release', 'Sun, all'))
    log('   %-10s %10s %10s %12s %12s %14s %14s %12s' % ('', 'km/s', 'km/s', 'Moon, km/s', 'Moon, km/s', 'point, km/s', 'point, km/s', 'three in line'))
    rows = []
    for name, v in (('3 g', release_speed(3.0)), ('12 g', release_speed(12.0)), ('51 g', 30e3), ('book 3 g', 7.4e3), ('book 12 g', 14.6e3)):
        vm, ve, vi = patched(v)
        vi_against = patched(v, with_moon=False)[2]
        sims = [three_body(v, math.radians(p)) for p in range(0, 360, 15)]
        best = max(s_['v_inf'] for s_ in sims); worst = min(s_['v_inf'] for s_ in sims)
        phi_best = [p for p, s_ in zip(range(0, 360, 15), sims) if s_['v_inf'] == best][0]
        rows.append(dict(name=name, v=v, v_inf_moon=vm, patched=vi, patched_against=vi_against, sim_best=best, sim_worst=worst, phi_best=phi_best))
        log('   %-10s %10.2f %10.2f %12.2f %12.2f %14.2f %14.2f %12.2f' % (name, v / 1e3, vm / 1e3, vi / 1e3, vi_against / 1e3, best / 1e3, worst / 1e3, (best + V_EARTH) / 1e3))
    log('   The book session\'s figures (about 8, 15 and 31 km/s) are right, and the Earth ring\'s 28.6 + 29.8 = 58.4 km/s around the Sun against %.1f here.' % ((rows[2]['sim_best'] + V_EARTH) / 1e3))
    log('   The best release point is on the side of the Moon away from the Earth, where the sled moves the way the Moon does (%s degrees from that point).' % ', '.join('%s: %d' % (r_['name'], r_['phi_best']) for r_ in rows[:3]))
    log('   The worst is on the side facing the Earth, where the sled moves against the Moon\'s motion: about 2 km/s less.  The two-body figures are within 0.02 km/s of the runs.')
    log('')
    log('2. Against Table 10.1 of the book (the Earth ring; its own figures):')
    log('   %-34s %12s %14s' % ('', 'felt', 'excess, km/s'))
    for name, g_, e_ in (('Earth ring, crewed limit', '3.0 g', 12.3), ('Earth ring, cargo at 30 km/s', '12.6 g', 28.6)):
        log('   %-34s %12s %14.1f' % (name, g_, e_))
    for r_ in rows[:3]:
        log('   %-34s %12s %14.1f' % ('lunar ring, ' + r_['name'], r_['name'], r_['sim_best'] / 1e3))
    log('   At the same felt acceleration the lunar ring gives about two thirds of the Earth ring\'s excess at 3 g and about half at 12 g.  A fast transit to Mars needs 5.6 km/s.')
    log('')
    log('3. The plane.  The lunar equator is %.2f degrees from the ecliptic and %.2f degrees from the plane of the Moon\'s orbit.  A release in the equator\'s plane is at most' % (INCL_ECLIPTIC, INCL_ORBIT))
    log('   %.2f degrees from the Moon\'s motion and %.2f from the Earth\'s, so it loses 1 - cos of that: %.2f %% and %.3f %% of the velocities that are added.' % (
        INCL_ORBIT, INCL_ECLIPTIC, (1 - math.cos(math.radians(INCL_ORBIT))) * 100, (1 - math.cos(math.radians(INCL_ECLIPTIC))) * 100))
    log('   Only an equatorial ring keeps its plane fixed in space.  A ring tilted by i to the equator has its plane carried round the Moon\'s axis once a month, so its launches')
    log('   point up to i degrees out of the ecliptic, in a direction that turns with the month.  For a polar ring a launch lies in the ecliptic only twice a month.')
    log('   The three velocities are in line once a month, when the Moon is moving with the Earth (at full Moon), for a release on the side of the ring where the sled moves that way too.')
    json.dump(rows, open(os.path.join(LOGS, 'partG.json'), 'w'), indent=1)
    log.close()


PARTS.update(C=part_c, D=part_d, G=part_g)


# ----------------------------------------------------------------------------------------------------------------------
# PART E: the mass driver on a lunar ring
# ----------------------------------------------------------------------------------------------------------------------
def lsm_moon(v_cas, mass_t, sled_m=10000.0, alt=50e3, p_max=None, quick=False):
    """One run of lsm_simulation.py as it stands, with the ring's radius, gravity, casing speed and length set to the lunar
    ring's and its limit on the outward load taken off.  Nothing of the profile is assumed here."""
    import csv
    tag = 'moon%d_v%d_m%d_L%d%s%s' % (round(alt / 1e3), round(v_cas), round(mass_t), round(sled_m), ('_P%g' % (p_max / 1e9)) if p_max else '', '_q' if quick else '')
    out = os.path.join(LOGS, 'md', tag)
    os.makedirs(out, exist_ok=True)
    txtp = os.path.join(out, 'launch.txt'); csvp = os.path.join(out, 'graphs_lsm', 'lsm_data.csv')
    r = R_MOON + alt
    if not (os.path.exists(txtp) and os.path.exists(csvp)):
        args = ['lsm_simulation.py', '--v_launch=%.1f' % v_cas, '--mass=%g' % mass_t, '--sled-length=%g' % sled_m, '--g-limit=1000', '--save-csv'] + (['--quick'] if quick else [])
        code = ('import lsm_config as c; c.R_ORBIT=%r; c.G_250=%r; c.V_CASING_SPACE=%r; c.L_RING=%r; c.P_HVDC_MAX=%r; import runpy, sys; sys.argv=%r; '
                'runpy.run_path(%r, run_name="__main__")') % (r, GM_MOON / r ** 2, W_MOON * r, 2 * math.pi * r, p_max, args, os.path.join(ROOT, 'lsm_simulation.py'))
        env = dict(os.environ, ORBITAL_RING_OUT=out, MPLBACKEND='Agg', PYTHONUTF8='1')
        txt = subprocess.run([sys.executable, '-c', code], env=env, capture_output=True, text=True, cwd=ROOT)
        with open(txtp, 'w', encoding='utf-8') as f:
            f.write(txt.stdout + txt.stderr)
    with open(csvp, encoding='utf-8') as f:
        rd = csv.reader(f); head = next(rd)
        rows = np.array([[float(x) for x in q] for q in rd if q])
    col = {h.split(' (')[0]: rows[:, k] for k, h in enumerate(head)}
    m_sled = 525.0 * sled_m
    return dict(tag=tag, log=os.path.relpath(txtp, ROOT).replace('\\', '/'), t=float(col['t'][-1]), v=float(col['v'][-1]), x=float(col['x'][-1]), laps=float(col['x'][-1]) / (2 * math.pi * r),
                F=float(col['F'].max()), P=float(col['P_mech'].max()), a_net=float(col['a_radial_net'][-1]), a_peak=float(col['a'].max()), mass=mass_t * 1e3 + m_sled, m_sled=m_sled,
                reached=abs(float(col['v'][-1]) - v_cas) < 5.0)


# the tests: name, craft (t), sled (m)
TESTS = (('the design launch\'s mass (5,000 t on the 10 km sled)', 5000.0, 10000.0),
         ('a quarter of it (1,250 t on a 2.5 km sled)', 1250.0, 2500.0),
         ('round 37\'s 1,190 t on the 10 km sled', 1190.0, 10000.0),
         ('500 t on a 2 km sled', 500.0, 2000.0),
         ('50 t on a 200 m sled', 50.0, 200.0))
L_CRAFT = 100.0


def stiff_at(d, V):
    """Round 35's D: what resists a turn of the path under a sled that moves at V over the casing while the cable passes the
    other way (FORMULA W7; Table 3.2's turn at the sled)."""
    return d['m_cable'] * (V + d['v_rel']) ** 2 + d['m_casing'] * V * V - d['T']


def part_e():
    log = Log('partE_mass_driver.txt')
    E = earth_ring()
    Ed = dict(m_cable=E['m_cable'], m_casing=E['m_casing'], v_rel=E['v_rel'], T=E['T'])
    log('Part E.  The mass driver on a lunar ring.')
    log('')
    log('1. The launches (SIM: lsm_simulation.py as it stands, with the radius, gravity, casing speed and length of the ring 50 km above the Moon; the motor is the Earth ring\'s:')
    log('   8.33 kN on each meter of sled up to 5 km/s, then 41.6 MW on each meter, the acceleration held to 1 g).')
    log('   %-52s %7s %8s %7s %8s %8s %8s %9s %10s %11s %10s' % ('test', 'speed', 'time', 'laps', 'thrust', 'power', 'felt', 'outward', 'under the', 'under the', 'energy'))
    log('   %-52s %7s %8s %7s %8s %8s %8s %9s %10s %11s %10s' % ('', 'km/s', 'min', '', 'MN', 'GW', 'g', 'pull MN', 'craft kN/m', 'bare sled', 'TJ'))
    runs = []
    for name, mt, Ls in TESTS:
        for v in (14.6e3, 30e3):
            q = lsm_moon(v, mt, Ls)
            pull = q['mass'] * q['a_net']
            runs.append(dict(name=name, v=v, craft=mt * 1e3, sled=Ls, t=q['t'], laps=q['laps'], F=q['F'], P=q['P'], a_net=q['a_net'], pull=pull, log=q['log'],
                             q_craft=(mt * 1e3 / L_CRAFT + 525.0) * q['a_net'], q_bare=525.0 * q['a_net'], KE=0.5 * q['mass'] * v * v))
            log('   %-52s %7.1f %8.1f %7.2f %8.2f %8.1f %8.2f %9.0f %10.0f %11.1f %10.0f' % (name, v / 1e3, q['t'] / 60, q['laps'], q['F'] / 1e6, q['P'] / 1e9, q['a_net'] / G0, pull / 1e6,
                                                                                    runs[-1]['q_craft'] / 1e3, runs[-1]['q_bare'] / 1e3, runs[-1]['KE'] / 1e12))
    log('   The Earth ring\'s design launch: 30 km/s, 189.7 min, 4.99 laps, 83.29 MN, 416.5 GW, 12.60 g, 1,267 MN, 6,245 kN/m under the craft, 64.9 kN/m under the bare sled, 4,612 TJ.')
    a30 = runs[1]['a_net']
    log('   The book session\'s arithmetic is right: %.1f m/s2 (%.1f g) at 30 km/s; 10,250 t pull with %.0f MN; a quarter of that mass gives %.0f MN, the Earth ring\'s 1,267.' % (a30, a30 / G0, runs[1]['pull'] / 1e6, runs[3]['pull'] / 1e6))
    log('   The quarter test is the Earth ring\'s design launch on the Moon in every load at once: the same pull on the ring, the same load on a meter of rail under the craft,')
    log('   and the same impulse from the bare sled on each meter of casing (a quarter of the length at four times the load).  Round 37\'s 1,190 t on the full 10 km sled matches')
    log('   the rail under the craft only; its bare sled pulls four times as hard for as long as on the Earth.')
    log('')
    log('2. What a ring has to be to carry a test (FORMULA W7).  Four things, each set beside the Earth ring\'s own figure for its design launch.')
    log('   a. The turn of the path at the sled: pull / D, with D = m_cable (V + v)^2 + m_casing V^2 - T (round 35; Table 3.2 has 7.6 microradians).')
    log('   b. The speed the spacecraft\'s pull leaves the casing with: (craft mass) x a / (V x casing mass).  It does not depend on the craft\'s length.  Chapter 7 has 1.7 m/s.')
    log('   c. The same for the bare sled over its whole length, before the compensation tracks answer: 525 x a x (sled length) / (V x casing mass); 1.8 m/s on the Earth ring.')
    log('   d. The rise of the cable\'s tension if no launch line holds the ring: pull / 2 pi, against the tension (0.03 % on the Earth ring).')
    log('   Figures many times the Earth ring\'s mean a test that the ring cannot take as the Earth ring takes its design launch.')
    rings = [body_ring(50e3, 'steel', 1000.0), body_ring(50e3, 'steel', 3000.0), body_ring(50e3, 'steel', 12000.0), body_ring(50e3, 'titanium', 12000.0), body_ring(100e3, 'CNT', 1000.0), body_ring(100e3, 'CNT', 12000.0)]
    DE = stiff_at(Ed, 30e3)
    log('   The Earth ring: D at 30 km/s %.3e N, turn %.2f microradians for 1,267 MN.' % (DE, 1267e6 / DE * 1e6))
    table = []
    for d in rings:
        log('')
        log('   Ring: %s cable, %.0f km, casing %.0f kg/m, cable %.0f kg/m, %.1f m/s past the casing, tension %.2f GN, %.0f Mt.' % (d['mat'], d['alt'] / 1e3, d['m_casing'], d['m_cable'], d['v_rel'], d['T'] / 1e9, d['M_ring'] / 1e9))
        log('   %-52s %7s %10s %10s %11s %11s %12s' % ('test', 'km/s', 'turn', 'casing', 'casing m/s', 'tension', 'cable\'s share'))
        log('   %-52s %7s %10s %10s %11s %11s %12s' % ('', '', 'microrad', 'm/s, craft', 'bare sled', 'rise %', 'of the pull'))
        for q in runs:
            D = stiff_at(d, q['v'])
            turn = q['pull'] / D
            kick_c = q['craft'] * q['a_net'] / (q['v'] * d['m_casing'])
            kick_s = 525.0 * q['a_net'] * q['sled'] / (q['v'] * d['m_casing'])
            dT = q['pull'] / (2 * math.pi) / d['T']
            share = 1.0 - d['m_casing'] * q['v'] ** 2 / D
            table.append(dict(ring='%s %.0f %.0f' % (d['mat'], d['alt'] / 1e3, d['m_casing']), test=q['name'], v=q['v'], turn=turn, kick_craft=kick_c, kick_sled=kick_s, dT=dT, share=share))
            log('   %-52s %7.1f %10.2f %10.2f %11.2f %11.2f %12.3f' % (q['name'], q['v'] / 1e3, turn * 1e6, kick_c, kick_s, dT * 100, share))
    log('   "The cable\'s share of the pull" is the part of the sled\'s pull that the compensation tracks pass to the cable; the casing\'s own inertia takes the rest (round 35, T1).')
    log('   On the Earth ring it is %.3f at 30 km/s.  Part E2 runs the pass for the 12,000 kg/m casings.' % (1.0 - 12000.0 * 9e8 / DE))
    log('')
    log('3. What decides it.')
    r50 = R_MOON + 50e3
    log('   - The casing\'s mass.  The spacecraft\'s pull leaves the casing with (craft mass) x a / (V x casing mass).  For the Earth ring\'s 1.73 m/s at 30 km/s on the Moon (a = %.0f m/s2)' % a30)
    log('     the craft may weigh %.0f t for each 1,000 kg/m of casing, and at 14.6 km/s %.0f t.  A casing of 1,000 kg/m takes craft of about 100 to 200 t; a casing of 12,000 kg/m' % (
        1.73 * 30e3 * 1000 / a30 / 1e3, 1.73 * 14.6e3 * 1000 / runs[0]['a_net'] / 1e3))
    log('     takes the quarter test.  The full 5,000 t at 30 km/s would want a casing of %.0f kg/m.' % (5e6 * a30 / (30e3 * 1.73)))
    log('   - The cable\'s mass and speed set the turn, and at 30 km/s nearly all of D is the ring\'s mass times the square of the sled\'s own speed.  A heavy ring turns less.')
    log('     Steel and titanium rings are heavy, so they turn less than a CNT ring with the same casing: %.1f and %.1f microradians against %.1f for the quarter test at 30 km/s.' % (
        runs[3]['pull'] / stiff_at(rings[2], 30e3) * 1e6, runs[3]['pull'] / stiff_at(rings[3], 30e3) * 1e6, runs[3]['pull'] / stiff_at(rings[5], 30e3) * 1e6))
    log('   - Equation 3.12\'s stiffness for a load that stands still, m_cable v^2 - T, is by the force balance exactly the weight of a meter of ring times the radius plus a small term')
    log('     (W7).  It does not depend on the cable\'s material or speed at all.  A fast CNT cable buys no stiffness for each kilogram; it buys a lighter ring.')
    log('   - A cable at 12.5 GPa that carries nothing cannot run faster than sqrt(stress / density + g r) = %.0f m/s on the Moon (the book session\'s 3.2 km/s); one that' % math.sqrt(12.5e9 / 1700 + GM_MOON / r50))
    log('     carries a casing runs a little faster, %.0f m/s for the CNT rings here.  Steel at 0.6 GPa: %.0f m/s bare, %.0f m/s with its casing.' % (rings[5]['v_cable'], math.sqrt(0.6e9 / 7850 + GM_MOON / r50), rings[2]['v_cable']))
    log('')
    log('4. Does the 30 km/s ring have to be of CNT?  By items 2 and 3, no load of the launch asks for CNT.  The pull adds pull / 2 pi to the cable\'s tension:')
    for d in (rings[2], rings[3], rings[5]):
        log('     %-9s cable, casing 12,000 kg/m: tension %.1f GN; the quarter test adds %.2f GN (%.2f %%), the full design mass at 30 km/s %.2f GN (%.2f %%).' % (
            d['mat'], d['T'] / 1e9, runs[3]['pull'] / 2 / math.pi / 1e9, runs[3]['pull'] / 2 / math.pi / d['T'] * 100, runs[1]['pull'] / 2 / math.pi / 1e9, runs[1]['pull'] / 2 / math.pi / d['T'] * 100))
    log('   What CNT changes is the size of the ring.  For a casing of 12,000 kg/m: steel %.0f Mt, titanium %.0f Mt, CNT %.0f Mt; the Earth ring is %.0f Mt.' % (rings[2]['M_ring'] / 1e9, rings[3]['M_ring'] / 1e9, rings[5]['M_ring'] / 1e9, E['M_ring'] / 1e9))
    log('   A steel ring that can take the quarter test at 30 km/s weighs nearly as much as the whole Earth ring.  That is the reason for CNT, and it is a reason of cost, not of strength.')
    log('   A CNT ring at 12.5 GPa cannot be 50 km up (Part A2); it is sized here at 100 km.')
    json.dump(dict(runs=runs, table=table), open(os.path.join(LOGS, 'partE.json'), 'w'), indent=1)
    log.close()


def lunar_pass(d, V, craft_kg, sled_len, dt=None):
    """Round 35's fine model of the sled's pass (tools/round35_plan.pass_case as it stands), with the ring's figures set to
    one of the rings of Part A.  d = None runs the Earth ring through the same door, as a check."""
    import functools
    sys.path.insert(0, os.path.join(ROOT, 'tools'))
    import round35_plan as r35
    names = ('M_CABLE', 'M_CASING', 'V_REL', 'T_BOOK', 'G_RING', 'V_CASING', 'R_RING', 'CRAFT_KG', 'SLED_LEN', 'Stretch')
    keep = {k: getattr(r35, k) for k in names}
    try:
        par = dict(V=V)
        if dt:
            par['dt'] = dt
        if d is not None:
            M = MATERIALS[d['mat']]
            r35.M_CABLE, r35.M_CASING, r35.V_REL, r35.T_BOOK = d['m_cable'], d['m_casing'], d['v_rel'], d['T']
            r35.G_RING, r35.V_CASING, r35.R_RING = d['g'], d['v_g'], d['r']
            r35.Stretch = functools.partial(keep['Stretch'], tension=d['T'], mc=d['m_cable'], ea=M['E'] * d['m_struct'] / M['rho'], mk=d['m_casing'])
            par['law'] = dict(mc=d['m_cable'], mk=d['m_casing'], v=d['v_rel'])
        r35.CRAFT_KG, r35.SLED_LEN = craft_kg, sled_len
        res = r35.pass_case(par)
    finally:
        for k, v in keep.items():
            setattr(r35, k, v)
    pk = res['peak']
    return dict(f_craft=res['f_craft'], corner=res['corner'], plan_gap=pk['plan_gap'], pull=pk['pull'], fb=pk['fb'], at=pk['at the spacecraft'], behind=pk['0 to 10 km behind'], sled=pk['along the sled'])


def part_e2():
    log = Log('partE2_fine_model_on_lunar_rings.txt')
    log('Part E2 (SIM).  The sled\'s pass in round 35\'s fine model with the plan (tools/round35_plan.pass_case as it stands: 20 m masses, a 130 km stretch, the spacecraft on 124 m,')
    log('the bearing law and its stiffness as for the Earth ring), with the cable, the casing, the tension, the speeds and the gravity of a lunar ring.  The model has no curvature')
    log('and no lines.  The first row runs the Earth ring through the same door and has to give round 35\'s own figures (318.5 kN/m, 15.29 mm).')
    log('   %-44s %-40s %6s %9s %9s %9s %11s %9s %11s' % ('ring', 'test', 'km/s', 'craft', 'corner', 'planned', 'track pull', 'law adds', 'gap error'))
    log('   %-44s %-40s %6s %9s %9s %9s %11s %9s %11s' % ('', '', '', 'push MN', 'microrad', 'gap mm', 'kN/m', 'kN/m', 'at craft mm'))
    out = []
    cases = [('the Earth ring', None, 'the design launch', 30e3, 5.0e6, 10e3)]
    s12 = body_ring(50e3, 'steel', 12000.0); t12 = body_ring(50e3, 'titanium', 12000.0); c12 = body_ring(100e3, 'CNT', 12000.0); s1 = body_ring(50e3, 'steel', 1000.0); c1 = body_ring(100e3, 'CNT', 1000.0)
    for name, d in (('steel, 50 km, casing 12,000 kg/m', s12), ('titanium, 50 km, casing 12,000 kg/m', t12), ('CNT, 100 km, casing 12,000 kg/m', c12)):
        cases.append((name, d, 'a quarter: 1,250 t, 2.5 km sled', 30e3, 1.25e6, 2500.0))
        cases.append((name, d, 'the design mass: 5,000 t, 10 km sled', 14.6e3, 5.0e6, 10e3))
        cases.append((name, d, 'the design mass: 5,000 t, 10 km sled', 30e3, 5.0e6, 10e3))
    for name, d in (('steel, 50 km, casing 12,000 kg/m', s12), ('CNT, 100 km, casing 12,000 kg/m', c12)):
        cases.append((name + ', step 0.4 ms', d, 'a quarter: 1,250 t, 2.5 km sled', 30e3, 1.25e6, 2500.0))
    for name, d, tname, V, ck, sl in cases:
        try:
            q = lunar_pass(d, V, ck, sl, dt=0.4e-3 if 'step 0.4' in name else None)
            out.append(dict(ring=name, test=tname, V=V, **q))
            log('   %-44s %-40s %6.1f %9.1f %9.3f %9.2f %11.1f %9.2f %11.3f' % (name, tname, V / 1e3, abs(q['f_craft']) / 1e6, q['corner'] * 1e6, q['plan_gap'] * 1e3, q['pull'] / 1e3, q['fb'] / 1e3, q['at'] * 1e3))
        except Exception as e:
            log('   %-44s %-40s %6.1f   did not run: %s' % (name, tname, V / 1e3, repr(e)[:120]))
    log('   The Earth ring\'s compensation tracks are rated at 574 kN/m for the pair, and its gap is 100 mm.')
    log('   Not shown: casings of 1,000 kg/m.  With the Earth ring\'s bearing stiffness the model does not hold them (the run diverges), and with the stiffness scaled to the casing')
    log('   the planned gap changes with the time step.  The law and the model were made for 12,000 kg/m.')
    json.dump(out, open(os.path.join(LOGS, 'partE2.json'), 'w'), indent=1)
    log.close()


# ----------------------------------------------------------------------------------------------------------------------
# PART F: the power for the tests
# ----------------------------------------------------------------------------------------------------------------------
def part_f():
    log = Log('partF_power_for_tests.txt')
    log('Part F.  What a grid allows (SIM: lsm_simulation.py at the lunar ring\'s radius with its power limit set to the grid, 1 s steps).')
    log('The motor gives 8.33 kN on each meter of sled until the grid\'s power is reached, and from there the grid sets the push.  Losses in the motor and the bearing are not counted,')
    log('so the times are the least possible.  lsm_simulation.py stops a run after 20 hours, so the longer tests are by FORMULA W7b (the motor\'s push up to the speed at which')
    log('it would draw the grid\'s power, then the grid\'s power), which the shorter ones check.')
    log('   %-10s %-40s %7s %10s %10s %10s %12s %12s' % ('grid', 'test', 'km/s', 'felt g', 'time', 'laps', 'energy TJ', 'pull MN'))
    out = []
    r50 = R_MOON + 50e3
    for P in (100e6, 500e6, 10e9, 200e9):
        for name, mt, Ls in (TESTS[4], TESTS[3], TESTS[1], TESTS[0]):
            for v in (release_speed(3.0), 14.6e3, 30e3):
                m = mt * 1e3 + 525.0 * Ls
                KE = 0.5 * m * v * v
                a = (v + W_MOON * r50) ** 2 / r50 - GM_MOON / r50 ** 2
                # FORMULA W7b: the motor's push F0 (8.33 kN/m, or 1 g on the whole mass if that is less) up to v1 = P / F0, then the grid's power
                F0 = min(8329.4 * Ls, m * G0)
                Pe = min(P, 41.647e6 * Ls)          # the motor's own limit, 41.6 MW on each meter of sled
                v1 = min(Pe / F0, v)
                t_f = m * v1 / F0 + m * (v * v - v1 * v1) / (2 * Pe)
                x_f = m * v1 * v1 / (2 * F0) + m * (v ** 3 - v1 ** 3) / (3 * Pe)
                t, laps, sim = t_f, x_f / (2 * math.pi * r50), 'FORMULA'
                if t_f < 19 * 3600:                 # lsm_simulation.py stops a run after 20 hours
                    q = lsm_moon(v, mt, Ls, p_max=P, quick=True)
                    if q['reached']:
                        t, laps, sim = q['t'], q['laps'], 'SIM (formula %.3g h)' % (t_f / 3600)
                out.append(dict(P=P, name=name, v=v, t=t, laps=laps, KE=KE, pull=m * a, how=sim))
                ts = ('%.1f min' % (t / 60)) if t < 7200 else (('%.1f h' % (t / 3600)) if t < 2 * 86400 else '%.1f days' % (t / 86400))
                log('   %-10s %-40s %7.1f %10.1f %10s %10s %12.2f %12.1f   %s' % ('%g GW' % (P / 1e9), name[:40], v / 1e3, a / G0, ts, ('%.1f' % laps) if laps == laps else '-', KE / 1e12, m * a / 1e6, sim))
        log('')
    log('   The motor itself draws 416.5 GW at the most for a 10 km sled and 8.3 GW for a 200 m sled, so a 200 GW grid holds back only the long sleds.')
    json.dump(out, open(os.path.join(LOGS, 'partF.json'), 'w'), indent=1)
    log.close()


PARTS.update(E=part_e, E2=part_e2, F=part_f)


# ----------------------------------------------------------------------------------------------------------------------
# PART H: a broken cable on the Moon
# ----------------------------------------------------------------------------------------------------------------------
TNT = 4.184e9            # J in a tonne of TNT


def two_body(r, v, GM=GM_MOON):
    """Orbit of a piece that is at radius r moving level at v: the other apsis (m), the period (s); None if it leaves."""
    e = 0.5 * v * v - GM / r
    if e >= 0:
        return None, None, math.sqrt(2 * e)
    a = -GM / (2 * e)
    return 2 * a - r, 2 * math.pi * math.sqrt(a ** 3 / GM), 0.0


def _equator_field(n_max=100):
    """The Moon's field in the plane of its equator as arrays over (n, m), from LP165P: for the runs of pieces of cable."""
    Gm = gravity_model()
    N = min(n_max, Gm['N'])
    nn, mm, aa, bb = [], [], [], []
    Pmm = 1.0
    for m in range(0, N + 1):
        if m == 1:
            Pmm = math.sqrt(3.0)
        elif m > 1:
            Pmm = math.sqrt((2 * m + 1) / (2.0 * m)) * Pmm
        P2, P1 = 0.0, Pmm
        for n in range(m, N + 1):
            if n == m:
                Pn = Pmm
            else:
                a = math.sqrt((4.0 * n * n - 1) / (n * n - m * m))
                b = math.sqrt(((n - 1.0) ** 2 - m * m) / (4.0 * (n - 1) ** 2 - 1)) if n - 1 > m else 0.0
                Pn = a * (0.0 * P1 - b * P2)                    # sin(latitude) = 0 on the equator
                P2, P1 = P1, Pn
            if n >= 2 and Pn != 0.0 and (Gm['C'][n, m] != 0.0 or Gm['S'][n, m] != 0.0):
                nn.append(n); mm.append(m); aa.append(Pn * Gm['C'][n, m]); bb.append(Pn * Gm['S'][n, m])
    return dict(n=np.array(nn, float), m=np.array(mm, int), a=np.array(aa), b=np.array(bb), R=Gm['R'], GM=Gm['GM'], N=N)


def piece_run(lon0, v, r0, sense=-1, t_max=365 * 86400.0, n_max=100):
    """SIM: a piece of cable let go at longitude lon0 (degrees) at radius r0, moving level at v (sense -1: against the
    Moon's rotation), in the plane of the equator, in the Moon's uneven gravity (LP165P to degree n_max) over the terrain
    of the equator.  Returns the time and place at which it meets the ground, or None in t_max."""
    from scipy.integrate import solve_ivp
    F = _equator_field(n_max)
    s_, P, lat, lon = circle_points(90.0, 0.0, 1440)
    hh = height(np.zeros(1440), np.arange(1440) * 0.25)
    marr = np.arange(F['N'] + 1)

    def acc(t, y):
        x, yy = y[0], y[1]
        r = math.hypot(x, yy)
        lam = math.atan2(yy, x) - W_MOON * t
        q = (F['R'] / r) ** F['n']
        c = np.cos(marr * lam)[F['m']]; sn = np.sin(marr * lam)[F['m']]
        ar = -F['GM'] / r ** 2 * (1.0 + float(np.sum((F['n'] + 1) * q * (F['a'] * c + F['b'] * sn))))
        al = F['GM'] / r ** 2 * float(np.sum(q * F['m'] * (-F['a'] * sn + F['b'] * c)))
        cx, sy = x / r, yy / r
        return [y[2], y[3], ar * cx - al * sy, ar * sy + al * cx]

    def ground(t, y):
        r = math.hypot(y[0], y[1])
        lam = math.degrees(math.atan2(y[1], y[0]) - W_MOON * t) % 360.0
        return r - (R_MOON + float(np.interp(lam, np.arange(1441) * 0.25, np.append(hh, hh[0]))))
    ground.terminal = True
    l0 = math.radians(lon0)
    y0 = [r0 * math.cos(l0), r0 * math.sin(l0), -sense * v * math.sin(l0), sense * v * math.cos(l0)]
    sol = solve_ivp(acc, (0, t_max), y0, method='DOP853', rtol=1e-9, atol=1e-2, events=ground, max_step=600.0)
    rr = np.hypot(sol.y[0], sol.y[1])
    if len(sol.t_events[0]):
        t = float(sol.t_events[0][0]); ye = sol.y_events[0][0]
        return dict(t=t, lon=math.degrees(math.atan2(ye[1], ye[0]) - W_MOON * t) % 360.0, v=math.hypot(ye[2], ye[3]), r_min=float(rr.min()), r_max=float(rr.max()))
    return dict(t=None, r_min=float(rr.min()), r_max=float(rr.max()))


def _piece(a):
    return piece_run(*a[0], **a[1])


def earth_moon_piece(v, phi, sense, r, t_max=120 * 86400.0):
    """SIM: a piece let go from a lunar ring of radius r at the angle phi, moving level at v in the sense given (+1 the way
    the Moon orbits), in the plane of the Moon's orbit with the Earth and the Moon both pulling."""
    from scipy.integrate import solve_ivp
    mu = GM_EARTH + GM_MOON
    n = math.sqrt(mu / A_MOON ** 3)
    rE, rM = A_MOON * GM_MOON / mu, A_MOON * GM_EARTH / mu

    def bodies(t):
        c, s_ = math.cos(n * t), math.sin(n * t)
        return (-rE * c, -rE * s_), (rM * c, rM * s_)

    def f(t, y):
        (xe, ye), (xm, ym) = bodies(t)
        dxe, dye, dxm, dym = y[0] - xe, y[1] - ye, y[0] - xm, y[1] - ym
        de, dm = math.hypot(dxe, dye), math.hypot(dxm, dym)
        return [y[2], y[3], -GM_EARTH * dxe / de ** 3 - GM_MOON * dxm / dm ** 3, -GM_EARTH * dye / de ** 3 - GM_MOON * dym / dm ** 3]
    y0 = [rM + r * math.cos(phi), r * math.sin(phi), -sense * v * math.sin(phi), rM * n + sense * v * math.cos(phi)]
    far = lambda t, y: math.hypot(y[0], y[1]) - 3e9
    far.terminal = True
    earth = lambda t, y: math.hypot(y[0] - bodies(t)[0][0], y[1] - bodies(t)[0][1]) - (6.378e6 + 120e3)
    earth.terminal = True
    moon = lambda t, y: math.hypot(y[0] - bodies(t)[1][0], y[1] - bodies(t)[1][1]) - R_MOON
    moon.terminal = True; moon.direction = -1
    sol = solve_ivp(f, (0, t_max), y0, rtol=1e-10, atol=1e-3, events=(far, earth, moon), max_step=1800.0)
    y = sol.y[:, -1]; t = sol.t[-1]
    (xe, ye), _ = bodies(t)
    de = math.hypot(y[0] - xe, y[1] - ye)
    if len(sol.t_events[1]):
        vE = math.hypot(y[2] + rE * n * math.sin(n * t), y[3] - rE * n * math.cos(n * t))
        return dict(fate='Earth', t=t, v=vE)
    if len(sol.t_events[2]):
        return dict(fate='Moon', t=t)
    if len(sol.t_events[0]):
        e = 0.5 * (y[2] ** 2 + y[3] ** 2) - mu / math.hypot(y[0], y[1])
        return dict(fate='away', t=t, v_inf=math.sqrt(max(2 * e, 0.0)))
    return dict(fate='in orbit', t=t, d=de)


def part_h():
    log = Log('partH_broken_cable.txt')
    E = earth_ring()
    log('Part H.  A broken cable on a lunar ring.')
    log('')
    log('1. The energy (FORMULA W9), beside the Earth ring\'s Chapter 4.  "Collision" is what is set free if the bearing fails and the cable meets the casing at its full speed past it:')
    log('   half the reduced mass times that speed squared (Equation 4.2).')
    log('   %-26s %10s %10s %12s %12s %12s %12s %12s' % ('ring', 'cable', 'past the', 'cable\'s', 'cable\'s', 'collision', 'collision', 'for each kg'))
    log('   %-26s %10s %10s %12s %12s %12s %12s %12s' % ('', 'kg/m', 'casing m/s', 'energy GJ/m', 'energy, J', 'GJ/m', 'in all, J', 'of casing MJ'))
    rings = [('steel, 50 km, 1,000 kg/m', body_ring(50e3, 'steel', 1000.0)), ('steel, 50 km, 12,000 kg/m', body_ring(50e3, 'steel', 12000.0)), ('titanium, 50 km, 1,000 kg/m', body_ring(50e3, 'titanium', 1000.0)),
             ('CNT, 100 km, 1,000 kg/m', body_ring(100e3, 'CNT', 1000.0)), ('CNT, 100 km, 12,000 kg/m', body_ring(100e3, 'CNT', 12000.0))]
    rowsH = []
    for name, d in rings:
        ke = 0.5 * d['m_cable'] * d['v_cable'] ** 2
        mu_ = d['m_cable'] * d['m_casing'] / (d['m_cable'] + d['m_casing'])
        col = 0.5 * mu_ * d['v_rel'] ** 2
        rowsH.append(dict(name=name, ke=ke, KE=ke * d['L'], col=col, COL=col * d['L']))
        log('   %-26s %10.0f %10.1f %12.2f %12.2e %12.2f %12.2e %12.2f' % (name, d['m_cable'], d['v_rel'], ke / 1e9, ke * d['L'], col / 1e9, col * d['L'], col / d['m_casing'] / 1e6))
    keE = 0.5 * E['m_cable'] * E['v_cable'] ** 2; muE = E['m_cable'] * E['m_casing'] / E['m_ring']; colE = 0.5 * muE * E['v_rel'] ** 2
    log('   %-26s %10.0f %10.1f %12.2f %12.2e %12.2f %12.2e %12.2f' % ('the Earth ring', E['m_cable'], E['v_rel'], keE / 1e9, keE * E['L'], colE / 1e9, colE * E['L'], colE / E['m_casing'] / 1e6))
    log('   The Earth ring\'s collision is 421 GJ/m and 1.87e19 J in Chapter 4.  A lunar ring with the same casing sets free a twenty-fifth to a thirteenth of that on each meter,')
    log('   and its circumference is a quarter.  The energy for each kilogram of casing is 1.4 to 2.8 MJ, where TNT has 4.2 MJ/kg and the Earth ring 35 MJ/kg.')
    log('')
    log('2. The casing.  With the cable gone nothing holds it, and the Moon has no air to slow it.')
    for alt in (50e3, 100e3):
        r = R_MOON + alt
        v = math.sqrt(2 * GM_MOON * (1 / R_MOON - 1 / r))
        from scipy.integrate import quad
        t = quad(lambda x: 1.0 / math.sqrt(2 * GM_MOON * (1 / x - 1 / r)), R_MOON, r * (1 - 1e-12))[0]
        e = GM_MOON * (1 / R_MOON - 1 / r)
        log('   From %.0f km: it reaches the ground in %.0f s (%.1f min) at %.0f m/s, level ground assumed; %.0f kJ for each kg, so %.0f kg of TNT on each meter under a casing of 1,000 kg/m' % (alt / 1e3, t, t / 60, v, e / 1e3, 1000 * e / TNT * 1e3))
        log('      and %.0f kg of TNT on each meter under one of 12,000 kg/m (%.2f Mt of TNT around the ring).  The Earth ring: 3,600 m/s, 18 t of TNT a meter (Table 4.2).' % (12000 * e / TNT * 1e3, 12000 * e * 2 * math.pi * r / TNT / 1e6))
    log('')
    log('3. Where the cable goes (FORMULA, two-body).  A piece keeps its speed and its height at the moment it is let go.  The halves of a broken cable also recoil along the cable')
    log('   at stress / (density x the speed of sound in it): %.0f m/s for steel at 0.6 GPa, %.0f for titanium, %.0f for CNT at 12.5 GPa (Equation 4.3).' % (
        0.6e9 / (7850 * math.sqrt(200e9 / 7850)), 0.6e9 / (4430 * math.sqrt(114e9 / 4430)), 12.5e9 / (1700 * math.sqrt(500e9 / 1700))))
    log('   %-26s %10s %10s %12s %12s %14s %12s' % ('ring', 'speed', 'escape', 'low point', 'high point', 'once round in', 'or leaves at'))
    log('   %-26s %10s %10s %12s %12s %14s %12s' % ('', 'm/s', 'm/s', 'km', 'km', 'min', 'km/s'))
    for name, d in rings:
        M = MATERIALS[d['mat']]
        rec = d['sigma'] / (M['rho'] * math.sqrt(M['E'] / M['rho']))
        for label, v in (('', d['v_cable']), (' fast half', d['v_cable'] + rec), (' slow half', d['v_cable'] - rec)):
            ra, T_, vinf = two_body(d['r'], v)
            if ra is None:
                log('   %-26s %10.1f %10.1f %12s %12s %14s %12.2f' % (name + label, v, math.sqrt(2 * GM_MOON / d['r']), '-', '-', '-', vinf / 1e3))
            else:
                lo, hi = sorted((d['r'], ra))
                log('   %-26s %10.1f %10.1f %12.1f %12.1f %14.1f %12s' % (name + label, v, math.sqrt(2 * GM_MOON / d['r']), (lo - R_MOON) / 1e3, (hi - R_MOON) / 1e3, T_ / 60, '-'))
    log('   A steel or titanium cable stays at the Moon: its pieces go round between the ring\'s height and 190 to 610 km.  A CNT cable runs faster than the Moon\'s escape velocity')
    log('   and leaves the Moon altogether.')
    log('')
    log('4. The steel pieces in the Moon\'s uneven gravity (SIM: pieces let go around the equator at 50 km, in the plane of the equator, the gravity model LP165P to degree 100,')
    log('   the terrain of the equator from the altimeter; 180 days at the most; motion out of the equator\'s plane is left out).')
    d = body_ring(50e3, 'steel', 1000.0)
    rec = 0.6e9 / (7850 * math.sqrt(200e9 / 7850))
    log('   %-10s %-14s %14s %14s %12s %14s %14s' % ('let go at', 'speed', 'meets the', 'at longitude', 'at m/s', 'lowest, km', 'highest, km'))
    log('   %-10s %-14s %14s %14s %12s %14s %14s' % ('deg E', '', 'ground after', 'deg E', '', '', ''))
    pieces = []
    T_MAX = 180 * 86400.0
    jobs = [(lon0, 'as it ran', d['v_cable']) for lon0 in (0, 90, 180, 270)] + [(lon0, 'slow half', d['v_cable'] - rec) for lon0 in (0, 180)]
    cache = os.path.join(LOGS, 'pieces_steel.json')
    if os.path.exists(cache):
        res = json.load(open(cache))
    else:
        import multiprocessing
        with multiprocessing.Pool(3) as pool:
            res = pool.map(_piece, [((lon0, v, d['r']), dict(sense=-1, t_max=T_MAX)) for lon0, label, v in jobs])
        json.dump(res, open(cache, 'w'), indent=1)
    for (lon0, label, v), q in zip(jobs, res):
        pieces.append(dict(lon0=lon0, label=label, **q))
        if q['t'] is None:
            log('   %-10d %-14s %14s %14s %12s %14.1f %14.1f' % (lon0, label, 'not in 180 days', '-', '-', (q['r_min'] - R_MOON) / 1e3, (q['r_max'] - R_MOON) / 1e3))
        else:
            log('   %-10d %-14s %11.1f days %14.1f %12.0f %14.1f %14.1f' % (lon0, label, q['t'] / 86400, q['lon'], q['v'], (q['r_min'] - R_MOON) / 1e3, (q['r_max'] - R_MOON) / 1e3))
    log('')
    dC = body_ring(100e3, 'CNT', 12000.0)
    recC = 12.5e9 / (1700 * math.sqrt(500e9 / 1700))
    log('5. The CNT pieces (SIM: pieces let go every degree round a ring 100 km up, in the plane of the Moon\'s orbit, the Earth and the Moon both pulling, 120 days at the most).')
    log('   %-34s %8s %8s %8s %10s %10s %16s %18s' % ('pieces', 'speed', 'meet the', 'leave', 'in orbit', 'meet the', 'reach the Earth', 'leave with, km/s'))
    log('   %-34s %8s %8s %8s %10s %10s %16s %18s' % ('', 'm/s', 'Earth', 'both', 'after 120 d', 'Moon', 'after, days', ''))
    fates = {}
    cacheC = os.path.join(LOGS, 'pieces_cnt.json')
    allC = json.load(open(cacheC)) if os.path.exists(cacheC) else {}
    for sname, sense, v in (('as it ran, against the Moon\'s motion', -1, dC['v_cable']), ('fast half', -1, dC['v_cable'] + recC), ('slow half', -1, dC['v_cable'] - recC), ('as it ran, with the Moon\'s motion', 1, dC['v_cable'])):
        if sname not in allC:
            allC[sname] = [earth_moon_piece(v, math.radians(p_), sense, dC['r']) for p_ in range(0, 360)]
            json.dump(allC, open(cacheC, 'w'))
        res = allC[sname]
        cnt = {}
        for q in res:
            cnt[q['fate']] = cnt.get(q['fate'], 0) + 1
        fates[sname] = cnt
        tE = [q['t'] / 86400 for q in res if q['fate'] == 'Earth']; vi = [q['v_inf'] / 1e3 for q in res if q['fate'] == 'away']
        log('   %-34s %8.0f %8d %8d %10d %10d %16s %18s' % (sname, v, cnt.get('Earth', 0), cnt.get('away', 0), cnt.get('in orbit', 0), cnt.get('Moon', 0),
                                                       ('%.1f to %.1f' % (min(tE), max(tE))) if tE else '-', ('%.1f to %.1f' % (min(vi), max(vi))) if vi else '-'))
    vE = [q['v'] for res in allC.values() for q in res if q['fate'] == 'Earth']
    cab = dC['m_cable'] * dC['L']
    share = fates['as it ran, against the Moon\'s motion'].get('Earth', 0) / 360.0
    log('   "Meet the Earth" is a piece that comes within 120 km of the Earth\'s surface; they arrive at %.1f to %.1f km/s.' % (min(vE) / 1e3, max(vE) / 1e3))
    log('   The cable of the CNT ring with a 12,000 kg/m casing is %.0f Mt.  %.1f %% of it is %.1f Mt, with %.2e J at %.1f km/s (%.0f Mt of TNT).' % (
        cab / 1e9, share * 100, share * cab / 1e9, 0.5 * share * cab * (sum(vE) / len(vE)) ** 2, sum(vE) / len(vE) / 1e3, 0.5 * share * cab * (sum(vE) / len(vE)) ** 2 / TNT / 1e6))
    log('   The plane of the lunar equator is up to %.0f km from the Earth\'s center (6.68 degrees at the Moon\'s distance), so for part of each month the pieces of an' % (A_MOON * math.sin(math.radians(INCL_ORBIT)) / 1e3))
    log('   equatorial ring pass above or below the Earth.  This run, in one plane, is the worst time of the month.')
    json.dump(dict(energy=rowsH, pieces=pieces, fates=fates), open(os.path.join(LOGS, 'partH.json'), 'w'), indent=1)
    log.close()


PARTS.update(H=part_h)
PARTS = {k: PARTS[k] for k in ('A', 'A2', 'B', 'C', 'D', 'E', 'E2', 'F', 'G', 'H')}

if __name__ == '__main__':
    main()
