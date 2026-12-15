#!/usr/bin/env python3
"""
Round 42: the sled's bearing with attraction, with repulsion, or with both.
Book: Orbital Ring Engineering, Volume I: Chapters 7 and 10 (a study; no default is changed, the book is not edited).
Run: python tools/round42_sled_ems_eds.py [part ...]
     parts: CHK L A B D C E F (default: all of these, in that order; C and E read Part D's results, F reads all)
Environment: ORBITAL_RING_ALT_KM, ORBITAL_RING_CABLE, ORBITAL_RING_HW_KGM (the ring, through ring_altitude.py)

Brief: Vol_III/Claude_Code_instructions_round42_sled_ems_and_eds_2026-12-15.md.
Report: docs/round42_sled_ems_and_eds_2026-12.md.  Formulas: docs/round42_derivations_2026-12.md (Z1 to Z9).  Logs: runs/round42_logs/.

Continues rounds 37 and 40 and takes from them without writing again: the iron-pole magnets and their rail (the pull curves,
the sizing rules, the sled that a bearing makes), the field runs of windings with no iron over a thin rail, the tape data,
the launch (lsm_simulation.py through round 37's and round 40's launch()) and round 35's fine model of the pass (fine_pass).
New here:
  a conducting sheet      the field of a row of magnets that moves over a sheet, solved for each wave along the track
                          (FORMULA Z2), checked by a finite-difference solve
  circuits in the track   shorted loops, figure-eight (null-flux) coils and ladders as circuits, their inductances by
                          Neumann's formula for straight filaments, the currents solved wave by wave for a long row of
                          magnets (FORMULA Z3), checked against a run in time and against the SCMaglev's measured forces
  magnets with no iron    the field in and around a row of windings and the pull on a saturated steel rail (FORMULA Z4),
                          checked against round 40's field runs
Nothing of a launch's thrust or profile is assumed: every speed, acceleration and time is read from a run of lsm_simulation.py.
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

import round40_sled_rail_options as r40

r37 = r40.r37
LOGS = os.path.join(ROOT, 'runs', 'round42_logs')
os.makedirs(LOGS, exist_ok=True)
MU0 = r37.MU0
R, G_LOC, V_CAS, V_ORB, L_RING = r37.R, r37.G_LOC, r37.V_CAS, r37.V_ORB, r37.L_RING
G0 = r37.G0
M_SC = r37.M_SC
L_SLED = r37.L_SLED
M_SLED_REST = r40.M_SLED_REST       # 355 kg/m, the sled with no bearing
L_TAPER = r40.L_TAPER
L_CRAFT = 200.0                     # m, the length the craft rests on (Paul, 15 December)
ZONE = L_CRAFT + 2 * L_TAPER        # 240 m of magnets under the craft
GAP = 0.015                         # m, the gap of the attraction magnets (Paul, 15 December)
U_REL = 30e3                        # m/s over the casing at the release
V_ZERO = V_ORB - V_CAS              # 6,988 m/s over the casing: the sled's weight is nothing there
THRUST_END = 13.88e6                # N, the motor's thrust at the release (the design launch, checked in Part L)


class Log(r37.Log):
    def __init__(self, name):
        self.path = os.path.join(LOGS, name)
        self.f = open(self.path, 'w', encoding='utf-8')
        self('%s   (tools/round42_sled_ems_eds.py, %s)' % (name, time.strftime('%Y-%m-%d %H:%M')))


def jload(name, folder=None):
    return json.load(open(os.path.join(folder or LOGS, name)))


def jsave(obj, name):
    json.dump(obj, open(os.path.join(LOGS, name), 'w'), indent=1, default=float)


# ----------------------------------------------------------------------------------------------------------------------
# Materials of a track that carries current [handbook figures, ASSUMED at 293 K: the track's temperature in orbit is not sized]
# ----------------------------------------------------------------------------------------------------------------------
AL = dict(name='aluminium', rho=2.82e-8, dens=2700.0, c=900.0)
CU = dict(name='copper', rho=1.72e-8, dens=8960.0, c=385.0)
DT_TRACK = 100.0         # K, the warming of the track's conductor that one launch may leave [ASSUMED]
J_S = 1.8                # T, the saturation of the rail's steel (round 37's LAM)
RHO_LAM = r37.RHO_LAM


trapz = getattr(np, 'trapezoid', None) or np.trapz


def skin(rho, omega):
    return math.sqrt(2.0 * rho / (omega * MU0))


# ----------------------------------------------------------------------------------------------------------------------
# A ROW OF WINDINGS WITH NO IRON (FORMULA Z4): coil sides `wc` wide and `dc` deep every `tau`, their currents alternating,
# the faces of the windings at y = 0 and the track at y = g.  Two dimensions: nothing changes along the coil sides.
# ----------------------------------------------------------------------------------------------------------------------
def k_waves(tau, n_max=199):
    n = np.arange(1, n_max + 1, 2)
    return n, n * math.pi / tau


def sheet_amp(NI, tau, wc, n, k):
    """The amplitude of each wave of the windings' current, as a current sheet (A/m)."""
    u = k * wc / 2.0
    return (2.0 * NI / tau) * np.sin(u) / u


def field_at_track(NI, tau, wc, dc, g, n_max=199):
    """The field of the windings alone at the distance g from their faces: the amplitude of each wave (T).  Each wave
    turns as it passes, so its size is the same all along the track."""
    n, k = k_waves(tau, n_max)
    K = sheet_amp(NI, tau, wc, n, k)
    return n, k, MU0 * K / 2.0 * (1.0 - np.exp(-k * dc)) / (k * dc) * np.exp(-k * g)


def winding_field(NI, tau, wc, dc, g_mirror=None, nx=41, ny=25):
    """The largest field anywhere in a winding (T).  With g_mirror the track is taken as a perfect mirror at that distance
    from the faces (a conductor at speed), which adds the image's field."""
    n, k = k_waves(tau)
    K = sheet_amp(NI, tau, wc, n, k)
    x = np.linspace(-wc / 2, wc / 2, nx)[:, None, None]
    y = np.linspace(-dc, 0.0, ny)[None, :, None]
    c = MU0 * K / (2.0 * k * dc)
    Bx = c * np.cos(k * x) * (np.exp(-k * (y + dc)) - np.exp(k * y))
    By = c * np.sin(k * x) * (2.0 - np.exp(-k * (y + dc)) - np.exp(k * y))
    if g_mirror is not None:
        # the image of the wave in a perfect conductor at y = g: the reflected potential is -(mu0 K T / 2k) exp(-2kg) exp(ky) cos(kx)
        a = -MU0 * K / (2.0 * k) * (1.0 - np.exp(-k * dc)) / (k * dc) * np.exp(-2.0 * k * g_mirror) * np.exp(k * y)
        Bx = Bx + k * a * np.cos(k * x)
        By = By + k * a * np.sin(k * x)
    Bx = Bx.sum(axis=2); By = By.sum(axis=2)
    return float(np.sqrt(Bx ** 2 + By ** 2).max())


# ----------------------------------------------------------------------------------------------------------------------
# A CONDUCTING SHEET UNDER MOVING MAGNETS (FORMULA Z2)
# ----------------------------------------------------------------------------------------------------------------------
def reflect(k, v, rho, t=None):
    """What a sheet of thickness t (None: very thick) sends back of a wave exp(i k x) that moves over it at the speed v.
    -Re is the share of a perfect mirror's push, Im the same share as drag."""
    gam = np.sqrt(k * k - 1j * k * v * MU0 / rho + 0j)
    if t is None:
        return (k - gam) / (k + gam)
    th = np.tanh(gam * t)
    return (k * k - gam * gam) * th / ((k * k + gam * gam) * th + 2.0 * k * gam)


def reflect_fd(k, v, rho, t, g=0.05, ny=40001):
    """The same by finite differences in y (SIM check): a current sheet at y = 0, the conductor from g to g + t."""
    Y = 12.0 / k
    y = np.linspace(-Y, Y + g + t, ny); h = y[1] - y[0]
    q = np.where((y >= g) & (y <= g + t), -1j * k * v * MU0 / rho, 0.0)
    main = -2.0 / h ** 2 - k * k - q
    off = np.full(ny - 1, 1.0 / h ** 2, dtype=complex)
    rhs = np.zeros(ny, dtype=complex)
    i0 = int(np.argmin(abs(y))); rhs[i0] = -MU0 * 1.0 / h
    # Thomas algorithm
    c = np.zeros(ny, dtype=complex); d = np.zeros(ny, dtype=complex)
    c[0] = off[0] / main[0]; d[0] = rhs[0] / main[0]
    for i in range(1, ny):
        m = main[i] - off[i - 1] * c[i - 1]
        c[i] = (off[i] / m) if i < ny - 1 else 0.0
        d[i] = (rhs[i] - off[i - 1] * d[i - 1]) / m
    a = np.zeros(ny, dtype=complex); a[-1] = d[-1]
    for i in range(ny - 2, -1, -1):
        a[i] = d[i] - c[i] * a[i + 1]
    a_free = MU0 / (2.0 * k)
    return (a[i0] - a_free) / (a_free * math.exp(-2.0 * k * (g - y[i0])))


def sheet_force(NI, tau, wc, dc, g, v, mat, t=None):
    """Push and drag on a square meter of magnets over a sheet (N/m2), wave by wave."""
    n, k, B = field_at_track(NI, tau, wc, dc, g, n_max=39)
    G = reflect(k, v, mat['rho'], t)
    return float(np.sum(B ** 2 / MU0 * (-G.real))), float(np.sum(B ** 2 / MU0 * G.imag))


# ----------------------------------------------------------------------------------------------------------------------
# COILS IN THE TRACK AS CIRCUITS (FORMULA Z3).  Every loop is a rectangle of straight filaments in a plane y = const:
# x is along the track, z is the direction the bearing holds in (across the wall for a side wall, i.e. toward and away
# from the Earth), y is across the gap between the magnets and the coils.
# ----------------------------------------------------------------------------------------------------------------------
def _F(u, d):
    return u * np.arcsinh(u / d) - np.sqrt(u * u + d * d)


def m_par(a1, b1, a2, b2, d):
    """Mutual inductance of two parallel straight filaments from a1 to b1 and from a2 to b2, a distance d apart (H)."""
    return 1e-7 * (_F(b2 - a1, d) - _F(b2 - b1, d) - _F(a2 - a1, d) + _F(a2 - b1, d))


def m_rect(A, B, gmd=1e-3):
    """Mutual inductance of two rectangles A and B = (x0, x1, z0, z1, y), both taken counterclockwise seen from +y."""
    ax0, ax1, az0, az1, ay = A
    bx0, bx1, bz0, bz1, by = B
    dy2 = (ay - by) ** 2
    M = 0.0
    for za, sa in ((az0, 1.0), (az1, -1.0)):
        for zb, sb in ((bz0, 1.0), (bz1, -1.0)):
            d = np.sqrt((za - zb) ** 2 + dy2)
            M = M + sa * sb * m_par(ax0, ax1, bx0, bx1, np.maximum(d, gmd))
    for xa, sa in ((ax1, 1.0), (ax0, -1.0)):
        for xb, sb in ((bx1, 1.0), (bx0, -1.0)):
            d = np.sqrt((xa - xb) ** 2 + dy2)
            M = M + sa * sb * m_par(az0, az1, bz0, bz1, np.maximum(d, gmd))
    return M


class Track:
    """A row of shorted circuits every `pitch` along the track, and a long row of magnets that passes them.
    kind 'eight':  each coil is two loops, one above the other in z, joined so that a current goes around them in opposite
                   senses (the SCMaglev's null-flux coil).  The loops are `lc` long (x) and `hc` high (z) to their
                   conductors' center lines, their centers `zc` apart; the conductor is `ac` (m2) of metal `mat`.
    kind 'loop':   each coil is one loop, lc by hc.
    kind 'ladder': two rails `hc` apart (each `ac`) joined by a rung (`ar`) every `pitch`: each cell shares its rungs with
                   its neighbours, so a rung carries only the difference between two cells' currents.  With this kind the
                   magnets are SPLIT: each is two windings, one above the other, with opposite currents, so that a cell
                   sees no flux when the magnets are level with its middle line.
    The magnets are rectangles `lm` long and `hm` high every `tau`, alternating, with NI ampere-turns, their middle plane
    `gy` from the circuits' plane (lm and hm are to the middle of the winding, which is wm wide and wmy thick); `sides` = 2
    puts the same magnets on both faces of the wall.  z is the magnets' height above the circuits' middle line.
    """

    def __init__(self, kind, pitch, lc, hc, zc, ac, mat, tau, lm, hm, NI, gy, sides=1, wm=0.05, n_fil=2, strands=True, wmy=None, bw=None, ar=None):
        self.kind, self.pitch, self.lc, self.hc, self.zc, self.ac, self.mat = kind, pitch, lc, hc, zc, ac, mat
        self.tau, self.lm, self.hm, self.NI, self.gy, self.sides, self.wm, self.n_fil = tau, lm, hm, NI, gy, sides, wm, n_fil
        self.strands = strands
        self.wmy = wm if wmy is None else wmy            # the magnet's winding is wm wide in its own plane and wmy thick across the gap
        self.ar = ac if ar is None else ar
        self.bw = math.sqrt(self.ar) if bw is None else bw   # an upright bar is bw wide along the track and (its area / bw) deep
        self.gmd = 0.2235 * (self.bw + self.ar / self.bw)
        if kind == 'ladder':
            self.lc = pitch
            half = wm / 2 + 0.005                         # the two windings of a split magnet lie this far from its middle line
            self.parts = [(1.0, 0.5 * (half + hm / 2), hm / 2 - half), (-1.0, -0.5 * (half + hm / 2), hm / 2 - half)]      # sign, center, height
        else:
            self.parts = [(1.0, 0.0, hm)]
        self._circuit()

    # the loops of circuit j
    def loops(self, j=0):
        x0 = j * self.pitch - self.lc / 2; x1 = x0 + self.lc
        if self.kind == 'eight':
            return [((x0, x1, self.zc / 2 - self.hc / 2, self.zc / 2 + self.hc / 2, 0.0), 1.0), ((x0, x1, -self.zc / 2 - self.hc / 2, -self.zc / 2 + self.hc / 2, 0.0), -1.0)]
        return [((x0, x1, -self.hc / 2, self.hc / 2, 0.0), 1.0)]

    def _circuit(self):
        me = self.loops(0)
        self.M = []
        small = 0
        for j in range(0, 4000):
            other = self.loops(j)
            self.M.append(sum(sa * sb * m_rect(A, B, self.gmd) for A, sa in me for B, sb in other))
            small = small + 1 if abs(self.M[-1]) < 1e-6 * abs(self.M[0]) else 0
            if j >= 8 and small >= 3:
                break
        self.L = self.M[0]
        rho, dens = self.mat['rho'], self.mat['dens']
        if self.kind == 'ladder':
            self.R_rail = 2.0 * rho * self.pitch / self.ac             # the two rails' lengths in one cell
            self.R_rung = rho * self.hc / self.ar
            self.R_dc = self.R_rail
            self.kg = dens * (2.0 * self.pitch * self.ac + self.hc * self.ar)
        else:
            length = sum(2.0 * (self.lc + self.hc) for _ in me)
            self.R_dc = rho * length / self.ac
            self.R_rail, self.R_rung = self.R_dc, 0.0
            self.kg = dens * length * self.ac
        self.kgm = self.kg / self.pitch

    def _skin(self, area, width, omega):
        """How many times a solid bar's resistance is above its DC value at a frequency (1 with strands)."""
        if self.strands:
            return 1.0
        a, b = width, area / width; d = skin(self.mat['rho'], omega)
        if d >= min(a, b) / 2:
            return 1.0
        return area / (area - (a - 2 * d) * (b - 2 * d))

    def R_at(self, omega, phi=0.0):
        """The resistance one circuit shows to a wave whose phase changes by phi from one circuit to the next."""
        if self.kind == 'ladder':
            return self.R_rail * self._skin(self.ac, math.sqrt(self.ac), omega) + 2.0 * (1.0 - math.cos(phi)) * self.R_rung * self._skin(self.ar, self.bw, omega)
        return self.R_dc * self._skin(self.ac, self.bw, omega)

    def _magnets(self, xc, z, gy, sign):
        """The flux of magnets centered at xc (an array) through circuit 0, for unit ampere-turns, summed over the last axis
        after `sign` is applied."""
        nf = self.n_fil
        offs = (np.arange(nf) + 0.5) / nf - 0.5
        tot = 0.0
        for q, (rect, sg) in enumerate(self._rects if self._rects is not None else self.loops(0)):
            if self._only is not None and q != self._only:
                continue
            for ps, pz, ph in self.parts:
                if self._part is not None and ps != self._part:
                    continue
                for oy in offs:
                    for oz in offs:
                        hl = self.lm / 2 + oz * self.wm; hh = ph / 2 + oz * self.wm
                        tot = tot + sg * ps * (sign * m_rect(rect, (xc - hl, xc + hl, z + pz - hh, z + pz + hh, gy + oy * self.wmy)))
        return tot / nf ** 2

    _only = None
    _part = None
    _rects = None

    def flux(self, s, z, gy=None, only=None, part=None):
        """The flux of the whole row of magnets through one circuit, the row shifted by s along the track (Wb), s an array.
        only = 0 takes the first loop of an 'eight' alone; part = 1 takes the upper windings of split magnets alone."""
        s = np.atleast_1d(np.asarray(s, float))
        gy = self.gy if gy is None else gy
        m_range = int(math.ceil((self.lc / 2 + self.lm / 2 + 6 * max(gy, self.hm)) / self.tau)) + 1
        m = np.arange(-m_range, m_range + 1)
        xc = s[:, None] + m[None, :] * self.tau
        sign = np.where(m % 2 == 0, 1.0, -1.0)[None, :]
        self._only, self._part = only, part
        try:
            return self._magnets(xc, z, gy, sign).sum(axis=1) * self.NI * self.sides
        finally:
            self._only, self._part = None, None

    def solve(self, v, z, ns=96, n_h=15, d=1e-3, axis='z'):
        """A long row of magnets passes at the speed v and the height z: the currents wave by wave.  Returns, for each
        meter of track under the magnets: the mean force on the magnets (N/m; axis 'z': toward the circuits' middle line,
        axis 'y': away from them), the drag (N/m), and for one circuit its heat (W), its rms current (A), the largest
        voltage (V; 'eight': around one loop, which is what the two crossing bars are apart; 'ladder': between the middle
        of a rung and the rails) and the frequency of the first wave (Hz)."""
        s = np.arange(ns) * (2.0 * self.tau / ns)
        f0 = self.flux(s, z)
        if axis == 'z':
            df = (self.flux(s, z + d) - self.flux(s, z - d)) / (2 * d); sgn = -1.0
        else:
            df = (self.flux(s, z, self.gy + d) - self.flux(s, z, self.gy - d)) / (2 * d); sgn = 1.0
        Fn = np.fft.rfft(f0) / ns; Fz = np.fft.rfft(df) / ns
        w1 = math.pi * v / self.tau
        k1 = math.pi / self.tau
        jj = np.arange(1, len(self.M)); Mj = np.array(self.M[1:])
        lift = 0.0; heat = 0.0; i2 = 0.0; ir2 = 0.0
        for n in range(1, n_h + 1):
            w = n * w1
            phi = n * k1 * self.pitch
            Le = self.L + 2.0 * float(np.sum(Mj * np.cos(phi * jj)))
            Rn = self.R_at(w, phi)
            In = -1j * w * Fn[n] / (Rn + 1j * w * Le)
            lift += 2.0 * (In * np.conj(Fz[n])).real
            heat += 2.0 * abs(In) ** 2 * Rn
            i2 += 2.0 * abs(In) ** 2
            ir2 += 2.0 * abs(In) ** 2 * 2.0 * (1.0 - math.cos(phi))
        if self.kind == 'ladder':
            self._rects = [((-self.pitch / 2, self.pitch / 2, 0.0, self.hc / 2, 0.0), 1.0)]       # the upper half of a cell
            try:
                volt = float(np.max(abs(self.flux(s, z))) * v / self.pitch)
            finally:
                self._rects = None
        else:
            volt = float(np.max(abs(np.gradient(self.flux(s, z, only=0), s) * v)))
        Le1 = self.L + 2.0 * float(np.sum(Mj * np.cos(k1 * self.pitch * jj)))
        return dict(lift=sgn * lift / self.pitch, drag=heat / (self.pitch * v) if v > 0 else 0.0, heat=heat, I=math.sqrt(i2), I_rung=math.sqrt(ir2), e_loop=volt, f1=w1 / (2 * math.pi), Le=Le1)

    def run_in_time(self, v, z, n_coils=40, n_poles=24, steps_per_pole=200):
        """SIM check of solve(): a row of n_poles magnets passes n_coils circuits, the circuits stepped in time with the
        mutual inductances between them (and, in a ladder, the rungs they share).  Returns the mean push back and drag on
        the two magnets in the middle of the row, for each meter of them, while they pass the middle circuits."""
        tau, p = self.tau, self.pitch
        Mm = np.zeros((n_coils, n_coils)); Rm = np.zeros((n_coils, n_coils))
        w1 = math.pi * v / tau
        r_rail = self.R_rail * self._skin(self.ac, math.sqrt(self.ac), w1) if self.kind == 'ladder' else self.R_at(w1)
        r_rung = self.R_rung * self._skin(self.ar, self.bw, w1) if self.kind == 'ladder' else 0.0
        for i in range(n_coils):
            for j in range(n_coils):
                dd = abs(i - j)
                Mm[i, j] = self.M[dd] if dd < len(self.M) else 0.0
            Rm[i, i] = r_rail + 2.0 * r_rung
            if i > 0:
                Rm[i, i - 1] = -r_rung
            if i < n_coils - 1:
                Rm[i, i + 1] = -r_rung
        dt = tau / v / steps_per_pole
        A = Mm / dt + 0.5 * Rm; Bm = Mm / dt - 0.5 * Rm
        Ainv = np.linalg.inv(A)
        xs = (np.arange(n_coils) - n_coils / 2) * p
        mm = np.arange(n_poles)
        sign = np.where(mm % 2 == 0, 1.0, -1.0)[:, None]

        def flux_row(x_head, zz, sel=slice(None)):
            # the flux through every circuit of a finite row whose first magnet's center is at x_head (sel: some of its magnets)
            xc = x_head - mm[sel, None] * tau - xs[None, :]
            return self._magnets(xc, zz, self.gy, sign[sel]).sum(axis=0) * self.NI * self.sides
        x_head = xs[0] - 3 * tau
        I = np.zeros(n_coils); f_old = flux_row(x_head, z)
        t_end = (xs[-1] - xs[0] + (n_poles + 6) * tau) / v
        acc_l, acc_d, cnt = 0.0, 0.0, 0
        dz = 1e-3
        two = slice(n_poles // 2 - 1, n_poles // 2 + 1)      # the two magnets in the middle of the row
        for step in range(int(t_end / dt)):
            x_head += v * dt
            f_new = flux_row(x_head, z)
            I_new = Ainv @ (Bm @ I - (f_new - f_old) / dt)
            mid = x_head - (n_poles - 1) * tau / 2          # the middle of the row
            if abs(mid) < tau:                              # one whole pair of poles' travel about the middle circuits
                Ih = 0.5 * (I + I_new); xh = x_head - 0.5 * v * dt
                fz = (flux_row(xh, z + dz, two) - flux_row(xh, z - dz, two)) / (2 * dz)
                fx = (flux_row(xh + dz, z, two) - flux_row(xh - dz, z, two)) / (2 * dz)
                acc_l += -float(Ih @ fz); acc_d += -float(Ih @ fx); cnt += 1
            I = I_new; f_old = f_new
        length = 2 * tau
        return dict(lift=acc_l / cnt / length, drag=acc_d / cnt / length)


# ----------------------------------------------------------------------------------------------------------------------
# THE TAPE, to fields beyond the measurements
# ----------------------------------------------------------------------------------------------------------------------
TAPE_KGM = 0.012 * r37.TAPE_T * r37.TAPE_RHO      # kg for each meter of 12 mm tape
FILL = 0.5                                        # the tape fills no more than half of a winding (round 37's rule)
HALF = 0.5                                        # the tape works at half of its limit (Chapter 7's rule for a requirement)


class Tape42:
    """Round 40's Tape (the measurements in the repository, to 7 T), carried beyond 7 T with the slope between its last
    two measured fields, 5 and 7 T, on a log-log plot [ASSUMED: no measurement in the repository above 7 T]."""

    def __init__(self, T, kind):
        self.T, self.kind = T, kind
        self.base = r40.Tape(T, kind)
        self.alpha = math.log(self.base(5.0) / self.base(7.0)) / math.log(7.0 / 5.0)

    def __call__(self, B):
        return self.base(B) if B <= 7.0 else self.base(7.0) * (B / 7.0) ** (-self.alpha)

    def name(self):
        return {'ap': 'the casing\'s tape as measured', 'ap*': 'scaled [ASSUMED]', '2019': 'the 2019 sample as measured'}[self.kind] + ' at %.0f K' % self.T


class TapeTable:
    """A tape given as a few (field, amperes for 12 mm) points from a published source, with the same rule beyond them.
    Below its lowest field it rises as the repository's 2019 sample does at 30 K, down to 0.5 T [ASSUMED]."""

    def __init__(self, T, pts, label):
        self.T, self.label = T, label
        self.B = np.array([p[0] for p in pts]); self.I = np.array([p[1] for p in pts])

    def __call__(self, B):
        if B <= self.B[0]:
            # below the lowest published field: the shape of the repository's 2019 sample at 30 K [ASSUMED]
            sh = r40.Tape(30, '2019')
            return float(self.I[0]) * sh(max(B, 0.5)) / sh(self.B[0])
        if B >= self.B[-1]:
            al = math.log(self.I[-2] / self.I[-1]) / math.log(self.B[-1] / self.B[-2])
            return float(self.I[-1] * (B / self.B[-1]) ** (-al))
        return float(np.exp(np.interp(math.log(B), np.log(self.B), np.log(self.I))))

    def name(self):
        return self.label


# ----------------------------------------------------------------------------------------------------------------------
# THE FIELD IN A MAGNET'S OWN WINDING, in three dimensions (Biot and Savart for straight filaments)
# ----------------------------------------------------------------------------------------------------------------------
def b_seg(P, A, B):
    """The field at the points P (..., 3) of one ampere in the straight filament from A to B (T)."""
    r1 = P - A; r2 = P - B
    n1 = np.linalg.norm(r1, axis=-1); n2 = np.linalg.norm(r2, axis=-1)
    den = n1 * n2 * (n1 * n2 + (r1 * r2).sum(-1))
    return 1e-7 * np.cross(r1, r2) * ((n1 + n2) / den)[..., None]


def magnet_peak(tau, lm, hm, wm, wmy, NI, gy=None, sides=1, n_p=6, n_y=4, m_range=3, parts=None):
    """The largest field in the winding of one magnet of a long row (T): rectangles lm by hm to the middle of the winding,
    which is wm wide in the magnet's plane and wmy thick, alternating every tau; with sides = 2 a second row faces it 2 gy
    away.  parts: the windings of one magnet as (sign, center, height), as Track has them (a split magnet has two).
    Looked for in the middle of the long bars and of the upright bars, between the filaments."""
    parts = [(1.0, 0.0, hm)] if parts is None else parts
    op = ((np.arange(n_p) + 0.5) / n_p - 0.5) * wm
    oy = ((np.arange(n_y) + 0.5) / n_y - 0.5) * wmy
    cp = np.linspace(-wm / 2, wm / 2, n_p + 1); cy = np.linspace(-wmy / 2, wmy / 2, n_y + 1)
    pts = []
    for ps, pz, ph in parts:
        pts += [[0.0, y, pz + ph / 2 + q] for q in cp for y in cy]         # the outer long bar's middle
        pts += [[0.0, y, pz - ph / 2 + q] for q in cp for y in cy]         # the other long bar's middle
        pts += [[lm / 2 + q, y, pz] for q in cp for y in cy]               # the upright bar's middle
    P = np.array(pts)
    Bt = np.zeros_like(P)
    rows = [0.0] + ([2.0 * gy] if sides == 2 else [])
    for y_row in rows:
        for m in range(-m_range, m_range + 1):
            sg = 1.0 if m % 2 == 0 else -1.0
            for ps, pz, ph in parts:
                for q in op:
                    hl, hh = lm / 2 + q, ph / 2 + q
                    for y in oy:
                        c = [np.array([m * tau - hl, y_row + y, pz - hh]), np.array([m * tau + hl, y_row + y, pz - hh]), np.array([m * tau + hl, y_row + y, pz + hh]), np.array([m * tau - hl, y_row + y, pz + hh])]
                        for a_ in range(4):
                            Bt += sg * ps * (NI / (n_p * n_y)) * b_seg(P, c[a_], c[(a_ + 1) % 4])
    return float(np.linalg.norm(Bt, axis=-1).max())


# ----------------------------------------------------------------------------------------------------------------------
# A WALL OF FIGURE-EIGHT COILS WITH MAGNETS ON BOTH FACES, sized for a load (FORMULA Z3 and Z5)
# ----------------------------------------------------------------------------------------------------------------------
CRYO_WALL = 0.020        # m, from a winding's face to the outside of its cryostat [ASSUMED: round 40 took 10 mm at 70 K; a colder winding needs a shield as well]
FIN_HALF = 0.010         # m, half the thickness of the wall that holds the coils [ASSUMED]
WMY = 0.040              # m, the thickness of a magnet's winding across the gap where it is not sized
ASPECT = 2.0             # a sized winding is this many times as wide in the magnet's plane as it is thick across the gap [ASSUMED, swept]
RATIO = 1.25             # the most the coils can push is at least this much above the load (round 37's rule for a rating)
PER_POLE = 4             # coils for each pole of the magnets [ASSUMED, swept]
S_FIN = 633e6 / 3.0      # Pa, carbon fibre in the wall: round 37's allowable (633 MPa) with 3 for joints and holes [ASSUMED]
RHO_FIN = 1560.0         # kg/m3


def wall(NI, clear, hm, tau, ac, wm, mat=AL, per_pole=PER_POLE, sides=2, strands=True, wmy=WMY, hc_over=0.75, kind='eight', ar=None):
    """A wall of circuits with magnets on both of its faces.  kind 'eight': separate figure-eight coils (ac: their conductor).
    kind 'ladder': two rails (ac each) and a rung (ar) every pitch, with split magnets."""
    lm = tau - wm - 0.02
    pitch = tau / per_pole
    hc = hc_over * hm
    if kind == 'ladder':
        ar = ac / 10.0 if ar is None else ar
        bw = min(math.sqrt(ar), 0.4 * pitch)
        half = max(FIN_HALF, ar / bw / 2, math.sqrt(ac) / 2)
        return Track('ladder', pitch, pitch, hc, 0.0, ac, mat, tau, lm, hm, NI, clear + CRYO_WALL + wmy / 2 + half, sides=sides, wm=wm, strands=strands, wmy=wmy, bw=bw, ar=ar)
    bw = min(math.sqrt(ac), 0.4 * pitch)                      # the upright bars: no wider than 0.4 of the coil pitch
    bd = ac / bw                                              # and as deep across the wall as their area asks
    half = max(FIN_HALF, bd / 2)
    return Track('eight', pitch, pitch - bw - max(0.1 * pitch, 0.005), hc, hc + math.sqrt(ac) + 0.02, ac, mat, tau, lm, hm, NI, clear + CRYO_WALL + wmy / 2 + half,
                 sides=sides, wm=wm, strands=strands, wmy=wmy, bw=bw)


def lift_curve(T, v, zs):
    return np.array([T.solve(v, z)['lift'] for z in zs])


def fin_design(tape, clear, hm=0.8, tau=2.0, n_fin=1, ac=1000e-6, load_kgm=None, a=None, mat=AL, per_pole=PER_POLE, aspect=ASPECT, strands=True, v=U_REL, hc_over=0.75, kind='eight', ar=None):
    """The magnets and the coils of n_fin walls that hold load_kgm (kg on each meter, without the magnets) at the
    acceleration a.  The magnets' current is the least that leaves the coils' largest push RATIO above the load; the
    tape is at half of its limit at the largest field in its winding and fills half of the winding, which is `aspect`
    times as wide in the magnet's plane as it is thick across the gap."""
    a = r40.a_net(U_REL) if a is None else a
    load_kgm = M_SC / L_CRAFT + M_SLED_REST if load_kgm is None else load_kgm
    area, m_mag, NI = 0.05 ** 2, 0.0, 1e6
    zs = np.linspace(0.0, 0.6 * hm, 13)[1:]
    for it in range(12):
        wmy = math.sqrt(area / aspect); wm = min(aspect * wmy, 0.45 * tau)
        T1 = wall(1e6, clear, hm, tau, ac, wm, mat, per_pole, 2, strands, wmy, hc_over, kind, ar)
        bars = sum(2.0 * (T1.lm + ph) for _, _, ph in T1.parts)       # the length of winding in one magnet
        L1 = lift_curve(T1, v, zs)
        load = (load_kgm + m_mag) * a
        NI = 1e6 * math.sqrt(RATIO * load / (n_fin * L1.max()))
        Bp = magnet_peak(tau, T1.lm, hm, wm, wmy, NI, T1.gy, sides=2, parts=T1.parts)
        Ic = tape(Bp)
        n_tape = NI / (HALF * Ic)
        area_new = n_tape * 0.012 * r37.TAPE_T / FILL
        m_mag = n_fin * 2 * n_tape * TAPE_KGM * bars / tau * (1 + r37.CRYO) * (1 + r37.STRUCT)
        if abs(area_new - area) < 1e-3 * area:
            break
        area = 0.5 * (area + area_new)
        if area > 0.2 * hm * hm or NI > 3e7:                 # the winding outgrows the magnet: this tape does not make this magnet
            return None
    T = T1; T.NI = NI
    L = L1 * (NI / 1e6) ** 2 * n_fin
    load = (load_kgm + m_mag) * a
    k = int(np.argmax(L))
    z_eq = float(np.interp(load, np.concatenate([[0.0], L[:k + 1]]), np.concatenate([[0.0], zs[:k + 1]])))
    o = T.solve(v, z_eq)
    stiff = n_fin * (T.solve(v, z_eq + 2e-3)['lift'] - T.solve(v, z_eq - 2e-3)['lift']) / 4e-3
    t_fin = load / n_fin / S_FIN                              # the wall's thickness for the pull along its height
    fin_kg = n_fin * t_fin * (T.zc + T.hc + 0.3) * RHO_FIN     # its height: the coils and 0.3 m to the deck [ASSUMED]
    return dict(T=T, NI=NI, B_peak=Bp, Ic=Ic, n_tape=n_tape, wm=wm, wmy=wmy, m_mag=m_mag, load=load, z_eq=z_eq, z_peak=float(zs[k]), L_peak=float(L[k]), stiff=stiff,
                f_n=math.sqrt(max(stiff, 0.0) / (load_kgm + m_mag)) / (2 * math.pi), drag=o['drag'] * n_fin, heat=o['heat'], I=o['I'], e_loop=o['e_loop'], f1=o['f1'],
                coil_kgm=T.kgm * n_fin, fin_kgm=fin_kg, t_fin=t_fin, n_fin=n_fin, clear=clear, hm=hm, tau=tau, ac=ac, tape_km=n_fin * 2 * n_tape * bars / tau / 1e3, bars=bars, kind=kind,
                J_w=NI / (wm * wmy), fits=(wm < 0.4 * hm and wm < 0.4 * tau), gy=T.gy, zs=zs, L=L)


# ----------------------------------------------------------------------------------------------------------------------
# Tapes from published measurements, colder than the repository's own (the references are in the report)
# ----------------------------------------------------------------------------------------------------------------------
# amperes for 12 mm of width = 1.2 x amperes for each cm
SST_20 = TapeTable(20, [(5.0, 1366.0 * 1.2), (8.0, 1012.6 * 1.2), (19.0, 360.0 * 1.2)], 'published tape A at 20 K')        # Shanghai Superconductor: Robinson database to 8 T, Senatore et al. 2024 at 19 T; field across the tape
SST_30 = TapeTable(30, [(5.0, 972.3 * 1.2), (8.0, 717.6 * 1.2)], 'published tape A at 30 K')
FF_20 = TapeTable(20, [(5.0, 3001.6 * 1.2), (8.0, 2277.3 * 1.2), (19.0, 590.0 * 1.2)], 'published tape B at 20 K')         # Faraday Factory (Robinson database, lowest over the angle) to 8 T, SuperOx (Senatore et al. 2024) at 19 T [ASSUMED the same make]
FF_30 = TapeTable(30, [(5.0, 2035.1 * 1.2), (8.0, 1548.2 * 1.2)], 'published tape B at 30 K')


def tapes():
    return [Tape42(70, 'ap'), Tape42(30, '2019'), SST_30, SST_20, FF_30, FF_20]


def surface_rise(Q, t, mat):
    """The warming of the face of a thick plate that takes Q (J/m2) evenly over the time t (K): 2 Q / sqrt(pi t k rho c)."""
    k_th = {'aluminium': 237.0, 'copper': 400.0}[mat['name']]
    return 2.0 * Q / math.sqrt(math.pi * t * k_th * mat['dens'] * mat['c'])


def lap_sum(power=2.0, speed_power=-1.0):
    """What a launch leaves at one place of the track, in units of what the last pass leaves there: the sum over the sled's
    passes of (load / load at the release)^power x (speed / speed at the release)^speed_power, from the launch's own
    series, for the place where the craft is released."""
    D = r40.design_series()
    x_end = D['x'][-1]
    tot, rows = 0.0, []
    n = 0
    while x_end - n * L_RING > 0:
        x = x_end - n * L_RING
        v = float(np.interp(x, D['x'], D['v'])); a = float(np.interp(x, D['x'], D['a_net']))
        w = abs(a / D['a_net'][-1]) ** power * (max(v, 1.0) / D['v'][-1]) ** speed_power
        rows.append((n, v, a, w)); tot += w
        n += 1
    return tot, rows


# ----------------------------------------------------------------------------------------------------------------------
# PART CHK: the checks of the new models
# ----------------------------------------------------------------------------------------------------------------------
def part_chk():
    log = Log('partCHK_checks.txt')
    log('Part CHK.  The checks of this round\'s three models.')
    log()
    log('1. A WAVE OVER A SHEET (FORMULA Z2) against a finite-difference solve of the same equation in y (40,001 points), aluminium,')
    log('   a wave of pole pitch 0.5 m.  -Re is the share of a perfect mirror\'s push, Im the same share as drag.')
    log('   %10s %8s | %22s | %22s | %10s %10s' % ('speed m/s', 'sheet mm', 'formula  -Re      Im', 'finite diff.  -Re   Im', 'drag/push', 'w / v'))
    k = math.pi / 0.5
    worst = 0.0
    for v, t in ((5.0, 0.01), (50.0, 0.01), (1000.0, 0.01), (30000.0, 0.01), (5.0, 0.002), (50.0, 0.002), (30000.0, 0.002)):
        G = reflect(k, v, AL['rho'], t); Gf = reflect_fd(k, v, AL['rho'], t)
        w = 2 * AL['rho'] / (MU0 * t)
        worst = max(worst, abs(G - Gf) / abs(G))
        log('   %10.0f %8.0f | %10.5f %10.5f | %10.5f %10.5f | %10.4f %10.4f' % (v, t * 1e3, -G.real, G.imag, -Gf.real, Gf.imag, G.imag / -G.real, w / v))
    log('   Largest difference between the two: %.2f %%.' % (worst * 100))
    log('   Thin sheet, slow: the drag is w / v of the push, with w = 2 / (mu0 sigma t) = %.1f m/s for 10 mm and %.1f m/s for 2 mm of aluminium, which is the' % (2 * AL['rho'] / (MU0 * 0.01), 2 * AL['rho'] / (MU0 * 0.002)))
    log('   ratio of Reitz (1970) as Kraftmakher (2008) reports it.  At 50 m/s and above the 10 mm sheet is thicker than the skin and the drag is larger than w / v.')
    log()
    log('2. COILS AS CIRCUITS (FORMULA Z3): the wave-by-wave solution for a long row against a run in time of 8 magnets passing 48 coils')
    log('   (the force on the two middle magnets), the SCMaglev\'s geometry.')
    T = Track('eight', 0.45, 0.35, 0.34, 0.42, 2400e-6, AL, 1.35, 1.07, 0.5, 700e3, 0.185, wm=0.07)
    for v in (20.0, 41.7, 139.0):
        o = T.solve(v, 0.04); q = T.run_in_time(v, 0.04, n_coils=48, n_poles=8, steps_per_pole=120)
        log('   %6.1f m/s, magnets 40 mm off the middle: push back %7.2f kN/m and drag %6.3f kN/m by waves, %7.2f and %6.3f in time (%.1f %% and %.1f %% apart)' % (
            v, o['lift'] / 1e3, o['drag'] / 1e3, q['lift'] / 1e3, q['drag'] / 1e3, 100 * abs(q['lift'] / o['lift'] - 1), 100 * abs(q['drag'] / o['drag'] - 1)))
    log('   The same for a ladder with split magnets (a rung every 100 mm, 6 magnets passing 200 cells):')
    Tl = wall(1.5e6, 0.05, 0.5, 2.0, 500e-6, 0.1, per_pole=20, wmy=0.05, kind='ladder', ar=50e-6)
    for v in (50.0, 30000.0):
        o = Tl.solve(v, 0.04); q = Tl.run_in_time(v, 0.04, n_coils=200, n_poles=6, steps_per_pole=200)
        log('   %6.0f m/s, magnets 40 mm off the middle: push back %7.1f kN/m and drag %7.3f kN/m by waves, %7.1f and %7.3f in time (%.1f %% and %.1f %% apart)' % (
            v, o['lift'] / 1e3, o['drag'] / 1e3, q['lift'] / 1e3, q['drag'] / 1e3, 100 * abs(q['lift'] / o['lift'] - 1), 100 * abs(q['drag'] / o['drag'] - 1)))
    log()
    log('3. THE SCMAGLEV, as a check of the coil model against measurements [Fujimoto et al., QR of RTRI 41(2), 2000; Murai et al., IEEJ 2003].')
    log('   Magnets of 700 kA, 1.07 m by 0.5 m, every 1.35 m, four to a side of a bogie.  Figure-eight coils with loops of 0.35 m by 0.34 m, 0.42 m between the')
    log('   two loops, every 0.45 m.  NOT in the sources I could read, and taken here: 185 mm from the magnet\'s middle plane to the coils\' [ASSUMED, from memory],')
    log('   a conductor of 24 turns of 1 cm2 of aluminium [ASSUMED: the turns are published, the 1 cm2 is the older MLU002 coil\'s], a winding 70 mm square.')
    per_bogie = 2 * 4 * 1.35
    log('   %8s %10s | %16s %16s' % ('speed', 'offset mm', 'push back, kN', 'drag, kN'))
    for kmh in (150.0, 300.0, 500.0):
        for z in (0.025, 0.048):
            o = T.solve(kmh / 3.6, z)
            log('   %5.0f km/h %8.0f | %16.0f %16.2f     for a bogie (10.8 m of magnets)' % (kmh, z * 1e3, o['lift'] * per_bogie / 1e3, o['drag'] * per_bogie / 1e3))
    o1, o2 = T.solve(500 / 3.6, 0.025), T.solve(500 / 3.6, 0.048)
    kzz = (o2['lift'] - o1['lift']) * per_bogie / 0.023
    log('   Measured (graph readings): 130 to 225 kN for a bogie at about 25 to 48 mm, a stiffness of about 4.8 MN/m.  This model: %.0f to %.0f kN and %.1f MN/m.' % (
        o1['lift'] * per_bogie / 1e3, o2['lift'] * per_bogie / 1e3, kzz / 1e6))
    z90 = None
    zs = np.linspace(0.01, 0.08, 15)
    for kmh, meas in ((150.0, 2.1), (300.0, 1.0)):
        L = np.array([T.solve(kmh / 3.6, z)['lift'] for z in zs]) * 5.4
        z90 = float(np.interp(90e3, L, zs))
        o = T.solve(kmh / 3.6, z90)
        log('   Measured: about 90 kN of lift and %.1f kN of drag for one side of a bogie at %.0f km/h.  This model at 90 kN: %.0f mm off the middle, drag %.2f kN.' % (meas, kmh, z90 * 1e3, o['drag'] * 5.4 / 1e3))
    log('   The lift and the stiffness depend on the 185 mm, which I could not confirm; the drag depends on the conductor, which I could not confirm.')
    for gy in (0.155, 0.185, 0.20):
        T2 = Track('eight', 0.45, 0.35, 0.34, 0.42, 2400e-6, AL, 1.35, 1.07, 0.5, 700e3, gy, wm=0.07)
        log('      with %.0f mm: %.0f kN for a bogie at 48 mm' % (gy * 1e3, T2.solve(500 / 3.6, 0.048)['lift'] * per_bogie / 1e3))
    log()
    log('4. A ROW OF WINDINGS WITH NO IRON (FORMULA Z4) against the field solver and against round 40\'s sixteen field runs of such windings over a thin')
    log('   steel rail.  The pull on a saturated rail by formula is (Js / mu0) x (mean field at the rail\'s near face - mean field at its far face).')
    log('   %-28s | %-30s | %-30s' % ('round 40 run', 'largest field in the winding, T', 'pull on the rail, MPa'))
    log('   %-28s | %10s %10s %8s | %10s %10s %8s' % ('', 'solver', 'formula', '', 'solver', 'formula', 'ratio'))
    import glob
    g = r40.G_REF
    rat_hi, rat_all = [], []
    for p in sorted(glob.glob(os.path.join(r40.LOGS, 'air_*.json'))):
        rec = json.load(open(p))
        tau = rec['pitch'] * g; wc = 0.6 * tau; dc = rec['wd'] * g; c = rec['clear'] * g; t = rec['pt'] * g
        for q in rec['rows'][3:]:
            NI = q['level'] * g
            pf = rail_pull(NI, tau, wc, dc, c, t)
            Bw = winding_field(NI, tau, wc, dc)
            rat_all.append(pf / q['p'])
            if q is rec['rows'][-1]:
                rat_hi.append(pf / q['p'])
                log('   %-28s | %10.2f %10.2f %8s | %10.3f %10.3f %8.2f' % (os.path.basename(p)[:-5] + ' top', q['B_max'], Bw, '', q['p'] / 1e6, pf / 1e6, pf / q['p']))
    log('   At the largest current of each run (7 to 11 T in the winding) the formula is %.2f to %.2f of the solver\'s pull (mean %.2f).' % (min(rat_hi), max(rat_hi), float(np.mean(rat_hi))))
    log('   At 30 to 60 MA per meter of gap (4 to 11 T): %.2f to %.2f.  Below about 4 T in the winding the rail is not saturated through and the formula is too high.' % (min(rat_all), max(rat_all)))
    jsave(dict(sheet_worst=worst, rail_hi=rat_hi, rail_all=rat_all), 'partCHK.json')
    log.close()


def b_mean(NI, tau, wc, dc, y, nx=240):
    """The mean size of the windings' own field along the track at the distance y from their faces (T)."""
    n, k, B = field_at_track(NI, tau, wc, dc, y, n_max=99)
    x = np.linspace(0, 2 * tau, nx, endpoint=False)[:, None]
    return float(np.sqrt((B * np.cos(k * x)).sum(1) ** 2 + (B * np.sin(k * x)).sum(1) ** 2).mean())


def rail_pull(NI, tau, wc, dc, c, t):
    """The pull on a square meter of a steel rail t thick, saturated through, c from the windings' faces (Pa)."""
    return J_S / MU0 * (b_mean(NI, tau, wc, dc, c) - b_mean(NI, tau, wc, dc, c + t))


# ----------------------------------------------------------------------------------------------------------------------
# PART L: the loads
# ----------------------------------------------------------------------------------------------------------------------
def part_l():
    log = Log('partL_loads.txt')
    D = r40.design_series()
    craft = M_SC / L_CRAFT
    log('Part L.  The loads (SIM: the design launch, %s).  The craft of %.0f t rests on %.0f m: %.0f kg on each meter.  The sled with no bearing is %.0f kg/m.' % (
        D['log'], M_SC / 1e3, L_CRAFT, craft, M_SLED_REST))
    log('Minus is toward the Earth (the sled presses on the casing), plus is away from it (the sled pulls away from the casing).')
    log()
    log('%12s %10s %10s %12s | %12s %12s | %14s %14s' % ('speed over', 'time', 'traveled', 'thrust', 'acceleration', '', 'craft alone', 'bare sled'))
    log('%12s %10s %10s %12s | %12s %12s | %14s %14s' % ('casing, m/s', 'min', 'km', 'MN', 'm/s2', 'g', 'kN/m', 'kN/m'))
    rows = []
    for v in (0.0, 50.0, 100.0, 500.0, 1000.0, 3000.0, 5000.0, V_ZERO, 10000.0, 15800.0, 20000.0, 25000.0, 30000.0):
        i = min(int(np.searchsorted(D['v'], v)), len(D['v']) - 1)
        a = float(D['a_net'][i])
        rows.append(dict(v=float(D['v'][i]), t=float(D['t'][i]), x=float(D['x'][i]), F=float(D['F'][i]), a=a, craft=craft * a, bare=M_SLED_REST * a))
        log('%12.0f %10.1f %10.0f %12.2f | %12.3f %12.3f | %14.1f %14.2f' % (D['v'][i], D['t'][i] / 60, D['x'][i] / 1e3, D['F'][i] / 1e6, a, a / G0, craft * a / 1e3, M_SLED_REST * a / 1e3))
    i0 = int(np.argmin(abs(D['a_net'])))
    log()
    log('The weight is nothing at %.0f m/s over the casing, %.1f minutes and %.0f km after the start.  The launch takes %.1f minutes and %.0f km (%.2f laps).' % (
        D['v'][i0], D['t'][i0] / 60, D['x'][i0] / 1e3, D['t'][-1] / 60, D['x'][-1] / 1e3, D['x'][-1] / L_RING))
    log('So the sled presses on the casing for %.1f %% of the launch\'s time and %.1f %% of its travel, with at most %.1f %% of the load it pulls with at the release.' % (
        100 * D['t'][i0] / D['t'][-1], 100 * D['x'][i0] / D['x'][-1], 100 * abs(D['a_net'][0] / D['a_net'][-1])))
    log('The motor pushes with %.2f MN at the start (%.2f m/s2 on the book\'s loaded sled) and %.2f MN at the release.' % (D['F'][0] / 1e6, D['a'][0], D['F'][-1] / 1e6))
    tot, laps = lap_sum()
    log()
    log('The sled\'s passes over the place where the craft is released:')
    for n, v, a, w in laps:
        log('   %d laps before the release: %8.0f m/s, %8.2f m/s2 (%.3f of the release load)' % (n, v, a, a / D['a_net'][-1]))
    jsave(dict(rows=rows, v_zero=float(D['v'][i0]), t_zero=float(D['t'][i0]), x_zero=float(D['x'][i0]), laps=laps), 'partL.json')
    log.close()


# ----------------------------------------------------------------------------------------------------------------------
# PART A: the arrangement of rounds 37 and 40 on 200 m, 15 mm and 70 K
# ----------------------------------------------------------------------------------------------------------------------
def baseline(key='W35_15_70'):
    c = r40.bearing(key)
    s = r40.sled_for(c, L_CRAFT)
    return c, s


def part_a():
    log = Log('partA_attraction_both_ways.txt')
    aR, a0 = r40.a_net(U_REL), r40.a_rest()
    log('Part A.  Attraction both ways (rounds 37 and 40), the craft on %.0f m, the tape at 70 K.  FORMULA X1 of round 40 on round 37\'s field runs (SIM).' % L_CRAFT)
    log()
    out = {}
    for key in ('W35_10_70', 'W35_15_70', 'W35_20_70'):
        c, s = baseline(key)
        L = r40.launch(U_REL, sled_kgm=s['sled_kgm'], extra_t=s['extra'] / 1e3, brake=True)
        hook_kgm = c['mag'] * s['Wi']
        log('%s:' % r40.B_NAMES[key])
        log('   ON THE CASING   the rail: steel sheets %.1f mm thick, %.2f m wide as one track (%.0f kg/m with fixings) or %d tracks of 1 m (%.0f kg/m)' % (
            c['rail'] / RHO_LAM * 1e3, s['Wo'], s['rail_wide'], s['n'], s['rail_tracks']))
        log('   ON THE SLED     above the rail: main magnets %.2f m wide under the craft, %.0f kg on each meter; %.3f m and %.1f kg/m along the rest' % (s['Wo'], c['mag'] * s['Wo'], s['Wb'], c['mag'] * s['Wb']))
        log('                   under the rail: hooked magnets %.3f m wide under the craft, %.0f kg on each meter; %.4f m and %.2f kg/m along the rest' % (s['Wi'], hook_kgm, s['Wbi'], c['mag'] * s['Wbi']))
        log('                   magnets in all: %.0f kg/m under the craft (%.0f t in %.0f m), %.1f kg/m along the rest (%.0f t); the sled %.0f t, loaded %.0f t' % (
            s['m_zone'], s['mags_craft'] / 1e3, s['zone'], s['m_bare'], s['mags_rest'] / 1e3, s['sled'] / 1e3, s['loaded'] / 1e3))
        log('   LOADS           the rail is pulled outward with %.0f kN/m under the craft at the release; the hooked magnets carry %.0f kN/m at rest' % (s['q_rel'] / 1e3, s['q_rest'] / 1e3))
        log('   LAUNCH (SIM)    %.1f min, %.0f km, braking %.1f min   [%s]' % (L['minutes'], L['km'], L['b_min'], L['log']))
        out[key] = dict(rail_wide=s['rail_wide'], rail_tracks=s['rail_tracks'], n=s['n'], Wo=s['Wo'], Wi=s['Wi'], m_zone=s['m_zone'], m_bare=s['m_bare'], hook_kgm=hook_kgm, sled=s['sled'], loaded=s['loaded'],
                        q_rel=s['q_rel'], q_rest=s['q_rest'], minutes=L['minutes'], b_min=L['b_min'], mag_m2=c['mag'], rail_m2=c['rail'], sled_kgm=s['sled_kgm'], extra=s['extra'])
        log()
    D40 = jload('partD.json', r40.LOGS)
    kI, kL, kB = D40['k_I'], D40['k_lam'], D40['k_B']
    st = D40['steer']['W35_15_70']; ht = D40['heat']['W35_15_70']
    log('THE CONTROL (round 40 Part D, SIM there).  Left alone, a magnet at a %.0f mm gap and 12.6 g runs away by e in %.1f ms with its current held and %.1f ms with' % (GAP * 1e3, 1e3 * math.sqrt(GAP / (kI * aR)), 1e3 * math.sqrt(GAP / (kL * aR))))
    log('its winding closed on itself.  Round 40\'s control: a copper winding on each pole tip (%.0f mm2 on a pole, %.0f kg on each m2 of magnet, %.0f t under the craft),' % (st['A_cu'] * 1e6, st['cu_kg_m2'], st['cu_kg_m2'] * out['W35_15_70']['Wo'] * ZONE / 1e3))
    log('which holds the flux that reaches the rail; the pull then changes %.2f %% for 1 %% of gap in place of %.2f %%.  %.1f MW at its full rating.' % (kB, kI, ht['P_full'] / 1e6 * out['W35_15_70']['Wo'] * ZONE / ht['area']))
    log('It asks for a rail flat to about 1.5 mm for any one wave (half of that for a real rail), sensors and amplifiers that act within about 3 ms.')
    log()
    log('WHAT HAS TO BE UNDER THE RAIL.  The hooked magnets, %.2f m wide under the craft, face upward at the underside of the center rail, which stands off the deck' % out['W35_15_70']['Wi'])
    log('on a web.  They hold the sled from below, so the sled is caught on the rail: it cannot be lifted off the casing or set down on it unless the hooked magnets')
    log('swing or slide out from under the rail, along all %.0f m of the sled.  That mechanism is not designed (rounds 37 and 40 did not design it either).' % L_SLED)
    jsave(dict(cases=out, kI=kI, kL=kL, kB=kB), 'partA.json')
    log.close()


# ----------------------------------------------------------------------------------------------------------------------
# PART B: everything above the track.  Repulsion from a sheet below the orbital velocity, attraction above it
# ----------------------------------------------------------------------------------------------------------------------
CRYO_70 = 0.010          # m, from a winding's face to the outside of its cryostat at 70 K (round 40's figure) [ASSUMED]
WHEEL_KN = 100.0         # kN that one steel wheel carries [ASSUMED: a railway wheel under a 20 t axle]


def push_magnets(q_need, W, tau, clear, tape, cryo=CRYO_70):
    """Flat windings with no iron, their poles alternating along the track every tau, W wide, that push RATIO x q_need (N on
    each meter) off a perfect mirror `clear` from their cryostat.  The tape at half of its limit, in half of the winding."""
    wc = 0.5 * tau; c = clear + cryo
    dc, NI = 0.02, 1e5
    for it in range(30):
        n, k, B1 = field_at_track(1.0, tau, wc, dc, c, n_max=39)
        p1 = float(np.sum(B1 ** 2 / MU0))
        NI = math.sqrt(RATIO * q_need / W / p1)
        Bp = winding_field(NI, tau, wc, dc, g_mirror=c)
        Ic = tape(Bp)
        n_tape = NI / (HALF * Ic)
        dc_new = n_tape * 0.012 * r37.TAPE_T / FILL / wc
        if abs(dc_new - dc) < 1e-5:
            break
        dc = 0.5 * (dc + dc_new)
    kg_m2 = n_tape * TAPE_KGM / tau * (1 + tau / W) * (1 + r37.CRYO) * (1 + r37.STRUCT)
    return dict(NI=NI, B_peak=Bp, Ic=Ic, n_tape=n_tape, dc=dc, wc=wc, c=c, kg_m2=kg_m2, kgm=kg_m2 * W, tau=tau, W=W, clear=clear)


def push_at(m, v, mat, t, rise=0.0):
    """Push and drag (N/m2) of the magnets m at the speed v over a sheet t thick, the magnets `rise` above their design height."""
    return sheet_force(m['NI'], m['tau'], m['wc'], m['dc'], m['c'] + rise, v, mat, t)


def part_b():
    log = Log('partB_repulsion_below_attraction_above.txt')
    D = r40.design_series()
    aR, a0 = r40.a_net(U_REL), r40.a_rest()
    c, s = baseline()
    tape = Tape42(70, 'ap')
    main_kgm = c['mag'] * s['Wo']
    log('Part B.  Everything above the track: repulsion from a sheet carries the weight below the orbital velocity, attraction to the steel rail (Part A\'s main')
    log('magnets, %.0f kg/m under the craft) holds the sled above it.  FORMULA Z2 and Z4.  Nothing is under the rail.' % main_kgm)
    log()
    log('The push magnets: flat windings with no iron, the sled\'s tape at 70 K, their poles alternating ALONG the track.  The sheet: aluminium on the deck, beside the rail.')
    out = {}
    cases = ((0.4, 0.05, 1.0), (0.4, 0.03, 1.0), (0.8, 0.10, 1.0), (0.2, 0.03, 1.0), (0.4, 0.05, 2.0))
    for tau, clear, W in cases:
        m = dict(kgm=0.0)
        for it in range(4):
            q = (M_SC / L_CRAFT + M_SLED_REST + main_kgm + m['kgm']) * a0
            m = push_magnets(q, W, tau, clear, tape)
        qb = (M_SLED_REST + c['mag'] * s['Wb']) * a0
        mb = dict(kgm=m['kgm'] * qb / q)          # along the rest: the same magnets on the share of the length that the weight there asks for
        tag = 'pitch %.1f m, %.0f mm clear, %.1f m wide' % (tau, clear * 1e3, W)
        log()
        log('%s: weight to carry under the craft %.0f kN/m.  Windings of %.0f kA-turns in a coil side, %.0f mm deep, %.2f T at the most in them, the tape at %.0f A of %.0f A;' % (
            tag, q / 1e3, m['NI'] / 1e3, m['dc'] * 1e3, m['B_peak'], HALF * m['Ic'], m['Ic']))
        log('   magnets %.0f kg/m under the craft (%.0f t).  Push on a perfect mirror %.0f kN/m (%.2f of the weight), %.3f MPa.' % (m['kgm'], m['kgm'] * ZONE / 1e3, RATIO * q / 1e3, RATIO, RATIO * q / W / 1e6))
        res = {}
        for t in (0.005, 0.010, 0.020):
            w_ch = 2 * AL['rho'] / (MU0 * t)
            log('   sheet %.0f mm (%.1f kg on each meter of ring with 10 %% for fixings; its thin-sheet speed w = %.1f m/s):' % (t * 1e3, W * t * AL['dens'] * 1.1, w_ch))
            log('   %10s | %12s %12s | %12s %12s %10s | %14s %12s' % ('speed m/s', 'weight kN/m', 'push kN/m', 'rides at mm', 'drag kN/m', 'drag MN', 'share of thrust', 'sheet warms K'))
            v_lift, rows = None, []
            for v in (5.0, 10.0, 20.0, 30.0, 50.0, 75.0, 100.0, 150.0, 200.0, 300.0, 500.0, 1000.0, 2000.0, 4000.0, 6000.0, 6800.0):
                need = q * abs(float(np.interp(v, D['v'], D['a_net']))) / a0
                p0, d0 = push_at(m, v, AL, t)
                if p0 * W < need:
                    log('   %10.0f | %12.0f %12.0f | %12s' % (v, need / 1e3, p0 * W / 1e3, 'on wheels'))
                    continue
                if v_lift is None:
                    v_lift = v
                # the height at which the push equals the weight
                lo, hi = 0.0, 3.0
                for _ in range(50):
                    mid = 0.5 * (lo + hi)
                    if push_at(m, v, AL, t, mid)[0] * W > need:
                        lo = mid
                    else:
                        hi = mid
                p, d = push_at(m, v, AL, t, lo)
                drag_m = d * W; drag = drag_m * ZONE
                thrust = float(np.interp(v, D['v'], D['F']))
                dT = drag / (W * t * AL['dens'] * AL['c'])
                rows.append(dict(v=v, need=need, rise=lo, drag=drag, dT=dT))
                log('   %10.0f | %12.0f %12.0f | %12.0f %12.1f %10.2f | %13.1f %% %12.1f' % (v, need / 1e3, p0 * W / 1e3, (m['clear'] + lo) * 1e3, drag_m / 1e3, drag / 1e6, 100 * drag / thrust, dT))
            ok = [r_ for r_ in rows if r_['dT'] <= DT_TRACK and r_['drag'] <= 0.1 * float(np.interp(r_['v'], D['v'], D['F']))]
            v_w = ok[0]['v'] if ok else float('nan')
            # the heat of the whole run below the orbital velocity, from the first speed in `ok`
            E = 0.0
            if ok:
                i1 = int(np.searchsorted(D['v'], v_w)); i2 = int(np.searchsorted(D['v'], 6800.0))
                vv = D['v'][i1:i2:50]; tt = D['t'][i1:i2:50]
                dr = []
                for v in vv:
                    need = q * abs(float(np.interp(v, D['v'], D['a_net']))) / a0
                    lo, hi = 0.0, 3.0
                    for _ in range(40):
                        mid = 0.5 * (lo + hi)
                        if push_at(m, v, AL, t, mid)[0] * W > need:
                            lo = mid
                        else:
                            hi = mid
                    dr.append(push_at(m, v, AL, t, lo)[1] * W * ZONE)
                E = float(trapz(np.array(dr) * vv, tt))
            a_start = float(D['a'][0])
            log('   The push carries the weight from %.0f m/s.  The sheet warms by no more than %.0f K a launch and the drag is under a tenth of the thrust from %.0f m/s:' % (v_lift or float('nan'), DT_TRACK, v_w))
            log('   wheels to that speed, %.1f s and %.0f m from the start.  Heat left in the sheet from there to the orbital velocity: %.1f GJ (%.4f %% of the launch\'s 4,612 TJ).' % (
                v_w / a_start, v_w ** 2 / (2 * a_start), E / 1e9, 100 * E / 4612e12))
            res['%.0f' % (t * 1e3)] = dict(v_lift=v_lift, v_wheels=v_w, E=E, rows=rows, kgm=W * t * AL['dens'] * 1.1)
        out[tag] = dict(mag_kgm=m['kgm'], NI=m['NI'], B_peak=m['B_peak'], q=q, sheets=res, bare_kgm=mb['kgm'])
    log()
    q = (M_SC / L_CRAFT + M_SLED_REST + main_kgm) * a0
    log('THE WHEELS.  Under the craft the weight is %.0f kN on each meter: %.1f wheels on each meter at %.0f kN a wheel [ASSUMED], %d wheels under the craft, and' % (q / 1e3, q / 1e3 / WHEEL_KN, WHEEL_KN, round(q * ZONE / 1e3 / WHEEL_KN)))
    log('%.2f kN/m along the rest of the sled (a wheel every %.0f m).  The whole sled weighs %.0f MN at rest.' % ((M_SLED_REST + c['mag'] * s['Wb']) * a0 / 1e3, WHEEL_KN * 1e3 / ((M_SLED_REST + c['mag'] * s['Wb']) * a0), s['loaded'] * a0 / 1e6))
    log('The wheels run only where a sled starts and stops, so their rails are at the loading places and not around the ring.')
    log()
    log('THE CHANGE AT THE ORBITAL VELOCITY (FORMULA Z6).')
    m = push_magnets((M_SC / L_CRAFT + M_SLED_REST + main_kgm) * a0, 1.0, 0.4, 0.05, tape)
    k1 = math.pi / m['tau']
    log('   The push of a sheet goes as exp(-2 k h) with the height h (k = pi / pitch = %.2f /m for a pitch of %.1f m).  As the weight falls the sled rides higher:' % (k1, m['tau']))
    for share in (0.5, 0.2, 0.1, 0.05, 0.01):
        v_at = float(np.interp(-share * a0, D['a_net'], D['v']))
        log('      weight down to %4.0f %% (at %5.0f m/s): %5.0f mm higher' % (share * 100, v_at, 1e3 * math.log(1 / share) / (2 * k1)))
    log('   With nothing pulling down, the sled floats away from the sheet as the weight goes to nothing.  So the attraction magnets have to be pulling before that.')
    P = 0.5 * q
    D40 = jload('partD.json', r40.LOGS); kI, kL = D40['k_I'], D40['k_lam']
    log('   A pull of half the rest weight (%.0f kN/m, %.1f %% of what the main magnets hold at the release) keeps the push at half the rest weight or more.' % (P / 1e3, 100 * P / s['q_rel']))
    log('   Stiffness of the pair with that pull, at the orbital velocity: the sheet pushes back with 2 k x %.0f kN/m = %.2f MN/m for each meter; the attraction' % (P / 1e3, 2 * k1 * P / 1e6))
    for g in (0.015, 0.03, 0.05, 0.10):
        log('      magnets at a gap of %3.0f mm run away with %.2f MN/m (current held) or %.2f MN/m (winding closed): the pair is %s' % (
            g * 1e3, kI * P / g / 1e6, kL * P / g / 1e6, 'stable by itself' if 2 * k1 > kI / g else ('stable with closed windings only' if 2 * k1 > kL / g else 'NOT stable by itself')))
    log('   So the sheet does not hold the sled through the change by itself once the attraction magnets are at their working gap.  The attraction magnets\' own')
    log('   control (round 40 Part D) has to be working from the moment they pull, and the sheet is then a soft spring under it.')
    log('   "Lowered": the main magnets can stand off at 50 to 100 mm while the sheet carries the sled, where they pull little, and be brought to 15 mm in the')
    log('   minutes before the orbital velocity (the weight falls from a half to nothing between %.0f and %.0f m/s, %.1f minutes).' % (
        float(np.interp(-0.5 * a0, D['a_net'], D['v'])), V_ZERO, (float(np.interp(V_ZERO, D['v'], D['t'])) - float(np.interp(-0.5 * a0, D['a_net'], D['t']))) / 60))
    log('   The push magnets then stay where they are.  At the release their %.0f kN/m of push is %.1f %% more load on the main magnets, and their drag there is' % (P / 1e3, 100 * P / s['q_rel']))
    Gt = reflect(k1, U_REL, AL['rho'])
    log('   %.1f kN (%.2f %% of the thrust); or they are lifted clear.' % (P * ZONE * Gt.imag / -Gt.real / 1e3, 100 * P * ZONE * Gt.imag / -Gt.real / THRUST_END))
    log()
    log('ONE SET OF MAGNETS FOR BOTH (FORMULA Z7).  It does not work, for two reasons that are the same reason.')
    pitch_e = c['pitch']
    t_dec = MU0 * 0.010 / AL['rho'] / (2 * math.pi / pitch_e)
    log('   The attraction magnets\' poles run along the track, so a place on the track sees a steady field while they pass, and a steady field drives no current in a')
    log('   sheet.  Only the front of the magnets does: the currents it starts die out in mu0 sigma t / 2k = %.1f ms in a 10 mm sheet (pole pitch %.0f mm across the' % (t_dec * 1e3, pitch_e * 1e3))
    log('   track), which is the first %.1f m of the magnets at 1,000 m/s and the first %.2f m at 100 m/s, of %.0f m.' % (t_dec * 1e3, t_dec * 1e2, ZONE))
    log('   The push magnets\' poles alternate along the track.  A steel rail under them would see %s kHz at the orbital velocity and %s kHz at the release, for pole' % (
        ', '.join('%.1f' % (V_ZERO / (2 * t_) / 1e3) for t_ in (0.2, 0.4, 0.8)), ', '.join('%.1f' % (U_REL / (2 * t_) / 1e3) for t_ in (0.2, 0.4, 0.8))))
    log('   pitches of 0.2, 0.4 and 0.8 m.  Round 37 found that a 0.35 mm sheet of the rail takes 31 microseconds to fill with flux, which is a whole cycle at 32 kHz.  The rail would')
    log('   screen the field and take the loss of %.0f full swings in every pass in place of one.' % (ZONE / 0.8))
    log()
    log('AGAINST PART A.  What this takes away from under the rail: the hooked magnets (%.0f kg/m under the craft, %.0f t in all) and the web the center rail stands on.' % (c['mag'] * s['Wi'], c['mag'] * (s['Wi'] * ZONE + s['Wbi'] * (L_SLED - ZONE)) / 1e3))
    log('What it adds: the sheet on every meter of ring, the push magnets, and wheels with their rails at the loading places.')
    jsave(out, 'partB.json')
    log.close()


# ----------------------------------------------------------------------------------------------------------------------
# PART C: repulsion as the keeper of the gap above the orbital velocity
# ----------------------------------------------------------------------------------------------------------------------
def part_c():
    log = Log('partC_repulsion_as_keeper.txt')
    aR = r40.a_net(U_REL)
    c, s = baseline()
    D40 = jload('partD.json', r40.LOGS); kI, kL, kB = D40['k_I'], D40['k_lam'], D40['k_B']
    F0 = s['q_rel']
    log('Part C.  Repulsion as the keeper of the gap above the orbital velocity.  FORMULA Z6, with the attraction magnets\' figures from round 40\'s field runs (SIM).')
    log()
    log('The attraction magnets of Part A at a %.0f mm gap pull %.0f kN on each meter under the craft at the release.  When the gap closes by 1 %%, the pull grows by' % (GAP * 1e3, F0 / 1e3))
    log('%.2f %% (current held) or %.2f %% (winding closed on itself).  So they push the wrong way with %.0f or %.0f MN/m for each meter of track: that is what a keeper' % (kI, kL, kI * F0 / GAP / 1e6, kL * F0 / GAP / 1e6))
    log('has to beat.  The gap is the sled\'s height over the casing; both the rail and the sheet or coils are on the casing, both sets of magnets on the sled.')
    log()
    log('1. ATTRACTION TO THE RAIL TOGETHER WITH REPULSION FROM A SHEET (both above the track).  The sheet pushes the sled outward, the same way as the craft pulls.')
    log('   A push of x times the load has a stiffness of 2 k x load; the attraction then has to pull (1 + x) times the load, and its wrong-way stiffness grows with it.')
    log('   Stable when 2 k x > (c / gap)(1 + x).  With a margin of 1.3 on that:')
    log('   %10s %8s | %24s %24s | %16s | %12s %14s %14s' % ('pole pitch', '2k, 1/m', 'push needed, current held', 'push needed, closed', 'more rail kg/m', 'kHz at 30', 'drag MN (share)', 'sheet face K'))
    rows = []
    for tau in (0.03, 0.05, 0.10, 0.20, 0.40, 0.80):
        k = math.pi / tau
        xs = []
        for cc in (kI, kL):
            den = 2 * k - 1.3 * cc / GAP
            xs.append(1.3 * cc / GAP / den if den > 0 else float('inf'))
        G = reflect(k, U_REL, AL['rho'])
        x = xs[1]
        if math.isfinite(x):
            Frep = x * F0
            drag = Frep * ZONE * G.imag / -G.real
            p_face = 0.5e6                                   # Pa of push on the sheet [ASSUMED, as the examples of Part B]
            Q = p_face * G.imag / -G.real * ZONE
            dT = surface_rise(Q, ZONE / U_REL, AL)
            extra = x * s['rail_wide']
            rows.append(dict(tau=tau, x_I=xs[0], x_L=xs[1], drag=drag, dT=dT, extra=extra))
            log('   %8.2f m %8.0f | %24s %24s | %16.0f | %12.1f %8.2f (%2.0f %%) %14.0f' % (tau, 2 * k, ('%.2f x load' % xs[0]) if math.isfinite(xs[0]) else 'never', '%.2f x load' % x, extra, U_REL / (2 * tau) / 1e3,
                                                                                    drag / 1e6, 100 * drag / THRUST_END, dT))
        else:
            rows.append(dict(tau=tau, x_I=xs[0], x_L=xs[1]))
            log('   %8.2f m %8.0f | %24s %24s |' % (tau, 2 * k, 'never', 'never'))
    log('   "More rail": the attraction magnets and their rail grow by x (with the windings closed), on top of Part A\'s %.0f kg/m.  The drag is that of a thick' % s['rail_wide'])
    log('   aluminium sheet at 30 km/s for the push needed with closed windings; the sheet\'s face warms by the last column in one pass at 0.5 MPa of push [ASSUMED].')
    log('   Aluminium melts 630 K above room temperature.')
    log('   The push magnets have to be within about a third of their pole pitch of the sheet to push at all, so a pitch of 50 mm means a gap of 15 mm for them too.')
    log('   Range: the pair holds for every gap smaller than the working gap (the push grows faster than the pull).  It is lost when the gap opens by')
    for tau in (0.05, 0.10):
        k = math.pi / tau
        den = 2 * k - 1.3 * kL / GAP
        if den <= 0:
            continue
        x = 1.3 * kL / GAP / den
        # opens by d: push stiffness 2k x F0 exp(-2kd), pull stiffness about kL (1+x) F0 / (gap + d) x (gap/(gap+d))^kL
        d = 0.0
        while 2 * k * x * math.exp(-2 * k * d) > kL * (1 + x) / (GAP + d) * (GAP / (GAP + d)) ** kL and d < 0.1:
            d += 1e-5
        log('      %.1f mm with a pole pitch of %.0f mm.' % (d * 1e3, tau * 1e3))
    log()
    log('2. ATTRACTION TO THE RAIL TOGETHER WITH NULL-FLUX COILS.  The coils push only when the magnets are off their middle line, so they take none of the pull.')
    log('   They have to be stiffer than the attraction magnets are the wrong way: 1.3 x %.0f = %.0f MN/m for each meter (current held), or %.0f MN/m (closed).' % (kI * F0 / GAP / 1e6, 1.3 * kI * F0 / GAP / 1e6, 1.3 * kL * F0 / GAP / 1e6))
    res = {}
    try:
        Dd = jload('partD.json')
        for key, d in Dd['designs'].items():
            if d and d.get('carry'):
                k0 = d['stiff0']
                log('   The walls of Part D that carry the whole load by themselves (%s) have %.0f MN/m near the middle line: %.1f and %.1f times that would be needed as a keeper.' % (
                    d['name'], k0 / 1e6, 1.3 * kI * F0 / GAP / k0, 1.3 * kL * F0 / GAP / k0))
                res[key] = dict(stiff0=k0, n_I=1.3 * kI * F0 / GAP / k0, n_L=1.3 * kL * F0 / GAP / k0)
    except Exception as e:
        log('   (Part D has not been run: %s)' % e)
    log('   So coils strong enough to keep the attraction magnets\' gap are several times the coils that hold the sled with no attraction at all.')
    log('   At the middle line the coils carry no current: no drag and no heat.  They see the same frequency and the same voltage as in Part D.')
    log()
    log('3. AGAINST ROUND 40\'S CONTROL.')
    log('   %-46s | %-34s | %-30s | %s' % ('', 'copper winding on each pole tip', 'sheet under push magnets', 'null-flux coils'))
    log('   %-46s | %-34s | %-30s | %s' % ('sensors and amplifiers', 'yes, within about 3 ms', 'none', 'none'))
    log('   %-46s | %-34s | %-30s | %s' % ('damping', 'in the control law', 'none of its own: to be added', 'none of its own: to be added'))
    log('   %-46s | %-34s | %-30s | %s' % ('rail flat to (one wave, up to 20 km long)', 'about 1.5 mm at a 15 mm gap', 'the same or tighter', 'the same or tighter'))
    log('   %-46s | %-34s | %-30s | %s' % ('share of the attraction spent', 'none', '%.0f to %.0f %%' % (100 * rows[1]['x_L'] / (1 + rows[1]['x_L']), 100 * rows[1]['x_I'] / (1 + rows[1]['x_I'])), 'none'))
    log('   %-46s | %-34s | %-30s | %s' % ('on the ring', 'nothing', 'a sheet and %.0f %% more rail' % (100 * rows[1]['x_L']), 'coils several times Part D\'s'))
    log('   "The same or tighter": a keeper that is stiffer than the attraction is wrong-way makes the magnets follow the rail.  With a net stiffness of 0.3 of the')
    f_net = math.sqrt(0.3 * kL / GAP * aR) / (2 * math.pi)
    log('   wrong-way stiffness the sled bounces on it at %.1f Hz (round 40\'s control is a %.1f Hz spring at this gap), and a wave of the rail of 1 mm then changes the' % (f_net, 4.0 * math.sqrt(0.02 / GAP)))
    log('   pull by %.1f %% where round 40\'s control lets %.2f %% through.  The gap has the same 15 mm to spend either way.' % (100 * 0.3 * kL * 1e-3 / GAP, 100 * kB * 1e-3 / GAP))
    jsave(dict(rows=rows, walls=res, kI=kI, kL=kL, F0=F0), 'partC.json')
    log.close()


# ----------------------------------------------------------------------------------------------------------------------
# PART D: null-flux coils alone
# ----------------------------------------------------------------------------------------------------------------------
D_CLEAR = 0.050          # m, the room between a magnet's cryostat and the wall of coils in the design carried through [ASSUMED, swept]
D_HM = 0.5               # m, the magnets' height [ASSUMED, swept]
D_TAU = 2.0              # m, the magnets' pole pitch [ASSUMED, swept]
D_FINS = 2               # walls of coils [ASSUMED, swept]
D_KIND = 'ladder'        # two rails and rungs in each wall, split magnets (item 2 of Part D says why not separate coils)
D_AC = 500e-6            # m2 of aluminium in each rail [ASSUMED, swept]
D_AR = 50e-6             # m2 of aluminium in each rung [ASSUMED, swept]
D_PER_POLE = 80          # rungs for each pole: a rung every 25 mm, set by the ripple the magnets see (FORMULA Z8)
D_HC = 0.5               # the rails are this share of the magnets' height apart [ASSUMED, swept]


def design(tape, clear=None, **kw):
    a = dict(hm=D_HM, tau=D_TAU, n_fin=D_FINS, ac=D_AC, per_pole=D_PER_POLE, kind=D_KIND, ar=D_AR, hc_over=D_HC)
    a.update(kw)
    return fin_design(tape, D_CLEAR if clear is None else clear, **a)


def at_load(T, n_fin, v, need, zs):
    """Where the magnets ride when the coils have to give `need` (N/m) at the speed v: the offset from the middle line,
    and the solve there.  None if the coils cannot give it at that speed."""
    L = lift_curve(T, v, zs) * n_fin
    k = int(np.argmax(L))
    if L[k] < need:
        return None, float(L[k])
    z = float(np.interp(need, np.concatenate([[0.0], L[:k + 1]]), np.concatenate([[0.0], zs[:k + 1]])))
    o = T.solve(v, z); o['z'] = z
    return o, float(L[k])


def side_stiffness(T, v, z, d=2e-3, ns=96, n_h=15):
    """With the same magnets on both faces of a wall: how hard the circuits push the magnets back toward the middle between
    the faces when the sled moves across the wall (N/m for each meter of track; plus is a push back).  FORMULA Z3: the
    force is the circuit's current times the second derivative of the two faces' flux with that movement."""
    keep_sides = T.sides
    T.sides = 1
    try:
        s = np.arange(ns) * (2.0 * T.tau / ns)
        f1 = T.flux(s, z)
        fpp = 2.0 * (T.flux(s, z, T.gy + d) + T.flux(s, z, T.gy - d) - 2.0 * f1) / d ** 2
    finally:
        T.sides = keep_sides
    Fn = np.fft.rfft(2.0 * f1) / ns; Fp = np.fft.rfft(fpp) / ns
    w1 = math.pi * v / T.tau; k1 = math.pi / T.tau
    jj = np.arange(1, len(T.M)); Mj = np.array(T.M[1:])
    tot = 0.0
    for n in range(1, n_h + 1):
        phi = n * k1 * T.pitch
        Le = T.L + 2.0 * float(np.sum(Mj * np.cos(phi * jj)))
        In = -1j * n * w1 * Fn[n] / (T.R_at(n * w1, phi) + 1j * n * w1 * Le)
        tot += 2.0 * (In * np.conj(Fp[n])).real
    return -tot / T.pitch


def ripple(T, o, d, v, mat=AL):
    """ESTIMATE (FORMULA Z8) of what the circuits' own pattern does at the face of a magnet's cryostat, d from their plane.
    Separate coils: the upright bars of two neighbours carry nearly opposite currents s = pitch - lc apart, every pitch.
    A ladder: one rung every pitch with the difference of two cells' currents.  The first wave of that comb, its frequency
    as the magnets pass it, and the heat it leaves in a thick wall of `mat` (W/m2)."""
    pitch = T.pitch
    if T.kind == 'ladder':
        B = MU0 * (math.sqrt(2.0) * o['I_rung'] / pitch) * math.exp(-2.0 * math.pi * d / pitch)
    else:
        B = MU0 * (2.0 * math.sqrt(2.0) * o['I'] / pitch) * math.sin(math.pi * (pitch - T.lc) / pitch) * math.exp(-2.0 * math.pi * d / pitch)
    f = v / pitch
    P = 0.5 * (B / MU0) ** 2 * mat['rho'] / skin(mat['rho'], 2 * math.pi * f)
    return B, f, P


def d_row(log, name, d):
    if d is None:
        log('   %-44s the winding outgrows the magnet: this tape does not make this magnet' % name)
        return
    log('   %-44s %5.2f %5.1f %6.0f %4.0fx%-4.0f %5.0f | %6.0f %6.1f | %5.0f %5.0f %5.1f | %5.0f %5.0f %6.0f | %6.2f %6.0f %5.0f %s' % (
        name, d['NI'] / 1e6, d['B_peak'], HALF * d['Ic'], d['wm'] * 1e3, d['wmy'] * 1e3, d['J_w'] / 1e6, d['m_mag'], d['tape_km'], d['z_eq'] * 1e3, d['z_peak'] * 1e3, d['f_n'],
        d['coil_kgm'], d['fin_kgm'], d['coil_kgm'] + d['fin_kgm'], d['drag'] * ZONE / 1e3, d['I'] / 1e3, d['e_loop'] / 1e3, '' if d['fits'] else ' (winding too wide for the magnet)'))


D_HEAD = ('   %-44s %5s %5s %6s %9s %5s | %6s %6s | %5s %5s %5s | %5s %5s %6s | %6s %6s %5s' % ('', 'MA', 'T', 'A/tape', 'winding', 'A/mm2', 'magn.', 'tape', 'rides', 'most', 'Hz', 'ladder', 'wall', 'track', 'drag', 'cell', 'volt.'),
          '   %-44s %5s %5s %6s %9s %5s | %6s %6s | %5s %5s %5s | %5s %5s %6s | %6s %6s %5s' % ('', '', 'peak', '', 'mm', '', 'kg/m', 'km/m', 'mm', 'mm', '', 'kg/m', 'kg/m', 'kg/m', 'kN', 'kA', 'kV'))


def keep(d):
    return None if d is None else {k: v for k, v in d.items() if k not in ('T', 'zs', 'L')}


def part_d():
    log = Log('partD_coils_alone.txt')
    D = r40.design_series()
    aR, a0 = r40.a_net(U_REL), r40.a_rest()
    tp = SST_20
    log('Part D.  Null-flux coils alone, with no steel rail.  FORMULA Z3, Z4, Z5 and Z8; the circuit model is checked in Part CHK.')
    log()
    log('THE ARRANGEMENT.  On the casing: walls that stand up from the deck and run along the ring, of carbon fibre, with shorted aluminium circuits in each.')
    log('On the sled: magnets with no iron on BOTH faces of each wall, their poles alternating along the track.  The sled straddles the walls; nothing is under anything.')
    log('When the magnets are level with the circuits\' middle line no current flows.  When the sled is pulled outward the magnets ride outside the middle line, a')
    log('current flows and pulls them back toward it.  When the sled presses toward the Earth they ride inside it and are pushed back out.  The circuits are')
    log('pulled along the wall\'s own height, so the wall is in tension or compression, not bending.')
    log()
    log('SIZING RULES.  The magnets\' current is the least that leaves the most the circuits can push %.2f times the load.  The tape works at half of its limit at the' % RATIO)
    log('largest field in its winding and fills half of the winding, which is %.0f times as wide as it is thick.  Cryostat wall %.0f mm, half the wall of circuits %.0f mm,' % (ASPECT, CRYO_WALL * 1e3, FIN_HALF * 1e3))
    log('the wall\'s carbon fibre at %.0f MPa [all ASSUMED].  Load: the craft on %.0f m, the sled\'s %.0f kg/m and the magnets themselves at %.1f g.' % (S_FIN / 1e6, L_CRAFT, M_SLED_REST, aR / G0))
    log()
    out = dict(designs={})
    # ------------------------------------------------------------------ 1. the SCMaglev's kind of coil
    log('1. THE SCMAGLEV\'S KIND OF COIL (separate figure-eight coils, three or four to a pole), sized for this load: two walls, magnets %.1f m high every %.0f m,' % (D_HM, D_TAU))
    log('   %.0f mm of room, %s.' % (D_CLEAR * 1e3, tp.name()))
    for h in D_HEAD:
        log(h)
    eights = {}
    for pp, ac in ((4, 1000e-6), (10, 1000e-6), (40, 500e-6)):
        d = fin_design(tp, D_CLEAR, hm=D_HM, tau=D_TAU, n_fin=D_FINS, ac=ac, per_pole=pp, kind='eight')
        name = 'a coil every %.0f mm, %.0f mm2' % (1e3 * D_TAU / pp, ac * 1e6)
        d_row(log, name, d)
        T = d['T']; o = T.solve(U_REL, d['z_eq'])
        Br, fr, Pr = ripple(T, o, T.gy - d['wmy'] / 2 - CRYO_WALL, U_REL)
        eights[name] = dict(keep(d), ripple_B=Br, ripple_f=fr, ripple_P=Pr)
        log('   %-40s ripple at the cryostat\'s face: %.2g T at %.0f kHz, %.3g W/m2 in an aluminium wall [ESTIMATE, FORMULA Z8]' % ('', Br, fr / 1e3, Pr))
    out['eights'] = eights
    log('   So coils of that kind hold the load, with a track of about 60 kg/m.  Two things at 30 km/s stop them as they are:')
    log('   - the voltage.  Anything on the track sees an electric field of speed x field under the magnets: 30 kV on each meter for each tesla.  Around one loop')
    log('     of a coil that is the "loop kV" above.  The two loops\' voltages oppose each other, so little current flows, but where the conductor crosses from one')
    log('     loop to the other the two bars that cross are that voltage apart.')
    log('   - the ripple.  The coils are separate, so a magnet sees their currents come by as a ripple at tens of kHz, strong enough to heat any metal wall of its')
    log('     cryostat by megawatts on a square meter.  Closer coils weaken the ripple, but then each coil\'s upright bars carry the full current next to a neighbour\'s')
    log('     that carries nearly the opposite: the drag goes up nine times and the magnets have to be twice as strong (third row).')
    log()
    # ------------------------------------------------------------------ 2. the ladder
    log('2. THE SAME PRINCIPLE BUILT FOR THIS SPEED: A LADDER, AND MAGNETS SPLIT IN TWO.  In each wall two aluminium rails run along the ring, one above the other, joined')
    log('   by a rung every %.0f mm.  Each magnet is two windings, one above the other, with opposite currents.  Level with the middle line the two halves\' flux through' % (1e3 * D_TAU / D_PER_POLE))
    log('   a cell of the ladder cancels and no current flows, as in a figure-eight coil.  A rung carries only the difference between two neighbouring cells\' currents,')
    log('   no conductor crosses another, and the rungs are close enough together that the magnets see a smooth track.')
    log('   Two walls, magnets %.1f m high every %.0f m, rails %.0f mm2 each %.0f mm apart, rungs %.0f mm2:' % (D_HM, D_TAU, D_AC * 1e6, D_HC * D_HM * 1e3, D_AR * 1e6))
    for h in D_HEAD:
        log(h)
    for tape in tapes():
        for clear in (0.015, 0.030, 0.050, 0.100):
            d = design(tape, clear)
            name = '%s, %.0f mm' % (tape.name(), clear * 1e3)
            d_row(log, name, d)
            out['designs'][name] = keep(d)
    log()
    log('3. OTHER LAYOUTS OF THE LADDER (%s, %.0f mm of room).' % (tp.name(), D_CLEAR * 1e3))
    for h in D_HEAD:
        log(h)
    lay = {}
    for name, kw in (('1 wall, magnets 0.8 m', dict(n_fin=1, hm=0.8)), ('2 walls, 0.8 m', dict(hm=0.8)), ('2 walls, 0.5 m (carried)', dict()), ('4 walls, 0.5 m', dict(n_fin=4)), ('4 walls, 0.3 m', dict(n_fin=4, hm=0.3)),
                     ('pole pitch 1 m', dict(tau=1.0, per_pole=40)), ('pole pitch 4 m', dict(tau=4.0, per_pole=160)), ('rung every 50 mm', dict(per_pole=40)), ('rung every 100 mm', dict(per_pole=20)),
                     ('rails 0.75 of the height apart', dict(hc_over=0.75)), ('rails 0.35 of the height apart', dict(hc_over=0.35)), ('rails 250 mm2, rungs 25 mm2', dict(ac=250e-6, ar=25e-6)),
                     ('rails 1000 mm2, rungs 100 mm2', dict(ac=1000e-6, ar=100e-6)), ('winding as wide as thick', dict(aspect=1.0)), ('winding 4 times as wide', dict(aspect=4.0))):
        d = design(tp, **kw)
        d_row(log, name, d)
        lay[name] = keep(d)
        if d is not None:
            T = d['T']; o = T.solve(U_REL, d['z_eq'])
            Br, fr, Pr = ripple(T, o, T.gy - d['wmy'] / 2 - CRYO_WALL, U_REL)
            lay[name].update(ripple_B=Br, ripple_f=fr, ripple_P=Pr, I_rung=o['I_rung'])
            if 'rung every' in name or 'carried' in name:
                log('   %-40s ripple at the cryostat\'s face: %.2g T at %.0f kHz, %.3g W/m2 in an aluminium wall [ESTIMATE]' % ('', Br, fr / 1e3, Pr))
    out['layouts'] = lay
    log()
    # ------------------------------------------------------------------ 4. the design carried through
    d = design(tp)
    T = d['T']; zs = d['zs']
    q_kgm = M_SC / L_CRAFT + M_SLED_REST + d['m_mag']
    o_rel = T.solve(U_REL, d['z_eq'])
    log('4. THE DESIGN CARRIED THROUGH: %d walls, %.0f mm of room on each face, split magnets %.1f m high every %.0f m with %s.' % (D_FINS, D_CLEAR * 1e3, D_HM, D_TAU, tp.name()))
    log('   ON THE SLED   each winding %.2f MA-turns, %.0f mm by %.0f mm, %.1f T at the most in it, the tape at %.0f A of %.0f A.  Four rows of magnets (two faces of two' % (
        d['NI'] / 1e6, d['wm'] * 1e3, d['wmy'] * 1e3, d['B_peak'], HALF * d['Ic'], d['Ic']))
    log('                 walls), two windings in each magnet: %.0f kg on each meter under the craft (%.0f t in %.0f m), %.1f km of 12 mm tape on each meter (%.0f km).' % (
        d['m_mag'], d['m_mag'] * ZONE / 1e3, ZONE, d['tape_km'], d['tape_km'] * ZONE))
    log('   ON THE CASING each wall: two rails of %.0f mm2 of aluminium %.0f mm apart, a rung of %.0f mm2 every %.0f mm.  Ladders %.1f kg/m, walls %.1f kg/m (%.1f mm of' % (
        T.ac * 1e6, T.hc * 1e3, T.ar * 1e6, T.pitch * 1e3, d['coil_kgm'], d['fin_kgm'], d['t_fin'] * 1e3))
    log('                 carbon fibre each): %.0f kg on each meter of ring.' % (d['coil_kgm'] + d['fin_kgm']))
    log('   Magnet\'s middle plane to the ladder\'s plane: %.0f mm.  A cell of the ladder with its neighbours as the magnets pass: %.3g H, %.3g ohm.' % (T.gy * 1e3, o_rel['Le'], T.R_at(2 * math.pi * d['f1'], math.pi * T.pitch / T.tau)))
    log('   THE PUSH BACK against the offset from the middle line, at 30 km/s (kN on each meter of track, both walls):')
    log('      ' + '  '.join('%.0f mm: %.0f' % (z * 1e3, l / 1e3) for z, l in zip(zs, d['L'])))
    log('   At the release the load is %.0f kN/m and the magnets ride %.0f mm outside the middle line; the ladders can give %.0f kN/m at %.0f mm.' % (d['load'] / 1e3, d['z_eq'] * 1e3, d['L_peak'] / 1e3, d['z_peak'] * 1e3))
    stiff0 = float(d['L'][0] / zs[0])
    log('   Stiffness: %.0f MN/m for each meter near the middle line, %.0f MN/m at the release.  The loaded sled bounces on it at %.1f Hz.' % (stiff0 / 1e6, d['stiff'] / 1e6, d['f_n']))
    log('   Currents at the release: %.0f kA rms around a cell (in the rails, %.0f A/mm2), %.1f kA rms in a rung (%.0f A/mm2).' % (o_rel['I'] / 1e3, o_rel['I'] / T.ac / 1e6, o_rel['I_rung'] / 1e3, o_rel['I_rung'] / T.ar / 1e6))
    out['designs']['carry'] = dict(keep(d), carry=True, stiff0=stiff0, name='two ladder walls, %s' % tp.name(), I_rung=o_rel['I_rung'])
    log()
    log('   AT EACH SPEED (the craft\'s %.0f m of magnets; minus: the sled presses toward the Earth and rides inside the middle line):' % ZONE)
    log('   %10s %10s | %10s %8s %10s | %10s %10s %12s | %10s %12s' % ('speed m/s', 'load kN/m', 'rides mm', 'Hz', 'wave kHz', 'drag kN', 'of thrust', 'ladder warms K', 'cell kA', 'rung kV'))
    rows = []
    v_lift = None
    for v in (2.0, 5.0, 10.0, 20.0, 30.0, 50.0, 75.0, 100.0, 150.0, 200.0, 300.0, 500.0, 1000.0, 3000.0, 6000.0, 6900.0, 8000.0, 10000.0, 15800.0, 20000.0, 25000.0, 30000.0):
        a = float(np.interp(v, D['v'], D['a_net']))
        need = q_kgm * abs(a)
        o, top = at_load(T, D_FINS, v, need, zs)
        if o is None or top < 0.999 * RATIO * need:
            log('   %10.0f %10.0f | %s (the ladders can give %.0f kN/m)' % (v, math.copysign(need, a) / 1e3, 'on wheels', top / 1e3))
            continue
        v_lift = v if v_lift is None else v_lift
        drag = o['drag'] * D_FINS * ZONE
        thrust = float(np.interp(v, D['v'], D['F']))
        dT = o['heat'] * ZONE / v / (T.kg * AL['c'])
        kz = D_FINS * (T.solve(v, o['z'] + 2e-3)['lift'] - T.solve(v, o['z'] - 2e-3)['lift']) / 4e-3
        rows.append(dict(v=v, a=a, need=need, z=o['z'], drag=drag, dT=dT, I=o['I'], e=o['e_loop'], f1=o['f1'], fn=math.sqrt(max(kz, 0) / q_kgm) / (2 * math.pi)))
        log('   %10.0f %10.0f | %10.1f %8.1f %10.3f | %10.1f %9.2f %% %12.2f | %10.1f %12.1f' % (v, math.copysign(need, a) / 1e3, math.copysign(o['z'], a) * 1e3, rows[-1]['fn'], o['f1'] / 1e3, drag / 1e3,
                                                                                    100 * drag / thrust, dT, o['I'] / 1e3, o['e_loop'] / 1e3))
    out['speeds'] = rows; out['v_lift'] = v_lift
    a_start = float(D['a'][0])
    okr = [q for q in rows if q['dT'] <= DT_TRACK / 5 and q['a'] < 0]
    v_w = okr[0]['v'] if okr else float('nan')
    log('   The ladders can carry the weight with a margin of %.2f from %.0f m/s; a ladder warms by no more than %.0f K in that pass from %.0f m/s (%.1f s and %.0f m from the' % (
        RATIO, v_lift, DT_TRACK / 5, v_w, v_w / a_start, v_w ** 2 / (2 * a_start)))
    log('   start).  "Ladder warms": the heat of the pass spread over the rails and rungs under it, no cooling counted.')
    out['v_wheels'] = v_w
    # the heat of a whole launch at one place, and the drag's energy
    tot, laps = lap_sum(2.0, -1.0)
    E_coil = 0.0
    for n, v, a, w in laps:
        o, top = at_load(T, D_FINS, v, q_kgm * abs(a), zs)
        if o is not None:
            E_coil += o['heat'] * ZONE / v
    dT_launch = E_coil / (T.kg * AL['c'])
    dT_rung = o_rel['I_rung'] ** 2 * T.R_rung * ZONE / U_REL / (AL['dens'] * T.hc * T.ar * AL['c'])
    dT_rail = o_rel['I'] ** 2 * (T.R_rail / 2) * ZONE / U_REL / (AL['dens'] * T.pitch * T.ac * AL['c'])
    vv = np.concatenate([np.linspace(max(v_w, 50.0), 6900.0, 16), np.linspace(7100.0, U_REL, 24)])
    dr = []
    for v in vv:
        a = float(np.interp(v, D['v'], D['a_net']))
        o, top = at_load(T, D_FINS, v, q_kgm * abs(a), zs)
        dr.append(o['drag'] * D_FINS * ZONE if o is not None else 0.0)
    tt = np.interp(vv, D['v'], D['t'])
    E_drag = float(trapz(np.array(dr) * vv, tt))
    log()
    log('   HEAT AND DRAG OF A LAUNCH (the craft\'s magnets; the passes are those of Part L).  At the place of the release a cell of a ladder takes %.2f kJ in the last' % (o_rel['heat'] * ZONE / U_REL / 1e3))
    log('   pass and %.2f kJ in the whole launch: it warms by %.1f K as a mean (in the last pass alone the rails by %.1f K and the rungs by %.1f K).' % (E_coil / 1e3, dT_launch, dT_rail, dT_rung))
    log('   Drag at the release %.1f kN, %.3f %% of the motor\'s %.2f MN.  Work against the drag from %.0f m/s to the release: %.2f TJ, %.3f %% of the launch\'s 4,612 TJ.' % (
        d['drag'] * ZONE / 1e3, 100 * d['drag'] * ZONE / THRUST_END, THRUST_END / 1e6, max(v_w, 50.0), E_drag / 1e12, 100 * E_drag / 4612e12))
    out.update(E_coil=E_coil, dT_launch=dT_launch, dT_rung=dT_rung, dT_rail=dT_rail, E_drag=E_drag, drag_rel=d['drag'] * ZONE)
    # solid bars in place of strands
    Ts = wall(d['NI'], D_CLEAR, D_HM, D_TAU, D_AC, d['wm'], AL, D_PER_POLE, 2, False, d['wmy'], D_HC, D_KIND, D_AR)
    os_, _ = at_load(Ts, D_FINS, U_REL, d['load'], zs)
    sk = skin(AL['rho'], 2 * math.pi * d['f1'])
    log('   The conductors are taken as thin strips, so that the current fills them: the skin at %.1f kHz is %.2f mm deep.  As solid square bars the rails would have' % (d['f1'] / 1e3, sk * 1e3))
    log('   %.1f times the resistance and the drag at the release would be %.1f kN.' % (Ts._skin(Ts.ac, math.sqrt(Ts.ac), 2 * math.pi * d['f1']), os_['drag'] * D_FINS * ZONE / 1e3))
    Br, fr, Pr = ripple(T, o_rel, T.gy - d['wmy'] / 2 - CRYO_WALL, U_REL)
    log()
    log('   WHAT 30 KM/S DOES TO THE LADDER.')
    log('   Frequency: the magnets\' poles pass a cell %.1f thousand times a second at the release (%.2f kHz at the orbital velocity).' % (d['f1'] / 1e3, V_ZERO / (2 * D_TAU) / 1e3))
    log('   Voltage: the middle of a rung is %.0f kV from the rails at the release (%.0f kV at the orbital velocity).  Two neighbouring rungs are %.2f kV apart.' % (
        d['e_loop'] / 1e3, d['e_loop'] / 1e3 * V_ZERO / U_REL, d['e_loop'] / 1e3 * 2 * math.sin(math.pi * T.pitch / T.tau / 2)))
    log('   Nothing crosses, so this voltage stands between the ladder and whatever is near it, not between two of its own bars.')
    log('   Ripple: the rungs pass a magnet at %.0f kHz.  At the face of its cryostat, %.0f mm from the ladder\'s plane: %.2g T, %.3g W on each m2 of an aluminium wall' % (
        fr / 1e3, (T.gy - d['wmy'] / 2 - CRYO_WALL) * 1e3, Br, Pr))
    log('   [ESTIMATE, FORMULA Z8].  It falls as exp(-2 pi x distance / rung pitch), so the rung pitch has to be about half the distance or less.')
    out.update(ripple=dict(B=Br, f=fr, P=Pr), e_loop=d['e_loop'])
    # the bare sled
    db = design(tp, load_kgm=M_SLED_REST)
    sled = M_SLED_REST * L_SLED + d['m_mag'] * ZONE + db['m_mag'] * (L_SLED - ZONE)
    Lr = r40.launch(U_REL, sled_kgm=M_SLED_REST + db['m_mag'], extra_t=(d['m_mag'] - db['m_mag']) * ZONE / 1e3, brake=True)
    log()
    log('   THE REST OF THE SLED.  Along the other %.0f m the same walls hold %.0f kg/m of sled: windings of %.2f MA-turns (%.0f by %.0f mm), %.0f kg/m, %.1f km of tape' % (
        L_SLED - ZONE, M_SLED_REST, db['NI'] / 1e6, db['wm'] * 1e3, db['wmy'] * 1e3, db['m_mag'], db['tape_km']))
    log('   on each meter.  The push goes as the square of the magnets\' current, so a load %.0f times smaller still takes magnets %.2f as strong.' % (d['load'] / db['load'], db['NI'] / d['NI']))
    log('   Magnets in all: %.0f t under the craft and %.0f t along the rest; tape %.0f km.  The sled %.0f t, loaded %.0f t (the book: 5,250 and 10,250 t).' % (
        d['m_mag'] * ZONE / 1e3, db['m_mag'] * (L_SLED - ZONE) / 1e3, d['tape_km'] * ZONE + db['tape_km'] * (L_SLED - ZONE), sled / 1e3, (sled + M_SC) / 1e3))
    log('   LAUNCH (SIM): %.1f min, %.0f km, braking %.1f min   [%s]' % (Lr['minutes'], Lr['km'], Lr['b_min'], Lr['log']))
    c, s = baseline()
    tape_A = (c['tape'] * (s['Wo'] + s['Wi']) * ZONE + c['tape'] * (s['Wb'] + s['Wbi']) * (L_SLED - ZONE)) / TAPE_KGM / 1e3
    log('   For comparison Part A\'s magnets hold %.0f km of tape (at 70 K) and weigh %.0f t.' % (tape_A, (s['mags_craft'] + s['mags_rest']) / 1e3))
    out.update(bare=keep(db), sled=sled, loaded=sled + M_SC, minutes=Lr['minutes'], b_min=Lr['b_min'], tape_km_all=d['tape_km'] * ZONE + db['tape_km'] * (L_SLED - ZONE), tape_A_km=tape_A,
               sled_kgm=M_SLED_REST + db['m_mag'], extra=(d['m_mag'] - db['m_mag']) * ZONE, q_rest=q_kgm * a0)
    log()
    q0 = q_kgm * a0
    log('   BELOW THE LIFT-OFF SPEED.  Wheels: %.0f kN on each meter under the craft, %.1f wheels on each meter at %.0f kN a wheel [ASSUMED], %d wheels; they run to %.0f m/s' % (q0 / 1e3, q0 / 1e3 / WHEEL_KN, WHEEL_KN, round(q0 * ZONE / 1e3 / WHEEL_KN), v_w))
    log('   (%.0f km/h), the first %.0f m after a loading place and the last stretch before the sled stops.  The wheels can hold the magnets level with the middle' % (v_w * 3.6, v_w ** 2 / (2 * a_start)))
    log('   line, where the ladders carry no current and give no drag, until the speed at which the sled is let down onto them.')
    log()
    log('5. THE MOTION ON THE LADDERS\' SPRING (FORMULA Z5).  The ladders give a spring and almost no damping of their own.  Each cell is under the craft\'s magnets for')
    log('   %.1f ms at the release, the flux through it swings %.0f times in that time, and its current follows the flux at once: the force at any moment depends on' % (1e3 * ZONE / U_REL, ZONE / (2 * D_TAU)))
    log('   where the magnets are, not on how fast they are moving along the wall\'s height.  What is left is of the order of R / (omega L) = %.1e of the spring.' % (
        T.R_at(2 * math.pi * d['f1'], math.pi * T.pitch / T.tau) / (2 * math.pi * d['f1'] * o_rel['Le'])))
    log('   The published work on such bearings says the same: very little damping, slightly negative above a few meters a second (Rote and Cai 2002; He, Rote and')
    log('   Chen 1994).  So the sled needs dampers between the magnets and its frame.  They work at %.0f to %.0f Hz, which hydraulic dampers do (Part E).' % (min(q['fn'] for q in rows), max(q['fn'] for q in rows)))
    log('   ROOM.  The magnets have %.0f mm between where they ride at the release and where the push is largest, and %.0f mm of room to the wall on each face.' % ((d['z_peak'] - d['z_eq']) * 1e3, D_CLEAR * 1e3))
    log('   A wave of the wall\'s height of 1 mm changes the pull by %.1f %% if the sled does not follow it.' % (100 * d['stiff'] * 1e-3 / d['load']))
    log('   SIDEWAYS (across the wall).  With the same magnets on both faces the ladders also push the sled back toward the middle between them, but only while they')
    log('   carry current: stiffness across the wall, for each meter of track (FORMULA Z3):')
    side = {}
    for q in rows:
        if q['v'] in (100.0, 3000.0, 6900.0, 10000.0, 15800.0, 30000.0) or q is rows[-1]:
            ky = D_FINS * side_stiffness(T, q['v'], q['z'])
            side[q['v']] = ky
            log('      %6.0f m/s: %8.2f MN/m (%.2f of the stiffness along the wall\'s height there)' % (q['v'], ky / 1e6, ky / max(q['fn'] ** 2 * 4 * math.pi ** 2 * q_kgm, 1.0)))
    out['side'] = side
    log('   At the orbital velocity, where the ladders carry no current, they give no hold either way.  The hold sideways is not designed in this round.')
    log('   NOT RUN: the sled\'s motion in time on this spring.')
    jsave(out, 'partD.json')
    log.close()


# ----------------------------------------------------------------------------------------------------------------------
# PART E: high-field magnets with no iron, hydrogen, and a gap held by moving the magnets
# ----------------------------------------------------------------------------------------------------------------------
H_FG_H2 = 446.07e3       # J/kg, parahydrogen at its boiling point (NIST Chemistry WebBook)
H_70_H2 = 535.99e3       # J/kg more, the vapour warmed from 20 K to 70 K (the same source)
H_FG_N2 = 199.25e3       # J/kg, nitrogen at 77.3 K (the same source)
Q_WALL = 1.25            # W on each m2 of cryostat: the book's rule for the sled (1 W/m2 and a quarter more for supports), kept for a colder cryostat with a shield [ASSUMED]
K_G10 = 0.4              # W/m/K, glass-epoxy struts, a mean between 20 K and 300 K [ASSUMED, handbook order]
S_G10 = 100e6            # Pa in those struts [ASSUMED]
L_STRUT = 0.10           # m [ASSUMED]
F_HYD = 16.0             # Hz, the bandwidth of a hydraulic gap control that carries meganewtons (a rolling mill's: Wu and Yan 2019)
W_MAX = 10.0             # m, the widest track taken for a rail [ASSUMED]


def flat_row(B_target, tau, tape):
    """A row of windings with no iron (coil sides 0.6 of the pitch wide) whose largest field is B_target, the tape at half
    of its limit there and in half of the winding: the depth of the winding and its ampere-turns.  None if no depth does it."""
    wc = 0.6 * tau
    Jw = HALF * FILL * tape(B_target) / (0.012 * r37.TAPE_T)

    def f(dc):
        return winding_field(Jw * wc * dc, tau, wc, dc) - B_target
    lo, hi = 1e-3, 1.5 * tau
    if f(hi) < 0:
        return None
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        if f(mid) < 0:
            lo = mid
        else:
            hi = mid
    dc = hi; NI = Jw * wc * dc
    n_tape = NI / (HALF * tape(B_target))
    return dict(B=B_target, tau=tau, wc=wc, dc=dc, NI=NI, Jw=Jw, kg_m2=n_tape * TAPE_KGM / tau * (1 + r37.CRYO) * (1 + r37.STRUCT), tape_km_m2=n_tape / tau / 1e3)


def rail_for(m, clear, load_kgm, a, w_max=W_MAX):
    """The lightest steel rail under the windings m that holds load_kgm at a, the track no wider than w_max (FORMULA Z4)."""
    c = clear + CRYO_WALL
    best = None
    for t in np.arange(0.004, 0.30, 0.002):
        if b_mean(m['NI'], m['tau'], m['wc'], m['dc'], c + t) < 0.5 * J_S:          # the rail has to stay saturated through
            break
        p = rail_pull(m['NI'], m['tau'], m['wc'], m['dc'], c, t)
        if p <= m['kg_m2'] * a:
            continue
        W = load_kgm * a / (p - m['kg_m2'] * a)
        if W > w_max:
            continue
        rail = W * t * RHO_LAM * (1 + r40.RAIL_FIX)
        if best is None or rail < best['rail']:
            best = dict(t=t, p=p, W=W, rail=rail, mag=m['kg_m2'] * W)
    return best


def part_e():
    log = Log('partE_high_field_hydrogen_hydraulics.txt')
    aR, a0 = r40.a_net(U_REL), r40.a_rest()
    load_kgm = M_SC / L_CRAFT + M_SLED_REST
    log('Part E.  High-field magnets with no iron, hydrogen on the sled, and a gap held by moving the magnets.  FORMULA Z4 (checked against the field solver and')
    log('against round 40\'s sixteen field runs in Part CHK), Z6 and Z9.')
    log()
    log('THE TAPES (amperes in 12 mm of width; half of this is used).  The repository has measurements at 70 K and, for one 2019 sample, down to 30 K, all to 7 T.')
    log('"Published tape A" and "B" are measurements from the literature (the references are in the report); beyond their last measured field every tape is carried')
    log('on with the slope between its last two points [ASSUMED].')
    log('   %-36s %8s %8s %8s %8s %8s' % ('', '5 T', '8 T', '10 T', '15 T', '20 T'))
    for tp in tapes():
        log('   %-36s %8.0f %8.0f %8.0f %8.0f %8.0f' % (tp.name(), tp(5), tp(8), tp(10), tp(15), tp(20)))
    log()
    log('1. A ROW OF WINDINGS WITH NO IRON AT 5, 10 AND 20 T (the largest field in the winding).  Coil sides 0.6 of the pole pitch wide; the depth is what the tape asks.')
    log('   "Gap" is the room between the cryostat and the track; the winding\'s face is %.0f mm behind the cryostat\'s [ASSUMED].' % (CRYO_WALL * 1e3))
    log('   For each gap: the field that reaches the track (the first wave, T) / the push on a conductor at speed (MPa, a perfect mirror) / the pull on a thick steel')
    log('   rail, saturated (MPa).')
    log('   %-28s %6s %6s %7s %7s %8s | %22s %22s %22s %22s' % ('', 'pitch', 'deep', 'MA-turn', 'A/mm2', 'kg/m2', 'gap 15 mm', 'gap 30 mm', 'gap 50 mm', 'gap 100 mm'))
    rows = {}
    for tp in (SST_30, SST_20, FF_20):
        for Bt in (5.0, 10.0, 20.0):
            for tau in (0.2, 0.4, 0.8, 1.6):
                m = flat_row(Bt, tau, tp)
                name = '%s, %.0f T' % (tp.name().replace('published ', ''), Bt)
                if m is None:
                    log('   %-28s %6.1f   no depth of winding reaches this field with this tape' % (name, tau))
                    continue
                cells = []
                for g in (0.015, 0.03, 0.05, 0.10):
                    c = g + CRYO_WALL
                    n, k, B = field_at_track(m['NI'], tau, m['wc'], m['dc'], c, n_max=39)
                    cells.append('%5.2f /%6.2f /%5.2f' % (abs(B[0]), float(np.sum(B ** 2 / MU0)) / 1e6, J_S / MU0 * b_mean(m['NI'], tau, m['wc'], m['dc'], c) / 1e6))
                log('   %-28s %6.1f %6.0f %7.2f %7.0f %8.0f | %22s %22s %22s %22s' % (name, tau, m['dc'] * 1e3, m['NI'] / 1e6, m['Jw'] / 1e6, m['kg_m2'], *cells))
                rows['%s|%.1f' % (name, tau)] = m
    log()
    log('   INSIDE THE MAGNET.  The field presses on the winding with B2 / 2 mu0: %.0f MPa at 5 T, %.0f MPa at 10 T, %.0f MPa at 20 T.  The pressure on the track is at most' % (25 / (2 * MU0) / 1e6, 100 / (2 * MU0) / 1e6, 400 / (2 * MU0) / 1e6))
    log('   the figures above, a tenth of that or less, so a high-field magnet is built to hold itself together first.  At 20 T it is 160 MPa: steel bands, not tape.')
    log()
    log('   WHAT A STEEL RAIL DOES ONCE IT IS SATURATED.  It adds its own %.1f T and no more, so the pull grows with the field (not with its square):' % J_S)
    log('   pull = (Js / mu0) x (field at the rail\'s near face - field at its far face).  A conductor\'s push grows with the square of the field.')
    log()
    log('2. THE STEEL RAIL UNDER SUCH MAGNETS, FOR THE CRAFT ON %.0f M (round 40 Part C carried further).  The lightest rail, saturated through, the track at most %.0f m wide.' % (L_CRAFT, W_MAX))
    log('   %-28s %6s %8s | %10s %10s %10s %12s %12s' % ('', 'pitch', 'gap mm', 'rail mm', 'pull MPa', 'width m', 'rail kg/m', 'magnets kg/m'))
    rails = {}
    for tp in (SST_30, SST_20, FF_20):
        for Bt in (5.0, 10.0, 20.0):
            for g in (0.015, 0.03, 0.05, 0.10):
                best = None
                for tau in (0.1, 0.15, 0.2, 0.3, 0.4, 0.6, 0.8, 1.2):
                    m = flat_row(Bt, tau, tp)
                    if m is None:
                        continue
                    b = rail_for(m, g, load_kgm, aR)
                    if b is not None and (best is None or b['rail'] < best['rail']):
                        best = dict(b, tau=tau)
                name = '%s, %.0f T' % (tp.name().replace('published ', ''), Bt)
                if best is None:
                    log('   %-28s %6s %8.0f | nothing holds the load on %.0f m of track' % (name, '', g * 1e3, W_MAX))
                else:
                    log('   %-28s %6.2f %8.0f | %10.0f %10.2f %10.1f %12.0f %12.0f' % (name, best['tau'], g * 1e3, best['t'] * 1e3, best['p'] / 1e6, best['W'], best['rail'], best['mag']))
                rails['%s|%.0f' % (name, g * 1e3)] = best
    c_, s_ = baseline()
    log('   Part A\'s rail is %.0f kg/m.  Round 40 found 830 to 1,430 kg/m for the craft on 124 m with tape at 30 K, at 3 to 5 T in the winding.' % s_['rail_wide'])
    log('   WHAT STOPS IT.  Nothing in the field.  What is not designed: the magnet\'s own structure at 40 to 160 MPa, what happens when a winding goes normal,')
    log('   the hooked set for the weight below the orbital velocity, and the control: attraction still runs away (item 4), and a winding with no iron has no pole')
    log('   tip to put round 40\'s copper winding on.')
    log()
    # hydrogen
    log('3. HYDROGEN ON THE SLED (FORMULA Z9).  Latent heat %.0f kJ/kg at 20 K; the vapour takes %.0f kJ/kg more on its way to 70 K if it cools a shield (NIST).' % (H_FG_H2 / 1e3, H_70_H2 / 1e3))
    out = dict(rails=rails)
    try:
        Dd = jload('partD.json')
        d, db = Dd['designs']['carry'], Dd['bare']
        t_cold = (Dd['minutes'] + Dd['b_min']) * 60.0
        res = {}
        for nm, dd, length, load in (('under the craft', d, ZONE, d['load']), ('along the rest', db, L_SLED - ZONE, db['load'])):
            lm = dd['tau'] - dd['wm'] - 0.02
            per = 2 * (dd['wm'] + dd['wmy']) + 8 * CRYO_WALL
            area = 2 * dd['n_fin'] * per * 2 * (lm + dd['hm']) / dd['tau']
            q_wall = Q_WALL * area * length
            q_strut = load / S_G10 * K_G10 * 280.0 / L_STRUT * length
            res[nm] = dict(area=area, q_wall=q_wall, q_strut=q_strut)
            log('   Part D\'s magnets %s: %.1f m2 of cryostat on each meter, %.1f kW through the walls; the struts that carry %.0f kN/m from the cold winding to the' % (nm, area, q_wall / 1e3, load / 1e3))
            log('      warm sled (%.0f cm2 of glass-epoxy on each meter, %.0f mm long): %.1f kW.' % (load / S_G10 * 1e4, L_STRUT * 1e3, q_strut / 1e3))
        Q = sum(v['q_wall'] + v['q_strut'] for v in res.values())
        log('   In all %.0f kW for the %.0f minutes of a launch and the braking after it: %.0f MJ, which boils %.2f t of hydrogen (%.0f m3 of liquid), or %.2f t if the' % (
            Q / 1e3, t_cold / 60, Q * t_cold / 1e6, Q * t_cold / H_FG_H2 / 1e3, Q * t_cold / H_FG_H2 / 70.8, Q * t_cold / (H_FG_H2 + H_70_H2) / 1e3))
        log('   vapour\'s cold is used.  The same heat at 77 K would boil %.2f t of nitrogen.  Not counted: the ripple\'s heat in the cold parts (Part D) and cooling down.' % (Q * t_cold / H_FG_N2 / 1e3))
        out['hydrogen'] = dict(res, Q=Q, t=t_cold, kg=Q * t_cold / H_FG_H2)
    except Exception as e:
        log('   (Part D has not been run: %s)' % e)
    log('   WHAT IT ASKS OF THE SLED.  A hydrogen tank and its fill at every reset, vent lines, cryostats with a shield cooled by the vapour, and struts that carry')
    log('   the whole load of the craft from 20 K to the warm frame (in Part A the load is on warm iron and the cold winding carries almost none of it).')
    log('   WHAT IT ASKS OF THE RING.  Liquid hydrogen at the loading places.  Taking a joule out at 20 K costs at least (300 - 20) / 20 = 14 J of work against')
    log('   (300 - 77) / 77 = 2.9 J at 77 K (Carnot), so about five times the work for each joule, before the plant\'s own losses.  NOT SIZED.')
    log()
    # runaway and hydraulics
    D40 = jload('partD.json', r40.LOGS); kI, kL = D40['k_I'], D40['k_lam']
    t_act = 1.0 / (2 * math.pi * F_HYD)
    log('4. A GAP HELD BY MOVING THE MAGNETS (FORMULA Z6).  How fast a magnet left alone runs away (the time in which the error grows by e):')
    log('   iron poles over the rail: sqrt(gap / (c a)), c = %.2f with the current held and %.2f with the winding closed (round 40\'s field runs).' % (kI, kL))
    log('   windings with no iron over a saturated rail: the pull goes as exp(-k x gap), so sqrt(1 / (k a)) = sqrt(pitch / (pi a)), whatever the gap.')
    log('   %-44s %12s %12s' % ('', 'at 12.6 g', 'at 3 g'))
    run = {}
    for g in (0.010, 0.015, 0.020, 0.040, 0.100):
        for cc, nm in ((kI, 'current held'), (kL, 'winding closed')):
            t1, t3 = math.sqrt(g / (cc * aR)), math.sqrt(g / (cc * 3 * G0))
            run['iron %.0f %s' % (g * 1e3, nm)] = t1
            log('   %-44s %9.1f ms %9.1f ms' % ('iron poles, gap %.0f mm, %s' % (g * 1e3, nm), t1 * 1e3, t3 * 1e3))
    for tau in (0.2, 0.4, 0.8, 1.6):
        t1, t3 = math.sqrt(tau / (math.pi * aR)), math.sqrt(tau / (math.pi * 3 * G0))
        run['air %.1f' % tau] = t1
        log('   %-44s %9.1f ms %9.1f ms' % ('no iron, pole pitch %.1f m' % tau, t1 * 1e3, t3 * 1e3))
    log('   Null-flux coils (Part D): no runaway.  The sled bounces at 2 to 9 Hz.')
    log()
    log('   WHAT CAN FOLLOW.  Round 37\'s rule: the control has to act within a quarter of the runaway time.  Round 40\'s copper windings act within 1 to 3 ms.')
    log('   A hydraulic gap control that carries meganewtons (a rolling mill\'s) has a bandwidth of 15 to 20 Hz, a response time of 1 / (2 pi x %.0f Hz) = %.0f ms.' % (F_HYD, t_act * 1e3))
    log('   So hydraulics hold a magnet whose runaway time is %.0f ms or more:' % (4 * t_act * 1e3))
    g_I, g_L = kI * aR * (4 * t_act) ** 2, kL * aR * (4 * t_act) ** 2
    tau_h = math.pi * aR * (4 * t_act) ** 2
    log('      iron poles at 12.6 g: a gap of %.0f mm (current held) or %.0f mm (winding closed).  The rail goes with the gap: %.0f to %.0f kg/m.  Not a design.' % (
        g_I * 1e3, g_L * 1e3, s_['rail_wide'] * g_L / GAP, s_['rail_wide'] * g_I / GAP))
    log('      iron poles at the crewed 3 g: %.0f mm or %.0f mm.' % (kI * 3 * G0 * (4 * t_act) ** 2 * 1e3, kL * 3 * G0 * (4 * t_act) ** 2 * 1e3))
    log('      no iron: a pole pitch of %.2f m or more, at any gap.' % tau_h)
    F_all = s_['q_rel'] * ZONE
    P_h = F_all * 2 * math.pi * F_HYD * 1.5e-3
    log('   WHAT IT COSTS.  The jacks stand in the load\'s path: %.0f MN under the craft.  To follow a wave of the rail of 1.5 mm at %.0f Hz they move at %.2f m/s:' % (F_all / 1e6, F_HYD, 2 * math.pi * F_HYD * 1.5e-3))
    log('   %.0f MW at the peak, against %.1f MW for round 40\'s copper windings.' % (P_h / 1e6, D40['heat']['W35_15_70']['P_full'] / 1e6 * (s_['Wo'] * ZONE) / D40['heat']['W35_15_70']['area']))
    log('   WHERE HYDRAULICS FIT.  As the dampers of the coil spring of Part D, at 2 to 9 Hz, where nothing runs away and they only take energy out.')
    out.update(run=run, g_I=g_I, g_L=g_L, tau_h=tau_h, P_h=P_h, t_act=t_act)
    jsave(out, 'partE.json')
    log.close()


# ----------------------------------------------------------------------------------------------------------------------
# PART F: one table, the drag, and the load into the casing
# ----------------------------------------------------------------------------------------------------------------------
def part_f():
    log = Log('partF_one_table.txt')
    D = r40.design_series()
    aR, a0 = r40.a_net(U_REL), r40.a_rest()
    c, s = baseline()
    A, B, Dd, C, E = jload('partA.json'), jload('partB.json'), jload('partD.json'), jload('partC.json'), jload('partE.json')
    log('Part F.  Every arrangement side by side, the drag of repulsion, and the load into the casing.')
    log()
    log('1. DOES THE DRAG RULE REPULSION OUT FOR THE SLED (FORMULA Z2 and Z3 on the design launch\'s series)?')
    load_kgm = M_SC / L_CRAFT + M_SLED_REST
    log('   (a) The whole load on repulsion from a thick aluminium sheet, all the way to 30 km/s (the sheet would have to be outside the magnets, see the report):')
    log('   %10s | %12s %12s %14s | %16s %14s' % ('pole pitch', 'kHz at 30', 'drag / push', 'drag at release', 'share of thrust', 'work, launch'))
    sheet = {}
    for tau in (0.2, 0.4, 1.0, 2.0, 4.0):
        k = math.pi / tau
        G = reflect(k, U_REL, AL['rho'])
        ratio = G.imag / -G.real
        drag = load_kgm * aR * ZONE * ratio
        i0 = int(np.searchsorted(D['v'], 100.0))
        vv = D['v'][i0::200]; tt = D['t'][i0::200]; aa = D['a_net'][i0::200]
        Gv = reflect(k, vv, AL['rho'])
        E_d = float(trapz(load_kgm * abs(aa) * ZONE * (Gv.imag / -Gv.real) * vv, tt))
        sheet[tau] = dict(ratio=ratio, drag=drag, E=E_d)
        log('   %8.1f m | %12.2f %12.5f %11.2f MN | %14.1f %% %11.1f TJ (%.2f %%)' % (tau, U_REL / (2 * tau) / 1e3, ratio, drag / 1e6, 100 * drag / THRUST_END, E_d / 1e12, 100 * E_d / 4612e12))
    log('   (b) The whole load on the ladders of Part D: drag at the release %.0f kN, %.2f %% of the thrust; work in a launch %.2f TJ, %.2f %%.' % (
        Dd['drag_rel'] / 1e3, 100 * Dd['drag_rel'] / THRUST_END, Dd['E_drag'] / 1e12, 100 * Dd['E_drag'] / 4612e12))
    log('   (c) For comparison, attraction on a rail of thin sheets (round 37): 110 to 270 N.')
    log('   The cable\'s bearing (Section 7.4) runs all the time: any drag there is a power that has to be made up for as long as the ring stands.  The sled\'s')
    log('   bearing works for three hours a launch, and its drag is a share of the motor\'s thrust for that time.')
    log()
    log('2. THE LOAD INTO THE CASING (SIM: round 35\'s fine model of the pass at 30 km/s, as round 40 ran it), the craft on %.0f m.' % L_CRAFT)
    fine = {}
    for name, craft_kg, sled_kgm in (('A, attraction both ways', M_SC + A['cases']['W35_15_70']['extra'], A['cases']['W35_15_70']['sled_kgm']), ('D, null-flux ladders alone', M_SC + Dd['extra'], Dd['sled_kgm'])):
        f = r40.fine_pass(craft_kg, L_CRAFT, sled_kgm)
        fine[name] = f
        log('   %-28s mass under the craft %.0f t, the rest of the sled %.0f kg/m: the craft pushes the casing with %.0f MN; kick %.2f m/s on a 12,000 kg/m casing;' % (name, craft_kg / 1e3, sled_kgm, abs(f['f_craft']) / 1e6, abs(f['f_craft']) / U_REL / 12000.0))
        log('   %-28s the compensation tracks pull %.0f kN/m of their 574; the casing\'s planned movement %.1f mm; gap error of the casing\'s own bearing at the craft %.2f mm' % ('', f['pull'] / 1e3, 1e3 * f['plan_gap'], 1e3 * f['at']))
    log()
    log('3. THE TABLE (kilograms on each meter; the craft on %.0f m, 5,000 t, 30 km/s).' % L_CRAFT)
    a15 = A['cases']['W35_15_70']
    bk = 'pitch 0.4 m, 50 mm clear, 1.0 m wide'
    b = B[bk]
    hook_bare = c['mag'] * s['Wbi']
    b_bare = a15['m_bare'] - hook_bare + b['bare_kgm']
    b_extra = (a15['m_zone'] - a15['hook_kgm'] + b['mag_kgm'] - b_bare) * ZONE
    b_loaded = (M_SLED_REST + b_bare) * L_SLED + b_extra + M_SC
    Lb = r40.launch(U_REL, sled_kgm=M_SLED_REST + b_bare, extra_t=b_extra / 1e3, brake=True)
    rows = [
        ('A  attraction both ways', a15['rail_wide'], a15['m_zone'], a15['m_bare'], a15['loaded'], a15['minutes']),
        ('B  sheet below, attraction above', a15['rail_wide'] + b['sheets']['10']['kgm'], a15['m_zone'] - a15['hook_kgm'] + b['mag_kgm'], b_bare, b_loaded, Lb['minutes']),
        ('D  null-flux ladders alone', Dd['designs']['carry']['coil_kgm'] + Dd['designs']['carry']['fin_kgm'], Dd['designs']['carry']['m_mag'], Dd['bare']['m_mag'], Dd['loaded'], Dd['minutes']),
    ]
    log('   %-36s %14s %16s %14s %12s %10s' % ('', 'on the ring', 'under the craft', 'along the rest', 'loaded sled', 'launch'))
    log('   %-36s %14s %16s %14s %12s %10s' % ('', 'kg/m', 'kg/m', 'kg/m', 't', 'min'))
    for r_ in rows:
        log('   %-36s %14.0f %16.0f %14.1f %12.0f %10.1f' % (r_[0], r_[1], r_[2], r_[3], r_[4] / 1e3, r_[5]))
    jsave(dict(sheet=sheet, fine=fine, rows=rows), 'partF.json')
    log.close()


PARTS = dict(CHK=part_chk, L=part_l, A=part_a, B=part_b, D=part_d, C=part_c, E=part_e, F=part_f)      # C and E read Part D's results, F reads all


def main():
    todo = [a.upper() for a in sys.argv[1:]] or list(PARTS)
    for name in todo:
        if name not in PARTS:
            raise SystemExit('no part %s; parts: %s' % (name, ' '.join(PARTS)))
        t0 = time.time()
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            PARTS[name]()
        print('part %s done in %.0f s' % (name, time.time() - t0), flush=True)


if __name__ == '__main__':
    main()
