#!/usr/bin/env python3
"""
Round 45: does the null-flux ladder really hold the sled, and does it survive.
Book: Orbital Ring Engineering, Volume I: Chapters 7 and 10 (a study; no default is changed, the book is not edited).
Run: python tools/round45_ladder_check.py [part ...]
     parts: CHK B A C D E G (default: all of these, in that order; each reads what the ones before it kept)
Parts F and G5 of the brief (the sled's cold; the heaviest spacecraft) are in tools/round45_cold_and_heaviest.py.
Environment: ORBITAL_RING_ALT_KM, ORBITAL_RING_CABLE, ORBITAL_RING_HW_KGM (the ring, through ring_altitude.py)

Brief: Vol_III/Claude_Code_instructions_round45_ladder_verification_2026-12-15.md.
Report: docs/round45_ladder_verification_2026-12.md.  Formulas: docs/round45_derivations_2026-12.md (L1 to L8).
Logs: runs/round45_logs/.

Round 42 Part D sized the ladder with a circuit model: every cell one circuit, the current filling each conductor, an
endless row of magnets, the steady state.  This tool is a second method, written apart from that one:
  the ladder wave by wave     every rail and rung cut into filaments, each with its own current, joined at the rungs'
                              ends; a row of magnets with a front and a tail; solved exactly for a ladder that is the
                              same all along (L1 to L3).  Skin and proximity effects, the sharing of current between
                              strips, and the first and last cells come out of it.
It uses round 42's tool only for the design's dimensions, for the mutual inductance of two straight filaments (m_par),
and to compare against.  Nothing of a launch's thrust or profile is assumed: speeds and loads are read from a run of
lsm_simulation.py through round 40's helpers.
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
import warnings

import numpy as np

import round44_fed_floor as r44

r43 = r44.r43
r42, r40, r37 = r44.r42, r44.r40, r44.r37
LOGS = os.path.join(ROOT, 'runs', 'round45_logs')
os.makedirs(LOGS, exist_ok=True)
MU0, G0 = r43.MU0, r43.G0
M_SC, L_SLED, L_RING = r43.M_SC, r43.L_SLED, r43.L_RING
M_REST, L_CRAFT, ZONE, U_REL, V_ZERO = r43.M_REST, r43.L_CRAFT, r43.ZONE, r43.U_REL, r43.V_ZERO
a_at, series = r43.a_at, r43.series
AL = r42.AL
trapz = getattr(np, 'trapezoid', None) or np.trapz


class Log(r37.Log):
    def __init__(self, name):
        self.path = os.path.join(LOGS, name)
        self.f = open(self.path, 'w', encoding='utf-8')
        self('%s   (tools/round45_ladder_check.py, %s)' % (name, time.strftime('%Y-%m-%d %H:%M')))


def jsave(obj, name):
    json.dump(obj, open(os.path.join(LOGS, name), 'w'), indent=1, default=float)


def jload(name, folder=None):
    return json.load(open(os.path.join(folder or LOGS, name)))


def design():
    """Round 42's carried ladder (Part D, section 3): the design dict and its Track."""
    if 'd' not in _DESIGN:
        _DESIGN['d'] = r42.design(r42.SST_20)
    return _DESIGN['d'], _DESIGN['d']['T']


_DESIGN = {}


# ----------------------------------------------------------------------------------------------------------------------
# THE LADDER WAVE BY WAVE (L1 to L3)
# One wall's ladder lies in the plane y = 0: two rails along x at z = +hc/2 and -hc/2, a rung every `p` joining them.
# Every rail is cut into filaments (y, z, area), every rung into filaments (x offset, y, area).  All the filaments of a
# rail are joined to the rung's end at every rung.
# ----------------------------------------------------------------------------------------------------------------------
def grid(w, h, nw, nh):
    """Centers and areas of nw x nh equal pieces of a w x h rectangle, and the mean radius of one piece."""
    a = (np.arange(nw) + 0.5) / nw * w - w / 2
    b = (np.arange(nh) + 0.5) / nh * h - h / 2
    A, B = np.meshgrid(a, b)
    return A.ravel(), B.ravel(), np.full(A.size, w * h / (nw * nh)), 0.2235 * (w / nw + h / nh)


def rail_section(kind, ac, **kw):
    """A rail's cross-section as filaments: offsets in y (through the wall) and z (along the wall's height), areas (m2),
    the mean radius of a piece, and its outline (thickness through the wall, height).
    'fill'    one filament, the current taken as filling a bar of round 42's shape (its mean radius given)
    'bar'     a solid square bar cut into n x n
    'strips'  ns strips, each t thick (y) and h high (z), laid face to face `gap` apart; each cut into nz pieces along its
              height (and 1 through its thickness, which is thin beside the skin's depth)"""
    if kind == 'fill':
        return np.zeros(1), np.zeros(1), np.array([ac]), kw.get('gmr', 0.2235 * 2 * math.sqrt(ac)), (math.sqrt(ac), math.sqrt(ac))
    if kind == 'bar':
        s = math.sqrt(ac); n = kw.get('n', 6)
        y, z, a, g = grid(s, s, n, n)
        return y, z, a, g, (s, s)
    ns, t = kw['ns'], kw['t']
    h = ac / (ns * t)
    nz = kw.get('nz', 12); gap = kw.get('gap', 0.2e-3)
    ys, zs, aa = [], [], []
    for i in range(ns):
        yc = (i - (ns - 1) / 2.0) * (t + gap)
        zz = (np.arange(nz) + 0.5) / nz * h - h / 2
        ys += [yc] * nz; zs += list(zz); aa += [t * h / nz] * nz
    return np.array(ys), np.array(zs), np.array(aa), 0.2235 * (t + h / nz), (ns * t + (ns - 1) * gap, h)


class Ladder:
    def __init__(self, T, rail=('fill', {}), rung=(1, 1), N=1 << 14, mat=AL, nf=2, rung_gmr=None):
        self.T, self.N, self.mat = T, N, mat
        self.p, self.hc = T.pitch, T.hc
        p, hc = self.p, self.hc
        ry, rz, ra, rg, self.rail_box = rail_section(rail[0], T.ac, **rail[1])
        n1 = ry.size
        # both rails: the upper at +hc/2, the lower at -hc/2
        self.fy = np.concatenate([ry, ry]); self.fz = np.concatenate([rz + hc / 2, rz - hc / 2]); self.fa = np.concatenate([ra, ra])
        self.rail_of = np.concatenate([np.zeros(n1, int), np.ones(n1, int)])
        self.nr = 2 * n1
        gx, gy_, ga, gg = grid(T.bw, T.ar / T.bw, rung[0], rung[1])
        if rung[0] * rung[1] == 1 and rung_gmr is not None:
            gg = rung_gmr
        self.gx, self.gy, self.ga, self.ng = gx, gy_, ga, gx.size
        self.R_rail = mat['rho'] * p / self.fa                   # ohm, one filament over one cell
        self.R_rung = mat['rho'] * hc / self.ga
        m = np.arange(1, N // 2)
        self.m = m
        self.th = 2 * math.pi * m / N
        self.k = self.th / p
        # mutual inductances between filaments, summed over the cells with their phase
        self.Mr = self._mhat(self.fy[:, None] - self.fy[None, :], self.fz[:, None] - self.fz[None, :], rg, along='x')
        self.Mg = self._mhat(self.gx[:, None] - self.gx[None, :], self.gy[:, None] - self.gy[None, :], gg, along='z')
        self.nf = nf
        self._src = {}

    def _mhat(self, du, dv, gmr, along):
        """For every pair of filaments: the sum over the cells d of their mutual inductance times exp(-i theta d), for
        every wave.  along 'x': rail pieces, each p long, their axes hypot(du, dv) apart, d cells along.  along 'z': rung
        pieces, each hc long, side by side, d cells and du apart along the track and dv apart through the wall."""
        N, p, hc = self.N, self.p, self.hc
        n = du.shape[0]
        out = np.zeros((self.m.size, n, n), dtype=complex)
        d = np.arange(-(N // 2), N // 2)
        key = {}
        for i in range(n):
            for j in range(n):
                kk = (round(float(du[i, j]), 9), round(float(dv[i, j]), 9))
                if kk in key:
                    out[:, i, j] = key[kk]; continue
                if along == 'x':
                    rho = max(math.hypot(du[i, j], dv[i, j]), gmr)
                    M = r42.m_par(0.0, p, d * p, d * p + p, rho)
                else:
                    dist = np.sqrt((d * p + du[i, j]) ** 2 + dv[i, j] ** 2)
                    dist = np.maximum(dist, gmr)
                    M = r42.m_par(0.0, hc, 0.0, hc, dist)
                F = np.fft.fft(np.fft.ifftshift(M))[self.m]       # cells beyond the window are left out: they matter only to waves as long as the window
                key[kk] = F
                out[:, i, j] = F
        return out

    def source(self, z, n_poles, both=True, single=False, dgy=0.0):
        """The magnets' flux through every filament piece, as waves, for a row of n_poles magnets at the height z above
        the ladder's middle line.  Returns (rail, rung): complex arrays (waves, filaments) for unit time factor.
        single: magnets with one winding each (not split), for the check against the Inductrack."""
        key = (round(z, 6), n_poles, both, single, round(dgy, 6))
        if key in self._src:
            return self._src[key]
        T, N, p, hc = self.T, self.N, self.p, self.hc
        j = np.arange(-(N // 2), N // 2)
        x0 = j * p
        offs = (np.arange(self.nf) + 0.5) / self.nf - 0.5
        parts = [(1.0, 0.0, T.hm)] if single else T.parts
        faces = (T.gy + dgy, -T.gy - dgy) if both else (T.gy + dgy,)
        Fr = np.zeros((self.nr, N)); Fg = np.zeros((self.ng, N))
        use = np.abs(x0) < T.lm / 2 + 12.0                           # beyond this a magnet's flux in a cell is nothing
        xs = x0[use]
        for yf in faces:
            for ps, pz, ph in parts:
                for oy in offs:
                    for oz in offs:
                        hl = T.lm / 2 + oz * T.wm; hh = ph / 2 + oz * T.wm
                        ym = yf + (oy * T.wmy if yf > 0 else -oy * T.wmy)
                        zb, zt = z + pz - hh, z + pz + hh
                        w = ps / self.nf ** 2
                        for a in range(self.nr):
                            db = math.hypot(self.fz[a] - zb, self.fy[a] - ym); dt_ = math.hypot(self.fz[a] - zt, self.fy[a] - ym)
                            Fr[a, use] += w * (r42.m_par(xs, xs + p, -hl, hl, db) - r42.m_par(xs, xs + p, -hl, hl, dt_))
                        for b in range(self.ng):
                            dp = np.sqrt((xs + self.gx[b] - hl) ** 2 + (self.gy[b] - ym) ** 2)
                            dm = np.sqrt((xs + self.gx[b] + hl) ** 2 + (self.gy[b] - ym) ** 2)
                            Fg[b, use] += -w * (r42.m_par(-hc / 2, hc / 2, zb, zt, dp) - r42.m_par(-hc / 2, hc / 2, zb, zt, dm))
        Fr *= T.NI; Fg *= T.NI
        sr = np.fft.fft(np.fft.ifftshift(Fr, axes=1), axis=1)[:, self.m].T / N
        sg = np.fft.fft(np.fft.ifftshift(Fg, axes=1), axis=1)[:, self.m].T / N
        q = np.arange(n_poles)
        train = np.sum(((-1.0) ** q)[None, :] * np.exp(-1j * self.th[:, None] * q[None, :] * (T.tau / p)), axis=1)
        self._src[key] = (sr * train[:, None], sg * train[:, None])
        return self._src[key]

    def solve(self, v, z, n_poles=40, both=True, single=False, dz=1e-3):
        """A row of n_poles magnets passes at the speed v, the magnets z above the ladder's middle line.  Returns the
        force on the magnets toward the middle line and the drag (N, for this one wall and the whole row), the heat (W),
        the currents, and the heat left in each filament by the whole pass (J/m3)."""
        N, p = self.N, self.p
        nr, ng = self.nr, self.ng
        n = nr + ng + 2
        w = self.k * v
        sr, sg = self.source(z, n_poles, both, single)
        ar = np.arange(nr); ag = np.arange(ng)
        up = self.rail_of == 0
        u = np.zeros((self.m.size, n), dtype=complex)
        for c0 in range(0, self.m.size, 256):                                  # the waves a few hundred at a time
            sl = slice(c0, min(c0 + 256, self.m.size))
            th, ww = self.th[sl], w[sl]
            A = np.zeros((th.size, n, n), dtype=complex)
            rhs = np.zeros((th.size, n), dtype=complex)
            A[:, :nr, :nr] = -1j * ww[:, None, None] * self.Mr[sl]
            A[:, ar, ar] += self.R_rail[None, :]
            e_p = np.exp(1j * th); e_m = np.exp(-1j * th)
            for a in range(nr):
                A[:, a, nr + ng + self.rail_of[a]] = -(1 - e_p)
            A[:, nr:nr + ng, nr:nr + ng] = -1j * ww[:, None, None] * self.Mg[sl]
            A[:, nr + ag, nr + ag] += self.R_rung[None, :]
            A[:, nr:nr + ng, nr + ng] = -1.0
            A[:, nr:nr + ng, nr + ng + 1] = 1.0
            A[:, nr + ng, :nr] = np.where(up[None, :], (e_m - 1)[:, None], 0.0)
            A[:, nr + ng, nr:nr + ng] = -1.0
            A[:, nr + ng + 1, :nr] = np.where(~up[None, :], (e_m - 1)[:, None], 0.0)
            A[:, nr + ng + 1, nr:nr + ng] = 1.0
            rhs[:, :nr] = 1j * ww[:, None] * sr[sl]
            rhs[:, nr:nr + ng] = 1j * ww[:, None] * sg[sl]
            u[sl] = np.linalg.solve(A, rhs[:, :, None])[:, :, 0]
        Ir, Ig = u[:, :nr], u[:, nr:nr + ng]
        # forces on the row of magnets: the sum over the pieces of current x the change of the magnets' flux in the piece
        srp, sgp = self.source(z + dz, n_poles, both, single)
        srm, sgm = self.source(z - dz, n_poles, both, single)
        dzr, dzg = (srp - srm) / (2 * dz), (sgp - sgm) / (2 * dz)
        Fz = 2 * N * float(np.sum((Ir * np.conj(dzr)).real) + np.sum((Ig * np.conj(dzg)).real))
        Fy = 0.0
        if not both:                                                            # magnets on one face only: the force on them away from the ladder
            syp, sgyp = self.source(z, n_poles, both, single, dz); sym, sgym = self.source(z, n_poles, both, single, -dz)
            Fy = 2 * N * float(np.sum((Ir * np.conj((syp - sym) / (2 * dz))).real) + np.sum((Ig * np.conj((sgyp - sgym) / (2 * dz))).real))
        Fx = 2 * N * float(np.sum((Ir * np.conj(-1j * self.k[:, None] * sr)).real) + np.sum((Ig * np.conj(-1j * self.k[:, None] * sg)).real))
        heat_r = 2 * N * np.sum(np.abs(Ir) ** 2, axis=0) * self.R_rail          # W in each rail filament, all cells
        heat_g = 2 * N * np.sum(np.abs(Ig) ** 2, axis=0) * self.R_rung
        P = float(heat_r.sum() + heat_g.sum())
        # the currents in real space, under the row
        Il = np.zeros(N, dtype=complex); Iu = np.zeros(N, dtype=complex); It = np.zeros(N, dtype=complex)
        Il[self.m] = Ir[:, ~up].sum(axis=1); Iu[self.m] = Ir[:, up].sum(axis=1); It[self.m] = Ig.sum(axis=1)
        il = 2 * np.fft.ifft(Il).real * N; iu = 2 * np.fft.ifft(Iu).real * N; it = 2 * np.fft.ifft(It).real * N
        L_row = n_poles * self.T.tau
        cells = int(round(L_row / p))
        j0 = int(round(-self.T.tau / 2 / p))                                   # the first magnet is centered at x = 0
        idx = (np.arange(cells) + j0) % N
        # the heat a pass leaves in each filament at one place: rho J^2 summed over the time of the pass (J/m3)
        e_r = heat_r * (p / v) / (self.fa * p) if v > 0 else heat_r * 0     # J/m3: (J in one cell's piece over the pass) / (its volume)
        e_g = heat_g * (p / v) / (self.ga * self.hc) if v > 0 else heat_g * 0
        return dict(Fz=-Fz, Fy=Fy, Fx=Fx, P=P, drag=P / v if v > 0 else 0.0, L_row=L_row, I_rail=float(np.sqrt(np.mean(il[idx] ** 2))), I_rail_up=float(np.sqrt(np.mean(iu[idx] ** 2))),
                    I_rung=float(np.sqrt(np.mean(it[idx] ** 2))), I_rail_max=float(np.abs(il[idx]).max()), I_rung_max=float(np.abs(it[idx]).max()),
                    e_rail=e_r, e_rung=e_g, il=il[idx], it=it[idx], share=np.sqrt(heat_r / self.R_rail), cells=cells)


PARTS = {}


# ----------------------------------------------------------------------------------------------------------------------
# PART B: the force by the second method
# ----------------------------------------------------------------------------------------------------------------------
SPEEDS = (100.0, 1000.0, 6988.0, 15800.0, 25000.0, 30000.0)
STRAND_FORMULA = 'pi^2 / (6 rho) x (B d f)^2'      # W/m3 in a strand d across a field of peak B at the frequency f (Sumption et al. 2005, Eq. 12)


def fill_ladder(T, N=1 << 14):
    """The ladder with the current taken as filling each conductor (what round 42 takes), by this round's method."""
    return Ladder(T, rail=('fill', {'gmr': T.gmd}), rung=(1, 1), N=N, rung_gmr=T.gmd)


def field_rms(T, z):
    """The magnets' field at the ladder's plane at the height z above its middle line, magnets level: the root of the
    mean square along a pole pitch of the part across the conductors (T), and its peak."""
    B, By = r43.field_on_ladder(T, z)
    return float(math.sqrt((B ** 2).mean())), float(B.max())


def strand_heat(T, d_strand, v, mat=AL):
    """Heat by eddy currents inside the strands of a rail and of a rung (W/m3, mean over a pole pitch), for strands
    d_strand across, with no load current (FORMULA L4)."""
    f = v / (2 * T.tau)
    out = []
    for z in (T.hc / 2, 0.0, T.hc / 4):
        rms, pk = field_rms(T, z)
        out.append(math.pi ** 2 / (6 * mat['rho']) * (math.sqrt(2) * rms * d_strand * f) ** 2)
    return out[0], 0.5 * (out[1] + out[2]) * 0.5 + 0.5 * out[0]       # rail; rung (its ends lie at the rails, its middle on the middle line)


def offset_for(Lf, v, load_wall, n_poles=20):
    """The offset at which this wall's ladder pushes back with load_wall (N for each meter under the magnets)."""
    lo, hi = 0.0, 0.074
    if Lf.solve(v, hi, n_poles)['Fz'] / (n_poles * Lf.T.tau) < load_wall:
        return None
    for _ in range(30):
        mid = 0.5 * (lo + hi)
        if Lf.solve(v, mid, n_poles)['Fz'] / (n_poles * Lf.T.tau) < load_wall:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def part_chk():
    log = Log('partCHK_checks.txt')
    d, T = design()
    log('Checks of this round\'s method (the ladder wave by wave, every rail and rung a set of filaments joined at the rungs\' ends, a row of magnets with a')
    log('front and a tail) before it is used.  SIM against FORMULA and against round 42.')
    log()
    Lf = fill_ladder(T, 1 << 13)
    log('1. AGAINST ROUND 42\'S CIRCUIT MODEL, in the case the two share: the current filling each conductor.  One wall, N for each meter under the magnets.')
    log('   %10s %8s | %12s %12s %10s | %12s %12s %10s | %12s %12s' % ('speed', 'offset', 'push, new', 'round 42', 'ratio', 'drag, new', 'round 42', 'ratio', 'rail A, new', 'round 42'))
    chk = {}
    for v in (30e3, 1000.0, 100.0):
        for z in (0.025, 0.050, 0.075, 0.100, 0.125):
            o = Lf.solve(v, z, n_poles=40); r = T.solve(v, z)
            L_ = o['L_row']
            chk['%g|%g' % (v, z)] = dict(new=o['Fz'] / L_, old=r['lift'], dnew=o['drag'] / L_, dold=r['drag'], I=o['I_rail'], Iold=r['I'], Ig=o['I_rung'], Igold=r['I_rung'])
            log('   %7.0f m/s %5.0f mm | %12.0f %12.0f %10.3f | %12.1f %12.1f %10.3f | %12.0f %12.0f' % (v, z * 1e3, o['Fz'] / L_, r['lift'], o['Fz'] / L_ / r['lift'], o['drag'] / L_, r['drag'], o['drag'] / L_ / r['drag'], o['I_rail'], r['I']))
    log('   Round 42\'s model is an endless row in the steady state; this one is a row of 40 magnets with its two ends.')
    log()
    o = Lf.solve(30e3, d['z_eq'], n_poles=40)
    log('2. ENERGY.  The drag on the magnets (from the forces) times the speed, against the heat in the ladder (from the currents): %.6g W against %.6g W.' % (-o['Fx'] * 30e3, o['P']))
    log()
    log('3. CONVERGENCE, at 30 km/s and the release offset (push, N/m, one wall):')
    base = o['Fz'] / o['L_row']
    for N in (1 << 11, 1 << 12, 1 << 13, 1 << 14):
        L_ = fill_ladder(T, N); o2 = L_.solve(30e3, d['z_eq'], n_poles=20)
        log('   window of %6d cells (%5.0f m), 20 magnets: %.0f' % (N, N * T.pitch, o2['Fz'] / o2['L_row']))
    for npol in (4, 8, 20, 40, 80):
        o2 = Lf.solve(30e3, d['z_eq'], n_poles=npol)
        log('   %3d magnets in the row: %.0f N/m; at 100 m/s: %.0f' % (npol, o2['Fz'] / o2['L_row'], Lf.solve(100.0, d['z_eq'], n_poles=npol)['Fz'] / (npol * T.tau)))
    L4 = Ladder(T, rail=('fill', {'gmr': T.gmd}), rung=(1, 1), N=1 << 13, rung_gmr=T.gmd, nf=4)
    o4 = L4.solve(30e3, d['z_eq'], n_poles=40)
    log('   the magnets\' windings as 4 x 4 filaments in place of 2 x 2: %.0f against %.0f' % (o4['Fz'] / o4['L_row'], base))
    log('   There is no time step: the ladder is the same all along and its equations are linear, so each wave of the pattern is solved exactly.')
    log()
    # the Inductrack: a plain ladder under magnets of one winding each
    log('4. AGAINST THE INDUCTRACK\'S FORMULAS (Post and Ryutov 2000), a plain ladder with magnets of one winding each (not split) on ONE face of it, level with its')
    log('   middle line; the lift is the force on the magnets away from the ladder.  Their result: lift over drag = omega L / R for the wave\'s frequency omega, and the lift rises as 1 / (1 + (R / omega L)^2).')
    k1 = math.pi / T.tau
    mi = int(np.argmin(abs(Lf.k - k1)))
    Le = float((Lf.Mr[mi, 1, 1] + Lf.Mr[mi, 0, 0] - Lf.Mr[mi, 0, 1] - Lf.Mr[mi, 1, 0]).real) + 2 * (1 - math.cos(Lf.th[mi])) * float(Lf.Mg[mi, 0, 0].real)
    Re = float(Lf.R_rail.sum()) + 2 * (1 - math.cos(Lf.th[mi])) * float(Lf.R_rung[0])
    ind = {}
    f_inf = Lf.solve(3e5, 0.0, n_poles=40, both=False, single=True)['Fy']
    for v in (10.0, 30.0, 100.0, 300.0, 3000.0):
        o = Lf.solve(v, 0.0, n_poles=40, both=False, single=True)
        wLR = k1 * v * Le / Re
        ind[v] = dict(ratio=o['Fy'] / o['drag'] if o['drag'] else 0, wLR=wLR, rise=o['Fy'] / f_inf, form=1 / (1 + 1 / wLR ** 2))
        log('   %6.0f m/s: lift over drag %9.3f, omega L / R for the first wave %9.3f (%.2f times); lift over its high-speed value %.4f, formula %.4f' % (v, o['Fy'] / o['drag'], wLR, o['Fy'] / o['drag'] / wLR, o['Fy'] / f_inf, 1 / (1 + 1 / wLR ** 2)))
    s0 = Lf.source(0.0, 40, False, True, 0.0); sp_ = Lf.source(0.0, 40, False, True, 1e-3); sm_ = Lf.source(0.0, 40, False, True, -1e-3)
    fall = [abs((sp_[q][mi, 0] - sm_[q][mi, 0]) / 2e-3) / abs(s0[q][mi, 0]) / k1 for q in (0, 1)]
    log('   (L and R are this model\'s own for the first wave: %.3g H and %.3g ohm for a cell.)  The lift over the drag goes with the speed as the formula' % (Le, Re))
    log('   has it, and stands at the same 2.5 times omega L / R at every speed.  The formula is for magnets that are wide beside the pole pitch, whose')
    log('   field falls off across the gap as exp(-k x gap), so that the flux changes as fast with the gap as it does along the track.  These magnets are')
    log('   0.5 m high with a pole every 2 m.  Their flux falls off with the gap %.1f times as fast as that in a rail and %.1f times in a rung (from the' % (fall[0], fall[1]))
    log('   model\'s own flux), and the run\'s 2.5 lies between the two.  The rise of the lift with speed follows the formula to a few percent above 100 m/s.')
    log()
    # the eddy currents inside a thin strip
    rho = AL['rho']
    rms, pk = field_rms(T, T.hc / 2)
    log('5. EDDY CURRENTS INSIDE A CONDUCTOR.  One strip by itself where a rail lies, 1 mm thick, with no load (magnets on the middle line), the rungs taken')
    log('   out.  The magnets\' field there is %.2f T as a root mean square along a pole pitch (%.2f T at its peak), and alternates at 7.5 kHz at 30 km/s.' % (rms, pk))
    for tz in (0.5e-3, 1e-3, 2e-3):
        Tt = r42.Track.__new__(r42.Track); Tt.__dict__.update(T.__dict__); Tt.ac = 1e-3 * tz
        L_ = Ladder(Tt, rail=('strips', {'ns': 1, 't': 1e-3, 'nz': 16}), rung=(1, 1), N=1 << 11)
        L_.R_rung[:] = 1e3
        o = L_.solve(30e3, 0.0, n_poles=8)
        pv = o['P'] / (2 * 1e-3 * tz * o['L_row'])
        form = math.pi ** 2 / (6 * rho) * (math.sqrt(2) * rms * tz * 7500.0) ** 2
        log('   strip %.1f mm high: the run %.3g W/m3; the formula %s %.3g W/m3 (%.2f)' % (tz * 1e3, pv, STRAND_FORMULA, form, pv / form))
    log('   The formula is for a strip far thinner than the skin\'s depth (0.98 mm here) in a field across one face; the run has both parts of the field.')
    jsave(dict(r42=chk, inductrack={str(k_): v for k_, v in ind.items()}, Le=Le, Re=Re), 'partCHK.json')
    log.close()


def part_b():
    log = Log('partB_force.txt')
    d, T = design()
    D = series()
    aR = a_at(U_REL)
    m_all = M_SC / L_CRAFT + M_REST + d['m_mag']
    o42 = T.solve(U_REL, d['z_eq'])
    tauc = o42['Le'] / T.R_at(2 * math.pi * d['f1'], math.pi * T.pitch / T.tau)
    log('Part B.  The ladder\'s force by a second method (SIM, L1 to L3).  Round 42 Part D\'s design: two walls, each with a ladder of two aluminium rails')
    log('(500 mm2 each, %.0f mm apart) and a rung (50 mm2) every %.0f mm; on the sled, split magnets on both faces of each wall, %.2f MA-turns, a pole every %.0f m,' % (T.hc * 1e3, T.pitch * 1e3, T.NI / 1e6, T.tau))
    log('%.0f mm from the magnets\' middle plane to the ladder\'s.  The load at the release is %.0f kN on each meter, %.0f kN for each wall.' % (T.gy * 1e3, d['load'] / 1e3, d['load'] / 2e3))
    log()
    # ---- item 4: against round 42
    Lf = fill_ladder(T, 1 << 13)
    Lb = Ladder(T, rail=('bar', {'n': 6}), rung=(3, 3), N=1 << 11)
    log('1. AGAINST ROUND 42 at 30 km/s, both walls, kN on each meter under the spacecraft\'s magnets.  "Filled": the current fills each conductor, as round')
    log('   42 takes it.  "Solid bars": each rail a solid square bar of 22 mm and each rung a solid bar of 7 mm, cut into pieces so that the current finds')
    log('   its own place in them.')
    log('   %10s | %12s %12s %12s | %12s %12s %12s' % ('offset', 'round 42', 'filled', 'solid bars', 'rail kA r42', 'filled', 'solid bars'))
    t1 = {}
    for z in (0.025, 0.050, 0.075, 0.100, 0.125):
        r = T.solve(U_REL, z); a = Lf.solve(U_REL, z, 40); b = Lb.solve(U_REL, z, 8)
        t1[z] = dict(r42=2 * r['lift'], fill=2 * a['Fz'] / a['L_row'], bar=2 * b['Fz'] / b['L_row'], I42=r['I'], If=a['I_rail'], Ib=b['I_rail'], d42=2 * r['drag'], df=2 * a['drag'] / a['L_row'], db=2 * b['drag'] / b['L_row'])
        log('   %7.0f mm | %12.0f %12.0f %12.0f | %12.0f %12.0f %12.0f' % (z * 1e3, 2 * r['lift'] / 1e3, 2 * a['Fz'] / a['L_row'] / 1e3, 2 * b['Fz'] / b['L_row'] / 1e3, r['I'] / 1e3, a['I_rail'] / 1e3, b['I_rail'] / 1e3))
    zq = offset_for(Lf, U_REL, d['load'] / 2, 40)
    a = Lf.solve(U_REL, zq, 40)
    pk = max(t1[z]['fill'] for z in t1)
    log('   The offset at the release: %.1f mm by this method, %.1f mm by round 42.  The most the ladders push: %.0f kN/m at 75 mm against round 42\'s %.0f.  The' % (zq * 1e3, d['z_eq'] * 1e3, pk / 1e3, d['L_peak'] / 1e3))
    log('   margin: %.2f.  Drag at the release, filled: %.0f N on each meter (round 42: %.0f).  Rail %.0f kA and rung %.1f kA (round 42: %.0f and %.1f).' % (
        pk / d['load'], 2 * a['drag'] / a['L_row'], d['drag'], a['I_rail'] / 1e3, a['I_rung'] / 1e3, o42['I'] / 1e3, o42['I_rung'] / 1e3))
    log('   So with the current filling the conductors, round 42\'s force stands to a part in a thousand.  The solid bars push HARDER, because the current')
    log('   moves to the bar\'s skin and the cell\'s inductance falls.  What they cost is in item 3.')
    log()
    log('   DOES THE FORCE HOLD TO 30 KM/S, AND WHY.  A cell\'s current dies away in %.1f ms (its inductance over its resistance).  A pole of the magnets' % (tauc * 1e3))
    log('   passes in %.3f ms at 30 km/s.  So the cell has no time to lose its current between one pole and the next: it carries the current that keeps the' % (T.tau / U_REL * 1e3))
    log('   magnets\' flux out, whatever the speed, and the push depends on where the magnets are and not on how fast they go.  The product of the wave\'s')
    log('   frequency and that time is %.0f at 30 km/s and %.1f at 100 m/s; the push is within 1 %% of its full value from about %.0f m/s.' % (math.pi * U_REL / T.tau * tauc, math.pi * 100 / T.tau * tauc, 10.0 / (math.pi / T.tau * tauc)))
    log()
    # ---- item 1: the six speeds, the whole row
    Lw = fill_ladder(T, 1 << 15)
    log('2. THE SPACECRAFT\'S 240 M OF MAGNETS AS A ROW WITH A FRONT AND A TAIL, each speed at its own load (the current filling the conductors).')
    log('   %10s %10s | %10s %12s %12s | %10s %10s %10s | %22s' % ('speed m/s', 'load kN/m', 'offset mm', 'drag N/m', 'of thrust', 'rail kA', 'rung kA', 'r42 mm', 'first and last pole'))
    t2 = {}
    for v in SPEEDS:
        load = m_all * abs(a_at(v))
        if load < 2e3:
            o = Lw.solve(v, 0.0, 120)
            log('   %10.0f %10.0f | %10.1f %12.1f %12s | %10.1f %10.1f %10s | no load: the ladders carry no current' % (v, load / 1e3, 0.0, 2 * o['drag'] / o['L_row'], '', o['I_rail'] / 1e3, o['I_rung'] / 1e3, ''))
            t2[v] = dict(load=load, z=0.0, drag=2 * o['drag'] / o['L_row'])
            continue
        z = offset_for(Lf, v, load / 2, 40)
        o = Lw.solve(v, z, 120)
        thrust = float(np.interp(v, D['v'], D['F']))
        cells = int(round(T.tau / T.pitch))
        il = o['il']
        first = float(np.sqrt(np.mean(il[:cells] ** 2))); mid = float(np.sqrt(np.mean(il[40 * cells:80 * cells] ** 2))); last = float(np.sqrt(np.mean(il[-cells:] ** 2)))
        try:
            z42 = r42.at_load(T, 2, v, load, np.linspace(0.0005, 0.075, 150))[0]['z']
        except Exception:
            z42 = float('nan')
        t2[v] = dict(load=load, z=z, drag=2 * o['drag'], I=o['I_rail'], Ig=o['I_rung'], first=first / mid, last=last / mid, share=2 * o['drag'] / thrust, Fz=2 * o['Fz'] / o['L_row'], z42=z42)
        log('   %10.0f %10.0f | %10.1f %12.1f %11.2f %% | %10.1f %10.1f %10.1f | %.2f and %.2f of the middle\'s current' % (v, load / 1e3, z * 1e3, 2 * o['drag'] / o['L_row'], 100 * 2 * o['drag'] / thrust, o['I_rail'] / 1e3, o['I_rung'] / 1e3,
                                                                                                           z42 * 1e3, first / mid, last / mid))
    log('   (below the orbital velocity the magnets ride on the Earth\'s side of the middle line and above it on the outer side; "of thrust": the drag on the')
    log('   whole row over the motor\'s thrust at that speed.)  The row\'s two ends change the push on the whole 240 m by %.2f %% at 30 km/s.' % (100 * abs(t2[30000.0]['Fz'] / d['load'] - 1)))
    R = rest_of_sled()
    log('   THE REST OF THE SLED, which round 42\'s drag and heat left out.  The other %.0f m of sled ride on the same ladders, on magnets of %.2f MA-turns' % (R['length'], R['NI'] / 1e6))
    log('   that carry the sled\'s own %.0f kN on a meter at the release.  By this method: offset %.1f mm, rail %.1f kA, drag %.2f N on a meter, %.0f kN on the' % (R['load'] / 1e3, R['z'] * 1e3, R['I'] / 1e3, R['drag'], R['drag'] * R['length'] / 1e3))
    log('   whole length.  That is %.2f of the drag under the spacecraft (%.2f at 15.8 km/s).  The ladder\'s drag at the release is then %.0f kN in all, %.2f %% of' % (
        R['share_rel'], R['share_158'], (t2[30000.0]['drag'] + R['drag'] * R['length']) / 1e3, 100 * (t2[30000.0]['drag'] + R['drag'] * R['length']) / r42.THRUST_END))
    log('   the thrust, before the strands\' own eddy currents (item 3).  The heat it leaves is in Part C.')
    log()
    # ---- item 5: the conductors as they can be built
    log('3. THE CONDUCTORS AS THEY CAN BE BUILT.  Round 42 took "strips thin enough for the current to fill them".  At 30 km/s the magnets\' field at a rail')
    rms, pkB = field_rms(T, T.hc / 2)
    log('   alternates at 7.5 kHz with %.1f T at its peak.  Any piece of metal more than a fraction of a millimeter across carries eddy currents of its own' % pkB)
    log('   in such a field, load or no load.  One pass of the spacecraft at 30 km/s, both walls:')
    log('   %-46s | %10s %12s %12s | %14s %16s' % ('rails and rungs', 'push kN/m', 'drag N/m', 'of thrust', 'mean warms K', 'hottest piece K'))
    thrust = float(np.interp(U_REL, D['v'], D['F']))
    built = {}
    kgm = T.kgm
    cases = [('filled (round 42)', ('fill', {'gmr': T.gmd}), (1, 1), 1 << 12, 12),
             ('solid bars, cut 4 x 4', ('bar', {'n': 4}), (2, 2), 1 << 11, 8),
             ('solid bars, cut 6 x 6', ('bar', {'n': 6}), (3, 3), 1 << 11, 8),
             ('solid bars, cut 8 x 8', ('bar', {'n': 8}), (3, 3), 1 << 11, 8),
             ('5 strips 1 mm x 100 mm, flat to the wall', ('strips', {'ns': 5, 't': 1e-3, 'nz': 12}), (3, 3), 1 << 11, 8),
             ('20 strips 1 mm x 25 mm, edge on to the wall', ('strips', {'ns': 20, 't': 1e-3, 'nz': 4}), (3, 3), 1 << 11, 8)]
    for name, rail, rung, N, npol in cases:
        L_ = Ladder(T, rail=rail, rung=rung, N=N, rung_gmr=(T.gmd if rung == (1, 1) else None))
        o = L_.solve(U_REL, d['z_eq'], npol); o0 = L_.solve(U_REL, 0.0, npol)
        k_ = ZONE / o['L_row'] / (AL['dens'] * AL['c'])
        mean = o['P'] / U_REL * ZONE / o['L_row'] / (kgm * AL['c'])
        hot = max(o['e_rail'].max(), o['e_rung'].max()) * k_
        built[name] = dict(push=2 * o['Fz'] / o['L_row'], drag=2 * o['drag'] / o['L_row'], drag0=2 * o0['drag'] / o0['L_row'], mean=mean, hot=hot, share=2 * o['drag'] * ZONE / o['L_row'] / thrust)
        log('   %-46s | %10.0f %12.0f %11.1f %% | %14.0f %16.0f   (with no load: %.0f N/m)' % (name, 2 * o['Fz'] / o['L_row'] / 1e3, 2 * o['drag'] / o['L_row'], 100 * built[name]['share'], mean, hot if 'filled' not in name else mean,
                                                                                      2 * o0['drag'] / o0['L_row']))
    log('   (the solid bars\' drag is still rising with the number of pieces: the skin there is 1 mm deep and the pieces are 3 to 6 mm.  The figures are too')
    log('   low, not too high.  Hundreds of kelvin in one pass is past what the metal, its potting or the wall can take.)')
    log('   So neither solid bars nor strips will do.  Strips do not share the current: it crowds to their edges, and the field drives eddy currents')
    log('   across their faces.  The conductor has to be fine in BOTH directions across its length and its strands have to change places along it, so that')
    log('   each carries its share: a transposed cable of fine insulated strands (Litz wire).  Then the current fills it, which is round 42\'s case, and')
    log('   what is left is the eddy heat inside each strand (FORMULA L4, %s):' % STRAND_FORMULA)
    log('   %12s | %14s %14s | %16s %16s | %14s' % ('strand', 'rail W/m3', 'rung W/m3', 'adds drag N/m', 'rail warms K', 'strands in a rail'))
    fil = built['filled (round 42)']
    strands = {}
    for ds in (1e-3, 0.5e-3, 0.2e-3, 0.1e-3, 0.05e-3):
        pr, pg = strand_heat(T, ds, U_REL)
        vol_r = 2 * T.ac; vol_g = T.ar * T.hc / T.pitch                    # m3 of metal on a meter of one wall
        drag = 2 * (pr * vol_r + pg * vol_g) / U_REL                       # both walls, N for each meter under the magnets
        warm = pr * (ZONE / U_REL) / (AL['dens'] * AL['c'])
        strands[ds] = dict(pr=pr, pg=pg, drag=drag, warm=warm, n=T.ac / (math.pi / 4 * ds ** 2))
        log('   %9.2f mm | %14.3g %14.3g | %16.0f %16.1f | %14.0f' % (ds * 1e3, pr, pg, drag, warm, T.ac / (math.pi / 4 * ds ** 2)))
    log('   (the filled ladder by itself: drag %.0f N/m and %.0f K for a pass.)  With strands of 0.1 mm the ladder is round 42\'s again, with about %.0f %%' % (fil['drag'], fil['mean'], 100 * strands[0.1e-3]['drag'] / fil['drag']))
    log('   more drag.  A cable of such strands is about half metal, so a rail of 500 mm2 of aluminium is a cable of about 1,000 mm2.')
    log('   HOW A RUNG MEETS A RAIL.  Every strand of the rung has to reach the rail\'s strands.  Where the strands are pressed or welded into one solid')
    log('   lug, the lug is a solid piece in the alternating field again.  A lug 7 mm across heats as the 7 mm solid rung of the table does.  This joint,')
    log('   80 of them on each meter of each rail, is NOT DESIGNED here and is the first thing a test would have to show.')
    log()
    log('4. JOINTS IN THE RAILS (FORMULA; not in the run, which takes the ladder as the same all along).  A rail carries %.0f kA (root mean square) along the' % (o42['I'] / 1e3))
    log('   track under each pole, and a rung %.1f kA.  Where a rail is cut, that current cannot cross.  It turns into the last rung before the cut, which' % (o42['I_rung'] / 1e3))
    log('   then carries %.0f times what it is sized for, and the cell across the cut is lost to the push.  So a rail is never simply cut: at an expansion' % (o42['I'] / o42['I_rung']))
    log('   joint or a section\'s end the two rail ends are tied by a flexible length of the same cable, of the rail\'s full section, which lets the rail')
    log('   lengthen (Part C item 4) and carries the whole current.  The magnets see a cell that is a little longer there.  A section that is open')
    log('   altogether is in Part E.')
    jsave(dict(t1={str(k_): v for k_, v in t1.items()}, zq=zq, peak=pk, margin=pk / d['load'], t2={str(k_): v for k_, v in t2.items()}, built=built, strands={str(k_): v for k_, v in strands.items()}, tauc=tauc), 'partB.json')
    log.close()


PARTS.update(CHK=part_chk, B=part_b)


# ----------------------------------------------------------------------------------------------------------------------
# Looked-up figures (runs/round45_logs/lookup_materials.md; the report cites each)
# ----------------------------------------------------------------------------------------------------------------------
CF_TENS, CF_COMP, CF_E = 2550e6, 1470e6, 135e9        # Pa: one-way carbon fibre and epoxy along the fibre (Toray T700S data sheet)
CF_SIG = (3.0e4, 3.5, 0.8)                            # S/m: a one-way carbon laminate along the fibres, across them in the sheet, and through it (Chen et al. 2024)
GL_TENS, GL_E = 1100e6, 44e9                          # Pa: one-way E-glass and epoxy at room temperature (Reed and McColskey 1994, UNVERIFIED scan; Samborsky et al. 2012 have 1,240 MPa and 44.6 GPa, a maker's table 1,000 and 40)
GL_SHARE = 0.25                                       # glass laminates are used at 20 to 30 % of their strength (Kasen 1980)
GL_DENS = 1900.0                                      # kg/m3: one-way E-glass and epoxy, 60 % fibre (Performance Composites' table, which also has 40 GPa and 1,000 MPa)
AD_STATIC, AD_HOT, AD_FAT = 38e6, 24e6, 10.3e6        # Pa: a film adhesive's lap shear at 24 C and at 82 C, and what it stood for 1e7 cycles (3M AF 163-2 data sheet, metal to metal)
AD_TG = 108.0                                         # C, that adhesive's glass transition, dry
EP_TG = ((146.0, 131.0), (200.0, 154.0, 121.0))        # C: glass transition dry and wet of a 120 C cure resin (Toray 2510) and of a 180 C cure resin, with the temperature it is made to work up to (Hexcel 8552)
AL_YIELD, AL_UTS = 172e6, 200e6                       # Pa: 6101-T6 at the least (Aluminum Association)
AL_CTE, AL_E, AL61_FAT = 23.6e-6, 70e9, 96.5e6        # /K and Pa: expansion of 6061-T6 (68 to 212 F) and its fatigue strength at 5e8 reversed cycles (ASM data sheet); modulus of 1350, 70 to 80 GPa (AZoM)
GL_FAT = ((1369e6, 1573e6, -0.072), (995e6, 1259e6, -0.088))   # Pa, Pa, exponent: strength and S = A N^B for two one-way glass and epoxy laminates at R = 0.1 (Samborsky, Mandell and Miller 2012, Table 7)
EMIS = 0.85                                           # black anodize 0.82 to 0.88, carbon laminate 0.80 to 0.84, paints 0.90 (NASA RP-1121; normal emittance)
N_E, T_E, LEAK = 2e11, 3000.0, 274.8e-9 * 1e4          # at 700 km: electrons /m3, K, and A/m2 collected by a 1,500 V conductor (NASA-HDBK-4006A)
ARC_V = 100.0                                         # V: bare conductors arc below about -100 V in that plasma (NASA-HDBK-4006A)
PASCHEN_H2 = (273.0, 1.15)                            # V and torr cm: the least voltage that breaks hydrogen down (Lux, citing Naidu)
T_AMB = 300.0                                         # K, the casing and the walls between launches [ASSUMED]
H_FOOT = 0.30                                         # m from the deck to the ladder's lower rail (round 42)
WALL_H = 0.55                                         # m, the wall's height (round 42)
SIGMA = 5.670374e-8                                   # W/m2/K4 (CODATA; the repository uses the same)
STRAND = 0.1e-3                                       # m, the strand carried


def peak_factor(o):
    """How far the local force on a rail swings above its mean along the row: the largest of (rail current)^2 over its mean."""
    il = o['il']
    return float((il ** 2).max() / (il ** 2).mean())


def field_yz(T, y, z, n=41):
    """The magnets' field (T) at a place y from the ladder's plane and z above its middle line, magnets level: the
    three parts along a pole pitch.  Straight filaments, both faces (as round 43's field_on_ladder, at any y)."""
    x = np.linspace(0.0, 2 * T.tau, n)
    P = np.stack([x, np.full_like(x, y), np.full_like(x, z)], axis=-1)
    B = np.zeros_like(P)
    for y_row in (-T.gy, T.gy):
        for m in range(-4, 5):
            sg = 1.0 if m % 2 == 0 else -1.0
            for ps, pz, ph in T.parts:
                hl, hh = T.lm / 2, ph / 2
                c = [np.array([m * T.tau - hl, y_row, pz - hh]), np.array([m * T.tau + hl, y_row, pz - hh]), np.array([m * T.tau + hl, y_row, pz + hh]), np.array([m * T.tau - hl, y_row, pz + hh])]
                for q in range(4):
                    B += sg * ps * T.NI * r42.b_seg(P, c[q], c[(q + 1) % 4])
    return B


def sheet_drag(Bn_rms, v, rho, t, k):
    """Drag (N on each square meter) on magnets whose field crosses a thin conducting sheet with the root-mean-square
    value Bn_rms, at the speed v (FORMULA L6)."""
    w = 2 * rho / (MU0 * t)
    return 2 * Bn_rms ** 2 / MU0 * (v / w) / (1 + (v / w) ** 2)


_REST = {}


def rest_of_sled():
    """Round 42's magnets along the rest of the sled (its own sizing for the sled with no spacecraft on it), and what
    they leave in the ladder at the release, by this round's method: drag (N for each meter under them, both walls),
    the heat a rail and a rung take from the load's current and from the strands' eddy currents as the whole length
    passes (K), the field at a rail, and the same drag at 15.8 km/s as a share of the spacecraft zone's (SIM, L1, L4)."""
    if 'r' in _REST:
        return _REST['r']
    p = os.path.join(LOGS, 'rest_of_sled.json')
    if os.path.exists(p):
        _REST['r'] = json.load(open(p))
        return _REST['r']
    d, T = design()
    db = r42.design(r42.SST_20, load_kgm=r42.M_SLED_REST)
    Tb = db['T']
    Lb = fill_ladder(Tb, 1 << 12)
    Lf = fill_ladder(T, 1 << 12)
    length = L_SLED - ZONE
    cv = AL['dens'] * AL['c']
    zb = offset_for(Lb, U_REL, db['load'] / 2, 12)
    o = Lb.solve(U_REL, zb, 12)
    k_ = length / o['L_row'] / cv
    pr, pg = strand_heat(Tb, STRAND, U_REL)
    rms, pk = field_rms(Tb, Tb.hc / 2)
    sdrag = 2 * (pr * 2 * Tb.ac + pg * Tb.ar * Tb.hc / Tb.pitch) / U_REL
    # the same share at another speed
    v2 = 15800.0
    f2 = abs(a_at(v2)) / abs(a_at(U_REL))
    z2 = offset_for(Lb, v2, f2 * db['load'] / 2, 12); o2 = Lb.solve(v2, z2, 12)
    zc = offset_for(Lf, v2, f2 * d['load'] / 2, 12); oc = Lf.solve(v2, zc, 12)
    zc0 = offset_for(Lf, U_REL, d['load'] / 2, 12); oc0 = Lf.solve(U_REL, zc0, 12)
    r = dict(NI=db['NI'], m_mag=db['m_mag'], load=db['load'], z=zb, I=o['I_rail'], length=length, drag=2 * o['drag'] / o['L_row'], push=2 * o['Fz'] / o['L_row'],
             rail_load=float(o['e_rail'].max() * k_), rung_load=float(o['e_rung'].max() * k_), rail_eddy=pr * length / U_REL / cv, rung_eddy=pg * length / U_REL / cv,
             B_rms=rms, B_pk=pk, strand_drag=sdrag,
             share_rel=(2 * o['drag'] / o['L_row'] * length) / (2 * oc0['drag'] / oc0['L_row'] * ZONE),
             share_158=(2 * o2['drag'] / o2['L_row'] * length) / (2 * oc['drag'] / oc['L_row'] * ZONE))
    json.dump(r, open(p, 'w'), default=float)
    _REST['r'] = r
    return r


def heat_for(ac):
    """Round 42's ladder with rails of the section ac (its own sizing, which also moves the magnets out by the thicker
    rail), under the spacecraft and under the rest of the sled, at the release: the warming of a rail and a rung by a
    pass and by a launch, the drag, and the magnets (SIM L1 for the load's heat, FORMULA L4 for the strands)."""
    p = os.path.join(LOGS, 'heat_for.json')
    C = json.load(open(p)) if os.path.exists(p) else {}
    key = '%g' % ac
    if key in C:
        return C[key]
    cv = AL['dens'] * AL['c']
    lap_load, _ = r42.lap_sum(2.0, -1.0)
    lap_eddy, _ = r42.lap_sum(0.0, 1.0)
    out = {}
    for name, kw, length in (('craft', {}, ZONE), ('rest', dict(load_kgm=r42.M_SLED_REST), L_SLED - ZONE)):
        dd = r42.design(r42.SST_20, ac=ac, **kw)
        Tt = dd['T']
        Lt = fill_ladder(Tt, 1 << 12)
        z = offset_for(Lt, U_REL, dd['load'] / 2, 12)
        o = Lt.solve(U_REL, z, 12)
        k_ = length / o['L_row'] / cv
        pr, pg = strand_heat(Tt, STRAND, U_REL)
        out[name] = dict(rail_load=float(o['e_rail'].max() * k_), rung_load=float(o['e_rung'].max() * k_), rail_eddy=pr * length / U_REL / cv, rung_eddy=pg * length / U_REL / cv,
                         drag=2 * o['drag'] / o['L_row'] * length, strand_drag=2 * (pr * 2 * Tt.ac + pg * Tt.ar * Tt.hc / Tt.pitch) / U_REL * length, I=o['I_rail'], z=z,
                         m_mag=dd['m_mag'], B=dd['B_peak'], NI=dd['NI'], coil_kgm=dd['coil_kgm'], gy=Tt.gy, load=dd['load'])
    c, r = out['craft'], out['rest']
    out['rail_pass'] = c['rail_load'] + c['rail_eddy'] + r['rail_load'] + r['rail_eddy']
    out['rung_pass'] = c['rung_load'] + c['rung_eddy'] + r['rung_load'] + r['rung_eddy']
    out['rail_launch'] = (c['rail_load'] + r['rail_load']) * lap_load + (c['rail_eddy'] + r['rail_eddy']) * lap_eddy
    out['rung_launch'] = (c['rung_load'] + r['rung_load']) * lap_load + (c['rung_eddy'] + r['rung_eddy']) * lap_eddy
    out['drag_all'] = c['drag'] + c['strand_drag'] + r['drag'] + r['strand_drag']
    C[key] = out
    json.dump(C, open(p, 'w'), default=float)
    return out


# ----------------------------------------------------------------------------------------------------------------------
# PART A: where the force goes, and where the mass went
# ----------------------------------------------------------------------------------------------------------------------
def part_a():
    log = Log('partA_load_path.txt')
    d, T = design()
    aR, a0 = a_at(U_REL), r40.a_rest()
    Lf = fill_ladder(T, 1 << 13)
    o = Lf.solve(U_REL, d['z_eq'], 40)
    PF = peak_factor(o)
    q = d['load']; qw = q / 2
    wgt = (M_SC / L_CRAFT + M_REST + d['m_mag']) * a0
    log('Part A.  The load path of round 42\'s ladder, link by link, and where the steel rail\'s mass went.  FORMULA L5, on the currents of Part B\'s run and on')
    log('looked-up strengths.  At the release the two walls carry %.0f kN on each meter under the spacecraft, %.0f kN each.' % (q / 1e3, qw / 1e3))
    log()
    log('0. THE FORCE IS NOT EVEN ALONG THE TRACK.  A rail\'s current and the magnets\' field rise and fall together along each pole, so the force on a rail')
    log('   swings between nothing and %.2f times its mean, once for every pole (every 2 m).  A place on the wall therefore sees its load come on and go off' % PF)
    log('   %.0f times as the spacecraft passes, at %.1f kHz at the release.  Round 42 sized the wall for the mean.' % (ZONE / T.tau, U_REL / T.tau / 1e3))
    log()
    cable_t, cable_h = 0.020, 0.050                      # a rail as a cable of fine strands, about half metal: 20 mm through the wall by 50 mm [ASSUMED shape]
    rows = []
    rail_mean = qw / 2; rail_pk = PF * rail_mean
    rows.append(('magnets\' cold mass to the warm frame (straps)', q * 1.25, q * 1.25 / (GL_SHARE * GL_TENS) * 1e4, 'cm2 of glass band on a meter at %.0f MPa' % (GL_SHARE * GL_TENS / 1e6), 'sized; its heat is in Part F'))
    seat = rail_pk / cable_t
    rows.append(('a rail, as a cable 20 mm x 50 mm, pressed on its seat in the wall', rail_pk, seat / 1e6, 'MPa on the seat', 'the laminate\'s and the potting\'s strength across the fibres: NOT FOUND'))
    bond1 = rail_pk / cable_h; bond2 = rail_pk / (2 * cable_h)
    rows.append(('the same rail held by a bond on one face / on both faces', rail_pk, bond1 / 1e6, 'MPa of shear (%.0f on both faces)' % (bond2 / 1e6),
                 'adhesive: %.0f MPa at once, %.1f MPa for 1e7 cycles: FAILS in fatigue' % (AD_STATIC / 1e6, AD_FAT / 1e6)))
    rr = MU0 * (math.sqrt(2) * o['I_rail']) ** 2 / (2 * math.pi * T.hc)
    rows.append(('rail against rail (they carry opposite currents, %.0f mm apart)' % (T.hc * 1e3), rr, rr / cable_t / 1e6, 'MPa pushing them apart, at the peak', 'small'))
    rung_f = math.sqrt(2) * o['I_rung'] * field_rms(T, T.hc / 4)[0] * T.hc
    rows.append(('a rung (force along the track, turning with every pole)', rung_f, rung_f / (T.hc * T.bw) / 1e6, 'MPa on its seat, held by the wall along its whole length', 'small; a rung that stood free between the rails would bend and break'))
    for name, tens, t_w in (('the wall along its height, carbon fibre, round 42\'s 7.6 mm', CF_TENS, d['t_fin']), ('the same wall in glass fibre, 7.6 mm', GL_TENS, d['t_fin'])):
        s_mean = qw / t_w; s_pk = PF * s_mean
        rows.append((name, PF * qw, s_pk / 1e6, 'MPa at the peak (%.0f at the mean)' % (s_mean / 1e6), 'strength %.0f MPa: %.1f times the peak' % (tens / 1e6, tens / s_pk)))
    t_gl = PF * qw / (GL_SHARE * GL_TENS)
    rows.append(('a glass wall sized for the peak at a quarter of its strength', PF * qw, GL_SHARE * GL_TENS / 1e6, 'MPa: %.1f mm thick' % (t_gl * 1e3), 'see item 2 for buckling'))
    rows.append(('the wall\'s foot on the casing', PF * qw, float('nan'), 'the same force, pulling the wall out of its root', 'NOT SIZED'))
    log('1. LINK BY LINK, at the release.  Forces in N on each meter of track.')
    log('   %-68s | %12s | %10s %-52s | %s' % ('link', 'force', '', 'stress or size', 'against'))
    for name, f, s, unit, ag in rows:
        log('   %-68s | %12.0f | %10s %-52s | %s' % (name, f, ('%.0f' % s) if s == s else '', unit, ag))
    log('   What round 42 left out: the swing of the force along the track (the wall and the rails see %.1f times the mean); the bond, which cannot be an' % PF)
    log('   adhesive in shear; the rungs\' ends; the foot.  Why the wall is glass and not carbon is in Part D.')
    log()
    # ---- buckling
    log('2. THE OTHER DIRECTION.  Below the orbital velocity the ladders press the walls toward the casing with the weight, %.0f kN on each meter, %.0f for each' % (wgt / 1e3, wgt / 2e3))
    log('   wall, and %.1f times that at the peaks.  The wall between its foot and the lower rail is a strip %.2f m high, held at the foot and free above (the' % (PF, H_FOOT))
    log('   sled\'s magnets pass on both faces, so nothing can brace it).  Euler\'s load for such a strip, pi^2 E t^3 / (12 (2 h)^2) on each meter:')
    bk = {}
    for name, E, t_w in (('carbon fibre, 7.6 mm', CF_E, d['t_fin']), ('glass fibre, 7.6 mm', GL_E, d['t_fin']), ('glass fibre, %.1f mm (sized for the pull)' % (t_gl * 1e3), GL_E, t_gl)):
        pcr = math.pi ** 2 * E * t_w ** 3 / (12 * (2 * H_FOOT) ** 2)
        bk[name] = pcr
        log('      %-42s buckles at %6.0f kN on a meter; the load is %.0f at the mean and %.0f at the peaks: %s' % (name, pcr / 1e3, wgt / 2e3, PF * wgt / 2e3, 'holds' if pcr > 2 * PF * wgt / 2 else ('holds with less than 2 in hand' if pcr > PF * wgt / 2 else 'BUCKLES')))
    t_bk = (2 * PF * wgt / 2 * 12 * (2 * H_FOOT) ** 2 / (math.pi ** 2 * GL_E)) ** (1.0 / 3)
    t_wall = max(t_bk, t_gl)
    log('   For twice the peak a glass wall has to be %.1f mm thick.  So the wall is %.1f mm of glass fibre: %.0f kg on each meter of ring for the two walls,' % (t_bk * 1e3, t_wall * 1e3, 2 * WALL_H * t_wall * GL_DENS))
    log('   against round 42\'s %.1f kg of carbon fibre.  It is still thinner than the rails, which are %.0f mm through the wall as round 42 has them and are' % (d['fin_kgm'], math.sqrt(T.ac) * 1e3))
    log('   what the 50 mm of room is measured from.  So the thicker wall takes no room from the magnets.')
    log()
    # ---- fatigue
    per_day = 7 * 5 * ZONE / T.tau
    log('3. THE 8 MS.  Each pass is %.0f swings of the load from nothing to its peak; five passes a launch and seven launches a day are %.0f swings a day,' % (ZONE / T.tau, per_day))
    log('   %.1f million a year, %.0f million in 50 years.  Against looked-up data:' % (per_day * 365 / 1e6, per_day * 365 * 50 / 1e6))
    log('      the bond: an aerospace film adhesive stood 1e7 cycles at %.1f MPa.  The rail\'s shear on a bond is %.0f to %.0f MPa.  Not a bond.' % (AD_FAT / 1e6, bond2 / 1e6, bond1 / 1e6))
    log('      the wall: glass laminates are used at 20 to 30 % of their strength, and the wall above is sized at 25 %.  One-way glass and epoxy in pulsed')
    log('      tension follows S = A N^B (Samborsky, Mandell and Miller 2012, their Table 7).  Their two epoxy laminates, carried to %.0f million' % (per_day * 365 * 50 / 1e6))
    log('      cycles, give ' + ' and '.join('%.0f MPa, %.2f of its strength' % (A_ * (per_day * 365 * 50) ** B_ / 1e6, A_ * (per_day * 365 * 50) ** B_ / U_) for U_, A_, B_ in GL_FAT)
        + '.  That is past the cycles they tested [the tested range was not read].')
    log('      The wall of item 2, sized by buckling, works at %.0f MPa at the peak, %.2f of the glass\'s strength.  It is inside both.' % (PF * qw / t_wall / 1e6, PF * qw / t_wall / GL_TENS))
    log('      carbon fibre: angle-ply laminates ran out at 60 % of static at 1e6 cycles (Kalteremidou et al. 2021).  Not used here (Part D).')
    log('      the aluminium: fatigue strength of the conductor alloys (1350, 6101) NOT FOUND.  The structural alloy 6061-T6 stands %.1f MPa for 5e8 reversed' % (AL61_FAT / 1e6))
    log('      cycles (ASM data sheet), 0.31 of its strength.  In a potted cable the strands carry their own force into the potting, %.0f MPa at the seat;' % (seat / 1e6))
    log('      the potting\'s fatigue is NOT FOUND.')
    log('   So the wall can be sized with what is known, and the rail\'s seat and the rungs\' joints cannot.  They need a test.')
    log()
    # ---- the trade
    A42 = jload('partA.json', r42.LOGS)['cases']['W35_15_70']; D42 = jload('partD.json', r42.LOGS)
    log('4. WHERE THE STEEL RAIL\'S 1,919 KG WENT.  The same load, the two ways (round 42\'s figures; this round\'s changes are in Part G).')
    log('   %-46s | %-34s | %-34s' % ('', 'attraction to a steel rail (A)', 'null-flux ladders (D)'))
    for name, a_, b_ in (('on each meter of ring', '%.0f kg of steel rail' % A42['rail_wide'], '%.1f kg of aluminium and %.1f kg of wall' % (d['coil_kgm'], d['fin_kgm'])),
                         ('magnets on each meter under the spacecraft', '%.0f kg, iron poles' % A42['m_zone'], '%.0f kg, windings with no iron' % d['m_mag']),
                         ('field at the tape', 'about 3 T in the slot (round 40)', '%.1f T in the winding' % d['B_peak']),
                         ('tape on the sled', '%.0f km' % D42.get('tape_A_km', float('nan')), '%.0f km' % D42.get('tape_km_all', float('nan'))),
                         ('the tape\'s temperature and cryogen', '70 K, nitrogen', '20 K, hydrogen (no magnet closes at 70 K for this load)'),
                         ('room between sled and track', '15 mm', '50 mm'),
                         ('what holds the gap', 'a control on the sled, within 3 ms', 'the ladders themselves, a spring'),
                         ('what the track does at rest', 'carries the sled', 'nothing: the sled is lifted another way'),
                         ('loaded sled, launch', '%.0f t, %.1f min' % (A42['loaded'] / 1e3, A42['minutes']), '%.0f t, %.1f min' % (D42['loaded'] / 1e3, D42['minutes']))):
        log('   %-46s | %-34s | %-34s' % (name, a_, b_))
    log('   In plain words: the steel rail is heavy because iron is what makes an ordinary magnet pull, and iron saturates at about 2 T, so the pull on each')
    log('   square meter is small and the rail has to be wide.  The ladder has no iron.  Its pull comes from currents that the sled\'s own magnets drive in')
    log('   it, and those can be as strong as the magnets are.  So the mass moves from the track to the magnets\' field: 9 T in place of 3 T, tape at 20 K in')
    log('   place of 70 K, and windings with no iron that carry the whole load through their cold structure.  That is the trade.  It is not free: it asks')
    log('   for the strongest magnets in the book, and for the conductors of Part B.')
    jsave(dict(PF=PF, seat=seat, bond1=bond1, bond2=bond2, t_gl=t_gl, t_bk=t_bk, t_wall=t_wall, wall_kgm=2 * WALL_H * t_wall * GL_DENS, buckle=bk, per_day=per_day, wgt=wgt, rung_f=rung_f), 'partA.json')
    log.close()


# ----------------------------------------------------------------------------------------------------------------------
# PART C: heat, at the hottest place
# ----------------------------------------------------------------------------------------------------------------------
def part_c():
    log = Log('partC_heat.txt')
    d, T = design()
    a0 = r40.a_rest()
    cv = AL['dens'] * AL['c']
    Lf = fill_ladder(T, 1 << 12)
    o = Lf.solve(U_REL, offset_for(Lf, U_REL, d['load'] / 2, 12), 12)          # at this method's own offset for the load
    k_ = ZONE / o['L_row'] / cv
    rail_load, rung_load = float(o['e_rail'].max() * k_), float(o['e_rung'].max() * k_)
    pr, pg = strand_heat(T, STRAND, U_REL)
    rail_eddy, rung_eddy = pr * ZONE / U_REL / cv, pg * ZONE / U_REL / cv
    lap_load, _ = r42.lap_sum(2.0, -1.0)
    lap_eddy, _ = r42.lap_sum(0.0, 1.0)
    log('Part C.  Heat in the ladder, at the hottest place.  The conductors are cables of %.1f mm strands (Part B).  SIM for the load\'s heat (Part B\'s run),' % (STRAND * 1e3))
    log('FORMULA L4 for the strands\' own eddy heat, L7 for the cooling.  Aluminium at %.0f J/kg/K (the repository\'s figure).' % AL['c'])
    log()
    R = rest_of_sled()
    log('1. ONE PASS AT THE RELEASE, AND A LAUNCH.  Warming if the heat stays where it is made.  Round 42 counted the %.0f m of magnets under the spacecraft.' % ZONE)
    log('   The other %.0f m of sled ride on the same ladders with weaker magnets (round 42: %.2f MA-turns, %.0f kg on a meter, for the sled\'s own %.0f kN on' % (R['length'], R['NI'] / 1e6, R['m_mag'], R['load'] / 1e3))
    log('   a meter).  Their rail current is %.0f kA against %.0f, and they take %.0f times as long to pass, so they count:' % (R['I'] / 1e3, o['I_rail'] / 1e3, R['length'] / ZONE))
    log('   %-10s | %-28s | %-28s | %8s | %10s' % ('', 'under the spacecraft', 'under the rest of the sled', 'a pass', 'a launch'))
    log('   %-10s | %13s %14s | %13s %14s | %8s | %10s' % ('', 'load\'s heat', 'strands\' eddy', 'load\'s heat', 'strands\' eddy', '', ''))
    hot = {}
    for name, a_, b_, a2, b2 in (('a rail', rail_load, rail_eddy, R['rail_load'], R['rail_eddy']), ('a rung', rung_load, rung_eddy, R['rung_load'], R['rung_eddy'])):
        hot[name] = dict(load=a_ + a2, eddy=b_ + b2, craft=a_ + b_, launch=(a_ + a2) * lap_load + (b_ + b2) * lap_eddy)
        log('   %-10s | %11.1f K %12.1f K | %11.1f K %12.1f K | %6.1f K | %8.1f K' % (name, a_, b_, a2, b2, a_ + b_ + a2 + b2, hot[name]['launch']))
    log('   (a launch: the passes at one place added up, the load\'s heat as round 42 adds it, %.2f times the last pass, and the strands\' eddy heat going' % lap_load)
    log('   with the speed, %.2f times.)  Round 42 had 13 K for a pass as the mean over all the metal, for the spacecraft\'s magnets alone.' % lap_eddy)
    log('   THE HOTTEST PLACES ARE THE JOINTS, and they are not in that table.  Any solid piece of metal in the rails\' field heats by itself:')
    for s_ in (0.2e-3, 0.5e-3, 1e-3, 2e-3):
        rms, pk = field_rms(T, T.hc / 2)
        pv = math.pi ** 2 / (6 * AL['rho']) * (math.sqrt(2) * rms * s_ * U_REL / (2 * T.tau)) ** 2
        log('      a piece %.1f mm across the field: %.3g W/m3, %.0f K in one pass (FORMULA L4; Part B\'s check has the run within 1.5 times of it)' % (s_ * 1e3, pv, pv * ZONE / U_REL / cv))
    log('   So where a rung\'s strands meet a rail\'s, the joint has to be a thin tab that lies along the field, a few tenths of a millimeter across it,')
    log('   or it has to sit where the field is small.  A lug of several millimeters would be past any limit in one pass.  NOT DESIGNED.')
    log()
    # ---- seven launches a day
    E_load = jload('partD.json', r42.LOGS)['E_drag'] / L_RING                 # J on each meter of ring for a launch, round 42's ladders (the load's heat)
    Bj = jload('partB.json')
    E_load *= 1 + R['share_rel']                                              # with the rest of the sled, which round 42 left out (its share at the release; %.2f at 15.8 km/s)
    add = (Bj['strands'][str(STRAND)]['drag'] * ZONE + R['strand_drag'] * R['length']) * lap_eddy      # J on each meter for a launch, the strands' eddy heat
    area = 2 * 2 * WALL_H
    per_day = 7 * (E_load + add)
    Pm = per_day / 86400.0
    dT = Pm / (4 * EMIS * SIGMA * T_AMB ** 3 * area)
    kgm = d['coil_kgm'] + jload('partA.json')['wall_kgm']
    log('2. SEVEN LAUNCHES A DAY.  A launch leaves %.0f kJ on each meter of ring from the load (round 42\'s %.0f, and %.2f as much again for the rest of the sled) and %.0f kJ' % (E_load / 1e3, E_load / (1 + R['share_rel']) / 1e3, R['share_rel'], add / 1e3))
    log('   from the strands\' eddy currents: %.0f kJ.  (The rest of the sled\'s share of the drag is %.2f at the release and %.2f at 15.8 km/s; the first is used.)' % ((E_load + add) / 1e3, R['share_rel'], R['share_158']))
    log('   Seven a day are %.1f MJ on each meter, %.1f W as a mean.  The two walls show %.1f m2 on each meter to space and to the casing.  With an emittance' % (per_day / 1e6, Pm, area))
    log('   of %.2f [looked up: black anodize, laminate and paints lie between 0.80 and 0.92] and surroundings at %.0f K [ASSUMED], the walls settle %.1f K' % (EMIS, T_AMB, dT))
    log('   above their surroundings.  The metal and the wall together are %.0f kg on a meter, so one launch\'s heat, spread through them, is %.0f K; it leaves' % (kgm, (E_load + add) / (kgm * 900.0)))
    tau_c = kgm * 900.0 / (4 * EMIS * SIGMA * T_AMB ** 3 * area)
    mean_up = (E_load + add) / (kgm * 900.0) / (1 - math.exp(-3.43 * 3600 / tau_c))
    t_rail = T_AMB + mean_up + hot['a rail']['launch']
    log('   by radiation with a halving time of %.1f hours.  The launches are 3.4 hours apart, so the ladder runs about %.0f K above its surroundings in the' % (tau_c * math.log(2) / 3600, mean_up))
    log('   long run, and a rail peaks %.0f K above that after the last pass of a launch if none of its heat has left it during the launch: %.0f K, %.0f C.' % (hot['a rail']['launch'], t_rail, t_rail - 273.15))
    log('   AGAINST WHAT THE RESIN STANDS (looked up, glass transition): a film adhesive %.0f C dry; a 120 C cure laminate resin %.0f C dry and %.0f C wet;' % (AD_TG, EP_TG[0][0], EP_TG[0][1]))
    log('   a 180 C cure resin %.0f C dry and %.0f C wet, made for use up to %.0f C.  So the resin beside a rail is at or past its limit at the end of a' % (EP_TG[1][0], EP_TG[1][1], EP_TG[1][2]))
    log('   launch with the walls near room temperature.  Round 42\'s rails are too light for it once the rest of the sled is counted.  What lowers it:')
    for name, ac_ in (('rails of twice the section, 1,000 mm2', 2 * T.ac), ('rails of three times the section, 1,500 mm2', 3 * T.ac)):
        H = heat_for(ac_)
        log('      %-46s a rail warms %.0f K in a pass and %.0f K in a launch, to %.0f C; magnets %.0f kg/m, %.1f T' % (name, H['rail_pass'], H['rail_launch'], T_AMB + mean_up + H['rail_launch'] - 273.15,
                                                                                                                  H['craft']['m_mag'], H['craft']['B']))
    hl = (rail_load + R['rail_load'] / 2.25) * lap_load + (rail_eddy + R['rail_eddy'] * 2.25) * lap_eddy
    log('      %-46s a rail warms %.0f K in a launch, to %.0f C (FORMULA)' % ('magnets along the rest of the sled 1.5 times as strong', hl, T_AMB + mean_up + hl - 273.15))
    log('   (the rows for heavier rails are runs of round 42\'s own sizing with the rail changed: the thicker rail also stands the magnets further off, so')
    log('   they come out stronger.  The load\'s heat in a rail goes as one over the square of its section; the strands\' eddy heat does not change with it.)')
    log('   Walls that run colder than room temperature would give the same room; what temperature a wall on the outside of the casing settles at with')
    log('   no launch is NOT WORKED OUT.')
    log('   The joints are the open point, not the mean.')
    log()
    # ---- the low-speed end
    log('3. THE LOW-SPEED END.  Below the orbital velocity the ladders carry the weight, and their heat for a pass rises as the speed falls.  The hottest')
    log('   metal after the sled has passed once at a steady speed, the current filling the cables: under the spacecraft\'s %.0f m alone, and with the rest' % ZONE)
    log('   of the sled (%.0f m on its weaker magnets) added:' % R['length'])
    log('   %10s | %10s %14s %14s | %14s %14s | %10s' % ('speed m/s', 'offset mm', 'rail K, craft', 'rung K, craft', 'rail K, all', 'rung K, all', 'drag kN'))
    wgt = (M_SC / L_CRAFT + M_REST + d['m_mag']) * a0
    db = r42.design(r42.SST_20, load_kgm=r42.M_SLED_REST)
    Lb = fill_ladder(db['T'], 1 << 12)
    wgt_b = R['load'] * abs(a0 / a_at(U_REL))
    low = {}
    for v in (20.0, 30.0, 50.0, 80.0, 100.0, 120.0, 150.0, 200.0, 300.0):
        z = offset_for(Lf, v, wgt / 2, 12)
        zb = offset_for(Lb, v, wgt_b / 2, 12)
        if z is None or zb is None:
            log('   %10.0f | the ladders cannot carry the weight at this speed' % v); continue
        o_ = Lf.solve(v, z, 12); ob = Lb.solve(v, zb, 12)
        kk = ZONE / o_['L_row'] / cv; kb = R['length'] / ob['L_row'] / cv
        low[v] = dict(z=z, rail=float(o_['e_rail'].max() * kk), rung=float(o_['e_rung'].max() * kk), rail_all=float(o_['e_rail'].max() * kk + ob['e_rail'].max() * kb),
                      rung_all=float(o_['e_rung'].max() * kk + ob['e_rung'].max() * kb), drag=2 * o_['drag'] * ZONE / o_['L_row'] + 2 * ob['drag'] * R['length'] / ob['L_row'])
        log('   %10.0f | %10.1f %14.1f %14.1f | %14.1f %14.1f | %10.1f' % (v, z * 1e3, low[v]['rail'], low[v]['rung'], low[v]['rail_all'], low[v]['rung_all'], low[v]['drag'] / 1e3))
    vs = sorted(low)
    lim = {}
    for L_ in (20.0, 50.0):
        hot_v = [max(low[v]['rail_all'], low[v]['rung_all']) for v in vs]
        lim[L_] = float(np.interp(-L_, [-h for h in hot_v], vs)) if hot_v[0] > L_ > hot_v[-1] else None
    log('   With the whole sled counted, the hottest metal stays under 20 K a pass from %s m/s and under 50 K from %s m/s.  Round 42 took 20 K for the' % (
        '%.0f' % lim[20.0] if lim[20.0] else 'above 300', '%.0f' % lim[50.0] if lim[50.0] else 'below 20'))
    log('   mean under the spacecraft and let the sled down at 100 m/s; round 44 hands over between 80 and 120 m/s.  With the sled held on the middle line')
    log('   until the hand-over, the ladders carry nothing below it and make no heat there.  (The sled takes %.0f s to pass a place at 100 m/s, and its' % (L_SLED / 100.0))
    log('   speed changes in that time; the table takes each speed as steady.)')
    log()
    rise_rail = hot['a rail']['launch']
    strain = AL_CTE * rise_rail
    log('4. HOW MUCH THE LADDER LENGTHENS.  Aluminium lengthens by %.1f millionths for each kelvin (the figure found is for the alloy 6061-T6; for pure' % (AL_CTE * 1e6))
    log('   aluminium a figure on an opened page was NOT FOUND).  A rail that ends a launch %.0f K warmer than the wall wants to be %.2f mm longer on each' % (rise_rail, strain * 1e3))
    log('   meter: %.0f mm on a 25 m length, %.1f m on a kilometer.  The glass wall\'s own expansion along the track was NOT FOUND to a usable figure, and the' % (strain * 25e3, strain * 1e3))
    log('   wall warms far less (item 2), so no credit is taken for it.  The rails are held along their whole length by the wall, so they do not move')
    log('   against it: the difference shows as a push along the cable.  A solid aluminium bar held so would press with %.0f MPa (modulus %.0f GPa, looked up),' % (strain * AL_E / 1e6, AL_E / 1e9))
    log('   %.0f kN in a rail of 500 mm2, against a yield of %.0f MPa for 6101-T6.  A cable of strands is softer along its length than solid metal and' % (strain * AL_E * T.ac / 1e3, AL_YIELD / 1e6))
    log('   presses less; by how much is NOT KNOWN.  The push goes into the wall through the seat over the ends of each length, and it comes and goes with')
    log('   every launch: %d times a day.  At a joint between two lengths of wall the tie of Part B item 4 takes up the wall\'s own movement.' % 7)
    log('   The whole ring: its casing changes length with the Sun, and the walls go with the casing.  That is the casing\'s matter, not the ladder\'s.')
    jsave(dict(hot=hot, low={str(k__): v for k__, v in low.items()}, lim={str(k__): v for k__, v in lim.items()}, E_load=E_load, add=add, Pm=Pm, dT=dT, kgm=kgm, lap_load=lap_load, lap_eddy=lap_eddy,
               rail_pass=rail_load + rail_eddy + R['rail_load'] + R['rail_eddy'], rest=R, t_rail=t_rail, mean_up=mean_up, rise=(E_load + add) / (kgm * 900.0)), 'partC.json')
    log.close()


# ----------------------------------------------------------------------------------------------------------------------
# PART D: everything else that conducts or is cold
# ----------------------------------------------------------------------------------------------------------------------
def part_d():
    log = Log('partD_other_conductors.txt')
    d, T = design()
    D = series()
    thrust = float(np.interp(U_REL, D['v'], D['F']))
    k1 = math.pi / T.tau
    log('Part D.  Everything else that conducts or is cold.  FORMULA L6 on the magnets\' field (straight filaments), with looked-up conductivities.')
    log()
    zz = np.linspace(-WALL_H / 2, WALL_H / 2, 23)
    Bn = np.array([math.sqrt((field_yz(T, 0.0, z)[:, 1] ** 2).mean()) for z in zz])
    b2 = float(trapz(Bn ** 2, zz))
    log('1. CURRENTS OUTSIDE THE LADDER.')
    log('   THE WALL.  The magnets on its two faces send their field straight through it: %.1f T (root mean square along a pole) at the rails\' height, nothing' % Bn.max())
    log('   on the middle line.  At 30 km/s that field alternates at 7.5 kHz.  A wall that conducts is then a sheet under a moving magnet, and it brakes.')
    log('   %-58s | %12s %14s %12s %16s' % ('the wall', 'drag N/m', 'of the thrust', 'heat MJ/m', 'it warms K a pass'))
    walls = {}
    t_w = d['t_fin']
    for name, sig, dens in (('carbon fibre, plies both ways (half of them each way)', CF_SIG[0] / 2, 1560.0), ('carbon fibre, all fibres along the height', CF_SIG[1], 1560.0), ('glass fibre (an insulator)', 0.0, GL_DENS)):
        if sig > 0:
            dr = 2 * b2 * sheet_drag(1.0, U_REL, 1.0 / sig, t_w, k1)             # both walls, N for each meter under the magnets
        else:
            dr = 0.0
        heat = dr * ZONE / 2                                                     # J on each meter of one wall for a pass
        walls[name] = dict(drag=dr, share=dr * ZONE / thrust, warm=heat / (WALL_H * t_w * dens * 900.0))
        log('   %-58s | %12.0f %12.2f x %12.2f %16.0f' % (name, dr, dr * ZONE / thrust, heat / 1e6, heat / (WALL_H * t_w * dens * 900.0)))
    log('   (conductivity of a one-way carbon laminate, looked up: %.0f S/m along the fibres, %.1f across them in the sheet, %.1f through it.  With all the' % CF_SIG)
    log('   fibres one way the currents have to cross from fibre to fibre, so the figure across the fibres is used.  Heat capacity 900 J/kg/K [ASSUMED].)')
    log('   ("of the thrust" as a multiple: 1.00 is the motor\'s whole thrust at the release.)  A carbon wall with plies both ways would brake the sled')
    log('   with many times the motor\'s thrust and burn in one pass.  Even with every fibre along the height it takes a sixth of the thrust and warms by 200 K.  SO THE WALL CANNOT BE CARBON FIBRE.  Glass fibre does not conduct.  Round 42\'s wall was')
    log('   carbon, at 211 MPa; Part A sizes it in glass.')
    log('   THE CASING\'S DECK under the magnets.  The magnets\' lower edge is %.2f m above the deck.  The field there, and the drag if the deck is aluminium:' % (H_FOOT + T.hc / 2 - T.hm / 2))
    zd = -(T.hc / 2 + H_FOOT)
    ys = np.linspace(-0.6, 0.6, 25)
    Bd = np.array([math.sqrt((field_yz(T, y, zd)[:, 2] ** 2).mean()) for y in ys])
    delta = math.sqrt(AL['rho'] / (math.pi * (U_REL / (2 * T.tau)) * MU0))
    drag_deck = 2 * float(trapz(2 * Bd ** 2 / MU0 * k1 * delta, ys))
    log('   %.3f T at the most (root mean square), toward the deck.  A thick aluminium deck at 30 km/s: drag about %.1f N on each meter for the two walls,' % (Bd.max(), drag_deck))
    log('   %.2f %% of the thrust: as much again as the ladders\' own drag.  A steel deck would take more (its skin is deeper' % (100 * drag_deck * ZONE / thrust))
    log('   and it is magnetic); NOT WORKED OUT.  The deck under the walls is best not metal for half a meter each side.')
    log('   THE SLED\'S OWN METAL (cryostat walls, formers).  The pattern of currents in the ladder travels with the magnets, so on the sled it is a steady')
    log('   field and drives nothing.  What is left is the ripple from the rungs, one every %.0f mm: it falls off as exp(-2 pi x %.0f mm / %.0f mm), which is' % (T.pitch * 1e3, T.gy * 1e3, T.pitch * 1e3))
    log('   %.0e of the field, and the changes as the load changes, over minutes.  Nothing.' % math.exp(-2 * math.pi * T.gy / T.pitch))
    log()
    Lf = fill_ladder(T, 1 << 12)
    o = Lf.solve(U_REL, d['z_eq'], 12)
    Ipk = math.sqrt(2) * o['I_rail']
    r_ = math.hypot(T.gy - T.wmy / 2, T.parts[0][1] - T.hc / 2)
    Bback = MU0 * Ipk / (2 * math.pi * r_)
    tape = r42.SST_20
    log('2. THE SLED\'S MAGNETS.  The ladder\'s currents put a field back on the windings: a rail carries %.0f kA at its peak, %.0f mm from the nearest tape,' % (Ipk / 1e3, r_ * 1e3))
    log('   which is %.2f T at the most (one rail alone; the other rail\'s current is opposite and takes some of it off).  It is steady on the sled, so it' % Bback)
    log('   makes no heat in the windings at 20 K.  It does add to the field the tape works in: %.1f T becomes %.1f T at the worst, and tape A carries' % (d['B_peak'], d['B_peak'] + Bback))
    log('   %.0f A there in place of %.0f A, %.0f %% less.  The windings were sized at half of their limit, so they stay inside it.' % (tape(d['B_peak'] + Bback), tape(d['B_peak']), 100 * (1 - tape(d['B_peak'] + Bback) / tape(d['B_peak']))))
    log('   A winding that goes normal at the release is in Part E.')
    log()
    est = jload('partD.json', r43.LOGS).get('est', {})
    log('3. THE MOTOR NEXT DOOR (round 43 Part D\'s estimates, not run again).  The bearing\'s magnets alternate every 2 m and the stator\'s coils are 6 m long,')
    log('   so one pole\'s flux is left over in each stator coil and alternates at 7.5 kHz: about %.0f kV in a coil with the bearing\'s wall 3 m away and %.1f kV' % (est.get('3.0', {}).get('emf', float('nan')) / 1e3, est.get('5.0', {}).get('emf', float('nan')) / 1e3))
    log('   at 5 m.  So the walls belong several meters from the stators, or the bearing\'s pole pitch is made 1.5 or 3 m.  The stator\'s own field at the')
    log('   bearing\'s magnets is steady on the sled (it travels with them) and small beside their 9 T.  A field calculation of the two together: NOT DONE.')
    log()
    o42 = T.solve(U_REL, d['z_eq'])
    log('4. THE VOLTAGE.  %.1f kV between a rung\'s middle and the rails at the release (round 42).  The ring is at 700 km (round 42 wrote 250 km).  There' % (o42['e_loop'] / 1e3))
    log('   the plasma has %.0e electrons in a cubic meter at %.0f K [looked up], and a bare conductor at 1,500 V collects %.1f mA on each square meter.' % (N_E, T_E, LEAK * 1e3))
    log('   At 3 kV that is of the order of %.0f W on a square meter of bare metal: nothing as power.  The harm is arcing: bare conductors arc in that' % (LEAK * 2 * o42['e_loop']))
    log('   plasma below about -%.0f V, and no bare array has stood more than -300 V [looked up].  The remedy the handbook gives is to cover every conductor.' % ARC_V)
    log('   A cable of insulated strands potted into a glass wall is covered.  Its joints and its ties at the expansion joints have to be covered too.')
    log('   Hydrogen vented near them (Part F): hydrogen breaks down at %.0f V at the least, at %.2f torr cm, so vented gas must not reach a bare joint at' % PASCHEN_H2)
    log('   that pressure.')
    jsave(dict(walls=walls, Bn_max=float(Bn.max()), b2=b2, deck=drag_deck, Bd=float(Bd.max()), Bback=Bback), 'partD.json')
    log.close()


PARTS.update(A=part_a, C=part_c, D=part_d)


# ----------------------------------------------------------------------------------------------------------------------
# PART E: the sled on the ladders, run in time (L8)
# ----------------------------------------------------------------------------------------------------------------------
E_ST = 8                 # stations along the spacecraft's 240 m of magnets
E_C2 = 1.334e6           # N s/m for each meter: the damper between the magnets' carriers and the frame (round 43 Part C's best for a spring as stiff as the ladders')
ERUN = os.path.join(LOGS, 'erun_launch.json')
CURVE = os.path.join(LOGS, 'push_curve.json')


def push_curve():
    """The two walls' push back (N on each meter under the magnets) against the magnets' offset from the middle line, at
    30 km/s, by this round's method, out to 300 mm; and a cell's time (s)."""
    if os.path.exists(CURVE):
        c = json.load(open(CURVE))
        return np.array(c['z']), np.array(c['F']), c['tauc']
    d, T = design()
    Lf = fill_ladder(T, 1 << 12)
    z = np.arange(0.0, 0.3001, 0.005)
    F = np.array([0.0] + [2 * Lf.solve(U_REL, float(z_), 12)['Fz'] / (12 * T.tau) for z_ in z[1:]])
    o = T.solve(U_REL, d['z_eq'])
    tauc = o['Le'] / T.R_at(2 * math.pi * d['f1'], math.pi * T.pitch / T.tau)
    json.dump(dict(z=z.tolist(), F=F.tolist(), tauc=tauc), open(CURVE, 'w'))
    return z, F, tauc


def e_run(v0=U_REL, t_end=10.0, dt=5e-4, margin=1.25, waves=((3e-3, None, 0.0),), launch=None, lose=None, open_len=None, step=None, load_swing=0.0, rec=None, damp=True):
    """The spacecraft and the sled's frame as one stiff body that moves toward and away from the walls' middle line and
    tips; under it E_ST carriers of magnets, each on the ladders' push-back curve and tied to the frame by a spring as
    stiff as the ladders and a damper (SIM, L8).  margin: the ladders' most push over the release load (the curve is
    scaled with it).  lose: (time, share) of the magnets lost.  open_len: a length of ladder that is open (m), met 2 s
    in.  step: the walls out of line by this much (m) from 2 s in.  load_swing: the load swinging by this share at the
    bounce's own frequency.  launch: (t, v, t0) of a launch to follow.
    Returns the largest offset of any carrier from the middle line (m), the offset at which the push is greatest, and
    whether every carrier stayed inside it."""
    d, T = design()
    z, F, tauc = push_curve()
    F = F * margin / (F.max() / d['load'])
    z_top = float(z[int(np.argmax(F))])
    h_ = z[1] - z[0]
    M1 = M_SC / L_CRAFT + M_REST
    xs = (np.arange(E_ST) + 0.5) / E_ST * ZONE - ZONE / 2
    ds = ZONE / E_ST
    mc = d['m_mag'] * ds
    M = M1 * ZONE; J = M * ZONE ** 2 / 12
    k2 = d['stiff'] * ds; c2 = (E_C2 if damp else 0.0) * ds
    k1 = d['stiff']
    fb = math.sqrt(k1 * k2 / ds / (k1 + k2 / ds) / M1) / (2 * math.pi)
    steps = int(t_end / dt)
    if launch is not None:
        v_all = np.interp(launch[2] + np.arange(steps) * dt, np.asarray(launch[0], float), np.asarray(launch[1], float))
    v = v0
    wv = [(A, (v0 / fb if lam is None else lam), ph) for A, lam, ph in waves]

    def push(zz, vv, keep):
        az = np.minimum(np.abs(zz), z[-1] - 1e-9)
        i = (az / h_).astype(int)
        f = F[i] + (F[i + 1] - F[i]) * (az - z[i]) / h_
        wt = math.pi * vv / T.tau * tauc
        return np.sign(zz) * f * keep * (wt * wt / (1 + wt * wt)) * ds
    a = r44.a_net(v)
    z0 = float(np.interp((M1 + d['m_mag']) * abs(a), F[:int(np.argmax(F)) + 1], z[:int(np.argmax(F)) + 1])) * (1 if a >= 0 else -1)
    zc = np.full(E_ST, z0); vc = np.zeros(E_ST)
    zf = z0 + M1 * a * ds / k2; vf = 0.0; th = 0.0; thd = 0.0
    x = 0.0
    keep = np.ones(E_ST)
    worst = 0.0; ok = True; out = []
    lost_at = None
    for i in range(steps):
        t = i * dt
        if launch is not None:
            v = float(v_all[i])
        a = r44.a_net(v) * (1 + load_swing * math.sin(2 * math.pi * fb * t))
        X = x + xs
        hw = sum(A * np.sin(2 * math.pi * X / lam + ph) for A, lam, ph in wv) if wv else np.zeros(E_ST)
        if step is not None:
            hw = hw + np.where(X > v0 * 2.0, step, 0.0)
        if lose is not None and t >= lose[0]:
            keep = np.full(E_ST, 1.0 - lose[1])
        kk = keep
        if open_len is not None:
            kk = keep * np.where((X > v0 * 2.0) & (X < v0 * 2.0 + open_len), 0.0, 1.0)
        off = zc - hw
        f2 = k2 * (zf + th * xs - zc) + c2 * (vf + thd * xs - vc)
        fl = push(off, v, kk)
        vc += (a + (f2 - fl) / mc) * dt; zc += vc * dt
        vf += (a - f2.sum() / M) * dt; zf += vf * dt
        thd += (-(f2 * xs).sum() / J) * dt; th += thd * dt
        x += v * dt
        w_ = float(np.abs(off).max())
        if t > (1.0 if launch is None else 0.0):
            worst = max(worst, w_)
        if w_ > z[-1] - 0.01:
            ok = False; lost_at = t
            break
        if rec is not None and i % rec == 0:
            out.append((t, v, float(off.mean()), w_))
    return dict(worst=worst, z_top=z_top, held=ok and worst < z_top, inside=worst < z_top, lost_at=lost_at, fb=fb, z0=z0, rec=out)


def part_erun():
    """The launch from the hand-over to the release, on the ladders."""
    if os.path.exists(ERUN):
        return
    D = series()
    i0 = int(np.searchsorted(D['v'], 120.0))
    t0 = float(D['t'][i0])
    rng = np.random.default_rng(7)
    waves = tuple((1e-3, lam, float(rng.uniform(0, 6.28))) for lam in (300.0, 1e3, 3e3, 1e4, 3e4, 1e5, 3e5, 1e6))
    w0 = time.time()
    r = e_run(float(D['v'][i0]), t_end=float(D['t'][-1]) - t0, waves=waves, launch=(D['t'], D['v'], t0), rec=4000)
    r['wall'] = time.time() - w0; r['t0'] = t0
    json.dump(r, open(ERUN, 'w'))
    print('ERUN %.0f s, held %s, worst offset %.1f mm of %.1f' % (r['wall'], r['held'], r['worst'] * 1e3, r['z_top'] * 1e3), flush=True)


def margin_designs():
    """Round 42's design again for other margins and tapes (its own sizing, with its rule for the margin changed for the
    call and put back), and the launch for each (SIM)."""
    p = os.path.join(LOGS, 'margin_designs.json')
    if os.path.exists(p):
        return json.load(open(p))
    D42 = jload('partD.json', r42.LOGS)
    bare = D42['bare']['m_mag']
    out = {}
    keep = r42.RATIO
    try:
        for tname, tape in (('tape A at 20 K', r42.SST_20), ('tape B at 20 K', r42.FF_20)):
            for mg in (1.25, 1.5, 2.0):
                r42.RATIO = mg
                d = r42.design(tape)
                if d is None:
                    out['%s|%.2f' % (tname, mg)] = None; continue
                T = d['T']
                o = T.solve(U_REL, d['z_eq'])
                extra = (d['m_mag'] - bare) * ZONE
                L = r40.launch(U_REL, sled_kgm=M_REST + bare, extra_t=extra / 1e3, brake=False)
                out['%s|%.2f' % (tname, mg)] = dict(NI=d['NI'], B=d['B_peak'], m_mag=d['m_mag'], tape_km=d['tape_km'], z_eq=d['z_eq'], z_peak=d['z_peak'], I=o['I'], drag=d['drag'], stiff=d['stiff'],
                                                     loaded=(M_REST + bare) * L_SLED + extra + M_SC, minutes=L['minutes'], heat_K=o['heat'] * ZONE / U_REL / (T.kg * AL['c']))
    finally:
        r42.RATIO = keep
    json.dump(out, open(p, 'w'), default=float)
    return out


def part_e():
    log = Log('partE_sled_in_time.txt')
    d, T = design()
    z, F, tauc = push_curve()
    aR = a_at(U_REL)
    log('Part E.  The sled on the ladders, run in time (SIM, L8).  The spacecraft and the sled\'s frame are one stiff body, %.0f kg on each meter, that moves' % (M_SC / L_CRAFT + M_REST))
    log('toward and away from the walls\' middle line and tips.  Under it are %d carriers of magnets (%.0f kg on each meter), each on the ladders\' push-back' % (E_ST, d['m_mag']))
    log('curve and tied to the frame by a spring as stiff as the ladders and a damper (round 43 Part C).  The curve is this round\'s (Part B), out to 300 mm:')
    log('   offset mm : ' + ' '.join('%6.0f' % (x * 1e3) for x in z[::5]))
    log('   push kN/m : ' + ' '.join('%6.0f' % (f / 1e3) for f in F[::5]))
    log('It is greatest at %.0f mm, falls beyond, and turns into a push the wrong way beyond about %.0f mm.  A carrier that passes the peak is on its way out.' % (
        z[int(np.argmax(F))] * 1e3, 1e3 * float(z[int(np.argmax(F)) + int(np.argmax(F[int(np.argmax(F)):] < 0))])))
    log('The walls are not straight: waves in their middle line [ASSUMED sizes, as in rounds 43 and 44].')
    log()
    out = {}
    if os.path.exists(ERUN):
        r = json.load(open(ERUN))
        rec = np.array(r['rec'])
        out['launch'] = {k_: r[k_] for k_ in ('worst', 'z_top', 'held', 'wall')}
        log('1. THE LAUNCH FROM THE HAND-OVER (120 m/s) TO THE RELEASE (%.0f s of computing).  Eight waves of 1 mm each in the walls, from 300 m to 1,000 km long.' % r['wall'])
        log('   %s.  The largest offset of any carrier was %.1f mm; the push is greatest at %.0f mm.' % ('Every carrier stayed inside the peak, all the way' if r['held'] else 'NOT HELD', r['worst'] * 1e3, r['z_top'] * 1e3))
        log('   %10s %10s %14s %16s' % ('time min', 'speed m/s', 'mean offset mm', 'largest offset mm'))
        for k_ in np.linspace(0, len(rec) - 1, 14).astype(int):
            log('   %10.1f %10.0f %14.1f %16.1f' % ((rec[k_, 0] + r['t0']) / 60, rec[k_, 1], rec[k_, 2] * 1e3, rec[k_, 3] * 1e3))
        near = rec[np.abs(rec[:, 1] - V_ZERO) < 300.0]
        log()
        log('2. THROUGH THE ORBITAL VELOCITY.  The load passes through nothing there, and with it the ladders\' current.  Toward and away from the casing the')
        log('   ladders do NOT lose their hold: their push goes with the offset whatever the load, %.0f MN/m for each meter near the middle line.  The magnets' % ((F[1] - F[0]) / (z[1] - z[0]) / 1e6))
        log('   cross the middle line from the Earth\'s side to the outer side.  Within 300 m/s of the orbital velocity the largest offset in the run was %.1f mm.' % (near[:, 3].max() * 1e3 if len(near) else float('nan')))
        log('   What is lost there is the hold ACROSS the wall (item 5).')
    else:
        log('1. THE LAUNCH: not run (part ERUN).')
    log()
    log('3. THE MARGIN IN MOTION, at the release (30 km/s, 12.6 g), 10 s each.  The largest offset of any carrier, against the offset where the push is')
    log('   greatest (%.0f mm).  "LOST": a carrier went past it and out.' % (z[int(np.argmax(F))] * 1e3))
    tests = [('still walls, steady load', dict(waves=())),
             ('walls waving 3 mm at the bounce\'s own length', dict()),
             ('the same, no dampers', dict(damp=False)),
             ('walls waving 3 mm, 1 km long', dict(waves=((3e-3, 1e3, 0.0),))),
             ('the load swinging 3 %', dict(waves=(), load_swing=0.03)),
             ('the load swinging 10 %', dict(waves=(), load_swing=0.10)),
             ('walls waving 3 mm and the load swinging 10 %', dict(load_swing=0.10)),
             ('a fifth of the magnets lost at the release', dict(waves=(), lose=(2.0, 0.2))),
             ('a tenth of the magnets lost', dict(waves=(), lose=(2.0, 0.1))),
             ('25 m of ladder open', dict(waves=(), open_len=25.0)),
             ('100 m of ladder open', dict(waves=(), open_len=100.0)),
             ('1 km of ladder open', dict(waves=(), open_len=1000.0)),
             ('the walls out of line by 10 mm', dict(waves=(), step=0.010)),
             ('the walls out of line by 30 mm', dict(waves=(), step=0.030))]
    log('   %-50s | %18s %18s %18s' % ('', 'margin 1.25', 'margin 1.5', 'margin 2.0'))
    for name, kw in tests:
        cells = []
        for mg in (1.25, 1.5, 2.0):
            r_ = e_run(margin=mg, **kw)
            out['%s|%.2f' % (name, mg)] = {k_: r_[k_] for k_ in ('worst', 'z_top', 'held', 'lost_at', 'z0')}
            cells.append('%18s' % ('LOST at %.2f s' % r_['lost_at'] if r_['lost_at'] is not None else ('%.1f mm%s' % (r_['worst'] * 1e3, '' if r_['inside'] else ' PAST PEAK'))))
        log('   %-50s | %s' % (name, ' '.join(cells)))
    log('   (the steady offset is %.0f, %.0f and %.0f mm for the three margins.)' % tuple(out['still walls, steady load|%.2f' % mg]['z0'] * 1e3 for mg in (1.25, 1.5, 2.0)))
    log()
    md = margin_designs()
    log('   WHAT A LARGER MARGIN COSTS (round 42\'s own sizing with the margin changed; the launches are SIM).  Paul: "Will increasing the magnetic field')
    log('   increase the margin?"  Yes: the push goes as the square of the magnets\' current.')
    log('   %-16s %6s | %9s %7s %10s %10s | %10s %9s | %9s %9s %10s %10s' % ('', 'margin', 'MA-turns', 'T', 'tape km', 'magnets', 'loaded t', 'launch', 'offset mm', 'rail kA', 'drag N/m', 'pass K'))
    for key, v_ in md.items():
        tn, mg = key.split('|')
        if v_ is None:
            log('   %-16s %6s | the windings do not close' % (tn, mg)); continue
        log('   %-16s %6s | %9.2f %7.1f %10.0f %7.0f kg | %10.0f %5.1f min | %9.1f %9.0f %10.0f %10.1f' % (tn, mg, v_['NI'] / 1e6, v_['B'], v_['tape_km'] * ZONE, v_['m_mag'], v_['loaded'] / 1e3,
                                                                                               v_['minutes'], v_['z_eq'] * 1e3, v_['I'] / 1e3, v_['drag'], v_['heat_K']))
    log('   (MA-turns in a winding; the largest field in it; tape under the spacecraft; magnets on each meter under the spacecraft; then, for the ladder at')
    log('   the release load: where the magnets ride, the rail\'s current, the drag on a meter, and the mean warming of a pass.)  The hand reasoning is')
    log('   right: with stronger magnets the ladder carries LESS current for the same load, so its drag and its heat fall.')
    lay = jload('partD.json', r42.LOGS)['layouts']
    log('   OTHER WAYS TO MORE PUSH FOR THE SAME MAGNETS\' CURRENT (round 42 Part D\'s layouts, at its margin of 1.25; magnets and track on each meter):')
    for name in ('2 walls, 0.5 m (carried)', '2 walls, 0.8 m', '4 walls, 0.5 m', '4 walls, 0.3 m'):
        if name in lay and lay[name]:
            l_ = lay[name]
            log('      %-26s magnets %5.0f kg, %.1f T; ladders %.1f kg and walls %.1f kg' % (name, l_['m_mag'], l_['B_peak'], l_['coil_kgm'], l_['fin_kgm']))
    log('   Taller magnets or more walls lower the field for the same push, at more metal on the ring; less room does the same and leaves less room.')
    log()
    side = jload('partD.json', r42.LOGS).get('side', {})
    log('5. ACROSS THE TRACK, between the two faces of a wall.  The currents in the ladder push the magnets on each face away, so the sled is held to the')
    log('   middle between them, by a push that goes with the square of the ladders\' current.  Round 42\'s figures for that hold, for each meter:')
    log('   ' + '; '.join('%s m/s: %s' % (k_, ('%.2f MN/m' % (v_ / 1e6)) if isinstance(v_, (int, float)) else str(v_)) for k_, v_ in list(side.items())[:6]))
    log('   At the orbital velocity the current is nothing and so is the hold.  The magnets then have %.0f mm of room on each side and nothing pushing them' % (r42.D_CLEAR * 1e3))
    log('   either way.  What holds the sled there is the motors in the walls of the track, by control or by running both past 90 degrees (round 43 Parts W')
    log('   and D: up to 2.6 kN on each meter of sled for a tenth of the thrust, or 5.4 kN/m for each meter with no control).  STOPS: there is nothing a')
    log('   magnet\'s cryostat can touch at 7 km/s and live.  The stop is the room itself, 50 mm, and the motors\' hold.  NOT RUN in time.')
    jsave(out, 'partE.json')
    log.close()


# ----------------------------------------------------------------------------------------------------------------------
# PART G: what it comes to
# ----------------------------------------------------------------------------------------------------------------------
POT = 0.5                 # insulation and potting on the cables, as a share of the aluminium's mass [ASSUMED]


def part_g():
    log = Log('partG_what_it_comes_to.txt')
    d, T = design()
    A, B, C, Dd = jload('partA.json'), jload('partB.json'), jload('partC.json'), jload('partD.json')
    D42 = jload('partD.json', r42.LOGS)
    H1, H2 = heat_for(T.ac), heat_for(2 * T.ac)
    # round 42's own sizing with rails of twice the section (which also stands the magnets further off), at its margin and at 1.5
    res = {}
    keep = r42.RATIO
    try:
        for mg in (1.25, 1.5):
            r42.RATIO = mg
            dd = r42.design(r42.SST_20, ac=2 * T.ac)
            bare = H2['rest']['m_mag']
            extra = (dd['m_mag'] - bare) * ZONE
            L = r40.launch(U_REL, sled_kgm=M_REST + bare, extra_t=extra / 1e3, brake=False)
            res[mg] = dict(m_mag=dd['m_mag'], B=dd['B_peak'], NI=dd['NI'], loaded=(M_REST + bare) * L_SLED + extra + M_SC, minutes=L['minutes'], drag=dd['drag'], tape_km=dd['tape_km'] * ZONE)
    finally:
        r42.RATIO = keep
    al = H2['craft']['coil_kgm'] * (1 + POT)
    track = al + A['wall_kgm']
    t_amb = T_AMB - 273.15
    log('Part G.  What it comes to.  Round 42\'s row for the ladders, with what this round found to be needed: cables of 0.1 mm strands in place of strips,')
    log('rails of twice the section, walls of glass fibre sized against buckling, and the rest of the sled counted in the drag and the heat.')
    log()
    log('   %-46s | %-34s | %-60s' % ('', 'round 42', 'with this round\'s changes'))
    for name, a_, b_ in (
            ('the ladder\'s metal, each meter of ring', '%.1f kg of aluminium strip' % d['coil_kgm'], '%.1f kg of aluminium in cables of 0.1 mm strands' % H2['craft']['coil_kgm']),
            ('the cables\' insulation and potting', 'not counted', '%.1f kg [ASSUMED: half the metal\'s mass]' % (al - H2['craft']['coil_kgm'])),
            ('the walls', '%.1f kg of carbon fibre, 7.6 mm' % d['fin_kgm'], '%.1f kg of glass fibre, %.1f mm' % (A['wall_kgm'], A['t_wall'] * 1e3)),
            ('the walls\' foot, the cables\' seats, the joints', 'not counted', 'NOT SIZED'),
            ('the track in all', '%.1f kg' % (d['coil_kgm'] + d['fin_kgm']), '%.0f kg, and what is not sized' % track),
            ('magnets under the spacecraft, margin 1.25', '%.0f kg, %.1f T, %.2f MA-turns' % (d['m_mag'], d['B_peak'], d['NI'] / 1e6), '%.0f kg, %.1f T, %.2f MA-turns' % (res[1.25]['m_mag'], res[1.25]['B'], res[1.25]['NI'] / 1e6)),
            ('the same at a margin of 1.5', '', '%.0f kg, %.1f T, %.2f MA-turns' % (res[1.5]['m_mag'], res[1.5]['B'], res[1.5]['NI'] / 1e6)),
            ('loaded sled, launch (SIM)', '%.0f t, %.1f min' % (D42['loaded'] / 1e3, D42['minutes']), '%.0f t, %.1f min (margin 1.25); %.0f t, %.1f min (1.5)' % (res[1.25]['loaded'] / 1e3, res[1.25]['minutes'], res[1.5]['loaded'] / 1e3, res[1.5]['minutes'])),
            ('drag at the release, the whole sled', '%.0f kN, %.2f %% of the thrust' % (d['drag'] * ZONE / 1e3, 100 * d['drag'] * ZONE / r42.THRUST_END),
             '%.0f kN, %.2f %% of the thrust' % (H2['drag_all'] / 1e3, 100 * H2['drag_all'] / r42.THRUST_END)),
            ('hottest cable, a pass and a launch', '13 K a pass (the mean)', '%.0f K and %.0f K (a rung; a rail %.0f and %.0f K)' % (H2['rung_pass'], H2['rung_launch'], H2['rail_pass'], H2['rail_launch'])),
            ('the joints of rung to rail', 'not counted', 'NOT DESIGNED; hottest place, NOT KNOWN'),
            ('margin', '1.25', '%.2f standing still (Part B); in motion see Part E' % B['margin'])):
        log('   %-46s | %-34s | %-60s' % (name, a_, b_))
    log()
    log('   The drag at the release in parts (kN), round 42\'s rails and the doubled rails:')
    for name, key, sub in (('the load under the spacecraft', 'craft', 'drag'), ('the strands under the spacecraft', 'craft', 'strand_drag'), ('the load under the rest of the sled', 'rest', 'drag'),
                           ('the strands under the rest of the sled', 'rest', 'strand_drag')):
        log('      %-42s %8.0f %8.0f' % (name, H1[key][sub] / 1e3, H2[key][sub] / 1e3))
    log('      %-42s %8.0f %8.0f   (%.2f %% and %.2f %% of the thrust; round 42 had %.0f kN, the first row alone)' % ('in all', H1['drag_all'] / 1e3, H2['drag_all'] / 1e3, 100 * H1['drag_all'] / r42.THRUST_END,
                                                                                                         100 * H2['drag_all'] / r42.THRUST_END, d['drag'] * ZONE / 1e3))
    log('   A metal deck under the spacecraft\'s magnets would add %.0f kN (Part D); the deck is taken as not metal there.' % (Dd['deck'] * ZONE / 1e3))
    log('   With round 42\'s rails a rail warms %.0f K in a pass and %.0f K in a launch, to about %.0f C; with the doubled rails %.0f C (Part C).' % (
        H1['rail_pass'], H1['rail_launch'], C['t_rail'] - 273.15, C['t_rail'] - H1['rail_launch'] + max(H2['rail_launch'], H2['rung_launch']) - 273.15))
    rg = r37.ring_for(12000.0 + track)
    rg0 = r37.ring_for(12000.0 + d['coil_kgm'] + d['fin_kgm'])
    log('   The ring that carries a 12,000 kg/m casing and this track: %.0f kg/m, %.0f Mt (with round 42\'s %.1f kg of track: %.0f kg/m and %.0f Mt).' % (
        rg['m_ring'], rg['M_ring'] / 1e9, d['coil_kgm'] + d['fin_kgm'], rg0['m_ring'], rg0['M_ring'] / 1e9))
    jsave(dict(track=track, al=al, wall=A['wall_kgm'], res={str(k_): v for k_, v in res.items()}, H1=H1, H2=H2, ring=float(rg['M_ring']), m_ring=float(rg['m_ring'])), 'partG.json')
    log.close()


PARTS.update(ERUN=part_erun, E=part_e, G=part_g)
PARTS = {k: PARTS[k] for k in ('CHK', 'B', 'A', 'C', 'D', 'ERUN', 'E', 'G')}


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
