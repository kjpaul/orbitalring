#!/usr/bin/env python3
"""
Round 48, Part D item 3: the loading place's lift and hand-over, run in time for the sled as a body, with its hold
across the track.
Book: Orbital Ring Engineering, Volume I: Chapters 7 and 10 (a study; no default is changed, the book is not edited).
Run: python tools/round48_loading_place.py [part ...]
     parts: LAD CHK RUN D3 (default: all of these, in that order; each reads what the ones before it kept)
            LAD  the corrected ladder at low speed: its push, drag, heat and hold across the track, and the model of it
                 that the run in time uses (partD3_ladder.txt / .json)
            CHK  the stepper on cases with a known answer, and round 44's hand-over table again (partD3_checks.txt / .json)
            RUN  every run in time of the sled as a body (kept in partD3_runs.json; D3 reads them)
            D3   the sizes, the tables and the findings (partD3_loading_place.txt / partD3.json)
Environment: ORBITAL_RING_ALT_KM, ORBITAL_RING_CABLE, ORBITAL_RING_HW_KGM (the ring, through ring_altitude.py)

Brief: Vol_III/Claude_Code_instructions_round48_cryogens_and_lsm_stator_2026-12-15.md, Part D item 3.
Section: runs/round48_logs/section_loading_place.md.  Formulas: runs/round48_logs/derivations_loading_place.md (P1 to P9).

Uses the tools of rounds 42 to 45 as they stand: round 42's sizing of the ladder (design, wall, side_stiffness), round
44's floor (floor) and its hand-over run for the check (lad_table, e_run), round 45's ladder wave by wave (Ladder).
New here:
  the ladder's currents in time   the ladder as one circuit for each stretch of the sled, with the time its currents
                                  take to build and to die (P3), set against round 45's wave-by-wave ladder (P4)
  the sled as a body              a chain of pieces 10 m long that bend against each other, 10 km of it, moving toward
                                  and away from the floor and across the track; the spacecraft's stretch stiff or not
                                  (P1, P2); the magnets on carriers with round 45's spring and damper
  the hold across the track       the floor's push off the middle (round 43's Q2), the motor's own pull to its walls
                                  and its push by control (Q5), the ladders' hold between a wall's two faces (P5)
Nothing of a launch's thrust or profile is assumed: every speed, thrust and acceleration is read from a run of
lsm_simulation.py for this sled.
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

import round45_ladder_check as r45

r44, r43 = r45.r44, r45.r43
r42, r40, r37 = r45.r42, r45.r40, r45.r37
LOGS = os.path.join(ROOT, 'runs', 'round48_logs')
os.makedirs(LOGS, exist_ok=True)
MU0, G0 = r43.MU0, r43.G0
M_SC, L_SLED, L_RING = r43.M_SC, r43.L_SLED, r43.L_RING
M_REST, L_CRAFT, ZONE, U_REL, V_ZERO = r43.M_REST, r43.L_CRAFT, r43.ZONE, r43.U_REL, r43.V_ZERO
AL = r42.AL
TAU = r42.D_TAU                    # m, the pole pitch of the bearing's magnets
ROOM_WALL = r42.D_CLEAR            # m, the room between a magnet's cryostat and a wall (round 42)
ROOM_FLOOR = r43.CLEAR             # m, the room between the sled's cryostat and the floor's, magnets on the middle line (round 43, Paul)
E_REST = r44.E_REST                # m, how far below the middle line the magnets sit while the sled rests on the floor (round 44) [ASSUMED there]
V1_44, V2_44 = r44.E_V1, r44.E_V2  # m/s, round 44's hand-over
MARGIN = 1.5                       # the ladders' margin that round 45 carries
E_C2 = r45.E_C2                    # N s/m for each meter: round 45's damper between the magnets' carriers and the frame
# ---- the sled's frame as a beam (P2)
M_FRAME = 250.0                    # kg/m, the sled's structural frame (lsm_config.py, the breakdown of the 525 kg/m)
E_CF, RHO_CF = r37.E_CF, r37.RHO_CF  # Pa and kg/m3: the repository's carbon fibre (round 37, from tools/round14_truss_spreader.py)
CHORD_SHARE = 0.5                  # share of the frame's mass that lies in its chords [ASSUMED]
H_FRAME = 1.0                      # m, the frame's depth toward and away from the floor [ASSUMED]
B_FRAME = 8.0                      # m, the frame's width across the track [ASSUMED: the floor's width]
# ---- the motor across the track (Q5 on lsm_config.py's figures)
E_MAX = math.acos(0.9)             # rad: the most one wall's angle is moved up and the other's down [ASSUMED: a tenth of the thrust given up at the limit, round 43's figure]
KP_OVER = 3.0                      # the control's spring over what pushes the sled off the middle at that place [ASSUMED]
ZETA = 0.7                         # the control's damping as a share of critical [ASSUMED]
DELAY = 0.005                      # s between the sled's place being read and the motor's push changing [ASSUMED]
L_CTRL = 100.0                     # m: the length of sled that one stretch of stator reads and pushes as one [ASSUMED]
ETA_FRAME = 2 * 0.01 / (2 * math.pi * 50.0)   # s: the frame's own damping, 1 % of critical for a bending wave at 50 Hz and in proportion to the frequency [ASSUMED]
MU_PAD = 0.3                       # friction of the sled on its rests [ASSUMED]
W_PAD = 60.0                       # rad/s: how stiff the rests are, as the bounce of the sled on them [ASSUMED; 2 mm of give]
trapz = getattr(np, 'trapezoid', None) or np.trapz


class Log(r37.Log):
    def __init__(self, name):
        self.path = os.path.join(LOGS, name)
        self.f = open(self.path, 'w', encoding='utf-8')
        self('%s   (tools/round48_loading_place.py, %s)' % (name, time.strftime('%Y-%m-%d %H:%M')))


def jsave(obj, name):
    json.dump(obj, open(os.path.join(LOGS, name), 'w'), indent=1, default=float)


def jload(name, folder=None):
    return json.load(open(os.path.join(folder or LOGS, name)))


def have(name):
    return os.path.exists(os.path.join(LOGS, name))


# ----------------------------------------------------------------------------------------------------------------------
# THE DESIGNS: round 45's corrected ladder (rails of twice the section; a margin of 1.5 under the spacecraft, round 42's
# 1.25 along the rest of the sled, as round 45 Part G carries them), round 44's floor sized again for that sled, and the
# launch of that sled from lsm_simulation.py.
# ----------------------------------------------------------------------------------------------------------------------
_D = {}


def _track(ac, wm, wmy, NI):
    T = r42.wall(1e6, r42.D_CLEAR, r42.D_HM, r42.D_TAU, ac, wm, AL, r42.D_PER_POLE, 2, True, wmy, r42.D_HC, r42.D_KIND, r42.D_AR)
    T.NI = NI
    return T


def designs():
    """The two sets of ladder magnets: under the spacecraft's 240 m (margin 1.5) and along the rest (margin 1.25), both
    on rails of twice round 42's section.  Round 42's own sizing; its margin is changed for the call and put back."""
    if 'd' in _D:
        return _D['d']
    name = 'partD3_designs.json'
    ac = 2 * r42.D_AC
    if not have(name):
        keep = r42.RATIO
        try:
            r42.RATIO = MARGIN
            dc = r42.design(r42.SST_20, ac=ac)
        finally:
            r42.RATIO = keep
        db = r42.design(r42.SST_20, ac=ac, load_kgm=r42.M_SLED_REST)
        d0 = r42.design(r42.SST_20)
        jsave({k: {q: d[q] for q in ('NI', 'wm', 'wmy', 'm_mag', 'load', 'z_eq', 'z_peak', 'L_peak', 'stiff', 'B_peak', 'coil_kgm', 'gy', 'tape_km')} for k, d in (('craft', dc), ('rest', db), ('r42', d0))}, name)
    J = jload(name)
    out = {}
    for k, a in (('craft', ac), ('rest', ac), ('r42', r42.D_AC)):
        d = dict(J[k]); d['T'] = _track(a, d['wm'], d['wmy'], d['NI']); d['ac'] = a; d['n_fin'] = 2
        out[k] = d
    _D['d'] = out
    return out


def floors():
    """Round 44's floor (8 m wide, a pole every 2 m, the current held by its supply) sized for this sled, and round 44's
    own for the check."""
    if 'f' in _D:
        return _D['f']
    a0 = a_rest()
    d = designs()
    fl = r44.floor(kappa=None, a=a0, load_kgm=M_SC / L_CRAFT + M_REST + d['craft']['m_mag'])
    flb = r44.floor(kappa=None, a=a0, load_kgm=M_REST + d['rest']['m_mag'])
    _D['f'] = (fl, flb)
    return _D['f']


def the_launch():
    """The launch of the mixed arrangement's sled with round 45's magnets, from lsm_simulation.py (SIM), with its series.
    Round 40's helper is used as it stands; its folder is pointed at this round's logs for the call and put back."""
    if 'L' in _D:
        return _D['L']
    d = designs(); fl, flb = floors()
    bare = d['rest']['m_mag'] + flb['m_sled']
    sled_kgm = M_REST + bare
    extra = (d['craft']['m_mag'] + fl['m_sled'] - bare) * ZONE
    keep = r40.LOGS
    try:
        r40.LOGS = LOGS
        L = r40.launch(U_REL, sled_kgm=sled_kgm, extra_t=extra / 1e3, brake=True, csv_out=True)
    finally:
        r40.LOGS = keep
    L.update(sled_kgm=sled_kgm, extra=extra, sled=sled_kgm * L_SLED + extra, loaded=sled_kgm * L_SLED + extra + M_SC)
    _D['L'] = L
    return L


def a_rest():
    return r40.a_rest()


def a_net(v):
    """Outward acceleration at the speed v over the casing (m/s2), from this sled's launch (SIM); minus below the
    orbital velocity."""
    L = the_launch()
    return float(np.interp(v, L['s_v'], L['s_a_radial_net']))


def delta_launch():
    """The angle at which lsm_simulation.py runs its ruled stator while the thrust is the limit (its DELTA_MAX)."""
    import lsm_config as lsm
    return lsm.DELTA_MAX, lsm.TAU_P, lsm.F_PEAK_DESIGN, lsm.G_GAP, lsm.DELTA_TARGET


# ----------------------------------------------------------------------------------------------------------------------
# THE LADDER WAVE BY WAVE, with three things added to round 45's class (which is used as it stands): the currents for a
# source whose waves turn at another frequency than k v, the hold between a wall's two faces, and the push on magnets
# that bounce while they pass (P4, P5).
# ----------------------------------------------------------------------------------------------------------------------
class LadderX(r45.Ladder):
    def waves(self, v, src, dw=0.0):
        """Round 45's equations for the source `src` = (rail, rung), every wave turning at k v + dw.  Returns the rail
        and rung currents (waves x filaments)."""
        nr, ng = self.nr, self.ng
        n = nr + ng + 2
        w = self.k * v + dw
        sr, sg = src
        ar = np.arange(nr); ag = np.arange(ng)
        up = self.rail_of == 0
        u = np.zeros((self.m.size, n), dtype=complex)
        for c0 in range(0, self.m.size, 256):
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
        return u[:, :nr], u[:, nr:nr + ng]

    def _dz(self, z, n_poles, dz=1e-3):
        p, m = self.source(z + dz, n_poles), self.source(z - dz, n_poles)
        return (p[0] - m[0]) / (2 * dz), (p[1] - m[1]) / (2 * dz)

    def push(self, v, z, n_poles=40):
        """The push back toward the middle line on a row of n_poles magnets (N, this wall)."""
        Ir, Ig = self.waves(v, self.source(z, n_poles))
        dr, dg = self._dz(z, n_poles)
        return -2 * self.N * float(np.sum((Ir * np.conj(dr)).real) + np.sum((Ig * np.conj(dg)).real))

    def side(self, v, z, n_poles=40, d=2e-3):
        """With the same magnets on both faces: how hard the ladder pushes the row back toward the middle between the
        faces for each meter the sled moves across the wall (N/m, this wall, the whole row).  The two faces' flux is
        S1(gy + dy) + S1(gy - dy), so its change with dy is 2 S1'' dy (P5)."""
        Ir, Ig = self.waves(v, self.source(z, n_poles))
        s0 = self.source(z, n_poles, both=False)
        sp = self.source(z, n_poles, both=False, dgy=d); sm = self.source(z, n_poles, both=False, dgy=-d)
        pr = 2 * (sp[0] + sm[0] - 2 * s0[0]) / d ** 2; pg = 2 * (sp[1] + sm[1] - 2 * s0[1]) / d ** 2
        return -2 * self.N * float(np.sum((Ir * np.conj(pr)).real) + np.sum((Ig * np.conj(pg)).real))

    def bounce(self, v, Om, n_poles=40):
        """Magnets that pass at the speed v and bounce about the middle line as exp(i Om t): the push back for each
        meter of bounce, complex (N/m, this wall, the whole row).  Its real part is a spring, its imaginary part over Om
        a damper (minus: the ladder feeds the bounce).  P4."""
        s1 = self._dz(0.0, n_poles)
        Im = self.waves(v, s1, -Om); Ip = self.waves(v, s1, +Om)
        Cm = np.sum(Im[0] * np.conj(s1[0])) + np.sum(Im[1] * np.conj(s1[1]))
        Cp = np.sum(Ip[0] * np.conj(s1[0])) + np.sum(Ip[1] * np.conj(s1[1]))
        return -self.N * (Cm + np.conj(Cp))


def fill(T, N=1 << 12):
    return LadderX(T, rail=('fill', {'gmr': T.gmd}), rung=(1, 1), N=N, rung_gmr=T.gmd)


LAD_V = (3.0, 5.0, 10.0, 20.0, 30.0, 50.0, 80.0, 100.0, 120.0, 150.0, 200.0, 300.0)
LAD_NP = 40                    # poles in the row for the tables


def one_pole(W):
    """The share of its full push that a single circuit gives at the speed W (in units of its own speed v_c)."""
    return W * W / (1 + W * W)


def bounce_one_pole(kinf, tau_c, om, Om):
    """The same bounce for one circuit of the time tau_c (FORMULA P3): kinf (1 - a / (a^2 + (om tau_c)^2)), a = 1 + i Om tau_c."""
    a = 1 + 1j * Om * tau_c
    return kinf * (1 - a / (a * a + (om * tau_c) ** 2))


def ladder_tables():
    """For each of the two sets of magnets on the corrected ladder: the push curve at 30 km/s out to 150 mm, the push,
    the drag and the hold across the track at low speed, the one-circuit model fitted to them, and where the heat is
    hottest.  All for each meter under the magnets and both walls.  Kept in partD3_ladder.json."""
    if 'lad' in _D:
        return _D['lad']
    name = 'partD3_ladder.json'
    if not have(name):
        d = designs()
        out = {}
        for key in ('craft', 'rest'):
            T = d[key]['T']
            Lf = fill(T)
            Lrow = LAD_NP * T.tau
            per = 2.0 / Lrow
            zc = np.arange(0.0, 0.1501, 0.0025)
            Pinf = np.array([0.0] + [Lf.push(U_REL, float(z_), 12) * 2.0 / (12 * T.tau) for z_ in zc[1:]])
            z0 = 0.002
            kz, dr, sd, hr, hg = [], [], [], [], []
            for v in LAD_V:
                o = Lf.solve(v, z0, LAD_NP)
                kz.append(o['Fz'] * per / z0); dr.append(o['drag'] * per)
                sd.append(Lf.side(v, z0, LAD_NP) * per)
                mean = o['drag'] / (T.kgm / AL['dens'])                     # J/m3, the pass's heat spread through all the metal of this wall
                hr.append(float(o['e_rail'].max()) / mean); hg.append(float(o['e_rung'].max()) / mean)
            kz, dr, sd = np.array(kz), np.array(dr), np.array(sd)
            V = np.array(LAD_V)
            best = None
            for vc in np.geomspace(5.0, 80.0, 600):                         # the one circuit's own speed, by least squares on the push
                f = one_pole(V / vc)
                k_ = float(np.sum(kz * f) / np.sum(f * f))
                e = float(np.sum((kz - k_ * f) ** 2))
                if best is None or e < best[0]:
                    best = (e, vc, k_)
            _, vc, kinf = best
            W = V / vc
            tau_c = T.tau / (math.pi * vc)
            # heat: P = Dp |a|^2 with |a|^2 = z^2 W^2 / (1 + W^2) in the steady state; P = drag x v
            Dp_v = dr * V / (z0 ** 2 * one_pole(W))
            Dp = float(np.sum(Dp_v[4:]) / len(Dp_v[4:]))
            kap_v = sd / (z0 ** 2 * one_pole(W))
            kap = float(np.mean(kap_v[4:]))
            # the same hold and push at larger offsets, to show how far the square law goes
            lin = {}
            for z_ in (0.001, 0.005, 0.010, 0.020):
                lin['%g' % z_] = dict(push=Lf.push(100.0, z_, LAD_NP) * per, side=Lf.side(100.0, z_, LAD_NP) * per)
            # the bounce, against the one circuit
            bn = []
            for v in (0.0, 10.0, 20.0, 40.0, 80.0, 120.0, 200.0):
                for f_hz in (0.6, 3.0, 8.0):
                    Om = 2 * math.pi * f_hz
                    H = Lf.bounce(v, Om, LAD_NP) * per
                    H1 = bounce_one_pole(kinf, tau_c, math.pi * v / T.tau, Om)
                    bn.append(dict(v=v, f=f_hz, K=H.real, c=H.imag / Om, K1=H1.real, c1=H1.imag / Om))
            out[key] = dict(z=zc.tolist(), Pinf=Pinf.tolist(), v=list(LAD_V), kz=kz.tolist(), drag=dr.tolist(), side=sd.tolist(), hot_rail=hr, hot_rung=hg, vc=vc, kinf=kinf, tau_c=tau_c,
                            Dp=Dp, Dp_v=Dp_v.tolist(), kap=kap, kap_v=kap_v.tolist(), lin=lin, bounce=bn, slope_inf=float(Pinf[1] / zc[1]), z0=z0,
                            kgm=T.kgm * 2, tau_42=float(T.solve(U_REL, 0.003)['Le'] / T.R_at(2 * math.pi * U_REL / (2 * T.tau), math.pi * T.pitch / T.tau)))
        jsave(out, name)
    _D['lad'] = jload(name)
    return _D['lad']


def flux_shape(lad):
    """g(z): the magnets' flux in the ladder against their offset, scaled so that g = z near the middle line and the
    push at full speed is kinf g g' (P3).  From the push curve at 30 km/s: g = sqrt(2 x sum of P dz / slope)."""
    z = np.array(lad['z']); P = np.array(lad['Pinf'])
    zf = np.linspace(0.0, z[-1], 601)
    Pf = np.interp(zf, z, P)
    E = np.concatenate([[0.0], np.cumsum(0.5 * (Pf[1:] + Pf[:-1]) * np.diff(zf))])
    g = np.sqrt(2 * E / lad['slope_inf'])
    gp = np.gradient(g, zf)
    gp[0] = 1.0
    return zf, g, gp


# ----------------------------------------------------------------------------------------------------------------------
# THE SLED AS A BODY (P1, P2): a chain of pieces ds long.  For each piece: the frame's place z toward the Earth from the
# place where its magnets are on the ladders' middle line, the carrier's place zc, the place y across the track, and
# the ladder's current under it (a complex number, P3).
# ----------------------------------------------------------------------------------------------------------------------
def frame_ei():
    A = CHORD_SHARE * M_FRAME / RHO_CF
    return E_CF * A * H_FRAME ** 2 / 4.0, E_CF * A * B_FRAME ** 2 / 4.0


def floor_waves(fl):
    P = fl['P']
    w = P.p_n / P.p_n.sum()
    keep_ = w > 1e-6
    return P.k[keep_], w[keep_] / w[keep_].sum()


def build(loaded=True, stiff=True, ei_z=1.0, ei_y=1.0, ds=10.0):
    """The chain for the mixed arrangement's sled with round 45's magnets."""
    d = designs(); fl, flb = floors(); lad = ladder_tables()
    N = int(round(L_SLED / ds))
    s = (np.arange(N) + 0.5) * ds
    zone = np.abs(s - L_SLED / 2) < ZONE / 2
    craft = np.abs(s - L_SLED / 2) < L_CRAFT / 2
    m_c = np.where(zone, d['craft']['m_mag'], d['rest']['m_mag'])
    m_fr = M_REST + np.where(zone, fl['m_sled'], flb['m_sled']) + (M_SC / L_CRAFT if loaded else 0.0) * craft
    EIz, EIy = frame_ei()
    M = dict(N=N, ds=ds, s=s, zone=zone, craft=craft, m_c=m_c, m_fr=m_fr, EIz=EIz * ei_z, EIy=EIy * ei_y, rigid=(zone if (stiff and loaded) else None), carriers=True)
    kc, wc = floor_waves(fl); kb, wb = floor_waves(flb)
    nh = max(len(kc), len(kb))
    kk = np.zeros((nh, N)); ww = np.zeros((nh, N))
    for j in range(nh):
        kk[j] = np.where(zone, kc[j] if j < len(kc) else 0.0, kb[j] if j < len(kb) else 0.0)
        ww[j] = np.where(zone, wc[j] if j < len(wc) else 0.0, wb[j] if j < len(wb) else 0.0)
    M.update(fk=kk, fw=ww)
    # the floor's push and its push off the middle on a table of 1 mm steps (the sums of waves cost too much at every step)
    zg = np.linspace(-0.08, 0.09, 171); yg = np.linspace(-0.06, 0.06, 121)
    RT = np.zeros((2, zg.size, yg.size)); ST = np.zeros_like(RT)
    for q_, (k_, w_) in enumerate(((kb, wb), (kc, wc))):
        for kn, wn in zip(k_, w_):
            RT[q_] += wn * np.exp(kn * zg)[:, None] * np.cos(kn * yg)[None, :]
            ST[q_] += wn * np.exp(kn * zg)[:, None] * np.sin(kn * yg)[None, :]
    M['ftab'] = (zg, yg, RT.ravel(), ST.ravel(), zone.astype(int) * (zg.size * yg.size))
    for name in ('kinf', 'Dp', 'kap', 'tau_c'):
        M[name] = np.where(zone, lad['craft'][name], lad['rest'][name])
    zf, gc, gpc = flux_shape(lad['craft']); _, gb, gpb = flux_shape(lad['rest'])
    M.update(zf=zf, g=(gb, gc), gp=(gpb, gpc), iz=zone.astype(int))
    k2 = np.where(zone, d['craft']['stiff'], d['rest']['stiff'])
    M.update(k2=k2, c2=k2 * E_C2 / d['r42']['stiff'], coil_kgm=lad['craft']['kgm'], c_abs=0.0, table=None, clamp=False)
    return M


def body_run(M, t, v, x, F, anet, a0=None, share=None, t0=None, t_end=None, x_lo=-1e9, x_hi=1e9, dt=5e-4, rec=0.05, model='circuit', damp=True,
             ctrl=True, kp=KP_OVER, zeta=ZETA, delay=DELAY, e_max=E_MAX, ctrl_off=None, floor_err=0.0, y0=0.0, push=None, lateral=True, z_start=None, a_start=None,
             t_meas=0.0, f_stat=None, stop_touch=True, shapes=(), state=None, save=(), zc_start=None, l_ctrl=L_CTRL, eta=ETA_FRAME, y_noise=0.0):
    """One run in time (SIM, P1).  t, v, x, F: the launch's series (time, speed, distance, thrust), read at t >= 0;
    before that the sled stands.  anet: the outward acceleration against speed (two arrays).  share(t, v): the share of
    the weight that the floor is set to carry.  x_lo, x_hi: the floor's two ends along the track.
    model: 'circuit' the ladder's currents in time (P3); 'steady' the ladder's steady push at each speed, as rounds 44
    and 45 took it; 'table' round 44's table (the check).  ctrl_off: (kind, value), the control stops at that time ('t')
    or speed ('v').  floor_err: the floor's current off by this share under the spacecraft's stretch.  y0: the sled's
    place across the track at the start.  push: (newtons on the spacecraft's stretch, start, length of time).
    f_stat: the motor's most push on a meter with no thrust."""
    N, ds, s, zone = M['N'], M['ds'], M['s'], M['zone']
    carriers = M['carriers']
    m_c, m_fr = M['m_c'], M['m_fr']
    m_tot = m_fr + m_c
    a0 = a_rest() if a0 is None else a0
    w0 = m_tot * a0
    delta, tau_m, f_pk, _, _ = delta_launch()
    k_mot = math.pi / tau_m / math.tan(delta) / L_SLED                  # x thrust: the motor's own pull off the middle, N/m for each meter
    f_stat = f_pk / math.sin(delta) / L_SLED if f_stat is None else f_stat
    # what pushes each piece off the middle at the most, and the control's spring and damper there
    k_floor = w0 * np.sum(M['fk'] * M['fw'], axis=0)
    k_off = k_floor + k_mot * f_pk
    Kp = kp * k_off
    Kd = 2 * zeta * np.sqrt((Kp - k_off) * m_tot)
    nd = max(1, int(round(delay / dt)))
    ybuf = np.zeros((nd, N)); vbuf = np.zeros((nd, N))
    rigid = M['rigid']
    if rigid is not None:
        rr = s[rigid] - float(np.sum(s[rigid] * m_fr[rigid]) / np.sum(m_fr[rigid]))
    kcn = m_tot * W_PAD ** 2; ccn = 2 * m_tot * W_PAD
    d_fac = dt * M['c2'] * (1.0 / m_fr + 1.0 / m_c)
    d_imp = (d_fac >= 1.0) & (~rigid if rigid is not None else True)
    # ---- start
    z = np.full(N, E_REST + a0 / W_PAD ** 2) if z_start is None else np.array(z_start, float)
    vz = np.zeros(N)
    zc = z.copy() if not carriers else (z + m_c * a0 / M['k2'] if zc_start is None else np.array(zc_start, float))
    vzc = np.zeros(N)
    y = np.full(N, float(y0)); vy = np.zeros(N)
    if y_noise:
        y = y + y_noise * np.random.default_rng(3).standard_normal(N)
    nb = max(1, int(round(l_ctrl / ds)))
    if N % nb:
        nb = 1
    a = np.zeros(N, dtype=complex) if a_start is None else np.array(a_start, complex)
    if state is not None:                                                 # go on from a kept moment of another run
        z, vz, zc, vzc = (np.array(state[q_], float) for q_ in ('z', 'vz', 'zc', 'vzc'))
        y = np.array(state['y'], float) + float(y0); vy = np.array(state['vy'], float)
        a = np.array(state['a_re'], float) + 1j * np.array(state['a_im'], float)
        ybuf[:] = y; vbuf[:] = vy
    tau_c = M['tau_c']
    kept = {}
    t0 = float(t[0]) if t0 is None else t0
    t_end = float(t[-1]) if t_end is None else t_end
    steps = int(round((t_end - t0) / dt))
    every = max(1, int(round(rec / dt)))
    dX = ds
    X0 = float(x[0]) - 20 * dX
    nX = int((float(x[-1]) - float(x[0]) + L_SLED) / dX) + 60
    heat = np.zeros(nX)
    out = []; shp = {}
    big = dict(zc_zone=0.0, zc_rest=0.0, z_out=0.0, z_in=0.0, y_zone=0.0, y_rest=0.0, pitch=0.0, yaw=0.0, f_floor=0.0, f_lad_zone=0.0, f_lad_rest=0.0, f_side_floor=0.0, f_side_mot=0.0,
               f_ctrl_zone=0.0, f_ctrl_rest=0.0, f_side_lad=0.0, drag=0.0, e_used=0.0, need_zone=0.0, need_rest=0.0, t_y=None, t_zc=None, f_pad_side=0.0)
    touched = None; lost = None
    zi = np.where(zone)[0]; i_a, i_b = int(zi[0]), int(zi[-1])
    tt_ = np.asarray(t, float); vv_ = np.asarray(v, float); xx_ = np.asarray(x, float); FF_ = np.asarray(F, float)
    va_ = np.linspace(0.0, float(vv_.max()) + 1.0, 401)                   # the weight against the speed, on a short table (the launch's own series is 100,000 rows)
    ga_ = -np.interp(va_, np.asarray(anet[0], float), np.asarray(anet[1], float))
    kstat = max(1, int(round(0.005 / dt)))                                # the largest figures are looked for every 5 ms
    ctrl_on = bool(ctrl)
    gtab, gptab, zf = M['g'], M['gp'], M['zf']
    hz = zf[1] - zf[0]
    iz = M['iz']
    G = np.stack(gtab).ravel(); GP = np.stack(gptab).ravel()
    gbase = iz * zf.size
    tau2 = np.array([float(tau_c[~zone][0]) if (~zone).any() else float(tau_c[0]), float(tau_c[zone][0]) if zone.any() else float(tau_c[0])])
    ftab = M.get('ftab')
    if ftab is not None:
        zg_, yg_, RTf, STf, fbase = ftab
        zg0, zg1, hzg = float(zg_[0]), float(zg_[-1]) - 1e-9, float(zg_[1] - zg_[0])
        yg0, yg1, hyg, nyg = float(yg_[0]), float(yg_[-1]) - 1e-9, float(yg_[1] - yg_[0]), int(yg_.size)
    EIz, EIy = M['EIz'], M['EIy']

    def beam(u, EI):
        if N < 3 or EI == 0.0:
            return 0.0
        Mo = np.zeros(N + 2)
        Mo[2:N] = EI * (u[:-2] - 2 * u[1:-1] + u[2:]) / ds ** 2
        return -(Mo[:-2] - 2 * Mo[1:-1] + Mo[2:]) / ds ** 2

    for i in range(steps + 1):
        tm = t0 + i * dt
        if tm >= tt_[0]:
            vs = float(np.interp(tm, tt_, vv_)); xs = float(np.interp(tm, tt_, xx_)); Fs = float(np.interp(tm, tt_, FF_))
        else:
            vs, xs, Fs = 0.0, float(xx_[0]), 0.0
        gE = float(np.interp(vs, va_, ga_))                               # toward the Earth, m/s2
        om = math.pi * vs / TAU
        X = xs + s
        sh = share(tm, vs)
        shi = sh * ((X >= x_lo) & (X <= x_hi))
        cur = 1.0 + floor_err * zone
        if ftab is not None:
            qz = (np.clip(z, zg0, zg1) - zg0) / hzg; jz = qz.astype(int); qz -= jz
            qy = (np.clip(y, yg0, yg1) - yg0) / hyg; jy = qy.astype(int); qy -= jy
            i00 = fbase + jz * nyg + jy
            w00 = (1 - qz) * (1 - qy); w10 = qz * (1 - qy); w01 = (1 - qz) * qy; w11 = qz * qy
            Rf = np.take(RTf, i00) * w00 + np.take(RTf, i00 + nyg) * w10 + np.take(RTf, i00 + 1) * w01 + np.take(RTf, i00 + nyg + 1) * w11
            Sf = np.take(STf, i00) * w00 + np.take(STf, i00 + nyg) * w10 + np.take(STf, i00 + 1) * w01 + np.take(STf, i00 + nyg + 1) * w11
        else:
            zcl = np.clip(z, -0.5, 0.09)
            ex = np.exp(M['fk'] * zcl[None, :]) * M['fw']
            if lateral:
                Rf = np.sum(ex * np.cos(M['fk'] * y[None, :]), axis=0); Sf = np.sum(ex * np.sin(M['fk'] * y[None, :]), axis=0)
            else:
                Rf = np.sum(ex, axis=0); Sf = 0.0
        f_floor = shi * cur * w0 * Rf                                     # toward the outside, N on a meter
        f_sfl = shi * cur * w0 * Sf                                       # off the middle
        # ---- the ladder
        zq = zc if carriers else z
        vq = vzc if carriers else vz
        if model == 'table':
            vs_, zs_, Lt, Dt_ = M['table']
            lad = np.array([math.copysign(r44.interp2(vs_, zs_, Lt, vs, float(q)), float(q)) if vs > 0 else 0.0 for q in zq])
            f_lad = -lad
            p_heat = np.array([r44.interp2(vs_, zs_, Dt_, vs, float(q)) * vs if vs > 0 else 0.0 for q in zq])
            ky = np.zeros(N)
        else:
            az = np.minimum(np.abs(zq), zf[-1] - 1e-9)
            j = (az / hz).astype(int); fr_ = az / hz - j
            jj = gbase + j
            g0_ = np.take(G, jj); p0_ = np.take(GP, jj)
            g_ = np.sign(zq) * (g0_ + (np.take(G, jj + 1) - g0_) * fr_)
            gp_ = p0_ + (np.take(GP, jj + 1) - p0_) * fr_
            if model == 'steady':
                wt = om * tau_c
                a = 1j * wt * g_ / (1 - 1j * wt)
            else:
                lam2 = 1j * om - 1.0 / tau2
                lam = lam2[iz]
                E = np.exp(lam2 * dt)[iz]
                a = E * a + (E - 1) / lam * (1j * om * g_ - gp_ * vq)
            f_lad = M['kinf'] * a.real * gp_                              # on the magnets, toward the Earth (minus: a push outward)
            p_heat = M['Dp'] * np.abs(a) ** 2                             # W on a meter, both walls
            ky = M['kap'] * (-a.real) * g_
        # ---- the rests
        pen = z - E_REST
        if M['clamp']:
            f_pad = np.zeros(N)
        else:
            f_pad = np.where(pen > 0, np.maximum(kcn * pen + ccn * vz, 0.0), 0.0)
        # ---- toward and away from the floor
        if carriers:
            f2 = M['k2'] * (zc - z)
            acc_c = gE + (f_lad - f2) / m_c
            q_fr = m_fr * gE - f_floor - f_pad + f2 + beam(z, EIz) - M['c_abs'] * vz + (eta * beam(vz, EIz) if eta else 0.0)
            acc = q_fr / m_fr
            if damp:                                                      # the damper between carrier and frame: with the step's start speeds, or, where it
                u_ = vzc - vz                                             # is too strong for that on a light frame, with the speeds of the step's end
                J_ = np.where(d_imp, M['c2'] * (u_ + dt * (acc_c - acc)) / (1 + d_fac), M['c2'] * u_)
                acc = acc + J_ / m_fr; acc_c = acc_c - J_ / m_c
        else:
            q_fr = m_tot * gE - f_floor - f_pad + f_lad + beam(z, EIz) - M['c_abs'] * vz
            acc = q_fr / m_tot
        if rigid is not None:
            mm = m_fr[rigid] if carriers else m_tot[rigid]
            fz_ = acc[rigid] * mm
            acc[rigid] = fz_.sum() / mm.sum() + (fz_ * rr).sum() / (mm * rr * rr).sum() * rr
        # ---- across the track
        if lateral:
            if ctrl_on and ctrl_off is not None and ((ctrl_off[0] == 't' and tm >= ctrl_off[1]) or (ctrl_off[0] == 'v' and vs >= ctrl_off[1]) or (ctrl_off[0] == 'vdown' and vs <= ctrl_off[1])):
                ctrl_on = False
            kslot = i % nd
            yd, vd = ybuf[kslot].copy(), vbuf[kslot].copy()
            if nb > 1:                                                    # one stretch of stator reads the mean over its length
                yd = np.repeat(yd.reshape(-1, nb).mean(axis=1), nb); vd = np.repeat(vd.reshape(-1, nb).mean(axis=1), nb)
            ybuf[kslot] = y; vbuf[kslot] = vy
            f_lim = f_stat if abs(Fs) < 1.0 else math.sin(e_max) * abs(Fs) / L_SLED
            want = -(Kp * yd + Kd * vd)
            f_c = np.clip(want, -f_lim, f_lim) if ctrl_on else np.zeros(N)
            f_mot = k_mot * abs(Fs) * y
            f_ext = np.zeros(N)
            if push is not None and push[1] <= tm < push[1] + push[2]:
                f_ext = np.where(zone, push[0] / ZONE, 0.0)
            f_fric = -MU_PAD * f_pad * np.tanh(vy / 0.005) if f_pad.any() else np.zeros(N)
            q_y = f_sfl + f_mot - ky * y + f_c + f_ext + f_fric + beam(y, EIy) + (eta * beam(vy, EIy) if eta else 0.0)
            acc_y = q_y / m_tot
            if rigid is not None:
                fy_ = acc_y[rigid] * m_tot[rigid]
                acc_y[rigid] = fy_.sum() / m_tot[rigid].sum() + (fy_ * rr).sum() / (m_tot[rigid] * rr * rr).sum() * rr
            vy += acc_y * dt; y += vy * dt
        # ---- step
        vz += acc * dt; z += vz * dt
        if carriers:
            vzc += acc_c * dt; zc += vzc * dt
        if M['clamp']:
            hit = z > E_REST
            z[hit] = E_REST; vz[hit] = 0.0
        if i % 64 == 0:                                                   # figures that have died away are set to nothing (numbers near 1e-308 slow the arithmetic a hundredfold)
            for q_ in (vz, vzc, vy, y, a.real, a.imag):
                q_[np.abs(q_) < 1e-150] = 0.0
        # ---- the ladder's heat, laid on the track where each piece is
        if vs > 0 or model != 'table':
            fx = (X - X0) / dX
            jx = np.clip(fx.astype(int), 0, nX - 2); frx = fx - jx
            e_ = p_heat * dt * ds / dX
            heat += np.bincount(jx, e_ * (1 - frx), nX) + np.bincount(jx + 1, e_ * frx, nX)
        # ---- what is kept
        zq = zc if carriers else z
        stat = (i % kstat == 0)
        if stat and tm >= t_meas:
            zz = float(np.abs(zq[zone]).max()) if vs > 0 else 0.0
            if zz > big['zc_zone']:
                big['zc_zone'] = zz; big['t_zc'] = tm
            if vs > 0:
                big['zc_rest'] = max(big['zc_rest'], float(np.abs(zq[~zone]).max()) if (~zone).any() else 0.0)
            big['z_out'] = max(big['z_out'], float(-z.min())); big['z_in'] = max(big['z_in'], float(z.max()))
            big['pitch'] = max(big['pitch'], abs(float(z[i_b] - z[i_a])))
            big['f_lad_zone'] = max(big['f_lad_zone'], float(np.abs(f_lad[zone]).max()))
            if (~zone).any():
                big['f_lad_rest'] = max(big['f_lad_rest'], float(np.abs(f_lad[~zone]).max()))
        if lateral and touched is None and float(np.abs(y).max()) >= ROOM_WALL:
            touched = tm
            stat = True
        if stat:
            big['f_floor'] = max(big['f_floor'], float(f_floor.max()))
        if lateral and stat:
            yz = float(np.abs(y[zone]).max()); yr = float(np.abs(y[~zone]).max()) if (~zone).any() else 0.0
            if max(yz, yr) > max(big['y_zone'], big['y_rest']):
                big['t_y'] = tm
            big['y_zone'] = max(big['y_zone'], yz); big['y_rest'] = max(big['y_rest'], yr)
            big['yaw'] = max(big['yaw'], abs(float(y[i_b] - y[i_a])))
            big['f_side_floor'] = max(big['f_side_floor'], float(np.abs(f_sfl).max()))
            big['f_side_mot'] = max(big['f_side_mot'], float(np.abs(f_mot).max()))
            big['f_side_lad'] = max(big['f_side_lad'], float(np.abs(ky * y).max()))
            big['f_ctrl_zone'] = max(big['f_ctrl_zone'], float(np.abs(f_c[zone]).max()))
            big['f_pad_side'] = max(big['f_pad_side'], float(np.abs(f_fric).max()))
            if (~zone).any():
                big['f_ctrl_rest'] = max(big['f_ctrl_rest'], float(np.abs(f_c[~zone]).max()))
            if ctrl_on:
                big['need_zone'] = max(big['need_zone'], float(np.abs(want[zone]).max()))
                big['need_rest'] = max(big['need_rest'], float(np.abs(want[~zone]).max()) if (~zone).any() else 0.0)
                if abs(Fs) >= 1.0:
                    big['e_used'] = max(big['e_used'], float(np.abs(f_c).max()) * L_SLED / abs(Fs))
        if touched is not None and stop_touch:
            break
        if stat or i % every == 0:
            drag = float(np.sum(p_heat) * ds / vs) if vs > 0.5 else 0.0
            big['drag'] = max(big['drag'], drag)
        if float(np.abs(zq).max()) > zf[-1] - 0.005:
            lost = tm
            break
        for q in save:
            if abs(tm - q) < 0.5 * dt:
                kept['%g' % q] = dict(z=z.tolist(), vz=vz.tolist(), zc=zc.tolist(), vzc=vzc.tolist(), y=y.tolist(), vy=vy.tolist(), a_re=a.real.tolist(), a_im=a.imag.tolist())
        for q in shapes:
            if abs(tm - q) < 0.5 * dt:
                shp['%g' % q] = dict(z=z.tolist(), y=y.tolist(), zc=zq.tolist())
        if i % every == 0:
            wz = float(np.sum(w0[zone]) / a0 * gE)
            out.append((tm, vs, xs, sh, float(z[zone].mean()), float(zq[zone].mean()), float(np.abs(zq[zone]).max()), float(np.abs(zq[~zone]).max()) if (~zone).any() else 0.0,
                        float(z[i_b] - z[i_a]), float(np.abs(y[zone]).max()), float(np.abs(y[~zone]).max()) if (~zone).any() else 0.0, float(y[i_b] - y[i_a]),
                        float(-np.sum(f_lad[zone]) / wz) if wz > 0 else 0.0, float(np.sum(f_floor[zone]) / wz) if wz > 0 else 0.0, drag,
                        float(np.abs(f_c[zone]).max()) if lateral else 0.0, float(np.abs(f_c[~zone]).max()) if (lateral and (~zone).any()) else 0.0, f_lim if lateral else 0.0,
                        float(y[zone].mean()), float(z[~zone].mean()) if (~zone).any() else 0.0, float(np.sum(p_heat[zone]) * ds), float(np.sum(p_heat[~zone]) * ds)))
    cv = M['coil_kgm'] * AL['c']
    k_hot = int(np.argmax(heat))
    res = dict(big=big, touched=touched, lost=lost, t_last=tm, heat_K=float(heat.max() / cv), heat_X=float(X0 + k_hot * dX), heat_J=float(heat.max()),
               heat=(heat[::5] / cv).tolist(), heat_x0=X0, heat_dx=5 * dX, rec=out, shapes=shp,
               end=dict(z=float(z[zone].mean()), zc=float((zc if carriers else z)[zone].mean()), y=float(np.abs(y).max()), vz=float(np.abs(vz).max())))
    res['states'] = kept
    return res


REC = ('t', 'v', 'x', 'share', 'z_zone', 'zc_zone', 'zc_zone_max', 'zc_rest_max', 'pitch', 'y_zone', 'y_rest', 'yaw', 'lad_share', 'floor_share', 'drag', 'fc_zone', 'fc_rest', 'f_lim',
       'y_mean', 'z_rest', 'p_zone', 'p_rest')


def col(r, name):
    return np.array([q[REC.index(name)] for q in r['rec']])


def doubling(tt, yy, lo, hi):
    """The doubling time of a movement that grows, from a straight line through log |y| between two sizes."""
    yy = np.abs(np.asarray(yy)); tt = np.asarray(tt)
    ok = (yy > lo) & (yy < hi)
    if ok.sum() < 4:
        return None
    k1 = int(np.argmax(ok)); k2 = len(ok) - 1 - int(np.argmax(ok[::-1]))
    sl = np.polyfit(tt[k1:k2 + 1], np.log(yy[k1:k2 + 1]), 1)[0]
    return math.log(2.0) / sl if sl > 0 else None


# ----------------------------------------------------------------------------------------------------------------------
# PART LAD: the corrected ladder at low speed
# ----------------------------------------------------------------------------------------------------------------------
def part_lad():
    log = Log('partD3_ladder.txt')
    d = designs(); lad = ladder_tables()
    log('Part D item 3, the ladder.  Round 45\'s corrected ladder: rails of twice round 42\'s section (1,000 mm2), glass walls, a margin of %.2f under the' % MARGIN)
    log('spacecraft and round 42\'s 1.25 along the rest of the sled (round 45 Part G carries the two so).  Round 42\'s own sizing; round 45\'s ladder wave by wave')
    log('(SIM, L1 to L3) with the current filling the cables, a row of %d magnets.  All figures are for each meter under the magnets and both walls.' % LAD_NP)
    for key, name in (('craft', 'UNDER THE SPACECRAFT (240 m)'), ('rest', 'ALONG THE REST OF THE SLED (9,760 m)')):
        dd, l_ = d[key], lad[key]
        log()
        log('%s: windings of %.3f MA-turns, %.1f T, %.1f kg of magnets on a meter; the magnets\' middle plane %.1f mm from the ladder\'s.' % (name, dd['NI'] / 1e6, dd['B_peak'], dd['m_mag'], dd['gy'] * 1e3))
        log('   The push back at 30 km/s against the offset (kN on a meter): ' + ', '.join('%.0f mm %.0f' % (z_ * 1e3, p_ / 1e3) for z_, p_ in list(zip(l_['z'], l_['Pinf']))[::8][1:]))
        log('   At 2 mm of offset, against the speed:')
        log('   %8s | %14s %14s %8s | %12s %12s | %14s %14s | %10s %10s' % ('m/s', 'push, MN/m', 'one circuit', 'off by', 'drag, N', 'heat, W', 'hold across', 'over offset^2', 'rail/mean', 'rung/mean'))
        for i, v in enumerate(l_['v']):
            f = l_['kinf'] * one_pole(v / l_['vc'])
            log('   %8.0f | %14.3f %14.3f %7.1f%% | %12.3f %12.2f | %10.1f N/m %10.3g N/m3 | %10.2f %10.2f' % (v, l_['kz'][i] / 1e6, f / 1e6, 100 * (f / l_['kz'][i] - 1), l_['drag'][i], l_['drag'][i] * v,
                                                                                                    l_['side'][i], l_['kap_v'][i], l_['hot_rail'][i], l_['hot_rung'][i]))
        log('   (push: the push back over the offset.  one circuit: %.2f MN/m x W^2 / (1 + W^2), W = speed / %.1f m/s, fitted to the push; the circuit\'s time is' % (l_['kinf'] / 1e6, l_['vc']))
        log('   %.1f ms (round 42\'s own figure for this ladder\'s first wave: %.1f ms).  The slope of the push at 30 km/s is %.2f MN/m.  hold across: how hard the' % (l_['tau_c'] * 1e3, l_['tau_42'] * 1e3, l_['slope_inf'] / 1e6))
        log('   ladders push the sled back to the middle between a wall\'s two faces, for each meter it moves across, P5; it goes with the square of the offset.')
        log('   rail/mean, rung/mean: the hottest metal\'s warming over the warming of all the metal taken together.)')
        log('   The model\'s three figures: full push %.2f MN/m, heat %.3g W for each m2 of (current as an offset), hold across %.3g N/m for each m2 of offset.' % (l_['kinf'] / 1e6, l_['Dp'], l_['kap']))
        log('   At 100 m/s and larger offsets: ' + '; '.join('%s mm: push %.1f kN, hold across %.1f kN/m (square law from 2 mm: %.1f)' % (
            '%g' % (float(z_) * 1e3), q['push'] / 1e3, q['side'] / 1e3, l_['side'][l_['v'].index(100.0)] * (float(z_) / l_['z0']) ** 2 / 1e3) for z_, q in l_['lin'].items()))
        log('   MAGNETS THAT BOUNCE WHILE THEY PASS (P4): the ladder as a spring and a damper for a bounce about the middle line, wave by wave, against one circuit.')
        log('   %8s %8s | %14s %14s | %16s %16s' % ('m/s', 'Hz', 'spring, MN/m', 'one circuit', 'damper, kN s/m', 'one circuit'))
        for b in l_['bounce']:
            log('   %8.0f %8.1f | %14.3f %14.3f | %16.1f %16.1f' % (b['v'], b['f'], b['K'] / 1e6, b['K1'] / 1e6, b['c'] / 1e3, b['c1'] / 1e3))
        log('   (a damper below zero feeds the bounce.  FORMULA P3 for one circuit: it turns at W = 1, %.0f m/s, and is most below zero at W^2 = 3, %.0f m/s.)' % (l_['vc'], l_['vc'] * math.sqrt(3)))
    # ---- the hold across the track along the launch
    L = the_launch()
    delta, tau_m, f_pk, gap_m, d_tgt = delta_launch()
    fl, flb = floors()
    a0 = a_rest()
    log()
    log('THE HOLD ACROSS THE TRACK ALONG THE LAUNCH (FORMULA P5 on the tables above, Q5 for the motor).  The sled rides where the ladders\' push equals its load; the')
    log('ladders\' hold across goes with the square of that offset.  The motor pulls the sled to its nearer wall with k F cot(delta) for each meter off the middle,')
    log('k = pi / %.0f m.  lsm_simulation.py runs its stator at delta = %.0f degrees while the thrust is the limit (round 43 Part W took %.0f).' % (tau_m, math.degrees(delta), math.degrees(d_tgt)))
    log('   %9s %9s %9s | %10s %12s %12s | %10s %12s %12s | %12s %12s' % ('m/s', 'load, g', 'thrust MN', 'craft: mm', 'ladders N/m', 'net N/m', 'rest: mm', 'ladders N/m', 'net N/m', 'motor N/m', 'held alone'))
    rows = []
    for v in (120.0, 200.0, 500.0, 1000.0, 2000.0, 4000.0, 6000.0, V_ZERO, 8000.0, 10000.0, 12000.0, 15800.0, 20000.0, 25000.0, 30000.0):
        an = abs(a_net(v)); F = float(np.interp(v, L['s_v'], L['s_F']))
        km = math.pi / tau_m / math.tan(delta) * F / L_SLED
        row = dict(v=v, an=an, F=F, km=km)
        for key, mload in (('craft', M_SC / ZONE + M_REST + d['craft']['m_mag'] + fl['m_sled']), ('rest', M_REST + d['rest']['m_mag'] + flb['m_sled'])):
            l_ = lad[key]
            sp = one_pole(v / l_['vc'])
            zf, g, gp = flux_shape(l_)
            Pz = l_['kinf'] * g * gp * sp
            kpk = int(np.argmax(Pz))
            zeq = float(np.interp(mload * an, Pz[:kpk + 1], zf[:kpk + 1]))
            ky = l_['kap'] * sp * float(np.interp(zeq, zf, g)) ** 2
            row[key] = dict(z=zeq, ky=ky)
        rows.append(row)
        log('   %9.0f %9.3f %9.2f | %10.2f %12.0f %12.0f | %10.2f %12.0f %12.0f | %12.0f %12s' % (v, an / G0, F / 1e6, row['craft']['z'] * 1e3, row['craft']['ky'], row['craft']['ky'] - km, row['rest']['z'] * 1e3, row['rest']['ky'],
                                                                                         row['rest']['ky'] - km, km, 'both' if min(row['craft']['ky'], row['rest']['ky']) > km else ('craft only' if row['craft']['ky'] > km else 'neither')))
    log('   (craft, rest: where the magnets ride off the middle line, the ladders\' hold across for each meter, and what is left of it after the motor\'s own pull.')
    log('   craft: the spacecraft\'s weight spread over the 240 m of magnets under it, %.0f kg on a meter with the sled, as a stiff spacecraft spreads it.)' % (M_SC / ZONE + M_REST + d['craft']['m_mag'] + fl['m_sled']))
    # the speed from which the bare sled's ladders are more than the motor's pull, above the orbital velocity
    vs = np.linspace(V_ZERO, U_REL, 400)
    net = []
    for v in vs:
        an = abs(a_net(v)); F = float(np.interp(v, L['s_v'], L['s_F']))
        l_ = lad['rest']; zf, g, gp = flux_shape(l_)
        Pz = l_['kinf'] * g * gp
        kpk = int(np.argmax(Pz))
        zeq = float(np.interp((M_REST + d['rest']['m_mag'] + flb['m_sled']) * an, Pz[:kpk + 1], zf[:kpk + 1]))
        net.append(l_['kap'] * float(np.interp(zeq, zf, g)) ** 2 - math.pi / tau_m / math.tan(delta) * F / L_SLED)
    net = np.array(net)
    v_alone = float(vs[int(np.argmax(net > 0))]) if (net > 0).any() else None
    log('   The ladders of the rest of the sled are more than the motor\'s own pull from %s over the casing.  Below that the sled is not held across the track' % ('%.0f m/s' % v_alone if v_alone else 'no speed'))
    log('   by its ladders alone while the motor runs at %.0f degrees, at any speed.' % math.degrees(delta))
    jsave(dict(rows=rows, v_alone=v_alone, delta=delta), 'partD3_ladder_hold.json')
    log.close()


# ----------------------------------------------------------------------------------------------------------------------
# PART CHK: the stepper on cases with a known answer
# ----------------------------------------------------------------------------------------------------------------------
def tiny(N=1, ds=1.0, m=1000.0, zone=True):
    """A chain with nothing on it but masses: for the checks."""
    s = (np.arange(N) + 0.5) * ds
    z1 = np.ones(N)
    zf = np.linspace(0.0, 1.0, 11)
    return dict(N=N, ds=ds, s=s, zone=np.full(N, zone), craft=np.full(N, zone), m_c=1e-9 * z1, m_fr=m * z1, EIz=0.0, EIy=0.0, rigid=None, carriers=False,
                fk=np.zeros((1, N)), fw=np.ones((1, N)), kinf=0.0 * z1, Dp=0.0 * z1, kap=0.0 * z1, tau_c=0.01 * z1, zf=zf, g=(zf, zf), gp=(np.ones(11), np.ones(11)), iz=np.zeros(N, int),
                k2=z1, c2=0.0 * z1, coil_kgm=1.0, c_abs=0.0, table=None, clamp=False)


def part_chk():
    log = Log('partD3_checks.txt')
    out = {}
    log('Part D item 3, the checks of the stepper (tools/round48_loading_place.py, body_run), each on a case with a known answer.')
    log()
    # 1. a mass on a spring: the floor's push with one wave is w exp(k z); with the weight w it is a spring of w k about z = 0
    a0 = 8.0; k = 2.0
    M = tiny(m=1000.0)
    M['fk'] = np.full((1, 1), k)
    tt = np.array([0.0, 100.0]); zz = np.zeros(2)
    amp = 1e-4
    r = body_run(M, tt, zz, zz, zz, (np.array([0.0, 1.0]), np.array([-a0, -a0])), a0=a0, share=lambda t, v: 1.0, t0=0.0, t_end=20.0, dt=5e-4, rec=0.001, lateral=False, z_start=[amp], model='steady', t_meas=0.0)
    t_ = col(r, 't'); z_ = col(r, 'z_zone')
    up = np.where((z_[:-1] < 0) & (z_[1:] >= 0))[0]
    tc = t_[up] - z_[up] * (t_[up + 1] - t_[up]) / (z_[up + 1] - z_[up])
    T_run = float(np.mean(np.diff(tc))); T_true = 2 * math.pi / math.sqrt(a0 * k)
    amp_end = float(np.abs(z_[-3000:]).max())
    log('1. A MASS ON A SPRING.  One piece of 1,000 kg on a floor of one wave, k = %.0f /m, at %.0f m/s2: a spring of (weight x k), so a period of 2 pi / sqrt(a k).' % (k, a0))
    log('   Period in the run %.6f s, by the formula %.6f s (%.4f%% off).  Swing after 20 s: %.6f of the start (1 means none lost or gained).' % (T_run, T_true, 100 * (T_run / T_true - 1), amp_end / amp))
    out['spring'] = dict(T_run=T_run, T_true=T_true, amp=amp_end / amp)
    # 1b. the same sideways: the floor pushes off the middle, y grows as cosh(t / T), T = 1 / sqrt(a k)
    r = body_run(M, tt, zz, zz, zz, (np.array([0.0, 1.0]), np.array([-a0, -a0])), a0=a0, share=lambda t, v: 1.0, t0=0.0, t_end=1.5, dt=5e-4, rec=0.001, lateral=True, z_start=[0.0], model='steady', ctrl=False, y0=1e-4,
                 stop_touch=False)
    t_ = col(r, 't'); y_ = col(r, 'y_zone')
    td = doubling(t_, y_, 5e-4, 2e-2); td_true = math.log(2) / math.sqrt(a0 * k)
    log('   The same piece across the track, let go 0.1 mm off the middle: it runs off with a doubling time of %.5f s in the run, %.5f s by ln 2 / sqrt(a k).' % (td, td_true))
    out['runaway'] = dict(td=td, td_true=td_true)
    # 2. a free beam: the chain's bending against the first free-free frequency
    N, ds, m, EI = 100, 2.0, 400.0, 2.0e9
    Lb = N * ds
    lo, hi = 4.0, 5.0
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if math.cos(mid) * math.cosh(mid) - 1 > 0:
            hi = mid
        else:
            lo = mid
    beta = 0.5 * (lo + hi)
    f_true = beta ** 2 * math.sqrt(EI / (m * Lb ** 4)) / (2 * math.pi)
    M = tiny(N, ds, m); M['EIz'] = EI
    x_ = (np.arange(N) + 0.5) * ds / Lb
    shape = (np.cosh(beta * x_) + np.cos(beta * x_)) - (math.cosh(beta) - math.cos(beta)) / (math.sinh(beta) - math.sin(beta)) * (np.sinh(beta * x_) + np.sin(beta * x_))
    r = body_run(M, tt, zz, zz, zz, (np.array([0.0, 1.0]), np.array([0.0, 0.0])), a0=1.0, share=lambda t, v: 0.0, t0=0.0, t_end=40.0, dt=5e-4, rec=0.002, lateral=False, z_start=1e-3 * shape / 2, model='steady', t_meas=0.0)
    t_ = col(r, 't'); z_ = col(r, 'pitch')        # the two ends' difference is nothing for this shape; use the mean of the zone, which is the whole beam
    z_ = col(r, 'zc_zone_max')
    pk = np.where((z_[1:-1] > z_[:-2]) & (z_[1:-1] >= z_[2:]) & (z_[1:-1] > 0.5 * z_.max()))[0] + 1
    f_run = 0.5 / float(np.mean(np.diff(t_[pk])))
    log('2. A FREE BEAM.  A chain of %d pieces of %.0f m, %.0f kg/m, E I = %.1e N m2, free at both ends, started in its first bending shape.  The first free-free' % (N, ds, m, EI))
    log('   frequency is (beta L)^2 sqrt(E I / (m L^4)) / 2 pi with cos(beta L) cosh(beta L) = 1, beta L = %.5f (P2): %.5f Hz.  In the run: %.5f Hz (%.2f%% off).' % (beta, f_true, f_run, 100 * (f_run / f_true - 1)))
    out['beam'] = dict(f_run=f_run, f_true=f_true)
    # 2b. a straight chain that is moved or turned as a whole feels no bending
    M = tiny(50, 10.0, 400.0); M['EIz'] = 1e10
    r = body_run(M, tt, zz, zz, zz, (np.array([0.0, 1.0]), np.array([0.0, 0.0])), a0=1.0, share=lambda t, v: 0.0, t0=0.0, t_end=1.0, dt=5e-4, rec=0.01, lateral=False, z_start=0.01 + 1e-4 * np.arange(50), model='steady', t_meas=0.0)
    log('   A straight chain set at a slope and left alone for 1 s: its largest speed afterwards is %.1e m/s (nothing, as it must be).' % r['end']['vz'])
    out['rigid'] = r['end']['vz']
    # 3. the ladder's one circuit in time against its own steady figures
    lad = ladder_tables()
    l_ = lad['craft']
    M = tiny(1, 1.0, 1e12)
    M.update(kinf=np.array([l_['kinf']]), Dp=np.array([l_['Dp']]), kap=np.array([l_['kap']]), tau_c=np.array([l_['tau_c']]))
    zf, g, gp = flux_shape(l_)
    M.update(zf=zf, g=(g, g), gp=(gp, gp))
    log('3. THE LADDER\'S CIRCUIT IN TIME against the ladder wave by wave (round 45\'s class), magnets held 2 mm off the middle line at a steady speed:')
    rows = []
    for v in (20.0, 50.0, 100.0, 200.0):
        r = body_run(M, np.array([0.0, 10.0]), np.array([v, v]), np.array([0.0, 10 * v]), zz, (np.array([0.0, 1e5]), np.array([0.0, 0.0])), a0=1.0, share=lambda t, v_: 0.0, t0=0.0, t_end=1.0, dt=5e-4, rec=0.01,
                     lateral=False, z_start=[0.002], model='circuit', t_meas=0.5)
        i = l_['v'].index(v)
        rows.append(dict(v=v, push=r['big']['f_lad_zone'], push_w=l_['kz'][i] * 0.002, drag=col(r, 'drag')[-1], drag_w=l_['drag'][i]))
        log('   %5.0f m/s: push %.1f N in the run, %.1f N wave by wave; drag %.3f N against %.3f N.' % (v, rows[-1]['push'], rows[-1]['push_w'], rows[-1]['drag'], rows[-1]['drag_w']))
    out['circuit'] = rows
    # 4. round 44's hand-over table again: one meter under the craft, round 42's ladder, round 44's floor and damper, no motion across the track
    log('4. ROUND 44\'S HAND-OVER TABLE AGAIN.  The body model held to one meter under the craft, with nothing across the track, round 42\'s ladder as round 44')
    log('   read it (its steady push at each speed and offset), round 44\'s floor, its damper and its launch (the book\'s design launch).')
    D = r43.series()
    a0 = r40.a_rest()
    d, T = r43.ladder()
    fl = r44.floor(kappa=None, a=a0, load_kgm=M_SC / L_CRAFT + M_REST + d['m_mag'])
    tab = r44.lad_table(d, T)
    m = M_SC / L_CRAFT + M_REST + d['m_mag'] + fl['m_sled']
    w = m * a0
    M = tiny(1, 1.0, m)
    kk, ww = floor_waves(fl)
    M.update(fk=kk[:, None] * np.ones((1, 1)), fw=ww[:, None] * np.ones((1, 1)), table=tab, clamp=True, c_abs=2 * 0.3 * math.sqrt(fl['P'].stiff() * fl['W'] * (w / fl['q']) * m))
    k_ = int(np.searchsorted(D['v'], 205.0))
    sh44 = lambda t, v: (max(0.0, min(1.0, (t + 3.0) / 2.0)) if t < 0 else max(0.0, min(1.0, (V2_44 - v) / (V2_44 - V1_44))))
    r = body_run(M, D['t'][:k_], D['v'][:k_], D['x'][:k_], D['F'][:k_], (np.array([0.0, 1e5]), np.array([-a0, -a0])), a0=a0, share=sh44, t0=-3.0, t_end=float(D['t'][k_ - 1]), dt=5e-4, rec=5e-4, lateral=False,
                 z_start=[E_REST], model='table', t_meas=0.0)
    R44 = r44.e_run(fl, d, T, tab, m, w, D)
    marks = [-3.0, -2.0, -1.0, -0.01] + [float(np.interp(v_, D['v'], D['t'])) for v_ in (10.0, 50.0, 80.0, 90.0, 100.0, 110.0, 120.0, 150.0, 190.0)]
    t_ = col(r, 't'); z_ = col(r, 'z_zone'); ls = col(r, 'lad_share'); dg = col(r, 'drag')
    log('   %8s %8s | %14s %14s | %14s %14s | %14s %14s' % ('time s', 'm/s', 'magnets mm', 'round 44', 'ladders carry', 'round 44', 'drag kN', 'round 44'))
    worst = 0.0; rows = []
    for tm in marks:
        i = int(np.argmin(abs(t_ - tm))); j = int(np.argmin(abs(R44[:, 0] - tm)))
        rows.append(dict(t=tm, v=float(R44[j, 1]), s=float(z_[i]), s44=float(R44[j, 4]), lad=float(ls[i]), lad44=float(R44[j, 5]), drag=float(dg[i]) * ZONE, drag44=float(R44[j, 6]) * ZONE))
        worst = max(worst, abs(z_[i] - R44[j, 4]))
        log('   %8.1f %8.0f | %14.2f %14.2f | %13.1f%% %13.1f%% | %14.1f %14.1f' % (tm, R44[j, 1], z_[i] * 1e3, R44[j, 4] * 1e3, 100 * ls[i], 100 * R44[j, 5], dg[i] * ZONE / 1e3, R44[j, 6] * ZONE / 1e3))
    wh = float(r['heat_J']) * ZONE / (d['coil_kgm'] * 900.0)
    log('   The largest difference in the magnets\' place at these moments: %.3f mm.  (Round 44\'s table is in docs/round44_fed_floor_cold_and_release_2026-12.md,' % (worst * 1e3))
    log('   Part E item 2; the right-hand columns here are its own tool run again.)')
    out['r44'] = dict(rows=rows, worst=worst)
    jsave(out, 'partD3_checks.json')
    log.close()


# ----------------------------------------------------------------------------------------------------------------------
# PART RUN: the runs in time of the sled as a body
# ----------------------------------------------------------------------------------------------------------------------
T_ON = -42.0             # s: the stators are switched on and hold the sled across the track, before anything else
T_UP = -40.0             # s: the floor's current starts to rise
T_RAMP = 2.0             # s: it rises over this time (round 44)
V_END = 200.0            # m/s: where the runs of the launch end


def lift_share(t_up=T_UP, ramp=T_RAMP, v1=V1_44, v2=V2_44):
    def f(t, v):
        if t < 0:
            return max(0.0, min(1.0, (t - t_up) / ramp))
        return max(0.0, min(1.0, (v2 - v) / (v2 - v1)))
    return f


STATE = 'partD3_state.json'      # the run as designed at two moments before the thrust starts; other runs go on from them


def launch_run(loaded=True, stiff=True, ei_z=1.0, ei_y=1.0, v1=V1_44, v2=V2_44, t_up=T_UP, ramp=T_RAMP, v_end=V_END, ds=10.0, t_on=T_ON, start=None, **kw):
    """The lift, the run on the floor and the hand-over, for the launch of this sled.  start: go on from the run as
    designed at that moment (kept), where nothing before it differs."""
    L = the_launch()
    M = build(loaded, stiff, ei_z, ei_y, ds)
    k_ = int(np.searchsorted(L['s_v'], v_end)) + 2
    x2 = float(np.interp(v2, L['s_v'], L['s_x']))
    if start is not None:
        kw['state'] = jload(STATE)['%g' % start]
        t_on = start
    r = body_run(M, L['s_t'][:k_], L['s_v'][:k_], L['s_x'][:k_], L['s_F'][:k_], (L['s_v'], L['s_a_radial_net']), share=lift_share(t_up, ramp, v1, v2), t0=t_on, x_lo=0.0, x_hi=L_SLED + x2, **kw)
    r['x2'] = x2
    return r


def return_run(v_start=230.0, v1=V1_44, v2=V2_44, hold=15.0, ramp=T_RAMP, ds=10.0, mag=1.0, **kw):
    """The empty sled coming back: on the ladders at v_start, braking at the motor's limit, the floor taking the weight
    between v2 and v1, the stop, and the set-down.  The braking's deceleration at low speed is the peak braking force
    over the empty sled's mass, both from this sled's run of lsm_simulation.py --brake."""
    L = the_launch()
    M = build(False, False, 1.0, 1.0, ds)
    for q_ in ('kinf', 'Dp', 'kap'):                                 # mag: the current of the heavy magnets under the spacecraft's place, as a share of the launch's
        M[q_] = np.where(M['zone'], M[q_] * mag ** 2, M[q_])
    a_b = L['b_g'] * G0
    F_b = L['b_F'] * 1e6
    t_stop = v_start / a_b
    tt = np.concatenate([np.linspace(0.0, t_stop, 400), [t_stop + hold + ramp + 12.0]])
    vv = np.maximum(v_start - a_b * tt, 0.0)
    x_back = v2 ** 2 / (2 * a_b)                                     # the tail is this far inside the floor's back end when the sled stops
    xx = x_back - (v_start - a_b * np.minimum(tt, t_stop)) ** 2 / (2 * a_b)
    FF = np.where(tt <= t_stop, F_b, 0.0)
    x2 = float(np.interp(V2_44, L['s_v'], L['s_x']))

    def share(t, v):
        if t < t_stop:
            return max(0.0, min(1.0, (v2 - v) / (v2 - v1)))
        return max(0.0, min(1.0, 1.0 - (t - t_stop - hold) / ramp))
    # start on the ladders, riding where they carry the empty sled's weight
    lad = ladder_tables(); a0 = a_rest()
    m_tot = M['m_fr'] + M['m_c']
    z0 = np.zeros(M['N']); a_s = np.zeros(M['N'], complex)
    for key, sel in (('craft', M['zone']), ('rest', ~M['zone'])):
        l_ = lad[key]
        W = v_start / l_['vc']
        zeq = m_tot[sel] * a0 / (l_['kinf'] * (mag ** 2 if key == 'craft' else 1.0) * one_pole(W))
        z0[sel] = zeq
        wt = math.pi * v_start / TAU * l_['tau_c']
        a_s[sel] = 1j * wt * zeq / (1 - 1j * wt)
    z_fr = z0 + M['m_fr'] * a0 / M['k2']                             # the frame hangs on the carriers' springs
    r = body_run(M, tt, vv, xx, FF, (L['s_v'], L['s_a_radial_net']), share=share, t0=0.0, x_lo=0.0, x_hi=L_SLED + x2 + x_back, z_start=z_fr, zc_start=z0, a_start=a_s, t_meas=0.5, **kw)
    r.update(a_b=a_b, t_stop=t_stop, x_back=x_back, hold=hold)
    return r


def cases():
    c = {}
    c['base'] = (launch_run, dict(shapes=(-30.0, 0.0, 6.0, 11.0, 14.0), save=(-12.0, -1.0)))
    c['each 10 m of stator by itself, frame with no damping'] = (launch_run, dict(l_ctrl=10.0, eta=0.0, y_noise=1e-6, t_end=-25.0))
    c['stretches of 100 m, frame with no damping'] = (launch_run, dict(eta=0.0, y_noise=1e-6, t_end=-25.0))
    c['each 10 m by itself, frame damped'] = (launch_run, dict(l_ctrl=10.0, y_noise=1e-6, t_end=-25.0))
    c['1 mm off, control as designed'] = (launch_run, dict(start=-1.0, y0=1e-3))
    c['control stops at 50 m/s'] = (launch_run, dict(start=-1.0, ctrl_off=('v', 50.0), y0=1e-4))
    c['control stops at 150 m/s'] = (launch_run, dict(start=-1.0, ctrl_off=('v', 150.0), y0=1e-4, v_end=320.0))
    c['no control from the lift'] = (launch_run, dict(ctrl=False, y0=1e-4))
    c['floor 3% high under the craft'] = (launch_run, dict(floor_err=0.03))
    c['floor 3% low under the craft'] = (launch_run, dict(floor_err=-0.03))
    c['set down 20 mm off'] = (launch_run, dict(y0=0.020))
    c['set down 20 mm off, thrust-time limit only'] = (launch_run, dict(y0=0.020, f_stat=math.sin(E_MAX) * delta_launch()[2] / L_SLED))
    c['side push 1 MN for 1 s at rest'] = (launch_run, dict(start=-12.0, push=(1.0e6, -10.0, 1.0)))
    c['side push 3 MN for 1 s at rest'] = (launch_run, dict(start=-12.0, push=(3.0e6, -10.0, 1.0)))
    c['side push 1 MN for 1 s at 40 m/s'] = (launch_run, dict(start=-1.0, push=(1.0e6, 4.4, 1.0)))
    c['the empty sled coming back'] = (return_run, dict())
    c['the empty sled coming back, heavy magnets at a tenth'] = (return_run, dict(mag=0.1))
    c['the same, no control'] = (return_run, dict(mag=0.1, ctrl=False, y0=1e-4))
    c['no dampers'] = (launch_run, dict(start=-1.0, damp=False))
    c['ladder taken as steady'] = (launch_run, dict(start=-1.0, model='steady'))
    c['hand-over 120 to 160 m/s'] = (launch_run, dict(start=-1.0, v1=120.0, v2=160.0, v_end=240.0))
    c['delay 20 ms'] = (launch_run, dict(start=-1.0, delay=0.020, y0=1e-3))
    c['delay 50 ms'] = (launch_run, dict(start=-1.0, delay=0.050, y0=1e-3))
    c['delay 100 ms'] = (launch_run, dict(start=-1.0, delay=0.100, y0=1e-3))
    c['half the step'] = (launch_run, dict(start=-1.0, dt=2.5e-4))
    c['craft not stiff'] = (launch_run, dict(stiff=False))
    c['craft not stiff, stretches of 50 m'] = (launch_run, dict(stiff=False, l_ctrl=50.0))
    c['frame a tenth as stiff'] = (launch_run, dict(ei_z=0.1, ei_y=0.1))
    c['frame ten times as stiff'] = (launch_run, dict(ei_z=10.0, ei_y=10.0))
    c['lift over 10 s'] = (launch_run, dict(ramp=10.0))
    c['pieces of 5 m'] = (launch_run, dict(ds=5.0))
    return c


def part_run():
    name = 'partD3_runs.json'
    R = jload(name) if have(name) else {}
    todo = [k for k in cases() if k not in R]
    for k in todo:
        fn, kw = cases()[k]
        w0 = time.time()
        r = fn(**kw)
        r['wall'] = time.time() - w0
        st = r.pop('states', None)
        if k == 'base':
            jsave(st, STATE)
        R[k] = r
        jsave(R, name)
        print('RUN %-46s %5.0f s   lost %s touched %s   zc %.1f mm  y %.1f / %.1f mm  heat %.1f K' % (k, r['wall'], r['lost'], r['touched'], r['big']['zc_zone'] * 1e3, r['big']['y_zone'] * 1e3, r['big']['y_rest'] * 1e3, r['heat_K']), flush=True)


def bounce_growth(m_f, m_c, k2, c2, kinf, tau_c, v, k_floor=0.0):
    """A meter of frame (m_f) and its magnets' carrier (m_c), tied by the spring k2 and the damper c2, the carrier on the
    ladder's one circuit at the speed v (P3), the frame on the floor's spring if any: the fastest-growing bounce.  Returns
    its growth in a second (minus: it dies) and its frequency (Hz).  FORMULA: the roots of the six linear equations."""
    om = math.pi * v / TAU
    A = np.zeros((6, 6))                      # z, z', zc, zc', Re a, Im a
    A[0, 1] = 1.0
    A[1] = [-(k2 + k_floor) / m_f, -c2 / m_f, k2 / m_f, c2 / m_f, 0.0, 0.0]
    A[2, 3] = 1.0
    A[3] = [k2 / m_c, c2 / m_c, -k2 / m_c, -c2 / m_c, kinf / m_c, 0.0]
    A[4] = [0.0, 0.0, 0.0, -1.0, -1.0 / tau_c, -om]
    A[5] = [0.0, 0.0, om, 0.0, om, -1.0 / tau_c]
    w = np.linalg.eigvals(A)
    k_ = int(np.argmax(w.real))
    return float(w[k_].real), float(abs(w[k_].imag) / (2 * math.pi))


# ----------------------------------------------------------------------------------------------------------------------
# PART D3: the sizes, the tables and the findings
# ----------------------------------------------------------------------------------------------------------------------
def at(r, name, key, val):
    """The record `name` where the record `key` first reaches val."""
    k = col(r, key); q = col(r, name)
    i = int(np.argmax(k >= val)) if (k >= val).any() else len(k) - 1
    return float(q[i])


def row_of(log, name, r, hot):
    b = r['big']
    end = 'LOST at %.2f s' % r['lost'] if r['lost'] is not None else ('TOUCHES A WALL at %.2f s' % r['touched'] if r['touched'] is not None else 'held')
    log('   %-44s | %8.1f %8.1f %8.1f %8.1f | %8.2f %8.2f %8.2f | %8.1f %8.1f | %8.2f %8.2f %7.0f%% | %s' % (
        name, b['zc_zone'] * 1e3, b['zc_rest'] * 1e3, b['z_out'] * 1e3, b['pitch'] * 1e3, b['y_zone'] * 1e3, b['y_rest'] * 1e3, b['yaw'] * 1e3, r['heat_K'], r['heat_K'] * hot,
        b['f_ctrl_zone'] / 1e3, b['f_ctrl_rest'] / 1e3, 100 * (1 - math.cos(math.asin(min(1.0, b['e_used'])))), end))


HEAD = ('   %-44s | %8s %8s %8s %8s | %8s %8s %8s | %8s %8s | %8s %8s %8s | %s' % ('', 'magnets', 'magnets', 'frame', 'tip', 'across', 'across', 'turn', 'ladder', 'hottest', 'motor', 'motor', 'thrust', ''),
        '   %-44s | %8s %8s %8s %8s | %8s %8s %8s | %8s %8s | %8s %8s %8s | %s' % ('', 'craft', 'rest', 'outward', '240 m', 'craft', 'rest', '240 m', 'mean K', 'metal K', 'craft', 'rest', 'given up', ''),
        '   %-44s | %8s %8s %8s %8s | %8s %8s %8s | %8s %8s | %8s %8s %8s | %s' % ('', 'mm', 'mm', 'mm', 'mm', 'mm', 'mm', 'mm', '', '', 'kN/m', 'kN/m', '', ''))


def part_d3():
    log = Log('partD3_loading_place.txt')
    d = designs(); fl, flb = floors(); lad = ladder_tables(); L = the_launch()
    R = jload('partD3_runs.json') if have('partD3_runs.json') else {}
    a0 = a_rest()
    delta, tau_m, f_pk, gap_m, d_tgt = delta_launch()
    EIz, EIy = frame_ei()
    out = {}
    m_cz = M_SC / L_CRAFT + M_REST + d['craft']['m_mag'] + fl['m_sled']
    m_tp = M_REST + d['craft']['m_mag'] + fl['m_sled']
    m_rs = M_REST + d['rest']['m_mag'] + flb['m_sled']
    log('Part D item 3.  The lift and the hand-over at the loading place, for the sled as a body, with its hold across the track.  SIM (P1), with FORMULA where said.')
    log()
    log('1. THE SLED, THE FLOOR AND THE LAUNCH.')
    log('   The ladder is round 45\'s corrected one: rails of 1,000 mm2, glass walls, a margin of %.2f under the spacecraft (%.0f kg of magnets on a meter, %.1f T, %.2f MA-turns)' % (MARGIN, d['craft']['m_mag'], d['craft']['B_peak'], d['craft']['NI'] / 1e6))
    log('   and 1.25 along the rest (%.1f kg/m, %.2f MA-turns).  The floor is round 44\'s, sized again by its own tool for this sled: %.0f kA-turns in a coil side and %.0f kg' % (d['rest']['m_mag'], d['rest']['NI'] / 1e6, fl['NIt'] / 1e3, fl['m_track']))
    log('   on a meter under the spacecraft\'s stretch (round 44: 366 and 168), %.0f kA-turns and %.1f kg under the rest (44 and 10.5); the sled\'s floor magnets %.1f and %.1f kg/m.' % (flb['NIt'] / 1e3, flb['m_track'], fl['m_sled'], flb['m_sled']))
    log('   Mass on each meter: %.0f kg under the spacecraft (200 m), %.0f kg on the 20 m of magnets beyond each end of it, %.0f kg along the rest (9,760 m).' % (m_cz, m_tp, m_rs))
    log('   Sled %.0f t, loaded %.0f t.  Launch %.1f min, braking %.1f min (SIM) [%s].' % (L['sled'] / 1e3, L['loaded'] / 1e3, L['minutes'], L['b_min'], L['log']))
    acc0 = float(L['s_a'][0])
    log('   At the start the thrust is %.2f MN and the sled gains %.3f m/s each second (round 44 read the book\'s heavier sled: %.3f).  It passes' % (L['s_F'][0] / 1e6, acc0, float(r43.series()['a'][0])))
    for v_ in (80.0, 100.0, 120.0, 150.0, 160.0):
        log('      %4.0f m/s after %5.1f s and %6.0f m' % (v_, float(np.interp(v_, L['s_v'], L['s_t'])), float(np.interp(v_, L['s_v'], L['s_x']))))
    x2 = float(np.interp(V2_44, L['s_v'], L['s_x']))
    log('   The weight is %.3f m/s2 at rest and %.3f at 200 m/s.  The floor is needed to %.0f m/s, so it is %.0f m long (round 44: 10,880 m with the heavier sled\'s speeds).' % (a0, -a_net(200.0), V2_44, L_SLED + x2))
    out['sizes'] = dict(m_cz=m_cz, m_tp=m_tp, m_rs=m_rs, sled=L['sled'], loaded=L['loaded'], minutes=L['minutes'], b_min=L['b_min'], acc0=acc0, x2=x2, floor_len=L_SLED + x2,
                        fl={k: fl[k] for k in ('NIt', 'NIs', 'm_track', 'm_sled', 'stiff', 'side', 'q')}, flb={k: flb[k] for k in ('NIt', 'NIs', 'm_track', 'm_sled', 'stiff', 'side', 'q')})
    log()
    log('2. STIFF, JOINTED OR BENDING.  The sled is taken as a chain of pieces 10 m long that bend against each other (P2): 1,000 pieces, each with its own place')
    log('   toward the floor and across the track, its own magnets on their carriers, and its own ladder current.  Heave, pitch, sway and yaw are what the chain does')
    log('   as a whole; bending is what it does besides.  The frame is %.0f kg/m (lsm_config.py) of the repository\'s carbon fibre (%.0f GPa, %.0f kg/m3, round 37);' % (M_FRAME, E_CF / 1e9, RHO_CF))
    log('   half of it is taken to lie in four chords [ASSUMED], %.1f m apart toward the floor and %.0f m apart across the track [ASSUMED].  That gives' % (H_FRAME, B_FRAME))
    log('   E I = %.2e N m2 toward the floor and %.2e N m2 across the track.' % (EIz, EIy))
    log('   A beam on a hold of stiffness k for each meter carries a load to its neighbours over about (4 E I / k)^(1/4) (round 37\'s V3).  For this frame:')
    kf_c, kf_b = -fl['stiff'], -flb['stiff']
    km0 = math.pi / tau_m / math.tan(delta) * f_pk / L_SLED
    rows = (('toward the floor, on the floor, under the craft', EIz, kf_c), ('toward the floor, on the floor, the rest', EIz, kf_b),
            ('toward the floor, on the ladders at 120 m/s, craft', EIz, lad['craft']['kinf'] * one_pole(120.0 / lad['craft']['vc'])),
            ('toward the floor, on the ladders at 120 m/s, rest', EIz, lad['rest']['kinf'] * one_pole(120.0 / lad['rest']['vc'])),
            ('across the track, on the floor, under the craft', EIy, kf_c + km0), ('across the track, on the floor, the rest', EIy, kf_b + km0))
    bend = {}
    for name, EI, k in rows:
        lam = (4 * EI / k) ** 0.25
        bend[name] = dict(k=k, lam=lam)
        log('      %-52s k = %10.0f N/m2   reach %6.1f m' % (name, k, lam))
    log('   Every reach is far below the sled\'s 10 km and below the 240 m under the spacecraft.  So a stiff 10 km sled would be wrong by a wide margin: its ends')
    log('   would be taken to help hold the spacecraft, and they do not.  What the spacecraft\'s own body adds is NOT KNOWN (a cylinder 6 to 8 m across, round 40).  It')
    log('   is run both ways: the 240 m under it as one stiff body, as rounds 44 and 45 took it, and with no stiffness from the spacecraft at all.')
    out['bend'] = bend; out['EI'] = dict(z=EIz, y=EIy)
    log()
    log('3. WHAT PUSHES THE SLED ACROSS THE TRACK, AND WHAT THE MOTOR CAN GIVE (FORMULA Q2 and Q5 on this sled\'s figures).')
    log('   THE FLOOR pushes the sled off the middle with as much stiffness as it holds the gap with (Q2): %.3f MN/m for each meter under the spacecraft and %.2f kN/m' % (kf_c / 1e6, kf_b / 1e3))
    log('   along the rest, with all the weight on the floor.  Left alone any part of the sled runs off as exp(t / %.3f s): a doubling time of %.3f s.' % (math.sqrt(m_cz / kf_c), math.log(2) * math.sqrt(m_cz / kf_c)))
    log('   THE MOTOR\'S SIDEWAYS FORCE.  lsm_simulation.py has no force across the track in it.  Round 43\'s Q5 gives it from the thrust: toward the stator')
    log('   (K B / 2) cos(delta) where the thrust is (K B / 2) sin(delta).  lsm_config.py: stators on both sides, pole pitch %.0f m, gap %.0f mm, design thrust %.2f MN at' % (tau_m, gap_m * 1e3, f_pk / 1e6))
    log('   delta = %.0f degrees, which is the angle the simulation runs at while the thrust is the limit.  Round 43 Part W took %.0f degrees; that is the old stator\'s' % (math.degrees(delta), math.degrees(d_tgt)))
    log('   target angle, which the ruled stator does not use.  So:')
    f_stat = f_pk / math.sin(delta) / L_SLED
    f_thr = math.sin(E_MAX) * f_pk / L_SLED
    log('      the most force across the track with no thrust (one wall pulling, the other pushing, full current):   %.2f kN on each meter of sled, %.1f MN in all' % (f_stat / 1e3, f_stat * L_SLED / 1e6))
    log('      under thrust, one wall\'s angle up and the other\'s down by e: sin(e) x thrust; with a tenth of the thrust given up: %.2f kN on each meter, %.1f MN in all' % (f_thr / 1e3, f_thr * L_SLED / 1e6))
    log('      the motor\'s own pull off the middle at %.0f degrees, both walls pulling: %.2f kN/m for each meter of sled (round 43 had %.2f at %.0f degrees)' % (
        math.degrees(delta), km0 / 1e3, math.pi / tau_m / math.tan(d_tgt) * f_pk / L_SLED / 1e3, math.degrees(d_tgt)))
    y_c0, y_c1 = f_stat / (kf_c), f_thr / (kf_c + km0)
    log('   Against the floor\'s push: on its own meter the motor holds the spacecraft\'s stretch only while it is less than %.1f mm off the middle with no thrust, and' % (y_c0 * 1e3))
    log('   %.1f mm under thrust with a tenth given up.  Along the rest of the sled the same motor holds %.0f mm and more: it has %.0f times what the floor asks there.' % (y_c1 * 1e3, 1e3 * f_thr / (kf_b + km0), f_thr / ((kf_b + km0) * ROOM_WALL)))
    log('   THE CONTROL LAW in the runs: each stretch of stator reads the sled\'s place y and speed across the track where it is, and %.0f ms later pushes with' % (DELAY * 1e3))
    log('   -(Kp y + Kd y\'), no more than the limit above.  Kp is %.0f times what pushes that meter off the middle at the most; Kd gives %.1f of critical damping.' % (KP_OVER, ZETA))
    log('   Kp = %.2f MN/m and Kd = %.0f kN s/m for each meter under the spacecraft, %.1f kN/m and %.2f kN s/m along the rest.  [ASSUMED: the law, the %.0f ms, the factor %.0f,' % (
        KP_OVER * (kf_c + km0) / 1e6, 2 * ZETA * math.sqrt((KP_OVER - 1) * (kf_c + km0) * m_cz) / 1e3, KP_OVER * (kf_b + km0) / 1e3, 2 * ZETA * math.sqrt((KP_OVER - 1) * (kf_b + km0) * m_rs) / 1e3, DELAY * 1e3, KP_OVER))
    log('   that one stretch of stator is %.0f m long and reads the mean over its length, and a frame that damps its own bending by 1%% of critical at 50 Hz.]' % L_CTRL)
    # the speed in the hand-over from which the ladders alone hold the spacecraft's stretch (FORMULA P5, Q2, Q5)
    m_zm = M_SC / ZONE + m_tp
    kfz = m_zm * a0 * float(np.sum(floor_waves(fl)[0] * floor_waves(fl)[1]))
    lc = lad['craft']; zf_, g_, gp_ = flux_shape(lc)
    v_hold = None
    for v_ in np.arange(V1_44, V2_44 + 0.01, 0.1):
        f_ = (v_ - V1_44) / (V2_44 - V1_44)
        sp = one_pole(v_ / lc['vc'])
        Pz = lc['kinf'] * g_ * gp_ * sp
        zq = float(np.interp(f_ * m_zm * a0, Pz[:int(np.argmax(Pz)) + 1], zf_[:int(np.argmax(Pz)) + 1]))
        if lc['kap'] * sp * float(np.interp(zq, zf_, g_)) ** 2 > (1 - f_) * kfz + km0:
            v_hold = float(v_); break
    lr = lad['rest']; spr = one_pole(V2_44 / lr['vc'])
    zr = m_rs * a0 / (lr['kinf'] * spr)
    ky_r = lr['kap'] * spr * zr ** 2
    log('   THE LADDERS ALONE (FORMULA P5).  While the floor carries the weight with the magnets on the middle line, the ladders hold nothing across the track.  In the')
    log('   hand-over their hold grows as the square of the share they carry, and the floor\'s push off the middle falls with its share.  Under the spacecraft the')
    log('   ladders\' hold passes the floor\'s push and the motor\'s pull together at %s, when the ladders carry %.0f%% of the weight.  From there the ladders alone' % ('%.0f m/s' % v_hold if v_hold else 'no speed', 100 * (v_hold - V1_44) / (V2_44 - V1_44) if v_hold else 0.0))
    log('   hold the spacecraft\'s stretch.  Along the rest of the sled the ladders hold with %.0f N/m for each meter at %.0f m/s, against the motor\'s own pull of %.0f N/m:' % (ky_r, V2_44, km0))
    log('   the rest of the sled is not held by its ladders alone at any speed below %.1f km/s (partD3_ladder.txt), and if it is left alone it runs off as' % (jload('partD3_ladder_hold.json')['v_alone'] / 1e3))
    log('   exp(t / %.2f s), a doubling time of %.2f s.  With the motor\'s pull taken away (delta at 90 degrees, or no current) it swings on its ladders with a period of %.1f s.' % (
        math.sqrt(m_rs / (km0 - ky_r)), math.log(2) * math.sqrt(m_rs / (km0 - ky_r)), 2 * math.pi * math.sqrt(m_rs / ky_r)))
    out['motor'] = dict(f_stat=f_stat, f_thr=f_thr, km0=km0, y_c0=y_c0, y_c1=y_c1, kf_c=kf_c, kf_b=kf_b, delta=delta, v_hold=v_hold, ky_rest=ky_r, td_rest=math.log(2) * math.sqrt(m_rs / (km0 - ky_r)))
    if not R:
        log()
        log('THE RUNS: not there yet (part RUN).')
        jsave(out, 'partD3.json'); log.close()
        return
    hot = max(max(lad[q_]['hot_rung'][lad[q_]['v'].index(100.0)], lad[q_]['hot_rail'][lad[q_]['v'].index(100.0)]) for q_ in ('craft', 'rest'))
    b = R['base']
    log()
    log('4. THE SEQUENCE, in the run as designed (the spacecraft\'s stretch stiff, hand-over from %.0f to %.0f m/s, control on).' % (V1_44, V2_44))
    log('   %.0f s: the stators are switched on and hold the sled across the track.  %.0f s: the floor\'s current starts up, over %.0f s.  0 s: the thrust starts.' % (T_ON, T_UP, T_RAMP))
    log('   %8s %8s %8s | %6s | %10s %10s %10s | %9s %9s | %9s %9s %9s | %10s %10s' % ('time s', 'm/s', 'm', 'floor', 'frame mm', 'magnets', 'rest mm', 'ladders', 'floor', 'across', 'across', 'motor', 'drag kN', 'heat kW'))
    log('   %8s %8s %8s | %6s | %10s %10s %10s | %9s %9s | %9s %9s %9s | %10s %10s' % ('', '', '', 'set to', 'craft', 'craft mm', 'most', 'carry', 'carries', 'craft mm', 'rest mm', 'kN/m', 'whole sled', 'in ladders'))
    t_ = col(b, 't')
    marks = [T_ON, T_UP, T_UP + 1.0, T_UP + 2.0, T_UP + 5.0, T_UP + 10.0, T_UP + 20.0, -0.05] + [float(np.interp(v_, L['s_v'], L['s_t'])) for v_ in (5.0, 10.0, 20.0, 40.0, 60.0, 80.0, 90.0, 100.0, 110.0, 120.0, 150.0, 195.0)]
    seq = []
    for tm in marks:
        i = int(np.argmin(abs(t_ - tm)))
        q = {n: float(col(b, n)[i]) for n in REC}
        seq.append(q)
        log('   %8.1f %8.1f %8.0f | %6.2f | %10.2f %10.2f %10.2f | %8.0f%% %8.0f%% | %9.3f %9.3f %9.3f | %10.1f %10.1f' % (q['t'], q['v'], q['x'], q['share'], q['z_zone'] * 1e3, q['zc_zone'] * 1e3, q['zc_rest_max'] * 1e3,
                                                                                                             100 * q['lad_share'], 100 * q['floor_share'], q['y_zone'] * 1e3, q['y_rest'] * 1e3, max(q['fc_zone'], q['fc_rest']) / 1e3, q['drag'] / 1e3,
                                                                                                             (q['p_zone'] + q['p_rest']) / 1e3))
    log('   (frame, magnets: how far toward the Earth from the place where the magnets are on the ladders\' middle line; at rest the sled sits %.0f mm low on its rests.' % (E_REST * 1e3))
    log('   rest: the largest offset of any magnets along the rest of the sled.  heat: what the ladders take at that moment, whole sled.)')
    zt = col(b, 'z_zone'); pre = t_ < 0
    t1 = float(t_[pre][np.argmax(np.abs(zt[pre]) < 1e-3)]) - T_UP if (np.abs(zt[pre]) < 1e-3).any() else None
    t5 = float(t_[pre][np.argmax(np.abs(zt[pre]) < 5e-3)]) - T_UP if (np.abs(zt[pre]) < 5e-3).any() else None
    log('   THE LIFT.  The spacecraft\'s stretch is within 5 mm of the middle line %s after the floor\'s current starts up and within 1 mm %s.  It does not bounce:' % ('%.1f s' % t5 if t5 else 'not in the time given', '%.1f s' % t1 if t1 else 'not in the time given'))
    c_rest = [q for q in lad['craft']['bounce'] if q['v'] == 0.0 and q['f'] == 0.6][0]
    log('   the ladders brake any movement of the standing magnets through them, with %.0f kN s/m for each meter under the spacecraft (P4), which is %.0f times' % (c_rest['c'] / 1e3, c_rest['c'] / (2 * math.sqrt(kf_c * m_cz))))
    log('   what would stop the bounce on the floor\'s own spring (%.2f Hz).  Round 44 had the sled still bouncing by 16 mm when the motors started; it read the' % (math.sqrt(kf_c / m_cz) / (2 * math.pi)))
    log('   ladder\'s steady push at each speed, which has no such braking in it.')
    out['seq'] = seq; out['lift'] = dict(t1=t1, t5=t5, c_rest=c_rest['c'])
    log()
    log('5. EVERY RUN.  The largest movement in each direction after the thrust starts (across the track: at any time), against the room: %.0f mm at the walls across' % (ROOM_WALL * 1e3))
    log('   the track; toward the floor %.0f mm from the middle line to the rests and %.0f mm to the floor\'s cryostat; away from it, the ladders\' push is greatest at 75 mm.' % (E_REST * 1e3, ROOM_FLOOR * 1e3))
    for h in HEAD:
        log(h)
    for k in cases():
        if k in R:
            row_of(log, k, R[k], hot)
    log('   (magnets: the largest offset of any carrier from the ladders\' middle line while the sled moves.  frame outward: how far the frame went beyond the middle')
    log('   line away from the floor.  tip, turn: one end of the spacecraft\'s 240 m against the other.  ladder: the most that the run leaves in a meter of ladder,')
    log('   all its metal taken together (%.1f kg/m, 900 J/kg/K), and the hottest metal at %.2f times that (the rungs under the rest of the sled\'s magnets, from the' % (lad['craft']['kgm'], hot))
    log('   ladder wave by wave at 100 m/s; under the spacecraft\'s magnets the rungs are at %.2f times the mean).' % lad['craft']['hot_rung'][lad['craft']['v'].index(100.0)])
    log('   motor: the largest push across the track that the control gave on a meter.  thrust given up: at the moment of the largest push under thrust.)')
    out['runs'] = {k: dict(big=R[k]['big'], lost=R[k]['lost'], touched=R[k]['touched'], heat_K=R[k]['heat_K'], heat_X=R[k]['heat_X'], hot=R[k]['heat_K'] * hot, wall=R[k].get('wall')) for k in R}
    log()
    log('6. THE FORCES ON EACH METER, in the run as designed (the largest in the run).')
    bb = b['big']
    log('   the floor\'s push outward %.1f kN/m under the spacecraft (the weight there is %.1f kN/m); the ladders\' push %.1f kN/m under the spacecraft and %.2f kN/m along the rest;' % (
        bb['f_floor'] / 1e3, m_cz * a0 / 1e3, bb['f_lad_zone'] / 1e3, bb['f_lad_rest'] / 1e3))
    log('   across the track: the floor %.3f kN/m, the motor\'s own pull %.3f kN/m, the ladders\' hold %.3f kN/m, the control %.3f kN/m under the spacecraft and %.3f kN/m' % (
        bb['f_side_floor'] / 1e3, bb['f_side_mot'] / 1e3, bb['f_side_lad'] / 1e3, bb['f_ctrl_zone'] / 1e3, bb['f_ctrl_rest'] / 1e3))
    log('   along the rest; the ladders\' drag on the whole sled %.1f kN at the most, against a thrust of %.1f MN.' % (bb['drag'] / 1e3, L['s_F'][0] / 1e6))
    hx = np.array(b['heat']); xh = b['heat_x0'] + np.arange(len(hx)) * b['heat_dx']
    log('   THE LADDERS\' HEAT along the track after the run as designed (K, all the metal of a meter taken together; the hottest metal is %.2f times this):' % hot)
    log('      ' + '  '.join('%.0f m: %.2f' % (x_, float(np.interp(x_, xh, hx))) for x_ in (0.0, 2500.0, 4900.0, 5000.0, 5100.0, 5300.0, 5600.0, 5800.0, 6000.0, 7500.0, 10000.0, 10500.0, 11000.0, 12000.0)))
    log('      (the sled stands from 0 to 10,000 m with the spacecraft at 4,880 to 5,120 m; the run ends at %.0f m/s with the sled\'s tail at %.0f m.)' % (col(b, 'v')[-1], col(b, 'x')[-1]))
    # ---- growth
    log()
    log('7. WHERE SOMETHING GROWS (doubling times read from the runs).')
    grow = {}
    for k, name, lo, hi in (('each 10 m of stator by itself, frame with no damping', 'y_rest', 1e-5, 2e-2), ('no control from the lift', 'y_zone', 3e-4, 3e-2), ('no control from the lift', 'y_rest', 3e-4, 3e-2), ('control stops at 50 m/s', 'y_zone', 3e-4, 3e-2), ('control stops at 50 m/s', 'y_rest', 3e-4, 3e-2),
                            ('control stops at 150 m/s', 'y_rest', 3e-4, 3e-2), ('control stops at 150 m/s', 'y_zone', 3e-4, 3e-2), ('the same, no control', 'y_rest', 3e-4, 3e-2),
                            ('craft not stiff', 'y_zone', 1e-5, 2e-2), ('delay 100 ms', 'y_rest', 2e-3, 3e-2), ('the empty sled coming back', 'zc_zone_max', 1e-3, 1e-1),
                            ('no dampers', 'zc_zone_max', 3e-3, 1e-1), ('no dampers', 'zc_rest_max', 5e-3, 1e-1)):
        if k not in R:
            continue
        r = R[k]
        tt = col(r, 't'); yy = col(r, name)
        if k.startswith('control stops at'):
            v_off = float(k.split()[3]); sel = col(r, 'v') >= v_off
        elif k == 'no dampers':
            sel = tt > 0
        else:
            sel = tt > (T_UP if ('coming back' not in k and 'the same' not in k) else 0.0)
        td = doubling(tt[sel], yy[sel], lo, hi)
        grow[k + '|' + name] = td
        log('   %-44s %-12s doubling time %s; %s' % (k, name, ('%.3f s' % td) if td else 'none found', ('touches a wall at %.2f s, %.0f m/s' % (r['touched'], at(r, 'v', 't', r['touched']))) if r['touched'] is not None else (
            'lost at %.2f s, %.0f m/s' % (r['lost'], at(r, 'v', 't', r['lost'])) if r['lost'] is not None else 'held to the end')))
    out['grow'] = grow
    # ---- the bounce on the ladders, loaded and empty (FORMULA P3 with the carriers' spring and damper)
    log()
    log('   THE BOUNCE ON THE LADDERS (FORMULA: the roots of a meter of frame, its carrier and the ladder\'s circuit together).  Growth in a second; minus means it dies.')
    dz_ = designs()
    k2c, k2r = dz_['craft']['stiff'], dz_['rest']['stiff']
    c2c, c2r = k2c * E_C2 / dz_['r42']['stiff'], k2r * E_C2 / dz_['r42']['stiff']
    lc, lr = lad['craft'], lad['rest']
    log('   %8s | %22s %22s %22s %22s | %22s' % ('m/s', 'under the spacecraft', 'the same, no dampers', 'spacecraft gone', 'gone, magnets a tenth', 'the rest of the sled'))
    bg = []
    for v_ in (10.0, 22.0, 40.0, 80.0, 120.0, 200.0, 500.0, 1000.0, 3000.0, 10000.0, 30000.0):
        row = [bounce_growth(m_cz - dz_['craft']['m_mag'], dz_['craft']['m_mag'], k2c, c2c, lc['kinf'], lc['tau_c'], v_),
               bounce_growth(m_cz - dz_['craft']['m_mag'], dz_['craft']['m_mag'], k2c, 0.0, lc['kinf'], lc['tau_c'], v_),
               bounce_growth(m_tp - dz_['craft']['m_mag'], dz_['craft']['m_mag'], k2c, c2c, lc['kinf'], lc['tau_c'], v_),
               bounce_growth(m_tp - dz_['craft']['m_mag'], dz_['craft']['m_mag'], k2c, c2c, lc['kinf'] * 0.01, lc['tau_c'], v_),
               bounce_growth(m_rs - dz_['rest']['m_mag'], dz_['rest']['m_mag'], k2r, c2r, lr['kinf'], lr['tau_c'], v_)]
        bg.append(dict(v=v_, rows=row))
        log('   %8.0f | %s' % (v_, ' '.join('%12.3f /s %5.1f Hz' % q_ for q_ in row[:4]) + ' | %12.3f /s %5.1f Hz' % row[4]))
    log('   (the doubling time of a growing bounce is 0.693 over its growth.  "Spacecraft gone": the heavy magnets on the bare frame, %.0f kg on %.0f kg, as on the' % (dz_['craft']['m_mag'], m_tp - dz_['craft']['m_mag']))
    log('   empty sled and on the 20 m beyond each end of the spacecraft.  The damper between carrier and frame needs a heavy frame to work against.)')
    out['bounce'] = bg
    ret_key = 'the empty sled coming back, heavy magnets at a tenth'
    if ret_key in R:
        r = R[ret_key]
        r0 = R.get('the empty sled coming back')
        log()
        if r0 is not None:
            log('   THE EMPTY SLED WITH ITS MAGNETS AS THEY ARE: %s.' % ('the heavy magnets under the spacecraft\'s place bounce harder and harder and are lost at %.2f s, at %.0f m/s' % (r0['lost'], 230.0 - r0['a_b'] * r0['lost']) if r0['lost'] is not None else 'held'))
            log('   The table below is the run with those magnets\' current run down to a tenth for the way back [ASSUMED remedy, not designed].')
        log('8. THE EMPTY SLED COMING BACK.  It brakes at %.2f m/s2 (%.2f MN on %.0f t, from this sled\'s run with --brake), so it passes from %.0f to %.0f m/s in %.1f s' % (
            r['a_b'], L['b_F'], L['sled'] / 1e3, V2_44, V1_44, (V2_44 - V1_44) / r['a_b']))
        log('   and stops %.0f m after %.0f m/s.  The floor has to be under its tail from %.0f m/s on, so the sled stops with its tail %.0f m inside the floor\'s back end.' % (r['x_back'], V2_44, V2_44, r['x_back']))
        log('   The floor takes the weight as the speed falls from %.0f to %.0f m/s; %.0f s after the stop its current is run down over %.0f s and the sled is set down.' % (V2_44, V1_44, r['hold'], T_RAMP))
        t_ = col(r, 't')
        log('   %8s %8s | %6s | %10s %10s %10s | %9s %9s | %9s %9s' % ('time s', 'm/s', 'floor', 'frame mm', 'magnets', 'rest mm', 'ladders', 'floor', 'across mm', 'motor kN/m'))
        ret = []
        for tm in [0.0, 2.0, 4.0, 5.3, 6.0, 7.2, 9.0, r['t_stop'], r['t_stop'] + 2, r['t_stop'] + 10, r['t_stop'] + r['hold'], r['t_stop'] + r['hold'] + 1, r['t_stop'] + r['hold'] + 2, r['t_stop'] + r['hold'] + 6, t_[-1]]:
            i = int(np.argmin(abs(t_ - tm)))
            q = {n: float(col(r, n)[i]) for n in REC}
            ret.append(q)
            log('   %8.1f %8.1f | %6.2f | %10.2f %10.2f %10.2f | %8.0f%% %8.0f%% | %9.3f %9.3f' % (q['t'], q['v'], q['share'], q['z_zone'] * 1e3, q['zc_zone'] * 1e3, q['zc_rest_max'] * 1e3, 100 * q['lad_share'], 100 * q['floor_share'],
                                                                                     max(q['y_zone'], q['y_rest']) * 1e3, max(q['fc_zone'], q['fc_rest']) / 1e3))
        out['return'] = dict(rows=ret, a_b=r['a_b'], x_back=r['x_back'], t_stop=r['t_stop'])
    jsave(out, 'partD3.json')
    log.close()


PARTS = dict(LAD=part_lad, CHK=part_chk, RUN=part_run, D3=part_d3)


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
