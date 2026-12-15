#!/usr/bin/env python3
"""
Round 43: superconducting coils in the track, coils fed from the HVDC system, and solenoids or hydraulics on the sled.
Book: Orbital Ring Engineering, Volume I: Chapters 7 and 10 (a study; no default is changed, the book is not edited).
Run: python tools/round43_track_coils.py [part ...]
     parts: P A B W C D REL R E (default: all of these, in that order)
            REL is round 35's planned release with a picture every tenth of a second; it is kept, and R reads it
Environment: ORBITAL_RING_ALT_KM, ORBITAL_RING_CABLE, ORBITAL_RING_HW_KGM (the ring, through ring_altitude.py)

Brief: Vol_III/Claude_Code_instructions_round43_track_coils_and_dampers_2026-12-15.md.
Report: docs/round43_track_coils_and_dampers_2026-12.md.  Formulas: docs/round43_derivations_2026-12.md (V1 to V9 of
this round are named Q1 to Q9, since V was round 37's letter).  Logs: runs/round43_logs/.

Continues round 42 and uses its tool as it stands: the loads, the ladder of Part D (tools/round42_sled_ems_eds.py:
Track, fin_design, design), the windings with no iron (field_at_track, winding_field), the sheet (reflect) and the tapes.
New here:
  coil against coil    two rows of windings with no iron facing each other across a gap, their poles side by side across
                       the track and the same all along it (FORMULA Q1): the force, both stiffnesses, the fields, the tape
  the sled on a spring a run in time of the craft, the frame and the magnets' carrier on the ladders' spring over a wall
                       that is not straight, with a damper between carrier and frame (SIM, Part C)
  a release spread     round 35's planned release (SIM) added up over the time of the spread, which the model allows
                       because it is linear (FORMULA Q8)
Nothing of a launch's thrust or profile is assumed: every speed, acceleration and time is read from a run of lsm_simulation.py.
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

import round42_sled_ems_eds as r42

r40, r37 = r42.r40, r42.r37
LOGS = os.path.join(ROOT, 'runs', 'round43_logs')
os.makedirs(LOGS, exist_ok=True)
MU0 = r42.MU0
G0 = r42.G0
M_SC, L_SLED, L_RING = r42.M_SC, r42.L_SLED, r42.L_RING
M_REST = r42.M_SLED_REST            # 355 kg/m, the sled with no bearing
L_CRAFT, ZONE, U_REL, V_ZERO = r42.L_CRAFT, r42.ZONE, r42.U_REL, r42.V_ZERO
THRUST_END = r42.THRUST_END
TAPE_G = 8.2e-3                     # kg for a meter of 12 mm tape, the book's figure (the brief)
HALF = 0.5                          # the tape at half of its limit (Chapter 7's rule for a requirement)
RATE = 1.25                         # what the currents can give over what the load asks (round 37's margin)
T_HOT, CRYO_EFF = 400.0, 0.05       # the cold plant's rule in lim_config.py: work = heat x (T_hot - T) / T / 0.05
trapz = getattr(np, 'trapezoid', None) or np.trapz


class Log(r37.Log):
    def __init__(self, name):
        self.path = os.path.join(LOGS, name)
        self.f = open(self.path, 'w', encoding='utf-8')
        self('%s   (tools/round43_track_coils.py, %s)' % (name, time.strftime('%Y-%m-%d %H:%M')))


def jsave(obj, name):
    json.dump(obj, open(os.path.join(LOGS, name), 'w'), indent=1, default=float)


def jload(name, folder=None):
    return json.load(open(os.path.join(folder or LOGS, name)))


def cold_work(T):
    """Watts of compressor for each watt taken out at T, by the repository's own rule for the ring's cold plant."""
    return (T_HOT - T) / T / CRYO_EFF


def a_at(v):
    return r40.a_net(v)


def series():
    return r40.design_series()


# ----------------------------------------------------------------------------------------------------------------------
# COIL AGAINST COIL (FORMULA Q1): two rows of windings with no iron, their coil sides running ALONG the track, a pole
# every `tau` ACROSS it, the same all along the track.  Row s is on the sled, row t on the track; `g` is from the face
# of one winding to the face of the other.
# ----------------------------------------------------------------------------------------------------------------------
class Pair:
    def __init__(self, tau, NIs, NIt, ds, dt, g, wc=None, n_max=59):
        self.tau, self.NIs, self.NIt, self.ds, self.dt, self.g = tau, NIs, NIt, ds, dt, g
        self.wc = 0.6 * tau if wc is None else wc
        n, k = r42.k_waves(tau, n_max)
        self.n, self.k = n, k
        Ks = r42.sheet_amp(NIs, tau, self.wc, n, k) * (1 - np.exp(-k * ds)) / (k * ds)
        Kt = r42.sheet_amp(NIt, tau, self.wc, n, k) * (1 - np.exp(-k * dt)) / (k * dt)
        self.p_n = MU0 / 4.0 * Ks * Kt * np.exp(-k * g)            # the pull of each wave on a square meter (N/m2)

    def pull(self, dg=0.0, dy=0.0):
        """Pull on a square meter with the gap opened by dg and the sled moved dy across the track."""
        return float(np.sum(self.p_n * np.exp(-self.k * dg) * np.cos(self.k * dy)))

    def side(self, dy):
        """Force across the track on a square meter (plus: back toward the middle) for a track that pulls."""
        return float(np.sum(self.p_n * np.sin(self.k * dy)))

    def stiff(self):
        """sum k_n p_n: how fast the pull falls as the gap opens, and as much back toward the middle across the track,
        for each square meter (N/m3).  For a track that pushes both signs turn around."""
        return float(np.sum(self.k * self.p_n))

    def fields(self):
        """The largest field in the sled's winding and in the track's (T): each winding's own and the other's on top."""
        own_s = r42.winding_field(self.NIs, self.tau, self.wc, self.ds)
        own_t = r42.winding_field(self.NIt, self.tau, self.wc, self.dt)
        at_t = float(np.sum(abs(r42.field_at_track(self.NIs, self.tau, self.wc, self.ds, self.g, 59)[2])))
        at_s = float(np.sum(abs(r42.field_at_track(self.NIt, self.tau, self.wc, self.dt, self.g, 59)[2])))
        return own_s + at_s, own_t + at_t, at_t, at_s

    def energy(self):
        """Field energy of the track's row by itself, for each square meter of track (J/m2): the sum over its waves of
        mu0 K^2 / (4 k), the field on both sides of a sheet."""
        Kt = r42.sheet_amp(self.NIt, self.tau, self.wc, self.n, self.k) * (1 - np.exp(-self.k * self.dt)) / (self.k * self.dt)
        return float(np.sum(MU0 * Kt ** 2 / (4.0 * self.k)))


def winding(NI, tape, B, tau, wc):
    """Tapes in a coil side, its depth (the tape in half of the winding), and kg of tape on a square meter of row."""
    n = NI / (HALF * tape(B))
    d = n * 0.012 * r37.TAPE_T / 0.5 / wc
    return n, d, n * TAPE_G / tau


def size_pair(q, W, tau, g, tape_s, tape_t, ratio=1.0, rate=RATE):
    """The two rows that pull q (N on each meter of track) on a floor W wide with `rate` in hand: the product of the two
    rows' ampere-turns is fixed by the load, `ratio` is the sled's over the track's.  The
    depths of the windings follow from the tape, which works at half of its limit at the largest field in its winding."""
    ds = dt = 0.03
    NIs = NIt = 5e5
    for _ in range(40):
        P1 = Pair(tau, 1e6, 1e6, ds, dt, g)
        prod = rate * q / W / P1.pull()                      # (NIs/1e6)(NIt/1e6)
        NIs = 1e6 * math.sqrt(prod * ratio); NIt = 1e6 * math.sqrt(prod / ratio)
        P = Pair(tau, NIs, NIt, ds, dt, g)
        Bs, Bt, at_t, at_s = P.fields()
        ns, ds_new, kg_s = winding(NIs, tape_s, Bs, tau, P.wc)
        nt, dt_new, kg_t = winding(NIt, tape_t, Bt, tau, P.wc)
        if abs(ds_new - ds) + abs(dt_new - dt) < 1e-5:
            break
        ds, dt = 0.5 * (ds + ds_new), 0.5 * (dt + dt_new)
        if ds > 2 * tau or dt > 2 * tau:
            return None
    return dict(P=P, tau=tau, g=g, W=W, NIs=NIs, NIt=NIt, Bs=Bs, Bt=Bt, at_t=at_t, at_s=at_s, ns=ns, nt=nt, ds=ds, dt=dt, kg_s=kg_s * W, kg_t=kg_t * W, p=q / W,
                Ks=2 * NIs / tau, Kt=2 * NIt / tau, stiff=P.stiff() * W / rate, energy=P.energy() * W)


# ----------------------------------------------------------------------------------------------------------------------
# PART P: Paul's arrangement.  A U-shaped track; four rows of superconducting coils in its floor, fed; superconducting
# coils at a steady current under the sled; a motor on each wall.
# ----------------------------------------------------------------------------------------------------------------------
W_FLOOR = 4.0            # m, the floor's width (the brief's hand figure)
WALLS = 0.040            # m, the two cryostat walls between the windings' faces: 20 mm on the sled and 20 mm on the track [ASSUMED]
CLEAR = 0.100            # m, the room between the two cryostats (Paul)
EXTRA = (1 + r37.CRYO) * (1 + r37.STRUCT)     # formers, cryostat and carriers on top of the tape (round 37's rule) [ASSUMED]
Q_WALL = 1.25            # W on each m2 of cryostat (the book's rule for the sled) [ASSUMED for the track as well]
TAU_P = 1.0              # m, a pole every meter across the track: four rows in 4 m


def tape_set():
    return {'70 K': r42.Tape42(70, 'ap'), 'A 30 K': r42.SST_30, 'A 20 K': r42.SST_20}


def paul(tau=TAU_P, clear=CLEAR, sled='A 20 K', track='70 K', ratio=1.0, load_kgm=None, a=None, rate=RATE):
    """Paul's arrangement sized for the load at the acceleration a: both rows, the tape, the masses."""
    T = tape_set()
    a = a_at(U_REL) if a is None else a
    load_kgm = M_SC / L_CRAFT + M_REST if load_kgm is None else load_kgm
    m = 0.0
    for _ in range(6):
        q = (load_kgm + m) * a
        d = size_pair(q, W_FLOOR, tau, clear + WALLS, T[sled], T[track], ratio, rate)
        if d is None:
            return None
        m = d['kg_s'] * EXTRA
    d.update(q=q, m_sled=m, m_track=d['kg_t'] * EXTRA, clear=clear, sled=sled, track=track, load_kgm=load_kgm, a=a,
             t_run=math.sqrt((load_kgm + m) / d['stiff']))
    return d


def b_row(x, z, Lc, s, wy, NI, n_coils=7):
    """Field through the floor's plane (the part toward the sled) at the height z over the middle of a row of flat
    rectangular coils Lc long and wy wide, laid end to end with s between one coil's end leg and the next one's, all
    with the same current.  x is along the track from the middle of a join.  Straight filaments (Biot and Savart)."""
    P = np.stack([x, np.zeros_like(x), np.full_like(x, z)], axis=-1)
    B = np.zeros_like(P)
    for j in range(-n_coils, n_coils + 1):
        x0 = s / 2 + j * (Lc + s); x1 = x0 + Lc
        c = [np.array([x0, -wy / 2, 0.0]), np.array([x1, -wy / 2, 0.0]), np.array([x1, wy / 2, 0.0]), np.array([x0, wy / 2, 0.0])]
        for q in range(4):
            B += NI * r42.b_seg(P, c[q], c[(q + 1) % 4])
    return B[:, 2]


def part_p():
    log = Log('partP_pauls_arrangement.txt')
    D = series()
    aR, a0 = a_at(U_REL), r40.a_rest()
    T = tape_set()
    log('Part P.  Paul\'s arrangement: a U-shaped track with four rows of superconducting coils in its floor, fed from the HVDC system; superconducting coils at a')
    log('steady current under the sled, %.0f mm above them; a motor on each wall.  The track pushes the sled outward below the orbital velocity and pulls it toward' % (CLEAR * 1e3))
    log('the casing above it.  FORMULA Q1 to Q4.  The coil sides run ALONG the track, with a pole every `pitch` ACROSS it, the same all along: a place on the')
    log('track and a place on the sled then see a steady field.  Floor %.0f m wide.  The windings\' faces are %.0f mm apart (the room and %.0f mm of cryostat walls' % (W_FLOOR, (CLEAR + WALLS) * 1e3, WALLS * 1e3))
    log('[ASSUMED]).  The currents can give %.2f times the load.  Tape at half of its limit at the largest field in its winding.  Mass = tape x %.1f for formers,' % (RATE, EXTRA))
    log('cryostat and carriers [ASSUMED, round 37\'s rule].  Tape %.1f g for a meter of 12 mm.' % (TAPE_G * 1e3))
    log()
    log('1. THE TWO ROWS for the craft on %.0f m at the release (%.1f g).' % (L_CRAFT, aR / G0))
    log('   %-7s %-7s %-7s | %9s %7s %9s | %9s %7s %9s | %8s | %9s %9s | %8s %8s' % ('pitch', 'sled', 'track', 'sled MA', 'T', 'tape kg/m', 'track MA', 'T', 'tape kg/m', 'T at trk', 'sled kg/m', 'ring kg/m', 'runs ms', 'MJ/m'))
    rows = {}
    for tau in (0.5, 1.0):
        for sl, tr in (('70 K', '70 K'), ('A 30 K', '70 K'), ('A 20 K', '70 K'), ('A 20 K', 'A 30 K'), ('A 20 K', 'A 20 K')):
            d = paul(tau, CLEAR, sl, tr)
            if d is None:
                log('   %-7.1f %-7s %-7s | the windings do not close' % (tau, sl, tr)); continue
            rows['%.1f|%s|%s' % (tau, sl, tr)] = {k_: v for k_, v in d.items() if k_ != 'P'}
            log('   %-7.1f %-7s %-7s | %9.2f %7.1f %9.0f | %9.2f %7.1f %9.0f | %8.2f | %9.0f %9.0f | %8.1f %8.2f' % (tau, sl, tr, d['NIs'] / 1e6, d['Bs'], d['kg_s'], d['NIt'] / 1e6, d['Bt'], d['kg_t'], d['at_t'],
                                                                                                    d['m_sled'], d['m_track'], 1e3 * d['t_run'], d['energy'] / 1e6))
    log('   (MA: ampere-turns in one coil side; T: the largest field in the winding; "T at trk": the sled\'s field at the track\'s winding; sled kg/m: magnets on each')
    log('   meter under the craft; ring kg/m: the track on each meter of ring; "runs": the time in which a gap error grows by e while the track pulls, at 12.6 g;')
    log('   MJ/m: the field energy of the track\'s coils on each meter of ring when they are charged for the release.)')
    hand = math.sqrt(4 * 0.8e6 / (MU0 * math.exp(-math.pi / 0.5 * 0.1)))
    log('   The book session\'s hand figure, 2.2 MA on each meter of width: thin sheets 100 mm apart with nothing in hand give %.2f MA/m.  With real windings, the' % (hand / 1e6))
    log('   cryostat walls and %.2f in hand it is %.1f MA/m on each side for a pitch of 0.5 m, and %.1f MA/m for 1 m.' % (RATE, rows['0.5|A 20 K|70 K']['Ks'] / 1e6, rows['1.0|A 20 K|70 K']['Ks'] / 1e6))
    log()
    # ---- the case carried through
    c = paul()
    P = c['P']
    q = c['q']
    log('2. THE CASE CARRIED THROUGH: a pole every %.1f m (four rows), the sled\'s tape A at 20 K, the track\'s tape the casing\'s at 70 K.' % TAU_P)
    log('   ON THE SLED   under the craft: %.2f MA-turns in a coil side, %.1f T at the most, %.0f kg of magnets on each meter (%.0f kg of it tape).' % (c['NIs'] / 1e6, c['Bs'], c['m_sled'], c['kg_s']))
    log('   ON THE CASING the floor: %.2f MA-turns in a coil side when charged for the release, %.1f T at the most, winding %.0f mm deep; %.0f kg of tape and %.0f kg in all' % (c['NIt'] / 1e6, c['Bt'], c['dt'] * 1e3, c['kg_t'], c['m_track']))
    log('                 on each meter of ring.  Load at the release %.0f kN/m, %.2f MPa on the floor.' % (q / 1e3, q / W_FLOOR / 1e6))
    st_rel = c['stiff']
    log('   WHICH WAY IT IS UNSTABLE (FORMULA Q2).  For rows that are the same all along the track, whatever the pair gains toward and away from the casing it loses')
    log('   across the track.  At the release (the track pulls): the gap runs away with %.1f MN/m for each meter, and the sled is held to the middle across the' % (st_rel / 1e6))
    kw = st_rel * (a0 / aR)                      # the stiffness goes with the force
    log('   track with the same %.1f MN/m.  At rest (the track pushes, %.0f kN/m of weight): the gap is held with %.2f MN/m and the sled slides off across the track' % (st_rel / 1e6, q * a0 / aR / 1e3, kw / 1e6))
    log('   with %.2f MN/m.  Along the rest of the sled (%.0f kg/m): %.1f kN/m for each meter at rest and %.0f kN/m at the release.' % (kw / 1e6, M_REST, kw * M_REST / (M_SC / L_CRAFT + M_REST + c['m_sled']) / 1e3,
                                                                                                                            st_rel * M_REST / (M_SC / L_CRAFT + M_REST + c['m_sled']) / 1e3))
    log('   THE RESPONSE TIME (FORMULA Q3).  The pull goes as exp(-pi x gap / pitch), so the time is sqrt(pitch / (pi a)) whatever the gap: %.1f ms at 12.6 g and' % (1e3 * math.sqrt(TAU_P / (math.pi * aR))))
    log('   %.1f ms at 3 g by that law.  From the windings\' own force curve: %.1f ms and %.1f ms.  With a pitch of 0.5 m: %.1f and %.1f ms.  Round 40\'s iron poles: 13 to 17 ms.' % (
        1e3 * math.sqrt(TAU_P / (math.pi * 3 * G0)), 1e3 * c['t_run'], 1e3 * c['t_run'] * math.sqrt(aR / (3 * G0)), 1e3 * rows['0.5|A 20 K|70 K']['t_run'], 1e3 * rows['0.5|A 20 K|70 K']['t_run'] * math.sqrt(aR / (3 * G0))))
    log('   So the law holds coil to coil, and the gain in time is from the pitch that a 100 mm gap allows, not from the gap.')
    kap = float(np.sum(P.p_n / P.k)) / (2 * P.energy())
    log('   A COIL CLOSED ON ITSELF (FORMULA Q4).  If a track coil is closed while the craft is over it, it keeps its flux: its current falls by %.0f %% as the sled\'s' % (100 * kap))
    log('   magnets arrive (so it is charged that much higher beforehand), and the wrong-way stiffness falls by the same %.0f %%.  The same again if the sled\'s windings' % (100 * kap))
    log('   are closed.  The gap still runs away, in %.1f ms with one side closed and %.1f ms with both.' % (1e3 * c['t_run'] / math.sqrt(1 - kap), 1e3 * c['t_run'] / math.sqrt(max(1 - 2 * kap, 1e-3))))
    log()
    # ---- a larger gap for most of the launch
    log('3. A LARGER GAP FOR MOST OF THE LAUNCH (FORMULA Q1).  Above the orbital velocity, with the currents left as sized for the release at %.0f mm, the room' % (CLEAR * 1e3))
    log('   at which the pull equals the load (the walls\' height limits it long before the currents do):')
    log('   %12s %10s %10s | %14s' % ('speed m/s', 'time min', 'load kN/m', 'room, mm'))
    gaps = []
    for v in (10000.0, 12000.0, 15800.0, 20000.0, 22000.0, 25000.0, 27500.0, 30000.0):
        a = abs(a_at(max(v, 1.0)))
        need = (c['load_kgm'] + c['m_sled']) * a / W_FLOOR
        lo, hi = -0.09, 3.0
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            if P.pull(mid) / RATE > need:
                lo = mid
            else:
                hi = mid
        gaps.append((v, lo))
        log('   %12.0f %10.1f %10.0f | %14.0f' % (v, float(np.interp(v, D['v'], D['t'])) / 60, need * W_FLOOR / 1e3, (CLEAR + lo) * 1e3))
    res9 = {}
    for tau in (0.5, 1.0):
        cc = paul(tau)
        share = cc['P'].pull(0.1) / cc['P'].pull(0.0)
        a_lim = share * aR
        i = int(np.searchsorted(D['a_net'], a_lim))
        cc2 = paul(tau, 0.200)
        g3 = 0.0
        lo, hi = 0.0, 3.0
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            if cc['P'].pull(mid) / cc['P'].pull(0.0) > 3 * G0 / aR:
                lo = mid
            else:
                hi = mid
        res9[tau] = dict(share=share, v=float(D['v'][i]), t=float(D['t'][i]), x=float(D['x'][i]), prod=cc2['NIs'] * cc2['NIt'] / (cc['NIs'] * cc['NIt']), tape=cc2['kg_t'] / cc['kg_t'], g3=CLEAR + lo)
        log('   Pitch %.1f m: at 200 mm the same currents hold %.2f of the release load, so the sled can stay at 200 mm up to %.1f km/s (%.0f of %.0f minutes, %.0f %% of the' % (
            tau, share, D['v'][i] / 1e3, D['t'][i] / 60, D['t'][-1] / 60, 100 * D['x'][i] / D['x'][-1]))
        log('      distance).  A crewed launch at 3 g could ride at %.0f mm.  200 mm all the way to the release: %.2f times the product of the two sides\' ampere-turns,' % (res9[tau]['g3'] * 1e3, res9[tau]['prod']))
        log('      %.2f times the track\'s tape.' % res9[tau]['tape'])
    log('   The response time and the force\'s change for a millimeter of error do not change with the gap: both go with the pitch (pi / pitch = %.2f %% for a mm' % (100 * math.pi / TAU_P * 1e-3))
    log('   at a pitch of 1 m).  Below the orbital velocity the track pushes and the gap holds itself; the sled can ride as high as the walls\' motors allow.')
    import lsm_config as lsm
    log('   THE MOTORS IN THE WALLS.  Their coils are %.0f m high (lsm_config.py).  A sled that rides x higher than where its motor magnets face the stator loses' % lsm.W_COIL)
    log('   x / %.0f m of the thrust: %.0f %% at 200 mm in place of 100 mm, %.0f %% at %.0f mm.  Motor magnets taller than the stator by the travel lose nothing.' % (
        lsm.W_COIL, 100 * 0.1 / lsm.W_COIL, 100 * (res9[1.0]['g3'] - CLEAR) / lsm.W_COIL, res9[1.0]['g3'] * 1e3))
    log()
    # ---- not one gap
    nis_b = c['NIs'] * (M_REST + 0.0) / (c['load_kgm'] + c['m_sled'])
    share1 = P.pull(0.1) / P.pull(0.0)
    log('4. NOT ONE GAP FOR THE WHOLE SLED.  The track\'s coils are the same under the whole sled, so the magnets along the other %.0f m need only %.4f of the' % (L_SLED - ZONE, (M_REST) / (c['load_kgm'] + c['m_sled'])))
    log('   ampere-turns under the craft at the same gap: %.0f kA-turns in a coil side, or %.0f kA-turns at 200 mm.  That is a few kilograms of tape on a meter.' % (nis_b / 1e3, nis_b / share1 / 1e3))
    log('   So the rest of the sled can ride at 200 mm, or higher, all the way.  Where the two lengths meet the frame does not have to step: the magnets under the')
    log('   craft sit 100 mm lower on their carriers than the others.  What it saves is on the sled, not on the ring.')
    log()
    # ---- energy, charging, trimming, the changeover
    W1 = c['energy']
    Wint = float(np.sum(P.p_n / P.k)) / RATE * W_FLOOR
    flux = 2.0 * TAU_P / math.pi * c['at_t']
    i_lap = int(np.searchsorted(D['x'], L_RING)); i_zero = int(np.argmin(abs(D['a_net'])))
    log('5. THE ENERGY IN THE TRACK\'S COILS.  Charged for the release: %.2f MJ on each meter of ring, %.0f TJ around the ring (the launch is 4,612 TJ).' % (W1 / 1e6, W1 * L_RING / 1e12))
    log('   Charged just ahead of the sled and emptied behind it at 30 km/s: %.0f GW in and %.0f GW out.  On top of that, while the craft is over a coil the two' % (W1 * U_REL / 1e9, W1 * U_REL / 1e9))
    log('   rows share %.2f MJ/m: a coil whose current is held takes that from its supply as the craft arrives and gives it back as it leaves, %.0f GW each way.' % (Wint / 1e6, Wint * U_REL / 1e9))
    log('   The sled\'s flux through one turn of a track coil is %.2f Wb for each meter: %.0f kV for each turn while the front of the craft passes.' % (flux, flux * U_REL / 1e3))
    n_pass = float(D['x'][-1]) / L_RING
    tapes_m = c['kg_t'] / TAPE_G                                  # meters of tape on a meter of ring
    ic_t = T[c['track']](c['Bt'])
    e_pass = 0.012 * ic_t * (c['at_t'] / 2.0) * tapes_m           # J on a meter of ring: one cycle of half the step as its amplitude
    cp70 = 200.0                                                  # J/kg/K near 70 K [ASSUMED: copper and Hastelloy are both near this]
    log('   WHAT THE TRACK\'S TAPE SEES AS THE CRAFT PASSES (FORMULA Q7, an estimate at the most).  The magnets under the craft put %.2f T on the track\'s winding.' % c['at_t'])
    log('   It comes on in about %.0f microseconds as the craft\'s front arrives and goes off %.0f ms later.  A tape loses heat when the field across it changes:' % (2 * (CLEAR + WALLS) / U_REL * 1e6, 1e3 * ZONE / U_REL))
    log('   width x critical current x half the step, once a pass, if the whole step lies across the tape.  With %.0f km of tape on each meter of ring (%.1f' % (tapes_m / 1e3, tapes_m * L_RING / 1e12))
    log('   billion km around the ring) that is %.0f kJ on each meter of ring a pass, and it does not depend on the tape\'s temperature (colder tape carries more' % (e_pass / 1e3))
    log('   and there is less of it).  At 70 K it warms the tape by %.1f K a pass [%.0f J/kg/K ASSUMED].  At 20 K the same heat falls on a twelfth of the tape,' % (e_pass / (c['kg_t'] * cp70), cp70))
    log('   whose heat capacity is some 25 times smaller there [handbook order for copper, UNVERIFIED for the tape]: it would not stay at 20 K.')
    log('   The craft passes each meter %.1f times in a launch: %.0f TJ into the cold, %.0f TJ of compressor work at 70 K for one launch (the launch is 4,612 TJ;' % (n_pass, e_pass * n_pass * L_RING / 1e12, e_pass * n_pass * L_RING * cold_work(70.0) / 1e12))
    log('   round 42\'s aluminium ladders lose 8.9 TJ to drag).  A winding laid so that the sled\'s field runs along its tapes loses several times less; how')
    log('   much less is NOT WORKED OUT.  The sled\'s own tape sees a steady field from the track, apart from the joins (item 8) and the trimming.')
    log('   THE CHANGE FROM PUSHING TO PULLING.  The sled passes the orbital velocity %.0f km from its start at %.1f min, and comes back to that stretch after a lap,' % (D['x'][i_zero] / 1e3, D['t'][i_zero] / 60))
    log('   at %.1f min.  So only the first %.0f km ever push, and they have %.0f minutes to be turned around.' % (D['t'][i_lap] / 60, D['x'][i_zero] / 1e3, (D['t'][i_lap] - D['t'][i_zero]) / 60))
    log('   Pushing with the weight takes %.3f of the release current in the track, so little energy is in those coils; charging all of the ring\'s coils for the pull' % (a0 / aR))
    log('   in those %.0f minutes is %.0f GW as a mean.  Coils that are set ahead of time and left charged need no fast charging; what is fast is the trimming.' % ((D['t'][i_lap] - D['t'][i_zero]) / 60, W1 * L_RING / (D['t'][i_lap] - D['t'][i_zero]) / 1e9))
    log('   TRIMMING.  To change the pull by 1 %% the track\'s current changes by 1 %%: %.0f kJ on each meter.  Done for the coils the craft is about to reach, that is' % (2 * 0.01 * W1 / 1e3))
    log('   %.2f GW for each percent held (in ahead, out behind).  A gap error of 5 mm asks for %.1f %%.' % (2 * 0.01 * W1 * U_REL / 1e9, 100 * math.pi / TAU_P * 5e-3))
    log()
    # ---- the cold
    per = 2 * (0.9 * TAU_P + c['dt'] + 0.06)                    # one row's cryostat, around [ASSUMED: 0.9 of the pitch wide, 30 mm of wall top and bottom]
    area = per * W_FLOOR / TAU_P
    log('6. THE COLD.  Four cryostats around the rows: %.1f m2 on each meter of ring, %.1f W into the cold on each meter at %.2f W/m2 [ASSUMED], %.0f MW around the ring.' % (area, area * Q_WALL, Q_WALL, area * Q_WALL * L_RING / 1e6))
    cold = {}
    for name, Tk in (('70 K', 70.0), ('A 30 K', 30.0), ('A 20 K', 20.0)):
        ct = paul(TAU_P, CLEAR, 'A 20 K', name)
        if ct is None:
            continue
        cold[name] = dict(kg_t=ct['kg_t'], m_track=ct['m_track'], work=cold_work(Tk), GW=area * Q_WALL * L_RING * cold_work(Tk) / 1e9, Wm=area * Q_WALL * cold_work(Tk))
        log('   track at %-6s: tape %5.0f kg/m, track %5.0f kg/m; %3.0f W of compressor for each watt; %5.1f kW on each meter of ring, %5.1f GW around the ring' % (
            name, ct['kg_t'], ct['m_track'], cold_work(Tk), cold[name]['Wm'] / 1e3, cold[name]['GW']))
    log('   The casing\'s own bearing and LIMs stand at 10 kW of cold for each 500 m site (Table 16.2), 20 W on a meter, and the ring\'s cold plant at 1.75 MW a site, 156 GW.')
    log('   On the sled (the heat that crosses the cryostat for the whole launch and the braking): the tape against the cold, for each temperature:')
    for name, Tk in (('70 K', 70.0), ('A 30 K', 30.0), ('A 20 K', 20.0)):
        cs = paul(TAU_P, CLEAR, name, '70 K')
        if cs is None:
            log('   sled at %-6s: the windings do not close' % name); continue
        cold['sled ' + name] = dict(kg_s=cs['kg_s'], m_sled=cs['m_sled'], B=cs['Bs'])
        log('   sled at %-6s: tape %5.0f kg/m under the craft, magnets %5.0f kg/m, %.1f T; a watt into it costs %.0f W of compressor if it is taken out by a plant' % (name, cs['kg_s'], cs['m_sled'], cs['Bs'], cold_work(Tk)))
    log()
    # ---- the ring that carries the track
    log('7. THE RING THAT CARRIES THE TRACK (the book\'s own sizing, ring_altitude through round 37\'s ring_for; a casing of 12,000 kg/m and the track on top):')
    ring = {}
    for name, extra in (('no track', 0.0), ('track at 70 K', cold['70 K']['m_track']), ('track at 20 K', cold.get('A 20 K', dict(m_track=float('nan')))['m_track']), ('round 42 A, the steel rail', 1919.0), ('round 42 D, the ladders', 21.0)):
        if not math.isfinite(extra):
            continue
        rg = r37.ring_for(12000.0 + extra)
        ring[name] = dict(extra=extra, m_cable=float(rg['m_cable']), m_ring=float(rg['m_ring']), M_ring=float(rg['M_ring']), tension=float(rg['tension']))
        log('   %-28s casing %8.0f kg/m: cable %8.0f kg/m, ring %8.0f kg/m, %6.0f Mt in all, tension %.0f GN' % (name, 12000.0 + extra, rg['m_cable'], rg['m_ring'], rg['M_ring'] / 1e9, rg['tension'] / 1e9))
    log()
    # ---- joins
    log('8. MANY SMALL COILS: THE JOINS (FORMULA Q6, straight filaments).  Coils laid end to end with the same current.  At a join the two end legs carry opposite')
    log('   currents.  The field toward the sled, over the middle of a row, dips over a join by this share of its value between joins:')
    log('   %22s | %s' % ('legs apart at a join', '  '.join('%8s' % ('%.0f mm up' % (z * 1e3)) for z in (0.10, 0.14, 0.20, 0.24))))
    dips = {}
    x = np.linspace(-2.0, 2.0, 801)
    for s in (0.01, 0.03, 0.05, 0.10):
        row = []
        for z in (0.10, 0.14, 0.20, 0.24):
            B = b_row(x, z, 20.0, s, 0.6 * TAU_P, 1.0)
            Bm = b_row(np.array([10.0 + s / 2]), z, 20.0, s, 0.6 * TAU_P, 1.0)[0]
            row.append(1.0 - B[len(x) // 2] / Bm)
        dips[s] = row
        log('   %19.0f mm | %s' % (s * 1e3, '  '.join('%8.3f' % r_ for r_ in row)))
    z0 = CLEAR + WALLS
    dB = dips[0.05][1] * c['at_s'] / RATE
    log('   The hand figure (the join\'s width over the distance) is about right.  A magnet on the sled, %.0f mm from the track\'s winding, sees the track\'s field of' % (z0 * 1e3))
    log('   %.2f T dip by %.3f T at a join with legs 50 mm apart, in a pulse about %.0f microseconds long at 30 km/s, once for every coil length it travels.' % (c['at_s'] / RATE, dB, 2 * z0 / U_REL * 1e6))
    log('   WHERE THE PULSE\'S HEAT GOES ON THE SLED (ESTIMATES, FORMULA Q6):')
    t_p = 2 * z0 / U_REL
    for Lc in (1.0, 10.0, 100.0):
        rate = U_REL / Lc
        d_al = math.sqrt(r42.AL['rho'] * t_p / (math.pi * MU0))
        e_wall = dB ** 2 / (2 * MU0) * d_al
        ic = r42.SST_20(c['Bs'])
        e_sc = 0.012 * ic * dB / 2.0
        log('      coils %5.0f m long: %6.0f pulses a second.  A metal wall of the cryostat takes about %.2f J/m2 a pulse, %.0f W/m2.  A bare tape in that pulse would' % (Lc, rate, e_wall, e_wall * rate))
        log('         lose about %.2f J for each meter a pulse (width x critical current x half the dip), %.0f W for each meter of tape, at 20 K.' % (e_sc, e_sc * rate))
    log('      So Paul\'s point holds for eddy currents in the winding itself and not for the superconductor: a tape loses heat whenever the field on it changes,')
    log('      and the metal around it (the cryostat, the formers, the tape\'s own copper) carries eddy currents.  A metal wall a few millimeters thick on the sled')
    log('      keeps a pulse of microseconds off the cold parts (its skin is %.2f mm deep for such a pulse) and takes the heat itself.' % (d_al * 1e3))
    log('   THE LAYOUT THAT AVOIDS IT.  Coils pressed end to end do not act as one: each end leg is as wide as its winding and its cryostat, 50 mm or more, and')
    log('   from 140 mm that is a dip of half the field.  What does act as one is a row whose conductors run on along the track without end legs, cut into')
    log('   lengths that are each fed through a pair of leads lying together (which make no field).  Two neighbouring lengths then differ only by what the')
    log('   controller trims, a percent or two, and the dip at a feed point is that share of the table above.  Long lengths, and feed points that do not line up')
    log('   across the four rows, bring it down further.  The casing\'s bearing does the same with long coils and staggered ends.')
    log('   A LARGER GAP halves the dip: at 240 mm between the windings a 50 mm join dips the field by %.2f in place of %.2f, in a pulse twice as long.' % (dips[0.05][3], dips[0.05][1]))
    log('   THE SHAKING.  The pull dips by the same share over about %.1f m at each join, %.3f %% of the craft\'s %.0f m at a time: nothing the craft feels.' % (2 * z0, 100 * dips[0.05][1] * 2 * z0 / L_CRAFT, L_CRAFT))
    # ---- the launch
    sled_bare = M_REST + 5.0
    extra = (c['m_sled'] - 5.0) * ZONE
    L = r40.launch(U_REL, sled_kgm=sled_bare, extra_t=extra / 1e3, brake=True)
    f = r40.fine_pass(M_SC + extra, L_CRAFT, sled_bare)
    log()
    log('9. THE SLED AND THE LAUNCH (SIM).  Magnets %.0f kg/m under the craft (%.0f t) and a few kg/m along the rest: sled %.0f t, loaded %.0f t; launch %.1f min,' % (
        c['m_sled'], c['m_sled'] * ZONE / 1e3, (sled_bare * L_SLED + extra) / 1e3, (sled_bare * L_SLED + extra + M_SC) / 1e3, L['minutes']))
    log('   braking %.1f min [%s].  Into the casing (round 35\'s fine model): %.0f MN, compensation tracks %.0f kN/m of 574, planned movement %.1f mm.' % (L['b_min'], L['log'], abs(f['f_craft']) / 1e6, f['pull'] / 1e3, 1e3 * f['plan_gap']))
    lift0 = (a0 / aR) * P.pull(0.0) / P.pull(-CLEAR)
    log()
    log('10. HOW THE SLED IS LIFTED FROM REST, WITH NO WHEELS.  The sled rests on the floor while the craft is loaded, its windings\' faces %.0f mm from the' % (WALLS * 1e3))
    log('   track\'s.  The floor\'s coils under it are run up, pushing.  At %.3f of their release current the push equals the weight and the sled leaves the floor;' % lift0)
    log('   at %.3f it rides %.0f mm up.  The energy in those coils is then %.1f kJ on a meter: any supply does it in seconds.  The gap holds itself while the' % (a0 / aR, CLEAR * 1e3, W1 * (a0 / aR) ** 2 / 1e3))
    log('   track pushes.  Across the track the sled has to be held from the moment it lifts: by the motors in the walls, by control (Part W).')
    jsave(dict(rows=rows, carried={k_: v for k_, v in c.items() if k_ != 'P'}, kap=kap, gaps=gaps, res9=res9, W1=W1, Wint=Wint, flux=flux, t_lap=float(D['t'][i_lap]), cold=cold, area=area, ring=ring, e_pass=e_pass, n_pass=n_pass, tapes_m=tapes_m, lift0=lift0, dips={str(k_): v for k_, v in dips.items()},
               sled=sled_bare * L_SLED + extra, loaded=sled_bare * L_SLED + extra + M_SC, minutes=L['minutes'], b_min=L['b_min'], f_craft=f['f_craft'], pull=f['pull'], extra=extra, sled_kgm=sled_bare), 'partP.json')
    log.close()


# ----------------------------------------------------------------------------------------------------------------------
# PART A: round 42's ladder with superconducting tape, closed on itself, with no supply
# ----------------------------------------------------------------------------------------------------------------------
R_JOINT = 50e-9          # ohm, one soldered joint between two 12 mm tapes [ASSUMED, an order of size]
CRYO_FACE = 0.020        # m, insulation and shell on each face of a wall that is cold [ASSUMED]
KG_M2_CRYO = 5.0         # kg on each m2 of that insulation and shell [ASSUMED]


def ladder():
    d = r42.design(r42.SST_20)
    return d, d['T']


def field_on_ladder(T, z, x=None):
    """The magnets' field at the ladder's plane at the height z above its middle line, magnets level with it (T): its
    size along one pole pitch.  Straight filaments, both faces of the wall."""
    x = np.linspace(0.0, 2 * T.tau, 81) if x is None else x
    P = np.stack([x, np.zeros_like(x), np.full_like(x, z)], axis=-1)
    B = np.zeros_like(P)
    for y_row in (-T.gy, T.gy):
        for m in range(-4, 5):
            sg = 1.0 if m % 2 == 0 else -1.0
            for ps, pz, ph in T.parts:
                hl, hh = T.lm / 2, ph / 2
                c = [np.array([m * T.tau - hl, y_row, pz - hh]), np.array([m * T.tau + hl, y_row, pz - hh]), np.array([m * T.tau + hl, y_row, pz + hh]), np.array([m * T.tau - hl, y_row, pz + hh])]
                for q in range(4):
                    B += sg * ps * T.NI * r42.b_seg(P, c[q], c[(q + 1) % 4])
    return np.linalg.norm(B, axis=-1), abs(B[:, 1])


def norris(F):
    """Loss of a tape that carries an alternating current of peak F times its limit, in units of mu0 Ic^2 / pi, a cycle."""
    F = min(F, 0.999)
    return (1 - F) * math.log(1 - F) + (1 + F) * math.log(1 + F) - F * F


def part_a():
    log = Log('partA_superconducting_ladder.txt')
    d, T = ladder()
    D = series()
    aR, a0 = a_at(U_REL), r40.a_rest()
    t70 = r42.Tape42(70, 'ap')
    o = T.solve(U_REL, d['z_eq'])
    log('Part A.  Round 42 Part D\'s ladder (two walls, 50 mm of room, tape A at 20 K on the sled) with rails and rungs of superconducting tape in place of aluminium,')
    log('closed on itself, with no supply.  FORMULA Z3 of round 42 and Q7 of this round.  At the release round 42 has %.0f kA rms in each rail and %.1f kA in a rung.' % (o['I'] / 1e3, o['I_rung'] / 1e3))
    log()
    log('1. DOES IT HOLD FROM REST.  A ladder with no resistance keeps the flux through each cell at what it was when the cell last had no current.  The push back')
    log('   for each meter with the magnets %.0f mm off the middle line, both walls:' % (d['z_eq'] * 1e3))
    sc = dict(r42.AL, rho=1e-18)
    Tsc = r42.wall(d['NI'], r42.D_CLEAR, r42.D_HM, r42.D_TAU, r42.D_AC, d['wm'], sc, r42.D_PER_POLE, 2, True, d['wmy'], r42.D_HC, r42.D_KIND, r42.D_AR)
    row = []
    for v in (0.01, 1.0, 100.0, U_REL):
        row.append('%.2f m/s: %.0f kN/m, drag %.3g N/m' % (v, Tsc.solve(v, d['z_eq'])['lift'] * 2 / 1e3, Tsc.solve(v, d['z_eq'])['drag'] * 2))
    log('      no resistance:  ' + ';  '.join(row))
    log('      aluminium:      ' + ';  '.join('%.2f m/s: %.0f kN/m' % (v, T.solve(v, d['z_eq'])['lift'] * 2 / 1e3) for v in (0.01, 1.0, 100.0, U_REL)))
    log('   So yes: with no resistance at all the ladder gives the same push at any speed, down to rest, with no drag and no heat from resistance.')
    Bmag, By = field_on_ladder(T, T.hc / 2)
    Brung, _ = field_on_ladder(T, 0.0)
    B_rail = float(Bmag.max())
    n_rail = o['I'] / (HALF * t70(B_rail))
    n_rung = o['I_rung'] / (HALF * t70(B_rail))                 # a rung's ends lie at the rails, in the rails' field
    Le = o['Le']
    R_cell = 2.0 * R_JOINT / max(n_rung, 1.0)
    log('   But it cannot LIFT a sled that rests on the track: its cells have no current while the sled rests, and nothing puts one in.  And it does not hold a')
    log('   sled that was set on the middle line for long: a ladder of tape has two joints in every cell, where a rung meets the rails.  With soldered joints of')
    log('   %.0f nano-ohm for a tape [ASSUMED] and %.0f tapes in a rung, a cell has %.2g ohm against its %.2g H: its current dies in %.0f s (%.0f min with joints' % (R_JOINT * 1e9, n_rung, R_cell, Le, Le / R_cell, 10 * Le / R_cell / 60))
    log('   ten times better), and the sled sinks through the ladder\'s travel in a few of those times.  That is not the time of loading, unless the joints')
    v3 = 3.0 * R_cell / Le * T.tau / math.pi
    log('   themselves are superconducting.  Moving, it has nearly all of its push from %.2f m/s.  So with no wheels, something else lifts the sled and holds' % v3)
    log('   it while it stands: coils that are fed, at the loading places (Part P).')
    log()
    log('2. THE TAPE (the casing\'s tape at 70 K, at half of its limit at the peak field where it lies; %.1f g for a meter).' % (TAPE_G * 1e3))
    log('   The magnets\' field at a rail is %.1f T at the most (%.1f T of it across the wall); the rungs\' ends lie in the same field.' % (B_rail, float(By.max())))
    kg_rails = 4 * n_rail * TAPE_G
    kg_rungs = 2 * n_rung * TAPE_G * T.hc / T.pitch
    log('   A rail: %.0f tapes at %.0f A each.  A rung: %.0f tapes.  Four rails %.0f kg and the rungs %.0f kg: %.0f kg of tape on each meter of ring, %.0f million km of' % (
        n_rail, o['I'] / n_rail, n_rung, kg_rails, kg_rungs, kg_rails + kg_rungs, (4 * n_rail + 2 * n_rung * T.hc / T.pitch) * L_RING / 1e9))
    log('   tape around the ring.  The hand figure: 930 to 2,700 tapes in a rail for 1 to 5 T (this model: %.0f at 1 T, %.0f at 5 T), 30 to 90 kg for four rails.' % (
        o['I'] / (HALF * t70(1.0)), o['I'] / (HALF * t70(5.0))))
    log()
    dc = r42.design(r42.SST_20, clear=r42.D_CLEAR + CRYO_FACE)
    wall_area = 2 * 2 * (T.hc + 0.3)
    kg_cryo = wall_area * KG_M2_CRYO
    log('3. THE CRYOSTAT.  A wall that is cold needs insulation and a shell on both faces, %.0f mm each [ASSUMED].  That comes out of the %.0f mm of room or the magnets' % (CRYO_FACE * 1e3, r42.D_CLEAR * 1e3))
    log('   stand %.0f mm farther off: magnets %.0f kg/m under the craft in place of %.0f, winding current %.2f MA-turns in place of %.2f.  On the ring: tape %.0f kg,' % (
        CRYO_FACE * 1e3, dc['m_mag'], d['m_mag'], dc['NI'] / 1e6, d['NI'] / 1e6, kg_rails + kg_rungs))
    m_ring = kg_rails + kg_rungs + d['fin_kgm'] + kg_cryo
    log('   walls %.0f kg, cryostat %.0f kg (%.1f m2 at %.0f kg/m2 [ASSUMED]): %.0f kg on each meter of ring, against %.0f kg for the aluminium ladder.' % (
        d['fin_kgm'], kg_cryo, wall_area, KG_M2_CRYO, m_ring, d['coil_kgm'] + d['fin_kgm']))
    log()
    log('4. THE LOSS IN THE TAPE (FORMULA Q7).  A superconductor loses heat when its current or the field on it alternates.  At the release the rails carry a')
    log('   current that alternates at %.1f kHz in a field that alternates with it; a place on the track sees %.0f cycles in a pass.' % (d['f1'] / 1e3, ZONE / (2 * T.tau)))
    ic = t70(B_rail)
    F = math.sqrt(2.0) * o['I'] / n_rail / ic
    q_tr = MU0 * ic ** 2 / math.pi * norris(F)
    cyc = ZONE / (2 * T.tau)
    e_tr = q_tr * n_rail * 4 * cyc
    q_mag = 0.012 * ic * float(By.max())
    e_mag = q_mag * n_rail * 4 * cyc
    e_mag_edge = 0.1 * e_mag
    tot, laps = r42.lap_sum(2.0, -1.0)
    log('   From its own current (Norris, a tape at %.2f of its limit at the peak): %.2g J for a meter of tape a cycle, %.1f kJ on each meter of ring in the last pass.' % (F, q_tr, e_tr / 1e3))
    log('   From the field across the tape (a bare tape, fully entered: width x critical current x field, a cycle): %.1f J for a meter of tape a cycle with the' % q_mag)
    log('   tapes flat to the wall, %.0f kJ on each meter of ring in a pass; a tenth of that, %.0f kJ, if the tapes stand edge on to the field and see a tenth of it' % (e_mag / 1e3, e_mag_edge / 1e3))
    log('   [ASSUMED].  The aluminium ladder leaves %.0f kJ on each meter in the last pass, as heat at room temperature.' % (d['drag'] * ZONE / 1e3))
    per_launch = (e_tr + e_mag_edge) * len(laps)
    E_al = jload('partD.json', r42.LOGS)['E_drag']
    cp_tape = 200.0                                   # J/kg/K near 80 K [ASSUMED: copper and Hastelloy are both near this]
    dT = 0.1 * q_mag * cyc / TAPE_G / cp_tape
    log('   One pass, edge on, warms the tape by about %.0f K if the heat stays in it (%.0f J/kg/K [ASSUMED]): from 70 K that is past where the tape carries its' % (dT, cp_tape))
    log('   current.  Flat to the wall it is ten times that.')
    log('   For a launch (%d passes under the craft; the field\'s part does not fall with the load): at least %.0f kJ on each meter of ring at 70 K, which the cold' % (len(laps), per_launch / 1e3))
    log('   plant lifts with %.0f times that in work: %.0f MJ on each meter, %.0f TJ around the ring for one launch.  The aluminium ladder\'s drag work is %.1f TJ' % (
        cold_work(70.0), per_launch * cold_work(70.0) / 1e6, per_launch * cold_work(70.0) * L_RING / 1e12, E_al / 1e12))
    log('   and the launch itself 4,612 TJ.')
    log('   So at speed the superconducting ladder is the worse ladder: it has no resistance, and it has more loss, in the cold.')
    log()
    log('5. MORE CURRENT THAN THE TAPE CARRIES.  The cell goes normal: its current then flows in the tape\'s copper and silver, a few micro-ohm for the cell, and')
    log('   it is a poor aluminium ladder for the rest of the pass, with the heat left in the cold.  The cells before and after it carry on.  The push under that')
    log('   part of the craft falls, and the 1.25 in hand is what covers it.  Whether a cell that went normal is cold again before the next pass, %.0f minutes' % ((D['t'][-1] - float(np.interp(D['x'][-1] - L_RING, D['x'], D['t']))) / 60))
    log('   later at the least, is not worked out.')
    log()
    v_h = 100.0
    a_s = float(D['a'][0])
    q0 = (M_SC / L_CRAFT + M_REST + d['m_mag']) * a0
    share = q0 / d['load']
    log('6. SUPERCONDUCTING LADDERS AT THE LOADING PLACES ONLY.  Round 42 lets the sled down onto the aluminium ladder at %.0f m/s, %.0f m from the start.  A' % (v_h, v_h ** 2 / (2 * a_s)))
    log('   superconducting ladder over that first %.0f m carries the weight (%.3f of the release load, so %.0f tapes in a rail) from about %.2f m/s, and loses' % (
        v_h ** 2 / (2 * a_s), share, share * n_rail * 1.25, v3))
    log('   about %.0f kJ on each meter in the pass, in the cold, and its tape warms as in item 4.  It does not lift a sled that rests (item 1).  The hand-over is nothing but a change of' % (e_mag_edge * share * 1.25 / 1e3))
    log('   metal in the same wall: by %.0f m/s the aluminium ladder gives %.2f of its full push for the same offset.' % (v_h, T.solve(v_h, 0.003)['lift'] / T.solve(U_REL, 0.003)['lift']))
    log('   With Paul\'s ruling of no wheels the first meters need coils that are fed (Part P), and with those there the superconducting ladder is not needed.')
    jsave(dict(B_rail=B_rail, B_rung=float(Brung.max()), n_rail=n_rail, n_rung=n_rung, kg_tape=kg_rails + kg_rungs, m_ring=m_ring, m_mag=dc['m_mag'], hold_s=Le / R_cell, v3=v3, e_tr=e_tr, e_mag=e_mag, per_launch=per_launch,
               al_ring=d['coil_kgm'] + d['fin_kgm'], al_ring_coils=d['coil_kgm'], NI=d['NI'], al_mag=d['m_mag'], dT_pass=dT, laps=len(laps), E_cold=per_launch * cold_work(70.0) * L_RING), 'partA.json')
    log.close()


# ----------------------------------------------------------------------------------------------------------------------
# PART B: coils in the track that are fed, in patterns that pull and push
# ----------------------------------------------------------------------------------------------------------------------
def part_b():
    log = Log('partB_fed_coils.txt')
    D = series()
    aR, a0 = a_at(U_REL), r40.a_rest()
    c = paul()
    P = c['P']
    q = c['q']
    k1 = math.pi / TAU_P
    log('Part B.  Coils in the track fed from the HVDC system, that pull or push by the direction of their current.  FORMULA Q1 to Q5.  The sizes are Part P\'s.')
    log()
    log('1. IS THE GAP STABLE.  Rows that are the same all along the track: for each wave of the field the stiffness toward and away from the casing and the')
    log('   stiffness across the track add up to nothing (the field between the rows obeys Laplace\'s equation, FORMULA Q2).  For a load of %.0f kN/m at the release:' % (q / 1e3))
    log('   %-52s | %14s %14s' % ('pattern (all rows of one pitch)', 'gap, MN/m', 'across, MN/m'))
    st = c['stiff']
    for name, kg, ks in (('four rows pull (above the orbital velocity)', -st, st), ('four rows push (at rest, the weight)', st * a0 / aR, -st * a0 / aR),
                         ('pull, push, push, pull: pull 2 x the load, push 1 x', -st, st), ('push, pull, pull, push: the same', -st, st)):
        log('   %-52s | %+14.1f %+14.1f' % (name, kg / 1e6, ks / 1e6))
    log('   (plus: pushes back.)  A push row and a pull row of the same pitch cancel each other\'s force and stiffness alike, so a pattern of both is the same as the')
    log('   net of them and costs more current.  No pattern is stable both ways.  The book session\'s statement holds.')
    log('   What a pattern CAN do is choose which way it is unstable, if the rows that push have a shorter pitch than the rows that pull: their force changes')
    log('   faster with the gap.  Pull rows of pitch %.1f m and push rows of pitch %.2f m: the gap holds itself once the push is more than the load.  With the push' % (TAU_P, TAU_P / 2))
    F2 = 1.3 * k1 * q / (2 * k1 - k1)
    F1 = q + F2
    log('   at %.1f x the load and the pull at %.1f x: gap %+.1f MN/m, across the track %+.1f MN/m.  The sled is then held toward and away from the casing with no' % (F2 / q, F1 / q, (2 * k1 * F2 - k1 * F1) / 1e6, -(2 * k1 * F2 - k1 * F1) / 1e6))
    log('   control, and slides off across the track, where null-flux ladders in the walls can hold it with no control either (Part W).  The price is')
    log('   about %.1f times the ampere-turns of plain pulling rows.  NOT SIZED further.' % (math.sqrt(F1 / q) + math.sqrt(F2 / q * math.exp(k1 * (CLEAR + WALLS)))))
    kap = float(np.sum(P.p_n / P.k)) / (2 * P.energy())
    log('   THE SLED\'S WINDINGS CLOSED ON THEMSELVES keep their flux.  As the gap closes on a pulling track their current falls, and the wrong-way stiffness is')
    log('   %.0f %% less (FORMULA Q4).  It does not change sign.  A winding that starts with NO flux and is closed (the ladder of round 42) is the case that holds.' % (100 * kap))
    log()
    log('2. WHAT HAS TO BE FAST.  A place on the track is under the craft for %.1f ms at the release.' % (1e3 * ZONE / U_REL))
    W1 = c['energy']
    f75 = U_REL / (2 * 2.0)
    log('   (a) If the sled\'s poles alternate ALONG the track every 2 m, a fed coil has to follow them at %.1f kHz.  The track\'s coils under the craft hold' % (f75 / 1e3))
    log('       %.0f MJ; swinging that at %.1f kHz is %.0f GVA of converters for the bearing alone, and the tape would carry an alternating current (Part A item 4).' % (
        W1 * ZONE / 1e6, f75 / 1e3, 2 * math.pi * f75 * W1 * ZONE / 1e9))
    log('       Not possible.')
    Wint = float(np.sum(P.p_n / P.k)) / RATE * W_FLOOR
    log('   (b) If the magnets under the craft all point one way along the track (poles side by side ACROSS it, Part P), the track\'s coils carry a steady')
    log('       current while the craft is over them.  The energy the two rows share is %.0f kJ on each meter, %.0f GW at 30 km/s as the' % (Wint / 1e3, Wint * U_REL / 1e9))
    log('       craft arrives and the same back as it leaves; the coils\' own energy is %.2f MJ on each meter.  A coil of N turns sees %.0f kV x N while the front' % (W1 / 1e6, 2.0 * TAU_P / math.pi * c['at_t'] * U_REL / 1e3))
    log('       of the craft crosses it.  Left charged, nothing has to be fast but the trimming.  (The hand figure, 160 kJ and 5 GW, took the load times 50 mm.')
    log('       Coil against coil the distance is the pitch over pi, %.2f m: the pull dies out over that length, not over the gap.)' % (TAU_P / math.pi))
    log()
    t_run = c['t_run']
    log('3. A CONTROL FROM THE TRACK\'S SIDE.  A coil is under the craft for 8 ms and the gap runs away in %.0f ms, so no coil can answer what it sees: the' % (t_run * 1e3))
    log('   control sets the coils the craft is ABOUT to reach.  It has to be told the sled\'s place along the track (to a few meters: which coils) and the gap')
    log('   along the craft, and to act within a quarter of the runaway time, %.0f ms: the coils up to %.0f m ahead of the craft\'s nose.  A coil of the floor' % (t_run * 1e3 / 4, t_run / 4 * U_REL))
    log('   has %.2f MJ on a meter; a trim of 1.6 %% (5 mm of gap error) is %.0f kJ on a meter, %.1f GW while it is held.' % (W1 / 1e6, 2 * 0.016 * W1 / 1e3, 2 * 0.016 * W1 * U_REL / 1e9))
    log('   Beside round 40\'s control on the sled: that one has 13 to 17 ms and acts on a copper winding at the pole tips; this one has %.0f ms, no copper on the' % (t_run * 1e3))
    log('   sled, and converters on the casing that are there anyway to charge the coils.  It can hold a pulling track\'s gap at 12.6 g.  NOT RUN in time.')
    log()
    g50 = 9.807 / 50.0
    m = abs(D['a_net']) < g50
    log('4. THE CHANGEOVER AT THE ORBITAL VELOCITY.  The load is within a fiftieth of a g of nothing for %.0f s (%.0f to %.0f m/s).  A fed row goes through no current' % (D['t'][m][-1] - D['t'][m][0], D['v'][m][0], D['v'][m][-1]))
    log('   there, and with no current it holds nothing either way.  Nothing has to be switched fast: the track\'s current under the sled falls with the weight,')
    log('   passes through nothing and comes up the other way with the pull, over minutes, and each coil is set before the sled reaches it.  Through that minute')
    log('   the sled is held toward and away from the casing by a small standing pull against a small standing push from rows of two pitches (item 1), or by')
    log('   the control; and across the track by the walls.')
    log()
    i_lap = int(np.searchsorted(D['x'], L_RING)); i_zero = int(np.argmin(abs(D['a_net'])))
    t_turn = float(D['t'][i_lap] - D['t'][i_zero])
    log('5. THE MASS, THE COLD AND THE CONVERTERS: Part P items 2, 5, 6 and 7.  The track of the carried case is %.0f kg on each meter of ring with the casing\'s' % c['m_track'])
    log('   tape at 70 K, beside round 42\'s 21 kg (D) and 1,919 kg (A).  Converters: charging the ring\'s coils in the %.0f minutes of the first lap is %.0f GW as a' % (t_turn / 60, W1 * L_RING / t_turn / 1e9))
    log('   mean; a trim of 1 %% under the craft is %.1f GW held.' % (2 * 0.01 * W1 * U_REL / 1e9))
    log()
    import lsm_config as lsm
    Fe, F0 = float(D['F'][-1]), float(D['F'][0])
    dl = lsm.DELTA_TARGET
    log('6. THE MOTOR\'S OWN STATOR (FORMULA Q5).  A synchronous motor with no iron pushes along the track with F sin(delta) and toward or away from its stator')
    log('   with F cos(delta), where delta is the angle between its wave and the sled\'s magnets.  The book runs at %.0f degrees.  With all of the current used to' % math.degrees(dl))
    log('   hold and none to drive (delta = 0) the stator has %.1f kN on each meter of sled at the release and %.1f kN/m at the start.  The bare sled needs' % (Fe / math.sin(dl) / L_SLED / 1e3, F0 / math.sin(dl) / L_SLED / 1e3))
    log('   %.1f kN/m at the release and %.1f kN/m at rest; the craft\'s 240 m need %.0f and %.0f kN/m.  So the stator could carry the bare sled\'s weight at the' % (M_REST * aR / 1e3, M_REST * a0 / 1e3, q / 1e3, q * a0 / aR / 1e3))
    log('   start, with nothing left to drive, and %.0f %% of the bare sled\'s pull at the release.  It holds no useful part of the load.' % (100 * Fe / math.sin(dl) / L_SLED / (M_REST * aR)))
    jsave(dict(kap=kap, F1=F1 / q, F2=F2 / q, Wint=Wint, W1=W1, t_change=float(D['t'][m][-1] - D['t'][m][0]), stator_end=Fe / math.sin(dl) / L_SLED, stator_start=F0 / math.sin(dl) / L_SLED), 'partB.json')
    log.close()


# ----------------------------------------------------------------------------------------------------------------------
# PART W: the walls.  Centering the sled across the track
# ----------------------------------------------------------------------------------------------------------------------
PLATES = (('aluminium', 2.82e-8, 2700.0, 900.0, 600.0), ('molybdenum', 5.3e-8, 10220.0, 250.0, 1800.0), ('titanium aluminide', 7.5e-7, 3900.0, 570.0, 1000.0))   # ohm m, kg/m3, J/kg/K, K it may reach [ASSUMED, handbook orders]
TAU_LIM = 0.5            # m, the pole pitch of a centering LIM's wave [ASSUMED]
H_PLATE = 0.5            # m, a centering plate's height [ASSUMED]


def plate_heat(rho, t, k):
    """A plate of thickness t in a wave that slips past it: the slip at which it has half of a perfect mirror's push, and
    the heat it takes for each newton of push there (m/s; the same as watts for a newton).  Round 42's sheet (Z2)."""
    lo, hi = 1e-4, 1e4
    for _ in range(80):
        mid = math.sqrt(lo * hi)
        if -r42.reflect(k, mid, rho, t).real > 0.5:
            hi = mid
        else:
            lo = mid
    r_ = r42.reflect(k, hi, rho, t)
    return hi, hi * r_.imag / (-r_.real)


def part_w():
    import lsm_config as lsm
    log = Log('partW_centering.txt')
    D = series()
    aR, a0 = a_at(U_REL), r40.a_rest()
    c = paul()
    w_craft = c['stiff'] * a0 / aR                 # N/m for each meter under the craft while the track pushes with the weight
    w_bare = w_craft * M_REST / (c['load_kgm'] + c['m_sled'])
    i0 = int(np.argmin(abs(D['a_net'])))
    t_sub = float(D['t'][i0])
    log('Part W.  Centering the sled across the track in Paul\'s arrangement.  FORMULA Q2 and Q5, and round 42\'s Z2 and Z3.')
    log()
    log('HOW MUCH IS NEEDED.  While the track pulls (above the orbital velocity) the sled centers itself, with %.1f MN/m for each meter under the craft at the release.' % (c['stiff'] / 1e6))
    log('While it pushes (the first %.1f minutes) the sled slides off with as much stiffness as the gap is held with: %.2f MN/m for each meter under the craft and' % (t_sub / 60, w_craft / 1e6))
    log('%.1f kN/m along the rest at the start, falling to nothing at the orbital velocity.  For a sled %.0f mm off the middle at the start that is %.1f kN on each' % (w_bare / 1e3, 10.0, w_craft * 0.01 / 1e3))
    log('meter under the craft (%.1f MN on its %.0f m) and %.0f N on each meter of the rest (%.1f MN).  Left alone it runs off in %.2f s.' % (
        w_craft * 0.01 * ZONE / 1e6, ZONE, w_bare * 0.01, w_bare * 0.01 * (L_SLED - ZONE) / 1e6, math.sqrt((c['load_kgm'] + c['m_sled']) / w_craft)))
    log()
    F0 = float(D['F'][0]); dl = lsm.DELTA_TARGET
    fmax = F0 / math.sin(dl) / L_SLED
    kM = math.pi / lsm.TAU_P
    own = kM * F0 / math.tan(dl) / L_SLED
    log('1. THE MOTORS IN THE WALLS (FORMULA Q5).  A synchronous motor with no iron pushes along the track with F sin(delta) and pulls toward its own wall with')
    log('   F cos(delta), where F is what its current and the sled\'s field can give and delta the angle between its wave and the sled\'s magnets.  Past 90')
    log('   degrees the pull is a push.  Each wall\'s force grows as the sled comes closer, as exp(-pi x gap / %.0f m).' % lsm.TAU_P)
    log('   LEFT ALONE at the book\'s %.0f degrees both walls pull, and the sled is drawn off the middle with %.1f kN/m for each meter of sled at the start (thrust' % (math.degrees(dl), own / 1e3))
    log('   %.1f MN): that comes on top of the floor\'s %.1f kN/m along the bare sled.  Run at %.0f degrees the same thrust comes with a push from both walls, and' % (F0 / 1e6, w_bare / 1e3, 180 - math.degrees(dl)))
    log('   that centers the sled with the same %.1f kN/m: %.2f of what the bare sled needs at the start and %.3f of what the craft\'s length needs.  [FORMULA; how' % (own / 1e3, own / w_bare, own / w_craft))
    log('   the motor is controlled at such an angle is NOT WORKED OUT.]')
    log('   BY CONTROL: one wall\'s angle is moved up and the other\'s down by the same amount.  Then the thrust kept is cos(change) and the net pull to one wall is')
    log('   sin(change) x the thrust.  The hand reasoning is right.')
    log('   %14s | %14s %40s' % ('angles, deg', 'thrust kept', 'net pull to one wall'))
    for da in (5.0, 10.0, 20.0, 25.8, 30.0):
        d1, d2 = dl + math.radians(da), dl - math.radians(da)
        keep = (math.sin(d1) + math.sin(d2)) / (2 * math.sin(dl))
        net = (math.cos(d2) - math.cos(d1)) / (2 * math.sin(dl))
        log('   %6.1f and %4.1f | %13.1f %% %13.2f x thrust, %6.2f kN on each meter of sled' % (math.degrees(d1), math.degrees(d2), 100 * keep, net, net * F0 / L_SLED / 1e3))
    side10 = w_craft * 0.01 * ZONE + w_bare * 0.01 * (L_SLED - ZONE) + own * 0.01 * L_SLED
    net10 = math.sin(math.acos(0.9)) * F0
    t_off = math.sqrt((c['load_kgm'] + c['m_sled']) / w_craft)
    log('   With a tenth of the thrust given up the motors pull the whole sled to one side with %.1f MN.  A sled 10 mm off the middle at the start needs %.1f MN.' % (net10 / 1e6, side10 / 1e6))
    log('   So the motors have %.0f times what 10 mm asks, if the sled\'s frame carries the craft\'s side load to the %.0f m of sled whose motors answer it.  The' % (net10 / side10, w_craft * 0.01 * ZONE / (net10 / L_SLED)))
    log('   motors can center the sled at rest and at low speed, by control, and they have to act well inside the %.2f s above.  They are not a spring.' % t_off)
    log()
    kL = math.pi / TAU_LIM
    need = 1.3 * w_craft
    push = need / (4 * kL)
    log('2. INDUCTION MOTORS IN THE WALLS, FOR CENTERING ALONE (round 42\'s sheet, FORMULA Z2, worked for these plates).  A plate on each side of the sled faces a')
    log('   LIM in each wall.  A plate is pushed away from a wave that slips past it, so the two walls push the sled to the middle, and each push grows as')
    log('   exp(-2 k gap) as its plate comes closer.  Two walls give a stiffness of 4 k x (the standing push of one side).  Wave pole pitch %.1f m [ASSUMED]; a' % TAU_LIM)
    log('   longer pitch needs more push for the same stiffness.  What it costs is heat in the plates: a plate pushed by a slipping wave takes (push) x (a speed')
    log('   that depends on the plate alone); for a thin plate that speed is 2 rho / (mu0 t).')
    log('   To hold the craft\'s length while the track pushes: a stiffness of %.2f MN/m for each meter (1.3 x what slides it off), so a standing push of %.1f kN on' % (need / 1e6, push / 1e3))
    log('   each meter of each side at the start, falling with the weight to nothing in %.0f minutes.  Plates %.1f m high, one on each side.' % (t_sub / 60, H_PLATE))
    log('   %-20s %8s | %10s %12s %10s %12s %14s %16s' % ('plate', 'thick', 'slip, m/s', 'heat W/N', 'kg/m', 'heat, kW/m', 'craft, MW', 'plate warms, K'))
    wres = {}
    for name, rho, dens, cp, tmax in PLATES:
        for t in (0.02, 0.06):
            slip, wn = plate_heat(rho, t, kL)
            heat = 2 * push * wn
            kgm = 2 * H_PLATE * t * dens
            dT = heat * t_sub * 0.5 / (kgm * cp)                           # the weight falls to nothing over the time, about evenly
            wres['%s %.0f mm' % (name, t * 1e3)] = dict(slip=slip, wn=wn, heat=heat, kgm=kgm, dT=dT, tmax=tmax)
            log('   %-20s %5.0f mm | %10.2f %12.2f %10.0f %12.1f %14.1f %16.0f%s' % (name, t * 1e3, slip, wn, kgm, heat / 1e3, heat * ZONE / 1e6, dT, '' if dT < tmax else '   (too hot)'))
    log('   (slip: where the plate has half of a perfect mirror\'s push; heat for each newton of push; the two plates on each meter of the craft\'s length; the heat')
    log('   at the start on a meter and for the craft\'s %.0f m; how far the plates warm if all of it stays in them.)' % ZONE)
    best = min(wres, key=lambda n_: wres[n_]['dT'])
    log('   Aluminium is the best of the three because the heat goes with the resistivity, and a thick plate is better than a thin one twice over (less heat,')
    log('   more metal to take it).  The best row: %s, %.0f kg on a meter, warmer by %.0f K.  Along the rest of the sled the same LIMs need %.0f times less.' % (best, wres[best]['kgm'], wres[best]['dT'], w_craft / w_bare))
    log('   The wave has to travel with the sled and slip past it by a meter a second or so, so the LIMs\' supply runs at the sled\'s speed over twice the pole')
    log('   pitch: %.0f Hz at 100 m/s and %.1f kHz at the orbital velocity for %.1f m.  A longer pitch brings that down and the push and the heat up in proportion.' % (100.0 / (2 * TAU_LIM), V_ZERO / (2 * TAU_LIM) / 1e3, TAU_LIM))
    log('   A LIM that is a spring pushes on both sides whether the sled is in the middle or not, so this heat is there all the time, and its windings in the')
    log('   walls need their own supply.  A LIM worked by control (pushing only on the side the sled has moved to) makes heat only for the force it gives:')
    log('   %.1f kW on a meter for a sled 10 mm off, in aluminium 20 mm thick.  That is the motors\' job done again with a worse motor.' % (w_craft * 0.01 * wres['aluminium 20 mm']['wn'] / 1e3))
    log()
    d, T = ladder()
    st0 = 2 * (T.solve(U_REL, 0.003)['lift']) / 0.003
    ni = d['NI'] * math.sqrt(need / st0)
    log('3. NULL-FLUX LADDERS IN THE WALLS (round 42 Part D, turned to hold across the track).  A ladder in each wall of the U, and split magnets on the sled\'s')
    log('   sides: no current while the sled is in the middle, and a spring when it is not.  Round 42\'s two walls give %.0f MN/m for each meter with windings of' % (st0 / 1e6))
    log('   %.2f MA-turns; the stiffness goes as the square of the magnets\' current, so %.2f MN/m takes windings of %.0f kA-turns: about %.0f kg of magnets on' % (d['NI'] / 1e6, need / 1e6, ni / 1e3, d['m_mag'] * ni / d['NI']))
    log('   each meter under the craft [scaled from round 42\'s, not sized again], and ladders like round 42\'s, %.0f kg of aluminium on each meter of ring; the' % d['coil_kgm'])
    log('   U\'s own walls carry them.')
    row = '   Their spring comes up with speed: ' + ', '.join('%.2f of the full stiffness at %.0f m/s' % (T.solve(v, 0.003)['lift'] / T.solve(U_REL, 0.003)['lift'], v) for v in (3.0, 10.0, 30.0, 100.0))
    log(row + '.')
    v30 = 30.0
    a_s = float(D['a'][0])
    log('   The sled reaches 30 m/s %.0f s and %.0f m after it starts, and 100 m/s after %.0f s and %.0f m.' % (30.0 / a_s, 900.0 / (2 * a_s), 100.0 / a_s, 1e4 / (2 * a_s)))
    log('   So: at rest and for the first %.0f s the motors center the sled by control; from about 100 m/s the ladders in the walls do it with no control and' % (100.0 / a_s))
    log('   no heat while it is centered; above the orbital velocity the floor centers it.')
    jsave(dict(w_craft=w_craft, w_bare=w_bare, fmax=fmax, own=own, t_off=t_off, plates=wres, ni_wall=ni, st0=st0, need=need, push=push, net10=net10, side10=side10, t_sub=t_sub), 'partW.json')
    log.close()


# ----------------------------------------------------------------------------------------------------------------------
# PART C: solenoids or hydraulics on the sled.  The sled on the ladders' spring, run in time
# ----------------------------------------------------------------------------------------------------------------------
_CURVE = {}


def push_curve(d, v):
    """Round 42's push-back curve of the carried ladders at the speed v: offsets (m) and push (N on a meter), up to its
    peak, every 2.5 mm."""
    key = round(v)
    if key not in _CURVE:
        T = d['T']
        zs = np.arange(0.0, 1.15 * d['z_peak'], 0.0025)
        Lc = np.array([0.0] + [T.solve(v, z)['lift'] * d['n_fin'] for z in zs[1:]])
        kmax = int(np.argmax(Lc))
        _CURVE[key] = (zs[:kmax + 1], Lc[:kmax + 1])
    return _CURVE[key]


def lin_resp(f, k1, M, m, k2, c2, c_sky=0.0):
    """The same two masses with the ladders' spring taken as straight (k1), for a wall wave of 1 at the frequency f:
    the craft's movement, the magnets' offset from the wall's middle line, and the damper's stroke (complex shares of the
    wave).  FORMULA Q9; the check of the run in time."""
    w = 2 * math.pi * np.asarray(f, dtype=float)
    kc = k2 + 1j * w * c2
    a11 = -w * w * M + kc + 1j * w * c_sky; a12 = -kc
    a21 = -kc - 1j * w * c_sky;             a22 = -w * w * m + kc + k1
    det = a11 * a22 - a12 * a21
    ZM = (-a12 * k1) / det
    Zm = (a11 * k1) / det
    return ZM, Zm - 1.0, ZM - Zm


def best_damper(k1, M, m, k2):
    """The damper beside the spring k2 that leaves the magnets' swing smallest at its worst wave below 30 Hz."""
    f = np.linspace(0.5, 30.0, 1200)
    best = None
    for c in np.geomspace(1e4, 1e8, 161):
        pk = float(np.abs(lin_resp(f, k1, M, m, k2, c)[1]).max())
        if best is None or pk < best[1]:
            best = (float(c), pk)
    return best


def spring_run(d, v, a, M, m, k2=None, c2=0.0, amp=3e-3, lam=1e3, t_end=12.0, dt=2e-4, c_sky=0.0, rigid=False):
    """The craft and frame (M, kg on a meter) on the magnets' carrier (m) through a spring k2 and a damper c2; the carrier on
    the ladders' spring (round 42's push-back curve at the speed v), over a wall whose middle line waves with the
    amplitude amp and the wavelength lam.  c_sky: a driven actuator between carrier and frame that pushes on the frame
    against the frame's own speed.  rigid: the magnets bolted to the frame (one mass, no damper).
    Returns, after the start has died out: the swing of the craft's load as a share of a, the swing of the magnets'
    offset (m) and its largest value, the damper's stroke (m), and the mean power in the damper and of the actuator (W
    for each meter)."""
    zs, Lc = push_curve(d, v)
    z_top = float(zs[-1])
    slope = np.diff(Lc) / np.diff(zs)
    h = zs[1] - zs[0]

    def FL(z):
        az = abs(z)
        if az >= z_top:
            return math.copysign(float(Lc[-1]), z)
        i = int(az / h)
        return math.copysign(float(Lc[i] + slope[i] * (az - zs[i])), z)
    z0 = float(np.interp((M + m) * a, Lc, zs))
    om = 2 * math.pi * v / lam
    n = int(t_end / dt)
    rec = []
    if rigid:
        z, vz = z0, 0.0
        for i in range(n):
            t = i * dt
            w = amp * math.sin(om * t) * min(1.0, t / 1.0)
            az = a - FL(z - w) / (M + m)
            vz += az * dt; z += vz * dt
            if t > 0.5 * t_end:
                rec.append((a - az, z - w, 0.0, 0.0, 0.0))
            if abs(z - w) > 1.5 * z_top:
                return dict(lost=True)
    else:
        x2 = M * a / k2                                # the spring's set under the load
        zm, zM, vm, vM = z0, z0 + x2, 0.0, 0.0
        for i in range(n):
            t = i * dt
            w = amp * math.sin(om * t) * min(1.0, t / 1.0)
            f2 = k2 * (zM - zm) + c2 * (vM - vm)
            fa = -c_sky * vM
            aM = a - f2 / M + fa / M
            am = a + (f2 - fa - FL(zm - w)) / m
            vM += aM * dt; vm += am * dt
            zM += vM * dt; zm += vm * dt
            if t > 0.5 * t_end:
                rec.append((a - aM, zm - w, zM - zm, c2 * (vM - vm) ** 2, abs(fa * (vM - vm))))
            if abs(zm - w) > 1.5 * z_top:
                return dict(lost=True)
    r_ = np.array(rec)
    return dict(lost=False, acc=float(r_[:, 0].max() - r_[:, 0].min()) / 2 / a, off=float(r_[:, 1].max() - r_[:, 1].min()) / 2, off_max=float(np.abs(r_[:, 1]).max()), stroke=float(r_[:, 2].max() - r_[:, 2].min()) / 2,
                p_damp=float(r_[:, 3].mean()), p_act=float(r_[:, 4].mean()), z0=z0, z_top=z_top)


def part_c():
    log = Log('partC_dampers.txt')
    d, T = ladder()
    aR = a_at(U_REL)
    M = M_SC / L_CRAFT + M_REST
    m = d['m_mag']
    AMP = 3e-3
    log('Part C.  Solenoids or hydraulics on the sled.  SIM: the craft and frame (%.0f kg on a meter) on the magnets\' carrier (%.0f kg) on the ladders\' spring of' % (M, m))
    log('round 42 Part D (its own push-back curve, worked out every 2.5 mm), over a wall whose middle line waves by %.0f mm at every wave length [ASSUMED: round' % (AMP * 1e3))
    log('42 gave no figure for the wall].  While the swings are small they go with the wave\'s size and the powers with its square.  The ladders\' own damping')
    log('is left out: round 42 did not work it out, and the literature it cites gives it as small, and negative at speed.')
    if os.path.exists(REL_PKL):
        pb = pickle.load(open(REL_PKL, 'rb'))['peak_before']['at the spacecraft']
        log('The casing\'s own movement under the craft is a shape that travels with the sled, so the craft does not feel it as a wave; what is left of it in')
        log('round 35\'s fine model for this craft is a gap error of %.2f mm at the craft before the release (SIM, part REL), a hundredth of the wave taken here.' % (pb * 1e3))
    log()
    log('WHY A SPRING AS WELL.  A damper acts on a speed between two parts.  If the magnets are bolted to the frame nothing moves between them and a damper does')
    log('nothing.  So the load goes from the frame to the magnets through a spring, and the damper lies beside it.  And the spring has to be SOFT beside the')
    log('ladders\' own: the craft bounces on the two springs one after the other, and only the share of that bounce that the soft spring takes goes through the')
    log('damper.  A driven actuator beside the spring is under the same rule: what it pushes on the frame it pushes back on the magnets, and a stiff spring')
    log('beside it carries most of that straight back to the frame.')
    log()
    out = {}
    for label, v, a in (('AT THE RELEASE, 30 km/s and 12.6 g', U_REL, aR), ('AT THE CREWED LIMIT, 15.8 km/s and 3 g', 15800.0, a_at(15800.0))):
        zs, Lc = push_curve(d, v)
        z0 = float(np.interp((M + m) * a, Lc, zs))
        i = min(int(z0 / (zs[1] - zs[0])), len(zs) - 2)
        k1 = float((Lc[i + 1] - Lc[i]) / (zs[i + 1] - zs[i]))
        f_b = math.sqrt(k1 / (M + m)) / (2 * math.pi)
        log('%s.  The magnets ride %.0f mm off the middle line with %.0f mm in hand before the push falls; the ladders\' spring there is %.0f MN/m for each' % (label, z0 * 1e3, (zs[-1] - z0) * 1e3, k1 / 1e6))
        log('meter and the bolted sled bounces at %.1f Hz.' % f_b)
        k_rel = d['stiff']
        cases = [('bolted, no damper', dict(rigid=True), None)]
        for name, ratio in (('spring 4 x the ladders\', best damper', 4.0), ('spring = the ladders\', best damper', 1.0), ('spring 1/4 of the ladders\', best damper', 0.25)):
            k2 = ratio * k_rel
            c, pk = best_damper(k1, M, m, k2)
            cases.append((name, dict(k2=k2, c2=c), (k2, c, 0.0)))
        k2 = k_rel
        c_b = best_damper(k1, M, m, k2)[0]
        c_sky = 2 * 0.5 * math.sqrt(k1 * k2 / (k1 + k2) * M) * (k1 + k2) / k1          # half of critical after what the spring carries back
        cases.append(('spring = the ladders\', driven actuator', dict(k2=k2, c2=0.1 * c_b, c_sky=c_sky), (k2, 0.1 * c_b, c_sky)))
        fs = np.linspace(0.5, 30.0, 1200)
        log('   %-40s | %9s %10s | %12s | %s' % ('', 'set, mm', 'c, kN s/m', 'worst wave', ' '.join('%22s' % ('%.1f km (%.1f Hz)' % (lam / 1e3, v / lam)) for lam in (300.0, 1000.0, 10000.0, 30000.0))))
        for name, kw, lin in cases:
            if lin is None:
                f_w = f_b
            else:
                f_w = float(fs[int(np.argmax(np.abs(lin_resp(fs, k1, M, m, *lin)[1])))])
            cells = []
            for lam in (v / f_w, 300.0, 1000.0, 10000.0, 30000.0):
                r_ = spring_run(d, v, a, M, m, amp=AMP, lam=lam, **kw)
                out['%s|%s|%.0f' % (label[:14], name, lam)] = r_
                cells.append('lost' if r_['lost'] else '%4.1f%% %4.1fmm %6.2fMW' % (100 * r_['acc'], r_['off'] * 1e3, (r_['p_damp'] + r_['p_act']) * ZONE / 1e6))
            log('   %-40s | %9s %10s | %5.1f Hz: %22s | %s' % (name, '' if lin is None else '%.0f' % (1e3 * M * a / lin[0]), '' if lin is None else '%.0f' % ((lin[1] + lin[2]) / 1e3), f_w, cells[0], ' '.join('%22s' % c_ for c_ in cells[1:])))
            if lin is not None and name.startswith('spring = the ladders\', best'):
                r_s = spring_run(d, v, a, M, m, amp=1e-4, lam=v / f_w, **kw)
                lr = lin_resp(f_w, k1, M, m, *lin)
                out[label[:14] + '|check'] = dict(sim=r_s['off'] / 1e-4, formula=float(abs(lr[1])))
                chk = '   (check, a wave of 0.1 mm at %.1f Hz: the magnets\' swing is %.2f x the wave in the run and %.2f x by FORMULA Q9 with a straight spring.)' % (f_w, r_s['off'] / 1e-4, abs(lr[1]))
        log(chk)
        log('   (set: how far the spring gives under this load; c: the damper, or the actuator\'s gain, for each meter; then for each wave: the craft\'s load swings')
        log('   by this share, the magnets swing by this much about where they ride, and this power goes into the dampers or actuators under the whole craft.')
        log('   "lost": the magnets pass the peak of the push.)')
        log()
        if v == U_REL:
            c_ref, k_ref, sky_ref = cases[2][2][1], cases[2][2][0], c_sky
    log('WHAT EACH KIND IS (FORMULA Q9), for the spring as stiff as the ladders\' and its best damper, %.0f kN s/m on each meter under the craft:' % (c_ref / 1e3))
    sig_cu = 5.8e7
    area = c_ref / (sig_cu * 1.0 ** 2 * 0.01)
    log('   Hydraulic dampers: a piston that pushes oil through a hole.  The heat goes into the oil.  They need seals that hold in vacuum and steel that is not')
    v_d = 2 * math.pi * 5.7 * 6e-3
    log('   drawn to the magnets, and they carry no steady load.  At the worst wave above the damper\'s force is about %.0f kN on a meter (%.2f m/s).  Dampers of' % (c_ref * v_d / 1e3, v_d))
    log('   that force for buildings and bridges weigh of the order of 50 to 100 kg [from memory of makers\' lists, UNVERIFIED]: 50 to 100 kg on a meter.')
    log('   A passive eddy-current damper: a copper plate on the frame that moves through the field of a magnet on the carrier.  Its damping is sigma x B^2 x')
    log('   thickness x area: in 1 T, a plate 10 mm thick needs %.2f m2 on each meter, %.0f kg of copper.  No seals, no oil, no power; the heat is in the plate.' % (area, area * 0.01 * 8960))
    log('   It works in vacuum and in the cold (better there: copper conducts more).  The field near the bearing\'s own magnets is several tesla; whether that')
    log('   field can be used as it is, is NOT WORKED OUT.')
    f_act = sky_ref * 0.1
    cu = f_act / (1.0 * 5e6) * 8960
    log('   Solenoid or voice-coil actuators that are driven: a coil in a field, pushed by a current.  For the gain above (%.0f kN s/m: %.0f kN on a meter at' % (sky_ref / 1e3, f_act / 1e3))
    log('   0.1 m/s) in 1 T at 5 A/mm2: %.0f kg of copper on a meter and %.1f kW of heat on a meter while it pushes that hard.  It needs sensors, amplifiers and' % (cu, (5e6) ** 2 * 1.72e-8 * f_act / (1.0 * 5e6) / 1e3))
    log('   power, which the ladders were chosen to do without.')
    log()
    log('SLOW AND FAST, FOR THE LADDERS.  Slow: where the magnets ride moves from a few millimeters inside the middle line at the start to %.0f mm outside at the' % (d['z_eq'] * 1e3))
    log('release, over the hours of the launch.  Nothing has to follow it: it is the spring\'s own travel.  Fast: nothing runs away, so nothing has to be fast.')
    Lw = MU0 * 2 * (T.lm + T.hm / 2) / math.pi * math.log(2 * (T.hm / 2) / d['wm'] + 1.0)
    Ew = 0.5 * Lw * d['NI'] ** 2
    n_w = 2 * d['n_fin'] * 2 / T.tau
    log('The ride height could be set by the magnets\' current in place of moving anything (the push goes as its square): to ride at half the offset takes 1.4')
    log('times the current, which the tape does not have in hand.  The windings under the craft hold about %.1f MJ each, %.0f MJ on a meter, %.1f GJ in all [a' % (Ew / 1e6, Ew * n_w / 1e6, Ew * n_w * ZONE / 1e9))
    log('rough figure: each winding as one loop by itself]; changing the current by a tenth in ten minutes is %.1f MW.  It can be done and is not needed.' % (0.21 * Ew * n_w * ZONE / 600 / 1e6))
    log()
    A = jload('partA.json', r42.LOGS)
    kL = A['kL']
    ca = A['cases']['W35_15_70']
    F0 = ca['q_rel']
    df = kL * F0 / r42.GAP * 1e-3
    cu2 = df / (1.0 * 5e6) * 8960
    log('FOR ROUND 42\'S A (attraction).  The jacks would carry the load and a solenoid beside them the fast part.  The fast part is the wrong-way force of the')
    log('magnets: %.0f kN on each meter for each millimeter of gap error (load %.0f kN/m, gap %.0f mm), to be made within 3 ms.  A voice coil that gives that in 1 T' % (df / 1e3, F0 / 1e3, r42.GAP * 1e3))
    log('at 5 A/mm2 is %.0f kg of copper on a meter and %.1f kW of heat on a meter for each millimeter it holds.  And it would have to MOVE the magnets by that' % (cu2, (5e6) ** 2 * 1.72e-8 * df / 5e6 / 1e3))
    log('millimeter within the 3 ms, against their own mass.  Round 40\'s windings on the pole tips change the field where the force is made, with nothing moved.')
    log('A solenoid beside jacks is the same copper doing the same job one step removed, and the jacks\' power is still there for the slow part.  It is not the')
    log('better way.')
    jsave(dict(runs=out, c_ref=c_ref, k_ref=k_ref, sky_ref=sky_ref, area=area, cu=cu, df=df, cu2=cu2), 'partC.json')
    log.close()


# ----------------------------------------------------------------------------------------------------------------------
# PART D: left over from round 42
# ----------------------------------------------------------------------------------------------------------------------
def part_d():
    import lsm_config as lsm
    log = Log('partD_left_over.txt')
    D = series()
    aR = a_at(U_REL)
    d, T = ladder()
    db = r42.design(r42.SST_20, load_kgm=M_REST)
    Bb = float(field_on_ladder(db['T'], db['T'].hc / 2)[0].max())
    Bc = float(field_on_ladder(T, T.hc / 2)[0].max())
    B_end = lsm.B_SLED_NOMINAL * (lsm.V_CORNER / U_REL) ** lsm.ALPHA_SLED
    log('Part D.  Two things left over from round 42.  FORMULA and estimates; nothing here is a run.')
    log()
    log('1. CAN THE SLED\'S MOTOR MAGNETS ALSO BE ITS BEARING MAGNETS ALONG THE %.0f M OF BARE SLED, AS ON THE SCMAGLEV?' % (L_SLED - ZONE))
    log('   The motor\'s magnets as lsm_config.py has them: %.2f T at the stator, a pole every %.0f m, coils %.0f m high, and the field is turned DOWN above %.0f m/s' % (lsm.B_SLED_NOMINAL, lsm.TAU_P, lsm.W_COIL, lsm.V_CORNER))
    log('   to keep the stator inside its voltage: %.3f T at the release.  Round 42\'s bearing magnets for the bare sled put %.2f T on the ladder\'s rails (%.1f T' % (B_end, Bb, Bc))
    push = (B_end / Bb) ** 2 * (lsm.W_COIL / r42.D_HM) * M_REST * aR
    log('   under the craft).  The push goes as the square of the field and with the magnets\' height [a scaling, not a run]: the motor\'s magnets at the release' )
    log('   would give about %.2f kN on a meter, against the %.1f kN the bare sled needs there.  The SCMaglev\'s magnets are of the 5 T class, and they are its' % (push / 1e3, M_REST * aR / 1e3))
    f_m = U_REL / (2 * lsm.TAU_P)
    o = T.solve(U_REL, d['z_eq'])
    tauc = o['Le'] / T.R_at(2 * math.pi * d['f1'], math.pi * T.pitch / T.tau)
    v9 = 3.0 / (2 * math.pi * tauc) * 2 * lsm.TAU_P
    log('   bearing magnets first and its motor\'s second.  The pole pitch is no trouble: with a pole every %.0f m the ladder sees %.1f kHz at the release, and its' % (lsm.TAU_P, f_m / 1e3))
    log('   cells\' own time is %.1f ms, so it has nine tenths of its push from about %.0f m/s.  So no: not with the motor as the book has it.  It would take motor' % (tauc * 1e3, v9))
    log('   magnets of about %.1f T at the ladder, %.0f times the field the motor is designed around, held at that all the way to the release.  That is another' % (Bb, Bb / lsm.B_SLED_NOMINAL))
    log('   motor.  NOT DONE.')
    log()
    n_p = lsm.TAU_P / T.tau
    NIst = lsm.N_STATOR * lsm.I_TARGET
    log('   WHAT 9 T MAGNETS BESIDE THE MOTOR DO TO IT [ESTIMATES].  The craft\'s bearing magnets alternate every %.0f m along the track and put %.1f T on the' % (T.tau, Bc))
    log('   ladder.  Away from them the field falls about as exp(-pi x distance / %.0f m).  A stator coil is %.0f m long, so %.0f of their poles lie along it: an' % (T.tau, lsm.TAU_P, n_p))
    log('   odd number, so one pole\'s flux is left over in the coil and alternates at %.1f kHz while the craft passes.' % (d['f1'] / 1e3))
    log('   %12s | %10s %22s %26s' % ('distance, m', 'field, T', 'volts in a stator coil', 'force on the coil, kN/m'))
    est = {}
    for x in (1.0, 2.0, 3.0, 5.0, 8.0):
        B = Bc * math.exp(-math.pi * x / T.tau)
        emf = lsm.N_STATOR * B * (2 / math.pi * T.tau) * r42.D_HM * 2 * math.pi * d['f1']
        est[x] = dict(B=B, emf=emf, f=NIst * B)
        log('   %12.0f | %10.4f %22.0f %26.2f' % (x, B, emf, NIst * B / 1e3))
    log('   (volts: %d turns, one pole\'s flux over the magnets\' %.1f m of height; force: on the coil\'s %.1f kA-turns, changing sign every %.0f m.)' % (lsm.N_STATOR, r42.D_HM, NIst / 1e3, T.tau))
    log('   So the bearing\'s walls belong several meters from the stator, or the bearing\'s pole pitch is made %.1f or %.0f m so that an even number of poles lies' % (lsm.TAU_P / 4, lsm.TAU_P / 2))
    log('   along a stator coil and their flux adds up to nothing.  The stator\'s tape would also see the alternating field; its loss is NOT WORKED OUT.')
    log('   In Paul\'s arrangement (Part P) the bearing\'s field does not alternate along the track, so the stator sees a steady field: no volts and no loss.')
    log()
    F_z = float(np.interp(V_ZERO, D['v'], D['F']))
    log('2. WHAT HOLDS THE SLED ACROSS THE TRACK NEAR THE ORBITAL VELOCITY, WHERE THE LADDERS CARRY NO CURRENT.  In round 42\'s arrangement nothing pushes the sled')
    log('   off the middle there either: with no current in the ladders there is no force across the wall at all.  So what is needed is small: a hold against')
    log('   whatever disturbs the sled.  The motors in the walls give it (Part W item 1): by control, up to %.1f kN on each meter of sled at the orbital velocity' % (math.sin(math.acos(0.9)) * F_z / L_SLED / 1e3))
    log('   for a tenth of the thrust; or with no control, by running them past 90 degrees so that both walls push, %.1f kN/m for each meter.  A pair of small' % (math.pi / lsm.TAU_P * F_z / math.tan(lsm.DELTA_TARGET) / L_SLED / 1e3))
    log('   ladders turned the other way would give a spring across the track at every speed above about 100 m/s; NOT SIZED.  In Paul\'s arrangement the floor')
    log('   centers the sled above the orbital velocity and Part W answers for the speeds below it.')
    jsave(dict(Bb=Bb, Bc=Bc, B_end=B_end, push=push, tauc=tauc, v9=v9, est={str(k_): v for k_, v in est.items()}), 'partD.json')
    log.close()


# ----------------------------------------------------------------------------------------------------------------------
# PART R: a release spread over time
# ----------------------------------------------------------------------------------------------------------------------
S_LINE = 12.5e9          # Pa, the working stress of the lines (the book's figure for its launch lines)
RHO_LINE = 1700.0        # kg/m3 [ASSUMED for a carbon-nanotube line]
SINK = 2.0e6             # J that a kilogram of hot heat store takes (carbon warmed by about 1,300 K) [ASSUMED]
MOTOR_KW_KG = 20.0       # kW for a kilogram of superconducting motor [ASSUMED, UNVERIFIED]
REL_PKL = os.path.join(LOGS, 'release_step.pkl')


def part_rel():
    """Round 35's planned release at 30 km/s (round35_plan.release_case as it stands) for this round's craft, with a
    picture every tenth of a second.  SIM, kept."""
    if os.path.exists(REL_PKL):
        return
    import round35_plan as r35
    P = jload('partP.json')
    keep = (r35.CRAFT_KG, r35.CRAFT_LEN, r35.SLED_KGM)
    try:
        r35.CRAFT_KG, r35.CRAFT_LEN, r35.SLED_KGM = M_SC + P['extra'], L_CRAFT, P['sled_kgm']
        snaps = tuple(float(x) for x in np.round(np.arange(-3.0, 7.61, 0.1), 2))
        r = r35.release_case(dict(V=U_REL, snaps=snaps, t_pre=3.2))
    finally:
        r35.CRAFT_KG, r35.CRAFT_LEN, r35.SLED_KGM = keep
    pickle.dump(r, open(REL_PKL, 'wb'))


def part_r():
    log = Log('partR_release_spread.txt')
    aR = a_at(U_REL)
    D = series()
    P = jload('partP.json')
    F0 = (M_SC + P['extra']) * aR
    Fc = M_SC * aR
    log('Part R.  A release spread over time: the craft is held by lines on spools that pay out against a brake, so its pull on the sled falls from %.0f MN to' % (Fc / 1e6))
    log('nothing over a time T.  The sled stays on the track.  FORMULA Q8; the ring\'s answer is SIM (round 35\'s planned release, added up over the spread).')
    log()
    log('1. THE LINES AND THE SPOOLS, for a pull that falls evenly (FORMULA Q8).  The craft moves outward from the sled as its hold is let go.')
    log('   %8s | %10s %12s %12s %10s | %10s %12s | %12s %12s' % ('T, s', 'line, m', 'leaves at', 'spools, GJ', 'peak, GW', 'lines, t', 'heat store, t', 'sled ahead, m', 'path turned'))
    A_line = Fc / S_LINE
    sp = {}
    for Tt in (0.0, 1.0, 3.0, 10.0, 30.0, 60.0):
        L_ = aR * Tt ** 2 / 6.0; vL = aR * Tt / 2.0
        E = Fc * aR * Tt ** 2 / 24.0; Pk = Fc * aR * Tt * (4.0 / 27.0) / 2.0
        m_line = A_line * RHO_LINE * L_
        lag = 0.5 * float(D['a'][-1]) * Tt ** 2 + (U_REL + r42.V_CAS) / r42.R * aR * Tt ** 3 / 12.0
        turn = aR * Tt / 2.0 / (U_REL + r42.V_CAS)
        sp[Tt] = dict(L=L_, v=vL, E=E, P=Pk, m_line=m_line, m_sink=E / SINK, lag=lag, turn=turn, m_motor=Pk / MOTOR_KW_KG / 1e3)
        log('   %8.0f | %10.0f %8.0f m/s %12.1f %10.1f | %10.1f %12.1f | %12.1f %9.3f deg' % (Tt, L_, vL, E / 1e9, Pk / 1e9, m_line / 1e3, E / SINK / 1e3, lag, math.degrees(turn)))
    log('   (line paid out; the speed at which the craft leaves the sled; what the spools take up and its peak; the lines\' mass at %.1f GPa and %.0f kg/m3, %.0f kg' % (S_LINE / 1e9, RHO_LINE, A_line * RHO_LINE))
    log('   for each meter of length [the density ASSUMED]; a heat store on the sled for the spools\' energy at %.1f MJ/kg [ASSUMED]; how far the sled gets ahead' % (SINK / 1e6))
    log('   of the craft, from its thrust (%.2f m/s2, if the motor stays on) and from the craft falling back as it moves outward; and how far the craft\'s path' % float(D['a'][-1]))
    log('   is turned against a sudden release at the start of the spread.  That turn is the same as a sudden release half the spread later.)')
    log('   The hand figures (21 m, 185 m and 2.1 km; 3.2, 29 and 318 GJ; 6, 17 and 57 GW; 62, 185 and 618 m/s) are right.')
    log('   THE LINES STAY CLEAR.  The craft moves straight out from the sled, away from the casing, and the lines run from the spools outward to it.  The sled')
    log('   gets ahead of the craft by %.3f of the line\'s length for 3 s, so the lines lean back by %.1f degrees and stay over the sled.  They are let go at the' % (sp[3.0]['lag'] / sp[3.0]['L'], math.degrees(math.atan(sp[3.0]['lag'] / sp[3.0]['L']))))
    log('   spools when the pull is nothing and leave with the craft, which winds them in.')
    log('   THE SPOOLS AS SUPERCONDUCTING MOTORS WORKED AS BRAKES.  At the start of the spread the lines hold the whole %.0f MN with the spools standing still, so' % (Fc / 1e6))
    log('   the spools are the craft\'s hold-down and their brake has to give its full force at no speed.  A brake that works by eddy currents cannot (it has no')
    log('   force at rest); a motor that is driven can, and so can a friction brake.  A motor that brakes makes power, and the sled has no way to send %.0f GW to' % (sp[3.0]['P'] / 1e9))
    log('   the ring, so the power ends as heat on the sled, in a store.  The motor is rated by its peak power: at %.0f kW for a kilogram [ASSUMED, the order of' % (MOTOR_KW_KG))
    log('   what is aimed at for superconducting aircraft motors, UNVERIFIED, SPECULATIVE at this size] that is %.0f t for 1 s, %.0f t for 3 s and %.0f t for 10 s.' % (
        sp[1.0]['P'] / MOTOR_KW_KG / 1e6, sp[3.0]['P'] / MOTOR_KW_KG / 1e6, sp[10.0]['P'] / MOTOR_KW_KG / 1e6))
    log('   The lines and the store: 1 s is %.1f t of line and %.1f t of store, 3 s is %.0f t and %.0f t, 10 s is %.0f t and %.0f t, 30 s is %.0f t of line alone.' % (
        sp[1.0]['m_line'] / 1e3, sp[1.0]['m_sink'] / 1e3, sp[3.0]['m_line'] / 1e3, sp[3.0]['m_sink'] / 1e3, sp[10.0]['m_line'] / 1e3, sp[10.0]['m_sink'] / 1e3, sp[30.0]['m_line'] / 1e3))
    log('   So the motors are the heavy part, and they and the lines set the spread: about 1 second is what the sled can carry without growing by a tenth.')
    log()
    out = dict(spools=sp)
    if not os.path.exists(REL_PKL):
        log('2. THE RING\'S ANSWER: the release run (part REL) has not been made.')
        jsave(out, 'partR.json'); log.close(); return
    r = pickle.load(open(REL_PKL, 'rb'))
    ts = np.array(sorted(r['snaps']))
    xi = np.arange(-120e3, 120e3 + 1, 20.0)
    E = np.zeros((len(ts), len(xi)))
    for i, t_ in enumerate(ts):
        s_ = r['snaps'][t_]
        ok = s_['inner']
        E[i] = np.interp(xi, (s_['x'] - s_['xs'])[ok], s_['err'][ok], left=0.0, right=0.0)
    i_rel = int(np.argmin(abs(ts)))
    log('2. THE RING\'S ANSWER (SIM, then FORMULA Q8).  Round 35\'s planned release at 30 km/s for this craft (%.0f MN, on %.0f m): the gap error off the plan, in the' % (-r['f_craft'] / 1e6, L_CRAFT))
    log('   sled\'s own frame, every 0.1 s from 3 s before the release to %.1f s after.  The model is linear, so a release spread over T is the mean of releases' % ts[-1])
    log('   that start one after another through T, each with its own plan.  Before 3 s ahead of a release its field is taken as steady in the sled\'s frame.')
    log('   %10s | %22s %22s %22s' % ('T, s', 'at the craft, mm', 'along the sled, mm', 'anywhere, mm'))
    zh = r['zone'] / 2 + 100.0
    near = abs(xi) <= zh
    sled = (xi < -zh) & (xi >= L_CRAFT / 2 - L_SLED)            # the sled runs toward -x in round 35's model, the craft at its tail
    rel = {}
    for Tt in (0.0, 1.0, 3.0, 10.0, 30.0):
        n_sub = max(1, int(round(Tt / 0.1)))
        pk = [0.0, 0.0, 0.0]
        for j in range(len(ts)):
            acc = np.zeros(len(xi))
            for i_ in range(n_sub):
                jj = j - i_
                acc += E[max(jj, 0)]
            e = acc / n_sub
            pk = [max(pk[0], float(abs(e[near]).max())), max(pk[1], float(abs(e[sled]).max())), max(pk[2], float(abs(e).max()))]
        rel[Tt] = pk
        log('   %10.0f | %22.2f %22.2f %22.2f%s' % (Tt, 1e3 * pk[0], 1e3 * pk[1], 1e3 * pk[2], '' if Tt <= ts[-1] else '   (the first %.1f s of the spread only)' % ts[-1]))
    log('   The book\'s release is the first row.  The largest gap error with the plan in place:')
    log('   %s' % ' | '.join('%s: before %.2f mm, after %.2f mm' % (n_, 1e3 * r['peak_before'][n_], 1e3 * r['peak_after'][n_]) for n_ in r['names'][:3]))
    s = r['series']
    log('   The tracks\' largest pull in that run %.0f kN/m, of which the law adds %.1f kN/m; the casing\'s planned movement in the gap %.1f mm.' % (s['pull'].max() / 1e3, s['fb'].max() / 1e3, 1e3 * s['gp'].max()))
    log()
    log('3. WHAT A SPREAD CHANGES.')
    log('   For the gap at the sled: with the release in the plan the error is already small, and a spread makes it smaller by the averaging above.')
    log('   Nothing in the planned run is at a limit (the tracks pull %.0f of 574 kN/m), which is what lets the releases be added up.  A spread release was not' % (s['pull'].max() / 1e3))
    log('   run as a release of its own in round 35\'s model.')
    log('   For the compensation tracks: the craft\'s push on each meter of casing (its pull over the sled\'s speed, %.1f kN s on a meter) ends at one place in the' % (Fc / U_REL / 1e3))
    log('   book\'s release.  Spread over T it fades over %.0f, %.0f and %.0f km for 1, 3 and 10 s.  The tracks\' pull under the sled is the same until then.' % (U_REL * 1 / 1e3, U_REL * 3 / 1e3, U_REL * 10 / 1e3))
    log('   For the preparation 30 to 45 minutes ahead: nothing.  The ring loses the same %.0f MN of outward pull, and its shapes answer over minutes to hours.' % (Fc / 1e6))
    log('   A spread of seconds is sudden for them.  The hand reasoning is right.')
    log('   For a release that is NOT in the plan (the book: the casing meets the cable within a second at 29 km/s): not run with a spread.  The spread gives the')
    log('   controllers the time of the spread to learn of it, which round 35\'s unplanned release did not have.')
    out.update(release=rel, peak_before=r['peak_before'], peak_after=r['peak_after'], t_last=float(ts[-1]), wall=r['wall'])
    jsave(out, 'partR.json')
    log.close()


# ----------------------------------------------------------------------------------------------------------------------
# PART E: one table
# ----------------------------------------------------------------------------------------------------------------------
def part_e():
    log = Log('partE_one_table.txt')
    P, A = jload('partP.json'), jload('partA.json')
    F42, D42, A42 = jload('partF.json', r42.LOGS), jload('partD.json', r42.LOGS), jload('partA.json', r42.LOGS)
    a15 = A42['cases']['W35_15_70']
    c = P['carried']
    log('Part E.  One table (kilograms on each meter; the 5,000 t craft on 200 m at 30 km/s).  Rows A and D are round 42\'s.')
    log()
    log('   %-58s %12s %14s %12s %10s %12s %10s' % ('', 'on the ring', 'under craft', 'loaded sled', 'launch', 'ring kg/m', 'ring Mt'))
    dm = (A['m_mag'] - A['al_mag']) * ZONE
    Ls = r40.launch(U_REL, sled_kgm=D42['sled_kgm'], extra_t=(D42['extra'] + dm) / 1e3, brake=True)
    rows = [
        ('A  attraction both ways, steel rail (round 42)', a15['rail_wide'], a15['m_zone'], a15['loaded'], a15['minutes']),
        ('D  aluminium ladders, wheels to 100 m/s (round 42)', A['al_ring'], A['al_mag'], D42['loaded'], D42['minutes']),
        ('   superconducting ladders all around the ring', A['m_ring'], A['m_mag'], D42['loaded'] + dm, Ls['minutes']),
        ('   aluminium ladders, fed coils at the loading places', A['al_ring'], A['al_mag'], D42['loaded'], D42['minutes']),
        ('P  fed coils in the floor, track at 70 K', c['m_track'], c['m_sled'], P['loaded'], P['minutes']),
        ('P  the same, track at 20 K', P['cold']['A 20 K']['m_track'], c['m_sled'], P['loaded'], P['minutes']),
    ]
    out = []
    for name, ring_kg, sled_kg, loaded, mins in rows:
        rg = r37.ring_for(12000.0 + ring_kg)
        out.append(dict(name=name, ring_kg=ring_kg, sled_kg=sled_kg, loaded=loaded, minutes=mins, m_ring=float(rg['m_ring']), M_ring=float(rg['M_ring'])))
        log('   %-58s %12.0f %14.0f %12.0f %10.1f %12.0f %10.0f' % (name, ring_kg, sled_kg, loaded / 1e3, mins, rg['m_ring'], rg['M_ring'] / 1e9))
    log('   (on the ring: the track on each meter; under craft: magnets on each meter of sled; ring kg/m and Mt: the whole ring that carries a 12,000 kg/m casing')
    log('   and that track, by the book\'s own sizing.  No deployment was run.)')
    Wj = jload('partW.json')
    log('   The rows P do not have the ladders in the U\'s walls that center the sled below the orbital velocity (about %.0f kg of aluminium on each meter of ring)' % A['al_ring_coils'])
    log('   or their magnets (about %.0f kg on each meter under the craft, %.0f t), which Part W scaled and did not size.' % (A['al_mag'] * Wj['ni_wall'] / A['NI'], A['al_mag'] * Wj['ni_wall'] / A['NI'] * ZONE / 1e3))
    D = series()
    a_s, a0 = float(D['a'][0]), r40.a_rest()
    Lp = 100.0 ** 2 / (2 * a_s)
    lp = paul(a=a0, load_kgm=M_SC / L_CRAFT + M_REST + A['al_mag'])
    log()
    log('THE LOADING PLACES FOR ROW 4 (FORMULA Q1, Part P\'s rows sized for the weight alone).  Round 42\'s ladders give nothing to a sled that stands, so with no')
    log('wheels the sled is lifted and carried to 100 m/s by Part P\'s floor over the first %.0f m: four rows of fed coils in the floor, pushing, and magnets under' % Lp)
    log('the sled for the weight only.  For the craft\'s length: %.0f kA-turns in a coil side on each side, %.1f T; %.0f kg of magnets on each meter of sled under' % (lp['NIs'] / 1e3, lp['Bs'], lp['m_sled']))
    log('the craft, and %.0f kg of track on each meter of that %.0f m at 70 K (%.0f t at each loading place).  The gap holds itself there; the motors center the' % (lp['m_track'], Lp, lp['m_track'] * Lp / 1e3))
    log('sled by control (Part W).  These magnets are not in the row\'s sled mass: %.0f t more.' % (lp['m_sled'] * ZONE / 1e3))
    jsave(dict(rows=out, loading=dict(L=Lp, NI=lp['NIs'], B=lp['Bs'], m_sled=lp['m_sled'], m_track=lp['m_track'])), 'partE.json')
    log.close()


PARTS = dict(P=part_p, A=part_a, B=part_b, W=part_w, C=part_c, D=part_d, REL=part_rel, R=part_r, E=part_e)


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
