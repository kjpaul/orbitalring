#!/usr/bin/env python3
"""
Round 57, Part A: the LSM's stator as a flat winding: the thrust of a turn against where its end runs lie, by two methods.
Book: Orbital Ring Engineering, Volume III: Sections 9.10, 9.11, 10.4, Table 9.5, Equation 10.2 (a study; no default is changed, the book is not edited).
Run: python tools/round57_winding.py [part ...]     parts: MAP BANDS (default: both, in that order).  MAP takes most of an hour on six processes.

Report: docs/round57_lsm_stator_flat_winding_2026-12.md.  Formulas: docs/round57_derivations_2026-12.md (A1 to A8).  Logs: runs/round57_logs/.

The sled's poles are round 12's and round 53's (13 nested loops a pole, 100 mm in front of the stator's face), read from
tools/round53_bar.py.  Nothing of round 53 or 54 is changed.  Two methods that share no code beyond the sled's loops:
  FLUX    the sled's flux through the closed turn by Neumann's double line integral (round 54's C2), no field worked out;
  FORCE   the sled's field by Biot and Savart at every piece of the turn that does not run along the track, and (t x B) . x on it.
x along the track, y behind the stator's face (the sled is at y = -0.1 m), z up the wall, 0 at the middle of the face.
"""
import os as _os, sys as _sys
ROOT = _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))
_sys.path.insert(0, ROOT); _sys.path.insert(0, _os.path.join(ROOT, 'tools'))
for _k in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'):
    _os.environ.setdefault(_k, '2')
import json
import math
import os
import sys
import time

import numpy as np

import round53_bar as rb

LOGS = os.path.join(ROOT, 'runs', 'round57_logs')
os.makedirs(LOGS, exist_ok=True)
MU0 = rb.MU0
TAU = rb.TAU                                   # 6 m, the sled's pole pitch
SIN60 = math.sin(math.pi / 3)
L_ACT = 9750.0                                 # m of the sled that faces stator
KW = 3 / math.pi                               # the sides of a phase spread evenly over their 60 degree belts (lsm_config.K_W)
G0 = 9.80665
F_BOOK = 83.294e6                              # N, Equation 10.2 and lsm_simulation.py
FAC = 0.5 * SIN60 * rb.AT_POLE * rb.I_PK * 2 * rb.LOOPS_M * L_ACT * KW      # N for each N/(A x ampere-turn) of one turn's coupling
V_PK = 82983.0                                 # V at a coil's terminals at 30 km/s (lsm_simulation.py; round 53's figure)
E_FRP = 5.0e6                                  # V/m, the design value for glass fiber at 77 K (round 53's lookup N9)
GAP = 3e-3                                     # m of liquid on every side of every stack (round 53)
PITCH = rb.PITCH                               # m for each tape in a stack
W_TAPE = rb.W_TAPE                             # 3 mm


class Log:
    def __init__(self, name):
        self.f = open(os.path.join(LOGS, name), 'w', encoding='utf-8')
        self('%s   (tools/%s, %s)' % (name, os.path.basename(sys.argv[0]), time.strftime('%Y-%m-%d %H:%M')))

    def __call__(self, s=''):
        print(s, flush=True); self.f.write(s + '\n'); self.f.flush()

    def close(self):
        self.f.close()


def jsave(o, name):
    json.dump(o, open(os.path.join(LOGS, name), 'w'), indent=1, default=float)


def jload(name):
    return json.load(open(os.path.join(LOGS, name)))


# ----------------------------------------------------------------------------------------------------------------------
# FLUX: Neumann's integral (A2)
# ----------------------------------------------------------------------------------------------------------------------
def _cut(p, h, closed=True):
    P, D = [], []
    for i in range(len(p) if closed else len(p) - 1):
        a, b = np.array(p[i], float), np.array(p[(i + 1) % len(p)], float); L = np.linalg.norm(b - a)
        if L < 1e-9:
            continue
        n = max(2, int(math.ceil(L / h))); t = (np.arange(n) + 0.5) / n; P.append(a + (b - a) * t[:, None]); D.append(np.tile((b - a) / n, (n, 1)))
    return np.concatenate(P), np.concatenate(D)


_SL = {}


def sled_pieces(h):
    """The sled's 13 nested loops for each of 15 poles, cut into pieces h long: middles and vectors (for an ampere-turn in a pole)."""
    if h not in _SL:
        P, D = [], []
        for pole in range(-7, 8):
            for j in range(1, 14):
                a = TAU / math.pi * math.acos(1 - (j - 0.5) / 13); z = 0.9 + 0.2 * (j - 0.5) / 13
                x, d = _cut([(pole * TAU - a, -0.1, -z), (pole * TAU + a, -0.1, -z), (pole * TAU + a, -0.1, z), (pole * TAU - a, -0.1, z)], h); P.append(x); D.append(d * (1 if pole % 2 == 0 else -1) / 13)
        _SL[h] = (np.concatenate(P), np.concatenate(D))
    return _SL[h]


def flux_swing(p, h=0.07, nx=24):
    """Wb for an ampere-turn in a pole: the first harmonic of the sled's flux through the closed path p as the sled slides 12 m."""
    Q, E = sled_pieces(h); P, D = _cut(p, h); out = []
    for x0 in np.arange(nx) / nx * 2 * TAU - 3.0:
        X = P + np.array([x0, 0, 0]); tot = 0.0
        for i in range(0, len(X), 100):
            rr = np.linalg.norm(X[i:i + 100, None] - Q[None], axis=2); tot += float((np.einsum('ik,jk->ij', D[i:i + 100], E) / rr).sum())
        out.append(MU0 / 4 / math.pi * tot)
    return float(abs(np.fft.rfft(out)[1]) / len(out) * 2)


def turn_path(zt, d=0.0, S=TAU, zb=None, riser=True, side=1.0):
    """One turn: upright sides `side` m each way from the middle in the face (y = 0), S apart; end runs at +zt and -zb, d behind the face.
    riser: the side goes on up the face to the end run's height and then straight back (the flat winding); else a straight leg from the side's
    end to the end run (rounds 11 to 53)."""
    zb = zt if zb is None else zb
    if d == 0.0:
        return [(0, 0, -zb), (0, 0, zt), (S, 0, zt), (S, 0, -zb)]
    if riser:
        return [(0, 0, -zb), (0, 0, zt), (0, d, zt), (S, d, zt), (S, 0, zt), (S, 0, -zb), (S, d, -zb), (0, d, -zb)]
    return [(0, 0, -side), (0, 0, side), (0, d, zt), (S, d, zt), (S, 0, side), (S, 0, -side), (S, d, -zb), (0, d, -zb)]


def k_flux(p, h=0.07):
    """N for an ampere in the turn and an ampere-turn in a pole, at the best phase (the load angle's sine is put on afterward)."""
    return math.pi / TAU * flux_swing(p, h)


# ----------------------------------------------------------------------------------------------------------------------
# FORCE: the sled's field at the pieces (A1)
# ----------------------------------------------------------------------------------------------------------------------
_SG = {}


def sled_field(P, nt=192):
    """The first harmonic (complex, T for an ampere-turn in a pole) of the sled's field at the points P as the sled slides past."""
    if 'seg' not in _SG:
        _SG['seg'] = rb.sled_segments()
    A, B, cur = _SG['seg']; F = np.zeros((len(P), 3), complex); w = np.exp(-2j * math.pi * np.arange(nt) / nt)
    for it in range(nt):
        Q = P - np.array([2 * TAU * it / nt, 0, 0]); Q[:, 0] = (Q[:, 0] + TAU) % (2 * TAU) - TAU
        F += w[it] * np.einsum('ijk,j->ik', rb.seg_b(Q, A, B), cur)
    return 2.0 / nt * F


def k_force(p, h=0.02):
    """The same coupling from the force on every piece: the sum of (dl x B) . x over the turn."""
    P, D = _cut(p, h); keep = (np.abs(D[:, 1]) + np.abs(D[:, 2])) > 0; P, D = P[keep], D[keep]; B = sled_field(P)
    return float(abs((D[:, 1] * B[:, 2] - D[:, 2] * B[:, 1]).sum()))


def k_force_flat(zt, d, h=0.01):
    """k_force for the flat turn of turn_path(zt, d) with its sides going on up to the end run: a quarter of the turn is worked out, because the
    sled's field is the same above and below the middle and opposite 6 m further on (checked against k_force in the log)."""
    p = [(0, 0, 0), (0, 0, zt)] + ([(0, d, zt)] if d > 0 else []); P, D = _cut(p, h, closed=False); B = sled_field(P)
    return float(4 * abs((D[:, 1] * B[:, 2] - D[:, 2] * B[:, 1]).sum()))


_GZ = {}


def face_integral(zmax=3.0, n=600):
    """The sled's field through the face (y = 0) against height: its first harmonic at x = 0 and x = 6 m is equal and opposite, so the force on a flat
    turn that reaches up to zt and down to zb is the integral of B_y from -zb to zt, twice (the two sides).  Returns z and the running integral from 0."""
    if 'g' not in _GZ:
        z = (np.arange(n) + 0.5) / n * zmax; B = sled_field(np.array([(0.0, 0.0, q) for q in z]))[:, 1]; _GZ['g'] = (z, B, np.concatenate([[0], np.cumsum(B) * zmax / n]))
    return _GZ['g']


def k_flat(zt, zb=None):
    """Coupling of a flat turn in the face by the force method, from the running integral (fast, for bands)."""
    z, B, C = face_integral(); e = np.concatenate([[0], z + z[0]]); zb = zt if zb is None else zb
    return float(abs(2 * (np.interp(zt, e, C.real) + np.interp(zb, e, C.real)) + 2j * (np.interp(zt, e, C.imag) + np.interp(zb, e, C.imag))))


# ----------------------------------------------------------------------------------------------------------------------
# The sled's field once on a grid behind the face (for the FORCE method on many turns)
# ----------------------------------------------------------------------------------------------------------------------
GY = np.arange(0.0, 0.3201, 0.008)              # m behind the face
GZ = (np.arange(330) + 0.5) * 0.01              # m above the middle (the field is the same below)
_FG = {}


def _grid_job(a):
    lo, hi = a; P = np.array([(0.0, y, z) for y in GY for z in GZ])[lo:hi]; return sled_field(P)


def field_grid():
    """The first wave of the sled's field at x = 0 on GY x GZ: B_y and B_z (complex, T for an ampere-turn in a pole).  Kept in A0_sled_field_grid.npz."""
    if 'g' not in _FG:
        path = os.path.join(LOGS, 'A0_sled_field_grid.npz')
        if not os.path.exists(path):
            from concurrent.futures import ProcessPoolExecutor
            n = len(GY) * len(GZ); jobs = [(i, min(i + 150, n)) for i in range(0, n, 150)]; t0 = time.time()
            with ProcessPoolExecutor(6) as ex:
                B = np.concatenate(list(ex.map(_grid_job, jobs)))
            print('   [the sled\'s field on %d places in %.0f s]' % (n, time.time() - t0), flush=True); np.savez_compressed(path, By=B[:, 1].reshape(len(GY), len(GZ)), Bz=B[:, 2].reshape(len(GY), len(GZ)), GY=GY, GZ=GZ)
        Z = np.load(path); By, Bz = Z['By'], Z['Bz']; C = np.concatenate([np.zeros((len(GY), 1)), np.cumsum(-By, axis=1) * 0.01], axis=1)       # the integral of -B_y from 0 up to each edge
        _FG['g'] = (By, Bz, C)
    return _FG['g']


def _iy(y):
    i = int(np.clip(np.searchsorted(GY, y) - 1, 0, len(GY) - 2)); return i, (y - GY[i]) / (GY[i + 1] - GY[i])


def half_grid(zt, ys, ye):
    """The FORCE method on a quarter of a turn from the grid: the side at the depth ys from the middle up to zt, then straight back or forward to the end run at ye.
    The sum of (dl x B) . x: minus the integral of B_y up the side, plus the integral of B_z along the piece that goes back."""
    By, Bz, C = field_grid(); e = np.arange(len(GZ) + 1) * 0.01; i, u = _iy(ys); f = lambda a: np.interp(zt, e, a.real) + 1j * np.interp(zt, e, a.imag); out = (1 - u) * f(C[i]) + u * f(C[i + 1])
    if abs(ye - ys) > 1e-9:
        col = np.array([np.interp(zt, GZ, Bz[j].real) + 1j * np.interp(zt, GZ, Bz[j].imag) for j in range(len(GY))]); cum = np.concatenate([[0], np.cumsum(0.5 * (col[1:] + col[:-1]) * np.diff(GY))])
        g = lambda y: np.interp(y, GY, cum.real) + 1j * np.interp(y, GY, cum.imag); out += g(ye) - g(ys)
    return complex(out)


# ----------------------------------------------------------------------------------------------------------------------
# PARTS
# ----------------------------------------------------------------------------------------------------------------------
ZS = (0.5, 0.6, 0.7, 0.8, 0.85, 0.9, 0.95, 1.0, 1.05, 1.1, 1.15, 1.2, 1.25, 1.3, 1.4, 1.5, 1.625, 1.75, 2.0, 2.5, 3.0)
DS = (0.0, 0.025, 0.05, 0.075, 0.1, 0.15, 0.2, 0.3, 0.5, 1.0)


def _kf(a):
    return k_flux(turn_path(a[0], a[1]))


def part_map():
    log = Log('A1_thrust_against_height_and_depth.txt'); out = {}
    log('Part A item 1.  The thrust of the stator at 2,088 A and 60 degrees against where a turn\'s end runs lie (SIM, two methods; A1, A2).')
    log('   One turn: two upright sides in the face, 6 m apart, that go on up and down the face to the end runs\' height; the end runs d behind the face.')
    log('   FLUX: the sled\'s flux through the turn by Neumann\'s integral.  FORCE: the sled\'s field at every piece that does not run along the track.')
    log('   Checks first.')
    a, b = k_flux(turn_path(1.0)) * FAC, k_force(turn_path(1.0)) * FAC
    log('      the book\'s flat coil (sides 2 m high, end runs on the line of their ends): FLUX %.2f MN, FORCE %.2f MN; Equation 10.2 and lsm_simulation.py have %.2f MN' % (a / 1e6, b / 1e6, F_BOOK / 1e6))
    zs = (np.arange(8) + 0.5) / 8 + 0.5; old = [np.mean([f(turn_path(float(q), 1.0, riser=False)) for q in zs]) * FAC for f in (k_flux, k_force)]
    log('      rounds 11 to 53 (end runs 1 m back, 0.5 to 1.5 m up, straight legs): FLUX %.2f MN, FORCE %.2f MN; round 54 had 31.5 and 31.7' % (old[0] / 1e6, old[1] / 1e6))
    zs2 = 1.0 + (np.arange(8) + 0.5) / 16; r54 = [np.mean([f(turn_path(float(q), 0.1, riser=False)) for q in zs2]) * FAC for f in (k_flux, k_force)]
    log('      round 54\'s nearest case (0.1 m back, 1 to 1.5 m up, straight legs): FLUX %.2f MN, FORCE %.2f MN; round 54 had 63.6' % (r54[0] / 1e6, r54[1] / 1e6))
    for h in (0.1, 0.07, 0.05):
        log('      FLUX with pieces of %.3f m: flat coil %.3f MN, end runs at 1.25 m and 0.05 m back %.3f MN' % (h, k_flux(turn_path(1.0), h) * FAC / 1e6, k_flux(turn_path(1.25, 0.05), h) * FAC / 1e6))
    P_, D_ = _cut(turn_path(1.0), 0.02)
    log('      The sled\'s positions in a cycle: FLUX with 8, 24, 48 positions %s MN; FORCE with 24, 96, 192, 384 %s MN.  24 and 192 are used.' % (', '.join('%.2f' % (math.pi / TAU * flux_swing(turn_path(1.0), 0.07, n) * FAC / 1e6) for n in (8, 24, 48)), ', '.join('%.2f' % (abs((D_[:, 2] * sled_field(P_, n)[:, 1]).sum()) * FAC / 1e6) for n in (24, 96, 192, 384))))
    out['checks'] = dict(flat=[a, b], old=old, r54=r54)
    z, B, C = face_integral(); i0 = int(np.argmin(np.abs(B)[100:])) + 100; zmax = float(z[int(np.argmax(np.abs(C[1:])))])
    log('   The sled\'s field through the face, first wave, at the middle of a pole (T at the full 0.10 T setting): %s' % ', '.join('%.2f m: %+.4f' % (q, np.interp(q, z, B.real * np.sign(B.real[0]) * abs(B[0]) / abs(B.real[0])) * rb.AT_POLE) for q in (0.0, 0.5, 0.8, 0.9, 1.0, 1.05, 1.1, 1.2, 1.5, 2.0, 3.0)))
    log('   It turns over at %.3f m above the middle: a flat turn that reaches just that far links the most flux.  Beyond it every centimeter of side takes thrust away.' % zmax); out['z_best'] = zmax
    log('      a quarter of the turn in place of the whole (FORCE): %.3f and %.3f MN for end runs at 1.25 m, 0.05 m back' % (k_force_flat(1.25, 0.05) * FAC / 1e6, k_force(turn_path(1.25, 0.05)) * FAC / 1e6))
    T = np.zeros((len(DS), len(ZS), 2)); t0 = time.time(); jobs = [(zt, d) for d in DS for zt in ZS]
    from concurrent.futures import ProcessPoolExecutor
    with ProcessPoolExecutor(6) as ex:
        fl = list(ex.map(_kf, jobs, chunksize=3))
    print('   [FLUX done, %.0f s]' % (time.time() - t0), flush=True)
    for n, (zt, d) in enumerate(jobs):
        T[DS.index(d), ZS.index(zt)] = (fl[n], k_force_flat(zt, d))
    print('   [FORCE done, %.0f s]' % (time.time() - t0), flush=True)
    out['Z'], out['D'], out['kflux'], out['kforce'], out['FAC'] = list(ZS), list(DS), T[:, :, 0].tolist(), T[:, :, 1].tolist(), FAC
    for nm, c in (('FLUX', 0), ('FORCE', 1)):
        log(''); log('   %s: MN on the sled.  Rows: the end runs\' distance behind the face.  Columns: their height above (and below) the middle, m.' % nm)
        log('   %8s | ' % 'm back' + ' '.join('%6.3g' % q for q in ZS))
        for i, d in enumerate(DS):
            log('   %8.3f | ' % d + ' '.join('%6.1f' % (T[i, j, c] * FAC / 1e6) for j in range(len(ZS))))
    log(''); log('   The two methods differ by at most %.2f%% of the flat coil\'s thrust over the whole table.' % (100 * np.abs(T[:, :, 0] - T[:, :, 1]).max() * FAC / F_BOOK))
    kinf = k_flux(turn_path(12.0)) * FAC; out['k_inf'] = kinf
    log('   A turn with endless sides (12 m each way): %.1f MN, %.3f of the flat coil.  That is the floor for sides in the face, however far away the end runs are.' % (kinf / 1e6, kinf / F_BOOK))
    jsave(out, 'A1.json'); log.close()


class Map:
    """The table of part MAP: coupling against the end run's height and depth, by one method or the mean of the two."""

    def __init__(self, which='mean'):
        J = jload('A1.json'); self.Z, self.D = np.array(J['Z']), np.array(J['D']); a, b = np.array(J['kflux']), np.array(J['kforce']); self.T = {'flux': a, 'force': b, 'mean': 0.5 * (a + b)}[which]

    def __call__(self, z, d):
        i = int(np.clip(np.searchsorted(self.D, d) - 1, 0, len(self.D) - 2)); u = (d - self.D[i]) / (self.D[i + 1] - self.D[i])
        return float((1 - u) * np.interp(z, self.Z, self.T[i]) + u * np.interp(z, self.Z, self.T[i + 1]))

    def band(self, z0, H, depths, n=16):
        """Mean coupling of turns whose end runs fill a band from z0 to z0 + H, shared evenly over the given depths (layers)."""
        zz = z0 + (np.arange(n) + 0.5) / n * H; return float(np.mean([[self(q, d) for q in zz] for d in depths]))

    def best_band(self, H, depths):
        """Where to put a band H high for the most thrust: its lower edge."""
        zs = np.arange(0.5, 1.6, 0.01); v = [self.band(q, H, depths) for q in zs]; i = int(np.argmax(v)); return float(zs[i]), v[i]


# the channel of a turn (round 53's B1): k stacks of lay tapes, 3 mm of liquid on every side of every stack
def channel(k, lay):
    cu = k * lay * PITCH + (k - 1) * GAP + 2 * GAP; cw = W_TAPE + 2 * GAP; return cu, cw


T_GROUND = V_PK / E_FRP                         # 16.6 mm of glass fiber for a coil's whole voltage (round 53's B2)
RIB_SAME = 2e-3                                 # m between two turns of one coil [ASSUMED: 4.9 kV between them needs 1 mm at 5 kV/mm; 2 mm to build]
N_TURNS, COIL_PITCH = 17, 17 / rb.LOOPS_M       # turns in a coil; m of track from one coil's start to the next on one side (1.374 m)
RUNS = TAU * rb.LOOPS_M                         # end runs that pass any one place, above the face and as many below: 74.2
STACKS = (('4 x 8.5 (round 53)', 4, 8.5), ('4 x 9', 4, 9.0), ('8 x 5', 8, 5.0), ('9 x 4', 9, 4.0))


def band_height(k, lay, way, layers, runs=RUNS):
    """m of height that the end runs of one band need.  way 'upright': the tape's face stands in the band's plane, so a channel is 9 mm high
    and as deep as the stacks are wide; 'level': the tape's face lies level, so a channel is as high as the stacks are wide and 9 mm deep.
    Between two turns of one coil a thin rib; between two coils the glass fiber for the whole voltage.  Returns height, the pitch of the layers in depth."""
    cu, cw = channel(k, lay); hz, dy = (cw, cu) if way == 'upright' else (cu, cw); coils = runs / N_TURNS
    one = N_TURNS * hz + (N_TURNS - 1) * RIB_SAME + T_GROUND                # one coil's 17 runs with the wall to the next coil
    return coils * one / layers, dy + T_GROUND


def part_bands():
    log = Log('A2_bands_and_whether_the_turns_fit.txt'); out = {}; M = {w: Map(w) for w in ('flux', 'force')}
    log('Part A items 1 and 2.  End runs stacked in a band above and below the upright sides (SIM: the table of A1, both methods).  2,088 A, 60 degrees.')
    log(''); log('WHAT SETS THE LEAST DISTANCE BEHIND THE FACE.  An end run that lies in the face would cross the upright sides of the other turns, about 74 of them in its 6 m.')
    log('   So the sides and the end runs need two planes, like the two sides of a circuit board: the sides (and their ends that go on up to the end run\'s height) in the face,')
    log('   the end runs behind them.  Between a side of one coil and an end run of another stands the coil\'s whole voltage: %.1f mm of glass fiber for %.0f kV at %.0f kV/mm (round 53\'s rule).' % (T_GROUND * 1e3, V_PK / 1e3, E_FRP / 1e6))
    log('   From the middle of a side\'s tape to the middle of the first layer of end runs (half a side\'s channel, the wall, half an end run\'s channel), mm:'); out['least'] = {}
    for nm, k, lay in STACKS:
        cu, cw = channel(k, lay); a = cw / 2 + T_GROUND + cu / 2; b = cw / 2 + T_GROUND + cw / 2; out['least'][nm] = dict(cu=cu, cw=cw, upright=a, level=b)
        log('      %-18s a channel %.1f by %.1f mm: %.1f mm with the end run\'s tape upright, %.1f mm with it level; each further layer %.1f or %.1f mm deeper' % (nm, cu * 1e3, cw * 1e3, a * 1e3, b * 1e3, (cu + T_GROUND) * 1e3, (cw + T_GROUND) * 1e3))
    log('   The cold box adds nothing to this: the end runs lie in the same glass fiber body as the sides, behind the same 16.6 mm front wall (round 53\'s B2).')
    log('   "In the face" is possible for ONE layer of end runs if the sides\' upper ends step back behind it first (row "two, in the face and 61 mm": the sides\' ends 30 mm back between the two layers).')
    log('   Two layers BEHIND the sides can be built only with nested coils: with lap turns the piece that goes back to the second layer crosses the runs of the first (A3).')
    log(''); log('THE THRUST, MN (FLUX, FORCE), for a band that begins at the end of the 2 m sides (1 m above the middle) and for the same band put where it gives the most:'); rows = []
    log('   %-34s | %-22s | %-16s | %-32s' % ('end runs', 'band from 1 m up', 'of 83.3', 'band where it gives the most'))
    for H in (0.25, 0.5, 1.0):
        for nm, depths in (('in the face (cannot be built)', (0.0,)), ('one layer, 30 mm back', (0.030,)), ('two layers, 30 and 65 mm', (0.030, 0.065)), ('two, in the face and 61 mm', (0.0, 0.061)), ('one layer, 100 mm back (round 54)', (0.1,))):
            v = [M[w].band(1.0, H, depths) * FAC for w in ('flux', 'force')]; zb, kb = M['flux'].best_band(H, depths); kb2 = M['force'].band(zb, H, depths)
            rows.append(dict(H=H, nm=nm, depths=depths, F=v, z_best=zb, F_best=[kb * FAC, kb2 * FAC]))
            log('   %4.2f m, %-26s | %6.1f %6.1f          | %5.3f %5.3f     | from %.2f to %.2f m: %5.1f %5.1f (%.3f)' % (H, nm, v[0] / 1e6, v[1] / 1e6, v[0] / F_BOOK, v[1] / F_BOOK, zb, zb + H, kb * FAC / 1e6, kb2 * FAC / 1e6, kb * FAC / F_BOOK))
    out['rows'] = rows
    log(''); log('DO THE TURNS FIT?  %.1f end runs pass any one place above the face and as many below (12.37 turns begin on a meter, each 6 m long).  A coil is 17 turns; %.2f coils overlap.' % (RUNS, RUNS / N_TURNS))
    log('   Round 53\'s channel for a turn, and the height of band that the %.0f channels need with %.0f mm ribs inside a coil and %.1f mm between coils:' % (RUNS, RIB_SAME * 1e3, T_GROUND * 1e3))
    log('   %-18s %-8s | %8s %8s %8s %8s %8s | %s' % ('turn', 'tape', '1 layer', '2', '3', '4', '6', 'layers needed for 0.25, 0.5, 1.0 m')); out['fit'] = {}
    for nm, k, lay in STACKS:
        for way in ('upright', 'level'):
            h = [band_height(k, lay, way, n)[0] for n in (1, 2, 3, 4, 6)]; need = [math.ceil(band_height(k, lay, way, 1)[0] / H - 1e-9) for H in (0.25, 0.5, 1.0)]; out['fit']['%s|%s' % (nm, way)] = dict(h=h, need=need, pitch=band_height(k, lay, way, 1)[1])
            log('   %-18s %-8s | %7.2fm %7.2fm %7.2fm %7.2fm %7.2fm | %d, %d, %d (each layer %.1f mm deeper)' % (nm, way, *h, *need, band_height(k, lay, way, 1)[1] * 1e3))
    log('   Round 53\'s own count for comparison: 74 channels of 18.6 mm in a 1 m band, 13.5 mm apiece, so two layers, with no wall for the voltage between them.')
    jsave(out, 'A2.json'); log.close()


PARTS = dict(MAP=part_map, BANDS=part_bands)
if __name__ == '__main__':
    for p in [a.upper() for a in sys.argv[1:]] or list(PARTS):
        t0 = time.time(); PARTS[p](); print('part %s done in %.0f s' % (p, time.time() - t0), flush=True)
