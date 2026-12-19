#!/usr/bin/env python3
"""
Round 57: the leading windings of the LSM's stator in three dimensions: every turn as straight pieces, the field at places along a turn, the coil's inductance.
Book: Orbital Ring Engineering, Volume III: Sections 9.10, 9.11, Table 9.5 (a study; no default is changed, the book is not edited).
Run: imported by tools/round57_motor.py and tools/round57_cold.py; python tools/round57_geom.py prints the checks (to runs/round57_logs/G_checks.txt)

Formulas: docs/round57_derivations_2026-12.md (G1 to G4).  The method is round 53's D4 (tools/round53_bar.py, winding3d) written for turns of any route:
every turn within 36 m as straight filaments with the phase of its belt (lap turns) or of its coil (nested coils), Biot and Savart without the piece the
place lies on, and the sled's 13 loops a pole sliding past.  The turns' routes are those of tools/round57_ways.py.
x along the track, y behind the stator's face, z up the wall.
"""
import os as _os, sys as _sys
ROOT = _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))
_sys.path.insert(0, ROOT); _sys.path.insert(0, _os.path.join(ROOT, 'tools'))
import math

import numpy as np

import round53_bar as rb
import round57_winding as w
import round57_ways as ways

TAU, MU0 = w.TAU, w.MU0
DX = 1.0 / rb.LOOPS_M                           # 80.8 mm
N = 17
SLOTS = 74


class Winding3:
    """One of the windings of A3 with every turn in its place.  kind: 'lap_two', 'nested_bundles', 'nested_planes', 'flat' (the book's flat coil) or 'old' (rounds 11 to 53)."""

    def __init__(self, kind, z0=1.0, k=4, lay=9.0, way='upright', nd=3, nh=6, zones=2, forward=False, S=TAU, name='', H=None, depths=None):
        self.kind, self.k, self.lay, self.way, self.S, self.name = kind, k, lay, way, S, name or kind
        if kind == 'lap_two':
            self.tpl, self.H, self.deep = ways.lap_two(z0, k, lay, way, S=S, n=SLOTS // 2)
        elif kind == 'lap_one':
            self.tpl, self.H, self.deep = ways.lap_one(z0, k, lay, way, S=S, n=SLOTS)
        elif kind == 'nested_bundles':
            self.tpl, self.H, self.deep = ways.nested_bundles(z0, k, lay, way, nd, nh, S=S, zones=zones)
        elif kind == 'nested_planes':
            self.tpl, self.H, self.deep = ways.nested_planes(z0, k, lay, way, S=S, forward=forward)
        elif kind == 'band':                                    # lap turns, the sides in the face, the end runs in a band H high from z0, shared over the given depths
            n = SLOTS // len(depths); self.layers = len(depths); self.tpl, self.H, self.deep = [(S, ways.route(z0 + (i + 0.5) / n * H, d)) for d in depths for i in range(n)], H, max(depths)
        elif kind == 'flat':
            self.tpl, self.H, self.deep = [(S, ways.route(1.0, 0.0))], 0.0, 0.0
        elif kind == 'old':
            self.tpl, self.H, self.deep = [(S, ways.route(0.5 + (i + 0.5) / SLOTS, 1.0)) for i in range(SLOTS)], 1.0, 1.0
        else:
            raise ValueError(kind)
        self.nested = kind.startswith('nested')
        self.share = w.FAC * float(np.mean([ways.k_turn(t) for t in self.tpl])) / w.F_BOOK if kind != 'old' else None
        self.turn_m = float(np.mean([ways.length(t) for t in self.tpl]))

    def turn(self, j):
        """(where it starts along the track, its template, the phase of its current) of turn j."""
        if self.nested:
            c, i = divmod(j, N); t = self.tpl[(c % (len(self.tpl) // N)) * N + i]; x0 = (c * N + i) * DX; xm = (c * N + (N - 1) / 2.0) * DX      # the coil's sides lie about xm
            return x0, t, math.pi * (xm + 1.0) / TAU                               # one phase for the coil: the middle of its first sides plus half a belt
        x0 = j * DX
        if self.kind == 'lap_two':
            s = j % SLOTS; t = self.tpl[(s % 2) * (SLOTS // 2) + s // 2]
        elif self.kind == 'band':
            s = j % SLOTS; t = self.tpl[(s % self.layers) * (SLOTS // self.layers) + s // self.layers]
        elif self.kind in ('lap_one', 'old'):
            t = self.tpl[j % SLOTS]
        else:
            t = self.tpl[0]
        return x0, t, math.pi * (math.floor(x0 / 2.0) * 2.0 + 1.0) / TAU                  # the middle of its 2 m belt, as round 53

    def pieces(self, j):
        """The closed turn j as straight pieces: start points, end points, and the kind of each ('side' up or down the wall, 'jog' back or forward, 'end' along the track)."""
        x0, t, ph = self.turn(j); p = np.array(ways.path(t), float); p[:, 0] += x0; A = p; B = np.roll(p, -1, axis=0); d = B - A
        kind = ['end' if abs(q[0]) > 1e-9 else ('jog' if abs(q[1]) > 1e-9 else 'side') for q in d]
        return A, B, kind, ph


def filaments(W, span=36.0):
    """Every turn within span of x = 0: all pieces, with the turn and the phase each belongs to."""
    jm = int(span / DX); A, B, J, PH = [], [], [], []
    for j in range(-jm, jm + 1):
        a, b, kd, ph = W.pieces(j); A.append(a); B.append(b); J += [j] * len(a); PH += [ph] * len(a)
    return np.concatenate(A), np.concatenate(B), np.array(J), np.array(PH)


def places(W, loops, n_side=6, n_end=10):
    """Places on the upper half of the first side and on the upper end run of the given turns (the rest of a turn is the same by symmetry, to the phase):
    for each the piece it lies on, its length share, and the two directions of its tape: u through the faces, w across the width."""
    out = []
    for j in loops:
        A, B, kd, ph = W.pieces(j); x0 = W.turn(j)[0]
        for k in range(len(A)):
            a, b = A[k], B[k]; L = float(np.linalg.norm(b - a)); mid = 0.5 * (a + b)
            if kd[k] == 'side' and abs(a[0] - x0) < 1e-9 and max(a[2], b[2]) > 1e-9:
                lo, hi = max(min(a[2], b[2]), 0.0), max(a[2], b[2]); n = max(1, int(round(n_side * (hi - lo) / 1.0)))
                for q in range(n):
                    z = lo + (q + 0.5) / n * (hi - lo); out.append(dict(loop=j, k=k, kind='side', P=np.array([a[0], a[1], z]), L=(hi - lo) / n, u=np.array([1.0, 0, 0]), w=np.array([0, 1.0, 0]), dist=min(z - lo, hi - z) if hi - lo > 0.3 else 0.2, ph=ph))
            elif kd[k] == 'jog' and abs(a[0] - x0) < 1e-9 and mid[2] > 0:
                out.append(dict(loop=j, k=k, kind='jog', P=mid, L=L, u=np.array([1.0, 0, 0]), w=np.array([0, 0, 1.0]), dist=0.0, ph=ph))
            elif kd[k] == 'end' and mid[2] > 0:
                for q in range(n_end):
                    f = (q + 0.5) / n_end; up = W.way == 'upright'
                    out.append(dict(loop=j, k=k, kind='end', P=a + f * (b - a), L=L / n_end, u=np.array([0, 1.0, 0]) if up else np.array([0, 0, 1.0]), w=np.array([0, 0, 1.0]) if up else np.array([0, 1.0, 0]), dist=min(f, 1 - f) * L, ph=ph))
    return out


def fields(W, pts, span=36.0):
    """Adds to each place the field for an ampere in the stator's turns (su, sw) and for an ampere-turn in a pole of the sled (fu, fw), as complex amplitudes against
    the turn's own current; and returns the sled's phase `rot` for a load angle of 60 degrees with the stator's field against the sled's (as round 53 and lsm_simulation.py)."""
    A, B, J, PH = filaments(W, span); P = np.array([p['P'] for p in pts]); Bst = np.zeros((len(pts), 3), complex); first = np.searchsorted(J, [p['loop'] for p in pts])
    for lo in range(0, len(A), 2000):
        b = rb.seg_b(P, A[lo:lo + 2000], B[lo:lo + 2000])
        for i, p in enumerate(pts):
            own = first[i] + p['k'] - lo
            if 0 <= own < b.shape[1]:
                b[i, own] = 0.0                              # the piece the place lies on: the stack's own field, which the run of the stack makes
        Bst += np.einsum('ijk,j->ik', b, np.exp(-1j * PH[lo:lo + 2000]))
    F = w.sled_field(P)
    for i, p in enumerate(pts):
        t = np.exp(-1j * p['ph']); p.update(su=complex(Bst[i] @ p['u'] / t), sw=complex(Bst[i] @ p['w'] / t), fu=complex(F[i] @ p['u'] / t), fw=complex(F[i] @ p['w'] / t))
    act = [p for p in pts if p['kind'] == 'side' and p['P'][2] < 0.8 and abs(p['P'][1]) < 0.2]
    face = np.mean([p['fw'] for p in act]); own = np.mean([p['sw'] for p in act]); best = None
    for dlt in (math.pi / 6, -math.pi / 6):
        for fl in (0.0, math.pi):
            rot = np.exp(1j * (dlt + fl - np.angle(face))); tot = abs(face * rot * rb.AT_POLE + own * rb.I_PK)
            if best is None or tot < best[0]:
                best = (tot, rot)
    return best[1], dict(face_own=abs(own) * rb.I_PK, face_sled=abs(face) * rb.AT_POLE, face_sum=best[0])


def state(p, rot, s, Ix=1.0):
    """The outside field at a place at the launch's state s (1 up to the corner speed, corner / v above it), the coil's current Ix times 2,088 A at s = 1."""
    I = rb.I_PK * Ix * s ** (1 - rb.ALPHA); Nn = rb.AT_POLE * s ** rb.ALPHA; bu = p['su'] * I + p['fu'] * rot * Nn; bw = p['sw'] * I + p['fw'] * rot * Nn
    return dict(I=I, Bu=(abs(bu), -float(np.angle(bu))), Bw=(abs(bw), -float(np.angle(bw))))


# ---------------------------------------------------------------------------------------------------------------------- inductance (G3)
def _cutseg(A, B, h):
    P, D = [], []
    for a, b in zip(A, B):
        L = np.linalg.norm(b - a); n = max(1, int(math.ceil(L / h))); t = (np.arange(n) + 0.5) / n; P.append(a + (b - a) * t[:, None]); D.append(np.tile((b - a) / n, (n, 1)))
    return np.concatenate(P), np.concatenate(D)


def _neumann(P1, D1, P2, D2):
    tot = 0.0
    for i in range(0, len(P1), 200):
        rr = np.linalg.norm(P1[i:i + 200, None] - P2[None], axis=2); tot += float((np.einsum('ik,jk->ij', D1[i:i + 200], D2) / rr).sum())
    return 1e-7 * tot


def _G(t, d):
    return t * np.arcsinh(t / d) - np.sqrt(t * t + d * d)


def m_parallel(a1, b1, a2, b2, d):
    """H: Neumann's integral for two straight parallel filaments, the first from a1 to b1 and the second from a2 to b2 along the same axis, d apart (closed form)."""
    return 1e-7 * (_G(b1 - a2, d) - _G(a1 - a2, d) - _G(b1 - b2, d) + _G(a1 - b2, d))


def self_segment(l, g):
    """H: a straight piece l long whose section has the geometric mean distance g from itself."""
    return 2e-7 * l * (np.log(2 * l / g) - 1 + g / l)


def cyclic_inductance(W, gmd=None, span=36.0, j0=0):
    """H: the flux through turn j0 for an ampere in every turn with its phase, times the 17 turns of a coil (G3).  Every piece of every turn runs along x, y or z, so
    Neumann's integral is a sum of closed forms for parallel filaments.  A piece with itself: ln(2 l / g) - 1 + g / l, g the geometric mean distance of the stacks' section."""
    cu, cw = w.channel(W.k, W.lay); gmd = gmd or 0.2235 * ((cu - 2 * w.GAP) + w.W_TAPE); A0, B0, kd0, ph0 = W.pieces(j0); A, B, J, PH = filaments(W, span); tot = 0.0; own = 0.0
    for ax in range(3):
        o = [q for q in range(3) if q != ax]; m0 = np.abs((B0 - A0)[:, ax]) > 1e-9; m1 = np.abs((B - A)[:, ax]) > 1e-9
        if not m0.any():
            continue
        a1, b1 = A0[m0][:, ax][:, None], B0[m0][:, ax][:, None]; a2, b2 = A[m1][:, ax][None], B[m1][:, ax][None]
        d = np.hypot(A0[m0][:, o[0]][:, None] - A[m1][:, o[0]][None], A0[m0][:, o[1]][:, None] - A[m1][:, o[1]][None]); same = d < 1e-9
        M = m_parallel(a1, b1, a2, b2, np.where(same, gmd, d)); L1 = np.abs(b1 - a1); own_seg = same & (J[m1][None] == j0) & (np.abs(a1 - a2) < 1e-9) & (np.abs(b1 - b2) < 1e-9)
        M = np.where(own_seg, self_segment(L1, gmd) * np.ones_like(M), M); wgt = np.cos(PH[m1] - ph0)[None]
        tot += float((M * wgt).sum()); own += float(M[:, J[m1] == j0].sum())
    return N * tot, N * own


def grover_rectangle(a, b, g):
    """H: a one-turn rectangle a by b of a thin conductor with the geometric mean distance g (Grover 1946; the form round 11 checks against)."""
    d = math.hypot(a, b); return 4e-7 * (a * math.log(2 * a / g) + b * math.log(2 * b / g) + 2 * d - a * math.asinh(a / b) - b * math.asinh(b / a) - 2 * (a + b) + 2 * g)


if __name__ == '__main__':
    log = w.Log('G_checks.txt')
    log('Checks of the winding in three dimensions (G1 to G3).')
    g = 0.0035; tot = cyclic_inductance(Winding3('flat'), gmd=g, span=0.0)[0] / N
    log('   one rectangle 6 m by 2 m, geometric mean distance 3.5 mm: the sum of closed forms %.4f uH, Grover\'s formula for a rectangle %.4f uH' % (tot * 1e6, grover_rectangle(6.0, 2.0, g) * 1e6))
    P1, D1 = _cutseg(np.array([[0, 0, 0.0]]), np.array([[6.0, 0, 0]]), 0.002); P2, D2 = _cutseg(np.array([[1.0, 0.03, 0.0]]), np.array([[5.5, 0.03, 0]]), 0.002)
    log('   two parallel filaments 30 mm apart, 6 m and 4.5 m long: closed form %.5f uH, Neumann\'s integral in 2 mm pieces %.5f uH' % (float(m_parallel(0.0, 6.0, 1.0, 5.5, 0.03)) * 1e6, _neumann(P1, D1, P2, D2) * 1e6))
    W = Winding3('old'); Lc, Ls = cyclic_inductance(W); log('   rounds 11 to 53 (end runs 1 m back in a band 1 m high, the sides going on up the face): coil inductance %.3f mH, of which the coil\'s own turn %.3f mH.' % (Lc * 1e3, Ls * 1e3))
    log('      lsm_config.py has %.3f mH, which rounds 11 and 12 worked out for flat coils 6 m by 2 m with all 17 end runs of a coil within 20 mm of one another.' % (rb.r48.TAB['L_coil_cyclic'] * 1e3))
    pts = places(W, [int(round(x / DX)) for x in np.linspace(0.05, 1.95, 5)]); rot, f = fields(W, pts)
    log('      through the face at the sides: the winding\'s own %.4f T (round 53: 0.0341 T with straight legs)' % f['face_own'])
    log.close()


# ---------------------------------------------------------------------------------------------------------------------- the leading windings (A3's rows)
LEAD = (('L1', '1xu', 'lap turns, end runs upright in two layers: one in the face, one behind the sides\' upper ends'),
        ('L2', '2xu', 'nested coils, sides in the face, end runs upright in tight bundles: three in front, three behind'),
        ('L3', '3l', 'whole flat coils, nested, in six planes one behind another, tape level in the end runs (no twist)'))
_A3 = {}


def lead(code, k=4, lay=9.0, S=TAU):
    """The leading winding L1, L2 or L3 (the rows of A3.json) for stacks of k x lay tapes and coils S long as a mean; the bundle is put where it gives the most thrust."""
    if 'rows' not in _A3:
        _A3['rows'] = {r['code']: r for r in w.jload('A3.json')['rows']}
    row = _A3['rows'][dict((a, b) for a, b, c in LEAD)[code]]; sp = row['spec']; way = row['way']; same = (k, lay, S) == (4, 9.0, TAU)
    if sp[0] == 'lap_two':
        z0 = sp[1] if same else ways.best(lambda z: ways.lap_two(z, k, lay, way, S=S)); W = Winding3('lap_two', z0, k, lay, way, S=S)
    elif sp[0] == 'nested_bundles':
        nd, nh, zones = int(sp[2]), int(sp[3]), int(sp[4]); z0 = sp[1] if same else ways.best(lambda z: ways.nested_bundles(z, k, lay, way, nd, nh, S=S, zones=zones)); W = Winding3('nested_bundles', z0, k, lay, way, nd, nh, zones, S=S)
    else:
        z0 = sp[1] if same else ways.best(lambda z: ways.nested_planes(z, k, lay, way, S=S, forward=bool(sp[2]))); W = Winding3('nested_planes', z0, k, lay, way, forward=bool(sp[2]), S=S)
    W.code, W.z0, W.text = code, z0, dict((a, c) for a, b, c in LEAD)[code]; zt = [t[1][-1][1] for t in W.tpl]; W.face = 2 * (max(zt) + (w.channel(k, lay)[1] if way == 'upright' else w.channel(k, lay)[0]) / 2); W.zlo, W.zhi = min(zt), max(zt)
    return W
