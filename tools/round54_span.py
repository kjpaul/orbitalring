#!/usr/bin/env python3
"""
Round 54, Part C: the LSM's stator with coils that span 5 m of their 6 m pole.
Book: Orbital Ring Engineering, Volume III: Sections 9.10, 9.11, Table 9.5 (a study; no default is changed, the book is not edited).
Run: python tools/round54_span.py [part ...]     parts: MOTOR HEAT RIPPLE (default: all, in that order)

Report: docs/round54_lsm_stator_cooling_inverters_and_coil_span_2026-12.md.  Formulas: docs/round54_derivations_2026-12.md (C1 to C5).

The winding in three dimensions is round 53's (tools/round53_bar.py: every turn within 36 m as straight pieces, the sled's poles sliding
past), with the distance between a turn's two sides made free.  Round 53's functions read the winding through stator_loops(); it is
replaced for the calls and put back.
"""
import os as _os, sys as _sys
ROOT = _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))
_sys.path.insert(0, ROOT); _sys.path.insert(0, _os.path.join(ROOT, 'tools'))
import contextlib
import json
import math
import os
import sys
import time

import numpy as np

import round53_bar as rb
import round53_fieldcoils as fc
from round54_cooling import GAP, SG, TT, Log, jload, jsave, r48

MU0 = rb.MU0
TAU = rb.TAU
SPANS = (6.0, 5.0)
SIN60 = math.sin(math.pi / 3)


def loops_of(S):
    def stator_loops(span=36.0):
        """Round 53's stator_loops with a turn's second side S from its first; the end runs are S long and S / dx of them lie side by side."""
        dx = 1.0 / rb.LOOPS_M; n_band = int(round(S / dx)); J = np.arange(-int(span / dx), int(span / dx) + 1); segs, ph = [], []
        for j in J:
            x0 = j * dx; z = rb.band_z(j, n_band); x1 = x0 + S
            p = [(x0, 0, -1), (x0, 0, 1), (x0, rb.DEPTH, z), (x1, rb.DEPTH, z), (x1, 0, 1), (x1, 0, -1), (x1, rb.DEPTH, -z), (x0, rb.DEPTH, -z)]
            segs.append([(p[k], p[(k + 1) % 8]) for k in range(8)]); ph.append(math.pi * (math.floor(x0 / 2.0) * 2.0 + 1.0) / TAU)
        return J, np.array(segs, float), np.array(ph), dx, n_band
    return stator_loops


@contextlib.contextmanager
def span(S):
    keep, w = rb.stator_loops, dict(rb._W3)
    rb.stator_loops = loops_of(S); rb._W3.clear()
    try:
        yield
    finally:
        rb.stator_loops = keep; rb._W3.clear(); rb._W3.update(w)


# ----------------------------------------------------------------------------------------------------------------------
# A SECOND METHOD for the force: the flux of the sled's poles through one turn by Neumann's double line integral (C2).  No field is
# worked out and nothing of round 53's is used.  The force on a turn for an ampere in each is k times the flux's swing.
# ----------------------------------------------------------------------------------------------------------------------
def _cut(p, h):
    P, D = [], []
    for i in range(len(p)):
        a, b = np.array(p[i], float), np.array(p[(i + 1) % len(p)], float); n = max(2, int(math.ceil(np.linalg.norm(b - a) / h))); t = (np.arange(n) + 0.5) / n; P.append(a + (b - a) * t[:, None]); D.append(np.tile((b - a) / n, (n, 1)))
    return np.concatenate(P), np.concatenate(D)


_SL = {}


def linked(p, h=0.07):
    """The swing of the flux (Wb for an ampere-turn in a pole) that the sled's 13 nested loops a pole put through the closed path p as they slide past."""
    if h not in _SL:
        P, D = [], []
        for pole in range(-7, 8):
            for j in range(1, 14):
                a = TAU / math.pi * math.acos(1 - (j - 0.5) / 13); z = 0.9 + 0.2 * (j - 0.5) / 13; x, d = _cut([(pole * TAU - a, -0.1, -z), (pole * TAU + a, -0.1, -z), (pole * TAU + a, -0.1, z), (pole * TAU - a, -0.1, z)], h); P.append(x); D.append(d * (1 if pole % 2 == 0 else -1) / 13)
        _SL[h] = (np.concatenate(P), np.concatenate(D))
    Q, E = _SL[h]; P, D = _cut(p, h); out = []
    for x0 in np.arange(8) / 8 * 12 - 3.0:
        X = P + np.array([x0, 0, 0]); tot = 0.0
        for i in range(0, len(X), 200):
            rr = np.linalg.norm(X[i:i + 200, None] - Q[None], axis=2); tot += float((np.einsum('ik,jk->ij', D[i:i + 200], E) / rr).sum())
        out.append(MU0 / 4 / math.pi * tot)
    return float(abs(np.fft.rfft(out)[1]) / len(out) * 2)


def path(S, z, depth):
    """One turn: its active sides 2 m high in the stator's face, its end runs at the heights +-z, `depth` behind the face."""
    if depth == 0.0 and z == 1.0:
        return [(0, 0, -1), (0, 0, 1), (S, 0, 1), (S, 0, -1)]
    return [(0, 0, -1), (0, 0, 1), (0, depth, z), (S, depth, z), (S, 0, 1), (S, 0, -1), (S, depth, -z), (0, depth, -z)]


_M = {}


def motor(S):
    """The winding with the span S: the field along its turns (SIM), the force of the sled's field on the turns' current, the back-EMF, and the voltage of the turns' own field."""
    if S in _M:
        return _M[S]
    with span(S):
        W = dict(rb.winding3d()); pts = W['pts']
    L = np.array([p['L'] for p in pts]); n_t = len({p['loop'] for p in pts})
    # the part of the field that crosses a turn's path against x (C1): force along the track on a meter for an ampere is (t x B) . x
    sg = np.array([-(1.0 if p['t'][2] > 0 else -1.0) if p['kind'] == 'act' else (-1.0 if p['kind'] == 'leg' else 0.0) for p in pts])
    f = np.array([p['fw'] for p in pts]); s = np.array([p['sw'] for p in pts])
    G = complex((sg * f * L).sum()) / n_t                     # for one ampere in the sled's unit loop and one in the turn, N, as a phasor against the turn's current
    own = complex((sg * s * L).sum()) / n_t                   # the same for the winding's own field, an ampere in the stator: moving it past the turn would be its own EMF
    # the sled's phase: the thrust at sin 60 degrees of its most, its field against the stator's (as lsm_simulation.py's voltage has it)
    if S == 6.0:
        sgn = 1.0 if abs(np.angle(W['rot'] * G / np.exp(1j * math.pi / 6))) < abs(np.angle(W['rot'] * G / np.exp(-1j * math.pi / 6))) else -1.0      # round 53's choice: its field against the stator's
        if (W['rot'] * G).real < 0:
            sgn = 1.0 if abs(np.angle(-W['rot'] * G / np.exp(1j * math.pi / 6))) < abs(np.angle(-W['rot'] * G / np.exp(-1j * math.pi / 6))) else -1.0
        _M['sgn'] = (sgn, 1.0 if (W['rot'] * G).real > 0 else -1.0)
    else:
        motor(6.0)
    sgn, way = _M['sgn']
    W.update(S=S, L=L, n_t=n_t, G=G, own=own, rot2=way * np.exp(1j * (sgn * math.pi / 6 - np.angle(G))), turn=float(L.sum() / n_t), thrust=0.5 * abs(G) * SIN60 * rb.AT_POLE * rb.I_PK * rb.LOOPS_M * 2)       # N on a meter of track, both sides
    _M[S] = W
    return W


def freq(S, v=30e3):
    """The frequency of the voltage that the passing sled puts into one turn, read from the flux through the turn's two active sides as the sled slides past (SIM)."""
    A, B, cur = rb.sled_segments(); nt = 288; X = 48.0; zs = (np.arange(8) + 0.5) / 4 - 1.0; e = np.zeros(nt); P = np.array([(x, 0.0, z) for x in (0.0, S) for z in zs])
    for i in range(nt):
        Q = P.copy(); Q[:, 0] = (Q[:, 0] - X * i / nt + TAU) % (2 * TAU) - TAU; b = np.einsum('ijk,j->ik', rb.seg_b(Q, A, B), cur)[:, 1]; e[i] = (b[:8].sum() - b[8:].sum()) * 0.25 * v * rb.AT_POLE
    F = np.abs(np.fft.rfft(e)) * 2 / nt; k = int(np.argmax(F)); return k * v / X, float(F[k]), [float(x) for x in F[[4, 12, 20, 28]]]


def part_motor():
    log = Log('C1_motor_with_a_5_m_span.txt'); out = {}
    log('Part C item 1.  The stator with coils that span 6 m (as now) and 5 m, the sled\'s poles 6 m apart in both (SIM: round 53\'s winding in three dimensions).')
    for S in SPANS:
        W = motor(S); f, e1, hs = freq(S); out['%g' % S] = dict(G=abs(W['G']), own=abs(W['own']), turn=W['turn'], thrust=W['thrust'], f=f, e1=e1, n_band=W['n_band'], harm=hs)
        log('   span %.0f m: thrust %.2f kN on a meter of track, both sides, at 2,088 A and 60 degrees (%.1f MN on 9,750 m; lsm_simulation.py has %.1f); a turn is %.2f m long; %d end runs lie side by side in a band, %.1f mm apart' % (
            S, W['thrust'] / 1e3, W['thrust'] * 9750 / 1e6, r48.TAB['F_design'] / 1e6, W['turn'], W['n_band'], 1e3 / W['n_band']))
        log('        the voltage that the passing sled puts in a turn at 30 km/s turns over at %.0f Hz, %.1f kV at its first wave (third, fifth, seventh: %.2f, %.2f, %.2f kV)' % (f, hs[0] / 1e3, *[x / 1e3 for x in hs[1:]]))
    log('   THE THRUST IS NOT THE BOOK\'S.  Seen piece by piece (N for an ampere in the turn and an ampere-turn in a pole): the two active sides push with %.3e, and the four legs that take the turn back to its end bands push the other way with %.3e.' % tuple(abs(sum((-(1.0 if p['t'][2] > 0 else -1.0) if k == 'act' else -1.0) * p['fw'] * p['L'] for p in motor(6.0)['pts'] if p['kind'] == k)) / motor(6.0)['n_t'] for k in ('act', 'leg')))
    zs = (np.arange(8) + 0.5) / 8 + 0.5; kk = math.pi / TAU; F = {}; fac = 0.5 * SIN60 * rb.AT_POLE * rb.I_PK * 2 * rb.LOOPS_M * 9750 * (3 / math.pi)
    log('   A SECOND METHOD (the flux through a turn by Neumann\'s integral, no field and no code in common).  Force for an ampere and an ampere-turn, N; and the thrust on 9,750 m:')
    for nm, S, z, dep in (('flat in the face, 6 m', 6.0, (1.0,), 0.0), ('flat in the face, 5 m', 5.0, (1.0,), 0.0), ('end runs 1 m behind the face, 0.5 to 1.5 m up (the winding of rounds 11 to 53), 6 m', 6.0, zs, 1.0), ('the same, 5 m', 5.0, zs, 1.0), ('end runs 0.5 m behind, 6 m', 6.0, zs, 0.5), ('end runs 0.25 m behind, 6 m', 6.0, zs, 0.25),
                          ('end runs 1 m behind, 1 to 2 m up, 6 m', 6.0, zs + 0.5, 1.0), ('end runs 0.1 m behind, 1 to 2 m up, 6 m', 6.0, zs + 0.5, 0.1), ('end runs 0.1 m behind, 1 to 1.5 m up, 6 m', 6.0, 1.0 + (zs - 0.5) / 2, 0.1), ('end runs 0.1 m behind, 1 to 2 m up, 5 m', 5.0, zs + 0.5, 0.1)):
        F[nm] = kk * float(np.mean([linked(path(S, float(q), dep)) for q in z])); log('      %-78s %.3e   %5.1f MN   %.3f of flat' % (nm, F[nm], F[nm] * fac / 1e6, F[nm] / F['flat in the face, 6 m']))
    out['neumann'] = F; out['fac'] = fac; bk = 'end runs 1 m behind the face, 0.5 to 1.5 m up (the winding of rounds 11 to 53), 6 m'; kp = F['the same, 5 m'] / F[bk]; out['kp'] = kp; out['kL'] = math.sin(math.radians(75)) ** 2; out['short'] = F[bk] / F['flat in the face, 6 m']
    log('      (lsm_simulation.py has 83.3 MN, which is the flat turn\'s: its formula counts the active sides alone.)'); a, b = out['6'], out['5']
    log('   THE FREQUENCY DOES NOT RISE.  It is the speed over two pole pitches of the SLED, 30,000 / 12 = 2,500 Hz, and the sled\'s poles stay 6 m apart.  The span only sets how much of a pole\'s flux a coil catches.')
    log('   The same current gives %.4f of the thrust (formula sin 75 degrees = %.4f).  For the same thrust: %.0f A in place of 2,088 A, %.1f%% more.  The turn is %.2f m in place of %.2f.' % (kp, math.sin(math.radians(75)), 2088 / kp, 100 * (1 / kp - 1), b['turn'], a['turn']))
    log('   The winding\'s own field in its own turns is taken as sin^2 75 degrees = %.4f of the 6 m coil\'s (FORMULA).' % out['kL'])
    import lsm_config as cfg, lsm_physics as phys
    log('   THE VOLTAGE for the same thrust, kV at the peak (the back-EMF by the thrust\'s factor, the coil\'s own by its field\'s; phasors as lsm_simulation.py):'); out['volts'] = []
    for v in (5e3, 10e3, 20e3, 30e3):
        s = min(1.0, 5e3 / v); B = 0.1 * s ** 0.4; I = cfg.I_PEAK * s ** 0.6; E = phys.calc_EMF(cfg.N_STATOR, v, B, cfg.W_COIL, cfg.K_W); X = 2 * math.pi * v / 12 * cfg.L_COIL * I; va = phys.calc_coil_voltage(E, X, math.pi / 3); vb = phys.calc_coil_voltage(E * kp, X * out['kL'] / kp, math.pi / 3); out['volts'].append([v, va, vb, I, I / kp])
        log('      %5.0f km/s: 6 m %.1f kV at %.0f A, 5 m %.1f kV at %.0f A; volt-amperes %.2f and %.2f MVA' % (v / 1e3, va / 1e3, I, vb / 1e3, I / kp, va * I / 2e6, vb * I / kp / 2e6))
    jsave(out, 'C1.json'); log.close()


def state(W, p, s, Ix):
    """Round 53's turned(state_at()) for this winding: the field at a place at the launch's state s, the current Ix times round 53's."""
    I = rb.I_PK * Ix * s ** (1 - rb.ALPHA); N = rb.AT_POLE * s ** rb.ALPHA; bu = p['su'] * I + p['fu'] * W['rot2'] * N; bw = p['sw'] * I + p['fw'] * W['rot2'] * N
    if p['kind'] == 'end':
        bu, bw = bw, bu
    return dict(I=I, Bu=(abs(bu), -np.angle(bu)), Bw=(abs(bw), -np.angle(bw)))


def part_heat():
    log = Log('C2_heat_and_tape.txt'); out = {}; kp = jload('C1.json')['kp']; done = os.path.join(os.path.dirname(log.f.name), 'C2.json')
    log('Part C item 1, the winding (SIM: the tape in the critical state in this winding\'s own field, four stacks, on edge all round, Theva AP at 70 K).  "Same thrust": the 5 m coil with its %.1f%% more current.' % (100 * (1 / kp - 1)))
    log('   %-34s | %6s %7s | %8s | %9s %9s | %8s %8s %8s | %9s %9s' % ('', 'tapes', 'kg/m', 'share', 'J/m mean', 'worst', 'active', 'end runs', 'legs', 'kJ/m ring', 'MJ a site')); out['rows'] = {}
    for nm, S, lay, Ix in (('6 m', 6.0, 8.5, 1.0), ('5 m, same thrust, same tape', 5.0, 8.5, 1 / kp), ('5 m, same thrust, 9 tapes a stack', 5.0, 9.0, 1 / kp)):
        W = motor(S); pts = W['pts']; L = W['L']; sel = list(range(0, len(pts), 4)); Ls = L[sel]; Sp = rb.Split(4, lay, GAP); qs = []
        for s in SG:
            q = np.array([Sp.heat(state(W, pts[i], s, Ix), 'theva_ap', 70.0)[0] for i in sel]); qs.append(float((q * Ls).sum() / Ls.sum()))
            if s == 1.0:
                inner = np.array([pts[i]['dist'] > 0.15 for i in sel]); worst = float(np.where(inner, q, 0).max()); by = {r: float(sum(q[j] * Ls[j] for j, i in enumerate(sel) if pts[i]['kind'] == r) / sum(Ls[j] for j, i in enumerate(sel) if pts[i]['kind'] == r)) for r in rb.REGS}
        sh = max(Sp.share(state(W, pts[i], 1.0, Ix), 'theva_ap', 70.0)[0] for i in sel if pts[i]['dist'] > 0.15); e, site, jm = rb.launch_sum(list(SG), [x * rb.LOOPS_M * W['turn'] for x in qs]); kg = 4 * lay / 30 * r48.TAB['tape_kg_per_m_ring'] * W['turn'] / motor(6.0)['turn']
        out['rows'][nm] = dict(S=S, lay=lay, Ix=Ix, share=sh, q=qs, worst=worst, by=by, jm=jm, site=site, kg=kg, turn=W['turn']); log('   %-34s | %6.0f %7.1f | %8.3f | %9.3f %9.3f | %8.3f %8.3f %8.3f | %9.1f %9.1f' % (nm, 4 * lay, kg, sh, qs[0], worst, by['act'], by['end'], by['leg'], jm / 1e3, site)); jsave(out, 'C2.json')
    r = out['rows']; a, b = r['6 m'], r['5 m, same thrust, same tape']; need = 34.0 * b['share'] / a['share']; out['tapes_same_share'] = need
    log('   For the same share of its limit as the 6 m coil the 5 m coil needs about %.1f tapes in a turn in place of 34, and its turns are %.1f%% shorter: %.1f kg on a meter of ring in place of %.1f.' % (need, 100 * (1 - b['turn'] / a['turn']), b['kg'] * need / 34, a['kg']))
    jsave(out, 'C2.json'); log.close()


def part_ripple():
    log = Log('C3_the_ripple_on_the_sled.txt'); out = {}; mats = rb.jload('materials.json'); L = r48.all_launches()['design44']; kp = jload('C1.json')['kp']
    log('Part C item 2.  The ripple that the sled sees, and the heat in its warm aluminum plate (SIM).  The stator\'s field from every turn within 30 m, at a plate that rides with the sled 60 mm in front of the stator\'s face, over 12 m of travel.')
    log('   The plate as a thin sheet: its currents are worked out wave by wave from the whole map of the field through it (48 places along 12 m, 24 up its 2.2 m), for every multiple of the supply\'s frequency up to 24 (C4).')
    rho = 4.2e-8; y = -0.06; nx, nz, nt = 48, 24, 96; H = 2.2; xs = np.arange(nx) / nx * 2 * TAU; zs = (np.arange(nz) + 0.5) / nz * H - H / 2; P0 = np.array([(x, y, z) for x in xs for z in zs]); maps = {}
    path = os.path.join(os.path.dirname(log.f.name), 'C3_maps.npz')
    if os.path.exists(path):
        maps = {k: v for k, v in np.load(path).items()}
    for S in SPANS:
        if '%g' % S in maps:
            continue
        J, Sg, ph, dx, nb = loops_of(S)(span=30.0); f = np.zeros((nt, nx * nz)); t0 = time.time()
        for it in range(nt):
            th = 2 * math.pi * it / nt; cur = np.cos(th - ph); P = P0 + np.array([2 * TAU * it / nt, 0, 0]); P[:, 0] = P[:, 0] % (2 * TAU)
            for lo in range(0, len(J), 48):
                s = Sg[lo:lo + 48]; b = rb.seg_b(P, s[:, :, 0].reshape(-1, 3), s[:, :, 1].reshape(-1, 3))[:, :, 1].reshape(len(P), -1, 8).sum(axis=2); f[it] += b @ cur[lo:lo + 48]
        maps['%g' % S] = f.reshape(nt, nx, nz); print('   [map for %g m in %.0f s]' % (S, time.time() - t0), flush=True)
    np.savez_compressed(path, **maps)
    # the sheet, wave by wave: B_y through it of the wave number k drives a stream function; the sheet's own field adds -mu0 k psi / 2 (C4)
    kx = 2 * math.pi * np.fft.fftfreq(nx, 2 * TAU / nx); pad = 4; kz = 2 * math.pi * np.fft.fftfreq(nz * pad, H / nz); K = np.hypot(kx[:, None], kz[None, :])

    def heat(S, Ix, G, f1):
        """W on a square meter of plate (mean over it) at the current Ix x 2,088 A and the supply's frequency f1; and the share of the ripple that gets through."""
        F = np.fft.fft(maps['%g' % S] * rb.I_PK * Ix, axis=0) / nt; tot = 0.0; by = {}
        for n in range(1, 25):
            B = np.concatenate([F[n] * 2, np.zeros((nx, nz * (pad - 1)))], axis=1); b = np.fft.fft2(B) / (nx * nz); w = 2 * math.pi * n * f1
            with np.errstate(divide='ignore', invalid='ignore'):
                psi = np.where(K > 0, 1j * w * b / (K ** 2 / G + 1j * w * MU0 * K / 2), 0.0)       # stream function of the sheet's current
            p = 0.5 * (K ** 2 * np.abs(psi) ** 2).sum() / G / pad; tot += p; by[n] = p
        return tot, by
    out['ripple'] = {}
    for S in SPANS:
        F = np.abs(np.fft.fft(maps['%g' % S] * rb.I_PK, axis=0)) / nt * 2; row = {n: float(np.sqrt((F[n] ** 2).mean())) for n in (6, 12, 18, 24)}; rest = float(np.sqrt((F[[n for n in range(1, 25) if n not in (6, 12, 18, 24)]] ** 2).mean(axis=(1, 2)).sum())); out['ripple']['%g' % S] = dict(row, rest=rest)
        log('   span %.0f m: through the plate, mean over it, at full current: 6 times the supply\'s frequency %.2f mT, 12 times %.2f, 18 times %.2f, 24 times %.2f, all others %.2f' % (S, *[row[n] * 1e3 for n in (6, 12, 18, 24)], rest * 1e3))
    a, b = out['ripple']['6'], out['ripple']['5']; log('      the part at 6 times falls to %.2f (formula sin 375 degrees = %.2f for the fifth and the seventh alone)' % (b[6] / a[6], abs(math.sin(math.radians(375)))))
    log('   THE PLATE, aluminum 6061 warm (%.1e ohm m [round 53\'s lookup M8 for 6061 at room temperature]), both sides, 2.2 m high:' % rho); out['plate'] = {}
    log('   %-28s %6s | %10s %10s %10s | %12s | %10s %9s | %9s' % ('', 'mm', '0.5 km/s', '5 km/s', '30 km/s', 'launch, GJ', 'K, even', 'kg/m', 'cold side'))
    for S, Ix in ((6.0, 1.0), (5.0, 1 / kp)):
        for tmm in (3.0, 2.0, 1.0, 0.5):
            G = tmm * 1e-3 / rho; c = []
            for v in (500.0, 5000.0, 30000.0):
                d = math.sqrt(rho / (math.pi * 6 * v / 12 * MU0)); Ge = min(tmm * 1e-3, d) / rho; c.append(heat(S, Ix * min(1.0, 5000.0 / v) ** 0.6, Ge, v / 12)[0])
            vg = np.geomspace(20.0, 30000.0, 24); pg = []
            for v in vg:
                d = math.sqrt(rho / (math.pi * 6 * v / 12 * MU0)); pg.append(heat(S, Ix * min(1.0, 5000.0 / v) ** 0.6, min(tmm * 1e-3, d) / rho, v / 12)[0])
            E = sum(float(np.trapezoid(np.interp(np.maximum(v, 20.0), vg, pg), t)) for t, v in ((L['t'], L['v']), (L['bt'], L['bv']))); tot = E * 2 * 2.2 * 10000.0
            Tm = (max(pg) / (0.8 * 5.670374e-8) + 254.0 ** 4) ** 0.25; kg = 2 * 2.2 * tmm * 1e-3 * 2700.0                 # seen by the stator's cover alone, at 254 K; 0.8 of a black body [ASSUMED]
            th = {}
            F6 = out['ripple']['%g' % S][6] * Ix; g = 2 * math.pi * 6 * 500.0 / 12 * MU0 * G / (2 * 5 * math.pi / TAU); left = F6 / math.hypot(1, g)
            out['plate']['%g|%g' % (S, tmm)] = dict(P=c, E=tot, T=Tm, kg=kg, left=left); log('   %-28s %6.1f | %6.0f W/m2 %6.0f W/m2 %6.0f W/m2 | %12.1f | %10.0f %9.1f | %6.2f mT' % ('span %.0f m%s' % (S, '' if S == 6 else ', same thrust'), tmm, *c, tot / 1e9, Tm, kg, left * 1e3))
    log('   (launch: the heaviest with its braking.  K: the plate\'s temperature if it gives its largest heat to the stator\'s cover at 254 K.  cold side: what is left of the ripple behind the plate at 500 m/s.)')
    jsave(out, 'C3.json'); log.close()


PARTS = dict(MOTOR=part_motor, HEAT=part_heat, RIPPLE=part_ripple)
if __name__ == '__main__':
    for p in [a.upper() for a in sys.argv[1:]] or list(PARTS):
        t0 = time.time(); PARTS[p](); print('part %s done in %.0f s' % (p, time.time() - t0), flush=True)
