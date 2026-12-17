#!/usr/bin/env python3
"""
Round 53, Part F: the motor's field coils on the sled, sized on measured tapes; the ripple of the stator in them; persistent or driven.
Book: Orbital Ring Engineering, Volume III: Sections 10.1 and 14.5, Tables 9.5 and 10.2 (a study; no default is changed).
Run: python tools/round53_fieldcoils.py [part ...]     parts: SIZE RIPPLE MODE (default: all, in that order)
Formulas: docs/round53_derivations_2026-12.md (F1 to F6).  Logs: runs/round53_logs/fc_*.

Each pole is 13 nested loops (round 12).  A loop is a pancake: 12 mm tape wound flat on itself, the tape's width across the
gap, its faces toward the loop's inside and outside.  The field at every part of the pack is the pack's own (a closed form for a
rectangle with even current) and that of every other loop (Biot and Savart, three dimensions), with its direction.
"""
import os as _os, sys as _sys
ROOT = _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))
_sys.path.insert(0, ROOT); _sys.path.insert(0, _os.path.join(ROOT, 'tools'))
import math
import sys
import time

import numpy as np

import round53_bar as rb
import tapes_measured as tm

MU0 = rb.MU0; TAU = rb.TAU
W12 = 0.012                        # m, the tape's width
T_PITCH = rb.PITCH                 # m for each turn of tape in the pack: the repository's soldered pitch, no copper
KG_M = 0.012 * 8e-5 * 8890.0       # kg for a meter of 12 mm tape (round 48's TAPE_G12)
KG_FACTOR = 2.0                    # coil over tape: formers and supports at one tape mass (the book's rule, Table 7.5) [ASSUMED rule]
NI = rb.AT_POLE / 13.0             # ampere-turns in a loop
AM_M = 285743.918787882            # ampere-meters on a meter of sled, one side (round 12's model)
L_ACT = 9750.0


def loops():
    n = 13
    return [(TAU / math.pi * math.acos(1.0 - (j - 0.5) / n), 0.9 + 0.2 * (j - 0.5) / n) for j in range(1, n + 1)]


def pole_filaments(span=3, skip=None):
    A, B, cur = [], [], []
    for pole in range(-span, span + 1):
        sg = 1.0 if pole % 2 == 0 else -1.0
        for j, (a, h) in enumerate(loops()):
            if skip is not None and pole == 0 and j == skip[0]:
                ks = [k for k in range(4) if k not in skip[1]]
            else:
                ks = range(4)
            p = [(pole * TAU - a, 0, -h), (pole * TAU + a, 0, -h), (pole * TAU + a, 0, h), (pole * TAU - a, 0, h)]
            for k in ks:
                A.append(p[k]); B.append(p[(k + 1) % 4]); cur.append(sg)
    return np.array(A, float), np.array(B, float), np.array(cur) * NI


def ic_ang(tape, T, bu, bw):
    """A for a cm: the lower of the two sides of the normal; beyond the measured field or angle the module says nan and this stops."""
    B = math.hypot(bu, bw); a = math.degrees(math.atan2(abs(bw), abs(bu)))
    v = [float(tm.ic_cm(tape, T, B, angle=s * a, source='measured')) for s in (1.0, -1.0)]
    v = [x for x in v if x == x]
    if not v:
        raise ValueError('outside the data: %s %.1f K %.2f T' % (tape, T, B))
    return min(v)


def worst_share(n, tape, T, full=False):
    """The share of the tape's limit at the worst place of any loop, with n tapes in a loop and 100 % of the ampere-turns."""
    nu = max(4, min(12, int(math.ceil(n))))
    b = rb.Bar(n * T_PITCH, W12, nu, 16)
    one = NI * b.area / b.area.sum()
    own_u = b.Gu @ one; own_w = b.Gw @ one                           # u: the tape's normal (in the plane of the loops); w: across the gap
    worst = (0, None); rows = []
    for j, (a, h) in enumerate(loops()):
        for nm, P, nrm, k in (('long side, middle', (0.0, 0.0, h), (0, 0, 1.0), 2), ('long side, near the end', (0.8 * a, 0.0, h), (0, 0, 1.0), 2), ('cross side, middle', (a, 0.0, 0.0), (1.0, 0, 0), 1), ('cross side, near the end', (a, 0.0, 0.8 * h), (1.0, 0, 0), 1)):
            A, B, c = pole_filaments(skip=(j, (k,)))
            f = np.einsum('ijk,j->ik', rb.seg_b(np.array([P]), A, B), c)[0]
            eu, ew = float(f @ np.array(nrm)), float(f[1])
            w_best = None
            for sg in (1.0, -1.0):                                   # the sense of the pack's own current against the outside field: both edges are seen, so take the worse
                bu = own_u * sg + eu; bw = own_w * sg + ew
                i = np.argsort(np.hypot(bu, bw))[-24:]
                lim = min(ic_ang(tape, T, bu[q], bw[q]) for q in i)
                Bm = float(np.hypot(bu, bw).max())
                if w_best is None or lim < w_best[0]:
                    w_best = (lim, Bm)
            sh = NI / n / (w_best[0] * 1.2)
            rows.append((j + 1, nm, math.hypot(eu, ew), w_best[1], sh))
            if sh > worst[0]:
                worst = (sh, rows[-1])
    return (worst, rows) if full else worst


def size(tape, T, share=0.5):
    lo, hi = 1.0, 260.0
    for _ in range(18):
        m_ = 0.5 * (lo + hi)
        try:
            s = worst_share(m_, tape, T)[0]
        except ValueError:
            s = 9.0
        if s > share:
            lo = m_
        else:
            hi = m_
    return math.ceil(hi * 2) / 2.0


def part_size():
    log = rb.Log('fc_size.txt'); out = {}
    log('The motor\'s field coils on the sled (SIM for the fields, F1; FORMULA for the count, F2).  %.0f ampere-turns in each of 13 loops of a pole, %.0f ampere-meters on a meter of' % (NI, AM_M))
    log('sled and side.  Full field, 0.10 T at the stator.  The worst place of any loop at half of its limit in the field and at the angle it sits in.')
    log('  %-13s %5s | %5s %9s %9s %9s | %9s %9s | %s' % ('tape', 'K', 'tapes', 'A in each', 'field T', 'share', 'tape kg/m', 'coils kg/m', 'worst place'))
    for tape, Ts in (('theva_ap', (20.0, 30.0, 65.0, 70.0, 77.5)), ('faraday_ybco', (20.0,)), ('superpower_hm', (20.0,)), ('scst_w12', (70.0, 77.5))):
        for T in Ts:
            t0 = time.time(); n = size(tape, T); w, rows = worst_share(n, tape, T, True)
            m = 2 * AM_M / (NI / n) * KG_M
            log('  %-13s %5.1f | %5.1f %9.0f %9.2f %9.2f | %9.1f %9.1f | loop %d, %s  (%.0f s)' % (tape, T, n, NI / n, w[1][3], w[0], m, m * KG_FACTOR, w[1][0], w[1][1], time.time() - t0))
            out['%s|%.1f' % (tape, T)] = dict(n=n, I=NI / n, B=w[1][3], share=w[0], tape_kg=m, coil_kg=m * KG_FACTOR, where=w[1][1], loop=w[1][0], pack_mm=n * T_PITCH * 1e3, rows=rows)
            rb.jsave(out, 'fc_size.json')
    # the cold surface, two ways
    per_side_len = AM_M / NI
    slab = 2 * (2 * (2.2 + 0.1) + 2 * 0.0 + 2 * 0.1 * 0) * 1.0
    cross = 26 / TAU * 2.0 * 2 * (0.04 + 0.04); long_ = 2 * 2 * (0.24 + 0.06)
    log('  the cold surface on each meter of sled, both sides (F3): one flat box on each flank, 2.2 m by 0.1 m: %.1f m2; a frame that follows the conductors' % slab)
    log('     (a duct 0.24 x 0.06 m along each edge and a duct 0.04 x 0.04 m for each of the %.1f cross sides on a meter): %.1f m2.  %.1f m of pack on a meter and side.' % (26 / TAU, 2 * (cross + long_), per_side_len))
    out['surface'] = dict(slab=slab, frame=2 * (cross + long_), pack_m=per_side_len)
    rb.jsave(out, 'fc_size.json'); log.close()


# ----------------------------------------------------------------------------------------------------------------------
def stator_at_sled(npos=96, depths=(-0.1,)):
    """The stator's field at points that ride with the sled, for an ampere at the peak, over one twelve meter period of travel (F4)."""
    J, S, ph, dx, nb = rb.stator_loops(span=30.0)
    pts = np.array([(x, y, z) for y in depths for x in (0.3, 2.9) for z in (0.0, 0.5, 0.9)] + [(0.0, depths[0], 0.95)])
    f = np.zeros((npos, len(pts), 3))
    for it in range(npos):
        th = 2 * math.pi * it / npos; shift = 2 * TAU * it / npos
        cur = np.cos(th - ph)
        P = pts + np.array([shift, 0, 0])
        P[:, 0] = P[:, 0] % (2 * TAU)
        for lo in range(0, len(J), 64):
            s = S[lo:lo + 64]
            b = rb.seg_b(P, s[:, :, 0].reshape(-1, 3), s[:, :, 1].reshape(-1, 3)).reshape(len(P), -1, 8, 3).sum(axis=2)
            f[it] += np.einsum('ijk,j->ik', b, cur[lo:lo + 64])
    return pts, f


def part_ripple():
    log = rb.Log('fc_ripple.txt'); out = {}
    pts, f = stator_at_sled()
    F = 2 * np.abs(np.fft.rfft(f, axis=0)) / len(f) * rb.I_PK
    steady = np.abs(f.mean(axis=0)) * rb.I_PK
    log('The stator\'s field as the sled\'s coils see it (SIM, F4), at full current.  Steady part, and the parts that change at 6 and at 12 times the supply\'s frequency, T:')
    for i, p in enumerate(pts):
        log('   x %.1f m, height %.2f m | steady %.4f %.4f %.4f | 6f %.5f %.5f %.5f | 12f %.5f %.5f %.5f | all others %.5f' % (p[0], p[2], *steady[i], *F[6, i], *F[12, i], np.sqrt((np.delete(F, [0, 6, 12], axis=0)[:, i] ** 2).sum())))
    b6 = float(np.linalg.norm(F[6], axis=1).mean()); b6m = float(np.linalg.norm(F[6], axis=1).max())
    log('   size of the part at 6f: mean %.5f T, largest %.5f T.  6f is %.1f kHz at 5 km/s and %.0f kHz at 30 km/s.' % (b6, b6m, 6 * 5000 / 12 / 1e3, 6 * 30000 / 12 / 1e3))
    # the heat in a pack that carries a steady current, in a small alternating field (F4).  The field enters the pack by
    # Ba / (mu0 Jc), about a thousandth of a millimeter, far less than any element a run could have, so this is by formula: the
    # slab's loss at a surface for the field along the faces, Brandt and Indenbom's strip for the field through them.
    S = rb.jload('fc_size.json'); L = rb.r48.all_launches()['design44']
    for key in ('theva_ap|20.0', 'theva_ap|77.5', 'faraday_ybco|20.0'):
        tape, T = key.split('|'); T = float(T); r = S[key]; n = r['n']; lim = NI / r['share']; Jc = lim / (n * T_PITCH * W12)

        def q_cycle(Ba):
            slab = 2 * W12 * 2 * Ba ** 3 / (3 * MU0 ** 2 * Jc)                     # two wide faces
            return slab, float(rb.r48.brandt_strip(lim, W12, Ba))
        q0 = q_cycle(b6); d = b6 / (MU0 * Jc)
        log('  %s at %.1f K, %.1f tapes in a loop: the ripple of %.1f mT enters %.4f mm of the pack; %.1e J for a meter of pack and cycle along the faces, %.1e through them (FORMULA)' % (tape, T, n, b6 * 1e3, d * 1e3, *q0))
        for nm, fac in (('mean ripple', 1.0), ('largest ripple everywhere', b6m / b6)):
            E = []; pk = 0.0
            for t, v in ((L['t'], L['v']), (L['bt'], L['bv'])):
                v = np.maximum(v, 1.0); sv = np.minimum(1.0, 5000.0 / v); Ba = fac * b6 * sv ** 0.6
                q = np.array([sum(q_cycle(x)) for x in Ba]); P = q * 6 * v / 12.0 * 2 * AM_M / NI
                E.append(float(np.sum(P * np.gradient(t)))); pk = max(pk, float(P.max()))
            tot = sum(E) * L_ACT
            log('     no screen, %s: %.2f W on a meter of sled at the most, %.2f kJ on a meter, %.1f MJ on the sled for the launch with its braking' % (nm, pk, sum(E) / 1e3, tot / 1e6))
            out[key + '|' + nm] = dict(peak_W_m=pk, E_m=sum(E), E_sled=tot)
        # the field lowered to 0.49 and raised again, once in a launch: large enough for the run of the pack (SIM)
        b = rb.Bar(n * T_PITCH, W12, 6 if n < 20 else 10, 20); caps = lim * b.area / b.area.sum()

        def I_of(th):
            c = (th + math.pi / 2) / (2 * math.pi)
            return NI * c if c < 1 else NI * (1 - 0.512 * 0.5 * (1 - math.cos(2 * math.pi * (c - 1))))
        h, note = rb.run_bar([b], lambda rr, c, x, y: caps, I_of, [lambda th: (0.0, 0.0)], steps=60, cycles=3)
        E1 = h[0] * 2 * AM_M / NI
        log('     its own field lowered to 0.49 and raised again once (SIM, %d steps not settled): %.2f J on a meter of pack, %.2f kJ on a meter of sled, %.1f MJ on the sled' % (note['failed'], h[0], E1 / 1e3, E1 * L_ACT / 1e6))
        out[key + '|ramp'] = dict(E_m=E1, E_sled=E1 * L_ACT)
    # a plate on the sled's face: the fundamental stands still as seen from the sled, so the plate lets it through; the ripple it screens
    log('  an aluminum plate between the stator and the coils, on the sled (FORMULA F5): the share of the ripple that passes, and the heat the ripple leaves in the plate at full current or at 30 km/s')
    import json, os
    mats = json.load(open(os.path.join(rb.LOGS, 'materials.json'))) if os.path.exists(os.path.join(rb.LOGS, 'materials.json')) else {}
    rho = mats.get('al6061_77K')
    if rho:
        k5 = 5 * math.pi / TAU
        for tmm in (0.2, 0.5, 1.0):
            G = tmm * 1e-3 / rho; row = []
            for v, s in ((500.0, 1.0), (5000.0, 1.0), (30000.0, 1 / 6)):
                w6 = 2 * math.pi * 6 * v / 12; g = w6 * MU0 * G / (2 * k5); tr = 1 / math.hypot(1, g); B6 = b6 * s ** 0.6
                P = 0.5 * G * (w6 / k5 * B6 * tr) ** 2
                row.append((v, tr, P)); out['plate%.1f|%.0f' % (tmm, v)] = dict(share=tr, W_m2=P)
            log('     %.1f mm of 6061 at 77 K: ' % tmm + '; '.join('%.1f km/s: %.4f passes, %.1f W/m2' % (v / 1e3, a, P) for v, a, P in row))
        tmm = 0.5; G = tmm * 1e-3 / rho; E = 0.0
        for t, v in ((L['t'], L['v']), (L['bt'], L['bv'])):
            v = np.maximum(v, 1.0); s = np.minimum(1.0, 5000.0 / v); w6 = 2 * math.pi * 6 * v / 12; g = w6 * MU0 * G / (2 * k5)
            P = 0.5 * G * (w6 / k5 * b6 * s ** 0.6) ** 2 / (1 + g * g); E += float(np.sum(P * np.gradient(t)))
        log('     0.5 mm over the launch with its braking: %.0f kJ on each m2 of plate, %.0f MJ on the sled (2 m high, both sides)' % (E / 1e3, E * 4 * L_ACT / 1e6))
        out['plate_launch'] = dict(J_m2=E, sled=E * 4 * L_ACT)
    out['b6'] = b6; out['b6max'] = b6m
    rb.jsave(out, 'fc_ripple.json'); log.close()


def part_mode():
    log = rb.Log('fc_mode.txt'); out = {}
    log('Persistent or driven (FORMULA F6, SIM for the stator\'s heat).')
    k_w = 3 / math.pi; N = 17; w = 2.0
    for nm, al in (('field lowered as s^0.4 (the book, Section 10.1)', 0.4), ('field held at 0.10 T (persistent)', 0.0)):
        rows = []
        for v in (5000.0, 10000.0, 20000.0, 30000.0):
            s = 5000.0 / v; B = 0.1 * s ** al; I = rb.I_PK * s ** (1 - al)
            E = 2 * N * k_w * v * w * B; X = 2 * math.pi * v / 12 * rb.r48.TAB['L_coil_cyclic'] * I
            V = math.sqrt(E * E + X * X - 2 * E * X * math.cos(math.radians(60)))
            rows.append((v, B, I, E, V))
        log('  %s:' % nm); [log('     %4.0f km/s: field %.4f T, coil %.0f A peak, back-EMF %.0f kV, at the terminals %.0f kV' % (v / 1e3, B, I, E / 1e3, V / 1e3)) for v, B, I, E, V in rows]
        out['al%.1f' % al] = rows
    # the stator's heat if the sled's field is held
    sg = [1.0, 0.5, 0.25, 1 / 6]
    old = rb.ALPHA; res = {}
    for al in (0.4, 0.0):
        q = []
        for s in sg:
            tot = 0.0
            for r in rb.REGS:
                M = rb.r48.m12(); g = M['rows'][0]['reg'][r]; I = rb.I_PK * s ** (1 - al); ks, kk = s ** al, s ** (1 - al); ph = math.pi / 6
                if r == 'act':
                    bu = (g['sled_n'] * ks, ph + math.pi / 2); a_c = g['sled_t'] * ks * math.cos(ph); a_s = g['sled_t'] * ks * math.sin(ph) - g['own_t'] * kk; bw = (math.hypot(a_c, a_s), math.atan2(a_s, a_c))
                else:
                    a_c = g['own_n'] * kk + g['sled_n'] * ks * math.cos(ph); a_s = g['sled_n'] * ks * math.sin(ph); bu = (math.hypot(a_c, a_s), math.atan2(a_s, a_c)); bw = (g['sled_t'] * ks, ph + math.pi / 2)
                tot += rb.r48.REG_LEN[r] * rb.heat_case([dict(I=I, Bu=bu, Bw=bw)], 34.0, 'theva_ap', 70.0)[0][0]
            q.append(tot * rb.TURNS_M)
        e, site, m = rb.launch_sum(sg, q); res[al] = site
        log('  the stator\'s tape (Theva AP, 34 tapes, round 48\'s regions) with the exponent %.1f: %s J a cycle at 5, 10, 20, 30 km/s; %.1f MJ a site for the launch with its braking' % (al, ' '.join('%.2f' % x for x in q), site))
    out['heat'] = res
    # the energy and the voltage of a pole: flux through each loop by the field on a grid
    A, B, c = pole_filaments(span=4); lp = loops(); nx, nz = 60, 24
    link = 0.0
    for a, h in lp:
        xs = (np.arange(nx) + 0.5) / nx * 2 * a - a; zs = (np.arange(nz) + 0.5) / nz * 2 * h - h
        P = np.array([(x, 0.0, z) for x in xs for z in zs])
        Bf = np.einsum('ijk,j->ik', rb.seg_b(P, A, B), c)[:, 1]
        link += abs(Bf.sum()) * (2 * a / nx) * (2 * h / nz)
    En = 0.5 * NI * link; S = rb.jload('fc_size.json')['theva_ap|20.0']; I = S['I']; Lp = 2 * En / I ** 2
    tl = 9990.0 - 540.0; dI = I * (1 - (1 / 6) ** 0.4)
    L = rb.r48.all_launches()['design44']; v = np.maximum(L['v'], 1); s4 = np.minimum(1, 5000 / v) ** 0.4; r_up = np.abs(np.gradient(s4, L['t'])).max()
    vb = np.maximum(L['bv'], 1); s4b = np.minimum(1, 5000 / vb) ** 0.4; r_dn = np.abs(np.gradient(s4b, L['bt'])).max()
    log('  a pole holds %.1f kJ at 0.10 T, the sled\'s 3,250 poles %.0f MJ; %.0f MJ of it has to come out between 5 and 30 km/s and go back in on the way down.' % (En / 1e3, En * 3250 / 1e6, En * 3250 * (1 - (1 / 6) ** 0.8) / 1e6))
    log('  a pole in one circuit at %.0f A (Theva AP at 20 K): %.2f mH.  Its current falls by %.0f A.  Fastest change %.2f A/s in the launch and %.2f A/s in the braking: %.2f and %.2f mV for a pole.' % (I, Lp * 1e3, dI, r_up * I, r_dn * I, r_up * I * Lp * 1e3, r_dn * I * Lp * 1e3))
    out.update(E_pole=En, E_sled=En * 3250, L_pole=Lp, I=I, rate_launch=r_up * I, rate_brake=r_dn * I, mV_launch=r_up * I * Lp * 1e3, mV_brake=r_dn * I * Lp * 1e3)
    rb.jsave(out, 'fc_mode.json'); log.close()



def part_cold():
    log = rb.Log('fc_cold.txt'); S = rb.jload('fc_size.json'); R = rb.jload('fc_ripple.json'); out = {}
    t_h = 257.0 * 60; h20, hn = 446.0, 199.2                          # the heaviest launch with its coast and braking (round 50's sled, round 48 Part E); kJ/kg: NIST, parahydrogen at 20 K and nitrogen at 77.36 K
    log('The field coils\' cold surface and what a launch boils (FORMULA F3).  257 minutes in flight; insulation 1.0 W/m2 from the warm side and 0.05 W/m2 behind a nitrogen shield (round 48\'s figures).')
    for nm, a in (('one flat box on each flank', S['surface']['slab']), ('a frame that follows the conductors', S['surface']['frame'])):
        A = a * 1e4; q20 = A * 0.05; q70 = A * 1.0; rip = R['theva_ap|20.0|mean ripple']['E_sled']
        log('  %-38s %.1f m2 on a meter, %.0f m2 on the sled.  At 20 K: %.1f kW at 20 K and %.0f kW at the shield, %.0f kg of hydrogen and %.1f t of nitrogen; the ripple in the tape adds %.0f kg of hydrogen with no screen.' % (nm, a, A, q20 / 1e3, q70 / 1e3, q20 * t_h / h20 / 1e3, q70 * t_h / hn / 1e6, rip / h20 / 1e3))
        log('  %-38s at 77 K: %.0f kW, %.1f t of nitrogen' % ('', q70 / 1e3, q70 * t_h / hn / 1e6)); out[nm] = dict(A=A, q20=q20, q70=q70, h2=q20 * t_h / h20 / 1e3, n2=q70 * t_h / hn / 1e6)
    log('  beside them, round 50\'s bearing magnets: 24,300 m2, 1.7 kW at 20 K and 28.8 kW at the shield, 59 kg of hydrogen and 2.2 t of nitrogen.')
    rho_w = 3.94e-8; k5 = 5 * math.pi / TAU; L = rb.r48.all_launches()['design44']
    log('  a warm plate of aluminum 6061 at 273 K (%.2e ohm m, lookup M8) outside the cryostat, against the ripple:' % rho_w)
    for tmm in (1.0, 3.0, 6.0):
        for nm, cut in (('as wound', 1.0), ('coils of 5 m in place of 6 m', math.sin(math.radians(5 * 75)) / math.sin(math.radians(75)))):
            E = 0.0; pk = 0.0
            for t, v in ((L['t'], L['v']), (L['bt'], L['bv'])):
                v = np.maximum(v, 1.0); sv = np.minimum(1.0, 5000.0 / v); w6 = 2 * math.pi * 6 * v / 12; d = np.minimum(tmm * 1e-3, np.sqrt(2 * rho_w / (MU0 * w6))); G = d / rho_w; g = w6 * MU0 * G / (2 * k5)
                P = 0.5 * G * (w6 / k5 * abs(cut) * R['b6'] * sv ** 0.6) ** 2 / (1 + g * g); E += float(np.sum(P * np.gradient(t))); pk = max(pk, float(P.max()))
            log('     %.0f mm, %.0f kg on a meter of sled, %-30s: %.0f W/m2 at the most, %.2f MJ/m2 and %.0f GJ on the sled in a launch with its braking; %.0f K if one face gives off the most' % (tmm, tmm * 2.7 * 4.4, nm, pk, E / 1e6, E * 4 * L_ACT / 1e9, (pk / (0.9 * 5.670374e-8)) ** 0.25)); out['plate%.0f|%s' % (tmm, nm)] = dict(pk=pk, E=E * 4 * L_ACT)
    rb.jsave(out, 'fc_cold.json'); log.close()


PARTS = dict(SIZE=part_size, RIPPLE=part_ripple, MODE=part_mode, COLD=part_cold)
if __name__ == '__main__':
    for p in [a.upper() for a in sys.argv[1:]] or list(PARTS):
        t0 = time.time(); PARTS[p](); print('   part %s: %.1f min' % (p, (time.time() - t0) / 60), flush=True)
