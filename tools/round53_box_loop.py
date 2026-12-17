#!/usr/bin/env python3
"""
Round 53, the ways to feed the stator in one table (Part A), its cold box (Part B), its line in the cold budget (Part C) and its nitrogen loop (Part E).
Book: Orbital Ring Engineering, Volume III: Sections 9.10 to 9.11, 14.3, 14.5, Tables 9.5, 14.2 and 16.1 (a study; no default is changed).
Run: python tools/round53_box_loop.py [part ...]     parts: WAYS BOX LOOP BUDGET (default: all, in that order)
Formulas: docs/round53_derivations_2026-12.md (A4 to A7, B1 to B5, C1 to C3, E1 to E5).  Logs: runs/round53_logs/{feed_ways,box,loop,budget}.txt
"""
import os as _os, sys as _sys
ROOT = _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))
_sys.path.insert(0, ROOT); _sys.path.insert(0, _os.path.join(ROOT, 'tools'))
import math
import sys
import time

import numpy as np

import round53_bar as rb
import round53_feed as rf

r48 = rb.r48; MAT = rf.MAT
SITE = 500.0; SITES = 88946; LEADS_M = 2 * r48.COILS_M
WALLS = (254.0, 300.0, 335.0)
TURN_M = 2 * rb.LOOPS_M * 20.0                  # m of turn on a meter of ring, both sides (20 m a turn, Table 9.5's winding)
G_RING = 7.918                                  # m/s2, net at the ring (Chapter 3)
V_PK = 82983.0                                  # V, a coil's terminals at 30 km/s (lsm_simulation.py)
E_FRP, E_LN2, E_SURF = 5.0e6, 3.8e6, 2.7e6      # V/m, design values at 77 K (lookup N9: KIT)
RHO_FRP = 1904.0                                # kg/m3, G-10CR at 76 K (lookup N3)
SIG_FRP = 0.2 * 825e6                           # Pa, a fifth of G-10CR's strength along the warp at 76 K (lookup N3)
N2 = dict(rho=839.47, cp=2011.0, mu=221.7e-6, k=0.160)          # 70 K, 0.5 MPa (lookup N1)
LEAD = ('1.0', 21.3e-6, 5.25)                   # the carried lead: kg, m2, m (feed_lead.txt)
CARRY = 'theva_ap|4|8.5'                        # the carried turn (bar_edge.json)


def warp(Tw):
    t = np.array(MAT['g10w']); x = np.linspace(70.0, Tw, 300); return float(np.trapezoid(np.interp(x, t[:, 0], t[:, 1]), x))


def sleeve():
    r0 = math.sqrt(LEAD[1] / math.pi); r1 = r0 + V_PK / E_FRP
    return math.pi * (r1 ** 2 - r0 ** 2)


def lead_w(Tw, where='ring', star=False):
    """W on a meter of ring: the carried lead's mean over a day of seven and its insulation."""
    J = rb.jload('feed_lead.json'); n = LEADS_M / (2 if star else 1)
    return n * (J['%s|%.0f|1.0' % (where, Tw)]['q'] if '%s|%.0f|1.0' % (where, Tw) in J else J['%s|300|1.0' % where]['q']) + n * sleeve() * warp(Tw) / LEAD[2]


def part_ways():
    log = rb.Log('feed_ways.txt'); ch = rb.jload('feed_checks.json'); du = rb.jload('feed_duty.json'); out = {}
    Ik = rf.I_RMS / 1e3; idle = ch['q_kA'] * ch['zero']; f = {T: math.sqrt(T ** 2 - 70 ** 2) / math.sqrt(300 ** 2 - 70 ** 2) for T in WALLS}
    log('The ways to feed the stator\'s coils (FORMULA on the lead runs and the looked-up figures; A4 to A7).  %.3f coils on a meter of ring, each %.0f A at the peak, %.0f A rms, up to %.0f kV.' % (r48.COILS_M, rb.I_PK, rf.I_RMS, V_PK / 1e3))
    log('What stands between launches, W on a meter of ring, and kW at a site, with the casing\'s wall at 254, 300 and 335 K:')
    rows = [('a pair for each coil, rated for all of the current', LEADS_M * idle * Ik), ('a pair for each coil, rated for a fifth (round 48)', LEADS_M * idle * Ik * 0.2)]
    for nm, w in rows:
        log('  %-70s %s' % (nm, '   '.join('%6.1f W %6.2f kW' % (w * f[T], w * f[T] * SITE / 1e3) for T in WALLS))); out[nm] = {T: w * f[T] for T in WALLS}
    for nm, st in (('a pair for each coil, sized for the seconds (1 kg of copper, 5.3 m)', False), ('the same, three coils in a star that meet in the cold: three leads, not six', True)):
        w = {T: lead_w(T, star=st) for T in WALLS}; log('  %-70s %s' % (nm, '   '.join('%6.2f W %6.2f kW' % (w[T], w[T] * SITE / 1e3) for T in WALLS))); out[nm] = w
    log('     (the mean over a day of seven launches, the heat of the passes with it.  Copper %.1f kg on a meter of ring, its insulation of %.1f mm of glass fiber %.0f kg.)' % (LEADS_M * float(LEAD[0]), V_PK / E_FRP * 1e3, LEADS_M * sleeve() * LEAD[2] * RHO_FRP))
    log('  at the loading place, 254 K: %.1f W on a meter' % lead_w(254.0, 'load')); out['load254'] = lead_w(254.0, 'load')
    log()
    log('A group on a cold bus.  All %d coils under the sled carry current at once, so a bus for a group has to bring in the sum of its coils\' currents.  The leads\' heat goes with the' % 14190)
    log('  kiloamperes that cross from warm to cold, not with their number: %.2f kA on a meter of ring for a pair for each coil, the same for any group at the same voltage.' % (LEADS_M * Ik))
    log('  What a switch in the cold adds while the current flows, for one coil at full current, holding 100 kV both ways:')
    for nm, n, loss in (('GaN, 650 V and 35 A parts, 15 mohm at 77 K', 2 * 1e5 / 650 * 2, None), ('1,700 V IGBTs, 1.5 V each, breakdown down to 700 to 1,400 V in the cold', 2 * 1e5 / 700, 1.5)):
        P = n * 0.015 / (rf.I_RMS / 25.0) * rf.I_RMS ** 2 if loss is None else n / 2 * loss * 2 * rb.I_PK * 2 / math.pi
        e = P * du['mean_full'] * r48.COILS_M; log('     %-72s %4.0f kW; %.0f kJ on a meter of ring in a launch with its braking, as a mean' % (nm, P / 1e3, e / 1e3)); out[nm] = (P, e)
    log('     a pressed contact, under 3 micro-ohm at 77 K: %.1f W.  It has to hold 83 kV when open.' % (3e-6 * rf.I_RMS ** 2))
    log('     a superconducting switch: at 130 V/m a limiter tape needs %.0f m to hold 83 kV, and was tested for 50 ms.' % (V_PK / 130))
    L = r48.all_launches()['design44']; T1 = L['bt'][-1] + rf.coast_s(L)[1]
    log('Leads that are parted.  A launch with its coast and braking is %.2f hours.  At seven a day there is always a sled under way, so a lead would have to part between passes: %d times a day.' % (T1 / 3600, 6 * 7))
    log('  %.0f million leads around the ring.  Parted, they would save at most the %.2f kW a site that the carried lead still brings.' % (LEADS_M * L['L_RING'] / 1e6, lead_w(254.0) * SITE / 1e3))
    Eel = (L['launch']['KE'] + L['brake']['E_mech']) / L['L_RING']
    log('Inverters in the cold.  The launch and the braking pass %.0f MJ through each meter\'s inverters.  At 1 %% lost (the best megawatt inverter tested cold) that is %.0f kJ on a meter, at 0.5 %% %.0f kJ.' % (Eel / 1e6, Eel * 0.01 / 1e3, Eel * 0.005 / 1e3)); out['cold_inv_J'] = Eel * 0.01
    log()
    log('What Table 9.5 asks of the supply.')
    S = 0.5 * V_PK * rb.I_PK; Sm = S * r48.COILS_M
    log('  rating of a coil\'s inverter %.1f MVA; %.0f MVA on a meter of ring; %.2f million inverters; %.1f x 10^15 VA around the ring' % (S / 1e6, Sm / 1e6, r48.COILS_M * L['L_RING'] / 1e6, Sm * L['L_RING'] / 1e15))
    tap = du['mean_I'] / rb.I_PK
    log('  if each place is rated for the largest current it ever carries: %.2f of that as a mean, %.0f MVA on a meter' % (tap, Sm * tap / 1e6))
    for nm, sp in (('12 kVA/kg, 1 MW as built (GE)', 12e3), ('18 kVA/kg, 1 MW run cold, no case or cooling (NASA and Boeing)', 18e3), ('25 kW/kg, NASA\'s stretch goal', 25e3)):
        log('     at %-60s %6.0f kg on a meter of ring, %6.0f kg rated by place' % (nm, Sm / sp, Sm * tap / sp)); out['inv ' + nm] = (Sm / sp, Sm * tap / sp)
    X = {v: 2 * math.pi * v / 12 * r48.TAB['L_coil_cyclic'] for v in (5000.0, 30000.0)}
    log('  a coil that its inverter shorts: the sled drives %.0f A in it at 5 km/s and %.0f A at 30 km/s (back-EMF over the coil\'s cyclic reactance, A7), against %.0f A by design.' % (32468 / X[5000.0], 95135 / X[30000.0], rb.I_PK))
    log('  a coil that is off: 1 of 14,190 under the sled, %.4f %% of the thrust.' % (100 / 14190))
    rb.jsave(out, 'feed_ways.json'); log.close()


# ----------------------------------------------------------------------------------------------------------------------
def turn():
    r = dict(rb.jload('bar_edge.json')[CARRY]); k, lay = r['k'], r['lay']
    r['u'] = k * lay * rb.PITCH + (k - 1) * 3e-3; return r


def box():
    r = turn(); gap = 3e-3
    ch_u, ch_w = r['u'] + 2 * gap, rb.W_TAPE + 2 * gap; A_ch = ch_u * ch_w; A_bar = r['area']
    n2 = (A_ch - A_bar) * TURN_M                                        # m3 of liquid on a meter of ring
    t_g = V_PK / E_FRP; t_in = 5e-3
    pf, pb = 1 / rb.TURNS_M, 1.0 / 74
    ribs = {'face': (1 - ch_u / pf) * ch_w, 'leg': (1 - ch_u / pf) * ch_w, 'band': max(0.0, 1 - ch_u / pb) * ch_w}
    area = {'face': 2.1, 'leg': 2 * 1.05, 'band': 2 * 1.05}
    frp = 2 * sum(area[k] * (t_g + t_in + ribs[k]) for k in area) * RHO_FRP
    hull = 2 * ((2.0 + 0.1) + (3.0 + 0.1) + 2 * math.hypot(1.0 + 0.06, 0.5))
    return dict(ch_u=ch_u, ch_w=ch_w, n2_m3=n2, n2_kg=n2 * N2['rho'], t_ground=t_g, frp=frp, hull=hull, ribs=ribs, per_ch=2 * (ch_u + ch_w) + r['per'], A_free=A_ch - A_bar, row=r, pitch_band=pb)


def straps(mass):
    th = 1.25 * r48.TAB['F_design'] / 9750.0; pull = th / math.tan(math.radians(60)); w = 1.25 * mass * G_RING
    A = (2 * th + pull + w) / SIG_FRP                                    # thrust both ways (launch and braking), the pull across the gap, the weight
    return A, {T: A / 0.30 * warp(T) for T in WALLS}, (th, pull, w)


def standing(Tw):
    b = box(); m = masses(b); q = r48.r44m().MLI_WARM * r48.mli_scale(Tw)
    return dict(foils=q * b['hull'], straps=straps(m['cold'])[1][Tw], leads=lead_w(Tw), q=q)


HEADER_D = 0.10


def masses(b=None):
    b = b or box(); r = b['row']; hd = 2 * math.pi * HEADER_D ** 2 / 4
    m = dict(tape=r['kg'], frp=b['frp'], n2_ch=b['n2_kg'], n2_head=hd * N2['rho'], pipes=2 * math.pi * HEADER_D * 5e-3 * RHO_FRP, foils=0.48 * b['hull'], lead_cu=LEADS_M * float(LEAD[0]), lead_ins=LEADS_M * sleeve() * LEAD[2] * RHO_FRP, cover=b['hull'] * 1.0e-3 * RHO_FRP)
    m['cold'] = m['tape'] + m['frp'] + m['n2_ch'] + m['n2_head'] + m['pipes']; m['all'] = m['cold'] + m['foils'] + m['lead_cu'] + m['lead_ins'] + m['cover']
    return m


def part_box():
    log = rb.Log('box.txt'); b = box(); m = masses(b); r = b['row']
    log('The stator\'s cold box (FORMULA, B1 to B5).  The carried turn: %d stacks of %.1f tapes of Theva AP, %.1f kg of tape on a meter of ring.' % (r['k'], r['lay'], r['kg']))
    log('  a channel for each turn, %.1f mm by %.1f mm inside, with 3 mm of liquid on every side of every stack; %.0f m of turn on each meter of ring' % (b['ch_u'] * 1e3, b['ch_w'] * 1e3, TURN_M))
    log('  glass fiber between the winding and the outside: %.1f mm for %.0f kV at %.1f kV/mm; %.0f mm behind.  Ribs between channels are solid.' % (b['t_ground'] * 1e3, V_PK / 1e3, E_FRP / 1e6, 5))
    log('  in the end bands the turns lie %.1f mm apart and the channel is %.1f mm wide on edge: %s' % (b['pitch_band'] * 1e3, b['ch_u'] * 1e3, 'it fits in one layer' if b['ch_u'] < b['pitch_band'] else 'it does not fit in one layer, so the band is %d layers deep' % math.ceil(b['ch_u'] / b['pitch_band'] + 0.2)))
    log('  outside surface where the insulation lies: %.1f m2 on a meter of ring for both sides (round 48 took 17.6)' % b['hull'])
    log('  liquid: %.4f m2 in the channels and %.4f m2 in two headers of %.0f mm; %.1f kg on a meter (round 48 took 0.0600 m2, 50 kg)' % (b['n2_m3'], m['n2_head'] / N2['rho'], HEADER_D * 1e3, m['n2_ch'] + m['n2_head']))
    log('  no vacuum jacket: the pressure outside at 700 km is 3.2e-8 Pa (2.1e-6 Pa at the Sun\'s most active), and the foils need less than 1e-3 Pa.  A 1 mm glass fiber cover keeps them from harm.')
    A, qs, F = straps(m['cold'])
    log('  straps: thrust %.1f kN, pull across the gap %.1f kN, weight %.1f kN on a meter, each with 1.25; %.2f cm2 of glass fiber at %.0f MPa, 0.30 m long' % (F[0] / 1e3, F[1] / 1e3, F[2] / 1e3, A * 1e4, SIG_FRP / 1e6))
    log('  what stands, W on a meter of ring:'); out = dict(box={k: v for k, v in b.items() if k != 'row'}, mass=m, stand={})
    for T in WALLS:
        s = standing(T); t = s['foils'] + s['straps'] + s['leads']; out['stand'][T] = dict(s, total=t)
        log('     wall at %.0f K: foils %.2f (%.2f W/m2), straps %.2f, leads %.2f: %.2f W, %.2f kW a site' % (T, s['foils'], s['q'], s['straps'], s['leads'], t, t * SITE / 1e3))
    s = out['stand'][254.0]; sf = r48.mli_scale(300.0) / r48.mli_scale(254.0); fr = 2 * 2.1 / b['hull']
    log('     if the cover of the 2.1 m face is at 300 K in the sunlight with the rest at 254 K: %.2f W' % (s['total'] + s['foils'] * fr * (sf - 1)))
    log('  mass on a meter of ring, kg: ' + ', '.join('%s %.1f' % (k, v) for k, v in m.items()))
    t = np.array(MAT['g10_c']) if 'g10_c' in MAT else None
    if t is not None:
        for T in WALLS:
            x = np.linspace(70, T, 200); e = np.trapezoid(np.interp(x, t[:, 0], t[:, 1]), x) * (m['frp'] + m['pipes']); log('  cooling the glass fiber from %.0f K: %.1f MJ on a meter; with a plant of 15 kW to spare at a site %.0f days' % (T, e / 1e6, e * SITE / 15e3 / 86400)); out['cool%.0f' % T] = e
    log('  a stack of the 100 mm gap: half a turn\'s channel %.1f mm, glass fiber %.1f mm, foils about 15 mm [ASSUMED], cover 1 mm: %.0f mm from the tape\'s middle to the cover, so %.0f mm is left for the sled\'s own cryostat and the clearance' % (b['ch_w'] * 500, b['t_ground'] * 1e3, b['ch_w'] * 500 + b['t_ground'] * 1e3 + 16, 100 - (b['ch_w'] * 500 + b['t_ground'] * 1e3 + 16)))
    rb.jsave(out, 'box.json'); log.close()


# ----------------------------------------------------------------------------------------------------------------------
OTHER_M = 6.7e3                      # J on a meter of ring for a launch with its braking: eddy currents in the tape's metal, the foils, the bearing (round 48, Part B item 5)


def q_of_s(key=CARRY):
    r = rb.jload('bar_edge.json')[key]; return [q * TURN_M / 2 for q in r['q']]


def heat_at(x0, L, q):
    """J on a meter of ring at a place, for the launch, its coast and its braking; and the largest single pass."""
    sg = np.log([1 / 6.0, 0.25, 0.5, 1.0]); lq = np.log(np.array(q[::-1])); e = []
    for t, d, c, v in rf.passes(x0, L):
        s = min(1.0, 5000.0 / max(v, 1.0)); e.append(math.exp(np.interp(math.log(s), sg, lq)) * 2 * min(812.5, d * v / 12.0))
    return sum(e), max(e)


def worst(q):
    L = r48.all_launches()['design44']; xs = np.r_[0, 2e3, 5e3, 9e3, 9.75e3, 2e4, 5e4, 1e5, 3e5, 6e5, 1e6, 1.3e6, 2e6, 5e6, 1e7, 2e7, 3e7, 4e7, L['L_RING'] - 1e6, L['L_RING'] - 6e5, L['L_RING'] - 3e5, L['L_RING'] - 1e5, L['L_RING'] - 1e4]
    v = [heat_at(x, L, q) for x in xs]; i = int(np.argmax([a for a, _ in v])); return xs, v, i


def part_loop():
    log = rb.Log('loop.txt'); b = box(); m = masses(b); r = b['row']; out = {}; st = rb.jload('box.json')['stand']['254.0']
    q = q_of_s(); kg = m['n2_ch'] + m['n2_head']; site_kg = kg * SITE; n_sites = SITES
    xs, v, i = worst(q); wm = v[i][0] + OTHER_M * v[i][0] / max(r['m'], 1); ps = max(p for _, p in v)
    log('The nitrogen loop (FORMULA on the heat of the runs, E1 to E5).  70 K at the plant.  %.1f kg of liquid on a meter of ring, %.1f t at a site.' % (kg, site_kg / 1e3))
    log('1. How far it warms.  Liquid in the channels only for one pass; the whole fill for a launch and a day.  No plant running.')
    log('   one pass below 5 km/s leaves %.0f kJ on a meter: %.2f K in the %.0f kg of the channels' % (ps / 1e3, ps / (m['n2_ch'] * N2['cp']), m['n2_ch']))
    log('   a launch with its braking: mean %.1f kJ on a meter, %.2f K; the worst place (%.0f km from the loading place) %.0f kJ, %.2f K' % ((r['m'] + OTHER_M) / 1e3, (r['m'] + OTHER_M) / kg / N2['cp'], xs[i] / 1e3, wm / 1e3, wm / kg / N2['cp']))
    for nm, e in (('mean site', r['m'] + OTHER_M), ('worst place', wm)):
        for d in (7, 10):
            log('   a day of %d, %s, plant off: %.1f K from the launches and %.1f K from what stands' % (d, nm, d * e / kg / N2['cp'], st['total'] * 86400 / kg / N2['cp']))
    log('2. The pressure.  Nitrogen boils at 70 K under 0.386 bar, at 77.36 K under 1.014 bar and at 80 K under 1.37 bar (N1).  The tape is past its limit at 77 to 78 K, so liquid that is held')
    log('   above 1.0 bar everywhere cannot boil before the tape has failed for another reason.  Carried: 3 bar at the lowest place in the loop and 5 bar at the pumps; the insulation\'s design values were measured at 5 bar.')
    log('3. The flow at a site.  Headers of %.0f mm along the site, a supply and a return; the coils hang between them side by side.' % (HEADER_D * 1e3))
    Ah = math.pi * HEADER_D ** 2 / 4
    for nm, Q in (('what stands, 254 K', st['total'] * SITE), ('a day of seven, mean', (st['total'] + 7 * (r['m'] + OTHER_M) / 86400) * SITE), ('a day of seven, worst place', (st['total'] + 7 * wm / 86400) * SITE)):
        md = Q / N2['cp'] / 2.0; vh = md / 2 / N2['rho'] / Ah; Re = N2['rho'] * vh * HEADER_D / N2['mu']; dp = 0.316 / Re ** 0.25 * 250 / HEADER_D * 0.5 * N2['rho'] * vh ** 2
        mc = md / (SITE * r48.COILS_M); Dh = 4 * b['A_free'] / b['per_ch']; vc = mc / N2['rho'] / b['A_free']; Rc = N2['rho'] * vc * Dh / N2['mu']; fc = max(64 / Rc, 0.316 / Rc ** 0.25 if Rc > 2300 else 0); dc = fc * 340 / Dh * 0.5 * N2['rho'] * vc ** 2
        pw = md / N2['rho'] * (2 * dp + dc) / 0.63
        log('   %-28s %5.1f kW: %.2f kg/s for 2 K; %.2f m/s in a header, %.1f kPa in 250 m; %.3f m/s along a coil\'s 340 m, %.2f kPa; the pumps %.1f W' % (nm, Q / 1e3, md, vh, dp / 1e3, vc, dc / 1e3, pw)); out[nm] = dict(Q=Q, md=md, dp=dp, pump=pw)
    tot = kg * 44473246.4 / 1e3
    log('4. The first fill: %.2f million tonnes, %.0f loads of 100 t up the anchor lines.  %.0f t for each of 15 places where lines come up (the book has 10 to 20).' % (tot / 1e6, tot / 100, tot / 15))
    out.update(fill_t=tot, kg=kg, pass_K=ps / (m['n2_ch'] * N2['cp']), pass_J=ps, worst_J=wm, mean_J=r['m'] + OTHER_M)
    half = 44473.2 / 15 / 2
    for vh in (0.5, 1.0, 2.0):
        Re = N2['rho'] * vh * HEADER_D / N2['mu']; g = 0.316 / Re ** 0.25 / HEADER_D * 0.5 * N2['rho'] * vh ** 2; md = N2['rho'] * vh * Ah
        log('   moved through both headers at %.1f m/s: %.0f t a day each way from a place, %.0f days for the fill; %.0f km to the far end take %.0f days; pumps %.1f bar for each 10 km, %.2f W on a meter' % (vh, 2 * md * 86.4, tot / 15 / (4 * md * 86.4), half, half * 1e3 / vh / 86400, g * 1e4 / 1e5, 2 * g * vh * Ah / 0.63)); out['move%.1f' % vh] = dict(days=tot / 15 / (4 * md * 86.4), W=2 * g * vh * Ah / 0.63)
    log('5. What it loses in a year: NOT FOUND for a closed nitrogen loop.  For a share of the fill:')
    for x, nm in ((0.14, 'the LHC\'s helium, the most since 2015'), (0.09, 'the LHC\'s helium, the least since 2015'), (0.01, 'ASSUMED')):
        log('     %4.0f %% (%s): %.0f t a year, %.0f t a day, %.1f loads of 100 t a day around the ring' % (100 * x, nm, x * tot, x * tot / 365.25, x * tot / 365.25 / 100)); out['loss%.2f' % x] = x * tot / 365.25
    rb.jsave(out, 'loop.json'); log.close()


W_BOOK = (400 - 70) / 70 / 0.05; W_BUILT = (400 - 70) / 70 / 0.25; EPS = 0.9 * 5.670374e-8 * 400 ** 4


def plant(Q, w):
    return Q * w, Q * (1 + w) / EPS, Q * (1 + w) / EPS / 450.0


def part_budget():
    log = rb.Log('budget.txt'); B = rb.jload('box.json'); out = {}; r = turn(); LO = rb.jload('loop.json'); H = rb.jload('bar_heat.json')
    log('The stator\'s line in the cold budget (FORMULA C1 to C3 on the runs).  A site is 500 m.  The book\'s rule: %.1f W of compressor for a watt (5 %% of the ideal, 400 K).  Plants as built at this size:' % W_BOOK)
    log('25 %% of the ideal (lookup N7: 23 %% at 10 kW by Strobridge\'s curve, 25 %% for a 69 K plant\'s design), %.1f W for a watt with the heat given up at 400 K.' % W_BUILT)
    mean = LO['mean_J'] * SITE; wst = LO['worst_J'] * SITE; stand = {T: B['stand'][str(T)]['total'] * SITE for T in WALLS}
    log('1. The launch.  The carried turn (%s tapes of Theva AP in %d stacks, on edge all round): %.1f MJ a site as a mean for a launch with its braking, %.1f MJ at the worst; %.2f x 10^12 J around the ring.' % ('%.0f' % (r['k'] * r['lay']), r['k'], mean / 1e6, wst / 1e6, LO['mean_J'] * 44473246.4 / 1e12))
    for k, v in H.items():
        s = v['m_second way, 3-D'] if 'm_second way, 3-D' in v else None
        if s:
            log('     the ruled solid bar, %s: %.1f MJ a site (tape %.1f and %.1f of the rest)' % (k, (s + OTHER_M) * SITE / 1e6, s * SITE / 1e6, OTHER_M * SITE / 1e6))
    log('2. A site, kW into the cold.')
    log('   %-34s %8s %8s %8s %8s | %9s %9s %7s | %9s %9s %7s' % ('', 'stands', 'launches', 'in all', 'with the', 'book MW', 'm2', 'm wide', 'built MW', 'm2', 'm wide'))
    log('   %-34s %8s %8s %8s %8s |' % ('', '', '', '', 'window'))
    for nm, n, e, T in (('no launch, wall 254 K', 0, mean, 254.0), ('seven a day, mean site', 7, mean, 254.0), ('ten a day, mean site', 10, mean, 254.0), ('seven a day, worst site', 7, wst, 254.0), ('ten a day, worst site', 10, wst, 254.0), ('kept cold in the deployment, 335 K', 0, mean, 335.0)):
        Ql = n * e / 86400; Q = stand[T] + Ql; win = 21.4e3 if n else 18.6e3
        a, bb = plant(Q, W_BOOK), plant(Q, W_BUILT)
        log('   %-34s %8.2f %8.2f %8.2f %8.2f | %9.3f %9.0f %7.2f | %9.3f %9.0f %7.2f' % (nm, stand[T] / 1e3, Ql / 1e3, Q / 1e3, (Q + win) / 1e3, a[0] / 1e6, a[1], a[2], bb[0] / 1e6, bb[1], bb[2])); out[nm] = dict(stand=stand[T], launch=Ql, Q=Q, total=Q + win, book=a, built=bb)
    log('   "with the window": beside the 21.4 kW that Table 14.2 has in a launch window (18.6 kW between launches).  Power, area and width are for the stator alone.')
    log('3. How many of the heaviest launches a day the plant of 33.3 kW carries, with 21.4 kW taken by the rest and the stator\'s own standing heat:')
    sp = 33.3e3 - 21.4e3 - stand[254.0]; n1, n2 = sp * 86400 / mean, sp * 86400 / wst
    log('     spare %.2f kW: %.1f a day by the mean site, %.1f a day at the worst site.  (The bearing\'s own heat, 6.8 MJ a launch at each site, taken as well: %.1f and %.1f.)' % (sp / 1e3, n1, n2, sp * 86400 / (mean + 6.8e6), sp * 86400 / (wst + 6.8e6)))
    log('   the same for other turns and walls: launches a day by the mean site, with the bearing\'s heat in brackets')
    tw = [('the carried turn', mean), ('round 48, 34 tapes solid, 33.2 MJ', 33.155e6)] + [('solid bar, %s, 3-D field' % k, (v['m_second way, 3-D'] + OTHER_M) * SITE) for k, v in H.items()]
    for nm, e in tw:
        c = []
        for T in (254.0, 300.0):
            x = 33.3e3 - 21.4e3 - stand[T]; c.append('wall %.0f K %.1f (%.1f)' % (T, x * 86400 / e, x * 86400 / (e + 6.8e6)))
        c.append('with round 48\'s standing heat at 254 K, 14.8 kW: none'); log('     %-46s %5.1f MJ: %s' % (nm, e / 1e6, '; '.join(c)))
    log('4. Around the ring, GW of compressor: book\'s rule, plants as built')
    for n in (0, 7, 10):
        Q = (stand[254.0] + n * mean / 86400) * SITES; log('     %2d a day: %.2f GW of heat, %.0f GW, %.0f GW; beside the book\'s 156 GW' % (n, Q / 1e9, Q * W_BOOK / 1e9, Q * W_BUILT / 1e9)); out['ring%d' % n] = (Q, Q * W_BOOK, Q * W_BUILT)
    Qp = 33.3e3; a, bb = plant(Qp, W_BOOK), plant(Qp, W_BUILT); log('     the plant as the book builds it, 33.3 kW: %.2f MW and %.2f m wide by the rule, %.2f MW and %.2f m as built' % (a[0] / 1e6, a[2], bb[0] / 1e6, bb[2]))
    out.update(spare=sp, n_mean=n1, n_worst=n2, n_mean_b=sp * 86400 / (mean + 6.8e6), n_worst_b=sp * 86400 / (wst + 6.8e6), site_mean=mean, site_worst=wst); rb.jsave(out, 'budget.json'); log.close()


PARTS = dict(WAYS=part_ways, BOX=part_box, LOOP=part_loop, BUDGET=part_budget)
if __name__ == '__main__':
    for p in [a.upper() for a in sys.argv[1:]] or list(PARTS):
        t0 = time.time(); PARTS[p](); print('   part %s: %.1f min' % (p, (time.time() - t0) / 60), flush=True)
