#!/usr/bin/env python3
"""
Round 45, Parts F and G5: the sled's cold (hydrogen and nitrogen), and the heaviest spacecraft at each release speed.
Book: Orbital Ring Engineering, Volume I: Chapters 7, 10 and 16 (a study; no default is changed, the book is not edited).
Run: python tools/round45_cold_and_heaviest.py [part ...]
     parts: F1 F2 F3 F4 F5 F6 G5 (default: all of these, in that order; F2 to F6 read what F1 kept)
Environment: R45_EXTRA_20K_KW   heat in the 20 K parts from Parts C and D of the round (kW, the whole sled), default 0
             ORBITAL_RING_ALT_KM, ORBITAL_RING_CABLE, ORBITAL_RING_HW_KGM (the ring, through ring_altitude.py)

Brief: Vol_III/Claude_Code_instructions_round45_ladder_verification_2026-12-15.md (Part F, and Part G item 5).
Report: runs/round45_logs/section_F_G5.md (to be merged into docs/round45_ladder_verification_2026-12.md).
Logs: runs/round45_logs/partF*.txt, partG5*.txt and their json.  The other parts of the round are in
tools/round45_ladder_check.py.

Uses the tools of rounds 35, 40, 42 and 44 as they stand:
  round 42   design() (the carried ladder: two walls, 50 mm of room, split magnets 0.5 m high every 2 m, tape A at
             20 K), its Track (the push back against the offset, the heat in a cell), the looked-up tapes
  round 44   tape_a(T) (tape A at any temperature), carried() (Paul's fed floor), the looked-up figures for
             insulation, straps and cold plants, cp_tape()
  round 40   launch() (one run of lsm_simulation.py), a_net(), a_rest(), fine_pass() (round 35's fine model of a pass)
  round 35   SledShape (the plan of the compensation tracks' pull, Section 7.7) and pass_case (the fine model)
New here (formulas V1 to V12 in the report):
  the same windings at another temperature   the current they carry at their own field, and the push that leaves (V1)
  the heat into the cold with looked-up figures, the hydrogen and the nitrogen it boils (V2, V3)
  the vented gas: where it goes, its pressure near a vent, its push (V4 to V6)
  a bladder for the boiled gas (V7)
  the water, the power and the oxygen for the hydrogen (V8)
  the heaviest spacecraft at each release speed, the parked limit, the compensation tracks, and the sled as it leaves
  the station (V9 to V12)
Nothing of a launch's thrust or profile is assumed: every speed, time and distance is read from a run of
lsm_simulation.py.  Every outside figure is looked up: runs/round45_logs/lookup_cold.md (K1 to K18) and
lookup_materials.md (items 7, 9, 10, 11), and round 44's lookup_cryo.md (C3, C11, C18, C19).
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

import numpy as np

import round44_fed_floor as r44

r43 = r44.r43
r42, r40, r37 = r44.r42, r44.r40, r44.r37
LOGS = os.path.join(ROOT, 'runs', 'round45_logs')
os.makedirs(LOGS, exist_ok=True)
MU0, G0 = r43.MU0, r43.G0
M_SC, L_SLED, L_RING = r43.M_SC, r43.L_SLED, r43.L_RING
M_REST, L_CRAFT, ZONE, U_REL, V_ZERO = r43.M_REST, r43.L_CRAFT, r43.ZONE, r43.U_REL, r43.V_ZERO
V_CAS, V_ORB = r40.V_CAS, r40.V_ORB
HALF, RATIO, AL = r42.HALF, r42.RATIO, r42.AL
a_net, a_rest = r40.a_net, r40.a_rest
trapz = getattr(np, 'trapezoid', None) or np.trapz


class Log(r37.Log):
    def __init__(self, name):
        self.path = os.path.join(LOGS, name)
        self.f = open(self.path, 'w', encoding='utf-8')
        self('%s   (tools/round45_cold_and_heaviest.py, %s)' % (name, time.strftime('%Y-%m-%d %H:%M')))


def jsave(obj, name):
    json.dump(obj, open(os.path.join(LOGS, name), 'w'), indent=1, default=float)


def jload(name, folder=None):
    return json.load(open(os.path.join(folder or LOGS, name)))


# ----------------------------------------------------------------------------------------------------------------------
# LOOKED-UP FIGURES.  K..: runs/round45_logs/lookup_cold.md.  M..: runs/round45_logs/lookup_materials.md (its item).
# C..: runs/round44_logs/lookup_cryo.md.  Nothing here is from memory.
# ----------------------------------------------------------------------------------------------------------------------
R_GAS = 8.314462618                 # J/mol/K, 2022 CODATA [K4]
MOL = dict(H2=2.01588e-3, N2=28.0134e-3, H2O=18.0153e-3, O2=31.9988e-3)      # kg/mol, NIST WebBook [K3]
# parahydrogen at 101.325 kPa, NIST WebBook fluid data [K2] (liquid in store is para; the boiled vapour is para)
H2 = dict(T_boil=20.271, h_fg=446.07e3, rho_liq=70.828, rho_vap=1.3386, rho_77=0.31960, rho_300=0.081841,
          dh_70=536.0e3, dh_77=615.3e3, dh_300=4009.7e3, dh_300_normal=3509.6e3, cp_70=11.131e3, T_triple=13.803)
# nitrogen, NIST WebBook fluid data [K1]
N2 = dict(T_boil=77.355, h_fg=199.18e3, rho_liq=806.08, rho_vap=4.6121, rho_300=1.1382, dh_300=234.03e3, cp=1.04e3,
          T_triple=63.151, p_triple=12.520e3, p_65=17.404e3, h_fg_65=213.57e3, rho_liq_65=859.60, p_70=38.545e3, h_fg_70=208.07e3, rho_liq_70=838.51)
ELEC_KWH = 55.0                     # kWh for a kg of hydrogen, PEM or alkaline system, 2022 status [K10; M10 A]
ELEC_MIN_KWH = 39.39                # kWh/kg, the least (higher heating value), worked from NIST's enthalpy of formation of water [K3, derived]
WATER_PLANT = 3.78 * 3.785          # kg of water for a kg of hydrogen as plants use it: 3.78 US gallons [K10]; 3.785 L in a gallon [definition]
LIQ_H2_KWH = (10.0, 13.0)           # kWh/kg, hydrogen liquefiers that exist [M10 B: DOE record 9013]
LIQ_H2_BEST = 6.5                   # kWh/kg, a design study of a large plant [K13, IDEALHY]
LIQ_H2_IDEAL = 3.9                  # kWh/kg, the least, with the change to para [M10 B; K12]
LIQ_N2_KWH = 0.4307                 # kWh/kg, an optimised industrial cycle, a simulation and not a plant [K14]; a measured plant figure NOT FOUND
LIQ_N2_IDEAL = 0.2136               # kWh/kg, worked from NIST enthalpy and entropy [K1, derived]
KAPTON = dict(s_78=317.2e6, s_298=208.1e6, dens=1420.0, perm_h2=38000e-6)     # Pa (the weaker direction) [K16], kg/m3 [K15], m3/(m2 day MPa) of hydrogen through 25 um at 23 C [K15]
ZYLON = dict(strength=997e2, areal=0.157)       # N/m of width and kg/m2, an airship hull laminate [K18]
PASCHEN_H2 = dict(v_min=290.0, pd_min=1.60, pd_3kv=(0.40, 0.48))             # V, Pa m [K5]; the least pressure x distance at which 3 kV strikes, Pa m [K5 and K6, bracketed]
PASCHEN_N2 = dict(v_min=280.0, pd_min=0.80, pd_3kv_below=0.27)                # V, Pa m [K7]; the 3 kV figure NOT FOUND: it is below 0.27 Pa m
P_AMBIENT = (1.3e-8, 6.7e-6)        # Pa, the neutral gas at about 500 km: 1e-10 to 5e-8 Torr [M7 A, NASA-HDBK-4006A]; 700 km NOT FOUND, it is less
SAFETY = 4.0                        # a film or fabric works at a quarter of its strength [ASSUMED; a factor of 4.0 for an inflatable's restraint was seen as a snippet only, M11]
# round 44's looked-up figures for insulation and straps (lookup_cryo.md C3, C11, C18, C19), used as they stand
MLI_WARM, MLI_COLD, MLI_DIRECT = r44.MLI_WARM, r44.MLI_COLD, r44.MLI_DIRECT
K_INT, K_INT_77, STRAP_STRESS, STRAP_LEN = r44.K_INT, r44.K_INT_77, r44.STRAP_STRESS, r44.STRAP_LEN
K_77_300 = 149.0                    # W/m, a glass and epoxy band's conductivity summed from 77 K to 300 K [C11, as round 44 uses it]
# the book
CAP_TRACK, RATE_TRACK, HALF_CASING = 245.5e3, 341e3, 47.5e3       # N/m, a casing support track: its cap, its rating, its half of the casing (Table 7.3)
COMP_RATE = 287e3                   # N/m, one compensation track at its rating (Table 7.3); a pair is twice this
ALLOW_KGM = 50000.0                 # kg on a meter under a standing load (Sections 7.6 and 16.2)
MISSIONS = (('Transfer to geosynchronous orbit', 9.8e3), ('Transfer to the Moon', 10.5e3), ('Mars, minimum energy', 11.0e3), ('Mars, fast transit', 12.0e3),
            ('Crewed limit of 3 g', 16.3e3), ('Cargo, 30 km/s over the casing', 30.5e3))       # Table 10.1: release velocities in space
SPEEDS = r40.SPEEDS                 # 10.5, 12, 15.8, 20, 25, 30 km/s over the casing (round 40 Part B)
V_HAND = 120.0                      # m/s: the speed at which the ladders have taken all of the weight from the fed floor (round 44 Part E)
DT_PASS = r42.DT_TRACK / 5          # 20 K: the most a pass may warm the ladder at low speed (round 42's rule) [ASSUMED there]
Q_EXTRA = float(os.environ.get('R45_EXTRA_20K_KW', '0')) * 1e3     # W into the 20 K parts from Parts C and D of this round (the whole sled)
CRYOGENS = (('hydrogen, 20 K', 20.0), ('nitrogen pumped down, 65 K', 65.0), ('nitrogen, 70 K', 70.0), ('nitrogen boiling at one atmosphere, 77 K', 77.0))

# ----------------------------------------------------------------------------------------------------------------------
# HELPERS
# ----------------------------------------------------------------------------------------------------------------------
_KEEP = {}


def ladder():
    """Round 42's carried ladder (Part D, section 3) and the magnets along the rest of the sled, as that round sized them."""
    if 'd' not in _KEEP:
        _KEEP['d'] = r42.design(r42.SST_20)
        _KEEP['db'] = r42.design(r42.SST_20, load_kgm=M_REST)
    return _KEEP['d'], _KEEP['db']


def curve(d, v):
    """The ladders' push back (N on each meter of track, all walls) against the offset d['zs'], at the speed v, for the windings as built."""
    key = ('c', round(d['NI']), round(v, 3))
    if key not in _KEEP:
        _KEEP[key] = r42.lift_curve(d['T'], v, d['zs']) * d['n_fin']
    return _KEEP[key]


def top(d, v):
    return float(curve(d, v).max())


def derate(I_built, B_built, tape):
    """V1.  The share x of their built ampere-turns that the same turns carry with another tape limit: the field in the
    winding goes with the current (no iron), and the tape stays at half of its limit at that field."""
    lo, hi = 0.0, 3.0
    for _ in range(60):
        x = 0.5 * (lo + hi)
        if x * I_built <= HALF * tape(max(x * B_built, 1e-3)):
            lo = x
        else:
            hi = x
    return lo


def ride(d, v, q, x=1.0, length=ZONE):
    """Where the magnets ride when the ladders have to give q (N/m) at the speed v with the windings at the share x of
    their built current, the warming of a cell in that pass (K) and the drag (N on the length).  The push and the heat at a
    given offset both go as x squared (round 42's circuit model is linear in the magnets' current).  None: not held."""
    L = curve(d, v)
    k = int(np.argmax(L))
    need = q / (x * x)
    if need > L[k]:
        return None
    z = float(np.interp(need, np.concatenate([[0.0], L[:k + 1]]), np.concatenate([[0.0], d['zs'][:k + 1]])))
    o = d['T'].solve(v, z)
    return dict(z=z, dT=o['heat'] * x * x * length / v / (d['T'].kg * AL['c']), drag=o['drag'] * x * x * d['n_fin'] * length, share=need / L[k])


def warm(d, db, v, craft_kg, x=1.0, xb=1.0, zone=L_CRAFT):
    """The warming of a cell of the ladder (K) when the whole sled passes at v below the orbital velocity: from the
    magnets under the craft, and from the magnets along the rest of the sled.  None where the ladders cannot hold."""
    a = abs(a_net(v))
    rc = ride(d, v, (craft_kg / zone + M_REST + d['m_mag']) * a, x)
    rb = ride(db, v, (M_REST + db['m_mag']) * a, xb, L_SLED - ZONE)
    if rc is None or rb is None:
        return None
    return dict(craft=rc['dT'], rest=rb['dT'], z=rc['z'], share=rc['share'], drag=rc['drag'] + rb['drag'])


HAND_GRID = (120.0, 150.0, 200.0, 300.0, 400.0, 500.0, 700.0, 1000.0, 1500.0, 2000.0, 3000.0, 4000.0, 5000.0, 6000.0)


def hand_over(d, db, craft_kg, x=1.0, xb=1.0, rest=True):
    """The lowest speed of HAND_GRID from which the ladders hold the weight with RATIO in hand and a pass warms a cell by
    no more than DT_PASS.  rest: count the magnets along the rest of the sled as well."""
    for v in HAND_GRID:
        a = abs(a_net(v))
        if x * x * top(d, v) < RATIO * (craft_kg / L_CRAFT + M_REST + d['m_mag']) * a:
            continue
        if xb * xb * top(db, v) < RATIO * (M_REST + db['m_mag']) * a:
            continue
        w = warm(d, db, v, craft_kg, x, xb)
        if w is not None and w['craft'] + (w['rest'] if rest else 0.0) <= DT_PASS:
            return v, w
    return None, None


def bisect(f, lo, hi, n=50):
    """The largest value in (lo, hi) for which f is true (f true at lo)."""
    for _ in range(n):
        mid = 0.5 * (lo + hi)
        if f(mid):
            lo = mid
        else:
            hi = mid
    return lo


def v_for_a(a):
    """The speed over the casing above the orbital velocity at which the outward acceleration is a (from the design launch's series)."""
    return bisect(lambda v: a_net(v) <= a, V_ZERO, U_REL)


def sled_of(kind):
    """The sled along its length (kg/m) and the magnets under the craft over that (kg), as the rounds before ran them."""
    if kind == 'ladders':
        J = jload('partD.json', r42.LOGS)
        return J['sled_kgm'], J['extra']
    c = r44.carried()
    return M_REST + 5.0, (c['m_sled'] - 5.0) * ZONE


def fmt_t(kg):
    return '%7.0f' % (max(kg, 0.0) / 1e3)


# ----------------------------------------------------------------------------------------------------------------------
# PART F1: one set of magnets, two cryogens
# ----------------------------------------------------------------------------------------------------------------------
def part_f1():
    log = Log('partF1_two_cryogens.txt')
    d, db = ladder()
    a0 = a_rest()
    D = r40.design_series()
    log('Part F item 1.  One set of magnets, two cryogens.  The windings are round 42\'s carried ones, built for tape A at 20 K: under the craft %.2f MA-turns,' % (d['NI'] / 1e6))
    log('%.1f T at the most in the winding, %.0f tapes in a winding at %.0f A each (half of %.0f A), %.0f kg on each meter; along the rest of the sled %.3f MA-turns,' % (
        d['B_peak'], d['n_tape'], HALF * d['Ic'], d['Ic'], d['m_mag'], db['NI'] / 1e6))
    log('%.1f T, %.0f tapes at %.0f A, %.0f kg on each meter.  FORMULA V1: the same turns at another temperature carry the share x of that current, with the' % (db['B_peak'], db['n_tape'], HALF * db['Ic'], db['m_mag']))
    log('tape at half of its limit at the field it then lies in; the field goes with the current.  The ladders\' push goes as x squared (round 42).')
    log('Tape A away from 20 and 30 K is round 44\'s tape_a(): it falls with temperature as the repository\'s 2019 sample was measured to fall [ASSUMED the same fall].')
    log('The margin is round 42\'s: the most the ladders can push is %.2f times the load.' % RATIO)
    log()
    log('   Tape A, amperes for 12 mm at its limit:   %s' % '  '.join('%5.1f T' % B for B in (0.5, 1.0, 2.0, 3.0, 5.0, 9.3)))
    for name, Tk in CRYOGENS:
        tp = r44.tape_a(Tk)
        log('   %-42s %s' % (name, '  '.join('%7.0f' % tp(B) for B in (0.5, 1.0, 2.0, 3.0, 5.0, 9.3))))
    log()
    log('1. THE CURRENT THE WINDINGS CAN CARRY, AND THE PUSH THAT LEAVES (the push at 30 km/s, both walls).')
    log('   %-42s | %6s %8s %7s %9s %10s | %6s %8s %9s' % ('', 'x', 'A/tape', 'T', 'MA-turns', 'push kN/m', 'x', 'A/tape', 'push kN/m'))
    log('   %-42s | %43s | %25s' % ('', 'under the craft', 'along the rest of the sled'))
    rows = {}
    for name, Tk in CRYOGENS:
        tp = r44.tape_a(Tk)
        x = derate(HALF * d['Ic'], d['B_peak'], tp)
        xb = derate(HALF * db['Ic'], db['B_peak'], tp)
        rows[name] = dict(T=Tk, x=x, xb=xb, I=x * HALF * d['Ic'], B=x * d['B_peak'], NI=x * d['NI'], push=x * x * d['L_peak'], push_b=xb * xb * db['L_peak'], Ib=xb * HALF * db['Ic'])
        log('   %-42s | %6.3f %8.0f %7.2f %9.3f %10.0f | %6.3f %8.0f %9.2f' % (name, x, x * HALF * d['Ic'], x * d['B_peak'], x * d['NI'] / 1e6, x * x * d['L_peak'] / 1e3, xb, xb * HALF * db['Ic'], xb * xb * db['L_peak'] / 1e3))
    log('   The loads: under the 5,000 t craft %.0f kN/m at the release and %.0f kN/m of weight at rest; along the rest of the sled %.1f and %.2f kN/m.' % (
        d['load'] / 1e3, (M_SC / L_CRAFT + M_REST + d['m_mag']) * a0 / 1e3, db['load'] / 1e3, (M_REST + db['m_mag']) * a0 / 1e3))
    log()
    # ---- the heaviest craft at each release speed
    log('2. THE HEAVIEST SPACECRAFT AT EACH RELEASE SPEED (tonnes, on the 200 m zone).  Three things limit it: the pull at the release (FORMULA V9); the weight,')
    log('   which the ladders carry from %.0f m/s (round 44 Part E) to the orbital velocity; and the heat that the weight leaves in the ladder at %.0f m/s, at most' % (V_HAND, V_HAND))
    log('   %.0f K in a pass (round 42\'s rule), counted for the craft\'s %.0f m of magnets and for the other %.0f m of the sled together.' % (DT_PASS, ZONE, L_SLED - ZONE))
    log('   The ladders\' largest push at each speed (kN/m, windings as built): %s' % ', '.join('%.0f m/s %.0f' % (v, top(d, v) / 1e3) for v in (V_HAND, 300.0, 1000.0, 3000.0, 10500.0, 30000.0)))
    spd = [(('%.1f km/s' % (v / 1e3)), v) for v in SPEEDS]
    log('   %-42s | %s | %9s %9s | %12s' % ('', ' '.join('%9s' % s for s, _ in spd), 'by weight', 'by heat', 'rest holds to'))
    log('   %-42s | %s | %9s %9s | %12s' % ('outward acceleration, g', ' '.join('%9.2f' % (a_net(v) / G0) for _, v in spd), '', '', 'km/s'))
    for name, Tk in CRYOGENS:
        r = rows[name]
        x, xb = r['x'], r['xb']
        rel = [(x * x * top(d, v) / (RATIO * a_net(v)) - M_REST - d['m_mag']) * L_CRAFT for _, v in spd]
        wgt = min((x * x * top(d, v) / (RATIO * abs(a_net(v))) - M_REST - d['m_mag']) * L_CRAFT for v in (V_HAND, 300.0, 1000.0, 3000.0))

        def cool(m):
            w = warm(d, db, V_HAND, m, x, xb)
            return w is not None and w['craft'] + w['rest'] <= DT_PASS

        def cool_c(m):
            w = warm(d, db, V_HAND, m, x, xb)
            return w is not None and w['craft'] <= DT_PASS
        heat = bisect(cool, 0.0, 2e8) if cool(0.0) else -1.0
        heat_c = bisect(cool_c, 0.0, 2e8) if cool_c(0.0) else -1.0
        w0 = warm(d, db, V_HAND, 0.0, x, xb)
        # the rest of the sled: the outward acceleration its own magnets hold, and so the fastest release
        a_b = xb * xb * db['L_peak'] / (RATIO * (M_REST + db['m_mag']))
        ok_w = xb * xb * top(db, V_HAND) >= RATIO * (M_REST + db['m_mag']) * abs(a_net(V_HAND))
        v_b = U_REL if a_b >= a_net(U_REL) else v_for_a(a_b)
        v5 = None
        if min(wgt, heat) >= M_SC:
            f5 = lambda v: (x * x * top(d, max(v, 8000.0)) / (RATIO * max(a_net(v), 1e-9)) - M_REST - d['m_mag']) * L_CRAFT >= M_SC
            v5 = U_REL if f5(U_REL) else bisect(f5, V_ZERO + 50.0, U_REL)
        r.update(rel=rel, by_weight=wgt, by_heat=heat, by_heat_craft_only=heat_c, a_bare=a_b, v_bare=v_b, bare_weight_ok=bool(ok_w), v_5000=v5, warm_empty=w0)
        log('   %-42s | %s | %9s %9s | %12s' % (name, ' '.join('%9s' % fmt_t(m_) for m_ in rel), fmt_t(wgt), fmt_t(heat) if heat >= 0 else 'none', ('%.1f' % (v_b / 1e3)) if ok_w else 'not at rest'))
    log('   ("by weight": the craft whose weight the ladders push back with %.2f in hand at %.0f m/s; "by heat": the craft whose pass at %.0f m/s warms a cell by' % (RATIO, V_HAND, V_HAND))
    log('   %.0f K; "rest holds to": the release speed up to which the magnets along the rest of the sled hold the sled\'s own %.0f kg/m.  A craft is the least of' % (DT_PASS, M_REST))
    log('   its column, "by weight" and "by heat".)')
    for name, Tk in CRYOGENS:
        r = rows[name]
        w0 = r['warm_empty']
        log('   %-42s the heaviest craft by heat with only the craft\'s magnets counted (rounds 42 and 44): %s t.  The sled with no craft warms a cell by %s at %.0f m/s.' % (
            name, fmt_t(r['by_heat_craft_only']).strip() if r['by_heat_craft_only'] >= 0 else 'none', ('%.0f K (%.0f K of it from the rest of the sled)' % (w0['craft'] + w0['rest'], w0['rest'])) if w0 else 'NOT HELD', V_HAND))
    log()
    # ---- the hand-over speed for chosen craft
    log('3. THE SPEED FROM WHICH THE LADDERS CAN CARRY THE WEIGHT (margin %.2f, a pass warms a cell by no more than %.0f K, the whole sled counted), and so how far the' % (RATIO, DT_PASS))
    log('   fed floor at the loading place has to reach.  The distance is read from the launch of that craft (SIM).')
    kgm, extra = sled_of('ladders')
    log('   %-42s | %s' % ('', ' | '.join('%22s' % ('%d t' % m_) for m_ in (1000, 2000, 3000, 5000))))
    hand = {}
    for name, Tk in CRYOGENS:
        r = rows[name]
        cells = []
        for m_ in (1000.0, 2000.0, 3000.0, 5000.0):
            vh, w = hand_over(d, db, m_ * 1e3, r['x'], r['xb'])
            if vh is None:
                cells.append('%22s' % 'not held'); hand['%s|%d' % (name, m_)] = None
                continue
            L = r40.launch(15.8e3, mass_t=m_, sled_kgm=kgm, extra_t=extra / 1e3, brake=True, csv_out=True)
            xh = float(np.interp(vh, L['s_v'], L['s_x']))
            hand['%s|%d' % (name, m_)] = dict(v=vh, x=xh, dT=w['craft'] + w['rest'])
            cells.append('%22s' % ('%.0f m/s, %.1f km' % (vh, xh / 1e3)))
        log('   %-42s | %s' % (name, ' | '.join(cells)))
    log('   (the speed is the first of %s m/s that passes.)' % ', '.join('%.0f' % v for v in HAND_GRID))
    log()
    # ---- against Table 10.1
    log('4. AGAINST THE BOOK\'S RANGE OF MISSIONS (Table 10.1; velocities in space, the sled\'s speed over the casing is %.3f km/s less).  The heaviest craft, tonnes,' % (V_CAS / 1e3))
    log('   that the ladders push back with %.2f in hand: the least of the pull at the release and the weight.  The heat at low speed is item 3: it sets where the' % RATIO)
    log('   ladders can take the weight over, not the craft.  And whether the rest of the sled holds, with its magnets as built.')
    log('   %-34s %9s %8s | %s' % ('mission', 'release', 'g', ' | '.join('%-16s' % n.split(',')[0][:16] + '%6s' % ('%.0f K' % T_) for n, T_ in CRYOGENS)))
    mis = {}
    for mname, vs in MISSIONS:
        v = min(vs - V_CAS, U_REL)
        a = a_net(v)
        cells = []
        for name, Tk in CRYOGENS:
            r = rows[name]
            m_rel = (r['x'] ** 2 * top(d, v) / (RATIO * a) - M_REST - d['m_mag']) * L_CRAFT
            m_ = min(m_rel, r['by_weight'])
            ok = r['bare_weight_ok'] and v <= r['v_bare'] + 1.0
            mis['%s|%s' % (mname, name)] = dict(v=v, a=a, craft=m_, by=('release' if m_rel <= r['by_weight'] else 'weight'), rest_ok=bool(ok))
            cells.append('%22s' % (('%s t%s%s' % (fmt_t(m_).strip(), '*' if m_rel > r['by_weight'] else '', '' if ok else ' (rest: no)'))))
        log('   %-34s %7.1f km/s %6.2f | %s' % (mname, vs / 1e3, a / G0, ' | '.join(cells)))
    log('   (*: the weight is the limit, not the pull at the release.  "rest: no": the magnets along the rest of the sled, as built, do not hold the sled itself')
    log('   with %.2f in hand, at that release or at %.0f m/s.)' % (RATIO, V_HAND))
    log()
    # ---- what the rest of the sled needs, and windings sized for nitrogen
    log('5. WHAT WOULD LET NITROGEN GO FURTHER.')
    log('   a. The rest of the sled.  Its magnets are light (%.0f kg/m, %.0f t in all).  More tape in them moves "rest holds to" at little cost; sized for nitrogen' % (db['m_mag'], db['m_mag'] * (L_SLED - ZONE) / 1e3))
    log('      alone they are (round 42\'s design(), the load the sled\'s own %.0f kg/m, the release at the speed given):' % M_REST)
    alt = {}
    for name, Tk in CRYOGENS[1:]:
        cells = []
        for v in (10.5e3, 12e3, 15.8e3, 30e3):
            a_size = max(a_net(v), a0 * top(d, v) / top(d, V_HAND))
            q = r42.design(r44.tape_a(Tk), load_kgm=M_REST, a=a_size, v=v)
            alt['rest|%s|%d' % (name, v)] = None if q is None else dict(m_mag=q['m_mag'], NI=q['NI'], B=q['B_peak'])
            cells.append('%.1f km/s: %s' % (v / 1e3, 'does not close' if q is None else '%.0f kg/m (%.0f t)' % (q['m_mag'], q['m_mag'] * (L_SLED - ZONE) / 1e3)))
        log('      %-42s %s' % (name, ';  '.join(cells)))
    log('   b. The magnets under the craft, sized for nitrogen alone, for the 5,000 t craft (round 42\'s design() with tape A at that temperature):')
    for name, Tk in CRYOGENS[1:]:
        cells = []
        for v in (10.5e3, 12e3, 15.8e3, 20e3):
            a_size = max(a_net(v), a0 * top(d, v) / top(d, V_HAND))
            q = r42.design(r44.tape_a(Tk), a=a_size, v=v)
            alt['craft|%s|%d' % (name, v)] = None if q is None else dict(m_mag=q['m_mag'], NI=q['NI'], B=q['B_peak'], tape_km=q['tape_km'])
            cells.append('%.1f km/s: %s' % (v / 1e3, 'does not close' if q is None else '%.0f kg/m, %.1f T' % (q['m_mag'], q['B_peak'])))
        log('      %-42s %s' % (name, ';  '.join(cells)))
    log('      (sized for the larger of the pull at that release and the weight at %.0f m/s; the heat at the hand-over is not in this sizing.)' % V_HAND)
    jsave(dict(rows=rows, hand=hand, missions=mis, alt=alt, built=dict(NI=d['NI'], B=d['B_peak'], n_tape=d['n_tape'], I=HALF * d['Ic'], m_mag=d['m_mag'], L_peak=d['L_peak'], load=d['load'],
               NI_b=db['NI'], B_b=db['B_peak'], n_tape_b=db['n_tape'], I_b=HALF * db['Ic'], m_mag_b=db['m_mag'], L_peak_b=db['L_peak'], load_b=db['load']),
               tops={str(v): top(d, v) for v in (V_HAND, 300.0, 1000.0, 3000.0, 10500.0, 30000.0)}), 'partF1.json')
    log.close()


# ----------------------------------------------------------------------------------------------------------------------
# PART F2: the hydrogen for an extreme launch, and the change from one cryogen to the other
# ----------------------------------------------------------------------------------------------------------------------
def cryostat(dd, length):
    """Round 42's own count of the cryostat's wall on each meter of sled (its Part E), times the length."""
    lm = dd['tau'] - dd['wm'] - 0.02
    per = 2 * (dd['wm'] + dd['wmy']) + 8 * r42.CRYO_WALL
    return 2 * dd['n_fin'] * per * 2 * (lm + dd['hm']) / dd['tau'] * length


def heat_in(d, db):
    """V2.  The heat into the cold (W, the whole sled) with round 44's looked-up figures: with no shield (all of it at
    20 K), and with a shield at nitrogen's temperature (a little at 20 K, the rest at the shield)."""
    out = {}
    for nm, dd, length in (('under the craft', d, ZONE), ('along the rest', db, L_SLED - ZONE)):
        area = cryostat(dd, length)
        A = RATIO * dd['load'] / STRAP_STRESS * length                    # m2 of strap in all
        out[nm] = dict(area=area, A_strap=A, bare_wall=MLI_DIRECT * area, bare_strap=A / STRAP_LEN * K_INT[20.0],
                       cold_wall=MLI_COLD * area, cold_strap=A / STRAP_LEN * K_INT_77[20.0], shield_wall=MLI_WARM * area, shield_strap=A / STRAP_LEN * K_77_300,
                       n2_wall=MLI_WARM * area, n2_strap=A / STRAP_LEN * K_INT[70.0])
    tot = {k: sum(out[n][k] for n in out) for k in out['under the craft']}
    tot.update(bare=tot['bare_wall'] + tot['bare_strap'], cold=tot['cold_wall'] + tot['cold_strap'], shield=tot['shield_wall'] + tot['shield_strap'], n2=tot['n2_wall'] + tot['n2_strap'])
    out['all'] = tot
    return out


def part_f2():
    log = Log('partF2_hydrogen_and_changeover.txt')
    d, db = ladder()
    J42 = jload('partE.json', r42.LOGS)['hydrogen']
    D42 = jload('partD.json', r42.LOGS)
    t_run = (D42['minutes'] + D42['b_min']) * 60.0
    H = heat_in(d, db)
    A = H['all']
    log('Part F item 2.  The hydrogen for an extreme launch (the 5,000 t craft to 30 km/s: launch %.1f min and braking %.1f min, SIM, round 42), and the change from' % (D42['minutes'], D42['b_min']))
    log('nitrogen to hydrogen and back.  FORMULA V2 and V3.')
    log()
    log('1. THE HEAT INTO THE COLD.  Round 42 took 1.25 W/m2 through the cryostat walls and glass and epoxy struts 0.10 m long at 100 MPa [all ASSUMED]: %.1f kW,' % (J42['Q'] / 1e3))
    log('   %.2f t of hydrogen.  Here it is with round 44\'s looked-up figures: insulation %.1f W/m2 from 300 K straight to the cold, %.1f W/m2 from 300 K to a shield' % (J42['kg'] / 1e3, MLI_DIRECT, MLI_WARM))
    log('   at nitrogen\'s temperature and %.2f W/m2 from the shield to the cold (measured on the LHC); straps of glass and epoxy at %.0f MPa for %.2f times the load,' % (MLI_COLD, STRAP_STRESS / 1e6, RATIO))
    log('   %.2f m long [ASSUMED], held at the shield\'s temperature part way where there is a shield.  Cryostat wall as round 42 counts it.' % STRAP_LEN)
    log('   %-18s %10s %11s | %21s | %21s | %21s' % ('', 'wall m2', 'straps cm2', 'no shield, to 20 K', 'shield: to 20 K', 'shield: to the shield'))
    log('   %-18s %10s %11s | %10s %10s | %10s %10s | %10s %10s' % ('', '', '', 'walls kW', 'straps kW', 'walls kW', 'straps kW', 'walls kW', 'straps kW'))
    for nm in ('under the craft', 'along the rest', 'all'):
        o = H[nm]
        log('   %-18s %10.0f %11.0f | %10.2f %10.2f | %10.3f %10.3f | %10.2f %10.2f' % (nm, o['area'], o['A_strap'] * 1e4, o['bare_wall'] / 1e3, o['bare_strap'] / 1e3, o['cold_wall'] / 1e3, o['cold_strap'] / 1e3, o['shield_wall'] / 1e3, o['shield_strap'] / 1e3))
    log('   From Parts C and D of this round (the ladder\'s field on the windings, currents in the cryostats): %.1f kW taken at 20 K (R45_EXTRA_20K_KW; 0 means not' % (Q_EXTRA / 1e3))
    log('   given to this tool).  Each kilowatt at 20 K through the %.0f minutes boils %.0f kg of hydrogen.' % (t_run / 60, 1e3 * t_run / H2['h_fg']))
    log()
    log('2. WHAT IT BOILS in one launch and its braking (%.0f minutes).  Hydrogen: %.1f kJ/kg to boil at %.1f K, and %.0f kJ/kg more if the vapour is warmed to 70 K on its way' % (t_run / 60, H2['h_fg'] / 1e3, H2['T_boil'], H2['dh_70'] / 1e3))
    log('   out (parahydrogen, NIST).  Nitrogen: %.1f kJ/kg at %.1f K.' % (N2['h_fg'] / 1e3, N2['T_boil']))
    cases = {}
    qa = (A['bare'] + Q_EXTRA) * t_run
    cases['a'] = dict(name='no shield, the vapour let go cold', h2=qa / H2['h_fg'], n2=0.0, Q20=A['bare'] + Q_EXTRA, Q77=0.0)
    cases['b'] = dict(name='no shield, the vapour warmed to 70 K by the leak', h2=qa / (H2['h_fg'] + H2['dh_70']), n2=0.0, Q20=A['bare'] + Q_EXTRA, Q77=0.0)
    qc = (A['cold'] + Q_EXTRA) * t_run
    cases['c'] = dict(name='a shield cooled with nitrogen', h2=qc / H2['h_fg'], n2=A['shield'] * t_run / N2['h_fg'], Q20=A['cold'] + Q_EXTRA, Q77=A['shield'])
    # a shield cooled by the hydrogen's own vapour: the flow m has to take the shield's heat as it warms from 20 K to 70 K
    m_sh = A['shield'] * t_run / H2['dh_70']
    cases['d'] = dict(name='a shield cooled by the hydrogen\'s own vapour', h2=max(m_sh, qc / H2['h_fg']), n2=0.0, Q20=A['cold'] + Q_EXTRA, Q77=A['shield'])
    log('   %-50s %12s %12s | %10s %10s | %12s' % ('', 'to 20 K, kW', 'shield, kW', 'hydrogen t', 'nitrogen t', 'liquid m3'))
    for k in 'abcd':
        c = cases[k]
        c['m3'] = c['h2'] / H2['rho_liq'] + c['n2'] / N2['rho_liq']
        log('   %s. %-47s %12.2f %12.2f | %10.3f %10.2f | %12.1f' % (k, c['name'], c['Q20'] / 1e3, c['Q77'] / 1e3, c['h2'] / 1e3, c['n2'] / 1e3, c['m3']))
    log('   (d: the vapour has to carry the shield\'s %.1f kW away as it warms from 20 to 70 K, and that takes more vapour than the winding boils: %.3f t against %.3f t.' % (A['shield'] / 1e3, m_sh / 1e3, qc / H2['h_fg'] / 1e3))
    log('   So the hydrogen is boiled to feed the shield.)  Round 42 had 1.3 t for case a and 0.6 t for case b.')
    log('   THE TANK.  Case a: %.1f m3 of liquid hydrogen.  Case c: %.2f m3 of hydrogen and %.1f m3 of nitrogen.  The sled carries 50 t of nitrogen now (lsm_config.py: 5 kg/m).' % (cases['a']['h2'] / H2['rho_liq'], cases['c']['h2'] / H2['rho_liq'], cases['c']['n2'] / N2['rho_liq']))
    log()
    # ---- nitrogen launches
    log('3. THE NITROGEN FOR THE OTHER LAUNCHES.  The same cryostats with the windings in nitrogen: %.1f kW through the walls and %.1f kW through the straps, %.1f kW.' % (A['n2_wall'] / 1e3, A['n2_strap'] / 1e3, A['n2'] / 1e3))
    kgm, extra = sled_of('ladders')
    F1 = jload('partF1.json')
    nrun = {}
    log('   For each mission of Table 10.1, the launch and braking of the heaviest craft that nitrogen at 65 K launches, 5,000 t at the most (Part F1; SIM,')
    log('   lsm_simulation.py), and the nitrogen that the magnets\' heat boils in that time (%.1f kJ/kg at 65 K, %.1f at 70 K):' % (N2['h_fg_65'] / 1e3, N2['h_fg_70'] / 1e3))
    log('   %-34s %10s %10s %10s %10s %12s %12s' % ('mission', 'craft t', 'launch', 'braking', 'laps', 'at 65 K, t', 'at 70 K, t'))
    for mname, vs in MISSIONS:
        m65 = F1['missions']['%s|%s' % (mname, 'nitrogen pumped down, 65 K')]
        if m65['craft'] <= 0:
            log('   %-34s %10s' % (mname, 'none')); continue
        mt = float(min(round(m65['craft'] / 1e3), 5000))
        L = r40.launch(m65['v'], mass_t=mt, sled_kgm=kgm, extra_t=extra / 1e3, brake=True)
        tt = (L['minutes'] + L['b_min']) * 60.0
        nrun[mname] = dict(craft_t=mt, minutes=L['minutes'], b_min=L['b_min'], laps=L['laps'], n2=A['n2'] * tt / N2['h_fg_65'], n2_70=A['n2'] * tt / N2['h_fg_70'], log=L['log'], rest_ok=m65['rest_ok'])
        log('   %-34s %10.0f %8.1f min %6.1f min %10.2f %12.2f %12.2f%s' % (mname, mt, L['minutes'], L['b_min'], L['laps'], nrun[mname]['n2'] / 1e3, nrun[mname]['n2_70'] / 1e3, '' if m65['rest_ok'] else '   (the rest of the sled does not hold as built)'))
    log('   For the %.0f minutes of the 30 km/s launch the same heat would boil %.2f t of nitrogen.  The sled\'s motor coils use 1.3 t of nitrogen in a launch (round 42).' % (t_run / 60, A['n2'] * t_run / N2['h_fg'] / 1e3))
    log()
    # ---- the changeover
    cold_kg = (d['m_mag'] * ZONE + db['m_mag'] * (L_SLED - ZONE)) / (1 + r37.STRUCT)
    dh = {}
    for T1 in (65.0, 70.0, 77.0):
        dh[T1] = sum(r44.cp_tape(20.5 + k_) for k_ in range(int(T1 - 20.0)))
    log('4. CHANGING FROM NITROGEN TO HYDROGEN AND BACK (FORMULA V3).  The cold mass: the tape, its formers and the cold parts of the cryostats, %.0f t (the magnets\'' % (cold_kg / 1e3))
    log('   %.0f t less their warm carriers) [ASSUMED all of it cold].  Its heat between 20 K and T, with the tape\'s own heat capacity for all of it (round 44\'s looked-up' % ((d['m_mag'] * ZONE + db['m_mag'] * (L_SLED - ZONE)) / 1e3))
    log('   copper and stainless steel) [ASSUMED for the formers]: %s.' % ', '.join('%.0f K %.2f kJ/kg' % (T1, dh[T1] / 1e3) for T1 in dh))
    chg = {}
    log('   %-28s %10s | %14s %16s | %14s %14s' % ('', 'heat, GJ', 'hydrogen t,', 'hydrogen t, the', 'in 1 hour, kW', 'by the leak'))
    log('   %-28s %10s | %14s %16s | %14s %14s' % ('', '', 'boiled only', 'vapour used too', '', 'alone, hours'))
    for T1 in (65.0, 70.0, 77.0):
        E = cold_kg * dh[T1]
        dhv = H2['dh_70'] * (T1 - 20.0) / 50.0 if T1 != 77.0 else H2['dh_77']
        chg[T1] = dict(E=E, h2_latent=E / H2['h_fg'], h2_all=E / (H2['h_fg'] + 0.5 * dhv), kW=E / 3600.0, leak_h=E / A['cold'] / 3600.0, leak_bare_h=E / A['bare'] / 3600.0)
        log('   cooling from %.0f K to 20 K     %10.2f | %14.2f %16.2f | %14.0f %14s' % (T1, E / 1e9, E / H2['h_fg'] / 1e3, chg[T1]['h2_all'] / 1e3, E / 3600.0 / 1e3, ''))
        log('   warming from 20 K to %.0f K     %10.2f | %14s %16s | %14.0f %14.0f (%.0f with no shield)' % (T1, E / 1e9, '', '', E / 3600.0 / 1e3, chg[T1]['leak_h'], chg[T1]['leak_bare_h']))
    log('   ("the vapour used too": the vapour leaves at the mean of the winding\'s temperature on the way down, so it takes half of its heat between 20 K and T as well.)')
    log('   Nitrogen freezes at %.2f K (%.1f kPa).  So the windings have to be above that before nitrogen goes back in, and every trace of nitrogen has to be out of' % (N2['T_triple'], N2['p_triple'] / 1e3))
    log('   the passages before hydrogen goes in, or it freezes there.  Nitrogen pumped down to 65 K stands at %.1f kPa, and at 70 K at %.1f kPa.' % (N2['p_65'] / 1e3, N2['p_70'] / 1e3))
    F1r = F1['rows']
    log('   THE CURRENT.  The windings are closed on themselves.  On hydrogen each tape carries %.0f A; at 70 K the same tape may carry %.0f A.  A winding that warmed' % (F1['built']['I'], F1r['nitrogen, 70 K']['I']))
    log('   to 70 K with its hydrogen current in it would go normal.  So the current is run down before the windings warm and run up after they are cold: leads or a')
    log('   flux pump on each winding, at every change.  NOT SIZED.')
    jsave(dict(heat={k: v for k, v in H.items()}, cases=cases, t_run=t_run, n2_missions=nrun, cold_kg=cold_kg, dh=dh, change=chg, extra_20K=Q_EXTRA, kg_per_kW=1e3 * t_run / H2['h_fg'], r42=J42), 'partF2.json')
    log.close()


# ----------------------------------------------------------------------------------------------------------------------
# PART F3: losing it to space
# ----------------------------------------------------------------------------------------------------------------------
def part_f3():
    log = Log('partF3_venting.txt')
    F2 = jload('partF2.json')
    D = r40.design_series()
    t_run = F2['t_run']
    R_ring = r40.R
    R_earth = R_ring - 700e3                     # the ring is 700 km up (the book)
    mu = r40.GM_EARTH
    v_esc = r40.V_ESC_RING
    log('Part F item 3.  Losing the boiled gas to space.  FORMULA V4 to V6.  The ring is at 700 km; the casing moves at %.0f m/s in space; the orbital velocity' % V_CAS)
    log('there is %.0f m/s and the escape velocity %.0f m/s.' % (V_ORB, v_esc))
    log()
    log('1. WHERE THE GAS GOES (V4).  Gas let out of the sled has the sled\'s speed.  Nothing holds it to the track, so it flies on as the spacecraft does at its release.')
    log('   Seen from the sled it falls away with the same acceleration that loads the sled\'s bearing: toward the Earth below the orbital velocity, outward above it.')
    log('   %12s %10s %14s | %14s %14s | %s' % ('sled, m/s', 'time, min', 'acceleration', 'after 0.1 s', 'after 1 s', 'where it ends up'))

    def perigee(v_space):
        a_ = 1.0 / (2.0 / R_ring - v_space ** 2 / mu)
        return 2.0 * a_ - R_ring
    v_re = bisect(lambda v: perigee(v + V_CAS) < R_earth + 120e3, 0.0, V_ZERO)       # below this the gas comes down into the air [120 km ASSUMED as the top of the air that stops it]
    marks = {}
    for v in (0.0, 1000.0, 3000.0, 5000.0, 6000.0, V_ZERO, 8000.0, v_esc - V_CAS, 15800.0, 30000.0):
        a = a_net(max(v, 1.0))
        vs = v + V_CAS
        if vs < V_ORB - 1.0:
            rp = perigee(vs)
            where = 'falls to the Earth' if rp < R_earth + 120e3 else 'an orbit that dips to %.0f km and comes back up to 700 km' % ((rp - R_earth) / 1e3)
        elif vs < v_esc - 1.0:
            a_ = 1.0 / (2.0 / R_ring - vs ** 2 / mu)
            where = ('stays level' if abs(vs - V_ORB) < 2.0 else 'an orbit from 700 km out to %.0f km, back at 700 km after %.1f hours' % ((2 * a_ - R_ring - R_earth) / 1e3, 2 * math.pi * math.sqrt(a_ ** 3 / mu) / 3600.0))
        else:
            where = 'leaves the Earth for good'
        marks['%.0f' % v] = dict(a=a, where=where)
        log('   %12.0f %10.1f %11.2f g %s | %12.2f m %12.1f m | %s' % (v, float(np.interp(v, D['v'], D['t'])) / 60, abs(a) / G0, 'in ' if a < 0 else 'out', 0.5 * abs(a) * 0.01, 0.5 * abs(a), where))
    t_orb = float(np.interp(V_ZERO, D['v'], D['t'])); t_re = float(np.interp(v_re, D['v'], D['t'])); t_esc = float(np.interp(v_esc - V_CAS, D['v'], D['t'])); t_end = float(D['t'][-1])
    log('   Of the design launch\'s %.1f minutes: %.1f min below %.0f m/s, where vented gas comes down into the air (its orbit dips under 120 km [ASSUMED]); %.1f min up to the' % (t_end / 60, t_re / 60, v_re, (t_orb - t_re) / 60))
    log('   orbital velocity, where it is left in a low orbit under the ring; %.1f min between the orbital and the escape velocity, where it goes out and comes back to' % ((t_esc - t_orb) / 60))
    log('   700 km one orbit later; and %.1f min (%.0f %%) above the escape velocity, where it never comes back.  The braking is the same in reverse.' % ((t_end - t_esc) / 60, 100 * (t_end - t_esc) / t_end))
    log('   "in": toward the Earth, which is toward the casing.  Below the orbital velocity gas let out on the sled\'s outer face falls back past the sled and the track.')
    log()
    # ---- the pressure near a vent
    log('2. THE PRESSURE NEAR A VENT, AND THE 3 kV ON THE RUNGS (V5).  The vapour leaves at about the shield\'s temperature, 70 K.  Its molecules then move at')
    T_v = 70.0
    vents = {}
    for gas, M_, name, kg in (('H2', MOL['H2'], 'hydrogen', F2['cases']['a']['h2']), ('N2', MOL['N2'], 'nitrogen', F2['heat']['all']['n2'] * t_run / N2['h_fg'])):
        Tg = T_v if gas == 'H2' else N2['T_boil']
        u = math.sqrt(8 * R_GAS * Tg / (math.pi * M_))
        mdot = kg / t_run
        p1 = mdot * R_GAS * Tg / (M_ * 2 * math.pi * 1.0 * u)                 # Pa at 1 m from one vent that takes all of it, into a half space
        pl = (mdot / L_SLED) * R_GAS * Tg / (M_ * math.pi * 1.0 * u)          # Pa at 1 m from a line of vents along the sled
        vents[gas] = dict(u=u, mdot=mdot, p1=p1, pl=pl, T=Tg, kg=kg)
        log('   %-9s %.0f m/s as a mean at %.0f K (V5).  %.2f t in %.0f minutes is %.0f g/s.  From one vent that takes all of it: %.2f Pa at 1 m, %.3f Pa at 3 m, %.4f Pa at 10 m.' % (
            name + ':', u, Tg, kg / 1e3, t_run / 60, mdot * 1e3, p1, p1 / 9, p1 / 100))
        log('             From vents all along the sled (%.1f mg/s on each meter): %.5f Pa at 1 m.' % (mdot / L_SLED * 1e6, pl))
    log('   The gas that is already there at this height: %.0e to %.0e Pa at about 500 km (NASA-HDBK-4006A); at 700 km it is less (NOT FOUND).' % P_AMBIENT)
    log('   WHAT 3 kV NEEDS TO STRIKE.  Hydrogen: the least voltage that strikes at all is %.0f V, at %.2f Pa m of pressure times distance.  3 kV strikes only above about' % (PASCHEN_H2['v_min'], PASCHEN_H2['pd_min']))
    log('   %.2f to %.2f Pa m (measured to 1.6 kV and a model above 40 kV; 3 kV lies between them).  The rung\'s middle is 0.125 m from a rail and the rails are 0.25 m' % PASCHEN_H2['pd_3kv'])
    pst = {}
    for dist in (0.125, 0.25):
        p_lo = PASCHEN_H2['pd_3kv'][0] / dist
        r1 = math.sqrt(vents['H2']['p1'] / p_lo)
        pst[dist] = dict(p=p_lo, r_one=r1, margin_line=p_lo / vents['H2']['pl'])
    log('   apart: so hydrogen at %.1f Pa or more across 0.125 m, or %.1f Pa or more across 0.25 m.  One vent that takes all of the hydrogen makes that within %.1f m' % (pst[0.125]['p'], pst[0.25]['p'], pst[0.25]['r_one']))
    log('   of itself.  Vents all along the sled stay %.0f times under it at 1 m.' % pst[0.25]['margin_line'])
    log('   Nitrogen: the least voltage is about %.0f V at %.2f Pa m.  Where 3 kV stops striking on the low side was NOT FOUND; it is below %.2f Pa m, which is %.1f Pa' % (PASCHEN_N2['v_min'], PASCHEN_N2['pd_min'], PASCHEN_N2['pd_3kv_below'], PASCHEN_N2['pd_3kv_below'] / 0.25))
    log('   across 0.25 m.  One vent for all of the nitrogen is at %.1f Pa at 1 m; vents along the sled are at %.5f Pa.' % (vents['N2']['p1'], vents['N2']['pl']))
    log()
    # ---- the push
    log('3. THE PUSH ON THE SLED (V6).  The most a gas can leave with is the speed that all of its heat gives it, the root of 2 x heat capacity x temperature.')
    push = {}
    for gas, cp, name in (('H2', H2['cp_70'], 'hydrogen'), ('N2', N2['cp'], 'nitrogen')):
        ue = math.sqrt(2 * cp * vents[gas]['T'])
        push[gas] = dict(ue=ue, F=vents[gas]['mdot'] * ue)
        log('   %-9s %.0f m/s at the most, and %.0f g/s: %.0f N.' % (name + ':', ue, vents[gas]['mdot'] * 1e3, push[gas]['F']))
    log('   The motor pushes with 13.88 MN at the release and the bearing carries 3,219 kN on each meter under the craft.  The vents\' push is nothing beside either,')
    log('   whichever way they point.')
    e_gas = 0.5 * F2['cases']['a']['h2'] * U_REL ** 2
    log('   The gas was brought up to speed by the motor before it was let go: at the most %.0f GJ for %.2f t let go at 30 km/s, of the launch\'s 4,612,000 GJ.' % (e_gas / 1e9, F2['cases']['a']['h2'] / 1e3))
    jsave(dict(marks=marks, v_reenter=v_re, t_orb=t_orb, t_re=t_re, t_esc=t_esc, t_end=t_end, vents=vents, strike={str(k): v for k, v in pst.items()}, push=push), 'partF3.json')
    log.close()


# ----------------------------------------------------------------------------------------------------------------------
# PART F4: catching it in a bladder
# ----------------------------------------------------------------------------------------------------------------------
def bladder(kg, M_, T, sigma_over_rho):
    """V7.  A long round bag that holds kg of gas at T: pressure x volume (J), and the least mass of its skin."""
    pV = kg / M_ * R_GAS * T
    return pV, 2.0 * pV / sigma_over_rho


def part_f4():
    log = Log('partF4_bladder.txt')
    F2 = jload('partF2.json')
    t_run = F2['t_run']
    aR = a_net(U_REL)
    kap = KAPTON['s_78'] / SAFETY / KAPTON['dens']
    zyl = ZYLON['strength'] / SAFETY / ZYLON['areal']
    log('Part F item 4.  Catching the boiled gas in a bladder on the sled.  FORMULA V7.')
    log('Skins: polyimide film (Kapton), %.0f MPa at 78 K in its weaker direction and %.0f MPa at 25 C, %.0f kg/m3; a fibre laminate made for airship hulls' % (KAPTON['s_78'] / 1e6, KAPTON['s_298'] / 1e6, KAPTON['dens']))
    log('(Zylon), %.0f N for each cm of width at %.0f g/m2.  Each works at a quarter of its strength [ASSUMED].  Film strength at 20 K: NOT FOUND.' % (ZYLON['strength'] / 100, ZYLON['areal'] * 1e3))
    log()
    gases = (('hydrogen, no shield (case a)', 'H2', F2['cases']['a']['h2']), ('hydrogen, nitrogen shield (case c)', 'H2', F2['cases']['c']['h2']),
             ('nitrogen of the shield (case c)', 'N2', F2['cases']['c']['n2']), ('nitrogen, a launch on nitrogen alone, 240 min', 'N2', F2['heat']['all']['n2'] * t_run / N2['h_fg']))
    out = {}
    log('1. THE VOLUME at one atmosphere (101.325 kPa), with NIST\'s densities, and the cross-section of a bag that runs the sled\'s 10 km.')
    log('   %-46s %9s | %-22s %10s %10s %12s' % ('', 'gas, t', 'kept at', 'kg/m3', 'm3', 'm2 on 10 km'))
    for name, g, kg in gases:
        rows = (('its boiling point', H2['rho_vap'], H2['T_boil']), ('77 K', H2['rho_77'], 77.0), ('300 K', H2['rho_300'], 300.0)) if g == 'H2' else (('its boiling point', N2['rho_vap'], N2['T_boil']), ('300 K', N2['rho_300'], 300.0))
        out[name] = dict(kg=kg, gas=g, vol={})
        for lab, rho, T in rows:
            V = kg / rho
            out[name]['vol'][lab] = dict(V=V, A=V / L_SLED, d=2 * math.sqrt(V / L_SLED / math.pi), T=T)
            log('   %-46s %9.3f | %-22s %10.4f %10.0f %12.2f  (a tube %.2f m across)' % (name, kg / 1e3, lab, rho, V, V / L_SLED, 2 * math.sqrt(V / L_SLED / math.pi)))
    log('   At a tenth of an atmosphere each volume is ten times larger, and the tube 3.2 times wider.')
    log()
    log('2. THE BAG\'S MASS (V7).  For a long round bag the skin\'s mass is 2 x pressure x volume x density / working stress, whatever its width and its pressure:')
    log('   a wider bag at a lower pressure needs the same skin.  So what counts is the gas\'s temperature.')
    log('   %-46s | %-10s %10s | %12s %12s' % ('', 'kept at', 'p x V, MJ', 'Kapton, t', 'laminate, t'))
    for name, g, kg in gases:
        M_ = MOL[g]
        out[name]['bag'] = {}
        for T in ((H2['T_boil'], 77.0, 300.0) if g == 'H2' else (N2['T_boil'], 300.0)):
            pV, mk = bladder(kg, M_, T, kap if T < 200 else KAPTON['s_298'] / SAFETY / KAPTON['dens'])
            _, mz = bladder(kg, M_, T, zyl)
            out[name]['bag']['%.0f' % T] = dict(pV=pV, kapton=mk, laminate=mz)
            log('   %-46s | %7.1f K %10.0f | %12.2f %12.2f' % (name, T, pV / 1e6, mk / 1e3, mz / 1e3))
    log('   (the Kapton figure at 300 K uses its strength at 25 C.  Seams, ends, fittings and the straps that hold the bag are not in these figures.)')
    log()
    name = 'hydrogen, no shield (case a)'
    kg = out[name]['kg']
    bag = out[name]['bag']['77']
    V77 = out[name]['vol']['77 K']
    r_ = V77['d'] / 2
    t_k = 101325.0 * r_ / (KAPTON['s_78'] / SAFETY)
    log('3. AT 12.6 g.  The gas and the bag are pulled outward with everything else on the sled.  For %.2f t of hydrogen kept at 77 K and one atmosphere in a tube' % (kg / 1e3))
    log('   %.2f m across along the 10 km: Kapton %.2f mm thick, %.1f t of skin.  The gas is %.3f kg and the skin %.2f kg on each meter: at %.1f m/s2 they pull outward' % (V77['d'], t_k * 1e3, bag['kapton'] / 1e3, kg / L_SLED, bag['kapton'] / L_SLED, aR))
    f_out = (kg + bag['kapton']) / L_SLED * aR
    dp = H2['rho_77'] * aR * V77['d']
    log('   with %.0f N on each meter, against the sled\'s own %.0f N (%.0f kg/m).  The gas\'s own weight at 12.6 g makes its pressure %.0f Pa higher on the outer' % (f_out, M_REST * aR, M_REST, dp))
    log('   side of the tube than on the inner, of 101,325 Pa.  So the bag is loaded by its own pressure, and 12.6 g adds nothing to that.  The straps that hold it to the')
    log('   sled carry %.0f N on each meter.  Below the orbital velocity the bag presses on the sled with %.0f N on each meter at the most.' % (f_out, (kg + bag['kapton']) / L_SLED * a_rest()))
    loss = KAPTON['perm_h2'] * 0.101325 * (math.pi * V77['d'] * L_SLED) * (t_run / 86400.0) * (25e-6 / t_k) * H2['rho_300'] * 300.0 / 273.15
    log('   Hydrogen through the skin: Kapton 25 um thick passes %.0f mL through a m2 in a day at one atmosphere and 23 C.  For this bag\'s %.0f m2 and thickness, in the' % (KAPTON['perm_h2'] * 0.101325 * 1e6, math.pi * V77['d'] * L_SLED))
    log('   %.0f minutes, that is about %.2f kg if it were at 23 C [the volume taken as at 0 C; ASSUMED].  Cold film passes less; by how much was NOT FOUND.' % (t_run / 60, loss))
    log()
    log('4. AT THE RESET.  The bag is emptied through a hose at the loading place.  Hydrogen goes to the station\'s liquefier or to the departing spacecraft as fuel;')
    log('   nitrogen goes back to the nitrogen plant.  Part F5 has what each is worth.')
    out['at_12g'] = dict(f_out=f_out, dp=dp, t_kapton=t_k, loss_kg=loss)
    jsave(out, 'partF4.json')
    log.close()


# ----------------------------------------------------------------------------------------------------------------------
# PART F5: what the ring has to supply
# ----------------------------------------------------------------------------------------------------------------------
def part_f5():
    log = Log('partF5_supply.txt')
    F2 = jload('partF2.json')
    w_st = MOL['H2O'] / MOL['H2']
    o_st = 0.5 * MOL['O2'] / MOL['H2']
    log('Part F item 5.  What the ring has to supply.  FORMULA V8.  Hydrogen is made at the loading station from water brought up the anchor lines; the oxygen goes')
    log('to the departing spacecraft.  Nitrogen is brought up the anchor lines.')
    log('Looked up: %.0f kWh of electricity for a kg of hydrogen (electrolysis plants as they are now, PEM or alkaline; the least possible is %.1f); %.3f kg of water' % (ELEC_KWH, ELEC_MIN_KWH, w_st))
    log('for a kg of hydrogen by the chemistry and %.1f kg as plants use it; %.3f kg of oxygen with each kg of hydrogen; %.0f to %.0f kWh to liquefy a kg in plants that' % (WATER_PLANT, o_st, LIQ_H2_KWH[0], LIQ_H2_KWH[1]))
    log('exist, %.1f in a design study, %.1f at the least.  Nitrogen: %.2f kWh to liquefy a kg (a simulated industrial cycle; a measured plant figure NOT FOUND),' % (LIQ_H2_BEST, LIQ_H2_IDEAL, LIQ_N2_KWH))
    log('%.2f at the least.' % LIQ_N2_IDEAL)
    log()
    liq = 0.5 * (LIQ_H2_KWH[0] + LIQ_H2_KWH[1])
    rows = {}
    log('1. HYDROGEN FOR ONE EXTREME LAUNCH, and for a day of seven of them (round 34\'s day; the rate at which extreme launches are made is Paul\'s to set).')
    log('   %-52s %9s | %9s %9s %10s | %12s %12s %10s' % ('', 'hydrogen', 'water', 'water as', 'oxygen', 'to split', 'to liquefy', 'as a mean'))
    log('   %-52s %9s | %9s %9s %10s | %12s %12s %10s' % ('', 't', 't', 'plants, t', 't', 'MWh', 'MWh', 'MW'))
    c70 = F2['change']['70.0'] if '70.0' in F2['change'] else F2['change'][70.0]
    for name, kg in (('a: no shield', F2['cases']['a']['h2']), ('b: no shield, the vapour used', F2['cases']['b']['h2']), ('c: nitrogen shield', F2['cases']['c']['h2']),
                     ('d: shield on the vapour', F2['cases']['d']['h2']), ('cool-down from 70 K, boiled only', c70['h2_latent']), ('cool-down from 70 K, vapour used', c70['h2_all'])):
        for n in (1, 7):
            k = kg * n
            rows['%s|%d' % (name, n)] = dict(h2=k, water=k * w_st, water_plant=k * WATER_PLANT, o2=k * o_st, split=k * ELEC_KWH, liq=k * liq, MW=k * (ELEC_KWH + liq) / 24.0 / 1e3)
            log('   %-52s %9.3f | %9.2f %9.2f %10.2f | %12.1f %12.1f %10.2f' % (name + (', one launch' if n == 1 else ', seven'), k / 1e3, k * w_st / 1e3, k * WATER_PLANT / 1e3, k * o_st / 1e3, k * ELEC_KWH / 1e3, k * liq / 1e3, k * (ELEC_KWH + liq) / 24.0 / 1e3))
    log('   ("as a mean": the electricity of that line spread over a day.  To liquefy: %.1f kWh/kg, the middle of the plants that exist.)' % liq)
    kg = F2['cases']['a']['h2']
    log('   IF THE HYDROGEN IS CAUGHT.  It comes back as cold gas and only has to be liquefied again: %.1f MWh for case a in place of %.1f MWh, and no water.  Caught' % (kg * liq / 1e3, kg * (ELEC_KWH + liq) / 1e3))
    log('   gas that is still cold is cheaper to liquefy than gas at 300 K; by how much is NOT WORKED OUT.  The oxygen then has to be made for its own sake.')
    log()
    A = F2['heat']['all']
    log('2. NITROGEN FOR A DAY OF THE OTHER LAUNCHES.  From Part F2 item 3, for each mission (magnets at 65 K), with the 1.3 t that the motor coils use (round 42):')
    log('   %-34s %12s %12s | %14s %14s | %16s' % ('mission', 'magnets, t', 'with motor', 'seven, lost, t', 'liquid, m3', 'caught: MWh to'))
    log('   %-34s %12s %12s | %14s %14s | %16s' % ('', 'a launch', 'coils, t', 'brought up', '', 'liquefy seven'))
    nrows = {}
    for mname, r in F2['n2_missions'].items():
        one = r['n2'] + 1300.0
        nrows[mname] = dict(one=one, seven=7 * one, m3=7 * one / N2['rho_liq'], MWh=7 * one * LIQ_N2_KWH / 1e3)
        log('   %-34s %12.2f %12.2f | %14.1f %14.1f | %16.2f' % (mname, r['n2'] / 1e3, one / 1e3, 7 * one / 1e3, 7 * one / N2['rho_liq'], 7 * one * LIQ_N2_KWH / 1e3))
    one30 = A['n2'] * F2['t_run'] / N2['h_fg'] + 1300.0
    log('   %-34s %12.2f %12.2f | %14.1f %14.1f | %16.2f' % ('(the 240 minutes of the 30 km/s launch)', (one30 - 1300.0) / 1e3, one30 / 1e3, 7 * one30 / 1e3, 7 * one30 / N2['rho_liq'], 7 * one30 * LIQ_N2_KWH / 1e3))
    log('   If the nitrogen is caught, what has to be brought up is what leaks.  For 2 percent lost at each fill [ASSUMED] that is a fiftieth of the "lost" column.')
    log('   The case c hydrogen launch also boils %.2f t of nitrogen in its shield.' % (F2['cases']['c']['n2'] / 1e3))
    jsave(dict(hydrogen=rows, nitrogen=nrows, w_st=w_st, o_st=o_st, liq=liq), 'partF5.json')
    log.close()


# ----------------------------------------------------------------------------------------------------------------------
# PART F6: the same for the sled magnets of Paul's fed floor
# ----------------------------------------------------------------------------------------------------------------------
def part_f6():
    log = Log('partF6_fed_floor.txt')
    c = r44.carried()
    a0 = a_rest()
    mg = math.sqrt(r44.RATE)
    log('Part F item 6.  The same for the sled magnets of Paul\'s fed floor, in less depth.  The floor is round 44\'s carried one (8 m wide, a pole every 2 m, lengths')
    log('closed, the casing\'s tape at 70 K in the track).  On the sled: %.2f MA-turns in a coil side, %.1f T, %.0f tapes at %.0f A, %.0f kg of magnets on each meter under' % (c['NIs'] / 1e6, c['Bs'], c['ns'], c['NIs'] / c['ns'], c['m_sled']))
    log('the craft (tape A at 20 K).  Load at the release %.0f kN/m.  Round 43\'s floor (4 m wide) had 100 kg/m; round 44 widened it.' % (c['q'] / 1e3))
    log()
    log('1. ONE SET OF MAGNETS, TWO CRYOGENS (V1).  The pull goes as the sled\'s current times the track\'s.  With the sled\'s current at the share x, the floor keeps')
    log('   its hold on the gap (the same kappa) only up to the share x squared of the load.  Heaviest craft, tonnes on the 200 m zone:')
    spd = [(('%.1f km/s' % (v / 1e3)), v) for v in SPEEDS]
    log('   %-42s %6s %8s %6s | %s | %9s' % ('', 'x', 'A/tape', 'T', ' '.join('%9s' % s for s, _ in spd), 'by weight'))
    rows = {}
    for name, Tk in CRYOGENS:
        x = derate(mg * c['NIs'] / c['ns'], mg * c['Bs'], r44.tape_a(Tk))
        rel = [(x * x * c['q'] / a_net(v) - M_REST - c['m_sled']) * L_CRAFT for _, v in spd]
        wgt = (x * x * c['q'] / a0 - M_REST - c['m_sled']) * L_CRAFT
        rows[name] = dict(T=Tk, x=x, rel=rel, by_weight=wgt)
        log('   %-42s %6.3f %8.0f %6.2f | %s | %9s' % (name, x, x * c['NIs'] / c['ns'], x * c['Bs'], ' '.join('%9s' % fmt_t(m_) for m_ in rel), fmt_t(wgt)))
    log('   The magnets along the rest of the sled are a few kg/m and are not sized in rounds 43 and 44 [5 kg/m ASSUMED there]; NOT SIZED here either.')
    log()
    log('   MAGNETS THAT RUN EVERY LAUNCH ON NITROGEN (round 44\'s floor() with the sled\'s tape at that temperature, the full load at 30 km/s):')
    only = {}
    for name, Tk in CRYOGENS:
        q = r44.carried(sled='A %.0f' % Tk)
        only[name] = None if q is None else dict(m_sled=q['m_sled'], NIs=q['NIs'], Bs=q['Bs'], m_track=q['m_track'])
        log('   %-42s %s' % (name, 'the windings do not close' if q is None else '%.0f kg/m under the craft (%.0f t more than at 20 K on the 240 m), %.2f MA-turns, %.1f T' % (
            q['m_sled'], (q['m_sled'] - c['m_sled']) * ZONE / 1e3, q['NIs'] / 1e6, q['Bs'])))
    qc = r44.carried(sled='casing 70 K')
    only['casing 70 K'] = None if qc is None else dict(m_sled=qc['m_sled'], NIs=qc['NIs'], Bs=qc['Bs'])
    log('   %-42s %s' % ('the casing\'s own tape at 70 K', 'the windings do not close' if qc is None else '%.0f kg/m under the craft (%.0f t more), %.1f T' % (qc['m_sled'], (qc['m_sled'] - c['m_sled']) * ZONE / 1e3, qc['Bs'])))
    log('   (Round 43 Part P had 284 t more at 70 K for its 4 m floor.)')
    log()
    # ---- the heat
    kgm, extra = sled_of('floor')
    Lr = r40.launch(U_REL, sled_kgm=kgm, extra_t=extra / 1e3, brake=True)
    t_run = (Lr['minutes'] + Lr['b_min']) * 60.0
    area = (2 * (c['W'] + 2 * r44.BOX_SIDE) + 2 * 0.3) * ZONE                     # round 44's cold box, around the sled's rows under the craft
    area_b = cryostat(ladder()[1], L_SLED - ZONE)                                # along the rest: round 42's small cryostats as a stand-in [ASSUMED]
    A_s = RATIO * c['q'] / STRAP_STRESS * ZONE
    A_b = RATIO * M_REST * a_net(U_REL) / STRAP_STRESS * (L_SLED - ZONE)
    bare = MLI_DIRECT * (area + area_b) + (A_s + A_b) / STRAP_LEN * K_INT[20.0]
    cold = MLI_COLD * (area + area_b) + (A_s + A_b) / STRAP_LEN * K_INT_77[20.0]
    shield = MLI_WARM * (area + area_b) + (A_s + A_b) / STRAP_LEN * K_77_300
    n2 = MLI_WARM * (area + area_b) + (A_s + A_b) / STRAP_LEN * K_INT[70.0]
    log('2. THE HEAT AND WHAT IT BOILS (V2), for the 30 km/s launch: %.1f min and braking %.1f min (SIM) [%s].  One cold box around the sled\'s four rows under the' % (Lr['minutes'], Lr['b_min'], Lr['log']))
    log('   craft, %.0f m2; along the rest %.0f m2 [ASSUMED: the size of the ladders\' small cryostats]; straps for %.2f times the load, %.0f cm2.' % (area, area_b, RATIO, (A_s + A_b) * 1e4))
    heat = dict(bare=bare, cold=cold, shield=shield, n2=n2, t_run=t_run)
    for nm, q20, q77 in (('no shield, the vapour let go cold', bare, 0.0), ('a shield cooled with nitrogen', cold, shield)):
        heat[nm] = dict(h2=q20 * t_run / H2['h_fg'], n2=q77 * t_run / N2['h_fg'])
        log('   %-36s %6.2f kW at 20 K and %6.2f kW at the shield: %.3f t of hydrogen and %.2f t of nitrogen.' % (nm, q20 / 1e3, q77 / 1e3, q20 * t_run / H2['h_fg'] / 1e3, q77 * t_run / N2['h_fg'] / 1e3))
    log('   On nitrogen alone: %.1f kW, %.2f t of nitrogen for the same %.0f minutes.' % (n2 / 1e3, n2 * t_run / N2['h_fg'] / 1e3, t_run / 60))
    cold_kg = (c['m_sled'] * ZONE + 5.0 * (L_SLED - ZONE)) / (1 + r37.STRUCT)
    dh70 = sum(r44.cp_tape(20.5 + k_) for k_ in range(50))
    log('   The change from 70 K to 20 K: cold mass %.0f t, %.2f GJ, %.2f t of hydrogen boiled (%.2f t with the vapour used).' % (cold_kg / 1e3, cold_kg * dh70 / 1e9, cold_kg * dh70 / H2['h_fg'] / 1e3, cold_kg * dh70 / (H2['h_fg'] + 0.5 * H2['dh_70']) / 1e3))
    log()
    log('3. VENTING, THE BLADDER AND THE SUPPLY are as for the ladders, in proportion to these masses.  One thing differs.  The floor\'s track has no bare')
    log('   conductor at 3 kV: its windings are closed and inside a cold box.  So the vented gas has nothing to strike a discharge on.')
    jsave(dict(rows=rows, only=only, heat=heat, cold_kg=cold_kg, change_GJ=cold_kg * dh70 / 1e9, built=dict(NIs=c['NIs'], Bs=c['Bs'], ns=c['ns'], m_sled=c['m_sled'], q=c['q'])), 'partF6.json')
    log.close()


# ----------------------------------------------------------------------------------------------------------------------
# PART G5: the heaviest spacecraft at each release speed, and the sled as it leaves the station
# ----------------------------------------------------------------------------------------------------------------------
def _r35():
    import round35_plan as r35
    return r35


def plan_shape(under_kg, L, sled_kgm, V):
    """Round 35's plan of the tracks' pull (SledShape, Section 7.7's scheme) for a box of under_kg on L and a sled of
    sled_kgm, at the speed V over the casing: the largest pull asked of the tracks, the load, the planned movement."""
    r35 = _r35()
    keep = (r35.CRAFT_KG, r35.CRAFT_LEN, r35.SLED_KGM)
    try:
        r35.CRAFT_KG, r35.CRAFT_LEN, r35.SLED_KGM = under_kg, L, sled_kgm
        S = r35.SledShape(V)
        return dict(pull=float(np.abs(S.C).max()), load=float(np.abs(S.Q).max()), zone=S.zone, edge=S.edge, move=float(np.abs(S.G).max()), f_craft=S.f_craft)
    finally:
        r35.CRAFT_KG, r35.CRAFT_LEN, r35.SLED_KGM = keep


def short_pass(under_kg, L, sled_kgm, V, t_run):
    """Round 35's fine model of a pass (pass_case as it stands), cut off after t_run seconds.  Kept."""
    tag = 'pass_m%07d_L%03d_s%04d_v%05d_t%03d' % (round(under_kg / 1e3), round(L), round(sled_kgm), round(V), round(t_run * 10))
    p = os.path.join(LOGS, tag + '.json')
    if os.path.exists(p):
        return json.load(open(p))
    r35 = _r35()
    keep = (r35.CRAFT_KG, r35.CRAFT_LEN, r35.SLED_KGM)
    try:
        r35.CRAFT_KG, r35.CRAFT_LEN, r35.SLED_KGM = under_kg, L, sled_kgm
        res = r35.pass_case(dict(V=V, t_max=t_run))
    finally:
        r35.CRAFT_KG, r35.CRAFT_LEN, r35.SLED_KGM = keep
    pk = res['peak']
    o = dict(f_craft=res['f_craft'], plan_gap=pk['plan_gap'], pull=pk['pull'], fb=pk['fb'], at=pk['at the spacecraft'], behind=pk['0 to 10 km behind'], t_end=res['t_end'])
    json.dump(o, open(p, 'w'))
    return o


def parked(L, m_mag, cap):
    """Round 40 Part B's parked limit (its formula, with the magnets under the craft taken off): the craft on L that puts each casing support track at `cap`."""
    return (2 * (cap - HALF_CASING) / a_rest() - M_REST - m_mag) * L


def part_g5():
    log = Log('partG5_heaviest.txt')
    d, db = ladder()
    c = r44.carried()
    a0, aR = a_rest(), a_net(U_REL)
    out = {}
    arr = {'ladders': dict(q=d['L_peak'] / RATIO, m_mag=d['m_mag'], name='the ladders (round 42 D, tape A at 20 K)'),
           'floor': dict(q=c['q'], m_mag=c['m_sled'], name='Paul\'s fed floor (round 44, lengths closed)')}
    for k in arr:
        arr[k]['kgm'], arr[k]['extra'] = sled_of(k)
    log('Part G item 5.  The heaviest spacecraft at each release speed, on the 200 m loading zone.  FORMULA V9 to V12; every launch is SIM (lsm_simulation.py through')
    log('round 40\'s launch); the passes are SIM (round 35\'s fine model).  The outward acceleration at each speed is read from the design launch\'s series.')
    log('The sled\'s bearing: the ladders hold %.0f kN/m with %.2f in hand (their largest push is %.0f kN/m); the fed floor holds %.0f kN/m, the load it was laid out for.' % (arr['ladders']['q'] / 1e3, RATIO, d['L_peak'] / 1e3, c['q'] / 1e3))
    log('Magnets under the craft: %.0f kg/m (ladders) and %.0f kg/m (floor).  The sled with no bearing is %.0f kg/m.' % (d['m_mag'], c['m_sled'], M_REST))
    log()
    # ---- 1. the table
    J0 = M_SC * aR / U_REL
    log('1. THE TABLE.  Tonnes.  Speeds are over the casing.')
    log('   What the sled\'s bearing holds (V9): the pull goes as one over the outward acceleration.  Below the orbital velocity the weight is the load, and it is the')
    log('   smaller one for every release above %.1f km/s.' % (v_for_a(a0) / 1e3))
    log('   The parked limit (round 40\'s formula at 200 m, V10): each casing support track at its cap of %.1f kN/m or its rating of %.0f kN/m, with its half of the' % (CAP_TRACK / 1e3, RATE_TRACK / 1e3))
    log('   casing (%.1f kN/m), the sled and the magnets counted.' % (HALF_CASING / 1e3))
    for k in arr:
        arr[k]['park_cap'] = parked(L_CRAFT, arr[k]['m_mag'], CAP_TRACK); arr[k]['park_rate'] = parked(L_CRAFT, arr[k]['m_mag'], RATE_TRACK)
    log('      round 40\'s formula as it stands, on 200 m: %.0f t at the cap and %.0f t at the rating (hand scaling gave 9,900 and 14,800).  With the magnets under the craft' % (parked(L_CRAFT, 0.0, CAP_TRACK) / 1e3, parked(L_CRAFT, 0.0, RATE_TRACK) / 1e3))
    log('      taken off: ladders %.0f and %.0f t, floor %.0f and %.0f t.' % (arr['ladders']['park_cap'] / 1e3, arr['ladders']['park_rate'] / 1e3, arr['floor']['park_cap'] / 1e3, arr['floor']['park_rate'] / 1e3))
    log('   The compensation tracks (V11): (i) round 40\'s figure, the craft that gives a meter of track the impulse of the design launch, %.1f kN s; (ii) round 35\'s plan' % (J0 / 1e3))
    log('   of the pull (Section 7.7: a pull that lasts 75 ms at any one place) at the pull of the design launch on the same sled; (iii) the same plan at the tracks\'')
    log('   rating, %.0f kN/m for the pair.' % (2 * COMP_RATE / 1e3))
    for k, A in arr.items():
        ref = plan_shape(M_SC + A['extra'], L_CRAFT, A['kgm'], U_REL)
        A['ref_pull'] = ref['pull']
        rows = []
        log()
        log('   === %s.  The design launch on this sled asks %.0f kN/m of the pair by the plan (the casing then moves %.1f mm by plan). ===' % (A['name'], ref['pull'] / 1e3, ref['move'] * 1e3))
        log('   %9s %7s | %10s | %9s %9s | %10s %10s %10s | %10s  %s' % ('km/s', 'g', 'bearing', 'parked,', 'parked,', 'comp. (i)', 'comp. (ii)', 'comp. (iii)', 'first', ''))
        log('   %9s %7s | %10s | %9s %9s | %10s %10s %10s | %10s  %s' % ('', '', 'holds', 'cap', 'rating', 'impulse', 'plan', 'rating', '', 'which'))
        for v in SPEEDS:
            a = a_net(v)
            m_rel = (A['q'] / a - M_REST - A['m_mag']) * L_CRAFT
            m_w = (A['q'] * (top(d, V_HAND) / d['L_peak'] if k == 'ladders' else 1.0) / a0 - M_REST - A['m_mag']) * L_CRAFT
            bear = min(m_rel, m_w)
            c1 = J0 * v / a - A['extra']
            f = lambda M_, lim: plan_shape(M_ + A['extra'], L_CRAFT, A['kgm'], v)['pull'] <= lim
            c2 = bisect(lambda M_: f(M_, ref['pull']), 0.0, 5e8, 40)
            c3 = bisect(lambda M_: f(M_, 2 * COMP_RATE), 0.0, 5e8, 40)
            first = min(bear, c2)
            which = ('the sled\'s bearing' + (' (the weight)' if m_w < m_rel else '')) if bear <= c2 * 1.001 else 'the compensation tracks (ii)'
            rows.append(dict(v=v, a=a, bearing=bear, by_release=m_rel, by_weight=m_w, comp_impulse=c1, comp_plan=c2, comp_rating=c3, first=first, which=which, move=plan_shape(first + A['extra'], L_CRAFT, A['kgm'], v)['move']))
            log('   %9.1f %7.2f | %10s | %9s %9s | %10s %10s %10s | %10s  %s' % (v / 1e3, a / G0, fmt_t(bear), fmt_t(A['park_cap']), fmt_t(A['park_rate']), fmt_t(c1), fmt_t(c2), fmt_t(c3), fmt_t(first), which))
        A['rows'] = rows
    log('   ("first": the least of the bearing and the compensation tracks at the design launch\'s pull.  The parked limit is the station\'s to carry, as Paul says, and')
    log('   is left out of "first"; item 4 has the sled as it leaves the station.)')
    log()
    # ---- 2. the ladders' heat at the hand-over for heavy craft
    log('2. THE LADDERS AT LOW SPEED UNDER A HEAVY CRAFT (round 42\'s circuit model).  The weight is carried by the ladders from the hand-over.  The speed from which they')
    log('   hold it with %.2f in hand and a pass warms a cell by no more than %.0f K, and the distance from the start (SIM):' % (RATIO, DT_PASS))
    w5 = warm(d, db, V_HAND, M_SC)
    log('   At %.0f m/s under the 5,000 t craft a cell warms by %.1f K from the craft\'s magnets and by %.1f K more from the other %.0f m of the sled.  Rounds 42 and 44' % (V_HAND, w5['craft'], w5['rest'], L_SLED - ZONE))
    log('   counted the first only.')
    hand = {}
    for mt in (5000.0, 10000.0, 20000.0):
        L = r40.launch(15.8e3, mass_t=mt, sled_kgm=arr['ladders']['kgm'], extra_t=arr['ladders']['extra'] / 1e3, brake=True, csv_out=True)
        res = {}
        for rest in (False, True):
            vh, w = hand_over(d, db, mt * 1e3, rest=rest)
            res[rest] = None if vh is None else dict(v=vh, x=float(np.interp(vh, L['s_v'], L['s_x'])), t=float(np.interp(vh, L['s_v'], L['s_t'])), craft=w['craft'], rest=w['rest'])
        hand['%d' % mt] = dict(craft_only=res[False], whole=res[True])
        log('   %6.0f t: the craft\'s magnets alone: from %s;  the whole sled: from %s.' % (mt, *[('%.0f m/s, %.1f km and %.0f s from the start' % (r_['v'], r_['x'] / 1e3, r_['t'])) if r_ else 'no speed below the orbital velocity' for r_ in (res[False], res[True])]))
    log('   The fed floor at the loading place has to reach that far beyond the sled\'s own 10 km (round 44 had 880 m).')
    log()
    # ---- 3. the launches
    log('3. THE LAUNCHES (SIM).  The craft of the column "first" at each speed, on the sled of each arrangement; then the braking of the empty sled.')
    log('   %-10s %8s | %9s %10s %9s %7s %9s %9s | %9s | %12s %12s %10s' % ('', 'km/s', 'craft t', 'loaded t', 'time', 'laps', 'energy', 'peak', 'braking', 'pass: pull', 'gap error', 'planned'))
    log('   %-10s %8s | %9s %10s %9s %7s %9s %9s | %9s | %12s %12s %10s' % ('', '', '', '', 'min', '', 'TJ', 'GW', 'min', 'kN/m of 574', 'mm', 'move mm'))
    runs = []
    for k, A in arr.items():
        for r in A['rows']:
            mt = float(round(r['first'] / 1e3))
            L = r40.launch(r['v'], mass_t=mt, sled_kgm=A['kgm'], extra_t=A['extra'] / 1e3, brake=True)
            fp = r40.fine_pass(mt * 1e3 + A['extra'], L_CRAFT, A['kgm'], V=r['v']) if (k == 'ladders' or abs(r['v'] - 15.8e3) < 1.0) else None
            runs.append(dict(arr=k, v=r['v'], craft_t=mt, fine=fp, **{q: L[q] for q in ('minutes', 'km', 'laps', 'KE_TJ', 'P_GW', 'total_kg', 'b_min', 'b_km', 'g_out', 'log')}))
            log('   %-10s %8.1f | %9.0f %10.0f %9.1f %7.2f %9.0f %9.1f | %9.1f | %12s %12s %10s' % (k, r['v'] / 1e3, mt, L['total_kg'] / 1e3, L['minutes'], L['laps'], L['KE_TJ'], L['P_GW'], L['b_min'],
                                                                                 ('%.0f' % (fp['pull'] / 1e3)) if fp else 'not run', ('%.3f' % (fp['at'] * 1e3)) if fp else '', ('%.1f' % (fp['plan_gap'] * 1e3)) if fp else ''))
    log('   ("pass": round 35\'s fine model with that craft at that speed: the largest pull of the casing\'s tracks, how far the gap at the craft is from its plan, and')
    log('   the casing\'s planned movement.)')
    log()
    log('   THE HEAVIEST CREWED SPACECRAFT AT 3 g (15.8 km/s over the casing, %.2f g), three readings (SIM), on the ladders\' sled and on the floor\'s:' % (a_net(15.8e3) / G0))
    crew = []
    for k, A in arr.items():
        r3 = [r for r in A['rows'] if abs(r['v'] - 15.8e3) < 1.0][0]
        for name, m_ in (('inside the ordinary casing\'s cap as it leaves the station', A['park_cap']), ('the compensation tracks at the design launch\'s pull', r3['comp_plan']), ('the least of the bearing and the tracks\' rating', min(r3['bearing'], r3['comp_rating']))):
            mt = float(round(m_ / 1e3))
            L = r40.launch(15.8e3, mass_t=mt, sled_kgm=A['kgm'], extra_t=A['extra'] / 1e3, brake=True)
            pl = plan_shape(mt * 1e3 + A['extra'], L_CRAFT, A['kgm'], 15.8e3)
            fp = r40.fine_pass(mt * 1e3 + A['extra'], L_CRAFT, A['kgm'], V=15.8e3) if k == 'ladders' else None
            crew.append(dict(arr=k, name=name, craft_t=mt, plan_pull=pl['pull'], plan_move=pl['move'], fine=fp, **{q: L[q] for q in ('minutes', 'km', 'laps', 'KE_TJ', 'P_GW', 'total_kg', 'b_min', 'b_km', 'g_out', 'log')}))
            log('   %-8s %-58s %7.0f t: loaded %6.0f t, %5.1f min, %5.0f km, %.2f laps, %5.0f TJ, braking %.1f min; tracks %.0f kN/m by plan%s, casing moves %.1f mm' % (
                k, name, mt, L['total_kg'] / 1e3, L['minutes'], L['km'], L['laps'], L['KE_TJ'], L['b_min'], pl['pull'] / 1e3, (' (%.0f in the fine model)' % (fp['pull'] / 1e3)) if fp else '', pl['move'] * 1e3))
    log()
    # ---- 4. the sled as it leaves the station
    log('4. THE SLED AS IT LEAVES THE STATION (the ladders\' sled; the floor\'s is %.0f kg/m lighter under the craft).  From rest to the orbital velocity the craft\'s weight' % (d['m_mag'] - c['m_sled']))
    log('   is on the 200 m zone and moves along the casing.  For each craft: where the sled is at each speed (SIM), the load on each meter of casing under the craft')
    log('   (V12), how long any one place carries it, and what each casing support track then carries with its half of the casing, if the support tracks carry it all.')
    log('   The yardsticks: a support track\'s cap %.1f kN/m and rating %.0f kN/m; the book\'s allowance for a standing load, 50 t on a meter, which is %.0f kN/m of load;' % (CAP_TRACK / 1e3, RATE_TRACK / 1e3, ALLOW_KGM * a0 / 1e3))
    log('   and the pair of load compensation tracks at their rating, %.0f kN/m, which is what Section 7.7 has carrying a craft that moves.' % (2 * COMP_RATE / 1e3))
    A = arr['ladders']
    leave = {}
    for mt in (5000.0, 10000.0, 20000.0):
        L = r40.launch(15.8e3, mass_t=mt, sled_kgm=A['kgm'], extra_t=A['extra'] / 1e3, brake=True, csv_out=True)
        kgm = mt * 1e3 / L_CRAFT + M_REST + A['m_mag']
        log()
        log('   --- %.0f t on 200 m: %.0f kg on each meter under the craft; loaded sled %.0f t; the orbital velocity after %.1f min and %.0f km ---' % (mt, kgm, L['total_kg'] / 1e3, float(np.interp(V_ZERO, L['s_v'], L['s_t'])) / 60, float(np.interp(V_ZERO, L['s_v'], L['s_x'])) / 1e3))
        log('   %9s %9s %10s | %10s %10s %12s | %11s %9s | %12s %12s %10s' % ('m/s', 'after s', 'at km', 'load kN/m', 'as t/m', 'stays s', 'each track', 'of cap', 'plan: pull', 'SIM: pull', 'gap error'))
        rows = []
        for v in (0.0, 10.0, 100.0, 1000.0, 3000.0, 5000.0):
            a = abs(a_net(max(v, 1.0)))
            q = kgm * a
            trk = q / 2 + HALF_CASING
            pl = plan_shape(mt * 1e3 + A['extra'], L_CRAFT, A['kgm'], v) if v >= 1000.0 else None
            sp = short_pass(mt * 1e3 + A['extra'], L_CRAFT, A['kgm'], v, 2.0) if v in (1000.0, 3000.0) else None
            rows.append(dict(v=v, t=float(np.interp(v, L['s_v'], L['s_t'])), x=float(np.interp(v, L['s_v'], L['s_x'])), q=q, track=trk, stays=(L_CRAFT / v if v > 0 else None), plan=pl, sim=sp))
            log('   %9.0f %9.1f %10.2f | %10.0f %10.1f %12s | %11.1f %8.0f %% | %12s %12s %10s' % (v, rows[-1]['t'], rows[-1]['x'] / 1e3, q / 1e3, q / a0 / 1e3, ('%.2f' % (L_CRAFT / v)) if v > 0 else 'parked', trk / 1e3, 100 * trk / CAP_TRACK,
                                                                                    ('%.0f' % (pl['pull'] / 1e3)) if pl else 'the load', ('%.0f' % (sp['pull'] / 1e3)) if sp else '', ('%.3f mm' % (sp['at'] * 1e3)) if sp else ''))
        # where the load falls inside each yardstick
        res = {}
        for name, lim in (('cap', 2 * (CAP_TRACK - HALF_CASING)), ('rating', 2 * (RATE_TRACK - HALF_CASING)), ('comp', 2 * COMP_RATE)):
            if kgm * a0 <= lim:
                res[name] = dict(v=0.0, x=0.0, t=0.0)
            else:
                vv = bisect(lambda v_: kgm * abs(a_net(max(v_, 1.0))) > lim, 0.0, V_ZERO)
                res[name] = dict(v=vv, x=float(np.interp(vv, L['s_v'], L['s_x'])), t=float(np.interp(vv, L['s_v'], L['s_t'])))
        zone = dict(cap=mt * 1e3 / (2 * (CAP_TRACK - HALF_CASING) / a0 - M_REST - A['m_mag']), rating=mt * 1e3 / (2 * (RATE_TRACK - HALF_CASING) / a0 - M_REST - A['m_mag']), comp=mt * 1e3 / (2 * COMP_RATE / a0 - M_REST - A['m_mag']))
        leave['%d' % mt] = dict(kgm=kgm, rows=rows, bridge=res, zone=zone, total_kg=L['total_kg'], log=L['log'])
        log('   Bridge or strengthened bearing beyond the station, with the 200 m zone: until the load is inside the support tracks\' cap: %s; inside their rating: %s;' % tuple(
            ('none needed' if res[n]['x'] == 0 else '%.0f km (to %.0f m/s, %.1f min)' % (res[n]['x'] / 1e3, res[n]['v'], res[n]['t'] / 60)) for n in ('cap', 'rating')))
        log('   inside the compensation pair\'s rating: %s.' % ('none needed' if res['comp']['x'] == 0 else '%.0f km (to %.0f m/s)' % (res['comp']['x'] / 1e3, res['comp']['v'])))
        log('   A longer loading zone on ordinary casing, with no bridge: %.0f m for the cap (the book\'s 50 t on a meter), %.0f m for the rating, %.0f m for the compensation pair.' % (zone['cap'], zone['rating'], zone['comp']))
    log()
    log('   WHAT THE PLAN OF SECTION 7.7 DOES AT LOW SPEED.  The pull lasts 75 ms at any one place, or as long as the craft is over it, whichever is longer.  Below')
    log('   %.0f m/s a 200 m craft is over a place for longer than 75 ms, so the pull cannot be spread: it equals the load, meter by meter.  The plan\'s pull has ends' % (L_CRAFT / 0.075))
    p10 = plan_shape(M_SC + A['extra'], L_CRAFT, A['kgm'], 10.0); p100 = plan_shape(M_SC + A['extra'], L_CRAFT, A['kgm'], 100.0); p1k = plan_shape(M_SC + A['extra'], L_CRAFT, A['kgm'], 1000.0)
    log('   25 m long.  At 1,000 m/s the casing moves %.1f mm by plan with such ends; at 100 m/s it would move %.0f mm and at 10 m/s %.0f m.  So below a few hundred' % (p1k['move'] * 1e3, p100['move'] * 1e3, p10['move']))
    log('   meters a second the pull has to follow the load\'s own shape, and the fine model was not run there.')
    out.update(arr={k: {q: v for q, v in A_.items()} for k, A_ in arr.items()}, runs=runs, crew=crew, hand=hand, leave=leave, J0=J0, v_weight=v_for_a(a0))
    jsave(out, 'partG5.json')
    log.close()


PARTS = dict(F1=part_f1, F2=part_f2, F3=part_f3, F4=part_f4, F5=part_f5, F6=part_f6, G5=part_g5)


def main():
    names = [a.upper() for a in sys.argv[1:]] or ['F1', 'F2', 'F3', 'F4', 'F5', 'F6', 'G5']
    for n in names:
        if n not in PARTS:
            sys.exit('unknown part %s; parts: %s' % (n, ' '.join(PARTS)))
    for n in names:
        t0 = time.time()
        PARTS[n]()
        print('--- part %s done in %.0f s ---' % (n, time.time() - t0), flush=True)


if __name__ == '__main__':
    main()
