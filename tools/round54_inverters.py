#!/usr/bin/env python3
"""
Round 54, Part B: the inverters of the LSM's stator: what each place of the ring needs, what an inverter sized for seconds weighs,
fewer inverters through feeders and switches, less apparent power, and other ways.
Book: Orbital Ring Engineering, Volume III: Sections 9.11, 14.4, Tables 9.5 and 16.1 (a study; no default is changed, the book is not edited).
Run: python tools/round54_inverters.py [part ...]     parts: NEED WEIGH SHARE WAYS (default: all, in that order)

Report: docs/round54_lsm_stator_cooling_inverters_and_coil_span_2026-12.md.  Formulas: docs/round54_derivations_2026-12.md (B1 to B8).
Looked-up figures: runs/round54_logs/lookup_notes.md (L5 to L9, L13).  The passes are round 53's (tools/round53_feed.py) on the kept run
of lsm_simulation.py; the voltage is lsm_physics.py's.
"""
import os as _os, sys as _sys
ROOT = _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))
_sys.path.insert(0, ROOT); _sys.path.insert(0, _os.path.join(ROOT, 'tools'))
import math
import os
import sys
import time

import numpy as np

import lsm_config as cfg
import lsm_physics as phys
import round53_feed as rf
from round54_cooling import Log, jload, jsave, r48

COILS_M = r48.COILS_M
I_PK = cfg.I_PEAK
L_RING = r48.all_launches()['design44']['L_RING']
COILS_RING = COILS_M * L_RING
COILS_SLED = COILS_M * 9750.0
LEFT = 9000.0                                  # kg on a meter of ring: what Table 16.1 leaves for everything not yet weighed (round 53)
# the switch (lookup L13): Mitsubishi FMF800DC-66BEW, 3.3 kV, 800 A silicon carbide half bridge
SW = dict(V=3300.0, I=800.0, Ipulse=1600.0, Vuse=1800.0, Esw=0.23 + 0.11, Ron=4.31e-3, Rjc=22.5e-3, kg=0.8)
# the press-pack (lookup L5): Infineon P5000ZL45X202, 4.5 kV, 5 kA
PP = dict(V=4500.0, I=5000.0, Vuse=2800.0, Esw=27.0 + 40.0, Von=2.63, kg=4.3, net=((0.5e-3, 8.0), (1.6e-3, 0.22), (0.8e-3, 0.06), (0.1e-3, 0.002)))
CAP_J = 250.0                                  # J/kg, film capacitors for direct current, 2 to 3.2 kV, bare: 200 to 291 (lookup L13)
MMC_KJ = 40.0                                  # kJ for each MVA at 50 Hz, a modular converter's cells (lookup L13, one thesis's choice)
CP = 400.0                                     # J/kg/K, a module's mass [ASSUMED: between copper's 385 and aluminum's 900]
T_CASE, T_J = 254.0, 423.0                     # K: the casing's wall in the working ring; 150 C


def state(v, pull=False):
    """Peak volts and amperes of a coil at the speed v, its real power, at the launch's full thrust."""
    v = max(v, 1.0); s = min(1.0, cfg.V_CORNER / v); B = cfg.B_SLED_NOMINAL * s ** cfg.ALPHA_SLED; I = I_PK * s ** (1 - cfg.ALPHA_SLED); E = phys.calc_EMF(cfg.N_STATOR, v, B, cfg.W_COIL, cfg.K_W); X = 2 * math.pi * v / 12 * cfg.L_COIL * I
    return phys.calc_coil_voltage(E, X, cfg.DELTA_MAX, demagnetizing=not pull), I, 0.5 * E * I * math.sin(cfg.DELTA_MAX)


def places(n=90):
    xs = np.r_[np.geomspace(2e3, 2.1e7, n), L_RING - np.geomspace(2e3, 2.1e7, n)[::-1]]; xs.sort(); return xs


def ring_mean(xs, y):
    g = np.linspace(0, L_RING, 200001); return float(np.trapezoid(np.interp(g, xs, y), g) / L_RING)


def part_need():
    log = Log('B1_what_each_place_needs.txt'); out = {}; L = r48.all_launches()['design44']
    log('Part B item 1.  What a coil asks of its inverter (SIM: the kept launch of lsm_simulation.py with its braking; FORMULA: its voltage).')
    log('   %8s | %8s %8s | %9s %9s %7s | %9s %9s' % ('m/s', 'kV', 'A', 'MVA', 'MW', 'factor', 'if it pulls: kV', 'MVA')); out['speed'] = []
    for v in (500., 1e3, 2e3, 5e3, 7e3, 10e3, 15e3, 20e3, 25e3, 30e3):
        V, I, P = state(v); Vp, _, _ = state(v, True); S = V * I / 2; out['speed'].append([v, V, I, S, P, Vp]); log('   %8.0f | %8.1f %8.0f | %9.2f %9.2f %7.3f | %9.1f %15.2f' % (v, V / 1e3, I, S / 1e6, P / 1e6, P / S, Vp / 1e3, Vp * I / 2e6))
    Sm = max(x[3] for x in out['speed']); V30, I5 = state(30e3)[0], I_PK
    log('   Table 9.5 has 86.6 MVA for a coil: the highest voltage (%.0f kV, at 30 km/s) times the highest current (%.0f A, up to 5 km/s).  No coil ever has the two together.  At any one moment a coil takes %.1f MVA at the most.' % (V30 / 1e3, I5, Sm / 1e6))
    log('   The coils under a sled take %.0f GVA and not 1,229, and they give %.0f GW.  The motor runs at a power factor of 1.00, because its stator repels the sled (round 52, Part B).' % (COILS_SLED * Sm / 1e9, COILS_SLED * max(x[4] for x in out['speed']) / 1e9)); out['S_max'] = Sm
    xs = places(); rows = []
    for x in xs:
        ps = rf.passes(x, L); a = [state(p[3]) for p in ps]; rows.append([max(q[0] for q in a), max(q[1] for q in a), max(q[0] * q[1] / 2 for q in a), sum(p[1] for p in ps), max(p[1] for p in ps), len(ps)])
    R = np.array(rows); out['xs'] = xs.tolist(); out['rows'] = R.tolist(); prod = R[:, 0] * R[:, 1] / 2
    log('   ROUND THE RING, each place by its own passes:'); log('      %10s | %8s %8s %8s | %12s %10s %8s' % ('km', 'most kV', 'most A', 'product', 'at one time', 'longest', 'in all'))
    for x0 in (5e3, 1e5, 1e6, 1.35e6, 3e6, 1e7, L_RING / 2, 4e7):
        i = int(np.argmin(np.abs(xs - x0))); log('      %10.0f | %8.1f %8.0f %4.1f MVA | %8.1f MVA %8.2f s %6.1f s' % (xs[i] / 1e3, R[i, 0] / 1e3, R[i, 1], prod[i] / 1e6, R[i, 2] / 1e6, R[i, 4], R[i, 3]))
    out.update(mean_V=ring_mean(xs, R[:, 0]), mean_I=ring_mean(xs, R[:, 1]), mean_prod=ring_mean(xs, prod), mean_S=ring_mean(xs, R[:, 2]), mean_s=ring_mean(xs, R[:, 3]))
    log('      mean of the ring: %.1f kV, %.0f A, product %.1f MVA (%.2f of Table 9.5\'s), at one time %.1f MVA; %.1f s under sleds in a launch with its braking, the longest pass away from the loading place about 2 s' % (out['mean_V'] / 1e3, out['mean_I'], out['mean_prod'] / 1e6, out['mean_prod'] / 86.6e6, out['mean_S'] / 1e6, out['mean_s']))
    jsave(out, 'B1.json'); log.close()


def znet(net, t):
    return sum(r * (1 - math.exp(-t / a)) for r, a in net)


def leg(V, I, f, t, pulses, kind='sic'):
    """One coil's inverter leg (B3): the strings that hold +-V and carry I for t seconds at the supply's frequency f with so many pulses in a cycle.
    Returns its count of parts, their mass, the junction's rise over a case that only soaks up heat, and the case's rise."""
    if kind == 'sic':
        n = math.ceil(2 * V / SW['Vuse']); p = max(1, math.ceil(I / SW['Ipulse']))
        while True:
            i = I / p; Pc = i * i / 4 * SW['Ron']; Ps = SW['Esw'] * (i / SW['I']) * 2 / math.pi * 0.5 * 2 * f * pulses * 0.5; P = Pc + Ps; dj = P * SW['Rjc']; dc = 2 * P * t / (SW['kg'] * CP)
            if T_CASE + dj + dc <= T_J - 25.0 or p > 12:
                break
            p += 1
        return dict(n=n, p=p, parts=n * p, kg=n * p * SW['kg'], dj=dj, dc=dc, loss=2 * P * n * p)
    n = 2 * math.ceil(2 * V / PP['Vuse']); x = max(0.21, 0.1)
    while True:
        Pc = PP['Von'] * I / math.pi * (0.4 + 0.6 * min(1.0, I / PP['I'] / x)); Ps = PP['Esw'] * (I / PP['I']) / math.pi * f * pulses; P = Pc + Ps; dj = P * znet(PP['net'], t) / x; dc = P * t / (PP['kg'] * x * CP)
        if T_CASE + dj + dc <= T_J - 25.0 or x > 4:
            break
        x *= 1.05
    return dict(n=n, p=x, parts=n, kg=n * x * PP['kg'], dj=dj, dc=dc, loss=P * n)


def weigh(Vmax, Imax, passes, kind='sic', extra=1.0, link='star'):
    """kg of one coil's inverter (B4): the strings sized for the worst of its passes, as much again for drives, busbars, frame and insulation
    (extra, ASSUMED), and its share of the direct current link."""
    worst = None
    for V, I, f, t in passes:
        pu = max(1, min(9, int(4000.0 / max(f, 1.0)))); pu = pu if pu % 2 else pu - 1; pu = max(pu, 1); q = leg(Vmax, I, f, t, pu, kind)
        if worst is None or q['kg'] > worst['kg']:
            worst = dict(q, pulses=pu, f=f)
    S = max(V * I / 2 for V, I, _, _ in passes); fmin = min(f for _, _, f, _ in passes)
    if link == 'star':                           # three coils on one link: their power is even, so the link rides only over the pulses
        cap = max(0.25 * S / max(f * 3, 1500.0) / (2 * 0.05) for V, I, f, t in passes) / CAP_J
    else:                                        # each coil's cells by themselves: 40 kJ for each MVA at 50 Hz, as one over the frequency; volts and frequency fall together, so the worst is 5 km/s
        cap = max(V * I / 2 / 1e6 * MMC_KJ * 1e3 * 50.0 / f for V, I, f, t in passes) / CAP_J
    return dict(worst, semi=worst['kg'], cap=cap, total=worst['kg'] * (1 + extra) + cap + 20.0)


def pass_list(x, L):
    return [(state(p[3])[0], state(p[3])[1], max(p[3], 20.0) / 12.0, p[1]) for p in rf.passes(x, L)]


def part_weigh():
    log = Log('B2_an_inverter_for_seconds.txt'); out = {}; L = r48.all_launches()['design44']; xs = places(40)
    log('Part B item 1.  An inverter sized for the seconds it works (FORMULA B3, B4 on looked-up parts).  No cooler: the parts soak up a pass\'s heat and give it off to the casing between passes.  Case at 254 K, junction kept to 125 C.')
    log('   The switch: a 3.3 kV, 800 A silicon carbide half bridge of 0.8 kg (Mitsubishi FMF800DC-66BEW), used at 1.8 kV, 1,600 A in pulses.  Beside it a 4.5 kV, 5,000 A press-pack of 4.3 kg (Infineon P5000ZL45X202), used at 2.8 kV and cut to size.')
    log('   As much again as the switches for drives, busbars, frame and insulation [ASSUMED].  Capacitors at %.0f J/kg.  A coil\'s inverter has to hold twice its voltage across its supply.' % CAP_J)
    log('   %-58s | %7s %7s %7s | %8s %8s | %9s' % ('', 'parts', 'kg', 'link kg', 'junction', 'case', 'kg a coil'))
    for nm, x, kind, link in (('1,350 km out, the longest fast pass', 1.35e6, 'sic', 'star'), ('the far side', L_RING / 2, 'sic', 'star'), ('10 km out, 46 s', 9.9e3, 'sic', 'star'), ('1,350 km out, each coil its own cells', 1.35e6, 'sic', 'mmc'), ('1,350 km out, press-packs', 1.35e6, 'pp', 'star')):
        ps = pass_list(x, L); q = weigh(max(p[0] for p in ps), max(p[1] for p in ps), ps, kind, link=link); out[nm] = q; log('   %-58s | %7.0f %7.0f %7.0f | %6.0f K %6.0f K | %9.0f' % (nm, q['parts'], q['semi'], q['cap'], q['dj'], q['dc'], q['total']))
    rows = {}
    for key, nm, full, kind, link, ex in (('a', 'every coil for 83 kV and 2,088 A, three to a link', True, 'sic', 'star', 1.0), ('b', 'each place for its own passes, three to a link', False, 'sic', 'star', 1.0), ('c', 'each place, every coil its own cells', False, 'sic', 'mmc', 1.0), ('d', 'each place, press-packs, three to a link', False, 'pp', 'star', 1.0), ('e', 'as the second, four times the switches for the rest', False, 'sic', 'star', 4.0)):
        y = []
        for x in xs:
            ps = pass_list(x, L); Vm, Im = (state(30e3)[0], I_PK) if full else (max(p[0] for p in ps), max(p[1] for p in ps)); ps2 = [(p[0], Im if full else p[1], p[2], p[3]) for p in ps]; y.append(weigh(Vm, Im, ps2, kind, ex, link)['total'])
        m = ring_mean(xs, np.array(y)); rows[key] = dict(name=nm, coil=m, ring=m * COILS_M, kva=86.6e6 / m / 1e3); log('      mean of the ring: %-56s %5.0f kg a coil, %5.0f kg on a meter of ring' % (nm, m, m * COILS_M))
    out['rows'] = rows
    b = rows['b']; log('   Against round 53: 5,000 to 10,500 kg on a meter, from inverters as built (12 to 18 kVA for a kilogram, running all day, with their coolers and cases).  Seconds in place of days, and each place for itself, are worth a factor of %.0f to %.0f ON PAPER.' % (5000 / b['ring'], 10500 / b['ring']))
    log('   Nobody has built such an inverter.  Strings of 92 switches in series at 166 kV that turn at 2,500 Hz have not been shown.  The rest of the inverter (drives, frame, insulation to 166 kV) is an assumed factor, and the last row has it four times as heavy.')
    # its heat
    ps = pass_list(1.35e6, L); e = sum(weigh(p[0], p[1], [p])['loss'] * p[3] for p in ps); log('   The heat it soaks up: %.1f MJ a coil in a launch with its braking at 1,350 km, %.2f%% of what passes through it.' % (e / 1e6, 100 * e / sum(state(p[2] * 12)[2] * p[3] for p in ps)))
    jsave(out, 'B2.json'); log.close()


def line(Vl, Il, f, km, c=0.206e-6, l=0.376e-3, r=0.0283, pf=1.0):
    """A feeder cable as a line with spread capacitance (B5): the sending end's peak volts and amperes for Vl, Il at the far end, and the loss.  c in F/km, l in H/km, r in ohm/km at 50 Hz, raised with the square root of the frequency above 50 Hz."""
    R = r * max(1.0, math.sqrt(f / 50.0) * 0.6); w = 2 * math.pi * f; z = complex(R, w * l); y = complex(0.0, w * c); g = np.sqrt(z * y); Z = np.sqrt(z / y); I = complex(Il, 0); Vs = Vl * np.cosh(g * km) + Z * I * np.sinh(g * km); Is = I * np.cosh(g * km) + Vl / Z * np.sinh(g * km)
    return abs(Vs), abs(Is), 0.5 * (Vs * np.conj(Is)).real - 0.5 * Vl * Il


def part_share():
    log = Log('B3_fewer_inverters.txt'); out = {}
    log('Part B item 2.  One inverter for several coils, through switches in the warm and feeders along the ring (FORMULA B5, B6 on a maker\'s table of 64/110 kV cable, lookup L7).')
    log('   All the coils under the sled work at once, so coils that share lie at least 10 km apart, and the inverter reaches them through a cable.  A cable for one phase: 630 mm2 copper, 9.7 kg on a meter, 0.206 uF and 0.376 mH on a kilometer.')
    log('   %6s %7s | %s' % ('km/s', 'Hz', ' '.join('%24s' % ('%g km' % k) for k in (1, 5, 10, 11, 20))))
    for v in (500., 1e3, 2e3, 5e3, 10e3, 20e3, 30e3):
        V, I, P = state(v); c = []
        for km in (1., 5., 10., 11., 20.):
            a, b, p = line(V, I, v / 12, km); c.append('%6.1f kV %6.0f A %5.1f%%' % (a / 1e3, b, 100 * p / P)); out['%g|%g' % (v, km)] = [a, b, p]
        log('   %6.1f %7.0f | %s' % (v / 1e3, v / 12, ' '.join('%24s' % x for x in c)))
    log('   (volts and amperes that the inverter has to give for the coil to get %.0f kV and %.0f A at 30 km/s, and its own at each other speed; the cable\'s loss over the coil\'s power.)' % (state(30e3)[0] / 1e3, state(30e3)[1]))
    lam = 1 / (2500 * math.sqrt(0.206e-6 * 0.376e-3)); out['quarter'] = lam / 4; ich = 2 * math.pi * 2500 * 0.206e-6 * 83e3; out['charge'] = ich
    log('   At 2,500 Hz a quarter of a wave on the cable is %.1f km, and the cable takes %.0f A for each kilometer just to charge itself at 83 kV: over 10 km more than the coil\'s own current.' % (lam / 4, ich))
    log(); log('   WHAT RULES IT OUT IS THE COUNT.  Every one of the %.0f coils under the sled needs its own current at the same moment.  If each comes through a cable of 10 km, then %.0f cables lie side by side at every meter of the ring:' % (COILS_SLED, COILS_M * 10000)); out['tonnes'] = {}
    for D in (10.0, 20.0):
        kg = COILS_M * D * 1e3 * 9.7; out['tonnes']['%g' % D] = kg; log('      shared by coils %.0f km apart: %.0f t of cable on each meter of ring, against the %.0f t that Table 16.1 has left.' % (D, kg / 1e3, LEFT / 1e3))
    log('      Higher voltage or bigger cables do not save it: 416 GW has to come from 10 km away across a cut through the ring, and that is %.0f cables\' worth at 83 kV and 2,088 A.' % (416.5e9 / (0.5 * 83e3 * 2088)))
    log(); log('   HOW FAR CAN COILS SHARE?  Only neighbors that the sled never covers together: none, with a sled of 10 km.  With a sled 1 km long coils 1 km apart could share, and the same count holds for it: %.0f t of cable on a meter.' % (COILS_M * 1000 * 9.7 / 1e3))
    log('   COILS IN SERIES on one inverter (a section, as the Transrapid has it) do not need cables.  Two coils of the same phase in series need 166 kV; with half the turns in each they need 83 kV at twice the current.  The inverter then has twice the rating: half as many, each twice as big, the same mass on a meter.')
    log('   TWO SLEDS UNDER WAY AT ONCE: with an inverter at every coil they do not disturb each other, wherever they are.  With shared inverters both sleds could ask for the same one whenever they are a multiple of the sharing distance apart, so their spacing would have to be kept, pass after pass.')
    jsave(out, 'B3.json'); log.close()


def part_ways():
    log = Log('B4_less_rating_and_the_table.txt'); out = {}; J = jload('B1.json'); W = jload('B2.json')['rows']; xs = np.array(J['xs']); R = np.array(J['rows'])
    log('Part B item 3.  LESS APPARENT POWER (FORMULA).')
    S = [x[3] / x[4] for x in J['speed']]; log('   With the motor that pushes the sled to the middle the coils take %.2f to %.2f times their real power at every speed: there is nothing to compensate.' % (min(S), max(S)))
    Vp = J['speed'][-1][5]; I30 = J['speed'][-1][2]; P30 = J['speed'][-1][4]; Sp = Vp * I30 / 2; Q = math.sqrt(Sp ** 2 - P30 ** 2)
    log('   With a motor that pulls it would be different: %.1f MVA at 30 km/s for %.1f MW, %.1f Mvar to compensate.  Film capacitors at 2,500 to 3,000 Hz hold about 110 to 138 kvar for a kilogram (lookup L8): %.0f kg a coil, %.0f kg on a meter of ring, to save %.0f kV of voltage.' % (Sp / 1e6, P30 / 1e6, Q / 1e6, Q / 125e3, Q / 125e3 * COILS_M, (Vp - J['speed'][-1][1]) / 1e3)); out['pull'] = dict(S=Sp, Q=Q, kg=Q / 125e3 * COILS_M)
    log(); log('Part B item 5.  OTHER WAYS.')
    # series and parallel halves
    best = []
    for V, I, *_ in R:
        pass
    L = r48.all_launches()['design44']; y1, y2 = [], []
    for x in xs:
        a = [state(p[3]) for p in rf.passes(x, L)]; y1.append(max(q[0] for q in a) * max(q[1] for q in a) / 2); cand = []
        # the two halves of the winding in parallel: half the volts, twice the amperes; switched between passes, with no current in them
        for cut in [0.0] + sorted(q[0] for q in a):
            v = [(q[0] / 2, q[1] * 2) if q[0] > cut else (q[0], q[1]) for q in a]; cand.append(max(q[0] for q in v) * max(q[1] for q in v) / 2)
        y2.append(min(cand))
    m1, m2 = ring_mean(xs, np.array(y1)), ring_mean(xs, np.array(y2)); out['halves'] = [m1, m2]
    log('   a. THE COIL\'S TWO HALVES IN SERIES OR IN PARALLEL, changed by contactors between passes.  A place that sees both 2,088 A at low speed and 83 kV at high speed then needs less: the mean rating falls from %.1f to %.1f MVA, %.0f%%.  Two or three contactors a coil for 80 kV [none is built for that: lookup L6].' % (m1 / 1e6, m2 / 1e6, 100 * (1 - m2 / m1)))
    log('   b. THYRISTORS that the sled\'s own voltage turns off (a load-commutated inverter).  One 5.2 kV thyristor of 4 kg carries 3,480 A all day and 100 kA in a surge.  It needs about 500 microseconds to recover (lookup L5), so it stops at a few hundred hertz, below 5 km/s.  Not for this ring\'s speeds.')
    log('   c. LESS POWER.  The inverters\' mass goes with the launch\'s power.  Above 5 km/s the time goes as one over it: half of the 416 GW would halve the inverters and nearly double the time above 5 km/s.  Not run.')
    t5 = float(np.interp(5000., L['v'], L['t'])); out['t5'] = t5; log('      The heaviest launch spends %.0f of its %.0f minutes above 5 km/s.' % ((L['t'][-1] - t5) / 60, L['t'][-1] / 60))
    log('   d. A SHORTER SLED does not help: the same thrust on fewer coils asks more of each.')
    log(); log('Part B item 4.  HOW LONG STATORS ARE FED TODAY (lookup L9, round 53\'s F7).'); log('   Yamanashi: one converter of 38 or 20 MVA for one train, 22 or 11 kV cables along the line, sections switched in one after another, three systems of which two always feed; if one fails the train runs on the other two.  Switches move only with no current in them and spring open if they fail.')
    log('   Transrapid: sections of 300 to 1,200 m, stretches of about 30 km from a substation at one or both ends.  Section switch: a vacuum contactor, 24 kV, 800 A, 80 kg, 0.5 million operations, 50 to 100 ms to open.')
    log('   What carries over: switches that move without current, three systems of which two can carry on, opening on a fault.  What does not: there one train takes one or two sections at a time, at 11 to 22 kV.  Here the sled covers 10 km of stator and needs all of its coils at once.')
    log(); log('Part B item 6.  THE WAYS SIDE BY SIDE.  Table 16.1 has about 9,000 kg on a meter left for everything not yet weighed.'); n = COILS_RING / 1e6
    hf = m2 / m1; tab = (('An inverter at each coil, as built today, all day, 86.6 MVA (round 53)', n, '5,000 to 10,500', 'An 83 kV, 2,500 Hz inverter'), ('The same, sized for seconds (SiC, three to a link)', n, '%.0f' % W['a']['ring'], 'The same; 92 switches in series'), ('Each place for its own passes', n, '%.0f' % W['b']['ring'], 'The same'), ('   if the rest weighs four times the switches', n, '%.0f' % W['e']['ring'], ''),
                         ('   every coil with its own cells (modular)', n, '%.0f' % W['c']['ring'], 'At this voltage modular converters exist for 50 Hz'), ('   with press-packs', n, '%.0f' % W['d']['ring'], 'Silicon at 2,500 Hz in series'), ('   and the coil\'s halves in series or parallel', n, 'about %.0f' % (W['b']['ring'] * (0.4 + 0.6 * hf)), 'Contactors for 80 kV'), ('Shared by coils 10 km apart, through cables', n / 2, '%.0f,000 of cable' % (COILS_M * 10000 * 9.7 / 1e3), 'Cables at 2,500 Hz'), ('Two coils in series on one', n / 2, 'as without', 'Twice the rating'))
    for a, b, c_, d_ in tab:
        log('   %-74s %6.1f million | %22s kg | %s' % (a, b, c_, d_))
    out['table'] = [list(x) for x in tab]
    log('   WHEN A PART FAILS.  A press-pack fails to a short and carries on; a module does not, so each string needs a spare or two that can be bridged.  An inverter that has to stop opens, and one coil of 14,190 is dead: 0.007% of the thrust.  Three to a link: a failed link takes three coils.')
    log('   A SLED THAT CRAWLS OR STOPS.  The link of three coils feeds even power down to standstill, but the switches that carry the current at that moment carry it for as long as it lasts: at a tenth of the current they can do so without a cooler for about a hundred times as long as at the full one, as round 53 has it for the leads.  At the landing zones the inverters need coolers.')
    jsave(out, 'B4.json'); log.close()


PARTS = dict(NEED=part_need, WEIGH=part_weigh, SHARE=part_share, WAYS=part_ways)
if __name__ == '__main__':
    for p in [a.upper() for a in sys.argv[1:]] or list(PARTS):
        t0 = time.time(); PARTS[p](); print('part %s done in %.0f s' % (p, time.time() - t0), flush=True)
