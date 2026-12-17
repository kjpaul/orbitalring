#!/usr/bin/env python3
"""
Round 54, beside Part C: what the LSM's end runs cost in thrust, and what each layout then asks of the current, the voltage,
the inverters, the tape and the launch's time (FORMULA on the thrusts of tools/round54_span.py part MOTOR).
Book: Orbital Ring Engineering, Volume III: Sections 9.11, 10.4, Tables 9.5 and 10.2 (a study; no default is changed, the book is not edited).
Run: python tools/round54_layout.py

Report: docs/round54_lsm_stator_cooling_inverters_and_coil_span_2026-12.md.  Formulas: docs/round54_derivations_2026-12.md (C6).
"""
import os as _os, sys as _sys
ROOT = _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))
_sys.path.insert(0, ROOT); _sys.path.insert(0, _os.path.join(ROOT, 'tools'))
import math

import numpy as np

import lsm_config as cfg
import lsm_physics as phys
from round54_cooling import Log, jload, jsave
from round54_inverters import COILS_SLED, I_PK

F0, M, G0 = 83.3e6, 8.996e6, 9.80665           # N, the flat winding's thrust at 2,088 A; kg, the heaviest launch; m/s2


def at(v, k, I):
    """Peak volts, apparent and real power of a coil at the speed v with the current I, when the winding links k of a flat one's flux."""
    s = min(1.0, cfg.V_CORNER / max(v, 1.0)); B = cfg.B_SLED_NOMINAL * s ** cfg.ALPHA_SLED
    E = k * phys.calc_EMF(cfg.N_STATOR, v, B, cfg.W_COIL, cfg.K_W); X = 2 * math.pi * v / 12 * cfg.L_COIL * I
    V = phys.calc_coil_voltage(E, X, cfg.DELTA_MAX, demagnetizing=True); return V, V * I / 2, 0.5 * E * I * math.sin(cfg.DELTA_MAX)


def current(v, k, Imax, Pmax):
    """The current that gives Pmax, or Imax if that is less."""
    I = Imax; P = at(v, k, I)[2]; return I if P <= Pmax else I * Pmax / P


def climb(k, Imax, Pmax):
    """Seconds to 5 km/s and to 30 km/s, and the seconds above 5 km/s at each current weighted by (I/2088)^3 (how the tape's heat goes)."""
    vs = np.linspace(1.0, 30e3, 6001); t = 0.0; t5 = None; h = 0.0
    for a, b in zip(vs[:-1], vs[1:]):
        v = (a + b) / 2; I = current(v, k, Imax, Pmax); F = COILS_SLED * at(v, k, I)[2] / v; dt = M * (b - a) / F; t += dt; h += (I / I_PK) ** 3 * v / 12 * dt
        if t5 is None and b >= 5e3:
            t5 = t
    return t5, t, h


def main():
    log = Log('C4_what_the_layout_asks.txt'); C1 = jload('C1.json')['neumann']; flat = C1['flat in the face, 6 m']; Pmax = at(5e3, 1.0, I_PK)[2]; out = {}
    log('What the place of the end runs costs (FORMULA on the thrusts of C1; a coil\'s own voltage for an ampere is kept as lsm_physics.py has it [ASSUMED: it was not worked out for each layout]).')
    rows = [('flat, as Table 10.2 counts it', 'flat in the face, 6 m'), ('1 m back, bands 0.5 to 1.5 m up (rounds 11 to 53)', "end runs 1 m behind the face, 0.5 to 1.5 m up (the book's winding), 6 m"), ('0.5 m back, the same bands', 'end runs 0.5 m behind, 6 m'), ('0.25 m back, the same bands', 'end runs 0.25 m behind, 6 m'), ('0.1 m back, bands 1 to 2 m up', 'end runs 0.1 m behind, 1 to 2 m up, 6 m'), ('0.1 m back, bands 1 to 1.5 m up', 'end runs 0.1 m behind, 1 to 1.5 m up, 6 m')]
    for name, same in (('(a) THE SAME LAUNCH: more current', True), ('(b) THE SAME CURRENT, 2,088 A at the most: a slower launch', False)):
        log(''); log('   ' + name); log('      %-52s | %5s %6s %7s | %6s | %7s %7s | %7s %7s | %9s %9s | %6s' % ('', 'of flat', 'MN', 't (sea)', 'A', 'kV at 5', 'kV at 30', 'MVA 5', 'MVA 30', 'min to 5', 'min to 30', 'heat'))
        h0 = climb(1.0, I_PK, Pmax)[2]
        for lab, key in rows:
            k = C1[key] / flat; Im = I_PK / k if same else I_PK; a5 = at(5e3, k, current(5e3, k, Im, Pmax)); a30 = at(30e3, k, current(30e3, k, Im, Pmax)); Sm = max(at(v, k, current(v, k, Im, Pmax))[1] for v in np.linspace(500, 30e3, 119)); t5, t30, h = climb(k, Im, Pmax)
            F = F0 * k * Im / I_PK; heat = h / h0 if not same else (1 / k) ** 2; out[('a ' if same else 'b ') + lab] = dict(k=k, I=Im, F=F, V5=a5[0], V30=a30[0], S5=a5[1], S30=a30[1], Smax=Sm, t5=t5, t30=t30, heat=heat)
            log('      %-52s | %5.3f %6.1f %7.0f | %6.0f | %7.1f %7.1f | %7.1f %7.1f | %9.1f %9.1f | %6.2f' % (lab, k, F / 1e6, F / G0 / 1e3, Im, a5[0] / 1e3, a30[0] / 1e3, a5[1] / 1e6, a30[1] / 1e6, t5 / 60, t30 / 60, heat))
    log(''); log('   (minutes: on the way up with %.0f t, power held to %.0f GW.  heat: the tape\'s in the climb against the flat winding\'s; (a) with as much more tape as current, so as the square of the current; (b) the same tape, as the cube of the current; both ESTIMATES, not runs.  At low speed the 100 kV limit of a coil is far away; at 30 km/s it is the thing to watch.)' % (M / 1e3, COILS_SLED * Pmax / 1e9))
    jsave(out, 'C4.json'); log.close()


if __name__ == '__main__':
    main()
