#!/usr/bin/env python3
"""
Round 57, Part B and Part D items 1 and 2: the motor on the leading windings of the flat stator.
Book: Orbital Ring Engineering, Volume III: Sections 9.10, 9.11, 10.4, Table 9.5, Equations 10.2 and 10.3 (a study; the book is not edited).
Run: python tools/round57_motor.py [part ...]     parts: B1 B3 D (default: all, in that order)

Report: docs/round57_lsm_stator_flat_winding_2026-12.md.  Formulas: docs/round57_derivations_2026-12.md (B1 to B4, G3).  Logs: runs/round57_logs/B*, D*.
The launches are lsm_simulation.py's own, each in a process of its own, with its new setting lsm_config.WINDING_SHARE (round 57) at the winding's share.
Nothing is changed on disk by a run: the sled's mass and, where said, the coil's inductance are set in that process only, as tools/round48_stator.py does.
"""
import os as _os, sys as _sys
ROOT = _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))
_sys.path.insert(0, ROOT); _sys.path.insert(0, _os.path.join(ROOT, 'tools'))
import json
import math
import os
import subprocess
import sys
import time

import numpy as np

import round53_bar as rb
import round57_winding as w
import round57_geom as g3

r48 = rb.r48
TAU, F_BOOK, G0 = w.TAU, w.F_BOOK, w.G0
MD = os.path.join(w.LOGS, 'md'); os.makedirs(MD, exist_ok=True)
COILS_SLED = r48.TAB['coils_facing_10km']
L_BOOK = r48.TAB['L_coil_cyclic']


def _lsm_main(arg, out):
    """One run of lsm_simulation.run_lsm_simulation with its braking, in this process only."""
    import contextlib
    os.environ.setdefault('MPLBACKEND', 'Agg')
    a = json.loads(open(arg).read())
    import lsm_config as cfg
    import lsm_simulation as sim
    cfg.WINDING_SHARE = float(a['share'])
    if a.get('sled_kgm') is not None:
        cfg.M_SLED_PER_M = a['sled_kgm']; cfg.M_SLED_EXTRA = a['extra_t'] * 1e3
    if a.get('L_coil') is not None:
        cfg.L_COIL = float(a['L_coil'])
    cfg.calc_derived()
    with open(out + '.txt', 'w', encoding='utf-8') as f, contextlib.redirect_stdout(f):
        sim.run_lsm_simulation(False, brake=True)
    n = 10
    np.savez(out + '.npz', t=np.array(sim.data_t)[::n], v=np.array(sim.data_v)[::n], x=np.array(sim.data_x)[::n], F=np.array(sim.data_F)[::n], P=np.array(sim.data_P_hysteresis)[::n], I=np.array(sim.data_I_stator)[::n],
             Bs=np.array(sim.data_B_sled)[::n], V=np.array(sim.data_V_coil)[::n], bt=np.array(sim.brake_t)[::n], bv=np.array(sim.brake_v)[::n], bx=np.array(sim.brake_x)[::n], bP=np.array(sim.brake_P_heat)[::n], bF=np.array(sim.brake_F)[::n])
    json.dump(dict(launch=sim.launch_result, brake=sim.brake_result, L_RING=cfg.L_RING, M_TOTAL=cfg.M_TOTAL, M_SLED=cfg.M_SLED_HARDWARE, I_PEAK=cfg.I_PEAK, share=cfg.WINDING_SHARE, L_COIL=cfg.L_COIL, P_STATOR_MAX=cfg.P_STATOR_MAX,
                   F_peak=max(sim.data_F), P_peak=max(sim.data_P_mech), V_peak=max(sim.data_V_coil), V_end=sim.data_V_coil[-1], I_end=sim.data_I_stator[-1], S_peak=max(0.5 * a_ * b_ for a_, b_ in zip(sim.data_V_coil, sim.data_I_stator)),
                   t_5=next((t_ for t_, v_ in zip(sim.data_t, sim.data_v) if v_ >= 5000.0), None)), open(out + '.json', 'w'), default=float)


def launch(name, share, sled=None, L_coil=None):
    """A launch and its braking by lsm_simulation.py (SIM), kept under runs/round57_logs/md.  sled None: the book's 525 kg on a meter (10,250 t with the spacecraft)."""
    base = os.path.join(MD, name)
    if not os.path.exists(base + '.json'):
        arg = base + '_arg.json'; json.dump(dict(share=share, sled_kgm=sled['sled_kgm'] if sled else None, extra_t=sled['extra_t'] if sled else None, L_coil=L_coil), open(arg, 'w'))
        env = dict(os.environ, MPLBACKEND='Agg', PYTHONUTF8='1'); env.pop('ORBITAL_RING_LSM_STATOR', None)
        r = subprocess.run([sys.executable, os.path.abspath(__file__), '_LSM', arg, base], env=env, capture_output=True, text=True, cwd=ROOT)
        if r.returncode != 0:
            raise RuntimeError(r.stderr[-3000:])
    J = json.load(open(base + '.json')); Z = np.load(base + '.npz'); J.update({k: Z[k] for k in Z.files}); J['name'] = name; return J


def coil(v, k, Imax, L, vc):
    """Peak volts at a coil's terminals, its volt-amperes and its power at the speed v: a winding with the share k of the flat coil's flux, the most current Imax,
    the corner speed vc, the coil's inductance L.  lsm_physics.py's back-EMF and phasor sum, as lsm_simulation.py uses them (B1)."""
    import lsm_config as cfg, lsm_physics as phys
    s = min(1.0, vc / max(v, 1.0)); B = cfg.B_SLED_NOMINAL * s ** cfg.ALPHA_SLED; I = Imax * s ** (1 - cfg.ALPHA_SLED)
    E = k * phys.calc_EMF(cfg.N_STATOR, v, B, cfg.W_COIL, cfg.K_W); X = 2 * math.pi * v / (2 * TAU) * L * I; V = phys.calc_coil_voltage(E, X, cfg.DELTA_MAX)
    return dict(V=V, I=I, S=V * I / 2, P=0.5 * E * I * math.sin(cfg.DELTA_MAX), E=E, X=X)


def most(k, Imax, L, vc):
    vs = np.linspace(100.0, 30e3, 600); r = [coil(float(v), k, Imax, L, vc) for v in vs]; i = int(np.argmax([q['S'] for q in r])); j = int(np.argmax([q['V'] for q in r])); return r[i]['S'], float(vs[i]), r[j]['V'], float(vs[j])


def windings():
    return [g3.lead(c) for c, _, _ in g3.LEAD]


def part_b1():
    log = w.Log('B1_the_motor_on_the_leading_windings.txt'); out = {}; s44 = r48.sled_figures()[0]
    log('Part B item 1.  The motor on each leading winding.  The book has 83.3 MN at 2,088 A (Equation 10.2), 416 GW, 190 minutes with 10,250 t, 83 kV at 30 km/s and 86.6 MVA for a coil (Table 9.5).')
    log('   A run\'s figure is not the design\'s.  Thrust: SIM (A3).  Minutes: SIM, lsm_simulation.py with WINDING_SHARE (B3).  Volts and MVA: FORMULA on lsm_physics.py (B1) with the coil\'s inductance of this round (SIM, G3).')
    log('   The coil\'s inductance, 17 turns, by Neumann\'s integral over every turn of the winding in its place (G3).  lsm_config.py has %.3f mH, worked out in rounds 11 and 12 for flat coils 6 m by 2 m.' % (L_BOOK * 1e3))
    for W in windings():
        Lc, Ls = g3.cyclic_inductance(W); k = W.share; out[W.code] = dict(k=k, L=Lc, Ls=Ls, name=W.text, face=W.face, turn=W.turn_m)
        log(''); log('   %s: %s' % (W.code, W.text)); log('      thrust at 2,088 A: %.1f MN, %.3f of 83.3 MN; at sea level it would hold %.0f t.  Face %.2f m high.  Coil inductance %.3f mH.' % (k * F_BOOK / 1e6, k, k * F_BOOK / G0 / 1e3, W.face, Lc * 1e3))
        for case, Im, vc in (('(a) the book\'s current, 2,088 A at the most', rb.I_PK, 5000.0 / k), ('(b) the current that gives the book\'s 83.3 MN', rb.I_PK / k, 5000.0)):
            r = {}
            for nm, sled in (('book', None), ('rounds', s44)):
                J = launch('%s_%s_%s' % (W.code, 'a' if Im == rb.I_PK else 'b', nm), k if Im == rb.I_PK else 1.0, sled); r[nm] = J
            S, vS, V, vV = most(k, Im, Lc, vc); S0, _, V0, _ = most(k, Im, L_BOOK, vc); c30 = coil(30e3, k, Im, Lc, vc); c30b = coil(30e3, k, Im, L_BOOK, vc)
            out[W.code][case[:3]] = dict(I=Im, vc=vc, F=k * F_BOOK * Im / rb.I_PK, t_book=r['book']['launch']['t'], t_rounds=r['rounds']['launch']['t'], brake_book=r['book']['brake']['duration_s'], brake_rounds=r['rounds']['brake']['duration_s'], V30=c30['V'], I30=c30['I'], E30=c30['E'], X30=c30['X'], V30_bookL=c30b['V'], S=S, vS=vS, Vmax=V, vV=vV, S_bookL=S0, GVA=S * COILS_SLED, pf=c30['P'] / c30['S'])
            log('      %s: %.0f A; thrust %.1f MN (%.0f t at sea level) up to %.2f km/s, then 416 GW' % (case, Im, k * F_BOOK * Im / rb.I_PK / 1e6, k * F_BOOK * Im / rb.I_PK / G0 / 1e3, vc / 1e3))
            log('          to 30 km/s: %.1f minutes with the book\'s 10,250 t, %.1f minutes with the rounds\' %.0f t; the sled\'s braking afterward %.1f and %.1f minutes' % (r['book']['launch']['t'] / 60, r['rounds']['launch']['t'] / 60, r['rounds']['M_TOTAL'] / 1e3, r['book']['brake']['duration_s'] / 60, r['rounds']['brake']['duration_s'] / 60))
            log('          at 30 km/s: %.0f A, back-EMF %.1f kV, the coil\'s own %.1f kV, at the terminals %.1f kV (with lsm_config.py\'s %.3f mH: %.1f kV); power factor %.3f' % (c30['I'], c30['E'] / 1e3, c30['X'] / 1e3, c30['V'] / 1e3, L_BOOK * 1e3, c30b['V'] / 1e3, c30['P'] / c30['S']))
            log('          the most a coil takes at one time: %.1f MVA at %.1f km/s (%.1f with %.3f mH); the coils under the sled together %.0f GVA; the highest voltage %.1f kV at %.1f km/s' % (S / 1e6, vS / 1e3, S0 / 1e6, L_BOOK * 1e3, S * COILS_SLED / 1e9, V / 1e3, vV / 1e3))
    r = {}
    for nm, sled in (('book', None), ('rounds', s44)):
        r[nm] = launch('flat_%s' % nm, 1.0, sled)
    S, vS, V, vV = most(1.0, rb.I_PK, L_BOOK, 5000.0); c30 = coil(30e3, 1.0, rb.I_PK, L_BOOK, 5000.0); out['flat'] = dict(t_book=r['book']['launch']['t'], t_rounds=r['rounds']['launch']['t'], V30=c30['V'], S=S, GVA=S * COILS_SLED, brake_book=r['book']['brake']['duration_s'], brake_rounds=r['rounds']['brake']['duration_s'])
    log(''); log('   THE BOOK\'S FLAT COIL, for comparison (the same tools): %.1f minutes with 10,250 t and %.1f with the rounds\' sled; %.1f kV at 30 km/s; %.1f MVA at one time, %.0f GVA under the sled.' % (r['book']['launch']['t'] / 60, r['rounds']['launch']['t'] / 60, c30['V'] / 1e3, S / 1e6, S * COILS_SLED / 1e9))
    log('   (Table 9.5\'s 86.6 MVA is the highest voltage times the highest current, which never come together: round 54.)')
    w.jsave(out, 'B1.json'); log.close()


def part_b3():
    log = w.Log('B3_the_design_launch_with_the_new_setting.txt'); s44 = r48.sled_figures()[0]; B1 = w.jload('B1.json'); out = {}
    log('Part B item 3.  The design launch (5,000 t to 30 km/s, with the sled\'s braking) by lsm_simulation.py with lsm_config.WINDING_SHARE at each leading winding\'s share (SIM).')
    log('   The setting gives the share of the thrust and of the back-EMF for an ampere, and holds 2,088 A up to 5 km/s / share, where the power reaches 416.47 GW.')
    log('   "own L": the same run with the coil\'s inductance of this round set in that process (it changes the voltage only).  The stator\'s heat that lsm_simulation.py prints is its strip model\'s for rounds 11 to 13\'s winding: not this winding\'s (Part C has that).')
    log('   %-28s %7s | %9s %8s %8s %9s | %9s %9s %9s | %9s %9s' % ('', 'share', 'peak MN', 'peak GW', 'to 5 km/s', 'to 30, min', 'laps', 'kV at 30', 'peak kV', 'brake min', 'brake kV'))
    rows = [('the book (setting at 1.0)', 1.0, None)] + [(c, B1[c]['k'], B1[c]['L']) for c, _, _ in g3.LEAD]
    for mass, sled in (('the book\'s sled, 10,250 t', None), ('the rounds\' sled, 8,996 t', s44)):
        log('   %s' % mass)
        for nm, k, Lc in rows:
            for own in ((False, True) if Lc else (False,)):
                J = launch('%s_%s%s' % ('flat' if Lc is None else nm + '_a', 'book' if sled is None else 'rounds', '_ownL' if own else ''), k, sled, Lc if own else None); la, br = J['launch'], J['brake']
                out['%s|%s|%s' % (mass, nm, own)] = dict(k=k, F=J['F_peak'], P=J['P_peak'], t5=J['t_5'], t=la['t'], x=la['x'], V_end=J['V_end'], V_peak=J['V_peak'], brake=br['duration_s'], brake_V=br['V_peak'])
                log('   %-28s %7.4f | %9.2f %8.2f %7.1f s %9.1f | %9.2f %9.1f %9.1f | %9.1f %9.1f' % (nm + (', own L' if own else ''), k, J['F_peak'] / 1e6, J['P_peak'] / 1e9, J['t_5'], la['t'] / 60, la['x'] / J['L_RING'], J['V_end'] / 1e3, J['V_peak'] / 1e3, br['duration_s'] / 60, br['V_peak'] / 1e3))
    log('   The book\'s run with the setting at its default prints what it printed before the change, byte for byte (B2_book_run_before_the_change.txt, B2_book_run_after_the_change.txt).')
    w.jsave(out, 'B3.json'); log.close()


def part_d():
    log = w.Log('D1_the_5_m_coil_and_the_inverters.txt'); out = {}; B1 = w.jload('B1.json')
    log('Part D items 1 and 2.  A VARIANT, not chosen: the coil that spans 5 m of its 6 m pole on the leading windings (SIM for the thrust, A3\'s method; FORMULA for the rest).')
    log('   The sled\'s poles stay 6 m apart, so the frequency stays 2,500 Hz at 30 km/s (round 54).  A 5 m coil has 62 end runs past a place in place of 74.')
    log('   %-4s | %-22s %-22s | %-18s %-18s | %-18s %-18s | %-16s' % ('', 'thrust at 2,088 A, MN', 'current for 83.3 MN', 'face, m', 'turn, m', 'tape m on a meter', 'tape kg (36 tapes)', 'thrust for a kg'))
    for c, _, text in g3.LEAD:
        a = g3.lead(c); b = g3.lead(c, S=5.0); row = {}
        for nm, W in (('6', a), ('5', b)):
            m = 2 * rb.LOOPS_M * W.turn_m * 36; row[nm] = dict(k=W.share, F=W.share * F_BOOK, I=rb.I_PK / W.share, face=W.face, turn=W.turn_m, tape_m=m, kg=m * rb.r48.TAB['tape_kg_per_m_ring'] / (2 * rb.LOOPS_M * 20.0 * 30))
        out[c] = row; x, y = row['6'], row['5']
        log('   %-4s | 6 m %5.1f, 5 m %5.1f   6 m %4.0f A, 5 m %4.0f A | 6 m %4.2f, 5 m %4.2f  6 m %5.2f, 5 m %5.2f | %6.0f and %6.0f   %5.1f and %5.1f     | %.2f and %.2f MN' % (c, x['F'] / 1e6, y['F'] / 1e6, x['I'], y['I'], x['face'], y['face'], x['turn'], y['turn'], x['tape_m'], y['tape_m'], x['kg'], y['kg'], x['F'] / 1e6 / x['kg'], y['F'] / 1e6 / y['kg']))
    log('   (L2 keeps six bundles with the 5 m coil, though five would do: three in front and two behind was not laid out.  L3 keeps six planes.)')
    log(''); log('THE INVERTERS: round 54\'s figures again at the leading windings\' current and voltage (FORMULA, B1).  No new study.')
    log('   %-4s %-46s | %8s %9s | %9s %9s | %9s' % ('', '', 'A', 'kV at 30', 'MVA once', 'GVA sled', 'V x I peaks'))
    S, vS, V, vV = most(1.0, rb.I_PK, L_BOOK, 5000.0); log('   %-4s %-46s | %8.0f %9.1f | %9.1f %9.0f | %9.1f' % ('', 'the book\'s flat coil (round 54: 29.6 MVA, 419 GVA)', rb.I_PK, coil(30e3, 1.0, rb.I_PK, L_BOOK, 5000.0)['V'] / 1e3, S / 1e6, S * COILS_SLED / 1e9, V * rb.I_PK / 2e6)); out['inv'] = {}
    for c, _, text in g3.LEAD:
        for cs in ('(a)', '(b)'):
            q = B1[c][cs]; out['inv'][c + cs] = q; log('   %-4s %-46s | %8.0f %9.1f | %9.1f %9.0f | %9.1f' % (c, 'the book\'s current' if cs == '(a)' else 'the current for 83.3 MN', q['I'], q['V30'] / 1e3, q['S'] / 1e6, q['GVA'] / 1e9, q['Vmax'] * q['I'] / 2e6))
    log('   "V x I peaks": the highest voltage times the highest current, the way Table 9.5 counts its 86.6 MVA.  Round 54\'s weights (421 to 907 kg on a meter of ring) go with the switches\' voltage times current,')
    log('   so they change in the ratio of the last column to the book\'s coil\'s.')
    w.jsave(out, 'D1.json'); log.close()


def part_ride():
    import round57_ways as ways
    log = w.Log('A4_the_sled_off_the_middle.txt'); out = {}
    log('Beside Part A item 4.  The sled does not ride at the middle of the track: Section 11.4 of the draft has its magnets 49 mm outside the ladders\' middle lines at the release,')
    log('   and the ladders\' push is greatest at 125 mm.  The motor\'s poles move with the sled, up or down the stator\'s face.  Thrust at 2,088 A with the poles moved (SIM, the FORCE method on every turn):')
    log('   %-4s | %s' % ('', '  '.join('%4.0f mm' % (d * 1e3) for d in (0.0, 0.025, 0.049, 0.075, 0.125, 0.2))))
    for c, _, text in g3.LEAD + (('flat', None, 'the book\'s flat coil'),):
        tpl = g3.lead(c).tpl if c != 'flat' else [(TAU, ways.route(1.0, 0.0))]; row = []
        for d in (0.0, 0.025, 0.049, 0.075, 0.125, 0.2):
            k = []
            for S, r in tpl:
                up = [(y, max(z - d, 0.0) if z > 0 else 0.0) for y, z in r]; dn = [(y, z + d if z > 0 else 0.0) for y, z in r]; k.append(2 * abs(ways.half(up) + ways.half(dn)) * math.sin(math.pi * S / (2 * TAU)))
            row.append(w.FAC * float(np.mean(k)))
        out[c] = row; log('   %-4s | %s MN   (%s)' % (c, '  '.join('%7.1f' % (x / 1e6) for x in row), ', '.join('%.3f' % (x / row[0]) for x in row[1:])))
    log('   The poles\' own height (2 m) and the gap are kept.  Whether the motor\'s poles are set on the sled so that they sit at the middle of the stator at the release, or at rest, is not drawn.')
    w.jsave(out, 'A4.json'); log.close()


def part_box():
    log = w.Log('D2_the_box_an_estimate.txt'); out = {}; RHO, BACK = 1904.0, 5e-3; cu, cw = w.channel(4, 9.0); TG = w.T_GROUND; ch = cu * cw; sides_m = 2 * rb.LOOPS_M
    log('Beside Part D item 3.  The glass fiber of the stator\'s cold body for a flat winding, by round 53\'s rule (its B2) on this round\'s sections (FORMULA; an ESTIMATE, nothing here is designed).')
    log('   Round 53\'s rule: %.1f mm in front for the coil\'s voltage, %.0f mm behind, solid between the channels, 1,904 kg/m3.  Round 53 had 596 kg on a meter of ring for the winding with its legs and its bands 1 m back.' % (TG * 1e3, BACK * 1e3))
    log('   Four stacks of 9, a channel %.1f by %.1f mm.  For each: the zone of the sides below the bundles, and the two zones of the end runs; the channels\' own section is taken out.' % (cu * 1e3, cw * 1e3))
    for c, _, text in g3.LEAD:
        W = g3.lead(c); zb = W.z0 - 0.03; Hb = W.zhi - W.zlo + cw + 2 * TG; rows = []
        if c == 'L1':
            cases = [('as laid', TG + cw + BACK, TG + cu + TG + cw + TG + cu + BACK)]
        elif c == 'L2':
            Db = 2 * cu + w.RIB_SAME; cases = [('as laid', TG + cw + BACK, TG + Db + TG + cw + TG + Db + BACK)]
        else:
            deep = TG + 6 * cw + 5 * TG + BACK; Hb = W.zhi - W.zlo + cu + 2 * TG; cases = [('as laid, one solid body six planes deep', deep, deep), ('with the sides brought forward into the face below the bundles', TG + cw + BACK, deep)]
        for nm, t_side, t_band in cases:
            a_side = 2 * zb * t_side - sides_m * ch * 2 * zb; a_band = 2 * (Hb * t_band - w.RUNS * ch) - sides_m * ch * Hb; kg = 2 * (a_side + a_band) * RHO; rows.append((nm, kg, t_side, t_band, Hb))
            log('   %s, %s: sides\' zone %.2f m high and %.0f mm thick, end runs\' zones %.2f m high and %.0f mm thick: %.0f kg of glass fiber on a meter of ring' % (c, nm, 2 * zb, t_side * 1e3, Hb, t_band * 1e3, kg))
        out[c] = rows
    log('   The foils\' surface and what stands on it, the straps, the headers and the leads were not worked out for these shapes.')
    w.jsave(out, 'D2.json'); log.close()


PARTS = dict(B1=part_b1, B3=part_b3, D=part_d, RIDE=part_ride, BOX=part_box)
if __name__ == '__main__':
    if len(sys.argv) > 1 and sys.argv[1] == '_LSM':
        _lsm_main(sys.argv[2], sys.argv[3])
    else:
        for p in [a.upper() for a in sys.argv[1:]] or list(PARTS):
            t0 = time.time(); PARTS[p](); print('part %s done in %.0f s' % (p, time.time() - t0), flush=True)
