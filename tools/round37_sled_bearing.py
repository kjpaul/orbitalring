#!/usr/bin/env python3
"""
Round 37: a first sizing of the sled's own bearing and rails (the bearing between the mass driver's sled and the casing).
Book: Orbital Ring Engineering, Volume I: Chapters 7, 10, 16 and 19 (a study; no default is changed).
Run: python tools/round37_sled_bearing.py [part ...]     parts: A B C0 C1 C2 C3 C4 C5 D E E2 F G H (default: all, in that order; about 50 minutes,
     nearly all of it the field runs of C1 and C3, which are kept in runs/round37_logs/fd_*.json and not made again)
Environment: ORBITAL_RING_ALT_KM, ORBITAL_RING_CABLE, ORBITAL_RING_HW_KGM (the ring, through ring_altitude.py)

Brief: Vol_III/Claude_Code_instructions_round37_sled_bearing_2026-12-14.md.  Report: docs/round37_sled_bearing_2026-12.md.
Formulas: docs/round37_derivations_2026-12.md (V1 to V9).  Logs: runs/round37_logs/.

What is taken from the repository and not written again here:
  the launches             lsm_simulation.py, run as it stands with --v_launch, --mass, --sled-length and --save-csv
  the field and the pull   magnetostatic_2d.Grid and compensation_fields.build_track / track_curve (two-dimensional, saturating iron)
  the tape                 the THEVA curves at 70 K and 77.5 K through bearing_design.read_theva and bearing_optimize.read_theva_file
  the plate material       levitation_config (sintered iron in resin: 1.2 T, relative permeability 200, 1e-4 ohm m, 7,870 kg/m3)
  the ring                 ring_altitude.design(m_load=...), the sizing quadratic of the book
  the deployment           lim_simulation.py --rising-radius --m_load=..., with the design run's settings (run_all.LIM_DESIGN)
Nothing of a launch's thrust or profile is assumed: every speed, acceleration and time below is read from a run of lsm_simulation.py.
"""
import os as _os, sys as _sys
ROOT = _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))
_sys.path.insert(0, ROOT)
import csv
import json
import math
import os
import subprocess
import sys
import time

import numpy as np

import ring_altitude as ring
import lsm_config as lsm
import levitation_config as lc

LOGS = os.path.join(ROOT, 'runs', 'round37_logs')
os.makedirs(LOGS, exist_ok=True)
MU0 = 4e-7 * math.pi

# ----------------------------------------------------------------------------------------------------------------------
# The ring, the sled and the spacecraft, all from the repository
# ----------------------------------------------------------------------------------------------------------------------
R = ring.R_ORBIT                    # 7,078,137 m
G_LOC = ring.G_LOCAL                # 7.956 m/s2, gravity at the ring
V_CAS = ring.V_GROUND_SYNC          # 516.1 m/s, the casing's own speed in space
V_ORB = ring.V_ORBIT                # 7,504.3 m/s
L_RING = ring.L_RING
M_SLED = lsm.M_SLED_PER_M           # 525 kg/m
L_SLED = lsm.L_SLED                 # 10,000 m
M_SC = lsm.M_SPACECRAFT             # 5,000,000 kg
L_SC = 100.0                        # m, the length the spacecraft rests on (Section 7.7; Chapters 10 and 16 and rounds 33 to 36 use 124 m)
L_SC_B = 124.0
G0 = lsm.G_0

# materials
RHO_CNT, S_CNT, E_CNT = ring.RHO_CNT, ring.SIGMA_CABLE, ring.E_CNT          # 1,700 kg/m3, 12.5 GPa working, 500 GPa
KSI = 6.894757e6                                                             # the carbon fibre of tools/round14_truss_spreader.py (IM7 / 8552)
E_CF = 0.75 * 21.7e3 * KSI; SC_CF = 0.75 * 245.0 * KSI
RHO_CF = 0.60 * 1770.0 + 0.40 * 0.0470 * 27679.9
S_CF = SC_CF / 2.0                                                           # factor of safety 2, as Chapter 12's frames
RHO_LAM = 7650.0                    # kg/m3, laminated electrical steel (bearing_design.RHO_LAM)
RHO_SINT = lc.FERRO_DENSITY         # 7,870 kg/m3
TAPE_T, TAPE_RHO = 0.08e-3, 8890.0  # m and kg/m3, the tape of the casing's bearing [UNVERIFIED there]
CASING_PER_CABLE = 8.631            # kg of cable and hardware for each kg of casing (ring_altitude, Chapter 16)


class Log:
    def __init__(self, name):
        self.path = os.path.join(LOGS, name)
        self.f = open(self.path, 'w', encoding='utf-8')
        self('%s   (tools/round37_sled_bearing.py, %s)' % (name, time.strftime('%Y-%m-%d %H:%M')))

    def __call__(self, s=''):
        print(s, flush=True)
        self.f.write(s + '\n'); self.f.flush()

    def close(self):
        self.f.close()


def a_out(v_casing):
    """Net outward acceleration of something that moves at v over the casing (m/s2): plus is away from the Earth."""
    return (v_casing + V_CAS) ** 2 / R - G_LOC


# ----------------------------------------------------------------------------------------------------------------------
# PART A: the loads, from lsm_simulation.py
# ----------------------------------------------------------------------------------------------------------------------
CLASSES = (('Transfer to geosynchronous orbit', 9.8e3), ('Transfer to the Moon', 10.5e3), ('Mars, minimum energy', 11.0e3), ('Mars, fast transit', 12.0e3),
           ('Crewed limit of 3 g', 16.3e3), ('Cargo, 30 km/s over the casing', 30e3 + V_CAS))
# the two light craft: released at 10.5 km/s in space; the sled's length is chosen so that the motor's thrust at its coil
# current gives 1 g on the loaded sled (formula V1): 200 m for 50 t and 2,000 m for 500 t
LIGHT = (('Light craft of 50 t to the Moon', 10.5e3, 50.0, 200.0), ('Light craft of 500 t to the Moon', 10.5e3, 500.0, 2000.0))


def craft_length(mass_kg):
    """The length the craft rests on: 100 m for 5,000 t, and the same shape and density for a lighter craft [ASSUMED]."""
    return L_SC * (mass_kg / M_SC) ** (1.0 / 3.0)


def launch(v_space, mass_t=5000.0, sled_m=10000.0):
    """One run of lsm_simulation.py with its series: nothing of the profile is assumed here."""
    tag = 'v%d_m%d_L%d' % (round(v_space), round(mass_t), round(sled_m))
    out = os.path.join(LOGS, 'md', tag)
    os.makedirs(out, exist_ok=True)
    txtp = os.path.join(out, 'launch.txt'); csvp = os.path.join(out, 'graphs_lsm', 'lsm_data.csv')
    if not (os.path.exists(txtp) and os.path.exists(csvp)):
        env = dict(os.environ, ORBITAL_RING_OUT=out, MPLBACKEND='Agg', PYTHONUTF8='1')
        args = [sys.executable, os.path.join(ROOT, 'lsm_simulation.py'), '--v_launch=%.1f' % (v_space - V_CAS), '--save-csv']
        if mass_t != 5000.0:
            args.append('--mass=%g' % mass_t)
        if sled_m != 10000.0:
            args.append('--sled-length=%g' % sled_m)
        txt = subprocess.run(args, env=env, capture_output=True, text=True, cwd=ROOT).stdout
        with open(txtp, 'w', encoding='utf-8') as f:
            f.write(txt)
    cols = {}
    with open(csvp, encoding='utf-8') as f:
        rd = csv.reader(f); head = next(rd)
        rows = np.array([[float(x) for x in r] for r in rd if r])
    for k, h in enumerate(head):
        cols[h.split(' (')[0]] = rows[:, k]
    return dict(tag=tag, log=os.path.relpath(txtp, ROOT).replace('\\', '/'), t=cols['t'], v=cols['v'], x=cols['x'], a=cols['a'], F=cols['F'], P=cols['P_mech'],
                a_net=cols['a_radial_net'], mass=mass_t * 1e3, sled_m=sled_m)


def brake_of(v_space, mass_t, sled_m):
    """The braking of the empty sled after the release, from lsm_simulation.py --brake: minutes and km."""
    import re
    tag = 'v%d_m%d_L%d_brake' % (round(v_space), round(mass_t), round(sled_m))
    out = os.path.join(LOGS, 'md', tag)
    os.makedirs(out, exist_ok=True)
    txtp = os.path.join(out, 'launch.txt')
    if not os.path.exists(txtp):
        env = dict(os.environ, ORBITAL_RING_OUT=out, MPLBACKEND='Agg', PYTHONUTF8='1')
        args = [sys.executable, os.path.join(ROOT, 'lsm_simulation.py'), '--v_launch=%.1f' % (v_space - V_CAS), '--brake', '--mass=%g' % mass_t, '--sled-length=%g' % sled_m]
        with open(txtp, 'w', encoding='utf-8') as f:
            f.write(subprocess.run(args, env=env, capture_output=True, text=True, cwd=ROOT).stdout)
    txt = open(txtp, encoding='utf-8').read()
    return dict(minutes=float(re.search(r'Braking time:\s*([\d\.,]+)', txt).group(1).replace(',', '')), km=float(re.search(r'Distance:\s*([\d\.,]+) km', txt).group(1).replace(',', '')),
                log=os.path.relpath(txtp, ROOT).replace('\\', '/'))


def at_speed(L, v):
    """The run's series at the speed v over the casing (interpolated between two steps)."""
    return {k: float(np.interp(v, L['v'], L[k])) for k in ('t', 'x', 'a', 'F', 'P', 'a_net')}


def part_a():
    log = Log('partA_loads.txt')
    log('Part A.  The loads on the sled\'s rails.  Every speed, time, thrust and acceleration is read from a run of lsm_simulation.py (SIM);')
    log('the load on a meter of rail is that run\'s outward acceleration times the mass on that meter (FORMULA V1).')
    log('Plus is away from the casing (the sled pulls outward), minus is toward the casing (the sled presses on it).')
    log('The ring: radius %.0f m, gravity there %.4f m/s2, the casing\'s own speed %.1f m/s, orbital velocity %.1f m/s.' % (R, G_LOC, V_CAS, V_ORB))
    log('The sled: %.0f kg/m, %.0f m.  The spacecraft: %.0f t on %.0f m (Section 7.7; 124 m in Chapters 10 and 16).' % (M_SLED, L_SLED, M_SC / 1e3, L_SC))
    log('')
    D = launch(30e3 + V_CAS)
    log('1. The design launch (%s): %.1f min, %.1f km, %.2f laps.' % (D['log'], D['t'][-1] / 60, D['x'][-1] / 1e3, D['x'][-1] / L_RING))
    v_orb_cas = float(np.interp(0.0, D['a_net'], D['v']))
    log('   The load changes direction at %.0f m/s over the casing (%.0f m/s in space), %.1f min into the launch.' % (v_orb_cas, v_orb_cas + V_CAS, at_speed(D, v_orb_cas)['t'] / 60))
    log('')
    log('   %-22s %8s %9s %10s %13s %13s %11s %10s %11s %11s' % ('speed over the casing', 'time', 'outward', 'outward', 'under craft', 'under craft', 'bare sled', 'thrust', 'along track', 'craft pulls'))
    log('   %-22s %8s %9s %10s %13s %13s %11s %10s %11s %11s' % ('', 'min', 'm/s2', 'g', 'kN/m (100 m)', 'kN/m (124 m)', 'kN/m', 'MN', 'm/s2', 'back, MN'))
    rows = {}
    for name, v in (('at rest', 0.0), ('1 km/s', 1e3), ('5 km/s', 5e3), ('orbital', v_orb_cas), ('10 km/s', 10e3), ('20 km/s', 20e3), ('30 km/s (release)', D['v'][-1])):
        s = at_speed(D, v)
        q100 = (M_SC / L_SC + M_SLED) * s['a_net']; q124 = (M_SC / L_SC_B + M_SLED) * s['a_net']; qb = M_SLED * s['a_net']
        rows[name] = dict(v=v, q100=q100, q124=q124, qb=qb, **s)
        log('   %-22s %8.1f %9.2f %10.2f %13.0f %13.0f %11.1f %10.2f %11.2f %11.1f' % (name, s['t'] / 60, s['a_net'], s['a_net'] / G0, q100 / 1e3, q124 / 1e3, qb / 1e3, s['F'] / 1e6, s['a'], M_SC * s['a'] / 1e6))
    rel = rows['30 km/s (release)']
    log('')
    log('   At the release the spacecraft alone pulls outward with %.0f MN and the whole sled with %.0f MN.' % (M_SC * rel['a_net'] / 1e6, (M_SC + M_SLED * L_SLED) * rel['a_net'] / 1e6))
    log('   Check against the book session\'s arithmetic: 123.6 m/s2 (here %.2f), 618 MN (here %.1f), 6.2 MN/m on 100 m (here %.3f), 65 kN/m (here %.1f),' % (rel['a_net'], M_SC * rel['a_net'] / 1e6, M_SC / L_SC * rel['a_net'] / 1e6, rel['qb'] / 1e3))
    log('   396 kN/m at rest (here %.1f).  All five agree.  The book\'s 6,245 kN/m (Equation 7.4) counts the sled\'s own 525 kg/m with the spacecraft.' % (-M_SC / L_SC * rows['at rest']['a_net'] / 1e3))
    log('   The time in which the load is large: above nine tenths of the release load for the last %.1f min, above half of it for the last %.1f min, above a tenth of it for the last %.1f min.' % (
        (D['t'][-1] - float(np.interp(0.9 * rel['a_net'], D['a_net'], D['t']))) / 60,
        (D['t'][-1] - float(np.interp(0.5 * rel['a_net'], D['a_net'], D['t']))) / 60, (D['t'][-1] - float(np.interp(0.1 * rel['a_net'], D['a_net'], D['t']))) / 60))
    log('   Round 35\'s 4.6 MN/m for 4 ms is the same load at another speed and length: 576 MN at 29 km/s on 124 m is %.2f MN/m for %.1f ms.' % (
        M_SC * a_out(29e3) / L_SC_B / 1e6, L_SC_B / 29e3 * 1e3))
    log('   At 30 km/s on 124 m it is %.2f MN/m for %.1f ms, and on 100 m %.2f MN/m for %.1f ms.  The impulse on a meter of rail is the same, %.1f kN s.' % (
        M_SC * rel['a_net'] / L_SC_B / 1e6, L_SC_B / 30e3 * 1e3, M_SC * rel['a_net'] / L_SC / 1e6, L_SC / 30e3 * 1e3, M_SC * rel['a_net'] / 30e3 / 1e3))
    log('')
    log('2. The six launches of Table 10.1, each run with the 5,000 t spacecraft on the 10 km sled, and the two light craft.')
    log('   %-36s %9s %8s %7s %8s %9s %12s %10s %12s %10s' % ('launch', 'release', 'time', 'laps', 'outward', 'craft', 'under craft', 'bare sled', 'at rest,', 'thrust'))
    log('   %-36s %9s %8s %7s %8s %9s %12s %10s %12s %10s' % ('', 'km/s', 'min', '', 'g', 'length m', 'kN/m', 'kN/m', 'craft kN/m', 'peak MN'))
    table = []
    for name, vs in CLASSES:
        Lc = launch(vs)
        an = Lc['a_net'][-1]; q = (M_SC / L_SC + M_SLED) * an
        table.append(dict(name=name, v_space=vs, minutes=Lc['t'][-1] / 60, laps=Lc['x'][-1] / L_RING, a_net=an, q_craft=q, q_bare=M_SLED * an, L_craft=L_SC, mass=M_SC, sled=L_SLED,
                          q_rest=(M_SC / L_SC + M_SLED) * Lc['a_net'][0], log=Lc['log'], F=float(Lc['F'].max()), P=float(Lc['P'].max())))
    for name, vs, mt, Ls in LIGHT:
        Lc = launch(vs, mt, Ls)
        lc_ = craft_length(mt * 1e3); an = Lc['a_net'][-1]
        table.append(dict(name=name, v_space=vs, minutes=Lc['t'][-1] / 60, laps=Lc['x'][-1] / L_RING, a_net=an, q_craft=(mt * 1e3 / lc_ + M_SLED) * an, q_bare=M_SLED * an, L_craft=lc_,
                          mass=mt * 1e3, sled=Ls, q_rest=(mt * 1e3 / lc_ + M_SLED) * Lc['a_net'][0], log=Lc['log'], F=float(Lc['F'].max()), P=float(Lc['P'].max())))
    for r in table:
        log('   %-36s %9.2f %8.1f %7.3f %8.2f %9.1f %12.1f %10.2f %12.1f %10.2f' % (r['name'], r['v_space'] / 1e3, r['minutes'], r['laps'], r['a_net'] / G0, r['L_craft'], r['q_craft'] / 1e3, r['q_bare'] / 1e3, r['q_rest'] / 1e3, r['F'] / 1e6))
    log('   The light sleds: %s.' % '; '.join('%s on a %.0f m sled of %.1f t, peak power %.1f GW, log %s' % (r['name'], r['sled'], r['sled'] * M_SLED / 1e3, r['P'] / 1e9, r['log']) for r in table[6:]))
    log('   [ASSUMED] a light craft has the shape and the density of the 5,000 t one, so it rests on 100 m x (mass / 5,000 t)^(1/3).')
    for r, (name, vs, mt, Ls) in zip(table[6:], LIGHT):
        bk = brake_of(vs, mt, Ls)
        r['brake_min'] = bk['minutes']; r['brake_km'] = bk['km']; r['launch_km'] = r['laps'] * L_RING / 1e3
        log('   %s: the launch covers %.0f km and the empty sled is braked in %.0f km more (%.1f min, %s): %.0f km in all, %.3f of the ring, %.1f min.' % (
            name, r['launch_km'], bk['km'], bk['minutes'], bk['log'], r['launch_km'] + bk['km'], (r['launch_km'] + bk['km']) * 1e3 / L_RING, r['minutes'] + bk['minutes']))
    log('')
    log('3. Across the track, on the equatorial ring (FORMULA V2).  The sled is held to the track sideways by whatever bends the track makes it follow.')
    m_c = M_SC / L_SC + M_SLED
    kap = 3.33e-12                      # 1/m, the casing's steady path under EGM2008 to degree 360 (docs/sideways_hold_track_straightness_2026-12.md)
    v = 30e3
    log('   a. The Earth\'s uneven gravity pulls the sled itself sideways with at most 1.05 N for each 12,000 kg: %.1f N/m under the craft, %.3f N/m under the bare sled.' % (1.05 / 12000 * m_c, 1.05 / 12000 * M_SLED))
    log('   b. The casing\'s steady path under that gravity has a curvature of %.2e /m (the sideways-hold study), a bow of %.3f mm over 10 km.' % (kap, kap * 1e8 / 8 * 1e3))
    log('      Following it at 30 km/s takes %.4f m/s2: %.0f N/m under the craft, %.2f N/m under the bare sled.' % (v * v * kap, v * v * kap * m_c, v * v * kap * M_SLED))
    log('   c. Section 2.3\'s allowance, 3 g across the track (a bow of 41 cm over 10 km): %.0f kN/m under the craft and %.1f kN/m under the bare sled.' % (3 * G0 * m_c / 1e3, 3 * G0 * M_SLED / 1e3))
    log('      That is a limit the track must stay under, not a load the equatorial ring produces: the loads of a and b are %.0e of it.' % (v * v * kap / (3 * G0)))
    log('   d. What the bearing has to hold across the track is set by how straight the rail is built.  A sideways waviness of amplitude A and wavelength W')
    log('      that the sled follows asks A (2 pi v / W)^2:')
    log('      %-14s %s' % ('wavelength', '   '.join('A = %4.1f mm' % A for A in (0.1, 1.0, 10.0))) + '     (m/s2 at 30 km/s)')
    for W in (100.0, 1e3, 1e4, 1e5):
        log('      %-14s %s' % ('%.0f m' % W, '   '.join('%11.3g' % (A * (2 * math.pi * v / W) ** 2) for A in (1e-4, 1e-3, 1e-2))))
    log('      The same table holds for the direction toward and away from the casing (Part D).')
    log('')
    log('4. Along the track.  The motor pushes the sled with %.2f kN on each meter up to 5 km/s (%.2f MN on 10 km) and with %.2f kN/m at 30 km/s (%.2f MN).' % (
        rows['1 km/s']['F'] / L_SLED / 1e3, rows['1 km/s']['F'] / 1e6, rel['F'] / L_SLED / 1e3, rel['F'] / 1e6))
    log('   The sled pulls the spacecraft along with %.1f MN at the most.  The bearing carries none of this; the stator and the frame do.' % (M_SC * float(D['a'].max()) / 1e6))
    json.dump(dict(design=rows, table=table, v_orbital_over_casing=v_orb_cas), open(os.path.join(LOGS, 'partA.json'), 'w'), indent=1)
    log.close()
    return rows, table


# ----------------------------------------------------------------------------------------------------------------------
# PART B: how the sled could share the spacecraft's load along its length
# ----------------------------------------------------------------------------------------------------------------------
def beam(F, a, L, n=4001):
    """A free beam of length L: the load F even over the middle a (away from the track), the rails' reaction even over L.
    Returns x, the shear V and the bending moment M."""
    x = np.linspace(-L / 2, L / 2, n)
    w = F / L - np.where(np.abs(x) <= a / 2, F / a, 0.0)        # net load on each meter, toward the track
    dx = x[1] - x[0]
    V = np.cumsum(w) * dx; V -= V[-1] * (x + L / 2) / L          # closes to zero at the far end (the discretised box)
    M = np.cumsum(V) * dx
    return x, V, M


def frame(F, a, L, h, rho, sigma, E):
    """A truss frame of depth h that spreads F over L (FORMULA V3): two chords sized for the bending moment at the working
    stress, diagonals at 45 degrees sized for the shear.  Returns its mass, its peak mass per meter, and the bow of that frame."""
    x, V, M = beam(F, a, L)
    dx = x[1] - x[0]
    A_ch = np.abs(M) / (h * sigma)                               # each chord, m2
    m_ch = 2 * rho * A_ch                                        # both chords, kg/m
    m_web = 2 * rho * np.abs(V) / sigma                          # diagonals at 45 degrees, kg/m
    kap = np.where(A_ch > 0, np.abs(M) / (E * np.maximum(A_ch, 1e-12) * h * h / 2), 0.0)   # = 2 sigma / (E h) wherever the chord is fully stressed
    th = np.cumsum(kap) * dx; th -= th[len(x) // 2]
    y = np.cumsum(th) * dx; y -= y[len(x) // 2]
    return dict(mass=float(np.sum(m_ch + m_web) * dx), chords=float(np.sum(m_ch) * dx), web=float(np.sum(m_web) * dx), peak=float((m_ch + m_web).max()),
                bow=float(abs(y[0])), M_max=float(np.abs(M).max()), V_max=float(np.abs(V).max()))


def frame_stiff(F, a, L, h, rho, E, bow):
    """The same frame with even chords sized for stiffness: the chord area that keeps the bow of the ends at `bow`."""
    x, V, M = beam(F, a, L)
    dx = x[1] - x[0]
    th = np.cumsum(np.abs(M)) * dx; th -= th[len(x) // 2]
    y = np.cumsum(th) * dx; y -= y[len(x) // 2]
    EI = abs(y[0]) / bow
    A = 2 * EI / (E * h * h)
    return dict(EI=EI, A=A, per_m=2 * rho * A, mass=2 * rho * A * L, stress=float(np.abs(M).max()) / (h * A))


def part_b(rows=None):
    log = Log('partB_spreading_frame.txt')
    if rows is None:
        rows = json.load(open(os.path.join(LOGS, 'partA.json')))['design']
    an = rows['30 km/s (release)']['a_net']
    F = M_SC * an
    log('Part B.  A frame on the sled that spreads the spacecraft\'s pull along the track (FORMULA V3).')
    log('The pull: %.1f MN on %.0f m at the release (Part A).  The frame is a free beam: the pull on its middle, the rails\' hold even over its length L.' % (F / 1e6, L_SC))
    log('Materials: CNT yarn at the cable\'s working stress (%.1f GPa, %.0f GPa, %.0f kg/m3, Chapter 3); carbon fibre IM7 / 8552 as in Chapter 12\'s frames' % (S_CNT / 1e9, E_CNT / 1e9, RHO_CNT))
    log('(strength %.0f MPa with a factor of safety of 2, so %.0f MPa; modulus %.1f GPa; %.0f kg/m3; tools/round14_truss_spreader.py).' % (SC_CF / 1e6, S_CF / 1e6, E_CF / 1e9, RHO_CF))
    log('The spacecraft has to sit at least L/2 from the sled\'s tail for this: with the craft at the very rear the hold cannot be even (its center would not be under the pull).')
    log('')
    log('1. The frame sized for strength only: chords at the working stress, diagonals at 45 degrees.  "Bow" is how far the ends of that frame bend toward the track')
    log('   against its middle when the full pull comes on; the link between the frame and the magnets has to take up that much travel.')
    log('   %-8s %-7s %-13s %10s %10s %11s %12s %10s %10s' % ('L', 'depth', 'material', 'moment', 'frame', 'peak', 'against the', 'bow', 'shear'))
    log('   %-8s %-7s %-13s %10s %10s %11s %12s %10s %10s' % ('m', 'm', '', 'GN m', 't', 'kg/m', "sled's 5,250 t", 'm', 'MN'))
    out = []
    for L in (300.0, 1000.0, 3000.0):
        for h in (10.0, 30.0, 100.0):
            for mat, rho, sig, E in (('CNT', RHO_CNT, S_CNT, E_CNT), ('carbon fibre', RHO_CF, S_CF, E_CF)):
                f = frame(F, L_SC, L, h, rho, sig, E)
                out.append(dict(L=L, h=h, mat=mat, **f))
                log('   %-8.0f %-7.0f %-13s %10.1f %10.0f %11.0f %12.2f %10.2f %10.0f' % (L, h, mat, f['M_max'] / 1e9, f['mass'] / 1e3, f['peak'], f['mass'] / (M_SLED * L_SLED), f['bow'], f['V_max'] / 1e6))
    log('')
    log('2. The frame sized for stiffness: even chords that keep the bow at a given figure.  Mass in tonnes; the stress in the chords in brackets, GPa.')
    log('   %-8s %-7s %-13s %s' % ('L, m', 'depth', 'material', ''.join('%22s' % ('bow %g m' % b) for b in (0.01, 0.1, 1.0, 10.0))))
    for L in (300.0, 1000.0, 3000.0):
        for h in (10.0, 30.0, 100.0):
            for mat, rho, E in (('CNT', RHO_CNT, E_CNT), ('carbon fibre', RHO_CF, E_CF)):
                s = [frame_stiff(F, L_SC, L, h, rho, E, b) for b in (0.01, 0.1, 1.0, 10.0)]
                log('   %-8.0f %-7.0f %-13s %s' % (L, h, mat, ''.join('%14.3g (%5.2f)' % (q['mass'] / 1e3, q['stress'] / 1e9) for q in s)))
    log('   A figure whose stress is above the working stress (12.5 GPa for CNT, 0.63 GPa for carbon fibre) is not a frame that can be built; the strength table then rules.')
    log('')
    log('3. What the sled\'s own frame is.  lsm_config.py gives the 525 kg/m as: coils 30, bearing 110, cryostats 60, nitrogen 5, frame 250, rails and locks 40, mounts 15, the rest 15.')
    for mat, rho, sig, E in (('CNT', RHO_CNT, S_CNT, E_CNT), ('carbon fibre', RHO_CF, S_CF, E_CF)):
        A = 250.0 / rho
        for h in (2.0, 5.0):
            EI = E * (A / 2) * h * h / 2
            # beam on a springy hold k (N/m per m): the pull spreads over about 2 (4 EI / k)^(1/4) ... (pi/beta); with the bearing holding its gap the hold is stiff
            for k in (1e7, 1e9):
                lam = (4 * EI / k) ** 0.25
                log('   250 kg/m of %-12s as two chords %3.0f m apart: EI %.2e N m2; on a hold of %.0e N/m2 it spreads a point pull over about %.0f m (2 x %.0f m).' % (mat, h, EI, k, 2 * lam, lam))
    a_max = max(r['a'] for r in rows.values())
    T = M_SC * a_max
    log('   Along the track the frame pulls the spacecraft with %.1f MN.  That needs %.4f m2 of CNT (%.1f kg/m) or %.3f m2 of carbon fibre (%.0f kg/m).' % (T / 1e6, T / S_CNT, T / S_CNT * RHO_CNT, T / S_CF, T / S_CF * RHO_CF))
    log('   "Rated for an outward load of 13 g": 525 kg/m at 13 g is %.1f kN on each meter, which each meter of the sled hands to the rail under it.  No length of frame is asked to carry it.' % (M_SLED * 13 * G0 / 1e3))
    log('   The tie from the spacecraft\'s locks down to the magnets under it carries %.2f MN on each meter: %.5f m2 of CNT or %.4f m2 of carbon fibre for each meter of track,' % (
        M_SC / L_SC * an / 1e6, M_SC / L_SC * an / S_CNT, M_SC / L_SC * an / S_CF))
    log('   which for a tie 3 m long [ASSUMED] is %.1f kg/m of CNT or %.0f kg/m of carbon fibre under the spacecraft.' % (M_SC / L_SC * an / S_CNT * 3 * RHO_CNT, M_SC / L_SC * an / S_CF * 3 * RHO_CF))
    json.dump(out, open(os.path.join(LOGS, 'partB.json'), 'w'), indent=1)
    log.close()


# ----------------------------------------------------------------------------------------------------------------------
# PART F: the lunar ring
# ----------------------------------------------------------------------------------------------------------------------
R_MOON, G_MOON_SURF = 1_737_400.0, 1.623          # lunar/lunar_config.py
T_MOON = 27.321661 * 86400.0                       # s, the Moon's rotation


def moon(v, alt=50e3):
    r = R_MOON + alt
    g = G_MOON_SURF * (R_MOON / r) ** 2
    vc = 2 * math.pi * r / T_MOON
    return (v + vc) ** 2 / r - g, r, g, vc


def part_f(bearing=None):
    log = Log('partF_lunar_ring.txt')
    a30, r, g, vc = moon(30e3)
    log('Part F.  The lunar ring (FORMULA V8).  A ring 50 km above the Moon: radius %.1f km, gravity there %.3f m/s2, orbital velocity %.0f m/s,' % (r / 1e3, g, math.sqrt(g * r)))
    log('a casing that turns with the Moon moves at %.2f m/s.  (Moon radius and surface gravity from lunar/lunar_config.py.)' % vc)
    a_e = a_out(30e3)
    m_c = M_SC / L_SC + M_SLED
    log('')
    log('   %-28s %10s %8s %16s %14s' % ('speed over the casing', 'outward', 'g', 'under the design', 'bare sled'))
    log('   %-28s %10s %8s %16s %14s' % ('', 'm/s2', '', 'craft, kN/m', 'kN/m'))
    for v in (1.7e3, 7.4e3, 14.6e3, 20e3, 30e3):
        a = moon(v)[0]
        log('   %-28s %10.1f %8.2f %16.0f %14.1f' % ('%.1f km/s on the Moon' % (v / 1e3), a, a / G0, m_c * a / 1e3, M_SLED * a / 1e3))
    log('   %-28s %10.1f %8.2f %16.0f %14.1f' % ('30 km/s on the Earth ring', a_e, a_e / G0, m_c * a_e / 1e3, M_SLED * a_e / 1e3))
    q_e = m_c * a_e
    log('')
    log('   The Earth ring\'s design launch puts %.0f kN on each meter of rail under the spacecraft.  The test mass that gives the same on the lunar ring:' % (q_e / 1e3))
    for v in (14.6e3, 20e3, 30e3):
        a = moon(v)[0]
        log('   at %.1f km/s (%.1f g): %.1f t on each meter of track with the sled, so %.0f t resting on 100 m (%.0f t of test mass and %.1f t of sled).' % (
            v / 1e3, a / G0, q_e / a / 1e3, q_e / a * L_SC / 1e3, (q_e / a - M_SLED) * L_SC / 1e3, M_SLED * L_SC / 1e3))
    log('   The speed on the lunar ring at which the outward acceleration equals the Earth ring\'s %.1f m/s2: %.0f m/s.' % (a_e, math.sqrt((a_e + g) * r) - vc))
    if bearing:
        log('')
        log('   The bearing of Part C on the lunar ring.  Its own magnets weigh %.0f kg on each meter of track under the spacecraft, and they are pulled outward too.' % bearing['m_mag'])
        log('   A track that holds %.0f kN/m at its requirement and %.0f kN/m at its rating carries, with its own magnets and the sled:' % (bearing['q_req'] / 1e3, bearing['q_rate'] / 1e3))
        log('   %-22s %10s %22s %22s' % ('speed', 'g', 'test mass at the', 'test mass at the'))
        log('   %-22s %10s %22s %22s' % ('', '', 'requirement, t on 100 m', 'rating, t on 100 m'))
        for v in (14.6e3, 20e3, 30e3, 40e3):
            a = moon(v)[0]
            log('   %-22s %10.1f %22.0f %22.0f' % ('%.1f km/s' % (v / 1e3), a / G0, (bearing['q_req'] / a - M_SLED - bearing['m_mag']) * L_SC / 1e3, (bearing['q_rate'] / a - M_SLED - bearing['m_mag']) * L_SC / 1e3))
        a = moon(30e3)[0]
        log('   At 30 km/s on the Moon the magnets and the sled alone take %.0f kN/m of the track\'s %.0f kN/m.' % ((M_SLED + bearing['m_mag']) * a / 1e3, bearing['q_req'] / 1e3))
    log.close()


# ----------------------------------------------------------------------------------------------------------------------
# PART H: the ring that a casing mass asks for
# ----------------------------------------------------------------------------------------------------------------------
def ring_for(m_casing):
    d = ring.design(m_load=m_casing)
    m_c = d['m_cable']; v = d['v_rel']; T = d['tension']
    d['margin'] = T * (m_c + m_casing) / (m_c * m_casing * v * v)               # round 28's test; above 1 the pair carries waves
    d['mk_crit_this_cable'] = m_c * T / (m_c * v * v - T)                        # formula T1 of round 35, for this cable
    return d


def deployment(m_casing):
    p = os.path.join(LOGS, 'deploy_%d' % m_casing, 'rising_radius_summary.json')
    if m_casing == 12000:
        p = os.path.join(ROOT, 'runs', 'round9_design', 'ch9_optimal', 'L2_N165_P12MW', 'rising_radius_summary.json')
    if m_casing == 6000:
        p = os.path.join(ROOT, 'runs', 'round9_casing6000', 'same_N165', 'rising_radius_summary.json')
    if not os.path.exists(p):
        return None
    J = json.load(open(p)); J['_file'] = os.path.relpath(p, ROOT).replace('\\', '/')
    return J


def part_h(casings=(6000.0, 9000.0, 12000.0, 15000.0, 20000.0), extra=None):
    log = Log('partH_rings.txt')
    log('Part H.  The ring that each casing asks for, by the book\'s own sizing (ring_altitude.design, the rising quadratic; FORMULA).')
    log('The cable works at %.1f GPa, carries %.0f kg/m of plates, and is built at %.1f km for every casing (the build orbit depends on the strain only).' % (S_CNT / 1e9, ring.M_HARDWARE_M, ring.ALTITUDE_BUILD / 1e3))
    cs = sorted(set(list(casings) + list(extra or [])))
    log('')
    log('   %-9s %11s %11s %9s %9s %9s %9s %10s %10s %9s %12s %10s' % ('casing', 'structural', 'cable and', 'cable', 'past the', 'tension', 'cable', 'ring', 'deployment', 'cable kg', 'deployment', 'wave test'))
    log('   %-9s %11s %11s %9s %9s %9s %9s %10s %10s %9s %12s %10s' % ('kg/m', 'cable kg/m', 'plates kg/m', 'm/s', 'casing', 'GN', 'side m', 'Mt', 'energy EJ', 'per kg', 'days (SIM)', 'margin'))
    out = []
    for m in cs:
        d = ring_for(m); J = deployment(int(round(m)))
        days = ('%.1f' % J['t_end_days']) if J else 'not run'
        out.append(dict(casing=m, m_struct=d['m_struct'], m_cable=d['m_cable'], v_cable=d['v_cable'], v_rel=d['v_rel'], T=d['tension'], side=d['side'], M_ring=d['M_ring'], E=d['E_deploy'],
                        margin=d['margin'], mk_crit=d['mk_crit_this_cable'], days=(J['t_end_days'] if J else None), E_sim=(J.get('E_lim_loop_EJ') if J else None), file=(J['_file'] if J else None)))
        log('   %-9.0f %11.0f %11.0f %9.1f %9.1f %9.1f %9.2f %10.1f %10.2f %9.2f %12s %10.4f' % (m, d['m_struct'], d['m_cable'], d['v_cable'], d['v_rel'], d['tension'] / 1e9, d['side'], d['M_ring'] / 1e9, d['E_deploy'] / 1e18, d['m_cable'] / m, days, d['margin']))
    log('')
    log('   Deployment runs (lim_simulation.py --rising-radius --m_load=..., 165 turns, 12 MW a site, two LIMs a site, the design run\'s settings):')
    for o in out:
        if o['days'] is not None:
            log('   casing %6.0f kg/m: %.1f days, LIM work %.3f EJ   (%s)' % (o['casing'], o['days'], o['E_sim'], o['file']))
    log('')
    log('   Round 35\'s finding (formula T1): the cable and the casing together carry a wave only if T (m_c + m_k) > m_c m_k v^2.  "Margin" above is the left side over the right.')
    log('   On the present cable (103,569 kg/m, 683.0 GN) the casing would have to be lighter than %.0f kg/m.  When the cable is sized again for each casing the margin hardly moves:' % ring_for(12000.0)['mk_crit_this_cable'])
    for o in out:
        log('   casing %6.0f kg/m on its own cable: margin %.4f; that cable would carry waves with a casing lighter than %.0f kg/m (%.3f of the casing it is sized for).' % (o['casing'], o['margin'], o['mk_crit'], o['mk_crit'] / o['casing']))
    log('   So a heavier casing on a cable sized for it is in the same state as the design: no wave, a bend that is carried along and grows, and the same cures (rounds 32 to 36).')
    log('   A heavier casing on the PRESENT cable is not a ring: the cable is sized for 12,000 kg/m, and Chapter 16 puts the limit of added mass at about one more casing with the tension gone.')
    json.dump(out, open(os.path.join(LOGS, 'partH.json'), 'w'), indent=1)
    log.close()
    return out


PARTS = {}


def main():
    want = [a for a in sys.argv[1:] if not a.startswith('-')] or list(PARTS)
    fams = [a[len('--families='):].split(',') for a in sys.argv[1:] if a.startswith('--families=')]
    for p in want:
        if p == 'C1' and fams:
            part_c1(fams[0])
        else:
            PARTS[p]()


PARTS.update(A=part_a, B=part_b, F=part_f, H=part_h)

# ----------------------------------------------------------------------------------------------------------------------
# PART C: the bearing.  C1 = the field runs (two-dimensional, saturating iron), C2 = the sizing from them
# ----------------------------------------------------------------------------------------------------------------------
G_REF = 0.020            # m, the gap the field runs are made at.  Every length of a family is a multiple of the gap and the
                         # ampere-turns go with the gap, so the fields and the pull on a square meter are the same at any gap.
LAM = dict(mu=1000.0, bs=1.8)                                  # laminated electrical steel, compensation_fields.YOKE_MU and YOKE_B_SAT [UNVERIFIED there]
SINT = dict(mu=float(lc.FERRO_MU_R), bs=float(lc.FERRO_B_SAT))  # the book's plate: sintered iron in resin, 200 and 1.2 T
LEVELS = (0.8e6, 1.0e6, 1.2e6, 1.4e6, 1.6e6, 1.8e6, 2.0e6, 2.4e6, 2.8e6, 3.4e6, 4.0e6)   # ampere-turns on each pole for each meter of gap
# name: pole width, slot width, slot depth, yoke thickness, rail thickness (all in gaps), rail material
FAMILIES = {
    'T35': dict(pw=5.0, sw=2.5, sd=2.5, yt=3.5, pt=3.5, rail='lam'),
    'T25': dict(pw=5.0, sw=2.5, sd=2.5, yt=3.0, pt=2.5, rail='lam'),
    'S15': dict(pw=5.0, sw=2.5, sd=2.5, yt=2.5, pt=1.5, rail='lam'),
    'S10': dict(pw=5.0, sw=2.5, sd=2.5, yt=2.0, pt=1.0, rail='lam'),
    'N10': dict(pw=3.0, sw=2.0, sd=2.5, yt=1.5, pt=1.0, rail='lam'),
    'P35': dict(pw=5.0, sw=2.5, sd=2.5, yt=3.5, pt=3.5, rail='sint'),
    'W35': dict(pw=5.0, sw=4.0, sd=2.5, yt=3.5, pt=3.5, rail='lam'),      # a wider slot: less flux leaks from pole to pole, more room for tape
    'W25': dict(pw=5.0, sw=4.0, sd=2.5, yt=3.0, pt=2.5, rail='lam'),      # the wider slot with a thinner rail and yoke
    'W20': dict(pw=5.0, sw=4.0, sd=2.5, yt=2.5, pt=2.0, rail='lam'),
    'D20': dict(pw=5.0, sw=3.5, sd=3.5, yt=2.5, pt=2.0, rail='lam'),      # a wider and deeper slot, a lighter yoke
    'C25': dict(pw=5.0, sw=2.5, sd=2.5, yt=2.5, pt=2.5, rail='lam', ybs=2.3, rho_mag=8120.0),   # T25 with poles and yoke of cobalt iron [ASSUMED: 2.3 T, 8,120 kg/m3]
    'C15': dict(pw=5.0, sw=2.5, sd=2.5, yt=2.0, pt=1.5, rail='lam', ybs=2.3, rho_mag=8120.0),   # S15 with poles and yoke of cobalt iron
}


def solve_sat(gr, box, max_outer=80, tol=0.002):
    """The saturating solve of magnetostatic_2d.Grid.solve_nonlinear (the same B(H) curve, the same update of each cell's
    permeability from its own field), with the step toward the new permeability made smaller each time the pull swings
    back.  The repository's loop keeps a fixed step and does not settle when the iron is deep in saturation.
    Returns the number of passes and the last relative change of the pull."""
    H_tab = np.concatenate([[0.0], np.logspace(0, 7.5, 400)])
    tabs = [(MU0 * H_tab + Bs * np.tanh(MU0 * (mu0r - 1) * H_tab / Bs), H_tab) for (m, mu0r, Bs) in gr.materials]
    relax = 0.5; Fh = []; still = 0; dF = 1.0
    for it in range(max_outer):
        gr.solve()
        for (m, mu0r, Bs), (B_tab, Ht) in zip(gr.materials, tabs):
            Bm = np.sqrt(gr.Bx[m] ** 2 + gr.By[m] ** 2)
            Hm = np.interp(Bm, B_tab, Ht)
            mu_new = np.clip(np.where(Hm > 1e-9, Bm / (MU0 * np.maximum(Hm, 1e-9)), mu0r), 1.0, mu0r)
            gr.mu_r[m] = np.exp((1 - relax) * np.log(gr.mu_r[m]) + relax * np.log(mu_new))
        F = gr.force_on_box(*box)
        if len(Fh) >= 2 and (F - Fh[-1]) * (Fh[-1] - Fh[-2]) < 0:
            relax = max(0.05, relax * 0.7)
        dF = abs(F - Fh[-1]) / max(abs(F), 1.0) if Fh else 1.0
        Fh.append(F)
        still = still + 1 if dF < tol else 0
        if still >= 3 and it > 4:
            break
    gr.solve()
    return it + 1, dF


def fd_family(name, h_over_g=0.125, n_full=5, gap_factor=1.0, levels=LEVELS, verbose=True, suffix=''):
    """The pull curve of one family from compensation_fields.track_curve (cached).  gap_factor moves the rail without
    changing the magnet, for the stiffness."""
    import compensation_fields as cf
    tag = name + ('' if gap_factor == 1.0 else '_gap%04d' % round(gap_factor * 1000)) + ('' if h_over_g == 0.125 else '_h%03d' % round(h_over_g * 1000)) + suffix
    cache = os.path.join(LOGS, 'fd_%s.json' % tag)
    if os.path.exists(cache):
        return json.load(open(cache))
    f = FAMILIES[name]; g = G_REF; mat = LAM if f['rail'] == 'lam' else SINT
    geom = dict(n_full=n_full, pole_w=f['pw'] * g, slot_w=f['sw'] * g, slot_depth=f['sd'] * g, yoke_t=f['yt'] * g, plate_t=f['pt'] * g, plate_over=2 * g,
                gap=g * gap_factor, h=h_over_g * g, domain_x=(n_full + 1) * (f['pw'] + f['sw']) * g + 0.6, domain_y=0.6,
                plate_mu=mat['mu'], plate_bsat=mat['bs'], yoke_mu=LAM['mu'], yoke_bsat=f.get('ybs', LAM['bs']))
    t0 = time.time()
    import warnings
    # the loop of compensation_fields.track_curve, with the saturating solve of solve_sat above
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        gr, faces, slots, meta = cf.build_track(NI=cf.NI_REF, **geom)
        J_ref = gr.J.copy()
        # the gap as the grid has it: the cells of air between a pole's face and the rail.  (Grid.box compares rounded
        # numbers; with a solved region 0.8 m high the rail lands one cell off and the gap is a cell too large.)
        i_mid = int(round((0.5 * (faces[len(faces) // 2][0] + faces[len(faces) // 2][1]) - gr.x0) / gr.h))
        col = gr.mu_r[i_mid, :]
        j_face = max(j for j in range(gr.ny) if col[j] > 1.5 and gr.y[j] < 0.5 * geom['gap'])
        j_rail = min(j for j in range(gr.ny) if col[j] > 1.5 and gr.y[j] > 0.5 * geom['gap'])
        gap_grid = (j_rail - j_face - 1) * gr.h
        if abs(gap_grid - geom['gap']) > 1e-9:
            raise SystemExit('the grid has a gap of %.4f m where %.4f m was asked for' % (gap_grid, geom['gap']))
        gr.solve()
        lin = cf.evaluate_track(gr, faces, slots, meta, 'linear')
        out = [lin]
        box = (-meta['plate_w'] / 2 - 0.1, meta['plate_w'] / 2 + 0.1, meta['gap'] - 2 * gr.h, meta['gap'] + meta['plate_t'] + 2 * gr.h)
        for l in levels:
            NI = l * g
            gr.J = J_ref * (NI / cf.NI_REF)
            n_pass, dF = solve_sat(gr, box)
            r = cf.evaluate_track(gr, faces, slots, meta, '')
            r['NI'] = NI; r['outer'] = n_pass; r['outer_dF'] = dF; r['F_lin'] = lin['F'] * (NI / cf.NI_REF) ** 2
            out.append(r)
            if verbose:
                print('      %s %.2f: %.3f MPa, %d passes, %.0f s' % (name, l / 1e6, r['F'] / r['W'] / 1e6, r['outer'], time.time() - t0), flush=True)
    rows = []
    for r in out[1:]:
        rows.append(dict(level=r['NI'] / g, p=r['F'] / r['W'], p_lin=r['F_lin'] / r['W'], B_pole=r['B_pole'], B_track=r['B_track'], Bx_w=r['Bx_w'], By_w=r['By_w'], Bx_wm=r['Bx_wm'], By_wm=r['By_wm'],
                         B_rail_max=r['B_plate_max'], W_mag=r['W_mag'] / r['W'], outer=r['outer'], dF=r['outer_dF']))
        if verbose:
            q = rows[-1]
            print('   %s  %.2f MA per m of gap: pull %.3f MPa (square law %.3f), pole %.2f T, winding %.2f / %.2f T, %d passes' % (tag, q['level'] / 1e6, q['p'] / 1e6, q['p_lin'] / 1e6, q['B_pole'], q['Bx_w'], q['By_w'], q['outer']), flush=True)
    rec = dict(name=name, tag=tag, fam=f, gap_factor=gap_factor, h_over_g=h_over_g, n_full=n_full, W_over_g=out[1]['W'] / g, rows=rows, seconds=time.time() - t0)
    json.dump(rec, open(cache, 'w'), indent=1)
    return rec


def part_c1(names=None):
    if names:                       # only make the caches (for running the families side by side)
        for n in names:
            fd_family(n)
        return
    log = Log('partC1_field_runs.txt')
    log('Part C1.  The pull of an iron-core magnet on a rail across a gap (SIM: compensation_fields.track_curve on magnetostatic_2d, saturating iron, cell = gap / 8).')
    log('The magnet: poles that run along the track, north and south side by side across it, a winding in each slot, a yoke behind.  The rail: a flat plate.')
    log('Every length is a multiple of the gap and the ampere-turns go with the gap, so the table holds at any gap.  Pull is on each square meter of track, slots included.')
    log('Poles and yoke: laminated steel, relative permeability %.0f, %.1f T.  Rail: the same ("lam") or the book\'s sintered plate ("sint", %.0f and %.1f T).' % (LAM['mu'], LAM['bs'], SINT['mu'], SINT['bs']))
    for name in FAMILIES:
        rec = fd_family(name)
        f = rec['fam']
        log('')
        log('%s: pole %.1f gaps wide, slot %.1f, slot depth %.1f, yoke %.1f, rail %.1f gaps thick (%s)%s; track %.0f gaps wide in the run.  %.0f s.' % (
            name, f['pw'], f['sw'], f['sd'], f['yt'], f['pt'], f['rail'], ('; poles and yoke of cobalt iron, %.1f T [ASSUMED]' % f['ybs']) if 'ybs' in f else '', rec['W_over_g'], rec['seconds']))
        log('   %-16s %10s %10s %8s %12s %10s %10s' % ('ampere-turns on', 'pull', 'square', 'pole', 'winding', 'pull per gap', 'energy'))
        log('   %-16s %10s %10s %8s %12s %10s %10s' % ('a pole, MA/m gap', 'MPa', 'law MPa', 'T', 'T (x / y)', 'of rail, MPa', 'kJ/m2 /m gap'))
        for q in rec['rows']:
            log('   %-16.2f %10.3f %10.3f %8.2f %6.2f /%5.2f %10.3f %10.1f' % (q['level'] / 1e6, q['p'] / 1e6, q['p_lin'] / 1e6, q['B_pole'], q['Bx_w'], q['By_w'], q['p'] / 1e6 / f['pt'], q['W_mag'] / G_REF / 1e3))
    log.close()


PARTS.update(C1=part_c1)


# ----------------------------------------------------------------------------------------------------------------------
# PART C2: the sizing
# ----------------------------------------------------------------------------------------------------------------------
# The three bearings that are carried through the layouts and Parts D to H (chosen from Part C2's table): family, gap in mm, tape temperature
CASES = ('W35_20_77', 'W35_20_70', 'W35_10_70')
CASE_NAMES = {'W35_20_77': 'gap 20 mm, tape on boiling nitrogen (77.5 K)', 'W35_20_70': 'gap 20 mm, tape at 70 K', 'W35_10_70': 'gap 10 mm, tape at 70 K'}
STRUCT = 0.15            # the magnets' own carriers and fixings, as a share of their iron and tape [ASSUMED]
RAIL_FIX = 0.10          # the rail's fixings to the deck, as a share of the rail [ASSUMED]
CRYO = 1.0               # formers, cryostats and supports at one tape mass (the rule of the casing's bearing, bearing_round8 [UNVERIFIED there])
RATE = 1.4               # the rating is the pull with the current 1.4 times the requirement's (the tape at 70 % of its limit against 50 %, Section 7.6)
L_TAPER = 20.0           # m, the length over which the magnets' field comes up ahead of the spacecraft and goes down behind it [ASSUMED, swept in Part D]


def _theva(T):
    import bearing_design as bd, bearing_optimize as bo
    return bd.read_theva() if T == 70 else bo.read_theva_file(bo.THEVA_77)


def ic12(theva, B):
    import bearing_design as bd
    return bd.ic_tape(theva, B, 0.012)


def interp_rows(rec, level, key):
    return float(np.interp(level, [r['level'] for r in rec['rows']], [r[key] for r in rec['rows']]))


def design_point(rec, level, gap, theva, field='worst'):
    """One family at one current and one gap: everything for a square meter of track (FORMULA V4, V5 on the SIM curve).
    field: 'worst' rates the tape at the largest field anywhere in a slot, 'mean' at the slot's mean field."""
    f = rec['fam']
    kx, ky = ('Bx_w', 'By_w') if field == 'worst' else ('Bx_wm', 'By_wm')
    p_req = interp_rows(rec, level, 'p'); p_rate = interp_rows(rec, min(RATE * level, rec['rows'][-1]['level']), 'p')
    Bw = math.hypot(interp_rows(rec, level, kx), interp_rows(rec, level, ky))               # 'worst': the largest field anywhere in a slot (an upper figure)
    Bw_rate = math.hypot(interp_rows(rec, min(RATE * level, 4e6), kx), interp_rows(rec, min(RATE * level, 4e6), ky))
    Ic = ic12(theva, Bw)
    NI_slot = 2 * level * gap
    n_tape = NI_slot / (0.5 * Ic)
    pitch = (f['pw'] + f['sw']) * gap
    tape = n_tape * 0.012 * TAPE_T * TAPE_RHO / pitch                                         # kg on each m2 of track
    fill = n_tape * 0.012 * TAPE_T / (f['sw'] * f['sd'] * gap * gap)
    iron = (f['pw'] * f['sd'] / (f['pw'] + f['sw']) + f['yt']) * gap * f.get('rho_mag', RHO_LAM)   # poles and yoke, kg/m2
    mag = (iron + tape * (1 + CRYO)) * (1 + STRUCT)
    rho_rail = RHO_LAM if f['rail'] == 'lam' else RHO_SINT
    rail = f['pt'] * gap * rho_rail
    return dict(level=level, gap=gap, p_req=p_req, p_rate=p_rate, ratio=p_rate / p_req, B_pole=interp_rows(rec, level, 'B_pole'), Bw=Bw, Ic=Ic, n_tape=n_tape, tape=tape, fill=fill,
                iron=iron, mag=mag, rail=rail, W_mag=interp_rows(rec, level, 'W_mag') * gap / G_REF, NI_slot=NI_slot, pitch=pitch,
                ic_margin_rate=RATE * 0.5 * Ic / max(ic12(theva, Bw_rate), 1e-9))


def widths(dp, m_craft, a_rel, a_rest, m_sled=None):
    """The track widths one design point needs (FORMULA V5).  m_craft: kg on each meter of track under the craft, without the
    sled.  Outward at the release, inward at rest, and the bare sled's own track.  The magnets' own mass is carried too."""
    m_sled = M_SLED if m_sled is None else m_sled
    p, mu = dp['p_req'], dp['mag']

    def pair(m):
        # p W_out = (m + mu (W_out + W_in)) a_rel  and  p W_in = (m + mu (W_out + W_in)) a_rest: each set carries both sets
        det = (p - mu * a_rel) * (p - mu * a_rest) - mu * a_rel * mu * a_rest
        return (m * a_rel * (p - mu * a_rest) + mu * a_rel * m * a_rest) / det, (m * a_rest * (p - mu * a_rel) + mu * a_rest * m * a_rel) / det
    W_out, W_in = pair(m_craft + m_sled)
    W_bare, W_bare_in = pair(m_sled)
    return W_out, W_in, W_bare, W_bare_in


def pick(rec, gap, theva, ratio_min=1.25, field='worst'):
    """The current that gives the least rail for the load, with the rating at least ratio_min above the requirement."""
    best = None
    for level in np.arange(0.8e6, 2.86e6, 0.05e6):
        dp = design_point(rec, level, gap, theva, field=field)
        if dp['ratio'] < ratio_min or dp['fill'] > 0.5 or dp['ic_margin_rate'] > 1.0:
            continue
        kg = dp['rail'] / (dp['p_req'] - dp['mag'] * 123.6)        # rail on each newton held at 12.6 g
        if best is None or kg < best[0]:
            best = (kg, dp)
    return best[1] if best else None


def part_c0():
    log = Log('partC0_same_kind_as_the_casings.txt')
    log('Part C0.  The sled\'s bearing built as the casing\'s own bearing is (FORMULA, from Tables 7.3 and 7.5 and runs/round8_logs/round8_rows.txt).')
    log('The casing\'s bearing: air-core coils of tape on one side, a plate of sintered iron on the other, 100 mm between them.  A fast track holds 287 kN/m at its rating')
    log('and 196.5 kN/m at its requirement on a plate 1.0 m wide and 200 mm thick (1,574 kg/m); its tape is 65.4 kg/m at 70 K.  For the sled the plate would be on the casing.')
    rows = json.load(open(os.path.join(LOGS, 'partA.json')))['design']
    q = rows['30 km/s (release)']['q100']
    for name, per in (('at the requirement of a track (196.5 kN/m)', 196.5e3), ('at the rating of a track (287 kN/m)', 287.4e3)):
        n = q / per
        log('   %s: %.1f tracks side by side, %.1f m of plate, %.0f kg of plate on each meter of casing, %.0f kg of tape under each meter of spacecraft.' % (name, n, n * 1.0, n * 1574.0, n * 65.4))
    log('   With no margin at all that is %.0f kg/m on a casing of 12,000 kg/m, and the cable carries %.2f kg for each of them.  This is not a design.' % (q / 287.4e3 * 1574, CASING_PER_CABLE))
    log('   The reason is the 100 mm gap and the 1.2 T plate: the even field on the plate is 0.85 T at the rating, which is %.3f MPa.' % (0.85 ** 2 / (2 * MU0) / 1e6))
    log('   The sled can do what the casing cannot: carry iron.  Iron poles on the sled bring the field to the rail across a small gap, and the rail only has to close the flux.')
    log.close()


def part_c2():
    log = Log('partC2_sizing.txt')
    A = json.load(open(os.path.join(LOGS, 'partA.json')))
    rel = A['design']['30 km/s (release)']; rest = A['design']['at rest']
    a_rel, a_rest = rel['a_net'], -rest['a_net']
    m_craft = M_SC / L_SC
    log('Part C2.  The sled\'s bearing sized for the design launch (FORMULA V4 to V6 on the SIM curves of Part C1).')
    log('Loads (Part A): %.1f t on each meter under the spacecraft, %.2f m/s2 outward at the release, %.3f m/s2 toward the casing at rest.' % (m_craft / 1e3, a_rel, a_rest))
    log('Rules: the requirement is the load itself with the tape at half of its limit; the rating is the pull with 1.4 times that current (the tape at 70 %), as for the casing\'s tracks;')
    log('the rating has to be at least 1.25 times the requirement; the tape fills at most half of its slot.  Magnets carry their own weight: iron, tape, cryostat at one tape mass,')
    log('and %.0f %% for carriers [ASSUMED].  Rail fixings %.0f %% [ASSUMED].  Tape 12 mm, %.2f mm, %.0f kg/m3 [UNVERIFIED, as the casing\'s bearing].' % (STRUCT * 100, RAIL_FIX * 100, TAPE_T * 1e3, TAPE_RHO))
    out = {}
    for T in (77, 70):
        theva = _theva(T)
        log('')
        log('=== Tape at %s K (%s) ===' % ('77.5' if T == 77 else '70', 'the sled\'s own boiling nitrogen, Table 10.2' if T == 77 else 'subcooled as on the ring'))
        log('   %-5s %-5s %9s %7s %7s %8s %7s %7s %9s %9s %9s %8s %8s %9s %9s %10s' % ('fam.', 'gap', 'current', 'req.', 'rating', 'rating/', 'pole', 'slot', 'tape Ic', 'magnets', 'rail', 'width', 'width', 'rail on', 'magnets', 'at rest'))
        log('   %-5s %-5s %9s %7s %7s %8s %7s %7s %9s %9s %9s %8s %8s %9s %9s %10s' % ('', 'mm', 'kA/slot', 'MPa', 'MPa', 'req.', 'T', 'T', 'A', 'kg/m2', 'kg/m2', 'out, m', 'in, m', 'casing', 'under', 'magnets'))
        log('   %-5s %-5s %9s %7s %7s %8s %7s %7s %9s %9s %9s %8s %8s %9s %9s %10s' % ('', '', '', '', '', '', '', '', '', '', '', '', '', 'kg/m', 'craft kg/m', 'kg/m'))
        for name in FAMILIES:
            rec = fd_family(name)
            for gap in (0.010, 0.015, 0.020, 0.040):
                dp = pick(rec, gap, theva)
                if dp is None:
                    log('   %-5s %-5.0f   no current meets the rules (the tape does not fit in half of the slot)' % (name, gap * 1e3)); continue
                Wo, Wi, Wb, Wbi = widths(dp, m_craft, a_rel, a_rest)
                rail_kgm = Wo * dp['rail'] * (1 + RAIL_FIX)
                out['%s_%d_%d' % (name, round(gap * 1e3), T)] = dict(dp, name=name, T=T, W_out=Wo, W_in=Wi, W_bare=Wb, W_bare_in=Wbi, rail_kgm=rail_kgm, mag_out=dp['mag'] * Wo, mag_in=dp['mag'] * Wi)
                log('   %-5s %-5.0f %9.1f %7.3f %7.3f %8.2f %7.2f %7.2f %9.1f %9.0f %9.0f %8.2f %8.2f %9.0f %9.0f %10.0f' % (
                    name, gap * 1e3, dp['NI_slot'] / 1e3, dp['p_req'] / 1e6, dp['p_rate'] / 1e6, dp['ratio'], dp['B_pole'], dp['Bw'], dp['Ic'], dp['mag'], dp['rail'], Wo, Wi, rail_kgm, dp['mag'] * Wo, dp['mag'] * Wi))
    log('')
    log('=== What the rules are worth, for family %s ===' % CASES[0].split('_')[0])
    log('   %-58s %8s %8s %10s %10s' % ('', 'width', 'rail on', 'magnets', 'current'))
    log('   %-58s %8s %8s %10s %10s' % ('', 'm', 'casing', 'under', 'kA/slot'))
    log('   %-58s %8s %8s %10s %10s' % ('', '', 'kg/m', 'craft kg/m', ''))
    rec = fd_family(CASES[0].split('_')[0])
    for T, gap in ((77, 0.020), (70, 0.020), (70, 0.010)):
        theva = _theva(T)
        for label, kw, mc in (('as sized above', {}, m_craft), ('rating only 1.10 times the requirement', dict(ratio_min=1.10), m_craft),
                              ('tape rated at the mean field of its slot, not the worst', dict(field='mean'), m_craft),
                              ('the spacecraft resting on 124 m, not 100 m', {}, M_SC / L_SC_B)):
            dp = pick(rec, gap, theva, **kw)
            if dp is None:
                log('   %2.0f mm, %s K, %-44s none' % (gap * 1e3, '77.5' if T == 77 else '70', label)); continue
            Wo = widths(dp, mc, a_rel, a_rest)[0]
            log('   %2.0f mm, %4s K, %-44s %8.2f %8.0f %10.0f %10.1f' % (gap * 1e3, '77.5' if T == 77 else '70', label, Wo, Wo * dp['rail'] * (1 + RAIL_FIX), dp['mag'] * Wo, dp['NI_slot'] / 1e3))
    json.dump(out, open(os.path.join(LOGS, 'partC2.json'), 'w'), indent=1)
    log.close()
    return out


PARTS.update(C0=part_c0, C2=part_c2)


# ----------------------------------------------------------------------------------------------------------------------
# PART D: speed
# ----------------------------------------------------------------------------------------------------------------------
SIG_SOLID = 5.0e6        # S/m, plain low-carbon steel [ASSUMED, a handbook order of size]
SIG_LAM = 2.0e6          # S/m, 3 % silicon electrical steel [ASSUMED, a handbook order of size]
HYST_LAM = 150.0         # J/m3 for one rise and fall to 1.5 T in electrical steel sheet [ASSUMED: about 1 W/kg of hysteresis at 50 Hz and 1.5 T]
RHO_SINT_EL = lc.FERRO_RESISTIVITY      # 1e-4 ohm m, the book's plate [a design figure there, UNVERIFIED]
HYST_SINT = lc.FERRO_HYSTERESIS_COEFF   # 50 J/m3 a cycle at 1.2 T [UNVERIFIED there]


def diffuse(B, t_edge, t_hold, d, mu_r, rho, nz=60):
    """One-dimensional diffusion of the face field into a plate of thickness d (FORMULA V7; the same model as
    bearing_design.eddy_cycle, solved implicitly so that a short edge is resolved): the field at the face rises in t_edge,
    holds for t_hold and falls in t_edge; no current through the back face.  Returns the eddy heat (J on each m2 of plate)
    and the share of the flux that is in the plate at the end of the rise and at the middle of the hold."""
    dz = d / nz
    D = rho / (MU0 * mu_r)
    Bz = np.zeros(nz + 1); E = 0.0
    fill_rise = fill_mid = None

    def step(Bs, dt):
        nonlocal Bz, E
        r = D * dt / dz ** 2
        n = nz                                  # unknowns 1..nz (node 0 is the face)
        a = np.full(n, -r); b = np.full(n, 1 + 2 * r); c = np.full(n, -r)
        b[-1] = 1 + r                           # no current through the back face
        rhs = Bz[1:].copy(); rhs[0] += r * Bs
        cp = np.zeros(n); dp = np.zeros(n)      # Thomas
        cp[0] = c[0] / b[0]; dp[0] = rhs[0] / b[0]
        for i in range(1, n):
            m = b[i] - a[i] * cp[i - 1]
            cp[i] = c[i] / m; dp[i] = (rhs[i] - a[i] * dp[i - 1]) / m
        x = np.zeros(n); x[-1] = dp[-1]
        for i in range(n - 2, -1, -1):
            x[i] = dp[i] - cp[i] * x[i + 1]
        Bz[0] = Bs; Bz[1:] = x
        J = (Bz[1:] - Bz[:-1]) / dz / (MU0 * mu_r)
        E += rho * float(np.sum(J * J)) * dz * dt

    n_e = 400
    for k in range(1, n_e + 1):
        step(B * k / n_e, t_edge / n_e)
    fill_rise = float(np.mean(Bz)) / B
    n_h = 400
    for k in range(1, n_h + 1):
        step(B, t_hold / n_h)
        if k == n_h // 2:
            fill_mid = float(np.mean(Bz)) / B
    for k in range(1, n_e + 1):
        step(B * (1 - k / n_e), t_edge / n_e)
    tail = MU0 * mu_r * d * d / rho             # let what is left die away
    for k in range(400):
        step(0.0, 3 * tail / 400)
    return E, fill_rise, fill_mid


def part_d():
    log = Log('partD_speed.txt')
    A = json.load(open(os.path.join(LOGS, 'partA.json')))
    C2 = json.load(open(os.path.join(LOGS, 'partC2.json')))
    rel = A['design']['30 km/s (release)']
    a_rel = rel['a_net']; u = 30e3
    D = launch(30e3 + V_CAS)
    log('Part D.  What 30 km/s asks of the bearing (FORMULA V6 and V7, with the figures of Parts A and C).')
    log('')
    log('1. How fast the magnets have to be steered.  With the current held, a magnet that comes closer to the rail pulls harder, so the gap runs away.  For iron poles the pull')
    log('   goes as 1 / gap^2 and the load is mass times the outward acceleration, so the gap error grows by e in sqrt(gap / (2 a)), whatever the mass (FORMULA V6):')
    log('   %-8s %14s %14s %16s %18s' % ('gap', 'e-fold at 3 g', 'e-fold at', 'loop has to act', 'a loop twice as fast'))
    log('   %-8s %14s %14s %16s %18s' % ('mm', 'ms', '12.6 g, ms', 'within, ms', 'as the runaway follows'))
    log('   %-8s %14s %14s %16s %18s' % ('', '', '', '(a quarter)', 'rail waves down to, m'))
    for g in (0.010, 0.020, 0.040, 0.100):
        t3 = math.sqrt(g / (2 * 3 * G0)); t12 = math.sqrt(g / (2 * a_rel))
        log('   %-8.0f %14.1f %14.1f %16.1f %18.0f' % (g * 1e3, t3 * 1e3, t12 * 1e3, t12 / 4 * 1e3, u * 2 * math.pi * t12 / 2))
    log('   The casing\'s own regulator (sled_passage_pulsed.regulator) works with 1 ms of delay, a 1 ms sample and a 2 ms window, and its fast coils come up in 10 ms.')
    log('   A coil of tape that is closed on itself keeps its flux, not its current, and then the pull hardly changes with the gap.  Part C3 gives both stiffnesses from the field runs.')
    for key in CASES:
        if key not in C2:
            continue
        c = C2[key]
        E = c['W_mag'] * c['W_out'] * (L_SC + 2 * L_TAPER)
        log('   Bearing %s: the field under the spacecraft holds %.1f kJ on each m2 of track, %.1f MJ in all.  Changing the pull by a tenth takes a twentieth more current and' % (key, c['W_mag'] / 1e3, E / 1e6))
        log('      a tenth of that energy, %.2f MJ; done 100 times a second it is a reactive power of about %.1f GW at the peak (2 pi f x the energy swung).' % (0.1 * E / 1e6, 2 * math.pi * 100 * 0.1 * E / 1e9))
        cu = 0.05 * c['NI_slot'] / 5e6                                  # m2 of copper in a slot for a twentieth of the ampere-turns at 5 A/mm2
        n_sl = c['W_out'] / c['pitch'] * (L_SC + 2 * L_TAPER)             # slot-meters under the spacecraft
        log('      If a copper winding at 5 A/mm2 [ASSUMED] does that steering in place of the tape: %.0f mm2 in each slot, %.1f kg on each m2 of track, %.2f MW of heat at full swing.' % (
            cu * 1e6, cu * 8960 / c['pitch'], 1.7e-8 * 25e12 * cu * n_sl / 1e6))
    log('')
    log('2. How flat the rail has to be (FORMULA V6).  A wave in the rail of amplitude A and wavelength W passes a magnet W / u seconds apart.')
    log('   Waves the magnets do not follow use up gap: A has to stay inside the share of the gap that is given to them.')
    log('   Waves the magnets do follow shake the load: the pull on the rail changes by A (2 pi u / W)^2 / a of itself.  At 30 km/s and 12.6 g, for a change of a tenth:')
    log('   %-14s %16s %18s' % ('wavelength', 'passes in', 'amplitude for a'))
    log('   %-14s %16s %18s' % ('', 'ms', 'tenth of the load, mm'))
    for W in (10.0, 100.0, 1e3, 1e4, 1e5):
        log('   %-14s %16.2f %18.4g' % ('%.0f m' % W, W / u * 1e3, 0.1 * a_rel / (2 * math.pi * u / W) ** 2 * 1e3))
    log('   So below about 10 km of wavelength the magnets must not be made to follow the rail at 30 km/s, and the rail has to be flat to a share of the gap.')
    log('   With a quarter of the gap for the rail\'s own waves: 2.5 mm at a 10 mm gap, 5 mm at 20 mm, 10 mm at 40 mm, over every length up to about 10 km.')
    log('   A step between two lengths of rail is felt in full at any speed; it has to be a small part of the gap.')
    log('   The casing under the sled moves by plan, 13 to 15 mm at 30 km/s (Table 7.6, round 35).  That movement travels with the sled, so the sled sees it as a standing dip')
    log('   %.0f m long and does not have to follow it in time; its frame has to bend to it.' % (0.075 * u))
    log('')
    log('3. Eddy currents in the rail (FORMULA V7).  The poles run along the track, so a point on the rail sees a steady field while the magnets are over it.')
    log('   The field changes there only when the front of an energised zone arrives and when its back leaves.')
    log('   a. A solid steel rail.  The field gets into a plate of thickness d from one face in about 4 mu sigma d^2 / pi^2 (relative permeability %.0f, %.1e S/m [ASSUMED]):' % (LAM['mu'], SIG_SOLID))
    for d in (0.010, 0.020, 0.035, 0.070):
        tau = 4 * MU0 * LAM['mu'] * SIG_SOLID * d * d / math.pi ** 2
        log('      %3.0f mm: %.3f s, which is %.1f km of travel at 30 km/s.  The spacecraft is over a point for %.1f ms and the whole sled for %.2f s.' % (d * 1e3, tau, tau * u / 1e3, L_SC / u * 1e3, L_SLED / u))
    log('      In the %.1f ms of the spacecraft the field reaches %.2f mm into solid steel.  A solid steel rail does not work at this speed: the flux cannot get into it.' % (L_SC / u * 1e3, math.sqrt(L_SC / u / (MU0 * LAM['mu'] * SIG_SOLID)) * 1e3))
    log('   b. A rail of thin sheets (laminated), the sheets standing across the track and stacked along it, so that both the flux that enters and the flux that')
    log('      crosses lie in the sheet.  Sheet %.1e S/m [ASSUMED].  Time for the field to get into a sheet, and the length of travel that is:' % SIG_LAM)
    for dl in (0.5e-3, 0.35e-3, 0.1e-3):
        tau = MU0 * LAM['mu'] * SIG_LAM * dl * dl / math.pi ** 2
        log('      sheet %.2f mm: %.1f microseconds, %.2f m at 30 km/s.' % (dl * 1e3, tau * 1e6, tau * u))
    log('   c. The book\'s sintered plate (relative permeability %.0f, %.0e ohm m [UNVERIFIED there]).  Time for the field to get through a plate:' % (SINT['mu'], RHO_SINT_EL))
    for d in (0.010, 0.020, 0.035, 0.070, 0.140):
        tau = 4 * MU0 * SINT['mu'] * d * d / RHO_SINT_EL / math.pi ** 2
        log('      %3.0f mm: %.3f ms, %.1f m at 30 km/s.' % (d * 1e3, tau * 1e3, tau * u))
    log('')
    log('4. The loss and the drag at 30 km/s, for bearings of Part C2 (named family_gap_temperature).  The field comes up over %.0f m ahead of the spacecraft and goes down over %.0f m behind it' % (L_TAPER, L_TAPER))
    log('   [ASSUMED, swept below].  Heat left in a meter of rail by one pass is also the drag on the sled in newtons (FORMULA V7).')
    log('   %-10s %6s %8s %8s %10s %10s %10s %12s %12s %10s' % ('bearing', 'rail', 'field', 'rail', 'eddy', 'hysteresis', 'drag', 'of the', 'flux in at', 'rail warms'))
    log('   %-10s %6s %8s %8s %10s %10s %10s %12s %12s %10s' % ('', 'mm', 'T', 'kind', 'J/m', 'J/m', 'N', '13.88 MN', 'end of rise', 'mK a pass'))
    res = {}
    D_KEYS = [k for k in (CASES + ('T35_20_70', 'N10_20_70', 'S15_20_70', 'P35_20_70', 'P35_10_70')) if k in C2]
    for key in D_KEYS:
        c = C2[key]
        fam = FAMILIES[c['name']]
        d = fam['pt'] * c['gap']; W = c['W_out']
        Brail = min(c['B_pole'] * (fam['pw'] + 2.0) / (2 * fam['pt']), LAM['bs'] if fam['rail'] == 'lam' else SINT['bs'])   # the flux of half a pole and its fringe through the rail
        te = L_TAPER / u; th = L_SC / u
        if fam['rail'] == 'lam':
            dl = 0.35e-3
            e_edge = SIG_LAM * dl * dl * Brail ** 2 / (12 * te)          # J/m3 for one edge (classical thin sheet)
            eddy = 2 * e_edge * d * W
            hyst = HYST_LAM * (Brail / 1.5) ** 1.6 * d * W
            fill = 1.0 - (MU0 * LAM['mu'] * SIG_LAM * dl * dl / math.pi ** 2) / te
            kind = 'sheet'
            cp = 450.0; rho = RHO_LAM
        else:
            E, fr, fm = diffuse(Brail, te, th, d, SINT['mu'], RHO_SINT_EL)
            eddy = E * W
            hyst = HYST_SINT * (Brail / 1.2) ** 1.6 * d * W
            fill = fr; kind = 'sintered'
            cp = 450.0; rho = RHO_SINT
        drag = eddy + hyst
        res[key] = dict(eddy=eddy, hyst=hyst, drag=drag, B_rail=Brail, fill=fill)
        log('   %-10s %6.0f %8.2f %8s %10.0f %10.0f %10.0f %12.2e %12.2f %10.3f' % (key, d * 1e3, Brail, kind, eddy, hyst, drag, drag / 13.88e6, fill, drag / (W * d * rho * cp) * 1e3))
    log('   The thrust at 30 km/s is 13.88 MN.  The laminated rails lose a few hundred newtons at the most; the sintered rails more, and the thick ones do not fill with flux.')
    log('')
    log('   The length over which the field comes up (drag in N; in brackets the share of the flux that is in the rail at the end of the rise):')
    log('   %-10s %s' % ('bearing', ''.join('%20s' % ('%g m' % Lt) for Lt in (2.0, 5.0, 20.0, 50.0, 100.0))))
    for key in D_KEYS:
        c = C2[key]
        fam = FAMILIES[c['name']]; d = fam['pt'] * c['gap']; W = c['W_out']; Brail = res[key]['B_rail']
        cells = []
        for Lt in (2.0, 5.0, 20.0, 50.0, 100.0):
            te = Lt / u
            if fam['rail'] == 'lam':
                dl = 0.35e-3
                eddy = 2 * SIG_LAM * dl * dl * Brail ** 2 / (12 * te) * d * W
                fill = max(0.0, 1.0 - (MU0 * LAM['mu'] * SIG_LAM * dl * dl / math.pi ** 2) / te)
                hyst = HYST_LAM * (Brail / 1.5) ** 1.6 * d * W
            else:
                E, fill, fm = diffuse(Brail, te, L_SC / u, d, SINT['mu'], RHO_SINT_EL)
                eddy = E * W; hyst = HYST_SINT * (Brail / 1.2) ** 1.6 * d * W
            cells.append('%12.0f (%4.2f)' % (eddy + hyst, fill))
        log('   %-10s %s' % (key, ''.join('%20s' % x for x in cells)))
    log('')
    log('5. The heat of a whole launch in the rail and the energy the drag takes.  The field goes as the root of the load,')
    log('   the eddy heat of a pass as B^2 u and the hysteresis as B^1.6; summed over the launch\'s own series (%s).' % D['log'])
    for key in D_KEYS:
        r = res[key]
        f = np.abs(D['a_net']) / a_rel
        uu = np.maximum(D['v'], 1.0)
        dx = np.gradient(D['x'])
        E_e = float(np.sum(r['eddy'] * f * (uu / u) * dx)); E_h = float(np.sum(r['hyst'] * f ** 0.8 * dx))
        log('   %-10s: eddy %.2f GJ, hysteresis %.2f GJ, together %.5f %% of the launch\'s %.0f TJ; spread over the ring that is %.1f J on each meter of rail.' % (
            key, E_e / 1e9, E_h / 1e9, (E_e + E_h) / (0.5 * (M_SC + M_SLED * L_SLED) * u * u) * 100, 0.5 * (M_SC + M_SLED * L_SLED) * u * u / 1e12, (E_e + E_h) / L_RING))
    log('   The bare sled\'s own track is steady for the whole 10 km, so it has one rise and one fall in a third of a second and a low field; its loss is smaller again.')
    log('')
    log('6. Heat on the sled.  In the sled\'s own frame the field is steady, so an even rail leaves no eddy current and no hysteresis in the magnets.  What is left:')
    log('   the leak into the cryostats (the book\'s rule for the sled: 1 W on each m2 of cryostat and a quarter more for supports, tools/lsm_chapter_metrics.py), the joints between')
    log('   lengths of rail, and the currents of the gap control.  The control\'s share is not computed; it depends on whether the tape or a copper winding does the steering.')
    for key in CASES:
        c = C2[key]; fam = FAMILIES[c['name']]
        n_slots_m = 1.0 / c['pitch']
        peri = 2 * (fam['sw'] + fam['sd']) * c['gap']                      # m of cryostat wall around one slot
        area_craft = (c['W_out'] + c['W_in']) * n_slots_m * peri            # m2 on each meter under the craft
        area_bare = (c['W_bare'] + c['W_bare_in']) * n_slots_m * peri
        Q = (area_craft * (L_SC + 2 * L_TAPER) + area_bare * (L_SLED - L_SC - 2 * L_TAPER)) * 1.25      # 1 W/m2, and a quarter more for supports (the book's 0.5 W/m on 2 W/m)
        E = Q * D['t'][-1]
        log('   %-10s: %.1f m2 of cryostat wall on each meter under the craft, %.2f m2 on each meter of bare sled; %.1f kW in all; %.0f MJ in the launch\'s %.0f min; %.2f t of nitrogen' % (
            key, area_craft, area_bare, Q / 1e3, E / 1e6, D['t'][-1] / 60, E / (2040 * 7.4 + 199e3) / 1e3))
    log('   against the 1.3 t the book already counts for the sled\'s motor coils.')
    json.dump(res, open(os.path.join(LOGS, 'partD.json'), 'w'), indent=1)
    log.close()


def part_c3():
    """The stiffness of the base bearings from field runs at 0.9, 1.0 and 1.1 of the gap (SIM)."""
    log = Log('partC3_stiffness.txt')
    C2 = json.load(open(os.path.join(LOGS, 'partC2.json')))
    log('Part C3.  How the pull changes with the gap (SIM: the same magnet over a rail at 0.875, 1.0 and 1.125 of the gap, which is one cell less and one more; cell = gap / 8).')
    log('"Current held" is a winding fed from a supply.  "Flux held" is a winding of tape closed on itself: its flux linkage is taken as 2 x energy / current,')
    log('which is exact while the iron is not saturated and approximate when it is.  Plus means the pull grows as the gap closes (the gap runs away).')
    log('   %-10s %10s %12s %16s %16s %14s %14s' % ('bearing', 'current', 'pull', 'current held', 'flux held', 'e-fold, 20 mm', 'e-fold, 20 mm'))
    log('   %-10s %10s %12s %16s %16s %14s %14s' % ('', 'MA/m gap', 'MPa', 'dp/p for dg/g', 'dp/p for dg/g', 'current held', 'flux held'))
    out = {}
    for key in (CASES[0], CASES[1], 'N10_20_70'):
        name = key.split('_')[0]
        if key not in C2:
            continue
        level = C2[key]['level']
        lvs = tuple(level * x for x in (0.7, 0.85, 1.0, 1.15, 1.3))          # the same currents at each gap, around the requirement's
        recs = {gf: fd_family(name, gap_factor=gf, verbose=False, levels=lvs, suffix='_L%03d' % round(level / 1e4)) for gf in (0.875, 1.0, 1.125)}
        p = {gf: interp_rows(recs[gf], level, 'p') for gf in recs}
        k_I = -(p[1.125] - p[0.875]) / 0.25 / p[1.0]
        lam0 = 2 * interp_rows(recs[1.0], level, 'W_mag') / level
        pf = {}
        for gf in (0.875, 1.125):
            lv = np.linspace(lvs[0], lvs[-1], 601)
            lam = np.array([2 * interp_rows(recs[gf], x, 'W_mag') / x for x in lv])
            x = float(np.interp(lam0, lam, lv)) if lam[0] < lam[-1] else float(np.interp(lam0, lam[::-1], lv[::-1]))
            pf[gf] = interp_rows(recs[gf], x, 'p')
        k_phi = -(pf[1.125] - pf[0.875]) / 0.25 / p[1.0]
        a = 123.6
        e_I = math.sqrt(0.020 / (max(k_I, 1e-9) * a)); e_phi = math.sqrt(0.020 / (abs(k_phi) * a)) if abs(k_phi) > 1e-6 else float('inf')
        out[key] = dict(level=level, k_I=k_I, k_phi=k_phi)
        log('   %-10s %10.2f %12.3f %16.2f %16.2f %11.1f ms %11s' % (key, level / 1e6, p[1.0] / 1e6, k_I, k_phi, e_I * 1e3, ('%.1f ms' % (e_phi * 1e3)) if k_phi > 0 else 'steady'))
    log('   For iron that is not saturated and has no leakage the first figure is 2 and the second 0.  The e-fold is sqrt(gap / (k a)) at 12.6 g.')
    json.dump(out, open(os.path.join(LOGS, 'partC3.json'), 'w'), indent=1)
    log.close()


PARTS.update(C3=part_c3, D=part_d)


# ----------------------------------------------------------------------------------------------------------------------
# PART C4: magnets with no iron over a thin rail (a look, not a design)
# ----------------------------------------------------------------------------------------------------------------------
def part_c4():
    import magnetostatic_2d as ms
    import warnings
    log = Log('partC4_air_core_look.txt')
    log('Part C4.  Windings with no iron on the sled over a thin laminated rail that is driven far into saturation (SIM, cell = gap / 4: a look, not a design).')
    log('Coil sides of alternating sign side by side across the track, 0.6 of the pitch wide and 2 gaps deep; the rail 1.5 gaps from the windings\' face (room for the cryostat wall).')
    log('Tape at half of its limit at the largest field in the winding; cryostat at one tape mass; no iron on the sled.')
    g = G_REF; h = g / 4; n = 8
    th = {70: _theva(70), 77: _theva(77)}
    log('   %-7s %-6s %10s %8s %10s %9s %22s %22s %22s' % ('pitch', 'rail', 'current', 'pull', 'pull per', 'winding', 'tape and cryostat, kg/m2', 'their own weight at', 'tape over the room'))
    log('   %-7s %-6s %10s %8s %10s %9s %22s %22s %22s' % ('gaps', 'gaps', 'MA/m gap', 'MPa', 'gap of rail', 'T', 'at 20 mm: 77.5 K / 70 K', '12.6 g over the pull', 'for it: 77.5 K / 70 K'))
    out = []
    for pitch in (4.0, 7.5):
        for pt in (0.5, 1.0, 2.0):
            W = n * pitch * g
            G = ms.Grid(W + 1.0, 1.0, h)
            G.add_iron(-W / 2 - 2 * g, W / 2 + 2 * g, 1.5 * g, (1.5 + pt) * g, LAM['mu'], B_sat=LAM['bs'])
            boxes = []
            for k in range(n):
                xc = -W / 2 + (k + 0.5) * pitch * g
                b = (xc - 0.3 * pitch * g, xc + 0.3 * pitch * g, -2.0 * g, 0.0)
                G.add_current(*b, (1 if k % 2 == 0 else -1) * 1.0); boxes.append(b)
            J1 = G.J.copy()
            for lev in (5e6, 10e6, 20e6, 40e6):
                G.J = J1 * lev * g
                box = (-W / 2 - 2 * g - 0.1, W / 2 + 2 * g + 0.1, 1.5 * g - 2 * h, (1.5 + pt) * g + 2 * h)
                with warnings.catch_warnings():
                    warnings.simplefilter('ignore')
                    G.solve_nonlinear(force_box=box)
                pr = G.force_on_box(*box) / W
                Bw = max(G.region_field(*b)['B_max'] for b in boxes[2:-2])
                kg = {T: lev * g / (0.5 * ic12(th[T], Bw)) * 0.012 * TAPE_T * TAPE_RHO / (pitch * g) * (1 + CRYO) for T in (77, 70)}
                fill = {T: lev * g / (0.5 * ic12(th[T], Bw)) * 0.012 * TAPE_T / (0.6 * pitch * g * 2.0 * g) for T in (77, 70)}
                out.append(dict(pitch=pitch, pt=pt, level=lev, p=pr, Bw=Bw, kg77=kg[77], kg70=kg[70], fill77=fill[77], fill70=fill[70]))
                log('   %-7.1f %-6.1f %10.0f %8.3f %10.3f %9.2f %10.0f / %-9.0f %10.2f / %-9.2f %10.2f / %-9.2f' % (pitch, pt, lev / 1e6, pr / 1e6, pr / 1e6 / pt, Bw, kg[77], kg[70], kg[77] * 123.6 / pr, kg[70] * 123.6 / pr, fill[77], fill[70]))
    log('   Where the weight column is 1 or more the magnets cannot hold even themselves at 12.6 g.  Where the last column is above about 0.5 the tape does not fit in the winding')
    log('   at that temperature (the tape\'s own section, with no room for anything else, is 1).  The tape on a square meter does not depend on the gap; the last column is for 20 mm and halves at 40 mm.')
    json.dump(out, open(os.path.join(LOGS, 'partC4.json'), 'w'), indent=1)
    log.close()


# ----------------------------------------------------------------------------------------------------------------------
# The base bearing and the layouts
# ----------------------------------------------------------------------------------------------------------------------
BASE = CASES[1]          # the reference for the parts that carry one bearing on (the lunar ring, the launch's heat)
W_TRACK = 1.0            # m, the width of one track in the layout with several tracks [ASSUMED]
W_BETWEEN = 0.20         # m, the room between two tracks [ASSUMED]


def part_c5():
    log = Log('partC5_layouts.txt')
    A = json.load(open(os.path.join(LOGS, 'partA.json'))); C2 = json.load(open(os.path.join(LOGS, 'partC2.json')))
    rel = A['design']['30 km/s (release)']; rest = A['design']['at rest']
    a_rel, a_rest = rel['a_net'], -rest['a_net']
    out = {}
    for key in CASES:
        c = C2[key]; fam = FAMILIES[c['name']]; gap = c['gap']
        log('')
        log('=== Bearing %s (family %s): gap %.0f mm, tape at %s K ===' % (key, c['name'], gap * 1e3, '77.5' if c['T'] == 77 else '70'))
        log('The magnet: poles %.0f mm wide every %.0f mm across the track, running the length of the track; slots %.0f mm wide and %.0f mm deep; yoke %.0f mm.' % (
            fam['pw'] * gap * 1e3, c['pitch'] * 1e3, fam['sw'] * gap * 1e3, fam['sd'] * gap * 1e3, fam['yt'] * gap * 1e3))
        log('The winding: %.1f kA-turns in each slot at the requirement (%.0f tapes of 12 mm at %.1f A, half of the %.0f A limit at %.2f T), %.0f %% of the slot.' % (
            c['NI_slot'] / 1e3, c['n_tape'], 0.5 * c['Ic'], c['Ic'], c['Bw'], c['fill'] * 100))
        log('The field: %.2f T at the pole faces, mean pull %.3f MPa on the track at the requirement and %.3f MPa at the rating (%.2f times).' % (c['B_pole'], c['p_req'] / 1e6, c['p_rate'] / 1e6, c['ratio']))
        log('   Pull on the pole face alone: %.3f MPa at the requirement (the poles are %.0f %% of the track).' % (c['p_req'] / 1e6 * (fam['pw'] + fam['sw']) / fam['pw'], fam['pw'] / (fam['pw'] + fam['sw']) * 100))
        log('The rail: a flat plate %.0f mm thick, %s, %.0f kg on each m2.' % (fam['pt'] * gap * 1e3, 'thin sheets standing across the track' if fam['rail'] == 'lam' else 'sintered iron in resin', c['rail']))
        log('The magnets: %.0f kg on each m2 of track (iron %.0f, tape %.1f, cryostat %.1f, carriers %.0f %%).' % (c['mag'], c['iron'], c['tape'], c['tape'] * CRYO, STRUCT * 100))
        log('')
        log('Layout 1, one wide track.')
        Wo, Wi, Wb, Wbi = c['W_out'], c['W_in'], c['W_bare'], c['W_bare_in']
        log('   Width of magnets under the spacecraft, facing the casing (they hold the spacecraft down above the orbital velocity): %.2f m.' % Wo)
        log('   Width of magnets hooked under the rail\'s edge (they carry the weight below the orbital velocity): %.2f m.' % Wi)
        log('   Along the rest of the sled: %.3f m holding down and %.3f m carrying.' % (Wb, Wbi))
        zone = L_SC + 2 * L_TAPER
        m_zone = c['mag'] * (Wo + Wi); m_bare = c['mag'] * (Wb + Wbi)
        tot = m_zone * zone + m_bare * (L_SLED - zone)
        log('   Magnets: %.0f kg on each meter under the spacecraft (over %.0f m), %.1f kg on each meter of the rest; %.0f t in all, %.0f kg/m as a mean over the 10 km.' % (m_zone, zone, m_bare, tot / 1e3, tot / L_SLED))
        log('   The sled\'s 525 kg/m has 110 kg/m for the bearing and 60 kg/m for cryostats (lsm_config.py): %.0f t.  The bearing sized here is %.2f of that.' % (170 * L_SLED / 1e3, tot / (170 * L_SLED)))
        log('   Load on the rail under the spacecraft at the release: %.0f kN/m, of which %.0f is the magnets\' own.  At rest: %.0f kN/m, of which %.0f.' % (
            c['p_req'] * Wo / 1e3, c['mag'] * Wo * a_rel / 1e3, c['p_req'] * Wi / 1e3, c['mag'] * (Wo + Wi) * a_rest / 1e3))
        rail = Wo * c['rail']; railf = rail * (1 + RAIL_FIX)
        log('   Rail on the casing: %.2f m wide, %.0f kg on each meter of ring, %.0f with fixings; %.1f Mt around the ring; the cable carries %.0f kg/m for it.' % (Wo, rail, railf, railf * L_RING / 1e9, railf * CASING_PER_CABLE))
        m_c = M_SC / L_SC + M_SLED
        p8 = m_c * a_rel / 8.0 + c['mag'] * a_rel
        log('   Paul\'s 8 m: the track would have to hold %.3f MPa as a mean (%.3f MPa on the pole faces, an even %.2f T there).  This magnet gives %.3f MPa at its requirement' % (
            p8 / 1e6, p8 / 1e6 * (fam['pw'] + fam['sw']) / fam['pw'], math.sqrt(2 * MU0 * p8 * (fam['pw'] + fam['sw']) / fam['pw']), c['p_req'] / 1e6))
        log('   and %.3f MPa at its rating, so on 8 m it holds %.0f kN/m at the requirement and %.0f kN/m at the rating, against the %.0f kN/m it has to hold.' % (
            c['p_rate'] / 1e6, c['p_req'] * 8 / 1e3, c['p_rate'] * 8 / 1e3, (m_c + c['mag'] * 8) * a_rel / 1e3))
        log('')
        log('Layout 2, several tracks, each %.1f m wide with %.1f m between.' % (W_TRACK, W_BETWEEN))
        n_side = int(math.ceil((Wo - W_TRACK) / W_TRACK / 2.0)) * 2
        n_all = n_side + 1
        log('   A center track that is gripped from both sides (magnets over it and magnets hooked under its edges) and %d side tracks, %d on each side, flat on the deck.' % (n_side, n_side // 2))
        log('   Width over all: %.1f m.  Rail: %.0f kg on each meter of ring with fixings.' % (n_all * W_TRACK + n_side * W_BETWEEN, n_all * W_TRACK * c['rail'] * (1 + RAIL_FIX)))
        q1 = c['p_req'] * W_TRACK; mu1 = c['mag'] * W_TRACK
        log('   One track holds %.0f kN/m at the requirement and %.0f kN/m at the rating, and its magnets weigh %.0f kg/m.' % (q1 / 1e3, c['p_rate'] * W_TRACK / 1e3, mu1))
        log('   The hooked magnets need %.2f m of the center rail\'s underside, so the center rail stands off the deck on a web and is at least that wide.' % Wi)
        log('   What the tracks launch, the craft resting on 100 m as the design craft does (tracks used as the center alone, or the center with pairs, so that the pull stays centered):')
        log('   %-36s %9s %12s %12s %12s' % ('launch', 'outward', 'center', 'center and', 'all %d' % n_all))
        log('   %-36s %9s %12s %12s %12s' % ('', 'm/s2', 'alone, t', 'one pair, t', 'tracks, t'))
        caps = []
        for r in A['table'][:6]:
            a = r['a_net']
            row = []
            for nt in (1, 3, n_all):
                Wn = min(nt * W_TRACK, Wo)                                                       # the magnets that sled carries, facing down
                m_out = (c['p_req'] * Wn / a - c['mag'] * (Wn + Wi) - M_SLED) * L_SC             # outward at the release
                m_in = (c['p_req'] * Wi / a_rest - c['mag'] * (Wn + Wi) - M_SLED) * L_SC         # at rest, on the hooked magnets
                row.append(min(m_out, m_in) / 1e3)
            caps.append(dict(name=r['name'], a=a, caps=row))
            log('   %-36s %9.2f %12.0f %12.0f %12.0f' % (r['name'], a, row[0], row[1], row[2]))
        log('   Each sled carries only the magnets of the tracks it uses.  The slow launches are limited by the weight at rest on the hooked magnets, the fast ones by the pull at the release.')
        log('   With every track in use the figure is the %.0f t the bearing is sized for.' % ((c['p_req'] * Wi / a_rest - c['mag'] * (Wo + Wi) - M_SLED) * L_SC / 1e3))
        # the launch with the sled as heavy as this bearing makes it (SIM)
        extra_t = (tot - 170.0 * L_SLED) / 1e3
        if extra_t > 0:
            Lh = launch(30e3 + V_CAS, mass_t=round(5000.0 + extra_t))
            log('   The sled with this bearing is %.0f t heavier than the 5,250 t the launch was run with.  The design launch run again with that much more on the sled (SIM, %s):' % (extra_t, Lh['log']))
            log('   %.1f min and %.2f laps to 30 km/s, against 189.7 min and 4.99 laps.' % (Lh['t'][-1] / 60, Lh['x'][-1] / L_RING))
        else:
            log('   The sled with this bearing is %.0f t lighter than the 5,250 t the launch was run with, if all of its 170 kg/m for bearing and cryostats goes to this bearing.' % (-extra_t))
        out[key] = dict(Wo=Wo, Wi=Wi, Wb=Wb, Wbi=Wbi, m_zone=m_zone, m_bare=m_bare, tot=tot, rail=rail, railf=railf, n_side=n_side, q1=q1, mu1=mu1, caps=caps, q_req=c['p_req'] * Wo, q_rate=c['p_rate'] * Wo, m_mag=c['mag'] * Wo)
    json.dump(out, open(os.path.join(LOGS, 'partC5.json'), 'w'), indent=1)
    log.close()
    return out


# ----------------------------------------------------------------------------------------------------------------------
# PART E: into the casing
# ----------------------------------------------------------------------------------------------------------------------
def part_e():
    log = Log('partE_into_the_casing.txt')
    A = json.load(open(os.path.join(LOGS, 'partA.json'))); C5 = json.load(open(os.path.join(LOGS, 'partC5.json')))
    rel = A['design']['30 km/s (release)']; rest = A['design']['at rest']
    a = rel['a_net']; u = 30e3
    b = C5[BASE]
    q0 = (M_SC / L_SC + M_SLED) * a; q1 = q0 + b['m_zone'] * a          # with both sets of magnets under the spacecraft
    log('Part E.  How the rails\' load reaches the casing (FORMULA V9).  Worked for the bearing %s (%s); the other two are listed in item 1.' % (BASE, CASE_NAMES[BASE]))
    log('The sled\'s magnets pull on the rail, the rail pulls on the deck it is fixed to, and the deck pulls the casing outward under the spacecraft.')
    log('')
    log('1. The size of it at 30 km/s.  The book\'s 6,245 kN/m for 3.3 ms (Equation 7.4) becomes %.0f kN/m with the weight of the magnets of Part C (%.0f kg/m, %.0f %% more).' % (q1 / 1e3, b['m_zone'], (q1 / q0 - 1) * 100))
    for mk in (12000.0, 15000.0, 20000.0):
        J = q1 * L_SC / u
        log('   Casing of %.0f kg/m: the pull gives it %.2f m/s outward and moves it %.1f mm while the spacecraft passes (%.1f kN s on each meter).' % (mk, J / mk, 0.5 * q1 / mk * (L_SC / u) ** 2 * 1e3, J / 1e3))
    for k in CASES:
        bb = C5[k]; qq = q0 + bb['m_zone'] * a
        log('   Bearing %s: magnets %.0f kg/m under the spacecraft, the pull on the rail %.0f kN/m (%.0f %% above the book\'s), %.2f m/s on a 12,000 kg/m casing.' % (k, bb['m_zone'], qq / 1e3, (qq / q0 - 1) * 100, qq * L_SC / u / 12000))
    log('   The bare sled gives the same meter %.1f kN s in the third of a second it takes to pass, about as much again.' % (M_SLED * a * L_SLED / u / 1e3))
    log('   Chapter 7 has 1.7 m/s and 3 mm for 12,000 kg/m, so the bearing of Part C hands the casing the load Chapter 7 assumes, %.0f %% larger.' % ((q1 / q0 - 1) * 100))
    log('   The pull on a square meter of deck is %.2f MPa under the %.1f m of rail.' % (q1 / b['Wo'] / 1e6, b['Wo']))
    log('')
    log('2. What Chapter 7 and round 35 assume, and whether the bearing agrees.')
    log('   Chapter 7 (bearing_round13, runs/round13_logs/round13_release.txt): the spacecraft\'s pull is a box 100 m long put straight on the casing; the casing takes it on its mass;')
    log('   the lift compensation tracks pull 398 kN/m for the pair over 75 ms (2,250 m at 30 km/s).')
    log('   Round 35 (runs/round35_logs/partA1_fine_model_with_the_plan.txt): a box 124 m long, 618.0 MN, the tracks at 318.5 kN/m with the plan.')
    log('   Both put the whole pull of the spacecraft on the rail under the spacecraft.  Part B finds no frame that could do otherwise, so the bearing agrees with them.')
    zone = L_SC + 2 * L_TAPER
    log('   What changes: the magnets under the spacecraft (%.0f t over %.0f m) add %.0f MN to the 618 MN (%.0f %%).  Part E2 runs the pass again in round 35\'s fine model with that push.' % (
        b['m_zone'] * zone / 1e3, zone, b['m_zone'] * zone * a / 1e6, b['m_zone'] * zone / M_SC * 100))
    q_rest0 = M_SC / L_SC * (-rest['a_net']); q_rest1 = (M_SC / L_SC + M_SLED + b['m_zone']) * (-rest['a_net'])
    log('   At rest the parked spacecraft, the sled and the magnets press with %.0f kN/m where the book counts %.0f (the spacecraft alone).  Each casing support track then carries' % (q_rest1 / 1e3, q_rest0 / 1e3))
    log('   47.5 + %.1f = %.1f kN/m against its cap of 245.5 and its rating of 341 kN/m (Table 7.3).' % (q_rest1 / 2e3, 47.5 + q_rest1 / 2e3))
    log('')
    log('3. Inside the casing.  The rail\'s pull lasts 3.3 ms, and in that time the casing has to move as one piece, or the deck would be torn off the rest.')
    for mat, rho, sig, E in (('CNT', RHO_CNT, S_CNT, E_CNT), ('carbon fibre', RHO_CF, S_CF, E_CF)):
        c = math.sqrt(E / rho)
        log('   Ties of %s from the deck to the rest of the casing, 10 m long [the frame depth sled_passage_simulation.truss assumes]: %.5f m2 and %.0f kg on each meter of ring;' % (mat, q1 / sig, q1 / sig * 10 * rho))
        log('      a stress wave crosses them in %.2f ms, so the casing\'s section follows within the pulse.' % (10 / c * 1e3))
    log('   The casing along its length does not help: the sled outruns every wave in it (Section 7.7; bending waves %.0f m/s in the truss model).' % 17150)
    log('')
    log('4. Off the center.  A track that is e meters off the casing\'s center line turns the casing with q e on each meter.  One track of layout 2 alone (%.0f kN/m at its requirement):' % (b['q1'] / 1e3))
    for e in (1.2, 2.4, 4.8):
        Jr = b['q1'] * L_SC / u * e
        log('   %.1f m off center: %.0f kN m on each meter for 3.3 ms; a 12,000 kg/m casing with the 5.77 m radius of gyration of gap_regulator.py [UNVERIFIED there] is left turning at %.2f mrad/s,' % (e, b['q1'] * e / 1e3, Jr / (12000 * 5.77 ** 2) * 1e3))
    log('   which at 5 m from the center line is %.0f mm/s for the last row, about a tenth of the %.1f m/s that the centered pull of the design craft gives.  The plan of Chapter 7' % (b['q1'] * L_SC / u * 4.8 / (12000 * 5.77 ** 2) * 5 * 1e3, q1 * L_SC / u / 12000))
    log('   has no part for a turn of the casing.  So the tracks of layout 2 should be used as the center track alone or with pairs, one on each side.')
    log.close()


# ----------------------------------------------------------------------------------------------------------------------
# PART G: what a ring for light craft needs
# ----------------------------------------------------------------------------------------------------------------------
def part_g():
    log = Log('partG_light_ring.txt')
    A = json.load(open(os.path.join(LOGS, 'partA.json'))); C2 = json.load(open(os.path.join(LOGS, 'partC2.json'))); C5 = json.load(open(os.path.join(LOGS, 'partC5.json')))
    log('Part G.  The sled\'s bearing for a ring that launches only light craft (FORMULA V5 on the bearing of Part C).')
    log('The two light craft of Part A, released at 10.5 km/s in space, and for comparison the 5,000 t craft on the same Moon transfer and on the design launch.')
    rows = [A['table'][6], A['table'][7], A['table'][1], A['table'][5]]
    out = {}
    for key in CASES:
        c = C2[key]
        log('')
        log('Bearing %s (%s): %.3f MPa at the requirement, magnets %.0f kg/m2, rail %.0f kg/m2.' % (key, CASE_NAMES[key], c['p_req'] / 1e6, c['mag'], c['rail']))
        log('   %-36s %10s %10s %10s %10s %12s %12s %12s' % ('launch', 'outward', 'at rest', 'magnets', 'magnets', 'rail on the', 'magnets', 'parked load'))
        log('   %-36s %10s %10s %10s %10s %12s %12s %12s' % ('', 'kN/m', 'kN/m', 'down, m', 'hooked, m', 'casing kg/m', 'kg/m craft', 'kN/m'))
        for r in rows:
            m_c = r['mass'] / r['L_craft']
            Wo, Wi, Wb, Wbi = widths(c, m_c, r['a_net'], -A['design']['at rest']['a_net'])
            Wr = max(Wo, Wi)
            rail = Wr * c['rail'] * (1 + RAIL_FIX)
            out['%s|%s' % (key, r['name'])] = dict(Wo=Wo, Wi=Wi, rail=rail, mag=c['mag'] * (Wo + Wi))
            log('   %-36s %10.1f %10.1f %10.3f %10.3f %12.0f %12.0f %12.1f' % (r['name'], r['q_craft'] / 1e3, -r['q_rest'] / 1e3, Wo, Wi, rail, c['mag'] * (Wo + Wi), (m_c + M_SLED + c['mag'] * (Wo + Wi)) * 7.918 / 1e3))
        log('   The rail has to be as wide as the wider of the two sets of magnets.  One pole pair is %.0f mm, so the narrowest track that can be built is about that:' % (2 * c['pitch'] * 1e3))
        log('   %.0f kg of rail on each meter of ring with fixings, holding %.0f kN/m at its requirement.  Two of them, one on each side of the center line: %.0f kg/m.' % (
            2 * c['pitch'] * c['rail'] * (1 + RAIL_FIX), c['p_req'] * 2 * c['pitch'] / 1e3, 4 * c['pitch'] * c['rail'] * (1 + RAIL_FIX)))
    log('')
    log('   What else on the ring is sized by the heavy launch and shrinks with it (from the book, not sized again here):')
    log('   the casing support tracks are built for a parked load of 396 kN/m (cap 245.5 kN/m each, Table 7.3); the four compensation tracks for 199 kN/m each at 30 km/s;')
    log('   their plates on the cable are 6,296 kg/m of the 10,057 kg/m of hardware, and their stores and switches 587 kg/m of the 1,690 kg/m on the casing (Table 7.5).')
    json.dump(out, open(os.path.join(LOGS, 'partG.json'), 'w'), indent=1)
    log.close()


def part_h_all():
    C5 = json.load(open(os.path.join(LOGS, 'partC5.json')))
    extra = [round(12000.0 + C5[k]['railf'], -1) for k in C5]
    part_h(extra=extra)
    log = open(os.path.join(LOGS, 'partH_rings.txt'), 'a', encoding='utf-8')

    def say(x=''):
        print(x); log.write(x + '\n')
    say('')
    say('   The casing with the sled\'s rail.  Table 16.1 has about 3,000 kg/m of known items and about 9,000 kg/m for everything not yet weighed, the rails among them.')
    for k, b in C5.items():
        say('   Bearing %s: rail with fixings %.0f kg/m.  Inside the 12,000 kg/m it leaves %.0f kg/m for the shell and the rest; on top of it the casing is %.0f kg/m.' % (k, b['railf'], 9000 - b['railf'], 12000 + b['railf']))
    log.close()


def part_f_all():
    C5 = json.load(open(os.path.join(LOGS, 'partC5.json')))
    b = C5[BASE]
    part_f(bearing=dict(m_mag=b['m_zone'], q_req=b['q_req'], q_rate=b['q_rate']))


PARTS.update(C4=part_c4, C5=part_c5, E=part_e, G=part_g, H=part_h_all, F=part_f_all)


def part_e2():
    """The pass at 30 km/s in round 35's fine model with the plan, with the magnets' own weight added to the spacecraft's push (SIM)."""
    sys.path.insert(0, os.path.join(ROOT, 'tools'))
    import round35_plan as r35
    log = Log('partE2_fine_model_with_the_magnets.txt')
    C5 = json.load(open(os.path.join(LOGS, 'partC5.json')))
    log('Part E2 (SIM).  Round 35\'s fine model with the plan (tools/round35_plan.pass_case as it stands: 20 m masses, the spacecraft on 124 m, 30 km/s, 130 km stretch),')
    log('run again with the spacecraft\'s push made larger by the weight of the bearing\'s own magnets under it.  The first row is round 35\'s own case.')
    log('   %-34s %10s %10s %10s %12s %10s %14s %12s' % ('case', 'craft', 'corner', 'planned', 'track pull', 'law adds', 'gap error at', 'behind, to'))
    log('   %-34s %10s %10s %10s %12s %10s %14s %12s' % ('', 'push MN', 'urad', 'gap mm', 'kN/m', 'kN/m', 'the craft mm', '10 km, mm'))
    cases = [('round 35, no magnets', 1.0)]
    for k, b in C5.items():
        cases.append(('bearing %s, magnets %.0f t' % (k, b['m_zone'] * (L_SC + 2 * L_TAPER) / 1e3), 1.0 + b['m_zone'] * (L_SC + 2 * L_TAPER) / M_SC))
    out = []
    for name, cr in cases:
        r = r35.pass_case(dict(V=30e3, craft=cr))
        pk = r['peak']
        out.append(dict(name=name, craft=cr, f_craft=r['f_craft'], corner=r['corner'], plan_gap=pk['plan_gap'], pull=pk['pull'], fb=pk['fb'], at=pk['at the spacecraft'], behind=pk['0 to 10 km behind']))
        log('   %-34s %10.1f %10.3f %10.2f %12.1f %10.2f %14.3f %12.3f' % (name, r['f_craft'] / 1e6, 1e6 * r['corner'], 1e3 * pk['plan_gap'], pk['pull'] / 1e3, pk['fb'] / 1e3, 1e3 * pk['at the spacecraft'], 1e3 * pk['0 to 10 km behind']))
    log('   The rating of a pair of compensation tracks is 574 kN/m (two tracks at 287 kN/m, Table 7.3).  The planned gap is the casing\'s planned movement, against the 100 mm gap.')
    json.dump(out, open(os.path.join(LOGS, 'partE2.json'), 'w'), indent=1)
    log.close()


PARTS.update(E2=part_e2)
PARTS = {k: PARTS[k] for k in ('A', 'B', 'C0', 'C1', 'C2', 'C3', 'C4', 'C5', 'D', 'E', 'E2', 'F', 'G', 'H')}     # the order in which they have to run

if __name__ == '__main__':
    main()
