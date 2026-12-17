#!/usr/bin/env python3
"""
Round 41: the LIM's thrust at speed.
Book: Orbital Ring Engineering, Volume I: Chapters 9, 11, 14 and 16 (a study; no default is changed, the book is not edited).
Run: python tools/round41_lim_thrust.py [part ...]
     parts: A1 A2 A3 A4 B1 B1W B2 B3 (default: all of these, in that order)
            TABLE (makes data/lim_plate_field_round41.json), RUN and RUNQ (the deployment runs, full and --quick, kept),
            RING (the ring runs, kept)
Environment: ORBITAL_RING_ALT_KM, ORBITAL_RING_CABLE, ORBITAL_RING_HW_KGM (the ring, through ring_altitude.py)

Brief: Vol_III/Claude_Code_instructions_round41_lim_thrust_at_speed_2026-12-15.md.
Report: docs/round41_lim_thrust_at_speed_2026-12.md.  Formulas: docs/round41_derivations_2026-12.md (W1 to W8).  Logs: runs/round41_logs/.

What is new here: a field calculation of the reaction plate in its own cross-section.  The plate is a strip 1.2 m wide and
0.2 m thick under a wave 200 m long, so the currents the wave drives run along the plate, one way on one half of its width
and back on the other, and each slice of the plate can be solved by itself in two dimensions: the slice is cut into
filaments, every filament has its resistance and its mutual inductance with every other (the field of long straight
currents), and the slice is carried through site after site at the cable's speed (FORMULA W2 to W4).  The repository's
field solver (magnetostatic_2d.py) is for steady fields and cannot do this.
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
import warnings

import numpy as np

LOGS = os.path.join(ROOT, 'runs', 'round41_logs')
os.makedirs(LOGS, exist_ok=True)
MU0 = 4e-7 * math.pi
V_FULL = 8846.9          # m/s, the cable past the casing when the ring is deployed (round 36)
DESIGN = dict(N_TURNS=165, MAX_SITE_POWER=12e6)      # the book's deployment (run_all.py, tools/round36_lim.py)


class Log:
    def __init__(self, name):
        self.path = os.path.join(LOGS, name)
        self.f = open(self.path, 'w', encoding='utf-8')
        self('%s   (tools/round41_lim_thrust.py, %s)' % (name, time.strftime('%Y-%m-%d %H:%M')))

    def __call__(self, s=''):
        print(s, flush=True)
        self.f.write(s + '\n')

    def close(self):
        self.f.close()


def jsave(obj, name):
    json.dump(obj, open(os.path.join(LOGS, name), 'w'), indent=1, default=float)


def jload(name):
    return json.load(open(os.path.join(LOGS, name)))


def config(design=True):
    """lim_config set to the book's deployment (165 turns, 12 MW a site), and its physics parameters."""
    import lim_config as cfg
    if design:
        cfg.configure(**DESIGN)
    return cfg, cfg.get_physics_params()


# ----------------------------------------------------------------------------------------------------------------------
# THE PLATE IN CROSS-SECTION (FORMULA W2): filaments along the plate, their resistances and mutual inductances
# ----------------------------------------------------------------------------------------------------------------------
class Plate:
    """A slice of the reaction plate, w wide (y) and d thick (z), of resistivity rho, in a field B(t) through its wide face.
    The currents run along the plate (x): +I at +y and -I at -y, so only the half y > 0 is kept.  Each filament pair obeys
        R_i I_i + sum_j M_ij dI_j/dt = y_i dB/dt
    with M_ij the mutual inductance, for each meter, of the pair i with the pair j (long straight currents).  The slice is
    taken apart into its own modes: each has a time constant tau_n and a weight g_n, and answers tau dq/dt + q = c dB/dt.
    The slice's magnetic moment for each meter is -2 sum c_n q_n, its heat 2 sum q_n^2 (W/m)."""

    def __init__(self, w, d, rho, ny=40, nz=6):
        self.w, self.d, self.rho = w, d, rho
        hy, hz = (w / 2) / ny, d / nz
        y = (np.arange(ny) + 0.5) * hy
        z = (np.arange(nz) + 0.5) * hz - d / 2
        Y, Z = np.meshgrid(y, z, indexing='ij')
        Y, Z = Y.ravel(), Z.ravel()
        a = hy * hz
        R = np.full(len(Y), rho / a)
        dy = Y[:, None] - Y[None, :]; sy = Y[:, None] + Y[None, :]; dz = Z[:, None] - Z[None, :]
        r1 = np.sqrt(dy ** 2 + dz ** 2)
        np.fill_diagonal(r1, 0.2235 * (hy + hz))                   # a filament's own geometric mean distance
        r2 = np.sqrt(sy ** 2 + dz ** 2)
        M = (MU0 / (2 * math.pi)) * np.log(r2 / r1)                 # the pair i with the pair j, for each meter
        S = M / np.sqrt(R[:, None] * R[None, :])
        lam, Q = np.linalg.eigh(0.5 * (S + S.T))
        self.tau = lam[::-1].copy()
        Q = Q[:, ::-1]
        self.c = Q.T @ (Y / np.sqrt(R))
        self.g = 2.0 * self.c ** 2                                 # the weights: they add up to d w^3 / (12 rho)
        self.g_sum = d * w ** 3 / (12.0 * rho)

    # ---- an endless wave: the steady answer
    def steady(self, B0, k, v_slip):
        """Thrust and heat for each meter of plate under an endless wave of amplitude B0 that slips past at v_slip."""
        ws = k * abs(v_slip)
        P = 0.5 * B0 ** 2 * float(np.sum(self.g * ws ** 2 / (1.0 + (ws * self.tau) ** 2)))
        return math.copysign(P / abs(v_slip), v_slip) if v_slip else 0.0, P

    # ---- the plate carried through the sites
    def _modes(self, t_fast):
        """The modes that matter: those slower than t_fast one by one, and all the faster ones lumped into one that
        follows the field at once (it keeps their share of the slow answer)."""
        slow = self.tau >= t_fast
        tau = self.tau[slow]; c = self.c[slow]
        g_fast = float(np.sum(self.g[~slow & (self.tau > 0)])) if np.any(~slow) else 0.0
        return tau, c, g_fast

    def run(self, B0, k, v, v_slip, l_act, spacing, ramp=2.0, in_step=True, n_phase=8, seed=1, isolated=False, d_theta=0.1, n_sites_min=3, jitter=0.0):
        """Slices of the plate carried at the speed v past sites l_act long every `spacing`, each with a wave of amplitude
        B0 that slips past the plate at v_slip (plus: the wave is the faster).  The wave's field comes up and goes down
        over `ramp` at each end of a site.  In each step the field at a slice changes in a straight line, and the modes'
        answer, the force and the heat over the step are then exact.  n_phase slices start at evenly spread places in the
        wave.  Returns the mean thrust and heat for each meter of plate (times `spacing` for a site), after the start has
        died out.  in_step False: every site's wave starts at a place of its own (drawn at random); jitter: every site's
        phase is off by a random amount of that size (rad, one standard deviation).  isolated: one site,
        the slices arrive with no current; the result is for each meter of the site's own length."""
        ws = k * v_slip
        if v_slip == 0:
            ws = 1e-9
        ramp = min(ramp, 0.25 * l_act)
        if l_act >= spacing and not isolated:                          # no gaps: an endless wave
            return self.steady(B0, k, v_slip)
        if v <= 0 or abs(ws) * l_act / v > 600.0:
            # the plate hardly moves while the wave slips past it many times: each slice gives the steady answer for the
            # field where it is (the square of the field's size, averaged along the track)
            f, h = self.steady(B0, k, v_slip)
            w2 = (l_act - 2 * ramp + 2 * ramp / 3.0) / (spacing if not isolated else l_act)
            return f * w2, h * w2
        t_r, t_on, t_off = ramp / v, (l_act - 2 * ramp) / v, (spacing - l_act) / v
        t_site = spacing / v
        T_slip = 2 * math.pi / max(abs(ws), 1e-12)
        tau, c, g_fast = self._modes(min(t_r, t_on, t_off) * 1e-3)
        n_start = int(math.ceil(8 * tau[0] / t_site)) + 1
        n_meas = max(n_sites_min, min(int(math.ceil(T_slip / t_site)), 64))      # with a slow slip the evenly spread slices sample the wave
        if not in_step or jitter:
            n_meas = max(n_meas, 400)
        n_meas = min(n_meas, 20000)
        if isolated:
            n_start, n_meas = 0, 1
        th0 = np.linspace(0.0, 2 * math.pi, n_phase, endpoint=False)
        rng = np.random.default_rng(seed)
        q = np.zeros((n_phase, len(tau)))
        Fsum = np.zeros(n_phase); Esum = np.zeros(n_phase)
        t = 0.0

        def step(q, h, B_a, B_b, dBx, measure):
            """One stretch of time h in which B goes straight from B_a to B_b at every slice, and the slice moves through
            a change dBx of the still wave (the force is the moment times that).  Exact for the modes."""
            if h <= 0:
                return q, 0.0, 0.0
            rate = (B_b - B_a) / h                                    # (n_phase,)
            qp = rate[:, None] * c[None, :]                           # where each mode is heading
            e = np.exp(-h / tau)[None, :]
            D = q - qp
            q_new = qp + D * e
            if measure:
                iq = qp * h + D * (tau[None, :] * (1.0 - e))           # integral of q over the step
                m_mean = (iq @ c) / h + 0.5 * g_fast * rate            # mean of sum c q, with the fast modes (which sit at c rate)
                F = -2.0 * m_mean * dBx
                E = 2.0 * np.sum(qp * qp * h + 2.0 * qp * D * tau[None, :] * (1.0 - e) + D * D * 0.5 * tau[None, :] * (1.0 - e * e), axis=1) + g_fast * rate ** 2 * h
                return q_new, F, E
            return q_new, 0.0, 0.0

        for site in range(n_start + n_meas):
            measure = site >= n_start
            off = rng.uniform(0, 2 * math.pi) if not in_step else (rng.normal(0.0, jitter) if jitter else 0.0)
            # ramp up
            for seg, T in (('up', t_r), ('on', t_on), ('down', t_r)):
                n_sub = max(1, int(math.ceil(abs(ws) * T / d_theta)))
                h = T / n_sub
                for j in range(n_sub):
                    ta, tb = t + j * h, t + (j + 1) * h
                    if seg == 'up':
                        Wa, Wb = j / n_sub, (j + 1) / n_sub
                    elif seg == 'on':
                        Wa, Wb = 1.0, 1.0
                    else:
                        Wa, Wb = 1.0 - j / n_sub, 1.0 - (j + 1) / n_sub
                    tha = th0 + off - ws * ta; thb = th0 + off - ws * tb; thm = 0.5 * (tha + thb)
                    Ba, Bb = B0 * Wa * np.cos(tha), B0 * Wb * np.cos(thb)
                    dBx = B0 * ((Wb - Wa) * np.cos(thm) - 0.5 * (Wa + Wb) * k * np.sin(thm) * v * h)
                    q, F, E = step(q, h, Ba, Bb, dBx, measure)
                    Fsum += F; Esum += E
                t += T
            # the stretch with no LIM
            T = t_off if not isolated else 12 * tau[0]
            z = np.zeros(n_phase)
            q, F, E = step(q, T, z, z, z, measure)
            Esum += E
            t += T
        dist = n_meas * (spacing if not isolated else l_act)
        return float(Fsum.mean() / dist), float(Esum.mean() * v / dist)


def model_loop(p, temp, v_slip):
    """The repository's own loop (lim_physics.calc_thrust_model1): resistance, inductance, time constant, and the thrust
    and heat for each meter of LIM for 1 T at the plate."""
    import lim_physics as phys
    rho = phys.calc_resistivity(temp, p['rho_293K'], p['alpha'], p['material'])
    L = phys.calc_loop_inductance(p['tau_p'], p['w_coil'])
    f_slip = abs(v_slip) / (2 * p['tau_p'])
    delta = phys.calc_skin_depth(f_slip, temp, p['rho_293K'], p['alpha'], p['material'], p['v_slip_min'])
    R = rho * p['tau_p'] / (min(p['t_plate'], delta) * p['w_coil'])
    emf = (4.0 / math.pi) * abs(v_slip) * 1.0 * p['w_coil']
    I = emf / math.hypot(R, 2 * math.pi * f_slip * L)
    P = I * I * R / p['tau_p']                       # W for each meter of LIM, 1 T
    return dict(rho=rho, L=L, R=R, tau=L / R, F=P / abs(v_slip), P=P)


# ----------------------------------------------------------------------------------------------------------------------
# THE TABLE THAT lim_physics.calc_thrust_model4 READS (FORMULA W5)
# ----------------------------------------------------------------------------------------------------------------------
REF_RHO = 7.5e-7         # ohm m, the plate the table is worked for: gamma-TiAl at 293 K (lim_config.RHO_gTI_293K)
RAMP = 2.0               # m, the length over which a LIM's field comes up and goes down at each end [ASSUMED, swept]
DATA = os.path.join(ROOT, 'data', 'lim_plate_field_round41.json')


def build_table(l_act, spacing=500.0, w=1.2, d=0.2, tau_p=100.0, ramp=RAMP, verbose=True):
    """Thrust and heat for each meter of plate and each T2 of the wave, sites in step, against the plate's speed past the
    casing and the slip speed, for a plate of REF_RHO.  A plate of another resistivity rho has the thrust of this table at
    (v, v_slip) x REF_RHO / rho, and rho / REF_RHO times the heat there (FORMULA W5)."""
    P = Plate(w, d, REF_RHO)
    k = math.pi / tau_p
    vv = np.concatenate([[0.0], np.geomspace(0.3, 6e5, 43)])
    vs = np.geomspace(0.5, 3e4, 33)
    F = np.zeros((len(vv), len(vs))); H = np.zeros_like(F)
    t0 = time.time()
    for i, v in enumerate(vv):
        for j, s in enumerate(vs):
            F[i, j], H[i, j] = P.run(1.0, k, v, s, l_act, spacing, ramp)
        if verbose:
            print('   table for %.0f m of %.0f m: speed %.3g m/s done (%.0f s)' % (l_act, spacing, v, time.time() - t0), flush=True)
    return dict(l_act=l_act, spacing=spacing, w=w, d=d, tau_p=tau_p, ramp=ramp, rho=REF_RHO, v=vv.tolist(), vs=vs.tolist(), F=F.tolist(), H=H.tolist())


def part_table():
    """Makes data/lim_plate_field_round41.json (kept in the repository as the record of round 41; retired in round 55, 2026-12-17: lim_physics no longer reads it)."""
    cfg, p = config()
    tabs = {}
    for l_act in (300.0, 350.0, 400.0, 500.0):
        tabs['%.0f' % l_act] = build_table(l_act, cfg.LIM_SPACING, p['w_plate'], p['t_plate'], p['tau_p'])
    json.dump(dict(note='tools/round41_lim_thrust.py part TABLE; docs/round41_derivations_2026-12.md W5', tables=tabs), open(DATA, 'w'))
    print('wrote', DATA)


# ----------------------------------------------------------------------------------------------------------------------
# The design point and the plates
# ----------------------------------------------------------------------------------------------------------------------
I_END = 104.8            # A, the coil's current at the end of the deployment, where 100 kV binds (the design run, round 39)
SLIP_END = 36.7          # m/s, the slip the design run ends at
T_END = 250.0            # K, the plate's temperature taken at the end (as round 39)
R39 = {10.0: 0.851, 30.0: 0.827, 100.0: 0.615, 300.0: 0.435, 1000.0: 0.575, 3000.0: 0.594, 8846.9: 0.600}      # round 39's loop, thrust against the model (its log, SIM there)


def rho_of(cfg, material, temp):
    import lim_physics as phys
    m = cfg.get_material_properties(material)
    return phys.calc_resistivity(temp, m['rho_293K'], m['alpha'], material)


def b0_of(p, amps):
    import lim_physics as phys
    return phys.calc_b_field_at_plate(amps, p['n_turns'], p['w_coil'], p['gap'])


def split(F, H, v, v_slip):
    """A site's net force as what the wave does inside it and what its two ends do (FORMULA W4): the heat is
    (inside) x slip speed - (ends) x plate speed."""
    f_in = (H + F * v) / (v + v_slip)
    return f_in, F - f_in


# ----------------------------------------------------------------------------------------------------------------------
# PART A1: the field calculation
# ----------------------------------------------------------------------------------------------------------------------
def part_a1():
    import lim_physics as phys
    log = Log('partA1_field_calculation.txt')
    cfg, p = config()
    k = math.pi / p['tau_p']
    sp, la = cfg.LIM_SPACING, p['l_active']
    B0 = b0_of(p, I_END)
    rho = rho_of(cfg, 'gamma_titanium', T_END)
    F_model = phys.calc_thrust_model1(SLIP_END / (2 * p['tau_p']), (V_FULL + SLIP_END) / (2 * p['tau_p']), I_END, T_END, p)
    log('Part A1.  A field calculation of the reaction plate at speed (FORMULA W2 to W4).')
    log('The design: %d turns, pole pitch %.0f m, a LIM %.0f m long every %.0f m, coil %.1f m wide, gap %.0f mm; the plate %.1f m wide and %.0f mm thick, %s,' % (
        p['n_turns'], p['tau_p'], la, sp, p['w_coil'], p['gap'] * 1e3, p['w_plate'], p['t_plate'] * 1e3, p['material']))
    log('%.2e ohm m at %.0f K.  At the end of the deployment: %.1f A in the coil (100 kV), %.5f T at the plate (the model\'s own figure), slip %.1f m/s, plate past casing %.1f m/s.' % (
        rho, T_END, I_END, B0, SLIP_END, V_FULL))
    log('The model (lim_physics.calc_thrust_model1) gives %.1f N for a LIM there, and %.1f kW of heat in its plate (thrust x slip).' % (F_model, F_model * SLIP_END / 1e3))
    log()
    log('1. THE PLATE IN CROSS-SECTION.  The wave is 200 m long and the plate 1.2 m wide, so the currents run along the plate, one way on one half of its width and')
    log('   back on the other.  A slice is cut into filaments (%d across the half width, %d through the thickness), each with its resistance and its mutual inductance' % (40, 6))
    log('   with every other.  The slice has its own modes: each answers a change of the field and dies away in its own time.')
    P = Plate(p['w_plate'], p['t_plate'], rho)
    P2 = Plate(p['w_coil'], p['t_plate'], rho)
    Pc = Plate(p['w_plate'], p['t_plate'], rho, 60, 8)
    log('   %-34s %s' % ('time of each mode, ms', '  '.join('%.1f' % (1e3 * x) for x in P.tau[:6])))
    log('   %-34s %s' % ('its share of the slow answer', '  '.join('%.3f' % (x / P.g_sum) for x in P.g[:6])))
    log('   A finer cut (60 by 8) gives %.1f ms for the first.  With the plate as wide as the coil (%.1f m): %.1f ms.' % (1e3 * Pc.tau[0], p['w_coil'], 1e3 * P2.tau[0]))
    thin = Plate(p['w_plate'], 0.003, rho, 200, 1)
    kk = thin.tau > 1e-12
    log('   Two checks of the cut.  Slow: the shares add up to d w^3 / (12 rho) = %.5g; the cut gives %.5g.  Fast and thin (a plate 3 mm thick): the answer to a sudden' % (P.g_sum, P.g.sum()))
    log('   field has to be that of a flat plate that lets no flux through, pi w^2 / (4 mu0) = %.4g; the cut gives %.4g.' % (math.pi * p['w_plate'] ** 2 / (4 * MU0), float((thin.g[kk] / thin.tau[kk]).sum())))
    m = model_loop(p, T_END, SLIP_END)
    log()
    log('2. THE MODEL\'S LOOP AGAINST THE PLATE.  The model takes one loop of the plate for each pole pitch: resistance %.3g ohm, inductance %.3g H, so its currents' % (m['R'], m['L']))
    log('   take %.2f s to settle or to die.  The plate\'s own time is %.1f ms: %.0f times shorter.  The model\'s resistance is rho x (pole pitch) / (thickness x width),' % (m['tau'], 1e3 * P.tau[0], m['tau'] / P.tau[0]))
    log('   which is one bar the whole width of the plate.  A loop has to go out on one half of the width and come back on the other: two bars of half the width,')
    log('   four times that resistance.  Its inductance is (mu0 pitch / pi) ln(pitch / width), which takes the two bars to be a pole pitch apart; they are half a')
    log('   plate width apart.  And its loop is as wide as the coil (%.1f m) where the plate is %.1f m.' % (p['w_coil'], p['w_plate']))
    log()
    log('3. AN ENDLESS WAVE (no gaps between LIMs): thrust of %.0f m of LIM at %.1f A, N, and the heat in the plate, kW.' % (la, I_END))
    log('   %10s | %18s | %24s | %24s' % ('slip m/s', 'the model', 'plate %.1f m (as built)' % p['w_plate'], 'plate %.1f m (the model\'s width)' % p['w_coil']))
    rows3 = []
    for vs in (5.0, 10.0, 20.0, SLIP_END, 60.0, 100.0, 200.0, 400.0, 700.0, 1000.0, 2000.0):
        mm = model_loop(p, T_END, vs)
        f1, h1 = P.steady(B0, k, vs); f2, h2 = P2.steady(B0, k, vs)
        rows3.append(dict(vs=vs, model=mm['F'] * B0 ** 2 * la, f12=f1 * la, h12=h1 * la, f20=f2 * la))
        log('   %10.1f | %9.1f %8.1f | %9.1f %8.1f %5.2f | %9.1f %8.1f %5.2f' % (vs, mm['F'] * B0 ** 2 * la, mm['P'] * B0 ** 2 * la / 1e3, f1 * la, h1 * la / 1e3, f1 / (mm['F'] * B0 ** 2),
                                                                         f2 * la, h2 * la / 1e3, f2 / (mm['F'] * B0 ** 2)))
    v_best = 1.0 / (k * P.tau[0])
    log('   (the third figure in a column is the thrust against the model\'s.)  The plate as built gives the most thrust near a slip of 1 / (k x %.1f ms) = %.0f m/s.' % (1e3 * P.tau[0], v_best))
    log('   At small slip the plate\'s thrust is sigma d w^3 k^2 v_slip B^2 / 24 for each meter, the loss of a strip in a changing field; the model has %.1f times that' % (rows3[0]['model'] / rows3[0]['f20']))
    log('   for its own width.')
    log()
    log('4. THE LIMS AS BUILT (%.0f m of every %.0f m), the sites\' waves in step: net thrust of a LIM, N, and in brackets the heat in its plate, kW, at %.1f A.' % (la, sp, I_END))
    slips = (20.0, SLIP_END, 100.0, 200.0, 400.0, 700.0, 1000.0)
    speeds = (10.0, 30.0, 100.0, 300.0, 1000.0, 3000.0, V_FULL)
    log('   %14s | ' % 'plate past casing' + ' '.join('%17s' % ('slip %.1f' % s) for s in slips))
    grid = {}
    for v in speeds:
        row = []
        for s in slips:
            f, h = P.run(B0, k, v, s, la, sp)
            grid['%g|%g' % (v, s)] = (f * sp, h * sp)
            row.append('%8.1f (%6.1f)' % (f * sp, h * sp / 1e3))
        log('   %12.1f m/s | ' % v + ' '.join('%17s' % x for x in row))
    log('   The model: %.1f N and %.1f kW at the slip of %.1f m/s, whatever the plate\'s speed.' % (F_model, F_model * SLIP_END / 1e3, SLIP_END))
    log()
    log('   What the wave does inside a site and what the site\'s two ends do, at the slip of %.1f m/s (N for a LIM at %.1f A):' % (SLIP_END, I_END))
    log('   %14s | %12s %12s %12s | %14s' % ('plate past casing', 'inside', 'the ends', 'net', 'against model'))
    parts = {}
    for v in speeds:
        F, H = grid['%g|%g' % (v, SLIP_END)]
        fi, fe = split(F, H, v, SLIP_END)
        parts[v] = (fi, fe, F)
        log('   %12.1f m/s | %12.1f %12.1f %12.1f | %14.3f' % (v, fi, fe, F, F / F_model))
    log('   The ends are the eddy brake of a plate that runs in and out of a field: currents start when a slice enters a site and when it leaves, and they drag.')
    log('   That drag does not depend on the slip.  The wave\'s push goes with the slip.  At the design\'s slip the drag is the larger from about 30 m/s up.')
    f_s, h_s = P.run(B0, k, V_FULL, SLIP_END, la, sp, in_step=False)
    log('   Sites not in step, at %.0f m/s: net %.1f N, heat %.1f kW.' % (V_FULL, f_s * sp, h_s * sp / 1e3))
    log()
    log('5. HOW LONG THE FIELD TAKES TO COME UP AT A SITE\'S END [ASSUMED %.0f m]: net thrust at %.0f m/s and the design slip with 0.5, 2, 5 and 20 m: %s N.' % (
        RAMP, V_FULL, ', '.join('%.1f' % (P.run(B0, k, V_FULL, SLIP_END, la, sp, ramp=r_)[0] * sp) for r_ in (0.5, 2.0, 5.0, 20.0))))
    log('   The same at 30 m/s: %s N.  At speed the ends are sudden for the plate whatever their length; at low speed a longer end drags less.' % (
        ', '.join('%.1f' % (P.run(B0, k, 30.0, SLIP_END, la, sp, ramp=r_)[0] * sp) for r_ in (0.5, 2.0, 5.0, 20.0))))
    log()
    log('6. A PLATE OF ALUMINIUM OF THE SAME SIZE (%.2e ohm m at %.0f K).' % (rho_of(cfg, 'aluminum', T_END), T_END))
    Pa = Plate(p['w_plate'], p['t_plate'], rho_of(cfg, 'aluminum', T_END))
    log('   Its first mode lasts %.2f s, the model\'s loop %.2f s.  Endless wave at %.1f m/s: %.1f N for %.0f m of LIM (the model: %.1f N).' % (Pa.tau[0], m['tau'], SLIP_END, Pa.steady(B0, k, SLIP_END)[0] * la, la, F_model))
    log('   %14s | ' % 'plate past casing' + ' '.join('%17s' % ('slip %.1f' % s) for s in (10.0, 20.0, 30.0, SLIP_END, 60.0, 100.0, 200.0)))
    al = {}
    for v in speeds:
        row = []
        for s in (10.0, 20.0, 30.0, SLIP_END, 60.0, 100.0, 200.0):
            f, h = Pa.run(B0, k, v, s, la, sp)
            al['%g|%g' % (v, s)] = (f * sp, h * sp)
            row.append('%8.1f (%6.1f)' % (f * sp, h * sp / 1e3))
        log('   %12.1f m/s | ' % v + ' '.join('%17s' % x for x in row))
    F, H = al['%g|%g' % (V_FULL, SLIP_END)]
    fi, fe = split(F, H, V_FULL, SLIP_END)
    fa_s, ha_s = Pa.run(B0, k, V_FULL, SLIP_END, la, sp, in_step=False)
    log('   At %.0f m/s and %.1f m/s of slip: inside %.1f N, the ends %.1f N, net %.1f N, %.3f of the model\'s; heat %.1f kW, %.1f times the model\'s.' % (V_FULL, SLIP_END, fi, fe, F, F / F_model, H / 1e3, H / (F_model * SLIP_END)))
    log('   Sites not in step: net %.1f N, heat %.1f kW.' % (fa_s * sp, ha_s * sp / 1e3))
    log('   So round 39\'s 0.60 is what a plate does whose currents outlast the %.0f ms from one site to the next.  Aluminium is such a plate.  The plate as built is not.' % (1e3 * sp / V_FULL))
    log()
    log('7. WHAT THIS CALCULATION LEAVES OUT.  The field at the plate is the model\'s own figure, even across the plate\'s width, a clean wave inside each site')
    log('   (a winding of three pole pitches also makes a field that does not travel; not in).  The ends of a site in three dimensions (a few meters of 300).')
    log('   The cable beside the plate and anything else that conducts.  The plate\'s temperature along its width.  The repository\'s field solver is for steady')
    log('   fields and was not used.')
    jsave(dict(tau=P.tau[:8].tolist(), share=(P.g[:8] / P.g_sum).tolist(), tau_wide=P2.tau[0], tau_model=m['tau'], F_model=F_model, B0=B0, rho=rho, endless=rows3, grid=grid, parts=parts,
               not_in_step=(f_s * sp, h_s * sp), al=al, al_tau=Pa.tau[0], al_not_in_step=(fa_s * sp, ha_s * sp), v_best=v_best), 'partA1.json')
    log.close()


# ----------------------------------------------------------------------------------------------------------------------
# PART A2: Duncan's model of the end effect
# ----------------------------------------------------------------------------------------------------------------------
def duncan(tau, v, v_slip, k, l_act):
    """Duncan's equivalent circuit carried over to one mode of the plate with the time `tau` (FORMULA W6): Q, the share of
    the settled secondary current that an isolated stator reaches (1 - f(Q)), and the entry and exit loss as a drag,
    in units of the thrust the settled current would give."""
    Q = (l_act / v) / tau
    f = (1.0 - math.exp(-Q)) / Q
    ws = k * v_slip
    drag = (1.0 - math.exp(-Q)) * (1.0 + (ws * tau) ** 2) / (k * ws * tau * l_act)
    return Q, 1.0 - f, drag


def part_a2():
    import lim_physics as phys
    log = Log('partA2_end_effect_literature.txt')
    cfg, p = config()
    k = math.pi / p['tau_p']
    sp, la = cfg.LIM_SPACING, p['l_active']
    B0 = b0_of(p, I_END)
    P = Plate(p['w_plate'], p['t_plate'], rho_of(cfg, 'gamma_titanium', T_END))
    Pa = Plate(p['w_plate'], p['t_plate'], rho_of(cfg, 'aluminum', T_END))
    m = model_loop(p, T_END, SLIP_END)
    F_model = phys.calc_thrust_model1(SLIP_END / (2 * p['tau_p']), (V_FULL + SLIP_END) / (2 * p['tau_p']), I_END, T_END, p)
    log('Part A2.  The end effect of a short stator in the literature, against round 39\'s loop and the field calculation.')
    log()
    log('DUNCAN\'S MODEL (J. Duncan, IEE Proceedings B 130(1), 1983, 51-57), as papers that restate it give it [the paper itself was not read]:')
    log('   Q = (stator length / speed) / (secondary time constant).  The secondary\'s current builds up along the stator as 1 - exp(-t / T), so over the stator it')
    log('   is 1 - f(Q) of its settled value on the mean, with f(Q) = (1 - exp(-Q)) / Q: the magnetizing inductance is cut to L_m (1 - f(Q)).  The currents that')
    log('   start at the entry and at the exit are lost as heat, I_m^2 R_2 f(Q).  It is one stator by itself: the secondary arrives with no current.')
    log('   Carried over to the plate (FORMULA W6): one mode of the plate with its time is Duncan\'s secondary, and the calculation of Part A1 with one mode and one')
    log('   site gives his two terms exactly.  So Duncan\'s model is Part A1 with one mode, one site, and nothing remembered from the site before.')
    log()
    log('THRUST FOR THE SAME CURRENT, AGAINST THE MODEL\'S STEADY FORMULA (%.1f N for a LIM at %.1f A and %.1f m/s of slip):' % (F_model, I_END, SLIP_END))
    log('   %10s | %30s | %30s | %10s | %30s | %22s' % ('plate past', 'Duncan, the model\'s loop', 'Duncan, the plate\'s first mode', 'round 39\'s', 'field calculation, plate as built', 'field, aluminium plate'))
    log('   %10s | %30s | %30s | %10s | %30s | %22s' % ('casing m/s', 'Q    builds to   net', 'Q    builds to   net', 'loop', 'one site alone   sites in step', 'sites in step'))
    rows = []
    for v in (10.0, 100.0, 1000.0, V_FULL):
        Q1, b1, d1 = duncan(m['tau'], v, SLIP_END, k, la)
        # the model's loop as Duncan's secondary: the settled thrust is the model's; the entry and exit loss as a share of it
        n1 = b1 - d1
        g1 = P.g[0] / P.g_sum
        Q2, b2, d2 = duncan(P.tau[0], v, SLIP_END, k, la)
        st = P.steady(B0, k, SLIP_END)[0] * la
        n2 = (b2 - d2) * g1 * st / F_model
        fi, hi = P.run(B0, k, v, SLIP_END, la, sp, isolated=True)
        fs, hs = P.run(B0, k, v, SLIP_END, la, sp)
        fa, ha = Pa.run(B0, k, v, SLIP_END, la, sp)
        rows.append(dict(v=v, Q1=Q1, b1=b1, n1=n1, Q2=Q2, b2=b2, n2=n2, r39=R39[v], iso=fi * la / F_model, per=fs * sp / F_model, al=fa * sp / F_model))
        log('   %10.1f | %8.3g %9.3f %9.3f | %8.3g %9.3f %9.3f | %10.3f | %14.3f %14.3f | %22.3f' % (v, Q1, b1, n1, Q2, b2, n2, R39[v], fi * la / F_model, fs * sp / F_model, fa * sp / F_model))
    log('   "builds to": 1 - f(Q).  "net": that less the entry and exit loss taken as a drag (their heat over the plate\'s speed), as a share of the model\'s thrust.')
    log('   For the plate\'s first mode the settled thrust is the plate\'s own (Part A1), which is %.2f of the model\'s at this slip.' % (P.g[0] / P.g_sum * P.steady(B0, k, SLIP_END)[0] * la / F_model))
    log()
    log('WHAT THE COMPARISON SAYS.')
    log('   With the model\'s own loop (%.2f s), Duncan\'s single stator hardly builds any current at speed: Q = %.3f at %.0f m/s.  Round 39\'s 0.60 is not that: it is what' % (m['tau'], rows[-1]['Q1'], V_FULL))
    log('   many stators in step do to a slow loop, which Duncan\'s single stator does not cover.  With the plate\'s real time (%.1f ms) Q is %.2f at %.0f m/s: the current' % (1e3 * P.tau[0], rows[-1]['Q2'], V_FULL))
    log('   builds to %.2f, and the entry and exit loss is larger than the thrust, as the field calculation finds.' % rows[-1]['b2'])
    log('   The field treatments (Yamamura 1972; Poloujadoff 1980; Boldea and Nasar) describe the same thing as a wave that starts at the entry end and travels with')
    log('   the secondary; papers that quote Yamamura say that in high-speed motors "thrust, power factor and efficiency are reduced to a large extent in the low-slip')
    log('   region" [Amiri and Mendrela 2012].  This LIM runs at a slip of 0.4 %.  [The books were not read.]')
    log('   Two stators in a row: Zhang and others (Scientific Reports 14, 26760, 2024) find the front motor almost unaffected and the rear one strongly affected, its')
    log('   thrust set by the spacing and by how the two windings are phased.  No treatment of a long row of stators in step was found.')
    jsave(dict(rows=rows), 'partA2.json')
    log.close()


# ----------------------------------------------------------------------------------------------------------------------
# PART A3: what the steady formula takes for granted, and whether 0.60 is the share of the ring under a LIM
# ----------------------------------------------------------------------------------------------------------------------
def part_a3():
    import lim_physics as phys
    log = Log('partA3_what_the_formula_assumes.txt')
    cfg, p = config()
    k = math.pi / p['tau_p']
    sp, la = cfg.LIM_SPACING, p['l_active']
    B0 = b0_of(p, I_END)
    rho = rho_of(cfg, 'gamma_titanium', T_END)
    P = Plate(p['w_plate'], p['t_plate'], rho)
    m = model_loop(p, T_END, SLIP_END)
    t_on, t_off = la / V_FULL, (sp - la) / V_FULL
    log('Part A3.  What the model\'s steady formula takes for granted.')
    log()
    log('At %.0f m/s a piece of plate is under a LIM for %.1f ms and between two LIMs for %.1f ms.' % (V_FULL, 1e3 * t_on, 1e3 * t_off))
    log('1. THAT THE CURRENTS HAVE SETTLED UNDER EACH LIM.  By the model\'s own loop they take %.2f s, %.0f times the time under a LIM (round 39\'s "factor of 26").' % (m['tau'], m['tau'] / t_on))
    log('   By the plate\'s cross-section they take %.1f ms, %.1f times the time under a LIM.  Neither is settled; they are unsettled in different ways.' % (1e3 * P.tau[0], P.tau[0] / t_on))
    log('2. THAT THE LOOP\'S RESISTANCE AND INDUCTANCE ARE THE PLATE\'S.  They are not (Part A1): the model\'s loop is %.0f times too slow, and at small slip its thrust is' % (m['tau'] / P.tau[0]))
    f_lo = P.steady(B0, k, 5.0)[0]; m_lo = model_loop(p, T_END, 5.0)['F'] * B0 ** 2
    log('   %.0f times the plate\'s (%.1f times for a plate as wide as the coil).' % (m_lo / f_lo, m_lo / Plate(p['w_coil'], p['t_plate'], rho).steady(B0, k, 5.0)[0]))
    log('3. THAT A LIM HAS NO ENDS.  The formula has the push of the wave and nothing for the plate running into and out of each LIM\'s field.')
    log()
    log('IS 0.60 SIMPLY THE SHARE OF THE RING THAT IS UNDER A LIM?  Yes, for a plate whose currents outlast the gap between two LIMs, and only for such a plate.')
    log('   The plate then answers the mean of what it sees, which is the wave at %.0f / %.0f of its size, and it is pushed only while it is under a LIM, %.0f / %.0f of' % (la, sp, la, sp))
    log('   the time: (%.1f)^2 of an endless wave\'s thrust for each meter of ring, where the formula counts %.1f.  The ratio is %.2f, the share.' % (la / sp, la / sp, la / sp))
    log('   The same plate with its currents made to last longer (the resistivity divided), sites in step, at %.0f m/s; the slip is set where each plate pushes most:' % V_FULL)
    log('   %12s %12s %14s | %14s %14s %12s' % ('resistivity', 'first mode', 'slip m/s', 'net / endless', 'inside / endl.', 'ends / endl.'))
    rows = []
    for div in (1.0, 3.0, 10.0, 30.0, 100.0, 300.0):
        Pd = Plate(p['w_plate'], p['t_plate'], rho / div)
        vs = 1.0 / (k * Pd.tau[0])
        f, h = Pd.run(B0, k, V_FULL, vs, la, sp)
        fe = Pd.steady(B0, k, vs)[0] * la
        fi, fend = split(f * sp, h * sp, V_FULL, vs)
        rows.append(dict(div=div, tau=Pd.tau[0], vs=vs, net=f * sp / fe, inside=fi / fe, ends=fend / fe))
        log('   %10.0f x %9.1f ms %14.1f | %14.3f %14.3f %12.3f' % (1.0 / div if div == 1 else div, 1e3 * Pd.tau[0], vs, f * sp / fe, fi / fe, fend / fe))
    log('   ("endless": the thrust of %.0f m of an endless wave at the same slip, which is what a steady formula would give.  Resistivity "30 x" means 30 times lower.)' % la)
    log('   As the currents last longer the net goes to %.2f (a little less here, for the %.0f m at each end of a LIM where the field comes up) and the ends\' drag' % (la / sp, RAMP))
    log('   goes away.  For the plate as built, at the design\'s slip, it is the ends that decide (Part A1).')
    jsave(dict(rows=rows, t_on=t_on, t_off=t_off, tau_model=m['tau'], tau_plate=P.tau[0]), 'partA3.json')
    log.close()


# ----------------------------------------------------------------------------------------------------------------------
# PART A4: sites in step
# ----------------------------------------------------------------------------------------------------------------------
def part_a4():
    log = Log('partA4_sites_in_step.txt')
    cfg, p = config()
    k = math.pi / p['tau_p']
    sp, la = cfg.LIM_SPACING, p['l_active']
    B0 = b0_of(p, I_END)
    f_sup = (V_FULL + SLIP_END) / (2 * p['tau_p'])
    log('Part A4.  "Sites in step": what it asks.')
    log()
    log('WHAT IT MEANS.  Each site\'s wave is a piece of one wave that runs around the whole ring: at the place x and the time t its phase is k x - omega t, with the')
    log('same omega at every site and no jump from one site to the next.  A site is %.0f m on from the one before, which is %.1f pole pitches, so its coils run' % (sp, sp / p['tau_p']))
    log('%.0f degrees from its neighbour\'s (%s).  The ring has %d sites, %.0f wave lengths: a whole number, so the wave closes on itself.' % (
        (360.0 * sp / (2 * p['tau_p'])) % 360.0, 'the opposite sign' if abs(((sp / p['tau_p']) % 2) - 1.0) < 1e-9 else 'not a simple sign', cfg.LIM_SITES, cfg.LIM_SITES * sp / (2 * p['tau_p'])))
    log('At %.1f Hz one radian of phase is %.1f ms of timing, or %.1f m of where a site stands.  So it asks for one frequency for the whole ring, a clock' % (f_sup, 1e3 / (2 * math.pi * f_sup), 1.0 / k))
    log('good to a millisecond, and sites placed to a few meters.  None of that is hard.  It does have to be done: sites that each set their own wave do not push.')
    log()
    log('HOW MUCH IT MATTERS (FORMULA W4, at %.0f m/s and %.1f A): net thrust of a LIM, N, and heat in its plate, kW, when every site\'s phase is off by a random amount.' % (V_FULL, I_END))
    out = {}
    for name, mat, vs in (('the plate as built, slip %.1f m/s' % SLIP_END, 'gamma_titanium', SLIP_END), ('the plate as built, slip 400 m/s', 'gamma_titanium', 400.0), ('an aluminium plate, slip %.1f m/s' % SLIP_END, 'aluminum', SLIP_END)):
        P = Plate(p['w_plate'], p['t_plate'], rho_of(cfg, mat, T_END))
        row = []
        for sig in (0.0, 0.1, 0.3, 1.0, None):
            f, h = P.run(B0, k, V_FULL, vs, la, sp, jitter=sig) if sig is not None else P.run(B0, k, V_FULL, vs, la, sp, in_step=False)
            row.append((f * sp, h * sp))
        out[name] = row
        log('   %-36s in step %7.1f (%6.1f) | 0.1 rad %7.1f (%6.1f) | 0.3 rad %7.1f (%6.1f) | 1 rad %7.1f (%6.1f) | any phase %7.1f (%6.1f)' % (
            name, *[x for r_ in row for x in (r_[0], r_[1] / 1e3)]))
    log('   Both plates need the sites in step.  Out of step neither pushes at all, and the plate takes more heat.  A phase that is right to 0.1 rad costs 1 %,')
    log('   and one that is right to 0.3 rad costs 8 to 10 %.')
    log()
    log('DOES THE BOOK\'S CONTROL DO IT?  Chapter 9 says a LIM stator "gets continuous three-phase AC at a frequency set by the speed of the cable past the casing",')
    log('and that the controller "holds each LIM inside four limits".  It says the LSM\'s phase "must also be locked to the position of the sled", which sets the LIM')
    log('apart as a motor that needs no phase.  Nothing in Chapters 9, 11, 14 or 16 says the sites share a clock or a phase.  So as described, each site is on its own.')
    jsave(out, 'partA4.json')
    log.close()


# ----------------------------------------------------------------------------------------------------------------------
# PART B1: the deployment with the new settings (SIM: lim_simulation.py, the design run of run_all.py)
# ----------------------------------------------------------------------------------------------------------------------
RETIRED = ("round 41's version of thrust model 4 is retired (round 55, 2026-12-17): --model=4 is now the field calculation with the coils as they are wound.  "
           "To make round 41's model 4 runs again, check out commit aea9f7b.")


def deploy(tag, model=1, extra='', timeout=3000, quick=False):
    """One run of the book's deployment (run_all.LIM_DESIGN: 165 turns, 12 MW a site, the rising radius, the slip rule
    'optimal') with other settings: `extra` goes into lim_config.configure(...), `model` is the thrust model.  quick: the
    tool's own --quick (larger time steps), kept in a folder of its own.  Kept."""
    import subprocess
    out = os.path.join(LOGS, 'deploy_' + tag + ('_quick' if quick else ''))
    sj = os.path.join(out, 'rising_radius_summary.json')
    if not os.path.exists(sj) and not os.path.exists(os.path.join(out, 'timed_out.json')):
        if model == 4:
            raise SystemExit(RETIRED)
        os.makedirs(out, exist_ok=True)
        import run_all
        code = run_all.LIM_DESIGN
        if extra:
            if 'N_TURNS=' in extra:
                code = code.replace('N_TURNS=165, ', '', 1)
            code = code.replace("c.configure(", "c.configure(%s, " % extra, 1)
        if model != 1 or quick:
            code = code.replace("'--rising-radius']", "'--rising-radius', '--model=%d'%s]" % (model, ", '--quick'" if quick else ''))
        env = dict(os.environ, ORBITAL_RING_OUT=out, ORBITAL_RING_SLIP_RULE='optimal', MPLBACKEND='Agg', PYTHONUTF8='1')
        t0 = time.time()
        try:
            with open(os.path.join(out, 'console.txt'), 'w', encoding='utf-8') as f:
                subprocess.run([sys.executable, '-c', code], env=env, stdout=f, stderr=subprocess.STDOUT, cwd=ROOT, timeout=timeout)
        except subprocess.TimeoutExpired:
            json.dump(dict(timeout=timeout), open(os.path.join(out, 'timed_out.json'), 'w'))
        print('   deployment %s: %.0f s' % (tag, time.time() - t0), flush=True)
    if os.path.exists(sj):
        return json.load(open(sj))
    return None


DEPLOYS = (
    # tag, what it is, thrust model, settings
    ('model1', 'the book\'s design run', 1, ''),
    ('model1_after', 'the same again after this round\'s changes to the model (a check)', 1, ''),
    ('r39', 'the model with round 39\'s figures: thrust x 0.60, plate heat 1.84 x thrust x slip', 1, 'THRUST_EFFICIENCY=0.60, PLATE_HEAT_FACTOR=1.84'),
    ('field_tial', 'field calculation, the plate as built', 4, ''),
    ('field_tial_slip1000', 'field calculation, the plate as built, slip up to 1,000 m/s', 4, 'V_SLIP_MAX=1000.0'),
    ('field_al', 'field calculation, an aluminium plate of the same size', 4, "PLATE_MATERIAL='aluminum'"),
    ('field_al_400', 'the same, LIMs 400 m long', 4, "PLATE_MATERIAL='aluminum', PITCH_COUNT=4"),
    ('field_al_500', 'the same, LIMs 500 m long (no gaps)', 4, "PLATE_MATERIAL='aluminum', PITCH_COUNT=5"),
    ('field_al_n140', 'aluminium plate, 140 turns', 4, "PLATE_MATERIAL='aluminum', N_TURNS=140"),
)


def one_deploy(args):
    tag, name, model, extra, quick = args
    return tag, deploy(tag, model, extra, timeout=1500 if quick else 3000, quick=quick)


def part_run(sel=None, quick=False):
    """Runs the deployments (two at a time).  The table for a plate of another thickness is made first if it is asked for."""
    from multiprocessing import Pool
    sfx = '_quick' if quick else ''
    todo = [d + (quick,) for d in DEPLOYS if (sel is None or d[0] in sel) and d[0] != 'model1_after' and not os.path.exists(os.path.join(LOGS, 'deploy_' + d[0] + sfx, 'rising_radius_summary.json'))
            and not os.path.exists(os.path.join(LOGS, 'deploy_' + d[0] + sfx, 'timed_out.json'))]
    if not quick:
        todo += [d + (False,) for d in DEPLOYS if d[0] == 'model1_after' and not os.path.exists(os.path.join(LOGS, 'deploy_model1_after', 'rising_radius_summary.json'))]
    print('%d deployment runs to make' % len(todo), flush=True)
    with Pool(int(os.environ.get('R41_NPROC', '2'))) as pool:
        for tag, J in pool.imap_unordered(one_deploy, todo):
            print('   %s: %s' % (tag, 'did not finish' if J is None else '%.1f days' % J['t_end_days']), flush=True)


def quadrature(model, extra_conf=None, s_max=None):
    """The deployment's length by a sum over the cable's speed (FORMULA W8): how fast the speed past the casing grows for
    each newton of the LIMs is read from the book's design run, day by day; the thrust is the most the LIM gives with its
    current inside the tape's limit and the coil's 100 kV, at the best slip the controller may use.  The site's power cap
    and the plate's temperature are NOT applied, so this is a least time."""
    if model == 4:
        raise SystemExit(RETIRED)
    import csv
    import lim_physics as phys
    import lim_config as cfg
    cfg.configure(**dict(DESIGN, **(extra_conf or {})))
    p = cfg.get_physics_params()
    rows = list(csv.DictReader(open(os.path.join(LOGS, 'deploy_model1', 'rising_radius_daily.csv'))))
    day = np.array([float(r_['day']) for r_ in rows]); vr = np.array([float(r_['v_rel_m_s']) for r_ in rows]); F = np.array([float(r_['lim_thrust_total_MN']) for r_ in rows]) * 1e6
    dv = np.gradient(vr, day * 86400.0)
    ok = (F > 0) & (vr > 1.0)
    K = dv[ok] / F[ok]; vk = vr[ok]                       # (m/s2) for each newton of all the LIMs together
    n_lim = cfg.LIM_SITES * cfg.LIMS_PER_SITE
    s_max = cfg.V_SLIP_MAX if s_max is None else s_max
    slips = np.concatenate([np.arange(5.0, 60.0, 5.0), np.arange(60.0, min(s_max, 200.0) + 1, 20.0), np.arange(250.0, s_max + 1, 50.0)])
    vg = np.geomspace(2.0, vr[-1], 80)
    Fg = np.zeros_like(vg)
    for i, v in enumerate(vg):
        best = 0.0
        for s_ in slips:
            f_sup = (v + s_) / (2 * p['tau_p'])
            amps = cfg.I_TARGET
            volts = phys.calc_coil_voltage(amps, f_sup, phys.calc_b_field_in_coil(amps, cfg.N_TURNS, cfg.W_COIL), cfg.A_COIL, cfg.N_TURNS)
            if volts > cfg.VOLTS_MAX:
                lo, hi = 0.0, cfg.I_TARGET                 # the current that puts the coil at its voltage limit, by halving
                for _ in range(40):
                    mid = 0.5 * (lo + hi)
                    if phys.calc_coil_voltage(mid, f_sup, phys.calc_b_field_in_coil(mid, cfg.N_TURNS, cfg.W_COIL), cfg.A_COIL, cfg.N_TURNS) > cfg.VOLTS_MAX:
                        hi = mid
                    else:
                        lo = mid
                amps = lo
            best = max(best, phys.calc_thrust(s_ / (2 * p['tau_p']), f_sup, amps, 300.0, p, model))
        Fg[i] = best * n_lim
    cfg.configure(**DESIGN, PLATE_MATERIAL='gamma_titanium', PITCH_COUNT=3, V_SLIP_MAX=200.0, THRUST_EFFICIENCY=1.0, PLATE_HEAT_FACTOR=1.0)
    if np.any(Fg <= 0):
        return float('inf'), vg, Fg
    Kg = np.interp(vg, vk, K)
    t = trapz(1.0 / (Kg * Fg), vg)
    return float(t / 86400.0), vg, Fg


trapz = getattr(np, 'trapezoid', None) or np.trapz


def part_b1():
    log = Log('partB1_deployment.txt')
    cfg, p = config()
    log('Part B1.  The deployment run again (SIM: lim_simulation.py as run_all.LIM_DESIGN runs it, 165 turns, 12 MW a site, two LIMs a site, 100 kV, the rising radius).')
    log('Thrust model 4 is the field calculation of Part A1 read from data/lim_plate_field_round41.json; in it the plate\'s heat is the calculation\'s own figure.')
    log()
    out = {}
    for sfx, title in (('', 'THE RUNS AT THE TOOL\'S FULL TIME STEP'), ('_quick', 'THE SAME RUNS WITH --quick (larger time steps)')):
        log(title)
        log('   %-58s %8s %8s %9s %9s %9s %9s %9s %9s %9s %10s' % ('', 'days', 'EJ', 'peak N', 'end N', 'end A', 'eddy kW', 'plate K', 'cold kW', 'cryo MW', 'site TJ'))
        for tag, name, model, extra in DEPLOYS:
            if sfx and tag == 'model1_after':
                continue
            sj = os.path.join(LOGS, 'deploy_' + tag + sfx, 'rising_radius_summary.json')
            if not os.path.exists(sj):
                to = os.path.exists(os.path.join(LOGS, 'deploy_' + tag + sfx, 'timed_out.json'))
                log('   %-58s %s' % (name[:58], 'did not reach the end in the computing time allowed (%d s)' % json.load(open(os.path.join(LOGS, 'deploy_' + tag + sfx, 'timed_out.json')))['timeout'] if to else ('run with --quick only' if not sfx else 'not run')))
                continue
            J = json.load(open(sj))
            out[tag + sfx] = {k_: v for k_, v in J.items() if not isinstance(v, (list, dict))}
            log('   %-58s %8.1f %8.2f %9.1f %9.1f %9.1f %9.1f %9.1f %9.1f %9.2f %10.1f' % (name[:58], J['t_end_days'], J['E_lim_loop_EJ'], J['thrust_max_N'], J['final_thrust_N'], J['final_current_A'], J['p_eddy_max_kW'],
                                                                                 J['plate_t_max_K'], J['q_cryo_cold_max_kW'], J['p_cryo_max_MW'], J['E_site_TJ']))
        log()
    log('   (days to deploy; mechanical energy; largest and last thrust of a LIM; last coil current; largest heat in a plate; hottest plate; largest cold load of a')
    log('   site and its compressor power; energy drawn by a site over the deployment.)')
    log()
    log('THE SAME BY A SUM OVER THE CABLE\'S SPEED (FORMULA W8): the current inside the tape\'s limit and the coil\'s 100 kV, the best slip the controller may use, and')
    log('NO cap on the site\'s power and NO limit on the plate\'s temperature.  So it is a least time, and it is here for the runs that did not reach the end.')
    log('   %-58s %12s %14s' % ('', 'least days', 'the run\'s days'))
    quad = {}
    for tag, name, model, conf, smax in (('model1', 'the model', 1, {}, None), ('r39', 'the model with round 39\'s figures', 1, dict(THRUST_EFFICIENCY=0.60), None),
                                         ('field_tial', 'field calculation, the plate as built', 4, {}, None), ('field_tial_slip1000', 'the same, slip up to 1,000 m/s', 4, dict(V_SLIP_MAX=1000.0), 1000.0),
                                         ('field_al', 'field calculation, an aluminium plate', 4, dict(PLATE_MATERIAL='aluminum'), None),
                                         ('field_al_400', 'the same, LIMs 400 m long', 4, dict(PLATE_MATERIAL='aluminum', PITCH_COUNT=4), None),
                                         ('field_al_500', 'the same, LIMs 500 m long', 4, dict(PLATE_MATERIAL='aluminum', PITCH_COUNT=5), None),
                                         ('field_al_n140', 'aluminium plate, 140 turns', 4, dict(PLATE_MATERIAL='aluminum', N_TURNS=140), None)):
        d, vg, Fg = quadrature(model, conf, smax)
        quad[tag] = d
        log('   %-58s %12s %14s' % (name, '%.0f' % d if math.isfinite(d) else 'never', '%.1f' % out[tag]['t_end_days'] if tag in out else ('%.1f (quick)' % out[tag + '_quick']['t_end_days'] if tag + '_quick' in out else 'did not end')))
    out['quadrature'] = quad
    jsave(out, 'partB1.json')
    log.close()


# ----------------------------------------------------------------------------------------------------------------------
# PART B2 and B3: what the LIMs have at the end of the deployment, Section 11.6's brake, and the work for the ring's shapes
# ----------------------------------------------------------------------------------------------------------------------
def limits():
    """The largest force of a LIM at the cable's full speed with the coil at 100 kV (the design's 104.8 A), driving and
    braking, by each account of the plate.  The slip is the best one inside lim_config's 5 to 200 m/s."""
    import lim_physics as phys
    cfg, p = config()
    k = math.pi / p['tau_p']
    sp, la = cfg.LIM_SPACING, p['l_active']
    B0 = b0_of(p, I_END)
    n_lim = cfg.LIM_SITES * cfg.LIMS_PER_SITE
    F_model = phys.calc_thrust_model1(SLIP_END / (2 * p['tau_p']), (V_FULL + SLIP_END) / (2 * p['tau_p']), I_END, T_END, p)
    out = [dict(name='the model (the book)', drive=F_model, brake=F_model * 816.0 / 802.0, slip_d=SLIP_END, slip_b=SLIP_END, heat_d=F_model * SLIP_END, heat_b=F_model * SLIP_END)]
    out.append(dict(name='the model\'s loop stepped in time (round 39)', drive=0.600 * F_model, brake=0.604 * F_model, slip_d=SLIP_END, slip_b=SLIP_END, heat_d=1.84 * 0.6 * F_model * SLIP_END, heat_b=1.83 * 0.604 * F_model * SLIP_END))
    slips = np.concatenate([np.arange(5.0, 60.0, 2.5), np.arange(60.0, 201.0, 10.0)])
    for name, mat, smax in (('field calculation, the plate as built, slip to 200 m/s', 'gamma_titanium', 200.0), ('the same, slip to 1,000 m/s', 'gamma_titanium', 1000.0),
                            ('field calculation, an aluminium plate', 'aluminum', 200.0)):
        P = Plate(p['w_plate'], p['t_plate'], rho_of(cfg, mat, T_END))
        ss = slips if smax <= 200 else np.concatenate([slips, np.arange(250.0, 1001.0, 50.0)])
        d = [(P.run(B0, k, V_FULL, s, la, sp), s) for s in ss]
        b = [(P.run(B0, k, V_FULL, -s, la, sp), s) for s in ss]
        (fd, hd), sd = max(d, key=lambda q: q[0][0])
        (fb, hb), sb = min(b, key=lambda q: q[0][0])
        out.append(dict(name=name, drive=fd * sp, brake=-fb * sp, slip_d=sd, slip_b=sb, heat_d=hd * sp, heat_b=hb * sp))
    for o in out:
        o.update(drive_MN=o['drive'] * n_lim / 1e6, brake_MN=o['brake'] * n_lim / 1e6, drive_Nm=o['drive'] * cfg.LIMS_PER_SITE / sp, brake_Nm=o['brake'] * cfg.LIMS_PER_SITE / sp)
    return out


def part_b2():
    log = Log('partB2_brake_and_shapes.txt')
    import round39_lines as r39
    import round36_push as r36
    L = limits()
    log('Part B2 and B3.  What the LIMs have when the ring is deployed (the coil at 100 kV, %.1f A, plate past casing %.0f m/s), and what Section 11.6 and the ring\'s' % (I_END, V_FULL))
    log('shapes ask of them.  A LIM that brakes has the ends\' drag on its side, so it has more than one that drives.')
    log()
    log('   %-58s | %10s %8s %8s %9s | %10s %8s %8s %9s' % ('', 'drives, N', 'slip', 'MN', 'heat kW', 'brakes, N', 'slip', 'MN', 'heat kW'))
    for o in L:
        log('   %-58s | %10.1f %8.1f %8.1f %9.1f | %10.1f %8.1f %8.1f %9.1f' % (o['name'], o['drive'], o['slip_d'], o['drive_MN'], o['heat_d'] / 1e3, o['brake'], o['slip_b'], o['brake_MN'], o['heat_b'] / 1e3))
    log('   (N and kW for one LIM; MN for all 177,892.)')
    log()
    log('SECTION 11.6\'S BRAKE (FORMULA Y1 of round 39, tools/round36_push.push_plan): one design launch from a ring at rest, the LIMs at the critical rate inside')
    log('what they have.  The brake needs 27.2 MN one way while the launch pushes and 39.8 MN the other way while the sled is braked.')
    la = r39._plan_la(r39.heavy_kw())
    period = 2 * math.pi * math.sqrt(r39.M_CAS / r39.KR)
    log('   %-58s %10s | %9s %8s %9s %9s %9s | %8s %8s %8s %8s' % ('', 'limit N/m', 'farthest', 'at', 'back in', 'back in', 'left at', 'LIMs', 'LIMs', 'drive', 'brake'))
    log('   %-58s %10s | %9s %8s %9s %9s %9s | %8s %8s %8s %8s' % ('', '', 'm', 'h', '10 %, h', '1 %, h', '10.6 h, m', 'launch', 'braking', 'GW', 'GW'))
    res = {}
    for o in L:
        cap = min(o['drive_Nm'], o['brake_Nm'])
        if cap <= 0:
            log('   %-58s %10.3f | the LIMs cannot push both ways' % (o['name'], cap)); continue
        d = r36.push_plan([la], 72 * 3600.0, **dict(r39.CRIT, cap=cap))
        t, y = d['t'], d['yk']
        i_far = int(np.argmax(np.abs(y))); far = abs(y[i_far])

        def back(share):
            late = np.where(np.abs(y) > share * far)[0]
            return t[late[-1]] / 3600.0 if late.size and late[-1] < t.size - 1 else float('nan')
        f = -d['g'] * r39.CIRC
        ml, mb = t <= la.t_rel, (t > la.t_rel) & (t <= la.t_stop)
        pf = r36.plan_figures(d)
        res[o['name']] = dict(cap=cap, far=far, t_far=t[i_far], back10=back(0.10), back1=back(0.01), at106=float(y[int(round(period / d['h']))]), f_launch=float(np.abs(f[ml]).max()),
                              f_brake=float(np.abs(f[mb]).max()), p_drive=pf['p_max'], p_back=-pf['p_min'])
        q = res[o['name']]
        log('   %-58s %10.3f | %9.0f %8.2f %9.1f %9.1f %9.1f | %8.1f %8.1f %8.0f %8.0f' % (o['name'], cap, far, q['t_far'] / 3600.0, q['back10'], q['back1'], q['at106'], q['f_launch'] / 1e6, q['f_brake'] / 1e6,
                                                                                 q['p_drive'] / 1e9, q['p_back'] / 1e9))
    log('   (the limit is the smaller of what the LIMs have driving and braking, for each meter of ring; "back in": hours until the casing stays within that share')
    log('   of its farthest travel; followed for 72 hours.)')
    log()
    log('THE WORK FOR THE RING\'S SHAPES.  Rounds 33 to 39 hold each stretch of casing at its place along the ring with the LIMs, inside 1.605 N/m at every place,')
    log('which is the model\'s limit.  The same launch on the ring with the limit set to what the LIMs have is Part B3\'s ring run, below, where it was made.')
    jsave(dict(limits=L, brake=res), 'partB2.json')
    log.close()


def ring_cap(tag, cap):
    """Round 39's heaviest launch on 720 masses (its case cargo_crit_even: the launch lines, round 36's even zone, 48 holding
    stations, the LIMs braking at the critical rate) with the LIMs' limit at every place set to `cap` N/m.  SIM, kept."""
    import pickle
    import round39_lines as r39
    import round35_plan as r35
    pth = os.path.join(LOGS, 'run_%s.pkl' % tag)
    if os.path.exists(pth):
        return pickle.load(open(pth, 'rb'))
    job = [j for j in r39.jobs() if j[0] == 'cargo_crit_even'][0]
    par = dict(job[2]); par['lim'] = dict(par['lim'], cap=cap)
    t0 = time.time()
    r35.prepare(par)
    r = r35.ring_case(par)
    r['name'] = 'cargo launch on 720 masses, the LIMs inside %.3f N/m at every place' % cap
    r['wall'] = r.get('wall', time.time() - t0)
    pickle.dump(r, open(pth, 'wb'))
    return r


def part_ring():
    L = limits()
    for o in (L[4], L[2]):                 # the aluminium plate, and the plate as built with the slip to 200 m/s
        cap = min(o['drive_Nm'], o['brake_Nm'])
        if cap > 0:
            r = ring_cap('cargo_cap_%04d' % round(1000 * cap), cap)
            print('ring run with %.3f N/m: ok %s' % (cap, r['ok']), flush=True)


def part_b3():
    import pickle
    import round39_lines as r39
    log = Log('partB3_ring_run_with_the_lower_limit.txt')
    la = r39._plan_la(r39.heavy_kw())
    log('Part B3 (SIM).  Round 39\'s heaviest launch on the ring of 720 masses (launch lines, round 36\'s even zone, 48 holding stations, LIMs braking the casing\'s')
    log('sliding at the critical rate and holding each stretch at its place), with the LIMs\' limit at every place set to what they have.')
    log()
    out = {}
    runs = [('round 39\'s run, the limit at 1.605 N/m', os.path.join(r39.LOGS, 'run_cargo_crit_even.pkl'))]
    L = limits()
    for o in (L[4], L[2]):
        cap = min(o['drive_Nm'], o['brake_Nm'])
        runs.append(('%s: %.3f N/m' % (o['name'], cap), os.path.join(LOGS, 'run_cargo_cap_%04d.pkl' % round(1000 * cap))))
    for name, pth in runs:
        if not os.path.exists(pth):
            log('   %s: not run' % name); log(); continue
        r = pickle.load(open(pth, 'rb'))
        row = r39.release_row(r, la, r39.T0, r39.T0, r['t'][-1], name, log)
        ml = (r['t'] > r39.T0) & (r['t'] <= r39.T0 + la.t_rel)
        mb = (r['t'] > r39.T0 + la.t_rel) & (r['t'] <= r39.T0 + la.t_stop)
        log('      LIMs on the casing as a whole: up to %.1f MN while the launch pushes, up to %.1f MN while the sled is braked' % (r['f_net_max'][ml].max() / 1e6, r['f_net_max'][mb].max() / 1e6))
        log()
        out[name] = {k_: v for k_, v in row.items() if isinstance(v, (int, float, str, tuple, list))}
    jsave(out, 'partB3.json')
    log.close()


def part_b1w():
    """The ways back, at the end of the deployment and in its middle, by the field calculation directly (FORMULA W4)."""
    import lim_physics as phys
    log = Log('partB1_ways_back.txt')
    cfg, p = config()
    k = math.pi / p['tau_p']
    sp = cfg.LIM_SPACING
    F_model = phys.calc_thrust_model1(SLIP_END / (2 * p['tau_p']), (V_FULL + SLIP_END) / (2 * p['tau_p']), I_END, T_END, p)
    slips = np.concatenate([np.arange(5.0, 60.0, 2.5), np.arange(60.0, 201.0, 10.0)])
    rho_al, rho_ti = rho_of(cfg, 'aluminum', T_END), rho_of(cfg, 'gamma_titanium', T_END)
    tape = 5.2                      # kg of stator tape for each meter of ring with two 300 m LIMs in 500 m (Table 16.1)
    log('Part B1, the ways back: what each change does to a LIM\'s largest thrust with the coil at 100 kV, the slip the best one inside 5 to 200 m/s, sites in step.')
    log('The plate at %.0f K.  "Tape" is the stator\'s tape for each meter of ring (Table 16.1 has %.1f kg/m); "plates" is the pair of plates on each meter of cable' % (T_END, tape))
    log('(the book: 1,872 kg/m).  The model has %.1f N at the end.' % F_model)
    log()
    log('   %-52s | %22s | %22s | %10s %10s' % ('', 'at 8,847 m/s: N, slip, kW', 'at 1,000 m/s: N, slip, kW', 'tape kg/m', 'plates kg/m'))
    cases = [
        ('the plate as built (titanium aluminide)', rho_ti, 1.2, 0.2, 300.0, 165, 3900.0),
        ('aluminium, the same size', rho_al, 1.2, 0.2, 300.0, 165, 2700.0),
        ('aluminium, LIMs 350 m long', rho_al, 1.2, 0.2, 350.0, 165, 2700.0),
        ('aluminium, LIMs 400 m long', rho_al, 1.2, 0.2, 400.0, 165, 2700.0),
        ('aluminium, LIMs 500 m long (no gaps)', rho_al, 1.2, 0.2, 500.0, 165, 2700.0),
        ('aluminium, plate 100 mm thick', rho_al, 1.2, 0.1, 300.0, 165, 2700.0),
        ('aluminium, plate 300 mm thick', rho_al, 1.2, 0.3, 300.0, 165, 2700.0),
        ('aluminium, plate 1.6 m wide', rho_al, 1.6, 0.2, 300.0, 165, 2700.0),
        ('aluminium, plate 2.0 m wide (as the coil)', rho_al, 2.0, 0.2, 300.0, 165, 2700.0),
        ('aluminium, 140 turns', rho_al, 1.2, 0.2, 300.0, 140, 2700.0),
        ('aluminium, 120 turns', rho_al, 1.2, 0.2, 300.0, 120, 2700.0),
        ('copper, the same size', 1.45e-8, 1.2, 0.2, 300.0, 165, 8960.0),
        ('titanium aluminide, 2.0 m wide, slip to 1,000 m/s', rho_ti, 2.0, 0.2, 300.0, 165, 3900.0),
        ('titanium aluminide, no gaps, slip to 1,000 m/s', rho_ti, 1.2, 0.2, 500.0, 165, 3900.0),
    ]
    out = {}
    for name, rho, w, d, la, turns, dens in cases:
        P = Plate(w, d, rho)
        amps = min(cfg.I_TARGET, I_END * (165.0 / turns) ** 2)           # the coil's voltage goes as turns^2 x current
        B0 = phys.calc_b_field_at_plate(amps, turns, p['w_coil'], p['gap'])
        ss = slips if 'slip to 1,000' not in name else np.concatenate([slips, np.arange(250.0, 1001.0, 50.0)])
        cells = []
        for v in (V_FULL, 1000.0):
            best = max(((P.run(B0, k, v, s_, la, sp), s_) for s_ in ss), key=lambda q: q[0][0])
            cells.append((best[0][0] * sp, best[1], best[0][1] * sp))
        tp = tape * (la / 300.0) * (turns / 165.0)
        pl = 2 * dens * w * d
        out[name] = dict(end=cells[0], mid=cells[1], amps=amps, tape=tp, plates=pl)
        log('   %-52s | %8.1f %6.1f %6.1f | %8.1f %6.1f %6.1f | %10.1f %10.0f' % (name, cells[0][0], cells[0][1], cells[0][2] / 1e3, cells[1][0], cells[1][1], cells[1][2] / 1e3, tp, pl))
    log('   (the coil\'s current at 100 kV goes as one over the square of the turns, up to the tape\'s 183.1 A: %.1f A with 140 turns, %.1f A with 120.)' % (out['aluminium, 140 turns']['amps'], out['aluminium, 120 turns']['amps']))
    jsave(out, 'partB1_ways.json')
    log.close()


PARTS = dict(TABLE=part_table, A1=part_a1, A2=part_a2, A3=part_a3, A4=part_a4, RUN=part_run, RUNQ=lambda: part_run(quick=True), B1=part_b1, B1W=part_b1w, B2=part_b2, RING=part_ring, B3=part_b3)


def main():
    todo = [a.upper() for a in sys.argv[1:]] or ['A1', 'A2', 'A3', 'A4', 'B1', 'B1W', 'B2', 'B3']
    for name in todo:
        if name not in PARTS:
            raise SystemExit('no part %s; parts: %s' % (name, ' '.join(PARTS)))
        t0 = time.time()
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            PARTS[name]()
        print('part %s done in %.0f s' % (name, time.time() - t0), flush=True)


if __name__ == '__main__':
    main()
