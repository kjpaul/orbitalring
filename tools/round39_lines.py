"""Round 39: one set of vertical anchor lines every 50 km doing both jobs, and LIMs that brake.

Brief: Vol_III/Claude_Code_instructions_round39_lines_with_actuators_and_LIM_braking_2026-12-14.md.
Report: docs/round39_lines_every_50_km_and_lim_braking_2026-12.md. Derivations: docs/round39_derivations_2026-12.md (Y1 to Y5).
Logs: runs/round39_logs/.

    python tools/round39_lines.py <part> [--quick]
    parts: RUN (all the ring runs, about five hours with two processes; finished runs are kept), then B1, B2, A1, A2, A3, C1, B3
    (the logs from the runs and the formulas; with no part named, all of these in that order)

Builds on round 36 (tools/round36_push.py: the motor's push, the reaction lines, the LIMs' arrangements, the launch lines'
zone, and the records of the LIMs' force, power and energy) and changes nothing in it. Added here, through the ring run's hook:

  one set of lines   The launch lines' pull (the zone that follows the sled at once, as in round 36) and the holding work of
                     round 33's controller are brought onto the casing at the same places, one every 50 km, and added up
                     there. Each place's lines stand at a pull, can ease to slack and can pull to their full pull, and no
                     further: what the two jobs ask beyond those limits is not given.
  a braking LIM      lim_physics.py has no braking LIM. The heat of a LIM that brakes is taken from this round's
                     braking point (FORMULA Y2), and the model's own loop equation is stepped in time at 8,847 m/s as a
                     check of the steady thrust formula and of the mirror (part B1).

Signs are round 36's: along the ring positive eastward; a LIM force that is positive on the casing drives the cable and
draws power, force x 8,847 m/s; a negative one brakes the cable and gives power back.
"""
from __future__ import annotations

import math
import os
import pickle
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from round32_sim import CIRC, G_RING, M_CABLE, M_CASING, R_RING, T_BOOK, V_CASING, V_REL  # noqa: E402
import round33_factory as r33  # noqa: E402
import round34_launch as r34  # noqa: E402
import round35_plan as r35  # noqa: E402
import round36_push as r36  # noqa: E402
from round35_plan import T0, _plan_la, heavy_kw, held35  # noqa: E402
from round36_push import CD_CRIT, KR, M_CAS, N_SITES, CAP, COP_COLD, KG_PER_N  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
LOGS = os.path.join(os.environ.get('ORBITAL_RING_OUT', os.path.join(ROOT, 'runs')), 'round39_logs')
os.makedirs(LOGS, exist_ok=True)
HOOK = 'round39_lines:Push39'

N_RING = 1778                                # masses of the ring in this round's runs: 25.0 km apart, two to a place
PLACES = 889                                 # places of vertical lines, 50.0 km apart
L_PLACE = CIRC / PLACES
GAP7 = 12340.0                               # s between the starts of seven launches a day, on a time step (round 36 Part B item 2)
GAP106 = 38240.0                             # s, 10.62 h: the casing's own period on the reaction lines is 10.63 h
CRIT = dict(arr='damp', cd=CD_CRIT, pmax=None)   # the LIMs brake the casing's sliding at the critical rate (Section 11.6), inside their 1.605 N/m
P179 = r36.brake(179e9)                      # the same held inside 179 GW
KG_BOOK = 6.3                                # kg of line for each meter of ring: the book's launch lines with the 4 % for the second job
FULL = KG_BOOK / KG_PER_N * L_PLACE          # N, the full pull of the lines at one place
STAND = 0.04e6                               # N, the pull a place's lines stand at when nothing is asked of them [ASSUMED, see part A1]


class Log(r33.Log):
    def __init__(self, name):
        self.path = os.path.join(LOGS, name)
        self.f = open(self.path, 'w', encoding='utf-8')


def save(name, obj):
    with open(os.path.join(LOGS, name), 'wb') as f:
        pickle.dump(obj, f)


def load(name):
    with open(os.path.join(LOGS, name), 'rb') as f:
        return pickle.load(f)


# =====================================================================================
# The braking LIM's heat (FORMULA Y2; see part B1)
# =====================================================================================
def lim_heat39(f):
    """Heat at one LIM site (W) for a LIM force of f N on each meter of ring (plus drives the cable, minus brakes it), by
    the repository's LIM model at 8,847 m/s, design of the deployment (round 36's fit of tools/round36_lim.py). A braking
    site has the same plate heat for the same thrust; its supply frequency is 0.8 % lower, and the winding loss with it."""
    fs = np.abs(f) * 500.0
    plate = fs * (35.4 + 1.6 * fs / 803.0)
    cold = 5780.0 * (fs / 803.0) ** 1.92 * np.where(f < 0, 0.992, 1.0)
    return plate, cold


# =====================================================================================
# One set of lines with limits at slack and at full pull
# =====================================================================================
class Limited:
    """The holding lines' controller (round 34's Lines34) with the launch lines' pull added at the same places, and each
    place's lines held between slack and their full pull. `stand` is the pull they stand at (N), `full` their full pull."""

    def __init__(self, base, di, stand, full, limits=True):
        self.base, self.di, self.stand, self.full, self.limits = base, di, stand, full, limits
        n = base.idx.size
        self.p_max = np.full(n, -1e30)
        self.p_min = np.full(n, 1e30)
        self.want_max = np.full(n, -1e30)
        self.want_min = np.full(n, 1e30)
        self.st_max = np.full(n, -1e30)
        self.st_min = np.full(n, 1e30)
        self.t_full = np.zeros(n)
        self.t_slack = np.zeros(n)
        self.t_last = None
        self.reset()

    def reset(self):
        self.mx = dict(pl_max=-1e30, pl_min=1e30, n_full=0, n_slack=0, clip=0.0, ask_max=-1e30, ask_min=1e30)

    def __getattr__(self, name):
        return getattr(self.base, name)

    def __call__(self, r):
        base = self.base
        f = base(r)
        idx = base.idx
        st = -f[idx]                                   # N, what the holding work asks of each place (plus pulls down)
        zn = -self.di.f_zone[idx]                      # N, what the launch asks of each place
        want = self.stand + zn + st
        got = np.clip(want, 0.0, self.full) if self.limits else want
        d = got - want
        if self.limits and np.any(d != 0.0):
            f = f.copy()
            f[idx] -= d
            base.station_pull = f[idx].copy()
            r.f_lines = f
        dt = 0.0 if self.t_last is None else r.t - self.t_last
        self.t_last = r.t
        self.p_max = np.maximum(self.p_max, got); self.p_min = np.minimum(self.p_min, got)
        self.want_max = np.maximum(self.want_max, want); self.want_min = np.minimum(self.want_min, want)
        self.st_max = np.maximum(self.st_max, st); self.st_min = np.minimum(self.st_min, st)
        if dt > 0:
            self.t_full += dt * (want >= self.full)
            self.t_slack += dt * (want <= 0.0)
        mx = self.mx
        mx['pl_max'] = max(mx['pl_max'], float(got.max())); mx['pl_min'] = min(mx['pl_min'], float(got.min()))
        mx['ask_max'] = max(mx['ask_max'], float(want.max())); mx['ask_min'] = min(mx['ask_min'], float(want.min()))
        mx['n_full'] = max(mx['n_full'], int((want >= self.full).sum())); mx['n_slack'] = max(mx['n_slack'], int((want <= 0.0).sum()))
        mx['clip'] = max(mx['clip'], float(np.abs(d).max()))
        return f


class Push39(r36.Push36):
    """Round 36's additions (par['push36']) and this round's (par['push39']):
      one_set   dict(stand, full, limits): the launch lines' pull and the holding work at the same places (those of
                par['lines']['stations'], which has to equal par['push36']['zone_places']), with the limits of a line."""

    def __init__(self, rg, di, law, lines, par):
        r36.lim_heat = lim_heat39
        super().__init__(rg, di, law, lines, par)
        p = dict(par.get('push39') or {})
        self.lim39 = None
        if p.get('one_set') and lines is not None:
            o = p['one_set']
            self.lim39 = Limited(lines, di, o.get('stand', STAND), o.get('full', FULL), o.get('limits', True))
            di.lines = self.lim39

    def record(self):
        out = super().record()
        if self.lim39 is not None:
            out.update(self.lim39.mx)
            self.lim39.reset()
        return out

    def finish(self):
        out = super().finish()
        if self.lim39 is not None:
            L_ = self.lim39
            out.update(place_max=L_.p_max, place_min=L_.p_min, want_max=L_.want_max, want_min=L_.want_min, st_place_max=L_.st_max, st_place_min=L_.st_min,
                       t_full=L_.t_full, t_slack=L_.t_slack, stand=L_.stand, full=L_.full)
        return out


def case39(p36=None, p39=None, **kw):
    par = held35(**kw)
    par['hook'] = HOOK
    par['push36'] = dict(p36 or {})
    par['push39'] = dict(p39 or {})
    return par


def one_set(places=PLACES, kg=KG_BOOK, stand=None, limits=True):
    """The arguments for one set of lines at `places` even places, sized as kg of line for each meter of ring."""
    full = kg / KG_PER_N * CIRC / places
    stand = STAND * PLACES / places if stand is None else stand
    return dict(lines=dict(stations=places, delay=0.0, c0=70.0, spread=0.0), p36=dict(zone_places=places, zone_point=True),
                p39=dict(one_set=dict(stand=stand, full=full, limits=limits)))


def classes():
    return r36.classes()


def book_zone():
    hv = classes()[-1]
    Z30 = 8 * hv['D'] * r36.X_BOOK / hv['F']
    return Z30, hv['F'] / Z30


def launch_kw(v_space, **kw):
    """A launch of Table 10.1 as the ring runs take it: the 5,000 t spacecraft on the 10 km sled to v_space (m/s in space)."""
    d = dict(kind='mars', v_end=v_space - V_CASING, ang0=0.0, t0=T0, **r35.LEAD)
    d.update(kw)
    return d


LIGHT = (('Transfer to geosynchronous orbit', 9.8e3), ('Transfer to the Moon', 10.5e3), ('Mars, minimum energy', 11.0e3), ('Mars, fast transit', 12.0e3))


def jobs(quick=False):
    """Every ring run of this round: (tag, name, par)."""
    Z30, p0 = book_zone()
    la = _plan_la(heavy_kw())
    tr = T0 + la.t_rel
    out = []

    def add(tag, name, par, t_end=None):
        if quick:
            par['t_end'] = T0 + 300.0
            tag = 'quick_' + tag
        elif t_end is not None:
            par['t_end'] = t_end
        if par.get('n', 720) > 720:
            par['plan'] = dict(par.get('plan') or {}, nmax=500)
        out.append((tag, name, par))

    def day(n_l, gap, brake, n=N_RING, **os_kw):
        s = one_set(**os_kw)
        lau = [heavy_kw(t0=T0 + i * gap, unload=600.0) for i in range(n_l)]
        tr_ = _plan_la(heavy_kw(unload=600.0)).t_rel
        return case39(dict(brake, **s['p36']), s['p39'], launches=lau, loads=[dict(d, t0=9000.0) for d in r34.SIX], t_after=3600.0, lines=s['lines'], rec=20.0, n=n, zone=Z30,
                      snaps=tuple(T0 + i * gap + tr_ - 5.0 for i in range(n_l)))

    def cargo(brake, n=N_RING, even=False, lines=None, **os_kw):
        if even:
            return case39(dict(brake), None, launches=[heavy_kw()], t_end=T0 + la.t_stop + 3600.0, windows=[(tr - 660.0, tr + 1260.0, 5.0)], rec=20.0, lines=dict(delay=40.8, c0=70.0), n=n, zone=Z30,
                          snaps=(tr - 600.0, tr - 5.0))
        s = one_set(**os_kw)
        return case39(dict(brake, **s['p36']), s['p39'], launches=[heavy_kw()], t_end=T0 + la.t_stop + 3600.0, windows=[(tr - 660.0, tr + 1260.0, 5.0)], rec=20.0, lines=s['lines'], n=n, zone=Z30,
                      snaps=(tr - 600.0, tr - 5.0))

    # the two long runs first, so that each takes one process
    add('day7', 'a day of seven design launches, one set of lines at 889 places, LIMs at the critical rate', day(7, GAP7, CRIT))
    add('two106', 'two design launches 10.62 h apart, the same arrangement', day(2, GAP106, CRIT))
    # Part C: the cargo launch with the launch lines and the LIMs' brake
    add('cargo_crit', 'cargo launch, one set at 889 places, LIMs at the critical rate', cargo(CRIT))
    add('cargo_179', 'cargo launch, one set at 889 places, LIMs inside 179 GW', cargo(P179))
    add('cargo_crit_even', 'cargo launch on 720 masses, round 36\'s even zone and 48 holding stations, LIMs at the critical rate', cargo(CRIT, n=720, even=True))
    add('cargo_179_even', 'the same, LIMs inside 179 GW', cargo(P179, n=720, even=True))
    add('cargo_10_even', 'the same, LIMs inside 10 GW (round 36 Part C item 1)', cargo(r36.brake(10e9), n=720, even=True))
    # the same with a picture of the ring every minute of the last hour and a half (for the casing's largest distance from its circle)
    pics = cargo(CRIT)
    pics['snaps'] = tuple(tr - 5400.0 + 60.0 * k for k in range(90)) + (tr - 5.0,)
    add('cargo_crit_pics', 'cargo launch, one set at 889 places, LIMs at the critical rate, with pictures', pics)
    # Part A item 2: the spacing
    for pl in (1778, 445, 296):
        add('space_%d' % pl, 'cargo launch, one set at %d places (%.0f km apart), LIMs at the critical rate' % (pl, CIRC / pl / 1e3), cargo(CRIT, places=pl))
    # Part A item 3: the four lighter launches of Table 11.4 with the one set
    for name, vs in LIGHT:
        ld = launch_kw(vs)
        ll = _plan_la(ld)
        F = ll.m * ((ll.v_end + V_CASING) ** 2 / R_RING - G_RING)
        s = one_set()
        tl_ = T0 + ll.t_rel
        add('light_%d' % round(vs / 100), '%s, one set at 889 places' % name,
            case39(dict(CRIT, **s['p36']), s['p39'], launches=[ld], t_end=T0 + ll.t_stop + 3600.0, windows=[(tl_ - 660.0, tl_ + 1260.0, 5.0)], rec=20.0, lines=s['lines'], n=N_RING, zone=F / p0,
                   snaps=(tl_ - 600.0, tl_ - 5.0)))
    return out


def one_job(job):
    """Run one case and keep it in its own file (so that a run that stops loses only itself)."""
    tag, name, par = job
    pth = os.path.join(LOGS, 'run_%s.pkl' % tag)
    if os.path.exists(pth):
        return tag
    t0 = time.time()
    r = r35.ring_case(par)
    r['name'] = name
    with open(pth, 'wb') as f:
        pickle.dump(r, f)
    print('   done %s in %.0f min' % (tag, (time.time() - t0) / 60.0), flush=True)
    return tag


def part_run(quick=False, only=None):
    js = [j for j in jobs(quick) if (only is None or j[0].replace('quick_', '') in only) and not os.path.exists(os.path.join(LOGS, 'run_%s.pkl' % j[0]))]
    seen = set()
    for _, _, par in js:
        key = repr(sorted((k, repr(v)) for k, v in r35.with_aligned_plan(par).items() if k in ('launches', 'loads', 'n', 'plan', 'foot', 'lim', 'lines', 'zone', 'ease')))
        if key not in seen:
            r35.prepare(par)
            seen.add(key)
    print('%d runs to make' % len(js), flush=True)
    r35.pmap(one_job, js)


def get(tag):
    return load('run_%s.pkl' % tag)


PARTS = {'RUN': part_run}


# =====================================================================================
# Part B item 1: the braking LIM, and the model's loop equation stepped in time (FORMULA Y2, Y3)
# =====================================================================================
def brake_point(thrust_site, v_rel=None):
    """One LIM site that brakes with thrust_site newtons, by lim_physics' own functions and this round's three for braking
    (calc_wave_speed, calc_braking_thrust, calc_braking_power). The slip, the cable temperature, the cold load and the two
    efficiency factors are taken as tools/round36_lim.py takes them for a site that drives."""
    import lim_config as cfg
    import lim_physics as phys
    import round36_lim as rl
    v_rel = rl.V_REL_FULL if v_rel is None else v_rel
    params = cfg.get_physics_params()
    n = cfg.LIMS_PER_SITE
    f_lim = thrust_site / n
    temp = rl._cable_temperature(0.0)[0]
    for _ in range(40):
        v_slip = rl._slip_speed(temp, v_rel, params)
        v_wave = phys.calc_wave_speed(v_rel, v_slip, braking=True)
        f_slip = phys.calc_slip_frequency(v_slip, cfg.TAU_P)
        f_supply = phys.calc_supply_frequency(v_wave, cfg.TAU_P)
        f_ref = phys.calc_braking_thrust(f_slip, f_supply, 100.0, temp, params, cfg.THRUST_MODEL)
        i_peak = 100.0 * (f_lim / f_ref) ** 0.5
        p_mech, p_plate, _ = phys.calc_braking_power(f_lim, v_rel, v_slip)
        t_new = rl._cable_temperature(p_plate)[0]
        if abs(t_new - temp) < 1e-3:
            temp = t_new
            break
        temp = t_new
    b_coil = phys.calc_b_field_in_coil(i_peak, cfg.N_TURNS, cfg.W_COIL)
    volts = phys.calc_coil_voltage(i_peak, f_supply, b_coil, cfg.A_COIL, cfg.N_TURNS)
    p_hyst = phys.calc_hysteresis_power(f_supply, i_peak, params, cfg.NORRIS_HYSTERESIS, cfg.HYSTERESIS_MODEL)
    p_mech, p_plate, p_coils = phys.calc_braking_power(f_lim, v_rel, v_slip, p_hyst)
    q_lev = phys.calc_levitation_coil_heat(temp, cfg.LEV_COIL_AREA_PER_SITE, cfg.LEV_COIL_MLI_HEAT_FLUX_REF, temp)
    q_cold = phys.calc_cryo_heat_load(p_plate, p_hyst, n, cfg.Q_ABSORBED_PER_SITE, True, cfg.Q_COIL_ENVIRONMENT, q_lev)
    p_cryo = phys.calc_cryo_power(q_cold, cfg.T_LN2_BOIL, cfg.T_RADIATOR_HOT, cfg.CRYO_EFF)
    back = n * p_coils * cfg.LIM_EFF * cfg.INV_EFF                 # W that reaches the ring's lines
    return dict(v_slip=v_slip, v_wave=v_wave, f_supply=f_supply, i=i_peak, volts=volts, mech=n * p_mech, plate=n * p_plate, hyst=n * p_hyst, coils=n * p_coils, back=back,
                p_cryo=p_cryo, net=back - p_cryo / cfg.INV_EFF, temp=temp, ok=(i_peak <= cfg.I_TARGET and volts <= cfg.VOLTS_MAX))


def loop_run(s, v_rel=8846.9, built=True, in_step=True, t_end=40.0, dt=2e-4, temp=250.0, seed=1):
    """The model's own eddy loop (lim_physics.calc_thrust_model1: one loop of the plate for each pole pitch, with its
    resistance and its inductance) stepped in time as the plate passes the sites: L dI/dt + R I = -d(flux)/dt, the force on
    the loop I x d(flux)/dx. s is the wave's speed less the plate's (plus drives, minus brakes). built: the wave is there
    only over the LIM's 300 m of every 500 m (as a loop one pole pitch long sees it, a trapezoid); otherwise an endless
    wave, which is what the steady formula takes. in_step: every site's wave is the continuation of the one before.
    Returns the mean force on a loop and its mean heat, for a flux of 1 Wb (so only the ratios mean anything)."""
    import lim_config as cfg
    import lim_physics as phys
    p = cfg.get_physics_params()
    tau, Lact, spacing = p['tau_p'], p['l_active'], cfg.LIM_SPACING
    k = math.pi / tau
    rho = phys.calc_resistivity(temp, p['rho_293K'], p['alpha'], p['material'])
    Lp = phys.calc_loop_inductance(tau, p['w_coil'])
    delta = phys.calc_skin_depth(abs(s) / (2 * tau), temp, p['rho_293K'], p['alpha'], p['material'], p['v_slip_min'])
    R = rho * tau / (min(p['t_plate'], delta) * p['w_coil'])
    dt = min(dt, 0.02 * tau / v_rel)
    n = int(t_end / dt)
    t = dt * np.arange(n + 1)
    x = v_rel * t
    xs = np.mod(x, spacing)
    if built:
        W = np.clip(xs / tau, 0, 1) * np.clip((Lact + tau - xs) / tau, 0, 1)
        dW = np.where(xs < tau, 1.0 / tau, 0.0) - np.where((xs >= Lact) & (xs < Lact + tau), 1.0 / tau, 0.0)
    else:
        W = np.ones(n + 1); dW = np.zeros(n + 1)
    th = -k * s * t
    if not in_step:
        site = np.floor(x / spacing).astype(int)
        th = th + np.random.default_rng(seed).uniform(0, 2 * math.pi, site.max() + 1)[site]
    phi = W * np.cos(th)
    dphidx = dW * np.cos(th) - W * k * np.sin(th)
    I = np.zeros(n + 1)
    a = math.exp(-R * dt / Lp)
    dphi = np.diff(phi) / Lp
    for i in range(n):
        I[i + 1] = a * I[i] - dphi[i]
    m = t > 0.5 * t_end
    return dict(F=float((I * dphidx)[m].mean()), heat=float(R * (I[m] ** 2).mean()), tau_loop=Lp / R, loops_site=spacing / tau, loops_lim=Lact / tau)


def part_b1():
    import lim_config as cfg
    import round36_lim as rl
    log = Log('partB1_braking_lim.txt')
    rl.use_config('design')
    log('Part B item 1.  A LIM that brakes (FORMULA Y2), and the model\'s loop equation stepped in time (FORMULA Y3).')
    log('The LIM of the deployment\'s design: %d turns, pole pitch %.0f m, %.0f m of LIM at each site, a site every %.0f m, %d LIMs at a site (one on each side of the cable),' % (cfg.N_TURNS, cfg.TAU_P, cfg.L_ACTIVE, cfg.LIM_SPACING, cfg.LIMS_PER_SITE))
    log('reaction plate %.0f mm of %s, coil limit %.0f kV, current cap %.1f A.  Cable against casing %.1f m/s.' % (cfg.T_PLATE * 1e3, cfg.PLATE_MATERIAL, cfg.VOLTS_MAX / 1e3, cfg.I_TARGET, rl.V_REL_FULL))
    log('')
    log('1. The braking point by the model.  lim_physics.py now has calc_wave_speed, calc_braking_thrust and calc_braking_power.  In the plate\'s own frame a wave that falls behind')
    log('   at the slip speed is the driving case turned around, so the eddy currents, the plate\'s heat and the size of the force are the same for the same current.')
    log('   On the stator\'s side the wave is slower by twice the slip speed, so the supply frequency, the coil voltage and the windings\' loss are a little lower.')
    log('   %-9s %-8s %9s %9s %9s %9s %10s %10s %11s %12s %12s' % ('thrust', '', 'slip', 'supply', 'current', 'coil', 'plate', 'windings', 'mechanical', 'at the', 'site, with'))
    log('   %-9s %-8s %9s %9s %9s %9s %10s %10s %11s %12s %12s' % ('N a site', '', 'm/s', 'Hz', 'A', 'kV', 'heat kW', 'heat kW', 'MW', 'coils MW', 'its cold plant'))
    out = dict(points=[])
    for thr in (50.0, 227.0, 500.0, 803.0):
        d = rl.lim_point(thr)
        b = brake_point(thr)
        m = rl.lim_point(thr, braking=True)
        out['points'].append(dict(thrust=thr, drive=dict(i=d['i_coil_A'], kv=d['volts_V'] / 1e3, plate=d['p_eddy_plate_W'], hyst=d['p_hyst_cold_W'], site=d['p_elec_site_W']), brake=b, mirror_site=m['p_elec_site_W']))
        log('   %-9.0f %-8s %9.2f %9.3f %9.1f %9.1f %10.2f %10.3f %11.3f %12.3f %+12.3f' % (thr, 'drives', d['v_slip_m_s'], d['f_supply_Hz'], d['i_coil_A'], d['volts_V'] / 1e3, d['p_eddy_plate_W'] / 1e3, d['p_hyst_cold_W'] / 1e3,
                                                                                 d['p_mech_W'] / 1e6, d['lims_per_site'] * d['p_lim_elec_W'] / 1e6, d['p_elec_site_W'] / 1e6))
        log('   %-9s %-8s %9.2f %9.3f %9.1f %9.1f %10.2f %10.3f %11.3f %12.3f %+12.3f   (round 36\'s mirror: %+.3f)' % ('', 'brakes', b['v_slip'], b['f_supply'], b['i'], b['volts'] / 1e3, b['plate'] / 1e3, b['hyst'] / 1e3,
                                                                                                             b['mech'] / 1e6, b['coils'] / 1e6, -b['net'] / 1e6, m['p_elec_site_W'] / 1e6))
    fd, why_d = rl.max_thrust_site()
    fb, why_b = rl.max_thrust_site(braking=True)
    out.update(max_drive=fd, max_brake=fb)
    log('   (site: plus is power drawn from the ring\'s lines, minus is power given to them; the two efficiency factors of the model, %.2f and %.2f, are applied both ways.)' % (cfg.LIM_EFF, cfg.INV_EFF))
    log('   Largest thrust inside the limits: %.0f N a site driving and %.0f N braking (%s in both).  Around the ring: %.2f and %.2f MN, %.3f and %.3f N/m.' % (
        fd, fb, why_d.split(' over')[0], fd * N_SITES / 1e6, fb * N_SITES / 1e6, fd / cfg.LIM_SPACING, fb / cfg.LIM_SPACING))
    log('   So by the model the mirror holds: the same thrust for the same current, the same plate heat, 0.8 %% less coil voltage and winding loss, and a limit %.1f %% higher.' % (100 * (fb / fd - 1)))
    log('   Of the mechanical power a braking site takes out of the cable, %.1f %% reaches the ring\'s lines at 803 N (the plate takes %.1f %%, the windings %.2f %%, the two factors the rest).' % (
        100 * out['points'][-1]['brake']['back'] / out['points'][-1]['brake']['mech'], 100 * out['points'][-1]['brake']['plate'] / out['points'][-1]['brake']['mech'], 100 * out['points'][-1]['brake']['hyst'] / out['points'][-1]['brake']['mech']))
    log('')
    log('2. The check at 8,847 m/s.  The model\'s thrust formula (calc_thrust_model1) takes the eddy currents in the plate as settled under each LIM.  A piece of plate is under a LIM')
    st = loop_run(36.7, built=False)
    log('   for %.0f ms and between two LIMs for %.0f ms, and by the model\'s own figures a loop of the plate takes %.2f s to settle (its inductance over its resistance).' % (cfg.L_ACTIVE / rl.V_REL_FULL * 1e3, (cfg.LIM_SPACING - cfg.L_ACTIVE) / rl.V_REL_FULL * 1e3, st['tau_loop']))
    log('   So the same loop equation was stepped in time as the plate passes site after site (one loop of the plate for each pole pitch, no coupling between loops, as the model has it).')
    log('   Force and heat are for the same current in the windings; "model" is the steady formula\'s figure for a site, 3 loops under the LIM.')
    log('   %-34s %14s %14s %16s %16s' % ('', 'thrust of a', 'against the', 'plate heat of a', 'against the'))
    log('   %-34s %14s %14s %16s %16s' % ('', 'site', 'model', 'site', 'thrust x slip'))
    rows = []
    for name, s, kw in (('drives, sites in step', 36.7, {}), ('brakes, sites in step', -36.7, {}), ('drives, sites not in step', 36.7, dict(in_step=False)), ('brakes, sites not in step', -36.7, dict(in_step=False))):
        r = loop_run(s, **kw)
        f_site, f_model = r['F'] * r['loops_site'], abs(st['F']) * r['loops_lim']
        h_site = r['heat'] * r['loops_site']
        rows.append(dict(name=name, f=f_site / f_model, heat=h_site / max(abs(f_site * s), 1e-30), heat_model=h_site / (f_model * abs(s))))
        log('   %-34s %+14.3f %14.3f %16.1f %16.2f' % (name, f_site, f_site / f_model, h_site, h_site / max(abs(f_site * s), 1e-30)) if kw.get('in_step', True) else
            '   %-34s %+14.3f %14.3f %16.1f %16s' % (name, f_site, f_site / f_model, h_site, '(%.2f x the model\'s)' % (h_site / (f_model * abs(s)))))
    out['loop'] = rows
    a, b = loop_run(36.7), loop_run(-36.7)
    out['mirror'] = (a['F'] + b['F']) / (a['F'] - b['F'])
    log('   Driving against braking, sites in step: the forces differ in size by %.2f %% (the braking one is the larger: a site\'s ends drag on the plate a little either way).' % (100 * abs(2 * out['mirror'])))
    log('   So the mirror holds here too.  What does not hold is the steady formula itself, for a LIM that drives as much as for one that brakes:')
    log('   with the sites\' waves in step along the ring, the thrust for a given current is %.2f of the model\'s, and the plate\'s heat is %.2f times thrust x slip.' % (rows[0]['f'], rows[0]['heat']))
    log('   With the sites not in step there is no thrust to speak of, and the same heat.  The reason: a loop of the plate cannot follow the wave coming and going 18 times a second.')
    log('   It answers the mean of what it sees, which is the wave at 3/5 of its size, and it is pushed only while it is under a LIM, 3/5 of the time; and it shields itself from the rest.')
    log('')
    log('   The same against the speed of the cable past the casing (sites in step, at the slip of 36.7 m/s):')
    log('   %-12s %14s %16s %18s' % ('m/s', 'under a LIM, ms', 'thrust / model', 'heat / thrust x slip'))
    sweep = []
    for v in (10.0, 30.0, 100.0, 300.0, 1000.0, 3000.0, 8846.9):
        r = loop_run(36.7, v_rel=v, t_end=max(40.0, 30 * cfg.LIM_SPACING / v))
        f = r['F'] * r['loops_site'] / (abs(st['F']) * r['loops_lim'])
        h = r['heat'] * r['loops_site'] / abs(r['F'] * r['loops_site'] * 36.7)
        sweep.append((v, f, h))
        log('   %-12.1f %14.0f %16.3f %18.2f' % (v, cfg.L_ACTIVE / v * 1e3, f, h))
    out['sweep'] = sweep
    log('   Below about 30 m/s the plate is under a LIM long enough for its currents to settle, and the thrust is 0.83 to 0.85 of the model\'s (the two ends of a LIM count for less than')
    log('   its middle, which the model does not have).  By 100 m/s it has fallen to 0.6.  It dips to 0.44 near 300 m/s, where the time under a LIM is about the loop\'s own time, and it')
    log('   stays at 0.6 from 1 km/s up.  So the steady formula is high by about 1.2 at the start of the deployment and by about 1.7 over most of it.')
    log('')
    f_lim = rows[0]['f']
    log('3. What it would mean, if it is right.  At the coil\'s 100 kV the current is the same, so the largest LIM force would be %.2f of the model\'s: %.0f N a site, %.3f N/m, %.1f MN around the ring,' % (
        f_lim, f_lim * fd, f_lim * fd / cfg.LIM_SPACING, f_lim * fd * N_SITES / 1e6))
    log('   %.0f GW at 8,847 m/s, in place of 1.605 N/m, 71.4 MN and 631 GW.  Section 11.6\'s 27 MN and 40 MN are %.0f %% and %.0f %% of that.' % (
        f_lim * fd * N_SITES * V_REL / 1e9, 100 * 27e6 / (f_lim * fd * N_SITES), 100 * 40e6 / (f_lim * fd * N_SITES)))
    log('   This is a check with the model\'s own lumped loop.  It is not a field calculation of the plate, and nothing else in the repository tests the thrust at speed.  [UNVERIFIED]')
    save('partB1.pkl', out)
    log.close()


# =====================================================================================
# Part B item 2: the casing's sliding along the ring with LIMs that brake (FORMULA Y1 = round 36's U1)
# =====================================================================================
def plan_heat(d, a=None, b=None):
    """Heat of the LIMs' even force of a push_plan between the times a and b: plates and cold windings (J), by lim_heat39."""
    t = d['t']
    m = np.ones(t.size, dtype=bool) if a is None else (t >= a) & (t <= b)
    hp, hc = lim_heat39(-d['g'][m])
    return float(hp.sum()) * N_SITES * d['h'], float(hc.sum()) * N_SITES * d['h']


def part_b2():
    log = Log('partB2_sliding_with_braking_lims.txt')
    la = _plan_la(heavy_kw())
    period = 2 * math.pi * math.sqrt(M_CAS / KR)
    B1 = load('partB1.pkl') if os.path.exists(os.path.join(LOGS, 'partB1.pkl')) else dict(loop=[dict(f=0.6)], max_drive=802.5)
    cap_loop = B1['loop'][0]['f'] * B1['max_drive'] / 500.0
    cases = (('LIMs brake at the critical rate (Section 11.6)', CRIT), ('the same held inside 179 GW', P179),
             ('at the critical rate, the LIMs\' limit as the loop check has it (%.2f N/m)' % cap_loop, dict(CRIT, cap=cap_loop)),
             ('at twice the critical rate', dict(CRIT, cd=2 * CD_CRIT)), ('at half the critical rate', dict(CRIT, cd=0.5 * CD_CRIT)),
             ('inside 10 GW (round 36\'s light brake)', r36.brake(10e9)), ('the LIMs do nothing', dict(arr='free')))
    log('Part B item 2 (FORMULA Y1).  The casing as a whole along the ring: the motor pushes it westward while the sled speeds up and eastward while the sled is braked; the reaction')
    log('lines pull it back to its place with %.0f N for each meter it has moved; the LIMs push between the casing and the cable against the casing\'s sliding.' % KR)
    log('The casing: %.3e kg.  Its own period on the reaction lines: %.2f h.  The critical rate: %.3e N s/m.  The launch: release after %.1f s, the sled stands after %.1f s.' % (M_CAS, period / 3600.0, CD_CRIT, la.t_rel, la.t_stop))
    log('LIM force is counted as power at 8,847 m/s: plus drives the cable (drawn from the ring\'s lines), minus brakes it (given to them).  Heat by the LIM model for the even force.')
    log('')
    log('1. One design launch with the braking of its sled, from a ring at rest, followed for 48 hours.')
    log('   %-66s %8s %8s %9s %9s %9s %8s %8s %8s %8s %9s %9s %9s %9s' % ('', 'farthest', 'at', 'back in', 'back in', 'left at', 'LIMs', 'LIMs', 'drive', 'brake', 'drawn', 'given', 'radius at', 'radius,'))
    log('   %-66s %8s %8s %9s %9s %9s %8s %8s %8s %8s %9s %9s %9s %9s' % ('', 'm', 'h', '10 %, h', '1 %, h', '10.6 h, m', 'launch', 'braking', 'GW', 'GW', 'TJ', 'TJ', 'release m', 'largest m'))
    keep = {}
    for name, kw in cases:
        d = r36.push_plan([la], 48 * 3600.0, **kw)
        t, y = d['t'], d['yk']
        i_far = int(np.argmax(np.abs(y)))
        far = abs(y[i_far])

        def back(share):
            late = np.where(np.abs(y) > share * far)[0]
            return t[late[-1]] / 3600.0 if late.size and late[-1] < t.size - 1 else float('nan')
        f = -d['g'] * CIRC
        ml, mb = t <= la.t_rel, (t > la.t_rel) & (t <= la.t_stop)
        pf = r36.plan_figures(d)
        hp, hc = plan_heat(d)
        i_rel = int(round(la.t_rel / d['h']))
        keep[name] = dict(far=far, t_far=t[i_far], back10=back(0.10), back1=back(0.01), at106=float(y[int(round(period / d['h']))]), f_launch=float(np.abs(f[ml]).max()), f_brake=float(np.abs(f[mb]).max()),
                          p_drive=pf['p_max'], p_back=-pf['p_min'], e_drive=pf['e_drive'], e_back=pf['e_back'], x_rel=float(d['x'][i_rel]), x_max=pf['x_max'], plate=hp, cold=hc, speed=pf['speed'], react=pf['react'], v_cable=pf['v_cable'])
        k_ = keep[name]
        log('   %-66s %8.0f %8.2f %9.1f %9.1f %9.1f %8.1f %8.1f %8.0f %8.0f %9.0f %9.0f %+9.2f %+9.2f' % (name, far, t[i_far] / 3600.0, k_['back10'], k_['back1'], k_['at106'], k_['f_launch'] / 1e6, k_['f_brake'] / 1e6,
                                                                                                k_['p_drive'] / 1e9, k_['p_back'] / 1e9, k_['e_drive'] / 1e12, k_['e_back'] / 1e12, k_['x_rel'], k_['x_max']))
    log('   (back in: hours from the start of the launch until the casing stays within that share of its farthest travel.  radius: what the push and the LIMs add to the ring\'s mean radius.)')
    log('   Heat of the LIMs for that one launch, and the casing\'s fastest sliding, the reaction lines\' largest pull, what the cable keeps:')
    for name, kw in cases:
        k_ = keep[name]
        log('   %-66s plates %6.2f TJ, cold windings %6.3f TJ (compressors %6.1f TJ) | %.3f m/s | %5.1f MN | cable %+.5f m/s' % (name, k_['plate'] / 1e12, k_['cold'] / 1e12, k_['cold'] / COP_COLD / 1e12, k_['speed'], k_['react'] / 1e6, k_['v_cable']))
    log('')
    log('   The power of the launch and of the LIMs together (the motor from the launch\'s own run, thrust x speed; plus is drawn from the ring\'s lines):')
    d = r36.push_plan([la], la.t_stop + 3600.0, **CRIT)
    t = d['t']
    push = r36.motor_push([la], T0 * 0 + la.t0 + t)
    v_sled = np.array([float(la.state(la.t0 + x)[0][0]) if hasattr(la.state(la.t0 + x)[0], '__len__') else float(la.state(la.t0 + x)[0]) for x in t[::30]])
    p_motor = push[::30] * v_sled
    p_lim = (-d['g'] * CIRC * V_REL)[::30]
    tt = t[::30]
    for a_, b_, nm in ((0.0, la.t_rel, 'while the launch pushes'), (la.t_rel, la.t_stop, 'while the sled is braked')):
        m = (tt >= a_) & (tt <= b_)
        tot = p_motor[m] + p_lim[m]
        j = int(np.argmax(np.abs(tot)))
        log('   %-26s motor %+7.1f to %+7.1f GW, LIMs %+7.1f to %+7.1f GW, together %+7.1f to %+7.1f GW (largest %.2f h into the launch)' % (
            nm, p_motor[m].min() / 1e9, p_motor[m].max() / 1e9, p_lim[m].min() / 1e9, p_lim[m].max() / 1e9, tot.min() / 1e9, tot.max() / 1e9, tt[m][j] / 3600.0))
    keep['together'] = dict(t=tt, motor=p_motor, lim=p_lim)
    log('')
    log('2. Seven design launches a day (3.43 h apart) for ten days, and two a day 10.62 h apart for fifteen days.  The last day of each:')
    log('   %-66s | %-58s | %-58s' % ('', 'seven a day', 'two launches 10.62 h apart'))
    log('   %-66s | %9s %9s %7s %7s %9s %9s | %9s %9s %7s %7s %9s %9s' % ('', 'place m', 'swing m', 'drive', 'brake', 'through', 'heat, GW', 'place m', 'swing m', 'drive', 'brake', 'through', 'heat, GW'))
    log('   %-66s | %9s %9s %7s %7s %9s %9s | %9s %9s %7s %7s %9s %9s' % ('', '(mean)', '', 'GW', 'GW', 'TJ a day', 'cold work', '(mean)', '', 'GW', 'GW', 'TJ a day', 'cold work'))
    for name, kw in cases:
        cells = []
        for gap, days in ((r36.GAP_T, 10), (GAP106, 15)):
            las = [r34.heavy(t0=i * gap, **r35.LEAD) for i in range(int(days * 86400.0 / gap) + 1)]
            d = r36.push_plan(las, days * 86400.0, h=4.0, **kw)
            a_, b_ = (days - 1) * 86400.0, days * 86400.0
            pf = r36.plan_figures(d, a_, b_)
            m = (d['t'] >= a_) & (d['t'] <= b_)
            hp, hc = plan_heat(d, a_, b_)
            keep[name]['%.0f' % gap] = dict(mean=float(d['yk'][m].mean()), swing=float(d['yk'][m].max() - d['yk'][m].min()), travel=pf['travel'], p_drive=pf['p_max'], p_back=-pf['p_min'], e=pf['e_drive'] + pf['e_back'],
                                            plate=hp, cold=hc, f=pf['f_max'], x=float(d['x'][m].mean()), xr=(float(d['x'][m].min()), float(d['x'][m].max())), gain=float(-np.sum(d['g'][m]) * d['h'] / M_CABLE))
            k_ = keep[name]['%.0f' % gap]
            cells.append('%9.0f %9.0f %7.0f %7.0f %9.0f %9.2f' % (k_['mean'], k_['swing'], k_['p_drive'] / 1e9, k_['p_back'] / 1e9, k_['e'] / 1e12, (hc / COP_COLD) / 86400.0 / 1e9))
        log('   %-66s | %s | %s' % (name, cells[0], cells[1]))
    log('   (place: where the casing sits along the ring on the average, plus westward.  swing: how far it moves in the day.  through: the energy the LIMs pass in the day, driving and braking added.')
    log('    heat: the compressor power for the cold windings\' loss, as a mean over the day.)')
    log('')
    log('3. Design launches at other even spacings, each with its sled braked, the LIMs at the critical rate: the casing\'s farthest travel from its place on the tenth day.')
    log('   %-18s %s' % ('launches apart, h', ''.join('%9.2f' % gh for gh in (3.43, 5.31, 8.0, 10.63, 12.0, 24.0))))
    for name, kw in (cases[0], cases[1], cases[2]):
        cells = []
        for gh in (3.43, 5.31, 8.0, 10.63, 12.0, 24.0):
            gap = gh * 3600.0
            las = [r34.heavy(t0=i * gap, **r35.LEAD) for i in range(int(11 * 86400.0 / gap) + 1)]
            d = r36.push_plan(las, 10 * 86400.0, h=4.0, **kw)
            m = d['t'] >= 9 * 86400.0
            cells.append('%9.0f' % (np.abs(d['yk'][m] - d['yk'][m].mean()).max() + abs(d['yk'][m].mean())))
        log('   %-66s' % name)
        log('   %-18s %s' % ('  farthest, m', ''.join(cells)))
    save('partB2.pkl', keep)
    log.close()


PARTS.update(B1=part_b1, B2=part_b2)


# =====================================================================================
# Reading the ring runs: Parts A, B item 3 and C
# =====================================================================================
def have(tag):
    return os.path.exists(os.path.join(LOGS, 'run_%s.pkl' % tag))


def span(r, key, a, b, f=np.max, absolute=True):
    return r36.span(r, key, a, b, f, absolute)


def ring_at(r, t_snap, th_sled):
    """From a picture of the ring: the casing's distance from its design circle (m, outward plus) at the sled, on the far
    side, and its smallest and largest around the ring."""
    ks = sorted(r['snaps'])
    if not ks:
        return None
    key = min(ks, key=lambda x: abs(x - t_snap))
    u = np.asarray(r['snaps'][key]['u'])
    nk = u.size
    j = int(round(th_sled / (2 * math.pi) * nk - 0.5)) % nk
    w = max(1, nk // 180)                               # a mean over 2 degrees
    at = lambda i: float(np.mean(u[(i + np.arange(-w, w + 1)) % nk]))
    deg = lambda i: float(((i - j) * 360.0 / nk + 180.0) % 360.0 - 180.0)          # degrees ahead of the sled (the way it travels)
    return dict(sled=at(j), far=at((j + nk // 2) % nk), lo=float(u.min()), hi=float(u.max()), mean=float(u.mean()), t=key, lo_deg=deg(int(np.argmin(u))), hi_deg=deg(int(np.argmax(u))))


def release_row(r, la, t_start, a, b, name, log):
    """One launch of a run: the ring at its release, the gap, the lines and the LIMs through it."""
    rel = t_start + la.t_rel
    th = float(la.force(np.array([rel - 5.0 - t_start + la.t0]))[1][0]) if hasattr(la, 'force') else 0.0
    c = r['modes']
    i = int(np.argmin(np.abs(r['t'] - rel)))
    ten = r['ten'][i] - r['tension0']
    pic = ring_at(r, rel - 5.0, th)
    m = (r['t'] > a) & (r['t'] <= b)
    e = {k: (r[k][m][-1] - r[k][m][0]) for k in ('e_drive', 'e_back', 'e_plate', 'e_hyst')}
    out = dict(name=name, mean_r=float(c[i, 0]), plan_r=float(r['plan_modes'][i, 0]), off=float(c[i, 1]), oval=float(c[i, 2]), three=float(c[i, 3]), ten=float(ten), pic=pic,
               mean_r_max=float(c[m, 0].max()), mean_r_min=float(c[m, 0].min()), off_max=float(c[m, 1].max()), oval_max=float(c[m, 2].max()), ten_max=float((r['ten'][m] - r['tension0']).max()),
               gap_far=(span(r, 'gap_far', a, rel - 600), span(r, 'gap_far', rel - 600, rel + 600), span(r, 'gap_far', rel + 600, b)),
               gap_near=(span(r, 'gap_near', a, rel - 600), span(r, 'gap_near', rel - 600, rel + 600), span(r, 'gap_near', rel + 600, b)),
               dep_far=span(r, 'dep_far', a, b), ds=(float(r['ds0'][m].min()), float(r['ds0'][m].max())), v0=span(r, 'v0_max', a, b), react=span(r, 'f_react', a, b),
               f_net=span(r, 'f_net_max', a, b), p_drive=span(r, 'p_drive_max', a, b), p_back=span(r, 'p_back_max', a, b), f_loc=span(r, 'f_loc_max', a, b), **e)
    if 'pl_max' in r:
        out.update(pl_max=span(r, 'pl_max', a, b, absolute=False), pl_min=span(r, 'pl_min', a, b, np.min, absolute=False), n_full=int(span(r, 'n_full', a, b)), n_slack=int(span(r, 'n_slack', a, b)),
                   clip=span(r, 'clip', a, b))
    if log is not None:
        log('   %s%s' % (name, '' if r['ok'] else '   STOPPED at %.0f s' % r['t_stop']))
        log('      the ring at the release: mean radius %+.2f m (plan %+.2f), off-center %.2f m, oval %.2f m, three waves %.2f m | cable tension %+.1f MN (%+.4f %%)'
            % (out['mean_r'], out['plan_r'], out['off'], out['oval'], out['three'], ten / 1e6, 100 * ten / r['tension0']))
        if pic:
            log('      the casing from its design circle 5 s before the release: %+.1f m at the sled, %+.1f m on the far side, %+.1f to %+.1f m around the ring (the lowest %+.0f degrees from the sled, the highest %+.0f)'
                % (pic['sled'], pic['far'], pic['lo'], pic['hi'], pic['lo_deg'], pic['hi_deg']))
        log('      largest through this launch: mean radius %+.2f to %+.2f m, off-center %.2f m, oval %.2f m, tension %+.1f MN' % (out['mean_r_min'], out['mean_r_max'], out['off_max'], out['oval_max'], out['ten_max'] / 1e6))
        log('      gap error away from the sleds (near them), mm: up to 10 min before the release %.2f (%.2f) | around it %.2f (%.2f) | after it %.2f (%.2f) | casing off its planned height, away from the sleds %.1f mm'
            % (1e3 * out['gap_far'][0], 1e3 * out['gap_near'][0], 1e3 * out['gap_far'][1], 1e3 * out['gap_near'][1], 1e3 * out['gap_far'][2], 1e3 * out['gap_near'][2], 1e3 * out['dep_far']))
        if 'pl_max' in out:
            log('      the lines at a place: pull between %.3f and %.3f MN | at full pull at up to %d places, slack at up to %d | cut by the limits by up to %.3f MN'
                % (out['pl_min'] / 1e6, out['pl_max'] / 1e6, out['n_full'], out['n_slack'], out['clip'] / 1e6))
        log('      casing along the ring %.0f to %.0f m (plus eastward), fastest %.3f m/s | reaction lines %.1f MN | LIMs on the casing as a whole up to %.1f MN, at one place %.3f N/m'
            % (out['ds'][0], out['ds'][1], out['v0'], out['react'] / 1e6, out['f_net'] / 1e6, out['f_loc']))
        log('      LIMs drive the cable with up to %.0f GW and brake it with up to %.0f GW (all sites added) | drawn %.0f TJ, given back %.0f TJ | heat: plates %.2f TJ, cold windings %.3f TJ (compressors %.1f TJ)'
            % (out['p_drive'] / 1e9, out['p_back'] / 1e9, out['e_drive'] / 1e12, out['e_back'] / 1e12, out['e_plate'] / 1e12, out['e_hyst'] / 1e12, out['e_hyst'] / COP_COLD / 1e12))
    return out


def places_summary(r, log):
    """What the whole run asked of the lines at each place."""
    if 'place_max' not in r:
        return None
    pmax, pmin, wmax, wmin = (np.asarray(r[k]) for k in ('place_max', 'place_min', 'want_max', 'want_min'))
    n = pmax.size
    Lp = CIRC / n
    stn = np.asarray(r['st_place_max']), np.asarray(r['st_place_min'])
    need = float(wmax.max() - min(wmin.min(), 0.0))
    out = dict(n=n, full=r['full'], stand=r['stand'], kg=r['full'] / Lp * KG_PER_N, range_max=float((pmax - pmin).max()), range_mean=float((pmax - pmin).mean()), pull_max=float(pmax.max()), pull_min=float(pmin.min()),
               want_max=float(wmax.max()), want_min=float(wmin.min()), t_full=float(np.asarray(r['t_full']).max()), n_ever_full=int((wmax >= r['full']).sum()), t_slack=float(np.asarray(r['t_slack']).max()),
               n_ever_slack=int((wmin <= 0).sum()), st_up=float(stn[0].max()), st_down=float(stn[1].min()), need=need, kg_need=need / Lp * KG_PER_N)
    if log is not None:
        log('   the lines over the whole run: %d places, %.1f km apart; full pull of a place %.3f MN (%.2f kg of line for each meter of ring, %.1f lines of the trolley size at a place), standing at %.3f MN'
            % (n, Lp / 1e3, out['full'] / 1e6, out['kg'], out['full'] / (r34.A_15MM / r35.taper_line()['a_top']), out['stand'] / 1e6))
        log('      pull at a place: %.3f to %.3f MN; the range of one place is %.3f MN at the most and %.3f MN as a mean over the places' % (out['pull_min'] / 1e6, out['pull_max'] / 1e6, out['range_max'] / 1e6, out['range_mean'] / 1e6))
        log('      of that, the holding work asks between %.3f MN less and %.3f MN more than the place stands at' % (-out['st_down'] / 1e6, out['st_up'] / 1e6))
        log('      asked for in all: %.3f to %.3f MN | %d places were asked for more than their full pull, the longest for %.0f s | %d places were asked to go below slack, the longest for %.0f s'
            % (out['want_min'] / 1e6, out['want_max'] / 1e6, out['n_ever_full'], out['t_full'], out['n_ever_slack'], out['t_slack']))
        log('      a line that gives everything asked needs a swing of %.3f MN at a place: %.2f kg for each meter of ring' % (need / 1e6, out['kg_need']))
    return out


def part_a1():
    log = Log('partA1_one_set_of_lines.txt')
    la = _plan_la(heavy_kw(unload=600.0))
    Z30, p0 = book_zone()
    log('Part A item 1 (SIM, the ring of %d masses, 25.0 km apart).  One set of vertical lines at %d places, %.1f km apart, doing both jobs: the launch lines\' pull (the sled\'s whole outward pull,' % (N_RING, PLACES, L_PLACE / 1e3))
    log('spread evenly over a zone of %.0f km centered on the sled, following the sled at once, %.1f N/m at the release) and the holding work of round 33\'s controller (the mean radius and the' % (Z30 / 1e3, p0))
    log('shapes of 1 to 20 waves, acting at once: the actuators are at the tops of the lines).  Both come onto the casing at the same places and are added there.  The lines of a place stand')
    log('at %.3f MN, cannot go below slack and cannot pull more than %.3f MN, which is %.1f kg of line for each meter of ring.  Six spacecraft of 5,000 t stand on the ring.' % (STAND / 1e6, FULL / 1e6, KG_BOOK))
    log('The motor\'s push is on the casing and in the plan; the reaction lines carry it; the LIMs brake the casing\'s sliding at the critical rate of Section 11.6.')
    out = {}
    for tag, n_l, gap, title in (('day7', 7, GAP7, 'A day of seven design launches, %.2f h apart' % (GAP7 / 3600.0)), ('two106', 2, GAP106, 'Two design launches %.2f h apart' % (GAP106 / 3600.0))):
        log('')
        log('==== %s ====' % title)
        if not have(tag):
            log('   not run'); continue
        r = get(tag)
        log('   (%s; %.0f min of computing)' % (r['name'], r['wall'] / 60.0))
        rows = []
        for i in range(n_l):
            a, b = T0 + i * gap, min(T0 + (i + 1) * gap, r['t'][-1])
            if r['t'][-1] > a + la.t_rel:
                rows.append(release_row(r, la, a, a, b, 'launch %d' % (i + 1), log))
        ps = places_summary(r, log)
        m = r['t'] > T0
        log('   the whole run: casing along the ring %.0f to %.0f m | LIMs drive up to %.0f GW, brake up to %.0f GW | drawn %.0f TJ, given back %.0f TJ | mean radius off its plan up to %.2f m | largest gap error away from the sleds %.2f mm'
            % (r['ds0'][m].min(), r['ds0'][m].max(), r['p_drive_max'][m].max() / 1e9, r['p_back_max'][m].max() / 1e9, (r['e_drive'][m][-1] - r['e_drive'][m][0]) / 1e12, (r['e_back'][m][-1] - r['e_back'][m][0]) / 1e12,
               np.abs(r['modes'][m, 0] - r['plan_modes'][m, 0]).max(), 1e3 * r['gap_far'][m].max()))
        out[tag] = dict(rows=rows, places=ps, wall=r['wall'], t_end=float(r['t'][-1]), e_drive=float(r['e_drive'][m][-1] - r['e_drive'][m][0]), e_back=float(r['e_back'][m][-1] - r['e_back'][m][0]),
                        e_plate=float(r['e_plate'][m][-1] - r['e_plate'][m][0]), e_hyst=float(r['e_hyst'][m][-1] - r['e_hyst'][m][0]), p_drive=float(r['p_drive_max'][m].max()), p_back=float(r['p_back_max'][m].max()),
                        hours=float((r['t'][-1] - T0) / 3600.0))
    save('partA1.pkl', out)
    log.close()


def part_a2():
    log = Log('partA2_spacing.txt')
    la = _plan_la(heavy_kw())
    log('Part A item 2 (SIM, the ring of %d masses).  The cargo launch at 30 km/s with one set of lines doing both jobs, the same line for each meter of ring (%.1f kg/m), at other spacings.' % (N_RING, KG_BOOK))
    log('LIMs at the critical rate.  No spacecraft standing.  Gap error away from the sled (near it), mm, in the launch up to 10 min before the release, around the release, and after it.')
    log('   %-10s %-10s %12s | %-18s %-18s %-18s | %12s %10s %12s %12s' % ('places', 'km apart', 'full pull', 'launch', 'around release', 'after', 'pull at a', 'places at', 'cut by the', 'casing off'))
    log('   %-10s %-10s %12s | %-18s %-18s %-18s | %12s %10s %12s %12s' % ('', '', 'MN a place', '', '', '', 'place, MN', 'full pull', 'limits, MN', 'its plan, mm'))
    out = {}
    for tag, pl in (('space_1778', 1778), ('cargo_crit', 889), ('space_445', 445), ('space_296', 296)):
        if not have(tag):
            log('   %-10d %-10.1f not run' % (pl, CIRC / pl / 1e3)); continue
        r = get(tag)
        row = release_row(r, la, T0, T0, r['t'][-1], tag, None)
        ps = places_summary(r, None)
        out[tag] = dict(row=row, places=ps, ok=bool(r['ok']), t_stop=r.get('t_stop'))
        log('   %-10d %-10.1f %12.3f | %-18s %-18s %-18s | %12.3f %10d %12.3f %12.1f%s' % (pl, CIRC / pl / 1e3, ps['full'] / 1e6, '%.2f (%.2f)' % (1e3 * row['gap_far'][0], 1e3 * row['gap_near'][0]),
                                                                            '%.2f (%.2f)' % (1e3 * row['gap_far'][1], 1e3 * row['gap_near'][1]), '%.2f (%.2f)' % (1e3 * row['gap_far'][2], 1e3 * row['gap_near'][2]),
                                                                            ps['pull_max'] / 1e6, ps['n_ever_full'], row['clip'] / 1e6, 1e3 * row['dep_far'], '' if r['ok'] else '   the run STOPPED at %.0f s' % r['t_stop']))
    log('   Round 36 Part C item 4 (launch lines alone at single places, 48 holding stations beside them, ring of 1,440 masses): 31 and 62 km apart 1.1, 8.1 to 8.2, 4.3 mm; 124 km apart 9.6, 15.0, 14.9 mm;')
    log('   247 km apart 125, 166, 196 mm.  Round 36 Part B: the holding work alone needs 72 to 96 places (460 to 620 km apart) and gains nothing from more.')
    save('partA2.pkl', out)
    log.close()


def part_a3():
    log = Log('partA3_lighter_launches.txt')
    Z30, p0 = book_zone()
    cl = {c['name']: c for c in classes()}
    book = {'Transfer to geosynchronous orbit': (57.5, 1.8, 0.3), 'Transfer to the Moon': (78.1, 3.1, 0.5), 'Mars, minimum energy': (93.7, 4.2, 0.7), 'Mars, fast transit': (127.0, 7.0, 1.0)}
    log('Part A item 3 (SIM, the ring of %d masses).  Table 11.4\'s four lighter launches with the one set of lines at %d places (%.1f kg/m): the 5,000 t spacecraft on the 10 km sled.' % (N_RING, PLACES, KG_BOOK))
    log('The lines pull %.1f N/m over a zone as long as the sled\'s pull needs.  LIMs at the critical rate.  No spacecraft standing.' % p0)
    out = {}
    for name, vs in LIGHT:
        tag = 'light_%d' % round(vs / 100)
        log('')
        if not have(tag):
            log('   %s: not run' % name); continue
        r = get(tag)
        ld = launch_kw(vs)
        ll = _plan_la(ld)
        F = ll.m * ((ll.v_end + V_CASING) ** 2 / R_RING - G_RING)
        row = release_row(r, ll, T0, T0, r['t'][-1], '%s: release at %.2f km/s in space after %.1f min, outward pull %.1f MN, zone %.0f km (%d places)' % (name, vs / 1e3, ll.t_rel / 60.0, F / 1e6, F / p0 / 1e3, round(F / p0 / L_PLACE)), log)
        pic600 = ring_at(r, T0 + ll.t_rel - 600.0, 0.0)
        u3 = r36.zone_shape(ll.v_end, F, F / p0)[1]
        u0 = r36.zone_shape(ll.v_end, F, 0.0)[1]
        pic = row['pic']
        moved = max(abs(pic['lo']), abs(pic['hi'])) if pic else float('nan')
        moved_m = max(abs(pic['lo'] - pic['mean']), abs(pic['hi'] - pic['mean'])) if pic else float('nan')
        out[name] = dict(row=row, F=F, zone=F / p0, moved=moved, moved_less_mean=moved_m, formula=float(max(u3.max(), -u3.min())), formula_none=float(np.abs(u0).max()), book=book[name])
        log('      movement of the casing at the release: %.2f m at the most from its design circle, %.2f m with the mean radius taken out | Table 11.4: about %.1f m | the steady formula on the ring: %.2f m with the lines, %.1f m without'
            % (moved, moved_m, book[name][2], out[name]['formula'], out[name]['formula_none']))
    save('partA3.pkl', out)
    log.close()


def part_c1():
    log = Log('partC1_heaviest_launch_with_lines_and_brake.txt')
    la = _plan_la(heavy_kw())
    Z30, p0 = book_zone()
    B2 = load('partB2.pkl') if os.path.exists(os.path.join(LOGS, 'partB2.pkl')) else {}
    log('Part C (SIM).  The cargo launch at 30 km/s with the launch lines pulling and the LIMs braking the casing\'s sliding.  One launch from a ring at rest, no spacecraft standing,')
    log('followed until an hour after the sled stands.  The launch lines: the sled\'s whole outward pull over a zone of %.0f km, %.1f N/m at the release.' % (Z30 / 1e3, p0))
    out = {}
    for tag in ('cargo_crit', 'cargo_179', 'cargo_crit_even', 'cargo_179_even', 'cargo_10_even'):
        log('')
        if not have(tag):
            log('   %s: not run' % tag); continue
        r = get(tag)
        row = release_row(r, la, T0, T0, r['t'][-1], '%s  (%d masses, %.0f min of computing)' % (r['name'], r['nk'], r['wall'] / 60.0), log)
        th = 0.0
        p600 = ring_at(r, T0 + la.t_rel - 600.0, float(la.force(np.array([la.t0 + la.t_rel - 600.0]))[1][0]))
        if p600:
            log('      10 min before the release: %+.1f m at the sled, %+.1f m on the far side, %+.1f to %+.1f m around the ring (the lowest %+.0f degrees from the sled, the highest %+.0f)'
                % (p600['sled'], p600['far'], p600['lo'], p600['hi'], p600['lo_deg'], p600['hi_deg']))
        ml = (r['t'] > T0) & (r['t'] <= T0 + la.t_rel)
        mb = (r['t'] > T0 + la.t_rel) & (r['t'] <= T0 + la.t_stop)
        log('      LIMs on the casing as a whole: up to %.1f MN while the launch pushes, up to %.1f MN while the sled is braked | driving up to %.0f GW, braking up to %.0f GW'
            % (r['f_net_max'][ml].max() / 1e6, r['f_net_max'][mb].max() / 1e6, r['p_drive_max'][ml].max() / 1e9, r['p_back_max'][mb].max() / 1e9))
        ps = places_summary(r, log)
        out[tag] = dict(row=row, p600=p600, places=ps, nk=int(r['nk']), f_launch=float(r['f_net_max'][ml].max()), f_brake=float(r['f_net_max'][mb].max()))
    if have('cargo_crit_pics'):
        r = get('cargo_crit_pics')
        rel = T0 + la.t_rel
        rows = []
        for ts in sorted(r['snaps']):
            p = ring_at(r, ts, float(la.force(np.array([ts - T0 + la.t0]))[1][0]))
            rows.append((ts - rel, p['sled'], p['far'], p['lo'], p['hi'], p['lo_deg'], p['hi_deg']))
        rows = np.array(rows)
        log('')
        log('   The first case again with a picture of the ring every minute for the last 90 minutes of the launch (%d pictures).  The casing from its design circle, m, outward plus:' % len(rows))
        log('   %-16s %10s %12s %22s %22s' % ('before release', 'at the sled', 'far side', 'lowest (deg from sled)', 'highest (deg from sled)'))
        for k in list(range(0, len(rows) - 1, 10)) + [len(rows) - 1]:
            log('   %-16s %+10.1f %+12.1f %+14.1f (%+4.0f) %+15.1f (%+4.0f)' % ('%.0f min' % (-rows[k, 0] / 60.0) if rows[k, 0] < -30 else '5 s', rows[k, 1], rows[k, 2], rows[k, 3], rows[k, 5], rows[k, 4], rows[k, 6]))
        i, j = int(np.argmax(rows[:, 4])), int(np.argmin(rows[:, 3]))
        log('   largest outside: %.1f m, %.0f s before the release, %+.0f degrees from the sled | largest inside: %.1f m, %.0f s before, %+.0f degrees | at the sled %.1f to %.1f m | on the far side %.1f to %.1f m'
            % (rows[i, 4], -rows[i, 0], rows[i, 6], rows[j, 3], -rows[j, 0], rows[j, 5], rows[:, 1].min(), rows[:, 1].max(), rows[:, 2].min(), rows[:, 2].max()))
        out['pics'] = dict(hi=float(rows[i, 4]), hi_t=float(rows[i, 0]), hi_deg=float(rows[i, 6]), lo=float(rows[j, 3]), lo_t=float(rows[j, 0]), sled=(float(rows[:, 1].min()), float(rows[:, 1].max())),
                           far=(float(rows[:, 2].min()), float(rows[:, 2].max())))
    log('')
    if B2:
        k = B2.get('LIMs brake at the critical rate (Section 11.6)')
        k2 = B2.get('the same held inside 179 GW')
        if k:
            log('By formula (Part B item 2): the brake at the critical rate adds %+.2f m to the mean radius at the release (%+.2f m at the most); inside 179 GW %+.2f m.' % (k['x_rel'], k['x_max'], k2['x_rel']))
    log('The book session\'s arithmetic: about 14 m larger at the release; the casing about 19 m inside its circle at the sled and about 26 m outside on the far side; tension up by about 54 MN (0.008 %).')
    save('partC1.pkl', out)
    log.close()


def part_b3():
    log = Log('partB3_power_for_the_shapes.txt')
    import lim_config as cfg
    log('Part B item 3.  The power that the LIMs pass each way to keep every stretch of casing at its place along the ring (SIM for the powers, FORMULA Y4 for the losses and the lines).')
    A1 = load('partA1.pkl') if os.path.exists(os.path.join(LOGS, 'partA1.pkl')) else {}
    C1 = load('partC1.pkl') if os.path.exists(os.path.join(LOGS, 'partC1.pkl')) else {}
    B2 = load('partB2.pkl') if os.path.exists(os.path.join(LOGS, 'partB2.pkl')) else {}
    B1 = load('partB1.pkl') if os.path.exists(os.path.join(LOGS, 'partB1.pkl')) else {}
    out = {}
    log('')
    log('1. What the runs of this round pass, with the brake at the critical rate in them (all sites added; driving is power the LIMs draw, braking is power they take out of the cable):')
    for tag, nm in (('day7', 'the day of seven launches'), ('two106', 'two launches 10.62 h apart')):
        d = A1.get(tag)
        if not d:
            continue
        ev = B2.get('LIMs brake at the critical rate (Section 11.6)', {}).get('%.0f' % (r36.GAP_T if tag == 'day7' else GAP106))
        log('   %-30s driving up to %.0f GW, braking up to %.0f GW; over the %.1f h of the run %.0f TJ drawn and %.0f TJ taken out, a mean of %.1f and %.1f GW'
            % (nm, d['p_drive'] / 1e9, d['p_back'] / 1e9, d['hours'], d['e_drive'] / 1e12, d['e_back'] / 1e12, d['e_drive'] / (d['hours'] * 3600) / 1e9, d['e_back'] / (d['hours'] * 3600) / 1e9))
        if ev:
            log('   %-30s of which the brake on the casing as a whole, by formula in a steady day: up to %.0f GW driving and %.0f GW braking, %.0f TJ a day both ways together' % ('', ev['p_drive'] / 1e9, ev['p_back'] / 1e9, ev['e'] / 1e12))
        out[tag] = d
    log('   Round 36 (the same day with no push along the ring at all, 720 masses): 58 GW driving and 70 GW braking at the most, 3,098 TJ drawn and 3,093 TJ taken out in 30 hours, 29 GW each way as a mean.')
    log('   That part is the hold of every stretch at its place; it comes from the casing\'s weight on a ring that is tens of meters off-center (round 36, U5).')
    log('')
    log('2. With real braking LIMs (Part B item 1).  A site that brakes gives the ring\'s lines %.1f %% of the mechanical power it takes out of the cable; a site that drives draws %.1f %% of what it puts in.' % (
        100 * cfg.LIM_EFF * cfg.INV_EFF * (1 - 36.0 / V_REL), 100 / (cfg.LIM_EFF * cfg.INV_EFF) * (1 + 36.0 / V_REL)))
    log('   (The model\'s two blanket efficiency factors, %.2f and %.2f, both ways, and the plate\'s heat, thrust x slip, 0.4 %%.  The windings\' own loss is under 0.1 %%.)' % (cfg.LIM_EFF, cfg.INV_EFF))
    for p_each in (30e9, 40e9):
        draw = p_each / (cfg.LIM_EFF * cfg.INV_EFF) * (1 + 36.0 / V_REL)
        back = p_each * cfg.LIM_EFF * cfg.INV_EFF * (1 - 36.0 / V_REL)
        log('   %.0f GW each way at the cable: the sites that drive draw %.1f GW, the sites that brake give %.1f GW, and %.1f GW is lost on the way through, nearly all of it in the two factors.' % (p_each / 1e9, draw / 1e9, back / 1e9, (draw - back) / 1e9))
    log('   So the energy does not cancel at the lines: passing 30 to 40 GW each way costs 9 to 12 GW, if the model\'s factors are right.  They are round numbers in lim_config.py and are not derived there.  [UNVERIFIED]')
    log('')
    log('3. How the power gets from the sites that brake to the sites that drive.  The sites that brake are on one side of the ring and the sites that drive on the other, a quarter to half of the')
    log('   ring apart.  Table 8.1 sizes the ring\'s HVDC lines to carry the design\'s peak flow of 257 GW over a quarter of the ring, 11,118 km, with a loss of 5 %.  For a flow P over the same distance')
    log('   the loss is 5 % x P / 257 GW of P when the lines carry nothing else:')
    for p_each in (30e9, 40e9, 95e9, 130e9, 240e9, 352e9):
        log('   %5.0f GW: %.2f %% of it, %.2f GW; on top of a full 257 GW flowing the same way it adds up to %.1f GW of loss' % (p_each / 1e9, 5 * p_each / 257e9, 0.05 * p_each / 257e9 * p_each / 1e9, 0.05 * ((257e9 + p_each) ** 2 - 257e9 ** 2) / 257e9 / 1e9))
    log('   The brake on the casing as a whole is different: every site does the same thing at the same time, so its power does not travel along the ring.  It comes from the ring\'s own')
    log('   generation and the motor\'s supply while the launch pushes, and goes where the sled\'s braking power goes while the sled is braked (Part B item 2 has the two together).')
    save('partB3.pkl', out)
    log.close()


PARTS.update(A1=part_a1, A2=part_a2, A3=part_a3, C1=part_c1, B3=part_b3)


PARTS = {k: PARTS[k] for k in ('RUN', 'B1', 'B2', 'A1', 'A2', 'A3', 'C1', 'B3')}       # B3 reads what A1, B1, B2 and C1 keep

if __name__ == '__main__':
    args = [a for a in sys.argv[1:] if not a.startswith('--')] or [p for p in PARTS if p != 'RUN']
    quick = '--quick' in sys.argv
    only = [a[len('--only='):].split(',') for a in sys.argv[1:] if a.startswith('--only=')]
    for a in args:
        if a == 'RUN':
            part_run(quick=quick, only=only[0] if only else None)
        else:
            PARTS[a]()
