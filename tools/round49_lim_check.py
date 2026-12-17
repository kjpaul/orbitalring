#!/usr/bin/env python3
"""
Round 49: the reaction plate of the ring's LIMs checked by an independent method, and the ways back to a deployment of about a year.
Book: Orbital Ring Engineering, Volume I: Chapters 9, 11, 14 and 16 (a study; no default is changed, the book is not edited).
Run: python tools/round49_lim_check.py TABLES [case ...]   the plate's thrust and heat for each case (kept in runs/round49_logs/tables/)
     python tools/round49_lim_check.py RUN [case ...]      the deployment runs at the full time step (kept in runs/round49_logs/deploy_*/)
     python tools/round49_lim_check.py A2 A3 A4 A5 A6 B C1 C2 C3   the parts (logs in runs/round49_logs/)
Environment: ORBITAL_RING_ALT_KM, ORBITAL_RING_CABLE, ORBITAL_RING_HW_KGM (ring_altitude.py); R49_NPROC (runs at a time, default 4)

Brief: Vol_III/Claude_Code_instructions_round49_lim_plate_independent_check_2026-12-15.md.
Report: docs/round49_lim_plate_independent_check_2026-12.md.  Formulas: docs/round49_derivations_2026-12.md.
Solver: tools/round49_plate.py.  No existing file is changed: the deployment tool (lim_simulation.py) is run from here with the
plate's thrust and heat put in from outside, and with its slip rule sent to the plate's best slip (ctrl='best') or left (ctrl='as is').
"""
import os as _os, sys as _sys
ROOT = _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))
_sys.path.insert(0, ROOT); _sys.path.insert(0, _os.path.join(ROOT, 'tools'))
import json, math, os, subprocess, sys, time
import numpy as np

LOGS = os.path.join(ROOT, 'runs', 'round49_logs')
TABS = os.path.join(LOGS, 'tables')
os.makedirs(TABS, exist_ok=True)
MU0 = 4e-7 * math.pi
V_END = 8847.0            # m/s, the plate past the casing at the end of the deployment
I_END = 104.8             # A, the book's coil current there (100 kV)
SLIP_END = 36.7           # m/s, the book's slip there
T_END = 250.0             # K, the plate's temperature taken for the end (as rounds 39 and 41)
N_LIM = 177892
RHO = dict(al=(2.65e-8, 3.663e-3), tial=(7.5e-7, 1.2e-3))     # lim_config: ohm m at 293 K, and its rise for each kelvin
CUT = dict(ny=24, nz=8, y1=0.01, z1=0.005)
KMAX = 16.0


def rho_at(mat, T):
    r, a = MATERIALS[mat]['rho'], MATERIALS[mat]['alpha']
    return r * (1 + a * (T - 293.0))


MATERIALS = {
    'al': dict(rho=2.65e-8, alpha=3.663e-3, density=2700.0, cp=900.0, k=205.0, em=0.85),                    # lim_config's aluminum
    'tial': dict(rho=7.5e-7, alpha=1.2e-3, density=3900.0, cp=570.0, k=15.0, em=0.60),                      # lim_config's gamma titanium aluminide
    'a6101': dict(rho=3.08e-8, alpha=3.7e-3, density=2700.0, cp=900.0, k=205.0, em=0.85),                   # 6101-T6: Bronmetal's table (round 49 report)
    'a6061': dict(rho=4.0e-8, alpha=2.85e-3, density=2700.0, cp=900.0, k=152.0, em=0.85),                   # 6061-T6: NASA 19720022808; the slope of pure aluminum, 1.14e-10 a kelvin [DERIVED]
}


def case(**kw):
    c = dict(mat='al', w=1.2, d=0.2, w_coil=2.0, tau_p=100.0, n_p=3.0, n_turns=165, wave='spread', ctrl='best', slip_max=200.0, layers=None, t_max=500.0, w_mid=None, cold300=False, model=4)
    c.update(kw)
    return c


# wave: 'sine' round 41's even wave; 'sharp' the coils with their ends turned flat as the sheet is; 'spread' the turns' ends laid out over a third of a pole pitch
CASES = {
    'tial_sharp': case(mat='tial', wave='sharp'),
    'tial_spread': case(mat='tial'),
    'tial_spread_s1000': case(mat='tial', slip_max=1000.0),
    'al_sine_asis': case(wave='sine', ctrl='as is'),
    'al_sine': case(wave='sine'),
    'al_sharp': case(wave='sharp'),
    'al_300': case(),
    'al_350': case(n_p=3.5),
    'al_400': case(n_p=4.0),
    'al_500': case(n_p=5.0),
    'tial_p10': case(mat='tial', tau_p=10.0, n_p=30.0),
    'tial_p20': case(mat='tial', tau_p=20.0, n_p=15.0),
    'tial_p50': case(mat='tial', tau_p=50.0, n_p=6.0),
    'tial_p10_400': case(mat='tial', tau_p=10.0, n_p=40.0),
    'tial_p20_400': case(mat='tial', tau_p=20.0, n_p=20.0),
    'tial_p10_400_T400': case(mat='tial', tau_p=10.0, n_p=40.0, t_max=400.0),
    'tial_w24': case(mat='tial', w=2.4, w_coil=3.0),
    'tial_w32': case(mat='tial', w=3.2, w_coil=4.0),
    'two_50': case(layers=('al', 0.05, 'tial')),
    'two_100': case(layers=('al', 0.10, 'tial')),
    # the leading cases and the book's own run again, with the heat leak into the bearing's cold coils following the cable's temperature
    'book_c': case(mat='tial', cold300=True, model=1, ctrl='as is'),
    'al_400_c': case(n_p=4.0, cold300=True),
    'al_400_narrow_c': case(n_p=4.0, w_mid=1.33, cold300=True),
    'a6061_400_T400_c': case(mat='a6061', n_p=4.0, t_max=400.0, cold300=True),
    'tial_p10_T400_c': case(mat='tial', tau_p=10.0, n_p=30.0, t_max=400.0, cold300=True),
    'tial_p10_400_T400_c': case(mat='tial', tau_p=10.0, n_p=40.0, t_max=400.0, cold300=True),
    'tial_p20_400_T400_c': case(mat='tial', tau_p=20.0, n_p=20.0, t_max=400.0, cold300=True),
    'al_w16': case(w=1.6),
    'al_w20': case(w=2.0),
    'al_300_narrow': case(w_mid=1.33),                                       # the OUTER turn 2.0 m wide, not the middle one
    'al_400_narrow': case(n_p=4.0, w_mid=1.33),
    'a6101_400': case(mat='a6101', n_p=4.0),
    'a6061_400': case(mat='a6061', n_p=4.0),
    'a6061_400_T400': case(mat='a6061', n_p=4.0, t_max=400.0),
}


def jsave(o, n):
    json.dump(o, open(os.path.join(LOGS, n), 'w'), indent=1, default=float)


class Log:
    def __init__(self, name):
        self.f = open(os.path.join(LOGS, name), 'w', encoding='utf-8')
        self('%s   (tools/round49_lim_check.py, %s)' % (name, time.strftime('%Y-%m-%d %H:%M')))

    def __call__(self, s=''):
        print(s, flush=True); self.f.write(s + '\n'); self.f.flush()


# ------------------------------------------------------------------------------------------------ the stator and the plate of a case
def plate_of(c, T=293.0, cut=None, even=True):
    from round49_plate import Sheets
    cut = cut or CUT
    if c['layers']:
        top, dt, under = c['layers']
        r1, r2 = rho_at(top, T), rho_at(under, T)
        # whole sheets on each side of the joint: the cut through the thickness is made even for a two-layer plate
        nz = max(8, int(round(c['d'] / 0.0125)))
        return Sheets(c['w'], c['d'], lambda y, z: r1 if z < dt else r2, cut['ny'], nz, cut['y1'], 0.0, even=even)
    return Sheets(c['w'], c['d'], rho_at(c['mat'], T), cut['ny'], cut['nz'], cut['y1'], cut['z1'], even=even)


def stator_of(c, sh, **kw):
    from round49_plate import Stator
    tp = c['tau_p']; nc = 3 * c['n_p']
    if c['wave'] == 'sine':
        a = dict(kind='sine', tau_p=tp, n_p=c['n_p'], ramp=2.0, kmax=KMAX)
    else:
        n_full = int(math.floor(nc + 1e-9)); taper = [1.0] * n_full + ([nc - n_full] if nc - n_full > 1e-6 else [])
        a = dict(kind='coils', tau_p=tp, n_p=c['n_p'], w_coil=c.get('w_mid') or c['w_coil'], n_turns=c['n_turns'], sheet=0.00406 * c['n_turns'],
                 spread=0.0 if c['wave'] == 'sharp' else tp / 3.0, taper=taper, kmax=KMAX)
    a.update(kw)
    return Stator(sh, **a)


def b_model(amps, n_turns=165, w_coil=2.0, gap=0.2):
    return 1.5 * 2 * MU0 * n_turns * amps / (math.pi * w_coil) * math.atan(w_coil / (2 * gap))


def drive(c, amps):
    """what Stator.run wants as its size: tesla for the even wave (the model's own figure), ampere for coils"""
    return b_model(amps, c['n_turns'], c['w_coil']) if c['wave'] == 'sine' else amps


def amps_at_volts(c, v, vs, volts=100e3):
    """the coil current at which lim_physics.calc_coil_voltage reaches `volts`"""
    f = (v + vs) / (2 * c['tau_p'])
    return volts / (2 * math.pi * f * MU0 * c['n_turns'] ** 2 * c['tau_p'])


def amps_max(c, v, vs):
    return min(183.1, amps_at_volts(c, v, vs))


# ------------------------------------------------------------------------------------------------ the tables
V_GRID = np.concatenate([[0.0], np.geomspace(0.05, 2.5e4, 150)])
S_GRID = np.geomspace(2.0, 2500.0, 60)


def table(name):
    path = os.path.join(TABS, name + '.npz')
    if not os.path.exists(path):
        c = CASES[name]; t0 = time.time()
        st = stator_of(c, plate_of(c))
        F = np.zeros((len(V_GRID), len(S_GRID))); H = np.zeros_like(F)
        for i, v in enumerate(V_GRID):
            for j, s in enumerate(S_GRID):
                F[i, j], H[i, j] = st.site(v, s, 1.0, drive(c, 1.0))
        np.savez(path, F=F, H=H, case=json.dumps(c))
        print('   table %s: %.0f s' % (name, time.time() - t0), flush=True)
    return dict(np.load(path))


class Look:
    """Thrust (N) and plate heat (W) of one LIM for 1 A in its coils, read from the table; rho-scaling: thrust(rho'; v, s) =
    thrust(rho; v r, s r), heat(rho'; v, s) = heat(rho; v r, s r) / r, r = rho / rho'."""

    def __init__(self, name):
        t = table(name); c = CASES[name]; self.c = c
        self.F = t['F'].tolist(); self.H = t['H'].tolist()
        self.lv0, self.dlv = math.log(V_GRID[1]), math.log(V_GRID[2] / V_GRID[1])
        self.ls0, self.dls = math.log(S_GRID[0]), math.log(S_GRID[1] / S_GRID[0])
        self.nv, self.ns = len(V_GRID), len(S_GRID)
        self.alpha = MATERIALS[c['layers'][0] if c['layers'] else c['mat']]['alpha']

    def __call__(self, v, s, T):
        r = 1.0 / (1 + self.alpha * (T - 293.0))
        v *= r; s *= r
        if v <= V_GRID[1]:
            i, a = 0, max(v, 0.0) / V_GRID[1]
        else:
            x = (math.log(v) - self.lv0) / self.dlv; i = min(int(x), self.nv - 3); a = min(x - i, 1.0); i += 1
        y = min(max((math.log(max(s, 1e-9)) - self.ls0) / self.dls, 0.0), self.ns - 1.0001); j = int(y); b = y - j
        if s < S_GRID[0]:
            b = 0.0
        F0, F1, H0, H1 = self.F[i], self.F[i + 1], self.H[i], self.H[i + 1]
        f = (1 - a) * ((1 - b) * F0[j] + b * F0[j + 1]) + a * ((1 - b) * F1[j] + b * F1[j + 1])
        h = (1 - a) * ((1 - b) * H0[j] + b * H0[j + 1]) + a * ((1 - b) * H1[j] + b * H1[j + 1])
        return f, h / r

    def best(self, v, T, lo, hi):
        ss = np.geomspace(lo, hi, 60)
        fs = [self(v, x, T)[0] for x in ss]
        m = int(np.argmax(fs))
        return float(ss[m]), fs[m]


# ------------------------------------------------------------------------------------------------ the deployment
def simulate(name):
    """One deployment by lim_simulation.py at its full time step, with the plate of this round (called in a process of its own)."""
    import types
    c = CASES[name]
    os.environ.setdefault('MPLBACKEND', 'Agg')
    import lim_config as cfg, lim_physics as phys
    lk = Look(name)
    base = cfg.get_material_properties

    def mats(material):
        if c['layers']:
            top, dt, under = c['layers']; x = dt / c['d']
            m = {k: x * MATERIALS[top][k] + (1 - x) * MATERIALS[under][k] for k in ('density', 'cp', 'k')}
            return dict(density=m['density'], rho_293K=MATERIALS[top]['rho'], alpha=MATERIALS[top]['alpha'], cp=m['cp'], k=m['k'], em=MATERIALS[top]['em'])
        return base({'al': 'aluminum', 'tial': 'gamma_titanium'}[c['mat']]) if c['mat'] in ('al', 'tial') else \
            dict(density=MATERIALS[c['mat']]['density'], rho_293K=MATERIALS[c['mat']]['rho'], alpha=MATERIALS[c['mat']]['alpha'],
                 cp=MATERIALS[c['mat']]['cp'], k=MATERIALS[c['mat']]['k'], em=MATERIALS[c['mat']]['em'])
    cfg.get_material_properties = mats
    cfg.configure(MAX_SITE_POWER=12e6, N_TURNS=c['n_turns'], LEV_COIL_WIDTH=4.0, Q_COLD_EXTRA_PER_SITE=0.0,
                  BEARING_COLD_LOAD=os.path.join(ROOT, 'data', 'bearing_cold_load_mallett.json').replace(os.sep, '/'),
                  TAU_P=c['tau_p'], PITCH_COUNT=c['n_p'], W_COIL=c['w_coil'], W_PLATE=c['w'], T_PLATE=c['d'], V_SLIP_MAX=c['slip_max'], T_MAX_PLATE=c['t_max'],
                  **({} if c['ctrl'] == 'as is' else {}))
    amp1 = 1.0

    def thrust4(f_slip, f_supply, i_peak, temp_K, params):
        if i_peak <= 0 or f_supply <= 0 or f_slip <= 0:
            return 0.0
        vs = f_slip * 2 * params['tau_p']
        return lk(f_supply * 2 * params['tau_p'] - vs, vs, temp_K)[0] * i_peak * i_peak

    def heat(f_slip, f_supply, i_peak, temp_K, params, model, thrust, v_slip):
        if i_peak <= 0 or f_supply <= 0 or f_slip <= 0:
            return 0.0
        return lk(f_supply * 2 * params['tau_p'] - v_slip, v_slip, temp_K)[1] * i_peak * i_peak
    if c['model'] == 4:
      phys.calc_thrust_model4 = thrust4
      phys.calc_plate_heat = heat
      phys.optimal_slip_speed = lambda T, params, lo, hi, model=1, v_rel=None: lk.best(1000.0 if v_rel is None else v_rel, T, lo, hi)[0]
    src = open(os.path.join(ROOT, 'lim_simulation.py'), encoding='utf-8').read()
    if c['ctrl'] == 'best':
        # the slip rule: the plate's best slip at all times (the tool holds 2 % of the speed until a limit binds, and takes 15 days to follow)
        for old, new in (("s_reduced = max(1e-4, min(cfg.SLIP_RATIO_NORMAL, v_slip_opt / max(v_rel + v_slip_opt, 1.0)))",
                          "s_reduced = max(1e-4, min(0.998, v_slip_opt / max(v_rel + v_slip_opt, 1e-6))); s_best = s_reduced"),
                         ("s_target = max(1e-6, min(0.999, s_target))", "s_target = s_best"),
                         ("CTRL_TAU = 15 * cfg.DAY", "CTRL_TAU = 0.05 * cfg.DAY"), ("DV_SLIP_MAX = 0.0001", "DV_SLIP_MAX = 0.01")):
            assert src.count(old) == 1, old
            src = src.replace(old, new)
    if c['cold300']:
        old = "cfg.LEV_COIL_MLI_HEAT_FLUX_REF, cfg.LEV_COIL_T_REF or calc_temp"
        assert src.count(old) == 1
        src = src.replace(old, "cfg.LEV_COIL_MLI_HEAT_FLUX_REF, 300.0")
    mod = types.ModuleType('lim_simulation_r49'); mod.__file__ = os.path.join(ROOT, 'lim_simulation.py')
    sys.modules['lim_simulation_r49'] = mod
    exec(compile(src, 'lim_simulation.py (round 49)', 'exec'), mod.__dict__)
    sys.argv = ['lim_simulation.py', '--rising-radius', '--model=%d' % c['model']]
    mod.main()
    out = os.environ['ORBITAL_RING_OUT']
    g = mod.__dict__
    np.savez_compressed(os.path.join(out, 'series.npz'), **{k: np.array(g[k], float) for k in g if k.startswith('data_') and isinstance(g[k], list) and len(g[k])})
    json.dump(dict(M_HARDWARE=cfg.M_HARDWARE, M_LIM_PLATE=cfg.M_LIM_PLATE, tape_kg_m=cfg.L_HTS_LIM * cfg.LIMS_PER_SITE * cfg.HTS_TAPE_LAYERS * cfg.W_TAPE * 8e-5 * 8890.0 / cfg.LIM_SPACING),
              open(os.path.join(out, 'extra.json'), 'w'))


def stalls(name):
    """The least net thrust a LIM has on its way from rest to the end, with the current at its limits and the best slip it may use: (speed, N)"""
    c = CASES[name]; lk = Look(name); w = (0, 1e99, 0)
    for v in np.geomspace(0.5, V_END, 160):
        s, f = lk.best(v, 300.0, 5.0, c['slip_max'])
        F = f * amps_max(c, v, s) ** 2
        if F < w[1]:
            w = (v, F, s)
    return w


def one(name, timeout=7200):
    out = os.path.join(LOGS, 'deploy_' + name)
    sj = os.path.join(out, 'rising_radius_summary.json')
    if os.path.exists(sj):
        return name, json.load(open(sj))['t_end_days'], 0.0
    os.makedirs(out, exist_ok=True)
    try:                                                                     # two queues may hold the same case: the second waits for the first
        os.close(os.open(os.path.join(out, 'taken'), os.O_CREAT | os.O_EXCL))
    except FileExistsError:
        while not os.path.exists(sj) and not os.path.exists(os.path.join(out, 'timed_out.json')):
            time.sleep(20)
        return name, (json.load(open(sj))['t_end_days'] if os.path.exists(sj) else None), 0.0
    env = dict(os.environ, ORBITAL_RING_OUT=out, ORBITAL_RING_SLIP_RULE='optimal', MPLBACKEND='Agg', PYTHONUTF8='1', OPENBLAS_NUM_THREADS='1')
    t0 = time.time()
    with open(os.path.join(out, 'console.txt'), 'w', encoding='utf-8') as f:
        try:
            subprocess.run([sys.executable, os.path.abspath(__file__), '_SIM', name], env=env, stdout=f, stderr=subprocess.STDOUT, cwd=ROOT, timeout=timeout)
        except subprocess.TimeoutExpired:
            json.dump(dict(timeout=timeout), open(os.path.join(out, 'timed_out.json'), 'w'))
    return name, (json.load(open(sj))['t_end_days'] if os.path.exists(sj) else None), time.time() - t0


def part_tables(sel):
    from multiprocessing import Pool
    with Pool(int(os.environ.get('R49_NPROC', '4'))) as p:
        p.map(_tab, sel or list(CASES), chunksize=1)
    for n in (sel or CASES):
        v, f, s = stalls(n)
        c = CASES[n]; lk = Look(n); sb = lk.best(V_END, T_END, 5.0, c['slip_max'])[0]; I = amps_max(c, V_END, sb)
        fe, he = lk(V_END, sb, T_END)
        print('%-18s least thrust on the way %8.1f N at %7.1f m/s (slip %.0f) | at the end %7.1f N at slip %.0f, %.1f A, heat %.0f kW' % (n, f, v, s, fe * I * I, sb, I, he * I * I / 1e3), flush=True)


def _tab(n):
    table(n)


def part_run(sel):
    from multiprocessing.pool import ThreadPool
    todo = sel or [n for n in CASES if stalls(n)[1] > 0]
    print('runs:', todo, flush=True)
    with ThreadPool(int(os.environ.get('R49_NPROC', '4'))) as p:
        for n, d, s in p.imap_unordered(one, todo):
            print('   %s: %s (%.0f s)' % (n, 'did not finish' if d is None else '%.1f days' % d, s), flush=True)


if __name__ == '__main__':
    a = sys.argv[1:]
    if a and a[0] == '_SIM':
        simulate(a[1])
    elif a and a[0] == 'TABLES':
        part_tables(a[1:])
    elif a and a[0] == 'RUN':
        part_run(a[1:])
    else:
        import round49_parts as rp
        for x in a:
            getattr(rp, 'part_' + x.lower())()
