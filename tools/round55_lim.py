#!/usr/bin/env python3
"""
Round 55: the ring's LIMs: the fourth thrust model in the simulation, the plate that the coils need, and the deployment with it.
Book: Orbital Ring Engineering, Volume I: Chapter 9 (a study; model 1 stays the default, the book is not edited).
Run: python tools/round55_lim.py TABLES [case ...]      the tables of thrust model 4 for the cases (data/lim_field_tables/)
     python tools/round55_lim.py QUICK [run ...]        the quick deployment runs (--quick); RUN: the same at the full time step
     python tools/round55_lim.py B1 B2 B3 B4 B5 B6 C D  the parts of the report from the tables and the runs (logs in runs/round55_logs/)
Environment: R55_NPROC (runs at a time, default 2)

Brief: Vol_III/Claude_Code_instructions_round55_ring_lim_fourth_model_2026-12-17.md.  Report: docs/round55_ring_lim_fourth_model_2026-12.md.
Formulas: docs/round55_derivations_2026-12.md.  Every run is lim_simulation.py --rising-radius with the settings of run_all.LIM_DESIGN and
lim_config.configure(); nothing in it is patched from here.
"""
import json
import math
import os
import subprocess
import sys
import time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT); sys.path.insert(0, os.path.join(ROOT, 'tools'))
LOGS = os.path.join(ROOT, 'runs', 'round55_logs')
os.makedirs(LOGS, exist_ok=True)
NPROC = int(os.environ.get('R55_NPROC', '2'))

DESIGN = dict(N_TURNS=165, MAX_SITE_POWER=12e6, LEV_COIL_WIDTH=4.0, Q_COLD_EXTRA_PER_SITE=0.0)       # run_all.LIM_DESIGN
HW_BOOK, HW_BEARING = 10686.4, 4 * 0.20 * 1.4 * 7870.0          # kg on each meter of cable: the ruled hardware, and its bearing plates
V_END, SLIP_END, T_END = 8847.0, 36.7, 250.0                    # the end of the deployment, as rounds 41 and 49
N_LIM = 177892
WIDTHS = (1.2, 1.6, 2.0, 2.2, 2.4, 2.67, 2.87)


def plates_mass(w, d=0.2):
    return 2 * 3900.0 * w * d


def hardware(w, d=0.2):
    return HW_BEARING + plates_mass(w, d)


# ------------------------------------------------------------------------------------------------ the cases: plate and coil
def geo(w=1.2, edge='mean', spread=0.0, sites='own', d=0.2):
    return dict(W_PLATE=w, T_PLATE=d, COIL_WIDTH_IS=edge, COIL_END_SPREAD=spread, SITES_PHASE=sites)


def gname(g):
    return 'w%g_%s_s%g_%s' % (1000 * g['W_PLATE'], g['COIL_WIDTH_IS'], g['COIL_END_SPREAD'], g['SITES_PHASE']) + ('' if g['T_PLATE'] == 0.2 else '_d%g' % (1000 * g['T_PLATE']))


GEOS = {}


def add(*a, **k):
    g = geo(*a, **k); GEOS[gname(g)] = g
    return gname(g)


for _e in ('mean', 'outer'):
    for _s in (0.0, 33.0):
        for _w in WIDTHS:
            add(_w, _e, _s)
for _w, _e in ((2.2, 'outer'), (2.87, 'mean')):
    for _s in (10.0, 20.0):
        add(_w, _e, _s)
for _w, _e in ((1.2, 'mean'), (2.2, 'outer'), (2.87, 'mean')):
    for _s in (0.0, 33.0):
        add(_w, _e, _s, 'step')
for _w, _e in ((2.2, 'outer'), (2.87, 'mean')):
    for _d in (0.1, 0.3):
        add(_w, _e, 33.0, 'own', _d)


def case_of(g):
    import lim_field_table as L
    return L.case_for(N_TURNS=165, **g)


def _table_group(names):
    """the tables of one plate (the plate is solved once for all of its coils)"""
    import lim_field_table as L
    sh = None
    for n in names:
        c = case_of(GEOS[n]); p = L.path_of(c)
        if os.path.exists(p):
            continue
        sh = sh or L.sheets_of(c)
        L.make(c, L.LimField(c, sh))


def part_tables(sel):
    from multiprocessing import Pool
    names = sel or list(GEOS); groups = {}
    for n in names:
        groups.setdefault((GEOS[n]['W_PLATE'], GEOS[n]['T_PLATE']), []).append(n)
    with Pool(NPROC) as p:
        for _ in p.imap_unordered(_table_group, list(groups.values()), chunksize=1):
            pass


# ------------------------------------------------------------------------------------------------ a LIM at one speed, from the tables
class Lim:
    def __init__(self, g, T=T_END):
        import lim_config as cfg, lim_physics as phys
        cfg.configure(**DESIGN, **g)
        self.p = cfg.get_physics_params(); self.phys = phys; self.T = T
        self.imax = cfg.I_TARGET

    def amps(self, v, vs):
        """the coil at its limits: the tape's 183.1 A or the model's 100 kV, whichever comes first"""
        f = (v + vs) / 200.0
        return min(self.imax, 100e3 / (2 * math.pi * f * 4e-7 * math.pi * 165 ** 2 * 100.0))

    def at(self, v, vs, amps=None):
        I = self.amps(v, vs) if amps is None else amps
        f, h = self.phys.field_plate(v, vs, self.T, self.p)
        return f * I * I, h * I * I, I

    def best(self, v, lo=5.0, hi=200.0, n=80):
        b = None
        for i in range(n):
            s = lo * (hi / lo) ** (i / (n - 1.0)); f, h, I = self.at(v, s)
            if b is None or f > b[0]:
                b = (f, h, I, s)
        return b

    def model1(self, v, vs):
        I = self.amps(v, vs)
        return self.phys.calc_thrust_model1(vs / 200.0, (v + vs) / 200.0, I, self.T, self.p)

    def best1(self, v):
        return max(((self.model1(v, 5.0 * 40.0 ** (i / 79.0)), 5.0 * 40.0 ** (i / 79.0)) for i in range(80)))


class Log:
    def __init__(self, name):
        self.f = open(os.path.join(LOGS, name), 'w', encoding='utf-8')
        self('%s   (tools/round55_lim.py, %s)' % (name, time.strftime('%Y-%m-%d %H:%M')))

    def __call__(self, s=''):
        print(s, flush=True); self.f.write(s + '\n'); self.f.flush()


# ------------------------------------------------------------------------------------------------ the deployment runs
def run_of(g=None, hw='counted', rule='best', model=4, cold300=False, **conf):
    return dict(g=g or geo(), hw=hw, rule=rule, model=model, cold300=cold300, conf=conf)


RUNS = {
    'model1': run_of(model=1, rule='optimal'),
    'model1_cold300': run_of(model=1, rule='optimal', cold300=True),
}
for _n in GEOS:
    RUNS[_n] = run_of(GEOS[_n])
for _n in ('w1200_mean_s0_own', 'w1200_mean_s33_own', 'w2200_outer_s33_own', 'w2870_mean_s33_own'):
    RUNS[_n + '__bookslip'] = run_of(GEOS[_n], rule='optimal')
for _w, _e in ((2.2, 'outer'), (2.87, 'mean')):
    for _s in (0.0, 33.0):
        _n = gname(geo(_w, _e, _s))
        RUNS[_n + '__held'] = run_of(GEOS[_n], hw='held')
        RUNS[_n + '__cold300'] = run_of(GEOS[_n], cold300=True)
for _n in ('w2200_outer_s33_step', 'w2870_mean_s33_step'):
    RUNS[_n + '__held'] = run_of(GEOS[_n], hw='held')
    RUNS[_n + '__cold300'] = run_of(GEOS[_n], cold300=True)
    RUNS[_n + '__bookslip'] = run_of(GEOS[_n], rule='optimal')
RUNS['model1_w2200'] = run_of(geo(2.2, 'outer'), model=1, rule='optimal')        # model 1 with the mass of plates 2.2 m wide


def simulate(name):
    """One deployment by lim_simulation.main(), in a process of its own."""
    r = RUNS[name]
    import lim_config as cfg, lim_simulation as sim
    cfg.configure(**DESIGN, **r['g'], **r['conf'], LEV_COIL_T_REF=300.0 if r['cold300'] else None, SKIP=1000, SKIP_QUICK=2000,
                  BEARING_COLD_LOAD=os.path.join(ROOT, 'data', 'bearing_cold_load_mallett.json').replace(os.sep, '/'))
    if r['hw'] == 'held':
        cfg.M_HARDWARE = HW_BOOK
    sys.argv = ['lim_simulation.py', '--rising-radius', '--model=%d' % r['model']] + (['--quick'] if os.environ.get('R55_QUICK') else [])
    sim.main()
    import numpy as np
    out = os.environ['ORBITAL_RING_OUT']
    np.savez_compressed(os.path.join(out, 'series.npz'), **{k: np.array(getattr(sim, k), float) for k in dir(sim) if k.startswith('data_') and len(getattr(sim, k))})
    json.dump(dict(M_HARDWARE=cfg.M_HARDWARE, M_CABLE_STRUCTURAL=cfg.M_CABLE_STRUCTURAL, M_CABLE_M=cfg.M_CABLE_M, M_LIM_PLATE=cfg.M_LIM_PLATE,
                   tape_kg_m=cfg.L_HTS_LIM * cfg.LIMS_PER_SITE * cfg.HTS_TAPE_LAYERS * cfg.W_TAPE * 8e-5 * 8890.0 / cfg.LIM_SPACING), open(os.path.join(out, 'extra.json'), 'w'))


def folder(name, quick):
    return os.path.join(LOGS, ('quick_' if quick else 'full_') + name)


def result(name, quick):
    """None: not run; a dictionary with 'days' (None if the run has no end, with 'why')"""
    d = folder(name, quick); sj = os.path.join(d, 'rising_radius_summary.json'); con = os.path.join(d, 'console.txt')
    if os.path.exists(sj) and os.path.exists(os.path.join(d, 'extra.json')):
        J = json.load(open(sj)); J['days'] = J['t_end_days']; J.update(json.load(open(os.path.join(d, 'extra.json'))))
        return J
    if os.path.exists(os.path.join(d, 'done.json')):
        txt = open(con, encoding='utf-8', errors='replace').read()
        w = [x for x in txt.split('\n') if x.startswith('STALLED')]
        return dict(days=None, why=w[0] if w else json.load(open(os.path.join(d, 'done.json')))['why'])
    return None


def one(args):
    name, quick, timeout = args
    if result(name, quick) is not None:
        return name, result(name, quick), 0.0
    r = RUNS[name]; d = folder(name, quick); os.makedirs(d, exist_ok=True)
    w, t = r['g']['W_PLATE'], r['g']['T_PLATE']
    env = dict(os.environ, ORBITAL_RING_OUT=d, ORBITAL_RING_SLIP_RULE=r['rule'], MPLBACKEND='Agg', PYTHONUTF8='1', OPENBLAS_NUM_THREADS='1',
               ORBITAL_RING_HW_KGM='10686' if (r['hw'] == 'held' or (w, t) == (1.2, 0.2)) else '%.1f' % hardware(w, t))
    env.pop('R55_QUICK', None)
    if quick:
        env['R55_QUICK'] = '1'
    t0 = time.time(); why = 'the run ended without a summary'
    with open(os.path.join(d, 'console.txt'), 'w', encoding='utf-8') as f:
        try:
            subprocess.run([sys.executable, os.path.abspath(__file__), '_SIM', name], env=env, stdout=f, stderr=subprocess.STDOUT, cwd=ROOT, timeout=timeout)
        except subprocess.TimeoutExpired:
            why = 'stopped after %.0f s of computing' % timeout
    json.dump(dict(why=why, seconds=time.time() - t0), open(os.path.join(d, 'done.json'), 'w'))
    return name, result(name, quick), time.time() - t0


def part_runs(sel, quick):
    from multiprocessing.pool import ThreadPool
    with ThreadPool(NPROC) as p:
        for n, J, s in p.imap_unordered(one, [(n, quick, 3600 if quick else 36000) for n in (sel or RUNS)]):
            print('   %-34s %s (%.0f s)' % (n, '%.1f days, %.0f N at the end' % (J['days'], J['final_thrust_N']) if J['days'] else J['why'], s), flush=True)


if __name__ == '__main__':
    a = sys.argv[1:]
    if a[0] == '_SIM':
        simulate(a[1])
    elif a[0] == 'TABLES':
        part_tables(a[1:])
    elif a[0] in ('QUICK', 'RUN'):
        part_runs(a[1:], a[0] == 'QUICK')
    else:
        import round55_parts as rp
        for x in a:
            getattr(rp, 'part_' + x.lower())()
