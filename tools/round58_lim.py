#!/usr/bin/env python3
"""
Round 58: the ring's LIMs: the short coil by model 1, how much power, and the losses in the tape's copper (a study; the design is not changed).
Book: Orbital Ring Engineering, Volume I: Chapter 9 (model 1 stays the book's model; the book is not edited).
Run: python tools/round58_lim.py A | B1 | B3 | B4 | B5 | B6 | C      the parts of the report (logs in runs/round58_logs/); the parts are in round58_parts.py
Environment: R58_NPROC (runs at a time, default 8)

Brief: V1/claude/briefs/Claude_Code_instructions_round58_ring_lim_short_coil_model1_and_power_2026-12-18.md.
Report: docs/round58_ring_lim_short_coil_model1_and_power_2026-12.md.  Formulas: docs/round58_derivations_2026-12.md (Z1 to Z8).

Everything is round 56's (tools/round56_lim.py): its sets, its tables, its least-time calculation and its way of running lim_simulation.main()
with lim_config.configure().  lim_config.py, lim_physics.py and lim_simulation.py are not changed.  What this round adds, all from outside:
  - runs by thrust models 1, 2 and 3 of a set (round 56 ran model 1 only for the book's design);
  - a thrust that is held to a figure (the tool has no such setting): the current that the controller asks for is cut, inside the run's own
    process, to the current at which the thrust is the held figure; the plate's heat, the hysteresis, the voltage and the power follow that current;
  - a further loss in the coils' cold (the tape's copper, silver and substrate): watts in a LIM = cu x (coil current)^2 x (frequency)^2, added to
    the hysteresis, so that it goes into the cold load and into the site's power as the hysteresis does.
New runs go to runs/round58_logs/sims/, new tables to runs/round58_logs/tables/; round 56's runs and tables are read where they are and not written.
"""
import json
import math
import os
import subprocess
import sys
import time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT); sys.path.insert(0, os.path.join(ROOT, 'tools'))
import numpy as np
import round56_lim as R

LOGS = os.path.join(ROOT, 'runs', 'round58_logs')
SIMS = os.path.join(LOGS, 'sims')
TABLES = os.path.join(LOGS, 'tables')
R56SIMS, R56TABLES = R.SIMS, R.TABLES
for _d in (LOGS, SIMS, TABLES):
    os.makedirs(_d, exist_ok=True)
NPROC = int(os.environ.get('R58_NPROC', '8'))
R.NPROC = NPROC

# round 56's tables are read where they are; a table that is not there is made in this round's folder
_tp56 = R.table_path
R.table_path = lambda case: _tp56(case) if os.path.exists(_tp56(case)) else os.path.join(TABLES, R.hkey(case) + '.npz')
# the ring's answer to a newton, from round 56's run of the book's design
_ring56 = R.ring
R.ring = lambda daily=None: _ring56(daily or os.path.join(R56SIMS, 'quick_model1', 'rising_radius_daily.csv'))

BOOK_PLATE = dict(w_coil=2.0, edge='mean', w_plate=1.2)          # Table 9.1's plate, the coil's 2 m as its middle turn (round 56's reading)
SET_B = dict(BOOK_PLATE, pitch=12.5)                             # round 56's set B: Table 9.1 with only the pole pitch at 12.5 m, the ends spread
SET_A = dict(pitch=12.5)                                         # round 56's set A: the same with the plate 2.2 m wide and the coil's outer edge at 2 m
SETS = (('B', SET_B), ('A', SET_A))
F_BOOK = 1230.0                                                  # N, the book's largest thrust of a LIM (Section 9.6)


def spec(s=None, model=4, rule=None, cold300=True, hw='counted', cap=None, cu=None):
    """a run: round 56's run_spec with the held thrust (N a LIM) and the further cold loss (W in a LIM for 1 A2 and 1 Hz2)"""
    r = R.run_spec(s, model, rule or ('limits' if model == 4 else 'optimal'), cold300, hw)
    x = {}
    if cap:
        x['cap'] = float(cap)
    if cu:
        x['cu'] = float(cu)
    if x:
        r['extra'] = x
    return r


def base(r):
    return {k: r[k] for k in ('s', 'model', 'rule', 'cold300', 'hw')}


def run_name(r):
    n = R.run_name(base(r))
    x = r.get('extra')
    return n + ('_x' + R.hkey(x) if x else '')


def folder(r, quick):
    n = ('quick_' if quick else 'full_') + run_name(r)
    d56 = os.path.join(R56SIMS, n)
    if not r.get('extra') and os.path.exists(os.path.join(d56, 'rising_radius_summary.json')):
        return d56                                               # round 56 made this run; it is read, not made again
    return os.path.join(SIMS, n)


# ------------------------------------------------------------------------------------------------ the least time with a held thrust and the further loss
class Model58(R.Model):
    def __init__(self, s, cold300=True, cap=None, cu=0.0):
        super().__init__(s, cold300)
        self.cap, self.cu = cap, cu or 0.0

    def state(self, v, vs, I, T0=300.0):
        st = super().state(v, vs, I, T0)
        st['cu'] = 0.0
        if self.cu:
            add = self.cu * st['f'] ** 2 * I * I                 # W in one LIM
            st['cu'] = add
            st['q_lim'] += self.n_lim * add; st['q_cold'] += self.n_lim * add; st['cryo'] += self.n_lim * add * self.w_lim
            st['P'] += (self.n_lim * add / 0.95 + self.n_lim * add * self.w_lim) / 0.90
        return st

    def best(self, v):
        b = super().best(v)
        if not self.cap or b['F'] <= self.cap:
            return b
        c = None                                                 # the thrust is held: of the slips that can give it, the one that draws the least power
        for vs in self.slips:
            top = self.at_slip(v, float(vs))
            if top['F'] < self.cap:
                continue
            lo, hi = 0.0, top['I']
            for _ in range(30):
                mid = 0.5 * (lo + hi)
                if self.state(v, float(vs), mid)['F'] > self.cap:
                    hi = mid
                else:
                    lo = mid
            q = self.state(v, float(vs), hi)
            if c is None or q['P'] < c['P']:
                c = q
        c['binds'] = 'held'; c['slip_at'] = 'inside'
        return c


def least(s, cold300=True, cap=None, cu=0.0, n=44):
    m = Model58(s, cold300, cap, cu)
    return m.least_time(n), m


def _least_job(a):
    s, cold300, cap, cu = a
    try:
        t, m = least(s, cold300, cap, cu)
    except SystemExit as ex:
        return dict(days=None, error=str(ex))
    if t is None:
        return dict(days=None, stuck=getattr(m, 'stuck', None))
    e = m.st[-1]; F = [q['F'] for q in m.st]; i = int(np.argmax(F))
    pick = lambda k: max(q[k] for q in m.st)
    return dict(days=t, F_end=e['F'], I_end=e['I'], vs_end=e['vs'], T_end=e['T'], P_end=e['P'], volts_end=e['volts'], f_end=e['f'], binds_end=e['binds'], hyst_end=e['hyst'], cu_end=e['cu'], q_cold_end=e['q_cold'], cryo_end=e['cryo'],
                F_max=F[i], v_at_F_max=float(m.vg[i]), I_max=pick('I'), volts_max=pick('volts'), T_max=pick('T'), wall_max=pick('wall'), heat_max=pick('heat'), q_cold_max=pick('q_cold'), cryo_max=pick('cryo'), P_max=pick('P'), hyst_max=pick('hyst'), cu_max=pick('cu'),
                bind_share=m.bind_share, v_end=m.v_end,
                path=[dict(v=float(v), **{k: q[k] for k in ('F', 'I', 'vs', 'T', 'P', 'volts', 'f', 'hyst', 'cu', 'q_cold', 'cryo', 'heat', 'binds')}) for v, q in zip(m.vg, m.st)])


def least_many(jobs):
    """jobs: (set, cold300, cap, cu); the tables must be there"""
    from multiprocessing import Pool
    if not jobs:
        return []
    with Pool(min(NPROC, len(jobs))) as p:
        return p.map(_least_job, jobs, chunksize=1)


def _table_job(s):
    R.table_of(s)
    return 1


def make_tables(sets, log=print):
    from multiprocessing import Pool
    todo = {}
    for s in sets:
        c = R.case_of(s)
        if R.full(s)['fits'] and not os.path.exists(R.table_path(c)):
            todo[R.hkey(c)] = s
    if todo:
        t0 = time.time()
        with Pool(min(NPROC, len(todo))) as p:
            p.map(_table_job, list(todo.values()), chunksize=1)
        log('   %d tables made in %.0f s' % (len(todo), time.time() - t0))


# ------------------------------------------------------------------------------------------------ a run
def simulate(spec_path):
    """one deployment: round 56's simulate(), with this round's two things put in from outside first"""
    r = json.load(open(spec_path)); x = r.get('extra') or {}
    import lim_physics as phys
    notes = []
    if x.get('cu'):
        cu = x['cu']; o_h = phys.calc_hysteresis_power
        phys.calc_hysteresis_power = lambda f_supply, i_peak, params, norris=False, model=None: o_h(f_supply, i_peak, params, norris, model) + cu * f_supply * f_supply * i_peak * i_peak
        notes.append('a further loss in the coils\' cold of %.4g W in a LIM for 1 A2 and 1 Hz2 is added to the hysteresis (the tape\'s copper, silver and substrate)' % cu)
    if x.get('cap'):
        cap = x['cap']; st = dict(k=1.0, off=False)
        o_t, o_p, o_h2, o_v, o_s = phys.calc_thrust, phys.calc_plate_heat, phys.calc_hysteresis_power, phys.calc_coil_voltage, phys.optimal_slip_speed

        def thrust(f_slip, f_supply, i_peak, temp_K, params, model=1):
            F = o_t(f_slip, f_supply, i_peak, temp_K, params, model)
            if st['off']:
                return F
            st['k'] = math.sqrt(cap / F) if F > cap else 1.0     # the thrust goes as the current's square in every model
            return o_t(f_slip, f_supply, i_peak * st['k'], temp_K, params, model) if F > cap else F

        def slip(*a, **k):                                       # the search for the slip of most thrust looks at the plate, not at the held thrust
            st['off'] = True
            try:
                return o_s(*a, **k)
            finally:
                st['off'] = False
        phys.calc_thrust = thrust
        phys.optimal_slip_speed = slip
        phys.calc_plate_heat = lambda f_slip, f_supply, i_peak, temp_K, params, model, thrust, v_slip: o_p(f_slip, f_supply, i_peak * st['k'], temp_K, params, model, thrust, v_slip)
        phys.calc_hysteresis_power = lambda f_supply, i_peak, params, norris=False, model=None: o_h2(f_supply, i_peak * st['k'], params, norris, model)
        phys.calc_coil_voltage = lambda i_peak, f_supply, b_field, a_coil, n_turns: o_v(i_peak, f_supply, b_field, a_coil, n_turns) * st['k']
        notes.append('the thrust of a LIM is held to %.0f N: the coil carries the controller\'s current or the current of that thrust, whichever is less; heat, hysteresis, voltage and power follow it' % cap)
    print('ROUND 58 RUN %s\n   %s' % (run_name(r), '\n   '.join(notes) if notes else 'nothing more than round 56 puts in'), flush=True)
    R.simulate(spec_path)


def result(r, quick):
    d = folder(r, quick); sj = os.path.join(d, 'rising_radius_summary.json'); con = os.path.join(d, 'console.txt')
    if os.path.exists(sj) and os.path.exists(os.path.join(d, 'extra.json')):
        J = json.load(open(sj)); J['days'] = J['t_end_days']; J.update(json.load(open(os.path.join(d, 'extra.json')))); J['folder'] = d
        return J
    if os.path.exists(os.path.join(d, 'done.json')):
        txt = open(con, encoding='utf-8', errors='replace').read()
        w = [q for q in txt.split('\n') if q.startswith('STALLED') or q.startswith('FAILURE') or q.startswith('thrust model 4')]
        return dict(days=None, why=w[0] if w else json.load(open(os.path.join(d, 'done.json')))['why'], folder=d)
    return None


def one(a):
    r, quick, timeout = a
    if result(r, quick) is not None:
        return r, result(r, quick), 0.0
    S = R.full(r['s']); d = folder(r, quick); os.makedirs(d, exist_ok=True); x = r.get('extra') or {}
    json.dump(dict(r, name=run_name(r), sid=R.sid(r['s'])), open(os.path.join(d, 'spec.json'), 'w'), indent=1)
    if r['model'] == 4:
        R.export_table(r['s'])
        if r['rule'] == 'limits':
            m = Model58(r['s'], r['cold300'], x.get('cap'), x.get('cu')); m.least_time(60)
            json.dump(dict(v=[float(q) for q in m.vg], slip=[float(q['vs']) for q in m.st]), open(os.path.join(d, 'slip_curve.json'), 'w'))
    hw = R.HW_BOOK if (r['model'] == 1 and not r['s']) else R.hardware_of(S)
    env = dict(os.environ, ORBITAL_RING_OUT=d, ORBITAL_RING_SLIP_RULE='best' if (r['rule'] == 'best' or (r['model'] == 4 and r['rule'] == 'limits')) else 'optimal', MPLBACKEND='Agg', PYTHONUTF8='1', OPENBLAS_NUM_THREADS='1',
               ORBITAL_RING_HW_KGM='10686' if (r['hw'] == 'held' or abs(hw - R.HW_BOOK) < 0.5) else '%.1f' % hw)
    env.pop('R56_QUICK', None)
    if quick:
        env['R56_QUICK'] = '1'
    t0 = time.time(); why = 'the run ended without a summary'
    with open(os.path.join(d, 'console.txt'), 'w', encoding='utf-8') as f:
        try:
            subprocess.run([sys.executable, os.path.abspath(__file__), '_SIM', os.path.join(d, 'spec.json')], env=env, stdout=f, stderr=subprocess.STDOUT, cwd=ROOT, timeout=timeout)
        except subprocess.TimeoutExpired:
            why = 'stopped after %.0f s of computing' % timeout
    json.dump(dict(why=why, seconds=time.time() - t0), open(os.path.join(d, 'done.json'), 'w'))
    return r, result(r, quick), time.time() - t0


def run_many(specs, quick, log=print, nproc=None):
    from multiprocessing.pool import ThreadPool
    out = []
    if not specs:
        return out
    with ThreadPool(min(nproc or NPROC, len(specs))) as p:
        for r, J, s in p.imap(one, [(r, quick, 5400 if quick else 60000) for r in specs]):
            out.append(J)
            if s:
                print('   %-5s %-22s m%d %-46s %s (%.0f s)' % ('quick' if quick else 'long', run_name(r), r['model'], R.sid(r['s'])[:46], ('%.1f days' % J['days']) if J and J.get('days') else (J or {}).get('why', '?')[:90], s), flush=True)
    return out


# ------------------------------------------------------------------------------------------------ what a run gave
def row(r, quick):
    """the figures of a run that the report's tables give; None if it was not run; 'days' None if it has no end"""
    J = result(r, quick)
    if J is None or not J.get('days'):
        return J
    S = R.full(r['s']) if (r['s'] or r['model'] != 1) else R.full(dict(BOOK_PLATE, spread=0.0))
    x = r.get('extra') or {}
    z = np.load(os.path.join(J['folder'], 'series.npz'))
    t = z['data_time'].astype(float); F = z['data_thrust'].astype(float) / 2; I = z['data_current'].astype(float); V = z['data_voltage'].astype(float)
    vr = z['data_v_rel'].astype(float); vs = z['data_v_slip'].astype(float); P = z['data_p_site'].astype(float); T = z['data_cable_temp'].astype(float)
    f = (vr + vs) / (2 * S['pitch'])
    Ieff = V / np.maximum(2 * math.pi * f * R.MU0 * S['turns'] ** 2 * S['pitch'], 1e-9)      # the coil's own current (below the controller's while the thrust is held)
    w = np.gradient(t); w = w / w.sum()
    i_lim = J['I_TARGET']; pmax = J['MAX_SITE_POWER']; k = int(np.argmax(F))
    sh = dict(power=float(w[P >= 0.985 * pmax].sum()), volts=float(w[V >= 0.985 * J['VOLTS_MAX']].sum()), tape=float(w[Ieff >= 0.985 * i_lim].sum()), heat=float(w[T >= S['t_max'] - 3.0].sum()),
              slip=float(w[vs >= 0.985 * S['slip_max']].sum()), held=float(w[F >= 0.985 * x['cap']].sum()) if x.get('cap') else 0.0)
    first = t <= 1.0
    return dict(days=J['days'], F_day1=float(np.interp(1.0, t, F)), F_first=float(F[first].max()) if first.any() else float('nan'), F_max=float(F[k]), F_max_day=float(t[k]), F_end=J['final_thrust_N'],
                F_max_after1=J['thrust_max_N'], F_max_after1_day=J['thrust_max_day'],
                I_max=float(Ieff.max()), I_end=float(Ieff[-1]), V_max=float(V.max()), V_end=J['final_volts_V'], T_max=float(T.max()), wall_max=float(z['data_wall_temp'].max()),
                T_end=float(T[-1]), T_mean=float((w * T).sum()), wall_end=float(z['data_wall_temp'][-1]), T_after10=float(T[t >= min(10.0, t[-1])].max()),
                q_cold_max=float(z['data_q_cryo_cold'].max()), q_cold_end=float(z['data_q_cryo_cold'][-1]), cryo_max=float(z['data_p_cryo'].max()), cryo_end=J['final_p_cryo_MW'] * 1e6,
                rad_max=float(z['data_radiator_width'].max()), heat_max=float(z['data_p_eddy'].max()) / 2, heat_end=float(z['data_p_eddy'][-1]) / 2, hyst_max=float(z['data_p_hyst'].max()) / 2, hyst_end=float(z['data_p_hyst'][-1]) / 2,
                P_max=float(P.max()), P_end=J['final_site_power_MW'] * 1e6, f_end=J['final_f_supply_Hz'], slip_end=float(vs[-1]), v_end=J['final_v_rel_m_s'], share=sh,
                warm_W_m=S['n_lim'] * float(z['data_p_eddy'].max()) / 2 / 500.0 + 100.55,
                d_volt=J.get('days_at_volt_limit'), d_tape=J.get('days_at_current_cap'), d_power=J.get('days_at_power_cap'), volt_day=J.get('volt_limit_day'), power_first=J.get('power_cap_first_day'), power_last=J.get('power_cap_last_day'),
                tape_last=J.get('current_cap_last_day'), hardware=J['M_HARDWARE'], days_held=float(sh['held'] * J['days']), folder=os.path.relpath(J['folder'], ROOT).replace(os.sep, '/'))


def binds_txt(q):
    """which limits a run sat at, as shares of its time (a moment can be at two limits)"""
    names = (('power', 'power'), ('volts', 'voltage'), ('tape', 'tape'), ('heat', 'plate 500 K'), ('slip', 'slip'), ('held', 'held thrust'))
    out = ['%s %.0f%%' % (n, 100 * q['share'][k]) for k, n in names if q['share'].get(k, 0) >= 0.005]
    return ', '.join(out) or 'none'


class Log:
    def __init__(self, name, mode='w'):
        self.f = open(os.path.join(LOGS, name), mode, encoding='utf-8')
        self('%s   (tools/round58_lim.py, %s)' % (name, time.strftime('%Y-%m-%d %H:%M')))

    def __call__(self, s=''):
        print(s, flush=True); self.f.write(s + '\n'); self.f.flush()


kg = R.kg

if __name__ == '__main__':
    a = sys.argv[1:]
    if a[0] == '_SIM':
        simulate(a[1])
    else:
        import round58_parts as rp
        for q in a:
            getattr(rp, 'part_' + q.lower())()
