#!/usr/bin/env python3
"""
Round 56: the ring's LIMs: what would make the deployment work by thrust model 4 (a search; the book's design is not changed).
Book: Orbital Ring Engineering, Volume I: Chapter 9 (a study; model 1 stays the default, the book is not edited).
Run: python tools/round56_lim.py A B1 ... B12 C D E      the parts of the report (logs in runs/round56_logs/); the parts are in round56_parts.py
     python tools/round56_lim.py QUICK name ...           quick deployment runs of named sets; RUN: the same at the tool's full time step
     python tools/round56_lim.py MODEL1                   the book's design by model 1, quick and long (the check that nothing has changed)
Environment: R56_NPROC (processes at a time, default 6)

Brief: V1/claude/briefs/Claude_Code_instructions_round56_ring_lim_what_makes_model4_work_2026-12-18.md.
Report: docs/round56_ring_lim_what_makes_model4_work_2026-12.md.  Formulas: docs/round56_derivations_2026-12.md (Y1 to Y9).

A SET is a dictionary of the open items (BASE below is round 55's leading case).  From a set come: the case of the field calculation
(tools/round56_field.py), its table, the winding's limits from the measured tape (tools/round56_tape.py), the least time any controller
could get (class Model, formula Y1) and a deployment run.  Every run is lim_simulation.main() with lim_config.configure(); lim_config.py,
lim_physics.py and lim_simulation.py are not changed in this round.  Where the tool has no setting for an item, the run's own process
puts it in from outside, and says so on its first lines (simulate()): other metals, the coil's temperature in the cold plant, the further
keys of the field's case, and the slip that the least-time calculation found best under the limits.
"""
import hashlib
import json
import math
import os
import subprocess
import sys
import time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT); sys.path.insert(0, os.path.join(ROOT, 'tools'))
import numpy as np

LOGS = os.path.join(ROOT, 'runs', 'round56_logs')
TABLES = os.path.join(LOGS, 'tables')
SIMS = os.path.join(LOGS, 'sims')
DATA_TABLES = os.path.join(ROOT, 'data', 'lim_field_tables')
for _d in (LOGS, TABLES, SIMS):
    os.makedirs(_d, exist_ok=True)
NPROC = int(os.environ.get('R56_NPROC', '6'))

SIGMA = 5.670374e-8
MU0 = 4e-7 * math.pi
RHO_REF = 7.5e-7                    # ohm m, the resistivity the plates' sheets are solved with; another one is the same solution read at another speed
HW_BOOK, HW_BEARING = 10686.4, 4 * 0.20 * 1.4 * 7870.0
N_SITES = 88946
L_RING = 44473e3 * 1.0              # replaced by ring_altitude's in ring()
G0 = 9.80665

# ------------------------------------------------------------------------------------------------ the metals
# rho: ohm m at 293 K; alpha: 1/K, the straight line through the looked-up resistivities between 293 K and the metal's limit (lim_physics.calc_resistivity's form);
# dens kg/m3; t_max K, the highest temperature for years; em: how well the bare metal radiates.  Sources: runs/round56_logs/lookup_round56.md (METAL_SRC in round56_parts.py).
# gamma_titanium is lim_config.py's own entry, unchanged (75e-8, 0.0012, 3900; the tool's limit of 500 K).
METALS = {
    'gamma_titanium': dict(rho=75e-8, alpha=0.0012, dens=3900.0, cp=570.0, k=15.0, em=0.60, t_max=500.0),
    # LOOKED UP (lookup_round56.md): [M11] 3.99e-8 at 20 C, 2,700 kg/m3, aged at 160 to 177 C; the slope is pure aluminum's [M10] on top of that (an estimate, [M12])
    'al6061': dict(rho=3.99e-8, alpha=0.00286, dens=2700.0, cp=896.0, k=167.0, em=0.05, t_max=420.0),
    # [M15] CRC: 1.678e-8 at 293 K, 3.090e-8 at 500 K; [M16] 8,940 kg/m3; softening from about 200 C is a search snippet only [M17]
    'copper': dict(rho=1.678e-8, alpha=0.00406, dens=8940.0, cp=385.0, k=391.0, em=0.03, t_max=470.0),
    # [M18] TIMET: 1.68e-6 at 0 C, 1.86e-6 at 315 C, 4,420 kg/m3, "reasonable properties are retained up to about 350 C"
    'ti6al4v': dict(rho=1.691e-6, alpha=0.00034, dens=4420.0, cp=526.0, k=6.7, em=0.12, t_max=620.0),
    # [M21] BSSA: 72e-8 at 20 C, 95e-8 at 320 C, 7,910 kg/m3; [M22] to 750 C in air
    'ss304': dict(rho=72e-8, alpha=0.00106, dens=7910.0, cp=500.0, k=16.0, em=0.11, t_max=1000.0),
}


def metal_of(name):
    """a named metal, or 'rho_<number>': titanium aluminide's density and limit with another resistivity (the number sweep of Part B6)"""
    if name.startswith('rho_'):
        return dict(METALS['gamma_titanium'], rho=float(name[4:]))
    return METALS[name]


# ------------------------------------------------------------------------------------------------ a set
BASE = dict(
    w_coil=2.0, edge='outer',       # the coil's width and what it measures ('outer' edge or 'mean' turn)
    w_plate=None, over=0.1,         # the plate's width; None: the coil's outer edge and `over` more on each side
    t_plate=0.2, metal='gamma_titanium', strips=1, across=0.0,
    pitch=100.0, lim_len=300.0, spacing=500.0,
    spread=None,                    # m over which the turns' ends are laid out; None: a third of the pole pitch (33.0 for 100 m, as round 55)
    drop=0.0, chord=1.0, grade=(),
    turns=165, tape=3, layers=2, t_coil=70.0, cryo='book',
    volts=100e3, power=12e6, gap=0.2, slip_max=200.0,
    t_max=None,                     # K, the plate's limit; None: the metal's
    a_cable=7.5, em_cable=0.85, a_rad=0.75,     # m2 on each meter: what the cable radiates from, and the warm radiators outside
    per_side=1,                     # LIM plates on each side of the cable (2: four LIMs at a site)
    sites='own',
)


def full(s):
    S = dict(BASE); S.update(s or {})
    unknown = set(S) - set(BASE)
    if unknown:
        raise KeyError('no such item: %s' % ', '.join(sorted(unknown)))
    S['sheet'] = round((S['tape'] + 1.06) * S['turns'] / 1000.0, 4)
    S['outer'] = S['w_coil'] if S['edge'] == 'outer' else S['w_coil'] + S['sheet']
    S['w_mean'] = round(S['w_coil'] if S['edge'] == 'mean' else S['w_coil'] - S['sheet'], 4)
    if S['w_plate'] is None:
        S['w_plate'] = round(S['outer'] + 2 * S['over'], 4)
    if S['spread'] is None:
        S['spread'] = 33.0 if S['pitch'] == 100.0 else round(S['pitch'] / 3.0, 3)
    S['grade'] = tuple(S['grade'])
    S['fits'] = S['w_mean'] >= S['sheet'] - 1e-9          # the two sides of the winding, each `sheet` wide, fit inside the coil's outer edge
    m = metal_of(S['metal'])
    if S['t_max'] is None:
        S['t_max'] = m['t_max']
    S['n_lim'] = 2 * S['per_side']
    S['pitch_count'] = S['lim_len'] / S['pitch']
    return S


def sid(s):
    """a short name for a set: the items that differ from BASE"""
    S = full(s); out = []
    for k in BASE:
        v = (s or {}).get(k, BASE[k])
        if v != BASE[k]:
            out.append('%s=%s' % (k, ('%g' % v) if isinstance(v, float) else str(v).replace(' ', '')))
    return ','.join(out) or 'base'


def hkey(obj):
    return hashlib.md5(json.dumps(obj, sort_keys=True, default=str).encode()).hexdigest()[:10]


def case_of(s):
    """the case of the field calculation: lim_config.field_case()'s dictionary, with round56_field's further keys where they are not the default"""
    S = full(s); m = metal_of(S['metal'])
    c = dict(material=S['metal'], rho_293K=float(m['rho']), w_plate=float(S['w_plate']), t_plate=float(S['t_plate']), tau_p=float(S['pitch']),
             pitch_count=float(S['pitch_count']), lim_spacing=float(S['spacing']), gap=float(S['gap']), n_turns=int(S['turns']), sheet=S['sheet'],
             w_coil=float(S['w_coil']), width_is=S['edge'], w_mean_turn=S['w_mean'], end_spread=round(float(S['spread']), 3), sites=S['sites'],
             v_slip_min=5.0, v_slip_max=float(S['slip_max']))
    name = (f"{S['metal']}_plate{1000 * S['w_plate']:.0f}x{1000 * S['t_plate']:.0f}_pitch{S['pitch']:g}x{S['pitch_count']:g}_in{S['spacing']:g}_gap{1000 * S['gap']:.0f}_N{S['turns']}"
            f"_coil{1000 * S['w_coil']:.0f}{S['edge']}_spread{S['spread']:g}_{S['sites']}_slip{S['slip_max']:g}")
    extra = {}
    if S['drop']:
        extra['end_drop'] = float(S['drop'])
    if S['chord'] != 1.0:
        extra['chord'] = float(S['chord'])
    if S['grade']:
        extra['grade'] = [float(g) for g in S['grade']]
    if S['strips'] != 1:
        extra['strips'] = int(S['strips'])
    if S['across']:
        extra['across'] = float(S['across'])
    std = (not extra) and S['tape'] == 3 and S['metal'] in ('gamma_titanium', 'aluminum', 'cuni7030', 'titanium', 'alpha_titanium')
    c.update(extra)
    c['name'] = name if std else name + '_r56' + hkey(c)
    return c


# ------------------------------------------------------------------------------------------------ the tables
_SHEETS = {}


def _field(case):
    import round56_field as F
    x = F.extras(case)
    if x['across']:
        return F.Across(dict(case, rho_293K=RHO_REF))
    key = (case['w_plate'], case['t_plate'], x['strips'])
    if key not in _SHEETS:
        if len(_SHEETS) > 3:
            _SHEETS.clear()
        _SHEETS[key] = F.sheets56(dict(case, rho_293K=RHO_REF))
    return F.Field56(case, _SHEETS[key])


def table_path(case):
    return os.path.join(TABLES, hkey(case) + '.npz')


def table_of(s, make=True):
    """the table of a set's case (thrust and heat of one LIM for 1 A, plate at 293 K), from runs/round56_logs/tables/ or made now"""
    import lim_field_table as L
    case = case_of(s); p = table_path(case)
    if os.path.exists(p):
        z = np.load(p, allow_pickle=False)
        return dict(case=case, v=z['v'], vs=z['vs'], F=z['F'], H=z['H'], tau=float(z['tau']))
    if not make:
        return None
    f = _field(case); sc = case['rho_293K'] / RHO_REF
    v, vs = L.grids(case)
    T = np.array([[f.site(a, b, sc) for b in vs] for a in v])
    if not np.isfinite(T).all():
        raise SystemExit('the table has places with no number in them: ' + case['name'])
    tau = main_time(f, case) / sc
    tmp = p + '.%d.tmp.npz' % os.getpid()
    np.savez(tmp, v=v, vs=vs, F=T[:, :, 0], H=T[:, :, 1], tau=tau, case=json.dumps(case))
    os.replace(tmp, p)
    return dict(case=case, v=v, vs=vs, F=T[:, :, 0], H=T[:, :, 1], tau=tau)


def main_time(f, case):
    """s: the time of the plate's current that answers most to the main wave (at the sheets' own resistivity)"""
    import round56_field as F
    if F.extras(case)['across']:
        return float(f.tau_nodes.max())
    k0 = math.pi / case['tau_p']
    tau, V = f.sh.modes(k0)
    c = V.T @ F.flux56(f.sh, k0, f.a, case['gap'], F.extras(case)['end_drop']).mean(axis=1)
    return float(tau[int(np.argmax(c ** 2))])


def _make_group(sets):
    for s in sets:
        table_of(s)
    return len(sets)


def make_tables(sets, log=print):
    """the tables of many sets, a plate at a time in each process"""
    from multiprocessing import Pool
    todo = {}
    for s in sets:
        if not full(s)['fits']:
            continue
        c = case_of(s)
        if not os.path.exists(table_path(c)):
            todo.setdefault((c['w_plate'], c['t_plate'], c.get('strips', 1), c.get('across', 0)), {})[hkey(c)] = s
    groups = [list(g.values()) for g in todo.values()]
    if not groups:
        return
    t0 = time.time(); n = sum(len(g) for g in groups)
    # long groups are cut so that the processes stay even
    cut = []
    for g in groups:
        for i in range(0, len(g), 12):
            cut.append(g[i:i + 12])
    with Pool(min(NPROC, len(cut))) as p:
        for _ in p.imap_unordered(_make_group, cut, chunksize=1):
            pass
    log('   %d tables made in %.0f s' % (n, time.time() - t0))


def export_table(s):
    """writes the set's table where lim_physics.py looks for it (data/lim_field_tables/<name>.json); never over a table of another case"""
    import round56_field as F
    t = table_of(s); case = t['case']; p = os.path.join(DATA_TABLES, case['name'] + '.json')
    if os.path.exists(p):
        if json.load(open(p))['case'] != case:
            raise SystemExit('a table of another case has this name: ' + p)
        return p
    F.write(dict(case=case, v=[float(x) for x in t['v']], vs=[float(x) for x in t['vs']], F=t['F'], H=t['H']), p)
    return p


class Tab:
    """a table read as lim_physics._FieldTable reads it"""

    def __init__(self, t):
        self.F, self.H = np.asarray(t['F'], float).tolist(), np.asarray(t['H'], float).tolist()
        v, s = [float(x) for x in t['v']], [float(x) for x in t['vs']]
        self.v1, self.vmax, self.lv, self.dlv, self.nv = v[1], v[-1], math.log(v[1]), math.log(v[2] / v[1]), len(v)
        self.s0, self.smax, self.ls, self.dls, self.ns = s[0], s[-1], math.log(s[0]), math.log(s[1] / s[0]), len(s)

    def __call__(self, v, vs, r):
        v = min(max(v, 0.0) * r, self.vmax); vs = min(max(vs * r, self.s0), self.smax)
        if v <= self.v1:
            i, a = 0, v / self.v1
        else:
            x = (math.log(v) - self.lv) / self.dlv
            i = min(int(x), self.nv - 3); a = x - i; i += 1
        y = max((math.log(vs) - self.ls) / self.dls, 0.0)
        j = min(int(y), self.ns - 2); b = y - j
        c00, c01, c10, c11 = (1 - a) * (1 - b), (1 - a) * b, a * (1 - b), a * b
        F0, F1, H0, H1 = self.F[i], self.F[i + 1], self.H[i], self.H[i + 1]
        return (c00 * F0[j] + c01 * F0[j + 1] + c10 * F1[j] + c11 * F1[j + 1], (c00 * H0[j] + c01 * H0[j + 1] + c10 * H1[j] + c11 * H1[j + 1]) / r)


# ------------------------------------------------------------------------------------------------ the ring: how fast the speed grows for a newton
_RING = {}


def ring(daily=None):
    """from model 1's run of the book's design: the plate's speed past the casing v, and K = (dv/dt) / (the LIMs' total thrust); the end speed"""
    daily = daily or os.path.join(SIMS, 'quick_model1', 'rising_radius_daily.csv')
    if not os.path.exists(daily):
        daily = os.path.join(ROOT, 'runs', 'round55_logs', 'quick_model1', 'rising_radius_daily.csv')
    if daily not in _RING:
        import csv
        rows = list(csv.DictReader(open(daily)))
        day, vr, F = (np.array([float(q[k]) for q in rows]) for k in ('day', 'v_rel_m_s', 'lim_thrust_total_MN'))
        dv = np.gradient(vr, day * 86400.0); ok = (F > 0) & (vr > 50) & (np.arange(len(vr)) < len(vr) - 3)
        _RING[daily] = (vr[ok], dv[ok] / (F[ok] * 1e6), float(vr[-1]))
    return _RING[daily]


# ------------------------------------------------------------------------------------------------ the cold plant
PLANT = ((20.0, 0.206), (30.0, 0.30), (40.0, 0.40), (50.0, 0.35), (70.0, 0.30), (77.4, 0.30))    # share of the ideal that plants reach (round 44's lookups C4 to C7; 30 and 50 K between them)
W_TOOL = (400.0 - 77.4) / 77.4 / 0.05          # W for a watt in the tool's site power: 5% of the ideal, from 77.4 K (T_LN2_BOIL) to 400 K


def watts_per_watt(T, rule='book'):
    """compressor watts for a watt taken out at T and given up at 400 K.  'book': Equation 14.1's 5% of the ideal, with the tool's own figure at 70 K
    (it lifts from 77.4 K); 'plants': the share of the ideal that plants of today reach"""
    if rule == 'book':
        return W_TOOL if abs(T - 70.0) < 1e-9 else (400.0 - T) / T / 0.05
    eta = float(np.interp(T, [p[0] for p in PLANT], [p[1] for p in PLANT]))
    return (400.0 - T) / T / eta


# ------------------------------------------------------------------------------------------------ a LIM inside its limits, and the least time
class Model:
    """One set: the thrust of a LIM at each speed with the slip and the current that give the most inside the limits (Y1), and the least time."""

    Q_BCL = 4.8e3            # W a site, the bearing's leads and pumps (the most in the book's run, bearing_cold_load.csv) [ASSUMED constant here; the runs work it out]
    A_LEV = 4.0 * 500.0      # m2 a site, the bearing's cold coils under the warm cable (LEV_COIL_WIDTH x the spacing)
    Q_ENV = (1361.0 + 650.0) * 10.0 * 0.005     # W on each meter of cable from outside (lim_config.Q_ABSORBED_PER_M)

    def __init__(self, s, cold300=True, table=None):
        import round56_tape as tp
        self.s = s; S = self.S = full(s)
        self.t = table or table_of(s); self.tab = Tab(self.t)
        m = self.metal = metal_of(S['metal'])
        self.rho, self.alpha = m['rho'], m['alpha']
        W = self.W = tp.winding(S['turns'], S['layers'], S['tape'], S['t_coil'])
        self.i_tape = 183.1 if (S['turns'], S['layers'], S['tape'], S['t_coil']) == (165, 2, 3, 70.0) else W['I_lim']     # the book's winding keeps lim_config's figure
        self.cold300 = cold300
        self.n_lim = S['n_lim']
        self.w_tool_coil = 2.0 if S['edge'] == 'outer' or True else S['w_coil']          # lim_config's W_COIL in the tape's length and the leak
        self.l_turns = 2 * (S['w_coil'] + S['pitch']) * S['turns'] * 3 * S['pitch_count']    # m of turn in a LIM (lim_config.L_HTS_LIM)
        self.q_env_coil = (1361.0 + 650.0) * 2 * (S['pitch'] + S['w_coil']) * S['sheet'] * 3 * S['pitch_count'] * self.n_lim * 0.001
        self.w_lim = watts_per_watt(S['t_coil'], S['cryo']); self.w_bear = W_TOOL if S['cryo'] == 'book' else watts_per_watt(77.4, 'plants')
        em = 1.0 / (1.0 / S['em_cable'] + 1.0 / 0.85 - 1.0)
        self.c_rad, self.c_cw = 0.90 * SIGMA * S['a_rad'], em * SIGMA * S['a_cable']
        self.heat_k = self.n_lim * N_SITES / (N_SITES * S['spacing'])              # W on each meter of cable for a W in each plate
        self.vk, self.K, self.v_end = ring()
        self.slips = np.geomspace(5.0, S['slip_max'], 22)

    # --- pieces
    def temp(self, heat):
        """K: the cable (and its plates) and the casing wall, for `heat` W in each plate (lim_physics.calc_two_node_thermal)"""
        q = heat * self.heat_k + self.Q_ENV
        tw4 = q / self.c_rad + 2.7 ** 4
        return (q / self.c_cw + tw4) ** 0.25, tw4 ** 0.25

    def heat_max(self):
        """W in each plate at the plate's limit"""
        T = self.S['t_max']
        return (T ** 4 - 2.7 ** 4) / (1.0 / self.c_cw + 1.0 / self.c_rad) / self.heat_k - self.Q_ENV / self.heat_k

    def r(self, T):
        return 1.0 / (1.0 + self.alpha * (T - 293.0))

    def i_volt(self, v, vs):
        S = self.S
        f = (v + vs) / (2 * S['pitch'])
        return S['volts'] / (2 * math.pi * f * MU0 * S['turns'] ** 2 * S['pitch'])

    def state(self, v, vs, I, T0=300.0):
        import round56_tape as tp
        S = self.S; T = T0
        for _ in range(5):
            f, h = self.tab(v, vs, self.r(T)); heat = I * I * h
            Tn = self.temp(heat)[0]
            if abs(Tn - T) < 0.05:
                T = Tn; break
            T = Tn
        f, h = self.tab(v, vs, self.r(T)); F, heat = f * I * I, h * I * I
        fs = (v + vs) / (2 * S['pitch'])
        hyst = tp.q_loss(self.W, I) * self.l_turns * fs
        q_lev = 5.0 * self.A_LEV * ((T ** 4 - 77.4 ** 4) / (300.0 ** 4 - 77.4 ** 4) if self.cold300 else 1.0)
        q_lim, q_bear = self.n_lim * hyst + self.q_env_coil, q_lev + self.Q_BCL
        cryo = q_lim * self.w_lim + q_bear * self.w_bear
        P = (self.n_lim * (F * v + heat + hyst) / 0.95 + cryo) / 0.90
        return dict(F=F, heat=heat, T=T, wall=self.temp(heat)[1], hyst=hyst, q_cold=q_lim + q_bear, q_lim=q_lim, cryo=cryo, P=P, I=I, vs=vs, v=v, volts=2 * math.pi * fs * MU0 * S['turns'] ** 2 * S['pitch'] * I, f=fs)

    def at_slip(self, v, vs):
        """the most current inside the limits at this slip, and what binds"""
        S = self.S
        Iv = self.i_volt(v, vs); I = min(self.i_tape, Iv)
        ok = lambda st: st['T'] <= S['t_max'] + 0.02 and st['P'] <= S['power'] * 1.0002
        st = self.state(v, vs, I)
        if ok(st):
            st['binds'] = 'tape' if self.i_tape <= Iv else 'volts'
            return st
        lo, hi = 0.0, I
        for _ in range(22):
            mid = 0.5 * (lo + hi)
            if ok(self.state(v, vs, mid)):
                lo = mid
            else:
                hi = mid
        st = self.state(v, vs, lo)
        hot = st['T'] >= S['t_max'] - 1.0; full_p = st['P'] >= 0.99 * S['power']
        st['binds'] = 'heat+power' if (hot and full_p) else 'heat' if hot else 'power'
        return st

    def best(self, v):
        b = None
        for vs in self.slips:
            st = self.at_slip(v, float(vs))
            if b is None or st['F'] > b['F']:
                b = st
        b['slip_at'] = 'top' if b['vs'] >= self.S['slip_max'] * 0.999 else 'bottom' if b['vs'] <= 5.001 else 'inside'
        return b

    def coil_only(self, v, T=250.0):
        """round 55's tables: the coil at its limits (the tape's current or the voltage), the best slip, the plate at T; no limit on heat or power"""
        b = None
        for vs in self.slips:
            I = min(self.i_tape, self.i_volt(v, float(vs))); f, h = self.tab(v, float(vs), self.r(T))
            if b is None or f * I * I > b[0]:
                b = (f * I * I, h * I * I, float(vs), I)
        return b

    def curve(self, n=44):
        vg = np.concatenate([[0.5], np.geomspace(1.0, self.v_end, n)])
        return vg, [self.best(float(v)) for v in vg]

    def least_time(self, n=44):
        """days, the curve's speeds and states; None if the thrust is zero or less somewhere"""
        vg, st = self.curve(n); F = np.array([q['F'] for q in st])
        self.vg, self.st = vg, st
        if F.min() <= 0:
            self.stuck = float(vg[int(np.argmax(F <= 0))])
            return None
        Kv = np.interp(vg, self.vk, self.K)
        t = np.trapezoid(1.0 / (Kv * F * self.n_lim * N_SITES), vg) + vg[0] / (Kv[0] * F[0] * self.n_lim * N_SITES)
        dt = np.gradient(vg) / (Kv * F); dt = dt / dt.sum(); self.bind_share = {}
        for q, w in zip(st, dt):
            self.bind_share[q['binds']] = self.bind_share.get(q['binds'], 0.0) + float(w)
        self.share = np.gradient(np.concatenate([[0.0], np.cumsum(0.5 * (1 / (Kv[1:] * F[1:]) + 1 / (Kv[:-1] * F[:-1])) * np.diff(vg))]), vg)
        return float(t / 86400.0)

    # --- what the set costs
    def costs(self):
        S = self.S; m = self.metal
        tape_lim = self.l_turns * S['layers'] * S['tape'] / 1000.0 * 8e-5 * 8890.0          # kg in a LIM
        plates = 2 * S['per_side'] * m['dens'] * S['t_plate'] * S['w_plate']                # kg on each meter of cable
        return dict(tape_lim_kg=tape_lim, tape_ring_kg_m=tape_lim * self.n_lim / S['spacing'], tape_km_lim=self.l_turns * S['layers'] / 1000.0, plates_kg_m=plates, hardware_kg_m=HW_BEARING + plates,
                    coils_lim=3 * S['pitch_count'], sheet_m=S['sheet'], f_end_hz=self.v_end / (2 * S['pitch']))


def least(s, cold300=True):
    """(days or None, the Model) of a set; the table is made if it is not there"""
    m = Model(s, cold300)
    return m.least_time(), m


def _least_job(a):
    s, cold300 = a
    if not full(s)['fits']:
        return dict(days=None, error='the winding does not fit inside the coil')
    try:
        t, m = least(s, cold300)
        e = m.st[-1]; i1k = int(np.argmin(np.abs(m.vg - 1000.0)))
        return dict(lim=[m.coil_only(v) for v in (1.0, 100.0, 1000.0, 8847.0)], bind_share=getattr(m, 'bind_share', {}), i_tape=m.i_tape, tau=m.t['tau'], heat_max=m.heat_max(), q_cold_end=e['q_cold'], cryo_max=max(q['cryo'] for q in m.st),
                    I_max=max(q['I'] for q in m.st), T_max=max(q['T'] for q in m.st), wall_max=max(q['wall'] for q in m.st), heat_most=max(q['heat'] for q in m.st), v_end=m.v_end,
                    days=t, F_end=e['F'], heat_end=e['heat'], I_end=e['I'], vs_end=e['vs'], binds_end=e['binds'], P_end=e['P'], T_end=e['T'], F_1k=m.st[i1k]['F'], F_1=m.st[1]['F'],
                    volts_max=max(q['volts'] for q in m.st), P_max=max(q['P'] for q in m.st), q_cold_max=max(q['q_cold'] for q in m.st), hyst_max=max(q['hyst'] for q in m.st), stuck=getattr(m, 'stuck', None), **m.costs())
    except SystemExit as ex:
        return dict(days=None, error=str(ex))


def least_many(sets, cold300=True, log=print):
    """the least time of many sets (tables first); a list of dictionaries in the sets' order"""
    from multiprocessing import Pool
    make_tables(sets, log)
    with Pool(min(NPROC, max(1, len(sets)))) as p:
        return p.map(_least_job, [(s, cold300) for s in sets], chunksize=max(1, len(sets) // (4 * NPROC)))


# ------------------------------------------------------------------------------------------------ the deployment runs
DESIGN = dict(N_TURNS=165, MAX_SITE_POWER=12e6, LEV_COIL_WIDTH=4.0, Q_COLD_EXTRA_PER_SITE=0.0)       # run_all.LIM_DESIGN


def run_spec(s=None, model=4, rule='limits', cold300=True, hw='counted'):
    """rule: 'limits' the slip that the least-time calculation found best under the limits; 'best' the tool's own rule (most thrust for an ampere);
    'optimal' the book's rule.  cold300: the bearing's leak follows the cable's temperature (LEV_COIL_T_REF = 300.0)."""
    return dict(s=s or {}, model=model, rule=rule, cold300=cold300, hw=hw)


def run_name(r):
    if r['model'] == 1 and not r['s']:
        return 'model1' + ('_cold300' if r['cold300'] else '')
    n = hkey(dict(case=case_of(r['s']), S={k: v for k, v in full(r['s']).items()}, o=[r['model'], r['rule'], r['cold300'], r['hw']]))
    return 'm%d_%s' % (r['model'], n)


def folder(r, quick):
    return os.path.join(SIMS, ('quick_' if quick else 'full_') + run_name(r))


def overrides(S):
    """lim_config settings of a set"""
    import round56_tape as tp
    W = tp.winding(S['turns'], S['layers'], S['tape'], S['t_coil'])
    book = (S['turns'], S['layers'], S['tape'], S['t_coil']) == (165, 2, 3, 70.0)
    o = dict(DESIGN)
    o.update(N_TURNS=S['turns'], MAX_SITE_POWER=S['power'], W_PLATE=S['w_plate'], T_PLATE=S['t_plate'], COIL_WIDTH_IS=S['edge'], COIL_END_SPREAD=float(S['spread']), SITES_PHASE=S['sites'],
             TAU_P=float(S['pitch']), PITCH_COUNT=S['pitch_count'], LIM_SPACING=float(S['spacing']), GAP=S['gap'], W_COIL=S['w_coil'], PLATE_MATERIAL=S['metal'], V_SLIP_MAX=float(S['slip_max']),
             VOLTS_MAX=float(S['volts']), HTS_TAPE_WIDTH_MM=S['tape'], HTS_TAPE_LAYERS_MEASURED=S['layers'], T_MAX_PLATE=float(S['t_max']), CABLE_RADIATING_AREA_PER_M=S['a_cable'],
             CABLE_EMISSIVITY=S['em_cable'], WARM_RADIATOR_AREA_PER_M=S['a_rad'], N_PLATES_PER_SIDE=S['per_side'])
    if not book:
        o.update(I_TAPE_LIMIT_MEASURED=W['ic_worst'], I_COIL_LIMIT_MEASURED=W['I_lim'], B_TAPE_WORST_MEASURED=W['B_worst'], THETA_TAPE_WORST_MEASURED=W['theta_worst'])
    return o


def simulate(spec_path):
    """One deployment by lim_simulation.main(), in a process of its own."""
    r = json.load(open(spec_path)); S = full(r['s']); out = os.environ['ORBITAL_RING_OUT']
    import lim_config as cfg, lim_physics as phys, lim_hysteresis as lh, round56_tape as tp
    notes = []
    # 1. metals that lim_config.py does not have
    if S['metal'] not in ('gamma_titanium', 'aluminum', 'cuni7030', 'titanium', 'alpha_titanium'):
        m = metal_of(S['metal']); old = cfg.get_material_properties
        cfg.get_material_properties = lambda name, old=old, m=m: dict(density=m['dens'], rho_293K=m['rho'], alpha=m['alpha'], cp=m['cp'], k=m['k'], em=m['em']) if name == S['metal'] else old(name)
        notes.append('metal %s put in from outside: %s' % (S['metal'], m))
    # 2. the tape at another temperature than 70 K (lim_hysteresis reads one file)
    if abs(S['t_coil'] - 70.0) > 1e-9:
        lh.ic_tape = tp.ic_at(S['t_coil'])
        notes.append('the tape is read at %g K (round56_tape.ic_at)' % S['t_coil'])
    book1 = r['model'] == 1 and not r['s']               # the book's design by model 1: run_all.LIM_DESIGN and nothing else
    cfg.configure(**(dict(DESIGN) if book1 else overrides(S)), LEV_COIL_T_REF=300.0 if r['cold300'] else None, SKIP=1000, SKIP_QUICK=2000,
                  BEARING_COLD_LOAD=os.path.join(ROOT, 'data', 'bearing_cold_load_mallett.json').replace(os.sep, '/'))
    if r['hw'] == 'held':
        cfg.M_HARDWARE = HW_BOOK
    if r['model'] == 4:
        # 3. the field's case: lim_config's own, with the further keys
        mine = case_of(r['s']); own = cfg.field_case()
        diff = [k for k in own if k != 'name' and own[k] != mine.get(k)]
        if diff:
            raise SystemExit('the set\'s case and lim_config.field_case() differ in ' + ', '.join(diff))
        if mine != own:
            cfg.field_case = lambda mine=mine: dict(mine)
            notes.append('the field\'s case has further keys or another name: %s' % {k: v for k, v in mine.items() if own.get(k) != v})
        # 4. the slip to aim for
        if r['rule'] == 'limits':
            c = json.load(open(os.path.join(out, 'slip_curve.json'))); lv, sl = np.log(np.maximum(c['v'], 1e-3)), np.array(c['slip'])
            phys.optimal_slip_speed = lambda temp_K, params, v_min, v_max, model=1, v_rel=None, lv=lv, sl=sl: float(np.interp(math.log(max(v_rel or 1.0, 1e-3)), lv, sl))
            notes.append('the slip aimed for is the least-time calculation\'s best slip under the limits (slip_curve.json), in place of the slip of most thrust for an ampere')
    # 5. the cold plant with coils at another temperature, or by the plants' share of the ideal
    if abs(S['t_coil'] - 70.0) > 1e-9 or S['cryo'] != 'book':
        w_lim = watts_per_watt(S['t_coil'], S['cryo']); w_bear = W_TOOL if S['cryo'] == 'book' else watts_per_watt(77.4, 'plants')
        part = {}
        old_load = phys.calc_cryo_heat_load

        def load(p_eddy, p_hyst, lims, q_abs, eddy_to_cable, q_coil_env, q_lev=0.0):
            part['lim'] = lims * p_hyst + cfg.Q_COIL_ENVIRONMENT; tot = old_load(p_eddy, p_hyst, lims, q_abs, eddy_to_cable, q_coil_env, q_lev)
            part['bear'] = tot - part['lim']
            return tot
        phys.calc_cryo_heat_load = load
        phys.calc_cryo_power = lambda heat_load, T_cold, T_hot, eff: part['lim'] * w_lim + part['bear'] * w_bear
        p_m2 = cfg.EM_HEATSINK * SIGMA * (cfg.T_RADIATOR_HOT ** 4 - 2.7 ** 4)
        phys.calc_radiator_width = lambda q_cold, T_cold, T_hot, eff, em, length: (part['lim'] * (1 + w_lim) + part['bear'] * (1 + w_bear)) / p_m2 / length if q_cold > 0 else 0.0
        notes.append('cold plant: %.1f W for a watt out of the LIM coils at %g K (%s), %.1f for the bearing\'s' % (w_lim, S['t_coil'], S['cryo'], w_bear))
    print('ROUND 56 RUN %s\n   set: %s\n   %s' % (run_name(r), sid(r['s']), '\n   '.join(notes) if notes else 'nothing put in from outside'), flush=True)
    import lim_simulation as sim
    sys.argv = ['lim_simulation.py', '--rising-radius', '--model=%d' % r['model']] + (['--quick'] if os.environ.get('R56_QUICK') else [])
    sim.main()
    keep = ('data_time', 'data_current', 'data_voltage', 'data_v_slip', 'data_thrust', 'data_v_rel', 'data_p_eddy', 'data_p_cryo', 'data_p_hyst', 'data_p_site', 'data_cable_temp', 'data_wall_temp', 'data_q_cryo_cold', 'data_radiator_width')
    nd = len(sim.data_current)                           # data_time has one entry more (the start); the last nd entries go with the others
    np.savez_compressed(os.path.join(out, 'series.npz'), **{k: np.array(getattr(sim, k)[-nd:], np.float64 if k == 'data_time' else np.float32)[::4] for k in keep if len(getattr(sim, k, []))})
    json.dump(dict(M_HARDWARE=cfg.M_HARDWARE, M_CABLE_STRUCTURAL=cfg.M_CABLE_STRUCTURAL, M_CABLE_M=cfg.M_CABLE_M, M_LIM_PLATE=cfg.M_LIM_PLATE, I_TARGET=cfg.I_TARGET,
                   tape_kg_m=cfg.L_HTS_LIM * cfg.LIMS_PER_SITE * cfg.HTS_TAPE_LAYERS * cfg.W_TAPE * 8e-5 * 8890.0 / cfg.LIM_SPACING, tape_kg_lim=cfg.L_HTS_LIM * cfg.HTS_TAPE_LAYERS * cfg.W_TAPE * 8e-5 * 8890.0),
              open(os.path.join(out, 'extra.json'), 'w'))


def result(r, quick):
    """None: not run; a dictionary with 'days' (None if the run has no end, with 'why')"""
    d = folder(r, quick); sj = os.path.join(d, 'rising_radius_summary.json'); con = os.path.join(d, 'console.txt')
    if os.path.exists(sj) and os.path.exists(os.path.join(d, 'extra.json')):
        J = json.load(open(sj)); J['days'] = J['t_end_days']; J.update(json.load(open(os.path.join(d, 'extra.json'))))
        return J
    if os.path.exists(os.path.join(d, 'done.json')):
        txt = open(con, encoding='utf-8', errors='replace').read()
        w = [x for x in txt.split('\n') if x.startswith('STALLED') or x.startswith('FAILURE')]
        return dict(days=None, why=w[0] if w else json.load(open(os.path.join(d, 'done.json')))['why'])
    return None


def hardware_of(S):
    return HW_BEARING + 2 * S['per_side'] * metal_of(S['metal'])['dens'] * S['t_plate'] * S['w_plate']


def one(a):
    r, quick, timeout = a
    if result(r, quick) is not None:
        return r, result(r, quick), 0.0
    S = full(r['s']); d = folder(r, quick); os.makedirs(d, exist_ok=True)
    json.dump(dict(r, name=run_name(r), sid=sid(r['s'])), open(os.path.join(d, 'spec.json'), 'w'), indent=1)
    if r['model'] == 4:
        export_table(r['s'])
        if r['rule'] == 'limits':
            m = Model(r['s'], r['cold300']); m.least_time(60)
            json.dump(dict(v=[float(x) for x in m.vg], slip=[float(q['vs']) for q in m.st]), open(os.path.join(d, 'slip_curve.json'), 'w'))
    hw = HW_BOOK if (r['model'] == 1 and not r['s']) else hardware_of(S)
    env = dict(os.environ, ORBITAL_RING_OUT=d, ORBITAL_RING_SLIP_RULE='optimal' if (r['model'] != 4 or r['rule'] == 'optimal') else 'best', MPLBACKEND='Agg', PYTHONUTF8='1', OPENBLAS_NUM_THREADS='1',
               ORBITAL_RING_HW_KGM='10686' if (r['hw'] == 'held' or abs(hw - HW_BOOK) < 0.5) else '%.1f' % hw)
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
            log('   %-5s %-14s %-70s %s%s' % ('quick' if quick else 'long', run_name(r), sid(r['s'])[:70], ('%.1f days, %.0f N at the end' % (J['days'], J['final_thrust_N'])) if J and J['days'] else (J or {}).get('why', '?')[:110], ' (%.0f s)' % s if s else ''))
    return out


class Log:
    def __init__(self, name, mode='w'):
        self.f = open(os.path.join(LOGS, name), mode, encoding='utf-8')
        self('%s   (tools/round56_lim.py, %s)' % (name, time.strftime('%Y-%m-%d %H:%M')))

    def __call__(self, s=''):
        print(s, flush=True); self.f.write(s + '\n'); self.f.flush()


def kg(n):
    return n / G0


if __name__ == '__main__':
    a = sys.argv[1:]
    if a[0] == '_SIM':
        simulate(a[1])
    elif a[0] == 'MODEL1':
        log = Log('check_model1.txt')
        log('The book\'s design by model 1 (SIM): lim_simulation.py --rising-radius with run_all.LIM_DESIGN, nothing put in from outside.  The book: 368.0 days, 401 N.')
        run_many([run_spec(model=1, rule='optimal', cold300=False)], True, log)
        run_many([run_spec(model=1, rule='optimal', cold300=False), run_spec(model=1, rule='optimal', cold300=True)], False, log)
    else:
        import round56_parts as rp
        for x in a:
            getattr(rp, 'part_' + x.lower())()
