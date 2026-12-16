#!/usr/bin/env python3
"""
Round 48, the stator of the LSM: as it stands on the new sled, reviewed with what rounds 42 to 45 found, and its cryogen.
Book: Orbital Ring Engineering, Volume I: Chapters 9, 10 and 14 (a study; no default is changed, the book is not edited).
Run: python tools/round48_stator.py [part ...]
     parts: CHK A B1RUN B1 B2 B3 B4 B5 C D2 TAPES ANS KEY (default: all of these, in that order; each reads what the ones before kept)
Environment: ORBITAL_RING_ALT_KM, ORBITAL_RING_CABLE, ORBITAL_RING_HW_KGM (the ring, through ring_altitude.py)

Brief: Vol_III/Claude_Code_instructions_round48_cryogens_and_lsm_stator_2026-12-15.md (Parts A, B, C items 1 and 2, the stator
half of D item 2).  Section: runs/round48_logs/section_stator.md.  Formulas: runs/round48_logs/derivations_stator.md (S1 to
S16).  Lookups: runs/round48_logs/lookup_stator.md (T1 to T12).  Logs: runs/round48_logs/partA*, partB*, partC12*, partD2_stator*.

The tape is a parameter (the brief's sections of 16 December).  Parts B and C run on a looked-up table (Fujikura FESC, T5).  The part
TAPES sizes the stator and the sled's field coils on the Theva AP tape and on the best measured tape, through the shared module
tools/tapes_measured.py; it does nothing until that module's marker runs/round50_logs/tapes_ready.json is there.  The part ANS then gives
Part B item 5 and Part C items 1 and 2 again on the best measured tape of each temperature with the Theva AP tape beside it.

What is used as it stands (imported or run, nothing in it changed):
  lsm_simulation.py          every launch and every braking run (run in a process of its own: the hidden part _LSM)
  rounds 11 to 13            the stator's tape-by-tape model that made data/lsm_stator_ruled.json (run in a process of its
                             own, the hidden part _M12, because those modules switch lsm_config.py to the old stator)
  round 45                   the bearing's magnets (design, field_yz), the thin-sheet drag (sheet_drag, derivation L6)
  round 44                   the looked-up plants and insulation (PLANT, ww, MLI_WARM, MLI_COLD, MLI_DIRECT)
New here:
  the turn as a bundle       one turn of the stator is 30 tapes soldered face to face, 3.2 mm by 3.0 mm.  Its cross-section is
                             cut into elements, each with the tape's voltage law, and run in time with the turn's own
                             alternating current and the field of the rest of the winding, of the sled's field coils and of
                             the bearing's magnets (SIM, S1 to S4).  Round 44's method (Section, run_pass) is the same method
                             for a winding that carries a steady current; here the current alternates.
"""
import os as _os, sys as _sys
for _k in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'):
    _os.environ.setdefault(_k, '1')      # the matrices here are small; several threads on a busy machine make them twenty times slower
ROOT = _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))
_sys.path.insert(0, ROOT)
_sys.path.insert(0, _os.path.join(ROOT, 'tools'))
import json
import math
import os
import subprocess
import sys
import time

import numpy as np

LOGS = os.path.join(ROOT, 'runs', 'round48_logs')
os.makedirs(LOGS, exist_ok=True)
MU0 = 4e-7 * math.pi
SIGMA = 5.670374e-8
trapz = getattr(np, 'trapezoid', None) or np.trapz
if hasattr(sys.stdout, 'reconfigure'):
    sys.stdout.reconfigure(encoding='utf-8', errors='replace')


class Log:
    def __init__(self, name):
        self.path = os.path.join(LOGS, name)
        self.f = open(self.path, 'w', encoding='utf-8')
        self('%s   (tools/round48_stator.py, %s)' % (name, time.strftime('%Y-%m-%d %H:%M')))

    def __call__(self, s=''):
        print(s, flush=True)
        self.f.write(s + '\n')

    def close(self):
        self.f.close()


def jsave(obj, name):
    json.dump(obj, open(os.path.join(LOGS, name), 'w'), indent=1, default=float)


def jload(name, folder=None):
    return json.load(open(os.path.join(folder or LOGS, name)))


# ----------------------------------------------------------------------------------------------------------------------
# THE STATOR AS THE REPOSITORY HAS IT (data/lsm_stator_ruled.json, lsm_config.py's section 6b)
# ----------------------------------------------------------------------------------------------------------------------
TAB = json.load(open(os.path.join(ROOT, 'data', 'lsm_stator_ruled.json'), encoding='utf-8'))
TAU = TAB['tau_p']                    # 6 m
W_COIL = TAB['w_coil']                # 2 m, the coil's height (across the track, in the wall of the U)
LAYERS = TAB['layers']                # 30 soldered layers in a turn
W_TAPE = TAB['tape_width']            # 3 mm
I_PK = TAB['I_peak']                  # 2,087.6 A, the coil's peak current
N_T = TAB['tapes_per_m']              # tapes for each meter of track in an active side, one side of the stator
TURNS_M = N_T / LAYERS                # turns for each meter of track in an active side, one side
ALPHA = TAB['alpha']                  # 0.4
V_CORNER = TAB['v_corner']
L_ACT = 10000.0 * TAB['active_fraction']      # 9,750 m of the sled faces stator
SIDES = TAB['sides']
PITCH = 8e-5 / 0.75                   # m for each soldered layer (tools/round12_stator_model.py: lim_hysteresis.TAPE_T / 0.75)
D_STACK = LAYERS * PITCH              # 3.2 mm
REG_LEN = dict(act=W_COIL, end=TAU, leg=2.0)     # m of each turn for each coil side: across the track, along it, the two legs (d = 1 m)
SITE = 500.0                          # m, a site (Chapter 14: 88,946 LIM sites at 500 m spacing, each with its own cryogenic plant)
L_SLED = 10000.0
DELTA = math.radians(60.0)
CYCLES_PASS = L_ACT / (2 * TAU)       # cycles a meter of stator sees while the sled passes: 812.5, at any speed
BOOK = dict(E_launch=5.7e12, site_launch=64e6, site_both=97e6, plant_kw=33.3, window_kw=21.4, spare_kw=11.9, per_day=10)   # Chapter 14, Section 14.5 and Table 14.2
DAY = 7                               # launches in a day (the brief, round 34)


# ----------------------------------------------------------------------------------------------------------------------
# Looked-up figures (runs/round48_logs/lookup_stator.md; the section cites each)
# ----------------------------------------------------------------------------------------------------------------------
# T5: a 12 mm tape measured at the Robinson Research Institute (Fujikura FESC), field across the tape, A for a cm of width
FESC_B = (0.0, 0.2, 0.3, 0.5, 0.7, 1.0)
FESC = {77.5: (496.9, 218.6, 181.9, 146.7, 128.2, 109.7), 70.0: (855.2, 501.5, 434.1, 365.1, 328.4, 295.6), 60.0: (1371.4, 990.4, 884.7, 761.3, 694.4, 629.6),
        50.0: (1958.0, 1573.2, 1432.4, 1259.0, 1155.3, 1055.3), 30.0: (3722.9, 3386.1, 3157.1, 2797.8, 2560.4, 2323.1), 20.0: (5123.6, 4893.5, 4674.8, 4217.5, 3850.3, 3464.6)}
SP_AP = {65.0: (898.8, 621.9, 556.0, 483.6, 440.2, 392.8)}     # T5: SuperPower AP at 65 K, the same columns, for comparison
N_LAW = 20.0                # T5/T8: the exponent of the voltage law, 15 to 25 at 65 to 77 K below 1 T (25 to 33 with no field)
E_CRIT = 1e-4               # V/m, the criterion of those measurements (1 microvolt for a centimeter)
LIMIT = 0.25                # the most an element's current may change in one step of Newton's method, as a share of its critical current
RHO = dict(hastelloy=124e-8, ss304=51.5e-8, ss304_295=72.3e-8, ti64=150e-8, al6061=1.67e-8, al6061_295=4.19e-8, al1100=0.32e-8, al1100_295=2.96e-8, ag=0.27e-8)   # ohm m at 77 K unless marked (T4: Ekin 2006, Appendix A6.5)
SOLDER_RHO = 3.7e-8         # ohm m, Sn60Pb40 at 77 K (T9: Tsui, Surrey and Hampshire 2016)
MLI_OHM_SQ = 1.0            # ohm for a square of one aluminized face of an insulation foil, 1,000 angstrom (T10: Sheldahl Red Book)
MLI_BETA, MLI_ALPHA = 3.741e-9, 1.401e-4     # T2: the LHC's formula for N layers (Parma 2014, Eq. 30): q = beta/(N+1) (T1^4 - T2^4) + alpha/(N+1) (T1+T2)/2 (T1-T2), W/m2
N2 = {65.0: dict(rho=859.60, cp=2003.4, p=0.17404), 70.0: dict(rho=838.51, cp=2014.5, p=0.38545)}       # T3: NIST WebBook, saturated liquid: kg/m3, J/kg/K, bar
N2_TRIPLE = 63.151          # K (T3: the lower end of NIST's saturation table)
H2 = {20.0: dict(rho=71.135, cp=9568.8, p=0.93414)}            # T3: parahydrogen, saturated liquid
HE = {30.0: dict(rho=15.764, cp=5406.4), 50.0: dict(rho=9.4262, cp=5269.5)}     # T3: helium gas at 10 bar
LEAD_W_KA = 45.0            # W for a kiloampere, a conduction-cooled lead to 77 K at its design current (round 44 C17: Ballarino 2014)
LEAD_ZERO = 0.62            # the share of that with no current in the lead (T6: a worked lead, MICE Note 219)


TAPE0 = 'fesc'              # the tape the runs of Parts B and C are on: the looked-up Fujikura FESC table above (T5)
PERP = 0.0                  # degrees: the field along the tape's normal, in the database's convention (tools/tapes_measured.py)
_TM = {}
BEYOND = set()              # (tape, T) pairs for which a figure went past the measured range


def tapes_module():
    """The shared module of measured tapes (tools/tapes_measured.py), once its marker is there; None before."""
    if 'm' not in _TM:
        ok = os.path.exists(os.path.join(ROOT, 'runs', 'round50_logs', 'tapes_ready.json')) and os.path.exists(os.path.join(ROOT, 'tools', 'tapes_measured.py'))
        if ok:
            import tapes_measured as tm
            _TM['m'] = tm
        else:
            _TM['m'] = None
    return _TM['m']


def ic_cm(T, B, tape=TAPE0, theta=None):
    """A tape's critical current (A for a cm of width) at T (K) with the field B (T) across it.  tape 'fesc': the
    looked-up table above (T5); between the measured temperatures the logarithm is taken as straight in T, and above 1 T
    the last slope is carried.  Any other tape: the shared module of measured tapes.  theta None: the field along the
    tape's normal.  theta in degrees from the normal: B is the whole field and the lower of the two sides (+theta and
    -theta) is taken, because the field alternates and some tapes are grown tilted.  Outside the measured range the
    module's 'design' figure is taken, or its lowest over all angles, and the pair is noted in BEYOND."""
    if tape != TAPE0:
        tm = tapes_module()
        angs = (PERP,) if theta is None else (float(theta), -float(theta))
        vals = [float(tm.ic_cm(tape, T, abs(B), angle=a, source='measured')) for a in angs]
        vals = [v for v in vals if v == v]
        if not vals:
            BEYOND.add((tape, T))
            for a in angs + (None,):
                v = float(tm.ic_cm(tape, T, abs(B), angle=a, source='design'))
                if v == v:
                    vals.append(v)
                    break
        if not vals:
            v = float(tm.ic_cm(tape, T, abs(B), angle=None, source='slope'))
            vals = [v]
        return min(vals)
    Ts = sorted(FESC)
    T = min(max(T, Ts[0]), Ts[-1])
    j = max(k for k in range(len(Ts) - 1) if Ts[k] <= T)
    u = (T - Ts[j]) / (Ts[j + 1] - Ts[j])
    B = abs(B)
    lo = np.interp(B, FESC_B, np.log(FESC[Ts[j]])); hi = np.interp(B, FESC_B, np.log(FESC[Ts[j + 1]]))
    if B > 1.0:
        for arr, key in ((0, Ts[j]), (1, Ts[j + 1])):
            sl = (math.log(FESC[key][-1]) - math.log(FESC[key][-2])) / (math.log(1.0) - math.log(0.7))
            val = math.log(FESC[key][-1]) + sl * math.log(B)
            if arr == 0:
                lo = val
            else:
                hi = val
    return float(math.exp((1 - u) * lo + u * hi))


# ----------------------------------------------------------------------------------------------------------------------
# HIDDEN PARTS: a launch by lsm_simulation.py, and rounds 11 to 13's model, each in a process of its own
# ----------------------------------------------------------------------------------------------------------------------
def _lsm_main(arg, out):
    """One run of lsm_simulation.run_lsm_simulation with its braking, in this process only (no default is changed on disk)."""
    import contextlib
    os.environ.setdefault('MPLBACKEND', 'Agg')
    a = json.loads(open(arg).read())
    import lsm_config as cfg
    import lsm_simulation as sim
    import lsm_physics as phys
    cfg.V_LAUNCH = float(a['v']); cfg.M_SPACECRAFT = a['mass_t'] * 1e3; cfg.M_SLED_PER_M = a['sled_kgm']; cfg.M_SLED_EXTRA = a['extra_t'] * 1e3
    cfg.calc_derived()
    with open(out + '.txt', 'w', encoding='utf-8') as f, contextlib.redirect_stdout(f):
        sim.run_lsm_simulation(False, brake=True)
    n = 10
    P = np.array(sim.data_P_hysteresis)
    np.savez(out + '.npz', t=np.array(sim.data_t)[::n], v=np.array(sim.data_v)[::n], x=np.array(sim.data_x)[::n], F=np.array(sim.data_F)[::n], P=P[::n], I=np.array(sim.data_I_stator)[::n],
             Bs=np.array(sim.data_B_sled)[::n], a=np.array(sim.data_a)[::n], bt=np.array(sim.brake_t)[::n], bv=np.array(sim.brake_v)[::n], bx=np.array(sim.brake_x)[::n], bP=np.array(sim.brake_P_heat)[::n],
             bF=np.array(sim.brake_F)[::n])
    al = cfg.N_UNITS * cfg.N_POLES_PER_UNIT * cfg.TAU_P
    pass_end = phys.calc_stator_heat_strip(sim.launch_result['v'], cfg.STATOR_TABLE, al, cfg.N_LIM_SIDES)
    json.dump(dict(launch=sim.launch_result, brake=sim.brake_result, L_RING=cfg.L_RING, M_TOTAL=cfg.M_TOTAL, M_SLED=cfg.M_SLED_HARDWARE, I_PEAK=cfg.I_PEAK, COILS_Q=cfg.COILS_Q, K_W=cfg.K_W,
                   P_STATOR_MAX=cfg.P_STATOR_MAX, F_PEAK=cfg.F_PEAK_DESIGN, T_STATOR=cfg.T_STATOR, G_GAP=cfg.G_GAP, B_SLED=cfg.B_SLED_NOMINAL, active_len=al, P_peak=float(P.max()),
                   pass_end=list(pass_end), dt=cfg.DT, v_casing=cfg.V_CASING_SPACE), open(out + '.json', 'w'), default=float)


def _m12_main(out):
    """Rounds 11 to 13's tape-by-tape model of the ruled stator, region by region (as tools/round13_stator_table.py runs it)."""
    os.environ['ORBITAL_RING_LSM_STATOR'] = 'table96'
    import round11_stator_model as m
    import round12_stator_model as m12
    import lsm_config as cfg
    st = m.Stator(6.0, 'edge', 0.003, 70.0, 1.0, 1.0)
    sled = m12.sled_ratios(6.0, 13, 0.2)
    m12.apply_sled(st, sled)
    W = m.W; L_act = cfg.L_SLED * m.ACTIVE
    F = TAB['F_design']
    K1 = 2 * F / (st.sides * m.B0N * math.sin(m.DELTA) * W * L_act); Kb = K1 / m.KD
    f3 = m12._fields(st, Kb, m.B0N)
    ics = [m12._region(a, b, Kb, c, d, 1.0, st.w_t, st.T, 1e-3)[0] for a, b, c, d in f3]
    i_t = m.SHARE * min(ics); n_t = Kb / i_t
    d_stack = 30 * m12.PITCH
    rows = []
    for s in (1.0, 0.5, 0.25, 1.0 / 6.0):
        K = Kb * s ** 0.6; B0 = m.B0N * s ** 0.4
        reg = {}
        for name, (a, b, c, d) in zip(('act', 'end', 'leg'), m12._fields(st, K, B0)):
            icm, qh, qs, qf, Bn2, Bp, Btm, Bnm = m12._region(a, b, K, c, d, i_t * s ** 0.6, st.w_t, st.T, d_stack)
            Bn = a * K + c; Bt = b * K + d
            Bm = np.hypot(Bn, Bt).mean(axis=1); thm = np.degrees(np.arccos(np.clip(Bn.mean(axis=1) / np.maximum(Bm, 1e-30), 0, 1)))
            Ic = m.ic(Bm, thm, st.w_t, st.T)
            qn = float(np.mean(m.lh.q_norris_strip(i_t * s ** 0.6, Ic)))
            reg[name] = dict(ic_min=icm, ic_mean=float(Ic.mean()), qh=qh, qs=qs, qn=qn, Bp=Bp, Btm=Btm, Bnm=Bnm, own_n=float(np.mean(a)) * K, own_n_max=float(np.max(a)) * K, own_t=float(np.mean(b)) * K,
                             own_t_max=float(np.max(b)) * K, sled_n=float(c), sled_t=float(d))
        rows.append(dict(s=s, K=K, B0=B0, i_t=i_t * s ** 0.6, reg=reg))
    json.dump(dict(Kb=Kb, K1=K1, i_t=i_t, n_t=n_t, ic_regions=ics, d_stack=d_stack, sled={k: v for k, v in sled.items()}, rx=st.rx, rz=st.rz, c_run=st.c_run, c_end=st.c_end, leg_x=getattr(st, 'leg_x', None),
                   leg_decay=st.leg_decay, B_avg=st.B_avg, i_net=st.i_net, tape_t=m.lh.TAPE_T, tape_rho=m.lh.TAPE_RHO, eddy_G=m.EDDY_G, rows=rows), open(out, 'w'), indent=1, default=float)


def sub(mode, *args):
    env = dict(os.environ, MPLBACKEND='Agg', PYTHONUTF8='1')
    env.pop('ORBITAL_RING_LSM_STATOR', None)
    r = subprocess.run([sys.executable, os.path.abspath(__file__), mode] + list(args), env=env, capture_output=True, text=True, cwd=ROOT)
    if r.returncode != 0:
        raise RuntimeError('%s failed:\n%s' % (mode, r.stderr[-3000:]))


def m12():
    p = os.path.join(LOGS, 'partA_round13_model_regions.json')
    if not os.path.exists(p):
        sub('_M12', p)
    return json.load(open(p))


def sled_figures():
    """The two sleds of the mixed arrangement: round 44 Part E's, and round 45's with the corrected ladder at a margin of 1.5."""
    E = jload('partE.json', os.path.join(ROOT, 'runs', 'round44_logs'))
    D42 = jload('partD.json', os.path.join(ROOT, 'runs', 'round42_logs'))
    G = jload('partG.json', os.path.join(ROOT, 'runs', 'round45_logs'))
    zone = 240.0
    s44 = dict(sled_kgm=D42['sled_kgm'] + E['flb']['m_sled'], extra_t=(D42['extra'] + (E['fl']['m_sled'] - E['flb']['m_sled']) * zone) / 1e3)
    bare = G['H2']['rest']['m_mag']
    s45 = dict(sled_kgm=355.0 + bare, extra_t=(G['res']['1.5']['m_mag'] - bare) * zone / 1e3)
    return s44, s45


def launch(name, v, mass_t, sled):
    """A launch and its braking by lsm_simulation.py (SIM), kept under runs/round48_logs/md."""
    d = os.path.join(LOGS, 'md'); os.makedirs(d, exist_ok=True)
    base = os.path.join(d, 'stator_%s' % name)
    if not os.path.exists(base + '.json'):
        arg = base + '_arg.json'
        json.dump(dict(v=v, mass_t=mass_t, sled_kgm=sled['sled_kgm'], extra_t=sled['extra_t']), open(arg, 'w'))
        sub('_LSM', arg, base)
    J = json.load(open(base + '.json'))
    Z = np.load(base + '.npz')
    J.update({k: Z[k] for k in Z.files})
    J['name'] = name; J['log'] = os.path.relpath(base + '.txt', ROOT).replace('\\', '/')
    return J


CASES = (('design44', 30000.0, 5000.0, 0, 'the design launch, round 44 Part E\'s sled'),
         ('design45', 30000.0, 5000.0, 1, 'the design launch, round 45\'s sled (margin 1.5)'),
         ('crew', 15800.0, 5000.0, 0, 'a crewed launch to the 3 g limit, 5,000 t'),
         ('moon5000', 9984.0, 5000.0, 0, 'transfer to the Moon (Table 10.1), 5,000 t'),
         ('moon500', 9984.0, 500.0, 0, 'transfer to the Moon, a light spacecraft of 500 t'),
         ('geo500', 9284.0, 500.0, 0, 'transfer to geosynchronous orbit, 500 t'))


def all_launches():
    s = sled_figures()
    return {c[0]: launch(c[0], c[1], c[2], s[c[3]]) for c in CASES}


def ring_spread(L, heat_of_v=None):
    """How a launch's and its braking's heat lies along the ring: J on each site (500 m), launch and braking apart.
    heat_of_v: a function of speed that gives W for the whole stator under the sled; None: lsm_simulation.py's own."""
    Lr = L['L_RING']; n = int(round(Lr / SITE))
    out = []
    for t, v, x, P in ((L['t'], L['v'], L['x'], L['P']), (L['bt'], L['bv'], L['bx'], L['bP'])):
        if heat_of_v is not None:
            P = np.array([heat_of_v(float(q)) for q in v])
        dt = np.gradient(t)
        Ec = np.concatenate([[0.0], np.cumsum(P * dt)])
        xe = np.concatenate([x, [x[-1] + v[-1] * dt[-1]]])
        edges = np.arange(math.floor(xe[0] / SITE), math.ceil(xe[-1] / SITE) + 1) * SITE
        e = np.diff(np.interp(edges, xe, Ec))
        idx = (np.round(edges[:-1] / SITE).astype(int)) % n
        site = np.bincount(idx, weights=e, minlength=n)
        out.append(site)
    return out


# ----------------------------------------------------------------------------------------------------------------------
# THE TURN AS A BUNDLE, RUN IN TIME (SIM, S1 to S4)
# ----------------------------------------------------------------------------------------------------------------------
def norris_strip(i, Ic):
    """J for each meter and cycle: a thin strip that carries an alternating current of peak i x Ic (T1, Grilli et al. Eq. 43)."""
    return MU0 * Ic ** 2 / math.pi * ((1 + i) * math.log(1 + i) + (1 - i) * math.log(1 - i) - i * i)


def norris_ellipse(i, Ic):
    """The same for a wire of round or elliptical section (T1, Grilli et al. Eq. 42)."""
    return MU0 * Ic ** 2 / (2 * math.pi) * ((2 - i) * i + 2 * (1 - i) * math.log(1 - i))


def brandt_strip(Ic, w, Ba):
    """J for each meter and cycle: a thin strip of width w in a field across it that swings by Ba each way (T1, Eq. 40)."""
    x = Ba / MU0 / (Ic / (math.pi * w))
    return MU0 * w * Ic * (Ba / MU0) * ((2 / x) * math.log(math.cosh(x)) - math.tanh(x))


def slab_loss(Ba, Bp):
    """J for each cubic meter and cycle: a slab of half width a in a field along its faces, Bp = mu0 Jc a (T1, Eq. 35)."""
    return 2 * Ba ** 3 / (3 * MU0 * Bp) if Ba < Bp else Bp / (3 * MU0) * (6 * Ba - 4 * Bp)


class Bundle:
    """A conductor's cross-section cut into nu x nw elements that all run along the conductor.  u is the direction through
    the tapes' faces (the stack's thickness du), w the direction across the tapes' width (dw).  The elements are joined
    at the ends (the layers of a turn are soldered face to face), so they share one voltage and one current in all (S1)."""

    def __init__(self, du, dw, nu, nw, ns=2, grade=1.0):
        self.du, self.dw, self.nu, self.nw, self.grade = du, dw, nu, nw, grade

        def edges(d, n):
            # grade 1: equal elements.  grade 2: thin at the two surfaces, where the field enters, and wide in the middle (S2)
            tau = np.abs(2 * np.arange(n + 1) / n - 1.0)
            return 0.5 * d * np.sign(2 * np.arange(n + 1) / n - 1.0) * (1.0 - (1.0 - tau) ** grade)
        eu_, ew_ = edges(du, nu), edges(dw, nw)
        u = 0.5 * (eu_[1:] + eu_[:-1]); w = 0.5 * (ew_[1:] + ew_[:-1])
        U, Wm = np.meshgrid(u, w, indexing='ij')
        EU, EW = np.meshgrid(np.diff(eu_), np.diff(ew_), indexing='ij')
        self.u, self.w = U.ravel(), Wm.ravel()
        self.eu, self.ew = EU.ravel(), EW.ravel()
        self.N = self.u.size
        self.area = self.eu * self.ew
        # inductances: each element is a small rectangle; the mean over points spread in each (more along its longer side),
        # the same point of the same element by its geometric mean distance (S2)
        r = float(np.median(np.maximum(self.eu, self.ew) / np.minimum(self.eu, self.ew)))
        n_u = n_w = ns
        if grade == 1.0 and r > 1.5:
            if self.eu[0] > self.ew[0]:
                n_u = min(8, max(ns, int(round(ns * r))))
            else:
                n_w = min(8, max(ns, int(round(ns * r))))
        elif grade != 1.0:
            n_u = n_w = max(ns, 3)
        fu = (np.arange(n_u) + 0.5) / n_u - 0.5
        fw = (np.arange(n_w) + 0.5) / n_w - 0.5
        pts = [(self.u + a * self.eu) + 1j * (self.w + b_ * self.ew) for a in fu for b_ in fw]
        rg = 0.2235 * (self.eu / n_u + self.ew / n_w)
        M = np.zeros((self.N, self.N))
        idx = np.arange(self.N)
        for pa in range(len(pts)):
            for pb in range(len(pts)):
                d = np.abs(pts[pa][:, None] - pts[pb][None, :])
                if pa == pb:
                    d[idx, idx] = rg
                M += -MU0 / (2 * math.pi) * np.log(d)
        self.M = M / len(pts) ** 2
        # the field at each element's middle for an ampere in each other element (through the faces, along the faces)
        du_ = self.u[:, None] - self.u[None, :]; dw_ = self.w[:, None] - self.w[None, :]
        r2 = du_ ** 2 + dw_ ** 2
        np.fill_diagonal(r2, 1.0)
        self.Gu = -MU0 / (2 * math.pi) * dw_ / r2
        self.Gw = MU0 / (2 * math.pi) * du_ / r2
        np.fill_diagonal(self.Gu, 0.0); np.fill_diagonal(self.Gw, 0.0)

    def ic_map(self, T, layers, I_pk, Bu_ext, w_tape=None, total=False, tape=TAPE0, Bw_ext=0.0):
        """Each element's critical current (A) from the looked-up tape at T, at the field through the tapes' faces where it
        lies: the bundle's own at the peak of its current (spread evenly) and the outside field's swing.  total: the size
        of the whole field in place of the part through the faces (the low bound)."""
        w_tape = self.dw if w_tape is None else w_tape
        share = self.area / self.area.sum()
        one = I_pk * share
        bu = self.Gu @ one; bw = self.Gw @ one
        B = np.hypot(bu, Bu_ext) if not total else np.sqrt(bu ** 2 + bw ** 2 + Bu_ext ** 2)
        if tape == TAPE0:
            ic_tape = np.array([ic_cm(T, b, tape) for b in B]) * w_tape * 100.0
        else:
            # a measured tape: the whole field at the element and its angle from the tape's normal (the full dataset)
            bu_t = np.hypot(bu, Bu_ext); bw_t = np.hypot(bw, Bw_ext)
            ic_tape = np.array([ic_cm(T, math.hypot(a_, b_), tape, math.degrees(math.atan2(b_, a_))) for a_, b_ in zip(bu_t, bw_t)]) * w_tape * 100.0
        return ic_tape * layers * share

    def run(self, Ic, I_pk, period, Bu=(0.0, 0.0), Bw=(0.0, 0.0), n=N_LAW, cycles=2.0, steps=120, extra=None, quiet=True):
        """The bundle carries I_pk cos(theta) and sits in an outside field with the parts Bu[0] cos(theta - Bu[1]) through
        the faces and Bw[0] cos(theta - Bw[1]) along them; theta = omega t - 90 degrees, so that the run starts with no
        current in the bundle (a start with current in it leaves a current frozen in the middle that no cycle removes).  extra: (amplitude through the faces, along the faces, how
        many times the frequency) of a second outside field (the bearing's magnets).  Returns the heat of the last cycle
        (J for each meter of conductor) and of the first, and how the run went."""
        N = self.N
        om = 2 * math.pi / period
        dt = period / steps

        def a_ext(t):
            th = om * t - math.pi / 2
            bu = Bu[0] * math.cos(th - Bu[1]); bw = Bw[0] * math.cos(th - Bw[1])
            if extra is not None:
                bu += extra[0] * math.sin(extra[2] * om * t); bw += extra[1] * math.cos(extra[2] * om * t)
            return bu * self.w - bw * self.u

        def i_tr(t):
            return I_pk * math.sin(om * t)
        L_ref = MU0 / (2 * math.pi)
        I_ref = float(np.median(Ic))
        LI = L_ref * I_ref
        Mr = self.M / L_ref
        J = np.zeros((N + 1, N + 1))
        J[:N, N] = -1.0
        J[N, :N] = 1.0
        s = np.zeros(N)                        # no current at the start; the field that is there at the start is taken as already inside
        s_prev = s.copy()
        A_prev = a_ext(0.0)
        q_cyc = []
        q = 0.0
        q2 = 0.0
        e_eff = 0.0
        bad = 0
        e_max = 0.0
        n_steps = int(round(cycles * steps))
        cap = Ic * 1e6 ** (1.0 / n)             # no element is let past the current at which its electric field is a million times the criterion
        its = 0
        for k in range(1, n_steps + 1):
            t = k * dt
            A_new = a_ext(t)
            dA = A_new - A_prev
            s_new = s + 0.5 * (s - s_prev)       # a first guess from the last step
            Uu = 0.0
            for it in range(60):
                its += 1
                x = np.abs(s_new) / Ic
                E = E_CRIT * np.sign(s_new) * x ** n
                dE = E_CRIT * n * x ** (n - 1) / Ic
                F1 = (self.M @ (s_new - s) + dA + E * dt) / LI - Uu
                F2 = (s_new.sum() - i_tr(t)) / I_ref
                res = max(float(np.abs(F1).max()), abs(F2))
                if res < 1e-8:
                    break
                J[:N, :N] = Mr
                J[np.arange(N), np.arange(N)] += dE * dt / L_ref
                step = np.linalg.solve(J, -np.concatenate([F1, [F2]]))
                ds = step[:N] * I_ref
                lim = float(np.max(np.abs(ds) / Ic))
                al = min(1.0, LIMIT / lim) if lim > 0 else 1.0
                s_new = np.clip(s_new + al * ds, -cap, cap); Uu = Uu + al * step[N]
            else:
                bad += 1
            x = np.abs(s_new) / Ic
            E = E_CRIT * np.sign(s_new) * x ** n
            q += float((s_new * E).sum()) * dt
            q2 += float((s_new * E * np.abs(E)).sum()) * dt
            e_max = max(e_max, float(np.abs(E).max()))
            s_prev, s, A_prev = s, s_new, A_new
            if k % steps == 0 or k == n_steps:
                e_eff = q2 / max(q, 1e-300)
                q_cyc.append(q); q = 0.0; q2 = 0.0
                if not quiet:
                    print('      cycle %d: %.5g J/m, %d steps did not settle' % (len(q_cyc), q_cyc[-1], bad), flush=True)
        # the last whole cycle: with cycles = 2 it is the second
        return dict(q=q_cyc[-1] if (n_steps % steps == 0) else float('nan'), q_first=q_cyc[0], bad=bad, its=its / n_steps, e_max=e_max, e_eff=e_eff, period=period, x_max=float(x.max()), Ic=float(Ic.sum()), i=I_pk / float(Ic.sum()) if I_pk else 0.0)

    def run_cs(self, Ic, I_pk, Bu=(0.0, 0.0), Bw=(0.0, 0.0), extra=None, n=100.0):
        """The critical state: a steep voltage law, and a period chosen so that the electric field where the heat is made is
        the 1 microvolt for a centimeter at which the critical current is defined.  A first run of one cycle finds that
        field (the mean weighted by the heat); the period is then set and the run made (S4)."""
        r = self.run(Ic, I_pk, 20.0, Bu=Bu, Bw=Bw, n=n, cycles=1.0, extra=extra)
        per = min(max(20.0 * r['e_eff'] / E_CRIT, 1e-3), 2e4)
        return self.run(Ic, I_pk, per, Bu=Bu, Bw=Bw, n=n, extra=extra)


def turn_bundle(nu=14, nw=14):
    """One turn of the stator: 30 tapes of 3 mm soldered face to face, 3.2 mm through the faces by 3.0 mm across the width."""
    key = (nu, nw)
    if key not in _TB:
        _TB[key] = Bundle(D_STACK, W_TAPE, nu, nw, grade=2.0)
    return _TB[key]


_TB = {}


# ----------------------------------------------------------------------------------------------------------------------
# CHECKS (the tool against cases with a known answer)
# ----------------------------------------------------------------------------------------------------------------------
def part_chk():
    log = Log('partB1_checks.txt')
    out = {}
    log('Checks of the run in time of a conductor\'s cross-section (class Bundle) against formulas with a known answer.  The formulas are for a')
    log('superconductor in the critical state, so the checks are run with a steep voltage law (exponent 100) at the period that puts the electric field')
    log('where the heat is made at 1 microvolt for a centimeter, the field at which the critical current is defined (S4).  Sources: T1.')
    log()
    log('1. A THIN STRIP, 12 mm wide, 300 A, cut into 80 elements across its width.')
    S = Bundle(8e-5, 0.012, 1, 80)
    Ic = np.full(S.N, 300.0 / S.N)
    rows = []
    for Ba in (0.005, 0.02, 0.1):
        r = S.run_cs(Ic, 0.0, Bu=(Ba, 0.0))
        f = brandt_strip(300.0, 0.012, Ba)
        rows.append(dict(kind='field', Ba=Ba, run=r['q'], formula=f))
        log('   a field across it that swings by %.3f T: the run %.5g J/m a cycle; Brandt and Indenbom\'s strip (Eq. 40) %.5g J/m; ratio %.3f' % (Ba, r['q'], f, r['q'] / f))
    for i in (0.3, 0.5, 0.8):
        r = S.run_cs(Ic, i * 300.0)
        f = norris_strip(i, 300.0)
        rows.append(dict(kind='current', i=i, run=r['q'], formula=f))
        log('   an alternating current of %.1f of its limit: the run %.5g J/m a cycle; Norris\'s strip (Eq. 43) %.5g J/m; ratio %.3f' % (i, r['q'], f, r['q'] / f))
    for nn in (40.0, 20.0):
        r = S.run_cs(Ic, 150.0, n=nn)
        rows.append(dict(kind='current, exponent %.0f' % nn, i=0.5, run=r['q'], formula=norris_strip(0.5, 300.0)))
        log('   the same at 0.5 with exponent %.0f in place of 100: ratio %.3f' % (nn, r['q'] / norris_strip(0.5, 300.0)))
    S2 = Bundle(8e-5, 0.012, 1, 160)
    r = S2.run_cs(np.full(S2.N, 300.0 / S2.N), 150.0)
    rows.append(dict(kind='current, 160 elements', i=0.5, run=r['q'], formula=norris_strip(0.5, 300.0)))
    log('   the same at 0.5 with 160 elements: the run %.5g J/m a cycle; ratio %.3f' % (r['q'], r['q'] / norris_strip(0.5, 300.0)))
    out['strip'] = rows
    log()
    log('2. A SLAB.  A conductor 1 mm thick and 30 mm high, 12 x 60 elements, in a field along its height.  An endless slab is the formula\'s case; this one')
    log('   has ends, so a few percent more is expected.')
    S = Bundle(1e-3, 0.030, 12, 60)
    Jc = 2e8
    Ic = Jc * S.area
    Bp = MU0 * Jc * 0.5e-3
    rows = []
    for Ba in (0.03, 0.06, 0.2):
        r = S.run_cs(Ic, 0.0, Bw=(Ba, 0.0))
        f = slab_loss(Ba, Bp) * 1e-3 * 0.030
        rows.append(dict(Ba=Ba, Bp=Bp, run=r['q'], formula=f))
        log('   swing %.2f T (the slab is full at %.3f T): the run %.5g J/m a cycle; the slab formula (Eq. 35) %.5g J/m; ratio %.3f' % (Ba, Bp, r['q'], f, r['q'] / f))
    out['slab'] = rows
    log()
    log('3. THE TURN ITSELF: 3.2 mm by 3.0 mm, 4,000 A in all, the same everywhere, carrying an alternating current.  No formula is exact for a square;')
    log('   Norris\'s round wire (Eq. 42) and thin strip (Eq. 43) are the two ends.  First, how the answer moves with the number of elements (these four')
    log('   rows with exponent 40, to save time; the rest with 100).')
    rows = []
    for n_el, gr in ((8, 1.0), (12, 1.0), (16, 1.0), (24, 1.0), (10, 2.0), (14, 2.0), (20, 2.0)):
        S = Bundle(D_STACK, W_TAPE, n_el, n_el, grade=gr)
        Ic = 4000.0 * S.area / S.area.sum()
        t0 = time.time()
        r = S.run_cs(Ic, 2000.0, n=40.0)
        rows.append(dict(n=n_el, grade=gr, run=r['q'], wall=time.time() - t0, bad=r['bad']))
        log('   %2d x %2d elements, %s, half of its limit: the run %.5g J/m a cycle (%.0f s); round wire %.5g, strip %.5g' % (n_el, n_el, 'equal' if gr == 1.0 else 'thin at the surface', r['q'], time.time() - t0,
                                                                                                                 norris_ellipse(0.5, 4000.0), norris_strip(0.5, 4000.0)))
    S = turn_bundle()
    Ic = 4000.0 * S.area / S.area.sum()
    S12 = Bundle(D_STACK, W_TAPE, 12, 12)
    Ic12 = np.full(S12.N, 4000.0 / S12.N)
    log('   The elements carried from here on: 14 x 14, thin at the surface (the outermost is %.0f um thick).  Against the round wire at small currents,' % (S.eu.min() * 1e6))
    log('   where the current flows in a thin skin, and beside 12 x 12 equal elements, which lose the skin:')
    for i in (0.05, 0.1, 0.2, 0.3, 0.5, 0.7, 0.9):
        r = S.run_cs(Ic, i * 4000.0)
        r12 = S12.run_cs(Ic12, i * 4000.0) if i <= 0.3 else None
        rows.append(dict(n=14, i=i, run=r['q'], equal12=(r12['q'] if r12 else None), round=norris_ellipse(i, 4000.0)))
        log('   %.2f of its limit: the run %.5g J/m a cycle; round wire %.5g (ratio %.2f), strip %.5g%s' % (i, r['q'], norris_ellipse(i, 4000.0), r['q'] / norris_ellipse(i, 4000.0), norris_strip(i, 4000.0),
                                                                                                   '' if r12 is None else '; 12 x 12 equal elements %.5g' % r12['q']))
    out['turn'] = rows
    log()
    log('4. THE VOLTAGE LAW AND THE FREQUENCY.  The same turn at half of its limit with the looked-up exponent (%.0f) at the frequencies of the launch.' % N_LAW)
    r = S.run_cs(Ic, 2000.0)
    rows = [dict(f=1.0 / r['period'], n=100.0, run=r['q'], e_max=r['e_max'], x_max=r['x_max'], cs=True)]
    log('   the critical state (%.3g Hz, exponent 100): %.5g J/m a cycle' % (1.0 / r['period'], r['q']))
    for f_hz, nn in ((0.05, N_LAW), (40.0, N_LAW), (417.0, N_LAW), (2500.0, N_LAW), (2500.0, 40.0)):
        r = S.run(Ic, 2000.0, 1.0 / f_hz, n=nn)
        rows.append(dict(f=f_hz, n=nn, run=r['q'], e_max=r['e_max'], x_max=r['x_max']))
        log('   %7.2f Hz, exponent %2.0f: %.5g J/m a cycle; the largest electric field in the tape %.3g V/m, the largest current density %.2f of the critical one' % (f_hz, nn, r['q'], r['e_max'], r['x_max']))
    out['law'] = rows
    log('   The heat for a cycle falls as the frequency rises, because the voltage law lets the tape carry more than its critical current when the')
    log('   electric field is far above the 1 microvolt for a centimeter at which the critical current is defined.  At 2,500 Hz the model uses the law at')
    log('   fields ten thousand times that.  The law is not measured there: NOT VERIFIED.  The critical-state figure (the first row) is the one carried.')
    jsave(out, 'partB1_checks.json')
    log.close()


# ----------------------------------------------------------------------------------------------------------------------
# PART A: the stator as it stands, on the new sled
# ----------------------------------------------------------------------------------------------------------------------
def describe(L):
    """The figures of one launch that the tables carry."""
    Lr = L['L_RING']; n_sites = Lr / SITE
    la, br = L['launch'], L['brake']
    s_l, s_b = ring_spread(L)
    v_end = la['v']
    return dict(name=L['name'], loaded_t=L['M_TOTAL'] / 1e3, sled_t=L['M_SLED'] / 1e3, minutes=la['t'] / 60, km=la['x'] / 1e3, laps=la['x'] / Lr, v_end=v_end, g_out=la['a_out_g'],
                b_min=br['duration_s'] / 60, b_km=br['distance_m'] / 1e3, E_l=la['E_heat'], parts_l=la['E_heat_parts'], E_b=br['E_heat'], parts_b=br['E_heat_parts'],
                m_l=la['E_heat'] / Lr, m_b=br['E_heat'] / Lr, site_l=la['E_heat'] / n_sites, site_b=br['E_heat'] / n_sites, site_max=float((s_l + s_b).max()), site_min=float((s_l + s_b).min()),
                site_l_max=float(s_l.max()), pass_end_m=sum(L['pass_end']) / v_end, pass_end_site=sum(L['pass_end']) / v_end * SITE, pass_end_MW=sum(L['pass_end']) * SITE / L_SLED / 1e6,
                P_peak_MW=L['P_peak'] / 1e6, I_end=float(L['I'][-1]), B_end=float(L['Bs'][-1]), f_end=v_end / (2 * TAU), KE=la['KE'], log=L['log'])


def part_a():
    log = Log('partA_stator_as_it_stands.txt')
    R = all_launches()
    M = m12()
    s44, s45 = sled_figures()
    D = {k: describe(v) for k, v in R.items()}
    d = D['design44']
    Lr = R['design44']['L_RING']
    log('Part A.  The stator as it stands, on the mixed arrangement\'s sled.  Every launch and braking is a run of lsm_simulation.py (SIM); the stator\'s')
    log('figures are those of data/lsm_stator_ruled.json, which lsm_config.py reads.')
    log()
    log('1. THE STATOR (the same on every sled).  On the casing, in the two walls of the channel the sled runs in, all around the ring (%.0f km).' % (Lr / 1e3))
    kg = TAB['tape_kg_per_m_ring']
    log('   Pole pitch %.0f m; coils of %d turns, each turn %d tapes of %.0f mm soldered face to face, standing on edge; %.2f coils for each phase in each pole' % (TAU, TAB['n_turns'], LAYERS, W_TAPE * 1e3, TAB['coils_per_phase_per_pole_pitch']))
    log('   pitch on each side; %.2f coils on each meter of ring; a turn is %.0f m long.' % (SIDES * 3 * TAB['coils_per_phase_per_pole_pitch'] / TAU, TAB['turn_length']))
    log('   Tape: %.0f m and %.2f kg on each meter of ring (both sides), %.0f t around the ring.  Of each turn, %.0f m cross the track and push the sled' % (2 * TAB['tape_m_per_m_one_side'], kg, kg * Lr / 1e3, 2 * W_COIL))
    log('   (the active sides), %.0f m run along the track in two flat bands set 1 m back from the face (the end runs), and %.0f m are the legs between.' % (2 * TAU, 2 * REG_LEN['leg']))
    log('   So one fifth of the tape pushes, and four fifths is return path.')
    log('   The winding with its solder: %.1f cm2 for each meter of ring.  A turn is a bar %.1f mm by %.1f mm; there are %.1f of them side by side on each' % (2 * TAB['tape_m_per_m_one_side'] * W_TAPE * PITCH * 1e4, D_STACK * 1e3, W_TAPE * 1e3, TURNS_M))
    log('   meter of track in an active side, %.0f mm apart.' % (1e3 / TURNS_M))
    log('   Current: %.0f A at the peak in a coil, %.1f A in each tape, up to 5 km/s; above that it is lowered as (5 km/s / v)^%.1f: %.0f A at 30 km/s.' % (I_PK, TAB['tape_current'], 1 - ALPHA, I_PK * (1 / 6.0) ** (1 - ALPHA)))
    log('   Across each meter of track the winding carries %.0f A at the peak of its wave (%.0f A at 30 km/s).' % (TAB['K1'], TAB['K1'] * (1 / 6.0) ** (1 - ALPHA)))
    log('   Field: the book\'s measure (Equation 10.1) is mu0 K = %.3f T; the winding\'s own field at its face is half of that, %.3f T.  The sled\'s field' % (MU0 * TAB['K1'], MU0 * TAB['K1'] / 2))
    log('   coils put %.2f T on the stator up to 5 km/s, lowered as (5 km/s / v)^%.1f: %.3f T at 30 km/s.  Frequency: v / 12 m, 417 Hz at 5 km/s, 2,500 Hz at 30.' % (0.10, ALPHA, 0.10 * (1 / 6.0) ** ALPHA))
    log('   Mass on each meter of ring: the tape %.1f kg.  Formers, cold jacket, insulation and supports: the repository has no figure for the stator.' % kg)
    log('   By the rule the bearing\'s tables use (formers, cryostats and supports at one tape mass, Table 7.5) the stator is about %.0f kg on each meter [ASSUMED rule].' % (2 * kg))
    log()
    log('2. THE LAUNCHES (SIM).  Sled of round 44 Part E: %.2f kg on each meter and %.1f t under the spacecraft.  Sled of round 45 (corrected ladder,' % (s44['sled_kgm'], s44['extra_t']))
    log('   margin 1.5): %.2f kg on each meter and %.1f t under the spacecraft.' % (s45['sled_kgm'], s45['extra_t']))
    log('   %-52s | %8s %7s %8s %5s %6s | %7s %8s' % ('launch', 'loaded t', 'min', 'km', 'laps', 'g out', 'brake', 'km'))
    for c in CASES:
        q = D[c[0]]
        log('   %-52s | %8.0f %7.1f %8.0f %5.2f %6.2f | %7.1f %8.0f' % (c[4], q['loaded_t'], q['minutes'], q['km'], q['laps'], q['g_out'], q['b_min'], q['b_km']))
    log('   (g out: the net outward acceleration at the release.  Each launch is run at the motor\'s full thrust with lsm_simulation.py\'s cap of 1 g along')
    log('   the track; the braking is of the empty sled, at the motor\'s limits.)')
    log()
    log('3. THE HEAT IN THE STATOR\'S TAPE AS lsm_simulation.py HAS IT (SIM on its model; item 5 says what the model is).')
    log('   %-52s | %10s %10s %10s | %9s %9s | %9s %9s %9s | %9s %9s' % ('launch', 'launch J', 'braking J', 'both J', 'J/m', 'with br.', 'site MJ', 'with br.', 'worst', 'day of 7', 'kW mean'))
    for c in CASES:
        q = D[c[0]]
        both = q['E_l'] + q['E_b']
        log('   %-52s | %10.3e %10.3e %10.3e | %9.0f %9.0f | %9.1f %9.1f %9.1f | %6.0f MJ %9.2f' % (c[4], q['E_l'], q['E_b'], both, q['m_l'], q['m_l'] + q['m_b'], q['site_l'] / 1e6, (q['site_l'] + q['site_b']) / 1e6,
                                                                                         q['site_max'] / 1e6, DAY * (q['site_l'] + q['site_b']) / 1e6, DAY * (q['site_l'] + q['site_b']) / 86400e3))
    log('   (J/m: on each meter of ring, as a mean around the ring.  site: on each %.0f m, as a mean; "worst": the site that gets the most, launch and' % SITE)
    log('   braking together, because the laps do not cover the ring evenly.  day of 7: seven such launches with their braking on a site, and that as a')
    log('   steady load.)')
    log('   In parts, the design launch (round 44\'s sled): hysteresis %.3e J, eddy currents in the tape\'s metal %.3e J, the soldered layers %.3e J.' % tuple(d['parts_l']))
    log('   The braking: %.3e, %.3e and %.3e J.' % tuple(d['parts_b']))
    log()
    log('4. ONE PASS.  A meter of stator sees %.1f cycles while the sled passes, at any speed.' % CYCLES_PASS)
    T = TAB
    q1 = (T['q_hyst'][-1] + T['q_sold'][-1]) * SIDES * CYCLES_PASS
    log('   Below 5 km/s (full current, full field): %.1f kJ on each meter of ring for a pass, %.1f MJ on a site.' % (q1 / 1e3, q1 * SITE / 1e6))
    log('   %-52s | %9s %7s %9s | %10s %10s %10s' % ('at the release', 'A', 'T', 'Hz', 'J/m a pass', 'MJ a site', 'MW a site'))
    for c in CASES:
        q = D[c[0]]
        log('   %-52s | %9.0f %7.4f %9.0f | %10.0f %10.2f %10.1f' % (c[4], q['I_end'], q['B_end'], q['f_end'], q['pass_end_m'], q['pass_end_site'] / 1e6, q['pass_end_MW']))
    log('   (A: the coil\'s peak current there; T: the sled\'s field at the stator; MW a site: while the sled is over it.)')
    log()
    log('5. WHAT THE MODEL OF THE STATOR\'S HEAT IS (read from lsm_physics.calc_stator_heat_strip and tools/round11, 12 and 13).')
    log('   lsm_simulation.py does not work the heat out itself.  At each step it reads a table (data/lsm_stator_ruled.json) made once by')
    log('   tools/round13_stator_table.py: joules for each meter of track and each cycle, against the speed.  The table is the sum of three things:')
    log('   a. HYSTERESIS, each tape taken BY ITSELF as a thin strip: Brandt and Indenbom\'s formula for the field through the tape\'s face, and Norris\'s')
    log('      strip formula for the current of ONE tape (%.1f A of a %.0f A tape).' % (T['tape_current'], 2 * T['tape_current']))
    log('   b. THE SOLDERED LAYERS: the 30 tapes of a turn as one slab %.1f mm thick, for the field along the tapes\' faces (Bean\'s slab).' % (D_STACK * 1e3))
    log('   c. EDDY CURRENTS in the tape\'s own metal for the field through its face, pi^2 f^2 w^3 G B^2 / 6, with G = %.0f siemens (80 um of Hastelloy, 2 um of silver).' % T['eddy_sheet_conductance'])
    log('   The fields are: the winding\'s own, as an even sheet of current (%.3f T at the tape\'s edges), and the sled\'s field coils\' (0.10 T, 13 loops a pole,' % (MU0 * M['Kb'] / 2))
    log('   by Biot and Savart).  The critical current is the repository\'s measured 70 K tape at the field and angle where each tape sits.')
    log('   By region, at full current (below 5 km/s), for each meter of tape and cycle:')
    log('   %-22s | %9s %9s | %10s %10s | %11s %11s %11s' % ('', 'tape A', 'limit A', 'through T', 'along T', 'strip J/m', 'Norris J/m', 'slab J/m'))
    r0 = M['rows'][0]['reg']
    for name, nm in (('act', 'active sides (2 m)'), ('end', 'end runs (6 m)'), ('leg', 'legs (2 m)')):
        g = r0[name]
        log('   %-22s | %9.1f %9.1f | %10.4f %10.4f | %11.5f %11.6f %11.6f' % (nm, M['i_t'], g['ic_mean'], g['Bnm'], g['Btm'], g['qh'] - g['qn'], g['qn'], g['qs']))
    tot = sum(N_T * REG_LEN[k] * (r0[k]['qh'] + r0[k]['qs']) for k in REG_LEN)
    log('   Summed over the %.0f tapes and the 10 m of a turn\'s half: %.1f J for each meter of track and cycle (the table has %.1f).' % (N_T, tot, T['q_hyst'][-1] + T['q_sold'][-1]))
    log('   WHAT IT LEAVES OUT:')
    log('   - The turn\'s own current as ONE conductor.  Thirty tapes soldered together carry %.0f A in a bar 3.2 mm by 3.0 mm.  The field of that current at' % I_PK)
    log('     the bar\'s own surface is about %.2f T, seven times the %.3f T the model takes for the winding\'s own field.  Norris\'s formula for one tape' % (MU0 * I_PK / (2 * (D_STACK + W_TAPE)), MU0 * M['Kb'] / 2))
    log('     at %.0f A misses it.  Part B item 1 works it out.' % T['tape_current'])
    log('   - That the tapes of a turn screen each other from the field through their faces (round 44 Part B).  The model has every tape see it whole.')
    log('   - The current and the field together.  The model adds the heat of each as if the other were not there.')
    log('   - Any metal that is not tape: the solder, the cold jacket, formers, shields, the wall (Part B item 2).')
    log('   - The bearing\'s magnets (Part B item 3) and the ladders (Part B item 4).')
    log('   - The cryostat\'s leak, the supports and the current leads: no heat that is there between launches is in it (Part B item 5, Part D).')
    log('   - Harmonics of the inverter\'s current, and the higher waves of a real winding of %.1f coils a pole.' % (3 * T['coils_per_phase_per_pole_pitch']))
    log()
    b = BOOK
    log('6. AGAINST THE BOOK.  The book has %.1e J in the stator\'s tape for the design launch, %.0f MJ for each site and %.0f MJ with the braking, for the old' % (b['E_launch'], b['site_launch'] / 1e6, b['site_both'] / 1e6))
    log('   sled (10,250 t loaded, 189.7 min, 222,015 km).  lsm_simulation.py on the new sled gives %.2e J, %.1f MJ and %.1f MJ: less, because the' % (d['E_l'], d['site_l'] / 1e6, (d['site_l'] + d['site_b']) / 1e6))
    log('   lighter sled covers %.0f km in place of 222,015 km.  The braking of the lighter empty sled leaves %.2f of the launch\'s heat (the book: about half).' % (d['km'], d['E_b'] / d['E_l']))
    d5 = D['design45']
    log('   Round 45\'s sled (%.0f t): %.2e J, %.1f MJ and %.1f MJ, %.1f %% more than round 44\'s.  The difference does not matter here; round 44 Part E\'s' % (d5['loaded_t'], d5['E_l'], d5['site_l'] / 1e6, (d5['site_l'] + d5['site_b']) / 1e6, 100 * (d5['E_l'] + d5['E_b']) / (d['E_l'] + d['E_b']) - 100))
    log('   sled (%.0f t, %.1f min, braking %.1f min) is carried through this round.' % (d['loaded_t'], d['minutes'], d['b_min']))
    jsave(dict(cases=D, sleds=dict(r44=s44, r45=s45), stator={k: v for k, v in TAB.items() if not isinstance(v, list)}, regions=M, pass_low=q1), 'partA.json')
    log.close()


# ----------------------------------------------------------------------------------------------------------------------
# PART B item 1: the heat in the stator's tape with each turn taken as the bundle it is (SIM, S1 to S5)
# ----------------------------------------------------------------------------------------------------------------------
B1RUN = os.path.join(LOGS, 'b1run')
S_GRID = (1.0, 0.5, 0.25, 1.0 / 6.0)
REGS = ('act', 'end', 'leg')
REG_NAME = dict(act='active sides', end='end runs', leg='legs')


def region_state(reg, s):
    """What a turn sees in one region of the winding at the launch's state s = 5 km/s / v (1 below 5 km/s): its own peak
    current, and the outside field through the tapes' faces and along them, each as (amplitude T, phase behind the
    current).  The fields are those of rounds 11 to 13's model (the hidden part _M12), with one change: the winding's own
    field as an even sheet through the faces of the tapes is left out, because the bundle's own current makes that field
    in the run itself.  The sled's field through the stator's face lies 30 degrees from the current's wave (the load
    angle is 60 degrees); its part along the track is a quarter cycle from that (S5)."""
    M = m12()
    row = min(M['rows'], key=lambda r_: abs(r_['s'] - s))
    f_ = (s / row['s'])
    g = row['reg'][reg]
    I = I_PK * s ** (1 - ALPHA)
    ks, kk = f_ ** ALPHA, f_ ** (1 - ALPHA)                      # the sled's field and the winding's current away from the tabled s
    ph = math.pi / 6
    if reg == 'act':
        # tapes on edge: through the faces is along the track; along the faces is toward the sled
        bu = (g['sled_n'] * ks, ph + math.pi / 2)
        a_c = g['sled_t'] * ks * math.cos(ph)
        a_s = g['sled_t'] * ks * math.sin(ph) - g['own_t'] * kk   # the winding's own field through its face is against the sled's
        bw = (math.hypot(a_c, a_s), math.atan2(a_s, a_c))
    else:
        # the band's own field through the tapes' faces, taken in step with the turn's current [ASSUMED: the turns of three phases lie side by side]
        a_c = g['own_n'] * kk + g['sled_n'] * ks * math.cos(ph)
        a_s = g['sled_n'] * ks * math.sin(ph)
        bu = (math.hypot(a_c, a_s), math.atan2(a_s, a_c))
        bw = (g['sled_t'] * ks, ph + math.pi / 2)
    return dict(I=I, Bu=bu, Bw=bw, f=V_CORNER / s / (2 * TAU), lsm_turn=LAYERS * (g['qh'] + g['qs']) if abs(f_ - 1) < 1e-9 else None)


def sim_case(reg, s, T=70.0, layers=LAYERS, law='cs', extra=None, total=False, fine=False, f=None, tape=TAPE0):
    """One kept run of a turn (SIM).  law 'cs': the critical state (Bundle.run_cs); 'law': the looked-up
    exponent at the launch's own frequency.  extra: the bearing's field (through the faces T, along them T).  Returns the
    heat of a cycle for each meter of turn."""
    os.makedirs(B1RUN, exist_ok=True)
    name = '%s_s%04d_T%02d_L%03d_%s%s%s%s.json' % (reg, round(s * 1000), round(T), round(layers * 10), law, '' if extra is None else '_x%04d_%04d' % (round(extra[0] * 1e4), round(extra[1] * 1e4)),
                                                   ('_tot' if total else '') + ('_fine' if fine else '') + ('' if tape == TAPE0 else '_' + tape), '' if f is None else '_f%05d' % round(f))
    p = os.path.join(B1RUN, name)
    if name in _SIM:
        return _SIM[name]
    if os.path.exists(p):
        _SIM[name] = json.load(open(p))
        return _SIM[name]
    st = region_state(reg, s)
    du = layers * PITCH
    nu = max(8 if layers >= 3 else 4, min(14, int(round(14 * layers / LAYERS))))     # a bar of two tapes is too thin for eight layers of elements: the run does not settle
    S = Bundle(du, W_TAPE, 20, 20, grade=2.0) if fine else (Bundle(du, W_TAPE, nu, 14, grade=2.0) if abs(layers - LAYERS) > 1e-9 else turn_bundle())
    ext_u = st['Bu'][0] + (extra[0] if extra else 0.0)
    Ic = S.ic_map(T, layers, st['I'], ext_u, total=total, tape=tape, Bw_ext=st['Bw'][0])
    freq = f or st['f']
    ex = None if extra is None else (extra[0], extra[1], 3.0)
    t0 = time.time()
    if law == 'cs':
        r = S.run_cs(Ic, st['I'], Bu=st['Bu'], Bw=st['Bw'], extra=ex)
    else:
        r = S.run(Ic, st['I'], 1.0 / freq, Bu=st['Bu'], Bw=st['Bw'], n=N_LAW, extra=ex)
    r.update(reg=reg, s=s, T=T, layers=layers, law=law, I=st['I'], Bu=st['Bu'], Bw=st['Bw'], f=freq, wall=time.time() - t0, extra=extra, lsm_turn=st['lsm_turn'], ic_tape_min=float((Ic / S.area).min() * S.area.sum() / layers),
             ic_tape_max=float((Ic / S.area).max() * S.area.sum() / layers), du=du, tape=tape, worst=st['I'] / layers / float((Ic / S.area).min() * S.area.sum() / layers))
    json.dump(r, open(p, 'w'), default=float)
    _SIM[name] = r
    return r


_SIM = {}


def layers_for(T, tape=TAPE0):
    """The tapes in a turn at T by the repository's rule for the stator: the worst tape of the turn at half of its limit in
    the field it sits in, in the active side at full current, with the bar's own field counted (S6).  To half a tape."""
    key = (T, tape)
    if key in _LAY:
        return _LAY[key]
    st = region_state('act', 1.0)

    def worst(lay):
        S = Bundle(lay * PITCH, W_TAPE, max(8 if lay >= 3 else 4, min(14, int(round(14 * lay / LAYERS)))), 14, ns=1, grade=2.0)
        Ic = S.ic_map(T, lay, st['I'], st['Bu'][0], tape=tape, Bw_ext=st['Bw'][0])
        return st['I'] / lay / float((Ic / S.area).min() * S.area.sum() / lay)
    lo, hi = 1.0, 200.0
    for _ in range(24):
        mid = 0.5 * (lo + hi)
        if worst(mid) > SHARE_RULE:
            lo = mid
        else:
            hi = mid
    _LAY[key] = math.ceil(hi * 2 - 1e-9) / 2.0
    return _LAY[key]


SHARE_RULE = 0.5
_LAY = {}
VARIANTS = ((70.0, 'same', 'cs'), (70.0, 'same', 'law'), (65.0, 'same', 'cs'), (50.0, 'cut', 'cs'), (30.0, 'cut', 'cs'), (20.0, 'cut', 'cs'), (20.0, 'same', 'cs'))
X_AMPS = (0.01, 0.03, 0.1, 0.3)


def variant_cases(T, mode, law, tape=TAPE0):
    lay = float(LAYERS) if mode == 'same' else layers_for(T, tape)
    grid = S_GRID if (T == 70.0 and mode == 'same' and tape == TAPE0) else (1.0, 1.0 / 6.0)
    return [dict(reg=r_, s=s, T=T, layers=lay, law=law, tape=tape) for s in grid for r_ in REGS]


def b1_cases():
    cases = []
    for T, tape, law in VARIANTS:
        cases += variant_cases(T, tape, law)
    cases.append(dict(reg='act', s=1.0, T=70.0, law='law', f=40.0))               # the same turn early in the launch, at 480 m/s
    cases.append(dict(reg='act', s=1.0, T=70.0, law='cs', total=True))            # the low bound on the tape: the whole field in place of the part through the faces
    cases.append(dict(reg='act', s=1.0, T=70.0, law='cs', fine=True))             # more elements
    cases.append(dict(reg='act', s=1.0 / 6.0, T=70.0, law='cs', fine=True))
    for s in (1.0, 1.0 / 6.0):
        for x in X_AMPS:                                                         # the bearing's field on top (Part B item 3)
            cases.append(dict(reg='act', s=s, T=70.0, law='cs', extra=(x, x)))
    return cases


def part_b1run():
    cases = b1_cases()
    t0 = time.time()
    for k, c in enumerate(cases):
        r = sim_case(**c)
        print('   %3d of %d  %-4s s %.3f  %2.0f K  %4.1f tapes  %-3s %s: %.5g J/m of turn a cycle, at %.2f of its limit, %d steps unsettled, %.0f s' % (
            k + 1, len(cases), c['reg'], c['s'], c['T'], c.get('layers', LAYERS), c['law'], '' if not c.get('extra') else 'x %.2f T' % c['extra'][0], r['q'], r['i'], r['bad'], r['wall']), flush=True)
    print('B1RUN %.0f min' % ((time.time() - t0) / 60), flush=True)


def q_table(T=70.0, mode='same', law='cs', tape=TAPE0, layers=None):
    """The heat of a cycle for each meter of track of one side of the stator against s, from the kept runs: the sum over a
    turn's three regions times the turns on a meter.  The 70 K case of Part B (30 tapes of the looked-up tape) is run at
    four values of s.  Every other case is run at the two ends (5 km/s and 30 km/s); between them each region's ratio to
    that 70 K case is taken as a straight line of its logarithm against the logarithm of s.  mode 'same': 30 tapes in a
    turn; 'cut': the number the half rule gives (layers_for).  Returns the values of s, the table, the same by region
    for each meter of turn, and the tapes in a turn."""
    lay = layers if layers is not None else (float(LAYERS) if mode == 'same' else layers_for(T, tape))
    ref = (T == 70.0 and mode == 'same' and tape == TAPE0 and layers is None)
    base = {r_: [max(sim_case(r_, s, 70.0, float(LAYERS), law if ref else 'cs')['q'], 1e-300) for s in S_GRID] for r_ in REGS}
    if ref:
        by = base
    else:
        by = {}
        for r_ in REGS:
            r1 = max(sim_case(r_, 1.0, T, lay, law, tape=tape)['q'], 1e-300) / base[r_][0]
            r6 = max(sim_case(r_, 1.0 / 6.0, T, lay, law, tape=tape)['q'], 1e-300) / base[r_][-1]
            by[r_] = [base[r_][k] * math.exp(math.log(r1) + (math.log(r6) - math.log(r1)) * math.log(s) / math.log(1.0 / 6.0)) for k, s in enumerate(S_GRID)]
    tot = [TURNS_M * sum(REG_LEN[r_] * by[r_][k] for r_ in REGS) for k in range(len(S_GRID))]
    return list(S_GRID), tot, by, lay


def heat_fn(sg, q):
    """Heat (W) in the stator under the sled at the speed v, from a table of joules for a meter of track and a cycle."""
    ls, lq = np.log(np.array(sg[::-1])), np.log(np.array(q[::-1]))

    def p(v):
        if v <= 0:
            return 0.0
        s = max(min(1.0, V_CORNER / v), sg[-1])
        return float(np.exp(np.interp(math.log(s), ls, lq))) * v / (2 * TAU) * SIDES * L_ACT
    return p


def launch_heat(L, fn):
    """A launch's and its braking's heat (J) with the heat function fn in place of lsm_simulation.py's table, on the
    run's own speeds and times."""
    out = []
    for t, v in ((L['t'], L['v']), (L['bt'], L['bv'])):
        P = np.array([fn(float(q)) for q in v])
        out.append(float(np.sum(P * np.gradient(t))))
    return out


def lsm_q(s):
    T = TAB
    return float(np.exp(np.interp(math.log(s), np.log(T['s']), np.log(np.array(T['q_hyst']) + np.array(T['q_sold'])))))


def part_b1():
    log = Log('partB1_tape_heat.txt')
    R = all_launches()
    L = R['design44']
    M = m12()
    log('Part B item 1.  The heat in the stator\'s tape with each turn taken as what it is: 30 tapes soldered face to face, a bar %.1f mm by %.1f mm that' % (D_STACK * 1e3, W_TAPE * 1e3))
    log('carries up to %.0f A.  SIM: the bar\'s cross-section cut into 14 x 14 elements, thin at its surface, each with the tape\'s voltage law, run in time for two cycles with' % I_PK)
    log('the turn\'s own alternating current and the outside field (the rest of the winding and the sled\'s field coils), S1 to S5.  The checks are in')
    log('partB1_checks.txt.  The tape is a looked-up one (T5: a 12 mm tape measured at 20 to 77.5 K with the field across it), not the repository\'s 70 K')
    log('table, so that the same tape serves at every temperature of Part C.  "Critical state": a steep voltage law at the rate that puts the tape at its critical current, which is what the')
    log('formulas of lsm_simulation.py also assume (S4).  "Voltage law": the looked-up exponent (%.0f) at the launch\'s own frequency.' % N_LAW)
    log()
    log('1. WHAT A TURN SEES, AND ITS HEAT FOR A CYCLE (J for each meter of turn).')
    log('   %-13s %6s %7s | %7s %9s %9s | %8s %8s | %10s %10s %10s | %s' % ('region', 'km/s', 'Hz', 'A', 'through T', 'along T', 'limit A', 'share', 'lsm', 'crit.state', 'volt. law', 'bundle over lsm'))
    res = {}
    for s in S_GRID:
        for r_ in REGS:
            st = region_state(r_, s)
            a = sim_case(r_, s, 70.0, LAYERS, 'cs'); b = sim_case(r_, s, 70.0, LAYERS, 'law')
            res['%s|%.4f' % (r_, s)] = dict(cs=a['q'], law=b['q'], lsm=st['lsm_turn'], i=a['i'], Ic=a['Ic'], I=st['I'], Bu=st['Bu'][0], Bw=st['Bw'][0], f=st['f'], bad=a['bad'] + b['bad'])
            log('   %-13s %6.1f %7.0f | %7.0f %9.4f %9.4f | %8.0f %8.2f | %10.5f %10.5f %10.5f | %.2f' % (REG_NAME[r_], V_CORNER / s / 1e3, st['f'], st['I'], st['Bu'][0], st['Bw'][0], a['Ic'], a['i'], st['lsm_turn'], a['q'], b['q'],
                                                                                         a['q'] / st['lsm_turn']))
    log('   (A: the turn\'s peak current; through, along: the outside field\'s swing through the tapes\' faces and along them; limit: the turn\'s critical')
    log('   current with its own field counted; share: the current over that; lsm: what lsm_simulation.py\'s model has for the same meter of turn.)')
    a0 = sim_case('act', 1.0, 70.0, LAYERS, 'cs')
    log('   The turn\'s own field lowers its limit.  A tape alone in the outside field would carry %.0f A; in the bar the tapes carry %.0f to %.0f A, and' % (ic_cm(70.0, region_state('act', 1.0)['Bu'][0]) * W_TAPE * 100, a0['ic_tape_min'], a0['ic_tape_max']))
    log('   the worst of them works at %.2f of its limit (the repository\'s rule is 0.50) and the turn as a whole at %.2f.' % (a0['worst'], a0['i']))
    e1 = sim_case('act', 1.0, 70.0, LAYERS, 'law', f=40.0); e2 = sim_case('act', 1.0, 70.0, LAYERS, 'cs', total=True); e3 = sim_case('act', 1.0, 70.0, LAYERS, 'cs', fine=True); e4 = sim_case('act', 1.0 / 6.0, 70.0, LAYERS, 'cs', fine=True)
    log('   Other runs of the active side at full current: at 40 Hz (480 m/s) with the voltage law %.5f J/m; with the tape\'s limit taken from the whole' % e1['q'])
    log('   field in place of the part through its faces (the low bound on the tape) %.5f J/m at %.2f of its limit.' % (e2['q'], e2['i']))
    log('   With 20 x 20 elements in place of 14 x 14: %.5f J/m at 5 km/s (14 x 14: %.5f) and %.6f J/m at 30 km/s (%.6f).' % (e3['q'], a0['q'], e4['q'], sim_case('act', 1.0 / 6.0, 70.0, LAYERS, 'cs')['q']))
    log()
    log('2. FOR A METER OF TRACK AND A CYCLE, one side of the stator (%.1f turns on a meter; 2 m of active side, 6 m of end run and 2 m of leg for each).' % TURNS_M)
    sg, qc, byc, _ = q_table(70.0, 'same', 'cs'); _, ql, byl, _ = q_table(70.0, 'same', 'law')
    log('   %6s %7s | %10s | %10s %10s | %s' % ('km/s', 'Hz', 'lsm J', 'crit.state', 'volt. law', 'critical state by region: active, end, leg'))
    for k, s in enumerate(sg):
        log('   %6.1f %7.0f | %10.2f | %10.2f %10.2f | %s' % (V_CORNER / s / 1e3, V_CORNER / s / 12, lsm_q(s), qc[k], ql[k], ', '.join('%.2f' % (TURNS_M * REG_LEN[r_] * byc[r_][k]) for r_ in REGS)))
    log()
    log('3. THE DESIGN LAUNCH AND ITS BRAKING (the speeds and times of lsm_simulation.py\'s run; the heat of each cycle from item 2).')
    n_sites = L['L_RING'] / SITE
    rows = {}
    log('   %-44s | %10s %10s %10s | %9s %9s | %9s' % ('', 'launch J', 'braking J', 'both J', 'site MJ', 'with br.', 'J/m, both'))
    lsm = (L['launch']['E_heat_parts'][0] + L['launch']['E_heat_parts'][2], L['brake']['E_heat_parts'][0] + L['brake']['E_heat_parts'][2])
    for name, e in (('lsm_simulation.py (hysteresis and soldered layers)', lsm), ('the turn as a bundle, critical state', launch_heat(L, heat_fn(sg, qc))), ('the turn as a bundle, voltage law', launch_heat(L, heat_fn(sg, ql)))):
        rows[name] = dict(launch=e[0], brake=e[1], site=e[0] / n_sites, site_both=(e[0] + e[1]) / n_sites, m_both=(e[0] + e[1]) / L['L_RING'])
        log('   %-44s | %10.3e %10.3e %10.3e | %9.1f %9.1f | %9.0f' % (name[:44], e[0], e[1], e[0] + e[1], e[0] / n_sites / 1e6, (e[0] + e[1]) / n_sites / 1e6, (e[0] + e[1]) / L['L_RING']))
    cs = rows['the turn as a bundle, critical state']
    log('   lsm_simulation.py\'s eddy term for the tape\'s own metal (%.2e J for the launch) is apart from these; Part B item 5 carries it.' % L['launch']['E_heat_parts'][1])
    log()
    log('4. THE READING.  Round 44\'s finding holds here in part.  The tapes of a turn do screen each other from the outside field: the sled\'s field coils and')
    log('   the rest of the winding leave little heat in a bar that is far from full.  But the stator is not the floor.  Its current alternates, and a turn')
    log('   of 30 tapes carries all of it in one bar.  The heat is then that of a bar carrying an alternating current near half of its limit, which the')
    log('   strip formulas for single tapes do not have at all.  The two errors of the old model work against each other, and the total comes out at')
    log('   %.2f of lsm_simulation.py\'s for the design launch with its braking.  It is nearest to lsm at full current (below 5 km/s, %.2f times lsm)' % (
        (cs['launch'] + cs['brake']) / (lsm[0] + lsm[1]), qc[0] / lsm_q(1.0)))
    log('   and far below it at the release (%.2f times), because the bar\'s heat falls about as the cube of its current and the current is lowered above' % (qc[-1] / lsm_q(sg[-1])))
    log('   5 km/s, while the single-tape formula keeps most of the sled\'s field through every tape.')
    chk = jload('partB1_checks.json') if os.path.exists(os.path.join(LOGS, 'partB1_checks.json')) else None
    if chk:
        hi = max([r_['run'] / r_['formula'] for r_ in chk['strip'] if 'exponent' not in r_.get('kind', '')] + [r_['run'] / r_['formula'] for r_ in chk['slab']])
        log('   HOW GOOD THE FIGURE IS.  Against the formulas the tool reads up to %.0f %% high where the field enters only part of the conductor (the checks).' % (100 * (hi - 1)))
        log('   It is not corrected for that.  The low bound on the tape raises the heat at full current by %.0f %%.  So the tape\'s heat is known to' % (100 * (e2['q'] / a0['q'] - 1)))
        log('   about a third either way, on a tape that is looked up and not the one a builder would buy.')
    jsave(dict(res=res, s=sg, q_cs=qc, q_law=ql, by_cs=byc, by_law=byl, rows=rows, extras=dict(f40=e1['q'], total=e2['q'], total_i=e2['i'], fine1=e3['q'], fine6=e4['q']), i_act=a0['i']), 'partB1.json')
    log.close()


# ----------------------------------------------------------------------------------------------------------------------
# PART B item 2: no continuous metal (FORMULA S7 to S9)
# ----------------------------------------------------------------------------------------------------------------------
A_FACE = SIDES * W_COIL * L_ACT          # m2 of stator face under the sled: 39,000
MLI_N = 30                               # foils in the insulation blanket (round 44's figure, Parma 2014)


def gap_field(s):
    """The peak of the traveling field through the stator's face at the state s: the sled's field coils and the winding's
    own, which lies at the load angle against it (S7)."""
    b0 = 0.10 * s ** ALPHA
    bs = MU0 * TAB['K1'] / 2 * s ** (1 - ALPHA)
    return math.sqrt(b0 * b0 + bs * bs - 2 * b0 * bs * math.cos(DELTA)), b0, bs


def sheet_drag(B_pk, v, G):
    """N on each square meter of a whole thin sheet of sheet conductance G (siemens) that a field of peak B_pk crosses while
    it travels along the sheet at v; round 45's derivation L6, the same formula as its sheet_drag (S7)."""
    w = 2.0 / (MU0 * G)
    return B_pk ** 2 / MU0 * (v / w) / (1 + (v / w) ** 2), w


def piece_heat(B_pk, f, G, b):
    """W on each square meter of a thin sheet cut into strips or squares b wide, in a field of peak B_pk through it that
    alternates at f (S8)."""
    return G * (2 * math.pi * f) ** 2 * B_pk ** 2 * b ** 2 / 24.0


def tube_heat(B_pk, f, r, t, rho):
    """W for each meter of a thin-walled metal tube of radius r and wall t that lies across an alternating field (S9)."""
    return math.pi * (2 * math.pi * f) ** 2 * B_pk ** 2 * r ** 3 * t / (2 * rho)


def over_launch(L, fn):
    """Sum of fn(v) dt over the launch and the braking (fn in W gives J)."""
    return [float(np.sum(np.array([fn(float(q)) for q in v]) * np.gradient(t))) for t, v in ((L['t'], L['v']), (L['bt'], L['bv']))]


def s_of(v):
    return 1.0 if v <= V_CORNER else V_CORNER / v


def part_b2():
    log = Log('partB2_no_continuous_metal.txt')
    L = all_launches()['design44']
    F_end = float(L['F'][-1]); F_pk = float(L['F'].max())
    KE = L['launch']['KE']
    log('Part B item 2.  No continuous metal.  FORMULA S7 (a whole thin sheet under a traveling field, round 45\'s L6), S8 (a sheet cut into pieces),')
    log('S9 (a thin tube).  Resistivities at 77 K looked up (T4); the foil\'s coating looked up (T10).')
    log()
    log('1. THE FIELD THAT CROSSES THE STATOR\'S FACE.  Two fields travel along the stator together at the sled\'s speed: the sled\'s field coils\' and the')
    log('   winding\'s own.  Anything fixed to the casing sees their sum alternate at v / 12 m.')
    log('   %8s %8s | %10s %10s %10s' % ('km/s', 'Hz', 'sled T', 'winding T', 'sum T'))
    for v in (1000.0, 5000.0, 15000.0, 30000.0):
        b, b0, bs = gap_field(s_of(v))
        log('   %8.0f %8.0f | %10.4f %10.4f %10.4f' % (v / 1e3, v / 12, b0, bs, b))
    log()
    log('2. A WHOLE SHEET OF METAL IN THE FACE (the cold jacket\'s wall, a heat shield, a vacuum wall, a liner, the insulation\'s foils), %.0f m2 under the sled.' % A_FACE)
    log('   The drag is on the sled and on the winding\'s wave alike; either way the motor pays for it.  Thrust: %.1f MN at the peak, %.1f MN at the release.' % (F_pk / 1e6, F_end / 1e6))
    log('   %-46s %9s %10s | %12s %10s %8s | %12s %10s %8s' % ('sheet', 'siemens', 'w, km/s', 'drag 5 km/s', 'of thrust', 'through', 'drag 30 km/s', 'of thrust', 'through'))
    sheets = (('stainless steel 304L, 1 mm', 1e-3 / RHO['ss304']), ('stainless steel 304L, 0.1 mm', 1e-4 / RHO['ss304']), ('stainless steel foil, 25 um', 25e-6 / RHO['ss304']),
              ('titanium alloy Ti-6Al-4V, 1 mm', 1e-3 / RHO['ti64']), ('aluminum 6061, 1 mm', 1e-3 / RHO['al6061']),
              ('insulation, %d foils aluminized on both faces' % MLI_N, 2 * MLI_N / MLI_OHM_SQ), ('one such foil', 2 / MLI_OHM_SQ))
    res = {}
    for name, G in sheets:
        d5, w = sheet_drag(gap_field(1.0)[0], 5000.0, G)
        d30, _ = sheet_drag(gap_field(1 / 6.0)[0], 30000.0, G)
        e = over_launch(L, lambda v: sheet_drag(gap_field(s_of(v))[0], v, G)[0] * A_FACE * v)
        t5, t30 = 1 / math.hypot(1.0, 5000.0 / w), 1 / math.hypot(1.0, 30000.0 / w)
        res[name] = dict(G=G, w=w, d5=d5 * A_FACE, d30=d30 * A_FACE, E=e[0] + e[1], t5=t5, t30=t30)
        log('   %-46s %9.0f %10.1f | %9.2f MN %9.1f%% %7.0f%% | %9.2f MN %9.1f%% %7.0f%%' % (name, G, w / 1e3, d5 * A_FACE / 1e6, 100 * d5 * A_FACE / F_pk, 100 * t5, d30 * A_FACE / 1e6, 100 * d30 * A_FACE / F_end, 100 * t30))
    log('   (siemens: the sheet\'s thickness over its resistivity; w: the speed at which the sheet\'s drag is largest; through: the share of the field')
    log('   that still gets through the sheet, so the share of the thrust that is left.)  The formula is for a thin sheet; the skin depth of the 1 mm')
    log('   aluminum at 2,500 Hz is %.1f mm, so it holds there too.  A sheet that conducts well drags little because it lets almost no field through:' % (1e3 * math.sqrt(RHO['al6061'] / (math.pi * 2500.0 * MU0))))
    log('   it screens the sled from the stator, and the motor has no thrust at all.  A sheet that conducts badly lets the field through and brakes.')
    log('   So NO whole sheet of any metal can lie in the stator\'s face, however thin.  A 25 um steel liner takes twice the motor\'s thrust at the')
    log('   release.  The insulation\'s own foils, left whole, take half the thrust at 5 km/s and twice the thrust at the release.  Round 44 Part B item 4')
    log('   passed them as thin enough.  That was for one front passing a winding with a steady current.  Under 10 km of alternating poles it does not hold.')
    log()
    log('3. THE SAME METAL CUT INTO PIECES (strips or squares b wide, no path around more than one piece).  Heat on each square meter while the sled is over it,')
    log('   and for the whole face under the sled as a share of the motor\'s power (416 GW).')
    log('   %-46s %8s | %12s %12s | %12s %12s | %14s' % ('', 'b, mm', '5 km/s W/m2', 'of power', '30 km/s W/m2', 'of power', 'launch J/m ring'))
    cut = {}
    for name, G, b in (('insulation, %d foils, 10 mm squares' % MLI_N, 2 * MLI_N / MLI_OHM_SQ, 0.010), ('insulation, %d foils, strips 100 mm wide' % MLI_N, 2 * MLI_N / MLI_OHM_SQ, 0.100),
                       ('stainless steel 0.1 mm, strips 10 mm wide', 1e-4 / RHO['ss304'], 0.010), ('stainless steel 1 mm, strips 10 mm wide', 1e-3 / RHO['ss304'], 0.010),
                       ('aluminum 6061 1 mm, strips 10 mm wide', 1e-3 / RHO['al6061'], 0.010)):
        p5 = piece_heat(gap_field(1.0)[0], 5000.0 / 12, G, b); p30 = piece_heat(gap_field(1 / 6.0)[0], 2500.0, G, b)
        e = over_launch(L, lambda v: piece_heat(gap_field(s_of(v))[0], v / 12.0, G, b) * A_FACE)
        cut[name] = dict(G=G, b=b, p5=p5, p30=p30, E=e[0] + e[1], m=(e[0] + e[1]) / L['L_RING'])
        log('   %-46s %8.0f | %12.3g %11.4f%% | %12.3g %11.4f%% | %14.1f' % (name, b * 1e3, p5, 100 * p5 * A_FACE / 416.47e9, p30, 100 * p30 * A_FACE / 416.47e9, (e[0] + e[1]) / L['L_RING']))
    log('   (the heat of a piece goes as the square of its width and of the frequency.)  Insulation foils with the aluminum laid down in 10 mm squares')
    log('   are made for magnets whose field changes (T10).  With them the foils take nothing that matters.  A metal wall 1 mm thick cut into 10 mm strips still')
    log('   takes heat that the cold has to carry, and a cut wall holds neither vacuum nor liquid.')
    log()
    log('4. TUBES.  The book has the LIM\'s coils "housed in tubing that circulates liquid nitrogen at 70 K and 0.4 atm" (Chapter 9), and the LSM\'s plumbing')
    log('   "much the same" (Section 9.11).  A metal tube around each turn lies across')
    log('   the outside field (the sled\'s and the rest of the winding\'s; the turn\'s own field goes round the tube and drives no eddy current in it).')
    turn_m = SIDES * TURNS_M * (REG_LEN['act'] + REG_LEN['end'] + REG_LEN['leg'])
    tubes = {}
    log('   There are %.0f m of turn on each meter of ring.  %-30s | %12s %14s | %12s %14s' % (turn_m, 'tube', '5 km/s W/m', 'pass J/m ring', '30 km/s W/m', 'pass J/m ring'))
    for name, r_, t_, rho in (('stainless 304L, 10 mm across, 0.3 mm wall', 0.005, 3e-4, RHO['ss304']), ('stainless 304L, 6 mm across, 0.2 mm wall', 0.003, 2e-4, RHO['ss304']),
                              ('aluminum 6061, 10 mm across, 0.5 mm wall', 0.005, 5e-4, RHO['al6061'])):
        row = []
        for s in (1.0, 1 / 6.0):
            f = V_CORNER / s / 12
            # the outside field at a turn, as Part B item 1 has it by region (the swing through the faces and along them together)
            p = sum(REG_LEN[g] * tube_heat(math.hypot(region_state(g, s)['Bu'][0], region_state(g, s)['Bw'][0]), f, r_, t_, rho) for g in REGS) * SIDES * TURNS_M
            row += [p / turn_m, p * L_ACT / (V_CORNER / s)]
        tubes[name] = row
        log('   %-76s | %12.2f %14.0f | %12.2f %14.0f' % (name, row[0], row[1], row[2], row[3]))
    B1 = jload('partB1.json') if os.path.exists(os.path.join(LOGS, 'partB1.json')) else None
    if B1:
        t5, t30 = B1['q_cs'][0] * SIDES * CYCLES_PASS, B1['q_cs'][-1] * SIDES * CYCLES_PASS
        k_ = 'stainless 304L, 10 mm across, 0.3 mm wall'
        log('   The tape itself (Part B item 1): %.0f J on each meter of ring for a pass at 5 km/s and %.0f J at 30 km/s.  Steel tubes 10 mm across would add' % (t5, t30))
        log('   %.0f %% to that at 5 km/s and %.0f %% at 30 km/s; aluminum tubes %.1f and %.0f times it.' % (100 * tubes[k_][1] / t5, 100 * tubes[k_][3] / t30, tubes['aluminum 6061, 10 mm across, 0.5 mm wall'][1] / t5,
                                                                                               tubes['aluminum 6061, 10 mm across, 0.5 mm wall'][3] / t30))
    log('   So thin steel tubes could be borne at low speed and not at the release; aluminum tubes not at all.  Glass fiber channels take nothing.')
    log()
    log('5. THE WALL OF THE U BEHIND THE STATOR, and the formers.  Behind the face the traveling field falls off as exp(-pi x / 6 m) at the fastest (it falls')
    log('   slower along the end bands, which carry their own current).  A thick aluminum wall a distance x behind the face, at 30 km/s:')
    walls = {}
    delta = math.sqrt(RHO['al6061_295'] / (math.pi * 2500.0 * MU0))
    for x in (0.3, 1.2, 2.0, 3.0):
        b = gap_field(1 / 6.0)[0] * math.exp(-math.pi * x / TAU)
        k = math.pi / TAU
        drag = b * b / MU0 * k * delta * A_FACE               # round 45 Part D's thick-plate limit: 2 B_rms^2 / mu0 x k x skin depth
        walls[x] = dict(B=b, drag=drag)
        log('      %.1f m behind: %.4f T, drag %.1f kN (%.2f %% of the thrust), %.1f kW on each meter of ring while the sled is over it' % (x, b, drag / 1e3, 100 * drag / F_end, drag * 30e3 / L_ACT / 1e3))
    log('   (aluminum 6061 at room temperature, skin depth %.1f mm at 2,500 Hz; the thick-plate limit of round 45 Part D.)  So a metal wall is no trouble a' % (delta * 1e3))
    log('   meter or more behind the face, where the end bands are.  The formers that carry the tape sit in the full field, between the turns:')
    log('   they have to be glass fiber, as the ladders\' walls are.')
    log()
    log('6. WHAT THEY HAVE TO BE MADE OF.')
    log('   - The cold jacket around the winding, its channels, the formers, and the vacuum wall toward the sled: glass fiber and epoxy, no metal liner.')
    log('     Whether a glass fiber wall holds liquid nitrogen or hydrogen for decades without a liner is NOT KNOWN here (the other helper has the loop).')
    log('   - Heat shields in the face: none of sheet metal.  If a shield is needed (Part C item 2) it is strips or wires 10 mm wide or less, cooled along their length.')
    log('   - Insulation foils: aluminized in squares of about 10 mm, as made for pulsed magnets (T10), on every face within about 2 m of the gap.')
    log('   - Bolts, brackets and sensors in the face: small, of titanium alloy or stainless steel, each checked as a piece (item 3).')
    log('   - The wall of the U: metal is allowed from about a meter behind the face.')
    jsave(dict(sheets=res, cut=cut, tubes=tubes, walls=walls, A_face=A_FACE), 'partB2.json')
    log.close()


# ----------------------------------------------------------------------------------------------------------------------
# PART B item 3: the bearing's magnets beside the stator (SIM for the field and for the tape; S10)
# ----------------------------------------------------------------------------------------------------------------------
Y_LIST = (0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0)
_MAG = {}


def magnets():
    """Round 45's corrected magnets (rails of twice the section, margin 1.5) under the spacecraft and along the rest of the
    sled, by round 42's own sizing with its margin changed for the call and put back (as round 45 Part G does)."""
    if 'm' in _MAG:
        return _MAG['m']
    import round45_ladder_check as r45
    r42 = r45.r42
    d0, T0 = r45.design()
    keep = r42.RATIO
    try:
        r42.RATIO = 1.5
        dc = r42.design(r42.SST_20, ac=2 * T0.ac)
    finally:
        r42.RATIO = keep
    db = r42.design(r42.SST_20, ac=2 * T0.ac, load_kgm=r42.M_SLED_REST)
    _MAG['m'] = (r45, r42, dc, db)
    return _MAG['m']


def magnet_field(r42, T, y, z, n=24, m_range=30):
    """The magnets' field (T) at y from the ladder's plane and z above its middle line, along one period of the poles:
    straight filaments, both faces of the wall, 61 poles (round 45's field_yz has 9, which leaves an end effect far out)."""
    x = (np.arange(n) + 0.5) / n * 2 * T.tau
    P = np.stack([x, np.full_like(x, y), np.full_like(x, z)], axis=-1)
    B = np.zeros_like(P)
    for y_row in (-T.gy, T.gy):
        for m in range(-m_range, m_range + 1):
            sg = 1.0 if m % 2 == 0 else -1.0
            for ps, pz, ph in T.parts:
                hl, hh = T.lm / 2, ph / 2
                c = [np.array([m * T.tau - hl, y_row, pz - hh]), np.array([m * T.tau + hl, y_row, pz - hh]), np.array([m * T.tau + hl, y_row, pz + hh]), np.array([m * T.tau - hl, y_row, pz + hh])]
                for q in range(4):
                    B += sg * ps * T.NI * r42.b_seg(P, c[q], c[(q + 1) % 4])
    return B


def bearing_field():
    """The bearing's magnets' field at the stator against the distance from the ladder's wall (kept)."""
    p = os.path.join(LOGS, 'partB3_field.json')
    if os.path.exists(p):
        return json.load(open(p))
    r45, r42, dc, db = magnets()
    out = dict(y=list(Y_LIST), zone={}, rest={})
    for key, d in (('zone', dc), ('rest', db)):
        T = d['T']
        z_lo = -(r45.H_FOOT + T.hc / 2)                      # the deck
        zs = np.linspace(z_lo, z_lo + W_COIL, 9)
        rows = []
        for y in Y_LIST:
            amp = np.array([np.abs(magnet_field(r42, T, y, z)).max(axis=0) for z in zs])       # peak of each part along a period, at each height
            first = []
            for z in zs[::4]:
                Bq = magnet_field(r42, T, y, z)
                first.append(2 * np.abs(np.fft.rfft(Bq, axis=0)[1]) / Bq.shape[0])
            rows.append(dict(y=y, peak=[float(a) for a in amp.max(axis=0)], mean=[float(a) for a in amp.mean(axis=0)], size_max=float(np.sqrt((amp ** 2).sum(axis=1)).max()),
                             size_mean=float(np.sqrt((amp ** 2).sum(axis=1)).mean()), first=[float(a) for a in np.max(first, axis=0)]))
        out[key] = dict(NI=d['NI'], B_peak=d['B_peak'], m_mag=d['m_mag'], gy=T.gy, tau=T.tau, hm=T.hm, hc=T.hc, lm=T.lm, z_lo=z_lo, rows=rows,
                        at_ladder=float(np.abs(magnet_field(r42, T, 0.0, T.hc / 2)).max()))
    json.dump(out, open(p, 'w'), indent=1, default=float)
    return out


def dq_bearing(a, s):
    """The heat a bearing field of swing a (T) adds to a meter of turn for each cycle of the stator's current at the state
    s, from the kept runs with it (active side, 70 K); below the smallest run it is carried down as the cube of the field."""
    out = []
    for sx in (1.0, 1.0 / 6.0):
        base = sim_case('act', sx, 70.0, LAYERS, 'cs')['q']
        d = [max(sim_case('act', sx, 70.0, LAYERS, 'cs', extra=(x, x))['q'] - base, 1e-12) for x in X_AMPS]
        if a <= X_AMPS[0]:
            out.append(d[0] * (a / X_AMPS[0]) ** 3)
        else:
            out.append(float(np.exp(np.interp(math.log(min(a, X_AMPS[-1])), np.log(X_AMPS), np.log(d)))))
    u = (math.log(max(s, 1 / 6.0)) - math.log(1 / 6.0)) / (math.log(1.0) - math.log(1 / 6.0))
    return math.exp((1 - u) * math.log(out[1]) + u * math.log(out[0]))


def part_b3():
    log = Log('partB3_bearing_magnets.txt')
    L = all_launches()['design44']
    Fd = bearing_field()
    zn, rs = Fd['zone'], Fd['rest']
    log('Part B item 3.  The bearing\'s magnets beside the stator.  Carried on from round 45 Part D item 3, which had round 43\'s estimate only')
    log('(the field falling as exp(-pi x / 2 m) from 9.3 T).  Here the field is worked out from the magnets\' windings (SIM: straight filaments, both faces')
    log('of the wall, 61 poles), and its heat in the stator\'s tape from the run of a turn with that field on top (SIM).')
    log()
    log('1. THE MAGNETS (round 45\'s corrected design: rails of twice the section, margin 1.5).  Under the spacecraft, 240 m: %.2f MA-turns, %.1f T in the' % (zn['NI'] / 1e6, zn['B_peak']))
    log('   winding, %.0f kg on each meter.  Along the rest of the sled, 9,760 m: %.3f MA-turns, %.1f T, %.0f kg on each meter.  A pole every %.0f m, the' % (zn['m_mag'], rs['NI'] / 1e6, rs['B_peak'], rs['m_mag'], zn['tau']))
    log('   magnets %.2f m high, split in two along their height, on both faces of each wall, %.0f mm from its middle.  The field alternates at v / 4 m:' % (zn['hm'], zn['gy'] * 1e3))
    log('   7.5 kHz at 30 km/s, three times the stator\'s own frequency.  At the ladder\'s rail it is %.1f T (under the spacecraft).' % zn['at_ladder'])
    log()
    log('2. WHERE THE STATOR IS.  NOT FIXED anywhere in the book or the repository.  Round 44 has the channel 8 m wide with the stator in its two walls;')
    log('   the ladders\' two walls stand on the deck somewhere between.  So the answer is given against the distance from a ladder\'s wall to the stator\'s')
    log('   face.  The stator\'s 2 m of height is taken from the deck upward [ASSUMED]; the ladder\'s middle line is %.3f m above the deck.' % -zn['z_lo'])
    log('   %8s | %-34s | %-34s | %12s | %-24s' % ('', 'under the spacecraft, T', 'along the rest of the sled, T', 'round 43\'s', 'under the spacecraft,'))
    log('   %8s | %10s %10s %10s | %10s %10s %10s | %12s | %-24s' % ('m', 'along', 'across', 'up', 'along', 'across', 'up', 'estimate, T', 'the 4 m wave alone, T'))
    for a, b in zip(zn['rows'], rs['rows']):
        log('   %8.1f | %10.5f %10.5f %10.5f | %10.6f %10.6f %10.6f | %12.5f | %8.5f %8.5f %8.5f' % (a['y'], a['peak'][0], a['peak'][1], a['peak'][2], b['peak'][0], b['peak'][1], b['peak'][2],
                                                                                            9.3 * math.exp(-math.pi * a['y'] / 2.0), a['first'][0], a['first'][1], a['first'][2]))
    log('   (the largest swing over the stator\'s height of each part of the field: along the track, across it toward the stator, and up the wall.)')
    r1 = zn['rows'][Y_LIST.index(1.0)]; r3 = zn['rows'][Y_LIST.index(3.0)]
    log('   The field falls faster than round 43\'s estimate, because each magnet is split and its two halves nearly cancel from afar: at 1 m it is')
    log('   %.3f T where the estimate had %.2f T, and at 3 m %.5f T against %.3f T.' % (r1['size_max'], 9.3 * math.exp(-math.pi / 2), r3['size_max'], 9.3 * math.exp(-3 * math.pi / 2)))
    log()
    log('3. WHAT IT DOES TO THE TAPE\'S CURRENT AT 70 K.  The active side at full current, the turn as a bundle (Part B item 1), with a field of this swing')
    log('   on top, through the tapes\' faces and along them alike, at three times the stator\'s frequency:')
    log('   %10s | %12s %10s | %14s %14s | %14s %14s' % ('swing, T', 'limit, A', 'share', '5 km/s, J/m', 'times', '30 km/s, J/m', 'times'))
    base1 = sim_case('act', 1.0, 70.0, LAYERS, 'cs'); base6 = sim_case('act', 1 / 6.0, 70.0, LAYERS, 'cs')
    log('   %10s | %12.0f %10.2f | %14.5f %14s | %14.5f %14s' % ('none', base1['Ic'], base1['i'], base1['q'], '', base6['q'], ''))
    xr = {}
    for x in X_AMPS:
        a = sim_case('act', 1.0, 70.0, LAYERS, 'cs', extra=(x, x)); b = sim_case('act', 1 / 6.0, 70.0, LAYERS, 'cs', extra=(x, x))
        xr[x] = dict(Ic=a['Ic'], i=a['i'], q1=a['q'], q6=b['q'])
        log('   %10.2f | %12.0f %10.2f | %14.5f %14.2f | %14.5f %14.2f' % (x, a['Ic'], a['i'], a['q'], a['q'] / base1['q'], b['q'], b['q'] / base6['q']))
    log('   (limit: the turn\'s critical current with that field through its tapes; share: 2,088 A over it; J/m: for each meter of turn and each cycle of')
    log('   the stator\'s current, while the magnets are passing.)')
    log()
    log('4. THE HEAT IT LEAVES IN THE STATOR FOR THE DESIGN LAUNCH AND ITS BRAKING.  On each pass the spacecraft\'s 240 m of magnets are over a turn for')
    log('   20 of its cycles and the rest of the sled\'s for 793.  The added heat is taken on all 10 m of each turn\'s half as if it were active side')
    log('   [ASSUMED: the high side; the end bands are a meter further back].')
    n_sites = L['L_RING'] / SITE
    tape = jload('partB1.json')['rows']['the turn as a bundle, critical state']
    turn_m = TURNS_M * sum(REG_LEN.values())
    out = {}
    log('   %8s | %10s %10s | %12s %12s | %10s %12s | %s' % ('m', 'zone T', 'rest T', 'added J', 'site MJ', 'of tape\'s', 'limit down', 'reading'))
    for a, b in zip(zn['rows'], rs['rows']):
        az, ar = a['size_mean'], b['size_mean']

        sgr = np.geomspace(1.0 / 6.0, 1.0, 25)
        epg = np.array([SIDES * turn_m * (dq_bearing(az, q_) * 240.0 / (2 * TAU) + dq_bearing(ar, q_) * (L_ACT - 240.0) / (2 * TAU)) for q_ in sgr])     # J on a meter of ring for a pass

        def p(v, sgr=sgr, epg=epg):
            if v <= 0:
                return 0.0
            return float(np.interp(s_of(v), sgr, epg)) * v
        e = over_launch(L, p)
        ic0 = ic_cm(70.0, region_state('act', 1.0)['Bu'][0]); ic1 = ic_cm(70.0, region_state('act', 1.0)['Bu'][0] + a['size_max'])
        share = (e[0] + e[1]) / (tape['launch'] + tape['brake'])
        out[a['y']] = dict(zone=az, rest=ar, zone_max=a['size_max'], E=e[0] + e[1], site=(e[0] + e[1]) / n_sites, share=share, ic_drop=1 - ic1 / ic0)
        log('   %8.1f | %10.5f %10.6f | %12.3e %12.3f | %9.2f%% %11.1f%% | %s' % (a['y'], az, ar, e[0] + e[1], (e[0] + e[1]) / n_sites / 1e6, 100 * share, 100 * (1 - ic1 / ic0),
                                                                     'too close' if (share > 0.1 or 1 - ic1 / ic0 > 0.05) else 'no shield needed'))
    log('   (zone, rest: the swing at the stator, the mean over its height of the size of the field; added: the heat for the launch and braking; of tape\'s:')
    log('   against the tape\'s own heat of Part B item 1; limit down: how much the largest swing lowers a tape\'s critical current at 70 K.)')
    ok = [y for y in Y_LIST if out[y]['share'] <= 0.1 and out[y]['ic_drop'] <= 0.05]
    log('   SO: distance alone screens the stator.  From about %.1f m between a ladder\'s wall and the stator\'s face the bearing\'s magnets add less than a tenth' % (min(ok) if ok else float('nan')))
    log('   to the tape\'s heat and take less than a twentieth of its current.  No shield is needed, and Part B item 2 says a metal one could not be')
    log('   there anyway.  In a channel 8 m wide the two ladder walls can stand 2 m or more from the stator on each side.')
    log('   NOT DONE: the voltage the magnets put into a stator coil (round 43 had 22 kV at 3 m from its estimate of the field; with this field it is')
    log('   lower in the same proportion, but one coil\'s flux over the 61 poles was not summed here), and the force on the coil.')
    log()
    log('5. THE SAME FIELD ON METAL IN THE STATOR\'S FACE (Part B item 2\'s formulas, at 30 km/s, where the field alternates at 7.5 kHz).  The part of the')
    log('   field that goes through the face, its mean over the stator\'s height; the spacecraft\'s 240 m and the rest of the sled together.')
    log('   %8s | %12s %12s | %16s %16s | %18s' % ('m', 'zone T', 'rest T', 'foils whole, kN', 'steel 0.1 mm, kN', 'foils in squares, W'))
    F_end = float(L['F'][-1])
    metal = {}
    for a, b in zip(zn['rows'], rs['rows']):
        bz, br = a['mean'][1], b['mean'][1]
        row = []
        for G in (2 * MLI_N / MLI_OHM_SQ, 1e-4 / RHO['ss304']):
            row.append((sheet_drag(bz, 30e3, G)[0] * 240.0 + sheet_drag(br, 30e3, G)[0] * (L_ACT - 240.0)) * W_COIL * SIDES)
        pw = (piece_heat(bz, 7500.0, 2 * MLI_N / MLI_OHM_SQ, 0.010) * 240.0 + piece_heat(br, 7500.0, 2 * MLI_N / MLI_OHM_SQ, 0.010) * (L_ACT - 240.0)) * W_COIL * SIDES
        metal[a['y']] = dict(bz=bz, br=br, foil=row[0], steel=row[1], squares=pw)
        log('   %8.1f | %12.5f %12.6f | %16.3f %16.3f | %18.1f' % (a['y'], bz, br, row[0] / 1e3, row[1] / 1e3, pw))
    log('   (kN: drag on the sled, against %.0f kN of thrust at the release; W: heat in the foils under the whole sled.)  The sled\'s field coils do far more' % (F_end / 1e3))
    log('   to metal in the face than the bearing\'s magnets do from 1.5 m; what Part B item 2 asks of the face covers the bearing as well.')
    jsave(dict(field=Fd, tape=xr, by_y={str(k): v for k, v in out.items()}, y_ok=(min(ok) if ok else None), metal={str(k): v for k, v in metal.items()}), 'partB3.json')
    log.close()


# ----------------------------------------------------------------------------------------------------------------------
# PART B item 4: the stator beside the ladders (FORMULA S11)
# ----------------------------------------------------------------------------------------------------------------------
def part_b4():
    log = Log('partB4_stator_at_ladders.txt')
    L = all_launches()['design44']
    r45, r42, dc, db = magnets()
    T = dc['T']
    AL = r42.AL
    hc = T.hc; ac = T.ac; ar = T.ar; pitch = T.pitch
    r_rail = AL['rho'] / ac                                      # ohm for a meter of rail
    rho_g = AL['rho'] * hc / ar * pitch                          # ohm m: a rung's resistance times the rungs' pitch
    gmr = 0.7788 * math.sqrt(ac / math.pi)
    Lp = MU0 / math.pi * math.log(hc / gmr)                      # H for a meter of the two rails as a pair
    k = math.pi / TAU
    log('Part B item 4.  The stator\'s traveling field at the aluminum of the ladders.  FORMULA S11: the ladder as two rails joined by rungs, in a field')
    log('through its plane that travels along it.  The stator\'s face and the ladder\'s wall are both upright and parallel, so the field that crosses the')
    log('stator\'s face also crosses the ladder.  The ladder is fixed to the casing; the stator\'s wave and the sled\'s field coils both pass it at the')
    log('sled\'s speed.  The ladder is null-flux for the bearing\'s split magnets only; this field is the same over its height, so it links the ladder whole.')
    log('   The ladder (round 45): rails of %.0f mm2, %.0f mm apart, a rung of %.0f mm2 every %.0f mm, aluminum at %.2e ohm m.' % (ac * 1e6, hc * 1e3, ar * 1e6, pitch * 1e3, AL['rho']))
    log('   A meter of the pair of rails: %.2e ohm and %.2e H.  At 417 Hz the second is %.0f times the first, so the ladder keeps nearly all of the' % (2 * r_rail, Lp, 2 * math.pi * 417 * Lp / (2 * r_rail)))
    log('   field\'s change out of the strip between its rails, and the current in a rail is the field times %.0f kA for a tesla, at any speed above about' % (hc / Lp / 1e3))
    log('   %.0f m/s.' % (2 * r_rail / Lp / k * 3))
    log('   The field at the ladder: the sum at the stator\'s face (Part B item 2) falling as exp(-pi x / 6 m) with the distance x.  That is the HIGH side:')
    log('   a stator 2 m high falls off faster than that beyond a meter or two [not worked out].')
    cv = AL['dens'] * AL['c']
    out = {}
    log('   %8s | %10s %10s %12s %12s | %10s %10s %12s %12s | %12s %12s' % ('', 'at 5 km/s', '', '', '', 'at 30 km/s', '', '', '', 'launch and', 'braking'))
    log('   %8s | %10s %10s %12s %12s | %10s %10s %12s %12s | %12s %12s' % ('x, m', 'field T', 'rail kA', 'W/m ladder', 'rail warms K', 'field T', 'rail kA', 'W/m ladder', 'rail warms K', 'J, 2 ladders', 'drag, mean N'))
    for x in (0.5, 1.0, 2.0, 3.0, 4.0):
        def state(v, x=x):
            b = gap_field(s_of(v))[0] * math.exp(-k * x)
            om = k * v
            I = om * b * hc / math.hypot(2 * r_rail + rho_g * k * k, om * Lp)
            P = 0.5 * I * I * (2 * r_rail + rho_g * k * k)
            return b, I, P
        row = []
        for v in (5000.0, 30000.0):
            b, I, P = state(v)
            warm = 0.5 * I * I * r_rail * (L_ACT / v) / (ac * cv)
            row += [b, I / 1e3, P, warm]
        e = over_launch(L, lambda v: 2 * state(v)[2] * L_ACT if v > 0 else 0.0)
        dist = L['launch']['x'] + L['brake']['distance_m']
        out[x] = dict(row=row, E=e[0] + e[1], drag=(e[0] + e[1]) / dist)
        log('   %8.1f | %10.4f %10.2f %12.1f %12.4f | %10.4f %10.2f %12.1f %12.4f | %12.3e %12.1f' % tuple([x] + row + [e[0] + e[1], (e[0] + e[1]) / dist]))
    log('   (W/m: the heat in a meter of one ladder while the sled is over it; warms: one rail in one pass; J: the two ladders over the launch and the')
    log('   braking; drag: that energy over the distance.)  The heat stays in the ladder, which is not cooled, and goes to the casing\'s warm side; none')
    log('   of it reaches the cold.  The bearing itself puts about 200 kA in a rail under the spacecraft and warms it 14 K in a pass (round 45).')
    log('   Beside that the stator\'s field is small from 1 m, and nothing from 2 m.  The power comes from the sled as drag and from the stator\'s supply;')
    log('   against the motor\'s 83 MN it is nothing.')
    pr = math.pi ** 2 / (6 * AL['rho']) * (gap_field(1 / 6.0)[0] * math.exp(-k * 1.0) * r45.STRAND * 2500.0) ** 2
    log('   The strands themselves (0.1 mm, round 45): eddy heat pi^2 / (6 rho) (B d f)^2 = %.2e W/m3 at 1 m and 30 km/s, nothing.' % pr)
    log('   THE WALLS are glass fiber (round 45 Part D) and carry no current.  A foot or seat of metal under a wall is in the same field as the rail:')
    log('   it has to be cut into pieces as Part B item 2 has it.')
    jsave(dict(rows={str(k_): v for k_, v in out.items()}, Lp=Lp, r_rail=r_rail, rho_g=rho_g, strand=pr), 'partB4.json')
    log.close()


# ----------------------------------------------------------------------------------------------------------------------
# What stands on the stator between launches: insulation, supports, leads (FORMULA S12 to S14)
# ----------------------------------------------------------------------------------------------------------------------
BOX = (3.2, 1.2)                         # m: the vacuum box around one side's winding, outside [ASSUMED: the winding's 3 m by 1 m and 0.1 m each way]
AREA_BOX = SIDES * 2 * (BOX[0] + BOX[1])  # m2 of outer wall for each meter of ring: 17.6
CHANNEL = 0.060                          # m2 of cryogen for each meter of ring (runs/round48_logs/stator_key.json) [ASSUMED]
COILS_M = SIDES * 3 * TAB['coils_per_phase_per_pole_pitch'] / TAU      # coils on each meter of ring: 1.455
LEAD_SHARE = 0.2                         # a lead rated for this share of the coil's rms current, because it carries current for seconds [ASSUMED]
WALL_T = ((345.0, 'the cable on the first day of the deployment'), (335.0, 'the wall on the first day'), (310.0, 'the cable at two and a half months'), (300.0, 'round 44\'s figure'),
          (278.0, 'the cable at six months'), (261.0, 'the cable at the end'), (254.0, 'the wall at the end'))


def r44m():
    if 'r' not in _R44:
        import round44_fed_floor as r44
        _R44['r'] = r44
    return _R44['r']


_R44 = {}


def mli_q(Tw, Tc, N=MLI_N):
    """W/m2 through N foils between walls at Tw and Tc, by the LHC's formula (T2: Parma 2014, Eq. 30)."""
    return MLI_BETA / (N + 1) * (Tw ** 4 - Tc ** 4) + MLI_ALPHA / (N + 1) * 0.5 * (Tw + Tc) * (Tw - Tc)


def mli_scale(Tw, Tc=70.0, N=MLI_N):
    """How the insulation's leak at a warm wall of Tw stands to its leak at 300 K, by that formula (S12)."""
    return mli_q(Tw, Tc, N) / mli_q(300.0, Tc, N)


def standing(T, Tw=300.0, shield=True, lead_share=LEAD_SHARE):
    """The heat that is on the stator all the time, W for each meter of ring: at nitrogen's level (70 K) and at the
    winding's own if that is colder.  Insulation by round 44's looked-up figures scaled with the wall's temperature
    (S12); straps for the motor's force (S13); a pair of leads for each coil (S14)."""
    r44 = r44m()
    f = mli_scale(Tw, 70.0)
    load = 1.25 * SIDES * TAB['F_design'] / (SIDES * L_ACT) * math.hypot(1.0, 1.0 / math.tan(DELTA))       # N on a meter of ring: thrust and the pull across the gap, with 1.25
    A_strap = load / r44.STRAP_STRESS
    k_w = (Tw - 70.0) / (300.0 - 70.0)                                                               # the strap's leak with the wall's temperature [ASSUMED straight]
    i_rms = I_PK / math.sqrt(2.0)
    lead_warm = COILS_M * 2 * LEAD_W_KA * lead_share * i_rms / 1e3 * LEAD_ZERO * math.sqrt(Tw ** 2 - 77.0 ** 2) / math.sqrt(300.0 ** 2 - 77.0 ** 2)
    if T >= 65.0:
        ins = r44.MLI_WARM * f * AREA_BOX
        strap = A_strap / r44.STRAP_LEN * r44.K_INT[70.0] * k_w
        return dict(T=T, ins70=ins, strap70=strap, lead70=lead_warm, q70=ins + strap + lead_warm, insT=0.0, strapT=0.0, leadT=0.0, qT=0.0, A_strap=A_strap, f=f)
    if shield:
        ins70 = r44.MLI_WARM * f * AREA_BOX
        strap70 = A_strap / r44.STRAP_LEN * 149.0 * k_w
        insT = r44.MLI_COLD * AREA_BOX
        strapT = A_strap / r44.STRAP_LEN * r44.K_INT_77[T]
        leadT = COILS_M * 2 * lead_share * i_rms * LEAD_ZERO * math.sqrt(2.44e-8 * (77.0 ** 2 - T ** 2))         # a copper lead from 77 K down, by the same law (T6)
        return dict(T=T, ins70=ins70, strap70=strap70, lead70=lead_warm, q70=ins70 + strap70 + lead_warm, insT=insT, strapT=strapT, leadT=leadT, qT=insT + strapT + leadT, A_strap=A_strap, f=f)
    insT = r44.MLI_DIRECT * mli_q(Tw, T) / mli_q(290.0, T) * AREA_BOX
    strapT = A_strap / r44.STRAP_LEN * r44.K_INT[T] * k_w
    leadT = lead_warm * math.sqrt(300.0 ** 2 - T ** 2) / math.sqrt(300.0 ** 2 - 77.0 ** 2)
    return dict(T=T, ins70=0.0, strap70=0.0, lead70=0.0, q70=0.0, insT=insT, strapT=strapT, leadT=leadT, qT=insT + strapT + leadT, A_strap=A_strap, f=f)


def turn_limit(T, layers=LAYERS, tape=TAPE0):
    """A turn's critical current (A) at T, active side at full current, with its own field (the looked-up tape).  Above
    77.5 K, where the table ends, it is carried in a straight line to nothing at 92 K [ASSUMED, as round 44 does]."""
    st = region_state('act', 1.0)
    S = turn_bundle() if abs(layers - LAYERS) < 1e-9 else Bundle(layers * PITCH, W_TAPE, max(8 if layers >= 3 else 4, min(14, int(round(14 * layers / LAYERS)))), 14, ns=1, grade=2.0)
    if T <= 77.5:
        return float(S.ic_map(T, layers, st['I'], st['Bu'][0], tape=tape, Bw_ext=st['Bw'][0]).sum())
    return float(S.ic_map(77.5, layers, st['I'], st['Bu'][0], tape=tape, Bw_ext=st['Bw'][0]).sum()) * (92.0 - T) / (92.0 - 77.5)


def share_temp(layers, T0, tape=TAPE0):
    """The temperature at which a turn's limit has come down to its peak current."""
    lo, hi = T0, 92.0
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        if turn_limit(mid, layers, tape) > I_PK:
            lo = mid
        else:
            hi = mid
    return lo


def tape_heat(T, mode, law='cs', tape=TAPE0):
    """The tape's heat for the design launch and its braking (J) at T with 30 tapes in a turn ('same') or the number the
    half rule gives ('cut'), on the named tape, by the bundle's runs."""
    L = all_launches()['design44']
    sg, q, by, lay = q_table(T, mode, law, tape)
    e = launch_heat(L, heat_fn(sg, q))
    return dict(T=T, mode=mode, tape=tape, layers=lay, launch=e[0], brake=e[1], q=q, s=sg, pass_low=q[0] * SIDES * CYCLES_PASS, pass_end=q[-1] * SIDES * CYCLES_PASS)


# ----------------------------------------------------------------------------------------------------------------------
# PART B item 5: the stator's heat again, all of it
# ----------------------------------------------------------------------------------------------------------------------
def part_b5():
    log = Log('partB5_all_the_heat.txt')
    R = all_launches()
    L = R['design44']
    Lr = L['L_RING']; n_sites = Lr / SITE
    B1, B2, B3 = jload('partB1.json'), jload('partB2.json'), jload('partB3.json')
    sg, qc = B1['s'], B1['q_cs']
    fn = heat_fn(sg, qc)
    e_t = launch_heat(L, fn)
    G_sold = (PITCH - 8e-5) / SOLDER_RHO
    k_ed = 1.0 + G_sold / TAB['eddy_sheet_conductance']
    e_e = (L['launch']['E_heat_parts'][1] * k_ed, L['brake']['E_heat_parts'][1] * k_ed)
    y_c = 2.0
    e_b = B3['by_y']['%.1f' % y_c]['E']
    foil = B2['cut']['insulation, %d foils, 10 mm squares' % MLI_N]['E']
    s_l, s_b = ring_spread(L, fn)
    worst = float((s_l + s_b).max()) * (1 + (e_e[0] + e_e[1] + e_b + foil) / (e_t[0] + e_t[1]))
    log('Part B item 5.  The stator\'s heat again, all of it, for the mixed arrangement: the design launch (round 44 Part E\'s sled, %.0f t) with its braking,' % (L['M_TOTAL'] / 1e3))
    log('and a day of seven.  The ring is %.0f km; a site is %.0f m (Chapter 14: %.0f sites, each with its own cold plant).' % (Lr / 1e3, SITE, n_sites))
    log()
    log('1. THE HEAT OF A LAUNCH, in the cold.')
    log('   %-66s | %10s %10s | %10s %10s | %8s' % ('', 'launch J', 'braking J', 'J/m, both', 'site MJ', 'mark'))
    rows = (('the tape, each turn as a bundle, critical state (Part B item 1)', e_t[0], e_t[1], 'SIM'),
            ('eddy currents in the tape\'s metal and its solder (lsm\'s formula x %.2f)' % k_ed, e_e[0], e_e[1], 'FORMULA'),
            ('the bearing\'s magnets, walls %.0f m from the stator (Part B item 3)' % y_c, e_b * e_t[0] / (e_t[0] + e_t[1]), e_b * e_t[1] / (e_t[0] + e_t[1]), 'SIM'),
            ('insulation foils in the face, aluminized in 10 mm squares (item 2)', foil * e_t[0] / (e_t[0] + e_t[1]), foil * e_t[1] / (e_t[0] + e_t[1]), 'FORMULA'),
            ('cold jacket, formers, face wall: glass fiber', 0.0, 0.0, 'ASSUMED'))
    tl = tb = 0.0
    for name, a, b, mk in rows:
        tl += a; tb += b
        log('   %-66s | %10.3e %10.3e | %10.0f %10.2f | %8s' % (name[:66], a, b, (a + b) / Lr, (a + b) / n_sites / 1e6, mk))
    log('   %-66s | %10.3e %10.3e | %10.0f %10.2f |' % ('IN ALL', tl, tb, (tl + tb) / Lr, (tl + tb) / n_sites / 1e6))
    lsm_both = L['launch']['E_heat'] + L['brake']['E_heat']
    log('   lsm_simulation.py for the same launch and braking: %.3e J, %.0f J/m, %.1f MJ a site.  The book (old sled): 5.7e12 J, 64 MJ a site, 97 MJ with braking.' % (lsm_both, lsm_both / Lr, lsm_both / n_sites / 1e6))
    log('   (the solder between the layers has %.0f siemens for each layer against the tape\'s own %.0f [T9]; the eddy formula takes the field through' % (G_sold, TAB['eddy_sheet_conductance']))
    log('   every tape whole, which the bundle\'s screening lowers: it is the high side.)')
    log('   IF the coils were in steel tubes 10 mm across (Part B item 2): %.0f J more on each meter for a pass at 5 km/s.' % B2['tubes']['stainless 304L, 10 mm across, 0.3 mm wall'][1])
    log()
    log('2. WHERE IT LIES.  A meter of stator takes %.1f kJ from the tape each time the sled passes below 5 km/s and %.1f kJ at 30 km/s.  The launch covers' % (qc[0] * SIDES * CYCLES_PASS / 1e3, qc[-1] * SIDES * CYCLES_PASS / 1e3))
    log('   %.2f laps and the braking %.2f, so the ring is not covered evenly: the mean site takes %.1f MJ, the worst %.1f MJ and the least %.1f MJ (tape only).' % (
        L['launch']['x'] / Lr, L['brake']['distance_m'] / Lr, (e_t[0] + e_t[1]) / n_sites / 1e6, float((s_l + s_b).max()) / 1e6, float((s_l + s_b).min()) / 1e6))
    low = float(np.interp(V_CORNER, L['v'], L['x']))
    log('   The first %.0f km from the loading place are passed at full current on every launch, light or heavy.' % (low / 1e3))
    log()
    log('3. WHAT STANDS ON THE STATOR ALL THE TIME (FORMULA S12 to S14; Part D item 2 has it against the wall\'s temperature).  At 70 K, wall at 300 K:')
    st = standing(70.0)
    st_full = standing(70.0, lead_share=1.0)
    log('   insulation: %.1f m2 of vacuum box on each meter [ASSUMED] at %.1f W/m2: %.1f W on each meter, %.1f kW a site' % (AREA_BOX, r44m().MLI_WARM, st['ins70'], st['ins70'] * SITE / 1e3))
    log('   supports: straps for the motor\'s force with 1.25, %.2f cm2 on each meter: %.3f W on each meter' % (st['A_strap'] * 1e4, st['strap70']))
    log('   current leads: %.2f coils on each meter of ring, each with its own inverter (Table 9.5) and so its own pair of leads.  A conduction-cooled lead' % COILS_M)
    log('      brings %.0f W for a kiloampere to 77 K at the least, and %.2f of that with no current in it [T6].  Rated for the coil\'s full current' % (LEAD_W_KA, LEAD_ZERO))
    log('      (%.0f A rms): %.0f W on each meter, %.0f kW a site.  Rated for a fifth of it, because a coil carries current for seconds at a time [ASSUMED;' % (I_PK / math.sqrt(2), st_full['lead70'], st_full['lead70'] * SITE / 1e3))
    log('      no source found for leads rated this way]: %.1f W on each meter, %.1f kW a site.' % (st['lead70'], st['lead70'] * SITE / 1e3))
    log('   IN ALL, with the leads at a fifth: %.1f W on each meter, %.1f kW a site, %.2f GW of heat around the ring.' % (st['q70'], st['q70'] * SITE / 1e3, st['q70'] * Lr / 1e9))
    log('   The book\'s Table 14.2 has none of the three for the mass driver\'s stator.  Its plant has %.1f kW a site to spare in a launch window.' % BOOK['spare_kw'])
    log()
    log('4. THE TABLE.  The design launch with its braking, and a day of seven; the tape and the other heat of a launch (item 1), then what stands (item 3).')
    log('   %-34s | %14s %14s %14s' % ('', 'on each meter', 'for each site', 'around the ring'))
    one = tl + tb
    for name, v in (('the launch', tl), ('the braking', tb), ('launch and braking', one), ('seven of them', DAY * one)):
        log('   %-34s | %11.1f kJ %11.1f MJ %11.2f TJ' % (name, v / Lr / 1e3, v / n_sites / 1e6, v / 1e12))
    log('   %-34s | %11.3f W  %11.2f kW %11.3f GW' % ('seven of them, as a steady load', DAY * one / Lr / 86400, DAY * one / n_sites / 86400e3, DAY * one / 86400e9))
    log('   %-34s | %11.3f W  %11.2f kW %11.3f GW' % ('what stands, leads at a fifth', st['q70'], st['q70'] * SITE / 1e3, st['q70'] * Lr / 1e9))
    log('   %-34s | %11.3f W  %11.2f kW %11.3f GW' % ('a day of seven, all of it', st['q70'] + DAY * one / Lr / 86400, (st['q70'] * SITE + DAY * one / n_sites / 86400) / 1e3, (st['q70'] * Lr + DAY * one / 86400) / 1e9))
    log('   %-34s | %11.1f kJ %11.1f MJ' % ('the worst site, launch and braking', worst / SITE / 1e3, worst / 1e6))
    log()
    log('5. THE OTHER LAUNCHES (the tape by the bundle\'s runs, launch and braking).')
    others = {}
    log('   %-52s | %10s %10s | %9s %9s' % ('', 'launch J', 'braking J', 'site MJ', 'worst MJ'))
    for c in CASES:
        e = launch_heat(R[c[0]], fn)
        a, b = ring_spread(R[c[0]], fn)
        others[c[0]] = dict(launch=e[0], brake=e[1], site=(e[0] + e[1]) / n_sites, worst=float((a + b).max()))
        log('   %-52s | %10.3e %10.3e | %9.2f %9.1f' % (c[4], e[0], e[1], (e[0] + e[1]) / n_sites / 1e6, float((a + b).max()) / 1e6))
    log('   A light launch covers a tenth of a lap, so its heat lies on the few thousand kilometers after the loading place: the worst site there takes')
    log('   %.0f MJ from a light launch, %.2f of what it takes from the heaviest.' % (others['moon500']['worst'] / 1e6, others['moon500']['worst'] / others['design44']['worst']))
    jsave(dict(launch=tl, brake=tb, m_both=one / Lr, site_both=one / n_sites, site_launch=tl / n_sites, site_brake=tb / n_sites, tape=e_t, eddy=e_e, bearing=e_b, foil=foil, worst=worst, standing=st, standing_full=st_full,
               day_W_m=DAY * one / Lr / 86400, others=others, lsm_both=lsm_both, y=y_c), 'partB5.json')
    log.close()


# ----------------------------------------------------------------------------------------------------------------------
# PART C items 1 and 2: does nitrogen suffice, and colder for comparison
# ----------------------------------------------------------------------------------------------------------------------
def part_c():
    log = Log('partC12_cryogen_for_the_stator.txt')
    r44 = r44m()
    L = all_launches()['design44']
    Lr = L['L_RING']; n_sites = Lr / SITE
    B5, B3 = jload('partB5.json'), jload('partB3.json')
    other = (B5['launch'] + B5['brake']) - (B5['tape'][0] + B5['tape'][1])          # eddy, bearing, foils: taken the same at every temperature
    kg70 = TAB['tape_kg_per_m_ring']
    log('Part C items 1 and 2.  The cryogen for the stator.  The tape is the looked-up one (T5); its heat is the bundle\'s (Part B item 1, SIM); plants and')
    log('insulation are round 44\'s looked-up figures (lookup_cryo.md C1 to C8, C3).')
    log()
    log('1. DOES NITROGEN SUFFICE?')
    log('   %-28s | %9s %7s %10s | %11s %11s %9s | %9s %10s' % ('', 'limit A', 'share', 'shares at', 'launch J', 'with brake', 'site MJ', 'pass kJ/m', 'N2 warms'))
    c1 = {}
    for T in (70.0, 65.0):
        h = tape_heat(T, 'same')
        lim = turn_limit(T)
        Ts = share_temp(LAYERS, T)
        both = h['launch'] + h['brake'] + other
        n2 = N2[T]
        dT = h['pass_low'] / (CHANNEL * n2['rho'] * n2['cp'])
        c1[T] = dict(limit=lim, share=I_PK / lim, Ts=Ts, launch=h['launch'], both=both, site=both / n_sites, pass_low=h['pass_low'], dT=dT, kg_n2=CHANNEL * n2['rho'], p=n2['p'])
        log('   %-28s | %9.0f %7.2f %8.1f K | %11.3e %11.3e %9.1f | %9.1f %8.2f K' % ('%.0f K, 30 tapes in a turn' % T, lim, I_PK / lim, Ts, h['launch'], both, both / n_sites / 1e6, h['pass_low'] / 1e3, dT))
    log('   (limit: a turn\'s critical current in the active side at full current, with its own field; share: 2,088 A over it; shares at: the temperature at')
    log('   which the limit has come down to the current; launch: the tape\'s heat; with brake: all the heat of launch and braking (Part B item 5); pass: a')
    log('   meter of ring for one pass below 5 km/s; N2 warms: by that pass, if it all goes into the %.0f kg of nitrogen that the loop holds on a meter [%.3f m2' % (CHANNEL * N2[70.0]['rho'], CHANNEL))
    log('   of liquid, ASSUMED].)')
    y2 = B3['by_y']['2.0']
    log('   The bearing\'s magnets 2 m away take %.2f %% off the tape\'s current and add %.2f %% to its heat (Part B item 3): no change to these figures.' % (100 * y2['ic_drop'], 100 * y2['share']))
    log('   THE MARGIN at 70 K: the turn works at %.2f of its limit, and would reach it at %.1f K, %.1f K above its working temperature.  A pass below 5 km/s' % (c1[70.0]['share'], c1[70.0]['Ts'], c1[70.0]['Ts'] - 70.0))
    log('   warms the nitrogen by %.1f K if the liquid can take it up without boiling.  Nitrogen at 70 K boils at %.2f bar and at 65 K at %.2f bar [T3], and' % (c1[70.0]['dT'], N2[70.0]['p'], N2[65.0]['p']))
    log('   freezes at %.1f K.  The book runs the loop at 0.4 atm, where 70 K IS the boiling point: there the heat of a pass boils liquid in the winding.' % N2_TRIPLE)
    log('   The loop has to be under pressure (the other helper\'s part has it at 0.3 MPa), so that the liquid stays liquid as it warms.')
    log('   At 65 K the limit is %.2f times that at 70 K and the heat of a launch %.2f times: 5 K buy a good deal, and 65 K leaves only %.1f K above freezing.' % (
        c1[65.0]['limit'] / c1[70.0]['limit'], c1[65.0]['both'] / c1[70.0]['both'], 65.0 - N2_TRIPLE))
    log()
    log('   HOW MANY OF THE HEAVIEST LAUNCHES A DAY A SITE\'S PLANT CARRIES.  The book (Section 14.5): the plant is built for %.1f kW, carries %.1f kW in a launch' % (BOOK['plant_kw'], BOOK['window_kw']))
    log('   window, so %.1f kW is spare; 97 MJ a site for a launch with its braking; "about ten" a day.  (11.9 kW x 86,400 s / 97 MJ = %.1f.)' % (BOOK['spare_kw'], BOOK['spare_kw'] * 86.4 / 97.0))
    st = B5['standing']; stf = B5['standing_full']
    log('   %-66s | %9s %12s %12s' % ('', 'site MJ', 'spare kW', 'launches/day'))
    per = {}
    for name, site, spare in (('the book\'s heat, the book\'s spare', BOOK['site_both'], BOOK['spare_kw']),
                              ('lsm_simulation.py on the new sled, the book\'s spare', B5['lsm_both'] / n_sites, BOOK['spare_kw']),
                              ('this round\'s heat at 70 K, the book\'s spare', c1[70.0]['site'], BOOK['spare_kw']),
                              ('the same, less the stator\'s insulation and straps', c1[70.0]['site'], BOOK['spare_kw'] - (st['ins70'] + st['strap70']) * SITE / 1e3),
                              ('the same, less the leads at a fifth as well', c1[70.0]['site'], BOOK['spare_kw'] - st['q70'] * SITE / 1e3),
                              ('this round\'s heat at 65 K, plant lifting from 65 K, no standing heat', c1[65.0]['site'], BOOK['spare_kw'] * r44.ww(70.0, 'book') / ((400.0 - 65.0) / 65.0 / 0.05))):
        n = spare * 1e3 * 86400.0 / site if spare > 0 else 0.0
        per[name] = dict(site=site, spare=spare, n=n)
        log('   %-66s | %9.1f %12.1f %12.1f' % (name, site / 1e6, spare, n))
    need = (st['q70'] * SITE / 1e3 + DAY * c1[70.0]['site'] / 86400e3)
    log('   So the heat of the launches is not what limits the day.  What the book leaves out is the stator\'s own standing heat: its insulation alone takes')
    log('   %.1f of the %.1f kW that is spare, and with leads at a fifth of the current the stator needs %.1f kW a site for a day of seven, %.1f kW more' % ((st['ins70'] + st['strap70']) * SITE / 1e3, BOOK['spare_kw'], need, need - BOOK['spare_kw']))
    log('   than the spare.  With leads at the full current it needs %.0f kW a site.  NITROGEN SUFFICES for the tape and for the heat of the launches.' % (stf['q70'] * SITE / 1e3 + DAY * c1[70.0]['site'] / 86400e3))
    log('   The plant of a site does not, as the book sizes it, once the stator\'s box and leads are counted.')
    log()
    log('2. COLDER, FOR COMPARISON: 50 K, 30 K and 20 K, each inside a shield cooled with nitrogen at 70 K.  "tape cut": fewer tapes in a turn, so that the')
    log('   worst tape of the turn works at half of its limit, the repository\'s rule (S6).  "tape kept": 30 tapes.  The heat of a launch other than the tape\'s')
    log('   is taken as at 70 K.')
    log('   %-22s | %6s %8s %7s | %11s %9s | %8s %8s | %21s | %21s' % ('', 'tapes', 'tape kg', 'share', 'launch+br J', 'site MJ', 'W/m 70 K', 'W/m at T', 'book: W/m, GW', 'plants: W/m, GW'))
    rows = {}
    for T, tape in ((70.0, 'same'), (65.0, 'same'), (50.0, 'cut'), (30.0, 'cut'), (20.0, 'cut'), (20.0, 'same')):
        h = tape_heat(T, tape)
        both = h['launch'] + h['brake'] + other
        sd = standing(T)
        day_w = DAY * both / Lr / 86400.0
        if T >= 65.0:
            Tp = 70.0 if T == 70.0 else 65.0
            wb = (400.0 - Tp) / Tp / 0.05
            wp = (400.0 - Tp) / Tp / r44.PLANT[70.0]
            pb = (sd['q70'] + day_w) * wb; pp = (sd['q70'] + day_w) * wp
            q70, qT = sd['q70'] + day_w, 0.0
        else:
            pb = sd['q70'] * r44.ww(70.0, 'book') + (sd['qT'] + day_w) * r44.ww(T, 'book')
            pp = sd['q70'] * r44.ww(70.0, 'plants 400') + (sd['qT'] + day_w) * r44.ww(T, 'plants 400')
            q70, qT = sd['q70'], sd['qT'] + day_w
        lim = turn_limit(T, h['layers'])
        name = '%.0f K, tape %s' % (T, 'kept' if tape == 'same' else 'cut')
        rows[name] = dict(T=T, tape=tape, layers=h['layers'], kg=kg70 * h['layers'] / LAYERS, share=I_PK / lim, both=both, site=both / n_sites, q70=q70, qT=qT, book_W=pb, book_GW=pb * Lr / 1e9, plants_W=pp,
                          plants_GW=pp * Lr / 1e9, launch=h['launch'] + other * B5['launch'] / (B5['launch'] + B5['brake']), brake=h['brake'] + other * B5['brake'] / (B5['launch'] + B5['brake']), standing=sd, day_W_m=day_w,
                          Ts=share_temp(h['layers'], T), pass_low=h['pass_low'])
        log('   %-22s | %6.1f %8.1f %7.2f | %11.3e %9.1f | %8.1f %8.2f | %10.0f %10.2f | %10.0f %10.2f' % (name, h['layers'], kg70 * h['layers'] / LAYERS, I_PK / lim, both, both / n_sites / 1e6, q70, qT, pb, pb * Lr / 1e9, pp, pp * Lr / 1e9))
    log('   (tape kg: on each meter of ring; W/m at 70 K and at T: the heat taken out at nitrogen\'s level and at the winding\'s own, for a day of seven with')
    log('   what stands, leads at a fifth; then the compressor power for it by the book\'s rule (5 percent of the ideal against 400 K) and by round 44\'s looked-up')
    log('   plants with the heat given up at 400 K, on each meter and around the ring.)')
    log('   Watts of compressor for a watt: book\'s rule %.0f at 70 K, %.0f at 50 K, %.0f at 30 K, %.0f at 20 K; plants %.0f, %.0f, %.0f and %.0f.' % tuple([r44.ww(T, 'book') for T in (70.0, 50.0, 30.0, 20.0)] + [r44.ww(T, 'plants 400') for T in (70.0, 50.0, 30.0, 20.0)]))
    r70, r20c, r20k = rows['70 K, tape kept'], rows['20 K, tape cut'], rows['20 K, tape kept']
    log('   THE READING.  For the floor\'s winding, which carries a steady current, colder meant far less tape for about the same power (round 44 Part C).')
    log('   The stator is different.  Its heat is the heat of an alternating current, and that does not fall when the tape is cut to match: at 20 K with the')
    log('   tape cut to %.1f tapes the launch\'s heat is %.2f of that at 70 K, and each watt of it costs %.1f times as much to take out.  The stator saves' % (r20c['layers'], r20c['both'] / r70['both'], r44.ww(20.0, 'book') / r44.ww(70.0, 'book')))
    log('   %.1f kg of tape on a meter of ring and pays %.2f times the compressor power (book\'s rule; %.2f times by the plants).  With the tape kept, the' % (r70['kg'] - r20c['kg'], r20c['book_W'] / r70['book_W'], r20c['plants_W'] / r70['plants_W']))
    log('   launch\'s heat falls to %.3f of that at 70 K and the turn works at %.2f of its limit; the power is then %.2f times (%.2f).  In every colder' % (r20k['both'] / r70['both'], r20k['share'], r20k['book_W'] / r70['book_W'], r20k['plants_W'] / r70['plants_W']))
    log('   case the standing heat at nitrogen\'s level is still there, because the shield takes it.  So nitrogen is the stator\'s cryogen.  Hydrogen buys')
    log('   margin and a lighter winding, not power; whether it buys a lighter RING is the tape\'s %.0f kg against the casing\'s 12,000 kg on a meter: no.' % kg70)
    log('   MASS on each meter of ring: the tape as above; the cold jacket, formers and box are the same at every temperature and NOT SIZED here; a shield')
    log('   of strips adds its own mass at 50 K and below, NOT SIZED.  The cryogen in the loop: %.0f kg of nitrogen, or %.1f kg of hydrogen, for %.3f m2 [ASSUMED].' % (CHANNEL * N2[70.0]['rho'], CHANNEL * H2[20.0]['rho'], CHANNEL))
    jsave(dict(c1={str(k): v for k, v in c1.items()}, per_day=per, rows=rows, other=other, need_kw=need), 'partC12.json')
    log.close()


# ----------------------------------------------------------------------------------------------------------------------
# PART D item 2, the stator's half: the cryostat's leak with the wall at the book's temperatures
# ----------------------------------------------------------------------------------------------------------------------
def part_d2():
    log = Log('partD2_stator_leak.txt')
    r44 = r44m()
    Lr = all_launches()['design44']['L_RING']
    log('Part D item 2, the stator\'s half.  The stator cryostat\'s standing leak with the casing\'s wall at the book\'s temperatures (Chapter 14, Figure 14.1)')
    log('in place of round 44\'s 300 K.  FORMULA S12 to S14.')
    log()
    log('1. HOW THE INSULATION\'S LEAK GOES WITH THE WARM WALL (looked up, T2).  The LHC\'s formula for N foils between walls at T1 and T2 (Parma 2014, Eq. 30):')
    log('   q = %.3e / (N + 1) x (T1^4 - T2^4) + %.3e / (N + 1) x (T1 + T2) / 2 x (T1 - T2), W/m2.  For 30 foils from 300 K to 70 K it gives %.2f W/m2, of which' % (MLI_BETA, MLI_ALPHA, mli_q(300.0, 70.0)))
    log('   %.2f is radiation.  Round 44 carries the measured 1.0 W/m2 for that case; here that figure is scaled by the formula\'s own ratio.' % (MLI_BETA / (MLI_N + 1) * (300.0 ** 4 - 70.0 ** 4)))
    log('   So the leak goes nearly as the fourth power of the wall\'s temperature.')
    log()
    log('2. THE STATOR.  A vacuum box around each side\'s winding, %.1f m by %.1f m outside [ASSUMED], %.1f m2 of wall on each meter of ring, all of it taken at' % (BOX[0], BOX[1], AREA_BOX))
    log('   the casing wall\'s temperature [ASSUMED: the box sits on the wall of the U; its face toward the track sees the sled only while it passes].')
    log('   Winding at 70 K in nitrogen, no shield needed.  Leads at a fifth of the coil\'s current.')
    log('   %-46s %6s | %7s | %9s %9s %9s | %9s %9s' % ('the wall', 'K', 'x 300 K', 'box W/m', 'straps', 'leads', 'W/m', 'kW a site'))
    rows = {}
    for Tw, name in WALL_T:
        s = standing(70.0, Tw)
        rows[Tw] = s
        log('   %-46s %6.0f | %7.2f | %9.1f %9.3f %9.1f | %9.1f %9.1f' % (name, Tw, s['f'], s['ins70'], s['strap70'], s['lead70'], s['q70'], s['q70'] * SITE / 1e3))
    log('   The mass driver does not run during the deployment, so the stator need not be cold while the wall is at 335 K.  If it is kept cold then, its box')
    log('   leaks %.2f times what it does at 300 K.  After the deployment the wall is at %.0f K and the box leaks %.2f times: round 44\'s 300 K was on the' % (rows[335.0]['f'], 254.0, rows[254.0]['f']))
    log('   high side for the years the mass driver works in.  Chapter 14 does not say what the wall settles at after the deployment, when the LIMs\' heat is')
    log('   gone; with sunlight and Earth alone on Table 14.3\'s radiators it would be colder still.  NOT WORKED OUT.')
    log()
    log('3. THE SAME FOR A STATOR AT 20 K (hydrogen) INSIDE A SHIELD AT 70 K, and with no shield.')
    log('   %-46s %6s | %12s %12s | %14s' % ('the wall', 'K', 'shield W/m', 'at 20 K W/m', 'no shield W/m'))
    rows20 = {}
    for Tw, name in WALL_T:
        s = standing(20.0, Tw); n = standing(20.0, Tw, shield=False)
        rows20[Tw] = dict(shield=s, bare=n)
        log('   %-46s %6.0f | %12.1f %12.2f | %14.1f' % (name, Tw, s['q70'], s['qT'], n['qT']))
    s20 = rows20[300.0]['shield']
    log('   Behind the shield the 20 K winding takes %.2f W on each meter whatever the wall does (box %.2f, straps %.3f, the cold end of the leads %.2f);' % (s20['qT'], s20['insT'], s20['strapT'], s20['leadT']))
    log('   the shield takes what the 70 K winding took.  The cold end of a lead from 77 K to 20 K is by the same law as the warm end (T6); a')
    log('   superconducting link there would bring less, figure NOT FOUND (round 44, C17).')
    log('   A shield in the stator\'s face cannot be a sheet (Part B item 2): strips 10 mm wide, cooled along their length.  NOT DESIGNED.')
    log()
    log('4. AROUND THE RING, wall at 254 K, stator at 70 K, leads at a fifth: %.1f W on each meter, %.2f GW of heat, %.1f GW of compressor by the book\'s rule and' % (rows[254.0]['q70'], rows[254.0]['q70'] * Lr / 1e9, rows[254.0]['q70'] * Lr * r44.ww(70.0, 'book') / 1e9))
    log('   %.1f GW by the looked-up plants.  The book\'s whole cold plant after the deployment is 1.75 MW a site, %.0f GW.' % (rows[254.0]['q70'] * Lr * r44.ww(70.0, 'plants 400') / 1e9, 1.75e6 * Lr / SITE / 1e9))
    jsave(dict(rows70={str(k): v for k, v in rows.items()}, rows20={str(k): v for k, v in rows20.items()}, area=AREA_BOX, q300=mli_q(300.0, 70.0)), 'partD2_stator.json')
    log.close()


# ----------------------------------------------------------------------------------------------------------------------
# The key figures for the other helper and for the round's last table
# ----------------------------------------------------------------------------------------------------------------------
def part_key():
    p = os.path.join(LOGS, 'stator_key.json')
    K = json.load(open(p)) if os.path.exists(p) else {}
    B5, C, D2 = jload('partB5.json'), jload('partC12.json'), jload('partD2_stator.json')
    Lr = all_launches()['design44']['L_RING']; n_sites = Lr / SITE
    M = m12()
    r70, r20, r20k = C['rows']['70 K, tape kept'], C['rows']['20 K, tape cut'], C['rows']['20 K, tape kept']
    s70 = D2['rows70']['300.0']; s20 = D2['rows20']['300.0']['shield']
    K.update(status='final figures of round 48, stator helper', channel_m2=CHANNEL, site_m=SITE, site_length_m=SITE, ring_m=Lr,
             method='each turn run in time as a bundle of 30 soldered tapes, critical state (tools/round48_stator.py, Part B items 1 and 5); design launch of round 44 Part E\'s sled (8,996 t)',
             site_launch_brake_MJ=r70['site'] / 1e6, site_launch_MJ=r70['launch'] / n_sites / 1e6, site_brake_MJ=r70['brake'] / n_sites / 1e6, site_day_of_seven_MJ=DAY * r70['site'] / 1e6,
             m_launch_J=r70['launch'] / Lr, m_brake_J=r70['brake'] / Lr, m_day_of_seven_J=DAY * r70['both'] / Lr, worst_site_launch_brake_MJ=B5['worst'] / 1e6, pass_low_speed_J_per_m=r70['pass_low'],
             leak_W_per_m=s70['ins70'] + s70['strap70'], leads_W_per_m=s70['lead70'], leads_W_per_m_full_rating=B5['standing_full']['lead70'], standing_W_per_m=s70['q70'],
             leak_note='leak_W_per_m: insulation and straps at 70 K, wall at 300 K; the current leads are apart (leads_W_per_m: rated for a fifth of the coil\'s current [ASSUMED]; ..._full_rating: for all of it)',
             site_launch_brake_MJ_20K=r20['site'] / 1e6, site_launch_MJ_20K=r20['launch'] / n_sites / 1e6, site_brake_MJ_20K=r20['brake'] / n_sites / 1e6, site_day_of_seven_MJ_20K=DAY * r20['site'] / 1e6,
             m_launch_J_20K=r20['launch'] / Lr, m_brake_J_20K=r20['brake'] / Lr, m_day_of_seven_J_20K=DAY * r20['both'] / Lr, tape_kg_per_m_ring_20K=r20['kg'], layers_20K=r20['layers'],
             site_launch_brake_MJ_20K_tape_kept=r20k['site'] / 1e6,
             leak_W_per_m_20K=s20['insT'] + s20['strapT'], leads_W_per_m_20K=s20['leadT'], shield_W_per_m_20K=s20['q70'],
             note_20K='20 K inside a nitrogen shield at 70 K; the tapes in a turn by the half rule (the worst tape at half of its limit); shield_W_per_m_20K is taken out at 70 K',
             note='Stator of the LSM, round 48, stator helper: geometry as assumed for the loop, and the heat for the design launch (round 44 Part E\'s sled), its braking and a day of seven',
             lsm_site_launch_brake_MJ=B5['lsm_both'] / n_sites / 1e6,
             sled_field_coils=dict(where='on the sled, facing the stator in each wall of the channel, along 9,750 m of the 10 km', poles_each_side=1625, pole_pitch_m=TAU, loops_per_pole=TAB['sled_loops_per_pole'],
                                   ampere_turns_per_pole=TAB['sled_At_per_pole'], ampere_meters_per_m_one_side=M['sled'].get('Am_per_m'), field_at_stator_T=0.10, field_at_release_T=0.10 * (1 / 6.0) ** ALPHA,
                                   temperature='77 K in the book (Table 10.2), nitrogen carried on the sled; no tool sets it',
                                   heat_in_a_launch='no tool gives it; the book has 1.3 t of nitrogen boiled in a launch to 30 km/s (Chapters 10 and 14), which is 259 MJ at 199 kJ/kg; round 45 Part F carries that figure'))
    K['tape'] = 'fujikura_fesc (the looked-up table T5), 30 tapes in a turn at 70 K; at 20 K the tapes the half rule gives'
    p3 = os.path.join(LOGS, 'partB5C_measured_tapes.json')
    p2 = os.path.join(LOGS, 'partC12_tapes.json')
    if os.path.exists(p2):
        TP = json.load(open(p2))
        K['tape_rows'] = [dict(tape=r['tape'], T=r['T'], tapes_in_a_turn=r['layers'], kept_30=(r['mode'] == 'same'), best_measured=r.get('best', False), tape_kg_per_m_ring=r['kg'], share_worst_tape=r['worst'],
                               share_turn=r['share'], m_launch_J=r['m_launch'], m_launch_brake_J=r['m_both'], site_launch_MJ=r['site_launch'] / 1e6, site_launch_brake_MJ=r['site_both'] / 1e6,
                               ring_launch_brake_J=r['ring_both'], pass_low_speed_J_per_m=r['pass_low'], beyond_the_data=r['beyond']) for r in TP['rows']]
        K['field_coil_rows'] = TP['field_coils']
        K['repository_70K_file_same_sample'] = TP.get('same_sample')
        for suffix, T in (('', 70.0), ('_20K', 20.0)):
            r = [q for q in TP['rows'] if q['T'] == T and q['tape'] == 'theva_ap' and q['mode'] == 'cut']
            if not r:
                continue
            r = r[0]
            for k_, v_ in (('site_launch_brake_MJ', r['site_both'] / 1e6), ('site_launch_MJ', r['site_launch'] / 1e6), ('site_brake_MJ', (r['site_both'] - r['site_launch']) / 1e6),
                           ('site_day_of_seven_MJ', DAY * r['site_both'] / 1e6), ('m_launch_J', r['m_launch']), ('m_brake_J', r['m_both'] - r['m_launch']), ('m_day_of_seven_J', DAY * r['m_both'])):
                K[k_ + suffix + '_fesc'] = K.get(k_ + suffix)
                K[k_ + suffix] = v_
            K['tape_kg_per_m_ring' + suffix] = r['kg']
            K['tapes_in_a_turn' + suffix] = r['layers']
        K['tape'] = 'theva_ap (Paul\'s ruling), tapes in a turn by the half rule; the same keys with _best are on the best measured tape of that temperature (tape_best, tape_best_20K); the same keys with _fesc are on the looked-up Fujikura FESC table that Part B\'s check runs are on'
    if os.path.exists(p3):
        AN = json.load(open(p3))
        for suffix, T in (('', '70'), ('_20K', '20')):
            b_ = AN['rows'][T][0]
            K['tape_best' + suffix] = b_['tape']
            for k_, v_ in (('site_launch_brake_MJ', b_['site_both'] / 1e6), ('site_launch_MJ', b_['site_launch'] / 1e6), ('site_brake_MJ', b_['site_brake'] / 1e6), ('site_day_of_seven_MJ', b_['day_site'] / 1e6),
                           ('m_launch_J', b_['m_launch']), ('m_brake_J', b_['m_brake']), ('m_day_of_seven_J', DAY * b_['m_both']), ('tape_kg_per_m_ring', b_['kg']), ('tapes_in_a_turn', b_['layers'])):
                K[k_ + suffix + '_best'] = v_
        K['answer_rows'] = AN['rows']
        K['tape_caution'] = 'each tape is one sample of the Robinson database; batches differ by 30 % and more (Senatore and others 2024); the Faraday Factory sample is exceptional'
    json.dump(K, open(p, 'w'), indent=1, default=float)
    print('   stator_key.json: %.1f MJ a site for the design launch with braking at 70 K, %.1f MJ at 20 K; leak %.1f W/m and leads %.1f W/m at 70 K' % (K['site_launch_brake_MJ'], K['site_launch_brake_MJ_20K'], K['leak_W_per_m'], K['leads_W_per_m']))


# ----------------------------------------------------------------------------------------------------------------------
# THE MEASURED TAPES (the brief's sections of 16 December): the stator and the sled's field coils on the Theva AP tape
# and on the best measured tape for each temperature.  The tapes come from the shared module tools/tapes_measured.py.
# ----------------------------------------------------------------------------------------------------------------------
T_LIST = (70.0, 65.0, 50.0, 30.0, 20.0)
TAPE_G12 = 0.012 * 8e-5 * 8890.0          # kg for a meter of 12 mm tape, the repository's figure (lim_hysteresis.TAPE_T, TAPE_RHO)
FC_WIDTH = 0.012                          # m: a loop of the sled's field coil taken as a pack one 12 mm tape wide [ASSUMED]


def tape_name(tm, key):
    try:
        t = tm.TAPES[key]
        for k in ('name', 'title', 'label'):
            if isinstance(t, dict) and k in t:
                return str(t[k])
        return str(t)[:60] if not isinstance(t, dict) else key
    except Exception:
        return key


def best_tape(tm, T, B, angle):
    """The best measured tape at T and B (the module's own ranking), and its A/cm; None if the module has none there."""
    try:
        b = tm.best(T, B, angle=angle, source='measured')
        b = [(k, float(v)) for k, v in b if v == v]
        return b[0] if b else None
    except Exception as e:
        return None


T_NODES = (20.0, 30.0, 40.0, 50.0, 60.0, 65.0, 70.0, 77.5, 85.0)


def full_at(layers, T0, tape):
    """The temperature at which a turn's limit comes down to its peak current: the limit is worked at the temperatures
    the database measured at, upward from T0, and the crossing is read on a straight line of the logarithm of the limit
    against temperature between two of them (the module reads between temperatures the same way).  nan if the data ends
    first.  The search may leave the measured range; that is not counted as a figure beyond the data."""
    keep = set(BEYOND)
    try:
        T, prev = T0, turn_limit(T0, layers, tape)
        for Tn in [t for t in T_NODES if t > T0 + 1e-9]:
            nxt = turn_limit(Tn, layers, tape)
            if not (nxt == nxt) or nxt <= 0:
                return float('nan')
            if nxt <= I_PK:
                return T + (Tn - T) * math.log(prev / I_PK) / math.log(prev / nxt)
            T, prev = Tn, nxt
        return float('nan')
    finally:
        BEYOND.clear(); BEYOND.update(keep)


def stator_row(T, tape, mode, other, L):
    """One row of the stator on a named tape at T: the tapes in a turn, the tape on a meter of ring, the shares, the heat."""
    Lr = L['L_RING']; n_sites = Lr / SITE
    before = set(BEYOND)
    h = tape_heat(T, mode, tape=tape)
    lay = h['layers']
    a = sim_case('act', 1.0, T, lay, 'cs', tape=tape)
    unsettled = sum(sim_case(r_, s_, T, lay, 'cs', tape=tape)['bad'] for r_ in REGS for s_ in (1.0, 1.0 / 6.0))
    o_l, o_b = other
    both = h['launch'] + h['brake'] + o_l + o_b
    was_beyond = bool(set(BEYOND) - before) or any(k[0] == tape and k[1] == T for k in BEYOND)
    ts = full_at(lay, T, tape)
    return dict(T=T, tape=tape, mode=mode, layers=lay, kg=TAB['tape_kg_per_m_ring'] * lay / LAYERS, share=a['i'], worst=a['worst'], limit=a['Ic'], launch_tape=h['launch'], brake_tape=h['brake'],
                both=both, m_launch=(h['launch'] + o_l) / Lr, m_both=both / Lr, site_launch=(h['launch'] + o_l) / n_sites,
                site_both=both / n_sites, ring_both=both, pass_low=h['pass_low'], B_worst=None, unsettled=unsettled, Ts=None, beyond=was_beyond, Ts_=ts)


_ROWS = {}


def edge_field():
    """The field through the faces at the worst tape of a 30-tape turn, active side, full current (T)."""
    st = region_state('act', 1.0)
    S0 = turn_bundle()
    bu = S0.Gu @ (st['I'] * S0.area / S0.area.sum())
    return float(np.hypot(np.abs(bu).max(), st['Bu'][0]))


def tape_rows():
    """The stator on the Theva AP tape and on the module's first-ranked tapes at each temperature (kept for the run):
    stator_row for each, with the one that needs the fewest tapes in a turn marked as the best."""
    if 'rows' in _ROWS:
        return _ROWS['rows']
    tm = tapes_module()
    L = all_launches()['design44']
    B5 = jload('partB5.json')
    other = (B5['launch'] - B5['tape'][0], B5['brake'] - B5['tape'][1])          # the other heat of a launch, in the launch and in the braking
    B_w = edge_field()
    rows = []
    for T in T_LIST:
        bt = best_tape(tm, T, B_w, PERP)
        bn = best_tape(tm, T, B_w, None)
        cand = [('theva_ap', 'cut')]
        if T == 70.0:
            cand.append(('theva_ap', 'same'))
            cand.append(('fujikura_fesc', 'cut'))          # the tape of Part B's runs, here with its full angle data
        for b_ in (bt, bn):
            if b_ and (b_[0], 'cut') not in cand:
                cand.append((b_[0], 'cut'))
        got = [stator_row(T, tape, mode, other, L) for tape, mode in cand]
        least = min([q for q in got if q['mode'] == 'cut'], key=lambda q: q['layers'] * 1e6 + q['both'] / 1e9)
        for r in got:
            r['best'] = (r is least)
            r['ic_cm_at_worst'] = ic_cm(T, B_w, r['tape'])
            rows.append(r)
    _ROWS['rows'] = rows
    return rows


def part_tapes():
    log = Log('partC12_tapes.txt')
    tm = tapes_module()
    if tm is None:
        log('The shared module of measured tapes (tools/tapes_measured.py with its marker runs/round50_logs/tapes_ready.json) is not there yet.')
        log('Nothing is worked out here; every figure of Parts B and C stays on the looked-up tape of T5 (Fujikura FESC).')
        log.close()
        return
    L = all_launches()['design44']
    Lr = L['L_RING']; n_sites = Lr / SITE
    B5 = jload('partB5.json')
    other = (B5['launch'] + B5['brake']) - (B5['tape'][0] + B5['tape'][1])
    M = m12()
    B_w = edge_field()
    log('The measured tapes (the brief\'s sections of 16 December).  Every winding sized on the Theva AP tape (Paul\'s ruling) and beside it on the best')
    log('measured tape for that winding at its own temperature and field.  The tapes are read through the shared module tools/tapes_measured.py')
    log('(critical current for a centimeter of width against temperature, field and angle); this tool reads no dataset itself.')
    log()
    log('1. THE FIELD AT THE STATOR\'S TAPE, AND ITS ANGLE.  In the active side at full current the worst tape of a turn sits at the bar\'s edge, where the')
    log('   bar\'s own field goes straight through the tapes\' faces: %.3f T with 30 tapes in the turn (more in a thinner bar).  For the measured tapes' % B_w)
    log('   each element of the bar takes the tape\'s current at the size of the whole field there and at its angle from the tape\'s normal (0 degrees is')
    log('   across the tape in the database\'s convention), the lower of the two sides of the normal, because the field alternates and the Theva tapes')
    log('   are grown tilted.  So the full dataset is used, and Part B\'s assumption that a field along the faces does nothing is not needed here.')
    log('   All the fields the stator needs are under 1 T, far inside the measured range.')
    log()
    log('2. THE STATOR ON EACH TAPE.  Tapes in a turn by the repository\'s rule: the worst tape at half of its limit in the field it sits in (S6).  The')
    log('   heat is the bundle\'s run on that tape (SIM, critical state) for the design launch and its braking, with the other heat of a launch (%.2e J:' % other)
    log('   eddy currents, the bearing\'s magnets, the foils) added the same in every row.')
    log('   %5s %-22s %-10s | %6s %8s | %7s %7s %8s %8s | %10s %10s | %9s %9s %10s' % ('K', 'tape', '', 'tapes', 'kg/m', 'worst', 'turn', 'limit A', 'full at', 'launch J/m', 'both J/m', 'site MJ', 'with br.', 'ring J'))
    rows = tape_rows()
    for r in rows:
        T, tape, mode = r['T'], r['tape'], r['mode']
        log('   %5.0f %-22s %-10s | %6.1f %8.1f | %7.2f %7.2f %8.0f %6.1f K | %10.0f %10.0f | %9.1f %9.1f %10.3e%s' % (T, tape, ('best' if r['best'] else '') + (' 30 kept' if mode == 'same' else ''), r['layers'], r['kg'], r['worst'],
                                                                                                  r['share'], r['limit'], r['Ts_'], r['m_launch'], r['m_both'], r['site_launch'] / 1e6, r['site_both'] / 1e6, r['ring_both'],
                                                                                                  ('  BEYOND THE DATA' if r['beyond'] else '') + ('  THE RUN DID NOT SETTLE: the heat is not to be used' if r['unsettled'] else '')))
    log('   (tapes: in a turn; kg/m: tape on each meter of ring; worst: the worst tape\'s current over its limit; turn: the whole turn\'s current over its')
    log('   limit; full at: the temperature at which the turn\'s limit comes down to its current; launch, both: the heat of the design launch, and with')
    log('   its braking, on each meter of ring; site: on each 500 m; ring: around the ring.')
    log('   "best": of Theva AP and the module\'s first-ranked tapes at that temperature and %.2f T (across the tape, and lowest over all angles), the one' % B_w)
    log('   that needs the fewest tapes in a turn.)')
    f70 = [r for r in rows if r['T'] == 70.0 and r['tape'] == 'theva_ap' and r['mode'] == 'cut'][0]
    ref = tape_heat(70.0, 'same')
    log('   Parts B and C are on the looked-up tape of T5 (Fujikura FESC) with 30 tapes in a turn: %.3e J for the launch and braking in the tape, against' % (ref['launch'] + ref['brake']))
    log('   %.3e J on the Theva AP tape with %.1f tapes in a turn at 70 K.' % (f70['launch_tape'] + f70['brake_tape'], f70['layers']))
    log()
    # ---- the repository's own 70 K file against the database
    log('3. THE REPOSITORY\'S OWN 70 K THEVA FILE (data/THEVA_Robinson_70K_angle_dependence.csv, which the ruled stator was built on) against the module\'s')
    log('   Theva AP tape at 70 K, A for a centimeter of width:')
    cmp_ = []
    try:
        import lim_hysteresis as lh
        rob = lh.robinson()
        log('   %8s | %12s %12s | %12s %12s' % ('field T', 'file, 0 deg', 'module', 'file, lowest', 'module'))
        for Bq in sorted(rob):
            if Bq not in (0.0, 0.1, 0.2, 0.3, 0.5, 1.0, 3.0):
                continue
            ang, icw = rob[Bq]
            f0 = float(np.interp(0.0, ang, icw)); fmin = float(np.min(icw))
            m0 = float(tm.ic_cm('theva_ap', 70.0, Bq, angle=PERP, source='measured')); mm = float(tm.ic_cm('theva_ap', 70.0, Bq, angle=None, source='measured'))
            cmp_.append(dict(B=Bq, file0=f0, mod0=m0, file_min=fmin, mod_min=mm))
            log('   %8.2f | %12.1f %12.1f | %12.1f %12.1f' % (Bq, f0, m0, fmin, mm))
        same = all(abs(c['file0'] / c['mod0'] - 1) < 0.02 for c in cmp_ if c['mod0'] == c['mod0'] and c['mod0'] > 0)
        log('   %s' % ('The two agree to 2 %: the repository\'s file is the same sample as the database\'s Theva AP dataset.  The ruled stator\'s table stands on that tape.' if same else
                      'The two do NOT agree to 2 %: the repository\'s file is not the same data as the module\'s.  The ruled stator\'s tape current (69.6 A) rests on the file.'))
    except Exception as e:
        log('   NOT COMPARED: %s' % e)
        same = None
    log()
    # ---- the sled's field coils
    At = TAB['sled_At_per_pole']; loops = TAB['sled_loops_per_pole']
    am = M['sled'].get('Am_per_m')
    B_fc = MU0 * (At / loops) / (2 * FC_WIDTH)
    log('4. THE MOTOR\'S FIELD COILS ON THE SLED (FORMULA; no tool sizes them).  %d nested loops for each pole, %.0f ampere-turns for a pole (0.10 T at the' % (loops, At))
    log('   stator), %.0f ampere-meters of conductor on each meter of sled on each side (round 12\'s model).  A loop taken as a pack one 12 mm tape wide' % am)
    log('   [ASSUMED]: its own field at its faces is mu0 NI / (2 w) = %.2f T.  The tape at half of its limit at that field, the lowest over all angles' % B_fc)
    log('   (the field\'s angle at the coil\'s tape is not worked out).  Direct current: no heat in the tape from its own current.')
    log('   %5s %-22s %-6s | %10s %10s %12s %10s' % ('K', 'tape', '', 'A/cm', 'A a tape', 'tapes/loop', 'kg/m sled'))
    fc = []
    for T in (77.5, 70.0, 65.0, 50.0, 30.0, 20.0):
        bt = best_tape(tm, T, B_fc, None)
        cand = ['theva_ap'] + ([bt[0]] if bt and bt[0] != 'theva_ap' else [])
        for tape in cand:
            v = float(tm.ic_cm(tape, T, B_fc, angle=None, source='measured'))
            beyond = not (v == v)
            if beyond:
                v = float(tm.ic_cm(tape, T, B_fc, angle=None, source='design'))
            i_t = 0.5 * v * 1.2
            n_loop = At / loops / i_t
            kg = 2 * am / i_t * TAPE_G12
            fc.append(dict(T=T, tape=tape, best=bool(bt and bt[0] == tape), ic_cm=v, i_tape=i_t, tapes_loop=n_loop, kg=kg, beyond=beyond))
            log('   %5.1f %-22s %-6s | %10.0f %10.0f %12.1f %10.2f%s' % (T, tape, 'best' if (bt and bt[0] == tape) else '', v, i_t, n_loop, kg, '  BEYOND THE DATA' if beyond else ''))
    log('   (kg/m sled: tape on each meter of the sled, both sides.  The book\'s sled has 30 kg on each meter for its field coils with their formers.)')
    log('   The field coils are light on any of these tapes at any temperature.  Their cryogen is settled by what else is on the sled, not by them.')
    jsave(dict(rows=rows, field_coils=fc, B_worst=B_w, B_fc=B_fc, compare=cmp_, same_sample=same, other=other, marker=json.load(open(os.path.join(ROOT, 'runs', 'round50_logs', 'tapes_ready.json'))),
               beyond=[list(k) for k in sorted(BEYOND)]), 'partC12_tapes.json')
    log.close()


# ----------------------------------------------------------------------------------------------------------------------
# THE ANSWERS ON THE MEASURED TAPES: Part B item 5 and Part C items 1 and 2 again, for each temperature on the best
# measured tape and on the Theva AP tape beside it (the owner's instruction of 16 December)
# ----------------------------------------------------------------------------------------------------------------------
def tape_label(key):
    return {'theva_ap': 'Theva AP', 'scst_w12': 'SCST-W12', 'faraday_ybco': 'Faraday Factory YBCO', 'fujikura_fesc': 'Fujikura FESC'}.get(key, key)


def answer_row(r, o_l, o_b, Lr):
    """One row of the answers from a row of the tapes table: the launch's and the braking's heat with the other heat of a
    launch in its own place (o_l in the launch, o_b in the braking), a day of seven, what stands, the compressor power."""
    r44 = r44m()
    n_sites = Lr / SITE
    T = r['T']
    launch, brake = r['launch_tape'] + o_l, r['brake_tape'] + o_b
    both = launch + brake
    day_w = DAY * both / Lr / 86400.0
    sd = standing(T)
    if T >= 65.0:
        wb = (400.0 - T) / T / 0.05
        wp = (400.0 - T) / T / r44.PLANT[70.0]
        q70, qT = sd['q70'] + day_w, 0.0
        pb, pp = q70 * wb, q70 * wp
    else:
        q70, qT = sd['q70'], sd['qT'] + day_w
        pb = q70 * r44.ww(70.0, 'book') + qT * r44.ww(T, 'book')
        pp = q70 * r44.ww(70.0, 'plants 400') + qT * r44.ww(T, 'plants 400')
    out = dict(T=T, tape=r['tape'], best=r['best'], layers=r['layers'], kg=r['kg'], worst=r['worst'], share=r['share'], Ts=r['Ts_'], launch=launch, brake=brake, both=both, m_launch=launch / Lr, m_brake=brake / Lr,
               m_both=both / Lr, site_launch=launch / n_sites, site_brake=brake / n_sites, site_both=both / n_sites, day_site=DAY * both / n_sites, day_W_m=day_w, stand70=sd['q70'], standT=sd['qT'], q70=q70, qT=qT,
               book_W=pb, book_GW=pb * Lr / 1e9, plants_W=pp, plants_GW=pp * Lr / 1e9, pass_low=r['pass_low'], tape_launch=r['launch_tape'], tape_brake=r['brake_tape'])
    if T >= 65.0:
        out['dT_n2'] = r['pass_low'] / (CHANNEL * N2[T]['rho'] * N2[T]['cp'])
    return out


def part_ans():
    log = Log('partB5C_measured_tapes.txt')
    tm = tapes_module()
    if tm is None:
        log('The shared module of measured tapes is not there; the answers stay on the looked-up table (partB5_all_the_heat.txt, partC12_cryogen_for_the_stator.txt).')
        log.close()
        return
    r44 = r44m()
    R = all_launches()
    L = R['design44']
    Lr = L['L_RING']; n_sites = Lr / SITE
    B5 = jload('partB5.json')
    o_l, o_b = B5['launch'] - B5['tape'][0], B5['brake'] - B5['tape'][1]
    rows = tape_rows()
    A = {}
    for T in T_LIST:
        th = [r for r in rows if r['T'] == T and r['tape'] == 'theva_ap' and r['mode'] == 'cut'][0]
        be = [r for r in rows if r['T'] == T and r['best']][0]
        A[T] = [answer_row(be, o_l, o_b, Lr)] + ([answer_row(th, o_l, o_b, Lr)] if be is not th else [])
    fe = [r for r in rows if r['T'] == 70.0 and r['tape'] == 'fujikura_fesc'][0]
    A_fe = answer_row(fe, o_l, o_b, Lr)
    st = B5['standing']; stf = B5['standing_full']
    log('The answers of Part B item 5 and Part C items 1 and 2 on the measured tapes.  For each temperature two rows: the best measured tape for the stator')
    log('at that temperature, and the Theva AP tape beside it.  Each tape is one sample of the Robinson database, read through tools/tapes_measured.py with')
    log('the whole field and its angle at each element of the bar.  Tapes in a turn by the rule of half the limit for the worst tape (S6).')
    log('HOW EACH HEAT WAS GOT.  For every row the turn was RUN IN TIME on that tape with that number of tapes (SIM, critical state), in each of the three')
    log('regions of the winding, at the two ends of the launch: full current (5 km/s and below) and the release (30 km/s).  Between the two ends each')
    log('region\'s heat follows the shape of the four-point run of Part B item 1 (which is on the looked-up Fujikura table), scaled to the row\'s own two')
    log('ends (FORMULA, S5).  The launch and the braking are then summed on lsm_simulation.py\'s own speeds and times.')
    log('WHAT DOES NOT DEPEND ON THE TAPE, said once: the other heat of a launch (eddy currents in the tape\'s metal and solder, the bearing\'s magnets at 2 m,')
    log('the foils: %.3e J in the launch and %.3e J in the braking, taken the same for every tape and temperature [ASSUMED]); and what stands on the stator' % (o_l, o_b))
    log('between launches at 70 K with the wall at 300 K: the box %.1f W, the straps %.2f W and the leads at a fifth %.1f W on each meter, %.1f W in all,' % (st['ins70'], st['strap70'], st['lead70'], st['q70']))
    s20 = standing(20.0)
    log('%.1f kW a site (leads at the full rating: %.0f W on a meter).  Below 65 K the winding is inside a nitrogen shield: the shield takes those %.1f W at' % (st['q70'] * SITE / 1e3, stf['lead70'], st['q70']))
    log('70 K and the winding itself takes %.1f W on a meter at 50 K, %.1f at 30 K and %.1f at 20 K (box, straps, the cold ends of the leads).' % (standing(50.0)['qT'], standing(30.0)['qT'], s20['qT']))
    log()
    log('1. PART B ITEM 5 AGAIN: THE STATOR\'S HEAT, ALL OF IT, AT 70 K.  The design launch (round 44 Part E\'s sled) with its braking, and a day of seven.')
    for a in A[70.0] + [A_fe]:
        nm = '%s, %.1f tapes in a turn, %.1f kg of tape on a meter of ring, worst tape at %.2f of its limit%s' % (tape_label(a['tape']), a['layers'], a['kg'], a['worst'], ' (the best measured)' if a['best'] else '')
        if a is A_fe:
            nm += ' (the tape of Part B\'s runs, for the check)'
        log('   %s' % nm)
        log('      %-40s | %14s %14s %16s' % ('', 'on each meter', 'for each site', 'around the ring'))
        log('      %-40s | %11.1f kJ %11.1f MJ %11.3e J' % ('the tape, launch (SIM)', a['tape_launch'] / Lr / 1e3, a['tape_launch'] / n_sites / 1e6, a['tape_launch']))
        log('      %-40s | %11.1f kJ %11.1f MJ %11.3e J' % ('the tape, braking (SIM)', a['tape_brake'] / Lr / 1e3, a['tape_brake'] / n_sites / 1e6, a['tape_brake']))
        log('      %-40s | %11.1f kJ %11.1f MJ %11.3e J' % ('the launch, all of it', a['m_launch'] / 1e3, a['site_launch'] / 1e6, a['launch']))
        log('      %-40s | %11.1f kJ %11.1f MJ %11.3e J' % ('the braking, all of it', a['m_brake'] / 1e3, a['site_brake'] / 1e6, a['brake']))
        log('      %-40s | %11.1f kJ %11.1f MJ %11.3e J' % ('launch and braking', a['m_both'] / 1e3, a['site_both'] / 1e6, a['both']))
        log('      %-40s | %11.1f kJ %11.1f MJ %11.3e J' % ('seven of them', DAY * a['m_both'] / 1e3, a['day_site'] / 1e6, DAY * a['both']))
        log('      %-40s | %11.2f W  %11.2f kW %11.3f GW' % ('seven of them, as a steady load', a['day_W_m'], a['day_W_m'] * SITE / 1e3, a['day_W_m'] * Lr / 1e9))
        log('      %-40s | %11.2f W  %11.2f kW %11.3f GW' % ('what stands (not the tape\'s)', st['q70'], st['q70'] * SITE / 1e3, st['q70'] * Lr / 1e9))
        log('      %-40s | %11.2f W  %11.2f kW %11.3f GW' % ('a day of seven, all of it', a['q70'], a['q70'] * SITE / 1e3, a['q70'] * Lr / 1e9))
        if a is not A_fe:
            sg, q, by, lay = q_table(70.0, 'cut', 'cs', a['tape'])
            fn = heat_fn(sg, q)
            s_l, s_b = ring_spread(L, fn)
            a['worst_site'] = float((s_l + s_b).max()) * a['both'] / (a['tape_launch'] + a['tape_brake'])
            a['pass_end'] = q[-1] * SIDES * CYCLES_PASS
            log('      one pass leaves %.1f kJ on a meter below 5 km/s and %.1f kJ at 30 km/s (the tape); the worst site takes %.1f MJ from the launch and braking.' % (a['pass_low'] / 1e3, a['pass_end'] / 1e3, a['worst_site'] / 1e6))
            a['others'] = {}
            for c in CASES:
                e = launch_heat(R[c[0]], fn)
                x, y = ring_spread(R[c[0]], fn)
                a['others'][c[0]] = dict(launch=e[0], brake=e[1], site=(e[0] + e[1]) / n_sites, worst=float((x + y).max()))
    log('   lsm_simulation.py for the same launch and braking: %.3e J, %.1f MJ a site.  The looked-up Fujikura table of Part B\'s runs, 30 tapes, field' % (B5['lsm_both'], B5['lsm_both'] / n_sites / 1e6))
    log('   through the face only: %.1f MJ a site.' % (B5['site_both'] / 1e6))
    log('   THE OTHER LAUNCHES (the tape alone, launch and braking, SIM): each site as a mean, and the worst site, MJ.')
    log('   %-52s | %s' % ('', ' | '.join('%-28s' % tape_label(a['tape']) for a in A[70.0])))
    for c in CASES:
        log('   %-52s | %s' % (c[4], ' | '.join('%10.2f %10.1f       ' % (a['others'][c[0]]['site'] / 1e6, a['others'][c[0]]['worst'] / 1e6) for a in A[70.0])))
    log()
    log('2. PART C ITEM 1 AGAIN: DOES NITROGEN SUFFICE?')
    log('   %5s %-22s | %6s %7s | %6s %6s %8s | %10s %10s | %9s %9s %10s | %9s %8s' % ('K', 'tape', 'tapes', 'kg/m', 'worst', 'turn', 'full at', 'launch J/m', 'brake J/m', 'site MJ', 'day of 7', 'ring J', 'pass kJ/m', 'N2 warms'))
    for T in (70.0, 65.0):
        for a in A[T]:
            log('   %5.0f %-22s | %6.1f %7.1f | %6.2f %6.2f %6.1f K | %10.0f %10.0f | %9.1f %9.1f %10.3e | %9.1f %6.2f K' % (T, tape_label(a['tape']), a['layers'], a['kg'], a['worst'], a['share'], a['Ts'], a['m_launch'], a['m_brake'],
                                                                                                           a['site_both'] / 1e6, a['day_site'] / 1e6, a['both'], a['pass_low'] / 1e3, a['dT_n2']))
    log('   (worst, turn: the worst tape\'s and the whole turn\'s current over its limit; full at: the temperature at which the turn\'s limit comes down to its')
    log('   current; site: launch and braking on a site; pass: a meter of ring for one pass below 5 km/s; N2 warms: by that pass, with %.0f kg of nitrogen on a' % (CHANNEL * N2[70.0]['rho']))
    log('   meter of ring [ASSUMED].)')
    log('   HOW MANY OF THE HEAVIEST LAUNCHES A DAY A SITE\'S PLANT CARRIES (the book: 11.9 kW spare, 97 MJ, "about ten").')
    log('   %-66s | %s' % ('', ' | '.join('%-22s' % ('%s %.0f K' % (tape_label(a['tape']), a['T'])) for T in (70.0, 65.0) for a in A[T])))
    spare = BOOK['spare_kw']
    per = {}
    for name, sp in (('on the book\'s spare', spare), ('less the stator\'s box and straps', spare - (st['ins70'] + st['strap70']) * SITE / 1e3), ('less the leads at a fifth as well', spare - st['q70'] * SITE / 1e3)):
        vals = []
        for T in (70.0, 65.0):
            for a in A[T]:
                sp_ = sp * (1.0 if T == 70.0 else r44.ww(70.0, 'book') / ((400.0 - 65.0) / 65.0 / 0.05))
                vals.append(max(sp_, 0.0) * 1e3 * 86400.0 / a['site_both'])
        per[name] = vals
        log('   %-66s | %s' % (name + ' (%.1f kW at 70 K)' % sp, ' | '.join('%22.1f' % v for v in vals)))
    a70 = A[70.0][0]
    need = [st['q70'] * SITE / 1e3 + a['day_W_m'] * SITE / 1e3 for a in A[70.0]]
    log('   A day of seven needs %s kW a site at 70 K (%s), against the spare of %.1f kW.' % (' and '.join('%.1f' % v for v in need), ', '.join(tape_label(a['tape']) for a in A[70.0]), spare))
    log()
    log('3. PART C ITEM 2 AGAIN: COLDER, FOR COMPARISON.  Below 65 K inside a shield cooled with nitrogen at 70 K.  A day of seven with what stands.')
    log('   %5s %-22s | %6s %7s %6s | %10s %10s %9s %10s | %8s %8s | %9s %8s | %9s %8s' % ('K', 'tape', 'tapes', 'kg/m', 'worst', 'launch J/m', 'brake J/m', 'site MJ', 'ring J', 'W/m 70 K', 'W/m at T', 'book W/m', 'GW', 'plant W/m', 'GW'))
    for T in T_LIST:
        for a in A[T]:
            log('   %5.0f %-22s | %6.1f %7.1f %6.2f | %10.0f %10.0f %9.1f %10.3e | %8.1f %8.2f | %9.0f %8.1f | %9.0f %8.1f' % (T, tape_label(a['tape']), a['layers'], a['kg'], a['worst'], a['m_launch'], a['m_brake'], a['site_both'] / 1e6, a['both'],
                                                                                                             a['q70'], a['qT'], a['book_W'], a['book_GW'], a['plants_W'], a['plants_GW']))
    log('   (W/m at 70 K and at T: the heat taken out at nitrogen\'s level and at the winding\'s own for a day of seven with what stands, leads at a fifth,')
    log('   wall at 300 K; then the compressor power by the book\'s rule and by round 44\'s looked-up plants, on each meter and around the ring.  At 65 K')
    log('   all of it is taken out at 65 K.)')
    b70, t70 = A[70.0][0], A[70.0][-1]
    b20, t20 = A[20.0][0], A[20.0][-1]
    log('   From 70 K to 20 K the best tape\'s heat for a launch with braking goes from %.1f to %.1f MJ a site (%.2f) and Theva AP\'s from %.1f to %.1f (%.2f);' % (
        b70['site_both'] / 1e6, b20['site_both'] / 1e6, b20['site_both'] / b70['site_both'], t70['site_both'] / 1e6, t20['site_both'] / 1e6, t20['site_both'] / t70['site_both']))
    log('   the compressor power goes up %.2f and %.2f times by the book\'s rule (%.2f and %.2f by the plants).' % (b20['book_W'] / b70['book_W'], t20['book_W'] / t70['book_W'], b20['plants_W'] / b70['plants_W'], t20['plants_W'] / t70['plants_W']))
    log()
    log('4. THE SAME SIZING ON THE FUJIKURA FESC SAMPLE, the tape of Part B\'s runs, with its full angle data, at 70 K: %.1f tapes, %.1f kg on a meter,' % (A_fe['layers'], A_fe['kg']))
    log('   %.1f MJ a site for the launch with braking.  On the looked-up table of that sample (field through the face only, 30 tapes): %.1f MJ.' % (A_fe['site_both'] / 1e6, B5['site_both'] / 1e6))
    jsave(dict(rows={'%.0f' % T: A[T] for T in T_LIST}, fesc=A_fe, per_day=per, need_kw=need, o_l=o_l, o_b=o_b, standing=st), 'partB5C_measured_tapes.json')
    log.close()


PARTS = dict(CHK=part_chk, A=part_a, B1RUN=part_b1run, B1=part_b1, B2=part_b2, B3=part_b3, B4=part_b4, B5=part_b5, C=part_c, D2=part_d2, TAPES=part_tapes, ANS=part_ans, KEY=part_key)


def main():
    if len(sys.argv) > 1 and sys.argv[1] == '_LSM':
        return _lsm_main(sys.argv[2], sys.argv[3])
    if len(sys.argv) > 1 and sys.argv[1] == '_M12':
        return _m12_main(sys.argv[2])
    want = [a.upper() for a in sys.argv[1:]] or list(PARTS)
    for p in want:
        if p not in PARTS:
            print('unknown part %s; the parts are %s' % (p, ' '.join(PARTS)))
            continue
        t0 = time.time()
        print('=== part %s ===' % p, flush=True)
        PARTS[p]()
        print('=== part %s done in %.0f s ===' % (p, time.time() - t0), flush=True)


if __name__ == '__main__':
    main()
