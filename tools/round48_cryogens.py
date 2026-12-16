#!/usr/bin/env python3
"""
Round 48, Parts C3, C4, D1, D2 (the floor's half) and E1 to E4: the cryogen loops, the coils at the loading place,
the sled's hydrogen and the factory.
Book: Orbital Ring Engineering, Volume I: Chapters 10 and 14 (a study; no default is changed, the book is not edited).
Run: python tools/round48_cryogens.py [part ...]
     parts: CHK C34 D12 E1 E2 E3 E4 (default: all of these, in that order; E2 to E4 read what E1 and D12 kept)
Environment: R48_CHANNEL_M2   the cross-section of cryogen in the stator's loop for each meter of ring, both sides of
                              the stator together (m2).  Default: read from runs/round48_logs/stator_key.json if that
                              file is there, otherwise 0.04 [ASSUMED].
             R48_LIGHT_PER_DAY the light launches in a day, a list (default 24,100,300 [ASSUMED: the book has no rate])
             ORBITAL_RING_ALT_KM, ORBITAL_RING_CABLE, ORBITAL_RING_HW_KGM (the ring, through ring_altitude.py)
Reads if they are there: runs/round48_logs/stator_key.json (the stator helper's cold box and heat) and
             runs/round50_logs/sled_magnets_key.json (round 50's carried row for the sled's bearing magnets).
Keeps:       runs/round48_logs/floors_cache.json (every floor sized, so that a rerun does not size it again; delete it
             to size them afresh).

Brief: Vol_III/Claude_Code_instructions_round48_cryogens_and_lsm_stator_2026-12-15.md
Report: runs/round48_logs/section_cryogens.md (to be merged into docs/round48_cryogens_and_lsm_stator_2026-12.md).
Logs: runs/round48_logs/partCHK*.txt, partC34*.txt, partD12*.txt, partE1*.txt to partE4*.txt and their json.

Uses the tools of rounds 40, 42, 44 and 45 as they stand (imported, nothing in them is changed):
  round 44   floor() (Paul's fed floor with its current held, as Part E has it at the loading place), tape_a(T),
             the looked-up figures for insulation, straps, leads and cold plants, ww()
  round 45   ladder(), heat_in() (the heat into the sled's bearing magnets), the looked-up cryogen, electrolysis and
             liquefaction figures
  round 40   launch() (one run of lsm_simulation.py), a_rest()
  tapes_measured.py (round 50)   the measured tapes of the Robinson database: tape12(), best(), mark(), TAPES.  The
             floor at the loading place and the sled's magnets that face it are sized on the Theva AP tape (Paul's
             ruling of 16 December) and on the best measured tape at each temperature, at the lowest value over the
             field's angles.  Round 44's tape_for() is replaced for the length of one call and put back.
New here (formulas Q1 to Q14 in runs/round48_logs/derivations_cryogens.md):
  the cryogen that fills a loop and its make-up (Q1, Q2), the fill as a store of heat (Q3)
  the insulation's leak against the warm wall's temperature, from the LHC's formula (Q4); straps and leads the same (Q5, Q6)
  the floor at the loading place at any temperature, with its cold budget (Q7), on measured tapes (Q15)
  the hydrogen a launch boils and a sled-day boils (Q8); the water, oxygen and power for it (Q9)
  the least work to make boiled gas liquid again (Q10); a store kept with no boil-off (Q11)
  radiators and the price of a hotter radiator (Q12 to Q14)
Nothing of a launch's thrust or profile is assumed: every time and distance is read from a run of lsm_simulation.py.
Every outside figure is looked up: runs/round48_logs/lookup_cryogens.md (G1 to G21), round 44's lookup_cryo.md (C..)
and round 45's lookup_cold.md (K..).
"""
import os as _os, sys as _sys
ROOT = _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))
_sys.path.insert(0, ROOT)
_sys.path.insert(0, _os.path.join(ROOT, 'tools'))
import json
import math
import os
import re
import sys
import time

import numpy as np

import round45_cold_and_heaviest as r45
import tapes_measured as tm

r44 = r45.r44
r43, r42, r40, r37 = r44.r43, r44.r42, r44.r40, r44.r37
LOGS = os.path.join(ROOT, 'runs', 'round48_logs')
os.makedirs(LOGS, exist_ok=True)
M_SC, L_SLED, L_RING = r44.M_SC, r44.L_SLED, r44.L_RING
M_REST, L_CRAFT, ZONE, U_REL = r44.M_REST, r44.L_CRAFT, r44.ZONE, r44.U_REL
RATE, EXTRA = r44.RATE, r44.EXTRA
V_CAS = r40.V_CAS
H2, N2, MOL = r45.H2, r45.N2, r45.MOL


class Log(r37.Log):
    def __init__(self, name):
        self.path = os.path.join(LOGS, name)
        self.f = open(self.path, 'w', encoding='utf-8')
        self('%s   (tools/round48_cryogens.py, %s)' % (name, time.strftime('%Y-%m-%d %H:%M')))


def jsave(obj, name):
    json.dump(obj, open(os.path.join(LOGS, name), 'w'), indent=1, default=float)


def jload(name, folder=None):
    return json.load(open(os.path.join(folder or LOGS, name)))


def c(x, nd=0):
    """A number with commas between the thousands."""
    return format(x, ',.%df' % nd)


# ----------------------------------------------------------------------------------------------------------------------
# LOOKED-UP FIGURES of this round.  G..: runs/round48_logs/lookup_cryogens.md.  Nothing here is from memory.
# ----------------------------------------------------------------------------------------------------------------------
SIGMA = 5.670374e-8                 # W/m2/K4, the repository's Stefan-Boltzmann constant (lsm_config.py)
# nitrogen and parahydrogen as liquids under 0.3 MPa, NIST WebBook fluid data [G1, G2]
N2_LIQ = {64.0: (864.23, -148.80), 66.0: (855.95, -144.80), 68.0: (847.56, -140.79), 70.0: (839.06, -136.77), 72.0: (830.42, -132.74),
          74.0: (821.65, -128.70), 76.0: (812.73, -124.64), 78.0: (803.65, -120.56), 80.0: (794.40, -116.47)}      # K: (kg/m3, kJ/kg)
H2_LIQ = {14.0: (77.066, -49.123), 15.0: (76.255, -42.024), 16.0: (75.402, -34.601), 17.0: (74.497, -26.808), 18.0: (73.535, -18.598),
          19.0: (72.508, -9.9217), 20.0: (71.411, -0.72699), 21.0: (70.235, 9.0433), 22.0: (68.967, 19.457), 23.0: (67.592, 30.602),
          24.0: (66.085, 42.597)}                                                                                    # K: (kg/m3, kJ/kg)
H2_SAT_03 = 24.566                  # K, parahydrogen boils at 0.3 MPa [G2]
N2_FREEZE = N2['T_triple']          # 63.151 K [K1]
# parahydrogen gas at 101.325 kPa: entropy, kJ/kg/K, with the liquid at its boiling point as zero [G2]; enthalpy from round 45 [K2]
H2_S = {'vapour at 20.3 K': (22.005, 446.07), 'gas at 70 K': (35.436, 982.06), 'gas at 80 K': (36.962, 1096.4), 'gas at 300 K': (56.792, 4455.8)}
# the LHC's formula for multilayer insulation, Parma 2014 Eq. (30) [G3]: q = B/(N+1) (T1^4 - T2^4) + A/(N+1) (T1+T2)/2 (T1-T2)
MLI_RAD, MLI_COND, MLI_N = 3.741e-9, 1.401e-4, 30
LORENZ = 2.45e-8                    # W ohm / K2, the Lorenz number as Ballarino 2014 Eq. (2) has it [G4]
# NIST's fit for the conductivity of G-10CR glass and epoxy along the cloth (warp), 12 to 300 K [G5]
G10_WARP = (-2.64827, 8.80228, -24.8998, 41.1625, -39.8754, 23.1778, -7.95635, 1.48806, -0.11701)
EMIS_BOOK, EMIS_Z93 = 0.9, 0.92     # a radiator's emissivity: the book's (Table 14.2), and Z-93P white paint as measured, 0.919 to 0.921 [G6]
T_RAD_BOOK = 400.0                  # K, the book's cryogenic radiators (Chapter 14)
# leakage from long cold loops: the LHC's helium, share of the inventory lost in a year [G7, G8]
LHC_HE = dict(inventory_t=136.0, length_km=26.7, lost={'2010': 0.30, '2011': 0.25, '2012': 0.16})
LEAKS = (('the LHC in 2010', 0.30), ('the LHC in 2011', 0.25), ('the LHC in 2012, after its leaks were hunted', 0.16), ('a tenth of the fill [ASSUMED]', 0.10),
         ('a hundredth of the fill [ASSUMED]', 0.01))
AMPACITY = dict(length_m=1000.0, litres=3000.0, ln2_kg_h=68.0, cold_kW=1.8, total_kW=3.4)        # the Essen cable [G9]
STPETE = dict(cold_kW=12.0, T=66.0, power_kW=300.0, loop_km=5.0)                                 # the St. Petersburg line [G10]
# liquid hydrogen stores [G11, G12]
GODU = dict(litres=125000.0, leak_W=300.0, fridge_W=390.0, fridge_W_ln2=880.0)
LC39 = dict(litres=3220000.0, evap_A=1200.0, evap_B=2700.0, new_m3=4700.0, bubbles_less=0.46, lost_share=0.50, replenish=0.126, storage=0.122)
ORTHO_PARA = 254.0 * 4.184 / MOL['H2']            # J/kg: 254 calories for a mole [G13]; 4.184 J in a calorie [definition]
VAPORISE_1958 = 216.0 * 4.184 / MOL['H2']         # J/kg: 216 calories for a mole, the same source's heat of vaporization
TROLLEY_T = 100.0                   # t, the load a trolley line is sized for (Table 11.2 of the book)
SITE_M = 500.0                      # m, one site of the ring (Chapter 14)
BOOK = dict(site_launch_MJ=64.0, site_launch_brake_MJ=97.0, per_day=10, cold_kW_window=21.4, cold_kW_built=33.3, surplus_GW=900.0, generation_GW=1067.0,
            cryo_GW=156.0, launch_GW=416.0, sled_n2_t=1.3, sled_n2_minutes=189.7, wall=(('the cable on the first day', 345.0), ('the wall on the first day', 335.0),
            ('round 44\'s figure', 300.0), ('the cable at the end of the deployment', 261.0), ('the wall at the end of the deployment', 254.0)))
# the cross-section of cryogen in a cold box, bracketed [ASSUMED]: a tube like the Essen cable's, and a layer 10 mm deep over the 8 m floor
FLOOR_CH = (('a tube like the Essen cable\'s, 30 cm2', AMPACITY['litres'] / 1e3 / AMPACITY['length_m']), ('a layer 10 mm deep over the 8 m, 800 cm2', 0.08))
LIGHT_PER_DAY = tuple(int(x) for x in os.environ.get('R48_LIGHT_PER_DAY', '24,100,300').split(','))
N_STAND = 1.0                       # sleds standing at the loading place as a mean: seven a day, each 3 to 3.5 hours (round 44 Part E item 4)
T_SHIELD = 70.0                     # K, the nitrogen shield


def stator_key():
    """The other helper's figures for the stator, if its file is there: (channel m2, site length m, dict)."""
    p = os.path.join(LOGS, 'stator_key.json')
    J = json.load(open(p)) if os.path.exists(p) else {}
    ch = os.environ.get('R48_CHANNEL_M2')
    src = 'R48_CHANNEL_M2'
    if ch is None:
        for k in ('channel_m2', 'cold_channel_m2', 'cryogen_m2', 'A_channel', 'A_channel_m2', 'cold_box_cryogen_m2'):
            if k in J:
                ch, src = J[k], 'stator_key.json: %s' % k
                break
    if ch is None:
        ch, src = 0.04, 'ASSUMED: 20 mm of liquid over each of the two 2 m bands'
    site = SITE_M
    for k in ('site_m', 'site_length_m', 'site_length'):
        if k in J:
            site = float(J[k])
    return float(ch), site, src, J


# ----------------------------------------------------------------------------------------------------------------------
# FORMULAS
# ----------------------------------------------------------------------------------------------------------------------
def interp(tab, T):
    """Density (kg/m3) and enthalpy (J/kg) of a liquid from its looked-up table."""
    ks = sorted(tab)
    return float(np.interp(T, ks, [tab[k][0] for k in ks])), 1e3 * float(np.interp(T, ks, [tab[k][1] for k in ks]))


def mli(Tw, Tc, N=MLI_N):
    """Q4.  W/m2 through N layers between a wall at Tw and a wall at Tc, by the LHC's formula."""
    return MLI_RAD / (N + 1) * (Tw ** 4 - Tc ** 4) + MLI_COND / (N + 1) * 0.5 * (Tw + Tc) * (Tw - Tc)


def f_mli(Tw, Tc):
    """How the leak through the insulation changes when the warm wall is at Tw in place of 300 K."""
    return mli(Tw, Tc) / mli(300.0, Tc)


def k_g10(T):
    lt = math.log10(T)
    return 10 ** sum(c * lt ** i for i, c in enumerate(G10_WARP))


def k_int_g10(T1, T2, n=2000):
    """W/m: the conductivity of G-10CR along the cloth summed from T1 to T2 (12 to 300 K; held at its 300 K value above 300 K [ASSUMED])."""
    Ts = np.linspace(T1, T2, n)
    return float(r44.trapz([k_g10(min(t, 300.0)) for t in Ts], Ts))


def strap_shift(Tw):
    """Q5.  W/m to add to a strap's summed conductivity when its warm end is at Tw in place of 300 K."""
    return k_int_g10(300.0, Tw) if Tw != 300.0 else 0.0


def lead(Tw, Tc):
    """Q6.  The least heat down a conduction-cooled lead, W for an ampere (Ballarino 2014 Eq. 6)."""
    return math.sqrt(LORENZ * (Tw ** 2 - Tc ** 2))


def ww(T, rule):
    """Round 44's watts of compressor for a watt, with 65 K given 70 K's share of the ideal [ASSUMED]."""
    if T in r44.PLANT:
        return r44.ww(T, rule)
    if rule == 'book':
        return (r44.T_SINK_BOOK - T) / T / r44.EFF_BOOK
    return ((300.0 if rule.endswith('300') else 400.0) - T) / T / r44.PLANT[70.0]


def ww_at(T, sink, share):
    """Q13.  Watts of compressor for a watt taken out at T and given up at `sink`, at a share of the ideal."""
    return (sink - T) / T / share


def radiator(heat_W, T=T_RAD_BOOK, emis=EMIS_BOOK):
    """Q12.  m2 of radiator, one face to space, that gives up heat_W at T."""
    return heat_W / (emis * SIGMA * T ** 4)


def ideal_liq(state):
    """Q10.  The least work (J/kg) to make parahydrogen gas in this state liquid at 101.325 kPa, with the heat given up at 300 K."""
    s, h = H2_S[state]
    return (300.0 * s - h) * 1e3


def s_77():
    s = float(np.interp(77.0, [70.0, 80.0], [H2_S['gas at 70 K'][0], H2_S['gas at 80 K'][0]]))
    return (300.0 * s - (H2['h_fg'] + H2['dh_77']) / 1e3) * 1e3


# ----------------------------------------------------------------------------------------------------------------------
# THE SLEDS AND THE FLOOR, as round 44 Part E builds them
# ----------------------------------------------------------------------------------------------------------------------
_KEEP = {}


def mixed():
    """Round 44 Part E's mixed arrangement: the ladders' magnets (round 42), the floor at the loading place, the sled."""
    if 'm' not in _KEEP:
        a0 = r40.a_rest()
        d, T = r43.ladder()
        D42 = r44.jload('partD.json', r42.LOGS)
        E44 = r44.jload('partE.json')
        m_lad, m_lad_bare = d['m_mag'], D42['bare']['m_mag']
        _KEEP['m'] = dict(a0=a0, m_lad=m_lad, m_lad_bare=m_lad_bare, D42=D42, E44=E44, x2=E44['x2'], heavy_m=ZONE + E44['x2'], light_m=L_SLED - ZONE,
                          sled_kgm=D42['sled_kgm'] + E44['flb']['m_sled'], extra=D42['extra'] + (E44['fl']['m_sled'] - E44['flb']['m_sled']) * ZONE)
    return _KEEP['m']


FLOOR_CACHE = os.path.join(LOGS, 'floors_cache.json')
_FC = None
_TAPE_FOR = r44.tape_for
SLIM = ('tau', 'g', 'W', 'wc', 'NIs', 'NIt', 'NI0', 'kap', 'ck', 'Bs', 'Bt', 'B0', 'at_t', 'at_s', 'ns', 'nt', 'ds', 'dt', 'kg_s', 'kg_t', 'q', 'm_sled', 'm_track', 'load_kgm', 'a', 'rows')
DIRS = ((None, 'lowest over the angles'), (0.0, 'field across the tape'), (90.0, 'field along the tape'))


def mname(key, T, angle=None):
    """The name of a measured tape for floors(): its key in tapes_measured.py, its temperature, the field's direction
    (None: the lowest value over all measured angles)."""
    return 'm:%s:%g:%s' % (key, T, 'low' if angle is None else '%g' % angle)


def m_parts(name):
    _, key, T, ang = name.split(':')
    return key, float(T), (None if ang == 'low' else float(ang))


def tape_of(name):
    """Q15.  The tape for a name: a callable, field (T) -> amperes for 12 mm.  A measured tape is the database's own
    sample and nothing else (source='measured': nan outside what was measured); any other name is round 44's."""
    if name.startswith('m:'):
        key, T, ang = m_parts(name)
        return tm.tape12(key, T, ang, source='measured')
    return _TAPE_FOR(name)


def tape_label(name):
    if name.startswith('m:'):
        key, T, ang = m_parts(name)
        lab = '%s %s' % (tm.TAPES[key]['maker'], tm.TAPES[key]['product'].split(' 2G')[0].split(' (')[0])
        return {'scst_w12': 'Shanghai Creative SCST-W12', 'shanghai_hflt': 'Shanghai Superconductor HFLT', 'shanghai_lfht': 'Shanghai Superconductor LFHT'}.get(key, lab)
    return {'casing 70 K': 'the repository\'s 70 K file (round 44)'}.get(name, 'tape A of rounds 42 to 45 (%s)' % name)


def floors(track, sled='A 20'):
    """The floor under the craft's stretch and under the rest of the sled (round 44's floor() with its current held),
    with the track's winding and the sled's magnets on these tapes.  Round 44's tape_for() is replaced for the call and
    put back.  Each result is kept in floors_cache.json without its field object."""
    global _FC
    if _FC is None:
        _FC = json.load(open(FLOOR_CACHE)) if os.path.exists(FLOOR_CACHE) else {}
    key = '%s|%s' % (track, sled)
    if key not in _FC:
        m = mixed()
        keep = r44.tape_for
        try:
            r44.tape_for = tape_of
            fl = r44.floor(kappa=None, a=m['a0'], load_kgm=M_SC / L_CRAFT + M_REST + m['m_lad'], track=track, sled=sled)
            flb = r44.floor(kappa=None, a=m['a0'], load_kgm=M_REST + m['m_lad_bare'], track=track, sled=sled)
        finally:
            r44.tape_for = keep

        def slim(f):
            return None if f is None else {k: float(f[k]) for k in SLIM if f.get(k) is not None}
        _FC[key] = [slim(fl), slim(flb)]
        jsave(_FC, 'floors_cache.json')
    return tuple(_FC[key])


def t_of(track):
    if track.startswith('m:'):
        return m_parts(track)[1]
    return 70.0 if track == 'casing 70 K' else float(track.split()[1])


def winding_parts(f):
    """The floor winding's own field, in its two directions (T): the largest across the tapes and the largest along
    them, for tapes that lie flat in the coil side [ASSUMED: round 44 does not say which way the tape lies; its coil
    side is 1.2 m wide and a few millimeters deep].  Round 42's winding_field(), with the two parts kept apart."""
    n, k = r42.k_waves(f['tau'])
    K = r42.sheet_amp(f['NIt'], f['tau'], f['wc'], n, k)
    x = np.linspace(-f['wc'] / 2, f['wc'] / 2, 81)[:, None, None]
    y = np.linspace(-f['dt'], 0.0, 25)[None, :, None]
    cc = r43.MU0 * K / (2.0 * k * f['dt'])
    Bx = (cc * np.cos(k * x) * (np.exp(-k * (y + f['dt'])) - np.exp(k * y))).sum(axis=2)
    By = (cc * np.sin(k * x) * (2.0 - np.exp(-k * (y + f['dt'])) - np.exp(k * y))).sum(axis=2)
    Bm = np.hypot(Bx, By)
    i = np.unravel_index(int(np.argmax(Bm)), Bm.shape)
    return dict(largest=float(Bm.max()), across=float(abs(By).max()), along=float(abs(Bx).max()), at_largest_across=float(abs(By[i])), at_largest_along=float(abs(Bx[i])), other=f['at_t'])


def floor_cold(f, T, shield, Tw_under=300.0, Tw_over=300.0, turns_x=1.0, I_set=None):
    """Q7.  The heat into the cold on each meter of one stretch of the floor (W/m): at the nitrogen level and at the
    winding's own.  Round 44's cold_of(), for the floor of Part E, with the warm wall's temperature free: Tw_under is
    the casing's deck under the box (the under face and the posts), Tw_over what the upper face and the sides see.
    turns_x: the winding made of narrower tape with turns_x times the turns, each carrying 1/turns_x of the current.
    I_set: the tape slit so that a turn carries this current (A), whatever the tape."""
    W = f['W']
    under = W + 2 * r44.BOX_SIDE
    over = W + 2 * r44.BOX_SIDE + 2 * 0.3
    A_strap = RATE * f['q'] / r44.STRAP_STRESS
    I_turn = f['NIt'] / f['nt'] / turns_x if I_set is None else I_set
    Tl = T if T >= 63.0 else T_SHIELD
    leads = 2 * r44.LEAD_W_KA * I_turn / 1e3 / 25.0        # a pair for each 25 m, as round 44 has it; the supply's end stays at 300 K
    if T >= 63.0:                                          # a winding in nitrogen: one level
        box = r44.MLI_WARM * (f_mli(Tw_under, T) * under + f_mli(Tw_over, T) * over)
        straps = A_strap / r44.STRAP_LEN * ((r44.K_INT[70.0] if T == 70.0 else r44.K_INT[70.0] + k_int_g10(T, 70.0)) + strap_shift(Tw_under))
        return dict(q70=box + straps + leads, qT=0.0, box=box, straps=straps, straps_T=0.0, box_T=0.0, leads=leads, area=under + over, A_strap=A_strap, I_turn=I_turn)
    if shield:
        box = r44.MLI_WARM * (f_mli(Tw_under, Tl) * under + f_mli(Tw_over, Tl) * over)
        straps = A_strap / r44.STRAP_LEN * (149.0 + strap_shift(Tw_under))
        box_T = r44.MLI_COLD * (under + over)
        straps_T = A_strap / r44.STRAP_LEN * r44.K_INT_77[T]
        return dict(q70=box + straps + leads, qT=box_T + straps_T, box=box, straps=straps, straps_T=straps_T, box_T=box_T, leads=leads, area=under + over, A_strap=A_strap, I_turn=I_turn)
    box_T = r44.MLI_DIRECT * (mli(Tw_under, T) / mli(290.0, T) * under + mli(Tw_over, T) / mli(290.0, T) * over)
    straps_T = A_strap / r44.STRAP_LEN * (r44.K_INT[T] + strap_shift(Tw_under))
    return dict(q70=0.0, qT=box_T + straps_T + leads, box=0.0, straps=0.0, straps_T=straps_T, box_T=box_T, leads=leads, area=under + over, A_strap=A_strap, I_turn=I_turn)


def floor_all(track, shield=True, Tw_under=300.0, Tw_over=300.0, turns_x=1.0, turn_A=None, sled='A 20'):
    """The whole floor of 10.9 km: tonnes, heat at each level (W), compressor power by both rules (W).
    turn_A: (amperes in a turn under the craft, under the rest) if the tape is slit for those."""
    m = mixed()
    fl, flb = floors(track, sled)
    if fl is None or flb is None:
        return None
    T = t_of(track)
    ch = floor_cold(fl, T, shield, Tw_under, Tw_over, turns_x, None if turn_A is None else turn_A[0])
    cb = floor_cold(flb, T, shield, Tw_under, Tw_over, turns_x, None if turn_A is None else turn_A[1])
    Lh, Ll = m['heavy_m'], m['light_m']
    q70 = ch['q70'] * Lh + cb['q70'] * Ll
    qT = ch['qT'] * Lh + cb['qT'] * Ll
    mg = math.sqrt(RATE)
    tp = tape_of(track)
    Bz, Bzb = mg * fl['Bt'], mg * flb['Bt']
    if track.startswith('m:'):
        key, _, ang = m_parts(track)
        status = tm.mark(key, T, Bz, ang, 'measured')
        sample = tm.TAPES[key]['sample'].split(' (')[0]
    else:
        key, ang, status, sample = track, None, 'the earlier rounds\' tape function', ''
    out = dict(track=track, sled=sled, tape=key, label=tape_label(track), sample=sample, angle=ang, T=T, shield=shield, B_size=Bz, B_size_light=Bzb, Ic12=float(tp(Bz)), Ic12_light=float(tp(Bzb)), status=status,
               kg_heavy=fl['m_track'], kg_light=flb['m_track'], tape_heavy=fl['kg_t'], tape_light=flb['kg_t'], t=(fl['m_track'] * Lh + flb['m_track'] * Ll) / 1e3,
               tape_t=(fl['kg_t'] * Lh + flb['kg_t'] * Ll) / 1e3, q70=q70, qT=qT, heavy=ch, light=cb, I_heavy=ch['I_turn'], I_light=cb['I_turn'], I_heavy_sized=fl['NIt'] / fl['nt'], I_light_sized=flb['NIt'] / flb['nt'],
               NIt=fl['NIt'], NIt_b=flb['NIt'], Bt=fl['Bt'], sled_heavy=fl['m_sled'], sled_light=flb['m_sled'],
               box=ch['box'] * Lh + cb['box'] * Ll, straps=ch['straps'] * Lh + cb['straps'] * Ll, leads=ch['leads'] * Lh + cb['leads'] * Ll,
               box_T=ch['box_T'] * Lh + cb['box_T'] * Ll, straps_T=ch['straps_T'] * Lh + cb['straps_T'] * Ll)
    for rule in ('book', 'plants 400', 'plants 300'):
        out[rule] = q70 * ww(T if T >= 63.0 else 70.0, rule) + (qT * ww(T, rule) if T < 63.0 else 0.0)
    return out


def sled_key():
    """Round 50's carried row for the sled's bearing magnets, if its file is there."""
    p = os.path.join(ROOT, 'runs', 'round50_logs', 'sled_magnets_key.json')
    return json.load(open(p)) if os.path.exists(p) else None


def first_of(J, names, scale=1.0):
    for nm in names:
        if nm in J and isinstance(J[nm], (int, float)):
            return float(J[nm]) * scale, nm
    return None, None


def run(v_space, mass_t):
    """One launch of the mixed arrangement's sled with its braking (SIM, lsm_simulation.py through round 40's launch()).
    A run that round 40's folder already has is read from there; a new one is kept under runs/round48_logs/md."""
    m = mixed()
    v_cas = v_space - V_CAS if v_space < 30e3 else U_REL
    tag = 'v%05d_m%05d_s%04d_x%05d_b' % (round(v_cas), round(mass_t), round(m['sled_kgm']), round(m['extra'] / 1e3))
    have = os.path.exists(os.path.join(r40.LOGS, 'md', tag, 'launch.txt'))
    keep = r40.LOGS
    try:
        if not have:
            r40.LOGS = LOGS
        L = r40.launch(v_cas, mass_t=mass_t, sled_kgm=m['sled_kgm'], extra_t=m['extra'] / 1e3, brake=True)
    finally:
        r40.LOGS = keep
    laps = (L['km'] + L['b_km']) * 1e3 / L_RING
    coast_m = (1.0 - laps % 1.0) * L_RING                    # round 44 Part E item 3: the empty sled coasts so that it stops at the loading place it left
    v_end = L['v_end'] or v_cas
    return dict(v_space=v_space, v_cas=v_cas, mass_t=mass_t, minutes=L['minutes'], b_min=L['b_min'], km=L['km'], b_km=L['b_km'], laps=L['laps'], coast_min=coast_m / v_end / 60.0,
                heat_J=L['heat_J'], log=L['log'], total_kg=L['total_kg'])


# ----------------------------------------------------------------------------------------------------------------------
# CHECKS: each new formula on a case with a known answer
# ----------------------------------------------------------------------------------------------------------------------
def part_chk():
    log = Log('partCHK_checks.txt')
    out = {}
    log('Checks of the tool on cases with known answers.')
    log()
    a, b = mli(300.0, 50.0), mli(290.0, 1.9)
    log('1. THE INSULATION FORMULA (Q4).  Parma 2014 gives the formula with the LHC\'s two measured coefficients, and beside it what was measured on the LHC: about')
    log('   1 W/m2 for 30 layers between 300 K and 50 K, and "1.2 W/m2" worked from the formula for 30 layers from 290 K to the cold mass.')
    log('   The tool: 300 K to 50 K %.2f W/m2 (measured: about 1);  290 K to 1.9 K %.2f W/m2 (Parma\'s text: 1.2).' % (a, b))
    log('   So the formula as coded is within %.0f %% of the measured figure and %.0f %% under the text\'s worked figure.  It is used here only for the RATIO between' % (100 * (a - 1.0), 100 * (1 - b / 1.2)))
    log('   two warm temperatures, applied to round 44\'s measured 1.0 W/m2.  The share of radiation in it at 300 K to 70 K: %.0f %%.' % (100 * MLI_RAD / 31 * (300.0 ** 4 - 70.0 ** 4) / mli(300.0, 70.0)))
    out['mli'] = dict(q_300_50=a, q_290_2=b)
    l1, l2 = lead(300.0, 4.2) * 1e3, lead(300.0, 77.0) * 1e3
    log('2. THE LEAD FORMULA (Q6).  Ballarino 2014, Table 1: 47 W for a kiloampere to 4.2 K and 45 W to 77 K.  The tool, from 300 K: %.1f and %.1f.' % (l1, l2))
    out['lead'] = dict(to_4=l1, to_77=l2)
    k1, k2, k3 = k_int_g10(77.0, 300.0), k_int_g10(20.0, 77.0), k_int_g10(20.0, 300.0)
    log('3. THE STRAP\'S CONDUCTIVITY (Q5).  Round 44\'s lookup has NIST\'s fit for G-10CR along the cloth summed: 143.2 W/m from 77 to 300 K, 17.0 from 20 to 77 K,')
    log('   160.3 from 20 to 300 K.  The tool, with the coefficients read again from NIST\'s page: %.1f, %.1f, %.1f.' % (k1, k2, k3))
    out['g10'] = dict(k77_300=k1, k20_77=k2, k20_300=k3)
    m = mixed()
    fl, flb = floors('casing 70 K')
    t = (fl['m_track'] * m['heavy_m'] + flb['m_track'] * m['light_m']) / 1e3
    per = 2 * (fl['W'] + 0.2)
    log('4. THE FLOOR AT 70 K against round 44 Part E (168 kg and 10.5 kg on each meter, 290 t, 178 kW at 1 W/m2 on 16.4 m2): the tool has %.0f and %.1f kg on each' % (fl['m_track'], flb['m_track']))
    log('   meter, %.0f t, and %.0f kW by Part E\'s own count.' % (t, per * r44.MLI_WARM * (L_SLED + m['x2']) / 1e3))
    out['floor'] = dict(heavy=fl['m_track'], light=flb['m_track'], t=t, kW=per * (L_SLED + m['x2']) / 1e3)
    d, db = r45.ladder()
    A = r45.heat_in(d, db)['all']
    D42 = m['D42']
    t42 = (D42['minutes'] + D42['b_min']) * 60.0
    log('5. THE SLED\'S HYDROGEN against round 45 Part F (0.93 t with no shield, 0.42 t with the vapor used, 44 kg and 1.75 t of nitrogen behind a shield, for round')
    log('   42\'s 240 minutes): the tool has %.2f t, %.2f t, %.0f kg and %.2f t.' % (A['bare'] * t42 / H2['h_fg'] / 1e3, A['bare'] * t42 / (H2['h_fg'] + H2['dh_70']) / 1e3, A['cold'] * t42 / H2['h_fg'],
                                                                             A['shield'] * t42 / N2['h_fg'] / 1e3))
    out['sled'] = dict(a=A['bare'] * t42 / H2['h_fg'], b=A['bare'] * t42 / (H2['h_fg'] + H2['dh_70']), c=A['cold'] * t42 / H2['h_fg'], n2=A['shield'] * t42 / N2['h_fg'])
    q = EMIS_BOOK * SIGMA * T_RAD_BOOK ** 4
    cop = 1.0 / ww(70.0, 'book')
    log('6. THE RADIATOR (Q12) against the book\'s Table 14.2 (1,306 W/m2 at 400 K with an emissivity of 0.9; 33.3 kW of cold load, 3.14 MW of compressor, 2,429 m2):')
    log('   the tool has %.0f W/m2, %.2f MW and %.0f m2.' % (q, 33.3e3 * ww(70.0, 'book') / 1e6, radiator(33.3e3 * (1 + ww(70.0, 'book')))))
    out['radiator'] = dict(q=q, MW=33.3e3 * ww(70.0, 'book') / 1e6, m2=radiator(33.3e3 * (1 + ww(70.0, 'book'))), cop=cop)
    w1 = ideal_liq('vapour at 20.3 K'); w2 = H2['h_fg'] * (300.0 / H2['T_boil'] - 1.0); w3 = ideal_liq('gas at 300 K')
    log('7. THE LEAST WORK TO LIQUEFY (Q10).  Boiled vapor at its boiling point, two ways: from NIST\'s entropy %.0f kJ/kg, and from the heat of boiling times' % (w1 / 1e3))
    log('   (300 K / 20.27 K - 1) %.0f kJ/kg.  Parahydrogen gas at 300 K: %.2f kWh/kg, beside the Department of Energy\'s 3.3 kWh/kg for normal hydrogen with no change' % (w2 / 1e3, w3 / 3.6e6))
    log('   to para and 3.9 kWh/kg with the change (round 45\'s lookup).  Round 45\'s own check for normal hydrogen was 3.36.')
    out['liq'] = dict(sat_entropy=w1, sat_latent=w2, gas300=w3)
    log('8. THE HEAT OF THE CHANGE FROM ORTHO TO PARA (looked up, 1958): %.0f kJ/kg beside %.0f kJ/kg to boil in the same source; NIST has %.0f kJ/kg to boil.' % (ORTHO_PARA / 1e3, VAPORISE_1958 / 1e3, H2['h_fg'] / 1e3))
    t42 = r42.Tape42(70, 'ap')
    log('9. ROUND 44\'S 70 K TAPE AGAINST THE DATABASE.  Round 44 sized the floor on the repository\'s 70 K file (Tape42(70, \'ap\')).  Beside it, the database\'s Theva AP')
    log('   sample (%s) through tools/tapes_measured.py, amperes for 12 mm:' % tm.TAPES['theva_ap']['sample'])
    log('   %8s | %12s | %12s %12s %12s | %s' % ('field T', 'repository', 'across', 'along', 'lowest', 'repository over the lowest'))
    same = []
    for B in (0.3, 0.5, 0.7, 1.0, 2.0, 3.0, 5.0):
        v = [t42(B)] + [tm.tape12('theva_ap', 70.0, a, 'measured')(B) for a in (0.0, 90.0, None)]
        same.append(dict(B=B, repo=v[0], across=v[1], along=v[2], lowest=v[3]))
        log('   %8.1f | %12.1f | %12.1f %12.1f %12.1f | %.3f' % (B, v[0], v[1], v[2], v[3], v[0] / v[3]))
    log('   So the repository\'s file is rows of the same sample: it is the lower of the across and the along value at each field, to the digit.  It is not')
    log('   the lowest over all angles.  The Theva tape\'s lowest lies near 30 degrees from across, and is 4 to 7 %% under the file at 0.3 to 1 T and %.0f %% under' % (100 * (1 - same[-1]['lowest'] / same[-1]['repo'])))
    log('   it at 5 T.  Round 44\'s 70 K floor is that much light against the safe figure.')
    out['r44_tape'] = same
    jsave(out, 'partCHK.json')
    log.close()


# ----------------------------------------------------------------------------------------------------------------------
# PART C items 3 and 4: what a loop all the way around the ring asks of a factory
# ----------------------------------------------------------------------------------------------------------------------
def supply(kg_h2, liq_kwh):
    """Q9.  What kg of new hydrogen takes: water by the chemistry and as plants use it, oxygen, electricity to split and to liquefy (J)."""
    w_st = MOL['H2O'] / MOL['H2']; o_st = 0.5 * MOL['O2'] / MOL['H2']
    return dict(h2=kg_h2, water=kg_h2 * w_st, water_plant=kg_h2 * r45.WATER_PLANT, o2=kg_h2 * o_st, split=kg_h2 * r45.ELEC_KWH * 3.6e6, liq=kg_h2 * liq_kwh * 3.6e6)


def part_c34():
    log = Log('partC34_loop_fill.txt')
    ch, site, src, J = stator_key()
    liq = 0.5 * (r45.LIQ_H2_KWH[0] + r45.LIQ_H2_KWH[1])
    n_sites = L_RING / site
    log('Part C items 3 and 4.  What "all the way around the ring" asks of a factory.  The stator is cold all around the ring, %.0f km.  Its cryogen goes round in a' % (L_RING / 1e3))
    log('closed loop through the plant of each site (%.0f m, %.0f sites) and is not used up.  A factory has to supply two things: the first fill, and what leaks.' % (site, n_sites))
    log('FORMULA Q1 to Q3.')
    log()
    log('THE ONE SETTING: the cross-section of cryogen in the stator\'s loop on each meter of ring, both sides of the stator together: %.4f m2 (%.0f cm2) [%s].' % (ch, ch * 1e4, src))
    log('Every mass below goes in proportion to it.  The book gives no cross-section: Chapter 9 says only that the coils "are housed in tubing that circulates')
    log('liquid nitrogen at 70 K and 0.4 atm".  For scale: the 1 km cable at Essen holds 3,000 liters of nitrogen in its circuit, 30 cm2 [looked up, G9].')
    log()
    fluids = []
    for name, T, tab in (('nitrogen at 70 K', 70.0, N2_LIQ), ('nitrogen at 65 K', 65.0, N2_LIQ), ('hydrogen at 20 K', 20.0, H2_LIQ)):
        rho, h = interp(tab, T)
        fluids.append((name, T, rho))
    he_kgm = LHC_HE['inventory_t'] * 1e3 / (LHC_HE['length_km'] * 1e3)
    log('1. THE FILL (Q1).  Liquid under 0.3 MPa, densities from NIST [G1, G2].')
    log('   %-20s %10s | %12s %12s %14s | %16s %18s' % ('', 'kg/m3', 'kg on each m', 't at a site', 'around, t', 'for each 100 cm2', 'trolley loads'))
    log('   %-20s %10s | %12s %12s %14s | %16s %18s' % ('', '', 'of ring', '', '', 'of channel, t', 'of 100 t'))
    fills = {}
    for name, T, rho in fluids:
        kgm = rho * ch
        tot = kgm * L_RING
        fills[name] = dict(T=T, rho=rho, kgm=kgm, site_t=kgm * site / 1e3, ring_t=tot / 1e3, per_100cm2=rho * 0.01 * L_RING / 1e3, loads=tot / 1e3 / TROLLEY_T)
        log('   %-20s %10.1f | %12.2f %12.2f %14s | %16s %18s' % (name, rho, kgm, kgm * site / 1e3, c(tot / 1e3), c(rho * 0.01 * L_RING / 1e3), c(tot / 1e3 / TROLLEY_T)))
    log('   (trolley loads: the nitrogen itself, brought up as liquid.  The hydrogen is made on the ring from water: see item 2.)')
    log('   For scale: the LHC holds %.0f t of helium for its %.1f km, %.1f kg on each meter [G7].  The casing is 12,000 kg on each meter of ring.' % (LHC_HE['inventory_t'], LHC_HE['length_km'], he_kgm))
    log()
    fh = fills['hydrogen at 20 K']; fn = fills['nitrogen at 70 K']
    s = supply(fh['ring_t'] * 1e3, liq)
    sb = supply(fh['ring_t'] * 1e3, r45.LIQ_H2_BEST)
    log('2. THE FIRST FILL.  Nitrogen cannot be made on the ring.  It is separated from air on the ground and brought up the anchor lines: %s t, %s loads of the' % (c(fn['ring_t']), c(fn['loads'])))
    log('   100 t that a trolley line is sized for (Table 11.2).  The book gives no figure for what the anchor lines lift in a day [NOT FOUND], so the time is not')
    log('   worked out.  Hydrogen is made on the ring from water (Q9):')
    log('      hydrogen %s t;  water %s t by the chemistry, %s t as plants use it (%s to %s trolley loads);  oxygen that comes with it %s t;' % (
        c(s['h2'] / 1e3), c(s['water'] / 1e3), c(s['water_plant'] / 1e3), c(s['water'] / 1e3 / TROLLEY_T), c(s['water_plant'] / 1e3 / TROLLEY_T), c(s['o2'] / 1e3)))
    log('      electricity to split %.2f TWh (%.0f kWh/kg) and to liquefy %.2f TWh (%.1f kWh/kg, plants that exist) or %.2f TWh (%.1f kWh/kg, a design study).' % (
        s['split'] / 3.6e15, r45.ELEC_KWH, s['liq'] / 3.6e15, liq, sb['liq'] / 3.6e15, r45.LIQ_H2_BEST))
    e = s['split'] + s['liq']
    log('      Together %.2f TWh: %.0f days at 1 GW, %.1f days at 10 GW, or %.1f hours of the ring\'s 900 GW of surplus (Chapter 8).' % (e / 3.6e15, e / 1e9 / 86400.0, e / 1e10 / 86400.0, e / 900e9 / 3600.0))
    log('   The water for the hydrogen fill is %.2f times the mass of the nitrogen fill by the chemistry, %.2f times as plants use it.  So by what has to come up the' % (s['water'] / (fn['ring_t'] * 1e3), s['water_plant'] / (fn['ring_t'] * 1e3)))
    log('   anchor lines, a hydrogen loop and a nitrogen loop of the same cross-section ask about the same, and the hydrogen loop asks for power as well.')
    log('   WHEN: once, before the first launch.  The stator has to be cooled down as well as filled.  The heat taken out of its metal in that cool-down is the')
    log('   plants\' work and uses up no cryogen.  NOT RUN: the cool-down, and how the liquid is moved along the loop from the places where it comes up.')
    log()
    log('3. THE MAKE-UP FOR LEAKAGE IN A YEAR (Q2).  Looked up: the LHC, %.1f km of helium at 1.9 K, lost %.0f %% of its %.0f t in 2010, %.0f %% in 2011 and %.0f %% in 2012 after' % (
        LHC_HE['length_km'], 100 * LHC_HE['lost']['2010'], LHC_HE['inventory_t'], 100 * LHC_HE['lost']['2011'], 100 * LHC_HE['lost']['2012']))
    log('   a campaign to find its leaks [G7].  CERN\'s later figure of 10 % a year was seen only in a search result [UNVERIFIED, G8].  That is helium, which leaks more')
    log('   easily than any other gas, and part of it was lost in operation and not through leaks.  A figure for a long nitrogen or hydrogen loop: NOT FOUND.  The')
    log('   Essen cable does not count: it boils 68 kg of nitrogen an hour away on purpose, as its way of cooling [G9].  NASA\'s launch sites lost about half of the')
    log('   hydrogen they bought, to boil-off, chill-down and venting, not to leaks [G11].  So the leak is carried as a share of the fill in a year, for a range.')
    log('   %-46s | %12s %10s %8s | %12s %10s %10s %8s %10s' % ('share of the fill lost in a year', 'nitrogen t', 't a day', 'loads', 'hydrogen t', 't a day', 'water t', 'loads', 'mean MW'))
    log('   %-46s | %12s %10s %8s | %12s %10s %10s %8s %10s' % ('', 'a year', '', 'a day', 'a year', '', 'a day', 'a day', ''))
    leaks = {}
    for name, x in LEAKS:
        n_y = fn['ring_t'] * x; h_y = fh['ring_t'] * x
        sp = supply(h_y * 1e3 / 365.25, liq)
        mw = (sp['split'] + sp['liq']) / 86400.0 / 1e6
        leaks[name] = dict(x=x, n2_t_year=n_y, n2_t_day=n_y / 365.25, n2_loads_day=n_y / 365.25 / TROLLEY_T, h2_t_year=h_y, h2_t_day=h_y / 365.25, water_t_day=sp['water_plant'] / 1e3,
                           water_loads_day=sp['water_plant'] / 1e3 / TROLLEY_T, MW=mw)
        log('   %-46s | %12s %10.1f %8.2f | %12s %10.2f %10.1f %8.2f %10.1f' % (name, c(n_y), n_y / 365.25, n_y / 365.25 / TROLLEY_T, c(h_y), h_y / 365.25, sp['water_plant'] / 1e3, sp['water_plant'] / 1e3 / TROLLEY_T, mw))
    log('   (water as plants use it, %.1f kg for a kg of hydrogen; mean MW: to split and to liquefy the make-up, spread over the year.)' % r45.WATER_PLANT)
    log()
    cpn = (interp(N2_LIQ, 72.0)[1] - interp(N2_LIQ, 68.0)[1]) / 4.0
    cph = (interp(H2_LIQ, 21.0)[1] - interp(H2_LIQ, 19.0)[1]) / 2.0
    log('4. THE FILL AS A STORE OF HEAT (Q3).  The book: a design launch leaves %.0f MJ in the stator\'s tape at each site, %.0f MJ with the braking, and "how far the' % (BOOK['site_launch_MJ'], BOOK['site_launch_brake_MJ']))
    log('   nitrogen warms while that heat waits to be removed has not been worked out" (Chapter 14).  With this fill it can be.  Liquid nitrogen takes %.2f kJ/kg for' % (cpn / 1e3))
    log('   each kelvin near 70 K, liquid hydrogen %.2f kJ/kg near 20 K [NIST].  For each cubic meter and kelvin that is %.2f MJ for nitrogen and %.2f MJ for hydrogen.' % (cph / 1e3, cpn * interp(N2_LIQ, 70.0)[0] / 1e6, cph * interp(H2_LIQ, 20.0)[0] / 1e6))
    have = 'site_launch_brake_MJ' in J
    Q70 = float(J.get('site_launch_brake_MJ', BOOK['site_launch_brake_MJ'])) * 1e6
    Q20 = float(J.get('site_launch_brake_MJ_20K', Q70 / 1e6)) * 1e6
    Qw = float(J.get('worst_site_launch_brake_MJ', 0.0)) * 1e6
    if have:
        log('   THE HEAT OF A LAUNCH HERE IS THE STATOR HELPER\'S (stator_key.json, a run in time of each turn as a bundle of tapes; tape: %s):' % str(J.get('tape', 'not named'))[:90])
        log('   %.1f MJ at a site as a mean for the design launch with its braking at 70 K, %.1f MJ at the worst site, and %.1f MJ as a mean at 20 K.' % (Q70 / 1e6, Qw / 1e6, Q20 / 1e6))
    else:
        log('   THE HEAT OF A LAUNCH HERE IS STILL THE STAND-IN: the book\'s %.0f MJ, for both cryogens.  stator_key.json has no site_launch_brake_MJ.' % (Q70 / 1e6))
    store = {}
    log('   %-20s %12s %16s | %22s | %s' % ('', 't at a site', 'MJ for a kelvin', 'warms by, in one launch', 'room before it boils or freezes'))
    for name, T, tab, top, why, Q in (('nitrogen at 70 K', 70.0, N2_LIQ, 77.0, 'to 77 K', Q70), ('nitrogen at 65 K', 65.0, N2_LIQ, 77.0, 'to 77 K', Q70),
                                      ('hydrogen at 20 K', 20.0, H2_LIQ, 24.0, 'to 24 K; it boils at %.1f K under 0.3 MPa' % H2_SAT_03, Q20)):
        rho, h0 = interp(tab, T)
        mass = rho * ch * site
        cp = (interp(tab, T + 1.0)[1] - interp(tab, T - 1.0)[1]) / 2.0

        def warms(Qx):
            Tx = T
            for _ in range(4000):                            # warm the liquid step by step with its own looked-up enthalpy
                if (interp(tab, Tx)[1] - h0) * mass >= Qx or Tx >= max(tab):
                    break
                Tx += 0.005
            return Tx - T, (interp(tab, Tx)[1] - h0) * mass < Qx
        dT, boils = warms(Q)
        room = (interp(tab, top)[1] - h0) * mass
        store[name] = dict(mass_t=mass / 1e3, MJ_K=mass * cp / 1e6, Q_MJ=Q / 1e6, dT=dT, boils=boils, room_MJ=room / 1e6, launches=room / Q)
        extra = ''
        if Qw and T >= 63.0:
            dTw, bw = warms(Qw)
            store[name].update(dT_worst=dTw, launches_worst=room / Qw)
            extra = '; at the worst site %.2f K, %.1f launches' % (dTw, room / Qw)
        log('   %-20s %12.2f %16.2f | %22s | %.0f MJ %s: %.1f launches with their braking%s' % (name, mass / 1e3, mass * cp / 1e6, 'past its room' if boils else '%.2f K (%.1f MJ)' % (dT, Q / 1e6), room / 1e6, why, room / Q, extra))
    log('   So the fill is the buffer that lets a plant work at its mean load.  Volume for volume, liquid nitrogen holds %.1f times the heat for each kelvin that' % (cpn * interp(N2_LIQ, 70.0)[0] / (cph * interp(H2_LIQ, 20.0)[0])))
    log('   liquid hydrogen does, and it has 7 K of room where hydrogen has 4 K.')
    log()
    log('5. DO THE FACTORIES KEEP UP?  By power, yes, by a wide margin, for either cryogen: the hydrogen fill is %.1f hours of the ring\'s surplus, and the make-up' % (e / 900e9 / 3600.0))
    log('   at a tenth of the fill a year is %.0f MW.  What is scarce is the lift up the anchor lines.  The nitrogen fill is %s trolley loads and the water for' % (leaks['a tenth of the fill [ASSUMED]']['MW'], c(fn['loads'])))
    log('   the hydrogen fill %s to %s.  And the place: one factory at the loading place has to send its make-up %s km each way through the loop itself.' % (
        c(s['water'] / 1e3 / TROLLEY_T), c(s['water_plant'] / 1e3 / TROLLEY_T), c(L_RING / 2e3)))
    log('   With nitrogen the make-up is a load that the anchor lines carry up anywhere around the ring.  With hydrogen it is water, to wherever a factory stands.')
    log()
    log('C4. HYDROGEN IN A LOOP OF THIS LENGTH: the metals and the joints.  Looked up, not worked out here; the report has the sources (G14 to G17).')
    log('   - The metals used for liquid hydrogen are the austenitic stainless steels of the 300 series (304, 304L, 316, 316L) and aluminum alloys.  Sandia: aluminum')
    log('     alloys have "low sensitivity to hydrogen" and no temperature at which they turn brittle; ferritic and martensitic nickel steels are not used below 76 K.')
    log('   - Embrittlement needs hydrogen to get into the metal.  Sandia: cold "greatly limit[s] hydrogen diffusion"; the loss of ductility from hydrogen gas outside')
    log('     the metal is largest between 150 and 230 K for 304 and 304L, and negligible below 100 K.  So the worst place is not the 20 K pipe.  It is every part of')
    log('     the loop that sits between 150 K and room temperature with hydrogen in it: warm ends of transfer lines, vents, relief valves, compressors, the bladder\'s')
    log('     fittings, and the whole loop each time it is warmed up.')
    log('   - Hydrogen that is already in the metal still counts at 20 K: 304L charged with hydrogen beforehand lost ductility down to 20 K; a 316 steel of 2026 lost')
    log('     about 10 % of its strength and 40 to 50 % of its ductility at 20 K when charged, and kept about 30 % reduction of area.')
    log('   - 316 with nickel at the high end of its range resists best (Sandia).  Welds: electron beam and gas tungsten arc welds in 316 were not affected by')
    log('     high-pressure hydrogen in tension; welded 316L disks with 8.5 % ferrite burst at 15 to 20 % lower pressure in hydrogen than in helium.')
    log('   - What is NOT KNOWN (Sandia calls it a "notable gap"): slow fracture at low temperature, which is the test that stands for decades in a loop.')
    log('   - Joints: NOT FOUND as a looked-up leak figure for welded against flanged or bayonet joints in hydrogen.  The LHC\'s loss fell by half when its leaks')
    log('     were hunted, which says that joints and valves, not walls, are where a long loop loses its gas.')
    jsave(dict(channel_m2=ch, channel_source=src, site_m=site, n_sites=n_sites, fills=fills, first_fill=dict(nitrogen_t=fn['ring_t'], nitrogen_loads=fn['loads'], hydrogen=s, hydrogen_design_liq_J=sb['liq'], TWh=e / 3.6e15,
               hours_of_surplus=e / 900e9 / 3600.0), leaks=leaks, store=store, heat_is_helpers=have, cp_n2=cpn, cp_h2=cph, lhc_he_kgm=he_kgm, stator_key=J), 'partC34.json')
    log.close()


# ----------------------------------------------------------------------------------------------------------------------
# PART D items 1 and 2: the coils at the loading place
# ----------------------------------------------------------------------------------------------------------------------
D_T = (70.0, 65.0, 30.0, 20.0)
D_COOL = {70.0: ('nitrogen', False), 65.0: ('nitrogen pumped down', False), 30.0: ('helium gas, nitrogen shield', True), 20.0: ('hydrogen, nitrogen shield', True)}
R44_ROW = 'the repository\'s 70 K file, nitrogen (round 44\'s row)'


def best_sled_tape():
    """The best measured tape for the sled's magnets that face the floor: 20 K, their own field, lowest over the angles."""
    f = floors('casing 70 K')[0]
    return tm.best(20.0, math.sqrt(RATE) * f['Bs'], None)[0][0]


def d_rows():
    """Every floor of Part D: round 44's row, and for each temperature the Theva AP tape and the best measured tape,
    each in three directions of the field.  The best tape is chosen by sizing the three that carry most at the floor's
    field (lowest over the angles) and taking the lightest floor."""
    if 'drows' in _KEEP:
        return _KEEP['drows']
    rows = {}
    r0 = floor_all('casing 70 K', False)
    rows[R44_ROW] = r0
    turn_A = (r0['I_heavy'], r0['I_light'])                 # what a turn carries in round 44's 70 K floor
    sled_th, sled_best = mname('theva_ap', 20.0), mname(best_sled_tape(), 20.0)
    picks = {}
    for T in D_T:
        cool, shield = D_COOL[T]
        th = floor_all(mname('theva_ap', T), shield, sled=sled_th)
        cands = [k for k, _ in tm.best(T, th['B_size'], None)[:3]]
        sized = [(floor_all(mname(k, T), shield, sled=sled_best), k) for k in cands]
        sized = [q for q in sized if q[0] is not None]
        bk = min(sized, key=lambda q: q[0]['t'])[1]
        picks[T] = dict(best=bk, tried={k: q['t'] for q, k in sized}, ranking=[(k, v) for k, v in tm.best(T, th['B_size'], None)[:5]])
        for who, key, sled in (('theva', 'theva_ap', sled_th), ('best', bk, sled_best)):
            for ang, dname in DIRS:
                o = floor_all(mname(key, T, ang), shield, sled=sled)
                if o is None:
                    continue
                o.update(who=who, direction=dname, cool=cool, carried=(ang is None))
                if T < 63.0:
                    o['slit'] = floor_all(mname(key, T, ang), shield, sled=sled, turn_A=turn_A)
                rows['%s|%g|%s' % (who, T, 'low' if ang is None else '%g' % ang)] = o
    _KEEP['drows'] = (rows, picks, turn_A, sled_th, sled_best)
    return _KEEP['drows']


def pw(o):
    """The row whose heat and power are carried: with the tape slit for round 44's turn currents where the winding is cold."""
    return o.get('slit', o)


def part_d12():
    log = Log('partD12_loading_place.txt')
    m = mixed()
    rows, picks, turn_A, sled_th, sled_best = d_rows()
    r0 = rows[R44_ROW]
    f0, f0b = floors('casing 70 K')
    mg = math.sqrt(RATE)
    log('Part D items 1 and 2.  The coils at the loading place.  On the casing, at the loading place only: superconducting coils in the floor, %.0f m long.  They push' % (L_SLED + m['x2']))
    log('outward on magnets under the sled and carry its weight from rest to %.0f m/s, where the ladders in the walls have taken it over.  The floor is round 44' % r44.E_V2)
    log('Part E\'s: 8 m wide, a pole every 2 m, its current held by its supply.  Heavy floor under the craft\'s 240 m and the %.0f m it runs (%.0f m), light floor under' % (m['x2'], m['heavy_m']))
    log('the other %.0f m of sled.  The weight on it: %.0f kN on each meter under the craft, %.2f kN under the rest.  FORMULA Q7 and Q15 on round 44\'s floor() and its' % (m['light_m'], f0['q'] / 1e3, f0b['q'] / 1e3))
    log('looked-up figures; no run in time.')
    log()
    log('THE TAPES (the brief\'s sections of 16 December).  Every winding is sized on the THEVA Pro-Line Advanced Pinning tape (Paul\'s ruling), from the complete measured')
    log('dataset, and beside it on the best measured tape at the winding\'s own temperature, field and field direction.  The data is the Robinson database\'s, one')
    log('sample of each tape, read through tools/tapes_measured.py with source=\'measured\': nothing is carried beyond what was measured.  Every tape is given')
    log('round 37\'s thickness and round 43\'s %.1f g for a meter of 12 mm [ASSUMED the same for every maker; the module holds no thicknesses].' % (r44.TAPE_G * 1e3))
    log()
    # ---- the check row
    per = 2 * (f0['W'] + 0.2)
    log('0. THE CHECK: ROUND 44\'S ROW.  With the repository\'s 70 K file (Tape42(70, \'ap\')) the tool still gives %.0f and %.1f kg on each meter, %.0f t, and %.0f kW by' % (r0['kg_heavy'], r0['kg_light'], r0['t'], per * r44.MLI_WARM * (L_SLED + m['x2']) / 1e3))
    log('   Part E\'s own count (round 44: 168, 10.5, 290 t, 178 kW).  That file is rows of the database\'s Theva AP sample (%s): at each field the lower of' % tm.TAPES['theva_ap']['sample'].split(' (')[0])
    t42 = r42.Tape42(70, 'ap')
    Bz = r0['B_size']
    v = [t42(Bz)] + [tm.tape12('theva_ap', 70.0, a, 'measured')(Bz) for a in (0.0, 90.0, None)]
    log('   the across and the along value (partCHK item 9).  At the floor\'s %.2f T it has %.0f A for 12 mm; the sample has %.0f across, %.0f along and %.0f at its' % (Bz, v[0], v[1], v[2], v[3]))
    log('   lowest angle.  So round 44\'s row is %.0f %% light against the lowest over the angles.' % (100 * (v[0] / v[3] - 1)))
    log()
    # ---- the field and its direction
    wp = winding_parts(f0)
    ang_max = math.degrees(math.atan2(wp['other'], wp['across']))
    log('1. THE FIELD AT THE TAPE, AND ITS DIRECTION, as round 44\'s floor has them.  Round 44 sizes each winding at the largest field anywhere in it: the winding\'s own')
    log('   field and the sled\'s magnets\' field on top, added as magnitudes.  It gives the tape a field and no direction.  Under the craft: %.2f T of the winding\'s own' % wp['largest'])
    log('   and %.2f T from the sled\'s magnets, %.2f T, and %.2f T with the %.2f in hand on the pull (the root of it on each current).  Under the rest: %.2f T.' % (wp['other'], f0['Bt'], mg * f0['Bt'], RATE, mg * f0b['Bt']))
    log('   The winding\'s own largest field is at the edge of the coil side, and there it points straight through the coil side\'s thickness (%.2f T; along the' % wp['at_largest_across'])
    log('   width it is %.2f T at the most, at the faces).  For tapes that lie flat in the coil side [ASSUMED], that is the field ACROSS the tape, 0 degrees in the' % wp['along'])
    log('   database\'s convention.  If all of the sled\'s %.2f T lay along the tape, the field would stand %.0f degrees from across.  The Theva tape\'s lowest value is' % (wp['other'], ang_max))
    log('   near 30 degrees.  So the lowest value over all angles is the safe figure, and it is the one CARRIED.  Across and along are given beside it.')
    log('   Every field here is inside the measured data (the samples are measured to 8 T).  Nothing in Part D is beyond the data.')
    log()
    # ---- the tapes at the floor's field
    log('2. WHICH TAPE IS BEST AT THE FLOOR\'S FIELD (lowest over the angles, A for each cm of width, MEASURED on one sample of each):')
    for T in D_T:
        pk = picks[T]
        log('   %4.0f K, %.2f T: %s.  Theva AP: %.0f.' % (T, rows['theva|%g|low' % T]['B_size'], ', '.join('%s %.0f' % (tape_label(mname(k, T)), vv) for k, vv in pk['ranking'][:4]), tm.ic_cm('theva_ap', T, rows['theva|%g|low' % T]['B_size'], None)))
        log('           the three best sized as floors: %s.  Carried as the best: %s (sample %s).' % (', '.join('%s %.1f t' % (k, t_) for k, t_ in pk['tried'].items()), tape_label(mname(pk['best'], T)), tm.TAPES[pk['best']]['sample'].split(' (')[0]))
    log('   The light floor under the rest of the sled lies in %.2f T; the choice is made on the whole floor\'s tonnes, and the same tape is best there too.' % (mg * f0b['Bt']))
    log('   Each is ONE sample.  The Faraday Factory sample is exceptional: another Faraday Factory tape in the literature carries about a third as much at 20 K')
    log('   (tapes_ready.json).  So "best" means the best sample that has been measured, and a tape bought to that name may carry less.')
    log()
    # ---- the floors
    log('3. THE FLOOR ON EACH TAPE.  Each winding sized as round 44 sizes it: for %.2f times the load, at half of the tape\'s limit at the field it then lies in.' % RATE)
    log('   %.0f kA-turns in a coil side under the craft and %.0f under the rest, at every temperature.  kg/m: the track with its formers and cold box, %.1f times the tape.' % (f0['NIt'] / 1e3, f0b['NIt'] / 1e3, EXTRA))
    log('   %-7s %-34s %-24s | %6s %8s | %8s %8s | %8s %8s | %8s %8s | %s' % ('', 'tape', 'direction of the field', 'T', 'A/12mm', 'kg/m', 'kg/m', 'tape kg', 'tape kg', 'floor', 'tape', ''))
    log('   %-7s %-34s %-24s | %6s %8s | %8s %8s | %8s %8s | %8s %8s | %s' % ('', '', '', '', 'limit', 'heavy', 'light', 'heavy', 'light', 't', 't', ''))
    log('   %-7s %-34s %-24s | %6.2f %8.0f | %8.1f %8.2f | %8.1f %8.2f | %8.1f %8.1f | %s' % ('70 K', r0['label'], 'lower of across, along', r0['B_size'], r0['Ic12'], r0['kg_heavy'], r0['kg_light'], r0['tape_heavy'], r0['tape_light'],
                                                                                              r0['t'], r0['tape_t'], 'the check'))
    for T in D_T:
        for who in ('theva', 'best'):
            for ang, dname in DIRS:
                o = rows.get('%s|%g|%s' % (who, T, 'low' if ang is None else '%g' % ang))
                if o is None:
                    continue
                log('   %-7s %-34s %-24s | %6.2f %8.0f | %8.1f %8.2f | %8.1f %8.2f | %8.1f %8.1f | %s%s' % ('%.0f K' % T, o['label'], dname, o['B_size'], o['Ic12'], o['kg_heavy'], o['kg_light'], o['tape_heavy'], o['tape_light'],
                                                                                                    o['t'], o['tape_t'], 'CARRIED, ' if o['carried'] else '', o['status']))
    log('   (T: the field the heavy floor\'s tape is sized at; A/12mm: the tape\'s limit there, of which half is used.  The casing over the same %.1f km is 130,560 t.)' % ((L_SLED + m['x2']) / 1e3))
    log()
    # ---- the heat
    a0_ = rows['theva|70|low']
    log('4. THE HEAT INTO THE COLD, for the whole 10.9 km, on the carried rows, with the warm side at 300 K as round 44 has it.  Cold box %.1f m2 on each meter (round 44' % a0_['heavy']['area'])
    log('   Part C\'s count; Part E counted 16.4).  Insulation %.1f W/m2 to 70 K, %.2f W/m2 from a 70 K shield to the winding.  Posts of glass and epoxy for %.2f times the' % (r44.MLI_WARM, r44.MLI_COLD, RATE))
    log('   weight at %.0f MPa, %.2f m long.  A pair of leads for each 25 m, each at %.0f W for a kiloampere of one turn\'s current.  The heat does not rest on the tape' % (r44.STRAP_STRESS / 1e6, r44.STRAP_LEN, r44.LEAD_W_KA))
    log('   except through the leads: a tape that carries more has fewer turns with more current in each.  So the cold windings (30 and 20 K) are given twice:')
    log('   with a lead for each turn as sized, and with the tape SLIT so that a turn carries what it carries in round 44\'s 70 K floor (%.0f A under the craft, %.0f A' % turn_A)
    log('   under the rest).  The slit rows are the ones carried.  Compressor power by the book\'s rule (5 % of the ideal, radiators at 400 K) and by the plants\'')
    log('   looked-up share of the ideal with the heat given up at 400 K.  At 65 K the plants\' share is taken as at 70 K [ASSUMED].')
    log('   %-7s %-32s %-28s | %8s %8s | %8s %8s %8s | %10s %9s | %9s %10s' % ('', 'tape (lowest over the angles)', 'cryogen', 'A, turn', 'A, turn', 'box kW', 'posts kW', 'leads kW', 'at 70 K kW', 'at T, kW', 'book, MW', 'plants, MW'))
    log('   %-7s %-32s %-28s | %8s %8s | %8s %8s %8s | %10s %9s | %9s %10s' % ('', '', '', 'heavy', 'light', '', '', '', '(65 at 65)', '', '', ''))

    def heat_line(T, o, cool, note=''):
        log('   %-7s %-32s %-28s | %8.0f %8.0f | %8.1f %8.2f %8.1f | %10.1f %9.2f | %9.2f %10.2f%s' % ('%.0f K' % T, o['label'][:32], cool, o['I_heavy'], o['I_light'], (o['box'] + o['box_T']) / 1e3, (o['straps'] + o['straps_T']) / 1e3,
                                                                                                 o['leads'] / 1e3, o['q70'] / 1e3, o['qT'] / 1e3, o['book'] / 1e6, o['plants 400'] / 1e6, note))
    heat_line(70.0, r0, 'nitrogen', '   the check row')
    for T in D_T:
        for who in ('theva', 'best'):
            o = rows['%s|%g|low' % (who, T)]
            heat_line(T, o, o['cool'], '' if T >= 63.0 else '   a lead for each turn as sized')
            if 'slit' in o:
                heat_line(T, o['slit'], o['cool'] + ', slit', '   CARRIED')
    log('   (box: the insulation\'s leak, to the shield and from the shield to the winding together; "at T": taken out at the winding\'s own temperature.)')
    log()
    # ---- which is better
    log('5. WHICH IS BETTER FOR THE FLOOR, HYDROGEN OR NITROGEN, AND BY HOW MUCH.  Carried rows: lowest over the angles; the cold windings slit.')
    log('   %-7s %-32s %-28s | %9s %9s %12s | %10s %10s' % ('', 'tape', 'cryogen', 'floor, t', 'tape, t', 'tape, km', 'plants, MW', 'book, MW'))
    comp = {}
    for T in D_T:
        for who in ('theva', 'best'):
            o = rows['%s|%g|low' % (who, T)]
            q = pw(o)
            comp['%s|%g' % (who, T)] = dict(label=o['label'], tape=o['tape'], T=T, t=o['t'], tape_t=o['tape_t'], km=o['tape_t'] * 1e3 / r44.TAPE_G / 1e3, plants_MW=q['plants 400'] / 1e6, book_MW=q['book'] / 1e6, q70=q['q70'], qT=q['qT'])
            log('   %-7s %-32s %-28s | %9.1f %9.1f %12s | %10.2f %10.2f' % ('%.0f K' % T, o['label'][:32], o['cool'], o['t'], o['tape_t'], c(o['tape_t'] * 1e3 / r44.TAPE_G / 1e3), q['plants 400'] / 1e6, q['book'] / 1e6))
    verdict = {}
    for who, words in (('theva', 'ON THE THEVA AP TAPE'), ('best', 'ON THE BEST MEASURED TAPE OF EACH TEMPERATURE')):
        n, h, n65 = comp['%s|70' % who], comp['%s|20' % who], comp['%s|65' % who]
        verdict[who] = dict(n2_t=n['t'], h2_t=h['t'], n2_tape_t=n['tape_t'], h2_tape_t=h['tape_t'], saved_tape_t=n['tape_t'] - h['tape_t'], saved_km=n['km'] - h['km'], more_plants_MW=h['plants_MW'] - n['plants_MW'],
                            more_book_MW=h['book_MW'] - n['book_MW'], n2_tape=n['label'], h2_tape=h['label'])
        log('   %s (%s at 70 K, %s at 20 K): on hydrogen the floor is %.0f t in place of %.0f t and its tape %.1f t in place of %.0f t.' % (words, n['label'], h['label'], h['t'], n['t'], h['tape_t'], n['tape_t']))
        log('      That is %.0f t of tape less, %s km of 12 mm tape, for %.2f MW more compressor power by the plants\' figures (%.1f MW more by the book\'s rule).' % (n['tape_t'] - h['tape_t'], c(n['km'] - h['km']), h['plants_MW'] - n['plants_MW'], h['book_MW'] - n['book_MW']))
        log('      Nitrogen pumped down to 65 K: %.0f t of floor, %.0f t of tape, %.2f MW.' % (n65['t'], n65['tape_t'], n65['plants_MW']))
    x = comp['best|70']['tape_t'] / comp['theva|20']['tape_t']
    log('   Across the tapes: the Theva AP tape on hydrogen at 20 K (%.1f t of tape) is still %.1f times lighter in tape than the best measured tape on nitrogen at 70 K' % (comp['theva|20']['tape_t'], x))
    log('   (%.0f t).  So the cryogen counts for more than the maker.  The reading of the first run stands on every tape: hydrogen at 20 K behind a nitrogen shield' % comp['best|70']['tape_t'])
    log('   saves about nine tenths of the tape, for about a megawatt more compressor power.  What changed is the size of the nitrogen floor: on the lowest angle of')
    log('   the Theva AP sample it is %.0f t with %.0f t of tape, where round 44\'s file gave %.0f t and %.0f t.' % (comp['theva|70']['t'], comp['theva|70']['tape_t'], r0['t'], r0['tape_t']))
    log('   What the launches add: the floor\'s current is run up and down once for each start, and the sled\'s magnets cross it at under %.0f m/s.  NOT RUN.' % r44.E_V2)
    log()
    # ---- the cryogen in the floor
    log('6. THE CRYOGEN THAT FILLS THE FLOOR (Q1).  The cold box\'s own cross-section of liquid is not designed.  Bracketed [ASSUMED]; it does not rest on the tape:')
    fill = {}
    for cname, cs in FLOOR_CH:
        vol = cs * (L_SLED + m['x2'])
        fill[cname] = dict(m3=vol, n2_t=vol * interp(N2_LIQ, 70.0)[0] / 1e3, h2_t=vol * interp(H2_LIQ, 20.0)[0] / 1e3)
        log('   %-44s %7.0f m3: %7.1f t of nitrogen at 70 K, or %6.2f t of hydrogen at 20 K (and the shield\'s nitrogen on top of that).' % (cname + ':', vol, fill[cname]['n2_t'], fill[cname]['h2_t']))
    log('   It goes round in a loop through the loading place\'s plant and is not used up.')
    log()
    # ---- item 2: the warm casing
    log('D2. THE WARM CASING UNDER THE COILS.  Paul: the cable radiates heat under the track.  The book (Chapter 14, Figure 14.1): the cable is at 345 K and the casing')
    log('   wall at 335 K on the first day of the deployment; at the end the cable is at 261 K and the wall at 254 K.  The cable is inside the casing.  It radiates')
    log('   to the inside of the wall, and the wall gives that heat to its own radiators (the warm loop).  What the floor\'s cold box sees is the wall under it.')
    log('   HOW THE LEAK GOES WITH THE WARM WALL\'S TEMPERATURE (looked up, not assumed).  The LHC\'s formula for its 30 layers [Parma 2014, Eq. 30] has a radiation')
    log('   part that goes as the fourth powers of the two temperatures and a conduction part that goes as their mean times their difference (Q4).  The posts: the')
    log('   conductivity of glass and epoxy summed to the wall\'s temperature (NIST\'s fit to 300 K; held at its 300 K value above that [ASSUMED]) (Q5).  The leads:')
    log('   the root of the difference of the squares of the two end temperatures (Q6); the supply\'s end is taken to stay at 300 K [ASSUMED].')
    log('   %-42s %8s | %12s %12s %12s' % ('the wall under the floor', 'K', 'insulation', 'posts', 'a lead'))
    scale = {}
    for name, Tw in BOOK['wall']:
        scale[name] = dict(Tw=Tw, mli=f_mli(Tw, 70.0), post=(r44.K_INT[70.0] + strap_shift(Tw)) / r44.K_INT[70.0], lead=lead(Tw, 77.0) / lead(300.0, 77.0))
        log('   %-42s %8.0f | %11.2f x %11.2f x %11.2f x' % (name, Tw, scale[name]['mli'], scale[name]['post'], scale[name]['lead']))
    log('   (times the figure at 300 K, to a cold side at 70 K.)')
    log('   THE FLOOR\'S LEAK AGAIN, on the Theva AP tape (lowest over the angles): on nitrogen at 70 K, and on hydrogen at 20 K behind its shield with the tape slit.')
    log('   The best tapes\' floors differ from these through the leads only: %.0f kW more at 70 K, nothing at 20 K once slit.  "Under only": the under face and the posts see the wall,' % ((rows['best|70|low']['leads'] - rows['theva|70|low']['leads']) / 1e3))
    log('   the upper face and the sides stay at 300 K.  "All around": every face sees that temperature.  What the upper face really sees is NOT KNOWN from the book.')
    log('   %-42s | %27s | %27s' % ('', 'Theva AP at 70 K, nitrogen', 'Theva AP at 20 K, hydrogen'))
    log('   %-42s | %8s %8s %9s | %8s %8s %9s' % ('the wall under the floor', 'under', 'all', 'plants MW', 'under', 'all', 'plants MW'))
    log('   %-42s | %8s %8s %9s | %8s %8s %9s' % ('', 'only, kW', 'round', '(under)', 'only, kW', 'round', '(under)'))
    wall = {}
    for name, Tw in BOOK['wall']:
        r = {}
        for key, T, kw in (('n2', 70.0, dict()), ('h2', 20.0, dict(turn_A=turn_A))):
            tr = mname('theva_ap', T)
            u = floor_all(tr, True, Tw_under=Tw, sled=sled_th, **kw); al = floor_all(tr, True, Tw_under=Tw, Tw_over=Tw, sled=sled_th, **kw)
            r[key] = dict(under_kW=(u['q70'] + u['qT']) / 1e3, all_kW=(al['q70'] + al['qT']) / 1e3, plants_MW=u['plants 400'] / 1e6, book_MW=u['book'] / 1e6, qT_kW=u['qT'] / 1e3)
        wall[name] = dict(Tw=Tw, **r)
        log('   %-42s | %8.0f %8.0f %9.2f | %8.0f %8.0f %9.2f' % ('%s, %.0f K' % (name, Tw), r['n2']['under_kW'], r['n2']['all_kW'], r['n2']['plants_MW'], r['h2']['under_kW'], r['h2']['all_kW'], r['h2']['plants_MW']))
    w0 = wall['round 44\'s figure']['n2']; w1 = wall['the wall on the first day']['n2']; w2 = wall['the wall at the end of the deployment']['n2']
    log('   (the hydrogen floor\'s heat at 20 K itself is %.1f kW in every row, because the shield stands between it and the wall.)' % wall['round 44\'s figure']['h2']['qT_kW'])
    log('   So the wall of the first day would raise the floor\'s leak from %.0f kW to %.0f kW, and the wall of the working ring lowers it to %.0f kW.  The 335 K belongs' % (w0['under_kW'], w1['under_kW'], w2['under_kW']))
    log('   to the first days of the deployment, when nothing is launched.  After the deployment the wall is at 254 K, colder than round 44\'s 300 K.  Launches warm the')
    log('   cable by about half a degree at fourteen a day (Chapter 7).  So the cable\'s heat does not load the floor\'s cold: the warm loop takes it first.')
    log('   The stator\'s cryostat is the other helper\'s; the three factors in the table above are what applies to it.')
    carried = dict(n2_theva=pw(rows['theva|70|low']), h2_theva=pw(rows['theva|20|low']), n2_best=pw(rows['best|70|low']), h2_best=pw(rows['best|20|low']))
    jsave(dict(rows=rows, picks=picks, turn_A=turn_A, comp=comp, verdict=verdict, carried=carried, field=dict(parts=wp, B=f0['Bt'], B_size=mg * f0['Bt'], B_size_light=mg * f0b['Bt'], angle_at_most=ang_max),
               fill=fill, scale=scale, wall=wall, heavy_m=m['heavy_m'], light_m=m['light_m'], floor_m=L_SLED + m['x2'], sled_tapes=dict(theva=sled_th, best=sled_best),
               citations={k: tm.TAPES[k]['citation'] for k in sorted(set(o['tape'] for o in rows.values() if o['tape'] in tm.TAPES))}, database=tm.DB_CITE), 'partD12.json')
    log.close()


# ----------------------------------------------------------------------------------------------------------------------
# PART E item 1: the sled
# ----------------------------------------------------------------------------------------------------------------------
E_RUNS = (('Cargo, 30 km/s over the casing', 30.5e3, 5000.0), ('Crewed limit of 3 g', 16.3e3, 5000.0), ('Transfer to the Moon', 10.5e3, 5000.0), ('Transfer to the Moon', 10.5e3, 500.0),
          ('Transfer to the Moon', 10.5e3, 50.0), ('Transfer to geosynchronous orbit', 9.8e3, 500.0))
LIGHT_KEY = 'Transfer to the Moon|500'          # the light launch carried into Parts E2 to E4 [chosen: Table 10.1 names the mission, not the mass]


def part_e1():
    log = Log('partE1_sled.txt')
    m = mixed()
    d, db = r45.ladder()
    H = r45.heat_in(d, db)
    A = H['all']
    q_motor = BOOK['sled_n2_t'] * 1e3 * N2['h_fg'] / (BOOK['sled_n2_minutes'] * 60.0)
    log('Part E item 1.  The sled.  On the sled: the bearing\'s magnets, which face the ladders in the two walls across the track (round 42: tape A at 20 K, %.0f kg on' % d['m_mag'])
    log('each meter under the craft, %.0f kg along the rest), the magnets that face the floor at the loading place (round 44 Part E: %.1f and %.1f kg on each meter),' % (db['m_mag'], m['E44']['fl']['m_sled'], m['E44']['flb']['m_sled']))
    log('and the motor\'s field coils (the book: at 77 K in nitrogen).  The mixed arrangement\'s sled is %.0f t, %.0f t loaded.  Every launch below is a run of' % ((m['sled_kgm'] * L_SLED + m['extra']) / 1e3, (m['sled_kgm'] * L_SLED + m['extra'] + M_SC) / 1e3))
    log('lsm_simulation.py with its braking (SIM).  The heat is round 45\'s heat_in() (FORMULA V2 there): it does not change with the launch, so what a launch boils')
    log('goes with its time (Q8).')
    log()
    log('1. THE HEAT INTO THE BEARING\'S MAGNETS (round 45, the whole sled): with no shield %.1f kW at 20 K; behind a nitrogen shield %.2f kW at 20 K and %.1f kW at the' % (A['bare'] / 1e3, A['cold'] / 1e3, A['shield'] / 1e3))
    log('   shield.  The motor\'s field coils: the book has 1.3 t of nitrogen boiled in the %.0f minutes of the design launch, which is %.1f kW at 77 K (FORMULA on the' % (BOOK['sled_n2_minutes'], q_motor / 1e3))
    log('   book\'s figure; the repository does not show where the 1.3 t comes from).')
    log()
    SK = sled_key()
    K50 = (SK or {}).get('rows', {}) if isinstance(SK, dict) else {}

    def heat_of(row):
        try:
            return dict(bare=float(row['heat_no_shield_kW']) * 1e3, cold=float(row['heat_to_20K_with_shield_kW']) * 1e3, shield=float(row['heat_to_shield_kW']) * 1e3, area=float(row['cold_surface_m2']))
        except (KeyError, TypeError, ValueError):
            return None
    A50 = heat_of(K50['carried']) if 'carried' in K50 else None
    A50b = heat_of(K50['best_tape']) if 'best_tape' in K50 else None
    A.setdefault('area', A.get('area'))
    sets = [('round 45\'s magnets (tape A at 20 K)', 'r45', A, None)]
    if A50 is not None:
        sets.append(('round 50\'s carried row (%s at 20 K, margin %.1f)' % (K50['carried'].get('tape', '?'), float(K50['carried'].get('margin', 0))), 'r50', A50, K50['carried']))
    if A50b is not None:
        sets.append(('round 50\'s best-tape row (%s at 20 K)' % K50['best_tape'].get('tape', '?'), 'r50b', A50b, K50['best_tape']))
    carry = 'r50' if A50 is not None else 'r45'
    AC = A50 if A50 is not None else A
    carry_label = sets[1][0] if A50 is not None else sets[0][0]
    if A50 is None:
        log('   WHICH MAGNETS THIS STANDS ON: round 45\'s, which are round 42\'s windings on tape A at 20 K (the Shanghai Superconductor figures of round 42).')
        if SK is None:
            log('   runs/round50_logs/sled_magnets_key.json was NOT THERE when this was run.')
        else:
            log('   runs/round50_logs/sled_magnets_key.json is there, but its carried row could NOT BE MAPPED (rows.carried with heat_no_shield_kW, heat_to_20K_with_shield_kW,')
            log('   heat_to_shield_kW and cold_surface_m2 were looked for).')
        log('   So every figure of Part E1 below, and of E2 to E4, is on round 45\'s magnets.')
    else:
        log('   WHICH MAGNETS THIS STANDS ON: ROUND 50\'S CARRIED ROW (runs/round50_logs/sled_magnets_key.json, made %s).  Paul has ruled the Theva AP tape and a' % str(SK.get('made', ''))[:60])
        log('   margin of 1.5 to 2.0.  Round 45\'s magnets (tape A at 20 K) are kept beside it as the comparison, and round 50\'s best-tape row as well.')
        log('   %-58s | %8s %8s %7s %6s | %9s %9s | %9s | %8s %8s %8s' % ('row', 'kg/m', 'magnets', 'T in', 'walls', 'loaded', 'launch +', 'cold', 'no shld', 'to 20 K', 'to shld'))
        log('   %-58s | %8s %8s %7s %6s | %9s %9s | %9s | %8s %8s %8s' % ('', 'craft', 't, sled', 'winding', '', 'sled, t', 'braking', 'm2', 'kW', 'kW', 'kW'))
        log('   %-58s | %8.0f %8.0f %7s %6s | %9s %9.1f | %9.0f | %8.1f %8.2f %8.1f' % ('round 45: round 42\'s magnets, tape A at 20 K, margin 1.25', d['m_mag'], (d['m_mag'] * ZONE + db['m_mag'] * (L_SLED - ZONE)) / 1e3, '%.1f' % d['B_peak'], '2',
                                                                                    c((m['sled_kgm'] * L_SLED + m['extra'] + M_SC) / 1e3), (m['D42']['minutes'] + m['D42']['b_min']), A['area'], A['bare'] / 1e3, A['cold'] / 1e3, A['shield'] / 1e3))
        for nm in ('carried', 'best_tape', 'theva_ap_inside_8T_4_walls', 'superpower_hm', 'theva_ap_margin_1.50'):
            r_ = K50.get(nm)
            h_ = heat_of(r_) if r_ else None
            if h_ is None:
                continue
            log('   %-58s | %8.0f %8.0f %7.2f %6s | %9s %9.1f | %9.0f | %8.1f %8.2f %8.1f   %s' % (('round 50 %s: %s, margin %s, %.1f m high' % (nm, r_.get('tape', '?'), r_.get('margin', '?'), float(r_.get('magnet_height_m', 0))))[:58],
                float(r_.get('magnets_kg_per_m', 0)), float(r_.get('magnets_t_whole_sled', 0)), float(r_.get('field_in_winding_T', 0)), r_.get('walls', '?'), c(float(r_.get('loaded_sled_t', 0))),
                float(r_.get('launch_and_braking_min', 0)), h_['area'], h_['bare'] / 1e3, h_['cold'] / 1e3, h_['shield'] / 1e3, 'CARRIED' if nm == 'carried' else ''))
        rc = K50['carried']
        log('   THE CARRIED ROW IS BEYOND THE MEASURED DATA: its winding lies in %.2f T, and the Theva AP sample is measured to 8 T.  Round 50\'s words for it: "%s".' % (float(rc.get('field_in_winding_T', 0)), str(rc.get('status', ''))[:150]))
        r4 = K50.get('theva_ap_inside_8T_4_walls')
        h4 = heat_of(r4) if r4 else None
        if h4 is not None:
            log('   The row that stays inside 8 T has four walls and %.1f times the cold surface: %s m2, %.1f kW at 20 K and %.1f kW at the shield (%.1f kW with no shield).' % (h4['area'] / A50['area'], c(h4['area']), h4['cold'] / 1e3, h4['shield'] / 1e3, h4['bare'] / 1e3))
        log('   The heat is the cryostats\' walls and the straps, as round 50 worked it out.  It is not worked out again here.')

    def r50_time(row, R):
        """The heaviest launch on this row's sled, in flight (s): round 50's own run of lsm_simulation.py read from its
        folder, with this tool's coast rule on its distances.  If the run's file is not found: round 50's launch and
        braking minutes with this tool's coast."""
        try:
            tag = os.path.basename(os.path.dirname(row['launch_log']))
            mm = re.match(r'v(\d+)_m(\d+)_s(\d+)_x(\d+)_b$', tag)
            logs = os.path.join(ROOT, os.path.dirname(os.path.dirname(os.path.dirname(row['launch_log']))))
            if mm is None or not os.path.exists(os.path.join(logs, 'md', tag, 'launch.txt')):
                raise KeyError(tag)
            keep = r40.LOGS
            try:
                r40.LOGS = logs
                L = r40.launch(float(mm.group(1)), mass_t=float(mm.group(2)), sled_kgm=float(mm.group(3)), extra_t=float(mm.group(4)), brake=True)
            finally:
                r40.LOGS = keep
            laps = (L['km'] + L['b_km']) * 1e3 / L_RING
            coast = (1.0 - laps % 1.0) * L_RING / (L['v_end'] or U_REL) / 60.0
            return dict(minutes=L['minutes'], b_min=L['b_min'], coast_min=coast, t_flight=(L['minutes'] + coast + L['b_min']) * 60.0, how='round 50\'s own run, read from %s' % row['launch_log'])
        except Exception:
            lm, bm = float(row.get('launch_min', R['minutes'])), float(row.get('braking_min', R['b_min']))
            return dict(minutes=lm, b_min=bm, coast_min=R['coast_min'], t_flight=(lm + R['coast_min'] + bm) * 60.0, how='round 50\'s launch and braking minutes with this tool\'s coast')
    log()
    log('2. THE LAUNCHES (SIM) and what each boils, ON %s.  "In flight": launch, the coast that brings the empty sled back to the loading place' % carry_label.upper())
    log('   it left (round 44 Part E item 3), and braking.  a: no shield, the vapor let go cold.  b: no shield, the vapor warmed to 70 K by the leak on its way out.')
    log('   c: a shield cooled with nitrogen.  Motor: the nitrogen that the field coils boil at the book\'s %.1f kW.' % (q_motor / 1e3))
    log('   %-34s %7s | %7s %7s %7s %8s %6s | %8s %8s %8s %8s | %8s' % ('mission (Table 10.1)', 'craft', 'launch', 'coast', 'braking', 'in flight', 'laps', 'a: H2', 'b: H2', 'c: H2', 'c: N2', 'motor N2'))
    log('   %-34s %7s | %7s %7s %7s %8s %6s | %8s %8s %8s %8s | %8s' % ('', 't', 'min', 'min', 'min', 'min', '', 'kg', 'kg', 'kg', 'kg', 'kg'))
    runs = {}
    for name, vs, mt in E_RUNS:
        R = run(vs, mt)
        t = (R['minutes'] + R['coast_min'] + R['b_min']) * 60.0
        t_nc = (R['minutes'] + R['b_min']) * 60.0
        R.update(t_flight=t, t_no_coast=t_nc, a45_no_coast=A['bare'] * t_nc / H2['h_fg'], sets={})
        heavy = name.startswith('Cargo')
        for label, key, Ax, row in sets:
            tt = dict(minutes=R['minutes'], b_min=R['b_min'], coast_min=R['coast_min'], t_flight=t, how='this tool\'s run on round 44 Part E\'s sled') if (row is None or not heavy) else r50_time(row, R)
            tx = tt['t_flight']
            tt.update(label=label, a=Ax['bare'] * tx / H2['h_fg'], b=Ax['bare'] * tx / (H2['h_fg'] + H2['dh_70']), c=Ax['cold'] * tx / H2['h_fg'], c_n2=Ax['shield'] * tx / N2['h_fg'])
            R['sets'][key] = tt
        R.update({k_: v_ for k_, v_ in R['sets'][carry].items() if k_ in ('minutes', 'b_min', 'coast_min', 't_flight', 'a', 'b', 'c', 'c_n2')})
        R['motor_n2'] = q_motor * R['t_flight'] / N2['h_fg']
        runs['%s|%.0f' % (name, mt)] = R
        log('   %-34s %7.0f | %7.1f %7.1f %7.1f %8.1f %6.2f | %8.0f %8.0f %8.1f %8.0f | %8.0f' % (name, mt, R['minutes'], R['coast_min'], R['b_min'], R['t_flight'] / 60, R['laps'], R['a'], R['b'], R['c'], R['c_n2'], R['motor_n2']))
    R0 = runs['Cargo, 30 km/s over the casing|5000']
    RL = runs[LIGHT_KEY]
    if len(sets) > 1:
        log('   THE SAME BESIDE THE OTHER MAGNETS, for the heaviest launch and for the light launch carried below (%.0f t to the Moon):' % RL['mass_t'])
        log('   %-58s | %-22s %9s | %8s %8s %8s %8s' % ('magnets', 'launch', 'in flight', 'a: H2', 'b: H2', 'c: H2', 'c: N2'))
        for label, key, Ax, row in sets:
            for Rx, nm in ((R0, 'heaviest, 30 km/s'), (RL, 'light, to the Moon')):
                q = Rx['sets'][key]
                log('   %-58s | %-22s %5.1f min | %8.0f %8.0f %8.1f %8.0f%s' % (label[:58], nm, q['t_flight'] / 60, q['a'], q['b'], q['c'], q['c_n2'], '   CARRIED' if key == carry else ''))
        q50 = R0['sets'].get('r50')
        if q50 is not None:
            log('   THE LAUNCH TIMES.  Round 50\'s carried sled is %s t loaded, where round 44 Part E\'s is %s t.  The heaviest launch on it is %s:' % (
                c(float(K50['carried'].get('loaded_sled_t', 0))), c((m['sled_kgm'] * L_SLED + m['extra'] + M_SC) / 1e3), q50['how']))
            q45 = R0['sets']['r45']
            log('   %.1f min of launch, %.1f of coast and %.1f of braking, %.1f min in flight, against %.1f min on round 44\'s sled (%.1f %% more).  The other launches' % (
                q50['minutes'], q50['coast_min'], q50['b_min'], q50['t_flight'] / 60, q45['t_flight'] / 60, 100 * (q50['t_flight'] / q45['t_flight'] - 1)))
            log('   of the table were NOT RUN AGAIN on round 50\'s sled: they are this tool\'s runs on round 44\'s sled, which is %.1f %% lighter loaded.  The light' % (
                100 * (1 - (m['sled_kgm'] * L_SLED + m['extra'] + M_SC) / 1e3 / float(K50['carried'].get('loaded_sled_t', 1)))))
            log('   launches are held at the motor\'s limit of acceleration, so their times do not change with a sled this much heavier.  NOT CHECKED BY A RUN.')
    log('   Round 45 has 0.93 t, 0.42 t and 44 kg for the extreme launch: that is round 42\'s sled and 240 minutes with no coast.  Round 44\'s mixed sled takes %.1f' % (R0['t_no_coast'] / 60))
    log('   minutes with no coast (%.2f t on round 45\'s magnets with no shield), and %.1f minutes with the coast back to the loading place.' % (R0['a45_no_coast'] / 1e3, R0['sets']['r45']['t_flight'] / 60))
    log('   THE LIGHT LAUNCH carried below: a %.0f t craft to the Moon, %.1f minutes in flight.  It boils %.0f kg of hydrogen with no shield, %.0f kg with the vapor' % (RL['mass_t'], RL['t_flight'] / 60, RL['a'], RL['b']))
    log('   used, and %.1f kg of hydrogen with %.0f kg of nitrogen behind a shield.  The craft\'s mass hardly matters: the launch is short because the release is slow.' % (RL['c'], RL['c_n2']))
    log('   The book (Chapter 10): a light load does not need the whole 10 km sled.  The heat goes with the sled\'s length, so a sled a fifth as long boils a fifth.')
    log()
    day_a = AC['bare'] * 86400.0 / H2['h_fg']; day_c = AC['cold'] * 86400.0 / H2['h_fg']; day_cn = AC['shield'] * 86400.0 / N2['h_fg']
    log('3. A SLED KEPT COLD FOR A DAY (Q8), on %s.  The magnets stay cold between launches as well.  One sled, 24 hours: %.2f t of hydrogen' % (carry_label, day_a / 1e3))
    log('   with no shield, or %.3f t of hydrogen and %.1f t of nitrogen behind a shield.  (Round 45\'s magnets: %.2f t, or %.3f t and %.1f t.)  While the sled stands' % (
        day_c / 1e3, day_cn / 1e3, A['bare'] * 86400.0 / H2['h_fg'] / 1e3, A['cold'] * 86400.0 / H2['h_fg'] / 1e3, A['shield'] * 86400.0 / N2['h_fg'] / 1e3))
    log('   at the loading place it is on the station\'s plant, and nothing is lost.')
    log()
    # ---- the magnets that face the floor
    mg = math.sqrt(RATE)
    best20 = best_sled_tape()
    trk = mname('theva_ap', 70.0)
    sleds = (('tape A of rounds 42 to 45 (as round 44 has them now)', 'A 20', 'casing 70 K'), ('THEVA Pro-Line Advanced Pinning, lowest over the angles', mname('theva_ap', 20.0), trk),
             ('THEVA, field across the tape', mname('theva_ap', 20.0, 0.0), trk), ('%s, lowest over the angles (the best measured at 20 K)' % tape_label(mname(best20, 20.0)), mname(best20, 20.0), trk),
             ('%s, field across the tape' % tape_label(mname(best20, 20.0)), mname(best20, 20.0, 0.0), trk))
    log('4. THE MAGNETS THAT FACE THE FLOOR: WHICH TAPE, AND THEIR COLD SURFACE.  Round 44 Part E put them on the sled, at 20 K, sized by its floor() for %.2f times the' % RATE)
    log('   weight at half of the tape\'s limit.  They are on "tape A" there: round 42\'s Shanghai Superconductor figures, which are published at 5, 8 and 19 T with the')
    log('   field across the tape.  These magnets lie in %.2f T (%.2f T with the margin).  Below 5 T round 42 gave tape A the shape of the 2019 Theva sample [ASSUMED' % (floors('casing 70 K')[0]['Bs'], mg * floors('casing 70 K')[0]['Bs']))
    log('   there].  So their present figure is NOT on a measurement at their field.  On the measured tapes at 20 K (FORMULA Q15, MEASURED samples, inside the data):')
    log('   %-66s | %8s %10s | %10s %10s | %10s %8s' % ('tape of the sled\'s floor-facing magnets, 20 K', 'T', 'A/12mm', 'kg/m under', 'kg/m along', 'tapes in a', 'A in a'))
    log('   %-66s | %8s %10s | %10s %10s | %10s %8s' % ('', '', 'limit', 'the craft', 'the rest', 'coil side', 'tape'))
    fm = {}
    for label, sl, tr in sleds:
        f_, fb_ = floors(tr, sl)
        tp = tape_of(sl)
        Bz = mg * f_['Bs']
        fm[label] = dict(sled=sl, B=Bz, Ic12=float(tp(Bz)), kg_heavy=f_['m_sled'], kg_light=fb_['m_sled'], n=f_['ns'], I=f_['NIs'] / f_['ns'], t=(f_['m_sled'] * ZONE + fb_['m_sled'] * (L_SLED - ZONE)) / 1e3,
                         status=(tm.mark(m_parts(sl)[0], 20.0, Bz, m_parts(sl)[2], 'measured') if sl.startswith('m:') else 'carried down from 5 T with another tape\'s shape [ASSUMED in round 42]'))
        log('   %-66s | %8.2f %10.0f | %10.1f %10.2f | %10.0f %8.0f   %s' % (label, Bz, fm[label]['Ic12'], f_['m_sled'], fb_['m_sled'], f_['ns'], f_['NIs'] / f_['ns'], fm[label]['status']))
    hfl = tm.tape12('shanghai_hflt', 20.0, None, 'measured')(mg * floors('casing 70 K')[0]['Bs'])
    log('   (kg/m: the magnets with their carriers, %.1f times the tape.  %.0f kA-turns in a coil side under the craft.)  The database\'s own Shanghai Superconductor sample' % (EXTRA, floors('casing 70 K')[0]['NIs'] / 1e3))
    log('   (High Field Low Temperature) has %.0f A for 12 mm at that field and 20 K at its lowest angle, where round 42\'s tape A function gives %.0f.' % (hfl, fm[sleds[0][0]]['Ic12']))
    kth, kbe = sleds[1][0], sleds[3][0]
    log('   So on the Theva AP tape these magnets are %.1f kg on each meter under the craft and %.2f along the rest (%.0f t on the sled), and on the best measured tape' % (fm[kth]['kg_heavy'], fm[kth]['kg_light'], fm[kth]['t']))
    log('   %.1f and %.2f kg (%.0f t), against round 44\'s %.1f and %.2f kg (%.0f t).  On a sled of 3,996 t that changes nothing in the launch.' % (fm[kbe]['kg_heavy'], fm[kbe]['kg_light'], fm[kbe]['t'],
                                                                                                                              fm[sleds[0][0]]['kg_heavy'], fm[sleds[0][0]]['kg_light'], fm[sleds[0][0]]['t']))
    fl, flb = floors(trk, mname('theva_ap', 20.0))
    per = 2 * (fl['wc'] + fl['ds']) + 8 * r42.CRYO_WALL
    area_m = fl['W'] / fl['tau'] * per
    area = area_m * L_SLED
    log('   THEIR COLD SURFACE is not in round 45\'s figure or in round 50\'s: both count the heat of the ladders\' magnets only.  A count on the layout as it stands [ASSUMED:')
    log('   each coil side, %.1f m wide and %.0f m long across the track, one every %.0f m, in its own cryostat with round 42\'s %.0f mm wall]: %.1f m2 on each meter of' % (fl['wc'], fl['W'], fl['tau'], r42.CRYO_WALL * 1e3, area_m))
    fa = r44.MLI_DIRECT * area; fc = r44.MLI_COLD * area; fs = r44.MLI_WARM * area
    log('   sled, %.0f m2 in all, against the bearing magnets\' %.0f m2.  That is %.0f kW with no shield, or %.1f kW at 20 K and %.0f kW at a shield:' % (area, AC['area'], fa / 1e3, fc / 1e3, fs / 1e3))
    t0 = R0['t_flight']
    log('   for the extreme launch %.1f t of hydrogen with no shield, or %.0f kg of hydrogen and %.1f t of nitrogen behind a shield.  The surface is the coil sides\' width' % (fa * t0 / H2['h_fg'] / 1e3, fc * t0 / H2['h_fg'], fs * t0 / N2['h_fg'] / 1e3))
    log('   and does not change with the tape.  These magnets work only for the first %.0f seconds of a launch.  NOT SIZED: narrower coil sides, or magnets that are' % (float(np.interp(r44.E_V2, r44.series()['v'], r44.series()['t']))))
    log('   let warm once the ladders have the weight [SPECULATIVE].  This figure is not carried into the tables below.')
    log()
    log('5. THE MOTOR\'S FIELD COILS ON HYDROGEN.  Paul: "I think LH2 is the way to go on the sled."  If the field coils took the same %.1f kW at 20 K [ASSUMED: the' % (q_motor / 1e3))
    hm = q_motor * t0 / H2['h_fg']; hm_c = q_motor * r44.MLI_COLD / r44.MLI_WARM * t0 / H2['h_fg']
    log('   same wall, no shield], the extreme launch would boil %.2f t more hydrogen.  Behind a nitrogen shield [ASSUMED: the wall\'s leak in the ratio %.2f to %.1f]:' % (hm / 1e3, r44.MLI_COLD, r44.MLI_WARM))
    log('   %.0f kg of hydrogen, and the %.2f t of nitrogen that they boil now.  The field coils make 0.10 T at the gap (the book).  They do not need 20 K for their' % (hm_c, q_motor * t0 / N2['h_fg'] / 1e3))
    log('   field; whether they need it beside the 9 T bearing magnets is Part B item 3 of this round (the other helper).')
    jsave(dict(heat=AC, heat_r45=A, heat_r50=A50, heat_r50_best=A50b, carry=carry, carry_label=carry_label, set_labels={k_: l_ for l_, k_, _, _ in sets}, q_motor=q_motor, runs=runs, light=LIGHT_KEY, day=dict(a=day_a, c=day_c, c_n2=day_cn), floor_magnets=dict(area_m=area_m, area=area, bare_W=fa, cold_W=fc, shield_W=fs, tapes=fm, best20=best20), sled_key_rows={k_: {kk: vv for kk, vv in v_.items() if not isinstance(vv, (dict, list))} for k_, v_ in K50.items()},
               motor_h2=dict(bare_kg=hm, shield_kg=hm_c), sled_t=(m['sled_kgm'] * L_SLED + m['extra']) / 1e3), 'partE1.json')
    log.close()


# ----------------------------------------------------------------------------------------------------------------------
# PART E item 2: is there plenty?
# ----------------------------------------------------------------------------------------------------------------------
def part_e2():
    log = Log('partE2_factory.txt')
    E1 = jload('partE1.json')
    liq = 0.5 * (r45.LIQ_H2_KWH[0] + r45.LIQ_H2_KWH[1])
    w_sat, w_77, w_300 = ideal_liq('vapour at 20.3 K'), s_77(), ideal_liq('gas at 300 K')
    log('Part E item 2.  Is there plenty?  Hydrogen is made at the loading place from water brought up the anchor lines; the oxygen comes with it.  FORMULA Q9, Q10')
    log('on round 45\'s looked-up figures: %.0f kWh to split a kilogram in plants as built (%.1f at the very least); %.3f kg of water for a kilogram by the chemistry,' % (r45.ELEC_KWH, r45.ELEC_MIN_KWH, MOL['H2O'] / MOL['H2']))
    log('%.1f as plants use it; %.3f kg of oxygen with it; %.0f to %.0f kWh to liquefy a kilogram in plants as built, %.1f in a design study, %.1f at the least.  I carry %.1f.' % (
        r45.WATER_PLANT, 0.5 * MOL['O2'] / MOL['H2'], r45.LIQ_H2_KWH[0], r45.LIQ_H2_KWH[1], r45.LIQ_H2_BEST, r45.LIQ_H2_IDEAL, liq))
    log()
    log('1. ORTHO AND PARA.  Hydrogen made warm is three parts ortho to one part para.  As a liquid it changes to para by itself, slowly, and gives up %.0f kJ/kg as' % (ORTHO_PARA / 1e3))
    log('   it does, which is more than the %.0f kJ/kg that boils it [looked up, 1958: 254 and 216 calories for a mole].  A tank of unconverted liquid loses about' % (H2['h_fg'] / 1e3))
    log('   1 %% in its first day from that alone (the same source).  So the liquefier changes it to para over a catalyst as it cools it.  That is in the %.1f kWh/kg' % r45.LIQ_H2_IDEAL)
    log('   least figure (%.1f without the change) and in the plants\' 10 to 13.  The sled\'s boiled vapor is para already.' % 3.3)
    log()
    log('2. HYDROGEN THAT COMES BACK IN A BLADDER.  It is para and it is cold, so it is cheaper to make liquid again than new gas is (Q10; round 45 left this as')
    log('   not worked out).  The least work, with the heat given up at 300 K, from NIST\'s entropy and enthalpy of parahydrogen:')
    log('      vapor at its boiling point, 20.3 K   %.2f kWh/kg' % (w_sat / 3.6e6))
    log('      gas kept at 77 K                      %.2f kWh/kg' % (w_77 / 3.6e6))
    log('      gas at 300 K                          %.2f kWh/kg  (new normal hydrogen with the change to para: %.1f)' % (w_300 / 3.6e6, r45.LIQ_H2_IDEAL))
    r_sat, r_77 = w_sat / (r45.LIQ_H2_IDEAL * 3.6e6), w_77 / (r45.LIQ_H2_IDEAL * 3.6e6)
    log('   At the same share of the least work as the plants that exist [ASSUMED]: %.1f kWh/kg for vapor at its boiling point and %.1f for gas at 77 K, against %.1f.' % (liq * r_sat, liq * r_77, liq))
    log()
    days = {}

    def line(label, kg_lost, kg_n2, n):
        s = supply(kg_lost, liq)
        mw_new = (s['split'] + s['liq']) / 86400.0 / 1e6
        mwh_back = kg_lost * liq * r_77 / 1e3
        days[label] = dict(n=n, h2_t=kg_lost / 1e3, water_t=s['water'] / 1e3, water_plant_t=s['water_plant'] / 1e3, o2_t=s['o2'] / 1e3, split_MWh=s['split'] / 3.6e9, liq_MWh=s['liq'] / 3.6e9, MW_lost=mw_new,
                           caught_MWh=mwh_back, MW_caught=mwh_back / 24.0, n2_t=kg_n2 / 1e3, loads=s['water_plant'] / 1e3 / TROLLEY_T)
        log('   %-50s %8.2f | %8.1f %8.1f %8.1f %8.0f %8.0f %8.2f | %9.1f %8.2f | %8.1f' % (label, kg_lost / 1e3, s['water'] / 1e3, s['water_plant'] / 1e3, s['o2'] / 1e3, s['split'] / 3.6e9, s['liq'] / 3.6e9, mw_new,
                                                                                   mwh_back, mwh_back / 24.0, kg_n2 / 1e3))
    Rh = E1['runs']['Cargo, 30 km/s over the casing|5000']; Rl = E1['runs'][E1['light']]
    log('   THE SLED\'S BEARING MAGNETS IN THE TABLE: %s (Part E1).' % E1['carry_label'])
    log('3. A DAY.  "Lost": the boiled hydrogen is let go to space and made new.  "Caught": it comes back in a bladder at 77 K and is made liquid again; then no')
    log('   water is needed and no oxygen is made.  a: no shield.  c: a shield cooled with nitrogen (the nitrogen it boils is in the last column).')
    log('   %-50s %8s | %8s %8s %8s %8s %8s %8s | %9s %8s | %8s' % ('', 'hydrogen', 'water', 'water as', 'oxygen', 'split', 'liquefy', 'lost:', 'caught:', 'caught:', 'nitrogen'))
    log('   %-50s %8s | %8s %8s %8s %8s %8s %8s | %9s %8s | %8s' % ('', 't', 't', 'plants t', 't', 'MWh', 'MWh', 'mean MW', 'MWh', 'mean MW', 't'))
    line('seven of the heaviest, a', 7 * Rh['a'], 0.0, 7)
    line('seven of the heaviest, c', 7 * Rh['c'], 7 * Rh['c_n2'], 7)
    for n in LIGHT_PER_DAY:
        line('%d light launches (%.0f t to the Moon), a' % (n, Rl['mass_t']), n * Rl['a'], 0.0, n)
        line('%d light launches, c' % n, n * Rl['c'], n * Rl['c_n2'], n)
    for key_, lab_ in E1.get('set_labels', {}).items():
        if key_ != E1['carry']:
            line('seven heaviest, a, on %s' % lab_.split(' (')[0], 7 * Rh['sets'][key_]['a'], 0.0, 7)
            line('seven heaviest, c, on %s' % lab_.split(' (')[0], 7 * Rh['sets'][key_]['c'], 7 * Rh['sets'][key_]['c_n2'], 7)
    log('   THE RING\'S USUAL RATE OF LIGHT LAUNCHES: NOT FOUND in the book.  Chapter 10: "The scheduling of launches is beyond the scope of this book."  Chapter 19')
    log('   speaks of "hundreds of sled passages a day".  So the light day is given for %s a day [ASSUMED range].' % ', '.join(str(n) for n in LIGHT_PER_DAY))
    worst = max(days.values(), key=lambda v: v['MW_lost'])
    log('   The most in the table: %.0f t of hydrogen in a day, %.0f t of water as plants use it (%.1f trolley loads of 100 t), %.0f t of oxygen, %.0f MW as a mean.  The' % (worst['h2_t'], worst['water_plant_t'], worst['loads'], worst['o2_t'], worst['MW_lost']))
    log('   design launch draws 416 GW and the ring has about 900 GW of surplus (Chapter 8).  So there is plenty, by a factor of thousands in power.  The water is a')
    log('   few trolley loads a day, %.0f at the most.  The book gives no figure for what the anchor lines lift in a day [NOT FOUND]; a trolley line is sized for 100 t.' % worst['loads'])
    log('   Twenty-four light launches a day on full-length sleds with no shield already use more hydrogen than seven of the heaviest do, because %.0f of the light' % Rl['coast_min'])
    log('   launch\'s %.0f minutes in flight are the coast around the ring back to the one loading place.  A shield cuts the hydrogen twentyfold and moves the load to' % (Rl['t_flight'] / 60))
    log('   nitrogen, which has to be caught, because it cannot be made on the ring.  A second fed floor part of the way around would cut the coast; NOT SIZED.')
    jsave(dict(days=days, ideal=dict(sat=w_sat, g77=w_77, g300=w_300), back_kwh=dict(sat=liq * r_sat, g77=liq * r_77), liq=liq, ortho_para=ORTHO_PARA), 'partE2.json')
    log.close()


# ----------------------------------------------------------------------------------------------------------------------
# PART E item 3: a store with no boil-off
# ----------------------------------------------------------------------------------------------------------------------
def part_e3():
    log = Log('partE3_store.txt')
    E1 = jload('partE1.json')
    Rh = E1['runs']['Cargo, 30 km/s over the casing|5000']; Rl = E1['runs'][E1['light']]
    rho = H2['rho_liq']
    log('Part E item 3.  Storage with no boil-off.  What was found is in the report (G11, G12, G18 to G20).  In short:')
    log('   NASA, Kennedy Space Center, GODU-LH2 (2015 to 2016): a %.0f m3 tank of liquid hydrogen, 80 layers of insulation in a vacuum jacket, a measured leak of about' % (GODU['litres'] / 1e3))
    log('   %.0f W, kept with no loss by a helium refrigerator of %.0f W at 20 K (%.0f W with nitrogen pre-cooling) through a heat exchanger inside the tank, at 33 %%,' % (GODU['leak_W'], GODU['fridge_W'], GODU['fridge_W_ln2']))
    log('   67 % and 100 % full.  The same tests made hydrogen denser (colder than its boiling point) and liquefied gas in the tank.')
    log('   The new sphere at Launch Complex 39B (begun 2018): %.0f m3, glass bubbles in place of perlite (%.0f %% less boil-off in field tests), and the same kind of' % (LC39['new_m3'], 100 * LC39['bubbles_less']))
    log('   heat exchanger built in for a refrigerator to be added.  The two old spheres, %.0f m3 each, boil off %.0f and %.0f liters a day.' % (LC39['litres'] / 1e3, LC39['evap_A'], LC39['evap_B']))
    log('   In space: NASA\'s ZBOT experiments on the space station (2017 on) and a two-stage cooled tank at Marshall (2025).  Blue Origin: a zero boil-off system')
    log('   for liquid hydrogen and oxygen on its Blue Moon lander and Cislunar Transporter, said to hold both with no loss in ground tests in 2025; no figures')
    log('   for its size or power were found [NOT FOUND].')
    log()
    log('   THE LAUNCHES A STORE HOLDS ARE FOR THE SLED\'S BEARING MAGNETS OF %s (Part E1).' % E1['carry_label'])
    log('1. THE STORE AT THE LOADING PLACE (Q11).  Three sizes that exist, with their leaks as measured on the ground.  In orbit the tank stands in a vacuum already')
    log('   and its leak depends on what it faces; NOT WORKED OUT.  Power to keep it: the leak times the watts for a watt at 20 K.')
    lk_A = LC39['evap_A'] / 1e3 * rho * H2['h_fg'] / 86400.0
    lk_B = LC39['evap_B'] / 1e3 * rho * H2['h_fg'] / 86400.0
    lk_new = lk_A * (1 - LC39['bubbles_less']) * (LC39['new_m3'] * 1e3 / LC39['litres']) ** (2.0 / 3.0)
    stores = (('a tank like GODU-LH2\'s', GODU['litres'] / 1e3, GODU['leak_W'], 'measured'), ('a sphere like the old ones at LC-39', LC39['litres'] / 1e3, lk_A, 'from 1,200 liters a day'),
              ('the same, the leakier one', LC39['litres'] / 1e3, lk_B, 'from 2,700 liters a day'), ('a sphere like the new one at LC-39B', LC39['new_m3'], lk_new, 'the old one\'s, 46 % less, by its surface [FORMULA]'))
    log('   %-38s %8s %8s %9s | %9s %9s %9s | %9s %9s | %9s %9s' % ('', 'm3', 't', 'leak, W', 'heaviest', 'heaviest', 'light', 'book kW', 'plants kW', 'days of', 'lost if'))
    log('   %-38s %8s %8s %9s | %9s %9s %9s | %9s %9s | %9s %9s' % ('', '', '', '', 'a', 'c', 'a', '', '', 'seven, a', 'not kept'))
    out = {}
    for name, m3, leak, why in stores:
        t = m3 * rho / 1e3
        pb, pp = leak * ww(20.0, 'book'), leak * ww(20.0, 'plants 400')
        boil = leak * 86400.0 / H2['h_fg']
        out[name] = dict(m3=m3, t=t, leak_W=leak, why=why, n_heavy_a=t * 1e3 / Rh['a'], n_heavy_c=t * 1e3 / Rh['c'], n_light_a=t * 1e3 / Rl['a'], book_kW=pb / 1e3, plants_kW=pp / 1e3, days_seven=t * 1e3 / (7 * Rh['a']),
                         boil_kg_day=boil, share_day=boil / (t * 1e3))
        log('   %-38s %8.0f %8.1f %9.0f | %9.0f %9.0f %9.0f | %9.1f %9.1f | %9.1f %6.0f kg/d' % (name, m3, t, leak, t * 1e3 / Rh['a'], t * 1e3 / Rh['c'], t * 1e3 / Rl['a'], pb / 1e3, pp / 1e3, t * 1e3 / (7 * Rh['a']), boil))
    log('   (heaviest a and c, light a: how many launches the full store holds, for the hydrogen each boils in flight, Part E1.  book and plants: compressor power')
    log('   by the book\'s rule and by round 44\'s looked-up 20 K plant, heat given up at 400 K.  Days of seven: seven of the heaviest a day with no shield and the')
    log('   hydrogen lost.  Leaks: %s.)' % '; '.join('%s: %s' % (n, w) for n, _, _, w in stores))
    g = out['a tank like GODU-LH2\'s']
    log('   So a tank of %.0f m3 holds %.0f of the heaviest launches with no shield, and takes %.0f kW to keep by the plants\' figure (%.0f kW by the book\'s rule).' % (g['m3'], g['n_heavy_a'], g['plants_kW'], g['book_kW']))
    log('   The refrigerator at Kennedy gave 390 W at 20 K; its input power was not in the paper [NOT FOUND].  NASA: 12 to 19 cents of electricity saves a dollar of')
    log('   hydrogen on the ground.')
    jsave(dict(stores=out, leak_A=lk_A, leak_B=lk_B, leak_new=lk_new), 'partE3.json')
    log.close()


# ----------------------------------------------------------------------------------------------------------------------
# PART E item 4: radiators and power
# ----------------------------------------------------------------------------------------------------------------------
def part_e4():
    log = Log('partE4_radiators.txt')
    E1, E2, E3, D = jload('partE1.json'), jload('partE2.json'), jload('partE3.json'), jload('partD12.json')
    ch, site, src, J = stator_key()
    q1 = EMIS_BOOK * SIGMA * T_RAD_BOOK ** 4
    log('Part E item 4.  Radiators and power.  Paul: there is plenty of room for radiators and plenty of power, and heat pumps reduce the radiator area.  Those are')
    log('assumed.  The figures are given so that the book can state them.  FORMULA Q12 to Q14.  A radiator gives up emissivity x 5.670e-8 x T^4 for each square')
    log('meter of face that sees space.  The book (Table 14.2): 400 K and an emissivity of 0.9, %.0f W/m2.  Looked up: Z-93P white paint, 0.919 to 0.921 as measured,' % q1)
    log('unchanged by ultraviolet, electrons and protons [G6]; with 0.92, %.0f W/m2.  Sunlight and the Earth\'s heat falling on the radiator are not taken off (the book' % (EMIS_Z93 * SIGMA * T_RAD_BOOK ** 4))
    log('does not take them off either).  One face counted.')
    log()
    # ---- the price of a hotter radiator
    log('1. THE PRICE OF A HOTTER RADIATOR (Q13, Q14).  A cold plant is a heat pump: it gives its heat up at whatever temperature it is built for.  For one kilowatt')
    log('   taken out of the cold, at the plants\' looked-up share of the ideal [ASSUMED to hold at every radiator temperature]:')
    log('   %-10s | %30s | %30s' % ('radiator', 'from 70 K (30 % of the ideal)', 'from 20 K (%.0f %% of the ideal)' % (100 * r44.PLANT[20.0])))
    log('   %-10s | %14s %15s | %14s %15s' % ('at', 'compressor kW', 'radiator m2', 'compressor kW', 'radiator m2'))
    pump = {}
    for Ts in (300.0, 350.0, 400.0, 500.0, 600.0):
        w70, w20 = ww_at(70.0, Ts, r44.PLANT[70.0]), ww_at(20.0, Ts, r44.PLANT[20.0])
        pump[Ts] = dict(w70=w70, a70=radiator(1e3 * (1 + w70), Ts), w20=w20, a20=radiator(1e3 * (1 + w20), Ts))
        log('   %7.0f K | %14.1f %15.2f | %14.1f %15.2f' % (Ts, w70, pump[Ts]['a70'], w20, pump[Ts]['a20']))
    log('   By the book\'s rule (5 %% of the ideal, 400 K): %.0f kW and %.0f m2 from 70 K, %.0f kW and %.0f m2 from 20 K.' % (ww(70.0, 'book'), radiator(1e3 * (1 + ww(70.0, 'book'))), ww(20.0, 'book'), radiator(1e3 * (1 + ww(20.0, 'book')))))
    log('   So from 300 K to 400 K the compressor power goes up by %.2f times and the radiator comes down to %.2f of its area; to 500 K, %.2f times and %.2f.  Paul is' % (
        pump[400.0]['w70'] / pump[300.0]['w70'], pump[400.0]['a70'] / pump[300.0]['a70'], pump[500.0]['w70'] / pump[300.0]['w70'], pump[500.0]['a70'] / pump[300.0]['a70']))
    log('   right: a hotter radiator is smaller, nearly as one over the cube of its temperature, and the power grows only as the temperature.')
    log()
    # ---- the loading place
    A = E1['heat']
    liq = E2['liq']
    fN = D['carried']['n2_theva']; fH = D['carried']['h2_theva']
    st = E3['stores']['a tank like GODU-LH2\'s']
    d7a = E2['days']['seven of the heaviest, a']; d7c = E2['days']['seven of the heaviest, c']
    log('2. THE LOADING PLACE\'S PLANT, for a day of seven of the heaviest launches.  Heat taken out of the cold, compressor power by the plants\' figures and by the')
    log('   book\'s rule, the heat the radiators give up, and their area at 400 K.  A sled stands at the loading place %.0f at a time as a mean (seven a day, 3 to 3.5' % N_STAND)
    log('   hours each, round 44).  Liquefiers and the electrolysis give up as heat all the electricity they take, less what stays in the hydrogen.')
    log('   %-64s %9s %9s | %10s %10s | %10s %10s' % ('', 'at 70 K', 'at 20 K', 'plants MW', 'book MW', 'plants m2', 'book m2'))
    rows = {}

    def cold(label, q70, q20):
        pp = q70 * ww(70.0, 'plants 400') + q20 * ww(20.0, 'plants 400')
        pb = q70 * ww(70.0, 'book') + q20 * ww(20.0, 'book')
        rows[label] = dict(q70=q70, q20=q20, plants_W=pp, book_W=pb, plants_m2=radiator(pp + q70 + q20), book_m2=radiator(pb + q70 + q20))
        log('   %-64s %6.1f kW %6.2f kW | %10.3f %10.3f | %10.0f %10.0f' % (label, q70 / 1e3, q20 / 1e3, pp / 1e6, pb / 1e6, rows[label]['plants_m2'], rows[label]['book_m2']))

    def warm(label, elec_W, heat_W):
        rows[label] = dict(q70=0.0, q20=0.0, plants_W=elec_W, book_W=elec_W, plants_m2=radiator(heat_W), book_m2=radiator(heat_W), heat_W=heat_W)
        log('   %-64s %9s %9s | %10.3f %10.3f | %10.0f %10.0f' % (label, '', '', elec_W / 1e6, elec_W / 1e6, radiator(heat_W), radiator(heat_W)))
    cold('the floor\'s coils on nitrogen at 70 K', fN['q70'], 0.0)                     # Theva AP, lowest over the angles (Part D)
    cold('the floor\'s coils on hydrogen at 20 K, nitrogen shield', fH['q70'], fH['qT'])   # Theva AP at 20 K, the tape slit (Part D)
    cold('the hydrogen store (a tank like GODU-LH2\'s)', 0.0, st['leak_W'])
    cold('a sled standing, no shield (a)', 0.0, N_STAND * A['bare'])
    cold('a sled standing, nitrogen shield (c)', N_STAND * A['shield'], N_STAND * A['cold'])
    back = d7a['caught_MWh'] * 3.6e9 / 86400.0
    warm('caught hydrogen made liquid again, seven a day (a)', back, back + d7a['h2_t'] * 1e3 * (H2['h_fg'] + H2['dh_77']) / 86400.0)
    new_liq = d7a['liq_MWh'] * 3.6e9 / 86400.0; split = d7a['split_MWh'] * 3.6e9 / 86400.0
    warm('lost hydrogen made new: liquefier, seven a day (a)', new_liq, new_liq + d7a['h2_t'] * 1e3 * (H2['h_fg'] + H2['dh_300_normal'] + ORTHO_PARA) / 86400.0)
    warm('lost hydrogen made new: electrolysis, seven a day (a)', split, split * (1 - r45.ELEC_MIN_KWH / r45.ELEC_KWH))
    n2_back = d7c['n2_t'] * 1e3 * r45.LIQ_N2_KWH * 3.6e6 / 86400.0
    warm('the shield\'s nitrogen caught and made liquid again, seven (c)', n2_back, n2_back + d7c['n2_t'] * 1e3 * (N2['h_fg'] + N2['dh_300']) / 86400.0)
    log('   (the floor: Part D\'s carried rows on the Theva AP tape, lowest over the angles; the best measured tapes\' floors take the same heat to within 8 kW, through the leads.')
    log('   The sled standing: %s (Part E1); on round 45\'s magnets it is %.1f kW with no shield, or %.2f kW and %.1f kW.)' % (E1['carry_label'], E1['heat_r45']['bare'] / 1e3, E1['heat_r45']['cold'] / 1e3, E1['heat_r45']['shield'] / 1e3))
    log('   (the electrolysis gives up %.0f %% of its electricity as heat, the rest stays in the hydrogen and oxygen; it gives that heat up at its own temperature, which' % (100 * (1 - r45.ELEC_MIN_KWH / r45.ELEC_KWH)))
    log('   was NOT LOOKED UP, so the area at 400 K is the least it needs if a heat pump lifts it there.  The nitrogen is taken as warmed to 300 K in its bladder.)')
    tot = {}
    for name, keys in (('nitrogen floor, sleds with no shield, hydrogen lost', ('the floor\'s coils on nitrogen at 70 K', 'the hydrogen store (a tank like GODU-LH2\'s)', 'a sled standing, no shield (a)',
                                                                              'lost hydrogen made new: liquefier, seven a day (a)', 'lost hydrogen made new: electrolysis, seven a day (a)')),
                       ('nitrogen floor, sleds with no shield, hydrogen caught', ('the floor\'s coils on nitrogen at 70 K', 'the hydrogen store (a tank like GODU-LH2\'s)', 'a sled standing, no shield (a)',
                                                                                'caught hydrogen made liquid again, seven a day (a)')),
                       ('hydrogen floor, sleds with shields, everything caught', ('the floor\'s coils on hydrogen at 20 K, nitrogen shield', 'the hydrogen store (a tank like GODU-LH2\'s)', 'a sled standing, nitrogen shield (c)',
                                                                               'the shield\'s nitrogen caught and made liquid again, seven (c)'))):
        tot[name] = dict(plants_MW=sum(rows[k]['plants_W'] for k in keys) / 1e6, book_MW=sum(rows[k]['book_W'] for k in keys) / 1e6, plants_m2=sum(rows[k]['plants_m2'] for k in keys), book_m2=sum(rows[k]['book_m2'] for k in keys))
        log('   TOGETHER, %-54s %19s | %10.2f %10.2f | %10.0f %10.0f' % (name + ':', '', tot[name]['plants_MW'], tot[name]['book_MW'], tot[name]['plants_m2'], tot[name]['book_m2']))
    log('   The loading place is 10.9 km long.  The largest total is a strip of radiator %.1f m wide along it by the book\'s rule, %.2f m by the plants\' figures.' % (
        max(v['book_m2'] for v in tot.values()) / (L_SLED + mixed()['x2']), max(v['plants_m2'] for v in tot.values()) / (L_SLED + mixed()['x2'])))
    log()
    # ---- the stator's plants
    n_sites = L_RING / site
    have = 'site_launch_brake_MJ' in J and 'leak_W_per_m' in J
    if have:
        st70 = float(J['leak_W_per_m']) + float(J.get('leads_W_per_m', 0.0))
        Q70 = float(J['site_launch_brake_MJ']) * 1e6
        sh20 = float(J.get('shield_W_per_m_20K', st70))
        st20 = float(J.get('leak_W_per_m_20K', st70 * r44.MLI_COLD / r44.MLI_WARM)) + float(J.get('leads_W_per_m_20K', 0.0))
        Q20 = float(J.get('site_launch_brake_MJ_20K', J['site_launch_brake_MJ'])) * 1e6
        leak_src = 'the stator helper\'s figures (stator_key.json)'
        log('3. THE STATOR\'S PLANTS AROUND THE RING, ON THE STATOR HELPER\'S FIGURES (runs/round48_logs/stator_key.json; these are no longer stand-ins).  Its tape: %s.' % str(J.get('tape', 'not named'))[:110])
        log('   At 70 K on nitrogen: %.1f W on each meter through the insulation and the straps and %.1f W through the leads, standing; and %.1f MJ at each site for the' % (float(J['leak_W_per_m']), float(J.get('leads_W_per_m', 0.0)), Q70 / 1e6))
        log('   design launch with its braking (a mean over the sites; the book has %.0f MJ).  At 20 K on hydrogen inside a nitrogen shield: %.1f W on each meter at the' % (BOOK['site_launch_brake_MJ'], sh20))
        log('   shield, %.2f W on each meter at 20 K (leak %.2f, leads %.2f), and %.1f MJ at each site for the launch with its braking.' % (st20, float(J.get('leak_W_per_m_20K', 0.0)), float(J.get('leads_W_per_m_20K', 0.0)), Q20 / 1e6))
    else:
        box = float(J.get('outer_area_m2_per_m_ring', 2 * (2 * (2.0 + 2 * 0.1) + 2 * 0.1)))
        st70 = sh20 = r44.MLI_WARM * box
        st20 = st70 * r44.MLI_COLD / r44.MLI_WARM
        Q70 = Q20 = BOOK['site_launch_brake_MJ'] * 1e6
        leak_src = 'STAND-INS: %.1f m2 of outer wall at 1.0 W/m2 [ASSUMED], and the book\'s 97 MJ at each site at both temperatures' % box
        log('3. THE STATOR\'S PLANTS AROUND THE RING, STILL ON STAND-INS (stator_key.json has no site_launch_brake_MJ and leak_W_per_m): %s.' % leak_src)
    log('   Site %.0f m, %.0f sites.  Radiators at 400 K.' % (site, n_sites))
    log('   %-26s %10s | %9s %9s | %10s %10s %10s %10s | %10s %10s' % ('', 'launches', 'at 70 K', 'at 20 K', 'plants', 'plants', 'book', 'book', 'plants', 'book'))
    log('   %-26s %10s | %9s %9s | %10s %10s %10s %10s | %10s %10s' % ('', 'a day', 'kW/site', 'kW/site', 'kW/site', 'GW, ring', 'kW/site', 'GW, ring', 'm2/site', 'm2/site'))
    stat = {}
    for cry in ('nitrogen at 70 K', 'hydrogen at 20 K, shield'):
        for n in (0, 7, 10, 14):
            if cry.startswith('nitrogen'):
                q70, q20 = st70 * site + Q70 * n / 86400.0, 0.0
            else:
                q70, q20 = sh20 * site, st20 * site + Q20 * n / 86400.0
            pp = q70 * ww(70.0, 'plants 400') + q20 * ww(20.0, 'plants 400'); pb = q70 * ww(70.0, 'book') + q20 * ww(20.0, 'book')
            stat['%s|%d' % (cry, n)] = dict(q70=q70, q20=q20, plants_W=pp, book_W=pb, plants_GW=pp * n_sites / 1e9, book_GW=pb * n_sites / 1e9, plants_m2=radiator(pp + q70 + q20), book_m2=radiator(pb + q70 + q20))
            log('   %-26s %10d | %9.2f %9.2f | %10.0f %10.2f %10.0f %10.1f | %10.0f %10.0f' % (cry, n, q70 / 1e3, q20 / 1e3, pp / 1e3, pp * n_sites / 1e9, pb / 1e3, pb * n_sites / 1e9, radiator(pp + q70 + q20), radiator(pb + q70 + q20)))
    s7n, s7h = stat['nitrogen at 70 K|7'], stat['hydrogen at 20 K, shield|7']
    log('   For seven of the heaviest a day the hydrogen stator takes %.1f times the compressor power of the nitrogen stator and %.1f times the radiator.  The' % (s7h['plants_W'] / s7n['plants_W'], s7h['plants_m2'] / s7n['plants_m2']))
    log('   launches\' heat is made in the tape itself and on hydrogen it has to be lifted from 20 K, and so has the heat of the leads\' cold ends.  The book\'s plant')
    log('   at a site is built for 33.3 kW of cold load, 3.14 MW and 2,429 m2 of radiator (Table 14.2), and the ring\'s cold plants draw 156 GW by the book\'s rule')
    log('   (Chapter 8).')
    q_leak, Q1 = st70, Q70
    jsave(dict(pump={str(k): v for k, v in pump.items()}, loading=rows, totals=tot, stator=stat, stator_is_helpers=have, q_leak=q_leak, st20=st20, sh20=sh20, Q20=Q20, leak_src=leak_src, Q1=Q1, site=site, q_rad_book=q1), 'partE4.json')
    log.close()


PARTS = dict(CHK=part_chk, C34=part_c34, D12=part_d12, E1=part_e1, E2=part_e2, E3=part_e3, E4=part_e4)


def main():
    want = [a.upper() for a in sys.argv[1:]] or list(PARTS)
    if want == ['E']:
        want = ['E1', 'E2', 'E3', 'E4']
    for p in want:
        if p not in PARTS:
            print('unknown part %s (parts: %s)' % (p, ' '.join(PARTS)))
            continue
        t0 = time.time()
        PARTS[p]()
        print('[%s done in %.0f s]' % (p, time.time() - t0), flush=True)
        print(flush=True)


if __name__ == '__main__':
    main()
