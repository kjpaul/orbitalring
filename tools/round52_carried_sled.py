#!/usr/bin/env python3
"""
Round 52: the carried sled (round 50's magnets on the Theva AP tape) at the loading place, across the track, and on its
way back.
Book: Orbital Ring Engineering, Volume III: Chapters 7 and 10 (a study; no default is changed, the book is not edited).
Run: runs/round51_logs/_venv/Scripts/python tools/round52_carried_sled.py [part ...]      (that Python has numba)
     parts: LAD CHK A B C D E F (default: all, in that order; every long run is kept under runs/round52_logs/ and read again)
Environment: ORBITAL_RING_ALT_KM, ORBITAL_RING_CABLE, ORBITAL_RING_HW_KGM (the ring, through ring_altitude.py)

Brief: Vol_III/Claude_Code_instructions_round52_carried_sled_loading_place_and_return_2026-12-16.md.
Report: docs/round52_carried_sled_loading_place_2026-12.md.  Formulas: docs/round52_derivations_2026-12.md (N1 to N12).

Uses the earlier rounds' tools as they stand, by import: round 50 (the carried magnets), round 48 (the loading place, the
floor on measured tapes, the stator beside the magnets), round 45 (the ladder wave by wave), round 44 (the floor), round 40
(one run of lsm_simulation.py).  Where an earlier tool reads a module value it is set for the call and put back.
Every launch is a run of lsm_simulation.py.
"""
import os as _os, sys as _sys
ROOT = _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))
_sys.path.insert(0, ROOT)
_sys.path.insert(0, _os.path.join(ROOT, 'tools'))
import json
import math
import os
import pickle
import sys
import time
import warnings
from concurrent.futures import ThreadPoolExecutor

import numpy as np

import round48_loading_place as lp
import round48_cryogens as cr
import round50_ladder_margin as r50
import round52_body as bd

r45, r44, r43, r42, r40, r37, tm, cold = lp.r45, lp.r44, lp.r43, lp.r42, lp.r40, lp.r37, r50.tm, r50.cold
LOGS = os.path.join(ROOT, 'runs', 'round52_logs')
os.makedirs(LOGS, exist_ok=True)
MU0, G0 = r43.MU0, r43.G0
M_SC, L_SLED, L_RING, M_REST, L_CRAFT, ZONE, U_REL, V_ZERO = r43.M_SC, r43.L_SLED, r43.L_RING, r43.M_REST, r43.L_CRAFT, r43.ZONE, r43.U_REL, r43.V_ZERO
AL = r42.AL
TAU = r42.D_TAU
K50 = 'design|theva_ap|design|2.00|0.8|2|20|1.000', 'rest|theva_ap|any|2.00|0.8|2|20'      # round 50's kept designs: the carried row
FLOOR_TAPE, SLED_TAPE = 'm:theva_ap:70:low', 'm:theva_ap:20:low'     # the floor in nitrogen and the sled's floor-facing magnets, the tape's lowest value over the angles
V1, V2 = 80.0, 120.0                                                 # m/s, the hand-over (round 44, kept by rounds 45 to 50)
WORKERS = 6


class Log(r37.Log):
    def __init__(self, name):
        self.path = os.path.join(LOGS, name)
        self.f = open(self.path, 'w', encoding='utf-8')
        self('%s   (tools/round52_carried_sled.py, %s)' % (name, time.strftime('%Y-%m-%d %H:%M')))


def jsave(obj, name):
    json.dump(obj, open(os.path.join(LOGS, name), 'w'), indent=1, default=float)


def jload(name, folder=None):
    return json.load(open(os.path.join(folder or LOGS, name)))


def kept(name, fn):
    """A long result, made once."""
    p = os.path.join(LOGS, 'kept_%s.pkl' % name)
    if os.path.exists(p):
        return pickle.load(open(p, 'rb'))
    t0 = time.time(); r = fn(); pickle.dump(r, open(p, 'wb'))
    print('   [made %s in %.0f s]' % (name, time.time() - t0), flush=True)
    return r


def many(jobs):
    """Runs of the sled, several at a time (the compiled run leaves Python free).  jobs: name -> function; each is kept."""
    todo = [k for k in jobs if not os.path.exists(os.path.join(LOGS, 'kept_%s.pkl' % k))]
    if todo:
        with ThreadPoolExecutor(WORKERS) as ex:
            list(ex.map(lambda k: kept(k, jobs[k]), todo))
    return {k: kept(k, jobs[k]) for k in jobs}


def t_sea(N):
    """A force as the mass it holds at sea level, in tonnes."""
    return N / G0 / 1e3


# ----------------------------------------------------------------------------------------------------------------------
# THE CARRIED SLED
# ----------------------------------------------------------------------------------------------------------------------
_D = {}


def designs():
    if 'd' not in _D:
        K = json.load(open(os.path.join(ROOT, 'runs', 'round50_logs', 'kept_results.json')))
        out = {}
        for nm, key in zip(('craft', 'rest'), K50):
            d = dict(K[key]); d['T'] = r50.track_of(d); out[nm] = d
        _D['d'] = out
    return _D['d']


def floors(sled=SLED_TAPE, track=FLOOR_TAPE):
    """Round 44's floor (8 m wide, a pole every 2 m, its current held) for this sled, on the measured Theva AP tape."""
    key = 'f|%s|%s' % (sled, track)
    if key not in _D:
        d = designs(); keep = r44.tape_for
        try:
            r44.tape_for = cr.tape_of
            fl = r44.floor(kappa=None, a=r40.a_rest(), load_kgm=M_SC / L_CRAFT + M_REST + d['craft']['m_mag'], track=track, sled=sled)
            flb = r44.floor(kappa=None, a=r40.a_rest(), load_kgm=M_REST + d['rest']['m_mag'], track=track, sled=sled)
            fle = r44.floor(kappa=None, a=r40.a_rest(), load_kgm=M_REST + d['craft']['m_mag'], track=track, sled=sled)       # the heavy magnets' place on the empty sled
        finally:
            r44.tape_for = keep
        _D[key] = (fl, flb, fle)
    return _D[key]


def sled_masses():
    d = designs(); fl, flb, _ = floors()
    bare = d['rest']['m_mag'] + flb['m_sled']
    kgm = M_REST + bare; extra = (d['craft']['m_mag'] + fl['m_sled'] - bare) * ZONE
    return kgm, extra


def launch(v_cas=U_REL, mass_t=5000.0, csv=False, kgm=None, extra=None):
    """One run of lsm_simulation.py for the carried sled with its floor-facing magnets, and its braking (SIM)."""
    if kgm is None:
        kgm, extra = sled_masses()
    key = 'L|%g|%g|%d|%.2f|%.0f' % (v_cas, mass_t, csv, kgm, extra)
    if key not in _D:
        keep = r40.LOGS
        try:
            r40.LOGS = LOGS
            L = r40.launch(v_cas, mass_t=mass_t, sled_kgm=kgm, extra_t=extra / 1e3, brake=True, csv_out=csv)
        finally:
            r40.LOGS = keep
        L.update(sled=kgm * L_SLED + extra)
        _D[key] = L
    return _D[key]


LAD_V = (2.0, 3.0, 5.0, 7.0, 10.0, 15.0, 20.0, 30.0, 50.0, 80.0, 100.0, 120.0, 150.0, 200.0, 300.0, 700.0)


def ladder_model(d, T=None, z_top=0.25, full=True):
    """Round 48's one-circuit model of the ladder (its P3), fitted to round 45's ladder wave by wave: for each meter under
    the magnets and both walls.  The push curve out to z_top."""
    T = d['T'] if T is None else T
    Lf = lp.fill(T); n_p = 40; per = 2.0 / (n_p * T.tau); z0 = 0.002
    zc = np.arange(0.0, z_top + 1e-9, 0.005)
    P = np.array([0.0] + [Lf.push(U_REL, float(q), 12) * 2.0 / (12 * T.tau) for q in zc[1:]]) if full else None
    V = np.array(LAD_V if full else (20.0, 50.0, 100.0, 200.0, 700.0)); kz, dr, sd, hot = [], [], [], []
    for v in V:
        o = Lf.solve(v, z0, n_p); kz.append(o['Fz'] * per / z0); dr.append(o['drag'] * per); sd.append(Lf.side(v, z0, n_p) * per)
        mean = o['drag'] / (T.kgm / AL['dens']); hot.append((float(o['e_rail'].max()) / mean, float(o['e_rung'].max()) / mean))
    kz, dr, sd = map(np.array, (kz, dr, sd)); best = None
    for vc in np.geomspace(5.0, 80.0, 600):
        f = lp.one_pole(V / vc); k_ = float(np.sum(kz * f) / np.sum(f * f)); e = float(np.sum((kz - k_ * f) ** 2))
        if best is None or e < best[0]:
            best = (e, vc, k_)
    _, vc, kinf = best; W = V / vc; sel = V >= 30.0
    Dp = float(np.mean((dr * V / (z0 ** 2 * lp.one_pole(W)))[sel])); kap = float(np.mean((sd / (z0 ** 2 * lp.one_pole(W)))[sel]))
    out = dict(v=V.tolist(), kz=kz.tolist(), drag=dr.tolist(), side=sd.tolist(), hot=hot, vc=float(vc), kinf=kinf, tau_c=T.tau / (math.pi * vc), Dp=Dp, kap=kap, z0=z0, kgm=T.kgm * 2, gy=T.gy)
    if full:
        zs = [0.001, 0.002, 0.005, 0.01, 0.015, 0.02, 0.025, 0.03, 0.035, 0.04, 0.045, 0.05, 0.06, 0.07, 0.08, 0.1, 0.12, 0.15, 0.2, z_top]
        out.update(z=zc.tolist(), P=P.tolist(), slope=float(P[1] / zc[1]), zs=zs, side_z=[Lf.side(U_REL, q, 12) * 2.0 / (12 * T.tau) for q in zs])
    return out


def ladders():
    if 'lad' not in _D:
        _D['lad'] = kept('ladder', lambda: {k: ladder_model(designs()[k]) for k in ('craft', 'rest')})
    return _D['lad']


def shape(lad, n=501):
    """Round 48's g(z) and its slope, from this layout's own push curve."""
    z = np.array(lad['z']); P = np.array(lad['P']); zf = np.linspace(0.0, z[-1], n); Pf = np.interp(zf, z, P)
    E = np.concatenate([[0.0], np.cumsum(0.5 * (Pf[1:] + Pf[:-1]) * np.diff(zf))])
    g = np.sqrt(np.maximum(2 * E / lad['slope'], 0.0)); gp = np.gradient(g, zf); gp[0] = 1.0
    return zf, g, gp


def motor(L=None):
    """The motor across the track (round 43's Q5 on lsm_config.py's figures)."""
    delta, tau_m, f_pk, gap, _ = lp.delta_launch()
    return dict(delta=delta, tau=tau_m, F=f_pk, k=math.pi / tau_m / math.tan(delta) / L_SLED, f_stat=f_pk / math.sin(delta) / L_SLED, e_lim=math.sin(lp.E_MAX))


def damper(c=None):
    """The dampers between the magnets' carriers and the frame, N s/m for each meter: round 45's under the spacecraft (as round
    50 ran it), and along the rest in proportion to the stiffness there."""
    d = designs(); c0 = lp.E_C2 if c is None else c
    return c0, c0 * d['rest']['stiff'] / d['craft']['stiff']


def chain(loaded=True, stiff=True, where='rear', ds=10.0, mag=1.0, craft_lad=None, weight=0.0, c=None, ei_z=1.0, ei_y=1.0, L=L_SLED, c_craft=None, k2_craft=None, lad=None):
    """The sled as a chain (round 48's build) with round 50's magnets.  where: the spacecraft at the 'rear' (Paul) or the
    'middle' (rounds 37 to 48).  mag: the heavy magnets' current as a share of the launch's.  craft_lad: another ladder
    model for the heavy magnets (moved away).  weight: kg on each meter in the spacecraft's place on the empty sled."""
    d = designs(); fl, flb, _ = floors(); lad = ladders() if lad is None else lad; mo = motor()
    N = int(round(L / ds)); s = (np.arange(N) + 0.5) * ds
    mid = ZONE / 2 if where == 'rear' else L / 2
    zone = (np.abs(s - mid) < ZONE / 2).astype(np.int64); craft = np.abs(s - mid) < L_CRAFT / 2
    m_c = np.where(zone, d['craft']['m_mag'], d['rest']['m_mag']).astype(float)
    m_f = M_REST + np.where(zone, fl['m_sled'], flb['m_sled']) + (M_SC / L_CRAFT * craft if loaded else weight * zone)
    EIz, EIy = lp.frame_ei(); lc = dict(lad['craft']); lr = lad['rest']
    if craft_lad is not None:
        for q in ('kinf', 'Dp', 'tau_c'):
            lc[q] = craft_lad[q]
        lc['kap_x'] = craft_lad['kap'] / lad['craft']['kap']
    zf, gc, gpc = shape(lad['craft']); _, gr, gpr = shape(lr)
    # the hold across over the ladder's own current (as an offset): the hold at full speed over g
    ky = [np.interp(zf, [0.0] + l_['zs'], [0.0] + (np.array(l_['side_z']) / np.maximum(np.interp(l_['zs'], zf, g_), 1e-9)).tolist()) for l_, g_ in ((lr, gr), (lad['craft'], gc))]
    kc, wc = lp.floor_waves(fl); kb, wb = lp.floor_waves(flb)
    ks = np.array(sorted(set(np.round(kc, 9)) | set(np.round(kb, 9)))); fw = np.zeros((2, len(ks)))
    for q, (a, b) in enumerate(((kb, wb), (kc, wc))):
        for k_, w_ in zip(a, b):
            fw[q, int(np.argmin(np.abs(ks - k_)))] += w_
    fst = np.where(zone, float((ks * fw[1]).sum()), float((ks * fw[0]).sum()))
    cc, crr = damper(c)
    if c_craft is not None:
        cc = c_craft
    pk = lambda a, b: np.where(zone, a, b).astype(float)
    iz = np.where(zone)[0]
    m_tot = m_f + m_c; a0 = r40.a_rest()
    return dict(N=N, ds=ds, s=s, L=L, zone=zone, m_c=m_c, m_f=m_f.astype(float), EIz=EIz * ei_z, EIy=EIy * ei_y, eta=lp.ETA_FRAME, rigid=((int(iz[0]), int(iz[-1]) + 1) if (stiff and loaded) else None),
                k2=pk(d['craft']['stiff'] if k2_craft is None else k2_craft, d['rest']['stiff']), c2=pk(cc, crr), kinf=pk(lc['kinf'] * mag ** 2, lr['kinf']), Dp=pk(lc['Dp'] * mag ** 2, lr['Dp']), kap=pk(lc.get('kap_x', 1.0) * mag ** 2, 1.0), KY=np.stack(ky),
                tauc=pk(lc['tau_c'], lr['tau_c']), zf_h=float(zf[1]), G=np.stack([gr, gc]), GP=np.stack([gpr, gpc]), fk=ks, fw=fw, fstiff=fst, w0=m_tot * a0, a0=a0, tau=TAU,
                kmot=mo['k'], F_pk=mo['F'], f_stat=mo['f_stat'], e_lim=mo['e_lim'], cv=lad['craft']['kgm'] * AL['c'])


def a_out(v):
    """The outward acceleration against the speed over the casing (m/s2), from this sled's launch (SIM)."""
    L = launch(csv=True)
    return np.interp(v, L['s_v'], L['s_a_radial_net'])


def lift_share(t_up=-40.0, ramp=2.0, v1=V1, v2=V2):
    return lambda t, v: (max(0.0, min(1.0, (t - t_up) / ramp)) if t < 0 else max(0.0, min(1.0, (v2 - v) / (v2 - v1))))


def lift_run(M, t_on=-42.0, v_end=200.0, v1=V1, v2=V2, ramp=2.0, heat_dx=10.0, **kw):
    """The lift from the rests, the run on the floor and the hand-over, for this sled's launch."""
    L = launch(csv=True); k = int(np.searchsorted(L['s_v'], v_end)) + 2; x2 = float(np.interp(v2, L['s_v'], L['s_x']))
    kw.setdefault('t_end', float(L['s_t'][k - 1]))
    r = bd.body(M, L['s_t'][:k], L['s_v'][:k], L['s_x'][:k], L['s_F'][:k], a_out, lift_share(-40.0, ramp, v1, v2), t_on, x_lo=0.0, x_hi=M['L'] + x2, heat_dx=heat_dx, **kw)
    r['x2'] = x2
    return r


def on_ladders(M, v, a=None):
    """The places at which the ladders carry each meter at the speed v, to start a run from: carrier, frame, ladder current."""
    g = -float(a_out(v)) if a is None else a
    zf = np.arange(M['G'].shape[1]) * M['zf_h']; N = M['N']; z = np.zeros(N); cur = np.zeros(N, complex)
    W = math.pi * v / TAU * M['tauc']; m = M['m_f'] + M['m_c']
    load = np.where(M['zone'], (m * M['zone']).sum() / M['zone'].sum(), m) * abs(g) if M['rigid'] is not None else m * abs(g)
    for i in range(N):
        q = M['zone'][i]; P = M['kinf'][i] * M['G'][q] * M['GP'][q] * W[i] ** 2 / (1 + W[i] ** 2); k = int(np.argmax(P))
        if P[k] < load[i]:
            z[i] = np.nan; continue
        z[i] = np.interp(load[i], P[:k + 1], zf[:k + 1])
        ge = np.interp(z[i], zf, M['G'][q]); cur[i] = 1j * W[i] * ge / (1 - 1j * W[i])
    s = math.copysign(1.0, g)
    mf = np.where(M['zone'], (M['m_f'] * M['zone']).sum() / M['zone'].sum(), M['m_f']) if M['rigid'] is not None else M['m_f']
    return s * z, s * (z + mf * abs(g) / M['k2']), s * cur


def steady(M, v, T, share=0.0, waves=True, F=None, **kw):
    """The sled at a steady speed for T seconds, from the place at which the ladders (or the floor) carry it."""
    L = launch(csv=True); F = float(np.interp(v, L['s_v'], L['s_F'])) if F is None else F
    if share >= 1.0:
        kw.setdefault('z_start', 0.0); kw.setdefault('zc_start', 0.0)
        kw.setdefault('z_start', 0.0)
    else:
        zc, z, cur = on_ladders(M, v); kw.update(z_start=z, zc_start=zc, a_start=cur)
    if waves:
        kw.setdefault('waves_y', WAVES)
    return bd.body(M, [0.0, T], [v, v], [0.0, v * T], [F, F], lambda q: a_out(v) * np.ones(np.shape(q)), lambda a, b: share, 0.0, T, **kw)


WAVES = ((1e-3, 300.0, 0.3), (1e-3, 1e3, 1.1), (1e-3, 3e3, 2.0), (1e-3, 1e4, 3.1), (1e-3, 3e4, 4.4), (1e-3, 1e5, 5.2))       # the stators' and the walls' line across the track: 1 mm each [ASSUMED, as round 45 has them toward the casing]


def ride(M, v0, v1, T=None, waves=True, **kw):
    """The launch itself between two speeds, on the ladders, with its own speed, thrust and load in time."""
    L = launch(csv=True); i0 = int(np.searchsorted(L['s_v'], v0)); i1 = int(np.searchsorted(L['s_v'], v1))
    zc, z, cur = on_ladders(M, float(L['s_v'][i0]))
    if waves:
        kw.setdefault('waves_y', WAVES)
    t = L['s_t'][i0:i1 + 2]
    return bd.body(M, t, L['s_v'][i0:i1 + 2], L['s_x'][i0:i1 + 2], L['s_F'][i0:i1 + 2], a_out, lambda a, b: 0.0, float(t[0]), float(t[-2]) if T is None else float(t[0]) + T, z_start=z, zc_start=zc, a_start=cur, **kw)


def v_at(r, t):
    return float(np.interp(t, bd.col(r, 't'), bd.col(r, 'v')))


def outcome(r):
    if r['lost'] is not None:
        return 'LOST at %.2f s, %.0f m/s' % (r['lost'], v_at(r, r['lost']))
    if r['touched'] is not None:
        return 'AT A WALL at %.2f s, %.0f m/s' % (r['touched'], v_at(r, r['touched']))
    return 'held'


# ----------------------------------------------------------------------------------------------------------------------
# PART LAD: the carried ladder at low speed, and its hold across the track
# ----------------------------------------------------------------------------------------------------------------------
def part_lad():
    log = Log('partLAD_ladder.txt'); d = designs(); lad = ladders(); mo = motor(); L = launch(csv=True); out = {}
    log('The carried sled\'s ladders at low speed (SIM: round 45\'s ladder wave by wave; FORMULA P3: round 48\'s one circuit fitted to it), for each meter and both walls.')
    kgm, extra = sled_masses(); fl, flb, fle = floors()
    m1 = M_SC / L_CRAFT + M_REST + d['craft']['m_mag'] + fl['m_sled']; m2 = M_REST + d['craft']['m_mag'] + fl['m_sled']; m3 = M_REST + d['rest']['m_mag'] + flb['m_sled']
    log('   Mass on each meter: %.0f kg under the spacecraft (200 m), %.0f on the 20 m beyond each end, %.0f along the rest (9,760 m).  Sled %.0f t, loaded %.0f t.' % (m1, m2, m3, L['sled'] / 1e3, L['sled'] / 1e3 + M_SC / 1e3))
    log('   Launch %.1f min, braking %.1f min at %.2f m/s2 (SIM, %s)' % (L['minutes'], L['b_min'], L['b_g'] * G0, L['log']))
    out['mass'] = dict(craft=m1, ends=m2, rest=m3, sled=L['sled'], minutes=L['minutes'], b_min=L['b_min'], b_g=L['b_g'])
    for k, nm in (('craft', 'UNDER THE SPACECRAFT'), ('rest', 'ALONG THE REST')):
        l = lad[k]
        log(); log('%s: %.3f MA-turns, %.0f kg of magnets on a meter.  Push at full speed %.2f MN/m for each meter off the middle line, half of it at %.1f m/s; circuit %.1f ms.' % (nm, d[k]['NI'] / 1e6, d[k]['m_mag'], l['kinf'] / 1e6, l['vc'], l['tau_c'] * 1e3))
        log('   %8s | %12s %10s | %12s %12s | %10s %10s' % ('m/s', 'push MN/m', 'circuit', 'drag N', 'heat W', 'rail/mean', 'rung/mean'))
        for i, v in enumerate(l['v']):
            log('   %8.0f | %12.3f %10.3f | %12.3f %12.1f | %10.2f %10.2f   (at 2 mm)' % (v, l['kz'][i] / 1e6, l['kinf'] * lp.one_pole(v / l['vc']) / 1e6, l['drag'][i], l['drag'][i] * v, *l['hot'][i]))
        log('   HOLD ACROSS THE TRACK at full speed, N/m on each meter, against the offset from the middle line:')
        log('      ' + '; '.join('%.0f mm %.0f' % (a * 1e3, b) for a, b in zip(l['zs'], l['side_z'])))
        chk = [2 * r42.side_stiffness(d[k]['T'], U_REL, a) for a in (0.002, 0.01, 0.05)]
        log('      round 42\'s own formula (its circuit model): 2 mm %.0f, 10 mm %.0f, 50 mm %.0f' % tuple(chk))
        out[k] = dict(l, side_r42=chk)
    log()
    log('ALONG THE LAUNCH: where the sled rides, the ladders\' hold across there, and the motor\'s own sideways pull or push (Q5) on each meter for each meter off the middle.')
    log('   %8s %8s | %9s %12s | %9s %12s | %10s | %s' % ('m/s', 'load g', 'craft mm', 'hold N/m', 'rest mm', 'hold N/m', 'motor N/m', 'held by the ladders alone if the motor pulls'))
    rows = []
    M = chain()
    for v in (120., 200., 500., 1000., 2000., 4000., 5000., 6000., 6500., V_ZERO, 7500., 8000., 10000., 12000., 15800., 20000., 25000., 28000., 30000.):
        a = abs(float(a_out(v))); F = float(np.interp(v, L['s_v'], L['s_F'])); km = mo['k'] * F; r = []
        for k, m in (('craft', M_SC / ZONE + m2), ('rest', m3)):
            l = lad[k]; zf, g, gp = shape(l); P = l['kinf'] * g * gp * lp.one_pole(v / l['vc']); q = int(np.argmax(P)); z = float(np.interp(m * a, P[:q + 1], zf[:q + 1]))
            r += [z, float(np.interp(z, [0.0] + l['zs'], [0.0] + l['side_z'])) * lp.one_pole(v / l['vc'])]
        rows.append([v, a / G0] + r + [km]); w = ('both' if min(r[1], r[3]) > km else 'craft only' if r[1] > km else 'neither')
        log('   %8.0f %8.3f | %9.2f %12.0f | %9.2f %12.0f | %10.0f | %s' % (v, a / G0, r[0] * 1e3, r[1], r[2] * 1e3, r[3], km, w))
    out['along'] = rows
    log()
    log('WHY THE HOLD CHANGES SIGN.  A ladder centers the sled between a wall\'s faces only if the magnets\' field at its rails falls ever more slowly with distance.  Close to a wide, tall coil it')
    log('   falls ever faster at first.  The rails lie level with the middles of the magnets\' halves.  With magnets 0.5 m high the rails are far enough away, with 0.8 m they are not.')
    log('   The rest\'s magnets at 2 mm, 700 m/s, N/m^3 (hold over offset squared), against the magnets\' height, the rails\' share of it, and the room:')
    rows = []
    for hm in (0.5, 0.8):
        for hc in (0.35, 0.5, 0.65, 0.75, 0.9):
            q = d['rest']; T = r42.wall(q['NI'], 0.05, hm, 2.0, q['ac'], q['wm'], AL, r42.D_PER_POLE, 2, True, q['wmy'], hc, r42.D_KIND, r42.D_AR); T.NI = q['NI']; Lf = lp.fill(T)
            rows.append([hm, hc, Lf.push(700., 0.002, 40) / 0.002 / 40, Lf.side(700., 0.002, 40) / 0.002 ** 2 / 40])
            log('      %.1f m high, rails %.2f of it apart: push %.2f MN/m, hold %+.2e' % (hm, hc, rows[-1][2] / 1e6, rows[-1][3]))
    out['why'] = rows
    jsave(out, 'partLAD.json'); log.close()


# ----------------------------------------------------------------------------------------------------------------------
# PART CHK
# ----------------------------------------------------------------------------------------------------------------------
def chain48(loaded=True, mag=1.0):
    """Round 48's own sled (its build) put into this round's engine."""
    M = lp.build(loaded, loaded); lad = lp.ladder_tables(); N = M['N']; fl, flb = lp.floors(); kc, wc = lp.floor_waves(fl); kb, wb = lp.floor_waves(flb)
    ks = np.array(sorted(set(np.round(kc, 9)) | set(np.round(kb, 9)))); fw = np.zeros((2, len(ks)))
    for q, (a, b) in enumerate(((kb, wb), (kc, wc))):
        for k_, w_ in zip(a, b):
            fw[q, int(np.argmin(np.abs(ks - k_)))] += w_
    z = M['zone'].astype(np.int64); iz = np.where(z)[0]; mo = motor(); a0 = lp.a_rest(); G = np.stack(M['g']); GP = np.stack(M['gp'])
    return dict(N=N, ds=M['ds'], s=M['s'], L=L_SLED, zone=z, m_c=M['m_c'].astype(float), m_f=M['m_fr'].astype(float), EIz=M['EIz'], EIy=M['EIy'], eta=lp.ETA_FRAME, rigid=(int(iz[0]), int(iz[-1]) + 1) if loaded else None,
                k2=M['k2'].astype(float), c2=M['c2'].astype(float), kinf=np.where(z, M['kinf'] * mag ** 2, M['kinf']), Dp=np.where(z, M['Dp'] * mag ** 2, M['Dp']), kap=np.where(z, M['kap'] * mag ** 2, M['kap']), KY=G.copy(), tauc=M['tau_c'].astype(float), zf_h=float(M['zf'][1]),
                G=G, GP=GP, fk=ks, fw=fw, fstiff=np.where(z, (ks * fw[1]).sum(), (ks * fw[0]).sum()), w0=(M['m_c'] + M['m_fr']) * a0, a0=a0, tau=TAU, kmot=mo['k'], F_pk=mo['F'], f_stat=mo['f_stat'], e_lim=mo['e_lim'], cv=M['coil_kgm'] * AL['c'])


def part_chk():
    log = Log('partCHK_checks.txt'); out = {}
    log('1. THE COMPILED ENGINE AGAINST ROUND 48\'S OWN RUNS.  Round 48\'s sled, floor, ladder and launch in this round\'s engine; its kept runs (partD3_runs.json) beside it.')
    R = json.load(open(os.path.join(ROOT, 'runs', 'round48_logs', 'partD3_runs.json'))); L = lp.the_launch(); M = chain48(); x2 = float(np.interp(120., L['s_v'], L['s_x']))
    an = lambda v: np.interp(v, L['s_v'], L['s_a_radial_net'])

    def go(M=M, v_end=200.0, share=lift_share(), **kw):
        k = int(np.searchsorted(L['s_v'], v_end)) + 2
        kw.setdefault('t_end', float(L['s_t'][k - 1]))
        return bd.body(M, L['s_t'][:k], L['s_v'][:k], L['s_x'][:k], L['s_F'][:k], an, share, -42.0, x_lo=0.0, x_hi=L_SLED + x2, heat_dx=10.0, **kw)

    def back(mag, **kw):
        a_b = L['b_g'] * G0; ts = 230.0 / a_b; M_ = chain48(False, mag); r0 = R['the empty sled coming back']
        tt = np.linspace(0, ts, 400); vv = 230.0 - a_b * tt
        lad = lp.ladder_tables(); z = np.zeros(M_['N']); cur = np.zeros(M_['N'], complex)
        for key, sel in (('craft', M_['zone'] == 1), ('rest', M_['zone'] == 0)):
            l = lad[key]; m = (M_['m_f'] + M_['m_c'])[sel]; ze = m * M_['a0'] / (l['kinf'] * (mag ** 2 if key == 'craft' else 1.0) * lp.one_pole(230.0 / l['vc'])); wt = math.pi * 230.0 / TAU * l['tau_c']
            z[sel] = ze; cur[sel] = 1j * wt * ze / (1 - 1j * wt)
        M_['rest_before'] = False
        return bd.body(M_, np.append(tt, ts + 5.0), np.append(vv, 0.0), np.append(115.0 * ts * 0 + 230.0 * tt - a_b * tt ** 2 / 2, 230.0 * ts / 2), np.append(np.full(400, L['b_F'] * 1e6), 0.0), an, lambda t, v: max(0.0, min(1.0, (120.0 - v) / 40.0)),
                       0.0, ts + 5.0, z_start=z + M_['m_f'] * M_['a0'] / M_['k2'], zc_start=z, a_start=cur, **kw)
    jobs = {'chk_base': go, 'chk_noctrl': lambda: go(ctrl=False, y0=1e-4), 'chk_20mm': lambda: go(y0=0.020), 'chk_nodamp': lambda: go(damp=False), 'chk_back': lambda: back(1.0), 'chk_back01': lambda: back(0.1), 'chk_half': lambda: go(dt=2.5e-4)}
    r = many(jobs); names = {'chk_base': 'base', 'chk_noctrl': 'no control from the lift', 'chk_20mm': 'set down 20 mm off', 'chk_nodamp': 'no dampers', 'chk_back': 'the empty sled coming back', 'chk_back01': 'the empty sled coming back, heavy magnets at a tenth', 'chk_half': 'half the step'}
    log('   %-54s | %9s %9s | %9s %9s | %8s %8s | %-26s %-26s' % ('', 'craft mm', 'round 48', 'rest mm', 'round 48', 'heat K', 'r. 48', 'outcome', 'round 48'))
    for k, nm in names.items():
        a, b = r[k], R[nm]; e48 = 'LOST at %.2f s' % b['lost'] if b['lost'] is not None else ('AT A WALL at %.2f s' % b['touched'] if b['touched'] is not None else 'held')
        log('   %-54s | %9.2f %9.2f | %9.2f %9.2f | %8.2f %8.2f | %-26s %-26s' % (nm, a['big']['zc_zone'] * 1e3, b['big']['zc_zone'] * 1e3, a['big']['zc_rest'] * 1e3, b['big']['zc_rest'] * 1e3, a.get('heat_K', float('nan')), b['heat_K'], outcome(a), e48))
        out[k] = dict(here=a['big'], r48=b['big'], o=outcome(a), o48=e48)
    log('   (round 48 measures the two offsets from the start of the thrust; here they include the lift, so only the runs that start on the ladders compare in those two columns.)')
    log()
    log('2. A SWING ACROSS THE TRACK with a known answer: the motor pushing to the middle (above 90 degrees), no ladders\' hold, no control: period 2 pi sqrt(m / k).')
    M2 = chain(loaded=False); M2['kap'] = M2['kap'] * 0; M2['EIy'] = 0.0; M2['rest_before'] = False; F = motor()['F']
    q = steady(M2, 1000.0, 20.0, waves=False, kmot_sign=-1.0, ctrl=False, y0=1e-3, F=F); sn = bd.col(q, 'y_rms'); t = bd.col(q, 't'); i = np.where((sn[1:-1] < sn[:-2]) & (sn[1:-1] < sn[2:]))[0] + 1
    Tr = 2 * float(np.mean(np.diff(t[i]))); m3 = float((M2['m_f'] + M2['m_c'])[-1]); Tf = 2 * math.pi * math.sqrt(m3 / (motor()['k'] * F))
    log('   run %.3f s, formula %.3f s' % (Tr, Tf)); out['swing'] = [Tr, Tf]
    log('   The same, pulled to the walls: doubling time in the run %.4f s, ln 2 sqrt(m / k) = %.4f s' % (bd.doubling(*(lambda w: (bd.col(w, 't'), bd.col(w, 'y_rest')))(steady(M2, 1000.0, 3.0, waves=False, kmot_sign=1.0, ctrl=False, y0=1e-5, F=F, rec=0.002)), 1e-4, 1e-2), math.log(2) * math.sqrt(m3 / (motor()['k'] * F))))
    jsave(out, 'partCHK.json'); log.close()


# ----------------------------------------------------------------------------------------------------------------------
# PART A: the lift and the hand-over
# ----------------------------------------------------------------------------------------------------------------------
def a_cases():
    Ml = lambda **k: chain(**k)
    L = launch(csv=True); tv = lambda v: float(np.interp(v, L['s_v'], L['s_t']))
    c = {'as designed, the spacecraft at the rear': lambda: lift_run(Ml(), snaps=(0.0, tv(120.0))),
         'the spacecraft at the middle': lambda: lift_run(Ml(where='middle')),
         '1 mm off, control as designed': lambda: lift_run(Ml(), y0=1e-3),
         'control 20 ms late': lambda: lift_run(Ml(), y0=1e-3, delay=0.020),
         'control 50 ms late': lambda: lift_run(Ml(), y0=1e-3, delay=0.050),
         'control 100 ms late': lambda: lift_run(Ml(), y0=1e-3, delay=0.100),
         'no control from the lift': lambda: lift_run(Ml(), ctrl=False, y0=1e-4),
         'set down 20 mm off': lambda: lift_run(Ml(), y0=0.020),
         'side push of 1 MN for 1 s, standing': lambda: lift_run(Ml(), push=(1e6, -10.0, 1.0)),
         'side push of 1 MN for 1 s at 40 m/s': lambda: lift_run(Ml(), push=(1e6, tv(40.0), 1.0)),
         'floor 3% high under the spacecraft': lambda: lift_run(Ml(), floor_err=0.03),
         'floor 3% low under the spacecraft': lambda: lift_run(Ml(), floor_err=-0.03),
         'no dampers': lambda: lift_run(Ml(), damp=False),
         'hand-over 120 to 160 m/s': lambda: lift_run(Ml(), v1=120.0, v2=160.0, v_end=240.0),
         'floor\'s current up over 10 s': lambda: lift_run(Ml(), ramp=10.0),
         'half the time step': lambda: lift_run(Ml(), dt=2.5e-4),
         'pieces of 5 m': lambda: lift_run(Ml(ds=5.0)),
         'no stiffness from the spacecraft, stretches of 100 m': lambda: lift_run(Ml(stiff=False), y_noise=1e-6),
         'no stiffness from the spacecraft, stretches of 50 m': lambda: lift_run(Ml(stiff=False), l_ctrl=50.0, y_noise=1e-6)}
    return c


def clean(s):
    return ''.join(ch if ch.isalnum() else '_' for ch in s)


HEAD = '   %-56s | %7s %7s %7s | %7s %7s | %6s %6s | %7s %7s | %s'


def line(log, nm, r, hot):
    b = r['big']
    # the largest offsets from the moment the thrust starts
    t = bd.col(r, 't'); s = t > 0.5
    f = lambda k: float(np.abs(bd.col(r, k)[s]).max()) * 1e3 if s.any() else float('nan')
    log('   %-56s | %7.2f %7.2f %7.2f | %7.2f %7.2f | %6.2f %6.2f | %7.2f %7.2f | %s' % (nm, f('zc_zone_max'), f('zc_rest_max'), f('z_zone'), b['y_zone'] * 1e3, b['y_rest'] * 1e3, r.get('heat_K', float('nan')), r.get('heat_K', float('nan')) * hot, b['f_ctrl_zone'] / 1e3, b['f_ctrl_rest'] / 1e3, outcome(r)))
    return dict(craft=f('zc_zone_max'), rest=f('zc_rest_max'), frame=f('z_zone'), y=b['y_zone'] * 1e3, y_rest=b['y_rest'] * 1e3, heat=r.get('heat_K'), o=outcome(r), big=b)


def floor_table(track, sled, x2, strip=None):
    """The floor's mass, tape and cold for this sled on one tape (round 48's Q7 for the cold)."""
    keep = r44.tape_for
    fl, flb, fle = floors(sled, track); T = cr.t_of(track); H = ZONE + x2; Lt = L_SLED - ZONE; out = {}
    for nm, f in (('heavy', fl), ('light', flb), ('empty', fle)):
        q = cr.floor_cold(f, T, T < 63.0); out[nm] = dict(kgm=f['m_track'], tape=f['kg_t'], NI=f['NIt'], B=f['Bt'], q70=q['q70'], qT=q['qT'], sled=f['m_sled'], I=q['I_turn'], stiff=-f['stiff'])
    out.update(T=T, t=(out['heavy']['kgm'] * H + out['light']['kgm'] * Lt) / 1e3, tape_t=(out['heavy']['tape'] * H + out['light']['tape'] * Lt) / 1e3, q70=out['heavy']['q70'] * H + out['light']['q70'] * Lt, qT=out['heavy']['qT'] * H + out['light']['qT'] * Lt, H=H, Lt=Lt)
    for rule in ('book', 'plants 400', 'plants 300'):
        out[rule] = out['q70'] * cr.ww(T if T >= 63 else 70.0, rule) + (out['qT'] * cr.ww(T, rule) if T < 63 else 0.0)
    return out


def part_a():
    log = Log('partA_lift_and_hand_over.txt'); out = {}; L = launch(csv=True); d = designs(); fl, flb, fle = floors(); lad = ladders(); x2 = float(np.interp(V2, L['s_v'], L['s_x']))
    log('Part A.  The lift and the hand-over for the carried sled, the spacecraft at the rear.  SIM: round 48\'s chain of 1,000 pieces of 10 m (P1 to P9), with this sled\'s magnets, ladder, floor and launch.')
    log('   It gains %.2f m/s each second at the start and passes 80 m/s after %.1f s and %.0f m, 120 m/s after %.1f s and %.0f m.' % (L['s_a'][0], np.interp(80., L['s_v'], L['s_t']), np.interp(80., L['s_v'], L['s_x']), np.interp(120., L['s_v'], L['s_t']), x2))
    log('   The floor is needed until the last part of the sled has handed over: 10,000 + %.0f = %.0f m.' % (x2, L_SLED + x2))
    log()
    log('THE FLOOR ON MEASURED TAPE (FORMULA: round 44\'s floor(), the Theva AP sample at its lowest value over the angles).  Heavy: the length that the spacecraft\'s 240 m pass over, %.0f m.' % (ZONE + x2))
    log('   %-34s | %9s %9s %9s | %9s %9s | %9s %8s | %10s %9s %9s | %s' % ('tape of the floor', 'heavy', 'light', 'all', 'tape', 'kA-turns', 'A a turn', 'T', 'heat kW', 'at 20 K', 'comp. MW', '(book\'s rule; plants of 400 and 300 K)'))
    for nm, tr in (('Theva AP in nitrogen at 70 K', FLOOR_TAPE), ('Theva AP in hydrogen at 20 K', 'm:theva_ap:20:low')):
        q = floor_table(tr, SLED_TAPE, x2); out[nm] = q
        log('   %-34s | %6.1f kg %6.1f kg %7.1f t | %7.1f t %5.0f, %2.0f | %9.0f %8.2f | %10.1f %9.2f %9.2f | %.2f, %.2f' % (nm, q['heavy']['kgm'], q['light']['kgm'], q['t'], q['tape_t'], q['heavy']['NI'] / 1e3, q['light']['NI'] / 1e3, q['heavy']['I'], q['heavy']['B'], q['q70'] / 1e3, q['qT'] / 1e3, q['book'] / 1e6, q['plants 400'] / 1e6, q['plants 300'] / 1e6))
    R48 = json.load(open(os.path.join(ROOT, 'runs', 'round48_logs', 'partD3.json')))['sizes']
    log('   Round 48\'s floor for round 45\'s sled (the repository\'s own 70 K file): %.1f kg and %.1f kg on a meter.' % (R48['fl']['m_track'], R48['flb']['m_track']))
    log('   Each newton: the floor holds the gap with %.3f MN/m on each meter under the spacecraft and %.1f kN/m along the rest, and pushes off the middle with the same.' % (-fl['stiff'] / 1e6, -flb['stiff'] / 1e3))
    jobs = {'A_' + clean(k): f for k, f in a_cases().items()}; r = many(jobs); hot = max(max(lad[k]['hot'][lad[k]['v'].index(100.0)]) for k in lad)
    b = r['A_' + clean('as designed, the spacecraft at the rear')]
    log(); log('THE SEQUENCE, as designed.  Minus 42 s: the stators on.  Minus 40 s: the floor\'s current up over 2 s.  0 s: the thrust.')
    log('   %8s %8s %8s | %6s | %9s %9s %9s | %8s %8s | %9s' % ('s', 'm/s', 'm', 'floor', 'frame mm', 'magnets', 'rest', 'ladders', 'floor', 'drag kN')); seq = []
    for tq in [-42., -39., -38., -35., -30., -20., -0.1] + [float(np.interp(v, L['s_v'], L['s_t'])) for v in (5., 10., 40., 80., 90., 100., 110., 120., 150., 195.)]:
        i = int(np.argmin(np.abs(bd.col(b, 't') - tq))); q = b['rec'][i]; seq.append(q.tolist())
        log('   %8.1f %8.1f %8.0f | %6.2f | %9.2f %9.2f %9.2f | %7.0f%% %7.0f%% | %9.1f' % (q[0], q[1], q[2], q[3], q[4] * 1e3, q[5] * 1e3, q[7] * 1e3, 100 * q[12], 100 * q[13], q[14] / 1e3))
    t = bd.col(b, 't'); z = np.abs(bd.col(b, 'z_zone')); pre = t < 0
    for lim in (5e-3, 1e-3):
        ok = pre & (z < lim); log('   Within %.0f mm of the middle line %s after the floor\'s current starts up.' % (lim * 1e3, '%.1f s' % (t[ok][0] + 40.0) if ok.any() else 'NOT (it is %.1f mm off when the thrust starts)' % (z[pre][-1] * 1e3)))
        out['within_%g' % lim] = float(t[ok][0] + 40.0) if ok.any() else None
    out['seq'] = seq
    log(); log('EVERY RUN.  Offsets in mm from the start of the thrust (toward the floor) or at any time (across).  Motor: the most sideways push by control on a meter, kN.  Here the motor is taken to pull the sled to its walls (as in round 48).')
    log(HEAD % ('', 'craft', 'rest', 'frame', 'across', 'across', 'ladder', 'hottest', 'motor', 'motor', '')); log(HEAD % ('', 'mm', 'mm', 'mm', 'craft', 'rest', 'K', 'metal K', 'craft', 'rest', ''))
    out['runs'] = {}
    for k in a_cases():
        out['runs'][k] = line(log, k, r['A_' + clean(k)], hot)
    q = r['A_' + clean('no control from the lift')]; tt = bd.col(q, 't') > -40.0
    log('   With no control: doubling time across the track %.3f s (by formula ln 2 sqrt(m / k) = %.3f s).' % (bd.doubling(bd.col(q, 't')[tt], bd.col(q, 'y_zone')[tt], 3e-4, 3e-2), math.log(2) * math.sqrt((M_SC / L_CRAFT + M_REST + d['craft']['m_mag'] + fl['m_sled']) / -fl['stiff'])))
    hx = b['heat_x0'] + np.arange(len(b['heat'])) * b['heat_dx']; hm = r['A_' + clean('the spacecraft at the middle')]
    log('   THE LADDERS\' HEAT along the track, K (the hottest metal %.2f times this):' % hot)
    for nm, q in (('rear', b), ('middle', hm)):
        log('      %-7s' % nm + '  '.join('%.0f m: %.2f' % (x, float(np.interp(x, hx, q['heat']))) for x in (0, 300, 600, 800, 900, 1000, 1200, 2500, 5000, 5600, 5800, 6000, 8000, 10500, 11000)) + '   most %.2f at %.0f m' % (q['heat_K'], q['heat_X']))
    out['hot'] = hot
    # the frame's pull
    a0 = float(L['s_a'][0]); f = L['s_F'][0] / L_SLED; m3 = M_REST + d['rest']['m_mag'] + flb['m_sled']; mz = M_SC + (M_REST + d['craft']['m_mag'] + fl['m_sled']) * ZONE
    Tr = mz * a0 - f * ZONE; A = lp.M_FRAME / lp.RHO_CF
    log(); log('THE PULL ALONG THE FRAME (FORMULA).  The motor pushes every meter of sled alike; the spacecraft needs far more than its own stretch gives.  At the start (%.2f m/s2):' % a0)
    log('   at the rear: the frame ahead of the spacecraft pulls it with %.1f MN (%.0f t at sea level), %.0f MPa in the frame\'s %.3f m2 of carbon fibre if all of it carries.  At the middle: %.1f MN of pull ahead and %.1f MN of push behind.' % (Tr / 1e6, t_sea(Tr), Tr / A / 1e6, A, Tr / 2e6, Tr / 2e6))
    out['pull'] = dict(rear=Tr, A=A, stress=Tr / A)
    jsave(out, 'partA.json'); log.close()


# ----------------------------------------------------------------------------------------------------------------------
# PART B: the hold across the track
# ----------------------------------------------------------------------------------------------------------------------
def soft_gains(M, kp=3.0, zeta=0.7):
    """The control's gains off the floor, set by the motor's own pull at full thrust alone (N/m and N s/m on each meter)."""
    k = M['kmot'] * M['F_pk']
    m = M['m_f'] + M['m_c']
    if M['rigid'] is not None:
        a, b = M['rigid']; m = m.copy(); m[a:b] = m[a:b].mean()
    return kp * k * np.ones(M['N']), 2 * zeta * np.sqrt((kp - 1) * k * m)


def volts(sign):
    """The coil's voltage along the launch if the stator's flux lies against the sled's (sign -1: the stator pushes the sled
    away; this is how lsm_simulation.py works its voltage out) or with it (+1: it pulls).  Peak V, and MVA for a coil."""
    import lsm_config as cfg, lsm_physics as phys
    out = []
    for v in (1000., 5000., 7000., 10000., 15000., 20000., 25000., 30000.):
        s = 1.0 if v <= cfg.V_CORNER else cfg.V_CORNER / v
        B = cfg.B_SLED_NOMINAL * s ** cfg.ALPHA_SLED; I = cfg.I_PEAK * s ** (1 - cfg.ALPHA_SLED)
        E = phys.calc_EMF(cfg.N_STATOR, v, B, cfg.W_COIL, cfg.K_W); X = 2 * math.pi * phys.calc_frequency(v, cfg.TAU_P) * cfg.L_COIL * I
        row = [v, E, X, I]
        for d in (60.0, 90.0):
            row.append(phys.calc_coil_voltage(E, X, math.radians(d), demagnetizing=sign < 0))
        out.append(row)
    return out


def flat_ladder(NI, ac, hm=0.5, hc=0.5, tau=2.0, clear=0.05, T_op=20.0):
    """A ladder that lies flat on the deck, its rails along the track and side by side, with split magnets above it on one
    face only: a move across the track drives its currents (N5).  Round 45's ladder wave by wave, turned on its side."""
    tape = tm.tape12('theva_ap', T_op, None, 'design'); wm = 0.04
    for _ in range(30):
        wmy = wm / 2; T = r42.wall(1e6, clear, hm, tau, ac, wm, AL, r42.D_PER_POLE, 2, True, wmy, hc, r42.D_KIND, r42.D_AR); T.NI = NI
        B = r42.magnet_peak(tau, T.lm, hm, wm, wmy, NI, None, sides=1, parts=T.parts); n = NI / (r42.HALF * tape(max(B, 0.1)))
        w2 = math.sqrt(2 * n * 0.012 * r37.TAPE_T / r42.FILL)
        if abs(w2 - wm) < 1e-5:
            break
        wm = 0.5 * (wm + w2)
    bars = sum(2.0 * (T.lm + ph) for _, _, ph in T.parts); m_mag = n * r42.TAPE_KGM * bars / tau * (1 + r37.CRYO) * (1 + r37.STRUCT)
    Lf = lp.fill(T); n_p = 40; per = 1.0 / (n_p * tau); y0 = 0.002; V = np.array([5., 10., 20., 30., 50., 80., 120., 200., 700., 7000., 30000.]); k, dr = [], []
    for v in V:
        o = Lf.solve(v, y0, n_p, both=False); k.append(o['Fz'] * per / y0); dr.append(o['drag'] * per)
    k = np.array(k); dr = np.array(dr); kinf = float(k[-1]); W2 = np.maximum(k / kinf, 1e-9) / np.maximum(1 - k / kinf, 1e-9); i = int(np.argmin(np.abs(k / kinf - 0.5))); vc = float(V[i] / math.sqrt(W2[i]))
    D = float((dr[6] * V[6]) / (y0 ** 2 * lp.one_pole(V[6] / vc)))
    o = Lf.solve(U_REL, 0.02, 12, both=False)
    area = 2 * (2 * (wm + wmy) + 8 * r42.CRYO_WALL) * 2 * (T.lm + hm) / tau / 2      # round 42's count of a cryostat's wall, one row
    return dict(NI=NI, ac=ac, hm=hm, B=float(B), m_mag=m_mag, m_lad=T.kgm, kinf=kinf, vc=vc, tau_c=tau / (math.pi * vc), D=D, v=V.tolist(), k=k.tolist(), drag=dr.tolist(), lift20=o['Fy'] / (12 * tau), push20=o['Fz'] / (12 * tau), drag20=o['drag'] / (12 * tau), area=area, wm=wm)


def part_b():
    log = Log('partB_across_the_track.txt'); out = {}; L = launch(csv=True); mo = motor(); lad = ladders(); d = designs(); floors(); M = chain(); M['rest_before'] = False; Mr = M
    Ms = chain(stiff=False); Ms['rest_before'] = False
    kp, kd = soft_gains(M)
    log('Part B.  The hold across the track for the carried sled.  SIM (round 48\'s chain, this round\'s engine), the spacecraft at the rear.')
    log('"Pulls": each stator pulls the sled toward its own wall (round 43\'s Q5 at 60 degrees, as rounds 43 and 48 took it).  "Pushes": each stator pushes it away for the same thrust (120 degrees).')
    log('The line of the stators and of the ladders\' walls is taken to wave across the track by 1 mm at each of six lengths from 300 m to 100 km [ASSUMED].')
    log()
    seg = lambda v0, v1, **k: (lambda: ride(M, v0, v1, rec=0.1, **k))
    tv = lambda v: float(np.interp(v, L['s_v'], L['s_t']))
    jobs = {
        'B_orb pulls, control on': seg(5500., 8500., kp_abs=kp, kd_abs=kd),
        'B_orb pulls, no control': seg(5500., 8500., ctrl=False),
        'B_orb pulls, control stops at 6,900 m/s': seg(5500., 8500., kp_abs=kp, kd_abs=kd, off_t=tv(6900.)),
        'B_orb at 90 degrees, no control': seg(5500., 8500., ctrl=False, kmot_sign=0.0),
        'B_orb pushes, no control': seg(5500., 8500., ctrl=False, kmot_sign=-1.0),
        'B_orb pushes, control on': seg(5500., 8500., kp_abs=kp, kd_abs=kd, kmot_sign=-1.0),
        'B_orb pushes, only a damper by control, 200 ms late': seg(5500., 8500., kp_abs=0.0, kd_abs=0.2 * kd, kmot_sign=-1.0, delay=0.2, l_ctrl=1000.0),
        'B_low pushes, only a damper by control, 200 ms late, from 150 m/s': seg(150., 2000., kp_abs=0.0, kd_abs=0.2 * kd, kmot_sign=-1.0, delay=0.2, l_ctrl=1000.0),
        'B_low pushes, that damper stops for good at 1,000 m/s, from 150 m/s': seg(150., 2000., kp_abs=0.0, kd_abs=0.2 * kd, kmot_sign=-1.0, delay=0.2, l_ctrl=1000.0, off_t=tv(1000.)),
        'B_low pulls, no control, from 150 m/s': seg(150., 600., ctrl=False),
        'B_low pushes, no control, from 150 m/s': seg(150., 2000., ctrl=False, kmot_sign=-1.0),
        'B_low pushes, control on, from 150 m/s': seg(150., 2000., kp_abs=kp, kd_abs=kd, kmot_sign=-1.0),
        'B_low pushes, a full damper by control, 50 ms late, 500 m, from 150 m/s': seg(150., 2000., kp_abs=0.0, kd_abs=kd, kmot_sign=-1.0, delay=0.05, l_ctrl=500.0),
        'B_low pushes, a full damper by control, 200 ms late, 500 m, from 150 m/s': seg(150., 2000., kp_abs=0.0, kd_abs=kd, kmot_sign=-1.0, delay=0.2, l_ctrl=500.0),
        'B_low pushes, half that damper, 100 ms late, 500 m, from 150 m/s': seg(150., 2000., kp_abs=0.0, kd_abs=0.5 * kd, kmot_sign=-1.0, delay=0.1, l_ctrl=500.0),
        'B_high pulls, control on, from 24 km/s': seg(24000., 24300., kp_abs=kp, kd_abs=kd), 'B_high pushes, control on, from 24 km/s': seg(24000., 24300., kp_abs=kp, kd_abs=kd, kmot_sign=-1.0),
        'B_high pushes, a full damper by control, 50 ms late, 500 m, from 24 km/s': seg(24000., 24300., kp_abs=0.0, kd_abs=kd, kmot_sign=-1.0, delay=0.05, l_ctrl=500.0),
        'B_high pushes, control on, from 29.8 km/s': seg(29800., 29990., kp_abs=kp, kd_abs=kd, kmot_sign=-1.0),
        'B_high pulls, no control, from 24 km/s': seg(24000., 24300., ctrl=False),
        'B_high pushes, no control, from 24 km/s': seg(24000., 24300., ctrl=False, kmot_sign=-1.0)}
    fl1 = {}
    for tgt, ac in ((10e3, 500e-6), (10e3, 200e-6), (25e3, 500e-6), (25e3, 1000e-6)):
        f0 = flat_ladder(50e3, ac); fl1['%g kN/m, rails of %.0f mm2' % (tgt / 1e3, ac * 1e6)] = flat_ladder(50e3 * math.sqrt(tgt / f0['kinf']), ac)
    f25 = fl1['25 kN/m, rails of 500 mm2']; f10 = fl1['10 kN/m, rails of 500 mm2']; flat = lambda f: (f['kinf'], f['tau_c'], f['D'])
    jobs.update({
        'B_orb pulls, no control, flat ladder of 25 kN': seg(5500., 8500., ctrl=False, flat=flat(f25)), 'B_orb pulls, no control, flat ladder of 10 kN': seg(5500., 8500., ctrl=False, flat=flat(f10)),
        'B_low pulls, no control, flat ladder of 25 kN, from 150 m/s': seg(150., 2000., ctrl=False, flat=flat(f25)),
        'B_lift flat ladder of 25 kN, control stops at 40 m/s': lambda: lift_run(chain(), flat=flat(f25), off_t=tv(40.), waves_y=WAVES), 'B_lift flat ladder of 25 kN, control stops at 120 m/s': lambda: lift_run(chain(), flat=flat(f25), off_t=tv(120.), waves_y=WAVES),
        'B_lift pushes, control stops at 120 m/s': lambda: lift_run(chain(), off_t=tv(120.), waves_y=WAVES, kmot_sign=-1.0), 'B_lift pushes, control stops at 40 m/s': lambda: lift_run(chain(), off_t=tv(40.), waves_y=WAVES, kmot_sign=-1.0),
        'B_lift pulls, control stops at 120 m/s': lambda: lift_run(chain(), off_t=tv(120.), waves_y=WAVES),
        'B_lift pulls, control, waves': lambda: lift_run(chain(), waves_y=WAVES), 'B_lift pushes, control, waves': lambda: lift_run(chain(), waves_y=WAVES, kmot_sign=-1.0),
        'B_lift the floor pushes sideways too, no motor control': lambda: lift_run(chain(), waves_y=WAVES, e_max=0.0, f_stat=0.0, floor_gain=0.1, kmot_sign=-1.0),
        'B_lift the floor pushes sideways, 1 MN at 40 m/s': lambda: lift_run(chain(), waves_y=WAVES, floor_gain=0.1, push=(1e6, tv(40.), 1.0), kmot_sign=-1.0)})
    # the supply: stretch and delay, on the floor and at 7 km/s
    ST = (10., 20., 50., 100., 200., 500., 1000.); DL = (0.002, 0.005, 0.010, 0.020, 0.030, 0.050, 0.100)
    for nm, MM in (('stiff', M), ('loose', Ms)):
        for st in ST:
            for dl in DL:
                jobs['B_sw_%s_floor_%g_%g' % (nm, st, dl * 1e3)] = (lambda MM=MM, st=st, dl=dl: steady(MM, 40.0, 6.0, share=1.0, l_ctrl=st, delay=dl, y0=1e-3, y_noise=1e-5))
    for st in ST + (2000., 5000.):
        for dl in DL + (0.2, 0.4):
            jobs['B_sw_7kms_%g_%g' % (st, dl * 1e3)] = (lambda st=st, dl=dl: steady(M, 7000.0, 12.0, l_ctrl=st, delay=dl, y0=1e-3, y_noise=1e-5, kp_abs=kp, kd_abs=kd))
            jobs['B_sp_7kms_%g_%g' % (st, dl * 1e3)] = (lambda st=st, dl=dl: steady(M, 7000.0, 12.0, l_ctrl=st, delay=dl, y0=1e-3, y_noise=1e-5, kp_abs=0.0, kd_abs=0.2 * kd, kmot_sign=-1.0))
    # a stretch of stator that is dead, fixed to the casing
    for v, sh, T in ((40.0, 1.0, 12.0), (150.0, 0.0, 12.0), (1000.0, 0.0, 14.0), (7000.0, 0.0, 14.0)):
        for Ld in (20., 50., 100., 500., 2000., 10000.):
            for nm, sg in (('pulls', 1.0), ('pushes', -1.0)):
                g = {} if sh else dict(kp_abs=kp, kd_abs=kd)
                X0 = (200.0 if sh else 11000.0)                     # on the floor the dead stretch lies just ahead of the spacecraft, elsewhere ahead of the sled
                jobs['B_dead_%g_%g_%s' % (v, Ld, nm)] = (lambda v=v, sh=sh, T=T, Ld=Ld, sg=sg, g=g, X0=X0: steady(M, v, T, share=sh, dead=(X0 + 60.0, X0 + 60.0 + Ld), y0=1e-3 if sh else 0.0, kmot_sign=sg, **g))
            if sh:
                jobs['B_deadfl_%g_%g' % (v, Ld)] = (lambda v=v, T=T, Ld=Ld, X0=X0: steady(M, v, T, share=1.0, dead=(X0 + 60.0, X0 + 60.0 + Ld), y0=1e-3, kmot_sign=-1.0, floor_gain=0.1))
    r = many({clean(k): f for k, f in jobs.items()}); R = {k: r[clean(k)] for k in jobs}

    def say(k, nm=None):
        q = R[k]; b = q['big']; out.setdefault('runs', {})[k] = dict(big=b, o=outcome(q))
        log('   %-66s | %8.2f %8.2f | %8.3f %8.3f | %s' % (nm or k[6:], b['y_zone'] * 1e3, b['y_rest'] * 1e3, b['f_ctrl_zone'] / 1e3, b['f_ctrl_rest'] / 1e3, outcome(q)))
    hd = lambda t: log('%s\n   %-66s | %17s | %17s |' % (t, '', 'most across, mm', 'control, kN/m')) or log('   %-66s | %8s %8s | %8s %8s |' % ('', 'craft', 'rest', 'craft', 'rest'))
    hd('1. ROUND 48\'S FINDING MADE AGAIN, IN TIME: the launch from 5,500 to 8,500 m/s, through the orbital velocity (%.0f s).' % (tv(8500.) - tv(5500.)))
    for k in jobs:
        if k.startswith('B_orb'):
            say(k)
    q = R['B_orb pulls, no control']; m3 = float((M['m_f'] + M['m_c'])[-1])
    td = bd.doubling(bd.col(q, 't'), bd.col(q, 'y_rest'), 3e-3, 4e-2); log('   Pulled and left alone, the rest of the sled runs off with a doubling time of %s s; by formula %.2f s at 5,500 m/s.' % ('%.2f' % td if td else '-', math.log(2) * math.sqrt(m3 / (mo['k'] * np.interp(5500., L['s_v'], L['s_F'])))))
    hd('   AFTER THE HAND-OVER, AND NEAR THE RELEASE')
    for k in jobs:
        if k.startswith('B_low') or k.startswith('B_high'):
            say(k)
    hd('   THE LIFT AND THE HAND-OVER, with the waves in the line')
    for k in jobs:
        if k.startswith('B_lift'):
            say(k)
    log(); log('2. WHAT THE CONTROL ASKS OF THE STATOR\'S SUPPLY.  The length of sled that is read and pushed as one, against the delay.  A sled 1 mm off at the start, waves in the line.  + held; G it still grows at the end; x at a wall.')
    for nm, t, ss, dd in (('B_sw_stiff_floor', 'ON THE FLOOR AT 40 m/s, the spacecraft a stiff body', ST, DL), ('B_sw_loose_floor', 'ON THE FLOOR AT 40 m/s, no stiffness from the spacecraft', ST, DL), ('B_sw_7kms', 'ON THE LADDERS AT 7,000 m/s, the motor pulls, gains set for that pull alone', ST + (2000., 5000.), DL + (0.2, 0.4)),
                           ('B_sp_7kms', 'ON THE LADDERS AT 7,000 m/s, the motor pushes, and the control is a damper only', ST + (2000., 5000.), DL + (0.2, 0.4))):
        log('   %s' % t); log('   %10s | %s' % ('stretch m', ' '.join('%7.0f ms' % (x * 1e3) for x in dd))); tab = {}
        for st in ss:
            row = []
            for dl in dd:
                q = R['%s_%g_%g' % (nm, st, dl * 1e3)]
                y = np.maximum(bd.col(q, 'y_zone'), bd.col(q, 'y_rest')); n = len(y); grow = y[-n // 5:].max() > 1.3 * y[n // 2: n // 2 + n // 5].max() and y[-n // 5:].max() > 1.5e-3
                row.append('x' if (q['touched'] is not None or q['lost'] is not None) else ('G' if grow else '+'))
            tab['%g' % st] = row; log('   %10.0f | %s' % (st, ' '.join('%10s' % x for x in row)))
        out[nm] = dict(delays=list(dd), table=tab)
    pk = max(R['B_orb pulls, control on']['big']['f_ctrl_rest'], R['B_orb pulls, control on']['big']['f_ctrl_zone'])
    log('   The most that the control uses in the passage is %.3f kN on a meter, %.2f%% of the thrust on a meter there: the supply\'s rating does not change for it.  What it needs is that the two walls\' currents can be turned apart.' % (pk / 1e3, 100 * pk / (np.interp(V_ZERO, L['s_v'], L['s_F']) / L_SLED)))
    log(); log('   A STRETCH OF STATOR THAT IS DEAD, fixed to the casing; the sled runs over it.  Largest place across the track, mm (craft, rest).')
    log('   %8s %10s | %-34s | %-34s | %s' % ('m/s', 'dead, m', 'the motor pulls', 'the motor pushes', 'pushes, and the floor pushes sideways by control'))
    for v in (40., 150., 1000., 7000.):
        for Ld in (20., 50., 100., 500., 2000., 10000.):
            c = []
            for k in ['B_dead_%g_%g_%s' % (v, Ld, n) for n in ('pulls', 'pushes')] + (['B_deadfl_%g_%g' % (v, Ld)] if v == 40. else []):
                q = R[k]; c.append('%.2f, %.2f %s' % (q['big']['y_zone'] * 1e3, q['big']['y_rest'] * 1e3, '' if outcome(q) == 'held' else outcome(q).split(',')[0])); out.setdefault('dead', {})[k] = [q['big']['y_zone'], q['big']['y_rest'], outcome(q)]
            log('   %8.0f %10.0f | %s' % (v, Ld, ' | '.join('%-34s' % x for x in c)))
    log(); log('3. THE MOTOR RUN SO THAT IT DOES NOT PULL (FORMULA: round 43\'s Q5, lsm_physics.py\'s phasors).  Thrust goes with sin(angle), the pull with cos(angle).')
    log('   Same current: 60 degrees, thrust 1.000, pulls; 90 degrees, thrust %.3f, neither; 120 degrees, thrust 1.000, pushes to the middle with as much as it pulled (%.2f kN/m at full thrust on each meter).' % (1 / math.sin(math.radians(60)), mo['k'] * mo['F'] / 1e3))
    log('   THE COIL\'S VOLTAGE.  Where the stator pushes the sled away its flux lies against the sled\'s and the two voltages partly cancel; where it pulls they add.')
    log('   lsm_simulation.py works out its voltage with the stator\'s flux AGAINST the sled\'s (demagnetizing=True).  So the 83 kV and the 86.6 MVA of Table 9.5 are for a motor that PUSHES, not for one that pulls.')
    log('   %8s | %9s %9s %8s | %12s %12s %12s' % ('m/s', 'EMF kV', 'coil kV', 'A', 'pushes kV', '90 deg kV', 'pulls kV')); a = volts(-1); b = volts(+1); out['volts'] = []
    for x, y in zip(a, b):
        log('   %8.0f | %9.1f %9.1f %8.0f | %12.1f %12.1f %12.1f' % (x[0], x[1] / 1e3, x[2] / 1e3, x[3], x[4] / 1e3, x[5] / 1e3, y[4] / 1e3)); out['volts'].append([x[0], x[1], x[2], x[3], x[4], x[5], y[4]])
    vp = max(x[4] for x in a); vl = max(x[4] for x in b); v9 = max(x[5] for x in a)
    log('   At the most: pushes %.1f kV, 90 degrees %.1f kV (with the thrust 15%% higher, or the current 13%% lower), pulls %.1f kV.  The insulation\'s limit in lsm_config.py is 100 kV.' % (vp / 1e3, v9 / 1e3, vl / 1e3)); out['vmax'] = [vp, v9, vl]
    log(); log('4. LADDERS THAT HOLD ACROSS THE TRACK WITH NO CONTROL.')
    log('   a. A LADDER LYING FLAT on the deck, split magnets above it on one face (SIM: round 45\'s ladder wave by wave, turned on its side; magnets on the Theva AP tape at 20 K).')
    log('   %-28s | %9s %7s %9s | %9s | %9s %8s | %9s %9s | %s' % ('full hold', 'kA-turns', 'T', 'magnets', 'ladder', 'hold kN/m', 'half at', 'drag', 'lift', 'hold at 5, 10, 20, 30, 50, 80, 120 m/s, kN/m')); out['flat'] = fl1
    for k, f in fl1.items():
        log('   %-28s | %9.1f %7.2f %6.2f kg | %6.2f kg | %9.1f %4.0f m/s | %6.2f N %7.2f kN | %s' % (k, f['NI'] / 1e3, f['B'], f['m_mag'], f['m_lad'], f['kinf'] / 1e3, f['vc'], f['drag20'], f['lift20'] / 1e3, ' '.join('%.1f' % (x / 1e3) for x in f['k'][:7])))
    log('   (kg on a meter of sled and of ring; drag and lift on each meter of sled at the release with the sled 20 mm off the middle; nothing when it is in the middle.)')
    log('   What it has to beat: the motor\'s own pull of %.2f kN/m if it pulls; on the floor another %.1f kN/m along the rest and %.0f kN/m under the spacecraft.' % (mo['k'] * mo['F'] / 1e3, -floors()[1]['stiff'] / 1e3, -floors()[0]['stiff'] / 1e3))
    T = d['rest']['T']; Lf = lp.fill(T); nrm = lambda s: math.sqrt(float((np.abs(s[0]) ** 2).sum() + (np.abs(s[1]) ** 2).sum())); dif = lambda a, b: tuple(x - y for x, y in zip(a, b)); add = lambda a, b: tuple(x + y for x, y in zip(a, b))
    up = Lf.rail_of == 0; mode = lambda s: (np.sqrt(float((np.abs(s[0][:, up].mean(axis=1) - s[0][:, ~up].mean(axis=1)) ** 2).sum())), np.sqrt(float((np.abs(s[0][:, up].mean(axis=1) + s[0][:, ~up].mean(axis=1)) ** 2).sum())))
    one = lambda q, z=0.0: Lf.source(z, 12, both=False, dgy=q); e = 5e-3
    base = one(0.0); both0 = add(base, base); moved = add(one(e), one(-e)); near = dif(one(-e), base); sunk = dif(add(one(0.0, e), one(0.0, e)), both0)
    j = dict(sunk=mode(sunk), moved_two_faces=mode(dif(moved, both0)), moved_one_face=mode(near)); out['joined'] = j
    log('   b. THE TWO WALLS\' LADDERS JOINED.  A join can only carry what a sideways move puts into the ladders.  The flux that drives them (SIM, the rest of the sled\'s magnets), for a move of 5 mm:')
    log('      %-66s | %16s %16s' % ('', 'around a cell', 'along both rails'))
    for nm, k in (('toward the floor, magnets on both faces (what the bearing works on)', 'sunk'), ('across the track, magnets on both faces of each wall, as it is', 'moved_two_faces'), ('across the track, magnets on one face only', 'moved_one_face')):
        log('      %-66s | %16.4f %16.4f' % (nm, j[k][0] / j['sunk'][0], j[k][1] / j['sunk'][0]))
    log('      (all over the first figure.)  Around a cell a sideways move gives nothing, because the two halves of a split magnet cancel.  Along both rails, which is what a join between the walls could use, it gives')
    log('      next to nothing either, because one face comes closer as the other goes away.  So joined walls do not hold the sled, at any speed.  With magnets on one face of each wall a join would have something to')
    log('      carry, but then every rung needs its own tie to the other wall, 40 on each meter, under the sled and its floor: another bearing, not a change to this one.')
    jsave(out, 'partB.json'); log.close()


PARTS = dict(LAD=part_lad, CHK=part_chk, A=part_a, B=part_b)


def main():
    todo = [a.upper() for a in sys.argv[1:]] or list(PARTS)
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
