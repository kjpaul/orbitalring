#!/usr/bin/env python3
"""
Round 40: a lighter rail for the sled's bearing, the control of its gap, and the deep-space launches.
Book: Orbital Ring Engineering, Volume I: Chapters 7, 10, 16, 18 and 19 (a study; no default is changed).
Run: python tools/round40_sled_rail_options.py [part ...]
     parts: FD FC FA (the field runs, kept in runs/round40_logs/fd_*.json and air_*.json and not made again)
            A A3 A4 B C D E (default: all of these, in that order)
Environment: ORBITAL_RING_ALT_KM, ORBITAL_RING_CABLE, ORBITAL_RING_HW_KGM (the ring, through ring_altitude.py)

Brief: Vol_III/Claude_Code_instructions_round40_sled_rail_options_and_deep_space_2026-12-14.md.
Report: docs/round40_sled_rail_options_2026-12.md.  Formulas: docs/round40_derivations_2026-12.md (X1 to X9).  Logs: runs/round40_logs/.

Continues round 37 (tools/round37_sled_bearing.py), and takes from it without writing again: the pull curves of the
iron-pole magnets (runs/round37_logs/fd_*.json), the sizing rules (design_point, widths, pick), the saturating solve
(solve_sat) and the tape data.  New here:
  the launches     lsm_simulation.py with its new settings --sled-kg-per-m and --sled-extra-t (default output unchanged)
  the field runs   the carried magnet at nine gaps (for the control), magnets with shaped poles, rails of better steel,
                   and windings with no iron over a thin rail (for tape colder than nitrogen)
  the control      a magnetic circuit fitted to those field runs, and a run in time of a magnet over a rail at 30 km/s
  deep space       two-body figures, with one run of the Sun and the Earth together as a check
Nothing of a launch's thrust or profile is assumed: every speed, acceleration and time is read from a run of lsm_simulation.py.
"""
import os as _os, sys as _sys
ROOT = _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))
_sys.path.insert(0, ROOT)
_sys.path.insert(0, _os.path.join(ROOT, 'tools'))
import csv
import json
import math
import os
import re
import subprocess
import sys
import time
import warnings

import numpy as np

import ring_altitude as ring
import lsm_config as lsm
import round37_sled_bearing as r37

LOGS = os.path.join(ROOT, 'runs', 'round40_logs')
os.makedirs(LOGS, exist_ok=True)
R37 = r37.LOGS
MU0 = r37.MU0
R, G_LOC, V_CAS, V_ORB, L_RING = r37.R, r37.G_LOC, r37.V_CAS, r37.V_ORB, r37.L_RING
G0 = r37.G0
M_SC = r37.M_SC
L_SLED = r37.L_SLED
M_SLED_BOOK = r37.M_SLED            # 525 kg/m, of which 110 kg/m is bearing and 60 kg/m cryostats (lsm_config.py)
M_SLED_REST = 525.0 - 170.0         # kg/m, the sled without any bearing: coils, nitrogen, frame, locks, mounts, the rest
L_TAPER = r37.L_TAPER               # 20 m of magnets beyond each end of the spacecraft
RAIL_FIX = r37.RAIL_FIX
a_out = r37.a_out


class Log(r37.Log):
    def __init__(self, name):
        self.path = os.path.join(LOGS, name)
        self.f = open(self.path, 'w', encoding='utf-8')
        self('%s   (tools/round40_sled_rail_options.py, %s)' % (name, time.strftime('%Y-%m-%d %H:%M')))


def jload(name, folder=None):
    return json.load(open(os.path.join(folder or LOGS, name)))


def jsave(obj, name):
    json.dump(obj, open(os.path.join(LOGS, name), 'w'), indent=1)


# ----------------------------------------------------------------------------------------------------------------------
# The tape at other temperatures
# ----------------------------------------------------------------------------------------------------------------------
_ROB = None


def robinson():
    """data/THEVA_ProLine_TPL4420c_Robinson_2019_30K_50K_60K_70K.csv: for each temperature the fields and, at each field,
    the lowest critical current over all angles (A for each cm of width)."""
    global _ROB
    if _ROB is None:
        d = {}
        with open(os.path.join(ring.DATA_DIR, 'THEVA_ProLine_TPL4420c_Robinson_2019_30K_50K_60K_70K.csv')) as f:
            rd = csv.reader(f); next(rd)
            for r in rd:
                if r:
                    d.setdefault(float(r[0]), {}).setdefault(float(r[1]), []).append(float(r[3]))
        _ROB = {T: (np.array(sorted(v)), np.array([min(v[B]) for B in sorted(v)])) for T, v in d.items()}
    return _ROB


class Tape:
    """The critical current of a 12 mm tape at a field and a temperature.
    kind 'ap':   the Advanced Pinning tape of the casing's bearing, measured at 70 K and 77.5 K (the curves round 37 used).
    kind 'ap*':  the 2019 sample at that temperature times what the bearing's tape carries over the 2019 sample at 70 K and
                 the same field, and no more than twice [ASSUMED scaling: the better pinning keeps its gain in the cold].
    kind '2019': the 2019 sample as it was measured at 30, 50, 60 and 70 K (not the Advanced Pinning grade), worst angle."""

    def __init__(self, T, kind):
        self.T, self.kind = T, kind
        self.th70 = r37._theva(70)
        self.th = r37._theva(77) if (kind == 'ap' and T > 75) else self.th70
        if kind != 'ap':
            self.B, self.I = robinson()[float(T)]
            self.B70, self.I70 = robinson()[70.0]

    def __call__(self, B):
        import bearing_design as bd
        if self.kind == 'ap':
            return bd.ic_tape(self.th, B, 0.012)
        i_T = float(np.interp(B, self.B, self.I)) * 1.2
        if self.kind == '2019':
            return i_T
        return i_T * min(2.0, bd.ic_tape(self.th70, B, 0.012) / (float(np.interp(B, self.B70, self.I70)) * 1.2))

    def name(self):
        return {'ap': 'the bearing\'s tape as measured', 'ap*': 'the bearing\'s tape, gain with cold as the 2019 sample [ASSUMED]', '2019': 'the 2019 sample as measured'}[self.kind]


_ic12_r37 = r37.ic12


def _ic_any(theva, B):
    return theva(B) if callable(theva) else _ic12_r37(theva, B)


r37.ic12 = _ic_any          # round 37's sizing then takes either its own tape tables or a Tape


# ----------------------------------------------------------------------------------------------------------------------
# FIELD RUNS (SIM): the same solver, the same saturating solve and the same checks as round 37
# ----------------------------------------------------------------------------------------------------------------------
G_REF = r37.G_REF
LAM = r37.LAM
LEVEL0 = 2.85e6                                         # ampere-turns on a pole for each meter of gap, the carried magnet at 70 K
D_LEVELS = tuple(LEVEL0 * x for x in (0.5, 0.7, 0.85, 1.0, 1.15, 1.3, 1.5))
D_GAPS = (0.5, 0.625, 0.75, 0.875, 1.0, 1.125, 1.25, 1.5, 2.0)


def fd37(name, **kw):
    """A pull curve of round 37 (its cache) or a new one made the same way and kept in this round's logs."""
    gf, hg = kw.get('gap_factor', 1.0), kw.get('h_over_g', 0.125)
    tag = name + ('' if gf == 1.0 else '_gap%04d' % round(gf * 1000)) + ('' if hg == 0.125 else '_h%03d' % round(hg * 1000)) + kw.get('suffix', '')
    old = os.path.join(R37, 'fd_%s.json' % tag)
    if os.path.exists(old):
        return json.load(open(old))
    keep = r37.LOGS
    try:
        r37.LOGS = LOGS
        return r37.fd_family(name, **kw)
    finally:
        r37.LOGS = keep


def fields_d():
    """The carried magnet (W35) over a rail at nine gaps and seven currents: the table the control's model is fitted to."""
    for gf in D_GAPS:
        rec = fd37('W35', gap_factor=gf, levels=D_LEVELS, suffix='_R40', verbose=False)
        print('W35 gap x %.3f: %s   (%.0f s)' % (gf, ' '.join('%.3f' % (q['p'] / 1e6) for q in rec['rows']), rec['seconds']), flush=True)


# name: face width, slot width at the mouth, slot depth, yoke, rail (gaps); root: pole width below the step; step: the depth
# of the step below the face (gaps); rail_bs, pole_bs (T); rho_rail, rho_mag (kg/m3)
C_FAMILIES = {
    'R21':  dict(pw=5.0, sw=4.0, sd=2.5, yt=3.5, pt=3.0, rail_bs=2.1, rho_rail=7850.0),                      # rail of low-carbon iron sheet [ASSUMED 2.1 T]
    'R23':  dict(pw=5.0, sw=4.0, sd=2.5, yt=3.5, pt=2.75, rail_bs=2.3, rho_rail=8120.0),                     # rail of cobalt iron sheet [ASSUMED 2.3 T]
    'RC23': dict(pw=5.0, sw=4.0, sd=2.5, yt=2.75, pt=2.75, rail_bs=2.3, rho_rail=8120.0, pole_bs=2.3, rho_mag=8120.0),   # poles, yoke and rail of cobalt iron
    'CHK':  dict(pw=5.0, sw=4.0, sd=2.5, yt=3.5, pt=3.5),                                                    # round 37's W35 through this round's builder, as a check
    'SH1':  dict(pw=5.0, sw=4.0, sd=2.5, yt=3.5, pt=3.5, root=6.5, step=1.25),                               # poles wider at the root (a stepped taper)
    'SH2':  dict(pw=6.5, sw=2.5, sd=2.5, yt=3.5, pt=3.5, root=5.0, step=0.75),                               # pole shoes: a wide face on a narrower pole
    'SH3':  dict(pw=5.0, sw=4.0, sd=3.5, yt=3.5, pt=3.5, root=7.0, step=1.25),                               # wider root and a deeper slot
}


def build_shaped(f, g, h, n_full=5):
    """compensation_fields.build_track's geometry with a pole in two steps: the face width f['pw'] down to f['step'] below
    the face, and f['root'] from there to the yoke.  Returns (grid, faces, winding boxes, meta) as build_track does."""
    import magnetostatic_2d as ms
    import compensation_fields as cf
    pw, sw, sd, yt, pt = (f[k] * g for k in ('pw', 'sw', 'sd', 'yt', 'pt'))
    root, step = f.get('root', f['pw']) * g, f.get('step', 0.0) * g
    pitch = pw + sw
    W_eff = (n_full + 1) * pitch
    plate_w = W_eff + 4 * g
    gr = ms.Grid((n_full + 1) * pitch + 0.6, 0.6, h)
    gr.add_iron(-plate_w / 2, plate_w / 2, g, g + pt, LAM['mu'], B_sat=f.get('rail_bs', LAM['bs']))
    centers = [-W_eff / 2 + pw / 4] + [-W_eff / 2 + pw / 2 + sw + pw / 2 + k * pitch for k in range(n_full)] + [W_eff / 2 - pw / 4]
    halfw = [pw / 4] + [pw / 2] * n_full + [pw / 4]
    faces = [(c - w, c + w) for c, w in zip(centers, halfw)]
    x_min = faces[0][0] - sw - 0.05; x_max = faces[-1][1] + sw + 0.05
    bs = f.get('pole_bs', LAM['bs'])
    gr.add_iron(x_min, x_max, -sd - yt, -sd, LAM['mu'], B_sat=bs)
    for k, (c, w) in enumerate(zip(centers, halfw)):
        gr.add_iron(c - w, c + w, -step if step else -sd, 0.0, LAM['mu'], B_sat=bs)
        if step:
            wr = w * root / pw
            lo, hi = c - wr, c + wr
            if k == 0:
                lo, hi = faces[0][0], faces[0][0] + 2 * wr          # the half poles at the edges keep their outer side
            if k == len(centers) - 1:
                lo, hi = faces[-1][1] - 2 * wr, faces[-1][1]
            gr.add_iron(lo, hi, -sd, -step, LAM['mu'], B_sat=bs)
    # the windings: whatever of each slot is not iron, between the yoke and the face
    slots = []
    edges = [(faces[0][0] - sw, faces[0][0])] + [(faces[k][1], faces[k + 1][0]) for k in range(len(faces) - 1)] + [(faces[-1][1], faces[-1][1] + sw)]
    area = 0.0
    for k, (a, b) in enumerate(edges):
        m = gr.box(a, b, -sd, 0.0) & (gr.mu_r < 1.5)
        amp = (cf.NI_REF if k in (0, len(edges) - 1) else 2 * cf.NI_REF) * (1 if k % 2 == 0 else -1)
        gr.J[m] += amp / (m.sum() * h * h)
        if 0 < k < len(edges) - 1:
            area = m.sum() * h * h
        slots.append((a, b, -sd, 0.0))
    iron_m = (gr.box(faces[n_full // 2 + 1][0] - sw / 2, faces[n_full // 2 + 1][1] + sw / 2 - 1e-9, -sd, 0.0) & (gr.mu_r > 1.5)).sum() * h * h
    meta = dict(W=W_eff, n_full=n_full, pole_w=pw, slot_w=sw, slot_depth=sd, yoke_t=yt, plate_t=pt, plate_w=plate_w, strips=[(-plate_w / 2, plate_w / 2)], gap=g, h=h,
                slot_area=area, pole_area=iron_m, plate_split=False)
    return gr, faces, slots, meta


def field_curve(tag, build, levels=r37.LEVELS, verbose=True):
    """round37.fd_family's loop for any builder: the pull against the current, saturating iron, the gap checked on the grid."""
    import compensation_fields as cf
    cache = os.path.join(LOGS, 'fd_%s.json' % tag)
    if os.path.exists(cache):
        return json.load(open(cache))
    g = G_REF
    t0 = time.time()
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        gr, faces, slots, meta = build()
        J_ref = gr.J.copy()
        mid = faces[len(faces) // 2]
        i_mid = int(round((0.5 * (mid[0] + mid[1]) - gr.x0) / gr.h))
        col = gr.mu_r[i_mid, :]
        j_face = max(j for j in range(gr.ny) if col[j] > 1.5 and gr.y[j] < 0.5 * meta['gap'])
        j_rail = min(j for j in range(gr.ny) if col[j] > 1.5 and gr.y[j] > 0.5 * meta['gap'])
        if abs((j_rail - j_face - 1) * gr.h - meta['gap']) > 1e-9:
            raise SystemExit('the grid has a gap of %.4f m where %.4f m was asked for' % ((j_rail - j_face - 1) * gr.h, meta['gap']))
        gr.solve()
        lin = cf.evaluate_track(gr, faces, slots, meta, 'linear')
        box = (-meta['plate_w'] / 2 - 0.1, meta['plate_w'] / 2 + 0.1, meta['gap'] - 2 * gr.h, meta['gap'] + meta['plate_t'] + 2 * gr.h)
        rows = []
        for l in levels:
            NI = l * g
            gr.J = J_ref * (NI / cf.NI_REF)
            n_pass, dF = r37.solve_sat(gr, box)
            r = cf.evaluate_track(gr, faces, slots, meta, '')
            rows.append(dict(level=l, p=r['F'] / r['W'], p_lin=lin['F'] * (NI / cf.NI_REF) ** 2 / r['W'], B_pole=r['B_pole'], B_track=r['B_track'], Bx_w=r['Bx_w'], By_w=r['By_w'],
                             Bx_wm=r['Bx_wm'], By_wm=r['By_wm'], B_rail_max=r['B_plate_max'], W_mag=r['W_mag'] / r['W'], outer=n_pass, dF=dF))
            if verbose:
                print('   %s  %.2f MA per m of gap: pull %.3f MPa (square law %.3f), pole %.2f T, winding %.2f / %.2f T, %d passes, %.0f s' % (
                    tag, l / 1e6, rows[-1]['p'] / 1e6, rows[-1]['p_lin'] / 1e6, r['B_pole'], r['Bx_w'], r['By_w'], n_pass, time.time() - t0), flush=True)
    rec = dict(name=tag, tag=tag, W_over_g=meta['W'] / g, rows=rows, seconds=time.time() - t0, slot_area=meta.get('slot_area', 0.0) / g ** 2, pole_area=meta.get('pole_area', 0.0) / g ** 2)
    json.dump(rec, open(cache, 'w'), indent=1)
    return rec


def fields_c(names=None):
    """Rails of better steel and poles of other shapes (Part C item 2)."""
    for name in (names or C_FAMILIES):
        f = C_FAMILIES[name]
        rec = field_curve(name, lambda f=f: build_shaped(f, G_REF, G_REF / 8))
        print('%s: %s   (%.0f s)' % (name, ' '.join('%.3f' % (q['p'] / 1e6) for q in rec['rows']), rec['seconds']), flush=True)


# windings with no iron over a thin rail: pitch of the coil sides, rail thickness, clearance from the winding's face to the
# rail (all in gaps of 20 mm), the winding 0.6 of the pitch wide and `wd` gaps deep
AIR_CASES = [(p, t, 1.5, 2.0) for p in (4.0, 6.0, 8.0) for t in (0.5, 0.75, 1.0, 1.5)] + [(6.0, 0.75, 1.5, 3.0), (6.0, 0.75, 1.25, 2.0), (6.0, 0.75, 2.0, 2.0), (6.0, 0.75, 2.5, 2.0)]
AIR_LEVELS = (10e6, 15e6, 20e6, 30e6, 40e6, 60e6)       # ampere-turns in one coil side for each meter of gap


def air_run(pitch, pt, clear, wd, n=8, levels=AIR_LEVELS, verbose=True):
    import magnetostatic_2d as ms
    tag = 'air_p%03d_t%03d_c%03d_d%02d' % (round(pitch * 10), round(pt * 100), round(clear * 100), round(wd * 10))
    cache = os.path.join(LOGS, tag + '.json')
    if os.path.exists(cache):
        return json.load(open(cache))
    g = G_REF; h = g / 8
    W = n * pitch * g
    t0 = time.time()
    G = ms.Grid(W + 0.8, 0.8 if pitch > 6 else 0.6, h)
    G.add_iron(-W / 2 - 2 * g, W / 2 + 2 * g, clear * g, (clear + pt) * g, LAM['mu'], B_sat=LAM['bs'])
    boxes = []
    for k in range(n):
        xc = -W / 2 + (k + 0.5) * pitch * g
        b = (xc - 0.3 * pitch * g, xc + 0.3 * pitch * g, -wd * g, 0.0)
        G.add_current(*b, (1 if k % 2 == 0 else -1) * 1.0); boxes.append(b)
    J1 = G.J.copy()
    box = (-W / 2 - 2 * g - 0.1, W / 2 + 2 * g + 0.1, clear * g - 2 * h, (clear + pt) * g + 2 * h)
    rows = []
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        for lev in levels:
            G.J = J1 * lev * g
            n_pass, dF = r37.solve_sat(G, box)
            F = G.force_on_box(*box)
            # the inner coil sides only (the outer ones see the end of the row)
            wf = [G.region_field(*b) for b in boxes[2:-2]]
            Wm = float(0.5 * np.sum(G.A * G.J) * h * h)
            rows.append(dict(level=lev, p=F / W, B_w=max(math.hypot(w['Bx_max'], w['By_max']) for w in wf), B_wm=float(np.mean([math.hypot(w['Bx_mean'], w['By_mean']) for w in wf])),
                             B_max=max(w['B_max'] for w in wf), W_mag=Wm / W, outer=n_pass, dF=dF))
            if verbose:
                print('   %s  %.0f MA per m of gap: pull %.3f MPa, winding %.2f T at the most, %d passes, %.0f s' % (tag, lev / 1e6, F / W / 1e6, rows[-1]['B_max'], n_pass, time.time() - t0), flush=True)
    rec = dict(tag=tag, pitch=pitch, pt=pt, clear=clear, wd=wd, rows=rows, seconds=time.time() - t0)
    json.dump(rec, open(cache, 'w'), indent=1)
    return rec


def fields_a(sel=None):
    for k, c in enumerate(AIR_CASES):
        if sel is not None and k % 2 != sel:
            continue
        air_run(*c)


PARTS = dict(FD=fields_d, FC=fields_c, FA=fields_a)


# ----------------------------------------------------------------------------------------------------------------------
# The launches (SIM): lsm_simulation.py with the sled as heavy as its bearing makes it
# ----------------------------------------------------------------------------------------------------------------------
def launch(v_cas, mass_t=5000.0, sled_kgm=525.0, extra_t=0.0, brake=False, quick=False, csv_out=False):
    """One run of lsm_simulation.py.  v_cas is the release speed over the casing.  Returns what the run prints."""
    tag = 'v%05d_m%05d_s%04d_x%05d%s%s' % (round(v_cas), round(mass_t), round(sled_kgm), round(extra_t), '_b' if brake else '', '_q' if quick else '')
    out = os.path.join(LOGS, 'md', tag)
    txtp = os.path.join(out, 'launch.txt'); csvp = os.path.join(out, 'graphs_lsm', 'lsm_data.csv')
    if not os.path.exists(txtp) or (csv_out and not os.path.exists(csvp)):
        os.makedirs(out, exist_ok=True)
        env = dict(os.environ, ORBITAL_RING_OUT=out, MPLBACKEND='Agg', PYTHONUTF8='1')
        args = [sys.executable, os.path.join(ROOT, 'lsm_simulation.py'), '--v_launch=%.1f' % v_cas]
        if mass_t != 5000.0:
            args.append('--mass=%g' % mass_t)
        if sled_kgm != 525.0:
            args.append('--sled-kg-per-m=%.3f' % sled_kgm)
        if extra_t:
            args.append('--sled-extra-t=%.3f' % extra_t)
        args += (['--brake'] if brake else []) + (['--quick'] if quick else []) + (['--save-csv'] if csv_out else [])
        with open(txtp, 'w', encoding='utf-8') as f:
            f.write(subprocess.run(args, env=env, capture_output=True, text=True, cwd=ROOT).stdout)
    txt = open(txtp, encoding='utf-8').read()

    def num(pat, default=None):
        m = re.search(pat, txt)
        return float(m.group(1).replace(',', '')) if m else default
    r = dict(log=os.path.relpath(txtp, ROOT).replace('\\', '/'), minutes=num(r'Total time:\s*([\d\.,]+) minutes'), km=num(r'Distance traveled:\s*([\d\.,]+) km'),
             KE_TJ=num(r'Final KE:\s*([\d\.,]+) TJ'), P_GW=num(r'Peak power:\s*([\d\.,]+) GW'), F_MN=num(r'Peak thrust:\s*([\d\.,]+) MN'), v_end=num(r'Final velocity:\s*([\d\.,]+) m/s'),
             g_out=num(r'Net outward there:\s*([\-\d\.,]+) g'), heat_J=num(r'Stator tape heat:\s*([\d\.e\+]+) J'), total_kg=num(r'Total mass:\s*([\d\.,]+) kg'))
    r['laps'] = r['km'] * 1e3 / L_RING
    if brake:
        r.update(b_min=num(r'Braking time:\s*([\d\.,]+) minutes'), b_km=num(r'Distance:\s*([\d\.,]+) km'), b_F=num(r'Peak braking force:\s*([\d\.,]+) MN'), b_g=num(r'Peak deceleration:\s*([\d\.,]+) g'),
                 b_TJ=num(r'Energy given up:\s*([\d\.,]+) TJ'), b_back=num(r'Returned at the coils:\s*([\d\.,]+) TJ'), b_frame=('frame load True' in txt), sled_kg=num(r'Sled mass:\s*([\d\.,]+) kg'))
    if csv_out:
        with open(csvp, encoding='utf-8') as f:
            rd = csv.reader(f); head = next(rd)
            rows = np.array([[float(x) for x in q] for q in rd if q])
        for k, hname in enumerate(head):
            r['s_' + hname.split(' (')[0]] = rows[:, k]
    return r


_DES = None


def design_series():
    """The design launch's own series (round 37's run of lsm_simulation.py as it stands)."""
    global _DES
    if _DES is None:
        _DES = r37.launch(30e3 + V_CAS)
    return _DES


def a_net(v_cas):
    """The outward acceleration at a speed over the casing, read from the design launch's series (SIM)."""
    D = design_series()
    return float(np.interp(v_cas, D['v'], D['a_net']))


def a_rest():
    return -float(design_series()['a_net'][0])


# ----------------------------------------------------------------------------------------------------------------------
# The bearings of round 37 and what they put on the sled and on the casing
# ----------------------------------------------------------------------------------------------------------------------
BEARINGS = ('W35_20_77', 'W35_20_70', 'W35_15_70', 'W35_10_70')
B_NAMES = {'W35_20_77': 'gap 20 mm, 77.5 K', 'W35_20_70': 'gap 20 mm, 70 K', 'W35_15_70': 'gap 15 mm, 70 K', 'W35_10_70': 'gap 10 mm, 70 K'}
W_TRACK = 1.0
WI_MAX = 0.9             # m, the underside of the 1 m center rail that the hooked magnets can grip (the web takes the rest) [ASSUMED]


def bearing(key):
    return jload('partC2.json', R37)[key]


def odd_tracks(width):
    n = int(math.ceil(width / W_TRACK - 1e-9))
    return n if n % 2 == 1 else n + 1


def sled_for(c, L_craft, craft_kg=M_SC, v_cas=30e3):
    """The sled that one bearing makes for a craft that rests on L_craft (FORMULA X1, round 37's V5 with the sled's own
    mass counted once): the widths of the magnets, their mass, the sled, the loads on the rail and the rail itself."""
    aR, a0 = a_net(v_cas), a_rest()
    Wo, Wi, Wb, Wbi = r37.widths(c, craft_kg / L_craft, aR, a0, m_sled=M_SLED_REST)
    zone = L_craft + 2 * L_TAPER
    m_zone = c['mag'] * (Wo + Wi); m_bare = c['mag'] * (Wb + Wbi)
    mags_craft = m_zone * zone; mags_rest = m_bare * (L_SLED - zone)
    sled = M_SLED_REST * L_SLED + mags_craft + mags_rest
    n = odd_tracks(Wo)
    return dict(Wo=Wo, Wi=Wi, Wb=Wb, Wbi=Wbi, zone=zone, m_zone=m_zone, m_bare=m_bare, mags_craft=mags_craft, mags_rest=mags_rest, sled=sled, loaded=sled + craft_kg,
                sled_kgm=M_SLED_REST + m_bare, extra=(m_zone - m_bare) * zone, q_rel=c['p_req'] * Wo, q_rest=c['p_req'] * Wi,
                rail_wide=Wo * c['rail'] * (1 + RAIL_FIX), n=n, rail_tracks=n * W_TRACK * c['rail'] * (1 + RAIL_FIX),
                impulse=(craft_kg + (m_zone - m_bare) * zone) * aR / v_cas, a_rel=aR)


def part_a():
    log = Log('partA_where_the_mass_is.txt')
    D = design_series()
    aR, a0 = a_net(30e3), a_rest()
    log('Part A.  Where the mass is (FORMULA X1 on round 37\'s bearings; the outward acceleration is read from the design launch, %s).' % D['log'])
    log('Outward at the release %.2f m/s2 (%.2f g), toward the casing at rest %.3f m/s2.  The sled without any bearing is %.0f kg/m (lsm_config.py: 525 less 110 for bearing and 60 for cryostats).' % (aR, aR / G0, a0, M_SLED_REST))
    log('Round 37 counted the sled under the craft as 525 kg/m; here it is %.0f kg/m and the magnets, so the widths are %.1f %% smaller than round 37\'s.' % (M_SLED_REST, 100 * (1 - sled_for(bearing('W35_20_70'), 100.0)['Wo'] / bearing('W35_20_70')['W_out'])))
    log('')
    log('1. What is on the casing and what is on the sled, the craft resting on 100 m (Chapter 7) and on 124 m (Chapter 16 and rounds 33 to 36).')
    out = {}
    for Lc in (100.0, 124.0):
        log('')
        log('   The craft rests on %.0f m.' % Lc)
        log('   %-22s | %-41s | %-47s | %-44s' % ('', 'ON THE CASING, every meter of the ring', 'ON THE SLED', 'THE SLED'))
        log('   %-22s | %8s %9s %10s %10s | %9s %11s %10s %12s | %9s %9s %10s %11s' % ('bearing', 'width', 'rail', 'rail,', 'around', 'magnets', 'magnets', 'magnets', 'magnets on', 'sled', 'loaded', 'sled mean', 'rail load'))
        log('   %-22s | %8s %9s %10s %10s | %9s %11s %10s %12s | %9s %9s %10s %11s' % ('', 'm', 'one wide', '1 m tracks', 'the ring', 'under', 'under the', 'along the', 'each m of', 't', 'sled', 'kg/m', 'at release'))
        log('   %-22s | %8s %9s %10s %10s | %9s %11s %10s %12s | %9s %9s %10s %11s' % ('', '', 'kg/m', 'kg/m (n)', 'Mt (wide)', 'craft t/m', 'craft, t', 'rest, t', 'the rest, kg', '', 't', '', 'kN/m'))
        for key in BEARINGS:
            s = sled_for(bearing(key), Lc)
            out['%s|%d' % (key, Lc)] = s
            log('   %-22s | %8.2f %9.0f %6.0f (%2d) %10.0f | %9.2f %11.0f %10.0f %12.1f | %9.0f %9.0f %10.0f %11.0f' % (
                B_NAMES[key], s['Wo'], s['rail_wide'], s['rail_tracks'], s['n'], s['rail_wide'] * L_RING / 1e9, s['m_zone'] / 1e3, s['mags_craft'] / 1e3, s['mags_rest'] / 1e3, s['m_bare'],
                s['sled'] / 1e3, s['loaded'] / 1e3, s['sled'] / L_SLED, s['q_rel'] / 1e3))
    s = out['W35_20_70|100']
    log('')
    log('   Reading the row "gap 20 mm, 70 K" for 100 m: the rail is on the casing, %.0f kg on every one of the ring\'s %.0f km, %.0f Mt in all.  The magnets are on the sled:' % (s['rail_wide'], L_RING / 1e3, s['rail_wide'] * L_RING / 1e9))
    log('   %.0f t of them in the %.0f m under the spacecraft and %.0f t along the other %.0f m.  The sled is %.0f t, not 5,250 t, and its mean is %.0f kg/m, but %.0f %% of its magnets are in %.1f %% of its length.' % (
        s['mags_craft'] / 1e3, s['zone'], s['mags_rest'] / 1e3, L_SLED - s['zone'], s['sled'] / 1e3, s['sled'] / L_SLED, 100 * s['mags_craft'] / (s['mags_craft'] + s['mags_rest']), 100 * s['zone'] / L_SLED))
    log('   Along the other %.0f m the sled is %.0f kg/m, lighter than the book\'s 525.' % (L_SLED - s['zone'], M_SLED_REST + s['m_bare']))
    log('')
    log('2. Why the rail is the same all the way around.  From the design launch\'s series: the largest pull that each place on the ring sees is the pull on the sled\'s last pass there.')
    x_rel = D['x'][-1]
    log('   The launch covers %.2f laps.  Counted back from the release point:' % (x_rel / L_RING))
    log('   %-28s %14s %12s %12s' % ('place, behind the release', 'last passed at', 'speed there', 'pull, share'))
    log('   %-28s %14s %12s %12s' % ('point (share of a lap)', 'min before', 'km/s', 'of the release'))
    for fr in (0.0, 0.1, 0.25, 0.5, 0.75, 0.9, 0.999):
        xx = x_rel - fr * L_RING
        v = float(np.interp(xx, D['x'], D['v'])); t = float(np.interp(xx, D['x'], D['t']))
        log('   %-28s %14.1f %12.2f %12.3f' % ('%.3f' % fr, (D['t'][-1] - t) / 60, v / 1e3, a_net(v) / aR))
    fr = np.linspace(0, 1, 2001)
    sh = np.array([a_net(float(np.interp(x_rel - f * L_RING, D['x'], D['v']))) for f in fr]) / aR
    log('   The place just ahead of the release point was last passed one lap earlier, at %.3f of the release pull.  A rail sized place by place for this one launch, always released' % sh[-1])
    log('   at the same place on the ring, would be %.1f %% lighter as a mean (the mean of that share is %.3f).  The speed one lap before the release is %.2f km/s.' % (100 * (1 - sh.mean()), sh.mean(), float(np.interp(x_rel - L_RING, D['x'], D['v'])) / 1e3))
    log('   That is all there is to gain, and it ties every 30 km/s launch to one release point on the ring.  The ring turns with the Earth, so one point faces a given direction in space')
    log('   once a day.  The time the load is large: above nine tenths for the last %.1f min and above half for the last %.1f min; a lap at 30 km/s takes %.1f min.' % (
        (D['t'][-1] - float(np.interp(0.9 * aR, D['a_net'], D['t']))) / 60, (D['t'][-1] - float(np.interp(0.5 * aR, D['a_net'], D['t']))) / 60, L_RING / 30e3 / 60))
    jsave(dict(tables=out, share_last_lap=float(sh[-1]), share_mean=float(sh.mean())), 'partA.json')
    log.close()


LENGTHS = (100.0, 124.0, 200.0, 300.0, 500.0)


def fine_pass(craft_kg, craft_len, sled_kgm, V=30e3):
    """Round 35's fine model of the pass (round35_plan.pass_case as it stands) with the craft's length, the mass under it
    and the sled's mass on a meter set to a case of this round.  Cached."""
    tag = 'fine_m%07d_L%03d_s%04d_v%05d' % (round(craft_kg / 1e3), round(craft_len), round(sled_kgm), round(V))
    p = os.path.join(LOGS, tag + '.json')
    if os.path.exists(p):
        return json.load(open(p))
    import round35_plan as r35
    names = ('CRAFT_KG', 'CRAFT_LEN', 'SLED_KGM')
    keep = {k: getattr(r35, k) for k in names}
    try:
        r35.CRAFT_KG, r35.CRAFT_LEN, r35.SLED_KGM = craft_kg, craft_len, sled_kgm
        res = r35.pass_case(dict(V=V))
    finally:
        for k, v in keep.items():
            setattr(r35, k, v)
    pk = res['peak']
    o = dict(f_craft=res['f_craft'], corner=res['corner'], plan_gap=pk['plan_gap'], pull=pk['pull'], fb=pk['fb'], at=pk['at the spacecraft'], behind=pk['0 to 10 km behind'])
    json.dump(o, open(p, 'w'))
    return o


def part_a3():
    log = Log('partA3_length_the_craft_rests_on.txt')
    aR = a_net(30e3)
    log('Part A3.  The length the 5,000 t craft rests on (FORMULA X1 on round 37\'s bearings; the pass in round 35\'s fine model is SIM).')
    log('The magnets under the craft reach %.0f m beyond each end of it.  Tracks are 1 m wide, an odd number of them (a center track and pairs).  The casing\'s kick is the impulse that the craft' % L_TAPER)
    log('and the magnets under it give a meter of rail, over the casing\'s mass: Chapter 7 has 1.7 m/s for 12,000 kg/m.  "Kick, rail on top" has the casing heavier by the rail.')
    log('The fine model (tools/round35_plan.pass_case as it stands, 12,000 kg/m casing) is run with the craft and the magnets under it as one box of the craft\'s length, and the rest of the sled at its own mass.')
    out = {}
    for key in BEARINGS:
        c = bearing(key)
        log('')
        log('=== Bearing: %s ===' % B_NAMES[key])
        log('   %-8s %7s %7s %9s %9s %9s %9s %9s %10s %9s %8s %8s %9s %9s %10s' % ('rests on', 'width', 'tracks', 'rail, one', 'rail,', 'magnets', 'loaded', 'rail at', 'rail at', 'kick', 'kick,', 'craft', 'track', 'planned', 'gap error'))
        log('   %-8s %7s %7s %9s %9s %9s %9s %9s %10s %9s %8s %8s %9s %9s %10s' % ('m', 'm', '(1 m)', 'wide kg/m', 'tracks', 'on sled', 'sled', 'release', 'rest', '12,000', 'rail on', 'push', 'pull', 'movement', 'at craft'))
        log('   %-8s %7s %7s %9s %9s %9s %9s %9s %10s %9s %8s %8s %9s %9s %10s' % ('', '', '', '', 'kg/m', 't', 't', 'kN/m', 'kN/m', 'm/s', 'top m/s', 'MN', 'kN/m', 'mm', 'mm'))
        for Lc in LENGTHS:
            s = sled_for(c, Lc)
            f = fine_pass(M_SC + s['extra'], Lc, s['sled_kgm'])
            s.update(fine=f, kick=s['impulse'] / 12000.0, kick_top=s['impulse'] / (12000.0 + s['rail_tracks']))
            out['%s|%d' % (key, Lc)] = s
            log('   %-8.0f %7.2f %7d %9.0f %9.0f %9.0f %9.0f %9.0f %10.0f %9.2f %8.2f %8.1f %9.1f %9.2f %10.3f' % (
                Lc, s['Wo'], s['n'], s['rail_wide'], s['rail_tracks'], (s['mags_craft'] + s['mags_rest']) / 1e3, s['loaded'] / 1e3, s['q_rel'] / 1e3, s['q_rest'] / 1e3, s['kick'], s['kick_top'],
                abs(f['f_craft']) / 1e6, f['pull'] / 1e3, 1e3 * f['plan_gap'], 1e3 * f['at']))
    log('')
    log('   The track pull is against the 574 kN/m of a pair of compensation tracks (two at 287 kN/m, Table 7.3).  Round 35 with no magnets and the craft on 124 m: 318.5 kN/m and 15.3 mm.')
    log('   What a longer craft does: the rail and the magnets go down as 1 / length.  The kick and the compensation tracks\' pull hardly change, because the craft\'s impulse on a meter of rail')
    log('   (mass x outward acceleration / speed, %.1f kN s) does not depend on its length; only the magnets\' own share shrinks.' % (M_SC * aR / 30e3 / 1e3))
    log('')
    log('   What a 5,000 t craft that rests on a given length has to be (no frame spreads the pull, round 37 Part B, so every meter of the craft rests on the meter of sled under it):')
    log('   %-10s %12s %24s %24s %24s' % ('rests on', 'mass on a', 'cross-section if its mean', 'the same at', 'the same at'))
    log('   %-10s %12s %24s %24s %24s' % ('m', 'meter, t', 'density is 0.5 t/m3', '1.0 t/m3', '2.0 t/m3'))
    for Lc in LENGTHS:
        cells = []
        for rho in (500.0, 1000.0, 2000.0):
            A = M_SC / Lc / rho
            cells.append('%5.0f m2, %4.1f m round' % (A, 2 * math.sqrt(A / math.pi)))
        log('   %-10.0f %12.1f %24s %24s %24s' % (Lc, M_SC / Lc / 1e3, *cells))
    log('   [ASSUMED densities: 0.5 t/m3 is a tank of liquid methane or a loosely packed hold, 1.0 t/m3 is water, 2.0 t/m3 is dense cargo.]')
    log('   Several pieces: n separate craft of 5,000 / n tonnes, each on its own length of sled with its own magnets, are the same to the rail as one craft of the summed length.')
    jsave(out, 'partA3.json')
    log.close()


def part_a4():
    log = Log('partA4_loaded_sleds_in_the_launch_model.txt')
    log('Part A4 (SIM).  The design launch run again in lsm_simulation.py with each loaded sled: the new settings --sled-kg-per-m (the sled along its length) and')
    log('--sled-extra-t (the magnets under the spacecraft over what the rest of the sled carries on the same length).  The first row is the book\'s run, unchanged.')
    A3 = jload('partA3.json')
    log('   %-20s %-8s %9s %9s %9s %8s %7s %9s %9s | %9s %9s %8s %9s %9s' % ('bearing', 'rests on', 'sled', 'under', 'loaded', 'time', 'laps', 'energy', 'peak', 'brake', 'brake', 'brake', 'given up', 'returned'))
    log('   %-20s %-8s %9s %9s %9s %8s %7s %9s %9s | %9s %9s %8s %9s %9s' % ('', 'm', 'kg/m', 'craft, t', 'sled, t', 'min', '', 'TJ', 'power GW', 'min', 'km', 'g, peak', 'TJ', 'TJ'))
    out = []
    r = launch(30e3, brake=True)
    log('   %-20s %-8s %9.0f %9.0f %9.0f %8.1f %7.2f %9.0f %9.1f | %9.1f %9.0f %8.2f %9.0f %9.0f   %s' % ('the book', '', 525, 0, r['total_kg'] / 1e3, r['minutes'], r['laps'], r['KE_TJ'], r['P_GW'], r['b_min'], r['b_km'], r['b_g'], r['b_TJ'], r['b_back'], r['log']))
    out.append(dict(key='book', L=0, **r))
    for key in BEARINGS:
        for Lc in LENGTHS:
            s = A3['%s|%d' % (key, Lc)]
            r = launch(30e3, sled_kgm=s['sled_kgm'], extra_t=s['extra'] / 1e3, brake=True)
            out.append(dict(key=key, L=Lc, **r))
            log('   %-20s %-8.0f %9.0f %9.0f %9.0f %8.1f %7.2f %9.0f %9.1f | %9.1f %9.0f %8.2f %9.0f %9.0f%s' % (B_NAMES[key], Lc, s['sled_kgm'], s['extra'] / 1e3, r['total_kg'] / 1e3, r['minutes'], r['laps'], r['KE_TJ'], r['P_GW'],
                                                                                                    r['b_min'], r['b_km'], r['b_g'], r['b_TJ'], r['b_back'], '   frame limit met' if r['b_frame'] else ''))
    log('   The thrust and the power are the motor\'s own (83.29 MN to 5 km/s, 416.47 GW above), so a heavier sled takes longer and covers more laps.  The braking is of the empty sled')
    log('   with its magnets still on it, by the same motor as a generator; the frame\'s 13 g limit is the vector sum of the outward load and the deceleration.')
    log('   Logs: runs/round40_logs/md/<case>/launch.txt.')
    jsave(out, 'partA4.json')
    log.close()


# ----------------------------------------------------------------------------------------------------------------------
# PART B: a rail with a cap
# ----------------------------------------------------------------------------------------------------------------------
CAPS = (2000.0, 3000.0, 4000.0, 5000.0)
SPEEDS = (10.5e3, 12e3, 15.8e3, 20e3, 25e3, 30e3)
B_BEARINGS = ('W35_20_77', 'W35_20_70', 'W35_15_70', 'W35_10_70')


def cap_tracks(c, cap):
    """The largest odd number of 1 m tracks whose rail with fixings is inside the cap."""
    per = W_TRACK * c['rail'] * (1 + RAIL_FIX)
    n = int(math.floor(cap / per + 1e-9))
    if n % 2 == 0:
        n -= 1
    return max(n, 0), per


def heaviest(c, W, L_craft, v_cas):
    """The heaviest craft a rail of width W holds at a release speed (FORMULA X2): the pull at the release on the main
    magnets, the weight at rest on the hooked magnets (at most WI_MAX wide), the magnets and the sled carried first."""
    a, a0 = a_net(v_cas), a_rest()
    p, mu = c['p_req'], c['mag']
    m_out = p * W / a if a > 0 else float('inf')            # everything on a meter, by the release
    m_in = p * WI_MAX / a0                                   # everything on a meter, by the weight at rest
    m_tot = min(m_out, m_in)
    W_used = m_tot * max(a, 0.0) / p; Wi = m_tot * a0 / p
    craft = (m_tot - M_SLED_REST - mu * (W_used + Wi)) * L_craft
    return dict(craft=craft, by='release' if m_out <= m_in else 'rest', W_used=W_used, Wi=Wi, m_zone=mu * (W_used + Wi), m_tot=m_tot, a=a)


def fastest(c, W, L_craft, craft_kg=M_SC):
    """The fastest release of a craft on a rail of width W (bisection on the speed over the casing)."""
    if W <= 0 or heaviest(c, W, L_craft, 8e3)['craft'] < craft_kg:
        return None
    lo, hi = 8e3, 30e3
    if heaviest(c, W, L_craft, hi)['craft'] >= craft_kg:
        return hi
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if heaviest(c, W, L_craft, mid)['craft'] >= craft_kg:
            lo = mid
        else:
            hi = mid
    return lo


def deploy_days(m_casing):
    """A deployment run for this casing if one exists (rounds 9 and 37, and this round's)."""
    for p in (os.path.join(LOGS, 'deploy_%d' % m_casing, 'rising_radius_summary.json'), os.path.join(R37, 'deploy_%d' % m_casing, 'rising_radius_summary.json')):
        if os.path.exists(p):
            J = json.load(open(p))
            return J['t_end_days'], os.path.relpath(p, ROOT).replace('\\', '/')
    if m_casing == 12000:
        p = os.path.join(ROOT, 'runs', 'round9_design', 'ch9_optimal', 'L2_N165_P12MW', 'rising_radius_summary.json')
        if os.path.exists(p):
            return json.load(open(p))['t_end_days'], os.path.relpath(p, ROOT).replace('\\', '/')
    return None, None


def deploy_run(m_casing):
    """lim_simulation.py --rising-radius --m_load=... with the design run's settings (run_all.LIM_DESIGN), as round 37 ran it."""
    out = os.path.join(LOGS, 'deploy_%d' % m_casing)
    if os.path.exists(os.path.join(out, 'rising_radius_summary.json')):
        return
    os.makedirs(out, exist_ok=True)
    import run_all
    code = run_all.LIM_DESIGN.replace("'--rising-radius']", "'--rising-radius', '--m_load=%d']" % m_casing)
    env = dict(os.environ, ORBITAL_RING_OUT=out, ORBITAL_RING_SLIP_RULE='optimal', MPLBACKEND='Agg', PYTHONUTF8='1')
    with open(os.path.join(out, 'console.txt'), 'w', encoding='utf-8') as f:
        subprocess.run([sys.executable, '-c', code], env=env, stdout=f, stderr=subprocess.STDOUT, cwd=ROOT)


def part_deploy():
    for m in (14000, 16000, 17000):
        deploy_run(m)
        print(m, deploy_days(m), flush=True)


def part_b():
    log = Log('partB_a_rail_with_a_cap.txt')
    a0 = a_rest()
    log('Part B.  A rail with a cap (FORMULA X2 on round 37\'s bearings at their requirement; the outward acceleration at each speed is read from the design launch\'s series; the launches are SIM).')
    log('Tracks 1 m wide, an odd number (a center track and pairs), the rail with its fixings inside the cap.  Speeds are over the casing; in space they are %.3f km/s more.' % (V_CAS / 1e3))
    log('The craft, the sled under it (%.0f kg/m) and the magnets are held outward at the release by the main magnets and carried at rest by magnets hooked under the center rail, at most %.1f m wide [ASSUMED].' % (M_SLED_REST, WI_MAX))
    log('The rating of each bearing is 27 to 31 %% above this (round 37).  Outward acceleration: %s.' % ', '.join('%.1f km/s %.2f g' % (v / 1e3, a_net(v) / G0) for v in SPEEDS))
    out = {}
    for Lc in (124.0, 200.0):
        log('')
        log('================ The craft rests on %.0f m ================' % Lc)
        for key in B_BEARINGS:
            c = bearing(key)
            log('')
            log('--- %s: one 1 m track is %.0f kg/m of rail with fixings and holds %.0f kN/m ---' % (B_NAMES[key], cap_tracks(c, 1e9)[1], c['p_req'] * W_TRACK / 1e3))
            log('   %-10s %7s %9s | %s | %13s %14s %14s' % ('cap', 'tracks', 'rail', ' '.join('%9s' % ('%.1f km/s' % (v / 1e3)) for v in SPEEDS), 'fastest for', 'one wide track', 'its fastest for'))
            log('   %-10s %7s %9s | %s | %13s %14s %14s' % ('kg/m', '', 'kg/m', ' '.join('%9s' % 'craft, t' for v in SPEEDS), '5,000 t, km/s', 'at the cap, t', '5,000 t, km/s'))
            for cap in CAPS:
                n, per = cap_tracks(c, cap)
                W = n * W_TRACK
                row = [heaviest(c, W, Lc, v) for v in SPEEDS]
                vf = fastest(c, W, Lc)
                Wc = cap / (c['rail'] * (1 + RAIL_FIX))
                wide = heaviest(c, Wc, Lc, 30e3)['craft']
                vfw = fastest(c, Wc, Lc)
                out['%s|%d|%d' % (key, Lc, cap)] = dict(n=n, rail=n * per, craft=[r['craft'] for r in row], by=[r['by'] for r in row], m_zone=[r['m_zone'] for r in row], v_fast=vf, wide30=wide, Wc=Wc, v_fast_wide=vfw)
                fmt = lambda x: 'none' if x is None else ('30 or more' if x >= 30e3 else '%.1f' % (x / 1e3))
                log('   %-10.0f %7d %9.0f | %s | %13s %14.0f %14s' % (cap, n, n * per, ' '.join('%8.0f%s' % (max(r['craft'], 0) / 1e3, '*' if r['by'] == 'rest' else ' ') for r in row), fmt(vf), max(wide, 0) / 1e3, fmt(vfw)))
            log('   * the weight at rest on the hooked magnets is the limit, not the pull at the release.')
    log('')
    log('What else limits a heavy, slow craft, beside the sled\'s bearing (FORMULA, from the book\'s own ratings):')
    log('   %-12s %10s %28s %28s %22s' % ('speed', 'outward', 'craft whose impulse on a', 'craft, on 124 m, that puts', 'the same at their'))
    log('   %-12s %10s %28s %28s %22s' % ('km/s', 'g', 'meter of rail is the design', 'the casing support tracks', 'rating (341 kN/m)'))
    log('   %-12s %10s %28s %28s %22s' % ('', '', 'launch\'s (20.6 kN s), t', 'at their cap (245.5 kN/m), t', 't'))
    J0 = M_SC * a_net(30e3) / 30e3
    for v in SPEEDS:
        log('   %-12.1f %10.2f %28.0f %28.0f %22.0f' % (v / 1e3, a_net(v) / G0, J0 * v / a_net(v) / 1e3, (2 * (245.5e3 - 47.5e3) / a0 - M_SLED_REST) * 124.0 / 1e3, (2 * (341e3 - 47.5e3) / a0 - M_SLED_REST) * 124.0 / 1e3))
    log('   The support tracks\' figures count the craft and the sled; the magnets under the craft come off them (2 to 8 t on a meter).')
    log('')
    log('The launches of the heaviest craft at each speed, for the rail of 5,000 kg/m and the craft on 124 m (SIM, lsm_simulation.py --quick with the sled of that bearing):')
    log('   %-20s %-10s %10s %10s %9s %8s %9s %10s' % ('bearing', 'speed', 'craft', 'loaded', 'time', 'laps', 'energy', 'peak power'))
    log('   %-20s %-10s %10s %10s %9s %8s %9s %10s' % ('', 'km/s', 't', 'sled, t', 'min', '', 'TJ', 'GW'))
    runs = []
    for key in B_BEARINGS:
        c = bearing(key)
        n, per = cap_tracks(c, 5000.0)
        for v in SPEEDS:
            h = heaviest(c, n * W_TRACK, 124.0, v)
            if h['craft'] <= 0:
                continue
            Wb, Wbi = r37.widths(c, 0.0, max(a_net(v), 1e-6), a0, m_sled=M_SLED_REST)[2:]
            m_bare = c['mag'] * (Wb + Wbi)
            extra = (h['m_zone'] - m_bare) * (124.0 + 2 * L_TAPER)
            r = launch(v, mass_t=round(h['craft'] / 1e3), sled_kgm=M_SLED_REST + m_bare, extra_t=extra / 1e3, quick=True)
            runs.append(dict(key=key, v=v, craft=h['craft'], **r))
            log('   %-20s %-10.1f %10.0f %10.0f %9.1f %8.2f %9.0f %10.1f' % (B_NAMES[key], v / 1e3, h['craft'] / 1e3, r['total_kg'] / 1e3, r['minutes'], r['laps'], r['KE_TJ'], r['P_GW']))
    log('')
    log('The casing and the ring for each cap, the rail on top of 12,000 kg/m (ring_altitude.design, the book\'s sizing; deployment days from a run of lim_simulation.py where one exists):')
    log('   %-8s %-9s %12s %10s %10s %12s %12s' % ('cap', 'casing', 'cable with', 'tension', 'ring', 'deployment', 'deployment'))
    log('   %-8s %-9s %12s %10s %10s %12s %12s' % ('kg/m', 'kg/m', 'plates kg/m', 'GN', 'Mt', 'energy EJ', 'days'))
    rings = []
    for cap in (0.0,) + CAPS + (8000.0,):
        d = r37.ring_for(12000.0 + cap)
        days, f = deploy_days(int(12000 + cap))
        rings.append(dict(cap=cap, m_cable=d['m_cable'], T=d['tension'], M=d['M_ring'], E=d['E_deploy'], days=days, file=f))
        log('   %-8.0f %-9.0f %12.0f %10.1f %10.0f %12.2f %12s   %s' % (cap, 12000 + cap, d['m_cable'], d['tension'] / 1e9, d['M_ring'] / 1e9, d['E_deploy'] / 1e18, ('%.1f (SIM)' % days) if days else 'not run', f or ''))
    jsave(dict(caps=out, runs=runs, rings=rings), 'partB.json')
    log.close()


PARTS.update(A=part_a, A3=part_a3, A4=part_a4, B=part_b, DEPLOY=part_deploy)


# ----------------------------------------------------------------------------------------------------------------------
# PART E: deep-space launches (two-body figures, FORMULA X9; one run of the Sun and the Earth together as a check)
# ----------------------------------------------------------------------------------------------------------------------
GM_SUN = 1.32712440018e20          # m3/s2 (IAU / JPL)
AU = 1.495978707e11                # m
YEAR = 365.25 * 86400.0
GM_EARTH = ring.V_ORBIT ** 2 * ring.R_ORBIT        # from the repository's own orbital velocity at the ring
V_EARTH = math.sqrt(GM_SUN / AU)                    # 29.78 km/s, the Earth on a circle at 1 AU
OBLIQUITY = math.radians(23.44)
# semi-major axis (AU), GM (m3/s2), mean radius (m): standard values (JPL planetary fact sheets) [not in the repository before this round]
PLANETS = (('Mars', 1.5237, 4.2828e13, 3.3895e6), ('Jupiter', 5.2038, 1.26687e17, 6.9911e7), ('Saturn', 9.5826, 3.79312e16, 5.8232e7),
           ('Uranus', 19.191, 5.7940e15, 2.5362e7), ('Neptune', 30.07, 6.8365e15, 2.4622e7))
TITAN = dict(a=1.22187e9, GM=8.9781e12, R=2.5747e6)       # m from Saturn, m3/s2, m
V_ESC_RING = math.sqrt(2.0) * V_ORB


def v_inf_earth(v_space):
    return math.sqrt(v_space ** 2 - V_ESC_RING ** 2) if v_space > V_ESC_RING else None


def kepler_time(r1, vr1, vt1, r2, mu=GM_SUN):
    """Time to go from r1 (radial speed vr1 >= 0, transverse speed vt1) out to r2 on a two-body path, and the radial and
    transverse speed there.  None if the path does not reach r2."""
    v1sq = vr1 * vr1 + vt1 * vt1
    eps = 0.5 * v1sq - mu / r1
    h = r1 * vt1
    v2sq = 2 * (eps + mu / r2)
    vt2 = h / r2
    if v2sq <= vt2 * vt2:
        return None
    vr2 = math.sqrt(v2sq - vt2 * vt2)
    p = h * h / mu
    e = math.sqrt(max(0.0, 1 + 2 * eps * h * h / mu ** 2))
    if abs(eps) < 1e-6 * mu / r1:                       # a parabola: Barker's equation from the true anomaly
        def tpar(r, vr):
            D = math.sqrt(max(2 * r / p - 1.0, 0.0)) * (1 if vr >= 0 else -1)      # tan(nu / 2)
            return 0.5 * math.sqrt(p ** 3 / mu) * (D + D ** 3 / 3.0)
        return tpar(r2, vr2) - tpar(r1, vr1), vr2, vt2
    a = -mu / (2 * eps)
    if eps < 0:
        def tell(r, vr):
            c = max(-1.0, min(1.0, (1 - r / a) / e))
            E = math.acos(c) * (1 if vr >= 0 else -1)
            return math.sqrt(a ** 3 / mu) * (E - e * math.sin(E))
        return tell(r2, vr2) - tell(r1, vr1), vr2, vt2

    def thyp(r, vr):
        c = max(1.0, (1 - r / a) / e)
        H = math.acosh(c) * (1 if vr >= 0 else -1)
        return math.sqrt((-a) ** 3 / mu) * (e * math.sinh(H) - H)
    return thyp(r2, vr2) - thyp(r1, vr1), vr2, vt2


def trip(v_inf, a_planet_au, v_earth=None, beta=0.0):
    """Leave the Earth's orbit with the excess v_inf at the angle beta from the Earth's motion (in the plane of the Earth's
    orbit), coast to a planet's orbit taken as a circle in the same plane.  Returns years, the speed around the Sun at the
    start, and the excess on arriving at the planet."""
    ve = V_EARTH if v_earth is None else v_earth
    r2 = a_planet_au * AU
    k = kepler_time(AU, v_inf * math.sin(beta), ve + v_inf * math.cos(beta), r2)
    if k is None:
        return None
    t, vr2, vt2 = k
    vp = math.sqrt(GM_SUN / r2)
    return dict(years=t / YEAR, v_arr=math.hypot(vr2, vt2 - vp), v_helio_arr=math.hypot(vr2, vt2))


def titan_arrival(v_inf_saturn):
    v_s = math.sqrt(v_inf_saturn ** 2 + 2 * PLANETS[2][2] / TITAN['a'])        # speed past Titan's orbit, against Saturn
    v_t = math.sqrt(PLANETS[2][2] / TITAN['a'])
    esc = math.sqrt(2 * TITAN['GM'] / TITAN['R'])
    lo, hi = abs(v_s - v_t), v_s + v_t
    return dict(v_sat=v_s, v_titan=v_t, rel_lo=lo, rel_hi=hi, entry_lo=math.hypot(lo, esc), entry_hi=math.hypot(hi, esc))


def sun_earth_run(v_space, phi, days=40.0):
    """SIM: the craft released from the ring at the angle phi (from the line Sun to Earth, in the sense of the Earth's
    motion), in the plane of the Earth's orbit, with the Sun and the Earth both pulling; the Earth on a circle.  Returns the
    speed around the Sun that a two-body path of the same energy has at 1 AU."""
    from scipy.integrate import solve_ivp
    n = V_EARTH / AU

    def f(t, y):
        xe, ye = AU * math.cos(n * t), AU * math.sin(n * t)
        ds = math.hypot(y[0], y[1]); dx, dy = y[0] - xe, y[1] - ye; de = math.hypot(dx, dy)
        return [y[2], y[3], -GM_SUN * y[0] / ds ** 3 - GM_EARTH * dx / de ** 3, -GM_SUN * y[1] / ds ** 3 - GM_EARTH * dy / de ** 3]
    y0 = [AU + R * math.cos(phi), R * math.sin(phi), -v_space * math.sin(phi), V_EARTH + v_space * math.cos(phi)]
    sol = solve_ivp(f, (0, days * 86400.0), y0, rtol=1e-11, atol=1e-3, max_step=3600.0)
    y = sol.y[:, -1]; t = sol.t[-1]
    xe, ye = AU * math.cos(n * t), AU * math.sin(n * t)
    eps = 0.5 * (y[2] ** 2 + y[3] ** 2) - GM_SUN / math.hypot(y[0], y[1]) - GM_EARTH / math.hypot(y[0] - xe, y[1] - ye)
    return math.sqrt(2 * (eps + GM_SUN / AU)), math.hypot(y[0] - xe, y[1] - ye)


def part_e():
    log = Log('partE_deep_space.txt')
    r_dec, r_jun = 0.98372, 1.01628          # AU, the Earth's distance from the Sun at the two solstices (e = 0.0167, perihelion on about 3 January)
    v_dec = V_EARTH * math.sqrt(2 / r_dec - 1); v_jun = V_EARTH * math.sqrt(2 / r_jun - 1)
    v_sun_esc = math.sqrt(2.0) * V_EARTH
    log('Part E.  Deep-space launches (FORMULA X9, two-body: the Earth alone to the edge of its pull, then the Sun alone; the planets on circles in the plane of the Earth\'s orbit).')
    log('From the repository: the ring\'s radius %.0f m and orbital velocity %.1f m/s (ring_altitude.py), so the escape velocity at the ring is %.1f m/s; the casing\'s own %.1f m/s;' % (R, V_ORB, V_ESC_RING, V_CAS))
    log('the launches from lsm_simulation.py.  Not in the repository before this round: the Sun (GM %.6e m3/s2, 1 AU = %.4e m), the planets\' distances and masses (standard values).' % (GM_SUN, AU))
    log('The Earth around the Sun: %.2f km/s on a circle; %.2f km/s at the December solstice and %.2f km/s at the June solstice.  The escape velocity from the Sun at the Earth\'s distance: %.2f km/s.' % (
        V_EARTH / 1e3, v_dec / 1e3, v_jun / 1e3, v_sun_esc / 1e3))
    log('')
    log('"With the Earth\'s motion at the best time of year": the ring is over the equator, so a craft leaves the Earth in the plane of the equator.  That plane holds the direction of the')
    log('Earth\'s motion only at the two solstices.  At an equinox the best a launch can do is %.1f degrees off it.  The table gives the mean (the Earth at %.2f km/s), the best (December) and the worst (an equinox).' % (math.degrees(OBLIQUITY), V_EARTH / 1e3))
    log('')
    rows = [('Transfer to geosynchronous orbit', 9.8e3), ('Transfer to the Moon', 10.5e3), ('Mars, minimum energy', 11.0e3), ('Mars, fast transit', 12.0e3), ('Crewed limit of 3 g', 16.3e3),
            ('15.8 km/s over the casing', 15.8e3 + V_CAS), ('20 km/s over the casing', 20e3 + V_CAS), ('25 km/s over the casing', 25e3 + V_CAS), ('Cargo, 30 km/s over the casing', 30e3 + V_CAS)]
    log('1. Leaving the Earth and the Sun.  Speeds in km/s.  The launch\'s time and felt load are from lsm_simulation.py --quick with the 5,000 t craft on the book\'s sled (SIM).')
    log('   %-34s %8s %8s %7s %8s | %8s %9s %9s %9s | %9s %9s %10s' % ('launch', 'release', 'over the', 'felt', 'launch', 'excess,', 'around', 'best', 'worst', 'excess,', 'best', 'farthest'))
    log('   %-34s %8s %8s %7s %8s | %8s %9s %9s %9s | %9s %9s %10s' % ('', 'in space', 'casing', 'g', 'min', 'Earth', 'the Sun', '(Dec.)', '(equinox)', 'the Sun', '(Dec.)', 'from the'))
    log('   %-34s %8s %8s %7s %8s | %8s %9s %9s %9s | %9s %9s %10s' % ('', '', '', '', '', '', '', '', '', '', '', 'Sun, AU'))
    out = []
    for name, vs in rows:
        L = launch(vs - V_CAS, quick=True)
        vi = v_inf_earth(vs)
        o = dict(name=name, v_space=vs, minutes=L['minutes'], g=L['g_out'], v_inf=vi)
        if vi is None:
            log('   %-34s %8.2f %8.2f %7.2f %8.1f | %8s' % (name, vs / 1e3, (vs - V_CAS) / 1e3, L['g_out'], L['minutes'], 'stays in Earth orbit'))
            out.append(o); continue
        vh = V_EARTH + vi; vhb = v_dec + vi
        vhw = math.sqrt(V_EARTH ** 2 + vi ** 2 + 2 * V_EARTH * vi * math.cos(OBLIQUITY))
        ex = math.sqrt(vh ** 2 - v_sun_esc ** 2) if vh > v_sun_esc else None
        exb = math.sqrt(vhb ** 2 - 2 * GM_SUN / (r_dec * AU)) if vhb ** 2 > 2 * GM_SUN / (r_dec * AU) else None
        a = 1.0 / (2.0 / AU - vh ** 2 / GM_SUN)
        far = ('%10.2f' % ((2 * a - AU) / AU)) if a > 0 else '    leaves'
        o.update(v_helio=vh, v_helio_best=vhb, v_helio_worst=vhw, v_inf_sun=ex, v_inf_sun_best=exb)
        out.append(o)
        log('   %-34s %8.2f %8.2f %7.2f %8.1f | %8.2f %9.2f %9.2f %9.2f | %9s %9s %s' % (name, vs / 1e3, (vs - V_CAS) / 1e3, L['g_out'], L['minutes'], vi / 1e3, vh / 1e3, vhb / 1e3, vhw / 1e3,
                                                                                   ('%.2f' % (ex / 1e3)) if ex else 'none', ('%.2f' % (exb / 1e3)) if exb else 'none', far))
    vs_esc = math.sqrt((v_sun_esc - V_EARTH) ** 2 + V_ESC_RING ** 2)
    log('   The release that just leaves the solar system: an excess of %.2f km/s at the Earth, which is %.2f km/s in space and %.2f km/s over the casing, at %.2f g.' % (
        (v_sun_esc - V_EARTH) / 1e3, vs_esc / 1e3, (vs_esc - V_CAS) / 1e3, a_out(vs_esc - V_CAS) / G0))
    log('   The book\'s "about 58 km/s" for the 30 km/s launch: %.2f km/s here at the Earth\'s mean speed, %.2f km/s in December and %.2f km/s in June.' % (out[-1]['v_helio'] / 1e3, out[-1]['v_helio_best'] / 1e3, (v_jun + out[-1]['v_inf']) / 1e3))
    log('')
    log('   Check with the Sun and the Earth pulling together (SIM, scipy solve_ivp, the launch in the plane of the Earth\'s orbit, 72 release points around the ring, 40 days):')
    for name, vs in (rows[4], rows[-1]):
        best = max(sun_earth_run(vs, 2 * math.pi * k / 72)[0] for k in range(72))
        log('   %-34s best release point: %.2f km/s around the Sun at 1 AU, against %.2f km/s by the two-body figures.' % (name, best / 1e3, (V_EARTH + v_inf_earth(vs)) / 1e3))
    log('')
    log('2. Flight with no burn on the way, released along the Earth\'s motion (the Earth at %.2f km/s).  Years to the planet\'s orbit, and the excess speed on arriving at the planet,' % (V_EARTH / 1e3))
    log('   which is the speed against the planet that the craft has to lose before the planet\'s own pull is counted.  The planet has to be at that place: the launch waits for it.')
    log('   %-34s %s' % ('launch', ''.join('%22s' % p[0] for p in PLANETS)))
    log('   %-34s %s' % ('', ''.join('%22s' % 'years / km/s' for p in PLANETS)))
    trips = {}
    for o in out:
        if o['v_inf'] is None:
            continue
        cells = []
        for pn, a_au, gm, rad in PLANETS:
            tr = trip(o['v_inf'], a_au)
            trips['%s|%s' % (o['name'], pn)] = tr
            cells.append('%22s' % ('does not reach' if tr is None else ('%.2f / %.1f' % (tr['years'], tr['v_arr'] / 1e3)) if tr['years'] >= 0.3 else ('%.0f days / %.1f' % (tr['years'] * 365.25, tr['v_arr'] / 1e3))))
        log('   %-34s %s' % (o['name'], ''.join(cells)))
    log('   The least excess that reaches each planet\'s mean distance at all, the release it takes, and the years on the way:')
    for pn, a_au, gm, rad in PLANETS:
        vi = V_EARTH * (math.sqrt(2 * a_au / (1 + a_au)) - 1)
        vs = math.hypot(vi, V_ESC_RING)
        log('   %-10s excess %.2f km/s, release %.2f km/s in space (%.2f km/s over the casing, %.2f g), %.2f years.' % (pn, vi / 1e3, vs / 1e3, (vs - V_CAS) / 1e3, a_out(vs - V_CAS) / G0, 0.5 * ((1 + a_au) / 2) ** 1.5))
    log('   Table 10.1\'s 11.0 km/s for Mars at least energy leaves 2.89 km/s, which reaches 1.51 AU; Mars is between 1.38 and 1.67 AU from the Sun, 1.52 AU as a mean.')
    log('   The best aim is not always along the Earth\'s motion: the least time over every aim in the plane (and what the aim along the Earth\'s motion gives), years:')
    for o in out:
        if o['v_inf'] is None:
            continue
        cells = []
        for pn, a_au, gm, rad in PLANETS:
            best = None
            for b in np.radians(np.arange(0.0, 90.01, 1.0)):
                tr = trip(o['v_inf'], a_au, beta=float(b))
                if tr and (best is None or tr['years'] < best[0]):
                    best = (tr['years'], math.degrees(b))
            t0 = trip(o['v_inf'], a_au)
            cells.append('%22s' % ('does not reach' if best is None else '%.2f at %2.0f deg (%s)' % (best[0], best[1], ('%.2f' % t0['years']) if t0 else 'none')))
        log('   %-34s %s' % (o['name'], ''.join(cells)))
    log('')
    log('   Titan.  The craft comes to Saturn with the excess in the table, falls to Titan\'s orbit (%.0f km from Saturn, where Titan moves at %.2f km/s) and meets Titan:' % (TITAN['a'] / 1e3, math.sqrt(PLANETS[2][2] / TITAN['a']) / 1e3))
    log('   %-34s %10s %12s %14s %22s %22s' % ('launch', 'years', 'excess at', 'speed past', 'speed against Titan', 'speed at Titan\'s'))
    log('   %-34s %10s %12s %14s %22s %22s' % ('', '', 'Saturn', 'Titan\'s orbit', '(with / against it)', 'surface level'))
    for o in out:
        tr = trips.get('%s|Saturn' % o['name'])
        if not tr:
            continue
        ta = titan_arrival(tr['v_arr'])
        log('   %-34s %10.2f %12.1f %14.1f %22s %22s' % (o['name'], tr['years'], tr['v_arr'] / 1e3, ta['v_sat'] / 1e3, '%.1f / %.1f' % (ta['rel_lo'] / 1e3, ta['rel_hi'] / 1e3), '%.1f / %.1f' % (ta['entry_lo'] / 1e3, ta['entry_hi'] / 1e3)))
    log('   Titan\'s own escape velocity is %.2f km/s.  How the craft loses that speed (its own drive, Titan\'s air, or both) is not worked out here.' % (math.sqrt(2 * TITAN['GM'] / TITAN['R']) / 1e3))
    log('')
    log('3. The other way around: the launch that a resupply to Titan needs for a given flight time (released along the Earth\'s motion, no burn on the way).')
    log('   %-12s %10s %10s %10s %8s %12s %12s %16s' % ('flight', 'excess,', 'release', 'over the', 'felt', 'around the', 'excess at', 'speed against'))
    log('   %-12s %10s %10s %10s %8s %12s %12s %16s' % ('years', 'Earth', 'in space', 'casing', 'g', 'Sun', 'Saturn', 'Titan'))
    need = []
    hoh = math.sqrt(GM_SUN / AU) * (math.sqrt(2 * PLANETS[2][1] / (1 + PLANETS[2][1])) - 1)
    for T in (0.75, 1.0, 1.5, 2.0, 3.0, 4.0, 5.0, None):
        if T is None:
            vi = hoh
        else:
            lo, hi = hoh, 80e3
            for _ in range(80):
                mid = 0.5 * (lo + hi)
                if trip(mid, PLANETS[2][1])['years'] > T:
                    lo = mid
                else:
                    hi = mid
            vi = hi
        tr = trip(vi * (1 + 1e-9), PLANETS[2][1]); ta = titan_arrival(tr['v_arr'])
        vs = math.hypot(vi, V_ESC_RING)
        need.append(dict(T=tr['years'], v_inf=vi, v_space=vs, v_cas=vs - V_CAS, g=a_out(vs - V_CAS) / G0, v_helio=V_EARTH + vi, v_arr=tr['v_arr'], titan=ta))
        log('   %-12s %10.2f %10.2f %10.2f %8.2f %12.2f %12.1f %16s' % (('%.2f' % tr['years']) + ('' if T else ' (least)'), vi / 1e3, vs / 1e3, (vs - V_CAS) / 1e3, a_out(vs - V_CAS) / G0, (V_EARTH + vi) / 1e3, tr['v_arr'] / 1e3,
                                                                '%.1f / %.1f' % (ta['rel_lo'] / 1e3, ta['rel_hi'] / 1e3)))
    log('   The last row is the least-energy path, which only just reaches Saturn\'s orbit.  The felt load is at the release, from the formula of round 37 (V1).')
    jsave(dict(rows=out, trips=trips, need=need, v_earth=V_EARTH, v_dec=v_dec, v_jun=v_jun), 'partE.json')
    log.close()


PARTS.update(E=part_e)


# ----------------------------------------------------------------------------------------------------------------------
# PART C: other ways to a lighter rail
# ----------------------------------------------------------------------------------------------------------------------
L_REF = 124.0            # m, the length the craft rests on in Parts C and D (Chapter 16 and rounds 33 to 36)
E_LAM = 0.95 * 200e9     # Pa, a stack of electrical steel sheets loaded in the plane of the sheets [ASSUMED: steel, 95 % stacking]


def rec_of(name):
    """A pull curve by its family name: round 37's families from its cache, this round's from field_curve."""
    if name in r37.FAMILIES:
        return fd37(name)
    f = dict(C_FAMILIES[name]); f.setdefault('rail', 'lam')
    rec = field_curve(name, lambda: build_shaped(f, G_REF, G_REF / 8))
    rec['fam'] = f
    return rec


def dpoint(rec, level, gap, tape, field='worst'):
    """round37.design_point, put right for a rail of another steel and for a pole that is not a plain rectangle."""
    f = rec['fam']
    dp = r37.design_point(rec, level, gap, tape, field=field)
    if 'rail_bs' in f:
        dp['rail'] = f['pt'] * gap * f.get('rho_rail', r37.RHO_LAM)
    if f.get('step'):
        dp['fill'] = dp['n_tape'] * 0.012 * r37.TAPE_T / (rec['slot_area'] * gap * gap)
        dp['iron'] = (rec['pole_area'] / (f['pw'] + f['sw']) + f['yt']) * gap * f.get('rho_mag', r37.RHO_LAM)
        dp['mag'] = (dp['iron'] + dp['tape'] * (1 + r37.CRYO)) * (1 + r37.STRUCT)
    return dp


def pick40(rec, gap, tape, ratio_min=1.25, field='worst', a=None):
    """round37.pick with dpoint: the current that gives the least rail, the rating at least ratio_min above the requirement,
    the tape in at most half of its slot."""
    a = a_net(30e3) if a is None else a
    best = None
    top = min(2.86e6, rec['rows'][-1]['level'] / r37.RATE + 1.0)
    for level in np.arange(0.8e6, top, 0.05e6):
        dp = dpoint(rec, level, gap, tape, field=field)
        if dp['ratio'] < ratio_min or dp['fill'] > 0.5 or dp['ic_margin_rate'] > 1.0 or dp['p_req'] <= dp['mag'] * a:
            continue
        kg = dp['rail'] / (dp['p_req'] - dp['mag'] * a)
        if best is None or kg < best[0]:
            best = (kg, dp)
    return best[1] if best else None


def size_row(dp, L=L_REF):
    aR, a0 = a_net(30e3), a_rest()
    Wo, Wi, Wb, Wbi = r37.widths(dp, M_SC / L, aR, a0, m_sled=M_SLED_REST)
    return dict(Wo=Wo, Wi=Wi, rail=Wo * dp['rail'] * (1 + RAIL_FIX), m_zone=dp['mag'] * (Wo + Wi))


def air_size(rec, tape, gap, L=L_REF, ratio_min=1.25):
    """Windings with no iron over a thin rail, sized by round 37's rules (FORMULA X3 on the SIM curve): the tape at half of
    its limit at the largest field in the winding, the rating (1.4 times the current) at least 1.25 times the requirement,
    the tape in at most half of the winding's room.  Returns the lightest rail that meets them, or None."""
    aR = a_net(30e3)
    lv = np.array([q['level'] for q in rec['rows']]); pp = np.array([q['p'] for q in rec['rows']]); bb = np.array([q['B_max'] for q in rec['rows']])
    best = None
    for level in np.arange(lv[0], lv[-1] / r37.RATE + 1.0, 0.5e6):
        p = float(np.interp(level, lv, pp)); B = float(np.interp(level, lv, bb))
        p_rate = float(np.interp(r37.RATE * level, lv, pp)); B_rate = float(np.interp(r37.RATE * level, lv, bb))
        Ic = tape(B)
        n_tape = level * gap / (0.5 * Ic)                                    # tapes in one coil side
        pitch = rec['pitch'] * gap
        t_kg = n_tape * 0.012 * r37.TAPE_T * r37.TAPE_RHO / pitch
        fill = n_tape * 0.012 * r37.TAPE_T / (0.6 * pitch * rec['wd'] * gap)
        mag = t_kg * (1 + r37.CRYO) * (1 + r37.STRUCT)
        if fill > 0.5 or p_rate < ratio_min * p or r37.RATE * 0.5 * Ic > tape(B_rate) or p <= mag * aR:
            continue
        W = (M_SC / L + M_SLED_REST) * aR / (p - mag * aR)
        rail = W * rec['pt'] * gap * r37.RHO_LAM * (1 + RAIL_FIX)
        if best is None or rail < best['rail']:
            best = dict(level=level, p=p, B=B, Ic=Ic, n_tape=n_tape, fill=fill, mag=mag, W=W, rail=rail, m_zone=mag * W, J_e=level * gap / (0.6 * pitch * rec['wd'] * gap), ratio=p_rate / p)
    return best


def part_c():
    log = Log('partC_other_ways_to_a_lighter_rail.txt')
    aR, a0 = a_net(30e3), a_rest()
    log('Part C.  Other ways to a lighter rail.  All for the 5,000 t craft at 30 km/s over the casing, resting on %.0f m, one wide track, the rail with its fixings.' % L_REF)
    log('The sizing rules are round 37\'s.  Reference (round 37\'s carried magnet, W35):')
    ref = {}
    for key in BEARINGS:
        c = bearing(key); s = size_row(c)
        ref[key] = s
        log('   %-22s width %5.2f m, rail %5.0f kg/m, magnets under the craft %5.2f t/m' % (B_NAMES[key], s['Wo'], s['rail'], s['m_zone'] / 1e3))
    out = dict(ref=ref)

    # ---- 1. colder tape -------------------------------------------------------------------------------------------------
    log('')
    log('1. Tape on the sled colder than nitrogen.')
    log('   Tape data: the bearing\'s own tape is measured at 70 K and 77.5 K only.  The colder figures are from the 2019 sample measured at 30, 50, 60 and 70 K')
    log('   (data/THEVA_ProLine_TPL4420c_Robinson_2019_30K_50K_60K_70K.csv, lowest over all field angles), given two ways: as measured, and times what the bearing\'s tape carries')
    log('   over that sample at 70 K and the same field, no more than twice [ASSUMED].  Critical current of a 12 mm tape, A:')
    tapes = [('77.5 K, bearing\'s tape', Tape(77, 'ap')), ('70 K, bearing\'s tape', Tape(70, 'ap')), ('70 K, 2019 sample', Tape(70, '2019'))]
    for T in (60, 50, 30):
        tapes += [('%d K, 2019 sample' % T, Tape(T, '2019')), ('%d K, scaled [ASSUMED]' % T, Tape(T, 'ap*'))]
    log('   %-26s %s' % ('', ''.join('%9s' % ('%g T' % B) for B in (1, 2, 3, 5, 7))))
    for n, tp in tapes:
        log('   %-26s %s' % (n, ''.join('%9.0f' % tp(B) for B in (1, 2, 3, 5, 7))))
    log('')
    log('   a. The iron-pole magnets of round 37 with colder tape (FORMULA on the SIM curves; the best family for each case, all of round 37\'s twelve and this round\'s six tried):')
    log('   %-26s %-6s %-7s %8s %9s %9s %8s %8s %9s' % ('tape', 'gap', 'family', 'width', 'rail', 'magnets', 'pole', 'tape in', 'against'))
    log('   %-26s %-6s %-7s %8s %9s %9s %8s %8s %9s' % ('', 'mm', '', 'm', 'kg/m', 't/m', 'T', 'slot', 'W35 70 K'))
    names = list(r37.FAMILIES) + [n for n in C_FAMILIES if n != 'CHK' and os.path.exists(os.path.join(LOGS, 'fd_%s.json' % n))]
    plain = [n for n in names if n in r37.FAMILIES and 'ybs' not in r37.FAMILIES[n] and r37.FAMILIES[n]['rail'] == 'lam']
    cold = {}
    for n, tp in tapes:
        for gap in (0.020, 0.010):
            best = None
            for fam in plain:
                dp = pick40(rec_of(fam), gap, tp)
                if dp is None:
                    continue
                s = size_row(dp)
                if best is None or s['rail'] < best[1]['rail']:
                    best = (fam, s, dp)
            if best is None:
                log('   %-26s %-6.0f none meets the rules' % (n, gap * 1e3)); continue
            fam, s, dp = best
            base = ref['W35_20_70' if gap == 0.020 else 'W35_10_70']['rail']
            cold['%s|%d' % (n, round(gap * 1e3))] = dict(fam=fam, **s, B_pole=dp['B_pole'], fill=dp['fill'])
            log('   %-26s %-6.0f %-7s %8.2f %9.0f %9.2f %8.2f %8.2f %9.2f' % (n, gap * 1e3, fam, s['Wo'], s['rail'], s['m_zone'] / 1e3, dp['B_pole'], dp['fill'], s['rail'] / base))
    log('   With iron poles the iron is the limit, not the tape, once the tape is at 70 K: colder tape lets a narrower slot be used and little more.')
    out['cold_iron'] = cold

    log('')
    log('   b. Windings with no iron on the sled, over a thin rail of steel sheets driven far into saturation (SIM: magnetostatic_2d with round 37\'s saturating solve, cell = gap / 8).')
    log('      Coil sides of alternating sign side by side across the track, each 0.6 of the pitch wide; "clear" is from the winding\'s face to the rail (the gap and the cryostat\'s wall).')
    log('      All lengths in gaps; ampere-turns in one coil side for each meter of gap; pull in MPa on the track; the largest field in the winding in T.')
    airs = []
    for cse in AIR_CASES:
        p = os.path.join(LOGS, 'air_p%03d_t%03d_c%03d_d%02d.json' % (round(cse[0] * 10), round(cse[1] * 100), round(cse[2] * 100), round(cse[3] * 10)))
        if os.path.exists(p):
            airs.append(json.load(open(p)))
    log('      %-6s %-6s %-6s %-6s | %s' % ('pitch', 'rail', 'clear', 'depth', ''.join('%16s' % ('%.0f MA/m' % (l / 1e6)) for l in AIR_LEVELS)))
    for rec in airs:
        log('      %-6.1f %-6.2f %-6.2f %-6.1f | %s' % (rec['pitch'], rec['pt'], rec['clear'], rec['wd'], ''.join('%16s' % ('%.3f / %.1f' % (q['p'] / 1e6, q['B_max'])) for q in rec['rows'])))
    log('')
    log('      Sized by round 37\'s rules for the craft on %.0f m (the lightest rail that meets them; "gap" is the length unit, so the mechanical gap is the clearance less the cryostat\'s wall):' % L_REF)
    log('      %-26s %-5s %-6s %-6s %-6s %8s %8s %9s %8s %8s %9s %9s %8s' % ('tape', 'gap', 'pitch', 'rail', 'clear', 'pull', 'width', 'rail', 'magnets', 'winding', 'current', 'tape in', 'against'))
    log('      %-26s %-5s %-6s %-6s %-6s %8s %8s %9s %8s %8s %9s %9s %8s' % ('', 'mm', 'mm', 'mm', 'mm', 'MPa', 'm', 'kg/m', 't/m', 'T', 'A/mm2', 'its room', 'iron 70 K'))
    air_best = {}
    for n, tp in tapes:
        for gap in (0.020, 0.010):
            best = None
            for rec in airs:
                if rec['wd'] != 2.0:
                    continue
                if abs(rec['clear'] - (1.5 if gap == 0.020 else 2.0)) > 1e-6:        # a 10 mm wall in both cases
                    continue
                s = air_size(rec, tp, gap)
                if s and (best is None or s['rail'] < best[1]['rail']):
                    best = (rec, s)
            if best is None:
                log('      %-26s %-5.0f none meets the rules' % (n, gap * 1e3)); continue
            rec, s = best
            base = ref['W35_20_70' if gap == 0.020 else 'W35_10_70']['rail']
            air_best['%s|%d' % (n, round(gap * 1e3))] = dict(pitch=rec['pitch'], pt=rec['pt'], clear=rec['clear'], **s)
            log('      %-26s %-5.0f %-6.0f %-6.1f %-6.0f %8.3f %8.2f %9.0f %8.2f %8.2f %9.0f %9.2f %8.2f' % (n, gap * 1e3, rec['pitch'] * gap * 1e3, rec['pt'] * gap * 1e3, rec['clear'] * gap * 1e3, s['p'] / 1e6, s['W'], s['rail'],
                                                                                                    s['m_zone'] / 1e3, s['B'], s['J_e'] / 1e6, s['fill'], s['rail'] / base))
    log('      The wall of the cryostat is 10 mm in both cases [ASSUMED]: clear 30 mm for a 20 mm gap, 20 mm for a 10 mm gap.  The magnets for the weight at rest are not in these figures.')
    log('      Not checked for these windings: the forces inside them (the field times the current is up to %.0f MPa of pressure), their protection if a tape goes normal, and the cryogen and its tank.' % (
        max((s['B'] ** 2 / (2 * MU0) / 1e6 for s in air_best.values()), default=0.0)))
    out['air'] = air_best

    # ---- 2. cobalt iron, shaped poles, better steel -------------------------------------------------------------------
    log('')
    log('2. Poles of cobalt iron, poles of other shapes, and a rail of a better steel (SIM: new field runs; FORMULA: the sizing).  Tape: the bearing\'s own, at 70 K.')
    what = {'W35': 'round 37\'s carried magnet', 'CHK': 'the same through this round\'s builder (a check)', 'C25': 'poles and yoke of cobalt iron, 2.3 T (round 37)', 'C15': 'the same, thinner rail (round 37)',
            'R21': 'rail of low-carbon iron sheet, 2.1 T, 3.0 gaps', 'R23': 'rail of cobalt iron sheet, 2.3 T, 2.75 gaps', 'RC23': 'poles, yoke and rail of cobalt iron',
            'SH1': 'poles wider at the root (6.5 gaps under a 5 gap face)', 'SH2': 'pole shoes (a 6.5 gap face on a 5 gap pole)', 'SH3': 'a wider root (7 gaps) and a deeper slot'}
    log('   %-6s %-52s %-6s %8s %9s %9s %8s %9s %10s' % ('family', '', 'gap', 'width', 'rail', 'magnets', 'pole', 'against', 'pull at'))
    log('   %-6s %-52s %-6s %8s %9s %9s %8s %9s %10s' % ('', '', 'mm', 'm', 'kg/m', 't/m', 'T', 'W35', '2.8 MA, MPa'))
    shp = {}
    t70 = Tape(70, 'ap')
    for fam in ('W35', 'CHK', 'C25', 'C15', 'R21', 'R23', 'RC23', 'SH1', 'SH2', 'SH3'):
        if fam not in r37.FAMILIES and not os.path.exists(os.path.join(LOGS, 'fd_%s.json' % fam)):
            log('   %-6s %-52s not run' % (fam, what[fam])); continue
        rec = rec_of(fam)
        for gap in (0.020, 0.010):
            dp = pick40(rec, gap, t70)
            if dp is None:
                log('   %-6s %-52s %-6.0f none meets the rules' % (fam, what[fam], gap * 1e3)); continue
            s = size_row(dp)
            base = shp.get('W35|%d' % round(gap * 1e3), s)['rail']
            shp['%s|%d' % (fam, round(gap * 1e3))] = dict(**s, B_pole=dp['B_pole'])
            log('   %-6s %-52s %-6.0f %8.2f %9.0f %9.2f %8.2f %9.2f %10.3f' % (fam, what[fam], gap * 1e3, s['Wo'], s['rail'], s['m_zone'] / 1e3, dp['B_pole'], s['rail'] / base, r37.interp_rows(rec, 2.8e6, 'p') / 1e6))
    out['shapes'] = shp
    co = 0.49 * 0.75 * shp.get('R23|20', dict(rail=0))['rail'] / (1 + RAIL_FIX) * L_RING / 1e9
    log('   A rail of cobalt iron (49 %% cobalt) at a 20 mm gap holds %.0f Mt of cobalt around the ring (%.0f Mt at 10 mm).' % (0.49 * shp.get('R23|20', dict(rail=0))['rail'] / (1 + RAIL_FIX) * L_RING / 1e9,
                                                                                                             0.49 * shp.get('R23|10', dict(rail=0))['rail'] / (1 + RAIL_FIX) * L_RING / 1e9))
    log('   Cobalt iron on the sled only (poles and yoke): %.0f t of cobalt under the craft at 20 mm.' % (0.49 * 0.8 * shp.get('C25|20', dict(m_zone=0))['m_zone'] * (L_REF + 2 * L_TAPER) / 1e3))

    # ---- 3. the rail as part of the casing's structure ------------------------------------------------------------------
    log('')
    log('3. The rail as part of the casing\'s structure (FORMULA X4).  The rail is a stack of thin sheets that stand across the track.  Along the ring the stack carries nothing: the sheets are')
    log('   not joined to one another in that direction.  Across the track each sheet is a beam as deep as the rail is thick, so the rail spans from one web of the deck to the next by itself.')
    log('   The pull on the rail is the bearing\'s %.2f to %.2f MPa.  A strip that spans s between webs: stress 0.75 p s^2 / t^2, sag 5 p s^4 / (32 E t^3), first frequency (pi / 2 s^2) sqrt(E t^2 / 12 rho).' % (
        min(bearing(k)['p_req'] for k in BEARINGS) / 1e6, max(bearing(k)['p_req'] for k in BEARINGS) / 1e6))
    log('   %-22s %7s %8s | %30s | %30s | %14s %16s' % ('bearing', 'rail', 'pull', 'webs every 1.2 m (each track)', 'webs every 0.6 m', 'web spacing for', 'a carbon fibre'))
    log('   %-22s %7s %8s | %30s | %30s | %14s %16s' % ('', 'mm', 'MPa', 'stress MPa / sag mm / Hz', 'stress MPa / sag mm / Hz', 'a sag of 5 %', 'deck that sags'))
    log('   %-22s %7s %8s | %30s | %30s | %14s %16s' % ('', '', '', '', '', 'of the gap, m', 'the same, kg/m'))
    struct = {}
    for key in BEARINGS:
        c = bearing(key); t = r37.FAMILIES['W35']['pt'] * c['gap']; p = c['p_req']
        cells = []
        for s_ in (1.2, 0.6):
            cells.append('%8.0f / %6.2f / %5.0f' % (0.75 * p * s_ ** 2 / t ** 2 / 1e6, 5 * p * s_ ** 4 / (32 * E_LAM * t ** 3) * 1e3, math.pi / (2 * s_ ** 2) * math.sqrt(E_LAM * t * t / (12 * r37.RHO_LAM))))
        s5 = (0.05 * c['gap'] * 32 * E_LAM * t ** 3 / (5 * p)) ** 0.25
        t_cf = (5 * p * s5 ** 4 / (32 * r37.E_CF * 0.05 * c['gap'])) ** (1 / 3.0)
        Wo = size_row(c)['Wo']
        struct[key] = dict(t=t, s5=s5, t_cf=t_cf, deck_cf=t_cf * r37.RHO_CF * Wo)
        log('   %-22s %7.0f %8.3f | %30s | %30s | %14.2f %16.0f' % (B_NAMES[key], t * 1e3, p / 1e6, cells[0], cells[1], s5, t_cf * r37.RHO_CF * Wo))
    log('   The last column is what the rail saves: a deck plate of Chapter 12\'s carbon fibre that would span the same webs with the same sag, under the same %.0f m of track.  It is the rail\'s' % size_row(bearing('W35_20_70'))['Wo'])
    log('   whole worth as structure, and it is small beside the rail.  Yield of electrical steel sheet is about 350 to 450 MPa [handbook order of size], so webs every 1.2 m are at the limit of')
    log('   stress and webs every 0.6 m are not.  The pull lasts %.1f ms and comes up over 0.7 ms; a strip whose first frequency is far above 1 / (2 x 4.1 ms) = 120 Hz sees it as a steady load.' % (L_REF / 30e3 * 1e3))
    log('   What the deck under the mass driver has to be in any case: webs under the rail at that spacing, standing on the ties that carry the pull into the casing (%.0f kN on each meter of ring,' % (ref['W35_20_70']['Wo'] * bearing('W35_20_70')['p_req'] / 1e3))
    log('   10 kg/m of CNT or 185 kg/m of carbon fibre for ties 10 m long, round 37 Part E), and flat to what Part D asks.  As mass, all of the rail counts: the casing\'s kick goes with one over its mass.')
    out['struct'] = struct

    # ---- 4. fewer, wider tracks against more, narrower ones -------------------------------------------------------------
    log('')
    log('4. Fewer, wider tracks against more, narrower ones (FORMULA X2).  An odd number of tracks; the center track gripped from both faces, the hooked magnets on at most 0.9 of its width.')
    log('   "Center alone" is the heaviest craft that the center track launches by itself, the craft on %.0f m.  A track cannot be narrower than one pole pair (%.0f mm at a 20 mm gap, %.0f mm at 10 mm).' % (
        L_REF, 2 * bearing('W35_20_70')['pitch'] * 1e3, 2 * bearing('W35_10_70')['pitch'] * 1e3))
    global W_TRACK, WI_MAX
    keepW, keepI = W_TRACK, WI_MAX
    trk = {}
    for key in ('W35_20_70', 'W35_10_70'):
        c = bearing(key); need = size_row(c)['Wo']
        log('   --- %s: %.2f m of track is needed for the 5,000 t craft at 30 km/s ---' % (B_NAMES[key], need))
        log('   %-8s %7s %9s %9s | %12s %12s %12s %12s' % ('track', 'tracks', 'rail', 'unused', 'center alone', 'center alone', 'center alone', 'center and'))
        log('   %-8s %7s %9s %9s | %12s %12s %12s %12s' % ('width m', '', 'kg/m', 'rail kg/m', '10.5 km/s, t', '15.8 km/s, t', '30 km/s, t', 'a pair, 30, t'))
        for w in (0.36, 0.72, 1.0, 1.44, 2.0, 3.0):
            W_TRACK, WI_MAX = w, 0.9 * w
            n = odd_tracks(need)
            per = w * c['rail'] * (1 + RAIL_FIX)
            caps_ = [heaviest(c, w, L_REF, v)['craft'] for v in (10.5e3, 15.8e3, 30e3)] + [heaviest(c, 3 * w, L_REF, 30e3)['craft']]
            trk['%s|%.2f' % (key, w)] = dict(n=n, rail=n * per, caps=caps_)
            log('   %-8.2f %7d %9.0f %9.0f | %12.0f %12.0f %12.0f %12.0f' % (w, n, n * per, n * per - need * c['rail'] * (1 + RAIL_FIX), *[max(x, 0) / 1e3 for x in caps_]))
    W_TRACK, WI_MAX = keepW, keepI
    out['tracks'] = trk

    # ---- 5. what else the sizing points to ----------------------------------------------------------------------------
    log('')
    log('5. What else the sizing points to (FORMULA, the carried magnet at a 20 mm gap and 70 K, the craft on %.0f m, one wide track: %.0f kg/m).' % (L_REF, ref['W35_20_70']['rail']))
    c = bearing('W35_20_70'); base = ref['W35_20_70']['rail']
    lev = []
    lev.append(('the craft resting on 200 m', size_row(c, 200.0)['rail']))
    lev.append(('the craft resting on 300 m', size_row(c, 300.0)['rail']))
    lev.append(('the gap 15 mm', size_row(bearing('W35_15_70'))['rail']))
    lev.append(('the gap 10 mm', size_row(bearing('W35_10_70'))['rail']))
    dpm = r37.pick(fd37('W35'), 0.020, r37._theva(70), field='mean')
    lev.append(('the tape rated at the mean field of its slot', size_row(dpm)['rail']))
    c_rate = dict(c, p_req=c['p_rate'])
    lev.append(('no margin: the rail loaded to the bearing\'s rating', size_row(c_rate)['rail']))
    keep = r37.STRUCT
    for v in (25e3, 20e3):
        aV = a_net(v)
        Wo = r37.widths(c, M_SC / L_REF, aV, a0, m_sled=M_SLED_REST)[0]
        lev.append(('the release at %.0f km/s over the casing (%.1f g)' % (v / 1e3, aV / G0), Wo * c['rail'] * (1 + RAIL_FIX)))
    for m in (3000e3, 2000e3, 1000e3):
        Wo = r37.widths(c, m / L_REF, aR, a0, m_sled=M_SLED_REST)[0]
        lev.append(('a craft of %.0f t on the same %.0f m' % (m / 1e3, L_REF), Wo * c['rail'] * (1 + RAIL_FIX)))
    c_light = dict(c, mag=c['mag'] * 0.5)
    lev.append(('magnets half as heavy, if that could be had', size_row(c_light)['rail']))
    for nme in ('S15', 'N10'):
        dp = pick40(rec_of(nme), 0.020, t70)
        if dp:
            s = size_row(dp)
            lev.append(('round 37\'s family %s (a thinner rail), %.1f m wide' % (nme, s['Wo']), s['rail']))
    for name, rail in lev:
        log('   %-60s %7.0f kg/m   %.2f of the reference' % (name, rail, rail / base))
    out['levers'] = lev
    jsave(out, 'partC.json')
    log.close()


PARTS.update(C=part_c)


# ----------------------------------------------------------------------------------------------------------------------
# PART D: the control of the gap at 30 km/s
# ----------------------------------------------------------------------------------------------------------------------
U_SLED = 30e3
RHO_CU = 1.72e-8         # ohm m, copper at room temperature
J_CU = 5e6               # A/m2, the copper of the steering winding at its rating [ASSUMED, as round 37]
PITCH_G = 9.0            # the carried magnet's pole pitch in gaps (pole 5, slot 4)
MODULE = 2.0             # m, the length of one magnet unit along the track: the gap it sees is the mean over this length [ASSUMED]


def gap_table():
    """The nine field runs of the carried magnet (W35) as tables against the gap (in units of the design gap) and the
    current: the pull, the mean field that reaches the rail, the field at the pole faces and the winding's flux linkage."""
    T = {}
    for gf in D_GAPS:
        tag = 'fd_W35%s_R40.json' % ('' if gf == 1.0 else '_gap%04d' % round(gf * 1000))
        if not os.path.exists(os.path.join(LOGS, tag)):
            continue
        r = jload(tag)['rows']
        lv = np.array([q['level'] for q in r])
        T[gf] = dict(level=lv, p=np.array([q['p'] for q in r]), Bt=np.array([q['B_track'] for q in r]), Bp=np.array([q['B_pole'] for q in r]),
                     lam=np.array([2 * q['W_mag'] / q['level'] for q in r]), Bw=np.array([math.hypot(q['Bx_wm'], q['By_wm']) for q in r]))
    return T


class GapModel:
    """What the field runs say about one magnet near its working point (SIM tables, read by interpolation; FORMULA X5).
    b is the flux that reaches the rail over its value at the working point; gf is the gap over the design gap."""

    def __init__(self, level0=LEVEL0):
        T = self.T = gap_table()
        self.gfs = np.array(sorted(T))
        t1 = T[1.0]
        f1 = lambda k: float(np.interp(level0, t1['level'], t1[k]))
        self.level0, self.p0, self.Bt0, self.Bp0, self.lam0, self.Bw0 = level0, f1('p'), f1('Bt'), f1('Bp'), f1('lam'), f1('Bw')
        # the three ways a magnet can be left to itself, at each gap
        self.cur = np.array([np.interp(level0, T[g]['level'], T[g]['p']) for g in self.gfs]) / self.p0            # the current held
        lev_l = [float(np.interp(self.lam0, T[g]['lam'], T[g]['level'])) for g in self.gfs]                         # the winding's flux held
        self.flx = np.array([np.interp(l, T[g]['level'], T[g]['p']) for l, g in zip(lev_l, self.gfs)]) / self.p0
        self.flx_b = np.array([np.interp(l, T[g]['level'], T[g]['Bt']) for l, g in zip(lev_l, self.gfs)]) / self.Bt0
        self.flx_I = np.array(lev_l) / level0
        # the pull against the gap and the flux at the rail: p(gf, b) / p0 on a regular grid
        self.bb = np.arange(0.55, 1.3001, 0.01); self.gg = np.arange(0.5, 2.0001, 0.0125)
        rows = np.array([[np.interp(b * self.Bt0, T[g]['Bt'], T[g]['p'], left=np.nan, right=np.nan) for b in self.bb] for g in self.gfs]) / self.p0
        for i in range(rows.shape[0]):          # outside a run's own range: the square law from its nearest point
            ok = ~np.isnan(rows[i]); j0, j1 = np.where(ok)[0][[0, -1]]
            rows[i, :j0] = rows[i, j0] * (self.bb[:j0] / self.bb[j0]) ** 2
            rows[i, j1 + 1:] = rows[i, j1] * (self.bb[j1 + 1:] / self.bb[j1]) ** 2
        self.P = np.array([[np.interp(g, self.gfs, rows[:, j]) for j in range(len(self.bb))] for g in self.gg])
        i1 = int(round((1.0 - self.gg[0]) / 0.0125)); j1 = int(round((1.0 - self.bb[0]) / 0.01))
        self.k_I = -float(np.interp(1.125, self.gfs, self.cur) - np.interp(0.875, self.gfs, self.cur)) / 0.25
        self.k_lam = -float(np.interp(1.125, self.gfs, self.flx) - np.interp(0.875, self.gfs, self.flx)) / 0.25
        self.k_B = -float(self.P[i1 + 10, j1] - self.P[i1 - 10, j1]) / 0.25
        # the leak between the poles, from how the flux at the rail falls when the gap opens with the winding's flux held:
        # (b gf - 1) = -c_l (b - 1)
        cl = [(b * g - 1) / (1 - b) for g, b in zip(self.gfs, self.flx_b) if abs(g - 1) > 1e-6 and 0.7 <= g <= 1.3]
        self.c_l = float(np.mean(cl)); self.c_l_all = cl

    def pull(self, gf, b):
        """p / p0 by bilinear interpolation (arrays)."""
        x = np.clip((gf - self.gg[0]) / 0.0125, 0, len(self.gg) - 1.001); y = np.clip((b - self.bb[0]) / 0.01, 0, len(self.bb) - 1.001)
        i = x.astype(int); j = y.astype(int); fx = x - i; fy = y - j
        P = self.P
        return (P[i, j] * (1 - fx) * (1 - fy) + P[i + 1, j] * fx * (1 - fy) + P[i, j + 1] * (1 - fx) * fy + P[i + 1, j + 1] * fx * fy)

    def b_for(self, gf, F):
        """The flux at the rail that gives the pull F (over the working pull) at the gap gf: two steps of Newton on the table."""
        b = np.sqrt(np.clip(F, 0.05, 3.0))
        for _ in range(3):
            b = b * np.sqrt(np.clip(F, 0.05, 3.0) / np.maximum(self.pull(gf, b), 1e-3))
        return np.clip(b, self.bb[0], self.bb[-1])


def steer(gap, c, x_rate=0.10):
    """The steering winding of one bearing (FORMULA X6): a copper winding on each pole's tip, sized to make up the gap's
    ampere-turns over +- x_rate of the gap.  Per pole and per meter of track."""
    M = GapModel()
    F_ref = M.Bp0 * gap / MU0                              # the ampere-turns across the gap at the working point
    F_max = x_rate * F_ref
    A_cu = F_max / J_CU
    Rp = 2 * RHO_CU / A_cu                                 # ohm for each meter of track, one turn
    phi0 = M.Bt0 * PITCH_G * gap                           # Wb for each meter of track, one pole
    tau_c = phi0 / (Rp * F_ref)
    slot = 4.0 * 2.5 * gap * gap
    return dict(F_ref=F_ref, F_max=F_max, A_cu=A_cu, Rp=Rp, phi0=phi0, tau_c=tau_c, tau_LR=tau_c / (1 + M.c_l), cu_kg_m2=2 * A_cu * 8960 / (PITCH_G * gap),
                slot_share=2 * A_cu / slot, tape_share=c['fill'], x_rate=x_rate)


def growth(M, gap, a, kind, tau_c=None, mass_share=1.0, eta=0.0):
    """The rate at which a magnet left to itself runs away (1/s): the largest eigenvalue of the linearised motion.
    kind: 'current' (the winding's current held), 'flux' (the winding closed on itself), 'tip' (a shorted copper winding on
    the pole tips with the time constant tau_c), 'ideal' (the flux at the rail held exactly).  mass_share: the share of the
    carried mass that moves with the magnet (1 = the craft is tied rigidly to it)."""
    k = dict(current=M.k_I, flux=M.k_lam, ideal=M.k_B)
    w2 = a / gap / mass_share
    if kind != 'tip':
        return math.sqrt(max(k[kind], 0.0) * w2)
    tc = tau_c / (1.0 - eta)
    A = np.array([[0.0, 1.0, 0.0], [M.k_B * w2, 0.0, -2.0 * w2], [-1.0 / tc, 0.0, -(1 + M.c_l) / tc]])        # x, x', b - 1
    return float(np.max(np.linalg.eigvals(A).real))


F_SPRING = 4.0           # Hz, the spring of the control law at a 20 mm gap; it goes as one over the root of the gap
ETA_IR = 0.9             # the share of the steering winding's resistive voltage that its amplifier makes up from its own current, at once [ASSUMED]
TAU_TRIM = 0.5           # s, the time in which the main winding's supply takes a steady current off the steering winding [ASSUMED]
TRIM_RATE = 0.05         # 1/s, the fastest that supply changes the main winding's flux [ASSUMED]


def simulate(M, gap, st, rail, T, a=None, f_o=None, zeta=1.0, K_b=250.0, tau_d=1e-3, dt=2.5e-5, ctl_dt=1e-4, active=True, u_max=3.0,
             mass_share=1.0, f_tie=None, x0=0.0, ki=None, load_rate=0.0, eta=ETA_IR, trim=True):
    """A magnet (and what it carries) over a rail at 30 km/s, run in time (SIM; FORMULA X5 to X7 for the model).
    Everything is in units of the design gap.  rail(t) gives the rail's height under the magnet for each case (an array).
    The pull is read from the field runs' table.  The steering winding is driven by a voltage: db/dt = (u - f_s) / tau_c,
    f_s = (b gf - 1) + c_l (b - 1) - (1 + c_l) (s - 1) its ampere-turns over the gap's, held within +- x_rate; s is the
    main winding's flux over its working value, which its own supply trims slowly so that the steering winding carries no
    steady current.  The control: the commanded pull is F = 1 + (gap / a) (w_o^2 x + 2 zeta w_o v + ki I), x the gap error,
    v the magnet's own speed toward and away from the casing (from its accelerometer, not from the gap), I the integral of
    x; the flux wanted for that pull at the measured gap is b_c; the voltage is u = eta f_s + K_b tau_c (b_c - b): the
    amplifier makes up the share eta of the winding's resistive voltage from its own current at once, and steers the flux
    on measurements that are tau_d late, every ctl_dt.  f_o (Hz) is the spring; by default 4 Hz at a 20 mm gap and higher
    at a smaller gap as one over its root.  mass_share < 1 with f_tie (Hz): the craft hangs on a tie of that frequency
    and only mass_share of the mass moves with the magnet.  load_rate: the load grows by this share a second."""
    a = a_net(U_SLED) if a is None else a
    r0 = rail(0.0)
    n = r0.size
    gap = np.asarray(gap, float) * np.ones(n)
    w_o = 2 * math.pi * (F_SPRING * np.sqrt(0.020 / gap) if f_o is None else f_o)
    ki = (w_o ** 3 / 20.0) if ki is None else ki
    s = np.ones(n)
    z = np.full(n, x0) + r0; vz = np.zeros(n); b = np.ones(n)
    zc = z.copy(); vc = np.zeros(n)
    two = f_tie is not None
    mass_share = np.asarray(mass_share, float) * np.ones(n)
    wt2 = (2 * math.pi * f_tie) ** 2 if two else 0.0; ct = 2 * 0.05 * math.sqrt(wt2) if two else 0.0
    nd = max(1, int(round(tau_d / dt))); hist = [None] * nd; hp = 0
    nc = max(1, int(round(ctl_dt / dt)))
    u = np.zeros(n); I = np.zeros(n); u_fb = np.zeros(n)
    c_l, tau_c, f_max = M.c_l, np.asarray(st['tau_c'], float) * np.ones(n), st['x_rate']
    mx = dict(x=np.zeros(n), F=np.zeros(n), fs=np.zeros(n), u=np.zeros(n), pw=np.zeros(n), db=np.zeros(n))
    s_fs2 = np.zeros(n); s_F = np.zeros(n); s_n = 0
    steps = int(round(T / dt)); t_meas = 0.4 * T
    for k in range(steps):
        t = k * dt
        r = rail(t)
        load = 1.0 + load_rate * t
        gf = 1.0 + z - r
        F = M.pull(gf, b)
        fs = (b * gf - 1.0) + c_l * (b - 1.0) - (1 + c_l) * (s - 1.0)
        # control, on late measurements
        if k % nc == 0:
            old = hist[hp]
            if old is not None and active:
                gm, bm, vm = old
                I = I + (gm - 1.0) * nc * dt
                Fc = 1.0 + (gap / a) * (w_o ** 2 * (gm - 1.0) + 2 * zeta * w_o * vm + ki * I)
                bc = M.b_for(gm, np.clip(Fc, 0.5, 1.5))
                u_fb = K_b * tau_c * (bc - bm)
        hist[hp] = (gf.copy(), b.copy(), vz.copy()); hp = (hp + 1) % nd
        # the winding
        u = np.clip(eta * fs + u_fb, -u_max, u_max) if active else np.zeros(n)
        db = (u - fs) / tau_c
        b = b + db * dt
        if trim and active:
            s = s + np.clip(fs / ((1 + c_l) * TAU_TRIM), -TRIM_RATE, TRIM_RATE) * dt
        fs_new = (b * gf - 1.0) + c_l * (b - 1.0) - (1 + c_l) * (s - 1.0)
        over = np.abs(fs_new) > f_max
        if over.any():                                    # the winding at its rating: the flux is what that current gives
            b = np.where(over, (1.0 + c_l + (1 + c_l) * (s - 1.0) + np.sign(fs_new) * f_max) / (gf + c_l), b)
        # the masses (the nominal circle is the frame; a is outward)
        if two:
            tie = wt2 * (zc - z) + ct * (vc - vz)                                   # per unit of the craft's mass, over the gap
            vz = vz + ((a / gap) * (load - F / mass_share) + (1 - mass_share) / mass_share * (tie + load * a / gap)) * dt
            vc = vc + (-tie) * dt
            z = z + vz * dt; zc = zc + vc * dt
        else:
            vz = vz + (a / gap) * (load - F) * dt
            z = z + vz * dt
        if t >= t_meas:
            mx['x'] = np.maximum(mx['x'], np.abs(gf - 1.0)); mx['F'] = np.maximum(mx['F'], np.abs(F - load)); mx['fs'] = np.maximum(mx['fs'], np.abs(fs))
            mx['u'] = np.maximum(mx['u'], np.abs(u)); mx['pw'] = np.maximum(mx['pw'], np.abs((fs + tau_c * db) * fs)); mx['db'] = np.maximum(mx['db'], np.abs(b - 1.0))
            s_fs2 += fs * fs; s_F += np.abs(F - load); s_n += 1
        if k % 2000 == 0 and (np.abs(gf - 1.0) > 0.45).all():
            break
    lost = (np.abs(1.0 + z - rail(steps * dt) - 1.0) > 0.4) | (mx['x'] > 0.45) | ~np.isfinite(z)
    return dict(x=mx['x'], F=mx['F'], fs=mx['fs'], u=mx['u'], pw=mx['pw'], db=mx['db'], fs_rms=np.sqrt(s_fs2 / max(s_n, 1)), F_mean=s_F / max(s_n, 1), lost=lost, s=s, f_max=f_max)


WAVES = (10.0, 30.0, 100.0, 300.0, 1e3, 3e3, 5e3, 7e3, 1e4, 2e4, 3e4, 1e5)


def waves(A, W):
    """Rail waves of amplitude A (gaps) and wavelength W (m) under a magnet unit MODULE long at 30 km/s, brought in smoothly."""
    A = np.asarray(A, float); W = np.asarray(W, float)
    om = 2 * math.pi * U_SLED / W
    Aeff = A * np.abs(np.sinc(MODULE / W))
    return lambda t: Aeff * np.sin(om * t) * np.minimum(1.0, (om * t / (4 * math.pi)) ** 2)


def step_rail(h, t0=0.05):
    h = np.asarray(h, float)
    return lambda t: h * np.clip((t - t0) * U_SLED / MODULE, 0.0, 1.0)


def part_d():
    log = Log('partD_gap_control.txt')
    M = GapModel()
    a = a_net(U_SLED)
    log('Part D.  The control of the gap at 30 km/s and %.1f g.' % (a / G0))
    log('')
    log('0. What the magnet does when the gap changes (SIM: the carried magnet W35 over a rail at nine gaps and seven currents, runs/round40_logs/fd_W35*_R40.json).')
    log('   At the working point (%.2f MA on a pole for each meter of gap): pull %.3f MPa, %.2f T at the pole faces, %.2f T as a mean over the track at the rail.' % (M.level0 / 1e6, M.p0 / 1e6, M.Bp0, M.Bt0))
    log('   The pull over the working pull, three ways of leaving the magnet to itself, and what the pull does when the flux that reaches the rail is held:')
    log('   %-10s %14s %16s %16s %18s %16s' % ('gap over', 'current held', 'winding\'s flux', 'its current', 'flux at the rail', 'flux at the rail'))
    log('   %-10s %14s %16s %16s %18s %16s' % ('design gap', '', 'held', 'then', 'then', 'held: the pull'))
    for i, g in enumerate(M.gfs):
        log('   %-10.3f %14.3f %16.3f %16.3f %18.3f %16.3f' % (g, M.cur[i], M.flx[i], M.flx_I[i], M.flx_b[i], float(M.pull(np.array([g]), np.array([1.0]))[0])))
    log('   Change of pull for a 1 %% change of gap at the working point: %.2f %% with the current held, %.2f %% with the winding\'s flux held (round 37: 0.74 and 0.43), %.3f %% with the flux at the rail held.' % (M.k_I, M.k_lam, M.k_B))
    log('   So a pull that depends on the flux at the rail alone hardly depends on the gap.  That is what the control is built on.')
    log('   The leak between the poles, from the third and fifth columns: c_l = %.2f (values at each gap: %s).' % (M.c_l, ' '.join('%.2f' % x for x in M.c_l_all)))
    log('')
    log('1. The design (FORMULA X5 to X7).')
    log('   ON THE SLED, on each pole of each magnet under the spacecraft: a copper winding around the pole\'s tip, next to the gap, fed by its own amplifier.  The superconducting winding')
    log('   in the slot stays closed on itself and is not steered.  A winding that is fed with a voltage holds the flux through it; its current follows the gap by itself, at once, with no')
    log('   sensor in the loop.  When the gap opens by x, the flux at the rail stays as it was and the tip winding\'s current rises by the gap\'s ampere-turns, B x / mu0.  The pull stays as it was.')
    log('   The amplifier has to make up what the winding\'s resistance loses and to change the pull when the control asks for it.')
    log('   The amplifier makes up nine tenths of the winding\'s resistive voltage from its own measured current, at once [ASSUMED share]; without that the copper loses the flux in 14 to 28 ms.')
    log('   The main winding\'s own supply takes any steady current off the tip winding in about half a second, changing the main flux by no more than 5 %% a second [ASSUMED].')
    log('   SENSORS, on each magnet unit: the gap, the flux at the pole face, and an accelerometer.  All taken as %.0f ms late, the control acting every 0.1 ms.' % 1.0)
    log('   THE LAW: pull wanted = the load, plus a spring on the gap error at %.0f Hz (20 mm gap; 4.6 Hz at 15 mm, 5.7 Hz at 10 mm), plus a damper on the magnet\'s own motion (from the accelerometer, so that the rail\'s waves are not' % F_SPRING)
    log('   fed back as damping), plus a slow integral.  The flux wanted for that pull at the measured gap comes from the field runs\' table.  The voltage is what holds that flux, with a gain of 250 /s.')
    log('   So the magnet follows the rail only below about %.0f Hz, which is waves longer than %.1f km at 30 km/s, and rides straight through everything shorter.' % (F_SPRING, U_SLED / F_SPRING / 1e3))
    log('   The spring cannot be much softer: it has to be stiffer than what is left of the magnet\'s own pull toward the rail, which asks for at least %.1f Hz at 20 mm and %.1f Hz at 10 mm.' % (
        math.sqrt((M.k_B + 0.012) * a / 0.020) / (2 * math.pi), math.sqrt((M.k_B + 0.012) * a / 0.010) / (2 * math.pi)))
    log('')
    log('   The steering winding sized for +- one tenth of the gap, copper at %.0f A/mm2 [ASSUMED]:' % (J_CU / 1e6))
    log('   %-18s %10s %10s %9s %10s %11s %11s %12s %10s' % ('bearing', 'gap\'s', 'winding', 'copper', 'copper', 'of the slot', 'tape, of', 'holds flux', 'one turn'))
    log('   %-18s %10s %10s %9s %10s %11s %11s %12s %10s' % ('', 'amp-turns', 'rating', 'a pole', 'kg/m2', '(two sides)', 'the slot', 'for, ms', 'micro-ohm/m'))
    sts = {}
    for key in ('W35_20_70', 'W35_15_70', 'W35_10_70'):
        c = bearing(key); st = steer(c['gap'], c); sts[key] = st
        log('   %-18s %10.0f %10.0f %6.0f mm2 %10.1f %11.2f %11.2f %12.0f %10.1f' % (B_NAMES[key], st['F_ref'], st['F_max'], st['A_cu'] * 1e6, st['cu_kg_m2'], st['slot_share'], st['tape_share'], st['tau_LR'] * 1e3, st['Rp'] * 1e6))
    log('   "Holds flux for" is the time constant of that winding shorted on itself.  The copper for 1 mm of rail wave is the same at every gap: %.0f mm2 on a pole at %.0f A/mm2.' % (M.Bp0 * 1e-3 / MU0 / J_CU * 1e6, J_CU / 1e6))
    log('')
    log('2. How fast a magnet left to itself runs away at 12.6 g (the time in which the gap error grows by e; FORMULA X5 on the SIM figures above).')
    log('   "Craft tied rigidly" has all of the carried mass move with the magnet.  "Magnets alone" has the craft on a soft tie, so that only the magnets\' own %.0f %% of the mass moves.' % (100 * 0.157))
    log('   %-18s | %-60s | %-60s' % ('', 'craft tied rigidly, ms', 'magnets alone, ms'))
    hd = ('current', 'winding\'s', 'tip winding', 'tip winding,', 'flux at the')
    h2 = ('held', 'flux held', 'shorted', '90 % made up', 'rail held')
    log('   %-18s | %10s %10s %12s %13s %11s | %10s %10s %12s %13s %11s' % (('bearing',) + hd + hd))
    log('   %-18s | %10s %10s %12s %13s %11s | %10s %10s %12s %13s %11s' % (('',) + h2 + h2))
    efold = {}
    for key in ('W35_20_70', 'W35_15_70', 'W35_10_70'):
        c = bearing(key); st = sts[key]
        s_ = size_row(c)
        share = s_['m_zone'] / (M_SC / L_REF + M_SLED_REST + s_['m_zone'])
        row = []
        for ms in (1.0, share):
            row += [1e3 / growth(M, c['gap'], a, 'current', mass_share=ms), 1e3 / growth(M, c['gap'], a, 'flux', mass_share=ms), 1e3 / growth(M, c['gap'], a, 'tip', tau_c=st['tau_c'], mass_share=ms),
                    1e3 / growth(M, c['gap'], a, 'tip', tau_c=st['tau_c'], mass_share=ms, eta=ETA_IR), 1e3 / growth(M, c['gap'], a, 'ideal', mass_share=ms)]
        efold[key] = dict(row=row, share=share)
        log('   %-18s | %10.1f %10.1f %12.0f %13.0f %11.0f | %10.1f %10.1f %12.0f %13.0f %11.0f' % (B_NAMES[key], *row))
    log('   A shorted tip winding by itself gains little, because its copper loses the flux in 14 to 28 ms.  With the amplifier making up nine tenths of the copper\'s resistive voltage')
    log('   from the winding\'s own current, the flux is held ten times as long, and the runaway is three to four times slower than round 37 had it.')
    log('')
    KEYS = ('W35_20_70', 'W35_15_70', 'W35_10_70')
    gaps = np.array([bearing(k)['gap'] for k in KEYS]); taus = np.array([sts[k]['tau_c'] for k in KEYS])
    shares = np.array([efold[k]['share'] for k in KEYS])
    W = np.array(WAVES); nW = len(W)

    def run(tag, rail_of, n_each, T, **kw):
        """One run of all three bearings together, n_each cases for each; kept in runs/round40_logs/sim_<tag>.json."""
        pth = os.path.join(LOGS, 'sim_%s.json' % tag)
        if os.path.exists(pth):
            return {k: np.array(v) for k, v in json.load(open(pth)).items()}
        if 'mass_share' in kw:
            kw['mass_share'] = np.repeat(shares, n_each)
        r = simulate(M, np.repeat(gaps, n_each), dict(tau_c=np.repeat(taus, n_each), x_rate=0.10), rail_of, T, **kw)
        r = {k: np.asarray(v).tolist() for k, v in r.items() if k != 'f_max'}
        json.dump(r, open(pth, 'w'))
        return {k: np.array(v) for k, v in r.items()}

    log('3. Runs in time (SIM).  One magnet unit, %.0f m long, at 30 km/s and %.1f g, the craft tied rigidly, over a rail with waves.  Amplitude 5 %% of the gap; the results scale with it' % (MODULE, a / G0))
    log('   while the winding is inside its rating.  Given for each wavelength: the gap\'s swing over the wave\'s amplitude, the pull\'s swing (%% of the load) for each %% of gap in the wave,')
    log('   the steering winding\'s current over its rating, and the amplifier\'s peak power on each m2 of track.')
    T_w = max(8.0, 3 * W.max() / U_SLED)
    A5 = np.full(3 * nW, 0.05); W3 = np.tile(W, 3)
    r = run('waves5', waves(A5, W3), nW, T_w)
    res = {}
    for q, key in enumerate(KEYS):
        st = sts[key]; gap = gaps[q]; sl = slice(q * nW, (q + 1) * nW)
        pw = r['pw'][sl] * st['Rp'] * st['F_ref'] ** 2 / (PITCH_G * gap)
        res[key] = dict(x=(r['x'][sl] / 0.05).tolist(), F=(r['F'][sl] / 0.05).tolist(), fs=(r['fs'][sl] / 0.10).tolist(), pw=pw.tolist(), lost=r['lost'][sl].tolist())
        log('')
        log('   --- %s ---' % B_NAMES[key])
        log('   %-12s %10s %12s %14s %14s %14s %12s' % ('wavelength', 'passes at', 'wave', 'gap swing /', 'pull swing,', 'winding at', 'peak power'))
        log('   %-12s %10s %12s %14s %14s %14s %12s' % ('', 'Hz', 'mm', 'wave', '% per % of gap', 'x its rating', 'kW/m2'))
        for i, w in enumerate(W):
            log('   %-12s %10.2f %12.2f %14.2f %14.3f %14.2f %12.2f%s' % (('%.0f m' % w) if w < 1e3 else ('%.0f km' % (w / 1e3)), U_SLED / w, 0.05 * gap * 1e3, res[key]['x'][i], res[key]['F'][i], res[key]['fs'][i], pw[i] / 1e3,
                                                                       '   NOT HELD' if res[key]['lost'][i] else ''))
    log('')
    log('4. What that asks of the rail and of the casing.  Three limits: the gap may swing by a quarter of itself, the pull by a tenth of the load, and the steering winding stays inside its rating')
    log('   (a tenth of the gap).  The largest wave amplitude that keeps all three, from the runs above, and a run at that amplitude to check it (SIM):')
    lim = lambda rr, i: (0.25 / max(rr['x'][i], 1e-9), 0.10 / max(rr['F'][i], 1e-9), 0.095 / max(rr['fs'][i] * 0.10 / 0.05, 1e-9))
    A_ok = np.array([min(lim(res[key], i)) for key in KEYS for i in range(nW)])
    r = run('waves_at_limit', waves(np.minimum(A_ok, 0.5 * U_SLED / W3), W3), nW, T_w)
    mask = {}
    for q, key in enumerate(KEYS):
        gap = gaps[q]; sl = slice(q * nW, (q + 1) * nW)
        mask[key] = dict(A_mm=(A_ok[sl] * gap * 1e3).tolist(), x=r['x'][sl].tolist(), F=r['F'][sl].tolist(), fs=(r['fs'][sl] / 0.10).tolist(), lost=r['lost'][sl].tolist(),
                         by=[('gap', 'pull', 'winding')[int(np.argmin(lim(res[key], i)))] for i in range(nW)])
        log('')
        log('   --- %s ---' % B_NAMES[key])
        log('   %-12s %14s %12s | %12s %12s %14s' % ('wavelength', 'amplitude', 'limit that', 'gap swing', 'pull swing', 'winding at'))
        log('   %-12s %14s %12s | %12s %12s %14s' % ('', 'allowed', 'sets it', '% of gap', '% of load', 'x its rating'))
        for i, w in enumerate(W):
            am = mask[key]['A_mm'][i]
            log('   %-12s %14s %12s | %12.1f %12.1f %14.2f%s' % (('%.0f m' % w) if w < 1e3 else ('%.0f km' % (w / 1e3)), ('%.2f mm' % am) if am < 1000 else ('%.2f m' % (am / 1e3)), mask[key]['by'][i],
                                                              100 * mask[key]['x'][i], 100 * mask[key]['F'][i], mask[key]['fs'][i], '   NOT HELD' if mask[key]['lost'][i] else ''))
    log('   For waves of 100 km and more the amplitude is in meters: the magnets follow them, and what limits is the pull that following takes, A (2 pi u / W)^2 against the load.')
    log('')
    log('5. Joints.  A step in the rail\'s height under a magnet unit %.0f m long (it passes in %.0f microseconds) (SIM).  Largest swing of the gap and of the pull afterward:' % (MODULE, MODULE / U_SLED * 1e6))
    hs = np.array([0.01, 0.02, 0.05, 0.08, 0.10, 0.15]); nh = len(hs)
    r = run('joints', step_rail(np.tile(hs, 3), t0=1.3), nh, 3.0)
    joints = {}
    log('   %-18s %s' % ('step, % of gap', ''.join('%26s' % ('%.0f' % (100 * h)) for h in hs)))
    for q, key in enumerate(KEYS):
        sl = slice(q * nh, (q + 1) * nh)
        joints[key] = dict(x=r['x'][sl].tolist(), F=r['F'][sl].tolist(), fs=(r['fs'][sl] / 0.10).tolist(), lost=r['lost'][sl].tolist())
        log('   %-18s %s' % (B_NAMES[key], ''.join('%26s' % ('%.2f mm: %s' % (h * gaps[q] * 1e3, 'NOT HELD' if r['lost'][sl][i] else 'gap %.0f %%, pull %.1f %%' % (100 * r['x'][sl][i], 100 * r['F'][sl][i]))) for i, h in enumerate(hs))))
    log('   A step inside the winding\'s rating (a tenth of the gap) is taken by the winding with the pull hardly changed, and the magnet then settles onto the new height in about a quarter of a second.')
    log('   A step of the rating or more is NOT HELD with THIS winding: at its rating the winding can no longer hold the flux, the pull then changes with the gap as it does for a magnet left to itself,')
    log('   and the 4 Hz spring is far too soft to catch that.  So the rating of the winding has to cover everything that moves the gap, added up.')
    log('')
    log('6. The margin (SIM).  The same control over a rail with waves of 3 %% of the gap at 300 m and 2 %% at 8 km together and a step of 1 %%, with one thing made worse at a time.')
    log('   "NOT HELD" = the gap leaves 45 %% of itself with THIS arrangement.  The row "as designed" is the design; every other row is a test of it and not a design.')
    marg = {}
    def rail_mix(t):
        return waves(np.full(3, 0.03), np.full(3, 300.0))(t) + waves(np.full(3, 0.02), np.full(3, 8e3))(t) + step_rail(np.full(3, 0.01), t0=2.0)(t)
    tests = [('as designed (sensors 1 ms late)', 'd', {}), ('sensors 3 ms late', 'd3', dict(tau_d=3e-3)), ('sensors 10 ms late, the gain left at 250 /s', 'd10', dict(tau_d=10e-3)),
             ('sensors 10 ms late, the flux gain lowered to 25 /s', 'd10k', dict(tau_d=10e-3, K_b=25.0)), ('sensors 20 ms late, the gain 12 /s', 'd20k', dict(tau_d=20e-3, K_b=12.0)),
             ('sensors 40 ms late, the gain 6 /s', 'd40k', dict(tau_d=40e-3, K_b=6.0)), ('sensors 80 ms late, the gain 3 /s', 'd80k', dict(tau_d=80e-3, K_b=3.0)), ('the control acting every 5 ms', 'c5', dict(ctl_dt=5e-3)),
             ('the amplifier makes up half of the resistance', 'e50', dict(eta=0.5)), ('no make-up of the resistance', 'e0', dict(eta=0.0)),
             ('no make-up, sensors 10 ms late, the gain 25 /s', 'e0d10k', dict(eta=0.0, tau_d=10e-3, K_b=25.0)),
             ('the amplifier off, the winding shorted', 'off', dict(active=False)),
             ('the craft on a 20 Hz tie', 't20', dict(mass_share=1, f_tie=20.0)), ('the craft on a 5 Hz tie', 't5', dict(mass_share=1, f_tie=5.0)),
             ('the craft on a 5 Hz tie, sensors 10 ms late, gain 25 /s', 't5d10k', dict(mass_share=1, f_tie=5.0, tau_d=10e-3, K_b=25.0)),
             ('the craft on a 5 Hz tie, sensors 20 ms late, gain 12 /s', 't5d20k', dict(mass_share=1, f_tie=5.0, tau_d=20e-3, K_b=12.0)),
             ('the load rising by 1 % a second', 'lr', dict(load_rate=0.01)), ('the gap 8 % off at the start', 'x8', dict(x0=0.08)), ('the gap 20 % off at the start', 'x20', dict(x0=0.2)),
             ('the main winding not trimmed', 'nt', dict(trim=False))]
    log('   %-48s %s' % ('', ''.join('%30s' % B_NAMES[k] for k in KEYS)))
    log('   %-48s %s' % ('', ''.join('%30s' % 'gap % / pull % / winding' for k in range(3))))
    for name, tag, kw in tests:
        r = run('margin_' + tag, rail_mix, 1, 5.0, **kw)
        cells = []
        for q, key in enumerate(KEYS):
            marg['%s|%s' % (name, key)] = dict(x=float(r['x'][q]), F=float(r['F'][q]), fs=float(r['fs'][q] / 0.10), lost=bool(r['lost'][q]))
            cells.append('%30s' % ('NOT HELD' if r['lost'][q] else '%.1f / %.1f / %.2f' % (100 * r['x'][q], 100 * r['F'][q], r['fs'][q] / 0.10)))
        log('   %-48s %s' % (name, ''.join(cells)))
    log('   Gap and pull are the largest swings in the second half of the run; the winding is its largest current over its rating.')
    log('')
    log('7. The power and the heat of the steering, for the craft on %.0f m.' % L_REF)
    heat = {}
    log('   %-18s %10s %12s %14s %14s %16s %14s' % ('bearing', 'copper', 'heat at full', 'heat, waves of', 'in the last', 'warms the', 'amplifiers,'))
    log('   %-18s %10s %12s %14s %14s %16s %14s' % ('', 't', 'rating, MW', '5 % of gap, MW', '17.6 min, GJ', 'magnets by, K', 'peak, MW'))
    for key in KEYS:
        c = bearing(key); st = sts[key]; gap = c['gap']
        s_ = size_row(c); area = (s_['Wo'] + s_['Wi']) * (L_REF + 2 * L_TAPER)
        cu = st['cu_kg_m2'] * area
        P_full = RHO_CU * J_CU ** 2 * (2 * st['A_cu'] / (PITCH_G * gap)) * area
        P_5 = P_full * 0.5 * (0.05 / st['x_rate']) ** 2                                   # a sine of half the rating: half of a quarter
        E = P_5 * 17.6 * 60
        dT = E / (s_['m_zone'] * (L_REF + 2 * L_TAPER) * 450.0)
        P_amp = max(res[key]['pw']) * area
        heat[key] = dict(cu=cu, P_full=P_full, P_5=P_5, E=E, dT=dT, P_amp=P_amp, area=area)
        log('   %-18s %10.0f %12.2f %14.2f %14.2f %16.2f %14.1f' % (B_NAMES[key], cu / 1e3, P_full / 1e6, P_5 / 1e6, E / 1e9, dT, P_amp / 1e6))
    log('   "Full rating" is every winding at 5 A/mm2 all the time.  The copper is on the pole tips, outside the cryostats, so its heat goes into the iron and not into the nitrogen.')
    log('   The amplifiers\' peak is the largest product of voltage and current in the runs of item 3, over the whole area of magnets; most of it goes in and out and is not used up.')
    log('')
    log('   What reaches the cold.  The tape sees a changing field only when the flux is changed, which is when the control changes the pull.  Estimate (FORMULA X8, a strip in a field that')
    log('   swings across it): heat for each meter of tape and each cycle = tape width x critical current x field swing x g.  For the pull swinging by 1 %% (the flux by 0.5 %%) at 4 Hz for 17.6 min:')
    for key in KEYS:
        c = bearing(key); s_ = size_row(c)
        n_slots = (s_['Wo'] + s_['Wi']) / c['pitch']
        tape_m = c['n_tape'] * n_slots * (L_REF + 2 * L_TAPER)
        for swing in (0.01, 0.10):
            Ba = 0.5 * swing * M.Bw0
            Bc = MU0 * (c['Ic'] / 0.012) / math.pi
            xg = Ba / Bc
            gfun = (2 / xg) * math.log(math.cosh(xg)) - math.tanh(xg)
            Q = 0.012 * c['Ic'] * Ba * gfun
            P = Q * F_SPRING * tape_m
            E = P * 17.6 * 60
            heat[key]['n2_%d' % round(100 * swing)] = E / (2040 * 7.4 + 199e3)
            heat[key]['P_cold_%d' % round(100 * swing)] = P
            if swing == 0.01:
                log('   %-18s %.0f km of tape under the craft; field swing %.1f mT against a full-penetration field of %.1f mT; %.4f mJ a meter a cycle; %.2f kW; %.3f t of nitrogen.' % (
                    B_NAMES[key], tape_m / 1e3, Ba * 1e3, Bc * 1e3, Q * 1e3, P / 1e3, E / (2040 * 7.4 + 199e3) / 1e3))
            else:
                log('   %-18s the same with the pull swinging by 10 %%: %.1f mT, %.3f mJ a meter a cycle, %.1f kW, %.2f t of nitrogen.' % ('', Ba * 1e3, Q * 1e3, P / 1e3, E / (2040 * 7.4 + 199e3) / 1e3))
    log('   That is on top of the 1.3 t of a launch and the 0.2 t of round 37\'s cryostat leak.  The mean field in the slot is %.2f T (SIM).' % M.Bw0)
    log('')
    log('8. The casing\'s own movement under the spacecraft (FORMULA X1 and round 37 V9).  The craft pulls the rail outward while it passes, so the rail under the tail of the craft has moved')
    log('   by (pull on a meter / casing mass on a meter) x (time since the nose passed)^2 / 2.  This shape travels with the sled, so each magnet unit sees a steady height of its own.')
    log('   %-18s %-10s %14s %16s %16s' % ('bearing', 'rests on', 'pull, kN/m', 'rail at the tail', 'share of the gap'))
    plan = {}
    for key in KEYS:
        c = bearing(key)
        for Lc in (124.0, 200.0):
            s_ = sled_for(c, Lc)
            zt = 0.5 * s_['q_rel'] / 12000.0 * (Lc / U_SLED) ** 2
            plan['%s|%d' % (key, Lc)] = zt
            log('   %-18s %-10.0f %14.0f %13.1f mm %15.0f %%' % (B_NAMES[key], Lc, s_['q_rel'] / 1e3, zt * 1e3, 100 * zt / c['gap']))
    log('   A craft that is held rigidly to all of its magnets would have half of that as a gap error at each end, which is most or all of the steering winding\'s rating.')
    log('   So each magnet unit has to find its own height: the cradle between the craft and the magnets needs a few millimeters of slow travel, or is set to the planned slope beforehand.')
    log('   Behind the craft the casing goes on moving by plan to 17 to 22 mm (Part A); the bare sled\'s magnets follow that as a steady dip about 2 km long.')
    jsave(dict(k_I=M.k_I, k_lam=M.k_lam, k_B=M.k_B, c_l=M.c_l, steer=sts, efold=efold, waves=res, mask=mask, joints=joints, margin=marg, heat=heat, plan=plan), 'partD.json')
    log.close()


PARTS.update(D=part_d)


def main():
    want = [a for a in sys.argv[1:] if not a.startswith('-')] or [p for p in PARTS if p not in ('FD', 'FC', 'FA')]
    opt = {a.split('=')[0][2:]: a.split('=')[1] for a in sys.argv[1:] if a.startswith('--') and '=' in a}
    for p in want:
        if p == 'FC' and 'names' in opt:
            fields_c(opt['names'].split(','))
        elif p == 'FA' and 'half' in opt:
            fields_a(int(opt['half']))
        else:
            PARTS[p]()


if __name__ == '__main__':
    main()
