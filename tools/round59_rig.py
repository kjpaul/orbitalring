#!/usr/bin/env python3
"""
Round 59: a small LIM over a moving strip (a bench rig) by the four thrust models, as they stand.
Book: Orbital Ring Engineering, Volume I: Chapter 9 (a study of tests; the design is not changed and no model is said to be right).
Run: imported by tools/round59_parts.py; python tools/round59_rig.py prints the rig's checks

Brief: V1/claude/briefs/Claude_Code_instructions_round59_ring_lim_test_of_the_thrust_models_2026-12-19.md.
Report: docs/round59_ring_lim_test_of_the_thrust_models_2026-12.md.  Formulas: docs/round59_derivations_2026-12.md (T1 to T9).

Models 1, 2 and 3 are lim_physics.calc_thrust_model1/2/3, called with the rig's sizes; nothing in them is changed.  Model 4 is round 55's
field calculation (tools/lim_field_table.py through tools/round56_field.Field56), given the rig's strip and coils in place of the ring's:
the same code, a finer cut and shorter waves because the rig is small.  A rig is a dictionary (RIG below).
"""
import math
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT); sys.path.insert(0, os.path.join(ROOT, 'tools'))
import numpy as np
import lim_physics as phys
import round56_field as F56
from round49_plate import Sheets

MU0 = 4e-7 * math.pi
LOGS = os.path.join(ROOT, 'runs', 'round59_logs')
os.makedirs(LOGS, exist_ok=True)

# metals of a strip at 293 K: ohm m, its rise for each kelvin, kg/m3, J/kg K, yield MPa.  Sources: runs/round59_logs/lookup_round59.md
METALS = {
    'al6061': dict(rho=3.99e-8, alpha=0.0036, dens=2700.0, cp=896.0, yield_mpa=276.0, name='aluminum alloy 6061-T6'),
    'al1100': dict(rho=2.92e-8, alpha=0.0040, dens=2710.0, cp=904.0, yield_mpa=105.0, name='aluminum 1100-H14'),
    'copper': dict(rho=1.72e-8, alpha=0.0039, dens=8940.0, cp=385.0, yield_mpa=250.0, name='copper, half hard'),
    'brass': dict(rho=6.4e-8, alpha=0.0015, dens=8500.0, cp=380.0, yield_mpa=300.0, name='brass 70/30'),
    'ss304': dict(rho=72e-8, alpha=0.00106, dens=7910.0, cp=500.0, yield_mpa=215.0, name='stainless steel 304'),
    'ti6al4v': dict(rho=1.71e-6, alpha=0.00034, dens=4420.0, cp=526.0, yield_mpa=880.0, name='titanium alloy Ti-6Al-4V'),
}

# The bench rig as designed in Part D (the reasons are in the report).  All in SI.
RIG = dict(
    metal='al6061', w_strip=0.060, t_strip=0.010,       # the strip: width across, thickness
    pitch=0.5, poles=3,                                  # pole pitch and pole pitches in the LIM (3 coils to a pitch, each one pitch long)
    w_coil=0.100, band=0.020, turns=40,                  # the coil's middle turn is w_coil wide; its turns lie in a band `band` wide; turns of one coil
    gap=0.015,                                           # from the plane of the coils' middle to the strip's near face
    spread=0.0,                                          # m of track over which the ends of the turns are laid out (0: flat ends; pitch/3: spread)
    track=2 * math.pi * 1.0,                             # m of strip in a closed loop (the rim of a wheel 1 m in radius); None: a long straight strip
)


def rig(**over):
    r = dict(RIG); r.update(over)
    return r


def case_of(r):
    """the dictionary that round 55's field calculation takes (lim_config.field_case's keys), for a rig"""
    m = METALS[r['metal']] if isinstance(r['metal'], str) else r['metal']
    band = r['band']
    return dict(material=r['metal'] if isinstance(r['metal'], str) else 'given', rho_293K=float(m['rho']), w_plate=float(r['w_strip']), t_plate=float(r['t_strip']), tau_p=float(r['pitch']),
                pitch_count=float(r['poles']), lim_spacing=float(r['track'] or 0.0), gap=float(r['gap']), n_turns=int(r['turns']), sheet=float(band), w_coil=float(r['w_coil']), width_is='mean',
                w_mean_turn=float(r['w_coil']), end_spread=float(r['spread']), sites='own', v_slip_min=0.05, v_slip_max=400.0)


_SH = {}


def sheets_of(r, ny=40, nz=10):
    m = METALS[r['metal']] if isinstance(r['metal'], str) else r['metal']
    key = (r['w_strip'], r['t_strip'], ny, nz)
    if key not in _SH:
        _SH[key] = Sheets(r['w_strip'], r['t_strip'], 1.0, ny, nz, r['w_strip'] / 80.0, r['t_strip'] / 20.0)       # made for 1 ohm m; another resistivity is the same plate read at other speeds
    return _SH[key], float(m['rho'])


class Model4:
    """Round 55's field calculation for a rig.  The strip's sheets are solved once for a resistivity of 1 ohm m; site(v, vs, s) of the ring's code is then called
    with s = the strip's resistivity (docs/round49_derivations, V3: the same solution at other speeds), so that strips of other metals and temperatures cost nothing."""

    def __init__(self, r, ny=40, nz=10, n_b=8, nodes=240, kcut=None, lam=None):
        self.r = r; c = case_of(r)
        sh, self.rho = sheets_of(r, ny, nz)
        c1 = dict(c, rho_293K=1.0)
        kmax = kcut or 4.8 / r['gap']                                                             # the shortest wave kept is 1.3 gaps long (the ring's tables: 16 /m at a gap of 0.2 m, 3.2 / gap)
        if r['track']:
            c1['lim_spacing'] = float(r['track'])
            self.f = F56.Field56(c1, sh, n_b=n_b, nodes=nodes, phases=[0.0], kmax=kmax)          # a closed track: the strip comes round again
        else:
            c1['lim_spacing'] = 1.0
            self.f = F56.Field56(c1, sh, n_b=n_b, nodes=nodes, kmax=kmax, lam_own=lam or 12.0 * r['poles'] * r['pitch'])
        tau, V = sh.modes(math.pi / r['pitch'])
        cu = V.T @ F56.flux56(sh, math.pi / r['pitch'], self.f.a, r['gap']).mean(axis=1)
        self.T1 = float(tau[int(np.argmax(cu ** 2))])       # s for 1 ohm m: the time of the strip's current that answers most to the main wave
        self.Tslow1 = float(tau.max())

    def T(self, temp=293.0):
        """s: the time in which the strip's main current dies"""
        return self.T1 / self.rho_at(temp)

    def rho_at(self, temp=293.0):
        m = METALS[self.r['metal']] if isinstance(self.r['metal'], str) else self.r['metal']
        return m['rho'] * (1 + m['alpha'] * (temp - 293.0))

    def FH(self, v, vs, amps, temp=293.0):
        """thrust (N) and heat in the strip (W) of the LIM: strip at v, wave ahead by vs, `amps` peak in each coil"""
        f, h = self.f.site(float(v), float(vs), self.rho_at(temp))
        return f * amps * amps, h * amps * amps

    def field_mid(self, amps=1.0):
        """T: the travelling wave's size at the middle of the strip's near face for an endless row of coils (round 49, A4)"""
        return float(self.f.field_across(np.array([0.0]), self.r['gap'])[0]) * amps


def params123(r, temp=293.0):
    m = METALS[r['metal']] if isinstance(r['metal'], str) else r['metal']
    L = r['poles'] * r['pitch']
    return dict(n_turns=r['turns'], w_coil=r['w_coil'], gap=r['gap'], tau_p=r['pitch'], rho_293K=m['rho'], alpha=m['alpha'], material='x', v_slip_min=0.05, t_plate=r['t_strip'],
                l_active=L, a_lim=L * r['w_coil'], thrust_efficiency=1.0, plate_heat_factor=1.0)


def FH123(model, r, v, vs, amps, temp=293.0):
    """thrust and heat by model 1, 2 or 3 (lim_physics as it stands; their heat is thrust x slip speed)"""
    p = params123(r, temp); tp = r['pitch']
    f = phys.calc_thrust(vs / (2 * tp), (v + vs) / (2 * tp), amps, temp, p, model)
    return f, f * vs


def model1_time(r, temp=293.0):
    """s: L / R of model 1's loop of plate current under one pole (Z1 of round 58): mu0 d w ln(tau / w) / (pi rho), with the skin depth left out"""
    m = METALS[r['metal']] if isinstance(r['metal'], str) else r['metal']
    rho = m['rho'] * (1 + m['alpha'] * (temp - 293.0))
    return MU0 * r['t_strip'] * r['w_coil'] * math.log(r['pitch'] / r['w_coil']) / (math.pi * rho)


def best_slip(fun, v, lo=0.05, hi=400.0, n=400):
    """the slip of most thrust at the speed v, and the thrust there, by looking at n slips"""
    g = np.geomspace(lo, hi, n); F = np.array([fun(v, s) for s in g]); k = int(np.argmax(F))
    return float(g[k]), float(F[k])


if __name__ == '__main__':
    import time
    t0 = time.time()
    for lab, kw in (('as designed', {}), ('finer cut', dict()), ):
        m = Model4(rig(), ny=40 if lab == 'as designed' else 60, nz=10 if lab == 'as designed' else 12, n_b=8 if lab == 'as designed' else 16, nodes=240 if lab == 'as designed' else 400,
                   kcut=None if lab == 'as designed' else 7.0 / 0.015)
        print('%-12s plate time %.3f ms (slowest %.3f ms); model 1\'s %.2f ms; field at the strip for 1 A-turn x turns: %.4g mT at 100 A; %.0f s' % (lab, 1e3 * m.T(), 1e3 * m.Tslow1 / m.rho, 1e3 * model1_time(rig()), 1e3 * m.field_mid(100.0), time.time() - t0))
        for v in (0.0, 30.0, 100.0):
            print('   v %5.0f: ' % v + ' | '.join('slip %5.1f: %7.2f N %7.1f W' % ((s,) + m.FH(v, s, 100.0)) for s in (2.0, 7.0, 20.0, 50.0, 150.0)))
    r = rig()
    for mod in (1, 2, 3):
        print('model %d  v 30: ' % mod + ' | '.join('slip %5.1f: %7.2f N' % (s, FH123(mod, r, 30.0, s, 100.0)[0]) for s in (2.0, 7.0, 20.0, 50.0, 150.0)))
