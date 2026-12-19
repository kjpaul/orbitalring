#!/usr/bin/env python3
"""
Round 58, Part C: the losses in the tape's copper, silver and substrate at several hundred hertz (the tool counts only the tape's hysteresis).
Book: Orbital Ring Engineering, Volume I: Chapter 9 (Sections 9.5, 9.7, 9.9), Chapter 14 (Table 14.2).  A study; nothing is changed.
Run: python tools/round58_copper.py C1        the losses of sets A and B and of the book's coil (log runs/round58_logs/partC1_copper.txt)
     python tools/round58_copper.py C2        what they add to the cold and to the days (quick runs; R58_LONG=1 for long runs)
Environment: R58_NPROC, R58_LONG

Formulas: docs/round58_derivations_2026-12.md, Z4 to Z8.  The tape's layers: D:/AST/ORE/Superconductors/Theva_data/"ReBCO Wire Production at THEVA GSI workshop Smara Anis.pdf"
(slide 3) and "HITAT 2023 THEVA production.pdf" (slide 4).  The field at each tape is lim_hysteresis.py's (through tools/round56_tape.py): one side of a coil alone, the
turns flat and edge to edge.
"""
import json
import math
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT); sys.path.insert(0, os.path.join(ROOT, 'tools'))
import numpy as np
import lim_hysteresis as lh
import round56_lim as R
import round56_tape as tp
import round58_lim as Q
from round58_lim import Log, spec, row, SET_A, SET_B, BOOK_PLATE

MU0 = 4e-7 * math.pi
# The tape's layers.  Thickness: LOOKED UP in the folder (THEVA Pro-Line: Hastelloy C276 substrate 50 or 100 um, ISD-MgO about 3 um, MgO cap 0.4 um, GdBCO 3.5 um,
# silver contact layer about 1.5 um all round, copper all round 5 to 10 um; "total 70 um" with the 50 um substrate).  Taken: 50 um substrate, 1.5 um of silver and 10 um of
# copper on each face, which is 80 um with the layers between, the tool's own conductor thickness (lim_hysteresis.TAPE_T).
# Resistivity at 70 K: the pure metals' (CRC table: copper 0.0971 at 60 K and 0.215 at 80 K, silver 0.162 and 0.289, in 1e-8 ohm m; a straight line between), which is the
# high side for the loss; plated copper with a residual resistance ratio of 50 has 0.19e-8.  Hastelloy C276: 1.30e-6 at room temperature (datasheet), taken as 1.24e-6 [ASSUMED at 70 K].
LAYERS = (('copper', 2 * 10e-6, 10e-6, 0.156e-8), ('silver', 2 * 1.5e-6, 1.5e-6, 0.226e-8), ('substrate', 50e-6, 50e-6, 1.24e-6))      # name, total thickness, one slab's thickness, ohm m
RHO_CU_RRR50 = 0.156e-8 + 1.68e-8 / 50.0


def sheet_G(layers=LAYERS):
    """S: the layers' conductance as a sheet, sum of thickness / resistivity (each layer's share with it)"""
    g = {n: d / rho for n, d, _, rho in layers}
    return sum(g.values()), g


def slab_G3(layers=LAYERS):
    """sum of slab thickness^3 / resistivity over the slabs (the field along the face)"""
    return sum((d / ds) * ds ** 3 / rho for _, d, ds, rho in layers)


def shield(x):
    """Z5: the share of the unshielded eddy loss that is left when the superconductor keeps the field out of the middle of the tape; x = field through the face / (mu0 Ic / (pi w))"""
    th = np.linspace(0.0, math.pi, 721)
    b = 1.0 / np.cosh(np.outer(np.atleast_1d(x), (1 - np.cos(th)) / 2.0))
    g = 1 - 3 * b ** 2 + 2 * b ** 3
    return (2 / math.pi) * np.trapezoid(np.sin(th) ** 2 * g, th, axis=1)


class Winding:
    """the flat winding of N turns of L tapes w wide at 70 K: every tape's field for 1 A in the coil"""

    def __init__(self, N=165, L=2, w_mm=3, layers=LAYERS):
        self.N, self.L, self.w = N, L, w_mm / 1000.0
        own, Bn, Bt, n, bw, bh = lh.sample_fields('flat', N, L, self.w)
        self.bn = np.array([np.abs(Bn[own == k]).mean() for k in range(n)])          # T for 1 A, through the face
        self.bt = np.array([np.abs(Bt[own == k]).mean() for k in range(n)])          # along the face
        self.G, self.Gpart = sheet_G(layers); self.G3 = slab_G3(layers)
        self.W = tp.winding(N, L, w_mm, 70.0)

    def per_meter(self, I, f):
        """W for each meter of TURN (all L tapes of the N turns summed, divided by N) at coil current I and frequency f:
        eddy with the field through the face, unshielded (Z4) and shielded (Z5); eddy with the field along the face (Z6); the hysteresis (the tool's)"""
        tf = lh.tape_fields('flat', self.N, self.L, self.w, I)
        Ic = lh.ic_tape(tf['B'], tf['theta'], self.w)
        Bn, Bt = self.bn * I, self.bt * I
        pu = math.pi ** 2 * f * f * Bn ** 2 * self.w ** 3 * self.G / 6.0
        ps = pu * shield(Bn / (MU0 * Ic / (math.pi * self.w)))
        pp = math.pi ** 2 * f * f * Bt ** 2 * self.w * self.G3 / 6.0
        return dict(unshielded=float(pu.sum() / self.N), shielded=float(ps.sum() / self.N), along=float(pp.sum() / self.N), hyst=tp.q_loss(self.W, I) * f,
                    Bn_max=float(Bn.max()), Bn_rms=float(np.sqrt((Bn ** 2).mean())), Bt_max=float(Bt.max()), ic_min=float(Ic.min()))

    def cu(self, S):
        """W in a LIM for 1 A2 and 1 Hz2, unshielded, both field directions: what the runs take (round58_lim.spec(cu=...))"""
        l_turns = 2 * (S['w_coil'] + S['pitch']) * S['turns'] * 3 * S['pitch_count']
        one = (math.pi ** 2 * self.w ** 3 * self.G / 6.0 * (self.bn ** 2).sum() + math.pi ** 2 * self.w * self.G3 / 6.0 * (self.bt ** 2).sum()) / self.N
        return one * l_turns, l_turns


def path_of(r, quick=False):
    """time (days), coil current (A), supply frequency (Hz), plate speed of a run"""
    J = Q.result(r, quick)
    S = R.full(r['s']) if (r['s'] or r['model'] != 1) else R.full(dict(BOOK_PLATE, spread=0.0))
    z = np.load(os.path.join(J['folder'], 'series.npz'))
    t = z['data_time'].astype(float); V = z['data_voltage'].astype(float); vr = z['data_v_rel'].astype(float); vs = z['data_v_slip'].astype(float)
    f = (vr + vs) / (2 * S['pitch'])
    I = V / np.maximum(2 * math.pi * f * MU0 * S['turns'] ** 2 * S['pitch'], 1e-9)
    return S, J, t, I, f, vr, z


CASES = (('The book\'s coil, 100 m, by model 1', spec(None, model=1, cold300=True)),
         ('Set B, 12.5 m, by model 4', spec(SET_B)),
         ('Set A, 12.5 m, by model 4', spec(SET_A)),
         ('Set B, 12.5 m, by model 1', spec(SET_B, model=1, cold300=True)))
FIVE = (('Round 56\'s set D, 5 m, 100 turns, LIM 500 m, by model 4', spec(dict(pitch=5.0, lim_len=500.0, w_coil=2.5, t_plate=0.1, turns=100))),)


def losses(lab, r, log, quick=False, wind=None):
    S, J, t, I, f, vr, z = path_of(r, quick)
    wd = wind or Winding(S['turns'], S['layers'], S['tape'])
    l_turns = 2 * (S['w_coil'] + S['pitch']) * S['turns'] * 3 * S['pitch_count']
    idx = np.unique(np.concatenate([np.linspace(0, len(t) - 1, 400).astype(int), [len(t) - 1]]))
    rows = [dict(day=float(t[i]), I=float(I[i]), f=float(f[i]), v=float(vr[i]), **wd.per_meter(float(I[i]), float(f[i]))) for i in idx if I[i] > 1.0]
    for q in rows:
        for k in ('unshielded', 'shielded', 'along', 'hyst'):
            q[k + '_lim'] = q[k] * l_turns
    e = rows[-1]; m = max(rows, key=lambda q: q['unshielded_lim']); ms = max(rows, key=lambda q: q['shielded_lim']); mh = max(rows, key=lambda q: q['hyst_lim'])
    n = S['n_lim']
    log(); log('   %s   [%s run, %.1f days; %d turns, %d tapes of %g mm in a turn; %.0f km of turn in a LIM, %d LIMs at a site]' % (lab, 'a quick' if quick else 'the long', J['days'], S['turns'], S['layers'], S['tape'], l_turns / 1e3, n))
    log('      %-34s %9s %8s %8s | %12s %12s %12s | %12s | %-s' % ('', 'day', 'A', 'Hz', 'eddy, face,', 'eddy, face,', 'eddy, along', 'hysteresis', 'field through the face: largest, rms over the tapes; along the face: largest'))
    log('      %-34s %9s %8s %8s | %12s %12s %12s | %12s |' % ('W in a LIM', '', '', '', 'unshielded', 'shielded', 'the face', '(the tool)'))
    for nm, q in (('at the end', e), ('where the unshielded eddy is most', m), ('where the shielded eddy is most', ms), ('where the hysteresis is most', mh)):
        log('      %-34s %9.1f %8.1f %8.1f | %12.1f %12.2f %12.4f | %12.1f | %.1f mT, %.1f mT; %.1f mT' % (nm, q['day'], q['I'], q['f'], q['unshielded_lim'], q['shielded_lim'], q['along_lim'], q['hyst_lim'], 1e3 * q['Bn_max'], 1e3 * q['Bn_rms'], 1e3 * q['Bt_max']))
    cu, _ = wd.cu(S)
    log('      a site (%d LIMs) at the end: eddy unshielded %.2f kW, shielded %.3f kW, hysteresis %.2f kW; the run\'s cold load at the end %.1f kW (most %.1f kW)' % (
        n, n * e['unshielded_lim'] / 1e3, n * e['shielded_lim'] / 1e3, n * e['hyst_lim'] / 1e3, float(z['data_q_cryo_cold'][-1]) / 1e3, float(z['data_q_cryo_cold'].max()) / 1e3))
    log('      for the runs: unshielded eddy in a LIM = %.4g W x (coil amperes)^2 x (hertz)^2' % cu)
    return dict(label=lab, days=J['days'], l_turns=l_turns, n_lim=n, end=e, most=m, most_shielded=ms, most_hyst=mh, cu=cu, q_cold_end=float(z['data_q_cryo_cold'][-1]), q_cold_max=float(z['data_q_cryo_cold'].max()))


def part_c1():
    log = Log('partC1_copper.txt')
    G, part = sheet_G()
    log('Part C1.  The losses in the tape\'s copper, silver and substrate (FORMULA Z4 to Z8), in the field each tape of the winding sees, at 70 K, along the deployment runs (SIM) of sets A and B and of the book\'s coil.')
    log('   THE TAPE (LOOKED UP in D:/AST/ORE/Superconductors/Theva_data: "ReBCO Wire Production at THEVA GSI workshop Smara Anis.pdf", slide 3, and "HITAT 2023 THEVA production.pdf", slide 4):')
    log('      THEVA Pro-Line: substrate Hastelloy C276 50 or 100 um; ISD-MgO about 3 um; MgO cap 0.4 um; GdBa2Cu3O7 3.5 um; silver contact layer about 1.5 um, all round; copper all round 5 to 10 um; "total 70 um" on the 50 um substrate.')
    log('      Taken here: 50 um substrate; 1.5 um of silver and 10 um of copper on each face (80 um in all, the tool\'s conductor thickness).  The copper and silver on the two edges are not counted.')
    log('   THE RESISTIVITIES at 70 K: copper %.3g, silver %.3g ohm m (the pure metals, a straight line between the CRC table\'s 60 K and 80 K values; the high side for the loss); substrate %.3g ohm m [ASSUMED at 70 K; 1.30e-6 at room temperature, datasheet].' % (LAYERS[0][3], LAYERS[1][3], LAYERS[2][3]))
    log('      As a sheet (thickness / resistivity): ' + ', '.join('%s %.4g S (%.1f%%)' % (k, v, 100 * v / G) for k, v in part.items()) + '; all %.4g S.  Plated copper with a residual resistance ratio of 50 (%.3g ohm m) would have %.0f%% of the copper\'s loss.' % (G, RHO_CU_RRR50, 100 * LAYERS[0][3] / RHO_CU_RRR50))
    log('   THE FORMULAS, for each tape, W on each meter:  field through the face B (peak), unshielded: pi^2 f^2 B^2 w^3 G / 6 (Z4).  With the superconductor shielding the middle of the tape: the same times')
    log('      (2/pi) x integral over a half cycle of sin^2 x (1 - 3 b^2 + 2 b^3), b = 1 / cosh(B (1 - cos) / (2 Bc)), Bc = mu0 Ic / (pi w) (Z5).  Field along the face: pi^2 f^2 B^2 w sum(d^3 / rho) / 6 (Z6).')
    log('      The shield factor (Z5) against B / Bc: ' + ', '.join('%g: %.4f' % (x, y) for x, y in zip((0.1, 0.3, 1, 2, 3, 5, 10, 30), shield(np.array([0.1, 0.3, 1, 2, 3, 5, 10, 30.0])))))
    # checks of Z4 and Z5 by numbers
    a_, Bc_ = 0.0015, 0.030
    xs = np.linspace(0.0, a_, 6001)

    def flux(Ba):                                     # Brandt and Indenbom's field of the strip, summed from the middle to x
        b = a_ / math.cosh(Ba / Bc_); c = math.tanh(Ba / Bc_)
        u = np.sqrt(np.maximum(xs ** 2 - b * b, 0.0)) / (c * np.maximum(xs, 1e-12))
        B = np.where(xs > b, Bc_ * np.arctanh(np.minimum(u, 1 - 1e-12)), 0.0)
        return np.concatenate([[0.0], np.cumsum(0.5 * (B[1:] + B[:-1]) * np.diff(xs))]), b
    worst = 0.0
    for Ba in (0.01, 0.03, 0.09):
        f1, b = flux(Ba * 1.001); f0, _ = flux(Ba * 0.999)
        num = (f1 - f0) / (0.002 * Ba); ana = np.sqrt(np.maximum(xs ** 2 - b * b, 0.0)); k = xs < 0.98 * a_
        worst = max(worst, float(np.abs(num[k] - ana[k]).max() / a_))
    hand = math.pi ** 2 * 362.0 ** 2 * 0.010 ** 2 * 0.003 ** 3 * G / 6
    th = np.linspace(0, 2 * math.pi, 20001); xx = np.linspace(-0.0015, 0.0015, 2001)
    E = np.outer(2 * math.pi * 362.0 * 0.010 * np.cos(th), xx)
    numer = G * np.trapezoid(np.trapezoid(E ** 2, xx, axis=1), th) / (2 * math.pi)
    log('   CHECKS: Z4 for a tape in 10 mT at 362 Hz: %.4g W on each meter by the formula, %.4g W by summing E^2 over the width and the cycle.  Z5: the rate of change of the flux inside the strip by differences of Brandt and Indenbom\'s field against sqrt(x^2 - b^2): largest difference %.2g of the half-width.' % (hand, numer, worst))
    wd = Winding()
    log('   THE WINDING (165 turns, 2 tapes of 3 mm in a turn, flat, 4.06 mm from turn to turn; one side of a coil alone, as the tool\'s hysteresis takes it): for 1 A in the coil the field through the face is %.4g mT at the worst tape and %.4g mT rms over the 330 tapes;' % (1e3 * wd.bn.max(), 1e3 * math.sqrt((wd.bn ** 2).mean())))
    log('      along the face %.4g mT at the worst tape and %.4g mT rms.  With no field the tape carries %.0f A (3 mm, 70 K), so Bc = %.1f mT.' % (1e3 * wd.bt.max(), 1e3 * math.sqrt((wd.bt ** 2).mean()), wd.W['ic0'], 1e3 * MU0 * wd.W['ic0'] / (math.pi * 0.003)))
    store = {}
    for lab, r in CASES:
        Q.run_many([r], False)
        store[lab] = losses(lab, r, log, wind=wd)
    log(); log('   A 5 m PITCH (892 Hz at the end):')
    for lab, r in FIVE:
        if Q.result(r, False):
            store[lab] = losses(lab, r, log)
    r5 = spec(dict(BOOK_PLATE, pitch=5.0))
    if Q.result(r5, True):
        store['Table 9.1 with a 5 m pitch'] = losses('Table 9.1 with only the pitch at 5 m, by model 4', r5, log, quick=True, wind=wd)
    # the transport current's own eddy loss (Grilli et al. 2014, Eq. 45), the two layers, the harmonics
    log(); log('   THE TRANSPORT CURRENT\'S OWN FIELD in the copper (LOOKED UP [M49], Grilli et al. 2014, Eq. 45): P = (4 mu0^2 / pi) (t w f^2 / rho) Ic^2 h(i) for each meter of tape, with h = 1e-5 at half the critical current and 0.03 at all of it.')
    for f in (44.0, 362.0, 892.0):
        p = 4 * MU0 ** 2 / math.pi * (20e-6 * 0.003 * f * f / LAYERS[0][3]) * wd.W['ic0'] ** 2 * 1e-5
        log('      %5.0f Hz, a tape at half its limit (the coil\'s rule): %.3g W on each meter of tape; in set B\'s LIM (689 km of tape) %.3g W' % (f, p, p * 689e3))
    log(); log('   THE TWO TAPES OF A TURN (the "coupling" between the two layers, Z7): they lie face to face and are joined at the coil\'s two ends.  A field ALONG the face between them drives a current round that loop.')
    log('      In the tool\'s winding (one side of a coil alone, both tapes carrying the same current) the field between the two tapes of a turn is zero by symmetry: no loop current, no loss.')
    hgap = 80e-6; Lp = MU0 * hgap / 0.003
    log('      The loop: %.0f um between the two superconducting layers, 3 mm wide: %.3g H on each meter; a coil of 165 turns of %.0f m is %.2f km: %.3g H.  With joints of 1e-7 ohm [ASSUMED] the loop\'s time is %.0f s, far longer than a cycle,' % (
        hgap * 1e6, Lp, 2 * (2 + 12.5), 165 * 2 * 14.5 / 1e3, Lp * 165 * 2 * 14.5, Lp * 165 * 29 / 1e-7))
    Il = 0.01 * 0.003 / MU0
    log('      so an outside field B along the face is kept out of the loop by a current B w / mu0, added to one tape and taken from the other: %.1f A for 10 mT.  Its heat in the two joints: (%.1f A)^2 x 2e-7 ohm = %.2g W a coil.' % (Il, Il, Il ** 2 * 2e-7))
    log('      If another coil\'s side lies face to face on this one (three coils overlap everywhere; how they lie is not designed), its field along the face is mu0 I / (2 x 4.06 mm): the loop current is then I x 3 / (2 x 4.06) = 0.37 of the coil\'s current.')
    log('      That is no heat to speak of, but one tape of the turn then carries 0.87 of the current and the other 0.13, where the tape limit takes half each.')
    log(); log('   THE INVERTER\'S HARMONICS (Z8): the unshielded eddy loss goes as the mean square of dI/dt, which is the mean square of the voltage on the coil over its inductance.  For a sine of peak V it is V^2 / 2.')
    log('      A two-level inverter with no filter puts +-Vdc/2 on the coil at every moment: the loss is 2 / m^2 times the sine\'s, m = V / (Vdc/2) being 1 or less: twice at full voltage, 8 times at half.')
    log('      An inverter of n levels (a chain of cells, as a 50 kV drive would be) adds about (4/3) / (n - 1)^2 of the sine\'s: ' + ', '.join('%d levels +%.0f%%' % (n, 100 * 4 / 3.0 / (n - 1) ** 2) for n in (3, 5, 9, 17, 33)) + '.  A filter between inverter and coil takes it away.')
    log('      LOOKED UP [M50] (Furman et al. 2010): with the superconductor\'s shielding counted, a third harmonic of 5% in the current can raise the loss in the normal metal by up to 90%.')
    # what would bring it down
    log(); log('   WHAT WOULD BRING IT DOWN (FORMULA Z4; set B at the end of its run, unshielded, W in a LIM):')
    S, J, t, I, f, vr, z = path_of(CASES[1][1]); Ie, fe = float(I[-1]), float(f[-1]); lt = 2 * (2 + 12.5) * 165 * 72
    base = wd.per_meter(Ie, fe)['unshielded'] * lt
    log('      as taken (10 um of pure copper on each face, 3 mm tape): %.1f W' % base)
    for lab, lay in (('5 um of copper on each face (the folder\'s thinnest)', (('copper', 10e-6, 5e-6, 0.156e-8),) + LAYERS[1:]), ('copper with a residual resistance ratio of 50', (('copper', 20e-6, 10e-6, RHO_CU_RRR50),) + LAYERS[1:]),
                     ('no copper (silver and substrate only)', LAYERS[1:]), ('a brass or bronze laminate in place of copper, 2e-8 ohm m [ASSUMED]', (('copper', 20e-6, 10e-6, 2e-8),) + LAYERS[1:])):
        w2 = Winding(layers=lay)
        log('      %-66s %8.1f W (%.0f%%)' % (lab, w2.per_meter(Ie, fe)['unshielded'] * lt, 100 * w2.per_meter(Ie, fe)['unshielded'] * lt / base))
    log('      a tape cut along into n strands that are not joined (striated): 1 / n^2 for the same copper: 2 strands 25%, 4 strands 6%, 10 strands 1% (if the strands are transposed or the coil\'s ends keep them apart; else they couple again).')
    log('      a narrower tape at the same current for each mm of winding: the loss goes as the width squared: 2 mm tape 44%; a 6 mm tape 4 times, a 12 mm tape 16 times.')
    log('      the layout: the loss is where the field goes through the face, at the two edges of the winding.  The %d outermost turns on each edge (of 165) make %.0f%% of it.' % (10, 100 * (np.sort(np.concatenate([wd.bn[:20] ** 2, wd.bn[-20:] ** 2])).sum()) / (wd.bn ** 2).sum()))
    json.dump(store, open(os.path.join(Q.LOGS, 'partC1.json'), 'w'), default=float, indent=1)
    return store


def part_c2():
    """what the copper's loss does to the cold and to the days: the runs with the unshielded loss, and with four times it"""
    quick = not os.environ.get('R58_LONG')
    log = Log('partC2_cold_and_days%s.txt' % ('_quick' if quick else ''))
    log('Part C2.  What the copper\'s loss adds to a site\'s cold and what it does to the days (SIM, %s runs, model 4, 12 MW, the leak following the cable).' % ('quick' if quick else 'long'))
    log('   The loss is put in from outside as W in a LIM = cu x amperes^2 x hertz^2 (unshielded, the upper side), added to the hysteresis: it goes into the cold load, the compressors, the cold radiator and the site\'s 12 MW.')
    log('   "x 4": if the three coil sides that overlap everywhere lay exactly on each other, the field through the faces could be up to twice, and the loss four times [a bound, not a design].  "x 10": a margin for harmonics and what is not known.')
    wd = Winding(); store = {}
    for name, s in (('B', SET_B), ('A', SET_A)):
        S = R.full(s); cu, _ = wd.cu(S)
        jobs = [(0.0, 'not counted (round 56)'), (cu, 'unshielded'), (4 * cu, 'unshielded x 4'), (10 * cu, 'unshielded x 10')]
        lt = Q.least_many([(s, True, None, c) for c, _ in jobs])
        sp = [spec(s, cu=c) for c, _ in jobs]
        Q.run_many(sp, quick)
        log(); log('   SET %s   (cu = %.4g W for 1 A2 and 1 Hz2)' % (name, cu))
        for (c, lab), J, r in zip(jobs, lt, sp):
            q = row(r, quick)
            log('      %-24s least time %6.1f d; copper\'s loss in a LIM at the end %6.2f kW, most %6.2f kW | run: %6.1f d, end %4.0f N, cold load most %5.1f kW, end %5.1f kW; compressors most %5.2f MW, end %5.2f MW; cold radiator %5.2f m; hysteresis + copper in a LIM most %5.2f kW, end %5.2f kW' % (
                lab, J['days'], J['cu_end'] / 1e3, J['cu_max'] / 1e3, q['days'], q['F_end'], q['q_cold_max'] / 1e3, q['q_cold_end'] / 1e3, q['cryo_max'] / 1e6, q['cryo_end'] / 1e6, q['rad_max'], q['hyst_max'] / 1e3, q['hyst_end'] / 1e3))
            store['%s|%s' % (name, lab)] = dict(cu=c, least={k: v for k, v in J.items() if k != 'path'}, run=q)
    json.dump(store, open(os.path.join(Q.LOGS, 'partC2%s.json' % ('_quick' if quick else '')), 'w'), default=float, indent=1)


if __name__ == '__main__':
    for a in sys.argv[1:]:
        globals()['part_' + a.lower()]()
