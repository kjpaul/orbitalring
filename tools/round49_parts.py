#!/usr/bin/env python3
"""
Round 49, the parts A2 to A6 and C1 to C3 (called by tools/round49_lim_check.py; see there).
Book: Orbital Ring Engineering, Volume I: Chapter 9 (a study; nothing is changed).
Run: python tools/round49_lim_check.py A2 A3 A4 A5 A6 C1 C2 C3
"""
import math, os, sys
import numpy as np
import round49_plate as q
import round49_lim_check as r
from round49_lim_check import Log, case, jsave, rho_at, b_model, V_END, I_END, SLIP_END, T_END, N_LIM, MU0

K0W = math.pi / 100.0
SLIPS = (5.0, 10.0, 20.0, 36.7, 60.0, 100.0, 200.0, 400.0, 700.0, 1000.0)
FINE = dict(ny=40, nz=10, y1=0.006, z1=0.005)


def model1(vs, I=I_END, T=T_END, mat='gamma_titanium'):
    import lim_config as cfg, lim_physics as phys
    cfg.configure(N_TURNS=165, MAX_SITE_POWER=12e6)
    p = dict(cfg.get_physics_params()); m = cfg.get_material_properties(mat)
    p.update(rho_293K=m['rho_293K'], alpha=m['alpha'], material=mat)
    return phys.calc_thrust_model1(vs / 200.0, (V_END + vs) / 200.0, I, T, p)


def endless(sh, k, vs, B0, s=1.0):
    """thrust and heat for each meter under an endless even wave of size B0"""
    tau, V = r_modes(sh, k); c = V.T @ sh.flux_uniform(B0)
    w = k * vs; tau = tau / s
    P = 0.5 * np.sum(c ** 2 / s * w * w / (1 + (w * tau) ** 2))
    return P / vs, P


r_modes = q._cache_modes


def iron_gap(w, d, rho, k, vs, B0, g):
    """The standard treatment (Russell and Norsworthy's factor; Bolton's with the currents' own field): a sheet between iron faces g apart,
    no wider than the field.  g = None: the resistive part alone."""
    om = k * vs; a = w / 2
    al2 = k * k + (1j * om * MU0 * d / (rho * g) if g else 0.0)
    al = np.sqrt(al2 + 0j)
    P = 0.5 * om ** 2 * d / rho * B0 ** 2 * (w / al2 * (1 - np.tanh(al * a) / (al * a))).real
    return P / vs, P


def part_a2():
    log = Log('partA2_transverse_edge_factor.txt')
    w, d, rho = 1.2, 0.2, rho_at('tial', T_END)
    B0 = b_model(I_END); x = math.pi * w / 2 / 100.0
    log('Part A2.  The standard factor for a narrow secondary, worked for the plate as built (FORMULA V7).  %.5f T, %.3g ohm m, 250 K.' % (B0, rho))
    log('Russell and Norsworthy 1958, as Abdollahi and Mirzaei 2018 print it (their eqs 1 and 2), with the plate no wider than the field: 1 - tanh(x) / x, x = pi w / (2 pole pitch).')
    log('   x = %.5f, factor %.4g: the plate answers a slow wave as if its metal conducted %.0f times worse than in a wide plate.' % (x, 1 - math.tanh(x) / x, 1 / (1 - math.tanh(x) / x)))
    sh = q.Sheets(w, d, rho, **FINE)
    t1 = np.sort(sh.modes(1e-6)[0])[-1]
    g = MU0 * d / (rho * (math.pi / w) ** 2 * t1)
    log('Bolton 1969 adds the plate\'s own field, for a sheet between two iron faces a small gap g apart.  Here is no iron and no g.  The g that would give this plate its')
    log('   own time (%.1f ms) is %.2f m: without iron the plate behaves as it would between iron faces about its own width apart.' % (1e3 * t1, g))
    log()
    log('Thrust of 300 m of an endless wave, N, and the heat in the plate, kW:')
    log('   %8s | %9s | %14s | %16s | %22s | %20s' % ('slip m/s', 'the model', 'factor alone', 'Bolton, g fitted', 'round 41 (cross-section)', 'round 49 (from above)'))
    import round41_lim_thrust as r41
    P41 = r41.Plate(w, d, rho)
    out = []
    for vs in SLIPS:
        a = iron_gap(w, d, rho, K0W, vs, B0, None); b = iron_gap(w, d, rho, K0W, vs, B0, g); c = P41.steady(B0, K0W, vs); e = endless(sh, K0W, vs, B0)
        row = [vs, model1(vs)] + [300 * z for p in (a, b, c, e) for z in p]
        out.append(row)
        log('   %8.1f | %9.0f | %6.1f %7.1f | %7.1f %8.1f | %10.1f %11.1f | %9.1f %10.1f' % (vs, row[1], row[2], row[3] / 1e3, row[4], row[5] / 1e3, row[6], row[7] / 1e3, row[8], row[9] / 1e3))
    jsave(dict(factor=1 - math.tanh(x) / x, g=g, t1=t1, rows=out), 'partA2.json')


def part_a3():
    log = Log('partA3_plate_from_above.txt')
    log('Part A3.  The plate seen from above: stacked sheets whose currents turn where they will (FORMULA V1 to V6, tools/round49_plate.py).')
    q.checks(log); log()
    out = {}
    log('THE TIME IN WHICH THE PLATE\'S CURRENTS DIE (the slowest mode; 250 K), and how it depends on the wave\'s length')
    log('   %-44s' % 'plate' + ''.join('%12s' % ('pitch %g m' % tp) for tp in (1000, 100, 50, 20, 10, 2)))
    for nm, mat, w, d in (('as built, 1.2 m x 0.2 m, titanium aluminide', 'tial', 1.2, 0.2), ('aluminum, the same size', 'al', 1.2, 0.2), ('titanium aluminide 2.4 m', 'tial', 2.4, 0.2), ('aluminum 2.0 m', 'al', 2.0, 0.2)):
        sh = q.Sheets(w, d, rho_at(mat, T_END), **FINE)
        ts = [1e3 * np.sort(sh.modes(math.pi / tp)[0])[-1] for tp in (1000, 100, 50, 20, 10, 2)]
        out['time ' + nm] = ts
        log('   %-44s' % nm + ''.join('%9.1f ms' % t for t in ts))
    sh = q.Sheets(1.2, 0.2, rho_at('tial', T_END), **FINE)
    tau, V = sh.modes(K0W); c = (V.T @ sh.flux_uniform()) ** 2; o = np.argsort(-c)[:5]
    log('   as built, the modes that carry the answer: ' + ', '.join('%.1f ms (%.1f%%)' % (1e3 * tau[i], 100 * c[i] / c.sum()) for i in o))
    log('   By the model\'s loop: 0.88 s.  By round 41: 43.5 ms.')
    log()
    log('THE SITES AS BUILT, round 41\'s even wave (300 m of every 500 m, 2 m ramps), %.1f A, the model\'s field %.5f T.  Thrust of a LIM (heat in its plate).' % (I_END, b_model(I_END)))
    import round41_lim_thrust as r41
    for mat, sl in (('tial', (36.7, 200.0, 400.0, 700.0)), ('al', (20.0, 36.7, 60.0, 100.0))):
        cs = case(mat=mat, wave='sine'); st = r.stator_of(cs, r.plate_of(cs, T_END)); P = r41.Plate(1.2, 0.2, rho_at(mat, T_END))
        log('   ' + {'tial': 'titanium aluminide', 'al': 'aluminum'}[mat] + '   (each pair: round 49 | round 41)')
        log('   %12s' % 'plate m/s' + ''.join('%46s' % ('slip %g m/s' % s) for s in sl))
        for v in (10.0, 100.0, 300.0, 1000.0, 3000.0, V_END):
            row = []
            for s in sl:
                f, h = st.site(v, s, 1.0, b_model(I_END)); f4, h4 = P.run(b_model(I_END), K0W, v, s, 300.0, 500.0)
                row.append((f, h, f4 * 500, h4 * 500))
            out['%s %g' % (mat, v)] = row
            log('   %12.0f' % v + ''.join('   %7.1f N %6.1f kW | %7.1f N %6.1f kW' % (a, b / 1e3, c_, d_ / 1e3) for a, b, c_, d_ in row))
    log()
    log('A PLATE CUT INTO LENGTHS.  The currents run out on one half of the width and back on the other and turn around at the ends of each length, so a cut costs')
    log('little: in a slow field a length L keeps 1 - 0.630 w / L of the answer (the torsion function of a rectangle, FORMULA V8; L > 2 w).  The cable is 2.5% longer')
    log('at the end of the deployment than at its start, so the plates cannot be one piece.')
    for L in (3.0, 6.0, 12.0, 25.0, 50.0):
        s_ = 1 - 192 * 1.2 / (math.pi ** 5 * L) * sum(math.tanh(n * math.pi * L / 2.4) / n ** 5 for n in range(1, 60, 2))
        log('   lengths of %4.0f m: %.3f of the thrust of an uncut plate at small slip; the gap between two lengths opens by %.0f mm in the deployment' % (L, s_, 25.0 * L))
        out['cut %g' % L] = s_
    jsave(out, 'partA3.json')


def part_a4():
    log = Log('partA4_field_of_the_winding.txt')
    out = {}
    log('Part A4.  The field of the winding as it is wound (FORMULA V5), %.1f A, 165 turns in a sheet 0.670 m wide whose middle turn is 2.0 m wide, 0.2 m from the plate.' % I_END)
    y = np.array([0, 0.2, 0.4, 0.6])
    for wc, nm in ((2.0, 'the middle turn 2.0 m wide (lim_config\'s tape length says so)'), (1.33, 'the outer turn 2.0 m wide')):
        a = wc / 2 + ((np.arange(24) + 0.5) / 24 * 2 - 1) * 0.335
        for z in (0.2, 0.3, 0.4):
            b1 = sum(q.bz_of_loop(K0W, y, z, a_) for a_ in a) / 24 * 165 * I_END
            bw = 1.5 * 4 / math.pi * b1
            out['%g %g' % (wc, z)] = bw.tolist()
            log('   %-62s %.1f m from the coil: the traveling wave is %s mT at 0, 0.2, 0.4, 0.6 m from the plate\'s middle (the model: %.2f mT everywhere)' % (nm, z, ' '.join('%.2f' % (1e3 * b) for b in bw), 1e3 * b_model(I_END)))
    log()
    log('THE PART THAT DOES NOT TRAVEL WITH THE WAVE.  Each coil stands still and its field begins and ends where its end turns are.  Coils one pole pitch long, a third of a')
    log('pole pitch apart, make a staircase: its steps are waves of a fifth (backward) and a seventh (forward) of the wavelength, and the plate runs into every one of them.')
    for wave, nm in (('sine', 'round 41\'s even wave'), ('sharp', 'coils as wound: the sheet turns the corner flat, each end 0.67 m long'), ('spread', 'the turns\' ends laid out over 33 m, a third of the pole pitch')):
        cs = case(mat='tial', wave=wave); st = r.stator_of(cs, r.plate_of(cs, T_END)); B = r.drive(cs, I_END)
        csl = case(mat='al', wave=wave); stl = r.stator_of(csl, r.plate_of(csl, T_END))
        log('   ' + nm)
        # the share of the field's square (at the plate's middle) in each band of waves
        if wave != 'sine':
            b = np.array([sum(q.bz_of_loop(k, np.array([0.0]), 0.3, a_)[0] * 1.0 for a_ in [1.0]) for k in st.uk])
            p = np.abs(st.amp.sum(axis=1) * b[st.inv]) ** 2; kk = st.k / K0W
            main = (kk > 0) & (kk < 2.5); s5 = (kk < -3.5) & (kk > -6.5); s7 = (kk > 5.5) & (kk < 8.5); back = (kk < 0) & (kk > -2.5)
            log('      share of the field\'s square: the wave and its sites %.1f%%; backward wave at the main length %.1f%%; the fifth %.1f%%; the seventh %.1f%%; the rest %.1f%%' % (
                *[100 * p[m].sum() / p.sum() for m in (main, back, s5, s7)], 100 * (1 - sum(p[m].sum() for m in (main, back, s5, s7)) / p.sum())))
        for m, S in (('titanium aluminide', st), ('aluminum', stl)):
            log('      %-20s %9s' % (m, 'plate m/s') + ''.join('%22s' % ('slip %g' % s) for s in (36.7, 100.0, 200.0, 700.0)))
            for v in (1.0, 3.0, 10.0, 30.0, 100.0, 300.0, 1000.0, 3000.0, V_END):
                row = [S.site(v, s, 1.0, B) for s in (36.7, 100.0, 200.0, 700.0)]
                out['%s %s %g' % (wave, m, v)] = row
                log('      %-20s %9.0f' % ('', v) + ''.join('   %8.1f N %6.0f kW' % (f, h / 1e3) for f, h in row))
    log()
    log('THE COIL\'S VOLTAGE.  The model takes the flux of a coil as (mu0 N I / width) x pole pitch x width.  From the sheets themselves, the wave of all three phases:')
    a = 1.0 + ((np.arange(165) + 0.5) / 165 * 2 - 1) * 0.335
    M = 0.0
    for i, ai in enumerate(a):
        d1 = np.abs(a - ai); d1[i] = 0.2235 * 0.0031
        M += np.sum(np.log((a + ai) / d1))
    Lm = MU0 / math.pi * M                                                  # H for each meter of coil, all turns in series
    lm = MU0 * 165 ** 2
    log('   one coil alone %.4f H for each meter, the model %.4f; with the other two phases (4/3) %.4f: %.2f of the model.  The end turns are left out.' % (Lm, lm, Lm * 4 / 3, Lm * 4 / 3 / lm))
    out['L_ratio'] = Lm * 4 / 3 / lm
    jsave(out, 'partA4.json')


def part_a5():
    log = Log('partA5_measurement.txt')
    log('Part A5.  Mulcahy, Hull, Almer and Rossing (1992): a magnet held at and over the edge of an aluminium strip (101.6 mm x 6.4 mm) that runs past at 36.1 m/s, no iron.')
    log('The magnet is their own equivalent, a loop of 25.4 x 50.8 mm with 6,000 A at its middle height.  Newtons; measured values read from their Fig. 2 (about 0.05 N).')
    log('The strip\'s conductivity is not in the paper; 2.459e7 S/m is a like rig\'s (Paul, Bomela, Paudel and Bird 2014) [ASSUMED].')
    o = q.measurement(log)
    for s in (2.2e7, 2.7e7):
        log(' with %.2g S/m:' % s); q.measurement(log, s)
    jsave(o, 'partA5.json')


def part_a6():
    log = Log('partA6_one_table.txt')
    log('Part A6.  A LIM at the end of the deployment: the plate at 8,847 m/s, 104.8 A, 165 turns, plate at 250 K.')
    out = []

    def add(nm, t, vb, f, h, vbest, fb, hb):
        out.append((nm, t, vb, f, h, vbest, fb, hb))
        log('   %-74s | %8s | %6s | %7.0f N %6.0f kW | %7.0f N %6.0f kW at %3.0f m/s' % (nm, t, vb, f, h / 1e3, fb, hb / 1e3, vbest))
    log('   %-74s | %8s | %6s | %-18s | %s' % ('', 'plate\'s time', 'endless best slip', 'at 36.7 m/s of slip', 'at the best slip of 5 to 200 m/s'))
    F = model1(SLIP_END)
    add('THE MODEL (no ends, titanium aluminide)', '0.88 s', '36', F, F * SLIP_END, SLIP_END, F, F * SLIP_END)
    import round41_lim_thrust as r41
    ss = np.concatenate([np.arange(5, 60, 2.5), np.arange(60, 201, 10.0)])
    for mat, nm in (('tial', 'titanium aluminide'), ('al', 'aluminum')):
        rho = rho_at(mat, T_END); P = r41.Plate(1.2, 0.2, rho); sh = q.Sheets(1.2, 0.2, rho, **FINE); t1 = np.sort(sh.modes(K0W)[0])[-1]
        es = np.geomspace(5, 3000, 300)
        g = MU0 * 0.2 / (rho * (math.pi / 1.2) ** 2 * t1); bb = es[np.argmax([iron_gap(1.2, 0.2, rho, K0W, x, 1.0, g)[0] for x in es])]
        f, h = [300 * x for x in iron_gap(1.2, 0.2, rho, K0W, SLIP_END, b_model(I_END), g)]
        sb = min(bb, 200.0); fb, hb = [300 * x for x in iron_gap(1.2, 0.2, rho, K0W, sb, b_model(I_END), g)]
        add('A2 Bolton\'s factor, g fitted, no ends, ' + nm, '(%.2g s)' % t1, '%.0f' % bb, f, h, sb, fb, hb)
        b41 = es[np.argmax([P.steady(1.0, K0W, x)[0] for x in es])]
        rr = [(P.run(b_model(I_END), K0W, V_END, x, 300.0, 500.0), x) for x in ss]; (fb, hb), sb = max(rr, key=lambda z: z[0][0])
        f, h = P.run(b_model(I_END), K0W, V_END, SLIP_END, 300.0, 500.0)
        add('ROUND 41, ' + nm, '%.3g s' % P.tau[0], '%.0f' % b41, f * 500, h * 500, sb, fb * 500, hb * 500)
        be = es[np.argmax([endless(sh, K0W, x, 1.0)[0] for x in es])]
        for wave, wn in (('sine', 'A3 from above, round 41\'s even wave, '), ('sharp', 'A4 from above, the coils as wound, '), ('spread', 'A4 from above, the turns\' ends laid out over 33 m, ')):
            cs = case(mat=mat, wave=wave); st = r.stator_of(cs, r.plate_of(cs, T_END)); B = r.drive(cs, I_END)
            rr = [(st.site(V_END, x, 1.0, B), x) for x in ss]; (fb, hb), sb = max(rr, key=lambda z: z[0][0])
            f, h = st.site(V_END, SLIP_END, 1.0, B)
            add(wn + nm, '%.3g s' % t1, '%.0f' % be, f, h, sb, fb, hb)
    jsave(out, 'partA6.json')


# ------------------------------------------------------------------------------------------------ the sites as one wave
COARSE = dict(ny=16, nz=4, y1=0.02, z1=0.0)


def row_of_sites(mat, n_sites, phases, spacing=500.0, on=None):
    cs = case(mat=mat)
    sh = r.plate_of(cs, T_END, COARSE)
    from round49_plate import Stator
    return Stator(sh, kind='coils', n_p=3, sheet=0.6699, spread=100 / 3.0, n_b=4, kmax=2.5, n_sites=n_sites, phases=phases, spacing=spacing)


def part_c1():
    log = Log('partC1_one_wave.txt')
    log('Part C1.  Are the sites pieces of one wave?  A row of 40 sites, each with its phase off by a random amount (the solver of A3, coils with their ends laid out).')
    log('Thrust of a LIM (heat in its plate), 104.8 A, plate at 8,847 m/s, the mean of three draws.')
    rng = np.random.default_rng(49); n = 40; base = -K0W * 500.0 * np.arange(n); out = {}
    log('   %-34s' % 'phases off by (one standard deviation)' + ''.join('%22s' % x for x in ('none', '0.1 rad', '0.3 rad', '1 rad', 'any phase')))
    for mat, vs, nm in (('al', 20.0, 'aluminum, slip 20 m/s'), ('al', 36.7, 'aluminum, slip 36.7 m/s'), ('tial', 36.7, 'titanium aluminide, 36.7 m/s'), ('tial', 200.0, 'titanium aluminide, 200 m/s')):
        row = []
        for sd in (0.0, 0.1, 0.3, 1.0, None):
            fs = []
            for rep in range(1 if sd == 0.0 else 3):
                ph = base + (rng.uniform(0, 2 * math.pi, n) if sd is None else rng.normal(0, 1, n) * sd)
                fs.append(row_of_sites(mat, n, ph).site(V_END, vs, 1.0, I_END))
            row.append(np.mean(fs, axis=0))
        out[nm] = row
        log('   %-34s' % nm + ''.join('%9.1f N %7.0f kW' % (f, h / 1e3) for f, h in row))
    jsave(out, 'partC1.json')


def part_c2():
    log = Log('partC2_the_ring_grows.txt')
    C0, C1 = 43388.533e3, 44473.0e3
    import ring_altitude as ring
    C1 = ring.L_RING; n = 88946
    log('Part C2.  The ring grows while the LIMs run: %.1f km around at the start, %.1f km at the end.  %d sites: %.2f m apart at the start, %.2f m at the end.' % (C0 / 1e3, C1 / 1e3, n, C0 / n, C1 / n))
    log('   Waves of 200 m around the ring: %.1f at the start, %.1f at the end: %.0f more, one every %.0f minutes on the mean of 368 days.' % (C0 / 200, C1 / 200, (C1 - C0) / 200, 368 * 1440 / ((C1 - C0) / 200)))
    log('   Keep the NUMBER of waves fixed at 2.5 for each site (222,365) and let the wave stretch with the casing: every site then has one frequency and one fixed phase,')
    log('   half a cycle from its neighbor, and the wave closes on itself at every moment.  What it costs is inside a site, where the coils stay 100 m long:')
    out = {}
    for S in (C0 / n, 490.0, 495.0, C1 / n):
        off = K0W * (500.0 - S) / S * 150.0 * 1.0
        row = []
        for mat, vs in (('al', 20.0), ('al', 36.7), ('tial', 200.0)):
            cs = case(mat=mat); sh = r.plate_of(cs, T_END)
            st = r.stator_of(cs, sh, spacing=S, phases=-K0W * 500.0 * np.arange(2))
            # the wave from site to site is S / 2.5 long: its frequency for a slip vs against the plate, and the same frequency in the solver's terms
            w = 2 * math.pi * 2.5 / S * (V_END + vs)
            row.append(st.site(V_END, w / st.k0 - V_END, 1.0, I_END))
        out['%.2f' % S] = row
        log('   sites %.2f m apart: the phase is off by %.3f rad at the two ends of a LIM; a LIM gives: aluminum at 20 m/s %.1f N, at 36.7 m/s %.1f N; titanium aluminide at 200 m/s %.1f N'.replace("LIM's", "LIM\'s") % (S, off, *[x[0] for x in row]))
    log('   The frequency rises by %.2g Hz each second on the mean.  Light takes %.0f ms half way around the ring, in which the frequency changes by %.1g Hz: the phase error of' % (44.4 / (368 * 86400), 1e3 * C1 / 2 / 2.998e8, 44.4 / (368 * 86400) * C1 / 2 / 2.998e8))
    log('   a command that arrives late is %.1e rad if the sites carry clocks and the command says what the phase is to be at a stated time.  Without clocks, the light time alone is %.0f rad at 44.4 Hz.' % (
        math.pi * 44.4 / (368 * 86400) * (C1 / 2 / 2.998e8) ** 2, 2 * math.pi * 44.4 * C1 / 2 / 2.998e8))
    log('   0.1 rad at 44.4 Hz is %.2f ms of time or %.1f m of place.' % (1e3 * 0.1 / (2 * math.pi * 44.4), 0.1 / K0W))
    jsave(out, 'partC2.json')


def part_c3():
    log = Log('partC3_sites_out_of_step.txt')
    log('Part C3.  One site, or a stretch of sites, out of step, in a row of 80 (104.8 A, 8,847 m/s, ends laid out).  The loss is counted for the whole row, in LIMs in step.')
    n = 80; base = -K0W * 500.0 * np.arange(n); out = {}
    for mat, vs, nm in (('al', 20.0, 'aluminum, slip 20 m/s'), ('tial', 200.0, 'titanium aluminide, slip 200 m/s')):
        f0, h0 = row_of_sites(mat, n, base).site(V_END, vs, 1.0, I_END)
        log('   %s: in step %.1f N, %.0f kW' % (nm, f0, h0 / 1e3))
        for m in (1, 5, 20):
            for ph in (0.5, 1.0, math.pi / 2, math.pi):
                p = base.copy(); p[30:30 + m] += ph
                f, h = row_of_sites(mat, n, p).site(V_END, vs, 1.0, I_END)
                out['%s %d %.2f' % (mat, m, ph)] = (n * (f0 - f) / f0, n * (h - h0))
                log('      %2d site(s) off by %.2f rad: the row loses the thrust of %5.2f LIMs (%.2f for each bad one); the extra heat is %.0f kW in all' % (m, ph, n * (f0 - f) / f0, n * (f0 - f) / f0 / m, n * (h - h0) / 1e3))
    jsave(out, 'partC3.json')


# ------------------------------------------------------------------------------------------------ part B: the runs side by side
NAMES = {
    'tial_sharp': 'The plate as built (titanium aluminide), coils as wound (sharp ends)', 'tial_spread': 'The plate as built, the turns\' ends spread', 'tial_spread_s1000': 'the same, slip up to 1,000 m/s',
    'al_sine_asis': 'CHECK: round 41\'s aluminum run by this round\'s plate (even wave, the tool\'s own slip rule)', 'al_sine': 'the same with the slip rule at the plate\'s best slip',
    'al_sharp': 'B1 aluminum, LIMs 300 m, coils as wound (sharp ends)', 'al_300': 'B1 aluminum, LIMs 300 m (ends spread, as all below)', 'al_350': 'B1 aluminum, LIMs 350 m', 'al_400': 'B1 aluminum, LIMs 400 m', 'al_500': 'B1 aluminum, LIMs 500 m',
    'tial_p10': 'B2 titanium aluminide, pole pitch 10 m', 'tial_p20': 'B2 titanium aluminide, pole pitch 20 m', 'tial_p50': 'B2 titanium aluminide, pole pitch 50 m',
    'tial_p10_400': 'B2 the same, 10 m, LIMs 400 m', 'tial_p20_400': 'B2 the same, 20 m, LIMs 400 m', 'tial_p10_400_T400': 'B2 10 m, LIMs 400 m, the plate held to 400 K',
    'tial_w24': 'B3 titanium aluminide, plate 2.4 m, coil 3.0 m', 'tial_w32': 'B3 titanium aluminide, plate 3.2 m, coil 4.0 m',
    'two_50': 'B4 50 mm aluminum on 150 mm titanium aluminide', 'two_100': 'B4 100 mm aluminum on 100 mm titanium aluminide',
    'book_c': 'CORRECTED COLD LOAD: the book\'s design run (model 1)', 'al_400_c': 'CORRECTED COLD LOAD: aluminum, LIMs 400 m', 'al_400_narrow_c': 'CORRECTED COLD LOAD: aluminum, LIMs 400 m, outer turn 2.0 m',
    'a6061_400_T400_c': 'CORRECTED COLD LOAD: alloy 6061-T6, LIMs 400 m, plate held to 400 K', 'tial_p10_T400_c': 'CORRECTED COLD LOAD: titanium aluminide, 10 m pitch, LIMs 300 m, 400 K',
    'tial_p10_400_T400_c': 'CORRECTED COLD LOAD: titanium aluminide, 10 m pitch, LIMs 400 m, 400 K', 'tial_p20_400_T400_c': 'CORRECTED COLD LOAD: titanium aluminide, 20 m pitch, LIMs 400 m, 400 K',
    'al_w16': 'B5 aluminum 1.6 m wide', 'al_w20': 'B5 aluminum 2.0 m wide',
    'al_300_narrow': 'aluminum, LIMs 300 m, the coil\'s outer turn 2.0 m wide', 'al_400_narrow': 'aluminum, LIMs 400 m, the coil\'s outer turn 2.0 m wide',
    'a6101_400': 'B6 alloy 6101-T6, LIMs 400 m', 'a6061_400': 'B6 alloy 6061-T6, LIMs 400 m', 'a6061_400_T400': 'B6 the same, the plate held to 400 K',
}


def _ends(n):
    """What a LIM of the case can do at 8,847 m/s with the coil at its limits, driving and braking (kept)"""
    import json
    path = os.path.join(r.TABS, n + '_ends.json')
    if not os.path.exists(path):
        c = r.CASES[n]; st = r.stator_of(c, r.plate_of(c))
        al = r.MATERIALS[c['layers'][0] if c['layers'] else c['mat']]['alpha']; s = 1 + al * (T_END - 293.0)            # rho at 250 K over rho at 293 K, as Stator.run wants it
        sl = np.geomspace(5.0, c['slip_max'], 40); o = {}
        for sg, nm in ((1, 'drive'), (-1, 'brake')):
            best = None
            for x in sl:
                I = r.amps_max(c, V_END, sg * x); f, h = st.site(V_END, sg * x, s, r.drive(c, I))
                if best is None or sg * f > sg * best[0]:
                    best = (f, h, x, I)
            o[nm] = [abs(best[0]) if sg * best[0] > 0 else -abs(best[0])] + list(best[1:])
        json.dump(o, open(path, 'w'))
    return json.load(open(path))


def part_ends():
    from multiprocessing import Pool
    with Pool(int(os.environ.get('R49_NPROC', '3'))) as p:
        p.map(_ends, list(r.CASES), chunksize=1)


def inertia(q_site, dt, T0, m_cp, q_env=100.55):
    """The plates' temperature with their own heat capacity (the tool takes the balance at every moment): two-node model, plates alone"""
    sb = 5.670374e-8; kw = 0.90 * sb * 0.75; kc = sb * 7.5 / (2 / 0.85 - 1)
    T = T0; out = []
    for q_ in q_site / 500.0:
        for _ in range(4):
            lo = (kc * T ** 4 + kw * 2.7 ** 4) / (kc + kw)                   # the wall takes what the cable radiates
            T += dt / 4 * (q_ + q_env - kc * (T ** 4 - lo)) / m_cp
        out.append(T)
    return np.array(out)


def part_b():
    import json
    log = Log('partB_the_runs.txt')
    log('Part B.  The deployment runs at the tool\'s full time step (SIM: lim_simulation.py, the book\'s design: 165 turns, 12 MW a site, two LIMs, 100 kV, the rising radius),')
    log('with the plate\'s thrust and heat from this round\'s solver and the slip rule at the plate\'s best slip.  The last columns are FORMULA, at 8,847 m/s and 250 K.')
    J0 = json.load(open(os.path.join(r.ROOT, 'runs', 'round41_logs', 'deploy_model1', 'rising_radius_summary.json')))
    hd = ('days', 'peak N', 'end N', 'end A', 'end Hz', 'heat kW', 'plate K', 'wall K', 'warm W/m', 'cold kW', 'cryo MW', 'cold rad m', 'hyst kW', 'hardware', 'tape kg/m', 'drive MN', 'brake MN')
    log('   %-88s' % '' + ''.join('%10s' % h for h in hd))
    rows = {}

    def line(nm, J, warm, hw, tape, E):
        v = [J['t_end_days'], J['thrust_max_N'], J['final_thrust_N'], J['final_current_A'], J['final_f_supply_Hz'], J['p_eddy_max_kW'], J['plate_t_max_K'], J['wall_temp_max_K'], warm, J['q_cryo_cold_max_kW'], J['p_cryo_max_MW'],
             J['radiator_width_max_m'], J['p_hyst_max_kW'], hw, tape, E['drive'][0] * N_LIM / 1e6 if E else float('nan'), E['brake'][0] * N_LIM / 1e6 if E else float('nan')]
        log('   %-88s' % nm + ''.join('%10s' % ('%.0f' % x if abs(x) >= 1000 else '%.1f' % x) for x in v)); return v
    rows['book'] = line('THE BOOK\'S DESIGN RUN (model 1)', J0, 2 * J0['p_eddy_max_kW'] * 1e3 / 500 + 100.55, 10686, 5.2, None)
    first = {}
    for n in r.CASES:
        d = os.path.join(r.LOGS, 'deploy_' + n); sj = os.path.join(d, 'rising_radius_summary.json')
        E = _ends(n)
        if not os.path.exists(sj):
            v, f, s = r.stalls(n)
            log('   %-88s%s' % (NAMES[n], '  DID NOT FINISH / NOT RUN: least net thrust of a LIM on the way %.0f N at %.0f m/s past the casing; drive %.1f MN, brake %.1f MN' % (f, v, E['drive'][0] * N_LIM / 1e6, E['brake'][0] * N_LIM / 1e6)))
            continue
        J = json.load(open(sj)); X = json.load(open(os.path.join(d, 'extra.json'))); S = np.load(os.path.join(d, 'series.npz'))
        rows[n] = line(NAMES[n], J, 2 * J['p_eddy_max_kW'] * 1e3 / 500 + 100.55, X['M_HARDWARE'], X['tape_kg_m'], E if r.CASES[n]['model'] == 4 else None)
        t = S['data_time']; pe = S['data_p_eddy']; t = t[-len(pe):]
        i1 = t <= 1.0; c = r.CASES[n]; i_pk = int(np.argmax(pe))
        m = r.MATERIALS[c['layers'][0] if c['layers'] else c['mat']]
        mcp = 2 * X['M_LIM_PLATE'] * m['cp']
        dt = (t[1] - t[0]) * 86400; k = t <= 60.0
        Ti = inertia(pe[k], dt, 250.0, mcp)
        lev = lambda T: 4.0 * 500.0 * 5.0 * ((T ** 4 - 77.4 ** 4) / (300.0 ** 4 - 77.4 ** 4) - 1.0)        # W a site beyond the tool's fixed 5 W/m2
        qx = S['data_q_cryo_cold'] + (0.0 if r.CASES[n]['cold300'] else np.array([lev(x) for x in S['data_cable_temp']]))      # the corrected runs have it in already
        cop = 0.05 * 77.4 / (400.0 - 77.4)
        first[n] = dict(cold_kW_corrected=float(qx.max() / 1e3), cryo_MW_corrected=float(qx.max() / cop / 1e6), T_first_day_tool=float(S['data_cable_temp'][i1].max()), day_of_peak_heat=float(t[i_pk]), T_first_day_inertia=float(Ti[t[k] <= 1.0].max()), T_60_inertia=float(Ti.max()), days_above_400=float(np.sum(S['data_cable_temp'] > 400) * dt / 86400),
                        days_above_373=float(np.sum(S['data_cable_temp'] > 373) * dt / 86400), T_end=float(S['data_cable_temp'][-1]), q_end=float(pe[-1] / 2e3), day12=float(t[np.argmax(S['data_p_site'][-len(t):] > 11.9e6)]) if (S['data_p_site'][-len(t):] > 11.9e6).any() else None)
    log()
    log('   heat: the most in one plate; warm: the most the casing wall has to pass on, W on each meter of ring (the book sizes 0.75 m2 of radiator a meter); hardware: kg on each meter of cable (the book: 10,686).')
    log('   CORRECTED COLD LOAD: run again with the heat leak into the bearing\'s cold coils at 5 W/m2 at 300 K and going as T^4, so that the colder plant takes its share of the 12 MW.')
    log('   These are the tool\'s own maxima, which it records from the end of the first day on.  Every run starts at 200 m/s of slip and takes four to five hours to come to the best one.')
    log('   Section 11.6\'s brake asks for 27 MN while the launch pushes and 40 MN while the sled is braked.')
    log()
    log('   THE FIRST DAY.  The tool takes the plates at the balance of heat in and heat out at every moment.  With the plates\' own heat capacity (nothing else\'s), from 250 K (FORMULA):')
    log('   %-88s%16s%16s%16s%14s%14s%14s%12s' % ('', 'day 1, tool K', 'day 1, K', '60 days, K', 'peak heat day', 'days > 373 K', 'days > 400 K', 'end K') + '%14s%12s' % ('cold kW *', 'cryo MW *'))
    for n, f in first.items():
        log('   %-88s%16.0f%16.0f%16.0f%14.0f%14.0f%14.0f%12.0f' % (NAMES[n], f['T_first_day_tool'], f['T_first_day_inertia'], f['T_60_inertia'], f['day_of_peak_heat'], f['days_above_373'], f['days_above_400'], f['T_end']) + '%14.0f%12.1f' % (f['cold_kW_corrected'], f['cryo_MW_corrected']))
    log('   * the tool gives the bearing\'s cold coils 5 W/m2 whatever the cable\'s temperature (its reference temperature is the cable\'s own); here the 5 W/m2 is at 300 K and goes as T^4 (FORMULA).')
    sb = 5.670374e-8; T0, Tw = J0['plate_t_max_K'], J0['wall_temp_max_K']; x = J0['q_cryo_cold_max_kW']
    log('     The book\'s run has 33.3 kW at day 86, where the cable is near 300 K; on its first day, at 345 K, the bearing\'s part is 10 kW in the tool and %.1f kW by this.' % (10 * (T0 ** 4 - 77.4 ** 4) / (300.0 ** 4 - 77.4 ** 4)))
    jsave(dict(rows=rows, first=first), 'partB.json')
