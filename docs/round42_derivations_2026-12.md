# Round 42 derivations: the sled's bearing with attraction, with repulsion, or with both

Formulas Z1 to Z9 for `docs/round42_sled_ems_and_eds_2026-12.md`. Tool: `tools/round42_sled_ems_eds.py`. Every figure in the report that is marked FORMULA comes from one of these, worked on figures that a run or the book gives.

Symbols used throughout: x is along the track, y is across the gap between the magnets and the track, z is the direction the bearing holds in (toward and away from the Earth). v is the sled's speed over the casing. mu0 is 4 pi x 10^-7 H/m. "Push" and "pull" are forces on the magnets.

## Z1. The loads

The net outward acceleration of anything that rides on the casing at the speed v over it is

    a(v) = (v + v_casing)^2 / R - g_local

with the casing's own speed in space v_casing = 516.1 m/s, R = 7,078,137 m and g_local = 7.956 m/s2 (`ring_altitude.py`). It is negative (toward the Earth) below v = 6,988 m/s and positive above it. The report does not use this formula directly: it reads a(v) from the series of the design launch (`lsm_simulation.py`), which holds the same expression. The load on a meter of track is the mass on that meter times a(v).

## Z2. A wave of field that moves over a conducting sheet

**The source.** Take magnets whose field repeats along the track. Any such row is a sum of waves, each a sheet of current K cos(k x) (A/m) at y = 0, with k = n pi / tau for the pole pitch tau and n odd. In free space the wave's vector potential below the sheet is A = (mu0 K / 2k) exp(-k y) cos(k x), so both components of its field have the size

    B(y) = (mu0 K / 2) exp(-k y)

and the field vector turns as x advances. Its size is the same all along the track.

**The sheet.** A conducting sheet of resistivity rho lies from y = g to y = g + t. In the sheet's own frame the wave moves at v, so every quantity goes as exp(i(k x - omega t)) with omega = k v. Inside the conductor the potential obeys a'' = gamma^2 a with

    gamma^2 = k^2 - i mu0 k v / rho

and outside it a'' = k^2 a. Matching a and a' at the two faces gives what the sheet sends back toward the magnets, as a multiple Gamma of the arriving wave at the near face:

    Gamma = (k^2 - gamma^2) tanh(gamma t) / [ (k^2 + gamma^2) tanh(gamma t) + 2 k gamma ]

For a very thick sheet this is (k - gamma) / (k + gamma). For a perfect conductor Gamma = -1: a mirror.

**The force.** The returned wave at the magnets is Gamma (mu0 K / 2k) exp(-2 k g) exp(k y). The force on the source current, averaged over time, for each square meter:

    push away from the sheet = (B_g^2 / mu0) (-Re Gamma)
    drag                     = (B_g^2 / mu0) (Im Gamma)

where B_g = (mu0 K / 2) exp(-k g) is the size of the magnets' own field at the sheet's near face. A row of magnets is the sum of this over its waves. A perfect mirror pushes with B_g^2 / mu0: 0.8 MPa for 1 T.

**Thin and slow.** For k t much less than 1, Gamma = i s / (1 - i s) with s = v / w and w = 2 rho / (mu0 t). Then push = v^2 / (v^2 + w^2) of the mirror's and drag = v w / (v^2 + w^2) of it, so drag / push = w / v. The ratio w / v is the thin-plate result of Reitz (1970) as reported by Kraftmakher (2008). Reitz's lift for a single pole has a different form, 1 - w / sqrt(v^2 + w^2); the form here is for one wave. For aluminium, w = 4.5 m/s at 10 mm and 9.0 m/s at 5 mm.

**Thick and fast.** When the skin depth delta = sqrt(2 rho / (mu0 k v)) is much less than t and than 1 / k:

    drag / push = k delta

This is the book's Equation 7.1. It falls as one over the root of the speed and of the pole pitch. The heat that a pass leaves on a square meter of sheet is the drag on that square meter times the length of the magnets that pass.

**The face of the sheet.** A thick plate that takes Q (J/m2) evenly over a time t at its face warms there by 2 Q / sqrt(pi t k_th rho_m c), the standard result for a half-space with a steady flux at its surface.

**Checks (Part CHK).** The formula for Gamma against a finite-difference solve of the same equation on 40,001 points: 0.1% or better. The thin, slow ratio against w / v.

**What it leaves out.** The sheet's edges, the magnets' ends, and any change across the track.

## Z3. Shorted circuits in the track

**Circuits.** Each coil of the track is a closed circuit of inductance L and resistance R, with mutual inductance M_j to the coil j places away. Every loop is taken as a rectangle of straight filaments. The mutual inductance of two parallel straight filaments, from a1 to b1 and from a2 to b2, a distance d apart, is Neumann's integral in closed form:

    M = (mu0 / 4 pi) [ F(b2 - a1) - F(b2 - b1) - F(a2 - a1) + F(a2 - b1) ],   F(u) = u asinh(u / d) - sqrt(u^2 + d^2)

Two rectangles in parallel planes have the sum of this over their parallel sides, with the sign of the currents. A conductor's own sides use the geometric mean distance of its section, 0.2235 (a + b) for a bar a by b.

**The flux from the magnets.** A magnet is a rectangle of filaments with NI ampere-turns. Its winding is wm wide and wmy thick, and is taken as four filaments. The flux through a coil from a long row of magnets, alternating every tau, is the sum of the mutual inductances times NI with alternating sign: Phi(s, z), where s is the row's position along the track and z its height above the coil's middle line.

**A long row passing.** Coil j sees what coil 0 saw a time j p / v earlier (p is the coil pitch). So for the n-th wave in time, of angular frequency n omega with omega = pi v / tau, every coil's current has the same size and the phase steps by phi = n pi p / tau from one coil to the next. The circuit equation for that wave is

    (R_n + i n omega L_n) I_n = -i n omega Phi_n,     L_n = L + 2 sum_j M_j cos(j phi)

where Phi_n is the n-th Fourier coefficient of Phi(s). The mean force on the magnets, for each coil, is

    force along z = sum_n 2 Re( I_n conj(dPhi_n/dz) ),      heat = sum_n 2 |I_n|^2 R_n,      drag = heat / v

Divided by the coil pitch these are forces on each meter of magnets.

**Fast.** When n omega L is much more than R, I = -Phi / L: the current follows the flux at once and the coil keeps the flux out. The force is then -(1/2L) d<Phi^2>/dz, which does not depend on the speed. The drag is the heat over the speed and falls as 1 / v.

**Null flux.** A figure-eight coil is two loops joined in opposition, so Phi = Phi_upper - Phi_lower, which is zero when the magnets are level with the coil's middle line. Off the middle line by z, Phi goes as z, the current goes as z and the force back toward the middle line goes as z: a spring. Drag over push is z R / (L v) times a number of order one: it is small when the magnets are near the middle line.

**A ladder.** Two rails joined by a rung every p. Cell j carries a loop current I_j. A rung is shared by two cells and carries I_j - I_(j+1), so the resistance a wave sees is

    R_n = R_rails + 2 (1 - cos phi) R_rung

The inductances are those of the cells as rectangles. A ladder is null-flux when each magnet is split into two windings with opposite currents, one above the other: level with the ladder's middle line their fluxes through a cell cancel.

**Checks (Part CHK).** The wave-by-wave solution against a run in time of a short row of magnets passing a row of coils, with the full matrix of inductances: within 1% for separate coils and for a ladder. Against the measured lift and drag of the SCMaglev at the Yamanashi test line (Fujimoto et al. 2000): reported in Part CHK with what had to be assumed.

**What it leaves out.** The rounded corners of real coils, the skin effect inside a conductor unless asked for, the eddy currents in the wall and in the magnets' cryostats, the magnets' ends.

## Z4. Windings with no iron

**A row of windings.** Coil sides wc wide and dc deep, every tau, with alternating currents NI. The n-th wave of their current as a sheet is

    K_n = (2 NI / tau) sin(u) / u,   u = n pi wc / (2 tau)

and at the distance y from the windings' faces the field of that wave has the size

    B_n(y) = (mu0 K_n / 2) [ (1 - exp(-k dc)) / (k dc) ] exp(-k y)

Inside the winding, at the depth y below the face (y negative), the two components are (mu0 K_n / 2 k dc) [exp(-k(y + dc)) - exp(k y)] cos(k x) and (mu0 K_n / 2 k dc) [2 - exp(-k(y + dc)) - exp(k y)] sin(k x). The largest field in the winding is found on a grid of points.

**A magnet as a rectangle in three dimensions.** The largest field in the winding of a racetrack magnet in a row, with its neighbours and the row on the other face of the wall, is the Biot and Savart sum over straight filaments (24 to a winding), looked for at the middle of the long bars and of the upright bars, between the filaments. The sharp corners of the model are not looked at; real coils have round ones.

**The tape.** n = NI / (0.5 I_c(B_peak)) tapes of 12 mm, at half of their limit at the largest field in the winding (Chapter 7's rule for a requirement), filling half of the winding. Mass: the tape, the same again for formers and cryostat, and 15% for carriers, as round 37.

**A saturated steel rail.** Steel that is saturated carries a magnetization J_s / mu0 that points along the field. The force on a volume of it is (J_s / mu0) grad |B|. For a rail from y = c to y = c + t under the windings:

    pull on a square meter = (J_s / mu0) [ <|B|>(c) - <|B|>(c + t) ]

with <|B|> the mean size of the windings' own field along the track. It grows with the field, not with its square. It holds once the rail is saturated through.

**Checks (Part CHK).** The largest winding field against the field solver in round 40's sixteen runs: within 3%. The pull against the same runs at their largest current (7 to 11 T in the winding): within 7% in fourteen of them, 14% at worst. Below about 4 T the rail is not saturated through and the formula is too high.

## Z5. Sizing a wall of circuits, and the spring it makes

**The rule.** The push back of the circuits against the offset z rises to a largest value and then falls. The magnets' current is the least for which that largest value is 1.25 times the load (the same margin as round 37's rating over requirement). All forces go as NI^2, so one solve at 1 MA-turn gives the current.

**The load** on a meter is (craft on a meter + 355 kg of sled + the magnets) x a.

**The wall.** The circuits are pulled along the wall's height with the whole load. A wall of thickness t carries F on a meter of track at the stress F / t. The allowable is round 37's carbon fibre figure, 633 MPa, with a further 3 for joints and holes.

**The spring.** Stiffness k = d(push)/dz at the place where the magnets ride. The loaded sled bounces at f = sqrt(k / m) / (2 pi), with m the mass on a meter.

**Damping.** In the fast limit the current is -Phi / L at every moment, so the force depends on where the magnets are and not on their speed across the track. The part that depends on that speed comes from the resistance and is of the order of R / (omega L) of the spring force. The sign is not worked out here. The literature gives it as small and negative above a few meters a second (Rote and Cai 2002; He, Rote and Chen 1994).

**A launch's heat at one place.** The sled passes a place once in each lap. The heat of a pass is the circuit's heat (W) times the time the craft's magnets are over it, 240 m / v. The passes are read from the launch's own series.

## Z6. Attraction with repulsion: when the pair holds itself

Let the gap g be the sled's height over the casing. Attraction pulls the sled toward the casing with F_a(g), which falls as g grows. Repulsion pushes it away with F_r(g), which also falls as g grows. The craft pulls outward with the load W. In balance F_a = W + F_r.

Move the sled outward by dg. The net force back toward the casing changes by (dF_a/dg - dF_r/dg) dg. The pair holds itself when that is positive:

    |dF_r/dg| > |dF_a/dg|

**Attraction magnets with iron poles** (round 40's field runs): dF_a/dg = -c F_a / g with c = 0.74 (current held) or 0.44 (winding closed on itself).

**Repulsion from a sheet at speed:** F_r goes as exp(-2 k g), so |dF_r/dg| = 2 k F_r.

With F_r = x W the condition is 2 k x > (c / g)(1 + x), so

    x > (c / g) / (2 k - c / g)

and there is no such x unless 2 k > c / g: the push magnets' pole pitch has to be less than 2 pi g / c.

**Null-flux circuits** add stiffness k_n and no force at the middle line. The condition is k_n > c W / g.

**How fast it runs away with no keeper.** The error grows by e in sqrt(m / |k|). For iron poles that is sqrt(g / (c a)). For windings with no iron over a saturated rail the pull goes as exp(-k g) (Z4), so the wrong-way stiffness is k F and the time is

    sqrt(1 / (k a)) = sqrt(tau / (pi a))

which depends on the pole pitch and not on the gap.

**What can follow it.** Round 37's rule: the control acts within a quarter of that time. An actuator of bandwidth f answers in about 1 / (2 pi f).

## Z7. One set of magnets for both

**Poles along the track over a sheet.** The field at a place on the track is steady while the magnets pass, so nothing is induced after the front has gone by. The currents the front starts flow across the track with the pole pitch p_e, and in a thin sheet they die out in

    mu0 t / (2 k rho),  k = 2 pi / p_e

**Poles alternating along the track over a steel rail.** The rail sees the frequency v / (2 tau). Round 37 found 31 microseconds for the flux to fill a 0.35 mm sheet of the rail.

## Z8. The ripple that separate circuits make at the magnets (an estimate)

Circuits every p look, from the magnets, like the smooth sheet of current that pushes on them plus a pattern that repeats every p. The pattern passes the magnets at the frequency v / p.

**Separate coils.** The upright bars of two neighbours, a distance s apart, carry nearly opposite currents I. The first wave of that comb is a sheet of 2 (2 I / p) sin(pi s / p), so at the distance d

    B = mu0 (2 I / p) sin(pi s / p) exp(-2 pi d / p)

**A ladder.** One rung every p with the current I_rung: B = mu0 (I_rung / p) exp(-2 pi d / p).

**The heat** in a thick metal wall at the magnets, with skin depth delta at that frequency: (1/2)(B / mu0)^2 rho / delta on each square meter.

This is an estimate: one wave, straight bars taken as long, no account of how the wall's own currents screen what is behind it. Its use here is the exponent: the pitch has to be about half the distance or less.

## Z9. Heat into a cold magnet, hydrogen, and the power of jacks

**Walls.** 1 W on each square meter of cryostat and a quarter more for supports, the book's rule for the sled, kept for a colder cryostat with a shield (assumed).

**Struts.** With no iron the load is on the cold winding and has to cross to the warm frame. Struts of allowable stress S, length l and conductivity k_th carrying F: area F / S, heat (F / S) k_th (300 - 20) / l.

**Hydrogen.** Mass boiled = heat x time / latent heat. Latent heat 446 kJ/kg at the boiling point; the vapour takes 536 kJ/kg more on its way to 70 K (NIST Chemistry WebBook).

**The least work to take heat out.** (300 - T) / T joules for each joule at T: 14 at 20 K, 2.9 at 77 K.

**Jacks.** A jack that carries F and follows a wave of amplitude A at the frequency f moves at up to 2 pi f A, so its power at the peak is F x 2 pi f A.

## References

- J. R. Reitz, "Forces on Moving Magnets due to Eddy Currents", Journal of Applied Physics 41(5), 2067-2071 (1970). Not read; its thin-plate result is taken as reported by Kraftmakher.
- Y. Kraftmakher, "Maglev for students", European Journal of Physics 29, 663-669 (2008).
- J. R. Powell and G. T. Danby, "Magnetic suspension for levitated tracked vehicles", Cryogenics 11(3), 192-204 (1971). Record confirmed, text not read.
- J. L. He, D. M. Rote and H. T. Coffey, "Study of Japanese Electrodynamic-Suspension Maglev Systems", Argonne National Laboratory report ANL/ESD-20 (1994).
- T. Fujimoto, M. Aiba, H. Suzuki, T. Umeki and S. Nakamura, "Characteristics of Electromagnetic Force of Ground Coil for Levitation and Guidance at the Yamanashi Maglev Test Line", Quarterly Report of RTRI 41(2), 63-67 (2000).
- T. Murai, M. Iwamatsu and H. Yoshioka, "Optimized Design of 8-Figure Null-Flux Coils in EDS Maglev", IEEJ Transactions on Industry Applications 123(1), 9-14 (2003).
- R. F. Post and D. D. Ryutov, "The Inductrack Approach to Magnetic Levitation", Lawrence Livermore National Laboratory UCRL-JC-138593 (2000).
- D. M. Rote and Y. Cai, "Review of dynamic stability of repulsive-force maglev suspension systems", IEEE Transactions on Magnetics 38(2), 1383-1390 (2002). The Maglev '98 preprint was read.
- J. L. He, D. M. Rote and S. S. Chen, Argonne National Laboratory report ANL/ESD/TM-66 (1994).
- S. C. Wimbush and N. M. Strickland, "A public database of high-temperature superconductor critical current data", IEEE Transactions on Applied Superconductivity 27(4) (2017).
- C. Senatore, M. Bonura and T. Bagni, Superconductor Science and Technology 37, 115013 (2024).
- J. Wu and X. Yan, Journal of Vibroengineering 21(7), 1795-1809 (2019).
- NIST Chemistry WebBook, SRD 69, Thermophysical Properties of Fluid Systems.
