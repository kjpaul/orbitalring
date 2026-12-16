# Round 48: derivations

Formulas for `docs/round48_cryogens_and_lsm_stator_2026-12.md`, in three sets as the three parts of the round were worked: S for the stator (`tools/round48_stator.py`), Q for the cryogen loops, the loading place's coils, the sled's hydrogen and the factory (`tools/round48_cryogens.py`), and P for the lift and the hand-over (`tools/round48_loading_place.py`). Sources are numbered as in the report.

## S. The stator

Tool: `tools/round48_stator.py`. Lookups: `runs/round48_logs/lookup_stator.md` (T1 to T12). Each formula is either derived here from Maxwell's equations and Ohm's law, or cited. Symbols: mu0 = 4 pi x 10^-7 H/m; x runs along the track, y across it (through the stator's face and through the ladder's wall), z up the wall.

### S1. A turn's cross-section run in time (SIM)

A turn of the stator is 30 tapes soldered face to face. The tapes are joined along their whole length, so they share one voltage and are free to share the turn's current between them in any way. Seen end on, the turn is a bar 3.2 mm (through the tapes' faces, direction u) by 3.0 mm (across the tapes' width, direction w). The bar is cut into N elements that all run along the turn. Element i carries the current I_i.

Along the turn the electric field in element i is

E_i = - sum_j M_ij dI_j/dt - dA_i/dt + U

M_ij is the mutual inductance for each meter of two long parallel elements, - (mu0 / 2 pi) ln r_ij (S2). A_i is the vector potential of the outside field at the element, A = B_u w - B_w u for a field with the part B_u through the faces and B_w along them. U is the voltage on each meter of the turn, the same for every element because the tapes are joined. The tape's own law ties E_i to I_i (S3), and the elements' currents add up to the turn's current:

E_i = E_c sign(I_i) (|I_i| / I_c,i)^n,   sum_i I_i = I(t)

These are N + 1 equations for the N currents and U. They are stepped in time with the backward Euler rule (120 steps in a cycle) and solved at each step by Newton's method. The heat in a step is sum_i I_i E_i dt. The run starts with no current in the bar and lasts two cycles; the heat of the second cycle is the figure. A start with current already in the bar leaves a current frozen in its middle that no later cycle removes, and gives a wrong answer (found in testing).

This is the method of round 44's `Section` and `run_pass` (round 44 derivations R2, R3), with the turn's current alternating in place of held, and with two parts of the outside field, each with its own phase. It is written new here because round 44's class is tied to the floor's winding.

### S2. The inductance of two elements

For two long parallel filaments a distance r apart the mutual inductance for each meter is - (mu0 / 2 pi) ln r plus a constant that drops out, because the currents and their return are fixed by the constraint. Each element is a small rectangle, not a filament. The bar is cut into 14 by 14 elements whose edges lie at d / 2 x (1 - (1 - tau)^2), with tau running evenly from 0 at the middle to 1 at the surface. That makes the elements thin at the surface (33 micrometers) and wide in the middle (0.42 mm). They have to be thin there: at the release the turn's current flows in a skin of less than 0.1 mm, and equal elements of 0.25 mm lose its heat altogether (the checks). An element's inductance with another is the mean over 3 x 3 points in each (2 x 2, or more along the longer side, for the equal elements of the checks); for the same point pair of the same element the distance is the geometric mean distance of a rectangle from itself, 0.2235 (a + b) for sides a and b. That constant is the one the repository uses (round 11, `flux_per_turn_unit`; round 44, `Section`), from Grover's tables as cited there. It was not looked up again.

### S3. The tape in the bar

Each element holds its share of the 30 tapes. Its critical current is that share of a tape's critical current at the field through the tapes' faces where the element lies. The tape is a measured one (T5: a 12 mm tape, 20 to 77.5 K, 0 to 1 T across the tape), scaled to 3 mm by its width. The field through the faces at an element is taken once, before the run: the bar's own field at the peak of its current, with the current spread evenly, and the swing of the outside field, added as the root of the sum of squares. The field along the faces is taken not to lower the critical current [ASSUMED; the low bound, with the whole field counted as if it were across the tape, is run once for comparison]. For the measured tapes of the shared module (the item on the measured tapes) the whole field at the element is used, with its angle from the tape's normal, theta = atan(B along the face / B through the face), and the lower of the tape's currents at + theta and - theta, because the field alternates and some tapes are grown tilted. The assumption about the field along the faces is then not needed. E_c is 10^-4 V/m, the criterion of the measurements. The exponent n is 20 at the launch's own frequency (T8: 15 to 25 at 65 to 77.5 K and 0.2 to 1 T).

### S4. The critical state from a voltage law

The formulas of T1 (Norris, Brandt and Indenbom, Bean's slab) are for the critical state: wherever the field is changing the current density is exactly the critical one, whatever the rate. A voltage law with a finite exponent is not that. At a slow rate the electric field is far below E_c and the tape carries less than its critical current; at a fast rate it carries more. To get the critical state from the run, the exponent is set to 100 and the period is chosen so that the electric field where the heat is made equals E_c. A first run of one cycle at a period of 20 s gives the mean of |E| weighted by the heat, E_eff = sum I E |E| dt / sum I E dt. All the electric fields of a slow run go as one over the period, so the period is then set to 20 s x E_eff / E_c and the run is made. This is `Bundle.run_cs`. With it the tool comes within 1 to 7 % of the formulas where the field fills the conductor, and reads 5 to 32 % high where it enters only part of it (the checks, `partB1_checks.txt`). The cause is the finite exponent, not the elements: with 160 elements across a strip in place of 80 the answer is the same, and with exponents of 20, 40 and 100 the run reads 39, 23 and 13 % above Norris's strip. A steeper law than 100 was not run. For the bar, 10, 14 and 20 elements each way (thin at the surface) give the same heat to 4 %.

### S5. What a turn sees, and from a cycle to a launch

The winding has three regions (rounds 11 to 13, `tools/round13_stator_table.py`): the active sides that cross the track (2 m of each 10 m), the end runs along the track in flat bands set 1 m behind the face (6 m), and the legs between (2 m). For each region and each state of the launch s = 5 km/s / v (1 below 5 km/s), rounds 11 to 13's model gives the outside field at the tapes: the winding's own as an even sheet of current, and the sled's field coils' by Biot and Savart. Those are taken as they are (the hidden part `_M12` runs that model), with one change: the even sheet's field through the faces of an active side's tapes is left out, because it is the turn's own field smeared out, and the run of S1 makes the turn's own field itself.

Phases. The sheet's current at a tape is K cos(theta). The thrust is (1/2) K B0 sin(delta) on each square meter with delta = 60 degrees, so the sled's field through the stator's face is B0 cos(theta - 30 degrees). Its part along the track is a quarter cycle from that. The winding's own field through its face is a quarter cycle from its current, and against the sled's (the demagnetizing sense, as `lsm_physics.calc_coil_voltage` has it). In the end bands the turns of three phases lie side by side; the band's own field is taken in step with the turn's current [ASSUMED].

From a cycle to a launch. A meter of track on one side of the stator holds 24.74 turns in each coil side. With q_r(s) the heat of a cycle for each meter of turn in region r,

q(s) = 24.74 x (2 q_act + 6 q_end + 2 q_leg)   J for a meter of track and a cycle

A meter of stator sees L_active / (2 tau) = 9,750 / 12 = 812.5 cycles while the sled passes, at any speed. So one pass leaves 2 sides x 812.5 x q(s) on a meter of ring, and the stator under the sled makes heat at the rate

P(v) = q(s) x v / (2 tau) x 2 x 9,750 m

P is summed over the speeds and times of lsm_simulation.py's own run of the launch and of the braking. q(s) is run at four values of s for the 70 K case of Part B, and taken between them as a straight line of its logarithm against the logarithm of s. Every other case (another temperature, another tape, another number of tapes) is run at the two ends, 5 km/s and 30 km/s; between them each region's ratio to the 70 K case is taken as a straight line of its logarithm against the logarithm of s. `lsm_physics.calc_stator_heat_strip` does the same with its own table.

### S6. Fewer tapes when colder

At a lower temperature, or on a better tape, each tape carries more. "Tape cut" means the number of tapes in a turn by the repository's rule for the stator: the worst tape of the turn at half of its limit in the field it sits in, in the active side at full current. The worst tape is the one at the bar's edge, where the bar's own field goes through its face. The bar is thinner with fewer tapes (0.107 mm for each), so its own field at the edge is stronger, and the count is found by bisection with that in it (S3), to half a tape. `layers_for`. On the looked-up tape at 70 K the rule gives the 30 tapes the ruled stator has. On the Theva AP tape from its full dataset it gives 34. For a bar of fewer than three tapes the elements across its thickness are cut from eight layers to four; with eight the run did not settle (the tool counts the steps that do not settle, and a row with any is marked).

The temperature at which a turn reaches its limit is read at the temperatures the database measured at: the turn's limit is worked at each of them upward from the working temperature, and the crossing with the turn's current is taken on a straight line of the logarithm of the limit against temperature between two of them.

### S7. A whole thin sheet under a traveling field

A sheet of sheet conductance G (thickness over resistivity, in siemens) lies in the plane of x and z. A field through it, B cos(k (x - v t)), travels along it. The electric field in the sheet is v times the whole field through it, and the sheet's current for each meter is K = G v (B + B_self). A sheet current K sin(k x) makes a field through its own plane of size mu0 K / 2, a quarter wave from the current. In phasors, K = G v B / (1 + j v / w) with w = 2 / (mu0 G). The heat on each square meter is |K|^2 / (2 G), and the drag is that over v:

drag = (B^2 / mu0) (v / w) / (1 + (v / w)^2)   N/m2,   w = 2 rho / (mu0 t)

It is largest at v = w, where it is B^2 / (2 mu0), and it does not depend on the pole pitch. This is round 45's derivation L6 and its `sheet_drag` (written there with the root-mean-square field, 2 B_rms^2 for B^2). It holds while the sheet is thinner than its skin depth.

The field through the stator's face is the sum of two waves that travel together: the sled's field coils' (B0) and the winding's own (mu0 K1 / 2), with the load angle between them, against each other: B^2 = B0^2 + Bs^2 - 2 B0 Bs cos(delta).

### S8. A sheet cut into pieces

A strip of width b and sheet conductance G in a field through it that changes at the rate dB/dt, with the strip narrow beside the pole pitch. The current flows along the strip and back, K(u) = G u dB/dt at the distance u from the strip's middle line (Faraday's law round a loop from -u to u). The heat on each square meter is the mean of K^2 / G over the width, G (dB/dt)^2 b^2 / 12. For B cos(omega t) the mean over a cycle is

p = G omega^2 B^2 b^2 / 24   W/m2

The same holds for squares of side b to within a factor near one. By volume it is (pi^2 / (6 rho)) (B b f)^2, which is the strip formula of Sumption, Collings and Barnes (round 44 lookup S9), so the two agree. It holds while the piece's own field is small, that is while v is far below the w of S7 taken with b in place of the pole pitch.

### S9. A thin tube across an alternating field

A tube of radius r and wall t, resistivity rho, with a field B cos(omega t) across it. Faraday's law round the loop made by two lines along the tube at the angles phi and - phi gives the electric field along the tube, E = omega B r sin(phi) at its peak. The heat for each meter is the integral of E^2 t r / (2 rho) round the tube:

p = pi omega^2 B^2 r^3 t / (2 rho)   W/m

The turn's own current inside the tube makes a field that goes round the tube and drives no such current.

### S10. The bearing's magnets at the stator

Each magnet's winding is taken as straight filaments round its rectangle, split in two along its height as round 42 has it, on both faces of the wall, 61 poles along the track with the current's sign turned from pole to pole. The field at a place is the sum of the filaments' fields by Biot and Savart (round 42's `b_seg`). Round 45's `field_yz` is the same sum over 9 poles; at several meters from the wall 9 poles leave an end effect, so 61 are used here. The swing of each part of the field is its largest value along one period of the poles.

The field alternates at v / (2 x 2 m), three times the stator's frequency. Its heat in the tape is run (S1) as a second outside field at three times the frequency on top of the turn's current and the other fields, for four swings, and the added heat for each cycle of the stator's current is read off. On each pass a turn is under the spacecraft's 240 m of magnets for 240 / 12 = 20 of its cycles and under the rest of the sled's for 793.

### S11. The ladder in a field that is the same over its height

Two rails a height h apart, joined by rungs. Let I(x, t) be the current in the upper rail (the lower carries - I), so the rungs carry - dI/dx for each meter. Round a cell of length dx, Faraday's law with the rails' and rungs' resistance gives

- d/dt (B h + L' I) = 2 r' I - rho_g d2I/dx2

r' is a rail's resistance for a meter, L' = (mu0 / pi) ln(h / g) the inductance for a meter of the pair of rails (g a rail's geometric mean radius, 0.7788 of its radius), and rho_g a rung's resistance times the rungs' pitch. For a wave B cos(k x - omega t) with omega = k v:

|I| = omega B h / sqrt((2 r' + rho_g k^2)^2 + (omega L')^2),   heat = (1/2) |I|^2 (2 r' + rho_g k^2)   W for a meter of ladder

Above a few tens of meters a second the second term in the root is far the larger, and |I| = B h / L': the ladder keeps the field's change out of the strip between its rails. The heat is then the same at every speed for the same field. The two-wire inductance holds because the wave (12 m) is long beside the rails' spacing (0.25 m).

### S12. The insulation's leak against the warm wall

The LHC's formula for N foils between walls at T1 and T2 (T2: Parma 2014, Eq. 30):

q = beta / (N + 1) (T1^4 - T2^4) + alpha / (N + 1) (T1 + T2) / 2 (T1 - T2),   beta = 3.741 x 10^-9, alpha = 1.401 x 10^-4,   W/m2

Round 44's measured figures (1.0 W/m2 from 300 K to a wall at 50 to 75 K through 30 foils; 0.05 W/m2 from such a wall to the cold; 1.2 W/m2 from 290 K straight to the cold) are kept, and scaled by this formula's own ratio q(T_wall) / q(300 K). The formula gives 1.17 W/m2 for 300 K to 70 K, so it is a little above the measured figure; only its ratio is used.

### S13. The straps

The stator pushes the sled along the track with F and is pulled across the gap with F / tan(delta) (round 43's Q5), 83.3 MN and 48 MN over the 9,750 m. With round 44's 1.25 and its looked-up strap (a quarter of 1,100 MPa, 0.30 m long, conductivity summed along the band, C11) the straps are 0.5 cm2 on each meter of ring. Their leak is taken to go as (T_wall - 70 K) / 230 K [ASSUMED straight].

### S14. The leads

Each coil has its own inverter (Table 9.5) and so its own pair of leads from warm to cold. A conduction-cooled lead at its best brings Q = I sqrt(L0 (Th^2 - Tc^2)) to its cold end, L0 = 2.44 x 10^-8 W ohm / K^2 (T6: Ballarino 2014, as read by the lookup helper from a damaged page; it gives the page's own 45 W for a kiloampere from room temperature to 77 K). With no current in it the same lead brings 0.62 of that (T6: one worked lead). So for each meter of ring

leads = coils on a meter x 2 x 45 W/kA x I_rated x 0.62 x sqrt(T_wall^2 - 77^2) / sqrt(300^2 - 77^2)

I_rated is the coil's rms current (1,476 A) or a share of it. A coil carries current only while the sled is over it, 0.3 to 50 seconds in a launch, so a lead might be rated for a fifth of the current and run above its rating for those seconds [ASSUMED: no source was found for leads rated this way; T6 has only that leads for pulsed duty are made thicker at the top]. From 77 K down to a winding at 20 K the same law gives 11.6 W for a kiloampere at the rated current.

### S15. Eddy currents in the tape's metal and its solder

`lsm_physics.calc_stator_heat_strip` has pi^2 f^2 w^3 G b2 / 6 for each meter of track, the strip formula of S8 for a tape of width w whose metal has the sheet conductance G = 731 siemens (80 um of Hastelloy and 2 um of silver), with b2 the tape's length times the mean square of the field through its face. The looked-up resistivities agree with the ones used there (T4: Hastelloy C 1.24 micro-ohm m; silver 2.7 nano-ohm m, ideal). The solder between the layers is not in it. A layer of 27 um of tin-lead solder at 3.7 x 10^-8 ohm m (T9) has 721 siemens, as much again. So the term is multiplied by 1 + 721 / 731 = 1.99. It takes the field through every tape whole. In the bar the superconductor keeps most of that field out of the inner tapes, so the figure is the high side.

### S16. The sled's field coils on a tape

No tool sizes the sled's motor field coils. For the table of measured tapes they are sized by formula. Round 12's model gives the ampere-turns of a pole (147,144 for 0.10 T at the stator, in 13 loops) and the ampere-meters of conductor on each meter of sled (285,744 on each side). A loop is taken as a pack one 12 mm tape wide [ASSUMED]. The field of a flat pack of width w carrying NI at its own faces is mu0 NI / (2 w), from Ampere's law round the pack, 0.59 T for 11,319 A-turns. Each tape is put at half of its limit at that field, with the lowest critical current over all angles, because the angle of the field at the coil's tape is not worked out. The tape on each meter of sled is then 2 x 285,744 / (0.5 Ic) meters, at 8.5 g for a meter of 12 mm tape.

## Q. The cryogens

Tool: `tools/round48_cryogens.py`. Looked-up figures: `runs/round48_logs/lookup_cryogens.md` (G1 to G21), `runs/round44_logs/lookup_cryo.md` (C..), `runs/round45_logs/lookup_cold.md` (K..). Each formula is either derived here from a stated starting point or cited. The tool's checks of these formulas on cases with known answers are in `runs/round48_logs/partCHK_checks.txt`.

Symbols used more than once: L_ring the ring's length, 44,473 km (`ring_altitude.py`); T temperatures in kelvin; h enthalpy and s entropy for a kilogram; h_fg the heat that boils a kilogram.

---

### Q1. The cryogen that fills a loop

A loop whose liquid has the cross-section A (m2) along a length L holds the mass

    m = rho x A x L

with rho the liquid's density at the loop's temperature and pressure (G1 for nitrogen, G2 for parahydrogen, both under 0.3 MPa). For each meter it is rho x A. This is the definition of density. A is one setting in the tool (`R48_CHANNEL_M2`), and every mass of Part C item 3 goes in proportion to it.

### Q2. The make-up for leakage

If a share x of the fill is lost in a year, the make-up is x x m in a year and x x m / 365.25 in a day. x is not derived. It is taken from the LHC's helium record (G7: 0.30, 0.25, 0.16) and from two ASSUMED cases (0.10, 0.01).

### Q3. The fill as a store of heat

A site's length of loop, L_site, holds m_site = rho x A x L_site. Heat Q put into it with no plant running warms it from T0 to T1, where

    m_site x [h(T1) - h(T0)] = Q

with h the liquid's enthalpy from the looked-up table (G1, G2). The tool steps T1 up in 0.005 K until the left side reaches Q. The room the fill has before a limit T_top is m_site x [h(T_top) - h(T0)]. For nitrogen T_top is 77 K. For hydrogen under 0.3 MPa it is 24 K, a little under its boiling point there, 24.566 K (G2). This is the first law for a liquid at constant pressure. It leaves out the heat that the tape, its formers and the cold box take up themselves, so the true warming is less.

### Q4. The leak through multilayer insulation against the two wall temperatures

Cited (G3, Parma 2014, Eq. 30), for N reflective layers between a warm wall at T1 and a cold wall at T2:

    q = [B / (N + 1)] (T1^4 - T2^4) + [A / (N + 1)] [(T1 + T2) / 2] (T1 - T2)        W/m2

with B = 3.741e-9 and A = 1.401e-4 as measured for the LHC's shield blankets, N = 30. The first term is radiation between the layers. The second is conduction through the spacers, with a conductivity that rises with the mean temperature.

Round 44 carries the LHC's measured 1.0 W/m2 for 30 layers from 300 K to a wall at 50 to 75 K. For a warm wall at T_w in place of 300 K, with the cold side at T_c, the leak is taken as

    q(T_w) = 1.0 W/m2 x q_formula(T_w, T_c) / q_formula(300 K, T_c)

so the formula sets the ratio and the measurement sets the level. For the case with no shield, round 44's 1.2 W/m2 from 290 K is scaled the same way from 290 K.

Check: the formula gives 1.17 W/m2 from 300 K to 50 K (measured: about 1) and 1.04 W/m2 from 290 K to 1.9 K (Parma's text: 1.2). Radiation is 84% of the leak from 300 K to 70 K, so the leak goes nearly as T_w^4.

### Q5. A post's or strap's leak against its warm end

Fourier's law along a post of cross-section A_p and length L_p whose conductivity k changes with temperature:

    Q = (A_p / L_p) x integral from T_c to T_w of k(T) dT

The integral from T_c to 300 K is round 44's (K_INT, from Hust's band data, C11). For a warm end at T_w the tool adds the integral from 300 K to T_w of NIST's fit for G-10CR along the cloth (G5). That is negative when T_w is under 300 K. Above 300 K, where the fit stops, k is held at its 300 K value [ASSUMED].

Check: the fit summed from 77 to 300 K gives 143.2 W/m, from 20 to 77 K 17.0, from 20 to 300 K 160.3, which are round 44's looked-up figures.

### Q6. The least heat down a current lead against its end temperatures

Cited (G4, Ballarino 2014, Eq. 6), for a conduction-cooled lead of a metal that follows the Wiedemann-Franz-Lorenz law, with its shape chosen for the least heat at its current I:

    Q_min / I = square root of [L0 (T_H^2 - T_C^2)],      L0 = 2.45e-8 W ohm / K2

Check: from 300 K it gives 47.0 W for a kiloampere to 4.2 K and 45.4 to 77 K, against Table 1's 47 and 45. For a warm end at T_w the heat changes by the ratio of the two roots. The tool keeps the supply's end at 300 K, so the floor's lead heat is round 44's 45 W for a kiloampere whatever the casing's temperature.

### Q7. The cold budget of the floor at the loading place

Round 44's `cold_of()` rebuilt for the floor of its Part E, with the warm temperatures free. For one meter of a stretch of floor whose winding carries N_t tapes' worth of ampere-turns NI_t (round 44's `floor()` with its current held, sized for the weight q on that meter):

- Cold box: an under face W + 0.4 m wide and an upper face with the sides W + 0.4 + 0.6 m (round 44 Part C's 17.4 m2 for W = 8 m). Leak q(T_w) of Q4 on each, with its own warm temperature.
- Posts: the floor pushes the sled outward, so its winding is pressed toward the Earth onto the casing. The posts stand between the cold winding and the warm deck. Their cross-section on each meter is A_p = 1.25 x q / sigma, with sigma = 275 MPa (round 44: a quarter of 1,100 MPa) and their length 0.30 m [ASSUMED there]. Their leak is Q5.
- Leads: a pair for each 25 m of floor, each at 45 W for a kiloampere (Q6), for one turn's current I_turn = NI_t / N_t. This is round 44's rule. If the tape is slit so that there are x times the turns, I_turn and the lead heat fall by x.

With the winding in nitrogen (63 K or above) all three go to one level. Below that, the winding sits behind a nitrogen shield at 70 K. The box's 1.0 W/m2, the posts' stretch from 77 K to the deck (149 W/m summed, C11) and the leads go to the shield. The 0.05 W/m2 through the shield (C3) and the posts' last stretch from 77 K to the winding (K_INT_77) go to the winding. The compressor power is

    P = Q_70 x w(70 K) + Q_T x w(T)

with w the watts of compressor for a watt, by the book's rule (5% of the ideal against 400 K) or by round 44's looked-up plants (30% of the ideal at 70 K, 20.6% at 20 K), heat given up at 400 K.

If the tape is slit so that a turn carries a set current I_set, the lead heat is 2 x 45 W/kA x I_set / 25 m whatever the tape. The carried cold floors are slit for the currents of round 44's 70 K floor, 164 A under the spacecraft and 320 A under the rest.

Check: at 70 K with round 44's own tape file the tool gives round 44 Part E's 168 and 10.5 kg on a meter and 290 t, and with Part E's own count (16.4 m2 at 1 W/m2) its 178 kW.

### Q8. What a launch boils, and what a day boils

Heat Q_20 (W) into a bath of liquid hydrogen for a time t boils

    m = Q_20 x t / h_fg                       (the vapor let go cold)
    m = Q_20 x t / (h_fg + dh)                (the vapor warmed by dh on its way out, taking part of the leak with it)

with h_fg = 446.07 kJ/kg and dh = 536.0 kJ/kg to 70 K (K2). A shield that takes Q_s boils Q_s x t / h_fg of nitrogen, 199.18 kJ/kg (K1). These are round 45's V2. Q_20 and Q_s are round 45's `heat_in()` and do not change with the launch.

The time in flight is new here. It is the launch, the coast, and the braking. The launch and the braking are read from a run of `lsm_simulation.py`. The coast is round 44 Part E item 3's: the launch covers x_l and the braking x_b, so with no coast the sled would stop a share frac[(x_l + x_b) / L_ring] of a lap past the loading place. It coasts the rest of that lap at the release speed v before it brakes:

    t_coast = {1 - frac[(x_l + x_b) / L_ring]} x L_ring / v

For a sled kept cold for a day, t = 86,400 s.

Which heat. Q_20 and Q_s are taken from round 50's carried row for the sled's bearing magnets (`runs/round50_logs/sled_magnets_key.json`: 34.13 kW with no shield; 1.696 kW and 28.79 kW behind a shield), with round 45's `heat_in()` beside it (28.75, 1.37 and 24.18 kW). Which time. For the heaviest launch on one of round 50's sleds, the launch, the braking and their two distances are read from round 50's own run of `lsm_simulation.py` for that sled, and the coast formula above is put on those distances. For the other launches the times are this tool's runs on round 44 Part E's sled, which is 0.2% lighter loaded than round 50's carried sled.

### Q9. What new hydrogen takes

Water splits as 2 H2O -> 2 H2 + O2. For a kilogram of hydrogen:

    water  = M(H2O) / M(H2)       = 8.937 kg       (by the chemistry)
    oxygen = M(O2) / [2 M(H2)]    = 7.937 kg
    electricity = e_split + e_liquefy

with the molar masses of K3, e_split = 55 kWh/kg for plants as built (K10) and e_liquefy = 10 to 13 kWh/kg for plants as built, 6.5 in a design study, 3.9 at the least (K11 to K13, M10). Plants use 14.3 kg of water for a kilogram (K10). These are round 45's V8.

### Q10. The least work to make boiled hydrogen liquid again

A steady process that takes gas at (h, s) and gives liquid at (h_l, s_l), giving its heat up to surroundings at T0, needs at the least the difference in availability:

    w_min = T0 (s - s_l) - (h - h_l)

This follows from the first and second laws for a steady flow with heat given up only at T0. For vapor at the boiling point T_b, s - s_l = h_fg / T_b, so

    w_min = h_fg (T0 / T_b - 1)

With T0 = 300 K and NIST's parahydrogen (G2, K2; the liquid at its boiling point is the zero of h and s):

| Gas | s, kJ/kg/K | h, kJ/kg | w_min, kJ/kg | kWh/kg |
|---|---|---|---|---|
| Vapor at 20.271 K | 22.005 | 446.07 | 6,155 | 1.71 |
| Gas at 77 K | 36.50 (read between 70 and 80 K) | 1,061.4 | 9,890 | 2.75 |
| Gas at 300 K | 56.792 | 4,455.8 | 12,582 | 3.49 |

Check: the vapor's figure by the second formula is 6,156 kJ/kg. New hydrogen is normal hydrogen and has to be changed to para as well: 3.9 kWh/kg (K12). A plant that works at the same share of the least work as the plants that exist (11.5 / 3.9) [ASSUMED] takes 11.5 x 1.71 / 3.9 = 5.0 kWh/kg for cold vapor and 11.5 x 2.75 / 3.9 = 8.1 kWh/kg for gas at 77 K.

### Q11. A store kept with no boil-off

A store of volume V holds rho_l V of liquid (70.828 kg/m3, K2) and so N = rho_l V / m_launch launches, with m_launch from Q8. A leak Q_leak boils Q_leak x 86,400 / h_fg in a day if nothing is done. A refrigerator that takes Q_leak out at 20 K keeps it all, and draws Q_leak x w(20 K).

The leak of a store that boils V_dot liters a day (G11): Q_leak = V_dot x rho_l x h_fg / 86,400 s. For the old spheres at Launch Complex 39, 1,200 and 2,700 liters a day are 439 W and 987 W. For the new sphere, whose leak was not found, the old sphere's 439 W is taken 46% lower (glass bubbles, G12) and scaled by the surface, which goes as the volume to the power 2/3:

    Q_new = 439 W x (1 - 0.46) x (4,700 / 3,220)^(2/3) = 305 W        [FORMULA on looked-up figures; ASSUMED that the leak goes with the surface]

### Q12. A radiator

Stefan-Boltzmann law for a gray face that sees only space:

    P / A = epsilon x sigma x T^4,       sigma = 5.670374e-8 W/m2/K4 (the repository's constant)

One face is counted, and no sunlight or Earth heat is taken off, as in the book's Table 14.2. With epsilon = 0.9 and T = 400 K it is the book's 1,306 W/m2. Check: for the book's 33.3 kW of cold load the tool gives 3.14 MW of compressor and 2,429 m2, as Table 14.2 has.

### Q13. The compressor work for a watt, at any radiator temperature

A cold plant that takes heat out at T and gives it up at T_s, and reaches a share eta of the ideal (Carnot) figure, draws

    w = (T_s - T) / (T x eta)        watts for a watt

and gives up 1 + w watts at T_s for each watt it takes out. This is round 44's `ww()`, with T_s free. eta is looked up at 70 K, 40 K and 20 K (C4 to C7) for heat given up near 300 K. That it holds at other radiator temperatures is ASSUMED.

### Q14. The price of a hotter radiator

From Q12 and Q13, the radiator area for each watt taken out of the cold is

    a(T_s) = (1 + w) / (epsilon sigma T_s^4) = [1 + (T_s - T) / (T eta)] / (epsilon sigma T_s^4)

For T_s much larger than T x eta the bracket goes as T_s / (T eta), so the area goes nearly as 1 / T_s^3 while the compressor power goes as T_s. Raising the radiator from 300 K to 400 K takes 1.43 times the power from 70 K and leaves 0.44 of the area. A plant that gives its heat up hot is what Paul calls a heat pump, and this is what it buys.

### Q15. A winding sized on a measured tape

Round 44's `floor()` sizes a coil side that has to carry NI ampere-turns as

    n = sqrt(r) x NI / [0.5 x I_c(sqrt(r) x B)]

tapes of 12 mm. Here r = 1.25 is the load the pair of windings can give over the design load, and 0.5 is the share of the tape's limit that is used. B is the largest field anywhere in the winding at the design load (round 43's `Pair.fields()`): the winding's own field and the other winding's field on it, added as magnitudes. The coil side's depth follows from n, and B from the depth, so the two are found together by iteration. The tape's mass is n x 8.2 g for each meter of coil side, and the track's mass 2.3 times the tape's. All of that is round 44's and round 43's, unchanged.

What is new is I_c. It is

    I_c(B) = 1.2 cm x i_c(tape, T, B, angle)

with i_c in amperes for each centimeter of width from `tools/tapes_measured.py`, `source='measured'`: the Robinson database's measurement of one sample of that tape, read between its measured temperatures, fields and angles, and not a number outside them. With angle = None it is the lowest value over all measured directions of the field. That is the figure carried, because round 44's floor gives the tape a field and no direction. Round 44's `tape_for()` is replaced by this for the length of one call of `floor()` and put back.

The direction of the winding's own field is worked out apart, to say which way the truth lies. For a coil side of width w and depth d that carries a sheet current in harmonics K_n of wave number k_n, round 42's `winding_field()` has, inside the winding at the place x across the coil side and y through its depth (y from -d to 0),

    B_x = sum of [mu0 K_n / (2 k_n d)] cos(k_n x) [exp(-k_n (y + d)) - exp(k_n y)]            (along the coil side's width)
    B_y = sum of [mu0 K_n / (2 k_n d)] sin(k_n x) [2 - exp(-k_n (y + d)) - exp(k_n y)]        (through its thickness)

The tool keeps the two parts apart. For the heavy floor the largest field is 0.40 T, all of it B_y, at the edge of the coil side; the largest B_x anywhere is 0.19 T. For tapes that lie flat in the coil side [ASSUMED], B_y is the field across the tape, which is 0 degrees in the database's convention.

Check: with round 44's own tape (`Tape42(70, 'ap')`) the same code path gives round 44 Part E's 168 and 10.5 kg on a meter and 290 t. That tape function and the database's Theva AP sample agree to the digit where the file has a value, which is the lower of the across and the along value. Across the tape: 487.3, 406.8, 361.1 and 316.1 A for 12 mm at 0.3, 0.5, 0.7 and 1.0 T. Along it: 219.6, 169.3 and 110.1 A at 2, 3 and 5 T.

## P. The lift and the hand-over

Formulas P1 to P9 for `runs/round48_logs/section_loading_place.md`. Tool: `tools/round48_loading_place.py`. Every figure in the section that is marked FORMULA comes from one of these, or from rounds 42 to 45 (Z1 to Z9, Q1 to Q9, R1 to R7, L1 to L8), worked on figures that a run or the repository gives.

Symbols. x is along the track. z is toward the Earth, which at the loading place is toward the casing and its floor, measured from the place where the sled's magnets are level with the ladders' middle line. y is across the track, from the middle between the walls. s is the place along the sled, from its tail. v is the sled's speed over the casing. tau = 2 m is the pole pitch of the bearing's magnets, k_1 = pi / tau. mu0 is 4 pi x 10^-7.

### P1. The sled as a chain, and how it is stepped

**The pieces.** The sled is cut into pieces of the length ds (10 m; 5 m in one run). Piece i has:

- its frame's place z_i and its place across the track y_i,
- its magnets' carrier at z_c,i, tied to the frame by a spring k_2 and a damper c_2 (round 45's L8, round 43's Q9),
- the ladder's current under it, a complex number a_i (P3).

On each meter of piece i lie the frame's mass m_f (the sled's 355 kg, the floor's magnets, and 25,000 kg of spacecraft over the middle 200 m) and the carrier's mass m_c (the ladders' magnets).

**The equations**, for each meter of a piece, with g_E the weight for each kilogram (minus the launch's outward acceleration a_net(v), which is below zero under the orbital velocity):

    m_c z_c'' = m_c g_E - k_2 (z_c - z) - c_2 (z_c' - z') + F_lad
    m_f z''   = m_f g_E - F_floor - F_rest + k_2 (z_c - z) + c_2 (z_c' - z') + B_z
    (m_f + m_c) y'' = S_floor + S_motor - K_y y + f_control + f_push + f_friction + B_y

F_lad is the ladders' force on the magnets (P3), F_floor the floor's push outward (P6), F_rest the rests' push while the sled sits on them (P9), B_z and B_y the bending forces from the neighbouring pieces (P2), S_floor the floor's push off the middle (P6), S_motor the motor's own pull off the middle and f_control its push by control (P7), K_y the ladders' hold between a wall's two faces (P5).

**The spacecraft's stretch as one stiff body.** Where the 240 m under the spacecraft is taken as stiff, the pieces in it are held to one line: z_i = Z + Theta r_i, with r_i measured from the stretch's center of mass. The forces on its pieces are added up, F = sum of f_i and M = sum of f_i r_i, and

    Z'' = F / (sum of m_i),    Theta'' = M / (sum of m_i r_i^2)

give every piece's acceleration. The same is done across the track with y. The bending forces at the stretch's two ends are in f_i, so the stretch passes moments to the rest of the sled.

**The step.** Speeds first, then places, with the forces of the step's start (a step that neither feeds nor damps a plain spring). Step 0.5 ms; one run with 0.25 ms. One force is taken otherwise where it has to be: the damper between a carrier and a light frame (the heavy magnets' 20 m beyond each end of the spacecraft, and the whole 240 m when the sled is empty) is too strong for a step of 0.5 ms with the start's speeds, so there it is worked with the speeds of the step's end, J = c_2 (u + dt (a_c - a_f)) / (1 + dt c_2 (1 / m_f + 1 / m_c)), with u the carrier's speed against the frame and a_c, a_f their accelerations without the damper. The speed, distance and thrust are read from the launch's own series.

**Checks** (`partD3_checks.txt`). A mass on a spring: the period agrees to seven figures and the swing is unchanged after 20 s. A piece let go off the middle of a pushing floor: its doubling time is within 0.2% of ln 2 / sqrt(a k). Round 44's hand-over table: the same model, held to one meter with round 44's ladder, floor and damper, gives round 44's figures to 0.005 mm.

### P2. The frame as a beam

**Stiffness.** A frame with four chords at the corners of a box h deep and b wide, of the total chord area A and the modulus E, has

    E I_z = E A h^2 / 4  (bending toward and away from the floor),    E I_y = E A b^2 / 4  (bending across the track)

(round 37's V3 has E A' h^2 / 2 for two chords of A' each; this is the same thing). A is the chords' share of the frame's mass over the density.

**The chain's bending force.** With the pieces' places u_i (z or y), the curvature at piece j is (u_(j-1) - 2 u_j + u_(j+1)) / ds^2, and the moment there M_j = E I times that. The moment is nothing at the two free ends. The force on each meter of piece i is

    B_i = - (M_(i-1) - 2 M_i + M_(i+1)) / ds^2

This is a beam by finite differences. A chain that is moved or turned as a whole has no curvature and so no force: heave, pitch, sway and yaw cost nothing in bending.

**The reach.** A long beam on a hold of the stiffness k for each meter obeys E I u'''' + k u = q. Its own solutions go as exp(+-x / l) times sines of x / l, with

    l = (4 E I / k)^(1/4)

So a load on one place is carried by the hold within a few l of it and not further. Round 37's V3 uses the same length. Where l is short beside the sled, the sled's far parts cannot help a loaded part, whatever the frame's strength.

**Check: a free beam.** A beam with no hold and no load obeys E I u'''' = - m u''. A shape that swings as cos(omega t) has u'''' = beta^4 u with beta^4 = m omega^2 / (E I), so u = A cosh(beta x) + B sinh(beta x) + C cos(beta x) + D sin(beta x). No moment and no shear at x = 0 give C = A and D = B. No moment and no shear at x = L then give two equations for A and B,

    A (cosh - cos) + B (sinh - sin) = 0,    A (sinh + sin) + B (cosh - cos) = 0     (all at beta L)

which have an answer other than nothing only if (cosh - cos)^2 = sinh^2 - sin^2, that is

    cos(beta L) cosh(beta L) = 1

The first root above zero is beta L = 4.73004 (the tool finds it by halving). The frequency is (beta L)^2 sqrt(E I / (m L^4)) / (2 pi). The check runs the chain from that shape and reads the frequency.

### P3. The ladder as one circuit, with the time its currents take

Round 42's circuit model (Z3) and round 45's ladder wave by wave (L1) both give the steady state: the magnets at a fixed offset, at a steady speed. In the lift and the hand-over the offset changes while the magnets stand or move slowly, so the currents' own time counts. This is the least model that has it.

**The circuit.** Take the ladder's first wave: every cell has the inductance L and the resistance R to that wave. The magnets' flux in the cell at the place x is Re[ Phi g(z) exp(i (k_1 x - theta)) ], where theta = k_1 x (the sled's distance), so theta' = omega = k_1 v, and g(z) is the flux against the magnets' offset, scaled so that g = z near the middle line (a split magnet's flux through a cell is nothing on the middle line and grows evenly with the offset). Write the cell's current as Re[ A exp(i (k_1 x - theta)) ]. The cell's equation L I' + R I = - (flux)' becomes

    L (A' - i omega A) + R A = - Phi (g' - i omega g)

where g' here means the rate of g in time, (dg/dz) z'. With the time t_c = L / R and the current written as an offset, a = A L / Phi:

    t_c (a' - i omega a) + a = - t_c ((dg/dz) z' - i omega g)                      (P3.1)

**The force.** The force on the magnets along z is the current times the change of the flux with z, averaged over a wave. With k_inf = Phi^2 / (2 L) for each meter:

    F_lad = k_inf Re(a) dg/dz       (toward the Earth; a push back when Re(a) has the sign opposite to g)

**The heat** is R times the current squared. In the one circuit it is (k_inf / t_c) |a|^2 for each meter. The real ladder has more waves than one and a resistance that differs between them, so the tool takes heat = D |a|^2 with D fitted to the wave-by-wave drag (drag x speed = heat). The drag on the sled is the heat over the speed.

**Steady state.** With z and v steady, (P3.1) gives a = i W g / (1 - i W) with W = omega t_c, so

    push back = k_inf g (dg/dz) W^2 / (1 + W^2),      |a|^2 = g^2 W^2 / (1 + W^2)

At full speed the push is k_inf g dg/dz, which is round 45's push curve P(z). So g is read from that curve: g(z) = sqrt(2 x (sum of P dz from 0 to z) / (the curve's slope at 0)). W = v / v_c with v_c = tau / (pi t_c). The tool fits k_inf and v_c to the wave-by-wave push at 2 mm from 3 to 300 m/s (`partD3_ladder.txt`): within 0.5% from 20 m/s up, 3 to 6% low below 10 m/s.

**Standing magnets.** With v = 0 and a slow movement, (P3.1) gives a = - t_c (dg/dz) z', and the force is - k_inf t_c (dg/dz)^2 z'. The ladder is a damper of

    c_0 = k_inf t_c

for each meter: the magnets moving through the standing ladder drive currents in it as a transformer would, and the currents brake the movement.

**Magnets that bounce while they pass.** Let z = Re[ e exp(i Om t) ] about the middle line at the speed v. (P3.1) is linear, with the two frequencies omega - Om and omega + Om in it. Solving for both and taking the force gives, for each meter of bounce, the push back

    H(Om) = k_inf [ 1 - b / (b^2 + W^2) ],     b = 1 + i Om t_c                     (P3.2)

Its real part is a spring and its imaginary part over Om a damper. For a bounce that is slow beside 1 / t_c:

    spring = k_inf W^2 / (1 + W^2),      damper = k_inf t_c (1 - W^2) / (1 + W^2)^2

**So the damper changes sign at W = 1.** Below v_c the ladder brakes a bounce. Above it the ladder feeds the bounce: the damper is below zero, most so at W^2 = 3, where it is - k_inf t_c / 8, and it dies away as 1 / W^2 at speed. This is the "negative damping" of bearings of this kind; that it exists for a guideway of shorted loops is in the literature [P1]. For this ladder v_c is 22 m/s and the damper is most below zero at 38 m/s.

**In the tool** (P3.1) is stepped exactly over each step for the current speed and offset: a_new = E a + (E - 1) / lam x (i omega g - (dg/dz) z'), with lam = i omega - 1 / t_c and E = exp(lam dt). The check holds the magnets 2 mm off at four speeds and reads the push and the drag against the wave-by-wave figures (`partD3_checks.txt`, item 3).

**What it leaves out.** The ladder's higher waves as separate circuits (they are in the fitted figures, not in the time behaviour), the first and last cells under each stretch of magnets, the eddy currents inside the strands (round 45's L4; they go with the speed and are nothing at these speeds), and the warming's effect on the resistance.

### P4. The bounce, wave by wave

The same question is put to round 45's ladder wave by wave, which has every wave and the row's two ends. For magnets near the middle line the source of wave m is s_m z(t) exp(- i w_m t), with s_m the change of the magnets' flux with z and w_m = k_m v. With z = Re[ e exp(i Om t) ] the source has the two parts (e / 2) s_m exp(- i (w_m - Om) t) and (e* / 2) s_m exp(- i (w_m + Om) t). Round 45's equations are solved for each part at its own frequency (the tool's `LadderX.waves` with the shift dw = - Om and + Om). The force on the magnets is the currents times s_m, summed over the cells, so the push back for each meter of bounce is

    H(Om) = - N [ C(-Om) + conj( C(+Om) ) ],     C(dw) = sum over waves and filaments of I(dw) conj(s)

with N the cells in the window. For Om = 0 this is round 45's push over the offset. The table in `partD3_ladder.txt` sets it beside (P3.2) at seven speeds and three frequencies. The two agree in sign everywhere and in size to 10 to 20%; the one circuit has the larger damper below zero, so the runs are on the cautious side.

### P5. The hold between a wall's two faces

The same magnets lie on both faces of a wall, their middle planes g_y from the ladder's plane. If the sled moves dy across the track, one face's magnets come closer and the other's go further. The two faces' flux in a ladder piece is S_1(g_y + dy) + S_1(g_y - dy), with S_1 the flux of one face at a given distance. Its change with dy is S_1'(g_y + dy) - S_1'(g_y - dy) = 2 S_1'' dy. The force on the magnets across the track is the currents times that change (round 45's L3), so the ladder pushes the sled back to the middle with the stiffness

    K_y = - 2 N sum of Re[ I conj(2 S_1'') ]

(round 42's `side_stiffness` is the same formula on its circuit model; here it is on round 45's wave-by-wave ladder, `LadderX.side`). The currents I go with the magnets' offset z from the middle line, and so does S_1'', which is nothing on the middle line. So

    K_y = kappa z^2 W^2 / (1 + W^2)

near the middle line, and nothing when the magnets are on it. The tool reads kappa from the wave-by-wave figures at 2 mm and checks the square law at 1, 5, 10 and 20 mm (within 1%). In the runs K_y = kappa (- Re a) g, which is the same thing in the steady state.

**What follows at once.** While the floor carries the weight with the magnets on the middle line, the ladders hold nothing across the track, at any speed. After the hand-over they hold in proportion to the square of the offset at which they carry the weight.

### P6. The floor

Round 43's Q1 and Q2, as round 44 uses them with the current held (R1): the floor's push on a square meter is the sum over its waves of p_n exp(k_n z) cos(k_n y), with k_n = n pi / 2 m, for a sled that has sunk z toward it and moved y across it. The floor is set to carry a share of the weight of what stands on each meter of it, so

    F_floor = share x (m_f + m_c) a_0 x R(z, y),     R = sum of w_n exp(k_n z) cos(k_n y),   w_n = p_n / sum of p_n
    S_floor = share x (m_f + m_c) a_0 x sum of w_n exp(k_n z) sin(k_n y)                    (off the middle)

Near the middle the push off it is (share x weight x sum of w_n k_n) y: the floor pushes the sled off the middle with the same stiffness that it holds the gap with (Q2). A piece left alone runs off as exp(t / T) with T = 1 / sqrt(a_0 sum of w_n k_n), the same for every piece whatever its mass, because the push goes with the weight. The doubling time is 0.693 T.

**Share.** At the lift the share rises evenly from 0 to 1 over the ramp. At the hand-over it falls evenly from 1 at v_1 to 0 at v_2. For the sled coming back it rises evenly as the speed falls from v_2 to v_1. The floor's current under each meter follows the sled exactly [ASSUMED: the floor's lengths are short and are switched in step]. A fault of the floor's current by the share e under the spacecraft's stretch multiplies its push there by 1 + e. The floor ends at its two ends: a piece beyond them gets nothing.

### P7. The motor across the track

`lsm_simulation.py` has no force across the track. Round 43's Q5 gives it from the thrust: a stator wave in the sled's field pushes along the track with (K B / 2) sin(delta) and pulls toward its own wall with (K B / 2) cos(delta) on each square meter, both growing as exp(k_M x closeness), k_M = pi / 6 m.

**The angle.** In `lsm_simulation.py` the ruled stator runs at delta = DELTA_MAX = 60 degrees while the thrust is the limit, which it is from the start to the release for this sled (the wanted 1 g is more than the stator gives). The peak thrust F is 83.29 MN at 60 degrees. Round 43 Part W took DELTA_TARGET = 30 degrees, which the ruled stator does not use.

**Left alone.** Both walls pull. Off the middle by y the net is

    S_motor = k_M F cot(delta) y / (sled's length)       for each meter of sled

**By control.** One wall's angle up by e and the other's down by e keeps the thrust F cos(e) and gives a net pull of F sin(e) to one wall (Q5). With no thrust wanted, one wall pulls at 0 degrees and the other pushes at 180 degrees, each with half of F / sin(delta), so the most force across the track with no thrust is

    F / sin(delta) / (sled's length)                       for each meter of sled

**The law in the runs.** For each piece: f_control = - (K_p y_d + K_d y_d'), cut off at the limit; y_d and y_d' are the place and speed across the track as they were a set delay earlier, taken as the mean over the stretch of stator the piece lies in (100 m). K_p is a set factor times the largest stiffness that pushes that piece off the middle (the floor's with all the weight on it, and the motor's own); K_d = 2 zeta sqrt((K_p - that stiffness) x mass). The limit is the no-thrust figure while the thrust is nothing and F(t) sin(e_max) / (sled's length) under thrust. The thrust given up is 1 - cos(e), with sin(e) = the push asked for over the thrust on that meter. The runs do not slow the sled for it.

**A late push feeds the frame's short bending waves.** Take a bending wave of the frame that swings at omega, far faster than the control's own pace. The control's push on it arrives the delay T late. Put y = exp(s t) with s = i omega + sigma into m y'' + m omega^2 y = - K_p y(t - T) - K_d y'(t - T) and keep the first order in the push:

    sigma = (K_p / (2 m omega)) sin(omega T) - (K_d / (2 m)) cos(omega T)

The damper's term changes sign at omega T = pi / 2. So for waves that swing faster than 1 / (4 T), 50 Hz for 5 ms, the damping part of the control feeds them, with up to K_d / (2 m) (4.5 in a second along the bare sled, a doubling time of 0.15 s). The frame's bending waves shorter than 2 pi (E I / (m omega^2))^(1/4) = 49 m are that fast. Two things stop it, and the runs have both [ASSUMED]: a stretch of stator reads the mean place over 100 m, which a wave shorter than that hardly moves; and the frame damps its own bending, here by a force eta times the bending force of the pieces' speeds, with eta set for 1% of critical at 50 Hz (in proportion to the frequency elsewhere). One run has neither, to show the growth.

### P8. The ladders' heat on the track

Each piece's heat D |a|^2 (W for each meter under it, both walls) falls on the track where the piece is. The tool keeps a row of 10 m cells along the track and adds each piece's heat times the step to the cell under it. At the end the heat of a meter of track over (13.5 kg x 900 J/kg/K) is the warming of all its metal taken together. The hottest metal is that times the wave-by-wave ratio of the hottest filament's heat to the mean: 1.28 for the rungs at 100 m/s under the spacecraft's magnets (1.6 under the rest of the sled's), 0.93 for the rails.

### P9. Smaller things

**The rests.** While a piece sits on its rests it is pushed back with m w^2 (z - z_rest) + 2 m w z', never less than nothing, with w = 60 rad/s [ASSUMED], so the standing sled gives 2 mm. Across the track the rests hold by friction, mu times that push, against the piece's sliding speed (smoothed below 5 mm/s).

**A doubling time** is read from a run as ln 2 over the slope of a straight line through the logarithm of the movement, between two stated sizes.

**The sled coming back.** `lsm_simulation.py --brake` prints the braking's peak force and peak deceleration for the empty sled. At low speed the braking is at that peak (the thrust limit), so the speed falls evenly at a_b = peak force / empty sled's mass. From the speed v_2 the sled needs v_2^2 / (2 a_b) to stop. The floor has to be under the whole sled from v_2 on, so the sled stops with its tail that far inside the floor's back end.

### References

[P1] He, J. L., Rote, D. M. and Chen, S. S., "Characteristics and computer model simulation of magnetic damping forces in maglev systems", Argonne National Laboratory report ANL/ESD/TM-66, May 1994, OSTI ID 10159679, DOI 10.2172/10159679. https://www.osti.gov/biblio/10159679 (the record was opened; lookup block P-L1 in `lookup_loading_place.md`).
