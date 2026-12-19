# Round 57: derivations

Formulas for `docs/round57_lsm_stator_flat_winding_2026-12.md`. Tools: `tools/round57_winding.py` (A1, A2), `tools/round57_ways.py` (A3 to A8), `tools/round57_geom.py` (G1 to G4), `tools/round57_motor.py` (B1 to B4), `tools/round57_cold.py` (C1 to C8). The turn's heat is round 53's (D1 to D3, D10 there), the pass and the gases are round 54's (A1 to A3, A8 there), and the sled's poles are round 12's and round 53's (D4 there).

Axes: x along the track, y behind the stator's face (the sled's poles are at y = -0.1 m), z up the wall from the middle of the face. Symbols: tau = 6 m, the sled's pole pitch; I the turn's current; s = 1 up to the corner speed and corner speed / v above it; k the winding's share of the flat coil's thrust.

## A. The thrust of a turn

**A1. The force on every piece (FORCE).** The sled's field B at a piece dl of a turn pushes it along the track with I (dl x B) . x = I (dl_y B_z - dl_z B_y). A piece that runs along the track (an end run) gives nothing. A piece up the wall gives -B_y dz, and a piece that goes back from the face gives B_z dy. B is the field of the sled's 13 nested loops for each of 17 poles by Biot and Savart, taken at 192 positions of the sled over 12 m of travel; its first harmonic is kept. (With 24 positions the harmonic comes out 1.4% low, because the loops' sides are sharp: `A1_thrust_against_height_and_depth.txt`.) The thrust on 9,750 m of sled, both sides, with the load angle of 60 degrees and the belts' factor 3 / pi of `lsm_config.py`:

    F = (1/2) sin(60 degrees) (3 / pi) x 2 x 12.37 turns/m x 9,750 m x I x (ampere-turns of a pole) x |sum over the turn of (dl x b) . x|

with b the field for one ampere-turn in a pole.

**A2. The flux through the turn (FLUX).** The sled's flux through the closed turn is Neumann's integral, (mu0 / 4 pi) times the double integral of dl . dl' / r over the turn and over the sled's loops of 15 poles, with no field worked out. It is taken at 24 places of the turn along 12 m, and its first harmonic's swing times pi / tau is the force for an ampere and an ampere-turn. This shares no code with A1 beyond the list of the sled's loops. On 33 windings the two differ by at most 0.06% of 83.3 MN (`A3_the_ways_to_wind_it.txt`).

**A3. Why the place of the end run decides.** A turn links the flux that passes through any surface with the turn as its edge. Two turns whose sides stand in the same place differ only in the strip between their end runs, so the thrust is a function of where the end run lies, and hardly of the route by which the side reaches it. (Straight legs and a side that goes on up the face and then straight back give 63.6 and 63.7 MN for the same end runs.) The best place is where the sled's field through the face changes sign, 1.032 m above the middle for poles 1.8 to 2.2 m high. Moving the end run a distance d from there loses the flux that crosses that distance, about B d for each meter of run. The field near the pole's edge is 0.1 to 0.15 T at the 0.10 T setting, and half a turn links about 0.1 T x 1 m, so a centimeter costs about 1% (the table in A3's log gives 2.2% for the first centimeters straight back, and 1% up or down).

**A4. A quarter of a turn.** The sled's field is the same above and below the middle and opposite one pole further on. So a turn with sides S apart gives four times a quarter's sum, times sin(pi S / (2 tau)) for the first harmonic. The quarter's route is a list of corners (y, z); its sum is read from the sled's field kept on a grid (0.008 m in y to 0.32 m, 0.01 m in z to 3.3 m): the running integral of -B_y up each depth, and of B_z back from the face at each height.

**A5. The sled off the middle.** With the poles moved by delta up the face, the upper quarter ends delta lower against the poles and the lower quarter delta higher. The two no longer give the same, and the turn's sum is twice the sum of the two.

**A6. Crossings.** Two lap turns that overlap along the track (their starts less than 6 m apart) cannot lie in one plane: where the later turn's side goes up, the earlier turn's end run is in its way if the later run is the higher, and at the other end the roles change. So lap turns need two planes, sides in one and end runs in the other, and one end run at each height. A piece that goes back from the sides' plane to a second layer of end runs would pass through the place of a run of the first layer that is still there at one of the turn's two ends. The only second layer free of this lies on the other side of the sides' plane. The turns of a nested coil (turn i from x_c + i p to x_c + 7.29 m - i p, p = 80.8 mm) do not cross in one plane, and an outer turn's pieces only pass places where the inner turns have already ended. So their end runs can lie in a bundle several deep and several high, the outermost the highest and the farthest from the sides' plane.

**A7. How many end runs, and how high the band.** 12.37 turns begin on a meter and each run is 6 m, so 74.2 runs pass a place. Lap turns hand their places on one by one, so 74.2 places are needed. A whole nested coil is 6 m + 16 p = 7.29 m long and coils begin 17 p = 1.374 m apart, so 5.3 overlap and six bundles are needed. A turn's channel is round 53's: k stacks of n tapes, 3 mm of liquid on every side of every stack, so (k n x 0.107 mm + (k - 1) x 3 mm + 6 mm) by 9 mm. Between two turns of one coil stand 83 kV / 17 = 4.9 kV: a rib of 2 mm [ASSUMED; 1 mm at 5 kV/mm]. Between two coils stands the whole voltage: 16.6 mm of glass fiber (round 53's B2). A band of lap runs in n layers is 74.2 / 17 x (17 h + 16 x 2 mm + 16.6 mm) / n high, h the channel's size up the wall: 9 mm with the tape upright in the run, the stacks' width with it level.

**A8. The mean of sin for a nested coil.** The 17 turns are 6 m + (16 - 2 i) p long, i = 0 to 16, and the mean of sin(pi S / 12 m) is 0.9786.

## G. The winding in three dimensions

**G1. The field at a place.** Round 53's D4 for turns of any route. Every turn within 36 m is a closed chain of straight pieces along x, y or z. The field at a place is the sum over all pieces of all turns by Biot and Savart, each with its turn's phase, without the piece the place lies on. A lap turn has the phase of the middle of its 2 m belt, as round 53. A nested coil has one phase, that of the middle of its first sides plus half a belt, because its 17 turns carry one current. The sled's field is A1's.

**G2. The load angle.** The sled's phase is the one of four (30 degrees either way, either sign) for which the sled's field and the winding's own, through the face at the sides, add up to the least. That is round 53's rule: the thrust is sin 60 degrees of its most and the winding's own flux is against the sled's.

**G3. The coil's inductance.** The flux through one turn for an ampere in every turn with its phase is the sum of Neumann's integrals between that turn and all turns, each times the cosine of its phase difference. Every piece runs along an axis, so each integral is a sum of closed forms for two parallel filaments from a1 to b1 and a2 to b2, a distance d apart:

    M = (mu0 / 4 pi) [G(b1 - a2) - G(a1 - a2) - G(b1 - b2) + G(a1 - b2)],   G(t) = t asinh(t / d) - sqrt(t^2 + d^2)

A piece with itself: (mu0 / 2 pi) l (ln(2 l / g) - 1 + g / l), with g = 0.2235 (a + b) the geometric mean distance of the stacks' section a by b from itself. The coil's inductance is 17 times the turn's. Checks: one rectangle 6 m by 2 m gives 19.2050 uH against Grover's formula 19.2050; two filaments against Neumann's integral in 2 mm pieces, 4.65678 uH both (`G_checks.txt`). `lsm_config.py` has 3.365 mH, which rounds 11 and 12 worked out for flat coils with all 17 end runs of a coil within 20 mm; this round's figure is for the turns where they lie.

**G4. A whole turn from a quarter.** Places are taken on the upper half of a turn's first side and along its upper end run. A whole turn is four such half sides and two such runs, and the mean along a turn is weighted so.

## B. The motor

**B1. Volts and volt-amperes of a coil.** Round 54's B1 with the share: the back-EMF is k times `lsm_physics.py`'s, E = k x 2 N k_w v w B; the coil's own voltage is X I = 2 pi (v / 12 m) L I; at the terminals V^2 = E^2 + (X I)^2 - 2 E X I cos(60 degrees); S = V I / 2; P = E I sin(60 degrees) / 2.

**B2. The corner.** With the full current the thrust is k x 83.3 MN, so the power reaches the stator's 416.47 GW at 5 km/s / k. Above that the sled's field goes as s^0.4 and the current as s^0.6 with s = (5 km/s / k) / v, the book's split.

**B3. The setting.** `lsm_config.WINDING_SHARE` multiplies the thrust of the current sheet and the back-EMF, and divides the corner speed. At 1.0 nothing changes: 5,000 / 1.0 and x times 1.0 are exact in floating point, and the book's run prints the same bytes.

**B4. The current for the book's thrust.** 2,088 A / k, with the corner back at 5 km/s. The launch is then the book's, and only the voltage differs: E is k times the book's and X I is (L / L_book) / k times.

## C. The cold

**C1. The turn's heat at a place.** Round 53's D2, D3 and D10 on the field of G1: k equal stacks side by side with 3 mm between them, each with its share of the current, the critical current following the measured tape at the field in the stack at every step. The share of the limit is the turn's current over the critical current of all its tape in the field it sits in, with the current spread evenly (round 53's D5). The limit is the temperature at which that share is 0.97.

**C2. The tape turned to the field.** In an end run the field across the run has two parts, B_y and B_z, each the sum of the winding's own and the sled's. Turn the stack about the run by an angle theta: the part through the faces is B_y cos(theta) + B_z sin(theta). Its mean square over a cycle is least along the eigenvector of the smaller eigenvalue of the real 2 by 2 matrix Re(b b*), b = (B_y, B_z) as complex amplitudes at full current. The sled's two parts are in step with each other, so if only the sled's field were there the part through the faces could be made nothing; what is left is the winding's own field, which is out of step with the sled's.

**C3. A pass.** Round 54's A1 and A2 (a film that is given, the liquid standing still, a pumped flow by Gnielinski), with the state s of the pass given, because the corner is now at 5 km/s / k. Above the corner a pass is shorter and its current lower, but the frequency is higher, and where the sled's field makes most of the heat the heat for a second goes on rising: q(s) v does not fall while q falls more slowly than s. So the hottest pass is sought over all speeds of the launch.

**C4. The whole launch.** Round 54's A6 on the launch of `lsm_simulation.py` with the winding's share: the passes over a place one after another, the liquid on a meter of ring warmed by each pass's heat at the mean place.

**C5. A launch's heat.** The mean place's heat for a meter of turn and cycle at the state s, times the turn's length on a meter of track (12.37 x the turn), times v / 12 m, times two sides and 9,750 m, summed over the launch and the braking.

**C6. The tapes for half.** At each temperature the fewest whole tapes in 4, 2 or 1 stacks for which the turn's share of its limit at the worst place is 0.5 or less.

**C7. The cold plant.** The book (Equation 14.1): the plant reaches 5% of the ideal between T and its radiators at 400 K, so it takes (400 - T) / T / 0.05 watts of compressor for a watt removed at T. Plants as built: the same with the share of the ideal that large plants reach in place of 0.05 (`tools/round44_fed_floor.py`: 0.30 at 70 K and 0.206 at 20 K looked up in round 44; 0.35 at 50 K and 0.30 at 30 K assumed there; 0.325 at 40 K assumed here). Radiator: (1 + w) Q / (0.9 sigma (400 K)^4), one face to space.

**C8. A pass in gas.** Round 54's A8: the gas enters a turn at the inlet temperature and takes the mean place's heat along the turn; the worst place is put at the far end. The metal's heat capacity is Hastelloy's down to 20 K (round 53's lookup M3: 7.8, 20, 43, 75 J/kg/K at 20, 30, 40, 50 K). What stands on the box with no shield is round 53's 8.2 W on a meter of ring, scaled by the foils' formula to the colder inside, plus 1.4 W of leads and straps.
