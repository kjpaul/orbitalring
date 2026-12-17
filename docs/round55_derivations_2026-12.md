# Round 55 derivations: thrust model 4 in the simulation

Formulas X1 to X8 for `docs/round55_ring_lim_fourth_model_2026-12.md`. The table tool: `tools/lim_field_table.py`. The model: `lim_physics.py`, thrust model 4. The settings: `lim_config.py`. The method is round 49's (`docs/round49_derivations_2026-12.md`, V1 to V6), and only what is different is given here.

Symbols: x is along the ring, y across the plate, z through it. tau_p is the pole pitch (100 m), k0 = pi / tau_p. v is the plate's speed past the casing, v_s the slip speed, omega = k0 (v + v_s) the frequency of the coils in radians a second, w' = omega - k v the frequency at which the plate feels the wave k. tau is a time in which a current in the plate dies to 1/e; the halving time is 0.693 tau.

## X1. A site on its own

Every site sets its own wave, with a phase phi_n that has nothing to do with its neighbors'. The drive of the wave k from a row of sites is the drive of one site, A(k), times the sum over n of exp(i (phi_n + k n S)). The force and the heat go with the square of the size of that sum:

    | sum_n exp(i (phi_n + k n S)) |^2  =  N  +  sum over n not equal to m of exp(i (phi_n - phi_m + k (n - m) S))

With phases that are drawn at random and have nothing to do with each other, the mean of every term in the second sum is zero. What is left is N times one site. So the mean thrust and heat of a LIM in such a row are exactly those of one LIM alone on an endless plate.

The tool gives the one LIM 6,000 m of plate to itself. A current that dies in tau has fallen by exp(-5,700 m / (v tau)) when it comes round again. The widest plate has tau = 0.115 s at 250 K, so at 8,847 m/s that is 0.4%.

Check: 40 rows of 20 sites each, the phases drawn at random, against one LIM alone (`partB4_sites.txt`). The mean agrees. One row differs from the next, because a LIM that meets currents in step with its own wave gets more than the mean, and a LIM that meets them out of step gets less.

## X2. The ends of the turns

Turn number q of a coil lies at x_q from -1 (the innermost) to +1 (the outermost). Its half-width is a = w_m / 2 + x_q s / 2, where w_m is the width of the middle turn and s the width of the winding (165 x 4.06 mm = 0.670 m). Its ends are e = x_q p / 2 farther out than the middle turn's, where p is the length over which the ends are spread. The sheet that turns the corner flat has p = s. Spread ends have p = 10, 20 or 33 m.

The length of the turn q is 2 (tau_p + 2 e + 2 a). The mean over the turns is 2 (tau_p + w_m), whatever p is. **Spreading the ends costs no tape.**

The wave k of a turn from -(tau_p / 2 + e) to +(tau_p / 2 + e) is (2 / k) sin(k (tau_p / 2 + e)). Round 49 took the 165 turns as 12 heaps, each heap in one place. With the ends spread over 33 m, that is a staircase of 12 steps 2.8 m apart, and the plate runs into every one of them. In the real winding the turns are 0.2 m apart, as close as the plate is to the coil, so the plate sees no steps. Here the turns of a heap are laid out evenly over p / 12, which multiplies the wave by

    sin(k p / 24) / (k p / 24)

This is exact for turns laid out evenly, except that the 12 heaps still have 12 different widths.

What it changes, for the 1.2 m plate with the sites in step, 104.8 A and 200 m/s of slip:

| Plate past casing | Round 49, 12 heaps | Round 49's solver with 48 heaps | Here |
|---|---|---|---|
| 3 m/s | 118 N | 133 N | 133 N |
| 30 m/s | 99 N | 130 N | 132 N |
| 1,000 m/s | 126 N | 135 N | 135 N |
| 8,847 m/s | 112 N | 115 N | 115 N |

Plate at 293 K. With flat ends there is no difference. So round 49's figures for spread ends were 3% low at the end of the deployment and up to a quarter low at walking pace.

## X3. Reading between the wave numbers

A LIM alone needs 30,000 waves. The plate's own currents (the matrices L and R of V2, their modes and the flux of the coils) change smoothly with k. They are worked out at 320 wave numbers, evenly spaced in the logarithm, and the answer is read in a straight line between two of them. The coils' own pattern along the ring, which changes fast with k, is worked out for every wave.

The modes are sorted onto a ladder of 48 times so that the answer to a slow field (the sum of c^2) and to a fast one (the sum of c^2 / tau^2) both stay exact.

Against round 49's solver with 48 heaps and every wave solved for itself: the thrust agrees to 1.5 N and the heat to 0.5% (`check_solver_against_round49.txt`).

## X4. The cut of a wide plate

Round 49 cut every plate into 24 cells across. For a plate wider than 1.2 m the middle cells are then longer than the shortest waves, and the matrix L is no longer positive. The tool now takes 24 cells for each 1.2 m of width (58 for 2.87 m), and it stops if any mode has a time of zero or less. A cut of 80 by 10 cells for the 2.87 m plate changes the thrust by 1.5 N and the heat by 0.5%.

## X5. The table

For each case the table holds the thrust and the heat of one LIM for 1 A in its coils, at 111 speeds from 0 to 13,500 m/s and 35 slip speeds from 3.5 to 290 m/s, for the plate at 293 K. Another temperature is read by the rule of V3. `lim_physics.field_plate` reads it in a straight line in the logarithms.

The table carries the dictionary `lim_config.field_case()`: the metal, the plate's width and thickness, the pole pitch, the LIM's length, the spacing, the gap, the turns, the winding's width, the coil's width and what it measures, the spread, the sites' phase, and the slip limits. Model 4 compares it with the configuration and stops if one figure is different.

## X6. Why the thrust falls at high speed when each site is on its own

A LIM is 300 m long. At 8,847 m/s a piece of plate is under it for 34 ms. The currents in the plate need a time tau to build up. At 262 K it is 42 ms in the 1.2 m plate (halved every 29 ms), 85 ms in the 2.2 m plate (59 ms), and 114 ms in the 2.87 m plate (79 ms). So the plate leaves the LIM before its currents are up.

Take one mode with the time tau, a LIM of length l, and a plate that arrives with no current. With D = l / v and Q = D / tau, the share of the settled push that the LIM gets on the mean is

    1 - (1 - exp(-Q)) / Q

which is round 41's W6. The share is 0.31, 0.18 and 0.14 for the three plates. Under an endless LIM the same 300 m at 104.7 A and 200 m/s of slip would give 183, 740 and 1,192 N. Times the share that is 57, 133 and 167 N. The table has 55, 91 and 101 N, because the plate is also dragged as it runs into and out of the field of every LIM. This is a picture of the answer and not how the table is made.

A wider plate has a stronger push once its currents are up (it goes with the cube of the width at small slip), but the time that the currents need grows with the width. At the end of the deployment the two nearly cancel. That is why the 2.2 m and 2.87 m plates push four and six times harder than the 1.2 m plate at low speed and less than twice as hard at the end.

When the sites are in step, the plate carries its currents from one site to the next and they push there. When each site is on its own, the currents it carries help as often as they hinder, and on the mean they do nothing.

## X7. The plates' mass

Two plates of gamma titanium aluminide, 3,900 kg/m3:

    plates = 2 x 3,900 x 0.200 x width       (1,872 kg on each meter of cable for 1.2 m)
    hardware = plates + 4 x 0.200 x 1.4 x 7,870 = plates + 8,814 kg

"Counted" in the runs means that the ring is sized again for the new hardware (`ORBITAL_RING_HW_KGM`, the quadratic of Chapter 3), so the cable's structural mass, its end speed and its tension all follow. "Held" means that the plate has the new width in the motor and the hardware stays 10,686 kg on each meter of cable.

## X8. The heat that leaks into the bearing's cold coils

Round 49's V9 stands. The new setting `LEV_COIL_T_REF` is None by default, which is what the tool has always done: 5 W/m2 at every temperature. With 300.0 the leak is

    5 W/m2 x (T^4 - 77.4^4) / (300^4 - 77.4^4)

over 2,000 m2 a site: 10 kW at 300 K, 17.5 kW at 345 K, 77.5 kW at 500 K.

## X9. The shortest time that any controller could get

At each speed the slip (5 to 200 m/s) and the current are chosen for the most thrust inside four limits: 183.1 A, the model's 100 kV, 12 MW a site with 2.5 MW for the cold plant (ASSUMED, close to the runs' 1.8 to 2.8 MW), and 500 K in the plate by the tool's own heat balance, which is 508 kW in each plate. How fast the speed past the casing grows for each newton is read from model 1's run. The sum over the speed is the least time. The quick runs come within 2 to 4% of it, so the slip rule "best" leaves little on the table.

## The slip rule

The book's rule ("optimal") holds the slip at 2% of the wave's speed until a limit binds, and takes 15 days to follow a change. It was set up for model 1's plate, whose best slip is 37 m/s. By the field calculation the best slip of these plates is above 200 m/s at almost every speed. The new rule "best" sends the slip to the best value within Table 9.1's 5 to 200 m/s and gets there within hours. Both rules were run.

## References

In `docs/round49_lim_plate_independent_check_2026-12.md`. Nothing new was looked up in this round.
