# Round 53: derivations

Formulas for `docs/round53_lsm_stator_feed_and_cold_budget_2026-12.md`. Tools: `tools/round53_feed.py` (A), `tools/round53_box_loop.py` (A4 to A7, B, C, E), `tools/round53_bar.py` (D), `tools/round53_fieldcoils.py` (F). Looked-up figures: `runs/round53_logs/lookup_feed.md` (F1 to F9 there), `lookup_box_loop.md` (N1 to N10), `lookup_materials.md` (M1 to M10). To keep the two apart, the derivations of Part F are called FC1 to FC6 here.

Symbols: mu0 = 4 pi x 10^-7 H/m; tau = 6 m the pole pitch; s = 5 km/s / v above 5 km/s and 1 below it.

## A. The feed

**A1. When a place carries current.** The sled's tail is at x(t) in `lsm_simulation.py`'s kept run. A place X carries current while the tail is between X - 10 km and X, on every lap. The coast between the release and the braking is as long as it takes for the braking to end at the loading place (round 48, Q8). Above 5 km/s the current is s^0.6 of the full one, so a pass heats a conductor like the integral of s^1.2 over its time at full current. That sum is called the full-current seconds.

**A2. The steady lead.** A conductor of section A and length L from T_h to T_c with the current I obeys d/dx (k A dT/dx) + I^2 rho / A = 0. With k rho = L0 T the least heat at the cold end is I sqrt(L0 (T_h^2 - T_c^2)). The check uses copper's own k and rho (M1), so it comes out a little below that law: 42.5 W for a kiloampere from 300 K to 70 K, where the law gives 45.6, Ballarino 45 (to 77 K) and Shabagin 42.5.

**A3. The lead in time.** rho_m c(T) dT/dt = d/dx (k dT/dx) + rho(T) (I/A)^2, with both ends held. 48 pieces, implicit steps, k, c and rho taken at the start of each step. Days of seven launches are run until the last day no longer changes. The warm end is the casing's wall.

*Why a lead for seconds is so much better.* If no heat leaves during the passes, the rise is dT = (I/A)^2 rho t / (rho_m c). The idle leak is (A/L) times the integral of k. With k = L0 T / rho and the mass m = rho_m A L the resistivity drops out:

    leak x mass = rho_m I^2 t L0 (T_h^2 - T_c^2) / (2 rho_m c dT)

So the leak falls with the time t that the current flows and with the mass that is spent. For t of a second it is tens of times below that of a lead rated for all day.

**A4. Kiloamperes, not leads.** A rated lead's heat is proportional to its current. A bus that feeds N coils that all carry current at once brings in N times one coil's current, so the heat for a meter of ring is the same. Only a higher voltage, or three phases that cancel in a cold star point, lowers the kiloamperes.

**A5. Switches in the cold.** To hold V both ways, parts of V_part at half of their rating: n = 2 x 2V / V_part in series. On-resistance parts in parallel until each carries its rating. Loss I_rms^2 R for transistors, I_mean x V_on for IGBTs. The heat of a launch is that loss times the ring's mean of full-current seconds (A1), times the coils on a meter.

**A6. Inverters in the cold.** The electricity that passes a meter in a launch and its braking is (kinetic energy + energy returned) / the ring's length. The lost share of it stays in the cold.

**A7. A coil that is shorted.** The sled's field drives E = 2 N k_w v w B in it, held back by its reactance omega L. With the cyclic inductance L of `data/lsm_stator_ruled.json`, I = E / (omega L). Both go with v, so the current goes with the sled's field alone. The cyclic inductance holds for a coil among others that carry current; for one shorted coil by itself it is an estimate.

## B. The box

**B1. The channels.** Each turn lies in its own channel: the stacks, 3 mm between them, 3 mm round them. The liquid on a meter of ring is the free section of a channel times the length of turn on a meter (494.8 m, both sides).

**B2. The glass fiber.** In front, V / E thick, with V the 83 kV peak of a coil and E the design field of 5 kV/mm in glass fiber at 77 K (N9). 5 mm behind. Solid ribs between channels. The developed length is 6.3 m on each side: 2.1 m of face, two legs and two bands of 1.05 m each.

**B3. The outside surface.** The foils lie on the cold body's outline seen along the track: 2.1 m in front, 3.1 m at the back 1.06 m behind, and the two slanting sides.

**B4. The foils.** q = beta / (N + 1) (T1^4 - T2^4) + alpha / (N + 1) (T1 + T2) / 2 (T1 - T2), N = 30, used for its ratio to 300 K only, on the measured 1.0 W/m2 (N4). Round 48's S12.

**B5. The straps.** The sum of the thrust both ways, the pull across the gap (thrust over the tangent of 60 degrees) and the weight at 7.918 m/s2, each with 1.25, over a fifth of G-10CR's strength at 76 K. Leak: A / 0.30 m times the integral of k along the warp.

## C. The cold budget

**C1.** A site's heat is what stands plus n launches times (the tape's heat + 6.7 kJ on a meter) / 86,400 s. The 6.7 kJ is round 48's other heat (Part B item 5).

**C2.** Compressor power w Q with w = (400 - T) / (T eta), eta 5 % by the book and 25 % for plants as built at this size (N7). Radiator (1 + w) Q / (0.9 sigma 400^4), over 450 m of each site.

**C3. The worst site.** The heat at a place is the sum over its passes (A1) of q(s) times the cycles of the pass, v x time / 12 m, at most 812.5.

## D. The turn

**D1. The potential of a rectangle.** The double integral of ln(x^2 + y^2) is G(x, y) = x y ln(x^2 + y^2) - 3 x y + x^2 atan(y/x) + y^2 atan(x/y), which is checked against a sum over 40 by 40 points (`bar_checks.txt`). The vector potential of an element with even current is - mu0 / (4 pi) times G summed over its corners with their signs, over its area. Averaged over nine Gauss points of the other element it gives the mutual inductance. The field is the derivative of the same form.

**D2. The critical state as a least-energy problem** (Prigozhin; Pardo and others, M6). In a step the currents x of the elements are those that make

    (1/2) (x - x0)' M (x - x0) + (x - x0)' dA   least,   with sum x = I and |x_i| <= I_c,i

where dA is the change of the outside potential. The conditions for the least are: where |x_i| < I_c,i the electric field is nothing, and where x_i = +- I_c,i it points along the current. That is the critical state. The problem is solved by guessing which elements are at their limit, solving for the others, and correcting the guess until it stands (a primal-dual active set method). No voltage law and no exponent enter.

**D3. The heat** of a step is the sum of x_i times (the electric field times the step), and the second falls out of the same solution. I_c,i is taken at the field in the bar at the start of each step.

**D4. The winding in three dimensions.** 12.4 turns start on each meter of one side. Each is eight straight pieces: two active sides of 2 m at the face, four legs to the bands 1 m behind, and two end runs of 6 m. The 74 end runs that lie side by side in a 1 m band take the places one after the other. A turn's phase is that of the 2 m belt it starts in. The field at a place is the sum over 900 turns by Biot and Savart without the piece the place lies on, and the sled's 13 loops for each pole sliding past. The sled's phase is set so that the thrust is sin 60 degrees of its most and the winding's own field is against the sled's.

**D5. The share of the limit.** The current spread evenly over the bar; the tape's critical current at the field and angle at each element. "Place" is the worst element, round 48's measure. "Tape" is the worst tape with its width averaged. "Turn" is the whole bar.

**D6. A launch.** q(s) in joules for a meter of track and cycle, run at s = 1, 1/2, 1/4 and 1/6, between them a straight line of the logarithms, over the speeds and times of the kept launch (round 48's S5).

**D7. The turn's temperature in a pass.** A c_v dT/dt = q(T) v / 12 m - h P (T - T_N2), over the 9,750 m of a pass. q(T) is run at eight temperatures. The metal is taken at one temperature through its section: across 3.6 mm of it, with Hastelloy's 7.8 W/m/K, the middle of the 34-tape bar is warmer than its surface by p d^2 / (8 k), about 2.5 K at 1.5 x 10^7 W/m3, which is NOT counted and makes the solid bar worse. h for the split turn is Nu = 0.615 (Gr Pr)^0.258 (N8) on the 3 mm of the bar. Baudouy gives 10 to 100 W/m2/K as usual for natural convection, so the 640 to 810 used here for a small body is on the generous side; the runs with half of it are given beside it.

**D8. No sharing through the solder.** The same problem as D2 for six pieces of a turn at once (three regions in each half), with the added condition that each tape carries the same current in every piece. The energy of each piece is weighted by its length. Going round a turn, the field along the faces changes its sign from one half to the other, because the current, the field and the tape's inner face all turn over and the direction across the width does not.

**D9. Harmonics.** The turn's current is I (cos theta + a sin(n (theta + 90 degrees))), and the heat is that of a whole cycle of the fundamental. The outside field is left without the harmonic.

**D10. The split turn.** k equal bars side by side, with the inductances between them. The condition on the current is one for each bar: I / k. That is what changing places (transposition) gives.

## E. The nitrogen loop

**E1.** A rise is the heat over mass times 2,011 J/kg/K. One pass warms the liquid in the channels. A launch or a day warms the whole fill.

**E2.** The flow is the heat over c_p times 2 K. Pressure drop f (L/D) rho v^2 / 2 with f = 64/Re below Re = 2,300 and 0.316 / Re^0.25 above [the smooth-pipe formulas are textbook ones; no page was opened for them: UNVERIFIED]. Pumps at 63 % (N10).

**E3.** A coil's channel is 340 m long (17 turns of 20 m) and hangs between the supply and the return header.

**E4.** The fill is the mass on a meter times 44,473 km. Moving it: the flow of both headers both ways from each of 15 places.

**E5.** The loss in a year is a share of the fill.

## F. The field coils

**FC1. The field at the pack.** A loop's own field is that of a rectangle with even current (D1). The other loops of seven poles are filaments (Biot and Savart). The worst place is sought at the middle and near the ends of the long and the cross sides of all 13 loops, with both senses of the outside field.

**FC2. The count.** The tapes in a loop are found by bisection so that the worst place is at half of its limit in the field and at the angle there. Tape on a meter of sled: 2 x 285,744 ampere-meters over the current in a tape, at 8.5 g for a meter of 12 mm tape.

**FC3. The cold.** Surface times 1.0 W/m2 at the shield and 0.05 W/m2 behind it. Boiled: heat times 257 minutes over 446 kJ/kg of hydrogen or 199 kJ/kg of nitrogen.

**FC4. The ripple.** The stator's field by D4 at places that ride with the sled, over 12 m of travel. The wave itself stands still there. The fifth and seventh harmonics of a three-phase winding both appear at six times the supply's frequency. The ripple enters the pack by B / (mu0 J_c), one to two thousandths of a millimeter at 20 K, so no grid can follow it. A wide face loses 2 B^3 / (3 mu0^2 J_c) for each square meter and cycle (M7), and the field through the faces is taken with Brandt and Indenbom's strip. A steady current below the limit does not change the formula.

**FC5. A plate.** A sheet of conductance G in a wave of wave number k = 5 pi / tau that changes at w: the share that passes is 1 / sqrt(1 + g^2) with g = w mu0 G / (2 k), and the heat is (1/2) G (w B / k)^2 / (1 + g^2) for each square meter. Round 48's S7 in another form. For a plate thicker than its skin depth the skin depth is taken.

**FC6. Lowered or held.** For the thrust to fall as s at 416 GW, field times current has to fall as s: field s^a, current s^(1 - a). Back-EMF 2 N k_w v w B, reactance 2 pi f L I, and the terminals' voltage from the two at 60 degrees. A pole's energy is half of its ampere-turns times the flux summed through its loops.

*Shorter coils.* A coil whose two sides are 150 degrees of a pole apart in place of 180 (5 m in place of 6 m) keeps sin 75 degrees = 0.966 of the wave and sin 375 degrees = 0.259 of the fifth and the seventh harmonics. The ripple falls to 0.27 of what it was and its heat to 0.07.
