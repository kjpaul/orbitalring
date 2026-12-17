# Round 54: derivations

Formulas for `docs/round54_lsm_stator_cooling_inverters_and_coil_span_2026-12.md`. Tools: `tools/round54_cooling.py` (A), `tools/round54_inverters.py` (B), `tools/round54_span.py` and `tools/round54_layout.py` (C). Looked-up figures: `runs/round54_logs/lookup_notes.md` (L1 to L13) and round 53's lookups. The turn, its field in three dimensions and its tape are round 53's (D1 to D10 there).

Symbols: s = 5 km/s / v above 5 km/s and 1 below it; the supply's frequency f = v / 12 m; a pass covers a place for 9,750 m / v, which is 812.5 turns of the supply at any speed; rho, c_p, k, mu the coolant's density, heat capacity, conductivity and viscosity.

## A. Cooling

**A1. A pass against a film that is given.** For a meter of turn with the metal's section A and wetted edge P:

    A c_v(T) dT/dt = q(T, s) f - h P (T - T_b),      A_l rho c_p dT_b/dt = h P (T - T_b)

q is the heat of a cycle on a meter of turn (SIM), tabled at fifteen temperatures and four states. T_b is the liquid beside the turn, in round 53's channel with 3 mm on every side of every stack. With flow at the speed u it is renewed over the length of one turn, 20 m.

**A2. The liquid standing still.** The same with the film replaced by plain conduction into the liquid as far as the middle of the gap, 1.5 mm, where nothing passes. No weight and no movement enter, so no real cooling by this liquid can be worse. For a short time the heat taken at a steady surface temperature is k / sqrt(pi a t) on each square meter and kelvin, a = k / (rho c_p), and its mean over a time t is twice that: 420 W/m2/K as a mean over the 1.95 s of a pass at 5 km/s, 188 over the 9.75 s at 1 km/s.

**A3. Forced flow.** A gap g between two faces counts as two plates, hydraulic diameter D = 2 g = 6 mm. Re = rho u D / mu, Pr = mu c_p / k.

- Laminar (Re below 2,300): h D / k = 8.235 for plates heated alike on both faces; friction factor 96 / Re.
- Turbulent (Re above 3,000): Gnielinski, h D / k = (f/8)(Re - 1000) Pr / (1 + 12.7 sqrt(f/8) (Pr^(2/3) - 1)), with f = (0.790 ln Re - 1.64)^-2. Between the two, a straight line.
- Pressure drop on a meter f / D x rho u^2 / 2. Pump power on a meter of turn: that times the flow, over 0.63 (round 53's pump). All of it ends as heat in the nitrogen.

**A4. The box.** Round 53's B1 and B2 with another number of stacks.

**A5. The limit.** The turn's share of its critical current is its current over the sum of all its tape's critical current in the field each part sits in, with the current spread evenly (round 53's D5). The temperature at which the share reaches 0.97 is taken as the limit, as in round 53. The runaway temperature is the highest at which h P (T - 70 K) is still at least q(T) f.

**A6. The whole launch.** Round 53's list of the passes over a place (A1 there), each with its own speed, so its own state s and length in time. After each pass the heat of the mean place on a meter of ring goes into the 94 kg of liquid on that meter.

**A7. Hydrogen.** The same solver on the tape's measured data at 20 K. Standing heat: round 53's surface times round 44's looked-up figures for foils outside a shield and behind one.

**A8. Gases.** The gas enters a turn of 20 m cold and takes the heat of the mean place along the way; the worst place is put at the far end. Film and friction as A3 with NIST's properties at the inlet.

## B. The inverters

**B1. Volts and amperes of a coil.** lsm_physics.py's back-EMF and the coil's own voltage, added as phasors with the stator's flux against the sled's, as lsm_simulation.py does it. With E = the back-EMF and X I = the coil's own:

    V^2 = E^2 + (X I)^2 - 2 E X I cos(60 degrees),     P = E I sin(60 degrees) / 2,     S = V I / 2

When X I = E cos(60 degrees) the voltage is exactly in step with the current: V = E sin(60 degrees), and S = P. Here X I / E runs from 0.57 at 5 km/s to 0.40 at 30 km/s, so the power factor stays between 0.993 and 1.000.

**B2. A place's need.** The highest voltage and the highest current that any of its passes brings. Their product sets the switches; the highest S at one time sets the link.

**B3. Strings of switches.** To drive +-V a leg has 2 V across it, so each of its two arms holds 2 V: n = 2 V / V_use parts in series, p in parallel. A half-bridge module has one switch for each arm. Losses of a switch: conduction I^2 R / 4 over a cycle, switching E_sw (i / I_rated) (2 / pi) f m / 2 for m pulses in a cycle, shared by the two arms, with m an odd number from 1 to 9 and m f not above 4 kHz. The junction stands above the case by the loss times the junction-to-case resistance. The case soaks up the loss for the length of the pass. p goes up until the junction stays at 125 C or below from a case at 254 K.

**B4. The link.** Three coils of three phases on one link draw even power, so the link rides only over the pulses: a quarter of the power times the pulse period, for a ripple of 5% each way. Coils with their own cells (a modular converter) have to store each cycle's swing: 40 kJ for each MVA at 50 Hz (one thesis's choice, lookup L13), as one over the frequency. Volts and frequency fall together at low speed, so the store does not grow there. Capacitors at 250 J/kg.

**B5. A feeder.** A cable as a line with capacitance c and inductance l for each kilometer, and resistance r. With gamma = sqrt((r + i w l) i w c) and Z = sqrt((r + i w l) / (i w c)), the sending end sees

    V_s = V cosh(gamma x) + Z I sinh(gamma x),     I_s = I cosh(gamma x) + (V / Z) sinh(gamma x)

A quarter of a wave is 1 / (4 f sqrt(l c)).

**B6. The count.** The coils under the sled all work at the same moment. If each is fed from a place D away along the ring, then at any cut through the ring the feeders of all coils within D of it pass: 1.455 D of them, D in meters.

**B7. Compensation.** Q = sqrt(S^2 - P^2).

**B8. Two halves.** A winding in two halves in series needs V and I, in parallel V / 2 and 2 I. Changed between passes, a place's rating is the least, over the choice of the passes run in parallel, of its highest voltage times its highest current.

## C. The coil that spans 5 m

**C1. The force from the field.** The sled's field B at each piece of a turn (round 53's D4) and the turn's current I give (t x B) . x on each meter, t the direction of the current. Along the active sides (t up or down) that is -t_z B_y. Along the four legs that take the turn back to its end bands it is t_y B_z - t_z B_y. The end runs lie along the track and give nothing. The sum over the turn, as a phasor against its current, gives the thrust.

**C2. The force from the flux.** The flux of the sled's poles through one closed turn by Neumann's integral,

    flux = (mu0 / 4 pi) x double integral of dl . dl' / r

over the turn and all the sled's loops within 45 m, at eight places along a pole pair. Its first harmonic's swing times pi / tau is the force for an ampere in the turn and an ampere-turn in a pole. No field is worked out. The end runs are taken at eight heights in their band.

**Why the legs take force away.** The turn links the flux that goes through any surface with the turn as its edge. A flat turn in the stator's face links all the flux that enters between z = -1 m and +1 m. A turn whose end runs lie 1 m behind the face links the flux through a surface 1 m further back, where the sled's field has fallen by exp(-pi / 6) and has also spread around the top and the bottom of its coils. The flux that bends around the coil's edge goes out through the surface between the legs, and is lost.

**C3. The span.** Two sides S apart catch sin(pi S / (2 tau)) of the first wave, sin(5 pi S / (2 tau)) of the fifth. For 5 m of 6 m: 0.966 and 0.259. The frequency is v / (2 tau) with tau the SLED's pole pitch.

**C4. The plate.** The field B_y(x, z, t) of the stator through the plate, in the plate's own frame, is worked out on 48 by 24 places at 96 moments of 12 m of travel. Each time harmonic n is taken apart into waves of the wave numbers (k_x, k_z). In a sheet of conductance G the stream function psi of the current obeys K^2 psi / G = i w (B - mu0 K psi / 2), K^2 = k_x^2 + k_z^2, so

    psi = i w B / (K^2 / G + i w mu0 K / 2),     heat = K^2 |psi|^2 / (2 G)

on each square meter. The plate's thickness counts up to its skin depth. Round 53's FC5 is the same for one wave. The plate's height is taken as endless bands 8.8 m apart so that its neighbors do not matter; that the current turns back at the plate's edges is in it only as far as the field itself ends there.

**C5. The plate's temperature.** Its largest heat given off as a gray body (0.8) to the stator's cover at 254 K.

**C6. What a layout asks.** A winding that links a share k of the flat winding's flux has k times its back-EMF and k times its thrust for an ampere. (a) The same launch: the current goes up by 1 / k, the tape with it, and the tape's heat as about (1 / k)^2. (b) The same current of 2,088 A at the most: the thrust is k x 83.3 MN until the power reaches 416 GW, and the current falls from there. The launch's time is the sum of m dv / F for 8,996 t. The tape's heat for each cycle then goes as about the cube of the current. The voltage is B1's with E multiplied by k and the coil's own X I for each ampere kept [ASSUMED]. Tool: `tools/round54_layout.py`.
