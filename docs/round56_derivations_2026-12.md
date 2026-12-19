# Round 56 derivations: what makes thrust model 4 work

Formulas Y1 to Y10 for `docs/round56_ring_lim_what_makes_model4_work_2026-12.md`. Tools: `tools/round56_lim.py` (the sets, the least time, the runs), `tools/round56_field.py` (the field calculation with the further items), `tools/round56_tape.py` (the tape), `tools/round56_parts.py` (the report's parts). The method of the field calculation is round 49's and round 55's (`docs/round49_derivations_2026-12.md`, V1 to V6; `docs/round55_derivations_2026-12.md`, X1 to X9). Only what is new is given here.

Symbols: tau_p is the pole pitch, k0 = pi / tau_p. l is the LIM's length. v is the plate's speed past the casing, v_s the slip speed. omega = k0 (v + v_s) is the coils' frequency in radians a second, and f = (v + v_s) / (2 tau_p) in hertz. A wave of wave number k is felt by the plate at w' = omega - k v. tau is the time in which a current in the plate dies to 1/e; the halving time is 0.693 tau. N is the turns of a coil, I the coil's current.

## Y1. The least time, with all the limits

Round 55's X9, with the cold plant and the hysteresis worked out instead of taken as 2.5 MW.

At each of 45 speeds from 0.5 m/s to the end speed, and each of 22 slip speeds from 5 m/s to the slip limit, the largest current is found that stays inside every limit. The slip with the most thrust is kept. For a current I at the speed v and the slip v_s:

    thrust of a LIM      F = I^2 x f_table(v r, v_s r)              r = resistivity at 293 K / resistivity at the plate's temperature
    heat in its plate    H = I^2 x h_table(v r, v_s r) / r          (round 49's V3: another resistivity is the same table read at other speeds)
    plate's temperature  T from H by the tool's two-node balance (Y8); T and r are found together by going round five times
    voltage              V = 2 pi f mu0 N^2 tau_p I                 (the tool's formula, lim_physics.calc_coil_voltage)
    hysteresis           P_h = q(I) x (meters of turn in a LIM) x f (Y6)
    cold load of a site  Q = n P_h + leak into the LIM's cold boxes + leak into the bearing's coils (Y7) + 4.8 kW for the bearing's leads [ASSUMED constant; the runs work it out]
    cold plant           P_c = Q x (watts for a watt, Y7)
    site                 P = [ n (F v + H + P_h) / 0.95 + P_c ] / 0.90          n = LIMs at a site; 0.95 and 0.90 are the tool's motor and inverter

The limits: I no more than the tape's limit (Y6); V no more than the voltage limit; T no more than the plate's limit; P no more than the site's power. The first two give a current at once. If the plate's temperature or the site's power is then over its limit, the current is found by halving, 22 times.

The time is the sum over the speed of

    dt = dv / [ K(v) x F(v) x (number of LIMs) ]

K(v) is how fast the speed past the casing grows for each newton of the LIMs' total thrust. It is read from this round's own run of the book's design by model 1 (`runs/round56_logs/sims/quick_model1/rising_radius_daily.csv`), as in round 55. It is the ring's mechanics and has nothing to do with the thrust model. It is for the book's hardware of 10,686 kg on each meter. The runs size the cable again for each set's plates, and the difference is under 1%.

Checks: round 55's leading case gives 2,118 days here; round 55's X9 had "above 2,000" and its quick run 2,184. The quick runs of this round come within 2% of the least time (`partC3_runs.txt`).

## Y2. Why the pole pitch decides it

Take a plate with one time tau under an endless wave. Round 49's V2 gives the push on each meter of plate as

    F' = E k0 x (w' tau) / (1 + (w' tau)^2),        w' = k0 v_s

E is set by the field's strength and the plate's shape, and it does not change with the resistivity. So:

- **The most push is E k0 / 2, at w' tau = 1.** That is at the slip speed v_s* = 1 / (k0 tau) = tau_p / (pi tau).
- **The heat at that point is F' x v_s*.** A plate whose best slip is high pays for its push with heat.

For the 2.2 m plate tau is 82 ms at 293 K, and it hardly changes with the pole pitch (round 49). So:

| Pole pitch | Best slip, tau_p / (pi tau) | Push for the same field, E k0 / 2 |
|---|---|---|
| 100 m | 389 m/s, above the 200 m/s limit | 1 |
| 25 m | 97 m/s | 4 |
| 12.5 m | 49 m/s | 8 |
| 5 m | 19 m/s | 20 |

FORMULA. The field calculation gives 12 times the thrust for an ampere at 12.5 m against 100 m at walking pace (`partB2_pole_pitch.txt`: 20,353 N against 1,718 N at 183.1 A), because the 100 m coil is also held to a slip below its best.

**The ends.** A LIM alone has a field of many waves around the main one. The main lobe of them is 2 pi / l wide in wave number. The plate runs with the wave of wave number omega / v = k0 (1 + v_s / v). Waves shorter than that run slower than the plate and hold it back. The whole main lobe runs faster than the plate only if

    k0 v_s / v > 2 pi / l,       which is       (v_s / v) x (l / tau_p) > 2        (slip x number of poles > 2)

This is the motor builders' rule for the end effect (Laithwaite's "eight poles or more" [M55], Duncan's Q [M52]). At the end of the deployment, with 200 m/s of slip the slip is 2.2%:

| Pole pitch, LIM | Poles | Slip x poles at 8,847 m/s, 200 m/s of slip |
|---|---|---|
| 100 m, 300 m | 3 | 0.07 |
| 25 m, 300 m | 12 | 0.27 |
| 12.5 m, 300 m | 24 | 0.53 |
| 12.5 m, 500 m | 40 | 0.88 |
| 5 m, 500 m | 100 | 2.2 |

FORMULA. With 100 m poles the plate sees a field that hardly moves over it while it passes. Round 55's X6 says the same thing with the plate's time: the share of the settled push that a LIM gets is 1 - (1 - exp(-Q)) / Q with Q = l / (v tau), which is Duncan's Q. That share is 0.22 at the end for the leading case and it does not depend on the pole pitch. What the short pitch changes is the settled push itself, which is 8 to 20 times larger, and at a slip the controller is allowed.

**The voltage does not change with the pitch.** A coil half as long has half the inductance and runs at twice the frequency: V = 2 pi f mu0 N^2 tau_p I with f = (v + v_s) / (2 tau_p) is pi (v + v_s) mu0 N^2 I. The frequency does change: 45 Hz at 100 m, 362 Hz at 12.5 m, 905 Hz at 5 m, at the end.

## Y3. Ends that are turned down

A turn is a rectangle. In the wave picture its two long sides are currents along the ring at the two edges, and its two ends are currents across the ring. Round 49's `Coil.flux` adds the flux that each makes in the plate's sheets through the same kernel, K0(k r) / 2 pi.

A turn whose ends are bent straight away from the plate by h has: its two sides where they were; two short legs at each end that run away from the plate; and the crossing h farther from the plate. The legs' vector potential points away from the plate, and the currents in the plate's sheets run in the sheets, so the legs make no flux in them. So the only change is that the crossings' part of the flux is worked out at the distance (gap + h) in place of the gap (`round56_field.flux56`). With h = 0 it is round 55's to the last digit (`check_field56.txt`).

## Y4. End coils with fewer turns, and short coils

- **Fewer turns in the end coils:** the first and the last coils of a LIM are weighted (1/2, or 1/3 and 2/3). This is the same for the field whether it is fewer turns or less current.
- **Short-pitched winding:** every coil is 5/6 or 2/3 of a pole pitch long, and still begins a third of a pitch after the one before. In an iron motor this needs two layers. It is the usual way to take the 5th and 7th waves out of a winding.

Both are in `round56_field.coil_waves`.

## Y5. Slit plates

**Slit along the ring.** No current can cross a slit, so the plate's stream function is zero on every slit, as it is on the plate's edges. The sheets' cells at the slits are taken out (`round56_field.sheets56`). The strips still feel each other's field. Check: the mesh with even cells and no slit gives the graded mesh's answer within 0.3%.

**Cut across the ring into bars.** A bar b long along the ring carries a current that runs out along one of its long edges and back along the other. For a field that changes slowly, the heat in each square meter of plate is the textbook's d b^2 (dB/dt)^2 / (12 rho). The bar's own times and strengths are round 49's sheets for a strip b wide (`round56_field.Across`). The field through the bar is the coils' field where the bar lies, wave by wave. Two things are left out, and both are marked ASSUMED in the tool: the field of one bar's currents at its neighbors, and the turn of the current at the bar's two ends. It is good for bars much shorter than the plate is wide.

**What slits do.** Both kinds shorten the plate's time and weaken its grip on the field together. The plate's main time (293 K): whole 82 ms; in 2 strips 31 ms, in 4 strips 11 ms; bars 1.0 m long 33 ms, 0.3 m 7 ms. They do what a higher resistivity does, and no more.

**In lengths with gaps.** The cable stretches 2.5%. The largest elastic strain of any metal here is under 1% [M62 to M67], so a plate fixed to the cable has to be in separate lengths. A length much longer than the plate is wide behaves as the whole plate, except within about a plate's width of each end, where the current has to turn. Lengths of 10 m or more with 2.5% of gap lose about 2.5% of the thrust (the gap) and a little more (the ends); this was not run. Lengths shorter than the plate is wide are the bars above.

## Y6. The tape at any temperature

`lim_hysteresis.py` has the winding and the rule, and they are not changed: the turns lie flat, edge to edge, each the tape's width and 1.06 mm of insulation wide; the field at every tape is the field of all the others; every tape is held to half of its measured limit at its own field and angle; the loss is Brandt and Indenbom's for the field through each tape's face, and Norris's for its own current.

It reads the tape's limit from one file, for 70 K. `round56_tape.py` reads the same measurement at other temperatures, from the files in `D:\AST\ORE\Superconductors\Theva_data` named `<T>K angle dependences.xlsx` (Pantoja and Strickland 2024, the Theva Advanced Pinning tape TPL4622-AP, figshare 10.6084/m9.figshare.25893079.v2). Each has one sheet for each field from 0 to 8 T, with the critical current for each centimeter of width against the angle. 68 K is read between the 65 K and the 70 K files on a straight line in the logarithm of the current.

Checks: the repository's `data/THEVA_Robinson_70K_angle_dependence.csv` is the 70 K file to the last digit (1,260 points). For 165 turns in 2 layers of 3 mm at 70 K this gives a coil limit of 184.0 A. `lim_config.py` has 183.1 A, which was worked out for 208 turns. The book's winding keeps 183.1 A here; every other winding has its own figure.

The hysteresis of a LIM is q(I) x (meters of turn) x f, with q in joules for each meter of turn and each cycle. The meters of turn in a LIM are 2 (coil width + tau_p) x N x 3 l / tau_p, which is `lim_config.L_HTS_LIM`.

**What is not in it.** The loss in the tape's copper and silver grows with the square of the frequency. For one tape with its own current it is about 1% of the hysteresis at 60 Hz, about 10% at 400 to 500 Hz, and as large as the hysteresis at 1 to 5 kHz [M49]. The tool counts hysteresis only. At the frequencies of the short pole pitches this matters, and it is in the list of what was not run.

## Y7. The cold plant

Watts of compressor for a watt taken out at T and given up at 400 K:

    w = (400 - T) / (T x eta)

- **The book's rule,** Equation 14.1: eta = 0.05. At 70 K that is 94 W for a watt.
- **The tool,** in the site's power, lifts from 77.4 K (`T_LN2_BOIL`) and not from 70 K: 83 W for a watt. Its radiator's width is worked out from 70 K. The runs at 70 K are the tool as it is. For any other coil temperature the rule is Equation 14.1's form at that temperature, for the LIM's coils only. The bearing's coils stay on nitrogen at the tool's 83 W.
- **Plants of today:** eta = 0.30 at 70 K, 0.40 at 40 K, 0.206 at 20 K, looked up in round 44 (C4 to C7 in `runs/round44_logs/lookup_cryo.md`), with 0.35 at 50 K and 0.30 at 30 K taken between them [ASSUMED]. That is 16 W for a watt at 70 K.

The leak into the bearing's cold coils is round 55's X8: 5 W/m2 x (T^4 - 77.4^4) / (300^4 - 77.4^4) over 2,000 m2 a site, with T the cable's temperature. It is 10 kW at 300 K and 77.5 kW at 500 K. This is the main figure in this round (`LEV_COIL_T_REF = 300.0`). The tool as it is has 10 kW at every temperature, and stands beside it.

## Y8. The plate's heat limit

The tool's two-node balance (`lim_physics.calc_two_node_thermal`): the plates' heat is spread over the whole cable; the cable radiates from A_c = 7.5 m2 on each meter at an emissivity of 0.85 to the casing wall at 0.85; the wall gives the heat to A_r = 0.75 m2 of warm radiator on each meter of ring at 0.9.

    heat on each meter      q = (LIMs at a site) x H / 500 m + 100.55 W/m from outside
    wall                    T_w^4 = q / (0.9 sigma A_r)
    cable and plates        T^4 = T_w^4 + q / (0.74 sigma A_c)

At T = 500 K this gives q = 2,133 W/m, the wall at 486 K, and H = 508 kW in each of two plates. The wall is only 14 K cooler than the plates. **So it is the warm radiators that hold the plates at 500 K, and not the plates' own surface.** With 3.0 m2 of radiator on each meter the same 500 K allows 1,584 kW in each plate, and with the plates held to 400 K the 0.75 m2 allows 193 kW.

## Y9. What a set costs

    tape in a LIM           (meters of turn) x layers x tape width x 80 um x 8,890 kg/m3
    plates                  2 x (plates on each side) x density x thickness x width          kg on each meter of cable
    hardware                plates + 4 x 0.200 x 1.4 x 7,870 = plates + 8,814 kg             (the bearing's plates, as the tool has them)

"Counted" means that the ring is sized again for that hardware (`ORBITAL_RING_HW_KGM`, the quadratic of Chapter 3), as in round 55's X7.

## Y10. The slip in the runs

The tool's rule "best" (round 55) sends the slip to the value that gives the most thrust for an ampere. That is the right slip while the coil's current is what limits the LIM. Once the site's power or the plate's heat limits it, a lower slip gives more thrust, because it wastes less in the plate. In this round's runs the slip aims at the best slip of Y1 at each speed, read from a file that the least-time calculation writes (`slip_curve.json` in each run's folder). `lim_physics.optimal_slip_speed` is replaced for the run by a reader of that file. The controller, its limits and everything else are the tool's. The leading sets were also run with the tool's own rule, for comparison.

## What the runs put in from outside

`lim_config.py`, `lim_physics.py` and `lim_simulation.py` are not changed in this round. A run's own process puts in, and prints on its first lines:

| What | How | When |
|---|---|---|
| A metal that `lim_config.py` does not have | `get_material_properties` answers for it | Aluminum alloy, copper, Ti-6Al-4V, stainless steel, a resistivity as a number |
| The tape at another temperature | `lim_hysteresis.ic_tape` reads that temperature's file | Coils not at 70 K |
| The cold plant | The LIM coils' part of the cold load is lifted from their own temperature | Coils not at 70 K, or plants of today |
| The field's case | `field_case()` gives the set's case with its further keys | Ends turned down, graded or short coils, slit plates, tapes that are not 3 mm |
| The slip aimed for | Y10 | Every model 4 run, unless it says "the tool's own rule" |

## References

In `runs/round56_logs/lookup_round56.md`, entries [M1] to [M67], each marked as opened, seen as a search result only, or from memory. Those used above:

- [M10] P. D. Desai, H. M. James, C. Y. Ho, "Electrical Resistivity of Aluminum and Manganese", J. Phys. Chem. Ref. Data 13(4), 1131-1172 (1984).
- [M11] ASM Aerospace Specification Metals, "Aluminum 6061-T6; 6061-T651" datasheet.
- [M15] CRC Handbook of Chemistry and Physics, 84th ed., Section 12, as tabulated on Wikipedia, "Electrical resistivities of the elements (data page)".
- [M18] Titanium Metals Corporation, "TIMETAL 6-4" datasheet TMC-0150 (2000).
- [M21] British Stainless Steel Association, "Elevated temperature physical properties of stainless steels".
- [M49] F. Grilli, E. Pardo, A. Stenvall, D. N. Nguyen, W. Yuan, F. Gomory, "Computation of Losses in HTS Under the Action of Varying Magnetic Fields and Currents", IEEE Trans. Appl. Supercond. 24(1), 8200433 (2014).
- [M52] J. Duncan, "Linear induction motor - equivalent-circuit model", IEE Proceedings B 130(1), 51-57 (1983), as given in Heidari et al., Electronics 10(8), 933 (2021).
- [M55] E. R. Laithwaite, "Linear Electric Machines - A Personal View", Proc. IEEE 63(2) (1975), as cited on Wikipedia, "Linear induction motor".
- The tape: A. Pantoja and N. Strickland, "Critical current characterisation of THEVA Pro-Line Advanced Pinning 2G HTS superconducting wire" (2024), figshare, doi 10.6084/m9.figshare.25893079.v2.
