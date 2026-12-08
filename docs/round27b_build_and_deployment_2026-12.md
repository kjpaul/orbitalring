# Round 27b: the ring in its own plane during the build and the deployment (December 2026)

Brief: `Vol_III/Claude_Code_instructions_round27b_build_and_deployment_2026-12-08.md`.
This is a second document, beside round 27's (`docs/round27_ring_in_its_plane_2026-12.md`).
Tool: `tools/round27b_build_and_deployment.py` (about 15 seconds, needs pymsis). Logs: `runs/round27b_logs/`.
It uses round 27's two models as they stand: **LIN**, the formula for small motions, and **SIM**, the lumped-mass time simulation. No default was changed. Nothing was written into `Vol_III`.

Every number is marked [SIM], [LIN], [formula] or [ASSUMED].

## The short answers

1. **Yes, it is an issue during the build.** From the day the loop is closed the shift doubles every 12.4 minutes, with no tension and no speed between cable and casing. Every other shape grows too, from gravity alone. An arc before closure has the same tendency.
2. **Through the deployment it does not get better.** The shift doubles every 10.8 to 12.4 minutes on every day. Round 27's short-shape test fails from day 1 to the end.
3. **Thrusters on the casing can hold the shift, but not at the size the brief asks about.** The hold is 36 MN of thrust for each meter the ring is off its balance at the build orbit. Held "within 1 m" with thrust on all the time, that is thousands of tonnes of propellant a day. Thrusters work only as a fine trim, centimeters or less.
4. **A hold with no propellant is open in the equations.** A LIM push that varies around the ring reaches the shift's growing motion and steadies it, in the best case (full knowledge, no delay). It asks about 3.8 N for each meter of ring after a 1 m release, the same size as the whole thrust the deployment uses.
5. **The sleds are the same kind of hold as the LIMs**, slower and with large moving loads: 63 sleds of 5,250 t changing speed by 100 m/s every orbit for each meter of shift held.
6. **None of these holds the other shapes.** Thrusters, LIMs and sleds were sized for the shift only, as the brief said to expect. The run confirms it.

## The states

They come from the design run of the deployment in the repository (165 turns, two LIMs, 12 MW): `runs/rising_radius_design_165/ch9_optimal/L2_N165_P12MW/rising_radius_daily.csv`. That run ends on day 361.9. The brief says 368 days; the run's own figure is used.

[ASSUMED, as round 27] bearing stiffness 1e3 N/m²; casing stiffness along its length 0, with 1e12 N beside it. Gravity is a point mass. No lines.

## Part D

### D1. An arc before the loop is closed

Not simulated. Round 27's models are of a closed ring.

As far as its center goes, an arc is a satellite: drag and the uneven field move it and thrusters put it back. But a long thin body lying along its orbit is not at rest in that attitude. Gravity pulls its two ends toward the line through the Earth's center, so it turns away. For a stiff rod the rate is exp(t √3 n), with n the orbit's angular rate: an e-fold time of 8.7 minutes at 527 km. [formula, the standard gravity-gradient result; unverified against a source here] So an arc needs its attitude and its shape held, not only its place. That is more than the station keeping of a satellite.

### D2 and D3. The closed loop on day 0 and through the deployment

[LIN] "Net pull" is gravity's pull on the ring for each meter its center of mass has moved, in the growing motion.

| Day | Altitude | Cable (m/s) | Casing (m/s) | Tension | Shift e-fold | Doubling | Net pull | Even hoop | T (m_c + m_s) | m_c m_s v_rel² |
|---|---|---|---|---|---|---|---|---|---|---|
| 0 | 527.4 km | 7,597.5 | 7,597.5 | 0 | 17.9 min | 12.4 min | 4.49 MN/m | 3.03 MN/m | 0 | 0 |
| 20 | 527.9 | 7,648.6 | 7,150.7 | 2.14 GN | 17.8 | 12.3 | 4.55 | 3.03 | 2.47e14 | 3.08e14 |
| 40 | 531.0 | 7,725.4 | 6,455.4 | 13.88 | 17.6 | 12.2 | 4.66 | 3.03 | 1.61e15 | 2.01e15 |
| 80 | 545.1 | 7,871.2 | 5,048.0 | 68.65 | 17.0 | 11.8 | 5.04 | 3.02 | 7.93e15 | 9.91e15 |
| 120 | 567.2 | 7,993.3 | 3,762.7 | 154.47 | 16.4 | 11.3 | 5.47 | 3.00 | 1.79e16 | 2.22e16 |
| 160 | 589.9 | 8,080.3 | 2,774.4 | 243.44 | 15.9 | 11.0 | 5.73 | 2.98 | 2.81e16 | 3.50e16 |
| 200 | 612.7 | 8,148.8 | 1,946.2 | 333.32 | 15.7 | 10.9 | 5.87 | 2.96 | 3.85e16 | 4.78e16 |
| 240 | 635.5 | 8,205.9 | 1,218.8 | 423.78 | 15.6 | 10.8 | 5.93 | 2.94 | 4.90e16 | 6.07e16 |
| 280 | 658.1 | 8,254.8 | 564.4 | 514.33 | 15.6 | 10.8 | 5.93 | 2.92 | 5.94e16 | 7.35e16 |
| 320 | 679.4 | 8,295.4 | -1.7 | 599.71 | 15.6 | 10.8 | 5.88 | 2.91 | 6.93e16 | 8.56e16 |
| 362 | 700.0 | 8,330.8 | -516.1 | 682.97 | 15.7 | 10.9 | 5.81 | 2.89 | 7.89e16 | 9.73e16 |

Speeds are in the cable's direction, retrograde. The casing passes zero speed against the stars near day 320.

The short-shape test fails on every day after day 0, by about the same 20 %. The tension and the square of the relative speed rise together.

The even-hoop formula gives 3.03 MN/m at the build radius with a point-mass Earth and 115,569 kg/m. (The brief quotes 3.11; I could not reproduce that figure and do not know what it includes.) The model gives 4.49 MN/m, 1.5 times as much, for round 27's reason: the ring is not rigid and mass gathers on the near side.

E-fold time of each shape's growth, minutes [LIN, casing free along the ring]:

| Day | Shape 1 | 2 | 3 | 4 | 8 | 64 | 1,000 |
|---|---|---|---|---|---|---|---|
| 0 | 17.9 | 12.0 | 10.7 | 10.2 | 9.6 | 9.4 | 9.0 |
| 20 | 17.8 | 12.0 | 10.7 | 10.1 | 9.4 | 8.2 | 1.5 |
| 40 | 17.6 | 11.8 | 10.4 | 9.8 | 8.9 | 6.7 | 0.5 |
| 80 | 17.0 | 11.2 | 9.9 | 9.3 | 8.6 | 4.1 | 0.2 |
| 120 | 16.4 | 10.9 | 9.7 | 9.2 | 8.4 | 2.9 | 5.4 |
| 200 | 15.7 | 10.8 | 9.7 | 9.2 | 8.1 | 2.0 | 4.4 |
| 280 | 15.6 | 11.0 | 9.8 | 9.2 | 7.8 | 1.6 | 4.2 |
| 362 | 15.7 | 11.2 | 9.9 | 9.2 | 7.5 | 1.4 | 4.3 |

**The day each shape first grows: day 0, for every shape.** (The 1,000-wave column depends on the assumed bearing stiffness, as in round 27.)

Why the closed loop grows before there is any tension or relative speed. It is not round 27's short-shape cause; that test is 0 against 0 on day 0. It is gravity alone. Each stretch of the ring lies along its orbit, the attitude of D1, and the ring's stiffness along its length ties neighboring stretches together, so a ripple cannot drift apart as free satellites would. The short shapes approach the stiff rod's rate, 8.7 minutes. From about day 20 round 27's cause takes over for the shortest shapes and they grow faster.

[SIM against LIN] A 1 m shift with 49 masses, after 50 minutes: day 0, SIM and LIN agree to three decimals; day 120, 7.496 m both. Shapes 2, 4 and 8 on day 0 with 99 masses, after 25 minutes: SIM differs from LIN by 0.12 %, 0.32 % and 0.71 %.

## Part E

### E1. The standing loads

**Drag.** Atmosphere: NRLMSIS 2.1 through pymsis, the one `altitude_trade.py` uses, at the equator, F10.7 = 135 (solar-cycle mean) and 230 (solar maximum). [ASSUMED] drag coefficient 2.2 on the casing's 10 m width. The air turns with the Earth and the casing starts retrograde, so it meets the air at 8,101 m/s.

| Day | Altitude | Speed through the air | Drag for each meter (F 135; 230) | On the whole ring, along it | Day-night part: net push on the ring |
|---|---|---|---|---|---|
| 0 | 527.4 km | 8,101 m/s | 3.7e-4; 1.6e-3 N/m | 0.016; 0.070 MN | 0.005; 0.022 MN |
| 40 | 531.0 | 6,959 | 2.6e-4; 1.1e-3 | 0.011; 0.050 | 0.004; 0.016 |
| 120 | 567.2 | 4,269 | 5.6e-5; 2.8e-4 | 0.002; 0.012 | 0.001; 0.004 |
| 240 | 635.5 | 1,730 | 3.6e-6; 2.0e-5 | under 0.001 | under 0.001 |
| 362 | 700.0 | 0 | 0 | 0 | 0 |

Drag is small. It acts along the ring and is a brake on the casing, which the LIMs are slowing anyway.

**The Earth's uneven field** (EGM2008, the one-wave terms). Before the casing turns with the Earth the ring sweeps through the field, so the push is not a standing one. Seen from the ring it goes round.

| Day | Net push on the ring | For each meter | It goes round the ring every | [LIN] the casing's circle is carried round a circle of radius |
|---|---|---|---|---|
| 0 | 206.4 MN | 4.76 N/m | 1.49 h | 78 m |
| 80 | 203.7 | 4.68 | 2.18 h | 105 m |
| 160 | 197.3 | 4.51 | 3.70 h | 252 m |
| 200 | 194.1 | 4.42 | 4.97 h | 890 m |
| 240 | 191.0 | 4.34 | 7.07 h | 677 m |
| 320 | 185.2 | 4.18 | 24.0 h | 211 m |
| 362 | 182.6 | 4.11 | it stands still | 194 m |

This is by far the largest load. The radius is the ring's steady answer to the push, not a place of rest; the ring is unstable in every state. The answer is largest near day 200, where the push's period comes near one of the ring's own (round 27 lists them at 5 to 7 hours).

**The Moon and the Sun.** Their pull differs across the ring. It squeezes the ring toward an oval and puts no net push on a centered ring. [formula] The squeeze is 0.103 N/m for the Moon and 0.047 N/m for the Sun. [LIN] The oval it presses in is under 1 m. (GM and distance typed in as standard values.)

### E2. Thrusters on the casing

The hold is thrusters that push back in proportion to how far the casing under them has moved, outward and along the ring. K is that stiffness over the whole ring. The threshold is round 27's "steady in every case" one. [LIN]

| Day | Shift | Radial thrusters only, casing 1e12 N | Shape 2 | Shape 4 | Shape 8 |
|---|---|---|---|---|---|
| 0 | 18.2 MN/m | 18.2 | 18.2 | 18.2 | 18.2 |
| 40 | 15.3 | 15.0 | 15.7 | 17.4 | 24.1 |
| 120 | 10.6 | 9.9 | 15.3 | 33.8 | 107.8 |
| 240 | 8.7 | 7.9 | 21.2 | 71.1 | 271.9 |
| 362 | 8.6 | 7.7 | 28.4 | 107.7 | 427.8 |

On day 0 every shape needs the same 18.2 MN/m: three times the orbit's rate squared times the ring's mass. As the cable speeds up past the casing, the higher shapes need more.

**The requirement in a form that does not depend on the thruster.** Hold at twice the threshold [ASSUMED]: 36.4 MN/m at the build orbit, which is also the largest during the deployment. [ASSUMED, an upper figure] thrust on all the time at K times the distance held within.

| Held within | Thrust in use | For each meter of ring | For each LIM site (88,946) | Impulse in a day | Over the 362 days |
|---|---|---|---|---|---|
| 1 m | 36.4 MN | 0.84 N/m | 410 N | 3.15e12 N s | 1.14e15 N s |
| 10 m | 364 MN | 8.4 N/m | 4,096 N | 3.15e13 | 1.14e16 |
| 100 m | 3,643 MN | 84 N/m | 40,958 N | 3.15e14 | 1.14e17 |

The length of the build is not in the brief or the run, so the build is by the day.

**With a thruster's figures**, at "within 1 m" (multiply by 10 and 100 for the others):

| Thruster and source | Power in all | At each site | Propellant a day |
|---|---|---|---|
| Hall, NASA-457M v2, full power: 46.1 mN/kW, 2,740 s (NASA/TM-2012-217711, NTRS 20120014613, abstract) | 790 GW | 8.9 MW | 117,000 t |
| The same at low power: 76.4 mN/kW, 1,420 s | 477 GW | 5.4 MW | 226,000 t |
| THOR Drive, high-thrust mode, 300 V: about 26 N/MW, 3,900 s (manuscript §36.3 to §36.4), × 0.9 | 1,557 GW | 17.5 MW | 81,800 t potassium |
| THOR Drive, high-thrust mode, 2 kV: about 17 N/MW, 10,100 s (§36.3 to §36.4), × 0.9 | 2,381 GW | 26.8 MW | 31,500 t |
| THOR Drive, tube mode, 20 kV: 6.3 N/MW, 32,000 s (§37.2, Table 37.1), × 0.9 | 6,425 GW | 72.2 MW | 10,100 t |

A site has 12 MW. So a hold "within 1 m" with thrust on all the time is not workable with any of these: it takes the site's whole power or several times it, and thousands of tonnes of propellant a day. Every figure scales with the distance. At 1 cm they are a hundredth: 5 to 64 GW in all and 100 to 2,300 t a day. Thrusters are a fine trim about the balance or nothing. How close the ring can be kept depends on the disturbances and the sensing, which were not modeled.

The uneven field's 206 MN is not to be carried. It goes round the ring, and the ring is let ride it. The hold is about that motion.

Cautions that belong with the THOR Drive figures, from the figures file: none is simulated or measured; the high-thrust mode rests on an unproven millimeter neutralizer spacing; the manuscript gives no mass for a drive, no time for a change of thrust, no running life, and nothing on potassium settling on surfaces.

Paul, not in the manuscript: thrust can change in milliseconds; the drive's mass is inside the 12,000 kg/m; its life is enough; the potassium matters for the upper atmosphere and not the ring. Does the hold need milliseconds? No. The shift's e-fold time is a quarter of an hour and round 27's hold stood a minute of delay. Seconds are enough.

Solar array: the power column is all that is given. No area. I found no figure in the repository for array power for each square meter in this service. [not computed]

**Potassium and the atmosphere.** A thruster that pushes the casing outward fires toward the Earth, and its exhaust ends in the upper atmosphere. One that pushes inward or along the ring fires away or level at 38 to 314 km/s, far above the escape velocity, and leaves. [ASSUMED: straight-line exhaust, no collisions, no magnetic trapping]

For scale, the natural fall: total meteoric input 43 ± 14 t a day, of which potassium ablated into the atmosphere is about 0.01 t a day (Carrillo-Sánchez et al., Geophysical Research Letters 43, 11979, 2016, Table 1).

Two-sided thrusters, a quarter of all thrust outward [ASSUMED], held within 1 m with thrust on all the time:

| THOR Drive point | Potassium toward the Earth | Beside the natural potassium | Beside all meteoric input |
|---|---|---|---|
| 300 V | 20,500 t a day | 2 million times | 476 times |
| 2 kV | 7,900 t a day | 790,000 times | 183 times |
| 20 kV | 2,500 t a day | 250,000 times | 59 times |

Even at a hundredth of that (a 1 cm hold) it is far above the natural fall.

Can the hold be done with drives that fire away from the Earth only? In this picture, yes. The hold pushes the high side of the ring inward and leaves the low side alone. The peak thrust at a site doubles; the total thrust and the potassium stay the same; and none of it is fired at the Earth. [formula] It needs the casing to carry load along its length. It adds a small steady inward push and puts a push into shapes 2 and up, which the thrusters do not hold. Not simulated.

### E3. A hold with no propellant: the LIMs and the expansion joints

The LIMs push the cable one way along the ring and the casing the other, so they cannot push the ring as a whole. They can move mass along it, and gravity then acts differently. This is the idea credited to Breakwell.

Test [LIN]: a LIM push that varies around the ring as shape 1, and an expansion-joint action (a pull in the casing along its length that varies as shape 1). First, whether the shift's growing motion feels the push at all. Then a rule built by the standard least-cost method (LQR) that uses every position and speed of shape 1. [ASSUMED] The rule knows the whole state exactly and acts with no delay. That is the best case.

| Day | LIM thrust the run is using, for each meter | LIM push reaches the growing motion? | Holds? Slowest motion dies in | Largest push after 1 m let go | Ring's largest shift | Joints (casing 1e12 N): holds? Largest pull |
|---|---|---|---|---|---|---|
| 0 | 0 | yes | yes, 9.2 h | 3.78 N/m | 6.9 m | yes, 3.3 MN |
| 20 | 4.54 N/m | yes | yes, 9.7 h | 3.85 N/m | 7.1 m | yes, 3.3 MN |
| 120 | 3.87 N/m | yes | yes, 16.7 h | 4.14 N/m | 7.9 m | yes, 3.4 MN |
| 240 | 2.40 N/m | yes | yes, 36.5 h | 3.98 N/m | 7.7 m | yes, 3.4 MN |
| 362 | 1.61 N/m | yes | yes, 180 h | 3.73 N/m | 7.4 m | yes, 3.4 MN |

So it works in every state, in the best case. The push it asks for a 1 m release, about 3.8 N for each meter of ring, is as large as the whole LIM thrust of the deployment. For a 10 cm release it is a tenth of that. Beside the 12 MW a site has: at the finished ring, 3.7 N/m over a 500 m site at 8,847 m/s is 16 MW, more than the site has; for a 10 cm release 1.6 MW. On day 0 the speed between cable and casing is zero, so the LIM's power is not the limit; its current is, and that figure was not looked up. [not computed]

Not tested: a delay, partial knowledge of the state, any shape but the shift, and the rule in SIM. This shows the route is open. It is not a design.

### E4. The mass driver's sleds

[formula; not simulated]

Before the deployment the casing is in orbit, so a sled at rest on it weighs nothing. A sled driven ahead at w presses outward with m((v + w)² - v²)/a: for the empty 5,250 t sled at 100 m/s, 1.16 MN, which is the book session's 1.2 MN. One driven back presses inward.

But the casing goes round the Earth every 95 minutes, and the sled with it. A sled that keeps one speed pushes outward in every direction in turn and moves the ring's center nowhere. To push the ring one way, a sled has to run fast on one side of the Earth and slow on the other, every orbit. With N sleds spread evenly, the mean push is N m v w / a.

| Held within | Push needed (E2, day 0) | Sleds of 5,250 t at ± 100 m/s | Each speed change needs | LSM power at the peak, each sled |
|---|---|---|---|---|
| 1 m | 36.4 MN | 63 | 0.11 m/s², 0.58 MN | 29 MW |
| 10 m | 364 MN | 631 | the same | the same |
| 100 m | 3,643 MN | 6,307 | the same | the same |

On the way, each sled is a moving point load of 1.16 MN on the casing and through the bearing on the cable, where the bearing carries nothing else before the deployment. Each speed change pushes the casing along the ring with 0.58 MN, back and forth. Both are forces inside the ring. Like the LIMs, the sleds move mass and momentum and leave the pushing to gravity, so E3 applies in kind and these numbers are a size, not a tested hold.

Through the deployment a sled at rest on the casing weighs more each day: 32.7 MN on day 120, 41.6 MN at the finished ring. A resting sled is then a standing load to place, not a control. To change the push it has to change its place around the ring, which takes hours at 100 m/s.

### E6. Which of these the build and the deployment need

| Means | The build and deployment | The finished ring |
|---|---|---|
| Nothing | Not an answer in this model. A 1 m shift is kilometers within three hours. | The same. |
| Thrusters on the casing | They can hold the shift as a fine trim (centimeters). Not at 1 m and up. | The same; the threshold is 8.6 MN/m there. |
| The LIMs moving mass | Open in the equations, best case only. No propellant. | The same. |
| The sleds | The same kind as the LIMs, slower, with large moving loads. | A resting sled is a load to place. |
| Any of them, for shapes 2 and up | No. Each was sized for the shift. | No. |

What steadies the other shapes is round 28's question.

## What the model leaves out

Beyond round 27's list: the arcs before closure; stiffness in bending (round 28); the size of real disturbances; the LIM's thrust limit at rest; any delay or sensing error in E3; the sleds' moving loads in SIM; the way the exhaust really travels; the length of the build.

## Sources

- [NASA NTRS 20120014613, Soulas et al., "Performance Test Results of the NASA-457M v2 Hall Thruster", NASA/TM-2012-217711](https://ntrs.nasa.gov/citations/20120014613). Abstract read; the PDF body could not be read, and the abstract does not name the propellant.
- [Carrillo-Sánchez et al., "Sources of cosmic dust in the Earth's atmosphere", Geophys. Res. Lett. 43, 11979 (2016)](https://pmc.ncbi.nlm.nih.gov/articles/PMC5319002/). Read on PubMed Central.
- THOR Drive figures: `Vol_III/THOR_Drive_figures_for_round27b_2026-12-08.md` (read in full).
