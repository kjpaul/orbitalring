# Round 49: the reaction plate of the ring's LIMs, checked by an independent method

Report for Paul, 16 December 2026. Brief: `Claude_Code_instructions_round49_lim_plate_independent_check_2026-12-15.md`. Tools: `tools/round49_plate.py` (the solver), `tools/round49_lim_check.py` (cases and runs), `tools/round49_parts.py` (the parts). Formulas: `docs/round49_derivations_2026-12.md` (V1 to V9). Logs: `runs/round49_logs/`. Scope: only the LIMs in the casing that drive the cable, and the deployment. No existing file was changed, model 1 is still the default, and the book was not edited.

## The plain answer

**Round 41 stands.** I tried to break it with a method that shares no code with it and could not. The currents in the plate die in 43 ms, not in the model's 0.88 s. With the titanium aluminide plate, the 100 m pole pitch and the coils as the book describes them, the LIMs do not deploy the ring.

**The real coils make it worse.** Round 41 took a smooth wave. The field of a real coil stops sharply at the coil's ends, and the plate is dragged at every end it runs past. As wound, the titanium aluminide plate does not get past about 3 m/s.

**There are two ways back to about a year, and the better one keeps titanium aluminide.** The plate's metal was not the mistake. The 100 m pole pitch is wrong for it.

| | The book | A. Titanium aluminide, 10 m pole pitch | B. Aluminum, 100 m pole pitch |
|---|---|---|---|
| Length of each LIM, in every 500 m | 300 m | 400 m | 400 m |
| Ends of the coils' turns | Not described | Spread over 3.3 m | Spread over 33 m |
| **Deployment** | 368 days | **368.5 days** | **413 days** |
| **Thrust of a LIM at the end** | 401 N | **438 N** | **378 N** |
| Hottest plate, hottest casing wall | 345 K, 335 K | 400 K (held there), 389 K | 396 K, 384 K |
| Most heat in one plate | 95 kW | 193 kW | 184 kW |
| Cold load of a site, compressors | 33 kW, 2.8 MW | 46 kW, 3.9 MW | 56 kW, 4.6 MW |
| Largest coil current, voltage | 183 A, 100 kV | 61 A, 32 kV | 183 A, 100 kV |
| Frequency at the end | 44 Hz | 447 Hz | 44 Hz |
| Stator tape on each meter of ring | 5.2 kg | 8.1 kg | 6.9 kg |
| Hardware on each meter of cable | 10,686 kg | 10,686 kg | 10,110 kg |

A and B are SIM, at the full time step, with a correction to the cold load that the tool does not have (see Part B). With the same correction the book's own run takes 364 days.

**I recommend A.** It leaves the cable as it is, keeps the 368 days, and uses a third of the current. Its price is an inverter and a winding at 447 Hz in place of 44 Hz, and the loss of the tape at that frequency is only partly counted.

**Three things for Paul to rule on.**

1. **The plate and the pole pitch:** A or B. My recommendation is A.
2. **LIMs of 400 m in every 500 m,** which both need. With 300 m, A takes 419 days.
3. **Two sentences in Chapter 9:** that the sites run as one wave around the ring, and that the ends of each coil's turns are spread along the ring.

## How the figures are marked

- **SIM** is a run of `lim_simulation.py` at its full time step. The plate's thrust and heat come from this round's solver.
- **FORMULA** is worked out in the derivations file. The solver's own results are FORMULA in this sense. All of Parts A and C is FORMULA unless it says otherwise.
- **ASSUMED** is a figure I had to choose. They are listed near the end.

A helper agent looked up the literature and the material values in this round. I read the measurement of Part A5 myself. For the rest, each source says whether the full text was read.

## Part A. Is round 41 right?

### 1. Where the model's three formulas come from

They are in the repository's first commit (2 January 2026, `lim_deployment_sim.py`), in a function described as the "Narrow Plate Eddy Current Model". That code had a coil 0.5 m wide and an aluminum plate 50 mm thick, and no separate width for the plate. The plate's width is in `lim_config.py` today, but the thrust does not use it. I found no source cited for the formulas.

The picture behind them is drawn in the code: a loop that crosses the plate under one pole, runs 100 m along it, and crosses back under the next pole.

| Formula | What it would be right for | The design's plate |
|---|---|---|
| Voltage (4 / pi) v_slip B w | A loop as wide as the coil | The plate is 1.2 m wide and the coil 2.0 m |
| Resistance rho x pitch / (thickness x width) | One bar as wide as the plate, with the way back free, as in a ladder with heavy side bars | The current goes out on one half of the width and back on the other: four times the resistance |
| Inductance (mu0 x pitch / pi) ln(pitch / width) | Two bars a pole pitch apart | The two halves are about 0.6 m apart |

The text of Volume II, Chapter 38, gives the loop's resistance as rho x 2 pitch / (width x thickness), which is twice what the code has.

I could not find one plate that all three formulas fit at once. The design's plate fits none of them.

### 2. The literature on a narrow secondary

The standard factor is Russell and Norsworthy's (1958), and Bolton's (1969) adds the plate's own field. The originals could not be opened. The formulas are from works that restate them, which were read [1], [2], [3].

- **What they assume** (my reading of the formulas). The stator and the plate sit between iron faces a small gap apart. The field is even across the gap. The plate is at least as wide as the stator.
- **What carries over to a winding with no iron.** The resistive part does: it only says how current closes in a strip under a given field. The part for the plate's own field does not, because it needs the gap between the iron faces, and here there is none.

For this plate the resistive factor is 0.000118. I could still choose the gap so that Bolton's plate has this plate's own time. It comes out at 1.19 m, about the width of the plate.

Thrust of 300 m of an endless wave at 104.8 A, titanium aluminide at 250 K:

| Slip | The model | Factor alone | Bolton, gap fitted | Round 41 | Round 49 |
|---|---|---|---|---|---|
| 20 m/s | 340 N | 24 N | 24 N | 24 N | 24 N |
| **36.7 m/s** | **402 N** | **45 N** | **45 N** | **45 N** | **45 N** |
| 100 m/s | 257 N | 122 N | 120 N | 120 N | 119 N |
| 400 m/s | 72 N | 487 N | 377 N | 381 N | 381 N |
| 700 m/s | 41 N | 852 N | 453 N | 466 N | 466 N |
| 1,000 m/s | 31 N | 1,217 N | 439 N | 462 N | 463 N |

The resistive factor owes nothing to round 41, and at the design's slip it alone gives a ninth of the model's thrust.

### 3. The plate seen from above

Round 41 solved a slice in cross-section and stepped it in time. I solved the plate from above, as eight stacked sheets whose currents turn where they will. The field is taken apart into waves, and there is no time stepping.

**The tool against known answers:**

| Known answer | Here | Known |
|---|---|---|
| Heat of a strip in a slow field | 40,500 | 40,506 |
| Slowest time of a thin strip with no iron (Brandt [4]), in his units | 1.5656 | 1.5661 |
| Time of a wave in a very wide sheet | 0.558 ms | 0.563 ms |
| Drag of a coil over a wide sheet, at four speeds | Within 1.1% | |

**The time in which the plate's currents die:** 43.3 ms for titanium aluminide and 1.38 s for aluminum, at 250 K. It hardly changes with the pole pitch, from 1,000 m down to 10 m. It depends on the plate.

**The sites as built, with round 41's smooth wave.** Thrust of a LIM and heat in its plate, 104.8 A and 36.7 m/s of slip. A minus sign is a force against the cable's motion.

| Plate past casing | Titanium aluminide, round 49 | Titanium aluminide, round 41 | Aluminum, round 49 | Aluminum, round 41 |
|---|---|---|---|---|
| 100 m/s | -43 N | -47 N | 227 N | 225 N |
| 1,000 m/s | -80 N | -83 N | 233 N | 233 N |
| **8,847 m/s** | **-32 N, 512 kW** | **-32 N, 506 kW** | **255 N, 102 kW** | **255 N, 93 kW** |

Round 41's deployment with aluminum, run again with my plate and the tool's own slip rule, takes 520 days against its 523 (SIM).

**One more thing this shows.** The currents turn around within about a plate's width, not within a pole pitch. So the plate can be cut into lengths. A length of 12 m keeps 94% of the thrust of an uncut plate, and 25 m keeps 97%. This is needed: the cable stretches by 2.5% in the deployment, and neither metal can follow it. Between lengths of 12 m the gap opens by 300 mm.

### 4. The field of the real winding

This is what round 41 left out, and it matters more than I expected.

**Across the plate's width.** In the middle of the plate's thickness the traveling wave is 12.4 to 13.4 mT, where the model has 14.25 mT everywhere. This takes "coil width 2 m" as the width of the middle turn, as the tape length in `lim_config.py` does. If the outer turn is 2.0 m wide, the field is stronger over the middle of the plate, and an aluminum plate gets 317 N in place of 216 N. The book should say which it is.

**The part that does not travel.** A coil stands still. Its field begins and ends where its end turns are. With coils 100 m long and 33 m apart, the wave is a staircase, and the plate runs into every step. Each step drags on the plate as the end of a LIM does. There are twelve in each LIM.

Net thrust of a LIM at 104.8 A:

| Plate past casing | Titanium aluminide, 200 m/s of slip, sharp ends | The same, ends spread over 33 m | Aluminum, 36.7 m/s of slip, sharp ends | The same, ends spread |
|---|---|---|---|---|
| 3 m/s | -3 N | 124 N | 2 N | 260 N |
| 10 m/s | -218 N | 105 N | 11 N | 266 N |
| 30 m/s | -328 N | 106 N | 121 N | 270 N |
| 1,000 m/s | -26 N | 132 N | 202 N | 212 N |
| 8,847 m/s | 65 N, 1,030 kW | 116 N, 440 kW | 221 N, 159 kW | 208 N, 88 kW |

- **With sharp ends the titanium aluminide plate is stuck at about 3 m/s.**
- **An aluminum plate just gets through,** with 68 N for a LIM at 8 m/s, at the best slip and full current.
- **The cure costs no tape.** Let each turn end a little farther along the ring than the one before, so that the 165 turns end over a third of a pole pitch. One coil's field then fades out while the next one's comes up.

**The coil's voltage** by the winding's own field is 1.10 times the model's figure. I did not put this in the runs.

### 5. A measurement

A LIM measured with its plate narrow against the pole pitch: **NOT FOUND**.

The nearest is a set of tests at Argonne National Laboratory [5], made to check methods like this one. A magnet is held at and over the edge of an aluminum strip 101.6 mm wide and 6.4 mm thick. The strip runs past at 36.1 m/s, with no iron. I read the measured values off the paper's Figure 2, to about 0.05 N. The magnet is the paper's own equivalent loop. The paper does not give the strip's conductivity, so I took a similar rig's, 2.459 x 10^7 S/m [6] (ASSUMED). Nothing else was chosen.

The first column is how far the magnet's edge stands inside (+) or outside (-) the strip's edge, in gap heights.

| Magnet's place | Lift: measured, here | Drag: measured, here | Side force: measured, here |
|---|---|---|---|
| +3 (in the middle) | 4.19, 4.21 N | 1.50, 1.50 N | 0, 0 N |
| +2 | 4.28, 4.18 N | 1.55, 1.51 N | 0.19, 0.20 N |
| +1 | 3.80, 3.85 N | 1.54, 1.52 N | 0.55, 0.71 N |
| +0.5 | 3.28, 3.27 N | 1.41, 1.45 N | 1.04, 1.08 N |
| 0 (edges flush) | 2.34, 2.28 N | 1.19, 1.21 N | 1.27, 1.31 N |
| -0.5 | 0.95, 1.17 N | 0.74, 0.81 N | 1.16, 1.13 N |
| -1 | 0.42, 0.39 N | 0.48, 0.41 N | 0.65, 0.67 N |

Drag is within 3% where the magnet is over the strip, and 9 and 15% off where it hangs over the edge. The worst figures are one side force (29% off) and one lift (23% off). The paper states an error of 5%. With 2.2 or 2.7 x 10^7 S/m the lift in the middle is off by 5% either way.

This tests how currents run at the edge of a strip with no iron, and the drag of a plate that runs through a field. It does not test a wave 200 m long.

### 6. One table

A LIM at the end of the deployment: 8,847 m/s, 104.8 A, plate at 250 K.

| Method | Plate's time | Best slip, endless wave | Thrust and heat at 36.7 m/s of slip | Best thrust at 5 to 200 m/s of slip |
|---|---|---|---|---|
| **The model,** titanium aluminide | 0.88 s | 36 m/s | 402 N, 15 kW | 402 N at 37 m/s |
| **Titanium aluminide** | | | | |
| Bolton's factor, gap fitted, no ends | 43 ms | 763 m/s | 45 N, 2 kW | 227 N at 200 m/s |
| Round 41 | 43.5 ms | 813 m/s | -32 N, 505 kW | 74 N at 200 m/s |
| Round 49, smooth wave | 43.3 ms | 813 m/s | -32 N, 512 kW | 74 N at 200 m/s |
| Round 49, coils with sharp ends | 43.3 ms | 813 m/s | -23 N, 1,002 kW | 65 N at 200 m/s |
| Round 49, ends spread | 43.3 ms | 813 m/s | 36 N, 415 kW | 116 N at 200 m/s |
| **Aluminum** | | | | |
| Bolton's factor, gap fitted, no ends | 1.4 s | 24 m/s | 418 N, 15 kW | 454 N at 24 m/s |
| Round 41 | 1.38 s | 25 m/s | 255 N, 93 kW | 269 N at 25 m/s |
| Round 49, smooth wave | 1.38 s | 25 m/s | 255 N, 102 kW | 268 N at 25 m/s |
| Round 49, coils with sharp ends | 1.38 s | 25 m/s | 221 N, 159 kW | 230 N at 28 m/s |
| Round 49, ends spread | 1.38 s | 25 m/s | 208 N, 88 kW | 216 N at 28 m/s |

## Part B. The ways back, each as a full run

All are SIM: the book's design (165 turns, 12 MW a site, two LIMs, 100 kV, the rising radius) at the full time step. The turns' ends are spread over a third of a pole pitch unless the row says otherwise.

**The slip rule.** The tool's controller was tuned to the model's plate. It holds 2% of the speed until a limit binds, and takes 15 days to follow a change. I let it hold the plate's best slip. For round 41's aluminum case that shortens 520 days to 507.

**The tool's cold load is too low when the plates run hot.** The heat that leaks from the warm cable into the bearing's cold coils is meant to be 5 W/m2 at 300 K. The tool compares the cable's temperature with itself, so it gives 10 kW a site at every temperature. By the T^4 rule it is 17 kW at 345 K, 32 kW at 400 K and 77 kW at 500 K (FORMULA V9). The first two tables are the tool as it is. The third has the leading cases run again with this put right.

**The runs: time, thrust and heat.** The heat is the tool's maximum after the first day. 508 kW is where the tool's 500 K limit holds the plates back.

| Way | Days | Thrust of a LIM at the end | Most heat in a plate | Hottest plate, casing wall | Warm radiators, W on each meter of ring |
|---|---|---|---|---|---|
| The book (model 1) | 368 | 401 N | 95 kW | 345, 335 K | 481 |
| As built, sharp ends | Never | Stuck at 3 m/s | | | |
| As built, ends spread | 1,832 | 93 N | 508 kW | 500, 486 K | 2,133 |
| The same, slip to 1,000 m/s | 1,340 | 156 N | 508 kW | 500, 486 K | 2,133 |
| **1. Aluminum, LIMs 300 m, sharp ends** | 614 | 227 N | 508 kW | 500, 486 K | 2,133 |
| Aluminum, LIMs 300 m | 591 | 216 N | 274 kW | 433, 421 K | 1,197 |
| Aluminum, LIMs 350 m | 454 | 292 N | 219 kW | 411, 400 K | 977 |
| Aluminum, LIMs 400 m | 385 | 379 N | 200 kW | 403, 392 K | 901 |
| Aluminum, LIMs 500 m, no gaps | 339 | 452 N | 82 kW | 335, 325 K | 429 |
| **2. Titanium aluminide, pole pitch 10 m** | 320 | 460 N | 508 kW | 500, 486 K | 2,132 |
| Pole pitch 20 m | 353 | 435 N | 508 kW | 500, 486 K | 2,133 |
| Pole pitch 50 m | 690 | 263 N | 508 kW | 500, 486 K | 2,133 |
| 10 m, LIMs 400 m | 313 | 467 N | 508 kW | 500, 486 K | 2,132 |
| 20 m, LIMs 400 m | 336 | 452 N | 508 kW | 500, 486 K | 2,133 |
| 10 m, LIMs 400 m, plate held to 400 K | 341 | 467 N | 193 kW | 400, 389 K | 874 |
| **3. Titanium aluminide, plate 2.4 m, coil 3 m** | 876 | 219 N | 508 kW | 500, 486 K | 2,133 |
| Plate 3.2 m, coil 4 m | 739 | 266 N | 508 kW | 500, 486 K | 2,133 |
| **4. 50 mm aluminum on 150 mm titanium aluminide** | 588 | 216 N | 508 kW | 500, 486 K | 2,133 |
| 100 mm on 100 mm | 591 | 216 N | 355 kW | 459, 446 K | 1,519 |
| **5. Aluminum 1.6 m wide** | 381 | 374 N | 322 kW | 449, 436 K | 1,387 |
| Aluminum 2.0 m wide | 338 | 458 N | 324 kW | 450, 437 K | 1,398 |
| Aluminum, LIMs 300 m, outer turn 2.0 m wide | 424 | 318 N | 352 kW | 459, 446 K | 1,510 |
| Aluminum, LIMs 400 m, outer turn 2.0 m wide | 342 | 452 N | 265 kW | 429, 417 K | 1,160 |
| **6. Alloy 6101-T6, LIMs 400 m** | 386 | 378 N | 224 kW | 414, 402 K | 998 |
| Alloy 6061-T6, LIMs 400 m | 388 | 377 N | 254 kW | 425, 413 K | 1,118 |
| The same, plate held to 400 K | 400 | 377 N | 193 kW | 400, 389 K | 874 |

**The same runs: radiators, hardware, stator and the brake.** The last column is FORMULA, at 8,847 m/s with the coil at its limits.

| Way | Frequency at the end | Most hysteresis in a LIM | Cold radiator's width | Hardware on each meter of cable | Tape on each meter of ring | All LIMs: drive, brake |
|---|---|---|---|---|---|---|
| The book (model 1) | 44 Hz | 6.8 kW | 5.4 m | 10,686 kg | 5.2 kg | 71 MN |
| As built, ends spread | 45 Hz | 3.7 kW | 4.3 m | 10,686 kg | 5.2 kg | 20, 16 MN |
| The same, slip to 1,000 m/s | 49 Hz | 1.7 kW | 3.6 m | 10,686 kg | 5.2 kg | 34, 42 MN |
| **1.** Aluminum, LIMs 300 m, sharp ends | 44 Hz | 8.4 kW | 5.8 m | 10,110 kg | 5.2 kg | 41, 43 MN |
| Aluminum, LIMs 300 m | 44 Hz | 10.7 kW | 6.5 m | 10,110 kg | 5.2 kg | 39, 38 MN |
| Aluminum, LIMs 350 m | 44 Hz | 9.6 kW | 6.3 m | 10,110 kg | 6.0 kg | 52, 52 MN |
| Aluminum, LIMs 400 m | 44 Hz | 8.6 kW | 6.3 m | 10,110 kg | 6.9 kg | 68, 68 MN |
| Aluminum, LIMs 500 m, no gaps | 44 Hz | 7.3 kW | 6.1 m | 10,110 kg | 8.6 kg | 105, 107 MN |
| **2.** Titanium aluminide, pole pitch 10 m | 447 Hz | 3.7 kW | 4.5 m | 10,686 kg | 6.1 kg | 428, 431 MN |
| Pole pitch 20 m | 226 Hz | 4.8 kW | 4.8 m | 10,686 kg | 5.6 kg | 193, 195 MN |
| Pole pitch 50 m | 90 Hz | 4.7 kW | 4.6 m | 10,686 kg | 5.3 kg | 62, 59 MN |
| 10 m, LIMs 400 m | 447 Hz | 2.9 kW | 4.6 m | 10,686 kg | 8.1 kg | 774, 795 MN |
| 20 m, LIMs 400 m | 226 Hz | 3.6 kW | 4.7 m | 10,686 kg | 7.4 kg | 344, 364 MN |
| 10 m, LIMs 400 m, plate held to 400 K | 447 Hz | 1.4 kW | 4.1 m | 10,686 kg | 8.1 kg | 774, 795 MN |
| **3.** Titanium aluminide, plate 2.4 m, coil 3 m | 45 Hz | 1.4 kW | 3.6 m | 12,558 kg | 5.2 kg | 66, 64 MN |
| Plate 3.2 m, coil 4 m | 45 Hz | 1.3 kW | 3.5 m | 13,806 kg | 5.3 kg | 79, 80 MN |
| **4.** 50 mm aluminum on 150 mm titanium aluminide | 45 Hz | 10.1 kW | 6.3 m | 10,542 kg | 5.2 kg | 39, 38 MN |
| 100 mm on 100 mm | 45 Hz | 10.5 kW | 6.5 m | 10,398 kg | 5.2 kg | 39, 38 MN |
| **5.** Aluminum 1.6 m wide | 44 Hz | 6.6 kW | 5.4 m | 10,542 kg | 5.2 kg | 67, 65 MN |
| Aluminum 2.0 m wide | 44 Hz | 4.8 kW | 4.8 m | 10,974 kg | 5.2 kg | 95, 93 MN |
| Aluminum, LIMs 300 m, outer turn 2.0 m wide | 44 Hz | 7.7 kW | 5.6 m | 10,110 kg | 5.2 kg | 57, 55 MN |
| Aluminum, LIMs 400 m, outer turn 2.0 m wide | 44 Hz | 6.1 kW | 5.5 m | 10,110 kg | 6.9 kg | 99, 99 MN |
| **6.** Alloy 6101-T6, LIMs 400 m | 44 Hz | 8.6 kW | 6.2 m | 10,110 kg | 6.9 kg | 68, 68 MN |
| Alloy 6061-T6, LIMs 400 m | 44 Hz | 8.5 kW | 6.2 m | 10,110 kg | 6.9 kg | 67, 68 MN |
| The same, plate held to 400 K | 44 Hz | 6.9 kW | 5.6 m | 10,110 kg | 6.9 kg | 67, 68 MN |

**Run again with the cold load put right:**

| Case | Days | Thrust at the end | Cold load of a site | Compressors | Cold radiator's width |
|---|---|---|---|---|---|
| The book's design (model 1) | 364 | 401 N | 34 kW | 2.9 MW | 5.5 m |
| **A. Titanium aluminide, 10 m pitch, LIMs 400 m, 400 K** | **368.5** | **438 N** | 46 kW | 3.9 MW | 7.5 m |
| The same, LIMs 300 m | 419 | 405 N | 44 kW | 3.7 MW | 7.2 m |
| The same, 20 m pitch, LIMs 400 m | 518 | 384 N | 45 kW | 3.7 MW | 7.3 m |
| **B. Aluminum, LIMs 400 m** | **413** | **378 N** | 56 kW | 4.6 MW | 9.0 m |
| Aluminum, LIMs 400 m, outer turn 2.0 m wide | 380 | 418 N | 58 kW | 4.8 MW | 9.3 m |
| Alloy 6061-T6, LIMs 400 m, 400 K | 432 | 377 N | 55 kW | 4.6 MW | 8.9 m |

### What the runs say

**A shorter pole pitch suits titanium aluminide.** The plate's currents die in 43 ms whatever the pitch. A shorter wave passes the plate more often for the same slip speed, so the best slip falls from 813 m/s at 100 m to about 80 m/s at 10 m. The thrust for the same current rises by more than ten times. At 10 m, titanium aluminide gives 4,000 N for a LIM of 400 m at 100 A and full speed, where aluminum would give 1,070 N (FORMULA).

**The stator's hysteresis does not rise.** The coils run at ten times the frequency but need a third of the current, and the hysteresis falls faster with the current than it rises with the frequency. The most is 1.1 kW for a LIM in case A against the book's 6.8 kW. The tool counts hysteresis only. The losses in the tape's metal layers at 447 Hz are not in it.

**It does not depend on a figure nobody has measured.** No published measurement of the resistivity of solid Ti-48Al-2Cr-2Nb was found. The book's 75 x 10^-8 ohm m is unverified. With a 10 m pitch and LIMs of 300 m, a LIM gives 2,320 to 2,470 N for anything from 40 to 120 x 10^-8 (FORMULA).

**A wider titanium aluminide plate is not a way back.** It takes two years or more and adds 1.9 to 3.1 tonnes to each meter of cable.

**Two layers are not a way back by themselves.** They do what aluminum does and run hotter. Nothing was found, for sale or in research, with aluminum or copper clad on titanium aluminide.

**The plates need a limit on their heat.** Held to 400 K, the 10 m case takes 28 days longer before the cold load is put right. The casing wall still reaches 389 K where the book has 335 K. To hold the wall at 335 K the warm radiators would need about 1.4 m2 on each meter of ring in place of 0.75 (FORMULA).

**Section 11.6's brake** asks for 27 and 40 MN. Case A and case B both have it, with case B's margins at 2.5 and 1.7. Each plate takes about 45 kW at 40 MN, where the model has 15 kW at full thrust (FORMULA).

### The first day

The tool takes the plates to be at the balance of heat in and heat out at every moment. It has no heat capacity. It also starts every run at 200 m/s of slip, and needs four to five hours to come to the best one.

With the plates' own heat capacity and nothing else's, the plates of case B reach 266 K on the first day, not 386 K. They reach 391 K within the first 60 days (FORMULA). **So the first day is not the hottest. Case B's most heat comes in the third month.** The same holds for the book's own run: 276 K on the first day against its 345 K.

### Aluminum as a plate on the cable

| | Aluminum | Titanium aluminide (Ti-48Al-2Cr-2Nb) |
|---|---|---|
| Resistivity at 20 C, 10^-8 ohm m | Pure 2.65 [7], 6101-T6 3.08 [8], 6061-T6 4.0 [9] | NOT FOUND for the solid alloy. The book's 75 is unverified |
| Yield strength, hot | 6061-T6 after 10,000 hours: 86% at 400 K, 67% at 440 K, of its strength cold [10] | 284 MPa at 650 C [11] |
| Lasting loss after 10,000 hours | 1% at 400 K, 24% at 440 K [10] | NOT FOUND at these temperatures |
| Temperature limit | 149 C (422 K) for 6061-T6 in one ASME case [12] | 800 C for cast titanium aluminide (restated) |
| Stretch before it breaks | 6% (6061-T651, thick plate) [10] | 1.0 to 1.7% [11] |
| Growth with heat, 10^-6 a kelvin | 23.7 [13] | 11.0 (restated) |
| Weight of both plates, each meter of cable | 1,296 kg | 1,872 kg |

- **Strength is not what decides it.** A plate on the cable carries its own weight at 1.85 m/s2, about 1 kPa, and a thrust of a few hundred newtons over hundreds of meters (FORMULA).
- **Aluminum should stay near 400 K.** At 440 K for months, 6061-T6 loses strength for good. 6101-T6 costs one day against pure aluminum.
- **Growth.** From 250 K to 400 K aluminum grows by about 0.36% and titanium aluminide by about 0.17%. No direct measurement of a carbon nanotube yarn along its axis was found, and figures for single tubes run from negative to positive. Either metal's growth is small beside the cable's 2.5% stretch, which already asks for a plate in lengths that can slide.
- **Thick plate.** The strength table for 6061-T651 stops at 152 mm. Of the alloys looked up, only 5083-O is listed at 200 mm, and its resistivity is 6.0 x 10^-8 (restated).
- **What titanium aluminide is better at:** heat, and a growth closer to the cable's. With a short pole pitch it is also the better plate for the LIM. It is worse at stretching without cracking, and it is heavier.

## Part C. The sites as one wave

### 1. Confirmed, with one correction

A row of 40 sites (8 for the short pitches), each with its phase off by a random amount. Thrust of a LIM at 8,847 m/s, the mean of three draws:

| | In step | Off by 0.1 rad | Off by 0.3 rad | Off by 1 rad | Any phase |
|---|---|---|---|---|---|
| Aluminum, 20 m/s of slip | 211 N | 209 N | 190 N | 80 N | 17 N |
| Titanium aluminide, 100 m pitch, 200 m/s | 115 N | 114 N | 108 N | 70 N | 63 N |
| Titanium aluminide, 20 m pitch, 100 m/s | 1 | 0.99 | 0.94 | 0.62 | 0.36 |
| Titanium aluminide, 10 m pitch, 100 m/s | 1 | 1.00 | 0.95 | 0.62 | 0.50 |

The last two rows are shares of the thrust in step.

For aluminum, rounds 39 and 41 are right: out of step there is next to no thrust. For titanium aluminide it is softer. Its currents last over about 380 m of travel at full speed, less than the distance between two sites, so each site answers mostly to its nearest neighbors. With spread ends it keeps a third to a half of its thrust with no step at all.

### 2. While the ring grows

The ring is 43,389 km around at the start and 44,473 km at the end. The sites go from 487.8 m to 500.0 m apart. Waves of 200 m would number 5,424 more at the end than at the start.

**With a 100 m pole pitch nothing has to be done.** Fix the number of waves at 2.5 for each site. Every site then runs at one frequency, half a cycle from its neighbor, from the first day to the last. The wave closes on itself at every moment, and it stretches with the casing. The coils inside a LIM stay 100 m long, so the wave is out by 0.12 rad at the two ends of a LIM on the first day. Aluminum's thrust changes by about 1%, and titanium aluminide's is 11% higher on the first day than on the last.

**With a 10 m pole pitch that does not work,** because the same stretch is ten times as many radians. Each site's phase then has to follow its measured place, and the wave has one seam somewhere on the ring where it does not close. By item 3 a seam should cost the thrust of a few LIMs out of 177,892. I did not run this.

**What keeps the sites in step** is a clock at every site and a schedule that says what the phase is to be at each moment. Light takes 74 ms half way around the ring, which is 21 rad at 44.4 Hz, so a site cannot simply follow a signal as it arrives. The frequency rises by only 1.4 x 10^-6 Hz each second, so a schedule can be sent well ahead.

| One tenth of a radian is | In time | In place |
|---|---|---|
| Pole pitch 100 m | 0.36 ms | 3.2 m |
| Pole pitch 10 m | 0.036 ms | 0.32 m |

### 3. Sites out of step

A row of 80 sites. The loss is in LIMs' worth of thrust for the whole row:

| Out of step | By | Aluminum | Titanium aluminide, 100 m pitch |
|---|---|---|---|
| One site | 1 rad | 0.9 | 0.5 |
| One site | Half a cycle | 3.8 | 2.2 |
| Five sites together | Half a cycle | 19 | 3.9 |
| Twenty sites together | Half a cycle | 63 | 3.9 |

One aluminum site that is exactly wrong costs its own thrust and almost three more, because the plate carries the wrong currents on to the sites after it. A site that is switched off costs about two. So a site that is more than a quarter of a cycle out is better switched off. A long stretch that is wrong together loses only at its two ends with titanium aluminide.

## Part D. What it comes to

### 1. The verdict

**Round 41 stands.** The model's thrust does not. The plate's time, the ninth of the thrust, the drag of the LIMs' ends and aluminum's two thirds all come out the same by a second method, and that method agrees with a measurement of the same kind of problem. What changes is what follows from it. With the real coils the case as built is worse than round 41 had it, and titanium aluminide can be kept if the pole pitch is shortened.

**What the book should carry,** if Paul takes case A: **438 N for a LIM at the end and 368 days.** With case B: 378 N and 413 days. With the LIMs as the book has them now there is no figure to carry, because the deployment does not happen.

### 2. Book checks: round 41's 35 again

A is titanium aluminide with a 10 m pole pitch and LIMs of 400 m, held to 400 K. B is aluminum with a 100 m pole pitch and LIMs of 400 m. Both have the cold load put right. "Stands" means that round 41's finding stands.

| # | Where | The book | Round 41, aluminum | This round |
|---|---|---|---|---|
| 1 | 9.2: the plate "matches the operating frequencies of the LIM" | Match at 37 m/s | Match at 25 to 37 m/s | Stands for a 100 m pitch. A: true with a 10 m pitch, match near 80 m/s |
| 2 | 9.2: aluminum "would be too conductive ... many times longer" | | The reverse holds | Stands at 100 m. A: at 10 m the book is right in kind, aluminum gives a quarter of the thrust |
| 3 | Table 9.1, 9.5, 9.6, 16.6, Summary: "chosen for impedance matching" | | Does not hold | Stands at 100 m. A: holds |
| 4 | Tables 9.1, 9.2, 9.3, 16.2, 16.6: 368 days | 368 | 523; 360 with LIMs 400 m | A: 368. B: 413. As built: never |
| 5 | Tables 9.1, 9.2, 16.2: thrust of a LIM | 1,230 N; 401 N at the end | 826 N; 264 N | A: 1,802 N; 438 N. B: 1,205 N; 378 N |
| 6 | 9.6: "218 MN around the ring" | 218 MN | 147 MN | A: 321 MN. B: 214 MN |
| 7 | Table 9.1, 9.1: slip speed, slip at the end | 5 to 200 m/s, 0.4% | 25 to 42 m/s, 0.3 to 0.5% | A: 89 m/s, 1.0%. B: 37 m/s, 0.4% |
| 8 | Tables 9.2, 16.2: peak heat in a plate | 95 kW, first day | 301 kW, at 6.4 months | A: 193 kW. B: 184 kW, in the third month |
| 9 | Table 9.2, 9.4, 9.6, Figure 14.1: cable temperature | 345 K, then 262 K | 442 K | A: 400 K, 341 K at the end. B: 396 K, 341 K at the end |
| 10 | 9.6: heat is thrust times slip speed; 99.6% becomes thrust | 14.7 kW at the end | 113 kW; 95% | Stands. A: 90 kW, 98%. B: 91 kW, 97% |
| 11 | 9.6: the plate "below 500 K" | Never near it | 442 K | The plate's heat is a working limit. A is held to 400 K |
| 12 | Table 9.2: 12 MW from day 85 to 301 | | From the log | A: day 55 to the end. B: day 63 to 379 |
| 13 | Table 9.3, 9.7: the number of turns | 165 is best | 269 N at 165 | Not swept. A never passes 32 kV, so more turns and less current are open to it |
| 14 | 9.7: thrust goes as the square of the ampere-turns | | Still true | Still true |
| 15 | 9.8: four and six LIMs a site | | Not run | Not run |
| 16 | 9.11: frequency set by the speed of the cable | Each site on its own | One wave, to 0.1 rad | Stands. With a 100 m pitch one fixed phase does for the whole deployment |
| 17 | 9.9: losses of the motors "about a third" | | Not worked through | Not worked through |
| 18 | 9.9, 11.6: 240 and 352 GW | 240, 352 | 240, 352 | Stands |
| 19 | 11.3, 11.6: "the 71 MN of the LIMs" | 71 MN | 48, 51 MN | B: 68, 68 MN. A: 774 MN with the coil at its limit; the plate's heat sets the limit, and that was not worked out |
| 20 | 11.6: 27 MN and 40 MN | Margins 2.6, 1.8 | 1.76, 1.28 | B: 2.5, 1.7. A: above 10 by the coil |
| 21 | 11.6: 1.1 km out, 15 hours | | As the book | Not run again; both cases have more force than round 41's aluminum |
| 22 | 11.6: 737 GW | Arithmetic | Stands | Stands |
| 23 | 11.6, Table 3.2: 14 m larger in radius | 13.8 m | 13.78 m | Not run again |
| 24 | Table 14.1: plates' heat for a site | 191 kW | 603 kW | A: 386 kW. B: 367 kW |
| 25 | 14.4: 29 kW a site at the end | 29 kW | 226 kW | A: 180 kW. B: 182 kW |
| 26 | Table 14.3: 382 W/m, wall at 335 K | 382 W/m, 335 K | 1,300 W/m, 430 K | A: 773 W/m, 389 K. B: 735 W/m, 384 K |
| 27 | Table 14.2: cold load, compressor, radiator | 33.3 kW, 3.14 MW, 5.40 m | 38.0 kW, 3.16 MW | The tool's rule for the bearing's leak is too low above 300 K. The book's run: 34 kW, 5.5 m. A: 46 kW, 7.5 m. B: 56 kW, 9.0 m |
| 28 | Figure 14.1, 14.2: the cable's temperature through the deployment | | From the log | From the logs of A and B. The first day's peak goes when heat capacity is counted |
| 29 | 16.6: 200 mm thick "for the impedance match" | | Thickness matters little | A: 100 mm keeps 85% of the thrust at full speed |
| 30 | Tables 16.1, 16.2: plates 1,872 kg/m | 1,872 | 1,296 | A: 1,872, unchanged. B: 1,296 |
| 31 | Table 16.1: stator tape | 5.2 kg/m | 6.9 with 400 m | A: 8.1 kg/m. B: 6.9 kg/m |
| 32 | 16.6: a tonne costs a month | | Not run | Not run |
| 33 | `lim_physics`: the loop as wide as the coil | | Found | Stands |
| 34 | Round 39's 0.60 and 42.8 MN | | Right for a lasting plate | Stands, for a smooth wave |
| 35 | Rounds 33 to 39: LIMs' limit 1.605 N/m | | 1.07 N/m | B: 1.52 N/m. A: above 1.605 by the coil |

**New in this round:**

| # | Where | What |
|---|---|---|
| 36 | 9.5 and Table 9.1: the coils | The ends of the turns have to be spread along the ring. Without it the titanium aluminide plate does not start at a 100 m pitch |
| 37 | Table 9.1: "Coil width 2 m" | Say whether it is the middle or the outer turn. It changes the thrust by up to a half |
| 38 | 9.5: the reaction plate | The plates have to be in lengths with gaps, because the cable stretches by 2.5% |
| 39 | Table 9.1, 9.2, 9.9: pole pitch 100 m, 44 Hz | A: 10 m and 447 Hz |
| 40 | 9.2: the resistivity of titanium aluminide | No measurement of the solid alloy was found. Mark it as unverified |
| 41 | 9.6: the cable "is warmest on the first day" | Not when heat capacity is counted |

### 3. What is still not shown, and what test would show it

1. **A wave much longer than the plate is wide has not been measured.** A bench test would do it: an aluminum strip 60 mm wide and 10 mm thick on the rim of a wheel, under flat coils 100 mm wide with no iron and poles 0.5 m long, with the thrust measured against the slip. Rounds 41 and 49 both put the plate's time at about 3 ms. The model puts it at about eight times that (FORMULA), so the slip of most thrust would be eight times lower.
2. **The resistivity of Ti-48Al-2Cr-2Nb from 250 to 500 K.** A four-wire test on a bar.
3. **The stator tape at 447 Hz:** its loss in the copper, in the silver and between the filaments.
4. **Currents that cross from one depth of the plate to another,** and the metal near the plate: the cable, the bearing's plates, the casing wall. A three-dimensional field calculation would show both.

## What was not run

- Case A with other turns, with other pitches near 10 m, or with a thinner plate. It has not been searched for its best.
- The seam in the wave and the ring's growth with a 10 m pitch.
- The ring runs of round 41's Part B3 and the launches of round 39 with the new limits.
- Four and six LIMs a site, the 8 MW case, and the lateral force of a LIM.
- The sideways and lifting forces between coils and plate with a short pitch.
- The second measured rig [6]. Its figures would have to be read off graphs.
- The as-built case with sharp ends as a deployment run. Its net thrust is below zero from about 3 m/s, so the run has no end.

## Every assumed figure

| Figure | Value | What it does |
|---|---|---|
| Which turn is 2.0 m wide | The middle one | With the outer one, aluminum's thrust is up to half as much again |
| How the turns' ends are spread | Evenly over a third of a pole pitch | Over 10 m in place of 33 m, aluminum has 8% more thrust at full speed and a third more heat |
| Coils in a LIM | Three for each pole pitch, each one pole pitch long, the last one ending 2/3 of a pitch past the LIM's length | The order is Figure 9.1's |
| 350 m LIMs | Ten full coils and one at half strength | Keeps the count of tape right |
| The plate's temperature for the figures at one speed | 250 K, as rounds 39 and 41 | The runs carry the temperature themselves |
| Resistivities and their rise with heat | `lim_config.py`; the alloys as listed above | 6061's rise is taken from pure aluminum's, not measured |
| The controller's slip | The plate's best slip at each speed | 507 days in place of 520 for round 41's aluminum case |
| The plates' limit in case A | 400 K | 341 days in place of 313, before the cold load is put right |
| The plates cool through the whole of the cable's 7.5 m2 a meter | The tool's own | If a plate could only use its own faces it would be about 10 to 20 K hotter (FORMULA) |
| Conductivity of the strip in the measurement | 2.459 x 10^7 S/m, a similar rig's | 10% either way moves the lift by 5% |

## Accuracy

- A finer grid changes the thrust by 0.1% and the heat by under 1% in the 10 m case, and by under 1% and about 5% for aluminum at 100 m.
- The tables that the runs read match the solver to 0.1% (400 random points, the worst 0.6%).
- `tests/test_reference_values.py`: 32 passed, 11 skipped.
- I made two mistakes in my checks on the way, and put both right. One used stored results for the wrong plate in the measurement check. The other had a resistivity ratio upside down in a check of the tables. Neither touched a deployment run.

## References

"Read" means the full text or the part used. "Restated" means quoted by another source.

- [1] S. E. Abdollahi and M. Mirzaei, "Analysis of a Linear Induction Motor with Solid Iron Secondary", Journal of Electrical and Computer Engineering Innovations 6(1), 77-85 (2018), doi 10.22061/JECEI.2019.1079. Read. Restates R. L. Russell and K. H. Norsworthy, "Eddy currents and wall losses in screened-rotor induction motors", Proceedings of the IEE Part A 105(20), 163-175 (1958), doi 10.1049/pi-a.1958.0036. Abstract only.
- [2] M. A. Al-Maayouf, "A study of a linear induction motor using alternative models", PhD thesis, The City University, London (1981). The section used was read. Restates H. Bolton, "Transverse edge effect in sheet-rotor induction motors", Proceedings of the IEE 116(5), 725-731 (1969), doi 10.1049/piee.1969.0144. Abstract only.
- [3] W. Xu and others, "Electromagnetic Optimal Design of a Linear Induction Motor in linear metro" (2010). The page used was read. The same factor in another form. H. Heidari and others, Electronics 10(8), 933 (2021), doi 10.3390/electronics10080933, prints it with a sign that does not agree with the others, and was not used.
- [4] E. H. Brandt, "The flux-line lattice in superconductors", Reports on Progress in Physics 58(11), 1465-1594 (1995), doi 10.1088/0034-4885/58/11/003. The passage was read. The original is E. H. Brandt, Physical Review B 49, 9024 (1994), not read.
- [5] T. M. Mulcahy, J. R. Hull, J. D. Almer and T. D. Rossing, "Edge effects on forces and magnetic fields produced by a conductor moving past a magnet", IEEE Transactions on Magnetics 28(5), 3318-3320 (1992), doi 10.1109/20.179796. Read, as the preprint ANL/CP-74708.
- [6] S. Paul, W. Bomela, N. Paudel and J. Z. Bird, "3-D Eddy Current Torque Modeling", IEEE Transactions on Magnetics 50(2), 905-908 (2014), doi 10.1109/tmag.2013.2285566. The experiment was read.
- [7] P. D. Desai, H. M. James and C. Y. Ho, "Electrical Resistivity of Aluminum and Manganese", Journal of Physical and Chemical Reference Data 13, 1131 (1984), doi 10.1063/1.555725. Read.
- [8] Bronmetal, "Aluminium tubes, electrical and mechanical properties" (a supplier's table, 6101-T6). Read.
- [9] "Materials Data Handbook: Aluminum Alloy 6061", second edition, for NASA Marshall Space Flight Center (1972), NTRS 19720022808. Read.
- [10] MIL-HDBK-5J, "Metallic Materials and Elements for Aerospace Vehicle Structures", US Department of Defense (2003). Read; the figures after long heating are off its graphs.
- [11] S. L. Draper and others, "Durability Assessment of Gamma TiAl", NASA/TM-2004-212303 (2004). Read.
- [12] G. T. Yahr, Journal of Pressure Vessel Technology 119(2) (1997), doi 10.1115/1.2842276. Abstract only.
- [13] P. Hidnert and H. S. Krider, "Thermal Expansion of Aluminum and Some Aluminum Alloys", Journal of Research of the National Bureau of Standards 48(3) (1952). Read.
- On stators in a row: J. Proverbs, S. Colyer, T. Cox and J. F. Eastham, "Aspects of electro-magnetic aircraft launch and linear machine development" (about 2011). Read in part. It says in words that current left from one stator block can help or hinder at the next. No worked treatment of a long row was found.
- Not found or not opened: S. Yamamura, Theory of Linear Induction Motors (1972); the books of I. Boldea and S. A. Nasar.

The restated figures in the aluminum section are titanium aluminide's growth (X. Li and others, Materials 17(10), 2189 (2024), doi 10.3390/ma17102189, from an earlier paper), its service temperature (a Chalmers University thesis) and the resistivity of 5083-O (MatWeb).

## Files

- `tools/round49_plate.py`, `tools/round49_lim_check.py`, `tools/round49_parts.py`.
- `docs/round49_derivations_2026-12.md`.
- `runs/round49_logs/` (not in the repository): `partA2` to `partA6`, `partB_the_runs.txt`, `partB_sensitivity.txt`, `partB_resistivity_and_steps.txt`, `partB_short_pitch_check.txt`, `partC1` to `partC3`, a folder `deploy_*` for each run, and `tables/`. The file names `A2` to `A6`, `B` and `C1` to `C3` follow the parts of this report.
- `docs/CHAPTER_MAP.md` has no entry for this round yet. It is shared with the other rounds, and another session was at work here.
