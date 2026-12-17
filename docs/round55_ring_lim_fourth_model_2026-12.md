# Round 55: the ring's LIMs by the fourth thrust model

Report for Paul, 17 December 2026. Brief: `Claude_Code_instructions_round55_ring_lim_fourth_model_2026-12-17.md`. Formulas: `docs/round55_derivations_2026-12.md` (X1 to X9). Logs: `runs/round55_logs/`. Scope: only the LIMs in the casing that drive the cable, and the deployment.

## The plain answer

**The book has 368 days and 401 N for a LIM at the end. That still stands as the result of model 1.** Nothing in model 1 changed.

**Model 4 is now part of the simulation.** It does not deploy the ring in a useful time with the design's LIMs, whatever the width of the plates.

| The plates and coils, by model 4 | Each site on its own (the design) | All sites in step (a comparison) |
|---|---|---|
| As the book has them: plate 1.2 m, ends of the turns flat | Never. The cable stops at 3 m/s past the casing, or at 0.1 m/s with the book's slip rule | Never |
| The same with the ends spread over 33 m | 2,704 days | 1,679 days |
| **Your plate: 2.2 m, the coil's outer edge at 2 m, ends spread** | **2,184 days (6 years)** | **694 days** |
| The best width: 2.87 m, the middle turn at 2 m, ends spread | 2,148 days | 513 days |

SIM. The 694 and 513 days are long runs, the others are quick runs.

- **Spreading the ends is needed.** Without it every case that was run stops at 3 to 10 m/s past the casing. It costs no tape.
- **Your rule for the plate's width is right.** At low speed a 2.2 m plate pushes four times harder than the 1.2 m plate. Going wider than 2.2 m gains only 2% more.
- **What stands in the way is the end of the deployment.** At 8,847 m/s the plate is under a LIM for 34 thousandths of a second. The currents in a 2.2 m plate need about 85 thousandths to build up. So a LIM gives only 50 to 110 N there at its current limit, and leaves 500 to 1,000 kW of heat in the plate while doing it. The heat holds the plates at their 500 K limit from the first day to the last.
- **In step, the currents carry on from one site to the next.** That is the whole difference between six years and two.

**Larger steps change the result by 2%,** as you expected: 523 days became 513, and 708 became 694.

**What follows for the book.** Model 4 has not been tested against a measurement of a LIM of this kind, because there is none. But it agrees with two other methods, and model 1 does not. If the book uses model 1, it should say that a field calculation gives much less thrust.

### Questions for Paul

1. **The ring's LIM coils (Table 9.1, "Coil width 2 m"):** is that the outer edge of the coil, or its middle turn? With the outer edge, your rule gives a plate of 2.2 m. With the middle turn the outer edge is at 2.67 m and the plate is 2.87 m. The count of tape in the tool takes the middle turn.
2. **The ring's LIM deployment tool, the heat that leaks into the bearing's cold coils:** should the leak follow the cable's temperature? Today it does not (see "The leak" in Part C). The book's 368 days would become 364.

## How the figures are marked

- **SIM** is a run of `lim_simulation.py`. Quick runs have steps of 10 s on the first day and 100 s after it. Long runs have 1 s and 10 s.
- **FORMULA** is worked out in the derivations file. The thrust tables of model 4 are FORMULA in this sense.
- **ASSUMED** is a figure I had to choose. They are listed near the end.

Kilograms beside a force are the mass it would hold up at sea level.

## Part A. The model in the simulation

`python lim_simulation.py --rising-radius --model=4` runs it with nothing patched from outside.

- **What it is:** round 49's field calculation, with the coils as they are wound, for the plate and coil in `lim_config.py`. It reads a table. `python tools/lim_field_table.py` makes the table in about two minutes.
- **It refuses a wrong table.** I tested a missing table and a table made for another plate. Both stop the run with a message.
- **A stuck run stops.** If the cable gains less than 1 m/s in 60 days, the run ends with the word STALLED.

### Model 1 has not changed

- `tests/test_reference_values.py`: 32 passed, 11 skipped, the same as in round 49.
- The book's design run by model 1, at the full time step with the changed files: 368.0 days, 401 N. Every figure in its summary is the same as in round 41's stored run, except the days on which the limits take over. Those differ by up to ten minutes, because I had the tool store its data less often.

### The existing files that I changed

| File | Lines | What |
|---|---|---|
| `lim_config.py` | 68 to 73 | New: `COIL_END_SPREAD` (0), `COIL_WIDTH_IS` ("mean"), `SITES_PHASE` ("own"). Only model 4 reads them |
| | 77, 122 | Comments: what uses the plate's width, and that there is a model 4 |
| | 113, 114, 116, 117 | A new slip rule, "best". The default stays "optimal" |
| | 143 | New: `SKIP_QUICK` (50), how often a quick run stores its data. The value is what it was |
| | 198, 199 | New: `LEV_COIL_T_REF` (None). None is what the tool always did |
| | 457 to 471, 503 | New: `field_case()`, the list of everything a table depends on |
| `lim_physics.py` | 746, 747 | The search for the best slip, for model 4 only |
| | 796 to 877 | Model 4 itself. Round 41's version is replaced |
| `lim_simulation.py` | 18, 19, 233, 1186 | Texts |
| | 186 | Reads `SKIP_QUICK` |
| | 225, 226, 236, 237 | Prints the slip rule and the table's name |
| | 299 to 302, 357, 383, 384 | The slip rule "best" |
| | 461 | Reads `LEV_COIL_T_REF` |
| | 639 to 646 | The stop for a stuck run, model 4 only |
| `tools/round41_lim_thrust.py` | 249, 554 to 556, 566, 567, 628, 629 | Says that its model 4 is retired, and stops if asked to run it |
| `tools/round49_lim_check.py` | 254 | One text it looks for in `lim_simulation.py` has changed |
| `docs/LIM_README.md` | The section on model 4 | Rewritten |

Copies from before the changes are in `runs/round55_logs/before/`, for WinMerge.

**The new slip rule was not in the brief.** The book's rule was set up for model 1's plate, whose best slip is 37 m/s. These plates do best at the top of Table 9.1's 5 to 200 m/s. With the book's rule the times are longer, so I ran both:

| Case, ends spread (SIM, quick) | Best slip | The book's slip rule |
|---|---|---|
| Plate 1.2 m, each on its own | 2,704 days | 4,245 days |
| Plate 2.2 m, each on its own | 2,184 days | 2,563 days |
| Plate 2.87 m, each on its own | 2,148 days | 2,524 days |
| Plate 2.2 m, in step | 708 days | 1,043 days |
| Plate 2.87 m, in step | 523 days | 739 days |

**Round 41's table is retired.** The file stays in `data/` as a record and nothing reads it. Round 41's own solver still runs. Its deployment runs by the old model 4 need commit `aea9f7b`.

### A correction to round 49

Round 49 took the 165 turns as 12 heaps. With the ends spread, that left a false staircase in the field that dragged on the plate. At 200 m/s of slip, its thrusts for spread ends were 3% too low at the end of the deployment and a quarter too low at 30 m/s (FORMULA X2). Its figures for flat ends stand, and so does its verdict. Its run of 1,832 days for the 1.2 m plate in step is 1,679 here (a quick run).

## Part B. What the coils need of the plate

All FORMULA unless marked. Titanium aluminide 200 mm thick at 250 K, 165 turns, the coil at its limits (183 A or 100 kV), each site on its own. The full tables, with the heat and the thrust at 36.7 m/s of slip, are in `partB1` to `partB6` in the logs.

### 1 and 2. The width of the plate and of the coil

Best thrust of a LIM between 5 and 200 m/s of slip, with the ends spread over 33 m. The best slip is 200 m/s everywhere in this table, except in the rows of model 1.

| Plate | Coil's 2 m is | 1 m/s | 10 m/s | 100 m/s | 1,000 m/s | 8,847 m/s, heat in the plate |
|---|---|---|---|---|---|---|
| **Model 1, any width** | | 1,226 N | 1,226 N | 1,226 N | 1,226 N | 401 N, 14 kW |
| 1.2 m | Middle turn | 427 N | 425 N | 418 N | 425 N | 53 N, 527 kW |
| 1.6 m | Middle turn | 971 N | 968 N | 959 N | 886 N | 83 N, 795 kW |
| 2.0 m | Middle turn | 1,668 N | 1,664 N | 1,658 N | 1,404 N | 105 N, 962 kW |
| 2.2 m | Middle turn | 2,008 N | 2,002 N | 1,999 N | 1,627 N | 110 N, 980 kW |
| 2.4 m | Middle turn | 2,304 N | 2,299 N | 2,297 N | 1,800 N | 110 N, 960 kW |
| 2.67 m | Middle turn | 2,606 N | 2,601 N | 2,601 N | 1,942 N | 103 N, 900 kW |
| 2.87 m | Middle turn | 2,752 N | 2,748 N | 2,746 N | 1,986 N | 96 N, 853 kW |
| 1.2 m | Outer edge | 632 N | 629 N | 620 N | 636 N | 80 N, 764 kW |
| 1.6 m | Outer edge | 1,150 N | 1,146 N | 1,141 N | 1,067 N | 95 N, 850 kW |
| 2.0 m | Outer edge | 1,576 N | 1,571 N | 1,572 N | 1,340 N | 92 N, 798 kW |
| **2.2 m** | **Outer edge** | **1,718 N** | **1,714 N** | **1,715 N** | **1,401 N** | **87 N, 759 kW** |
| 2.4 m | Outer edge | 1,814 N | 1,810 N | 1,812 N | 1,426 N | 82 N, 727 kW |
| 2.67 m | Outer edge | 1,888 N | 1,885 N | 1,885 N | 1,425 N | 78 N, 700 kW |
| 2.87 m | Outer edge | 1,913 N | 1,910 N | 1,909 N | 1,412 N | 75 N, 689 kW |

These are with the coil at its limits, before the plate's heat is counted. The plates can only shed 508 kW each at 500 K, so in the runs the current is cut back and the thrust at the end is 49 to 59 N.

**With flat ends** the thrust at 10 m/s is below zero for most plates (-659 N for the 1.2 m plate, 0 N for your 2.2 m plate, 157 N for 2.87 m), and at 8,847 m/s no plate gives more than 15 N.

**The field across the plate,** 104.8 A, in the middle of its thickness. The model has 14.25 mT everywhere.

| From the plate's middle | 0 | 0.4 m | 0.6 m | 0.8 m | 1.0 m | 1.1 m | 1.33 m |
|---|---|---|---|---|---|---|---|
| Middle turn 2 m wide | 12.4 mT | 13.5 | 13.4 | 9.8 | 3.3 | -0.1 | -5.9 |
| Outer edge 2 m wide | 16.8 mT | 13.6 | 7.2 | 0.1 | -4.9 | -5.8 | -5.1 |

The narrower coil makes a stronger field in the middle, and the field turns over nearer to the middle. That is why a plate much wider than the coil stops gaining.

**The coil's voltage** by the winding's own inductance is 1.10 times the model's figure for the middle turn at 2 m, and 0.92 times for the outer edge at 2 m. The runs use the model's figure. The voltage is not what limits these runs.

### 3. The ends of the turns

**What "spread" means.** In a coil with flat ends all 165 turns turn the corner side by side, within 0.67 m. With spread ends each turn goes about 0.2 m farther along the ring than its neighbor before it crosses over, so the 165 crossings lie over 33 m, like a fan. The inner turns are shorter and the outer turns are longer.

**It costs no tape.** The mean turn is as long as before. What it does cost was not worked out: the crossings lie over the neighboring coils for 33 m, so the cold box is wider there.

| | 10 m/s | 1,000 m/s | 8,847 m/s | Deployment (SIM, quick) |
|---|---|---|---|---|
| 2.2 m plate, flat | 0 N | 865 N | 12 N | Never |
| Spread over 10 m | 1,591 N | 1,273 N | 59 N | 3,896 days |
| Spread over 20 m | 1,679 N | 1,379 N | 76 N | 2,744 days |
| **Spread over 33 m** | **1,714 N** | **1,401 N** | **87 N** | **2,184 days** |
| 2.87 m plate, flat | 157 N | 1,341 N | 6 N | Never |
| Spread over 10 m | 2,620 N | 1,880 N | 67 N | 3,688 days |
| Spread over 20 m | 2,712 N | 1,986 N | 85 N | 2,659 days |
| Spread over 33 m | 2,748 N | 1,986 N | 96 N | 2,148 days |

33 m is the distance from one coil to the next, so one coil fades out exactly as the next one comes in.

### 4. Each site on its own, and in step

Best thrust and heat of a LIM, ends spread:

| Plate | 1,000 m/s, on its own | 1,000 m/s, in step | 8,847 m/s, on its own | 8,847 m/s, in step |
|---|---|---|---|---|
| 1.2 m | 425 N | 428 N | 53 N, 527 kW | 115 N, 399 kW |
| 2.2 m | 1,401 N | 1,509 N | 87 N, 759 kW | 420 N, 595 kW |
| 2.87 m | 1,986 N | 2,253 N | 96 N, 853 kW | 659 N, 693 kW |

At low speed it makes no difference, because the currents die between two sites. At the end it is worth five to seven times the thrust for the wide plates.

"On its own" is the mean over all phases. I checked it with rows of 20 sites and random phases: 54 ± 4, 78 ± 9 and 89 ± 12 N for the three plates, against 55, 91 and 100 N for the tables' way of working it. One LIM does not get the mean at every moment. Its thrust goes up and down with how its wave meets the currents left by the site before it.

**What being in step would take,** as information and not as a proposal. Every site would need a clock and a known place, and the phases would have to follow one wave around the ring.

| Each site is off by about | Time | Place | Thrust of a LIM at 104.8 A, 2.2 m plate | 2.87 m plate |
|---|---|---|---|---|
| Nothing | | | 438 N | 687 N |
| 0.1 rad | 0.36 ms | 3.2 m | 435 N | 680 N |
| 0.3 rad | 1.1 ms | 10 m | 406 N | 638 N |
| 1 rad | 3.6 ms | 32 m | 227 N | 280 N |

With flat ends, being in step does not help, because the cable is stuck long before the sites can help each other.

### 5. The thickness

Ends spread, each site on its own:

| Plate | 100 m/s | 8,847 m/s | Plates on each meter of cable | Deployment (SIM, quick) |
|---|---|---|---|---|
| 2.2 m, 100 mm | 1,171 N | 127 N | 1,716 kg | 2,146 days |
| 2.2 m, 200 mm | 1,715 N | 87 N | 3,432 kg | 2,184 days |
| 2.2 m, 300 mm | 1,833 N | 78 N | 5,148 kg | 2,289 days |
| 2.87 m, 100 mm | 2,043 N | 147 N | 2,239 kg | 2,079 days |
| 2.87 m, 200 mm | 2,746 N | 96 N | 4,477 kg | 2,148 days |
| 2.87 m, 300 mm | 2,720 N | 85 N | 6,716 kg | 2,275 days |

The thickness matters little. Half the thickness does as well as 200 mm, because a thinner plate's currents build up faster and most of the time is spent at high speed.

### 6. The plate that the coils need

Deployment in days against the plate's width, 200 mm thick, ends spread, each site on its own, the plates' mass counted (SIM, quick):

| Plate | 1.2 m | 1.6 m | 2.0 m | 2.2 m | 2.4 m | 2.67 m | 2.87 m |
|---|---|---|---|---|---|---|---|
| Middle turn 2 m | 2,704 | 2,515 | 2,360 | 2,277 | 2,217 | 2,158 | **2,148** |
| Outer edge 2 m | 2,597 | 2,337 | 2,201 | **2,184** | 2,181 | 2,195 | 2,214 |

**The shortest is 2.87 m with the middle turn at 2 m. Your 2.2 m with the outer edge at 2 m is 36 days behind it, with a tonne less on each meter of cable.** Both follow your rule of 20 cm more than the coil's outer edge, and for each coil that rule lands at the best width that was run or within 3 days of it.

| On each meter of cable | The book | Your 2.2 m | 2.87 m |
|---|---|---|---|
| Both plates | 1,872 kg | 3,432 kg | 4,477 kg |
| All hardware, by the tool | 10,686 kg | 12,246 kg | 13,292 kg |

The mass does not matter for the time. With the hardware held at 10,686 kg, the two cases take 2,187 and 2,153 days. By model 1, the mass of the 2.2 m plates also changes nothing: 367.6 days.

**Could a better controller do it?** No. I worked out the shortest time that any controller could get inside 183 A, 100 kV, 12 MW, 500 K and 200 m/s of slip. With each site on its own it is above 2,000 days for every plate here (FORMULA X9). With no limit on the plates' heat it would still be 659 days or more.

## Part C. The runs

The quick results are in `docs/round55_quick_results_2026-12.md`. With each site on its own, no case finished within two years, so none of those got a long run. The two wide plates in step did.

### The long runs beside the quick runs (SIM)

| | Model 1, quick | Model 1, long | 2.2 m in step, quick | Long | 2.87 m in step, quick | Long |
|---|---|---|---|---|---|---|
| **Days** | 368.0 | **368.0** | 707.5 | **693.8** | 522.5 | **513.2** |
| Thrust of a LIM on day 1 | 497 N | 497 N | 1,457 N | 1,457 N | 2,021 N | 1,912 N |
| Thrust at the end | 401 N (41 kg) | 401 N (41 kg) | 280 N (29 kg) | 283 N (29 kg) | 380 N (39 kg) | 397 N (40 kg) |
| Largest current | 183 A | 183 A | 183 A | 183 A | 179 A | 171 A |
| Largest voltage | 100 kV | 100 kV | 88 kV | 89 kV | 81 kV | 82 kV |
| Most heat in a plate | 95 kW | 95 kW | 508 kW | 508 kW | 508 kW | 508 kW |
| Hottest plate, casing wall | 345, 335 K | 345, 335 K | 500, 486 K | 500, 486 K | 500, 486 K | 500, 486 K |
| Cold load of a site | 33.3 kW | 33.3 kW | 22.3 kW | 22.3 kW | 21.5 kW | 21.4 kW |
| Compressors of a site | 2.8 MW | 2.8 MW | 1.9 MW | 1.9 MW | 1.8 MW | 1.8 MW |
| Cold radiator's width | 5.4 m | 5.4 m | 3.6 m | 3.6 m | 3.5 m | 3.5 m |
| Warm radiators, on each meter of ring | 481 W | 481 W | 2,133 W | 2,133 W | 2,133 W | 2,133 W |
| Stator tape on each meter of ring | 5.2 kg | 5.2 kg | 5.2 kg | 5.2 kg | 5.2 kg | 5.2 kg |
| Hardware on each meter of cable | 10,686 kg | 10,686 kg | 12,246 kg | 12,246 kg | 13,292 kg | 13,292 kg |

- **The larger steps made the model 4 cases 2% longer** and model 1 not at all. With the hardware held, the long runs give 694.2 and 513.6 days.
- **Energy closes in every long run** to better than one part in a million.
- **The plates are at 500 K and the casing wall at 486 K for the whole deployment.** The book has 345 and 335 K, on the first day only. The tool gives the plates no heat capacity, so in the first days they would be cooler than this (round 49).

### The leak into the bearing's cold coils

**What the tool does now.** The bearing's cold coils lie next to the warm cable, behind insulation. The tool takes the heat that leaks through as 5 W on each square meter when the cable is at 300 K, and it means to raise that as the cable gets hotter. But it compares the cable's temperature with itself instead of with 300 K. The leak is therefore 10 kW a site at every temperature. I think it should follow the cable's temperature, because a hotter cable radiates more: 17 kW at 345 K and 77 kW at 500 K. For the book's run this is a small matter. For hot plates it is not.

| Long runs (SIM) | The tool as it is | The leak following the cable |
|---|---|---|
| The book's design, model 1 | 368.0 days, 33 kW, 2.8 MW | 364.3 days, 34 kW, 2.9 MW |
| 2.87 m in step | 513 days, 21 kW, 1.8 MW | 647 days, 88 kW, 7.4 MW |
| 2.2 m in step | 694 days, 22 kW, 1.9 MW | 791 days, 89 kW, 7.5 MW |

The second and third figures are the site's cold load and its compressors. With the leak put right, the cold plant takes more than half of the site's 12 MW, and the 2.2 m case goes past two years. I have not changed the tool's default.

## Part D. Material for the book's section on the new model

Not book text.

### 1. The two models side by side

At the end of the deployment: 8,847 m/s, 104.7 A, the plate at 262 K, 36.7 m/s of slip (FORMULA).

**Model 1. The picture:** the current in the plate runs in a loop as long as a pole pitch and as wide as the coil. It goes across the plate under one pole, along it for 100 m, and back across under the next pole. It settles at once, as if the LIM had no ends.

| Step | Formula | Figure |
|---|---|---|
| Field at the plate | Coil current, turns, width and gap | 14.24 mT |
| Voltage around the loop | (4 / π) × slip speed × field × coil width | 1.33 V |
| Resistance of the loop | Resistivity × pitch / (thickness × coil width) | 1.805 × 10⁻⁴ ohm |
| Reactance of the loop | 2π × slip frequency × inductance | 1.804 × 10⁻⁴ ohm |
| Current | Voltage / √(resistance² + reactance²) | 5,213 A |
| Heat of three loops, and thrust = heat / slip speed | 3 × current² × resistance | 14.7 kW, 401 N |

The resistance and the reactance are equal. That is what the book calls the impedance match.

**Model 4. The picture:** the current runs out along one half of the plate's width and back along the other half, and turns around within about a plate's width. It needs time to build up, and time to die. The plate meets a new field at every LIM and at every coil end, and each time a current starts in it that holds it back.

| Step | Formula | 2.2 m plate, each on its own |
|---|---|---|
| Take the coils' field apart into waves | One frequency, many wavelengths | 30,000 waves |
| What the plate feels of each wave | Frequency w = coil frequency − wave number × plate speed | Slow for the main wave, fast for all the others |
| The plate's currents | Each kind of current dies in its own time τ | The main one: 85 ms, halved every 59 ms |
| Heat from each wave | ½ c² w² / (1 + w²τ²), added over the kinds | 778 kW in all |
| Thrust from each wave | Its heat × wave number / w | 71 N in all (7.3 kg) |

Here c is how strongly that wave drives that kind of current.

At the same speed and current, with the ends spread:

| Plate | Time of the main current, and halving time | Slip 36.7 m/s, on its own | Slip 200 m/s, on its own | Slip 200 m/s, in step |
|---|---|---|---|---|
| 1.2 m | 42 ms, 29 ms | 41 N, 537 kW | 55 N, 549 kW | 118 N, 416 kW |
| 2.2 m | 85 ms, 59 ms | 71 N, 778 kW | 91 N, 792 kW | 432 N, 620 kW |
| 2.87 m | 114 ms, 79 ms | 81 N, 876 kW | 101 N, 891 kW | 680 N, 722 kW |

In model 1, 99.6% of the power that crosses the gap becomes thrust. In model 4, with each site on its own, it is half, because the plate is heated at every edge it runs into.

### 2. Where they agree and where they part

Thrust of a LIM against slip, the coil at its limits, the plate at 250 K, ends spread, each on its own:

| Slip | 5 m/s | 10 | 20 | 36.7 | 60 | 100 | 150 | 200 |
|---|---|---|---|---|---|---|---|---|
| **100 m/s: model 1** | 333 N | 630 | 1,039 | 1,226 | 1,084 | 785 | 559 | 430 |
| Model 4, 2.2 m | 43 N | 99 | 212 | 397 | 645 | 1,033 | 1,428 | 1,715 |
| Model 4, 2.87 m | 113 N | 218 | 428 | 769 | 1,213 | 1,860 | 2,427 | 2,746 |
| **1,000 m/s: model 1** | 333 N | 630 | 1,039 | 1,226 | 1,084 | 785 | 559 | 430 |
| Model 4, 2.2 m | 381 N | 413 | 476 | 579 | 719 | 944 | 1,193 | 1,401 |
| Model 4, 2.87 m | 551 N | 598 | 690 | 841 | 1,042 | 1,363 | 1,709 | 1,986 |
| **8,847 m/s: model 1** | 110 N | 207 | 341 | 401 | 353 | 253 | 178 | 136 |
| Model 4, 2.2 m | 67 N | 68 | 69 | 71 | 73 | 77 | 82 | 87 |
| Model 4, 2.87 m | 75 N | 76 | 77 | 80 | 84 | 88 | 92 | 96 |

- **They are of the same size at low speed,** but model 1 does best at 37 m/s of slip and model 4 above 200 m/s.
- **They part at high speed.** Model 1 has no place for the plate's speed. It only loses thrust there because the coil's voltage cuts the current.

### 3. What model 4 has been checked against

- **Textbook cases:** a strip in a slow field, a thin strip, a wide sheet, and a coil over a moving sheet. All within about 1% (round 49).
- **Round 41,** a different method that shares no code with it.
- **A measurement of a magnet at the edge of a moving aluminum strip** (Mulcahy and others 1992, read in round 49). Drag within 3% over the strip.
- **In this round:** a finer cut of the plate changes the result by under 1%. Random phases agree with the rule for a site on its own.

**It has not been checked against a LIM of this kind. No one has measured one:** a LIM with no iron and with poles many times longer than its plate is wide.

**What test would settle it.** Round 49's bench test: an aluminum strip 60 mm wide and 10 mm thick on the rim of a wheel, under flat coils 100 mm wide with no iron and poles 0.5 m long. Measure the thrust against the slip. Model 1's slip of most thrust would be about eight times lower than model 4's. To test the ends as well, let the strip run past two such motors with a gap between them, first in step and then not.

### 4. Two sentences to choose between

- **If the book uses model 4:** "The thrust in this chapter comes from a calculation of the field and the currents in the reaction plate as it runs past each LIM, and it has been checked against known cases but not against a measured motor of this shape."
- **If the book keeps model 1:** "The thrust in this chapter comes from a simple model of one current loop for each pole, and a more detailed field calculation, which Volume III takes up, gives much less thrust at high speed and a much longer deployment."

With the first sentence, the 368 days and the 401 N cannot stay, and the design as described has no deployment time to give.

## Book checks

| # | Where | The book | What this round found |
|---|---|---|---|
| 1 | Table 9.1, Section 9.5 and Chapter 3: plate 1.2 m wide | 1.2 m | Your rule gives 2.2 m, or 2.87 m, depending on question 1 |
| 2 | Chapter 3 and the hardware table in Chapter 7: 8,185 + 1,872 = 10,057 kg, with 629 kg to spare under 10,686 | 1,872 kg of LIM plates | With 2.2 m plates the LIM plates are 3,432 kg and the sum is 11,617 kg, 931 kg over the allowance |
| 3 | Chapter 3, the casing bore: about 10 cm between the LIM plates and the stators | 10 cm | Table 9.1 has 200 mm, and all models use 200 mm. The two do not agree |
| 4 | Table 9.1: "Coil width 2 m" | Not said which turn | Question 1 |
| 5 | Section 9.5, the coils | Ends not described | Model 4 needs them spread over 33 m |
| 6 | Sections 9.2, 9.5: the plate is matched to the LIM's frequencies | Best slip 37 m/s | True in model 1. In model 4 the best slip of every width here is at the 200 m/s limit |
| 7 | Section 9.6: the heat is thrust × slip speed, 99.6% becomes thrust | 14.7 kW at the end | Model 4: hundreds of kilowatts, about half becomes thrust |
| 8 | Section 9.6: plates far below 500 K | 345 K, first day | Model 4: at 500 K throughout |
| 9 | Sections 9.6, 9.7, Tables 9.1 to 9.3: 368 days, 1,230 N, 401 N | Model 1 | Stand as model 1's results |
| 10 | Section 9.6 and the appendix on the code: "three independent thrust models" | Three | There is a fourth now |
| 11 | Section 9.11: each stator's frequency set by the cable's speed | No common phase | Stands. In model 4 it is what makes the difference at high speed |
| 12 | Section 11.6: the LIMs' 71 MN, and a brake of 27 and 40 MN | 71 MN | Model 4, 2.2 m plates, each on its own: 87 N × 177,892 LIMs = 15 MN of drive at full speed. Braking was not worked out |
| 13 | Table 14.2: cold load | 33.3 kW | 34 kW with the leak put right |

## What was not run

- Plates wider than 2.87 m, and spreads longer than 33 m.
- Slip above 200 m/s, other turns, 8 MW, or other lengths of LIM. Those are ruled.
- 100 mm plates with the sites in step.
- The sites in step while the ring grows from 43,389 to 44,473 km. Round 49 worked that out for the 1.2 m plate only.
- Braking, and the sideways force of a LIM, by model 4.
- The thrust of a single LIM from moment to moment when the sites are on their own.
- The cold box of a coil with spread ends.
- Whether the casing, the radiators and the cable can live with a wall at 486 K for years.
- Whether 2.2 m or 2.87 m plates fit beside the other hardware. The cable's side is 7.39 m, so there is room on paper.
- Long runs for the cases that take longer than two years, as you asked.

## Every assumed figure

| Figure | Value | What it does |
|---|---|---|
| Resistivity of titanium aluminide | 75 × 10⁻⁸ ohm m, from `lim_config.py` | Unverified. Round 49 found no measurement of the solid alloy |
| How the ends are spread | Evenly over the length | Sets the drag of the coil ends |
| Phases of sites on their own | Any phase equally likely | Gives the mean thrust |
| Plate temperature for the figures at one speed | 250 K, or 262 K in Part D1 | The runs work out the temperature themselves |
| Cold plant in the shortest possible time | 2.5 MW a site | Only in that estimate |
| Plates cool through the cable's whole 7.5 m² a meter | The tool's own | If they cooled only through their own faces they would be hotter |
| Tape for a coil with its outer edge at 2 m | Counted as before | Really 0.7% less |

## Files

- New: `tools/lim_field_table.py`, `tools/round55_lim.py`, `tools/round55_parts.py`, `data/lim_field_tables/` (43 tables, 3.7 MB, and a note), and the three `docs/round55_*` files.
- Logs in `runs/round55_logs/`: `partB1` to `partB6`, `partC_quick_runs.txt`, `partC_full_runs.txt`, `partC_long_beside_quick.txt`, `partD_for_the_book.txt`, `check_solver_against_round49.txt`, and a folder for each run.
- **Not touched, but now out of date:** `README.md` line 65, `data/README.md` line 71 and the round 41 line of `docs/CHAPTER_MAP.md` still describe round 41's model 4, and the chapter map has no line for this round. They are shared with the other window, so I left them.
- Nothing was committed. Nothing in `Vol_III` was changed.

## References

- T. M. Mulcahy, J. R. Hull, J. D. Almer and T. D. Rossing, "Edge effects on forces and magnetic fields produced by a conductor moving past a magnet", IEEE Transactions on Magnetics 28(5), 3318-3320 (1992), doi 10.1109/20.179796. Read in round 49.
- Nothing new was looked up in this round. The other sources are in `docs/round49_lim_plate_independent_check_2026-12.md`.
