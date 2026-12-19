# Round 58: the ring's LIMs: the short coil by model 1, how much power, and the copper's losses

Report for Paul, 18 December 2026. Brief: `Claude_Code_instructions_round58_ring_lim_short_coil_model1_and_power_2026-12-18.md`. Formulas: `docs/round58_derivations_2026-12.md` (Z1 to Z8). Logs: `runs/round58_logs/`. Scope: only the LIMs in the casing that drive the cable, and the deployment. It follows round 56 and uses its sets and tools.

## The plain answer

**The book has 368 days and 401 N for a LIM at the end, by model 1, with a pole pitch of 100 m, 12 MW a site and warm radiators of 0.75 m² on each meter of ring. That stands.** Nothing here changes the design. The book's design run by model 1 still gives 368.0 days and 401 N.

**1. The short coil works by both models.** With a pole pitch of 12.5 m and nothing else changed from Table 9.1, model 1 deploys the ring in 282 days and model 4 in 423 days (404 with the wider plate). SIM, long runs.

- Model 1 has no trouble with the short coil. It gets faster, and its 100 kV limit is never reached: the coil needs 27 kV.
- The two models never agree. Model 1 is the shorter at every pole pitch. At 6.25 m and 5 m both are under a year: 284 days by model 1 and 334 to 347 by model 4.
- Models 2 and 3 have no pole pitch in their thrust at all.

**2. How much power: there is no best power. The answer is "as much as the panels give, until the plates reach 500 K".** For the short coil by model 4, with the book's 0.75 m² of warm radiator, that happens at about 28 MW a site. More power than that is not drawn.

| Site power, by model 4 | Panel width | Set B | Set A |
|---|---|---|---|
| 8 MW | 55 m | 662 days | 638 days |
| 12 MW | 82 m | 423 days | 404 days |
| 16 MW | 110 m | 312 days | 296 days |
| 20 MW | 137 m | 249 days | 235 days |
| 24 MW | 165 m | 208 days | 195 days |
| 36, 48 and 58 MW (the site draws 28 MW and no more) | 247 to 399 m | 188 days | 172 days |

SIM, long runs. Set B is Table 9.1 with only the pole pitch at 12.5 m. Set A has the plate 2.2 m wide.

- **The first megawatts are worth the most.** From 8 to 12 MW each megawatt saves 60 days, from 12 to 16 MW 28 days, from 20 to 24 MW 10 days.
- **The floor is set by the warm radiators outside the casing,** which hold the plates at 500 K. With twice the radiator (1.5 m²) the floor moves to 47 MW and about 93 to 105 days. With four times (3.0 m²) there is no floor inside the 58 MW that panels 400 m wide give: 70 to 85 days at 58 MW.
- **For model 1's design the book's answer stands:** a floor of 337 days from 17.6 MW, set by the coil's 100 kV.
- **Four LIMs with twice the power: the gain is the power's and not the LIMs'.** Four LIMs at 24 MW take 207 days and two LIMs at 24 MW take 208 (set B).
- **The first days.** Unheld, a LIM pushes 7,040 N (set B) or 13,300 N (set A) in its first day, against the book's 1,230 N. Holding it to 1,230 N costs 25 to 30 days at 12 MW. Holding it to twice that costs 5 to 7 days.

**3. The losses in the tape's copper are small.** At the end of set B's run, at 362 Hz, they lie between 3 W and 1.4 kW in a LIM, beside 2.2 kW of hysteresis that the tool already counts. The low figure counts the superconductor's own shielding of the copper and the high one does not. Taking the high one, a site's cold load at the end rises from 50 to 52 kW and the deployment from 423 to 427.9 days.

- The book's coil at 44 Hz: 1.4 to 68 W in a LIM, beside 2.9 kW of hysteresis.
- At a 5 m pitch (892 Hz): 0.1 W to 1.9 kW in a LIM for round 56's set D, where the hysteresis is 0.24 kW.

### Questions for Paul

1. **The ring's LIMs, the first days, in the section on model 4.** With a short coil a LIM can push 7,000 to 13,700 N on the first day, because the site has its full power while the cable is still slow. The book's largest thrust is 1,230 N. Either the section gives the short coil as it runs unheld (423 days for set B, with 7,040 N on the first day), or with the thrust held to the book's 1,230 N (448 days), or with both. Which do you want?
2. **The ring's LIM coils, how the three coils that overlap lie on each other.** The tool's hysteresis, the tape's current limit and this round's copper loss all take one side of one coil alone. Three coils overlap everywhere along a LIM, and nobody has drawn how their sides lie. If they lay exactly on each other, the field through the tapes' faces could be up to twice as large, the copper's loss four times, and the two tapes of a turn would no longer share the current evenly. Either a next round lays the three coils out and works the tape's limit and losses again, or the section says that the coil's own field is that of one side alone. Which do you want?

Round 56's questions 2 (the slip rule) and 3 (the coil's width) are still open. Its question 1 (the copper's losses) is answered by Part C.

## How the figures are marked

- **SIM** is a run of `lim_simulation.py`. Quick runs have steps of 10 s on the first day and 100 s after it. Long runs have 1 s and 10 s. In this round the two agree within 0.3 days, except at the 500 K floor, where the quick runs are 3 to 4 days longer.
- **FORMULA** is worked out in the derivations file. Model 4's thrust tables, the "least time" and all of Part C's losses are FORMULA.
- **LOOKED UP** has its source in `runs/round58_logs/lookup_round58.md` ([N1] to [N10]) or in round 56's lookups ([M..]).
- **ASSUMED** is a figure I had to choose. They are listed near the end.

"Least time" is the shortest deployment that any controller could get inside all the limits (round 56's Y1). Kilograms beside a force are the mass it would hold up at sea level. "The leak follows the cable" means the heat that leaks into the bearing's cold coils follows the cable's temperature (`LEV_COIL_T_REF = 300.0`). It is the main case throughout, as your lean. "The tool as it is" has a leak of 10 kW a site at every temperature. The tool's default was not changed.

## Part A. The short coil by model 1

### 1. Sets B and A and the book's design by model 1

| Set | Leak follows the cable: quick | long | The tool as it is: quick | long |
|---|---|---|---|---|
| The book's design, 100 m | 364.3 | 364.3 | 368.0 | 368.0 |
| Set B, 12.5 m | 282.0 | 282.1 | 295.2 | 295.3 |
| Set A, 12.5 m | 281.7 | 281.8 | 294.9 | 294.9 |

SIM. Model 1 has no place for the plate's width, so sets A and B differ only by the heavier plates on the cable: 0.3 days.

The long runs in full, the leak following the cable:

|  | The book's design, 100 m | Set B, 12.5 m | Set A, 12.5 m |
|---|---|---|---|
| Deployment | 364.3 days | 282.1 days | 281.8 days |
| Most thrust of a LIM | 1,226 N (125 kg) on day 30 | 4,393 N (448 kg) on day 8 | 4,395 N (448 kg) on day 8 |
| Thrust at the end | 401 N (41 kg) | 516 N (53 kg) | 517 N (53 kg) |
| Most current, at the end | 183 A, 105 A | 167 A, 29 A | 167 A, 29 A |
| Most voltage | 100 kV | 27 kV | 27 kV |
| Days at the tape's current | 87 | 0 | 0 |
| Days at the site's power | 199 (day 84 to 283) | 279 (day 3 to 282) | 278 (day 3 to 282) |
| Days at the voltage limit | 91 (from day 273) | 0 | 0 |
| Hottest plate, casing wall | 345 K, 335 K | 491 K, 478 K | 491 K, 478 K |
| Most heat in a plate | 95 kW | 473 kW | 473 kW |
| Cold load, compressors, most | 34.2 kW, 2.85 MW | 95.4 kW, 7.95 MW | 95.4 kW, 7.95 MW |
| Cold radiator's width | 5.5 m | 15.5 m | 15.5 m |
| Most hysteresis in a LIM | 6.7 kW | 7.7 kW | 7.7 kW |
| Frequency at the end, slip | 44 Hz, 36.7 m/s | 354 Hz, 9.6 m/s | 354 Hz, 9.6 m/s |

The same with the tool as it is (a leak of 10 kW a site at every temperature):

|  | The book's design, 100 m | Set B, 12.5 m | Set A, 12.5 m |
|---|---|---|---|
| Deployment | 368.0 days | 295.3 days | 294.9 days |
| Most thrust of a LIM | 1,226 N (125 kg) on day 30 | 3,943 N (402 kg) on day 9 | 3,945 N (402 kg) on day 9 |
| Thrust at the end | 401 N (41 kg) | 491 N (50 kg) | 491 N (50 kg) |
| Most current, at the end | 183 A, 105 A | 174 A, 28 A | 174 A, 28 A |
| Most voltage | 100 kV | 27 kV | 27 kV |
| Days at the tape's current | 88 | 0 | 0 |
| Days at the site's power | 216 (day 85 to 301) | 287 (day 8 to 295) | 287 (day 8 to 295) |
| Days at the voltage limit | 79 (from day 289) | 0 | 0 |
| Hottest plate, casing wall | 345 K, 335 K | 491 K, 478 K | 491 K, 478 K |
| Most heat in a plate | 95 kW | 473 kW | 473 kW |
| Cold load, compressors, most | 33.3 kW, 2.77 MW | 49.6 kW, 4.13 MW | 49.6 kW, 4.13 MW |
| Cold radiator's width | 5.4 m | 8.0 m | 8.0 m |
| Most hysteresis in a LIM | 6.8 kW | 14.6 kW | 14.6 kW |
| Frequency at the end, slip | 44 Hz, 36.7 m/s | 354 Hz, 9.6 m/s | 354 Hz, 9.6 m/s |

- **The site's power binds from the third day to the last.** The voltage limit, which gives the book's design its last 91 days, is never reached: the most is 27 kV.
- **The hot first week is the tool's start and not the coil.** The book's slip rule starts every run at 200 m/s of slip and brings it down over days. With the short coil model 1's best slip is 10 m/s, so for the first week the plate takes most of the power as heat. The plates are above 400 K for 7 days. After ten days they are at 317 K, and at the end at 244 K, where the book's design has 339 K and 261 K.
- **With the tool's rule "best"** (the slip goes to its best value within hours) set B takes 276.8 days and the book's design 356.1 days. The plates are then at 280 K or less after ten days. But the LIM pushes 20,800 N (2,121 kg) in its first hours, since nothing holds it. SIM, long runs, `partA6_model1_start.txt`.
- **After the first two weeks the short coil runs cooler and with less cold load than the book's design:** 14 kW at the end against 20 kW, because the coil carries 29 A in place of 105 A.

### 2. Models 2 and 3

| Model | Set | Leak | Days | Most thrust, first day | End | Most current, voltage | Hottest plate | Cold load, compressors |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Model 2 | The book's design, 100 m | leak follows the cable | 282.5 | 19,750 N (2,014 kg) | 509 N (52 kg) | 120 A, 48 kV | 499 K | 86.8 kW, 7.24 MW |
| Model 2 | The book's design, 100 m | the tool as it is | 290.2 | 24,924 N (2,542 kg) | 487 N (50 kg) | 120 A, 47 kV | 499 K | 19.9 kW, 1.66 MW |
| Model 2 | Set B, 12.5 m | leak follows the cable | 440.0 | 15,598 N (1,591 kg) | 287 N (29 kg) | 117 A, 99 kV | 500 K | 89.1 kW, 7.42 MW |
| Model 2 | Set B, 12.5 m | the tool as it is | 457.5 | 21,464 N (2,189 kg) | 276 N (28 kg) | 115 A, 97 kV | 500 K | 68.2 kW, 5.69 MW |
| Model 2 | Set A, 12.5 m | leak follows the cable | 439.3 | 15,620 N (1,593 kg) | 287 N (29 kg) | 117 A, 99 kV | 500 K | 89.0 kW, 7.42 MW |
| Model 2 | Set A, 12.5 m | the tool as it is | 456.8 | 21,451 N (2,187 kg) | 276 N (28 kg) | 115 A, 97 kV | 500 K | 68.2 kW, 5.69 MW |
| Model 3 | The book's design, 100 m | leak follows the cable | 322.2 | 2,458 N (251 kg) | 455 N (46 kg) | 128 A, 70 kV | 492 K | 82.5 kW, 6.88 MW |
| Model 3 | The book's design, 100 m | the tool as it is | 304.1 | 2,458 N (251 kg) | 479 N (49 kg) | 127 A, 72 kV | 492 K | 23.8 kW, 1.98 MW |
| Model 3 | Set B, 12.5 m | leak follows the cable | 363.9 | 2,458 N (251 kg) | 414 N (42 kg) | 117 A, 67 kV | 492 K | 83.2 kW, 6.94 MW |
| Model 3 | Set B, 12.5 m | the tool as it is | 348.6 | 2,458 N (251 kg) | 430 N (44 kg) | 116 A, 68 kV | 492 K | 44.8 kW, 3.73 MW |
| Model 3 | Set A, 12.5 m | leak follows the cable | 363.5 | 2,458 N (251 kg) | 415 N (42 kg) | 117 A, 66 kV | 492 K | 83.2 kW, 6.94 MW |
| Model 3 | Set A, 12.5 m | the tool as it is | 348.2 | 2,458 N (251 kg) | 431 N (44 kg) | 116 A, 68 kV | 492 K | 44.8 kW, 3.74 MW |

SIM, quick runs.

**What each of the three older models does with the pole pitch** (FORMULA Z1, checked against the tool's own functions in `partA4_model1_and_pitch.txt`):

- **Model 1** has the pole pitch in the plate's circuit: one loop of current for each pole. A shorter pole has less resistance and much less inductance. The most thrust for an ampere goes up 17 times from 100 m to 12.5 m, and the slip of most thrust comes down from 38.5 to 10.3 m/s.
- **Model 2** has no pole pitch in its thrust. Its goodness factor is the same at every pitch for the same slip speed.
- **Model 3** has none either: its thrust is the slip ratio times the magnetic pressure.

Models 2 and 3 still give other days with the short coil, for two reasons that are not in their thrust. The tape's hysteresis goes with the frequency, which is eight times higher, and it is paid from the site's 12 MW: model 2 ends with 25.7 kW of hysteresis in a LIM. And the tool's slip rule was written for model 1: it looks for the best slip with the frequency fixed at 1 Hz, which for models 2 and 3 makes the slip it aims at depend on the pitch (24 m/s at 100 m and 8 m/s at 12.5 m for model 2).

### 3. The pole pitch, with the rest as Table 9.1

Plate 1.2 m by 200 mm, 165 turns, LIM 300 m long, 12 MW, 100 kV, 70 K, each site on its own, the leak following the cable. For model 4 the coils' ends are spread over a third of the pole pitch.

| Pole pitch | Coils in a LIM | Frequency at the end | Model 1, quick run | Model 1, the tool as it is | Model 4, least time | Model 4, quick run | Model 1: most current, voltage | Model 4: most current, voltage |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 100 m | 9 | 45 Hz | 364.3 | 368.0 | 2626 | 2703.7 | 183 A, 100 kV | 183 A, 82 kV |
| 50 m | 18 | 90 Hz | 310.9 | 319.8 | 1255 | 1250.2 | 183 A, 71 kV | 183 A, 89 kV |
| 25 m | 36 | 181 Hz | 292.2 | 303.7 | 658 | 651.6 | 183 A, 45 kV | 183 A, 75 kV |
| 20 m | 45 | 226 Hz | 287.8 | 300.1 | 554 | 549.0 | 183 A, 39 kV | 183 A, 68 kV |
| 12.5 m | 72 | 362 Hz | 282.0 | 295.2 | 426 | 422.6 | 168 A, 27 kV | 183 A, 53 kV |
| 10 m | 90 | 452 Hz | 282.6 | 295.2 | 393 | 389.6 | 140 A, 23 kV | 177 A, 45 kV |
| 6.25 m | 144 | 724 Hz | 283.5 | 296.1 | 350 | 347.3 | 89 A, 15 kV | 172 A, 33 kV |
| 5 m | 180 | 905 Hz | 284.1 | 296.9 | 336 | 334.1 | 68 A, 12 kV | 166 A, 29 kV |

Quick runs are SIM. The least time is FORMULA.

- **Model 1's best pitch is about 12.5 m,** and from 25 m down the time changes by 10 days and no more. The site's 12 MW binds, and a coil that pushes harder for each ampere cannot use more power than there is.
- **Model 4 gains all the way down:** 652 days at 25 m, 423 at 12.5 m, 334 at 5 m.
- **At every pitch model 1 is the shorter.** The gap is 7 times at 100 m, 1.5 times at 12.5 m and 1.2 times at 5 m.

### 4. What changes in model 1 when the coil is shortened

In model 1 each pole of the wave drives one loop of current in the plate. When the pole is shortened from 100 m to 12.5 m, three things change. **The frequency** goes up eight times, from 44 Hz to 354 Hz at the end, because the same wave speed now passes eight poles in the time of one. **The thrust for each ampere** goes up 17 times, because a short loop has less resistance and far less inductance, and a 300 m LIM holds 24 poles in place of 3. **The slip of most thrust** comes down from 38.5 m/s to 10.3 m/s, so less of the power is left in the plate as heat. **The voltage** for the same current does not change at all: a coil half as long has half the inductance and runs at twice the frequency. But the coil now needs 29 A at the end in place of 105 A, so it needs 27 kV in place of 100 kV. What model 1 has no place for: the coils' ends; the LIM's length, except as a count of poles; the plate's speed past the casing; the plate's width; and the time a piece of plate spends under a LIM, which is 34 thousandths of a second at full speed. Those are what model 4 adds, and they are why model 4 needs the short coil and model 1 only profits from it.

### 5. The plain verdict

- **Does a coil of 12.5 m deploy the ring in about a year by both models? Yes, within two months of a year.** Model 1: 282 days. Model 4: 423 days for set B and 404 for set A.
- **Is there a pole pitch at which both do? Yes, every pitch from 12.5 m down.** At 10 m: 283 and 390 days. At 6.25 m: 284 and 347 days. At 5 m: 284 and 334 days. At 25 m model 4 takes 652 days and at 100 m about 2,700.
- **Model 1 does not give something very different with the short coil.** It gives a shorter deployment, and the limit that binds is the site's 12 MW in place of the tape's current, the power and the voltage in turn.

## Part B. How much power

The book has: Chapter 8 sizes 83 m of panel for each meter of ring for 12 MW a site, and says panels 400 m wide give about 58 MW a site. Section 9.8, by model 1: 536 days at 8 MW, 368 at 12 MW, 339 at 16 MW, 337 at 20 or 24 MW, a floor set by the voltage.

### 1. Sets B and A by model 4 against the power

Long runs (SIM). Panel width by Chapter 8's 291 W/m² (Z3). "Least time" and its shares are FORMULA.

**Set B**

| Site power | Panel width | Days | Days saved for each MW | Most the site draws | Most thrust in the first day | Thrust after one day | Thrust at the end | Most current, voltage | Hottest plate, wall | Cold load, compressors, cold radiator | Warm radiators, each meter of ring | Least time, days | Share of the least time under each limit |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 8 MW | 55 m | 662.2 |  | 8.0 MW | 6,278 N (640 kg) | 4,868 N (496 kg) | 210 N (21 kg) | 181 A, 42 kV | 475 K, 462 K | 74 kW, 6.2 MW, 12.0 m | 1,739 W | 671 | power 100% |
| 12 MW | 82 m | 422.6 | 59.9 | 12.0 MW | 7,040 N (718 kg) | 6,212 N (633 kg) | 329 N (34 kg) | 183 A, 53 kV | 493 K, 479 K | 91 kW, 7.6 MW, 14.8 m | 2,016 W | 426 | power 100% |
| 16 MW | 110 m | 312.2 | 27.6 | 16.0 MW | 7,040 N (718 kg) | 6,935 N (707 kg) | 445 N (45 kg) | 183 A, 61 kV | 500 K, 485 K | 102 kW, 8.5 MW, 16.6 m | 2,126 W | 314 | power 100% |
| 20 MW | 137 m | 248.9 | 15.8 | 20.0 MW | 7,040 N (718 kg) | 6,935 N (707 kg) | 560 N (57 kg) | 183 A, 68 kV | 500 K, 486 K | 111 kW, 9.2 MW, 17.9 m | 2,127 W | 250 | power 99%, tape 1% |
| 24 MW | 165 m | 208.2 | 10.2 | 24.0 MW | 7,040 N (718 kg) | 6,935 N (707 kg) | 672 N (69 kg) | 183 A, 74 kV | 500 K, 486 K | 119 kW, 9.9 MW, 19.2 m | 2,132 W | 209 | power 95%, plate's 500 K 3%, power and 500 K 1%, tape 1% |
| 36 MW | 247 m | 188.2 | 1.7 | 27.8 MW | 7,040 N (718 kg) | 6,935 N (707 kg) | 720 N (73 kg) | 183 A, 77 kV | 500 K, 486 K | 119 kW, 9.9 MW, 19.2 m | 2,133 W | 187 | plate's 500 K 99%, tape 1% |
| 48 MW | 330 m | 188.2 | 0.0 | 27.8 MW | 7,040 N (718 kg) | 6,935 N (707 kg) | 720 N (73 kg) | 183 A, 77 kV | 500 K, 486 K | 119 kW, 9.9 MW, 19.2 m | 2,133 W | 187 | plate's 500 K 99%, tape 1% |
| 58 MW | 399 m | 188.2 | 0.0 | 27.8 MW | 7,040 N (718 kg) | 6,935 N (707 kg) | 720 N (73 kg) | 183 A, 77 kV | 500 K, 486 K | 119 kW, 9.9 MW, 19.2 m | 2,133 W | 187 | plate's 500 K 99%, tape 1% |

**Set A**

| Site power | Panel width | Days | Days saved for each MW | Most the site draws | Most thrust in the first day | Thrust after one day | Thrust at the end | Most current, voltage | Hottest plate, wall | Cold load, compressors, cold radiator | Warm radiators, each meter of ring | Least time, days | Share of the least time under each limit |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 8 MW | 55 m | 637.9 |  | 8.0 MW | 11,025 N (1,124 kg) | 5,859 N (597 kg) | 213 N (22 kg) | 167 A, 37 kV | 476 K, 462 K | 74 kW, 6.2 MW, 12.0 m | 1,749 W | 647 | power 100% |
| 12 MW | 82 m | 403.9 | 58.5 | 12.0 MW | 13,297 N (1,356 kg) | 7,671 N (782 kg) | 336 N (34 kg) | 172 A, 46 kV | 490 K, 476 K | 85 kW, 7.1 MW, 13.8 m | 1,971 W | 408 | power 100% |
| 16 MW | 110 m | 296.4 | 26.9 | 16.0 MW | 13,656 N (1,392 kg) | 9,448 N (963 kg) | 458 N (47 kg) | 179 A, 53 kV | 492 K, 478 K | 92 kW, 7.6 MW, 14.8 m | 2,007 W | 299 | power 100% |
| 20 MW | 137 m | 234.7 | 15.4 | 20.0 MW | 13,656 N (1,392 kg) | 11,347 N (1,157 kg) | 578 N (59 kg) | 179 A, 60 kV | 499 K, 485 K | 100 kW, 8.3 MW, 16.1 m | 2,115 W | 236 | power 100% |
| 24 MW | 165 m | 194.8 | 10.0 | 24.0 MW | 13,656 N (1,392 kg) | 11,285 N (1,151 kg) | 697 N (71 kg) | 179 A, 65 kV | 500 K, 486 K | 104 kW, 8.7 MW, 16.8 m | 2,132 W | 196 | power 99%, plate's 500 K 1% |
| 36 MW | 247 m | 172.4 | 1.9 | 28.6 MW | 13,656 N (1,392 kg) | 11,285 N (1,151 kg) | 741 N (76 kg) | 179 A, 67 kV | 500 K, 486 K | 104 kW, 8.7 MW, 16.8 m | 2,132 W | 170 | plate's 500 K 100% |
| 48 MW | 330 m | 172.4 | 0.0 | 28.6 MW | 13,656 N (1,392 kg) | 11,285 N (1,151 kg) | 741 N (76 kg) | 179 A, 67 kV | 500 K, 486 K | 104 kW, 8.7 MW, 16.8 m | 2,132 W | 170 | plate's 500 K 100% |
| 58 MW | 399 m | 172.4 | 0.0 | 28.6 MW | 13,656 N (1,392 kg) | 11,285 N (1,151 kg) | 741 N (76 kg) | 179 A, 67 kV | 500 K, 486 K | 104 kW, 8.7 MW, 16.8 m | 2,132 W | 170 | plate's 500 K 100% |

- **Days saved for each megawatt,** as Section 9.8 counts them: 60 from 8 to 12 MW, 28 from 12 to 16 MW, 16 from 16 to 20 MW, 10 from 20 to 24 MW, and nothing above 28 MW. Model 1's design has 42, 7 and then nothing.
- **The thrust in the first day** does not grow with the power above 12 MW (set B) or 16 MW (set A). The tape's current sets it: 7,040 N and 13,660 N.
- **The plates.** At 12 MW they reach 490 to 493 K on the first day, are at 428 K or less after the tenth day, and at 414 K at the end. At 24 MW they are at 484 to 500 K all the time. The cold load rises with them, from 91 kW at 12 MW to 119 kW (set B).
- **The voltage** rises with the power but stays under the limit: 77 kV at the floor for set B.

### 2. Where the power stops being what binds

The least time megawatt by megawatt (FORMULA, `partB2x_floor.txt`), with the book's 0.75 m² of warm radiator:

| Site power | Set B: least time | Plate at 500 K for | Set A: least time | Plate at 500 K for |
|---|---|---|---|---|
| 24 MW | 208.9 days | 4% of the time | 195.7 days | 1% |
| 25 MW | 201.1 | 6% | 187.8 | 2% |
| 26 MW | 194.1 | 14% | 180.6 | 36% |
| 27 MW | 188.9 | 53% | 175.4 | 40% |
| 28 MW | 186.6 | 99% | 171.6 | 70% |
| 29 MW and more, to 1,000 MW | 186.6 | 99% | 170.3 | 100% |

- **The power stops binding at 27.9 MW (set B) and 28.6 MW (set A).** The site never draws more, whatever it is given. That is a panel 192 to 197 m wide.
- **What binds after it is the plate's 500 K.** Each plate then has 508 kW of heat for the whole deployment, and the current is cut back to hold it there. The tape's current binds for the first 1% of the time. The voltage reaches 77 kV (set B) and 67 kV (set A) and does not bind. The slip is at its 200 m/s limit above 5,000 m/s, as at 12 MW.
- **So model 4 has a floor inside 58 MW, as model 1 has: 187 to 188 days for set B and 170 to 172 for set A.** Model 1's floor is the coil's voltage. Model 4's is the plates' heat.
- **At 12 MW by model 4 the power binds for all of the time,** and at 20 MW for 99% of it.

### 3. The first days

Each power again with the thrust of a LIM held (Z2). Days, the cost in days against the run that is not held, and for how long the thrust sat at the held figure. Long runs (SIM).

**Set B**

| Site power | Not held: days | Not held: most thrust in the first day | Held to 1,230 N (125 kg): days (cost), time held | Held to 2,460 N (251 kg) | Held to 4,920 N (502 kg) |
|---|---|---|---|---|---|
| 8 MW | 662.2 | 6,278 N (640 kg) | 676.5 (+14.3), held 35 days | 664.5 (+2.3), held 7 days | 662.3 (+0.1), held 1 days |
| 12 MW | 422.6 | 7,040 N (718 kg) | 448.0 (+25.4), held 59 days | 427.3 (+4.7), held 13 days | 423.1 (+0.4), held 2 days |
| 16 MW | 312.2 | 7,040 N (718 kg) | 348.8 (+36.6), held 83 days | 319.3 (+7.0), held 19 days | 313.0 (+0.8), held 4 days |
| 20 MW | 248.9 | 7,040 N (718 kg) | 296.6 (+47.6), held 108 days | 258.2 (+9.3), held 24 days | 249.9 (+0.9), held 5 days |
| 24 MW | 208.2 | 7,040 N (718 kg) | 266.6 (+58.3), held 132 days | 219.4 (+11.2), held 30 days | 209.2 (+0.9), held 5 days |
| 36 MW | 188.2 | 7,040 N (718 kg) | stopped; quick run 254.7, least time 252 | 199.6 (+11.4), held 32 days | 189.2 (+1.0), held 5 days |
| 48 MW | 188.2 | 7,040 N (718 kg) | 252.8 (+64.6), held 150 days | 199.6 (+11.4), held 32 days | 189.2 (+1.0), held 5 days |
| 58 MW | 188.2 | 7,040 N (718 kg) | 252.8 (+64.6), held 150 days | 199.6 (+11.4), held 32 days | 189.2 (+1.0), held 5 days |

**Set A**

| Site power | Not held: days | Not held: most thrust in the first day | Held to 1,230 N (125 kg): days (cost), time held | Held to 2,460 N (251 kg) | Held to 4,920 N (502 kg) |
|---|---|---|---|---|---|
| 8 MW | 637.9 | 11,025 N (1,124 kg) | 656.0 (+18.1), held 40 days | 641.7 (+3.8), held 9 days | 638.5 (+0.6), held 2 days |
| 12 MW | 403.9 | 13,297 N (1,356 kg) | 434.2 (+30.3), held 65 days | 410.6 (+6.7), held 15 days | 405.1 (+1.2), held 3 days |
| 16 MW | 296.4 | 13,656 N (1,392 kg) | 338.8 (+42.4), held 90 days | 306.0 (+9.6), held 22 days | 298.2 (+1.9), held 5 days |
| 20 MW | 234.7 | 13,656 N (1,392 kg) | 289.1 (+54.4), held 115 days | 247.2 (+12.5), held 28 days | 237.2 (+2.5), held 6 days |
| 24 MW | 194.8 | 13,656 N (1,392 kg) | 261.0 (+66.2), held 139 days | 210.0 (+15.3), held 34 days | 197.7 (+3.0), held 8 days |
| 36 MW | 172.4 | 13,656 N (1,392 kg) | stopped; quick run 250.5, least time 249 | stopped; quick run 191.6, least time 188 | 175.3 (+3.0), held 9 days |
| 48 MW | 172.4 | 13,656 N (1,392 kg) | stopped; quick run 250.5, least time 249 | 189.4 (+17.0), held 40 days | 175.3 (+3.0), held 9 days |
| 58 MW | 172.4 | 13,656 N (1,392 kg) | 249.1 (+76.8), held 161 days | 189.4 (+17.0), held 40 days | 175.3 (+3.0), held 9 days |

- **Holding the thrust to the book's 1,230 N is not cheap with a short coil.** At 12 MW it costs 25 days (set B) and 30 days (set A), because the LIM sits at 1,230 N for about two months. At 24 MW it costs 58 to 66 days.
- **Holding it to twice the book's, 2,460 N, costs 5 to 7 days at 12 MW.** Holding it to four times costs a day.
- Round 56 said a held thrust "would lose little time". That holds for four times the book's thrust, and not for the book's.
- **Four of the 96 long runs were stopped by the tool's own check,** at 36 and 48 MW with the thrust held to 1,230 or 2,460 N. The plates reach 500 K while the thrust is still held; the tool then cuts the current and the slip, the hold from outside asks for the thrust back, and the site's power goes more than 10% over its limit for a moment. For those four the table gives the quick run and the least time. A hold inside the tool's controller would give way to the heat limit; this one, put in from outside, does not.

### 4. Four LIMs at a site with twice the power

Long runs (SIM). Four LIMs are two plates on each side of the cable. The cable is sized again for them.

| Set | Site power | LIMs | Days | Least time | Most thrust of a LIM, first day | Thrust of a LIM at the end | Most current, voltage | Hottest plate, wall | Cold load, compressors | Most the site draws | Hardware on each meter of cable | Share of the least time under each limit |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| B | 12 MW | 2 | 422.6 | 426 | 7,040 N (718 kg) | 329 N (34 kg) | 183 A, 53 kV | 493 K, 479 K | 91 kW, 7.6 MW | 12.0 MW | 10,686 kg | power 100% |
| B | 12 MW | 4 | 435.4 | 440 | 4,695 N (479 kg) | 160 N (16 kg) | 173 A, 37 kV | 490 K, 477 K | 95 kW, 8.0 MW | 12.0 MW | 12,558 kg | power 100% |
| B | 24 MW | 2 | 208.2 | 209 | 7,040 N (718 kg) | 672 N (69 kg) | 183 A, 74 kV | 500 K, 486 K | 119 kW, 9.9 MW | 24.0 MW | 10,686 kg | power 95%, plate's 500 K 3%, power and 500 K 1%, tape 1% |
| B | 24 MW | 4 | 206.5 | 207 | 4,695 N (479 kg) | 340 N (35 kg) | 178 A, 53 kV | 500 K, 486 K | 121 kW, 10.1 MW | 24.0 MW | 12,558 kg | power 95%, plate's 500 K 3%, power and 500 K 1% |
| B | 48 MW | 2 | 188.2 | 187 | 7,040 N (718 kg) | 720 N (73 kg) | 183 A, 77 kV | 500 K, 486 K | 119 kW, 9.9 MW | 27.8 MW | 10,686 kg | plate's 500 K 99%, tape 1% |
| B | 48 MW | 4 | 188.4 | 186 | 4,695 N (479 kg) | 364 N (37 kg) | 178 A, 55 kV | 500 K, 486 K | 121 kW, 10.1 MW | 27.6 MW | 12,558 kg | plate's 500 K 100% |
| A | 12 MW | 2 | 403.9 | 408 | 13,297 N (1,356 kg) | 336 N (34 kg) | 172 A, 46 kV | 490 K, 476 K | 85 kW, 7.1 MW | 12.0 MW | 12,246 kg | power 100% |
| A | 12 MW | 4 | 419.3 | 425 | 8,273 N (844 kg) | 162 N (17 kg) | 158 A, 32 kV | 490 K, 476 K | 89 kW, 7.5 MW | 12.0 MW | 15,678 kg | power 100% |
| A | 24 MW | 2 | 194.8 | 196 | 13,656 N (1,392 kg) | 697 N (71 kg) | 179 A, 65 kV | 500 K, 486 K | 104 kW, 8.7 MW | 24.0 MW | 12,246 kg | power 99%, plate's 500 K 1% |
| A | 24 MW | 4 | 195.7 | 197 | 8,883 N (906 kg) | 349 N (36 kg) | 165 A, 46 kV | 500 K, 486 K | 111 kW, 9.2 MW | 24.0 MW | 15,678 kg | power 99%, plate's 500 K 1% |
| A | 48 MW | 2 | 172.4 | 170 | 13,656 N (1,392 kg) | 741 N (76 kg) | 179 A, 67 kV | 500 K, 486 K | 104 kW, 8.7 MW | 28.6 MW | 12,246 kg | plate's 500 K 100% |
| A | 48 MW | 4 | 172.7 | 170 | 8,883 N (906 kg) | 363 N (37 kg) | 165 A, 47 kV | 500 K, 486 K | 111 kW, 9.2 MW | 28.7 MW | 15,678 kg | plate's 500 K 100% |

- **Four LIMs at 24 MW against two LIMs at 12 MW:** 207 days against 423 (set B). The time halves.
- **But two LIMs at 24 MW do the same:** 208 days. The gain comes from the power. The plates' heat goes into the same cable and out through the same warm radiators, whether two plates carry it or four.
- **Four LIMs at the same 12 MW are 13 to 15 days slower than two,** because the second pair's coils add to the cold plant.
- **At 48 MW both are at the 500 K floor.** Four LIMs draw no more than two: 27.6 to 28.7 MW.
- Four LIMs put 1,872 kg (set B) or 3,432 kg (set A) more on each meter of cable.

### 5. The warm radiators

The book has 0.75 m² of warm radiator on each meter of ring (Chapter 14). Long runs (SIM) where a run was made, the least time (FORMULA), and the share of the least time with the plate at 500 K.

**Set B**

| Site power | 0.75 m² (the book's) | 1.5 m² | 3.0 m² |
|---|---|---|---|
| 8 MW | 662.2 days (least time 671); at 500 K for 0% | least time 577; at 500 K for 0% | least time 532; at 500 K for 0% |
| 12 MW | 422.6 days (least time 426); at 500 K for 0% | least time 370; at 500 K for 0% | least time 343; at 500 K for 0% |
| 16 MW | 312.2 days (least time 314); at 500 K for 0% | 273.1 days (least time 275); at 500 K for 0% | 254.1 days (least time 256); at 500 K for 0% |
| 20 MW | 248.9 days (least time 250); at 500 K for 1% | 218.4 days (least time 219); at 500 K for 0% | 203.6 days (least time 205); at 500 K for 0% |
| 24 MW | 208.2 days (least time 209); at 500 K for 4% | 182.6 days (least time 183); at 500 K for 0% | 170.6 days (least time 171); at 500 K for 0% |
| 36 MW | 188.2 days (least time 187); at 500 K for 99% | 124.5 days (least time 125); at 500 K for 2% | 116.5 days (least time 117); at 500 K for 0% |
| 48 MW | 188.2 days (least time 187); at 500 K for 99% | 103.7 days (least time 105); at 500 K for 61% | 93.6 days (least time 96); at 500 K for 0% |
| 58 MW | 188.2 days (least time 187); at 500 K for 99% | 103.7 days (least time 105); at 500 K for 61% | 84.8 days (least time 86); at 500 K for 2% |

**Set A**

| Site power | 0.75 m² (the book's) | 1.5 m² | 3.0 m² |
|---|---|---|---|
| 8 MW | 637.9 days (least time 647); at 500 K for 0% | least time 559; at 500 K for 0% | least time 517; at 500 K for 0% |
| 12 MW | 403.9 days (least time 408); at 500 K for 0% | least time 356; at 500 K for 0% | least time 331; at 500 K for 0% |
| 16 MW | 296.4 days (least time 299); at 500 K for 0% | 260.1 days (least time 262); at 500 K for 0% | 242.5 days (least time 244); at 500 K for 0% |
| 20 MW | 234.7 days (least time 236); at 500 K for 0% | 206.6 days (least time 208); at 500 K for 0% | 193.0 days (least time 194); at 500 K for 0% |
| 24 MW | 194.8 days (least time 196); at 500 K for 1% | 171.6 days (least time 172); at 500 K for 0% | 160.7 days (least time 161); at 500 K for 0% |
| 36 MW | 172.4 days (least time 170); at 500 K for 100% | 114.8 days (least time 115); at 500 K for 0% | 107.7 days (least time 108); at 500 K for 0% |
| 48 MW | 172.4 days (least time 170); at 500 K for 100% | 93.4 days (least time 93); at 500 K for 99% | 81.7 days (least time 82); at 500 K for 0% |
| 58 MW | 172.4 days (least time 170); at 500 K for 100% | 93.4 days (least time 93); at 500 K for 99% | 69.9 days (least time 72); at 500 K for 1% |

Where the floor lies (FORMULA, `partB2x_floor.txt`):

| Warm radiators | Set B: the site draws at most | Floor | Set A: the site draws at most | Floor | What binds at the floor |
|---|---|---|---|---|---|
| 0.75 m² (the book) | 27.9 MW | 187 days | 28.6 MW | 170 days | The plate's 500 K |
| 1.5 m² | 46.5 MW | 105 days | 47.0 MW | 93 days | The plate's 500 K; for set B the 100 kV as well, from 40 MW |
| 3.0 m² | 76.8 MW | 80 days | 76.1 MW | 61 days | The 100 kV and the plate's 500 K; outside the 58 MW of Chapter 8 |

- **With 0.75 m² the plates reach 500 K for good at 28 MW.** They first touch it at 16 MW (set B) and 20 to 24 MW (set A), on the first day only.
- **More radiator helps at every power,** because cooler plates leak less into the bearing's cold coils. At 12 MW the least time goes from 426 to 370 days (1.5 m²) and 343 days (3.0 m²) for set B.
- **With 3.0 m² there is no floor inside 58 MW.** At 58 MW set B takes 85 days and set A 70 days, and the coil's 100 kV starts to bind.

### 6. The check against the book: the book's design by model 1

| Site power | The book's design, the tool as it is: days | 100 kV from day | Most the site draws | The book's design, leak follows the cable | Set B by model 1: days | Most the site draws | Hottest plate | Share of the time at each limit |
|---|---|---|---|---|---|---|---|---|
| 8 MW | 536.4 | never | 8.0 MW | 512.2 | 443.2 | 8.0 MW | 471 K | power 100% |
| 12 MW | 368.0 | 289 | 12.0 MW | 364.3 | 282.0 | 12.0 MW | 492 K | power 99% |
| 16 MW | 338.7 | 167 | 16.0 MW | 337.2 | 208.9 | 16.0 MW | 492 K | power 97% |
| 20 MW | 337.3 | 143 | 17.6 MW | 337.3 | 167.6 | 20.0 MW | 492 K | power 95% |
| 24 MW | 337.3 | 143 | 17.6 MW | 337.3 | 141.0 | 24.0 MW | 492 K | power 92% |
| 36 MW | 337.3 | 143 | 17.6 MW | 337.3 | 98.7 | 36.0 MW | 492 K | power 85% |
| 48 MW | 337.3 | 143 | 17.6 MW | 337.3 | 78.8 | 48.0 MW | 492 K | power 77% |
| 58 MW | 337.3 | 143 | 17.6 MW | 337.3 | 69.1 | 58.0 MW | 493 K | power 71% |

SIM, quick runs. With the tool as it is the runs give 536.4, 368.0, 338.7 and 337.3 days, where Table 9.4 has 536, 368, 339 and 337. The long runs at 16 and 24 MW give 338.7 and 337.3 days (`partB6_long_check.txt`). The 100 kV is reached on day 289, 167 and 143, as in Table 9.4, and the site never draws more than 17.6 MW, as Section 9.8 says. The tool and the book agree.

The last columns are set B by model 1. By model 1 the short coil has no floor inside 58 MW: the voltage is 62 kV at 58 MW.

### 7. The plain verdict on "How much is optimal?"

**There is no best power. The runs show "as much as the panels give, until one limit binds", and the limit and its power are these:**

| | The limit | The power at which it binds | Panel width | Days there |
|---|---|---|---|---|
| Model 4, set B, the book's 0.75 m² of warm radiator | The plates' 500 K | 27.9 MW | 192 m | 188 |
| Model 4, set A | The plates' 500 K | 28.6 MW | 197 m | 172 |
| Model 4, sets B and A with 1.5 m² | The plates' 500 K | 46.5 to 47 MW | 320 to 323 m | 93 to 105 |
| Model 4, sets B and A with 3.0 m² | None inside 58 MW | | 399 m at 58 MW | 70 to 85 at 58 MW |
| Model 1, the book's design | The coil's 100 kV | 17.6 MW | 121 m | 337 |
| Model 1, set B | None inside 58 MW | | 399 m at 58 MW | 69 at 58 MW |

Below the limit every megawatt shortens the deployment, and each one buys less than the one before. What each megawatt costs is in Chapter 8: 6.9 m of panel width for each megawatt a site, and the lines that carry the power around the ring.

## Part C. The losses in the tape's copper and silver

### The tape

LOOKED UP in the tape folder, `D:\AST\ORE\Superconductors\Theva_data`: "ReBCO Wire Production at THEVA GSI workshop Smara Anis.pdf", slide 3, and "HITAT 2023 THEVA production.pdf", slide 4 ([N1], [N2]). THEVA's Pro-Line tape has a Hastelloy C276 substrate of 50 or 100 µm, about 3 µm of MgO, 3.5 µm of superconductor, about 1.5 µm of silver all round and 5 to 10 µm of copper all round, "total 70 µm" on the 50 µm substrate.

Taken: 50 µm of substrate, and 1.5 µm of silver and 10 µm of copper on each face. That is 80 µm, the tool's own tape thickness. The folder has no resistivity. Copper 0.156 × 10⁻⁸ ohm m and silver 0.226 × 10⁻⁸ ohm m at 70 K are the pure metals' [N4]; a plated copper is worse and would lose 16% less. The substrate is 1.24 × 10⁻⁶ ohm m [ASSUMED at 70 K, N6] and carries 0.3% of the loss. The copper carries 90%.

### 1. The losses at 362 Hz and at 44 Hz

Along each long run (SIM), whose days are within 1% of the least time, the loss in one LIM by FORMULA Z4 to Z6, in the field that each of the 330 tapes of the winding sees. The winding and its field are the tool's: one side of a coil alone, 165 turns flat and edge to edge.

| Coil | At the end | Hysteresis in a LIM (the tool) | Eddy, no shielding | Eddy, with shielding | Eddy, field along the face | A site, eddy with no shielding | A site's cold load at the end | Most eddy, no shielding | Most hysteresis |
|---|---|---|---|---|---|---|---|---|---|
| The book's coil, 100 m, by model 1 | 105 A, 44 Hz | 2,887 W | 68 W | 1.4 W | 0.000 W | 0.14 kW | 20.3 kW | 68 W on day 277 | 6,696 W |
| Set B, 12.5 m, by model 4 | 54 A, 362 Hz | 2,239 W | 1,374 W | 2.6 W | 0.009 W | 2.75 kW | 50.3 kW | 1,374 W on day 423 | 6,830 W |
| Set A, 12.5 m, by model 4 | 47 A, 361 Hz | 1,336 W | 1,050 W | 1.2 W | 0.007 W | 2.10 kW | 48.8 kW | 1,050 W on day 404 | 3,028 W |
| Set B, 12.5 m, by model 1 | 29 A, 354 Hz | 180 W | 370 W | 0.1 W | 0.002 W | 0.74 kW | 14.1 kW | 370 W on day 282 | 7,651 W |
| Round 56's set D, 5 m, 100 turns, LIM 500 m, by model 4 | 23 A, 892 Hz | 241 W | 1,945 W | 0.1 W | 0.013 W | 3.89 kW | 24.3 kW | 1,945 W on day 307 | 2,717 W |
| Table 9.1 with a 5 m pitch | 30 A, 898 Hz | 672 W | 3,141 W | 0.6 W | 0.021 W | 6.28 kW | 30.9 kW | 3,141 W on day 334 | 4,970 W |

- **"No shielding"** takes the field as going through the whole width of every tape (Z4). It is the high side.
- **"With shielding"** counts that the superconducting layer keeps the field out of the middle of the tape until the field is strong (Z5). At the end of set B's run the field through the tapes' faces is 5 mT on average and 16 mT at the edge of the winding, and the tape shields itself up to about 30 mT. So the copper sees almost no changing field. This leaves out the tape's own current.
- **The truth lies between the two,** and near the low one for a winding that lies as the tool takes it.
- **The loss is largest at the end of the deployment,** where the frequency is highest. The hysteresis is largest in the first days, where the current is highest.
- **The field along the face** gives thousandths of a watt.
- **The transport current's own loss in the copper** [M49, Eq. 45]: 3.5 W in a LIM at 362 Hz if every tape were at half its limit, which they are not at the end.
- **The two tapes of a turn ("coupling", Z7).** They lie face to face and are joined at the coil's ends. In the winding as the tool takes it, the field between them is zero by symmetry: no loop current and no loss. An outside field along the face would move current from one tape to the other without heat worth counting. That is question 2.
- **The inverter's harmonics (Z8).** The unshielded loss goes as the mean square of the voltage on the coil. A two-level inverter with no filter would double it at full voltage and make it 8 times at half voltage. A converter with 9 levels adds 2%. With the shielding counted the rule is another one: [M50] has up to 90% more for a third harmonic of 5%.

### 2. What it adds to the cold, and what it does to the days

Long runs (SIM), model 4, 12 MW. The unshielded loss is put into the run beside the hysteresis (Z2), so it is paid for by the cold plant from the same 12 MW. "× 4" is the bound of question 2: three coil sides lying exactly on each other. "× 10" is a margin for the harmonics of a plain inverter and for what is not known.

| Set | Copper's loss | Days | Least time | Copper's loss in a LIM at the end | Cold load: most, at the end | Compressors: most, at the end | Cold radiator | Thrust at the end |
|---|---|---|---|---|---|---|---|---|
| B | not counted (round 56) | 422.6 | 426.1 | 0.00 kW | 91.4 kW, 50.3 kW | 7.62 MW, 4.19 MW | 14.8 m | 329 N (34 kg) |
| B | unshielded | 427.9 | 431.5 | 1.33 kW | 91.4 kW, 52.1 kW | 7.62 MW, 4.34 MW | 14.8 m | 322 N (33 kg) |
| B | unshielded x 4 | 443.7 | 447.9 | 5.00 kW | 91.5 kW, 56.9 kW | 7.63 MW, 4.74 MW | 14.8 m | 301 N (31 kg) |
| B | unshielded x 10 | 475.6 | 480.7 | 11.12 kW | 91.6 kW, 65.0 kW | 7.63 MW, 5.42 MW | 14.8 m | 267 N (27 kg) |
| A | not counted (round 56) | 403.9 | 407.9 | 0.00 kW | 85.1 kW, 48.8 kW | 7.09 MW, 4.07 MW | 13.8 m | 336 N (34 kg) |
| A | unshielded | 407.7 | 411.8 | 1.03 kW | 85.1 kW, 50.2 kW | 7.09 MW, 4.18 MW | 13.8 m | 330 N (34 kg) |
| A | unshielded x 4 | 419.3 | 423.8 | 3.91 kW | 85.1 kW, 54.1 kW | 7.09 MW, 4.51 MW | 13.8 m | 314 N (32 kg) |
| A | unshielded x 10 | 442.5 | 447.9 | 8.90 kW | 85.1 kW, 60.9 kW | 7.09 MW, 5.08 MW | 13.8 m | 285 N (29 kg) |

- **With the high figure, set B takes 427.9 days in place of 422.6, and set A 407.7 in place of 403.9.** The cold load at the end rises by 2 kW and the compressors by 0.15 MW.
- **The largest cold load, the compressors' size and the cold radiator do not change.** They are set in the first days, when the plates are hottest and the frequency is low.
- **Four times the high figure costs 21 days (set B),** and ten times 53 days.
- With the shielding counted the loss is watts, and nothing changes.

### 3. What would bring it down, if it had to come down

FORMULA Z4, for set B at the end, unshielded, 1,374 W in a LIM as taken:

| Change | Loss in a LIM |
|---|---|
| 5 µm of copper on each face, the folder's thinnest | 753 W (55%) |
| No copper, silver only | 133 W (10%) |
| A layer of 2 × 10⁻⁸ ohm m in place of copper [ASSUMED] | 229 W (17%) |
| The tape cut along into 2, 4 or 10 strands that are kept apart | 25%, 6%, 1% |
| A 2 mm tape at the same current for each millimeter of winding | 44% |
| A 6 mm or 12 mm tape | 4 times, 16 times |
| The 10 outermost turns on each edge of the winding laid so that the field does not go through their faces | Those 20 turns of 165 make 53% of the loss |

Less copper also means less protection if a tape loses its superconductivity. That was not looked at.

### 4. A 5 m pitch

At 892 Hz, round 56's set D (100 turns, LIM 500 m) has 0.1 W to 1.9 kW in a LIM at the end, beside 0.24 kW of hysteresis, and 3.9 kW a site at the most on a cold load of 24 kW. Table 9.1 with only the pitch at 5 m has 0.6 W to 3.1 kW in a LIM. So at 5 m the high figure is no longer small beside the hysteresis, though it is still small beside the site's whole cold load.

## Book checks

Reported and not acted on.

| # | Where | The book | What this round found |
|---|---|---|---|
| 1 | Section 9.8, Table 9.4: days against the power | 536, 368, 339, 337 days at 8, 12, 16 and 20 or 24 MW | 536.4, 368.0, 338.7, 337.3. Agrees |
| 2 | Table 9.4: 100 kV from day 289, 167, 143 | | Day 289, 167, 143. Agrees |
| 3 | Section 9.8: "the site never draws more than 17.6 MW" | 17.6 MW | 17.6 MW. Agrees |
| 4 | Section 9.8: "about 42 days for each megawatt", "about 7" | | 42.1 and 7.3. Agrees |
| 5 | Table 9.4: panel width for 20 or 24 MW | 121 m | 121 m is the panel for the 17.6 MW that the site draws. A reader may take it as the panel for 24 MW, which is 165 m |
| 6 | Chapter 8: 83 m of panel for 12 MW; 400 m for "about 58 MW" | 83 m; 58.1 MW | 82.5 m and 58.2 MW by 291 W/m² and 500 m. Agrees |
| 7 | Section 9.8: "Power alone has a floor ... the coil sets it" | 337 days, the voltage | True for the 100 m coil by model 1. By model 1 with a 12.5 m coil there is no floor inside 58 MW. By model 4 with a 12.5 m coil the floor is 172 to 188 days at 28 MW, and the plates' 500 K sets it |
| 8 | Section 9.8: four LIMs shorten the deployment, 250 days at 16 MW, 182 at 24 MW | By model 1 | By model 4 with a 12.5 m coil, four LIMs take the same days as two at the same site power, and 13 to 15 days more at 12 MW |
| 9 | Section 9.6: peak thrust 1,230 N at one month | 1,230 N | The same in this round's run of the book's design. With a 12.5 m coil: 4,390 N on day 8 by model 1 with the book's slip rule, and 7,040 to 13,300 N on the first day by model 4 |
| 10 | Section 9.6: plates at 345 K on the first day, 262 K at the end | | 345 K and 261 K in this round's run |
| 11 | Sections 9.2 and 9.5: the plate is matched at about 37 m/s of slip | 37 m/s | By model 1 the match moves with the pole pitch: 38.5 m/s at 100 m, 10.3 m/s at 12.5 m (Z1) |
| 12 | Section 9.7: the 100 kV limit shapes the choice of 165 turns | | With a 12.5 m coil model 1 needs 27 kV at 12 MW. The best number of turns for a short coil by model 1 was not run |
| 13 | Chapter 14, Table 14.3: 0.75 m² of warm radiator carries the first-day peak with the wall at 335 K, 482 W/m | | For the book's design, yes. With a 12.5 m coil by model 4 the same radiators carry 2,000 W/m at 12 MW with the wall at 476 to 479 K, and they set the floor at 28 MW |
| 14 | Table 14.2: cold load 33.3 kW | 33.3 kW | 33.3 kW with the tool as it is |
| 15 | Section 9.9 and 9.7: hysteresis only, at 44 Hz | | At 44 Hz the copper's loss is 1.4 to 68 W in a LIM beside 2.9 to 6.7 kW of hysteresis: leaving it out is sound for the book's coil |

Round 56's book checks 1 to 16 still stand. Its check 9 ("the copper's losses are not counted") is answered by Part C.

## What was not run

- Four long runs with a held thrust at 36 and 48 MW, which the tool's own power check stopped (Part B3). Their quick runs and least times are given.
- A start of model 1's short coil at a low slip with the thrust held. The rule "best" was run unheld, and the book's rule was run as it is.
- The best number of turns for a short coil by model 1 (Section 9.7's question again).
- Model 1 and models 2 and 3 with the thrust held; the held runs are model 4's.
- Powers above 58 MW as runs. The floors with 3.0 m² of radiator, at about 77 MW, are FORMULA only.
- Four LIMs with more warm radiator, and six LIMs.
- The copper's loss with the tape's own current and the field together, and with the plate's field at the coils. Z5 has the field alone.
- The three coils' sides lying on each other, as a layout. Only the bound "twice the field" is given.
- The copper's loss in the runs at powers other than 12 MW.
- What less copper does to the tape's protection.
- Whether the casing, the bearing's coils and the radiators can live with a wall at 476 to 486 K for the whole deployment (round 56's open point, which more power makes worse).
- The cable's tension and the casing in the first days at 7,000 to 13,700 N a LIM (round 56's open point). This round gives only what a held thrust costs in days.
- The sites in step.
- Long runs of models 2 and 3 and of the pole pitch table (Parts A2 and A3). They are quick runs.
- Long runs of model 1 against the power at 8, 20, 36, 48 and 58 MW (Part B6; the long runs at 12, 16 and 24 MW agree with the quick ones within 0.1 days). The quick runs are given.

## Every assumed figure

| Figure | Value | What it does |
|---|---|---|
| Copper on the tape | 10 µm on each face, from the folder's "5 to 10 µm" | With 5 µm the high figure is 55% |
| Copper's and silver's resistivity at 70 K | The pure metals', 0.156 and 0.226 × 10⁻⁸ ohm m; the 60 K values are from memory of the CRC table [N4] | The high side. Plated copper (residual resistance ratio 50, assumed) gives 84% |
| Substrate's resistivity at 70 K | 1.24 × 10⁻⁶ ohm m | 0.3% of the loss |
| The winding's field | One side of a coil alone, as the tool's hysteresis | Question 2. Up to 4 times the high figure if three sides lie on each other |
| The whole turn sees the field of the coil's long side | As the tool's hysteresis | The spread ends see less |
| Joints of the two tapes of a turn | 10⁻⁷ ohm each | Only in Z7; the loop is inductive for any joint under a milliohm |
| "× 10" in Part C2 | A margin, not a figure | Shows how the days answer to the loss |
| Held thrust | The coil's current is cut at once to the current of the held thrust | No ramp, no controller of its own |
| Round 56's assumed figures | As listed there | All still in the runs: titanium aluminide at 75 × 10⁻⁸ ohm m, ends spread over a third of the pitch, the cable's 7.5 m² at 0.85 |

## Sources

`runs/round58_logs/lookup_round58.md`, [N1] to [N10], and round 56's `lookup_round56.md`.

- [N1], [N2] THEVA Dünnschichttechnik GmbH, two presentations of 2023 as they lie in `D:\AST\ORE\Superconductors\Theva_data`: "ReBCO Wire Production at THEVA" (GSI workshop) and "HITAT 2023 THEVA production".
- [N3] C. Senatore et al., Supercond. Sci. Technol. 37 (2024) 115013, Table 1, as it lies in the same folder.
- [N4] CRC Handbook of Chemistry and Physics, as tabulated on "Electrical resistivities of the elements (data page)".
- [N6] High Temp Metals, Hastelloy C276 technical data (search result only).
- [M49] F. Grilli, E. Pardo, A. Stenvall, D. N. Nguyen, W. Yuan, F. Gömöry, "Computation of Losses in HTS Under the Action of Varying Magnetic Fields and Currents", IEEE Trans. Appl. Supercond. 24(1), 8200433 (2014).
- [M50] G. Furman, M. Spektor, V. Meerovich, V. Sokolovsky, "Losses in coated conductors under non-sinusoidal currents and magnetic fields", arXiv:1005.4819 (2010).
- E. H. Brandt and M. Indenbom, "Type-II-superconductor strip with current in a perpendicular magnetic field", Phys. Rev. B 48, 12893 (1993), as `lim_hysteresis.py` cites it. Its field of a strip is the start of Z5. From memory; not opened in this round.
- The tape's critical current: A. Pantoja and N. Strickland (2024), figshare, doi 10.6084/m9.figshare.25893079.v2, "70K angle dependences.xlsx" in the same folder, through `lim_hysteresis.py`.
- The book: Chapter 8, Section 9.8 and Table 9.4, Chapter 14 ([N9], [N10]).

## Files

- **New tools:** `tools/round58_lim.py`, `tools/round58_parts.py`, `tools/round58_copper.py`, `tools/round58_report_tables.py`.
- **New documents:** `docs/round58_quick_results_2026-12.md`, `docs/round58_derivations_2026-12.md`, and this report.
- **New tables for model 4:** six in `data/lim_field_tables/` (Table 9.1's plate with pole pitches of 50, 25, 20, 10, 6.25 and 5 m, the ends spread), and their sources in `runs/round58_logs/tables/`. The table for 100 m was there from round 55. No table of round 55 or 56 was written.
- **Logs** in `runs/round58_logs/`: `partA_model1_short_coil.txt`, `partA_long.txt`, `partA3_pole_pitch.txt`, `partA4_model1_and_pitch.txt`, `partA6_model1_start.txt`, `partB1_power.txt`, `partB2_what_binds.txt`, `partB2x_floor.txt`, `partB3_held_thrust.txt`, `partB4_four_lims.txt`, `partB5_warm_radiators.txt`, `partB6_model1_power_quick.txt`, `partB6_long_check.txt`, `partC1_copper.txt`, `partC2_cold_and_days.txt`, the same with `_quick` for the quick runs, `report_tables.md`, `lookup_round58.md`, `check_tests_before.txt`, `check_tests_after.txt`, and a folder for each run in `sims/`.
- **Read and not written:** round 56's runs and tables in `runs/round56_logs/`.
- **Not changed:** `lim_config.py`, `lim_physics.py`, `lim_simulation.py`, `lim_hysteresis.py`, every default, round 56's and round 57's files, `lsm_config.py` and `lsm_simulation.py`. `tests/test_reference_values.py` gives 32 passed and 11 skipped before and after. The book's design by model 1 gives 368.0 days and 401 N.
- Nothing was committed. Nothing in `D:\AST\ORE\V1` was created or changed.
