# Round 56: the ring's LIMs: what would make the deployment work by thrust model 4

Report for Paul, 18 December 2026. Brief: `Claude_Code_instructions_round56_ring_lim_what_makes_model4_work_2026-12-18.md`. Formulas: `docs/round56_derivations_2026-12.md` (Y1 to Y10). Logs: `runs/round56_logs/`. Scope: only the LIMs in the casing that drive the cable, and the deployment. This is a search. The book's design is not changed by it.

## The plain answer

**The book has 368 days and 401 N for a LIM at the end, by model 1. That stands as model 1's result.** Nothing in model 1 changed, and the book's design run by model 1 still gives 368.0 days.

**Yes: by model 4 there is a set that deploys the ring in about a year, with each site on its own.** One item on your list does it: the length of the coils, which is the pole pitch. The book has 100 m. With 12.5 m the ring deploys in 404 to 423 days, and shorter coils do better still.

| Set, by model 4, each site on its own, 12 MW, 100 kV, 70 K, the book's tape | Deployment | Thrust of a LIM at the end |
|---|---|---|
| The book's design as it is (round 55) | Never | |
| Round 55's leading case: plate 2.2 m, pole pitch 100 m | 2,184 days | 57 N |
| **B. Table 9.1 with only the pole pitch changed to 12.5 m** (plate 1.2 m, ends spread) | **423 days** | 329 N (34 kg) |
| **A. Round 55's leading case with only the pole pitch changed to 12.5 m** (plate 2.2 m) | **404 days** | 336 N (34 kg) |
| C. The same with the LIM 500 m long, no gaps | 360 days | 395 N (40 kg) |
| D. The best of a grid of 378 sets: pitch 5 m, LIM 500 m, 100 turns, plate 2.7 m by 100 mm | 308 days | 464 N (47 kg) |
| E. The best found with the coils and the plate's size open: pitch 5 m, LIM 500 m, 50 turns, plate 3.8 m by 100 mm | 301 days | 472 N (48 kg) |

SIM, long runs at the tool's full time step. The heat that leaks into the bearing's cold coils follows the cable's temperature in all of them.

- **How many sets work.** In the grid of 378 sets, 206 have a least time under 400 days and 332 under 730 days. Every one of the 206 has a pole pitch of 20 m or less. They are all listed in `partC1_grid.txt`.
- **Nothing else on your list does it alone.** With the 100 m pitch, no width, thickness, metal, number of turns, tape, temperature, voltage or power brings the deployment under 1,800 days.
- **Spread ends are still needed,** but with short coils they cost little: 4 m of ring at a 12.5 m pitch, where the 100 m coils needed 33 m.
- **Being in step no longer decides it.** In round 55 it was the difference between six years and two. For set A it is 404 days on its own and 338 days in step, and over the leading sets being in step saves 3 to 18%.
- **What now limits the deployment is the site's 12 MW,** from the first day to the last. The voltage limit is never reached. The coil's current is at its limit for hours at the most. The slip limit is reached only late in the 12.5 m sets, where a higher one would gain 2%. That is why colder coils, more turns and more voltage buy nothing.

**What the short coils cost.**

- **The frequency.** At the end of the deployment the coils run at 362 Hz with a 12.5 m pitch and at about 890 Hz with 5 m. The book has 44 Hz. The tool counts only the tape's hysteresis. The losses in the tape's copper grow with the square of the frequency and are not in it. This is the largest open point.
- **More coils.** A 300 m LIM has 72 coils of 12.5 m in place of 9 coils of 100 m. A 500 m LIM at 5 m has 300.
- **Hotter plates all year.** In set B the plates are at 482 K and the casing wall at 468 K for the whole deployment. The book has 345 K and 335 K, on the first day only. Sets D and E run at about 370 to 380 K.
- **A larger cold plant.** Hot plates leak into the bearing's cold coils: 64 to 86 kW of cold load a site in sets A and B, against the book's 33 kW. Sets D and E have 43 kW.
- **More thrust at the start than anything on the ring has been sized for:** 6,200 to 8,900 N from each LIM on the first day, where the book has 1,230 N at the most.
- **Less voltage.** The coils need 4 to 53 kV in place of 100 kV.

**How sure this is.** A finer cut of the plate changes the thrust and the heat by 0.3% or less. Rows of sites with random phases agree with the tables. But no LIM of this kind has been measured: flat coils with no iron, over a plate much narrower than the poles are long. Round 49's bench test would still tell the two models apart for these sets.

### Questions for Paul

1. **The ring's LIM coils, losses at several hundred hertz.** The tool counts only the hysteresis of the tape. At 362 to 890 Hz the losses in the tape's copper and silver are no longer small, and they add to the cold load. Either I work them out for the leading sets in the next round, from the tape's layers and the field at each tape, or the short pole pitch stays marked as "cold load only partly counted". Which do you want?
2. **The ring's LIM deployment tool, its slip rule.** Round 55's rule "best" picks the slip that gives the most thrust for each ampere. Once the site's power is the limit, a lower slip gives more thrust. In this round the runs were given the better slip from outside, and the tool's files were not changed. Either the better rule goes into `lim_simulation.py` as a fourth rule beside the three it has, with the default unchanged, or it stays outside. With the tool's own rule the sets take up to 8 days longer. Which do you want?
3. **The ring's LIM coils, the width in Table 9.1.** Round 55 asked whether "Coil width 2 m" is the coil's outer edge or its middle turn. This round took the outer edge for the leading case, as the brief did, and the middle turn for set B, as the tool counts its tape. With a short pole pitch the answer moves the time by 6 days either way (420 against 426 days by the least time for the 1.2 m plate). Do you want to rule on it, or leave it open?

## How the figures are marked

- **SIM** is a run of `lim_simulation.py`. Quick runs have steps of 10 s on the first day and 100 s after it. Long runs have 1 s and 10 s. In this round the two agree within half a day.
- **FORMULA** is worked out in the derivations file. The thrust tables of model 4 and the "least time" are FORMULA.
- **LOOKED UP** has its source in `runs/round56_logs/lookup_round56.md`, entries [M1] to [M67]. Each entry there says whether the page was opened.
- **ASSUMED** is a figure I had to choose. They are listed near the end.

"Least time" is the shortest deployment that any controller could get inside all the limits (Y1). Kilograms beside a force are the mass it would hold up at sea level. A time in which a current dies is also given as its halving time.

## Part A. What holds model 4 back, as a budget

Round 55's leading case: plate 2.2 m, the coil's outer edge at 2 m, 165 turns, pole pitch 100 m, LIM 300 m, the ends spread over 33 m, each site on its own.

### 1. Which limit binds at each speed

At each speed the slip and the current are the ones that give the most thrust inside all the limits. FORMULA. The percentages are the share of each limit that is used.

| Past the casing | Thrust of a LIM | Slip, of 200 m/s | Current, of 183 A | Voltage, of 100 kV | Site, of 12 MW | Heat in a plate, of 508 kW | Share of the settled push | What binds |
|---|---|---|---|---|---|---|---|---|
| 1 m/s | 1,479 N (151 kg) | 200, 100% | 183 A, 100% | 4 kV, 4% | 7.3 MW, 60% | 376 kW, 74% | 1.00 | Tape, slip |
| 10 m/s | 1,472 N (150 kg) | 200, 100% | 183 A, 100% | 4 kV, 4% | 7.4 MW, 62% | 381 kW, 75% | 1.00 | Tape, slip |
| 100 m/s | 1,454 N (148 kg) | 200, 100% | 183 A, 100% | 6 kV, 6% | 8.6 MW, 72% | 439 kW, 86% | 0.98 | Tape, slip |
| 300 m/s | 1,318 N (134 kg) | 200, 100% | 174 A, 95% | 9 kV, 9% | 10.4 MW, 86% | 508 kW, 100% | 0.93 | Heat, slip |
| 1,000 m/s | 734 N (75 kg) | 200, 100% | 137 A, 75% | 18 kV, 18% | 11.2 MW, 93% | 508 kW, 100% | 0.78 | Heat, slip |
| 2,000 m/s | 385 N (39 kg) | 200, 100% | 115 A, 63% | 27 kV, 27% | 11.3 MW, 94% | 508 kW, 100% | 0.61 | Heat, slip |
| 3,000 m/s | 238 N (24 kg) | 200, 100% | 103 A, 56% | 35 kV, 35% | 11.1 MW, 93% | 508 kW, 100% | 0.49 | Heat, slip |
| 5,000 m/s | 124 N (13 kg) | 200, 100% | 91 A, 49% | 51 kV, 51% | 10.9 MW, 91% | 508 kW, 100% | 0.34 | Heat, slip |
| 7,000 m/s | 80 N (8 kg) | 200, 100% | 83 A, 46% | 65 kV, 64% | 10.8 MW, 90% | 508 kW, 100% | 0.27 | Heat, slip |
| 8,847 m/s | 59 N (6 kg) | 200, 100% | 79 A, 43% | 77 kV, 77% | 10.7 MW, 89% | 508 kW, 100% | 0.22 | Heat, slip |

The least time is 2,118 days. Half of it is spent above 6,400 m/s.

**In plain words:**

- **The plate's heat is the limit for the whole deployment.** From 300 m/s on, every plate has its 508 kW, and the current is cut back to hold it there. The thrust then falls with the speed, from 1,300 N to 59 N.
- **The slip limit binds as well, all the time.** The plate would do better above 200 m/s.
- **The tape's current binds only below 300 m/s,** which is the first few days.
- **The voltage never binds.** It reaches 77 kV at the end.
- **The site's power is nearly used up, but not by thrust.** At the end the site draws 10.7 MW: 1.0 MW of it is thrust, 1.0 MW is heat in the plates, and 7.4 MW is the cold plant, because plates at 500 K leak 77 kW into the bearing's cold coils. With the tool as it is (a leak of 10 kW at every temperature) the site would draw 4.4 MW and the time would be the same 2,118 days.
- **The share of the settled push** falls to 0.22 at the end. A piece of plate is under the LIM for 34 thousandths of a second, and the plate's currents need 82 thousandths to build up (they halve every 57).

**Where the push and the heat come from at the end** (8,847 m/s, 200 m/s of slip, 104.8 A, FORMULA). The field of a LIM alone is made of waves of many lengths around the main one. The waves a little longer than the main wave run faster than the plate and push it: 257 N and 541 kW of heat. The waves a little shorter run slower than the plate and hold it back: 159 N of drag and 142 kW. The rest is 124 kW of heat for no push. What is left is 93 N for 808 kW. With poles of 100 m the plate cannot tell the main wave from its neighbors, because they pass it at nearly the same speed.

### 2. What each limit is worth, and which items can move it

The least time with one limit taken away (FORMULA):

| Limits | Least time | What then binds |
|---|---|---|
| All as they are | 2,118 days | Heat |
| No limit on the plate's heat | 1,893 days | Power |
| No limit on the site's power | 2,118 days | Heat |
| No limit on the voltage | 2,118 days | Heat |
| Slip to 1,000 m/s | 1,316 days | Heat |
| No heat and no power limit | 832 days | Voltage |
| No heat, power or voltage limit, slip to 1,000 m/s | 242 days | Tape |

So at the 100 m pitch no single limit is the whole story. Three have to go together before the time comes near a year, and the LIM then leaves 3,400 kW in each plate.

Which items on your list can move each limit (FORMULA, from the tables of Part B):

| Limit | Items that move it | Items that do not |
|---|---|---|
| **Heat in the plate for each newton** (what binds) | The pole pitch, by far. The LIM's length. The spread of the ends. A little: the plate's width and thickness | Turns, tape, coil temperature, voltage, power |
| **How much heat the plate may take** | The plate's temperature limit and the warm radiators outside the casing. The metal, if it can run hotter than 500 K | The plate's own surface: the wall is only 14 K cooler than the plate |
| **The slip limit** | The slip limit itself. The pole pitch, which brings the best slip down from 390 m/s to 49 m/s at 12.5 m | |
| **The share of the settled push** | The LIM's length. The plate's time: thickness, resistivity, width, slits | The pole pitch does not change the share. It changes the settled push itself, by 8 to 20 times |
| **The tape's current** (binds for days only) | Turns, tape width, layers, coil temperature | |
| **The voltage** (never binds) | Turns, by their square. Not the pole pitch: a coil half as long runs at twice the frequency | |
| **The site's power** | The power. What eats it: the cold plant, through the plates' temperature | |

## Part B. One item at a time

Each table starts from the same leading case and changes one item. The four speed columns give the thrust and the plate's heat of one LIM with the coil at its limits (the tape's current or the voltage) at the best slip, the plate at 250 K, before any limit on heat or power. FORMULA, as round 55's tables. "Least time" is with all limits. A quick run (SIM) was made where the least time is under two years. Tape is for one LIM. "Plates, all hardware" is on each meter of cable, and the book's rule is 10,686 kg. Cold load, compressors and power are the most that a site reaches on the least-time path.

### 1. The coil's width

| Value | 1 m/s | 100 m/s | 1,000 m/s | 8,847 m/s | Least time, days | Quick run, days | Tape in a LIM | Plates, all hardware, kg/m | Cold load, compressors | Site power |
|---|---|---|---|---|---|---|---|---|---|---|
| outer edge 0.5 m, plate 0.7 m, 61 turns | 8 N, 2 kW | 8 N, 3 kW | 9 N, 12 kW | 10 N, 86 kW | 27,563 |  | 471 kg | 1,092, 9,906 | 38 kW, 3.2 MW | 4.0 MW |
| outer edge 1.0 m, plate 1.2 m, 123 turns | 173 N, 45 kW | 169 N, 57 kW | 187 N, 166 kW | 86 N, 713 kW | 2,602 |  | 954 kg | 1,872, 10,686 | 102 kW, 8.5 MW | 12.0 MW |
| outer edge 1.5 m, plate 1.7 m | 817 N, 211 kW | 812 N, 253 kW | 766 N, 551 kW | 67 N, 568 kW | 2,140 |  | 1,286 kg | 2,652, 11,466 | 92 kW, 7.7 MW | 11.3 MW |
| outer edge 2.0 m, plate 2.2 m | 1,718 N, 436 kW | 1,715 N, 503 kW | 1,401 N, 881 kW | 87 N, 759 kW | 2,118 |  | 1,293 kg | 3,432, 12,246 | 90 kW, 7.5 MW | 11.3 MW |
| outer edge 2.5 m, plate 2.7 m | 2,519 N, 635 kW | 2,515 N, 713 kW | 1,864 N, 1,085 kW | 95 N, 837 kW | 2,092 |  | 1,299 kg | 4,212, 13,026 | 89 kW, 7.4 MW | 11.4 MW |
| outer edge 3.0 m, plate 3.2 m | 3,144 N, 790 kW | 3,136 N, 870 kW | 2,181 N, 1,209 kW | 98 N, 878 kW | 2,077 |  | 1,305 kg | 4,992, 13,806 | 89 kW, 7.4 MW | 11.4 MW |

- **A coil of 165 turns cannot be narrower than 1.34 m.** The turns lie side by side in a band 0.67 m wide, and a coil has two sides. At 0.5 and 1.0 m the most turns that fit were taken.
- **Wider is better at low speed and makes no difference to the time.** A 3 m coil pushes 3,144 N at walking pace against 1,718 N, and 98 N against 87 N at the end. The least time moves from 2,118 to 2,077 days, for 1,560 kg more on each meter of cable.

### 2. The coil's length, which is the pole pitch

| Value | 1 m/s | 100 m/s | 1,000 m/s | 8,847 m/s | Least time, days | Quick run, days | Tape in a LIM | Plates, all hardware, kg/m | Cold load, compressors | Site power |
|---|---|---|---|---|---|---|---|---|---|---|
| pitch 12.5 m, LIM 300 m (24 pitches) | 20,353 N, 1,042 kW | 20,257 N, 1,082 kW | 16,343 N, 1,497 kW | 1,438 N, 977 kW | 408 | 404 | 1,470 kg | 3,432, 12,246 | 91 kW, 7.6 MW | 12.0 MW |
| pitch 25 m, LIM 300 m (12 pitches) | 9,618 N, 1,020 kW | 9,600 N, 1,059 kW | 7,927 N, 1,448 kW | 443 N, 860 kW | 609 | 602 | 1,369 kg | 3,432, 12,246 | 90 kW, 7.5 MW | 12.0 MW |
| pitch 50 m, LIM 300 m (6 pitches) | 4,536 N, 1,027 kW | 4,529 N, 1,069 kW | 3,783 N, 1,200 kW | 168 N, 807 kW | 1,106 |  | 1,318 kg | 3,432, 12,246 | 91 kW, 7.6 MW | 12.0 MW |
| pitch 100 m, LIM 300 m (3 pitches) | 1,718 N, 436 kW | 1,715 N, 503 kW | 1,401 N, 881 kW | 87 N, 759 kW | 2,118 |  | 1,293 kg | 3,432, 12,246 | 90 kW, 7.5 MW | 11.3 MW |
| pitch 200 m, LIM 300 m (1.5 pitches) | 414 N, 131 kW | 415 N, 180 kW | 464 N, 669 kW | 52 N, 670 kW | 3,533 |  | 1,280 kg | 3,432, 12,246 | 89 kW, 7.4 MW | 10.2 MW |
| pitch 12.5 m, LIM 37.5 m (3 pitches) | 2,155 N, 134 kW | 1,990 N, 160 kW | 722 N, 369 kW | 34 N, 314 kW | 2,525 |  | 184 kg | 3,432, 12,246 | 94 kW, 7.9 MW | 11.7 MW |
| pitch 25 m, LIM 75 m (3 pitches) | 2,088 N, 262 kW | 2,049 N, 296 kW | 1,008 N, 507 kW | 46 N, 417 kW | 2,235 |  | 342 kg | 3,432, 12,246 | 90 kW, 7.5 MW | 11.7 MW |
| pitch 50 m, LIM 150 m (3 pitches) | 2,061 N, 523 kW | 2,051 N, 562 kW | 1,326 N, 708 kW | 63 N, 558 kW | 2,143 |  | 659 kg | 3,432, 12,246 | 89 kW, 7.4 MW | 11.4 MW |
| pitch 200 m, LIM 500 m (2.5 pitches) | 829 N, 215 kW | 822 N, 266 kW | 873 N, 780 kW | 100 N, 909 kW | 2,400 |  | 2,133 kg | 3,432, 12,246 | 93 kW, 7.8 MW | 11.0 MW |

The supply that follows, at 8,847 m/s and 200 m/s of slip (FORMULA):

| Pole pitch | Supply frequency | Coils in a 300 m LIM | Voltage at the end on the least-time path | Most hysteresis in a LIM |
|---|---|---|---|---|
| 12.5 m | 362 Hz | 72 | 46 kV | 3.9 kW |
| 25 m | 181 Hz | 36 | 64 kV | 2.7 kW |
| 50 m | 90 Hz | 18 | 74 kV | 2.0 kW |
| 100 m | 45 Hz | 9 | 77 kV | 1.2 kW |
| 200 m | 23 Hz | 4.5 | 81 kV | 1.0 kW |

- **This is the item that works.** At 12.5 m a LIM pushes 20,353 N at walking pace and 1,438 N at the end with the coil at its limits, against 1,718 N and 87 N. The quick runs take 404 days at 12.5 m and 602 days at 25 m.
- **Why.** The plate's currents die in 82 thousandths of a second whatever the pitch. A plate answers best when the wave slips over it once in about that time. With 100 m poles that needs 390 m/s of slip, which is not allowed, and it costs 390 W of heat for each newton. With 12.5 m poles it needs 49 m/s (Y2).
- **The voltage does not depend on the pitch** at the same current. A coil half as long has half the inductance and runs at twice the frequency. Because the short coils need less current, they need less voltage.
- **The LIM has to stay long.** With three pole pitches the LIM is only 37.5 to 150 m long, and the time is 2,100 to 2,500 days.
- **A LIM of 300 m at a 200 m pitch is 1.5 pitches,** which is four whole coils and one with half the turns. Three pitches of 200 m are 600 m and do not fit in 500 m, so 500 m is given.

### 3. The design of the coil's ends

| Value | 1 m/s | 100 m/s | 1,000 m/s | 8,847 m/s | Least time, days | Quick run, days | Tape in a LIM | Plates, all hardware, kg/m | Cold load, compressors | Site power |
|---|---|---|---|---|---|---|---|---|---|---|
| flat (all turns cross side by side) | 1,473 N, 501 kW | 116 N, 708 kW | 865 N, 1,509 kW | 12 N, 1,395 kW | Never (stuck at 8 m/s) |  | 1,293 kg | 3,432, 12,246 | 88 kW, 7.4 MW | 9.9 MW |
| spread over 10 m | 1,703 N, 481 kW | 1,259 N, 592 kW | 1,273 N, 1,102 kW | 59 N, 994 kW | 3,783 |  | 1,293 kg | 3,432, 12,246 | 89 kW, 7.4 MW | 10.6 MW |
| spread over 20 m | 1,713 N, 461 kW | 1,609 N, 545 kW | 1,379 N, 972 kW | 76 N, 856 kW | 2,662 |  | 1,293 kg | 3,432, 12,246 | 89 kW, 7.4 MW | 11.0 MW |
| spread over 33 m | 1,718 N, 436 kW | 1,715 N, 503 kW | 1,401 N, 881 kW | 87 N, 759 kW | 2,118 |  | 1,293 kg | 3,432, 12,246 | 90 kW, 7.5 MW | 11.3 MW |
| spread over 50 m | 1,566 N, 401 kW | 1,568 N, 465 kW | 1,320 N, 829 kW | 92 N, 700 kW | 1,892 |  | 1,293 kg | 3,432, 12,246 | 90 kW, 7.5 MW | 11.4 MW |
| spread over 66 m | 1,363 N, 360 kW | 1,375 N, 424 kW | 1,203 N, 776 kW | 94 N, 643 kW | 1,742 |  | 1,293 kg | 3,432, 12,246 | 90 kW, 7.5 MW | 11.4 MW |
| spread over 90 m | 1,041 N, 291 kW | 1,061 N, 352 kW | 986 N, 679 kW | 92 N, 549 kW | 1,581 |  | 1,293 kg | 3,432, 12,246 | 91 kW, 7.6 MW | 11.6 MW |
| flat, turned down 0.2 m | 1,579 N, 498 kW | 443 N, 675 kW | 983 N, 1,390 kW | 25 N, 1,280 kW | Never (stuck at 19 m/s) |  | 1,293 kg | 3,432, 12,246 | 88 kW, 7.4 MW | 10.0 MW |
| flat, turned down 0.5 m | 1,629 N, 496 kW | 622 N, 657 kW | 1,046 N, 1,326 kW | 32 N, 1,220 kW | 7,616 |  | 1,293 kg | 3,432, 12,246 | 88 kW, 7.4 MW | 10.1 MW |
| flat, turned down 1.0 m | 1,653 N, 494 kW | 734 N, 646 kW | 1,082 N, 1,289 kW | 36 N, 1,184 kW | 6,729 |  | 1,293 kg | 3,432, 12,246 | 88 kW, 7.4 MW | 10.2 MW |
| spread 33 m, turned down 0.2 m | 1,718 N, 436 kW | 1,715 N, 503 kW | 1,401 N, 881 kW | 87 N, 758 kW | 2,116 |  | 1,293 kg | 3,432, 12,246 | 90 kW, 7.5 MW | 11.3 MW |
| spread 33 m, turned down 0.5 m | 1,717 N, 436 kW | 1,715 N, 503 kW | 1,401 N, 881 kW | 87 N, 758 kW | 2,115 |  | 1,293 kg | 3,432, 12,246 | 90 kW, 7.5 MW | 11.3 MW |
| spread 33 m, turned down 1.0 m | 1,717 N, 436 kW | 1,714 N, 502 kW | 1,400 N, 880 kW | 87 N, 758 kW | 2,113 |  | 1,293 kg | 3,432, 12,246 | 90 kW, 7.5 MW | 11.3 MW |
| spread 33 m, end coils with half the turns | 1,489 N, 371 kW | 1,495 N, 425 kW | 1,191 N, 756 kW | 76 N, 640 kW | 2,084 |  | 1,293 kg | 3,432, 12,246 | 90 kW, 7.5 MW | 11.3 MW |
| spread 33 m, end coils 1/3 and 2/3 | 1,235 N, 305 kW | 1,245 N, 347 kW | 972 N, 628 kW | 64 N, 524 kW | 2,069 |  | 1,293 kg | 3,432, 12,246 | 91 kW, 7.6 MW | 11.4 MW |
| flat, end coils 1/3 and 2/3 | 1,070 N, 348 kW | 169 N, 484 kW | 600 N, 1,050 kW | 13 N, 953 kW | Never (stuck at 10 m/s) |  | 1,293 kg | 3,432, 12,246 | 89 kW, 7.4 MW | 9.9 MW |
| spread 33 m, coils 5/6 of a pitch long | 1,650 N, 396 kW | 1,622 N, 444 kW | 1,178 N, 742 kW | 45 N, 673 kW | 3,256 |  | 1,293 kg | 3,432, 12,246 | 90 kW, 7.5 MW | 11.3 MW |
| spread 33 m, coils 2/3 of a pitch long | 1,380 N, 320 kW | 1,348 N, 351 kW | 871 N, 563 kW | 13 N, 535 kW | 6,796 |  | 1,293 kg | 3,432, 12,246 | 92 kW, 7.6 MW | 11.3 MW |
| flat, coils 5/6 of a pitch long | 1,570 N, 431 kW | 891 N, 546 kW | 908 N, 1,044 kW | 2 N, 981 kW | 34,548 |  | 1,293 kg | 3,432, 12,246 | 89 kW, 7.4 MW | 10.3 MW |
| spread 33 m, 5/6, graded, down 0.5 m | 1,185 N, 275 kW | 1,174 N, 304 kW | 786 N, 526 kW | 32 N, 465 kW | 3,316 |  | 1,293 kg | 3,432, 12,246 | 92 kW, 7.7 MW | 11.4 MW |

- **Flat ends still do not work.** The cable stops at 8 m/s.
- **Turned-down ends do not replace spread ends.** With the ends bent 0.2 m away from the plate the cable stops at 19 m/s. With 0.5 and 1.0 m it gets through, in 7,600 and 6,700 days. Bending the crossings away takes away their own field, but the two sides of every turn still end at the same place.
- **Turned down and spread together:** the turning down adds nothing (2,113 to 2,116 days against 2,118).
- **A longer spread is better at the 100 m pitch:** 1,892 days at 50 m, 1,742 at 66 m and 1,581 at 90 m. The coils then overlap their neighbors for most of their length.
- **Fewer turns in the end coils** (half, or one third and two thirds): 2,084 and 2,069 days. A small gain.
- **Short coils of 5/6 or 2/3 of a pitch in two layers:** worse, 3,256 and 6,796 days. With only three poles there is no long row of poles for a short-pitched winding to clean up.
- **Tried, because a motor builder would:** fewer turns in the end coils, which is the same for the field as a graded current; short-pitched coils; turned-down ends. **Left out:** a compensating winding ahead of the LIM (Yamamura [M56]), wider end coils that set the end effect off early (a Bombardier patent [M58]), and a second wavelength before the exit (Kuznetsov [M59]). Each needs coils of another design, and the short pole pitch already does what they are for. No source was found for short-pitched windings as a cure for the ends [M61].

### 4. The plate's width for the leading coil

| Value | 1 m/s | 100 m/s | 1,000 m/s | 8,847 m/s | Least time, days | Quick run, days | Tape in a LIM | Plates, all hardware, kg/m | Cold load, compressors | Site power |
|---|---|---|---|---|---|---|---|---|---|---|
| plate 1.00 m (0.5 of the coil) | 401 N, 100 kW | 391 N, 122 kW | 417 N, 389 kW | 65 N, 649 kW | 2,710 |  | 1,293 kg | 1,560, 10,374 | 94 kW, 7.9 MW | 11.1 MW |
| plate 1.50 m (0.75 of the coil) | 1,022 N, 258 kW | 1,012 N, 308 kW | 969 N, 731 kW | 94 N, 846 kW | 2,319 |  | 1,293 kg | 2,340, 11,154 | 91 kW, 7.6 MW | 11.0 MW |
| plate 2.00 m (the coil's outer edge) | 1,576 N, 400 kW | 1,572 N, 466 kW | 1,340 N, 878 kW | 92 N, 798 kW | 2,138 |  | 1,293 kg | 3,120, 11,934 | 90 kW, 7.5 MW | 11.2 MW |
| plate 2.20 m (100 mm more each side, the rule) | 1,718 N, 436 kW | 1,715 N, 503 kW | 1,401 N, 881 kW | 87 N, 759 kW | 2,118 |  | 1,293 kg | 3,432, 12,246 | 90 kW, 7.5 MW | 11.3 MW |
| plate 2.40 m (200 mm more) | 1,814 N, 461 kW | 1,812 N, 526 kW | 1,426 N, 870 kW | 82 N, 727 kW | 2,117 |  | 1,293 kg | 3,744, 12,558 | 90 kW, 7.5 MW | 11.3 MW |
| plate 2.80 m (400 mm more) | 1,907 N, 484 kW | 1,902 N, 545 kW | 1,417 N, 834 kW | 76 N, 692 kW | 2,143 |  | 1,293 kg | 4,368, 13,182 | 90 kW, 7.5 MW | 11.4 MW |

- **Your rule holds.** 100 mm more on each side (2.2 m) gives 2,118 days, 200 mm gives 2,117 and 400 mm gives 2,143. A plate as wide as the coil's outer edge gives 2,138.
- **A plate narrower than the coil is worse:** 2,319 days at three quarters of the coil's width and 2,710 at half.

### 5. The plate's thickness

| Value | 1 m/s | 100 m/s | 1,000 m/s | 8,847 m/s | Least time, days | Quick run, days | Tape in a LIM | Plates, all hardware, kg/m | Cold load, compressors | Site power |
|---|---|---|---|---|---|---|---|---|---|---|
| 25 mm | 360 N, 92 kW | 341 N, 117 kW | 371 N, 615 kW | 194 N, 1,804 kW | 3,344 |  | 1,293 kg | 429, 9,243 | 92 kW, 7.7 MW | 10.3 MW |
| 50 mm | 681 N, 173 kW | 655 N, 218 kW | 760 N, 846 kW | 180 N, 1,434 kW | 2,413 |  | 1,293 kg | 858, 9,672 | 91 kW, 7.6 MW | 10.6 MW |
| 100 mm | 1,190 N, 303 kW | 1,171 N, 368 kW | 1,218 N, 962 kW | 127 N, 997 kW | 2,080 |  | 1,293 kg | 1,716, 10,530 | 90 kW, 7.5 MW | 10.9 MW |
| 200 mm | 1,718 N, 436 kW | 1,715 N, 503 kW | 1,401 N, 881 kW | 87 N, 759 kW | 2,118 |  | 1,293 kg | 3,432, 12,246 | 90 kW, 7.5 MW | 11.3 MW |
| 300 mm | 1,836 N, 466 kW | 1,833 N, 518 kW | 1,315 N, 779 kW | 78 N, 725 kW | 2,226 |  | 1,293 kg | 5,148, 13,962 | 90 kW, 7.5 MW | 11.4 MW |

- **100 mm is as good as 200 mm** (2,080 against 2,118 days) and halves the plates' mass. The hardware is then 10,530 kg, under the ruled 10,686.
- **Thin plates lose at low speed and gain at the end.** At 25 mm a LIM gives 360 N at walking pace and 194 N at the end, with 1,804 kW of heat.

### 6. The plate's material and construction

| Value | 1 m/s | 100 m/s | 1,000 m/s | 8,847 m/s | Least time, days | Quick run, days | Tape in a LIM | Plates, all hardware, kg/m | Cold load, compressors | Site power |
|---|---|---|---|---|---|---|---|---|---|---|
| 2 x 10^-8 ohm m | 2,056 N, 27 kW | 1,110 N, 57 kW | 376 N, 182 kW | 53 N, 147 kW | 2,098 |  | 1,293 kg | 3,432, 12,246 | 86 kW, 7.2 MW | 10.8 MW |
| 5 x 10^-8 ohm m | 2,056 N, 64 kW | 1,654 N, 99 kW | 529 N, 270 kW | 58 N, 229 kW | 1,866 |  | 1,293 kg | 3,432, 12,246 | 98 kW, 8.2 MW | 12.0 MW |
| 10 x 10^-8 ohm m | 2,057 N, 128 kW | 1,929 N, 173 kW | 725 N, 364 kW | 62 N, 314 kW | 1,915 |  | 1,293 kg | 3,432, 12,246 | 98 kW, 8.2 MW | 12.0 MW |
| 20 x 10^-8 ohm m | 2,059 N, 258 kW | 2,027 N, 294 kW | 1,031 N, 514 kW | 60 N, 427 kW | 2,165 |  | 1,293 kg | 3,432, 12,246 | 94 kW, 7.8 MW | 12.0 MW |
| 40 x 10^-8 ohm m | 2,057 N, 521 kW | 2,051 N, 563 kW | 1,346 N, 723 kW | 61 N, 575 kW | 2,139 |  | 1,293 kg | 3,432, 12,246 | 91 kW, 7.6 MW | 11.6 MW |
| 75 x 10^-8 ohm m | 1,718 N, 436 kW | 1,715 N, 503 kW | 1,401 N, 881 kW | 87 N, 759 kW | 2,118 |  | 1,293 kg | 3,432, 12,246 | 90 kW, 7.5 MW | 11.3 MW |
| 120 x 10^-8 ohm m | 1,248 N, 317 kW | 1,235 N, 382 kW | 1,213 N, 906 kW | 111 N, 953 kW | 2,168 |  | 1,293 kg | 3,432, 12,246 | 90 kW, 7.5 MW | 11.0 MW |
| 200 x 10^-8 ohm m | 802 N, 204 kW | 781 N, 253 kW | 876 N, 829 kW | 141 N, 1,209 kW | 2,342 |  | 1,293 kg | 3,432, 12,246 | 91 kW, 7.5 MW | 10.7 MW |
| titanium aluminide (th, limit 500 K | 1,718 N, 436 kW | 1,715 N, 503 kW | 1,401 N, 881 kW | 87 N, 759 kW | 2,118 |  | 1,293 kg | 3,432, 12,246 | 90 kW, 7.5 MW | 11.3 MW |
| aluminum alloy 6061-T6, limit 420 K | 2,052 N, 45 kW | 1,484 N, 85 kW | 467 N, 237 kW | 57 N, 198 kW | 2,785 |  | 1,293 kg | 2,376, 11,190 | 54 kW, 4.5 MW | 6.8 MW |
| copper, limit 470 K | 2,058 N, 19 kW | 944 N, 49 kW | 330 N, 158 kW | 52 N, 126 kW | 2,064 |  | 1,293 kg | 7,867, 16,682 | 90 kW, 7.5 MW | 11.3 MW |
| titanium alloy Ti-6Al-, limit 620 K | 902 N, 229 kW | 882 N, 283 kW | 966 N, 857 kW | 134 N, 1,142 kW | 1,955 |  | 1,293 kg | 3,890, 12,704 | 101 kW, 8.4 MW | 12.0 MW |
| titanium alloy Ti-6Al-, held to 500 K | 902 N, 229 kW | 882 N, 283 kW | 966 N, 857 kW | 134 N, 1,142 kW | 2,215 |  | 1,293 kg | 3,890, 12,704 | 90 kW, 7.5 MW | 10.9 MW |
| stainless steel 304, limit 1000 K | 1,750 N, 444 kW | 1,747 N, 510 kW | 1,407 N, 876 kW | 85 N, 746 kW | 1,893 |  | 1,293 kg | 6,961, 15,775 | 101 kW, 8.4 MW | 12.0 MW |
| stainless steel 304, held to 500 K | 1,750 N, 444 kW | 1,747 N, 510 kW | 1,407 N, 876 kW | 85 N, 746 kW | 2,116 |  | 1,293 kg | 6,961, 15,775 | 89 kW, 7.5 MW | 11.3 MW |
| titanium aluminide to its own 1,000 K | 1,718 N, 436 kW | 1,715 N, 503 kW | 1,401 N, 881 kW | 87 N, 759 kW | 1,893 |  | 1,293 kg | 3,432, 12,246 | 101 kW, 8.5 MW | 12.0 MW |
| slit along into 2 strips | 332 N, 86 kW | 315 N, 109 kW | 359 N, 433 kW | 97 N, 1,058 kW | 3,142 |  | 1,293 kg | 3,432, 12,246 | 94 kW, 7.8 MW | 10.8 MW |
| slit along into 4 strips | 128 N, 32 kW | 118 N, 41 kW | 117 N, 224 kW | 63 N, 931 kW | 5,323 |  | 1,293 kg | 3,432, 12,246 | 96 kW, 8.0 MW | 10.6 MW |
| slit along into 8 strips | 33 N, 8 kW | 29 N, 11 kW | 16 N, 81 kW | 19 N, 591 kW | 22,828 |  | 1,293 kg | 3,432, 12,246 | 102 kW, 8.5 MW | 10.7 MW |
| bars across, 0.1 m long | 4 N, 1 kW | 4 N, 1 kW | 1 N, 13 kW | 0 N, 130 kW | Never (stuck at 1,320 m/s) |  | 1,293 kg | 3,432, 12,246 | 55 kW, 4.6 MW | 5.4 MW |
| bars across, 0.3 m long | 39 N, 10 kW | 35 N, 13 kW | 29 N, 82 kW | 26 N, 372 kW | 9,034 |  | 1,293 kg | 3,432, 12,246 | 107 kW, 8.9 MW | 11.6 MW |
| bars across, 0.6 m long | 153 N, 39 kW | 142 N, 49 kW | 160 N, 222 kW | 54 N, 552 kW | 3,415 |  | 1,293 kg | 3,432, 12,246 | 99 kW, 8.2 MW | 11.2 MW |
| bars across, 1 m long | 410 N, 104 kW | 393 N, 129 kW | 433 N, 418 kW | 71 N, 665 kW | 2,590 |  | 1,293 kg | 3,432, 12,246 | 94 kW, 7.8 MW | 11.0 MW |

**As a number.** The least time hardly moves between 5 and 120 × 10⁻⁸ ohm m: 1,866 to 2,168 days. A low resistivity pushes well at low speed and badly at the end, and a high one the other way round.

**Real metals** (LOOKED UP, `lookup_round56.md`):

| Metal | Resistivity at 293 K | At 500 K | Density | Highest temperature for years | Bare metal radiates | Sources |
|---|---|---|---|---|---|---|
| γ-TiAl, Ti-48Al-2Cr-2Nb (the book's) | 75 × 10⁻⁸ ohm m, the tool's, NOT MEASURED | 94 | 3,900 kg/m³, the tool's | About 1,030 K (760°C) | 0.27 at 1,120 K, seen as a search result only | [M1] to [M9] |
| Aluminum alloy 6061-T6 | 3.99 × 10⁻⁸ | 6.4, an estimate | 2,700 | About 420 K: it is aged at 433 to 450 K | 0.03 to 0.05 | [M10] to [M13], [M23] |
| Copper | 1.68 × 10⁻⁸ | 3.09 | 8,940 | About 470 K, a search result only | 0.03 | [M15] to [M17], [M23] |
| Titanium alloy Ti-6Al-4V | 169 × 10⁻⁸ | 181 | 4,420 | About 620 K (350°C) | 0.12, as a vapor-deposited film | [M18] to [M20], [M23] |
| Stainless steel 304 | 72 × 10⁻⁸ | 88 | 7,910 | 1,020 K in air | 0.11 to 0.14 | [M21] to [M23] |

- **A measured resistivity of the solid titanium aluminide alloy was looked for again and not found** [M1]. Two papers on plain γ-TiAl give 31 and 50 × 10⁻⁸ ohm m at room temperature [M3], [M4]. The book's 75 × 10⁻⁸ is unverified. With a short pole pitch it matters little: at the search's best set, 40 to 200 × 10⁻⁸ gives 304 to 310 days (Part C).
- **How well the bare metal radiates does not enter the tool.** It takes the whole cable as radiating at 0.85. A black coating would be needed on any of these metals: black anodize is 0.82 to 0.88 and black paints 0.89 to 0.94 [M23].
- **Each metal at its own limit.** Aluminum alloy at 420 K: 2,785 days. Copper at 470 K: 2,064 days, with 7,867 kg of plates on each meter. Ti-6Al-4V at 620 K: 1,955 days. Stainless steel or titanium aluminide run to 1,000 K: 1,893 days, and then the site's power binds. Running the plates hotter than 500 K gains 10% and no more.

**The construction, in titanium aluminide.**

- **Solid:** 2,118 days.
- **Slit along the ring** into 2, 4 or 8 strips: 3,142, 5,323 and 22,828 days. The plate's main current then dies in 31, 11 and 3 thousandths of a second in place of 82.
- **Cut across into bars** 1.0, 0.6, 0.3 and 0.1 m long: 2,590, 3,415 and 9,034 days, and never. The bars are worked out one by one, with no account of each other's field (ASSUMED).
- **Slits do what a higher resistivity does:** they shorten the plate's time and weaken its hold on the field together. They are not a way to make the 100 m pitch work.
- **In lengths with gaps.** The plate has to be in separate lengths, because the cable stretches 2.5% and no metal here stretches 1% before it yields [M62] to [M67]. Lengths much longer than the plate is wide behave as the solid plate, less the gaps. This was not run.

### 7. The turns

| Value | 1 m/s | 100 m/s | 1,000 m/s | 8,847 m/s | Least time, days | Quick run, days | Tape in a LIM | Plates, all hardware, kg/m | Cold load, compressors | Site power |
|---|---|---|---|---|---|---|---|---|---|---|
| 50 turns (winding 0.20 m wide) | 221 N, 55 kW | 220 N, 64 kW | 180 N, 114 kW | 38 N, 333 kW | 3,871 |  | 392 kg | 3,432, 12,246 | 77 kW, 6.4 MW | 8.9 MW |
| 100 turns (winding 0.41 m wide) | 801 N, 201 kW | 798 N, 231 kW | 649 N, 406 kW | 129 N, 1,126 kW | 2,145 |  | 783 kg | 3,432, 12,246 | 90 kW, 7.5 MW | 11.3 MW |
| 165 turns (winding 0.67 m wide) | 1,718 N, 436 kW | 1,715 N, 503 kW | 1,401 N, 881 kW | 87 N, 759 kW | 2,118 |  | 1,293 kg | 3,432, 12,246 | 90 kW, 7.5 MW | 11.3 MW |
| 208 turns (winding 0.84 m wide) | 2,189 N, 563 kW | 2,184 N, 653 kW | 1,810 N, 1,160 kW | 46 N, 399 kW | 2,163 |  | 1,630 kg | 3,432, 12,246 | 91 kW, 7.6 MW | 11.3 MW |
| 300 turns: outer edge 2.64 m, plate 2.84 | 5,484 N, 1,419 kW | 5,462 N, 1,600 kW | 4,068 N, 2,410 kW | 19 N, 170 kW | 3,692 |  | 2,365 kg | 4,430, 13,245 | 93 kW, 7.8 MW | 11.6 MW |
| 400 turns: outer edge 3.45 m, plate 3.65 | 11,530 N, 2,986 kW | 11,433 N, 3,274 kW | 4,138 N, 2,287 kW | 9 N, 89 kW | 7,281 |  | 3,178 kg | 5,694, 14,508 | 96 kW, 8.0 MW | 12.0 MW |

The tape's limit of each winding in its own field at 70 K, by the 50% rule (FORMULA on the measured tape):

| Turns | Coil limit | Ampere-turns at the limit | Current at which 100 kV is reached at the end |
|---|---|---|---|
| 50 | 189 A | 9.5 kA | 1,120 A |
| 100 | 186 A | 18.6 kA | 280 A |
| 165 | 183 A (184 by this round's own count) | 30.2 kA | 103 A |
| 208 | 183 A | 38.1 kA | 65 A |
| 300 | 182 A | 54.5 kA | 31 A |
| 400 | 181 A | 72.3 kA | 17 A |

- **165 turns is the best at the 100 m pitch** (2,118 days), and 100 and 208 are within 2%.
- **More turns push harder at low speed and hit 100 kV sooner.** 208 turns spend 39% of the time at the voltage limit. 300 and 400 turns spend nearly all of it there.
- **300 and 400 turns do not fit** in a coil with its outer edge at 2 m. They were run in coils of 2.64 and 3.45 m.
- **With a short pole pitch fewer turns are better,** because the coil needs little current and no voltage: 50 turns are the best in the search (Part C).

### 8. The tape

| Value | 1 m/s | 100 m/s | 1,000 m/s | 8,847 m/s | Least time, days | Quick run, days | Tape in a LIM | Plates, all hardware, kg/m | Cold load, compressors | Site power |
|---|---|---|---|---|---|---|---|---|---|---|
| 3 mm, 2 layers, 165 turns (the book) | 1,718 N, 436 kW | 1,715 N, 503 kW | 1,401 N, 881 kW | 87 N, 759 kW | 2,118 |  | 1,293 kg | 3,432, 12,246 | 90 kW, 7.5 MW | 11.3 MW |
| 3 mm, 1 layer, 165 turns | 554 N, 141 kW | 553 N, 162 kW | 451 N, 284 kW | 87 N, 759 kW | 2,187 |  | 646 kg | 3,432, 12,246 | 90 kW, 7.5 MW | 11.2 MW |
| 3 mm, 4 layers, 165 turns | 5,051 N, 1,283 kW | 5,042 N, 1,479 kW | 4,119 N, 2,592 kW | 87 N, 759 kW | 2,115 |  | 2,585 kg | 3,432, 12,246 | 97 kW, 8.1 MW | 11.5 MW |
| 6 mm, 1 layer, 95 turns (same width) | 715 N, 182 kW | 714 N, 209 kW | 583 N, 367 kW | 115 N, 1,001 kW | 2,146 |  | 744 kg | 3,432, 12,246 | 92 kW, 7.7 MW | 11.5 MW |
| 6 mm, 2 layers, 95 turns | 2,248 N, 571 kW | 2,244 N, 658 kW | 1,833 N, 1,154 kW | 262 N, 2,287 kW | 2,117 |  | 1,489 kg | 3,432, 12,246 | 93 kW, 7.8 MW | 11.5 MW |
| 12 mm, 1 layer, 51 turns (same width) | 817 N, 207 kW | 816 N, 239 kW | 666 N, 419 kW | 131 N, 1,143 kW | 2,135 |  | 799 kg | 3,432, 12,246 | 97 kW, 8.1 MW | 12.0 MW |
| 12 mm, 2 layers, 51 turns | 2,595 N, 659 kW | 2,590 N, 759 kW | 2,116 N, 1,331 kW | 416 N, 3,630 kW | 2,116 |  | 1,598 kg | 3,432, 12,246 | 103 kW, 8.6 MW | 12.0 MW |
| 6 mm, 2 layers, 165 turns, outer 2.53 m | 6,229 N, 1,612 kW | 6,206 N, 1,827 kW | 4,701 N, 2,820 kW | 64 N, 568 kW | 2,087 |  | 2,599 kg | 4,259, 13,073 | 96 kW, 8.0 MW | 11.7 MW |
| 12 mm, 1 layer, 165 turns, outer 4.51 m | 10,644 N, 2,315 kW | 10,483 N, 2,547 kW | 6,568 N, 3,426 kW | 51 N, 468 kW | 2,203 |  | 2,649 kg | 7,348, 16,162 | 101 kW, 8.4 MW | 12.0 MW |

The windings (FORMULA on the measured tape at 70 K, file `70K angle dependences.xlsx`):

| Tape, layers, turns | Winding's width | Coil limit | Worst tape: limit, field | Ampere-turns | Voltage the full current would need at the end | Tape in a LIM |
|---|---|---|---|---|---|---|
| 3 mm, 2 layers, 165 (the book) | 0.67 m | 183 A | 184 A at 0.070 T | 30.2 kA | 178 kV | 1,293 kg |
| 3 mm, 1 layer, 165 | 0.67 m | 104 A | 208 A at 0.035 T | 17.1 kA | 101 kV | 646 kg |
| 3 mm, 4 layers, 165 | 0.67 m | 314 A | 157 A at 0.131 T | 51.8 kA | 305 kV | 2,585 kg |
| 6 mm, 1 layer, 95 | 0.67 m | 205 A | 411 A at 0.039 T | 19.5 kA | 66 kV | 744 kg |
| 6 mm, 2 layers, 95 | 0.67 m | 364 A | 364 A at 0.075 T | 34.6 kA | 117 kV | 1,489 kg |
| 12 mm, 1 layer, 51 | 0.67 m | 408 A | 815 A at 0.041 T | 20.8 kA | 38 kV | 799 kg |
| 12 mm, 2 layers, 51 | 0.67 m | 727 A | 727 A at 0.075 T | 37.1 kA | 68 kV | 1,598 kg |
| 6 mm, 2 layers, 165, coil 2.53 m | 1.16 m | 360 A | 360 A at 0.079 T | 59.3 kA | 350 kV | 2,599 kg |
| 12 mm, 1 layer, 165, coil 4.51 m | 2.15 m | 400 A | 799 A at 0.048 T | 66.0 kA | 389 kV | 2,649 kg |

- **A wider tape carries more current in each turn and needs fewer turns for the same band,** so it needs less voltage. 51 turns of 12 mm tape in 2 layers carry 727 A and would need 68 kV at the end, where 165 turns of 3 mm need 178 kV.
- **165 turns of 6 or 12 mm tape do not fit** in a 2 m coil. The band would be 1.16 or 2.15 m wide.
- **For model 4 the tape makes no difference to the time:** 2,087 to 2,203 days for every row. The coil's current is not what limits the LIM.
- **The wider tape loses more** for each meter of turn: 0.040 J a cycle for 12 mm in 2 layers at its limit against 0.0014 J for the book's winding.

### 9. The cold

| Value | 1 m/s | 100 m/s | 1,000 m/s | 8,847 m/s | Least time, days | Quick run, days | Tape in a LIM | Plates, all hardware, kg/m | Cold load, compressors | Site power |
|---|---|---|---|---|---|---|---|---|---|---|
| 70 K, the book's cold plant | 1,718 N, 436 kW | 1,715 N, 503 kW | 1,401 N, 881 kW | 87 N, 759 kW | 2,118 |  | 1,293 kg | 3,432, 12,246 | 90 kW, 7.5 MW | 11.3 MW |
| 68 K, the book's cold plant | 2,203 N, 559 kW | 2,199 N, 645 kW | 1,797 N, 1,130 kW | 87 N, 759 kW | 2,117 |  | 1,293 kg | 3,432, 12,246 | 90 kW, 7.6 MW | 11.4 MW |
| 50 K, the book's cold plant | 10,870 N, 2,760 kW | 10,850 N, 3,182 kW | 8,865 N, 5,577 kW | 87 N, 759 kW | 2,115 |  | 1,293 kg | 3,432, 12,246 | 92 kW, 8.2 MW | 11.5 MW |
| 40 K, the book's cold plant | 20,622 N, 5,237 kW | 20,584 N, 6,037 kW | 16,817 N, 10,580 kW | 87 N, 759 kW | 2,115 |  | 1,293 kg | 3,432, 12,246 | 92 kW, 8.7 MW | 11.7 MW |
| 30 K, the book's cold plant | 37,284 N, 9,468 kW | 37,215 N, 10,914 kW | 25,123 N, 15,806 kW | 87 N, 759 kW | 2,115 |  | 1,293 kg | 3,432, 12,246 | 92 kW, 9.4 MW | 12.0 MW |
| 20 K, the book's cold plant | 63,535 N, 16,134 kW | 63,417 N, 18,598 kW | 25,123 N, 15,806 kW | 87 N, 759 kW | 2,186 |  | 1,293 kg | 3,432, 12,246 | 88 kW, 9.9 MW | 12.0 MW |
| 70 K, plants of today | 1,718 N, 436 kW | 1,715 N, 503 kW | 1,401 N, 881 kW | 87 N, 759 kW | 2,118 |  | 1,293 kg | 3,432, 12,246 | 90 kW, 1.3 MW | 4.4 MW |
| 68 K, plants of today | 2,203 N, 559 kW | 2,199 N, 645 kW | 1,797 N, 1,130 kW | 87 N, 759 kW | 2,117 |  | 1,293 kg | 3,432, 12,246 | 90 kW, 1.3 MW | 4.4 MW |
| 50 K, plants of today | 10,870 N, 2,760 kW | 10,850 N, 3,182 kW | 8,865 N, 5,577 kW | 87 N, 759 kW | 2,115 |  | 1,293 kg | 3,432, 12,246 | 92 kW, 1.3 MW | 4.4 MW |
| 40 K, plants of today | 20,622 N, 5,237 kW | 20,584 N, 6,037 kW | 16,817 N, 10,580 kW | 87 N, 759 kW | 2,115 |  | 1,293 kg | 3,432, 12,246 | 92 kW, 1.4 MW | 4.4 MW |
| 30 K, plants of today | 37,284 N, 9,468 kW | 37,215 N, 10,914 kW | 25,123 N, 15,806 kW | 87 N, 759 kW | 2,115 |  | 1,293 kg | 3,432, 12,246 | 94 kW, 1.6 MW | 4.5 MW |
| 20 K, plants of today | 63,535 N, 16,134 kW | 63,417 N, 18,598 kW | 25,123 N, 15,806 kW | 87 N, 759 kW | 2,115 |  | 1,293 kg | 3,432, 12,246 | 97 kW, 2.5 MW | 4.8 MW |

The tape's limit in the winding's own field (165 turns, 2 layers of 3 mm), from the measured data, and the cold plant (FORMULA on LOOKED UP data):

| Coil temperature | Coolant | One tape, no field | Coil limit | Against 70 K | Book's plant, W for a watt | Plants of today, W for a watt | File |
|---|---|---|---|---|---|---|---|
| 70 K | Nitrogen at 0.4 atm, the book's | 223 A | 183 A | 1.00 | 83 (the tool), 94 (Equation 14.1) | 16 | `70K angle dependences.xlsx` |
| 68 K | Nitrogen as cold as taken here | 252 A | 207 A | 1.13 | 98 | 16 | Between the 65 K and 70 K files |
| 50 K | Helium or hydrogen gas | 560 A | 461 A | 2.52 | 140 | 20 | `50K angle dependences.xlsx` |
| 40 K | Helium or hydrogen gas | 767 A | 634 A | 3.46 | 180 | 23 | `40K angle dependences.xlsx` |
| 30 K | Helium or hydrogen gas | 1,017 A | 853 A | 4.66 | 247 | 41 | `30K angle dependences.xlsx` |
| 20 K | Helium gas (hydrogen boils at 20.4 K) | 1,292 A | 1,114 A | 6.08 | 380 | 92 | `20K angle dependences.xlsx` |

- **Is the coil's current what limits model 4? No.** In the leading case the tape's limit binds for under 1% of the time. In the short-pitch sets it is never reached at all. So colder coils buy nothing: the least time is 2,115 to 2,186 days at every temperature.
- **How cold nitrogen can go.** It freezes at 63.14 K. Built systems put the liquid into their cables at 66 to 70 K and keep the coldest surface of the cold plant about 1 K above freezing [M36] to [M40]. You said of another winding that 66 K is too close to freezing, so 68 K is taken here (ASSUMED). It gives 13% more current.
- **The rule for the cold plant.** The book's rule is 5% of the ideal figure, with the heat given up at 400 K (Equation 14.1): 94 W for a watt at 70 K. The tool lifts from 77.4 K in the site's power, which is 83 W. For other temperatures Equation 14.1's form was used at the coil's temperature. Plants of today reach 21 to 40% of the ideal (round 44's lookups), which is 16 W for a watt at 70 K.
- **The leak into the LIM coils' cold boxes** is 4.9 kW a site in every row, by the tool's rule. A colder box behind a nitrogen shield was not sized.
- **Helium and hydrogen as gases.** Helium-gas-cooled cables have run at about 50 K, and one wind generator's coils at about 20 K on cryocoolers [M42], [M43]. No machine cooled by hydrogen with published test results was found [M44].

### 10. The voltage limit

| Value | 1 m/s | 100 m/s | 1,000 m/s | 8,847 m/s | Least time, days | Quick run, days | Tape in a LIM | Plates, all hardware, kg/m | Cold load, compressors | Site power |
|---|---|---|---|---|---|---|---|---|---|---|
| 50 kV | 1,718 N, 436 kW | 1,715 N, 503 kW | 1,401 N, 881 kW | 22 N, 190 kW | 3,404 |  | 1,293 kg | 3,432, 12,246 | 90 kW, 7.5 MW | 11.3 MW |
| 100 kV | 1,718 N, 436 kW | 1,715 N, 503 kW | 1,401 N, 881 kW | 87 N, 759 kW | 2,118 |  | 1,293 kg | 3,432, 12,246 | 90 kW, 7.5 MW | 11.3 MW |
| 150 kV | 1,718 N, 436 kW | 1,715 N, 503 kW | 1,401 N, 881 kW | 196 N, 1,707 kW | 2,118 |  | 1,293 kg | 3,432, 12,246 | 90 kW, 7.5 MW | 11.3 MW |
| 200 kV | 1,718 N, 436 kW | 1,715 N, 503 kW | 1,401 N, 881 kW | 275 N, 2,405 kW | 2,118 |  | 1,293 kg | 3,432, 12,246 | 90 kW, 7.5 MW | 11.3 MW |
| 300 kV | 1,718 N, 436 kW | 1,715 N, 503 kW | 1,401 N, 881 kW | 275 N, 2,405 kW | 2,118 |  | 1,293 kg | 3,432, 12,246 | 90 kW, 7.5 MW | 11.3 MW |

- **Does the voltage bind by model 4? No.** In the leading case the most is 77 kV. Only a limit of 50 kV binds (3,404 days). In the short-pitch sets the most is 4 to 53 kV.
- **What sets 100 kV.** In the tool it is one line, `VOLTS_MAX = 100e3` in `lim_config.py`, "maximum induced coil voltage". In the book, Section 9.5 calls it "the insulation limit of 100 kV", and Section 9.7 and Table 9.1 use it. Neither derives it from an insulation design.
- **What a higher limit would need** (LOOKED UP). The highest-voltage superconducting device built is a 220 kV fault current limiter, tested at 440 kV for a minute and 950 kV of lightning impulse, with liquid nitrogen as its insulation [M30]. Cables have been built at 138, 154 and 275 kV [M31]. All of these are one conductor inside a thick graded insulation. **No superconducting winding of many turns at 100 kV or more was found, and none fed by an inverter.** No superconducting transformer above 25 kV was found as built [M32]. Kapton film holds 154 to 303 kV for each millimeter for a short time in air [M25], and pressurized liquid nitrogen more than 6 kV for each millimeter [M28]; no figure was found for when Kapton in nitrogen starts to discharge [M26]. So 100 kV in a winding is already beyond what has been built, and 200 or 300 kV more so.
- **Model 4's sets do not need it.** A limit of 60 kV would not change sets A to E.

### 11. The power

| Value | 1 m/s | 100 m/s | 1,000 m/s | 8,847 m/s | Least time, days | Quick run, days | Tape in a LIM | Plates, all hardware, kg/m | Cold load, compressors | Site power |
|---|---|---|---|---|---|---|---|---|---|---|
| 8 MW | 1,718 N, 436 kW | 1,715 N, 503 kW | 1,401 N, 881 kW | 87 N, 759 kW | 2,989 |  | 1,293 kg | 3,432, 12,246 | 74 kW, 6.2 MW | 8.0 MW |
| 12 MW | 1,718 N, 436 kW | 1,715 N, 503 kW | 1,401 N, 881 kW | 87 N, 759 kW | 2,118 |  | 1,293 kg | 3,432, 12,246 | 90 kW, 7.5 MW | 11.3 MW |
| 25 MW | 1,718 N, 436 kW | 1,715 N, 503 kW | 1,401 N, 881 kW | 87 N, 759 kW | 2,118 |  | 1,293 kg | 3,432, 12,246 | 90 kW, 7.5 MW | 11.3 MW |
| 50 MW | 1,718 N, 436 kW | 1,715 N, 503 kW | 1,401 N, 881 kW | 87 N, 759 kW | 2,118 |  | 1,293 kg | 3,432, 12,246 | 90 kW, 7.5 MW | 11.3 MW |
| 100 MW | 1,718 N, 436 kW | 1,715 N, 503 kW | 1,401 N, 881 kW | 87 N, 759 kW | 2,118 |  | 1,293 kg | 3,432, 12,246 | 90 kW, 7.5 MW | 11.3 MW |

Where the power goes on the least-time path of the leading case (FORMULA):

| Site power | Speed | Thrust | Plates' heat | Cold plant | Motor and inverter losses | What binds |
|---|---|---|---|---|---|---|
| 8 MW | 1,000 m/s | 1.0 MW (509 N a LIM) | 0.7 MW | 5.4 MW | 0.9 MW | Power |
| 8 MW | At the end | 0.8 MW (42 N) | 0.7 MW | 5.6 MW | 0.9 MW | Power |
| 12 MW and more | 1,000 m/s | 1.5 MW (734 N) | 1.0 MW | 7.4 MW | 1.3 MW | Heat |
| 12 MW and more | At the end | 1.0 MW (59 N) | 1.0 MW | 7.4 MW | 1.2 MW | Heat |

- **At the 100 m pitch, more than 12 MW goes unused.** The site draws 11.3 MW at the most, and the plates' heat holds it there. 25, 50 and 100 MW give the same 2,118 days.
- **Most of the power is neither thrust nor plate heat. It is the cold plant,** which takes 7.4 MW because the plates are at 500 K.
- **With a short pole pitch the power is what binds, and more power shortens the deployment almost in proportion** (Part C): 8 MW 438 days, 12 MW 282, 16 MW 209, 25 MW 133 and 50 MW 68, by the least time, for the search's best coils.
- **The ring's total and the supply.** 12 MW at 88,946 sites is 1,067 GW. The tool has no model of the supply: it has the limit `MAX_SITE_POWER` and takes the power as there. Chapter 8 sizes the panels to that limit: 83 m of panel for each meter of ring gives 12 MW a site around the clock, 1,067 GW. It also says that panels up to 400 m wide "appear structurally feasible", which would be 5.2 TW. So 8 MW is 712 GW, 25 MW is 2,224 GW, 50 MW is 4,447 GW and 100 MW is 8,895 GW; the first two are inside what Chapter 8 describes and the last is not.

### 12. Other parameters

These are the book session's reading of "any other parameters". The rows on the warm radiators, the row with both the limit and the radiators, and the row with 24 MW are mine.

| Value | 1 m/s | 100 m/s | 1,000 m/s | 8,847 m/s | Least time, days | Quick run, days | Tape in a LIM | Plates, all hardware, kg/m | Cold load, compressors | Site power |
|---|---|---|---|---|---|---|---|---|---|---|
| LIM 300 m in 500 m | 1,718 N, 436 kW | 1,715 N, 503 kW | 1,401 N, 881 kW | 87 N, 759 kW | 2,118 |  | 1,293 kg | 3,432, 12,246 | 90 kW, 7.5 MW | 11.3 MW |
| LIM 400 m in 500 m | 2,405 N, 579 kW | 2,400 N, 649 kW | 2,068 N, 1,040 kW | 128 N, 902 kW | 1,665 |  | 1,724 kg | 3,432, 12,246 | 92 kW, 7.7 MW | 12.0 MW |
| LIM 500 m in 500 m | 3,093 N, 717 kW | 3,086 N, 786 kW | 2,754 N, 1,171 kW | 178 N, 1,008 kW | 1,336 |  | 2,155 kg | 3,432, 12,246 | 94 kW, 7.9 MW | 12.0 MW |
| gap 100 mm | 2,375 N, 603 kW | 2,362 N, 696 kW | 1,915 N, 1,241 kW | 116 N, 1,117 kW | 2,284 |  | 1,293 kg | 3,432, 12,246 | 89 kW, 7.4 MW | 11.1 MW |
| gap 150 mm | 2,016 N, 512 kW | 2,009 N, 590 kW | 1,637 N, 1,040 kW | 101 N, 911 kW | 2,178 |  | 1,293 kg | 3,432, 12,246 | 89 kW, 7.5 MW | 11.2 MW |
| gap 200 mm | 1,718 N, 436 kW | 1,715 N, 503 kW | 1,401 N, 881 kW | 87 N, 759 kW | 2,118 |  | 1,293 kg | 3,432, 12,246 | 90 kW, 7.5 MW | 11.3 MW |
| slip to 200 m/s | 1,718 N, 436 kW | 1,715 N, 503 kW | 1,401 N, 881 kW | 87 N, 759 kW | 2,118 |  | 1,293 kg | 3,432, 12,246 | 90 kW, 7.5 MW | 11.3 MW |
| slip to 300 m/s | 2,009 N, 764 kW | 2,006 N, 820 kW | 1,689 N, 1,077 kW | 96 N, 751 kW | 1,870 |  | 1,293 kg | 3,432, 12,246 | 90 kW, 7.5 MW | 11.5 MW |
| slip to 500 m/s | 2,055 N, 1,043 kW | 2,052 N, 1,086 kW | 1,835 N, 1,423 kW | 112 N, 737 kW | 1,581 |  | 1,293 kg | 3,432, 12,246 | 90 kW, 7.5 MW | 11.6 MW |
| plate limit 400 K | 1,718 N, 436 kW | 1,715 N, 503 kW | 1,401 N, 881 kW | 87 N, 759 kW | 5,556 |  | 1,293 kg | 3,432, 12,246 | 43 kW, 3.6 MW | 5.0 MW |
| plate limit 500 K | 1,718 N, 436 kW | 1,715 N, 503 kW | 1,401 N, 881 kW | 87 N, 759 kW | 2,118 |  | 1,293 kg | 3,432, 12,246 | 90 kW, 7.5 MW | 11.3 MW |
| plate limit 600 K | 1,718 N, 436 kW | 1,715 N, 503 kW | 1,401 N, 881 kW | 87 N, 759 kW | 1,893 |  | 1,293 kg | 3,432, 12,246 | 101 kW, 8.5 MW | 12.0 MW |
| plate limit 700 K | 1,718 N, 436 kW | 1,715 N, 503 kW | 1,401 N, 881 kW | 87 N, 759 kW | 1,893 |  | 1,293 kg | 3,432, 12,246 | 101 kW, 8.5 MW | 12.0 MW |
| cable radiates from the plates' 4.4 m2, e 0.6 | 1,718 N, 436 kW | 1,715 N, 503 kW | 1,401 N, 881 kW | 87 N, 759 kW | 2,438 |  | 1,293 kg | 3,432, 12,246 | 89 kW, 7.5 MW | 10.8 MW |
| warm radiators 1.5 m2 a meter | 1,718 N, 436 kW | 1,715 N, 503 kW | 1,401 N, 881 kW | 87 N, 759 kW | 1,293 |  | 1,293 kg | 3,432, 12,246 | 86 kW, 7.2 MW | 12.0 MW |
| warm radiators 3.0 m2 a meter | 1,718 N, 436 kW | 1,715 N, 503 kW | 1,401 N, 881 kW | 87 N, 759 kW | 1,077 |  | 1,293 kg | 3,432, 12,246 | 72 kW, 6.0 MW | 12.0 MW |
| limit 700 K and radiators 3.0 m2 | 1,718 N, 436 kW | 1,715 N, 503 kW | 1,401 N, 881 kW | 87 N, 759 kW | 1,077 |  | 1,293 kg | 3,432, 12,246 | 72 kW, 6.0 MW | 12.0 MW |
| four LIMs at a site | 1,718 N, 436 kW | 1,715 N, 503 kW | 1,401 N, 881 kW | 87 N, 759 kW | 2,116 |  | 1,293 kg | 6,864, 15,678 | 95 kW, 7.9 MW | 11.7 MW |
| four LIMs at a site, 24 MW | 1,718 N, 436 kW | 1,715 N, 503 kW | 1,401 N, 881 kW | 87 N, 759 kW | 2,116 |  | 1,293 kg | 6,864, 15,678 | 95 kW, 7.9 MW | 11.7 MW |

- **The LIM's length within each 500 m:** 2,118, 1,665 and 1,336 days for 300, 400 and 500 m. It helps at any pitch, and it costs tape in proportion.
- **The gap:** a smaller gap is slightly worse here (2,284 days at 100 mm, 2,178 at 150 mm). The field is stronger, but so is the heat for each newton. Chapter 3 has about 10 cm and Table 9.1 has 200 mm; for model 4 the difference is under 8%.
- **A slip limit above 200 m/s:** 1,870 days at 300 m/s and 1,581 at 500 m/s. It helps at the 100 m pitch, because the plate's best slip there is 390 m/s. With a 5 m pitch it does nothing, and with 12.5 m it gains 2% (400 days against 408 by the least time).
- **The plate's temperature limit:** 5,556 days at 400 K, 2,118 at 500 K, and 1,893 at 600 K and above, where the power binds instead.
- **The surface the plate radiates from.** If only the plates' own 4.4 m² on each meter radiated, at 0.6: 2,438 days.
- **Mine, because Part A points to it: the warm radiators outside the casing.** They are what hold the plates at 500 K. With 1.5 m² on each meter of ring in place of 0.75: 1,293 days. With 3.0 m²: 1,077 days. This is the largest gain of any single item except the pole pitch.
- **Four LIMs at a site:** no gain at 12 MW or at 24 MW (2,116 days). Each plate still has its heat limit, and the cable carries twice the plates.

## Part C. The search over all of them together

### 1. How it was searched

**Step 1, a grid.** Every combination of: pole pitch 5, 6.25, 10, 12.5, 20, 25 and 50 m; LIM 300, 400 and 500 m; coil outer edge 1.5, 2.0 and 2.5 m with the plate 100 mm wider on each side; plate 50, 100 and 200 mm thick; 100 and 165 turns. That is 378 sets. Held at the book's values: titanium aluminide, 3 mm tape in 2 layers, 70 K, 100 kV, 12 MW, slip 5 to 200 m/s, gap 200 mm, plates to 500 K, two LIMs a site, ends spread over a third of the pitch. The screen is the least time.

**Step 2, one item at a time to its best value,** from the grid's best set, again and again until nothing gains half a day. Three times, each opening more:

- **Tier 1:** only the coils and the plate's size: pitch, LIM length, coil width, plate width, thickness, turns, and the ends (spread, turned down, graded, short-pitched).
- **Tier 2:** also the plate's metal and slits, the gap, the slip to 500 m/s, the warm radiators and four LIMs a site.
- **Tier 3:** everything, with the power to 50 MW, the voltage to 300 kV, the coils to 20 K and the tape to 12 mm.

**The bounds.** Pole pitch no shorter than 5 m: below that the coil is no longer much longer than its own winding is wide, and the frequency passes 900 Hz. Coil no wider than 3 m. LIM no longer than the 500 m between sites. Power no more than 50 MW.

**Result of the grid:** 206 sets under 400 days, 332 under 730 days, none with no end. The 46 that take longer than 730 days all have the 50 m pitch. All 378 are in `partC1_grid.txt`, the shortest first.

### 2. The ten best sets of the grid

All have a pole pitch of 5 m and 100 turns. Least time by FORMULA, then the long run (SIM).

| # | LIM | Coil outer edge, plate | Plate thickness | Least time | Long run | Thrust at the end | Most current, voltage | Hottest plate, wall | Cold load, compressors | Hardware on the cable | Tape on each meter of ring |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | 500 m | 2.5 m, 2.7 m | 100 mm | 310 | **307.5 days** | 464 N | 94 A, 8 kV | 380, 369 K | 43 kW, 3.6 MW | 10,920 kg | 7.7 kg |
| 2 | 500 m | 2.0 m, 2.2 m | 100 mm | 310 | 307.8 | 465 N | 106 A, 9 kV | 387, 376 K | 46 kW, 3.8 MW | 10,530 kg | 7.2 kg |
| 3 | 500 m | 2.0 m, 2.2 m | 200 mm | 311 | 309.1 | 459 N | 98 A, 10 kV | 370, 360 K | 40 kW, 3.4 MW | 12,246 kg | 7.2 kg |
| 4 | 500 m | 2.5 m, 2.7 m | 200 mm | 312 | 309.1 | 458 N | 87 A, 10 kV | 364, 353 K | 38 kW, 3.1 MW | 13,026 kg | 7.7 kg |
| 5 | 500 m | 1.5 m, 1.7 m | 100 mm | 312 | 310.1 | 464 N | 123 A, 10 kV | 400, 388 K | 53 kW, 4.4 MW | 10,140 kg | 6.7 kg |
| 6 | 400 m | 2.5 m, 2.7 m | 100 mm | 312 | 310.0 | 460 N | 99 A, 10 kV | 388, 377 K | 43 kW, 3.6 MW | 10,920 kg | 6.1 kg |
| 7 | 400 m | 2.0 m, 2.2 m | 100 mm | 313 | 310.6 | 460 N | 112 A, 10 kV | 395, 384 K | 47 kW, 3.9 MW | 10,530 kg | 5.7 kg |
| 8 | 500 m | 2.5 m, 2.7 m | 50 mm | 313 | 310.8 | 464 N | 103 A, 7 kV | 401, 389 K | 50 kW, 4.2 MW | 9,867 kg | 7.7 kg |
| 9 | 500 m | 1.5 m, 1.7 m | 200 mm | 313 | 310.9 | 459 N | 118 A, 12 kV | 381, 370 K | 47 kW, 3.9 MW | 11,466 kg | 6.7 kg |
| 10 | 500 m | 2.0 m, 2.2 m | 50 mm | 314 | 311.9 | 464 N | 115 A, 8 kV | 408, 397 K | 55 kW, 4.6 MW | 9,672 kg | 7.2 kg |

The quick runs of the same ten give the same days within 0.2.

### 3. How flat the best is

**The pole pitch matters, and nothing else matters much.** The shortest time in the grid with each item held at one value, the other four free (FORMULA):

| Item | | | | | | | |
|---|---|---|---|---|---|---|---|
| Pole pitch | 5 m: 309 | 6.25 m: 316 | 10 m: 336 | 12.5 m: 349 | 20 m: 396 | 25 m: 434 | 50 m: 690 |
| LIM length | 300 m: 319 | 400 m: 312 | 500 m: 309 | | | | |
| Coil outer edge | 1.5 m: 312 | 2.0 m: 310 | 2.5 m: 309 | | | | |
| Plate thickness | 50 mm: 313 | 100 mm: 309 | 200 mm: 311 | | | | |
| Turns | 100: 309 | 165: 321 | | | | | |

Around the best set of tier 1, one item moved at a time (FORMULA, days):

| Item | Values and least times |
|---|---|
| Pole pitch | 5 m: 304. 6.25 m: 312. 10 m: 336. 12.5 m: 352. 20 m: 408. 25 m: 454. 50 m: 779 |
| LIM length | 300 m: 327. 400 m: 311. 500 m: 304 |
| Coil outer edge | 1.5 m: 314. 2.0 m: 308. 2.5 m: 305. 3.0 m: 304 |
| Plate wider than the coil, each side | 0: 305. 100 mm: 304. 200 mm: 304. 400 mm: 304 |
| Plate thickness | 25 mm: 310. 50 mm: 303. 100 mm: 304. 200 mm: 312. 300 mm: 319 |
| Turns | 50: 304. 100: 308. 130: 314. 165: 323. 208: 335 |
| Ends spread over | Flat: 335. A sixth of the pitch: 306. A third: 304. Two thirds: 309 |
| Ends turned down 0.5 m | No: 304. Yes: 311 |
| End coils with fewer turns | No difference: 304 |
| Coil length as a share of the pitch | Full: 305. 5/6: 304. 2/3: 310 |
| Plate metal | Titanium aluminide: 304. 20 × 10⁻⁸: 329. 40: 310. 120: 304. 200: 307. Ti-6Al-4V: 305. Stainless steel: 304. Aluminum alloy: 419. Copper: 518 |
| Plate slit along | Not slit: 304. In 2: 314. In 4: 346 |
| Gap | 100 mm: 303. 150 mm: 303. 200 mm: 304 |
| Slip limit | 200, 300 or 500 m/s: no difference |
| Warm radiators | 0.75 m²: 303. 1.5 m²: 289. 3.0 m²: 282 |
| Four LIMs a site | Two: 282. Four: 288 (with the 3.0 m² radiators) |
| Site power | 8 MW: 438. 12 MW: 282. 16 MW: 209. 25 MW: 133. 50 MW: 68 (with the 3.0 m² radiators) |
| Voltage limit | 100, 200 or 300 kV: no difference |
| Coil temperature | 70 K: 67.9. 68 K: 67.6. 50 K: 64.2. 30 K: 64.0. 20 K: 64.8 (at 50 MW) |
| Tape | 3 mm in 2 layers: 64.0. Every other width and number of layers: 64.2 to 67.1 (at 50 MW) |

- **Even flat ends work with a 5 m pitch** (335 days), though spread ends are better.
- **The plate's metal hardly matters** between 40 and 200 × 10⁻⁸ ohm m. So the unmeasured resistivity of titanium aluminide is no longer what the answer rests on. Aluminum and copper are much worse.
- **Colder coils and other tapes only show a gain at 50 MW,** where the coil's current begins to matter, and it is 6%.

### 4. The best of each tier

| | Tier 1: coils and plate size | Tier 2: also metal, gap, slip, radiators | Tier 3: everything |
|---|---|---|---|
| Pole pitch, LIM | 5 m, 500 m | 5 m, 500 m | 5 m, 500 m |
| Coil | Outer edge 3.0 m, 50 turns, coils 5/6 of a pitch long | The same | The same |
| Plate | 3.8 m wide, 100 mm | 3.4 m wide, 50 mm | 3.8 m wide, 100 mm |
| Gap | 200 mm | 150 mm | 150 mm |
| Warm radiators | 0.75 m² | 3.0 m² | 3.0 m² |
| Power, coil temperature | 12 MW, 70 K | 12 MW, 70 K | 50 MW, 30 K |
| Least time (FORMULA) | 304 days | 281 days | 64 days |
| **Long run (SIM)** | **301.4 days** | **278.8 days** | **64.0 days** |
| Thrust of a LIM, most and at the end | 8,938 N, 472 N | 8,783 N, 512 N | 19,340 N, 2,218 N |
| Most current, voltage | 147 A, 4 kV | 140 A, 3 kV | 194 A, 8 kV |
| Hottest plate, wall | 369, 359 K | 314, 284 K | 373, 338 K |
| Cold load, compressors | 43 kW, 3.6 MW | 32 kW, 2.7 MW | 39 kW, 4.8 MW |
| Hardware on each meter of cable | 11,778 kg | 10,140 kg | 11,778 kg |

- **At 12 MW the floor is about 280 to 300 days.** The site's power binds from the first day, and what is left to gain is only what the plates' heat and the cold plant take.
- **Tier 3 is information and not a design.** 50 MW a site is 4,447 GW around the ring, and 64 days would need the cable's tension and everything else on the ring to follow four times as fast. Nothing of that was looked at.

### 5. The named sets beside each other, and the leak

All long runs (SIM), except the two columns marked quick. "On its own" is the design. "In step" is the comparison.

| Set | On its own, days | The tool's leak as it is | In step | The tool's own slip rule (quick) | Hardware held at 10,686 kg (quick) |
|---|---|---|---|---|---|
| A. Round 55's leading case, pitch 12.5 m | **403.9** | 316.7 | 337.9 | 406.1 | 404.4 |
| B. Table 9.1, pitch 12.5 m | **422.6** | 328.1 | 398.0 | 430.6 | 422.6 |
| C. As A, LIM 500 m | **360.4** | 312.2 | 294.7 | 363.9 | 360.8 |
| D. The grid's best | **307.5** | 297.8 | 284.0 | 310.3 | 307.5 |
| E. Tier 1's best | **301.4** | 295.1 | 276.2 | 302.5 | 301.6 |
| F. Tier 2's best (3.0 m² of radiator) | **278.8** | 291.5 | 269.3 | 280.6 | 278.7 |
| G. Tier 3's best (50 MW) | **64.0** | 63.4 | 61.4 | 64.2 | 64.1 |

- **The leak matters more than anything else in the tool once the plates run hot.** With the tool as it is, set B takes 328 days. With the leak following the cable's temperature it takes 423. The tool's default was not changed.
- **In step is 3 to 18% shorter.** It is no longer the difference between working and not working.
- **The tool's own slip rule** costs up to 8 days.
- **Set F takes longer with the tool as it is** (291.5 days against 278.8). Its plates are cooler than 300 K for most of the run, and a leak that follows the temperature is then below the tool's fixed 10 kW.
- **The plates' mass makes no difference to the time:** with the hardware held at 10,686 kg the sets take the same days within 0.5.

## Part D. What the leading sets cost

Long runs (SIM), each site on its own, the leak following the cable's temperature, the cable sized again for the plates ("counted"). Costs by FORMULA Y9. The book's column is the book's design run by model 1 with the same leak, which gives 364.3 days; with the tool as it is, it gives the book's 368.0 days, 33.3 kW and 2.8 MW.

| | The book, by model 1 | A | B | C | D | E | F | G |
|---|---|---|---|---|---|---|---|---|
| Pole pitch, LIM length | 100 m, 300 m | 12.5 m, 300 m | 12.5 m, 300 m | 12.5 m, 500 m | 5 m, 500 m | 5 m, 500 m | 5 m, 500 m | 5 m, 500 m |
| Turns; plate | 165; 1.2 m by 200 mm | 165; 2.2 m by 200 mm | 165; 1.2 m by 200 mm | 165; 2.2 m by 200 mm | 100; 2.7 m by 100 mm | 50; 3.8 m by 100 mm | 50; 3.4 m by 50 mm | 50; 3.8 m by 100 mm |
| **Deployment, days** | **364.3** | **403.9** | **422.6** | **360.4** | **307.5** | **301.4** | **278.8** | **64.0** |
| Thrust of a LIM on day 1 | 497 N | 7,671 N | 6,212 N | 7,815 N | 8,686 N | 9,007 N | 8,843 N | 19,484 N |
| On day 10 | 764 N | 2,272 N | 2,188 N | 2,363 N | 2,548 N | 2,591 N | 2,672 N | 5,618 N |
| Most | 1,226 N (125 kg), day 30 | 7,615 N (777 kg), day 1 | 6,221 N (634 kg), day 1 | 7,759 N (791 kg), day 1 | 8,622 N (879 kg), day 1 | 8,938 N (911 kg), day 1 | 8,783 N (896 kg), day 1 | 19,340 N (1,972 kg), day 1 |
| At the end | 401 N (41 kg) | 336 N (34 kg) | 329 N (34 kg) | 395 N (40 kg) | 464 N (47 kg) | 472 N (48 kg) | 512 N (52 kg) | 2,218 N (226 kg) |
| Tape in a LIM | 1,293 kg, 606 km | 1,470 kg, 689 km | 1,470 kg, 689 km | 2,450 kg, 1,148 km | 1,920 kg, 900 km | 1,024 kg, 480 km | 1,024 kg, 480 km | 1,024 kg, 480 km |
| Tape on each meter of ring | 5.2 kg | 5.9 kg | 5.9 kg | 9.8 kg | 7.7 kg | 4.1 kg | 4.1 kg | 4.1 kg |
| Tape around the ring | 230,000 t | 262,000 t | 262,000 t | 436,000 t | 342,000 t | 182,000 t | 182,000 t | 182,000 t |
| Coils in a LIM; frequency at the end | 9; 44 Hz | 72; 361 Hz | 72; 362 Hz | 120; 361 Hz | 300; 892 Hz | 300; 892 Hz | 300; 894 Hz | 300; 892 Hz |
| Plates on each meter of cable | 1,872 kg | 3,432 kg | 1,872 kg | 3,432 kg | 2,106 kg | 2,964 kg | 1,326 kg | 2,964 kg |
| All hardware, counted | 10,686 kg | 12,246 kg | 10,686 kg | 12,246 kg | 10,920 kg | 11,778 kg | 10,140 kg | 11,778 kg |
| Against the ruled 10,686 kg | +0 kg | +1560 kg | +0 kg | +1560 kg | +234 kg | +1092 kg | -546 kg | +1092 kg |
| Structural cable on each meter | 92,883 kg | 92,523 kg | 92,883 kg | 92,523 kg | 92,829 kg | 92,631 kg | 93,010 kg | 92,631 kg |
| Cold load of a site | 34.2 kW | 63.6 kW | 85.7 kW | 59.4 kW | 42.7 kW | 43.4 kW | 31.9 kW | 38.5 kW |
| Compressors | 2.85 MW | 5.30 MW | 7.15 MW | 4.95 MW | 3.56 MW | 3.62 MW | 2.66 MW | 4.83 MW |
| Cold radiator's width | 5.5 m | 10.3 m | 13.9 m | 9.6 m | 6.9 m | 7.0 m | 5.2 m | 8.3 m |
| Warm radiators, on each meter of ring | 481 W | 1,300 W | 1,834 W | 1,100 W | 710 W | 634 W | 998 W | 1,990 W |
| Most hysteresis in a LIM | 6.7 kW | 3.0 kW | 6.9 kW | 2.7 kW | 2.4 kW | 5.9 kW | 5.8 kW | 3.0 kW |
| Site power, most | 12.0 MW | 12.0 MW | 12.0 MW | 12.0 MW | 12.0 MW | 12.0 MW | 12.0 MW | 50.0 MW |
| The ring's total | 1,067 GW | 1,068 GW | 1,068 GW | 1,068 GW | 1,068 GW | 1,068 GW | 1,068 GW | 4,448 GW |
| Largest voltage | 100.0 kV | 46.1 kV | 52.7 kV | 30.2 kV | 8.1 kV | 4.0 kV | 3.1 kV | 8.0 kV |
| Largest current | 183 A | 146 A | 180 A | 119 A | 94 A | 146 A | 140 A | 194 A |
| Most heat in a plate | 95 kW | 300 kW | 433 kW | 250 kW | 152 kW | 133 kW | 224 kW | 472 kW |
| Hottest plate, casing wall | 345 K, 335 K | 442 K, 429 K | 482 K, 468 K | 424 K, 412 K | 380 K, 369 K | 369 K, 359 K | 314 K, 284 K | 373 K, 338 K |

**What else on the ring would have to change.**

- **The inverters and the feed.** Every coil of a LIM needs its phase. A 300 m LIM at 12.5 m has 72 coils in six groups, and a 500 m LIM at 5 m has 300. They run at 362 to 892 Hz at the end, at 4 to 53 kV. Section 9.9's work after the deployment (holding the cable sideways with a wave at the plates' speed) would be at the same frequency in place of 44 Hz.
- **The cold box.** The winding is 0.67 m wide with 165 turns, 0.41 m with 100 and 0.20 m with 50. The coil is 2 to 3 m wide over its outer edges. The ends are spread over 4.2 m of ring at a 12.5 m pitch and 1.7 m at 5 m. Three coils overlap everywhere, as in the book's winding. A cold box for this was not drawn.
- **The room on the cable.** The cable in the runs is a square of 7.38 to 7.39 m a side. Plates of 1.2 to 3.8 m, one on each of two sides, fit on paper. Where the bearing's four plates of 1.4 m lie beside them was not checked.
- **The casing wall over a year.** It is at 359 to 468 K for the whole deployment in sets A to E, where the book has 335 K on the first day and about 262 K at the end. Whether the casing, the bearing's cold coils behind their insulation and the radiators can live with that for a year was not looked at. Set F shows what more warm radiator does: with 3.0 m² on each meter the wall is at 284 K.
- **The first days.** Every set pushes 6,200 to 8,900 N from each LIM on the first day, five to seven times the book's largest thrust, because the site has its 12 MW from the first hours and the cable is still slow. Around the ring that is 1.1 to 1.6 GN. What that does to the cable's tension in the first days and to the casing was not looked at. A controller that held the thrust to the book's 1,230 N for the first days would lose little time, because little energy is put in while the cable is slow. This was not run.
- **The hardware rule.** Sets A and C are 1,560 kg over the ruled 10,686 kg on each meter of cable, and set E is 1,092 kg over. Set B is exactly on it, set D is 234 kg over and set F is 546 kg under.

## Part E. The plain verdict

### 1. Is there a set?

**Yes.** With each site on its own and today's figures, set B deploys the ring by model 4 in 423 days and set A in 404. How far each item of set B is from Table 9.1:

| Item | Table 9.1 | Set B |
|---|---|---|
| **Pole pitch** | **100 m** | **12.5 m** |
| Length of each LIM | 300 m (three pole pitches) | 300 m (24 pole pitches) |
| Ends of the coils' turns | Not described | Spread over 4.2 m of ring |
| Supply frequency at the end | 44 Hz | 362 Hz |
| Everything else in Table 9.1 down to the plate | As it is | As it is: 165 turns of 3 mm tape in 2 layers, coil 2 m (middle turn), 183 A, 100 kV, 70 K, gap 200 mm, γ-TiAl plate 200 mm thick and 1.2 m wide, 12 MW, slip 5 to 200 m/s, two LIMs at a site, each on its own |
| Tape in each LIM | 1,293 kg | 1,470 kg |
| Peak thrust of each LIM | About 1,230 N | 6,221 N, on the first day |
| Thrust at the end | 401 N | 329 N |
| Deployment time | 368 days | 423 days |

What follows from the run and is not in Table 9.1: the most current is 180 A and the most voltage 53 kV; the plates are at up to 482 K and the wall at 468 K; the cold load is 86 kW and the compressors 7.2 MW, against the book's 33 kW and 3.1 MW; the cold radiator is 13.9 m wide against 5.4 m.

Set A differs from set B only in the plate and the coil's width: the coil's outer edge at 2 m and the plate 2.2 m wide, your rule. It is 19 days shorter and runs 40 K cooler, with 1,560 kg more on each meter of cable.

### 2. If no

It is not needed, but the brief's question has an answer worth giving. **With the 100 m pole pitch the answer is no:** the shortest time found by changing any one other item is 1,077 days, and that one is outside your list (four times the warm radiators). The limit that no item on the list but the pitch can move is the heat left in the plate for each newton of push.

**With a short pole pitch, the limit is the site's 12 MW.** The one thing that would do the most is more power: 16 MW gives about 210 days and 25 MW about 130, by the least time. That is information and not a proposal.

### 3. How sure model 4 is for the leading sets

| Set | End of the deployment: slip, current, plate | Finer cut: thrust, heat, the largest change at five speeds | Random phases, 24 rows of 20 sites | One LIM alone (the tables) | One row to the next | In step | Slip of most thrust at 10 m/s: model 1, model 4 | Plate's main time (halving time) |
|---|---|---|---|---|---|---|---|---|
| A | 200 m/s, 47.2 A, 414 K | 0.1%, 0.2% | 331 ± 17 N | 332 N | 82 N | 442 N | 10 m/s, 48 m/s | 83 ms (58 ms) |
| B | 200 m/s, 54.0 A, 413 K | 0.2%, 0.2% | 327 ± 8 N | 326 N | 40 N | 436 N | 10 m/s, 117 m/s | 41 ms (29 ms) |
| C | 200 m/s, 30.8 A, 371 K | 0.1%, 0.2% | 389 ± 14 N | 393 N | 70 N | 538 N | 10 m/s, 48 m/s | 83 ms (58 ms) |
| D | 83 m/s, 22.6 A, 317 K | 0.1%, 0.3% | 452 ± 15 N | 462 N | 73 N | 667 N | 18 m/s, 32 m/s | 53 ms (37 ms) |
| E | 83 m/s, 44.7 A, 312 K | 0.3%, 0.3% | 475 ± 18 N | 470 N | 86 N | 649 N | 19 m/s, 22 m/s | 72 ms (50 ms) |
| F | 99 m/s, 35.1 A, 244 K | 0.2%, 0.2% | 522 ± 8 N | 510 N | 37 N | 676 N | 39 m/s, 54 m/s | 33 ms (23 ms) |
| G | 83 m/s, 90.3 A, 328 K | 0.3%, 0.3% | 2,240 ± 63 N | 2,217 N | 308 N | 3,074 N | 19 m/s, 22 m/s | 72 ms (50 ms) |

- **The finer cut** changes no figure by more than 0.3%.
- **Random phases.** The mean of rows of 20 sites with random phases agrees with the tables' way of working it. One row differs from the next by 37 to 86 N a LIM at 12 MW, so a single LIM does not get the mean at every moment.
- **Would round 49's bench test still tell the two models apart? Yes, and for the 12.5 m sets so would the sets themselves.** For sets A to C the two models are of the same size at low speed, but model 1 has its most thrust at 10 m/s of slip and model 4 at 48 to 117 m/s, five to twelve times higher. For the 5 m sets the two are close at walking pace: 18 to 39 m/s against 22 to 54 m/s. There it is the speed that tells them apart. At full speed model 1 has no place for the plate's speed: for set A at 100 A and 10 m/s of slip it has 6,245 N at every speed, where model 4 has 2,330 N at walking pace and 163 N at 8,847 m/s. The bench test's strip is 60 mm wide under poles 0.5 m long, so its poles are 8 times as long as the strip is wide. Sets A and C have 6 times, set B has 10 times, and the 5 m sets have 1.3 to 1.9 times. The bench test is therefore closest to sets A to C. It tests what all the sets rest on: how long the currents in a narrow plate take to die.
- **No LIM of this kind has been measured.** Nothing was found of a flat motor with no iron that drives a plate much narrower than its poles are long [M60]. Model 4 has been checked against textbook cases, against round 41's method, and against one measurement of a magnet over the edge of a moving strip (round 49). It has not been checked against a motor.
- **The motor builders' rule agrees.** A short-primary motor loses its thrust at low slip unless slip times the number of poles is large enough: Laithwaite's "eight poles or more" [M55] and Duncan's factor Q [M52], which is the LIM's length over the distance the plate travels in its own time. That is round 55's X6. The book's LIM has three poles.

## Book checks

| # | Where | The book | What this round found |
|---|---|---|---|
| 1 | Table 9.1, Section 9.2, Equation 9.1: pole pitch 100 m | 100 m | By model 4 this is the one item that decides whether the ring deploys. 12.5 m gives 404 to 423 days |
| 2 | Section 9.2: "a plate of pure aluminum ... would take many times longer" | Aluminum is too conductive | By model 4 with a 5 m pitch aluminum alloy takes 419 days against 304: worse, but not many times |
| 3 | Section 9.2, 9.5: the plate is matched to the LIM's frequencies | A match at 37 m/s of slip | By model 4 the 2.2 m plate's best slip is 390 m/s at 100 m and 49 m/s at 12.5 m |
| 4 | Section 9.5: "it takes up to 3.1 MW" for the cryogenic plant; Table 14.2 | 3.1 MW from 33.3 kW by Equation 14.1 (94 W for a watt) | The tool's run draws 2.8 MW for the same 33.3 kW, because its site power lifts from 77.4 K (83 W for a watt). The two do not agree |
| 5 | Section 9.6: governing limits in order: current, power, voltage | Three limits take turns | By model 4 with a short pitch the site's power binds from the first day to the last, and nothing else |
| 6 | Section 9.6: peak thrust 1,230 N at one month | 1,230 N | By model 4 with a short pitch: 6,200 to 8,900 N on the first day |
| 7 | Section 9.6: plates far below their limit, 345 K on the first day, 262 K at the end | 345 K | By model 4: 369 to 482 K for the whole deployment |
| 8 | Section 9.7: 165 turns are the fastest at 12 MW | 165 | True in model 1. By model 4 with a short pitch, 50 to 100 turns are the fastest, and the voltage limit is never reached |
| 9 | Section 9.7, 9.9: 3 mm tape for the hysteresis, at 44 Hz | 44 Hz | With a 12.5 m pitch 362 Hz. The hysteresis in the runs is 2.4 to 6.9 kW a LIM, no more than the book's 6.8 kW, because the current is lower. The copper's losses are not counted |
| 10 | Section 9.8: four LIMs a site shorten the deployment | 250 days at 16 MW | By model 4 four LIMs gain nothing at the same power |
| 11 | Section 9.8: more power has a floor of 337 days, set by the coil's voltage | 337 days | By model 4 with a short pitch there is no such floor up to 50 MW |
| 12 | Section 9.11: each stator's frequency is set by the cable's speed, no common phase | Each site on its own | Stands, and with a short pitch it costs 3 to 18% of the time and no more |
| 13 | Section 11.6: the LIMs' 71 MN at full speed | 71 MN | By model 4 at 12 MW: 329 to 472 N × 177,892 LIMs is 59 to 84 MN. Braking was not worked out |
| 14 | Chapter 3 and Chapter 7: hardware 10,686 kg on each meter of cable | 10,686 kg | Set B is on it. Sets A and C are 1,560 kg over |
| 15 | Table 14.2: cold load 33.3 kW, cold radiator 5.4 m | 33.3 kW | Sets A to E: 43 to 86 kW, and a cold radiator 6.9 to 13.9 m wide |
| 16 | Section 9.6 and the appendix on the code: "three independent thrust models" | Three | Four since round 55 |

Round 55's book checks 1 to 13 still stand.

## What was not run

- The losses in the tape's copper and silver at 362 to 892 Hz, and the loss from the inverter's harmonics [M49], [M50]. This is the largest open point of the short pole pitch.
- The plate in lengths with gaps, as a field calculation.
- A cold box for coils of 5 to 12.5 m, and a cold box for coils colder than 70 K behind a nitrogen shield.
- Pole pitches below 5 m.
- A compensating winding, wider end coils, and a second wavelength before the exit.
- Bars across the ring with each other's field counted.
- Braking, and the sideways force of a LIM, by model 4.
- The cable's tension and the casing in the first days at 6,200 to 8,900 N a LIM, and a run with the thrust held to 1,230 N at the start.
- Whether the casing, the bearing's coils and the radiators can live with a wall at 359 to 468 K for a year.
- The thrust of a single LIM from moment to moment.
- The sites in step while the ring grows from 43,389 to 44,473 km.
- Tier 3's 64 days as anything more than a least time and one run.
- Long runs of sets that take more than two years, as you asked.

## Every assumed figure

| Figure | Value | What it does |
|---|---|---|
| Resistivity of titanium aluminide | 75 × 10⁻⁸ ohm m, the tool's | Unverified [M1]. With a short pitch, 40 to 200 × 10⁻⁸ changes the time by 6 days |
| Phases of sites on their own | Any phase equally likely | Gives the mean thrust (round 55) |
| The coldest usable nitrogen | 68 K | Only in Part B9 |
| Plants' share of the ideal at 50 K and 30 K | 0.35 and 0.30, between looked-up points | Only in the "plants of today" rows |
| The bearing's leads and pumps in the least time | 4.8 kW a site | The runs work it out; it is 3.8 to 4.8 kW |
| The slope of the aluminum alloy's resistivity | Pure aluminum's, on top of 3.99 × 10⁻⁸ | An estimate [M12] |
| Copper's highest temperature | 470 K | A search result only [M17] |
| Specific heats of the four new metals | 896, 385, 526 and 500 J/kg K | From memory. They enter only a plate's warming under one LIM, which is under 1 K |
| Bars across the ring | One by one, as long strips | Part B6's bars only |
| Plates cool through the cable's whole 7.5 m² a meter at 0.85 | The tool's own | With the plates' own 4.4 m² at 0.6 the leading case takes 2,438 days in place of 2,118 |
| The plate's temperature for the figures at one speed | 250 K | The four speed columns of Part B; the least times and the runs work out the temperature |
| Turns' ends | Spread evenly over a third of the pole pitch | Sets A to G |

## Sources

All in `runs/round56_logs/lookup_round56.md`, [M1] to [M67], each marked there as opened, seen as a search result only, or from memory. Those this report leans on:

- [M1] to [M9] Titanium aluminide: no measured resistivity of solid Ti-48Al-2Cr-2Nb found; D. Veeraraghavan and V. K. Vasudevan, "Phase transformations in two-phase TiAl/Ti3Al alloys during continuous heating and cooling, studied by electrical resistivity measurements" (abstract); General Electric Co., US patent 10,597,756 B2 (2020), for the temperature.
- [M10] P. D. Desai, H. M. James, C. Y. Ho, "Electrical Resistivity of Aluminum and Manganese", J. Phys. Chem. Ref. Data 13(4), 1131-1172 (1984).
- [M11] ASM Aerospace Specification Metals, "Aluminum 6061-T6; 6061-T651" datasheet.
- [M15] CRC Handbook of Chemistry and Physics, 84th ed. (2003), Section 12, as tabulated on Wikipedia, "Electrical resistivities of the elements (data page)".
- [M18] Titanium Metals Corporation, "TIMETAL 6-4, 6-4 ELI & 6-4-.1Ru" datasheet TMC-0150 (2000).
- [M21] British Stainless Steel Association, "Elevated temperature physical properties of stainless steels".
- [M23] J. H. Henninger, "Solar Absorptance and Thermal Emittance of Some Common Spacecraft Thermal-Control Coatings", NASA Reference Publication 1121 (1984).
- [M25] DuPont, "Kapton HN polyimide film" technical data sheet.
- [M28] S. Fink and V. Zwecker, "15 min DC breakdown tests with pressurized liquid nitrogen", IEEE ICD 2020, doi 10.1109/ICD46958.2020.9342003.
- [M30] M. Moyzykh et al., "First Russian 220 kV superconducting fault current limiter (SFCL) for application in city grid", IEEE CSC & ESAS Superconductivity News Forum (2021).
- [M36], [M37] NIST Chemistry WebBook, SRD 69, nitrogen.
- [M38] F. Herzog, T. Kutz, M. Stemmle et al., "Cooling unit for the AmpaCity project - One year successful operation", Cryogenics 80 (2016), doi 10.1016/j.cryogenics.2016.04.001.
- [M40] M. Ishii, H. Hirai, S. Ozaki, "Utilizing of Mixture Refrigerant in Brayton Cycle Using Turbomachinery", Taiyo Nippon Sanso Technical Report No. 41 (2022).
- [M49] F. Grilli, E. Pardo, A. Stenvall, D. N. Nguyen, W. Yuan, F. Gomory, "Computation of Losses in HTS Under the Action of Varying Magnetic Fields and Currents", IEEE Trans. Appl. Supercond. 24(1), 8200433 (2014).
- [M52] J. Duncan, "Linear induction motor - equivalent-circuit model", IEE Proceedings B 130(1), 51-57 (1983), as given in H. Heidari et al., Electronics 10(8), 933 (2021).
- [M55] E. R. Laithwaite, "Linear Electric Machines - A Personal View", Proc. IEEE 63(2) (1975), as cited on Wikipedia, "Linear induction motor".
- [M58] A. Safaee and K. Woronowicz, US patent 10,756,610 B2, "Linear induction motor with reduced end-effect" (2020).
- [M60] Z. Zabar et al., "Test results for three prototype models of a linear induction launcher", IEEE Trans. Magnetics 27(1) (1991).
- The tape: A. Pantoja and N. Strickland, "Critical current characterisation of THEVA Pro-Line Advanced Pinning 2G HTS superconducting wire" (2024), figshare, doi 10.6084/m9.figshare.25893079.v2, as it lies in `D:\AST\ORE\Superconductors\Theva_data`.
- Cold plants: round 44's lookups C4 to C7 in `runs/round44_logs/lookup_cryo.md`.

## Files

- **New tools:** `tools/round56_lim.py`, `tools/round56_field.py`, `tools/round56_tape.py`, `tools/round56_parts.py`, `tools/round56_report_tables.py`.
- **New documents:** `docs/round56_quick_results_2026-12.md`, `docs/round56_derivations_2026-12.md`, and this report.
- **New tables for model 4:** in `data/lim_field_tables/`, one for each set that was run. Round 55's tables were not touched.
- **Logs** in `runs/round56_logs/`: `partA_budget.txt`, `partB1` to `partB12`, `partC1_grid.txt`, `partC2_descent.txt`, `partC3_runs.txt`, `partD_costs.txt`, `partE_how_sure.txt`, `check_field56.txt`, `check_model1.txt`, `check_tests_before.txt`, `check_tests_after.txt`, `lookup_round56.md`, the tables in `tables/`, and a folder for each run in `sims/`.
- **Changed by another session while this round ran, and not by this round:** `lsm_config.py`, `lsm_simulation.py` and a `docs/round57_derivations_2026-12.md`. They belong to the mass driver.
- **Not changed:** `lim_config.py`, `lim_physics.py`, `lim_simulation.py`, `tools/lim_field_table.py`, and every default. `tests/test_reference_values.py` gives 32 passed and 11 skipped before and after. The book's design by model 1 gives 368.0 days, quick and long, and 364.3 days with the leak following the cable, as in round 55.
- Nothing was committed. Nothing in `D:\AST\ORE\V1` was created or changed.
