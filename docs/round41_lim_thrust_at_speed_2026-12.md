# Round 41: the LIM's thrust at speed

Report for Paul, 15 December 2026. Brief: `Vol_III/Claude_Code_instructions_round41_lim_thrust_at_speed_2026-12-15.md`. Tool: `tools/round41_lim_thrust.py`. Formulas: `docs/round41_derivations_2026-12.md` (W1 to W8). Logs: `runs/round41_logs/`. New setting: thrust model 4 in `lim_physics.py` and `lim_simulation.py --model=4`; model 1 is still the default and its output is unchanged. Nothing in `Vol_III` was edited.

## The plain answer

**Round 39's 0.60 is right for a plate whose eddy currents last, and the plate in the book is not such a plate. For the plate in the book the answer is worse than 0.60: at the design's slip the LIMs do not drive the cable at all.** An aluminium plate of the same size puts it right, at about two thirds of the book's thrust.

This is a larger finding than the brief expected, so I give what it rests on first.

**What I did.** A field calculation of the reaction plate, as the brief asks. The plate is 1.2 m wide and 0.2 m thick under a wave 200 m long, so its currents run along it, out on one half of the width and back on the other, and a slice of it can be solved in its own cross-section. I cut the slice into 240 filaments with their resistances and their exact mutual inductances, and carried it through site after site at the cable's speed. The repository's field solver is for steady fields and could not do this. The calculation reproduces two textbook limits and Duncan's model of the end effect in the case his model covers. It has not been set against any measurement.

**What it finds.**

1. **The plate's eddy currents die in 0.04 s, not in 0.88 s.** The LIM model takes one loop of plate for each pole pitch. Its loop has a quarter of the resistance it should have (it counts one bar as wide as the plate, where a loop needs two bars of half the width) and about four times the inductance. It is also as wide as the coil, 2.0 m, where the plate is 1.2 m. So the model's loop is 20 times too slow.

2. **With no gaps between the LIMs, the plate as built gives a ninth of the model's thrust at the design's slip:** 45 N for a LIM against 402 N. It pushes hardest at a slip of about 730 m/s, not 37 m/s, and there it leaves 300 kW in the plate where the model has 15 kW.

3. **With the gaps, the two ends of every LIM brake the plate.** A plate that runs into a magnetic field and out of it again is an eddy brake. That drag does not depend on the slip. At the design's slip it is larger than the wave's push from about 30 m/s of relative speed to the end. At 8,847 m/s the net is 32 N against the cable's motion, and each plate takes 500 kW.

4. **The book's reason for the plate is the wrong way around.** Section 9.2 says titanium aluminide was chosen for its "impedance match" and that aluminium "would be too conductive". That is what the too-slow loop says. With the plate's real time, the match at 37 m/s of slip is met by a plate about 30 times more conductive, which is aluminium. An aluminium plate of the same size gives 255 to 269 N for a LIM at the end, **0.64 to 0.67 of the book's 402 N**. That is round 39's 0.60, and for round 39's reason: the plate's currents outlast the gap between two LIMs, so the plate sees the wave at 3/5 of its size.

5. **The sites have to run in step,** as one wave around the ring, to about a tenth of a radian (0.4 ms of timing, 3 m of place). Out of step neither plate gives any thrust. The book describes each site as on its own.

**Is the 0.60 simply the share of the ring under a LIM?** Yes, for a slow plate. The thrust for each meter of ring is then (300/500)^2 of an endless wave's, where the steady formula counts 300/500.

**What follows.**

- **The deployment.** The book has 368 days. With round 39's figures alone (thrust times 0.60) the same run takes 563 days. By the field calculation, with the plate as built, the deployment does not happen: the run did not reach the end, and a sum over the cable's speed gives at least 2,900 days. With an aluminium plate of the same size it takes 523 days. With aluminium plates and LIMs 400 m long in every 500 m it takes **360 days**, and with no gaps 328 days. The energy is 19.2 EJ in every case.
- **The plates run hotter.** With aluminium and the LIMs as built: up to 301 kW in a plate against the book's 95 kW, 442 K against 345 K (the limit is 500 K), and a casing wall at 430 K against 335 K. With LIMs 400 m long: 211 kW, 408 K and 396 K. The cold load and the compressors change by a tenth. The site's 12 MW and the solar panels are the same.
- **Section 11.6's brake.** It needs 27 MN while the launch pushes and 40 MN while the sled is braked. With an aluminium plate the LIMs have 48 MN driving and 51 MN braking where the book has 71 MN, so the brake stands as written, with margins of 1.8 and 1.3. With the plate as built they have 13 MN: the casing goes 1.7 km out and is still 570 m out after 10.6 hours.
- **The ring's shapes.** Round 39's heaviest launch on the ring, run again with the aluminium plate's limit of 1.07 N/m at every place in place of 1.605: the ring at the release, the gap and the casing's travel are the same. The casing sits 76 mm off its planned height against 46 mm. With the plate as built's 0.30 N/m the same launch does not fit: the casing goes 2.1 km along the ring and the gap error is 41 to 55 mm.
- **The book.** 35 checks, listed with old and new values in Part B. The largest are Section 9.2's reason for the plate, the 368 days, the 71 MN, the plate's heat and the casing's wall temperature, and a sentence that the sites run in step.

**Three things for Paul to rule on.**

1. **The plate.** Aluminium in place of titanium aluminide, by this calculation. Before that is taken, the field at the plate and the plate's eddy currents should be checked by someone else's method or by a three-dimensional field calculation, because the whole deployment hangs on it.
2. **Longer LIMs or more of them,** to get back to a year: 400 m of every 500 m, or none of the gaps at all. No gaps also takes away the ends' heat.
3. **A sentence in Chapter 9 that the sites run as one wave around the ring.** It costs nothing and without it there is no thrust.

## How this round was done

One tool, `tools/round41_lim_thrust.py`, and one new setting in the LIM model. The formulas are worked out in `docs/round41_derivations_2026-12.md` (W1 to W8). Every figure is marked one of three ways.

- **SIM** is a figure from a run of an existing simulation: the deployment (`lim_simulation.py`, as `run_all.py` runs the book's design) and the ring of round 39.
- **FORMULA** is worked out in the derivations file. The field calculation of the plate is FORMULA in this sense: it is a set of linear equations for the plate's currents, solved by the tool, with nothing fitted.
- **ASSUMED** is a figure I had to choose. Each is listed near the end.

**The field calculation, and why it is not the repository's field solver.** The brief asks for the repository's field solver in time if it can do it. It cannot: `magnetostatic_2d.py` solves steady fields. What I did instead uses the plate's shape. The wave is 200 m long and the plate is 1.2 m wide and 0.2 m thick. So the currents that the wave drives run along the plate, one way on one half of its width and back on the other, and a slice of the plate can be solved by itself in its own cross-section. The slice is cut into 240 filaments. Each has its resistance and its mutual inductance with every other, which for long straight currents is an exact formula. The slice is then carried at the cable's speed through site after site, with the wave of each site coming up and going down at its ends.

**Checks of the calculation.**

- The plate's slow answer has to be the textbook loss of a strip in a changing field, d w^3 / (12 rho). The cut gives 40,483 against 40,489.
- Its answer to a sudden field, for a thin plate, has to be that of a flat plate that lets no flux through, pi w^2 / (4 mu0). The cut gives 9.06 x 10^5 against 9.00 x 10^5.
- With no gaps between the LIMs the stepped calculation gives the endless-wave formula exactly.
- The energy balance (heat in the plate against the work of the forces) was checked, and it is how a mistake in my first version was found and put right.
- A direct run for an aluminium plate agrees with the titanium-aluminide table read by the scaling rule of W5 to every digit printed.

**The new setting.** `lim_physics.py` has a thrust model 4, which reads the field calculation from `data/lim_plate_field_round41.json`. `lim_simulation.py` takes `--model=4`. `lim_config.py` has a new `PLATE_HEAT_FACTOR`, which is 1 unless a run sets it. Model 1 is still the default, and the book's design run gives the same output as before, which I compared (see "Files").

**One temperature.** Parts A and B2 take the plate at 250 K, as round 39 did. The deployment runs of Part B1 carry the plate's temperature themselves.

## Part A. Is it right?

Logs: `partA1_field_calculation.txt`, `partA2_end_effect_literature.txt`, `partA3_what_the_formula_assumes.txt`, `partA4_sites_in_step.txt`. All FORMULA.

The design at the end of the deployment: 165 turns, 104.8 A in the coil at its 100 kV, 0.01425 T at the plate (the model's own figure), the plate passing the casing at 8,847 m/s, the wave 36.7 m/s ahead of it. The model gives 401.7 N for a LIM there, and 14.7 kW of heat in its plate.

### 1. The plate's own time

The model takes one loop of the plate for each pole pitch. By its figures the loop has 1.78 x 10^-4 ohm and 1.56 x 10^-4 H, so its currents take 0.88 s to settle or to die.

The plate solved in cross-section has a set of modes, each with its own time:

| Mode | First | Second | Third | Fourth | Fifth |
|---|---|---|---|---|---|
| Time | 43.5 ms | 13.0 ms | 6.4 ms | 5.1 ms | 3.8 ms |
| Its share of the plate's slow answer | 94.3% | 4.2% | 0.8% | none | 0.3% |

**The plate's currents die in 43.5 ms, not in 0.88 s. The model's loop is 20 times too slow.** Three things in the model's loop do not fit a plate that is narrow against the pole pitch (W1):

- **Its resistance is four times too low.** The model takes rho x (pole pitch) / (thickness x width), which is one bar as wide as the whole plate. A loop has to go out along one half of the width and come back along the other: two bars, each half as wide.
- **Its inductance is about four times too high.** The model's formula takes the loop's two bars to be a pole pitch apart. They are half a plate width apart.
- **Its loop is as wide as the coil, 2.0 m. The plate is 1.2 m** (Table 9.1 and `lim_config.W_PLATE`). The thrust of a narrow plate goes as the cube of its width.

A plate as wide as the coil would have 77.9 ms.

### 2. An endless wave

First with no gaps and no ends: what 300 m of an endless LIM would do at 104.8 A.

| Slip | The model | The plate as built, 1.2 m | Against the model | A plate 2.0 m wide | Against the model |
|---|---|---|---|---|---|
| 5 m/s | 109 N | 6.1 N | 0.06 | 28 N | 0.26 |
| 20 m/s | 340 N | 24 N | 0.07 | 112 N | 0.33 |
| **36.7 m/s** | **402 N, 14.7 kW** | **45 N, 1.6 kW** | **0.11** | 205 N | 0.51 |
| 100 m/s | 257 N | 120 N, 12 kW | 0.47 | 533 N | 2.1 |
| 200 m/s | 141 N | 227 N, 46 kW | 1.6 | 921 N | 6.5 |
| 400 m/s | 72 N | 381 N, 152 kW | 5.3 | 1,207 N | 17 |
| 700 m/s | 41 N | 466 N, 326 kW | 11 | 1,134 N | 27 |
| 1,000 m/s | 31 N | 462 N, 462 kW | 15 | 989 N | 32 |

What this says:

- **At the design's slip the plate as built gives a ninth of the model's thrust,** before any end effect. At small slip the plate's thrust is the textbook figure, sigma d w^3 k^2 v_slip B^2 / 24 for each meter, and the model has 3.9 times that for its own width and 18 times that for the plate's.
- **The plate pushes hardest at a slip of about 730 m/s, not 37 m/s.** Its currents die in 43.5 ms, so the wave has to slip past much faster before the plate's own field holds it back. The model's 37 m/s is where its too-slow loop has its best match.
- **The thrust the model promises is there, at ten to twenty times the slip.** 381 N at 400 m/s, 466 N at 700 m/s. But the heat in the plate is thrust times slip: 152 and 326 kW for a LIM, where the model has 14.7 kW.

The plate's small-slip thrust is what the LIM literature calls the transverse edge effect, for a secondary no wider than the stator's field (Russell and Norsworthy's factor). I give that name from memory and did not look the paper up.

### 3. The LIMs as built: 300 m of every 500 m

Now with the gaps. Net thrust of a LIM at 104.8 A, with the heat in its plate in brackets, the sites' waves in step:

| Plate past casing | Slip 20 m/s | Slip 36.7 m/s | Slip 100 m/s | Slip 200 m/s | Slip 400 m/s | Slip 700 m/s |
|---|---|---|---|---|---|---|
| 10 m/s | -9 N (1 kW) | 12 N (2 kW) | 87 N (12 kW) | 197 N (45 kW) | 359 N (151 kW) | 461 N (323 kW) |
| 30 m/s | -39 N (2 kW) | -19 N (4 kW) | 57 N (14 kW) | 167 N (46 kW) | 333 N (151 kW) | 438 N (322 kW) |
| 100 m/s | -67 N (10 kW) | -47 N (11 kW) | 27 N (20 kW) | 136 N (52 kW) | 300 N (155 kW) | 409 N (323 kW) |
| 300 m/s | -84 N (32 kW) | -65 N (33 kW) | 5 N (42 kW) | 109 N (71 kW) | 269 N (167 kW) | 380 N (328 kW) |
| 1,000 m/s | -99 N (114 kW) | -83 N (115 kW) | -26 N (121 kW) | 59 N (142 kW) | 202 N (213 kW) | 324 N (347 kW) |
| 3,000 m/s | -85 N (285 kW) | -72 N (286 kW) | -29 N (291 kW) | 32 N (310 kW) | 119 N (367 kW) | 175 N (455 kW) |
| **8,847 m/s** | -44 N (505 kW) | **-32 N (506 kW)** | 11 N (512 kW) | 74 N (531 kW) | 162 N (594 kW) | 208 N (695 kW) |

The model has 402 N and 14.7 kW at 36.7 m/s of slip, whatever the plate's speed.

**At the design's slip the LIM does not drive the cable. It brakes it,** from about 30 m/s of relative speed up to the end. A minus sign in the table is a force against the cable's motion.

Why: the two ends of every LIM. At the design slip:

| Plate past casing | What the wave does inside a site | What the site's two ends do | Net | Against the model |
|---|---|---|---|---|
| 10 m/s | 44 N | -32 N | 12 N | 0.03 |
| 30 m/s | 44 N | -62 N | -19 N | -0.05 |
| 100 m/s | 43 N | -90 N | -47 N | -0.12 |
| 1,000 m/s | 31 N | -114 N | -83 N | -0.21 |
| 8,847 m/s | 25 N | -57 N | -32 N | -0.08 |

**The ends are an eddy brake.** A slice of plate that runs into a LIM's field has currents started in it that keep the flux out, and the edge of the field pushes back on them. When it runs out the other end, currents start that keep the flux in, and the edge pulls back. Both drag. The drag does not depend on the slip at all: it is the drag of a conducting plate that runs in and out of a magnetic field, and its size is set by the field's energy over the plate's width (W4). The wave's push goes with the slip. At 37 m/s of slip the push is 25 to 44 N and the drag is 57 to 114 N.

At 8,847 m/s the ends leave 500 kW of heat in each plate, 34 times what the model has, at any slip.

The length over which the field comes up at a LIM's end is assumed at 2 m. At speed it does not matter: with 0.5, 2, 5 and 20 m the net at 8,847 m/s is -34, -32, -31 and -28 N. At 30 m/s it does: -49, -19, +6 and +29 N.

### 4. Is round 39's 0.60 right?

**It is right for a plate whose currents outlast the gap between two LIMs, and the plate as built is not such a plate.**

Round 39 stepped the model's own loop in time. With the loop's 0.88 s against the 57 ms from one site to the next, the loop cannot follow the wave coming and going. It answers the mean of what it sees, which is the wave at 300/500 of its size, and it is pushed only while it is under a LIM, 300/500 of the time. That is (0.6)^2 of an endless wave's thrust for each meter of ring, where the steady formula counts 0.6. The ratio is 0.60.

So **yes, the 0.60 is simply the share of the ring that is under a LIM**, for a slow plate. The field calculation gives the same when the plate's currents are made to last longer. With the resistivity divided by 30, 100 and 300 and the slip set where each plate pushes most, the net thrust is 0.57, 0.58 and 0.585 of what the endless wave gives, and the ends' drag falls to 2%, 1% and under 1% of it.

An aluminium plate of the same size is such a plate. Its resistivity is 2.23 x 10^-8 ohm m at 250 K, 32 times lower, and its first mode lasts 1.38 s:

| Aluminium plate, 1.2 m by 0.2 m, at 104.8 A | Slip 10 m/s | Slip 20 m/s | Slip 30 m/s | Slip 36.7 m/s | Slip 60 m/s | Slip 100 m/s |
|---|---|---|---|---|---|---|
| Plate past casing 10 m/s | 211 N | 365 N | 399 N | 394 N (16 kW) | 344 N | 276 N |
| 100 m/s | 91 N | 165 N | 194 N | 225 N (18 kW) | 300 N | 247 N |
| 300 m/s | 135 N | 208 N | 208 N | 194 N (26 kW) | 137 N | 67 N |
| 1,000 m/s | 163 N | 240 N | 243 N | 233 N (39 kW) | 188 N | 136 N |
| 3,000 m/s | 178 N | 254 N | 257 N | 247 N (60 kW) | 203 N | 154 N |
| 8,847 m/s | 186 N | 262 N | 266 N | **255 N (93 kW)** | 211 N | 163 N |

At the end of the deployment an aluminium plate gives 255 N at the design's own slip: **0.635 of the model's 402 N**. Inside a site the wave pushes with 265 N, and the ends drag with 9 N. That is round 39's result, from a field calculation.

Two things round 39 did not have:

- **The heat is 6.3 times the model's,** 93 kW in each plate against 14.7 kW. Nine tenths of it is from the ends of the sites.
- **The thrust dips in the middle of the deployment.** Between 100 and 1,000 m/s of relative speed the plate remembers one site at the next, and the wave has slipped by a good part of a cycle in between. Near 300 m/s the thrust at the design slip is under half the model's.

**So the book's choice of plate is the wrong way around.** Section 9.2 says the titanium aluminide was "chosen for impedance matching", that aluminium "would be too conductive", and that "deployment with an aluminum plate would take many times longer". That rests on the model's loop, which is 20 times too slow. With the plate's real time, the match at 37 m/s of slip is met by a plate about 30 times more conductive than titanium aluminide, which is aluminium.

### 5. Duncan's model and the literature

Duncan's equivalent circuit (IEE Proceedings B, 1983) is the standard account of the end effect. I could not read the paper; its formulas are as three later papers restate them, and the references are at the end. It gives a single stator of length D over a secondary with the time constant T. With Q = (D / v) / T, the secondary's current builds up to 1 - f(Q) of its settled value on the mean, f(Q) = (1 - e^-Q) / Q, and the currents that start at the entry and the exit are lost as heat.

Carried over to the plate, one mode of the plate with its time is Duncan's secondary, and the field calculation with one mode and one site gives his two terms exactly (W6). So his model is the field calculation with one mode, one site, and nothing remembered from the site before.

Thrust for the same current, against the model's steady formula:

| Plate past casing | Duncan with the model's loop (0.88 s): Q, builds to, net | Duncan with the plate's first mode (43.5 ms): Q, builds to, net | Round 39's loop | Field calculation, plate as built: one site alone, sites in step | Field calculation, aluminium plate |
|---|---|---|---|---|---|
| 10 m/s | 34, 0.97, 0.76 | 690, 1.00, -0.12 | 0.85 | 0.03, 0.03 | 0.98 |
| 100 m/s | 3.4, 0.72, 0.51 | 69, 0.99, -0.12 | 0.62 | -0.12, -0.12 | 0.56 |
| 1,000 m/s | 0.34, 0.15, 0.09 | 6.9, 0.86, -0.13 | 0.58 | -0.21, -0.21 | 0.58 |
| 8,847 m/s | 0.04, 0.02, 0.01 | 0.78, 0.31, -0.09 | 0.60 | -0.20, -0.08 | 0.64 |

What the comparison says:

- **Duncan's single stator, with the model's own loop, gives almost nothing at speed:** 0.01 at 8,847 m/s. The plate is gone before its slow currents have built. Round 39's 0.60 is not that. It is what many stators in step do to a slow plate, and Duncan's single stator does not cover that case.
- **With the plate's real time, Duncan's model and the field calculation agree:** the entry and exit loss is larger than the thrust, and the net is a drag of about a tenth of the model's thrust.
- **Round 39's loop and the field calculation for aluminium agree** at 100 m/s and above: 0.62, 0.58, 0.60 against 0.56, 0.58, 0.64.

The older field treatments (Yamamura 1972, Poloujadoff 1980, Boldea and Nasar) describe the same thing as a wave that starts at the entry end and travels with the secondary. A paper that quotes Yamamura says that in high-speed motors "thrust, power factor and efficiency are reduced to a large extent in the low-slip region". This LIM runs at a slip of 0.4%. I could not read the books. For two stators in a row, Zhang and others (2024) find the front one almost unaffected and the rear one strongly affected, with its thrust set by the spacing and by how the two windings are phased. I found no treatment of a long row of stators in step.

### 6. What the steady formula assumes that is not met

1. **That the currents have settled under each LIM.** By the model's loop they need 0.88 s, 26 times the 34 ms under a LIM. By the plate's cross-section they need 43.5 ms, 1.3 times. Neither is settled.
2. **That the loop's resistance and inductance are the plate's.** They are not, by a factor of 20 in time and 18 in thrust at small slip.
3. **That a LIM has no ends.** The formula has the push of the wave and nothing for the plate running into and out of each LIM's field.

### 7. Sites in step

**What it means.** Each site's wave is a piece of one wave that runs around the whole ring. At the place x and the time t its phase is k x - omega t, with the same frequency at every site and no jump from one site to the next. A site is 5 pole pitches on from the one before, so its coils run with the opposite sign to its neighbour's. The ring has 88,946 sites and 222,365 wave lengths, a whole number, so the wave closes on itself.

**What it asks.** One frequency for the whole ring, a clock, and sites placed where the wave expects them. At 44.4 Hz one radian of phase is 3.6 ms of timing, or 32 m of where a site stands. Neither is hard.

**How much it matters,** at 8,847 m/s and 104.8 A, when every site's phase is off by a random amount:

| | In step | Off by 0.1 rad | Off by 0.3 rad | Off by 1 rad | Any phase |
|---|---|---|---|---|---|
| The plate as built, slip 36.7 m/s | -32 N (506 kW) | -33 N | -36 N | -64 N | -73 N (711 kW) |
| The plate as built, slip 400 m/s | 162 N (594 kW) | 160 N | 146 N | 42 N | -31 N (718 kW) |
| An aluminium plate, slip 36.7 m/s | 255 N (93 kW) | 253 N | 234 N | 94 N | -20 N (127 kW) |

Both plates need it. Sites that each set their own wave do not push at all, and the plate takes more heat. A phase right to 0.1 rad, which is 0.4 ms or 3 m, costs 1%.

**Does the deployment's control as the book describes it do that?** No. Section 9.11 says a LIM stator "gets continuous three-phase AC at a frequency set by the speed of the cable past the casing", and sets it apart from the LSM, whose "phase must also be locked to the position of the sled". Section 9.6 says the controller "holds each LIM inside four limits". Nothing in Chapters 9, 11, 14 or 16 says that the sites share a clock or a phase. As described, each site is on its own. The book needs a sentence that the sites run as one wave around the ring.

### 8. What the field calculation leaves out

- **The field at the plate is the model's own figure,** 0.01425 T at 104.8 A, taken as even across the plate's width. I did not work out the coils' field afresh.
- **A clean wave inside each site.** A winding of three pole pitches also makes a part of its field that does not travel. In the plate's frame that part alternates at 44 Hz and would add heat and drag. Not in.
- **The ends of a site in three dimensions.** A few meters of 300.
- **Everything else near the plate that conducts:** the cable beside it, the levitation plates, the casing.
- **The plate's temperature across its section,** and the change of its resistivity through a site.
- **No measurement.** Nothing here has been compared with a test of a LIM. The two limits of the plate's answer are textbook results, and Duncan's model agrees in the case it covers.

## Part B. If the thrust is lower, what follows

### 1. The deployment run again

Logs: `partB1_deployment.txt`, `partB1_ways_back.txt`, and a folder `deploy_*` for each run. SIM: `lim_simulation.py` as `run_all.py` runs the book's design (165 turns, 12 MW a site, two LIMs a site, 100 kV, the rising radius), with the new settings.

**The runs.** The book's run was made again first, before and after this round's changes to the model: 368.0 days both times, and the three files it writes are the same byte for byte. The tool's `--quick` (larger time steps) gives the same days as the full time step in the three cases run both ways (368.0, 562.7 and 522.9), so the other runs were made with it.

| | Days | Largest thrust of a LIM | Thrust at the end | Coil current at the end | Most heat in a plate | Hottest plate (limit 500 K) | Hottest casing wall | Cold load of a site, at most | Compressors, at most |
|---|---|---|---|---|---|---|---|---|---|
| The book's design run (model 1) | **368.0** | 1,226 N | 401 N | 104.7 A | 95 kW, first day | 345 K | 335 K | 33.3 kW | 2.77 MW |
| The model with round 39's figures (thrust x 0.60, plate heat 1.84 x thrust x slip) | **562.7** | 736 N | 241 N | 104.7 A | 106 kW | 352 K | 342 K | 40.4 kW | 3.37 MW |
| Field calculation, the plate as built | did not end; at least 2,900 days | | 74 N | | 531 kW | | | | |
| Field calculation, aluminium plate, LIMs as built | **522.9** | 826 N | 264 N | 104.6 A | 301 kW, at 6.4 months | 442 K | 430 K | 38.0 kW | 3.16 MW |
| Aluminium plate, LIMs 400 m long | **359.9** | 1,432 N | 448 N | 100.8 A | 211 kW, first day | 408 K | 396 K | 35.8 kW | 2.98 MW |
| Aluminium plate, LIMs 500 m long (no gaps) | **327.7** | 2,266 N | 462 N | 80.7 A | 274 kW, first day | 433 K | 421 K | 35.0 kW | 2.91 MW |
| Aluminium plate, 140 turns | 592.2 | 606 N | 365 N | 145.2 A | 261 kW | 428 K | 416 K | 41.5 kW | 3.46 MW |

The mechanical energy is 19.2 EJ in every run that ends. It is set by the ring, not by the motor.

**With round 39's figures alone** the deployment takes 563 days, 53% longer, with the same energy. The plates and the cold plant change little: 352 K against 345 K, 3.4 MW of compressors against 2.8 MW. The solar power is the same 12 MW a site, for 195 days longer. This is the answer to the brief as it was put. It is not the answer I think is right.

**With the plate as built, by the field calculation, the deployment does not happen.** The run did not reach the end in the computing time I gave it. A sum over the cable's speed, with the current at the tape's limit and the coil at 100 kV, the best slip the controller may use, and no limit on the site's power or the plate's temperature, gives at least 2,900 days. The same sum gives 323 days for the book's model, where the run has 368, so it is a least time and it runs about an eighth short. With the slip let go to 1,000 m/s it gives at least 700 days, with 500 to 700 kW of heat in every plate, which the plate's 500 K limit would not allow.

**With an aluminium plate of the same size the deployment takes 523 days,** 42% longer than the book's. Its plates run much hotter than the book's: up to 301 kW in a plate, 442 K against 345 K, and the casing's wall reaches 430 K against 335 K. The heat is from the ends of the sites. It is highest in the middle of the deployment, at 6.4 months, where the plate remembers one site at the next and the controller answers with more slip. The warm radiators of Chapter 14 (0.75 m2 for each meter of ring, sized for 382 W on a meter) would see up to 1,300 W on a meter. The plate stays under its 500 K limit, and the limit never binds.

**The ways back to about a year.** By the field calculation at the end of the deployment, where the coil's 100 kV limits the thrust, and by a run where one was made:

| Change | Thrust of a LIM at the end | Heat in its plate there | Deployment | Cost in mass |
|---|---|---|---|---|
| Aluminium plate, nothing else | 269 N at 25 m/s of slip | 90 kW | 523 days (run) | The plates are lighter: 1,296 kg on each meter of cable against 1,872 kg |
| **LIMs 350 m of every 500 m** | 371 N | 86 kW | Not run; between 523 and 360 | Stator tape 6.1 kg on each meter of ring against 5.2, and a sixth more coil, cryostat and inverter |
| **LIMs 400 m of every 500 m** | 489 N | 77 kW | **360 days (run)** | Tape 6.9 kg/m; a third more coil, cryostat and inverter |
| **LIMs 500 m of every 500 m, no gaps** | 783 N | 20 kW | **328 days (run)** | Tape 8.7 kg/m; two thirds more coil, cryostat and inverter |
| More current: 140 turns, 145.6 A at 100 kV | 373 N | 125 kW | 592 days (run): worse | Tape 4.4 kg/m |
| More current: 120 turns, 183.1 A | 434 N | 145 kW | Not run | Tape 3.8 kg/m |
| A plate 1.6 m wide | 462 N at 17.5 m/s | 107 kW | Not run | Plates 1,728 kg/m of cable |
| A plate 2.0 m wide, as wide as the coil | 706 N at 15 m/s | 125 kW | Not run | Plates 2,160 kg/m of cable |
| A plate 100 mm thick | 244 N at 47.5 m/s | 95 kW | Not run | Plates 648 kg/m of cable |
| A plate 300 mm thick | 291 N at 17.5 m/s | 99 kW | Not run | Plates 1,944 kg/m of cable |
| A copper plate | 270 N | 71 kW | Not run | Plates 4,301 kg/m of cable |
| Titanium aluminide, no gaps, slip of 800 m/s | 783 N | 627 kW | Not run | Tape 8.7 kg/m. The plate cannot take the heat |

What this says:

- **Longer LIMs are the way back.** With aluminium plates and LIMs 400 m long the deployment is 360 days, a week shorter than the book's. With no gaps it is 328 days. In both the site's 12 MW is what limits the LIMs for nearly the whole deployment, not the LIMs themselves, so more LIM than 400 m buys little: the deployment is short of power, not of thrust.
- **Closing the gaps takes the ends' heat away.** With no gaps the plate takes 14 kW at the end, as the book has it. With 400 m it takes 89 kW.
- **Fewer turns do not help.** A coil of 140 turns has more thrust at the end and less at the start, where the tape's 183 A limits it, and the deployment is longer.
- **A wider plate is worth as much as longer LIMs,** because a narrow plate's thrust goes as the cube of its width. A plate as wide as the coil gives 706 N at the end. It is on the cable, where a kilogram costs more than on the casing. I did not run it.
- **The plate's thickness hardly matters.** 100 mm of aluminium gives 244 N where 200 mm gives 269 N, at half the mass.
- **A different slip does not rescue the plate as built.** It gives the same peak thrust as aluminium at thirty times the slip and thirty times the heat.
- **A different pole pitch** was not run. The plate's best slip goes with the pole pitch, so a much shorter pole pitch would suit titanium aluminide better, with a higher frequency and voltage in the coil.

**The cost on the casing.** Table 16.1 has 5.2 kg on each meter of ring for the LIMs' tape, and leaves the LIMs' cryostats, inverters and controls uncounted inside "about 9,000 kg/m". LIMs 400 m long add 1.7 kg/m of tape and a third to whatever those are. The plates are on the cable: aluminium takes 576 kg off each meter of it, and the runs above have that in (the cable's hardware is 10,110 kg/m in place of 10,686).

**What it does to the cold load and the solar power.** With aluminium and LIMs 400 m long: cold load of a site at most 35.8 kW against the book's 33.3 kW, compressors 2.98 MW against 2.77 MW, the cryogenic radiator 5.8 m wide against 5.4 m. The site's power is the same 12 MW, so the solar panels are the same, and they work at the cap from day 58 to the end where the book has day 85 to day 301. The warm side is what changes: the casing's wall reaches 396 K on the first day against 335 K.

### 2. Section 11.6's brake

Log: `partB2_brake_and_shapes.txt`. FORMULA W8, and round 39's Y1 for the casing's sliding.

**What the LIMs have** when the ring is deployed, with the coil at its 100 kV (104.8 A) and the cable passing at 8,847 m/s. A LIM that brakes has the ends' drag on its side, so it has more than one that drives:

| | A LIM drives with | All of them | Heat in a plate | A LIM brakes with | All of them |
|---|---|---|---|---|---|
| The model (the book) | 402 N at 36.7 m/s of slip | 71.5 MN | 14.7 kW | 409 N | 72.7 MN |
| The model's loop stepped in time (round 39) | 241 N | 42.9 MN | 16.3 kW | 243 N | 43.2 MN |
| Field calculation, the plate as built, slip to 200 m/s | 74 N at 200 m/s | **13.2 MN** | 531 kW | 188 N | 33.5 MN |
| The same with the slip let go to 1,000 m/s | 209 N at 800 m/s | 37.2 MN | 724 kW | 324 N | 57.7 MN |
| Field calculation, an aluminium plate | 269 N at 25 m/s | **47.8 MN** | 90 kW | 287 N | 51.1 MN |

So the book's "71 MN of the LIMs" is 13 MN for the plate as built, inside the controller's 5 to 200 m/s of slip, and 48 MN for an aluminium plate. Round 39's 43 MN was close to what aluminium gives, and for the reason given in Part A.

**The brake needs 27.2 MN one way while the launch pushes, and 39.8 MN the other way while the sled is braked** (round 39). One design launch from a ring at rest, the LIMs at the critical rate inside what they have:

| | LIMs' limit on each meter of ring | Casing goes out | Back within 10% | Back within 1% | Left after 10.6 h | LIMs while the launch pushes / while the sled is braked | Power each way |
|---|---|---|---|---|---|---|---|
| The model (the book) | 1.607 N/m | 1,091 m | 9.8 h | 15.0 h | 79 m | 27.2 / 39.8 MN | 240 / 352 GW |
| Round 39's loop | 0.964 N/m | 1,091 m | 9.8 h | 15.0 h | 79 m | 27.2 / 39.8 MN | 240 / 352 GW |
| An aluminium plate | 1.074 N/m | 1,091 m | 9.8 h | 15.0 h | 79 m | 27.2 / 39.8 MN | 240 / 352 GW |
| The plate as built, slip to 1,000 m/s | 0.836 N/m | 1,091 m | 9.8 h | 15.0 h | 80 m | 27.2 / 37.2 MN | 240 / 329 GW |
| The plate as built, slip to 200 m/s | 0.296 N/m | 1,713 m | 13.1 h | 17.6 h | 567 m | 13.2 / 13.2 MN | 116 / 116 GW |

The limit taken is the smaller of driving and braking, which is on the safe side.

- **With an aluminium plate Section 11.6 stands as written.** The margin is 1.76 while the launch pushes (47.8 MN against 27.2) and 1.28 while the sled is braked (51.1 against 39.8). The book's own margins were 2.6 and 1.8.
- **With the plate as built it does not.** The casing goes 1.7 km out in place of 1.1 km and is still 570 m out when the next launch of a two-a-day schedule begins. That is with the LIMs running at 200 m/s of slip and 531 kW of heat in each plate.

**The heat of the brake.** Round 39 had 14.0 TJ in the plates for one launch from rest, by the model's thrust times slip. With an aluminium plate the plate's heat at full force is 90 kW against the model's 14.7 kW, six times as much, and nearly all of it is from the ends of the sites, which goes with the force. So the brake leaves about 85 TJ in the plates for a launch from rest, and about 23 TJ for each launch of a steady day, against the launch's 4,612 TJ. Section 9.9's "small" still holds, but the figure is six times larger. This is a ratio taken from Part A and not a new run.

### 3. The LIMs' work for the ring's shapes

Log: `partB3_ring_run_with_the_lower_limit.txt`. SIM: round 39's heaviest launch on the ring of 720 masses, run again with the LIMs' limit at every place set to what they have. That launch is the cargo launch at 30 km/s with the launch lines, round 36's even zone and 48 holding stations. The LIMs brake the casing's sliding at the critical rate and hold each stretch of casing at its place.

Rounds 33 to 39 took that limit as 1.605 N on each meter of ring, the model's figure. With an aluminium plate it is 1.074 N/m. With the plate as built it is 0.296 N/m.

| | Round 39's run, limit 1.605 N/m | Aluminium plate, limit 1.074 N/m | The plate as built, limit 0.296 N/m |
|---|---|---|---|
| Mean radius at the release | +13.78 m | +13.78 m | +9.01 m |
| Off-center, oval | 14.21 m, 8.72 m | 14.21 m, 8.72 m | 14.26 m, 8.98 m |
| Cable's tension | +54.5 MN | +54.5 MN | +35.6 MN |
| Casing from its circle 5 s before the release | 18.8 m inside to 26.1 m outside | 18.8 m inside to 26.1 m outside | 22.7 m inside to 22.2 m outside |
| Gap error away from the sleds: before, around and after the release | 2.8, 28.8, 14.0 mm | 2.8, 28.5, 15.2 mm | 55.4, 43.1, 41.3 mm |
| Casing off its planned height, away from the sleds | 46 mm | 76 mm | 4.6 m |
| Casing along the ring | 1,091 m west | 1,091 m west | 2,054 m west, then 382 m east |
| LIMs on the casing as a whole: launch, braking | 27.2, 39.5 MN | 27.2, 39.5 MN | 12.0, 12.6 MN |
| LIMs at one place, at the most | 1.605 N/m (at the limit) | 1.074 N/m (at the limit) | 0.296 N/m (at the limit) |
| LIMs drive, brake | 241, 352 GW | 241, 352 GW | 107, 112 GW |

**With an aluminium plate the launch still fits.** The ring at the release, the gap, the casing's travel and the LIMs' power are the same to three figures. The LIMs reach their limit at some place in both runs. What the lower limit costs is that the casing sits 76 mm off its planned height, away from the sleds, against 46 mm. The gap's own error is unchanged, because the bearing follows the casing.

**With the plate as built it does not fit.** The LIMs have 13 MN where the brake asks for 27 and 40 MN. The casing goes 2,054 m along the ring in place of 1,091 m and swings 382 m past its place on the way back. The gap error away from the sleds is 41 to 55 mm through the whole launch, against 3 mm before the release and 29 mm around it. The casing ends up 4.6 m off its planned height. That run is the arrangement being ruled out: the plate as built with the LIMs at 200 m/s of slip.

**Does anything in rounds 33 to 39 change?**

- **With an aluminium plate, no finding changes.** The limit of 1.605 N/m in those rounds becomes 1.07 N/m. Round 36 found that the LIMs' hold at a tenth of its stiffness gives the same gap with 0.62 N/m at the most, so the shapes' work has room. Round 39's day of seven launches and its two launches 10.6 hours apart were not run again; their brake needs 15 to 40 MN and the LIMs have 48 MN.
- **Round 39's own Part B, "0.60 of the model" and "42.8 MN",** is right in kind and close in size for aluminium (0.64 to 0.67, and 47.8 MN driving). Its heat, "1.84 times thrust times slip", is too low: the field calculation has 6 times the model's heat at the end, because the loop of round 39 had no ends.
- **With the plate as built, the LIMs cannot do what rounds 36 and 39 ask of them** at the design's slip, and the deployment that puts the ring there does not happen either. So the question does not come up before the plate is changed.

### 4. Every figure of Chapters 9, 11, 14 and 16 that rests on the LIM's thrust or its plate heat

These are the book checks of this round. "Old" is what the book has, from the model. "As built" is the field calculation for the titanium aluminide plate of Table 9.1. "Aluminium" is the field calculation for an aluminium plate of the same size, with the LIMs as they are (300 m of every 500 m) unless it says otherwise, and its deployment figures are from the run of `lim_simulation.py --model=4`. Nothing was edited.

**Chapter 9**

| # | Where | Old | As built | Aluminium |
|---|---|---|---|---|
| 1 | Section 9.2: the plate "of γ-TiAl ... matches the operating frequencies of the LIM"; "the optimum is an impedance match" | The match is at 37 m/s of slip | The plate's match is at about 730 m/s of slip. At 37 m/s it gives a ninth of the model's thrust | The match is at 25 to 37 m/s |
| 2 | Section 9.2: "A plate of pure aluminum ... would be too conductive ... Deployment with an aluminum plate would take many times longer" | | The reverse holds | 523 days |
| 3 | Table 9.1 and Sections 9.5, 9.6, 16.6, Summary: the plate "chosen for impedance matching" | | Does not hold | |
| 4 | Table 9.1: "Deployment time 368 days at 12 MW" (also Table 9.2, Table 9.3, Table 16.2, Section 16.6) | 368 days | At least 2,900 days with the slip to 200 m/s; the run did not reach the end | 523 days; 360 with LIMs 400 m long, 328 with no gaps |
| 5 | Table 9.1: "Peak thrust of each LIM about 1,230 N"; Table 9.2: "1,230 N, at one month; 401 N at the end"; Table 16.2: 1.23 kN | 1,230 N and 401 N | 74 N at the end, at 200 m/s of slip | 826 N and 264 N |
| 6 | Section 9.6: "At the peak it adds up to 218 MN around the ring" | 218 MN | | 147 MN |
| 7 | Table 9.1: "Slip speed, wave over plate 5 to 200 m/s"; "Slip 0.4% at the end"; Section 9.1: "by the end of deployment the slip is under half a percent" | 36.7 m/s at the end | The plate wants 700 to 800 m/s, 8 to 9% | 25 to 42 m/s, 0.3 to 0.5% |
| 8 | Table 9.2: "Peak eddy current heating per LIM 95 kW, on the first day"; Table 16.2 | 95 kW | 531 kW at the end | 301 kW, at 6.4 months (211 kW on the first day with LIMs 400 m long) |
| 9 | Table 9.2: "Peak cable temperature 345 K, on the first day, settling near 262 K"; Sections 9.4, 9.6; Figure 14.1 | 345 K, then 262 K | | 442 K at the most |
| 10 | Section 9.6: "The heat lost in the plate is the thrust times the slip speed ... 99.6% of that power becomes thrust" | 14.7 kW for a LIM at the end | Not so for LIMs with gaps: the ends of every site leave heat. 506 kW at the end | 113 kW at the end in the run; 95% of the power becomes thrust |
| 11 | Section 9.6: the controller's four limits, with the plate "below 500 K" | Never near it | | 442 K |
| 12 | Table 9.2: site power "12 MW from day 85 to day 301, then falling to 10.6 MW" and "Peak thrust power per LIM 4.0 MW, at ten months" | | | From the run's log |
| 13 | Table 9.3 and Section 9.7: thrust and days by the number of turns (150 to 208) | 401 N at 165 turns, 253 N at 208 | | 269 N at 165 turns, 373 N at 140, 434 N at 120, at the end |
| 14 | Section 9.7: "The thrust of a LIM grows as the square of its ampere-turns" | | Still true | Still true |
| 15 | Section 9.8: four and six LIMs a site ("136 N at the end", plates at 404 and 447 K, cryogenic plant 4.1 to 5.1 MW) | | Not run again | Not run again |
| 16 | Section 9.11: "A LIM stator gets continuous three-phase AC at a frequency set by the speed of the cable past the casing", against the LSM whose "phase must also be locked" | Each site on its own | The sites have to run as one wave around the ring, in phase to about 0.1 rad (0.4 ms, 3 m). Out of step there is no thrust | The same |
| 17 | Section 9.9: "30 to 40 GW passing each way ... losses of the motors, which are about a third of the power that passes" | | | The plate's part of the loss is six times larger; not worked through |
| 18 | Section 9.9 (and Section 11.6): "they drive the cable with up to 240 GW ... take up to 352 GW" | 240 and 352 GW | 116 and 116 GW | 240 and 352 GW |

**Chapter 11**

| # | Where | Old | As built | Aluminium |
|---|---|---|---|---|
| 19 | Section 11.3: "against the 71 MN of the LIMs"; Section 11.6: "27 MN of the 71 MN they have"; "more than the 71 MN they have" | 71 MN | 13 MN driving, 34 MN braking | 48 MN driving, 51 MN braking |
| 20 | Section 11.6: "up to 27 MN ... and with up to 40 MN while the sled is braked" | Margins 2.6 and 1.8 | Not met: the LIMs have 13 MN | Met, with margins 1.76 and 1.28 |
| 21 | Section 11.6: "1.1 km out ... farthest 3.3 hours ... back within 1% after 15 hours" | | 1.7 km, 13 h to within 10%, 17.6 h to within 1% | As the book |
| 22 | Section 11.6: "passing it to the cable at 8,847 m/s would take 737 GW" | Arithmetic | Stands | Stands |
| 23 | Section 11.6 and Table 3.2: "the whole ring about 14 m larger in radius at the release" | 13.8 m | | See Part B3 |

**Chapter 14**

| # | Where | Old | As built | Aluminium |
|---|---|---|---|---|
| 24 | Table 14.1: "Eddy currents in the reaction plates ... 191 kW ... 44 kW" for a site | 191 kW on the first day | | 603 kW at the most |
| 25 | Section 14.4: "29 kW per site at the end of the deployment (401 N for each LIM and 0.4% of slip)" | 29 kW | 1,010 kW | 226 kW in the run (185 kW with the plate at 250 K) |
| 26 | Table 14.3: "Eddy current heat from the LIMs 59 W/m ... 382 W/m"; "Casing wall temperature 254 K ... 335 K"; warm radiators of 0.75 m2 for each meter of ring | 59 W/m at the end, 382 W/m at the most | | Up to 1,300 W/m and a wall at 430 K (940 W/m and 396 K with LIMs 400 m long) |
| 27 | Table 14.2: cold-side load 33.3 kW, compressor 3.14 MW, radiator 5.40 m at the peak | | | 38.0 kW and 3.16 MW from the run |
| 28 | Figure 14.1 and Section 14.2: the cable at 345, 291, 310, 278 and 261 K through the deployment | | | From the run's log |

**Chapter 16**

| # | Where | Old | As built | Aluminium |
|---|---|---|---|---|
| 29 | Section 16.6: "The LIM reaction plate is 200 mm thick for the impedance match of Chapter 9 ... Halved to 100 mm it takes 936 kg/m off a cable ... 1.8 times the eddy heating" | | Not a match at any thickness | Thickness matters little: 244, 269 and 291 N at the end for 100, 200 and 300 mm |
| 30 | Table 16.2 and Table 16.1's caption: "LIM reaction plates: two 200 mm, 1,872 kg/m", in the cable's 10,686 kg/m of hardware | 1,872 kg/m | | 1,296 kg/m at 200 mm, 648 kg/m at 100 mm |
| 31 | Table 16.1: "LIM stator tape, two LIMs per 500 m site: 5.2 kg/m" | 5.2 kg/m | | 6.9 kg/m with LIMs 400 m long, 8.7 kg/m with no gaps |
| 32 | Section 16.6: "A tonne on every meter of casing costs a month of deployment" and the 187-day case | From the model | | Not run again |

**In the repository, not in the book**

33. `lim_physics.calc_thrust_model1` takes the eddy loop as wide as the coil (`W_COIL`, 2.0 m). The plate is `W_PLATE`, 1.2 m, which the model uses only for the plate's mass and warming.
34. Round 39's "0.60" and "42.8 MN" are right for a plate whose currents last, and they are close to this round's aluminium figures (0.635 to 0.67, and 47.8 MN). For the plate as built they do not hold.
35. Rounds 33 to 39 took the LIMs' limit as 1.605 N/m at every place. It is 1.07 N/m with an aluminium plate and 0.30 N/m with the plate as built.

## What was not run, and what is not shown

1. **A field calculation in three dimensions, or any measurement.** The plate is solved in its own cross-section, which its shape allows, and the two limits of its answer are textbook results. The ends of a LIM, where the currents turn around, are taken as sudden. Nothing here has been set against a test of a linear induction motor, and I found no published treatment of a long row of stators in step.
2. **The field of the real winding.** The wave's size at the plate is the model's own formula, taken as even across the plate. A winding of three pole pitches also makes a part of its field that stands still in the casing. In the plate's frame that part alternates at 44 Hz. It would add heat and drag, and it is not in.
3. **The other conductors.** The cable beside the plate, the levitation plates, the casing wall. A plate of aluminium beside a cable of carbon fibre is also a question of how it is fixed and how it stretches with the cable. Not looked at.
4. **An aluminium plate as a design.** Part B takes an aluminium plate of the same size as the titanium aluminide one because that is the smallest change. The best width and thickness, an alloy in place of pure aluminium, a plate of copper on steel: none of that was searched. The plate's strength and its temperature limit as aluminium were not checked; the deployment runs give its temperature.
5. **Other pole pitches.** The brief lists "a different pole pitch". The table is made for 100 m only. A shorter pole pitch would suit the plate as built better (its best slip speed goes with the pole pitch), but it changes the coils, the voltage and the frequency. Not run.
6. **The braking LIM in the deployment tool.** Thrust model 4 is used for driving in `lim_simulation.py`. The brake's figures in Part B2 are from the field calculation directly.
7. **Round 39's ring runs again.** The lunar ring's LIMs (round 38) and the factory's (rounds 32 and 33) were not looked at. Rounds 33 to 39 took the LIMs' limit as 1.605 N/m; Part B3 has one launch again with the lower limits, and the day of seven launches was not run again.
8. **The start of the deployment.** Below about 30 m/s of relative speed the ends of a LIM matter little and the result depends on the 2 m over which I let the field come up. The deployment spends its first hours there.
9. **A second day, the 8 MW case, four and six LIMs a site** (Section 9.8) were not run with the new model.

## Every assumed figure

| Figure | Value | What it does |
|---|---|---|
| The wave's field at the plate | The model's own, 0.01425 T at 104.8 A and 165 turns | Every thrust and heat goes as its square |
| Even across the plate's width | Yes | The coil is 2.0 m wide and the plate 1.2 m |
| Length over which a LIM's field comes up and goes down at its ends | 2 m | Nothing at speed (0.5 to 20 m: -34 to -28 N at 8,847 m/s). At 30 m/s it changes the sign: -49 to +29 N |
| The plate's temperature in Parts A and B2 | 250 K, as round 39 | The times go as one over the resistivity. The deployment runs carry the temperature themselves |
| The plate's resistivity | `lim_config.py`: titanium aluminide 7.5 x 10^-7 ohm m at 293 K, +0.12% a kelvin; aluminium 2.65 x 10^-8, +0.37% a kelvin | As above |
| An aluminium plate | The same 1.2 m by 0.2 m | Not searched for the best |
| Slip the controller may use | 5 to 200 m/s, Table 9.1 | One run lets it go to 1,000 m/s |
| Round 39's figures taken as constants | Thrust x 0.60, heat 1.84 x thrust x slip | They vary with speed (0.85 to 0.44 and 1.0 to 2.45 in round 39's own table). Used for one run only |
| The cut of the plate | 40 by 6 filaments | 60 by 8 gives 43.4 ms for 43.5 |
| The brake's limit both ways | The smaller of driving and braking | A braking LIM has more; the formula takes one limit |

## References

- J. Duncan, "Linear induction motor-equivalent-circuit model", IEE Proceedings B (Electric Power Applications) 130(1), 51-57 (1983). The record is confirmed; the paper was not read. Its formulas are as these three restate them:
- Zare Bazghaleh, Naghashan, Mahmoudimanesh and Meshkatoddini, "Effective Design Parameters on the End Effect in Single-Sided Linear Induction Motors", World Academy of Science, Engineering and Technology, International Journal of Electrical and Computer Engineering 4(4), 701-706 (2010).
- Satvati and Vaez-Zadeh, "End-Effect Compensation in Linear Induction Motor Drives", Journal of Power Electronics 11(5), 697 (2011).
- Heidari and others, "A Modified Dynamic Model of Single-Sided Linear Induction Motors Considering Longitudinal and Transversal Effects", Electronics 10(8), 933 (2021).
- S. Yamamura, Theory of Linear Induction Motors, Wiley, 1972 (second edition 1979). Not read. Quoted through Amiri and Mendrela, "Induction Motors with Rotor Helical Motion", in Induction Motors: Modelling and Control, IntechOpen, 2012.
- M. Poloujadoff, The Theory of Linear Induction Machinery, Clarendon Press, Oxford, 1980. Not read.
- I. Boldea and S. A. Nasar, Linear Motion Electromagnetic Devices, Taylor and Francis, 2001. Not read. Quoted through Shiri and Shoulaie, Journal of Electrical Engineering and Technology 8(3), 581-587 (2013).
- E. R. Laithwaite, "The Goodness of a Machine", Electronics and Power 11(3), 101-103 (1965). Record only.
- Zhang, Luo, Liu, Zhuang and Ma, "Analysis of the traction forces of two adjacent linear induction motors", Scientific Reports 14, 26760 (2024).

First names are left out where the lookup did not give them. These go to the reference list on pauldejong.com if any of this reaches the book.

## Files

- `tools/round41_lim_thrust.py`: the tool. Parts A1, A2, A3, A4, B1, B1W, B2, B3; TABLE makes the table, RUN and RUNQ make the deployment runs, RING the ring runs.
- `docs/round41_derivations_2026-12.md`: formulas W1 to W8.
- `data/lim_plate_field_round41.json`: the table that thrust model 4 reads (kept in the repository).
- `runs/round41_logs/`: `partA1_field_calculation.txt`, `partA2_end_effect_literature.txt`, `partA3_what_the_formula_assumes.txt`, `partA4_sites_in_step.txt`, `partB1_deployment.txt`, `partB1_ways_back.txt`, `partB2_brake_and_shapes.txt`, `partB3_ring_run_with_the_lower_limit.txt`, a `.json` beside each, a folder `deploy_*` for each deployment run, and `run_cargo_cap_*.pkl` for the ring runs.

**Changed files that existed before**, all so that nothing changes unless the new setting is asked for:

- `lim_physics.py`: thrust model 4 (`calc_thrust_model4`, `field_plate`), `calc_plate_heat`, and an optional `v_rel` in `optimal_slip_speed`.
- `lim_simulation.py`: accepts `--model=4`; asks `calc_plate_heat` for the plate's heat (for models 1 to 3 that is thrust times slip, as before); for model 4 finds the best slip for the plate's speed.
- `lim_config.py`: `PLATE_HEAT_FACTOR = 1.0`, and two entries in the parameter dictionary.
- `docs/LIM_README.md`, `README.md`, `data/README.md`, `docs/CHAPTER_MAP.md`: one entry each.

**The default is unchanged.** The book's design run was made before these changes and after them: 368.0 days both times, and `rising_radius_summary.json`, `rising_radius_daily.csv` and `rising_radius_deployment_tension.csv` are the same byte for byte. `tests/test_reference_values.py`: 32 passed, 11 skipped.

Nothing in `Vol_III` was edited.
