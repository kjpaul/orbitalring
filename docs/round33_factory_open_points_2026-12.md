# Round 33: the factory on the ring, the open points and Paul's adjustments (2026-12-10)

Report only. Nothing was written to the book and nothing was written into `Vol_III`. The rules of round 32 stand: the models are the particle models of `tools/round32_sim.py`, extended for this round (a following law for the fine straight stretch, a reference that moves, loads that travel). Nothing was taken from rounds 26 to 31 or from the launch loop papers. The runs are in `tools/round33_factory.py`, the formulas in `tools/round33_modes.py`, the logs in `runs/round33_logs/`, the figures in `docs/round33_figures/`. Every formula that is used for a check or to choose a setting is derived in `docs/round33_derivations_2026-12.md` (R1 to R11, continuing round 32's D1 to D9). No default of any existing tool was changed.

Each result is marked SIM (simulated in time), FORMULA (derived in the derivations file) or ASSUMED.

## The plain answer

**Does the ring carry a factory with the gap inside its limits?** For a factory that stands on the ring and whose weight changes over hours: yes, in every model of this round. With a 5,000 t spacecraft on 124 m of casing the gap error is 0.1 mm at the load (fine model, SIM) and 1 to 3 mm everywhere else on the ring (ring model, SIM). The limit is 15 mm. The same holds with six spacecraft, with 2 to 24 loads at even and uneven places, and through a build in which the loads are uneven for a time. Over 30 days nothing drifts, with one spacecraft or with six: the gap error away from the loads stays at 1.3 to 1.5 mm, the casing keeps the shape the formula gives, and the line stations pull 0.08 to 0.09 MN (Part G). The first six-spacecraft run of Part G was stepped at 0.10 s to save computing and shows a ripple of 3 to 6 mm in the gap. The same case at 0.08 s and 0.05 s does not have it, so the ripple belongs to that step and not to the ring.

It holds on three conditions.

1. **The controllers are told ahead where the ring will stand.** A ring with one spacecraft on it does not stay on its circle. The casing stands 16 m outside the circle at the load and 9 m inside it on the far side, and the cable has a corner of 5.3 microradians at the load. Both can be worked out from the weight and the place of each load. If the levitation controllers hold to a flat line the gap is lost (90 mm of error 40 km past the load). If the lines hold the old circle each station has to pull 10 MN. With the worked-out shape in both, the stations pull 0.2 MN.
2. **Weight comes on and goes off over hours.** Over 6 hours the gap error away from the load is 5 mm, over one hour 24 mm, over ten minutes 174 mm, and over one minute the gap is lost. A ring model twice as fine gives the same figures. This is the limit of controllers that assume the ring is standing where its loads put it. The cable needs several laps of 84 minutes to bring the ring there.
3. **The vertical lines are there**, and their controller is set inside a window that is not wide (Part C, item 5).

**What is not shown, and matters for the answer.** No run of this round has a moving load on the ring. Part D shows one sled pass on a straight stretch, and its main finding is that the cable does not come back after the sled: it takes the sled's whole impulse and carries it away around the ring. What the ring does with a whole launch (7.0e12 N s outward, FORMULA) is open. So is a load that arrives or leaves at once. So "the ring carries a factory" is shown, and "a sled is launched past the factory" is not.

**What the arrangement consists of** is in the list that follows this answer. Nothing in it changes a magnet, a coil, a line or the casing. It is what the controllers are told to do, what they have to be told, one measurement that the book does not have (the casing's height all around the ring), and one rule for the factory (weight changes over hours).

**What topping up changes.** The calculation and the simulated rise agree: a cable sized so that the ring needs the last 1.24% of its angular momentum from the ground does rise to 700 km when the LIMs push against lines. Three things come with it.

- The cable is a fifth heavier (125,691 kg/m, the October 2026 column), and the ring 6,124 Mt in place of 5,140.
- The lines are attached at 666.7 km with the cable at 10.09 GPa, and the ring then rises the last 33.3 km on the push. The stress at 700 km is 12.5 GPa as before, because stress and altitude are tied by the cable's stretch. This is where the adjustment meets the ruling that the ring is not attached before the deployment ends.
- The reaction lines carry the push: 36 MN for six months or 218 MN for 30 days.

What it buys is less than hoped. The October cable sits exactly on the edge where the straight cable and casing are neutral, and on the ring that buys nothing this model can show: the bearing still has to be of the kind that does not copy every move, and the lines are still needed. A cable 1% above the edge does buy something: every shape shorter than 3,400 km then keeps itself with a casing that simply follows the cable. That cable is 46% heavier than the present one. The present cable cannot be topped up to the edge without rising to 743 km and giving up a fifth of its factor of safety.

**Paul's six statements, one by one.**

1. *The gap is a tool.* For a standing load there is nothing for it to do: with the support commanded under the load and the corner in the reference the gap error is 0.09 mm. Tracks ahead of and behind the load do not lower that. They lower the force under the load only if the casing has a truss of about 2e14 N m^2, and then 10 mm of gap is worth 150 kN/m. For the sled the plan of Section 7.7 does use the gap, up to 15.3 mm at 30 km/s (Part A item 3, Part D).
2. *The shortfall is topped up from the ground.* It works as calculated. See above and Part B.
3. *The lines are back.* Yes, and they are needed: without them the 12 longest shapes of the ring grow. With their reference on the standing shape they pull 0.2 MN, not the 15 to 26 MN of round 32 (Part C).
4. *All loads arrive suddenly from the cable's view.* True, and for a standing load it does no harm. Each piece of cable is under the spacecraft for 14 ms and leaves turned by 5.33 microradians, the formula's value to five figures. That is a corner that stands still, and the casing can be told to stand in it. What hurts is a load that is sudden in time (Parts A and E).
5. *Heat or delayed motion.* Delayed motion, all of it. A pass at 30 km/s puts 230 MJ into the sideways motion of the cable and casing. The heat in the cable is joules to a kilojoule (Part D).
6. *Sound in the cable, and the factory spread out.* A bend travels along the cable at 2,568 m/s and a stretch at 16,440 m/s. Every load passes over the cable faster than a bend can travel, so the cable that arrives under a load has not heard of it. The speed across the fibers is not known. Spreading the factory over kilometers does not change the cable's turn or the ring's shape. It buys force for each meter (27% of the support tracks' cap over 1 km, against 84%) and time under the load (Part A item 5, Part D items 4 and 5).

## What the arrangement adds to the book's hardware

In words, piece by piece. Nothing here changes a magnet, a coil, a line or the casing. Almost all of it is what the controllers are told to do and what they have to be told.

1. **The levitation controllers hold the casing to a shape, not to a flat line.** The shape has three parts. The first is where the whole ring stands under its loads: with one spacecraft the casing stands 16 m outside the design circle at the load and 9 m inside on the far side. This part is worked out ahead from the weight and place of every load. The second is the corner at each load, 5.3 microradians for a spacecraft, worked out the same way. The third is a slow trim from the measured gap that takes out what the first two got wrong. To do this each controller needs the weight on its stretch of casing to a few percent, and the cable's shape smoothed over a few kilometers to either side, so neighboring controllers have to talk to each other.
2. **The casing does not copy every move of the cable.** For shapes shorter than about 3,400 km it is asked to make two thirds of the cable's move (round 32). For the longer shapes it copies fully, and the lines hold those.
3. **The two casing support tracks carry the load, slowly and by command.** A spacecraft on 124 m takes them to 84% of their cap. The four compensation tracks have nothing to do for a standing load and are free for the sleds.
4. **The vertical lines are back, at 24 to 48 stations, with their spools on the ground.** They do not hold the casing to the old circle. Each station's controller holds the casing to the standing shape of item 1 with a weak spring, and brakes any shape that travels along the ring. The pull at a station changes by 0.1 to 0.35 MN with 48 stations and 0.44 MN with 24, which is a few percent of what a station of five lines carries. The spools reel a few hundred meters over the hours in which a load comes on, and up to about 2 m/s when they brake. The spring and the brake of this controller have to be set inside a window that is not wide (Part C, item 5).
5. **A measurement of the casing's height, all around the ring.** To about a millimeter, every 10 to 30 seconds, at 60 places or more (more places than stations). The controller of the lines also has to know the delay of each line (41 s for 700 km) and allow for it. How that height is measured is not settled.
6. **The LIMs hold the casing along the ring**, as in round 32, using 0.2 to 0.5 N/m of their 1.6 N/m.
7. **A rule for the factory: weight comes on and goes off over hours.** Six hours or more for a whole spacecraft with this arrangement. Faster needs something this round did not build (Part E).
8. **For the sleds, the tracks commanded ahead as in Section 7.7, and one thing more:** a prediction of where the cable goes after the sled has passed, good to about 1% (Part D).
9. **If the ring is topped up from the ground (Paul's second statement):** a cable a fifth heavier, the lines attached when the ring is at 667 km and the cable at 10.1 GPa, and the reaction lines carrying 36 MN for six months or 218 MN for 30 days while the LIMs push. This is a change to the deployment and needs Paul's ruling (Part B, item 5).

## The arrangement used on the ring, and the check that no shape grows

The ring runs of Parts A.4, B, C, E, F and G all use one arrangement. It is round 32's with the changes the brief asks for. The model ring is 720 cable masses and 720 casing masses (62 km apart), stepped at 0.08 s.

- **The bearing** follows round 32's law. For the shapes of 13 waves and more the casing is asked to stand at 1/1.5 of the cable's smoothed shape, with a rate time of 3 s. For the 12 longest shapes, which the lines hold, the casing is asked to copy the cable fully. The smoothing is 200 km (ASSUMED for the ring model; the fine model of Part A uses 2 to 20 km). The bearing's stiffness in the ring model is 3e4 N/m^2 (the real 1e7 N/m^2 is in the fine model; the ring model's step does not allow it, R11).
- **The bearing's reference is not flat.** It is the standing shape worked out ahead from the known loads (FORMULA R3), plus a slow trim driven by the measured gap.
- **The vertical lines** work on the shapes of 1 to 20 waves from 48 stations. Their spring is weak (1 N/m for each meter of ring and each meter of height) and its reference follows the standing shape over 12 hours (FORMULA R3). Their brake rides with the shapes at 7,928 m/s, the speed at which a shape of the locked pair travels along the casing, and it acts on the departure from the reference (R3).
- **The LIMs** hold the casing along the ring as in round 32, inside 1.605 N/m.

Growth of each shape, per 1,000 s (negative: the shape dies), from a start of 0.1 mm in every shape, 3 h (SIM, log `partR0_growth_of_shapes.txt`):

| | 1 wave | 2 | 4 | 8 | 12 | 16 | 20 | 24 | 40 | Largest gap error |
|---|---|---|---|---|---|---|---|---|---|---|
| The arrangement | -0.04 | -0.13 | -0.23 | -0.32 | -0.35 | -0.21 | -0.20 | -0.05 | -0.08 | 0.74 mm |
| Step 0.04 s | -0.04 | -0.13 | -0.24 | -0.32 | -0.35 | -0.22 | -0.21 | -0.05 | -0.07 | 0.74 mm |
| Step 0.10 s | -0.04 | -0.14 | -0.24 | -0.32 | -0.35 | -0.22 | -0.21 | -0.05 | -0.07 | 0.74 mm |
| 1,440 masses | -0.04 | -0.13 | -0.23 | -0.32 | -0.35 | -0.21 | -0.20 | -0.05 | -0.06 | 0.74 mm |
| Lines' reference fixed | -0.05 | -0.14 | -0.23 | -0.32 | -0.35 | -0.21 | -0.20 | -0.05 | -0.08 | 0.74 mm |

Every shape dies. The formula of `round33_modes.py` says the same for every shape from 1 to 40 waves (FORMULA R1: no eigenvalue with a positive real part). The table does not change with the step or with the number of masses. The arrangement does not run with a step of 0.12 s or more, because the law's rate term is then too fast for the step (R11), and the model then stops with numbers that are not finite. That is a limit of the stepping, not of the ring.

The slowest shape is the off-center one: it dies with a time constant of about 7 hours, and the lines' reference for it closes on the standing shape with a time constant of about 53 hours (28 hours for the mean radius; FORMULA R3). So a ring run needs days before it has settled, which is why the runs below are 2 days and 30 days long.

## Part A. The gap at the load

### 1 and 2. The fine straight stretch with the following law (SIM, log `partA1_gap_at_the_load.txt`)

The model: the cable as masses 20 m apart running at 8,847 m/s past a casing of 12,000 kg/m, 120 to 300 km of it, with the following law of round 32 (the casing is asked to stand at 1/1.5 of the cable's smoothed shape, rate time 1 s) and a bearing stiffness of 1e7 N/m for each meter and each meter of gap. The load stands on the casing and is put on over 5 to 15 s. Three loads: the spacecraft (39.6 MN on 124 m), the station of Section 3.2 (63.3 MN on 1 km) and the heavier station (69.7 MN on 100 m). The cable's turn at the load came out at 5.3347, 8.5274 and 9.3896 microradians, the formula's value to five figures in every run.

Gap error in millimeters once the stretch has settled, spacecraft:

| Smoothing length | Reference flat: at the load | within 10 km | 40 km after | Reference carries the known corner: at the load | anywhere |
|---|---|---|---|---|---|
| 2 km | 0.9 | 33.7 | 90.6 | 0.10 | 0.10 |
| 5 km | 1.5 | 32.1 | 90.5 | 0.09 | 0.09 |
| 10 km | 6.7 | 27.4 | 90.2 | 0.08 | 0.08 |
| 20 km | 19.8 | 19.8 | 87.8 | 0.08 | 0.08 |

For the two stations the flat reference gives 145 and 159 mm at 40 km, and the known corner 0.12 to 0.18 mm everywhere.

Three things follow.

- **With a flat reference the gap is lost, and not because of the smoothing.** A law that asks the casing to follow two thirds of the cable's shape leaves one third of the shape in the gap. Past the load the cable's path is a straight line going down at 5.3 microradians, so the error grows with the distance: 1.78 mm for each kilometer, plus 19.5 mm from the rate term (FORMULA R5: 90.6 mm at 40 km; SIM: 90.58 mm). The smoothing length only sets what happens within a few kilometers of the corner. Round 32 put its 62 to 145 mm down to the smoothing length. That reading was wrong. Most of it was this following shortfall on a shape that stands.
- **With the reference carrying the known corner the gap error is 0.1 mm**, at the load and everywhere else, for all four smoothing lengths and all three loads. The law then sees no shape at all: the casing bends through the corner with the cable. What is left is the casing's own bend over the load.
- **The reference has to be right at the corner itself.** A reference that slowly moves to where the casing stands (third option, in the log) removes the long error but leaves 1 mm at the load with 2 km of smoothing and 15 mm with 20 km, because it only sees the smoothed error. So the reference in the rest of this round is built from two parts: the corner worked out from the known load, and a slow trim driven by the measured gap itself.

The feedback part of the law's force is 0.02 kN/m or less once settled. The bearing's force is the feed-forward: the casing's weight and the load.

**The trim alone, with nothing worked out ahead (SIM, log `partA1b_gap_driven_reference.txt`).** The same runs with a flat reference to start with and the trim driven by the gap (shortened to 5 s so the run can show the end). The gap error ends at 0.001 to 0.1 mm at the load and within 10 km of it, for all three loads and all four smoothing lengths (0.25 to 0.44 mm at 40 km with 20 km of smoothing, still closing when the run ends). So the trim does find the corner by itself. But while it was finding it the gap error passed through 85 to 375 mm, because these loads were put on in 5 s. The trim is for what the model of the load gets wrong. The corner of a known load has to be given to the reference ahead.

**The assumed figures of the law, swept (SIM, log `partA1c_law_figures_swept.txt`, spacecraft, smoothing 5 km).** With the known corner in the reference the gap error stays between 0.08 and 0.10 mm for a bearing stiffness of 3e6 to 2e7 N/m^2, for a casing that copies 1/1.3 to 1/2 of the cable's shape, and for a rate time of 0.3 to 2 s. With a flat reference the same sweep moves the error at 40 km between 75 and 118 mm, as formula R5 says it should. What does matter is how well the load is known:

| The load the reference is built for | Gap error at the load | Within 10 km | 40 km after |
|---|---|---|---|
| right | 0.09 mm | 0.09 mm | 0.04 mm |
| 5% too small | 1.2 mm | 1.6 mm | 4.5 mm |
| 20% too small | 4.5 mm | 6.4 mm | 18.1 mm |

These are without the trim. The weight on a stretch of casing therefore has to be known to about a tenth, and the trim takes out the rest.

**How fast the load may come on.** In the runs with the known corner the loads were put on over 15 s, and during those seconds the gap error reached 50 to 124 mm tens of kilometers after the load. The reason is that the reference was raised everywhere at once, while the cable carries the new corner downstream at 8,847 m/s and reaches 60 km only 7 s later. This error goes with the rate at which the load comes on. The fine model was not run with a slow load (an hour of it is 4.5 million steps); the ring model of Part E simulates loads that come and go over a minute to a day.

### 3. The gap as a tool: what the tracks carry, and Paul's pattern

**What each pair of tracks carries (FORMULA from the book's ratings, with SIM for the law's part).** The bearing's force under a standing load is, almost to the last newton, the feed-forward: the casing's weight and the load. This is slow and known, and it is the job of the two casing support tracks.

| Load | Force for each meter under the load | With the casing's 95.0 kN/m | Share of the support pair's cap (491 kN/m) | Share of its rating (682 kN/m) |
|---|---|---|---|---|
| Spacecraft, 39.6 MN on 124 m | 319 kN/m | 414 kN/m | 84% | 61% |
| Station, 63.3 MN on 1 km | 63 kN/m | 158 kN/m | 32% | 23% |
| Station, 69.7 MN on 100 m | 697 kN/m | 792 kN/m | 161% | 116% |

The spacecraft fits. The heavy station on 100 m does not: it needs at least 176 m of casing to come under the cap (119 m to come under the rating).

The part of the force that the law adds by itself, the fast part that would fall to the compensation tracks with their 25 m coils and 10 ms rise, was 0.06 to 0.10 kN/m at its largest while the load came on and 0.02 kN/m or less once settled (SIM), against a rating of 574 kN/m for a compensation pair. So for a standing load the compensation tracks have nothing to do. They are free for the sled (Part D).

**Paul's pattern: tracks ahead of and behind the load share the work (SIM, log `partA3_pattern_ahead_and_behind.txt`).** The commanded support for the spacecraft was spread over 250 m and over 1 km around the 124 m on which it stands, and the reference was given the rounder corner that this pattern makes in the cable. The truss stiffness of the casing is ASSUMED and swept.

| Truss stiffness EI | Commanded pattern | Commanded under the load | The law adds | Real push under the load | Gap error at the load | Truss moment |
|---|---|---|---|---|---|---|
| none | under the load | 317 kN/m | 0 | 317 kN/m | 0.09 mm | 0 |
| none | 250 m | 158 | 158 | 317 | 10.7 mm | 0 |
| none | 1 km | 40 | 277 | 317 | 19.1 mm | 0 |
| 2e12 N m^2 | 250 m | 158 | 130 | 289 | 11.7 mm | 24 MN m |
| 2e12 N m^2 | 1 km | 40 | 251 | 291 | 20.1 mm | 17 MN m |
| 2e14 N m^2 | 250 m | 158 | 40 | 199 | 3.4 mm | 231 MN m |
| 2e14 N m^2 | 1 km | 40 | 149 | 189 | 11.4 mm | 366 MN m |

The pattern does not lower the gap error. With the support commanded under the load and the corner in the reference, the gap error is already 0.09 mm, and there is nothing left to lower. What the pattern could buy is a lower force for each meter on the tracks under the load. It buys that only through a truss: without one the casing under the spacecraft still needs its 317 kN/m right there, the law supplies what the command left out, and it does so by letting the gap close by 11 to 19 mm (the law's stiffness is 1.5e7 N/m^2 here, so each 15 kN/m costs a millimeter). With a truss of 2e14 N m^2 the real push under the load falls from 317 to 199 kN/m, at the price of 3.4 mm of gap and a bending moment of 231 MN m in the casing. A truss of 2e12 N m^2 does almost nothing. I do not know what truss stiffness the casing can have; the book gives none.

So the gap as a tool works in this sense: 10 mm of gap is worth 150 kN/m of force that did not have to be commanded. For the spacecraft that is not needed, because it fits under the cap. For a load like the heavy station it is one of two ways to fit, the other being to spread the load itself (item 5).

### 4. The ring's shape and the fine model joined

No single model of this round has both the whole ring and 20 m spacing at the load. The join is made of three pieces, and it is an argument, not one run.

- **The corner of the fine model is the corner of the ring (FORMULA R3 and D2).** The ring's standing shapes under a point load fall off as 1/n^2: the shape of n waves is 11.6 m / n^2 for the spacecraft. A row of cosines with sizes A / n^2 adds up to a curve with a corner of pi A / R at the load. The ring's stiffness for a shape of many waves is 0.1500 N/m^2 for each n^2 (FORMULA R1 and R3), which gives a corner of 5.27 microradians. The fine model's turn is 5.33. The ring's figure is (m v^2 - T) / R^2 = 0.1482, which is the fine model's, plus 0.0018 that comes from the casing sliding along the ring on the tilted cable against the LIMs' hold (it goes as the casing's weight squared over the hold's stiffness; the fine model's casing cannot slide). So within the few hundred kilometers of the fine model the ring's standing shape is the fine model's shape to 1.2%: two straight runs that meet in that corner.
- **Away from the load the ring model holds the gap to about 1.3 mm (SIM, Part C item 1)**, with the casing standing 15.8 m off the old circle, with one load and with six, with late lines, and through the 12 hours in which the load comes on (2.6 mm at the most).
- **At the load the fine model holds the gap to 0.1 mm (SIM, item 1)** when the reference carries the corner.

The ring model itself shows 10.7 mm at the loaded mass. That figure is the model's and not the ring's: one mass stands for 62 km, so the whole corner sits in one mass and the 200 km smoothing cannot follow it. With 1,440 masses in place of 720 the same figure is 5.2 mm in place of 10.6 mm (SIM, logs `partCAL_standing_shape.txt` and `partCAL_1440_standing_shape.txt`). It halves when the spacing halves, and at the fine model's spacing the fine model's own 0.1 mm stands in for it.

Put together: with the reference carrying the standing shape of the ring and the corner at each load, the gap error is about 0.1 mm at the load and 1 to 3 mm elsewhere on the ring, against a limit of 15 mm. What the join leaves open is the load coming on in the fine model. The fine model put its loads on in seconds and saw 50 to 124 mm downstream while they came on (item 2); the ring model put them on over minutes to a day (Part E), but with masses 62 km apart.

### 5. The factory spread out (SIM with FORMULA beside it, log `partA5_factory_spread_out.txt`)

The same 39.6 MN spread over a longer stretch of casing, with square ends and with the force rising over a quarter of the length at each end.

| Length | Turn of the cable | Bow of the path across the load | Force under the load | Support pair with the casing's weight | Share of the cap | Time a piece of cable is under the load | Gap error, known corner | Gap error under the load, flat reference |
|---|---|---|---|---|---|---|---|---|
| 124 m | 5.3347 urad | 0.05 mm | 319 kN/m | 414 kN/m | 84% | 14 ms | 0.09 mm | 1.5 mm |
| 1 km | 5.3347 | 0.64 mm | 40 | 135 | 27% | 0.11 s | 0.09 mm | 1.2 mm |
| 2 km | 5.3347 | 1.3 mm | 20 | 115 | 23% | 0.23 s | 0.08 mm | 2.7 mm |
| 5 km | 5.3347 | 3.3 mm | 8 | 103 | 21% | 0.57 s | 0.08 mm | 8.6 mm |
| 10 km | 5.3347 | 6.6 mm | 4 | 99 | 20% | 1.13 s | 0.07 mm | 16.9 mm |

With ramped ends the peak force is a third higher for the same length (426 kN/m on 124 m, which is 106% of the cap) and the bow is a fifth larger; nothing else changes. The simulated bow is the formula's (F a / (8 (m v^2 - T)) for square ends) to 0.03 mm.

- **The turn does not change.** The cable is turned by the whole weight, however it is spread. So the ring's standing shape does not change either: a load 10 km long looks like a point to every shape longer than a few hundred kilometers (FORMULA: the shape of n waves is lowered by the factor sin(x) / x with x = n a / 2R, which for 10 km and 40 waves is 0.9999).
- **What spreading buys is force for each meter and time.** Over 1 km the support tracks carry 27% of their cap in place of 84%, and each piece of cable is under the load for 0.11 s in place of 14 ms. The second matters for Part D item 5: the push then has time to cross the cable's thickness even if the cable is soft across its fibers.
- **What it costs is a longer bend.** The casing has to follow a bow of 0.6 mm over 1 km, or 6.6 mm over 10 km. With the corner in the reference the gap error stays below 0.1 mm at every length. With a flat reference the error under the load itself grows with the length, to 17 mm at 10 km.

## Part B. The ring topped up from the ground

### 1. The end state (FORMULA; `ring_altitude.py` called with arguments, no default changed; log `partB1_topped_up_ring_calculation.txt`)

The ring that stands at 700 km with the cable at 12.5 GPa:

| | Present design | Momentum velocity = orbital velocity | 1% above | 2% above |
|---|---|---|---|---|
| Momentum velocity, m/s | 7,412.2 | 7,504.3 | 7,579.3 | 7,654.4 |
| Cable, structural, kg/m | 92,883 | 115,005 | 140,573 | 177,961 |
| Cable with hardware, kg/m | 103,569 | 125,691 | 151,259 | 188,647 |
| Cable speed in space, m/s | 8,330.8 | 8,270.0 | 8,221.6 | 8,174.1 |
| Cable past the casing, m/s | 8,847.0 | 8,786.2 | 8,737.7 | 8,690.3 |
| Tension, GN | 683.0 | 845.6 | 1,033.6 | 1,308.5 |
| Cable cross-section, m^2 | 54.64 | 67.65 | 82.69 | 104.68 |
| Ring mass, million tonnes | 5,140 | 6,124 | 7,261 | 8,923 |
| Cable to casing | 8.63 | 10.47 | 12.60 | 15.72 |
| T - mu v^2 (D3), GN | -158.7 | 0.0 | +184.8 | +456.5 |

The second column is the README's October 2026 column to every figure given there (125,691 kg/m, 8,270 m/s, 845.6 GN, 67.65 m^2, 6,124 Mt). It sits exactly on the edge of D3. Each percent of margin above the edge costs a great deal of cable: 20% more for the first percent, 50% more for two.

### 2. The sequence (FORMULA R2, then SIM)

For the October cable, built slack on the same build orbit as now (527.4 km, radius 6,905.5 km; the unstressed loop is the same because the stretch at 700 km is the same 2.5%):

- **Spun up on its own momentum.** The casing stands still over the ground when the ring has reached **666.7 km**, not 700 km. The cable then runs at 8,207.3 m/s in space (8,721.1 m/s past the casing), the tension is 682.3 GN and the stress **10.09 GPa** (2.02% of stretch). The momentum velocity there is 7,447.3 m/s against an orbital velocity of 7,522.0 m/s.
- **Attached there, then topped up.** The LIMs go on pushing the cable. The casing is now held over the ground by the lines, so the push goes into the Earth. The ring rises the last **33.3 km** while the vertical lines pay out, the stress climbs from 10.09 to 12.50 GPa, and at 700 km the cable runs at 8,270.0 m/s, which is the tool's figure.
- **What comes from the ground:** 3.99e21 kg m^2/s, 1.24% of the ring's angular momentum, which is 5.64e14 N s at the ring's radius.

| Topping up done in | Pull along the ring | For each meter | Share of what the 1,779 reaction lines leaning one way are built for (436 MN) | For each line | LIM thrust needed |
|---|---|---|---|---|---|
| 30 days | 217.5 MN | 4.89 N/m | 50% | 122 kN | 3.1 times the 71 MN of operation; equal to the 218 MN peak of the deployment |
| 6 months | 35.7 MN | 0.80 N/m | 8% | 20 kN | half of the 71 MN |
| a year | 17.9 MN | 0.40 N/m | 4% | 10 kN | a quarter of the 71 MN |

The shortest time is set by the LIMs, not by the lines: 92 days at 71 MN, 30 days at the 218 MN they reach at the peak of the deployment. At the lines' full 436 MN it would be 15 days.

For the heavier cables the casing comes to rest lower and more has to come from the ground: 1% above the edge attaches at 641.2 km and 8.24 GPa, rises 58.8 km, and takes 1.21e15 N s (198 days at 71 MN); 2% above attaches at 617.1 km and 6.50 GPa, rises 82.9 km, and takes 2.16e15 N s (352 days at 71 MN).

On Paul's sentence "if that means the tension is less than 12.5 GPa when the ring reaches 700 km": tension and altitude are tied by the cable's stretch. A cable built for 2.5% of stretch at 700 km carries 12.5 GPa whenever it stands at 700 km. What the adjustment changes is the stress at the moment of attaching, 10.1 GPa, and the altitude of that moment, 667 km.

**The topping up simulated (SIM, log `partB2s_topping_up_simulated.txt`, figure `figB2_topping_up.png`).** The model ring starts as the calculation says it stands at the moment of attaching. The LIMs then push the cable with an even force around the ring, reaction lines hold the casing over the ground (ASSUMED: 1 N/m for each meter of ring and each meter of slide), the vertical lines pay out with the mean radius, and the bearing follows the law of this round. The months are shortened to 2 days, so the push is 74 N/m, 15 times that of the 30-day case.

| | October cable, 666.7 km to 700 km | | Present cable, 700 km to the edge | |
|---|---|---|---|---|
| | SIM | FORMULA R2 | SIM | FORMULA R2 |
| Tension the model's balance asks for at the start, GN | 682.31 | 682.31 | 682.97 | 682.97 |
| Angular momentum pushed in, kg m^2/s | 3.991e21 | 3.991e21 | 4.173e21 | 4.173e21 |
| Angular momentum the ring gained by its own count | 3.939e21 | | 4.116e21 | |
| Rise, km | 32.86 | 33.34 | 42.10 | 42.74 |
| Altitude at the end, km | 699.52 | 700.00 | 742.10 | 742.74 |
| Cable speed at the end, m/s | 8,269.1 | 8,270.0 | 8,407.6 | 8,408.8 |
| Tension at the end, GN | 843.3 | 845.6 | 849.5 | 852.1 |
| Largest gap error during the rise | 0.2 mm | | 0.2 mm | |
| Largest pull along the ring on the reaction lines | 73.4 N/m | 74.1 | 76.0 N/m | 76.7 |
| Casing's slide along the ring against the reaction lines | 77 m | | 80 m | |

- **The ring rises as the calculation says.** It ends 1.4% short of the calculated rise, and the ring by its own count gained 1.3% less angular momentum than the push delivered. The two agree with each other, so the tie between angular momentum, altitude, speed and tension (FORMULA R2) is confirmed to about a part in a thousand. I put the missing 1.3% down to the model's own hold of the casing along the ring, which worked against the push with up to its cap of 1.6 N/m (2.2% of 74 N/m) for as long as the casing was displaced. The figure supports this: after the push ends the ring goes on rising slowly, from 699.0 to 699.5 km in the last 1.2 days, as the hold gives back what it took. I did not rerun with that hold switched off during the push.
- **The gap is not disturbed.** The gap error stayed at 0.2 mm while the casing rose at up to 0.29 m/s, 15 times faster than in a 30-day topping up. The ring in this run is even all around and carries no load, so the run does not test the long shapes during the rise. Parts C to G do that on the ring at 700 km.
- **The casing slides 77 m along the ring** against reaction lines of the ASSUMED stiffness while the push is on. At the real push of 0.8 to 4.9 N/m (6 months to 30 days) and the same stiffness that would be 1 to 5 m. Round 32 worked out the stiffness of the book's reaction lines against a slide as 3e-4 N/m for each meter of ring and each meter of slide, which is 3,000 times softer than what is assumed here. With that figure the casing would slide kilometers before the lines carried the push. How the reaction lines take a steady push for months (their lean, their pay-out) was not looked at in this round.

### 3. The present cable topped up without re-sizing (FORMULA R2)

More angular momentum in the present cable raises the ring, because the tension can only rise by stretching the cable further.

| Topped up to | Altitude | Cable speed | Tension | Stress | Factor of safety | Stretch | From the ground |
|---|---|---|---|---|---|---|---|
| the edge | 742.7 km | 8,408.8 m/s | 852.1 GN | 15.59 GPa | 1.60 | 3.12% | 5.86e14 N s, 96 days at 71 MN |
| 1% above | 777.2 km | 8,472.2 m/s | 988.5 GN | 18.09 GPa | 1.38 | 3.62% | 1.06e15 N s |
| 2% above | 811.4 km | 8,535.5 m/s | 1,123.8 GN | 20.57 GPa | 1.22 | 4.11% | 1.53e15 N s |

So the present cable can be brought to the edge only by giving up a fifth of its factor of safety and 43 km of altitude. (Round 32's figure of 8,434 m/s and 862 GN was for the ring held at 700 km, which the cable's stretch does not allow.)

### 4. What topping up buys (SIM and FORMULA, logs `partB4a_rider_on_topped_up_ring.txt`, `partB4b_topped_up_ring_shapes.txt`, `partB4c_loaded_topped_up_ring.txt`)

**A plain spring bearing still lets the pair grow, at any tension.** This is confirmed. Round 32's rider in the straight box, on the three topped-up cables, with a spring bearing of 1e4 to 1e7 N/m^2 (SIM, with FORMULA D4 beside it):

| Ring | Spring 1e4 | 1e5 | 1e6 | 1e7 N/m^2 |
|---|---|---|---|---|
| At the edge, 846 GN | grows 0.18 /s (formula 0.19) | 0.60 (0.61) | 1.91 (1.94) | 5.93 (6.14) |
| 1% above, 1,034 GN | 0.17 (0.18) | 0.55 (0.57) | 1.76 (1.79) | 5.44 (5.66) |
| 2% above, 1,308 GN | 0.15 (0.16) | 0.50 (0.51) | 1.59 (1.62) | 4.93 (5.12) |
| Wavelength that grows fastest | 44 km | 14 km | 4.3 km | 1.4 km |

On the ring itself, 1% above the edge, with the lines and the LIM hold on and a soft spring bearing of 30 and 100 N/m^2 (1,440 masses): the gap was lost after 780 s and 420 s, by shapes of 56 and 102 waves growing at 9.86 and 17.7 per 1,000 s (formula 9.83 and 17.9). More tension makes the growth a little slower and does not stop it. The bearing has to be of the following kind on any of these rings.

**With the following law, the topped-up cable lets the casing copy the cable fully.** In the box, with the casing asked to copy the smoothed cable fully, the three topped-up cables keep their shape and the present cable does not (it needs the two-thirds rule).

**On the ring the long shapes still need the lines.** Growth of each shape with the casing copying fully, per 1,000 s (FORMULA R1; the SIM rows are 3 h particle runs):

| Ring | 1 wave | 2 | 4 | 8 | 12 | 16 | 20 | 24 and more | Shapes that grow with a real bearing (1e7 N/m^2, 5 km) |
|---|---|---|---|---|---|---|---|---|---|
| Present, 683 GN | 1.01 | 1.48 | 1.81 | 2.16 | 2.46 | 2.62 | 2.51 | 1.79 at 24 | every shape, 1 to 199 and beyond |
| At the edge, 846 GN | 0.99 | 1.46 | 1.71 | 1.75 | 1.54 | 0.73 | 0 | 0 | 1 to 105 |
| the same, SIM | 0.99 | 1.46 | 1.71 | 1.75 | 1.54 | 0.71 | 0.04 | dies | (gap lost after 1.9 h) |
| 1% above, 1,034 GN | 0.98 | 1.44 | 1.62 | 1.32 | 0 | 0 | 0 | 0 | 1 to 12 |
| the same, SIM | 0.98 | 1.44 | 1.62 | 1.32 | 0.12 | 0.23 | 0.03 | dies | (gap lost after 2.3 h) |
| 2% above, 1,308 GN | 0.97 | 1.42 | 1.53 | 0.63 | 0 | 0 | 0 | 0 | 1 to 9 |

On the ring 1% above the edge the run shows a slow growth at 12 and 16 waves (0.12 and 0.23) where the formula gives none. These are the shapes right at the boundary (the formula with a real bearing in it puts the last growing shape at 12 waves). In that run the long shapes had grown to a gap error of a meter by the end, and I cannot tell whether the small growth at 12 and 16 waves is real or is fed by the large shapes late in the run. With the lines on, both shapes die (-0.28 and -0.27).

With the lines on the shapes of up to 20 waves and the LIM hold, every shape dies on the ring at the edge and on the ring 1% above it (SIM: the largest gap error in 3 h was 0.4 mm, from a start of 0.1 mm in every shape).

**The topped-up rings carry the loads with the casing copying fully (SIM, 2 days, loads put on over 12 h, log `partB4c_loaded_topped_up_ring.txt`).** These runs use the arrangement of this round with one change: the casing is asked to copy the smoothed cable fully at every wavelength, with no two-thirds rule.

| Ring and load | Gap error at the loaded mass | Gap error more than 124 km from a load, last 6 h | Casing stands | Largest pull change at a line station | The same at the end | LIMs |
|---|---|---|---|---|---|---|
| 1% above the edge, one spacecraft | 7.5 mm | 0.9 mm | 6.5 m inside to 11.5 m outside | 0.15 MN | 0.07 MN | 0.18 N/m |
| 1% above the edge, six spacecraft | 7.4 mm | 0.9 mm | 2.7 m to 6.1 m inside | 0.08 MN | 0.06 MN | 0.17 N/m |
| At the edge, one spacecraft | 8.9 mm | 1.1 mm | 7.6 m inside to 13.5 m outside | 0.20 MN | 0.07 MN | 0.21 N/m |
| 1% above the edge, one spacecraft, standing shape not worked out ahead | 63.6 mm at 2 h, 8.9 mm at the end | 29 mm, 4.6 mm at the end | 7.5 m inside to 4.9 m outside | 9.0 MN | 4.2 MN | 0.33 N/m |

The gap error at the loaded mass is the coarse ring's own figure (one mass stands for 62 km; Part A, item 4). Away from the loads the gap error is about 1 mm. The heavier cable of the ring 1% above the edge moves less under the same load: the casing stands 11.5 m outside at the load, against 15 m on the present ring. The last row shows what the standing shape worked out ahead is worth. Without it the lines hold the casing to the circle while the load comes on, each station pulls up to 9 MN, and the gap error passes 60 mm before the slow trim catches up.

So topping up buys this, and no more:

- **At the edge (the October column) it buys nothing that this model can show.** With a real bearing that copies fully, shapes of up to 105 waves still grow, which is far more than lines can hold, so the two-thirds rule is still needed. The edge is where the straight pair is exactly neutral, and the ring's curvature and gravity tip the long shapes over.
- **1% above the edge it buys a ring whose short shapes hold by themselves.** Every shape of 13 waves and more (shorter than 3,400 km) keeps itself with a casing that simply follows the cable. Only the 12 longest shapes need active help, and those are the ones the lines hold anyway. On the present ring the keeping of every shape from 3,000 km down to a few kilometers rests on the bearing's law being right at that wavelength.
- **It does not remove the lines, the LIM hold or the following bearing.**

The price of 1% above the edge is a cable of 151,259 kg/m in place of 103,569 (46% more), a ring of 7,261 Mt, an attachment at 641 km and 8.2 GPa, and 1.2e15 N s from the ground.

### 5. What changes in the deployment, for Paul to rule on

The book's deployment ends with the casing at the ground's speed, the ring at 700 km and the cable at its working stress, and only then are the anchor lines attached. In the book's words nothing pushes against the Earth. The brief gives Paul's ruling of 6 November as: the ring is not attached before the deployment ends. (I did not find that ruling in `session_handoff.md` or `todo.md`, so it is quoted from the brief.) Topping up from the ground changes the deployment in these places:

1. **The cable is bigger.** 125,691 kg/m with hardware in place of 103,569 (21% more), 67.65 m^2 in place of 54.64, and the ring 6,124 Mt in place of 5,140. This is the October column.
2. **The spin-up on the ring's own momentum ends lower and with less stress.** The casing reaches the ground's speed at 666.7 km with the cable at 10.09 GPa, which is 81% of its working stress. In the book it reaches the ground's speed at 700 km and 12.5 GPa.
3. **The lines are attached at 666.7 km**, before the ring is at its altitude and before the cable is at its working stress. This is the clash with the ruling. The reaction lines have to be on, because they carry the push. The vertical lines have to be on if they are to hold the ring's shape during the rise.
4. **A last phase is added in which the ring does push against the Earth.** The LIMs go on pushing the cable, and the push on the casing goes down the reaction lines: 5.64e14 N s in all. That is 36 MN for six months (8% of what the lines leaning one way are built for) or 218 MN for 30 days (50%). The work the LIMs do in this phase is the impulse times the speed of the cable past the casing, 4.9e18 J, which is 310 GW for six months (FORMULA; not checked against the book's power budget for the deployment).
5. **Every line pays out 33.3 km under load** while the ring rises from 666.7 to 700 km, and the lean of the reaction lines changes with it.
6. **The end of the deployment moves** by the length of the topping up, one to twelve months.

What does not change: the build orbit, the unstressed length of the cable, the stretch and stress at 700 km, and the casing.

If the ruling stands as written, the October cable cannot be brought to 700 km at all, because the last 1.24% of its angular momentum has nowhere to come from. The choice for Paul is between the present cable with the bearing that does not copy every move (round 32 and Part A here), and the October cable with the lines attached 33 km early.

## Part C. The lines

Paul's third statement puts the vertical lines back. Round 32 had them holding the casing to the old circle, and each station then had to pull 15 to 26 MN against a ring that wanted to stand somewhere else. Here the lines' reference follows the standing shape.

### 1. The reference follows the standing shape (SIM, log `partC1_lines_reference_follows.txt`, figure `figC1_ring_with_loads.png`)

The whole ring, 2 days, loads put on evenly over 12 hours, 48 stations (each stands for 927 km of ring).

| Run | Gap error away from the loads: largest ever | last 6 h | Largest pull change at a station | at the end | LIMs | Casing stands |
|---|---|---|---|---|---|---|
| One spacecraft, the arrangement | 2.6 mm | 1.3 mm | 0.21 MN | 0.09 MN | 0.25 N/m | 8.9 m inside to 15.8 m outside |
| Six spacecraft at even places | 2.1 mm | 1.5 mm | 0.12 MN | 0.08 MN | 0.24 N/m | 4.2 m to 9.0 m inside |
| One spacecraft, lines 40.8 s late, shape shifted | 2.6 mm | 1.3 mm | 0.24 MN | 0.10 MN | 0.25 N/m | the same |
| Six spacecraft, lines 40.8 s late, shape shifted | 2.1 mm | 1.5 mm | 0.13 MN | 0.11 MN | 0.24 N/m | the same |
| One spacecraft, its weight known 5% too small | 4.6 mm | 1.3 mm | 0.35 MN | 0.12 MN | 0.26 N/m | 8.7 m inside to 15.5 m outside |
| One spacecraft, standing shape not worked out ahead (references only follow) | 53 mm | 1.4 mm | 6.9 MN | 1.7 MN and falling | 0.36 N/m | not yet settled |
| One spacecraft, lines hold the old circle (round 32) | 55 mm | 5.3 mm | 10.3 MN | 10.2 MN | 0.46 N/m | 10.5 m inside to 7.2 m outside |
| One spacecraft, brake on the whole shape | 5.3 mm | 1.6 mm | 2.3 MN | 2.0 MN | 0.35 N/m | 9.1 m inside to 15.5 m outside |
| Quiet ring, every shape started at 10 mm | 80 mm at the start | 1.1 mm | 0.06 MN | 0.0005 MN | 0.02 N/m | on the circle |

- **With the reference on the standing shape the stations have almost nothing to pull.** 0.2 MN at the most while a spacecraft comes on over 12 hours and 0.1 MN afterwards, against 10 MN when the lines hold the old circle and against the 11.3 MN that a station of five trolley lines carries in all. The pull that round 32 found was the price of holding the ring where it does not want to stand.
- **The ring stands where the formula says.** With one spacecraft the casing's shapes after 2 days are: mean radius -1.223 m, off-center 9.689 m, oval 2.805 m, shape 3 1.286 m, shape 4 0.731 m, shape 6 0.328 m (SIM), against -1.220, 9.672, 2.808, 1.287, 0.732 and 0.328 m (FORMULA R3). The casing stands 15.8 m outside the design circle at the load and 8.9 m inside it on the far side. A ring like this stands outward where it is pushed inward, because the cable answers a push by turning and the turned path comes round higher at the load (R3). This is also why the lines are needed at all: left alone at that shape, the ring would move further off (with the bearing's law alone the shapes of 1 to 12 waves grow, round 32 and R1).
- **The standing shape has to be worked out ahead.** If the references are left to find it by following, they do find it, but slowly (the off-center reference closes with a time constant of 53 hours, FORMULA R3). In the meantime the gap error passes 50 mm and a station pulls up to 6.9 MN. Working the shape out ahead needs the weight and place of each load to a few percent: with the weight 5% wrong the largest gap error away from the load was 4.6 mm and the largest pull 0.35 MN, and the slow trim took out the rest.
- **The brake has to act on the departure from the reference** (R3). A brake that rides with the travelling shapes and acts on the whole shape pulls 2 MN at each station for ever on a shape that stands still.
- **Spools on the ground do as well as lines that act at once**, once the controller shifts the measured shape by the delay (item 2).
- **The 0.09 MN "at the end" is mostly the coarse ring's own ripple.** The model's cable masses pass the loaded casing mass one every 7 s, the casing bobs a little each time, and the brake answers it: 100 N s/m^2 x 0.86 mm/s (the casing's largest speed at a station, SIM) x 927 km = 0.08 MN. The quiet ring, which has no loaded mass, ends at 0.0005 MN.

The gap error "anywhere" in these runs is 10.7 mm. That figure sits at the loaded mass and belongs to the coarse ring (Part A, item 4).

### 2. The delay up a 700 km line (FORMULA R4, then SIM, logs `partR0_growth_of_shapes.txt`, `partC3_lines_delay_stations_measurement.txt`)

A change of pull travels up a line as a wave of stretch at sqrt(E / rho) = 17,150 m/s for the book's CNT yarn, so a spool on the ground is felt at the casing 40.8 s later. In that time the shapes that the lines have to brake have travelled 323 km along the ring.

Growth of each shape, per 1,000 s (negative: it dies), from a start of 0.1 mm in every shape, 3 h (SIM):

| Lines | 1 wave | 2 | 4 | 8 | 12 | 16 | 20 | Largest gap error in 3 h |
|---|---|---|---|---|---|---|---|---|
| act at once (a winch on the casing) | -0.04 | -0.13 | -0.23 | -0.32 | -0.35 | -0.21 | -0.20 | 0.7 mm |
| 40.8 s late, and the controller does nothing about it | +0.29 | -0.02 | +0.15 | +0.60 | +1.29 | +0.49 | +0.44 | 442 mm, gap lost |
| the same, formula R1 | 0.00 | +0.02 | +0.16 | +0.60 | +1.29 | +0.49 | +0.44 | |
| 40.8 s late, measured shape shifted 323 km along the cable's travel | -0.01 | -0.05 | -0.14 | -0.18 | -0.19 | -0.14 | -0.13 | 0.7 mm |
| 81.6 s late, shifted 647 km | -0.01 | -0.01 | -0.03 | -0.05 | -0.03 | -0.06 | -0.07 | 0.7 mm |

The formula and the run agree for every shape but the first. For the shape of one wave the formula gives no growth and the run gives +0.29. I have not found the reason. With the shift in place both give a shape that dies, slowly.

- **A spool on the ground works, if the controller allows for the delay.** It knows the delay and it knows the speed at which the shapes travel, so it commands the pull for where the shape will be when the pull arrives. With that the shapes die about half as fast as with no delay. Without it the gap is lost in under three hours.
- **Twice the delay is the edge.** At 81.6 s the shapes still die, but barely. The lines must not be much longer or slower than the book's.
- **A winch on the casing is not needed for the delay.** It would act at once, and what it feels is the line's wave resistance Z = A sqrt(E rho) = 5,150 N s/m for a 15 mm line: reeling at 1 m/s raises the pull by 5 kN at once. But the ground end has to follow anyway, and the winch, its motor and its reel would ride on the casing. The spool can stay on the ground, as the book has it.

The runs treat the line as a pure delay. They do not model the line as a spring in series (126 N/m for a 15 mm line 700 km long). That spring sets the reeling, which is item 3.

### 3. How many stations, how many lines, and what the spools have to do (SIM for the pulls and the number of stations, FORMULA R4 for the reeling)

**Stations.** With the lines 40.8 s late and the shape shifted, the quiet ring was run with 24, 30, 36, 48 and 90 stations (log `partC3_lines_delay_stations_measurement.txt`). Every shape dies, at about the same rates with all five. The largest pull at a station goes with the length of ring it stands for: 5.0 kN with 24 stations, 2.6 kN with 48, 1.4 kN with 90, for shapes started at 0.1 mm. On the present ring the lines are needed for the shapes of 1 to 12 waves (the bearing's law keeps the shorter ones by itself), and 24 stations are two for each wave of the shortest of those. So **24 stations is the least that was shown to work and 48 is what the loaded runs used.** One loaded run was repeated with 24 (item 5): it holds, with twice the pull at each station.

**Lines.** The largest pull change at one of 48 stations in any loaded run with the arrangement was 0.35 MN (weight known 5% wrong), 0.24 MN in the build of Part E, 0.21 MN with one spacecraft. A 15 mm line at a working stress of 12.5 GPa carries 2.2 MN, and round 32 took from the book that a station of five trolley lines carries 11.3 MN in all. So the hold asks for 3% of what a station of five lines carries. A line can only pull, so the change is made around the pull it already carries. **In force, the lines the book already has at a station are enough, many times over.** The hold does not ask for more lines or thicker ones.

**Spools.** A 700 km line is a soft spring: E A / L = 126 N/m for a 15 mm line, so five lines are 630 N/m. To change the pull at the top by dF the spool has to reel dF / (E A / L):

| Pull change at a station | Reeling with five 15 mm lines | With one line | Over | Spool speed, five lines |
|---|---|---|---|---|
| 0.21 MN, a spacecraft coming on | 330 m | 1.7 km | 12 h | 8 mm/s |
| 0.35 MN, weight known 5% wrong | 560 m | 2.8 km | 12 h | 13 mm/s |
| 0.06 MN, every shape of the quiet ring at 10 mm, braked | 90 m each way | 440 m | a quarter of 280 s to 90 minutes | up to 2 m/s |
| The casing's own movement to its standing shape | 16 m out, 9 m in | the same | 12 h | under 1 mm/s |

- **The slow part is easy.** A few hundred meters over hours.
- **The brake is what sets the spool's speed.** The shapes it has to brake pass a station once every 5,610 s / n for the shape of n waves (FORMULA: 2 pi R / (n x 7,928 m/s)), so every 280 s for 20 waves and every 90 minutes for one. To swing the pull by 0.06 MN at the fastest of these, five lines have to reel 90 m each way at up to 2 m/s. At that speed a line carrying 2.2 MN passes 4.5 MW through its spool, in and out. This is for a ring whose shapes have all been knocked to 10 mm at once. For shapes of 1 mm it is a tenth.
- **The reeling is the reason to keep the pulls small.** At round 32's 15 to 26 MN the same spring would have asked for 24 to 41 km of line on each spool.

The runs treat a line as a delay and the reeling figures are formula only. A line of 700 km that is asked to change its pull every 280 s is not far from its own travel time (81.6 s up and down), and the run with twice the delay shows the margin is not large (item 2). The logs also list a "fastest change" of 12 kN/s at a station. That is the brake answering the coarse ring's ripple at the loaded mass (item 1), and I have not carried it into the table.

### 4. What the riding brake needs measured (SIM, logs `partC3_lines_delay_stations_measurement.txt` and `partC4_measurement_riding_frame.txt`)

The lines' controller needs the casing's height above the design circle all around the ring. The runs above gave it that at every casing mass and every step. With the measurement limited (lines 40.8 s late, shape shifted, every shape started at 0.1 mm, 3 h):

| Measured | Result | Largest gap error |
|---|---|---|
| every 10 to 120 s at 48 places, rate taken as the plain difference of two samples | shapes grow, gap lost in 1 to 2 h | over 1 m |
| every 30 s at 36 to 90 places, rate taken the same way | shapes of 4 to 20 waves grow at up to 0.9 per 1,000 s | 19 to 26 mm and rising |
| every 10 s to 1 mm at 90 places, samples compared in the riding frame (R10) | every shape dies | 1.0 mm |
| every 30 s, the same | holds (rates between -0.3 and +0.2 per 1,000 s, at the noise of a 1 mm reading) | 0.9 mm |
| every 60 s and every 120 s | holds for the 3 h; fitted rates slightly positive | 0.7 mm |
| every 300 s | shapes grow at 0.6 per 1,000 s | 32 mm and rising |
| every 30 s to 1 mm at 48 places, the stations themselves | gap lost after 1.9 h | over 1 m |
| every 30 s at 60 places / at 180 places | holds | 1.4 mm / 0.7 mm |
| every 30 s to 10 mm at 90 places | holds, but the shapes wander below what the reading can see | 6.7 mm |

Two runs had a load as well: a spacecraft put on over 1 hour, which is a fast load (Part E). Measured every 60 s to 1 mm at 90 places, the largest gap error was 26.7 mm and the largest pull at a station 2.8 MN, against 27.3 mm and 1.9 MN with the height known at every step. Measured every 120 s to 10 mm it was 104 mm and 5.1 MN. So sampling every minute costs pull and no gap, and the coarser measurement costs both.

So the brake needs:

- **The casing's height to about 1 mm.** With 10 mm the ring still holds, but 7 mm of the 15 mm of gap is given to shapes the measurement cannot see.
- **Every 10 to 30 s.** At 60 to 120 s it held for three hours with rates I cannot tell from zero; at 300 s it fails.
- **At more places than there are stations.** With 20 shapes held, 60 places are enough and 48 are not. A station that measures only at its own foot cannot tell a shape of 32 waves from one of 16, and its pull then feeds the one it cannot see.
- **The samples compared in the frame that rides with the shapes.** This is arithmetic in the controller, not hardware, but without it no sampling rate I tried works (derivation R10).
- **The time of each measurement and the delay of each line**, to a second or so, for the shift.

The run does not say how the height is to be measured to a millimeter from 700 km. The line's own length and pull, laser ranging from the ground, and the difference between neighboring places are candidates [SPECULATIVE]; I have not looked into any of them.

### 5. The lines' assumed figures, swept (SIM, logs `partC5_lines_figures_swept.txt` and `partC6_lines_figures_with_delay.txt`; FORMULA R1)

The spring of the lines, their brake and the time over which their reference follows are ASSUMED. First with a load: one spacecraft put on over 12 hours, 2 days, one figure changed at a time. The lines act at once in these runs, except in the row with 24 stations.

| Changed | Gap error away from the load: largest ever | last 6 h | Largest pull change at a station | at the end |
|---|---|---|---|---|
| Nothing (48 stations, spring 1 N/m^2, brake 100 N s/m^2, reference over 12 h) | 2.6 mm | 1.3 mm | 0.21 MN | 0.09 MN |
| 24 stations, lines 40.8 s late, shape shifted | 5.2 mm | 1.3 mm | 0.44 MN | 0.15 MN |
| Spring 0.5 N/m^2 | gap lost after 3.8 h | | 190 MN | |
| Spring 2 N/m^2 | 2.8 mm | 1.3 mm | 0.23 MN | 0.09 MN |
| Brake 50 N s/m^2 | 2.6 mm | 1.3 mm | 0.20 MN | 0.05 MN |
| Brake 200 N s/m^2 | 2.5 mm | 1.3 mm | 0.25 MN | 0.16 MN |
| Reference follows over 3 h | 2.5 mm | 1.3 mm | 0.25 MN | 0.09 MN |

- **24 stations carry the load as well.** Each stands for twice the length of ring and pulls twice as much, 0.44 MN at the most. The ring stands at the same shape.
- **The brake, the reference time and a stiffer spring change little** when the lines act at once. The pull "at the end" goes up and down with the brake because it is the brake answering the coarse ring's ripple (item 1).
- **The spring cannot be much weaker.** With half the spring the shape of 12 waves grew until the gap was lost, 3.8 hours into the run and before the load was half on. The formula says the same: with a spring of 0.5 N/m^2 the shapes of 8 to 12 waves grow, the one of 12 waves at 1.32 per 1,000 s.

The formula gives the room each shape has. The table lists the springs for which a shape dies, with the brake at 100 N s/m^2 (FORMULA R1):

| Shape | Lines act at once | Lines 40.8 s late, shape shifted |
|---|---|---|
| 1 wave | 0.45 and up (to 12 at least) | 0.45 to 1.8 N/m^2 |
| 4 waves | 0.45 and up | 0.45 to 2.2 |
| 8 waves | 0.60 and up | 0.60 to 2.0 |
| 10 waves | 0.70 and up | 0.70 to 1.7 |
| 12 waves | 0.85 and up | 0.85 to 1.3 |
| 13 to 20 waves (kept by the bearing's law) | 0.05 and up | 0.05 to 2.3 |

So the 12 longest shapes, the ones the casing copies fully, each need a spring above a floor that rises with the number of waves, to 0.85 N/m^2 for the shape of 12 waves. With lines that act at once there is no ceiling in the range I looked at. With spools on the ground the delay puts a ceiling on it, and for the shape of 12 waves the room is 0.85 to 1.3 N/m^2. The arrangement's 1 N/m^2 is inside, 15% above the floor and 30% below the ceiling. For the brake, with spools on the ground, the formula gives 75 to 200 N s/m^2 for all 20 shapes (at 50 the shape of one wave grows with a time constant of 33 hours, at 400 the shape of 20 waves with 129 hours), and for the reference time 6 hours or more (at 3 hours the shape of one wave grows with a time constant of 60 hours). I have not traced which term of the formula sets the floor. The formula also has, for every shape, one motion that the lines hardly touch (derivation R1). In the arrangement it dies, with a time constant of a month to three years. With other settings it dies faster or grows at about that pace. It is left out of this table, and I have not identified it.

**The room with spools on the ground, checked in time (SIM).** The quiet ring with every shape started at 0.1 mm, lines 40.8 s late and the shape shifted, 2 days. Growth for each 1,000 s (negative: the shape dies):

| Setting | 1 wave: SIM | FORMULA | 4 waves: SIM | FORMULA | 12 waves: SIM | FORMULA |
|---|---|---|---|---|---|---|
| The arrangement (spring 1, brake 100, 12 h) | -0.018 | -0.005 | -0.015 | -0.024 | -0.001 | -0.001 |
| Spring 0.85 N/m^2 | -0.012 | -0.006 | -0.011 | -0.023 | -0.002 | -0.002 |
| Spring 2 N/m^2 | +0.003 | +0.003 | -0.016 | -0.015 | +0.002 | +0.002 |
| Brake 50 N s/m^2 | +0.008 | +0.008 | +0.003 | +0.003 | -0.021 | +0.001 |
| Brake 200 N s/m^2 | 0.000 | -0.005 | -0.004 | -0.020 | -0.005 | -0.005 |
| Reference follows over 3 h | +0.005 | +0.005 | -0.015 | -0.044 | -0.001 | -0.001 |

The runs show every slow growth that the formula predicts, at the predicted rate: the shape of one wave with the brake halved (+0.008, a time constant of 33 hours), with the spring doubled (+0.003) and with the reference following over 3 hours (+0.005), and the shape of 12 waves with the spring doubled (+0.002). The arrangement itself and the spring of 0.85 N/m^2 let every shape die. Where a shape dies the fitted rate and the formula's differ in size, because a run of 2 days mixes several motions of the same shape, but not in sign. The one exception is the brake of 200 N s/m^2, where the run's shape of one wave neither grows nor dies in the 2 days and the formula has it dying. The formula's +0.001 for 12 waves with the brake halved is a growth with a time constant of three weeks, which a 2-day run cannot show. These growths are slow. None of the six runs passed 0.8 mm of gap error in the 2 days. Further from the arrangement the formula gives fast ones: with a spring of 4 N/m^2 or a brake of 25 N s/m^2 and spools on the ground, a shape grows with a time constant of one to two hours.

What this means for the hardware: the lines' controller is not a setting that can be left rough. With spools on the ground its spring has to be right to about 15% for the shortest shapes it holds, its brake to about a quarter, and its reference must not follow faster than over about 6 hours. How this room moves with the ring's mass, speed and tension was not worked out. A spring that differs from shape to shape would use the wider room of the longer shapes (the controller works shape by shape already); it was not tried. The loaded runs of Parts C to G all used one spring of 1 N/m^2.

## Part D. A sled goes by

The design sled of Chapter 10 (10 km long, 525 kg/m, so 5,250 t of hardware, with the 5,000 t spacecraft on its last 124 m; 10,250 t in all) passing over the fine straight stretch at a fixed speed, against the cable's travel. Its push on the casing is its mass times (g - v^2 / R) with v its speed in space (FORMULA R6): it presses down below orbital velocity and pulls outward above it. The tracks are commanded ahead as in Section 7.7: the spacecraft's push is met by a pull spread over a zone that travels with the sled, 75 ms long at any one place, with ends of one coil rise time. The law is that of Part A (1e7 N/m^2, 5 km). The casing's movement that the plan makes is taken out of what the law holds the casing to, and the law's reference is the predicted path of the cable. Log `partD_sled_pass.txt`, figure `figD_sled_pass.png`.

One note on the book's own figures first. Chapter 7 puts the spacecraft on 100 m of sled (6,245 kN/m at 30 km/s) and Chapter 16 on 124 m. The runs use 124 m (4,984 kN/m). The total, 618 MN, is the same.

### 1. The gap and the casing during one pass (SIM)

| Sled over the casing | Spacecraft's push | Zone commanded ahead | Pull in the zone | Gap change by plan at the spacecraft | Gap error off the plan at the spacecraft | 5 to 10 km behind it | Cable leaves moving sideways at (FORMULA R6) |
|---|---|---|---|---|---|---|---|
| 1 km/s | +38.2 MN (down) | 124 m | 308 kN/m | +0.7 mm | 0.02 mm | 0.08 mm | 0.08 m/s inward |
| 5 km/s | +18.3 MN | 375 m | 49 kN/m | +1.9 mm | 0.05 mm | 0.25 mm | 0.03 m/s inward |
| 10 km/s | -38.3 MN (outward) | 750 m | 51 kN/m | -2.5 mm | 0.13 mm | 0.64 mm | 0.04 m/s outward |
| 20 km/s | -257.6 MN | 1,500 m | 172 kN/m | -9.3 mm | 0.66 mm | 3.3 mm | 0.18 m/s outward |
| 30 km/s | -618.0 MN | 2,250 m | 275 kN/m | -15.3 mm | 1.2 mm | 5.7 mm | 0.31 m/s outward |

What this shows:

- **Under and near the sled the plan works.** The gap changes by what was planned, and the error on top of the plan is 1.2 mm at the worst. The pull stays inside the rating of a compensation pair (574 kN/m) at every speed. The law adds at most 49 kN/m of its own.
- **Without commanding ahead it does not work above 10 km/s.** With the support commanded only where the push is, the tracks would have to pull 2,104 kN/m at 20 km/s and 5,049 kN/m at 30 km/s (SIM), four and nine times the rating.
- **The planned gap change at 30 km/s is 15.3 mm, which is at the 15 mm protection limit.** The book's Table 7.6 has 12.6 mm with a pull of 398 kN/m. My zone of 2,250 m needs 275 kN/m for the same 618 MN, and a uniform zone gives F Z / (8 m_k V^2) = 16 mm (FORMULA R6). I could not reproduce the book's 12.6 mm and 398 kN/m from the figures in the section, so one of the two should be checked.
- **The cable does not come back after the sled.** This is the main finding of Part D. Section 7.7 balances the casing: every meter of casing gets as much impulse from the tracks as from the sled, and it ends where it started. But the tracks pull on the cable, so the cable takes the sled's whole impulse. Every piece of cable that has been under the sled leaves moving sideways, at 0.31 m/s outward after a pass at 30 km/s. In the 130 km of the model the cable and the casing with it moved by up to 0.5 m after the pass at 1 km/s and by up to 2.0 m after the pass at 30 km/s, before the moving stretch ran out of the model at the far end.
- **The gap behind the sled then depends on how well that movement is predicted.** The law's reference in these runs was the path of a cable alone under the commanded pull. That leaves out the casing that the cable has to take along (a tenth of the mass). Where the pair had moved by 1 to 2 m, the gap error reached 150 to 380 mm at 30 km/s, 60 to 210 mm at 20 km/s, 42 mm at 10 km/s, 20 mm at 5 km/s and 10 mm at 1 km/s. With no prediction at all (flat reference) it was 27 mm at the spacecraft itself and 770 mm behind it at 30 km/s. So to hold 15 mm where the pair moves 2 m, the movement has to be predicted to better than 1%.

The straight model cannot say where this movement ends, because it has no ring to go around. Two FORMULA figures give the size of what the ring has to take in a real launch (derivation R6, with the launch of Chapter 10: 10,250 t, 416 GW, 190 minutes, five laps). The outward pull of the sled at the end of the launch is 1.27 GN, 32 times the weight of a standing spacecraft, and it travels around the ring. Summed over the launch the ring receives 7.0e12 N s outward. If the last pull were spread evenly around the ring it would be 28 N/m, and the ring's standing answer to that is a radius 39 m larger. **How the ring answers a whole launch was not simulated and is the largest open point this round leaves.** It needs a ring model with a moving load and a reference that carries the travelling corner.

### 2. Where the energy of a pass goes (SIM)

For the pass at 30 km/s over 50 km of track, at the moment the sled leaves the stretch (nothing has yet reached the model's end, and the account closes to 4 J):

| | MJ |
|---|---|
| Work of the sled's pull on the casing | +151 |
| Work of the tracks and the law | +79 |
| Cable, sideways motion | 244 |
| Casing, motion | 35 |
| Cable, stretch | 16 |
| Cable, motion along itself | -66 |

So 230 MJ went in, and it sits in the sideways motion of the cable and the casing. The cable pays for part of its turn out of its own forward motion (the -66 MJ). At 20 km/s the same account is 50 MJ of sled work and 29 MJ of track work for 88 MJ of sideways motion.

One second later the picture is the same with a little more work done by the tracks. For 10 s and 60 s after the pass, and for the slower passes, the account is no longer the sled's: by then the moving stretch of cable has reached the far end of the straight model, where a guide forces it back to the axis, and the guide's work (1e9 to 9e10 J) swamps everything else. After 60 s nothing is left on the stretch at all. The motion has travelled on with the cable at 8.8 km/s. On the ring it would go around. So the straight model's answer to "heat or delayed motion" is: **delayed motion, all of it**, and the model cannot follow it further.

### 3. Heat in the cable (FORMULA R8 on SIM strains; loss factor ASSUMED 0.01, 0.05, 0.2)

The part of the cable's stretch that swings back and forth during a pass, and so can turn into heat, is tiny. At the moment the sled leaves at 30 km/s it holds 0.2 J on the whole stretch (SIM), against 244 MJ of sideways motion. Heat is 2 pi times the loss factor times that for each full swing: 0.01, 0.06 and 0.2 J. The strain itself swings by 5e-8 during the pass (2.5e-2 is carried all the time and does not count).

The cable also bends. The largest curvature of its path in any run was 9.5e-8 per meter (SIM). For a square cable 7.39 m thick (the working shape of the book, not final) that is a bending strain of 3.5e-7 at the faces and a bending energy of half a joule for each meter (FORMULA: EI = E a^4 / 12 = 1.2e14 N m^2), about a kilojoule over the zone, of which 70 J to 1.4 kJ would become heat in one swing for loss factors of 0.01 to 0.2.

As an upper bound, the largest swing of strain seen anywhere in any run was 9.4e-5. It came from the model's end guide and not from the sled. Even that would be 2, 9 and 38 kJ for each meter in one full swing (pi eta EA e_a^2), which warms a cable of 92,900 kg/m by less than a thousandth of a kelvin (specific heat 700 J/kg K, ASSUMED, the figure for graphite).

So in the cable, the heat of a pass is of the order of joules to a kilojoule out of 230 MJ. The book gives no loss factor for the CNT yarn and none for the casing, and nothing here depends on it. What is not counted: heat in the track coils and plates (eddy currents and resistance), which is the book's own subject in Chapter 7, and the damping that finally takes the delayed motion out of the ring (the law's damper, the lines' brake, the LIMs), which is a ring question.

### 4 and 5. How the news of the sled travels, and what the cable is as a body (FORMULA R7 and R9, log `partD5_wave_speeds.txt`)

**Along the cable.** Three speeds, measured along the cable: a bend travels at 2,568 m/s, a stretch at 16,440 m/s (17,150 m/s for the bare CNT, the book's figure; the hardware adds mass and no stiffness). The speed through the cross-section cannot be given, because the book has no stiffness for the cable across its fibers.

| What passes over the cable | Speed past the cable | Against a bend | Against a stretch wave | Time over one place of cable |
|---|---|---|---|---|
| A load standing on the casing, 124 m | 8,847 m/s | 3.4 times faster | slower (0.54) | 14 ms |
| The same load spread over 1, 2, 5, 10 km | 8,847 m/s | 3.4 times faster | slower (0.54) | 0.11, 0.23, 0.57, 1.13 s |
| Spacecraft on the sled at 1 km/s | 9,847 m/s | 3.8 | slower (0.60) | 12.6 ms |
| at 5 km/s | 13,847 m/s | 5.4 | slower (0.84) | 9.0 ms |
| at 10 km/s | 18,847 m/s | 7.3 | faster (1.15) | 6.6 ms |
| at 20 km/s | 28,847 m/s | 11.2 | faster (1.75) | 4.3 ms |
| at 30 km/s | 38,847 m/s | 15.1 | faster (2.36) | 3.2 ms |

So Paul's statement 4 holds for every load, standing or moving: each one passes over the cable faster than a bend in the cable can travel, and the cable that arrives under a load has not heard of it. This is why the cable is turned and not sagged (D2). From 10 km/s up the sled's load is also faster than the stretch wave, so the cable ahead of the sled has not been told in any way. A bend in the cable only travels with the cable, and the sled runs against the cable, so the cable carries no news ahead of the sled to the casing either.

**Along the casing.** By bending: the energy of a bending wave of length L travels at 2 (2 pi / L) sqrt(EI / m_k), so short waves are fast and long ones slow. With a frame stiffness of 2e12 N m^2 (ASSUMED, swept 2e11 to 2e14) a wave 250 m long travels at 650 m/s and one 2 km long at 81 m/s. The sled at 1 km/s already outruns every bending wave longer than 160 m. By stretch: the book does not say what the casing is made of beyond metal, and it has a sliding expansion joint of 12.2 m at each of the 88,946 LIM sites. A stretch wave does not pass a joint that slides. So the casing ahead of the sled is not told by the casing either. The only news that arrives ahead of the sled is the command the tracks are given, which is what Section 7.7 does.

**What the one-piece model leaves out.** Every model in rounds 32 and 33 moves each cross-section of the cable as one piece. A push on the cable's face reaches the far face after (thickness) / (speed across). The cable is 7.39 m thick if it is square, and the shape is not final. For a push to cross it even once in the time the push lasts, the speed across would have to be at least 530 m/s for a standing 124 m load, and 2,300 m/s for the spacecraft on the sled at 30 km/s (a stiffness across of 0.5 and 9 GPa at 1,700 kg/m^3). It takes several crossings before the cable moves as one piece. For a load spread over 1 km or more the need falls to 65 m/s and less. I do not know the stiffness of the cable across its fibers, the book does not give one, and I have not assumed one. What can be said is which way it cuts: if the cable is soft across, a short and fast push is taken first by the layers next to the levitation plates, the face of the cable moves more than the one-piece model says, and the gap error under the sled's spacecraft is larger than Part D shows. A load spread over kilometers does not have this problem at any plausible stiffness. Two things are needed to close it: the cable's stiffness across the fibers (a measurement on the yarn as it will be packed), and the cable's final cross-section.

## Part E. A load that comes and goes

### 1. One spacecraft put on and taken off (SIM, log `partE_load_on_and_off.txt`, figure `figE_load_on_and_off.png`)

One 5,000 t spacecraft is put on evenly over a time T, stands 6 hours, and is taken off over the same time. The references carry the standing shape in step with the load: when half the weight is on, the references are at half the standing shape.

| On and off over | Gap error away from the load, largest | Gap error anywhere: coming on | standing | going off | Largest pull change at a station |
|---|---|---|---|---|---|
| 1 minute | over 1 m within 4 minutes, gap lost | | | | 15.0 MN |
| 10 minutes | 174 mm | 171 mm | 36 mm | 174 mm | 10.1 MN |
| 1 hour | 24 mm | 27 mm | 12 mm | 24 mm | 1.9 MN |
| 6 hours | 5.0 mm | 12.5 mm | 10.6 mm | 11.5 mm | 0.41 MN |
| 12 hours (Part C) | 2.6 mm | 10.7 mm | 10.7 mm | | 0.21 MN |
| a day | 1.7 mm | 9.6 mm | 10.6 mm | 10.8 mm | 0.17 MN |

(The 10 to 11 mm "anywhere" in the last three rows is the coarse ring's figure at the loaded mass, Part A item 4.)

- **A load has to come on over hours.** The gap error away from the load goes as one over the time: about 1,700 mm divided by the minutes. That puts 15 mm at about 2 hours and 5 mm at 6 hours. Going off is the same as coming on.
- **The measure of "slow" is the cable's lap.** The cable goes once around the ring in 84 minutes (FORMULA: 44,473 km at 8,847 m/s). The standing shape is the shape the ring has after the turned cable has been around several times. A load that comes on within a lap or less asks the casing to be at a shape that the cable has not yet taken up, and in these runs the references were moved to the standing shape as fast as the load came on.
- **A minute is far too fast for this arrangement.** The gap is lost in four minutes. It is also lost when nothing is worked out ahead (flat references and the slow trim): then the law's shortfall on the travelling corner does it, as in Part A item 1.

So this round does not show a spacecraft arriving or leaving at once. It shows why not, and what would be needed: references that carry the shape the cable has at each moment, starting as the straight run behind a new corner that travels away from the load at the cable's speed (Part D has such a reference for a passing sled on the straight stretch), and ending as the standing shape. That reference was not built for the ring. A spacecraft that leaves on a sled is such a load, so this joins the open point on the whole launch.

### 2. Is the limit the coarse ring? (SIM, logs `partE_load_on_and_off.txt` and `partE2_one_hour_finer_ring.txt`)

No. The 1-hour case was run again on a ring of 1,440 masses (31 km apart), with the same 200 km of smoothing and with 100 km (stands 3 h in place of 6):

| Ring | Gap error away from the load, coming on | going off | Largest pull change at a station |
|---|---|---|---|
| 720 masses, smoothing 200 km | 24 mm | 24 mm | 1.9 MN |
| 1,440 masses, smoothing 200 km | 26 mm | 28 mm | 2.1 MN |
| 1,440 masses, smoothing 100 km | 21 mm | 24 mm | 2.1 MN |

Twice as many masses change nothing, and half the smoothing takes off a sixth. The 1-minute case on the finer ring with 100 km of smoothing lost the gap as fast as on the coarse ring (1.2 m against 1.3 m after four minutes). So the limit on how fast a load may come on belongs to the arrangement, to references that are moved to the standing shape before the ring can be there, and not to the model's spacing.

One more variant in the log asked the casing to copy the cable fully for every shape up to 40 waves. It lost the gap six minutes before the load came on. Copying fully is only stable on the present ring for the shapes the lines hold (Part B, item 4), so that run says nothing about loads.

### 3. A build in which the loads are uneven for a time (SIM, log `partE3_build.txt`)

The months of a real build are shortened to days here; items 1 and 2 show that a load coming on over hours is already slow for the ring.

| Build | Gap error away from the loads: largest ever | last 6 h | At a loaded mass | Casing stands | Largest pull change at a line station | at the end | LIMs, largest |
|---|---|---|---|---|---|---|---|
| Five spacecraft stand, the sixth is built over 1.5 days | 2.5 mm | 1.5 mm | 10.7 mm | 4.2 m to 9.0 m inside | 0.19 MN | 0.09 MN | 0.38 N/m |
| Six sites started 9 h apart, each built over 18 h | 2.3 mm | 1.5 mm | 11.2 mm | 4.2 m to 9.0 m inside | 0.24 MN | 0.10 MN | 0.44 N/m |
| Six sites left at 100, 80, 60, 40, 20 and 0% of a spacecraft | 2.2 mm | 1.4 mm | 10.7 mm | 15.3 m inside to 9.9 m outside | 0.13 MN | 0.09 MN | 0.38 N/m |

The uneven stages are carried. While the sixth spacecraft is missing the ring stands off-center, and as it is built the ring moves to its even shape (off-center 0.01 m at the end, six-wave shape 1.96 m, mean radius 7.4 m smaller). A ring left with six unequal loads stands 11.6 m off-center and stays there. In every case the line stations change their pull by 0.1 to 0.24 MN and the LIMs stay under 0.45 N/m of their 1.6 N/m. The figure "at a loaded mass" is the coarse ring's own (Part A, item 4).

## Part F. Placement (SIM, log `partF_placement.txt`)

Loads of 5,000 t unless said, put on over 12 hours, 2 days, the arrangement of this round.

| Loads | Mean radius | Largest shapes of the casing | Casing stands | Spread between highest and lowest | Gap error away from the loads, last 6 h (largest ever) | Largest pull change at a station | LIMs |
|---|---|---|---|---|---|---|---|
| 1 (Part C) | -1.2 m | off-center 9.7 m, oval 2.8 m | 8.9 m inside to 15.8 m outside | 24.7 m | 1.3 mm (2.6) | 0.21 MN | 0.25 N/m |
| 2 at even places | -2.5 m | oval 5.6 m, shape 4 1.5 m | 7.0 m inside to 6.8 m outside | 13.9 m | 1.4 mm (2.1) | 0.18 MN | 0.25 N/m |
| 3 | -3.7 m | shape 3 3.9 m | 6.8 m inside to 2.6 m outside | 9.5 m | 1.4 mm (2.3) | 0.16 MN | 0.25 N/m |
| 6 | -7.4 m | shape 6 2.0 m | 4.2 to 9.0 m inside | 4.7 m | 1.5 mm (2.1) | 0.12 MN | 0.24 N/m |
| 12 | -14.7 m | shape 12 1.0 m | 13.2 to 15.5 m inside | 2.3 m | 1.5 mm (2.1) | 0.18 MN | 0.23 N/m |
| 24 | -29.4 m | shape 24 0.5 m | 28.7 to 29.8 m inside | 1.1 m | 1.2 mm (2.7) | 0.21 MN | 0.22 N/m |
| 6 at even places, 2,500 to 7,500 t | -7.4 m | off-center 4.8 m, oval 4.2 m, shape 6 2.0 m | 13.0 m inside to 5.8 m outside | 18.7 m | 2.1 mm (3.2) | 0.21 MN | 0.37 N/m |
| 6, one moved 100 km | -7.4 m | shape 6 2.0 m, off-center 0.14 m | 4.1 to 9.2 m inside | 5.1 m | 1.5 mm (2.1) | 0.12 MN | 0.25 N/m |
| 6, one moved 1,000 km | -7.4 m | shape 6 1.9 m, off-center 1.4 m, oval 0.8 m | 2.7 to 10.9 m inside | 8.2 m | 1.5 mm (2.6) | 0.13 MN | 0.29 N/m |

- **Every placement that was tried is carried**, with the gap error away from the loads at 1 to 2 mm, the station pulls at 0.1 to 0.2 MN and the LIMs under a quarter of their limit.
- **Equal loads at even places leave only the shapes that fit the pattern.** With m loads the casing has the shape of m waves, of 2m, and so on, and the sizes are the formula's (FORMULA R3: m x 1.78 N/m over the stiffness of the shape; 5.62, 3.86, 1.97, 0.99, 0.49 m for 2, 3, 6, 12, 24 against 5.61, 3.86, 1.97, 0.99, 0.49 m in the runs). The more places the same weight is spread over, the rounder the ring stays: the spread between the highest and the lowest point of the casing falls from 25 m with one load to 1 m with 24.
- **The ring as a whole gets smaller by 1.23 m for each spacecraft** (FORMULA R3, the breathing stiffness), and the cable's tension falls by 4.85 MN for each.
- **Unequal loads and loads off their even places bring the long shapes back**, in proportion to how uneven they are: a spacecraft moved 100 km puts 0.14 m of off-center shape on the ring, moved 1,000 km 1.4 m, and loads between half and one and a half spacecraft 4.8 m. None of this troubles the hold. So placement is a matter of how far the casing moves from the design circle, which matters for whatever else is fixed to it, and not a matter of whether the ring can be held.

The gap error at the loaded masses themselves was 10.4 to 17.6 mm in these runs. It goes with the size of the load (16 mm under the 7,500 t load) and with where the load falls between two masses of the model, and it is the coarse ring's own figure (Part A, item 4).

## Part G. Thirty days (SIM, logs `partG_thirty_days.txt`, `partG2_six_loads_step.txt` and `partG3_six_loads_thirty_days.txt`, figure `figG_thirty_days.png`)

The arrangement of this round on the ring of 720 masses. The loads are put on over the first day and then stand. The first three runs were stepped at 0.10 s to save computing, where the other parts use 0.08 s. That turned out to matter for one figure of the six-spacecraft run, so that case was run again with smaller steps, first for 4 days and then for the full 30.

| Run | Step | Gap error away from the loads: largest ever | last day | At a loaded mass | Pull change at a line station: largest ever | last day | LIMs, largest | Energy left over, of 1.29e20 J | Angular momentum change, share of the whole |
|---|---|---|---|---|---|---|---|---|---|
| One spacecraft, 30 days | 0.10 s | 1.58 mm | 1.35 mm | 10.7 mm | 0.147 MN | 0.091 MN | 0.250 N/m | -6.7e5 J | 6.8e-8 |
| One spacecraft, 10 days, lines 40.8 s late | 0.10 s | 1.63 mm | 1.36 mm | 10.6 mm | 0.172 MN | 0.104 MN | 0.250 N/m | +4.9e6 J | 6.8e-8 |
| Six spacecraft, 30 days | 0.10 s | 6.5 mm (the step's ripple, see below) | 4.8 mm | 15.6 mm | 0.102 MN | 0.085 MN | 0.241 N/m | +4.0e5 J | 4.1e-7 |
| Six spacecraft, 4 days | 0.08 s | 1.57 mm | 1.56 mm | 10.7 mm | 0.102 MN | 0.086 MN | 0.241 N/m | -1.9e6 J | 4.1e-7 |
| Six spacecraft, 4 days | 0.05 s | 1.57 mm | 1.35 mm | 10.6 mm | 0.103 MN | 0.085 MN | 0.241 N/m | -1.8e6 J | 4.1e-7 |
| Six spacecraft, 30 days | 0.08 s | 1.57 mm | 1.47 mm | 10.7 mm | 0.102 MN | 0.084 MN | 0.241 N/m | +1.5e6 J | 4.1e-7 |
| Six spacecraft, 30 days | 0.05 s | 1.57 mm | 1.33 mm | 10.6 mm | 0.103 MN | 0.083 MN | 0.241 N/m | +3.6e6 J | 4.1e-7 |

(The figure "at a loaded mass" is the coarse ring's own, Part A item 4.)

**One spacecraft, 30 days: nothing drifts.**

- The gap error away from the load is 1.58 mm at its largest, while the load comes on, and between 1.30 and 1.37 mm on every day after the second.
- The casing's shapes on the last day are the formula's: mean radius -1.2225 m, off-center 9.6722 m, oval 2.8081 m, then 1.2864, 0.7313 and 0.3274 m for the shapes of 3, 4 and 6 waves (FORMULA R3: -1.220, 9.672, 2.808, 1.287, 0.732, 0.328 m). They hold to under 0.1 mm from day to day at the end.
- The casing stands between 8.92 m inside and 15.77 m outside the design circle. The cable's tension is 4.84 MN lower than without the load (FORMULA R3: 4.85 MN).
- The line stations change their pull by 0.15 MN at most while the load comes on and by 0.09 MN after that. The LIMs stay at 0.25 N/m of their 1.6 N/m, and the casing slides 2.5 m along the ring at most.
- The books balance. After the work of the bearing, the lines, the LIMs and the load is counted, 6.7e5 J are left over out of 1.29e20 J, and the angular momentum of the whole changes by 7 parts in 100 million.

**With the lines 40.8 s late (spools on the ground), 10 days: the same.** The off-center shape is 9.693 m after the first days and settles to 9.673 m. The stations pull a little more, 0.104 MN against 0.091 MN.

**Six spacecraft, 30 days: nothing drifts.** At a step of 0.08 s the gap error away from the loads is 1.57 mm at its largest, while the loads come on, and 1.47 to 1.52 mm in every 5-day stretch after the first. At 0.05 s it is 1.34 to 1.38 mm. The line stations change their pull by 0.10 MN at most and by 0.08 MN at the end, and the LIMs stay at 0.24 N/m. The casing stands 7.359 m inside the design circle on average, with a six-wave shape of 1.964 m, 0.492 m of 12 waves and 0.122 m of 24 (FORMULA R3: 1.97 and 0.49 m). The tension is 29.11 MN lower, which is six times the figure for one spacecraft. These figures agree to three places between the runs at the three steps.

**The gap in the six-spacecraft run at 0.10 s carries a ripple that belongs to the step.** In that run the gap error away from the loads is 1.7, 3.9, 5.5, 6.35 and 6.5 mm over the first five days. After that it does not grow further. It swings between 3.5 and 5.5 mm about every 10 days, the swings get smaller, and it stands near 4.6 mm at the end. It is a ripple of 102 waves around the ring, 3.2 mm in size on the last day, and at a loaded mass it adds up to 15.6 mm (over 15 mm for the first time after 84.6 hours). Three things say that it is the model's step and not the ring:

- The same case stepped at 0.08 s and at 0.05 s has no such ripple. The gap error away from the loads is 1.3, 1.6, 1.5 and 1.6 mm over the first four days at 0.08 s and 1.1, 1.6, 1.4 and 1.35 mm at 0.05 s, where the run at 0.10 s had already reached 6.35 mm. Over the full 30 days they stay there (the last two rows of the table). At the end of those 30 days the short shapes in the gap are 0.2 mm each at both steps, in an even band from 78 to 108 waves. That is what the six loaded masses of the coarse ring give on their own (FORMULA: six masses out of 720 standing 10.6 mm off put 2 x 10.6 mm x 6/720 = 0.18 mm into every shape whose number of waves is a multiple of 6). At 0.10 s the one shape of 102 waves stands at 3.2 mm.
- The formula of the arrangement has no slow shape near 102 waves. A shape of that length dies in a tenth of an hour (FORMULA R1).
- 102 is 6 times 17, so the ripple is one that six loads at even places can feed. In the one-spacecraft run at the same step the shape of 102 waves is also the largest short one, at 0.07 mm.

The step of 0.10 s is close to the 0.12 s at which the arrangement stops running at all (R11). I did not work out why six even loads bring the ripple up at that step when one load does not. The growth table of Part R0 did not show it, because that table follows each shape for 3 hours from a small start and the ripple needs days and six loads.

So the 30-day figure for six spacecraft is the one from the runs at 0.08 s and 0.05 s, 1.3 to 1.5 mm away from the loads, and the 3 to 6.5 mm of the run at 0.10 s is not a figure for the ring. Long runs of this arrangement with several even loads should be stepped at 0.08 s or less.

## What is not shown

In the order in which I think they matter.

1. **How the ring answers a whole launch.** Part D shows one pass over 130 km of straight track. The cable takes the sled's whole impulse and carries it away, and the straight model ends before that goes anywhere. A launch gives the ring 7.0e12 N s outward over 190 minutes, with a pull of 1.27 GN at the end that travels around the ring (FORMULA R6). No run of this round has a moving load on the ring. Until one does, the answer to "can a sled be launched past a factory" is open, and so is the question of what the lines and the gap have to do during a launch.
2. **The cable across its fibers.** Every model moves each cross-section of the cable as one piece. The book has no stiffness for the cable across its fibers and no final cross-section. For a load on 124 m, and more so for the spacecraft on a sled, the push may not have time to cross the cable (Part D, item 5).
3. **The casing's truss.** The book gives no bending stiffness for the casing. Paul's pattern of tracks ahead and behind the load only lowers the force under the load if there is a truss of about 2e14 N m^2 (Part A, item 3).
4. **The line as a spring.** The lines are a pure delay in the runs. A 700 km line is a soft spring (126 N/m for a 15 mm line), and a spool that has to make a pull through that spring has to reel kilometers (Part C, item 3). The spool's speed and power were worked out by formula and not simulated.
5. **How the casing's height is measured to a millimeter** all around the ring every 10 to 30 s (Part C, item 4).
6. **The fine model with a slow load.** The fine straight model put its loads on in 5 to 15 s, which is far faster than any real load, and the gap error while they came on was 50 to 124 mm tens of kilometers downstream. The slow loads were run on the ring model only, whose masses are 62 km apart.
7. **The join between the two models is an argument and not a run.** No single model has both the 20 m spacing at the load and the whole ring (Part A, item 4).
8. **The one-wave shape with late lines and no shift**: the run grows at 0.29 per 1,000 s where the formula gives none. With the shift both die. I have not found the reason for the difference.
9. **The topping up was simulated in days, not months**, and with a reaction line hold that is ASSUMED (Part B, item 2).
10. **Heat in the tracks' coils and plates** during a pass was not looked at. It is the subject of the book's Chapter 7.
11. **The room for the lines' controller.** With spools on the ground the spring for the shape of 12 waves has to sit between 0.85 and 1.3 N/m^2 (Part C, item 5). A spring that differs from shape to shape was not tried, and how the room moves with the ring's mass, speed and tension was not worked out.

## The assumed figures and their sweeps

| Assumed figure | Used | Swept over | What moved |
|---|---|---|---|
| Bearing stiffness (fine model) | 1e7 N/m^2 | 3e6 to 2e7 | gap error 0.08 to 0.10 mm with the known corner (A, item 2) |
| Share of the cable's shape the casing copies | 1/1.5 | 1/1.3 to 1/2 | the same |
| Rate time of the law (fine model) | 1 s | 0.3 to 2 s | the same |
| Smoothing length (fine model) | 5 km | 2, 5, 10, 20 km | 0.08 to 0.10 mm with the known corner; 0.9 to 19.8 mm at the load with a flat reference (A, item 1) |
| How well the load is known | exactly | 5% and 20% too small | 1.2 and 4.5 mm at the load without trim (A, item 2); on the ring 4.6 mm and 0.35 MN for 5% (C, item 1) |
| Length of casing under the load | 124 m | 1, 2, 5, 10 km, square and ramped ends | force for each meter and bow; the turn does not move (A, item 5) |
| Truss stiffness of the casing | none | 2e12 and 2e14 N m^2 | Paul's pattern only helps at 2e14 (A, item 3) |
| Frame stiffness of the casing for bending waves | 2e12 N m^2 | 2e11 to 2e14 | wave speeds; no bending wave outruns the sled at any of them (D, item 4) |
| Loss factor of the cable | none in the runs | 0.01, 0.05, 0.2 | heat of a pass, joules to a kilojoule (D, item 3) |
| Specific heat of the cable | 700 J/kg K | not swept | only the upper bound on warming |
| Cable cross-section shape | square, 7.39 m | not swept | bending strain and crossing time (D, items 3 and 5) |
| Sled's zone commanded ahead | 75 ms at one place, ends of one coil rise time | with and without | without it the pull is 4 to 9 times the rating at 20 and 30 km/s (D, item 1) |
| Ring model: masses and step | 720 and 0.08 s | 1,440 masses; 0.04, 0.05 and 0.10 s | growth table unchanged; the figure at the loaded mass halves (A, item 4); at 0.10 s six even loads bring up a ripple of 102 waves in the gap over days, which the smaller steps do not have (G) |
| Ring model: bearing stiffness and smoothing | 3e4 N/m^2 and 200 km | 100 km with 1,440 masses (E) | see Part E |
| Lines: stations | 48 | 24, 30, 36, 90 on the quiet ring; 24 with a load | all hold; pull for each station goes with its length of ring (C, items 3 and 5) |
| Lines: delay | 0 and 40.8 s | 81.6 s | 81.6 s is close to the edge (C, item 2) |
| Lines: spring | 1 N/m^2 | 0.5, 0.85, 2 (SIM); 0.05 to 12 (FORMULA) | below 0.85 the gap is lost in hours; with spools on the ground above 1.3 a shape grows slowly (C, item 5) |
| Lines: brake | 100 N s/m^2 | 50, 200 (SIM); 10 to 600 (FORMULA) | with spools on the ground 75 to 200 holds; 50 lets the one-wave shape grow over days (C, item 5) |
| Lines: shapes held | 1 to 20 waves | not swept | |
| Lines: time for the reference to follow | 12 h | 3 h (SIM); 1 to 48 h (FORMULA) | 6 h or more holds with spools on the ground; 3 h lets the one-wave shape grow over days (C, item 5) |
| Lines: measurement | every step, every mass | every 10 to 300 s; 48 to 180 places; 1 and 10 mm | C, item 4 |
| LIMs' hold along the ring | 0.1 N/m^2, 69 N s/m^2, cap 1.605 N/m | not swept in this round | the largest use in a run that held was 0.46 N/m |
| Reaction lines' hold during topping up | 1 N/m^2 | not swept | the slide scales with it (B, item 2) |
| Time over which a load comes on | 12 h and a day | 1 minute to a day (E) | see Part E |
