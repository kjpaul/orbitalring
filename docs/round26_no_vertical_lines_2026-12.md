# Round 26: Section 11.6 with no vertical lines in the hold, and what holds the ring in its own plane (8 December 2026)

Brief: `Vol_III/Claude_Code_instructions_round26_no_vertical_lines_2026-12-08.md`.
Tool: `tools/round26_no_vertical_lines.py` (about 70 seconds). Log: `runs/round26_logs/round26_no_vertical_lines.txt` and `.json`.

Nothing in `Vol_III` was written. No default was changed. Rounds 20 to 25 and their logs were read and not edited. Every number below is from the tool's log.

The folder `runs/round26_logs/` also holds the log of an earlier round 26 (21 November, `round26_two_tables`, Chapters 4 and 5). The two do not share a file name.

## Short answers

**Part A.** With the 445 vertical lines out, the hold along the ring is 14,405 N/m in place of 15,230 N/m, 5.4% less. Every swing and every offset grows by 1% to 6%. Seven of the rows do not have the hold in them and stay as they are. The table is below.

**The one-way layout.** With no vertical lines, the hanging-line model gives no resting place for reaction lines that all lean the same way. Their pull along the ring never falls to zero. At 112 km toward the anchorages the lines lie down at the ground, still pulling a quarter of their design pull, and the model ends there. The book's "19 km" needs the guide lines and cannot stay as it is.

**The freed mass.** Put into the reaction lines, it makes each line 79.6 t in place of 61.2 t and the hold 18,746 N/m, 30% more than the present lines give alone.

**Part B.** The lines do not hold the ring in its own plane. A ring that sits one meter off-center is pushed on by gravity with 2.90 MN. The 3,558 reaction lines pull it back with 0.025 MN, 0.9% of that. The old 445 vertical lines would have added 0.019 MN, so taking them out is not what leaves the ring unheld: it was not held in its plane with them either. If nothing else acts, the shift doubles every 15 minutes [derived from one equation, not simulated]. The LIMs and the bearing cannot hold it, because their forces are inside the ring. The lines can, if their pull is changed from the spools: 1.6 kN at each line for each meter of shift held.

The sentences of Chapter 17 ("On Earth the anchor lines hold the ring in place") and of Chapter 11's opening ("The anchor lines also hold the ring in place") are true only if the lines are worked as an active hold. As passive lines they give back less than 1% of what is needed. That is for Paul to rule on.

## Part A: old against new

Layout F2's reaction lines are read from round 24's log and are not changed: 3,557.9 lines in opposed pairs every 25 km, 61.19 t each, built for 244.52 kN along the ring, 4.0487 N/m each. The method is round 25's with the number of guide lines set to zero. The launches and the braking come from `lsm_simulation.py` as before, and the three runs reproduce the logs of rounds 20 and 21 to the last digit.

"Old" is round 25's log. "New" is this round.

| What the book prints | The book's value | Old | New | Does it depend on the hold? |
|---|---|---|---|---|
| Hold along the ring | 15,200 N/m | 15,230 N/m | 14,405 N/m | yes |
| Period of the swing | 37,200 s | 37,194 s | 38,244 s | yes |
| Period of the swing | about 10.3 hours | 10.33 h | 10.62 h | yes |
| Sudden push of the design launch's impulse, nothing to damp it | 3.4 km | 3.41 km | 3.51 km | yes |
| Simulated design launch, undamped, sled not braked | 2.9 km | 2.90 km | 3.01 km | yes |
| Simulated design launch, undamped, sled braked | 3.8 km | 3.81 km | 3.87 km | yes |
| LIMs damping at the critical rate: how far out, not braked | 1.0 km | 1,050 m | 1,090 m | yes |
| LIMs damping at the critical rate: how far out, braked | 1.0 km | 1,048 m | 1,087 m | yes |
| Time when the casing is farthest out | 3.3 hours | 3.32 h | 3.35 h | yes |
| Back within 1% of its place | 14 hours | 14.2 h | 14.6 h | yes |
| Back within 1%, sled braked | 15 hours | 14.8 h | 15.1 h | yes |
| LIM push, of the 71 MN they have | 28 MN | 27.52 MN | 27.15 MN | yes |
| LIM push with the braking | 40 MN | 40.27 MN | 39.62 MN | yes |
| Lean of a 700 km line at that swing | 1.0 km over 700 km, 0.09° | 0.0860° | 1.09 km, 0.0892° | yes |
| Change in a reaction line's pull at that swing | 4.2 kN | 4.25 kN | 4.41 kN | yes |
| The same, of 245 kN | 1.7% | 1.74% | 1.81% | yes |
| Rotation of the casing | 0.0085° | 0.00850° | 0.00883° | yes |
| Crewed launch at the 3 g limit: length of the push | 56 minutes | 56.0 min | 56.0 min | no |
| Crewed launch: swing | 0.65 km | 650 m | 669 m | yes |
| Crewed launch: swing with the sled braked | 0.5 km | 513 m | 522 m | yes |
| Return of ten empty pods: length of the push | 13 minutes | 13.2 min | 13.2 min | no |
| Ten empty pods: swing | 0.2 km | 224 m | 230 m | yes |
| Ten empty pods: swing with the sled braked | 70 m | 71 m | 71 m | yes, below the digits shown |
| Four design launches at once, along the ring on each line | 94 kN, against 245 kN | 93.6 kN | 93.6 kN | no |
| Seven braked design launches a day: mean push | 12.2 MN | 12.15 MN | 12.15 MN | no |
| Seven braked a day: where the casing sits | 0.8 km | 798 m | 844 m | yes |
| Seven braked a day: swing about that point | 78 m | 78 m | 78 m | yes, below the digits shown |
| Fourteen braked a day: where the casing sits | 1.6 km | 1,596 m | 1,687 m | yes |
| Seven unbraked a day: where the casing sits | 1.6 km | 1,636 m | 1,729 m | yes |
| Seven unbraked a day: swing | 103 m | 103 m | 104 m | yes |
| Change in a line's pull at seven braked a day | 3.2 kN, 1.3% | 3.25 kN, 1.33% | 3.44 kN, 1.41% | yes |
| Change in a line's pull at fourteen braked a day | 6.6 kN, 2.7% | 6.56 kN, 2.68% | 6.94 kN, 2.84% | yes |
| Fourteen a day: the tighter line's top tension above the working stress | 1.4% | 1.34% | 1.41% | yes |
| Fourteen a day: the slacker line's pull, of its design pull | 97% | 97.4% | 97.2% | yes |
| Momentum left in the cable for each braked design launch | 0.033 m/s | 0.0326 m/s | 0.0326 m/s | no |
| The same in a year at seven a day | 83 m/s | 83.3 m/s | 83.3 m/s | no |

### The rows that do not depend on the hold

- The lengths of the pushes (56 and 13 minutes). They come from the launch simulation.
- Four launches at once, 94 kN on each line. This is the thrust divided by the number of reaction lines.
- The mean push of a day's traffic, 12.2 MN. This is the net impulse of a braked launch times seven, divided by a day.
- The momentum left in the cable, 0.033 m/s and 83 m/s. This is the net impulse divided by the cable's mass.
- The 245 kN that a line is built for, and the 71 MN of the LIMs.

### What changes at the digits the book prints

| Book's figure | Becomes |
|---|---|
| 15,200 N/m | 14,400 N/m |
| 37,200 s, about 10.3 hours | 38,200 s, about 10.6 hours |
| 3.4 km (sudden push) | 3.5 km |
| 2.9 km and 3.8 km (undamped) | 3.0 km and 3.9 km |
| 1.0 km (damped) | 1.1 km |
| 3.3 hours | 3.3 or 3.4 hours (3.35 h in the run) |
| 14 hours | 15 hours (14.6 h) |
| 28 MN and 40 MN | 27 MN and 40 MN |
| 1.0 km over 700 km, 0.09° | 1.1 km over 700 km, 0.09° |
| 4.2 kN, 1.7% | 4.4 kN, 1.8% |
| 0.0085° | 0.0088° |
| 0.65 km and 0.5 km (crewed) | 0.67 km and 0.5 km |
| 0.2 km and 70 m (pods) | 0.2 km and 70 m, no change |
| 0.8 km and 78 m (seven braked a day) | 0.8 km and 78 m, no change (844 m in the run) |
| 1.6 km (fourteen braked a day) | 1.7 km |
| 1.6 km and 103 m (seven unbraked a day) | 1.7 km and 104 m |
| 3.2 kN and 6.6 kN, 1.3% and 2.7% | 3.4 kN and 6.9 kN, 1.4% and 2.8% |
| 1.4% and 97% (fourteen a day) | 1.4% and 97%, no change |

The phrase "lean of the lines" in Section 11.6 was the lean of a vertical line. With no vertical lines in the regular layout, the figure is a 700 km line's lean for a reader's sense of scale only. The reaction lines themselves stand 50.73° from the vertical at the ground at rest, 50.49° in the tighter line and 50.98° in the slacker line at the 1,090 m swing.

The lines solved at the casing's offset give back the mean push to within 0.02%, so the offsets from the straight-line hold stand. At the largest place in the table (3.5 km, fourteen unbraked a day with the swing) the slacker line still pulls 94.4% of its 244.5 kN. No line of a pair comes near slack.

### Extra answer 1: the one-way layout

Section 11.6 says that reaction lines which all leaned the same way "would drag the casing toward their anchorages until the guide lines leaned enough to hold it", and that one line every 50 km "would come to rest 19 km along the ring from its design place".

The tool first reproduces that figure: with two guide lines every 50 km as pendulums the casing rests 18.7 km toward the anchorages, the lines at 74.2% of their design pull. This is round 24's number.

With no vertical lines the casing would rest where the reaction lines' pull along the ring is zero. In the hanging-line model that place does not exist.

| Casing's place, toward the anchorages | Pull along the ring, of the design pull |
|---|---|
| 0 km (the design place) | 100% |
| 18.7 km (the old rest, with guide lines) | 74.2% |
| 100 km | 28.2% |
| 111.9 km, the line 89.8° from the vertical at the ground | 25.3% |
| 112.2 km | no hanging shape found; the model ends |

So the model gives no number. What it does say is that such a layout is dragged at least 112 km, to where the lines' lower ends lie on the ground. What happens after that needs a line that lies along the ground, and round 9's model does not have one.

### Extra answer 2: the reaction lines re-sized to the whole 6.37 kg/m (a side row)

| | The present lines (kept) | Re-sized to 6.37 kg/m |
|---|---|---|
| Times the design line | 2.6112 | 3.3983 |
| Mass of one line | 61.19 t | 79.63 t |
| Diameter at the ground | 5.98 mm | 6.82 mm |
| Diameter at the top | 9.08 mm | 10.36 mm |
| By the chapter's rule of parallel lines | 3 lines of 3.45 mm | 4 lines of 3.41 mm |
| Pull along the ring | 244.52 kN | 318.22 kN |
| Tension at the ground | 350.5 kN | 456.2 kN |
| Tension at the top | 809.6 kN | 1,053.6 kN |
| N/m for each line | 4.0487 | 5.2690 |
| Hold along the ring | 14,405 N/m | 18,746 N/m |
| Period | 38,244 s, 10.62 h | 33,524 s, 9.31 h |
| Lines for each meter of ring | 4.895 kg/m | 6.371 kg/m |
| All the lines | 217,698 t | 283,317 t |
| Design launch, LIMs damping: farthest | 1,090 m | 909 m |
| Seven braked a day: the casing sits at | 844 m | 648 m |
| Fourteen braked a day | 1,687 m | 1,296 m |

The freed mass is the 445 guide lines' 1.475 kg/m, 65,619 t. With the present lines kept, the lines are 4.90 kg for each meter of ring, which is the 4.9 kg/m that Chapter 11 already prints for the reaction lines.

## Part B: what holds the ring in its own plane

This part is a study. It changes no default and no number in the book.

### B1. The force that grows when the ring sits off-center

**Model.** The cable and the casing together are one circle of radius a = 7,078.137 km with the same mass on every meter: 103,569.3 + 12,000 = 115,569.3 kg/m, 5.1397 × 10¹² kg in all. The Earth pulls each kilogram toward its center with g(ρ) at the distance ρ. The circle is moved by d in the plane of the equator, without turning and without changing shape.

**Derivation.** Take a point of the circle at the angle θ from the direction of the shift. To first order in d it is now at ρ = a + d cos θ from the Earth's center, and the direction from it to the Earth's center has turned by (d / a) sin θ. Two things change the pull on that point:

- its size, by −g′(a) d cos θ along the outward radius (it is farther from the Earth and is pulled less);
- its direction, by −(g / a) d sin θ along the circle.

Take both along the direction of the shift and average around the circle. The first gives −g′ d cos² θ and the second −(g / a) d sin² θ, and cos² θ and sin² θ both average one half. The force on each kilogram is

f = ½ (−g′(a) − g(a) / a) d.

For g = GM / ρ², g′ = −2 GM / ρ³, and

f = ½ (GM / a³) d.

It is in the direction of the shift. The side of the ring that came nearer to the Earth is pulled harder, so the force grows with the shift and the place at the center is not stable. This is Chapter 17's statement.

With the Earth's flattening in the plane of the equator, g = (GM / ρ²)(1 + (3/2) J2 (R_E / ρ)²), the same steps give f = ½ (GM / a³)(1 + 3 ε) d with ε = (3/2) J2 (R_E / a)² = 1.319 × 10⁻³, a change of 0.4%.

**Check.** The tool adds up the pull around the moved circle at 7,200 points and divides by the shift.

| Shift | Point-mass Earth, summed | Formula | With J2, summed | Formula |
|---|---|---|---|---|
| 1 m | 5.620189 × 10⁻⁷ /s² | 5.620189 × 10⁻⁷ | 5.642421 × 10⁻⁷ /s² | 5.642421 × 10⁻⁷ |
| 100 m | 5.620189 × 10⁻⁷ | | 5.642421 × 10⁻⁷ | |
| 10 km | 5.620201 × 10⁻⁷ | | 5.642434 × 10⁻⁷ | |
| 100 km | 5.621451 × 10⁻⁷ | | 5.643697 × 10⁻⁷ | |

**Result.**

| | Value |
|---|---|
| GM / a³ | 1.124038 × 10⁻⁶ /s² |
| Force on each kilogram for each meter of shift | 5.6424 × 10⁻⁷ N |
| Force on the whole ring for each meter of shift | 2.900 MN |
| Of it, on the cable | 2.599 MN |
| Of it, on the casing | 0.301 MN |
| As a load around the ring, (m + M)(GM / a³) d cos θ | 0.130 N on each meter, for each meter of shift |

**Does the moving cable change the answer?** Not the force. Gravity acts on mass where the mass is, whatever its speed. The sum above holds for the cable as long as the cable's mass stays even around the circle, and it does: the cable is a closed loop that hardly stretches, so the same length of it lies on every meter of the circle. The part of the pull that acts along the cable is carried by a small change of tension around the ring, 0.116 N for each meter of shift against 683 GN, a change of strain of 4 × 10⁻¹⁵. A ring of loose particles would be different. It would bunch up where it runs slower, and its answer would not be the rigid hoop's.

The cable's speed does not enter the equation of the shift either. If the circle moves by d(t) without turning, a piece of the cable is at d(t) + a e(θ₀ + v t / a), where e is the unit vector from the circle's center. Its acceleration is d″ plus the same turn toward the circle's center that it had before the shift, and the tension and the bearing already supply that turn. No term with the cable's speed times d′ appears. So

(m + M) L d″ = (the gravity term) − (what the lines give back).

This is a derivation and not a simulation. The repository has no model of the ring moving in its own plane.

### B2. What the lines give back

Round 9's function `spring` moves a line's top along the ring only. Its equations are written out again in the tool with the top also raised by z, and nothing else changed: the line is built for its design shape at 12.5 GPa with a modulus of 500 GPa, and the tension at the ground and the line's moment about the Earth's center are found for each place of the top. The check is the line's stiffness along the ring, 1.5505 N/m here and 1.5505 N/m in rounds 9 and 23.

**One line.**

| | Design reaction line | Layout F2's line (2.6112 of it) | Old vertical guide line |
|---|---|---|---|
| Tension at the top | 310.0 kN | 809.6 kN | 2,255.3 kN |
| Pull toward the Earth, V | 295.6 kN | 771.8 kN | 2,255.3 kN |
| Pull along the ring | 93.64 kN | 244.52 kN | 0 |
| Rise of the downward pull for each meter the top rises, k_v | 3.754 N | 9.803 N | 85.49 N |
| Rise of the pull along the ring for each meter along the ring, k_x | 1.5505 N | 4.0487 N | 1.856 N |

The reaction line's k_v is the same with steps of 100 m and of 1 km (3.7541 and 3.7543 N/m). The guide line's 85.49 N/m agrees with a straight line that only stretches, E divided by the sum of ds / A, which gives 85.66 N/m. A reaction line gives much less for each meter of rise than a vertical line because it hangs in a curve, and a rise mostly takes the curve out.

**All the lines, for a shift d of the whole ring.** At the angle θ the casing rises by d cos θ and moves along the ring by d sin θ. A pair of lines gives back 2 k_v d cos θ toward the Earth and 2 k_x d sin θ along the ring. The cross terms of its two lines (a rise changes the pull along the ring, and the other way around, 2.18 N/m in the design line) are equal and opposite in the two lines of a pair and cancel. The standing downward pull V of every line also turns with the direction to the Earth's center, as the weight does in B1. Taken along the shift and summed over n lines spread evenly around the ring:

K_lines = (n / 2)(k_v + k_x) + n V / (2 a).

| Lines | Number | From the rise | From the move along the ring | From the turn of V | All | Of the 2.900 MN/m |
|---|---|---|---|---|---|---|
| Reaction lines of layout F2 (kept) | 3,557.9 | 17,438 N/m | 7,202 N/m | 194 N/m | 24,835 N/m | 0.86% |
| The old vertical lines, one every 100 km | 444.7 | 19,010 N/m | 413 N/m | 71 N/m | 19,494 N/m | 0.67% |
| Both (the old layout) | | | | | 44,328 N/m | 1.53% |

### B3. The two compared

| | For each meter of shift |
|---|---|
| Gravity pushes the shifted ring on with | 2.900 MN |
| The reaction lines pull it back with | 0.025 MN |
| Left over | 2.875 MN |

The lines alone do not hold the ring in its plane. They give back 0.9% of what gravity adds. The old vertical lines would have brought that to 1.5%.

**How fast the shift grows** [from the equation of B1, not simulated]. With nothing else acting, d″ = (5.6424 × 10⁻⁷ − 4.83 × 10⁻⁹) d, so the shift grows as exp(t / 1,337 s). It doubles every 15.4 minutes. A shift of 1 m becomes 1 km in 2.6 hours. With no lines at all the time is 1,331 s, so the lines make no difference to it that matters.

**What would hold it.**

1. **Not the LIMs and not the bearing.** They act between the cable and the casing. Their forces add to zero on the ring as a whole, so they cannot move its center. Only something outside the ring can: the Earth's gravity, the lines, or mass thrown off.
2. **The lines, with their pull changed from the spools.** A change of each line's downward pull that goes as cos θ around the ring, with the value dV at the two ends of the line of the shift, gives n dV / 2 along the shift. To cancel the 2.875 MN/m, dV = 2 × 2.875 × 10⁶ / 3,557.9 = 1,616 N for each meter of shift, 0.21% of a line's 771.8 kN downward pull. A line gains 9.80 N for each meter its top is pulled down, so that change of pull is 165 m of line taken in or let out for each meter of shift.

| Shift held | Force on the ring | Change of pull at the ends of the shift's line | Of the 771.8 kN | Line taken in or let out there |
|---|---|---|---|---|
| 1 m | 2.88 MN | 1.62 kN | 0.21% | 0.16 km |
| 5 m | 14.4 MN | 8.08 kN | 1.05% | 0.82 km |
| 10 m | 28.8 MN | 16.2 kN | 2.09% | 1.65 km |
| 50 m | 144 MN | 80.8 kN | 10.5% | 8.24 km |
| 100 m | 288 MN | 162 kN | 20.9% | 16.5 km |
| 1 km | 2,875 MN | 1,616 kN | 209% | 165 km |

The lines stand at 12.5 GPa, so there is no room upward. The change would have to be a letting-off on one side of the ring, or the lines would have to be built a little heavier than their standing pull needs. The table says that a hold of this kind has to catch the shift while it is a few meters. At 100 m it needs a fifth of every line's pull, and at 1 km it is out of reach.

This is arithmetic on the line's stiffness. No control loop was modeled. The sensing of the shift, the speed of the spools and the lines' own swing are not in it.

3. **Not computed:** thrusters on the casing, a change of the ring's mass around its length, the timing of launches. The repository has no model for them.

### B4. Found on the way: the Earth's own field pushes the ring off-center

The brief did not ask for this. It came out of the same sum and it bears on what the hold has to do.

The uneven part of the Earth's field pulls on the ring unevenly around the equator. Summed around the whole ring, the pulls leave a net force in the plane of the equator that stands still in the Earth's frame. Only the terms of order 1 survive the sum. For the potential term (GM / r)(R / r)ⁿ P_n1(0)(C_n1 cos λ + S_n1 sin λ), the radial pull is −(n + 1) f P (C cos λ + S sin λ) and the eastward pull is f P (−C sin λ + S cos λ), with f = (GM / r²)(R / r)ⁿ. Along the direction of longitude 0 the mean around the ring is −n f P_n1(0) C_n1 / 2, and along 90° E it is the same with S_n1. P_n1(0) is zero for even n, so only odd degrees count. The tool checks the formula against all terms to degree 12 added up on a grid around the ring; the two agree to the last digit printed.

| EGM2008 to degree | Net pull on each kilogram | Toward longitude | On the whole ring | On the casing alone |
|---|---|---|---|---|
| 3 | 2.894 × 10⁻⁵ m/s² | 7.0° E | 148.7 MN | 15.4 MN |
| 12 | 3.371 × 10⁻⁵ | 10.7° E | 173.3 MN | 18.0 MN |
| 36 | 3.553 × 10⁻⁵ | 9.9° E | 182.6 MN | 19.0 MN |
| 120 | 3.552 × 10⁻⁵ | 10.1° E | 182.6 MN | 19.0 MN |
| 360 | 3.552 × 10⁻⁵ | 10.1° E | 182.6 MN | 19.0 MN |

The net force is 183 MN, toward 10° E. For scale, the design launch pushes with 83 MN and the LIMs have 71 MN.

**Where the ring balances** [statics only, not simulated]. The push of B1 cancels this force where the ring's center is 62.9 m from the Earth's center, toward 190° E, turning with the Earth. The formula is d = F / (K_grav + M ω² − K_lines), where the ω² term is the Earth's turning and is 0.9% of the gravity term. With no lines the figure is 62.4 m.

That balance is the unstable one of B3. A hold that keeps the ring at the balance needs no steady force. A hold that kept the ring centered on the Earth would have to carry 183 MN all the time, which is 103 kN at the lines at the two ends of that line, 13% of their downward pull. So the place to hold the ring is 63 m off-center, not on center.

Not computed: how the cable and the casing share this force through the bearing, and the ring's change of shape under the same field. This section is the rigid shift only. The higher orders of the field bend the ring and were not looked at.

## Assumptions

| Assumption | Value | Where it matters |
|---|---|---|
| The ring shifts as a rigid circle, cable and casing together | | B1, B3, B4. The bearing holds the casing to the cable. Shapes with two or more waves around the ring were not looked at. |
| The cable's mass stays even around the circle | strain change 4 × 10⁻¹⁵ for each meter | B1. Follows from the cable's stiffness. |
| The lines are spread evenly around the ring | 3,557.9 lines | B2. The sum over lines is taken as an average over θ. |
| The lines' own mass is not in the ring's mass | 4.9 kg/m against 115,569 kg/m | B1. |
| The mass of the ring is the cable with hardware and the casing | 115,569.3 kg/m | B1. Sleds, spreader arms and the array are not in it. |
| The Earth's field in B1 is the central term and J2 | J2 changes the result by 0.4% | B1. |

## What could not be computed

- **The motion in the plane.** The growth time comes from one equation for a rigid shift. Confirming it takes a time simulation of the cable and the casing in the plane of the equator with the bearing, the lines and the Earth's field. The repository has none.
- **The control.** Nothing in the repository models a spool that changes a line's pull on command. The figures of B3 are forces and lengths, not a design.
- **The one-way layout's resting place** with no vertical lines. The hanging-line model ends where the lines lie down.
- **The literature.** Breakwell (1981, "Stability of an Orbiting Ring") and Birch (1982, "Orbital Ring Systems and Jacob's Ladders", Part I) treat the stability of a ring in orbit. Neither was opened here, so the growth rate above is [unverified] against them. A search found the titles and no statement of the result that could be quoted.

## What the book session will want to look at

| Place in the book | What this round says |
|---|---|
| Section 11.6, Table 11.3, the Chapter 11 summary, Table 19.2 | The old-against-new table above. |
| Section 11.6, "until the guide lines leaned enough to hold it" and "19 km" | Needs the guide lines. With none, the model gives no resting place; the lines lie down at 112 km. |
| Section 11.6, "lean of the lines" | Was the lean of a vertical line. |
| Chapter 11's opening, "The anchor lines also hold the ring in place" | Along the ring, yes (14,405 N/m). In the ring's plane, toward and away from the Earth, the passive lines give back 0.9% of what gravity adds. |
| Chapter 17, Section 17.6, "On Earth the anchor lines hold the ring in place (Chapter 11)" | The same. True only if the lines' pull is worked from the spools as an active hold. [The growth rate is derived here and not simulated.] |
