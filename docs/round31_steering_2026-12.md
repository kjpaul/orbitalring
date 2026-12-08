# Round 31: steering the ring with the gap held (December 2026)

Brief: `Vol_III/Claude_Code_instructions_round31_steering_2026-12-08.md`.
Tool: `tools/round31_steering.py` (about 25 minutes for all parts; a part can be run by itself, for example `python tools/round31_steering.py A`). Logs: `runs/round31_logs/`, one text file and one JSON file for each part.
No default was changed. No earlier tool or log was edited. Nothing was written into `Vol_III`. Nothing here goes into the book.

The brief asked for a new session. It was carried out in the session that did round 30. The book session's quick check was not opened until this round's own versions of its six claims were written and run (Part 1 of the tool). The comparison is in "This round's own figures and the book session's check" below.

Every result is marked:

- **[SIM]** simulated in time with round 27's lumped masses (the full forces), with the steering added by subclassing.
- **[MODAL]** simulated in time with the equations of small motions, every shape stepped together, with true delays and with the commands limited at each place around the ring (round 30's engine).
- **[LIN]** from a formula: the roots of the equations of small motions, one shape at a time.
- **[formula]** worked by hand or from a closed expression, or summed in time from one.
- **[ASSUMED]** a figure the book does not give. Each is swept; the sweeps are listed near the end.
- **[SOURCE]** read from a document that was opened in this round. The page is in "Sources".

"Shape m" means m waves around the ring. Its wavelength is 44,473 km / m.

## The plain answer

**Does steering with the gap held work?**

**For a quiet ring: yes, in the equations and in both time simulations.** With the bearing holding the gap, each shape has exactly one growing motion, from the shift down to the bearing's cut-off at 47,500 waves (936 m). Small commanded changes of the gap's set point steer the shapes from 13 waves up, and the LIMs steer shapes 1 to 12. With sensors of today's kind the steering costs almost nothing: 0.9 mm of gap command and 0.011 N/m of thrust (rms), and the noise leaves 1.4 mm of cable motion in the ring, nearly all in the longest shapes, where it is not a change of the gap. The lumped masses are held by the law made from the formula [SIM, to shape 16].

It asks far less of the hardware than round 30's way. No lines. No bearing run as a pure force. Accelerometers at the sites, not millimeters from outside. Joints that carry 1e5 N, not 1e11.

**For a planned launch: yes, if the plan is right to a few parts in a thousand and the release is timed to a few hundredths of a second.** On the planned path the design launch moves the ring 41 m, changes the gap by 3.5 mm, and uses almost no steering [MODAL]. Paul's pre-bend, made for the whole ring, works: the ring is put on the path by small nudges up to an hour and a half ahead, and its own instability does the rest. What the plan may get wrong is small, because the commands are small: the whole load to 0.4 %, the spacecraft's mass to 0.65 %, the release to about 0.05 s. The sled's place has to be fed back into the plan as the launch goes.

**For a fault: no.** A 5,000 t spacecraft lost without warning leaves the ring 8 times beyond what the commands can bring back at 5 km/s and 140 times beyond at 30 km/s. The ring survives the unwarned loss of about 590 t at 5 km/s, 370 t at 10 km/s, 88 t at 20 km/s and 36 t at 30 km/s [formula; MODAL confirms the 20 km/s figure from both sides]. The book's reading that a track failure mostly gives an unplanned release and does not endanger the ring does not hold with this control. Nothing that was tried closes the gap of about sixty between those figures and 5,000 t.

**Where else it is thin.**

- **The whole control off.** From the quiet ring, the shortest shapes are beyond reach after about 3 s. A dead stretch of 10 km multiplies the shortest shapes by tens of thousands. Both limits come from the shortest growing shapes, and those are there because the bearing is stiff.
- **The gap command takes gap.** The figures use 50 mm of commanded set point, half of the 100 mm gap. With the 15 mm at which the protection acts today, every gap-side figure is 0.3 times as large.
- **The plan's 0.4 % covers the model too.** The plan is a prediction of how the ring answers a push. An error of 0.4 % in the ring's own figures (its growth rates, its mass, the bearing) counts the same as an error in the load. This was not tested.
- **A law built of sites needs the bearing's own bounce damped.** With a bare-spring bearing it fails. With a damper it holds, and the damper has a price (A3).
- **On day 0** the steering stops the runaway but leaves a steady drift (D3).

**A figure corrected.** Rounds 28 and 30 gave the LIMs 4.92 N/m. That is the first month's peak. At full speed the LIM simulation of the deployment gives 71.4 MN in all, 1.60 N/m, and this round uses that. With it, round 28's LIM figures for the long shapes (7 m of shape 1 within the thrust) become 2.3 m by its own law, and round 30's remarks on the LIMs holding the casing's place are three times too generous.

## This round's own figures and the book session's check

Part 1 of the tool was written and run before the folder `Vol_III/final_pass_scripts_2026-12-01/steering_check_2026-12-08/` was opened. The method turned out to be the same: the amount of each shape's growing motion, and the fact that a limited command can stop it only while that amount is under |β| × (limit) / (growth rate).

| Claim in the brief | The book session's check | This round, written first | Verdict |
|---|---|---|---|
| One growing motion for each shape from 1 to 16,000; with free joints a second, slow one at the short shapes | as stated | One at every shape from 1 to 47,500 with the joints locked (every 7th shape tested). With the joints free a second motion at shapes above about 1,500, e-fold 9 to 75 minutes | **Stands** |
| 50 mm of gap reaches 43 mm at shape 8, 83 at 16, 102 at 25, about 120 from 40 to 1,000; 2 to 22 mm at shapes 1 to 5 | 42.7, 82.7, 101.9, 120.0 mm; 1.6 to 21.8 mm | 43.2, 83.0, 102.0, 120.0 to 121.2 mm; 2.8 to 22.4 mm | **Stands.** By hand for the short shapes: 2.43 m for each meter of command |
| 1.6 N/m of thrust reaches 4.6 m at shape 1, 1.5 at 2, 0.36 at 5, 0.14 at 8, 0.055 at 12 | 4.56, 1.52, 0.36, 0.14, 0.055 m | 4.60, 1.52, 0.36, 0.14, 0.055 m | **Stands** |
| In time, with delays, the growing part dies for smaller starts, joints locked and free | run with a bearing spring of 1e5 N/m², not the 1e7 of its own table | [MODAL, 1e7] a start at 0.5 and 0.9 of the reach dies, one at 1.2 grows, at eleven shapes from 1 to 3,000 | **Stands** |
| The plan may be wrong by about 0.5 % if the error is never noticed | about 0.5 % (it takes the shapes above 100 from the push at that moment) | 0.40 % for the LIMs' shapes, 0.41 % for the gap's (the push still to come is summed) | **Stands, a little tighter** |
| A 5,000 t spacecraft let go without warning at 30 km/s leaves about 100 times what can be caught | about 100 | 153 times for the LIMs and 100 for the gap in Part 1 (shapes to 1,000); 124 and 141 in C3 with every shape counted | **Stands** |

Three differences that do not change a verdict. Its equations push the standing load along each body's own curve, and round 28's push it along the casing's; with the same form the two agree to the digits shown, and the form matters only for the gap's reach at shapes 1 to 5 (1.6 against 2.8 mm at shape 1). Its sums stop at 1,000 waves; a sudden event is felt by the shapes down to the cut-off, and that changes the release-timing figure a great deal (C2). It did not test all shapes at once with limits at each place, sensors, a dead stretch or the control off.

## Part A. Is it true?

### A1. The growing motions with the gap held

[LIN] Bearing spring 1e7 N/m². One motion grows at each shape; with the joints free a second appears at the short shapes.

| Shape | Wavelength | e-fold | Pattern runs over the casing at | Joints free |
|---|---|---|---|---|
| 1 | 44,473 km | 16.5 min | 1,190 m/s | one, 15.7 min |
| 5 | 8,895 km | 8.7 min | 7,394 | one |
| 12 | 3,706 km | 6.2 min | 7,829 | one |
| 100 | 445 km | 60 s | 7,927 | one |
| 1,000 | 44.5 km | 6.0 s | 7,926 | one |
| 3,000 | 14.8 km | 2.0 s | 7,906 | one |
| 10,000 | 4.4 km | 481 ms | 7,664 | two: 481 ms and 75 min |
| 30,000 | 1.5 km | 151 ms | 5,984 | two: 151 ms and 15 min |
| 47,000 | 946 m | 565 ms | 5,099 | two: 565 ms and 9.3 min |

The form of the standing push does not change the count or the times. The cut-off moves with the bearing's spring:

| Bearing spring | Shortest growing shape | Its wavelength | Fastest growth | 50 mm of gap command reaches, at 100; 1,000; 10,000 waves |
|---|---|---|---|---|
| 1e5 N/m² | 4,723 | 9.4 km | 1.5 s | 119 mm; 75 mm; does not grow |
| 1e6 | 14,977 | 3.0 km | 473 ms | 120; 114; 23 mm |
| 1e7 | 47,500 | 936 m | 150 ms | 120; 121; 75 mm |
| 1e8 | 150,642 | 295 m | 48 ms | 120; 121; 115 mm |

A softer bearing has fewer shapes to steer and slower ones. The reach does not depend on the spring where the shape is long against the cut-off, because the command works through the casing's mass. **So the steering sets no smallest stiffness.** The launch does: the bearing has to keep the gap under the sled. And a soft bearing is kinder to every fault in Part D.

### A2. What a limited command brings back, the delay, and the coils

[formula] By hand for the short shapes, from round 29's two equations with the casing set g closer to the cable:

(m_c + m_s) y_tt + 2 m_c v y_xt + (m_c v² − T) y_xx = m_s g_tt.

The casing is the reaction mass. The reach is (m_s / 2(m_c + m_s)) × (1 + (pattern speed / growth speed)²) = 2.43 m of cable for each meter of gap command.

With a delay the control acts on what the motion was, carried forward by its own model. The motion has grown by e^(growth × delay) before the command bites, so the reach falls by that factor.

| Shape | e-fold | 50 mm of gap reaches | 1.60 N/m of thrust reaches | The reach is halved by a delay of | The command swings at |
|---|---|---|---|---|---|
| 1 | 16.5 min | 2.8 mm | 4.60 m | 11.4 min | once in 10.4 h |
| 2 | 11.2 min | 5.5 mm | 1.52 m | 7.8 min | once in 1.1 h |
| 5 | 8.7 min | 22 mm | 0.36 m | 6.0 min | once in 20 min |
| 8 | 7.5 min | 43 mm | 0.14 m | 5.2 min | once in 12 min |
| 12 | 6.2 min | 67 mm | 0.055 m | 4.3 min | once in 8 min |
| 25 | 3.7 min | 102 mm | 0.008 m | 2.6 min | once in 225 s |
| 100 | 60 s | 120 mm | | 42 s | once in 56 s |
| 1,000 | 6.0 s | 121 mm | | 4.2 s | 0.2 Hz |
| 3,000 | 2.0 s | 115 mm | | 1.4 s | 0.5 Hz |
| 10,000 | 481 ms | 75 mm | | 333 ms | 1.7 Hz |
| 30,000 | 151 ms | 24 mm | | 104 ms | 4.0 Hz |

- **The coils' 10 ms is short against every figure in the table.** The fastest shapes lose 7 % of their reach to it.
- A LIM command that is 30 s late costs shape 12 a twelfth of its reach and shape 1 a thirtieth.
- The reach is in proportion to the limit. With 15 mm of gap command the short shapes reach 36 mm; with 2 mm, 4.8 mm.
- [MODAL, true delays of 30 s for the LIMs and 0.05 s for the gap] At shapes 1, 3, 5, 8, 12, 13, 25, 100, 400, 1,000 and 3,000: a start at 0.5 or 0.9 of the reach dies, and one at 1.2 grows, with the joints locked and free.

### A3. One control built of sites

[LIN] The law above is a sum over the whole ring for each shape. A law built of sites is the same law with each shape's row replaced by an average of the rows of the shapes near it: the shorter the stretch a site listens to, the wider the average. The rows change with the wavelength, so the stretch is counted in wavelengths. Tested with the gap command on shapes 13 to 3,000; the table gives the fastest growth that is left.

| A site listens to, each way | That is, at 3,000 waves; at 100; at 13 | Bearing a bare spring | With a damper across the gap, 1e3 N s/m² | 1e5 N s/m² |
|---|---|---|---|---|
| 0.3 wavelengths | 4 km; 133 km; 1,026 km | 79 ms | 80 ms | 122 ms |
| 1 wavelength | 15 km; 445 km; 3,421 km | 2.5 s | 2.8 s | 15 h |
| 3 wavelengths | 44 km; 1,334 km; 10,263 km | 25 s | 7 days, at shape 13 | 7 days |
| 10 wavelengths | 148 km; 4,447 km; 34,210 km | 6.9 min | none | none |
| 30 wavelengths | 445 km; 13,342 km; the whole ring | 62 min | none | none |

- **With a bearing that is a bare spring, a law built of sites fails at every stretch tried.** The averaged rows are a little off the exact ones, the gap command drives the casing's own bounce on the bearing's spring directly, and with nothing damping that bounce the small error makes it grow.
- **With a damper on that bounce, a site that listens to 3 to 10 wavelengths is enough.** The short shapes, which are the fast ones, need only near neighbors: tens of kilometers, which light crosses in a fraction of a millisecond. The long end of the gap's shapes needs thousands of kilometers, and those shapes take minutes to grow. Shapes 1 to 12 are the whole ring's business; light takes 148 ms around the ring, against e-fold times of 6 minutes and more.
- **The damper has a price**, which round 28 found: it makes the shapes shorter than the bearing's cut-off grow slowly (43 s at 60,000 waves, 72 s at 100,000). The steering then has to reach those too, down to where bending steadies the ring at 182 m.

The rows here use the whole state of each shape, known exactly. A law built of sites was not run in time.

### A4. All shapes at once, with the limits at each place

[MODAL] The commands of all the shapes are added up around the ring and cut off at the limit at each place. Each shape starts in its growing motion at a random phase. "Load" is the sum over the shapes of (start) / (that shape's reach). Under 1, the commands fit inside the limit even with every phase at its worst.

| Shapes | Gap limit | Load | Run | Result | Largest command used |
|---|---|---|---|---|---|
| 1 to 12, LIMs | | 0.5 | 6 h | dies (1e-8 of the start) | 0.65 N/m |
| 1 to 12, LIMs | | 0.9 | 6 h | dies | 1.60 N/m |
| 1 to 12, LIMs | | 3.0 | 6 h | runs away | 1.60 N/m |
| 13 to 3,000, gap | 50 mm | 0.5 | 240 s | dying (the longest at half) | 2.7 mm |
| 13 to 3,000, gap | 15 mm | 0.5 | 240 s | dying | 0.8 mm |
| 13 to 3,000, gap | 2 mm | 0.5 | 240 s | dying | 0.1 mm |
| 13 to 3,000, gap | 50 mm | 5 | 240 s | dying | 28 mm |
| 13 to 3,000, gap | 50 mm | 30 | 240 s | runs away | 50 mm |
| 13 to 3,000, control off | | | 60 s | 1,280 times the start | |

Random phases do not all meet at one place, so a load well above 1 is still held. A disturbance that is all at one place, such as a blow from the sled, is the worst case exactly, and for that the budget is a load of 1.

[SIM, 199 masses, bearing spring 1e5 N/m², no delay] Shapes 1 to 12 steered by LIM thrust and shapes 13 to 16 by the gap's set point, each group started at a load of 0.5. The amount of each shape's growing motion, in mm:

| | Shape 1 | 3 | 6 | 12 | 13 | 16 |
|---|---|---|---|---|---|---|
| Start | 192 | 35 | 10.7 | 2.3 | 8.9 | 10.4 |
| Steering off, 60 min | 5,890 | 15,000 | 15,000 | 39,800 | 255,000 | 1,490,000 |
| Steering on, 40 min | 16.9 | 0.63 | 0.14 | 0.04 | 0.03 | 0.02 |
| Steering on, 240 min | 5.8 | 0.17 | 0.15 | 0.02 | 0.12 | 0.11 |

The largest thrust used was 0.92 N/m and the largest gap command 37 mm. The lumped masses, with their full forces, are steered by the law made from the formula. After the first hour the amounts wander at a few millimeters or less and do not grow.

### A5. The slow sliding motion with the joints free

[LIN] With the joints free the casing's pieces slide along the tilted cable, and a second motion grows at the shapes above about 1,500 waves, in 9 to 75 minutes. The steering of the first motion does not touch it. It is removed by a very small stiffness along the ring: **1e5 N, the least tried, is enough at every shape.** A LIM hold of the casing's place along the ring also removes it, within the LIMs' thrust on slopes under 1.7e-5 (0.1 m of amplitude at 1,000 waves, 4 mm at 30,000).

So the joints matter far less than in round 30, which needed 1e11 N. Here they have to carry 1e5 N for motions of minutes, or the LIMs have to hold the pieces.

### A6. Does the control damp the motions that do not grow, or feed them?

[LIN] Neither. The law pushes in proportion to the amount of the growing motion alone. That moves the growing root from +growth to −growth and leaves every other root where it was (to 5e-7 1/s at the six shapes checked). The motions that do not grow are the ring's own swings and the casing's bounce on the bearing. Nothing in this control takes them out, and what a launch leaves in them stays. A law built of sites is not exact in this way, and A3 is the test of that. A damper for these motions was not designed; by round 28 it would have to be the kind that rides with the cable.

## Part B. What has to be measured

The growing pattern runs past a site at 1 to 8 km/s, so the site feels it as a swing. A steady offset of a sensor does not matter. What matters is the sensor's noise at the frequency of the swing.

The sensors [SOURCE, each read from a document opened in this round]:

- **Accelerometer.** Safran SI1003: white noise 0.7 micro-g per root-Hz. Its datasheet's plot shows the noise rising at low frequency, to about 10 to 20 micro-g per root-Hz near 0.05 Hz, where the plot ends. [ASSUMED: the rise is carried on down as 1/f from 1 Hz; swept.] For comparison, Honeywell QA-2000: under 7 micro-g rms from 0 to 10 Hz, taken here as even, 2.2 micro-g per root-Hz; bias repeatable to 160 micro-g over a year.
- **Gap sensor.** Micro-Epsilon optoNCDT ILD1900-100 (laser, 50 to 150 mm): repeatability under 4 micrometers at 4 kHz, linearity 30 micrometers, 5 micrometers for each kelvin.
- **Place from outside.** Satellite navigation on a low satellite by a real-time method: 35 mm along the radius (Sentinel-6A, replayed on the ground). Between two nearby satellites, worked out afterwards: about 1 mm, with a constant offset of 2 to 10 mm possible.

[ASSUMED, swept] One accelerometer at each of the 88,946 sites. A fix from outside at 889 places, one a second, each independent of the last (which flatters the fix).

### B1. The quiet ring, shape by shape

[formula] The best estimate of one growing motion from noisy readings has an error of variance 2 × (growth) / I, where I adds up (signal for 1 m of the motion)² / (noise) over the sensors. Steering on that estimate leaves twice that variance in the motion.

| Shape | A site feels it at | What the noise leaves: accelerometers only | With the fix from outside | Reach | Command used, rms, of its limit |
|---|---|---|---|---|---|
| 1 | 0.027 mHz | 73 m, beyond the reach | 0.15 mm | 4.6 m | 0.00005 |
| 2 | 0.24 mHz | 2.3 m, beyond the reach | 0.18 mm | 1.52 m | 0.0002 |
| 5 | 0.83 mHz | 111 mm | 0.21 mm | 361 mm | 0.0008 |
| 12 | 2.1 mHz | 8.7 mm | 0.24 mm | 55 mm | 0.006 |
| 25 | 4.4 mHz | 1.2 mm | 0.31 mm | 102 mm | 0.004 |
| 50 | 8.9 mHz | 0.21 mm | 0.19 mm | 116 mm | 0.002 |
| 100 | 18 mHz | 37 micrometers | the same | 120 mm | 0.0004 |
| 1,000 | 0.18 Hz | 0.12 micrometers | the same | 121 mm | 0.000001 |
| 10,000 | 1.7 Hz | under a nanometer | the same | 75 mm | |

- **From about 50 waves up the accelerometers alone are enough**, with nothing from outside.
- **Shapes 1 and 2 cannot be steered on accelerometers.** The swing is too slow. Up to about shape 12 the noise would leave a sixth to a third of the reach in the ring.
- **Those shapes need the casing's place from outside, and centimeters are enough**, because there are many places and much time. That is the opposite of round 30's need, which was millimeters from outside every few kilometers.
- **The gap sensors add little that can be trusted.** With the gap held, the gap changes only by what the bearing's spring gives as it drags the casing along: 2 nanometers for each meter of the shift, 15 micrometers at 100 waves, and a tenth of the motion only near 10,000 waves. They are the control's eyes for the gap, not for the ring.

### B2. The whole quiet ring

[formula, every growing shape from 1 to 47,000 added up]

| Sensors | Cable motion the noise leaves, rms | Gap command in use, rms | Thrust in use, rms |
|---|---|---|---|
| SI1003 and the fix | 1.4 mm | 0.88 mm | 0.011 N/m |
| QA-2000's figure and the fix | 0.34 mm | 0.07 mm | 0.004 N/m |
| SI1003, the fix at every site | 0.29 mm | 0.17 mm | 0.001 N/m |
| SI1003, the fix at 89 places | 3.1 mm | 2.0 mm | 0.035 N/m |
| SI1003, noise rising from 0.1 Hz | 0.73 mm | 0.42 mm | 0.011 N/m |
| SI1003, noise rising from 10 Hz | 2.9 mm | 1.7 mm | 0.011 N/m |

The quiet ring uses about a millimeter of gap command and a hundredth of the LIMs' thrust. The cable's motion from the noise is nearly all in the longest shapes, where the casing rides with it.

[Limits] The noise is the sensors' alone. Nothing else is shaking the ring in this sum: no launches, no machinery, no error in the model the control carries. The estimate is the best one possible for each shape by itself. The accelerometer's noise below 0.05 Hz is carried down from the datasheet's plot, not read from it.

## Part C. The launch

### C1. The planned path for the design launch

For a push known ahead, each shape has one path on which its growing motion stays bounded. The amount of the growing motion has to be, at each moment, the push that is still to come, weighed back to now [formula]. Before the push starts that amount is small and grows by itself.

**The parking.** The sled waiting at its station is a standing load. It goes into the ring's standing shape (round 30, Part C) and is not in this run.

**The start.** At the moment the sled starts, the plan asks each shape's growing motion to be already there: 5.3 m at shape 1, 3.0 m at shape 2, 1.3 m at shape 5, 0.42 m at shape 12, 0.12 m at shape 25. These grow by themselves from a nudge. A nudge of a hundredth of what the commands can reach, given 79, 60, 52, 42 and 18 minutes before the start, becomes exactly that. So the pre-bend for the whole ring is a set of small pushes made up to an hour and a half ahead, and nothing after.

**The laps, the release, the braking and the hour after** [MODAL, shapes 0 to 100]. The cable's largest move around the ring:

| When | Sled | Even swelling | Shapes 1 to 5 | 6 to 25 | 26 to 100 | Gap change |
|---|---|---|---|---|---|---|
| 10 min | 4,880 m/s | 2.1 m | 12.0 m | 1.5 m | 0.13 m | 0.2 mm |
| 40 min | 13,035 | 9.1 | 16.9 | 1.2 | 0.23 | 0.4 |
| 95 min | 20,923 | 15.9 | 23.1 | 2.0 | 0.40 | 1.4 |
| 20 min before release | 28,338 | 36.4 | 19.9 | 2.0 | 0.48 | 2.9 |
| At release | 29,980 | 36.1 | 36.9 | 11.7 | 3.0 | 2.9 |
| 20 min after | 26,626 | 0.4 | 19.7 | 1.8 | 0.21 | 1.3 |
| Sled stopped | 0 | 6.9 | 4.7 | 3.4 | 0.86 | 1.4 |
| An hour after | 0 | 1.3 | 2.6 | 0.1 | 0.00 | 1.0 |
| **The largest** | | **36.8 m** | **41.0 m** | **11.7 m** | **3.0 m** | **3.5 mm** |

- The steering used on the way was 0.01 N/m of thrust and 3.7 mm of gap command. The growing motions stayed within a thousandth of their reach of the plan.
- **The ring moves as far as round 30 found, tens of meters, and none of it is in the gap.** The casing rides with the cable. The gap changes by what the bearing's spring gives under the launch's smooth push, 3.5 mm at the most. The sharp push under the spacecraft is the book's own business (Section 7.7).
- What is left an hour after the sled stops is in the motions that do not grow, and the steering does not take them out.

### C2. Errors in the loop

**The whole load** [formula]. With every phase at its worst, at the worst moment of the launch (189 minutes in), bringing back the whole planned amount would take 251 times the LIMs' thrust and 242 times the gap's 50 mm. So the plan may be wrong by 0.40 % for the LIMs' shapes and 0.41 % for the gap's, if the error is never noticed. The gap's figure counts the shapes from 13 waves to the cut-off; the shapes beyond 1,000 add 1 %.

**The spacecraft's mass.** For the spacecraft alone the figures are 153 and 145, so its mass has to be known to 0.65 %. Noticing an error later does not undo the start: when the sled starts, the ring is already on the wrong path, all of it at the sled's own place, where the pre-bend is. The bearing weighs the spacecraft before the start, and the plan is made from that.

[MODAL, shapes 0 to 100] The spacecraft's mass wrong by:

| Error | Noticed | Result | Thrust used | Gap command used |
|---|---|---|---|---|
| 0.1 % | never | held, within 0.02 of the reach | 0.32 N/m | 10 mm |
| 0.3 % | never | held, within 0.05 | 0.95 | 24 mm |
| 1 % | never | held, within 0.15 | 1.60 (all of it) | 50 mm (all of it) |
| 1 % | after 60 s | held, within 0.05 | 0.84 | 28 mm |
| 5 % | after 60 s | the ring is lost 18 min into the launch | | |
| 5 % | after 600 s | lost 16 min in | | |

The time simulation is kinder than the worst-phase formula (it holds at 1 %), because the phases do not all meet. It carries shapes up to 100 only.

**The thrust off its profile** [formula]. The sled falls behind its plan, and the push comes at the wrong place.

- If the plan is never made again: with the thrust 0.1 % low the ring is beyond the commands after 40 minutes; with 1 % low, after 5 minutes.
- If the plan is made again from the sled's measured place and speed, only the thrust still to come is unknown. With that 1 % low: 0.055 of the LIMs' thrust at 10 minutes, 0.009 at 100 minutes, and 6 times the thrust at 180 minutes. The last figure is the end of the launch, where 1 % of thrust moves the release itself by seconds.

So the sled's place has to be fed back into the plan every few minutes, and near the end the release has to be set by where the sled is, not by the clock.

**The release early or late** [formula, every growing shape to the cut-off].

| Release | The LIMs are asked for | The gap is asked for |
|---|---|---|
| 0.01 s early or late | nothing | 0.21 to 0.37 of its 50 mm |
| 0.03 s | nothing | 0.72 to 0.75 |
| 0.1 s | nothing | 1.5 times |
| 1 s | 4.1 times their thrust | 24 times |

[MODAL, shapes 0 to 100] Released 1 s late, with the plan made again at the release: the ring is lost.

The spacecraft's push is 618 MN on 124 m. A tenth of a second of it at the wrong place is a blow that the short shapes cannot take. **The release has to be kept to about 0.05 s**, which is 1.5 km of track at 30 km/s. The same holds for where the spacecraft sits on the sled. Part 1 and the book session's check stop their sums at 1,000 waves; a sudden event is felt by the shapes down to the cut-off, and for the release those shorter shapes carry a good part of the figure.

### C3. A release or a stop without warning

[formula] "Release": the spacecraft is gone at a moment the plan did not have. The plan counted on its push to the end, so the ring is at once off the path it now needs. "Stop": the motor is lost, and the sled and the spacecraft are braked at once. [ASSUMED cases] The figures are how many times the LIMs' thrust and the gap's 50 mm the commands would need.

| Sled's speed | Release, the sled keeps its path | Release, the sled brakes | Stop, both braked at once | Largest spacecraft lost without warning |
|---|---|---|---|---|
| 5 km/s | LIMs 8, gap 8 | 19, 12 | 28, 16 | 588 t |
| 10 km/s | 14, 13 | 17, 13 | 71, 73 | 367 t |
| 20 km/s | 57, 56 | 57, 56 | 207, 208 | 88 t |
| 30 km/s | 124, 141 | 124, 141 | 322, 386 | 36 t |

At 30 km/s the loss is taken 37 s before the planned release. A stop with no motor at all leaves the sled circling, which is a push that does not end; it was not worked.

[MODAL, shapes 0 to 100] At 20 km/s a spacecraft of 44 t (half the figure) lost without warning is held, with the thrust and the gap command both at their limits. One of 265 t (three times the figure) is lost 11 minutes later.

**So the answer to the book's statement is no.** With this control a track failure that lets a 5,000 t spacecraft go endangers the ring at every speed. The ring survives the loss of tens to hundreds of tonnes.

### C4. What would raise that limit

[formula] The case: the spacecraft lost at 20 km/s, the sled keeps its path. As it stands the LIMs are asked for 57 times their thrust and the gap for 56 times its limit, which gives 88 t.

| What is changed, by itself | LIMs asked for | Gap asked for | Largest spacecraft |
|---|---|---|---|
| The gap command 100 mm in place of 50 | 57 | 28 | 88 t |
| The LIMs' thrust 4.92 N/m in place of 1.60 | 18 | 56 | 89 t |
| Both of those | 18 | 28 | 178 t |
| The LIM command late by 1 s in place of 30 s | 53 | 56 | 89 t |
| A warning of 10 s | 55 | 51 | 90 t |
| A warning of 60 s | 50 | 38 | 101 t |
| A warning of 10 min | 16 | 4.6 | 316 t |
| A warning of 60 min | 0.1 | 0.0 | a planned release |
| Vertical lines as a backup for shapes 1 to 5, 17 to 53 N/m, 41 s late | 42 | 56 | 89 t |
| A ring of twice the mass for each meter | 28 | 28 | 177 t |
| 2, 3 or 6 spacecraft at even places, all lost together | 60 to 72 | 44 to 55 | 69 to 84 t |
| The gap command takes over from shape 9 or 6 | 29; 15 | 91; 165 | 55 t; 30 t |

- The LIMs' side and the gap's side are each about 56 times over, so a change that helps one side alone moves the limit hardly at all.
- A warning helps only when it is long against the shapes' own e-fold times. Ten seconds buys nothing. Ten minutes buys a factor of three and a half. An hour is a planned release.
- A second load let go opposite does not help. The shapes it cancels are fewer than the ones it adds to.
- Nothing here brings 5,000 t within reach, alone or in the pairs tried. The gap is a factor of about sixty, and no single figure in the design has that much room in it.

### C5. Light launches

[formula] [ASSUMED] The book's Chapter 10 has no pod for the mass driver; its pods are the space elevator's (25 t and 78 t, Chapter 13). Taken here: a load on a sled of its own mass, with the motor and the sled's length in proportion. "No plan" is the launch treated as a disturbance that the steering has to catch as it comes.

| The launch | With no plan: LIMs asked for; gap asked for | The plan has to be right to | Its loss without warning at top speed |
|---|---|---|---|
| A 25 t pod to orbital speed | 0.28; 0.30: caught | no plan needed | nothing |
| Ten such pods at random places and times | about 3.2 times one, 0.9; 0.95: at the edge | | nothing |
| A 100 t spacecraft to orbital speed | 1.1; 1.2: not caught | 82 % | nothing |
| A 100 t spacecraft to 9.8 km/s | 1.1; 1.2 | 82 % | LIMs 0.01, gap 0.06 |
| A 1,000 t spacecraft to 9.8 km/s | 11; 12 | 8 % | LIMs 0.12, gap 0.63 |
| The empty 5,250 t sled to orbital speed | 31; 36 | 3 % | |

A single 25 t pod is inside what the steering catches with no plan at all. A 100 t spacecraft is at the edge. Anything heavier needs the plan, and the plan's tolerance widens as the load shrinks. At orbital speed a load weighs nothing on the track, so letting it go there costs nothing. Many light launches at once add up as their pushes do: at even places they cancel in most shapes, and at random they add as the square root of their number.

## Part D. What else the control has to live through

### D1. A dead site, and a dead stretch

[formula] Where the control is dead the bearing still holds the gap, and the growing motions grow there. Each one's pattern runs through the stretch with the cable and comes out larger by e^(growth × length / pattern speed). For the short shapes that is e^(0.93 × length / wavelength).

| Shape | Wavelength | One dead site (500 m) | 1 km | 10 km | 100 km | 1,000 km |
|---|---|---|---|---|---|---|
| 100 | 445 km | × 1 | × 1 | × 1.02 | × 1.2 | × 8 |
| 1,000 | 44.5 km | × 1.01 | × 1.02 | × 1.2 | × 8 | × 1e9 |
| 3,000 | 14.8 km | × 1.03 | × 1.07 | × 1.9 | × 636 | × 1e28 |
| 10,000 | 4.4 km | × 1.15 | × 1.3 | × 15 | × 6e11 | |
| 30,000 | 1.5 km | × 1.7 | × 3.0 | × 65,000 | × 1e48 | |
| 45,000 | 988 m | × 1.4 | × 2.0 | × 1,200 | × 7e30 | |

A dead site is nothing. A dead kilometer is nothing. Ten dead kilometers multiply the shortest shapes by tens of thousands, which the quiet ring of Part B can still stand (it holds those shapes to under a nanometer). A hundred kilometers is beyond any control, unless the shortest shapes are not there to grow. They are there because the bearing is stiff. With a softer bearing over the dead stretch the shortest growing shape is longer and the factor falls. [a reading, not a run]

[MODAL, shapes 13 to 2,000 (22 km and longer), all started at 0.1 mm, 300 s] With no dead stretch every shape dies. With 100 km dead the run is lost, and with 1,000 km dead it is lost, whether the bearing's bounce is damped or not.

That is not the growth inside the stretch: for these shapes the factor through 100 km is under 100. It is the law. Part 1's law is made for the whole ring. Each shape's command counts on every site answering, and when a stretch does not answer, the missing part of every shape's command lands on every other shape. **So this run does not test the idea. It shows that the whole-ring law cannot be the one that is built.** The control has to be made of sites (A3) and has to know which of them are dead. A law of that kind with a dead stretch was not run.

### D2. The whole control off for a time

[formula] With the control off every growing motion grows by e^(growth × time). It is caught again if it is still under its reach.

| Shape | e-fold | Off for 1 s | 10 s | 60 s | The time it stands from 1 mm; from Part B's quiet ring |
|---|---|---|---|---|---|
| 1 | 16.5 min | × 1 | × 1.01 | × 1.06 | 2.3 h; 2.8 h |
| 12 | 6.2 min | × 1 | × 1.03 | × 1.2 | 25 min; 34 min |
| 100 | 60 s | × 1.02 | × 1.2 | × 2.7 | 4.8 min; 8.1 min |
| 1,000 | 6.0 s | × 1.2 | × 5.3 | × 21,000 | 29 s; 83 s |
| 3,000 | 2.0 s | × 1.7 | × 165 | | 9.3 s; 32 s |
| 10,000 | 481 ms | × 8 | × 1e9 | | 2.1 s; 8.8 s |
| 30,000 | 151 ms | × 760 | | | 0.5 s; 2.9 s |

From the quiet ring, **1 s off is survived by every shape, 10 s is not survived by the shapes shorter than about 5 km, and 60 s is not survived by anything shorter than about 40 km.** The ring as a whole stands about 3 s. From a ring that is already a millimeter off, the shortest shapes are gone in half a second. The limit is the bearing's stiffness again: with a spring of 1e5 N/m² the fastest growth is 1.5 s, not 0.15 s.

### D3. The deployment

[LIN; the states are the design run's] Through the spin-up the LIMs run at the thrust the design run gives them, so nothing is left over as such. Steering takes a share: the thrust is made a little uneven around the ring, and the spin-up loses that share where it is used. The table is for a tenth of the day's thrust [ASSUMED, in proportion].

| Day | Cable past casing | LIM thrust, each meter | e-fold: shape 1; 12; 100; 1,000 | A tenth of the thrust reaches, shape 1; 5; 12 | 50 mm of gap reaches, shape 12; 100; 1,000 |
|---|---|---|---|---|---|
| 0 | 0 | 0 | 17.3 min; 8.9 min; 8.7 min; 9.4 min | nothing in use | 0.1; 0.0; 0.2 mm |
| 1 | 15.6 m/s | 2.04 N/m | 17.3; 8.9; 8.7; 9.3 min | 0.57; 0.05; 0.01 m | 0.1; 0.6; 6.8 mm |
| 5 | 85 | 2.43 | 17.3; 8.9; 8.7; 7.0 min | 0.68; 0.06; 0.01 | 0.3; 3.1; 60 mm |
| 20 | 498 | 4.54 | 17.2 min; 8.8 min; 7.9 min; 105 s | 1.27; 0.10; 0.02 | 2.1; 28; 123 mm |
| 80 | 2,823 | 4.95 | 16.7 min; 8.4 min; 2.8 min; 18 s | 1.30; 0.12; 0.03 | 16; 104; 116 mm |
| 200 | 6,203 | 2.69 | 16.3 min; 7.2 min; 83 s; 8.4 s | 0.70; 0.09; 0.02 | 45; 115; 118 mm |
| 362 | 8,847 | 1.60 | 16.5 min; 6.2 min; 60 s; 6.0 s | 0.46; 0.04; 0.01 | 67; 120; 121 mm |

- **The gap command is weak early.** It works through the speed between the cable and the casing. On day 0 it reaches nothing, on day 5 it reaches the short shapes, and only by about day 80 does it reach the middle shapes as it does on the finished ring.
- **Early on, every shape grows at gravity's pace**, 9 to 17 minutes, and the short shapes do not yet grow in seconds. So the first weeks are slow for every shape, and the LIMs have their largest thrust then.
- A push along the ring is what reaches gravity's motions, and the LIMs can give it from rest.

[SIM, day 0, 49 masses, the ring 0.2 m off-center, LIM steering of shapes 1 to 3 by the formula's law, thrust limit 4.92 N/m] The casing's shift at 0, 30, 60, 90 and 120 minutes:

| | 0 | 30 | 60 | 90 | 120 min |
|---|---|---|---|---|---|
| Cable that can push, no steering | 0.2 | 0.63 | 4.4 | 22.5 | 117 m |
| Cable that can push, LIM steering | 0.2 | 2.8 | 7.0 | 11.1 | 15.1 m |
| Tension only, no steering | 0.2 | 0.63 | 4.2 | 18.8 | 110 m |
| Tension only, LIM steering | 0.2 | 2.8 | 7.0 | 10.9 | 14.5 m |

The thrust used was 0.06 N/m at the most. **The steering stops the runaway and does not hold the ring still.** What is left grows steadily, about 4 m each half hour. It is the drift of bodies in orbit that have been moved, which round 30's free masses showed as well. It is not a growing motion in the sense of this round, the law pushes on the growing motion only, and so it is left alone. On day 0 something has to take the drift out as well. The cable that cannot push and the cable that can give the same result under the steering.

### D4. Out of the plane

[formula, derived here] A move north or south, z, of a body that circles the Earth is pulled back by gravity with (g / r) z for each kilogram, and by the cable's tension with T z″ / r². The casing's weight on the cable is a push along the radius and passes nothing north or south. With the cable and the casing held together sideways, the two equations add as in round 29:

m_c (∂t + Ω_c ∂φ)² z + m_s (∂t + Ω_s ∂φ)² z = − (m_c + m_s)(g / r) z + (T / r²) z″.

For n waves around the ring a bend north and south grows when n² × (m_c m_s v² / (m_c + m_s) − T) > (m_c + m_s) g r. That is for n of 7 and more.

| Waves | Out of the plane | In the plane | A sideways set point of 50 mm reaches |
|---|---|---|---|
| 1 to 6 | does not grow | 16.5 to 8.3 min | |
| 7 | 35.6 min | 7.9 min | 730 mm |
| 8 | 21.0 min | 7.5 min | 333 mm |
| 12 | 9.9 min | 6.2 min | 169 mm |
| 25 | 4.2 min | 3.7 min | 130 mm |
| 100 | 60.5 s | 60.0 s | 122 mm |
| 1,000 | 6.0 s | 6.0 s | 121 mm |
| 10,000 | 604 ms | 481 ms | 121 mm |

Shapes 1 to 6 are steady out of the plane: gravity holds them, where in the plane it drives them. Above that the growth is the same as in the plane, as round 29 said of the short bends.

What in the book's bearing could steer them is whatever holds the cable centered sideways. The book gives that to the LIMs and marks their sideways force as an open item (Section 7.5), so there is no rating to test against. If the sideways set point can be commanded as the gap's can, the same law reaches the same distance. [The sideways hold is taken as rigid. A soft one was not worked. The Earth's flattening, which turns the ring's plane, is not in it.]

## Part E. Beside round 30

| | Round 30's combination | This round: steering with the gap held |
|---|---|---|
| The bearing | Holds the gap for shapes 1 to 5 only. Above that it is a commanded force, with the magnets' own stiffness cancelled to one part in a million. | The book's bearing, at every shape, with a set point that can be moved by millimeters. Its own bounce has to be damped (A3). |
| The gap in a launch | The cable moves 17 m under a casing held in place; all of it has to be planned out of the gap. | The casing rides with the cable. The gap changes 3.5 mm. |
| Lines | Worked vertical lines, 2.4 GN of pull in a launch, winches at the ring for shapes 6 to 100. | None. |
| LIMs | Not used for this. | Thrust made uneven around the ring, within 1.60 N/m, for shapes 1 to 12. |
| Joints | 1e11 N along the ring. | 1e5 N, or a LIM hold. |
| Sensors | The casing's place from outside to millimeters, every 1 to 3 km. | An accelerometer at each site. A place from outside to centimeters, at about 900 places, for shapes 1 to 25. |
| What it needs to know for a launch | The cable's path, to 2 parts in 1,000. | The push to come, to 4 parts in 1,000; the release to 0.05 s; the sled's place fed back. |
| A quiet ring | Nothing grows. Shapes 6 to 212 are not damped. | Every shape grows and is steered. The motions that do not grow are not damped. |
| The control off | Not worked in round 30. By round 28, a stretch that falls back to holding the gap grows in seconds. | The ring stands about 3 s. |
| A dead stretch | Round 28: 1 km that falls back to holding the gap grows in 1.4 to 13 s. | 1 km is nothing; 10 km is survivable from a quiet ring; 100 km is not. |
| A 5,000 t spacecraft lost without warning | Not worked. The cable still turns by meters under a casing held in place, so it cannot be better. | Not survived. 36 to 590 t is. |
| Shown in the lumped masses | To shape 16. | To shape 16. |

The two are not rivals at every shape. Round 30 holds shapes 1 to 5 from outside with lines, and this round steers them from inside with the LIMs. Round 30 frees the gap above shape 5, and this round keeps it. What this round gives up is that the ring is never at rest: it is balanced, and it stays balanced only while the control runs. What it gains is the book's bearing, the gap through a launch, and sensors that exist.

## Assumed figures and how they were swept

| Figure | Value | Sweep and where |
|---|---|---|
| Bearing's spring | 1e7 N/m² | 1e5 to 1e8 (A1); 1e5 in SIM |
| Damper on the bearing's bounce | none | 1e3, 1e5 N s/m² (A3, D1) |
| Largest gap command | 50 mm | 15 mm, 2 mm, 100 mm (A2, A4, C4) |
| LIM thrust | 1.60 N/m (the LIM simulation) | 4.92 (A2, C4); a tenth of the day's thrust (D3) |
| Delay of a gap command | 0.05 s | 0 to seconds, by formula (A2) |
| Delay of a LIM command | 30 s | 1 s (C4) |
| Which shapes the LIMs take | 1 to 12 | to 8, to 5 (C4) |
| Gain of the law | twice the growth | not swept |
| Casing along its length | 3.53e11 N | 0, 1e5 to 1e10 (A1, A5) |
| Standing push | along the casing's curve | both (A1, comparison) |
| A site's listening stretch | | 0.3 to 30 wavelengths (A3) |
| Accelerometer noise | SI1003, rising below 1 Hz | QA-2000's figure; rising from 0.1 and 10 Hz (B2) |
| Fix from outside | 35 mm, 889 places, one a second | 89 places, every site (B2) |
| Spacecraft's mass error | | 0.1 to 5 %, noticed never, at 60 s, at 600 s (C2) |
| Thrust error | | 0.1 %, 1 %, with and without the plan made again (C2) |
| Release timing | | 0.01, 0.03, 0.1, 1 s, early and late (C2) |
| Loss without warning | the sled keeps its path | the sled brakes; a stop (C3) |
| Light launches | sled of the load's own mass | six cases (C5) |
| Shares of thrust in the deployment | a tenth | in proportion |
| The sideways hold | rigid | not swept |

## What is not shown

- A law built of sites, in time. A3 is roots only.
- The estimate and the steering together in a time simulation. Part B is a formula for each shape by itself.
- The plan with an error in the model of the ring, as against an error in the load.
- A launch in the lumped masses with the steering on. The launch runs are MODAL, shapes 0 to 100.
- The shapes shorter than 22 km in any time simulation with a dead stretch.
- A stop with no motor at all.
- The magnets: whether the set point of a real attractive bearing can be moved by 50 mm at a few hertz, what that costs in current, and the bearing's own bounce.
- The LIMs as machines: whether their thrust can be made uneven around the ring, with a change of sign, at full speed.
- A damper for the motions that do not grow.
- The uneven field, the Moon and the Sun under this control. By the brief's point 4 a control that brings its own average effort to zero finds the balance itself. That was not tested.
- Motion out of the plane beyond the roots.

## Sources

Opened and read in this round (by a search agent; the figures were read from the documents, not from summaries):

- Safran, "SI1000 Datasheet, Single axis analog accelerometer", doc. 30S.SI1000.B.04.22, Table 1 (page 2) and Figure 4 (page 5): [safran-navigation-timing.com](https://safran-navigation-timing.com/wp-content/uploads/2022/12/SI1000.pdf). White noise 0.7 micro-g/√Hz typical. The low-frequency figure is a reading of a plot.
- Honeywell, "Q-Flex QA-2000 Accelerometer", EXP028, June 2005, page 2: [a mirror of the datasheet](https://storage.sea.com.ua/tech_info/honeywell/qa2000.pdf), not Honeywell's own server. Intrinsic noise under 7 micro-g rms, 0 to 10 Hz; one-year composite repeatability under 160 micro-g.
- Micro-Epsilon, "optoNCDT 1900 Industrial Ethernet" datasheet, technical data table (PDF page 6): [micro-epsilon.com](https://www.micro-epsilon.com/download/products/dat--optoNCDT-1900-Industrial-Ethernet--en.pdf). ILD1900-100: repeatability under 4 micrometers, linearity under 30 micrometers, 0.005 % of range for each kelvin.
- Montenbruck, Kunzi and Hauschild, "Performance assessment of GNSS-based real-time navigation for the Sentinel-6 spacecraft", GPS Solutions 26:12 (2022), Table 3 (page 7): [link.springer.com](https://link.springer.com/content/pdf/10.1007/s10291-021-01198-9.pdf). Radial 0 ± 35 mm with GPS and Galileo, from a real-time method replayed on the ground.
- Hueso González et al., "Bistatic system and baseline calibration in TanDEM-X", ISPRS Journal of Photogrammetry and Remote Sensing 73 (2012) 3 to 11, Section 3 and Figure 9: [elib.dlr.de](https://elib.dlr.de/74087/1/Hueso-Ganzalez.pdf). GRACE baseline by differential GPS against the Ka-band range: 0.71 mm; a constant offset of 2 to 10 mm possible.

Not found: a noise density for the QA-2000 (only a band figure), any accelerometer data below 0.05 Hz, an eddy-current or capacitive sensor with a range near 100 mm, and a number for real-time relative positioning between satellites.

The physics rests on rounds 27 to 30, whose sources are in their reports, and on the book's Chapters 7, 9, 10 and 13, read for the figures.
