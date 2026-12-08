# Round 27: the ring in its own plane, simulated in time (December 2026)

Brief: `Vol_III/Claude_Code_instructions_round27_ring_in_its_plane_2026-12-08.md`.
Tool: `tools/round27_ring_in_plane.py` (about 2 minutes). Logs: `runs/round27_logs/round27_ring_in_plane.txt` and `.json`.
No default was changed. Nothing was written into `Vol_III`. The book is not changed by this report.

Every number below is marked **[SIM]** (the time simulation), **[LIN]** (a formula for small motions) or **[ASSUMED]**.

## The short answers

1. **The shift grows, and faster than round 26 said.** A plain shift of the ring grows with an e-fold time of 15.7 minutes, doubling every 10.9 minutes [LIN, confirmed by SIM]. Round 26's rigid hoop doubled every 15.4 minutes. The simulation reproduces round 26's figure exactly when the cable and the casing are made unable to stretch, so the difference is real: the ring is not a rigid hoop.
2. **The cable's mass does not stay even.** Gravity pulls material along the ring toward the near side. The cable stretches a little and the casing slides, and the net pull for each meter the center of mass has moved is 5.8 MN, not 2.9 MN.
3. **Every other shape grows too, and the short ones grow faster.** The oval doubles every 7.7 minutes, eight waves every 5.2 minutes, and the growth keeps rising with the number of waves. The cause is not gravity. It is the casing's mass riding on a cable that runs past it at 8,847 m/s. This is the main finding of the round, and nobody asked for it.
4. **The lines as they hang change nothing** (0.2 % on the growth).
5. **An active hold of the shift is possible on paper and hard in practice.** It must be about 8.6 MN/m, three times round 26's figure. It stands a delay of a minute and fails at a minute and a half, and the stretch wave alone takes 41 to 48 s to climb a line. It holds the shift only. The oval and every higher shape need more, as the square of the number of waves.
6. **A passive hold: no,** in this model.
7. **Damping through lines to the ground does not steady the ring.** Below the hold's threshold it does not stop the growth. Above it, it works over days.
8. **Breakwell 1981 could not be opened.** A 1983 abstract of his was read. It agrees in kind: a cable ring is unstable and needs active control.

What steadies the short shapes was not found here. The model's bearing is a plain spring. The control of the levitation, the casing's stiffness in bending and all damping are left out, and those are where the answer for the short shapes has to come from.

## The two models

**SIM** is the time simulation the brief asked for. It is planar, in the plane of the equator, with lumped masses.

- Cable: N masses joined by springs, 103,569 kg/m, 8,331 m/s retrograde, 500 GPa on 54.64 m², tension 682.97 GN from the cable's own balance (the book: 683.0 GN).
- Casing: N masses, 12,000 kg/m, turning with the Earth. Its stiffness along its own length has no figure in the book. [ASSUMED, swept] 0 (pieces free to slide), 1e10, 1e11, 1e12, 1e13 N.
- Bearing: a spring across the gap that pushes along the normal of the ring's curve and passes nothing along the ring. It carries the standing 95,021 N/m. [ASSUMED, swept] stiffness 1 to 1e7 N/m² (N for each meter of gap and each meter of ring); 1e3 where one figure is needed.
- Gravity: a point mass. The uneven field (EGM2008 to degree 360, 1 to 8 waves around the equator) is an option.
- Lines: springs from the casing to places fixed to the turning Earth, with the stiffness of round 9's elastic hanging line as round 26 worked it out (9.803 N/m against a rise, 4.0487 N/m along the ring, 771.8 kN standing pull for each of the 3,557.9 reaction lines).

**LIN** is the set of equations for small motions of the same ring, solved one shape at a time (shape m has m waves around the ring; shape 1 holds the plain shift). It was written separately from SIM, so each checks the other.

### The checks

| Check | Result |
|---|---|
| LIN with a cable and casing that cannot stretch, against round 26's formula | e-fold 1,333.9 s both. They agree. |
| SIM against LIN, a 1 m shift followed for 75 minutes | Largest difference 1.93 % with 25 masses, 0.50 % with 49, 0.12 % with 99. It falls by four each time the masses are doubled. |
| SIM, half the time step | No change in the fourth digit. |
| SIM, bearing stiffness 1e2, 1e3, 1e4 | 11.577, 11.575, 11.574 m at 75 minutes. No dependence. |
| SIM energy over the run | Changed by 4e-16 of itself. |
| SIM against LIN, shapes 2 to 8 together, 25 minutes | 99 masses: 0.17 % (shape 2) to 3.98 % (shape 8). 49 masses: four times that. |
| SIM net pull with the uneven field, ring centered | 182.59 MN toward 10.05° E. Round 26: the same. |

One thing had to be limited. With the bearing carrying every shape the masses can hold, the run is swamped within 15 minutes by the shortest shapes. That is the short-shape growth of answer 3, mixed with the grid. The bearing in SIM therefore carries shapes up to 16 waves (2 in the run of the hold).

## Part A

### A1. The 1 m shift

| | e-fold | doubling |
|---|---|---|
| Round 26, rigid hoop [formula] | 22.2 min | 15.4 min |
| This ring [LIN] | 15.7 min | 10.9 min |
| The same, casing stiffness along its length 1e12 N [LIN] | 17.1 min | 11.8 min |
| The same, casing cannot stretch but cable can [LIN] | 18.2 min | 12.6 min |

The bearing's stiffness does not change it (15.7 min from 1 to 1e7 N/m²).

A plain 1 m shift released at rest is a mix of motions. It does little for the first half hour and then runs away [LIN, and SIM to 75 minutes]:

| Time | Shift of the casing's circle |
|---|---|
| 30 min | 1.0 m |
| 1 h | 4.2 m |
| 75 min | 11.5 m (SIM 49 masses 11.6 m, 99 masses 11.5 m) |
| 2 h | 207 m |
| 3 h | 9.4 km |

The growing pattern turns westward at 32.5° an hour against the ground.

### A2. The cable's mass around the circle

The growing motion, scaled to 1 m of shift of the casing's circle [LIN; SIM gives the same tension, speed and net pull to three digits]:

| | Casing free along the ring | Casing stiffness 1e12 N |
|---|---|---|
| Shift of the cable's circle | 3.91 m | 1.39 m |
| Cable's material moved along the ring toward one side | 0.91 m | 0.31 m |
| Casing's material moved along the ring | 4.58 m | 0.66 m |
| Cable tension around the ring | ± 7.17 MN of 683 GN | ± 2.43 MN |
| Cable mass per meter | ± 0.0265 kg/m of 103,569 | ± 0.0090 kg/m |
| Cable speed | ± 0.0027 m/s of 8,331 | ± 0.0009 m/s |
| Shift of the ring's center of mass | 3.51 m | 1.35 m |
| Net pull of gravity for each meter of center-of-mass shift | 5.81 MN | 4.91 MN |

At the first instant of a plain 1 m shift the net pull is 2.889 MN [SIM], which is round 26's figure for a point-mass Earth. It does not stay there.

Why. The pull of gravity on a shifted circle has two parts. One moves the circle on; that is the 2.9 MN. The other is three times larger and pulls material along the ring toward the side nearer the Earth. A hoop that cannot stretch refuses the second part. This cable is soft over 44,000 km (its stiffness against that motion is 0.56 N/m², gravity's pull is 0.17 N/m²), and a casing that is free along the ring slides. Mass gathers on the near side, and the pull grows. The variations are tiny as shares of the cable's tension and speed, and they are enough.

The cable is not a free stream either. It runs at 8,331 m/s where a free orbit needs 7,504 m/s, and its tension and the casing's weight make up the difference. Neither of the two limits in the brief describes it.

### A3. The other shapes

[LIN, bearing 1e3 N/m², casing free along the ring. Periods are those of the motions that do not grow, seen from the ground.]

| Shape (waves) | e-fold | Doubling | Periods of the steady motions |
|---|---|---|---|
| 0 (even swelling) | does not grow | | 41.7 min |
| 1 | 15.7 min | 10.9 min | 19.2 min, 1.62 h, 6.05 h, 6.82 h |
| 2 | 11.2 min | 7.7 min | 12.2 min, 48.8 min, 4.96 h, 6.32 h |
| 3 | 9.9 min | 6.9 min | 8.9 min, 32.5 min, 5.01 h, 6.07 h |
| 4 | 9.2 min | 6.4 min | 6.9 min, 24.4 min, 5.10 h, 5.93 h |
| 5 | 8.7 min | 6.1 min | 5.6 min, 19.5 min, 5.17 h, 5.85 h |
| 6 | 8.3 min | 5.8 min | 4.7 min, 16.3 min, 5.22 h, 5.79 h |
| 7 | 7.9 min | 5.5 min | 4.1 min, 13.9 min, 5.26 h, 5.76 h |
| 8 | 7.5 min | 5.2 min | 3.6 min, 12.2 min, 5.30 h, 5.73 h |

Shorter shapes, e-fold time in minutes [LIN]:

| Bearing (N/m²) | 16 waves | 64 | 256 | 1,000 | 10,000 |
|---|---|---|---|---|---|
| 1 | 8.7 | 2.6 | 1.1 | 0.5 | 0.2 |
| 1e3 | 5.2 | 1.4 | 0.3 | 4.3 | 0.4 |
| 1e5 | 5.2 | 1.5 | 0.4 | 0.1 | 4.3 |
| 1e7 | 5.2 | 1.6 | 0.4 | 0.1 | under 0.1 |

**Why the short shapes grow.** Seen from the casing, the cable runs past at 8,847 m/s. Where the ring bends, the cable going round the bend pushes outward with (mass per meter) × (speed)² = 8.1e12 N for each unit of bend. Its tension pulls back with only 6.8e11 N. A cable alone would carry the bend downstream and stay steady. The casing's mass rides on the cable through the bearing and does not move downstream, and that holds the bend in place long enough for it to grow.

For short shapes LIN reduces to one test: steady if T (m_cable + m_casing) > m_cable × m_casing × (relative speed)². Here 7.89e16 against 9.73e16. It fails by 23 %. The form is that of a pipe carrying a fast fluid. [unverified against a source; not looked up]

With this cable, this speed and a stiff bearing, the short shapes stop growing when the casing is lighter than 10,665 kg/m [LIN]. The cable's tension then rises above its working value, so this is a statement about the model, not a design.

| Casing (kg/m) | Tension (GN) | Shape 1 | 2 | 4 | 8 | 64 | 1,000 |
|---|---|---|---|---|---|---|---|
| 12,000 | 683.0 | 15.7 | 11.2 | 9.2 | 7.5 | 1.6 | 0.1 |
| 11,000 | 739.0 | 15.9 | 11.3 | 9.6 | 8.7 | 3.0 | 0.2 |
| 10,000 | 795.1 | 16.0 | 11.4 | 10.1 | 10.8 | none | none |
| 8,000 | 907.2 | 16.3 | 11.7 | 11.3 | none | none | none |
| 6,000 | 1,019.3 | 16.6 | 12.0 | 13.2 | none | none | none |

(e-fold times in minutes; "none" means the shape does not grow.) The longest shapes grow at any casing mass. For them the cause is gravity, as in round 26.

### A4. With the lines as they hang

[LIN] The e-fold times of shapes 1 to 8 are 15.8, 11.2, 9.9, 9.2, 8.7, 8.3, 7.9, 7.5 minutes with the 3,558 reaction lines, and the same with the old 445 vertical lines added. [SIM, lines on] The 1 m shift is 11.35 m after 75 minutes against 11.57 m with no lines (LIN 11.29 m). The lines as they hang slow the growth by 0.24 %.

### A5. The uneven field

The standing force appears: 182.59 MN toward 10.05° E on the centered ring [SIM], as round 26 found.

The place of balance is not 63 m off-center. LIN gives 62.6 m when nothing can stretch, which is round 26's figure. With the real cable it depends on what the casing can carry along its length:

| Casing stiffness along its length (N) | Casing's circle off-center | Toward | Cable's circle off-center |
|---|---|---|---|
| 0 | 194.2 m | 10.6° E | 19.0 m |
| 1e10 | 155.9 m | 10.6° E | 23.6 m |
| 1e11 | 34.0 m | 11.1° E | 38.1 m |
| 1e12 | 40.8 m | 189.8° E | 47.1 m |
| 1e13 | 52.3 m | 190.0° E | 48.5 m |

The same field also presses the ring out of round: 34 m in shape 2, 20 m in shape 3, 8 m in shape 4 (casing free along the ring), 19, 7 and 2 m with 1e12 N [LIN]. Every one of these balances is unstable. They say where the balance is, not that the ring will sit there.

[SIM against LIN] With the 1-wave terms switched on and the ring centered, the casing's circle has moved 3.65, 9.41 and 19.43 m after 500, 1,000 and 1,500 s. LIN: 3.65, 9.39, 19.42 m.

## Part B. The active hold

### B0. What a spool on the ground does to a line

[Round 9's elastic hanging line, with line taken in at the ground and the top held]

| | Reaction line of layout F2 | Vertical line of round 23 (100 t pull at the ground) |
|---|---|---|
| Mass of line | 61.2 t | 147.5 t |
| Length | 828 km | 700 km |
| Top pull; toward the Earth; along the ring | 809.6; 771.8; 244.5 kN | 2,255.3; 2,255.3; 2.1 kN |
| For each meter taken in: top pull | 12.87 N | 87.87 N |
| toward the Earth | 11.26 N | 87.87 N |
| along the ring | 7.10 N | 0.13 N |
| Time for a change of pull to reach the top | 48 s | 41 s |

The stretch wave travels at sqrt(E / density) = 17,150 m/s [formula]. [ASSUMED] The device is a spool at the anchorage, for both kinds of line. The book has no spool at the top of a reaction line. A device at the ring would act without the delay and was not worked out.

### B1. How stiff the hold must be, and the reaction lines

The hold is modeled as each line changing its pull in proportion to how far the casing under it has moved, outward and along the ring. K is that stiffness added over the whole ring. There are two thresholds [LIN]:

- **Steady while nothing takes energy out.** Above it the shape does not grow, but only the cable's motion keeps it there, as a spinning top stays up. Any damping on the casing or any delay makes it grow again.
- **Steady in every case.** Above it the ring's energy seen from the ground is lowest at the held place. This is the one to design to.

| Shape | Steady while nothing takes energy out | Steady in every case | Vertical lines only, casing 1e11 N | Vertical lines only, casing 1e12 N |
|---|---|---|---|---|
| 1 | 8.5 MN/m | 8.6 MN/m | 11.4 MN/m | 7.7 MN/m |
| 2 | 14.6 | 28.4 | 31.1 | 27.5 |
| 3 | 17.3 | 61.4 | 64.1 | 60.5 |
| 4 | 19.4 | 107.7 | 110.4 | 106.8 |
| 8 | 37.0 | 427.8 | 430.5 | 426.9 |

Round 26 said 2.9 MN/m. The need is three times that for the shift and rises as the square of the shape's number. Lines that act only up and down cannot hold a casing whose pieces are free to slide along the ring, at any stiffness.

With the 3,558 reaction lines, the hold at twice the threshold [ASSUMED], for each meter the casing under a line has moved:

| Hold of | K | Change of pull at each line | Line taken in: toward the Earth; along the ring | Top pull changes by |
|---|---|---|---|---|
| The shift | 17.1 MN/m | 4.82 kN (0.6 % of 772 kN down, 2.0 % of 244.5 kN along) | 428 m; 679 m | 8.7 kN, 1.1 % |
| Shift and oval | 56.7 MN/m | 15.94 kN (2.1 %, 6.5 %) | 1,417 m; 2,246 m | 28.9 kN, 3.6 % |
| Shapes 1 to 8 | 855.6 MN/m | 240.5 kN (31 %, 98 %) | 21 km; 34 km | 436 kN, 54 % |

The reaction line hangs in a curve and is soft against the spool, so the travel is hundreds to thousands of meters of line for each meter the casing moves.

**Delay** [LIN, one shape at a time, the hold acting on what the casing did some seconds ago, the bearing taken as rigid]. The pull follows the move plus T_d times its rate.

| Shape | K | T_d | 0 s | 30 s | 45 s | 60 s | 90 s | 120 s |
|---|---|---|---|---|---|---|---|---|
| 1 | 17.1 MN/m | 0 | steady | grows, 29 min | 22 min | 15 min | 12 min | 8 min |
| 1 | 17.1 | 100 s | holds | holds | holds | holds | grows, 139 min | 20 min |
| 1 | 17.1 | 300 s | holds | holds | holds | holds | holds | grows, 216 min |
| 2 | 56.7 | 100 s | holds | holds | holds | holds | grows, 7 min | 4 min |
| 2 | 56.7 | 300 s | holds | holds | holds | grows, 4 min | 3 min | 3 min |

With no damping term the hold fails at any delay. With one it stands about a minute. The stretch wave takes 41 to 48 s, so a spool on the ground is at the edge. A stiffer hold stands less. Not modeled: a filter that keeps the hold from answering the bearing's bounce and the lines' own waves. A real hold needs one, and it adds delay.

**The hold at work** [SIM, 49 masses, no delay, K = 56.7 MN/m, T_d = 100 s, bearing carrying shapes 1 and 2]:

- The ring let go 1 m off-center stayed within 1.00 m for four hours and was at 0.01 m at the end. Without the hold it is kilometers off.
- For that 1 m disturbance the largest change asked of a line was 29 kN, 4.1 km of line, 37 m/s of line at the spool, and 13 MW at each spool (ground pull 351 kN times speed). These scale with the disturbance. The size of the real disturbances in the plane was not worked out.
- With the uneven field switched on, the casing's circle swings about 4.1 m, which is LIN's place of rest. The lines are asked for up to 558 kN each, most of it against the field's 2-wave term.

So the reaction line with a ground spool can hold the shift in the equations, and it is a poor tool for it: kilometers of line, tens of meters per second, megawatts at each of 3,558 spools for a meter of motion.

How small a shift it can hold the ring within was not answered. That depends on the size of the disturbances, which this round did not model.

### B2. Vertical anchor lines

A vertical line only pulls toward the Earth. It can hold the ring only if the casing carries load along its length. [ASSUMED] 1e12 N for this table. Hold at twice the threshold: 15.5 MN/m for the shift, 55.0 MN/m for shift and oval. For each meter the casing under a line has moved:

| Lines | Spacing | Line mass for each meter of ring | Shift: change of pull; of its own; line taken in | Shift and oval: the same |
|---|---|---|---|---|
| 445 | 100 km | 1.5 kg/m | 34.8 kN; 1.54 %; 396 m | 123.8 kN; 5.49 %; 1,409 m |
| 1,779 | 25 km | 5.9 kg/m | 8.7 kN; 0.39 %; 99 m | 30.9 kN; 1.37 %; 352 m |
| 3,558 | 12.5 km | 11.8 kg/m | 4.3 kN; 0.19 %; 50 m | 15.5 kN; 0.69 %; 176 m |
| 445, ten times heavier | 100 km | 14.8 kg/m | 34.8 kN; 0.15 %; 40 m | 123.8 kN; 0.55 %; 141 m |
| 1,779, ten times heavier | 25 km | 59.0 kg/m | 8.7 kN; 0.04 %; 10 m | 30.9 kN; 0.14 %; 35 m |
| 3,558, ten times heavier | 12.5 km | 118.0 kg/m | 4.3 kN; 0.02 %; 5 m | 15.5 kN; 0.07 %; 18 m |

The line travel depends only on the total mass of line. Vertical lines are a far better actuator than reaction lines: 5 to 400 m of line for each meter against 430 to 2,200 m. The delay limit is the same; with T_d = 100 s the hold of the shift stands 90 s and fails at 120 s [LIN].

### B3. A passive hold

A vertical line gives 85.49 N/m for each 147.5 t of line, whatever its size. To reach the "steady in every case" threshold with no control [LIN]:

| Casing stiffness along its length | Shift alone | Line mass for each meter of ring | Shapes 1 to 8 | Line mass for each meter of ring |
|---|---|---|---|---|
| 0 | cannot be done | | | |
| 1e10 N | 47.5 MN/m | 1,843 kg/m | 466.7 MN/m | 18,111 kg/m |
| 1e11 N | 11.4 MN/m | 441 kg/m | 430.5 MN/m | 16,708 kg/m |
| 1e12 N | 7.7 MN/m | 300 kg/m | 426.9 MN/m | 16,568 kg/m |

The casing is 12,000 kg/m. A passive hold of the shift alone takes 300 to 1,800 kg of line for each meter of ring and leaves the oval and everything above it growing. A passive hold of the first eight shapes takes more line than the casing weighs, and the ninth shape still grows. So: no.

### B4. The standing force

[LIN] The ring held about its design place under the field's 1-wave terms (the 183 MN):

| K | Casing's circle rests off-center | Steady change at a line, toward the Earth | Line let out or taken in | The 2-wave terms: pull toward the Earth |
|---|---|---|---|---|
| 17.1 MN/m | 22.4 m | 227 kN (29.5 % of 772 kN) | 20.2 km | 232 kN |
| 56.7 MN/m | 4.1 m | 134 kN (17.4 %) | 11.9 km | 303 kN |
| 855.6 MN/m | 0.2 m | 115 kN (14.9 %) | 10.2 km | 157 kN |

Carrying the standing force costs each line 15 % or more of its pull all the time, and the 2-wave terms cost more again. The lines stand at their working stress. Letting the ring rest at its own place of balance (A5) costs nothing steady. The hold is then set about that place. That is the easier of the two. [From LIN statics. The place of balance was not found by a held run.]

### B5. Damping through lines to the ground

[LIN] Damping alone on the casing's speed past the ground, e-fold times of growth in minutes:

| Damping (N s/m for each meter of ring) | Shape 1 | 2 | 4 | 8 |
|---|---|---|---|---|
| 0 | 15.7 | 11.2 | 9.2 | 7.5 |
| 10 | 16.3 | 11.3 | 9.4 | 7.7 |
| 100 | 21.1 | 13.4 | 10.1 | 7.4 |
| 1,000 | 89.5 | 31.6 | 12.4 | 5.9 |

No amount stops the growth, and for the shorter shapes more damping makes it faster. The growing motions are ones whose energy, seen from the ground, falls as they grow, so taking energy out through the lines does not stop them. A hold between the two thresholds is made unsteady by damping: shape 2 at 21.3 MN/m is steady with none and grows with an e-fold time of 230 minutes with T_d = 100 s.

Above the "steady in every case" threshold damping does work, slowly: 1.2 days for the shift and 12 days for the oval at best (T_d 100 to 300 s, hold at twice the threshold).

So a line to the ground can take energy out of an in-plane motion only where the hold is already stiff enough, and then over days. In this model it is not a damper for the ring's harmonics.

## Part C. The literature

- **Breakwell 1981, "Stability of an Orbiting Ring", Journal of Guidance and Control 4(2), 197 to 200.** Not opened. The AIAA page (DOI 10.2514/3.56071) refused the fetch. Nothing in this report is taken from it. [unverified]
- **Breakwell 1983, "Orbiting chains and rings"**, JPL workshop proceedings, NASA record 19830027810. The abstract was read. It describes "a complete ring of satellites cabled together at synchronous altitude" held in tension by a slight increase in altitude, and says: "This configuration is, however, unstable, and an active feedback control scheme is required to stabilize it. A possible scheme involves local cable length adjustment based on measurement of local altitude and shape variations and their rates." That ring orbits freely, with no fast cable inside a casing and no lines to the ground, so it is a different ring. It agrees with this round in kind: unstable, and held only by active control that uses both position and rate.
- **Rippert 2014, arXiv:1412.1881.** Its abstract says earlier work found rigid and flexible rings "unstable in the plane of the ring unless an active stabilization system is employed". The body, where Breakwell is cited, could not be read. [unverified]

## What the model leaves out

- The casing's stiffness in bending, and any damping in the bearing or structure. The shortest shapes depend on them.
- The control of the levitation. A controlled bearing is the first place to look for what steadies the short shapes.
- The LIMs, motion out of the plane, the Earth's flattening in the growth rates, the Moon and the Sun, launches.
- The lines' own waves and swing, and the 25 km between pairs. The lines are evenly spread springs.
- The spool as a machine, and the filter a real hold needs.

## For Paul to rule on

1. Chapter 11's opening and Section 17.6 say the anchor lines hold the ring in place. In the plane they do not, with or without control of the shift alone, because every shape grows in this model.
2. The short-shape growth (A3) comes from the casing's 12,000 kg/m on a 103,569 kg/m cable at 8,847 m/s relative speed. It needs a model of the levitation's control and of the casing in bending before the book says anything about it. Whether to build that is the next question.
3. The casing's stiffness along its length changes several answers (A5, B2, B3) and has no figure in the book.

## Sources

- [NASA NTRS 19830027810, Breakwell, "Orbiting chains and rings"](https://ntrs.nasa.gov/citations/19830027810)
- [arXiv:1412.1881, Rippert, "Stable Orbits of Rigid, Rotating, Precessing, Massive Rings"](https://arxiv.org/abs/1412.1881)
