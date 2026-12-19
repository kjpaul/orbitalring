# Round 59: the ring's LIMs: the test that tells the thrust models apart

Report for Paul, 19 December 2026. Brief: `Claude_Code_instructions_round59_ring_lim_test_of_the_thrust_models_2026-12-19.md`. Formulas: `docs/round59_derivations_2026-12.md` (T1 to T7). Logs, plots and the drawing: `runs/round59_logs/`. One page in plain words: `docs/round59_the_test_in_one_page_2026-12.md`. Scope: only the LIMs in the casing that drive the cable. This round designs tests. It changes nothing in the design and does not say which model is right.

## The plain answer

**The book has 368 days by model 1 with a 100 m coil. That stands.** By model 4 that coil does not deploy the ring. No motor of this kind has been measured, and that is as true of model 1 as of model 4.

**1. The two models part on one figure that a bench can measure: how long a current lasts in a plate that is much narrower than the pole is long.** Model 1 has it 5 to 20 times longer than model 4. Everything else follows from it: where the push is largest, how large it is, and whether a 100 m coil works.

**2. The clearest test needs no wheel.** A straight piece of aluminum strip lies at rest under three poles of flat copper coil with no iron, and the push on the coils is read against the frequency.

| Strip 120 by 30 mm at rest, 100 A in 40 turns | Model 1 | Model 2 | Model 3 | Model 4 |
|---|---|---|---|---|
| Frequency of most push | 2.9 Hz | 1.1 Hz | Any | 16 Hz |
| The push there | 92 N (9.4 kg) | 130 N (13 kg) | 130 N (13 kg) | 22 N (2.3 kg) |
| The push at 3 Hz | 92 N | 81 N | 130 N | 8 N (0.8 kg) |

FORMULA: each model as it stands, written down before any measurement. A push read to 5% tells models 1 and 4 apart 18 times over.

**3. A wheel adds what only speed can show.** The same strip as a ring on a wheel 2 m across, at up to 150 m/s. Model 1 has no place for the strip's speed. Model 4 says the push at a set slip falls to a third at 150 m/s, that flat coil ends take nearly all of it away at low slip, and that a longer motor pushes more for each pole.

**4. A test on paper did not settle it, but one could.** I found no published measurement of a motor with no iron over a flat plate. The measured motors are iron-cored, and none of the four models can be applied to them as they stand. Argonne's strip under a magnet bears out the way model 4 works out currents in a strip, to about 3%, but it is not a motor and model 1 has nothing to say about it. The report you sent, on the Research Vehicle's motor, has five runs with measured thrust at 40 to 89 m/s, at the ring's own ratio of times. Its thrust at the same slip frequency fell by only 5% from 40 to 83 m/s. The models would have to be extended to an iron-cored motor before they can be run against it.

**5. An independent calculation was run.** With the strip at rest, a finite-element solver that shares nothing with the four models (Elmer) gives 8.0, 21.4 and 19.3 N at 3, 15 and 30 Hz. Model 4 gives 8.0, 20.9 and 18.2 N. Model 1 gives 92, 39 and 28 N. So the mathematics of the strip at rest comes out model 4's way, within 6%. That is a calculation and not a measurement: it cannot speak for the metal or the build, and a run with the strip moving did not give usable figures.

**6. What no bench can show:** 8.8 km/s, a pole 83 times as long as the plate is wide, and the titanium aluminide itself. The bench tests the models, and the models then carry the answer to the ring.

### Questions for Paul

1. **The ring's LIMs, the bench test: how far to take it.** The design here is on paper: sizes, predictions, a parts list and a drawing. The first stage, the strip at rest, is a few weeks' work for a workshop or a university laboratory. Either the next round takes that first stage to drawings that a named laboratory could build from, or the design stays on paper until you have someone to build it. Which do you want?
2. **Chapter 9, what it says about the thrust models while the question is open.** Either the chapter says in a sentence that no flat motor without iron over a narrow plate has been measured, by any of its models, and names the test that would settle it, or it stays as it is until a test exists. Which do you want?
3. **The thrust models, a paper test against the Research Vehicle's five measured runs.** The motor is iron-cored, and the four models are for coils with no iron. Either a next round extends model 1 and model 4 to an iron-cored motor, each marked as an extension, and runs both against the five measured thrusts, or the models stay as they are and the paper test rests at "not settled". Which do you want?

## How the figures are marked

- **FORMULA:** a model applied as it stands. All the rig's predictions are FORMULA. Models 1 to 3 are `lim_physics.py`'s functions. Model 4 is round 55's field calculation.
- **SIM:** a run of a solver. In this round that is Elmer's finite-element run (Part C).
- **LOOKED UP:** `runs/round59_logs/lookup_round59.md`, [P1] to [P16]. Each entry says OPENED, SNIPPET (a search result only), NOT OPENED or FROM MEMORY.
- **ASSUMED:** a figure I chose. Listed near the end.

Kilograms beside a force are the mass it would hold up at sea level. "The rig" is the main rig of Part D unless a line says otherwise: strip of aluminum alloy 6061, 120 mm by 30 mm; pole pitch 0.5 m; three poles; coils 200 mm wide with 40 turns in a band 60 mm wide, 20 mm from the strip; 100 A peak in each coil; ends spread over a third of a pole.

## Part A. Where the models part, in things that can be measured

### 1. The same LIM by each model

The rig (FORMULA, `partA_where_the_models_part.txt`):

| | Model 1 | Model 2 | Model 3 | Model 4 |
|---|---|---|---|---|
| Time the strip's currents take to die | 55 ms | None in the model | None | 10.9 ms |
| Slip of most thrust, strip at rest | 2.9 m/s | 1.1 m/s | Any | 16 m/s |
| The same, strip at 150 m/s | 2.9 m/s | 14 m/s | The largest allowed | 52 m/s |
| Most thrust, at rest; at 150 m/s | 92 N; 92 N | 130 N; 130 N | 130 N; 86 N | 22 N; 15 N |
| Thrust at 15 m/s of slip: at rest, 75 m/s, 150 m/s | 39, 39, 39 N | 21, 102, 129 N | 130, 22, 12 N | 22, 14, 7 N |
| Heat left in the strip for each newton, 75 m/s, slip 5 m/s | 5 W | 5 W | 5 W | 65 W |
| The same, slip 15 m/s | 15 W | 15 W | 15 W | 41 W |
| Six poles of 0.25 m in place of three of 0.5 m, same length | 17.7 times the thrust | 1.3 times | 1.0 | 2.9 times |
| Eight poles in place of three (2.67 times the length), 75 m/s | 2.67 times | 2.67 times | 2.67 times | 4.2 times |
| Flat ends against spread ends, 75 m/s, slip 5 m/s | 80 N both | 70 N both | 8 N both | 2.3 N flat, 6.7 N spread |
| A strip half as wide under the same coils, at rest | The same thrust | The same | The same | 0.21 of the thrust |
| Pole 0.25 m against 1.0 m, most thrust at rest | 7.2 times | 0.25 times | 0.25 times | 1.7 times |

The ring's own LIMs, 100 A, plate at 300 K (FORMULA; model 4 from round 55's, 56's and 58's tables):

| | Plate's time: model 1, model 4 | Slip of most thrust at 10 m/s: model 1, model 4 | Thrust at 37 m/s of slip and 8,847 m/s: model 1, model 4 | Heat for each newton there: model 1, model 4 |
|---|---|---|---|---|
| The book's design, flat ends | 828 ms, 41 ms | 39 m/s, above the 200 m/s allowed | 366 N, a drag of 20 N | 37 W, no thrust |
| The book's design, ends spread over 33 m | 828 ms, 41 ms | 39 m/s, above 200 m/s | 366 N, 38 N | 37 W, 13,200 W |
| Set B (12.5 m, plate 1.2 m) | 388 ms, 41 ms | 10 m/s, 114 m/s | 3,218 N, 260 N | 37 W, 2,490 W |
| Set A (12.5 m, plate 2.2 m) | 388 ms, 83 ms | 10 m/s, 48 m/s | 3,218 N, 363 N | 37 W, 2,390 W |

- **The plate's time is where it starts.** Model 1 takes one loop of current under each pole, with the coil's width as its width and the pole's length in its inductance. Model 4 works out the plate's own currents, and finds that they die in a time set by the plate's width and thickness, whatever the pole's length.
- **Models 1, 2 and 3 have no place for the speed of the plate past the coils,** except as the slip ratio in models 2 and 3. They have no place for the coil's ends or for the LIM's length beyond a count.
- **Models 1 to 3 take the plate's heat as thrust times slip speed.** Model 4 has more, because the ends of the coils and of the LIM leave heat for no push.

### 2. Which differences are large and can be seen small and slow

| Difference | Size on the rig | Seen at rest? | Seen at bench speed? | Needs the ring's 8.8 km/s? |
|---|---|---|---|---|
| The plate's time, and with it the frequency of most thrust | 5 times | Yes | Yes | No |
| The size of the most thrust | 4 times | Yes | Yes | No |
| The plate's width under the same coils | 1.0 against 0.21 | Yes | Yes | No |
| A short pole against a long one | 7.2 against 1.7 | Yes | Yes | No |
| Thrust against the plate's speed at a set slip | 1.0 against 0.33 at 150 m/s | No | Yes, from about 50 m/s | No: it needs the right ratio of times, which the rig has at 150 m/s |
| Flat ends against spread | None against 3 times | No | Yes | No |
| Thrust for each pole against the number of poles | None against 1.6 times | Hardly | Yes | No |
| Heat for each newton | 13 times at low slip | No | Yes | No |
| The pole 83 times the plate's width | | | No: a rig would be 250 plate widths long for three poles | The ring's size, not its speed |
| The thrust at 8.8 km/s itself | | | No | Yes |

Every difference that decides between the models shows at bench size. What the bench cannot reach is the book's own ratio of pole to plate, and the speed itself.

### 3. The numbers without units

FORMULA T2. T is model 4's time of the plate's main current at 293 K. The ring is at 8,847 m/s.

| | Time under the LIM | T | Under the LIM / T | Poles | Pole / plate width | Gap / pole | Gap / plate width | Slip that suits T | Pole lengths travelled in T | Thickness / depth of field |
|---|---|---|---|---|---|---|---|---|---|---|
| The book's design | 34 ms | 41 ms | 0.83 | 3 | 83 | 0.002 | 0.17 | 780 m/s | 3.6 | 0.91 |
| Set B | 34 ms | 41 ms | 0.82 | 24 | 10.4 | 0.016 | 0.17 | 97 m/s | 29 | 0.90 |
| Set A | 34 ms | 83 ms | 0.41 | 24 | 5.7 | 0.016 | 0.09 | 48 m/s | 59 | 0.63 |
| Rig, 3 poles, 150 m/s | 10 ms | 10.9 ms | 0.92 | 3 | 4.2 | 0.04 | 0.17 | 15 m/s | 3.3 | 1.14 |
| Rig, 3 poles, 60 m/s | 25 ms | 10.9 ms | 2.3 | 3 | 4.2 | 0.04 | 0.17 | 15 m/s | 1.3 | 1.14 |
| Rig, 3 poles of 0.25 m, 150 m/s | 5 ms | 10.7 ms | 0.47 | 3 | 2.1 | 0.08 | 0.17 | 7 m/s | 6.4 | 1.15 |
| Rig, 12 poles, 150 m/s | 40 ms | 10.9 ms | 3.7 | 12 | 4.2 | 0.04 | 0.17 | 15 m/s | 3.3 | 1.14 |
| Rig, 24 poles of 0.25 m, 150 m/s | 40 ms | 10.7 ms | 3.7 | 24 | 2.1 | 0.08 | 0.17 | 7 m/s | 6.4 | 1.15 |
| Rig, copper strip, 3 poles, 150 m/s | 10 ms | 25 ms | 0.39 | 3 | 4.2 | 0.04 | 0.17 | 6 m/s | 7.6 | 1.14 |
| Round 49's strip, 60 by 10 mm, 3 poles, 60 m/s | 25 ms | 2.0 ms | 12.8 | 3 | 8.3 | 0.03 | 0.25 | 81 m/s | 0.2 | 0.90 |

**What a bench can keep, and what it cannot:**

- **Kept: the time under the LIM against T,** with three poles at 150 m/s (0.92 against the ring's 0.82), and with a copper strip set A's 0.41. This is the number that decides how much of its settled push a LIM gets.
- **Kept: the poles of the book's design (3),** the pole lengths travelled in T (3.3 against the book's 3.6), the gap against the plate's width, and the thickness against the depth of the field.
- **Not kept: 24 poles together with the ring's ratio of times.** With 24 poles the plate is under the rig's LIM four times longer than T. What is lost: sets A and B are tested pole by pole and by their count, but not as they would run at full speed. An aluminum or copper rim cooled in liquid nitrogen would keep it (Part D6).
- **Not kept: the pole 83 times as long as the plate is wide.** The rig has 2 to 8. What is lost: the book's own shape. Sets A and B have 6 to 10 and are matched.
- **Not kept: the gap against the pole's length** (0.04 against 0.002 to 0.016). The gap against the plate's width is kept, and it is that one which sets how much of the field reaches the plate.
- **Round 49's small strip keeps the least:** its currents die in a twelfth of the time it spends under the LIM. It shows the plate's time and the ends, and not the loss of thrust with speed.

## Part B. The test on paper

### 1 and 2. The cases, and which models can take them

| Case | Source | Iron? | Plate against pole | Poles, speed | Which models can be applied as they stand |
|---|---|---|---|---|---|
| The Linear Induction Motor Research Vehicle's motor: five runs with measured thrust, rail currents and gap fields (Elliott, JPL, 1977; the motor's own report by AiResearch, 1977) | [P4] OPENED: the transcription you put in `V1\Research`. [P1] NOT OPENED | Iron-cored: 160 slots, 15 to a pole | Rail of aluminum 7.07 mm thick, about 545 mm wide with its sidebars, under a primary 254 mm wide; pole pitch 355.47 mm: the plate is 1.5 poles wide | 10.7 poles in 3.81 m; 40 to 89 m/s | None as they stand. Models 1 and 4 take coils in free space; here iron sets the field in a 38.1 mm gap. All four would first have to be extended |
| A single-sided motor with solid back iron, on a wheel (General Electric, 1980) | [P3] OPENED in part: the transcription you put in `V1\Research` (its design table and Section 4) | Iron-cored stator, and solid steel behind the rail | Rail of aluminum 6061, 3.175 mm thick and 298.5 mm wide, over a stack 171.5 mm wide; pole pitch 0.200 m: the plate is 1.5 poles wide | 4 poles; to 111 m/s; 60, 150 and 300 Hz; about 1,000 N | None as they stand: iron on both sides of the gap |
| A full-scale single-sided motor with different reaction rails (1981) | [P2] NOT OPENED | Iron-cored | Not found | Not found | None |
| HSST-01's single-sided motor to 300 km/h (1979) | [P9] NOT OPENED | Iron-cored (FROM MEMORY) | Not found | Not found | None |
| Argonne's strip under a magnet (Mulcahy and others, 1992) | [P6]: read in round 49; in this round only the abstract | No iron | Strip 101.6 mm wide, 6.4 mm thick; the magnet about 51 mm long | One magnet with steady current; 36.1 m/s | Model 4's way of working out the strip's currents (round 49's solver), yes. Model 4 as a LIM, and models 1 to 3: no. There is no travelling wave and no slip |
| Coils near a spinning cylinder, with its edge and a channel (Borcherts and Davis, Ford, 1972) | [P7] NOT OPENED; a search result only | No iron | Not found | Coils with steady current | As Argonne's. No figures were obtained, so it was not run |
| Coil launchers (round 56's [M60]) | Not opened again | No iron | Coils round a tube | | None: not a flat plate |
| A linear induction launcher at 500 and 1,500 m/s (NASA) | [P8] NOT OPENED (a scan) | Both kinds, by calculation as far as the search result says | Not found | | Not known |
| The TEAM workshop's problem with a moving conductor | [P11] FROM MEMORY, not searched | No iron | A coil in a moving tube | | None: not a flat strip |
| A motor with no iron over a flat plate, with measured thrust | [P12] NOT FOUND in two searches | | | | |

### 3. The cases against the models

**Argonne's strip, the one case a model can take as it stands.** Lift, drag and side force on the magnet in newtons (round 49's reading of the paper's Figure 2, to about 0.05 N; run again in this round). Models 1, 2 and 3 give no figure for a still magnet.

| Magnet's edge against the strip's edge, in gap heights | Lift: measured, model 4's solver | Drag: measured, solver | Side force: measured, solver |
|---|---|---|---|
| 3.0 (well inside) | 4.19, 4.21 | 1.50, 1.50 | 0.00, 0.00 |
| 2.0 | 4.28, 4.18 | 1.55, 1.51 | 0.19, 0.20 |
| 1.0 | 3.80, 3.85 | 1.54, 1.52 | 0.55, 0.71 |
| 0.5 | 3.28, 3.27 | 1.41, 1.45 | 1.04, 1.08 |
| 0.0 (at the edge) | 2.34, 2.28 | 1.19, 1.21 | 1.27, 1.31 |
| -0.5 (over the edge) | 0.95, 1.17 | 0.74, 0.81 | 1.16, 1.13 |
| -1.0 | 0.42, 0.39 | 0.48, 0.41 | 0.65, 0.67 |

The paper gives no error for its forces. The strip's conductivity is not in the paper and was taken from a similar rig (ASSUMED in round 49).

**The Research Vehicle's motor, which none of the models can take as it stands.** LOOKED UP [P4], Tables 1 and 3. The thrusts are measured; "theory" is the mesh/matrix theory of 1977, which has the end effect. No error is given for the thrusts; the report says "there is the possibility that the thrust data are in error".

| Run | Speed | Slip frequency | Current | Thrust measured | Thrust by the 1977 theory | Measured, brought to 2,000 A |
|---|---|---|---|---|---|---|
| 540 | 39.8 m/s | 16.4 Hz | 2,181 A | 16.30 kN | 13.33 kN (0.82) | 13.71 kN |
| 541 | 83.0 m/s | 18.6 Hz | 1,903 A | 11.77 kN | 8.76 kN (0.74) | 13.00 kN |
| 545 | 89.3 m/s | 36.8 Hz | 2,350 A | 9.73 kN | 7.91 kN (0.81) | 7.05 kN |
| 544 | 39.8 m/s | 106.8 Hz | 2,278 A | 3.34 kN | 2.67 kN (0.80) | 2.57 kN |
| 543 | 83.8 m/s | -0.8 Hz | 1,637 A | -1.92 kN | -1.83 kN (0.95) | -2.87 kN |

Where this motor stands in the numbers of Part A item 3 (FORMULA: the rail's time by the rule for a wide plate in an iron-cored gap, μ0 σ h τ² / (π² g), with the report's gap times 1.15): the rail's currents die in 72 ms; the rail is under the motor for 46 ms at 83 m/s and 96 ms at 40 m/s, so the ratio is 0.64 and 1.3, against the ring's 0.4 to 0.8. It has 10.7 poles. Its plate is 1.5 poles wide, where the ring's is a twelfth to a hundredth of a pole.

### 4. The plain reading

- **No published case separates model 1 from model 4 as the models stand.** The motors that were measured have iron cores, and none of the four models can take them without being extended. I did not extend them.
- **Argonne's strip is the only measured case one of the models can take,** and it tests only half of model 4: how a strip with edges answers a field that moves past it. There the solver is within 3% in lift and drag well inside the strip and within 0.22 N at the worst place. It is close to the ring in one number: the magnet is over a piece of strip for 1.4 ms and the strip's currents die in about 2 ms, a ratio of 0.7 against the ring's 0.8. It says nothing about model 1.
- **The Research Vehicle's motor is the best measured case there is, and it is worth extending the models for.** It ran at the ring's own ratio of times (0.64 at 83 m/s). At nearly the same slip frequency its measured thrust for the same current was 13.7 kN at 40 m/s and 13.0 kN at 83 m/s: it fell by 5%. The theory of the day, which has the end effect, said it should fall much more and came out 18 to 26% under the measurement. The report's own words are that the thrust was "equal to the thrust that would be expected without end losses".
- **That reading cuts both ways and settles nothing yet.** A thrust that does not fall with speed is model 1's shape. But these two runs are at three to four times the slip frequency of most thrust, and at three to four times its best slip model 4 also loses little with speed on the bench rig (0.9 of its thrust at rest, Part D4). And the motor is the opposite of the ring's in one number: its plate is wider than its pole, so it cannot show how a narrow plate behaves, which is where models 1 and 4 part first.
- **What would make it a test:** model 4's field calculation with an iron-backed gap in place of free space, and model 1 with the field of an iron-cored winding, each run for the five runs above. Both are extensions, and I did not make them without being asked. This is question 3.

## Part C. The test by an independent calculation

### 1. What it is, what it needs and what it can settle

Elmer, a free finite-element solver, is on this machine (version 9.0). It solves Maxwell's equations for the rig in three dimensions on a mesh of small bricks, with the coils' currents given and the strip as a bar of metal (T7). It shares no code and no method with any of the four models or with round 49's check: they work with waves along the track and sheets seen from above; it works with a mesh in space.

- **What it needs:** the rig's sizes and the strip's resistivity. Nothing from the models.
- **How long it takes:** for the strip at rest, 4 to 17 minutes a case on one core, for meshes of 41,000 to 121,000 bricks.
- **What it can settle:** the mathematics. Given this strip, these coils and this resistivity, what push and what heat follow.
- **What it cannot settle:** the metal (its real resistivity and its evenness), the build (the coils as wound, the gap as it runs), and whether anything is missing from the equations that all five calculations share.

### 2. The run: the rig with the strip at rest

SIM (Elmer) beside FORMULA (the models). Three poles, flat ends, 100 A. `runs/round59_logs/partC_elmer.txt`.

| Frequency | Elmer, 41,000 bricks | Elmer, 121,000 bricks | Model 4 | Model 1 | Model 2 | Model 3 |
|---|---|---|---|---|---|---|
| 3 Hz: push | 8.4 N | **8.0 N** | 8.0 N | 92 N | 81 N | 130 N |
| 15 Hz: push | 22.8 N | **21.4 N** | 20.9 N | 39 N | 21 N | 130 N |
| 30 Hz: push | 20.9 N | **19.3 N** | 18.2 N | 28 N | 15 N | 130 N |
| 3 Hz: heat in the strip | 26 W | **28 W** | 32 W | 275 W | | |
| 15 Hz: heat | 369 W | **378 W** | 436 W | 584 W | | |
| 30 Hz: heat | 688 W | **692 W** | 791 W | 845 W | | |

- **With the strip at rest, the independent calculation gives model 4's push within 6%:** 0.2% under at 3 Hz, 2% over at 15 Hz, 6% over at 30 Hz, and the finer mesh is the closer of the two. It is 11 times below model 1 at 3 Hz.
- **Its heat is 13 to 14% below model 4's.** I do not know which of the two is nearer; a third, finer mesh was not run.
- **A second way of reading the push from the same run** (the current times the field, summed over the strip) gives 7.2, 19.1 and 17.0 N, 10% lower. The spread between the two readings is the size of the error of this mesh.
- **What this settles and what it does not.** It settles that model 4's arithmetic for a strip at rest is right for the rig, and that model 1's is not what Maxwell's equations give for this shape. It does not settle the ring: the strip at rest shows the plate's time and nothing of the speed.
- **A set-up fault, found and put right.** My first runs meshed half the rig and gave a quarter of the push at 3 Hz. The solver was removing the coils' current where it crossed the middle plane. The whole rig, with no such plane, gave the figures above. The faulty runs are kept in the log and not used.

### 3. The strip moving: tried, and not usable

Elmer has a term for a conductor that moves at a steady speed. I ran four cases with it. Their figures cannot be used: the solver's own two readings of the push disagree in sign, and its heat is tens of kilowatts to a megawatt where a kilowatt is expected. The mesh is also far too coarse for the speed. A plain finite-element scheme needs bricks of 0.4 to 2 mm along a strip of 4 to 6 m at these speeds, which is tens of millions of bricks.

**The plan for a moving strip, and its time.** Work in the strip's own frame, where nothing flows through the mesh: the strip stands still and the row of coils is moved along it step by step in time. Each step is one solve of the kind that took 4 to 17 minutes here. A case needs about 300 to 400 steps for the coils to pass and the push to settle. That is one to four days a case on this machine, and four cases (two speeds, two slips) would be one to two weeks, or two to three days with all 16 cores. It was not started.

## Part D. The bench test

### 1. The rig

**A strip as a ring on the rim of a wheel, and before that the same strip straight and at rest.** A wheel, because the strip then passes the coils at a steady speed for as long as a reading takes; a straight track of bench length gives a fraction of a second. The rim and not the face of a disc, because every part of the strip's width then has the same speed. See `runs/round59_logs/rig_drawing.png`.

| Item | Size | Why |
|---|---|---|
| Strip | Aluminum alloy 6061-T6, 120 mm wide, 30 mm thick, a ring 2.0 m across at its middle | Its currents die in 10.9 ms (model 4), which at 150 m/s is the time it spends under three poles |
| Wheel | Radius 1.0 m to the strip; spokes and rim of glass fiber or of aluminum kept 70 mm and more below the strip | No metal near the strip but the strip |
| Rim speed | 0 to 150 m/s, 0 to 1,430 turns a minute | Hoop stress in the strip 61 MPa at 150 m/s against a yield of 276 MPa: a margin of 4.5 (T4). The ring grows 0.9 mm in radius |
| Energy in the strip | 0.69 MJ at 150 m/s, 0.11 MJ at 60 m/s | A guard ring and a closed room at the higher speeds |
| Coils | Flat, no iron, copper at room temperature. Middle turn 0.5 m long and 200 mm wide; 40 turns of 6 mm² in a band 60 mm wide and 6 mm high | 4,000 ampere-turns at 100 A peak |
| Coils to a pole | Three, each a third of a pole on from the last and 60 degrees later, lying on each other | As Figure 9.1 of the book |
| Poles | Three (nine coils, 1.5 m of rim, 86 degrees), eight (4.0 m), twelve (6.0 m of the 6.28 m) | 3 is the book's count |
| Ends of the turns | Two sets of coils: flat (a plain rectangle), and spread over 167 mm of rim | Model 4 says the two differ; models 1 to 3 say they do not |
| Gap | 20 mm from the middle of the coils to the strip's face (8 mm clear) | A sixth of the strip's width, as the ring's 200 mm to 1.2 m |
| Coil frame | Glass fiber, curved to the rim, hung on a load cell so that only the push along the rim is read | |
| Current and heating | 100 A peak in each coil; 0.8 kW in a coil, 7.2 kW in nine; the copper warms 0.7 K a second | Runs of up to a minute, then a pause (T5) |
| Supply | A variable-frequency drive, 0 to 200 Hz (400 Hz for 0.25 m poles), about 400 V and 100 A a phase | An ordinary industrial drive. One coil alone needs about 123 V at 200 Hz |
| Frequency | (Rim speed + slip) / 1 m for 0.5 m poles: 0 to 200 Hz | |
| Drive of the wheel | A motor of 30 kW with a torque meter [ASSUMED size] | The LIM's own push is 0.1 kW to 15 kW of power at the rim; the air's drag on the wheel was not worked out |
| Other strips | 6061 of 120 by 15 mm and 60 by 30 mm; 60 by 10 mm (round 49's); aluminum 1100, copper and brass of 120 by 30 mm; stainless steel | They move the strip's time from 0.6 to 25 ms by known factors (Part D4, table 7) |
| Other poles | Coil sets of 0.25 m and 1.0 m poles | A short pole against a long one |

**The first stage needs none of the wheel:** a straight bar of the same strip, 4 m long, on a bench under the nine coils on their load cell.

### 2. The numbers of Part A item 3 for the rig

They are in the table of Part A item 3. At 150 m/s with three poles the rig has the book's design in four of the six: the times (0.92 against 0.83), the poles (3), the pole lengths travelled in T (3.3 against 3.6) and the gap against the plate's width (0.17). It differs in the pole against the plate's width (4.2 against 83) and in the thickness against the depth of the field (1.14 against 0.91).

### 3. What is measured, and how well

| Measured | How | How well it has to be read | Why that is enough |
|---|---|---|---|
| The push on the coils | A load cell under the coil frame; the wheel's torque meter as a second reading | 5% or 0.5 N | The models differ by 1.6 to 230 times (Part D5) |
| The rim's speed and the frequency | A counter on the shaft; the drive's own frequency | 0.5% each | Gives the slip to 7% at 150 m/s and 15 m/s of slip |
| The coils' current and voltage, each phase | Current probes and a power meter | 1% | The push goes as the current squared |
| The heat in the strip | The strip's warming by thermocouples at rest and an infrared sensor when it turns; a run with no current is taken away for the air's friction | 15% | The models differ 13 times at low slip. At 75 m/s the 61 kg ring warms 0.6 K a minute |
| The field at the entry, the middle and the exit | Hall probes on the frame, 5 mm above the strip's face, and first with no strip at all | 2% | With no strip the two models' coil fields differ by 20% (33.0 against 39.5 mT). With the strip, [P4] found the entry and the exit to be where theory fails first |
| The strip's resistivity and temperature | Four wires on the strip before each set of runs | 1%, and 3 K | Model 4's time goes with it |
| The gap | Feeler gauges at rest; an eddy-current sensor when turning | 0.5 mm | The push changes 1.4% for each millimeter |
| The strip's time, directly | The current in one coil is cut and a pickup coil reads how the strip's current dies | 10% | 55 ms against 10.9 ms |

### 4. The predictions, written down before any measurement

All FORMULA, in `runs/round59_logs/partD_predictions.txt`, with plots `plot1_thrust_against_slip.png` and `plot2_speed_frequency_heat.png`. Three poles, ends spread, 100 A, strip at 293 K.

**Thrust in newtons against the slip, at four rim speeds:**

| Slip, m/s | 1 | 3 | 5 | 10 | 15 | 30 | 50 | 100 |
|---|---|---|---|---|---|---|---|---|
| Model 1, any speed | 57 | 92 | 80 | 49 | 39 | 28 | 22 | 16 |
| Model 2, at rest | 129 | 81 | 53 | 27 | 21 | 15 | 12 | 8 |
| Model 2, 30 m/s | 8 | 63 | 120 | 93 | 60 | 30 | 18 | 11 |
| Model 2, 75 m/s | 3 | 28 | 70 | 129 | 102 | 50 | 29 | 14 |
| Model 2, 150 m/s | 2 | 14 | 39 | 114 | 129 | 80 | 45 | 20 |
| Model 3, at rest | 130 | 130 | 130 | 130 | 130 | 130 | 130 | 130 |
| Model 3, 30 m/s | 4 | 12 | 19 | 32 | 43 | 65 | 81 | 100 |
| Model 3, 75 m/s | 2 | 5 | 8 | 15 | 22 | 37 | 52 | 74 |
| Model 3, 150 m/s | 1 | 3 | 4 | 8 | 12 | 22 | 32 | 52 |
| Model 4, at rest | 2.8 | 8.2 | 12.9 | 19.9 | 22.0 | 19.6 | 16.2 | 12.2 |
| Model 4, 30 m/s | 3.3 | 7.2 | 10.7 | 17.2 | 20.3 | 19.4 | 16.0 | 12.1 |
| Model 4, 75 m/s | 3.0 | 4.9 | 6.7 | 10.8 | 14.1 | 18.0 | 16.2 | 12.0 |
| Model 4, 150 m/s | 3.3 | 3.8 | 4.2 | 5.2 | 7.2 | 12.3 | 14.8 | 12.3 |

**Thrust against the rim's speed at 15 m/s of slip:**

| Rim speed, m/s | 0 | 15 | 30 | 50 | 75 | 100 | 125 | 150 |
|---|---|---|---|---|---|---|---|---|
| Model 1 | 39 | 39 | 39 | 39 | 39 | 39 | 39 | 39 |
| Model 2 | 21 | 41 | 60 | 82 | 102 | 117 | 125 | 129 |
| Model 3 | 130 | 65 | 43 | 30 | 22 | 17 | 14 | 12 |
| Model 4 | 22.0 | 21.4 | 20.3 | 17.6 | 14.1 | 11.5 | 9.3 | 7.2 |

**Heat left in the strip for each newton, in watts.** Models 1, 2 and 3: the slip speed in m/s. Model 4:

| Slip, m/s | 1 | 3 | 5 | 10 | 15 | 30 | 50 | 100 |
|---|---|---|---|---|---|---|---|---|
| At rest | 1.2 | 3.5 | 5.8 | 12 | 18 | 35 | 59 | 118 |
| 30 m/s | 48 | 26 | 21 | 20 | 23 | 39 | 63 | 122 |
| 75 m/s | 131 | 85 | 65 | 46 | 41 | 45 | 66 | 127 |
| 150 m/s | 208 | 183 | 169 | 142 | 106 | 75 | 76 | 130 |

**Flat ends against spread ends, model 4, in newtons** (models 1 to 3 give one figure for both):

| | At rest | 30 m/s | 75 m/s | 150 m/s |
|---|---|---|---|---|
| Slip 3 m/s: flat, spread; model 1 | 8.0, 8.2; 92 | 1.3, 7.2; 92 | 0.4, 4.9; 92 | 0.3, 3.8; 92 |
| Slip 15 m/s | 20.9, 22.0; 39 | 15.7, 20.3; 39 | 10.5, 14.1; 39 | 4.1, 7.2; 39 |
| Slip 30 m/s | 18.2, 19.6; 28 | 14.9, 19.4; 28 | 15.0, 18.0; 28 | 9.7, 12.3; 28 |

**Three poles against eight and twelve, thrust for each pole in newtons, slip 15 m/s:**

| | Model 1: 3, 8, 12 poles | Model 4: 3, 8, 12 poles |
|---|---|---|
| At rest | 13.0, 13.0, 13.0 | 7.3, 8.4, 8.6 |
| 75 m/s | 13.0, 13.0, 13.0 | 4.7, 7.4, 7.8 |
| 150 m/s | 13.0, 13.0, 13.0 | 2.4, 4.8, 6.4 |

**A short pole against a long one, three poles each, the most thrust and its frequency with the strip at rest:**

| Pole pitch | Model 1 | Model 2 | Model 3 | Model 4 |
|---|---|---|---|---|
| 0.25 m | 377 N at 12.5 Hz | 65 N at 2.1 Hz | 65 N | 29.7 N at 16.7 Hz |
| 0.5 m | 92 N at 2.9 Hz | 130 N at 1.1 Hz | 130 N | 22.1 N at 16.2 Hz |
| 1.0 m | 52 N at 1.7 Hz | 259 N at 0.5 Hz | 259 N | 17.9 N at 16.7 Hz |

Model 4's frequency of most thrust is the same for every pole, about 16 Hz, because it is set by the strip and not by the pole. Model 1's moves from 1.7 to 12.5 Hz.

**Other strips under the same coils, at rest: the strip's time, and the frequency of most thrust:**

| Strip | Model 1 | Model 4 |
|---|---|---|
| 6061, 120 by 30 mm | 55 ms, 2.9 Hz | 10.9 ms, 16.5 Hz |
| 6061, 120 by 15 mm | 28 ms, 5.8 Hz | 6.2 ms, 28 Hz |
| 6061, 60 by 30 mm | 55 ms, 2.9 Hz | 4.4 ms, 41 Hz |
| 6061, 60 by 10 mm | 18 ms, 8.5 Hz | 2.0 ms, 92 Hz |
| Aluminum 1100, 120 by 30 mm | 75 ms, 2.1 Hz | 14.9 ms, 12 Hz |
| Copper, 120 by 30 mm | 128 ms, 1.3 Hz | 25 ms, 7.1 Hz |
| Brass, 120 by 30 mm | 34 ms, 4.7 Hz | 6.8 ms, 26 Hz |
| Stainless steel 304, 120 by 30 mm | 3.1 ms, 52 Hz | 0.6 ms, 296 Hz |
| 6061, 120 by 30 mm, 40 K warmer | 48 ms, 3.3 Hz | 9.6 ms, 18.6 Hz |

Halving the strip's width leaves model 1's figures as they are and moves model 4's by 2.5 times. That is a test of its own.

**The gap.** The models take every coil at one distance. Three coils lie on each other, 6 mm apart. With the gap at 14, 20 and 26 mm the push at rest and 15 m/s of slip is 42, 39 and 36 N by model 1 and 25, 22 and 19 N by model 4. So the stacking moves both models by about 12% either way and does not blur the difference between them. The order of the three layers can be changed between runs to take it out.

### 5. The few runs that settle it

FORMULA, `partD5_the_few_runs.txt`. A thrust is taken as read to 5% or 0.5 N [ASSUMED].

| Run | Model 1 says | Model 4 says | How sure the reading would be |
|---|---|---|---|
| 1. Strip at rest, the push at 3 Hz | 92 N | 8 N | The two are 18 times the error apart |
| 1b. Strip at rest, the frequency of most push | 2.9 Hz | 16 Hz | 17 times |
| 2. Strip at rest, 15 Hz: the push with a strip 60 mm wide against the 120 mm strip | The same | 0.21 of it | 16 times |
| 3. Rim at 150 m/s against rim at rest, the push at 15 m/s of slip | The same | 0.33 of it | 13 times |
| 4. Flat ends, rim at 75 m/s, 3 m/s of slip | 92 N | 0.4 N | 20 times |
| 5. Eight poles against three, rim at 75 m/s, 15 m/s of slip | 2.67 times the push | 4.2 times | 7 times |
| 6. Rim at 75 m/s, 5 m/s of slip: heat in the strip for each newton | 5 W | 65 W | 6 times, with the heat read to 15% |

- **Runs 1, 1b and 2 need no wheel.** They settle the plate's time, which is the root of the difference.
- **Runs 3 to 6 need the wheel.** They settle what model 4 adds and model 1 has no place for.
- **What would bear out neither:** a frequency of most push well away from both 2.9 and 16 Hz; a push of the wrong size at the right frequency; a push that rises with the rim's speed (model 2's shape) or falls as one over the speed (model 3's).

### 6. What the bench cannot show

| Not shown | Why | Would a second rig close it? |
|---|---|---|
| 8.8 km/s | No wheel holds together | No. The ring's ratio of times is reached at 150 m/s, and it is that ratio and not the speed that the models turn on |
| 24 poles with the ring's ratio of times (sets A and B at full speed) | With 24 poles the strip is under the rig's LIM four times longer than its currents last | **Yes: a rim of pure aluminum or copper cooled in liquid nitrogen.** Its resistivity falls about 8 to 12 times, the strip's time rises to 0.1 to 0.2 s, and 24 poles of 0.25 m at 75 to 150 m/s then have the ring's 0.3 to 0.8. A cold rim that turns is a national laboratory's rig. FORMULA from T2; the cold resistivities are from memory and were not looked up |
| The pole 83 times the plate's width | Three such poles on a 120 mm strip are 30 m | Only by a narrow, thin strip, whose time is then too short. Not closed |
| Superconducting coils | The rig's coils are copper | Not needed for the plate's part. The tape's own losses are round 58's Part C |
| The titanium aluminide's resistivity | The strip is aluminum | A four-wire test on a bar of the alloy, round 49's item 2. Separate and small |
| A plate in lengths with gaps | The strip is one ring | Yes, on the same wheel: a ring cut into lengths |
| The cable behind the plate, and the bearing's plates beside it | Nothing lies behind the strip | Yes, on the same wheel: a second ring of the cable's material under the strip |
| The plate's heating over a year | Runs of a minute | No |

### 7. A parts list, and who could build it

| Part | Size | Stage |
|---|---|---|
| Straight bar of 6061, 120 by 30 mm, 4 m long; a second of 60 by 30 mm | Stock sizes | At rest |
| Nine flat coils, 0.5 m by 0.2 m, 40 turns of 6 mm² enamelled copper, potted; a second set with spread ends | 56 m of wire each | At rest |
| Coil frame of glass-fiber board on a linear slide, with a load cell of 200 N | | At rest |
| Variable-frequency drive, three-phase, 0 to 400 Hz, 400 V, about 75 kVA; current probes; a three-phase power meter | Industrial stock | At rest |
| Hall probes (3), thermocouples (6), a pickup coil, a data logger | | At rest |
| Rolled ring of 6061-T6, 2.03 m outside, 1.97 m inside, 120 mm wide (61 kg); further rings of other metals | A forge's or ring-roller's part | Wheel |
| Wheel of 1 m radius with a glass-fiber rim, shaft, bearings, balanced for 1,430 turns a minute | | Wheel |
| Drive motor, 30 kW [ASSUMED], with its own drive and a torque meter; a brake | | Wheel |
| Guard ring and enclosure for 0.7 MJ | | Wheel |
| Infrared sensor, eddy-current gap sensor, shaft counter | | Wheel |
| 27 more coils for 12 poles; coil sets of 0.25 m and 1.0 m poles | | Wheel, later |

- **The stage at rest:** a workshop with a winding bench, or any university laboratory for electrical machines.
- **The wheel to 60 m/s** (570 turns a minute, 0.11 MJ): a university laboratory.
- **The wheel to 150 m/s:** a university laboratory with a spin-test cell, or a national laboratory.
- **The cold rim of Part D6:** a national laboratory.

No prices were looked up.

### 8. The drawing and the page

The drawing is `runs/round59_logs/rig_drawing.png`. The page for you is `docs/round59_the_test_in_one_page_2026-12.md`.

## Documents that would help, if you can fetch them

You asked which documents I could not get. In order of use:

1. **R. H. Borcherts and L. C. Davis, "Force on a Coil Moving over a Conducting Surface Including Edge and Channel Effects", J. Appl. Phys. 43(5), 2418 (1972).** Coils with no iron near the edge of a moving conductor, with measured lift and drag. It is the one other case model 4's solver can take as it stands. The Ford report you put in the folder (the 1972 maglev appendix) may hold the same measurements; it is a scan and I did not read it in this round.
2. **H. Bolton, "Transverse edge effect in sheet-rotor induction motors", Proc. IEE 116(5), 725 (1969).** Measurements on a plate with different overhangs. It bears on the very figure the models disagree about, a plate narrow against its pole, though with iron.
3. **R. B. Powell and J. H. McConville, "Linear Induction Motor Research Vehicle Reaction Rail Current and Airgap Flux Distribution Test", AiResearch 75-11965 (1975),** and **[P1], the AiResearch report of June 1977.** The first has the thrust table that the NASA report quotes; either may give the thrusts' error and more runs.
4. **"Performance of a Single-Sided Linear Induction Motor with Solid Back Iron and with Various Rail Configurations", FRA/ORD-80/73,** and **the 1981 report on different reaction rails [P2].** Rails of different widths under the same motor.
5. **Anything that measures a linear motor with no iron over a flat plate or strip.** I found none. A thesis or a laboratory report would do.

## What was not done

- Most of the published test reports could not be opened from this machine: the Department of Transportation's library refused the requests, and the NASA and Argonne files are scans without text. Two came from you as transcriptions during the round ([P3], [P4]); of [P3] only the design table and Section 4 were read. The rest of Part B's table rests on search results and abstracts where it says so.
- The Ford maglev report of 1972 in `V1\Research` (a scan) was not read.
- None of the four models was extended to an iron-cored motor, so none was run against the measured motors.
- Borcherts and Davis's coils near a cylinder were not run: no figures were obtained.
- The independent calculation with the strip moving. Elmer's own term for it gave figures that cannot be used, and the sound way (the coils stepped along a still strip) needs days of computing. Nor a third, finer mesh at rest, nor the spread ends, nor other poles and strips in Elmer.
- The field at the entry, the middle and the exit with the strip in place, as predictions. Model 4's code gives thrust and heat; its field at a point was not taken out. Only the coils' field with no strip is given.
- The side force and the lift on the coils, which a rig would also feel.
- The air's drag on the wheel, the wheel's own design and its balance, the guard's thickness.
- The drive's reactive power with all coils and their mutual inductance; only one coil alone was worked out.
- The cold rim: its resistivities are from memory, and no design was made.
- Prices.
- A fresh run of the book's design: its 368.0 days and 401 N were read again from round 56's long run, and no file of the tool was changed.

## Every assumed figure

| Figure | Value | What it does |
|---|---|---|
| A thrust is read to | 5% or 0.5 N | Sets "how sure" in Part D5 |
| The strip's heat is read to | 15% | Run 6 |
| Drive motor of the wheel | 30 kW | A size for the parts list only |
| The coils' wire and band | 6 mm² in 60 by 6 mm | Sets the heating and the stacking; the models see only the band's width |
| All coils at one gap | 20 mm | The models' own way; the three layers differ by 6 mm, worth 12% of the push |
| Resistivities of the strips | Handbook values from memory for aluminum 1100, copper, brass [P14] | A real strip is measured before the test |
| 6061's yield and stiffness | 276 MPa, 68.9 GPa, from memory [P13] | The rim's margin |
| The Argonne strip's conductivity | 2.459 × 10⁷ S/m, round 49's | Part B's only run |
| The curve of the rim | Left out: the models take a straight track | The rim's radius is 50 times the gap |

## Sources

`runs/round59_logs/lookup_round59.md`, [P1] to [P16]. Those the report leans on:

- [P4] D. G. Elliott, "Comparison of experimental and theoretical reaction rail currents, rail voltages, and airgap fields for the linear induction motor research vehicle", NASA-CR-154528 (1977). Abstract opened.
- [P6] T. M. Mulcahy, J. R. Hull, J. D. Almer, T. D. Rossing, "Edge effects on forces and magnetic fields produced by a conductor moving past a magnet", IEEE Trans. Magnetics 28(5), 3318-3320 (1992). Read in round 49; abstract opened in this round.
- [P1] J. Colmery, R. Day, G. Kalman, S. Mitchell, "Design and Testing of a 12000 KVA Linear Induction Motor and Power Converter", FRA/ORD-76/305 (1977). Not opened.
- [P7] R. H. Borcherts and L. C. Davis, J. Appl. Phys. 43(5), 2418-2427 (1972). Not opened.
- [P15] Elmer 9.0, CSC, the finite-element solver as installed on this machine.

## Files

- **New tools:** `tools/round59_rig.py`, `tools/round59_parts.py`, `tools/round59_elmer.py`.
- **New documents:** `docs/round59_quick_results_2026-12.md`, `docs/round59_the_test_in_one_page_2026-12.md`, `docs/round59_derivations_2026-12.md`, and this report.
- **Logs** in `runs/round59_logs/`: `partA_where_the_models_part.txt`, `partD_predictions.txt`, `partD5_the_few_runs.txt`, `partC_elmer.txt`, the Elmer cases in `elmer/`, `plot1_thrust_against_slip.png`, `plot2_speed_frequency_heat.png`, `rig_drawing.png`, `lookup_round59.md`, `check_tests_before.txt`, `check_tests_after.txt`, and one table of model 4 for the book's design with flat ends in `tables/`.
- **The machine:** 16 cores. No other round was running. The models' runs take seconds to minutes in one process; Elmer ran up to eight cases at once, one core each. One Elmer case with the strip moving was stopped unfinished at the end.
- **Not changed:** `lim_config.py`, `lim_physics.py`, `lim_simulation.py`, `lsm_config.py`, `lsm_simulation.py`, and every file of rounds 56 to 58. `tests/test_reference_values.py` gives 32 passed and 11 skipped before and after.
- Nothing was committed. Nothing in `D:\AST\ORE\V1` was created or changed.
