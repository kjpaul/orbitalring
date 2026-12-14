# Round 36: the push along the ring, the stations of vertical lines, and the launch lines at 30 m

December 2026. Report only: nothing here is written into the book. Brief: `Vol_III/Claude_Code_instructions_round36_push_stations_launch_lines_2026-12-13.md` (Parts A, B and C, with Paul's rulings on round 35). Tools: `tools/round36_push.py`, `tools/round36_lim.py`. Derivations: `docs/round36_derivations_2026-12.md` (U1 to U7). Logs: `runs/round36_logs/`.

Every result is marked SIM (a run of the particle model), FORMULA (worked out, with its derivation) or ASSUMED.

## The plain answer

Paul, Part A comes first, as the brief asks. It bears on what you agreed for the book, and it needs your ruling.

**Part A. Having the LIMs hold the casing against the motor's push costs too much. I recommend that the book does not describe it that way.**

- **The book session's arithmetic is right (FORMULA).** A LIM force between the casing and the cable costs that force times 8,847 m/s. The motor's 83.3 MN passed to the cable would be 737 GW. The LIMs' limit of 1.605 N/m is 71.4 MN and 631 GW of mechanical power, 7.1 MW at each site, and by the repository's LIM model the sites draw 913 GW at that point. The launch itself never draws more than 416 GW.
- **In the run the hold does four bad things (SIM).** The LIMs are at their limit for the first twelve minutes, and the casing still slides 31 m. They pass 2,764 TJ into the cable up to the release and take 1,350 TJ out while the sled is braked, against the launch's own 4,612 TJ. The ring grows from launch to launch, because each braked launch leaves 0.033 m/s in the cable: the mean radius at the release is 52 m over the design circle at the first launch of a day and 119 m at the seventh, with the cable's tension up by 471 MN. And with six spacecraft standing on the ring, the first launch of the day loses the level of the gap (26 mm away from the sleds where the other arrangements have 3 mm), because LIMs at their limit on the whole casing have nothing left for the ring's shapes.
- **Letting the reaction lines take the push works, with a light brake from the LIMs (SIM and FORMULA).** With the LIMs only braking the casing's swing inside 10 GW, the first launch from a ring at rest sends the casing 3.6 km along the ring at up to 0.6 m/s, and the reaction lines pull 52 MN. In a steady day of seven launches the casing sits 0.84 km west of its place and swings over 0.2 km. The gap, the stations' pull and the ring's shapes are the same as with no push at all. The LIMs' brake passes 144 TJ a day each way. With the hold the LIMs draw 14,300 TJ in the day.
- **Nothing in the gap, the plan or the mass driver track minds the casing moving at 0.6 m/s (SIM and FORMULA).** The push has to be in the plan, and it is. The spacecraft leaves with the casing's speed added, up to 0.4 m/s on the first day and nothing in a steady day, from a place up to 2.8 km along the ring. Both are known hours ahead.
- **The light brake has one condition, which is new: the time between heavy launches (FORMULA).** The casing swings on the reaction lines with a period of 10.6 hours. Seven launches a day cancel each other. Heavy launches 10.6 hours apart would push in step, and the swing would grow 8 km a day against a brake of 10 GW. It takes 124 GW to stop that. Two heavy launches a day, 12 hours apart, swing the casing 5 to 7 km each way. So the book can describe the light brake, with either a rule for the schedule or a stronger brake for the days that need it.
- **The LIMs' other work is not small, which is also new (SIM, FORMULA).** In every arrangement the LIMs hold each stretch of casing at its place along the ring, which is what keeps the ring's long shapes from growing. That hold passes about 40 GW of driving on one part of the ring and 40 GW of braking on another during a heavy launch, and about 30 GW each way around the clock on a day of seven launches. It comes from the casing's weight on a ring that is tens of meters off-center, and a weaker hold does not make it smaller. The energy cancels, but the power has to be carried along the ring, and the LIMs have to be able to brake. The repository's LIM model has no braking. Chapter 9's "mostly idle" does not fit this.
- **Table 3.2 stands if the heaviest launch has no launch lines (SIM).** 39.6 m, 22.1 m off-center, +156.5 MN, 0.0229%, from the run of one launch in arrangement (c) within 10 GW. With the launch lines of your ruling 2 pulling, the same release is a different ring: the mean radius within 1 m, the tension unchanged, 14 m off-center and 9 m oval.

**What I need from you on Part A:** whether the book describes the reaction lines taking the push with a light LIM brake, which is what I recommend, or keeps the LIMs' hold.

**Part B. 96 stations of vertical lines are enough, and they meet the requirement.**

- **The requirement I used: 10 mm of gap error away from the sleds on the ring model through a day of seven design launches**, which is the 15 mm line less 5 mm for what the ring model does not have. [ASSUMED margin]
- **With 96 stations the gap error stays at 5.5 mm or less through three launches on the ring of 2,880 masses (SIM).** A whole day of seven launches on the ring of 1,440 masses stays at 7 to 9 mm around the releases, which is that ring's own spacing at a release, and at 4 to 6 mm through the launches and between them. Nothing builds up from launch to launch.
- **More than 96 buys nothing, 72 are within 1 mm of 96, and 48 are not enough (SIM).** 96, 192 and 384 stations give the same gap error to a tenth of a millimeter. 48 stations show 11 to 13 mm around every release. Lines that are not late, and a levitation that is told what the lines pull, change nothing.
- **For 96 stations (SIM and FORMULA):** each station's pull changes over a range of 2.6 MN. That takes 3 lines of the trolley size at each station, 288 lines in all, standing at 1.6 MN, and 0.94 kg on each meter of ring. The launch lines are 6.1 kg/m. 72 stations with 4 lines each are the same 288 lines.
- **Round 35's open question is answered: the level that "swings from launch to launch" was an error of the runs, not of the ring (SIM).** Seven launches a day are 12,342.857 s apart, and the runs go in steps of 0.08 s. Every release after the first fell between two steps, and the gap error around it follows where in the step it fell: 8 mm on a step, up to 18 mm in the middle of one. With the launches 12,340 s apart the later releases are as clean as the first. The 11 to 20 mm of round 35 Part E and the 15 to 18 mm of this round's first station runs are mostly that error. I have not found which line of the model makes it.
- **The stations have to be all the way around the ring (SIM).** With a quarter of them missing, wherever the quarter is, the ring's long shapes grow by e in about 1,000 s with nothing on the ring, and the gap is lost in about three hours. The controller is round 33's, made for even stations. One made for a ring with a stretch of no stations was not tried.
- **The same lines can do both jobs (SIM and FORMULA).** With the launch lines pulling, the stations' work falls to under a third, and the launch lines can carry it with about 4% more line (6.3 kg/m in place of 6.1). The gap is the same either way.

**Part C. The launch lines at 30 m do what Section 11.6 says for the mean radius, and less for the ring's long shapes.**

- **The cargo launch with the book's lines (SIM):** the mean radius stays within 1 m and the cable's tension does not change. The ring is still 14 m off-center and 9 m oval at the release. The casing is between 32 m inside its design circle at the sled and 13 m outside it on the far side, so "within 30 m" is missed by 2 m. By formula 7% more line closes that (not run). The gap error is the same with and without the launch lines.
- **"A zone that travels with the sled" (FORMULA).** For the heaviest launch the zone is 31,500 km of the 44,473 km. Every line pulls for 17.5 minutes of each 24.7 minute lap and goes through its whole swing once a lap. The straight formula F Z / (8 D) does not hold for a zone that long. The ring formula gives 24.5 m inward at the sled and 8.4 m outward on the far side.
- **Table 11.4's last column (FORMULA and SIM).** The column is right by the formula it was made with. The run of the crewed limit gives 8 to 9 m where the column has 4.4 m, because a real launch moves the ring's long shapes about a quarter more than the steady formula says, and the off-center shape lags. The four lighter launches were not run.
- **How the launch lines have to be spread (SIM).** Lines up to 62 km apart act as an even pull. At 124 km apart, which is five lines at a place, the gap error is 10 to 15 mm through the whole launch, and at 247 km the gap is lost. So the lines stand singly or in twos, at 720 to 1,869 places, all the way around the ring.
- **What the book does not have (FORMULA).** The eased launch lines hang 52.6 N on each meter of ring by their own weight, more than the 40 N/m they pull. Their reels run at 22 to 290 m/s by how fast the pull rises at the ends of the zone, and work with about 14 GW in the last laps.

## How this round's runs are set up

The ring model, the bearing's law, the plan and the holding lines are those of round 35 (`tools/round35_plan.py`), and nothing in them was changed. The launch is the design launch of the ring runs, taken from `lsm_simulation.py` as before: 10,250 t on the sled, 83.3 MN up to 4,994 m/s, then 416 GW, release of the 5,000 t spacecraft at 30 km/s over the casing after 11,395 s, and the empty 5,250 t sled braked to a stand in a further 5,836 s. `tools/round36_push.py` adds four things.

**1. The motor's push and the reaction lines (FORMULA U1).** The motor's push is on the casing, (push) / C on every meter, westward while the sled speeds up and eastward while it is braked. The reaction lines are a spring of 14,400 N/m on the casing as a whole (Section 11.6). The mean radius that follows from the push in each arrangement is worked out from the equations of the ring's shape of no waves and added to the plan.

**2. What the LIMs do, in two parts.** The LIMs' hold of rounds 33 to 35 is split into its mean around the ring and the rest. The rest is the work for the ring's shapes, and it is the same in every arrangement: each stretch of casing is held at its place against the cable with 0.1 N/m^2 and 69 N s/m^2, inside 1.605 N/m at every place. The mean is what the arrangement decides: (a) the LIMs hold the casing as a whole, (b) they do nothing, (c) they brake its speed inside a stated power.

**3. The LIMs' power, energy and heat.** Every LIM force F between the casing and the cable is counted as F x 8,847 m/s of power, with its sign, place by place and added around the ring. "Driving" is power that the LIMs draw to push the cable along its travel. "Braking" is power that they take out of the cable. Heat in the reaction plates and in the cold windings is by the repository's LIM model (FORMULA U2, `tools/round36_lim.py`).

**4. The launch lines on the ring (FORMULA U3) and at single places.** The zone's pull is the sled's whole outward pull spread evenly over a zone centered on the sled, as in round 35 Part G. New here: the same pull brought onto the casing at a stated number of single places.

**The best arrangement, (c) within 10 GW, is carried into Parts B and C.** Part A gives the reasons.

**Rings.** 720 masses (62 km apart) for the side-by-side runs of Part A, where only the differences between the columns matter. 1,440 and 2,880 masses (31 and 15 km) for Part B, where the level of the gap error is the question. Round 35 Part B found that the ring of 720 masses shows 29 mm at a planned release from its own spacing, where the finest ring has 1 to 2.5 mm.

**The launches of a day** are 86,400 / 7 = 12,342.857 s apart, as in round 35, except in the runs marked "12,340 s apart". Part B item 2 says why that matters.

Every result is marked SIM (a run of the particle model), FORMULA (worked out, with its derivation in `docs/round36_derivations_2026-12.md`) or ASSUMED.

## Part A. The push along the ring: what the LIMs' hold costs

### Item 1. The arithmetic, and Part F's run with its power (FORMULA U1, U2; SIM; logs `partA1_arithmetic_and_formula.txt`, `partA1_lim_model.txt`, `partA2_one_launch_three_arrangements.txt`)

**The book session's arithmetic is right.** Each line was worked again from the launch of the ring runs (10,250 t, 83.3 MN up to 4,994 m/s, then 416 GW, release at 30 km/s after 11,395 s, the 5,250 t sled braked in a further 5,836 s):

| | Brief | This round (FORMULA) |
|---|---|---|
| Power for a LIM force F on the cable | F x 8,847 m/s | F x 8,846.9 m/s. It is the same in any frame: in space the cable gains F x 8,331 m/s and the casing F x 516 m/s |
| The limit of 1.605 N/m | 71.4 MN, 632 GW, 7.1 MW a site | 71.38 MN, 631 GW, 7.10 MW of mechanical power at each of 88,946 sites, 803 N a site |
| The motor's 83.3 MN passed to the cable | 737 GW | 737 GW. The motor itself never gives the sled more than 416 GW |
| Impulse of the launch, and its energy into the cable | 3.1e11 N s, 2,700 TJ | 3.075e11 N s, 2,720 TJ |
| The same for the braking of the sled | not given | 1.575e11 N s the other way, 1,393 TJ back; 1.5e11 N s and 1,327 TJ stay in the cable |
| The launch's own energy | 2,250 TJ and 2,360 TJ | 2,250 TJ into the spacecraft, 2,362 TJ into the sled |
| Mean push of seven braked launches a day | 12.2 MN, 108 GW | 12.15 MN, 108 GW |
| Section 11.6's 27 MN and 40 MN | 239 GW and 354 GW | 239 GW and 354 GW |

**One reading in the brief needs a correction.** The 2.01 MW a site of Table 14.2 (179 GW around the ring) is the compressor power of the cold plant at a site in a launch window. It is not what the LIMs can do. The LIMs are built for the deployment, and the figure 1.605 N/m comes from there:

- **Where 1.605 N/m comes from (FORMULA U2).** It is the thrust at the last step of the deployment run of the 165-turn design with 12 MW at a site (`runs/rising_radius_design_165/.../L2_N165_P12MW`): 71.37 MN at 8,847 m/s. What limits the LIM there is its coil voltage of 100 kV. The site draws 10.26 MW at that point: 7.10 MW of mechanical power, 1.73 MW for the cold plant, and the model's two blanket losses. So a LIM force of 1.605 N/m is 913 GW drawn around the ring, not 632 GW, if every site is at its limit.
- **The repository's LIM model has no braking.** It returns no thrust and no heat for a LIM that slows the cable, and nothing in it says whether a site can give power back. Every figure below for power "given back" takes a braking LIM as the mirror of a driving one. [ASSUMED]
- **The model's thrust at full speed is not verified.** Its thrust formula is a steady one. At 8,847 m/s a piece of the reaction plate is under a LIM for 0.034 s, and the model's own eddy currents take 0.87 s to settle. Nothing in the repository checks the thrust for each ampere in that state. [UNVERIFIED]

**Part F's run with the LIMs' power in it (SIM, 720 masses).** The run of round 35 Part F was made again with the LIMs' force, power and energy recorded. It reproduces Part F (mean radius at the release +61.1 m, the casing slides 31 m, stations 1.61 MN). Through the launch and the braking:

| Time from the start | Motor's push on the casing | LIMs on the casing as a whole | LIMs' power | At a site |
|---|---|---|---|---|
| 1 to 5 min | 83.3 MN westward | 70 MN, rising to the limit | +619 GW | 7.0 MW |
| 5 to 12 min | 83.3 falling to 74 MN | 71.4 MN, at the limit | +631 GW | 7.1 MW |
| 12 to 25 min | 42 MN | 67 MN (the casing is brought back) | +594 GW | 6.7 MW |
| 25 to 67 min | 24 MN | 23 MN | +204 GW | 2.3 MW |
| 67 to 133 min | 16.7 MN | 16.8 MN | +149 GW | 1.7 MW |
| 133 min to the release at 190 min | 13.9 MN | 13.9 MN | +123 GW | 1.4 MW |
| Release to 40 min after it | 14.7 to 20 MN eastward | 21 to 22 MN the other way | -190 GW | -2.2 MW |
| 50 to 97 min after the release | rising to 83.3 MN eastward | 71.4 MN, at the limit | -631 GW | -7.1 MW |

(Plus is power that the LIMs draw to drive the cable. Minus is power taken out of the cable.)

- **Energy.** The LIMs draw 2,764 TJ up to the release and take 1,350 TJ out of the cable while the sled is braked, which is 31 GJ and 15 GJ at each site. The formula gives 2,720 and 1,393 TJ for the push alone. The launch itself takes 4,612 TJ. So holding the casing with the LIMs costs six tenths of the launch's own energy again, and it asks for 631 GW at the moment the launch asks for nothing yet (the motor's own power rises from zero to 416 GW over the first ten minutes).
- **Heat by the LIM model (FORMULA U2, for the even part of the force).** Reaction plates 18 TJ, which is 202 MJ at a site and warms the plates in a site's 500 m by 0.4 K if none of it leaves. Cold windings 2.0 TJ, 22 MJ at a site, which takes 164 TJ of compressor work (the plant lifts 0.012 W from 77 K for each W). At the limit a site has 29.5 kW in its plates and 5.8 kW in its cold windings, against 15 kW of cold load when it stands idle. The heat is not what limits this arrangement. The power is.

### Item 2. The three arrangements side by side

In every run the motor's push is on the casing, (push) / C on every meter, as Section 11.6 has the casing pass it along its own length. The reaction lines are a spring of 14,400 N/m on the casing as a whole. The push is in the plan. The LIMs' work for the ring's shapes (the hold of every stretch of casing at its place along the ring, 0.1 N/m^2 and 69 N s/m^2, inside 1.605 N/m) is the same in every arrangement. What differs is what the LIMs do with the casing as a whole:

- **(a)** they hold it, as in rounds 33 to 35;
- **(b)** they do nothing;
- **(c)** they brake its speed along the ring inside a stated power. The brake's rate is set so that it is at that power when the casing moves at 0.1 m/s, and never above the critical rate of Section 11.6.

**One design launch from a ring at rest (SIM, 720 masses, log `partA2_one_launch_three_arrangements.txt`; FORMULA U1 for the 24 hours after it):**

| | No push (round 34) | (a) hold | (b) nothing | (c) 10 GW | (c) 50 GW | (c) 179 GW |
|---|---|---|---|---|---|---|
| Casing's farthest travel along the ring, by formula over 24 h | 0 | 29 m | 3.88 km | 3.64 km | 2.74 km | 1.25 km |
| The same in the run, to an hour after the sled stands | 0.5 m | 31 m | 2.99 km | 2.88 km | 2.43 km | 1.27 km |
| Casing's largest speed along the ring | 0 | 0.03 m/s | 0.64 m/s | 0.62 m/s | 0.52 m/s | 0.28 m/s |
| Reaction lines' largest pull (formula, 24 h) | 0 | 0.4 MN | 55.8 MN | 52.5 MN | 39.5 MN | 18.1 MN |
| LIMs on the casing as a whole | 4 MN | 71.4 MN | 0.2 MN | 1.13 MN | 5.65 MN | 20.2 MN |
| LIMs drive the cable with up to (all sites added) | 41 GW | 631 GW | 41 GW | 44 GW | 62 GW | 179 GW |
| LIMs brake the cable with up to | 46 GW | 631 GW | 41 GW | 34 GW | 59 GW | 179 GW |
| Energy the LIMs draw, and take out of the cable | 414 and 415 TJ | 2,890 and 1,567 TJ | 397 and 398 TJ | 428 and 383 TJ | 661 and 476 TJ | 1,630 and 1,471 TJ |
| Gap error away from the sled: launch, around the release, after it | 2.7, 29.4, 16.1 mm | 3.1, 29.9, 16.4 mm | 2.6, 28.9, 16.1 mm | 2.6, 28.9, 16.2 mm | 2.7, 29.1, 16.3 mm | 2.6, 29.4, 16.0 mm |
| Gap error near the sled around the release | 38.0 mm | 38.3 mm | 37.9 mm | 37.9 mm | 38.0 mm | 38.1 mm |
| Line stations' largest pull | 1.43 MN | 1.61 MN | 1.50 MN | 1.50 MN | 1.49 MN | 1.46 MN |
| Mean radius at the release | +39.2 m | +61.0 m | +38.6 m | +39.6 m | +43.3 m | +51.9 m |
| Off-center, oval, three waves at the release | 22.1, 7.2, 4.3 m | 21.8, 7.2, 4.3 m | 22.1, 7.2, 4.3 m | the same | the same | the same |
| Change of the cable's tension at the release | +154.9 MN, 0.0227% | +241.4 MN, 0.0354% | +152.8 MN, 0.0224% | +156.5 MN, 0.0229% | +171.2 MN, 0.0251% | +205.2 MN, 0.0301% |

(The gap figures are those of the ring of 720 masses, whose own spacing gives 29 mm at a release. Round 35 Part B has the figure on finer rings, 1 to 2.5 mm. What matters here is that they do not differ between the arrangements.)

- **The gap does not see the arrangement.** The gap error, the stations' pull and every shape of the ring but the mean radius are the same to a few tenths of a millimeter and a few centimeters, whether the casing is held within 31 m or travels 3 km at 0.6 m/s. The plan has the mean radius of each arrangement to 0.1 m.
- **Only (a) changes the ring.** With the LIMs holding, the launch's momentum goes into the cable, and the mean radius at the release is 22 m larger and the cable's tension 87 MN higher than without the push. In (b) and (c) within 10 GW the push changes the mean radius by half a meter.
- **Without the LIMs a launch sends the casing far.** One design launch from a ring at rest moves the casing 3.9 km along the ring, at up to 0.64 m/s, and the reaction lines pull 56 MN, which is 15.7 kN on each line of the 245 kN it is built for. Section 11.6 has 3.9 km for the same case, so the book's figure is confirmed.
- **Holding the travel down with the LIMs is costly.** 1.25 km takes 179 GW, the 1.1 km of Section 11.6's critical brake takes 240 GW driving and 352 GW braking (FORMULA: the 27 MN and 40 MN of the book), and 31 m takes 631 GW. A brake of 10 GW takes 0.24 km off the 3.9 km.

**A day of seven design launches (SIM, 720 masses, log `partA2d_a_day_three_arrangements.txt`; FORMULA U1 for ten days, log `partA1_arithmetic_and_formula.txt`).** This is the day of round 35 Part E: seven launches 3.43 h apart, six spacecraft of 5,000 t standing on the ring and leaving one after another, 48 line stations 40.8 s late with their brake on the mean radius at 70 N s/m^2. The push of every launch and of every braking is on the casing and in the plan.

| | No push | (a) hold | (b) nothing | (c) 10 GW | (c) 50 GW | (c) 179 GW |
|---|---|---|---|---|---|---|
| Casing's travel along the ring over the day (minus is westward) | 0.5 m | -32 to +14 m | -3.23 to +1.50 km | -3.03 to +1.23 km | -2.52 to +1.46 km | -1.33 to +0.47 km |
| Casing's largest speed along the ring | 0 | 0.03 m/s | 0.43 m/s | 0.39 m/s | 0.27 m/s | 0.18 m/s |
| Reaction lines' largest pull | 0 | 0.5 MN | 46.5 MN | 43.6 MN | 36.3 MN | 19.2 MN |
| LIMs on the casing as a whole | 3.7 MN | 71.4 MN | 0.9 MN | 1.9 MN | 6.3 MN | 20.2 MN |
| LIMs drive the cable with up to (all sites added) | 58 GW | 631 GW | 58 GW | 61 GW | 79 GW | 179 GW |
| LIMs brake the cable with up to | 70 GW | 630 GW | 58 GW | 64 GW | 94 GW | 180 GW |
| Energy the LIMs draw, and take out of the cable, in the day | 3,098 and 3,093 TJ | 14,316 and 5,008 TJ | 3,051 and 3,062 TJ | 3,086 and 3,063 TJ | 3,230 and 3,551 TJ | 4,284 and 4,972 TJ |
| Gap error away from the sleds through the first launch | 3.2 mm | 26.1 mm (62 mm near the sleds) | 3.2 mm | 3.2 mm | 3.2 mm | 3.1 mm |
| The same, largest in launches 2 to 7: launch, around the release, after it | 22.8, 31.9, 31.0 mm | 22.4, 33.4, 29.7 mm | 23.4, 31.2, 30.8 mm | 23.3, 31.4, 30.8 mm | 23.0, 31.7, 30.9 mm | 22.6, 31.9, 30.8 mm |
| Line stations' largest pull | 3.25 MN | 3.48 MN | 3.32 MN | 3.32 MN | 3.31 MN | 3.31 MN |
| Mean radius at the seven releases | +29.7 to +31.7 m | +51.9 m at the first, +119.1 m at the seventh | +29.1 to +30.9 m | +29.2 to +32.0 m | +28.8 to +33.9 m | +36.8 to +42.5 m |
| Change of the cable's tension at the releases | +118 to +126 MN | +205 MN rising to +471 MN | +115 to +122 MN | +115 to +126 MN | +114 to +134 MN | +146 to +168 MN |
| Off-center, oval, three waves at the releases | 16 to 23, 7 to 9, 4 to 5 m | the same | the same | the same | the same | the same |
| Mean radius off its plan, largest | 0.43 m | 0.53 m | 0.51 m | 0.52 m | 0.52 m | 0.58 m |

(The gap figures of 20 to 33 mm from the second launch on are this coarse ring's own level at a release with 48 stations, and on top of it an error of the run itself at every release after the first, which Part B item 2 takes apart. Both are the same in every column, so the comparison between the columns stands. The mean radius is counted from the design circle. The six loaded sleds that come onto the ring before the first launch pull it 13 m inside that circle, so the first launch raises it by 43 m, as the single launch does. Each later launch starts 16 minutes after the release before it, with the ring back at its circle but not yet at rest, and raises it by 28 to 33 m.)

- **With the LIMs holding, the ring grows from launch to launch.** Every braked launch leaves 1.5e11 N s in the cable, 0.033 m/s. The mean radius at the release goes up by 10.9 m with each launch in the run, 52 m at the first release and 119 m at the seventh, and the cable's tension with it, +471 MN at the seventh. By formula it is 77 m a day and 778 m after ten days. Section 11.6 has this figure as "0.033 m/s for each braked design launch, 83 m/s in a year". It cannot be left to run: the LIMs would have to take the same momentum out again between launches, and then they are doing what the reaction lines do for nothing.
- **With the LIMs holding, the first launch of the day loses the gap's level.** Through the first launch the gap error away from the sleds is 26 mm, and 62 mm near the standing sleds, where every other column has 3 mm and 10 mm. The LIMs are at their limit of 1.605 N/m on the whole casing for the first twelve minutes, so nothing is left at any place for the hold that the ring's shapes need while six loaded sleds stand on the ring. The single launch of round 35 Part F did not show this because nothing else stood on the ring.
- **Without the hold the swing does not build up, and with a small brake it dies.** In (b) the casing swings on the reaction lines with its own period of 10.6 h for good: on day 10 it still swings over 4.7 km (FORMULA). Launches 3.43 h apart push three times in each swing and mostly cancel, so the swing never grows past what one launch gives. With the brake inside 10 GW the swing dies over the first days: on day 1 the casing travels 3.0 km, and by day 10 it sits 0.84 km west of its place and swings over 0.21 km (FORMULA), the reaction lines pull 13.9 MN, the LIMs' brake works with 0.8 MN and 6 to 7 GW, and it passes 144 TJ a day each way. The cable gains nothing from day to day.
- **A brake of 1 or 3 GW would also do, more slowly (FORMULA).** Started from its mean place, the casing's swing on day 10 is 0.21 km with 10 GW, 0.66 km with 3 GW and 2.4 km with 1 GW.
- **The mean place of 0.84 km is the seven launches' mean push, 12.2 MN, on the reaction lines' 14,400 N/m.** It is there in every arrangement but (a). Section 11.6 has 0.8 km.

**The time between launches matters more than the brake (FORMULA U1 and U7, log `partA2s_launch_spacing_formula.txt`).** The casing on the reaction lines swings with its own period of 10.63 h. The same design launch, with its sled braked, at other even spacings, after the first days:

| Launches apart | (b) nothing | (c) within 10 GW | (c) within 50 GW | (c) within 179 GW |
|---|---|---|---|---|
| 3.43 h (seven a day) | 1.5 km east to 3.2 km west, 0.42 m/s | 0.76 to 0.97 km west, 0.07 m/s | the same | the same |
| 5.31 h (half the period) | 1.4 km east to 3.0 km west, 0.62 m/s | 0.1 km east to 1.3 km west, 0.31 m/s | 0.1 km east to 1.1 km west | 0.1 km east to 0.8 km west |
| 8 h | 5 km each way, 0.97 m/s | 3 km each way, 0.6 m/s | 2 to 2.6 km, 0.47 m/s | 0.5 km east to 1.4 km west, 0.29 m/s |
| 9.6 h | 13 km each way, 2.3 m/s | 9.5 km each way, 1.7 m/s | 6 to 7 km, 1.15 m/s | the same as at 8 h |
| 10.2 h | up to 30 km each way, 5.2 m/s, rising and falling over days | up to 28 km, 4.8 m/s | up to 20 km, 3.4 m/s | the same as at 8 h |
| 10.63 h (the period) | grows 8.8 km a day: 131 km on day 15, 21.6 m/s | grows 8 km a day: 121 km on day 15, 19.9 m/s | grows 5.3 km a day: 79 km on day 15 | the same as at 8 h |
| 11 h | up to 33 km each way, 5.4 m/s | up to 30 km, 5.0 m/s | up to 20 km, 3.2 m/s | the same as at 8 h |
| 12 h (two a day) | 7 to 10 km each way, 1.6 m/s | 5 to 7 km each way, 1.1 m/s | 4.5 km each way, 0.77 m/s | the same as at 8 h |

- **Seven launches a day is a kind case.** Three launches fall in each swing and their pushes mostly cancel. That is why the swing in the day's run is no larger than one launch gives.
- **Heavy launches 10.6 hours apart push in step with the swing, and a brake inside 10 or 50 GW does not stop it growing.** A brake that is held inside a power takes a fixed length off the swing in each period (0.3 km for 10 GW), and one design launch in step adds 3.9 km. It takes 14 MN, which is 124 GW, to stop the growth (FORMULA U7). The reaction lines are built for 245 kN each and pull 15.7 kN at 3.9 km of travel, so they reach their strength at about 60 km of travel. In step that is a week.
- **Two heavy launches a day, 12 hours apart, swing the casing 5 to 7 km each way at 1.1 m/s** with the brake inside 10 GW. Nothing in item 3 minds that, but it is twice what Section 11.6 describes.
- **A brake inside 179 GW holds every spacing in the table to 1.4 km.** So the choice is not between a light brake and the hold. It is a light brake for the days when the launches cancel, and either a rule for the schedule (no run of the heaviest launches at even spacings between about 9.5 and 11.5 hours) or a brake of up to about 180 GW for the days when they do not. Lighter launches push in proportion to their sled's mass and speed, and were not worked out.

**What the LIMs give for the ring's shapes is not small in power (SIM, the same runs and logs `partA3_the_hold_for_the_shapes.txt`, `partA4_a_casing_that_carries.txt`; FORMULA U5).** The brief's arrangements (b) and (c) have the LIMs "give only what the ring's shapes need". The runs put a figure on that for the first time, and it is in the "no push" column above:

- **About 40 GW of driving and 40 GW of braking at the same time, at different places on the ring.** In the single launch with no push at all, the LIMs drive the cable with 22 to 41 GW on one part of the ring and brake it with 20 to 46 GW on another part, through the whole launch. It is 34 GW each way with nothing but the loaded sled standing on the ring before the launch starts. In the day it is 29 GW each way on the average through the 30 hours of the run (3,098 TJ drawn and 3,093 TJ taken out), with 58 GW and 70 GW at most. The two cancel in force and in energy, so the cable gains nothing. But the power has to be carried from the sites that brake to the sites that drive, a quarter of the way around the ring or more.
- **Why (FORMULA U5).** Where the ring's path slopes, the casing's weight of 95 kN/m has a part along the ring. In these models the casing carries no force along its own length, so the LIMs hold that part against the cable, and every newton costs 8,847 W. With the ring 22 m off-center the casing's weight along the ring is 0.3 N/m at most, 4.2 MN one way on one half of the ring and 4.2 MN the other way on the other half, which is 37 GW each way. The runs give 41 to 46 GW near the release.
- **A weaker hold does not make it cheaper (SIM).** The force is set by the slope, not by the hold. With the hold at a tenth of its stiffness the gap is unchanged (2.7, 29.1, 16.1 mm), the largest force at one place falls from 1.605 to 0.62 N/m (2.7 MW at a site in place of 7.1), and the power is the same, 42 GW and 34 GW. The casing's stretches slide 52 m. With the hold at a hundredth the power halves to 23 GW each way, the stretches slide 203 m, the ring's shapes change (17 m off-center in place of 22) and the gap error through the launch rises from 2.7 to 6.3 mm.
- **The reaction lines cannot take it over (SIM).** With every stretch of casing on its own share of the reaction lines' spring and the LIMs' hold at a hundredth, the gap error reaches 45 to 161 mm and the stations pull 82 MN. The reaction lines are 300 times too soft for this.
- **A casing that carries force along itself would take it over, but not with this plan and this law (SIM, a short trial).** With springs between neighboring casing masses (EA of 1e11 N, ASSUMED) the casing carries 1.5 to 2.0 MN along itself in the first 15 minutes and the LIMs' power falls to 12 to 27 GW. The gap error in those 15 minutes is 62 to 140 mm, where the sliding casing has 2.7 mm. The plan and the bearing's law of rounds 33 to 35 are worked out for a casing with no force along itself, and round 32 found that joints which carry move the growth of the long shapes from the oval to the shape of three waves. So this is a question for a later round, not an answer.
- **What it means for the book.** Chapter 9 calls the LIMs "mostly idle" once the ring is up. With the ring's shapes held this way they pass about 30 GW each way around the clock on a day of seven heavy launches, and up to 7.1 MW at single sites near a release. That needs sites that can take power out of the cable as well as put it in, which the repository's LIM model does not have, and a way to carry tens of gigawatts along the ring. For scale, the cold plant draws 156 to 179 GW.

### Item 3. Does anything see the casing moving at up to 0.6 m/s? (SIM, the runs of item 2; FORMULA U1, U4)

**The gap and the plan do not, as long as the push is in the plan. The mass driver sees it only as a known change of the release.**

- **The gap (SIM).** In the single launch and in the day, the gap error, the stations' pull and every shape of the ring but the mean radius are the same whether the casing is held within 31 m or travels 3 km at 0.4 to 0.6 m/s. The differences are a few tenths of a millimeter.
- **The plan (SIM and FORMULA U4).** The casing's speed around the Earth goes from 516.1 m/s to 0.6 m/s more or less. That changes its own outward pull by 1.1 N on each meter, of the 95,000 N/m that the bearing carries, and the mean radius follows by 1.2 to 1.8 m over the swing of 10.6 h. The plan has this, and the ring stays within 0.5 m of the plan's mean radius in every arrangement, the same as with no push. In a steady day with the brake the push moves the mean radius by 0.15 m one way and 0.8 m the other.
- **The LIMs and the bearing (FORMULA).** The cable passes the casing at 8,847 m/s. 0.6 m/s is 0.007% of that.
- **The mass driver (FORMULA).** The motor works between the sled and the casing, so the track does not see the casing's speed. What changes is the release as seen from space. The spacecraft leaves with the casing's own speed added and from where the casing then is:

| | Casing's speed along the ring at a release | Casing's place at a release | Sled's outward pull changes by |
|---|---|---|---|
| First day from rest, or any day with no brake (b) | up to 0.38 m/s either way | 1.4 km east to 2.8 km west | 35 kN of 1,267 MN |
| Steady day with the brake inside 10 GW | 0.001 m/s | 0.79 km west, the same at every release | nothing |

  Both are known hours ahead from the plan, and the motor's cut-off can be set for them. 2.8 km is a tenth of a second at 30 km/s. If they were not allowed for, 0.4 m/s in the release speed would be a small correction for the spacecraft to make later. With the brake in a steady day there is nothing to allow for.
- **The lines to the ground (FORMULA, not run).** Every line stands on the ground and holds the casing 700 km up. When the casing has moved 3 km along the ring a line leans by a quarter of a degree, it is 6 m longer, and 0.4% of its pull points back along the ring. This is how the reaction lines work. It also means the vertical lines add to the reaction lines' spring while they pull: the launch lines of the cargo launch at their full 1,267 MN add 1,800 N/m to the 14,400 N/m. The runs do not have this. It makes the casing's travel a little smaller.

### Item 4. The figures for Table 3.2, and which run they are from

Table 3.2 has the ring "39 m larger in radius, 23 m off-center" and the cable's tension up by "155 MN, 0.023%" at the release of the heaviest launch. Two sets of figures can stand there, and which one is right depends on whether the launch lines of Section 11.6 pull in the heaviest launch.

| | Mean radius | Off-center | Oval | Casing from its design circle | Cable's tension | Run |
|---|---|---|---|---|---|---|
| Table 3.2 today | +39 m | 23 m | | | +155 MN, 0.023% | |
| No launch lines, arrangement (c) within 10 GW, one launch from a ring at rest | +39.6 m | 22.1 m | 7.2 m | 2 m to 57 m outside | +156.5 MN, 0.0229% | SIM, 720 masses, `partA2_one_launch_three_arrangements.txt`, case "(c) the LIMs brake the swing within 10 GW" |
| The same with the launch lines of Section 11.6 pulling (6.1 kg/m, zone 31,522 km) | +0.6 m | 14.2 m | 8.7 m | 32 m inside to 13 m outside | +2.2 MN, 0.0003% | SIM, 720 and 1,440 masses, `partC1_launch_lines_on_the_ring.txt`, case "cargo launch, launch lines in a zone of 31522 km" |

- **Without launch lines the table stands as it is.** The best arrangement of the push changes the mean radius by 0.4 m and the tension by 1.6 MN against the run with no push. 39 m, 22 m (the run has 22.1, not 23), 155 MN and 0.023% are right to the figures shown. With the LIMs holding the casing, arrangement (a), they would be 61 m and 241 MN, 0.035%, at the first launch and more at each launch after it.
- **With the launch lines of Section 11.6 the row describes a different ring.** Paul's ruling 2 has the launch lines tailored to the heaviest launch at 30 m. Then the lines pull down as hard as the sled pulls out, the mean radius and the cable's tension do not change at all, and the ring at the release is off-center by 14 m and oval by 9 m, with the casing between 32 m inside its design circle at the sled and 13 m outside it on the far side. If the book keeps both the launch lines and Table 3.2, the row for the release of the heaviest launch should carry the third line of this table and not the second.
- **In a day of launches (SIM, `partA2d_a_day_three_arrangements.txt`, no launch lines)** the mean radius at the seven releases is +29 to +32 m from the design circle and the tension +115 to +126 MN (0.017 to 0.018%), because the ring starts each launch from 13 m inside its circle (first launch, six loaded sleds standing) or 16 minutes after the release before it.

## Part B. How many stations of vertical anchor lines

The stations here are round 35's holding lines: they brake the swing of the mean radius (70 N s/m^2 on the casing's own rate) and hold the ring's shapes of 1 to 20 waves to the plan, 40.8 s late, as spools on the ground make them. Each station's pull is spread over 185 km of casing, as the sled's push is in the ring model. The day is round 35 Part E's: six spacecraft of 5,000 t standing at even places, design launches from the same place 3.43 hours apart (seven a day), each while the sled before it is still being braked. The push along the ring is in arrangement (c) within 10 GW.

### Item 1. The requirement

**The gap error away from the sleds stays under 10 mm on the ring model through a day of seven design launches with six spacecraft standing.** That is the 15 mm line with 5 mm kept back for what the ring model does not have:

- 0.9 mm at the sled at a planned release, from the fine model of round 35 Part B;
- 2 mm for a launch that starts 0.1 s off the plan's clock (round 35 Part C);
- 2 mm for a sled whose mass is half a percent off the plan (round 35 Part C: 1% adds 4 mm in the launch).

I found no better requirement in the repository or the book. The 15 mm line is Chapter 7's. The 5 mm is my choice. [ASSUMED]

One thing has to be kept apart from the stations when the runs are read. The ring model shows a gap error of its own at every planned release, which comes from the spacing of its masses and is not there in the fine model: 29 mm on the ring of 720 masses, 8.8 mm on 1,440, 3.6 mm on 2,880 and 2.6 mm on 5,760 (round 35 Part B). So a figure "around the release" can only be held against 10 mm on the ring of 2,880 masses or finer.

### Item 2. The least number of stations

**Three launches on the ring of 1,440 masses (SIM, logs `partB1_stations.txt`, `partB56_stations.txt` for 72 stations).** Largest gap error away from the sleds, mm, in each launch up to 10 minutes before its release, around its release, and from then to the next start:

| Stations | Launch 1 | Launch 2 | Launch 3 | Largest pull of a station | Range of a station's pull |
|---|---|---|---|---|---|
| 48 | 1.8, 12.8, 10.8 | 9.2, 20.2, 16.6 | 14.8, 16.9, 18.9 | 3.22 MN | 5.16 MN |
| 48, lines not late | 1.8, 13.5, 10.9 | 9.2, 20.7, 16.3 | 14.0, 16.2, 17.4 | 3.05 MN | 4.89 MN |
| 48, the levitation told what the lines pull | 1.8, 12.6, 10.7 | 9.0, 20.0, 16.4 | 14.7, 17.0, 18.9 | 3.22 MN | 5.16 MN |
| 48, each pull spread over 370 km | 1.4, 7.9, 4.7 | 4.6, 16.5, 12.9 | 11.2, 12.7, 11.7 | 3.22 MN | 5.16 MN |
| 72 | 1.4, 8.1, 5.2 | 5.1, 15.7, 11.6 | 10.2, 12.9, 14.0 | 2.14 MN | 3.44 MN |
| 96 | 1.4, 8.1, 4.5 | 4.3, 15.3, 11.0 | 9.7, 12.5, 12.5 | 1.61 MN | 2.58 MN |
| 192 | 1.4, 8.1, 4.3 | 4.3, 15.3, 11.0 | 9.8, 12.5, 12.5 | 0.81 MN | 1.29 MN |
| 192, the levitation told | 1.4, 8.1, 4.2 | 4.2, 15.3, 10.9 | 9.7, 12.4, 12.6 | 0.81 MN | 1.29 MN |
| 384 | 1.4, 8.1, 4.3 | 4.3, 15.3, 11.0 | 9.8, 12.5, 12.5 | 0.40 MN | 0.65 MN |

- **From 96 stations on, the number of stations no longer matters.** 96, 192 and 384 stations give the same gap error to a tenth of a millimeter in every launch. Each station pulls less in proportion, and all the stations together pull the same: up to 155 MN less than they stand at and 93 MN more.
- **48 stations are too few, and 72 are nearly enough.** 48 leave 4 to 6 mm more than 96 in every part of the day. 72 leave 0.4 to 1.4 mm more.
- **Lines that are not late do not help, and telling the levitation what the lines pull does not help.** Both change the figures by a few tenths of a millimeter.
- **The columns for launches 2 and 3 are too high in every row, by an error of the run itself that is taken apart below.** The first launch is free of it, and it shows the same order: around the release and after it, 48 stations have 12.8 and 10.8 mm, 72 stations 8.1 and 5.2 mm, and 96 or more 8.1 and 4.3 to 4.5 mm. The 8.1 mm is this ring's own spacing at a release (8.8 mm in round 35 Part B).

**The finer ring, 2,880 masses (SIM, log `partB2_stations.txt`; the row for 48 stations is round 35 Part E).**

| Stations | Launch 1 | Launch 2 | Launch 3 | Largest pull of a station |
|---|---|---|---|---|
| 48 (round 35) | 1.6, 10.5, 9.5 | around the release 19.8 | around the release 16.6 | 3.09 MN |
| 96 | 1.3, 5.5, 3.2 | 3.0, 13.8, 10.8 | 9.4, 12.3, 11.4 | 1.57 MN |
| 192 | 1.3, 5.3, 3.0 | 2.9, 13.7, 10.9 | 9.3, 12.3, 11.3 | 0.78 MN |

- **The finer ring says the same.** 96 and 192 stations are alike to 0.2 mm. The first release comes down from 8.1 to 5.5 mm with the finer spacing, as round 35 found. The second and third releases stay at 13.8 and 12.3 mm, where the ring of 1,440 masses has 15.3 and 12.5 mm. So what those two columns hold is not the ring's spacing.

**The later releases' extra gap error is the run's own time step (SIM, logs `partB3_stations.txt`, `partB8_stations.txt`, `partB9_stations.txt`, `partB10_pictures.txt`, `partB13_stations.txt`).** Round 35 Part E found that the level of a day "swings from launch to launch" and could not say why. This is why.

The runs go in steps of 0.08 s. Seven launches a day are 86,400 / 7 = 12,342.857 s apart, so only the first launch of a day starts, and releases, exactly on a step. A day of seven launches with 96 stations on the ring of 1,440 masses, in the order of where each release falls between two steps:

| Launch | Its release falls after a step by | Gap error away from the sleds: up to 10 min before the release | Around the release | From then to the next start |
|---|---|---|---|---|
| 1 | 0 | 1.4 mm | 8.1 mm | 4.5 mm |
| 4 | 0.011 s | 8.6 | 7.8 | 4.0 |
| 7 | 0.023 s | 11.4 | 10.1 | 7.3 |
| 3 | 0.034 s | 9.7 | 13.1 | 12.7 |
| 6 | 0.046 s | 7.3 | 18.2 | 16.8 |
| 2 | 0.057 s | 4.3 | 15.3 | 11.0 |
| 5 | 0.069 s | 4.2 | 10.5 | 7.5 |

- **The error around a release follows where the release falls inside a step.** It is 8 mm on a step, rises to 18 mm in the middle of a step and comes back toward 8 mm at the next step. It does not follow the order of the launches.
- **With the second launch on a step the second release is clean.** Two launches 12,340 s apart (a whole number of steps, 3 s less than a seventh of a day): 9.4 mm around the second release and 5.0 mm after it, where the same run at 12,342.857 s has 15.5 and 11.1 mm.
- **What it is in the ring (SIM, pictures of the gap around the ring at both releases, log `partB10_pictures.txt`).** A local wave that starts at the place of release within a minute and moves west along the casing at several kilometers a second, in shapes of 13 to 50 waves. It is 4 to 7 mm high at the first release and 10 to 14 mm at the second. Around the rest of the ring the gap error is 1 to 2 mm.
- **Everything else was ruled out before this was found.** The extra error is the same with 96, 192 and 384 stations, on the rings of 1,440 and 2,880 masses, with lines that are not late, with the levitation told what the lines pull, with the launch lines taking the mean radius off the stations' hands, with no spacecraft standing on the ring (15.0 mm), and with the two launches 6.86 hours apart (14.0 mm, and that release falls 0.034 s after a step).
- **I take it as an error of the model and not as something the ring does.** Round 35 Part C found that a whole launch 0.1 s off its plan adds 2 mm, so 0.02 to 0.06 s should add about 1 mm, not 2 to 10. I have not found which line of the model makes it. It is in every run of this round and of round 35 Part E that has more than one launch, from the second launch on, and in no run with one launch.

**The level without that error: launches 12,340 s apart, every one on a step (SIM, logs `partB14_stations.txt`, `partB13_stations.txt`, `partB12_stations.txt`, `partB11_stations.txt`).** Largest gap error away from the sleds, mm, in each launch up to 10 minutes before its release, around its release, and from then to the next start:

| Ring | Stations | Launch 1 | Launch 2 | Launch 3 | Largest |
|---|---|---|---|---|---|
| 1,440 masses | 48 | 1.8, 12.8, 10.8 | 9.2, 12.6, 11.3 | 10.0, 11.0, 10.4 | 12.8 mm |
| 1,440 masses | 72 | 1.4, 8.1, 5.2 | 5.2, 8.7, 6.0 | 6.4, 8.3, 4.9 | 8.7 mm |
| 1,440 masses | 96 (two launches) | 1.4, 8.1, 4.4 | 4.5, 9.4, 5.0 | | 9.4 mm |
| 1,440 masses | 96 (the day of seven, below) | 1.4, 8.1, 4.4 | 4.5, 8.8, 5.4 | 5.5, 7.2, 4.4 | 8.8 mm |
| 2,880 masses | 96 | 1.3, 5.5, 3.2 | 3.0, 5.0, 3.5 | 3.6, 3.7, 2.8 | 5.5 mm |

A whole day of seven launches with 96 stations on the ring of 1,440 masses, launches 12,340 s apart (log `partB11_stations.txt`):

| Launch | Up to 10 min before its release | Around its release | From then to the next start | Largest pull of a station |
|---|---|---|---|---|
| 1 | 1.4 mm | 8.1 mm | 4.4 mm | 1.61 MN |
| 2 | 4.5 | 8.8 | 5.4 | 1.60 |
| 3 | 5.5 | 7.2 | 4.4 | 1.60 |
| 4 | 4.5 | 7.1 | 4.3 | 1.60 |
| 5 | 4.4 | 8.0 | 4.7 | 1.60 |
| 6 | 4.8 | 7.6 | 4.2 | 1.60 |
| 7 | 4.3 | 8.8 | 3.9 | 1.56 |

- **The day is level, and nothing builds up.** 7 to 9 mm around every release, 4 to 6 mm through the launches and between them, the same at the seventh launch as at the second. The stations pull the same in every launch.

- **With 96 stations the requirement is met.** On the ring of 2,880 masses the gap error stays at 5.5 mm or less through three launches, and the second and third releases are no worse than the first. On the ring of 1,440 masses it is 7 to 9 mm around every release of the day, which is that ring's own spacing at a release (8.8 mm in round 35 Part B, with one launch).
- **48 stations do not meet it.** They show 11 to 13 mm around every release and 10 to 11 mm between the launches.
- **72 stations meet it on the ring of 1,440 masses, with 8.7 mm.** They are within 1 mm of 96 everywhere. 72 stations were not run on the finer ring, so I give 96 as the number and 72 as likely enough.
- **So the least number is between 48 and 72, and 96 is the number I can stand behind.** More than 96 buys nothing.



### Item 3. For 96 stations

(SIM for the pulls, logs `partB1_stations.txt`, `partB2_stations.txt`, `partB3_stations.txt`; FORMULA U6 for the lines.)

- **Largest change of pull at a station.** A station eases by up to 1.61 MN and pulls up to 0.97 MN more than it stands at, a range of 2.58 MN. It is the same in every launch of the day. All 96 stations do nearly the same at the same time, because most of it is the brake on the swing of the mean radius in the half hour after each release. Around the ring that is a range of 248 MN.
- **How many lines.** Three lines of the trolley size at each station (3 x 0.956 MN = 2.87 MN of swing), 288 lines in all, standing at 1.61 MN, which is 56% of their swing. A line cannot push, so the standing pull has to cover the largest easing.
- **Mass.** 0.94 kg on each meter of ring for the 288 lines (41.6 million kg). The launch lines of Section 11.6 are 6.1 kg/m.
- **Weight on the casing.** The lines' own weight and their standing pull together are 11.6 N on each meter of ring, against the casing's 95,000 N/m.
- **More stations with fewer lines each cost the same or a little more.** 192 stations need 2 lines each (384 lines, 1.25 kg/m) because lines come whole. 72 stations with 4 lines each and 48 stations with 6 lines each are the same 288 lines, and they hold the gap 1 mm and 4 to 6 mm worse.
- **The stations have to be all the way around the ring (SIM, log `partB4_stations.txt`).** With the 24 stations between 315 and 45 degrees taken out, a quarter of the ring around the place of release, the ring's long shapes grow from the first minute, with nothing on the ring yet. The gap error grows by e in about 1,000 s and passes 15 mm after 2.2 hours, before the first launch has started. The run stopped at 1 m. This is what round 33 found for a ring with no lines: the 12 longest shapes grow unless the lines hold them, and a quarter of the ring without lines is enough to let them go. The lines' controller here is round 33's, made for even stations. A controller made for a ring with a stretch of no stations was not tried, and I do not know whether one exists that holds the ring.
- **It makes no difference where the quarter is (SIM, log `partB56_stations.txt`).** With the 24 stations between 135 and 225 degrees taken out, on the far side of the ring from the place of release, the gap error grows at the same rate and passes 15 mm after 2.3 hours.
- **So the stations cannot leave out an ocean a quarter of the ring wide with the controller as it is, and "evenly spaced" matters in that sense.** How wide a stretch can be left out, and how uneven the spacing may be, was not found. Between 72 and 384 even stations the spacing itself does not matter, so stations that are 600 km apart in one place and 120 km apart in another should do as well as even ones. That was not run.

### Item 4. Can the same lines do the stations' work and the launch lines' work

**Yes, by the forces. The launch lines are far more than the stations need, and they are in the right places (SIM, 1,440 masses, log `partB8_stations.txt`; FORMULA U6).**

| Three launches of the day | Stations' largest pull | Range of all stations together | Gap error away from the sleds, launches 1, 2, 3 around the release |
|---|---|---|---|
| 96 stations, no launch lines | 1.61 MN | 248 MN | 8.1, 15.3, 12.5 mm |
| 96 stations, and the book's launch lines pulling in every launch | 0.32 MN | 73 MN | 7.7, 15.3, 12.7 mm |
| The stations' work done at every mass of the ring, 31 km apart, and the book's launch lines | 0.021 MN at each place | 73 MN | 7.7, 15.3, 12.7 mm |

(The gap figures for launches 2 and 3 carry the run's time-step error of item 2, the same in each row.)

- **With the launch lines pulling, the stations have less than a third of the work.** The launch lines keep the mean radius where it is, so there is little swing left to brake.
- **The launch lines can carry that work themselves.** Spread over 1,440 places the stations' work is a range of 0.051 MN at each place, where the launch lines pull 1.24 MN at the release. That is 4% more swing for each launch line: about 6.3 kg/m in place of 6.1, or about 1,950 lines in place of 1,869. The gap is the same as with 96 separate stations.
- **Without that, the 288 station lines are 15% of the launch lines' number and do their heaviest work when the launch lines are easing off**, in the half hour after a release.
- **What the runs do not show.** The launch lines here pull evenly over the zone and follow the sled's pull at once, and the stations' work is laid on top without any limit at "slack" or "full". A line that is already at its full pull in the zone cannot pull more, and one that is slack cannot ease. The 4% is sized so that neither happens, by FORMULA. A run with lines that have those limits was not made.

## Part C. The launch lines at 30 m

The launch lines here are the book's: lines that pull the casing down with the sled's whole outward pull, spread evenly over a zone that is centered on the sled, sized so that the heaviest launch moves the casing 30 m by Section 11.6's formula. The holding lines of Part B are there as well (48 stations, 40.8 s late, brake on the mean radius 70 N s/m^2), and the push along the ring is in arrangement (c) within 10 GW.

### Item 1. The cargo launch at 30 km/s on the ring with the book's lines (SIM, 720 and 1,440 masses, log `partC1_launch_lines_on_the_ring.txt`; FORMULA U3, T6, T7, log `partC0_launch_lines_formula.txt`)

| | No launch lines | The book's lines (6.1 kg/m, zone 31,522 km, 40.2 N/m) | The same on 1,440 masses |
|---|---|---|---|
| Mean radius at the release | +39.3 m | +0.6 m | +0.6 m |
| Off-center, oval, three waves at the release | 22.1, 7.2, 4.3 m | 14.2, 8.7, 4.0 m | 14.2, 8.7, 4.0 m |
| Four, five and six waves at the release | 3.0, 2.3, 1.8 m | 2.8, 2.5, 1.7 m | the same |
| Largest through the launch: off-center, oval, three waves | 31.2, 9.5, 5.3 m | 20.1, 11.6, 5.0 m | the same |
| Casing from its design circle 10 min before the release | 2 m to 68 m outside | 26 m inside to 21 m outside | the same |
| Casing from its design circle at the release | 2 m to 57 m outside | 32 m inside to 13 m outside | the same |
| Change of the cable's tension at the release | +155.6 MN | +2.2 MN | +2.2 MN |
| Gap error away from the sled: launch, around the release, after it | 2.9, 28.6, 19.8 mm | 2.9, 28.5, 14.2 mm | 1.1, 8.2, 4.3 mm |
| Holding stations' largest pull | 3.16 MN | 0.60 MN | 0.27 MN |
| LIMs for the ring's shapes: driving and braking, all sites added | 44 and 34 GW | 36 and 33 GW | 36 and 33 GW |

- **The lines do what Section 11.6 says for the mean radius.** It stays within 1 m of the design circle through the whole launch, and the cable's tension does not change. The ring of 39 m more radius and 155 MN more tension is gone.
- **The long shapes stay.** The ring is still 14 m off-center and 9 m oval at the release. The off-center shape reaches 20 m during the launch, and the oval is larger with the lines than without them (11.6 against 9.5 m), as the formula says it must be for a zone that is seven tenths of the ring.
- **"Within 30 m" is met by the formula and missed by 2 m in the run.** The formula for a sled that has always been going at 30 km/s gives 24.5 m inside the circle at the sled and 8.4 m outside on the far side. The run of the real launch gives 32 m inside and 13 m outside at the release, and 26 m inside and 21 m outside ten minutes before it. The difference is that the long shapes of the real launch are still on their way to the shape of the formula. By the formula, 7% more line would bring 32 m to 30 m: 6.5 kg/m and about 2,000 lines. That run was not made.
- **The gap does not see the launch lines.** It is the same with and without them on both rings, as round 35 Part G found for the Mars launch. Lines that pull evenly do not spoil it and do not help it.
- **The holding stations have little left to do.** Their largest pull falls from 3.2 MN to 0.6 MN on the coarse ring and 0.3 MN on the finer one, because the launch lines take the mean radius off their hands.

**The reels and the lines' own weight (FORMULA T6, T7).**

- **The lines' own weight.** A launch line that is eased still hangs on the casing with its own weight, 1.31 N for each N of its swing. For the book's lines that is 52.6 N on each meter of ring, 2.34 GN around the ring, all the time. It is more than the 40.2 N/m the lines pull at the release. Against the casing's own 95,000 N/m it is 0.06%, and the ring is built with it, so it is a standing load and not a problem.
- **How often a line works.** At 30 km/s the sled laps the ring in 24.7 minutes. A place is inside the zone for 17.5 minutes and outside it for 7.2 minutes. So in the last laps every launch line goes through its whole swing of 0.956 MN once in each lap.
- **The reel's speed is set by how fast the pull rises at the ends of the zone.** A line takes in 11.68 km for its whole swing. If the pull rises over the shortest length a line can follow, 1,224 km of zone, which the sled passes in the 41 s a wave takes along the line, the reel runs at 286 m/s and peaks at 274 MW. If it rises over 3,000 km the reel runs at 117 m/s. If the pull rises over half the zone and falls over the other half (a triangle), 22 m/s and 21 MW.
- **Rounded ends cost nothing at the sled.** With the pull rising over 1,224 km or over 3,000 km at each end, the casing's movement at the sled is the same 24.5 m. The triangle needs twice the pull at its middle (80 N/m) and moves the casing less (17 m inside, 4 m outside), so its lines are twice as heavy where the zone's middle passes, which in the last laps is everywhere.
- **Power.** The reels of all the lines whose pull is changing work with about 14 GW, whatever the length over which the pull rises. Half of them take line in against the pull and half pay it out, so the net is small if the reels give back what they take.
- **At the release.** The spacecraft's share of the sled's pull, 618 of 1,267 MN, goes at one moment. The lines cannot change faster than the 41 s a wave takes along them, and the reels cannot make a step. The release is planned, so the reels can start 41 s early. If the lines' pull then comes off over tens of seconds in place of at once, 20 N/m is out of balance on the ring for that time, which moves the mean radius by 0.1 to 0.2 m (FORMULA). In the runs the zone's pull follows the sled's pull at once.

### Item 2. What a zone of 31,500 km means, and whether the formula holds there (FORMULA U3, log `partC0_launch_lines_formula.txt`)

The book's lines for the cargo launch: pull at the release 1,267.0 MN, D = 1.664e14 N, zone 8 D X / F = 31,522 km for X = 30 m, 40.2 N on each meter of ring, 6.07 kg/m of tapered line at 0.1511 kg for each N, 1,869 lines of the trolley size (0.956 MN each), one every 23.8 km. These are the book's figures.

- **What the zone is at this length.** At 30 km/s the sled laps the ring in 24.7 minutes. A place is inside the zone for 17.5 minutes and outside it for 7.2 minutes, lap after lap. Seven tenths of all the launch lines are pulling at any moment, and each line goes through its whole swing once a lap. It is closer to "every line pulls nearly all the time and rests while the sled is on the far side" than to a zone that travels with the sled.
- **The straight formula does not hold there, and the ring formula gives less movement at the sled and some outward elsewhere.** F Z / (8 D) is for a zone that is short beside the ring. On the ring, each shape answers by its own rule (U3):

| Launch | Zone with the book's lines | Share of the ring | F Z / (8 D) | On the ring: at the sled | On the ring: largest outward | Without lines (mean radius left out) |
|---|---|---|---|---|---|---|
| Transfer to geosynchronous orbit | 1,431 km | 3.2% | 0.30 m | 0.29 m inward | 0.01 m | 7.5 m |
| Transfer to the Moon | 1,943 km | 4.4% | 0.51 m | 0.49 m | 0.01 m | 9.4 m |
| Mars, minimum energy | 2,331 km | 5.2% | 0.69 m | 0.68 m | 0.02 m | 10.6 m |
| Mars, fast transit | 3,159 km | 7.1% | 1.15 m | 1.12 m | 0.04 m | 12.9 m |
| Crewed limit of 3 g | 7,544 km | 17.0% | 4.39 m | 4.27 m | 0.35 m | 20.0 m |
| Cargo, 30 km/s over the casing | 31,522 km | 70.9% | 30.0 m | 24.5 m | 8.4 m | 30.5 m |

- **For the cargo launch the lines' work is mostly the mean radius.** Without lines the ring grows 39 m in mean radius and its shapes reach 30.5 m beside that. With the book's lines the mean radius does not grow, because the lines pull down as hard as the sled pulls out, and the shapes are 24.5 m inward at the sled and 8.4 m outward on the far side. A zone that long takes little out of the long shapes: the off-center shape keeps 12.5 of its 19.4 m, and the oval gets a fifth larger. An even pull around the whole ring (28.5 N/m, 4.3 kg/m) would leave the shapes exactly as they are without lines, 30.5 m.
- **By the formula "within 30 m" is met, with the casing between 24.5 m inside and 8.4 m outside the design circle.** The run of item 1 gives 32 m inside and 13 m outside at the release, because the real launch does not hold one speed long enough for the long shapes to settle.

### Item 3. Table 11.4's last column (FORMULA; one SIM)

| Launch | Pull at release | Line for 1 m | Book's column | F Z / (8 D) | On the ring (U3) |
|---|---|---|---|---|---|
| Transfer to geosynchronous orbit | 57.5 MN | 1.82 kg/m | 0.3 m | 0.30 m | 0.29 m |
| Transfer to the Moon | 78.1 MN | 3.09 kg/m | 0.5 m | 0.51 m | 0.49 m |
| Mars, minimum energy | 93.7 MN | 4.21 kg/m | 0.7 m | 0.69 m | 0.68 m |
| Mars, fast transit | 127.0 MN | 6.97 kg/m | 1.1 m | 1.15 m | 1.12 m |
| Crewed limit of 3 g | 303.2 MN | 26.66 kg/m | 4.4 m | 4.39 m | 4.27 m |
| Cargo, 30 km/s over the casing | 1,267.0 MN | 182.2 kg/m | 30 m | 30.0 m | 24.5 m |

**The column is right by the formula it was made with.** The book session's rule, (line for 1 m) / 6.1, is the straight formula, and the ring formula agrees with it to 3% for every launch but the heaviest, where the ring gives 24.5 m at the sled. The masses and speeds are those of `lsm_simulation.py` (5,000 t on the 5,250 t sled in every row).

**The run for the crewed limit gives about twice the column's figure (SIM, 720 masses, log `partC1_launch_lines_on_the_ring.txt`).** The crewed launch (5,000 t to 15.8 km/s over the casing, 303 MN of pull at the release) was run without launch lines and with the book's lines, which for this launch pull over a zone of 7,544 km:

| Crewed limit | No launch lines | The book's lines, zone 7,544 km | Table 11.4 and the formula |
|---|---|---|---|
| Mean radius at the release | +8.4 m | -0.9 m | 0 |
| Off-center, oval, three waves at the release | 17.5, 3.5, 1.8 m | 2.2, 0.7, 0.6 m | 0.6 m off-center |
| Casing from its design circle at the release | 17 m inside to 24 m outside | 9.1 m inside to 1.2 m outside | 4.4 m (4.3 m on the ring) |
| The same with the mean radius taken out | 25.7 m inside, 15.2 m outside | 8.2 m inside, 2.1 m outside | 4.3 m inside, 0.35 m outside; 20.0 m without lines |
| Casing from its design circle 10 min before the release | 19 m inside to 24 m outside | 6.1 m inside to 1.4 m outside | |
| Gap error away from the sled: launch, around the release, after it | 2.5, 10.0, 8.4 mm | 2.5, 10.0, 6.5 mm | |
| Holding stations' largest pull | 0.97 MN | 0.36 MN | |

- **The rule of U3 holds in the run, shape by shape.** For every shape from two to ten waves, the run's shape with the lines is the run's shape without them times the share that U3 gives: 0.71, 0.63, 0.76, 0.79, 0.74, 0.67, 0.59, 0.49, 0.40 m in the run against 0.62, 0.68, 0.76, 0.79, 0.73, 0.68, 0.59, 0.50, 0.40 m by the rule.
- **What the formula has too small is the ring's movement in a real launch.** Without lines the run gives 25.7 m at the sled where the steady formula gives 20.0 m, and 37.8 m against 30.5 m for the cargo launch. The shapes add up to a quarter more in the run than the formula for a sled at steady speed says. The off-center shape with the lines is 2.2 m where the rule gives 0.8 m: this shape takes more than ten minutes to change, and at the release it still carries what the sled did earlier in the launch.
- **So the last column of Table 11.4 is the formula's figure and is low against the runs: 8 to 9 m in place of 4.4 m for the crewed limit, 32 m in place of 30 m for the cargo launch.** The four lighter launches were not run. Their zones are shorter, where the formula is at its best, but I cannot say from these two runs that their figures are right to better than a factor of two.

### Item 4. How the launch lines have to be spread, and how many attachment places (SIM, logs `partC2_launch_lines_at_single_places.txt`, `partC1_launch_lines_on_the_ring.txt`)

The book's lines are 1,869 lines of the trolley size, which is one line every 23.8 km if they stand singly. The question is how far they can be gathered into stations. The cargo launch was run with the zone's whole pull brought onto the casing at single places and nothing between them. The levitation is told the pull at each place. The plan is still the plan for an even zone.

| The zone's pull comes onto the casing | Places around the ring | Pull at one place at the release | Lines of the trolley size at one place | Gap error away from the sled: launch, around the release, after it |
|---|---|---|---|---|
| at every mass of the ring of 1,440, 31 km apart | 1,440 | 1.24 MN | 1.3 | 1.1, 8.2, 4.3 mm |
| 62 km apart | 720 | 2.48 MN | 2.6 | 1.1, 8.1, 4.3 mm |
| 124 km apart | 360 | 4.97 MN | 5.2 | 9.6, 15.0, 14.9 mm |
| 247 km apart | 180 | 9.93 MN | 10.4 | 125, 166, 196 mm: the gap is lost |
| 463 km apart (ring of 720, pull shared by the masses beside each place) | 96 | 18.6 MN | 19.5 | 207, 237, 235 mm |
| 927 km apart (the same) | 48 | 37.2 MN | 39 | over 1 m, the run stopped |

(The 8 mm around the release in the first two rows is the ring of 1,440 masses' own figure at a release. It is the same with no launch lines at all.)

- **Lines up to 62 km apart act as an even pull.** The gap, the ring's shapes and the stations' pull are the same as with the pull at every mass.
- **At 124 km the gap error is 10 to 15 mm through the whole launch, and at 247 km the gap is lost.** The ring's shapes are still the same to a few centimeters in all of these runs. So the loss belongs to the places where the lines pull and not to the ring as a whole. I have not taken apart how it arises.
- **So the launch lines have to stand singly or in twos, at 720 to 1,869 places.** Two lines at a place is 48 km between places and 935 places. Three at a place is 71 km, which is past what was run clean. Five at a place (119 km) is the 124 km row and takes 10 mm of the 15 mm line.
- **The book's own spacing, 23.8 km, is finer than any ring I can run, and it is on the safe side of the 62 km row.**
- **Not run: the same with the places in the plan.** If the plan had the pull at its real places, the bearing could lean for it ahead of time. That might allow more lines at a place. I do not know whether it does.
- **The launch lines have to be all the way around the ring.** In the last laps of the cargo launch the zone is seven tenths of the ring and goes around it every 24.7 minutes, so every place needs its line. The ocean cannot be left out for this launch. For the crewed limit the zone is 7,544 km and for the Mars launches 2,300 to 3,200 km, and a stretch of ring with no lines would be a stretch where those launches get no help while the sled is over it. That case was not run.

## What is not shown, in order of weight

1. **LIMs that brake.** Every arrangement of Part A, the book's Section 11.6 and the hold for the ring's shapes need LIMs that take power out of the cable. The repository's LIM model has no braking. Every figure for power "given back" takes a braking LIM as the mirror of a driving one. [ASSUMED]
2. **How the 30 to 40 GW that the hold for the ring's shapes passes each way is carried along the ring, and whether a casing that carries force along itself would remove it.** The short trial of a casing with springs along it loses the gap with the present plan and law. A plan and a law for such a casing were not made. The full run was not made.
3. **Which line of the model makes the error at releases that fall between two time steps.** It is found by its pattern and removed by putting every launch on a step (Part B item 2). Every gap figure of rounds 35 and 36 for a launch after the first, in a run with launches 12,342.857 s apart, carries it: round 35 Part E, and Parts A (the day), B1 to B4, B8 and B9 here. The comparisons inside those tables stand, because every row has the same error. The levels do not.
4. **A lines' controller for a ring with a stretch of no stations.** With round 33's controller a missing quarter loses the ring. How wide a gap can be left, and whether another controller can bridge an ocean, was not tried.
5. **72 stations on the finer ring, and the day of seven launches on the finer ring.** 72 stations were run on 1,440 masses only. The day of seven was run on 1,440 masses only, where 7 to 9 mm of its level around the releases is that ring's own spacing. The finer ring has three launches.
6. **Lines with their limits at slack and full doing the stations' work and the launch lines' work together.** The 4% is by FORMULA from runs in which the two pulls are simply added.
7. **The launch lines with their real places in the plan.** Part C item 4 has the plan for an even zone. With the places in the plan more lines might stand at one place.
8. **"Within 30 m" with 7% more launch line.** By formula 6.5 kg/m brings the 32 m of the run to 30 m. Not run.
9. **The four lighter launches of Table 11.4 on the ring.** Only the crewed limit and the cargo launch were run. The crewed run gives twice the table's figure.
10. **The launch lines' pull that comes off over tens of seconds at the release** in place of at once, and reels that follow the zone's ends at a finite speed. FORMULA only (0.1 to 0.2 m of mean radius).
11. **The vertical lines' share of the spring along the ring.** Lines that pull add (their pull) / 700 km to the reaction lines' 14,400 N/m, 1,800 N/m for the launch lines at full pull. Not in the runs.
12. **Uneven schedules and lighter launches in the casing's swing along the ring.** Part A has the design launch at even spacings from 3.43 to 12 hours, by FORMULA only. A real day mixes launches of six sizes at uneven times. What such a day does to the swing was not worked out, and no ring run was made at any spacing but 3.43 h.
13. **A day of more than seven launches, and a second day.** The runs start from a ring at rest. The steady day is by FORMULA U1 only.
14. **The first second at the sled.** The ring model spreads the sled's push over 185 km. Round 35's fine model has the sled itself, and nothing in this round changes it.

## Every assumed figure, and what its sweep showed

Figures taken from the book (the ring's masses, speeds and tension, the reaction lines' 14,400 N/m, the LIMs' 1.605 N/m, the launch lines' 6.1 kg/m and 12.5 GPa, the trolley line's swing of 0.956 MN, the 15 mm line) and the launches of `lsm_simulation.py` are not listed.

| Assumed | Value | Swept | What the sweep showed |
|---|---|---|---|
| A braking LIM is the mirror of a driving one | same force, same power with the other sign | not swept | Every "given back" figure rests on it |
| Arrangement (c): the brake is at its power when the casing moves at | 0.1 m/s | powers of 1, 3, 10, 50, 179 GW and the critical rate | Swing in a steady day 2.4, 0.66, 0.21 km for 1, 3, 10 GW (FORMULA); first launch from rest 3.6, 2.7, 1.25, 1.1 km for 10, 50, 179 GW and the critical rate |
| LIMs' hold of each stretch of casing along the ring (rounds 33 to 35) | 0.1 N/m^2, 69 N s/m^2, inside 1.605 N/m | a tenth, a hundredth, limit of 5 N/m | A tenth: gap unchanged, same power. A hundredth: half the power, gap error 6 mm in the launch, shapes change. The limit is never the matter except in (a) |
| Reaction lines act on | the casing as a whole | each stretch by itself, with the hold at a hundredth | Gap lost (45 to 161 mm) |
| Casing's stiffness along itself | none (sliding joints, round 32) | EA of 1e11 N, first 15 minutes only | LIMs' power falls, gap lost with the present plan |
| Lines' brake on the mean radius | 70 N s/m^2 in the day, 30 in single launches (round 35) | not swept here | Round 35: 50 is the weakest that works with late lines |
| Lines late by | 40.8 s (spools on the ground) | 0 | No change in the gap (Part B) |
| Each station's pull spread over | 185 km, as the sled's push | 370 km | 48 stations then do as well as 96 |
| Number of stations | 48 (round 35) | 72, 96, 192, 384 | 96 and more are alike, 72 within 1 mm, 48 short by 3 to 6 mm |
| Lines' controller | round 33's: the mean radius and shapes of 1 to 20 waves, made for even stations | a quarter of the stations missing, at two places | The ring's long shapes grow and the gap is lost |
| Time between the launches of a day | 86,400 / 7 = 12,342.857 s | 12,340 s (every launch on a time step), 24,685.7 s | 12,342.857 s puts an error of the run into every release after the first |
| Time step of the ring runs | 0.08 s | not swept here (round 34 swept it for one launch) | Releases that fall between two steps show up to 10 mm too much |
| Margin under the 15 mm line | 5 mm | not swept | It is the requirement of Part B |
| Six spacecraft of 5,000 t standing at even places through the day | round 34 | not swept | |
| Launch lines' pull | even over the zone, follows the sled's pull at once | at 1,440, 720, 360, 180, 96, 48 and 24 single places | Part C item 4 |
| Ring model | 720, 1,440 and 2,880 masses, the sled's push spread over 185 km | the three rings | Part A's comparisons are on 720; the level of the gap is taken from 1,440 and 2,880 |

## Book checks (reported, not edited)

1. **Section 11.6, the LIMs at the critical rate.** "With the LIMs damping at the critical rate, the casing goes 1.1 km out after one design launch ... The LIMs push with up to 27 MN of the 71 MN they have, 40 MN with the braking." The travel and the forces are right (FORMULA: 1,091 m, 27.2 and 39.8 MN). What the paragraph does not say is the power: 27 MN between the casing and the cable is 240 GW of driving, and 40 MN is 352 GW of braking, each for tens of minutes. A brake inside 10 GW (1.1 MN) lets the first launch from rest send the casing 3.6 km, and in a steady day of seven launches the casing sits 0.84 km west of its place and swings over 0.2 km (Part A item 2). The paragraph's own closing words, "The swing is real, and it is harmless", argue for the light brake.
2. **Section 11.6, "The LIMs can take the push of the heaviest launches into the cable instead of the ground."** They cannot at the start of the design launch: 83.3 MN is 737 GW and 1.87 N/m, over their 1.605 N/m, so they are at their limit for the first twelve minutes and the casing slides 31 m. At the limit they pass 631 GW of mechanical power, and by the LIM model the sites draw 913 GW. The launch itself asks for 416 GW at most. Through one braked launch 2,764 TJ goes into the cable and 1,350 TJ comes out, six tenths of the launch's own 4,612 TJ again. The 0.033 m/s for each braked design launch and the 83 m/s in a year are right (FORMULA: 0.0326 m/s; SIM: the mean radius at the release grows by 10.9 m with each launch, 119 m at the seventh). "In the quieter periods between heavy launches the LIMs bring the cable back" means passing the same momentum through the LIMs a second time. With seven launches a day there is no quieter period: the mean push of 12.2 MN is 108 GW around the clock. And with the LIMs at their limit on the whole casing, the first launch of a day with six loaded sleds standing loses the gap's level, 26 mm away from the sleds and 62 mm near them (Part A item 2). The sentence about Chapter 19 ("Where the casing should sit under a day's traffic, and how the LIMs and the lines share the work, is for the detailed design") can now be answered: the lines take all of the push, and the LIMs only brake the swing.
3. **Section 11.6, the figures of the spring.** 14,400 N/m, 10.6 hours, 3.0 km and 3.9 km with the sled braked, 0.58 m/s, the mean push of 12.2 MN and 0.8 km: all confirmed (FORMULA 3.88 km and 0.84 km; SIM 2.99 km within the hour after the sled stands, before the swing has reached its farthest). "The mass driver stator moves with the casing, so a sled in flight sees nothing of it" is right, with one thing to add: the spacecraft leaves with the casing's speed along the ring added, up to 0.4 m/s on the first day and nothing in a steady day with the brake (Part A item 3).
4. **Chapter 9, Section on the thermal load after deployment.** "Afterward the LIMs are mostly idle, because station-keeping needs little power." In the ring runs of rounds 32 to 36 the LIMs hold every stretch of casing at its place along the ring, which is what keeps the ring's long shapes from growing. That hold passes about 40 GW of driving and 40 GW of braking at the same time during a heavy launch, 34 GW each way with one loaded sled standing on the ring, and about 30 GW each way around the clock on a day of seven heavy launches (Part A item 2, FORMULA U5). The energy cancels. The power has to be carried along the ring from the sites that brake to the sites that drive. The heat is small: 3 TJ in the reaction plates and 0.1 TJ in the cold windings for each launch, about 10 TJ of compressor work for each launch, which is 0.8 GW on the average, against the cold plant's 156 GW. So "the thermal load is light" stands, and "mostly idle" does not, unless the casing is made to carry force along its own length (not shown to work, Part A).
5. **The LIMs as brakes.** The repository's LIM model (`lim_physics.py`) has no braking and no regeneration. Section 11.6 and every arrangement here need LIMs that take power out of the cable as well as put it in. Nothing in the book or the repository says that a site can give power back to the ring's lines. [UNVERIFIED]
6. **Where 1.605 N/m and 71 MN come from.** They are the thrust at the last step of the deployment of the 165-turn design with 12 MW at a site, where the coil voltage of 100 kV is the limit. A site draws 10.3 MW there. `lim_config.py` as it stands in the repository (208 turns, 8 MW) gives 1.01 N/m. The book's "71 MN they have" is right for the 165-turn design.
7. **Table 14.2, 2.01 MW at a site.** This is the compressor power of the cold plant in a launch window (Chapter 8), not the LIMs' power. The round's brief read it as the LIMs' power. No change to the book.
8. **Table 3.2, the ring at the release of the heaviest launch.** "39 m larger in radius, 23 m off-center" and "155 MN, 0.023%" are right for a ring without launch lines (SIM: 39.6 m, 22.1 m, 156.5 MN, 0.0229% in the best arrangement of the push). With the launch lines of Section 11.6 pulling, the same release has the mean radius within 1 m, the cable's tension unchanged, 14 m off-center and 9 m oval. The table and the Launch Lines subsection should say the same thing about this release (Part A item 4).
9. **Section 11.6, Launch Lines, "The ring grows and shifts by tens of meters while it does."** Right without launch lines. "Together they pull down as hard as the sled pulls outward" then means the ring does not grow. It still shifts: 14 to 20 m off-center in the cargo launch.
10. **Table 11.4, last column.** 0.3, 0.5, 0.7, 1.1, 4.4 and 30 m are the figures of the straight formula F Z / (8 D), and the arithmetic is right. On the ring the same formula's sum of shapes gives 0.29, 0.49, 0.68, 1.12, 4.27 and 24.5 m. The runs of the real launches give more: 8 to 9 m for the crewed limit and 32 m for the cargo launch, with 13 m outward on the far side of the ring as well (Part C items 1 and 3). The column would be safer as "about" figures with the two run values in it, or with a sentence that a real launch moves the ring up to twice the formula's figure.
11. **Launch Lines, "a zone that travels with the sled".** For the heaviest launch the zone is 31,500 km of the 44,473 km. A place is inside it for 17.5 minutes of every 24.7 minute lap, and every launch line goes through its whole swing once a lap (Part C item 2). The wording fits the lighter launches. For the heaviest it would be plainer to say that all the lines pull except those on the far side of the ring from the sled.
12. **Launch Lines, what is not in the book.** The eased launch lines hang 52.6 N on each meter of ring by their own weight, more than the 40 N/m they pull. Their reels run at 22 to 290 m/s, by how fast the pull rises at the ends of the zone, and work with about 14 GW in the last laps. They have to stand singly or in twos, at 720 to 1,869 places all the way around the ring: gathered five at a place (120 km apart) they cost 10 to 15 mm of gap error through the launch, and ten at a place loses the gap (Part C item 4).
13. **Section 11.1, Anchor Points and Ground Stations, "How many stations there are".** "The simulations behind this book were run with 48 stations and with 192 ... with 192 stations, no station changes its pull by more than about 0.8 MN. That is less than the 0.98 MN load that one trolley line is built to carry." Three things (Part B). First, 96 stations do as well as 192 and 384, and 48 are 4 to 6 mm worse, so the sentence "the same pull in all disturbs the gap less when it is shared among more stations" holds up to about 96 stations and not beyond. Second, 0.8 MN is how far a station of 192 eases. It also pulls 0.5 MN more than it stands at, so its range is 1.3 MN, which is more than one trolley line's swing of 0.956 MN: two lines at each of 192 stations, or three at each of 96 (288 lines, 0.94 kg/m). Third, a line cannot push, so the stations stand at a pull (1.6 MN at each of 96) and ease from it.
14. **Section 10.2, Launch After Launch, "How closely the gap is held between launches depends on the number of those stations (Chapter 11)."** True up to about 72 to 96 stations and not beyond: 48 stations leave 10 to 13 mm, 96 leave 3 to 5.5 mm on the finer ring, and 192 or 384 are the same as 96. "Nothing builds up from launch to launch" is confirmed. Round 35 reported 11 to 20 mm around the releases from the second launch on, and a level that swung from launch to launch. Most of that was an error of the runs (releases that fell between two time steps), so no figure from round 35 Part E for launches after the first should go into the book (Part B item 2).
15. **Sections 3.8 and 11.1, stations "around the ring".** They have to be all the way around it. With a quarter of the stations missing the ring's long shapes grow by e in about 1,000 s, which agrees with Section 3.8's "a shift off-center doubles in about 11 minutes", and the gap is lost in about three hours with nothing on the ring. The book does not say that stations may be left out over an ocean, and it should not say so without a controller made for it (Part B item 3).
16. **Section 11.1, "how the stations share their work with the trolley lines ... belong to the detailed design", and the chapter summary's "hold the heaviest launch within 30 m of the ring's circle".** The launch lines of Section 11.6 can do the stations' work themselves with about 4% more line, and the gap is the same (Part B item 4). In the run of the heaviest launch the casing is 32 m inside its circle at the sled and 13 m outside it on the far side, so "within 30 m" needs "about", or 7% more line by formula (Part C item 1).
17. **Section 11.6 and the chapter summary, the swing of 10.6 hours.** The book gives the period and says nothing about launches that come in step with it. Seven heavy launches a day mostly cancel. Heavy launches 10.6 hours apart add up: 3.9 km more with each launch if the LIMs do nothing, 8 km a day against a brake of 10 GW, and it takes 14 MN and 124 GW of LIM brake to stop the growth. Two heavy launches a day, 12 hours apart, swing the casing 5 to 7 km each way against a brake of 10 GW. A brake at Section 11.6's critical rate, held inside 179 GW (20 MN), keeps the casing within 1.4 km at every spacing that was worked out. If the book moves to a light brake, it needs a sentence on the schedule (Part A item 2, FORMULA U7).
18. **Chapter summary of Chapter 11, "the LIMs damp it against the cable, and the casing goes 1.1 km out and comes back".** This is the critical brake of check 1, with its 240 and 352 GW. It follows whatever is ruled for Section 11.6.

## Files

- Report: `docs/round36_push_stations_launch_lines_2026-12.md` (this file).
- Derivations: `docs/round36_derivations_2026-12.md`, U1 to U7.
- Tools: `tools/round36_push.py` (`python tools/round36_push.py <part>`; parts F0, A2, A2d, A2s, A3, A4, B1 to B4, B56, B8 to B14, B10p, C0, C1, C2) and `tools/round36_lim.py` (the LIM model at a site). `tools/round35_plan.py` got one optional argument (`par['hook']` in `ring_case`), with nothing changed when it is not given. No default of an existing tool changed.
- Logs: `runs/round36_logs/`, one text file for each part, named in the section headings above.
