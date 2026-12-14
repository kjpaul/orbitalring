# Round 39: one set of vertical anchor lines every 50 km, and LIMs that brake

Report for Paul, 15 December 2026. Brief: `Vol_III/Claude_Code_instructions_round39_lines_with_actuators_and_LIM_braking_2026-12-14.md` (revised 20:55, with Part C added at 21:12). Tool: `tools/round39_lines.py`. Formulas: `docs/round39_derivations_2026-12.md` (Y1 to Y5). Logs: `runs/round39_logs/`. Builds on round 36. Nothing in `Vol_III` was edited.

## The plain answer

Paul's design holds in the runs, piece by piece. Two figures in the book need a small correction, and one thing turned up in the LIM model that needs a look.

**"The vertical anchor lines stand about every 50 km, all the way around the ring."** One set of lines at 889 places does both jobs, with each line limited to between slack and its full pull. The book's 6.3 kg of line for each meter of ring is enough: through a day of seven design launches no place is ever asked for more than its full pull. The gap error away from the sleds stays at or under 6.4 mm all day, and nothing builds up from launch to launch. Each place needs about two lines of the trolley size.

**Is 50 km needed, enough, or more than enough?** It is needed and it is enough. At 25 km the gap is the same as at 50 km. At 100 km the gap error is 9 to 11 mm through the heaviest launch. At 150 km it is 36 to 66 mm, and that arrangement, lines 150 km apart, is ruled out. What decides it is the launch job: the heaviest launch puts 2 MN on the casing at each place every 50 km, and the casing's bearing cannot take much more than that on one spot. The job of keeping the ring round and centered would need only about a hundred places.

**"The LIMs remove the oscillation by applying an opposing force in either direction."** They do, and the model now has a LIM that brakes. A LIM brakes by running its wave slower than the cable. For the same current it gives the same force the other way and the same heat in its plate, so every "given back" figure of round 36 stands. A site that brakes gives the ring's lines 85% of the power it takes out of the cable.

**"The LIMs take the casing's sliding out, way before 10.6 hours. It does not rely on the schedule."** The second half holds fully. With the LIMs braking at the critical rate the casing goes 1.1 km out and comes back without swinging, so there is nothing for launches to push in step with. Two launches 10.6 hours apart were run on the ring, and the second is the same as the first. The first half holds in part: the casing is nine tenths of the way back after 9.8 hours and 93% back at 10.6 hours. What brings it home is the reaction lines, and the LIMs only stop it overshooting. A stronger brake holds the casing closer and brings it home more slowly.

**"The target for the ring's movement in the heaviest launch is 30 m."** The heaviest launch was run with the launch lines and the LIMs braking at the critical rate. The ring is 13.8 m larger at the release and the cable's tension is up by 54.5 MN (0.008%). The casing is between 19 m inside and 26 m outside its circle. Those are the book session's figures, confirmed. But six minutes before the release the far side of the ring stands 37 m outside its circle. So "about 14 m larger at the release" holds, and "within about 30 m all the way around" should read "within about 40 m".

**The heat of the brake** is small beside what the cryogenic plant already carries, as Section 9.9 says: 84 TJ of compressor work for one launch from a ring at rest, and 1 to 2 GW as a mean over a day of seven, against the plant's 156 to 179 GW.

**Three things that are new.**

1. **The LIM model's thrust at full speed looks too high, for driving as much as for braking.** The model's formula takes the currents in the reaction plate as settled under each LIM. At 8,847 m/s a piece of plate is under a LIM for 34 ms, and by the model's own figures its currents take 0.88 s to settle. When the model's own equation for the plate is stepped in time, the thrust for a given current is 0.60 of the formula's, and only if the sites' waves are in step along the ring. The LIMs' limit would then be 42.8 MN and not 71.4 MN. Paul's brake needs 27 and 40 MN, so it still fits, with 7% to spare. The same factor would apply to most of the deployment. This is a check with a simple model and is marked UNVERIFIED. I did not run the deployment again.
2. **The brake adds to the launch's own power at the same moments.** While the launch pushes, the motor draws up to 416 GW and the LIMs up to 240 GW: 657 GW together. While the sled is braked, the motor gives back up to 416 GW and the LIMs up to 350 GW: 714 GW together that the grid has to take.
3. **In the four lighter launches the ring moves by about 5 m, not by Table 11.4's 0.3 to 1 m.** The column is right for the sled's outward pull. The ring moves more because the loaded sled's weight comes off it at the start, which the lines cannot help with, and because of the LIMs' brake.

**What I need from Paul:** nothing to rule on in the design. The first new point is the one to decide about: whether the LIM's thrust at speed goes to a round of its own before the book's 71 MN and the deployment's thrust are leaned on any further.

## How this round was done

**The ring runs** are round 36's, with the ring model, the bearing's law, the plan and the holding lines' controller of rounds 33 to 35 unchanged (`tools/round35_plan.py`, `tools/round36_push.py`). `tools/round39_lines.py` adds two things through the ring run's hook.

- **One set of lines.** The launch lines' pull and the holding work come onto the casing at the same places and are added there. Each place's lines stand at a small pull, can ease to slack, and can pull to their full pull and no further. What is asked beyond those limits is not given, and neither the plan nor the levitation is told.
- **The heat of a LIM by the sign of its force**, so that a site that brakes is counted with the braking point of Part B.

**The ring** has 1,778 masses, 25.0 km apart, so that 889 places 50.0 km apart are every second mass. Round 36 used 720, 1,440 and 2,880 masses. This ring's own gap error at a planned release, from the spacing of its masses, is about 6 to 7 mm, between the 8.8 mm of 1,440 masses and the 3.6 mm of 2,880.

**The launches** are the design launch of the ring runs, taken from `lsm_simulation.py` as before: 10,250 t on the sled, 83.3 MN up to 4,994 m/s, then 416 GW, the release of the 5,000 t spacecraft at 30 km/s over the casing after 11,395 s, and the empty sled braked to a stand in a further 5,836 s. No profile is assumed. The lighter launches of Part A item 3 are the same sled and spacecraft released at Table 10.1's speeds.

**The day of seven launches** has its launches 12,340 s apart, so that every release falls on a time step of the run. Round 36 found that a release between two steps puts an error of up to 10 mm into the run. **The day of two launches** has them 38,240 s apart, which is 10.62 hours. The casing's own period on the reaction lines is 10.63 hours.

**Six spacecraft of 5,000 t stand on the ring** through both days, as in rounds 35 and 36.

**The lines act at once.** Paul's actuators are at the tops of the lines, so the holding work is not late. In round 36 it was 40.8 s late, as spools on the ground would make it. The launch lines' pull follows the sled at once, as in round 36. The cancelling of waves in a line and at its ground end is settled and was not run.

**The LIMs brake the casing's sliding at the critical rate of Section 11.6**, inside their own limit of 1.605 N/m, unless a row says "inside 179 GW". The LIMs' other work, the hold of each stretch of casing at its place along the ring, is as in rounds 33 to 36. A second set of LIMs is not needed and was not run.

Every figure is marked SIM (a run of the particle ring), FORMULA (worked out, with its derivation in `docs/round39_derivations_2026-12.md`, Y1 to Y5) or ASSUMED.

**A word used throughout.** "The gap" is the gap of the casing's own bearing, between the casing and the cable, 100 mm. "Gap error" is how far that gap is from what the plan has for it. Chapter 7's line is 15 mm. Where a run leaves that line behind, the report names the arrangement of that run and says whether it is being ruled out.

## Part A. One set of vertical anchor lines, about every 50 km, doing both jobs

Logs: `partA1_one_set_of_lines.txt`, `partA2_spacing.txt`, `partA3_lighter_launches.txt`. SIM unless marked, on the ring of 1,778 masses.

### Item 1. The day of seven launches, and two launches 10.6 hours apart

**The plain answer.** One set of lines at 889 places does both jobs, with the lines' limits in the run. The book's 6.3 kg for each meter of ring is enough: no place ever reaches its full pull. The ring is the same at the seventh launch as at the second, and the second launch of a pair 10.6 hours apart is the same as the first. The gap error away from the sleds stays at or under 6.4 mm all day.

**What pushes on what.** Each place has about two lines of the trolley size, 700 km long, from the casing to the ground. An actuator near the top shortens the line to pull the casing down toward the Earth, and lengthens it to ease. A line can only pull. So each place stands at a small pull, and the two jobs are added on top of it:

- **The launch's share.** While a sled is above the orbital velocity it pulls the casing outward. The lines within the zone around the sled pull down with the same force in all, so that the ring is not made larger. In the last laps of the heaviest launch this is 40.2 N on each meter of ring, 2.01 MN at a place.
- **The holding work.** Small changes of pull, a few hundredths of a meganewton at a place, that keep the ring round and centered: they brake the swing of its mean radius and hold its long shapes to the plan.

**The lines** (the same in both days):

| | |
|---|---|
| Places | 889, 50.0 km apart, all the way around the ring |
| Full pull of a place's lines | 2.087 MN, which is 2.2 lines of the trolley size |
| Line mass | 6.3 kg for each meter of ring, as run |
| Standing pull | 0.04 MN, 2% of the full pull |
| Pull at a place through the day | From slack to 2.058 MN |
| Range of one place | 2.06 MN at the most, 2.04 MN as a mean over the places: every place goes through nearly its whole range, because in the last laps the zone passes every place |
| The holding work's part of it | Between 0.045 MN less and 0.035 MN more than the place stands at |
| Places that were asked for more than their full pull | None, at any time |
| Places that were asked to go below slack | All 889, once, by 0.005 MN, for up to 7 minutes, about 20 minutes before the first launch starts, while its loaded sled comes onto the ring. A standing pull of 0.05 MN in place of 0.04 removes it |
| The line that gives everything that was asked | A swing of 2.064 MN at a place, 6.23 kg for each meter of ring |

So the book's "about 6 kg for each meter of ring" and "about two at each place" stand. Round 36 worked out the 4% for the second job by formula from runs in which the two pulls were simply added. With the limits in the run it is 2.6% over the launch's own 2.011 MN: 6.23 kg/m against 6.07.

**The ring at each release of the day of seven** (launches 3.43 hours apart; six spacecraft of 5,000 t stand on the ring at the start and leave one by one):

| Launch | Mean radius from the design circle | Off-center | Oval | Casing at the sled | On the far side | Lowest and highest around the ring | Cable's tension | Gap error away from the sleds: launch, around the release, after | Near the sleds |
|---|---|---|---|---|---|---|---|---|---|
| 1 | +4.6 m | 10.9 m | 9.4 m | 7.3 m outside | 1.2 m outside | 13.0 m inside, 28.3 m outside | +18.0 MN | 1.4, 5.6, 3.9 mm | 2.0, 7.2, 5.3 mm |
| 2 | +2.4 m | 11.7 m | 9.8 m | 5.0 m outside | 0.5 m inside | 16.4 m inside, 26.4 m outside | +9.6 MN | 3.8, 5.8, 4.4 mm | 3.7, 7.2, 4.8 mm |
| 3 | +1.1 m | 11.2 m | 10.0 m | 2.7 m outside | 1.4 m inside | 17.9 m inside, 24.4 m outside | +4.4 MN | 4.5, 5.5, 4.1 mm | 3.7, 7.0, 5.1 mm |
| 4 | +0.8 m | 10.8 m | 9.8 m | 2.4 m outside | 2.3 m inside | 17.3 m inside, 24.0 m outside | +3.2 MN | 4.2, 6.0, 4.5 mm | 3.9, 7.1, 5.3 mm |
| 5 | +0.8 m | 11.3 m | 9.6 m | 2.8 m outside | 2.7 m inside | 17.3 m inside, 24.3 m outside | +3.0 MN | 4.6, 5.2, 3.8 mm | 4.0, 6.7, 5.0 mm |
| 6 | +0.7 m | 11.5 m | 9.5 m | 2.7 m outside | 2.1 m inside | 17.8 m inside, 24.1 m outside | +2.9 MN | 3.9, 6.4, 4.7 mm | 4.0, 6.7, 5.8 mm |
| 7 | +2.7 m | 14.7 m | 8.8 m | 20.6 m inside | 8.3 m outside | 31.0 m inside, 17.5 m outside | +10.6 MN | 5.0, 5.5, 4.1 mm | 4.6, 7.0, 4.2 mm |

"At the sled" and "on the far side" are means over 4 degrees of the ring, five seconds before the release. The pictures are one for each launch, so the largest values between the pictures are not in this table. Through each launch the off-center shape reaches 19 to 25 m and the oval 12 to 14 m.

Reading it:

- **Nothing builds up.** Launches 3 to 6 are alike to a fraction of a meter. The gap error is the same at the seventh launch as at the second.
- **The ring is not 14 m larger in a steady day.** At the releases of launches 3 to 6 the mean radius is within 1.1 m of the design circle. The 14 m of Part C belongs to a launch from a ring at rest. In a steady day of seven the casing sits 0.84 km west of its place and hardly slides, so the LIMs work at 15 MN in place of 27 and 40, and the cable's speed changes far less.
- **At the release of launches 1 to 6 the casing is outside its circle at the launch place**, not inside. The reason is the next launch: its loaded sled is already standing there, with its own planned movement of the ring. At the seventh release nothing stands there, and the picture is that of a single launch: 20.6 m inside at the sled and 31 m at the lowest point just behind it.
- **The casing stays within about 31 m of its circle at every release of the day.** Between the pictures it may be more. Part C has the single launch minute by minute.

**The first launch of the day raises the ring by 18 m.** Before it the six standing spacecraft and the loaded sled hold the mean radius 13.3 m inside the design circle. At the first release it is 4.6 m outside.

**How far the casing is from its planned height.** Two different things are meant by this, and the runs give both.

- **The gap of the casing's bearing against its plan** (the gap error): 6.4 mm at the most away from the sleds and 7.2 mm near them, through the whole day. About 6 mm of that is this ring model's own level at a planned release, which comes from the 25 km between its masses. Round 36's requirement was 10 mm on the ring model.
- **The casing's own height against the plan's height for it**: 40 to 61 mm away from the sleds. The casing and the cable move together by that much, so it does not show in the gap. In a picture of the heaviest launch nearly all of it is in the off-center shape (19 of 20 mm), which is one wave as long as the whole ring. The sled's own bearing follows a wave that long without effort (round 40, Part D).

**Two launches 10.62 hours apart** (the casing's own period on the reaction lines is 10.63 hours):

| Launch | Mean radius from the design circle | Off-center | Oval | Casing at the sled | On the far side | Lowest and highest | Cable's tension | Gap error away from the sleds | Casing's travel along the ring | LIMs drive, brake |
|---|---|---|---|---|---|---|---|---|---|---|
| 1 | +6.5 m | 14.0 m | 8.5 m | 16.0 m inside | 11.3 m outside | 26.3 m inside, 21.0 m outside | +25.7 MN | 1.4, 5.4, 3.5 mm | 1,089 m west | 240 GW, 352 GW |
| 2 | +6.2 m | 13.4 m | 8.3 m | 15.8 m inside | 11.0 m outside | 25.9 m inside, 19.6 m outside | +24.4 MN | 1.9, 6.2, 3.7 mm | 1,072 m west | 251 GW, 350 GW |

- **The second launch is the same as the first.** The casing goes 1.07 to 1.09 km west each time and is back before the next launch. Nothing adds up at the spacing where round 36's light brake let the swing grow by 8 km a day. This is Paul's statement, shown in a ring run.
- **The mean radius is 6.5 m outside the design circle at each release**, with five spacecraft still standing. They hold the ring 12 to 13 m inside before each launch, so each launch raises it by about 19 m: 14 m from the LIMs' brake and the rest from the sled's own weight coming off the ring.

**The LIMs through the day of seven:** they drive the cable with up to 240 GW in the first launch, from a ring at rest. From the second launch on it is 84 to 99 GW of driving and 134 to 157 GW of braking at the most. Over the 27 hours of the run they draw 4,370 TJ and take 4,790 TJ out of the cable. That counts both of their jobs, the brake on the casing's sliding and the hold of each stretch at its place (Part B item 3).

### Item 2. What spacing is needed, and what decides it

**The plain answer.** About 50 km is needed, and it is enough. Closer than 50 km buys nothing. 100 km is not enough, and at 150 km the gap of the casing's bearing leaves Chapter 7's 15 mm line. What decides the spacing is the launch job, not the holding job.

The cargo launch at 30 km/s, with one set of lines doing both jobs and the same 6.3 kg of line for each meter of ring, at four spacings. LIMs at the critical rate, no spacecraft standing. The gap error is away from the sled, with the figure near the sled in brackets.

| Places | Apart | Full pull of a place | Gap error in the launch, up to 10 minutes before the release | Around the release | After it | Largest pull at a place |
|---|---|---|---|---|---|---|
| 1,778 | 25 km | 1.04 MN | 0.5 mm (2.0) | 5.8 mm (7.2) | 3.1 mm (2.8) | 1.03 MN |
| 889 | 50 km | 2.09 MN | 0.5 mm (2.0) | 5.9 mm (7.2) | 3.2 mm (3.0) | 2.06 MN |
| 445 | 100 km | 4.17 MN | 9.2 mm (7.8) | 11.2 mm (9.3) | 11.3 mm (9.6) | 4.12 MN |
| 296 | 150 km | 6.27 MN | 36 mm (26) | 66 mm (43) | 52 mm (44) | 6.27 MN, two places at their full pull |

- **25 km and 50 km are the same** to a tenth of a millimeter. The 6 mm around the release is this ring model's own level at a release.
- **At 100 km the gap error is 9 to 11 mm through the whole launch.** That is inside Chapter 7's 15 mm line, and it is over the 10 mm that round 36 took as the requirement on the ring model.
- **At 150 km the gap error is 36 to 66 mm.** The arrangement that does this is one set of lines 150 km apart, each place pulling up to 6.3 MN on one spot of the casing. It is the one being ruled out. Two of its places also reach their full pull and fall 0.9 MN short.

**What decides it.** The launch job puts a pull of 2 MN on the casing at each place every 50 km, and 4 MN every 100 km. The casing's bearing has to carry each of those pulls from the spot where the line is fixed into the cable, and the larger the pull on one spot, the more the gap moves there. Round 36 found the same with the launch lines alone: no change up to 62 km, 10 to 15 mm at 124 km, and the gap far outside its line at 247 km.

The holding job does not decide it. Round 36 found that 72 to 96 places, 460 to 620 km apart, are enough to keep the ring round and centered, and that more gain nothing. Here the holding work is a few hundredths of a meganewton at a place.

So the book can say that the lines stand about every 50 km because the heaviest launch needs its pull spread that finely, and that the spacing could be stretched to about 60 km and no further. That is the need. The 889 is only the count that 50 km gives.

Not run: any spacing between 50 and 100 km with one set of lines, and a plan that knows the places. Round 36 raised the second, and it is still open.

### Item 3. Table 11.4's four lighter launches on the ring

**The plain answer.** In all four lighter launches the casing is within about 5 m of its design circle at the release, not within the 0.3 to 1.0 m of Table 11.4's last column. The column is right for what it counts, the sled's outward pull. What moves the ring in a light launch is something else: the weight of the loaded sled coming off the ring as it starts, and the LIMs' brake.

Each launch is the 5,000 t spacecraft on the 10 km sled, from a ring at rest, with the one set of lines at 889 places and the LIMs at the critical rate.

| Launch | Release in space | Launch time | Outward pull at the release | Zone of lines that pull | Mean radius at the release | Off-center, oval | Casing from its design circle, lowest to highest | Table 11.4's column | The steady formula on the ring | Gap error away from the sled: launch, around the release, after |
|---|---|---|---|---|---|---|---|---|---|---|
| Transfer to geosynchronous orbit | 9.8 km/s | 22.8 min | 57.5 MN | 1,431 km, 29 places | +1.5 m | 4.7, 2.2 m | 5.1 m inside to 5.3 m outside | About 0.3 m | 0.29 m | 0.5, 6.3, 5.2 mm |
| Transfer to the Moon | 10.5 km/s | 25.6 min | 78.1 MN | 1,943 km, 39 places | +2.2 m | 3.0, 1.6 m | 2.7 m inside to 4.6 m outside | About 0.5 m | 0.49 m | 0.5, 4.3, 4.2 mm |
| Mars, minimum energy | 11.0 km/s | 27.7 min | 93.7 MN | 2,331 km, 47 places | +2.6 m | 1.8, 1.0 m | 0.8 m inside to 4.5 m outside | About 0.7 m | 0.67 m | 0.5, 3.1, 2.8 mm |
| Mars, fast transit | 12.0 km/s | 32.2 min | 127.0 MN | 3,159 km, 63 places | +3.1 m | 0.4, 0.4 m | 1.2 m to 4.3 m outside | About 1 m | 1.12 m | 0.5, 3.9, 3.4 mm |

Three things move the ring, and the column has only the third.

- **The loaded sled's weight.** Before the launch the sled and its spacecraft, 10,250 t, stand at one place and press on the ring with 81 MN. That holds the ring 3.4 m inside its design circle and 11 m off-center. The sled passes the orbital velocity 15 minutes into the launch, and from then on it presses on nothing. The lines cannot help with this part, because a line can only pull down. The ring's off-center shape takes longer than the launch to come back, so at the release 0.4 to 4.7 m of it is left. The shortest launch has the most left.
- **The LIMs' brake.** In a launch from a ring at rest the LIMs drive the cable with 215 to 236 GW for a while, and the ring is 1.5 to 3.1 m larger at the release for it.
- **The sled's outward pull.** This is what the launch lines are for, and with them it moves the ring by 0.3 to 1.1 m, as the column says.

The pull at the release, 57 to 127 MN, is no larger than the weight of the parked sled. So for these launches the launch lines matter less than where the sled stood before it started.

The gap is not troubled by any of this: 3 to 6 mm around the release, which is the ring model's own level.

Round 36 ran the crewed limit and found 8 to 9 m where the column has 4.4 m. Table 11.4's note says a real launch "can therefore move the ring up to twice as far as the figure shown". For the four lighter launches it is 4 to 17 times the figure. The note would be truer if it said that the column is the part that comes from the sled's outward pull, and that the ring also moves by a few meters as the loaded sled's weight comes off it.

Not run: these launches without launch lines, and in the middle of a day with other sleds on the ring.

## Part B. LIMs that brake, and the casing's sliding along the ring

Logs: `partB1_braking_lim.txt`, `partB2_sliding_with_braking_lims.txt`, `partB3_power_for_the_shapes.txt`. Part B is FORMULA (Y1 to Y4) except where a ring run is named.

### Item 1. The braking LIM, and the check of the mirror

**The plain answer.** The mirror holds. A LIM that brakes is a LIM that drives with its wave set slower than the cable, and for the same current it gives the same force the other way and the same heat in its plate. The model now has it. One thing turned up in the check that is not about braking: by the model's own equation for the plate, stepped in time at 8,847 m/s, a LIM gives only six tenths of the thrust that the model's formula says, whether it drives or brakes. That needs looking at before anything is built on the LIMs' 71 MN.

**What pushes on what.** A LIM is on the casing, beside the cable. Its windings make a magnetic wave that travels along the cable. The wave drives currents in the reaction plate on the cable, and those currents are pushed by the wave. If the wave runs faster than the cable, it drags the cable forward along its travel, and the casing is pushed back the other way with the same force. If the wave runs slower than the cable, it holds the cable back, and the casing is pulled forward along the cable's travel. Either way the force is along the ring only, as Paul says.

**The braking point by the model** (`lim_physics.py` now has `calc_wave_speed`, `calc_braking_thrust` and `calc_braking_power`; FORMULA Y2). The LIM is the deployment's: 165 turns, a pole pitch of 100 m, 300 m of LIM at a site every 500 m, one on each side of the cable.

| Thrust at a site | | Slip | Supply frequency | Coil current | Coil voltage | Heat in the plate | Heat in the cold windings | Mechanical power | At the site, with its cold plant |
|---|---|---|---|---|---|---|---|---|---|
| 227 N | drives | 35.8 m/s | 44.41 Hz | 55.7 A | 53.2 kV | 8.1 kW | 0.54 kW | 2.01 MW | draws 3.79 MW |
| | brakes | 35.8 m/s | 44.06 Hz | 55.7 A | 52.8 kV | 8.1 kW | 0.53 kW | 2.01 MW | gives 0.28 MW |
| 500 N | drives | 36.3 m/s | 44.42 Hz | 82.7 A | 78.9 kV | 18.1 kW | 2.42 kW | 4.42 MW | draws 6.81 MW |
| | brakes | 36.3 m/s | 44.05 Hz | 82.7 A | 78.3 kV | 18.1 kW | 2.40 kW | 4.42 MW | gives 2.16 MW |
| 803 N | drives | 36.7 m/s | 44.42 Hz | 104.8 A | 100.0 kV | 29.5 kW | 5.78 kW | 7.10 MW | draws 10.27 MW |
| | brakes | 36.7 m/s | 44.05 Hz | 104.8 A | 99.2 kV | 29.5 kW | 5.73 kW | 7.10 MW | gives 4.13 MW |

- **Same force for the same current, same heat in the plate.** The plate only knows how fast the wave passes it.
- **The supply frequency is 0.8% lower when braking**, because the wave is slower by twice the slip. The coil voltage and the windings' loss are lower by the same share.
- **The limit is the coil's 100 kV in both directions.** It allows 802 N at a site driving and 816 N braking, which is 71.4 and 72.6 MN around the ring.
- **Of the mechanical power a braking site takes out of the cable, 85% reaches the ring's lines.** The plate takes 0.4% and the windings under 0.1%. The rest is the model's two blanket efficiency factors, 0.95 and 0.90, which are round figures in `lim_config.py` and are not derived there.
- **A site's cold plant draws about 1.5 MW whether the site works or not**, so a site that brakes lightly still draws on balance. At 50 N it draws 1.0 MW.

These figures are the same as round 36's mirror to every digit shown. So every "given back" figure of round 36 stands as far as the model goes.

**The check at 8,847 m/s.** The model's thrust formula takes the currents in the plate as settled under each LIM. At the full speed a piece of plate is under a LIM for 34 ms and between two LIMs for 23 ms. By the model's own figures a loop of current in the plate takes 0.88 s to settle. Round 36 flagged this and could not test it.

I stepped the model's own loop equation in time as the plate passes site after site (FORMULA Y3). For the same current in the windings:

| | Thrust of a site, against the model's formula | Heat in the plate, against thrust times slip |
|---|---|---|
| Drives, the sites' waves in step along the ring | 0.600 | 1.84 |
| Brakes, in step | 0.604 | 1.83 |
| Drives or brakes, the sites not in step | Under 0.06, either sign | The same heat as in step, with no thrust for it |

- **The mirror holds here too.** Driving and braking differ in size by 0.67%. The braking force is the larger one, because the two ends of a site drag on the plate a little whichever way the wave runs.
- **The steady formula does not hold at this speed.** With the sites in step, the thrust for a given current is 0.60 of the model's, and the plate's heat is 1.84 times what the model counts.
- **The sites have to be in step.** If each site's wave has a phase of its own, there is no thrust to speak of.

The reason is simple. A loop of the plate cannot follow a wave that comes and goes 18 times a second. It answers the mean of what it sees, which is the wave at three fifths of its size, and it is pushed only while it is under a LIM, three fifths of the time. It also carries a current that shields it from the coming and going, and that current is heat without thrust.

Against the cable's speed past the casing, with the sites in step:

| Speed | Time under a LIM | Thrust against the model's formula | Plate heat against thrust times slip |
|---|---|---|---|
| 10 m/s | 30 s | 0.85 | 1.00 |
| 30 m/s | 10 s | 0.83 | 1.01 |
| 100 m/s | 3 s | 0.62 | 1.30 |
| 300 m/s | 1 s | 0.44 | 2.45 |
| 1,000 m/s | 0.3 s | 0.58 | 1.90 |
| 3,000 m/s | 0.1 s | 0.59 | 1.86 |
| 8,847 m/s | 34 ms | 0.60 | 1.84 |

At low speed the thrust is 0.83 to 0.85 of the model's, because the two ends of a LIM count for less than its middle and the model counts three full loops. From 100 m/s up it is about 0.6, with a dip to 0.44 near 300 m/s, where the time under a LIM is about the loop's own time.

**What it would mean, if it is right.**

- At the coil's 100 kV the current is the same, so the LIMs' largest force would be 481 N at a site, 0.96 N/m, 42.8 MN around the ring and 379 GW, in place of 1.605 N/m, 71.4 MN and 631 GW.
- Section 11.6's brake at the critical rate needs 27 MN and 40 MN. Those are 63% and 93% of 42.8 MN. So Paul's brake still fits, with little to spare in the braking of the sled.
- It reaches back into the deployment. The cable's speed past the casing is above 100 m/s for nearly all of the deployment, so the deployment's thrust for a given current would be about six tenths of what Chapter 9's run has. I have not run the deployment again.

This is marked UNVERIFIED. It is a check with the model's own lumped loop, one loop for each pole pitch with no coupling between loops. It is not a field calculation of the plate. But nothing else in the repository tests the thrust at speed, and the steady formula's own condition, that the currents have settled, is not met by a factor of 26.

### Item 2. The casing's sliding with the brake

**The plain answer.** Paul's two statements hold, with one figure to keep in mind. The schedule does not matter: with the LIMs braking at the critical rate the casing never swings, so launches cannot push in step with anything. The sliding is not gone long before 10.6 hours, though. It is nine tenths gone after 9.8 hours and 93% gone at 10.6 hours. What brings the casing back is the reaction lines, and they take their time. The LIMs only keep it from overshooting.

**What pushes on what.** The motor is on the casing and pushes the sled eastward, so the casing is pushed westward while the sled speeds up. When the sled is braked the casing is pushed eastward. The reaction lines lean as the casing moves and pull it back toward its place, with 14,400 N for each meter. The LIMs push between the casing and the cable, against whichever way the casing is sliding. While the casing slides westward the LIMs push it eastward and push the cable westward, along its travel: they drive the cable and draw power. While the casing slides back they brake the cable and give power to the ring's lines.

**One design launch with the braking of its sled, from a ring at rest** (FORMULA Y1, followed for 48 hours):

| | Farthest travel | Reached after | Back within 10% of it | Back within 1% | Still out at 10.6 h | LIMs' force while the launch pushes | While the sled is braked | LIMs drive with up to | Brake with up to | Energy drawn | Energy given | Fastest sliding |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| LIMs at the critical rate (Section 11.6) | 1,091 m | 3.3 h | 9.8 h | 15.0 h | 79 m | 27.2 MN | 39.8 MN | 240 GW | 352 GW | 1,970 TJ | 1,970 TJ | 0.23 m/s |
| The same held inside 179 GW | 1,255 m | 3.2 h | 11.8 h | 16.6 h | 209 m | 20.2 MN | 20.2 MN | 179 GW | 179 GW | 2,400 TJ | 1,886 TJ | 0.28 m/s |
| At twice the critical rate | 663 m | 3.3 h | 7.2 h | 21.5 h | 38 m | 39.1 MN | 49.4 MN | 346 GW | 437 GW | 2,056 TJ | 2,056 TJ | 0.14 m/s |
| At half the critical rate | 1,619 m | 3.3 h | 10.8 h | 21.2 h | 191 m | 17.8 MN | 29.3 MN | 157 GW | 260 GW | 1,978 TJ | 1,978 TJ | 0.34 m/s |
| Inside 10 GW (round 36's light brake) | 3,643 m | 8.2 h | 48 h | Not in 48 h | 651 m | 1.1 MN | 1.1 MN | 10 GW | 10 GW | 837 TJ | 781 TJ | 0.61 m/s |
| The LIMs do nothing | 3,876 m | 8.3 h | Never | Never | 756 m | 0 | 0 | 0 | 0 | 0 | 0 | 0.64 m/s |

- **Section 11.6's figures are confirmed again:** 1.1 km out, farthest 3.3 hours after the launch begins, back within 1% after 15 hours, 27 and 40 MN, 240 and 352 GW.
- **The critical rate is the fastest way back.** A stronger brake holds the casing closer, 663 m at twice the rate, but it then creeps home more slowly, 21.5 hours to 1%. A weaker one lets it go further.
- **The brake at the critical rate fits inside the lower LIM limit of item 1** (42.8 MN): the row with that limit is the same as the first row.
- **Inside 179 GW the cable keeps a little.** The brake is at its limit for longer while the launch pushes than while the casing comes back, and each launch leaves the cable 0.013 m/s faster. At the critical rate with no limit on the power it leaves nothing.
- **The reaction lines pull 15.7 MN at the most**, 4.4 kN on each line of the 245 kN it is built for, as Section 11.6 says.

**The power of the launch and of the LIMs together.** Plus is drawn from the ring's lines, minus is given to them.

| | The motor | The LIMs | Together |
|---|---|---|---|
| While the launch pushes | 0 to 416 GW drawn | 0 to 240 GW drawn | Up to 657 GW drawn, 0.7 hours into the launch |
| While the sled is braked | 15 to 416 GW given | 35 GW drawn to 350 GW given | 365 to 714 GW given, largest just before the sled stands |

So the brake at the critical rate raises the launch's peak draw from 416 to 657 GW, and the peak that the grid has to take back from 416 to 714 GW. Section 10.1 says the grid has to take the returned power of the sled. The LIMs' 350 GW comes on top of it at the same time.

**Seven launches a day, and two launches 10.6 hours apart** (FORMULA Y1, the last day of ten and of fifteen):

| | Seven a day: where the casing sits | It moves over | LIMs drive, brake | Energy through the LIMs in a day | Two launches 10.62 h apart: where it sits | It moves over | LIMs drive, brake | Energy through the LIMs in a day |
|---|---|---|---|---|---|---|---|---|
| LIMs at the critical rate | 844 m west | 152 m | 95, 130 GW | 3,650 TJ | 223 m west | 1,254 m | 251, 350 GW | 7,910 TJ |
| The same inside 179 GW | 844 m west | 152 m | 95, 130 GW | 3,650 TJ | 132 m west | 1,924 m | 179, 179 GW | 8,780 TJ |
| Inside 10 GW | 844 m west | 211 m | 7, 6 GW | 290 TJ | Grows without limit: 241 km of swing on day 15 | | 10, 10 GW | |
| The LIMs do nothing | 1,045 m west | 4,740 m | 0 | 0 | Grows without limit: 262 km of swing on day 15 | | 0 | |

**The casing's farthest travel from its place, for design launches at other even spacings** (the tenth day):

| Launches apart | 3.43 h | 5.31 h | 8 h | 10.63 h | 12 h | 24 h |
|---|---|---|---|---|---|---|
| LIMs at the critical rate | 945 m | 1,007 m | 1,029 m | 1,072 m | 1,081 m | 1,091 m |
| The same inside 179 GW | 945 m | 889 m | 1,406 m | 1,368 m | 1,317 m | 1,255 m |

- **The schedule does not matter.** With the brake at the critical rate the casing stays within 1.1 km of its place at every spacing, the 10.6 hours of the spring included. Inside 179 GW it stays within 1.4 km. This is Paul's statement, and round 36 found the same for 179 GW.
- **Round 36's warning belongs to the light brake only.** Inside 10 GW, launches 10.6 hours apart push in step and the swing grows. With the brake Paul has ruled for, it does not.
- **Seven launches a day cost little.** The casing sits 0.84 km west of its place, moves over 150 m, and the LIMs work at 95 and 130 GW at the most.
- **Two heavy launches 10.6 hours apart cost the full brake twice a day**: 251 and 350 GW, and 7,900 TJ through the LIMs in the day.

### Item 3. The power the LIMs pass each way to hold each stretch of casing at its place

**The plain answer.** With real braking LIMs the 30 to 40 GW each way is still there. It no longer cancels at the ring's lines, because a site that brakes gives back less than a site that drives draws. Carrying it along the ring is easy for the lines the ring already has.

**What the runs pass** (SIM; all sites added; both of the LIMs' jobs together):

| Run | LIMs drive the cable with up to | Brake it with up to | Energy drawn | Energy taken out of the cable | As a mean |
|---|---|---|---|---|---|
| The day of seven launches, 27 hours | 240 GW (the first launch); 84 to 99 GW after | 327 GW; 134 to 157 GW after | 4,370 TJ | 4,790 TJ | 45 GW and 49 GW |
| Two launches 10.62 hours apart, 17 hours | 251 GW | 352 GW | 4,010 TJ | 4,210 TJ | 65 GW and 69 GW |

Of this, the brake on the casing's sliding is 3,650 TJ a day both ways together in a steady day of seven, by formula, and 7,910 TJ a day for two launches 10.6 hours apart. The rest is the hold of every stretch of casing at its place. Round 36 measured that part alone, in the same day with no push along the ring: 29 GW each way as a mean, 58 and 70 GW at the most. It comes from the casing's weight on a ring that stands tens of meters off-center.

**With real braking LIMs** (FORMULA Y4, with the braking point of item 1). A site that brakes gives the ring's lines 85% of the mechanical power it takes out of the cable. A site that drives draws 117% of what it puts in.

| At the cable, each way | Sites that drive draw | Sites that brake give | Lost on the way through |
|---|---|---|---|
| 30 GW | 35.2 GW | 25.5 GW | 9.7 GW |
| 40 GW | 47.0 GW | 34.1 GW | 12.9 GW |

So "the energy cancels around the ring" is true at the cable and not at the lines. Passing 30 to 40 GW each way costs 10 to 13 GW for as long as it lasts. Nearly all of that loss is the model's two blanket efficiency factors, 0.95 for the LIM and 0.90 for the inverter, taken both ways. They are round figures in `lim_config.py` and are not derived there, so the 10 to 13 GW is only as good as they are. The plate's heat is 0.4% and the windings' loss under 0.1%.

**How the power gets from the sites that brake to the sites that drive.** The ring stands off-center, so the casing is slightly downhill one way on half of the ring and the other way on the other half. The sites that brake are on one half and the sites that drive on the other, a quarter to half of the ring apart. The power goes through the ring's own HVDC lines.

Table 8.1 sizes those lines to carry 257 GW over a quarter of the ring with a loss of 5%. The loss goes with the square of the flow.

| Flow over a quarter of the ring | Loss if the lines carry nothing else | Loss it adds on top of a full 257 GW the same way |
|---|---|---|
| 30 GW | 0.6%, 0.18 GW | 3.2 GW |
| 40 GW | 0.8%, 0.31 GW | 4.3 GW |

So the lines the ring already has carry it, at a cost of a few tenths of a gigawatt when they are otherwise lightly loaded, which is the case after the deployment.

**The brake on the casing as a whole is different.** Every site does the same thing at the same moment, so that power does not travel along the ring at all. While the launch pushes, each site draws from the ring's lines beside the motor's own supply. While the sled is braked, each site gives to them beside the sled's own braking power (item 2 has the two together: 657 GW drawn and 714 GW given at the peaks).

## Part C. The heaviest launch with the launch lines and the LIMs braking at the critical rate

Log: `partC1_heaviest_launch_with_lines_and_brake.txt`. SIM unless marked. One cargo launch at 30 km/s from a ring at rest, no spacecraft standing, followed until an hour after the sled stands.

**The plain answer.** "About 14 m larger in radius at the release" holds: the run gives 13.8 m. The cable's tension is up by 54.5 MN, 0.008%, as the book session worked out. "Within about 30 m of its circle all the way around" does not quite hold. At the release the casing is between 19 m inside and 26 m outside its circle. But in the ten minutes before the release the far side of the ring stands up to 37 m outside. The figure for the book is "within about 40 m", or "between about 20 m inside and 37 m outside".

**What pushes on what.** The sled pulls the casing outward where it is. The launch lines pull the casing down toward the Earth, over a zone of 31,500 km centered on the sled, with the same force in all as the sled's pull. So the sled's pull no longer makes the ring larger. Separately, the motor pushes the casing westward along the ring, the casing starts to slide, and the LIMs push it eastward against that slide. The equal force the other way is on the cable, westward, which is along its travel. The cable runs a little faster while that lasts, and a faster cable makes a slightly larger ring. That is where the 14 m comes from.

### Item 1. The ring at the release and at its largest

| | One set at 889 places, LIMs at the critical rate | The same, LIMs inside 179 GW | Round 36's arrangement, LIMs at the critical rate | Round 36's arrangement, inside 179 GW | Round 36's arrangement, inside 10 GW | The book session's arithmetic |
|---|---|---|---|---|---|---|
| Ring model | 1,778 masses | 1,778 masses | 720 masses | 720 masses | 720 masses | |
| Mean radius at the release | +13.78 m | +12.90 m | +13.78 m | +12.90 m | +0.56 m | About +14 m |
| The same by formula (Part B) | +13.67 m | +12.78 m | | | | +13.7 m |
| Largest mean radius through the launch | +14.0 m | +13.1 m | +14.0 m | +13.1 m | +1.8 m | |
| Off-center, oval, three waves at the release | 14.2, 8.7, 4.0 m | 14.2, 8.7, 4.0 m | 14.2, 8.7, 4.0 m | 14.2, 8.7, 4.0 m | 14.2, 8.7, 4.0 m | 14 m, 9 m |
| Largest off-center and oval through the launch | 20.1, 11.6 m | 20.1, 11.6 m | 20.1, 11.6 m | 20.1, 11.6 m | 20.1, 11.6 m | |
| Casing at the sled, 5 s before the release | 9.8 m inside as a mean over 4 degrees; 18.8 m inside at the lowest point, just behind the sled | 10.7 m inside; 19.7 m at the lowest | 10.7 m inside; 18.8 m at the lowest | 11.6 m inside; 19.7 m at the lowest | 23.9 m inside; 32.0 m at the lowest | About 19 m inside |
| Casing on the far side, 5 s before the release | 20.2 m outside; 26.1 m at the highest point, 79 degrees ahead of the sled | 19.3 m outside; 25.2 m at the highest | 20.2 m outside; 26.1 m at the highest | 19.3 m outside; 25.2 m at the highest | 7.0 m outside; 12.9 m at the highest | About 26 m outside |
| Casing 10 minutes before the release | 13.3 m inside to 34.2 m outside | 14.1 m inside to 33.4 m outside | 13.3 m inside to 34.2 m outside | 14.1 m inside to 33.4 m outside | 26.4 m inside to 21.1 m outside | |
| Cable's tension at the release | +54.5 MN, 0.0080% | +51.0 MN, 0.0075% | +54.5 MN, 0.0080% | +51.0 MN, 0.0075% | +2.2 MN, 0.0003% | About +54 MN, 0.008% |
| Casing's travel along the ring | 1,091 m west | 1,256 m west | 1,091 m west | 1,256 m west | 2,855 m west | 1.1 km, 1.3 km |
| LIMs on the casing as a whole: launch, braking | 27.2, 39.5 MN | 20.2, 20.2 MN | 27.2, 39.5 MN | 20.2, 20.2 MN | 1.1, 1.1 MN | 27, 40 MN |
| LIMs drive with up to, brake with up to | 241 GW, 352 GW | 179 GW, 179 GW | 241 GW, 352 GW | 179 GW, 179 GW | 36 GW, 33 GW | 240, 352 GW |
| Gap error away from the sled: launch, around the release, after | 0.5, 5.9, 3.2 mm | 0.5, 5.9, 3.2 mm | 2.8, 28.8, 14.0 mm | 2.8, 28.8, 14.0 mm | 2.9, 28.5, 14.2 mm | |

"Round 36's arrangement" is the launch lines as an even pull over the zone, with 48 separate holding stations whose pull is 40.8 s late. The last of those three columns is round 36's own run, made again here as a check, and it gives round 36's figures. The gap errors of the three columns on 720 masses, 29 mm around the release, are that coarse ring's own level at a release and say nothing about the lines.

**The casing's largest distance from its circle.** The run with one set of lines and the brake at the critical rate was made a second time with a picture of the ring every minute for the last hour and a half of the launch.

| Time before the release | Casing at the sled | On the far side | Lowest point around the ring | Highest point |
|---|---|---|---|---|
| 90 minutes | 10.7 m inside | 16.4 m outside | 10.9 m inside | 16.4 m outside |
| 60 minutes | 10.6 m inside | 19.5 m outside | 10.9 m inside | 19.5 m outside |
| 30 minutes | 10.9 m inside | 23.8 m outside | 11.1 m inside | 23.8 m outside |
| 20 minutes | 4.5 m inside | 18.9 m outside | 4.6 m inside | 19.2 m outside |
| 10 minutes | 13.1 m inside | 28.0 m outside | 13.3 m inside | 34.2 m outside |
| 5 seconds | 9.8 m inside | 20.2 m outside | 18.8 m inside | 26.1 m outside |
| Largest in the last 90 minutes | 21.4 m inside, 1 minute before | 34.9 m outside | 21.6 m inside | 37.2 m outside, 6 minutes before, 123 degrees ahead of the sled |

For most of the launch the picture is the one the book gives: the casing is about 10 m inside its circle where the sled is, and 16 to 24 m outside on the far side. In the last ten minutes the ring's long shapes swing more, because the sled laps the ring every 25 minutes and the shapes cannot keep up, and the far side reaches 37 m.

### Item 2. Do the book's two statements hold?

- **"About 14 m larger in radius at the release": yes.** 13.78 m in the run with the brake at the critical rate, 13.67 m by formula. Inside 179 GW it is 12.9 m. The mean radius never passes 14.0 m in the launch.
- **"The sled's own pull no longer changes the radius or the tension": yes.** With the lines and a brake inside 10 GW the mean radius stays within 1 m (round 36). All of the 13.8 m is the brake.
- **"Within about 30 m of its circle all the way around": not in the last ten minutes.** The casing is between 19 m inside and 26 m outside at the release itself, but up to 37 m outside six minutes before it. Inside, it is never more than 22 m. "Within about 40 m" is right, and so is "about 20 m inside where the sled is and up to 37 m outside on the far side".
- **"14 m off-center and 9 m oval": yes**, 14.2 m and 8.7 m at the release. They reach 20 m and 12 m earlier in the launch.
- **The book session's three figures that are not in the book:**
  - "About 19 m inside its circle at the sled": 18.8 m at the lowest point, which is just behind the sled. As a mean over the 450 km around the sled it is 9.8 m.
  - "About 26 m outside on the far side": 26.1 m at the highest point at the release. That point is a quarter of the ring ahead of the sled then, and directly opposite the sled it is 20.2 m.
  - "The cable's tension up by about 54 MN (0.008%)": 54.5 MN and 0.0080%.

The book session got these by adding the formula's 13.7 m to round 36's run. That works, because the brake changes the mean radius and nothing else: the off-center and oval shapes and the gap are the same to the figures shown with the brake inside 10 GW, inside 179 GW, and at the critical rate.

### Item 3. The heat of that brake

**The plain answer.** Section 9.9's sentence holds. The heat is small beside the load that the cryogenic plant already carries.

For one cargo launch with the braking of its sled, the LIMs' heat by the model (SIM for the forces, with the braking point of Part B; it counts the brake on the casing as a whole and the hold of each stretch at its place together):

| | In the reaction plates | In the cold windings | Compressor work for the cold windings |
|---|---|---|---|
| One launch, LIMs at the critical rate | 14.0 TJ | 1.00 TJ | 84 TJ |
| One launch, inside 179 GW | 12.4 TJ | 0.75 TJ | 63 TJ |
| By formula, the brake on the casing as a whole alone, critical rate | 16.0 TJ | 0.99 TJ | 82 TJ |
| Each launch of a steady day of seven (launches 3 to 6 of the day) | 3.8 TJ | 0.17 TJ | 14 TJ |
| The whole day of seven, 27 hours | 37 TJ | 2.04 TJ | 170 TJ |

- **The reaction plates.** 14 TJ in one launch is 157 MJ at a site. It goes into the plates on the cable, which lose heat only by radiating to the inside of the casing. Spread over a site's 500 m of plate it warms the plates by about a third of a kelvin if none of it leaves.
- **The cold windings.** 1.0 TJ in one launch is 11 MJ at a site. Lifting it from 77 K takes 84 TJ of compressor work, at the plant's 0.012 W lifted for each watt of compressor power.
- **At the brake's peak**, 40 MN, a site carries 448 N. Its cold windings then take 1.9 kW, against the 15 kW of cold load that a site has when it stands idle.
- **Against the plant.** Over the day of seven the compressor work for the windings is 170 TJ in 27 hours, a mean of 1.7 GW; in a steady day it is 14 TJ for each launch, 1.1 GW as a mean. The cold plant draws 156 to 179 GW of compressor power. So the brake adds about 1% on the average of a day, and at its peak about an eighth of a site's standing cold load.
- **If the check of Part B item 1 is right**, a site needs 1.29 times the current for the same force. The windings' heat would then be about 2.7 times these figures and the plates' heat 1.8 times. It is still small beside the plant.

Round 36's 0.8 GW was for the hold of each stretch at its place through a day with the brake inside 10 GW. That part is still there with the critical brake, and the figures above include it.

## What was not run, and what is not shown

1. **The LIM's thrust at speed by a field calculation.** Part B item 1's check is the model's own lumped loop stepped in time. A calculation of the field in the plate as it passes the sites was not made. The deployment was not run again with the lower thrust.
2. **The two things Paul has settled.** The cancelling of waves in a line and at its ground end, and a second set of LIMs, were not run.
3. **Actuators with a speed.** The lines' pull follows the sled at once and the holding work acts at once. An actuator that takes time to shorten a line, and the pull that comes off over tens of seconds at the release, were not run. Round 36 has them by formula.
4. **A lighter line.** The runs have 6.3 kg/m and nothing is cut off. A run with 6.0 kg/m, where the limit would bind, was not made.
5. **Spacings between 50 and 100 km** with one set of lines, and a plan that knows the places of the lines.
6. **The days on a finer ring, and a second day.** Both days are on 1,778 masses, whose own level at a release is about 6 mm, and both start from a ring at rest.
7. **The casing's largest distance from its circle in the days.** There is one picture of the ring for each release. Only the single cargo launch has a picture every minute.
8. **The brake inside 179 GW in the days.** One launch was run on the ring. The days are by formula.
9. **The lighter launches without launch lines**, and inside a day with other sleds on the ring.
10. **A day of launches of several sizes at uneven times.**
11. **Lines left out over an ocean.** Round 36 found that a missing quarter loses the ring's shape with the controller as it is. Nothing new here.
12. **The flow of power in the ring's lines** beyond scaling Table 8.1's loss with the square of the flow.
13. **Where the 714 GW goes** that the motor and the LIMs give back together while the sled is braked.

## Every assumed figure, and what its sweep showed

Figures taken from the book (the ring's masses, speeds and tension, the reaction lines' 14,400 N/m, the LIMs' 1.605 N/m, the launch lines' 12.5 GPa and 0.151 kg for each newton of swing, the trolley line's swing of 0.956 MN, the 15 mm line) and the launches of `lsm_simulation.py` are not listed.

| Assumed | Value | Swept | What the sweep showed |
|---|---|---|---|
| Places of lines | 889, 50.0 km apart | 1,778, 445 and 296 places (25, 100 and 150 km) | Part A item 2 |
| Line for each meter of ring | 6.3 kg (the book's launch lines with 4% for the second job) | Not swept in the runs. The runs record what was asked for | Part A item 1 gives the line that would give everything asked |
| Standing pull of a place's lines | 0.04 MN, 2% of their full pull | Not swept | The holding work eases by less than that in every run |
| The lines' pull acts | At once (actuators at the tops) | Round 36 had it 40.8 s late | Round 36: no change in the gap |
| The launch lines' pull | Even over the zone, follows the sled's pull at once, at single places | The spacing | Part A item 2 |
| What the limits cut off | Not given, and not told to the plan or the levitation | Not swept | |
| Lines' brake on the mean radius | 70 N s/m2 (round 35) | Not swept | |
| The LIMs' brake on the casing's sliding | The critical rate of Section 11.6, 1.75 x 10^8 N s/m | Half and twice the rate, inside 179 GW, inside 10 GW, none (by formula) | Part B item 2 |
| A braking LIM | The model's driving LIM with its wave slower than the plate | The model's own loop equation stepped in time | The mirror holds to 0.7% in force |
| The model's two efficiency factors, 0.95 and 0.90 | Applied both ways | Not swept | They set the 15% that a braking site does not return |
| The model's eddy loop: one for each pole pitch, no coupling | As `calc_thrust_model1` | Speeds from 10 m/s to 8,847 m/s; sites in step and not | Thrust 0.60 of the steady formula's at speed |
| LIMs' hold of each stretch of casing along the ring | 0.1 N/m2, 69 N s/m2, inside 1.605 N/m (rounds 33 to 36) | Not swept here. Round 36 swept it | Round 36: a tenth changes nothing in the gap or the power |
| Time between the launches of a day | 12,340 s (every release on a time step) | | Round 36 Part B item 2 |
| Two launches "10.6 hours apart" | 38,240 s, 10.62 h | By formula: 3.4 to 24 h | Part B item 2 |
| Six spacecraft of 5,000 t standing through both days | Round 34 | Not swept | |
| Ring model | 1,778 masses, the sled's push spread over 185 km | 720 masses for three runs of Part C | Part C |
| Time step of the ring runs | 0.08 s | Not swept | |
| Flow in the ring's HVDC lines | Loss goes with the square of the flow, 5% at 257 GW over a quarter of the ring (Table 8.1) | 30 to 352 GW | Part B item 3 |

## Book checks (reported, not edited)

1. **Section 11.6, "They are vertical anchor lines that stand about every 50 km all the way around the ring" and "A place every 50 km is inside that."** Right, and it can be said as a need: at 25 km the gap is the same as at 50 km, at 100 km the gap error is 9 to 11 mm through the heaviest launch, and at 150 km it is 36 to 66 mm. Round 36 had no change up to 62 km. So the lines can be up to about 60 km apart, and it is the heaviest launch that sets it.
2. **Section 11.6, "The second job asks about 4% more of them, which brings the launch lines to 6.3 kg for each meter of ring. That is about 1,900 lines of the size of a trolley line, or about two at each place."** Confirmed with the lines' limits in the run. The line that gives everything asked is 6.23 kg/m, 2.6% over the launch's own share. At 889 places it is 2.2 lines of the trolley size at a place, about 1,940 lines.
3. **Section 11.6, "the cable runs slightly faster, which makes the whole ring about 14 m larger in radius at the release."** Right for a launch from a ring at rest: 13.78 m in the run, 13.67 m by formula, 12.9 m with the LIMs inside 179 GW. In a steady day of seven launches the ring is within about 1 m of its circle at the releases, because the LIMs then work at 15 MN and not at 27 and 40. "Up to about 14 m" would cover both.
4. **Section 11.6, "The casing stays within about 30 m of its circle all the way around", with Section 3.7's "stays within about 30 m of its design circle", Table 3.2's row, and the chapter summary's "within about 30 m of the ring's circle".** With the brake at the critical rate the casing is between 19 m inside and 26 m outside at the release, and up to 37 m outside six minutes before it. "Within about 40 m" is right.
5. **Table 3.2, "The pull of the sled does not change the radius or the tension".** Right as worded. The row describes the ring at the end of the heaviest launch, though, and with the brake Paul has ruled for the ring is then 14 m larger and the cable's tension 54.5 MN (0.008%) higher. The row could carry both.
6. **Section 11.6, "It is pulled inward where the sled is and stands outward on the far side of the ring, which leaves the ring 14 m off-center and 9 m oval at the release".** Right: 14.2 m and 8.7 m. For most of the launch the casing is about 10 m inside where the sled is and 16 to 24 m outside on the far side. At the release the lowest point is 19 m inside, just behind the sled, and the highest is 26 m outside, a quarter of the ring ahead of it.
7. **Section 11.6, the LIMs at the critical rate: 1.1 km out, farthest 3.3 hours after the launch begins, back within 1% after 15 hours, 27 MN and 40 MN, 240 GW and 352 GW, 1.3 km within 179 GW.** All confirmed, by formula and in the ring runs.
8. **Section 11.6, "Heavy launches do not have to be timed around the 10.6 hours of the spring ... the casing stays within 1.4 km of its place at every spacing."** Confirmed by formula (1.1 km at the critical rate, 1.4 km inside 179 GW) and now by a ring run of two launches 10.62 hours apart, in which the second launch is the same as the first.
9. **Paul's "way before 10.6 hours" (not a sentence of the book).** The casing is 90% of the way back 9.8 hours after the launch begins and 93% back at 10.6 hours. If the book says how fast the sliding goes, "back within a tenth in about 10 hours and within 1% in 15" is what the figures give.
10. **Section 9.9, "A LIM acts only along the ring, and it can brake the cable as well as drive it."** The model now has a braking LIM, and it is the mirror of a driving one for the same current. A site that brakes gives the ring's lines 85% of the mechanical power it takes out of the cable.
11. **Section 9.9, "The energy cancels around the ring, and the grid carries the power along the ring from the sites that brake to the sites that drive."** The energy cancels at the cable. At the ring's lines it does not: with the model's two efficiency factors, passing 30 to 40 GW each way costs 10 to 13 GW. The grid carries it easily, with a loss of 0.2 to 0.3 GW over a quarter of the ring.
12. **Section 9.9, "The heat that this leaves in the cold coils and in the reaction plates is small beside the load that the cryogenic plant already carries."** Right. It is 84 TJ of compressor work for one launch from a ring at rest and 14 TJ for each launch of a steady day. As a mean over a day of seven it is 1 to 2 GW, against 156 to 179 GW.
13. **Section 9.9, "they drive the cable with up to 240 GW while the launch pushes, and they take up to 352 GW out of the cable while the sled is braked", and Section 10.1, "The grid has to take the returned power."** The LIMs' power comes at the same moments as the motor's. Together they draw up to 657 GW and give back up to 714 GW. Section 10.1's sentence counts the sled's braking power only.
14. **Section 11.6, "The LIMs push with up to 27 MN of the 71 MN they have", and Chapter 9's thrust of the LIM.** By the model's own loop equation stepped in time, the thrust at full speed is 0.60 of the model's formula for the same current, and the 71 MN would be 42.8 MN. 27 and 40 MN still fit. The same check gives about 0.6 from 100 m/s up, which is nearly all of the deployment. UNVERIFIED, and worth a round of its own before the book leans on the 71 MN or on the deployment's thrust.
15. **Chapter 9, the LIM sites.** The check gives thrust only when the sites' waves are in step along the ring. If the book describes how the sites are driven, it should say that each site's wave continues the wave of the site before it.
16. **Table 11.4, last column, and its note, "A real launch can therefore move the ring up to twice as far as the figure shown."** For the four lighter launches the casing is 4.3 to 5.3 m from its circle at the release where the column has 0.3 to 1.0 m. The column is the sled's outward pull alone. The ring also moves as the loaded sled's 81 MN of weight comes off it, and with the LIMs' brake.
17. **Section 11.6, "An actuator at the top acts on the casing at once."** The runs take it so. Round 36 found that lines 40.8 s late hold the gap as well, so nothing here rests on it.
18. **Section 11.1 and Section 11.6, "at about 890 places".** 889 at 50.0 km.

## Files

- `docs/round39_lines_every_50_km_and_lim_braking_2026-12.md`: this report.
- `docs/round39_derivations_2026-12.md`: the formulas Y1 to Y5.
- `tools/round39_lines.py`: the tool. `python tools/round39_lines.py RUN` makes the ring runs (15 runs, about five hours with two processes; finished runs are kept and not made again). `python tools/round39_lines.py B1 B2 A1 A2 A3 C1 B3` writes the logs from them and from the formulas.
- `lim_physics.py`: three new functions for a LIM that brakes, `calc_wave_speed`, `calc_braking_thrust` and `calc_braking_power`. Nothing that existed calls them, and no default changed.
- `runs/round39_logs/`: `partA1_one_set_of_lines.txt`, `partA2_spacing.txt`, `partA3_lighter_launches.txt`, `partB1_braking_lim.txt`, `partB2_sliding_with_braking_lims.txt`, `partB3_power_for_the_shapes.txt`, `partC1_heaviest_launch_with_lines_and_brake.txt`, and the runs themselves as `run_*.pkl`. `runs/` is not tracked, as in the rounds before.
