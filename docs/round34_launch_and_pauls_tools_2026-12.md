# Round 34: a launch on the ring, and Paul's tools for it (2026-12-11)

Report only. Nothing was written to the book and nothing was written into `Vol_III`. The rules of rounds 32 and 33 stand. The models are the particle models of `tools/round32_sim.py` with the arrangement of round 33 (`tools/round33_factory.py`), extended for this round in `tools/round34_launch.py`: a sled that moves around the ring, references that move, and lines as waves. Nothing was taken from rounds 26 to 31 or from the launch loop papers. The logs are in `runs/round34_logs/`, the figures in `docs/round34_figures/`. Every formula that is used for a check or to choose a setting is derived in `docs/round34_derivations_2026-12.md` (S1 to S9, continuing D1 to D9 and R1 to R11). No default of an existing tool was changed. `round33_factory.sled_case` got one optional extension (a standing load under the sled), which changes nothing when it is not used.

Each result is marked SIM (simulated in time), FORMULA (derived in the derivations file) or ASSUMED.

## The plain answer

**Can a sled be launched past a factory?** The factory is not the obstacle: in every model of this round a launch past a factory goes exactly as a launch without one. And the ring carries the launch, in the ring model, with one part that the two models of this round do not yet join (below). The heaviest launch of Chapter 10 (5,000 t to 30 km/s) was run on the ring with one spacecraft standing and with six. The gap error away from the sled is 3 mm through the launch up to its last minutes, as it is with the sled standing still, and the line stations change their pull by 0.3 MN (SIM, Parts A and B). On a ring model with four times as many masses it is 0.4 mm. A sled's pass over a standing spacecraft differs from a pass over bare casing by less than 0.01 mm of gap (SIM, fine model).

**With which tool?** With the one Paul named on 10 October (statement 7): the launch is planned, so the electronics can act ahead of it. In this round that means the controllers are told where the ring will go during the launch, worked out ahead from the sled's known course. The ring does go somewhere. At 30 km/s the sled pulls outward with 1.27 GN. The whole ring is then 39 m larger, 23 m off-center, and bent inward at the sled by 7.6 microradians, and all of that travels around with the sled. The casing and the cable make this movement together, so the gap does not see it. What carries the launch is the cable's own momentum: the cable passes the sled at 38.8 km/s, and that is why the fastest, heaviest sled bends the ring's path only 1.4 times as much as one standing spacecraft does.

If the controllers are not told (round 33's references as they are), the gap error passes 15 mm within two minutes of the start and reaches half a meter, and the line stations pull 73 MN. So the launch was never a problem of force. It is a problem of the controllers knowing ahead, and for a launch they can.

**Where the two models do not yet meet.** The ring model has the plan but not the sled: its sled is 185 km wide. The fine straight model has the 10 km sled and the real bearing but not the plan. It holds the gap to 1.2 mm at the spacecraft, and behind the sled it still loses 0.1 to 0.3 m at 30 km/s as it did in round 33. I tried the simplest correction of its predicted path and it takes off a tenth (Part B item 3). So "the gap is held just behind the sled" rests on the ring model, which holds 2 to 4 mm there at its finest spacing. A straight model with the plan in it was not built, and it is the first thing on the list of what is not shown.

**The one hard moment is the release.** When the spacecraft is let go, 618 MN of pull go at once. The plan has to lean into that for some minutes ahead, and at the release the ring model shows its largest gap error: 29 mm at its normal spacing, 8.7 mm with twice as many masses, and 4.6 mm with four times as many. The figure falls with the spacing of the model's masses, so the 29 mm is the model's. At the finest spacing it is a third of the 15 mm limit and still falling. What the final figure is, this round does not show. An ordinary launch lets go of a tenth to a quarter of that pull.

**Paul's tools, in one line each** (the verdicts with their numbers follow):

- The lines pulling down against the sled (statements 2, 4, 8, 12): they work as he says. A zone of lines at the sled takes the launch off the ring, the release with it. But during the launch the gap is just as good without them, and lines that take the release away weigh as much as the casing.
- The LIMs slowing the cable (statement 6): works, by formula and in the run, for the mean radius only. Not needed.
- A heavier cable (statement 3): not needed, as he thought. It would not remove the need for the lines or the plan either.
- Factories as counterweights or as breakers of the wave (statements 1 and 9): the signs are as he says, but nothing cancels that needs cancelling, and a standing mass changes nothing.
- The lines on the force spreader cable (statement 5): works the same as on the casing.

**What a day looks like** (Part F): six spacecraft standing and seven heavy launches one after another, each starting while the sled before it is still being braked. Nothing builds up. From the second launch on every launch gives the same figures as the one before. In the coarse ring model the gap error away from the sleds stays at 20 to 34 mm from the first release on, which is that model's figure for a release. A day on the finer ring was not run. The line stations pull 4.2 MN at each release, 37% of what they are built for.

**What is added to the book's hardware** is in the list after the verdicts. In short: nothing is added in steel, lines or magnets. What is added is a plan of each launch for the levitation controllers and the line stations, and the sled's mass known to better than 1%.

## Paul's thirteen statements, one by one

1. **"The factories cause a downward shift whereas the transient launches cause an upward shift. The two have a cancelling effect." Right in part.** The signs are opposite. Six spacecraft hold the mean radius 7.4 m small, and a heavy launch makes it up to 39 m large, so with six spacecraft the launch runs from -13 to +32 m in place of -6 to +39 m (SIM). But the sizes and the times do not match (238 MN all day against up to 1,267 MN for three hours), the two cancel only at the moment the sled passes 14 km/s, and the shapes do not cancel at all: a factory's shape stands, the sled's travels. Nothing in the result needs the cancelling. The launch past six spacecraft is the sum of the launch alone and the spacecraft alone to within 5 mm (Part B).
2. **"The anchor lines ... can be made to pull down with extra force as needed ... An upward pull is easy to compensate for ... The downward shifts are more complicated because they only have the cable's momentum as a tool." Right in part.** Lines that pull down in a zone at the sled do take the launch off the ring: mean radius within 2 m, off-center 8 cm, gap error 2 mm, and no step at the release (SIM, Part C item 3). It is not easy in size: 1,200 kg of line on every meter of ring and more for a zone of 100 km, 120 to 1,500 kg/m for 1,000 km, with reels of 34 to 429 m/s. And the cable's momentum is not the poorer tool. It carries the upward pull as well, with no line at all, and the gap during the launch is the same either way (2.3 mm with a zone, 2.6 mm without).
3. **"If the cable needs to be made more massive, it just means lowering the target tension, but I don't think that is necessary." Right.** It is not necessary. A cable at 5 GPa is 2.3 times as heavy and moves 44% as far under the same launch (17 m of mean radius against 39 m). Every shape still grows at every stress, so the lines and the plan are needed all the same (Part E).
4. **"Attaching compensators ... to the load spreader line attachments ... since there are a lot of those and they are short." Right in part.** The hangers are fast and their actuators are small: a 300 m hanger answers in 17 ms and moves 0.6 m for 1 GPa of pull. What is not solved by that is what they pull against. The force spreader cable has 4 kg on a meter, and when its hangers pull it goes up at the speed of a reel at the top of the anchor lines, 34 m/s for each GPa in those lines. It is the reel. So compensators on the hangers move the reeling from a machine to the force spreader cable and leave the lines below as large as before (Part C items 1 and 6).
5. **"Since the anchor lines are now all vertical, they don't need to be attached to the ring at all. All of the attachments can be made to the load compensation lines." Right.** The hold of a standing spacecraft is the same with the lines on the force spreader cable as on the casing: 1.24 mm of gap error and 0.15 MN at a station in both (SIM, Part C item 4). The force spreader cable has to be five times the book's under a station of five lines, and a hanger can only pull, which the hold stays inside.
6. **"The LIMs can add and subtract momentum from the cable to compensate for the high force launches, and the cable's velocity can then be brought back ..." Right.** Slowing the cable by 0.117 m/s takes off the heavy launch's whole mean pull, with about 50 MN of the LIMs' 71 MN, and the run gives the formula's figures: mean radius +0.2 m at 30 km/s in place of +39 m (Part D). It takes out the mean radius only. The release leaves the cable too slow for an hour, so taking off about half is the better use. The round finds no need for it.
7. **"The passing sled is a predictable value and a wave moving along the ring, so the electronics can act slightly ahead of the wave." Right, and it is the tool that carries the launch.** With the planned movement in the references the gap error is 3 mm through the launch up to its last minutes. Without it the gap error passes 15 mm in two minutes and reaches half a meter (Part A). "Slightly ahead" is the one thing to adjust: the plan has to cover the whole launch, and for the release it leans in several minutes ahead.
8. **"The force spreader lines are short ... they anticipate the passing sled and pull down with whatever force is needed. The anchor lines are then sized to absorb that impulse within a reasonable amount of time." Right in part.** The timing is no limit. The impulse does reach the ground, 40.8 s after each pull if the ground end takes the wave up (SIM of one line). The size is the limit: each meter of track gets 42,000 N s from the heaviest sled, and lines whose wave resistance stops the force spreader cable within 1,000 m are 1,700 kg/m. A mass in the force spreader cable does not help, because it comes down again and gives the impulse back to the casing. Spread over the whole ring and over hours the lines are small (574 lines of 15 mm), and then they hold only the mean radius (Part C item 6).
9. **"A factory is a stand-in for a stationary mass. They can be placed as needed if the uneven masses help disrupt the wave ... That may not be needed ..." The last sentence is right: not needed, and they do nothing.** Six masses of 5,000 t at even or uneven places leave the shape that travels with the sled unchanged to 5 mm in 57 m (SIM, ring). A mass of 40 t/m under the sled changes the pass by less than 0.01 mm (SIM, fine model). There is also no wave to disrupt: the sled carries a corner with it, and nothing runs around and comes back.
10. **"There are multiple tools ... since that force is being transferred to the ground, it should not be a difficult issue. The mass driver itself may be, but dissipating the outward pull should not be." Right in the conclusion.** The outward pull is not a difficult issue. The reason is a different one: the pull does not have to be transferred to the ground through lines at all. The ring carries it with the cable's momentum and its own weight, by being 39 m larger while the pull lasts, and nothing is left to dissipate but a swing of the mean radius that the lines brake in a few hours.
11. **"But springs can be preloaded." Right.** A preloaded line can ease as well as pull, and the holding lines rely on that. A preload does not change a line's spring or its wave resistance, so the reeling for a given change of pull is the same. A preload around the ring big enough to cancel the heavy launch's mean pull costs the ring 39 m of radius, which is nothing. A preload the size of a travelling zone would be 1% to 13% more casing weight.
12. **"Actuators in the cable near the top can artificially create an axial wave, so there is no need to wait 82 seconds ... actuators [at the ground] can add an opposing wave to transfer the force to the ground instead of letting it reflect back up." Right.** A line run as a chain of masses and springs shows both: the pull is at the top at once, 34 m/s of reeling for each GPa, and a ground end that gives way at the wave's own speed takes the whole impulse 40.8 s later with nothing sent back. Three things to add. Such a ground end cannot hold a steady pull. For a planned pull a reel on the ground run 40.8 s ahead does the same with half the speed and no hardware at the top. And heavy lines need an actuator at the top for another reason: left to themselves they brake the casing against the ground, and that makes the ring's shapes grow (SIM, Part C item 3).
13. **"The number and size of the anchor lines needs to be tailored to the maximum launch capability." Right in part.** It is right for lines that are to carry a launch's pull: 574 lines of 15 mm for the heaviest launch's mean pull, 137 for the crewed limit, 57 for a fast Mars launch. With the best arrangement of this round the launch does not size the lines: the 240 lines of round 33's 48 stations carry the heaviest launch at 13% to 37% of their rating (Part C item 6, Part F).

## What the best arrangement adds to the book's hardware

In words. The arrangement is round 33's with these additions.

1. **A plan of every launch.** Before a launch the ring's movement during it is worked out from the sled's mass and its planned course. It says where every stretch of casing will be at every moment, how fast it will be moving, and what pull the tracks there will have to pass to the cable. This is two minutes of computing. The plans of several launches and of the standing loads add up.
2. **The levitation controllers hold the casing to a shape that moves.** Round 33 had them hold a standing shape. Now the shape and its rate come from the plan, and the support is commanded from the plan as Section 7.7 commands it for the tracks at the sled.
3. **The line stations hold the ring to the same plan.** The 48 stations of round 33, with their spools on the ground, no heavier and no faster than before. They pull nothing while the ring is on its plan. They brake the swing of the mean radius after a release with 1.4 to 4.2 MN each, 13% to 37% of what a station is built for, depending on how hard the brake is set. With spools on the ground it has to be set above 41 N s/m^2 (Part F), which puts it toward the 4.2 MN end.
4. **The sled's mass known to better than 1%, and its place to well under a tenth of a second.** The second is what the motor does in any case.
5. **The LIMs' hold along the ring is at its limit for a few minutes at the release of the heaviest launch** (it would take 1.9 N/m, they have 1.6). Nothing else in the launch comes near it.
6. **No new lines, no compensators, no heavier cable, no placed masses.**
7. **Loads no longer have to come on over hours.** With the planned movement a spacecraft can come onto the ring or leave it in a minute, with 7 mm of gap error in the ring model, where round 33 needed six hours for 5 mm. This takes away the second of round 33's three conditions.

## How the ring runs of this round are set up

Three things are new against round 33, and they matter for reading every ring result below.

**1. The planned movement (FORMULA S2 and S3).** Round 33 gave the controllers the shape in which the ring stands under its loads. A launch is not a standing load, so this round gives them the movement the ring makes during the launch, worked out ahead. For each shape of the ring (mean radius, off-center, oval, and so on up to 360 waves) the equations of round 33's R1 are solved with the gap held, for the known push of the sled. Each shape has motions that die by themselves and one that grows, which is the one the lines are there to hold. The answer is the one that stays bounded: the dying motions are worked out forward in time, the growing one backward from the end. That takes the whole launch to be known ahead, which it is (statement 7). The controllers get from it the reference shape of the casing with its rate, the support that the tracks have to be commanded to (Section 7.7's rule), and the lines' reference. A launch is planned in 2 minutes of computing.

**2. Loads come on with their own planned movement.** A spacecraft or a loaded sled that comes onto the ring is treated the same way. So the runs start from an unloaded ring at rest and need no days of settling. It also changes round 33's second condition, see the part on loads that come on fast.

**3. The push is spread along the ring (S9).** The ring model's masses are 62 km apart. A push at one point that moves over them shakes the short waves of the model's cable in two ways that the real ring does not have (a chain cannot carry a short push, and the sled crosses the masses in step with the cable's short waves). With a point push the gap error was 200 mm, with the push spread as a bell curve of 93 km standard width 140 mm at 30 km/s, and with 185 km 2 to 3 mm. The casing followed its plan to millimeters in all three. All ring runs below spread the sled's push, the standing loads and the pulls of the line stations over 185 km. No impulse, no mean radius and no shape longer than about 1,200 km is changed by that.

**What each model shows.** The ring model (720 masses, 62 km) shows the whole ring: where it stands, the long shapes, the lines, the LIMs, and the gap error away from the sled. "Away" is more than 620 km from the sled. It cannot show what happens at the sled: its sled is 185 km wide and its bearing is 300 times softer than the real one. The fine straight model (20 m masses, 130 km of track, the real bearing stiffness, the 10 km sled with the spacecraft on its last 124 m) shows the gap at the sled and at a factory during a pass (round 33 Part D, and Part B item 3 here). No single model has both. They are joined as in round 33 Part A item 4, by an argument: the fine model's cable arrives straight and leaves with the corner of S1, and the ring model shows where that corner goes.

## Part A. The launch on the ring with nothing added (SIM, log `partA_launch_on_the_ring.txt`, figures `figA_launch_on_the_ring.png` and `figA_shape_with_the_sled.png`)

The launch is Chapter 10's heavy one: 10,250 t, the motor's 83.3 MN up to 5 km/s, then 416 GW up to 30 km/s over the casing after 189.9 minutes and 5.00 laps, where the 5,000 t spacecraft is let go. The empty sled is then braked at 416 GW and stands after another 97 minutes, 0.56 of a lap beyond its starting place. Its push on the casing along the radius is its mass times (v^2 / R - g), v its speed in space (S1). That is 81 MN inward at rest, zero at 7.0 km/s, 79 MN outward at 10 km/s, 529 MN at 20 km/s, 1,267 MN at 30 km/s, and 649 MN just after the release. The tracks are commanded as in Section 7.7: the support under the sled is commanded to what the sled does. The push of the motor along the ring (83.3 MN and less) is not in these runs. It is Section 11.6's subject.

The loaded sled's weight comes onto its starting place 3.5 to 3 hours before the launch.

### 1. With the references of round 33 as they are

The references hold the standing shape of the sled where it stood, and nothing more.

The gap is lost. The gap error away from the sled passes 15 mm 100 seconds after the start, when the sled has moved 40 km. It is 0.5 to 0.6 m from 5 km/s on, and the run stops with more than 1 m three hours into the launch. The line stations pull with up to 73 MN each, six times what a station of five lines is built for. The casing is up to 75 m from where the references want it.

The reason is the one round 33 found for a standing load, now moving. The ring's shape goes with the sled. References that stay where the sled stood ask the casing to stay there too, and the bearing and the lines fight the ring's own answer.

### 2. With the references carrying the planned movement

| Part of the run | Gap error away from the sled | Near the sled (coarse ring) | Casing off its plan | Pull change at a line station | LIMs |
|---|---|---|---|---|---|
| The sled's weight comes on and stands | 2.5 mm | 9 mm | 5 mm | 0.29 MN | 0.67 N/m |
| The launch, up to 10 min before the release | 2.6 mm | 9 mm | 5 mm | 0.28 MN | 0.68 N/m |
| 10 min before to 10 min after the release | 29 mm | 38 mm | 28 mm | 1.40 MN | 1.605 N/m (their limit) |
| The rest of the braking | 15.6 mm | 13 mm | 17 mm | 1.42 MN | 0.48 N/m |
| First hour after the sled has stopped | 11 mm | 7 mm | 7 mm | 0.81 MN | 0.41 N/m |
| 1 to 3 h after | 9 mm | 11 mm | 7 mm | 0.52 MN | 0.31 N/m |
| 3 to 6 h after | 6.6 mm | 11 mm | 7 mm | 0.24 MN | 0.29 N/m |
| 6 to 12 h after | 5.4 mm | 8 mm | 7 mm | 0.14 MN | 0.28 N/m |
| 12 to 24 h after | 3.6 mm | 7 mm | 8 mm | 0.11 MN | 0.28 N/m |

- **For the whole launch up to its last ten minutes the ring carries the sled as it carries a factory.** The gap error away from the sled is 2.6 mm, the same as with the sled standing. The line stations change their pull by 0.28 MN. The LIMs use 0.7 N/m of their 1.6 N/m. The sled is then at 29 km/s and pulls with 1.18 GN.
- **The casing follows the plan to four figures.** Mean radius +38.920 m at 30 km/s against +38.918 m planned, off-center 22.862 against 22.862 m, three waves 4.568 against 4.568 m. The plan is the formula's (S2), so this is also the check of the formula by the particle ring.
- **The release is the hard moment, and most of what the table shows there is the ring model's own.** In the last eight minutes before the release the gap error away from the sled climbs from 3 mm to 25 mm, it is 29 mm just after it, and it is over 15 mm for six minutes. The same run on a ring of 1,440 masses gives 8.7 mm, and on one of 2,880 masses 4.6 mm (item 4). The reason for the rise is in item 3.
- **No line pulls against the sled.** The largest change of pull at a station is 1.4 MN, after the release, and it is the lines' brake on the mean radius (item 3). A station of five 15 mm lines is built for 11.3 MN.

The same run with the lines 40.8 s late (spools on the ground) gives the same gap figures (2.98 mm in the launch, 28.6 mm around the release) and 1.5 MN at the stations. The casing then sits up to 0.3 m off its plan after the release, in the mean radius. That is a fault of the brake I chose for the mean radius, 30 N s/m^2: it is too weak for lines that are late, and Part F shows what it leads to and what cures it.

**How well the plan has to be known** (ASSUMED figures, swept):

| The plan is wrong by | Gap error away from the sled: launch up to the last 10 min | around the release | rest of the braking | Line stations |
|---|---|---|---|---|
| nothing | 2.6 mm | 29 mm | 16 mm | 1.4 MN |
| sled and spacecraft 1% heavier than planned | 6.8 mm | 44 mm | 33 mm | 1.6 MN |
| 5% heavier | 37 mm | 181 mm | 152 mm | 2.9 MN |
| the launch 1 s later than planned | 34 mm | 96 mm | 83 mm | 1.7 MN |

A second is 30 km of track at the end, so this is a coarse miss. If the gap error goes in proportion to the miss (smaller misses were not run), it is about 3 mm for each 0.1 s and 4 to 7 mm for each percent of mass before the release, and several times that at the release. The mass has to be known to better than 1%, and the sled's place to well under a tenth of a second, which the motor does in any case. A plan that is corrected as the launch goes, from the pull the tracks measure, was not built.

### 3. Where the casing stands, and what is left

**The mean radius** rises with the sled's pull: -2.7 m with the loaded sled standing, +2.2 m at 10 km/s, +16.4 m at 20 km/s, +38.9 m at 30 km/s. This is the formula's 1.379 m for each N/m of pull spread around the ring (S4). The cable's tension rises by 155 MN, 0.023% of 683 GN. At the release 618 MN of pull go at once. The mean radius swings from +39 m down to -1 m within 23 minutes, back up to +24 m, and goes on swinging about the empty sled's falling pull with a period of 42 minutes. Its lowest point is -11 m. The lines' brake on the mean radius (30 N s/m^2, ASSUMED, in the plan) takes the swing out with a time constant of 2 hours, and it is what the stations' 1.4 MN are. An hour after the sled has stopped the mean radius still swings between -6 and +5 m. After 12 hours it is within 3 cm of its standing value.

**The long shapes.** With the loaded sled standing the ring is 20 m off-center (a sled of 81 MN is two spacecraft). During the launch the off-center shape is 11 m at 10 km/s, 16 m at 20 km/s and 23 m at 30 km/s, and up to 31 m in the last minutes. The oval is 2 to 9 m, three waves up to 5 m. These travel around the ring with the sled, once in 25 minutes at the end.

**The part that travels with the sled** (figure `figA_shape_with_the_sled.png`). The casing has a corner at the sled, pointing inward, of F / (m_c U^2 + m_k V^2 - T) (S1): 7.6 microradians at 30 km/s. A factory's corner is 5.3. So the fastest, heaviest sled bends the ring's path only 1.4 times as much as one standing spacecraft, although it pulls 32 times as hard, because the cable passes it 4.4 times as fast. From the corner the casing rises to both sides. At 20 km/s it stands 8 m inside the design circle at the sled and 30 m outside on the far side of the ring. At 30 km/s the span is 57 m. The casing and the cable make this movement together, which is why the gap does not see it.

**The last minutes before the release.** The planned shape there is not the shape that simply travels with the sled. The plan knows that the pull will halve, and it has to arrive at the release with none of the growing motion in it (S2). So in the last minutes it carries a wave that runs toward the sled from ahead, growing as it comes, and meets the sled at the moment of release. Thirty seconds before the release this wave is a rise of 29 m over the 1,000 km of casing just ahead of the sled, a slope of 3e-5. The casing's weight on that slope pulls along the ring, and the LIMs' hold reaches its limit of 1.605 N/m for three minutes (it would take 1.9 N/m). The gap error of 15 to 29 mm sits in that wave, 300 to 1,000 km ahead of the sled before the release and behind it afterward. Item 4 shows that this gap error is mostly the coarse ring's, and Part C shows what lines do about the step.

**What is left after the sled has stopped, and how long it takes to die.**

- The gap error away from the sled: 11 mm in the first hour, 9 mm at 3 hours, 5 mm at 12 hours, 3.6 mm at 24 hours. This is a ripple of shapes of 20 to 50 waves left by the release, and the ring model's bearing damps it slowly.
- The mean radius: the swing described above, gone after about 10 hours.
- The off-center shape: it wobbles between 9 and 11.5 m about the empty sled's 10.2 m, with a period of 19 minutes, and after 24 hours it still wobbles by 1 m. This is the cable's wave of stretch that runs westward at 38.6 km/s over the casing (S2). It is in the plan, the casing and the cable do it together, and neither the gap nor the lines see it. By the formula it dies with a time constant of 25 hours.
- The line stations: 0.8 MN in the first hour, 0.24 MN after 3 hours, 0.11 MN after 12 hours, which is below where they stood before the launch.
- Energy and angular momentum balance: 1.2e6 J left over of 1.29e20 J.

### 4. Is it the ring or the ring model? (SIM, log `partCHK_checks.txt`)

Item 2 again, with one thing changed each time, up to 20 minutes after the release.

| Change | Gap error away from the sled: up to 10 min before the release | around the release | 10 to 20 min after | LIMs, largest |
|---|---|---|---|---|
| none (item 2) | 2.6 mm | 29.0 mm | 15.6 mm | 1.605 N/m |
| time step 0.05 s in place of 0.08 s | 2.6 mm | 27.9 mm | 19.7 mm | 1.605 N/m |
| the LIMs' hold allowed 5 N/m | 2.6 mm | 29.0 mm | 15.4 mm | 1.88 N/m |
| the bearing's law twice as stiff (6e4 N/m^2) | 2.5 mm | 28.8 mm | 18.5 mm | 1.605 N/m |
| 1,440 masses (31 km apart), the same push of 185 km | 1.0 mm | 8.7 mm | 5.7 mm | 1.605 N/m |
| 2,880 masses (15 km apart), the same push of 185 km | 0.44 mm | 4.6 mm | 4.2 mm | 1.605 N/m |
| the push at one point | over 1 m, gap lost | | | |
| the push spread over 93 km (first run of this part) | 140 mm at 30 km/s | | | |

- **The gap error is set by the spacing of the model's masses.** Twice as many masses give a third of the gap error, before the release and at it, and twice as many again give half of that. The step, the LIMs' limit and the stiffness of the model's bearing change nothing.
- **The LIMs' limit is touched but is not the cause.** With the limit lifted the hold along the ring asks for 1.9 N/m for a few minutes at the release, against the 1.605 N/m the LIMs have. The gap error is the same with and without.
- **The spread of the push matters as S9 says.** A point push loses the gap, 93 km leaves 140 mm, 185 km leaves what the table shows.

So the ring model does not show a limit of the ring here. At the finest spacing that was run it shows 0.4 mm through the launch and 4.6 mm at the release, and the figures are still falling, though more slowly. What the final figure at the release is, this round does not show. (The finer rings count "away from the sled" from 510 to 560 km, the coarse one from 620 km.)

### 5. A light launch, and two heavy launches 180 degrees apart (SIM, log `partA45_light_and_two_heavy.txt`)

**The light launch is Chapter 10's own:** the 5,250 t sled with a light cargo (taken as the sled alone), pushed with the motor's 83.3 MN at 1.6 g to the 9.8 km/s of a transfer to geosynchronous orbit, 11.7 minutes and 3,630 km, and then braked. Its pull at the release is 29.5 MN, less than the weight of one standing spacecraft.

| | Gap error away from the sled | Line stations | Mean radius | LIMs |
|---|---|---|---|---|
| Light launch: launch, braking and 6 h after | 1.3 to 1.8 mm | 0.13 to 0.26 MN | -1.4 to +1.2 m | 0.4 N/m |

Nothing happens. The ring cannot tell this launch from the sled standing on it. For scale, by formula: 5,000 t to Mars at 12 km/s pulls with 127 MN at the release and lifts the mean radius by 3.9 m, and the crewed limit of 16.3 km/s pulls with 303 MN and lifts it by 9.4 m. The heavy launch's 1,267 MN and 39 m are the far end.

**Two heavy launches started at the same moment, 180 degrees apart** (Paul's ruling of 18 November):

| | Gap error away from the sleds: launch | braking | Line stations | Mean radius | Off-center | Oval | LIMs |
|---|---|---|---|---|---|---|---|
| One heavy launch | 2.6 mm, 27 mm at the release | 29 mm | 1.4 MN | -5.6 to +39.1 m | up to 31 m | up to 9.5 m | 1.605 N/m |
| Two, 180 degrees apart | 2.6 mm, 27 mm at the release | 29 mm | 2.7 MN | -11.2 to +78.1 m | 0.000 m | up to 15 m | 1.605 N/m |

The two launches add up. The mean radius and the shapes with an even number of waves double, and the off-center shape and every shape with an odd number of waves cancel to nothing. The ring stays centered on the Earth through the whole double launch. The gap error is the same as for one launch (and it is the coarse ring's figure at the release, item 4). The stations pull twice as hard after the release, because the mean radius swings twice as far.


## Part B. Statement 1: do factories and launches cancel?

### 1. The impulse of a launch against the weight of the factories (FORMULA S1 and S4, log `partB1_impulse_and_weight.txt`)

| Launch (Chapter 10's figures) | Release after | Sled stopped after | Pull at release | Pull just after | Impulse of the launch | Impulse of the braking | Both, in days of one spacecraft's weight | Mean radius at release |
|---|---|---|---|---|---|---|---|---|
| Heavy: 5,000 t to 30 km/s over the casing | 189.9 min | 287 min | 1,267 MN | 649 MN | +6.63e12 N s | +1.74e12 N s | 2.45 | +39.3 m |
| Crewed limit: 5,000 t to 16.3 km/s | 56 min | 85 min | 303 MN | 155 MN | +3.3e11 N s | +0.9e11 N s | 0.12 | +9.4 m |
| Mars, fast: 5,000 t to 12.0 km/s | 32 min | 49 min | 127 MN | 65 MN | +2.0e10 N s | +0.5e10 N s | 0.01 | +3.9 m |
| Light: the sled alone to 9.8 km/s | 11.7 min | 23 min | 29.5 MN | 29.5 MN | -0.9e10 N s | -0.9e10 N s | none | +0.9 m |

(Outward positive. One standing spacecraft presses inward with 39.6 MN, which is 3.42e12 N s in a day and holds the mean radius 1.23 m small.)

- **The signs are opposite, as Paul says.** A factory presses the ring inward and a fast sled pulls it outward.
- **The sizes do not match, and neither do the times.** Six spacecraft press with 238 MN all day. A heavy launch pulls with up to 1,267 MN for a few hours. In impulse, 2.5 heavy launches a day with their braking would equal six spacecraft. Of crewed launches it would take 49 a day, of Mars launches 830. A light launch presses inward on balance, because it spends most of its time below the orbital velocity.
- **Adding up the impulse over a day has no meaning for the ring.** The mean radius follows the push of the moment: the ring's breathing period is 42 minutes (S4). Six spacecraft hold the ring 7.4 m small all day. A heavy launch makes it up to 39 m large while it lasts, and nothing of that is left when the sled has stopped. The two cancel in the mean radius only at the moment when the sled's pull equals the weight that stands. For six spacecraft that is when the sled passes 14.3 km/s.
- **The shapes do not cancel at all.** A factory's shape stands still on the casing. The sled's shape travels with the sled, around the ring every 25 minutes at the end.
- **Nothing here is large for the cable.** The tension moves by 155 MN at the most, 0.023% of 683 GN.

So the cancelling is real in sign and of no use as a tool. It is also not needed: the ring carries both (item 2).

### 2. The launch on the ring with one and with six spacecraft standing (SIM, log `partB2_launch_past_factories.txt`, figure `figB2_factories.png`)

Each spacecraft is 5,000 t, a mass and a weight on the casing, and comes on over 30 minutes long before the launch. The launch starts from 0 degrees and its sled passes every place on the ring five times, so it passes every spacecraft five times, the last time at 29 km/s.

| On the ring | Gap error away from sled and spacecraft: launch up to 10 min before the release | around the release | rest of the braking | Line stations, launch | after the release | Mean radius |
|---|---|---|---|---|---|---|
| The launch alone (Part A) | 2.6 mm | 29.0 mm | 15.6 mm | 0.28 MN | 1.42 MN | -5.6 to +39.1 m |
| One spacecraft at 90 degrees, and the launch | 2.7 mm | 29.2 mm | 15.9 mm | 0.29 MN | 1.43 MN | -6.8 to +37.8 m |
| Six spacecraft at even places, and the launch | 3.3 mm | 29.2 mm | 16.2 mm | 0.31 MN | 1.48 MN | -13.0 to +31.8 m |
| Six at uneven places, and the launch | 3.2 mm | 29.0 mm | 16.4 mm | 0.31 MN | 1.51 MN | -13.0 to +31.8 m |
| One spacecraft, no launch | 0.8 mm | | | 0.10 MN | | -1.2 m |
| Six at even places, no launch | 0.8 mm | | | 0.13 MN | | -7.4 m |
| Six at uneven places, no launch | 0.9 mm | | | 0.15 MN | | -7.4 m |

(The figures around the release are the coarse ring's, Part A item 4.)

- **A sled can be launched past a factory.** The launch past one spacecraft or six gives the same gap error as the launch alone, to within 0.7 mm, and the same pulls at the line stations.
- **The result is the sum of the two.** At six moments of the launch the casing with both stands where (launch alone) plus (spacecraft alone) puts it, to within 3 to 5 mm, while it is up to 72 m from the design circle. The ring's answer to its loads is linear, so each load can be planned by itself and the plans added.
- **In the mean radius the two do pull against each other, as Paul says.** Six spacecraft lower the whole curve by 7.4 m: -13 to +32 m in place of -5.6 to +39 m. Nothing else changes, and nothing needed it.

### 3. The sled passes over a standing spacecraft (SIM, fine model, log `partB3_sled_over_a_factory.txt`)

The fine straight stretch of round 33 Part D: 20 m masses, the real bearing stiffness, the 10 km sled with the spacecraft on its last 124 m, the tracks commanded ahead as in Section 7.7. A spacecraft of 39.6 MN and 5,000 t stands on 124 m in the middle of the stretch, with its corner in the reference as in round 33. Its weight has settled (gap error 0.002 mm) when the sled passes over it.

| Sled speed | Gap error off the plan at the factory: while the sled's spacecraft passes over it | in the second after | Largest on the whole stretch in that second: with the factory | without it |
|---|---|---|---|---|
| 1 km/s | 0.14 mm | 0.11 mm | 0.24 mm | 0.23 mm |
| 10 km/s | 0.59 mm | 0.69 mm | 6.33 mm | 6.33 mm |
| 30 km/s | 7.9 mm | 11.9 mm | 53.94 mm | 53.94 mm |

- **The factory makes no difference to the pass.** With and without it the gap error along the stretch is the same to 0.01 mm at every speed.
- **The factory's corner makes no difference either.** A third run has a mass of 5,000 t at the same place that weighs nothing, so it has no corner. It gives the same figures as the spacecraft with its weight. The standing corner and the sled's travelling corner simply add.
- **The factory is not the worst place during the pass.** It sees 0.1, 0.7 and 12 mm at 1, 10 and 30 km/s. That is the gap error that this model has everywhere behind the sled, and at 30 km/s it is several times larger a few kilometers further back. Round 33 found the same and traced it to the predicted path of the cable.

**The gap behind the sled in the fine model is still not held, and I could not cure it in this round** (SIM, log `partB3b_pass_with_the_casing_in_the_prediction.txt`). Round 33's fine model takes as its reference the path of a cable alone under the tracks' pull. By S1 the casing that the cable takes along adds m_k V^2 to m_c U^2, 7% at 30 km/s. I put that into the predicted path in the simplest way, as a cable of m_c + m_k (V / U)^2 for each meter:

| Sled speed | Gap error off the plan at the spacecraft | Largest on the stretch while the sled is on it: cable alone | with the casing's share | 10 s after the pass: cable alone | with the casing's share |
|---|---|---|---|---|---|
| 1 km/s | 0.02 mm | 17.5 mm | 17.5 mm | 1.5 mm | 1.5 mm |
| 10 km/s | 0.13 mm | 21.0 mm | 20.1 mm | 28.7 mm | 26.0 mm |
| 20 km/s | 0.7 mm | 104 mm | 97 mm | 187 mm | 169 mm |
| 30 km/s | 1.2 mm | 136 mm | 124 mm | 346 mm | 314 mm |

It takes off a tenth. So the casing's share in the corner is not the main part of that error. The straight model switches the sled's push on and off at the ends of its 40 km of track, and what the cable and casing do after such a start is not the steady corner. The right reference for the straight model is the planned movement of S2 written for a straight stretch, as the ring model has it for the ring. That was not built. Until it is, the two models do not meet: the fine model has the sled and the real bearing but not the plan, and it holds 1.2 mm at the spacecraft and loses 0.1 to 0.3 m behind the sled at 30 km/s. The ring model has the plan but not the sled, and it holds 2 to 4 mm within 500 km of the sled at its finest spacing.

### 4. Statement 9: standing masses placed to disrupt the sled's wave

On the ring (item 2): six masses of 5,000 t at even places and at uneven places (30, 75, 150, 200, 290 and 325 degrees) leave the shape that travels with the sled as it is. The casing with the masses, less the masses' own standing shape, is the casing of the launch alone to within 5 mm in 57 m, for both placements. The gap error and the line pulls are the same.

The reason is in the sizes. What answers the sled is the cable, 103,569 kg on every meter and passing at 38.8 km/s. A spacecraft adds 5,000 t at one place to a ring of 5,140 million tonnes. And there is no wave for it to disrupt: the sled does not leave a wave that runs around and comes back, it carries a corner with it (Part A), and the shape of the ring around that corner is the answer of the whole ring.

In the fine model (item 3) the mass of a spacecraft is 40 t on each meter, three times the casing's own, on 124 m. A sled's pass over it differs from a pass over bare casing by less than 0.01 mm of gap. So standing masses neither help nor hurt. Statement 9's own last sentence is the right one: they are not needed.

## Part C. Lines that pull down against the sled

### 1. What a line can do (FORMULA S5 and S6; SIM of one line as a chain, log `partC1_what_a_line_can_do.txt`, figure `figC1_one_line.png`)

The lines are the book's spun CNT yarn: 500 GPa, 1,700 kg/m^3, working stress 12.5 GPa. A wave of stretch runs along a line at 17,150 m/s, so it takes 40.8 s for 700 km and 81.6 s there and back.

**At once.** A reel at the top that takes line in at a speed u raises the stress at the top at once by sqrt(E rho) x u, which is 2.9e7 Pa for each m/s. So 1 GPa takes 34 m/s of reeling and the whole 12.5 GPa takes 429 m/s. The hand figure is confirmed. There is no wait for the ground.

**Slowly.** Over more than 81.6 s the line is a spring. At 12.5 GPa it is stretched by 17.5 km, so a change of pull by a share of the rating takes that share of 17.5 km of reeling. Confirmed.

**The ground end.** I ran one 15 mm line as a chain of 1,400 masses and springs and asked for a pull of 1 GPa (0.177 MN) for 10 s.

| How the pull is made | Pull at the top | Pull at the ground | Reels | What is left |
|---|---|---|---|---|
| Reel at the top, ground end fixed | 0.177 MN at once, for the 10 s | 0.354 MN, 40.8 s later | top: 34.3 m/s, 343 m | The wave comes back every 81.6 s with 0.354 MN at the top. The line rings. |
| Reel at the top, ground end gives way as a brake (statement 12) | 0.177 MN at once, for the 10 s | 0.177 MN, 40.8 s later | top: 34.3 m/s, 343 m in; ground: 34.3 m/s, 343 m out | Nothing. The ground has the whole impulse 40.8 s after it was given. The line is shifted up by 343 m. |
| No reel at the top. Reel on the ground, run 40.8 s ahead, and run back when the wave returns | 0.177 MN for the 10 s, at the planned time | 0.089 MN twice | ground: 17.1 m/s, 172 m in, and out again 81.6 s later | Nothing. No hardware at the top. |
| Reel at the top runs on to hold a steady pull; ground end is the brake | holds | holds | both ends run for as long as the pull is held | The brake cannot hold a steady pull without giving line for ever. |

So Paul's statement 12 is right: an actuator at the top makes the pull at once, and a ground end that gives way at the wave's own speed takes the impulse to the ground with nothing sent back. The hand figure that goes with it is also right: such a ground end cannot hold a steady pull. Two more things come out of the chain.

- **For a planned pull the top actuator is not needed.** A reel on the ground that is run 40.8 s ahead makes the same pull at the casing with half the speed and a quarter of the power, because the wave doubles where it turns back at the casing. A launch is planned to the millisecond, so the 40.8 s are no obstacle. The top actuator is the tool for a pull that was not planned.
- **The reels have to be run back.** After a pull the line is shifted up by the length the top took in. If the top lets that length out again, it takes back the impulse it gave. If the ground reels it back down while the top gives way, the casing is pulled down a second time. The sled comes round again after 25 minutes at the end of the launch, so there is time, but it is part of the machine.

**The hangers and the force spreader cable.** The book gives the force spreader cable about 4 kg/m, 54 mm and 28 MN of tension, and hangers about every 50 m (Sections 11.2 and 11.4). It does not fix the length of the hangers. Section 11.6 uses 500 m as an example, so I give 100, 300, 500 and 1,000 m.

| Hanger | Spring, 15 mm line | Wave, one way | Actuator's travel for 1 GPa of pull |
|---|---|---|---|
| 100 m | 8.8e5 N/m | 6 ms | 0.2 m |
| 300 m | 2.9e5 N/m | 17 ms | 0.6 m |
| 500 m | 1.8e5 N/m | 29 ms | 1.0 m |
| 1,000 m | 8.8e4 N/m | 58 ms | 2.0 m |

A hanger is short, so it is a plain spring and its actuator moves a meter or two. That part of statements 4 and 8 is right: the hangers are fast and easy. The question is what they pull against. A hanger pulls the casing down and the force spreader cable up with the same force, and the force spreader cable has 4 kg on a meter. What holds it down is the anchor lines below it, and they answer a moving top with their wave resistance. So the force spreader cable goes up at (stress swing in the lines) / sqrt(E rho), which is the speed of a reel at the top of the lines. **The force spreader cable is the reel.** It rises by that speed times the time the pull lasts. In the chain, a piece of it on top of the line rose 343 m in the 10 s, as the formula says. Hangers that pull against the sled therefore do not save the reeling. They move it from a reel to the force spreader cable, which has to have that much room below the casing.

### 2. The size (FORMULA S6 and S7)

Lines that meet the sled's whole outward pull at the end of the heavy launch, 1.267 GN at 30 km/s. Even lines, their own weight not counted, which is the hand figures' way. "Swing" is the change of stress in the line when it pulls.

| Where the lines pull | Pull | Lasts at one place | Line, swing 12.5 GPa | Line, swing 2 GPa | Line, swing 1 GPa |
|---|---|---|---|---|---|
| Under the 10 km sled | 127 kN/m | 0.33 s | 12,060 kg/m | 75,400 kg/m | 150,800 kg/m |
| Zone of 100 km | 12.7 kN/m | 3.3 s | 1,206 kg/m | 7,540 kg/m | 15,080 kg/m |
| Zone of 400 km | 3.2 kN/m | 13 s | 302 kg/m | 1,885 kg/m | 3,770 kg/m |
| Zone of 1,000 km | 1.27 kN/m | 33 s | 121 kg/m | 754 kg/m | 1,508 kg/m |
| The whole ring | 28.5 N/m | hours | 2.7 kg/m | 17 kg/m | 34 kg/m |
| Reel at the top | | | 429 m/s, 543 GW | 69 m/s, 87 GW | 34 m/s, 43 GW |
| Reel on the ground, run ahead | | | 214 m/s, 136 GW | 34 m/s, 22 GW | 17 m/s, 11 GW |

The line masses are for each meter of ring all around the ring, because the sled passes every place. The hand figures (12,000, 1,240, 310, 124 and 2.8 kg/m) are confirmed for a swing of 12.5 GPa, within 3%. The reeling length at the top is the speed times the time the pull lasts: 14.3 km for the 1,000 km zone at 12.5 GPa, 2.3 km at 2 GPa, 1.1 km at 1 GPa.

**The line's own weight.** An even line from the ring to the ground already carries 10.5 GPa at its top from its own weight (Equation 11.1). It has 2 GPa left for a swing. A tapered line has more left, but a wave grows in stress as it runs down into the thin end. I did not work out the best taper for a line that carries a fast swing, and I take the real line as about twice the "12.5 GPa" column (S7, an estimate). The book's own trolley line is 0.151 kg for each newton it holds at the ground, against the 0.095 kg/N of that column.

**For scale.** The book's whole anchor system is about 5 kg for each meter of ring, and the casing is 12,000 kg/m. A zone of 1,000 km takes 121 to 754 kg/m of line (5 to 34 million tonnes around the ring), every kilogram of which hangs on the casing and takes 8.6 kg of cable to hold up (Section 11.1). And its reels have to run at 34 to 429 m/s with 22 to 543 GW, against the 416 GW of the launch itself.

**Around the whole ring** the pull changes over hours, and the lines act as springs. At a swing of 12.5 GPa that is 2.7 kg/m (574 lines of 15 mm, the hand figure's 580), 17.5 km of reeling over the launch at 1.5 m/s, and 2 GW at the end. At a swing of 2 GPa it is 17 kg/m, 2.8 km and 0.3 GW. This is the one use of lines against the sled's pull that has a modest size. What it buys is in item 3.

### 3. The launch with lines that pull down in a zone that travels with the sled (SIM, log `partC3_lines_pull_in_a_zone.txt`, figure `figC3_zone.png`)

The heavy launch of Part A item 2 again. Lines pull the casing down with the sled's whole outward pull, spread evenly over a zone that is centered on the sled and travels with it. Each piece of casing and cable then ends with no net kick, which is Section 7.7's rule applied to the cable. The zone acts while the sled pulls outward, from 7 km/s on. The references carry the planned movement with the zone in it. The holding lines of round 33 are 40.8 s late.

| Zone | Pull for each meter at the end | Gap error away from the sled: launch up to 10 min before the release | around the release | rest of the braking | Mean radius | Off-center at 30 km/s | Holding stations | LIMs |
|---|---|---|---|---|---|---|---|---|
| none (Part A, lines late) | | 3.0 mm | 28.6 mm | 15.9 mm | -5.7 to +39.1 m | 22.9 m | 1.5 MN | 1.605 N/m |
| 100 km | 12.7 kN/m | 2.3 mm | 0.7 mm | 1.7 mm | -2.7 to +1.7 m | 0.08 m | 0.22 MN | 0.66 N/m |
| 400 km | 3.2 kN/m | 2.3 mm | 7.1 mm | 4.1 mm | -2.7 to +1.7 m | 0.08 m | 0.22 MN | 0.66 N/m |
| 1,000 km | 1.27 kN/m | 2.3 mm | 22.3 mm | 12.3 mm | -2.7 to +1.7 m | 0.09 m | 0.22 MN | 0.66 N/m |
| the whole ring | 28.5 N/m | 3.0 mm | 28.4 mm | 14.0 mm | -2.7 to +1.7 m | 22.9 m | 0.61 MN | 1.605 N/m |

- **A zone takes the launch away from the ring.** With a zone the ring stands still: the mean radius stays within 2 m and the off-center shape is 8 cm at 30 km/s, where without it the ring moves by tens of meters. This is Paul's statement 2 working as he says.
- **For the gap during the launch it makes no difference.** The gap error away from the sled is 2.3 mm with any zone and 2.6 to 3.0 mm with none, right up to the last ten minutes. The ring that moves by tens of meters holds its gap as well as the ring that stands still, because the casing and the cable move together and the controllers know the movement ahead.
- **The zone's whole gain is at the release.** The lines let go of the spacecraft's share of the pull at the same moment as the sled does, so the ring feels no step in any shape longer than the zone. With a zone of 100 km the release is no event (0.7 mm). With 400 km it leaves 7 mm, with 1,000 km 22 mm, and with none 29 mm. The shapes shorter than the zone still feel the step.
- **Lines around the whole ring take out the mean radius and nothing else.** The off-center shape, the corner and the release are as in Part A. This is what the LIMs do in Part D, by other means.
- **The price is in item 2.** The 100 km zone that takes the release away costs 1,200 to 15,000 kg of line on every meter of ring, against a casing of 12,000 kg/m, and reels of 34 to 429 m/s. The 1,000 km zone, at 120 to 1,500 kg/m, still leaves 22 mm at the release.

**How the pull is made** makes no difference to the casing if the pull that arrives is the planned one: reels at the top, reels on the ground run 40.8 s ahead, or compensators on the hangers. What each takes is in items 1, 2 and 6. One thing does make a difference, and it is the reason the line had to be a wave and not a delay:

**Heavy lines brake the casing against the ground, and that makes the ring's shapes grow.** A line answers a moving top with its wave resistance. For the casing that is a brake fixed to the ground. Round 32 found that a brake fixed to the ground makes the shapes grow, and the riding brake of round 33 is there for that reason. The lines of round 33's 48 stations have a wave resistance of 0.03 N s/m^2 of ring, which is nothing. The lines of a 1,000 km zone at a swing of 2 GPa (754 kg/m) have 18.5 N s/m^2. In the last run of the log that resistance acts on the part of the casing's speed that is not planned. The 12-wave shape grows from 0.08 m to 2.9 m by the release and to 57 m when the sled has stopped, and the gap is lost. So heavy lines cannot simply hang from the casing with their reels on the ground. Their tops have to give way to the casing's own movement, which takes a reel or a compensator at the top that holds the commanded pull whatever the casing does. Statement 12's actuator near the top is needed for that reason, more than for the wait.

### 4. All the vertical anchor lines on the force spreader cable, none on the casing (SIM, log `partC4_lines_on_the_force_spreader_cable.txt`)

Round 33's hold of one standing spacecraft again, with the lines 40.8 s late. Each station's five lines end on a piece of the force spreader cable, and the piece hangs from the casing on hangers every 50 m. The piece is 125 km long (ASSUMED: the length over which five lines sag the book's cable as its own example sags it under one line), which is 500 t at 4 kg/m. Each hanger is sized for the 265 kN of the book's array and is 500 m long. The lines also pull with their wave resistance on the speed of their top.

| Lines attached to | Gap error away from the load | Casing off its plan | Pull change at a station | Force spreader cable moves against the casing |
|---|---|---|---|---|
| the casing (round 33) | 1.24 mm | 7.5 mm | 0.147 MN | |
| the force spreader cable | 1.24 mm | 7.5 mm | 0.150 MN | 3 mm |
| the same, hangers a tenth as stiff | 1.24 mm | 7.5 mm | 0.200 MN | 38 mm |

**The hold works the same.** The hangers under a station are a spring of 5e7 N/m, and the five lines below them are a spring of 630 N/m, so the hangers pass on whatever the lines do. The piece of force spreader cable moves 3 mm against the casing. Statement 5 is right.

What changes:

- **The lines' pull reaches the casing as an even load** over the length of the piece, through hundreds of hangers, and not at a few branch attachments of 30 m. That is the gain.
- **A hanger can only pull.** The hold needs the stations to ease their pull as well as raise it, by 0.15 to 1.5 MN in this round's runs. That works as long as the change stays inside what stands on the hangers: the weight of the piece (4 MN) and the standing pull of the five lines (6 to 11 MN). It does.
- **The force spreader cable has to be sized for the lines.** The book's is sized to spread one line's 2.26 MN over 25 km. A station of five lines pulls 11.3 MN, so it takes 125 km of that cable at the same sag, or a cable five times as strong.
- **Compensators on the hangers can then act for every line,** which is statement 4. For the holding lines there is nothing for them to do that the ground spools do not do.

### 5. The best use of the lines for a launch

**The best use is the one round 33 found for the factories: hold the long shapes of the ring about its planned movement, and do not pull against the sled.** The 48 stations of five 15 mm lines, with their spools on the ground, change their pull by 0.3 MN during the heavy launch and by 1.4 MN after the release (Part A), of the 11.3 MN they are built for. The second figure is their brake on the swing of the mean radius, and it is 4.2 MN with the stronger brake that late lines need (Part F).

Lines that pull against the sled are not needed for the gap during the launch (item 3: 2.3 mm with any zone, 2.6 to 3.0 mm with none). What they can buy is this:

- **The release.** A zone at the sled lets go of the spacecraft's share when the sled does, and the ring feels no step. That is the one moment where the ring model shows more than a few millimeters (29 mm at its coarse spacing, 4.6 mm at a quarter of the spacing, Part A item 4). To take it away the zone has to be about as short as the sled's own push is long: 1,200 kg/m of line and more, on every meter of the last stretch before the release. A zone of 1,000 km does not do it (22 mm in the same coarse model). I also ran lines that take up the spacecraft's 618 MN bit by bit over the last 2, 10 or 30 minutes in a zone of 1,000 km and let go at the release (log `partEASE_release_eased_by_lines.txt`): 22 mm in all three, as for the plain zone. They keep the LIMs inside their limit (0.2 to 1.1 N/m against 1.9) and halve the casing's departure from its plan, but the shapes shorter than the zone still feel the step.
- **A ring that stands still.** With a zone the ring does not move by tens of meters during a launch. Nothing in this round needs it to stand still.
- **The mean radius alone**, with lines around the whole ring: 574 lines of 15 mm at their full rating for the heaviest launch, twice that with their own weight. The LIMs do the same by slowing the cable (Part D).

**What it adds to the book's hardware:** nothing for the lines themselves. The stations, the lines and the spools are those of round 33. What is new is what the stations' controllers are given (the planned movement, with its rate) and one more term in what they do (a brake on the mean radius).

### 6. Statement 8 in particular: hangers that pull ahead of the sled, and the impulse followed to the ground (FORMULA S1, S5 and S6, log `partC1_what_a_line_can_do.txt`)

**The timing is not the limit.** A hanger of 300 m carries a change of pull in 17 ms, and its actuator moves 0.6 m for 1 GPa. Timed to the millisecond is enough: the sled moves 30 m in a millisecond.

**The impulse.** Every meter of track gets F / V from the sled (S1):

| Launch at its end | Pull | Speed over the casing | Impulse on each meter of track |
|---|---|---|---|
| Heavy, 30 km/s | 1,267 MN | 30.0 km/s | 42,230 N s |
| Crewed limit, 16.3 km/s in space | 303 MN | 15.8 km/s | 19,210 N s |
| Mars fast, 12.0 km/s in space | 127 MN | 11.5 km/s | 11,060 N s |

**Followed to the ground.** The hanger pulls the casing down and the force spreader cable up. The force spreader cable has 4 kg on a meter and is moving at the lines' wave speed for that pull within a fraction of a second: (stress swing in the lines) / sqrt(E rho), 34 m/s for each GPa. It keeps moving up at that speed for as long as the hangers pull. The lines carry the pull down as a wave. With a ground end that gives way (statement 12) the ground has the whole impulse 40.8 s after each hanger pulled, and nothing comes back. With a fixed ground end the wave comes back after 81.6 s and the lines ring.

**Sized three ways.**

| Sizing | Heavy launch | Crewed limit | Mars fast | Does it work |
|---|---|---|---|---|
| (a) By line cross-section: lines so that the force spreader cable rises no more than 10 / 100 / 1,000 m | 172,400 / 17,240 / 1,724 kg/m | 78,400 / 7,840 / 784 kg/m | 45,100 / 4,510 / 451 kg/m | It takes the impulse to the ground. The lines are the casing's own mass or more unless the force spreader cable may rise a kilometer. |
| (b) By mass in the force spreader cable, no line to the ground: mass that rises 10 / 100 / 1,000 m and is back after 3 / 10 / 32 s | 3,360 / 1,060 / 336 kg/m | 1,530 / 480 / 153 kg/m | 880 / 280 / 88 kg/m | No. The mass comes down again and the hangers have to catch it. The casing gets the impulse after all, a few seconds later. Nothing goes to the ground. |
| (c) By time: the pull spread over more than 81.6 s, so that the lines act as springs; here around the whole ring | 28.5 N/m, 2.7 kg/m, 17.5 km of reeling | 6.8 N/m, 0.6 kg/m | 2.9 N/m, 0.3 kg/m | It takes the impulse to the ground with small lines. It only takes out the mean radius (item 3). |

For (a) the rise does not depend on how the pull is timed. It is (impulse) / (wave resistance of the lines on a meter), whatever the hangers do. The stress swing does depend on it: for a rise of 1,000 m, 0.9 GPa if the pull lasts 33 s.

**Statements 11 and 12 in numbers**, for the heavy launch at its end and a zone of 1,000 km, where the pull lasts 33 s at any one place:

| Stress swing in the line | Line on each meter of ring | Around the ring | Reel at the top (or the force spreader cable's rise) | Reel on the ground, run ahead | Ground has the impulse |
|---|---|---|---|---|---|
| 12.5 GPa | 121 kg/m | 5.4 Mt | 429 m/s, 14.3 km, 543 GW | 214 m/s, 7.1 km in and out, 136 GW | 40.8 s after each pull |
| 2 GPa | 754 kg/m | 33.5 Mt | 69 m/s, 2.3 km, 87 GW | 34 m/s, 1.1 km in and out, 22 GW | 40.8 s after each pull |
| 1 GPa | 1,508 kg/m | 67 Mt | 34 m/s, 1.1 km, 43 GW | 17 m/s, 0.6 km in and out, 11 GW | 40.8 s after each pull |

The hand figures of 545 GW and 44 GW are confirmed (543 and 43).

**What a preload buys and costs (statement 11).** A line held at a standing pull can be eased as well as tightened, so it can act both ways about that pull. That is what the holding lines of round 33 already rely on. A preload does not make a line stiffer and does not change its wave resistance: the same reeling for the same change of pull, as the hand figure says. And a standing pull on the casing is weight for the cable. A preload of 28.5 N/m around the ring (enough to cancel the heavy launch's mean pull by easing it) is 0.03% of the casing's weight and costs 39 m of radius or 0.12 m/s of cable speed, which is nothing. A preload the size of a travelling zone, 1.3 to 13 kN/m all around the ring, is 1.3% to 13% more casing weight and that much more cable.

**Statement 13: the number and size of the anchor lines for the maximum launch.** The figure depends on what the lines are asked to do.

| What the lines are asked to do | Heaviest launch (5,000 t to 30 km/s) | Crewed limit (16.3 km/s) | Mars, fast (12 km/s) | Light (sled alone to 9.8 km/s) |
|---|---|---|---|---|
| Hold the ring about its planned movement (the best arrangement): 48 stations of five 15 mm lines, 240 lines, 0.8 kg/m | pull changes by 1.4 to 4.2 MN at a station, 13% to 37% of its rating, by how hard the mean radius is braked (SIM) | 0.3 to 1.0 MN (scaled from the heavy launch by the pull let go at the release) | 0.14 to 0.4 MN (scaled) | 0.26 MN (SIM) |
| And carry the launch's mean pull as springs, around the whole ring | 1,267 MN: 574 lines of 15 mm at full rating, 2.7 kg/m, 17.5 km of reeling | 303 MN: 137 lines | 127 MN: 57 lines | 29.5 MN: 13 lines |
| And take the launch off the ring in a zone of 1,000 km | 121 to 1,508 kg/m, reels of 34 to 429 m/s | 29 to 361 kg/m | 12 to 151 kg/m | 3 to 35 kg/m |

So the sentence for the book holds in this form: lines that are to carry a launch's pull have to be sized for the largest launch, and the size goes with that launch's pull at its release. With the best arrangement of this round the launch does not size the lines at all: the 240 lines of round 33's stations carry the heaviest launch at 13% to 37% of their rating. The combination that the brief asks about is this arrangement: Section 7.7's tracks pass the sled's pull to the cable, the cable carries it as the planned movement, and the lines hold the ring to that movement. If the slow part is to go down lines as well, it is the second row: 574 lines for the heaviest launch, real lines about twice that.

## Part D. The LIMs slow the cable during the heavy part of the launch

### 1. By formula (FORMULA S8, log `partD1_lims_slow_the_cable.txt`)

A cable that runs slower by dv presses outward less, by 2 m_c v_c dv / R for each meter. To take off what the sled adds, averaged around the ring, the cable has to slow by F R / (2 m_c v_c C): 0.117 m/s for the 1.267 GN at the end of the heavy launch.

- **The hand figures are confirmed.** The LIMs' 71 MN change the cable's speed by 0.176 m/s in 190 minutes, which is 42.8 N/m of outward pressure, and the end of the launch spread around the ring is 28.5 N/m.
- **The thrust it takes is nearly constant, about 50 MN.** It is (R / 2 v_c) x dF/dt, and at 416 GW the sled's pull rises at 2 P / R = 117.5 kN/s whatever its mass. So the LIMs push the cable back with P / v_c = 50 to 54 MN all through the launch, of the 71 MN they have. This fits.
- **The casing's share goes to the ground along the ring.** 50 to 71 MN on the reaction lines is 28 to 40 kN on each of the 1,779 lines that lean that way, which are built for 245 kN. The motor's own reaction comes on top (83.3 MN at the start, 14 MN at the end).
- **The stress hardly moves.** The cable's tension is 202 MN lower at the release, 0.03% of 683 GN, 3.7 MPa.
- **The release is a step that the LIMs cannot follow.** At the release the empty sled asks for a cable only 0.060 m/s slow, and the cable is 0.117 m/s slow. To make up the difference at 71 MN takes an hour. In that hour the ring is pulled outward too little, and the mean radius goes down instead of up.

| What the LIMs do | Mean radius during the launch | during the braking | after the sled has stopped | Cable back at its speed |
|---|---|---|---|---|
| Nothing (Part A) | -2.7 to +39.0 m | -5.6 to +39.1 m | -10.9 to +6.9 m | |
| Take off the whole mean pull until the release | -2.7 to +1.7 m | -33.8 to +0.2 m | -18.2 to +6.9 m | 29 min after the sled stops |
| Take off 75% of it | -2.7 to +9.9 m | -23.9 to +9.9 m | -9.1 to +5.4 m | 3 min before the sled stops |
| Take off 50% of it | -2.7 to +19.6 m | -16.6 to +19.6 m | -10.2 to +6.2 m | 8 min before the sled stops |

(Mean radius by the plan of S2, with the lines' brake of 30 N s/m^2 on it.) Taking off the whole pull trades +39 m before the release for -34 m after it. Taking off half keeps the ring within 20 m both ways. So the tool works on the mean radius, by formula, and the best use of it is to take off about half.

**What the LIMs cannot do.** They act on the whole cable at once. They take out the part of the sled's pull that is the same all around the ring. The corner at the sled and the shapes that travel with it are not touched.

### 2. On the ring (SIM, log `partD2_launch_with_lims.txt`, figure `figD2_lims.png`)

The heavy launch of Part A item 2 with the LIMs slowing the cable as in item 1. Their thrust is held within 71 MN, and the casing's share is carried to the ground along the ring.

| What the LIMs do | Mean radius, launch and braking | Cable tension | Gap error away from the sled: launch, and at the release | Off-center at 30 km/s | Line stations after the release |
|---|---|---|---|---|---|
| Nothing (Part A) | -5.6 to +39.1 m | -22 to +155 MN | 2.6 mm, 29 mm | 22.9 m | 1.42 MN |
| Take off the whole mean pull until the release | -33.8 to +1.7 m | -134 to +7 MN | 2.6 mm, 29 mm | 22.9 m | 1.32 MN |
| Take off 75% of it | -23.9 to +9.9 m | -95 to +39 MN | 2.6 mm, 29 mm | 22.9 m | 1.31 MN |

- **What it takes out is the mean radius, and the run gives the formula's figures.** With the whole pull taken off, the mean radius is +0.17 m at 30 km/s where it was +38.9 m.
- **What it leaves is everything else.** The off-center shape, the oval, the corner at the sled, the gap error and the release are the same to the last figure in all three runs. The LIMs push the whole cable at once and cannot tell one place on the ring from another.
- **After the release the cable is too slow,** and the mean radius goes down by as much as it would have gone up: -34 m with the whole pull taken off, -24 m with 75%. By the formula of item 1, 50% keeps it within 20 m both ways.
- **The return is more than the LIMs have.** In the hour after the release the program asks for 71 MN the other way while the LIMs' hold of the casing along the ring is also at its limit. Together that is 3.2 N/m, twice the 1.6 N/m the LIMs have. A real return would be slower, which only stretches the time the mean radius is off.

So statement 6 is right about what the LIMs can do and when the cable is brought back. It is a tool for the mean radius and the cable's stress. The round finds no need for it: the mean radius may move by 39 m, the stress by 0.02%, and the gap does not see either.

## Part E. A heavier cable at a lower working stress (FORMULA, log `partE_lower_working_stress.txt`)

Paul does not think this is necessary, and the runs of Part A agree with him. It is here so that the option has numbers. `ring_altitude.py` was called with arguments (`cable_mass_structural` and `cable_velocity` with the working stress and the momentum velocity that goes with it). No default was changed. The ring stands at 700 km and is spun up on its own angular momentum alone.

| Working stress | Build altitude | Cable with hardware | Ring | Cable speed | Tension | Momentum velocity | Short of orbital | T - mu v^2 |
|---|---|---|---|---|---|---|---|---|
| 12.5 GPa | 527.4 km | 103,569 kg/m | 5,140 Mt | 8,330.8 m/s | 683.0 GN | 7,412.2 m/s | 92.1 m/s | -158.7 GN |
| 10 GPa | 561.2 km | 125,898 kg/m | 6,133 Mt | 8,187.8 m/s | 677.7 GN | 7,430.4 m/s | 73.9 m/s | -152.3 GN |
| 7.5 GPa | 595.4 km | 162,943 kg/m | 7,780 Mt | 8,035.2 m/s | 671.7 GN | 7,448.6 m/s | 55.7 m/s | -145.6 GN |
| 5 GPa | 629.9 km | 236,737 kg/m | 11,062 Mt | 7,871.7 m/s | 664.9 GN | 7,467.0 m/s | 37.2 m/s | -138.7 GN |

The hand figures for the shortfall (92.1, 73.9, 55.7, 37.2 m/s) and the build altitudes (527, 561, 595, 630 km) are confirmed. The tension that the hoop's balance asks for with these masses and speeds is the stress times the cross-section in every row, which checks the table against round 33's R2.

**The shapes still grow at every stress.** With a bearing that copies fully (the gap held), growth for each 1,000 s:

| Working stress | 1 wave | 2 | 4 | 8 | 12 | 20 | 40 | 100 |
|---|---|---|---|---|---|---|---|---|
| 12.5 GPa | 1.00 | 1.48 | 1.81 | 2.22 | 2.68 | 3.77 | 6.86 | 16.7 |
| 10 GPa | 0.99 | 1.47 | 1.79 | 2.14 | 2.53 | 3.48 | 6.21 | 15.0 |
| 7.5 GPa | 0.98 | 1.46 | 1.77 | 2.06 | 2.37 | 3.15 | 5.47 | 13.0 |
| 5 GPa | 0.96 | 1.45 | 1.74 | 1.98 | 2.21 | 2.78 | 4.60 | 10.7 |

From 12.5 to 5 GPa the growth of the long shapes hardly changes (4% less at one wave) and that of the short ones falls by a third. No stress in this range brings the momentum velocity up to the orbital velocity. So the bearing that does not copy every move, and the lines, are needed at every one of them. A heavier cable at a lower stress does not remove either.

**What a heavier cable does buy is less movement.** The standing shape under one spacecraft, and the answer to the heavy launch at its end, by formula (S1 and S2):

| Working stress | One spacecraft: mean radius | off-center | corner | Launch at its end: mean radius | corner at the sled | off-center | height of the shape that travels |
|---|---|---|---|---|---|---|---|
| 12.5 GPa | -1.23 m | 9.7 m | 5.33 urad | +39.3 m | 7.61 urad | 19.4 m | 46.7 m |
| 10 GPa | -1.01 m | 8.3 m | 4.47 urad | +32.3 m | 6.38 urad | 16.3 m | 39.2 m |
| 7.5 GPa | -0.78 m | 6.7 m | 3.52 urad | +25.0 m | 5.02 urad | 12.9 m | 31.0 m |
| 5 GPa | -0.54 m | 4.8 m | 2.48 urad | +17.2 m | 3.53 urad | 9.1 m | 21.8 m |

A cable at 5 GPa is 2.3 times the mass of the present one and moves 44% as far under the same launch. The movement goes as one over the cable's mass, as it must: it is the cable's momentum that answers the push. Whether 22 m is better than 47 m is not a question the gap asks. In Part A the gap is held with the 47 m, because the casing and the cable make that movement together.

## A by-product: a load that comes on fast (SIM, log `partL_load_comes_on_fast.txt`, figure `figL_load_comes_on_fast.png`)

Round 33's second condition was that weight comes on and goes off over hours: 5 mm for six hours, 24 mm for one hour, and the gap lost for one minute. Round 33 moved the references to the standing shape as fast as the load came on, and said what would be needed in its place: references that carry the shape the ring has at each moment. The plan of this round is that. One spacecraft of 5,000 t, put on with its planned movement in the references:

| The spacecraft comes on over | Gap error away from the load | Near the load (coarse ring) | Line stations |
|---|---|---|---|
| 30 minutes | 1.2 mm | 4.3 mm | 0.14 MN |
| 10 minutes | 1.4 mm | 4.4 mm | 0.17 MN |
| 1 minute | 7.3 mm | 10.4 mm | 0.20 MN |
| 1 minute, and taken off again over 1 minute two hours later | 7.3 mm | 11.6 mm | 0.20 MN |
| 1 minute, round 33's way | over 1 m after 4 minutes, gap lost | | 14 MN |

So the condition "over hours" falls away. With the planned movement a spacecraft can come onto the ring or leave it in a minute. The release of a spacecraft from a sled is this same case at 30 km/s and with 618 MN, and Part A shows it. Every run of this round puts its loads on in 30 minutes in this way.

## Part F. Put together: a day (SIM, log `partF_a_day.txt`, figure `figF_a_day.png`)

The best arrangement this round finds is Part A's, with the lines 40.8 s late as spools on the ground make them. Six spacecraft of 5,000 t stand at even places. Seven heavy launches start from the same place, one every 3.43 hours, which is Chapter 10's count for a day with one launch under way at a time. Each loaded sled comes onto the starting place 3.5 to 3 hours before its launch. Each empty sled is braked, stops 0.56 of a lap on, stands 10 minutes and is taken off over 30 minutes. Its way back is not followed. A launch with its braking takes 4.8 hours, so each launch starts while the sled before it is still being braked. The plan of the day is the sum of the plans of the seven launches, the seven arrivals and the six spacecraft.

The lines' brake on the mean radius is 100 N s/m^2 in this run, round 33's value, for the reason given below.

| Launch | Gap error away from sleds and spacecraft: its launch up to 10 min before its release | around its release | from then to the start of the next | Line stations | Mean radius | Mean radius off its plan | Other shapes off their plan |
|---|---|---|---|---|---|---|---|
| 1 | 3.5 mm | 21.6 mm | 22.1 mm | 4.15 MN | -10.0 to +28.9 m | 0.31 m | 4 mm |
| 2 | 20.4 mm | 26.1 mm | 25.4 mm | 4.14 MN | -4.5 to +28.9 m | 0.50 m | 7 mm |
| 3 | 22.8 mm | 28.0 mm | 31.4 mm | 4.15 MN | -4.5 to +28.9 m | 0.49 m | 7 mm |
| 4 | 20.5 mm | 22.6 mm | 23.8 mm | 4.14 MN | -4.5 to +28.9 m | 0.49 m | 8 mm |
| 5 | 20.2 mm | 26.0 mm | 23.7 mm | 4.14 MN | -4.5 to +28.9 m | 0.49 m | 6 mm |
| 6 | 21.4 mm | 30.3 mm | 34.5 mm | 4.17 MN | -4.5 to +28.9 m | 0.49 m | 9 mm |
| 7 | 23.6 mm | 31.8 mm | 27.1 mm | 4.16 MN | -4.3 to +31.4 m | 0.49 m | 10 mm |
| 3 h after the last sled has stopped | 8.4 mm | | | 0.11 MN | | | |

- **Nothing builds up from launch to launch.** From the second launch on every launch gives the same figures as the one before: the same mean radius, the same 4.15 MN at the stations, the mean radius 0.49 m off its plan, every other shape on its plan to a centimeter. Energy and angular momentum balance over the day (4e6 J left over of 1.29e20 J).
- **What stays through the day is the residue of the releases, at the coarse ring's size.** In the first launch the gap error is 3.5 mm until its release. From then on it is 20 to 34 mm, because each launch starts while the ripple of the release before it is still there, and the ring model's bearing damps that ripple over many hours. It does not grow: 20.4, 22.8, 20.5, 20.2, 21.4 and 23.6 mm before the six later releases. The size is the figure of the 720-mass ring at a release, which is six times smaller on the ring of 2,880 masses (Part A item 4). A day on the finer ring was not run, so this part gives "nothing builds up" and does not give the level.
- **The stations pull 4.15 MN at each release,** 37% of what five 15 mm lines are built for, and nothing between releases. That is the price of the stronger brake. The LIMs' hold along the ring is at its limit for a few minutes at each release.

**The brake on the mean radius has to be stronger than the lines are late** (FORMULA S4, and the first day run, log `partF_a_day_brake30.txt`). I first ran this day with the 30 N s/m^2 of Parts A to D. The mean radius then drifts off its plan from launch to launch: 0.14 m after the first, 0.45 m after the fourth, 1.9 m after the seventh, 3.2 m three hours later, and the station pulls climb from 1.7 to 3.2 MN. Every other shape stays on its plan in that run too. The cause is the lines' own weak spring: it arrives 40.8 s late, and a late spring pushes with the swing, like a brake of the wrong sign of (1 N/m^2) x (40.8 s) = 41 N s/m^2. A brake of 30 leaves the mean radius' swing growing slowly, and a brake of 100 does not. Any brake well above 41 would do, and one between 41 and 100 would pull less than 4 MN. In the single launches of Parts A to D the drift is 0.3 m and does not change their figures.

## The hand figures of the book session, confirmed or corrected

| Hand figure | This round | Verdict |
|---|---|---|
| One heavy launch gives the ring 7.0e12 N s outward | 6.63e12 N s for the launch, and 1.74e12 N s more for the braking of the empty sled, 8.38e12 N s in all (FORMULA S1) | Corrected. Round 33 took 416 GW from the start and left the braking out. The empty sled still pulls with 649 MN when the braking starts. |
| One standing spacecraft gives 3.4e12 N s inward in a day | 3.42e12 N s | Confirmed |
| So one heavy launch is about two days of one spacecraft's weight | 1.9 days for the launch, 2.45 days with the braking | Confirmed for the launch itself |
| The pull at the end of the heavy launch is about 1.27 GN | 1.267 GN | Confirmed |
| A 15 mm line at 12.5 GPa carries 2.2 MN; 1.27 GN is about 580 lines | 2.21 MN; 574 lines | Confirmed |
| Lines under the 10 km sled only: 127 kN/m, about 12,000 kg/m of line | 126.7 kN/m, 12,060 kg/m | Confirmed (even line, own weight not counted) |
| Zones: 13 kN/m and 1,240 kg/m over 100 km; 3.3 kN/m and 310 kg/m over 400 km; 1.3 kN/m and 124 kg/m over 1,000 km; 29 N/m and 2.8 kg/m over the whole ring | 12.7 and 1,206; 3.17 and 302; 1.27 and 121; 28.5 and 2.7 | Confirmed within 4%. A real line carries itself as well and is about twice as heavy (S7). |
| The pair moves meanwhile by F Z / (8 M U^2): 0.09, 0.37, 0.9 m, about 41 m for the whole ring | 0.095, 0.38, 0.95 m with m_c U^2 + m_k V^2 - T in place of M U^2 (S1). For the whole ring the formula does not apply: lines around the whole ring take out the mean radius and leave the shape that travels with the sled, which spans 47 m by formula (Part E) and 57 m in the run (Part A). | Confirmed for the zones, corrected for the whole ring |
| A 700 km line at 12.5 GPa is stretched by 17.5 km | 17.5 km | Confirmed |
| A hanger of 300 m: spring 2.9e5 N/m for a 15 mm line, travel time 17 ms | 2.95e5 N/m, 17.5 ms | Confirmed |
| The LIMs at 71 MN change the cable's speed by 0.18 m/s in 190 minutes, 43 N/m; the end of the launch spread around the ring is 29 N/m | 0.176 m/s, 42.8 N/m, 28.5 N/m | Confirmed |
| Shortfall of the momentum velocity 92.1, 73.9, 55.7, 37.2 m/s at 12.5, 10, 7.5, 5 GPa; build altitudes 527, 561, 595, 630 km | the same, from `ring_altitude.py` | Confirmed |
| A reel at the top raises the pull at once by Z u; 2.9e7 Pa for each m/s; 1 GPa takes 34 m/s, 12.5 GPa takes 429 m/s; 545 GW at 12.5 GPa, 44 GW at 1 GPa with lines 12.5 times heavier | 2.915e7 Pa s/m; 34.3 and 429 m/s; 543 and 43 GW; and a chain of masses and springs gives the same pull at once (SIM) | Confirmed |
| A ground end that absorbs the wave cannot hold a steady pull; a fixed ground end holds one as a spring | The chain shows both (SIM, Part C item 1) | Confirmed |
| A preload does not change a line's spring or its wave resistance; a standing preload is a standing load for the cable | S5; 28.5 N/m of preload costs 39 m of radius | Confirmed |
| A 100 t craft at 11 km/s over the casing pulls about 1 MN, half the rating of one 15 mm line; the size problem belongs to the extreme launch | 1.08 MN. Pulls at release from Chapter 10's own launches: 29.5 MN for the sled alone at 9.8 km/s, 127 MN for 5,000 t to Mars at 12 km/s, 303 MN at the crewed limit, 1,267 MN for the design launch | Confirmed |
| Withdrawn: "the force spreader cable rises 5.7 km with 300 kg/m of lines" | The rise is (impulse) / (wave resistance) = 5.7 km for 300 kg/m whatever the timing, and the stress in those lines stays inside 12.5 GPa only if the pull lasts 13 s or more (a zone of 400 km or more). So the figure stands for a long zone and fails for a short one. | The withdrawal is right for a pull under the sled only |

## What is not shown

In the order in which I think they matter.

1. **The gap just behind the sled, in a model that has both the sled and the plan.** The fine straight model has the 10 km sled and the real bearing, and it holds 1.2 mm at the spacecraft. Behind the sled it loses 0.1 to 0.3 m at 30 km/s, as in round 33, because its predicted path is not the ring's plan, and the simple correction of this round takes off only a tenth (Part B item 3). The ring model has the plan and holds 2 to 4 mm near the sled at its finest spacing, but its sled is 185 km wide and its bearing 300 times softer than the real one. A straight model with the plan of S2 as its reference is what would join them. Until it is built, "the gap is held behind the sled" rests on the ring model alone.
2. **The gap error at the release of the heaviest launch, as a final figure.** The ring model's figure falls with the spacing of its masses (29 mm at 62 km, 8.7 mm at 31 km, 4.6 mm at 15 km) and has not settled. The wave that the plan sends toward the sled before the release (Part A item 3) was not run in the fine model.
3. **The motor's push along the ring** (83.3 MN and less, Section 11.6) is not in the ring runs. Only the push along the radius is.
4. **A plan that is corrected while the launch goes.** The plan is fixed ahead. With the sled 1% heavier than planned the gap error at the release is 44 mm in the coarse ring, with a launch that is 1 s late 96 mm. The tracks measure the sled's pull as it passes, so the plan could be corrected, and that was not built.
5. **A plan that leans less steeply into the release.** The plan of this round is the one that needs no force from the lines. Its last minutes ask the LIMs' hold along the ring for 1.9 N/m, against the 1.605 N/m they have. A plan that lets the lines do part of the work would be gentler. It was not built.
6. **The track's own periods.** The ring model's masses made a false ripple because the sled crossed them in step with the cable's short waves (S9). The real track has periods too, the 25 m of a compensation coil and the 500 m of a LIM site. Whether they matter is a question for the fine model.
7. **The force spreader cable along the ring.** Part C item 4 has it as a piece under each line station. Its own waves along the ring, its sag between hangers and its tension were not modelled.
8. **The best taper of a line that carries a fast swing** (S7). The factor of two on the line masses is an estimate.
9. **The empty sled's way back.** In Part F each empty sled is taken off where it stopped. A sled that drives back to the loading station is one more moving load, a light and slow one.
10. **A launch westward, with the cable.** Every run launches eastward, against the cable, as Chapter 10 does. A sled that runs with the cable at 6 to 11 km/s over the casing would keep step with the cable's own waves. Not looked at.
11. **The open points of round 33 that this round did not touch:** the cable across its fibers (now with the sled passing at 38.8 km/s), the casing's truss, and how the casing's height is measured all around the ring.

## The assumed figures and their sweeps

| Assumed figure | Used | Swept over | What moved |
|---|---|---|---|
| Spread of the sled's push, the loads and the stations' pulls in the ring model | bell curve, 185 km | a point; 93 km; 1,440 and 2,880 masses at 185 km | gap error away from the sled: lost; 140 mm; 2.6 mm at 720 masses, 1.0 mm at 1,440, 0.44 mm at 2,880 (A, item 4; S9) |
| Ring model: masses, step, bearing stiffness | 720, 0.08 s, 3e4 N/m^2 | 1,440 masses; 0.05 s; 6e4 N/m^2 | only the number of masses moves the gap error (A, item 4) |
| LIMs' hold along the ring | 1.605 N/m | 5 N/m | asks for 1.9 N/m at the release; gap error unchanged |
| How well the plan knows the sled | exactly | 1% and 5% heavier; 1 s late | 44 and 181 mm at the release; 96 mm (A, item 2) |
| Lines: when the pull arrives | at once | 40.8 s late | same gap error; mean radius 0.3 m off its plan after the release |
| Lines' brake on the mean radius | 30 N s/m^2; 100 in the last run of Part F | 10, 100, 300 (FORMULA); 30 and 100 over a day with late lines (SIM) | swing gone after 6.4 h, 2.1 h, 0.6 h, 0.2 h; station pull after the release 0.5, 1.3, 3.7, 7.1 MN. With lines 40.8 s late it has to be more than 41 N s/m^2 (F) |
| The loaded sled comes onto its place | 3.5 to 3 h before the launch, over 30 min | loads over 60 s, 10 min, 30 min (part on fast loads) | gap error away from the load 7.3, 1.4, 1.2 mm |
| Zone of lines | none | 100, 400, 1,000 km, whole ring | C, item 3 |
| Stress swing in the zone's lines | | 12.5, 2, 1 GPa | line mass, reel speed and power (C, item 2) |
| Line's own weight and taper | not counted | factor of about 2 (estimate, S7) | line masses |
| Hanger length (the book does not fix it) | 500 m | 100, 300, 500, 1,000 m | spring and travel time only (C, item 1) |
| Piece of force spreader cable under a line station | 125 km, 500 t | hangers a tenth as stiff | station pull 0.15 to 0.20 MN; the piece moves 3 to 38 mm against the casing (C, item 4) |
| Share of the sled's mean pull the LIMs take off | none | 100%, 75%, 50% | mean radius (D) |
| Working stress of the cable | 12.5 GPa | 10, 7.5, 5 GPa | E |
| The empty sled after it has stopped (Part F) | stands 10 min, taken off over 30 min | not swept | |
| Light launch | the sled alone to 9.8 km/s (Chapter 10) | by formula: Mars 12 km/s, crewed 16.3 km/s | pull at release 29.5, 127, 303 MN |

## Book checks

Reported, not edited.

1. **Section 10.2 uses the wave speed of a cable at rest.** It gives 2,568 m/s, a time of 4.8 hours for a wave to go around the ring, and a fundamental at 0.058 mHz, and asks whether a sled's waves could come back to the sled in phase. The cable runs past the casing at 8,847 m/s. A bend then travels over the casing at 6,280 to 11,400 m/s, always westward, and goes around in 65 to 118 minutes. A sled that is launched eastward never meets its own waves from behind. What a launch leaves is the shape that travels with the sled (Part A), and it is known ahead.
2. **The book has no figure for a launch's pull on the ring as a whole.** Section 7.7 and Table 7.6 give the pull on the tracks under the spacecraft, and Section 11.6 gives the push along the ring (3.1e11 N s). Along the radius the heavy launch pulls with 1.27 GN at the end and gives 8.4e12 N s with its braking, 27 times the impulse along the ring. The ring answers with +39 m of mean radius, 23 m off-center, and 155 MN more tension (0.023%).
3. **The empty sled still pulls with 649 MN when its braking starts,** and the braking takes 97 minutes ("about an hour and a half" in Chapter 10). Table 7.6 ends at the release. The tracks have to carry the empty sled's 65 kN/m through the braking as well, which is inside what they carry in the launch.
4. **"Seven such launches fit in a day" (Chapter 10)** means that each launch starts while the sled of the one before is still being braked: a launch with its braking takes 287 minutes, and seven a day are 206 minutes apart. Part F runs it that way.
5. **Chapter 10's launch figures are confirmed by the formula of S1:** 189.9 minutes and 222,266 km (5.00 laps) for the heavy launch, 7.8 minutes and 1,698 km for the empty sled to the orbital velocity, 11.7 minutes and 3,628 km to 9.8 km/s.
6. **Section 11.4 says the vertical anchor lines meet the casing directly, through their branches.** Statement 5 would hang them from the force spreader cable. The book's force spreader cable (28 MN, 54 mm) is sized to spread one line's 2.26 MN over 25 km with 500 m of sag. A station of five lines pulls 11.3 MN.
7. **The LIMs' 71 MN is 1.6 N/m of hold along the ring.** At the release of the heavy launch the plan of this round asks for 1.9 N/m for a few minutes.
8. From round 33, still open: Section 7.7 puts the spacecraft on 100 m of sled, Chapters 10 and 16 on 124 m.
