# Round 47, Part D and Part E item 2: the spread release, on equal terms

16 December 2026. Brief: `Vol_III\Claude_Code_instructions_round47_closed_floor_and_spread_release_2026-12-15.md`. By Paul's instruction of 16 December only its Part D and its Part E item 2 were carried out. Parts A, B and C (the closed floor) and the other items of Part E were not, and nothing here speaks for them. Report only: nothing in the book was edited, no existing tool was changed, and no default of a tool was changed.

Every result is marked SIM (a run in time of round 35's fine model of the release), FORMULA (a closed formula, derived or cited, or a figure worked from SIM runs by a stated rule) or ASSUMED. Every outside figure was looked up on an opened page and is cited, or is marked NOT FOUND.

## The plain answer

**The verdict of Part E item 2 is the second of the three: a spread widens the tolerance in time, and it costs this.** It is a narrow gain, and the cost is more in new ways to fail than in weight.

**How much it widens it.** The measure is how late the craft's hold may open before the gap of the casing's bearing on the cable is 15 mm from its plan, which is where the bearing's protection acts. Within the 7.6 s after the release that a run covers:

| The release | The hold may be late by |
|---|---|
| At once, the tracks on the clock | 2.9 ms |
| At once, with one trigger (the tracks following the craft), which is what the book has | 14.8 ms |
| Spread over 1 s | 30 ms |
| Spread over 3 s | 97 ms |

So against the planned release with one trigger and two holds, a spread over 1 s doubles the tolerance in time, and a spread over 3 s makes it six and a half times as wide. A longer run shows the slow part of the error still growing at 17 s. By then the figure for 1 s has come down to about 25 ms and the figure for 3 s to about 65 ms [FORMULA]. Where that growth stops was not run.

**What it costs.** For 1 s: 21 m of line paid out, brakes that take 3.2 GJ at up to 5.7 GW, 1.9 t of carbon and 3.2 t of line. For 3 s: 185 m, 28.6 GJ at up to 17 GW, 17.5 t of carbon and 24 t of line. That is 0.06% and 0.48% of the loaded sled, so the weight is small. The brake is the cost. No opened source has a carbon brake that takes gigawatts for one to three seconds. Its spool and clamp are not designed, and it is marked speculative here.

**What it does not help.** A hold that does not open at all: 479 mm at once, 386 mm with a spread over 1 s, 290 mm over 3 s. The spread only gets there later. A craft whose mass is off: 3% gives 14 mm at once, 12 mm with 1 s and 9 mm with 3 s, all still growing when the run ends.

**What it adds.** Each spool is a new thing that can fail, and the single faults that were run are of the size of what the spread saves. One line of eight parting as a spread over 1 s begins: 39 mm. Every brake fading by 30%: 28 to 30 mm. One spool sticking: 8.5 to 14 mm. None of these exists for a release at once.

**For the planned release a spread is not needed, but it is not worse either.** On equal terms, with the reference made for the same smooth fall of the pull as the craft's, a planned spread leaves 0.02 mm near the release, which is what the model leaves with no release at all. The planned release at once leaves 0.44 mm. Both are far under 15 mm.

**Two things in round 44 Part F do not stand as written.**

- Its 0.89 mm for the planned release is not at the release. It sits at the far end of the model's 400 km stretch of track. When the stretch is made longer, the same places have 0.01 mm. The release itself leaves 0.44 mm. Round 44's spread rows (4.6 and 1.5 mm) were that far end and a reference made in steps.
- Its tolerance of 4.7 ms for 15 mm at once (tracks on the clock) was read on a straight line between two runs. A run at 3 ms has 15.3 mm. The tolerance is 2.9 ms.

**My reading.** Keep the release at once, with one trigger and two holds, as the book has it. Keep the lines as the locked second hold, and keep them tight, with their share of the load on them, all through the launch. Do not add the spread for the ring's sake: it buys tolerance against a hold that is 15 to 100 ms late, which one trigger already keeps to about 10 mm, and it pays with faults of 10 to 40 mm that the release at once does not have. If a spread is ever wanted for the spacecraft's sake (item 7), a short one does most of what a spread can do for a stiff craft, and 0.3 s asks a tenth of the energy and of the line that 1 s asks.

### What is where, and what pushes on what

**On the sled.** The spacecraft, held down by a main hold and by lines. At the release the sled is at 30 km/s over the casing, and the craft is pulled outward, away from the Earth, with 12.6 g: 618 MN. The sled passes that pull through its bearing to the casing.

**On the casing.** The casing rides on the cable through its own bearing, with a gap of 100 mm. As the craft passes, it pushes each meter of casing outward. The compensation tracks of that bearing pull the same meter back toward the cable by the same amount, so the gap does not feel the craft. "Gap error" in this report is how far that gap is from what the plan has for it. The bearing's protection acts at 15 mm.

**The plan.** The release is planned 30 to 45 minutes ahead (round 35). The plan has three parts that have to agree in time. One is when the craft's hold opens. One is when the tracks stop pulling for the craft. The third is the reference, which is the path the casing is held to. The reference already has the ring's answer to the loss of the craft's pull in it.

**A spread.** The lines are on spools with brakes. In place of letting the whole 618 MN go at one moment, the brakes let the pull fall evenly to nothing over 0.3 to 10 s, while the craft draws line off the spools. The plan, the tracks and the reference are then made for that fall.

### The brief's questions, in its words

"The reference and the pull made the same way ... first show the size of the mismatch by itself." Item 1. Nearly all of round 44's 4.6 mm for 1 s was the mismatch. On equal terms a planned spread over 0.3, 1, 3 or 10 s leaves 0.02 mm near the release.

"Spreads that begin 10 ms, 100 ms, 1 s late and the same early ... beside round 44's rows for at once (30.8, 108, 497 mm)." Item 2. Spread over 1 s: 5.0, 48 and 349 mm. Spread over 3 s: 1.6, 15 and 129 mm. Early is late with the sign turned, shown by two runs.

"The book session's hand reasoning (1% of the pull out of step for 1 s, under 6 mm) to be confirmed or corrected." Confirmed: 4.96 mm in the run against 5.7 mm by the rule.

"The tolerance in time for each spread, beside at once (about 1 and 5 ms)." Item 3. For 5 mm and 15 mm: at once 0.9 and 2.9 ms (not 1.4 and 4.7), with a spread over 1 s 10 and 30 ms, over 3 s 32 and 97 ms.

"What a spread does not help." Item 4: a hold that does not open, and the craft's mass.

"The lines as both second hold and spread." Item 5, the fault table.

"The hardware for 1 s and 3 s ... the lines leave with the spacecraft and never touch the track." Item 6.

"What the spacecraft feels." Item 7.

"A plain verdict, one of three." The second: it widens the tolerance in time by the figures above, and it costs the spools, their brakes and their faults.

### What waits for Paul

1. **Whether a spread is wanted at all.** My reading is no, for the ring. The book's "one trigger" and "held twice" (Section 10.2) stand.
2. **One clause for Section 10.2:** the lines have to be tight, carrying their share, for the second hold to work. Slack lines that catch the craft give 71 mm.
3. **Whether the book says how tight the trigger has to be.** With one trigger it is about 15 ms for 15 mm. The book's "within about a hundredth of a second" agrees.
4. **Whether a short spread is wanted for the spacecraft's sake.** That needs the craft's own frequencies, which nobody has.

### What I got wrong in this round, and what it corrects in round 44

- My first spread runs came out worse than the release at once (0.92, 1.00 and 1.42 mm against 0.89 mm). I took the cause to be the tracks' plan, which I had made as a straight fall along the track, and I rebuilt it as the exact mean of releases at once. That changed the runs by a hundred-thousandth of a millimeter. The real cause was the far end of the model's stretch (item 1). The exact plan is kept, because it is right, but it was not the fault.
- Round 44 Part F item 1: the 0.89 mm, and the 0.83 and 0.82 mm "at the spacecraft" and "along the sled", are the model's far end. The release leaves 0.44 mm.
- Round 44 Part F item 3(b): "a spread is not shown to do better than the planned release at once" came from the mismatch and the far end. On equal terms a planned spread leaves less than the release at once. And "a spread over seconds does not help" is too strong: it does not help the planned release, a hold that never opens or the mass, but it does widen the tolerance in time.
- Round 44 Part F item 2: the tolerance of 4.7 ms at once is 2.9 ms. Its 1.4 ms for 5 mm is 0.9 ms.
- Round 44 Part F item 3(d), the release in parts by adding up (0.88 mm for one release down to 0.21 mm for eight parts), was added up from a field that had the far end in it. Those figures were not redone here.

### How this round was done

**The model** is round 35's fine model of the release, as round 44 Part F used it. It has 400 km of casing and cable in 20 m pieces, and the sled passes at 30 km/s with round 44's carried sled. The time step is 0.8 ms, and a run goes from 3.2 s before the planned moment to 7.6 s after it. It is used through a copy that is patched when the tool runs (`release_y` in `tools/round47_spread_release.py`), so `tools/round35_plan.py` is unchanged. The patch gives the hold, the plan and the reference each its own course in time (D1 to D3).

**Checks.** The patched copy gives round 44's own runs again to the digit: 0.89 mm planned, 30.76 mm for 10 ms late, 10.50 mm for the same with the tracks following, and 4.62 mm for round 44's spread over 1 s with its stepped reference. The smooth reference of a spread agrees with the mean of 100 releases made one after another to 0.02 to 0.05 mm on about 2 m. A run with no release at all leaves 0.03 mm. One early run against its late twin, and one 5% run against the 3% run, show that the model is linear in what is out of step.

**The runs.** 52 runs of 8 to 60 minutes each, about six hours of the machine with three at a time. The error is kept at every place along the track every 0.1 s, and its largest value every 4 ms. Four runs are on a longer stretch (700 km, 17 s after the planned moment) to tell the release from the model's far end and to follow a late hold for longer.

**What was cut for time, and why it is safe.** The brief asks for early holds as well as late ones, and for masses off by 1, 3 and 5%. The model is linear in what is out of step. So an early hold is a late one with the sign turned, and 1% and 5% follow from 3%. Two early runs and one 5% run were made as the proof, and the other cases are given by that rule and marked. Thirty-five cases that were first set up were not run; they are listed under "What was not run".

## Part D. The spread release, on equal terms

Logs: `runs/round47_logs/partD_spread_release.txt` (every table below), `partCHK_checks.txt`, and the runs in `runs/round47_logs/drun/`.

### 1. The reference and the pull made the same way

SIM. Log: `partD_spread_release.txt`, item 1; checks in `partCHK_checks.txt`.

**What was wrong with round 44's two spread runs.** In them the craft's pull fell smoothly, and the reference, the path the casing is held to, was made in steps of 0.2 s. A reference made in steps differs from the smooth one by up to 6.19 mm for a spread over 1 s and 1.98 mm for 3 s (FORMULA D2, `partCHK_checks.txt`). So those runs showed the mismatch, not the spread.

**How it is made here.** The reference of a spread release is worked exactly (D2): it is the mean of the references of releases at once through the spread, each at its own moment and its own place on the track, and that mean has a closed form. Against the mean of 100 releases made one after another it differs by 0.02 to 0.05 mm on a reference about 2 m in size. The tracks' plan is made the same way (D1): each meter of casing is given the share of the craft's push that it will really get.

**The size of the mismatch by itself.** The same spread over 1 s and the same plan for the tracks, with only the reference changed:

| Spread over 1 s, the reference made | Largest gap error away from the model's far end | Mark |
|---|---|---|
| In steps of 0.2 s (round 44's own run, and this tool's run of the same) | 4.59 mm | SIM |
| In steps of 0.1 s | 0.78 mm | SIM |
| Smooth | 0.02 mm | SIM |
| In five equal parts, with the craft let go in the same five parts ("both in the same steps") | 0.17 mm | SIM |

So nearly all of round 44's 4.6 mm for a spread over 1 s was the mismatch.

**Where the 0.89 mm of the planned release is.** This is a finding about the model that changes how every small figure of round 44 Part F is read. Round 44 has 0.89 mm as the largest gap error of the planned release at once, and this round's first spread runs had 0.92, 1.00 and 1.42 mm for spreads over 0.3, 1 and 3 s, which looked worse than at once. The runs keep the error at every place along the track, so it can be said where those figures are:

| Largest gap error within 7.6 s, by place along the track (km from the place of release; the sled runs toward the lower figures) | 240 to 200 km ahead | 200 to 150 km ahead | 150 to 100 km ahead | 100 to 20 km ahead | Within 20 km | 20 to 130 km behind |
|---|---|---|---|---|---|---|
| At once, 400 km of track in the model (its far end 240 km ahead) | 0.81 mm | 0.88 mm | 0.33 mm | 0.01 mm | 0.44 mm | 0.34 mm |
| Spread over 3 s, the same track | 1.23 mm | 1.42 mm | 0.12 mm | 0.01 mm | 0.01 mm | 0.02 mm |
| No release at all (the sled keeps its craft and the plan has it so) | 0.01 mm | 0.01 mm | 0.01 mm | 0.01 mm | 0.01 mm | 0.02 mm |
| At once, 700 km of track in the model (its far end 526 km ahead) | 0.01 mm | 0.01 mm | 0.01 mm | 0.01 mm | 0.44 mm | 0.34 mm |
| Spread over 3 s, 700 km of track | 0.01 mm | 0.01 mm | 0.01 mm | 0.01 mm | 0.01 mm | 0.02 mm |

All SIM. The 0.8 to 1.4 mm sits in the last 100 km before the far end of the model's stretch of track. When the stretch is made longer, the same places have 0.01 mm, and the error moves out to the new far end (0.51 mm there within 7.6 s). With no release at all there is nothing at the far end. So it is what the model's end does with the release's part of the reference: the reference is worked for a ring with no end, and the model's stretch has one, where the cable comes in. It is not at the release, and the real ring has no such end. A spread puts a larger reference at that end, because part of the craft's pull is let go nearer to it, which is why the spreads looked worse there.

Round 44's 0.89 mm, and its 0.83 and 0.82 mm "at the spacecraft" and "along the sled", are this far end, which the sled reaches late in the run. The figure for the release itself is 0.44 mm, round 44's "within 5 km of the place of release".

**The table: planned releases on equal terms.**

| The planned release | Largest gap error away from the model's far end | At the model's far end (not the release) | Largest anywhere in the run | Mark |
|---|---|---|---|---|
| At once | 0.44 mm | 0.88 mm | 0.89 mm | SIM |
| Spread over 0.3 s | 0.02 mm | 0.91 mm | 0.92 mm | SIM |
| Spread over 1 s | 0.02 mm | 1.00 mm | 1.00 mm | SIM |
| Spread over 3 s | 0.02 mm | 1.42 mm | 1.42 mm | SIM |
| No release at all | 0.02 mm | 0.01 mm | 0.03 mm | SIM |
| At once, 700 km of track, within 7.6 s | 0.44 mm | 0.51 mm | 0.51 mm | SIM |
| Spread over 3 s, 700 km of track, within 7.6 s | 0.02 mm | 0.51 mm | 0.51 mm | SIM |
| Spread over 10 s, 700 km of track, within 7.6 s | 0.02 mm | 0.89 mm | 0.89 mm | SIM |

"Away from the far end" is every place more than 150 km from the far end of the model's stretch. A spread over 10 s is still going on at 7.6 s, so its long run is also read to 17 s: it leaves 0.02 mm or less from 130 km behind the planned place to 226 km ahead of it, and 0.06 mm from there to 326 km ahead. Beyond that is what the far end has left by then, which reaches about 200 km in after 17 s (1.48 mm at the most). The 0.02 mm of the spreads is what the model leaves with no release at all, so a smooth spread with its own reference adds nothing that the model can show. At once, the release leaves 0.44 mm, half a second after it, within 20 km of the place.

**By adding up.** Round 43 got 0.57 and 0.24 mm for spreads over 1 and 3 s by adding up releases at once. Done again here with each part at its own place, a tenth of a second apart, it gives 0.21 mm for 1 s and 0.07 mm for 3 s away from the far end, and 0.57 and 0.24 mm at the far end (FORMULA on the SIM field). So round 43's two figures were the model's far end. The runs of their own have 0.02 mm away from it. Adding up in parts a tenth of a second apart is a release in ten or thirty parts, each of which leaves its own small mark 3 km from the next, and a smooth spread leaves none.

**What this settles.** On equal terms, a planned spread is gentler than the planned release at once: 0.02 mm against 0.44 mm. Both are far under the 15 mm at which the bearing's protection acts, so for the planned release the spread is not needed. Round 44's sentence, "a spread is not shown to do better than the planned release at once", came from the mismatch and from the model's far end, and does not stand as a comparison. Its conclusion, that the spread is not needed for the planned release, does.

### 2. A spread that is mistimed

SIM. Each cell is a run of its own. The plan, the tracks and the reference are for the planned moment, and the craft's hold comes late.

Two cases are run, as round 44 ran them for the release at once. "On the clock": the compensation tracks keep the planned moment, so the craft pushes on casing that the tracks are no longer pulling for. "Tracks follow": the tracks take the craft's push from what is really on the sled, so they stay in step with the craft, and only the reference, the path the casing is held to, is on the clock.

**Largest gap error anywhere within 7.6 s after the planned moment** (in brackets: when it first passes the 15 mm at which the bearing's protection acts, in seconds after the planned moment):

| The hold is late by | At once, on the clock | At once, tracks follow | Spread over 1 s, on the clock | Spread over 1 s, tracks follow | Spread over 3 s, on the clock | Spread over 3 s, tracks follow |
|---|---|---|---|---|---|---|
| 3 ms | 15.3 mm (0.04 s) | | | | | |
| 10 ms | 30.8 mm (0.02 s) | 10.5 mm (never) | 4.96 mm (never) | 4.92 mm (never) | 1.59 mm (never) | 1.56 mm (never) |
| 30 ms | | | 14.8 mm (never) | | 4.74 mm (never) | |
| 100 ms | 108 mm (0.02 s) | 95 mm (0.04 s) | 48.5 mm (1.7 s) | 49.1 mm (1.6 s) | 15.4 mm (7.4 s) | 15.5 mm (7.3 s) |
| 300 ms | | | | | 43.3 mm | |
| 1 s | 497 mm (0.02 s) | 555 mm | 349 mm (0.6 s) | 385 mm | 129 mm (1.3 s) | 144 mm (0.2 s) |
| 10 ms early | 30.7 mm | | | | | |
| 100 ms early | | | 49.4 mm (1.6 s) | | | |

The rows for 10 ms, 100 ms and 1 s at once are round 44's own runs (30.8, 108 and 497 mm), and this round's tool gives the 10 ms ones again to the digit. The far end of the model's stretch (item 1) is in the spreads' runs too, 1.0 mm for 1 s and 1.4 mm for 3 s. It is at another place and does not add to these figures: with the planned run taken away from each mistimed run, the mistiming by itself leaves 4.93 mm and 1.59 mm at 10 ms.

**Early is late with the sign turned.** A hold that opens early by a time puts the same pull out of step, with the other sign, a little earlier and a little farther back along the track. Two runs are the proof: 30.7 mm against 30.8 mm at once for 10 ms, and 49.4 mm against 48.5 mm for a spread over 1 s and 100 ms. The other early cases the brief asks for were not run for that reason. They are the late figures.

**What a spread changes, and what it leaves.** A hold that is late by a time d leaves the craft's whole pull on the sled for d longer than the plan has it. That is the same whatever the spread: the same push, 618 MN for d, lands on the casing without the tracks' pull to match it. What the spread changes is where it lands. At once, all of it lands on the 300 m of casing that the craft passes in 10 ms, and that casing is pushed 30.8 mm out of place within 0.04 s. With a spread over 1 s it is laid along 30 km of track, a hundredth of the pull at each place, and with 3 s along 90 km. So the sharp local error goes, in proportion to the length of the spread. What is left is slow: the cable and the casing along those 30 or 90 km drift off the plan together, by 4.9 mm in 7.6 s for 10 ms on a spread over 1 s, and the drift is still growing when the run ends.

| How the error of a hold 10 ms late grows, largest in each stretch of time | 0 to 0.1 s | 0.1 to 0.5 s | 0.5 to 1 s | 1 to 2 s | 2 to 4 s | 4 to 6 s | 6 to 7.6 s |
|---|---|---|---|---|---|---|---|
| At once, on the clock | 30.8 mm | 17.0 mm | 16.0 mm | 14.9 mm | 12.9 mm | 10.1 mm | 9.3 mm |
| At once, tracks follow | 2.6 mm | 10.5 mm | 10.5 mm | 9.5 mm | 8.6 mm | 7.6 mm | 7.3 mm |
| Spread over 1 s, on the clock | 0.4 mm | 0.6 mm | 1.1 mm | 1.8 mm | 2.9 mm | 3.9 mm | 5.0 mm |

All SIM. At once the error is largest at once and then falls toward about 9 mm. With the spread it starts at nothing and climbs toward the same kind of figure from below. **After 7.6 s.** One run was made on a longer stretch of track and followed for 17 s: the release at once with the hold 10 ms late (SIM). From it the same lateness on a spread is worked by adding up (FORMULA D10: the mean of that run begun at each tenth of a second through the spread). That rule reads high, 6.3 mm where the spread's own run has 4.9 mm at 7.6 s, because it adds up in parts and not smoothly. What 10 ms of lateness adds, at its largest in each stretch of time:

| | 0.1 to 1 s | 1 to 2 s | 2 to 4 s | 4 to 7.6 s | 7.6 to 10 s | 10 to 13 s | 13 to 17 s |
|---|---|---|---|---|---|---|---|
| At once (SIM; its 30.8 mm is in the first 0.1 s) | 16.9 mm | 15.2 mm | 13.2 mm | 10.3 mm | 10.4 mm | 11.5 mm | 12.5 mm |
| Spread over 1 s (FORMULA D10) | 2.5 mm | 3.1 mm | 4.0 mm | 6.3 mm | 6.6 mm | 7.1 mm | 7.5 mm |
| Spread over 3 s (FORMULA D10) | 0.8 mm | 1.0 mm | 1.3 mm | 2.0 mm | 2.4 mm | 2.8 mm | 3.0 mm |

So the slow part goes on growing after the 7.6 s of a run, and slowly. At 17 s it is 1.2 times its figure at 7.6 s for a spread over 1 s and 1.5 times for a spread over 3 s. At once it has turned up again, from 10 mm to 12.5 mm. None of the three has stopped at 17 s. Where they stop was NOT RUN: the model's stretch of track ends there.

**The tracks following the craft make no difference to a spread.** At once, following takes 30.8 mm down to 10.5 mm, because it removes the sharp local part. With a spread the sharp part is already gone, and the two columns agree to a few hundredths of a millimeter.

**The book session's hand reasoning.** It was that a spread over 1 s which begins 10 ms late leaves 1% of the pull out of step for one second, and that this is under 6 mm by round 44's rule of adding. By that rule it is 5.7 mm: 1% of the 479 mm of a hold that does not open, with the planned 0.89 mm. The run of its own has 4.96 mm. So the hand reasoning is confirmed, and it is on the cautious side by an eighth. It holds for the 7.6 s of a run, as the rule it rests on does.

### 3. The tolerance in time

FORMULA on the SIM runs of item 2: read on a straight line between the two runs on either side.

| The release | Hold late by this much for 5 mm | For 15 mm | The runs it is read between |
|---|---|---|---|
| At once, the tracks on the clock | 0.9 ms | 2.9 ms | 0, 3, 10 ms |
| At once, the tracks following the craft | 4.3 ms | 14.8 ms | 0, 10, 100 ms |
| Spread over 1 s, either way | 10 ms | 30 ms | 10, 30, 100 ms |
| Spread over 3 s, either way | 32 ms | 97 ms | 10, 30, 100, 300 ms |

At 30 km/s, 1 ms is 30 m of track. All of these are for the largest gap error within 7.6 s of the planned moment. By 17 s the slow part has grown (item 2), and the two spreads' figures for 15 mm come down to about 25 ms and 65 ms [FORMULA: the figures above over 1.2 and 1.5].

**A correction to round 44.** Round 44 had 1.4 ms for 5 mm and 4.7 ms for 15 mm at once, and the brief has "about 1 and 5 ms". Those were read on a straight line from the planned run to the run at 10 ms. A run at 3 ms now lies between them, and it has 15.3 mm already. The error of a late release at once does not grow in a straight line with the lateness: it grows fast at first. So at once the tolerance for 15 mm is 2.9 ms, not 4.7 ms.

**What a spread buys.** The tolerance in time grows with the length of the spread, by about 10 ms for 5 mm and 30 ms for 15 mm for each second of spread. A spread over 1 s widens it ten times against the release at once with the tracks on the clock, and a spread over 3 s thirty-three times. Against the release at once with the tracks following the craft, which round 44 recommended as "one trigger", it is two times for 1 s and six and a half times for 3 s.

### 4. What a spread does not help

SIM, with three rows by proportion (FORMULA D9) as marked. Largest gap error anywhere within 7.6 s after the planned moment.

| | At once | Spread over 1 s | Spread over 3 s |
|---|---|---|---|
| **The hold does not open at all** | 479 mm (round 44's run) | 386 mm | 290 mm |
| It passes 15 mm at | 0.02 s | 0.62 s | 1.25 s |
| **A share of the craft stays on the sled,** the plan being for all of it to go: 1% | 4.8 mm (by proportion) | 3.8 mm (by proportion) | 2.9 mm (by proportion) |
| 3% | 14.4 mm | 11.6 mm | 8.7 mm |
| 5% | 23.9 mm (by proportion) | 19.3 mm (SIM; 19.2 by proportion) | 14.4 mm (by proportion) |
| **The craft's mass off:** the tracks follow the real load, and the release's part of the reference is made for a craft 1% heavier | 4.7 mm (by proportion) | 3.8 mm (by proportion) | 2.9 mm (by proportion) |
| 3% heavier | 14.1 mm | 11.6 mm | 8.7 mm |
| 5% heavier | 23.4 mm (by proportion) | 19.2 mm (by proportion) | 14.4 mm (by proportion) |

The model is linear in what is out of step, so 1% and 5% follow from the 3% runs. One 5% run was made as the proof: 19.28 mm in the run, 19.20 mm by proportion.

**A hold that does not open.** The plan takes the tracks' pull and the reference away while the craft stays. In the end the whole of the craft's pull is out of step, whatever the spread. A spread only gets there later, by half its length on the average, and that is all the smaller figures show. They are all still growing when the run ends. A spread does not help here in any way that matters.

**The craft's mass.** A share of the craft that stays, or a craft that is heavier than the plan has it, is a pull that the plan does not have, for good. A spread lays the start of that error along 30 or 90 km of track in place of one place, and within 7.6 s that shows as 0.8 and 0.6 of the figure at once. These too are still growing at the end of the run. Read for the 15 mm of the bearing's protection within 7.6 s, the craft's mass may be off by 3.1% at once, 3.9% with a spread over 1 s and 5.2% over 3 s. Round 44 had 2.9% at once.

So for the mass the round 44 ruling stands with or without a spread: the craft's mass has to be known to a percent, from the sled's own bearing during the launch.

### 5. The lines as both the second hold and the spread

SIM for the gap, FORMULA D5 for what each fault does to the pull on the sled.

**The arrangement.** The craft is held to the sled by a main hold and by 8 lines [ASSUMED], each line on its own spool with its own brake. Until the trigger the spools are locked: the lines are the second hold of round 44 Part F. At the trigger the main hold opens and the spools begin to pay out against their brakes, so the pull on the sled falls evenly to nothing over the spread. The yarn is the book's: 500 GPa modulus [the book's assumption], 12.5 GPa working stress, 25 GPa strength. The lines together are sized for 1.5 times the craft's pull, so a line at its full share carries 8.3 GPa and parts at three times its full share.

Largest gap error anywhere within 7.6 s after the planned moment. The tracks are on the clock unless a row says otherwise.

| Fault | Spread over 1 s | Spread over 3 s | What happens |
|---|---|---|---|
| **The main hold opens 1 s early,** the lines already sharing the load | nothing | nothing | The lines carry the craft, and the pull on the sled does not change (FORMULA) |
| The main hold opens 1 s early, the lines carrying nothing until then, with no damping (run with the planned release at once: the spread does not come into it) | 70.8 mm, over 15 mm within 0.02 s of the opening | the same | The craft drops onto the lines and swings on them at 6.1 Hz. The pull on the sled swings between nothing and twice the craft's, and the lines stretch 83 mm (FORMULA D5) |
| **The main hold opens late:** 10 ms | 4.96 mm | 1.59 mm | Item 2: the spread begins late |
| 100 ms | 48.5 mm, over 15 mm at 1.7 s | 15.4 mm, over 15 mm at 7.4 s | Item 2 |
| **The main hold does not open** | 386 mm | 290 mm | Item 4: the spread never begins |
| **One spool of 8 sticks** at a tenth of its travel | 14.0 mm | not run | It sticks at 0.46 s with 7.1 m of line out, the craft leaving at 13 m/s. Its line takes the load, and parts 22 ms later. The other seven go on |
| At half of its travel | 8.5 mm | 9.7 mm | 1 s: sticks at 0.79 s with 15.3 m out, the craft leaving at 39 m/s; the line parts 18 ms later. 3 s: at 2.38 s with 98 m out, at 117 m/s; parts 39 ms later |
| At nine tenths of its travel | 9.5 mm | not run | It sticks at 0.97 s with 23.5 m out, the craft leaving at 58 m/s; the line parts 20 ms later |
| **One line of 8 parts** as the spread begins | 39.4 mm, over 15 mm at 1.2 s | not run | An eighth of the craft's pull is let go at once, up to a second before the plan lets it go |
| Half way through | 11.5 mm | 20.6 mm, over 15 mm at 5.1 s | The same, for the half that was left |
| **Every brake fades,** 30% less pull by the end | 30.3 mm, over 15 mm at 3.1 s | 27.8 mm, over 15 mm at 4.1 s | The pull falls faster than the plan has it |
| The same, the tracks following the craft | 30.2 mm | not run | Following does not help: the error is against the reference |

For comparison, the release at once with one hold: 10 ms late is 30.8 mm with the tracks on the clock and 10.5 mm with the tracks following the craft, and a hold that does not open is 479 mm.

**What the table shows.**

- **As the second hold, the lines do what round 44 said,** if they share the load with the main hold from the start. A main hold that opens early then changes nothing. Lines that are slack until they are needed are a different thing: the craft drops onto them and the pull swings from nothing to twice its size six times a second. So the lines have to be tight, with their share of the load on them, all through the launch.
- **A stuck spool is the mildest fault,** 8.5 to 14 mm. The line of a stuck spool parts within 18 to 39 ms, because the craft is leaving at tens of meters a second and the line cannot stretch that far. A stuck spool therefore becomes a parted line, with a short pulse of extra pull before it.
- **A parted line is worse the earlier it parts:** 39 mm at the start of a spread over 1 s. An eighth of the craft's pull is then let go at once. More lines make this smaller in proportion: with 16 lines it would be about half [FORMULA, by proportion; not run].
- **Brakes that fade by 30% give 28 to 30 mm.** Carbon discs change their friction as they heat (0.31 to 0.37 from stop to stop for one disc [K2]). So the brakes cannot be set and left. Each clamp has to be driven to hold its line's measured pull to a few percent, through one to three seconds in which the brake takes gigawatts. That control is NOT DESIGNED.
- **Every fault of the spread but the stuck spool passes or nearly passes the 15 mm** at which the bearing's protection acts, and none of these faults exists for a release at once.

**The spools add ways to fail that the locked lines do not have.** A locked line holds or parts. A spool that pays out can also stick, run free, or pay out at the wrong rate, and there are eight of them. The runs above are single faults. Two at once were not run.

### 6. The hardware for 1 s and 3 s

FORMULA (D7, with round 43's Q8), on looked-up figures. Nothing here is a design.

**What is where.** The spools sit on the sled. Each holds a line whose other end is fixed to the spacecraft. While a spool is locked, its line holds the craft down against the 12.6 g that would carry it outward off the sled. When the spools let go, the craft pulls line off them, and each spool's brake holds back with a force that falls evenly to nothing over the spread. At the end of the spread the brake's force is nothing and the line's end runs off the spool. The lines leave with the spacecraft and never touch the track. The spools, their brakes and the heat in the brakes stay on the sled.

The craft's pull is 618 MN, and its acceleration away from the sled at the release is 123.6 m/s² (12.6 g).

| | Spread over 1 s | Spread over 3 s | Mark |
|---|---|---|---|
| Line paid out, a T² / 6 | 21 m | 185 m | FORMULA |
| The craft's speed away from the sled at the end, a T / 2 | 62 m/s | 185 m/s | FORMULA |
| Energy the brakes take, F a T² / 24 | 3.2 GJ | 28.6 GJ | FORMULA |
| Their highest power, (2/27) F a T, two thirds of the way through | 5.7 GW | 17.0 GW | FORMULA |
| Carbon in the brakes at 1.64 MJ/kg [K1] | 1.9 t (243 kg on each of 8 spools) | 17.5 t (2,184 kg on each) | FORMULA on a looked-up figure |
| The carbon's temperature afterward, from 298 K | about 1,350 K | about 1,350 K | FORMULA; graphite's table [K3] stands in for the brake's carbon [ASSUMED] |
| The same with twice the carbon | 3.9 t, about 906 K | 34.9 t, about 906 K | FORMULA |
| The lines: 742 cm² in all, 126 kg on each meter | 26 m, 3.2 t | 190 m, 24.0 t | FORMULA; 5 m of line to begin with [ASSUMED] |
| The lines as a share of the 5,000 t craft they leave with | 0.06% | 0.48% | FORMULA |
| A spool of 1.0 m radius [ASSUMED]: turns paid out, and the last turn's speed | 3.3 turns, 590 turns a minute | 29.5 turns, 1,771 turns a minute | FORMULA |
| What the sled carries back, beside the spools | 1.9 t of carbon holding 3.2 GJ | 17.5 t of carbon holding 28.6 GJ | FORMULA |
| Heat to shed in the 91 minutes of the coast and the braking | 0.58 MW, 13 m² of carbon face at 1,000 K | 5.25 MW, 116 m² | FORMULA; emissivity 0.8 [ASSUMED, not looked up] |
| Carbon and lines against the loaded sled of 8,656 t | 5.2 t, 0.06% | 41.5 t, 0.48% | FORMULA |

**The line on its spool.** Each of the 8 lines is 93 cm² of yarn. So that it can lie on a spool of 1 m radius with a bending strain of 0.5% [ASSUMED: a fifth of the yarn's working strain], it is a band 10 mm thick and 0.93 m wide.

**The brake at rest.** Locked, a spool holds 77 MN m. The friction of carbon brake discs at rest was looked up for three discs: 0.22, 0.25 and 0.37 [K2]. So the discs have to be pressed together with 2.7 to 4.5 times the friction force they give.

**What is not known.** The spool, its shaft, the clamp that presses the discs and the discs themselves are NOT DESIGNED, and their mass is NOT KNOWN. The 1.64 MJ/kg is the limit for an aircraft's carbon brake that is used again [K1]. An aircraft's brake takes its energy in tens of seconds. This one takes it in 1 to 3 s, at 5.7 to 17 GW, and no opened source says what a carbon disc does at that rate. The specific heat of a brake's carbon and the highest temperature it is allowed were NOT FOUND on an opened page. So the carbon's mass is a lowest figure, and it is [SPECULATIVE] that a brake of this kind can be built at all.

### 7. What the spacecraft feels

FORMULA (D6).

On the sled every part of the spacecraft is pressed or stretched by 12.6 g. When that load goes, each part springs back and then rings at its own frequency. How far it swings afterward depends on how quickly the load went, set against the part's own period.

The swing afterward, as a share of how far the part was bent under the full load:

| The part rings at | 0.2 Hz | 0.5 Hz | 1 Hz | 2 Hz | 5 Hz | 10 Hz | 20 Hz |
|---|---|---|---|---|---|---|---|
| Let go at once | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 |
| Over 0.3 s, at the most | 1.000 | 1.000 | 1.000 | 0.531 | 0.212 | 0.106 | 0.053 |
| Over 1 s, at the most | 1.000 | 0.637 | 0.318 | 0.159 | 0.064 | 0.032 | 0.016 |
| Over 3 s, at the most | 0.531 | 0.212 | 0.106 | 0.053 | 0.021 | 0.011 | 0.005 |

The swing is |sin(π f T)| / (π f T). It is nothing when the spread is a whole number of the part's periods. A design cannot count on that, so the table has the envelope, 1 / (π f T), and never more than 1.

Check: for a load put on over 1.25 periods the formula gives a largest deflection of 1.180 times the steady one. A worked solution that was looked up has 1.18 [K4].

**In plain words.** Let go at once, each part swings as far the other way as it was bent. A cradle that was pressed by 12.6 g is pulled by as much on the rebound, less whatever its damping takes. A part that rings at 5 Hz or faster swings a fifth as far after a spread of 0.3 s, and a sixteenth as far after 1 s. A part that rings slower than about 0.3 Hz gets little from even 3 s.

**What is not known.** The craft's own frequencies are NOT KNOWN, because no craft has been designed. My reasoning, and not a result: a craft that is launched at 12.6 g has to be stiff, which puts its parts toward the right of the table, where a short spread already does most of what a spread can do.

**A crewed launch.** NASA divides its limits for a crew into sustained accelerations (longer than 0.5 s) and transient ones (0.5 s and shorter) [K5]. A limit on how fast an acceleration may change, or on a sudden loss of it, was NOT FOUND in the brief that was opened. A crewed launch is at 3 g, not 12.6 g. No figure is given here.

## Part E item 2. The verdict on the spread

The brief asks for one of three: a spread adds nothing to the planned release with one trigger and two holds; it widens the tolerance in time by this much and costs this; or it does harm, and how.

**It is the second: a spread widens the tolerance in time.** The first is ruled out by item 3, and the third is not the whole of it, though item 5 shows the harm it can do.

**By how much.** For a gap error of 15 mm within 7.6 s, the hold may be late by 2.9 ms at once with the tracks on the clock, 14.8 ms at once with one trigger, 30 ms with a spread over 1 s, and 97 ms with a spread over 3 s. For 5 mm the figures are 0.9, 4.3, 10 and 32 ms. Against the release the book has, one trigger and two holds, that is twice the tolerance for 1 s and six and a half times for 3 s. These are for the 7.6 s of a run. At 17 s the slow part has grown by a fifth for 1 s and by half for 3 s (item 2), which brings the two spreads to about 25 and 65 ms, and it has not stopped growing.

**What it costs.**

| | Spread over 1 s | Spread over 3 s |
|---|---|---|
| Carbon in the brakes, and line | 1.9 t and 3.2 t | 17.5 t and 24.0 t |
| Share of the loaded sled | 0.06% | 0.48% |
| What the brakes take | 3.2 GJ at up to 5.7 GW | 28.6 GJ at up to 17.0 GW |
| The craft's speed away from the sled when the lines run off | 62 m/s | 185 m/s |
| New single faults, largest gap error | a line parting at the start 39 mm; brakes fading 30% 30 mm; a stuck spool 8.5 to 14 mm | a line parting half way 21 mm; brakes fading 30% 28 mm; a stuck spool 10 mm |
| What it leaves as it was | a hold that does not open (386 mm); the craft's mass (3.9% for 15 mm, against 3.1%) | a hold that does not open (290 mm); the mass (5.2%) |

**Why I would not add it.** What the spread protects against is a hold that opens 15 to 100 ms late or early. With one trigger a hold that is 10 ms late leaves about 10 mm, which is under the 15 mm. How closely a real release mechanism keeps its moment was NOT LOOKED UP. What the spread brings in exchange is eight spools whose brakes have to follow a plan to a few percent while they take gigawatts, and whose single failures give 10 to 40 mm. So it trades a fault that one trigger keeps small for several that are larger. The tolerance it buys is real. I do not think it is worth its faults, for the ring.

**What stays from Paul's lines.** As the second hold, locked and tight, they are half a tonne, they take no power, and they make an early release need two failures. That part of round 44's reading stands, with the one addition that the lines have to carry their share of the load from the start.

## What was not run, and what is not shown

1. **Parts A, B and C of the brief, and Part E items other than item 2.** By Paul's instruction.
2. **Cases set up and not run,** for the machine's time: 35 in all. Holds that open early, other than the two proof runs (the late figures stand for them). Masses off by 1% and 5%, other than the one proof run (by proportion from 3%). A reference in steps of 0.05 s for 1 s and in steps of 0.2 s for 3 s, and 3 s in 15 parts (round 44's own 3 s run stands for the second). For a spread over 3 s: a spool sticking at a tenth and at nine tenths of its travel, a line parting as the spread begins, brakes fading with the tracks following. Brakes fading by 10%. The slack lines with a tenth of critical damping. The full list is in `runs/round47_logs/_not_run_cases.json`.
3. **Anything after 7.6 s,** except in the four long runs. Every slow error in items 2, 4 and 5 is still growing when its run ends.
4. **The ring as a whole.** The model is a stretch of 400 or 700 km. Round 35's ring model has 1 to 2.5 mm around the ring for the planned release at once. What a spread or a mistimed release does around the whole ring was not run.
5. **Two faults at once,** a spool that runs free, a brake that grabs, and a main hold that opens early onto a spread already begun.
6. **The spool, its brake and its control as a design.** Item 6 is formulas on looked-up figures.
7. **The spacecraft as a structure.** Item 7 is the formula for one part that rings at one frequency.
8. **A crewed release at 3 g,** and releases at other speeds. Every run is the design launch: 5,000 t at 30 km/s.
9. **Round 44's release in parts** (its item 3(d)) was not redone without the model's far end.

## Every assumed figure

| Figure | Value | What it does |
|---|---|---|
| Lines and spools | 8 | A parted line or a stuck spool is an eighth of the pull. In proportion for another number |
| The lines' margin | 1.5 times the craft's pull at the book's 12.5 GPa (round 44) | A line parts at three times its share; sets the 742 cm2 and 126 kg on a meter |
| The yarn's modulus | 500 GPa (the book's own assumption, Chapter 3) | How fast a stuck line parts (18 to 39 ms), and the 6.1 Hz of the slack lines |
| Line between a spool and the craft before the release | 5 m (round 44) | The same two figures, and 0.6 t of line |
| No brake makes up for a lost line | | The pull is seven eighths of the plan after a line parts |
| All brakes fade alike, evenly to the end | 30% | The fade rows |
| Damping of the slack lines | none | The 71 mm row |
| Graphite's heat content stands in for a brake's carbon | NIST-JANAF | The brake's 1,350 K |
| A spool's radius, and the bending strain of the line on it | 1.0 m, 0.5% | The band 10 mm thick and 0.93 m wide; turns and turns a minute |
| Emissivity of the hot carbon | 0.8, not looked up | The 13 and 116 m2 to shed the heat |
| The far end of the model's stretch is counted apart | the last 150 km | Which figure is "away from the far end" in item 1 |
| The model is linear in what is out of step | shown by two runs | Early from late, and 1% and 5% from 3% |

## Book checks (reported, nothing edited)

1. **`Vol_III_Ch10.md`, Section 10.2:** "In simulation, a release that is prepared in this way passes with less than a millimeter of error in the gap at the sled and 1 to 2.5 mm around the ring." It stands. The figure at the sled is 0.44 mm, half a second after the release and within 20 km of its place. Round 44's 0.89 mm, which is where "less than a millimeter" came from, is the far end of the model's stretch and not the release.
2. **Section 10.2:** "a release mechanism that opens a hundredth of a second late in this way leaves 31 mm of error in the gap" and "The same delay then leaves about 10 mm." Both stand (30.8 and 10.5 mm, and this round's tool gives them again).
3. **Section 10.2:** "Even so, the release has to come within about a hundredth of a second of the moment in the plan". It stands for one trigger: 15 mm is reached at 14.8 ms. Without one trigger it is 2.9 ms, not the 4.7 ms of round 44. If the book gives a figure for the tracks on the clock anywhere, it should be about 3 ms.
4. **Section 10.2:** "a set of carbon nanotube lines holds it to the sled, on spools that stay locked until the release. If the mechanism lets go early, the lines keep the spacecraft on the sled, and nothing reaches the ring." This holds if the lines carry their share of the load from the start. Lines that are slack until the mechanism lets go catch the craft with a swing from nothing to twice its pull, and that gives 71 mm. A clause that the lines are kept tight would cover it.
5. **Section 10.2:** "within 8 seconds it is larger than the gap itself" for a release that does not come. It stands: 479 mm in 7.6 s against a gap of 100 mm. With a spread in the plan it would be 386 mm (1 s) or 290 mm (3 s).
6. **Section 10.2:** "The spacecraft's share of the outward pull goes at once, and at 30 km/s that share is 618 MN." The 618 MN is the figure used here. "At once" stands as the design. The book does not mention a spread, and by this round's reading it need not.
7. **Chapter 3, Sections 3.2 and 3.9:** the yarn's 25 GPa, 12.5 GPa, 1,700 kg/m3 and 500 GPa are used as the book has them. The book says the modulus is an assumption about a yarn that does not yet exist; the 18 to 39 ms in which a stuck line parts rest on it.

## References

The words read on each opened page are in `runs/round47_logs/lookup_release.md`.

[K1] Bok, L. D., "Engineering report. Part 3: NASA lightweight wheel and brake sub-system. Lightweight brake development", B. F. Goodrich, NASA-CR-134130, October 1973, NASA Technical Reports Server 19740004393. Looked up in round 44 (`runs/round44_logs/lookup_cryo.md`, block C16): 1.64 MJ/kg for a carbon heat sink that is used again.

[K2] Zhao, D., Cui, H., Liu, J., Cheng, H., Guo, Q., Gao, P., Li, R., Li, Q., Hou, W., "A High-Efficiency Technology for Manufacturing Aircraft Carbon Brake Discs with Stable Friction Performance", Coatings 12 (6), 768 (2022), DOI 10.3390/coatings12060768. https://www.mdpi.com/2079-6412/12/6/768 . And, opened in part: Agarwal, N., Rangamani, A., Bhavsar, K., Virnodkar, S. S., Fernandes, A. A. A., Chadha, U., Srivastava, D., Patterson, A. E., Rajasekharan, V., "An overview of carbon-carbon composite materials and their applications", Frontiers in Materials 11, 1374034 (2024), DOI 10.3389/fmats.2024.1374034.

[K3] NIST-JANAF Thermochemical Tables, NIST Standard Reference Database 13, table "Carbon (C)", reference state (graphite), March 1978, DOI 10.18434/T42S31. https://janaf.nist.gov/tables/C-002.html

[K4] Massachusetts Institute of Technology, course 1.581, "Solutions for Homework #3 (Fall 2001)", Problem 1. https://stuff.mit.edu/afs/athena/course/1/1.581/www/hw/Hw3_Sol.pdf

[K5] NASA Office of the Chief Health and Medical Officer, "NASA-STD-3001 Technical Brief: Occupant Protection", OCHMO-TB-024, Rev D, 13 March 2025. https://www.nasa.gov/sites/default/files/atoms/files/acceleration_technical_brief_ochmo.pdf

[K6] The book, read only: `Vol_III/book/Vol_III_Ch03.md`, Sections 3.2 and 3.9 (the yarn), and `Vol_III_Ch10.md`, Section 10.2 (the release).

NOT FOUND, and what rests on each. The specific heat of a carbon brake material and the highest temperature it is allowed: the brake's temperature in item 6 is worked from graphite instead. A limit on how fast a crew's acceleration may change: one sentence in item 7, with no figure. Byrne's review of carbon brake materials was refused by the publisher's page, and nothing is taken from it.

From the repository: rounds 35, 43 and 44 (their reports in `docs/`, their tools in `tools/`).

## Files

All under `C:\Users\Paul\Documents\Claude2\localbrain\Python\orbitalring\`.

- This report: `docs/round47_closed_floor_and_spread_release_2026-12.md`. Formulas: `docs/round47_derivations_2026-12.md` (D1 to D10).
- Tool: `tools/round47_spread_release.py`, parts CHK (the checks), DRUN (the runs: about six hours with three at a time, and kept) and D (every table of Part D from the kept runs, in a few seconds).
- Logs, not in git: `runs/round47_logs/`. `partD_spread_release.txt` and `partD.json`, `partCHK_checks.txt`, the kept runs in `drun/`, the consoles `_console_drun*.txt`, the lookups in `lookup_release.md`, and the list `_not_run_cases.json`. `drun_first_try/` and `drun_window/` hold the first runs, which are not used: the first with the straight plan, the second in a format that kept only 150 km each way around the sled.
- Nothing in `Vol_III\book\` was edited, and no existing tool or default was changed.
