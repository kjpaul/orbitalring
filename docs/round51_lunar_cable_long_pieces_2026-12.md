# Round 51: a broken lunar cable as long pieces, and what it does to the other lunar rings

Report for Paul, 17 December 2026. Brief: `Vol_III/Claude_Code_instructions_round51_lunar_cable_long_pieces_2026-12-16.md`. Tools: `tools/round51_chain.py`, `tools/round51_lunar_cable.py`, `tools/round51_parts.py`. Formulas: `docs/round51_derivations_2026-12.md` (K1 to K11). Logs and looked-up sources: `runs/round51_logs/`. Continues round 46 (the fast lunar ring's failure) and uses its Moon, its gravity, its limit and its three tests by import.

The fast ring is the lunar ring that carries the 30 km/s mass driver. Nothing in the book is edited and no default of an existing tool is changed. Every figure is marked SIM (a run), FORMULA (worked from a formula in the derivations) or ASSUMED.

## The plain answer

**1. The slower cable does not keep a break at the Moon if the cable leaves in long pieces (SIM).** Round 46 followed each piece as a point, and no point leaves. A long piece is different. It turns over as it flies, the ground takes the end that touches, and what is left goes on with more speed than the cable had. From the cable that the book carries (2,152 m/s, 434 Mt), a third to two thirds of the cable leaves the Moon if the pieces are about 1,000 km or longer. That is for ground that takes the end of a piece and lets the rest go. If the ground could hold on to it, 1 to 40% would still leave. Up to 7.4% of the cable then meets the Earth as a mean over eight breaks, which is 32 Mt, and 14.7% or 64 Mt at the worst of the eight. The first of it arrives two to four days after the break, at 11 km/s. For the faster cable that this one replaced, round 46 had 3.5 Mt on the Earth at the worst for the cable as it ran, and 9.2% of the slow half of a break, which is 5.8 Mt. So with long pieces the slower cable can be worse for the Earth than the cable it replaced.

**2. A still slower cable does not cure it. Short pieces do (SIM).** At 1,824 m/s, with a ring of 1,326 Mt, 16 to 37% of the cable still leaves in pieces of 2,900 km and more. What decides is the length. In the main case nothing ever stands above the limit if no piece is longer than about 12 km at the book's 2,152 m/s, 60 km at 2,047 m/s, or 118 km at 1,930 m/s. The cable therefore has to be divided on purpose, as the Earth ring's is.

**3. It could be divided without explosives [SPECULATIVE].** The cable can be made in lengths joined by couplings that its own tension holds shut and that fall open when the tension is gone. The relief after a break runs around the ring in about six minutes and opens each coupling as it passes. I found no such coupling in use and have not designed one. My choice would be the 2,047 m/s cable (ring of 683 Mt) in lengths of 30 km, so that any one coupling may fail to open and the piece is still just short enough. That is about 385 couplings. Nothing left the Moon from such pieces in any run.

**4. You are right that a cable parts in one place and that its large pieces strike the ground in short order.** The first end of a piece of 2,900 km or longer is on the ground 22 to 42 minutes after the break. But the pieces do not hang. They tumble, and striking the ground is not the same as coming down: part of the piece stays on the ground and the rest leaves.

**5. "If one breaks they all break, above and below" is right in all but a few cases, and I found no arrangement that gets around it (SIM for the strike, FORMULA for what it does).** A ring above is struck within half an hour as a rule, whatever the length of the pieces. Only the halves of a cable miss some places, 500 km up. A ring below is struck within hours by long pieces, and at 86% of the places looked at within 60 days by short ones. The exception is a cable that leaves as two halves: it misses a ring below at 6% of the places, or at 38% if the ground holds on to it. Putting the fast ring highest, putting rings in one plane, or spacing them further apart does not help.

**6. Short pieces have a price.** They keep everything at the Moon, but they do not all come down. About 40% of the fast ring's cable at 100 km is still in orbit around the Moon after two years. At 50 km it is about 20%. That is a reason for your 50 km.

**7. I would carry the fast ring at 50 km.** It weighs 556 Mt against 573 Mt, its short pieces clear faster, and nothing I ran speaks against it. The need for short pieces is the same at both heights.

### Paul's words, answered one by one

**"Every ring is always on a great circle plane so they all intersect each other. That means if one of them breaks they all break."** Right. The rings pass each other at different heights while they run, and 2 km from center to center is enough for that (FORMULA). It does not protect them from a broken one.

**"When a ring breaks it does not break into pieces unless it is forced to do that intentionally."** Right as far as it can be run. Let go as one piece, the fast ring's cable is pulled past its strength in only a few places (6 links in eight breaks) unless the ground holds on to it. A steel or titanium cable is far closer to its strength and does part again, many times.

**"Once a ring breaks in one place its stretch is gone."** For the first minutes only. Once the cable is out of its casing, nothing holds it to the circle but the cable itself, because it runs faster than an orbit. It pulls itself taut again, to 73.8 GN against the 41.8 GN it ran at (FORMULA), and to 320 GN at the worst moment of the first two hours (SIM). That is the weight of 32.6 million tonnes at sea level, where the working tension is 4.3 million tonnes.

**"The bigger pieces will verticalize."** They go past the vertical. A piece leaves the ring already turning once for every lap of the ring, and on its long orbit nothing stops that. It goes right round 12 to 19 times a day.

**"And strike the lunar surface in short order."** Right for the first end: 22 minutes for the whole cable, 28 for halves, 42 for pieces of 2,900 km, six and a half hours for pieces of 1,000 km. Wrong for the rest of the cable, which mostly leaves the Moon if the piece is long.

**"If one breaks they all break both above and below."** Right, with the few exceptions in Part C.

## The one table (Part G)

SIM, each line the mean of eight breaks (four places, two dates a week apart). Two figures are given where there are two: first if the ground takes the end that touches and lets the rest go, then if the ground holds on to it. The first is the main case, for the reason in Part B item 3. "Could leave" is the share that at some moment stood above the limit, so that it would be free to go if it came loose just then. "Left up" is after two years in the main case and after 180 days with the ground holding.

**The fast ring at 100 km (2,152 m/s, 573 Mt)**

| Pieces | Half down, days | Nine tenths down | Left up | Left the Moon | Could leave | Ring above struck | Ring at 50 km struck |
|---|---|---|---|---|---|---|---|
| The whole cable, 11,545 km | 0.08 / 0.07 | never / never | 5% / 0% | 34% / 19% | 45% | yes, within the hour | yes, half the places in 0.4 h, all in 3 h |
| Halves, 5,772 km | 0.04 / 0.03 | never / never | 0% / 0% | 43% / 40% | 43% | yes, within the hour | 94% of places, half in 0.6 h |
| 2,886 km | never / 0.11 | never / 0.13 | 0% / 0% | 52% / 1.0% | 91% | yes, within the hour | 89% of places, half in 2.7 h |
| 962 km | never / 0.28 | never / 1.4 | 0% / 0% | 64% / 8.9% | 99.8% | yes, within the hour | all, half in 6.6 h |
| 304 km | 6.1 / 1.3 | never / 11 | 14% / 2.6% | 16% / 0.9% | 88% | yes, within the hour | all, 8.3 h |
| 100 km | 8.3 / 7.0 | never / never | 39% / 32% | 0.4% / 0% | 41% | yes, within the hour | 68% in 3 days, 86% in 60 |
| 60 km | 9.7 / not run | never | 41% after a year | 0.2% | 25% | not run | not run |
| 30 km | 9.7 / 7.2 | never / never | 41% / 40% | 0% / 0% | 9.8% | yes, within the hour | 69% in 3 days, 86% in 60 |
| 20 km | 9.7 / not run | never | 41% after a year | 0% | 3.9% | not run | not run |
| 10 km | 9.7 / not read | never | 42% after a year | 0% / 0% | **0%** | yes, within the hour | 69% in 3 days, 86% in 60 |
| Points, as in round 46 | 9.7 | never | 41% | 0% | 0% | yes (round 46) | not run |

**The fast ring at 50 km (2,183 m/s, 556 Mt)**

| Pieces | Half down, days | Nine tenths down | Left up | Left the Moon | Could leave | Ring at 100 km struck | Ring at 30 km struck |
|---|---|---|---|---|---|---|---|
| The whole cable, 11,231 km | 0.07 / 0.07 | never / never | 4% / 0% | 38% / 24% | 45% | yes, within the hour | 99%, half in 0.4 h |
| Halves, 5,615 km | 0.03 / 0.03 | never / never | 0% / 0% | 42% / 38% | 42% | yes, within the hour | 87%, half in 0.6 h |
| 2,808 km | never / 0.11 | never / 0.12 | 0% / 0% | 55% / 0.1% | 91% | yes, within the hour | 68%, half in 2.6 h |
| 936 km | never / 0.78 | never / never | 0% / 0% | 56% / 11% | 96% | yes, within the hour | 90%, half in 6.3 h |
| 296 km | 3.9 / 1.3 | never / 10 | 5% / 0.7% | 15% / 2.5% | 78% | yes, within the hour | all, 8.0 h |
| 100 km | 4.9 / 3.6 | never / never | 20% / 10% | 1.0% / 0.1% | 37% | yes, within the hour | all, 8.2 h |
| 30 km | 5.5 / 4.3 | never / never | 22% / 21% | 0% / 0% | 8.3% | yes, within the hour | 71% in 3 days, 81% in 60 |
| Points | 5.5 | never | 20% | 0% | 0% | not run | not run |

**Steel at 50 km (1,703 m/s, 4,653 Mt) and titanium at 50 km (1,738 m/s, 2,740 Mt)**, the main case. The other bound differs by a percent or two.

| Pieces | Half down, days: steel, titanium | Left up after two years | Left the Moon | Could leave | Ring at 100 km struck | Ring at 30 km struck |
|---|---|---|---|---|---|---|
| The whole cable, 11,231 km | 0.13, never | 37%, 71% | 0.2%, 0% | 6.7%, 6.7% | yes, within the hour | 100%, 99% |
| Halves, 5,615 km | 0.05, 0.16 | 30%, 39% | 0.1%, 0.3% | 6.6%, 12% | yes, within the hour | all, both |
| 2,808 km | 0.04, 0.06 | 30%, 34% | 0%, 0.1% | 8.8%, 17% | yes, within the hour | all, both |
| 936 km | 2.5, 1.8 | 44%, 44% | 0%, 0.2% | 19%, 22% | yes, within the hour | all, both |
| 296 km | 143, never | 49%, 52% | 0%, 0% | 0%, 1.7% | yes, within the hour | all, in 1.6 and 1.9 h |
| 100 km | never, never | 78%, 82% | 0%, 0% | 0%, 0% | yes, within the hour | all, in 1.9 h |
| 30 km | never, never | 84%, 93% | 0%, 0% | 0%, 0% | yes, within the hour | all, half in 32 and 36 h |
| Points | never, never | 84%, 94% | 0%, 0% | 0%, 0% | not run | not run |

## Part A. Can anything leave the Moon?

**Yes, and this is the finding of the round.** Round 46's margin of 25 m/s is for a piece that keeps its own energy. In a long piece the tension carries energy from one end to the other. The mean of the whole piece cannot change that way, but a part of the piece can stand far above the limit while the rest stands below it (FORMULA K8).

**How it happens (SIM).** The end of a turning piece runs faster than its middle, by 60 m/s for a 100 km piece and 580 m/s for a 1,000 km piece (FORMULA). When the piece comes past the ground, the end that is running backward is the lower one, and the ground takes it. What is left is the part that was running forward. It needs no weak place and no second break.

| Pieces of the fast ring at 100 km (SIM) | Greatest speed of any part | Best part against the limit | Greatest tension | Links that parted by pull, in eight breaks |
|---|---|---|---|---|
| The whole cable | 5,486 m/s | 13,900 kJ/kg above | 33 GPa, 71 Mt at sea level | 6 |
| Halves | 4,873 m/s | 10,700 above | 11.9 GPa, 25 Mt | 0 |
| 2,886 km | 3,811 m/s | 6,070 above | 6.9 GPa, 15 Mt | 0 |
| 962 km | 3,352 m/s | 3,680 above | 1.3 GPa, 2.8 Mt | 0 |
| 304 km | 2,643 m/s | 1,120 above | 3.5 GPa (check 7, at the cable's true stiffness) | 0 |
| 100 km | 2,443 m/s | 397 above | 1.8 GPa (check 7) | 0 |
| 30 km | 2,345 m/s | 99 above | well under 1 GPa | 0 |
| 10 km | 2,306 m/s | 8 below | well under 1 GPa | 0 |
| Points | 2,292 m/s | 56 below | | |

Speeds are about the Moon, at any height, so a part low over the ground reads higher than it would at the ring. The limit at the ring is 2,246 m/s. The cable's strength is 25 GPa and its working stress 2.0 GPa, both from the book and round 46. A tension above the strength means that the link parted in that step. The peak tensions change with the length of the links in the chain, so they are only good as a size.

**Strength is not what decides.** With a cable only twice as strong as its working stress (4 GPa) it parts in hundreds of places, and 26 to 64% still leaves in pieces of 962 km or longer (SIM).

**A piece that parts by itself at the worst moment.** I ran the same breaks with each piece cut once, a quarter of its length from its best end, when that end stood highest. Share of the cable that had left after 180 days (SIM):

| Cable, ring | 304 km pieces | 100 km | 60 km | 30 km | 20 km | 10 km |
|---|---|---|---|---|---|---|
| 2,152 m/s, 100 km up | 13.4% | 5.5% | 2.4% | 0.09% | 0% | 0% |
| 2,047 m/s, 100 km up | 3.4% | 2.6% | 0% | 0% | | |
| 1,930 m/s, 100 km up | 0% | 0% | | | | |
| 2,183 m/s, 50 km up | | 4.4% | | 0.04% | | |

**What has left, by round 46's three tests (SIM), a year on.** Shares of the whole cable.

| Ring and pieces | Left the Moon | (1) Meets the Earth | (2) Inside geosynchronous | (2) Inside the elevators' height | (3) Left in orbit around the Earth |
|---|---|---|---|---|---|
| Fast, 100 km, the whole cable | 33.8% | 2.1%, 9 Mt | 6.2% | 8.6% | 6.6% |
| Fast, 100 km, halves | 42.7% | 2.9%, 12 Mt | 8.4% | 11.3% | 5.8% |
| Fast, 100 km, 2,886 km | 52.4% | 6.1%, 26 Mt | 12.5% | 16.4% | 9.6% |
| Fast, 100 km, 962 km | 64.0% | 7.4%, 32 Mt | 17.5% | 25.3% | 15.5% |
| Fast, 100 km, 304 km | 16.4% | 0.16%, 0.7 Mt | 2.1% | 4.7% | 6.4% |
| Fast, 100 km, 100 km | 0.4% | 0 | 0 | 0.09% | 0.09% |
| Fast, 100 km, 30 km and shorter | 0 | 0 | 0 | 0 | 0 |
| The same, halves, the ground holding | 39.5% | 4.3%, 18 Mt | 9.4% | 11.0% | 4.1% |
| The same, 962 km, the ground holding | 8.9% | 1.0%, 5 Mt | 2.1% | 3.3% | 2.7% |
| Steel, the whole cable | 0.2% | 0 | 0 | 0.07% | 0.07% |
| Titanium, halves | 0.3% | 0 | 0 | 0 | 0.07% |

Single breaks differ a great deal. With 962 km pieces the share that met the Earth was 2.2 to 14.7% over the eight.

**What keeps everything at the Moon (SIM, with the length read between runs).** The safe length is the one at which, in the main case, no part of any piece ever stands above the limit, so that nothing can come free wherever and whenever the piece parts. The 60 km for the 2,047 m/s cable was first read between the runs as 61 km and then run: the best part of any 60 km piece came to 1 kJ/kg under the limit, so there is no margin left at that length.

| Cable | Ring | Margin of the fast half | Longest safe piece | Pieces at that length | If any one coupling may fail: piece, and number |
|---|---|---|---|---|---|
| 2,152 m/s (the book's) | 573 Mt | 56 kJ/kg | 12 km | about 980 | 6 km, about 1,960 |
| 2,047 m/s | 683 Mt | 320 kJ/kg | 60 km | 191 | 30 km, about 385 |
| 1,930 m/s | 900 Mt | 593 kJ/kg | 118 km | 98 | 59 km, about 196 |
| 1,824 m/s | 1,326 Mt | 821 kJ/kg | 187 km | 62 | 93 km, about 124 |
| Steel at 50 km | 4,653 Mt | 1,120 kJ/kg | 344 km | 33 | 172 km, about 65 |
| Titanium at 50 km | 2,740 Mt | 1,040 kJ/kg | 259 km | 43 | 130 km, about 87 |

*If the ground holds on to the end that touches*, a caught piece is whipped around its foot. Nothing left the Moon in those runs either, from 30 and 60 km pieces at 2,047 m/s or from 10 and 30 km pieces at 2,152 m/s (0.2% left from 100 km pieces at 2,047 m/s). But 3% of the 2,047 m/s cable in 30 km pieces, and 7% in 60 km pieces, stood above the limit for a moment while it was still joined to the rest. If it had parted just then, some could have gone. At 1,930 m/s nothing stood above the limit in either bound, in 30 or in 100 km pieces, because none of them came down in the 60 days. Those speeds at the whipping end change with the length of the links (Part E), so I take them as a warning and not as a figure.

A slower cable by itself is not a way out. At 1,824 m/s nothing left in pieces of 962 km, but 36.5% left in pieces of 2,886 km, 32% in halves, and 16% as one piece.

**How it could be divided [SPECULATIVE].** Round 46 ruled out explosive cutters because their debris flies faster than the limit. A coupling that the working tension holds shut, for instance a hook or a wedge with a spring that pushes it open, throws nothing. Three things speak for it. The loss of tension is the signal, so it needs no power and no wiring. The relief reaches every coupling within 346 seconds (FORMULA). And it has time, since a cable that has left its casing takes minutes to pull itself taut again. Three things are open: each coupling has to carry 41.8 GN, the weight of 4.3 million tonnes, for decades. Each is a new place where the cable can fail. And the ring has to be deployed and brought up to speed while the tension is still low, with the couplings locked. None of this was worked out.

## Part B. The fast ring's pieces in flight

**1. How the cable leaves.** The relief runs at 16.7 km/s both ways and is round the ring in 346 s. Behind it the cable moves at 67 to 69 m/s (FORMULA, confirmed by check 8). With the tension gone, the cable pushes outward on its casing with 40.2 kN on each meter, the weight of 4.1 tonnes. Two things can then happen:

- The casing lets go. The cable crosses the 100 mm gap in 0.43 s.
- The levitation holds. Cable and casing rise together, with the levitation carrying 32% more than it is used to, and by the time the relief has gone round they would be 27 km up and rising at 159 m/s.

I do not know which, and the cable inside its casing was not modeled. So the piece length is a free figure, as the brief asks, and no length is put forward as the likely one.

**2. What a piece does (SIM).** It is taut within 10 to 20 minutes. It does not swing to the vertical and it does not hang. It goes on turning, 12 to 19 times a day against the vertical. All of the pieces of 962 km and shorter that I looked at went right round, and 2 of the 4 of 2,886 km did before they touched the ground. Very long pieces do not turn as one body at all: they fold, and their ends whip, which is where the speeds of 4 to 5 km/s come from. Pieces of 100 km and less also go slack and fold at times.

Section 4.4's "swings it toward the vertical within the first orbit" does not hold at the Moon. The reason is simple. The piece leaves the ring turning once for every lap. As it climbs, the gravity that could stop its turning falls with the cube of the distance. A stiff rod worked by a second method makes 28 turns in the first orbit of the fast half and 6.3 in that of the slow half.

**3. The first end at the ground (SIM).** Places are measured along the ring from the break. The times and speeds are nearly the same for all eight breaks. The place is not, for pieces of 962 km and shorter, because many of them touch at nearly the same moment.

| Pieces | When | Where | Speed | Angle below level |
|---|---|---|---|---|
| The whole cable | 22 minutes | opposite the break | 1.4 to 1.5 km/s | 23 to 26 degrees |
| Halves | 28 minutes | opposite the break | 1.0 km/s | 65 degrees |
| 2,886 km | 42 minutes | 75 degrees west or 15 east of the break | 1.3 km/s | 56 degrees |
| 962 km | 6.5 hours | many places | 1.5 km/s | 38 degrees |
| 304 km | 8.3 hours | many places | 1.8 to 1.9 km/s | 10 degrees |
| 100 km | 32.4 hours | many places | 2.2 to 2.3 km/s | 4 to 14 degrees |

What the rest of the piece does depends on the ground. At 1 to 2 km/s along itself the cable would be pulled with about twice its strength if the ground stopped its end at once: it tears at anything over 857 m/s along its length (FORMULA K7). That is why "the ground takes the end and lets the rest go" is the main case. The other bound, in which the ground holds on, brings nearly all of a 2,886 km piece down and lets only 1% go. The truth lies between the two, and I found no published work on a cable or a long rod meeting rock at such speeds and low angles. **Even in the kinder bound 19% of the whole cable and 40% of the halves leave the Moon,** so the finding of Part A does not hang on this choice.

*The hand rule.* "A piece longer than twice the height of its ring reaches the ground" is right in its result and wrong in its reason. The piece does not hang down to the ground. It turns, and its end reaches half its length below its middle as it passes the low point of its orbit. Pieces longer than twice the height touch on the first pass or before it. Shorter ones stay up until the Moon's uneven gravity brings their orbits down.

**4. The share that is down (SIM, the ground taking the end).**

| Pieces | 1 day | 3 | 10 | 30 | 180 | 1 year | 2 years |
|---|---|---|---|---|---|---|---|
| The whole cable | 54% | 54% | 59% | 60% | 62% | 62% | 62% |
| Halves | 57% | 57% | 57% | 57% | 57% | 57% | 57% |
| 2,886 km | 40% | 40% | 43% | 43% | 43% | 48% | 48% |
| 962 km | 33% | 36% | 36% | 36% | 36% | 36% | 36% |
| 304 km | 8% | 36% | 62% | 67% | 69% | 69% | 69% |
| 100 km | 0% | 25% | 54% | 57% | 60% | 60% | 61% |
| 30 km | 0% | 24% | 51% | 54% | 57% | 58% | 59% |
| Points, this round | 0% | 25% | 52% | 54% | 58% | 59% | 59% |
| Points, round 46 | 0% | 26% | 54% | 56% | 60% | 61% | 61% |

*What stays up.* For pieces of 304 km and shorter, orbits with low points of 10 to 4,000 km and high points of 2,500 to 50,000 km, half of them with a high point under 5,000 to 6,500 km. The tilt to the equator is 5 to 8 degrees as a median and up to 21. After the first month it clears very slowly. At the pace from day 30 to the second year, the share still up would halve about every 11 years for the ring at 100 km and every 4 years for the ring at 50 km (read from the point pieces; that the pace goes on is ASSUMED).

*The strip to keep clear.* 95% of what comes down falls within 70 to 100 km of the equator for pieces of 304 km and shorter, and within 374 km for the whole cable. The furthest single landing was 2,016 km from the equator. The energy on each meter of the equator is that of 14 to 16 t of TNT for pieces of 304 km and shorter, and 5 to 7 t for longer ones, because less of it comes down.

**5. Paul's "short order".** Half of the cable is down within two hours for the whole cable and within one hour for halves. For pieces between 300 and 3,000 km it depends on the ground: between three hours and a day and a half if the ground holds, and six days or never if it does not. For pieces of 100 km and shorter it is seven to ten days. Nine tenths of the cable is never down in the main case, at any length.

## Part C. The other lunar rings

**1. How far apart two running rings have to be (FORMULA, from round 38's movements).** Each ring can be off its place by up to 370 m through the uneven gravity, 136 m through being pushed in and out, and about 100 m through a launch at 30 km/s. That is 606 m for one ring and 1,212 m for two. With casings some tens of meters across, 2 km from center to center is enough. A ring that is being deployed needs more, because it rises through the heights below it: 7.3 km for the fast ring, 5.3 km for steel, 9.4 km for titanium.

**2. Whether a ring is struck (SIM).** Another ring crosses the broken one's plane at two opposite points. I looked at 36 such pairs around the Moon for every break.

| What breaks | Ring that is looked at | Long pieces (962 km to the whole cable) | 296 to 304 km | 100 km | 30 km |
|---|---|---|---|---|---|
| Fast ring at 100 km | above, at 110 km | all, within minutes | all, within minutes | all, within minutes | all, within minutes |
| Fast ring at 100 km | above, at 500 km | all in under an hour, halves 58% | all, half in 0.2 h | all, half in 0.2 h | all, half in 0.2 h |
| Fast ring at 100 km | below, at 50 km | 89 to 100%, half by 0.4 to 6.6 h | all, 8.3 h | 40% in a day, 86% in 60 days | 0% in a day, 69% in 3, 86% in 60 |
| Steel at 50 km | above, at 100 km | all, half in 0.3 to 0.4 h | all, 0.3 h | all, 0.3 h | all, 0.3 h |
| Titanium at 50 km | above, at 100 km | all, half in 0.2 to 0.3 h | all, 0.2 h | all, 0.2 h | all, 0.2 h |
| Steel at 50 km | below, at 30 km | all or nearly, half in 0.7 to 1.0 h | all, 1.6 h | all, 1.9 h | 31% in a day, all in 10 days |

**3. Whether a struck ring's cable breaks.** No collision was modeled. FORMULA: the two cables pass each other at about 2.8 km/s where a piece of the fast ring's cable crosses a steel ring. Where they overlap, 268 t meets 1,894 t with the energy of 220 t of TNT, which is 0.43 MJ for each kilogram of both. A steel cable breaks at once under a crosswise blow of 209 m/s and a titanium one at 221 m/s, by a formula that is known to put that speed too high. For CNT the same formula gives 2,450 m/s, and a kilogram of it takes 0.37 MJ to break by pulling. So a struck steel or titanium cable breaks, by a factor of ten in speed. A struck CNT cable very probably breaks: the blow is above the figure, but not by much.

**4. So is "if one breaks they all break" right?** Yes, and these are the arrangements that I checked for a way out:

- *The fast ring as the highest.* It then strikes nothing above it, but its pieces come down through the rings below. A ring below is missed only by luck: at 6% of the places if the cable leaves as two halves and at 11% with 2,886 km pieces. With the ground holding it is 38% for halves, because most of the cable is then gone or down within the hour.
- *The fast ring as the lowest.* Every ring above it is struck in the first minutes.
- *Rings that share one plane.* Struck too: each break sends pieces through the height of a ring in the same plane, above it within minutes and below it within hours in nearly every run.
- *A least spacing in height.* None helps. Rings 500 km up are struck within the hour.
- *The nearest thing to a way out* is a ring at 30 km under a fast ring at 100 km whose cable runs at 1,930 m/s in 30 km pieces. It was not struck at any of the places in 60 days. The ring weighs 900 Mt, the pieces stay in orbit for years, and their orbits go on changing, so this is a delay that I cannot call safety.

## Part D. The steel and titanium rings

Their pieces behave differently, because their orbits stay close to the Moon. They still do not hang. The long ones have an end on the ground within 0.7 to 0.8 hours, 300 km pieces within 1.6 and 1.9 hours, and 100 km pieces within 2 hours (SIM).

| Pieces (SIM) | Steel: down after 1 day, 30 days, 2 years | Titanium: the same |
|---|---|---|
| The whole cable | 57%, 62%, 63% | 25%, 28%, 29% |
| Halves | 66%, 69%, 70% | 54%, 59%, 60% |
| 2,808 km | 68%, 70%, 70% | 60%, 65%, 66% |
| 936 km | 48%, 56%, 57% | 50%, 55%, 55% |
| 296 km | 44%, 50%, 51% | 40%, 46%, 48% |
| 100 km | 7%, 20%, 22% | 6%, 16%, 18% |
| 30 km | 0%, 6%, 16% | 0%, 3%, 7% |
| Points | 0%, 0%, 16% | 0%, 0%, 6% |

- **Can anything leave?** Almost nothing, but not nothing. As one piece 0.2% of the steel cable left, and 0.1 to 0.3% of the titanium cable in pieces of 936 km and longer. None of it met the Earth within a year. These are a few masses in a run of hundreds, so the figure is good only as a size. The steel cable has 4,518 Mt, so 0.2% is about 9 Mt. Nothing left from pieces of 300 km or shorter.
- **A cable of steel or titanium parts again by itself**, in hundreds of places over eight breaks, because it works at a third to a half of its strength.
- **The ground.** 95% falls within 1 to 34 km of the equator, at 1.1 to 2.0 km/s and 0 to 26 degrees below level. The energy is up to 93 t of TNT on each meter of the equator for steel and 51 t for titanium.
- **"In time they come down along the ring's own track."** Along the track is right. For a cable in long pieces half to two thirds is down within a day (a quarter for the whole titanium cable). The rest, and nearly all of a cable in short pieces, is still up after two years.

## Part E. The checks

| Check | Result |
|---|---|
| Links cut, against round 46's own 720 pieces | The same end for 718 to 720 of 720 at every date up to 720 days. Median difference in the time of the fall 15 s. PASS |
| A free chain far from everything | Momentum and angular momentum kept to 1 part in 10^13. Energy kept to 1.2%, 0.03% and 0.003% at steps of 1, 0.5 and 0.25 s. PASS |
| Swing about the vertical, against NASA's Tethers in Space Handbook [1] | 4,080.9 s against 4,080.4 s in the plane, 3,534.0 s against 3,533.7 s across it. PASS |
| Section 4.4's 47 GN | The chain 47.5 GN, the formula 47.0 GN (4.8 million tonnes at sea level). PASS |
| A stiff rod by a second method with no shared code | First touch within 0.07 h, turns within 0.3%. PASS |
| The mean energy of a whole piece against the limit must not rise | Rises by 13 J/kg at the most in two days, with the damping of the runs, and may fall by 2,076 J/kg. The margin is 56,000 J/kg. PASS |
| The recoil | 66.7 m/s against 66.7 by formula; the relief at 16,625 m/s against 16,671. PASS |
| Number of masses, step, stiffness, damping (main case, 60 days) | See below |
| The same with the ground holding (20 days) | See below |

Two checks did not pass the first time, and both faults were in the checks and not in the runs. The recoil check had its cable so far from the Moon that the tool counted it as gone. The energy check was run with no damping, and there the runs' own step feeds energy into a slack, snapping chain: 25 kJ/kg in two days. Half the step cures it, and so does the damping that all the runs have. I added the cases at half the step because of this.

**How far the shares can be trusted.** The share that left the Moon, over every change of link length, step, stiffness and damping:

| Pieces | Main case, as run | Over all changes | Ground holding, as run | Over all changes |
|---|---|---|---|---|
| The whole cable | 33% | 32 to 42% | 19% | 17 to 23% |
| Halves | 43% | 43 to 47% | 40% | not checked |
| 2,886 km | 52% | 48 to 63% | 1.0% | 0.3 to 1.4% |
| 962 km | 64% | 59 to 65% | 8.9% | 4 to 11% |
| 304 km | 16% | 12 to 16% | 0.8% | 0 to 5.5% |
| 100 km | 0.2% | 0.2 to 0.6% | 0% | 0 to 0.2% |

So the first figure of each share is good and the second is not. With the ground holding, the greatest speeds (5 to 11 km/s) and stresses (33 to 116 GPa) keep changing with the length of the links. They are not results, and I quote none of them above.

## Part F. The fast ring at 50 km

| | At 100 km | At 50 km |
|---|---|---|
| Working stress | 2.00 GPa | 2.06 GPa |
| Cable with its plates | 37,598 kg/m | 37,508 kg/m |
| Cable speed | 2,152 m/s | 2,183 m/s |
| Fast half of a break, and the limit | 2,221 and 2,246 m/s | 2,254 and 2,279 m/s |
| Tension | 41.8 GN, 4.3 Mt at sea level | 43.0 GN, 4.4 Mt at sea level |
| Built at | 92.7 km | 42.7 km |
| Cable, ring | 434 Mt, 573 Mt | 421 Mt, 556 Mt |

(FORMULA, round 38's and round 46's own functions, with the same 25 m/s under the limit.)

The pieces do the same as from 100 km (SIM). Long ones leave, 38 to 56% of the cable, and up to 7.5% meets the Earth. Short ones stay. What differs is the clearing. From 50 km 78% of a cable in 30 km pieces is down after two years, against 59% from 100 km. The energy at the ground goes up with it, 18 t of TNT on each meter against 14.

**I would carry 50 km.** The ring is 3% lighter, half as much of the cable stays in orbit, and the protection of the Earth is the same: short pieces at either height. The other rings do not decide it, since they are lost either way. Two things to settle first: the safe length at 50 km was not read directly (30 km pieces stand 92 kJ/kg above the limit, as from 100 km, so it should be about 12 km as well), and the 2,047 m/s cable was sized at 100 km only.

## What was not run

1. **The cable inside its casing.** Whether the levitation holds, for how long, and what the cable does to the casing. So no length of piece is called likely.
2. **The ground between the two bounds.** A cable that comes down flat, skids, digs in or piles up.
3. **Couplings.** No design, no mass, no test of how one opens. One failed coupling is a piece of twice the length, and 60 km was run as a whole cable of such pieces. Two in a row that fail make 90 km, which is too long at 2,047 m/s.
4. **Folds.** The chain has no bending stiffness. A fold tighter than about 46 m radius would break the cable (FORMULA), and the runs do not see it.
5. **A piece that strikes itself or another piece**, and the debris of that.
6. **A strike on another ring.** Only speeds and energies by formula. What the struck ring's cable then does is not in the counts.
7. **The casing.** Its fall is round 46's. Its debris and the sled are not here.
8. **Sideways recoil.** Round 46 ran it for points. Here every piece starts in the ring's plane.
9. **A break at more than eight times and places.** The share that meets the Earth varies so much from break to break that the worst of eight is not the worst there is.
10. **Pieces that left, after one year.** Round 46 found that some come back within a century.
11. **More than two years at the Moon**, and more than 60 days for the other rings with short pieces.
12. **10, 20 and 60 km pieces at 50 km**, and any other cable speed at 50 km. The 2,047 and 1,930 m/s cables were run for 180 days, and for 60 days with the ground holding.
13. **A stiffer or softer cable as a material**, and heat in the cable from the snapping.

## Assumed figures

| Figure | Where it comes from | What rests on it |
|---|---|---|
| Damping, a tenth of critical in the shortest wave | ASSUMED; measured values for cable are lower and not for such waves | Little: a fifth and five times were run |
| The cable starts with no casing, in the ring's plane | ASSUMED | All of Parts A and B |
| Pieces of 304 km and shorter run with a softer cable | To save time; true stiffness run in check 7 | Little, except the peak tensions |
| CNT strength 25 GPa, stiffness 500 GPa | The book, Section 3.2 | Little: 4 GPa was run |
| Steel strength 1,864 MPa; titanium 1,137 MPa | Makers' data sheets [2][3] | How often a steel or titanium cable parts again |
| Every second to every 24th piece flown for the shorter lengths, 45 points for each half | To save time | The shares are good to a few percent |
| A ring counts as struck if a piece's line sweeps over the place where it crosses | FORMULA K9; the rings' thickness is left out | Part C |

## Book checks (reported, nothing edited)

**Section 17.2, sentence by sentence.**

1. **"Its pieces stay at the Moon"** (of a steel or titanium ring). Nearly right. In long pieces up to 0.3% of the cable left, and 0.5% of a titanium cable made a little stronger. It is right without exception in the runs if no piece is longer than about 250 km.
2. **"The first is a heavier cable that runs slower than the lunar escape velocity, so that its pieces stay at the Moon as those of a steel ring do."** Not right for long pieces. It needs a second measure: the cable has to be built to come apart into short lengths.
3. **"This book therefore takes the first way, the slower cable."** Stands, with the same addition. Neither measure works alone.
4. **"The cable of the fast ring therefore runs at 2,152 m/s, and the ring has a mass of 573 million tonnes."** Right for points and for pieces up to about 12 km. With 30 km pieces, and one coupling allowed to fail, the figures would be the 2,047 m/s and 683 million tonnes that the paragraph already gives as the wider margin.
5. **"The slower cable keeps a break at the Moon."** Wrong as the text stands, because the next sentences have the cable leaving in long pieces. In such pieces a third to two thirds of it leaves the Moon and several percent can meet the Earth.
6. **"A cable does not break into small pieces by itself. It parts in one place, the tension goes out of it all around the ring, and it leaves the casing in pieces that can be hundreds or thousands of kilometers long."** The first part is supported. The tension comes back within minutes once the casing has let go. The lengths are not known.
7. **"Each piece is moving faster than an orbit at the height of the ring needs, so it rises away from the Moon on a long orbit."** Right.
8. **"The difference in gravity between its two ends swings it toward the vertical, and it then hangs with one end far below its middle and the other end far above (Section 4.4)."** Wrong at the Moon. The piece keeps the turning that it had on the ring and goes over and over, 12 to 19 times a day.
9. **"A piece that is longer than twice the height of its ring reaches the ground with its lower end."** Right, by turning and not by hanging.
10. **"The ground under a lunar ring therefore has to be kept clear."** Right. 80 to 100 km either side of the equator for 95% of what falls from a cable in short lengths.
11. **"Any two rings cross each other's planes at two points, and they have to be at different heights to pass each other there."** Right. 2 km is enough for rings that run.
12. **"The long pieces of a broken cable sweep through the heights above their own ring and below it."** Right, and short pieces do too, above at once and below within weeks.
13. **"The break of one lunar ring therefore has to be counted as the loss of every ring at the Moon."** Right, for every length of piece and every arrangement that was run.

**A wording for the two paragraphs, if you want the divided cable** (for the book session to judge; the couplings are speculative and the text says so):

> The slower cable is only half of the answer. A cable does not break into small pieces by itself. It parts in one place, the tension goes out of it all around the ring, and it can leave the casing in pieces that are hundreds or thousands of kilometers long (Section 4.3). A long piece keeps the turning that it had on the ring, so it tumbles end over end as it flies. Its ends run faster than its middle. When the lower end strikes the ground, the rest goes on with the speed of the upper end, and that can be enough to leave the Moon. In simulations of this cable in pieces 1,000 km long, more than half of it left the Moon and several percent reached the Earth. Running the cable still slower does not prevent it. Short pieces do.
>
> The cable therefore has to be built to come apart. It is made in lengths of about 30 km, joined by couplings that the tension of the cable holds shut. When the cable parts anywhere, the loss of tension travels around the ring in about six minutes, and each coupling falls open as it passes. No explosives are used, because their debris would be faster than the cable. Such a coupling is speculative. It would have to carry the full tension of the cable for decades. With 30 km lengths and a cable that runs at 2,047 m/s, nothing left the Moon in the simulations, and nothing left it when the pieces were twice as long, as they would be where a coupling fails to open.
>
> A break is still a large event at the Moon. The ground has to be kept clear for about 100 km on both sides of the ring. Not all of the cable comes down, and what stays in orbit around the Moon clears over years. The other rings are in the way as well. Every lunar ring lies in the plane of a great circle, so any two rings cross each other's planes at two points, and they have to be at different heights to pass each other there. The pieces of a broken cable sweep through the heights above their own ring within the hour and through the heights below it within hours or weeks. The break of one lunar ring therefore has to be counted as the loss of every ring at the Moon.

**Outside Section 17.2.**

14. **Section 4.4, "swings it toward the vertical within the first orbit. It then hangs".** The same stiff rod, let go from the Earth ring at 8,331 m/s, makes 1.4 turns against the vertical in its first orbit (FORMULA and a second method only, no air). So the Earth ring's pieces seem to turn over as well. Its reach is the same, half its length below its middle, so the case for cutting every 100 km stands. This was not in the brief and deserves its own check before the text is changed.
15. **Section 4.3, the tension after a break.** A long piece that has left its casing pulls itself taut again, beyond the tension that it ran at. For the Earth ring this was not run.

## Questions for Paul

1. Is the cable to be divided into short lengths? I recommend it. Without it the slower cable does not protect the Earth.
2. Which cable: 2,152 m/s with about 12 km pieces (573 Mt), or 2,047 m/s with 30 km pieces (683 Mt)? I recommend the second, because one coupling may then fail. The strictest choice is 1,930 m/s with pieces of up to 59 km (900 Mt), where nothing stood above the limit in either bound.
3. Fast ring at 50 km? I recommend it, with one short round to size the 2,047 m/s kind of cable there.
4. Do you want a round on the tumbling of the Earth ring's pieces (Section 4.4)?

## References

Opened on 16 December 2026. The full list, with what was read from each, is in `runs/round51_logs/lookup_notes.md`.

1. Baracat, W. A., Butner, C. L., "Tethers in Space Handbook", General Research Corporation for NASA, August 1986, page 2-9. https://ntrs.nasa.gov/api/citations/19880004741/downloads/19880004741.pdf
2. Bekaert, "Prestressing Strand for Concrete Reinforcement", product sheet, 2019. https://www.bekaert.com/content/dam/corporate/en/product-catalog/pdfs/Bekaert-Prestressing-Strand-for-Concrete-Reinforcement-Productsheet.pdf
3. Titanium Metals Corporation (TIMET), "TIMETAL 6-4, 6-4 ELI and 6-4-.1Ru", data sheet TMC-0150, 2000. https://www.timet.com/documents/datasheets/alpha-and-beta-alloys/timetal-6-4.pdf
4. "System Noise Analysis of the Dumbbell Tethered Satellite for Gravity-Gradient Measurements", NASA CR-162333, principal investigator G. Colombo, October 1979 (the tension in a hanging tether). https://ntrs.nasa.gov/api/citations/19790025062/downloads/19790025062.pdf
5. Carroll, J. A., "Guidebook for Analysis of Tether Applications", NASA CR-178903, February 1985 (release from a swinging or spinning tether). https://ntrs.nasa.gov/api/citations/19870001511/downloads/19870001511.pdf
6. Lim, B. H., Chu, J.-M., Claus, B., Nie, Y., Chen, W., "Critical Velocity of High-Performance Yarn Transversely Impacted by Razor Blade", Fibers 6, 95, 2018 (the crosswise blow, and that the formula puts it too high). https://www.mdpi.com/2079-6439/6/4/95
7. Walters, W. P., Segletes, S. B., "An Exact Solution of the Long Rod Penetration Equations", International Journal of Impact Engineering 11 (2), 1991, 225 to 231. https://zenodo.org/record/1258553
8. Zhao, J., and others, "Vibration Damping of Carbon Nanotube Assembly Materials", 2017. https://arxiv.org/pdf/1711.00623
9. Hamazaki, Y., Okada, T., Yamaguchi, H., Fujino, Y., "Loss Factors of Structural Cables for Modal Damping Evaluation", 2006 (abstract only). https://www.jstage.jst.go.jp/article/jsceja/62/2/62_2_279/_article/-char/en
10. Wong, C. W., Yasui, K., "Falling chains", 2005 (the whipping of a chain's end). https://arxiv.org/pdf/physics/0508005v2
11. The repository's own: the reports, derivations and tools of rounds 38 and 46. The book's Sections 3.2, 4.3, 4.4 and 17.2 were read and not edited.

**NOT FOUND, and what rests on it:** a cable or a long rod meeting rock or lunar soil at about 2 km/s at a low angle (so two bounds are given in place of one answer); a page that gives the eccentricity at which a tether on an elliptic orbit starts to tumble (so the tumbling rests on the runs and the second method); a coupling that opens by itself at the loss of tension, for any large cable (not searched for in this round). "Shape of a Cracking Whip" (Goriely and McMillen, 2002) could not be opened and is not used.

## Files

The repository's own tests: 73 passed, 11 skipped.

- `tools/round51_chain.py`: the chain. `tools/round51_lunar_cable.py RUN`, `LETGO`, `CHK`, `BREAK`, `HOLD`: the runs and the checks (RUN takes nearly eight hours; what is kept is not run again). `tools/round51_parts.py A B C D F G`: reads the kept runs and writes the logs.
- `docs/round51_derivations_2026-12.md`: formulas K1 to K11.
- `runs/round51_logs/` (not in git): `partA` to `partG`, `partBREAK`, `partCHK` and `partHOLD`, each with its json; `lookup_notes.md`; the kept runs.
