# Round 58 quick results: the short coil by model 1

For Paul, 18 December 2026. Written when Part A's quick runs were done, and brought up to date when its long runs came in: they give the same days within 0.1. The power study (Part B) and the copper's losses (Part C) are in the full report.

**The book has 368 days and 401 N for a LIM at the end, by model 1, with a pole pitch of 100 m. That stands.** Nothing below changes the design.

## The three sentences

1. **Yes, the 12.5 m coil works by both models:** by model 1 it deploys the ring in 282 days, and by model 4 in 404 to 423 days.
2. **Model 1 likes the short coil for a different reason than model 4 does:** in model 1 a shorter coil pushes much harder for each ampere, so the coil needs only 27 kV in place of 100 kV, the voltage limit that set the book's floor is never reached, and the site's 12 MW is what holds the LIM back from the third day to the last.
3. **The two models do not come together:** below about 25 m model 1 stops caring about the pole pitch (282 to 292 days), while model 4 keeps gaining down to 5 m (652 days at 25 m, 334 at 5 m), and at the book's 100 m model 4 takes about 2,700 days.

## Sets B and A by both models

Set B is Table 9.1 with only the pole pitch at 12.5 m and the coils' ends spread. Set A is the same with the plate 2.2 m wide and the coil's outer edge at 2 m. Each site is on its own. The heat that leaks into the bearing's cold coils follows the cable's temperature, which is your lean. The tool as it is stands beside it.

| | Model 1, leak follows the cable | Model 1, the tool as it is | Model 4, leak follows the cable | Model 4, the tool as it is |
|---|---|---|---|---|
| The book's design, 100 m | 364.3 days | **368.0 days (the book)** | Never (round 55) | Never |
| Set B, 12.5 m | **282.0 days** | 295.2 days | **422.6 days** | 328.1 days |
| Set A, 12.5 m | **281.7 days** | 294.9 days | **403.9 days** | 316.7 days |

SIM. Model 1's figures are quick runs of this round; its long runs give 282.1 and 281.8 days with the leak following the cable, and 295.3 and 294.9 with the tool as it is. Model 4's are round 56's long runs. Model 1 has no place for the plate's width, so it gives sets A and B the same time within a day.

What model 1 gives for set B, beside the book's design (SIM, quick runs, the leak following the cable):

| | The book's design, 100 m | Set B, 12.5 m |
|---|---|---|
| Deployment | 364.3 days | 282.0 days |
| Most thrust of a LIM | 1,226 N (125 kg) on day 30 | 4,418 N (451 kg) on day 8 |
| Thrust at the end | 401 N (41 kg) | 516 N (53 kg) |
| Most current | 183 A | 168 A |
| Most voltage | 100 kV | 27 kV |
| What binds | The tape's current for 87 days, the site's power for 199, the voltage for the last 91 | The site's power from day 3 to the end |
| Hottest plate, casing wall | 345 K, 335 K, on the first day | 492 K, 478 K, in the first week |
| Plate after ten days, at the end | 339 K, 261 K | 317 K, 244 K |
| Cold load of a site, compressors, at the most | 34 kW, 2.9 MW | 96 kW, 8.0 MW, in the first week |
| Cold load, compressors, at the end | 20 kW, 1.7 MW | 14 kW, 1.2 MW |
| Frequency at the end | 44 Hz | 354 Hz |

**The hot first week is the tool's start and not the coil.** The tool starts every run with 200 m/s of slip and brings it down over days. With the short coil model 1's best slip is 10 m/s, so for the first week the plate takes nearly all the power as heat: it is above 400 K for 7 days and at about 490 K for 5. From the fifteenth day the plates are cooler than the book's, and the cold load is lower, because the coil carries 29 to 66 A in place of 105 to 183 A. A start at a low slip was not run.

## The pole pitch, with the rest as Table 9.1

Plate 1.2 m by 200 mm, 165 turns, LIM 300 m long, 12 MW, 100 kV, 70 K, each site on its own. The leak follows the cable's temperature. For model 4 the coils' ends are spread over a third of the pole pitch.

| Pole pitch | Coils in a LIM | Frequency at the end | Model 1, quick run | Model 1, the tool as it is | Model 4, least time | Model 4, quick run |
|---|---|---|---|---|---|---|
| 100 m (the book) | 9 | 45 Hz | 364 days | 368 days | 2,626 days | 2,704 days |
| 50 m | 18 | 90 Hz | 311 days | 320 days | 1,255 days | 1,250 days |
| 25 m | 36 | 181 Hz | 292 days | 304 days | 658 days | 652 days |
| 20 m | 45 | 226 Hz | 288 days | 300 days | 554 days | 549 days |
| **12.5 m** | 72 | 362 Hz | **282 days** | 295 days | 426 days | **423 days** |
| 10 m | 90 | 452 Hz | 283 days | 295 days | 393 days | 390 days |
| 6.25 m | 144 | 724 Hz | 284 days | 296 days | 350 days | 347 days |
| 5 m | 180 | 905 Hz | 284 days | 297 days | 336 days | 334 days |

Quick runs are SIM. The least time is FORMULA: the shortest deployment that any controller could get inside all the limits (round 56's Y1).

- **Model 1's best pitch is about 12.5 m,** but from 25 m down the time changes by 10 days and no more. The site's 12 MW binds, and a coil that pushes harder for each ampere cannot use more power than there is.
- **Model 4 gains all the way down.** It needs the short coil for the wave to slip over the plate often enough while the plate is under the LIM. Model 1 has no place for that.
- **At every pitch model 1 is the shorter of the two.** The gap is 7 times at 100 m, 1.5 times at 12.5 m and 1.2 times at 5 m.

## What this note does not have

- Models 2 and 3 with the short coil. Their quick runs are done and are in the full report: neither has the pole pitch in its thrust at all.
- How much power is best (Part B) and the losses in the tape's copper at 362 Hz (Part C).

Logs: `runs/round58_logs/partA_model1_short_coil.txt`, `partA3_pole_pitch.txt` and `partA4_model1_and_pitch.txt`.
