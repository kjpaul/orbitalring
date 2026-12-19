# Round 59 quick results: the test that tells the thrust models apart

For Paul, 19 December 2026. Written when Part A and the outline of the rig were done. The paper test against published measurements (Part B), the independent calculation (Part C) and the full design of the rig (Part D) follow in the report.

**The book has 368 days by model 1 with a 100 m coil. Nothing here changes that, and nothing here says which model is right.** Every figure below is a prediction (FORMULA), written down before any measurement.

## The kinds of test, in three sentences

1. **A test on paper:** the models as they stand are applied to motors and rigs that others have measured, to see which one gives what was measured.
2. **A test by an independent calculation:** a finite-element solver that shares nothing with any of the four models works out a small motor in three dimensions, which can settle the mathematics but not the metal or the build.
3. **A bench test:** a strip of aluminum on the rim of a wheel 2 m across runs under a row of flat copper coils with no iron, and the push on the coils is measured against the frequency and the rim's speed.

## The rig, in five lines

- **The strip:** aluminum alloy 6061, 120 mm wide and 30 mm thick, as a ring on the rim of a wheel 1 m in radius. A second strip of 60 mm by 10 mm (round 49's) fits the same wheel.
- **The coils:** flat copper coils with no iron, at room temperature, each 0.5 m long and 200 mm wide with 40 turns, three to a pole, 20 mm from the strip, on a frame that hangs on a load cell. Three poles to start with; up to twelve fit round the wheel. Ends flat or spread.
- **The supply:** an ordinary variable-frequency drive, 0 to 200 Hz, about 100 A in each coil for runs of a minute.
- **The speed:** 0 to 150 m/s at the rim (1,430 turns a minute). At 150 m/s a piece of strip is under a three-pole motor for 10 thousandths of a second and its currents die in 11: nearly the ring's own ratio (34 against 41).
- **What is measured:** the push on the coils, the heat in the strip, the field at three places, the coils' current and voltage, and the rim's speed.

## The one measurement that tells models 1 and 4 apart most clearly

**The strip at rest, and the push on the coils against the frequency.** It needs no wheel at all: a straight piece of strip on the bench under three poles of coil will do.

| With 100 A in the coils (4,000 ampere-turns), three poles, the strip at rest | Model 1 | Model 4 |
|---|---|---|
| Frequency of most push | 2.9 Hz | 16 Hz |
| The push there | 92 N (9.4 kg) | 22 N (2.3 kg) |
| The push at 3 Hz | 92 N (9.4 kg) | 8 N (0.8 kg) |
| The time the strip's currents take to die | 55 thousandths of a second | 11 thousandths of a second |

The two models differ by 11 times at 3 Hz and by 5 times in where the peak lies. A load cell reads to a tenth of a newton. The reason is one figure: how long a current lasts in a strip that is much narrower than the pole is long. Model 1 has it five times longer than model 4. For the ring's plate the two differ by twenty times (828 against 41 thousandths of a second), and that one figure is why the 100 m coil works by model 1 and not by model 4.

A result near 3 Hz would bear model 1 out. A result near 16 Hz would bear model 4 out. A peak somewhere else, or a push of another size at the right frequency, would bear out neither.

## What only the wheel can show

Model 1 has no place for the strip's speed. Model 4 says the push falls as the strip runs faster, and that flat ends take most of it away at low slip.

| Three poles, 100 A | Model 1 | Model 4 |
|---|---|---|
| Push at 15 m/s of slip, strip at rest | 39 N | 22 N |
| The same at 150 m/s | 39 N | 7 N |
| Flat ends, 75 m/s, 3 m/s of slip | 92 N | 0.4 N |
| Pole pitch 0.25 m in place of 1.0 m, at rest, most push | 7.2 times as much | 1.7 times as much |

Models 2 and 3 stand beside these in the report. With the strip at rest model 2 has its most push, 130 N, at 1.1 Hz, and model 3 gives 130 N at every frequency.

## Added when the round was done

- **The independent calculation was run for the strip at rest** (Elmer, a finite-element solver that shares nothing with the models; flat coil ends). It gives 8.0, 21.4 and 19.3 N at 3, 15 and 30 Hz. Model 4 gives 8.0, 20.9 and 18.2 N; model 1 gives 92, 39 and 28 N. So the mathematics comes out model 4's way for a strip at rest. It is a calculation and not a measurement, and it does not reach the moving strip.
- **The test on paper did not settle it.** The measured motors have iron cores and none of the models can take them as they stand. The NASA report you sent has five measured runs worth extending the models for; that is a question in the full report.
- The flat-ends figure in the table above is for the coils as finally sized (a band 60 mm wide).

## What this note did not have when it was written

- Part B, the published measurements. It may be that no published motor of this kind exists; the report will say so plainly if that is what the search finds.
- Part C. A free finite-element solver (Elmer) is on this machine and will be tried on the rig.
- The rig's drawing, parts list, accuracy and the smallest set of runs.
- What the bench cannot show: 8.8 km/s, a pole 83 times as long as the plate is wide, the superconducting coils, the titanium aluminide itself.

Log: `runs/round59_logs/partA_where_the_models_part.txt`.
