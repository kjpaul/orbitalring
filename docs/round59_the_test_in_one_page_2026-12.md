# The test of the thrust models, in one page

For Paul, 19 December 2026. Round 59. A design on paper; nothing has been built or measured.

## Why a test

The book's motors that speed up the cable are worked out by a formula called model 1. A later and fuller calculation, model 4, disagrees with it. By model 1 the book's 100 m coils bring the ring to speed in 368 days. By model 4 they do not, and coils of 12.5 m are needed. Nobody has ever measured a motor of this kind, so neither has been checked.

## What the two disagree about

One thing. When the motor's magnetic field sweeps over the metal plate, it starts currents in the plate, and those currents are what the field pushes on. The question is how long such a current lasts once it is started. Model 1 says about five times longer than model 4 does for a bench-sized strip, and twenty times longer for the ring's plate. A current that lasts longer suits a slower sweep. That is why the two models want such different coils.

## The test

1. **A bar on a bench.** A bar of aluminum, as wide as a hand and 4 m long, lies still. Above it hangs a row of nine flat copper coils, each half a meter long, with no iron in them. An ordinary factory motor drive feeds them, so that their field sweeps along the bar. A scale under the coils reads how hard they are pushed back. The sweep is made slower and faster, and the push is written down each time.
2. **The same strip as a ring on a wheel** 2 m across, turned at up to 1,430 turns a minute, so that the strip passes the coils at up to 150 m/s. The same push is read.

## What is measured

The push on the coils, the speed of the wheel, the current in the coils, how warm the strip gets, and the strength of the field at three places.

## What each outcome would mean for the book

| What the bench shows | What it means |
|---|---|
| The push is largest when the field sweeps 3 times a second, and is about 9 kg | Model 1's plate is right. The 100 m coil and the 368 days stand, as far as the plate goes |
| The push is largest at 16 times a second, and is about 2 kg | Model 4's plate is right. The 100 m coil does not work, and Chapter 9 would be rewritten around coils of about 12.5 m |
| The push on the wheel stays the same at every speed | Model 1 again |
| The push on the wheel falls to a third at 150 m/s | Model 4 again: a motor loses push when the plate leaves it before its currents have built up |
| Neither | Both models are wrong for this kind of motor, and the measurement itself becomes the basis for a new one |

The first test alone settles the main question, and a workshop can build it.

## What a calculation already says

An independent computer calculation of the bar on the bench, by a program that shares nothing with either model, gives model 4's answer within 6%. That is arithmetic and not a measurement. It makes the first outcome in the table less likely, and it is one more reason to build the bench and see.

## What the test cannot tell

It cannot reach the ring's 8.8 km/s, and its strip is aluminum and not the ring's titanium aluminide. It tests the formulas. The formula that passes then carries the answer to the ring.

The drawing is `runs/round59_logs/rig_drawing.png`. The full report is `docs/round59_ring_lim_test_of_the_thrust_models_2026-12.md`.
