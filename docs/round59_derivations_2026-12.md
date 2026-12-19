# Round 59 derivations: the test that tells the thrust models apart

19 December 2026. For `docs/round59_ring_lim_test_of_the_thrust_models_2026-12.md`. Tools: `tools/round59_rig.py`, `tools/round59_parts.py`, `tools/round59_elmer.py`. No file of the tool is changed. Nothing here says which model is right.

Symbols: τ pole pitch; w plate (strip) width; w_c coil width; d plate thickness; ρ resistivity; g gap; v the plate's speed past the coils; v_s slip speed; n poles in a LIM; L = n τ the LIM's length; T the time in which the plate's main current dies.

## T1. The four models applied to a small LIM

Models 1, 2 and 3 are `lim_physics.calc_thrust_model1`, `2` and `3`, called with the rig's sizes (`round59_rig.params123`). Model 4 is round 55's field calculation (`lim_field_table.LimField` through `round56_field.Field56`), called with the rig's strip and coils (`round59_rig.Model4`). Three things are set for the rig's size and nothing in the method is touched:

- **The strip's cut:** 40 cells across and 10 through the thickness, the outermost a eightieth of the width and a twentieth of the thickness.
- **The shortest wave kept:** 4.8 / g per meter, which is 1.3 gaps long. The ring's tables keep 3.2 / g.
- **The track:** a closed loop of 2π × 1 m, so the strip comes round again. The ring's tables take one LIM alone on 6 km of plate.

The strip is solved once for 1 ohm m; another resistivity is the same solution read at other speeds (round 49's V3).

Check of the cut: 60 by 12 cells, 16 bundles of turns, 400 wave numbers and waves down to 0.9 gaps change the thrust and the heat of round 49's rig by 0.4% or less at nine points (`round59_rig.py` run alone).

## T2. The numbers without units

For a LIM of length L over a plate at speed v:

- **n1 = (L / v) / T:** the time a piece of plate is under the LIM against the time its currents take to die. Below about 1 the plate leaves before its currents have built up (round 55's X6).
- **n2 = n:** the poles in a LIM.
- **n3 = τ / w:** the pole's length against the plate's width.
- **n4 = g / τ,** and g / w.
- **slip1 = τ / (π T):** the slip at which the slip frequency times 2π times T is 1. It is where a plate with one time T answers best to a wave at rest.
- **Rm = v T / τ:** how many pole lengths the plate travels in its own time. n1 = n / Rm.
- **n6 = d / δ,** with δ = √(ρ / (π μ0 f)) at the slip frequency f = slip1 / (2τ): the plate's thickness against the depth the field reaches.

Model 4's T follows T ≈ 0.10 μ0 d w / ρ for plates with d/w near 1/6 to 1/4 (0.103 for the ring's 1.2 m plate, 0.102 for a 60 by 10 mm strip, 0.096 for the 120 by 30 mm strip). With that, n1 = n (τ/w) / (0.10 μ0 σ d v): for the same count of poles and the same τ/w a small rig needs the same product of conductivity, thickness and speed as the ring. The ring's set B has σ d v = 1.33 × 10⁶ × 0.2 × 8,847 = 2.4 × 10⁹. Aluminum alloy at 150 m/s and 30 mm has 1.1 × 10⁸. So a bench at room temperature keeps n1 only with few poles and a small τ/w.

## T3. Model 1's time against model 4's

Model 1's loop of plate current under one pole has R = ρ τ / (d w_c) and L = (μ0 τ / π) ln(τ / w_c) (round 58's Z1). Its time is L / R = μ0 d w_c ln(τ / w_c) / (π ρ). The pole's length is in it only through the logarithm, and the plate's own width is not in it at all: the coil's width stands in its place. Model 4's time is the slowest decay of the currents that the main wave drives in the plate, found from the plate's own inductance and resistance (round 49's V1 and V2); it goes with the plate's width and hardly changes with the pole's length.

| | Model 1 | Model 4 | Ratio |
|---|---|---|---|
| The ring's plate, 1.2 m by 200 mm, pole 100 m | 828 ms | 41 ms | 20 |
| The same, pole 12.5 m | 388 ms | 41 ms | 9.5 |
| Rig, strip 120 by 30 mm, coils 200 mm, pole 0.5 m | 55 ms | 10.9 ms | 5.0 |
| Rig, strip 60 by 10 mm, coils 100 mm, pole 0.5 m | 16 ms | 2.0 ms | 8.2 |

A plate at rest under a travelling wave of frequency f has its most thrust near 2π f T = 1 in both models, so the frequency of most thrust at rest reads the time off directly.

## T4. The rim

A free ring at rim speed v carries a hoop stress ρ_m v². Aluminum alloy 6061-T6 at 150 m/s: 2,700 × 150² = 61 MPa against a yield of 276 MPa (from memory of the alloy's datasheet): a margin of 4.5. Its radius grows by σ R / E = 61 / 68,900 × 1 m = 0.9 mm, which closes the gap by that much. The ring of 120 by 30 mm weighs 0.12 × 0.03 × 6.283 × 2,700 = 61 kg and holds ½ m v² = 0.69 MJ at 150 m/s and 0.11 MJ at 60 m/s.

## T5. The coils

One coil: 40 turns of 6 mm² copper, 1.4 m to a turn, 56 m: 0.16 ohm at room temperature. At 100 A peak (70.7 A rms): 0.80 kW in a coil, 7.2 kW in nine. The copper warms by J² ρ / (ρ_m c) = (11.8 × 10⁶)² × 1.72 × 10⁻⁸ / (8,940 × 385) = 0.70 K in each second with no cooling: 42 K in a minute.

Inductance of one coil by the formula for a rectangle of 0.5 by 0.2 m with a conductor of 15 mm mean radius: 0.61 μH for one turn, 0.98 mH for 40. At 200 Hz and 100 A that is 123 V peak for a coil alone; its neighbors add to it.

Frequency: f = (v + v_s) / (2τ). With 0.5 m poles the wave runs 1 m for each cycle: 150 m/s and 50 m/s of slip are 200 Hz.

## T6. What a reading has to be worth

Models 1 and 4 differ by factors of 1.6 to 230 in the runs of Part D5. A thrust read to 5% or 0.5 N, whichever is more, separates them by 7 to 20 times that error. The slip is the wave's speed less the rim's: at 150 m/s and 15 m/s of slip, 0.5% in each gives 7% in the slip. The strip's resistivity moves model 4's time in proportion; 6061 changes by 0.36% for each kelvin, so the strip's temperature has to be known to 3 K for 1%.

## T7. The independent calculation

Elmer's `WhitneyAVHarmonicSolver` solves, for one frequency ω, curl (1/μ0) curl A + σ (iω A + grad V − v × curl A) = J_s with div of the conductor's current zero, on edge elements for A and nodes for V. The coils are a given current density J_s in a layer 6 mm thick: for each coil a stream function that rises from 0 at the band's outer edge to N I at its inner edge, so J_s has no divergence. The strip is a bar through the whole mesh with the conductivity 1/ρ; "Lorentz velocity" v is zero for the strip at rest. Half the rig is meshed, with the field parallel to the middle plane and to the outer faces.

Read off: the heat in the strip (the integral of J² / σ), and the push on it (the solver's nodal forces summed over the strip, and beside it the integral of J × B). Both are doubled for the whole rig.

What it shares with the four models: Maxwell's equations and the rig's sizes. What it does not share: the method (a mesh in space, against waves along the track and sheets seen from above), the code (Elmer's), and any figure of the models.

## Checks

| Check | Result |
|---|---|
| Model 4 for the rig with a finer cut (T1) | 0.4% or less at nine points |
| Round 49's solver against the Argonne strip, run again | Lift 4.21 N against 4.19 measured at the middle; the largest difference in seven places 0.22 N |
| Model 4's T against 0.10 μ0 d w / ρ | 0.096 to 0.103 for four plates |
| The book's design by model 1 | 368.0 days, 401 N, read again from round 56's long run; no file of the tool was changed |
| Elmer against model 4, the rig's strip at rest, flat ends, 3, 15 and 30 Hz | Push 8.0, 21.4, 19.3 N against 8.0, 20.9, 18.2 N; heat 28, 378, 692 W against 32, 436, 791 W. Model 1: 92, 39, 28 N |
| Elmer, 41,000 against 121,000 bricks | Push 4 to 8% apart, heat 1 to 4% |
| Elmer with the strip moving | Not usable: its two readings of the push disagree in sign (T7's term for motion on a mesh far too coarse for it) |
| `tests/test_reference_values.py` before and after | 32 passed, 11 skipped |
