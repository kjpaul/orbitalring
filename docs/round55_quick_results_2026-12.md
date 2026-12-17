# Round 55: the quick results

17 December 2026. The ring's LIMs and the deployment by thrust model 4. All runs are SIM, with the larger time steps (10 s on the first day, then 100 s, and 500 s after five years). The book has 368 days and 401 N for a LIM at the end.

**In three sentences:**

1. With each LIM site on its own, as the design has it, no width of titanium aluminide plate deploys the ring in less than about 2,150 days, which is six years.
2. Spreading the ends of the turns is needed, because with flat ends the cable stops gaining speed at 3 to 8 m/s past the casing, and widening the plates to your 2.2 m takes the time from 7.4 years to 6.0.
3. Only when all the sites run in step does the time come under two years, 708 days with your 2.2 m plate, and that is a comparison and not the design.

| Case | Ends of the turns | Sites | Days | Thrust of a LIM at the end |
|---|---|---|---|---|
| **The book's run (model 1)** | Not in the model | Not in the model | **368** | **401 N (41 kg)** |
| **The design as it is:** plate 1.2 m, middle turn 2 m | Flat | Each on its own | Never, stops at 3 m/s | 0 |
| The same | Spread over 33 m | Each on its own | 2,704 | 49 N (5.0 kg) |
| **The plate the coils need:** 2.87 m, middle turn 2 m (coil edge at 2.67 m) | Flat | Each on its own | Never, stops at 8 m/s | 0 |
| The same | Spread over 33 m | Each on its own | 2,148 | 58 N (5.9 kg) |
| The same | Flat | In step (comparison) | Never, stops at 8 m/s | 0 |
| The same | Spread over 33 m | In step (comparison) | 523 | 380 N (39 kg) |
| **Paul's plate:** 2.2 m, coil edge at 2 m | Flat | Each on its own | Never, stops at 8 m/s | 0 |
| The same | Spread over 33 m | Each on its own | 2,184 | 57 N (5.8 kg) |
| The same | Flat | In step (comparison) | Never, stops at 8 m/s | 0 |
| The same | Spread over 33 m | In step (comparison) | 708 | 280 N (29 kg) |
| 2.87 m, hardware held at 10,686 kg | Spread over 33 m | Each on its own | 2,153 | 58 N (5.9 kg) |
| 2.2 m, hardware held at 10,686 kg | Spread over 33 m | Each on its own | 2,187 | 57 N (5.8 kg) |
| Either plate, hardware held | Flat | Each on its own | Never | 0 |

Notes:

- The kilograms in the last column are the mass that the force would hold up at sea level.
- All model 4 rows but the two "held" ones count the plates' added mass, with the ring sized again for it. It hardly matters.
- Model 4 runs with the slip held at the plate's best value within Table 9.1's 5 to 200 m/s. The book's own slip rule was set up for model 1's plate and is slower here: 2,563 days for the 2.2 m plate on its own and 1,043 in step. The design as it is then stops at 0.1 m/s.
- Both wide plates follow your rule of 20 cm more than the coil's outer edge. They differ in what the "2 m" of the coil measures.
- The two cases under two years were then run at the full time step: 694 days for your 2.2 m plate and 513 for the 2.87 m plate. The report is `docs/round55_ring_lim_fourth_model_2026-12.md`.
