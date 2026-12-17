# Round 52: derivations

Formulas for `docs/round52_carried_sled_loading_place_2026-12.md`. Tools: `tools/round52_body.py` (the engine), `tools/round52_carried_sled.py` (LAD, CHK, Parts A and B), `tools/round52_return.py` (Parts C and D), `tools/round52_launch.py` (Parts E and F). The model of the sled as a body is round 48's, P1 to P9 in `runs/round48_logs/derivations_loading_place.md`. Only what is new or changed is here.

Symbols. x is along the track, z toward the Earth (toward the floor) from the place where the magnets are on the ladders' middle line, y across the track. v is the speed over the casing, tau = 2 m the pole pitch of the bearing's magnets, omega = pi v / tau, t_c the time of the ladder's circuit, k_inf its push at full speed for each meter off the middle line, W = omega t_c. The motor's pole pitch is 6 m and k_M = pi / 6 m.

## N1. What is taken over, and what is new in the chain

Round 48's chain of 1,000 pieces of 10 m, with the frame's place, the magnets' carrier, the place across the track and the ladder's current for each piece. New:

- The spacecraft's 240 m lie at the sled's tail (0 to 240 m). Round 48 had them at 4,880 to 5,120 m. The stretch is held to one line as before. At the tail it has a neighbor on one side only.
- The motor's own force across the track has a sign: + pulls the sled to its walls, - pushes it to the middle (N4).
- A stretch of stator that is dead lies still on the casing. A piece of sled gets nothing from the motor while it is over it.
- The walls' line waves toward the floor and across the track. The ladder sees the magnets' offset from the wall's own line, and its speed.
- The floor may push sideways, by control, with up to a set share of the weight it carries (N9).

## N2. The step in time, second order

Round 48 took speeds first and then places, with every force worked from the step's start. For a light frame with heavy magnets that bounce at 40 Hz this is not good enough: at a step of 0.5 ms it takes about 10 in a second off the growth of the bounce (check in `partCHK` and the table below). The reasons are two: the damper worked with the speeds at the step's end, and the ladder's current worked with a source that lags by half a step. Here:

- places are known at the moment t, speeds and the ladder's current at t - dt/2,
- the speed is carried to t with the last step's acceleration,
- the ladder's circuit (round 48's P3.1) is carried from t - dt/2 to t and from t to t + dt/2, each half exactly for a source taken at its own middle, z - v dt/4 and z + v dt/4; the force at t uses the current at t,
- the damper uses the mean of the speeds at t - dt/2 and t + dt/2.

Growth of the bounce of the heavy magnets on the empty sled, in a second, one piece alone, against the roots of the linear equations (round 48's `bounce_growth`):

| Speed | Formula | Round 48's step, 0.5 ms | This step, 0.5 ms | This step, 0.0625 ms |
|---|---|---|---|---|
| 100 m/s | -7.55 | -12.4 | -7.65 | -7.60 |
| 150 m/s | +11.82 | +1.2 | +11.29 | +11.79 |
| 200 m/s | +15.54 | +1.3 | +15.25 | +15.50 |
| 300 m/s | +3.58 | -8.9 | +3.49 | +3.59 |
| 500 m/s | -1.62 | -11.5 | -1.65 | -1.63 |

**At high speed.** When omega dt is more than 2.5 (above 3,180 m/s at 0.5 ms) the ladder's current turns by a good part of a full turn in one step, and at omega dt = 2 pi it would seem to stand still. The current then follows the magnets at once, with a first correction for their movement. From t_c (a' - i omega a) + a = - t_c (g' - i omega g), with a' = i omega g' / (1/t_c - i omega) put in from the first approximation:

    a = [ i omega g - g' (1 + i omega / (1/t_c - i omega)) ] / (1/t_c - i omega)

Its real part gives the spring k_inf W^2 / (1 + W^2) and the damper k_inf t_c (1 - W^2) / (1 + W^2)^2 of round 48's P3.

## N3. The hold between a wall's two faces, for tall magnets

Round 48's P5 took the hold as a constant times the square of the offset z from the middle line. The force is the ladder's current times 2 S''(g_y), the second change of one face's flux with its distance from the ladder (S the flux of one face, g_y that distance). Far from a coil the flux falls ever more slowly with distance, S'' is above zero, and the sled is held to the middle. Close to a wide, tall coil the flux falls slowly at first and then faster: S'' is below zero, and the ladder pushes the sled to a wall. The rails lie level with the middles of the magnets' halves. With magnets 0.5 m high and the rails 0.114 m away they are beyond the turning point. With magnets 0.8 m high and 0.106 m (0.090 m along the rest of the sled) they are near it. So the hold is worked out wave by wave at each offset (round 48's `LadderX.side`) and used as a curve. Two other methods agree: round 42's `side_stiffness` on its circuit model (within 2 to 12%), and the plain difference of the flux when the two faces are moved by 2 mm.

## N4. A motor that pulls, and one that pushes

Round 43's Q5: a stator wave K in the sled's field B gives the thrust (K B / 2) sin(delta) and a pull toward the stator (K B / 2) cos(delta) on each square meter. Both walls together, the sled off the middle by y:

    force off the middle = k_M F cot(delta) y       for the thrust F

At 60 degrees that is a pull to the nearer wall. At 120 degrees the thrust is the same and the sign is the other: both stators push the sled away, and it is held to the middle with the same 2.52 kN/m on each meter at full thrust.

**The voltage tells which one the simulation has.** The coil's terminal voltage is the phasor sum of the back-EMF E and the coil's own X I. If the stator's flux lies with the sled's (the two attract), |V|^2 = E^2 + (X I)^2 + 2 E X I cos(60 degrees). If it lies against it (they repel), the last term has a minus. `lsm_physics.calc_coil_voltage` is called by `lsm_simulation.py` with demagnetizing=True, which is the minus. So the 83 kV at 30 km/s belong to a motor that pushes the sled to the middle. The same thrust with the pull would take 118.5 kV.

**What the push does not give.** It is a spring and no damper. The bare sled (390 kg on a meter) swings on it with 2 pi sqrt(m / k) = 2.5 s at full thrust. Waves of the length v x 2.5 s in the stators' line drive that swing.

## N5. A ladder that lies flat

The same ladder turned on its side: two rails along the track, side by side, and split magnets above it on one face. A move across the track is to it what a move toward the floor is to the standing ladder. With one face in place of two the flux is half, so for the same magnets the hold is a quarter of one wall's. No current flows while the sled is in the middle. With the sled off the middle the ladder also pushes the magnets up, with a force that goes as the square of the offset. Round 45's `Ladder` with one face gives the hold, the drag and that lift. In the runs it is one circuit of its own (P3.1 with y for z).

**Joined walls.** A join between the two walls' ladders can carry only what a move across the track puts into them. Around a cell that is nothing while the magnets are on the middle line, because a split magnet's two halves cancel there at any distance. Along both rails together there is a flux from the halves' inner bars, and it does change with the distance to one face; but the other face goes the other way, so to first order the sum does not change.

## N6. What the tape takes when a magnet's current is changed

A strip of width w that carries its critical current I_c across its width in a field across it has a magnetic moment I_c w / 4 on each meter. When the field across it changes by dB, the heat is I_c w dB / 4 (the critical state, for fields far above the one that fills the strip; Brandt and Indenbom's strip, round 48's T1, has the same limit). The heavy magnets' tapes lie in a field that is 3.2 T across them as a mean over the places looked at. I_c is taken at each moment's field.

## N7. The bounce while the sled brakes

The growth of the bounce s(v) is read from the roots at each speed. Over a braking at the deceleration a the bounce doubles

    n = (1 / ln 2) x integral of max(s, 0) dv / a

times over. Below about 10 doublings (a thousandfold) a start of a few hundredths of a millimeter stays inside the room. This is a guide to the runs, not a replacement for them: the floor's own spring and the waves in the walls are not in it.

**The soft setting.** On the empty sled the heavy magnets (576 kg on a meter) sit on the ladder's spring and the frame (371 kg) hangs on them by the carriers' spring and damper. With a stiff spring and a strong damper the two move as one, and nothing takes the bounce out. With the spring at a quarter of the launch's and the damper at a few hundredths, the frame swings against the magnets at nearly their own frequency and its damper takes out more than the ladder puts in. This is a tuned damper, with the frame as its weight.

## N8. Strips and zones

Floor for the launch: the sled's length plus the distance to the end of the hand-over. Floor for the stop: the sled's length plus v_2^2 / (2 a). Strip: 1.5 times the longer. Coast to the next of N evenly spaced zones: the launch's and the braking's distance D, up to the next whole multiple of L_ring / N, at the release speed. A missed zone: speeding up over half the distance to the next at F / m, with F = 83.29 MN up to 5 km/s and 416 GW / v above, and slowing down over the other half.

## N9. The floor as a slow motor across the track

The floor's push on a square meter is p cos(k s) outward and p sin(k s) sideways, for a pattern that lies s off the sled's (round 43's Q2), k = pi / 2 m for the first wave. If neighboring coils of the floor can be fed apart, the pattern can be moved and the sled follows it, trailing by s:

    push across = weight x tan(k s)

The sled runs off a pattern that stands still with a doubling time of ln 2 / sqrt(a_0 k'), 0.18 s, so the pattern has to be moved with the sled's measured place. Over a distance D across the track each coil's current turns over D / 4 m times. The tape's heat for each turn is at most that of a strip in the floor's whole field across it.

## N10. A row of magnets in a stator coil

The field of the row at the distance y, along the stator coil's plane, has the first wave b_1(z) cos(pi x / 2 m). A coil whose two sides are 6 m apart links

    flux = (integral of b_1 dz) x (2 / k) |sin(k x 3 m)|,      k = pi / 2 m,   |sin(3 pi / 2)| = 1

so a third of one pole's flux is left over, and the voltage is N omega times that at omega = 2 pi x 7,500 Hz at 30 km/s. The field is summed over 61 poles from the windings (round 48's S10).

## N11. The heat in a strand

Looked up (lookup L12 of `runs/round54_logs/lookup_notes.md`): a round wire of the diameter d in a field across it that changes as one sine of peak B at f takes pi^2 B^2 d^2 f^2 / (8 rho) on each cubic meter, in a field along it half of that, and a flat piece of the width d in a field along its face pi^2 B^2 d^2 f^2 / (6 rho). In terms of the field's rate of change the round wire takes d^2 <(dB/dt)^2> / (16 rho).

The field at a rail is not one sine. Written as waves B_n of the frequency n f, the mean of (dB/dt)^2 is the sum of (2 pi n f)^2 B_n^2 / 2, so the heat is that of one sine with B^2 replaced by the sum of n^2 B_n^2. The magnets are 1.9 m long with 0.1 m between neighbors, and the rails lie 0.1 m away, so the field turns over within a few tens of centimeters of the 2 m. The sum of n^2 B_n^2 is then 3 to 4 times the sum of B_n^2 under the spacecraft and 7 times along the rest. The rail's own current adds the field inside a round cable that carries it evenly: mean square half of the square at its face.

**Why round 45's check did not show it.** Round 45's run of a strip cuts each rail into filaments and counts the flux between them from the magnets' long bars, which is the change of A_x with height. The other half of the field through a strip, the change of A_z along the track, comes from the upright bars at the magnets' ends, and the run has no loop that links it. With the long bars alone the sum of waves is 1.60 times the formula, and the run gave 1.58. With all four bars it is 3.35.

## N12. The frame's pull

The motor pushes every meter of sled with f = F / L. The spacecraft's stretch of mass M_z and length 240 m needs M_z a. The frame carries the difference, M_z a - 240 f, at the stretch's edge. With the spacecraft at the tail all of it is a pull from ahead. With the spacecraft in the middle half is a pull from ahead and half a push from behind.
