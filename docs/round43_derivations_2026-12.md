# Round 43 derivations: coils in the track, fed coils, dampers, and a release spread over time

Formulas Q1 to Q9 for `docs/round43_track_coils_and_dampers_2026-12.md`. Tool: `tools/round43_track_coils.py`. Every figure in the report that is marked FORMULA comes from one of these or from round 42's Z1 to Z9 (`docs/round42_derivations_2026-12.md`), worked on figures that a run or the book gives.

Symbols: x is along the track, y is across it, g is the gap between the face of the sled's winding and the face of the track's winding. mu0 is 4 pi x 10^-7. A "row" is a set of windings whose coil sides run along the track, with a pole every tau across it. k = n pi / tau for the n-th wave of the row, n odd.

## Q1. Coil against coil, with no iron

**The rows as sheets.** A row whose coil sides carry NI ampere-turns each, one coil side to a pole pitch and each w_c wide, is a sheet of current that alternates across the track. Its n-th wave has the amplitude (the same form as round 42's windings, `sheet_amp`)

    K_n = (2 NI / tau) sin(u) / u,   u = k w_c / 2

A winding of depth d instead of a thin sheet has each wave weakened by (1 - exp(-k d)) / (k d), counted from its near face.

**The force.** A sheet K_t cos(k y) makes a field of size (mu0 K_t / 2) exp(-k g) at the distance g, and that field turns once in a wave length. A second sheet K_s cos(k y) lying in it, pole over pole, feels on each square meter

    p_n = (mu0 / 4) K_s K_t exp(-k g)

toward the first sheet if facing coil sides carry current the same way, and away from it if they carry it opposite ways. The whole pull is the sum over the waves. With the sled moved dy across the track each wave has the factor cos(k dy), and there is a force across the track of the sum of p_n sin(k dy), back toward the middle when the rows pull.

**What sets the currents.** Only the product K_s K_t is fixed by the load. The tape on each side then follows from the largest field in its winding, which is the winding's own field (Z5) with the other row's field at that place on top.

**Check.** For thin sheets with nothing in hand the brief's hand figure follows: K = sqrt(4 p / (mu0 exp(-k g))) = 2.18 MA/m for 0.8 MPa, a pitch of 0.5 m and 100 mm.

**What it leaves out.** The ends of the rows, the floor's edges, and any change along the track (see Q6).

## Q2. Which way it is unstable

With the currents held, the energy that the two rows share is W(g, dy) = - sum of (p_n / k) exp(-k dg) cos(k dy) for rows that pull. It is the same all along the track. Each term obeys

    d2W/dg2 + d2W/dy2 = 0

because the field between the rows has no sources. So for every wave the stiffness toward and away from the track and the stiffness across the track are equal and opposite:

    rows that pull:  gap  - sum of k p_n   (runs away),   across the track  + sum of k p_n   (centered)
    rows that push:  gap  + sum of k p_n   (holds),       across the track  - sum of k p_n   (slides off)

This is Earnshaw's theorem for this layout [1]. Rows of the same pitch that push and pull side by side add their forces and their stiffnesses alike, so any pattern of them is the same as its net.

**Two pitches.** Rows of different pitches do not act on each other (their waves do not match). With pull rows of pitch tau_1 carrying F_1 and push rows of pitch tau_2 carrying F_2, the net pull is F_1 - F_2 and the gap's stiffness is k_2 F_2 - k_1 F_1. With tau_2 = tau_1 / 2 the gap holds itself when F_2 is more than the load. The sum rule still holds, so the sled then slides off across the track with the same stiffness.

## Q3. How fast the gap runs away

For rows that pull a load of mass m on each square meter at the acceleration a, p = m a at the gap of balance and the stiffness is - k p for the first wave. A gap error then grows as exp(t / T) with

    T = sqrt(m / (k p)) = sqrt(tau / (pi a))

whatever the gap. The tool uses the sum over the waves, which gives a slightly shorter time (49.7 ms against 50.7 ms for 1 m at 12.6 g).

## Q4. A coil that is closed on itself

A track coil of inductance L with the current I, under magnets of the current I_s with the mutual inductance M(g). The force is I_s I dM/dg. If the coil is closed with no resistance, L I + M I_s stays as it was, so dI/dg = - (I_s / L) dM/dg, and

    dF/dg = I_s I d2M/dg2 - (I_s dM/dg)^2 / L

The second term always pushes back. For one wave, M goes as exp(-k g), and the second term is the share

    kappa = M I_s / (L I) = W_shared / (2 W_own)

of the first, where W_shared = M I_s I is the energy the two rows share and W_own = L I^2 / 2 the coil's own. The coil's current also falls by the share kappa as the magnets arrive over it. For a square meter, W_shared = sum of p_n / k and W_own = sum of mu0 K_t^2 / (4 k) (the field on both sides of the sheet). The stiffness keeps its sign as long as kappa is less than 1 (one side closed) or 2 kappa less than 1 (both sides closed).

## Q5. A synchronous motor's pull toward its own wall

A stator wave K cos(k x - delta) in the field B of the sled's magnets, which has the same pole pitch. On each square meter, averaged along a wave:

    along the track   (K B / 2) sin(delta)
    toward the stator (K B / 2) cos(delta)

For delta between 0 and 90 degrees the stator pulls the magnets toward it; between 90 and 180 degrees it pushes them away for the same thrust. Both go as exp(-k x gap) with the motor's own k = pi / pole pitch.

**Two walls.** With the same angle on both walls and the sled in the middle the two pulls cancel. Off the middle by dy the net is 2 k dy times one wall's pull: a stiffness of k F cot(delta) for the thrust F, off the middle when the walls pull and toward it when they push.

**By control.** With the angles delta + e on one wall and delta - e on the other, each wall giving half:

    thrust kept = cos(e),    net pull to one wall = sin(e) x thrust

## Q6. A row made of many coils

Coils laid end to end with the same current make the same field as one long coil, except near a join. At a join the two end legs carry the same current opposite ways, a distance s apart. The tool sums straight filaments (Biot and Savart) for a row of coils 20 m long and 0.6 m wide and reads the field through the floor's plane over a join against the field between joins. Seen from the height z the dip is 1.1 to 1.7 times s / z of the field for s well below z (1.4 times at 140 mm).

**The pulse.** A magnet that passes a join at the speed v sees the dip for about 2 z / v.

**Where its heat goes (estimates).** A metal wall in a field pulse of the size dB that lasts t_p takes the field's energy in its skin: about (dB^2 / 2 mu0) x sqrt(rho t_p / (pi mu0)) on each square meter. A bare tape in the pulse loses at the most w I_c dB / 2 for each meter (Q7 with half the dip as the amplitude).

## Q7. What a superconducting tape loses when something alternates

A tape of width w and critical current I_c.

**Its own current alternating** with the peak F I_c (Norris, a thin strip [2]), for each meter of tape and each cycle:

    Q = (mu0 I_c^2 / pi) [ (1 - F) ln(1 - F) + (1 + F) ln(1 + F) - F^2 ]

**A field across its face alternating** with the amplitude B_a, large enough to enter the tape fully (Brandt and Indenbom [3]): the tape's screening currents make the moment I_c w / 4 for each meter, turned over twice a cycle, so

    Q = w I_c B_a

for each meter and each cycle. A field that lies along the tape's face loses far less. The report takes a tenth where it says "edge on" [ASSUMED].

**A step that comes and goes** (the craft passing over the track's coils) is one cycle with half the step as its amplitude.

These are for a tape by itself. Tapes stacked in a winding screen each other in part, which the report does not work out.

## Q8. A release spread over time

**The lines.** The craft's hold falls evenly from F to nothing over T. The sled is held to the ring's curve and the craft is let go of it by degrees, so the craft moves outward from the sled with the acceleration a t / T, where a is the net outward acceleration at the release (Z1). At the end of the spread:

    speed of leaving    a T / 2
    line paid out       a T^2 / 6
    work in the spools  F a T^2 / 24
    largest power       (2 / 27) F a T    (at two thirds of the spread)

The line's section is F over its working stress, and its mass that section times its density times the line paid out.

**The sled gets ahead.** While the craft moves outward by r(t) it falls back along the track by twice the ring's turning rate times the time-sum of r: (v / R) a T^3 / 12 at the end of the spread. If the motor stays on, the sled also gains a_thrust T^2 / 2.

**The craft's path.** It keeps being turned toward the ring's curve by the mean of the pull, so its path at the end is turned by a T / (2 v) against a sudden release at the start: the same as a sudden release half the spread later.

**The ring's answer.** Round 35's model of a planned release is linear while nothing in it is at a limit: masses, springs, a cable under tension, and a control law that is a sum of terms. The ring is the same all along, so a release that starts later by dt gives the same answer later by dt, at the same place measured from the sled. A release spread over T in n equal steps therefore gives

    e_T(xi, t) = (1 / n) x sum over i of e_0(xi, t - i T / n)

where e_0 is the gap error of the sudden planned release in the sled's frame (xi measured from the sled). The tool takes e_0 every 0.1 s from 3 s before the release to 7.6 s after it and holds it steady before that.

## Q9. The sled on the ladders' spring, and three kinds of damper

**The model.** For each meter under the craft: the craft and frame of mass M, and the magnets' carrier of mass m. Between them a spring k_2 and a damper c. Between the carrier and the wall the ladders' push, which is round 42's curve L(z) of the magnets' offset z from the wall's middle line (zero at the middle, a peak at z_peak). The wall's middle line waves as w(t) = A sin(2 pi v t / lambda). Both masses are pushed by the net acceleration a.

    M z_M'' = M a - k_2 (z_M - z_m) - c (z_M' - z_m') + f_a
    m z_m'' = m a + k_2 (z_M - z_m) + c (z_M' - z_m') - f_a - L(z_m - w)

f_a is a driven actuator between the two, set to - c_sky z_M'. The tool steps this in time (SIM) and counts the craft's load, the magnets' offset and the power c (z_M' - z_m')^2.

**With a straight spring** k_1 in place of L the answer to a wave of one unit at the frequency f follows from the two equations with z going as exp(i omega t); the tool uses it to pick the damper and to check the run (the magnets' swing for a wave of 0.1 mm: 2.01 in the run against 2.01, and 1.21 against 1.22).

**Why the spring has to be soft.** With c very small the craft bounces on k_1 k_2 / (k_1 + k_2), and with c very large on k_1, both undamped. The most damping lies between, and it grows with k_1 / k_2: the damper only works on the share of the bounce that the spring k_2 takes. A force f_a between frame and carrier is under the same rule. The carrier is light, so it passes f_a on to both springs, and the share k_2 / (k_1 + k_2) of it comes straight back to the frame through k_2. What is left on the frame is f_a k_1 / (k_1 + k_2).

**An eddy-current damper.** A plate of conductivity sigma, thickness t and area A that moves at the speed u across a field B carries the current density sigma u B and feels sigma B^2 t A u: a damper of c = sigma B^2 t A.

**A driven coil.** A coil in a field B at the current density J gives B J for each cubic meter of copper, and loses rho J^2 there.

## References

[1] Earnshaw, S., "On the nature of the molecular forces which regulate the constitution of the luminiferous ether", Transactions of the Cambridge Philosophical Society 7 (1842) 97 to 112. Cited from memory; not looked up again in this round.

[2] Norris, W. T., "Calculation of hysteresis losses in hard superconductors carrying ac: isolated conductors and edges of thin sheets", Journal of Physics D: Applied Physics 3 (1970) 489. Cited from memory; not looked up again in this round.

[3] Brandt, E. H. and Indenbom, M., "Type-II-superconductor strip with current in a perpendicular magnetic field", Physical Review B 48 (1993) 12893. Cited from memory; not looked up again in this round.
