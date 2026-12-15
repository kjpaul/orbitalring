# Round 45 derivations: the ladder wave by wave, its conductors, its load path, its heat, and the sled on it in time

Formulas L1 to L8 for `docs/round45_ladder_verification_2026-12.md`. Tools: `tools/round45_ladder_check.py` (Parts A to E and G, formulas L1 to L8) and `tools/round45_cold_and_heaviest.py` (Parts F and G item 5, formulas V1 to V12 at the end of this file; their sources are the report's F1 to F22). Every figure in the report that is marked FORMULA comes from one of these, or from rounds 42 to 44 (Z1 to Z9, Q1 to Q9, R1 to R7), worked on figures that a run, the book or a cited source gives. Sources are numbered as in the report.

Symbols: x is along the track, y through the wall, z along the wall's height, measured from the ladder's middle line. p is the distance between rungs (the cell), hc the distance between the two rails, tau the magnets' pole pitch, v the sled's speed. mu0 is 4 pi x 10^-7.

## L1. The ladder as a network, solved wave by wave

**The network.** One wall's ladder lies in the plane y = 0. Two rails run along x at z = +hc/2 and z = -hc/2. A rung joins them every p. Each rail is cut, across its section, into filaments. Each rung is cut the same way. At each rung's end all the filaments of the rail and all the filaments of the rung meet in one node. So in cell j the unknowns are: the current I(j, a) of each rail filament a between node j and node j+1, the current G(j, b) of each rung filament b from the lower node to the upper one, and the two nodes' potentials phi_u(j) and phi_l(j).

**The equations.** For each rail filament, between its two nodes:

    R_a I(j, a) + d/dt [ sum over all filaments of M I + magnets' flux ] = phi(j) - phi(j+1)

For each rung filament, between the lower node and the upper one:

    R_b G(j, b) + d/dt [ sum of M G + magnets' flux ] = phi_l(j) - phi_u(j)

At each node the currents add up to nothing:

    upper node j:  sum_a I_u(j-1, a) - sum_a I_u(j, a) + sum_b G(j, b) = 0
    lower node j:  sum_a I_l(j-1, a) - sum_a I_l(j, a) - sum_b G(j, b) = 0

"The magnets' flux" for a filament piece is the line integral of the magnets' vector potential along it (L3). Rail pieces couple only to rail pieces and rung pieces only to rung pieces, because the two run at right angles.

**Waves.** The ladder is the same in every cell. So every quantity is written as a sum of waves along the cells, exp(i theta j) with theta = 2 pi m / N for a window of N cells. A row of magnets that moves at the speed v makes a source that, for the wave m, turns in time as exp(-i omega t) with omega = k v and k = theta / p. The equations are linear, so each wave is solved by itself. For one wave they are a small set of linear equations: one for each filament and two for the nodes. The tool solves them for every wave (16,384 cells in the window at the most) and adds the waves up.

**What this gives that round 42's circuit model does not.** The current finds its own place across each conductor (skin and proximity effects, and the sharing between strips). The row of magnets has a front and a tail. There is no time step: for a ladder that is the same all along and a row that moves at a steady speed the answer is exact, with the row's ends in it.

**What it does not give.** A ladder that changes along the track (a cut rail, an open section, a joint), a speed that changes during the pass, and conductors that change their resistance as they warm. Cells beyond the window are left out of the inductance sums. They matter only to waves as long as the window, and the check on the window's size (Part CHK) shows no change from 2,048 to 16,384 cells.

## L2. The inductances

Two straight parallel filaments of the lengths l_1 and l_2, a distance d apart, with their ends at a_1, b_1 and a_2, b_2 along their common direction, have the mutual inductance (Neumann's formula for straight parallel pieces, as in round 42's `m_par`):

    M = (mu0 / 4 pi) [ F(b_2 - a_1) - F(a_2 - a_1) - F(b_2 - b_1) + F(a_2 - b_1) ],    F(u) = u asinh(u / d) - sqrt(u^2 + d^2)

For a piece with itself, d is the geometric mean radius of its section, 0.2235 (a + b) for a rectangle a by b. Rail pieces in cells j and j' are parallel pieces of length p, in line or side by side. Rung pieces are parallel pieces of length hc, side by side, (j - j') p apart. For each pair of filaments the tool sums M over all the cells with the wave's phase, which is a Fourier sum of M against the number of cells between them.

## L3. The magnets' flux, the forces and the heat

**Flux.** A magnet is a rectangular winding on each face of the wall, split into two parts along its height (round 42's split magnet). Its winding section is cut into nf x nf filaments. The flux of one straight piece of the magnet through one straight piece of the ladder is the same M of L2 times the magnet's ampere-turns. Pieces at right angles give nothing. The row is a train of n magnets with alternating sign, tau apart: for each wave the sum of (-1)^q exp(-i theta q tau / p).

**Forces.** The force on the magnets in a direction s is the sum over all the pieces of the ladder of (the piece's current) x (the change of the magnets' flux in the piece when the magnets move a small step in s). The tool takes the change toward the middle line (the push that carries the load), away from the wall (for the check against the Inductrack, magnets on one face), and along the track (the drag, where the change is -i k times the flux for each wave).

**Heat.** Each filament's resistance times its current squared, summed over the waves. For each filament the heat a whole pass leaves at one place, for each cubic meter, is its heat in one cell over the pass divided by its volume in the cell.

**Checks (Part CHK).** Drag times speed equals the heat to six figures. With the current filling each conductor the push agrees with round 42's model to 1 part in 1,000 at 1 and 30 km/s and to 7 in 1,000 at 100 m/s.

**Against the Inductrack** (Post and Ryutov [1]). For a ladder under an array of magnets their formulas give lift / drag = omega L / R and lift = (its limit) / (1 + (R / omega L)^2), with L and R of one circuit. Their array's field falls off with the gap as exp(-k gap), and that is where the simple ratio comes from: lift is current times the field's change with the gap, drag is current times its change along the track, and for such a field the two changes are equal in size. This round's magnets are 0.5 m high beside a 2 m pole, so their flux falls off with the gap faster than exp(-k gap): 2.7 times as fast in a rail and 1.9 times in a rung, by the model's own flux. The run gives lift / drag = 2.5 x omega L / R at every speed from 10 to 3,000 m/s, which lies between those two, and the rise of the lift with speed follows 1 / (1 + (R / omega L)^2) to 4% at 100 m/s and 0.3% at 300 m/s.

## L4. Eddy currents inside a strand

A flat piece of metal of the width d lies with its face across a field that alternates with the peak B at the frequency f. With the piece thin beside its skin depth, the heat for each cubic meter is (Sumption and others [9], for the metal of a tape in a field across it; it is the mean of (dB/dt)^2 d^2 / (12 rho))

    P / V = pi^2 (B d f)^2 / (6 rho)

At the rails of round 42's ladder at the release, B is 4.9 T at the peak (4.5 T root mean square along a pole) and f = v / (2 tau) = 7.5 kHz. The heat goes as d squared. The drag it adds is the heat in all the strands of a meter of ladder under the craft, over the speed. Since f goes as v, this drag goes as v, and the heat of a pass (heat times the pass's time, 240 m / v) goes as v as well.

**Used for a strand.** The tool uses this figure for a strand of the diameter d. A round strand has less metal far from its middle than a flat piece of the same width, so it heats less. The formula for a round strand was not looked up, so the flat piece's figure stands, on the cautious side.

**Check.** A solid strip 1 mm thick, cut fine, with no load: the run of L1 gives 1.3 times the formula (1.5 at 0.5 mm, 0.9 at 2 mm). The run has both parts of the field and the strip's two dimensions, the formula one of each.

**What a transposed cable does.** In a cable of insulated strands that change places along its length, each strand links the same flux over a full turn of the cable's lay, so the load's current is shared equally and the cable behaves as a conductor that the current fills. That holds when the lay is short beside the distance over which the field changes along the track, which is the pole pitch of 2 m. What is left is the eddy heat inside each strand, above.

## L5. The load path

**The swing of the force along the track.** A rail's force for each meter is its current times the field across it. Both change sign together from pole to pole, so the force keeps its sign and swings between nothing and a peak twice in each 4 m. The peak over the mean is read from the run's currents: (largest current squared) / (mean of the current squared). It is 1.16, not 2, because the current under a pole is nearly flat-topped.

**Stresses.** Force on each meter over the area that takes it: the wall's thickness for the pull along the wall's height, the cable's width through the wall for its seat, the cable's height for a bond on one face.

**Rail against rail.** Two long parallel currents I, hc apart, opposite: mu0 I^2 / (2 pi hc) on each meter.

**Buckling of the wall below the lower rail.** A strip of the thickness t and the height h, held at its foot and free at the top, loaded along its height on each meter of its length. Euler's load with the effective length 2 h (fixed and free ends) [16]:

    P_cr = pi^2 E t^3 / (12 (2 h)^2)      for each meter

The free top is the cautious case: the ladders also push the wall back toward the middle between the magnets' two faces, which the formula takes no credit for. The fibres run along the wall's height, so E is the laminate's modulus along the fibre.

**Fatigue.** The count of load swings at one place: (240 m / tau) for a pass, five passes a launch, seven launches a day. For glass and epoxy in pulsed tension, S = A N^B with A and B as measured [14].

## L6. Drag on the magnets from a conducting sheet

A thin sheet of the thickness t and the resistivity rho lies across a field whose part through the sheet has the root mean square B along the track and changes sign every tau. With w = 2 rho / (mu0 t), the drag on the magnets for each square meter of sheet is (the thin-sheet result that round 42's Z2 uses for its plate, written for the field at the sheet)

    drag = (2 B^2 / mu0) (v / w) / (1 + (v / w)^2)

For v far below w this is B^2 v t / rho: the sheet's own currents are too weak to change the field. For v far above w the sheet keeps the field out and the drag falls again. For a sheet that conducts differently in its two directions the tool uses the conductivity that the eddy currents' loop has to cross: with every fibre along the wall's height, the currents must cross from fibre to fibre along the track, so the figure across the fibres governs. A thick conductor: drag = (B^2 / mu0) k delta for each square meter, with delta the skin depth at the frequency v / (2 tau) and k = pi / tau.

## L7. Cooling by radiation

A wall at the temperature T among surroundings at T_0, with the emittance e, loses e sigma (T^4 - T_0^4) from each square meter. For a small difference this is 4 e sigma T_0^3 (T - T_0). With the mean heat P on each meter of ring and the area A on each meter:

    T - T_0 = P / (4 e sigma T_0^3 A)

A mass m on each meter with the heat capacity c loses a rise with the time constant m c / (4 e sigma T_0^3 A). The halving time is 0.693 times that. If each launch adds the rise dT and the launches are t_L apart, the rise just after a launch settles at dT / (1 - exp(-t_L / time constant)).

## L8. The sled on the ladders in time

**The bodies.** The spacecraft and the sled's frame are one stiff body of the mass M and the length 240 m. It moves toward and away from the walls' middle line (z_f) and tips (theta). Under it are 8 carriers of magnets, each with its own mass and its own offset z_i. Each carrier is tied to the frame by a spring k_2 and a damper c_2 (round 43 Part C's values for a spring as stiff as the ladders).

**The ladders' push** on a carrier is read from this round's curve of push against offset at 30 km/s (L1, out to 300 mm): it rises to its peak at 75 mm, falls, and turns the wrong way beyond 150 mm. The curve is scaled so that its peak is the stated margin times the release load. It is multiplied by (omega t_c)^2 / (1 + (omega t_c)^2), with omega = pi v / tau and t_c the cell's time, for the loss of push at low speed (L3). The offset is measured from the walls' middle line at the carrier's place, which waves or steps as the wall does.

**The load** is the launch's own: the net of the sled's acceleration toward the Earth's centre and the weight, a_net(v) from the run of `lsm_simulation.py` (round 44's `a_net`).

**The equations.**

    m_c z_i'' = m_c a + k_2 (z_f + theta x_i - z_i) + c_2 (z_f' + theta' x_i - z_i') - F_ladder(z_i - wall_i)
    M z_f'' = M a - sum of the carriers' spring and damper forces
    J theta'' = - sum of (the same forces) x_i

stepped with a step of 0.5 ms (the bounce is a few hertz). A carrier whose offset reaches the end of the curve is lost and the run stops.

**What is in it and what is not.** In: the real curve with its fall beyond the peak, walls that are not straight, the frame as a body that tips with carriers under it, the launch's changing load and speed, lost magnets, an open length, a step in the walls. Not in: the frame's bending, the casing's own movement as a moving body (the walls' waves stand in for it), the ladders' currents taking time to build (the cell's time of 15 ms is short beside the bounce's period), and anything across the track.

## V1 to V12. Parts F and G item 5 (the sled's cold; the heaviest spacecraft)

**V1. The same windings at another temperature.** A winding built with N tapes at the current I0 each, with the field B0 in it. At another temperature its tape's limit is Ic(T, B). The winding has no iron, so its field goes with its current. It carries the share x of its built current, where x I0 = half of Ic(T, x B0). The ladders' push at a given offset goes as x squared (round 42: the push goes as the square of the magnets' ampere-turns). For the fed floor the pull goes as the sled's current times the track's, and the floor keeps its design figure kappa (the current the sled takes off a closed length, over the current left) only up to the share x squared of the load. Leaves out: the angle of the field to the tape; the field of the facing magnets falling a little differently from the winding's own; any change of the half-of-the-limit rule with temperature. Tape A between 30 and 92 K is assumed to fall as one other sample was measured to fall.

**V2. The heat into the cold.** Heat = (watts for a square meter of insulation) x (cryostat wall) + (strap area / strap length) x (the strap's conductivity summed from the cold end to the warm end). Strap area = 1.25 x load / 275 MPa. With a shield the strap is held at the shield's temperature part way, and the wall figure to the cold is the small one. Boiled mass = heat x time / latent heat. For a shield cooled by vapor: vapor needed = shield's heat x time / the vapor's heat between 20 K and 70 K. Leaves out: the heat that the ladder's field leaves in the windings and cryostats (Parts C and D); pipes, valves and current leads; the tank's own leak; the change from ortho to para hydrogen, which the stored liquid has already made.

**V3. The change of cryogen.** Heat = cold mass x (heat capacity summed from 20 K to T). Hydrogen = heat / latent heat if only the boiling is used, and heat / (latent heat + half of the vapor's heat between 20 K and T) if the vapor leaves at the winding's mean temperature on the way down. Leaves out: the cryostat's warm parts, the pipes, the time the flow takes, and the heat capacity of formers that are not copper or steel.

**V4. Where vented gas goes.** Seen from the sled, free gas falls away with the acceleration g less v squared over r, where v is the sled's speed in space: the same figure that loads the bearing, read from the launch. Its orbit is that of a body let go level at the ring's radius at that speed: semi-major axis a = 1 / (2 / r less v squared / GM). Below the orbital velocity the ring's height is the top of the orbit and the bottom is 2a less r. Above the escape velocity, the root of 2 times the orbital velocity, it does not come back. Leaves out: the gas's own speed of about 1 km/s, which spreads it, and collisions.

**V5. The pressure near a vent.** Gas that leaves a point at the rate m' and spreads evenly into a half space at its mean molecular speed u has the density m' / (2 pi r squared u) at the distance r, and the pressure density x R T / M. u = root of (8 R T / (pi M)). From a line of vents that lets out m' on each meter, into a half space: density m' / (pi r u). An estimate. Leaves out: the shape of the jet, which is stronger ahead of the vent and weaker to its sides and back; the gas's fall away from or toward the casing (V4); walls that turn it.

**V6. The push of a vent.** Push = flow x speed, and the speed is at the most the root of (2 x heat capacity x temperature).

**V7. A bladder.** A long round bag of radius r at the pressure p has the hoop load p r on each meter of its skin, so its skin is p r / (working stress) thick, and its mass is 2 x p x volume x density / working stress, whatever r and p are. p x volume = (mass of gas / molar mass) x R x T. Leaves out: ends, seams, fittings, straps, and the creases of a bag that starts empty.

**V8. What the ring supplies.** Water = hydrogen x 18.0153 / 2.01588. Oxygen = hydrogen x 31.9988 / (2 x 2.01588). Electricity = hydrogen x (55 kWh + 11.5 kWh). Leaves out: the plants' own mass and cooling, storage losses, and the lift of the water up the anchor lines.

**V9. The heaviest spacecraft on the sled's bearing.** Everything on a meter under the spacecraft = (what the bearing holds on a meter) / (outward acceleration at the release). Spacecraft = (that, less the sled's 355 kg and the magnets) x the zone's length. The ladders hold their largest push at that speed over 1.25. The floor holds the load it was laid out for. Below the orbital velocity the same with the weight, 7.918 m/s2, and for the ladders their largest push at 120 m/s. Leaves out: the swing of the load in motion (Part E of this round), which uses part of the 1.25.

**V10. The parked limit.** Round 40's formula: spacecraft = (2 x (track's cap or rating, less its 47.5 kN/m of casing) / 7.918 m/s2, less the sled's 355 kg and the magnets) x the zone's length. Leaves out: the extra windings that the book allows under a standing load (Section 7.7).

**V11. The compensation tracks.** (i) Round 40: impulse on a meter = (spacecraft and its extra magnets) x outward acceleration / speed, set equal to the design launch's 20.6 kN s. (ii) and (iii) Round 35's plan: the spacecraft's whole pull is met by a pull that is spread over the larger of 75 ms x speed and the spacecraft's length, with ends of the larger of 25 m and 10 ms x speed; the sled's own pull is met where it is. The limit is the spacecraft whose plan asks the same largest pull as the design launch (ii), or 574 kN/m (iii). Leaves out: the heat in the compensation coils and plates, which the book sizes for the design launch; the casing's planned movement, which grows with the spacecraft.

**V12. The sled as it leaves the station.** Load on a meter of casing = (spacecraft / zone + 355 kg + magnets) x (g less v squared over r), read from the launch at that speed. Time at any one place = zone / speed. Each support track = half of that + 47.5 kN/m. The bridge ends at the speed where the load equals the yardstick, and its length is the distance of the launch at that speed. Zone length for a yardstick = spacecraft / (yardstick / 7.918 m/s2, less 355 kg and the magnets). Leaves out: how the support tracks and the compensation tracks share a load that moves slowly; the casing's own stiffness along its length.
