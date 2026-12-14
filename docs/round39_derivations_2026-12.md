# Round 39: the formulas behind the report

For `docs/round39_lines_every_50_km_and_lim_braking_2026-12.md`. Tool: `tools/round39_lines.py`. Each formula has a number, Y1 to Y5, and the report names the one a figure comes from. Round 36's formulas, U1 to U7, are in `docs/round36_derivations_2026-12.md` and are used as they stand.

Signs are round 36's. Along the ring, eastward is plus. The cable runs westward past the casing at 8,847 m/s. A LIM force that is plus on the casing pushes the cable along its travel: the LIM drives the cable and draws power, force times 8,847 m/s. A minus one brakes the cable and gives power back.

## Y1. The casing as a whole along the ring

This is round 36's U1, used with a brake at the critical rate.

The casing as a whole has the mass M = 12,000 kg/m times 44,473 km, 5.34 x 10^11 kg. Three forces act on it along the ring:

- The motor's push, P(t). The motor is on the casing and pushes the sled eastward, so it pushes the casing westward while the sled speeds up, and eastward while the sled is braked. Its size is read from the launch: the sled's mass times its acceleration.
- The reaction lines. They lean when the casing moves and pull it back with k = 14,400 N for each meter it has moved (Section 11.6).
- The LIMs. They push between the casing and the cable, against the casing's sliding, with c newtons for each m/s of sliding.

So, with y the casing's place along the ring:

    M y'' + c y' + k y = P(t)

Left to itself the casing swings with the period 2 pi sqrt(M / k) = 10.63 hours. The critical rate is c = 2 sqrt(k M) = 1.75 x 10^8 N s/m. At that rate the casing goes out and comes back without swinging. A brake "held inside a power" is the same brake with its force cut off at that power over 8,847 m/s.

**What the brake does to the cable and to the ring's size.** The LIMs' force on the casing has an equal force the other way on the cable. While the casing slides westward the LIMs push it eastward, and so they push the cable westward, along its travel. The cable runs a little faster for that time. A faster cable makes a slightly larger ring. Round 36's `push_plan` works this out from the ring's equations for the shape of no waves (round 33, R1), with the gap held, and adds it to the plan. The figure it gives for the brake at the critical rate, +13.7 m of mean radius at the release, is the one the book session took.

When the casing has come back to rest at its place, the LIMs' pushes one way and the other have added up to nothing, and the cable runs at the speed it began with. A brake that is cut off at a power does not quite add up to nothing: it is at its limit for longer one way than the other.

**Power and energy.** A LIM force F is a power F times 8,847 m/s. Energy "drawn" is that power added up while the LIMs drive, and "given" while they brake.

## Y2. A LIM that brakes

A LIM drives the cable by running its travelling wave faster than the reaction plate on the cable, by the slip speed. The wave drags the plate along.

A LIM that brakes runs its wave slower than the plate by the slip speed. Seen from the plate, the wave now falls behind at the slip speed. That is the driving case with the direction turned around. The eddy currents in the plate depend only on how fast the wave passes the plate, so for the same current in the windings:

- the force has the same size and the other sign;
- the heat in the plate is the same, force times slip speed.

What differs is on the stator's side.

- The wave's speed against the stator is v - s where it was v + s (v is the cable's speed past the casing, s the slip speed). The supply frequency is the wave's speed over twice the pole pitch, so it is lower by 2 s / (v + s), which is 0.8% at 8,847 m/s and a slip of 36.7 m/s.
- The coil's voltage goes with the supply frequency, so it is 0.8% lower for the same current, and the 100 kV limit is met at a current 0.8% higher and a thrust 1.7% higher.
- The windings' own loss goes with the supply frequency too.
- The power runs the other way. The LIM takes F v out of the cable's motion past the casing. F s of it stays in the plate as heat. F (v - s), less the windings' loss, reaches the coils' terminals.

`lim_physics.py` has three new functions for this: `calc_wave_speed`, `calc_braking_thrust` and `calc_braking_power`. Nothing that existed calls them.

The two efficiency factors of `lim_config.py`, 0.95 for the LIM and 0.90 for the inverter, are applied to the returned power as the model applies them to the power drawn. They are round figures in the configuration and are not derived there.

## Y3. The plate's eddy loop stepped in time

The model's thrust formula (`calc_thrust_model1`) takes one loop of eddy current in the plate for each pole pitch, with a resistance R and an inductance L, and takes the current in it as settled: the size it would have if the wave had always been there.

At 8,847 m/s it has not always been there. A LIM is 300 m long and stands every 500 m. A loop of the plate is under a LIM for 34 ms and between LIMs for 23 ms, and its own settling time, L / R, is 0.88 s.

So the loop equation was stepped in time:

    L dI/dt + R I = - d(flux)/dt

The flux through a loop one pole pitch long, as it travels past the sites, is

    flux = W(x) cos(k x - w t)

- x is the loop's place along the casing, which grows at 8,847 m/s.
- k is pi over the pole pitch, and w / k is the wave's speed.
- W is 1 under a LIM and 0 between LIMs. For a loop that is itself one pole pitch long, W rises over one pole pitch at a LIM's front and falls over one at its back.
- "Sites in step" means that the wave of each site is the continuation of the wave of the site before it. "Not in step" gives each site's wave a phase of its own.

The force on the loop along the ring is its current times the slope of the flux along the ring, I d(flux)/dx. The mean force and the mean heat R I^2 are taken over the second half of a run of 40 s.

L and R are the model's own: L = (mu_0 tau / pi) ln(tau / w) and R = rho tau / (d w), for a pole pitch tau of 100 m, a coil width w of 2 m, and a plate of thickness d = 0.2 m.

**Why the answer is three fifths.** The loop cannot follow something that comes and goes 18 times a second. It splits what it sees in two.

- The slow part is the wave at its mean size. The wave is there three fifths of the time, so the loop answers a wave of three fifths the size, with the slip-frequency current that the steady formula has, at three fifths of its size.
- The loop is pushed only while it is under a LIM, three fifths of the time.

So the mean force on a loop is 3/5 times 3/5 of the steady force. There are five loops in the 500 m of a site where the model counts three under the LIM. Five times 9/25 against three is 0.60.

The fast part is what the loop does about the coming and going: it carries a current that keeps its flux from changing, and that current heats the plate without pushing it either way on the average. That is why the heat is 1.84 times thrust times slip.

If the sites are not in step, the slow part has no steady wave to answer, and there is no thrust.

**The mirror.** With the wave slower than the plate by the same slip, the run gives the same force with the other sign, larger by 0.67%. The difference is the small drag that a site's two ends put on the plate whichever way the wave runs.

This is a check with the model's own lumped loop: one loop for each pole pitch and no coupling between loops. It is not a field calculation.

## Y4. Passing power both ways, and the ring's lines

**Through the LIMs.** A site that drives the cable with the mechanical power P draws P (1 + s / v) / (0.95 x 0.90) from the ring's lines. A site that brakes it with P gives P (1 - s / v) x 0.95 x 0.90. For the same P each way, the difference between what is drawn and what is given is 0.31 P.

**Along the ring's lines.** Table 8.1 sizes the ring's HVDC lines so that the design's peak flow, 257 GW, loses 5% over a quarter of the ring. The loss in a line goes with the square of the current, so a flow P over the same distance in the same lines loses the share 5% x P / 257 GW of itself, when the lines carry nothing else. On top of a flow Q the same way, it adds 5% x ((Q + P)^2 - Q^2) / 257 GW.

## Y5. One set of lines doing both jobs

At each place the lines are asked for

    pull = standing pull + the launch's share + the holding work

- The launch's share is the zone's pull on the stretch of ring that belongs to the place. The zone is the launch lines' pull: the sled's whole outward pull, spread evenly over a length centered on the sled, and following the sled at once (round 36, U3). At the release of the cargo launch it is 40.2 N on each meter, which is 2.01 MN at a place every 50 km.
- The holding work is what round 33's controller commands at that place, to hold the ring's mean radius and its shapes of 1 to 20 waves to the plan. It can be more pull or less.
- The standing pull is what the lines carry when nothing is asked, so that they can ease.

A line cannot push and cannot pull more than it is built for. So the pull given is the pull asked, kept between zero (slack) and the full pull. What is cut off is simply not given. The plan and the levitation are not told of it.

**Mass.** A tapered line of the launch lines' kind weighs 0.151 kg for each newton of swing (round 35, T6). So lines with a full pull of F_full at places L apart are 0.151 F_full / L kilograms on each meter of ring. The book's 6.3 kg/m is 2.09 MN at a place every 50 km.

**The line that gives everything.** The swing a place needs to give everything that was asked of it is the largest pull asked less the smallest (or less zero, if the smallest is above zero). The largest of that over all the places, times 0.151 over the spacing, is the line mass with no cut at all.
