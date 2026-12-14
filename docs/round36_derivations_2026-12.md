# Round 36 derivations

December 2026. These go with `docs/round36_push_stations_launch_lines_2026-12.md` and `tools/round36_push.py`. They build on round 33's R1 (the ring's shapes with the gap held), round 34's S1 and S2 (the pair's answer to a push that travels, and the plan), and round 35's T5 to T7 (lines to the ground) and T9 (the motor's push with the LIMs holding).

Signs. Along the ring, westward is the direction the cable travels past the casing, at V_rel = 8,846.9 m/s. The sled is launched eastward, so while it speeds up the motor pushes the casing westward.

## U1. The casing as a whole along the ring

Take the casing as one body of mass M_k = 12,000 kg/m x 44,473 km = 5.337e11 kg, at the place Y along the ring (westward positive). Three forces act on it along the ring:

- the motor's push P(t) = m dv/dt of the sled, westward while the sled speeds up and eastward while the empty sled is braked. Section 11.6 has the casing pass the push along its own length, so the whole casing feels it;
- the reaction lines, a spring on the whole casing, -K_r Y with K_r = 14,400 N/m (Section 11.6: 3,558 lines of 4.05 N/m each);
- the LIMs, G(t), which push between the casing and the cable. The cable gets -G.

    M_k d2Y/dt2 = P - K_r Y + G,        M_c dv_c/dt = -G        (M_c = 4.606e12 kg, the cable)

The mean radius is tied to the two speeds through shape 0 of R1 (the casing's and the cable's pull outward change with their speeds, and the cable stretches). The tool integrates the six equations of shape 0 (`r34.reduced_matrix(rm, 0)`) with these three forces added, and the result goes into the plan as its mean radius (`push_plan`). The ring run has the same three forces on its casing masses.

**The LIMs' power.** A LIM is fixed in the casing and pushes on the cable, which passes at V_rel. A force F on the cable along its travel is mechanical work F x V_rel each second, whatever frame it is counted in: in space the cable gains F x 8,331 m/s and the casing, which is pushed back while it moves the other way at 516 m/s, gains F x 516 m/s. Against the travel the LIM takes the same power out of the cable. So

    power = -G x V_rel        (positive: the LIMs drive the cable and draw power; negative: they brake it and can give power back)

A force of 1 MN between the casing as a whole and the cable is 8.85 GW. This lever is why a LIM is a costly way to hold or to brake the casing: the casing moves at well under 1 m/s, so the work done on the casing is a ten-thousandth of the power that passes through the LIMs.

**(a) The LIMs hold the casing.** Then G = -P, the cable takes the whole impulse, and the LIMs' power is P x V_rel: 83.3 MN x 8,847 m/s = 737 GW while the motor is at its thrust limit. The energy that passes into the cable in the launch is (impulse) x V_rel = 3.075e11 N s x 8,847 m/s = 2,720 TJ, and 1,393 TJ comes back while the empty sled is braked. What does not come back is the momentum that left with the spacecraft, 1.5e11 N s. It stays in the cable as 0.0326 m/s for each launch, and the mean radius grows with it (T9: 11 m for each launch). Nothing in this arrangement takes it out, because the casing does not move and the reaction lines pull only when the casing has moved.

**(b) The LIMs do not answer.** G = 0 for the casing as a whole. The casing is a mass on a spring with the period 2 pi sqrt(M_k / K_r) = 38,251 s = 10.63 hours. The mean push of a day's launches is carried by the lines with the casing resting at

    Y_mean = (mean push) / K_r = 12.15 MN / 14,400 N/m = 844 m        (seven braked design launches a day)

and the cable gets nothing. The launches come every 3.43 hours, three times faster than the casing's own period, so the casing answers each launch nearly as a free mass and the swings do not add up from launch to launch. What stays, with nothing to damp it, is the swing that the first launch started.

**(c) The LIMs brake the swing.** G = -c_d dY/dt, held inside a power P_max, so |G| <= P_max / V_rel. The critical rate is c_d = 2 sqrt(K_r M_k) = 1.753e8 N s/m.

A brake that is linear gives the cable no momentum over a swing that comes back to where it started, because the integral of G is -c_d times the change of Y. A brake that sits at its limit does: it pushes with the same force while the casing moves either way, and the casing moves west quickly under a launch and comes back slowly, so the pushes do not cancel and the cable's speed changes a little every day. So the brake's rate is chosen low enough that it works below its limit in a steady day: c_d = P_max / (V_rel x 0.1 m/s), and no more than the critical rate.

## U2. What a LIM force costs at a site

From the repository's LIM model (`lim_physics.py`, `lim_config.py`) at the full relative speed, for the design of the deployment (165 turns, 12 MW at a site), worked by `tools/round36_lim.py`:

- The figure 1.605 N/m (71.4 MN around the ring, 803 N at a site) is the thrust at the last step of the deployment run of that design. What limits it there is the coil voltage of 100 kV, not the power or the current.
- At that thrust a site draws 10.26 MW: 7.10 MW of mechanical power, 1.73 MW for the cold plant, and the rest the model's two blanket losses (5% in the LIM, 10% in the inverter).
- Heat: 29.5 kW in the reaction plates (thrust x slip speed, 36.7 m/s) and 5.8 kW in the cold windings, which costs 0.48 MW of compressor power on top of the 1.25 MW that the site's cold plant draws with no thrust.
- The model has no braking and no regeneration. Every figure for power given back in this round assumes a braking LIM is the mirror of a driving one. [ASSUMED]
- The thrust formula is a steady formula in the slip frequency. At full speed a piece of plate is under a LIM for 0.034 s, and the model's own eddy loop takes 0.87 s to settle. The thrust for each ampere at full speed is therefore not verified by anything in the repository. [UNVERIFIED]

## U3. A zone of launch lines on the ring

T5's dip F Z / (8 D) is for a straight stretch and a zone that is short beside the ring. On the ring, write the sled's pull F at the angle 0 and the lines' even pull F / Z over the length Z centered on it as shapes of n waves. The sled's pull has the same size 1 / (pi R) in every shape. The zone's pull has the size (1 / (pi R)) sin(x) / x with x = n Z / (2 R). So shape n is left with the share

    1 - sin(n Z / 2R) / (n Z / 2R)

of what the sled alone gives it, and the mean radius (n = 0) is left with nothing, because the lines pull down as hard as the sled pulls out. Each shape answers a push that travels at the sled's speed with its own size (S1, `r34.quasi_steady`). Adding the shapes gives the casing's movement all around the ring (`zone_shape`).

A short zone leaves little in the long shapes and the sum is T5's dip. A zone that is most of the ring leaves most of the long shapes: for Z = 0.71 C the one-wave shape keeps 64% and the oval keeps 122% (the sine is negative there).

The reel (T7): a slow tapered line takes in 11.68 km at its top for its whole swing. If the zone's pull rises over the length L_e at its ends, a line goes through its swing in L_e / V and the reel runs at 11.68 km / (L_e / V).

## U4. What sees the casing's movement along the ring

With the casing as a whole moving along the ring at u (0.6 m/s at most, on a swing of 10.6 hours):

- **Its own outward pull.** The casing goes round the Earth at v_k = 516.1 m/s. Its pull outward is m_k v_k^2 / R = 452 N/m, and a change u changes it by 2 m_k v_k u / R = 1.1 N/m for u = 0.64 m/s. The bearing carries 95,000 N/m, so this is 1 part in 90,000 of the load on the gap. It moves the mean radius by 1.2 to 1.8 m over the swing (shape 0 of R1, `push_plan`), and the plan has it.
- **The speed of the cable past the casing.** 8,846.9 m/s changes by u, 0.007%.
- **The sled.** The motor works between the sled and the casing. The sled's speed in space is its speed over the casing plus v_k + u, so the release speed in space changes by u, and the sled's outward pull m (V + v_k + u)^2 / R changes by 2 m (V + v_k) u / R = 35 kN for 10,250 t at 30 km/s and u = 0.4 m/s, of 1,267 MN.
- **The lines to the ground.** A line of length L = 700 km whose top has moved by Y along the ring leans by Y / L, is longer by Y^2 / (2 L), and pulls back along the ring with (its pull) x Y / L. For Y = 3 km: 0.25 degrees, 6.4 m, 0.43% of its pull. This is the reaction lines' spring. The vertical lines add (their pull) / L to that spring while they pull: 1,267 MN / 700 km = 1,810 N/m for the launch lines of the cargo launch at full pull, against K_r = 14,400 N/m. The runs do not include it.

## U5. The casing's weight on a sloping ring, and what holding it with the LIMs costs

R1 has this term: the bearing's force stands square to the cable's surface, so where the ring's path slopes against the level, the casing's weight w_k = 95.0 kN/m has a part w_k x (slope) along the ring. The casing has no stiffness along itself in these models (sliding joints), so the LIMs hold that part, each stretch of casing at its place (rounds 32 to 35: without the hold the casing slides into the low places and the long shapes grow).

For a shape of n waves and size X_n the slope is n X_n / R at most. For the ring off-center by e the force is

    f(p) = w_k (e / R) sin(p)        N for each meter of casing

which is 0.295 N/m at most for e = 22 m. It points one way on one half of the ring and the other way on the other half, and it adds up to nothing on the casing as a whole. Each half adds up to w_k (e / R) x 2 R = 2 w_k e = 4.2 MN. By U1 that is

    2 w_k e V_rel = 37 GW

of driving on one half of the ring and 37 GW of braking on the other half, for as long as the ring is 22 m off-center. For a load W that stands on the ring, the standing shapes A / n^2 with A = W / (pi R c) (R3) have a slope that falls evenly from + pi A / (2 R) just behind the load to - pi A / (2 R) just ahead of it, and each half of the ring adds up to w_k A pi^2 / 4. For the spacecraft of 5,000 t (A = 11.6 m) that is 2.7 MN and 24 GW each way with no lines. The lines' spring on the long shapes makes the standing shapes smaller, so the runs give less for each tonne.

The force is set by the slope and the casing's weight, not by how hard the LIMs hold. A weaker hold lets the casing slide farther before the same force is reached.

If the casing carried force along its own length, the same weight on the slope would be a force in the casing of w_k e = 2.1 MN at most for e = 22 m, pulling on one side of the ring and pushing on the other, and the LIMs would have nothing to hold.

## U6. The stations of vertical lines: how many lines, and how heavy

**What the stations pull.** The largest part of the stations' work is the brake on the swing of the mean radius after a release. The brake asks for c_0 x (rate of the mean radius) on every meter of ring, the same everywhere. With c_0 = 70 N s/m^2 and a rate of 0.05 m/s that is 3.5 N/m, and 155 MN around the ring. The runs of Part B give that: the stations together ease by up to 155 MN and pull up to 93 MN more than they stand at, whatever their number (96 x 1.611 MN, 192 x 0.806 MN, 384 x 0.403 MN). So the whole range is 248 MN, and a station's share is 248 MN / N.

**How many lines at a station.** A line cannot push. A station that has to ease by E and pull P more stands at a pull of at least E, and its lines need a swing of E + P between slack and full. A line of the trolley size has a swing of 0.956 MN (round 35, T6). So a station needs

    k = (E + P) / 0.956 MN, rounded up,        with E + P = 248 MN / N

lines, standing at E, which is 62% of that range. That is 6 lines at each of 48 stations, 3 at each of 96, 2 at each of 192 and 1 at each of 384.

**Mass.** A tapered line has 0.1511 kg for each N of swing (T6). 248 MN of swing is 37.5e6 kg, 0.84 kg on each meter of ring if every line is used to its full swing. In whole lines of the trolley size it is 288 lines and 0.94 kg/m for 48 or 96 stations, and 384 lines and 1.25 kg/m for 192 or 384 stations. The launch lines of Section 11.6 are 1,869 lines and 6.1 kg/m.

**Weight on the casing.** The lines hang on the casing with their own weight, 1.31 N for each N of swing (T7), and with the pull they stand at. For 288 lines that is 361 MN and 155 MN, together 11.6 N on each meter of ring, against the casing's 95,000 N/m.

**How many stations a shape of n waves needs.** N stations at even places can make a pull of n waves around the ring only for n below N / 2. A pull pattern of n waves made by N stations is also a pull of N - n waves and of N + n waves of the same size. The stations here work on the shapes of up to 20 waves, so with 48 stations the false pulls start at 28 waves and with 96 stations at 76 waves. How much gap error the false pulls make is not worked out by formula. The runs give 4 to 6 mm more with 48 stations than with 96, and nothing more from 96 to 384.

## U7. Launches in step with the casing's swing, and a brake that is held inside a power

The casing as a whole on the reaction lines is a mass M_k C = 5.337e11 kg on a spring K_r = 14,400 N/m, with the period 2 pi sqrt(M_k C / K_r) = 10.63 h (U1). One design launch with its sled braked, from rest, leaves a swing of A_1 = 3.88 km (U1). The equations are linear without the brake, so a launch that comes one period later adds the same swing in step: the swing grows by A_1 with each launch, 8.8 km a day at 2.26 launches a day.

A brake that is held inside a power P gives a force of at most F_b = P / V_rel, against the casing's speed. Over one swing of size A such a force takes out the energy 4 F_b A at most, where the spring holds K_r A^2 / 2. So it takes at most

    4 F_b / K_r

off the swing in each period, whatever the size of the swing. That is 0.31 km for 10 GW (1.13 MN), 1.57 km for 50 GW and 5.6 km for 179 GW. Launches in step grow the swing by A_1 - 4 F_b / K_r in each period: 3.57 km for 10 GW (8.1 km a day) and 2.31 km for 50 GW (5.2 km a day). The integration of U1 gives 8.0 and 5.3 km a day (log `partA2s_launch_spacing_formula.txt`). The swing stops growing when

    F_b > K_r A_1 / 4 = 14.0 MN,        P > 124 GW.

Away from the period the launches drift in and out of step, and the swing rises and falls over days. The integration gives up to 30 km at 10.2 h and at 11 h, 9.5 km at 9.6 h, 5 to 7 km at 12 h and 3 km at 8 h, with the brake inside 10 GW. At 3.43 h three launches fall in each swing and the swing settles at 0.2 km.
