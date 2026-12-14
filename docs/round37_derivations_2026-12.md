# Round 37: the formulas behind the first sizing of the sled's bearing

These are the formulas that `tools/round37_sled_bearing.py` uses, V1 to V9, each worked out from the start. The report is `round37_sled_bearing_2026-12.md`. Figures marked SIM in the report come from a run (a launch by `lsm_simulation.py`, a field by `magnetostatic_2d.py`, a deployment by `lim_simulation.py`). Figures marked FORMULA come from this file.

Symbols used throughout: R = 7,078,137 m (the ring's radius), g = 7.956 m/s2 (gravity at the ring), v_c = 516.1 m/s (the casing's own speed in space, eastward), u (the sled's speed over the casing), mu0 = 4 pi x 10^-7.

## V1. The load on a meter of rail

A mass that rides the casing at the speed u moves at u + v_c in space, on a circle of radius R. To stay on that circle it needs an inward acceleration of (u + v_c)^2 / R. Gravity supplies g. The rail has to supply the rest:

    a(u) = (u + v_c)^2 / R - g          (plus: the mass pulls away from the casing)

At rest a = -7.918 m/s2 (the mass presses on the casing). At u = 6,988 m/s the mass is in orbit and a = 0. At 30 km/s a = +123.6 m/s2.

A meter of track that carries m kilograms is loaded with q = m a(u). Under the spacecraft m is the spacecraft's mass on that meter plus the sled's 525 kg/m plus the magnets of the bearing itself. Under the rest of the sled m is 525 kg/m.

The speed and the time at which each load occurs are not worked out here. They are read from the series that `lsm_simulation.py` saves, which also gives a(u) in its own column. The tool checks nothing against an assumed profile.

**The length of a light sled.** The motor's thrust goes with the length of sled that faces the stator, 8,329 N for each meter at the coil current. A sled of length L with a craft of mass m_s is accelerated at 8,329 L / (525 L + m_s). For 1 g at the start that gives L = m_s x 0.00309 m/kg: 154 m for 50 t and 1,543 m for 500 t. The tool uses 200 m and 2,000 m, and the runs of `lsm_simulation.py` hold the acceleration at its 1 g cap.

## V2. The load across the track

On the equatorial ring the sled's path, the Earth's rotation and gravity all lie in the plane of the ring, so no steady force acts across the track. What is left:

1. The Earth's uneven gravity pulls sideways on the sled as it pulls on the casing: at most 1.05 N on 12,000 kg, so 8.75 x 10^-5 m/s2.
2. A sled that follows a track of curvature k across its line needs u^2 k. The casing's steady path under the uneven gravity has k = 3.33 x 10^-12 /m (the sideways-hold study of 7 December), which is a bow of k L^2 / 8 = 0.042 mm over 10 km.
3. A waviness of the rail y = A sin(2 pi x / W), followed by the sled, needs A (2 pi u / W)^2.

Section 2.3's "3 g across the track" is a limit for the track's shape (a bow of 41 cm over 10 km at 30 km/s, since 8 x 0.41 / (10^4)^2 = 3.3 x 10^-8 /m and u^2 k = 29.5 m/s2). It is not a load that the equatorial ring produces.

## V3. A frame that spreads the spacecraft's pull

Take the frame as a free beam of length L. The spacecraft pulls outward with F, spread evenly over the middle a = 100 m. The magnets hold the beam down with F / L on every meter of its length. Both are symmetric about the middle, so the forces and the moments balance. If the spacecraft sat at the tail of the sled they could not: an even hold has its center at L / 2 and the pull would be at the end.

The shear at x from one end (outside the loaded middle) is V = F x / L, and the bending moment is M = F x^2 / (2 L). At the middle the moment is

    M_max = F (L - a) / 8.

**Strength.** A truss of depth h carries M with two chords, each with the force M / h, so each chord needs the area M / (h s) at the working stress s. The diagonals at 45 degrees carry the shear V: a diagonal of force V sqrt(2) and length h sqrt(2) on each h of span, so 2 V / s of volume on each meter. The mass on a meter is

    m(x) = 2 rho M(x) / (h s) + 2 rho V(x) / s.

The tool integrates this numerically. For a much smaller than L the chords come to rho F L^2 / (12 h s) and the diagonals to rho F L / (2 s).

**How far that frame bends.** Chords at the working stress are strained e = s / E, so the frame has the curvature 2 e / h along its whole length. The ends then lie

    bow = e L^2 / (4 h)

from the tangent at the middle. For CNT at 12.5 GPa on 500 GPa the strain is 2.5 %, and a frame 300 m long and 30 m deep bows 19 m. The magnets have to stay within millimeters of a straight rail, so the link between each magnet and the frame would need that much travel, or the frame has to be far stiffer than strength asks.

**Stiffness.** With even chords of area A the stiffness is E I = E A h^2 / 2. Each half of the beam is a cantilever of length L / 2 under the even hold F / L, so the ends move (F / L)(L / 2)^4 / (8 E I) = F L^3 / (128 E I) for small a. Holding the bow to d needs

    A = F L^3 / (64 E h^2 d).

The tool does this with the loaded middle included.

**What the sled's own frame does.** A beam of stiffness E I on a hold of stiffness k (newtons for each meter of beam and each meter of movement) spreads a point load over about 2 (4 E I / k)^(1/4). The magnets hold their gap, so the hold is stiff, and the sled's 250 kg/m of frame spreads the pull over tens of meters at most.

## V4. The pull of an iron-core magnet on a rail, and why the gap sets the rail

The magnet is a row of poles side by side across the track, north, south, north, each as long as the magnet in the direction of travel. A winding lies in each slot between two poles. The flux leaves a pole, crosses the gap, runs across the track inside the rail, crosses the gap again and returns through the next pole and the yoke.

If the iron is far from saturation, the ampere-turns in a slot, N I, drive the flux across two gaps: B = mu0 N I / (2 gap). The pull on a square meter of pole face is B^2 / (2 mu0).

**Scaling.** Multiply every length by s and every current by s. The equation of the field, curl(curl A / mu) = J, is unchanged if B is unchanged, because the current density goes as 1 / s and so does every derivative. So a magnet drawn in units of the gap has the same field and the same pull on each square meter at any gap, with ampere-turns that go with the gap. That is why the field runs are made once, at 20 mm, and used at 10 and 40 mm. Saturation does not break the rule, since it depends on B only.

**How the field is solved.** The solver is the repository's `magnetostatic_2d.Grid` with the iron-core track of `compensation_fields.build_track`, in a cross-section across the track, with cells of an eighth of the gap. Iron follows the solver's own curve, B = mu0 H + B_s tanh(mu0 (mu_r - 1) H / B_s). The saturating solve is the solver's own scheme (solve, set each cell's permeability from its own field, repeat), with one change: the step toward the new permeability is made smaller each time the pull swings back, so that it settles. Each run reads the gap back from the grid and stops if it is not the gap that was asked for.

**The rail.** Half the flux of a pole, with its fringe, has to pass through the rail's thickness on its way to the next pole. With a pole of width w and a fringe of about one gap on each side, a rail of thickness t carries

    B_rail = B (w + 2 gap) / (2 t).

To keep the rail under its saturation the thickness has to go with the pole width, and the pole width cannot be much less than a few gaps or the flux leaks from pole to pole without crossing. So the rail's thickness, and its mass on the casing, is a number of gaps. Halving the gap halves the rail.

A rail thinner than that saturates. It is still pulled: iron that is fully magnetised (M_s amperes per meter) is pulled toward the stronger field with M_s times the difference of the field between its two faces. The field runs include this case (families S and N).

## V5. The widths and the magnets' own weight

A track holds p newtons on each square meter (from the field run, at the chosen current). Its magnets weigh m_m kilograms on each square meter. There are two sets of them on a meter of sled: a width W_out that faces down onto the rail and holds the sled against the outward pull, and a width W_in that hooks under the edge of the rail and carries the weight at rest. Each set has to carry the craft, the sled and both sets of magnets, the first under the outward acceleration a at the release and the second under the at-rest acceleration a_0 = 7.918 m/s2. With m_c kilograms of craft and sled on the meter:

    p W_out = (m_c + m_m (W_out + W_in)) a
    p W_in  = (m_c + m_m (W_out + W_in)) a_0

Two equations for the two widths. Dividing them gives W_in = W_out a_0 / a, and then

    W_out = m_c a / (p - m_m (a + a_0)).

So the magnets' own weight takes m_m (a + a_0) off the pull of each square meter. At 12.6 g and 1,000 kg/m2 that is 0.13 MPa of a pull of 0.6 to 0.8 MPa.

The rating of a track is the pull at 1.4 times the requirement's current, the same rule as for the casing's tracks (tape at 70 % of its limit against 50 %). Because the iron saturates, the rating is less than 1.96 times the requirement, and the tool reads it from the curve.

**The tape.** A slot carries N I = 2 x (ampere-turns on a pole). The tape runs at half of its critical current at the largest field found anywhere in the slot (the root of the sum of the squares of the largest field along and across, which is an upper figure). The critical current is the lower of THEVA's two curves (field along the tape and across it), at 77.5 K for a sled on its own boiling nitrogen. The number of tapes is N I / (0.5 I_c), and their mass on a square meter is that number times 12 mm x 0.08 mm x 8,890 kg/m3 divided by the pole pitch.

## V6. How fast the gap has to be controlled, and how flat the rail has to be

**The runaway.** With the current held and the iron far from saturation, the pull goes as 1 / gap^2. A magnet that holds the load m a at the gap g0 and is displaced by z toward the rail is pulled harder by 2 m a z / g0. So z'' = (2 a / g0) z, and z grows by e in

    t_e = sqrt(g0 / (2 a)).

The mass drops out. At 12.6 g and 20 mm this is 9.0 ms. The control loop has to close well inside it; the tool takes a quarter as the time within which sensing and the change of current together have to act.

A winding closed on itself keeps its flux linkage. If all its flux crossed the gap the pull would not depend on the gap at all (the pull is flux^2 / (2 mu0 area)). Leakage and saturation make it depend on the gap a little. The tool finds both stiffnesses from field runs at 0.9, 1.0 and 1.1 of the gap. For the held-flux figure it takes the flux linkage as 2 x (field energy) / (ampere-turns), which is exact for iron that is not saturated and approximate otherwise.

**Flatness.** A wave in the rail of amplitude A and wavelength W meets a magnet at the frequency u / W. If the magnets follow it, the load is accelerated by A (2 pi u / W)^2 and the pull on the rail changes by that over a. If they do not follow it, the gap changes by A. At 30 km/s and 12.6 g, following a wave 1 km long with an amplitude of 1 mm would change the pull by 29 %. So at 30 km/s the magnets must ride through every wave shorter than about 10 km, and the rail has to be flat to a share of the gap over those lengths. Only waves longer than that can be followed, and for them A may grow as W^2.

## V7. Eddy currents and hysteresis in the rail

**What changes in time.** The poles run along the track. A point on the rail under the magnets sees a field that does not change while the magnets pass over it. It changes twice: when the front of the energised zone arrives and when its back leaves. If the field comes up over a length L_t of the sled, the rise lasts L_t / u.

**Getting the flux in.** A field applied to the face of a conducting plate of thickness d gets in by diffusion, with the diffusivity 1 / (mu sigma). The slowest mode of a plate entered from one face, with no current through its back face, decays as exp(-t pi^2 / (4 mu sigma d^2)), so the tool quotes 4 mu sigma d^2 / pi^2 as the time for the field to get into a plate. For a sheet entered from both faces the time is mu sigma d_s^2 / pi^2. In solid steel 35 mm thick (relative permeability 1,000, 5 x 10^6 S/m) the first is 3.1 s, and the spacecraft is over a point for 3.3 ms. So a solid rail carries the flux only in a skin and gives almost no pull.

**A rail of thin sheets.** The flux in the rail lies in the plane across the track: it enters toward the casing and runs sideways. The currents it drives when it changes flow around it, which is along the track on the two faces. Sheets that stand across the track and are stacked along it contain the flux and cut those currents. Inside one sheet of thickness d_s, for a field that rises evenly in the time t_r, the classical thin-sheet loss is

    e = sigma d_s^2 B^2 / (12 t_r)      joules in each cubic meter, for one rise.

It holds while the field gets into the sheet in much less than t_r (the time is mu sigma d_s^2 / pi^2: 31 microseconds for a 0.35 mm sheet, 0.9 m of travel at 30 km/s).

**The book's sintered plate.** It has no sheets, so the currents run along the track through the whole thickness, limited by its resistivity (10^-4 ohm m, a design figure). The tool solves the one-dimensional diffusion through the thickness, the same model as `bearing_design.eddy_cycle`, with an implicit step so that a short rise is resolved. It gives the heat on a square meter and the share of the flux that is in the plate at the end of the rise.

**Hysteresis.** Each pass takes the rail's iron once up and once down. The tool uses 150 J/m3 for sheet steel at 1.5 T (assumed) and the repository's 50 J/m3 at 1.2 T for the sintered plate (unverified there), both scaled as B^1.6.

**Drag.** The heat left in one meter of rail by one pass, e_1 joules, is taken from the sled as it moves that meter. So the drag is e_1 newtons. For the eddy part it grows with the speed (through 1 / t_r), for the hysteresis it does not.

**What is not in this model.** The field also has a part along the track at the front and back of an energised zone, which crosses the sheets and drives currents in their plane. A two-dimensional model across the track does not see it. The joints between lengths of rail are not modelled. Both need a three-dimensional model.

## V8. The lunar ring

The same as V1 with the Moon's figures: radius 1,737.4 km and surface gravity 1.623 m/s2 (`lunar/lunar_config.py`), a ring 50 km up (R = 1,787.4 km, g = 1.533 m/s2), and a casing that turns with the Moon at 2 pi R / 27.32 days = 4.76 m/s. At 30 km/s a = 502 m/s2 (51.2 g), at 14.6 km/s a = 117.8 m/s2 (12.0 g).

The test mass that loads a meter of rail as the Earth ring's design launch does is q / a, with q = 6,245 kN/m.

A bearing sized for the Earth ring holds p W. On the Moon at the speed u it carries a test mass of p W / a(u) less its own magnets and the sled.

## V9. Into the casing

The spacecraft's zone passes a point of the casing in L_s / u. The pull q on a meter for that time is an impulse q L_s / u, which leaves a meter of casing of mass m_k moving outward at

    dv = q L_s / (u m_k)

after it has moved q (L_s / u)^2 / (2 m_k). With q = 6,245 kN/m, 100 m, 30 km/s and 12,000 kg/m: 1.73 m/s and 2.9 mm, the figures of Chapter 7.

The ties that hold the deck (and the rail on it) to the rest of the casing's section carry at most q on each meter of ring, so their area is q / s and their mass q l rho / s for a length l.

A track that lies e off the center line turns the casing: the impulse of the moment is q e L_s / u, and a section with the radius of gyration r_g is left turning at q e L_s / (u m_k r_g^2).

The planned pull of the compensation tracks answers the cable's share of the sled's whole impulse. The spacecraft's zone gives about half of that impulse (5,000 t against the sled's 5,250 t), so a rise of x in the load under the spacecraft raises the planned pull by about x / 2. That is a scaling by hand. The tool also runs the pass again in round 35's fine model with the larger push (Part E2), and the report quotes that run.
