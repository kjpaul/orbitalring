# Round 47, Part D and Part E item 2: derivations

Formulas D1 to D10 for `docs/round47_closed_floor_and_spread_release_2026-12.md`. Tool: `tools/round47_spread_release.py`. Every figure in the report that is marked FORMULA comes from one of these, or from round 43's Q8 and round 44's R7, worked on figures that a run, the book or a cited source gives. Sources are numbered as in the report.

The model underneath is round 35's `release_case`, unchanged: 400 km of casing and cable in 20 m pieces, the sled passing at 30 km/s and letting the craft go at a planned place. Its parts, in the words used below:

- **The craft's push.** The craft, held to the sled, pushes each meter of casing it passes outward, away from the Earth. In the model that is a force on each meter under the craft.
- **The tracks' pull.** The compensation tracks on the casing pull the casing back toward the cable by the same amount, so that the casing's own bearing on the cable does not feel the craft.
- **The plan.** What the tracks are commanded to do for the craft on each meter of casing, and the small movement of the casing in its gap that this leaves (the tracks' pull is not shaped exactly like the craft's push).
- **The reference.** The path the casing is held to. For a planned release it includes the ring's own answer to the loss of the craft's pull, which begins before the release (round 35's `PairStep`).

## D1. The hold as a function of time, and the tracks' share on each meter

The share of the craft's pull that is still on the sled is written h(t), with t counted from the planned moment. A release at once is h = 1 before and 0 after. A spread over T is h = 1 - t/T between 0 and T. In the tool h is a list of points joined by straight lines, and two points at the same time are a jump. The craft's real push on the casing is its push while held, times h_real(t).

The tracks follow the plan's own h_plan. A meter of casing at the place x is passed by the craft at the time t_x = (x_r - x) / V after the planned moment, where x_r is the planned place and V the sled's speed over the casing (the sled moves toward falling x). The tracks pull on that meter with the share w(x) of what they would pull for a craft that stays:

w(x) = h_plan(before) + integral of h_plan'(s) S(x + V s) ds + sum over the jumps j of J_j S(x + V t_j)

J_j is the size of jump j (minus 1 for a release at once) and t_j its time. S is round 35's own share for a release at once at x_r, moved to the place of each small share that is let go: it is 0 where the craft passed before, 1 where it passes after, and over the craft's own 200 m it is the share of the craft's push that the meter has not yet had. For a release at once this gives round 35's w exactly. For a part of the plan that falls evenly from t_a to t_b with the slope m, the integral is (m / V) [C(x + V t_b) - C(x + V t_a)], with C the running sum of S along the track.

So the plan of a spread is exactly the mean of plans of releases at once through the spread. A straight fall of w along the track that ignores the craft's length is not: S's middle lies 12.5 m from the planned place, and the straight fall is then 0.9 ms out of step with the craft for the whole spread (`partCHK_checks.txt`, item 3). The first runs of this round were made with the straight fall, and so were round 44's two spread runs. Made again with the exact mean, they changed by a hundred-thousandth of a millimeter: 0.9 ms out of step on a spread of a second is far too little to show. The exact mean is kept because it is right. The first runs are in `runs/round47_logs/drun_first_try/` and are not used. What made those runs look worse than the release at once was the far end of the model's stretch (D8).

The casing's planned movement in its gap is worked, as in round 35, from the tracks' planned pull less the craft's planned push, (w(x) - h_plan(t)) times the craft's push.

## D2. The reference of a spread release, worked exactly

Round 35 gives the reference of a release at once, for each wavenumber k along the track, as

g(t) = Ap exp(s+ t) before the release, and P exp(i k V t) + Am exp(s- t) after it.

s+ is the motion of cable and casing together that grows, s- the one that dies, and P exp(i k V t) the shape that travels with the missing pull. Ap - Am = P and s+ Ap - s- Am = i k V P, so g and its first rate have no jump at the release.

A spread over T is the same pull let go in equal small shares through T. The share let go at the time s after the planned moment is let go at a place V s farther along the track. Moving a shape by V s toward falling x multiplies its part at the wavenumber k by exp(i k V s). So the reference of the spread is the mean

G(t) = (1/T) integral from 0 to T of exp(i k V s) g(t - s) ds.

Write s1 for t held between 0 and T. The shares still to come (s from s1 to T) give

(Ap / T) [exp(s+ (t - T) + i k V T) - exp(s+ (t - s1) + i k V s1)] / (i k V - s+).

The shares already let go (s from 0 to s1) give

P exp(i k V t) s1 / T + (Am / T) [exp(s- (t - s1) + i k V s1) - exp(s- t)] / (i k V - s-).

The rate and the acceleration at a fixed place are the same sums with each term times its own exponent (s+, i k V or s-) once and twice. That is right because g and its first rate have no jump. The even part (k = 0) is the whole pair's acceleration a0 after a release: the mean of a0 (t - s)^2 / 2 over the shares let go is a0 [t^3 - (t - s1)^3] / (6 T).

A reference made for a release that comes `back` seconds earlier is G(t + back) times exp(-i k V back).

**Check (SIM, `partCHK_checks.txt`).** For the craft's pull of 625 MN on 200 m at 30 km/s the smooth reference is about 2 m in size. It differs from the mean of 100 releases made one after another by 0.02 to 0.05 mm. Round 44's reference in steps of 0.2 s differs from the smooth one by up to 6.2 mm for a spread over 1 s and 2.0 mm for 3 s.

## D3. "On the clock" and "the tracks following the craft"; the reference for another mass

**On the clock:** h_plan, the tracks' w(x) and the reference keep the planned moment, and only h_real is changed.

**The tracks following the craft:** the tracks take the craft's push from what is really on the sled, so h_plan = h_real and w(x) is made from it by D1. Only the reference stays on the clock. For a hold that is only late by a time, this is the same as the planned run with the reference made for a release that much earlier, which is how round 44 ran it and how the timing rows are run here.

**The craft's mass off:** the tracks follow the real load on the sled (the sled's bearing gives it), and the release's part of the reference is the one made for a craft heavier by the share x, which is the right one times 1 + x. **A share of the craft staying:** h_real ends at the share that stays, with everything else on the clock.

## D4. The hand reasoning for a spread that begins late

A spread over T that begins d late has, at every moment of the spread, the share d/T more pull on the sled than the plan has, for the time T. Round 44's rule of adding (R7) gives, for a share x that stays on the sled through the whole run of 7.6 s, the gap error (1 - x) E_p + x E_f, with E_p the planned run's and E_f the run in which the hold stays shut. A share that is out of step only for T is less than that. So the hand figure is an upper limit: for d = 10 ms and T = 1 s, x = 1%. The runs of Part D item 2 are the answer; the rule is only printed beside them.

## D5. The faults of the lines

The craft is held by n lines, each on its own spool with its own brake. The lines together are sized for 1.5 times the craft's pull at the book's working stress of 12.5 GPa [1], so a line at its full share carries 8.33 GPa and is strained 8.33 / 500 = 1.67% on the book's modulus. It parts at the book's strength of 25 GPa, three times its full share.

In a spread over T the craft's acceleration away from the sled is a t / T (a is 123.6 m/s2 at the release), its speed away a t^2 / (2 T) and the line paid out a t^3 / (6 T): round 43's Q8.

**A spool that sticks** when the share f of its line is out stops at t_s = T f^(1/3). The craft goes on at v = a t_s^2 / (2 T), and the stuck line, L = L0 + a t_s^3 / (6 T) long, is stretched at that speed. Its load rises from 1 - t_s / T of its full share to 3 times its full share in

dt = (3 - (1 - t_s / T)) x 0.0167 x L / v,

and then it parts. Until then the pull on the sled is the planned one plus what the stuck line carries over its plan; afterward it is (n - 1) / n of the planned one. The craft is not slowed by the stuck line in any way that matters: its 5,000 t would have to lose 13 to 173 m/s, and one line's stretch takes up under a tenth of that energy. The other brakes are taken to keep their own planned pull [ASSUMED: no brake makes up for a lost line].

**A line that parts** at t0 leaves (n - 1) / n of the planned pull from then on.

**Brakes that fade:** a carbon brake's friction changes as it heats [K2 gives 0.31 to 0.37 from stop to stop for one disc]. All brakes are taken to lose the same share, growing evenly to phi at the end: the pull is (1 - t/T)(1 - phi t/T). A brake whose clamp is driven to hold the line's measured pull would make this up; the row is for a clamp that is not.

**The main hold opening early, with the lines as the second hold.** If the lines already share the load with the main hold, nothing changes for the sled. If they carry nothing until the main hold opens, the craft (mass m) falls onto them: the lines are a spring k = E A / L0 with A = 1.5 m a / (12.5 GPa), so the craft swings on them at w = sqrt(k / m) = sqrt(1.5 E a / (12.5 GPa x L0)), and the pull on the sled is m a (1 - cos(w t)), from nothing to twice the craft's own. With L0 = 5 m [ASSUMED] that is 6.1 Hz and a stretch of 83 mm. The yarn's own damping is NOT KNOWN; the run is for none.

## D6. A load taken away over a time, and the swing that is left

A part of the craft that rings at the frequency f (w = 2 pi f) and is bent by x0 under the full load follows x'' + w^2 x = w^2 x0 h(t). For h falling evenly from 1 to 0 over T, the motion after T is a free swing. Writing the load as two ramps, one starting at 0 and one of the opposite sign starting at T, each ramp leaves a swing of x0 / (w T), and the two differ in phase by w T. The swing that is left is

x0 |sin(w T / 2)| / (w T / 2) = x0 |sin(pi f T)| / (pi f T),

and never more than x0 / (pi f T). For T = 0 it is x0: the part swings as far the other way as it was bent.

**Check.** The same two ramps for a load put on over T give a largest deflection of 1 + |sin(pi f T)| / (pi f T) times the steady one. For T = 1.25 periods that is 1.180. A worked solution that was looked up has 1.18 [5].

## D7. The spools and brakes

Round 43's Q8: for a pull F that falls evenly over T, the line paid out is a T^2 / 6, the craft leaves at a T / 2, the work taken up is F a T^2 / 24 and the peak power (2/27) F a T, two thirds of the way through.

The carbon that holds the work is the work over 1.64 MJ/kg, the limit for a brake that is used again [2]. Its temperature afterward is read from graphite's heat content [4], graphite standing in for the brake's carbon [ASSUMED]: 1.64 MJ/kg is 19.70 kJ/mol at 12.011 g/mol, which graphite holds between 298 K and about 1,350 K.

A line wound on a spool of radius R is bent to the strain t / (2 R), t its thickness. For a bending strain of 0.5% [ASSUMED] on R = 1 m [ASSUMED] it is a band 10 mm thick. The spool holds F R / n at rest. Discs with a friction mu have to be pressed together with 1 / mu times the friction force they give.

Heat shed by radiation from a face of area A at the temperature Tm: e sigma A Tm^4, with e = 0.8 [ASSUMED, not looked up] and sigma the Stefan-Boltzmann constant.

## D8. The far end of the model's stretch

Round 35's reference for a planned release is worked for a ring with no end: every shape along the track is taken as one wave of a set that closes on itself (a Fourier sum over a length a little longer than the model's stretch). The model's stretch has ends. At its far end the cable comes in through a guide that brings it to the path the plan has there. The release's part of the reference reaches that end before the sled does, and what the guide and the first tens of kilometers of casing do with it is not what an endless ring would do. That leaves a gap error next to the far end which grows through the run and works its way inward.

Three sets of runs show that this is the model's end and not the release (report, Part D item 1):

- with no release at all, and no release in the plan, there is 0.01 mm at the far end;
- with the planned release at once there is 0.88 mm in the last 100 km before the far end of a 400 km stretch, and 0.01 mm at those same places when the stretch is 700 km and its far end lies 286 km farther on;
- a spread, which lets part of the pull go nearer to the far end, leaves more there (1.42 mm for 3 s) and nothing more anywhere else.

So the tables give the largest gap error two ways: anywhere in the run, which is round 44's measure and has the far end in it, and away from the far end (every place more than 150 km from it). After 17 s the far end's part reaches about 200 km in, so for the long runs the report gives the error by place.

## D9. What a fault adds, and the two rules that follow from the model being linear

In the planned mode of round 35's model nothing is limited or switched: the casing's control, the tracks' pull and the cable all answer in proportion. So a run with a fault is the planned run plus the answer to the fault alone, and

- **what a fault adds** is the difference of two runs, place by place and moment by moment. The tool takes the mistimed or faulty run less the planned run of the same release, from the pictures kept every 0.1 s at every 40 m. The far end of D8 is the same in both and drops out. A peak that lasts less than 0.1 s can be missed between two pictures, so for the release at once the tables use the largest value of the whole run, which is kept every 4 ms;
- **an early hold is a late one with the sign turned.** A hold that is late by d leaves h_real - h_plan = +1 on the sled for the time d after the planned moment (at once), or a pull of the share d/T through the spread. A hold that is early by d leaves the same with the other sign, d earlier, which on a track that is the same everywhere is the same answer moved by V d. Proof runs: 30.67 mm against 30.76 mm at once for 10 ms, and 49.41 mm against 48.49 mm for a spread over 1 s and 100 ms. The small differences are the planned run's own error, which adds with one sign and takes away with the other;
- **a share x that is out of step for good** (a part of the craft that stays, or a mass that is off) adds x / 0.03 times what the 3% run adds. Proof run: 19.21 mm added at 5% for a spread over 1 s, against 11.52 x 5 / 3 = 19.20 mm.

## D10. Why a spread widens the tolerance in time

A hold that is late by d leaves the craft's whole pull F on the sled for d longer than the plan has it. The push that lands on the casing without the tracks' pull to match it is F d, whatever the spread. What the spread changes is the length of track it lands on. At once it lands on the V d that the craft passes in that time, 300 m for 10 ms, and the craft's own 200 m. With a spread over T it is laid along V T, 30 km for 1 s, the share d / T of the pull at each place.

The mistimed spread is exactly the mean of mistimed releases at once, begun at every moment of the spread and each at its own place: in the terms of D1, h_real - h_plan for the spread is (1/T) times the integral over s from 0 to T of the same difference for a release at once begun at s. So its gap error at any place and time is the mean of gap errors of late releases at once that are spread over V T of track. The sharp local error of a late release at once, 30.8 mm within 0.04 s over a few hundred meters, is divided by about V T over its own width. The slow part, which is broad, is divided by less, and it is what is left: 4.9 mm after 7.6 s for 10 ms on a spread over 1 s, and a third of that for 3 s.

The report uses this to follow a late spread past 7.6 s: the long run of a release at once with the hold 10 ms late, less the planned long run, is begun again at each tenth of a second through the spread, each time 3 km farther along, and the mean is taken. Adding up in parts a tenth of a second apart reads high: 6.33 mm at 7.6 s where the spread's own run has 4.93 mm, and 2.02 mm where the 3 s spread's own run has 1.59 mm. So it is used for how the error goes on in time, as a ratio, and not for its size.

The tolerances of Part D item 3 are read on a straight line between the runs on either side of 5 mm and of 15 mm. For the spreads the error is in proportion to d within a percent (4.93, 14.70 and 48.18 mm added for 10, 30 and 100 ms on 1 s), so the reading is safe. For the release at once it is not in proportion (15.3 mm at 3 ms, 30.8 mm at 10 ms), which is why round 44's reading between 0 and 10 ms was too wide.
