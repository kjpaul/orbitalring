# Round 29: an independent check of rounds 27, 27b and 28 (December 2026)

Brief: `Vol_III/Claude_Code_instructions_round29_independent_check_2026-12-08.md`.
Tool: `tools/round29_independent_check.py` (about 2 minutes). Logs: `runs/round29_logs/`, one file for each part, A to I.
No default was changed. No tool or log of rounds 26 to 28 was edited. Nothing was written into `Vol_III`. The book is not changed by this report.

**The order of work was kept.** Parts A to H of the tool, and Parts 1 to 3 of this report, were written before any file of rounds 26 to 28 was opened. The only things known of those rounds at that stage were the three findings named in the brief. Part I of the tool and Parts 4 to 7 of this report were written after the three reports were read. The tools of rounds 27 and 28 were not opened at all, and nothing is imported from them.

Every result is marked:

- **[DERIVED]** worked out here from Newton's second law, by hand or by solving the equations written in this report.
- **[PAPER]** taken from a paper that was opened in this round, with the page.
- **[ASSUMED]** a figure or a property that the book does not give.
- **[NOT CHECKED]** something of rounds 27 and 28 that this round did not redo.

Nothing in this round is a time simulation. Every number comes from the roots of linear equations for small motions, one shape at a time. So this round checks the equations of rounds 27 and 28 and their roots. It does not check their time simulation step by step.

## The verdicts in short

1. **The ring's shapes in its own plane all grow: stands.** My own equations give an e-fold time of 941 s for the shift, where round 27 has 943 s, and the same times for every other shape that I compared. Two limits apply. The growth on day 0 of the deployment needs half of the cable to push, which a cable cannot do, so that one result does not stand as written (Doubt 1). And none of it includes the anchor lines, motion out of the plane, or anything that is not a small motion.
2. **The book's bearing cannot steady them while it holds the gap: stands, and it is stronger than round 28 put it.** It is a property of every law that holds the gap, not of the laws that were tried. Add the cable's equation and the casing's equation and the bearing's force drops out, whatever its law. With the gap held, what is left has no bearing in it, and it is unstable. What round 28 says about how far the gap must swing belongs to one particular law, and I did not reproduce those figures.
3. **The "hypersonic stiffness" has the wrong sign for a load that stands on the casing: stands.** The 7,423 GN is the right size for the bend across the loaded stretch, and the bend is a hump, not a sag. The same is true under a moving sled, which rounds 27 and 28 did not model: the size the book gives is right and grows with the sled's speed, and the sign is the other one.

One thing came out of the derivation that the book session asked about directly. The tension formula T = m_cable × m_casing × v² / (m_cable + m_casing) is exact for a ring brought to speed at one radius, and that value of the tension is exactly the edge of the test for the short shapes. The rise from 527 km to 700 km takes 158.7 GN off it, and that puts the ring 19 % on the wrong side.

## Part 1. The straight cable (derived before rounds 26 to 28 were opened)

### 1.1 The equations

A cable of mass m_c for each meter is under tension T and moves along its own length at speed U. The x axis lies along it. Its sideways displacement is y_c(x, t). A piece of cable that is at x at time t is at x + U dt a moment later, so its sideways velocity is (∂/∂t + U ∂/∂x) y_c and its sideways acceleration is that operator applied twice. Newton's second law for one meter of cable, with F the sideways force that the casing puts on it through the bearing:

m_c (∂/∂t + U ∂/∂x)² y_c = T ∂²y_c/∂x² − F.

The casing has mass m_s for each meter and does not move along x. It carries no tension, because it has an expansion joint at every site. Its displacement is y_s(x, t):

m_s ∂²y_s/∂t² = + F.

These are the two equations. Everything in Part 1 follows from them.

### 1.2 The gap held rigidly

If the bearing holds the gap, y_c = y_s = y. Add the two equations. F drops out:

(m_c + m_s) ∂²y/∂t² + 2 m_c U ∂²y/∂x∂t + (m_c U² − T) ∂²y/∂x² = 0.

Try y = exp(i(kx − ωt)):

(m_c + m_s) ω² − 2 m_c U k ω + (m_c U² − T) k² = 0.

ω = k [ m_c U ± sqrt( (m_c + m_s) T − m_c m_s U² ) ] / (m_c + m_s).

If the quantity under the root is negative, ω is complex and one of the two waves grows. So:

**A stationary mass that rides on the moving cable across a rigid gap is steady when T ≥ μ U², with μ = m_c m_s / (m_c + m_s), and a bend of any wavelength grows when T < μ U².** [DERIVED]

With the book's figures, μ = 10,754 kg/m and μ U² = 841.7 GN at U = 8,847 m/s. The tension is 683.0 GN. The test fails. The growth rate is k × sqrt((μU² − T)/(m_c + m_s)) = k × 1,171 m/s:

| Wavelength | e-fold time |
|---|---|
| 44,473 km | 101 min |
| 1,000 km | 136 s |
| 100 km | 13.6 s |
| 10 km | 1.4 s |
| 1 km | 0.14 s |

The growing bend travels with the cable at m_c U/(m_c + m_s) = 7,928 m/s over the casing. In this model nothing limits the growth at short wavelengths. Bending stiffness would (Part 4).

Put as a speed: with T = 683.0 GN the pair is steady up to a relative speed of sqrt(T/μ) = 7,969 m/s. The ring runs at 8,847 m/s.

### 1.3 A spring across the gap

Let F = κ (y_c − y_s), with κ in N/m for each meter of ring. The two equations then give, for exp(i(kx − ωt)),

[ m_c (ω − U k)² − T k² ] m_s ω² − κ [ m_c (ω − U k)² − T k² + m_s ω² ] = 0.

As κ goes to infinity this is the rigid case. As κ goes to zero the two bodies part: the cable carries its own waves at U ± c, with c = sqrt(T/m_c) = 2,568 m/s, and the casing drifts.

Solved over all wavelengths from 44,473 km to 20 m [DERIVED; κ is ASSUMED and swept, written as the frequency f_b at which the casing would bounce on the bearing, κ = m_s (2π f_b)²]:

| f_b | κ (N/m²) | Grows at every wavelength down to | Fastest e-fold | At wavelength |
|---|---|---|---|---|
| 0.01 Hz | 47 | 431 km | 69 s | 643 km |
| 0.1 Hz | 4.7e3 | 43 km | 6.9 s | 64 km |
| 1 Hz | 4.7e5 | 4.3 km | 0.69 s | 6.4 km |
| 10 Hz | 4.7e7 | 431 m | 69 ms | 642 m |
| 100 Hz | 4.7e9 | 43 m | 6.9 ms | 64 m |

A spring does not steady the long bends. It only cuts off the short ones, and the stiffer the bearing, the shorter and the faster the worst bend. At long wavelengths the growth is the rigid-gap growth to four digits.

Raising the tension to the edge does not cure the sprung case. With f_b = 1 Hz the fastest growth is 1.45 1/s at T = 683 GN, 1.39 1/s at T = μU², and 1.12 1/s at twice that. It stops only when the cable is slower than its own waves. The reason is that the cable's slow wave, which runs at U − c over the casing, is carried backward relative to the cable but forward relative to the casing. Seen from the casing, its energy falls as it grows. Tie anything on the casing's side to it and the two can grow together. Doaré's paper says the same of pipes (Part 3).

### 1.4 A load that stands

Steady shapes in the casing's frame have no time derivative. With the gap held, and q the load for each meter on the casing, positive in the direction it pushes:

(T − m_c U²) d²y/dx² = − q, so d²y/dx² = + q / (m_c U² − T).

For a string at rest the same equation reads T d²y/dx² = − q. The size m_c U² − T = 7,423 GN is the book's "effective tension". The sign is the other one. [DERIVED]

What that means: under a point load P the cable's slope turns by P/(m_c U² − T), in the direction of the push, and only on the downstream side. That is plain momentum. The cable arrives straight, because no wave can run upstream against it, takes a sideways impulse from the load, and leaves at an angle. It does not form a tent around the load. Across a load spread over a length L, the middle is displaced less in the direction of the load than the two ends are, by q L²/(8 (m_c U² − T)). The loaded stretch is a hump, not a sag.

### 1.5 A load that moves

Let the load move along the casing at speed V (east positive; the cable runs west, so its speed past the load is U + V). In the load's frame the shape is steady. Both bodies now stream through that frame, the casing at V and the cable at U + V:

[ T − m_s V² − m_c (U + V)² ] d²y/dξ² = − q.

So the load sees K(V) = m_s V² + m_c (U + V)² − T in place of the 7,423 GN. [DERIVED] K(V) is zero only if (m_c + m_s) T ≥ m_c m_s U², which is the test of 1.2 again. For the book's ring it never is. Its least value is μU² − T = 158.7 GN, for a load moving west at 7,928 m/s.

## Part 2. The ring, with gravity (derived before rounds 26 to 28 were opened)

### 2.1 The equations

Each body is a hoop of radius R that turns at its own angular rate Ω (the casing east at 516 m/s, the cable west at 8,331 m/s). A particle of the hoop is displaced by u outward and by w along the ring. Its position is r = R + u at the angle θ + Ωt + w/R. In polar coordinates its acceleration is

- radial: d²r/dt² − r (dφ/dt)² = ü − RΩ² − Ω² u − 2Ω ẇ,
- along the ring: r d²φ/dt² + 2 (dr/dt)(dφ/dt) = ẅ + 2Ω u̇,

to first order, with a dot for the time derivative following the particle. Seen at a fixed angle that derivative is D = ∂/∂t + Ω ∂/∂φ.

Gravity is a point mass: − GM/r² = − g + 2 g u/R, along the radius at the particle.

The tension is T + EA ε, with the strain ε = (u + ∂w/∂φ)/R. The unit tangent turns by (∂u/∂φ)/R. Taking the derivative of (tension × tangent) along the hoop gives, for each meter:

- radial: − T/R + (T/R²)(∂²u/∂φ² − ∂w/∂φ) − (EA/R²)(u + ∂w/∂φ),
- along the ring: (EA/R²)(∂u/∂φ + ∂²w/∂φ²) + (T/R²) ∂u/∂φ.

The bearing pushes the casing outward and the cable inward with f0 = m_s (g − v_s²/R) = 95,021 N/m, along the normal of the curve. On a tilted curve that push has a part along the ring, ∓ f0 (∂u/∂φ)/R, and for each meter of unstretched hoop it is spread by the strain, ± f0 (∂w/∂φ)/R. These terms have the same form as the tension terms with T replaced by ± f0 R.

So for one body (m, Ω, T, EA), with N the bearing's force outward on the casing and inward on the cable beyond f0:

m [ D²u − Ω² u − 2Ω D w − 2 g u/R ] = (T/R²)(u″ − w′) − (EA/R²)(u + w′) ∓ f0 w′/R ∓ N,

m [ D²w + 2Ω D u ] = (EA/R²)(u′ + w″) + (T/R²) u′ ± f0 u′/R,

upper signs for the cable, lower for the casing, a prime for ∂/∂φ. The casing has T = 0 and, in the base case, EA = 0 (expansion joints). The steady state is m_c v_c²/R = m_c g + T/R + f0, which gives T = 682.98 GN from the book's masses and speeds (the book: 683.0 GN).

With the gap held, u is the same for both, and adding the two radial equations removes N. The unknowns for a shape with n waves are then u, w_cable and w_casing. With a spring, N = κ (u_cable − u_casing) and there are four unknowns. Each shape exp(inφ + λt) gives a small matrix that is quadratic in λ. The tool solves it. A shape grows when a root has a positive real part.

### 2.2 Checks of the ring's equations

| Check | Result |
|---|---|
| A rigid shift of a spinning hoop with no gravity | Both equations are satisfied term by term. [by hand] |
| Free particles in orbit (T = 0, EA = 0) | No growth. The equations reduce to Hill's, with the frequency Ω. |
| A stiff hoop at circular speed, shifted | By hand (2.5 below): grows at Ω/√2. Tool: 7.496792e-4 1/s both. |
| The ring at 1,000 and 100,000 waves, gap held | 0.165431 and 16.54208 1/s. The straight formula of 1.2: 0.165421 and 16.54208 1/s. |
| The tension from the two balances | 682.98 GN; the book has 683.0 GN. |

### 2.3 Question a: when is a riding mass steady, and when does a bend grow?

On a straight cable with the gap held: steady when T ≥ μU². [DERIVED, 1.2]

On the ring with the gap held, the book's ring at 700 km, casing free along its length [DERIVED]:

| Waves | e-fold time | Speed of the growing pattern over the casing |
|---|---|---|
| 1 (the shift) | 941 s = 15.7 min | 1,149 m/s westward |
| 2 | 670 s = 11.2 min | 5,300 |
| 3 | 595 s | 6,568 |
| 4 | 554 s | 7,108 |
| 8 | 453 s | 7,706 |
| 16 | 313 s | 7,871 |
| 30 | 189 s | 7,912 |
| 100 | 60 s | 7,927 |
| 1,000 | 6.0 s | 7,928 |
| 10,000 | 0.60 s | 7,928 |

All 36 shapes that were listed grow, from 1 wave to 10,000.

There are two causes, and they add.

- **Gravity and the curve.** They act like a spring of negative stiffness under the ring. This alone gives a growth rate of about 1.0e-3 to 1.8e-3 1/s (9 to 16 minutes) at every number of waves. Meeting the test T ≥ μU² does not remove it: a ring brought to the same relative speed at one radius has T = μU² = 841.7 GN, and its shapes still grow at 1.06e-3 (shift), 1.48e-3 (2 waves), 1.81e-3 (10 waves) and 1.84e-3 1/s (100 waves).
- **The shortfall of tension, T < μU².** This is the straight-cable growth. It rises in proportion to the number of waves and takes over above about 10 waves.

So on the ring a riding mass is never steady at the longest shapes by itself, at any tension, and it is steady at the short ones only if T ≥ μU² and the gap is truly rigid.

A stiffness of the casing along its length ([ASSUMED] 3.53e11 N, the figure the brief names) changes the shift from 941 s to 986 s and leaves the others as they were. A cable that cannot stretch changes the shift to 1,119 s. A spring across the gap in place of the rigid hold changes nothing up to 100 waves.

### 2.4 Question e: the shift

It grows. The e-fold time is 941 s, 15.7 minutes, which is a doubling every 10.9 minutes. [DERIVED] A rigid hoop that does not turn would have sqrt(g/2R), 22.2 minutes. The ring is faster than the rigid hoop because the cable stretches and the casing slides along the ring. In the growing motion, for 1 m of radial shift the cable's material moves 0.68 m along the ring and the casing's 1.0 m.

### 2.5 The shift on day 0, by hand

Before the deployment both bodies are at circular speed, Ω² = g/R, and the tension is zero. Take a hoop that cannot stretch and shift it by a(t): u = a cos φ, w = − a sin φ. Put τ cos φ for the change of tension. The two equations give

- radial: m (ä − 2Ω² a) = − τ/R,
- along the ring: m (ä + Ω² a) = + τ/R.

So ä = Ω² a / 2, which is the known result for a rigid hoop, and τ = 1.5 m g a. [DERIVED] The shift needs a tension that swings by ± 1.5 m g a around the ring: 1.485 MN for each meter of shift at the build radius. With a standing tension of zero, half of the ring would have to be in compression. See Doubt 1.

### 2.6 Question d: the tension formula

**At one radius it is exact.** Let both bodies start at the circular speed v0, with v0² = g R. The LIMs move momentum from one to the other, so m_c Δ_c = m_s Δ_s, and the relative speed is U = Δ_c + Δ_s. Then Δ_c = m_s U/(m_c + m_s) and Δ_s = m_c U/(m_c + m_s). The balance of 2.1, with the casing's weight carried by the cable, is

T = m_c v_c² + m_s v_s² − (m_c + m_s) g R
  = m_c (2 v0 Δ_c + Δ_c²) + m_s (− 2 v0 Δ_s + Δ_s²)
  = m_c Δ_c² + m_s Δ_s²
  = m_c m_s U² / (m_c + m_s).

The terms in v0 cancel because the momentum is conserved. [DERIVED by hand; the tool confirms it to twelve digits at two radii and three speeds.] It assumes that the casing carries no tension of its own, that the cable and the casing are at the same radius, and that nothing else pulls on the ring.

**With the rise it is not.** The ring is built at 6,905,500 m and ends at 7,078,137 m. Angular momentum is conserved, not speed. The speed of the two bodies' common momentum at the top is v_cm = v0(build) × r_build/r = 7,412.2 m/s, where a circular orbit at the top needs v0 = 7,504.3 m/s. The same algebra then gives

T = μ U² − (m_c + m_s)(GM/r)(1 − r_build/r) = 841.71 − 158.74 = 682.97 GN.

[DERIVED] This is the book's 683.0 GN, and it is also E A × 2.5 % = 683.0 GN, so the three statements in the book (the balance, the momentum, the stretch) agree with one another. The rise costs 158.7 GN, 19 % of the one-radius value. T/(μU²) = 0.811.

**What this does to the test.** The one-radius formula is the edge of the test of 1.2, exactly. Any ring made by sharing an orbit's momentum between a cable and a casing at one radius sits on the edge. Building low and rising puts it below. Through the deployment, with the radius following the cable's stretch [DERIVED]:

| Relative speed | Altitude | T | μU² | T/μU² |
|---|---|---|---|---|
| 100 m/s | 527.4 km | 0.09 GN | 0.11 GN | 0.800 |
| 1,000 | 529.6 | 8.82 | 11.02 | 0.800 |
| 4,000 | 562.9 | 140.8 | 175.5 | 0.802 |
| 8,000 | 668.8 | 559.5 | 691.3 | 0.809 |
| 8,847 | 700.0 | 683.0 | 841.7 | 0.811 |

The ratio is close to 0.80 on every day. The edge is not crossed at some point on the way. The ring is on the wrong side from the first day to the last.

### 2.7 Question b: a load that stands on the casing

The ring's steady shape under a load was found by solving the equations of 2.1 for each number of waves with the load's pattern standing on the casing, gap held, and adding them up. [DERIVED] One thing had to be [ASSUMED]: the casing is held in place along its length. If it is free to slide and has no stiffness along its length, there is no steady shape at all. The bearing's standing push on a tilted cable has a part along the ring, and nothing balances it, so the casing slides downhill.

"Bend across the load" is the middle of the loaded stretch against its two ends, positive toward the Earth.

| Case | Book | String at rest on 683 GN | Derived here: bend across the load | Whole-ring shape, 2 waves and up | Shift (1 wave) | Mean radius |
|---|---|---|---|---|---|---|
| Section 3.2, 20,000 kg/m on 1 km (63.3 MN extra) | 11.6 mm | + 11.59 mm | − 1.067 mm | 11.9 m outward at the load, 4.4 m inward elsewhere | 14.8 m | − 2.0 m |
| Section 3.2, 100,000 kg/m on 100 m (69.7 MN extra) | 1.3 mm | + 1.275 mm | − 0.117 mm | 13.1 m outward at the load | 16.2 m | − 2.2 m |
| Section 16.2, 40 MN on 124 m | under 0.2 mm | + 0.907 mm | − 0.0835 mm | 7.5 m outward at the load | 9.3 m | − 1.3 m |

Reading it:

- The book's arithmetic is right. q L²/(8T) is 11.6 mm and 1.3 mm on 683 GN, and 0.083 mm for the spacecraft on 7,423 GN.
- That formula is the sag of a string between two fixed ends that sit at the edges of the load. It is the bend across the loaded stretch only. It is not how far the cable moves.
- On the running cable the bend across the load has the size the book gives with the effective tension (1.07 mm, 0.12 mm, 0.08 mm) and the opposite sign. The straight formula of 1.4 and the ring's sum agree to four digits.
- The cable as a whole moves by meters, not millimeters. The load turns the cable's path by P/(m_c U² − T), which is 8.5 millionths of a radian for the 63.3 MN station, and the ring is 44,473 km around. The scale is P R/(m_c U² − T) = 60 m for that station and 38 m for the spacecraft. The loaded place ends up as the outermost corner of the ring, 8 to 13 m farther from the Earth than before, while the weight pulls it toward the Earth. That is what a stream does when it is kicked inward at one place on each lap: the kick is the corner of its path.
- None of these shapes would be held. Each is a balance of forces on a ring that is unstable in every shape (2.3). There are no anchor lines in this model.

### 2.8 Question c: a load that moves along the casing

Gap held. The load is the book's sled, 10 km long, 525 kg/m of sled and 500 kg/m of spacecraft. Its net weight for each kilogram is g − (516 + V)²/R, which passes zero at 6,988 m/s over the casing and is upward beyond that. [DERIVED from 1.5; the ring's sum agrees with the straight formula to 0.1 % at 0, 10 and 30 km/s]

| Sled speed east | K(V) | Cable passes the sled at | Net weight | Bend across the 10 km sled |
|---|---|---|---|---|
| 0 | 7,423 GN | 8,847 m/s | 7.92 N/kg down | 13.7 mm |
| 1,000 m/s | 9,371 | 9,847 | 7.63 | 10.4 mm |
| 4,000 | 16,602 | 12,847 | 5.08 | 3.9 mm |
| 6,988 | 25,872 | 15,835 | 0 | 0 |
| 10,000 | 37,305 | 18,847 | 7.67 up | 2.6 mm |
| 20,000 | 90,302 | 28,847 | 51.5 up | 7.3 mm |
| 30,000 | 166,412 | 38,847 | 123.6 up | 9.5 mm |

At every speed the middle of the sled's stretch of cable is displaced against the load relative to its ends (outward while the sled is heavy, inward once it lifts). On a string at rest on 683 GN the same sled would bend the cable by 149 mm the other way.

So for the sled:

- **The size the book claims holds.** Under a moving sled the cable answers with K(V), which starts at the book's 7,423 GN and rises to 166,000 GN at 30 km/s. The bend across the sled stays under 14 mm. The casing's own mass adds m_s V² to it, which the book does not count; at 30 km/s that is 10,800 GN.
- **The sign does not.** It is not the stiffness of a string that pulls back toward its rest line. The cable under the sled is turned aside and stays turned. Behind an eastbound sled the cable has been kicked, and the kick is carried west with the cable.
- **There is no speed at which the stiffness is lost, in either direction, while the gap is held.** For a westbound sled the book's Section 3.1 names a range of 6,300 to 11,400 m/s in which the cable passes the sled slower than its waves. That is right for a bare cable: m_c (U − V)² − T passes through zero at 6,279 and 11,415 m/s. With the casing's mass tied to the cable, K(V) is 473 GN at 6,279 m/s, 158 GN at 7,928 m/s and 256 GN at 8,847 m/s. It never reaches zero. The reason it cannot reach zero is the same reason the ring is unstable: both are the statement that (m_c + m_s) T < m_c m_s U².
- **With a spring in the bearing** the casing is set ringing by the sled. In this model the casing has no stiffness of its own, so behind the sled both bodies ripple with a wavelength close to V/f_b: 1 km at 1,000 m/s on a 1 Hz bearing, 100 m on a 10 Hz bearing. [DERIVED; f_b ASSUMED] The casing's bending stiffness, which is left out here, would change this at short wavelengths.
- **None of it is held for long**, because the medium the sled runs over is unstable. A steady answer to a moving load means something only for a time short against the growth times of 2.3 at the wavelengths the sled excites. For a 10 km sled that is about a second with the gap held (1.2). This was not followed in time. [NOT CHECKED: no time simulation of a sled]

## Part 3. The check against a published result (done before rounds 26 to 28 were opened)

**The paper.** Olivier Doaré, "Dissipation effect on local and global stability of fluid-conveying pipes", Journal of Sound and Vibration 329 (2010), pages 72 to 83. Opened at `https://perso.ensta.fr/~doare/files/doare_jsv2010.pdf` and read as text. Nothing below is from memory.

**His equation.** Equation (1), page 73, is a beam of stiffness EI and mass m for each meter that carries a fluid of mass M for each meter at speed U, on an elastic foundation S, under a tension N, with a viscous damper c and a structural damping. With the bending, the foundation and the damping set to zero it is my rigid-gap equation of 1.2, term for term: the fluid is the cable and the pipe is the casing. His mass ratio is β = M/(M + m) (Equation (4), page 74), which is 0.8962 for the ring.

**His results, as printed** [PAPER]:

- Equation (15), page 75: the tensioned pipe with no damping is stable if v < v_i = sqrt(1/(1 − β)), where v is the flow speed scaled so that v = U sqrt(M/N).
- Equation (18), page 76: "as soon as σ>0 or α>0, the medium is unstable if v>1".
- Equation (9), page 74: the pipe on a foundation with no tension and no damping is stable if v < sqrt(2/(1 − β)).
- Equation (11), page 74: with viscous damping it is unstable for v > √2.
- Equation (16), page 75: the instability of the tensioned pipe is absolute if v > sqrt(8/(8 − 9β)) and convective otherwise.

**The reproduction.** I added bending, a foundation and a damper to my own straight equation and found the speed at which growth begins by bisection, with numbers, for three mass ratios. [DERIVED, against PAPER]

| β | Tensioned, no damping: mine | Eq. (15) | Tensioned, damped: mine | Eq. (18) | Foundation, no damping: mine | Eq. (9) | Foundation, damped: mine | Eq. (11) |
|---|---|---|---|---|---|---|---|---|
| 0.8962 (the ring) | 3.1033 | 3.1033 | 1.0000 | 1 | 4.3888 | 4.3888 | 1.4142 | 1.4142 |
| 0.5 | 1.4142 | 1.4142 | 1.0000 | 1 | 2.0000 | 2.0000 | 1.4142 | 1.4142 |
| 0.2 | 1.1180 | 1.1180 | 1.0000 | 1 | 1.5811 | 1.5811 | 1.4142 | 1.4142 |

All twelve agree to five digits. Equation (15) in dimensional form is U < sqrt(N (M + m)/(M m)), which is T ≥ μU². For the ring that is 7,969 m/s. The ring runs at v = 3.445 against a limit of 3.103.

Two more things from the paper bear on the ring.

- Equation (18) says that with any damping fixed to the pipe, however small, the limit falls to v = 1, the wave speed itself: 2,568 m/s for the ring. Page 76: "damping has a destabilizing effect, here for any value of the mass ratio β". The paper explains it by waves of negative energy (Section 3.3, pages 76 to 77).
- By Equation (16) the ring's instability is of the convective kind: 8 − 9β is negative for β above 8/9, and the ring has 0.8962. In a pipe of finite length a convective disturbance is carried out of the end. A ring has no end. The disturbance comes back around. [my reading, not a statement in the paper]

**What the check covers.** It covers the straight equation of 1.2 and its extension with bending, foundation and damping. It does not cover the ring's equations of 2.1, which have no published counterpart that I opened. Those rest on the checks of 2.2 and on the agreement with round 27 (Part 4), which was written separately.

## Part 4. The comparison with rounds 27, 27b and 28

Rounds 27 and 28 call the equations for small motions LIN, the straight version FLAT and the time simulation SIM. My equations are a third writing of LIN and FLAT. I did not write a SIM.

### 4.1 Where the numbers can be set side by side

| Quantity | Rounds 27, 27b, 28 | This round |
|---|---|---|
| Tension from the balance | 682.97 GN | 682.98 GN |
| Shift, e-fold | 943.4 s (15.7 min) | 941.4 s |
| Shapes 2, 3, 4, 8 | 11.2, 9.9, 9.2, 7.5 min | 11.16, 9.91, 9.23, 7.55 min |
| 64 waves; 1,000 waves; rigid gap | 93 s; 6.0 s | 93 s; 6.0 s |
| Shift with the casing at 3.53e11 N along its length | 16.5 min | 16.4 min |
| The even swelling, period | 41.7 min | 42.1 min |
| The short-shape test | T (m_c + m_s) > m_c m_s v² | the same, derived in 1.2 |
| Margin at the design point | 0.811 | 0.8114 |
| Speed limit with no damping; with damping on the casing | 7,969 m/s; 2,568 m/s | 7,969 m/s; 2,568 m/s |
| A ring brought to speed at one radius | on the edge, margin 1.000000 | T = μU² exactly, by hand |
| That ring's growth at 64 waves and up | about 9.1 min | 9.05 min (1.84e-3 1/s) |
| Casing limit, tension held; tension from the balance | 9,529; 10,673 kg/m | 9,529; 10,676 kg/m |
| Rigid gap with bending 1.332e14 N m²: cut-off, fastest | 182 m; 49 ms at 257 m | 182 m; 50 ms at 258 m |
| Spring 1e7 N/m²: cut-off, fastest | 936 m; 150 ms at 1.4 km | 937 m; 150 ms at 1.40 km |
| Spring 1e5 N/m²: cut-off, fastest | 9.4 km; 1.5 s at 14.0 km | 9.37 km; 1.50 s at 13.98 km |
| Day 0: shift; 64 to 100 waves | 17.9 min; 9.4 min | 17.8 min; 9.4 min |
| Margin through the deployment | about 20 % short on every day | 0.800 to 0.811 |
| 5,000 t on 124 m: shift; the rest, at the load | 9.3 m; 6.1 + 1.4 m outward | 9.3 m; 7.5 m outward |
| Casing free along the ring, spring 1e3, 1,000 and 10,000 waves | 4.3 and 0.4 min (round 27) | 4.32 and 0.43 min |

The even swelling differs by 1 %. Mine has each body keep its own angular momentum; I did not find out what round 27's has. It does not bear on any finding. I did not find any other difference in a number.

So the equations of round 27 and round 28 are confirmed by a third, separate derivation, shape by shape. What is not confirmed by this round is their time simulation as such. It was checked against LIN in those rounds, and LIN is what I have confirmed.

### 4.2 Round 28's ten short answers

| | Round 28's answer | Verdict | Why |
|---|---|---|---|
| 1 | Bending steadies only shapes shorter than 182 m | **Stands**, given its stiffness figures | From 1.2 with bending, the cut-off is where EI k² = μU² − T. With 1.332e14 N m² that is 182 m. The stiffnesses themselves are ASSUMED there and were not checked. A casing with a slip joint every 500 m may not bend as one beam. The cable alone gives 176 m, so that hardly matters. |
| 2 | The bearing's give sets the cut-off before bending does | **Stands in part** | The cut-offs and the fastest growths are reproduced (4.1). But shapes shorter than the cut-off are steady only if the casing cannot slide along the ring. With the casing free along its length they grow in minutes (Doubt 2). |
| 3 | Damping does not help, and damping fixed to the casing harms | **Stands** | Doaré's Equation (18), page 76, and my own run: a gap damper as the casing sees it makes the short shapes that were steady grow. A gap damper as the cable sees it is worse (Doubt 4). |
| 4 | The bearing cannot steady the ring while it holds the gap | **Stands**, and for every law | The sum of the two equations has no bearing in it (Doubt 3). The figures for how far the gap must swing (1.6 to 1.9 times; 9 to 70 m) are **cannot tell**: they belong to one least-effort law and I did not reproduce them. |
| 5 | A law was found that stops the growth from 100 waves down, on paper | **Stands on the straight cable; cannot tell on the ring** | In my straight equations the law (soft hold of the casing, damper that rides with the cable) makes every wavelength I tried from 6.3 to 400 km decay, and 100 N/m² left on the gap brings growth back at 209 km and longer. Its delay limit, its sensing needs and its behavior on the ring were not checked. Its result for 6 to 64 waves depends on Doubt 5. |
| 6 | Shapes 1 to 5 are out of the bearing's reach; the LIMs can hold them | **Cannot tell** | Not redone. The first half follows from answer 4. The LIM figures (0.7 N/m for each meter) were not checked. |
| 7 | No ring sized by the book's quadratic passes the short-shape test | **Stands** | The one-radius identity is proved by hand in 2.6. The design point's 0.811 is reproduced. The 216 other rings were not rerun. |
| 8 | The 9,529 against 10,665 kg/m is the tension | **Stands** | Reproduced: 9,529 kg/m with the tension held, 10,676 kg/m with the tension from the balance (757.5 GN). |
| 9 | The literature has this instability | **Stands for Doaré; cannot tell for Lofstrom** | Doaré's paper was opened here and its criteria reproduced with numbers (Part 3). Lofstrom's papers were not opened in this round. |
| 10 | The "hypersonic stiffness" does not hold; right number, wrong sign | **Stands** | 1.4 and 2.7. To be exact about what is right: the 7,423 GN gives the correct size of the bend across a loaded stretch. It does not give how far the cable moves, and the bend is the other way. |

### 4.3 Where I differ, or add

1. **Round 28's "steady below the cut-off" needs a casing that is stiff along its length.** Round 28 says so itself (its note 2 on round 27). With expansion joints that assumption is in doubt (Doubt 2).
2. **Every law, not the laws tried** (Doubt 3).
3. **A moving load** was not modeled before. It is in 1.5 and 2.8.
4. **Day 0.** Round 27b's growth on day 0 is right as a root of the equations and does not describe a cable (Doubt 1).
5. **The size of the bend.** Round 28's table says of Section 3.2's 11.6 mm and 1.3 mm "does not hold; the formula is that of a string at rest between fixed ends". I agree, and add that the formula with the effective tension gives the right size of the bend across the load, with the sign reversed, and that it was never a measure of how far the cable moves.
6. **Where the edge falls along the deployment** was marked unverified in round 28's table (Section 16.3, line 82). It is in 2.6: there is no crossing. The ratio is 0.80 from the first day.

## Part 5. The doubts the book session wanted looked at

### Doubt 1. The cable at no tension

**Does the growth on day 0 need any stretch of the cable to be in compression? Yes.** [DERIVED]

By hand (2.5), a shift a of a hoop at circular speed needs a tension that swings by ± 1.5 m g a around the ring, 1.485 MN for each meter of shift. From the tool, the growing motion of each shape needs a swing of tension in proportion to its amplitude, and the amplitude at which that swing equals the standing tension is:

| Relative speed | Tension | Shift | 2 waves | 8 waves | 100 waves |
|---|---|---|---|---|---|
| 0 (day 0) | 0 | 0 | 0 | 0 | 0 |
| 1 m/s | 0.009 MN | 6 mm | 8 mm | 26 mm | 0.31 m |
| 10 m/s | 0.9 MN | 0.61 m | 0.84 m | 2.6 m | 31 m |
| 100 m/s | 88 MN | 61 m | 84 m | 254 m | 2.9 km |
| 500 m/s (about day 20) | 2.2 GN | 1.5 km | 2.1 km | 6.2 km | 63 km |
| 8,847 m/s | 683 GN | 448 km | 627 km | 1,610 km | 2,640 km |

On day 0 the limit is zero. Any motion of the linear model has the cable pushing over half of the ring, at any amplitude. So round 27b's e-fold time of 17.9 minutes on day 0 (mine: 17.8) is the rate for a hoop that can push, a rod bent into a circle. It is not the rate for a cable. The same holds for every shape on day 0, where round 27b gives 9 to 12 minutes and explains it by "the ring's stiffness along its length ties neighboring stretches together". That stiffness works in tension only.

**What does a cable that goes slack do instead?** Where the tension would be negative the cable is slack, and a slack stretch is so many free particles in orbit. Free particles in orbit do not run away from each other exponentially (2.2, the second check): they move on small ellipses about their place and drift along the orbit. So the ring on day 0 is pulled together over the half that is taut and falls freely over the half that is slack. Whether that half-taut ring still grows, and how fast, the linear equations cannot say, and I did not simulate it. **I do not know.** It needs a time simulation in which the cable's springs carry tension only. Round 27's SIM has springs that also push, so its day-0 check (12.30 m against 12.29 m) confirms the root and not the cable.

The doubt fades quickly. At 10 m/s of relative speed the linear result is good for shifts under 0.6 m, and by about day 20 for shifts under 1.5 km. So it touches the build and the first days of the deployment and nothing after. The casing is in the same position: with a joint at every site it cannot push along its length either.

### Doubt 2. The casing along its length

The casing has an expansion joint of 12.2 m at every site. A joint that is free to slide passes no force along the ring. So between its stops, the casing's stiffness along its length is zero over any distance longer than one 500 m piece, and round 28's 3.53e11 N does not apply. [my reading of the book's Sections 3.2 and 16; the joints' friction and stops are not given, ASSUMED free]

What changes with zero in place of 3.53e11 N [DERIVED]:

- **The shift:** 15.7 minutes in place of 16.4. Shapes 2 and up, with the gap held or sprung: no change above the bearing's cut-off.
- **Below the bearing's cut-off, steady becomes growing.** Round 28's tables A3 and A4 show "none" for shapes shorter than the cut-off. With the casing free along the ring those shapes grow:

| Spring | Waves | Casing 3.53e11 N | Casing free along the ring |
|---|---|---|---|
| 1e3 N/m² | 1,000 | none | 4.3 min |
| 1e3 | 10,000 | none | 26 s |
| 1e5 | 10,000 | none | 4.3 min |
| 1e5 | 16,000 | none | 2.7 min |

  The cause is the one in 2.7: a casing piece on a tilted cable is pushed along the ring by f0 times the slope, 95 kN/m for each unit of slope, and slides downhill. The LIMs have about 5 N/m to hold it with (round 28's figure, not checked), so they hold it only on slopes under about 5e-5.
- **A standing load has no steady shape** unless something holds the casing along the ring (2.7).
- **Round 28's law** (its B2) was run with 3.53e11 N. Its own row 3 notes that a free casing slides downhill along a tilted cable. How the law fares with a jointed casing was not run there or here. [NOT CHECKED]

What the real casing does depends on things the book does not give: whether the joints lock once the ring is at 700 km, their friction, and how much travel is left for the daily cycle. If they lock, the casing has some stiffness along its length and round 28's tables apply. If they slide, round 27's do. **I cannot tell which.** The book says the joints are needed for the daily thermal cycle, which argues for sliding.

### Doubt 3. The bearing

**It is a property of every law that holds the gap.** [DERIVED]

The cable's equation is (cable's own terms) = − F. The casing's is (casing's own terms) = + F. F is the bearing's force, and no assumption about it has been made: spring, attracting magnet under kilohertz control, any dependence on the gap, its rate, its history, or on anything else. Add the two. F is gone. If the law succeeds in holding the gap, the two displacements are equal, and the sum is a closed equation for that one displacement. It is the rigid-gap equation of 1.2 on the straight cable and of 2.1 on the ring. Neither has the bearing in it, and both are unstable. The better the law holds the gap, the closer the ring is to that equation.

The bearing is a pair of equal and opposite forces inside the ring. It cannot push the ring as a whole. It can change the ring's motion only by changing where the cable and the casing sit against each other, and "holding the gap" is the instruction not to do that.

What I can add as a number, for the short shapes [DERIVED]: from the same two equations, any motion that neither grows nor decays must have a gap that swings by at least

(m_c + m_s)(μU² − T) / (m_s (m_c U² − T)) = 0.206 m for each meter the cable moves,

whatever the law. The ring's equations give 0.212 at 64 waves and 0.206 at 250, 1,000 and 4,000. So a law across the gap can keep a short shape from growing only while the shape is under about five times the gap it is allowed to use: 0.5 m for the whole 100 mm, 73 mm for the 15 mm at which the book's protection acts. For shapes 1 to 16 this floor says nothing, because there the rigid-gap ring has steady motions of its own beside the growing one.

Round 28's figures (the gap swings by 1.6 to 1.9 times the amplitude, and by 9 to 70 m for each meter of the longest shapes) are for one law, the one that moves the growing root with the least force. I did not reproduce them. **Cannot tell.** They are larger than my floor, as they should be: the floor is for a motion that is only just not growing.

Whether some law that does not hold the gap steadies the ring is a different question. Round 28's law is one candidate, and on the straight cable it passes my check (4.2, answer 5).

### Doubt 4. The damper that rides with the cable

**What such a force does.** A force on the cable in proportion to its own sideways speed, in the cable's frame, with no reaction on the casing, lowers the growth and does not stop it. With a 1 Hz bearing the fastest growth goes from 1.45 1/s to 1.14 1/s at critical damping and 0.51 1/s at ten times that. [DERIVED, straight cable]

**Whether it can be made from the casing's side.** Three cases. [the first is DERIVED; the second and third are reasoning from the equations, not computed designs]

1. *Passively, by the cable's own plates.* The iron plates and the LIM reaction plates are conductors that pass through the casing's field. A change of the field at a plate drives eddy currents in it, and the rate of change that the plate sees is the rate following the cable. So the plates do give a force that goes as a rate in the cable's frame. But the field at the plate changes only when the gap changes. The force goes as the rate of the gap, not as the cable's own sideways speed, and it reacts on the casing. I ran that law: a damper on the gap's rate as the cable sees it. It is harmful. At 1 % of critical it raises the fastest growth from 1.45 to 12 1/s, at the shortest wavelength tried, and more with more damping. Seen from the cable, the casing is the fast stream, and damping tied to the cable feeds the casing's motion in the same way that damping tied to the casing feeds the cable's slow wave.
2. *Actively, as a force across the gap.* The casing's magnets can apply any force they are commanded to, including one computed as the cable's sideways rate in the cable's frame. That rate is ∂y/∂t + U ∂y/∂x of the cable's own position. Forming it needs the cable's position against something other than the casing, so the gap plus the casing's own position, and its slope along the ring from neighboring sensors. The force reacts on the casing. This is the damper in round 28's law. If the gap is held, the reaction cancels it exactly (Doubt 3). It works only by moving the casing.
3. *Without reaction on the casing.* Not with what the book has. Nothing on the cable is active, and every force the casing puts on the cable it also feels.

So: a force of that form can be commanded from the casing's side, it needs the casing's place measured against the Earth or the stars, and it is paid for in gap. It cannot be had passively from the cable's plates.

### Doubt 5. The direction of the bearing's standing push

Round 28's caution is that round 27's equations push each body along its own curve, the time simulation pushes both along the casing's curve, and the two differ once the gap is free.

**With the gap held the question does not arise.** The two curves are one curve. My rigid-gap results, and everything in rounds 27 and 28 with a held or stiffly sprung gap, do not depend on it. Round 28 reports agreement to four digits with a spring.

**In my derivation it is each body's own curve.** I got the terms of 2.1 two ways: from a push along the normal, and from an energy that depends only on the local gap. They agree, and both give each body a part along the ring in proportion to its own slope. The two parts are not equal and opposite when the gap varies along the ring. That is not a fault. A field between two surfaces that are not parallel pushes each along its own normal, and the difference is carried along the gap by the field.

**Which the real magnets do, I cannot tell.** The pull on a plate of iron is along the plate's own normal, which supports "own curve" for the cable. [reasoning from the field at an iron surface; not computed for the book's bearing] For the casing's coils I do not know. It depends on the magnets' geometry, which was not modeled in any round.

**What depends on it.** Only results with the gap free: round 28's law, rows 5 and 6 of its B2, where shapes 6 to 64 grow over days with one form and do not grow with the other. Those rows are open until the magnets are modeled.

## Part 6. The book's statements

These are the rows of round 28's Part D2. I read Sections 3.1, 3.2, 16.1 to 16.4 and the passages of Chapter 7 around lines 305 and 375 in this round. For rows in other chapters I give a verdict only where my derivation speaks to the statement itself. "Same" means I reach round 28's verdict from my own equations. "Not examined" means I did not read the passage and have no verdict of my own.

| Where | The statement | Round 28 | This round |
|---|---|---|---|
| 3.1, line 13 | "The cable is stiff against a passing sled because it moves past the sled faster than waves can travel along it." | Does not hold for a standing load. Sled not modeled. | **Differs.** Sled modeled (2.8). The size holds: the sled sees 7,423 GN rising to 166,000 GN, and the bend across it stays under 14 mm. The word "stiff" does not: the cable is turned aside and does not pull back. And the shape is not held. |
| 3.1, lines 15, 31, 33 | The cable "loses its stiffness" where it passes the sled slower than the wave speed. | Not tested for a sled. | **Differs.** True of a bare cable. With the casing's mass tied to the cable, K(V) never reaches zero: its least value is 158 GN, at 7,928 m/s westward. So there is no such range while the gap is held. With a real bearing: cannot tell. |
| 3.2, line 252 | "The higher tension helps ... the cable is stiffer against concentrated loads." | Holds in part. | Same. A higher tension raises T/μU². |
| 3.2, line 276 | "bends the cable very slightly ... the way a tightly stretched string carries a weight hung from it." | Does not hold. | Same. The loaded place becomes the outer corner of the cable's path (2.7). |
| 3.2, line 280 | "approximately ... 11.6 mm" and "only about 1.3 mm". | Does not hold. | Same, with the detail: the arithmetic is right for the sag of a string at rest across the loaded stretch. On the running cable the bend there is 1.07 mm and 0.12 mm the other way, and the cable as a whole moves by meters. |
| 3.2, line 282 | "effective tension of about 7,400 GN ... smaller by the same factor of eleven." | Does not hold. Right quantity, other sign. | Same. |
| 3.2, line 284 | "Building heavy concentrated stations is not the structural challenge it might appear to be." | Holds only under control. | Same. |
| 3.2, line 288 | The definition box of hypersonic stiffness. | Does not hold. The arithmetic is right. | Same. "A load on the casing therefore presses on cable that has only just arrived" and "has to turn aside the momentum of the cable streaming past" are both correct. "Resistance to bending" and "as if its tension were much higher" are not. |
| 3.3, line 319 | "L_char drops to about 4.1 m ... more like a rigid beam under sled loads". | Does not hold for a standing load. | Not examined. |
| 3.3 summary, line 359 | "the tension in the cable spreads a concentrated load along its length". | Holds only under control. | Does not hold as mechanics: nothing is spread upstream (1.4). Under control: same. |
| 7 intro, line 5 | "just the frictionless bearing". | Does not hold as "just". | Same (Doubt 3). |
| 7.6, line 307 | "the cable's stiffness makes concentrated loads manageable." | Holds only under control. | Same. |
| 7.7, lines 319, 321 | Active control required; it must hold the gap and answer disturbances. | Holds; does not hold as complete. | Same (Doubt 3). |
| 7.7, line 323 | "A variation that short does not move the casing". | Holds. | **Differs: cannot tell.** It holds only if the casing cannot slide along the ring and nothing on the casing takes energy out (Doubt 2; 4.2, answer 3). |
| 7.7, line 329 | "passive damping through flux conservation ... slows the growth of any instability". | Not tested for the magnets; does not hold for the ring's shapes. | Same for the ring's shapes, from Doaré's Equation (18) and my own run. |
| 7.9, line 411 | "a solved problem in the maglev train industry". | Does not hold for this instability. | Same. |
| 10.2, lines 168 to 208 | The cable's wave speed, circuit time and harmonics; active damping "needs no new hardware"; "does not depend on which mode". | Hold for a bare cable at rest; the damping statements do not hold. | Not examined, except: the wave speed of 2,568 m/s is right, and a damper that takes energy out at the casing feeds the cable's slow wave (Part 3). |
| 16 intro, line 3 | "a great deal more freedom, because of the cable's hypersonic excess velocity and the stiffness that comes with it". | Does not hold. | Same. |
| 16.1, line 34; 16.2, line 57 | Distributed mass "is held up by the cable's static tension". | Holds. | Same. It is the balance of 2.1, which gives the book's 683 GN. |
| 16.2, line 55 | "held up by the cable's dynamic stiffness ... about 7,400 GN". | Does not hold. | Same. |
| 16.2, line 55 | "less than a fifth of a millimeter ... effectively unlimited". | Does not hold. | Same: 0.083 mm is the bend across the 124 m, the other way; the cable moves 7.5 m at the load and the ring shifts 9.3 m, and neither is held. |
| 16.2, line 57 | "The hypersonic stiffness resists short-wavelength bending". | Does not hold. | Same. |
| 16.2, lines 59 to 74 | Equation 16.1, about 12,200 kg/m. | Not tested. | Not tested. The balance behind it is the one of 2.1. Added mass lowers T and so lowers T/μU². |
| 16.2, line 76 | "the cable's stiffness absorbs the load". | Holds only under control. | Same. |
| 16.3, line 82 | "During deployment that stiffness does not exist yet." | The reasoning is the other way round; where the edge falls was not worked out. | **Adds.** Worked out in 2.6: T/μU² is 0.80 to 0.81 on every day. There is no crossing during the deployment. |
| 16.3, line 84 | "every axially moving string has a critical speed equal to its own transverse wave speed". | Holds in part. | Same, from Doaré pages 75 and 76: 3.10 times the wave speed with no damping, the wave speed itself with any damping on the casing. |
| 16.3, line 84 | "The magnetic bearing acts as an elastic foundation under the cable". | Does not hold as a fixed foundation. | Same. The casing is a free mass (1.1). |
| 16.3, line 86 | "comfortably in the stable regime ... The hazard is specific to the transit." | Does not hold. | Same. |
| 16.3, lines 90, 92 | "it stays put"; "an outright runaway is unlikely". | Do not hold. | Same. |
| 16.4, lines 96, 111; summary, line 155 | "swallows these loads with millimeter deflections". | Does not hold. | Same. |
| 1, line 186 | "the stiffness and the load capacity that Polyakov's ring lacked". | Load capacity holds; stiffness does not. | Same for this ring. Polyakov's ring was not examined. |
| 11.2, line 156 | "carried by the tension of the cable, without local bending". | Holds only under control. | Not examined. |
| 19, line 11; 0, line 324 | "can carry far more concentrated infrastructure"; "the cable stays stiff through the whole launch". | Holds only under control; not tested. | For the second: the size holds through an eastward launch, K(V) only rises (2.8). The meaning of "stiff" is as in the first row. |

## Part 7. What each cure that survives would add to the book's hardware

Not designed. A cure "survives" here if my own equations show that it removes growth in the case named. Each line says what was shown and what was not.

**A. A bearing that does not hold the gap, with the casing held softly to a place measured from outside and a commanded damper on the cable's motion** (round 28's law). Shown here: on the straight cable it makes wavelengths from 6.3 to 400 km decay. Not shown here: the ring, any delay, a jointed casing, the long shapes. It would add:

- sensing of the casing's place against the Earth or the stars, all around the ring, fine against the 100 mm gap, with its rate;
- sensing of the cable's shape along the ring, to form the rate as the cable sees it;
- a control of the levitation that commands force and does not command gap, with the magnets' own stiffness cancelled;
- gap for the casing to move in while a wave is damped, at least 0.2 m for each meter of cable motion and by round 28's figures more;
- a different rule for the gap protection, which today goes back to holding the gap;
- a decision on what the casing's joints do along the ring (Doubt 2);
- a model of the magnets' push on a tilted cable (Doubt 5).

**B. More tension than μU².** Shown here: with the gap held, it removes the growth that rises with the number of waves, and leaves the slow growth of 9 to 16 minutes at every shape. With a sprung gap it removes nothing (1.3). So it survives only together with something else. It would add:

- angular momentum from outside during the spin-up (thrust on the casing, or lines that carry load while the ring is brought to speed), or a ring built at its final radius;
- a cable sized for the higher tension;
- and it still needs a hold for the slow growth.

**C. A hold from outside the ring for the long shapes** (lines to the ground, or thrust). Not shown here. Round 27's thresholds (8.6 MN/m for the shift, rising as the square of the number of waves) and round 27b's thruster figures were not redone. [NOT CHECKED] What my equations do show is the reason one is needed: the long shapes grow from gravity at any tension (2.3), and no force inside the ring can push the ring as a whole (Doubt 3). It would add:

- lines with a way to change their pull, or thrusters on the casing;
- the same sensing of the casing's place as in A.

**D. The LIMs sliding the casing along the ring** for shapes 1 to 5. Not shown here. [NOT CHECKED] By round 28 it would add a control of LIM thrust that varies around the ring, and the same sensing.

Nothing was found, here or in round 28, that steadies the ring with the book's hardware as it stands.

## What this round leaves out

- A time simulation. Everything is the roots of linear equations.
- Motion out of the plane. On the straight cable the equations are the same for a bend in any direction, so the short shapes would grow out of the plane as well. On the ring, out of the plane, it was not worked out. [SPECULATIVE as to rates]
- The anchor lines, the Earth's flattening and uneven field, the Moon and the Sun.
- Bending stiffness, except in the check of round 28's cut-off and in the check against Doaré.
- The magnets. The bearing is a rigid tie, a spring, or a commanded force.
- A cable that can go slack (Doubt 1).
- The joints' friction and stops (Doubt 2).
- Rounds 27's and 28's results that are marked NOT CHECKED above: the time simulation itself, the holds by lines and thrusters, the LIM hold, the delay limits, the gap swings of round 28's B1, the dead-stretch runs, the 216 rings, and the papers other than Doaré's.

## Sources

Opened and read in this round:

- [Doaré, "Dissipation effect on local and global stability of fluid-conveying pipes", J. Sound Vib. 329 (2010) 72 to 83](https://perso.ensta.fr/~doare/files/doare_jsv2010.pdf). Equations (1), (4), (8) to (18), pages 73 to 76; Section 3.3, pages 76 to 77.

Could not be opened: the HAL record of the same paper (access refused).
