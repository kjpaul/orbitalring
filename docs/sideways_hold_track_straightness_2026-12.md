# The sideways hold of the guide lines and the straightness of the mass driver's track (7 December 2026)

Brief: `Vol_III/Claude_Code_instructions_ch11_sideways_hold_and_track_straightness_2026-12-07.md`.
Tool: `tools/ch11_sideways_hold.py` (about 3.5 minutes). Log: `runs/ch11_sideways_hold/ch11_sideways_hold.txt` and `.json`.
New data file: `data/egm2008_to_degree_360.gfc.gz`.

This is a study. It changes no default, and nothing in `Vol_III` was written. Every number below is from the tool's log unless it is marked otherwise.

The ring is the book's: 700 km, cable with hardware 103,569 kg/m at 8,330.8 m/s westward, casing 12,000 kg/m, 8,847.0 m/s past the casing, tension 683.0 GN.

## Short answers to Paul's three questions

**1. How much of the horizontal part of a guide line's pull is left at 700 km?** 90.1% of the horizontal force at the ground arrives at the ring as a sideways force on the casing. The share is R_E / r = 6,378 / 7,078, and it is the same for every foot distance. The angle is a different matter. The line leans 8.0° at the ground and only 3.1° at the ring, because the pull in the line grows from 976 kN to 2,255 kN on the way up while the sideways force stays nearly the same.

**2. Should the guide lines stand north and south at all, and is a foot 66 km out enough?** For the track, no. With no sideways hold from the lines, the lateral guidance carries at most 1.05 N on each meter, and the track bows 0.004 micrometers over 100 m, one ten-thousandth of the 41 micrometers. With the feet set to the side, the smooth path hardly changes, because the casing is only a tenth of the mass that the uneven gravity pulls on. What the lines add is a local bend of the casing at every branch, and that bend is the largest sideways feature of the whole track. Depending on how stiff the guidance is, it is between 0.15 and 40 times the 41 micrometers. As for the distance: the foot that gives 122.6 kN is 59.8 km from the point under the top, measured along the ground.

**3. Does the 66 km take the sag of the line into account?** Yes, the shape of the hanging line was in it. Two things about it were not said. It is a distance measured at the ring's radius; along the ground it is 59.8 km. And the lean of 5.4° that went with it is the lean of a straight line. The real line leans 8.0° at the ground and 3.1° at the ring. A straight line with the same pull at the ring would need a foot only 38.1 km out.

Four more results that the brief did not ask for by name:

- **The Earth's field to degree 12 was not converged.** To degree 360 the largest sideways force on the casing is 1.05 N/m, not 1.23, and the part that is the same all the way around is 0.22 N/m, not 0.25.
- **The ring's plane is not the equator's plane.** The Earth's field tilts and shifts the path by up to 169 m, fixed in the Earth's frame. The Moon and the Sun tilt the plane by about 170 m more, up to 330 m at the worst, fixed among the stars, so each place on the casing moves north and south by that much once a day. Both are gentle. A tilted great circle is straight for a sled.
- **Paul's built-in bend works for the part that matters.** The whole fixed path cannot be taken out (152 m against a casing 10 m wide), and it does not need to be. The local bends at the branches are 0.014 to 542 mm, by the guidance's stiffness, and those can be taken out. With vertical guide lines there is nothing to take out.
- **The steady path is not stable with a passive guidance.** In the linear form of the same equations, a casing held to the passing cable by a spring, or by a spring and a damper, has sideways waves that grow. This is a linear check and not a simulation. It says that the lateral guidance has to be an active control, which Chapter 7 already calls it, and that its design sets the track's straightness more than any steady load does.

## Part 1: one guide line with its foot set to the side

### The equations

The line lies in the plane of a meridian and turns with the Earth. Let x be the distance from the Earth's axis and z the distance north. The potential of a body that turns with the Earth is

Φ = −GM / r − ω² x² / 2.

Take a piece of the line of length ds, cross-section A and density ρ. The pull T acts along the unit tangent t, and the piece's weight is −ρ A ∇Φ ds. In balance,

d(T t)/ds = ρ A ∇Φ.

The part along the line is dT/ds = ρ A dΦ/ds. A line at one stress σ everywhere has T = σ A, so dT/T = (ρ/σ) dΦ, and

T = T_g exp(ρ (Φ − Φ_foot) / σ)

at every point of the line, whatever path it takes. The part across the line gives the path:

dt/ds = (ρ/σ) (∇Φ − (∇Φ · t) t).

The size of the line has dropped out. The tool integrates this from the foot and finds the angle at the foot for which the line ends at the ring. ρ = 1,700 kg/m³ and σ = 12.5 GPa, from `ring_altitude.py`. T_g = 100 t × 9.76437 m/s² = 976.44 kN.

**Check.** The vertical line comes out at 2,255.33 kN at the ring and 147.55 t, the same as round 23's log.

**The share that arrives.** Without the Earth's turning the weight of every piece points at the Earth's center, so it has no moment about the center. The moment of the line's pull, r T sin(lean), is then the same all the way up. The sideways force T sin(lean) therefore falls as 1/r, and the share at the ring is R_E / r = 0.901104. The tool gets 0.901104 with the turning switched off, and 0.900987 with it on.

### The table

The foot is north of the point under the top. "Pull held" means the pull at the ground stays at 976 kN when the casing moves (the line pays in or out). "Fixed length" means a line of fixed unstretched length with a modulus of 500 GPa.

| Foot, along the ground | The same, at the ring's radius | Lean at the ground | Lean at the ring | A straight line's lean | Sideways on the casing | Horizontal at the ground | Down on the casing | Length | Mass | Stiffness, pull held | Stiffness, fixed length |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 0 km | 0 km | 0° | 0° | 0° | 0 kN | 0 kN | 2,255.3 kN | 700.00 km | 147.55 t | 1.856 N/m | 1.856 N/m |
| 10 km | 11.10 km | 1.34° | 0.52° | 0.82° | 20.6 kN | 22.9 kN | 2,255.2 kN | 700.08 km | 147.56 t | 1.855 N/m | 1.875 N/m |
| 25 km | 27.74 km | 3.35° | 1.31° | 2.05° | 51.4 kN | 57.1 kN | 2,254.7 kN | 700.52 km | 147.64 t | 1.851 N/m | 1.973 N/m |
| 50 km | 55.49 km | 6.70° | 2.61° | 4.08° | 102.6 kN | 113.9 kN | 2,253.0 kN | 702.09 km | 147.93 t | 1.837 N/m | 2.317 N/m |
| 59.83 km | 66.40 km | 8.01° | 3.12° | 4.88° | 122.6 kN | 136.1 kN | 2,252.0 kN | 703.00 km | 148.10 t | 1.829 N/m | 2.509 N/m |
| 66.10 km | 73.35 km | 8.85° | 3.44° | 5.39° | 135.3 kN | 150.2 kN | 2,251.3 kN | 703.66 km | 148.22 t | 1.823 N/m | 2.647 N/m |
| 100 km | 110.97 km | 13.35° | 5.17° | 8.12° | 203.1 kN | 225.4 kN | 2,246.2 kN | 708.35 km | 149.09 t | 1.781 N/m | 3.578 N/m |
| 150 km | 166.46 km | 19.91° | 7.63° | 12.06° | 299.6 kN | 332.5 kN | 2,235.3 kN | 718.67 km | 150.99 t | 1.692 N/m | 5.331 N/m |
| 200 km | 221.95 km | 26.34° | 9.97° | 15.88° | 390.3 kN | 433.2 kN | 2,221.3 kN | 732.94 km | 153.60 t | 1.576 N/m | 7.203 N/m |

The pull at the ring is 2,255.3 kN in every row, because the pull depends only on the height.

### The five items of the brief

1. **Shape, angles, pulls and force:** the table.
2. **Round 24's 66.1 km for 122.6 kN.** It had the sag in it. Round 24 used the rule "sideways force = 1.8558 N/m × the distance between top and foot", and that rule comes from the same moment balance as above, so it is the hanging line and not a straight one. The distance in the rule is measured at the ring's radius. The full calculation here gives 66.40 km at the ring's radius for 122.6 kN, which is 59.83 km along the ground. Chapter 11's "66 km north or south of its top" is therefore 60 km on the ground. The 5.4° was arctan(66.1 / 700), a straight line. A straight line carrying the vertical line's 2,255 kN would give 122.6 kN from a foot 38.1 km out.
3. **The share that arrives:** 90.1%, as derived above. Chapter 11's "13% of its pull at the ground" divided the force at the ring by the pull at the ground. The horizontal force at the ground for 122.6 kN at the ring is 136.1 kN, which is 13.9% of the 976 kN.
4. **Sideways stiffness at the ring with the foot set:** 1.83 N/m with the pull at the ground held, and 2.51 N/m for a line of fixed length, at the 59.8 km foot. The fixed-length line is stiffer when it leans, because moving the casing then stretches it.
5. **The branches.** Eight branches leave the line about 10 km below the ring and reach the casing 100 m apart along the ring. Each carries 15.3 kN sideways and 281.9 kN in all (for 122.6 kN). The outer branches lean 2.0° along the ring, and those leans cancel in pairs. The sideways force is the same as for one line. Whether it twists the casing depends on where the branches are fastened: the twisting moment is 122.6 kN times the height of the fastenings above or below the casing's twist center, so 122.6 kN m for each meter of that height. The repository has no figure for that height, so the twist is not computed. The bend is computed in Part 2.

## Part 2: the sideways path of the ring at speed

### 2.1 The sideways gravity on the equator at 700 km

EGM2008 from ICGEM, cut at degree 360 and kept in `data/egm2008_to_degree_360.gfc.gz`. Its first lines are the same as the degree 12 file of round 24. Force on each meter of casing; north is positive.

| To degree | Mean around the ring | Largest north | Largest south | Rms of the part that changes | Largest on cable and casing |
|---|---|---|---|---|---|
| 12 | −0.245 N/m | +0.575 N/m at 346.7° E | −1.226 N/m at 296.8° E | 0.475 N/m | 11.81 N/m |
| 36 | −0.219 N/m | +0.538 N/m at 336.2° E | −1.062 N/m at 294.5° E | 0.435 N/m | 10.22 N/m |
| 120 | −0.220 N/m | +0.533 N/m at 336.2° E | −1.054 N/m at 294.2° E | 0.435 N/m | 10.15 N/m |
| 360 | −0.220 N/m | +0.533 N/m at 336.2° E | −1.054 N/m at 294.2° E | 0.435 N/m | 10.15 N/m |

- The degree 12 row repeats round 24.
- The terms between degree 12 and degree 36 are worth 0.09 N/m rms, and they bring the largest force down from 1.23 to 1.06 N/m. Above degree 36 almost nothing is left. A term of degree n is weaker at this height by 0.9011ⁿ: 0.024 at degree 36, 4 × 10⁻⁶ at degree 120, 5 × 10⁻¹⁷ at degree 360.
- **The book prints the degree 12 figures** (1.23 N, 0.25 N, 83 times the tide, 13 millionths of the weight, 123 kN). The converged figures are 1.05 N, 0.22 N, 71 times the tide, 11 millionths and 105 kN.

Around the ring, to degree 360 (N/m, north positive):

| Longitude east | 0° | 30° | 60° | 90° | 120° | 150° | 180° | 210° | 240° | 270° | 300° | 330° |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| On the casing | +0.347 | +0.157 | −0.577 | −0.194 | +0.378 | −0.705 | −0.593 | −0.154 | −0.757 | +0.092 | −0.983 | +0.423 |
| On cable and casing | +3.34 | +1.51 | −5.55 | −1.87 | +3.64 | −6.79 | −5.71 | −1.48 | −7.29 | +0.88 | −9.47 | +4.07 |

### 2.2 The equation of the steady path

Let z be the distance north of the equator's plane and x the distance along the ring. The motion along z is the same in the Earth's frame as among the stars, because the Earth turns about the z axis.

**The cable.** A piece of cable of mass m for each meter moves along the ring at v = 8,847 m/s past a pattern of load that stands still in the Earth's frame. If the path z_c(x) does not change in time, the piece's acceleration along z is v² z_c″. The forces on it for each meter are:

- the tension's sideways part, T z_c″;
- gravity's pull back toward the equator's plane, −m ν² z_c, with ν² = (GM/r³)(1 + 4.5 J2 (R_E/r)²) = 1.1285 × 10⁻⁶ /s²;
- the uneven gravity, m g_N(x);
- the bearing. It pushes the casing up along the local vertical with the casing's weight W = 95.1 kN/m, so it pushes the cable down along the same line. When the pair is z north of the plane, that line has a part along z, and the cable gets −(W/r) z_s;
- the sideways force of the guidance, −q.

So m v² z_c″ = T z_c″ − m ν² z_c − (W/r) z_s − q + m g_N.

**The casing.** It stands still, so its forces add to nothing: 0 = M g_N − M ν² z_s + (W/r) z_s + q − k_l z_s + the lines' set pulls. Here k_l is the lines' own small stiffness for each meter of ring.

**Rigid guidance** means z_s = z_c = z. Adding the two equations removes q and the bearing term:

(m v² − T) z″ + ((m + M) ν² + k_l) z = (m + M) g_N + the lines' set pulls.

For a load with j waves around the ring, z_j = (m + M) g_j / D_j with D_j = (m + M) ν² + k_l − (m v² − T) j² / r².

**How this relates to the book's 7,400 GN.** m v² = 8,106.2 GN and T = 683.0 GN, so m v² − T = 7,423.3 GN. That is the effective tension of Section 3.2. The equation shows what it is: the cable's momentum flux past the casing, less its tension. It enters with the sign opposite to a tension. A string at rest bows toward the load. The moving cable is turned by the load as a stream of mass is, and its path lies on the other side. The size of the curvature is the load divided by 7,423 GN, eleven times less than for the cable at rest, as the book says. Round 24's bow formula used T = 683 GN and overstated the bow by that factor of eleven.

**One number that follows.** sqrt((m v² − T)/(m + M)) = 8,014.5 m/s. A body moving along the track at that speed over the casing would follow the same path at short wavelengths with no sideways force at all.

The path by the number of waves around the ring, rigid guidance:

| Waves | Load on the casing | On cable and casing | D_j / ((m + M) ν²) | Path, amplitude | A string at rest would give |
|---|---|---|---|---|---|
| 0 | 0.220 N/m | 2.122 N/m | +1.000 | +16.3 m | no hold |
| 1 | 0.276 N/m | 2.657 N/m | −0.136 | −149.8 m | 194.9 m |
| 2 | 0.168 N/m | 1.618 N/m | −3.54 | −3.50 m | 29.7 m |
| 3 | 0.334 N/m | 3.213 N/m | −9.22 | −2.67 m | 26.2 m |
| 4 | 0.146 N/m | 1.409 N/m | −17.2 | −0.63 m | 6.46 m |
| 5 | 0.314 N/m | 3.023 N/m | −27.4 | −0.85 m | 8.87 m |
| 6 | 0.155 N/m | 1.495 N/m | −39.9 | −0.29 m | 3.05 m |
| 8 | 0.088 N/m | 0.846 N/m | −71.7 | −0.09 m | 0.97 m |
| 12 | 0.041 N/m | 0.394 N/m | −162.6 | −0.02 m | 0.20 m |

- **No waves.** The part of the load that is the same all around shifts the ring 16.3 m toward the south, where gravity's pull back to the equator balances it.
- **One wave.** This is a tilt of the ring's plane, fixed to the Earth. It is large because D_1 is small: the ring's plane would turn slowly by itself (7.0° a day under J2), and a load that goes around once a day with the Earth pushes it not far from that.
- **Two waves and more.** A few meters and less.

### 2.3 The guidance as rigid and as a spring, with no sideways hold from the lines

The guidance is taken as a spring of k_b newtons for each meter of offset between cable and casing, for each meter of ring. The book and the repository have no figure for it, so it is swept over five decades.

| Guidance | Casing farthest north | Farthest south | From its mean plane | Cable to casing | Largest load on the guidance | Largest curvature | Bow over 100 m | Of 41 µm |
|---|---|---|---|---|---|---|---|---|
| Rigid | +131.2 m | −168.6 m | 152.3 m | 0 | 1.054 N/m | 3.33 × 10⁻¹² /m | 0.0042 µm | 1.0 × 10⁻⁴ |
| 100 N/m per m | +131.2 m | −168.6 m | 152.3 m | 10.5 mm | 1.053 N/m | 3.33 × 10⁻¹² /m | 0.0042 µm | 1.0 × 10⁻⁴ |
| 1,000 | +131.2 m | −168.6 m | 152.3 m | 1.05 mm | 1.053 N/m | 3.33 × 10⁻¹² /m | 0.0042 µm | 1.0 × 10⁻⁴ |
| 10,000 and stiffer | +131.2 m | −168.6 m | 152.3 m | 0.105 mm and less | 1.053 N/m | 3.33 × 10⁻¹² /m | 0.0042 µm | 1.0 × 10⁻⁴ |

The spring changes nothing but the offset between cable and casing, which is the load divided by the spring. The guidance carries the casing's own share of the uneven gravity, at most 1.05 N/m, and the path is set by the cable.

The casing's path (m north of the equator's plane), rigid guidance:

| Longitude east | 0° | 30° | 60° | 90° | 120° | 150° | 180° | 210° | 240° | 270° | 300° | 330° |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Path | −157.4 | −166.8 | −134.0 | −77.1 | −6.8 | +68.0 | +118.1 | +131.0 | +108.2 | +50.2 | −24.0 | −104.6 |

### 2.4 Guide lines with their feet set

Each line's foot is set so that the line takes the casing's steady sideways load on its own stretch of ring. The pull goes into the casing at eight branches 100 m apart. The casing is a beam on the guidance's spring. Its bending stiffness is 8.82 × 10¹² N m², from the repository's own model of the casing as a truss (`sled_passage_simulation.truss`, 10 m deep, a tenth of the mass in the chords, CNT). That model is for the vertical direction. Using it sideways is an assumption.

| Spacing | Lines | Largest sideways pull of a line | Rms | Each branch at most |
|---|---|---|---|---|
| 50 km | 889 | 52.7 kN | 24.4 kN | 6.6 kN |
| 100 km | 445 | 105.3 kN | 48.7 kN | 13.2 kN |
| 200 km | 222 | 210.6 kN | 97.7 kN | 26.3 kN |

All the lines together take 9.8 MN, the casing's whole steady load.

With the lines, the casing's path is +117.6 m to −151.1 m, 136.5 m from its mean plane, for every spacing and every spring. Without them it was 152.3 m. The lines take the casing's tenth of the load off the cable and no more.

Lines every 100 km:

| Guidance, N/m per m | The pull spreads over | Cable to casing | Largest load on the guidance | Largest curvature | Bow over 100 m | Of 41 µm | Speed at which the worst place gives 3 g |
|---|---|---|---|---|---|---|---|
| 100 | 771 m | 626 mm | 63 N/m | 1.31 × 10⁻⁶ /m | 1,635 µm | 40 | 5 km/s |
| 1,000 | 433 m | 99 mm | 99 N/m | 4.52 × 10⁻⁷ /m | 555 µm | 14 | 8 km/s |
| 10,000 | 244 m | 13 mm | 133 N/m | 9.77 × 10⁻⁸ /m | 112 µm | 2.7 | 17 km/s |
| 100,000 | 137 m | 1.4 mm | 137 N/m | 3.35 × 10⁻⁸ /m | 32 µm | 0.77 | 30 km/s |
| 1,000,000 | 77 m | 0.14 mm | 140 N/m | 1.95 × 10⁻⁸ /m | 13 µm | 0.33 | 39 km/s |
| 10,000,000 | 43 m | 0.015 mm | 154 N/m | 1.30 × 10⁻⁸ /m | 6.3 µm | 0.15 | 48 km/s |

The largest curvature, by spacing and spring:

| Guidance, N/m per m | Every 50 km | Every 100 km | Every 200 km | No sideways hold |
|---|---|---|---|---|
| 1,000 | 2.26 × 10⁻⁷ /m (278 µm) | 4.52 × 10⁻⁷ /m (555 µm) | 9.04 × 10⁻⁷ /m (1,110 µm) | 3.33 × 10⁻¹² /m (0.004 µm) |
| 100,000 | 1.68 × 10⁻⁸ /m (16 µm) | 3.35 × 10⁻⁸ /m (32 µm) | 6.70 × 10⁻⁸ /m (63 µm) | the same |
| 10,000,000 | 6.50 × 10⁻⁹ /m (3.1 µm) | 1.30 × 10⁻⁸ /m (6.3 µm) | 2.59 × 10⁻⁸ /m (12.6 µm) | the same |

The largest load on the guidance, by spacing, at 100,000 N/m per m: 68 N/m at 50 km, 137 N/m at 100 km, 275 N/m at 200 km, and 1.05 N/m with no sideways hold.

The casing's stiffness, lines every 100 km:

| Casing stiffness | Guidance 1,000 | Guidance 100,000 | Guidance 10,000,000 |
|---|---|---|---|
| 0.1 times | 9.77 × 10⁻⁷ /m (1,116 µm) | 1.95 × 10⁻⁷ /m (135 µm) | 8.24 × 10⁻⁸ /m (25 µm) |
| 1 time | 4.52 × 10⁻⁷ /m (555 µm) | 3.35 × 10⁻⁸ /m (32 µm) | 1.30 × 10⁻⁸ /m (6.3 µm) |
| 10 times | 1.31 × 10⁻⁷ /m (164 µm) | 9.76 × 10⁻⁹ /m (11 µm) | 1.94 × 10⁻⁹ /m (1.3 µm) |

What the tables say:

- **The lines do not relieve the guidance.** A branch's pull goes into the casing at one place. The casing can carry it along its own length only as far as its stiffness reaches, 43 to 771 m here. Within that reach the pull goes through the guidance into the cable. So the guidance's largest load rises from 1 N/m to between 63 and 154 N/m near every line. Away from the lines it still carries the casing's 1 N/m as before, because the next line is 50 to 200 km away.
- **The local bend is the largest feature of the track.** It is between 1,500 and 400,000 times the bow of the smooth path.
- **Closer lines help in proportion.** Half the spacing gives half the pull and half the bend.
- **With rigid guidance** each branch's pull goes straight into the cable and turns its path by pull / (m v² − T): 1.8 × 10⁻⁹ rad at a branch, 1.4 × 10⁻⁸ rad for a whole line. A sled at 30 km/s is turned by 0.4 mm/s there.
- **A rule for one branch.** A point force P on a beam on a spring bed spreads over 1/β with β = (k_b / 4 EI)^(1/4). The bed's largest load is P β / 2 and the beam's largest curvature is P / (4 EI β). The tables agree with it when the eight branches overlap.

**For comparison only, not computed here:** each branch also pulls down with 282 kN, 21 times its sideways 13 kN. The same beam on the same kind of spring would bend 21 times more in the vertical plane. The vertical bearing is not the lateral guidance, and the vertical case belongs to `sled_passage_simulation.py` and the station loads of Chapter 3.

## Part 3: what the track sees

### The sideways force on a sled

The sled's acceleration along z as it follows the track at the speed v over the casing is v² z_s″. Gravity pulls it back toward the plane with −ν² z_s and sideways with g_N, the same uneven gravity that the track feels. The track also holds the sled down along the local vertical, with (V²/r − g_r) for each kg, where V = v + 516 m/s is the sled's speed among the stars. Off the equator's plane that hold-down force has a part along z. Taking the part of the track's force that is across the track gives, for each kg of sled,

a = v² z_s″ + V² z_s / r² + (ν² − g_r / r) z_s − g_N.

The first two terms are the track's curvature measured against a great circle. A shifted or tilted circle does not count as a bend. The last term is the sled's own share of the uneven gravity, and it is there even on a perfect track.

At short wavelengths with rigid guidance, z_s″ = (m + M) g_N / (m v² − T), so the track pushes each kg with (v² (m + M)/(m v² − T) − 1) g_N. That factor is 13.0 at 30 km/s, 3.1 at 16.3 km/s, and zero at 8.0 km/s.

Section 2.3's 41 micrometers over 100 m is a curvature of 3.28 × 10⁻⁸ /m, which is 3 g at 30 km/s. **The repository has no rating for the sled's sideways bearing.** The 3 g is Section 2.3's own figure and is used here as the limit. The sled is 10 km long (`lsm_config.L_SLED`) and the design launch is 10,250 t, so 1,025 kg on each meter. The whole-sled force is the average over its 10 km, with the mass taken as even along it.

| Case | Curvature | Bow over 100 m | At 30 km/s, each kg | Each meter of sled | Whole sled, 10,250 t | At 16.3 km/s, each kg | Whole sled | Speed for 3 g at the worst place |
|---|---|---|---|---|---|---|---|---|
| No sideways hold from the lines | 3.33 × 10⁻¹² /m | 0.0042 µm | 0.00117 m/s² | 1.2 N/m | 12.0 kN | 0.00032 m/s² | 3.2 kN | 2,970 km/s |
| Lines every 100 km, guidance 1,000 | 4.52 × 10⁻⁷ /m | 555 µm | 407 m/s² | 417 kN/m | 128 MN | 120 m/s² | 37.9 MN | 8 km/s |
| Lines every 100 km, guidance 100,000 | 3.35 × 10⁻⁸ /m | 32 µm | 30.2 m/s² | 30.9 kN/m | 4.69 MN | 8.9 m/s² | 1.38 MN | 30 km/s |
| Lines every 100 km, guidance 10,000,000 | 1.30 × 10⁻⁸ /m | 6.3 µm | 11.7 m/s² | 12.0 kN/m | 0.21 MN | 3.4 m/s² | 0.06 MN | 48 km/s |
| Lines every 50 km, guidance 100,000 | 1.68 × 10⁻⁸ /m | 16 µm | 15.1 m/s² | 15.5 kN/m | 2.35 MN | 4.5 m/s² | 0.69 MN | 42 km/s |
| Lines every 200 km, guidance 100,000 | 6.70 × 10⁻⁸ /m | 63 µm | 60.3 m/s² | 61.8 kN/m | 9.37 MN | 17.8 m/s² | 2.77 MN | 21 km/s |

- **With no sideways hold from the lines, the uneven gravity sets no limit on the speed.** At 30 km/s the sled is pushed sideways with one ten-thousandth of a g. The whole 10,250 t feels 12 kN.
- **With the feet set to the side, the branch bends can set the limit.** Whether they do depends on two numbers that the book does not have: the guidance's stiffness and the casing's sideways bending stiffness.
- The "each meter of sled" column is the local force where the sled crosses a branch. The whole-sled column is much less in proportion, because a bend at a branch is a few hundred meters long and the sled is 10 km.

### The tide

A body on a circle inclined i to the equator, at the angle u from its node, pulls a point of the ring at the angle θ from the same node along z with

a_z = (3 GM_b r / 2 d³) sin i [cos i sin θ + ((1 + cos i)/2) sin(2u − θ) − ((1 − cos i)/2) sin(2u + θ)].

This follows from the tidal acceleration (GM_b/d³)(3 (r · s) s − r), with s the unit vector to the body. The first part stands still among the stars. The second goes around the ring eastward at twice the body's rate, and the small third part goes westward. Each has one wave around the ring, so each is a tilt of the ring's plane. At the body's greatest declination the three add to round 24's 1.5 (GM_b/d³) r sin 2δ.

For a load exp(i(θ − s t)), with the cable going west at Ω_c = v_c / r and the casing east at ω_E, rigid guidance, and the ring in radial balance (T/r² = m Ω_c² + M ω_E² − (m + M) g_r / r), the same z equations give z = (m + M) a / D(s) with

D(s) = −(m + M) s² − 2 s (m Ω_c − M ω_E) + (m + M)(GM/r³) 3 J2 (R_E/r)² + k_l.

**Check.** With no load and no lines, D = 0 at s = 7.002° a day eastward. That is the ring's own J2 rate. The formula in `j2_simulation.py` gives 7.007° a day.

| Body and part | On cable and casing | The plane tilts by, guide lines' stiffness in | With the reaction pairs' stiffness too (round 24's estimate) | The guidance's load on the casing | Sled at 30 km/s, each kg |
|---|---|---|---|---|---|
| Moon at its mean distance, standing part | 0.0445 N/m | 123.3 m | 108.5 m | 0.0021 N/m | 2.0 × 10⁻⁸ m/s² |
| Moon, eastward part | 0.0476 N/m | 51.1 m | 53.9 m | 0.0082 N/m | 2.9 × 10⁻⁶ m/s² |
| Moon at perigee, standing part | 0.0528 N/m | 146.1 m | 128.5 m | 0.0024 N/m | 2.3 × 10⁻⁸ m/s² |
| Moon at perigee, eastward part | 0.0564 N/m | 60.5 m | 63.9 m | 0.0097 N/m | 3.4 × 10⁻⁶ m/s² |
| Sun, standing part | 0.0178 N/m | 49.2 m | 43.2 m | 0.0008 N/m | 7.9 × 10⁻⁹ m/s² |
| Sun, eastward part | 0.0186 N/m | 70.1 m | 59.0 m | 0.0019 N/m | 2.9 × 10⁻⁷ m/s² |

The westward parts are under 2.3 m each. The Moon's rows are for its greatest inclination to the equator, 28.6°.

- **The standing parts add to about 172 m** (Moon at its mean distance and the Sun). The ring's plane is tilted by that much toward the planes of the Moon and the Sun, and the tilt stands still among the stars. The Earth turns under it, so each place on the casing moves north and south by that much once a day.
- **At the worst, with every part in step, the tilt is 330 m**, 4.7 × 10⁻⁵ rad. A guide line 700 km long then leans 0.03° more or less through the day, and its sideways pull changes by 1.83 N/m × 330 m = 0.6 kN. [This last figure is the table's stiffness times the tilt, not a run.]
- **The guidance's load on the casing from the tide is 0.015 N/m at the worst**, the same as round 24's figure.
- **The sled feels almost nothing from it**: 3.9 × 10⁻⁶ m/s² at 30 km/s, 40 N on the whole 10,250 t. The sled feels the same tide as the track, and a tilted great circle is straight.
- A fixed foot cannot take the tide, as Chapter 11 says, and nothing needs to.

## Part 4: building the fixed bend into the track

### 1. Fixed and changing

| Part of the casing's path | Size | Fixed in the Earth's frame? |
|---|---|---|
| Shift to the south from the load that is the same all around | 16.3 m | Yes |
| Tilt of the plane from the Earth's field (one wave) | 149.8 m | Yes |
| Two waves and more from the Earth's field | 6.2 m at most | Yes |
| Local bends at the branches of lines whose feet are set | 0.014 to 542 mm, by the guidance's stiffness | Yes, fixed on the casing |
| Tilt of the plane from the Moon and the Sun | 172 m standing, 330 m at the worst | No. Once a day at each place, and it changes over the month and the year |
| The change of a line's sideways pull with that tilt | 0.6 kN of 105 kN | No |
| The casing's swing along the ring under launches (about 1 to 2.4 km, round 24) | Not computed. The Earth's field changes over thousands of kilometers, so a shift of 2 km changes the load little | No |
| The sled's own push on the track, heat, and the guidance's control errors | Not computed | No |

### 2. The offset that would straighten the fixed part

Taking out the whole fixed path would need the track to move up to 168.6 m across a casing that is about 10 m wide (`lim_config.CASING_WIDTH` is 10.0; the book has 9 to 11 m). That cannot be done, and it does not need to be. The shift and the tilt are a circle and a great circle, and neither bends the track.

| Waves left in the track | Offset that takes out the rest | Curvature of what is left in | Sled at 30 km/s on what is left in, each kg |
|---|---|---|---|
| None (track on the equator's plane) | 152.3 m | 0 | 0.00035 m/s² |
| 1 | 6.2 m | 2.99 × 10⁻¹² /m | 0.00042 m/s² |
| 2 | 3.7 m | 3.15 × 10⁻¹² /m | 0.00051 m/s² |
| 4 | 1.2 m | 3.67 × 10⁻¹² /m | 0.00101 m/s² |
| 12 | 0.017 m | 3.33 × 10⁻¹² /m | 0.00118 m/s² |
| All | 0 | 3.33 × 10⁻¹² /m | 0.00117 m/s² |

Even the best case saves only 0.0008 m/s² on a force that is already one ten-thousandth of a g. There is nothing to gain from an offset against the smooth path.

The local bends at the branches are the part worth taking out. Lines every 100 km:

| Guidance, N/m per m | Largest local offset | Largest slope of the offset | Sideways part of the 83.3 MN thrust | Roll moment at 30 km/s, whole sled |
|---|---|---|---|---|
| 100 | 542 mm | 5.3 × 10⁻⁴ | 43.9 kN | 687 MN m |
| 1,000 | 91 mm | 1.4 × 10⁻⁴ | 11.8 kN | 115 MN m |
| 10,000 | 12 mm | 3.1 × 10⁻⁵ | 2.6 kN | 15.7 MN m |
| 100,000 | 1.3 mm | 7.3 × 10⁻⁶ | 0.6 kN | 1.6 MN m |
| 1,000,000 | 0.12 mm | 3.2 × 10⁻⁶ | 0.3 kN | 0.15 MN m |
| 10,000,000 | 0.014 mm | 2.5 × 10⁻⁶ | 0.2 kN | 0.018 MN m |

### 3. The force that the offset track puts on the casing

Two things act when the track sits off the casing's center.

- **Thrust.** The motor's 83.3 MN acts along the track. Where the offset track runs at a slope to the casing's axis, the thrust has a sideways part on the casing of 83.3 MN times the slope. That is the fourth column, 0.2 to 44 kN.
- **Roll.** The track holds the sled down with 123.6 m/s² at 30 km/s (12.6 g), which is 1.27 × 10⁹ N on 10,250 t. Off center by e, that is a roll moment of 1.27 × 10⁹ N × e. The last column takes the whole sled's hold-down force at the largest offset, which overstates it, because only a few hundred meters of the 10 km sled are over a bend at one time.

Both are small beside the loads that the casing already carries from a launch.

### 4. What is left with the fixed part taken out

With every fixed part taken out, the track is the equator's plane, and two things are left.

| What is left | Bow over 100 m | Sled at 30 km/s | Speed limit from it |
|---|---|---|---|
| The sled's own share of the uneven gravity | none, the track is straight | 8.8 × 10⁻⁵ m/s² at most, 0.09 N on each meter of sled, 0.9 kN on the whole sled | none |
| The tide's tilt of the plane | 0 against a great circle | 3.9 × 10⁻⁶ m/s², 40 N on the whole sled | none |

Neither sets a limit on the speed. What would set it is not in this table: how well the active guidance holds the casing to the cable, and how straight the track is built. Neither is computed.

## Is the steady path stable?

[A linear check of the same equations. It is not a simulation in time, it has no control law in it, and it has not been compared with the literature. Unverified.]

The brief asked for the steady path. A steady path is only useful if it is stable, so the tool also puts a small wave exp(i(kx − ωt)) on the casing and the cable.

**Rigid guidance.** The casing (mass M, stiffness EI, standing still) and the cable (mass m, passing at v, tension T) move together:

(m + M) ω² − 2 m v k ω + (m v² − T) k² − EI k⁴ − (m + M) ν² = 0.

This is the equation of a pipe that carries a moving fluid, with a tension added. Its roots are real, so that the wave neither grows nor dies, only if

(m + M)(T k² + EI k⁴ + (m + M) ν²) ≥ m M v² k².

For long waves that needs T ≥ m M v² / (m + M). Here m M v² / (m + M) = 841.7 GN and T = 683.0 GN. So waves with more than 6.4 wavelengths around the ring grow. The casing's bending stiffness stops the growth only below a wavelength of 47 m. The fastest growth is 79 /s, at a wavelength of about 66 m.

**A spring, with and without a damper** between casing and cable:

| Guidance, N/m per m | The casing's own period on the spring | No damper: fastest growth | Damper at 10% of critical | Damper at 100% of critical |
|---|---|---|---|---|
| 100 | 68.8 s | 0.021 /s at 440 km | 0.019 /s | 0.026 /s |
| 1,000 | 21.8 s | 0.067 /s at 140 km | 0.061 /s | 0.082 /s |
| 10,000 | 6.9 s | 0.21 /s at 44 km | 0.19 /s | 0.26 /s |
| 100,000 | 2.2 s | 0.67 /s at 14 km | 0.61 /s | 0.82 /s |
| 1,000,000 | 0.69 s | 2.1 /s at 4.4 km | 1.9 /s | 2.6 /s |
| 10,000,000 | 0.22 s | 6.7 /s at 1.4 km | 6.1 /s | 8.2 /s |

- The wave that grows is the one whose speed along the cable, as seen from the casing, matches the casing's own swing on the spring. The cable passes the casing at 3.4 times the speed of its own sideways waves, and the casing takes energy from the cable's motion.
- A damper between casing and cable does not cure it. A strong one makes the short waves grow.
- The cable's own bending stiffness is left out of this check. It would act on wavelengths of tens of meters.
- The same form of equation holds in the vertical direction, with the levitation bearing as the spring. That was not examined here.

What this means for the book: the lateral guidance cannot be a passive centering force. It has to be an active control, which Section 7.5 already says. The quality of that control, and not the steady sideways load, is what will set the straightness of the track. This check should be confirmed by a simulation in time, and against the literature on loads that move faster than the waves of their support, before the book says anything about it.

## Assumptions

| Assumption | Value | How the result moves |
|---|---|---|
| The pull of the guide line at its foot stays at 976 kN when the foot is set to the side | 976.44 kN | The sideways force for a given foot scales with it |
| The ground is a sphere of the equatorial radius | 6,378,137 m | Not examined; the foot is within 2° of the equator |
| The casing's sideways bending stiffness is the truss model's vertical figure | 8.82 × 10¹² N m² | Table in Part 2.4: the curvature at a branch goes as EI to the power −3/4 |
| The guidance is a spring, the same all along the ring | swept, 100 to 10,000,000 N/m per m | Tables in Parts 2 to 4: the curvature at a branch goes as k_b to the power −1/4 |
| The casing has no tension along its own length | 0 | A tension would spread a branch's pull further |
| The bearing pushes the casing along the local vertical | | Any other choice changes the load by W × (offset) / r, about 10⁻⁴ N/m for a 1 cm offset |
| A branch's pull enters the casing at one point, at the nearest grid point | 6.1 m grid, branches 97.6 m apart | A fastening spread over some meters would lower the peak a little |
| Each line takes the casing's load on its own stretch, and none of the cable's | | The cable's share is 8.6 times the casing's, more than a line could pull |
| Number of lines | 889, 445, 222 | The ring is not a whole number of 50, 100 or 200 km |
| The sled's mass is even along its 10 km, and it launches eastward | 1,025 kg/m | Only the whole-sled column |
| The cable's own bending stiffness is left out | | It matters near a wavelength of 26 m, where the guidance passes almost no load |
| The lines' own sideways stiffness | 1.856 N/m for each guide line; the reaction pairs' 2,198 N/m is round 24's estimate | Only the tide's tilt changes, by 12% |
| The Moon and the Sun move on circles; the worst case adds every part in step | Moon at 28.6° and at perigee | The worst case is an upper bound |

## What could not be computed

- **The lateral guidance's stiffness, damping and force.** The book has no figure (Section 7.5), so the stiffness was swept. Every result at a branch depends on it.
- **The sled's sideways bearing.** The repository has no rating for it. Section 2.3's 3 g was used as the limit.
- **The twist of the casing from the lines' sideways pull.** It needs the height of the fastenings from the casing's twist center, which is not in the repository.
- **The path in time.** Everything in Parts 2 to 4 is a steady state. The stability check is linear. No launch, no control law and no start-up were simulated.
- **The change of the path under launches.** The casing's swing along the ring and the sled's own sideways push on the track were not computed.
- **Heat.** A casing warmer on its sunlit side bends. Not computed.
- **The vertical direction.** The 282 kN that each branch pulls down with is outside this brief.
- **The ground.** Whether a foot 60 km north or south of the equator can be built at each longitude (much of the equator is ocean) was not looked at.

## Numbers in the book that this report touches

Nothing in the book was changed. These are for Paul and the book session.

| Where | The book prints | This report |
|---|---|---|
| Section 11.1, Section 7.5 | up to 1.23 N on each meter of casing, to degree 12 | 1.05 N to degree 360 (1.23 is right for degree 12) |
| Section 11.1 | 0.25 N toward the south all the way around | 0.22 N |
| Section 11.1 | 83 times the tide; 13 millionths of the casing's weight | 71 times; 11 millionths |
| Section 11.1 | the line takes 123 kN sideways | 105 kN to degree 360 |
| Section 11.1 | 13% of its pull at the ground | 13.9% for 122.6 kN; 12.0% for 105 kN [105.3 / 0.901 / 976.4, by hand] |
| Section 11.1 | its foot 66 km north or south of its top | 59.8 km along the ground for 122.6 kN; about 51 km for 105 kN [read between two rows of the table] |
| Section 11.1 | a lean of 5.4° | 8.0° at the ground and 3.1° at the ring for 122.6 kN |
| Section 11.1 | a guide line holds the casing's sideways load by where its foot is put | It can, but the pull bends the track at every branch and loads the guidance more, not less |
| Section 2.3 | the only out-of-plane forces are the tides, and they produce deflections many orders smaller than the tolerance | The Earth's field is 71 times larger than the tide. The path leaves the equator's plane by up to 169 m, and the tide tilts it by up to 330 m more. The bow over 100 m is still one ten-thousandth of the tolerance, so the conclusion stands and the wording does not |
| Section 3.2 | effective tension about 7,400 GN | 7,423 GN; confirmed, with the note that it acts with the sign opposite to a tension |
