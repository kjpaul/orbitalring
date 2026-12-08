# Round 28: what steadies the ring's shapes (December 2026)

Brief: `Vol_III/Claude_Code_instructions_round28_what_steadies_the_ring_2026-12-08.md`.
Tool: `tools/round28_what_steadies.py` (about 1 minute). Logs: `runs/round28_logs/round28_what_steadies.txt` and `.json`.
No default was changed. No earlier tool or log was edited. Nothing was written into `Vol_III`. The book is not changed by this report.

Every number below is marked **[SIM]** (the time simulation), **[LIN]** (a formula for small motions, one shape at a time), **[FLAT]** (the same on a straight stretch, with no curve and no gravity) or **[ASSUMED]**.

## The short answers

1. **Bending steadies only the shortest shapes.** With the casing's 8.82e12 N m² and the cable's 1.244e14 N m², and a bearing that holds the gap rigidly, nothing shorter than 182 m grows and everything longer does [FLAT, LIN]. The fastest growth is at 257 m, with an e-fold time of 49 ms.
2. **The bearing's own stiffness sets the cut-off before bending does.** A bearing with give lets the cable's short waves run under the casing without taking it along. At 1e7 N/m² the cut-off is 936 m. At 1e5 it is 9.4 km. The long shapes are not touched by either.
3. **Damping does not help, and damping fixed to the casing harms.** A damper in the bearing makes every short shape that was steady grow. It is round 27's finding for the lines over again.
4. **The bearing cannot steady the ring while it holds the gap.** The growth of the short shapes is made by the casing's mass being tied to the cable across the gap. A law that steadies a shape has to let the gap swing by 1.6 to 1.9 times the amplitude it is correcting, and by 9 to 70 m for each meter of the five longest shapes. The gap is 100 mm.
5. **A law was found that stops the growth from 100 waves down, on paper.** It holds the casing softly to its place against the Earth, not to the cable, and damps the cable's waves with a damper that rides with the cable. It uses under 0.2 % of the casing's weight. It does not hold the gap, it needs the casing's place measured to millimeters all around the ring, it needs the magnets' own stiffness cancelled to about one part in a million at long wavelengths, and it stands a delay of only 10 ms. It is not a design.
6. **Shapes 1 to 5 are out of the bearing's reach altogether.** The LIMs can hold them by sliding the casing along the ring: 0.7 N/m for each meter of shift, of the 4.92 N/m they have [LIN].
7. **No ring sized by the book's quadratic passes the short-shape test.** With the October 2026 quadratic every ring sits exactly on the edge (margin 1.000000, an identity). With the build orbit below the design radius the margin is 0.48 to 0.89 over 216 rings, and 0.811 at the design point.
8. **The 9,529 against 10,665 kg/m** is the tension: held at 683 GN in the first, recomputed from the cable's balance in the second. Neither is a ring that the book's sizing would give.
9. **The literature has this instability.** It is the one known for a pipe carrying fast fluid, and Lofstrom wrote the same two equations for the launch loop in 1985 and reached the same conclusion: local control of the gap is not enough.
10. **The book's "hypersonic stiffness" does not hold in this model.** The 7,400 GN is the right number with the wrong sign. It is the measure of how far the ring is past the speed at which a riding mass is steady.

The plain summary: this round looked for what steadies the ring's shapes and did not find it within the book's hardware. What it found is why they grow, which parts of the cure are possible, and what each would cost.

## The models

**LIN** and **SIM** are round 27's, loaded from `tools/round27_ring_in_plane.py` without running its tables. This round adds:

- Bending of the cable and of the casing, as a ring-beam that can also stretch. The turn of a cross-section is (u' − w)/a and the change of curvature is its rate along the ring. Shear is left out.
- A damper across the gap, and damping inside each body's bending.
- A controlled force across the gap (the bearing) and along the ring (the LIMs), with a delay.
- **FLAT**: the straight string the book session used, with the bearing's spring and bending added. A second form of it works in space, on a strip of 385 points, so that the law can differ from place to place.
- SIM with bending and with a commanded force across the gap. Round 27's `Sim` class is extended in this round's tool, not changed.

### The checks

| Check | Result |
|---|---|
| LIN with no bending, against round 27 | Shift e-fold 943.4 s. Shapes 1 to 8: 15.7, 11.2, 9.9, 9.2, 8.7, 8.3, 7.9, 7.5 min. The same. |
| The short-shape test | 7.893e16 against 9.727e16. The same as round 27. |
| LIN against FLAT, with bending, six cases from 4,000 to 200,000 waves | Agree to four digits (for example 19.03 and 19.03 1/s at 200,000 waves). |
| SIM against LIN with bending | Bending stiffness raised to 2e23 N m² so that it matters at the shapes the masses can hold. Shapes 2 to 8, 25 minutes: 0.18 % (shape 2) to 14 % (shape 8) with 99 masses, 3 to 4 times that with 49. Without the bending terms LIN is off by 2 % to 424 %. |
| SIM against LIN with the gap free and the casing held | 0.17 % to 3.4 % with 199 masses, falling by four each time the masses double. |
| FLAT in space against the FLAT formula | 2.1116 1/s both. |
| The delay in its Padé form, order 4 against order 6 | The same answers. |

**What the SIM check of bending does not cover.** The real bending stiffness acts only at shapes of 100,000 waves and more. No simulation with a few hundred masses can hold those. So the bending terms are checked in SIM with a stiffness far above the real one, and every bending result with the real stiffness is [LIN] checked against [FLAT].

## Part A. Bending stiffness and damping

### A1. The figures

- **Casing, 8.82e12 N m².** It is the repository's own: `sled_passage_simulation.truss`, a truss 10 m deep with a tenth of the casing's 12,000 kg/m in its two chords, CNT at 500 GPa. `docs/sideways_hold_track_straightness_2026-12.md` uses the same figure. The book gives no stiffness for the casing (Chapter 16 says not computed).
- **Casing along its length, 3.53e11 N.** [ASSUMED, swept] The same truss's chords. Round 27's base case had the casing's pieces free to slide along the ring. A casing like that cannot also bend as one beam: in LIN it gets out of bending by sliding. So this round pairs the two. It changes the shift's e-fold time from 15.7 to 16.5 minutes and leaves shapes 2 to 8 as they were.
- **Cable, 1.244e14 N m².** From the book's Section 3.3: E I with I = a⁴/12 = 249 m⁴ for the 7.39 m square, at 500 GPa. [ASSUMED] That is a solid section. A cable laid up from yarns that can slide over one another would bend far more easily. Swept from zero to this figure.
- The truss is also soft in shear (4.4e10 N). That is left out. It matters for waves shorter than about 89 m.

### A2. A bearing that holds the gap rigidly

With the cable and the casing moving as one, a wave of wavenumber k grows when

m_cable × m_casing × v² > (T + EI k²) × (m_cable + m_casing),

EI being the two stiffnesses added [FLAT]. Shorter than the cut-off nothing grows. Longer, everything does. LIN puts the cut-off in the same place.

| Casing EI (N m²) | Cable EI (N m²) | Steady below | Fastest growth | At wavelength |
|---|---|---|---|---|
| 0 | 0 | nothing is steady | without limit | |
| 8.82e12 | 0 | 47 m | 13 ms | 66 m |
| 8.82e12 | 1.244e12 | 50 m | 14 ms | 71 m |
| 8.82e12 | 1.244e13 | 73 m | 20 ms | 103 m |
| 8.82e11 | 1.244e14 | 177 m | 48 ms | 250 m |
| **8.82e12** | **1.244e14** | **182 m** | **49 ms** | **257 m** |
| 8.82e13 | 1.244e14 | 230 m | 62 ms | 325 m |
| 8.82e14 | 1.244e14 | 500 m | 136 ms | 708 m |
| 8.82e15 | 1.244e14 | 1,491 m | 405 ms | 2,109 m |

The casing's truss adds little to the cable's own stiffness (176 m with the cable alone). To bring the cut-off up to 10 km the two together would have to be 3,000 times stiffer.

### A3. A bearing with a spring

The bearing's stiffness has no figure in the book. [ASSUMED, swept] For scale: the two support tracks' own stiffness is about −1.04e6 N/m² (negative: the pull falls as the gap opens; taken from the log of `bearing_electrical.py`, not recomputed here), and a loop that holds the gap to 13 mm under the 398 kN/m of a launch needs about 3e7 N/m².

| Bearing spring (N/m²) | Steady below | Waves around the ring | Fastest growth | At wavelength |
|---|---|---|---|---|
| 1e3 | 93.8 km | 474 | 15.0 s | 139.9 km |
| 1e4 | 29.6 km | 1,501 | 4.7 s | 44.2 km |
| 1e5 | 9.4 km | 4,748 | 1.5 s | 14.0 km |
| 1e6 | 3.0 km | 15,014 | 473 ms | 4.4 km |
| 1e7 | 936 m | 47,536 | 150 ms | 1.4 km |
| 1e8 | 292 m | 152,421 | 48 ms | 441 m |
| rigid | 182 m | 244,330 | 49 ms | 257 m |

In every row every shape from the shift down to the cut-off grows [LIN]. So the longest wavelength that is steady with no control is not one figure. It runs from 182 m with a rigid bearing to tens of kilometers with a very soft one. A bearing loose enough to steady the shapes of a few kilometers is too loose to hold a 100 mm gap through a launch.

### A4. The growth time of each shape

[LIN, bending as it stands, casing 3.53e11 N along its length]

| Waves | Wavelength | Spring 1e5 | 1e6 | 1e7 | 1e8 | Rigid |
|---|---|---|---|---|---|---|
| 1 | 44,473 km | 16.5 min | 16.5 min | 16.5 min | 16.5 min | 15.6 min |
| 2 | 22,237 km | 11.2 min | 11.2 min | 11.2 min | 11.2 min | 11.4 min |
| 4 | 11,118 km | 9.2 min | 9.2 min | 9.2 min | 9.2 min | 9.3 min |
| 8 | 5,559 km | 7.5 min | 7.5 min | 7.5 min | 7.5 min | 7.4 min |
| 16 | 2,780 km | 5.2 min | 5.2 min | 5.2 min | 5.2 min | 5.2 min |
| 64 | 695 km | 93 s | 93 s | 93 s | 93 s | 93 s |
| 250 | 178 km | 23.7 s | 24.1 s | 24.1 s | 24.1 s | 24.1 s |
| 1,000 | 44.5 km | 4.8 s | 5.9 s | 6.0 s | 6.0 s | 6.0 s |
| 4,000 | 11.1 km | 1.7 s | 1.1 s | 1.4 s | 1.5 s | 1.5 s |
| 16,000 | 2.8 km | none | none | 257 ms | 352 ms | 378 ms |
| 64,000 | 695 m | none | none | none | 62 ms | 98 ms |
| 250,000 | 178 m | none | none | none | none | none |

The long shapes are not touched by bending or by the bearing's stiffness. With no bending and a spring of 1e7 the table is the same down to 16,000 waves: it is the spring, not the bending, that steadies the shapes of 64,000 waves.

### A5. Damping

**A damper across the gap** [LIN, spring 1e7 N/m²]. It acts on the rate at which the gap changes, measured at a fixed place on the casing. The damper that would just stop the casing bouncing on that spring is 6.6e5 N s/m².

| Damper (N s/m²) | Shape 1 | 64 | 1,000 | 16,000 | 64,000 | 250,000 |
|---|---|---|---|---|---|---|
| 0 | 16.5 min | 93 s | 6.0 s | 257 ms | none | none |
| 10 | 16.5 min | 93 s | 6.0 s | 257 ms | 82 min | 2.6 h |
| 1e3 | 16.5 min | 93 s | 6.0 s | 257 ms | 49 s | 95 s |
| 1e5 | 16.5 min | 93 s | 6.0 s | 275 ms | 518 ms | 952 ms |
| 1e7 | 16.5 min | 93 s | 6.0 s | 386 ms | 106 ms | 50 ms |

It does nothing for the long shapes. It slows the fastest ones a little. It makes every short shape that was steady grow. With a soft bearing (1e5 N/m²) it is the same: the steady shapes from 8,000 waves down all grow, in about a second with 1e5 N s/m².

Why. The cable's slow wave runs past the casing at 6,279 m/s, slower than the cable itself (8,847 m/s). Seen from the casing it is a wave whose energy falls as it grows. A damper fixed to the casing takes energy out, and that feeds it. Above the wave speed (2,568 m/s) every damper fixed to the casing does this. Doaré (2010) finds the same for pipes: with any damping on the pipe the limit falls to the wave speed (Part D).

**Damping inside the structure** [LIN]. Damping in one body's bending alone makes the steady short shapes grow slowly (e-fold times of minutes to hours). With damping in both they stay steady. It acts only where bending matters at all. No damping of any kind tried here steadies a shape that grows without it.

### A6. The 9,529 against the 10,665 kg/m

The test, solved for the casing's mass, is m_casing < T × m_cable / (m_cable × v² − T).

| Tension | Casing limit |
|---|---|
| Held at the book's 683.0 GN while the casing is made lighter | 9,529 kg/m (the book session's figure) |
| Recomputed from the cable's own balance at the same speed | 10,673 kg/m from the test; 10,665 kg/m from LIN at 1,000 waves (round 27's figure) |

A lighter casing presses less on the cable. At the same cable and the same speed the tension has to take up the difference: at 10,665 kg/m it is 757.3 GN, not 683.0 GN, and the cable is at 13.9 GPa. The 8 kg/m between 10,673 and 10,665 is the ring's curve, which the flat test leaves out. Both figures are the same test. Neither is a ring that the book's sizing would give. Part C resizes the cable.

## Part B. The levitation as a controlled force

### B0. What the book's bearing is rated for

Read from Chapters 7 and 9. Chapter 7 is the levitation chapter; Chapter 8 is the power system.

- Casing weight 95.0 kN/m. Gap 100 mm. A launch moves the casing up to 13 mm. The worst single failure simulated moves it 48 mm. Beyond 15 mm the protection acts.
- Two support tracks, each built for 245.5 kN/m, which is 2.6 times the casing's whole weight. The spare is a local allowance for a parked load. It cannot be used all around the ring at once. Their coils are persistent loops a kilometer long, trimmed slowly. Four loops in all.
- Compensation tracks: two that pull the casing up and two that pull it down, 199 kN/m each in the heaviest launch. Coils 25 m long, current up in 10 ms, corrected "at the kilohertz rate of the gap sensors". Leads sized for pulses.
- LIMs: 88,946 sites 500 m apart, two LIMs each, peak thrust about 1,230 N each. That is 4.92 N along the ring for each meter, at the most. Their force across the gap is an open item in the book.
- The book gives no figure for the gap sensors' accuracy, the loop's bandwidth, the bearing's stiffness or damping, or any sensor of the casing's own position or acceleration. Section 7.7 says the control design is beyond its scope.

[ASSUMED] The fast loop of the coils gives the force that is asked of it, after a delay. The magnets' own pull-in is inside that loop.

[ASSUMED, both shown] The bearing's standing push follows the casing's curve. Round 27's LIN had it follow each body's own curve. With a spring across the gap the two are the same to four digits. With the gap free they differ, and SIM sides with the first (B4).

### B1. What a force between the cable and the casing can reach

A force between the cable and the casing pushes the two apart or together. It cannot push the ring as a whole, because the two pushes are equal and opposite. It can steady a shape only by changing where the cable and the casing sit against each other, which changes what gravity and the cable's motion then do. Across the gap that room is 100 mm. Along the ring there is no such limit: the casing can slide along the cable.

The table takes each shape's growing motion at 1 m of casing amplitude and applies the law that turns the growth into decay with the least force. It is the standard least-effort result of linear control: it mirrors the growing root and touches nothing else. It is one law for each shape, and it uses the whole state of that shape [LIN].

| Shape | e-fold | Bearing: gap swing for 1 m | Largest amplitude it can catch in 15 mm; in 48 mm | LIMs: thrust for 1 m | Casing slides along | Largest amplitude within 4.92 N/m | Delay the LIM law stands |
|---|---|---|---|---|---|---|---|
| 1 | 16.5 min | 69.8 m | 0.21 mm; 0.69 mm | 0.70 N/m | 59 m | 7.0 m | 300 s |
| 2 | 11.2 min | 35.9 m | 0.42 mm; 1.3 mm | 2.11 N/m | 54 m | 2.3 m | 120 s |
| 3 | 9.9 min | 19.3 m | 0.78 mm; 2.5 mm | 3.81 N/m | 52 m | 1.3 m | 120 s |
| 4 | 9.2 min | 12.4 m | 1.2 mm; 3.9 mm | 6.02 N/m | 51 m | 0.82 m | 120 s |
| 5 | 8.7 min | 8.9 m | 1.7 mm; 5.4 mm | 8.89 N/m | 52 m | 0.55 m | 120 s |
| 6 | 8.3 min | 6.8 m | 2.2 mm; 7.1 mm | 12.5 N/m | 54 m | 0.39 m | 60 s |
| 8 | 7.5 min | 4.6 m | 3.3 mm; 10 mm | 22.8 N/m | 59 m | 0.22 m | 60 s |
| 16 | 5.2 min | 2.4 m | 6.3 mm; 20 mm | 121 N/m | 87 m | 41 mm | |
| 64 | 93 s | 1.66 m | 9.1 mm; 29 mm | 6.4 kN/m | 300 m | 0.8 mm | |
| 250 | 24 s | 1.64 m | 9.1 mm; 29 mm | 379 kN/m | 1.2 km | | |
| 1,000 | 4.8 s | 1.79 m | 8.4 mm; 27 mm | | | | |
| 4,000 | 1.7 s | 1.89 m | 7.9 mm; 25 mm | | | | |

How to read it:

- To steady 1 m of the shift with the bearing, the gap would have to swing 70 m (125 m with the other form of the standing push). The bearing has 100 mm.
- For the shapes of 64 waves and more the gap has to swing 1.6 to 1.9 times the amplitude being caught. The bearing can catch a short shape only while it is under about 9 mm, or 28 mm with the whole failure allowance.
- The force is not the limit. It is close to the spring's own force over that swing. The law works by letting go of the gap.
- The LIMs are the other way round. They hold the long shapes with little thrust, by sliding the casing tens of meters along the ring for each meter of shape. They run out as the square of the number of waves.
- The delay column counts only the slow motions. A real loop needs a filter to keep it off the fast ones. [not modeled]

The LIM figures rest on the 1,230 N peak thrust, which is the deployment's figure. Whether the LIMs can give it in service, in a pattern that changes sign around the ring, was not looked at. [unverified]

### B2. Laws that are the same at every place

The law of B1 is a different sum for every shape. A bearing is built of controllers that each see their own stretch of ring. So the search was for one law that is the same everywhere. The family searched:

- a spring across the gap, and a damper across the gap;
- a soft hold of the casing to its place against the Earth, with damping;
- a damper that rides with the cable;
- a reference that creeps toward the cable so that the gap centers itself.

e-fold time of the fastest growth, by shape [LIN]:

| Law | 1 | 5 | 6 | 16 | 64 | 250 | 1,000 | 4,000 | 16,000 | 64,000 |
|---|---|---|---|---|---|---|---|---|---|---|
| 1. Spring 1e7 N/m² (holds the gap) | 16.5 min | 8.7 min | 8.3 min | 5.2 min | 93 s | 24 s | 6.0 s | 1.4 s | 257 ms | none |
| 2. The same with a gap damper 1e5 N s/m² | 16.5 min | 8.7 min | 8.3 min | 5.2 min | 93 s | 24 s | 6.0 s | 1.4 s | 275 ms | 518 ms |
| 3. No stiffness at all (a constant push) | 12.3 min | 11.4 min | 11.4 min | 11.3 min | 11.3 min | 11.3 min | 12.1 min | none | none | none |
| 4. Soft hold of the casing, nothing on the gap | 17.5 min | 23.8 min | 3.3 d | 5.0 d | 6.7 d | 97 d | none | none | none | none |
| **5. Soft hold and riding damper ("the law")** | 17.5 min | 23.8 min | 3.3 d | 5.0 d | 7.5 d | none | none | none | none | none |
| 6. The law, standing push along each body's own curve | 17.0 min | 21.4 min | none | none | none | none | none | none | none | none |
| 7. The law, with the damper on the gap's rate instead | 17.5 min | 23.8 min | 3.3 d | 5.0 d | 7.5 d | none | 4.7 s | 924 ms | 1.9 s | 65 min |
| 8. The law with 1 N/m² left on the gap | 17.4 min | 19.0 min | 2.9 h | 2.2 h | 111 min | none | none | none | none | none |
| 9. The law with 100 N/m² left on the gap | 16.6 min | 9.1 min | 8.8 min | 6.3 min | 90 s | 13.9 min | none | none | none | none |
| 10. The law with 1e4 N/m² left on the gap | 16.5 min | 8.7 min | 8.3 min | 5.2 min | 93 s | 21 s | 4.9 s | 2.7 min | 3.6 h | none |
| 11. The law with −10 N/m² left on the gap | 19.1 min | 4.9 min | 4.6 min | 4.0 min | 21 min | none | 3.0 h | 64 s | none | none |
| 12. The law with −100 N/m² left on the gap | 13.7 s | 13.7 s | 13.7 s | 13.9 s | 14.8 s | 14.8 s | 14.4 s | 12.1 s | none | none |
| 13. The law, gap centered over 3 hours | 17.4 min | 24.3 min | 7.2 h | 21.5 h | 31.5 d | none | none | none | none | none |
| 14. The law, gap centered over 12 days | 17.5 min | 23.8 min | 3.3 d | 5.0 d | 7.7 d | none | none | none | none | none |

**The law** is

F = − k_a × (the casing's move outward from its place) − c_a × (its rate) + η × (the cable's sideways rate as seen riding on the cable).

F pushes the casing outward and the cable inward. k_a = 10.8 N/m² and c_a = 504 N s/m², which is the casing on a hold with a period of 3.5 minutes and damping 0.7 of critical. η = 1e11 N s × (wavenumber)², for waves between 6.3 km and 209 km. The whole law fades for waves shorter than 6.3 km. [ASSUMED, all swept]

What it does:

- Shapes of 100 waves and more (445 km and shorter) do not grow. Between about 1,000 and 4,000 waves (11 to 44 km) the cable's waves die away in 1.3 to 2.5 minutes.
- Shapes of 6 to 64 waves grow over 2.7 to 7.5 days, where the sprung bearing has them growing in 1.5 to 8 minutes. With the standing push along each body's own curve they do not grow at all (row 6). Which of the two the real magnets do is not known here.
- Shapes 1 to 5 still grow, in 12 to 24 minutes. They are the cable's own, under gravity, and no push against the casing reaches them (B1).
- It does not hold the gap. Rows 8 to 14: any spring left on the gap, of either sign, and any centering of the gap brings growth back, the faster the stronger.

The reason is in rows 1 and 3. The growth of the short shapes is made by the casing's mass being tied to the cable across the gap. Untie it and that growth is gone. What is left is a cable that carries its own waves and a casing that drifts (row 3: the free casing slides downhill along a tilted cable). The law holds the casing to the Earth instead of to the cable, and uses the casing's inertia to damp the cable.

Sweeps of the law's own figures ("ok" means no shape from 100 waves to a million grows):

| Figure | Values |
|---|---|
| Hold period | 2,094 s ok; 628 s ok; 209 s ok; 63 s grows in 8.8 d; 21 s in 7 h; 6 s in 16 min |
| Hold damping (share of critical) | 0 grows in 53 min; 0.1 ok; 0.3 ok; 0.7 ok; 2.0 grows in 68 d |
| Riding damper (N s) | 1e9 grows in 16 d; 1e10 in 25 d; 1e11 ok; 1e12 ok; 1e13 grows in 3 min |
| Damper's long limit | 628 km ok; 209 km ok; 63 km grows in 16 d; 21 km in 16 d |
| Law's short limit | 21 km ok; 6.3 km ok; 2.1 km ok; 0.6 km ok |

**How the family was searched.** By hand from the flat-string algebra, and with a blind search over twelve gains on the casing's move and on the gap, their rates and their slopes along the ring. The blind search was run outside the tool. Its measure of success turned out to be blunt: motions along the ring that no law across the gap touches sat at its floor. So it proves nothing either way. The laws it settled on were laws with nothing on the gap. Whether some law of this kind holds the gap and steadies the ring is not known. B1 says that any such law has to let the gap swing by more than the amplitude it is correcting.

### B3. What the law needs

**Force and gap**, for a wave 10 mm high on the cable under a casing that sits in its place [LIN]:

| Shape | Wavelength | Riding damper | Largest force | Of the casing's weight | Largest gap change | Casing moves | Wave halves in |
|---|---|---|---|---|---|---|---|
| 1,000 | 44.5 km | 1e10 N s | 0.6 N/m | 0.001 % | 10.0 mm | 0.2 mm | 20.5 min |
| 1,000 | 44.5 km | 1e11 (as set) | 6.0 N/m | 0.006 % | 10.2 mm | 2.4 mm | 2.0 min |
| 1,000 | 44.5 km | 1e12 | 45 N/m | 0.048 % | 21.6 mm | 21.5 mm | 53 s |
| 4,000 | 11.1 km | 1e10 | 15 N/m | 0.016 % | 10.4 mm | 2.7 mm | 3.3 min |
| 4,000 | 11.1 km | 1e11 (as set) | 144 N/m | 0.152 % | 26.6 mm | 26.3 mm | 2.5 min |
| 4,000 | 11.1 km | 1e12 | 967 N/m | 1.018 % | 264 mm | 264 mm | 3.1 min |

- **How much of the spare lift:** almost none. 0.18 % of the casing's weight at the most for a 10 mm wave, 0.04 % of what the compensation tracks pull in a launch.
- **The cost is in the gap.** The damper works by moving the casing against the cable's wave, and the casing has nothing else to push on. Damp the wave quickly and the casing moves more than the wave is high. As set, a 10 mm wave costs up to 27 mm of gap. The gap is not held at any setting: the wave is in the gap until it has died away.
- **How fast:** slow. Its fastest part is the cable's wave at the law's short limit, 1.8 Hz.

**Delay** [LIN, the delay in its Padé form]. "Holds" means no shape from 100 waves to a million grows.

| The law reaches down to | 3 ms | 10 ms | 30 ms | 100 ms | 300 ms |
|---|---|---|---|---|---|
| 2.1 km | holds | grows | grows | grows | grows |
| 6.3 km (as set) | holds | holds | grows | grows | grows |
| 21 km | holds | holds | holds | grows | grows |

As set it stands 10 ms and fails at 30 ms. A coil's current comes up in 10 ms. That is no margin. The delay bites at the short end, where the cable's waves pass fastest, so the reach of the law and the speed of the coils trade against each other.

**How well the spring on the gap has to be cancelled.** Rows 8 to 12 of B2. With 1 N/m² left on the gap the shapes of 6 to 64 waves grow in 2 to 3 hours. With 100 N/m² they grow in 1.5 to 9 minutes, as if there were no law. The magnets' own stiffness is about 1.0e6 N/m². The fast loop would have to cancel it to about one part in a million at the long wavelengths, and keep doing so. The book's bearing is built to do the opposite: to hold the gap.

**What it has to measure.**

- The casing's place against the Earth, to a small share of the gap (millimeters), all around the ring, and its rate.
- The cable's place, which is that plus the gap.
- The slope of the cable's shape along the ring, to form the rate as the cable sees it.

The gap sensors alone are not enough. The place the casing is held to has to follow the cable's standing shape (tens of meters out of round, round 27) without being tied to the gap. Rows 13 and 14 are the simple way to do that, and they bring the growth back. How to do it is not solved here.

### B4. The soft hold in the time simulation

[SIM against LIN] Bearing with no spring and the soft hold of the casing. Shapes 3, 6, 7 and 8 started together at 1 m in cable and casing. The cable's amplitude:

| Time | Shape 3: SIM 199 masses; LIN; sprung bearing | Shape 6 | Shape 8 |
|---|---|---|---|
| 0 | 1.00; 1.00; 1.00 | 1.00; 1.00; 1.00 | 1.00; 1.00; 1.00 |
| 1,000 s | 4.30; 4.30; 4.96 | 5.27; 5.26; 11.7 | 3.40; 3.37; 17.4 |
| 2,000 s | 18.1; 18.1; 27.2 | 6.44; 6.37; 88.4 | 3.44; 3.46; 161 |
| 3,000 s | 73.5; 73.4; 147 | 2.99; 2.86; 660 | 1.08; 1.08; 1,470 |

("Sprung bearing" is LIN with a 1e3 N/m² spring and no law.)

SIM confirms the main point. With the casing held to its place and nothing tied across the gap, shapes 6, 7 and 8 swing between 1 and 7 m for the 50 minutes and do not run away. The sprung bearing has them 600 to 1,500 times larger. Shape 3 grows in both. The slow growth over days that LIN gives for shapes 6 to 64 is too slow to see in 50 minutes.

Largest difference between SIM and LIN: 2.8 % to 49 % with 49 masses, 0.7 % to 13 % with 99, 0.17 % to 3.4 % with 199. It falls by four each time the masses are doubled. With LIN's standing push along each body's own curve (round 27's form) the difference stays at 6 % to 21 % and does not fall. So SIM's bearing pushes along the casing's curve, and LIN in that form is the one that matches it when the gap is free.

The riding damper acts only at wavelengths the masses cannot hold. Everything about it is [LIN] and [FLAT] only.

### B5. One loop of a support track lost, and one LIM site lost

[FLAT in space] A straight strip 192.5 km long, with the law working everywhere except on one stretch:

| Stretch | Its force is frozen at the casing's weight | It falls back to holding the gap, 1e6 N/m² | The same, 1e7 N/m² |
|---|---|---|---|
| 1 km | no growth | grows, e-fold 12.7 s | 1.4 s |
| 5 km | no growth | 3.6 s | 255 ms |
| 20 km | no growth | 1.5 s | 182 ms |

The 1 km stretch again on a finer strip (125 m between points): no growth; 12.4 s; 1.2 s.

**One loop of a support track lost.** The book has the loop beside it and the compensation tracks take the load within milliseconds, and the other three loops within seconds. The law's own force is a fraction of 1 % of the casing's weight, so the lost lift does not take the law's authority away. What matters is what the stretch does to the gap. If its force is simply carried by the others, nothing changes. If the stretch goes over to holding the gap by itself, which is what the book's protection does when the gap is off by more than 15 mm, that kilometer ties the casing to the cable again and growth starts there, with an e-fold time of seconds. Under this law the gap protection and the steadying work against each other. That is a finding of the model, not a design.

Not resolved: a stretch of 25 m (one compensation coil section). The strip's points are 125 m apart at the finest.

**One LIM site lost.** The LIMs' part is the long shapes, where each site gives 1 part in 88,946 of the thrust. Losing a site, or a hundred, changes nothing that this model can show. [from the count of sites; not simulated]

### B6. Which shapes can be steadied, and by what

| Waves | Wavelength | The bearing's force across the gap | What else |
|---|---|---|---|
| 1 to 5 | 8,900 km and up | Cannot. The gap would have to swing 9 to 70 m for each meter of shape. | The LIMs, sliding the casing along the ring: 0.7 to 8.9 N/m for each meter, of the 4.92 N/m they have. Lines to the ground (round 27). [LIN] |
| 6 to about 100 | 450 to 7,400 km | Can slow the growth from minutes to days by not tying the casing to the cable. Cannot damp the cable's waves there. | The LIMs up to about 8 waves (23 N/m for each meter at 8, 121 at 16). Beyond that nothing in the book reaches them. |
| About 100 to 7,000 | 6.3 to 450 km | The soft hold and the riding damper: nothing grows, and between 11 and 44 km the waves die away. Costs gap. Needs the spring cancelled. | None needed in the model. |
| 7,000 to 244,000 | 182 m to 6.3 km | Leave alone. Steady as long as nothing ties casing to cable there. | None. |
| More than 244,000 | Under 182 m | Steady by bending, with any bearing. | None. |

In every row the bearing does it by not holding the gap. No law was found that holds the gap and steadies any shape longer than the bearing's own cut-off (A3).

[SPECULATIVE] Thrusters on the casing were not modeled. They push on the casing from outside, so they could give the soft hold something to hold to, and could reach the shapes of 6 to 100 waves. The thrust and the propellant were not worked out.

## Part C. Design points that are steady with no control

### C1. The test over the sizing choices

The test with the cable's wave speed c = sqrt(T / m_cable) reads v / c < sqrt(1 + m_cable / m_casing). At the design point v / c = 3.445 and the right side is 3.103. "Margin" is T (m_cable + m_casing) over m_cable × m_casing × v². Above 1 passes. Each row changes one choice and resizes the cable with `ring_altitude.py`'s own quadratic (the rising form, the default). The functions are called with arguments; no default is changed.

| Choice | Cable (kg/m) | Cable speed | Tension | Margin |
|---|---|---|---|---|
| Stress 5 GPa | 236,737 | 7,872 m/s | 665 GN | 0.827 |
| Stress 10 GPa | 125,898 | 8,188 m/s | 678 GN | 0.817 |
| **Design point: 12.5 GPa, casing 12,000, hardware 10,686, 700 km, retrograde** | **103,569** | **8,331 m/s** | **683 GN** | **0.811** |
| Stress 20 GPa | 69,764 | 8,713 m/s | 695 GN | 0.797 |
| Stress 25 GPa | 58,329 | 8,936 m/s | 701 GN | 0.788 |
| Casing 3,000 kg/m | 32,158 | 8,152 m/s | 158 GN | 0.766 |
| Casing 6,000 kg/m | 55,917 | 8,263 m/s | 333 GN | 0.796 |
| Casing 24,000 kg/m | 198,958 | 8,369 m/s | 1,384 GN | 0.819 |
| Hardware 0 | 95,421 | 8,409 m/s | 702 GN | 0.826 |
| Hardware 20,000 kg/m | 110,767 | 8,271 m/s | 667 GN | 0.798 |
| Altitude 300 km | 106,800 | 8,543 m/s | 707 GN | 0.803 |
| Altitude 2,000 km | 95,084 | 7,750 m/s | 621 GN | 0.833 |
| Altitude 5,000 km | 82,917 | 6,812 m/s | 531 GN | 0.868 |
| Cable prograde | 82,072 | 8,421 m/s | 525 GN | 0.802 |
| Cable's modulus 250 GPa | 88,128 | 8,391 m/s | 569 GN | 0.680 |
| Cable's modulus 1,000 GPa | 113,551 | 8,301 m/s | 756 GN | 0.897 |
| Cable's modulus 2,000 GPa | 119,309 | 8,285 m/s | 799 GN | 0.946 |
| October 2026 quadratic, retrograde | 125,691 | 8,270 m/s | 846 GN | 1.0000 |
| October 2026 quadratic, prograde | 99,952 | 8,343 m/s | 656 GN | 1.0000 |

All the choices crossed (3 stresses × 3 casings × 3 hardware masses × 4 altitudes × 2 directions = 216 rings): margin from 0.483 to 0.888 with the rising quadratic, and from 1.000000 to 1.000000 with the October 2026 quadratic.

**No ring of this kind passes the test.** The design point's ring mass is 5.14 Gt and its deployment energy 19.2 EJ; there is no passing ring to set beside it.

### C2. Why

The book's sizing rests on two statements.

- The cable's balance: T = m_cable (v_cable² − g r) − m_casing g_net r.
- The ring's momentum: the cable's and the casing's momentum together are what the same mass had on the orbit it was built on.

Take the October 2026 form, where that orbit is the design radius itself, and write u for the orbital speed plus the ground speed. The casing gives up u and the cable gains u × m_casing / m_cable. Then T = m_casing u² (1 + m_casing/m_cable) and v = u (1 + m_casing/m_cable), and

T (m_cable + m_casing) = m_cable × m_casing × v²

exactly, for every stress, casing, hardware, altitude and direction [algebra, checked by the table]. The ring sits exactly on the edge of the test.

A way to read it [a reading, not proved here]: a ring made by sharing an orbit's momentum between a cable and a casing has, in all, the momentum of a free orbit. Tied together across the gap, the two move as one body that is still in orbit as far as short waves can tell, and a body in orbit neither springs back from them nor runs away.

The rising quadratic builds the ring on a lower orbit and lets it rise as the cable stretches. The ring then carries the lower orbit's angular momentum, which is less than a free orbit has at the design radius, and the edge is crossed to the wrong side. The shortfall goes as (m_cable / m_casing) × (stress / modulus). The first factor goes as 1 / stress, so the stress cancels, and the margin is nearly the same from 5 to 25 GPa. Only a stiffer cable material helps, and it only brings the margin back up toward 1, never past it.

[SPECULATIVE] What would take a ring past the edge is angular momentum from outside: thrust on the casing, or lines to the ground that carry load during the spin-up, so that the finished ring has more than a free orbit's momentum. This was not worked out. It would change the cable, its speed and its tension.

### C3. The ring on the edge, in LIN

[LIN] The October 2026 ring (cable 125,691 kg/m at 8,270 m/s, 845.6 GN), e-fold times:

| Waves | 1 | 4 | 16 | 64 | 250 | 1,000 | 4,000 | 16,000 | 64,000 |
|---|---|---|---|---|---|---|---|---|---|
| Design point (margin 0.811), rigid bearing | 17.0 min | 9.2 min | 5.2 min | 93 s | 24 s | 6.0 s | 1.5 s | 378 ms | 98 ms |
| October ring (margin 1.000), rigid bearing | 17.0 min | 9.7 min | 9.1 min | 9.1 min | 9.1 min | 10.0 min | none | none | none |
| October ring, spring 1e7 N/m² | 16.7 min | 9.8 min | 9.1 min | 9.1 min | 8.3 min | 76 s | 4.8 s | 320 ms | none |

On the edge, with a rigid bearing, the shapes down to about 1,000 waves still grow, at about the same slow pace whatever the number of waves. The shorter ones are steady. What is left is the ring's curve and gravity, which the flat test leaves out. A bearing with some give in it is worse than a rigid one: with a spring of 1e7 N/m² the short shapes grow in seconds again. So the edge is not safety. At best it turns a growth of fractions of a second into one of minutes.

## Part D. The literature and the book

### D1. The literature

Only what was opened and read in this round is reported. The reading was done by a search agent; the URLs are the ones it read.

**Pipes carrying fluid.**

- Doaré, "Dissipation effect on local and global stability of fluid-conveying pipes", Journal of Sound and Vibration 329 (2010) 72 to 83. Full text read. For an infinitely long tensioned pipe with no damping it gives: stable if v < 1/sqrt(1 − β), with β the fluid's share of the mass and v the flow speed scaled by the wave speed. It credits de Langre and Ouvrard (1999). Converted with the paper's own scalings, that is T (M + m) > M m U², which is this round's test with the fluid as the cable and the pipe as the casing. The conversion is algebra done here, not a sentence in the paper. On damping the paper says: "as soon as σ>0 or α>0, the medium is unstable if v>1", and "damping has a destabilizing effect, here for any value of the mass ratio β." It ties this to waves of negative energy (after Cairns 1979 and Benjamin). That is A5's finding. Differences from the ring: the pipe has bending stiffness, the damping is on the pipe, and the tension is carried by the pipe.
- Doaré and de Langre, "The role of boundary conditions in the instability of one-dimensional systems", European Journal of Mechanics B 25 (2006) 948 to 959. Full text read. An infinite pipe with no tension and no foundation bears unstable waves at any mass ratio.
- de Langre and Ouvrard (1999), Journal of Fluids and Structures 13. Abstract only. The criterion itself is not in the abstract.
- Not opened: Païdoussis's book, Païdoussis and Issid 1974, Gregory and Païdoussis 1966, Benjamin 1961 and 1963, Housner 1952, Roth 1964, Cairns 1979.

**Axially moving strings with a stationary load.**

- Chen, "Natural frequencies and stability of an axially-traveling string in contact with a stationary load system", Journal of Vibration and Acoustics 119 (1997) 152 to 157. Full text read. A string between two fixed supports with a point load system at one place. It finds that "inertia in the stationary load system does not affect the stability of the system", stated for speeds below the wave speed, and that "damping tends to destabilize the system in the supercritical speed" range. It is a point load on a finite string, not a mass spread along a string with no ends.
- Not opened: Wickert and Mote 1990 and 1991, Mote 1972, Yang and Mote 1991, Cheng and Perkins 1991.

**The launch loop.**

- Lofstrom, "The Launch Loop" (the 2002 text of AIAA 85-1368). Full text read. Its Section 9 writes the same two equations as this round for a moving ribbon and a stationary track coupled across a magnetic gap. It drops the track's tension ("The tension term modifies the character of the solution only slightly, so it is ignored for now") and finds roots that grow: "long-wavelength perturbations grow with time as they propagate down-ribbon." With the tension dropped, the growing root is this round's with T = 0. His cure is active control with accelerometers on the track, controllers every 10 m updating every millisecond, 520,000 of them. He notes that measuring the track's absolute position to microns was not possible then.
- Lofstrom's 2002 ISDC slides. Read. "If we just pay attention to maintaining local spacing, we get meander." They call for global control and absolute position measurement "over hundreds of kilometers to millimeter accuracy", and for cables to the ground with actuators. That is B3's finding in his words.
- launchloop.com pages on stability and on orbital rings. Read. Stability is sought by a damping force on the rate of change of curvature; the hard part is measuring the curvature. Lofstrom says rings need tracks and control cables too.
- Knapman, "Stability of the Space Cable", IAC-06-D4.3.04. Abstract only.
- Hyde's analyses: nothing was found. What they say is not known here.

**Orbital rings.**

- Birch, "Orbital Ring Systems and Jacob's Ladders - I", JBIS 35 (1982) 475 to 497. Full text read, Section 6. For a continuous skyhook on two counter-rotating rings he treats the rings as fluid streams in a tube and concludes that "the tube is dynamically neutral in the absence of external forces. It will not try to straighten itself or to kink", and that "the continuous-skyhook ORS is a dynamically stable structure." His argument is a balance of forces around a curve. It has no separate inertia for the casing, no dispersion relation and no damping. He adds that "small-scale phenomena and instabilities may need to be considered separately." His neutral result for two equal counter-rotating streams is in the same family as C2's edge: a neutral balance, not a restoring one. Parts II and III could not be read (scanned images with no text).
- Breakwell, "Orbiting chains and rings", NASA record 19830027810. Abstract only, as in round 27: a cabled ring at synchronous altitude is unstable and "an active feedback control scheme is required to stabilize it".
- Breakwell 1981, "Stability of an Orbiting Ring" (DOI 10.2514/3.56071). Not opened. The ADS page came back empty and the AIAA page was refused earlier. [unverified]

**In sum.** One source gives the test in an equivalent form (Doaré 2010, for a pipe). One writes the same equations for a levitated moving cable and finds the same growth (Lofstrom). Two say that damping on the stationary part makes it worse above the wave speed (Doaré, Chen). None treats a closed ring with a casing riding on it. Round 27's remark that the test "is that of a pipe carrying a fast fluid" was marked unverified; it is now checked against one opened source.

### D2. The book's statements that this finding touches

Verdicts: **holds**; **holds only under control** (and the control was not found within the book's hardware); **does not hold** in this model; **not tested**. The sentences are not rewritten here. Line numbers are those of the chapter files in `Vol_III/book/`.

Two notes first. The levitation chapter is Chapter 7, not Chapter 8. Chapter 10 has no deflection under a sled; its Section 10.2 has the wave speed, the circuit time and the damping. The deflection figures are in Sections 3.2 and 16.2.

**Figures for the verdicts** [from a formula, and LIN]:

- Wave speed 2,568 m/s. The cable passes the casing at 8,847 m/s, 3.45 times that.
- With the casing's mass riding and nothing taking energy out, short shapes are steady up to c × sqrt(1 + m_cable/m_casing) = 7,969 m/s. The ring runs 11 % above it. With any damper fixed to the casing they are steady only up to c itself.
- The effective tension m v² − T is 7,423 GN. It is the same quantity that the test weighs: the test fails when (m v² − T) × m_casing > T × m_cable, 8.91e16 against 7.07e16.
- A 5,000 t spacecraft parked on 124 m (39.6 MN). LIN's balance under it, the cable's move at the load: 9.3 m from shape 1, 6.1 m from shapes 2 to 8, 1.4 m from shapes 9 to 3,000, 3.9 mm from everything shorter than 15 km, all outward, toward the load (casing 3.53e11 N along its length; 6.6 m in all with 1e10 N, 18.4 m with 1e13 N). The book's string figures are 0.90 mm on the static tension and under a fifth of a millimeter on the effective tension. None of LIN's balances holds: each is a place where the forces cancel, and the growth of Part A leaves it at once.

| Where | The statement (enough to find it) | Verdict |
|---|---|---|
| 3.1, line 13 | "The cable is stiff against a passing sled because it moves past the sled faster than waves can travel along it." | The reasoning does not hold for a load standing on the casing. A moving sled was not modeled. |
| 3.1, lines 15, 31, 33 | With a prograde cable "the cable loses its stiffness" in the range where it passes the sled slower than the wave speed. | Not tested for a sled. For a load on the casing it is the other way round: below the wave speed is where a riding mass is steady. |
| 3.2, line 252 | "The higher tension helps with structural loading, because the cable is stiffer against concentrated loads." | Holds in part. A higher tension does raise the margin of the test. |
| 3.2, line 276 | "A concentrated mass ... bends the cable very slightly, and the 683 GN of tension carries the extra weight out to the cable on either side, the way a tightly stretched string carries a weight hung from it." | Does not hold. Holds only under control of the ring's shapes. |
| 3.2, line 280 | "produces a local cable deflection of approximately ... 11.6 mm" and "only about 1.3 mm". | Does not hold. The formula is that of a string at rest between fixed ends. |
| 3.2, line 282 | "The running cable is stiffer again, because of its hypersonic stiffness ... effective tension of about 7,400 GN ... the deflection under a station is smaller by the same factor of eleven." | Does not hold. The 7,400 GN is the right quantity with the other sign. |
| 3.2, line 284 | "Building heavy concentrated stations is not the structural challenge it might appear to be." | Holds only under control. |
| 3.2, line 288 (definition box) | "Hypersonic stiffness is the resistance to bending that the cable has because it is moving ... The cable answers as if its tension were much higher." | Does not hold. The arithmetic (8,106 GN less 683 GN) is right. |
| 3.3, line 319 | "the effective tension is much higher ... L_char drops to about 4.1 m ... the cable behave[s] more like a rigid beam under sled loads" | Does not hold for a standing load. The 4.1 m is real: it is the length that sets the 182 m cut-off of A2. Sled not modeled. |
| 3.3 summary, line 359 | "Once the ring is running, the tension in the cable spreads a concentrated load along its length" | Holds only under control. |
| 7 intro, line 5 | "the levitation system is just the frictionless bearing that connects that momentum to the structure." | Does not hold as "just". What the bearing does to the gap decides whether the ring's shapes grow. |
| 7.6, line 307 | "as Section 3.3 shows, the cable's stiffness makes concentrated loads manageable." | Holds only under control. |
| 7.7, line 319 | "Active feedback control is therefore required at all times." | Holds, and for a second reason the section does not give. |
| 7.7, line 321 | "The active control system must do two things: maintain the 100 mm gap ... and respond to transient disturbances" | Does not hold as complete. A loop that only holds the gap ties the casing to the cable, and that tie is what makes the short shapes grow. |
| 7.7, line 323 | "A variation that short does not move the casing ... the bearing responds to the average over many meters of cable." | Holds. Shapes shorter than the bearing's cut-off are steady. |
| 7.7, line 329 | "passive damping through flux conservation ... slows the growth of any instability" | Not tested for the magnets' own pull-in. For the ring's shapes it does not hold: damping fixed to the casing feeds them (A5). |
| 7.9, line 411 | "this is a solved problem in the maglev train industry, scaled up" | Does not hold for this instability. A train's guideway does not pass under it faster than its own wave speed. |
| 10.2, lines 168 to 190 | Wave speed 2,568 m/s, circuit time 17,319 s, fundamental 0.058 mHz, "The higher harmonics are whole multiples of it." | The figures hold for a bare cable at rest. They do not describe the running ring with the casing on it. |
| 10.2, line 194 | "In practice this is unlikely to be a problem" | Does not hold. |
| 10.2, line 202 | "A damping term can be added to the control law ... to take energy out of the wave. This needs no new hardware" | Does not hold as written. Taking energy out at the casing feeds the cable's slow wave (B2, row 7). A damper that rides with the cable can work (row 5), and it needs the casing's own position measured. |
| 10.2, line 206 | "The active damping does not depend on which mode is excited." | Does not hold. It depends strongly on the wavelength (B6). |
| 10.2, line 208 | "That analysis has not been done." | Holds. Rounds 27 and 28 are a start on it. |
| 16 intro, line 3 | "a great deal more freedom, because of the cable's hypersonic excess velocity and the stiffness that comes with it" | Does not hold. |
| 16.1, line 34; 16.2, line 57 | Distributed mass "is held up by the cable's static tension, not by its dynamic stiffness" | The static-tension part holds (not touched by this round). |
| 16.2, line 55 | "A local load ... is held up by the cable's dynamic stiffness ... about 7,400 GN, and that stiffness is enormous." | Does not hold. |
| 16.2, line 55 | "deflects the cable by less than a fifth of a millimeter on the string model ... For local mass the cable's stiffness is effectively unlimited." | Does not hold. LIN's balance moves by meters and none of it is held. |
| 16.2, line 57 | "The hypersonic stiffness resists short-wavelength bending" | Does not hold. Short wavelengths are steadied by bending and by the bearing's give, not by the speed. |
| 16.2, lines 59 to 74 | Equation 16.1, the limit of about 12,200 kg/m of distributed mass. | Not tested. As the tension falls the test's margin falls with it. |
| 16.2, line 76 | "the cable's stiffness absorbs the load and only the bearing's allowance has to be checked." | Holds only under control. |
| 16.3, line 82 | "During deployment that stiffness does not exist yet." | The reasoning is the other way round: at low relative speed a riding mass is steady. The tension is also lower then, so where the edge falls along the deployment was not worked out. [unverified] |
| 16.3, line 84 | "every axially moving string has a critical speed equal to its own transverse wave speed ... divergence instability" | Holds in part. With damping on the casing the limit is the wave speed (Doaré; A5). With none, and the casing's mass riding, it is 3.1 times the wave speed. The source cited there was not opened here. |
| 16.3, line 84 | "The magnetic bearing acts as an elastic foundation under the cable" | Does not hold as a fixed foundation. The foundation is itself a free mass, and that is the whole matter. |
| 16.3, line 86 | "the cable runs past the casing at 3.4 times that, comfortably in the stable regime that Section 16.2 relies on. The hazard is specific to the transit." | Does not hold. Above the wave speed is not a stable regime for a mass riding on the cable. |
| 16.3, line 90 | "It is a static imbalance, and it stays put. It does not oscillate on its own." | Does not hold in this model. |
| 16.3, line 92 | "an outright runaway is unlikely, and the real question is slow build-up over many laps." | Does not hold. |
| 16.4, lines 96, 111; summary, line 155 | "the cable's dynamic stiffness swallows these loads with millimeter deflections"; "the cable's hypersonic stiffness makes local loads trivial" | Does not hold. |
| 1, line 186 | "the excess velocity is what gives the structure the stiffness and the load capacity that Polyakov's ring lacked." | The load capacity holds. The stiffness does not: this ring too is unstable in its plane without control, as line 184 says of Polyakov's. |
| 11.2, line 156 | "A load that is spread over a longer stretch than that is carried by the tension of the cable, without local bending." | Holds only under control. |
| 19, line 11; 0, line 324 | "The cable's hypersonic stiffness ... means the ring can carry far more concentrated infrastructure"; "the cable stays stiff through the whole launch" | The first holds only under control. The second was not tested (sled). |

## What the model leaves out

- Motion out of the plane, the Earth's flattening in the growth rates, the Moon and the Sun, launches and sleds.
- The magnets themselves. The bearing is a force that is commanded, with a delay. Its own stiffness enters only as a figure taken from an earlier log.
- Shear in the casing's truss, and the cable as anything but a solid beam.
- The LIMs as machines. They are a force along the ring with a ceiling.
- The size of the disturbances. Whether catching a short shape under 9 mm is early enough depends on it.
- How the casing's place against the Earth is measured, and how the place it is held to follows the cable's standing shape.
- Thrusters.
- A dead stretch shorter than 125 m.

## Assumed figures and how they were swept

| Figure | Value | Sweep |
|---|---|---|
| Bearing spring | 1e7 N/m² where one is needed | 1e3 to rigid (A3, A4) |
| Casing in bending | 8.82e12 N m² (repository) | 0.1 to 1,000 times (A2) |
| Cable in bending | 1.244e14 N m² (book, solid section) | 0 to 1 times (A2) |
| Casing along its length | 3.53e11 N (the same truss) | 0 (A4), 1e10 and 1e13 (D2) |
| Gap damper | | 10 to 1e8 N s/m² (A5) |
| Damping in the structure | | 1 ms and 0.1 s, each body and both (A5) |
| Direction of the bearing's standing push | along the casing's curve | both forms (B1, B2 row 6, B4) |
| The law: hold period, hold damping, riding damper, long limit, short limit | 3.5 min, 0.7, 1e11 N s, 209 km, 6.3 km | each over 2 to 4 decades (B2) |
| Spring left on the gap | 0 | ±1 to 1e4 N/m² (B2) |
| Gap centering time | none | 3 hours, 12 days (B2) |
| Delay | 0 | 3 ms to 1 s, Padé order 4 and 6 (B3) |
| Spring under B1's law | 1e5 N/m² | 1e7 (the gap swings do not change) |
| Dead stretch | | 1, 5, 20 km; 1e6 and 1e7 N/m² (B5) |
| "Growing" means a rate above | 1e-7 1/s (116 days) | not swept; set by the noise of the sums |
| Magnets' own stiffness | −1.04e6 N/m² (from a log) | used for scale only |
| Sizing choices | the design point | stress 5 to 25 GPa, casing 3 to 24 t/m, hardware 0 to 20 t/m, altitude 300 to 5,000 km, modulus 250 to 10,000 GPa, direction, quadratic; 216 rings crossed (C1) |

## Where this differs from round 27

Nothing in round 27's tables is contradicted. Four things are corrected or sharpened.

1. Round 27 said the short shapes stop growing when the casing is lighter than 10,665 kg/m. That holds for the design point's cable at its own speed. It is not a design: resized by the book's quadratic, a ring with a lighter casing has a lower margin, not a higher one (0.766 at 3,000 kg/m).
2. Round 27 said the growth keeps rising with the number of waves. It rises only down to the bearing's cut-off. Round 27's tables showed slow growth at 1,000 and 10,000 waves with a soft bearing. That came from the casing being free to slide along the ring. With a casing that carries load along its length those shapes are steady.
3. Round 27's LIN takes the bearing's standing push along each body's own curve. SIM takes it along the casing's. With a spring across the gap the two agree to four digits, so round 27's results stand. With the gap free they differ by 6 % to 21 %, and SIM matches the casing form.
4. Round 27's remark about the pipe carrying fluid was unverified. It is now checked against Doaré (2010).

## For Paul to rule on

1. **The gap.** In this model the growth of the short shapes is made by holding the gap. The book's bearing is built to hold the gap. Whether the levitation can be rethought as a force source that does not tie the casing to the cable, with the casing held to something else, is the question this round leaves open. The law of B2 shows what that asks for, and it is a great deal.
2. **The build orbit.** The rising quadratic costs 19 % on the test. The October 2026 quadratic sits exactly on the edge. Whether the deployment can be arranged to bring angular momentum in from outside, and take the ring past the edge, was not worked out.
3. **The hypersonic stiffness.** Sections 3.2, 3.3, 16.2, 16.3 and 16.4 rest on it, and Chapters 1, 7, 10, 11 and 19 lean on it. The table in D2 lists the sentences.
4. **The long shapes.** The LIMs can hold shapes 1 to 5 within a few meters, on paper, by sliding the casing along the ring. That is a new job for them and it has a ceiling.
5. **The cable's section.** A cable that bends more easily than a solid beam lowers the 182 m cut-off toward 47 m. It does not change the picture.

## Sources

Opened and read in this round:

- [Doaré, JSV 2010, full text](https://perso.ensta.fr/~doare/files/doare_jsv2010.pdf)
- [Doaré and de Langre, EJMB 2006, full text](https://perso.ensta.fr/~doare/files/doare_ejmb2006.pdf)
- [de Langre and Ouvrard 1999, abstract](https://researchportal.ip-paris.fr/en/publications/absolute-and-convective-bending-instabilities-in-fluid-conveying-/)
- [Chen 1997, full text](https://scholars.lib.ntu.edu.tw/bitstreams/cad6dbee-ce4f-4041-adf0-83df77afe465/download)
- [Lofstrom, "The Launch Loop", full text](http://launchloop.com/LaunchLoop?action=AttachFile&do=get&target=launchloop.pdf)
- [Lofstrom, ISDC 2002 slides](http://launchloop.com/LaunchLoop?action=AttachFile&do=get&target=isdc2002loop.pdf)
- [launchloop.com, Stability](http://launchloop.com/Stability?action=raw), [Radial Control](http://launchloop.com/Radial%20Control?action=raw), [OrbitalRings](http://launchloop.com/OrbitalRings?action=raw)
- [Knapman, IAC-06-D4.3.04, abstract](https://iafastro.directory/iac/archive/browse/IAC-06/D4/3/4322/)
- [Birch, Orbital Ring Systems and Jacob's Ladders I, full text](https://nss.org/wp-content/uploads/Orbital-Rings.pdf)
- [NASA NTRS 19830027810, Breakwell, abstract](https://ntrs.nasa.gov/citations/19830027810)
- [arXiv:1412.1881, abstract](https://arxiv.org/abs/1412.1881)
- [Wikipedia, Launch loop](https://en.wikipedia.org/wiki/Launch_loop) (secondary; its statements on meander are uncited there)

Could not be opened or read:

- Breakwell 1981 (ADS page empty; AIAA refused earlier).
- Birch, Parts II and III (orionsarm.com copies are scanned images with no text).
- Cheng and Perkins 1991 (bot challenge).
- Doaré's FIV2008 paper (connection refused).
- A Jyväskylä report on moving webs (error 503).
