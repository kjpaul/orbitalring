# Round 50: the null-flux ladder at a margin of 1.5 to 2.0 on the Theva AP tape

Report for Paul, 16 December 2026. Brief: `Vol_III/Claude_Code_instructions_round50_ladder_margin_2026-12-16.md`. Tools: `tools/tapes_measured.py` (the measured tapes) and `tools/round50_ladder_margin.py` (Parts A to D and L). Formulas: `docs/round50_derivations_2026-12.md` (M1 to M12). Logs: `runs/round50_logs/`. It builds on round 45 and uses its tools and round 42's as they stand.

All of it is for the 5,000 t spacecraft resting on 200 m, released at 30 km/s over the casing. It is only about the mass driver's sled on the null-flux ladders, with round 45's changes in: cables of 0.1 mm strands, rails of 1,000 mm2, glass fiber walls and 50 mm of room. The sled's magnets are in hydrogen at 20 K. The book is not edited and no default of an existing tool is changed. Every figure is marked SIM (a run), FORMULA (worked from a formula in the derivations), ASSUMED, or MEASURED (by others, with its source). Every outside figure was read on a page or a file opened for this round.

## The plain answer

Paul, 16 December: "I would like a margin of 1.5 to 2 if reasonable."

**1. A margin of 2.0 is reasonable on the Theva AP tape, with magnets 0.8 m high in place of 0.5 m.** It costs less than round 45's 1.5 did on tape A.

| | Round 45: tape A, margin 1.5, magnets 0.5 m | This round: Theva AP, margin 2.0, magnets 0.8 m (carried) | The same at 1.5 |
|---|---|---|---|
| Magnets on each meter under the spacecraft | 1,068 kg | 576 kg | 461 kg |
| Largest field in the winding | 10.9 T | 9.1 T | 8.3 T |
| Tape under the spacecraft | 13,060 km | 7,040 km | 5,638 km |
| Loaded sled, launch (SIM) | 9,094 t, 168.3 min | 9,015 t, 166.8 min | 8,931 t, 165.3 min |
| Track on each meter of ring | 48 kg | 68 kg | 68 kg |
| Where the magnets ride at the release, and where the push is greatest | 34 mm, 75 mm | 49 mm, 125 mm | 68 mm, 130 mm |
| Rail current at the release | 179 kA | 194 kA | 229 kA |
| Drag at the release, whole sled | 161 kN | 166 kN | 180 kN |
| Hottest cable, a pass and a launch | 13 K and 48 K | 13 K and 44 K | 16 K and 49 K |
| Hydrogen and nitrogen for the launch and the braking, with a nitrogen shield | 44 kg and 1.75 t (round 42's magnets) | 55 kg and 2.09 t | 49 kg and 1.94 t |

Two things make it cheap. The Theva AP sample carries 1.4 times what tape A carries at 10 to 11 T. And taller magnets push as hard with less field: 9.1 T does at 0.8 m what takes 12.4 T at 0.5 m. Going from 1.5 to 2.0 on this tape costs 115 kg of magnets on each meter under the spacecraft, 84 t on the sled, 1.5 minutes of launch and 0.8 T. It gives back 15% less current in the rails and a cooler ladder.

**2. What the larger margin buys** (Part B, the sled on the ladders run in time, each margin with its own magnets). With round 45's dampers, 1.5 holds every case of round 45's list but a kilometer of open ladder, and it holds the loss of a fifth of the magnets. It does not hold the loss of a third: two thirds of 1.5 is 1.0, with nothing in hand. A margin of 2.0 holds the loss of a third with room (93 mm, where the push is greatest at 125 mm). A margin of 1.75 holds it barely (116 mm of 125). So 2.0 is the first of the three that covers the loss of a third of the magnets, or of a third of the tape's current.

**3. The dampers are needed at every margin.** Without them a 3 mm wave in the walls at the bounce's own length loses the sled at 1.5 and takes it past the greatest push at 1.75 and 2.0. Round 45's table has 1.5 and 2.0 surviving that case. It drove them at the bounce frequency of its 1.25 magnets, which is not their own (Part B).

**4. The carried row is at 9.1 T, and the tape is measured to 8 T.** At 9.1 T the tape's figure is its own measured 8 T value times 0.93. That 0.93 comes from the maker's plotted curve of October 2023, which is the design value by Paul's ruling. The independent laboratory's measurement gives 0.935. The two rows differ by 2 kg on a meter (576 and 574). Rows that stay inside the measured 8 T exist and cost more:

| Inside the measured 8 T | Field | Magnets | Track | Loaded sled, launch | Hottest cable in a launch |
|---|---|---|---|---|---|
| Four walls, magnets 0.8 m, margin 2.0 | 7.4 T | 684 kg/m | 118 kg/m | 9,148 t, 169.3 min | 23 K |
| Four walls, magnets 0.8 m, margin 1.5 | 6.9 T | 553 kg/m | 118 kg/m | 9,043 t, 167.4 min | 26 K |
| Two walls, magnets 1.0 m, margin 1.5 | 8.0 T | 441 kg/m | 83 kg/m | 8,914 t, 165.0 min | 57 K |

Four walls put 50 kg more on every meter of the ring. Magnets 1.0 m high load the ladder harder: 258 kA in a rail and 221 kN of drag.

**5. Which tape.** The Theva AP tape is the book's tape and every row above is on it. It is not the best measured tape for these magnets. On the database's one sample of each tape, the Faraday Factory Japan sample carries twice what the Theva AP sample carries at 20 K, at every field and angle. In the same layout at 2.0 it makes the magnets 303 kg on a meter in place of 576 kg, the tape on the whole sled 13,100 km in place of 23,700 km, the sled 8,808 t and the launch 163.0 minutes. The SuperPower HM tape comes out 5 to 7% lighter than Theva AP. One caution: each tape is one sample, and this Faraday Factory sample is far above another tape of the same maker that was measured elsewhere.

**6. The field's real direction.** The tape lies with its face toward the middle of each winding. The largest field in the winding is at the winding's inner edge and runs along the tape's face. The field across the tape is on the winding's wide faces and is smaller. Sizing with the real direction at every place makes the Theva AP magnets 5% lighter at 0.8 m (547 kg against 576) and 14 to 18% lighter at 0.5 m. The tables carry the safe figure, the tape's lowest value over all angles at the largest field.

**7. Other temperatures on the same tape** (Part D, the carried layout). At 30 K the magnets are 889 kg on a meter, 54% more, and the sled 208 t heavier. At 40 K they are 1,494 kg, 2.6 times as much. At 65 K no magnet closes in any layout tried. So hydrogen is what makes these magnets light, and nitrogen cannot make them at all.

**8. What rests on data beyond the measurements.**

- The carried row's last 1.1 T of field (the 0.93 above). Two sources agree on it.
- Every Theva row at 0.5 m (10.6 to 12.4 T), by the maker's curve or the paper's fall. The two give magnets within 1 to 4% of each other there.
- The Faraday Factory rows (10 to 13 T), on the fall measured on another SuperOx tape. The SuperPower HM rows above 8 T, on a paper's model between two tabulated points.
- The 30 K row (8.4 T), on an assumed slope. Nobody has published this tape above 8 T at 30 K.
- The thickness of the tape. The tools give every tape 0.08 mm. The sample's own thickness is not in its dataset.

### What is where, and what pushes on what

"Outward" is away from the Earth. The track is on the outside of the casing. This is the carried layout.

**On the casing.** Two walls of glass fiber, 0.775 m high and 15.5 mm thick, stand up from the deck and run along the ring. In each wall lies a ladder: two rails 400 mm apart, each a cable with 1,000 mm2 of aluminum in 0.1 mm strands, and a rung of 50 mm2 every 25 mm. Nothing on the casing is cooled or fed for this bearing. Ladders, potting and walls are 68 kg on each meter of ring. The walls' foot, the cables' seats and the joints are not sized, as in round 45.

**On the sled.** Magnets with no iron on both faces of each wall, 50 mm clear of it. Each magnet is 0.8 m high and 2 m long, and split in two along its height, so that its flux through the ladder cancels when it is level with the ladder's middle line. Under the spacecraft, on 240 m, each of the two windings of a magnet has 1,625 turns of 12 mm Theva AP tape at 638 A, 1.04 MA-turns, in a section 79 mm by 39 mm: 576 kg and 29 km of tape on each meter of sled. Along the other 9,760 m the windings are weak: 0.10 MA-turns, 3.2 T, 33 kg on each meter. All of it sits in liquid hydrogen at 20 K, behind a shield cooled with nitrogen.

**What pushes on what.** At the release the spacecraft pulls the sled outward with 3,205 kN on each meter. The magnets then ride 49 mm outside the ladder's middle line. Their moving field drives 194 kA in each rail. The field pulls on those currents, so the ladder pulls the magnets back toward the Earth, and the magnets pull the ladder outward. The ladder passes that pull into the wall, along the wall's own height, and the wall's foot pulls on the casing. If the magnets are pulled further out, the ladder pulls back harder, up to 6,444 kN on each meter at 125 mm. That is the margin of 2.0. Beyond 125 mm the pull falls, and beyond 220 mm it turns the wrong way. Below the orbital velocity it is the other way round: the magnets ride on the Earth's side, the ladders push them outward, and the walls are pressed toward the casing.

### Paul's questions, in his words

- **"I would like a margin of 1.5 to 2 if reasonable."** Yes, and 2.0 is reasonable on this tape with magnets 0.8 m high: 576 kg on each meter under the spacecraft, 9.1 T, 9,015 t, 166.8 minutes. That is lighter and quicker than round 45's 1.5 on tape A. Part E has the reading.
- **"Use the Theva AP (Advanced Pinning) tape."** Done: every row of this round is sized on the measured Theva AP sample, and tapes A and B appear as two rows for comparison. Paul's data is the Robinson database's dataset of sample THV202, made November 2023. The repository's own Theva files are the same sample.
- **"the tape that will be used in the Orbital Ring is made 100 or more years from now, so undoubtedly it will be better than the best available today."** So above 8 T the rows carry the maker's curve of October 2023, with the independent paper's measurement beside it. For the carried row the two give 576 and 574 kg on a meter. The paper's tape of 2021 carries half of what Paul's sample carries, but it loses current with rising field at the same rate.
- **"We can also use data on other makers' tapes as well if they are better."** One is better by a factor of two at 20 K: the Faraday Factory Japan sample of the database. Its rows are in Part A beside the Theva AP rows. Round 45's tape B was this sample up to 8 T.

### What waits for Paul

1. **The margin.** I carry 2.0. The key figures for 1.5 and 1.75 are in Part A and in `sled_magnets_key.json`.
2. **The magnets' height.** I carry 0.8 m, which puts walls 0.775 m high on the ring and 20 kg more track on each meter than round 45's 48 kg. At 0.5 m a margin of 2.0 takes 941 kg of magnets on each meter and 12.4 T.
3. **9.1 T against a tape measured to 8 T.** The carried row leans on a published fall of 7% over its last 1.1 T. If the row must sit inside the measured data, it is four walls with magnets 0.8 m high: 684 kg on each meter, 118 kg of track on each meter of ring, 9,148 t, 169.3 minutes.
4. **Which tape the chapter names.** The Theva AP tape is half as good as the best sample measured. The chapter can say so in one sentence and keep Theva AP as its worked example, or carry the Faraday Factory figures as the state of the art.
5. **The rest of the sled's magnets.** I sized them at the same margin as those under the spacecraft. Round 45 left them at 1.25. For tape A at 1.5 that is 36 t on the sled. On the Theva AP tape they are 28 kg on each meter at 1.5 and 33 kg at 2.0, over 9,760 m.
6. **The sizing rule.** The tables carry the tape's lowest value over the angles. The field's real direction would allow 5% less tape in the carried row.

### What round 45 has that this round changes

- **Its fault table at 1.5 and 2.0 was not driven at those margins' own bounce.** Its run scales the push-back curve for a larger margin but keeps the stiffness, the carrier spring and the magnets' mass of the 1.25 design. So "walls waving at the bounce's own length" and "the load swinging at the bounce's own frequency" were off the true resonance at 1.5 and 2.0. With each margin's own magnets (Theva AP, 0.5 m high) the case with no dampers is lost at 1.5, where round 45 has 50.5 mm, and goes past the greatest push at 2.0, where round 45 has 30.0 mm. The cases that are not resonant agree with round 45.
- **Its row of 1,068 kg has the rest of the sled's magnets at 1.25.** With them at 1.5 as well, tape A's sled is 9,130 t and its launch 169.0 minutes, not 9,094 t and 168.3 minutes.
- **Its heat and drag at 1.5 were those of the 1.25 design.** At 1.5 they are 13 K a pass and 48 K a launch, and 161 kN. Round 45 printed 14 K, 46 K and 161 kN. The difference is small.
- **Its low-speed figures with rails of 1,000 mm2 were a formula.** By a run they are lower: 13 K a pass at 80 m/s and 10 K at 100 m/s for its magnets, where it has 19 K and 14 K (Part L).

## How this round was done

**The tapes.** One module, `tools/tapes_measured.py`, holds every dataset of the Robinson database and the figures read from two papers and the maker's slides. Any tool can ask it for the critical current of a tape at a temperature, a field and an angle, and it says whether the answer is measured. Its checks are in `partTAPE_checks.txt`: none failed, and all of the brief's figures were reproduced.

**The magnets.** Round 42's `design()` as it stands, with its margin set for the call, and the tape handed to it as a function of field. The ladder at the release, the heat and the drag are round 45's second method, called for each layout. The fault runs are round 45's `e_run()`, with each layout's own magnets and its own push-back curve put in place of round 45's for the call. The hydrogen is round 45's `heat_in()`. Every launch is a run of `lsm_simulation.py`.

**The checks of this round's tool** (`partCHK_checks.txt`, 9 of 9 pass).

| Check | Result |
|---|---|
| Round 45's own row, made again with a fresh launch | 1,068 kg on each meter, 10.9 T, 9,094 t, 168.3 min: the same |
| Round 45's `heat_for()` for rails of 1,000 mm2 against this tool's layout | 13.03 and 14.02 K a pass, 45.63 and 45.51 K a launch, 160,711 N: the same to all digits |
| The field in the winding as a vector against round 42's `magnet_peak()` | 9.7212 T in both |
| Where the largest field is | at the winding's inner edge, half way through its thickness, 87 degrees from the tape's normal |
| The field at the middle of the winding's wide faces against a lone bar by hand (M8) | 5.0 to 6.8 T at 22 to 36 degrees from the normal; a lone bar has 5.43 T at 0 degrees |
| Round 45's wall | 13.4 mm and 27.9 kg/m: the same |
| Round 45's hydrogen, case c | 0.044 t and 1.75 t: the same |
| Round 45's `e_run()` with this tool's curve and design put in for round 42's design | 43.4, 34.1 and 24.5 mm at 1.25, 1.5 and 2.0: the same; 36.4 mm with waving walls at 1.5: the same |
| Round 42's two tapes against the module | tape A's and tape B's points at 5 and 8 T are the module's Shanghai Superconductor and Faraday Factory samples, to 0.1 A |

## The tape: what is measured, on which sample

Log: `runs/round50_logs/partTAPE_checks.txt` (the checks) and `partTAPE_best.txt` (the comparison). Tool: `tools/tapes_measured.py`. Lookups, with every quoted figure and how each figure was read from its plot: `runs/round50_logs/lookup_tapes.md`. All of it is MEASURED data, by others, unless a line says otherwise.

Angles in this report are the database's: 0 degrees is the field across the tape, along the normal of its wide face. 90 degrees is the field along its face. The two papers count the other way.

### 1. Paul's Theva data is the Robinson database's dataset

The folder `Superconductors\Theva_data` holds 52 spreadsheet and text files. All 52 have the MD5 sums that figshare records for the dataset "Critical current characterisation of THEVA Pro-Line Advanced Pinning 2G HTS superconducting wire" (Pantoja and Strickland, 2024, DOI 10.6084/m9.figshare.25893079.v2, published 26 May 2024) [2]. So yes: it is from the Robinson Research Institute's wire database at Victoria University of Wellington [1].

The sample, in its own description's words: "THEVA Pro-Line Advanced Pinning 2G HTS Wire, 2.5 cm length, 6 mm width, laser patterned to a 0.5 mm x 5 mm bridge. Internal sample designation: THV202. Manufacturer sample designation: TPL4622-AP, ID 230044." Made November 2023, measured April and May 2024. Temperatures from 12.5 K to 85 K over a full sweep of angles (single points at 11.5 and 12 K), fields from 0 to 8 T, angles from 0 to 240 degrees. **Nothing is above 8 T.**

**The repository's own Theva files are this same sample.** The two files `data/THEVA_Pro-Line_Advanced_Pinning_2G_HTS_70K_Field_Dependence.csv` and `..._77.5K_...csv` are rows of this dataset, to the last digit (80 of 80 rows each). So is `data/THEVA_Robinson_70K_angle_dependence.csv`. The fourth file, `THEVA_ProLine_TPL4420c_Robinson_2019_...csv`, is another sample: the Pro-Line tape of 2019 with no artificial pinning.

### 2. The brief's figures, done again from the files

Every figure the brief quotes from the book session was worked again from the dataset files. **All of them agree.** None differs.

| At 20 K, A/cm | No field | 1 T | 3 T | 5 T | 7 T | 8 T |
|---|---|---|---|---|---|---|
| Theva AP, lowest over the angles | 4,307 | 2,964 | 2,001 | 1,540 | 1,248 | 1,142 |
| Theva AP, field across the tape | 4,310 | 3,056 | 2,142 | 1,714 | 1,416 | 1,300 |
| Theva AP, highest over the angles | 4,319 | 3,843 | 3,200 | 2,916 | | 2,643 |
| SuperPower HM, lowest | 5,213 | 4,144 | 2,858 | 2,060 | | 1,217 |
| SuperPower HM, field across the tape | 5,225 | 4,368 | 3,070 | 2,332 | | 1,555 |
| SuperPower HM, highest | 5,225 | 4,933 | 4,550 | 4,408 | | 4,293 |

Three things to know about them.

- **The Theva tape's worst direction is not across the tape.** Its lowest value at 20 K is at 30 to 40 degrees, and its highest at 118 degrees. That is the tilt of its crystal, 30 degrees from the tape's normal, which Senatore and others describe for Theva tapes [3].
- **The same point is measured more than once.** Each dataset has a sweep of the temperature, a sweep of the field and a sweep of the angle, on different days. With no field the Theva sample at 20 K has 4,313 A/cm in one and 4,307 in another. The brief's table with no field is the temperature sweep, and each of its thirty figures is a row of a dataset. The module holds the mean of the repeats. For the Eastsuper sample the two differ by up to 6% (474 and 502 A/cm at 77.5 K).
- **The SuperPower HM bridge is 0.5 mm wide.** Its description says so, and its current for a centimeter is 20.000 times its bridge current in every row. Its sample: SP108, the maker's SCS4050-HM M3-1477-8 0104, made September 2022, measured December 2023 to January 2024 [7].

SuperPower HM over Theva AP, lowest over the angles: at 20 K 1.40, 1.43, 1.34 and 1.07 at 1, 3, 5 and 8 T. At 30 K 1.21, 1.07, 0.93 and 0.76. At 40 K 0.75, 0.59, 0.55 and 0.56. At 70 K 0.41, 0.40, 0.49 and 0.62. So the brief's reading stands: SuperPower HM leads at 20 K, by less and less as the field rises, and the Theva AP tape leads from 30 K and 5 T upward.

### 3. The database, and the best measured tape

The database has 24 datasets, as Paul's list has them. I confirmed the list from the site's own index and downloaded each dataset's description and its file of all data points, as single files (not the archives of raw curves). All 48 files match figshare's checksums. Each dataset is one sample of one tape. The datasets are licensed CC BY 4.0, by the database's own statement, so a reduced copy of all 24 is now in `data/tapes_measured/` with their citations. Twenty are coated-conductor tapes. The other four are two BSCCO wires, a Bi-2212 tape and a film on a sapphire wafer, which are kept but not ranked.

| Tape (key in the module) | Published | Sample; made | Measured width | T, K | B to |
|---|---|---|---|---|---|
| Eastsuper MF (`eastsuper_mf`) | 12 Oct 2025 | ESC006, MF07-070-1-U2; July 2025 | 1 mm bridge of 4 mm | 20 to 85 | 8 T |
| SuperPower HM (`superpower_hm`) | 3 Oct 2025 | SP108, SCS4050-HM M3-1477-8 0104; Sept 2022 | 0.5 mm of 4 mm | 20 to 85 | 8 T |
| THEVA Pro-Line Advanced Pinning (`theva_ap`) | 26 May 2024 | THV202, TPL4622-AP; Nov 2023 | 0.5 mm of 6 mm | 12.5 to 85 | 8 T |
| Shanghai Creative SCST-W12 (`scst_w12`) | 31 July 2023 | SCS005, RT4009; not given | 0.5 mm of 12 mm | 20 to 80 | 8 T |
| Faraday Factory Japan YBCO (`faraday_ybco`) | 23 July 2023 | FDY003, #1043-N1; not given (measured Sept to Oct 2022) | 0.5 mm of 4 mm | 20 to 85 | 8 T |
| Shanghai Superconductor, high field low temperature (`shanghai_hflt`) | 21 Feb 2022 | SHS112; not given | 0.5 mm of 4 mm | 15 to 90 | 8 T |
| Shanghai Superconductor, low field high temperature (`shanghai_lfht`) | 21 Feb 2022 | SHS111; not given | 0.5 mm of 4 mm | 15 to 90 | 8 T |
| Fujikura FYSC (`fujikura_fysc`) | 29 Oct 2021 | FK094, FYSC-S12 21-0028 | 0.5 mm of 12 mm | 15 to 85 | 8 T |
| Fujikura FESC (`fujikura_fesc`) | 18 Aug 2021 | FK088, FESC-S12 21-0029 | 0.5 mm of 12 mm | 20 to 85 | 8 T (7 T at 20 K) |
| SuperPower Advanced Pinning (`superpower_ap`) | 2 Mar 2021 | SP066, SCS12050-AP M3-1386-3 | 1 mm of 12 mm | 15 to 85 | 8 T |
| SuperOx YBCO (`superox_ybco`) | 4 Feb 2021 | SOX021, #477-R | 1 mm of 4 mm | 15 to 85 | 8 T |
| SuperOx GdBCO (`superox_gdbco`) | 4 Feb 2021 | SOX005 (measured 2018) | 4 mm, whole tape | 15 to 90 | 7 T |
| Samri, THEVA Pro-Line 2019, AMSC 8502, 8700 and 8702, SuNAM SAN and HAN, STI Conductus | 2016 to 2019 | see the lookup file | whole tape or insert | | 7 or 8 T |
| Not tapes: Sumitomo DI-BSCCO, InnoST 1G, Nexans Bi-2212, Ceraco film on sapphire | 2016 to 2023 | see the lookup file | | | |

The full table, with each dataset's citation, is in `lookup_tapes.md` (block T2) and in `data/tapes_measured/index.json`. Three things were left out of the copies: rows with no current, the Eastsuper sweeps that its own authors made by interpolation (all of 25 K and 82.5 K and half of the fields from 20 to 55 K), and the points that two early datasets list as bad.

**The best measured tape at each point** (lowest over the angles, A/cm; all MEASURED, each on its one sample):

| | Best | Second | Third | Theva AP | Theva AP over the best |
|---|---|---|---|---|---|
| 20 K, 1 T | Faraday Factory 6,181 | Eastsuper MF 5,027 | SuperPower HM 4,144 | 2,964 | 0.48 |
| 20 K, 3 T | Faraday Factory 3,820 | Eastsuper MF 3,523 | SuperPower HM 2,858 | 2,001 | 0.52 |
| 20 K, 5 T | Faraday Factory 3,002 | Eastsuper MF 2,803 | SuperPower HM 2,060 | 1,540 | 0.51 |
| 20 K, 8 T | Faraday Factory 2,277 | Eastsuper MF 1,865 | SuperPower HM 1,217 | 1,142 | 0.50 |
| 30 K, 1 T | Faraday Factory 4,103 | Eastsuper MF 3,313 | SuperPower HM 2,502 | 2,061 | 0.50 |
| 30 K, 5 T | Faraday Factory 2,035 | Eastsuper MF 1,541 | Fujikura FESC 1,162 | 1,042 | 0.51 |
| 30 K, 8 T | Faraday Factory 1,548 | Eastsuper MF 991 | Fujikura FESC 892 | 762 | 0.49 |
| 40 K, 3 T | Faraday Factory 1,694 | Eastsuper MF 1,076 | Theva AP 915 | 915 | 0.54 |
| 50 K, 3 T | Faraday Factory 1,048 | Eastsuper MF 592 | Theva AP 587 | 587 | 0.56 |
| 65 K, 0.5 T | SCST-W12 785 | Faraday Factory 728 | Fujikura FYSC 686 | 497 | 0.63 |
| 65 K, 2 T | Faraday Factory 413 | SCST-W12 326 | Fujikura FYSC 300 | 281 | 0.68 |
| 70 K, 0.5 T | SCST-W12 529 | Fujikura FYSC 477 | Faraday Factory 415 | 324 | 0.61 |
| 70 K, 2 T | Faraday Factory 230 | SCST-W12 215 | Fujikura FYSC 195 | 173 | 0.75 |
| 77.5 K, 0.1 T | Fujikura FYSC 473 | SCST-W12 447 | SuNAM HAN 388 | 235 | 0.50 |
| 77.5 K, 0.5 T | SCST-W12 224 | Fujikura FYSC 214 | Shanghai HFLT 160 | 123 | 0.55 |
| 77.5 K, 2 T | SCST-W12 84 | Shanghai HFLT 76 | Fujikura FYSC 66 | 54 | 0.64 |

The whole table, at every point the task names and in three directions (lowest, across the tape, along the tape), is `partTAPE_best.txt`.

**What it says.**

- **For a winding at 20 to 50 K the Faraday Factory sample is the best measured tape at every field and in every direction.** At 20 K it carries twice what the Theva AP sample carries at its worst angle, and with the field along the tape five times as much (7,401 against 1,438 A/cm at 8 T).
- **For a winding in nitrogen at low field** the best are the SCST-W12 and Fujikura FYSC samples below about 1 T, and the Faraday Factory sample above it. The Theva AP sample has 0.5 to 0.75 of the best there.
- **The Theva AP sample is nowhere the best,** by the current on a centimeter of width. It is in the first five from 30 K up at 3 T and more, because its current depends little on the field's direction.

**Three cautions before any of that is used.**

- **One sample each.** Senatore and others quote a spread of 30% between batches at 20 K and 20 T for a given 77 K current [3]. The Faraday Factory sample of the database is far above another tape of the same maker that was measured elsewhere. The Faraday Factory tape of Babouche and others carries 735 A/cm at 20 K and 7.5 T across the tape, by that paper's model [4]. The database's sample carries 2,400 there [8]. That paper says its tape was not the maker's best. So "the best measured tape" is the best sample that happens to be in the database.
- **Width, not thickness.** The comparison is by the current on a centimeter of width. The tapes differ in thickness (30 to 100 um of substrate, 5 to 40 um of copper on each face in the two papers' tables). The sizing tools give every tape the same 0.08 mm. A thinner tape would pack more turns into the same winding, and that is not counted.
- **Up to 8 T only.** Beyond it, see the next item.

### 4. Above 8 T: two papers and the maker's slides

Round 45's magnets are at 10 to 11 T. No dataset of the database goes there. Three sources do, all near 20 K (and at 4.2 K).

**The independent measurement: Senatore, Bonura and Bagni 2024 [3].** The University of Geneva measured full-width tapes at 4.2 K and 20 K up to 19 T. One is a Theva tape with artificial pinning, SE-003: GdBCO 3 um with Gd2O3 and BHO particles, 40 um of Hastelloy, 2 x 10 um of copper, 340 A/cm at 77 K, received at the end of 2021. I read its Figure 3(d) from the figure's image, marker by marker (one pixel is 0.5% in current), and checked the reading on the two values the text states: 304 A/cm read where the text has 300 (20 K, 18 T), and 894 where it has 880 (4.2 K).

| SE-003 at 20 K, A/cm | 5 T | 6 T | 7 T | 8 T | 9 T | 10 T | 12 T | 14 T | 16 T | 18 T | 19 T |
|---|---|---|---|---|---|---|---|---|---|---|---|
| Field across the tape (measured) | 815 | 743 | 682 | 636 | 598 | 557 | 492 | 437 | 392 | 352 | 350 |
| Lowest over the angles (the paper's fit of its angles) | | | | | 438 | 427 | 398 | 362 | 334 | 304 | |
| Paul's sample, field across the tape (measured) | 1,714 | | 1,416 | 1,300 | | | | | | | |
| Paul's sample over SE-003 | 2.10 | | 2.08 | 2.05 | | | | | | | |

(The 5 T value is from the paper's Figure 9(b); the two figures agree at 6, 7 and 8 T to 0.4%.)

**Paul's sample carries twice what SE-003 carries.** They are two years apart. But the two fall with field in the same way where both exist: from 5 T to 8 T the current falls to 0.759 of itself in Paul's sample and to 0.780 in SE-003. So the paper is not a measure of how much Paul's tape carries. It is a measure of how fast a Theva tape with artificial pinning loses current as the field rises from 8 T to 19 T: to 0.876 at 10 T, 0.774 at 12 T, 0.687 at 14 T and 0.553 at 18 T.

Other things read in the paper: the highest current over the lowest at 20 K is 3.2 at 10 T, 3.6 at 14 T and 4.2 at 18 T (its Table 2). From its Figure 5(b), at 12 T and 20 K, the fitted curve runs from 1,331 A/cm with the field along the crystal's planes down to 398 A/cm across them, a ratio of 3.3. The lowest value in Figure 3(d) at 12 T is 398 as well. The paper's angles follow Hilton's form with a sharpness of 1.74 (derivation M5).

**The maker's slides [5][6].** The slide of October 2023 (slide 5) plots the engineering current density of the tape with artificial pinning against field at six temperatures, for a tape 70 um thick in all, "B || c". I read the plot from its image (one pixel is 2%), and checked the reading on the three values the slide states for 4.2 K: 2,960, 2,053 and 1,557 A/mm2 read where the text has 3,000, 2,000 and 1,550.

| 20 K, A/mm2 on 70 um | 5 T | 7 T | 8 T | 10 T | 12 T | 14 T | 16 T | 18 T | 20 T | 25 T | 30 T |
|---|---|---|---|---|---|---|---|---|---|---|---|
| The maker's curve, October 2023, as read | 2,335 | 1,954 | 1,806 | 1,620 | 1,424 | 1,303 | 1,204 | 1,113 | 969 | 780 | 627 |
| The maker's curve, March 2023, as read | | | | 1,610 | 1,456 | 1,317 | 1,221 | 1,118 | 984 | 784 | 636 |
| Paul's sample, field across the tape | 2,449 | 2,023 | 1,858 | | | | | | | | |
| Paul's sample, lowest over the angles | 2,199 | 1,783 | 1,631 | | | | | | | | |
| SE-003, field across the tape, on its own 60 um | 1,358 | 1,137 | 1,060 | 928 | 820 | 728 | 653 | 587 | | | |

(Paul's sample is put on 70 um here. Its own thickness is not in its dataset. ASSUMED.)

Four findings.

- **The hand check of the brief stands.** 1,714 and 1,300 A/cm are 2,449 and 1,858 A/mm2 on 70 um. The slide's curve reads 2,335 and 1,806 there. So the curve lies 5% and 3% under Paul's sample with the field across the tape. It lies 6% and 11% over the sample's lowest value. The slide labels its curve "B || c", which for a Theva tape is the lowest direction and not the field across the tape. Either way, **Paul's sample sits on the maker's curve to within about a tenth, and at twice the paper's tape.** Where all three can be compared, Paul's sample is by the maker's figures.
- **The 20 K curve did not change between March and October 2023.** The two slides plot the same points, within the reading. What rose is the 4.2 K series (2,330 to 2,960 A/mm2 at 10 T) and the words: "700 - 800 A/mm2" at 20 K and 20 T in March, "800 - 900" in October. The plotted point at 20 T reads 970 to 985 in both, above both texts. I use the plotted curve, because only it gives the fall with field. At 20 T the text's figure would be 7 to 17% lower.
- **The maker's fall and the paper's fall are close.** From 8 T the maker's curve falls to 0.880 at 10 T, 0.789 at 12 T and 0.717 at 14 T. The paper's tape falls to 0.876, 0.774 and 0.687. They differ by 0.5% at 10 T and 4% at 14 T. So for a winding at 9 to 12 T it hardly matters which of the two carries Paul's data on.
- **The slide's inset is an earlier tape.** It plots the current against the angle at 20 K and 8 T (read from the page's vector paths, so exactly): 1,107 A/cm at 0 degrees and 957 at the lowest, where Paul's sample has 1,300 and 1,142. Its "x 2" over the standard tape is 1.96. The low-field part of the slide's main curve has points at 4 and 6 T, which the database's dataset does not have, so it is not Paul's dataset either.

**How the module carries a tape above 8 T** (derivation M2). The sample's own measured value at 8 T, at each angle, times the fall of a published curve from 8 T. Two versions:

- `design`: the maker's 20 K curve of October 2023. This is the design value by Paul's ruling of 16 December.
- `lower`: the fall that the independent laboratory measured on SE-003 with the field across the tape.

For both, what is MEASURED on Paul's sample is everything up to 8 T and the dependence on the angle at 8 T. What is measured on ANOTHER sample is the fall from 8 T to the winding's field. What is ASSUMED is that the fall is the same at every angle, and that the 20 K curve holds from 17.5 to 22.5 K. Nothing carries the tape above 8 T at any other temperature: the module gives no value there, and a tool that wants one has to ask for the assumed slope by name.

| Theva AP at 20 K, lowest over the angles, A/cm | 8 T | 9 T | 10 T | 12 T | 15 T |
|---|---|---|---|---|---|
| `design` (the maker's curve) | 1,142 measured | 1,068 | 1,005 | 901 | 783 |
| `lower` (the paper's fall) | 1,142 measured | 1,073 | 1,000 | 883 | 737 |
| The paper's tape itself (SE-003, its fit) | | 438 | 427 | 398 | |

### 5. The SuperPower HM tape above 8 T: Babouche and others 2026

The paper [4] measured three tapes of 2023, 4 mm wide, at Geneva (full width, 4.2 to 40 K, to 19 T, five angles) and at Tohoku (microbridges, 5 to 55 K, to 24 T, over the angles). Its Table 1, read from the page, has 136 A, 268 A and 120 A on 4 mm at 20 K and 19 T with the field across the tape, for the Shanghai Superconductor, SuperPower and Faraday Factory tapes. At 77 K with no field it has 171 A, 59 A and 169 A. The SuperPower tape is M3-1477-8 0508, the HM grade. The database's sample is M3-1477-8 0104: the same batch number, another piece.

**What its Table 3 is, and is not.** The brief has Table 3 as the scaling parameters that give Ic(B, angle, T). It is less than that. Table 3 has the model's parameters at two points: 20 K and 7.5 T, and 5 K and 14 T. Table 2 has them at 20 K and 19 T and at 55 K and 10 T, for two of the tapes. The parameters against field and temperature are plotted in the paper's Figures 8 to 10, which I did not read. So the model in the module is the paper's own equations with the tabulated parameters, joined by a straight line in the field between 7.5 and 19 T at 20 K, which is how the paper joins its own points. It gives nothing at other temperatures.

**The check against Table 1.** The model at 20 K and 19 T across the tape gives 312 A for the SuperPower tape and 152 A for the Shanghai Superconductor tape, on 4 mm. Table 1 has 268 A and 136 A. So the model is 16% and 12% above the paper's own table. The reason is in the paper. The model is fitted to the Tohoku microbridges as a share of each piece's own 77 K current, and Table 1 is the Geneva full-width measurement. The paper gives the mean difference between the two at 20 K as 12% and 7% for these tapes. For the Faraday Factory tape the tables have parameters at 7.5 T only, so the 120 A at 19 T cannot be checked.

**Against the database's sample.** At 20 K and 7.5 T the model, times the paper's 77 K current, gives 1,964 A/cm across the tape, where the database's sample has 1,662. The model is 18% above it at 0 degrees, 21% at 30 degrees, 16% at 60 degrees and 4% under at 90 degrees. Part of that is the 12% above, and the rest is one piece against another.

**So the module uses the model as a ratio only:** the database sample's value at 8 T, at each angle, times the model's fall from 8 T at that angle. That gives 640 A/cm at 19 T across the tape, where the paper measured 670 A/cm on its piece. Lowest over the angles: 1,032 A/cm at 10 T, 858 at 12 T, 620 at 15 T.

**At 77 K** the paper has the SuperPower tape as the weakest of its three, 59 A on 4 mm against 171 and 169. It says why: "This tape is from the 'HM' grade, which is optimized for low temperature (T < 20 K) and high magnetic field applications (B > 10 T)". The database's sample says the same: 176 A/cm at 77.5 K with no field against 381 for Theva AP and 585 for Faraday Factory, and 32 A/cm at 1 T. It is a tape for hydrogen and not for nitrogen.

### 6. Which tape for the sled's magnets, on measured data

The sled's windings are at 20 K. Their largest field is 8 to 12 T, along the tape's face, and they have 5 to 8 T across the tape on their wide faces (Part A item 4). On the measured data:

| At 20 K, A/cm | Theva AP | SuperPower HM | Faraday Factory | SuperPower HM over Theva AP | Faraday Factory over Theva AP |
|---|---|---|---|---|---|
| Lowest over the angles, 5 T | 1,540 | 2,060 | 3,002 | 1.34 | 1.95 |
| Lowest over the angles, 8 T | 1,142 | 1,217 | 2,277 | 1.07 | 1.99 |
| Field across the tape, 8 T | 1,300 | 1,555 | 2,302 | 1.20 | 1.77 |
| Field along the tape, 8 T | 1,438 | 4,143 | 7,401 | 2.88 | 5.15 |
| Lowest, 10 T (beyond the data, `design`) | 1,005 | 1,032 | 1,993 | 1.03 | 1.98 |
| Lowest, 12 T (beyond the data, `design`) | 901 | 858 | 1,742 | 0.95 | 1.93 |

- **The Faraday Factory sample is the better one, by a factor of two,** at every field and angle the sled's windings see. Part A has what that does to the magnets.
- **SuperPower HM against Theva AP is close.** At the worst angle SuperPower HM leads by 34% at 5 T and 7% at 8 T, and by the published falls the two cross near 11 T. With the field's real direction in the winding SuperPower HM gains more than Theva AP does, because it carries three times as much along the tape (Part A).
- **Above 30 K the order turns over.** The Theva AP tape holds its current better as it warms than SuperPower HM does.

## Part A. The table: margins of 1.5 to 2.0 on the Theva AP tape

Log: `partA_margin_table.txt`, `partA.json`. The magnets are round 42's sizing (FORMULA M7) on MEASURED tape data. The ladder at the release is SIM (round 45's second method). The strands' eddy heat and the wall are FORMULA (round 45's L4 and L5, M10). Every launch is SIM.

### 1. What is in every row

Round 45's changes: cables of 0.1 mm strands, rails of 1,000 mm2, rungs of 50 mm2 every 25 mm, glass walls sized against buckling, 50 mm of room, the heat and the drag of the whole sled. The tape works at half of its limit and fills half of its winding. The rest of the sled's magnets are sized on the same tape at the same margin. Round 45 left those at round 42's 1.25.

Columns: MA-turns in one winding. The largest field in the winding. Whether that field is inside what was measured on the tape's own sample (8 T). Kilometers of 12 mm tape under the spacecraft. Magnets on each meter under the spacecraft. The thickness of each glass wall. The track on each meter of ring (cables, potting, walls; the foot, the seats and the joints are NOT SIZED). The loaded sled and the launch. Where the magnets ride at the release. The rail's current (root mean square). The drag of the whole sled at the release. The hottest cable's warming in one pass and in a launch.

### 2. For comparison: round 45's two tapes

As round 45's tool has them: two walls, magnets 0.5 m high, a margin of 1.5.

| | MA-turns | Field | Tape | Magnets | Wall | Track | Loaded sled | Launch | Rides | Rail | Drag | Pass | Launch |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Round 45's own row: tape A, the rest of the sled at 1.25 | 1.38 | 10.9 T | 13,060 km | 1,068 kg/m | 13.5 mm | 48 kg/m | 9,094 t | 168.3 min | 34.0 mm | 179 kA | 161 kN | 13.3 K | 47.7 K |
| Tape A, the rest of the sled at 1.5 as well | 1.38 | 10.9 T | 13,060 km | 1,068 kg/m | 13.5 mm | 48 kg/m | 9,130 t | 169.0 min | 34.0 mm | 179 kA | 159 kN | 13.2 K | 48.1 K |
| Tape B | 1.09 | 11.0 T | 5,384 km | 440 kg/m | 13.3 mm | 48 kg/m | 8,819 t | 163.2 min | 35.0 mm | 178 kA | 152 kN | 12.8 K | 44.8 K |

The first row is the check: it is round 45's 1,068 kg, 10.9 T, 9,094 t and 168.3 minutes, made again with a fresh launch. Tape B with the doubled rails was not run in round 45; it is the third row. Tapes A and B are round 42's tables: database points to 8 T and one point at 19 T from another sample.

### 3. The Theva AP tape at 20 K

Sized on the tape's lowest value over the angles, which is the safe figure. Beyond 8 T the tape is carried on with the maker's curve of October 2023 ("design").

| Layout, margin | MA-turns | Field | Inside 8 T | Tape | Magnets | Wall | Track | Loaded sled | Launch | Rides | Rail | Drag | Pass | Launch |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 2 walls, 0.5 m, 1.5 | 1.21 | 10.6 T | no | 8,357 km | 684 kg/m | 13.4 mm | 48 kg/m | 9,018 t | 166.9 min | 34.2 mm | 177 kA | 156 kN | 12.8 K | 46.6 K |
| 2 walls, 0.5 m, 1.75 | 1.37 | 11.5 T | no | 9,845 km | 805 kg/m | 13.4 mm | 48 kg/m | 9,081 t | 168.1 min | 28.3 mm | 161 kA | 161 kN | 13.5 K | 50.3 K |
| 2 walls, 0.5 m, 2.0 | 1.53 | 12.4 T | no | 11,503 km | 941 kg/m | 13.4 mm | 48 kg/m | 9,146 t | 169.3 min | 24.3 mm | 149 kA | 170 kN | 14.5 K | 54.9 K |
| 2 walls, 0.8 m, 1.5 | 0.87 | 8.3 T | no | 5,638 km | 461 kg/m | 15.5 mm | 68 kg/m | 8,931 t | 165.3 min | 67.9 mm | 229 kA | 180 kN | 15.6 K | 48.7 K |
| 2 walls, 0.8 m, 1.75 | 0.95 | 8.7 T | no | 6,343 km | 519 kg/m | 15.5 mm | 68 kg/m | 8,973 t | 166.1 min | 56.9 mm | 209 kA | 170 kN | 14.2 K | 45.4 K |
| **2 walls, 0.8 m, 2.0 (carried)** | 1.04 | 9.1 T | no | 7,040 km | 576 kg/m | 15.5 mm | 68 kg/m | 9,015 t | 166.8 min | 48.8 mm | 194 kA | 166 kN | 13.3 K | 43.6 K |
| 2 walls, 1.0 m, 1.5 | 0.81 | 8.0 T | yes | 5,392 km | 441 kg/m | 16.8 mm | 83 kg/m | 8,914 t | 165.0 min | 95.9 mm | 258 kA | 221 kN | 18.6 K | 56.7 K |
| 2 walls, 1.0 m, 1.75 | 0.89 | 8.3 T | no | 6,020 km | 492 kg/m | 16.8 mm | 83 kg/m | 8,953 t | 165.7 min | 81.9 mm | 239 kA | 205 kN | 16.9 K | 52.2 K |
| 2 walls, 1.0 m, 2.0 | 0.96 | 8.6 T | no | 6,629 km | 542 kg/m | 16.8 mm | 84 kg/m | 8,991 t | 166.4 min | 71.2 mm | 224 kA | 194 kN | 15.6 K | 49.1 K |
| 4 walls, 0.5 m, 1.5 | 0.75 | 8.1 T | no | 9,037 km | 739 kg/m | 10.6 mm | 85 kg/m | 9,129 t | 169.0 min | 35.4 mm | 127 kA | 156 kN | 6.7 K | 23.0 K |
| 4 walls, 0.5 m, 1.75 | 0.83 | 8.6 T | no | 10,301 km | 843 kg/m | 10.6 mm | 85 kg/m | 9,196 t | 170.2 min | 29.3 mm | 115 kA | 160 kN | 6.6 K | 24.6 K |
| 4 walls, 0.5 m, 2.0 | 0.91 | 9.0 T | no | 11,587 km | 948 kg/m | 10.6 mm | 85 kg/m | 9,262 t | 171.4 min | 25.1 mm | 107 kA | 168 kN | 7.1 K | 26.7 K |
| 4 walls, 0.8 m, 1.5 | 0.58 | 6.9 T | yes | 6,767 km | 553 kg/m | 12.3 mm | 118 kg/m | 9,043 t | 167.4 min | 71.2 mm | 165 kA | 185 kN | 8.2 K | 25.7 K |
| 4 walls, 0.8 m, 1.75 | 0.64 | 7.1 T | yes | 7,572 km | 619 kg/m | 12.3 mm | 118 kg/m | 9,096 t | 168.4 min | 60.2 mm | 152 kA | 175 kN | 7.5 K | 23.9 K |
| 4 walls, 0.8 m, 2.0 | 0.69 | 7.4 T | yes | 8,368 km | 684 kg/m | 12.3 mm | 118 kg/m | 9,148 t | 169.3 min | 52.0 mm | 141 kA | 170 kN | 7.1 K | 22.9 K |

The rows for magnets 1.0 m high are an addition to the brief's list, as one more way into the measured 8 T with two walls.

**What the table shows.**

- **Every layout on this tape is lighter than round 45's row.** Even the heaviest, four walls at 2.0, has 948 kg on each meter against 1,068 kg.
- **Taller magnets are the cheap way to a larger margin.** At 2.0 the magnets are 941 kg on a meter at 0.5 m, 576 kg at 0.8 m and 542 kg at 1.0 m. The field falls from 12.4 T to 9.1 T and 8.6 T.
- **Taller magnets load the ladder harder.** They ride further off the middle line and drive more current in the rails for the same load: 149 kA at 0.5 m, 194 kA at 0.8 m, 224 kA at 1.0 m, at 2.0. The drag and the hottest cable follow. At 0.8 m and 2.0 the ladder is no hotter than round 45's (44 K in a launch against 48 K). At 1.0 m it is.
- **Taller magnets cost track.** The wall is taller and has to be thicker against buckling: 68 kg on each meter of ring at 0.8 m and 83 kg at 1.0 m, against 48 kg. On the whole ring, 20 kg more track makes the ring 5,167 Mt in place of 5,159 Mt for a 12,000 kg/m casing (FORMULA, round 37's ring sizing).
- **Only four walls with 0.8 m magnets, or 1.0 m magnets at 1.5, stay inside the measured 8 T.** Four walls halve the current in each rail and the ladder's heat, and put 118 kg of track on each meter of ring.
- **A larger margin lowers the ladder's current.** From 1.5 to 2.0 the rail current falls by 13 to 16% in every layout. At 0.5 m the hottest cable in a launch still rises with the margin (47 K to 55 K), because the stronger magnets heat the strands more. At 0.8 m it falls (49 K to 44 K).

**The same rows with the independent paper's fall in place of the maker's curve** ("lower"). Magnets on each meter at 1.5, 1.75 and 2.0: 691, 823 and 978 kg at 0.5 m. 461, 517 and 574 kg at 0.8 m. 492 and 541 kg at 1.0 m for 1.75 and 2.0. 739, 840 and 943 kg for four walls at 0.5 m. So the choice of source moves the 0.8 m rows by less than half a percent and the 0.5 m rows by 1 to 4%. Above 8 T the two sources are close because both are a fall of 7 to 25% from the sample's own measured 8 T value.

**The ladder's own field on the tape** (FORMULA M11). At the release each rail of the carried layout carries 210 kA at its peak, 86 mm from the nearest tape. That adds 0.49 T at the most, so 9.1 T becomes 9.6 T at the worst. The tape's lowest-angle limit is 3% lower there, and the tape works at 0.515 of it in place of 0.50. It is not in the sizing, as in round 45.

### 4. The field's real direction at the tape

FORMULA M8 and M9 on the field calculation of this round's tool, which repeats round 42's own geometry and gives the field as a vector.

**How the tape lies.** A winding is a flat coil in the plane of the wall's face, wound around the axis that points through the wall. A tape bends easily only about its width. So the tape's width lies along that axis, and its face looks toward the middle of the coil. There is no other way to wind it.

**Where the field is, and which way it points.** For the Theva AP winding of 89 mm by 45 mm at 0.5 m and 1.5 (1.21 MA-turns):

| Place in the winding | Field | Angle to the tape's normal |
|---|---|---|
| The inner edge of the upright bar, half way through the thickness (the largest field) | 10.6 T | 87 degrees: along the tape's face |
| The inner edge of a long bar, half way through | 9.8 T | 85 degrees |
| The corner of the inner edge | 9.3 T | 67 degrees |
| The middle of a wide face, long bars | 5.7 to 7.7 T | 20 to 34 degrees: across the tape |
| The middle of the winding | 0.5 to 4 T | |

So the largest field in the winding runs along the tape, where every tape carries the most. The field across the tape is on the wide faces and is a half to three quarters as large. This is the same in any wound coil.

**What that does to the sizing.** The tape's limit with the real direction is the least, over all places in the winding, of its current at that place's field and angle. Both signs of the angle are taken, since the Theva tape is not the same on the two sides of its normal. Against the safe figure, which is the lowest over all angles at the largest field:

| Layout, margin | Largest field | Where the tape is nearest its limit | Real limit over the safe figure, Theva AP | SuperPower HM | Faraday Factory |
|---|---|---|---|---|---|
| 2 walls, 0.5 m, 1.5 | 10.6 T | 9.3 T at 67 degrees | 1.14 | 1.26 | 1.17 |
| 2 walls, 0.5 m, 2.0 | 12.4 T | 12.0 T at 79 degrees | 1.16 | 1.49 | 1.22 |
| 2 walls, 0.8 m, 1.5 | 8.3 T | 7.7 T at 40 degrees | 1.05 | 1.11 | 1.08 |
| 2 walls, 0.8 m, 2.0 | 9.1 T | 8.3 T at 41 degrees | 1.05 | 1.09 | 1.09 |
| 4 walls, 0.8 m, 2.0 | 7.4 T | 6.9 T at 40 degrees | 1.05 | | |

(The other tapes' columns are for their own windings in the same layouts.)

The Theva AP tape gains the least, because its current depends little on the angle and its worst direction is 40 degrees off the normal, which is what the wide faces have. Sized with the real direction, the Theva AP magnets are:

| Magnets, kg on each meter (field) | 1.5 | 1.75 | 2.0 |
|---|---|---|---|
| 2 walls, 0.5 m | 589 (10.7 T) | 678 (11.5 T) | 774 (12.3 T) |
| 2 walls, 0.8 m | 439 (8.4 T) | 494 (8.8 T) | 547 (9.2 T) |
| 2 walls, 1.0 m | 426 (8.0 T) | 477 (8.4 T) | 525 (8.7 T) |
| 4 walls, 0.5 m | 669 (8.2 T) | 759 (8.7 T) | 848 (9.1 T) |
| 4 walls, 0.8 m | 534 (7.0 T) | 597 (7.2 T) | 657 (7.5 T) |

That is 14 to 18% less at 0.5 m and 3 to 5% less at 0.8 m and 1.0 m. The lighter winding is smaller, so its field is a little higher. **The tables of this report carry the safe figure.** The difference is small for this tape, and the safe figure does not depend on the winding's details.

### 5. The best measured tape, and SuperPower HM, beside the Theva AP rows

Two walls. Safe sizing. Above 8 T: the Faraday Factory sample is carried on with the fall measured on SuperOx 337-R [3], and SuperPower HM with the model of Babouche and others [4].

| Tape, magnets' height, margin | MA-turns | Field | Tape | Magnets | Loaded sled | Launch | Rides | Rail | Drag | Launch K |
|---|---|---|---|---|---|---|---|---|---|---|
| Faraday Factory, 0.5 m, 1.5 | 1.03 | 11.6 T | 3,960 km | 324 kg/m | 8,799 t | 162.9 min | 35.7 mm | 179 kA | 151 kN | 44.2 K |
| Faraday Factory, 0.5 m, 1.75 | 1.14 | 12.3 T | 4,545 km | 372 kg/m | 8,828 t | 163.4 min | 29.6 mm | 162 kA | 154 kN | 47.2 K |
| Faraday Factory, 0.5 m, 2.0 | 1.25 | 12.8 T | 5,152 km | 421 kg/m | 8,857 t | 163.9 min | 25.3 mm | 150 kA | 161 kN | 51.1 K |
| Faraday Factory, 0.8 m, 1.5 | 0.81 | 10.1 T | 3,005 km | 246 kg/m | 8,763 t | 162.2 min | 71.8 mm | 233 kA | 180 kN | 50.3 K |
| Faraday Factory, 0.8 m, 1.75 | 0.88 | 10.5 T | 3,362 km | 275 kg/m | 8,786 t | 162.6 min | 60.8 mm | 214 kA | 170 kN | 46.7 K |
| Faraday Factory, 0.8 m, 2.0 | 0.95 | 10.8 T | 3,710 km | 303 kg/m | 8,808 t | 163.0 min | 52.7 mm | 199 kA | 164 kN | 44.6 K |
| SuperPower HM, 0.5 m, 1.5 | 1.21 | 10.6 T | 8,294 km | 678 kg/m | 8,940 t | 165.5 min | 34.2 mm | 177 kA | 155 kN | 46.2 K |
| SuperPower HM, 0.5 m, 1.75 | 1.38 | 11.5 T | 10,239 km | 837 kg/m | 9,004 t | 166.6 min | 28.3 mm | 161 kA | 160 kN | 50.0 K |
| SuperPower HM, 0.5 m, 2.0 | 1.60 | 12.6 T | 13,026 km | 1,065 kg/m | 9,083 t | 168.1 min | 24.4 mm | 149 kA | 170 kN | 54.9 K |
| SuperPower HM, 0.8 m, 1.5 | 0.86 | 8.4 T | 5,317 km | 435 kg/m | 8,856 t | 163.9 min | 68.4 mm | 229 kA | 179 kN | 48.7 K |
| SuperPower HM, 0.8 m, 1.75 | 0.95 | 8.8 T | 6,012 km | 492 kg/m | 8,892 t | 164.6 min | 57.3 mm | 210 kA | 169 kN | 45.3 K |
| SuperPower HM, 0.8 m, 2.0 | 1.03 | 9.2 T | 6,713 km | 549 kg/m | 8,927 t | 165.2 min | 49.1 mm | 194 kA | 164 kN | 43.4 K |

All of these fields are beyond the measured 8 T. The ladder's figures hardly depend on the tape: the ladder sees the magnets' ampere-turns, not what they are wound of.

**Side by side in the carried layout** (2 walls, 0.8 m, margin 2.0):

| | Magnets, safe sizing | With the field's real direction | Tape on the whole sled | Magnets on the whole sled | Loaded sled | Launch |
|---|---|---|---|---|---|---|
| Theva AP | 576 kg/m, 9.1 T | 547 kg/m, 9.2 T | 23,700 km | 465 t | 9,015 t | 166.8 min |
| SuperPower HM | 549 kg/m, 9.2 T | 508 kg/m, 9.3 T | 19,200 km | 377 t | 8,927 t | 165.2 min |
| Faraday Factory | 303 kg/m, 10.8 T | 282 kg/m, 11.1 T | 13,100 km | 258 t | 8,808 t | 163.0 min |
| Faraday Factory, with the lower source above 8 T | 329 kg/m, 10.5 T | | | | 8,814 t | 163.1 min |

**Which tape is better for the sled's magnets, and by how much.**

- **The Faraday Factory sample: by a factor of 1.9.** It needs 303 kg of magnets on each meter where the Theva AP tape needs 576 kg, and 13,100 km of tape on the sled in place of 23,700 km. The sled is 207 t lighter (2.3%) and the launch 3.8 minutes shorter. That is on the tape's measured current to 8 T, and on another tape's measured fall from 8 T to 10.8 T (a factor of 0.83). With the weaker fall of the paper's own Faraday Factory tape it is 329 kg.
- **SuperPower HM: by 5% on the safe figure and 7% with the real direction.** It is the better tape at 20 K below about 10 T, most of all with the field along the tape. Along the rest of the sled, at 3 to 4 T, it needs 25 kg on a meter against 33 kg. Above 11 T the Babouche model has it falling faster than Theva AP, and at 0.5 m and 2.0 it is the heavier (1,065 kg against 941 kg).
- **Caution.** These are single samples. The Faraday Factory sample of the database carries three times what the Faraday Factory tape of Babouche and others carries at 20 K and 7.5 T (section 3 of the tape part). The magnets on a meter go as one over the tape's current, so a tape half as good is twice the magnets.

## Part B. The fault table for the carried row

Log: `partB_faults.txt`, `partB.json`. SIM: round 45's `e_run()` (its L8), with each margin's own magnets, stiffness and push-back curve. The dampers are round 45's: 1.33 MN s/m for each meter between the magnets' carriers and the frame, and a spring as stiff as the ladders. At the release, 30 km/s and 12.6 g, 10 seconds each.

**The push-back curves** (SIM, round 45's second method), kN on each meter under the spacecraft, both walls:

| Offset, mm | 0 | 25 | 50 | 75 | 100 | 125 | 150 | 175 | 200 | 225 | 250 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| Theva AP, 0.8 m, margin 1.5 (461 kg/m) | 0 | 1,196 | 2,379 | 3,493 | 4,394 | 4,825 | 4,500 | 3,302 | 1,444 | -583 | -2,247 |
| Theva AP, 0.8 m, margin 2.0 (576 kg/m) | 0 | 1,657 | 3,281 | 4,780 | 5,946 | 6,444 | 5,950 | 4,370 | 1,989 | -614 | -2,812 |
| Theva AP, 0.5 m, margin 2.0 (941 kg/m) | 0 | 3,331 | 5,709 | 6,506 | 5,584 | 3,321 | 431 | -2,283 | -4,180 | -4,987 | -4,791 |

With magnets 0.8 m high the push is greatest at 125 mm and turns the wrong way beyond 220 mm. With 0.5 m it is greatest at 75 mm and turns beyond 155 mm. The taller magnets give a softer and wider spring: 63 MN/m for each meter at the release against 121 MN/m, and a bounce at 5.6 Hz against 7.8 Hz.

**The carried layout: Theva AP, two walls, magnets 0.8 m high.** The largest offset of any carrier from the middle line. "LOST": a carrier went past the end of the curve. "Past the peak": it went beyond the offset of the greatest push and came back.

| Case | Margin 1.5 (peak at 130 mm) | Margin 1.75 (125 mm) | Margin 2.0 (125 mm) |
|---|---|---|---|
| Still walls, steady load | 68.6 mm | 57.3 mm | 49.1 mm |
| Walls waving 3 mm at the bounce's own length | 73.4 mm | 62.4 mm | 54.5 mm |
| The same, no dampers | LOST at 2.75 s | 171.3 mm, past the peak | 148.2 mm, past the peak |
| Walls waving 3 mm, 1 km long | 71.6 mm | 60.3 mm | 52.1 mm |
| The load swinging 3% at the bounce's own frequency | 75.5 mm | 63.2 mm | 54.3 mm |
| The load swinging 10% | 93.2 mm | 77.6 mm | 66.9 mm |
| Walls waving 3 mm and the load swinging 10% | 99.4 mm | 83.3 mm | 72.7 mm |
| A tenth of the magnets lost at the release | 81.3 mm | 67.3 mm | 57.4 mm |
| A fifth of the magnets lost | 100.7 mm | 81.2 mm | 68.7 mm |
| A third of the magnets lost | LOST at 2.13 s | 115.8 mm | 92.7 mm |
| 25 m of ladder open | 70.4 mm | 58.9 mm | 50.5 mm |
| 100 m of ladder open | 76.4 mm | 64.9 mm | 56.6 mm |
| 300 m of ladder open | 93.9 mm | 81.9 mm | 73.0 mm |
| 1 km of ladder open | LOST at 2.05 s | LOST at 2.06 s | LOST at 2.07 s |
| The walls out of line by 10 mm | 73.2 mm | 61.8 mm | 53.5 mm |
| The walls out of line by 30 mm | 83.0 mm | 71.1 mm | 62.5 mm |

"A third of the magnets lost" and "300 m of ladder open" are additions to round 45's list.

**The same tape with magnets 0.5 m high, for comparison** (round 45's layout; the push is greatest at 75 mm):

| Case | Margin 1.5 | Margin 1.75 | Margin 2.0 |
|---|---|---|---|
| Still walls, steady load | 34.2 mm | 28.4 mm | 24.4 mm |
| Walls waving 3 mm at the bounce's own length | 39.8 mm | 34.8 mm | 31.5 mm |
| The same, no dampers | LOST at 1.29 s | 105.1 mm, past the peak | 94.7 mm, past the peak |
| The load swinging 10% | 51.4 mm | 42.6 mm | 36.9 mm |
| Walls waving 3 mm and the load swinging 10% | 60.6 mm | 51.2 mm | 45.8 mm |
| A fifth of the magnets lost | 53.6 mm | 42.0 mm | 35.2 mm |
| A third of the magnets lost | LOST at 2.14 s | 64.1 mm | 49.8 mm |
| 100 m of ladder open | 41.5 mm | 35.4 mm | 31.1 mm |
| 300 m of ladder open | 57.4 mm | 50.3 mm | 45.2 mm |
| 1 km of ladder open | LOST at 2.05 s | LOST at 2.06 s | LOST at 2.06 s |
| The walls out of line by 30 mm | 48.8 mm | 42.5 mm | 38.4 mm |

**What the tables say.**

- **With the dampers, 1.5 holds everything on round 45's list but the kilometer of open ladder.** In its worst case there, a fifth of the magnets lost, the carriers reach 101 mm of the 130 mm where the push is greatest.
- **A third of the magnets lost is what separates the margins.** At 1.5 the sled is lost. At 1.75 it holds with 9 mm left. At 2.0 it holds with 32 mm left. Standing still, a margin m covers the loss of the share 1 - 1/m of the magnets with nothing in hand: a third at 1.5, 43% at 1.75, half at 2.0.
- **No margin holds a kilometer of open ladder,** as in round 45. 300 m is held at every margin. So round 45's rule can be loosened a little: a ladder must never be open over more than about 300 m.
- **The dampers are needed at every margin.** Without them the 3 mm wave at the bounce's own length loses the sled at 1.5 in both layouts, and at 1.75 and 2.0 it throws the carriers past the greatest push. They come back in the run, but that is not a design.
- **The two heights are alike as a share of the room.** At 2.0 the carriers use 0.39 of the way to the greatest push at 0.8 m and 0.33 at 0.5 m when nothing is wrong, and 0.74 and 0.66 with a third of the magnets lost. The taller magnets move twice as far in millimeters. There are 50 mm of room across the wall in both, and this movement is along the wall's height, not across it.

**Where this differs from round 45's table.** Round 45 had 50.5 mm at 1.5 and 30.0 mm at 2.0 with no dampers, and 44.1 and 29.5 mm for the load swinging 10%. Its run scales one push-back curve for the larger margins. It keeps the stiffness, the spring and the magnets' mass of the 1.25 design, and it works out the bounce's frequency from those. So at 1.5 and 2.0 its resonant cases were driven off the true bounce. Here each margin has its own magnets and is driven at its own bounce. The cases that are not resonant agree: a fifth of the magnets lost at 1.5 is 52.2 mm in round 45 and 53.6 mm here.

## Part C. The sled's hydrogen for the carried row

Log: `partC_hydrogen.txt`, `partC.json`. FORMULA M12 (round 45's V2 and its looked-up figures). The launch and the braking are SIM.

| Theva AP, 2 walls, 0.8 m | Launch | Braking | Cryostat wall | Straps under the spacecraft | Heat with no shield | With a shield: to 20 K | To the shield | Hydrogen, no shield | Hydrogen, nitrogen shield | Nitrogen | Hydrogen, shield on the vapor |
|---|---|---|---|---|---|---|---|---|---|---|---|
| Margin 1.5 | 165.3 min | 72.8 min | 23,723 m2 | 174 cm2/m | 32.1 kW | 1.54 kW | 27.0 kW | 1.03 t | 49 kg | 1.94 t | 0.72 t |
| Margin 1.75 | 166.1 min | 73.5 min | 24,033 m2 | 204 cm2/m | 33.2 kW | 1.62 kW | 27.9 kW | 1.07 t | 52 kg | 2.02 t | 0.75 t |
| **Margin 2.0 (carried)** | 166.8 min | 74.3 min | 24,318 m2 | 233 cm2/m | 34.1 kW | 1.70 kW | 28.8 kW | 1.11 t | 55 kg | 2.09 t | 0.78 t |
| Round 45 (round 42's magnets, 1.25) | 166.2 min | 73.7 min | 21,392 m2 | 146 cm2/m | 28.8 kW | 1.4 kW | 24.2 kW | 0.93 t | 44 kg | 1.75 t | 0.65 t |

**The carried row.** Behind a shield cooled with nitrogen, the longest launch and its braking (241 minutes) boil 55 kg of hydrogen and 2.09 t of nitrogen. With no shield it is 1.11 t of hydrogen. That is 0.78 m3 of liquid hydrogen and 2.6 m3 of liquid nitrogen on the sled.

**Where the heat comes in.** The cryostats show 24,318 m2 to the warm side: 1,029 m2 under the spacecraft and 23,289 m2 along the other 9,760 m. With the shield, the 20 K parts take 1.70 kW: 0.05 kW through the walls and 0.30 kW through the straps under the spacecraft, and 1.16 kW and 0.18 kW along the rest. The shield takes 28.8 kW: 23.3 kW of it through the walls along the rest of the sled. Over the 241 minutes that is 0.025 GJ at 20 K and 0.42 GJ at the shield. With no shield it is 0.49 GJ at 20 K.

**Why it is more than round 45's 44 kg.** Three things, all small. The straps are sized for the margin times the load, so a margin of 2.0 has 1.6 times the strap of 1.25: 233 cm2 on each meter against 146. The magnets along the rest of the sled are 33 kg on a meter at 2.0 against 27 kg, with more wall. And the magnets are taller. The launch itself is half a minute longer.

**For four walls** (the layout inside 8 T, margin 2.0) the cryostat wall nearly doubles, to 46,178 m2, and so does the cryogen: 93 kg of hydrogen and 3.76 t of nitrogen. That count gives each wall its own row of small cryostats along the whole sled, as round 42 counts them.

## Part D. The same tape at other temperatures

Log: `partD_temperatures.txt`, `partD.json`. Round 42's sizing on the MEASURED tape at each temperature, safe figure, the carried layout (2 walls, 0.8 m, margin 2.0). The launches are SIM.

**The tape itself** (Theva AP, lowest over the angles, A/cm, MEASURED):

| | 0.5 T | 1 T | 2 T | 3 T | 5 T | 7 T | 8 T |
|---|---|---|---|---|---|---|---|
| 20 K | 3,546 | 2,964 | 2,363 | 2,001 | 1,540 | 1,248 | 1,142 |
| 30 K | 2,522 | 2,061 | 1,623 | 1,366 | 1,042 | 840 | 762 |
| 40 K | 1,723 | 1,397 | 1,090 | 915 | 692 | 546 | 491 |
| 50 K | 1,144 | 919 | 708 | 587 | 428 | 324 | 286 |
| 65 K | 497 | 385 | 281 | 220 | 141 | 92 | 74 |
| 70 K | 324 | 246 | 173 | 130 | 76 | 44 | 33 |
| 77.5 K | 123 | 88 | 54 | 35 | 14 | 4 | 2 |

At 8 T the tape carries two thirds as much at 30 K as at 20 K, 43% at 40 K and 6% at 65 K.

**The carried layout at each temperature:**

| Temperature | MA-turns | Field | Inside 8 T | Tape under the spacecraft | Magnets | Loaded sled | Launch | Rides | Rail | Hottest cable in a launch |
|---|---|---|---|---|---|---|---|---|---|---|
| 20 K (hydrogen) | 1.04 | 9.1 T | no: the maker's curve | 7,040 km | 576 kg/m | 9,015 t | 166.8 min | 48.8 mm | 194 kA | 43.6 K |
| 30 K | 1.13 | 8.4 T | no: ASSUMED slope | 10,868 km | 889 kg/m | 9,223 t | 170.7 min | 45.4 mm | 189 kA | 43.0 K |
| 40 K | 1.29 | 8.0 T | yes | 18,266 km | 1,494 kg/m | 9,580 t | 177.3 min | 41.1 mm | 183 kA | 45.2 K |
| 65 K (nitrogen pumped down) | | | | | does not close | | | | | |

**Other layouts at those temperatures** (magnets on each meter under the spacecraft, and the field):

| | 2 walls, 0.5 m | 2 walls, 0.8 m | 4 walls, 0.5 m | 4 walls, 0.8 m |
|---|---|---|---|---|
| 30 K | 2,582 kg, 14.5 T (beyond 8 T) | 889 kg, 8.4 T (beyond 8 T) | 1,613 kg, 8.8 T (beyond 8 T) | 994 kg, 6.7 T |
| 40 K | does not close | 1,494 kg, 8.0 T | 4,494 kg, 11.6 T (beyond 8 T) | 1,531 kg, 6.1 T |
| 65 K | does not close | does not close | does not close | does not close |

"Does not close": the winding grows faster than its own field allows, and no winding of that tape makes that magnet.

**What hydrogen buys on this tape.**

- **Against 30 K:** 313 kg less magnet on each meter under the spacecraft (35% less), 3,800 km less tape there, a sled 208 t lighter and a launch 3.9 minutes shorter. The 30 K row needs 0.4 T more than the tape was measured to, on an assumed slope.
- **Against 40 K:** the magnets are 2.6 times as heavy at 40 K, the sled 565 t heavier and the launch 10.5 minutes longer.
- **Against nitrogen at 65 K:** nothing closes. This is round 42's finding again, now on the measured Theva AP tape: these magnets cannot be made for nitrogen at this load.

**Which liquid is at 30 K and 40 K.** Neon boils at 27.1 K under 1 bar and stands under 2.2 bar at 30 K. At 40 K it is under 14.7 bar, close to the end of its liquid range, since the table ends at 44.4 K (NIST, looked up [10]). Neon takes 86 kJ for each kilogram it boils at 27 K, against hydrogen's 446 kJ. So a winding at 30 K is neon under a little pressure, and a winding at 40 K is not a boiling liquid of either kind. It would be cold helium gas. No cryostat was sized for neon here.

## Part L. The low-speed end for the carried layout

Log: `partL_low_speed.txt`, `partL.json`. SIM (round 45's second method, as in its Part C item 3). An addition to the brief's list: the taller magnets load the ladder harder, so the hand-over speed had to be looked at again.

Below the orbital velocity the ladders carry the weight, and their heat for a pass rises as the speed falls. The hottest cable after the whole sled has passed once at a steady speed, with rails of 1,000 mm2:

| The hottest cable in a pass, K | 60 m/s | 80 m/s | 100 m/s | 120 m/s | 150 m/s | 200 m/s | 300 m/s |
|---|---|---|---|---|---|---|---|
| Round 45's magnets: tape A, 0.5 m, 1.5 | 18.5 | 12.8 | 9.8 | 8.0 | 6.3 | 4.6 | 3.0 |
| Theva AP, 2 walls, 0.5 m, 2.0 | 12.7 | 8.8 | 6.8 | 5.5 | 4.3 | 3.2 | 2.1 |
| Theva AP, 2 walls, 0.8 m, 1.5 | 30.8 | 21.6 | 16.7 | 13.6 | 10.7 | 7.9 | 5.2 |
| **Theva AP, 2 walls, 0.8 m, 2.0 (carried)** | 22.5 | 15.7 | 12.1 | 9.9 | 7.8 | 5.7 | 3.8 |
| Theva AP, 4 walls, 0.8 m, 2.0 | 12.4 | 8.7 | 6.7 | 5.5 | 4.3 | 3.2 | 2.1 |

The drag of the whole sled for the carried layout is 158 kN at 80 m/s, 122 kN at 100 m/s and 100 kN at 120 m/s.

**So round 44's hand-over at 80 to 120 m/s stands for the carried layout.** The hottest cable stays under round 42's 20 K for a pass from about 65 m/s. At a margin of 1.5 with the same magnets' height it would be 22 K at 80 m/s, just over. The larger margin helps here as well: stronger magnets carry the same weight with less current in the ladder.

Round 45 had 19 K at 80 m/s and 14 K at 100 m/s for its magnets with the doubled rails, by a formula. Run, they are 13 K and 10 K.

## Part E. The reading

**Which margin.** 2.0. On the Theva AP tape the whole step from 1.5 to 2.0 costs 115 kg of magnets on each meter under the spacecraft, 84 t on a sled of 9,000 t and 1.5 minutes of launch. For that the sled holds the loss of a third of its magnets, where 1.5 loses the sled, and the ladder carries 15% less current. Nothing in the tables gets worse with the margin except the field, by 0.8 T, and the tape, by 1,400 km under the spacecraft.

**Which height of magnet.** 0.8 m. At 0.5 m a margin of 2.0 takes 941 kg on each meter and 12.4 T, which is 4.4 T beyond anything measured on this tape. At 0.8 m it takes 576 kg and 9.1 T. The price is on the ring: walls 0.775 m high in place of 0.55 m and 20 kg more track on each meter. And it is in the ladder: 194 kA in a rail in place of 149 kA, though still no hotter than round 45's ladder. Magnets 1.0 m high go further the same way and run the ladder hotter (49 to 57 K in a launch, against 44 K), for 34 kg less magnet on a meter. So 0.8 m is about where it stops paying.

**What it costs beside round 45's 1.5 with tape A** (1,068 kg on each meter, 10.9 T, 9,094 t, 168.3 minutes): 492 kg less magnet on each meter under the spacecraft, 1.8 T less field, 6,000 km less tape there, a sled 79 t lighter, a launch 1.5 minutes shorter. And 20 kg more track on each meter of ring, 11 kg more hydrogen and 0.34 t more nitrogen in a launch.

**What it rests on.** The last 1.1 T of the carried row's field is beyond the measured data. The tape's current there is 0.93 of its measured value at 8 T, by two sources that agree. If Paul wants the row inside the measured 8 T, it is four walls with magnets 0.8 m high: 684 kg on each meter at 7.4 T, 118 kg of track, 9,148 t and 169.3 minutes. Its magnets under the spacecraft are still lighter than round 45's. Its sled is 54 t heavier and its launch a minute longer, because four walls take more magnets along the rest of the sled (44 kg on each meter). And it puts 70 kg more track on each meter of ring than round 45's.

**Which tape.** The chapter's tape is the Theva AP tape, by Paul's ruling, and the carried row is on it. The best measured tape for these magnets is the Faraday Factory sample, which would halve them. [SPECULATIVE] A tape made a century from now is more likely to be like the best of today's samples than like the middle of them. If so, the Faraday Factory row (303 kg on each meter, 8,808 t, 163.0 minutes) is the better guide to what the ring's sled will carry.

## What was not run, and what is not shown

1. **The joint of a rung to a rail, the cable in its seat, the wall's foot.** As in round 45: not designed. Nothing in this round bears on them, except that the taller wall has a longer free height.
2. **The whole launch on the ladders in time** (round 45's run from 120 m/s to the release, 50 minutes of computing) was not run again for the new layout. Part B is the release only, and Part L the low-speed end at steady speeds.
3. **The fault table for other layouts and other tapes.** It was run for the Theva AP tape with two walls, at 0.8 m and 0.5 m. Not for four walls, not for 1.0 m, not for the other tapes. The other tapes' ladders are nearly the same as Theva AP's.
4. **The tape above 8 T on Paul's own sample.** Nobody has measured it. Every figure above 8 T is the sample's 8 T value times another tape's fall.
5. **The tape's thickness.** Every tape is 0.08 mm in the sizing. A thinner tape would give a smaller winding and a different field.
6. **The Babouche model between its tabulated points.** The paper's Figures 8 to 10, with its parameters at 10, 12 and 16 T, were not read. By eye those points lie within about 15% of the straight line used [UNVERIFIED].
7. **The sides of the winding that round 42's field calculation does not look at.** It looks at the middle of each bar. The corners, where a long bar meets an upright bar, were not looked at.
8. **The change of a tape's current along its length and from batch to batch.** One sample each.
9. **The deck's drag, the motor next door, the voltage, the sled across the track at the orbital velocity.** Round 45's figures for magnets 0.5 m high. Not worked again for 0.8 m. The taller magnets' lower edge is kept 0.175 m above the deck, so the deck sees much the same.
10. **A cryostat for neon or for helium gas** at 30 K and 40 K. Part D is the magnets only.
11. **The cool-down from nitrogen's temperature to hydrogen's** for the new cold mass (465 t of magnets against round 45's 430 t). Not worked again.
12. **The quench of a winding,** and what a winding does when a third of its neighbors are lost. Part B takes the loss as given.
13. **No deployment,** as the brief rules.

## Every assumed figure

| Figure | Value | What it does |
|---|---|---|
| The tape works at half of its limit | 0.5 | Round 42's rule. Every magnet mass goes as one over it |
| The tape fills half of its winding; the winding is twice as wide as thick | 0.5; 2 | Round 42's. The winding's size and so its field |
| The tape's section and density | 12 mm by 0.08 mm, 8,890 kg/m3, the same for every tape | Round 37's. Tape mass, winding size. The tapes in the two papers' tables are about 0.05 to 0.14 mm |
| Formers and cryostats; carriers | one tape mass more; 15% more | Round 37's. Magnets are 2.3 times their tape |
| The thickness of the database's Theva AP sample | 70 um | Only the comparison with the maker's curve in A/mm2. Not in any sizing |
| Beyond 8 T the fall with field is the same at every angle | | Every row beyond 8 T on Theva AP and Faraday Factory. The paper's own data say it is on the safe side for the worst angle |
| The 20 K high-field curves hold from 17.5 to 22.5 K | | Nothing in this round is off 20 K above 8 T |
| At 30 K beyond 8 T: the slope of the sample's last two measured fields | | The 30 K rows that are marked. 0.4 T of the carried layout's 8.4 T |
| The Babouche parameters on a straight line between 7.5 and 19 T | | The SuperPower HM rows above 8 T |
| The field's part along the current is counted in its size | | The real-direction figures, on the safe side |
| The lower of the two signs of the angle | | The real-direction figures for the Theva tape, on the safe side |
| The rest of the sled's magnets at the same margin and on the same tape | 28 to 33 kg/m on Theva AP | 56 t on the sled between 1.5 and 2.0 |
| The magnets' lower edge above the deck | 0.175 m for every height | The wall's free height: 0.375 m at 0.8 m. The wall goes as its two-thirds power |
| Glass and epoxy: modulus, strength, share used, density | 44 GPa, 1,100 MPa, a quarter, 1,900 kg/m3 | Round 45's (the first two UNVERIFIED there). The wall |
| Twice the peak load against buckling | 2 | Round 45's. The wall's 15.5 mm |
| Insulation and potting on the cables | half the metal's mass | Round 45's. 7.6 kg of the track's 68 kg |
| The strand | 0.1 mm | Round 45's. The strands' drag and heat, by its square |
| The dampers | 1.33 MN s/m for each meter | Round 43's and 45's. Without them no margin holds |
| Waves in the walls; the load's swing | 3 mm; 3% and 10% at the bounce's own frequency | Rounds 43 to 45. Part B |
| Straps: stress, length; for the margin times the load | 275 MPa, 0.30 m | Round 44's and 45's. 0.5 kW of the 1.7 kW at 20 K |
| Cryostat wall | from a winding's face 20 mm to the outside, each winding in its own | Round 42's count. Most of the heat |
| The most a pass may warm the ladder at low speed | 20 K | Round 42's rule. The hand-over speed |

## Book checks (reported, nothing edited)

The book does not have the ladders or the sled's hydrogen magnets. These are the statements in the book's chapters that this round's tape data bears on. Line numbers are of the files under `Vol_III\book\` as they stood on 16 December.

1. **`Vol_III_Ch06.md` line 89, Section 6.4.** "With no applied field, the measured AP tape carries about 490 A at 77 K, 900 A at 70 K, and 5,200 A at 20 K, scaled to 12 mm width [3]." Found: the sample was measured at 77.5 K, not 77 K: 456 A there. Between its 75 K point (596 A) and its 77.5 K point, 77 K is 481 to 484 A. So 490 A is about 2% high for 77 K. 70 K: 892 and 899 A in two measurements. 20 K: 5,168 and 5,176 A. Those two stand.
2. **The same line.** "Theva reports a current density of more than 800 A/mm2 for its AP tape at 20 K in a 20 T field." Found: the maker's slide of October 2023 says "800 - 900 A/mm2", and its slide of March 2023 "700 - 800 A/mm2". The plotted point reads 970 A/mm2 in both. An independent laboratory measured 350 A/cm at 20 K and 19 T on a Theva tape of 2021, which is 580 A/mm2 on that tape's 60 um [3]. So "800 to 900" is the maker's own wording, and it is a maker's figure.
3. **`Vol_III_Ch06.md` lines 114 to 125, Table 6.2.** The table's twelve values are confirmed from the dataset: 456, 116, 95, 79, 28 and 7 A at 77.5 K, and 316, 271, 239, 126 and 65 A at 70 K. The 70 K value with no field is 892 A in one measurement and 899 A in another; the text of Section 6.4 has 900 A. "a 2023 production sample" is right: made November 2023, measured April and May 2024.
4. **The same table's caption and text: "with the field perpendicular to the tape".** That is what the table holds. It is not this tape's worst direction. The Theva tape's crystal is tilted 30 degrees, and its lowest current is at 30 to 40 degrees from the perpendicular. Lowest over all angles, 12 mm: 454, 105, 82, 65, 16 and 2 A at 77.5 K, and 891, 295, 244, 208, 91 and 39 A at 70 K. At 2 T the lowest is 18% under the table at 77.5 K and 13% under at 70 K. At 5 T it is 43% and 28% under. Chapter 7's windings work near 2 T. Which way the field points at their tape was not looked at here.
5. **`Vol_III_Ch06.md` line 127.** "At 77.5 K and 5 T it ranges from 16 A to 45 A as the field is turned." Confirmed: 16 A at 225 degrees and 45 A at 115 degrees.
6. **`Vol_III_Ch06.md` line 102.** "go down to 11.5 K, where the 12 mm tape carries about 6,070 A with no field ... (4,740 A per centimeter of width at 15 K, 5,060 at 11.5 K)". Confirmed: 5,060 A/cm at 11.5 K (a single point), 4,744 A/cm at 15 K.
7. **`Vol_III_Ch06.md` line 64.** "Several companies make REBCO tape, including SuperPower (USA), Fujikura (Japan), Shanghai Superconductor, and THEVA GmbH / SUBRA group (Germany). The reference tape ... is Theva's TPL4000 ProLine series. It is representative of the state of the art at the time of writing". Found: the database also has Faraday Factory Japan, Eastsuper, Shanghai Creative Superconductor Technologies, SuNAM, SuperOx and others. On its samples the Theva AP tape carries about half of the best one at 20 to 50 K and 0.5 to 0.75 of the best at 65 to 77.5 K. So it is a tape of the middle of the field, not the front. The measured sample is TPL4622-AP.
8. **`Vol_III_Ch06.md` line 178, Figure 6.3.** "charged to 500 A at about 20 K, would hold a field of about 6.3 T at the coil center". At 20 K and 6.3 T the 12 mm tape carries 1,600 A at its worst angle, so 500 A is a third of its limit. The field at the coil's inner turns is higher than at its center; that was not worked out.
9. **`Vol_III_Ch14.md` line 81.** "It doubles from 77.5 K to 70 K, and against the 70 K value it is 1.7 times at 60 K, 2.5 times at 50 K, and 3.4 times at 40 K." Confirmed with no field: 1.96, 1.72, 2.51, 3.43. In a field the gain from cooling is larger. With the field across the tape, at 1 T: 2.2, 3.7 and 5.5 times. At 2 T: 2.3, 3.9 and 5.9 times. So the next sentence, "at 50 K the same current needs 40% of the tape at 70 K", holds with no field; at 1 to 2 T it needs about 26%.
10. **Not the book, the repository: `data/README.md`.** It gives THEVA as the source of the two "Field Dependence" files, "used with permission of THEVA". Every row of those files is a row of the Robinson Research Institute's dataset (DOI 10.6084/m9.figshare.25893079.v2, CC BY 4.0). The measurement is the Institute's, and the license asks for its citation. The same file says the scripts "take the lower of the 0 and 90 degree curves". For this tape neither is the lowest (item 4).
11. **For the new chapter.** If it carries this round's row, the figures are: Theva AP at 20 K, a margin of 2.0, magnets 0.8 m high, 576 kg on each meter under the spacecraft and 9.1 T. The sled is 9,015 t and the launch 166.8 minutes. The track is 68 kg on each meter of ring. The longest launch takes 55 kg of hydrogen and 2.1 t of nitrogen. And the field is 1.1 T beyond the tape's measured data.

## References

"Opened" means opened in this round. The quoted words, the table rows and the way each figure was read are in `runs/round50_logs/lookup_tapes.md`.

1. S. C. Wimbush and N. M. Strickland, "A public database of high-temperature superconductor critical current data", IEEE Transactions on Applied Superconductivity 27 (2017) 8000105, DOI 10.1109/TASC.2016.2628700. The Robinson Research Institute HTS Wire Critical Current Database, Victoria University of Wellington, https://htsdb.wimbush.eu/ . Figshare collection: Wimbush, Stuart; Strickland, Nick; Pantoja, Andres (2016), "A high-temperature superconducting (HTS) wire critical current database", https://doi.org/10.6084/m9.figshare.c.2861821 . License of the datasets: CC BY 4.0, as the site states. The site and the figshare records were opened; the paper was not, and is cited as the site asks.
2. Pantoja, Andres; Strickland, Nick (2024). Critical current characterisation of THEVA Pro-Line Advanced Pinning 2G HTS superconducting wire. figshare. Dataset. https://doi.org/10.6084/m9.figshare.25893079.v2 . Opened (the owner's copy, the same by checksum).
3. Carmine Senatore, Marco Bonura and Tommaso Bagni, "REBCO tapes for applications in ultra-high fields: critical current surface and scaling relations", Superconductor Science and Technology 37 (2024) 115013, DOI 10.1088/1361-6668/ad7f95, https://iopscience.iop.org/article/10.1088/1361-6668/ad7f95 . Open access, CC BY 4.0. Opened. Figures 3(d), 5(b) and 9(b) were read from their images.
4. Romain Babouche, Damien Zurmuehle, Tatsunori Okada, Yuji Tsuchiya, Satoshi Awaji and Carmine Senatore, "Practical scaling parameters for critical current anisotropy in commercial REBCO coated conductors for high field applications", Superconductor Science and Technology 39 (2026) 085021, DOI 10.1088/1361-6668/ae940e, https://iopscience.iop.org/article/10.1088/1361-6668/ae940e . Open access, CC BY 4.0. Opened. Its Figures 8 to 10 were not read.
5. Anis Smara, Cornelia Hintze and Werner Prusseit (THEVA Duennschichttechnik GmbH), "REBCO Wire Production at THEVA: State of the Art and Prospects", slides, workshop "Superconductivity for Sustainable Energy Systems and Particle Accelerators", GSI, Germany, 18 to 20 October 2023. https://indico.gsi.de/event/17548/contributions/74970/attachments/45362/64330/ReBCO%20Wire%20Production%20at%20THEVA%20GSI%20workshop%20Smara%20Anis.pdf . Opened (the owner's copy and the web copy, the same by checksum). Slides, not a refereed paper. Slide 5's plot was read from its image, and its inset from the page's vector paths.
6. Werner Prusseit, Cornelia Hintze and Anis Smara (THEVA Duennschichttechnik GmbH), "REBCO Wire Production at THEVA: State of the Art and Prospects", slides, 1st High Temperature Superconductor Accelerator Technology (HiTAT) Workshop, CERN, Geneva, 9 March 2023. https://indico.cern.ch/event/1220254/contributions/5270422/attachments/2607569/4505540/HITAT%202023%20THEVA%20production.pdf . Opened (the same by checksum). Slides. Slide 7's plot was read from its image.
7. Pantoja, Andres; Strickland, Nick (2025). Critical current characterisation of SuperPower HM 2G HTS superconducting wire. figshare. Dataset. https://doi.org/10.6084/m9.figshare.30184966.v1 . Opened.
8. Pantoja, Andres; Wimbush, Stuart; Strickland, Nick (2023). Critical current characterisation of Faraday Factory Japan YBCO 2G HTS superconducting wire. figshare. Dataset. https://doi.org/10.6084/m9.figshare.23536374.v4 . Opened.
9. The other datasets of the database that appear in this report's tables, all figshare datasets, all opened: Eastsuper MF (Pantoja and Strickland, 2025, https://doi.org/10.6084/m9.figshare.30338536.v1 ); Shanghai Creative Superconductor Technologies SCST-W12 (Pantoja and Strickland, https://doi.org/10.6084/m9.figshare.5309947.v2 ); Shanghai Superconductor High Field Low Temperature (Wimbush, Strickland and Pantoja, https://doi.org/10.6084/m9.figshare.5331145.v3 ); Fujikura FYSC (Wimbush, Strickland and Pantoja, https://doi.org/10.6084/m9.figshare.3759321.v2 ); Fujikura FESC (Wimbush, Strickland and Pantoja, 2021, https://doi.org/10.6084/m9.figshare.15095703.v1 ); SuNAM HAN04200 (Wimbush and Strickland, 2017, https://doi.org/10.6084/m9.figshare.3759312.v3 ); SuperOx YBCO (Wimbush, Strickland and Pantoja, 2021, https://doi.org/10.6084/m9.figshare.13708690.v1 ); THEVA Pro-Line (Wimbush and Strickland, 2019, https://doi.org/10.6084/m9.figshare.3759327.v2 ). The titles are "Critical current characterisation of ... 2G HTS superconducting wire". All 24 datasets, with their full citations, are in `data/tapes_measured/index.json` and in the lookup file's block T2.
10. NIST Chemistry WebBook, NIST Standard Reference Database Number 69, "Thermophysical Properties of Fluid Systems", neon, saturation properties. https://webbook.nist.gov/chemistry/fluid/ . Opened (the table from 26 to 44 K).
11. N. M. Strickland, C. Hoffmann and S. C. Wimbush, "A 1 kA-class cryogen-free critical current characterization system for superconducting coated conductors", Review of Scientific Instruments 85 (2014) 113907, DOI 10.1063/1.4902139. The description of the measurement system, as the database's site gives it. Not opened.
12. Round 45's report and its references, for every figure of the ladder, the wall, the insulation, the straps, hydrogen and nitrogen that this round uses through round 45's tools: `docs/round45_ladder_verification_2026-12.md`, references 1 to 27 and F1 to F22, with the lookup files `runs/round45_logs/lookup_materials.md`, `runs/round45_logs/lookup_cold.md` and `runs/round44_logs/lookup_cryo.md`.

**NOT FOUND in this round, and what rests on each.**

- The thickness of the database's Theva AP sample: the comparison with the maker's curve in A/mm2.
- A measurement of the Theva AP tape above 8 T at 30 K or 40 K: the 30 K rows beyond 8 T.
- Which sample and which field direction the maker's 20 K curve is: whether it is 3% under Paul's sample or 11% over it at 8 T. The fall with field does not depend on that.
- The thickness of each database sample: the comparison between makers is by width only.

## Files

- `tools/tapes_measured.py`: the measured tapes. `import tapes_measured as tm`, then `tm.ic_cm(tape, T, B, angle, source)`, `tm.inside`, `tm.tape12`, `tm.best`, `tm.babouche`, `tm.TAPES`. `python tools/tapes_measured.py build` reads the downloaded datasets and writes the cache; `check` and `best` write the two tape logs.
- `data/tapes_measured/`: the cache the module reads (24 files of points, an index, a README with sources and license), 1.4 MB.
- `tools/round50_ladder_margin.py`: parts CHK, A, B, C, D, L, KEY. `python tools/round50_ladder_margin.py` runs them all. The first run takes about an hour and a half, nearly all of it round 42's sizing, one layout at a time. Every result is kept in `runs/round50_logs/kept_results.json`, and a second run takes half a minute.
- `docs/round50_derivations_2026-12.md`: formulas M1 to M12.
- `runs/round50_logs/`: `partTAPE_checks.txt`, `partTAPE_best.txt`, `partCHK_checks.txt`, `partA_margin_table.txt`, `partB_faults.txt`, `partC_hydrogen.txt`, `partD_temperatures.txt`, `partL_low_speed.txt`, each with its json; `sled_magnets_key.json` (the carried row and its neighbors, for round 48); `tapes_ready.json`; `lookup_tapes.md`; `_console_round50.txt` (the last clean run of everything); `md/` (the launches' own logs); `tapes/` (the datasets as downloaded, with the site's records and the download scripts in `tapes/_site/`); `figure_reading/` (the scripts that read the figures, the figure images and what was read).
