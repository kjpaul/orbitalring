# Round 56 quick results: what one item at a time does to model 4

For Paul, 18 December 2026. Written when Part A and the formula tables of Part B were done, before the search over all items together.

**The book has 368 days, by model 1. That stands as model 1's result.** Everything below is model 4, each site on its own.

## The three sentences

1. **The pole pitch is the item that makes model 4 work:** with coils 12.5 m long in place of 100 m, and nothing else changed from round 55's leading case, a quick run deploys the ring in 404 days.
2. **Nothing else on your list does it alone:** colder coils, a higher voltage, more power, other turns, a wider tape and other plate metals all leave the deployment at about 2,100 days, because what holds the LIM back is the heat in the plates and not the coils.
3. **Spread ends are still needed:** with flat ends, or flat ends turned down, the cable still does not get past 8 to 19 m/s.

## The least time for the best value of each item

One item changed at a time. The rest is round 55's leading case: plate 2.2 m, the coil's outer edge at 2 m, 165 turns, pole pitch 100 m, LIM 300 m, ends spread over 33 m, 70 K, 100 kV, 12 MW, slip 5 to 200 m/s. That case takes 2,118 days at the least (round 55's quick run had 2,184).

"Least time" is the shortest deployment that any controller could get inside all the limits. FORMULA. The heat that leaks into the bearing's cold coils follows the cable's temperature, as you asked.

| Item on your list | Best value tried | Least time | Worst value tried | Least time |
|---|---|---|---|---|
| **Coil length (pole pitch)** | **12.5 m** | **408 days (quick run: 404)** | 200 m | 3,533 days |
| The same, 25 m | 25 m | 609 days (quick run: 602) | | |
| Coil width, outer edge | 3.0 m | 2,077 days | 0.5 m | 27,563 days |
| Coil ends | Spread over 90 m | 1,581 days | Flat | Never |
| Plate width | 2.4 m | 2,117 days | 1.0 m | 2,710 days |
| Plate thickness | 100 mm | 2,080 days | 25 mm | 3,344 days |
| Plate metal, as a resistivity | 5 × 10⁻⁸ ohm m | 1,866 days | 200 × 10⁻⁸ | 2,342 days |
| Plate metal, real | Stainless steel or titanium aluminide run at 1,000 K | 1,893 days | Aluminum alloy at its 420 K | 2,785 days |
| Plate slit along, or cut into bars | Not slit | 2,118 days | Bars 0.1 m long | Never |
| Turns | 165 | 2,118 days | 400 | 7,281 days |
| Tape | 6 mm, in a wider coil | 2,087 days | 12 mm, in a wider coil | 2,203 days |
| Coil temperature | Any from 70 K to 20 K | 2,115 to 2,186 days | | |
| Voltage limit | 100 kV or more | 2,118 days | 50 kV | 3,404 days |
| Site power | 12 MW or more | 2,118 days | 8 MW | 2,989 days |
| Other: LIM length in 500 m | 500 m, no gaps | 1,336 days | 300 m | 2,118 days |
| Other: slip limit | 500 m/s | 1,581 days | 200 m/s | 2,118 days |
| Other: warm radiators | 3.0 m² on each meter | 1,077 days | 0.75 m² | 2,118 days |

- **Colder coils buy nothing here.** At 20 K the tape carries six times the current, but the coil's current is not what limits the LIM. The plate's heat is.
- **The voltage never binds** in the leading case: the most is 77 kV.
- **More power than 12 MW goes unused.** The plates are already at their heat limit.
- **Where the 12 MW goes** in the leading case at the end: 1.0 MW into thrust, 1.0 MW into the plates' heat, 7.4 MW into the cold plant, and the rest into losses. The cold plant is that large because plates at 500 K leak 77 kW into the bearing's cold coils.

## Why the pole pitch does it

At full speed a piece of plate is under a 300 m LIM for 34 thousandths of a second. With poles 100 m long the wave has hardly moved over the plate in that time, so the plate sees a field that is switched on and off, and it is heated instead of pushed. With poles 12.5 m long, 24 poles pass over the plate's length, and the wave slips over the plate eight times as often. The same coils then push about twelve times harder for each ampere.

## What came after

The full report is `docs/round56_ring_lim_what_makes_model4_work_2026-12.md`. The search found 206 sets of 378 with a least time under 400 days. Table 9.1 with only the pole pitch changed to 12.5 m takes 423 days in a long run, and the best set with the coils and the plate's size open takes 301 days.

## What this note does not have

- The search over all items together, the ten best sets, the long runs and what the sets cost are in the full report.
- The short pole pitch has a price: 362 Hz in the coils at the end in place of 45 Hz, and 72 coils in a LIM in place of 9. The report gives it.
- No LIM of this kind has been measured.

Logs: `runs/round56_logs/partA_budget.txt` and `partB1` to `partB12`.
