# Tables of thrust model 4

Each file is the thrust (N) and the heat in the plate (W) of one LIM for 1 A in its coils, against the plate's speed past the casing and the slip speed, with the plate at 293 K. The name and the `case` inside the file say which plate and coil it is for. `lim_physics.py` reads them for `lim_simulation.py --model=4` and refuses a table that does not match `lim_config.py`.

Made by `python tools/lim_field_table.py` (round 55, 2026-12-17). Formulas: `docs/round55_derivations_2026-12.md`, X1 to X5.
