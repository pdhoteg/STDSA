# Listric rollover delta: growth fault with inclined shear

**Setting.** A listric normal fault (dip 60 at the surface, flattening into a detachment at 3 km) cuts a delta shelf; the hanging wall collapses by antithetic inclined shear (60 degrees), so it subsides most at the fault and rolls over toward it; two rivers feed the delta across the fault.

**Box, time and river.** 16 x 10 km in cells of 100 m, 100 ka. Two small delta branches of 10 m3/s (assumed); in flood 4 times the mean water (assumed).

**Nearest analog.** syn-depositional growth faults of the Niger Delta and the Texas Gulf Coast (Frio Formation).

**What to check.** Fault subsidence per step is the same at the start and the end (constant slip, about 1.16 m/ka at the fault). After 150 m of slip the hanging wall has sunk about 115 m next to the fault, two thirds of that 2 km away and a seventh 6 km away (detachment depth / tan(dip), widened by the shear angle): a rollover basin dipping back toward the fault. The two delta branches keep pace with it: a growth wedge up to 140 m thick against the fault (3.8 km3, 58 % mud) thins to nothing within 4 km, and the shoreline moves 5.0 km out, to 2 km beyond the fault; the deep basin farther east stays empty.

Run (from the repository folder):

```bash
build/STDSA examples/29_listric_rollover_delta/run.toml
```

The result is written to `examples/29_listric_rollover_delta/output/result.gridb`. `python examples/check_examples.py 29_listric_rollover_delta` prints the measures to compare with the analog and draws `examples/29_listric_rollover_delta/output/summary.png`.
