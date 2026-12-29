# Shelf sediment budget: volume of each grain class by process and step

**Setting.** A river and waves build a shelf through a 15 m fall and rise of sea level on a basinward-subsiding margin, with compaction; [budget] measures in every step how much of each grain class every process added to or took from the layers above the basement, and writes the table to budget.csv.

**Box, time and river.** 80 x 50 km in cells of 500 m, 60 ka. River of 200 m3/s, 0.8 Mt/a (assumed); in flood 800 m3/s, 4 times the mean (assumed).

**Nearest analog.** sediment budgets of late Quaternary shelves through a sea-level cycle, such as the Gulf of Lions and the Adriatic shelf, where supply, shoreface erosion and compaction are weighed against each other.

**What to check.** 31.3 km3 of sediment added above the basement: the river 30.1 km3 (96 %), the waves 1.5 and dispersion 0.06 (both take it from the old shelf), compaction -0.41; gravel 1.9, sand 11.9, mud 17.5 km3. The coast moves 18 km out. The log ends with this table per process and class, and the sum of the processes equals the change of the grid between start and end. budget.csv has one row per step and process. check_examples.py checks every row (all = the sum of the classes), the run totals against the log table (within the 4 decimals) and the classes against the final layers read from the result (thickness times grain fractions): these hold 30.8 km3, 2 % less, as sediment that is laid down or sorted below the last surface within one step is not shown by the surfaces written at the step ends. budget.png shows the change of each process per step and the cumulative change of each class with sea level.

Run (from the repository folder):

```bash
build/STDSA examples/58_shelf_sediment_budget/run.toml
```

The result is written to `examples/58_shelf_sediment_budget/output/result.gridb`. `python examples/check_examples.py 58_shelf_sediment_budget` prints the measures to compare with the analog and draws `examples/58_shelf_sediment_budget/output/summary.png`.
