# Shelf sediment budget: volume of each grain class by process and step

**Setting.** A river and waves build a shelf through a 15 m fall and rise of sea level on a basinward-subsiding margin, with compaction; [budget] measures in every step how much of each grain class every process added to or took from the layers above the basement, and writes the table to budget.csv.

**Nearest analog.** sediment budgets of late Quaternary shelves through a sea-level cycle, such as the Gulf of Lions and the Adriatic shelf, where supply, shoreface erosion and compaction are weighed against each other.

**What to check.** 0.312 km3 of sediment added above the basement: the river 0.264 km3 (85 %), dispersion 0.039, the waves 0.011 (both take it from the old shelf), compaction -0.002; gravel 0.0015, sand 0.123, mud 0.188 km3. The log ends with this table per process and class, and the sum of the processes equals the change of the grid between start and end. budget.csv has one row per step and process: the river adds 2 to 25 million m3 a step (0.158 km3 during the fall, 0.106 in the rise; it takes gravel away in steps 10, 14, 18 and 30), the waves 0.010 km3 during the fall and 0.0015 in the rise, compaction takes more and more as the pile thickens (0.3 million m3 in the last step). check_examples.py checks every row (all = the sum of the classes), the run totals against the log table (within the 4 decimals) and the classes against the final layers read from the result (thickness times grain fractions): these hold 0.307 km3, 1.6 % less, as a node eroded below its last surface and filled again within one step keeps a layer that the surfaces written at the step ends do not show (0.75 % with 1 ka steps, 2.4 % with 4 ka). budget.png shows the change of each process per step and the cumulative change of each class with sea level.

Run (from the repository folder):

```bash
build/STDSA examples/58_shelf_sediment_budget/run.toml
```

The result is written to `examples/58_shelf_sediment_budget/output/result.gridb`. `python examples/check_examples.py 58_shelf_sediment_budget` prints the measures to compare with the analog and draws `examples/58_shelf_sediment_budget/output/summary.png`.
