# Braided gravel sheet: high-load rivers on a steep plain

**Setting.** Two bedload rivers, strong lateral reworking.

**Box, time and river.** 16 x 10 km in cells of 100 m, 5 ka. Waimakariri: 120 m3/s mean, 1520 m3/s mean flood, about 250 000 m3/a of gravel; second river (Rakaia): 200 m3/s mean, flood and load in proportion (assumed); gravel of 20 mm; flood share for a bed of 0.5 %.

**Nearest analog.** Canterbury Plains (Waimakariri and Rakaia rivers), New Zealand.

**What to check.** Two fans merge into one sheet of gravel and sand (2.8 km3), 53 m thick at the apexes and 5 m at the east edge; gravel 66 %, sand 30 %, mud 4 %. The rivers leave their beds often and cover the whole width. The slope grows from 0.4 % to about 0.7 % (0.5 % on the Canterbury Plains, approximate). Gravel over gravel and sand falls from 0.71 at 1-2 km to 0.66 beyond 10 km.

Run (from the repository folder):

```bash
build/STDSA examples/02_braided_gravel_sheet/run.toml
```

The result is written to `examples/02_braided_gravel_sheet/output/result.gridb`. `python examples/check_examples.py 02_braided_gravel_sheet` prints the measures to compare with the analog and draws `examples/02_braided_gravel_sheet/output/summary.png`.
