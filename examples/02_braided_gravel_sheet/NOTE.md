# Braided gravel sheet: high-load rivers on a steep plain

**Setting.** Two bedload rivers, strong lateral reworking.

**Nearest analog.** Canterbury Plains (Waimakariri and Rakaia rivers), New Zealand.

**What to check.** Channels entrenched near the apex, spreading downstream into a wide, often-switching sheet of gravel and sand (coalescing braided fans), little mud kept, slope about 0.4 %.

Run (from the repository folder):

```bash
build/STDSA examples/02_braided_gravel_sheet/run.toml
```

The result is written to `examples/02_braided_gravel_sheet/output/result.gridb`. `python examples/check_examples.py 02_braided_gravel_sheet` prints the measures to compare with the analog and draws `examples/02_braided_gravel_sheet/output/summary.png`.
