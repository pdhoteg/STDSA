# Lagoon ring: atoll on a subsiding volcanic cone

**Setting.** Thermal subsidence, carbonate growth under the light law, faster where the waves renew the water at the bed, swell from all sides.

**Nearest analog.** Enewetak / Bikini atolls, Marshall Islands.

**What to check.** A round reef rim about 0.6 m below the sea and 400 to 500 m wide (shallower than 3 m), a lagoon 40 m deep in the middle and steep outer flanks. The waves come evenly from 12 directions, so the rim is the same all round. The waves and the growth run twice forward and twice backward in each step ([time] rounds = 2); the inner slope of the rim depends on that number. With four rounds the final surface differs by 0.28 m rms.

Run (from the repository folder):

```bash
build/STDSA examples/10_lagoon_ring/run.toml
```

The result is written to `examples/10_lagoon_ring/output/result.gridb`. `python examples/check_examples.py 10_lagoon_ring` prints the measures to compare with the analog and draws `examples/10_lagoon_ring/output/summary.png`.
