# Lagoon ring: atoll on a subsiding volcanic cone

**Setting.** Thermal subsidence, carbonate growth by depth and wave energy, swell from all sides.

**Nearest analog.** Enewetak / Bikini atolls, Marshall Islands.

**What to check.** Ring-shaped reef keeping up at sea level, deeper central lagoon with fine sediment, steep outer flanks; windward side better developed.

Run (from the repository folder):

```bash
build/STDSA examples/10_lagoon_ring/run.toml
```

The result is written to `examples/10_lagoon_ring/output/result.gridb`. `python examples/check_examples.py 10_lagoon_ring` prints the measures to compare with the analog and draws `examples/10_lagoon_ring/output/summary.png`.
