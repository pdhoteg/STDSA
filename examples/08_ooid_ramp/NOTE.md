# Ooid ramp: carbonate ramp without a rim

**Setting.** Ooids grow under the light law on a gentle ramp (0.5 m/km), 10 ka of the last sea-level rise to a highstand of 1 m at 4 ka and a fall of 1 m; low waves for 40 % of the time move the grains.

**Nearest analog.** Trucial Coast ramp, Abu Dhabi (Persian Gulf).

**What to check.** A ramp without a rim: the slope stays near 0.5 m/km. The sea floods the ramp by 22 km until the highstand (4 ka), then the coast builds out 9 km in 6 ka, about 2 km of it by the fall of the sea. Seaward of 40 km the deposit is 2.3 to 2.9 m thick, below 0.3 m/ka as measured near Abu Dhabi (0.13 to 0.39 m/ka); the growth rate was chosen within that range, so the thickness is no test. The growth of the coast is one: 1.5 m a year here, against 0.75 m a year measured (Lokier and Steuber 2008), twice too fast. In 2 to 10 m of water the waves keep the sea floor even: heights differ from those of the next cells along the coast by less than 0.1 m on average.

Run (from the repository folder):

```bash
build/STDSA examples/08_ooid_ramp/run.toml
```

The result is written to `examples/08_ooid_ramp/output/result.gridb`. `python examples/check_examples.py 08_ooid_ramp` prints the measures to compare with the analog and draws `examples/08_ooid_ramp/output/summary.png`.
