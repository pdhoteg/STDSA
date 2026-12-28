# Delta supply ensemble: what moves the shoreline

**Setting.** A river delta on a subsiding shelf (the base run) run 40 times by an ensemble file (Morris method, 8 trajectories): sand supply, subsidence rate, sea level at the end and dispersion vary; measures: shoreline position, delta volume, sand fraction, net-to-gross at a well on the delta front and offshore mud.

**Box, time and river.** 80 x 50 km in cells of 500 m, 7 ka. Rhone: about 1700 m3/s and 7.4 Mt/a; in flood 4500 m3/s, 2.6 times the mean (assumed).

**Nearest analog.** Supply versus accommodation in shelf deltas (the shoreline-trajectory controls of the Holocene Rhone and Ebro deltas); sensitivity studies of forward models.

**What to check.** members.csv holds the four values and five measures of each member, sensitivity.csv the Morris mu* (mean of the absolute elementary effects, in measure units per whole range), mu and sigma. Sea level controls the shoreline: mu* 30 km over the 20 m range (mu negative: a fall moves it out), from 17-39 km at +10 m to 42-71 km at -10 m; then subsidence and sand supply (15 km each) and dispersion (5.1 km). Sand supply controls the sand fraction (mu* 0.26: 0.16 at 0.015 m3/s, 0.41 at 0.07 m3/s; the others below 0.002), the delta volume (12 km3: 29 to 41 km3) and the net-to-gross at the well (0.33; the others 0.07-0.13, with sigma near or above mu*: they interact there). Sea level (7.7 m) and subsidence (5.0 m) control the offshore mud. 40 members, 4 at a time, take about a minute.

Run (from the repository folder):

```bash
build/STDSA --ensemble examples/50_delta_supply_ensemble/ensemble.toml
```

The members are written to `examples/50_delta_supply_ensemble/output/ensemble/` (`members.csv`, `sensitivity.csv`). `python examples/check_examples.py 50_delta_supply_ensemble` prints the measures to compare with the analog and draws `examples/50_delta_supply_ensemble/output/summary.png`.
