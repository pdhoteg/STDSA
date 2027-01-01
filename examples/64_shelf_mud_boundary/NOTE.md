# Sand and mud on a shelf with high waves

**Setting.** An open shelf and the upper slope, 32 km across and 20 km along the coast in cells of 200 m, land in the east. Depths are read from a published map of the analog. The waves are the mean ones of the analog, 2.4 m and 11.1 s, half the time from 20° to either side of straight onto the coast (directions assumed). The run lasts 100 years, as the measured rates of the analog do, at a constant sea level. The river mud comes as a rain along the whole coast, 187 m3 per metre of coast and year, because currents that carry it along the shelf are not in the model: 14 Mt a year (Sommerfield and Nittrouer 1999), halved after Warrick (2014), over the 30 km of the flood deposit of 1995 (Wheatcroft et al. 1996). The distance over which the rain falls off (5 km) and the start bed, 10 m of sand of 0.15 mm with 5 % mud, are assumed.

**Nearest analog.** the shelf off the Eel River, northern California, USA (George and Hill 2008; Sommerfield and Nittrouer 1999).

**What to check.** **Where sand turns to mud:** at 71 m of water in the run. Measured: 55 m (George and Hill 2008), 50 to 60 m (Wiberg 2000). **The run is about 16 m too deep.** Nothing is fitted: the limit of 0.08 Pa and the mean waves are published values. With a limit of 0.1 Pa the boundary lies at 63 m. Without the table [wave_mud] the floor is mud from 10 m of water outward. The depth stays within 0.2 m with half the cells, half the steps, less than half the mud, ten times the time, storms of 6 and 12 m, or waves from 40° to the side. **Not as in the analog:** the shelf keeps 86 % of the mud; measured are about 20 % (Sommerfield and Nittrouer 1999) to 50 % (Warrick 2014). So mud piles up too fast just below the boundary: 5 cm a year, measured 0.5 to 1.4; at the edge of the shelf 0.4 cm a year, measured 0.2 to 0.3. Currents along the shelf and dense mud that flows down the slope, which spread the mud in nature, are not in the model.

Run (from the repository folder):

```bash
build/STDSA examples/64_shelf_mud_boundary/run.toml
```

The result is written to `examples/64_shelf_mud_boundary/output/result.gridb`. `python examples/check_examples.py 64_shelf_mud_boundary` prints the measures to compare with the analog and draws `examples/64_shelf_mud_boundary/output/summary.png`.
