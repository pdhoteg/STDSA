# Silled basin source rock: organic-rich mud under stagnant water

**Setting.** Hemipelagic clay and pelagic ooze rain on a shelf and into an enclosed basin; the water below its sills is stagnant and anoxic, so more of the organic carbon of the surface production (250 gC/m2/a) is buried there than on the oxic shelf.

**Nearest analog.** Cariaco Basin (Venezuela) and the Black Sea (laminated organic-rich muds); Kimmeridge Clay of the North Sea.

**What to check.** The water below the sills (more than 100 m of it in the basin) holds no oxygen (OXYGEN_MAP 0 from x = 5 to 12 km) all through the run, while the shelf and the open water beyond the eastern sill stay oxic (1). The basin floor aggrades 16-22 m of clay and ooze in 500 ka (3-4 cm/ka) and its TOC (TOC_MAP) is 7-8 %, rising to 17 % and more high on its flanks, where less mud dilutes the carbon; the oxic shelf has 1-2 % and the water outside the sill 0.6 %. The run buries about 147 Mt of organic carbon; with stagnant_depth = 0 (no stagnation) the same basin gets 0.3-0.4 % TOC and the run buries about 36 Mt. A few nodes on starved sills reach 20-28 % (0.1 % of the deposits). With twice the rounds of a step ([time] rounds) the final surface differs by 0.20 m rms.

Run (from the repository folder):

```bash
build/STDSA examples/44_silled_basin_source_rock/run.toml
```

The result is written to `examples/44_silled_basin_source_rock/output/result.gridb`. `python examples/check_examples.py 44_silled_basin_source_rock` prints the measures to compare with the analog and draws `examples/44_silled_basin_source_rock/output/summary.png`.
