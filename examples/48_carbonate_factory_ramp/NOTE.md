# Carbonate factory ramp: tropical shoal, cool-water ramp and mud mounds

**Setting.** Three carbonate factories grow on a ramp from the coast to 300 m of water over 100 ka at constant sea level, each a [[growth]] group with a factory preset for its depth and water-clarity curves: tropical (photozoan, 1 m/ka, light saturation in the top 20 m), cool-water (heterozoan, 0.2 m/ka, light-independent across the shelf to about 200 m) and mud mounds (microbial micrite, 0.4 m/ka below the agitated water, 20-300 m, on scattered patches given by a growth map).

**Nearest analog.** Lower Carboniferous (Mississippian) ramps of Ireland, Belgium and New Mexico: oolitic and skeletal shoals on the inner ramp, crinoidal skeletal sands on the mid ramp and Waulsortian mud mounds on the outer ramp.

**What to check.** The factories sort themselves by depth. The tropical one fills the inner ramp to sea level and builds a flat-topped platform that progrades as its margin catches up from deeper water: the platform edge (first node deeper than 5 m at y = 5 km) moves from x = 4.4 km at 20 ka to 6.5 km at 50 ka and 7.5 km at 100 ka, with the margin falling to -59 m within 1 km; its grains are 22-45 m thick at x = 4-7.5 km (1.72 km3). Cool-water skeletal sand peaks below it, 17-20 m (x = 7.5-10 km; 1.14 km3), thinning to nothing by 280 m. Mud mounds grow on their patches, up to 28 m high, their tops at 80 m of water (x = 10-11 km), more than 5 m thick on 25 km2 (0.28 km3, and 0.13 km3 of thinner mud), and none in the shallow water. With twice the rounds of a step ([time] rounds) the final surface differs by 0.10 m rms.

Run (from the repository folder):

```bash
build/STDSA examples/48_carbonate_factory_ramp/run.toml
```

The result is written to `examples/48_carbonate_factory_ramp/output/result.gridb`. `python examples/check_examples.py 48_carbonate_factory_ramp` prints the measures to compare with the analog and draws `examples/48_carbonate_factory_ramp/output/summary.png`.
