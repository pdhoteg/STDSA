# Gulf rift checkpoints: a long rift run written in four restartable parts

**Setting.** Two en-echelon normal faults that hard-link half way through the run, a river through the relay ramp and a footwall stream, waves from the east, compaction, flexure of the plate under the fill and water, facies and a synthetic well; [checkpoint] writes the full state every 15 steps (keep = "all"), and STDSA --restart continues the run from any of them.

**Box, time and river.** 16 x 10 km in cells of 100 m, 120 ka. Catchments of 150 and 50 km2, erosion 0.1 mm/a; the Gulf of Corinth has 0.18 to 0.55 mm/a; in flood 50 times the mean water (assumed).

**Nearest analog.** the linked border faults and fan deltas of the Gulf of Corinth rift (Greece), simulated as long runs that are stopped and continued.

**What to check.** The run writes four checkpoints, result_15.ckpt to result_60.ckpt next to the result: the log names each with its size (16, 30, 43 and 56 MB: the state grows with the layers of every column). The model itself is a linked rift: the faults link at 50 ka (joined length 9.7 km) and speed up; 4.0 km3 of deposit, up to 123 m in the hanging walls, builds the coast 6.1 km out, and the plate is bent down 1.9 to 3.1 m under it; facies: fan-delta top 63 % and front 13 % (net), prodelta 10 %, alluvial mud 12 %, basin mud 2 %, net-to-gross 0.76, nearly all the sand in one body. Restarting with STDSA --restart examples/55_gulf_rift_checkpoints/output/result_30.ckpt examples/55_gulf_rift_checkpoints/run.toml cuts the result back to step 30 (check_examples.py lists each checkpoint, its step and the part of the result written up to it) and runs steps 31 to 60 again: result and well log are the same bytes as the full run, from any of the four, in less time (ctest restarts from each). With --set time.step_count=70 the step-60 checkpoint continues the run to 140 ka, the same bytes as a 70-step run. A restart is refused, with a message, when a parameter differs (e.g. --set flexure.elastic_thickness=4000), when the result file is not the one written up to the checkpoint, when the run is shorter than the checkpoint, when the checkpoint is damaged, and when a file the run reads has changed (the initial state differs). The same restart, from the middle of the run, gives the same bytes for every other example (50 and 51 run ensembles).

Run (from the repository folder):

```bash
build/STDSA examples/55_gulf_rift_checkpoints/run.toml
```

The result is written to `examples/55_gulf_rift_checkpoints/output/result.gridb`. `python examples/check_examples.py 55_gulf_rift_checkpoints` prints the measures to compare with the analog and draws `examples/55_gulf_rift_checkpoints/output/summary.png`.
