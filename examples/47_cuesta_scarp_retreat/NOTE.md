# Cuesta scarp retreat: rivers cutting layered rock

**Setting.** A coastal upland rises in the west (0.2 m/ka at the west edge, nothing from x = 10 km) over 500 ka while rain (1 m/a of runoff) cuts it by stream power; the rock under it is four layers dipping 5 % east, two weak shales (4 x the erodibility, shedding mud) and two hard sandstones (0.15 x, shedding sand), set by [[bedrock_unit]] base maps; the layers stay fixed in the rising rock, so the rivers strip the weak rock off the hard and cut valleys through the layers.

**Nearest analog.** cuestas and retreating escarpments of gently dipping layered rock, such as the Book Cliffs and the Grand Staircase of the Colorado Plateau (Utah) and the Cotswold and Chiltern escarpments of southern England.

**What to check.** BEDROCK_UNIT_MAP shows five belts of rock from the start, and all of them stay to the end. After 500 ka the rock below the units crops out over 32 km2, the lower sandstone over 28, the middle shale over 10 (14 at 100 ka) and the upper sandstone over 16. Rivers have worn the middle shale down to a plain at 34 m on average; the upper sandstone stands above it as a ridge with its scarp to the west and its long slope to the east, a cuesta. The hard rock holds the upland up: the crest is 201 m high at the end against 165 m in a run without the units (the same input with no [[bedrock_unit]]). The thickness of the layers (71 m each) is a choice, not taken from an analog. With [time] rounds = 2 the surface differs by 7 m rms and the belts by 1 km2 at most.

Run (from the repository folder):

```bash
build/STDSA examples/47_cuesta_scarp_retreat/run.toml
```

The result is written to `examples/47_cuesta_scarp_retreat/output/result.gridb`. `python examples/check_examples.py 47_cuesta_scarp_retreat` prints the measures to compare with the analog and draws `examples/47_cuesta_scarp_retreat/output/summary.png`.
