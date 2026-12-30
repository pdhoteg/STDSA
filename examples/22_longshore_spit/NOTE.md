# Longshore current at a coastal corner

**Setting.** Oblique swell from the east-south-east drives a current to the north along a sandy coast; the coast steps back west into a bay north of y = 6 km; no river, 3 ka. The waves, the slope of the land and the time are assumed.

**Nearest analog.** Sandy Hook, New Jersey, where such a current feeds a spit.

**What to check.** Longshore current to the north, about 1 m/s in the 200 to 300 m wide surf zone along both straight coasts (maps WAVE_CUR_VX_MAP and WAVE_CUR_VY_MAP); almost none on the oblique stretch between them, which lies in the lee of the waves. The straight coasts stay within 0.25 km of their start, because the bed starts from the beach profile of its sand. The oblique stretch starts steeper than that; it flattens and goes back by up to 0.3 km. The current does not carry sediment, so no spit grows.

Run (from the repository folder):

```bash
build/STDSA examples/22_longshore_spit/run.toml
```

The result is written to `examples/22_longshore_spit/output/result.gridb`. `python examples/check_examples.py 22_longshore_spit` prints the measures to compare with the analog and draws `examples/22_longshore_spit/output/summary.png`.
