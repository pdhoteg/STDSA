# Pinnacle depth imaging: reefs seen in time and in depth

**Setting.** Isolated reefs keep up with a 60 m rise on a drowning ramp; after the run a dip line through three of them and a cube around one are modelled as zero-offset seismic (exploding reflector) and migrated to depth with PSPI.

**Nearest analog.** seismic imaging of Silurian pinnacle reefs (Michigan Basin) and Miocene build-ups (Central Luconia, Sarawak), where fast carbonate over slow mud pulls up the reflections below.

**What to check.** Reefs grow on the seeded knolls up to 81 m high and keep up with the rise (99 % carbonate); the ramp between them drowns under 70-95 m of water with a thin drape of mud (1.5 m at W2_ramp). W1_pinnacle: 76.0 m of reef in 44.1 ms (3442 m/s). In depth_imaging.png the time sections show the velocity pull-up: the top of the basement comes 60 ms earlier under the thickest reef than under the ramp, though its depth differs by less than 1 m. The zero-offset section (exploding reflector, with diffractions from the steep flanks) matches the convolution trace where the layers are flat (median r = 1.0000, least 0.997 on the flanks). The PSPI depth image puts the top of the basement flat again, at its true depth within 2.6 m on average (one depth sample is 3.8 m) where the deposit is thicker than a quarter wavelength; the cube (31 x 31 traces around the middle pinnacle, migrated in 3D) within 3.2 m. Try velocity_scale = 0.9: the time sections stay the same and the image comes out 10 % too shallow (the basement under W1_pinnacle at 68.9 m instead of 76.6 m below the datum).

Run (from the repository folder):

```bash
build/STDSA examples/61_pinnacle_depth_imaging/run.toml
```

The result is written to `examples/61_pinnacle_depth_imaging/output/result.gridb`. `python examples/check_examples.py 61_pinnacle_depth_imaging` prints the measures to compare with the analog and draws `examples/61_pinnacle_depth_imaging/output/summary.png`.
