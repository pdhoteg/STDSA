# Rift provenance fans: footwall, axial and dip-slope supply

**Setting.** A marine half-graben on a normal border fault fed from three sides: gravelly fans off the footwall, an axial river from the north and a small stream down the hanging-wall dip slope; the eroded footwall bedrock is a fourth source. [provenance] names the sources and the result maps the part of the deposit from each; two synthetic wells log the sources with depth.

**Box, time and river.** 16 x 10 km in cells of 100 m, 100 ka. Axial catchment 300 km2, footwall streams 50 km2, a third river 100 km2; erosion 0.05 to 0.1 mm/a (assumed); in flood 50 times the mean water (assumed).

**Nearest analog.** footwall fan deltas and axial deltas of the Gulf of Corinth rift (Greece) and the Gulf of Suez rift (Egypt), where clast and heavy-mineral provenance separates footwall from axial supply.

**What to check.** The border fault drops the hanging wall by up to 72 m and the rivers fill the trough with a wedge of up to 110 m (3.8 km3 of deposit, 22 % gravel, 41 % mud); after about 80 ka the basin is filled above sea level. The log gives the source of the deposit; from the PROV_ maps check_examples.py finds the axial river 1.68 km3 (44 %), the footwall fans 1.61 (43 %), the dip-slope stream 0.40 (11 %) and bedrock 0.10 (3 %: the footwall scarp and the dip slope eroded and reworked), and that the parts sum to 1 (within 2e-7). In provenance.png the footwall fans hold the ground along the fault (main source over 20 km2) and interfinger with axial sediment, which spreads south from the north end and is the main source over 50 km2; the dip-slope stream feeds the far side (17 km2). The wells log the sources with depth (PROV_ curves): W1_fault, 97.1 m, nearly all footwall (98 %); W2_axial, 66.1 m, axial 71 % and footwall 29 %. Run without [provenance] the model is the same to roundoff (channel paths, sensitive to roundoff, move a little); a [[measure]] with sources = "axial" gives the volume of the log.

Run (from the repository folder):

```bash
build/STDSA examples/53_rift_provenance_fans/run.toml
```

The result is written to `examples/53_rift_provenance_fans/output/result.gridb`. `python examples/check_examples.py 53_rift_provenance_fans` prints the measures to compare with the analog and draws `examples/53_rift_provenance_fans/output/summary.png`.
