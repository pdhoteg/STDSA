# Deltaic reservoir export: corner-point grid, horizon grids and layer table

**Setting.** Two rivers build a wave-influenced delta on a shelf through a 12 m fall and rise of sea level, with compaction, facies (channel and delta-front sands net) and the source of the deposit; after the run the final layers are exported as an Eclipse corner-point grid (model.grdecl: geometry, ACTNUM, PORO, grain fractions, facies, NTG, sources), the horizons as ZMAP+ and CPS-3 grids and as points, and the layers as a table.

**Box, time and river.** 80 x 50 km in cells of 500 m, 60 ka. Two rivers of 200 and 100 m3/s, 1.3 Mt/a in all (assumed); in flood 4 times the mean water (assumed).

**Nearest analog.** the forced-regressive and transgressive deltaic wedges of the Late Pleistocene Rhone and Ebro shelves, built into reservoir grids for flow simulation and geomodelling.

**What to check.** The two rivers build one delta plain 24 km out over the shelf: 46 km3 of deposit, up to 38 m, 60 % from the northern river, 39 % from the southern and 1.5 % from the shelf, reworked by the waves. The log gives the facies (floodplain 51 %, channel sand 24 %, shelf mud 16 %, prodelta 4 %, delta front 4 %) and the net, and lists the five exported files. model.grdecl is a corner-point grid of 160 x 100 x 12 cells (one per node and step, K = 1 the top): check_examples.py reads it back and finds the corner depths within 0.5 mm of the mean of the horizons around each corner, no corner with its base above its top, about 104000 active cells (every layer of 1 cm or more) holding 46.30 of the 46.32 km3, PORO within 5e-5 of the Athy law of [compaction] worked out again from the grain fractions and depths (0.42 to 0.70, pore volume 26.7 km3), FACIES and NETBODY as in the result in every active cell, NTG giving 13.0 km3 of net (net-to-gross 0.28, 88 % of it in one body: the connected channel sands) and PROV1-3 within 5e-5 of the PROV_ maps. The 13 horizons of model_zmap/ (ZMAP+), model_cps/ (CPS-3) and model.xyz, the top in model.zmap and model.cps, and the thickness and porosity of the 192000 rows of model.csv all match the result within 5e-5 m. reservoir.png shows the cells along the sandy river by porosity and by net, and the top horizon read from model.zmap.

Run (from the repository folder):

```bash
build/STDSA examples/57_deltaic_reservoir_export/run.toml
```

The result is written to `examples/57_deltaic_reservoir_export/output/result.gridb`. `python examples/check_examples.py 57_deltaic_reservoir_export` prints the measures to compare with the analog and draws `examples/57_deltaic_reservoir_export/output/summary.png`.
