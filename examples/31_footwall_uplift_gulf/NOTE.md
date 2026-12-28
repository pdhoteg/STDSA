# Footwall uplift gulf: elastic dislocation on a rift margin

**Setting.** A normal fault (dip 50, from the surface to 10 km depth) moves an elastic crust: the hanging wall subsides and the footwall rises, both fading over several km (Okada solution, slip tapered toward the fault tips); rivers cross the rising footwall into the deepening gulf.

**Box, time and river.** 16 x 10 km in cells of 100 m, 100 ka. Two catchments of 150 km2, erosion 0.15 mm/a; Corinth 0.18 to 0.55 mm/a; in flood 50 times the mean water (assumed).

**Nearest analog.** southern margin of the Gulf of Corinth (Greece): uplifted footwall terraces and Gilbert-type fan deltas.

**What to check.** The log gives the response: at most 0.65 m of hanging-wall subsidence and 0.14 m of footwall uplift per m of slip, at the fault centre (step about sin(50) = 0.77 of the slip), less toward the tips. After 150 m of slip the footwall next to the fault has risen about 17 m, still about 9 m 2.5 km away, and the hanging wall has sunk about 85 m, still 20 m 8 km away: broad, smooth flanks, unlike the decay profile. The rivers cut into the rising upland and build fan deltas that merge into one body along the fault, 110 m thick at the fault and up to 177 m at its front, 5.7 km out in the deep gulf (7.9 km3, one third gravel).

Run (from the repository folder):

```bash
build/STDSA examples/31_footwall_uplift_gulf/run.toml
```

The result is written to `examples/31_footwall_uplift_gulf/output/result.gridb`. `python examples/check_examples.py 31_footwall_uplift_gulf` prints the measures to compare with the analog and draws `examples/31_footwall_uplift_gulf/output/summary.png`.
