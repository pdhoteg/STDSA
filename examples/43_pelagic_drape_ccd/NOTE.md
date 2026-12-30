# Pelagic drape and CCD: hemipelagic mud, carbonate ooze and a condensed basin floor

**Setting.** A sediment-starved margin where only rain arrives: hemipelagic mud, 0.3 m/ka at the shore falling off over 2.5 km, and pelagic carbonate ooze (80 % carbonate, 20 % clay) at 0.03 m/ka; the carbonate dissolves below the lysocline (900 m) and none reaches the floor below the CCD (1400 m).

**Nearest analog.** Pleistocene hemipelagic drape of the northern Gulf of Mexico slope; carbonate ooze above the CCD and red clay below it on the flanks of the Ontong Java Plateau.

**What to check.** The rain (PELAGIC_MAP, row "pelagic" of the volume balance, 2.0 km3) drapes the whole margin below 20 m of water: up to 53 m on the upper slope (x = 5-6 km, 0.11 m/ka), 24 m at 1 km depth and only 4-7 m on the basin floor in 500 ka, a condensed section of 8-14 m/Ma; the inner shelf gets little (the rain ramps up from 20 to 100 m of water). The ooze in the top layer rises offshore as the hemipelagic clay thins, from 13 % on the outer shelf to 35-40 % at 0.7-1.2 km depth, and vanishes below the CCD (x > 9 km, deeper than 1.4 km), where only clay is laid down (the composition map shows the carbonate belt on the slope). Without [pelagic] the slope and basin get nothing. With twice the rounds of a step ([time] rounds) the final surface differs by 0.12 m rms.

Run (from the repository folder):

```bash
build/STDSA examples/43_pelagic_drape_ccd/run.toml
```

The result is written to `examples/43_pelagic_drape_ccd/output/result.gridb`. `python examples/check_examples.py 43_pelagic_drape_ccd` prints the measures to compare with the analog and draws `examples/43_pelagic_drape_ccd/output/summary.png`.
