# Mira dilution check: TIC 214311908 (2026-12-27)

Script: `dilution_check.py`. Raised by R. Brown, who suspected that QLP's fixed, catalogue-based deblending can't
follow the Mira's pulsation (TIC 214311906 is 6–14× brighter than the target in the TESS band and inside its aperture).

**Result: he is right about the per-transit depths, but the mean depth barely moves.**
- The QLP flux itself swings from 0.52 to 1.55 within a sector (5th–95th percentile), which is the Mira leaking through.
- Depth measured as a ratio (flux / trend) anticorrelates with the local trend level: r = −0.70 over 17 transits.
- Multiplying by the local trend level (i.e. using the absolute drop) removes the correlation (r = −0.02) and
  cuts the transit-to-transit scatter from 3,270 to 2,390 ppm.
- Weighted mean depth: 14,013 ppm (ratio) vs 14,079 ppm (corrected), a change of 0.5%. The fitted radius
  (4.8 ± 0.4 R⊕) and the hold-out test (stacked-depth ratios 0.91 and 0.94) are not affected at that level.
  The hold-out was not re-run with corrected depths.
- Caveat: the correction assumes the TIC/QLP estimate of the target's own flux is right. An error there
  scales every depth by the same factor, and only a model of the Mira's flux (as in Brown's archive) can fix it.
- Simple box estimate (flat bottom, ±6 h out-of-transit), so the absolute values are ~7% below the MCMC depth (15,118 ppm).

## Per transit and per sector
```
 sector  epoch  trend_level  depth_ratio_ppm  depth_corrected_ppm  n_in
     12   -390        1.091        10519.417            11471.884     2
     12   -387        0.804        13591.195            10931.903     2
     39   -261        0.985        17149.445            16887.766     8
     39   -260        1.143        11338.070            12964.350     7
     39   -259        0.880        16775.057            14758.795     7
     39   -258        1.168        12261.650            14319.856     6
     66   -132        1.039        12813.942            13310.535    22
     66   -129        1.003        16059.490            16100.620    20
     93     -3        1.026        14927.008            15317.431    21
     93     -1        1.135        14590.049            16563.192    22
     93      0        0.869        14390.543            12508.132    22
    103     53        1.518         6934.673            10526.171    21
    103     54        0.931        11355.866            10577.434    22
    103     57        0.748        20240.947            15144.171    20
    104     58        1.339        13062.700            17495.650    21
    104     59        0.867        18573.471            16103.015    21
    104     61        0.974        11377.784            11083.393    21
depth_ratio_ppm: weighted mean 14013, scatter 3272, corr with trend level -0.70
depth_corrected_ppm: weighted mean 14079, scatter 2389, corr with trend level -0.02
        trend_level  depth_ratio_ppm  depth_corrected_ppm
sector                                                   
12             0.95         12055.31             11201.89
39             1.04         14381.06             14732.69
66             1.02         14436.72             14705.58
93             1.01         14635.87             14796.25
103            1.07         12843.83             12082.59
104            1.06         14337.99             14894.02
```
