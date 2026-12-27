"""Does the Mira's pulsation bias our per-transit depths? (raised by R. Brown, 2026-12-27)

QLP deblends by subtracting a fixed, catalogue-based share of the aperture flux. The Mira (TIC 214311906)
pulsates, so the deblended target flux drifts, and a depth measured as a RATIO (flux / trend) is diluted
when the trend is high and inflated when it is low. The absolute drop is unaffected, so
depth x local trend level is the dilution-corrected depth (assuming the catalogue flux of the target is right).

Run: EXO_DATA=/home/jj/Desktop/science-projects/exoplanets-research/data uv run python docs/rnaas/TIC214311908/dilution_check.py
"""
import os
from pathlib import Path

import numpy as np
import pandas as pd

D = Path(os.environ["EXO_DATA"]) / "followup" / "214311908"
P, T0 = 5.691497318194653, 2460852.298843307 - 2457000  # MCMC median (parameters.json), BTJD
T14, T23 = 1.709 / 24, 1.2 / 24  # d; T23 approximate, only the flat bottom is averaged

d = pd.read_parquet(D / "multisector.parquet")
d["dt"] = (d.time - T0 + P / 2) % P - P / 2
d["epoch"] = np.round((d.time - T0) / P).astype(int)
rows = []
for (sec, n), g in d.groupby(["sector", "epoch"]):
    i, o = np.abs(g.dt) < T23 / 2, (np.abs(g.dt) > T14) & (np.abs(g.dt) < 0.25)
    if i.sum() < 2 or o.sum() < 5:
        continue
    ratio = g.flux[o].mean() - g.flux[i].mean()
    lvl = g.trend[i].mean()
    rows.append((sec, n, lvl, ratio * 1e6, ratio * lvl * 1e6, int(i.sum())))
r = pd.DataFrame(rows, columns=["sector", "epoch", "trend_level", "depth_ratio_ppm", "depth_corrected_ppm", "n_in"])
print(r.round(3).to_string(index=False))
for c in ["depth_ratio_ppm", "depth_corrected_ppm"]:
    print(f"{c}: weighted mean {np.average(r[c], weights=r.n_in):.0f}, scatter {r[c].std():.0f}, "
          f"corr with trend level {np.corrcoef(r.trend_level, r[c])[0, 1]:+.2f}")
print(r.groupby("sector")[["trend_level", "depth_ratio_ppm", "depth_corrected_ppm"]].mean().round(2))
