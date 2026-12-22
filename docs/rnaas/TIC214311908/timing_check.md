# Timing and hold-out check: TIC 214311908 (2026-12-22)

Script: `timing_check.py`. Transit shape fixed at the MCMC median. Each transit's mid-time was fitted
on a ±90-min grid with free depth, and errors are Δχ² = 1 with white noise only (so they are
underestimated; see the χ² below).

## 1. Can recent sectors predict the old transits? Yes.

| trained on | predicts | stacked depth at the predicted times (model = 1) | same at 200 random phases | timing (measured − predicted) |
|---|---|---|---|---|
| S93, S103, S104 (2025–26) | S12, S39, S66 (2019–23), ~390 orbits back | **0.91 ± 0.08 (SNR 10.9)** | mean 0.00, max 0.33 | S39 −3 to −17 min, S66 −13/−16 min; prediction 1σ 9–16 min |
| S12, S39, S66 (2019–23) | S93, S103, S104 (2025–26) | **0.94 ± 0.06 (SNR 16.3)** | mean 0.02, max 0.36 | 0 to +12 min, prediction 1σ 6–8 min (one S103 transit hit by scattered light) |

The dip is where an ephemeris from the other half of the data says it should be, at the model depth,
in both directions. No random phase comes close. S12 (30-min cadence, SNR ≈ 2 per transit) cannot be
timed reliably.

Training on S103+S104 alone (one month) gives P to ±0.0008 d, too loose to extrapolate 6 years
(prediction 1σ = 1–8 h): uninformative, not a failure.

## 2. Transit times (O−C)

16 transits timed (one S103 transit, SNR 1.7, excluded). A linear ephemeris gives
**P = 5.691507 ± 0.000007 d**, χ² = 40 for 14 dof, O−C rms 18 min, driven by the two weakest
transits (S12 epoch −390: −65 min; SNR 2.6). No sign of timing variations beyond noise; white-noise
errors are too small by ~1.7×.

This timing period matches Brown (2026, Zenodo 10.5281/zenodo.23452846): 5.691506 ± 0.000011 d.
Our MCMC period, 5.691497 ± 0.000006 d, is 1.1σ lower. For 2027 the difference is about 2 min,
below the prediction uncertainty.

## 3. Per-transit depths

Consistent with one depth (9–25 ppt per transit, most 12–18); no odd/even pattern (see the table
printed by the script).
