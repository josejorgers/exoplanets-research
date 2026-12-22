"""Per-transit times, O-C, and hold-out prediction test for TIC 214311908 (2026-12-22).

Run from the project root: uv run --extra followup python docs/rnaas/TIC214311908/timing_check.py
Needs the data/ folder (path set in FU below). Results: timing_check.md.
"""
import json, sys
import numpy as np, pandas as pd, batman
sys.path.insert(0, "/home/jj/Desktop/portfolio/projects/exoplanets-research")
from src.followup import masked_flatten

FU = "/home/jj/Desktop/science-projects/exoplanets-research/data/followup/214311908/"
ch = np.load(FU + "fit_samples.npz")["chain"]
T0f, Pf, k, b, la, q1, q2 = np.median(ch, axis=0)
a = 10**la
ms = pd.read_parquet(FU + "multisector.parquet")
DUR = 1.71 / 24


def model(t, tc, cad):
    pm = batman.TransitParams()
    sq = np.sqrt(q1)
    pm.t0, pm.per, pm.rp, pm.a, pm.inc, pm.ecc, pm.w = tc, Pf, k, a, np.degrees(np.arccos(b / a)), 0., 90.
    pm.limb_dark, pm.u = "quadratic", [2 * sq * q2, sq * (1 - 2 * q2)]
    return batman.TransitModel(pm, t, supersample_factor=max(1, int(round(cad / 40))), exp_time=cad / 86400).light_curve(pm)


def per_transit(P, T0, label):
    d = masked_flatten(ms, P, T0, DUR)
    d = d[np.isfinite(d.flux_fit)]
    rows = []
    for sec, g in d.groupby("sector"):
        cad = float(g.cadence_s.iloc[0])
        oot = np.abs(((g.time - T0 + P / 2) % P) - P / 2) > DUR
        sig = 1.4826 * np.median(np.abs(g.flux_fit[oot] - np.median(g.flux_fit[oot])))
        for n in np.unique(np.round((g.time - T0) / P)):
            tp = T0 + n * P
            w = g[np.abs(g.time - tp) < 0.25]
            intr = np.abs(w.time - tp) < DUR / 2
            if intr.sum() < max(2, 0.5 * DUR * 86400 / cad) or (np.abs(w.time - tp) > DUR).sum() < 5:
                continue  # transit not covered
            t, f = w.time.to_numpy(), w.flux_fit.to_numpy()
            grid = tp + np.linspace(-90, 90, 721) / 1440
            chi = []
            for tc in grid:
                m = model(t, tc, cad) - 1
                s = np.sum(m * (f - 1)) / np.sum(m * m)  # free depth scale
                chi.append(np.sum((f - 1 - s * m) ** 2) / sig**2)
            chi = np.array(chi)
            i = np.argmin(chi)
            ok = chi <= chi[i] + 1
            m0 = model(t, tp, cad) - 1
            s0 = np.sum(m0 * (f - 1)) / np.sum(m0 * m0)
            s0e = sig / np.sqrt(np.sum(m0 * m0))
            rows.append(dict(sector=int(sec), epoch=int(n), t_pred=tp, t_obs=grid[i],
                             t_err=(grid[ok].max() - grid[ok].min()) / 2, dchi2_null=chi.max() - chi[i],
                             depth_at_pred=s0 * (1 - model(np.array([tp]), tp, cad)[0]) * 1e3,
                             depth_snr_at_pred=s0 / s0e))
    return pd.DataFrame(rows)


def linfit(df):
    w = 1 / df.t_err**2
    A = np.vstack([np.ones(len(df)), df.epoch]).T
    cov = np.linalg.inv(A.T @ (A * w.to_numpy()[:, None]))
    p = cov @ A.T @ (w * df.t_obs)
    return p, cov


out = {}
# 1. all transits, full ephemeris
allt = per_transit(Pf, T0f, "all")
good = allt[allt.t_err < 0.03]
p, cov = linfit(good)
oc = (good.t_obs - (p[0] + p[1] * good.epoch)) * 1440
chi2 = np.sum((oc / (good.t_err * 1440)) ** 2)
print("== per-transit fit (full ephemeris) ==")
print(allt.assign(oc_min=(allt.t_obs - (p[0] + p[1] * allt.epoch)) * 1440, err_min=allt.t_err * 1440)
      [["sector", "epoch", "oc_min", "err_min", "depth_at_pred", "depth_snr_at_pred", "dchi2_null"]].round(2).to_string())
print(f"linear ephemeris from {len(good)} timed transits: P = {p[1]:.6f} ± {np.sqrt(cov[1,1]):.6f}, chi2 = {chi2:.1f} for {len(good)-2} dof, O-C rms = {oc.std():.1f} min")

# 2. hold-out: ephemeris from recent sectors only -> predict 2019-2023
for train, test in [([93, 103, 104], [12, 39, 66]), ([12, 39, 66], [93, 103, 104]), ([103, 104], [12, 39, 66, 93])]:
    tr = good[good.sector.isin(train)]
    pt, ct = linfit(tr)
    # re-measure the old sectors with the light curve re-flattened on the TRAINING ephemeris
    re = per_transit(pt[1], pt[0], "holdout")
    te = re[re.sector.isin(test)]
    pred = pt[0] + pt[1] * te.epoch
    perr = np.sqrt(ct[0, 0] + te.epoch**2 * ct[1, 1] + 2 * te.epoch * ct[0, 1]) * 1440
    print(f"\n== train on {train} (P = {pt[1]:.6f} ± {np.sqrt(ct[1,1]):.6f}) -> predict {test} ==")
    for sec, g in te.groupby("sector"):
        gp = pred[g.index]; ge = perr[g.index]
        dt = (g.t_obs - gp) * 1440
        tot_snr = np.sqrt(np.sum(np.clip(g.depth_snr_at_pred, 0, None) ** 2))
        print(f"  S{sec}: {len(g)} transits; prediction 1σ = {ge.mean():.0f} min; measured − predicted = "
              + ", ".join(f"{x:+.0f}±{e*1440:.0f}" for x, e in zip(dt, g.t_err))
              + f" min; depth at the PREDICTED time = {np.average(g.depth_at_pred, weights=g.depth_snr_at_pred.clip(0.1)):.1f} ppt,"
              f" combined SNR {tot_snr:.1f}")
    # weighted mean depth at predicted times across all test transits, and a null: same at random phases
    d = masked_flatten(ms, pt[1], pt[0], DUR)
    d = d[np.isfinite(d.flux_fit) & d.sector.isin(test)]
    def stack_depth(T):
        num = den = 0.0
        for sec, g in d.groupby("sector"):
            cad = float(g.cadence_s.iloc[0])
            ph = ((g.time - T + pt[1] / 2) % pt[1]) - pt[1] / 2
            oot = np.abs(ph) > DUR
            sig = 1.4826 * np.median(np.abs(g.flux_fit[oot] - np.median(g.flux_fit[oot])))
            m = model(ph.to_numpy() + T, T, cad) - 1
            num += np.sum(m * (g.flux_fit - 1)) / sig**2; den += np.sum(m * m) / sig**2
        return num / den, 1 / np.sqrt(den)
    s, se = stack_depth(pt[0])
    rng = np.random.default_rng(0)
    null = np.array([stack_depth(pt[0] + rng.uniform(0.1, 0.9) * pt[1])[0] for _ in range(200)])
    print(f"  stacked: depth scale at predicted times = {s:.2f} ± {se:.2f} (1 = model, SNR {s/se:.1f});"
          f" at 200 random phases: mean {null.mean():.2f}, max {null.max():.2f}")
