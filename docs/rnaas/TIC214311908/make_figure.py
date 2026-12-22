"""Figure 1 and parameters for the RNAAS note on TIC 214311908.

All fitted and derived numbers come from one MCMC run: the saved chain
data/followup/214311908/fit_samples.npz (the same run as fit.json). The CTOI script
(scripts/ctoi_TIC214311908.py) mixes it with a later rerun stored only in summary.json; the two
agree well within 1 sigma, but a paper should use one run.

Writes, next to this file:
    fig1.pdf / fig1.png    three panels: fold of all sectors with the model, depth per sector,
                           Gaia DR3 neighbours within 60" and why each is excluded
    parameters.json        medians and 16th/84th-percentile errors from the chain

Usage (from the project root):
    EXO_DATA=/path/to/data uv run --extra followup python docs/rnaas/TIC214311908/make_figure.py
EXO_DATA defaults to ./data.
"""

import importlib.util
import json
import os
import sys
from pathlib import Path

import batman
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
import astropy.units as u

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT))
from src.followup import masked_flatten  # noqa: E402

spec = importlib.util.spec_from_file_location("ctoi", ROOT / "scripts" / "ctoi_TIC214311908.py")
ctoi = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ctoi)

TIC, GAIA_TARGET = ctoi.TIC, ctoi.GAIA_TARGET
FU = Path(os.environ.get("EXO_DATA", ROOT / "data")) / "followup" / str(TIC)
PIX = ROOT / "docs" / "ctoi" / f"TIC{TIC}" / "pixel_dchi2.csv"  # PRF fit, sectors 39-104 summed
STAR = dict(rad=0.380658, mass=0.369492, teff=3301.0)  # TIC 8.2 (sector-104 target list)
R_EARTH_PER_R_SUN = 109.076


def pct(x):
    lo, m, hi = np.percentile(x, [16, 50, 84])
    return dict(value=float(m), plus=float(hi - m), minus=float(m - lo))


def parameters(chain):
    T0, P, k, b, la, q1, q2 = chain.T
    a = 10**la
    T14, T23 = ctoi.contact_times(chain)
    rng = np.random.default_rng(1)
    tt = np.linspace(-0.05, 0.05, 2001)
    depths = []
    for row in chain[rng.choice(len(chain), 400, replace=False)]:
        pm = ctoi.params(row)
        pm.t0 = 0.0
        depths.append(1 - batman.TransitModel(pm, tt).light_curve(pm).min())
    a_au = a * STAR["rad"] * 6.957e8 / 1.496e11
    rho = 3 * np.pi * a**3 / (6.674e-11 * (P * 86400) ** 2)  # kg m^-3
    rho_tic = STAR["mass"] * 1.989e30 / (4 / 3 * np.pi * (STAR["rad"] * 6.957e8) ** 3)
    fit = json.loads((FU / "fit.json").read_text())
    return {
        "source": "fit_samples.npz (single MCMC run, %d samples)" % len(chain),
        "period_d": pct(P),
        "epoch_bjd_tdb": pct(T0 + ctoi.BTJD0),
        "rp_rs": pct(k),
        "impact_parameter": pct(b),
        "a_rs": pct(a),
        "duration_t14_h": pct(T14 * 24),
        "depth_ppm": pct(np.array(depths) * 1e6),
        # fit.json propagates the TIC radius error; k * R* alone would understate it
        "rp_earth": dict(value=fit["rp_earth"]["median"], plus=fit["rp_earth"]["plus"],
                         minus=fit["rp_earth"]["minus"]),
        "rp_earth_rstar_fixed": pct(k * STAR["rad"] * R_EARTH_PER_R_SUN),
        "a_au": pct(a_au),
        "teq_k_albedo0": pct(STAR["teff"] * np.sqrt(1 / (2 * a))),
        "insolation_earth": pct(STAR["rad"] ** 2 * (STAR["teff"] / 5772) ** 4 / a_au**2),
        "stellar_density_ratio_fit_over_tic": pct(rho / rho_tic),
    }


def panel_fold(ax, axd, chain, med, par):
    P, T0 = med[1], med[0]
    T14, T23 = ctoi.contact_times(chain)
    dur = float(np.median(T14))
    d = masked_flatten(pd.read_parquet(FU / "multisector.parquet"), P, T0, dur)
    d = d[np.isfinite(d.flux_fit)]
    epoch = np.round((d.time - T0) / P)
    d["dt_h"] = (d.time - T0 - epoch * P) * 24
    pm = ctoi.params(med)
    pm.t0 = 0.0
    tm = np.linspace(-4, 4, 1000)
    model = batman.TransitModel(pm, tm / 24, supersample_factor=5, exp_time=200 / 86400).light_curve(pm)

    w = d[np.abs(d.dt_h) < 4]
    ax.plot(w.dt_h, (w.flux_fit - 1) * 1e3, ".", color="0.8", ms=1.5, zorder=0, rasterized=True)
    xb, yb, eb = ctoi.binned(w.dt_h.to_numpy(), (w.flux_fit.to_numpy() - 1) * 1e3, np.arange(-4, 4.01, 1 / 6))
    ax.errorbar(xb, yb, eb, fmt="o", color="k", ms=3, lw=1, label="10-min bins")
    ax.plot(tm, (model - 1) * 1e3, "C3-", lw=1.8, label="transit model")
    ax.set_xlim(-4, 4); ax.set_ylim(-28, 12)
    ax.set_xlabel("Hours from mid-transit"); ax.set_ylabel("Relative flux [ppt]")
    ax.set_title(f"(a) TESS Sectors 12–104 folded at P = {P:.5f} d", fontsize=9, loc="left")
    ax.legend(fontsize=7, loc="lower left", frameon=False)

    t23 = float(np.median(T23)) * 24
    rows = []
    for sec, g in d.groupby("sector"):
        intr = g[np.abs(g.dt_h) < t23 / 2].flux_fit
        oot = g[(np.abs(g.dt_h) > dur * 24) & (np.abs(g.dt_h) < 6)].flux_fit
        if len(intr) >= 2:
            rows.append((sec, (oot.mean() - intr.mean()) * 1e3,
                         np.hypot(intr.std() / np.sqrt(len(intr)), oot.std() / np.sqrt(len(oot))) * 1e3))
    rows = np.array(rows)
    axd.errorbar(range(len(rows)), rows[:, 1], rows[:, 2], fmt="o", color="k", ms=4, lw=1)
    axd.axhline((1 - model.min()) * 1e3, color="C3", lw=1.2, label="model")
    axd.axhline(0, color="0.6", lw=0.6)
    axd.set_xticks(range(len(rows)), [f"{int(r)}\n{ctoi.SECTOR_YEAR[int(r)]}" for r in rows[:, 0]], fontsize=7)
    axd.set_xlabel("Sector"); axd.set_ylabel("Depth [ppt]")
    axd.set_title("(b) Depth in each sector", fontsize=9, loc="left")
    axd.legend(fontsize=7, frameon=False, loc="lower right")


def panel_neighbours(ax, par):
    g = pd.read_csv(FU / "gaia_dr3_60arcsec.csv")
    tgt = g[g.Source == GAIA_TARGET].iloc[0]
    c0 = SkyCoord(tgt.RA_ICRS * u.deg, tgt.DE_ICRS * u.deg)
    g["sep"] = c0.separation(SkyCoord(g.RA_ICRS.values * u.deg, g.DE_ICRS.values * u.deg)).arcsec
    g = g[g.Source != GAIA_TARGET].copy()
    depth = par["depth_ppm"]["value"] / 1e6
    g["needed"] = depth * 10 ** (0.4 * (g.Gmag - tgt.Gmag))
    shape_lim = json.loads((FU / "pixel_excluded.json").read_text())["shape_limit_dm_99.7"]
    g["dchi2"] = g.Source.map(pd.read_csv(PIX).set_index("ID").dchi2)

    faint = g.needed > 1
    pix = ~faint & (g.dchi2 > 25)
    star31 = g.Source == 5925373272827260544  # 3.1" star: shape disfavours it at ~3.5 sigma only (T band)
    shape = ~faint & ~pix & (g.Gmag - tgt.Gmag > shape_lim) & ~star31
    rest = ~faint & ~pix & ~shape
    ax.scatter(g.sep[faint], g.needed[faint] * 100, s=6, color="0.75", label="too faint (> 100% eclipse)")
    ax.scatter(g.sep[pix], g.needed[pix] * 100, s=28, color="C3", marker="D",
               label="excluded by PRF fit (Δχ² > 25)")
    ax.scatter(g.sep[shape], g.needed[shape] * 100, s=24, color="C0", marker="s",
               label=f"excluded by transit shape (ΔG > {shape_lim:.1f})")
    if rest.any():
        ax.scatter(g.sep[rest], g.needed[rest] * 100, s=34, facecolor="none", edgecolor="k", lw=1.2,
                   label="still open (3.1\" star: shape disfavours at ≈3.5σ)")
    labels = {5925373272850782208: ("co-moving companion", (6, -3)), 5925373268528684288: ("LPV", (6, -3)),
              5925373272827260544: ('3.1"', (-4, -11)), 5925373272827262208: ('5.7"', (2, -11))}
    for sid, (name, off) in labels.items():
        m = g.Source == sid
        if m.any():
            ax.annotate(name, (g.sep[m].iloc[0], g.needed[m].iloc[0] * 100), xytext=off,
                        textcoords="offset points", fontsize=6.5)
    ax.axhline(100, color="k", lw=0.8)
    ax.axvline(21, color="0.5", ls=":", lw=0.8)
    ax.text(21.8, 0.07, "1 TESS pixel", fontsize=6.5, color="0.4")
    ax.set_yscale("log"); ax.set_ylim(0.05, 1e6); ax.set_xlim(0, 62)
    ax.set_xlabel("Separation from target [arcsec]")
    ax.set_ylabel("Eclipse depth needed [%]")
    ax.set_title('(c) Gaia DR3 sources within 60"', fontsize=9, loc="left")
    ax.legend(fontsize=6.5, loc="upper center", ncol=2, frameon=False)


def main():
    chain = np.load(FU / "fit_samples.npz")["chain"]  # T0, P, k, b, log10(a/R*), q1, q2
    med = np.median(chain, axis=0)
    par = parameters(chain)
    (HERE / "parameters.json").write_text(json.dumps(par, indent=2))

    plt.rcParams.update({"font.size": 8, "axes.linewidth": 0.7})
    fig = plt.figure(figsize=(7.1, 5.4))
    gs = fig.add_gridspec(2, 2, width_ratios=[1.6, 1], height_ratios=[1, 1], hspace=0.45, wspace=0.28)
    panel_fold(fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1]), chain, med, par)
    panel_neighbours(fig.add_subplot(gs[1, :]), par)
    for ext in ("pdf", "png"):
        fig.savefig(HERE / f"fig1.{ext}", dpi=300, bbox_inches="tight")
    print(json.dumps({k: v for k, v in par.items()}, indent=1))


if __name__ == "__main__":
    os.chdir(ROOT)
    main()
