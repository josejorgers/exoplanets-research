# RNAAS draft: TIC 214311908

**Status: draft v2 (2026-12-24; v1 2026-12-02), written by Claude from `docs/ctoi/TIC214311908/` and the
sector-104 review. Numbers checked against the original data on 2026-12-02 (see "Number check"
at the end). Not submitted.** Before you submit:

- [ ] **Rewrite it in your own words.** Fitted and derived numbers come from
  `parameters.json` (one MCMC run), not from `ctoi_parameters.json`; see "Number check". AAS journals allow AI-assisted writing only if the authors take full
  responsibility and disclose it (check the current AAS policy text). arXiv withdrew an amateur
  TESS candidate paper on 2026-10-22 (arXiv:2610.28575) for breaking its generative-AI rules.
- [x] **Brown (2026) found the same candidate independently** (Zenodo 10.5281/zenodo.23452846,
  published 2026-12-14; ours 2026-10-21). Done (2026-12-24): our own note, citing his report as an
  independent detection, no joint authorship (he has not replied to the 2026-12-22 email). His
  numbers are quoted only to compare with ours. If he replies and wants a joint note, rework from here.
- [x] Hold-out timing test added to §2 (`timing_check.md`).
- [ ] ExoFOP check: our detection and vetting rest on published methods (TLS, wotan, TRICERATOPS,
  batman, emcee). Brown's DR4 FPP is quoted as his result, not as our method, so it does not
  affect that rule.
- [ ] Check every reference in ADS (the volume and page numbers below are from memory).
- [ ] Word count ≤ 1,500, counting title, abstract (≤ 150), headers, caption, acknowledgments
  and references. The AAS word count is final. The draft below is about 1,400 words including
  references, so there is little room to add text.
- [x] **One figure OR one table, not both.** Done: `fig1.pdf` (vector, for submission) and
  `fig1.png`, made by `make_figure.py` (command in its docstring; needs the `data/` folder).
  Three panels: fold of all sectors with the model, depth per sector, Gaia neighbours and why
  each is excluded. 7.1 × 5.4 in, so it fits one page with its caption. The parameters are in
  the text, so no table is needed. The PRF difference-image panel did not fit: it stays in the
  Zenodo material (`docs/ctoi/TIC214311908/fig2_pixels.png`).
- [ ] Why this route: ExoFOP accepts a community candidate from an RNAAS note only if the
  detection and vetting methods are already published in peer-reviewed journals and the note
  cites them (TLS, wotan, TRICERATOPS, batman, emcee: done below). After publication, request
  ExoFOP upload access ("Published Candidate Upload Request") and upload the CTOI with
  `docs/ctoi/TIC214311908/CTOI_notes.md`.
- [ ] Facts: RNAAS charges nothing to publish (AAS charges page, checked 2026-12-02); a first
  author may publish at most 20 Notes in 12 months; submit through the AAS journals system
  using the AASTeX RNAAS template.

---

## Title

An Independent Detection of the Super-Neptune Candidate Transiting the Nearby M Dwarf
TIC 214311908 in a TESS Survey of M Dwarfs

## Abstract (≤ 150 words)

We report an independent detection of a transiting planet candidate around TIC 214311908, an
M dwarf (Teff ≈ 3300 K, R★ = 0.38 R☉) at 64 pc, also reported by Brown (2026). It was the only
new signal to survive vetting in our search of 4,694 M dwarfs within 100 pc in TESS Sector 104.
The transit recurs at consistent depth in five other sectors from 2019–2026. An ephemeris fitted
to the 2025–2026 data alone predicts the 2019–2023 transits. A joint fit gives
P = 5.691497 ± 0.000006 d, a depth of 1.5%, and a radius of 4.8 ± 0.4 R⊕, consistent with
Brown (2026). A point-response-function fit to the difference images places the signal on the
target; with the transit shape, it excludes every resolved neighbour beyond 6″. The candidate is
not validated. We give the follow-up needed and 2027 transit times.

## 1. Detection

We searched the Quick-Look Pipeline (QLP; Huang et al. 2020) and SPOC light curves of 4,694 M
dwarfs within 100 pc observed in TESS (Ricker et al. 2015) Sector 104. Light curves were
detrended with a 0.5-day biweight filter (wotan; Hippke et al. 2019) and searched with Transit
Least Squares (TLS; Hippke & Heller 2019). Signals were vetted automatically for odd/even depth
differences, secondary eclipses, durations inconsistent with the stellar density, data edges and
momentum dumps, and those matching known planets, TOIs, community TOIs or eclipsing binaries
were removed. Injection-recovery tests with 1,000 synthetic transits give 50% completeness at an
expected SNR of 8.7. The search recovered all nine known transiting planets in the target list.
Of 13 new signals, one survived follow-up: TIC 214311908 (Tmag = 13.0), found in its own 200-s
QLP light curve with SDE = 14.3 and SNR = 9.9. We made the candidate public on 2026 October 21
(Rodríguez Salgado 2026).

Brown (2026) found the same signal independently, with a box-least-squares search, in the light
curve of the Mira variable TIC 214311906, 17.8″ away, and traced it to TIC 214311908 with
deblended photometry. The two analyses share the TESS pixels but not the detection method, the
light curves or the code.

## 2. Repetition, timing and transit fit

The star was also observed in Sectors 12, 39, 66, 93 and 103. A TLS search within ±2% of the
period recovers the signal on its own in Sectors 39, 93 and 103, the sectors where it is
expected to be detectable. A search of the five sectors without the discovery sector recovers
the period with SDE = 24.9, at 0.95 times the discovery depth. QLP depths agree across all six
sectors (Figure 1b). Alternate transits show no depth difference, and there is no secondary
eclipse.

As a hold-out test, a linear ephemeris fitted to the transit times of Sectors 93–104 alone
predicts the 2019–2023 transits, about 390 orbits earlier. At the predicted times, the stacked
depth is 0.91 ± 0.08 of the model (SNR 10.9), against at most 0.33 at 200 random phases. The
reverse test (2019–2023 predicting 2025–2026) gives 0.94 ± 0.06. The 16 timed transits give
P = 5.691507 ± 0.000007 d, with no timing variations beyond the noise. Brown (2026) finds
5.691506 ± 0.000011 d.

We fitted all six sectors jointly with batman (Kreidberg 2015) and emcee (Foreman-Mackey et al.
2013). The fit gives P = 5.691497 ± 0.000006 d, T0 = 2460852.2988 ± 0.0011 BJD_TDB,
Rp/R★ = 0.117 ± 0.006, b = 0.51 (+0.22/−0.34), a/R★ = 25 (+4/−5) and
T14 = 1.71 (+0.11/−0.09) h. With the TIC stellar parameters (Stassun et al. 2019), Rp =
4.8 ± 0.4 R⊕, the equilibrium temperature is 464 (+48/−30) K (zero albedo) and the insolation is
7.7 (+3.7/−1.8) S⊕. The transit-derived stellar density is 1.0 ± 0.5 times the TIC value. These
values agree with Brown (2026) within 1σ (depth 15.8 ppt, 4.95 R⊕, 1.70 h). The flat-bottomed
shape limits the host to at most 3.1 mag fainter than the target (99.7%; Vanderburg et al.
2019).

## 3. Pixel-level vetting

The field lies 8.5° from the Galactic plane, and the TIC contamination ratio is 2.2. We fitted
the in-transit minus out-of-transit difference images of Sectors 39–104 with the TESS PRF, for
every Gaia DR3 source within 60″ (Gaia Collaboration et al. 2023). The best free-position fit
lies 0.07–0.37 px from the target in every sector. Every neighbour beyond 6″ is excluded
(Figure 1c): it either fits worse than the target at Δχ² > 25, or is more than 3.1 mag fainter,
which the transit shape rules out. This includes the co-moving companion at 11.7″ (Δχ² ≈ 86)
and the Mira at 17.8″ (Δχ² ≈ 209). Two Gaia eclipsing binaries at 26.7″ and 62.1″ are too
faint, and their periods (0.32 and 0.26 d) are unrelated. The target looks single in Gaia DR3
(RUWE = 1.08).

Of six Gaia sources within 6″, three are too faint to produce the dip even if totally eclipsed.
The 5.7″ star is excluded by the PRF fit (Δχ² ≈ 27) and the shape, and the 4.3″ star by the
shape. The 3.1″ star (G = 17.5) cannot be separated by the pixels; it would need a 30–50%
eclipse, which the shape disfavours at about 3.5σ. Brown (2026) reaches the same conclusions
with an independent, injection-calibrated localisation.

## 4. False-positive probability

TRICERATOPS (Giacalone et al. 2021) with TRILEGAL background populations (Girardi et al. 2005)
gives FPP = 0.09 ± 0.05 (NFPP = 0.05 ± 0.03) once the four TIC sources excluded by the PRF fit
are removed, and 0.45 ± 0.14 without that step. Brown (2026) finds TRICERATOPS unstable for this
system (0.002–0.04). Using Gaia DR4 epoch astrometry and radial velocities, which exclude an
occulted white dwarf and most stellar and brown-dwarf companions within ~10 au, he derives a
Bayesian FPP of 0.0008–0.0016. Neither analysis validates the planet: there is no independent
detection and no high-resolution imaging.

## 5. Follow-up

Two scenarios remain open: an eclipsing binary on the 3.1″ star, and an unresolved companion
within about 1″. Seeing-limited photometry with an aperture of 2″ or less tests the first: it
would show a 1.5% transit on the target, or a ~40% eclipse on the 3.1″ star. Observing in two
bands also tests for blends. High-resolution imaging tests the second. Full transits are
observable from southern sites on 2027 February 19, March 25 and April 5, 11 and 17 (1σ timing
uncertainty ≈ 2.3 min); Brown (2026) lists windows to August 2027. TESS does not observe the star
again through Sector 134, so ground-based photometry is the only near-term test. The deep
transit suits small telescopes. If confirmed, it would be only the second known planet of 4–7 R⊕ with P < 10 d transiting a
star cooler than 3,500 K (Brown 2026).

## Figure 1 (caption draft)

(a) TESS QLP light curve of TIC 214311908 from Sectors 12, 39, 66, 93, 103 and 104,
phase-folded at P = 5.6915 d, with 10-min bins and the best-fit model. (b) Transit depth in each
sector against the model. (c) Eclipse depth each Gaia DR3 source within 60″ would need to
produce the signal, marked by why it is excluded: too faint, PRF fit (Δχ² > 25), or transit
shape (more than 3.1 mag fainter). The 3.1″ star remains open.

## Data availability

The pipeline, notebooks and candidate products are archived at Zenodo
(doi:10.5281/zenodo.23530668).

## Acknowledgments

This paper includes data collected by the TESS mission, funded by the NASA Science Mission
Directorate, and obtained from MAST. [Add AI-assistance disclosure per AAS policy.]
Software: lightkurve, wotan, TLS, batman, emcee, TRICERATOPS, astropy, tess-point.

## References (verify each in ADS)

- Brown, R. 2026, Zenodo, doi:10.5281/zenodo.23452846
- Foreman-Mackey, D., et al. 2013, PASP, 125, 306
- Gaia Collaboration, Vallenari, A., et al. 2023, A&A, 674, A1
- Giacalone, S., et al. 2021, AJ, 161, 24
- Girardi, L., et al. 2005, A&A, 436, 895
- Hippke, M., & Heller, R. 2019, A&A, 623, A39
- Hippke, M., et al. 2019, AJ, 158, 143
- Huang, C. X., et al. 2020, RNAAS, 4, 204
- Kreidberg, L. 2015, PASP, 127, 1161
- Ricker, G. R., et al. 2015, JATIS, 1, 014003
- Rodríguez Salgado, J. J. 2026, Zenodo, doi:10.5281/zenodo.23530668
- Stassun, K. G., et al. 2019, AJ, 158, 138
- Vanderburg, A., et al. 2019, ApJL, 881, L19

---

## Number check (2026-12-02)

Checked against the original data in `/home/jj/Desktop/science-projects/exoplanets-research/data/`.

- **Two fit runs were mixed in `ctoi_parameters.json`.** `scripts/ctoi_TIC214311908.py` takes
  P, T0, Rp/R★, b and Rp from `summary.json` (a later MCMC rerun whose chain was not saved) but
  depth, T14, a/R★, Teq and insolation from `fit_samples.npz` (the earlier run, = `fit.json`).
  The runs agree within 1σ (P differs by 1e-6 d, b 0.54 vs 0.51, density ratio 0.94 vs 1.01).
  The note now uses only the saved chain (`parameters.json`), so every number is reproducible.
  Effect on the 2027 ephemeris: ≈ 9 s, against a 2.3-min uncertainty, so the dates stand. The
  CTOI form should use the same set; that is a fix for the project's code agent.
- **Stars searched: 4,694**, not 4,710 (4,710 selected, 4,694 searched, from
  `data/search/sector_104.parquet`).
- **SDE 24 → 24.9**, and it comes from the five sectors *without* the discovery sector: a
  stronger, independent statement. The all-sector search gives SDE 23.9.
- **"Every neighbour > 6″ fails the PRF fit" was too strong**: the faintest neighbours
  (G > 19.5) were not in the pixel fit; they are excluded by the transit shape instead.
- **"Three faint stars within 6″"** → six Gaia sources within 6″, three of them bright enough.
- Confirmed unchanged: discovery SDE 14.3, SNR 9.9; star (Tmag 13.01, Teff 3301 K, 0.381 R☉,
  64.2 pc); contamination ratio 2.23; Galactic latitude −8.5°; neighbour separations and G
  magnitudes (measured from the Gaia position of the target, epoch 2016); Δχ² 86 / 113 / 209 / 27
  / ≈5; target RUWE 1.08, companion RUWE 13.7; shape limit 3.14 mag; FPP 0.09 ± 0.05,
  NFPP 0.05 ± 0.03, FPP 0.45 ± 0.14 without exclusions; transit dates (from `ephemeris.csv`:
  19 Feb SAAO, 25 Mar CTIO, 5 Apr SSO, 11 Apr CTIO, 17 Apr SAAO), timing 1σ 2.26–2.33 min; no
  TESS sector through 134 (tess-point).
- Not checked against data (from the notebook text): the 4.3″ star's ~80 % eclipse, the
  two Gaia EBs at 26.7″ and 62.1″ (periods from SIMBAD).
