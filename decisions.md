# Exoplanets Research — Decisions

## 2026-10-27 — Imported into portfolio
Project imported into portfolio from `/home/jj/Desktop/science-projects/exoplanets-research`.

## 2026-10-27 — Triage after import
Purpose is fun, content and prestige, not income. Universidad de Alicante did not respond. Next step is contacting other universities or the public exoplanet community.

## 2026-12-02 — RNAAS note first, then CTOI and public outreach
Two amateurs (Rabtsevich, TIC 4206066; Vora, TIC 402710280) got TESS attention in Oct 2026 through Director's Discretionary Time requests (email to MIT, no affiliation or paper needed), plus a Zenodo preprint and public posts. They did not file CTOIs. ExoFOP still requires a peer-reviewed publication for CTOIs; an RNAAS note that cites published methods qualifies, and RNAAS is free. A DDT request for TIC 214311908 is not possible: tess-point shows no TESS sector through 134. Decision: write an RNAAS note, then upload a CTOI and post publicly to find southern ground-based observers for the Feb–Apr 2027 transits. University outreach is dropped as the main path. The note must be revised by Jose and AI use disclosed (arXiv withdrew arXiv:2610.28575 for its generative-AI rules).

## 2026-12-02 — RNAAS note uses one MCMC run
`ctoi_parameters.json` mixed two MCMC runs (summary.json rerun, chain not saved, and fit_samples.npz). They agree within 1 sigma, but the note uses only the saved chain (`docs/rnaas/TIC214311908/parameters.json`) so every number is reproducible: P = 5.691497 ± 0.000006 d, Rp = 4.8 ± 0.4 R⊕, b = 0.51. The CTOI script should be fixed the same way before the CTOI upload.
