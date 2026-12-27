# Exoplanets Research — Decisions

## 2026-10-27 — Imported into portfolio
Project imported into portfolio from `/home/jj/Desktop/science-projects/exoplanets-research`.

## 2026-10-27 — Triage after import
Purpose is fun, content and prestige, not income. Universidad de Alicante did not respond. Next step is contacting other universities or the public exoplanet community.

## 2026-12-02 — RNAAS note first, then CTOI and public outreach
Two amateurs (Rabtsevich, TIC 4206066; Vora, TIC 402710280) got TESS attention in Oct 2026 through Director's Discretionary Time requests (email to MIT, no affiliation or paper needed), plus a Zenodo preprint and public posts. They did not file CTOIs. ExoFOP still requires a peer-reviewed publication for CTOIs; an RNAAS note that cites published methods qualifies, and RNAAS is free. A DDT request for TIC 214311908 is not possible: tess-point shows no TESS sector through 134. Decision: write an RNAAS note, then upload a CTOI and post publicly to find southern ground-based observers for the Feb–Apr 2027 transits. University outreach is dropped as the main path. The note must be revised by Jose and AI use disclosed (arXiv withdrew arXiv:2610.28575 for its generative-AI rules).

## 2026-12-02 — RNAAS note uses one MCMC run
`ctoi_parameters.json` mixed two MCMC runs (summary.json rerun, chain not saved, and fit_samples.npz). They agree within 1 sigma, but the note uses only the saved chain (`docs/rnaas/TIC214311908/parameters.json`) so every number is reproducible: P = 5.691497 ± 0.000006 d, Rp = 4.8 ± 0.4 R⊕, b = 0.51. The CTOI script should be fixed the same way before the CTOI upload.

## 2026-12-22 — Independent detection by Ryan Brown; past-transit test passed
- Ryan Brown (independent researcher) published a 10-page report on TIC 214311908 on Zenodo on 2026-12-14 (10.5281/zenodo.23452846; self-declared date 2026-10-18). He found the dip in the neighbouring Mira's light curve. His P, depth and radius agree with ours; he adds Gaia DR4 and an FPP of 0.0008-0.0016. He does not cite us. Our Zenodo and GitHub release are dated 2026-10-21. ExoFOP (checked 2026-12-22) shows no TOI or CTOI within 10' of the target.
- Hold-out test: an ephemeris from 2025-26 alone predicts the 2019-23 transits (stacked depth 0.91 ± 0.08 of the model, SNR 10.9, random phases ≤ 0.33), and the reverse holds too (0.94 ± 0.06). The transit-timing period, 5.691507 ± 0.000007 d, matches Brown's.
- Pending Jose's decision: propose a joint note and CTOI to Brown, or publish separately and cite him.

## 2026-12-22 — Joint-note proposal sent to Ryan Brown
Emailed Brown (address from his public GitHub commits) proposing a joint RNAAS note with him as first author, a CTOI crediting both, and southern-observer outreach for 2027. Fallback if he declines or doesn't reply by 2027-01-31: our own note citing his report as an independent detection. The email text is in docs/rnaas/TIC214311908/email_brown_draft.md.

## 2026-12-27 — Brown accepts the joint note; Mira dilution confirmed
- Brown replied: joint RNAAS note, him first author, we draft and do observer outreach.
- His point checked: QLP's fixed deblending lets the Mira's pulsation into the target flux, so per-transit ratio depths anticorrelate with the trend level (r = -0.70). The absolute-drop correction removes it (r = -0.02); the mean depth changes by 0.5% (docs/rnaas/TIC214311908/dilution_check.md). The joint note should use his Mira-modelled depths and his DR4 FPP; our TRICERATOPS result is a cross-check only.
- The rnaas-note branch is pushed to GitHub so the reply can link the checks. Keep it until the note is out. The draft notes and email drafts on it are public too.
- Reply sent 2026-12-27 with links to the checks. Asked him to lead or share the southern-observer search (proposed split: we contact TFOP SG1, he takes amateur networks such as Exoplanet Watch and AAVSO). Joint-note first draft promised for January 2027.
