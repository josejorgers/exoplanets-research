# Reply to Ryan Brown (draft, 2026-12-27)

Plain text. No attachments: links to the rnaas-note branch on GitHub (keep that branch until the note is out).
His address is not stored here (public repo); reply to his email of 2026-12-27.

---

Subject: Re: TIC 214311908 joint RNAAS note

Dear Ryan,

Thank you for the reply, and I hope you had a good time with your family. I'm glad you'd like to do the joint note. I'll draft it with you as first author and send it to you for comments.

For the southern observers, could we split the search? Since I'm doing the drafting, it would help a lot if you could lead this part, or at least share it. I could write to TFOP SG1, and you could approach the amateur networks (for example Exoplanet Watch and the AAVSO exoplanet section) using the windows in Table 3 of your report. If you already have contacts in the south, even better. Let me know which channels you'd like to take.

You were right about the QLP depths. The QLP flux of the target swings by tens of percent within each sector, which is the Mira leaking through the fixed deblending. Over 17 transits, the depth measured relative to the local trend anticorrelates with the trend level (r = -0.70). When I use the absolute drop instead, the correlation goes away (r = -0.02) and the transit-to-transit scatter falls from 3,270 to 2,390 ppm. The mean depth changes by only 0.5%, so the radius doesn't move, but that still assumes the catalogue flux of the target is right, which only a model of the Mira's flux can check. For the note I'd suggest we use your cleaned light curve for the depths. The per-transit and per-sector values are here:
https://github.com/josejorgers/exoplanets-research/blob/rnaas-note/docs/rnaas/TIC214311908/dilution_check.md

The hold-out test is here:
https://github.com/josejorgers/exoplanets-research/blob/rnaas-note/docs/rnaas/TIC214311908/timing_check.md
I fitted the ephemeris on the 2025-26 sectors only and predicted the 2019-23 transits: the stacked depth at the predicted times is 0.91 +/- 0.08 of the full depth (SNR 10.9), against at most 0.33 at random phases. The reverse direction gives 0.94 +/- 0.06. The period from the transit times is 5.691507 +/- 0.000007 d. Neither file is in the 21 October release; both were done this month.

On TRICERATOPS: I gave it the sector 104 QLP light curve, folded and detrended, re-diluted by the target's flux ratio in a 7-pixel aperture (pixels within 1.5 px of the target), where the target supplies 11.5% of the light. The four TIC entries excluded from the scenarios (they keep their light) are:
- 214311906, the Mira
- 214311910, the co-moving companion
- 1515709322, a G = 15.7 Gaia source with no parallax about 0.8" from the companion, which the pixel fit can't separate from it
- 214311955, the star 31" away (1.5 px)
Our FPP was 0.09 +/- 0.05 over five runs, so I also found it unstable. Since the sector 104 depths carry the same dilution problem, I'd rather quote your Gaia DR4 result in the note and mention TRICERATOPS only as a consistency check.

I'll send you a first draft in January.

Merry Christmas (a little late) and a happy New Year!

Best regards,
José
