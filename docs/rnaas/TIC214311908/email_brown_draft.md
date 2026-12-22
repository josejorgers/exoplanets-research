# Email draft to Ryan Brown (not sent)

**How to reach him:** the Zenodo record (10.5281/zenodo.23452846) lists no email or ORCID. Try the
README in his analysis archive (`TIC214311908_analysis_v1.0.zip`), then Zenodo's contact form on
the record page. The GitHub account `rybr00159` that mentioned the candidate has been deleted.

**Choices for you, marked [ ] below:** author order and the attachment list. Read it and rewrite
anything that doesn't sound like you before sending.

---

**Subject:** TIC 214311908: independent detection, and a proposal for a joint note and CTOI

Dear Ryan,

I read your report on TIC 214311908 (Zenodo 10.5281/zenodo.23452846) with great interest, and
some surprise: I found the same signal independently, in a different way. I'm a data scientist
in Alicante, Spain, and I do this as a hobby, like you, it seems.

The candidate came out of a systematic search of TESS Sector 104. I ran TLS on the QLP light curves
of 4,694 M dwarfs within 100 pc and calibrated the search with 1,000 injected transits. The search
recovered all nine known transiting planets in the target list, and TIC 214311908 was the only new
signal to survive vetting and follow-up. I put the pipeline and the candidate analysis on GitHub
and Zenodo on 21 October (10.5281/zenodo.23530668). Neither of us seems to have known about the
other's work, and our numbers agree: P = 5.691497 ± 0.000006 d, Rp = 4.8 ± 0.4 R⊕,
T14 = 1.71 h.

Your analysis goes much further than mine, especially the Gaia DR4 astrometry and RVs, the two
deblending pipelines and the injection-calibrated localisation. A few things from my side could
complement it:

- **An independent detection** with a different algorithm, on the target's own QLP light curve
  rather than the Mira's.
- **Survey context.** The candidate comes from a search with measured completeness, which may
  help with the occurrence argument in your introduction.
- **Constant depth in the QLP photometry.** QLP depths are constant across all six sectors
  (2019–2026). That supports your reading that the deeper 2026 transits in the PRF photometry
  are a modelling effect.
- **A hold-out test.** An ephemeris fitted to 2025–26 alone recovers the 2019–23 transits at the
  model depth (0.91 ± 0.08, SNR 10.9), and the reverse also holds. My transit-timing period,
  5.691507 ± 0.000007 d, matches yours.

One difference we should understand: my TRICERATOPS run gave FPP = 0.09 ± 0.05 (with neighbours
excluded by the pixel fit removed). That is higher than your 0.002–0.04 range. I'd be glad to
compare set-ups.

As far as I can tell, neither of us can submit a CTOI yet: ExoFOP now requires a peer-reviewed
publication, and an RNAAS note that cites published methods qualifies. So my proposal is:

1. **A joint RNAAS note** reporting both independent detections, with your DR4 analysis at its
   core. [ ] *You as first author* / [ ] *order to be agreed*. I'm happy to do the drafting,
   the figure and the submission work if that helps.
2. **A CTOI on ExoFOP** once the note is out, crediting both of us.
3. **Finding southern-hemisphere observers** for the 2027 transits. Your two-band, small-aperture
   transit is the top priority, and I can do the outreach (TFOP SG1, amateur networks).

If you'd prefer to publish on your own, I understand. In that case I'd cite your report as an
independent detection in anything I write, and I'd appreciate the same. Either way, it's good to
know someone else saw the same thing in the data.

Best regards,

José Jorge Rodríguez Salgado
Alicante, Spain
ORCID 0009-0003-1595-6961
https://github.com/josejorgers/exoplanets-research

[ ] Attach: `fig1.pdf` (fold, per-sector depths, neighbours) and `timing_check.md`, or just link
the repo.
