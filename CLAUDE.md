# Exoplanets Research

## Portfolio context
- **One-liner:** Pipeline that searches TESS sectors for transiting planets around nearby M dwarfs, vets signals and reports new candidates (sector 104 run, Zenodo DOI).
- **Status:** see `STATUS.md`. Decisions are logged in `decisions.md`.
- Hub rules live in `/home/jj/Desktop/portfolio/CLAUDE.md`. Update `STATUS.md` at the end of every session.

## Stack
Python 3.14 + uv; lightkurve, Transit Least Squares, TRICERATOPS, MCMC; parquet outputs; Jupyter notebooks.

## How to run
`uv sync`, then `uv run --extra followup python -m src.cli run --sector 104 --n-jobs 8`. Unit tests: `uv run pytest -m "not slow"`.

## Key folders
- `src/`: pipeline steps (targets, fetch, detrend, search, vet, known, followup, report, inject, pixelfit).
- `notebooks/`: walkthrough notebook per step + candidate deep dive.
- `docs/`: plan, decisions, sector review, CTOI material.

## Open questions
- **`data/` (5.8G) was NOT copied by Jose's decision.** It is still at `/home/jj/Desktop/science-projects/exoplanets-research/data`. Slow tests and re-runs need it (symlink it or re-download).
- `.lightkurve/` caches were excluded and get re-downloaded on demand.
- Next scientific step: write the paper/note needed for the CTOI?
