# tess-variable-classification

[![ORCID](https://img.shields.io/badge/ORCID-0009--0007--2544--3632-A6CE39?logo=orcid&logoColor=white)](https://orcid.org/0009-0007-2544-3632)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

Photometric re-classification of ambiguous variable-star candidates using public
TESS light curves.

## What this is

A large fraction of periodic variables in the TESS Input Catalog (TIC) carry only
a generic "variable" or "candidate" label that has never been re-checked against
high-precision space photometry. This project takes a sample of such stars,
measures their light curves, extracts the standard diagnostic features
(harmonic structure, amplitude ratios, odd/even minima depth differences),
and proposes a physical classification for each. Every proposed class is then
compared against the established catalogue entry (SIMBAD, VSX, literature),
and the **disagreement rate is the scientific product** — not an afterthought.

## Method

1. **Sample selection** — draw ~300 TIC entries carrying ambiguous variability
   flags; record the existing catalogue label as the baseline.
2. **Light curves** — TESS 2-minute and 20-second cadence data from MAST.
3. **Signal analysis** — detrending, Lomb–Scargle periodogram, dominant
   frequency and harmonics, phase-folded shape.
4. **Classification** — published diagnostic criteria implemented as an
   explicit, inspectable rule set (see `src/classify.py`); no black box.
5. **Validation** — cross-match against SIMBAD and VSX; inspect every
   disagreement individually and report it.
6. **Uncertainty** — propagate photometric errors into frequency and amplitude
   estimates; quantify sensitivity to the detection threshold.

## Repository layout

```
src/
  periodogram.py     Lomb–Scargle, harmonic extraction, phase folding
  classify.py        Rule-based classification criteria
  provenance.py      Provenance records: every value links to its source
scripts/
  run_pipeline.py    End-to-end CLI
data/
  sample_tics.csv    Target list (TIC ID + baseline catalogue label)
docs/
  method.md          Method notes and threshold justification
```

## Status

Active development. The signal-analysis and provenance layers are usable; the
classification rule set is being calibrated against reference criteria and the
thresholds in `src/classify.py` are provisional until Month 1 validation.

## Install

```bash
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
```

## Usage

```bash
python scripts/run_pipeline.py --tic 261136679 --sector 1 --out results/
```

## Data and licensing

All input data are public (MAST, SIMBAD, VSX). Code is released under the MIT
licence. Derived catalogues are released under CC BY 4.0 with a persistent DOI
on Zenodo at project completion.

## Reproducibility

Every analysis run writes a provenance record alongside the result: the input
light-curve product identifier, the detrending parameters, the threshold used,
and the resulting class with its supporting measurement. This is a hard
requirement of the project — a classification without a traceable source is
treated as no classification.

## References

- Ricker et al. 2015, TESS mission overview
- Lightkurve Collaboration 2018
- Drake et al., VSX catalogue
- Wenger et al. 2000, SIMBAD
