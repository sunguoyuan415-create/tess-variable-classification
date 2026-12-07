# Method notes

Living document. Every threshold change is recorded here with its justification
and the date it was made. The rule set in `src/classify.py` is only as
defensible as this record.

## 1. Detrending

A running median with a 0.5-day window is applied before the periodogram.
Rationale: TESS systematics and long-timescale stellar variability would
otherwise dominate the low-frequency end of the periodogram and produce
spurious long-period peaks. The window must stay well above the 2-minute
cadence and well below the shortest period of interest (0.02 d). The choice of
0.5 d rather than a polynomial or spline fit is deliberate: a median filter is
robust to the eclipses themselves, which a spline would partially absorb.

**Known limitation:** for pulsators with periods approaching 0.5 d the filter
can attenuate the signal. Sensitivity of the final class to a 0.3 d and 0.8 d
window will be quantified in Month 5.

## 2. Period search

Lomb–Scargle over 0.02 d to (baseline / 2) d, oversampled at 10 samples per
peak. The upper limit follows from the requirement that at least two full
cycles be covered by the observation baseline; periods beyond that are not
distinguishable from a slow trend.

**Candidate period selection:** the highest local maximum, not the global
maximum of a smoothed curve. This matters when a strong alias sits near a real
peak — the alias structure is reported in `top_peaks` rather than silently
discarded.

### 2a. The half-period alias

A curve with two minima per orbital cycle is equally well described by a single
minimum at twice the frequency, so a periodogram frequently reports an
eclipsing binary at half its true orbital period. Our synthetic test made this
concrete: the dominant peak sat at 2*f0 with power 500, while the power at f0
itself was 6 — a power-ratio test at f0/2 would therefore have been useless,
and our first implementation of one failed exactly that way.

The implemented test is geometric instead. Fold the light curve at both the
candidate period and twice that period, then compare the eclipses:

- at the **short** period the two dips fold onto each other, so the secondary
  minimum at phase 0.5 largely disappears;
- at the **long** period the secondary minimum reappears at phase 0.5 with a
  depth comparable to the primary.

The doubled period is adopted only when the secondary/primary ratio roughly
**doubles** as well. That contrast is what separates a genuine eclipsing system
from a multi-periodic pulsator, which shows a comparable ratio at both periods
and would otherwise be wrongly doubled. Both measured ratios are written into
the provenance record, so a reader can see why the decision was made.

**Known limitation:** the test uses a fixed 0.1 phase window around each
minimum, which biases against very long-period systems with narrow eclipses.

## 3. Classification criteria

Provisional thresholds, to be calibrated in Month 1:

| Class | Period range (d) | Discriminant |
|---|---|---|
| delta Scuti | 0.02 – 0.30 | weak harmonic content, sinusoidal phase curve |
| gamma Doradus | 0.30 – 3.00 | low amplitude, multi-period beating |
| eclipsing binary | any | strong 2f0, visible secondary minimum |
| rotational | > 3.00 | quasi-periodic, amplitude modulated over baseline |

The eclipsing-binary test is applied first and requires **both** harmonic
richness and a visible secondary minimum. Requiring only the harmonic test
would misfire on contact binaries with merged minima; requiring only the
secondary minimum would misfire on noise. Two independent conditions reduce
the false-positive rate at the cost of some false negatives, which is the
correct trade for a catalogue that reports disagreements.

## 4. Confidence levels

Confidence describes how cleanly the measured features satisfy the criteria —
it is not a probability that the class is correct, and it is not calibrated
against truth. A "low" classification is a flag for manual inspection, not a
failure. The 50-star expert-check subset in Month 4 is what converts these
labels into a measured accuracy figure.

## 5. Comparison with catalogue labels

A generic existing label (`VAR`, `candidate`, `variable`, empty) is recorded as
a **refinement**, not a disagreement. This distinction is essential: most of
the sample is drawn precisely because the existing label is uninformative, so
counting those as successes would inflate the headline disagreement rate.

## 6. Open questions

- Alias confusion between 1-day sampling gaps and periods near 1 d, 0.5 d.
- Whether the amplitude estimate (5th–95th percentile) is stable for sparse
  light curves with gaps.
- Threshold behaviour at the delta Scuti / gamma Doradus boundary near 0.3 d.
