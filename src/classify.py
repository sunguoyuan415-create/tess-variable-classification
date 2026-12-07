"""Rule-based classification of periodic variables from TESS photometry.

The criteria here are deliberately explicit and inspectable. Each rule records
the reasoning it applied, so a proposed class can always be traced back to a
measured quantity and a stated threshold. Thresholds marked PROVISIONAL are
calibrated during Month 1 against the reference criteria in the literature and
must not be treated as final.

Reference criteria (to be confirmed against source papers during calibration):
  - delta Scuti:  ~0.02-0.3 d, high amplitude, weak harmonic content, sinusoidal
  - gamma Doradus: ~0.3-3 d, low amplitude, multi-period beating
  - eclipsing binary: harmonic-rich, comparable primary/secondary minima,
    sharp features in the phase-folded curve
  - rotational: quasi-periodic, strong amplitude modulation over the baseline
"""

from __future__ import annotations

from dataclasses import dataclass, field

# PROVISIONAL thresholds — calibrate in Month 1, record every change in docs/method.md
MIN_PERIOD_DELTA_SCUTI = 0.02  # days
MAX_PERIOD_DELTA_SCUTI = 0.30
MIN_PERIOD_GAMMA_DOR = 0.30
MAX_PERIOD_GAMMA_DOR = 3.00
MIN_POINTS = 100
MIN_FAP_PROXY = 10.0  # peak power / median power
EB_SECONDARY_RATIO = 0.15  # secondary minimum at least this deep vs primary
EB_HARMONIC_RATIO = 0.10  # power at 2f0 relative to f0


@dataclass
class Features:
    period_days: float
    amplitude: float
    fap_proxy: float
    harmonic_ratios: list[float]
    depth_primary: float
    depth_secondary: float
    secondary_to_primary_ratio: float
    n_points: int
    baseline_days: float


@dataclass
class Classification:
    proposed_class: str
    confidence: str  # "high" | "medium" | "low"
    reasons: list[str] = field(default_factory=list)

    def as_row(self) -> dict:
        return {
            "proposed_class": self.proposed_class,
            "confidence": self.confidence,
            "reasons": "; ".join(self.reasons),
        }


def classify(features: Features) -> Classification:
    """Assign a physical class from extracted features.

    Confidence reflects how cleanly the features satisfy the criteria, not how
    likely the object is to be interesting. A "low" result is a flag for manual
    inspection, not a failure.
    """
    reasons: list[str] = []

    if features.n_points < MIN_POINTS:
        return Classification(
            "insufficient_data",
            "low",
            [f"only {features.n_points} points (need >= {MIN_POINTS})"],
        )

    if features.fap_proxy < MIN_FAP_PROXY:
        return Classification(
            "no_significant_periodicity",
            "low",
            [f"peak/median power {features.fap_proxy:.1f} < {MIN_FAP_PROXY}"],
        )

    h2 = features.harmonic_ratios[0] if features.harmonic_ratios else 0.0
    secondary_visible = (
        features.secondary_to_primary_ratio >= EB_SECONDARY_RATIO
        and features.depth_secondary > 0
    )

    # --- eclipsing binary: harmonic-rich AND a visible secondary minimum
    if h2 >= EB_HARMONIC_RATIO and secondary_visible:
        reasons.append(f"power at 2f0 is {h2:.2f} of f0 (>= {EB_HARMONIC_RATIO})")
        reasons.append(
            f"secondary minimum is {features.secondary_to_primary_ratio:.2f} "
            f"of primary (>= {EB_SECONDARY_RATIO})"
        )
        conf = "high" if h2 >= 2 * EB_HARMONIC_RATIO else "medium"
        return Classification("eclipsing_binary", conf, reasons)

    # --- delta Scuti: short period, sinusoidal
    if MIN_PERIOD_DELTA_SCUTI <= features.period_days <= MAX_PERIOD_DELTA_SCUTI:
        reasons.append(
            f"period {features.period_days:.4f} d within "
            f"{MIN_PERIOD_DELTA_SCUTI}-{MAX_PERIOD_DELTA_SCUTI} d"
        )
        if h2 < EB_HARMONIC_RATIO:
            reasons.append(f"weak harmonic content (2f0/f0 = {h2:.2f})")
            return Classification("delta_scuti_candidate", "high", reasons)
        reasons.append(f"harmonic content is high (2f0/f0 = {h2:.2f}) but no secondary minimum")
        return Classification("delta_scuti_candidate", "low", reasons)

    # --- gamma Doradus: intermediate period
    if MIN_PERIOD_GAMMA_DOR <= features.period_days <= MAX_PERIOD_GAMMA_DOR:
        reasons.append(
            f"period {features.period_days:.4f} d within "
            f"{MIN_PERIOD_GAMMA_DOR}-{MAX_PERIOD_GAMMA_DOR} d"
        )
        if h2 < EB_HARMONIC_RATIO:
            return Classification("gamma_doradus_candidate", "medium", reasons)

    # --- long period, quasi-sinusoidal: rotational variable
    if features.period_days > MAX_PERIOD_GAMMA_DOR:
        reasons.append(f"period {features.period_days:.4f} d exceeds {MAX_PERIOD_GAMMA_DOR} d")
        if h2 < EB_HARMONIC_RATIO:
            return Classification("rotational_variable_candidate", "low", reasons)

    reasons.append("features do not cleanly satisfy any class; needs inspection")
    return Classification("unclassified", "low", reasons)


def disagreement(proposed: str, baseline_label: str) -> str:
    """Compare a proposed class with the existing catalogue label.

    The comparison is intentionally conservative: a generic catalogue label
    such as "VAR" or "candidate" is not a conflict, because the whole point of
    the project is to refine those generic entries.
    """
    generic = {"", "var", "variable", "candidate", "candidate variable", "unknown", "none"}
    label = (baseline_label or "").strip().lower()
    if label in generic:
        return "refinement"
    if proposed.split("_")[0] in label.replace(" ", "_"):
        return "agree"
    return "disagree"
