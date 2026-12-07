"""Signal analysis for TESS light curves.

Implements detrending, Lomb-Scargle periodogram computation, harmonic
extraction and phase folding with only numpy/scipy as hard dependencies.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from scipy.signal import lombscargle


@dataclass
class LightCurve:
    """A cleaned light curve: time (BTJD), flux, flux error."""

    t: np.ndarray
    flux: np.ndarray
    flux_err: np.ndarray
    tic_id: int | None = None
    sector: int | None = None
    product_id: str | None = None

    def __post_init__(self) -> None:
        self.t = np.asarray(self.t, dtype=float)
        self.flux = np.asarray(self.flux, dtype=float)
        self.flux_err = np.asarray(self.flux_err, dtype=float)
        if not (len(self.t) == len(self.flux) == len(self.flux_err)):
            raise ValueError("t, flux and flux_err must have equal length")
        finite = np.isfinite(self.t) & np.isfinite(self.flux) & np.isfinite(self.flux_err)
        self.t, self.flux, self.flux_err = self.t[finite], self.flux[finite], self.flux_err[finite]

    @property
    def n_points(self) -> int:
        return int(len(self.t))

    @property
    def baseline_days(self) -> float:
        return float(self.t.max() - self.t.min()) if self.n_points else 0.0


def detrend(lc: LightCurve, window_days: float = 0.5) -> LightCurve:
    """Remove slow instrumental trends with a running median.

    TESS systematics and stellar variability on timescales much longer than the
    expected pulsation period are removed, so the periodogram is not dominated
    by red noise. The window must stay well below the shortest signal of
    interest and well above the cadence.
    """
    if lc.n_points < 10:
        return lc
    order = np.argsort(lc.t)
    t, flux = lc.t[order], lc.flux[order]
    trend = np.empty_like(flux)
    half = window_days / 2.0
    lo = np.searchsorted(t, t - half, side="left")
    hi = np.searchsorted(t, t + half, side="right")
    for i in range(len(t)):
        trend[i] = np.median(flux[lo[i]:hi[i]]) if hi[i] > lo[i] else flux[i]
    # keep_flux_error: relative errors scale with the same normalisation
    return LightCurve(
        t=t,
        flux=flux / trend,
        flux_err=lc.flux_err[order] / trend,
        tic_id=lc.tic_id,
        sector=lc.sector,
        product_id=lc.product_id,
    )


@dataclass
class Periodogram:
    frequency: np.ndarray  # cycles/day
    power: np.ndarray
    peaks: list[dict] = field(default_factory=list)

    @property
    def best_period_days(self) -> float:
        return 1.0 / self.peaks[0]["frequency"]

    @property
    def fap_estimate(self) -> float:
        """Rough false-alarm proxy: peak power over the median power level."""
        return float(np.max(self.power) / np.median(self.power))


def lomb_scargle(
    lc: LightCurve,
    min_period_days: float = 0.02,
    max_period_days: float | None = None,
    samples_per_peak: float = 10.0,
    n_peaks: int = 5,
) -> Periodogram:
    """Compute a Lomb-Scargle periodogram and locate the strongest peaks."""
    if lc.n_points < 10:
        raise ValueError("need at least 10 points for a periodogram")

    baseline = lc.baseline_days
    if max_period_days is None:
        max_period_days = max(baseline / 2.0, min_period_days * 10)

    f_min = 1.0 / max_period_days
    f_max = 1.0 / min_period_days
    # Oversample so that peaks are resolved rather than clipped.
    df = f_min / samples_per_peak
    frequency = np.arange(f_min, f_max, df)
    if frequency.size < 4:
        raise ValueError("frequency grid too coarse; check the time baseline")

    y = lc.flux - np.mean(lc.flux)
    scale = np.std(y)
    if scale > 0:
        y = y / scale
    power = lombscargle(lc.t, y, 2.0 * np.pi * frequency, precenter=False)

    peaks = _find_peaks(frequency, power, n_peaks)
    return Periodogram(frequency=frequency, power=power, peaks=peaks)


def _find_peaks(frequency: np.ndarray, power: np.ndarray, n_peaks: int) -> list[dict]:
    """Return the n strongest local maxima, strongest first."""
    is_peak = np.zeros_like(power, dtype=bool)
    is_peak[1:-1] = (power[1:-1] > power[:-2]) & (power[1:-1] >= power[2:])
    idx = np.flatnonzero(is_peak)
    if idx.size == 0:
        idx = np.array([int(np.argmax(power))])
    idx = idx[np.argsort(power[idx])[::-1]][:n_peaks]
    return [
        {
            "frequency": float(frequency[i]),
            "period_days": float(1.0 / frequency[i]),
            "power": float(power[i]),
        }
        for i in idx
    ]


def harmonic_ratios(pgram: Periodogram, n_harmonics: int = 4) -> list[float]:
    """Power at 2f0, 3f0, ... relative to the power at the dominant peak f0.

    Strong harmonic content is the primary discriminant between pulsating
    stars (sinusoidal, weak harmonics) and eclipsing binaries (sharp,
    harmonic-rich).
    """
    f0 = pgram.peaks[0]["frequency"]
    p0 = pgram.peaks[0]["power"]
    if p0 <= 0:
        return []
    out = []
    for k in range(2, 2 + n_harmonics):
        target = k * f0
        if target > pgram.frequency.max():
            out.append(0.0)
            continue
        i = int(np.argmin(np.abs(pgram.frequency - target)))
        out.append(float(pgram.power[i] / p0))
    return out


def phase_fold(lc: LightCurve, period_days: float, epoch: float | None = None) -> tuple[np.ndarray, np.ndarray]:
    """Fold the light curve on a period; phase in [0, 1)."""
    if epoch is None:
        epoch = float(np.min(lc.t))
    phase = ((lc.t - epoch) / period_days) % 1.0
    order = np.argsort(phase)
    return phase[order], lc.flux[order]


def eclipse_diagnostics(phase: np.ndarray, flux: np.ndarray) -> dict:
    """Compare the depth of the primary and secondary minima.

    Eclipsing binaries show two minima per cycle; in an eccentric or
    unequal-mass system they differ in depth. Comparable depths at phase
    separation ~0.5 support an eclipsing-binary class.
    """
    window = 0.1
    primary = phase[(phase < window) | (phase > 1.0 - window)]
    primary_flux = flux[(phase < window) | (phase > 1.0 - window)]
    secondary = phase[np.abs(phase - 0.5) < window]
    secondary_flux = flux[np.abs(phase - 0.5) < window]

    level = float(np.median(flux))
    depth_primary = level - float(np.min(primary_flux)) if primary.size else 0.0
    depth_secondary = level - float(np.min(secondary_flux)) if secondary.size else 0.0
    ratio = depth_secondary / depth_primary if depth_primary > 0 else 0.0
    return {
        "depth_primary": depth_primary,
        "depth_secondary": depth_secondary,
        "secondary_to_primary_ratio": float(ratio),
        "n_primary": int(primary.size),
        "n_secondary": int(secondary.size),
    }


def half_period_test(
    lc: LightCurve, pgram: Periodogram, min_secondary_ratio: float = 0.15
) -> dict:
    """Resolve the half-period alias that afflicts eclipsing binaries.

    An eclipsing binary with two minima per orbital cycle is frequently
    reported by a periodogram at half its true orbital period, because a curve
    with two dips per cycle is also well described by a single dip at twice
    the frequency. The periodogram alone cannot settle this: in our synthetic
    test the dominant peak sat at 2*f0 while the power at f0 itself was
    negligible, so a power-ratio test at f0 is not reliable.

    The decisive test is geometric. Fold the data at both candidate periods and
    compare the eclipses: at the true period the secondary minimum reappears at
    phase 0.5 with a depth comparable to the primary; at half the period the
    second dip is folded onto the first and the secondary minimum vanishes.

    Returns the chosen period together with the measured evidence, so the
    decision is recorded rather than hidden.
    """
    f0 = pgram.peaks[0]["frequency"]
    p_short = 1.0 / f0
    p_long = 2.0 * p_short

    d_short = eclipse_diagnostics(*phase_fold(lc, p_short))
    d_long = eclipse_diagnostics(*phase_fold(lc, p_long))

    result = {
        "applied": False,
        "period_days": float(p_short),
        "secondary_ratio_short": round(d_short["secondary_to_primary_ratio"], 4),
        "secondary_ratio_long": round(d_long["secondary_to_primary_ratio"], 4),
        "reason": "no secondary minimum recovered at twice the candidate period",
    }

    # The signature of a genuine eclipse is that the secondary minimum is
    # ABSENT at the short period (both dips fold onto each other) and REAPPEARS
    # at the long one. A multi-periodic pulsator shows a comparable secondary
    # ratio at both periods, so requiring the ratio to roughly double is what
    # separates the alias from a real eclipsing system.
    recovers = (
        d_long["secondary_to_primary_ratio"] >= min_secondary_ratio
        and d_long["secondary_to_primary_ratio"] > 2.0 * d_short["secondary_to_primary_ratio"]
    )
    if recovers:
        result.update(
            {
                "applied": True,
                "period_days": float(p_long),
                "reason": (
                    f"secondary minimum absent at {p_short:.4f} d (ratio "
                    f"{d_short['secondary_to_primary_ratio']:.2f}) and present at "
                    f"{p_long:.4f} d (ratio {d_long['secondary_to_primary_ratio']:.2f}); "
                    "doubled period adopted"
                ),
            }
        )
    return result
