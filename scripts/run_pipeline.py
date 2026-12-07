#!/usr/bin/env python3
"""End-to-end pipeline: light curve in, classification and provenance out.

Two input modes:

  1. Synthetic / offline test run (no network, no dependencies beyond numpy):
       python scripts/run_pipeline.py --demo --out results/

  2. Real TESS data (requires lightkurve and network access):
       python scripts/run_pipeline.py --tic 261136679 --sector 1 --out results/

The demo mode exists so the pipeline can be exercised and regression-tested
without downloading data, and so reviewers can verify the logic end to end.
"""

from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from src.classify import Features, classify, disagreement  # noqa: E402
from src.periodogram import (  # noqa: E402
    LightCurve,
    detrend,
    eclipse_diagnostics,
    half_period_test,
    harmonic_ratios,
    lomb_scargle,
    phase_fold,
)
from src.provenance import ProvenanceRecord, hash_array  # noqa: E402


def load_tess(tic_id: int, sector: int | None) -> LightCurve:
    """Download a TESS light curve from MAST via lightkurve."""
    try:
        import lightkurve as lk
    except ImportError as exc:  # pragma: no cover
        raise SystemExit(
            "lightkurve is required for real data: pip install lightkurve"
        ) from exc

    search = lk.search_lightcurve(f"TIC {tic_id}", mission="TESS", sector=sector)
    if len(search) == 0:
        raise SystemExit(f"no TESS light curve found for TIC {tic_id} sector {sector}")
    lc = search[0].download().remove_nans().normalize()
    return LightCurve(
        t=np.asarray(lc.time.value, dtype=float),
        flux=np.asarray(lc.flux.value, dtype=float),
        flux_err=np.asarray(lc.flux_err.value, dtype=float),
        tic_id=tic_id,
        sector=sector,
        product_id=str(search[0].table["productFilename"][0]),
    )


def synthetic_curve(kind: str, n: int = 4000, seed: int = 7) -> LightCurve:
    """Generate a light curve with a known class, for pipeline verification."""
    rng = np.random.default_rng(seed)
    t = np.sort(rng.uniform(0, 27.0, n))
    noise = 2e-4

    if kind == "delta_scuti":
        period, flux = 0.08, 1.0 + 0.02 * np.sin(2 * np.pi * t / 0.08)
    elif kind == "eclipsing_binary":
        period = 1.5
        phase = (t / period) % 1.0
        flux = np.ones_like(t)
        primary = np.abs(phase) < 0.05
        secondary = np.abs(phase - 0.5) < 0.05
        flux[primary] -= 0.10
        flux[secondary] -= 0.04
    elif kind == "gamma_doradus":
        period = 0.9
        flux = 1.0 + 0.006 * np.sin(2 * np.pi * t / 0.9) + 0.004 * np.sin(2 * np.pi * t / 0.72)
    else:
        raise SystemExit(f"unknown synthetic kind: {kind}")

    return LightCurve(
        t=t,
        flux=flux + rng.normal(0, noise, n),
        flux_err=np.full(n, noise),
        tic_id=-1,
        sector=0,
        product_id=f"synthetic:{kind}:{period:.4f}",
    )


def analyse(lc: LightCurve, baseline_label: str | None, out_dir: Path) -> dict:
    cleaned = detrend(lc)
    pgram = lomb_scargle(cleaned)

    # An eclipsing binary with two minima per cycle peaks at half its true
    # orbital period; resolve that before anything downstream uses the period.
    hp = half_period_test(cleaned, pgram)
    period = hp["period_days"]

    phase, folded = phase_fold(cleaned, period)
    diag = eclipse_diagnostics(phase, folded)

    amplitude = float(np.percentile(cleaned.flux, 95) - np.percentile(cleaned.flux, 5)) / 2.0
    features = Features(
        period_days=period,
        amplitude=amplitude,
        fap_proxy=pgram.fap_estimate,
        harmonic_ratios=harmonic_ratios(pgram),
        depth_primary=diag["depth_primary"],
        depth_secondary=diag["depth_secondary"],
        secondary_to_primary_ratio=diag["secondary_to_primary_ratio"],
        n_points=cleaned.n_points,
        baseline_days=cleaned.baseline_days,
    )
    result = classify(features)
    comparison = disagreement(result.proposed_class, baseline_label or "")

    record = ProvenanceRecord(
        tic_id=lc.tic_id if lc.tic_id is not None else -1,
        sector=lc.sector,
        product_id=lc.product_id,
        product_hash=hash_array(lc.flux),
        parameters={
            "detrend_window_days": 0.5,
            "min_period_days": 0.02,
            "samples_per_peak": 10.0,
            "n_points": lc.n_points,
            "baseline_days": round(lc.baseline_days, 4),
            "half_period_test": hp,
        },
        features={
            "period_days": round(period, 6),
            "amplitude": round(amplitude, 6),
            "fap_proxy": round(pgram.fap_estimate, 3),
            "harmonic_ratios": [round(h, 4) for h in features.harmonic_ratios],
            "depth_primary": round(features.depth_primary, 6),
            "depth_secondary": round(features.depth_secondary, 6),
            "secondary_to_primary_ratio": round(features.secondary_to_primary_ratio, 4),
            "top_peaks": pgram.peaks,
        },
        proposed_class=result.proposed_class,
        confidence=result.confidence,
        reasons=result.reasons,
        baseline_label=baseline_label,
        comparison=comparison,
    )
    path = record.write(out_dir / "provenance")

    return {
        "tic_id": lc.tic_id,
        "sector": lc.sector,
        "period_days": round(period, 6),
        "amplitude": round(amplitude, 6),
        "proposed_class": result.proposed_class,
        "confidence": result.confidence,
        "comparison": comparison,
        "provenance_file": str(path),
    }


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tic", type=int, help="TIC identifier for a real target")
    ap.add_argument("--sector", type=int, default=None, help="TESS sector")
    ap.add_argument("--demo", action="store_true", help="run on synthetic curves instead of real data")
    ap.add_argument("--out", type=Path, default=Path("results"), help="output directory")
    ap.add_argument("--summary", type=Path, default=None, help="optional output CSV path")
    args = ap.parse_args()

    args.out.mkdir(parents=True, exist_ok=True)
    rows: list[dict] = []

    if args.demo:
        for kind in ("delta_scuti", "eclipsing_binary", "gamma_doradus"):
            lc = synthetic_curve(kind)
            row = analyse(lc, baseline_label="VAR", out_dir=args.out)
            row["expected"] = kind
            rows.append(row)
    elif args.tic is not None:
        lc = load_tess(args.tic, args.sector)
        rows.append(analyse(lc, baseline_label=None, out_dir=args.out))
    else:
        raise SystemExit("specify --tic TIC_ID or --demo")

    summary = args.summary or (args.out / "summary.csv")
    with summary.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)

    for row in rows:
        expected = f" (expected {row['expected']})" if "expected" in row else ""
        print(f"{row['proposed_class']:<28} period={row['period_days']:<10} {row['confidence']}{expected}")
    print(f"\nsummary written to {summary}")


if __name__ == "__main__":
    main()
