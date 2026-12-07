"""Provenance records.

A classification without a traceable source is treated as no classification.
Every pipeline run emits one record per target: the input product identifier,
the processing parameters, the measured features, the proposed class and the
reasoning that produced it.
"""

from __future__ import annotations

import hashlib
import json
import platform
from dataclasses import asdict, dataclass, field
from datetime import datetime, timezone
from pathlib import Path

PIPELINE_VERSION = "0.1.0-dev"


@dataclass
class ProvenanceRecord:
    tic_id: int
    sector: int | None
    product_id: str | None
    product_hash: str | None
    parameters: dict
    features: dict
    proposed_class: str
    confidence: str
    reasons: list[str]
    baseline_label: str | None = None
    comparison: str | None = None
    pipeline_version: str = PIPELINE_VERSION
    created_utc: str = field(
        default_factory=lambda: datetime.now(timezone.utc).isoformat(timespec="seconds")
    )
    environment: dict = field(default_factory=dict)

    def __post_init__(self) -> None:
        if not self.environment:
            self.environment = {
                "python": platform.python_version(),
                "platform": platform.platform(),
            }

    def to_json(self) -> str:
        return json.dumps(asdict(self), indent=2, ensure_ascii=False)

    def write(self, directory: Path) -> Path:
        directory.mkdir(parents=True, exist_ok=True)
        suffix = f"_s{self.sector}" if self.sector is not None else ""
        path = directory / f"tic_{self.tic_id}{suffix}.json"
        path.write_text(self.to_json(), encoding="utf-8")
        return path


def hash_array(values) -> str:
    """Stable content hash of a light-curve array, for input traceability."""
    import numpy as np

    arr = np.ascontiguousarray(np.asarray(values, dtype=float))
    return hashlib.sha256(arr.tobytes()).hexdigest()[:16]
