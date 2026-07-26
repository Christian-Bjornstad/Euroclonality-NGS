from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import pandas as pd


NORMALIZED_COLUMNS = [
    "patient_id",
    "sample_id",
    "run_id",
    "locus",
    "v_gene",
    "j_gene",
    "cdr3",
    "sequence",
    "reads",
    "frequency",
    "productive",
    "interpretation",
    "total_reads",
]


@dataclass(frozen=True)
class ReportContext:
    patient_id: str
    sample_id: str
    run_id: str
    assay_name: str
    lab_name: str
    disclaimer: str
    output_path: Path
    qc_flags: list[str]
    summary_call: str
    top_clones: pd.DataFrame
    all_clones: pd.DataFrame
    total_reads: int | None
    dominant_clone_frequency: float
