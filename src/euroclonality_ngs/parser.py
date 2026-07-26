from __future__ import annotations

from pathlib import Path
from typing import Any

import pandas as pd
import yaml

from .models import NORMALIZED_COLUMNS


def load_config(path: str | Path) -> dict[str, Any]:
    with Path(path).open("r", encoding="utf-8") as handle:
        config = yaml.safe_load(handle) or {}
    if "columns" not in config:
        raise ValueError("Config must include a 'columns' mapping.")
    return config


def read_basespace_table(path: str | Path) -> pd.DataFrame:
    input_path = Path(path)
    suffix = input_path.suffix.lower()
    if suffix in {".xlsx", ".xlsm", ".xls"}:
        return pd.read_excel(input_path)
    if suffix in {".csv", ".tsv", ".txt"}:
        sep = "\t" if suffix in {".tsv", ".txt"} else ","
        return pd.read_csv(input_path, sep=sep)
    raise ValueError(f"Unsupported input file type: {input_path.suffix}")


def normalize_columns(raw: pd.DataFrame, config: dict[str, Any]) -> pd.DataFrame:
    aliases = config.get("columns", {})
    rename_map: dict[str, str] = {}
    lower_to_actual = {str(column).strip().lower(): column for column in raw.columns}

    for target, names in aliases.items():
        for name in names:
            actual = lower_to_actual.get(str(name).strip().lower())
            if actual is not None:
                rename_map[actual] = target
                break

    normalized = raw.rename(columns=rename_map).copy()
    for column in NORMALIZED_COLUMNS:
        if column not in normalized.columns:
            normalized[column] = pd.NA

    normalized = normalized[NORMALIZED_COLUMNS]
    normalized["reads"] = pd.to_numeric(normalized["reads"], errors="coerce").fillna(0).astype(int)
    normalized["frequency"] = normalized["frequency"].apply(_parse_frequency)
    normalized["total_reads"] = pd.to_numeric(normalized["total_reads"], errors="coerce")

    for column in ["patient_id", "sample_id", "run_id", "locus", "v_gene", "j_gene", "cdr3", "productive", "interpretation"]:
        normalized[column] = normalized[column].fillna("").astype(str).str.strip()

    normalized = normalized.sort_values(["patient_id", "sample_id", "frequency", "reads"], ascending=[True, True, False, False])
    return normalized


def validate_normalized_table(table: pd.DataFrame) -> list[str]:
    issues: list[str] = []
    required = ["patient_id", "sample_id", "locus", "reads", "frequency"]
    for column in required:
        if table[column].isna().all() or (table[column].astype(str).str.strip() == "").all():
            issues.append(f"Required clinical/reporting column is empty: {column}")

    if (table["frequency"] > 1).any():
        issues.append("Some clone frequencies are above 1.0 after normalization.")
    if (table["frequency"] < 0).any():
        issues.append("Some clone frequencies are negative.")
    if (table["reads"] < 0).any():
        issues.append("Some read counts are negative.")
    return issues


def _parse_frequency(value: Any) -> float:
    if pd.isna(value):
        return 0.0
    if isinstance(value, str):
        cleaned = value.strip().replace("%", "")
        number = pd.to_numeric(cleaned, errors="coerce")
    else:
        number = pd.to_numeric(value, errors="coerce")
    if pd.isna(number):
        return 0.0
    frequency = float(number)
    return frequency / 100 if frequency > 1 else frequency
