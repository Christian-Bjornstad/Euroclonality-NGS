from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Any

import pandas as pd
import yaml


@dataclass(frozen=True)
class NdcSample:
    sample: str
    metrics: dict[str, Any]
    rearrangements: pd.DataFrame
    variants: pd.DataFrame
    structural_variants: pd.DataFrame
    cnv_files: list[Path]


def load_ndc_config(path: str | Path) -> dict[str, Any]:
    with Path(path).open("r", encoding="utf-8") as handle:
        return yaml.safe_load(handle) or {}


def read_gathered(path: str | Path) -> pd.DataFrame:
    table = pd.read_csv(path, sep="\t")
    table.columns = [column.strip() for column in table.columns]
    for column in ["numerator", "denominator", "% or ratio", "in class", "of genes"]:
        table[column] = pd.to_numeric(table[column], errors="coerce")
    for column in table.columns:
        if table[column].dtype == object:
            table[column] = table[column].fillna("").astype(str).str.strip()
    return table


def read_metrics(path: str | Path | None) -> dict[str, dict[str, Any]]:
    if path is None:
        return {}
    metrics_path = Path(path)
    if not metrics_path.exists():
        return {}
    raw = pd.read_csv(metrics_path, sep="\t", index_col=0)
    result: dict[str, dict[str, Any]] = {}
    for sample in raw.columns:
        result[sample] = {str(metric).strip(): value for metric, value in raw[sample].items()}
    return result


def build_ndc_samples(
    gathered: pd.DataFrame,
    config: dict[str, Any],
    metrics: dict[str, dict[str, Any]] | None = None,
    source_dir: str | Path | None = None,
) -> list[NdcSample]:
    thresholds = config.get("thresholds", {})
    min_r = int(thresholds.get("minimum_rearrangement_fragments", 6))
    min_sv = int(thresholds.get("minimum_sv_fragments", 6))
    min_vaf = float(thresholds.get("minimum_variant_vaf_percent", 4))
    metrics = metrics or {}
    source = Path(source_dir).resolve() if source_dir else None

    samples: list[NdcSample] = []
    for sample, rows in gathered.groupby("sample", sort=True):
        rearrangements = rows[rows["class1"] == "R"].copy()
        rearrangements["functional_status"] = rearrangements["event comments"].map(_functional_status)
        rearrangements["has_clear_junction"] = ~rearrangements["event3"].str.contains("X", na=False)
        rearrangements["evidence_note"] = rearrangements.apply(
            lambda row: _rearrangement_evidence_note(row, min_r),
            axis=1,
        )
        rearrangements["meets_fragment_threshold"] = rearrangements["numerator"].fillna(0) >= min_r
        rearrangements = rearrangements.sort_values(
            ["numerator", "% or ratio", "of genes"],
            ascending=False,
        )

        variants = rows[rows["class1"] == "VAR"].copy()
        variants = _annotate_variants(variants, min_vaf, config)
        variants = variants.sort_values(
            ["clinical_priority", "% or ratio", "numerator"],
            ascending=[False, False, False],
        )

        sv = rows[rows["class1"] == "SV"].copy()
        sv["evidence_note"] = sv.apply(lambda row: _sv_evidence_note(row, min_sv), axis=1)
        sv["meets_fragment_threshold"] = sv["numerator"].fillna(0) >= min_sv
        sv = sv.sort_values(["numerator", "% or ratio"], ascending=False)

        samples.append(
            NdcSample(
                sample=str(sample),
                metrics=metrics.get(str(sample), {}),
                rearrangements=rearrangements,
                variants=variants,
                structural_variants=sv,
                cnv_files=_find_cnv_files(str(sample), config, source),
            )
        )
    return samples


def _annotate_variants(variants: pd.DataFrame, min_vaf: float, config: dict[str, Any]) -> pd.DataFrame:
    if variants.empty:
        return variants
    maximum_population_af = float(config.get("thresholds", {}).get("maximum_population_af", 0.01))
    annotations = variants["event comments"].map(parse_variant_comments)
    for key in ["IMPACT", "CLIN_SIG", "Consequence", "HGVSc", "HGVSp", "MAX_AF", "gnomAD_NFE_AF", "status"]:
        variants[key] = annotations.map(lambda value: value.get(key, ""))
    variants["is_curated"] = ~variants["event3"].str.contains("complete", case=False, na=False)
    variants["passes_vaf"] = variants["% or ratio"].fillna(0) >= min_vaf
    variants["population_af"] = variants.apply(_population_af, axis=1)
    variants["rare_enough"] = variants["population_af"].isna() | (variants["population_af"] <= maximum_population_af)
    variants["clinical_priority"] = variants.apply(_variant_priority, axis=1)
    variants["evidence_note"] = variants.apply(_variant_evidence_note, axis=1)
    return variants


def parse_variant_comments(text: str) -> dict[str, str]:
    annotations: dict[str, str] = {}
    if not isinstance(text, str):
        return annotations
    for block in text.split("  "):
        if ":" in block:
            key, value = block.split(":", 1)
            annotations[key.strip()] = value.strip()
    for block in text.split("|"):
        if ":" in block:
            key, value = block.split(":", 1)
            annotations[key.strip()] = value.strip()
    return annotations


def _functional_status(text: str) -> str:
    lowered = str(text).lower()
    if "unproductive" in lowered:
        return "unproductive"
    if "potentially productive" in lowered:
        return "potentially productive"
    if "productive" in lowered:
        return "productive"
    if "unknown" in lowered:
        return "unknown"
    return ""


def _rearrangement_evidence_note(row: pd.Series, minimum_fragments: int) -> str:
    if row.get("numerator", 0) < minimum_fragments:
        return "below fragment review threshold"
    if not bool(row.get("has_clear_junction", False)):
        return "meets fragment threshold; junction contains X"
    comments = str(row.get("event comments", "")).lower()
    caution_terms = ["ighd7-27", "kde", "trbd1", "trbd2", "trg"]
    if any(term in comments for term in caution_terms):
        return "meets fragment threshold; artefact-prone pattern"
    return "meets fragment threshold; clear junction"


def _sv_evidence_note(row: pd.Series, minimum_fragments: int) -> str:
    if row.get("numerator", 0) < minimum_fragments:
        return "below structural-variant review threshold"
    context = str(row.get("sequence context", "")).upper()
    if "NNNN" in context:
        return "meets fragment threshold; review breakpoint sequence quality"
    return "meets structural-variant fragment threshold"


def _variant_priority(row: pd.Series) -> int:
    clin_sig = str(row.get("CLIN_SIG", "")).lower()
    impact = str(row.get("IMPACT", "")).upper()
    if "pathogenic" in clin_sig:
        return 5
    if bool(row.get("is_curated")) and impact == "HIGH" and bool(row.get("passes_vaf")):
        return 4
    if bool(row.get("is_curated")) and impact == "MODERATE" and bool(row.get("passes_vaf")) and bool(row.get("rare_enough")):
        return 3
    if bool(row.get("is_curated")) and bool(row.get("passes_vaf")):
        return 2
    if bool(row.get("is_curated")):
        return 1
    return 0


def _variant_evidence_note(row: pd.Series) -> str:
    if not bool(row.get("is_curated")):
        return "complete-list variant; usually not primary"
    if not bool(row.get("passes_vaf")):
        return "curated, but below validated VAF threshold"
    clin_sig = str(row.get("CLIN_SIG", "")).lower()
    if "pathogenic" in clin_sig:
        return "pathogenic/likely pathogenic annotation"
    if str(row.get("IMPACT", "")).upper() in {"HIGH", "MODERATE"} and bool(row.get("rare_enough")):
        return "curated functional variant above VAF threshold"
    return "curated variant above VAF threshold"


def _population_af(row: pd.Series) -> float | None:
    for column in ["gnomAD_NFE_AF", "MAX_AF"]:
        value = pd.to_numeric(row.get(column, ""), errors="coerce")
        if not pd.isna(value):
            return float(value)
    return None


def _find_cnv_files(sample: str, config: dict[str, Any], source_dir: Path | None) -> list[Path]:
    if source_dir is None:
        return []
    files = []
    for pattern in config.get("files", {}).get("cnv_patterns", []):
        candidate = (source_dir / pattern.format(sample=sample)).resolve()
        if candidate.exists():
            files.append(candidate)
    return files
