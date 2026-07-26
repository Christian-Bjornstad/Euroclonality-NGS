from __future__ import annotations

from pathlib import Path
from typing import Any

import pandas as pd
import plotly.express as px
from jinja2 import Environment, FileSystemLoader, select_autoescape

from .models import ReportContext


def build_report_contexts(table: pd.DataFrame, config: dict[str, Any], output_dir: str | Path) -> list[ReportContext]:
    report_config = config.get("report", {})
    thresholds = config.get("thresholds", {})
    top_n = int(thresholds.get("report_top_n_clones", 10))
    min_reads = int(thresholds.get("minimum_total_reads", 0))
    dominant_frequency = float(thresholds.get("dominant_clone_frequency", 0.05))

    contexts: list[ReportContext] = []
    for (patient_id, sample_id), sample in table.groupby(["patient_id", "sample_id"], dropna=False):
        sample = sample.sort_values(["frequency", "reads"], ascending=False).copy()
        total_reads = _sample_total_reads(sample)
        qc_flags = []
        if total_reads is not None and total_reads < min_reads:
            qc_flags.append(f"Total reads below configured threshold ({total_reads:,} < {min_reads:,}).")
        if sample["frequency"].max() < dominant_frequency:
            qc_flags.append("No clone exceeds the configured dominant-clone frequency threshold.")

        summary_call = _summary_call(sample, dominant_frequency)
        safe_patient = _safe_filename(str(patient_id) or "unknown_patient")
        safe_sample = _safe_filename(str(sample_id) or "unknown_sample")
        output_path = Path(output_dir) / f"{safe_patient}_{safe_sample}_report.html"

        contexts.append(
            ReportContext(
                patient_id=str(patient_id),
                sample_id=str(sample_id),
                run_id=_first_value(sample["run_id"]),
                assay_name=report_config.get("assay_name", "NGS clonality panel"),
                lab_name=report_config.get("lab_name", "Molecular diagnostics"),
                disclaimer=report_config.get("disclaimer", ""),
                output_path=output_path,
                qc_flags=qc_flags,
                summary_call=summary_call,
                top_clones=sample.head(top_n),
                all_clones=sample,
                total_reads=total_reads,
                dominant_clone_frequency=dominant_frequency,
            )
        )
    return contexts


def render_reports(contexts: list[ReportContext], template_dir: str | Path | None = None) -> list[Path]:
    if template_dir is None:
        template_dir = Path(__file__).parent / "templates"
    env = Environment(
        loader=FileSystemLoader(template_dir),
        autoescape=select_autoescape(["html"]),
    )
    template = env.get_template("patient_report.html.j2")

    outputs: list[Path] = []
    for context in contexts:
        context.output_path.parent.mkdir(parents=True, exist_ok=True)
        html = template.render(
            context=context,
            abundance_plot=_clone_abundance_plot(context.top_clones),
            locus_plot=_locus_plot(context.all_clones),
            format_percent=lambda value: f"{value:.1%}",
        )
        context.output_path.write_text(html, encoding="utf-8")
        outputs.append(context.output_path)
    return outputs


def _clone_abundance_plot(table: pd.DataFrame) -> str:
    plot_table = table.copy()
    plot_table["clone_label"] = plot_table.apply(
        lambda row: " | ".join(part for part in [row["locus"], row["v_gene"], row["j_gene"], row["cdr3"]] if str(part)),
        axis=1,
    )
    fig = px.bar(
        plot_table,
        x="frequency",
        y="clone_label",
        orientation="h",
        color="locus",
        hover_data=["reads", "productive", "interpretation"],
        labels={"frequency": "Clone frequency", "clone_label": "Clone"},
        title="Dominant sequences",
    )
    fig.update_layout(yaxis={"categoryorder": "total ascending"}, height=max(360, 45 * len(plot_table)))
    fig.update_xaxes(tickformat=".0%")
    return fig.to_html(full_html=False, include_plotlyjs="cdn")


def _locus_plot(table: pd.DataFrame) -> str:
    locus = table.groupby("locus", as_index=False)["reads"].sum().sort_values("reads", ascending=False)
    fig = px.pie(locus, names="locus", values="reads", title="Reads by locus", hole=0.45)
    fig.update_traces(textposition="inside", textinfo="percent+label")
    fig.update_layout(height=360)
    return fig.to_html(full_html=False, include_plotlyjs=False)


def _sample_total_reads(sample: pd.DataFrame) -> int | None:
    total_reads = sample["total_reads"].dropna()
    if not total_reads.empty:
        return int(total_reads.max())
    reads_sum = int(sample["reads"].sum())
    return reads_sum if reads_sum > 0 else None


def _summary_call(sample: pd.DataFrame, dominant_frequency: float) -> str:
    supplied_calls = [call for call in sample["interpretation"].dropna().astype(str).unique() if call]
    dominant = sample[sample["frequency"] >= dominant_frequency]
    if supplied_calls:
        return "; ".join(supplied_calls[:3])
    if not dominant.empty:
        loci = ", ".join(sorted(dominant["locus"].dropna().astype(str).unique()))
        return f"Dominant clone(s) detected in {loci}"
    return "No dominant clone detected by configured threshold"


def _first_value(series: pd.Series) -> str:
    values = [value for value in series.dropna().astype(str).str.strip().unique() if value]
    return values[0] if values else ""


def _safe_filename(value: str) -> str:
    allowed = []
    for char in value:
        allowed.append(char if char.isalnum() or char in {"-", "_"} else "_")
    return "".join(allowed).strip("_") or "unknown"
