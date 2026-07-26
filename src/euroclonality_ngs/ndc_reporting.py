from __future__ import annotations

from pathlib import Path

import pandas as pd
import plotly.express as px
from jinja2 import Environment, FileSystemLoader, select_autoescape

from .ndc import NdcSample


def render_ndc_reports(samples: list[NdcSample], config: dict, output_dir: str | Path) -> list[Path]:
    env = Environment(
        loader=FileSystemLoader(Path(__file__).parent / "templates"),
        autoescape=select_autoescape(["html"]),
    )
    template = env.get_template("ndc_report.html.j2")
    output = Path(output_dir)
    output.mkdir(parents=True, exist_ok=True)
    written: list[Path] = []

    report_config = config.get("report", {})
    thresholds = config.get("thresholds", {})
    for sample in samples:
        path = output / f"{_safe_filename(sample.sample)}_ndc_report.html"
        html = template.render(
            sample=sample,
            report=report_config,
            thresholds=thresholds,
            rearrangement_plot=_rearrangement_plot(sample.rearrangements),
            variant_plot=_variant_plot(sample.variants),
            top_rearrangements=_head(sample.rearrangements, thresholds.get("top_rearrangements", 12)),
        top_variants=_head(sample.variants[sample.variants["clinical_priority"] > 0], thresholds.get("top_variants", 12)),
            top_structural_variants=_head(sample.structural_variants, thresholds.get("top_structural_variants", 10)),
            fmt_pct=lambda value: "" if pd.isna(value) else f"{float(value):.1f}%",
        )
        path.write_text(html, encoding="utf-8")
        written.append(path)
    return written


def _rearrangement_plot(table: pd.DataFrame) -> str:
    if table.empty:
        return ""
    plot_table = table.head(20).copy()
    plot_table["label"] = plot_table.apply(
        lambda row: f"{row['locus']} {row['gene']} - {row['gene partner']}",
        axis=1,
    )
    fig = px.bar(
        plot_table,
        x="numerator",
        y="label",
        color="functional_status",
        orientation="h",
        hover_data=["% or ratio", "of genes", "evidence_note", "junction"],
        title="Top IG/TR rearrangements by supporting fragments",
        labels={"numerator": "Supporting fragments", "label": "Rearrangement"},
    )
    fig.update_layout(height=max(360, 38 * len(plot_table)), yaxis={"categoryorder": "total ascending"})
    return fig.to_html(full_html=False, include_plotlyjs="cdn")


def _variant_plot(table: pd.DataFrame) -> str:
    if table.empty:
        return ""
    plot_table = table[table["clinical_priority"] > 0].head(20).copy()
    if plot_table.empty:
        return ""
    plot_table["label"] = plot_table.apply(lambda row: f"{row['gene']} {row['HGVSp'] or row['HGVSc'] or row['event2']}", axis=1)
    fig = px.scatter(
        plot_table,
        x="% or ratio",
        y="label",
        size="numerator",
        color="evidence_note",
        hover_data=["IMPACT", "CLIN_SIG", "Consequence", "denominator"],
        title="Curated sequence variants for review",
        labels={"% or ratio": "Variant allele frequency (%)", "label": "Variant"},
    )
    fig.update_layout(height=max(360, 38 * len(plot_table)))
    return fig.to_html(full_html=False, include_plotlyjs=False)


def _head(table: pd.DataFrame, n: int | str) -> pd.DataFrame:
    return table.head(int(n)).copy()


def _safe_filename(value: str) -> str:
    return "".join(char if char.isalnum() or char in {"-", "_"} else "_" for char in value).strip("_") or "sample"
