from __future__ import annotations

import argparse
from pathlib import Path

from .parser import load_config, normalize_columns, read_basespace_table, validate_normalized_table
from .reporting import build_report_contexts, render_reports
from .ndc import build_ndc_samples, load_ndc_config, read_gathered, read_metrics
from .ndc_reporting import render_ndc_reports


def main() -> None:
    parser = argparse.ArgumentParser(description="Generate clinical NGS clonality reports from BaseSpace exports.")
    subparsers = parser.add_subparsers(dest="command", required=True)

    report = subparsers.add_parser("report", help="Normalize an export and generate patient reports.")
    report.add_argument("--input", required=True, help="BaseSpace CSV/TSV/XLSX export.")
    report.add_argument("--output", default="reports", help="Directory for generated reports.")
    report.add_argument("--config", default="configs/panel.yaml", help="Panel configuration YAML.")
    report.add_argument("--processed-output", default="data/processed/normalized_clonotypes.csv")

    ndc = subparsers.add_parser("ndc-report", help="Generate EuroClonality-NDC integrated reports from gathered files.")
    ndc.add_argument("--gathered", required=True, help="EuroClonality-NDC gathered.tsv or gathered.xlsx exported from BaseSpace.")
    ndc.add_argument("--metrics", help="Optional gathered.metrics.tsv file.")
    ndc.add_argument("--source-dir", help="Directory containing related CNV PDFs.")
    ndc.add_argument("--output", default="reports", help="Directory for generated reports.")
    ndc.add_argument("--config", default="configs/ndc.yaml", help="NDC report configuration YAML.")

    args = parser.parse_args()
    if args.command == "report":
        run_report(args)
    elif args.command == "ndc-report":
        run_ndc_report(args)


def run_report(args: argparse.Namespace) -> None:
    config = load_config(args.config)
    raw = read_basespace_table(args.input)
    normalized = normalize_columns(raw, config)
    issues = validate_normalized_table(normalized)
    if issues:
        issue_text = "\n".join(f"- {issue}" for issue in issues)
        raise SystemExit(f"Input validation failed:\n{issue_text}")

    processed_output = Path(args.processed_output)
    processed_output.parent.mkdir(parents=True, exist_ok=True)
    normalized.to_csv(processed_output, index=False)

    contexts = build_report_contexts(normalized, config, args.output)
    outputs = render_reports(contexts)

    print(f"Wrote normalized table: {processed_output}")
    for output in outputs:
        print(f"Wrote report: {output}")


def run_ndc_report(args: argparse.Namespace) -> None:
    config = load_ndc_config(args.config)
    gathered_path = Path(args.gathered)
    if gathered_path.suffix.lower() in {".xlsx", ".xlsm", ".xls"}:
        gathered = read_basespace_table(gathered_path)
    else:
        gathered = read_gathered(gathered_path)
    metrics = read_metrics(args.metrics)
    source_dir = args.source_dir or gathered_path.parent
    samples = build_ndc_samples(gathered, config, metrics=metrics, source_dir=source_dir)
    outputs = render_ndc_reports(samples, config, args.output)

    print(f"Read {len(gathered):,} gathered events across {len(samples):,} sample(s).")
    for output in outputs:
        print(f"Wrote NDC report: {output}")


if __name__ == "__main__":
    main()
