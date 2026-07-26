# EuroClonality NGS reporting starter

This repository is a starter system for turning Illumina BaseSpace exports from EuroClonality-style lymphoid NGS panels into patient-facing clinical summaries for doctors.

It does three things:

1. Ingests a BaseSpace-derived CSV/XLSX clonotype or variant table.
2. Normalizes the columns into a stable internal format.
3. Generates one HTML report per patient/sample with summary calls, QC, and figures.

The current implementation is deliberately conservative: it does not make a diagnostic conclusion by itself. It surfaces the dominant clones, frequencies, QC values, and interpretation text supplied by the lab/pipeline so the report can be reviewed and signed out by qualified staff.

## Folder layout

```text
configs/                 Panel-specific settings and column aliases
data/incoming/           BaseSpace exports go here
data/processed/          Normalized tables created by the pipeline
reports/                 Generated patient reports
src/euroclonality_ngs/   Python reporting package
examples/                Small synthetic example input
```

## Quick start

Install Python dependencies:

```powershell
python -m pip install -r requirements.txt
```

Generate a report from the synthetic example:

```powershell
python -m euroclonality_ngs.cli report `
  --input examples/basespace_clonotypes_example.csv `
  --output reports `
  --config configs/panel.yaml
```

The output will include:

- `data/processed/normalized_clonotypes.csv`
- `reports/PAT-001_S-001_report.html`

## Using real BaseSpace files

Put exported BaseSpace CSV or Excel files in `data/incoming/`, then run:

```powershell
python -m euroclonality_ngs.cli report `
  --input data/incoming/YOUR_EXPORT.csv `
  --output reports `
  --config configs/panel.yaml
```

If the export uses different column names, update `configs/panel.yaml`. You usually should not need to edit Python code for ordinary column-name changes.

## EuroClonality-NDC workflow

The downloaded EuroClonality-NDC material is stored in this project under `data/raw/euroclonality-ngs`. It describes a capture-based targeted NGS assay processed through the EuroClonality-NDC BaseSpace app. The important output for reporting is the `gathered.tsv` / `gathered.xlsx` file, which integrates:

- `R`: IG/TR rearrangements
- `SV`: structural variants/translocations
- `VAR`: sequence variants

The companion `gathered.metrics.tsv` contains per-sample QC metrics, and the CNV PDF/HTML files contain IG, TR, and oncology copy-number plots.

Generate reports from the downloaded example data:

```powershell
python -m euroclonality_ngs.cli ndc-report `
  --gathered "data\raw\euroclonality-ngs\EuroClonality-NDC-assay-example-files\EuroClonality-NDC assay example files\ExampleCellLines.gathered.tsv" `
  --metrics "data\raw\euroclonality-ngs\EuroClonality-NDC-assay-example-files\EuroClonality-NDC assay example files\ExampleCellLines.gathered.metrics.tsv" `
  --source-dir "data\raw\euroclonality-ngs\EuroClonality-NDC-assay-example-files\EuroClonality-NDC assay example files" `
  --output reports\ndc `
  --config configs\ndc.yaml
```

This creates one report per sample, for example `reports/ndc/CA46_ndc_report.html`.

The default NDC report logic follows the analysis guide at a high level and must be treated as an evidence-sorting aid, not as a diagnostic or clonality-calling algorithm:

- rearrangements are marked as meeting the fragment review threshold when `numerator >= 6`
- structural variants are marked as meeting the fragment review threshold when `numerator >= 6`
- sequence variants are prioritized when they are `curated`, functional/pathogenic, and above the configured VAF threshold
- CNV PDFs are linked when matching files are present

The report must not say "clonal", "malignant", "positive", or similar clinical conclusions unless that wording is present in a validated source field or added through local sign-out text after review. The guide notes important interpretation caveats: low-level events can still matter, events above threshold are not automatically true clonal calls, some IG/TR patterns are artefact-prone, sequence variants below 4% VAF are below the validated reporting limit, and CNV is validated only for high molecular-weight DNA.

## What still needs clinical configuration

Before using this for real patient reporting, the lab should define and validate:

- exact BaseSpace export type and required columns
- assay/run QC thresholds
- per-locus clonality criteria
- report wording and sign-out text
- whether low-frequency clones, polyclonal patterns, or oligoclonal patterns should be shown
- local accreditation, disclaimer, and data retention requirements

This repository is a workflow scaffold, not a validated medical device or final diagnostic algorithm.
