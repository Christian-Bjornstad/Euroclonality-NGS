from pathlib import Path

from euroclonality_ngs.ndc import build_ndc_samples, load_ndc_config, read_gathered, read_metrics


def _example_data_root() -> Path:
    repo_root = Path(__file__).resolve().parents[1]
    local_root = repo_root / "data" / "raw" / "euroclonality-ngs" / "EuroClonality-NDC-assay-example-files" / "EuroClonality-NDC assay example files"
    if local_root.exists():
        return local_root
    return Path(r"C:\Users\molpa\Downloads\euroclonality-ngs\EuroClonality-NDC-assay-example-files\EuroClonality-NDC assay example files")


def test_ndc_example_data_builds_sample_summaries() -> None:
    root = _example_data_root()
    if not root.exists():
        return
    config = load_ndc_config(Path(__file__).resolve().parents[1] / "configs" / "ndc.yaml")
    gathered = read_gathered(root / "ExampleCellLines.gathered.tsv")
    metrics = read_metrics(root / "ExampleCellLines.gathered.metrics.tsv")

    samples = build_ndc_samples(gathered, config, metrics=metrics, source_dir=root)
    ca46 = next(sample for sample in samples if sample.sample == "CA46")

    assert len(samples) == 8
    assert not ca46.rearrangements.empty
    assert not ca46.variants.empty
    assert not ca46.structural_variants.empty
    assert ca46.metrics["e  reads mapped pct"] == 98.9
    assert all(path.is_absolute() for path in ca46.cnv_files)


def test_ndc_evidence_notes_do_not_make_clinical_calls() -> None:
    root = _example_data_root()
    if not root.exists():
        return
    config = load_ndc_config(Path(__file__).resolve().parents[1] / "configs" / "ndc.yaml")
    gathered = read_gathered(root / "ExampleCellLines.gathered.tsv")
    samples = build_ndc_samples(gathered, config, source_dir=root)

    forbidden_terms = ["candidate clonal", "candidate structural", "diagnostic", "malignant"]
    notes = []
    for sample in samples:
        notes.extend(sample.rearrangements["evidence_note"].dropna().astype(str).tolist())
        notes.extend(sample.structural_variants["evidence_note"].dropna().astype(str).tolist())
        notes.extend(sample.variants["evidence_note"].dropna().astype(str).tolist())

    joined_notes = " ".join(notes).lower()
    assert all(term not in joined_notes for term in forbidden_terms)
