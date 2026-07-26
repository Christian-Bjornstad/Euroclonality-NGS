from pathlib import Path

from euroclonality_ngs.parser import load_config, normalize_columns, read_basespace_table, validate_normalized_table


def test_example_file_normalizes_without_validation_errors() -> None:
    root = Path(__file__).resolve().parents[1]
    config = load_config(root / "configs" / "panel.yaml")
    raw = read_basespace_table(root / "examples" / "basespace_clonotypes_example.csv")

    normalized = normalize_columns(raw, config)

    assert validate_normalized_table(normalized) == []
    assert normalized.iloc[0]["patient_id"] == "PAT-001"
    assert normalized.iloc[0]["sample_id"] == "S-001"
    assert normalized["frequency"].max() == 0.412
