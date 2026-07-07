from pathlib import Path

import pandas as pd

from xenium_bglp.io import aggregate_transcripts, load_expression


def test_long_and_wide_loading_are_equivalent(tmp_path: Path):
    wide = pd.DataFrame([
        {"cell_id": "c1", "stage": "P0", "x": 1, "y": 2, "Sox9": 2, "Mki67": 1},
        {"cell_id": "c2", "stage": "P6", "x": 3, "y": 4, "Sox9": 0, "Mki67": 3},
    ])
    wide_path = tmp_path / "wide.csv"
    wide.to_csv(wide_path, index=False)

    long = wide.melt(
        id_vars=["cell_id", "stage", "x", "y"],
        var_name="gene",
        value_name="count",
    )
    long_path = tmp_path / "long.csv"
    long.to_csv(long_path, index=False)

    w, wg = load_expression(wide_path)
    l, lg = load_expression(long_path)
    assert wg == lg == ["Mki67", "Sox9"]
    assert w.sort_values("cell_id")[wg].to_numpy().tolist() == l.sort_values("cell_id")[lg].to_numpy().tolist()


def test_transcript_aggregation_filters_qv(tmp_path: Path):
    transcripts = pd.DataFrame([
        {"cell_id": "c1", "feature_name": "Sox9", "x_location": 1, "y_location": 2, "qv": 30},
        {"cell_id": "c1", "feature_name": "Sox9", "x_location": 1, "y_location": 2, "qv": 10},
        {"cell_id": "c1", "feature_name": "Mki67", "x_location": 1, "y_location": 2, "qv": 30},
        {"cell_id": "UNASSIGNED", "feature_name": "Sox9", "x_location": 9, "y_location": 9, "qv": 30},
    ])
    source = tmp_path / "transcripts.csv"
    target = tmp_path / "counts.csv"
    transcripts.to_csv(source, index=False)
    aggregate_transcripts(source, target, stage="P0", min_qv=20, chunksize=2)
    result = pd.read_csv(target)
    assert result["count"].sum() == 2
    assert set(result["gene"]) == {"Sox9", "Mki67"}
