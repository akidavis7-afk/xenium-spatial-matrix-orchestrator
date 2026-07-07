from pathlib import Path

import pandas as pd
import yaml

from xenium_bglp.pipeline import run_pipeline


def test_end_to_end(tmp_path: Path):
    rows = []
    for stage in ["P0", "P6"]:
        for i in range(12):
            rows.append({
                "cell_id": f"{stage}_{i}", "stage": stage, "x": i, "y": i + 1,
                "Sox9": 10, "Gfap": 8, "Pcna": 7, "Mki67": 6,
                "Nes": 12 if stage == "P0" else 2,
                "Gdf10": 2 if stage == "P0" else 12,
                "Actb": 5,
            })
    input_path = tmp_path / "input.csv"
    pd.DataFrame(rows).to_csv(input_path, index=False)
    config = {
        "qc": {"min_counts": 1, "min_features": 1},
        "marker_modules": {
            "astroglial": ["Sox9", "Gfap"],
            "proliferation": ["Pcna", "Mki67"],
            "stemness": ["Nes"],
            "bg_like": ["Gdf10"],
        },
        "scoring": {"scale_factor": 10000, "candidate_modules": ["astroglial", "proliferation"], "candidate_percentile": 10},
        "comparison": {"stage_a": "P0", "stage_b": "P6", "candidate_only": True},
        "spatial": {"neighbors": 3},
    }
    config_path = tmp_path / "config.yaml"
    config_path.write_text(yaml.safe_dump(config), encoding="utf-8")
    output = tmp_path / "out"
    summary = run_pipeline(input_path, config_path, output)
    assert summary["cells_total"] == 24
    for name in [
        "cells_scored.csv", "qc_summary.csv", "marker_module_summary.csv",
        "differential_expression.csv", "report.md", "summary.json", "run_manifest.json",
        "spatial_score_stemness_P0.png", "spatial_score_stemness_P6.png",
    ]:
        assert (output / name).exists(), name
