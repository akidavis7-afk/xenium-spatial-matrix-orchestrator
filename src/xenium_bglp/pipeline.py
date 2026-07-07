from __future__ import annotations

import hashlib
import json
import platform
from datetime import datetime, timezone
from pathlib import Path

import matplotlib
import numpy
import pandas
import scipy
import sklearn
import yaml

from .differential import compare_stages
from .io import load_expression
from .markers import add_module_scores, flag_candidates, module_summary
from .qc import compute_qc, qc_summary
from .report import write_report
from .spatial import add_local_candidate_score, save_spatial_plots


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def run_pipeline(input_path: Path | str, config_path: Path | str, output_dir: Path | str) -> dict:
    input_path = Path(input_path)
    config_path = Path(config_path)
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    config = yaml.safe_load(config_path.read_text(encoding="utf-8"))
    frame, gene_columns = load_expression(input_path)

    qc_cfg = config["qc"]
    cells = compute_qc(
        frame,
        gene_columns,
        min_counts=int(qc_cfg["min_counts"]),
        min_features=int(qc_cfg["min_features"]),
    )

    scoring_cfg = config["scoring"]
    cells, genes_present = add_module_scores(
        cells,
        gene_columns,
        modules=config["marker_modules"],
        scale_factor=float(scoring_cfg.get("scale_factor", 10_000.0)),
    )
    cells, thresholds = flag_candidates(
        cells,
        module_names=list(scoring_cfg["candidate_modules"]),
        percentile=float(scoring_cfg.get("candidate_percentile", 60.0)),
    )
    cells = add_local_candidate_score(cells, k=int(config.get("spatial", {}).get("neighbors", 12)))

    comparison = config["comparison"]
    differential = compare_stages(
        cells,
        gene_columns,
        stage_a=str(comparison["stage_a"]),
        stage_b=str(comparison["stage_b"]),
        candidate_only=bool(comparison.get("candidate_only", True)),
        scale_factor=float(scoring_cfg.get("scale_factor", 10_000.0)),
    )

    qc_table = qc_summary(cells)
    module_table = module_summary(cells, list(config["marker_modules"].keys()))

    cells.to_csv(output_dir / "cells_scored.csv", index=False)
    qc_table.to_csv(output_dir / "qc_summary.csv", index=False)
    module_table.to_csv(output_dir / "marker_module_summary.csv", index=False)
    differential.to_csv(output_dir / "differential_expression.csv", index=False)
    save_spatial_plots(cells, output_dir, "score_stemness")
    save_spatial_plots(cells, output_dir, "local_candidate_fraction")

    write_report(
        output_dir / "report.md",
        qc_table,
        cells,
        module_table,
        differential,
        genes_present,
        thresholds,
        str(comparison["stage_a"]),
        str(comparison["stage_b"]),
    )

    summary = {
        "cells_total": int(len(cells)),
        "cells_qc_pass": int(cells["qc_pass"].sum()),
        "candidate_cells": int(cells["candidate_bglp"].sum()),
        "genes": len(gene_columns),
        "stage_counts": {str(k): int(v) for k, v in cells.groupby("stage").size().items()},
    }
    (output_dir / "summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")

    manifest = {
        "created_at_utc": datetime.now(timezone.utc).isoformat(),
        "input_file": str(input_path),
        "input_sha256": _sha256(input_path),
        "config_file": str(config_path),
        "config_sha256": _sha256(config_path),
        "python": platform.python_version(),
        "packages": {
            "pandas": pandas.__version__,
            "numpy": numpy.__version__,
            "scipy": scipy.__version__,
            "scikit_learn": sklearn.__version__,
            "matplotlib": matplotlib.__version__,
        },
    }
    (output_dir / "run_manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    return summary
