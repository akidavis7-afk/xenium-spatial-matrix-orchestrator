from __future__ import annotations

from pathlib import Path

import pandas as pd


def _table(frame: pd.DataFrame, max_rows: int = 20) -> str:
    if frame.empty:
        return "_No rows._"
    return frame.head(max_rows).to_markdown(index=False)


def write_report(
    output_path: Path,
    qc: pd.DataFrame,
    cells: pd.DataFrame,
    module_summary: pd.DataFrame,
    differential: pd.DataFrame,
    genes_present: dict[str, list[str]],
    thresholds: dict[str, float],
    stage_a: str,
    stage_b: str,
) -> None:
    candidate_counts = (
        cells[cells["qc_pass"]]
        .groupby("stage", as_index=False)
        .agg(qc_cells=("cell_id", "count"), candidate_cells=("candidate_bglp", "sum"))
    )
    candidate_counts["candidate_rate"] = (
        candidate_counts["candidate_cells"] / candidate_counts["qc_cells"]
    ).round(4)

    marker_lines = [
        f"- **{name}**: {', '.join(genes) if genes else 'no genes present'}"
        for name, genes in genes_present.items()
    ]
    threshold_lines = [f"- **{name}**: {value:.4f}" for name, value in thresholds.items()]

    top_positive = differential.sort_values("avg_log2FC", ascending=False).head(10)
    top_negative = differential.sort_values("avg_log2FC", ascending=True).head(10)

    text = f"""# Xenium BGLP companion report

This report is a **reproducibility and screening aid**, not a definitive cell annotation or an independent reproduction of the paper.

## QC summary

{_table(qc)}

## Candidate BGLP screening

Candidate cells are QC-passing cells above the configured percentile for the selected astroglial and proliferation modules.

{_table(candidate_counts)}

### Marker genes found in the input

{chr(10).join(marker_lines)}

### Candidate thresholds

{chr(10).join(threshold_lines)}

## Mean marker-module scores by stage

{_table(module_summary)}

## Stage comparison

Differential screening compares **{stage_a}** with **{stage_b}** among candidate cells. Positive log2 fold change means higher in {stage_a}.

### Top genes higher in {stage_a}

{_table(top_positive)}

### Top genes higher in {stage_b}

{_table(top_negative)}

## Scientific caution

- Module scores depend on the selected panel and marker list.
- Percentile-based candidate calls are exploratory and should be checked against morphology, anatomical location, and expert annotation.
- A real analysis should preserve biological replicates and avoid treating cells from one tissue section as independent animals.
- Sex, batch, section, and segmentation effects should be modeled when metadata are available.
"""
    output_path.write_text(text, encoding="utf-8")
