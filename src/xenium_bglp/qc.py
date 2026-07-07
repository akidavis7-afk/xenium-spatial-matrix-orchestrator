from __future__ import annotations

import pandas as pd


def compute_qc(
    frame: pd.DataFrame,
    gene_columns: list[str],
    min_counts: int,
    min_features: int,
) -> pd.DataFrame:
    out = frame.copy()
    out["nCount"] = out[gene_columns].sum(axis=1)
    out["nFeature"] = (out[gene_columns] > 0).sum(axis=1)
    out["qc_pass"] = (out["nCount"] > min_counts) & (out["nFeature"] > min_features)
    return out


def qc_summary(frame: pd.DataFrame) -> pd.DataFrame:
    return (
        frame.groupby("stage", as_index=False)
        .agg(
            cells_total=("cell_id", "count"),
            cells_pass=("qc_pass", "sum"),
            median_counts=("nCount", "median"),
            median_features=("nFeature", "median"),
        )
        .assign(pass_rate=lambda x: (x["cells_pass"] / x["cells_total"]).round(4))
    )
