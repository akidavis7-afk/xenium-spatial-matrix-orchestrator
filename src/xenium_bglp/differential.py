from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.stats import ttest_ind

from .markers import log_normalize


def benjamini_hochberg(pvalues: np.ndarray) -> np.ndarray:
    pvalues = np.asarray(pvalues, dtype=float)
    n = len(pvalues)
    order = np.argsort(pvalues)
    ranked = pvalues[order]
    adjusted = ranked * n / np.arange(1, n + 1)
    adjusted = np.minimum.accumulate(adjusted[::-1])[::-1]
    adjusted = np.clip(adjusted, 0, 1)
    result = np.empty(n, dtype=float)
    result[order] = adjusted
    return result


def compare_stages(
    frame: pd.DataFrame,
    gene_columns: list[str],
    stage_a: str,
    stage_b: str,
    candidate_only: bool = True,
    scale_factor: float = 10_000.0,
) -> pd.DataFrame:
    subset = frame[frame["qc_pass"]].copy()
    if candidate_only:
        subset = subset[subset["candidate_bglp"]]

    a = subset[subset["stage"] == stage_a]
    b = subset[subset["stage"] == stage_b]
    if len(a) < 2 or len(b) < 2:
        raise ValueError(
            f"At least two cells per stage are required; got {len(a)} {stage_a} and {len(b)} {stage_b}."
        )

    norm = log_normalize(subset, gene_columns, scale_factor=scale_factor)
    a_norm = norm.loc[a.index]
    b_norm = norm.loc[b.index]

    rows = []
    for gene in gene_columns:
        mean_a_raw = float(a[gene].mean())
        mean_b_raw = float(b[gene].mean())
        log2fc = float(np.log2((mean_a_raw + 0.5) / (mean_b_raw + 0.5)))
        statistic, pvalue = ttest_ind(a_norm[gene], b_norm[gene], equal_var=False, nan_policy="omit")
        if np.isnan(pvalue):
            pvalue = 1.0
        rows.append(
            {
                "gene": gene,
                f"mean_{stage_a}": round(mean_a_raw, 6),
                f"mean_{stage_b}": round(mean_b_raw, 6),
                "avg_log2FC": round(log2fc, 6),
                "t_statistic": round(float(statistic) if not np.isnan(statistic) else 0.0, 6),
                "p_value": float(pvalue),
            }
        )

    result = pd.DataFrame(rows)
    result["p_adj"] = benjamini_hochberg(result["p_value"].to_numpy())
    return result.sort_values(["p_adj", "avg_log2FC"], ascending=[True, False]).reset_index(drop=True)
