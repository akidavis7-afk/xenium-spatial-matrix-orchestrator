from __future__ import annotations

import numpy as np
import pandas as pd


def log_normalize(
    frame: pd.DataFrame, gene_columns: list[str], scale_factor: float = 10_000.0
) -> pd.DataFrame:
    counts = frame[gene_columns].to_numpy(dtype=float)
    totals = counts.sum(axis=1)
    safe_totals = np.where(totals > 0, totals, 1.0)
    normalized = np.log1p((counts / safe_totals[:, None]) * scale_factor)
    return pd.DataFrame(normalized, columns=gene_columns, index=frame.index)


def add_module_scores(
    frame: pd.DataFrame,
    gene_columns: list[str],
    modules: dict[str, list[str]],
    scale_factor: float = 10_000.0,
) -> tuple[pd.DataFrame, dict[str, list[str]]]:
    out = frame.copy()
    normalized = log_normalize(out, gene_columns, scale_factor=scale_factor)
    genes_present: dict[str, list[str]] = {}

    lower_lookup = {gene.lower(): gene for gene in gene_columns}
    for module_name, requested_genes in modules.items():
        present = [lower_lookup[g.lower()] for g in requested_genes if g.lower() in lower_lookup]
        genes_present[module_name] = present
        if present:
            out[f"score_{module_name}"] = normalized[present].mean(axis=1)
        else:
            out[f"score_{module_name}"] = np.nan
    return out, genes_present


def flag_candidates(
    frame: pd.DataFrame,
    module_names: list[str],
    percentile: float = 60.0,
) -> tuple[pd.DataFrame, dict[str, float]]:
    out = frame.copy()
    qc = out[out["qc_pass"]].copy()
    if qc.empty:
        raise ValueError("No cells passed QC; candidate scoring cannot continue.")

    thresholds: dict[str, float] = {}
    masks = []
    for module_name in module_names:
        column = f"score_{module_name}"
        if column not in out.columns or out[column].isna().all():
            raise ValueError(f"Candidate module '{module_name}' has no genes in the input.")
        threshold = float(np.nanpercentile(qc[column], percentile))
        thresholds[module_name] = threshold
        masks.append(out[column] >= threshold)

    candidate = masks[0]
    for mask in masks[1:]:
        candidate &= mask
    out["candidate_bglp"] = out["qc_pass"] & candidate
    return out, thresholds


def module_summary(frame: pd.DataFrame, module_names: list[str]) -> pd.DataFrame:
    columns = [f"score_{name}" for name in module_names]
    return (
        frame[frame["qc_pass"]]
        .groupby("stage", as_index=False)[columns]
        .mean()
        .rename(columns={f"score_{name}": name for name in module_names})
    )
