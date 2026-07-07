from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from sklearn.neighbors import NearestNeighbors


def add_local_candidate_score(frame: pd.DataFrame, k: int = 12) -> pd.DataFrame:
    out = frame.copy()
    out["local_candidate_fraction"] = np.nan
    for stage, group in out[out["qc_pass"]].groupby("stage"):
        if len(group) < 2:
            continue
        n_neighbors = min(k + 1, len(group))
        model = NearestNeighbors(n_neighbors=n_neighbors)
        model.fit(group[["x", "y"]])
        indices = model.kneighbors(return_distance=False)
        values = group["candidate_bglp"].astype(float).to_numpy()
        local = []
        for row_i, neighbor_indices in enumerate(indices):
            neighbor_indices = [i for i in neighbor_indices if i != row_i][:k]
            if neighbor_indices:
                local.append(float(values[neighbor_indices].mean()))
            else:
                local.append(float(values[row_i]))
        out.loc[group.index, "local_candidate_fraction"] = local
    return out


def save_spatial_plots(
    frame: pd.DataFrame,
    output_dir: Path,
    score_column: str,
) -> list[Path]:
    output_dir.mkdir(parents=True, exist_ok=True)
    paths: list[Path] = []
    for stage, group in frame[frame["qc_pass"]].groupby("stage"):
        fig, ax = plt.subplots(figsize=(7, 6))
        scatter = ax.scatter(group["x"], group["y"], c=group[score_column], s=18, alpha=0.8)
        ax.set_title(f"{stage}: {score_column}")
        ax.set_xlabel("x")
        ax.set_ylabel("y")
        ax.set_aspect("equal", adjustable="box")
        fig.colorbar(scatter, ax=ax, label=score_column)
        fig.tight_layout()
        path = output_dir / f"spatial_{score_column}_{stage}.png"
        fig.savefig(path, dpi=180)
        plt.close(fig)
        paths.append(path)
    return paths
