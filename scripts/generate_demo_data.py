from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd


GENES = [
    "Sox9", "Gfap", "Slc1a3", "Aldh1l1",
    "Pcna", "Mki67", "Top2a",
    "Nes", "Sox4", "Sox11", "Foxm1",
    "Gdf10", "Gria1", "Tnc", "Sept4", "Nfia",
    "Pax6", "Neurod1", "Olig2", "Pax2",
    "Calb1", "Tbr1", "Actb", "Gapdh", "Rplp0",
]


def poisson_vector(rng: np.random.Generator, means: dict[str, float]) -> dict[str, int]:
    return {gene: int(rng.poisson(means.get(gene, 0.3))) for gene in GENES}


def make_stage(rng: np.random.Generator, stage: str, n: int, x_offset: float) -> list[dict]:
    rows = []
    for i in range(n):
        is_bglp = rng.random() < (0.20 if stage == "P0" else 0.16)
        is_bg = (not is_bglp) and rng.random() < 0.30
        if is_bglp:
            means = {
                "Sox9": 18, "Gfap": 10, "Slc1a3": 8, "Aldh1l1": 7,
                "Pcna": 12, "Mki67": 10, "Top2a": 8,
                "Actb": 10, "Gapdh": 10, "Rplp0": 8,
            }
            if stage == "P0":
                means.update({"Nes": 18, "Sox4": 14, "Sox11": 13, "Foxm1": 11,
                              "Gdf10": 3, "Gria1": 3, "Tnc": 4, "Sept4": 3, "Nfia": 3})
            else:
                means.update({"Nes": 4, "Sox4": 4, "Sox11": 3, "Foxm1": 3,
                              "Gdf10": 15, "Gria1": 12, "Tnc": 14, "Sept4": 12, "Nfia": 11})
            cx, cy = (35 + x_offset, 55) if stage == "P0" else (65 + x_offset, 45)
        elif is_bg:
            means = {
                "Sox9": 15, "Gfap": 16, "Slc1a3": 12, "Aldh1l1": 10,
                "Gdf10": 9, "Gria1": 8, "Tnc": 8, "Sept4": 7, "Nfia": 8,
                "Actb": 10, "Gapdh": 10, "Rplp0": 8,
            }
            cx, cy = 55 + x_offset, 50
        else:
            means = {
                "Pax6": 9 if rng.random() < 0.35 else 1,
                "Neurod1": 8 if rng.random() < 0.35 else 1,
                "Olig2": 7 if rng.random() < 0.20 else 1,
                "Pax2": 7 if rng.random() < 0.20 else 1,
                "Calb1": 7 if rng.random() < 0.15 else 1,
                "Actb": 9, "Gapdh": 9, "Rplp0": 7,
                "Sox9": 1, "Gfap": 1,
            }
            cx, cy = 50 + x_offset, 50

        row = {
            "cell_id": f"{stage}_{i:04d}",
            "stage": stage,
            "x": float(rng.normal(cx, 16)),
            "y": float(rng.normal(cy, 16)),
            **poisson_vector(rng, means),
        }
        rows.append(row)
    return rows


def main() -> None:
    rng = np.random.default_rng(260718323)
    rows = make_stage(rng, "P0", 280, 0) + make_stage(rng, "P6", 320, 120)
    frame = pd.DataFrame(rows)
    output = Path("data/demo_cells_wide.csv")
    output.parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(output, index=False)
    print(f"Wrote {output} with {len(frame)} cells and {len(GENES)} genes")


if __name__ == "__main__":
    main()
