from __future__ import annotations

from collections import defaultdict
from pathlib import Path
from typing import Iterable

import pandas as pd

META_COLUMNS = {"cell_id", "stage", "x", "y", "gene", "count", "qv"}


def _normalise_metadata_columns(frame: pd.DataFrame) -> pd.DataFrame:
    aliases = {
        "cell": "cell_id",
        "cellid": "cell_id",
        "cell_id": "cell_id",
        "feature": "gene",
        "feature_name": "gene",
        "gene": "gene",
        "counts": "count",
        "count": "count",
        "x_centroid": "x",
        "y_centroid": "y",
        "x_location": "x",
        "y_location": "y",
    }
    rename = {}
    for column in frame.columns:
        key = str(column).strip().lower()
        if key in aliases:
            rename[column] = aliases[key]
    return frame.rename(columns=rename)


def load_expression(path: Path | str) -> tuple[pd.DataFrame, list[str]]:
    """Load a wide cell-by-gene CSV or a long cell/gene/count CSV.

    Required metadata in wide format: cell_id, stage, x, y.
    Required columns in long format: cell_id, stage, x, y, gene, count.
    """
    path = Path(path)
    frame = _normalise_metadata_columns(pd.read_csv(path))

    if {"gene", "count"}.issubset(frame.columns):
        required = {"cell_id", "stage", "x", "y", "gene", "count"}
        missing = required.difference(frame.columns)
        if missing:
            raise ValueError(f"Long-format input is missing columns: {sorted(missing)}")
        frame["count"] = pd.to_numeric(frame["count"], errors="coerce").fillna(0)
        metadata = (
            frame[["cell_id", "stage", "x", "y"]]
            .drop_duplicates(subset=["cell_id"])
            .set_index("cell_id")
        )
        matrix = frame.pivot_table(
            index="cell_id", columns="gene", values="count", aggfunc="sum", fill_value=0
        )
        wide = metadata.join(matrix, how="inner").reset_index()
    else:
        required = {"cell_id", "stage", "x", "y"}
        missing = required.difference(frame.columns)
        if missing:
            raise ValueError(f"Wide-format input is missing columns: {sorted(missing)}")
        wide = frame.copy()

    gene_columns = [column for column in wide.columns if column not in META_COLUMNS]
    if not gene_columns:
        raise ValueError("No gene-expression columns were found.")

    for column in gene_columns:
        wide[column] = pd.to_numeric(wide[column], errors="coerce").fillna(0)
    wide[gene_columns] = wide[gene_columns].clip(lower=0)
    wide["cell_id"] = wide["cell_id"].astype(str)
    wide["stage"] = wide["stage"].astype(str)
    wide["x"] = pd.to_numeric(wide["x"], errors="raise")
    wide["y"] = pd.to_numeric(wide["y"], errors="raise")
    return wide, sorted(gene_columns)


def aggregate_transcripts(
    transcripts_path: Path | str,
    output_path: Path | str,
    stage: str,
    cells_path: Path | str | None = None,
    min_qv: float = 20.0,
    chunksize: int = 200_000,
) -> Path:
    """Aggregate a transcript-level CSV/CSV.GZ into a long cell/gene/count table.

    This function is deliberately chunked so it can be used on large Xenium-style
    transcript exports. Coordinates are taken from a cells table when supplied;
    otherwise mean transcript coordinates are used as a lightweight fallback.
    """
    transcripts_path = Path(transcripts_path)
    output_path = Path(output_path)

    count_map: defaultdict[tuple[str, str], int] = defaultdict(int)
    coord_sum: defaultdict[str, list[float]] = defaultdict(lambda: [0.0, 0.0, 0.0])

    for chunk in pd.read_csv(transcripts_path, chunksize=chunksize):
        chunk = _normalise_metadata_columns(chunk)
        required = {"cell_id", "gene"}
        missing = required.difference(chunk.columns)
        if missing:
            raise ValueError(f"Transcript input is missing columns: {sorted(missing)}")
        if "qv" in chunk.columns:
            chunk = chunk[pd.to_numeric(chunk["qv"], errors="coerce").fillna(-1) >= min_qv]
        chunk["cell_id"] = chunk["cell_id"].astype(str)
        chunk = chunk[~chunk["cell_id"].str.upper().isin({"UNASSIGNED", "NONE", "NAN", "0"})]
        chunk["gene"] = chunk["gene"].astype(str)

        grouped = chunk.groupby(["cell_id", "gene"], observed=True).size()
        for key, value in grouped.items():
            count_map[(str(key[0]), str(key[1]))] += int(value)

        if {"x", "y"}.issubset(chunk.columns):
            coords = chunk.groupby("cell_id", observed=True)[["x", "y"]].agg(["sum", "count"])
            for cell_id, row in coords.iterrows():
                coord_sum[str(cell_id)][0] += float(row[("x", "sum")])
                coord_sum[str(cell_id)][1] += float(row[("y", "sum")])
                coord_sum[str(cell_id)][2] += float(row[("x", "count")])

    if not count_map:
        raise ValueError("No assigned transcripts remained after filtering.")

    if cells_path is not None:
        cells = _normalise_metadata_columns(pd.read_csv(cells_path))
        required = {"cell_id", "x", "y"}
        missing = required.difference(cells.columns)
        if missing:
            raise ValueError(f"Cells metadata input is missing columns: {sorted(missing)}")
        coordinates = {
            str(row.cell_id): (float(row.x), float(row.y))
            for row in cells[["cell_id", "x", "y"]].itertuples(index=False)
        }
    else:
        coordinates = {}
        for cell_id, (sx, sy, n) in coord_sum.items():
            if n > 0:
                coordinates[cell_id] = (sx / n, sy / n)

    records = []
    for (cell_id, gene), count in sorted(count_map.items()):
        x, y = coordinates.get(cell_id, (float("nan"), float("nan")))
        records.append(
            {"cell_id": cell_id, "stage": stage, "x": x, "y": y, "gene": gene, "count": count}
        )

    output_path.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(records).to_csv(output_path, index=False)
    return output_path
