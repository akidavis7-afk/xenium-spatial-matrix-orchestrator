# Xenium BGLP QC Companion

A lightweight Python portfolio project inspired by the spatial-transcriptomics workflow in:

> Suyama K, Adachi T, et al. **Characterization of Bergmann Glia-like Progenitors in the Postnatal Mouse Cerebellum by in vivo Electroporation and Spatial Transcriptomics.** bioRxiv (version 3, 2025). The work was later published in *Glia*.

This repository demonstrates remote dry-lab engineering support for experimental neuroscience groups. It does **not** reproduce or replace the authors' R/Seurat code. Instead, it adds a small, reusable QC and reporting layer that can be adapted to future Xenium datasets.

## Why this project is tailored

The paper compared P0 and P6 mouse cerebellum using Xenium 5K, filtered cells, performed astroglial subclustering, regressed cell-cycle effects, compared BGLP clusters, and examined stemness/Bergmann-glia-associated genes. This companion focuses on repetitive engineering tasks around that workflow:

- chunked aggregation of transcript-level Xenium-style CSV/CSV.GZ exports;
- configurable cell QC;
- marker-module scoring for astroglial, proliferation, stemness, and BG-like programs;
- exploratory BGLP candidate screening;
- P0-versus-P6 differential-expression screening;
- spatial neighborhood summaries and plots;
- machine-readable summaries and a reproducibility manifest with input/config hashes;
- Docker and GitHub Actions.

## Marker modules included

- **Astroglial:** `Sox9`, `Gfap`, `Slc1a3`, `Aldh1l1`
- **Proliferation:** `Pcna`, `Mki67`, `Top2a`
- **P0/stemness-associated:** `Nes`, `Sox4`, `Sox11`, `Foxm1`
- **P6/BG-like-associated:** `Gdf10`, `Gria1`, `Tnc`, `Sept4`, `Nfia`

These are configurable in YAML and are intended for screening, not final annotation.

## Quick start without Docker

```bash
python -m pip install -r requirements.txt
python scripts/generate_demo_data.py
python run.py run \
  --input data/demo_cells_wide.csv \
  --config configs/demo.yaml \
  --output-dir results/demo
python -m pytest -q
```

On Windows Cursor Terminal, the same commands can be entered on one line at a time.

## Docker

```bash
docker build -t xenium-bglp-companion .
docker run --rm -v "${PWD}/results:/app/results" xenium-bglp-companion
```

For Windows Command Prompt, use `%cd%` instead of `${PWD}`:

```bat
docker run --rm -v "%cd%\results:/app/results" xenium-bglp-companion
```

## Input formats

### Wide cell-by-gene CSV

```text
cell_id,stage,x,y,Sox9,Gfap,Pcna,Mki67,Nes,Gdf10,...
```

### Long count CSV

```text
cell_id,stage,x,y,gene,count
```

### Transcript-level aggregation

The aggregator accepts Xenium-style transcript exports containing `cell_id`, `feature_name` (or `gene`), optional `qv`, and coordinates.

```bash
python run.py aggregate-transcripts \
  --transcripts path/to/transcripts.csv.gz \
  --cells path/to/cells.csv.gz \
  --stage P0 \
  --min-qv 20 \
  --output data/P0_counts_long.csv
```

Run the same command for P6, concatenate the long tables, and provide the combined CSV to `run.py run`.

## Configuration

- `configs/demo.yaml` works with the bundled synthetic 25-gene demonstration.
- `configs/paper_like.yaml` starts from the paper's reported `nCount > 300` and `nFeature > 300` filters. It is not suitable for the small demo panel and should be reviewed against the real export.

## Outputs

- `cells_scored.csv`
- `qc_summary.csv`
- `marker_module_summary.csv`
- `differential_expression.csv`
- `spatial_score_stemness_P0.png`
- `spatial_score_stemness_P6.png`
- `spatial_local_candidate_fraction_P0.png`
- `spatial_local_candidate_fraction_P6.png`
- `report.md`
- `summary.json`
- `run_manifest.json`

## Scientific scope and cautions

- The bundled dataset is synthetic and exists only to demonstrate software behavior.
- Candidate calls are percentile-based screening labels, not authoritative cell identities.
- Real analyses should retain animal, section, batch, sex, and segmentation metadata.
- Cells from one tissue section are not independent biological replicates.
- Existing lab code should remain the scientific source of truth unless a validated migration is agreed upon.

## Suggested repository name

`xenium-bglp-qc-companion`
