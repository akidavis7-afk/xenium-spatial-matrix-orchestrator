from __future__ import annotations

import argparse
import json
from pathlib import Path

from .io import aggregate_transcripts
from .pipeline import run_pipeline


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Xenium-style spatial transcriptomics QC and BGLP stage-comparison companion."
    )
    subparsers = parser.add_subparsers(dest="command", required=True)

    run = subparsers.add_parser("run", help="Run QC, marker scoring, spatial summaries, and DE screening.")
    run.add_argument("--input", type=Path, required=True)
    run.add_argument("--config", type=Path, required=True)
    run.add_argument("--output-dir", type=Path, required=True)

    aggregate = subparsers.add_parser(
        "aggregate-transcripts", help="Aggregate a transcript-level CSV/CSV.GZ to a long count table."
    )
    aggregate.add_argument("--transcripts", type=Path, required=True)
    aggregate.add_argument("--output", type=Path, required=True)
    aggregate.add_argument("--stage", required=True)
    aggregate.add_argument("--cells", type=Path)
    aggregate.add_argument("--min-qv", type=float, default=20.0)
    aggregate.add_argument("--chunksize", type=int, default=200_000)
    return parser


def main() -> None:
    args = build_parser().parse_args()
    if args.command == "run":
        summary = run_pipeline(args.input, args.config, args.output_dir)
        print(json.dumps(summary, indent=2))
    elif args.command == "aggregate-transcripts":
        path = aggregate_transcripts(
            args.transcripts,
            args.output,
            stage=args.stage,
            cells_path=args.cells,
            min_qv=args.min_qv,
            chunksize=args.chunksize,
        )
        print(path)


if __name__ == "__main__":
    main()
