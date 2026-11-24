#!/usr/bin/env python3
"""Generate CSV parameter rows for a CORSIKA Slurm array."""

from __future__ import annotations

import argparse
import csv
import secrets
from pathlib import Path

zenith = 0  # default zenith angle for output file name
def main() -> None:
    parser = argparse.ArgumentParser(
        description="Generate unique random-seed CORSIKA parameter rows."
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=Path(f"corsika_parameters_zen{zenith}.csv"),
        help="CSV file to create (default: corsika_parameters.csv)",
    )
    parser.add_argument(
        "--count",
        type=int,
        default=500,
        help="Number of parameter rows (default: 100)",
    )
    parser.add_argument("--particle-id", default="6")
    parser.add_argument("--energy", default="1.00E6")
    parser.add_argument("--zenith", default=f"{zenith}")
    parser.add_argument("--azimuth", default="270")
    parser.add_argument("--injection-height", default="119.99E5")
    args = parser.parse_args()

    if args.count < 1:
        parser.error("--count must be at least 1")
    if args.count > 1_000_000_000:
        parser.error("--count is too large")

    # Keep seeds positive and distinct while staying within a practical
    # integer range for CORSIKA input files.
    seeds = secrets.SystemRandom().sample(
        range(1, 1_000_000_000), args.count
    )

    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", newline="") as csv_file:
        writer = csv.writer(csv_file, lineterminator="\n")
        writer.writerow(
            [
                "particle_id",
                "energy",
                "random_seed",
                "zenith",
                "azimuth",
                "injection_height",
            ]
        )
        for seed in seeds:
            writer.writerow(
                [
                    args.particle_id,
                    args.energy,
                    seed,
                    args.zenith,
                    args.azimuth,
                    args.injection_height,
                ]
            )

    print(f"Wrote {args.count} parameter rows to {args.output}")


if __name__ == "__main__":
    main()
