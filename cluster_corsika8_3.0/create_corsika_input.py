#!/usr/bin/env python3
"""Create a CORSIKA input file for one fixed-direction shower."""

from __future__ import annotations

import argparse
from pathlib import Path


def prompt(label: str, cast):
    while True:
        try:
            return cast(input(f"{label}: ").strip())
        except ValueError:
            print(f"Please enter a valid {cast.__name__}.")


def replace_line(lines: list[str], keyword: str, replacement: str) -> None:
    for index, line in enumerate(lines):
        if line.lstrip().split(maxsplit=1)[0] == keyword:
            comment = ""
            if keyword == "PRMPAR":
                comment = "                   primary particle code"
            elif keyword == "ERANGE":
                comment = "         energy range of primary (GeV)"
            elif keyword == "THETAP":
                comment = "                range zenith angle (deg)"
            elif keyword == "PHIP":
                comment = "                  range azimuth angle (deg)"
            elif keyword == "FIXHEI":
                comment = "              height of first interaction (cm)"
            elif keyword == "DIRECT":
                comment = " directory of particle output"
            elif keyword == "TELFIL":
                comment = " telescope output file"
            lines[index] = f"{keyword:<8}{replacement}{comment}\n"
            return
    raise ValueError(f"Could not find {keyword} in the template.")


def create_input(
    template: Path,
    output: Path,
    particle_id: int,
    energy: str,
    random_seed: int,
    zenith: str,
    azimuth: str,
    injection_height: str,
    direct: str | None = None,
    telescope_file: str | None = None,
) -> None:
    lines = template.read_text().splitlines(keepends=True)
    replace_line(lines, "PRMPAR", str(particle_id))
    replace_line(lines, "ERANGE", f"{energy} {energy}")
    replace_line(lines, "THETAP", f"{zenith} {zenith}")
    replace_line(lines, "PHIP", f"{azimuth} {azimuth}")
    # CORSIKA expects two blank-separated fields after FIXHEI.
    replace_line(lines, "FIXHEI", f"{injection_height}  0")
    if direct is not None:
        replace_line(lines, "DIRECT", direct)
    if telescope_file is not None:
        replace_line(lines, "TELFIL", telescope_file)

    for offset, line_number in enumerate((0, 1, 2)):
        replace_line(lines, f"SEED", f"{random_seed + offset}  0  0")
        # Replace the first remaining SEED line on the next iteration.
        if line_number < 2:
            seed_index = next(
                index
                for index, line in enumerate(lines)
                if line.lstrip().split(maxsplit=1)[0] == "SEED"
            )
            lines[seed_index] = lines[seed_index].replace("SEED", "SEED_USED", 1)

    lines = [line.replace("SEED_USED", "SEED", 1) for line in lines]
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text("".join(lines))


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Create a fixed-direction CORSIKA input file."
    )
    parser.add_argument(
        "--template",
        type=Path,
        default=Path(__file__).with_name("example.inp"),
    )
    parser.add_argument("--output", type=Path, default=Path("corsika.inp"))
    parser.add_argument("--particle-id", type=int)
    parser.add_argument("--energy")
    parser.add_argument("--random-seed", type=int)
    parser.add_argument("--zenith")
    parser.add_argument("--azimuth")
    parser.add_argument("--injection-height")
    parser.add_argument("--direct")
    parser.add_argument("--telescope-file")
    args = parser.parse_args()

    particle_id = (
        args.particle_id if args.particle_id is not None else prompt("Particle ID", int)
    )
    energy = args.energy if args.energy is not None else prompt("Energy (GeV)", str)
    random_seed = (
        args.random_seed
        if args.random_seed is not None
        else prompt("Random seed", int)
    )
    zenith = args.zenith if args.zenith is not None else prompt(
        "Zenith angle (degrees)", str
    )
    azimuth = args.azimuth if args.azimuth is not None else prompt(
        "Azimuth angle (degrees)", str
    )
    injection_height = (
        args.injection_height
        if args.injection_height is not None
        else prompt("Injection height (cm)", str)
    )

    create_input(
        args.template,
        args.output,
        particle_id,
        energy,
        random_seed,
        zenith,
        azimuth,
        injection_height,
        args.direct,
        args.telescope_file,
    )
    print(f"Wrote {args.output}")


if __name__ == "__main__":
    main()
