#!/usr/bin/env python3
"""Export the smooth primary atmosphere to C8's uniform log-refractivity grid.

The primary model is the natural cubic spline of ln(n-1) over the atmosphere
file's own nodes with the corrected denominator 3, i.e. the same model used by
M4, M5 and the reference.  C8's RefractiveIndexTable is a uniform grid with
log-linear interpolation, so the spline is sampled at the requested spacing.
The default 1 m spacing refines the historical 10 m export; both are provided
so the 10 m vs 1 m convergence can be measured.
"""
import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import numpy as np

from tbr.model import spline_S_and_dS, spline_coefficients
from tbr.paths import ATM_FILE


def grid(step_km, top_km=120.0):
    """Uniform grid built with the same accumulation as AtmProfile.fine_alt_km."""
    if step_km <= 0.0:
        raise ValueError("step must be positive")
    out, a = [], 0.0
    while a <= top_km:
        out.append(a)
        a += step_km
    return np.asarray(out, float)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--step-km", type=float, default=0.001,
                        help="Uniform grid spacing in km (default 0.001 = 1 m)")
    parser.add_argument("--top-km", type=float, default=120.0)
    parser.add_argument("--atmosphere", type=Path, default=ATM_FILE)
    args = parser.parse_args()
    alt = grid(args.step_km, args.top_km)
    x, y, c = spline_coefficients(args.atmosphere)
    ln, _ = spline_S_and_dS(x, y, c, alt)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    np.savetxt(args.output, np.column_stack((alt, ln)), fmt="%.17g")
    print(f"primary step={args.step_km} km: {len(alt)} nodes, "
          f"{alt[0]:.6f}..{alt[-1]:.9f} km; source={args.atmosphere}")


if __name__ == "__main__":
    main()
