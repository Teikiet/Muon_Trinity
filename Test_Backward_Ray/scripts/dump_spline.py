"""Dump the 50-node spline coefficients for the standalone C++ reference.

  python3 scripts/dump_spline.py [out_file]      # default ref/spline50.txt

`ref/dp5_ref.cpp` can only read a *uniform* grid from the CHER_DUMP_TABLE dump
(that is what `cc::RefractiveIndexTable` requires), so it cannot evaluate the
50-node atmosphere spline from the production table.  It therefore reads this
file instead: `alt_km  ln(n-1)  c_j` for the 50 file nodes, printed with `%.17g`
so the round trip through the text file is bit-exact.  The C++ then evaluates

    S(x)  = A y1 + B y2 + ((A^3-A) c1 + (B^3-B) c2) h^2/3
    S'(x) = (y2-y1)/h + h/3 * (-(3A^2-1) c1 + (3B^2-1) c2)

identically to `tbr.model.AtmosphereModel`, which is what makes the M2b
comparison *one model, two integrators* rather than two models compared to each
other.

The file is committed (2 kB) so the reference is reproducible without Python;
`scripts/m2_compare.py` rewrites it from the same helper, so it cannot go stale.
"""
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from tbr.model import PRODUCTION_DENOMINATOR, SPLINE_DENOMINATOR, spline_coefficients  # noqa: E402
from tbr.paths import ATM_FILE  # noqa: E402


def write_spline_file(path, atm_file=ATM_FILE):
    """Write `alt_km lnN c` for the file's nodes; returns the path."""
    alt, ln_n, c = spline_coefficients(atm_file)
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    lines = [
        "# spine of the primary model: natural cubic spline of ln(n-1) over the",
        "# atmosphere file's own nodes - the coefficients the C++ tridiagonal",
        "# solve produces (atmosphere.natural_cubic_spline_second_derivatives).",
        f"# source {atm_file}",
        f"# nodes {alt.size}",
        f"# denominator {SPLINE_DENOMINATOR:.1f}   (primary; production uses "
        f"{PRODUCTION_DENOMINATOR:.1f} with the same coefficients)",
        "# alt_km  ln_n_minus_1  c_j",
    ]
    for a, y, cj in zip(alt, ln_n, c):
        lines.append(f"{a:.17g} {y:.17g} {cj:.17g}")
    path.write_text("\n".join(lines) + "\n")
    return path


def main(argv):
    out = Path(argv[1]) if len(argv) > 1 else ROOT / "ref" / "spline50.txt"
    write_spline_file(out)
    n = sum(1 for ln in out.read_text().splitlines() if not ln.startswith("#"))
    print(f"wrote {out} ({n} nodes)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
