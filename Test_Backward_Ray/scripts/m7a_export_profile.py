#!/usr/bin/env python3
"""Export C8's uniform log-refractivity grid from a bench atmosphere."""
import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import numpy as np
from tbr.atmosphere import AtmProfile
from tbr.model import spline_S_and_dS, spline_coefficients
from tbr.paths import ATM_FILE

p = argparse.ArgumentParser(description=__doc__)
p.add_argument('model', choices=['primary', 'production'])
p.add_argument('output', type=Path)
p.add_argument('--atmosphere', type=Path, default=ATM_FILE)
a = p.parse_args()
profile = AtmProfile.from_file(a.atmosphere)
if a.model == 'production':
    alt, ln = profile.fine_alt_km, profile.fine_ln_n
else:
    alt = profile.fine_alt_km
    x, y, c = spline_coefficients(a.atmosphere)
    ln, _ = spline_S_and_dS(x, y, c, alt)
np.savetxt(a.output, np.column_stack((alt, ln)), fmt='%.17g')
print(f'{a.model}: {len(alt)} nodes, {alt[0]:.6f}..{alt[-1]:.6f} km; source={a.atmosphere}')
