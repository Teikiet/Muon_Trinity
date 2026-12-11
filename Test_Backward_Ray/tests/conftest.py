"""Shared fixtures.

Paths live in tbr/paths.py and are overridable by environment variables
(TBR_ATM, TBR_ABS, TBR_DUMP).
"""
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from tbr.paths import ABS_FILE, ATM_FILE, CPP_DUMP, REPO_ROOT  # noqa: E402


@pytest.fixture(scope="session")
def atm():
    from tbr.atmosphere import AtmProfile
    return AtmProfile.from_file(ATM_FILE)


@pytest.fixture(scope="session")
def ri_table(atm):
    from tbr.atmosphere import RefractiveIndexTable
    return RefractiveIndexTable(atm)


@pytest.fixture(scope="session")
def extinction():
    from tbr.atmosphere import Extinction
    return Extinction.from_file(ABS_FILE)

