"""Filesystem paths used by the test bench.

Overridable by environment variables so a reviewer on another machine can point
them at their own copies; the defaults are the production files this test was
built against (see ../README.md for the pinned list).
"""
import os
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent

ATM_FILE = Path(os.environ.get(
    "TBR_ATM",
    "/uufs/chpc.utah.edu/common/home/soldin-group1/software/"
    "corsika-78010/bernlohr/atmprof6.dat"))

ABS_FILE = Path(os.environ.get(
    "TBR_ABS",
    "/uufs/chpc.utah.edu/common/home/u1520754/corsika/modules/data/"
    "CHERENKOV/atmosphere/abstable_MODTRAN_new.dat"))

CPP_DUMP = Path(os.environ.get("TBR_DUMP", "/tmp/tbr/ri_dump.txt"))

__all__ = ["REPO_ROOT", "ATM_FILE", "ABS_FILE", "CPP_DUMP"]
