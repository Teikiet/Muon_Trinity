"""Filesystem paths used by the test bench.

Overridable by environment variables so a reviewer on another machine can point
them at their own copies; the defaults are the production files this test was
built against (see ../README.md for the pinned list).
"""
import os
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent


def default_out_root():
    """Root for the large products (control-set `.npz`), never inside the repo.

    `$TBR_OUT` wins; then `$SCRATCH/tbr` as Plan.md section 5 assumes; then the
    CHPC scratch mount directly (this shell does not export `$SCRATCH`); then
    `~/tbr_scratch`.  Nothing is ever written into the git tree.
    """
    env = os.environ.get("TBR_OUT")
    if env:
        return Path(env)
    if os.environ.get("SCRATCH"):
        return Path(os.environ["SCRATCH"]) / "tbr"
    try:
        import getpass
        chpc = Path("/scratch/general/vast") / getpass.getuser()
        if chpc.is_dir():
            return chpc / "tbr"
    except Exception:      # pragma: no cover - getpass is always available
        pass
    return Path.home() / "tbr_scratch"


OUT_ROOT = default_out_root()

ATM_FILE = Path(os.environ.get(
    "TBR_ATM",
    "/uufs/chpc.utah.edu/common/home/soldin-group1/software/"
    "corsika-78010/bernlohr/atmprof6.dat"))

ABS_FILE = Path(os.environ.get(
    "TBR_ABS",
    "/uufs/chpc.utah.edu/common/home/u1520754/corsika/modules/data/"
    "CHERENKOV/atmosphere/abstable_MODTRAN_new.dat"))

CPP_DUMP = Path(os.environ.get("TBR_DUMP", "/tmp/tbr/ri_dump.txt"))

__all__ = ["REPO_ROOT", "ATM_FILE", "ABS_FILE", "CPP_DUMP", "OUT_ROOT"]
