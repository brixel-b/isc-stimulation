"""Repository paths that work on Windows and Linux (new scripts only; frozen scripts are left as they are).

    from paths import ROOT, EX, OUT, FIG, data_dir
    df = pd.read_csv(OUT / "pr" / "intervals.csv")

Locations outside the repository come from environment variables, never from hardcoded paths:
    FLD3_RAW   raw field hydraulic-test files (in the cloud workspace: /home/claude/audit_work/raw_a1)
    ISC_HS     extracted HS stimulation archives (FBG strain, injection protocols)
"""
from pathlib import Path
import os

ROOT = Path(__file__).resolve().parent            # repository root
EX = ROOT / "dfnhm" / "examples"                   # model and analyses
OUT = EX / "out"                                   # analysis outputs
FIG = ROOT / "figures_out" / "paper"               # paper figures
FIELD_DATA = ROOT / "isc_in" / "src" / "data"      # field data in the repository


def data_dir(var: str) -> Path:
    """Folder given by environment variable `var`; a clear error if it is not set or does not exist."""
    v = os.environ.get(var)
    if not v:
        raise RuntimeError(f"Set the environment variable {var} to the folder on this machine.")
    p = Path(v).expanduser()
    if not p.is_dir():
        raise RuntimeError(f"{var} = {p} is not a folder on this machine.")
    return p


if __name__ == "__main__":
    for k in ("ROOT", "EX", "OUT", "FIG", "FIELD_DATA"):
        p = globals()[k]
        print(f"{k:10s} {p}  {'ok' if p.is_dir() else 'MISSING'}")
