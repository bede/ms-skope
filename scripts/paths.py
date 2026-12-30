#!/usr/bin/env python3
"""Paths and pinned tools. Those set with _env can be overridden by environment variables.

`python3 paths.py` prints shell assignments for setup.sh.
"""
import os
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent


def _env(name, default):
    return Path(os.environ.get(name, default))


# From fetch_inputs.py
INPUTS = _env("INPUTS", ROOT / "inputs")
REFSEQ = _env("REFSEQ", INPUTS / "rsviruses17900.fa.gz")
CHM13 = _env("CHM13", INPUTS / "chm13v2.fa.gz")
PANEL = ROOT / "data" / "zmrp21.viruses.fa"
SIM_TARGETS = ROOT / "data" / "sim_targets.fa"
STRAINS = ROOT / "data" / "strain_panel.fa"

# From envs/bench.yml
CONDA_BIN = _env("CONDA_BIN", ROOT / "env" / "bin")
SEQKIT = _env("SEQKIT", CONDA_BIN / "seqkit")
CRABZ = _env("CRABZ", CONDA_BIN / "crabz")
ZSTD = _env("ZSTD", CONDA_BIN / "zstd")
DEACON = _env("DEACON", CONDA_BIN / "deacon")
DWGSIM = _env("DWGSIM", CONDA_BIN / "dwgsim")

# Built by setup.sh
RUST_TOOLCHAIN = "1.100.1"
SKOPE_COMMIT = "dfcd8d546c24aaeaccd54e7be67cb640f728b7d9"     # 0.6.0 + per-batch --limit check
BADREAD_COMMIT = "4798eee8f580b7701e0d6b574d73130bc19aeabe"   # v0.6.0
SKOPE = _env("SKOPE", ROOT / "tools" / "skope-dfcd8d5")
BADREAD = _env("BADREAD", ROOT / "tools" / "badread-0.6.0")
BADREAD_SIM = ROOT / "scripts" / "badread_sim.sh"

HDB = INPUTS
DATA = _env("ANALYSIS_DATA", ROOT / "data")


def sim_env(threads):
    """Environment for badread_sim.sh."""
    return os.environ | {"BADREAD": str(BADREAD), "SEQKIT": str(SEQKIT), "CRABZ": str(CRABZ), "ZSTD": str(ZSTD),
                         "THREADS": str(threads)}


def sylph_cache(d):
    """Delete Sylph databases cached in d by another Sylph version."""
    import subprocess
    d = Path(d)
    d.mkdir(parents=True, exist_ok=True)
    version = subprocess.run([str(CONDA_BIN / "sylph"), "--version"], capture_output=True, text=True,
                             check=True).stdout.strip()
    stamp = d / ".sylph_version"
    if stamp.exists() and stamp.read_text().strip() == version:
        return
    for f in d.glob("*.syldb"):
        f.unlink()
    stamp.write_text(version + "\n")


if __name__ == "__main__":
    for k in ("ROOT", "INPUTS", "REFSEQ", "CHM13", "PANEL", "SIM_TARGETS", "STRAINS", "CONDA_BIN", "SEQKIT", "CRABZ",
              "ZSTD", "DEACON", "DWGSIM", "RUST_TOOLCHAIN", "SKOPE_COMMIT", "BADREAD_COMMIT", "SKOPE", "BADREAD", "BADREAD_SIM"):
        print(f"{k}='{globals()[k]}'")
