# /// script
# requires-python = ">=3.12"
# dependencies = ["altair==6.4.0", "vl-convert-python==1.9.0.post1", "numpy==2.5.5", "pandas==3.1.2"]
# ///
"""Render the paper from the archive or a new run."""
import argparse
import json
import os
from pathlib import Path

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--run", type=Path, help="new timing run, optionally with its own data/ directory")
args = parser.parse_args()
for key in ("ANALYSIS_DATA", "PERF_RESULTS"):
    os.environ.pop(key, None)
if args.run:
    run = args.run.resolve()
    finished = json.loads((run / "meta.json").read_text())["seconds"]
    if set(finished) != {"sim", "formats", "threads", "memory", "sweep", "human", "settings"}:
        parser.error(f"Incomplete timing run in {run}")
    os.environ["PERF_RESULTS"] = str(run)
    if (run / "data").is_dir():
        os.environ["ANALYSIS_DATA"] = str(run / "data")
    os.environ.setdefault("PAPER_FIGS", str(run / "figures-paper"))

import check_figure6
import figure2, figure3, figure4, figure5, figure6, tables
from alt_common import save
from perf_data import AMD

tables.settings()
tables.human()
save(figure2.chart, "f2")
save(figure3.chart, "f3")
save(figure4.build(), "f4")
if not args.run:
    save(figure4.build(AMD), "f4_nonion")
save(figure5.chart, "f5")
