#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
case ${1:-all} in
  figures) shift; exec uv run scripts/figures.py "$@" ;;
  all|timings) ;;
  *) echo "Usage: $0 [all|timings|figures [--run DIR]]" >&2; exit 2 ;;
esac

scripts/setup.sh
export PATH="$PWD/env/bin:$PATH"
python -I scripts/fetch_inputs.py
python -I scripts/simulate_bench_reads.py
run="$PWD/results/$(date +%Y%m%d-%H%M%S)-$(hostname -s)"
python -I scripts/bench_full.py --out "$run"

if [[ ${1:-all} == all ]]; then
  export ANALYSIS_DATA="$run/data"
  mkdir "$ANALYSIS_DATA"
  python scripts/simulate.py
  python -I scripts/read_kmer_recovery.py
  python -I scripts/errsweep_simulate.py
  python -I scripts/figure6_measure.py
  uv run scripts/measure_panel.py
fi
uv run scripts/figures.py --run "$run"
