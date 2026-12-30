#!/usr/bin/env bash
# Simulate ONT reads from ONE reference with Badread 0.6.0 and seqkit 2.14.0. The single definition of the poster's
# read simulation protocol: every simulated read set calls this script.
#
#   badread simulate --reference REF.fa --quantity DEPTHx \
#     --length 1000,250 --identity 20,2.5 \
#     --junk_reads 0 --random_reads 0 --chimeras 0 --glitches 0,0,0 --no_adapters \
#     --seed SEED --threads THREADS \
#     | seqkit seq -m 200 \
#     | seqkit grep -s -r -v -P -p '[^ACGT]' \
#     | seqkit seq -i \
#     | crabz -p 1 -l 6 > OUT.fastq.gz      (or zstd -3 > OUT.fastq.zst)
#
#   --length 1000,250    fragment length ~ gamma(mean 1000 bp, SD 250)
#   --identity 20,2.5    per-read qscore ~ Normal(20, 2.5) on the Phred scale (median Q20, 99% identity)
#   default error and qscore models (nanopore2023); no junk, random, chimeric, glitched or adapter reads
#   seqkit seq -m 200 drops reads under 200 bp; seqkit grep ... '[^ACGT]' drops reads containing any non-ACGT base
#   seqkit seq -i keeps only the read ID (Badread's UUID) in each header, so the description (reference, strand,
#   position, length, read_identity) does not cost parsing time in the benchmarks
#
# With a fifth argument, the full Badread headers of the reads kept (same reads, same order, no leading @) are also
# written to HEADERS.gz. Badread's read_identity there is the empirical identity of each read; the qscores are
# not a reliable measure of it. The reads written to OUT are the same with or without HEADERS.gz.
#
# Compression follows each output's extension: .gz with crabz 0.10.0 (gzip format, level 6, no timestamp; one
# thread, because its multi-threaded output differs from run to run), .zst with zstd 1.5.7 (level 3). Both give the
# same bytes for the same reads, so a file's checksum identifies its reads. crabz is ~4x faster than gzip -6.
#
# IDENTITY (environment, default 20,2.5) replaces --identity; only the read-error sweep (Fig 7, errsweep_simulate.py)
# sets it, to mean,max,stdev of a beta distribution of identity (%), e.g. 97,100,0.5 for ~3% error.
#
# Otherwise only the depth, the seed and the output path vary between calls. Mixtures are made by running this once per
# reference and concatenating the outputs (concatenated gzip members and zstd frames are valid files). Seeded Badread
# output does not depend on --threads, so THREADS may be lowered (checked byte-identical).
#
# Usage: scripts/badread_sim.sh REF.fa OUT.fastq.{gz,zst} DEPTH SEED [HEADERS.{gz,zst}]
#        (BADREAD, SEQKIT, CRABZ, ZSTD, THREADS and optionally IDENTITY from the environment)
set -euo pipefail

ref=$1 out=$2 depth=$3 seed=$4 headers=${5:-}
root=$(cd "$(dirname "$0")/.." && pwd)
BADREAD=${BADREAD:-$root/tools/badread-0.6.0}
SEQKIT=${SEQKIT:-seqkit}
CRABZ=${CRABZ:-crabz}
ZSTD=${ZSTD:-zstd}
THREADS=${THREADS:-16}
IDENTITY=${IDENTITY:-20,2.5}

"$BADREAD" --version | grep -qx 'Badread v0.6.0' || { echo "need Badread v0.6.0: $BADREAD" >&2; exit 1; }
"$SEQKIT" version | grep -qx 'seqkit v2.14.0' || { echo "need seqkit v2.14.0: $SEQKIT" >&2; exit 1; }
for f in "$out" $headers; do
  case $f in
    *.gz)  "$CRABZ" --version | grep -Eqx 'crabz (cargo:0\.10\.0|git:b2eaddd-modified)' || { echo "need crabz 0.10.0: $CRABZ" >&2; exit 1; } ;;
    *.zst) "$ZSTD" --version | grep -q ' v1\.5\.7,' || { echo "need zstd 1.5.7: $ZSTD" >&2; exit 1; } ;;
    *)     echo "output must end .gz or .zst: $f" >&2; exit 1 ;;
  esac
done
compress() {  # stdin -> stdout, in the format of the file name given
  case $1 in
    *.gz)  "$CRABZ" -Q -p 1 -l 6 ;;
    *.zst) "$ZSTD" -q -3 ;;
  esac
}

tmp="$out.tmp.$$" && trap 'rm -f "$tmp" "$tmp.log" "$tmp.fifo" "$tmp.hdr"' EXIT
if [[ -n $headers ]]; then         # a FIFO, not >(...), so that bash 3.2 can wait for the header writer
  mkfifo "$tmp.fifo"
  "$SEQKIT" seq -n "$tmp.fifo" | compress "$headers" > "$tmp.hdr" & hpid=$!
fi
"$BADREAD" simulate --reference "$ref" --quantity "${depth}x" \
    --length 1000,250 --identity "$IDENTITY" \
    --junk_reads 0 --random_reads 0 --chimeras 0 --glitches 0,0,0 --no_adapters \
    --seed "$seed" --threads "$THREADS" 2> "$tmp.log" \
  | "$SEQKIT" seq -m 200 \
  | "$SEQKIT" grep -s -r -v -P -p '[^ACGT]' \
  | tee ${headers:+"$tmp.fifo"} \
  | "$SEQKIT" seq -i \
  | compress "$out" > "$tmp" || { tail -20 "$tmp.log" >&2; exit 1; }
if [[ -n $headers ]]; then
  wait "$hpid" || { echo "header writer failed" >&2; exit 1; }
  mv "$tmp.hdr" "$headers"
fi
mv "$tmp" "$out"                    # only complete outputs appear under their final name
