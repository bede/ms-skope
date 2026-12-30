# Notes on this run

Skope: commit 23d37b6, source-identical to the 0.6.0 tag (the tag adds a dependency bump only), reported as 0.6.0.
Skope and sourmash rows are from the run itself (env.json, 2026-12-23 01:29).

Sylph and sylph-min-spacing rows are Sylph 1.1.0, rerun into this run with `bench_full.py --tools sylph,sylph_ms`
(env-20261223-153850.json: sweep, memory, human, settings; env-20261223-155141.json: threads, 1-18 threads).
env.json's "sylph" entry names 1.1.0 accordingly. superseded/ keeps the rows they replaced: sylph090/ (Sylph 0.9.0)
and threads.sylph110-1-P.tsv (Sylph 1.1.0 at 1 and 18 threads only, before the full thread range).
