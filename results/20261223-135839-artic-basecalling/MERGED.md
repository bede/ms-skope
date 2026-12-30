# 20261223-135839-artic-basecalling: merged run

Rows of every tool this run measured are this run's; rows of the other tools come from superseded-20261223-103535-artic-basecalling-rssfloor, the
earlier run on the same machine and the same read sets. formats.tsv is Skope only. This run's own tables
are kept in unmerged/.

| Table | This run | Earlier run |
|---|---|---|
| threads.tsv | skope 36, sylph 12 | sourmash 4 |
| sweep.tsv | skope 15, sylph 5 | sourmash 5 |
| memory.tsv | skope 9, sylph 3, sylph_ms 3 | sourmash 3 |
| human.tsv | skope 6, sylph 2 | sourmash 2 |
| settings.tsv | skope 3, sylph 15 | none |

Caveat for the earlier run's rows: it measured peak memory on Linux with ru_maxrss, which includes the
Python parent's memory (about 72 MB, 727 MB in the memory step). Its wall and CPU times are valid, and so
is any peak memory well above those floors.
