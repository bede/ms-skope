"""Shared paths and FASTA reader."""
from pathlib import Path

import paths
from paths import ROOT, SKOPE_COMMIT

DATA, WORK = paths.DATA, ROOT / "work"
BENCH, CONDA = paths.INPUTS, paths.CONDA_BIN
SKOPE, BADREAD, BADREAD_SIM, SEQKIT214 = map(str, (paths.SKOPE, paths.BADREAD, paths.BADREAD_SIM, paths.SEQKIT))
SYLPH, MASH, MINIMAP2, SAMTOOLS, SOURMASH = (str(CONDA / t) for t in
                                             ("sylph", "mash", "minimap2", "samtools", "sourmash"))

def read_fasta(path):
    import gzip
    op = gzip.open if str(path).endswith(".gz") else open
    name, buf = None, []
    with op(path, "rt") as f:
        for line in f:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(buf).upper()
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
    if name is not None:
        yield name, "".join(buf).upper()
