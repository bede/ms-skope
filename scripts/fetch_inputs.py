#!/usr/bin/env python3
"""Download the reference sequences and check their SHA-256.

  inputs/rsviruses17900.fa.gz  17,900 RefSeq virus records                 Zenodo 10.5281/zenodo.15411280
  inputs/chm13v2.fa.gz         T2T-CHM13v2.0 (GCF_009914755.1), 24 chromosomes, no chrM
                                                                           Zenodo 10.5281/zenodo.15424966
  data/zmrp21.viruses.fa       the 16 viruses of zmrp21.fa (its four bacteria dropped)
                                                                           github.com/bede/zmrp @ f10f5ae
  data/sim_targets.fa          104 records of rsviruses17900.fa.gz, picked by select_genomes.py
  data/strain_panel.fa         9 E. coli genomes (FDA-ARGOS), picked by strain_panel.py; NCBI nuccore

Usage: fetch_inputs.py [--from DIR]
"""
import argparse, gzip, hashlib, shutil, sys, time, urllib.request
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import paths

ZMRP_COMMIT = "f10f5ae556072e07f9ac48c9b073daf74291fe8e"
DOWNLOADS = {
    "rsviruses17900.fa.gz": ("https://zenodo.org/records/15411280/files/rsviruses17900.fa.gz?download=1",
                             "6ba22b3ec54fdf455d5995379f5a53c250edaeb5cff9b1c9f5a7c3ce096b5986"),
    "chm13v2.fa.gz": ("https://zenodo.org/records/15424966/files/chm13v2.fa.gz?download=1",
                      "551e9d4d861b954c14ce3ce88e9955b6af36d771cd19681830fdbe47e3559695"),
    "zmrp21.fa": (f"https://raw.githubusercontent.com/bede/zmrp/{ZMRP_COMMIT}/zmrp21.fa",
                  "375b2c10f6f4c4caef13152ca768c17a0a9dab60f095399b910df61812b0b63a"),
}
DERIVED = {
    "zmrp21.viruses.fa": "1376e47c0a8b57f499800a1cf34e63b8d69b34ee3674501c707fff2bc005f594",
    "sim_targets.fa": "a170dc5f9eee26ec9f47a84fec6519c68e76f35a9b56f90ff08b4d70900373f8",
    "strain_panel.fa": "52f958f80fc5fcbc27ee09801b68c429f3d24153916e0ad329e8484b49974573",
}
STRAINS = [("F", "NZ_CP070148.1"), ("S1", "NZ_CP069501.1"), ("S2", "NZ_CP069583.1"), ("S3", "NZ_CP069500.1"),
           ("S4", "NZ_CP070115.1"), ("S5", "NZ_CP070066.1"), ("S6", "NZ_CP069890.1"), ("S7", "NZ_CP069978.1"),
           ("S8", "NZ_CP070045.1")]
SIM_TARGETS = Path(__file__).resolve().parent / "sim_targets.names"


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        while b := f.read(1 << 24):
            h.update(b)
    return h.hexdigest()


def ok(p, want):
    return p.exists() and sha256(p) == want


def check(p, want):
    got = sha256(p)
    if got != want:
        sys.exit(f"CHECKSUM MISMATCH {p}\n  expected {want}\n  got      {got}")
    print(f"ok  {p.name}  {got[:16]}", flush=True)


def get(url, out, tries=5):
    tmp = out.with_suffix(out.suffix + ".part")
    for i in range(tries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "skope-benchmarks"})
            with urllib.request.urlopen(req, timeout=120) as r, open(tmp, "wb") as f:
                shutil.copyfileobj(r, f, 1 << 22)
            tmp.rename(out)
            return
        except Exception as e:
            print(f"download failed ({e}); retry {i + 1}/{tries}", flush=True)
            time.sleep(10 * (i + 1))
    sys.exit(f"could not download {url}")


def records(path):
    op = gzip.open if str(path).endswith(".gz") else open
    name, head, buf = None, None, []
    with op(path, "rt") as f:
        for line in f:
            if line.startswith(">"):
                if name is not None:
                    yield name, head, "".join(buf)
                head, name, buf = line, line[1:].split()[0], []
            else:
                buf.append(line.strip())
    if name is not None:
        yield name, head, "".join(buf)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--from", dest="src", type=Path, help="take files from this directory instead of downloading")
    a = ap.parse_args()
    paths.INPUTS.mkdir(parents=True, exist_ok=True)
    data = paths.ROOT / "data"
    data.mkdir(exist_ok=True)

    for name, (url, want) in DOWNLOADS.items():
        out = paths.INPUTS / name
        if ok(out, want):
            print(f"ok  {name} (present)", flush=True)
            continue
        if a.src and (a.src / name).exists():
            shutil.copyfile(a.src / name, out)
        else:
            print(f"downloading {url}", flush=True)
            get(url, out)
        check(out, want)

    # Viruses precede the first bacterium (Bpara)
    out = data / "zmrp21.viruses.fa"
    if not ok(out, DERIVED[out.name]):
        with open(paths.INPUTS / "zmrp21.fa") as f, open(out, "w") as o:
            for line in f:
                if line.startswith(">Bpara"):
                    break
                o.write(line)
        check(out, DERIVED[out.name])

    out = data / "sim_targets.fa"
    if not ok(out, DERIVED[out.name]):
        names = SIM_TARGETS.read_text().split()
        want = set(names)
        seqs = {n: s for n, _, s in records(paths.INPUTS / "rsviruses17900.fa.gz") if n in want}
        out.write_text("".join(f">{n}\n{seqs[n].upper()}\n" for n in names))
        check(out, DERIVED[out.name])

    out = data / "strain_panel.fa"
    if not ok(out, DERIVED[out.name]):
        parts = []
        for role, acc in STRAINS:
            tmp = paths.INPUTS / f"{acc}.fa"
            if not tmp.exists():
                get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore"
                    f"&id={acc}&rettype=fasta&retmode=text", tmp)
                time.sleep(0.5)  # NCBI allows 3 requests/s without a key
            seq = "".join(l.strip() for l in tmp.read_text().splitlines()[1:])
            parts.append(f">{role}\n{seq}\n")
        out.write_text("".join(parts))
        check(out, DERIVED[out.name])
        for _, acc in STRAINS:
            (paths.INPUTS / f"{acc}.fa").unlink(missing_ok=True)
    print("inputs ready", flush=True)


if __name__ == "__main__":
    main()
