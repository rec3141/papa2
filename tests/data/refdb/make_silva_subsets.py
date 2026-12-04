#!/usr/bin/env python3
"""Regenerate the SILVA subsets used by the reference-builder parity tests.

Usage:
    python make_silva_subsets.py SILVA_138.2_SSURef_NR99_tax_silva.fasta.gz \
        tax_slv_ssu_138.2.txt.gz silva138 [SEED]

Writes <prefix>.fasta.gz and <prefix>_tax.txt.gz next to this script.  The
FASTA keeps every Eukaryota header needed for the 500-sequence draw plus
Bacteria/Archaea chosen to cover the builders' special cases (Incertae
Sedis, uncultured, Candidatus, brackets, sp., endosymbionts, short
lineages), with sequences cut to 40 nt.  The taxonomy subset keeps every
line whose path is a prefix of a selected lineage, so name validity is the
same as against the full file.
"""

import gzip
import random
import re
import sys
from pathlib import Path

OUT_DIR = Path(__file__).resolve().parent
SEQ_LEN = 40
N_EUK = 700
FEATURES = [
    ("Incertae Sedis", 150), ("ncultured", 150), ("Candidatus", 100),
    ("[", 50), ("(", 30), ("endosymbiont", 30), (" sp.", 100),
    ("Escherichia", 20), ("nidentified", 30),
]
N_RANDOM = 1000
N_SHORT = 100


def read_fasta(path):
    with gzip.open(path, "rt", encoding="latin-1") as fh:
        hdr, seq = None, []
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if hdr is not None:
                    yield hdr, "".join(seq)
                hdr, seq = line[1:], []
            else:
                seq.append(line)
        if hdr is not None:
            yield hdr, "".join(seq)


def main():
    fasta, ftax, prefix = sys.argv[1:4]
    rng = random.Random(int(sys.argv[4]) if len(sys.argv) > 4 else 1)
    recs = list(read_fasta(fasta))
    lineage = [re.sub(r"^\S+\s", "", h) for h, _ in recs]
    kingdom = [lin.split(";")[0] for lin in lineage]
    ba = [i for i, k in enumerate(kingdom) if k in ("Bacteria", "Archaea")]
    euk = [i for i, k in enumerate(kingdom) if k == "Eukaryota"]

    keep = set(rng.sample(euk, N_EUK)) | set(rng.sample(ba, N_RANDOM))
    for pat, n in FEATURES:
        hits = [i for i in ba if pat in recs[i][0]]
        keep |= set(rng.sample(hits, min(n, len(hits))))
    short = [i for i in ba if lineage[i].count(";") < 6]
    keep |= set(rng.sample(short, min(N_SHORT, len(short))))
    idx = sorted(keep)

    paths = set()
    for i in idx:
        flds = lineage[i].split(";")
        for k in range(1, len(flds) + 1):
            paths.add(";".join(flds[:k]) + ";")

    with gzip.open(OUT_DIR / f"{prefix}.fasta.gz", "wt", encoding="latin-1") as fh:
        for i in idx:
            fh.write(f">{recs[i][0]}\n{recs[i][1][:SEQ_LEN]}\n")
    with gzip.open(ftax, "rt", encoding="latin-1") as fin, \
            gzip.open(OUT_DIR / f"{prefix}_tax.txt.gz", "wt", encoding="latin-1") as fout:
        for line in fin:
            if line.split("\t", 1)[0] in paths:
                fout.write(line)
    print(f"{len(idx)} records ({sum(kingdom[i] == 'Eukaryota' for i in idx)} Eukaryota)")


if __name__ == "__main__":
    main()
