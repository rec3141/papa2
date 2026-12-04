"""Regression tests for R-parity behaviours that don't need R installed.

Golden values in this file were generated with R 4.6 / dada2 1.40 and are
frozen here; if these tests fail, byte-parity with R is broken.
"""

import ctypes as ct
import gzip
import hashlib
import os
from pathlib import Path

import numpy as np
import pytest

import papa2
from papa2 import _cdada
from papa2 import taxonomy as _tx
from papa2.utils import is_phix, match_ref, _phix_genome, _rc


# ---------------------------------------------------------------------------
# R RNG stream
# ---------------------------------------------------------------------------

def test_r_rng_matches_r_runif():
    """set.seed(100); runif(6) in R, reproduced bit-for-bit."""
    expected = [
        0.307766110869124532, 0.257672501029446721, 0.552322433330118656,
        0.056383150396868587, 0.468549283919855952, 0.483770735096186399,
    ]
    out = np.zeros(6, dtype=np.float64)
    _cdada._lib.r_rng_runif_fill.restype = None
    _cdada._lib.r_rng_runif_fill.argtypes = [
        ct.c_uint32, ct.POINTER(ct.c_double), ct.c_longlong]
    _cdada._lib.r_rng_runif_fill(
        ct.c_uint32(100), out.ctypes.data_as(ct.POINTER(ct.c_double)),
        ct.c_longlong(6))
    assert out.tolist() == expected


# ---------------------------------------------------------------------------
# PhiX / matchRef (R's C_matchRef semantics)
# ---------------------------------------------------------------------------

def test_is_phix_flags_genome_fragments():
    g = _phix_genome()
    assert len(g) == 5386
    frag = g[1000:1250]
    rc_frag = _rc(g[3000:3250])
    random_seq = ("ACGT" * 80)[:250]
    flags = is_phix([frag, rc_frag, random_seq])
    assert flags.tolist() == [True, True, False]


def test_match_ref_circular_and_nonoverlapping():
    # Kmers spanning the circular wrap point must hit.
    ref = "ACGTACGTAAGGTTCCAACCGGTTACGATCGA"  # 32 bp
    wrap = ref[-8:] + ref[:8]
    assert match_ref([wrap], ref, word_size=16)[0] >= 1
    # Non-overlapping counting: R skips word_size positions after each hit.
    q = ref[:30]
    n_over = match_ref([q], ref, word_size=16, non_overlapping=False)[0]
    n_non = match_ref([q], ref, word_size=16, non_overlapping=True)[0]
    assert n_over == 15  # every window of a perfect substring hits
    assert n_non == 1


# ---------------------------------------------------------------------------
# Filter semantics (order of operations frozen from R's fastqFilter)
# ---------------------------------------------------------------------------

def _write_fastq(path, records):
    with gzip.open(path, "wt") as f:
        for name, seq, qual in records:
            f.write(f"@{name}\n{seq}\n+\n{qual}\n")


def _read_fastq(path):
    out = []
    with gzip.open(path, "rt") as f:
        while True:
            h = f.readline().strip()
            if not h:
                break
            s = f.readline().strip()
            f.readline()
            q = f.readline().strip()
            out.append((h, s, q))
    return out


def test_trunclen_counts_from_original_five_prime(tmp_path):
    """R: with trimLeft=10, truncLen=40, output reads are 30 bases."""
    fin = str(tmp_path / "in.fastq.gz")
    fout = str(tmp_path / "out.fastq.gz")
    seq = "ACGT" * 15  # 60 bp
    _write_fastq(fin, [("r1", seq, "I" * 60)])
    n_in, n_out = papa2.fastq_filter(
        fin, fout, trim_left=10, trunc_len=40, trunc_q=None,
        rm_phix=False, min_len=1)
    assert (n_in, n_out) == (1, 1)
    recs = _read_fastq(fout)
    assert len(recs[0][1]) == 30
    assert recs[0][1] == seq[10:40]


def test_truncq_applies_after_trim_left(tmp_path):
    """A low-quality base inside the trimmed-off prefix must not truncate
    the read (R trims left before trimTails)."""
    fin = str(tmp_path / "in.fastq.gz")
    fout = str(tmp_path / "out.fastq.gz")
    seq = "ACGT" * 15
    qual = "#" + "I" * 59  # Q2 at position 0
    _write_fastq(fin, [("r1", seq, qual)])
    n_in, n_out = papa2.fastq_filter(
        fin, fout, trim_left=5, trunc_q=2, rm_phix=False, min_len=20)
    assert (n_in, n_out) == (1, 1)
    assert len(_read_fastq(fout)[0][1]) == 55


def test_min_q_strictly_greater_and_gated_on_truncq(tmp_path):
    """R keeps reads with min(qual) > minQ, and only applies the check
    when minQ > truncQ."""
    fin = str(tmp_path / "in.fastq.gz")
    fout = str(tmp_path / "out.fastq.gz")
    # All qualities exactly Q10 ('+' = 43 -> Q10)
    _write_fastq(fin, [("r1", "ACGT" * 15, "+" * 60)])
    # min_q=10: min == minQ is NOT strictly greater -> dropped
    _, n_out = papa2.fastq_filter(fin, fout, min_q=10, trunc_q=2,
                                  rm_phix=False, min_len=20)
    assert n_out == 0
    # min_q=9: min > minQ -> kept
    _, n_out = papa2.fastq_filter(fin, fout, min_q=9, trunc_q=2,
                                  rm_phix=False, min_len=20)
    assert n_out == 1


def test_paired_orient_swaps_reads(tmp_path):
    """R's fastqPairedFilter swaps F/R (no reverse-complement) when the
    reverse read starts with orient.fwd."""
    finF = str(tmp_path / "F.fastq.gz")
    finR = str(tmp_path / "R.fastq.gz")
    outF = str(tmp_path / "oF.fastq.gz")
    outR = str(tmp_path / "oR.fastq.gz")
    primer = "TCAGC"
    seqA = primer + "A" * 55
    seqB = "G" * 60
    # Pair 1: forward starts with primer (kept as-is).
    # Pair 2: reverse starts with primer (swapped).
    _write_fastq(finF, [("p1 1", seqA, "I" * 60), ("p2 1", seqB, "I" * 60)])
    _write_fastq(finR, [("p1 2", seqB, "I" * 60), ("p2 2", seqA, "I" * 60)])
    n_in, n_out = papa2.fastq_paired_filter(
        finF, outF, finR, outR, orient_fwd=primer, trunc_q=None,
        rm_phix=False, min_len=20)
    assert (n_in, n_out) == (2, 2)
    fw = _read_fastq(outF)
    rv = _read_fastq(outR)
    assert [r[1] for r in fw] == [seqA, seqA]
    assert [r[1] for r in rv] == [seqB, seqB]
    # Swapped pair carries the reverse file's header on the forward side
    assert fw[1][0] == "@p2 2"


def test_zero_output_removes_files(tmp_path):
    fin = str(tmp_path / "in.fastq.gz")
    fout = str(tmp_path / "out.fastq.gz")
    _write_fastq(fin, [("r1", "ACGT" * 15, "#" * 60)])  # all Q2
    _, n_out = papa2.fastq_filter(fin, fout, trunc_q=2, rm_phix=False,
                                  min_len=20)
    assert n_out == 0
    assert not os.path.exists(fout)


# ---------------------------------------------------------------------------
# Chimera defaults (R's per-method defaults)
# ---------------------------------------------------------------------------

def test_remove_bimera_denovo_method_defaults():
    seqs = ["ACGTACGTACGTACGTACGT", "TGCATGCATGCATGCATGCA"]
    seqtab = {"table": np.array([[5, 3]], dtype=np.int32), "seqs": seqs}
    # Small tables have no chimeras either way; this exercises default
    # resolution paths without error.
    for method in ("consensus", "pooled", "per-sample"):
        out = papa2.remove_bimera_denovo(seqtab, method=method)
        assert out["table"].shape[1] == 2


# ---------------------------------------------------------------------------
# Reference database builders (makeTaxonomyFasta_*, makeSpeciesFasta_Silva)
#
# md5s of R's uncompressed output on the fixtures in tests/data/refdb,
# from R 4.6.2 / dada2 1.42.0 (tests/r_reference.R section 16).
# ---------------------------------------------------------------------------

_REFDB = Path(__file__).resolve().parent / "data" / "refdb"
_SILVA138 = (str(_REFDB / "silva138.fasta.gz"), str(_REFDB / "silva138_tax.txt.gz"))
_SILVA144 = (str(_REFDB / "silva144.fasta.gz"), str(_REFDB / "silva144_tax.txt.gz"))
_RDP = (str(_REFDB / "rdp_train.fa"), str(_REFDB / "rdp_db.txt"))
_GG2 = (str(_REFDB / "gg2_seqs.fna"), str(_REFDB / "gg2_taxonomy.tsv"))


def _md5(path):
    return hashlib.md5(Path(path).read_bytes()).hexdigest()


def _headers(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as fh:
        return [ln[1:].rstrip("\n") for ln in fh if ln.startswith(">")]


def test_r_sample_int_matches_r():
    """set.seed(500); sample.int(58000, 500) in R (the SILVA eukaryote draw)."""
    vals = [i + 1 for i in _tx._r_sample_int(58000, 500, seed=500)]
    assert vals[:8] == [47515, 30645, 13481, 46634, 10771, 16588, 40490, 16608]
    text = "".join(f"{v}\n" for v in vals).encode()
    assert hashlib.md5(text).hexdigest() == "48aeeb7f4b18238048863b4aabb6d76f"
    # A bits > 16 population takes two draws per attempt (set.seed(1)).
    assert [i + 1 for i in _tx._r_sample_int(1_000_000, 3, seed=1)] == \
        [548676, 452737, 124413]


@pytest.mark.parametrize("species,md5", [
    (False, "7b51cece8e80d9e235bb2d5d8bc4726c"),
    (True, "1e6d8f857e67a615f7f2ff961476ce73"),
])
def test_make_taxonomy_fasta_silva_nr_matches_r(tmp_path, species, md5):
    out = tmp_path / "silva.fa"
    _tx.make_taxonomy_fasta_silva_nr(*_SILVA138, str(out), include_species=species,
                                     compress=False, verbose=False)
    assert _md5(out) == md5


def test_make_taxonomy_fasta_silva_nr_compressed(tmp_path):
    out = tmp_path / "silva.fa.gz"
    _tx.make_taxonomy_fasta_silva_nr(*_SILVA138, str(out), verbose=False)
    with gzip.open(out, "rb") as fh:
        assert hashlib.md5(fh.read()).hexdigest() == "7b51cece8e80d9e235bb2d5d8bc4726c"


def test_silva_nr_rank_by_level(tmp_path):
    # SILVA 138 Bacteria/Archaea lineages have exactly Domain..Genus, so
    # assigning by taxonomy-file level gives R's positional output.
    out = tmp_path / "level138.fa"
    _tx.make_taxonomy_fasta_silva_nr(*_SILVA138, str(out), rank_by="level",
                                     compress=False, verbose=False)
    assert _md5(out) == "7b51cece8e80d9e235bb2d5d8bc4726c"

    # SILVA 144 adds a kingdom rank: by position the sixth rank is a family,
    # by level it is the genus.
    pos, lvl = tmp_path / "pos144.fa", tmp_path / "level144.fa"
    _tx.make_taxonomy_fasta_silva_nr(*_SILVA144, str(pos), compress=False, verbose=False)
    _tx.make_taxonomy_fasta_silva_nr(*_SILVA144, str(lvl), rank_by="level",
                                     compress=False, verbose=False)
    pos_h, lvl_h = _headers(pos), _headers(lvl)
    assert len(pos_h) == len(lvl_h)
    assert any(h.startswith("Bacteria;Pseudomonadati;Pseudomonadota;") for h in pos_h)
    assert not any(";Pseudomonadati;" in h for h in lvl_h)
    assert "Bacteria;Pseudomonadota;Gammaproteobacteria;Enterobacterales;" \
           "Enterobacteriaceae;Escherichia-Shigella;" in lvl_h


@pytest.mark.parametrize("species,md5", [
    (False, "95b05647666b4c25e5c44a4d085c0c73"),
    (True, "d476dcd08d128ae3690e203a1066b491"),
])
def test_make_taxonomy_fasta_rdp_matches_r(tmp_path, species, md5):
    out = tmp_path / "rdp.fa"
    _tx.make_taxonomy_fasta_rdp(*_RDP, str(out), include_species=species,
                                compress=False, verbose=False)
    assert _md5(out) == md5


@pytest.mark.parametrize("species,binomials,md5", [
    (False, False, "3490082115e91ea5fcc1eb9fab352d2b"),
    (False, True, "3490082115e91ea5fcc1eb9fab352d2b"),
    (True, False, "f48d3dbf2228a3bc960a1bd3e576a505"),
    (True, True, "97f6cc5795f46a97dbeda194d599a12a"),
])
def test_make_taxonomy_fasta_gg2_matches_r(tmp_path, species, binomials, md5):
    out = tmp_path / "gg2.fa"
    _tx.make_taxonomy_fasta_gg2(*_GG2, str(out), include_species=species,
                                output_binomials=binomials, compress=False,
                                verbose=False)
    assert _md5(out) == md5


def test_make_species_fasta_silva_matches_r(tmp_path):
    out = tmp_path / "species.fa"
    _tx.make_species_fasta_silva(_SILVA138[0], str(out), compress=False, verbose=False)
    assert _md5(out) == "c2a93ef309e500a1de98bb7c740d0f3d"


def test_make_species_fasta_rdp_matches_r(tmp_path):
    out = tmp_path / "species.fa"
    _tx.make_species_fasta_rdp(str(_REFDB / "rdp_species.fa"), str(out),
                               compress=False, verbose=False)
    assert _md5(out) == "3e404d650a9b4175a122bdf43dfe6b2c"
