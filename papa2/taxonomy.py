"""Taxonomy assignment for amplicon sequences using the RDP Naive Bayesian Classifier.

This module wraps the C ``run_taxonomy`` function from ``papa2._cdada`` to
classify amplicon sequence variants (ASVs) against a reference taxonomy
database.  It faithfully ports the logic of dada2's ``assignTaxonomy()``
R function, including UNITE fungal database support.

It also ports dada2's reference database builders, which turn SILVA, RDP
and Greengenes2 release files into the training FASTAs that
``assign_taxonomy`` and ``assign_species`` read.
"""

import logging
import math
import re
from typing import Dict, List, Optional, Sequence, Tuple, Union

import numpy as np
import pandas as pd

from .utils import _parse_fasta, _rc, get_sequences

logger = logging.getLogger(__name__)

# Sentinel used internally to mark levels with no taxonomic assignment.
_UNSPECIFIED = "_DADA2_UNSPECIFIED"


# ---------------------------------------------------------------------------
# Internal helpers
# ---------------------------------------------------------------------------

def _parse_ref_fasta(path: str) -> List[Tuple[str, str]]:
    """Read a (possibly gzipped) reference FASTA file.

    Returns a list of ``(header, sequence)`` tuples.  This is a thin wrapper
    around :func:`papa2.utils._parse_fasta` kept here for clarity and to
    provide a taxonomy-module-specific entry point.
    """
    return _parse_fasta(path)


def _is_unite(headers: List[str]) -> bool:
    """Detect whether reference headers follow the UNITE format.

    UNITE headers contain ``FU|refs`` or ``FU|reps`` as a pipe-delimited
    field, e.g.::

        >SeqID|FU|refs|...|k__Fungi;p__Basidiomycota;...
    """
    # Check first few headers for the UNITE signature.
    for hdr in headers[:20]:
        if "FU|refs" in hdr or "FU|reps" in hdr:
            return True
    return False


def _parse_taxonomy_unite(header: str) -> str:
    """Extract semicolon-delimited taxonomy from a UNITE-style header.

    UNITE headers are pipe-delimited; the taxonomy string lives in the 5th
    field (0-indexed field 4).  Additionally:
      - Rank prefixes of the form ``[kpcofg]__unidentified`` are replaced
        with ``_DADA2_UNSPECIFIED``.
      - The species-level epithet (``s__``) is handled specially: if
        ``s__unidentified`` it becomes ``_DADA2_UNSPECIFIED``, otherwise the
        ``s__`` prefix is stripped but the species epithet is kept.
    """
    fields = header.split("|")
    if len(fields) < 5:
        # Fallback: treat whole header as taxonomy.
        tax_str = header.split(None, 1)[-1] if " " in header or "\t" in header else header
    else:
        tax_str = fields[4].strip()

    # Replace [kpcofg]__unidentified with _DADA2_UNSPECIFIED
    tax_str = re.sub(r"[kpcofgs]__unidentified", _UNSPECIFIED, tax_str)

    # Strip rank prefixes like k__, p__, etc.
    tax_str = re.sub(r"[kpcofgs]__", "", tax_str)

    return tax_str


def _parse_taxonomy_standard(header: str) -> str:
    """Extract semicolon-delimited taxonomy from a standard dada2 header.

    Handles two formats:

    1. SILVA-style: entire header is the taxonomy (no sequence ID),
       may contain spaces within taxon names::

        >Kingdom;Phylum;Class;Order;Family;Genus;

    2. SeqID followed by taxonomy (separated by whitespace)::

        >SeqID Kingdom;Phylum;Class;Order;Family;Genus;Species

    SILVA-style is detected first (starts with a semicolon-delimited
    string) to avoid splitting on spaces within taxon names.
    """
    stripped = header.strip()
    # If the header starts with text followed by a semicolon before any
    # whitespace, treat the entire header as the taxonomy string.
    # This handles SILVA format where taxon names can contain spaces
    # (e.g. "Bacteria;...;SAR11 clade;Clade Ia;")
    semi_pos = stripped.find(";")
    space_pos = stripped.find(" ")
    if semi_pos > 0 and (space_pos < 0 or semi_pos < space_pos):
        return stripped
    # Otherwise: SeqID + taxonomy separated by whitespace
    parts = stripped.split(None, 1)
    if len(parts) >= 2:
        return parts[1].strip()
    return ""


# ---------------------------------------------------------------------------
# Public API
# ---------------------------------------------------------------------------

def assign_taxonomy(
    seqs,
    ref_fasta: str,
    min_boot: int = 50,
    try_rc: bool = False,
    output_bootstraps: bool = False,
    tax_levels: Sequence[str] = (
        "Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species",
    ),
    verbose: bool = False,
    seed: Optional[int] = None,
) -> Union[pd.DataFrame, Dict[str, pd.DataFrame]]:
    """Classify sequences against a reference taxonomy using the RDP
    Naive Bayesian Classifier method.

    This is a Python port of dada2's ``assignTaxonomy()`` R function.

    Args:
        seqs: Query sequences -- any type accepted by
            :func:`papa2.utils.get_sequences` (list of strings, FASTA path,
            pandas DataFrame, dict, etc.).
        ref_fasta: Path to a reference FASTA file (may be gzipped).  Headers
            must contain semicolon-delimited taxonomy.  UNITE-formatted
            databases are detected and parsed automatically.
        min_boot: Minimum bootstrap confidence (0--100) for retaining a
            taxonomic assignment at each rank.  Ranks below this threshold
            are set to ``None``.
        try_rc: If ``True``, sequences that fail to classify on the forward
            strand are re-tried on the reverse complement.
        output_bootstraps: If ``True``, return a dict with keys ``"tax"``
            (the taxonomy DataFrame) and ``"boot"`` (a DataFrame of bootstrap
            values).
        tax_levels: Column names for the taxonomic ranks in the output
            DataFrame.  Must match the number of semicolon-delimited levels
            in the reference database headers (shorter reference taxonomies
            are padded with ``None``).
        verbose: Print progress messages.
        seed: Bootstrap RNG seed.  With an integer seed the bootstrap
            values are identical to an R session that calls
            ``set.seed(seed)`` immediately before ``assignTaxonomy()``.
            ``None`` (default) uses a nondeterministic seed.

    Returns:
        A :class:`pandas.DataFrame` with query sequences as the index and
        ``tax_levels`` as columns.  If *output_bootstraps* is ``True``,
        returns a dict ``{"tax": <DataFrame>, "boot": <DataFrame>}``.
    """
    from ._cdada import run_taxonomy

    # ------------------------------------------------------------------
    # 1. Get query sequences
    # ------------------------------------------------------------------
    query_seqs = get_sequences(seqs)
    n_seqs = len(query_seqs)
    n_levels = len(tax_levels)

    if verbose:
        logger.info("assign_taxonomy: classifying %d sequences against %s",
                     n_seqs, ref_fasta)

    # ------------------------------------------------------------------
    # 2. Read and parse the reference database
    # ------------------------------------------------------------------
    ref_records = _parse_ref_fasta(ref_fasta)
    headers = [hdr for hdr, _ in ref_records]
    ref_sequences = [seq for _, seq in ref_records]

    unite = _is_unite(headers)
    if verbose:
        logger.info("assign_taxonomy: UNITE format detected: %s", unite)

    # Extract raw taxonomy strings
    if unite:
        raw_taxa = [_parse_taxonomy_unite(h) for h in headers]
    else:
        raw_taxa = [_parse_taxonomy_standard(h) for h in headers]

    # ------------------------------------------------------------------
    # 3. Split into levels, pad to n_levels
    # ------------------------------------------------------------------
    # Each tax string is "K;P;C;O;F;G;S" -- split on ';', stripping empty
    # trailing entries.
    split_taxa: List[List[str]] = []
    for ts in raw_taxa:
        parts = [p.strip() for p in ts.split(";") if p.strip()]
        # Pad with sentinel if shorter than n_levels
        while len(parts) < n_levels:
            parts.append(_UNSPECIFIED)
        # Truncate if longer
        parts = parts[:n_levels]
        split_taxa.append(parts)

    # ------------------------------------------------------------------
    # 4. Build integer maps for the C function
    # ------------------------------------------------------------------
    # A "genus" in dada2 terminology is a unique full taxonomy string
    # (all levels concatenated).  Build a mapping from each reference
    # sequence to a genus index, and a matrix mapping each genus to
    # integer-encoded level values.

    # First, collect unique level values per rank.
    level_to_int: List[Dict[str, int]] = [dict() for _ in range(n_levels)]
    for taxa in split_taxa:
        for lvl_idx, val in enumerate(taxa):
            if val not in level_to_int[lvl_idx]:
                level_to_int[lvl_idx][val] = len(level_to_int[lvl_idx])

    # Build the "genus" key as a tuple of all level values.
    genus_map: Dict[Tuple[str, ...], int] = {}
    ref_to_genus = np.empty(len(ref_sequences), dtype=np.int32)

    for ref_idx, taxa in enumerate(split_taxa):
        key = tuple(taxa)
        if key not in genus_map:
            genus_map[key] = len(genus_map)
        ref_to_genus[ref_idx] = genus_map[key]

    n_genus = len(genus_map)

    # genusmat: (n_genus, n_levels), integer-encoded level values.
    genusmat = np.zeros((n_genus, n_levels), dtype=np.int32)
    for key, gidx in genus_map.items():
        for lvl_idx, val in enumerate(key):
            genusmat[gidx, lvl_idx] = level_to_int[lvl_idx][val]

    # Reverse lookup: int -> string for each level.
    int_to_level: List[Dict[int, str]] = []
    for lvl_idx in range(n_levels):
        int_to_level.append({v: k for k, v in level_to_int[lvl_idx].items()})

    # Reverse lookup: genus index -> taxonomy tuple.
    idx_to_genus: Dict[int, Tuple[str, ...]] = {v: k for k, v in genus_map.items()}

    if verbose:
        logger.info(
            "assign_taxonomy: %d references, %d unique genera, %d levels",
            len(ref_sequences), n_genus, n_levels,
        )

    # ------------------------------------------------------------------
    # 5. Call the C classifier
    # ------------------------------------------------------------------
    result = run_taxonomy(
        query_seqs, ref_sequences,
        ref_to_genus, genusmat,
        n_genus, n_levels,
        verbose=verbose,
        seed=seed,
    )
    rval = result["rval"]    # (n_seqs,) int32, 1-indexed best genus (0=NA)
    rboot = result["rboot"]  # (n_seqs, n_levels) int32, bootstrap counts

    # ------------------------------------------------------------------
    # 5b. Optionally try reverse complement for unassigned sequences
    # ------------------------------------------------------------------
    if try_rc:
        unassigned = np.where(rval == 0)[0]
        if len(unassigned) > 0:
            rc_seqs = [_rc(query_seqs[i]) for i in unassigned]
            if verbose:
                logger.info(
                    "assign_taxonomy: trying reverse complement for %d "
                    "unassigned sequences", len(unassigned),
                )
            rc_result = run_taxonomy(
                rc_seqs, ref_sequences,
                ref_to_genus, genusmat,
                n_genus, n_levels,
                verbose=verbose,
                seed=seed,
            )
            rc_rval = rc_result["rval"]
            rc_rboot = rc_result["rboot"]
            # Fill in previously unassigned positions
            for j, orig_idx in enumerate(unassigned):
                if rc_rval[j] != 0:
                    rval[orig_idx] = rc_rval[j]
                    rboot[orig_idx, :] = rc_rboot[j, :]

    # ------------------------------------------------------------------
    # 6. Parse results into taxonomy strings, masking low-bootstrap ranks
    # ------------------------------------------------------------------
    tax_out = np.full((n_seqs, n_levels), None, dtype=object)
    boot_out = np.zeros((n_seqs, n_levels), dtype=np.int64)

    for i in range(n_seqs):
        gidx = rval[i]
        if gidx == 0:
            # No assignment
            continue
        # rval is 1-indexed; convert to 0-indexed.
        gidx_0 = gidx - 1
        taxa_tuple = idx_to_genus.get(gidx_0)
        if taxa_tuple is None:
            continue

        for lvl in range(n_levels):
            boot_out[i, lvl] = rboot[i, lvl]
            val = taxa_tuple[lvl]
            # Mask ranks below min_boot or with the unspecified sentinel.
            if val == _UNSPECIFIED:
                tax_out[i, lvl] = None
            elif rboot[i, lvl] < min_boot:
                # Once a rank is masked, all deeper ranks should also be
                # masked (dada2 behaviour).
                tax_out[i, lvl:] = None
                break
            else:
                tax_out[i, lvl] = val

    # ------------------------------------------------------------------
    # 7. Build output DataFrame(s)
    # ------------------------------------------------------------------
    tax_levels_list = list(tax_levels)

    tax_df = pd.DataFrame(tax_out, columns=tax_levels_list, index=query_seqs)
    tax_df.index.name = "sequence"

    if verbose:
        assigned_counts = [
            int((tax_df[col].notna()).sum()) for col in tax_levels_list
        ]
        for col, cnt in zip(tax_levels_list, assigned_counts):
            logger.info("assign_taxonomy: %s assigned: %d / %d",
                         col, cnt, n_seqs)

    if output_bootstraps:
        boot_df = pd.DataFrame(
            boot_out, columns=tax_levels_list, index=query_seqs,
        )
        boot_df.index.name = "sequence"
        return {"tax": tax_df, "boot": boot_df}

    return tax_df


# ---------------------------------------------------------------------------
# Reference database builders
# ---------------------------------------------------------------------------
#
# Ports of dada2's internal makeTaxonomyFasta_SilvaNR, makeTaxonomyFasta_RDP,
# makeTaxonomyFasta_GG2, makeSpeciesFasta_Silva and makeSpeciesFasta_RDP,
# which build the assign_taxonomy / assign_species training FASTAs from the
# databases' own release files.  Output is byte-identical to R's after
# decompression.
#
# The helpers below reproduce the R primitives those functions are built
# from where Python's defaults differ: strsplit() drops one trailing empty
# field and returns no fields for "", `[` past the end is NA (None here),
# and \s is the POSIX space class (Python's matches Unicode spaces too).
# Files are decoded as latin-1 so every byte of a header round-trips.

_R_SPACE = "[ \t\n\r\f\v]"
_SILVA_RANKS = ("domain", "phylum", "class", "order", "family", "genus")
_RDP_RANKS = _SILVA_RANKS
_GG2_PREFIXES = ("d__", "p__", "c__", "o__", "f__", "g__", "s__")


def _r_strsplit(x: Optional[str], pattern: str,
                fixed: bool = False) -> List[Optional[str]]:
    """R's ``strsplit(x, pattern)[[1]]`` for one string (``None`` is NA)."""
    if x is None:
        return [None]
    if x == "":
        return []
    parts = x.split(pattern) if fixed else re.split(pattern, x)
    if parts[-1] == "":
        parts.pop()
    return parts


def _nth(fields: List[Optional[str]], i: int) -> Optional[str]:
    """R's ``fields[i + 1]``: ``None`` (NA) past the end."""
    return fields[i] if i < len(fields) else None


def _r_match_genera(gen_tax: Optional[str], gen_binom: Optional[str],
                    split_glyph: str = "/") -> bool:
    """dada2's internal ``matchGenera``.

    As in R, *gen_binom* is interpolated into a regular expression rather
    than matched literally.
    """
    if gen_tax is None or gen_binom is None:
        return False
    if not gen_tax or not gen_binom:
        return False
    try:
        return (gen_tax == gen_binom
                or re.search("^" + gen_binom + "[ _" + split_glyph + "]",
                             gen_tax) is not None
                or re.search(split_glyph + gen_binom + "$",
                             gen_tax) is not None)
    except re.error as exc:
        raise ValueError(
            f"Genus {gen_binom!r} is not a valid regular expression, which "
            f"R's matchGenera also rejects: {exc}") from exc


def _r_unif_index(dn: int, unif) -> int:
    """R's ``R_unif_index`` with the default "Rejection" sample kind."""
    if dn <= 0:
        return 0
    bits = int(math.ceil(math.log2(dn)))
    mask = (1 << bits) - 1
    while True:
        v = 0
        for _ in range(0, bits + 1, 16):
            v = 65536 * v + int(math.floor(unif() * 65536))
        dv = v & mask
        if dv < dn:
            return dv


def _r_sample_int(n: int, size: int, seed: int) -> List[int]:
    """``set.seed(seed); sample.int(n, size)`` from R (0-based indices).

    Covers R's default RNG kinds (Mersenne-Twister, Inversion, Rejection)
    and sampling without replacement for ``n <= 1e7``.
    """
    from ._cdada import r_runif

    if size > n:
        raise ValueError("cannot take a sample larger than the population "
                         "when 'replace = FALSE'")
    if n > 1e7:
        raise NotImplementedError(
            "R samples populations above 1e7 with a hash-based algorithm "
            "that is not ported")
    buf = r_runif(seed, 4 * size + 16)
    pos = 0

    def unif() -> float:
        nonlocal buf, pos
        if pos == len(buf):
            # The stream is prefix-stable, so a longer refill continues it.
            buf = r_runif(seed, 2 * len(buf))
        val = float(buf[pos])
        pos += 1
        return val

    if size < 2:
        return [_r_unif_index(n, unif) for _ in range(size)]
    pool = list(range(n))
    out = []
    for _ in range(size):
        j = _r_unif_index(n, unif)
        out.append(pool[j])
        n -= 1
        pool[j] = pool[n]
    return out


def _read_text(path: str) -> str:
    """Whole (possibly gzipped) file as latin-1 text."""
    with open(path, "rb") as fh:
        gz = fh.read(2) == b"\x1f\x8b"
    if gz:
        try:
            from isal import igzip as _gz
        except ImportError:
            import gzip as _gz
        with _gz.open(path, "rb") as fh:
            data = fh.read()
    else:
        with open(path, "rb") as fh:
            data = fh.read()
    return data.decode("latin-1")


def _read_ref_records(path: str, rna: bool = False) -> Tuple[List[str], List[str]]:
    """Headers and sequences of a FASTA file, as Biostrings reads them.

    Sequences are upper-cased and letters outside the IUPAC alphabet are
    dropped, as Biostrings drops them.  With *rna* the file is read as RNA
    and converted to DNA (U to T), like ``DNAStringSet(readRNAStringSet(f))``.
    """
    invalid = re.compile("[^ACGUMRWSYKVHDBN.+-]" if rna
                         else "[^ACGTMRWSYKVHDBN.+-]")
    text = _read_text(path)
    headers: List[str] = []
    seqs: List[str] = []
    chunks = text.split("\n>")
    for i, chunk in enumerate(chunks):
        if i == 0:
            if not chunk.startswith(">"):
                continue
            chunk = chunk[1:]
        header, _, body = chunk.partition("\n")
        headers.append(header.rstrip("\r"))
        seq = body.replace("\r", "").replace("\n", "").upper()
        if invalid.search(seq):
            seq = invalid.sub("", seq)
        if rna:
            seq = seq.replace("U", "T")
        seqs.append(seq)
    return headers, seqs


def _read_table_rows(path: str, sep: str, header: bool = False) -> List[List[str]]:
    """Fields of a delimited text file (blank lines skipped).

    Quote and comment characters are not interpreted: the SILVA, RDP and
    GG2 taxonomy files contain none, and R's ``read.table`` fails on such
    lines in these formats rather than parsing them.
    """
    rows = [ln.rstrip("\r").split(sep)
            for ln in _read_text(path).split("\n") if ln.strip("\r")]
    return rows[1:] if header else rows


def _write_ref_fasta(fout: str, headers: Sequence[str], seqs: Sequence[str],
                     compress: bool, width: int = 20000) -> None:
    """Write FASTA as ``writeXStringSet(width = width)`` does."""
    parts = []
    for hdr, seq in zip(headers, seqs):
        parts.append(">" + hdr + "\n")
        for start in range(0, len(seq), width):
            parts.append(seq[start:start + width] + "\n")
    data = "".join(parts).encode("latin-1")
    if compress:
        try:
            from isal import igzip as _gz
        except ImportError:
            import gzip as _gz
        with _gz.open(fout, "wb") as fh:
            fh.write(data)
    else:
        with open(fout, "wb") as fh:
            fh.write(data)


def _print_kingdom_table(kingdoms: Sequence[Optional[str]]) -> None:
    """Rough equivalent of R's ``print(table(x, useNA = "ifany"))``."""
    counts: Dict[Optional[str], int] = {}
    for k in kingdoms:
        counts[k] = counts.get(k, 0) + 1
    keys = sorted(k for k in counts if k is not None)
    if None in counts:
        keys.append(None)
    labels = ["<NA>" if k is None else k for k in keys]
    widths = [max(len(lab), len(str(counts[k]))) for lab, k in zip(labels, keys)]
    print(" ".join(lab.rjust(w) for lab, w in zip(labels, widths)))
    print(" ".join(str(counts[k]).rjust(w) for k, w in zip(keys, widths)))


def make_taxonomy_fasta_silva_nr(
    fin: str,
    ftax: str,
    fout: str,
    include_species: bool = False,
    compress: bool = True,
    rank_by: str = "position",
    verbose: bool = True,
) -> None:
    """Build an :func:`assign_taxonomy` training FASTA from a SILVA release.

    Port of dada2's internal ``makeTaxonomyFasta_SilvaNR``, which produces
    the ``silva_nr99_v*_train_set.fa.gz`` files distributed for dada2.
    With the default ``rank_by="position"`` the output is byte-identical
    to R's after decompression.

    Rules (from the R function):

    * Bacteria and Archaea are kept, with ranks Domain, Phylum, Class,
      Order, Family, Genus (and Species with *include_species*).
    * A name is dropped when its path (``"Bacteria;Firmicutes;"``, ...) is
      not in the taxonomy file, when it is ``uncultured``, or when it is
      ``Incertae Sedis`` and every rank below it is ``Incertae Sedis`` too.
    * 500 Eukaryota are kept, labelled with the domain only, chosen as R's
      ``set.seed(500); sample(...)`` chooses them.
    * Output headers are the ranks joined with ``;``, ending in ``;``.
      Every ``"NA;"`` in that string is deleted, so a taxon whose name ends
      in ``NA`` loses those letters, as in R.

    Args:
        fin: SILVA SSU Ref NR99 FASTA, e.g.
            ``SILVA_138.2_SSURef_NR99_tax_silva.fasta.gz`` (RNA; written
            out as DNA).
        ftax: The release's taxonomy file, e.g. ``tax_slv_ssu_138.2.txt.gz``
            (tab-separated: path, taxid, level, remark, release).
        fout: Output FASTA path.
        include_species: Add a Species rank: the epithet of the header's
            organism name, kept only when its genus matches the Genus rank
            and it is not ``sp.``, an endosymbiont, uncultured or
            unidentified.
        compress: gzip the output.
        rank_by: How header fields are assigned to ranks.

            * ``"position"`` (default, R's behaviour): the first six fields
              are Domain to Genus.  Correct for SILVA 138, whose Bacteria
              and Archaea headers have exactly these ranks.  SILVA 144
              adds a kingdom rank (``Bacteria;Pseudomonadati;
              Pseudomonadota;...``), so on 144 this shifts every rank by
              one and the Genus column holds families.
            * ``"level"``: each field is assigned to the rank that the
              taxonomy file's level column gives its path, and fields at
              other levels (kingdom, superphylum, ...) are skipped, so 144
              files give Domain to Genus too.  Species is the field after
              the genus.  Not an R behaviour.
        verbose: Print the summary R prints.
    """
    if rank_by not in ("position", "level"):
        raise ValueError("rank_by must be 'position' or 'level'")

    names, seqs = _read_ref_records(fin, rna=True)
    ids = [_nth(_r_strsplit(h, _R_SPACE), 0) for h in names]
    if len(set(ids)) != len(ids):
        raise ValueError("Duplicated sequence IDs detected.")
    id_prefix = re.compile("^[A-Za-z0-9.]+" + _R_SPACE)
    taxa = [_r_strsplit(id_prefix.sub("", h, count=1), ";", fixed=True)
            for h in names]

    tax_rows = _read_table_rows(ftax, "\t")
    silva_level = {row[0]: (row[2] if len(row) > 2 else None)
                   for row in reversed(tax_rows)}

    kingdom = [_nth(t, 0) for t in taxa]
    ba = [i for i, k in enumerate(kingdom) if k in ("Bacteria", "Archaea")]

    def _clean(x):
        if x is None:
            return None
        return x.replace("Candidatus ", "").replace("[", "").replace("]", "")

    mats: List[List[Optional[str]]] = []
    for i in ba:
        flds = taxa[i]
        if rank_by == "position":
            row = [_nth(flds, k) for k in range(6)]
            path = ""
            for k in range(6):
                path += ("NA" if row[k] is None else row[k]) + ";"
                if path not in silva_level:
                    row[k] = None
            binom = _nth(flds, 6)
        else:
            row = [None] * 6
            binom = None
            path = ""
            genus_pos = None
            for k, fld in enumerate(flds):
                path += ("NA" if fld is None else fld) + ";"
                level = silva_level.get(path)
                if level in _SILVA_RANKS:
                    row[_SILVA_RANKS.index(level)] = fld
                    if level == "genus":
                        genus_pos = k
            if genus_pos is not None:
                binom = _nth(flds, genus_pos + 1)

        row = [None if v in ("Uncultured", "uncultured") else v for v in row]
        make_na = [v == "Incertae Sedis" for v in row]
        for col in range(5, 0, -1):
            make_na[col - 1] = make_na[col - 1] and make_na[col]
        row = [None if na else v for v, na in zip(row, make_na)]

        if include_species:
            genus = _clean(row[5])
            words = _r_strsplit(_clean(binom), _R_SPACE)
            b1, b2 = _nth(words, 0), _nth(words, 1)
            valid = (
                _r_match_genera(genus, b1, split_glyph="-")
                and b1 is not None and b2 is not None
                and re.search(r"sp\.", b2) is None
                and b1 != "endosymbiont" and b2 != "endosymbiont"
                and re.search("[Uu]ncultured", b1) is None
                and re.search("[Uu]ncultured", b2) is None
                and re.search("[Uu]nidentified", b1) is None
                and re.search("[Uu]nidentified", b2) is None
            )
            row.append(b2 if valid else None)
        mats.append(row)

    ncol = 7 if include_species else 6
    euk_pool = [i for i, k in enumerate(kingdom) if k == "Eukaryota"]
    n_euk = 500
    euk_keep = [euk_pool[j] for j in _r_sample_int(len(euk_pool), n_euk, 500)]
    euk_row: List[Optional[str]] = ["Eukaryota"] + [None] * (ncol - 1)

    out_idx = ba + euk_keep
    rows = mats + [euk_row] * n_euk
    headers = [
        (";".join("NA" if v is None else v for v in row) + ";").replace("NA;", "")
        for row in rows
    ]
    _write_ref_fasta(fout, headers, [seqs[i] for i in out_idx], compress)

    if verbose:
        print(f"{len(out_idx)} reference sequences were output.")
        _print_kingdom_table([row[0] for row in rows])
        if include_species:
            n_sp = sum(row[6] is not None for row in rows)
            print(f"{n_sp} entries include species names.")


def make_taxonomy_fasta_rdp(
    fin: str,
    fdb: str,
    fout: str,
    include_species: bool = False,
    compress: bool = True,
    verbose: bool = True,
) -> None:
    """Build an :func:`assign_taxonomy` training FASTA from an RDP release.

    Port of dada2's internal ``makeTaxonomyFasta_RDP``.  Output is
    byte-identical to R's after decompression.

    Headers of *fin* are tab-separated: ID, organism name, lineage with
    rank-prefixed names (``rootrank__Root; domain__Bacteria; ...``).  The
    lineage keeps only names that the taxonomy file lists at the domain,
    phylum, class, order, family or genus level; a final
    ``*_incertae_sedis`` rank is dropped and spaces become underscores.

    R fails when every lineage keeps the same number of ranks (its
    ``sapply`` then returns a matrix instead of a list); papa2 writes the
    output R writes for mixed lengths.

    Args:
        fin: RDP training FASTA.
        fdb: RDP taxonomy file, ``*``-separated: index, name, parent index,
            depth, level.
        fout: Output FASTA path.
        include_species: Append the organism name's epithet when its genus
            matches the lineage's genus.
        compress: gzip the output.
        verbose: Print the summary R prints.

    Raises:
        ValueError: if a lineage keeps more than 6 ranks.
    """
    ids, seqs = _read_ref_records(fin)
    fields = [_r_strsplit(h, "\t") for h in ids]
    rank_prefix = re.compile("[a-z]{5,8}__")
    keep = {row[1] for row in _read_table_rows(fdb, "*")
            if len(row) > 4 and row[4] in _RDP_RANKS}

    tax: List[List[str]] = []
    for flds in fields:
        lineage = _nth(flds, 2)
        if lineage is not None:
            lineage = rank_prefix.sub("", lineage).replace("; ", ";")
        tax.append([x for x in _r_strsplit(lineage, ";", fixed=True)
                    if x is not None and x in keep])
    if tax and max(len(t) for t in tax) > 6:
        raise ValueError("Taxonomy with >6 levels detected.")

    nspc = 0
    if include_species:
        for t, flds in zip(tax, fields):
            words = _r_strsplit(_nth(flds, 1), _R_SPACE)
            if _r_match_genera(_nth(t, 5), _nth(words, 0)):
                spc = _nth(words, 1)
                if spc is not None and len(t) > 0:
                    t.append(spc)
                    nspc += 1

    incertae = re.compile("[^;]*_incertae_sedis;$")
    headers = [incertae.sub("", ";".join(t) + ";").replace(" ", "_")
               for t in tax]
    if verbose:
        print(f"{len(headers)} reference sequences were output.")
        if include_species:
            print(f"{nspc} had valid species names.")
    _write_ref_fasta(fout, headers, seqs, compress)


def make_taxonomy_fasta_gg2(
    fn: str,
    txfn: str,
    fout: str,
    include_species: bool = False,
    output_binomials: bool = False,
    compress: bool = True,
    verbose: bool = True,
) -> None:
    """Build an :func:`assign_taxonomy` training FASTA from Greengenes2.

    Port of dada2's internal ``makeTaxonomyFasta_GG2``.  Output is
    byte-identical to R's after decompression.

    Each lineage is cut at its first unassigned rank (a bare ``g__``, ...)
    and, without *include_species*, after the genus.  A species is kept
    only when its binomial's genus matches the lineage's genus (with
    ``Escherichia`` read as ``Escherichia_Shigella``); otherwise it becomes
    a bare ``s__``.  As in R, a lineage whose domain is unassigned keeps
    its domain field.

    Args:
        fn: GG2 sequences FASTA (e.g. the backbone ``.fna`` exported from
            QIIME 2), headers being the feature IDs.
        txfn: GG2 taxonomy TSV with a header row; column 1 is the feature
            ID, column 2 the ``d__...; s__...`` lineage.  Output follows
            this file's order.
        fout: Output FASTA path.
        include_species: Keep the species rank.
        output_binomials: Write species as ``s__Genus_species`` instead of
            ``s__species``.
        compress: gzip the output.
        verbose: Print the summary R prints.

    Raises:
        ValueError: if an ID in *txfn* has no sequence in *fn*, or a
            lineage does not have 7 ranks.
    """
    ids, seqs = _read_ref_records(fn)
    seq_by_id: Dict[str, str] = {}
    for sid, seq in zip(ids, seqs):
        seq_by_id.setdefault(sid, seq)
    rows = _read_table_rows(txfn, "\t", header=True)
    tax_ids = [row[0] for row in rows]
    if any(t not in seq_by_id for t in tax_ids):
        raise ValueError("Mismatch between reference sequences and taxonomy file.")

    taxes = [_r_strsplit(_nth(row, 1), "; ") for row in rows]
    if any(len(tx) != 7 for tx in taxes):
        raise ValueError("Every GG2 lineage must have 7 ranks (d__ to s__).")

    n_binom = n_discord = 0
    for tx in taxes:
        genus = re.sub("^g__", "", tx[5]).replace("Escherichia", "Escherichia_Shigella")
        binom = re.sub("^s__", "", tx[6])
        if len(_r_strsplit(binom, " ")) != 2:
            continue
        n_binom += 1
        words = _r_strsplit(binom, _R_SPACE)
        if _r_match_genera(genus, _nth(words, 0), split_glyph="_"):
            if output_binomials:
                tx[6] = tx[6].replace(" ", "_")
            else:
                spc = _nth(words, 1)
                tx[6] = "s__" + ("NA" if spc is None else spc)
        else:
            tx[6] = "s__"
            n_discord += 1
    if include_species and verbose:
        print(f"{n_binom} out of {len(taxes)} sequences had a binomial species "
              f"name assigned.\n {n_discord} species assignments were removed "
              "as discordant with the genus assignment.", end="")

    headers = []
    for tx in taxes:
        depth = next((k for k in range(7) if tx[k] == _GG2_PREFIXES[k]), 7)
        if not include_species:
            depth = min(depth, 6)
        # R's tx[1:0] is tx[1], so an unassigned domain still emits d__.
        headers.append(";".join(tx[:max(depth, 1)]) + ";")
    _write_ref_fasta(fout, headers, [seq_by_id[t] for t in tax_ids], compress)
    if verbose:
        print(f"{len(headers)} reference sequences were output.")


def make_species_fasta_silva(
    fin: str,
    fout: str,
    compress: bool = True,
    verbose: bool = True,
) -> None:
    """Build an :func:`papa2.utils.assign_species` FASTA from a SILVA release.

    Port of dada2's internal ``makeSpeciesFasta_Silva``, which produces the
    ``silva_species_assignment_v*.fa.gz`` files.  Output is byte-identical
    to R's after decompression.

    Keeps Bacteria whose header has seven ``;``-separated fields, whose
    organism name's genus matches the Genus field, and whose epithet is
    not ``sp.`` or ``endosymbiont``; headers mentioning ``uncultured`` or
    ``unidentified`` are dropped.  ``Candidatus `` becomes ``Candidatus_``
    and brackets and parentheses are removed.  Output headers are
    ``ID Genus species``.

    The seven-field rule matches SILVA 138 lineages.  SILVA 144 Bacteria
    have eight fields (a kingdom rank is added), so on 144 this writes an
    empty file, as R does.

    Args:
        fin: SILVA SSU Ref NR99 FASTA (RNA; written out as DNA).
        fout: Output FASTA path.
        compress: gzip the output.
        verbose: Print the summary R prints.
    """
    names, seqs = _read_ref_records(fin, rna=True)
    uncult = re.compile("[Uu]ncultured")
    unident = re.compile("[Uu]nidentified")
    strip_chars = str.maketrans("", "", "[]()")

    def _clean(x):
        return x.replace("Candidatus ", "Candidatus_").translate(strip_chars)

    headers: List[str] = []
    out_seqs: List[str] = []
    for name, seq in zip(names, seqs):
        if "Bacteria;" not in name or uncult.search(name) or unident.search(name):
            continue
        tax = _r_strsplit(name, ";", fixed=True)
        if len(tax) != 7:
            continue
        genus, binom = _clean(tax[5]), _clean(tax[6])
        if not _r_match_genera(genus, _nth(_r_strsplit(binom, _R_SPACE), 0),
                               split_glyph="-"):
            continue
        if len(_r_strsplit(binom, _R_SPACE)) == 1:
            binom = binom + " sp."
        words = _r_strsplit(binom, _R_SPACE)
        b1, b2 = _nth(words, 0), _nth(words, 1)
        if re.search(r"sp\.$", b2) or b2 == "endosymbiont":
            continue
        headers.append(f"{_nth(_r_strsplit(name, _R_SPACE), 0)} {b1} {b2}")
        out_seqs.append(seq)

    if verbose:
        print(f"{len(headers)} sequences with genus/species binomial "
              "annotation output.")
    _write_ref_fasta(fout, headers, out_seqs, compress)


def make_species_fasta_rdp(
    fin: str,
    fout: str,
    compress: bool = True,
    verbose: bool = True,
) -> None:
    """Build an :func:`papa2.utils.assign_species` FASTA from an RDP release.

    Port of dada2's internal ``makeSpeciesFasta_RDP``.  Output is
    byte-identical to R's after decompression.

    Input headers are RDP's ``current_*_unaligned.fa`` format::

        S000494589 Bacillus subtilis (T); DSM 10; AB042061<TAB>Lineage=Root;rootrank;...;Bacillus;genus

    Headers mentioning ``uncultured``, ``unclassified``, ``unidentified``
    or ``Outgroup`` are dropped.  The organism name loses ``(T)``,
    brackets, apostrophes and ``Candidatus ``, and is kept when its genus
    matches the lineage's genus and its second word is not ``sp.``.
    Output headers are the first 10 characters of the RDP header (the
    ``S#########`` ID) and the whole organism name.

    Args:
        fin: RDP unaligned FASTA.
        fout: Output FASTA path.
        compress: gzip the output.
        verbose: Print the summary R prints.

    Raises:
        ValueError: if a kept header is shorter than 10 characters or has
            no lineage, which R also rejects.
    """
    ids, seqs = _read_ref_records(fin)
    drop = re.compile("[Uu]ncultured|[Uu]nclassified|Outgroup|[Uu]nidentified")
    id_prefix = re.compile("^S[0123456789]{9} ")

    headers: List[str] = []
    out_seqs: List[str] = []
    for sid, seq in zip(ids, seqs):
        if drop.search(sid):
            continue
        bar = _r_strsplit(sid, ";", fixed=True)
        if len(bar) < 2:
            raise ValueError(f"No lineage in RDP header {sid!r}.")
        binom = _nth(_r_strsplit(_nth(bar, 0), "\t"), 0)
        if binom is not None:
            binom = binom.replace(" (T)", "").replace("[", "").replace("]", "")
            binom = id_prefix.sub("", binom, count=1)
            binom = binom.replace("'", "").replace("Candidatus ", "")
        genus = bar[-2].replace("Candidatus ", "")
        if not _r_match_genera(genus, _nth(_r_strsplit(binom, _R_SPACE), 0)):
            continue
        if len(_r_strsplit(binom, _R_SPACE)) == 1:
            binom = binom + " sp."
        epithet = _nth(_r_strsplit(binom, _R_SPACE), 1)
        if epithet is not None and re.search(r"sp\.", epithet):
            continue
        if len(sid) < 10:
            raise ValueError(f"RDP header {sid!r} is shorter than its 10-character ID.")
        headers.append(f"{sid[:10]} {binom}")
        out_seqs.append(seq)

    if verbose:
        print(f"{len(headers)} sequences with genus/species binomial "
              "annotation output.")
    _write_ref_fasta(fout, headers, out_seqs, compress)
