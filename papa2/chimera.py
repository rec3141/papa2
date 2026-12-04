"""High-level chimera detection functions matching R's dada2 interface."""

import numpy as np
from ._cdada import is_bimera as _c_is_bimera
from ._cdada import is_bimera_denovo_batch, table_bimera


def _dada_alignment_opts():
    from .dada import get_dada_opt
    return dict(match=get_dada_opt("MATCH"), mismatch=get_dada_opt("MISMATCH"),
                gap_p=get_dada_opt("GAP_PENALTY"))


def is_bimera(sq, parents, allow_one_off=False, min_one_off_parent_distance=4,
              max_shift=16):
    """Whether *sq* is a two-parent chimera (bimera) of any pair of *parents*.

    Port of R's ``isBimera``.  Alignments use the ``MATCH``, ``MISMATCH``
    and ``GAP_PENALTY`` dada options, as in R.

    Args:
        sq: Query sequence.
        parents: Candidate parent sequences.
        allow_one_off: Also flag sequences one mismatch away from an exact
            bimera.
        min_one_off_parent_distance: With *allow_one_off*, parents must be
            at least this many mismatches apart to call a one-off bimera.
        max_shift: Maximum shift allowed when aligning to the parents.

    Returns:
        bool.
    """
    return _c_is_bimera(sq, list(parents), allow_one_off=allow_one_off,
                        min_one_off_par_dist=min_one_off_parent_distance,
                        max_shift=max_shift, **_dada_alignment_opts())


def _uniques_for_bimera(unqs):
    """R's ``getUniques`` and ``getSequences`` for isBimeraDenovo inputs.

    Returns ``(seqs, abunds, seqs_input)``: unique sequences and integer
    abundances (duplicates summed and sorted by name, like R's ``tapply``)
    and the input's sequences in input order.
    """
    import pandas as pd

    if isinstance(unqs, dict) and "table" in unqs and "seqs" in unqs:
        mat = np.asarray(unqs["table"])
        mat = mat.reshape(1, -1) if mat.ndim == 1 else mat
        seqs, abunds = list(unqs["seqs"]), mat.sum(axis=0)
    elif isinstance(unqs, dict) and "seqs" in unqs and "abundances" in unqs:
        seqs, abunds = list(unqs["seqs"]), np.asarray(unqs["abundances"])
    elif isinstance(unqs, dict) and "denoised" in unqs:
        seqs, abunds = list(unqs["denoised"].keys()), list(unqs["denoised"].values())
    elif isinstance(unqs, dict):
        seqs, abunds = list(unqs.keys()), list(unqs.values())
    elif isinstance(unqs, pd.Series):
        seqs, abunds = [str(k) for k in unqs.index], unqs.values
    elif isinstance(unqs, pd.DataFrame):
        if "sequence" in unqs.columns and "abundance" in unqs.columns:
            seqs, abunds = unqs["sequence"].astype(str).tolist(), unqs["abundance"].values
        else:
            seqs, abunds = [str(c) for c in unqs.columns], unqs.values.sum(axis=0)
    else:
        raise TypeError(
            "Unrecognized format: requires a {seq: abundance} dict or Series, "
            "a derep or dada result, a sequence table, or a DataFrame with "
            "'sequence' and 'abundance' columns.")
    abunds = np.asarray(abunds, dtype=np.int64)
    seqs_input = list(seqs)
    if len(set(seqs)) != len(seqs):
        print("Duplicate sequences detected.")
        merged = {}
        for sq, ab in zip(seqs, abunds):
            merged[sq] = merged.get(sq, 0) + int(ab)
        seqs = sorted(merged)
        abunds = np.array([merged[sq] for sq in seqs], dtype=np.int64)
    return seqs, abunds, seqs_input


def _is_bimera_denovo_row(seqtab_row, seqs, allow_one_off=False,
                          min_one_off_par_dist=4, min_fold=2, min_abund=8,
                          match=5, mismatch=-4, gap_p=-8, max_shift=16):
    """isBimeraDenovo over one abundance vector (numpy bool array).

    Parents of each sequence are those with abundance strictly greater
    than ``min_fold`` times its abundance and strictly greater than
    ``min_abund``, in input order; fewer than two parents means not
    chimeric.  The scan runs OpenMP-parallel in C.
    """
    row = np.asarray(seqtab_row, dtype=np.int32)
    if len(seqs) == 0:
        return np.array([], dtype=bool)
    return is_bimera_denovo_batch(
        list(seqs), row, min_fold=min_fold, min_abund=min_abund,
        allow_one_off=allow_one_off,
        min_one_off_par_dist=min_one_off_par_dist,
        match=match, mismatch=mismatch, gap_p=gap_p, max_shift=max_shift)


def is_bimera_denovo(unqs, min_fold_parent_over_abundance=2,
                     min_parent_abundance=8, allow_one_off=False,
                     min_one_off_parent_distance=4, max_shift=16,
                     multithread=False, verbose=False, **legacy):
    """Flag bimeras among sequences, using more abundant sequences as parents.

    Port of R's ``isBimeraDenovo``.  Each sequence is tested with
    :func:`is_bimera` against the sequences more than
    *min_fold_parent_over_abundance* times as abundant and more abundant
    than *min_parent_abundance*.

    Args:
        unqs: A ``{sequence: abundance}`` dict or :class:`pandas.Series`
            (R's named integer vector), a :func:`papa2.derep_fastq` or
            :func:`papa2.dada` result, a sequence table (``{"table",
            "seqs"}`` dict or DataFrame with sequences as columns; columns
            are summed), or a DataFrame with ``sequence`` and ``abundance``
            columns.
        min_fold_parent_over_abundance: Parents must be more than this
            many times as abundant as the sequence.
        min_parent_abundance: Parents must be more abundant than this.
        allow_one_off: Also flag sequences one mismatch from a bimera.
        min_one_off_parent_distance: Minimum mismatches between parents for
            a one-off bimera.
        max_shift: Maximum shift allowed when aligning to the parents.
        multithread: Accepted for R compatibility; the scan always runs on
            papa2's OpenMP threads (see :func:`papa2.set_num_threads`).
        verbose: Print the number of bimeras identified.

    Returns:
        :class:`pandas.Series` of bool indexed by the input's sequences, in
        input order (R's named logical vector).

    The earlier papa2 form ``is_bimera_denovo(seqtab_row, seqs, ...)``,
    taking an abundance vector and its sequences and returning a numpy bool
    array, still works with its keywords ``min_fold``, ``min_abund``,
    ``min_one_off_par_dist``, ``allow_one_off``, ``match``, ``mismatch``,
    ``gap_p`` and ``max_shift``.
    """
    import pandas as pd

    second = min_fold_parent_over_abundance
    if not isinstance(second, (int, float, np.integer, np.floating)) or \
            isinstance(second, bool):
        kw = dict(allow_one_off=allow_one_off, max_shift=max_shift)
        kw.update(legacy)
        return _is_bimera_denovo_row(unqs, list(second), **kw)
    if legacy:
        raise TypeError("unexpected keyword arguments: " + ", ".join(legacy))

    seqs, abunds, seqs_input = _uniques_for_bimera(unqs)
    flags = _is_bimera_denovo_row(
        abunds, seqs, allow_one_off=allow_one_off,
        min_one_off_par_dist=min_one_off_parent_distance,
        min_fold=min_fold_parent_over_abundance,
        min_abund=min_parent_abundance, max_shift=max_shift,
        **_dada_alignment_opts())
    bims = {sq for sq, f in zip(seqs, flags) if f}
    out = pd.Series([sq in bims for sq in seqs_input], index=seqs_input,
                    dtype=bool)
    if verbose:
        print(f"Identified {int(out.sum())} bimeras out of {len(out)} "
              "input sequences.")
    return out


def _seqtab_matrix(seqtab):
    """``(matrix, seqs)`` of a sequence table (dict or DataFrame)."""
    import pandas as pd

    if isinstance(seqtab, dict) and "table" in seqtab and "seqs" in seqtab:
        mat, seqs = np.asarray(seqtab["table"]), list(seqtab["seqs"])
    elif isinstance(seqtab, pd.DataFrame):
        mat, seqs = seqtab.values, [str(c) for c in seqtab.columns]
    else:
        raise TypeError("Input must be a valid sequence table.")
    mat = mat.reshape(1, -1) if mat.ndim == 1 else mat
    if mat.shape[1] != len(seqs) or not np.issubdtype(mat.dtype, np.integer):
        raise ValueError("Input must be a valid sequence table.")
    return mat, seqs


def _table_consensus_flags(mat, seqs, min_sample_fraction, ignore_n_negatives,
                           min_fold, min_abund, allow_one_off,
                           min_one_off_par_dist, max_shift, match, mismatch,
                           gap_p):
    """isBimeraDenovoTable's per-sequence flags (numpy bool array)."""
    res = table_bimera(
        np.asfortranarray(mat, dtype=np.int32), seqs, min_fold=min_fold,
        min_abund=min_abund, allow_one_off=allow_one_off,
        min_one_off_par_dist=min_one_off_par_dist, match=match,
        mismatch=mismatch, gap_p=gap_p, max_shift=max_shift)
    nflag, nsam = res["nflag"], res["nsam"]
    return ((nflag >= nsam) | ((nflag > 0) & (
        nflag >= (nsam - ignore_n_negatives) * min_sample_fraction))).astype(bool)


def is_bimera_denovo_table(seqtab, min_sample_fraction=0.9,
                           ignore_n_negatives=1,
                           min_fold_parent_over_abundance=1.5,
                           min_parent_abundance=2, allow_one_off=False,
                           min_one_off_parent_distance=4, max_shift=16,
                           multithread=False, verbose=False):
    """Flag bimeras in a sequence table by consensus across samples.

    Port of R's ``isBimeraDenovoTable``, the test behind
    ``remove_bimera_denovo(method="consensus")``.  Each sequence is tested
    in every sample where it is present, with that sample's more abundant
    sequences as parents.  It is a bimera if it is flagged in every sample
    where it is present, or flagged in at least one and in at least
    ``(n_present - ignore_n_negatives) * min_sample_fraction`` samples.  A
    sequence present in no sample is flagged, as in R.

    Args:
        seqtab: Sequence table: a ``{"table", "seqs"}`` dict (samples x
            sequences integer matrix) or a DataFrame with sequences as
            columns.
        min_sample_fraction: Fraction of samples that must flag it.
        ignore_n_negatives: Non-flagging samples ignored in that fraction.
        min_fold_parent_over_abundance: Parents must be more than this
            many times as abundant in the sample.
        min_parent_abundance: Parents must be more abundant than this.
        allow_one_off: Also flag sequences one mismatch from a bimera.
        min_one_off_parent_distance: Minimum mismatches between parents for
            a one-off bimera.
        max_shift: Maximum shift allowed when aligning to the parents.
        multithread: Accepted for R compatibility; the scan always runs on
            papa2's OpenMP threads (see :func:`papa2.set_num_threads`).
        verbose: Print the number of bimeras identified.

    Returns:
        :class:`pandas.Series` of bool indexed by the table's sequences.
    """
    import pandas as pd

    mat, seqs = _seqtab_matrix(seqtab)
    if len(set(seqs)) != len(seqs):
        raise ValueError("Duplicate sequences detected in input.")
    flags = _table_consensus_flags(
        mat, seqs, min_sample_fraction, ignore_n_negatives,
        min_fold_parent_over_abundance, min_parent_abundance, allow_one_off,
        min_one_off_parent_distance, max_shift, **_dada_alignment_opts())
    out = pd.Series(flags, index=seqs, dtype=bool)
    if verbose:
        print(f"Identified {int(out.sum())} bimeras out of {len(out)} "
              "input sequences.")
    return out


def remove_bimera_denovo(seqtab, method="consensus", min_fold=None,
                         min_abund=None, allow_one_off=False,
                         min_one_off_par_dist=4, min_sample_fraction=0.9,
                         ignore_n_negatives=1,
                         match=5, mismatch=-4, gap_p=-8, max_shift=16,
                         verbose=False):
    """Remove bimeric sequences from a sequence table.

    Mirrors R's removeBimeraDenovo.

    Args:
        seqtab: dict with keys:
            "table": numpy int32 array (samples x ASVs), column-major preferred.
            "seqs": list of ASV sequences (str, ACGT), length = ncol.
        method: "consensus" (default), "pooled", or "per-sample".
            - "consensus": flag per-sample, then remove ASVs flagged in
              enough samples (controlled by min_sample_fraction and
              ignore_n_negatives).
            - "pooled": sum across samples, treat as single sample.
            - "per-sample": zero only the sample/ASV cells flagged as
              chimeric, then drop all-zero ASV columns.
        min_fold: parent fold-abundance threshold.  Default matches R's
            per-method defaults: 1.5 for "consensus", 2 for "pooled" and
            "per-sample".
        min_abund: parent minimum absolute abundance.  Default matches R's
            per-method defaults: 2 for "consensus", 8 for "pooled" and
            "per-sample".
        allow_one_off: allow one mismatch in chimera model.
        min_one_off_par_dist: min hamming distance for one-off parents.
        min_sample_fraction: fraction of present samples that must flag
            chimeric for consensus removal (default 0.9).
        ignore_n_negatives: ignore this many non-flagging samples
            (default 1).  See :func:`is_bimera_denovo_table` for the
            consensus rule; as in R, an ASV absent from every sample is
            removed.
        match, mismatch, gap_p, max_shift: NW alignment parameters.
        verbose: print progress information.

    Returns:
        dict with:
            "table": numpy int32 array with chimeric columns removed.
            "seqs": list of non-chimeric ASV sequences.
            "is_chimera": numpy bool array (ncol,) for "pooled"/"consensus",
              or numpy bool array (nrow, ncol) for "per-sample".
    """
    if isinstance(seqtab, dict):
        mat = seqtab["table"]
        seqs = list(seqtab["seqs"])
    else:
        raise TypeError("seqtab must be a dict with 'table' and 'seqs' keys")

    # R's removeBimeraDenovo delegates to isBimeraDenovoTable ("consensus")
    # or isBimeraDenovo ("pooled"/"per-sample"), whose defaults differ.
    if min_fold is None:
        min_fold = 1.5 if method == "consensus" else 2
    if min_abund is None:
        min_abund = 2 if method == "consensus" else 8

    mat = np.asarray(mat, dtype=np.int32)
    if mat.ndim == 1:
        mat = mat.reshape(1, -1)
    nrow, ncol = mat.shape

    if ncol != len(seqs):
        raise ValueError("Number of sequences ({}) must match number of "
                         "columns ({})".format(len(seqs), ncol))

    if method == "pooled":
        # Sum across samples, treat as single-sample
        pooled = mat.sum(axis=0).reshape(1, -1).astype(np.int32)
        flags = _is_bimera_denovo_row(
            pooled[0], seqs,
            allow_one_off=allow_one_off,
            min_one_off_par_dist=min_one_off_par_dist,
            min_fold=min_fold, min_abund=min_abund,
            match=match, mismatch=mismatch, gap_p=gap_p, max_shift=max_shift
        )
        is_chimera = flags
    elif method == "consensus":
        is_chimera = _table_consensus_flags(
            mat, seqs, min_sample_fraction, ignore_n_negatives, min_fold,
            min_abund, allow_one_off, min_one_off_par_dist, max_shift,
            match=match, mismatch=mismatch, gap_p=gap_p)
    elif method == "per-sample":
        per_sample = np.zeros((nrow, ncol), dtype=bool)
        new_mat = mat.copy()
        for i in range(nrow):
            flags = _is_bimera_denovo_row(
                new_mat[i], seqs,
                allow_one_off=allow_one_off,
                min_one_off_par_dist=min_one_off_par_dist,
                min_fold=min_fold, min_abund=min_abund,
                match=match, mismatch=mismatch, gap_p=gap_p, max_shift=max_shift
            )
            per_sample[i] = flags
            new_mat[i, flags] = 0

        keep = new_mat.sum(axis=0) > 0
        new_mat = new_mat[:, keep]
        new_seqs = [s for s, k in zip(seqs, keep) if k]
        return {
            "table": new_mat,
            "seqs": new_seqs,
            "is_chimera": per_sample,
        }
    else:
        raise ValueError("method must be 'consensus', 'pooled', or 'per-sample'")

    if verbose:
        n_chim = int(is_chimera.sum())
        n_total = ncol
        print("Identified {} bimeras out of {} input sequences.".format(
            n_chim, n_total))

    # Filter out chimeric columns
    keep = ~is_chimera
    new_mat = mat[:, keep].copy()
    new_seqs = [s for s, k in zip(seqs, keep) if k]

    return {
        "table": new_mat,
        "seqs": new_seqs,
        "is_chimera": is_chimera,
    }
