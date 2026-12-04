/*
 * primer_indels.c — Biostrings matchPattern(with.indels = TRUE) for primers.
 *
 * R's removePrimers(allow.indels = TRUE) calls Biostrings::matchPattern()
 * once per read with with.indels = TRUE.  For max.mismatch > 0 Biostrings
 * selects its "indels" algorithm (match_pattern_indels.c) and, for patterns
 * no longer than max.mismatch, the naive inexact scan (match_pattern.c).
 * Both are reproduced here on Biostrings' DNA letter codes, so that hit
 * counts and match coordinates equal Biostrings' for every read.
 *
 * Coordinates are 1-based and inclusive, as in the Views R returns.
 */

#include <stdlib.h>
#include <string.h>

#define MAX_NEDIT 100
#define MAX_ROW_LENGTH (2 * MAX_NEDIT + 1)
#define NO_OFFSET (-1)

/* Biostrings' DNA_CODES: one bit per base, IUPAC codes as unions. */
static unsigned char dna_code(char c) {
    switch (c) {
    case 'A': case 'a': return 1;
    case 'C': case 'c': return 2;
    case 'G': case 'g': return 4;
    case 'T': case 't': return 8;
    case 'M': case 'm': return 3;
    case 'R': case 'r': return 5;
    case 'W': case 'w': return 9;
    case 'S': case 's': return 6;
    case 'Y': case 'y': return 10;
    case 'K': case 'k': return 12;
    case 'V': case 'v': return 7;
    case 'H': case 'h': return 11;
    case 'D': case 'd': return 13;
    case 'B': case 'b': return 14;
    case 'N': case 'n': return 15;
    case '-': return 16;
    case '+': return 32;
    case '.': return 64;
    default: return 0;
    }
}

/* fixed: codes must be equal; otherwise they must share a base. */
static int letters_match(unsigned char p, unsigned char s, int fixed) {
    return fixed ? p == s : (p & s) != 0;
}

typedef struct {
    const unsigned char *ptr;
    int length;
} Codes;

/* Biostrings _nmismatch_at_Pshift: letters outside S count as mismatches;
 * counting stops once the count exceeds max_nmis. */
static int nmismatch_at_Pshift(const Codes *P, const Codes *S, int Pshift,
                               int max_nmis, int fixed) {
    int nmis = 0, i, j;
    for (i = 0, j = Pshift; i < P->length; i++, j++) {
        if (j >= 0 && j < S->length && letters_match(P->ptr[i], S->ptr[j], fixed))
            continue;
        if (nmis++ >= max_nmis)
            break;
    }
    return nmis;
}

#define PROPAGATE_NEDIT(curr_row, B, prev_row, S, Si, Pc, row_length) \
{ \
    int nedit_, B2_, nedit2_; \
    nedit_ = (prev_row)[(B)] + ((Si) < 0 || (Si) >= (S)->length || \
             !letters_match((Pc), (S)->ptr[(Si)], fixed)); \
    if ((B2_ = (B) - 1) >= 0 && (nedit2_ = (curr_row)[B2_] + 1) < nedit_) \
        nedit_ = nedit2_; \
    if ((B2_ = (B) + 1) < (row_length) && (nedit2_ = (prev_row)[B2_] + 1) < nedit_) \
        nedit_ = nedit2_; \
    (curr_row)[(B)] = nedit_; \
}

/* Biostrings _nedit_for_Ploffset: banded edit distance of P against the
 * substrings of S starting at Ploffset, with early bailout.  Returns the
 * minimal edit distance and sets *min_width to the shortest width reaching
 * it; -1 if max_nedit exceeds Biostrings' MAX_NEDIT. */
static int nedit_for_Ploffset(const Codes *P, const Codes *S, int Ploffset,
                              int max_nedit, int *min_width, int fixed) {
    int row1[MAX_ROW_LENGTH], row2[MAX_ROW_LENGTH];
    int *prev_row = row1, *curr_row = row2, *tmp;
    int max_nedit_plus1, row_length, a, B, b, min_Si, min_nedit, Pi, Si;
    unsigned char Pc;

    if (P->length == 0)
        return 0;
    max_nedit_plus1 = max_nedit + 1;
    if (max_nedit > P->length)
        max_nedit = P->length;
    if (max_nedit > MAX_NEDIT)
        return -1;
    row_length = 2 * max_nedit + 1;
    min_Si = Ploffset;

    for (B = max_nedit, b = 0; B < row_length; B++, b++)
        curr_row[B] = b;

    for (a = 1, Pi = 0; a < max_nedit; a++, Pi++) {
        Pc = P->ptr[Pi];
        tmp = prev_row; prev_row = curr_row; curr_row = tmp;
        B = max_nedit - a;
        curr_row[B++] = a;
        for (Si = min_Si; B < row_length; B++, Si++)
            PROPAGATE_NEDIT(curr_row, B, prev_row, S, Si, Pc, row_length);
    }

    Pc = P->ptr[Pi];
    tmp = prev_row; prev_row = curr_row; curr_row = tmp;
    B = 0;
    curr_row[B++] = min_nedit = a;
    *min_width = 0;
    for (Si = min_Si; B < row_length; B++, Si++) {
        PROPAGATE_NEDIT(curr_row, B, prev_row, S, Si, Pc, row_length);
        if (curr_row[B] < min_nedit) {
            min_nedit = curr_row[B];
            *min_width = Si - Ploffset + 1;
        }
    }
    a++;
    Pi++;

    for ( ; Pi < P->length; Pi++, a++, min_Si++) {
        Pc = P->ptr[Pi];
        tmp = prev_row; prev_row = curr_row; curr_row = tmp;
        min_nedit = a;
        *min_width = 0;
        for (B = 0, Si = min_Si; B < row_length; B++, Si++) {
            PROPAGATE_NEDIT(curr_row, B, prev_row, S, Si, Pc, row_length);
            if (curr_row[B] < min_nedit) {
                min_nedit = curr_row[B];
                *min_width = Si - Ploffset + 1;
            }
        }
        if (min_nedit >= max_nedit_plus1)
            break;
    }
    return min_nedit;
}

typedef struct {
    int nhits, first_start, first_end, last_start, last_end;
} Hits;

static void report_match(Hits *h, int start, int width) {
    int end = start + width - 1;
    if (h->nhits == 0) {
        h->first_start = start;
        h->first_end = end;
    }
    h->last_start = start;
    h->last_end = end;
    h->nhits++;
}

/* Biostrings match_pattern_indels: reports only "best local matches",
 * holding each candidate until a better one replaces it or it can no
 * longer be beaten. */
static int match_indels(const Codes *P, const Codes *S, int max_nmis,
                        int fixed, Hits *h) {
    int byte2offset[256];
    int j, n, i0, j0, max_nmis1, nedit1, width1 = 0;
    int prov_start = 0, prov_end = 0, prov_width = 0, prov_nedit = -1;
    Codes P1;

    for (j = 0; j < 256; j++) {
        byte2offset[j] = NO_OFFSET;
        for (n = 0; n < P->length; n++) {
            if (letters_match(P->ptr[n], (unsigned char) j, fixed)) {
                byte2offset[j] = n;
                break;
            }
        }
    }
    for (j0 = 0; j0 < S->length; j0++) {
        i0 = byte2offset[S->ptr[j0]];
        if (i0 == NO_OFFSET)
            continue;
        P1.ptr = P->ptr + i0 + 1;
        P1.length = P->length - i0 - 1;
        max_nmis1 = max_nmis - i0;
        if (max_nmis1 < 0)
            continue;
        if (max_nmis1 == 0) {
            nedit1 = nmismatch_at_Pshift(&P1, S, j0 + 1, max_nmis1, fixed);
            width1 = P1.length;
        } else {
            nedit1 = nedit_for_Ploffset(&P1, S, j0 + 1, max_nmis1, &width1, fixed);
            if (nedit1 < 0)
                return -1;
        }
        if (nedit1 <= max_nmis1) {
            int start = j0 + 1, width = width1 + 1, nedit = nedit1 + i0;
            int end = start + width - 1;
            if (prov_nedit != -1) {
                if (end > prov_end)
                    report_match(h, prov_start, prov_width);
                else if (nedit > prov_nedit)
                    continue;
            }
            prov_start = start;
            prov_end = end;
            prov_width = width;
            prov_nedit = nedit;
        }
    }
    if (prov_nedit != -1)
        report_match(h, prov_start, prov_width);
    return 0;
}

/* Biostrings match_naive_inexact (used when the pattern is no longer than
 * max.mismatch): every shift, including overhangs, within max_nmis. */
static void match_naive_inexact(const Codes *P, const Codes *S, int max_nmis,
                                int fixed, Hits *h) {
    int min_Pshift = P->length <= max_nmis ? 1 - P->length : -max_nmis;
    int max_n2 = S->length - min_Pshift;
    int Pshift, n2;
    for (Pshift = min_Pshift, n2 = min_Pshift + P->length; n2 <= max_n2;
         Pshift++, n2++) {
        if (nmismatch_at_Pshift(P, S, Pshift, max_nmis, fixed) <= max_nmis)
            report_match(h, Pshift + 1, P->length);
    }
}

/*
 * For each subject, the matches of Biostrings
 * matchPattern(pattern, subject, max.mismatch = max_nmis,
 *              with.indels = TRUE, fixed = fixed), max_nmis > 0:
 * the number of matches and the first and last match's start and end.
 * Returns 0, or -1 if max_nmis exceeds Biostrings' limit of 100.
 */
int dada2_match_pattern_indels(const char **subjects, const int *lens, int n,
                               const char *pattern, int max_nmis, int fixed,
                               int *nhits, int *first_start, int *first_end,
                               int *last_start, int *last_end) {
    int plen = (int) strlen(pattern), i, k, status = 0;
    unsigned char pcodes[20000];
    Codes P;

    if (plen == 0 || plen > 20000)
        return -1;
    for (k = 0; k < plen; k++)
        pcodes[k] = dna_code(pattern[k]);
    P.ptr = pcodes;
    P.length = plen;

    #pragma omp parallel for schedule(dynamic, 256) reduction(|:status)
    for (i = 0; i < n; i++) {
        Hits h = {0, 0, 0, 0, 0};
        int slen = lens[i], m;
        unsigned char sbuf_stack[1024];
        unsigned char *scodes = sbuf_stack;
        Codes S;
        if (slen > (int) sizeof(sbuf_stack))
            scodes = (unsigned char *) malloc((size_t) slen);
        for (m = 0; m < slen; m++)
            scodes[m] = dna_code(subjects[i][m]);
        S.ptr = scodes;
        S.length = slen;
        if (!(max_nmis < plen - slen)) {
            if (plen <= max_nmis)
                match_naive_inexact(&P, &S, max_nmis, fixed, &h);
            else if (match_indels(&P, &S, max_nmis, fixed, &h) < 0)
                status |= 1;
        }
        if (scodes != sbuf_stack)
            free(scodes);
        nhits[i] = h.nhits;
        first_start[i] = h.first_start;
        first_end[i] = h.first_end;
        last_start[i] = h.last_start;
        last_end[i] = h.last_end;
    }
    return status ? -1 : 0;
}
