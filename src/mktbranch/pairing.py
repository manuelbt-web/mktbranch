"""Paired mode: outgroup 1 is the population sample of another focal species of the same configuration.

When two species of the configuration are each other's outgroup 1 (for example Ae. speltoides and
Ae. mutica), the fixed differences of each test should be differences between the two samples:
positions polymorphic in either species are not fixed differences, and the reference sequence of the
outgroup (one individual, not in the sample) should not be used. With `paired_with: <species>` the
alleles of that species are read from its own alignments and projected on the codons of the focal
alignment; process_gene then uses them as outgroup 1 (core.process_gene, pop1 / flt1).

Pairing of the alignments
  files:   the two species' files are matched with the regular expression `pair_key` (first group, or
           whole match, searched in the file name), for example "(HOG\\d+)".
  columns: the sequences present in both files other than the focal alleles (reference sequences of the
           species of the triplet) are used to match the columns. Identical columns (same length, no
           base differing outside masked codons, and at least half of the columns with a base
           carrying a base in both versions) are matched one to one; otherwise the ungapped
           sequences of the two versions are aligned (exact matching blocks of at least MIN_BLOCK bases)
           and a column is matched only if all the shared sequences agree. A codon of the focal
           alignment is projected only if its three columns fall on one codon of the other alignment.
  A gene is analysed only if at least `pair_min_mapped` (default 0.9) of its codons are projected
  (codons that are gaps in all the shared sequences are not counted: they cannot be analysed);
  otherwise it is rejected ("alignments not paired"). If several files of the paired species have the
  same key, the genes with that key are rejected ("ambiguous pair key"). Best practice is to align the two species together, which gives
  identical columns.
"""
import re
from difflib import SequenceMatcher

from .codon import BASES, read_alignments
from .core import prepare_alleles

MIN_BLOCK = 12
MIN_SHARED_BASES = 0.5  # 'identical': share of the columns with a base in both versions


def shared_sequences(records, alleles, sep="|"):
    """Non-allele records of an alignment (references of the triplet), keyed by their first header field."""
    al = {h for h, _ in alleles}
    return {h.split(sep)[0]: s for h, s in records if h not in al}


def column_map(refs_a, refs_b):
    """Columns of alignment A -> columns of alignment B, from the sequences present in both.
    Returns (dict, method) with method 'identical' or 'realigned'."""
    keys = sorted(set(refs_a) & set(refs_b))
    if not keys:
        return {}, "no shared sequence"
    la = len(refs_a[keys[0]])
    if all(len(refs_a[k]) == len(refs_b[k]) for k in keys):
        cols = [(x in BASES, y in BASES, x == y) for k in keys for x, y in zip(refs_a[k], refs_b[k])]
        both = sum(1 for xa, yb, _ in cols if xa and yb)
        either = sum(1 for xa, yb, _ in cols if xa or yb)
        # no base differing, and bases mostly at the same columns: masked codons ('---' in one version
        # only) are tolerated, a shifted alignment of the same length is not
        if not any(xa and yb and not eq for xa, yb, eq in cols) and both >= MIN_SHARED_BASES * either:
            return {c: c for c in range(la)}, "identical"
    votes = [dict() for _ in range(la)]
    for k in keys:
        ia = [c for c, x in enumerate(refs_a[k]) if x in BASES]
        ib = [c for c, x in enumerate(refs_b[k]) if x in BASES]
        ua = "".join(refs_a[k][c] for c in ia)
        ub = "".join(refs_b[k][c] for c in ib)
        for blk in SequenceMatcher(None, ua, ub, autojunk=False).get_matching_blocks():
            if blk.size < MIN_BLOCK:
                continue
            for j in range(blk.size):
                ca, cb = ia[blk.a + j], ib[blk.b + j]
                votes[ca][cb] = votes[ca].get(cb, 0) + 1
    m = {}
    for c, v in enumerate(votes):
        if len(v) == 1:  # every shared sequence that covers this column agrees
            m[c] = next(iter(v))
    return m, "realigned"


def codon_target(cmap, k):
    """First column in B of codon k of A, or None if its three columns do not fall on one codon of B."""
    cb = [cmap.get(3*k + p) for p in range(3)]
    if None in cb or cb[0] % 3 or cb[1] != cb[0] + 1 or cb[2] != cb[0] + 2:
        return None
    return cb[0]


def project(seqs_b, cmap, n_codons_a):
    """Sequences of B rewritten on the codons of A ('NNN' where the codon cannot be projected).
    Returns (projected sequences, number of codons projected)."""
    target = [codon_target(cmap, k) for k in range(n_codons_a)]
    out = ["".join(s[c:c+3] if c is not None else "NNN" for c in target) for s in seqs_b]
    return out, sum(c is not None for c in target)


def pair_key(fname, rx):
    m = re.search(rx, fname)
    if not m:
        return None
    return m.group(1) if m.groups() else m.group(0)


def load_population(sp, flt, split_roles):
    """Prepared alleles and shared sequences of every alignment of species `sp`, keyed by pair key.
    The pair key of a species is taken from its own `pair_key` (or the one of the focal species)."""
    rx = sp["pair_key"]
    pop, seen = {}, set()
    for fname, records in read_alignments(sp["alignments"]):
        key = pair_key(fname, rx)
        if key is None:
            continue
        if key in seen:  # two files of this species with the same key: the pairing is ambiguous
            pop[key] = None
            continue
        seen.add(key)
        try:
            gid, alleles, _, _ = split_roles(records, sp, fname)
        except ValueError:
            continue
        seqs, _, _ = prepare_alleles(alleles, flt, gid)
        pop[key] = dict(gene_id=gid, seqs=seqs, shared=shared_sequences(records, alleles, sp.get("separator", "|")))
    return pop


def paired_alleles(records, alleles, fname, pop, rx, min_mapped, sep="|"):
    """(projected alleles of the paired species or None, info dict) for one focal alignment."""
    key = pair_key(fname, rx)
    info = dict(paired_gene=None, paired_columns=None, paired_codons_projected=None)
    if key is None or key not in pop:
        return None, info, "rejected: no paired alignment"
    if pop[key] is None:
        return None, info, "rejected: ambiguous pair key (several files of the paired species)"
    other = pop[key]
    info["paired_gene"] = other["gene_id"]
    shared = shared_sequences(records, alleles, sep)
    cmap, how = column_map(shared, other["shared"])
    n_cod = len(records[0][1]) // 3
    proj, _ = project(other["seqs"], cmap, n_cod)
    # codons carrying bases in the shared sequences (codons that are gaps in all of them, e.g. masked
    # codons, cannot be analysed anyway: they are not counted)
    useful = [k for k in range(n_cod) if any(any(x in BASES for x in s[3*k:3*k+3]) for s in shared.values())]
    n_ok = sum(1 for k in useful if codon_target(cmap, k) is not None)
    frac = n_ok / len(useful) if useful else 0.0
    info["paired_columns"] = how
    info["paired_codons_projected"] = round(frac, 4)
    if frac < min_mapped:
        return None, info, f"rejected: alignments not paired ({100 * frac:.0f}% of codons projected)"
    return proj, info, None
