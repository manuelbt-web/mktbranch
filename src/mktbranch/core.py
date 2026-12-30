"""Per-gene computation on ONE common codon set for polymorphism (P) and divergence (D).

Pipeline for one gene:
  1. drop focal alleles with too much missing data; optional haploid down-sampling (selfers);
  2. stop codons -> missing data (tolerated near sequence ends; an internal stop in an outgroup
     rejects the gene unless allow_internal_bc);
  3. keep a codon if the outgroup(s) are clean and enough focal alleles are called;
  4. polymorphism (three counting rules, see POLY_RULES);
  5. two-species divergence against outgroup 1 (dNdSpiNpiS rule, corrected);
  6. branch-specific divergence on the focal branch (ancestral base = base shared by at least
     two of focal, outgroup 1 and outgroup 2), when outgroup 2 is given.

Paired mode (optional, see pairing.py): outgroup 1 is the population sample of another species
instead of its reference sequence; codons must pass the filters in both species and positions
polymorphic in either species are excluded from the divergence (steps 5 and 6).
"""
import random
import re
from collections import Counter
from dataclasses import dataclass
from itertools import permutations

from .codon import BASES, GENETIC_CODE, STOP_CODONS, classify_change, is_clean, is_stop, n_synonymous_max


POLY_RULES = {
    "dnds": "dNdSpiNpiS / Bio++ rule on codon sites (default)",
    "egglib": "EggLib CodingDiversity default: only codons with 2 alleles differing at 1 position",
    "position": "each bi-allelic position classified alone in the consensus-codon context",
}

COUNTERS = ["n_alleles_kept", "n_codons", "n_codons_masked", "n_codons_used", "n_stops_tolerated",
            "n_stops_internal_alleles", "n_stops_internal_outgroups", "Pn", "Ps",
            "n_poly_codons_excluded", "Dn_2sp", "Ds_2sp", "Dn_BS", "Ds_BS",
            "n_unpolarized_positions", "n_codons_2sp_stop", "n_codons_ancestor_stop",
            "decomp_focal_N", "decomp_focal_S", "decomp_out1_N", "decomp_out1_S", "decomp_unpol"]
# written only in paired mode (outgroup 1 = sample of another species, see process_gene)
PAIRED_COUNTERS = ["n_codons_masked_paired", "n_poly_codons_excluded_paired", "n_positions_polymorphic_paired"]


@dataclass
class Filters:
    max_missing_seq: float = 0.5     # drop focal alleles with a larger fraction of missing characters
    max_missing_site: float = 0.30   # max fraction of focal alleles missing at a codon
    min_called_alleles: int = 2      # min number of clean focal alleles at a codon
    tolerance_zone: int = 20         # codons from each sequence end where a stop codon is tolerated
    allow_internal_bc: bool = False  # internal stop in an outgroup: reject the gene (False) or mask it
    freq_cutoff: float = 0.15        # SFS threshold T for the impMKT correction
    haploid: bool = False            # keep one allele per individual (selfing species)
    seed: int = 42
    poly_count: str = "dnds"         # polymorphism counting rule: dnds | egglib | position
    individual_pattern: str = r"\|Allele_\d+.*$"  # removed from an allele header -> individual id (haploid)
    biallelic_only: bool = True      # exclude codons with a tri- or quadri-allelic position


def consensus(codons):
    """Most frequent codon; ties broken alphabetically (deterministic)."""
    cnt = Counter(codons)
    return min(cnt, key=lambda c: (-cnt[c], c))


def mask_stops(seq, tol):
    """Replace stop codons by NNN. Returns (sequence, n tolerated near ends, n internal)."""
    cod = [seq[3*k:3*k+3] for k in range(len(seq) // 3)]
    non_gap = [k for k, c in enumerate(cod) if any(ch != "-" for ch in c)]
    if not non_gap:
        return seq, 0, 0
    first, last = non_gap[0], non_gap[-1]
    n_tol = n_int = 0
    for k, c in enumerate(cod):
        if c in STOP_CODONS:
            if k - first < tol or last - k < tol:
                n_tol += 1
            else:
                n_int += 1
            cod[k] = "NNN"
    return "".join(cod) + seq[3 * len(cod):], n_tol, n_int


def downsample_haploid(alleles, seed, gene, pattern=r"\|Allele_\d+.*$"):
    """Keep one allele per individual (individual id = header with `pattern` removed)."""
    rng = random.Random(f"{seed}:{gene}")
    rx = re.compile(pattern)
    groups = {}
    for h, s in alleles:
        groups.setdefault(rx.sub("", h), []).append((h, s))
    return [rng.choice(v) for _, v in sorted(groups.items())]


def single_change_class(context, pos, base):
    """'S' or 'N' for changing one position of a codon; None if the result is a stop codon."""
    mut = context[:pos] + base + context[pos+1:]
    if is_stop(mut):
        return None
    return "S" if GENETIC_CODE[mut] == GENETIC_CODE[context] else "N"


def bpp_polymorphism(codons):
    """(N, S) of a polymorphic codon site, Bio++ numberOfSubsitutions and
    numberOfNonSynonymousSubstitutions (bpp-seq 267144a), as used by dNdSpiNpiS."""
    alleles = sorted(set(codons))
    if len(alleles) < 2:
        return 0, 0
    total = max(len(alleles) - 1, sum(len({c[p] for c in alleles}) for p in range(3)) - 3)
    na_sup, nmin_min = 0, 10
    for i in alleles:
        nmin = min(sum(i[k] != j[k] for k in range(3)) - int(n_synonymous_max(i, j)) for j in alleles if j != i)
        na_sup += nmin
        nmin_min = min(nmin_min, nmin)
    n = na_sup - nmin_min
    return n, total - n


def min_n_path(a, b):
    """Mutational path a -> b with the fewest non-synonymous steps (stop intermediates skipped)."""
    best = None
    for order in permutations([k for k in range(3) if a[k] != b[k]]):
        cur, path, ok = list(a), [], True
        for i, pos in enumerate(order):
            old = "".join(cur); cur[pos] = b[pos]; new = "".join(cur)
            if is_stop(new) and i < len(order) - 1:
                ok = False; break
            path.append(("S" if GENETIC_CODE[old] == GENETIC_CODE[new] else "N", pos))
        if ok and (best is None or sum(t == "N" for t, _ in path) < sum(t == "N" for t, _ in best)):
            best = path
    return best or []


def sfs_entries(codons, ref, out1, out2):
    """One SFS entry per mutation (position, base) against the consensus codon, classified along the
    min-N path from the consensus: (class, minor count, derived count or None, n called)."""
    n = len(codons)
    cnt = Counter(codons)
    seen, entries = set(), []
    for c in sorted(cnt, key=lambda x: (-cnt[x], x)):
        if c == ref:
            continue
        for cls, p in min_n_path(ref, c):
            if (p, c[p]) in seen:
                continue
            seen.add((p, c[p]))
            k = sum(1 for x in codons if x[p] == c[p])
            if out2 is None:
                anc = out1[p]
            else:
                anc = out1[p] if out1[p] == out2[p] else None
            bases = Counter(x[p] for x in codons)
            if anc is None or anc not in bases:
                der = None
            else:
                der = k if c[p] != anc else n - bases[anc]
            entries.append((cls, min(k, n - k), der, n))
    return entries


def prepare_alleles(alleles, flt, gene=""):
    """Steps 1-2 for the alleles of one species: drop alleles with too much missing data, optional
    haploid down-sampling, stop codons -> NNN. Returns (sequences, n tolerated stops, n internal stops)."""
    kept = [(h, s) for h, s in alleles if sum(ch not in BASES for ch in s) / max(len(s), 1) <= flt.max_missing_seq]
    if flt.haploid:
        kept = downsample_haploid(kept, flt.seed, gene, flt.individual_pattern)
    seqs, n_tol, n_int = [], 0, 0
    for _, s in kept:
        m, nt, ni = mask_stops(s, flt.tolerance_zone)
        seqs.append(m)
        n_tol += nt
        n_int += ni
    return seqs, n_tol, n_int


def codon_sample(seqs, k, flt):
    """Called codons of a sample at codon k, or None if the codon fails the missing-data filters."""
    called = [s[3*k:3*k+3] for s in seqs if is_clean(s[3*k:3*k+3])]
    if len(called) < flt.min_called_alleles or (len(seqs) - len(called)) > flt.max_missing_site * len(seqs):
        return None
    return called


def process_gene(alleles, out1, out2, flt, gene="", pop1=None, flt1=None):
    """alleles: list of (header, sequence); out1 / out2: sequences (out2 may be None).
    pop1 (optional, paired mode): the prepared allele sequences of the outgroup-1 species, on the
    columns of this alignment (see pairing.py), with flt1 its filters. Outgroup 1 is then the sample
    of that species instead of its reference sequence out1: a codon is used only if it passes the
    filters in both species, and positions polymorphic in either species are excluded from the
    divergence (two-species and branch-specific), so that the fixed differences are differences
    between the two samples.
    Returns (per-gene counters, SFS entries)."""
    r = Counter({k: 0 for k in COUNTERS})
    r["status"] = "OK"
    paired = pop1 is not None
    if paired:
        for k in PAIRED_COUNTERS:
            r[k] = 0
    seqs, r["n_stops_tolerated"], r["n_stops_internal_alleles"] = prepare_alleles(alleles, flt, gene)
    outs = []
    for i, o in enumerate((out1, out2)):
        if o is None:
            outs.append(None)
            continue
        m, nt, ni = mask_stops(o, flt.tolerance_zone)
        if not (paired and i == 0):  # paired mode: the reference of outgroup 1 is not used
            r["n_stops_tolerated"] += nt
            r["n_stops_internal_outgroups"] += ni
        outs.append(m)
    r["n_alleles_kept"] = len(seqs)
    if r["n_stops_internal_outgroups"] and not flt.allow_internal_bc:
        r["status"] = "rejected: internal stop codon in an outgroup"
        return dict(r), []
    if len(seqs) < max(2, flt.min_called_alleles):
        r["status"] = "rejected: fewer than 2 usable focal alleles"
        return dict(r), []
    if paired and len(pop1) < max(2, flt1.min_called_alleles):
        r["status"] = "rejected: fewer than 2 usable alleles in the paired species"
        return dict(r), []
    o1, o2 = outs
    n_all = len(seqs)
    r["n_codons"] = len(o1) // 3
    sfs = []
    for k in range(len(o1) // 3):
        b = o1[3*k:3*k+3]
        o = o2[3*k:3*k+3] if o2 is not None else None
        called = [s[3*k:3*k+3] for s in seqs if is_clean(s[3*k:3*k+3])]
        if (((not paired) and not is_clean(b)) or (o is not None and not is_clean(o))
                or len(called) < flt.min_called_alleles
                or (n_all - len(called)) > flt.max_missing_site * n_all):
            r["n_codons_masked"] += 1
            continue
        poly1 = []
        if paired:  # outgroup 1 = sample of the paired species; the codon must pass its filters too
            called1 = codon_sample(pop1, k, flt1)
            if called1 is None:
                r["n_codons_masked_paired"] += 1
                continue
            n_bases1 = [len({c[p] for c in called1}) for p in range(3)]
            if flt1.biallelic_only and any(n > 2 for n in n_bases1):
                r["n_poly_codons_excluded_paired"] += 1
                continue
            poly1 = [p for p in range(3) if n_bases1[p] > 1]
            b = consensus(called1)
        a = consensus(called)
        n_bases = [len({c[p] for c in called}) for p in range(3)]
        poly = [p for p in range(3) if n_bases[p] > 1]

        # ---- polymorphism ----
        if poly:
            if flt.poly_count == "egglib":
                keep = len(set(called)) == 2 and len(poly) == 1
            else:
                keep = not (flt.biallelic_only and any(n_bases[p] > 2 for p in poly))
            if not keep:  # excluded from P -> excluded from D too (same codon set for P and D)
                r["n_poly_codons_excluded"] += 1
                continue
        r["n_codons_used"] += 1
        if paired:
            r["n_positions_polymorphic_paired"] += sum(1 for p in poly1 if p not in poly)
        excl = set(poly) | set(poly1)  # positions excluded from the divergence
        if poly:
            if flt.poly_count == "position":
                for p in poly:
                    cls = single_change_class(a, p, ({c[p] for c in called} - {a[p]}).pop())
                    if cls:
                        r["Pn" if cls == "N" else "Ps"] += 1
            else:  # dnds (Bio++); egglib codons are single changes, same counts
                n, s = bpp_polymorphism(called)
                r["Pn"] += n
                r["Ps"] += s
            sfs += sfs_entries(called, a, b, o)

        # ---- two-species divergence vs outgroup 1 (dNdSpiNpiS rule, corrected) ----
        t = "".join(a[p] if p in excl else b[p] for p in range(3))  # fixed differences only
        if t != a and is_stop(t):
            r["n_codons_2sp_stop"] += 1
        elif t != a:
            n, s = classify_change(t, a)
            r["Dn_2sp"] += n
            r["Ds_2sp"] += s
            if o is not None:  # branch of origin of each two-species difference (outgroup 2 decides)
                for p in range(3):
                    if p in excl or a[p] == b[p]:
                        continue
                    if o[p] not in (a[p], b[p]):
                        r["decomp_unpol"] += 1
                    else:
                        side = "focal" if o[p] == b[p] else "out1"
                        r[f"decomp_{side}_{single_change_class(a, p, b[p]) or 'N'}"] += 1

        # ---- branch-specific divergence (parsimony polarization) ----
        if o is not None:
            x = list(a)
            for p in range(3):
                if p in excl:
                    continue
                trio = (a[p], b[p], o[p])
                shared = [z for z in set(trio) if trio.count(z) >= 2]
                if shared:
                    x[p] = shared[0]
                else:
                    r["n_unpolarized_positions"] += 1
            x = "".join(x)
            if x != a:
                if is_stop(x):
                    r["n_codons_ancestor_stop"] += 1
                else:
                    n, s = classify_change(x, a)
                    r["Dn_BS"] += n
                    r["Ds_BS"] += s
    return dict(r), sfs


def impmkt_correction(pn, sfs, cutoff, mode="folded"):
    """Slightly deleterious correction (impMKT; formula of step6/estimation_of_SDM.py):
    deleterious = Pn(<=T) - [Pn(>T) / Ps(>T)] * Ps(<=T);  PnNeutral = Pn - deleterious, in [0, Pn].
    Frequencies: minor-allele (folded) or derived-allele (unfolded) frequency of each mutation."""
    lo, hi = Counter(), Counter()
    for cls, minor, der, n in sfs:
        c = minor if mode == "folded" else der
        if c is None:
            continue
        (lo if c / n <= cutoff else hi)[cls] += 1
    if hi["S"] == 0:
        return dict(deleterious=None, PnNeutral=None)
    dele = lo["N"] - hi["N"] / hi["S"] * lo["S"]
    return dict(deleterious=dele, PnNeutral=round(max(0.0, min(pn - dele, float(pn)))))
