"""Simulate a small example dataset for mktbranch (one codon alignment per gene).

Tree: ((Focal, Outgroup1), Outgroup2). Each gene holds 10 focal alleles (5 diploid individuals),
one Outgroup1 and one Outgroup2 sequence. Substitutions are placed on each branch; polymorphisms are
mostly synonymous (purifying selection). In the first 8 genes, the focal branch carries an excess of
non-synonymous substitutions (positive selection), so they should come out as candidates of the
branch-specific test.

Usage: python simulate_example.py   (writes data/gene_XX.fasta next to this script; fixed seed)
"""
import random
from pathlib import Path

B = "TCAG"
AA = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODE = {a + b + c: AA[16 * i + 4 * j + k] for i, a in enumerate(B) for j, b in enumerate(B) for k, c in enumerate(B)}
SENSE = [c for c, a in CODE.items() if a != "*"]
N_GENES, N_CODONS, N_IND = 40, 300, 5
rng = random.Random(1)


def mutate(seq, used, kind):
    """One point mutation at an unused position; kind = 'N', 'S' or None (any). No stop codon created."""
    for _ in range(10000):
        p = rng.randrange(3, len(seq) - 3)          # keep start and last codon
        if p in used:
            continue
        c0 = p - p % 3
        old = seq[c0:c0 + 3]
        b = rng.choice([x for x in B if x != seq[p]])
        new = old[:p % 3] + b + old[p % 3 + 1:]
        if CODE[new] == "*":
            continue
        syn = CODE[new] == CODE[old]
        if kind == "N" and syn or kind == "S" and not syn:
            continue
        used.add(p)
        return seq[:p] + b + seq[p + 1:], p, b
    raise RuntimeError("no mutation found")


def branch(seq, used, n_n, n_s):
    for kind, n in (("N", n_n), ("S", n_s)):
        for _ in range(n):
            seq, _, _ = mutate(seq, used, kind)
    return seq


out = Path(__file__).parent / "data"
out.mkdir(exist_ok=True)
for g in range(1, N_GENES + 1):
    root = "ATG" + "".join(rng.choice(SENSE) for _ in range(N_CODONS - 2)) + "TAA"
    used = set()
    out2 = branch(root, used, rng.randint(2, 5), rng.randint(6, 12))
    out1 = branch(root, used, rng.randint(1, 3), rng.randint(4, 8))
    selected = g <= 8
    focal = branch(root, used, rng.randint(10, 16) if selected else rng.randint(1, 3), rng.randint(4, 8))
    alleles = [focal] * (2 * N_IND)
    for kind, n in (("N", rng.randint(2, 4)), ("S", rng.randint(6, 10))):
        for _ in range(n):
            _, p, b = mutate(focal, used, kind)
            k = rng.choice([1, 1, 2, 3, 4, 5])        # number of alleles carrying the derived base
            for i in rng.sample(range(len(alleles)), k):
                alleles[i] = alleles[i][:p] + b + alleles[i][p + 1:]
    with open(out / f"gene_{g:02d}.fasta", "w", newline="\n") as f:
        for i, s in enumerate(alleles):
            f.write(f">Focal|ind{i // 2 + 1}|Allele_{i % 2 + 1}\n{s}\n")
        f.write(f">Outgroup1|ref\n{out1}\n>Outgroup2|ref\n{out2}\n")
print(f"{N_GENES} alignments written to {out}")
