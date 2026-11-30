# Examples

| Folder | Data | Command (from the repository root) |
|---|---|---|
| `speltoides/` | 25 real genes of *Aegilops speltoides* (wild wheat relative) | `mktbranch run examples/speltoides/config.yaml` (or `pixi run example`) |
| `simulated/` | 40 simulated genes (`simulate_example.py`) | `mktbranch run examples/simulated/config.yaml` (or `pixi run example-simulated`) |

## *Ae. speltoides* (real data)

**Data.** 25 codon alignments taken from the dataset of the manuscript (Barrientos Tecun et al., in
revision; three-species alignments of *Ae. speltoides*, deposited on Zenodo). Each file
`alignments/<gene>.fasta` contains:

| Sequences | Header | Role in the configuration |
|---|---|---|
| alleles of the sampled *Ae. speltoides* individuals (two per individual) | `EVM0057355.1\|sp\|<individual>\|Allele_1\|CDS` | focal alleles (everything not listed below) |
| *Ae. mutica* ortholog | `Aegilops_mutica\|...` | `outgroup1` (sister species) |
| *Ae. tauschii* ortholog | `Aegilops_tauschii\|...` | `outgroup2` (polarizes the differences) |
| *Ae. speltoides* reference sequence | `Aegilops_speltoides\|...` | `ignore` (not a population sample) |

`config.yaml` is commented line by line.

**Genes.** They were chosen to show all cases: 4 genes candidate with both the two-species and the
branch-specific tests, 4 candidates of the branch-specific tests only, 4 candidates of the
two-species tests only, 10 genes tested but not candidate, and 3 genes not tested (too few
polymorphisms or substitutions).

**Results already computed** (`speltoides/results/`; running the command again rewrites them):

| File | What to look at |
|---|---|
| `summary.tsv` | per test: genes tested, candidates (raw p, BH, Bonferroni), α_TG |
| `genes_speltoides.tsv` | per gene: Pn, Ps, `Dn_2sp`/`Ds_2sp` (two-species divergence), `Dn_BS`/`Ds_BS` (focal branch only), p-values, DoS, `candidate_*` |
| `branch_decomposition_speltoides.tsv`, `figures/branch_decomposition.png` | share of the two-species differences that occurred on the *Ae. speltoides* branch, on the *Ae. mutica* branch, or cannot be polarized |
| `figures/` | candidates per test, DoS distributions, volcano plots, α_TG / NI_TG |

Example of how to read one gene (`EVM0057355.1`, candidate with all four tests):
Pn = 8, Ps = 18; the two-species test counts Dn = 23, Ds = 10 against *Ae. mutica*; with *Ae. tauschii*
as second outgroup, Dn = 13 and Ds = 4 of these substitutions occurred on the *Ae. speltoides*
branch. In both cases Dn/Ds is larger than Pn/Ps (DoS > 0, Fisher p < 0.05).

The per-gene counts and raw p-values are identical to those of the full analysis of the 3,560
*Ae. speltoides* genes. Only the corrected p-values (BH, Bonferroni) differ, because they depend on
the number of genes analysed together.

## Simulated data

40 genes simulated on the tree ((Focal, Outgroup1), Outgroup2) with a fixed seed. Genes `gene_01` to
`gene_08` carry an excess of non-synonymous substitutions on the focal branch. The branch-specific
test finds 5 of them and the two-species test 1, because the two-species divergence also includes the
substitutions of the Outgroup1 branch, which dilute the signal.
