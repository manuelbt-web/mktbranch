# mktbranch

**mktbranch** runs McDonald–Kreitman tests (MKT and imputed MKT, impMKT) gene by gene on codon
alignments, in two flavours:

| Test | Divergence counted | Sequences needed |
|---|---|---|
| **Two-species** (`*_2sp`) | Fixed differences between the focal species and outgroup 1 (both branches) | focal alleles + outgroup 1 |
| **Branch-specific** (`*_BS`) | Substitutions on the focal branch only, polarized with a second outgroup | focal alleles + outgroup 1 + outgroup 2 |

Polymorphism (P) and divergence (D) are counted on **the same codons** with the same filters.
When two analysed species are each other's outgroup, a paired mode compares the two population
samples, so that both species count the same fixed differences (see *Paired mode* below).
Tables and figures are produced in Python; no external program is needed.

## Install

With [pixi](https://pixi.sh) (recommended; installs Python 3.11 and all dependencies in the project folder):

```bash
git clone https://github.com/manuelbt-web/mktbranch.git
cd mktbranch
pixi install
pixi run test        # unit tests
pixi run example     # example on 25 real Ae. speltoides genes, results in examples/speltoides/results/
```

With pip (Python ≥ 3.10):

```bash
pip install git+https://github.com/manuelbt-web/mktbranch.git@v0.2.3
# or, from a clone:  pip install ".[test]"  then  pytest tests
```

## Run

```bash
mktbranch run config.yaml        # tables, then figures if `figures: true`
mktbranch figures config.yaml    # redraw the figures from existing tables
```
(with pixi: `pixi run mktbranch run config.yaml`)

## Example

`examples/speltoides/` is a complete example on real data: 25 genes of the wild wheat relative
*Aegilops speltoides*, with *Ae. mutica* as outgroup 1 and *Ae. tauschii* as outgroup 2, a commented
configuration and the results already computed (tables and figures). Start there to see what the
input files, the configuration and the outputs look like:

```bash
mktbranch run examples/speltoides/config.yaml
```

`examples/simulated/` holds 40 simulated genes with known positive selection on the focal branch.
See [`examples/README.md`](examples/README.md) for both examples and how to read the results.

## Input

One codon alignment per gene: a directory of `*.fasta` files or a `.tar.gz` archive of them. Each
file contains the focal alleles, outgroup 1 and, for the branch-specific test, outgroup 2. All
sequences have the same length, a multiple of 3 (standard genetic code). Several species can be
run at once: each species is a block of the configuration.

```yaml
output_dir: results             # relative to the configuration file
sfs_mode: folded                # PnNeutral of the impMKT: folded (default) or unfolded
n_bootstrap: 1000               # bootstrap replicates for the NI_TG / alpha_TG confidence interval
figures: true
filters: {}                     # global filter overrides (see Rules)
species:
  my_species:                   # key used in output file names
    label: Homo sapiens         # name shown on figures
    alignments: data/my_species.tar.gz
    outgroup1: Pan_troglodytes  # used by both tests
    outgroup2: Gorilla_gorilla  # optional; needed for the branch-specific test
    ignore: [Homo_reference]    # sequences not used (e.g. a reference genome sequence)
    match: prefix               # prefix: header starts with NAME + separator | regex: NAME is a regular expression
    separator: "|"
    gene_id: header             # header: first field of the first allele header | filename
    filters: {haploid: true}    # per-species filter overrides
orthologs:                      # optional: UpSet plots of candidates between two species
  - file: orthologs.tsv         # .csv or tab-separated
    columns: {my_species: gene_id, other_species: other_gene_id}
```
All sequences that are not an outgroup or ignored are focal alleles. Genes with missing or
duplicated roles, unaligned sequences or a length that is not a multiple of 3 are skipped and
reported in `genes_<species>.tsv` (`status`).

## Rules

**Filters** (configurable under `filters:`)

| Parameter | Default | Meaning |
|---|---|---|
| `max_missing_seq` | 0.5 | Drop focal alleles with more than 50 % missing characters |
| `max_missing_site` | 0.30 | Skip a codon if more than 30 % of the focal alleles are missing there |
| `min_called_alleles` | 2 | Minimum number of called focal alleles at a codon |
| `tolerance_zone` | 20 | A stop codon within 20 codons of a sequence end is read as missing data |
| `allow_internal_bc` | false | An internal stop codon in an outgroup rejects the gene (`true`: masked instead) |
| `haploid` | false | Keep one allele per individual (selfing species), chosen at random with `seed` |
| `individual_pattern` | `\|Allele_\d+.*$` | Regular expression removed from an allele header to get the individual id (haploid mode) |
| `poly_count` | `dnds` | Polymorphism counting rule: `dnds` (Bio++ / dNdSpiNpiS rule), `egglib` (only codons with 2 alleles differing at 1 position), `position` (each bi-allelic position alone) |
| `biallelic_only` | true | Skip codons with a tri- or quadri-allelic position (for both P and D) |
| `freq_cutoff` | 0.15 | Frequency threshold of the impMKT correction |
| `seed` | 42 | Random seed (haploid down-sampling) |

A codon is used for P and D when the outgroup(s) are clean (A/C/G/T) and enough focal alleles are
called. An internal stop codon in a focal allele makes that allele missing at that codon. A codon
excluded from polymorphism by the counting rule is also excluded from divergence
(`n_poly_codons_excluded`), so that P and D always come from the same codons.

**Divergence**
- *Two-species*: positions polymorphic in the focal species are excluded; the remaining fixed
  differences with outgroup 1 are classified along the mutational path with the most synonymous
  steps (dNdSpiNpiS rule, with the Bio++ classification error on partly polymorphic codons corrected).
  Codons whose fixed differences give a stop codon are not used (`n_codons_2sp_stop`).
  Since version 0.2.3, the mutational orders are always evaluated: Bio++ counts 2 synonymous steps
  whenever two codons code the same amino acid, which is wrong for the serine codons TCY <-> AGY
  (both orders pass through Thr or Cys, so 2 non-synonymous steps).
- *Branch-specific*: at each position, the ancestral base is the base shared by at least two of
  (focal, outgroup 1, outgroup 2); only changes ancestor → focal are counted and classified as above.
  Positions with three different bases cannot be polarized and are reported
  (`n_unpolarized_positions`). This parsimony rule assumes at most one change per position on the
  three branches; multiple hits at the same position are not corrected.

**Paired mode: both species have polymorphism data** (`paired_with`, version ≥ 0.2.0)

When two species of the configuration are each other's outgroup 1, the reference sequence of the
outgroup is a single individual: positions polymorphic in the outgroup species, and alleles of the
reference absent from its sample, are counted as fixed differences, and the two tests do not count
the same differences. With `paired_with`, outgroup 1 is the population sample of the other species:

- a codon is used (for P and D) only if it passes the filters in **both** species;
- outgroup 1 is the consensus of the other species' sample, and positions polymorphic in **either**
  species are excluded from the divergence (two-species and branch-specific tests);
- the two species therefore count exactly the same fixed differences (differences between the two samples).

```yaml
species:
  sp_A:
    alignments: data/sp_A.tar.gz
    outgroup1: Species_B          # reference of B: not used in paired mode (except to pair the alignments)
    outgroup2: Species_C
    paired_with: sp_B             # outgroup 1 = the sample of sp_B (another species of this configuration)
    pair_key: "(HOG\\d+)"         # regular expression giving the same key in the file names of both species
    pair_min_mapped: 0.9          # optional (default 0.9): minimum fraction of codons matched between the alignments
  sp_B:
    alignments: data/sp_B.tar.gz
    outgroup1: Species_A
    outgroup2: Species_C
    paired_with: sp_A
    pair_key: "(HOG\\d+)"
```

The files of the two species are matched with `pair_key`. Their columns are matched with the
sequences present in both files other than the focal alleles (for example the reference sequences of
the species of the triplet): one to one when the columns are identical, otherwise by aligning these
sequences. Genes without a matching file, or with less than `pair_min_mapped` of their codons matched,
are rejected (`status`), as are genes whose key matches several files of the paired species
("ambiguous pair key"). Best practice is to align the alleles of the two species together, so that
the columns are identical. `genes_<species>.tsv` reports the pairing (`paired_gene`, `paired_columns`,
`paired_codons_projected`) and the codons or positions removed by it (`n_codons_masked_paired`,
`n_poly_codons_excluded_paired`, `n_positions_polymorphic_paired`). Without `paired_with` the results are
unchanged.

**impMKT** (Murga-Moreno et al. 2022): slightly deleterious variants are removed with
`deleterious = Pn(≤T) − [Pn(>T)/Ps(>T)] × Ps(≤T)` and `PnNeutral = Pn − deleterious`,
from the folded (default) or unfolded (derived-allele) frequency spectrum.

**Statistics**: a gene is tested when Pn ≥ 1, Ps ≥ 1, Dn ≥ 1, Ds ≥ 1 and Pn + Ps ≥ 5
(two-sided Fisher's exact test on [[Pn, Dn], [Ps, Ds]]); DoS, NI and α per gene;
Benjamini–Hochberg and Bonferroni corrections per species and test; candidates = DoS > 0 and
p < 0.05 (raw, BH and Bonferroni sets). NI_TG and α_TG (Stoletzki & Eyre-Walker 2011) are computed
over all genes, with a 95 % bootstrap confidence interval (genes resampled).

## Outputs (`output_dir`)

| File | Content |
|---|---|
| `summary.tsv` | Per species and test: genes tested, candidates (raw, BH, Bonferroni), median DoS, totals of Pn/Ps/Dn/Ds, NI_TG, α_TG and its CI |
| `genes_<species>.tsv` | One row per gene: filters, counts, PnNeutral, and for each test p, p_BH, p_bonferroni, DoS, NI, α, candidate flags |
| `branch_decomposition_<species>.tsv` | Two-species differences split into focal branch, outgroup-1 branch and unpolarizable |
| `sfs_<species>.tsv` | Pooled site frequency spectrum |
| `upset_*_pairs.tsv` | Ortholog pairs behind each UpSet plot (if `orthologs` is given) |
| `upset_*_branch_decomposition.tsv` | For each row of the UpSet plot: number of pairs, tests in which they are candidates, and branch decomposition of the two-species differences, per species |
| `run_manifest.json` | Tool version, Python version, date, configuration and SHA-256 of the input archives |
| `figures/` | PDF, PNG and SVG: branch decomposition, DoS distributions, candidates, Dn/Ds and Pn/Ps, α_TG and NI_TG with CI, volcano plots, α by frequency class, UpSet plots |

**UpSet figures** (2sp = two-species test, 3sp = branch-specific test). `upset_*.pdf` shows the candidates of
the four tests in the two species. `upset_*_branch_decomposition.pdf` adds, for each row, the branch on which the
fixed differences counted by the two-species test occurred (panel B). When the two species are each other's
`paired_with`, they count the same fixed differences, and panel B has one bar per row coloured by lineage: the
whole bar is the two-species divergence (identical in the two species) and each coloured part is the
branch-specific divergence of one species. Otherwise, panel B has one bar per species (focal / outgroup-1
branch). The SVG files keep the text as text, so they can be edited (e.g. inserted in PowerPoint and converted
to shapes). The figure can be redrawn from the tables with `mktbranch.figures.draw_upset`, whose
options `title_a`, `title_b` and `subtitles=False` (version ≥ 0.2.2) set the panel titles and remove the
explanatory lines under the title of panel B.

## Citation

See `CITATION.cff`. Please also cite the manuscript in which mktbranch was introduced
(Barrientos Tecun et al., in revision).

## License

MIT, see `LICENSE`.
