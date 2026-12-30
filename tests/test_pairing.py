"""Paired mode: outgroup 1 = population sample of another species (core.process_gene pop1, pairing.py)."""
from pathlib import Path

import pytest
import yaml

from mktbranch.core import Filters, process_gene
from mktbranch.pairing import column_map, load_population, paired_alleles, project

PAD = "ATG"
F = Filters(min_called_alleles=1, max_missing_site=1.0, tolerance_zone=0)


def alleles(seqs):
    return [(f"g|sp|ind{i}|Allele_1|CDS", PAD + s + PAD) for i, s in enumerate(seqs)]


def run(focal, ref1, o2, other=None, flt=F):
    """focal / other: allele codon strings; ref1: reference sequence of the outgroup-1 species."""
    pop1 = [PAD + s + PAD for s in other] if other is not None else None
    r, _ = process_gene(alleles(focal), PAD + ref1 + PAD, PAD + o2 + PAD, flt, pop1=pop1, flt1=flt)
    return r


def div(r):
    return r.get("Dn_2sp", 0), r.get("Ds_2sp", 0), r.get("Dn_BS", 0), r.get("Ds_BS", 0)


def test_position_polymorphic_in_the_outgroup_species():
    """Example of the review: A/C polymorphic in Ae. mutica (reference A), C fixed in Ae. speltoides.
    Without pairing the position is a fixed difference of Ae. speltoides; with pairing it is not."""
    spel, mut, tau = ["CTC", "CTC"], ["CTA", "CTC"], "CTA"
    assert div(run(spel, "CTA", tau)) == (0, 1, 0, 1)
    r = run(spel, "CTA", tau, other=mut)
    assert div(r) == (0, 0, 0, 0) and r["n_positions_polymorphic_paired"] == 1
    # the test of Ae. mutica excludes it too (polymorphic in its own sample): both tests agree
    assert div(run(mut, "CTC", tau, other=spel)) == (0, 0, 0, 0)


def test_reference_allele_absent_from_the_sample():
    # the reference of the outgroup species carries an allele that its sample does not have
    assert div(run(["CTC", "CTC"], "CTA", "CTA")) == (0, 1, 0, 1)                    # reference: counted
    assert div(run(["CTC", "CTC"], "CTA", "CTA", other=["CTC", "CTC"])) == (0, 0, 0, 0)  # sample: none
    # and the reverse: a true fixed difference hidden by the reference
    assert div(run(["CTC", "CTC"], "CTC", "CTA")) == (0, 0, 0, 0)
    assert div(run(["CTC", "CTC"], "CTC", "CTA", other=["CTA", "CTA"])) == (0, 1, 0, 1)


def test_codon_must_pass_the_filters_in_both_species():
    flt = Filters(min_called_alleles=1, max_missing_site=0.30, tolerance_zone=0)
    assert run(["CTC", "CTT"], "CTT", "CTT", flt=flt)["Ps"] == 1
    r = run(["CTC", "CTT"], "CTT", "CTT", other=["NNN", "NNN", "CTT"], flt=flt)  # 2/3 missing in the other species
    assert r["Ps"] == 0 and r["n_codons_masked_paired"] == 1
    r = run(["CTC", "CTT"], "CTT", "CTT", other=["CTA", "CTC", "CTG"])           # tri-allelic in the other species
    assert r["Ps"] == 0 and r["n_poly_codons_excluded_paired"] == 1


def test_the_two_tests_count_the_same_fixed_differences():
    a = ["CTCGCAAAAGTTCCA", "CTCGCAAAGGTTCCA"]
    b = ["CTAGCTAAAGTCCCG", "CTCGCTAAAGTCCCG"]
    o2 = "CTAGCAAAAGTCCCA"
    ra = run(a, "GGGGGGGGGGGGGGG", o2, other=b)   # reference of outgroup 1 not used in paired mode
    rb = run(b, "GGGGGGGGGGGGGGG", o2, other=a)
    assert ra["Dn_2sp"] + ra["Ds_2sp"] == rb["Dn_2sp"] + rb["Ds_2sp"] == 3
    assert ra["decomp_focal_N"] + ra["decomp_focal_S"] == rb["decomp_out1_N"] + rb["decomp_out1_S"]
    assert ra["decomp_out1_N"] + ra["decomp_out1_S"] == rb["decomp_focal_N"] + rb["decomp_focal_S"]


SEQ = "ATGGCTAAACTTGTCCCAGGAGAAACCTTTTGGCAT"


def test_column_map_identical_columns():
    m, how = column_map({"R": SEQ}, {"R": SEQ[:6] + "---" + SEQ[9:]})  # masked codon only
    assert how == "identical" and all(m[c] == c for c in range(len(SEQ)))


def test_column_map_shifted_alignment():
    """The other alignment has an extra codon of gaps: columns are shifted by 3 after it."""
    b = SEQ[:9] + "---" + SEQ[9:]
    m, how = column_map({"R1": SEQ, "R2": SEQ}, {"R1": b, "R2": b})
    assert how == "realigned" and m[0] == 0 and m[8] == 8 and m[9] == 12 and m[len(SEQ) - 1] == len(SEQ) + 2
    allele_b = "CCC" + SEQ[3:9] + "---" + SEQ[9:]          # an allele of the other species, in its own columns
    proj, n_ok = project([allele_b], m, len(SEQ) // 3)
    assert proj[0] == "CCC" + SEQ[3:] and n_ok == len(SEQ) // 3


def test_codon_not_projected_when_the_frame_differs():
    b = SEQ[:10] + "-" + SEQ[10:-2]                        # one-base shift: codons after it are out of frame
    m, _ = column_map({"R": SEQ}, {"R": b})
    proj, n_ok = project([b], m, len(SEQ) // 3)
    assert proj[0][:9] == SEQ[:9] and n_ok < len(SEQ) // 3 and "NNN" in proj[0]


def test_unpaired_run_unchanged_on_the_example(tmp_path):
    """Without paired_with, the example gives exactly the published tables (examples/speltoides/results)."""
    from mktbranch.cli import main
    ex = Path(__file__).resolve().parents[1] / "examples" / "speltoides"
    cfg = yaml.safe_load((ex / "config.yaml").read_text(encoding="utf-8"))
    cfg.update(output_dir=str(tmp_path / "out"), figures=False, n_bootstrap=1000)
    cfg["species"]["speltoides"]["alignments"] = str(ex / "alignments")
    (tmp_path / "config.yaml").write_text(yaml.safe_dump(cfg), encoding="utf-8")
    main(["run", str(tmp_path / "config.yaml")])
    for name in ("genes_speltoides.tsv", "summary.tsv", "sfs_speltoides.tsv", "branch_decomposition_speltoides.tsv"):
        assert (tmp_path / "out" / name).read_text(encoding="utf-8") == (ex / "results" / name).read_text(encoding="utf-8"), name


def test_column_map_same_length_but_shifted_is_not_identical():
    """Gaps at other columns, same length, no base differing: the columns are shifted, not identical."""
    a = "ACG" * 4 + "---" * 4 + "TTT" * 4
    b = "---" * 4 + "ACG" * 4 + "TTT" * 4
    _, how = column_map({"R": a}, {"R": b})
    assert how == "realigned"


def test_ambiguous_pair_key_is_rejected(tmp_path):
    seq = "ATG" + "CTT" * 10
    rec = f">g|ind1|Allele_1\n{seq}\n>g|ind2|Allele_1\n{seq}\n>R|ref\n{seq}\n"
    for name in ("g1_HOG1.fasta", "g2_HOG1.fasta"):
        (tmp_path / name).write_text(rec, encoding="utf-8")
    from mktbranch.cli import split_roles
    sp = {"alignments": str(tmp_path), "pair_key": "(HOG\\d+)", "ignore": ["R"]}
    pop = load_population(sp, F, split_roles)
    recs = [("g|ind1|Allele_1", seq), ("R|ref", seq)]
    proj, _, err = paired_alleles(recs, recs[:1], "x_HOG1.fasta", pop, sp["pair_key"], 0.9)
    assert proj is None and err.startswith("rejected: ambiguous pair key")
