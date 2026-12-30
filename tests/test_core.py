import pytest

from mktbranch.core import Filters, impmkt_correction, process_gene
from mktbranch.stats import bh, gene_stats, tg

PAD = "ATG"
F = Filters(min_called_alleles=1, max_missing_site=1.0, tolerance_zone=0)


def run(alleles, b, o=None, flt=F):
    al = [(f"g|sp|ind{i}|Allele_1|CDS", PAD + s + PAD) for i, s in enumerate(alleles)]
    if len(al) == 1:  # process_gene needs >= 2 alleles: duplicate the single haplotype
        al.append(("g|sp|indX|Allele_1|CDS", al[0][1]))
    r, sfs = process_gene(al, PAD + b + PAD, (PAD + o + PAD) if o else None, flt)
    return r, sfs


@pytest.mark.parametrize("name,al,b,o,exp", [
    ("single synonymous", ["CTC"], "CTT", "CTT", (0, 1, 0)),
    ("single non-synonymous", ["ATT"], "CTT", "CTT", (1, 0, 0)),
    ("change on outgroup 2", ["CTT"], "CTT", "CTC", (0, 0, 0)),
    ("change on outgroup 1", ["CTT"], "CTC", "CTT", (0, 0, 0)),
    ("CTC/TTC/TTG", ["TTG"], "TTC", "CTC", (1, 0, 0)),
    ("CGG/CAG/AAG", ["CGG"], "CAG", "AAG", (1, 0, 0)),
    ("3 bases at one position", ["CTA"], "CTC", "CTT", (0, 0, 1)),
    ("polymorphic position excluded", ["CTC", "CTT"], "CTT", "CTA", (0, 0, 0)),
    ("polymorphic pos3, fixed pos1", ["ATC", "ATT"], "CTC", "CTC", (1, 0, 0)),
    ("gap in outgroup 1", ["CTC"], "---", "CTT", (0, 0, 0)),
    ("N in outgroup 2", ["CTC"], "CTT", "CTN", (0, 0, 0)),
    ("N in one allele", ["CTC", "CTN"], "CTT", "CTT", (0, 1, 0)),
    ("2 changes on focal branch (max S)", ["ATG"], "CTT", "CTT", (1, 1, 0)),
])
def test_branch_option_d(name, al, b, o, exp):
    r, _ = run(al, b, o)
    assert (r.get("Dn_BS", 0), r.get("Ds_BS", 0), r.get("n_unpolarized_positions", 0)) == exp


def test_2sp_bioplusplus_bug_corrected():
    # CAC polymorphic at position 3 vs outgroup GAG: Bio++ gives 1 N and -1 S; correct is 1 N, 0 S
    r, _ = run(["CAC", "CAT"], "GAG")
    assert (r.get("Dn_2sp", 0), r.get("Ds_2sp", 0)) == (1, 0)


def test_2sp_counts_both_branches():
    # outgroup-branch change (A = O) is counted by the 2sp test, not by the branch test
    r, _ = run(["CTT"], "CTC", "CTT")
    assert (r.get("Ds_2sp", 0), r.get("Ds_BS", 0)) == (1, 0)
    assert r["decomp_out1_S"] == 1


def test_polymorphism_biallelic_only():
    r, sfs = run(["CTT", "CTC", "CTA"], "CTT")          # tri-allelic position: excluded
    assert r.get("Ps", 0) == 0 and r["n_poly_codons_excluded"] == 1
    # a codon excluded from P is excluded from D too: fixed difference at position 1 not counted
    r, _ = run(["ATT", "ATC", "ATA"], "CTT", "CTT")
    assert (r["Dn_2sp"], r["Dn_BS"], r["n_poly_codons_excluded"]) == (0, 0, 1)
    r, sfs = run(["CTT", "CTT", "CTC"], "CTT", "CTT")  # bi-allelic synonymous, derived C at 1/3
    assert r["Ps"] == 1 and sfs == [("S", 1, 1, 3)]


def _flt(rule):
    return Filters(min_called_alleles=1, max_missing_site=1.0, tolerance_zone=0, poly_count=rule)


@pytest.mark.parametrize("rule,exp", [("dnds", (1, 1)), ("position", (2, 0)), ("egglib", (0, 0))])
def test_polymorphism_two_positions_rules(rule, exp):
    # 10 x AAA (Lys) and 6 x ACC (Thr): positions 2 and 3 polymorphic
    r, _ = run(["AAA"] * 10 + ["ACC"] * 6, "AAA", flt=_flt(rule))
    assert (r["Pn"], r["Ps"]) == exp


def test_polymorphism_single_position_same_for_all_rules():
    for rule in ("dnds", "position", "egglib"):
        r, _ = run(["CTT", "CTT", "ATT"], "CTT", flt=_flt(rule))
        assert (r["Pn"], r["Ps"]) == (1, 0)


def test_stops():
    r, _ = run(["CTC", "TAA"], "CTT", "CTT")     # internal stop in an allele: allele ignored
    assert r["status"] == "OK" and r.get("Ds_BS", 0) == 1
    r, _ = run(["CTC"], "TAA", "CTT")            # internal stop in outgroup 1: gene rejected
    assert r["status"].startswith("rejected")


def test_missing_site_filter():
    flt = Filters(min_called_alleles=1, max_missing_site=0.30, tolerance_zone=0)
    r, _ = run(["CTC", "NNN", "NNN"], "CTT", "CTT", flt=flt)   # 2/3 alleles missing -> codon masked
    assert r.get("Ds_BS", 0) == 0 and r["n_codons_masked"] >= 1


def test_stats():
    s = gene_stats(10, 20, 8, 4)
    assert s["tested"] and abs(s["DoS"] - (8 / 12 - 10 / 30)) < 1e-12 and abs(s["alpha"] - (1 - 4 * 10 / (8 * 20))) < 1e-12
    assert gene_stats(0, 5, 1, 1)["tested"] is False
    assert bh([0.01, 0.04, 0.03]) == pytest.approx([0.03, 0.04, 0.04])
    t = tg([(1, 2, 3, 4), (2, 2, 2, 2)], n_boot=10)
    assert t["n_genes_TG"] == 2 and abs(t["NI_TG"] - ((4 * 1 / 6 + 2 * 2 / 4) / (2 * 3 / 6 + 2 * 2 / 4))) < 1e-12


def test_impmkt_correction():
    sfs = [("N", 1, 1, 10)] * 4 + [("S", 1, 1, 10)] * 2 + [("N", 5, 5, 10)] * 1 + [("S", 5, 5, 10)] * 2
    s = impmkt_correction(5, sfs, 0.15)
    assert s["deleterious"] == pytest.approx(4 - 0.5 * 2) and s["PnNeutral"] == 2


def test_roles_generic_species_and_headers():
    """Any species / outgroup names; regex matching; gene id from the file name."""
    from mktbranch.cli import split_roles
    recs = [("Homo_sapiens_ind1_a", "ATGCTC"), ("Homo_sapiens_ind1_b", "ATGCTT"),
            ("Pan_troglodytes_ref", "ATGCTT"), ("Gorilla_gorilla_ref", "ATGCTT")]
    sp = {"match": "regex", "outgroup1": "^Pan_", "outgroup2": "^Gorilla_", "gene_id": "filename"}
    gid, al, o1, o2 = split_roles(recs, sp, "BRCA2.fasta")
    assert gid == "BRCA2" and len(al) == 2 and o1 == "ATGCTT" and o2 == "ATGCTT"
    sp_prefix = {"outgroup1": "Pan", "separator": "_"}
    gid, al, o1, o2 = split_roles(recs, sp_prefix, "x.fasta")
    assert gid == "Homo" and len(al) == 3 and o2 is None
    with pytest.raises(ValueError):
        split_roles(recs, {"outgroup1": "Mus"}, "x.fasta")


def test_serine_two_changes_are_non_synonymous():
    """TCT <-> AGT: both orders pass through Thr or Cys, so 2 non-synonymous steps (Bio++ says 2 S)."""
    from mktbranch.codon import classify_change
    assert classify_change("TCT", "AGT") == (2, 0) and classify_change("AGC", "TCC") == (2, 0)
    assert classify_change("CTT", "TTA") == (0, 2)   # Leu -> Leu through CTA (Leu): 2 synonymous steps


def test_the_two_fewest_n_rules_agree_on_all_codon_pairs():
    """min_n_path (SFS) and classify_change (P and D) implement the same rule."""
    from itertools import product
    from mktbranch.codon import GENETIC_CODE, classify_change, is_stop
    from mktbranch.core import min_n_path
    cod = [c for c in GENETIC_CODE if not is_stop(c)]
    for a, b in product(cod, cod):
        if a != b:
            assert sum(t == "N" for t, _ in min_n_path(a, b)) == classify_change(a, b)[0], (a, b)


def test_2sp_stop_codon_is_counted():
    # focal TGG/CGG (position 1 polymorphic, excluded), outgroup CAG: fixed differences give TAG (stop)
    r, _ = run(["TGG", "TGG", "CGG"], "CAG")
    assert r["n_codons_2sp_stop"] == 1 and (r["Dn_2sp"], r["Ds_2sp"]) == (0, 0)


def test_outgroup1_is_required(tmp_path):
    from mktbranch.cli import run_species
    with pytest.raises(SystemExit, match="outgroup1"):
        run_species("sp", {"alignments": str(tmp_path)}, {}, tmp_path, "folded", 10)
