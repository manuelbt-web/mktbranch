"""mktbranch command line.

  mktbranch run config.yaml        compute all tables (one set per species), then figures if enabled
  mktbranch figures config.yaml    redraw the figures from existing tables
"""
import argparse
import csv
import hashlib
import json
import platform
import re
import statistics
from datetime import datetime, timezone
from pathlib import Path

import yaml

from . import __version__
from .codon import read_alignments
from .core import POLY_RULES, Filters, impmkt_correction, process_gene
from .pairing import load_population, paired_alleles
from .stats import bh, bonferroni, gene_stats, tg

TESTS = [  # name, divergence keys, polymorphism used for Pn
    ("MKT_2sp", ("Dn_2sp", "Ds_2sp"), "Pn"),
    ("impMKT_2sp", ("Dn_2sp", "Ds_2sp"), "PnNeutral"),
    ("MKT_BS", ("Dn_BS", "Ds_BS"), "Pn"),
    ("impMKT_BS", ("Dn_BS", "Ds_BS"), "PnNeutral"),
]


def split_roles(records, sp, fname=""):
    """Assign sequence roles from the configuration; raises ValueError on any ambiguity.

    Species options (all optional except outgroup1):
      match: "prefix" (default) - a record matches NAME if its header starts with NAME + separator
             "regex"            - outgroup1 / outgroup2 / ignore are regular expressions searched in the header
      separator: field separator of the headers (default "|")
      gene_id: "header" (default, first field of the first focal allele header) or "filename"
    """
    sep = sp.get("separator", "|")
    if sp.get("match", "prefix") == "regex":
        def is_(h, pat):
            return re.search(pat, h) is not None
    else:
        def is_(h, name):
            return h.split(sep)[0] == name
    roles = {}
    for key in ("outgroup1", "outgroup2"):
        if sp.get(key):
            hit = [s for h, s in records if is_(h, sp[key])]
            if len(hit) != 1:
                raise ValueError(f"{key} '{sp[key]}' matches {len(hit)} sequences (expected 1)")
            roles[key] = hit[0]
    skip = [p for p in (sp.get("outgroup1"), sp.get("outgroup2"), *sp.get("ignore", [])) if p]
    alleles = [(h, s) for h, s in records if not any(is_(h, p) for p in skip)]
    if len(alleles) < 2:
        raise ValueError(f"only {len(alleles)} focal allele(s)")
    lens = {len(s) for _, s in records}
    if len(lens) != 1 or lens.pop() % 3:
        raise ValueError("sequences are not aligned or their length is not a multiple of 3")
    gene_id = Path(fname).stem if sp.get("gene_id") == "filename" else alleles[0][0].split(sep)[0]
    return gene_id, alleles, roles.get("outgroup1"), roles.get("outgroup2")


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def write_tsv(path, rows):
    if not rows:
        return
    keys = list(dict.fromkeys(k for r in rows for k in r))
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, keys, delimiter="\t", restval="NA")
        w.writeheader()
        for r in rows:
            w.writerow({k: ("NA" if v is None else (f"{v:.6g}" if isinstance(v, float) else v)) for k, v in r.items()})


def paired_population(spname, sp, flt_base, all_species):
    """Paired mode (`paired_with`): prepared alleles of the outgroup-1 species and its filters."""
    other_name = sp["paired_with"]
    if not all_species or other_name not in all_species:
        raise ValueError(f"[{spname}] paired_with: '{other_name}' is not a species of the configuration")
    if not sp.get("pair_key"):
        raise ValueError(f"[{spname}] paired_with needs pair_key (regular expression matching the two species' files)")
    other = dict(all_species[other_name])
    other.setdefault("pair_key", sp["pair_key"])
    flt1 = Filters(**{**flt_base, **other.get("filters", {})})
    pop = load_population(other, flt1, split_roles)
    print(f"[{spname}] paired with {other_name}: {len(pop)} alignments of {other_name} read")
    return pop, flt1


def run_species(spname, sp, flt_base, out, sfs_mode, n_boot, all_species=None):
    if not sp.get("outgroup1"):
        raise SystemExit(f"[{spname}] outgroup1 is missing in the configuration (required)")
    flt = Filters(**{**flt_base, **sp.get("filters", {})})
    genes, sfs_pool, decomp = [], {}, {}
    pop = flt1 = None
    if sp.get("paired_with"):
        pop, flt1 = paired_population(spname, sp, flt_base, all_species)
    for fname, records in read_alignments(sp["alignments"]):
        try:
            gid, alleles, o1, o2 = split_roles(records, sp, fname)
        except ValueError as e:
            genes.append(dict(file=fname, status=f"skipped: {e}")); continue
        proj, info = None, {}
        if pop is not None:
            proj, info, err = paired_alleles(records, alleles, fname, pop, sp["pair_key"],
                                             sp.get("pair_min_mapped", 0.9), sp.get("separator", "|"))
            if err:
                genes.append(dict(gene_id=gid, file=fname, status=err, **info)); continue
        r, sfs = process_gene(alleles, o1, o2, flt, gene=gid, pop1=proj, flt1=flt1)
        r = {"gene_id": gid, "file": fname, **r, **info}
        for mode in ("folded", "unfolded"):
            s = impmkt_correction(r.get("Pn", 0), sfs, flt.freq_cutoff, mode)
            r[f"PnNeutral_{mode}"] = s["PnNeutral"]; r[f"deleterious_{mode}"] = s["deleterious"]
        r["PnNeutral"] = r[f"PnNeutral_{sfs_mode}"]
        for cls, minor, der, n in sfs:
            key = (cls, round(minor / n, 3)); sfs_pool[key] = sfs_pool.get(key, 0) + 1
        for k in [k for k in r if k.startswith("decomp_")]:
            decomp[k] = decomp.get(k, 0) + r[k]
        genes.append(r)
    ok = [g for g in genes if g.get("status") == "OK"]
    summary = []
    for test, (dk, sk), pnk in TESTS:
        if test.endswith("_BS") and not sp.get("outgroup2"):
            continue
        for g in ok:
            st = gene_stats(g.get(pnk), g.get("Ps", 0), g.get(dk, 0), g.get(sk, 0))
            for k, v in st.items():
                g[f"{k}_{test}"] = v
        tested = [g for g in ok if g[f"tested_{test}"]]
        for name, fn in (("BH", bh), ("bonferroni", bonferroni)):
            for g, q in zip(tested, fn([g[f"p_{test}"] for g in tested])):
                g[f"p_{name}_{test}"] = q
        for g in ok:
            pos = g[f"tested_{test}"] and g[f"DoS_{test}"] is not None and g[f"DoS_{test}"] > 0
            g[f"candidate_raw_{test}"] = bool(pos and g[f"p_{test}"] < 0.05)
            g[f"candidate_BH_{test}"] = bool(pos and g.get(f"p_BH_{test}", 1) < 0.05)
            g[f"candidate_bonferroni_{test}"] = bool(pos and g.get(f"p_bonferroni_{test}", 1) < 0.05)
        dos = [g[f"DoS_{test}"] for g in tested]
        defined = [g for g in ok if g.get(pnk) is not None]  # PnNeutral undefined -> gene left out of totals
        pooled = tg([(g.get(pnk), g.get("Ps", 0), g.get(dk, 0), g.get(sk, 0)) for g in ok], n_boot)
        summary.append(dict(species=spname, test=test, n_genes_ok=len(ok), n_tested=len(tested),
                            n_candidates_raw=sum(g[f"candidate_raw_{test}"] for g in ok),
                            n_candidates_BH=sum(g[f"candidate_BH_{test}"] for g in ok),
                            n_candidates_bonferroni=sum(g[f"candidate_bonferroni_{test}"] for g in ok),
                            median_DoS=float(statistics.median(dos)) if dos else None,
                            n_genes_in_totals=len(defined),
                            total_Pn=sum(g[pnk] for g in defined), total_Ps=sum(g.get("Ps", 0) for g in defined),
                            total_Dn=sum(g.get(dk, 0) for g in defined), total_Ds=sum(g.get(sk, 0) for g in defined),
                            **pooled))
    write_tsv(out / f"genes_{spname}.tsv", genes)
    write_tsv(out / f"sfs_{spname}.tsv", [dict(species=spname, class_=c, freq=f, n=n) for (c, f), n in sorted(sfs_pool.items())])
    tot = sum(decomp.values())
    if sp.get("outgroup2") and tot > 0:  # decomposition needs outgroup 2
        write_tsv(out / f"branch_decomposition_{spname}.tsv",
                  [dict(species=spname, outgroup1=sp.get("outgroup1"), outgroup2=sp.get("outgroup2"),
                        n_genes=len(ok), n_differences=tot, **decomp,
                        pct_focal=100 * (decomp.get("decomp_focal_N", 0) + decomp.get("decomp_focal_S", 0)) / tot,
                        pct_outgroup1=100 * (decomp.get("decomp_out1_N", 0) + decomp.get("decomp_out1_S", 0)) / tot,
                        pct_unpolarized=100 * decomp.get("decomp_unpol", 0) / tot)])
    n_skip = sum(1 for g in genes if g.get("status") != "OK")
    print(f"[{spname}] {len(genes)} genes read: {len(ok)} analysed, {n_skip} skipped or rejected "
          f"(polymorphism rule: {POLY_RULES[flt.poly_count]})")
    return summary


def main(argv=None):
    ap = argparse.ArgumentParser(prog="mktbranch", description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("command", choices=["run", "figures"])
    ap.add_argument("config")
    a = ap.parse_args(argv)
    cfgp = Path(a.config)
    cfg = yaml.safe_load(cfgp.read_text(encoding="utf-8"))
    out = (cfgp.parent / cfg.get("output_dir", "results")).resolve()
    out.mkdir(parents=True, exist_ok=True)
    if a.command == "run":
        summary = []
        species = {n: {**s, "alignments": str((cfgp.parent / s["alignments"]).resolve())}
                   for n, s in cfg["species"].items()}
        for spname, sp in species.items():
            summary += run_species(spname, sp, cfg.get("filters", {}), out,
                                   cfg.get("sfs_mode", "folded"), cfg.get("n_bootstrap", 1000), species)
        write_tsv(out / "summary.tsv", summary)
        manifest = dict(tool="mktbranch", version=__version__, python=platform.python_version(),
                        date=datetime.now(timezone.utc).isoformat(), config=cfg,
                        inputs={n: dict(path=str((cfgp.parent / s["alignments"]).resolve()),
                                        sha256=sha256(cfgp.parent / s["alignments"]))
                                for n, s in cfg["species"].items() if Path(cfgp.parent / s["alignments"]).is_file()})
        (out / "run_manifest.json").write_text(json.dumps(manifest, indent=2, default=str), encoding="utf-8")
    if a.command == "figures" or cfg.get("figures", False):
        from .figures import make_all
        orth = cfg.get("orthologs") or []
        orth = [orth] if isinstance(orth, dict) else orth
        orth = [dict(file=(cfgp.parent / o["file"]).resolve(), columns=o["columns"]) for o in orth]
        labels = {k: v.get("label", k) for k, v in cfg["species"].items()}
        paired = [frozenset((k, v["paired_with"])) for k, v in cfg["species"].items()
                  if v.get("paired_with") and cfg["species"].get(v["paired_with"], {}).get("paired_with") == k]
        make_all(out, orth, labels, paired)


if __name__ == "__main__":
    main()
