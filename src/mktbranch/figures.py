"""Figures (matplotlib only), written as PDF, PNG and SVG in <results>/figures/.

Figures: branch decomposition, DoS distributions, candidates, Dn/Ds and Pn/Ps, alpha_TG and NI_TG
with CI, volcano plots (-log10 NI vs -log10 p, as in MKado), alpha by polymorphism-frequency class
(in the spirit of MKado's asymptotic plot), UpSet plots between two species (ortholog table), alone and
with the branch (or, in paired mode, the lineage) of the fixed differences of each row.
In the UpSet figures, 2sp = two-species test and 3sp = branch-specific (three-species) test.
Legends are always placed outside the plotting areas.
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

TEST_LABELS = {"MKT_2sp": "MKT, two-species", "impMKT_2sp": "impMKT, two-species",
               "MKT_BS": "MKT, branch-specific", "impMKT_BS": "impMKT, branch-specific"}
COLORS = {"MKT_2sp": "#7fb3d5", "impMKT_2sp": "#1b6ca8", "MKT_BS": "#f1948a", "impMKT_BS": "#c0392b"}
LABELS = {}  # species key -> display name (configuration "label")
ORDER = []   # species keys in configuration order


def species_label(name):
    return LABELS.get(name, str(name).replace("_", " "))


def _save(fig, out, name):
    """PDF, PNG and SVG (text kept as text: the SVG can be edited, e.g. converted to shapes in PowerPoint)."""
    out.mkdir(exist_ok=True)
    for ext in ("pdf", "png", "svg"):
        with plt.rc_context({"svg.fonttype": "none"}):
            fig.savefig(out / f"{name}.{ext}", dpi=300, bbox_inches="tight")
    plt.close(fig)


def _bool(s):
    return s.astype(str).str.lower().eq("true")


def _num(s):
    return pd.to_numeric(s, errors="coerce")


def _genes(res):
    frames = []
    for f in sorted(res.glob("genes_*.tsv")):
        d = pd.read_csv(f, sep="\t", dtype=str)
        d["species"] = f.stem.removeprefix("genes_")
        frames.append(d)
    return pd.concat(frames, ignore_index=True)


def _legend_below(fig, handles, labels, ncol=3, x=None):
    """Figure legend placed below everything drawn in the axes (tick labels and axis titles included),
    centred on the panels. Call it after the layout is final (after tight_layout)."""
    fig.canvas.draw()
    inv = fig.transFigure.inverted()
    boxes = [ax.get_tightbbox(fig.canvas.get_renderer()).transformed(inv) for ax in fig.axes if ax.get_visible()]
    if boxes:
        y_below = min(b.y0 for b in boxes) - 0.01
        x_mid = (min(b.x0 for b in boxes) + max(b.x1 for b in boxes)) / 2
    else:
        y_below, x_mid = 0.0, 0.5
    fig.legend(handles, labels, loc="upper center", bbox_to_anchor=(x_mid if x is None else x, y_below),
               ncol=ncol, frameon=False, fontsize=9)


def _panels(n, w=3.4, h=4.2, sharey=False):
    fig, axes = plt.subplots(1, n, figsize=(w * n, h), sharey=sharey, squeeze=False)
    return fig, axes[0]


DECOMP_PARTS = [("decomp_focal_N", "Focal branch, non-synonymous", "#1b6ca8"),
                ("decomp_focal_S", "Focal branch, synonymous", "#7fb3d5"),
                ("decomp_out1_N", "Outgroup-1 branch, non-synonymous", "#c0392b"),
                ("decomp_out1_S", "Outgroup-1 branch, synonymous", "#f1948a"),
                ("decomp_unpol", "Unpolarizable (3 different bases)", "#999999")]


def branch_decomposition(res, out):
    files = sorted(res.glob("branch_decomposition_*.tsv"))
    if not files:
        return
    d = pd.concat([pd.read_csv(f, sep="\t") for f in files], ignore_index=True)
    rank = {k: i for i, k in enumerate(ORDER)}
    d = d.sort_values("species", key=lambda s: s.map(rank).fillna(99)).reset_index(drop=True)
    parts = DECOMP_PARTS
    fig, ax = plt.subplots(figsize=(11, 1.0 + 1.0 * len(d)))
    labels = [f"{species_label(r.species)}"
              + (", " + f"{int(r.n_genes):,}".replace(",", " ") + " genes" if "n_genes" in d and pd.notna(r.n_genes) else "")
              + f"\n(outgroup 1: {species_label(r.outgroup1)}; outgroup 2: {species_label(r.outgroup2)})"
              for r in d.itertuples()]
    left = np.zeros(len(d))
    for col, lab, color in parts:
        pct = (100 * d[col] / d["n_differences"]).to_numpy()
        ax.barh(range(len(d)), pct, left=left, color=color, label=lab, height=0.6)
        for i, (p, n) in enumerate(zip(pct, d[col])):
            if p >= 5:
                ax.text(left[i] + p / 2, i, f"{p:.0f} %\n({n:,})".replace(",", " "), ha="center", va="center",
                        color="white", fontsize=8)
        left += pct
    ax.set_yticks(range(len(d)), labels)
    ax.invert_yaxis()
    ax.set_xlim(0, 100)
    ax.set_xlabel("% of the fixed differences counted by the two-species test")
    ax.set_title("Branch of origin of the two-species divergence (each difference assigned with outgroup 2)\n"
                 "Genes aligned with both outgroups (three-species alignments)", loc="left", fontsize=11)
    h, lab = ax.get_legend_handles_labels()
    _legend_below(fig, h, lab, ncol=3)
    _save(fig, out, "branch_decomposition")


def dos_distributions(g, out, tests):
    species = [s for s in ORDER if s in set(g["species"])]
    fig, axes = _panels(len(species), sharey=True)
    for ax, sp in zip(axes, species):
        data, labs = [], []
        for t in tests:
            sel = g[(g.species == sp) & _bool(g[f"tested_{t}"])]
            if len(sel):
                data.append(_num(sel[f"DoS_{t}"]).dropna())
                labs.append(t)
        if not data:
            ax.set_axis_off()
            continue
        bp = ax.boxplot(data, patch_artist=True, widths=0.6, flierprops=dict(markersize=2))
        for patch, t in zip(bp["boxes"], labs):
            patch.set_facecolor(COLORS[t])
        ax.axhline(0, ls="--", c="grey", lw=0.8)
        ax.set_xticks(range(1, len(labs) + 1), [TEST_LABELS[t] for t in labs], rotation=45, ha="right", fontsize=8)
        ax.set_title(species_label(sp), fontstyle="italic")
    axes[0].set_ylabel("Direction of selection (DoS)")
    fig.suptitle("DoS of the tested genes", x=0.01, y=1.04, ha="left")
    _save(fig, out, "DoS_distributions")


def candidates(sm, out):
    species = [s for s in ORDER if s in set(sm.species)]
    sets = [("n_candidates_raw", "raw p < 0.05", "#bbbbbb"), ("n_candidates_BH", "BH-adjusted p < 0.05", "#1b6ca8"),
            ("n_candidates_bonferroni", "Bonferroni-adjusted p < 0.05", "#0b3d63")]
    fig, axes = _panels(len(species))
    for ax, sp in zip(axes, species):
        d = sm[sm.species == sp].reset_index(drop=True)
        w = 0.27
        for i, (col, lab, color) in enumerate(sets):
            bars = ax.bar([x + (i - 1) * w for x in range(len(d))], d[col], w, color=color, label=lab)
            ax.bar_label(bars, fontsize=6, padding=1)
        ax.set_ylim(0, max(1, d[[c for c, _, _ in sets]].to_numpy().max()) * 1.15)
        ax.set_xticks(range(len(d)), [TEST_LABELS[t] for t in d.test], rotation=45, ha="right", fontsize=8)
        ax.set_title(species_label(sp), fontstyle="italic")
    axes[0].set_ylabel("Candidate genes (DoS > 0)")
    h, lab = axes[0].get_legend_handles_labels()
    _legend_below(fig, h, lab, ncol=3)
    fig.suptitle("Candidate genes per test and p-value correction", x=0.01, y=1.04, ha="left")
    _save(fig, out, "candidates")


def ratios(sm, out):
    d = sm[sm.test.isin(["MKT_2sp", "MKT_BS"])].copy()
    d["Dn/Ds"] = d.total_Dn / d.total_Ds
    d["Pn/Ps"] = d.total_Pn / d.total_Ps
    species = [s for s in ORDER if s in set(d.species)]
    fig, axes = _panels(2, w=5, h=4)
    for ax, ratio in zip(axes, ["Dn/Ds", "Pn/Ps"]):
        for i, t in enumerate(["MKT_2sp", "MKT_BS"]):
            v = [d[(d.species == s) & (d.test == t)][ratio].mean() for s in species]
            ax.bar([x + (i - 0.5) * 0.38 for x in range(len(species))], v, 0.38, color=COLORS[t],
                   label="two-species divergence" if t == "MKT_2sp" else "branch-specific divergence")
        ax.set_xticks(range(len(species)), [species_label(s) for s in species], fontstyle="italic", rotation=30, ha="right")
        ax.set_title(f"{ratio} (sums over genes)")
    h, lab = axes[0].get_legend_handles_labels()
    _legend_below(fig, h, lab, ncol=2)
    _save(fig, out, "ratios")


def alpha_ni_tg(sm, out):
    species = [s for s in ORDER if s in set(sm.species)]
    tests = [t for t in TEST_LABELS if t in set(sm.test)]
    fig, axes = _panels(2, w=5.5, h=1.2 + 0.9 * len(species))
    step = 0.8 / max(1, len(tests))
    for ax, (col, xlab) in zip(axes, [("alpha_TG", "α_TG (1 − NI_TG)"), ("NI_TG", "NI_TG")]):
        for j, t in enumerate(tests):
            for i, sp in enumerate(species):
                r = sm[(sm.species == sp) & (sm.test == t)]
                if r.empty or pd.isna(r[col].iloc[0]):
                    continue
                y = i + (j - (len(tests) - 1) / 2) * step
                v = float(r[col].iloc[0])
                lo, hi = r["alpha_TG_CI_low"].iloc[0], r["alpha_TG_CI_high"].iloc[0]
                if col == "NI_TG" and pd.notna(lo):
                    lo, hi = 1 - hi, 1 - lo  # CI of NI_TG = 1 - CI of alpha_TG
                err = [[v - lo], [hi - v]] if pd.notna(lo) else None
                ax.errorbar(v, y, xerr=err, fmt="o", color=COLORS[t], capsize=3, ms=5,
                            label=TEST_LABELS[t] if i == 0 else None)
        ax.axvline(0 if col == "alpha_TG" else 1, ls="--", c="grey", lw=0.8)
        ax.set_yticks(range(len(species)), [species_label(s) for s in species], fontstyle="italic")
        ax.invert_yaxis()
        ax.set_xlabel(xlab)
    axes[1].set_yticklabels([])
    h, lab = axes[0].get_legend_handles_labels()
    _legend_below(fig, h, lab, ncol=4)
    fig.suptitle("Weighted estimators over all genes (Stoletzki & Eyre-Walker 2011), 95 % bootstrap CI",
                 x=0.01, y=1.04, ha="left")
    _save(fig, out, "alpha_NI_TG")


def volcano(g, out, tests):
    species = [s for s in ORDER if s in set(g["species"])]
    fig, axes = plt.subplots(len(species), len(tests), figsize=(3.2 * len(tests), 2.9 * len(species)), squeeze=False)
    for i, sp in enumerate(species):
        for j, t in enumerate(tests):
            ax = axes[i][j]
            d = g[(g.species == sp) & _bool(g[f"tested_{t}"])]
            ni, p = _num(d[f"NI_{t}"]), _num(d[f"p_{t}"])
            ok = (ni > 0) & p.notna()
            x, y = -np.log10(ni[ok]), -np.log10(p[ok])
            bh = _bool(d[f"candidate_BH_{t}"])[ok]
            raw = _bool(d[f"candidate_raw_{t}"])[ok] & ~bh
            ax.scatter(x[~(bh | raw)], y[~(bh | raw)], s=5, c="#bbbbbb", label="not a candidate")
            ax.scatter(x[raw], y[raw], s=8, c="#f39c12", label="candidate, raw p < 0.05")
            ax.scatter(x[bh], y[bh], s=10, c="#c0392b", label="candidate, BH p < 0.05")
            ax.axhline(-np.log10(0.05), ls="--", c="grey", lw=0.7)
            ax.axvline(0, ls=":", c="grey", lw=0.7)
            if i == 0:
                ax.set_title(TEST_LABELS[t], fontsize=9)
            if j == 0:
                ax.set_ylabel(f"{species_label(sp)}\n−log10(p)", fontsize=9)
            if i == len(species) - 1:
                ax.set_xlabel("−log10(NI)  (> 0: excess of\nnon-synonymous divergence)", fontsize=8)
    fig.suptitle("Volcano plots of the tested genes (genes with NI > 0)", x=0.01, y=1.04, ha="left")
    fig.tight_layout(rect=(0, 0.03, 1, 0.97))
    h, lab = axes[0][0].get_legend_handles_labels()
    _legend_below(fig, h, lab, ncol=3)
    _save(fig, out, "volcano")


def alpha_by_frequency(res, sm, out, n_bins=5):
    species = [s for s in ORDER if (res / f"sfs_{s}.tsv").exists()]
    if not species:
        return
    fig, axes = _panels(len(species), w=3.6, h=3.8, sharey=True)
    edges = np.linspace(0, 0.5, n_bins + 1)
    for ax, sp in zip(axes, species):
        sfs = pd.read_csv(res / f"sfs_{sp}.tsv", sep="\t")
        sfs["bin"] = np.clip(np.digitize(sfs["freq"], edges[1:-1], right=True), 0, n_bins - 1)
        tab = sfs.pivot_table(index="bin", columns="class_", values="n", aggfunc="sum").reindex(range(n_bins)).fillna(0)
        for t in ("MKT_2sp", "MKT_BS"):
            r = sm[(sm.species == sp) & (sm.test == t)]
            if r.empty:
                continue
            dn, ds = float(r.total_Dn.iloc[0]), float(r.total_Ds.iloc[0])
            with np.errstate(divide="ignore", invalid="ignore"):
                a = 1 - (ds / dn) * (tab.get("N", 0) / tab.get("S", np.nan))
            ax.plot((edges[:-1] + edges[1:]) / 2, a, marker="o", color=COLORS[t],
                    label="two-species divergence" if t == "MKT_2sp" else "branch-specific divergence")
        ax.axhline(0, ls="--", c="grey", lw=0.8)
        ax.set_title(species_label(sp), fontstyle="italic")
        ax.set_xlabel("Minor-allele frequency class")
    axes[0].set_ylabel("α(x) = 1 − (Ds/Dn)·(Pn(x)/Ps(x))")
    h, lab = axes[0].get_legend_handles_labels()
    _legend_below(fig, h, lab, ncol=2)
    fig.suptitle("α by polymorphism-frequency class (pooled over genes; folded spectrum)", x=0.01, y=1.04, ha="left")
    _save(fig, out, "alpha_by_frequency")


UPSET_KEYS = ["c2sp_1", "cBS_1", "c2sp_2", "cBS_2"]
SP_COLORS = (("#1f5fa8", "#9cc3e6"), ("#c4620c", "#f5c391"))   # species 1 (blue), species 2 (orange): dark N, light S
_INK, _SOFT, _BAND, _GREY = "#222222", "#666666", "#f2f2f2", "#a6a6a6"


def upset(g, out, res, orth, paired=()):
    """orth: dict(file=path, columns={species_key_1: column, species_key_2: column}).
    paired: collection of frozensets {species_a, species_b} run in paired mode (paired_with)."""
    (sp1, c1), (sp2, c2) = list(orth["columns"].items())[:2]
    f = str(orth["file"])
    table = pd.read_csv(f, sep="," if f.endswith(".csv") else "\t", dtype=str)
    pairs = table[[c1, c2]].dropna().rename(columns={c1: "g1", c2: "g2"})
    is_paired = frozenset((sp1, sp2)) in {frozenset(p) for p in paired}
    for t in ("MKT", "impMKT"):
        for pset, plab in (("BH", "BH-adjusted p < 0.05"), ("raw", "p < 0.05")):
            def pick(sp, k):
                d = g[g.species == sp]
                return pd.DataFrame({
                    f"g{k}": d.gene_id,
                    f"tested_2sp_{k}": _bool(d[f"tested_{t}_2sp"]), f"tested_BS_{k}": _bool(d[f"tested_{t}_BS"]),
                    f"c2sp_{k}": _bool(d[f"candidate_{pset}_{t}_2sp"]), f"cBS_{k}": _bool(d[f"candidate_{pset}_{t}_BS"])})
            d = pairs.merge(pick(sp1, 1), on="g1").merge(pick(sp2, 2), on="g2")
            d_all = d = d[d.tested_2sp_1 & d.tested_BS_1 & d.tested_2sp_2 & d.tested_BS_2]
            d = d[d.c2sp_1 | d.cBS_1 | d.c2sp_2 | d.cBS_2]
            if d.empty:
                continue
            name = f"upset_{sp1}_{sp2}_{t}_{pset}"
            d.to_csv(res / f"{name}_pairs.tsv", sep="\t", index=False)
            tab = upset_decomposition_table(g, d_all, d, (sp1, sp2))
            tab.to_csv(res / f"{name}_branch_decomposition.tsv", sep="\t", index=False)
            _save(draw_upset(tab, (sp1, sp2), t, plab, decomposition=False), out, name)
            _save(draw_upset(tab, (sp1, sp2), t, plab, paired=is_paired), out, f"{name}_branch_decomposition")


def upset_decomposition_table(g, d_all, d, sps):
    """Branch decomposition of the two-species divergence for each UpSet intersection, per species.
    First group: all ortholog pairs tested by both tests in both species. Columns c2sp_1 ... cBS_2: tests in
    which the pairs of the group are candidates."""
    sp1, sp2 = sps
    cols = [c for c, _, _ in DECOMP_PARTS]

    def dec(sp, k):
        x = g[g.species == sp][["gene_id"] + cols].copy()
        x[cols] = x[cols].apply(_num).fillna(0)
        return x.rename(columns={"gene_id": f"g{k}", **{c: f"{c}_{k}" for c in cols}})

    def add(df):
        return df.merge(dec(sp1, 1), on="g1").merge(dec(sp2, 2), on="g2")
    d, d_all = add(d), add(d_all)
    short = {"c2sp_1": f"{species_label(sp1)} 2-species", "cBS_1": f"{species_label(sp1)} branch-specific",
             "c2sp_2": f"{species_label(sp2)} 2-species", "cBS_2": f"{species_label(sp2)} branch-specific"}
    combos = d[UPSET_KEYS].value_counts().reset_index(name="n").sort_values("n", ascending=False, kind="stable")
    groups = [("All tested ortholog pairs (reference)", d_all, {k: False for k in UPSET_KEYS})]
    for _, c in combos.iterrows():
        sel = d[(d[UPSET_KEYS] == c[UPSET_KEYS].to_numpy()).all(axis=1)]
        groups.append(("Candidate in: " + " + ".join(short[k] for k in UPSET_KEYS if c[k]), sel,
                       {k: bool(c[k]) for k in UPSET_KEYS}))
    rows = []
    for lab, sel, mem in groups:
        for k, sp in ((1, sp1), (2, sp2)):
            v = {c: sel[f"{c}_{k}"].sum() for c in cols}
            rows.append(dict(group=lab, n_pairs=len(sel), species=sp, n_differences=sum(v.values()), **v, **mem))
    return pd.DataFrame(rows)


def draw_upset(tab, sps, t="impMKT", plab="p < 0.05", paired=False, decomposition=True, title_a=None, title_b=None,
               subtitles=True):
    """UpSet plot of the candidates of the four tests in two species (A) and, if decomposition, the branch on
    which the fixed differences counted by the two-species test occurred, for each row of A (B).
    tab: table of upset_decomposition_table (also read from <name>_branch_decomposition.tsv).
    paired: the two species are each other's outgroup 1 in paired mode; B is then one bar per row coloured by
    lineage (the whole bar is the two-species divergence, identical in the two species, and each part the
    branch-specific divergence of one species). Otherwise B has one bar per species (focal / outgroup-1 branch).
    title_a, title_b: titles of panels A and B (None: default titles). subtitles: explanatory lines under the
    title of B (False: none, the title of B is moved down)."""
    sp1, sp2 = sps
    groups = list(dict.fromkeys(tab.group))
    t1 = tab[tab.species == sp1].set_index("group").loc[groups]
    t2 = tab[tab.species == sp2].set_index("group").loc[groups]
    if paired and not ((t1.n_differences.values == t2.n_differences.values).all()
                       and (t1.decomp_unpol.values == t2.decomp_unpol.values).all()):
        paired = False                                    # not mirrored: fall back to one bar per species
    mem = [None] + [[bool(t1[k].iloc[i]) for k in UPSET_KEYS] for i in range(1, len(groups))] \
        if all(k in t1 for k in UPSET_KEYS) else [None] + [
            [s in g for s in (f"{species_label(sp1)} 2-species", f"{species_label(sp1)} branch-specific",
                              f"{species_label(sp2)} 2-species", f"{species_label(sp2)} branch-specific")]
            for g in groups[1:]]
    npairs = t1.n_pairs.to_numpy().astype(int)
    sizes = [sum(npairs[i] for i in range(1, len(groups)) if mem[i][j]) for j in range(4)]
    cols = [SP_COLORS[0][0], SP_COLORS[0][0], SP_COLORS[1][0], SP_COLORS[1][0]]
    names = [f"{species_label(sp1)} {t} 2sp", f"{species_label(sp1)} {t} 3sp",
             f"{species_label(sp2)} {t} 2sp", f"{species_label(sp2)} {t} 3sp"]

    n, row = len(groups), 0.34
    width = 3.9 if not decomposition else (11.0 if paired else 12.6)
    top, bottom = 1.75, 1.6
    H = top + row * n + bottom
    fig = plt.figure(figsize=(width, H))

    def box(x, y, w, h):
        return [x / width, y / H, w / width, h / H]

    y0, hm, XM = bottom, row * n, 3.75
    XD = [1.55, 2.15, 2.75, 3.35]
    ylim = (n - 0.5, -0.5)
    ax_m = fig.add_axes(box(0.25, y0, 3.2, hm))
    ax_s = fig.add_axes(box(0.25, y0 + hm + 0.42, 3.2, 0.8))
    # A: dot matrix, number of pairs of each row, test names below
    ax_m.set_xlim(0, XM); ax_m.set_ylim(*ylim); ax_m.axis("off")
    for i in range(n):
        if i and i % 2 == 0:
            ax_m.add_patch(plt.Rectangle((0.1, i - 0.5), XM - 0.1, 1, color=_BAND, zorder=0, lw=0))
        ax_m.text(0.55, i, str(npairs[i]), ha="center", va="center", fontsize=9, weight="bold" if i == 0 else "normal")
        if mem[i] is None:
            ax_m.text(np.mean(XD), i, "all tested pairs", ha="center", va="center", fontsize=8.5, style="italic")
            continue
        on = [j for j in range(4) if mem[i][j]]
        ax_m.scatter(XD, [i] * 4, s=58, color="#dadada", zorder=1, lw=0)
        if len(on) > 1:
            ax_m.plot([XD[min(on)], XD[max(on)]], [i, i], color="#444444", lw=1.6, zorder=2)
        ax_m.scatter([XD[j] for j in on], [i] * len(on), s=58, color=[cols[j] for j in on], zorder=3, lw=0)
    ax_m.plot([0.1, XM - 0.05], [0.5, 0.5], color=_INK, lw=0.8)
    ax_m.text(0.55, -0.62, "gene pairs", ha="center", va="bottom", fontsize=8, color=_SOFT)
    for x, lab, c in zip(XD, names, cols):
        ax_m.text(x + 0.12, n - 0.5 + 0.15, lab, rotation=35, ha="right", va="top", rotation_mode="anchor",
                  fontsize=8, color=c, clip_on=False)
    # A: candidates per test
    ax_s.set_xlim(0, XM)
    bars = ax_s.bar(XD, sizes, color=cols, width=0.36)
    ax_s.bar_label(bars, fontsize=8.5, padding=1)
    ax_s.set_ylim(0, max(max(sizes), 1) * 1.3); ax_s.axis("off")
    ax_s.plot([XD[0] - 0.3, XD[-1] + 0.3], [0, 0], color=_INK, lw=0.8)
    ax_s.text(0.55, 0.45, f"candidate\ngenes\n({plab},\nDoS > 0)", ha="center", va="center", fontsize=7.5,
              color=_SOFT, transform=ax_s.get_xaxis_transform())
    ty = 1 - 0.12 / H
    if not decomposition:
        fig.text(0.1 / width, ty, title_a or "UpSet plot of candidate genes", fontsize=10.5, va="top", weight="bold")
        return fig
    fig.text(0.1 / width, ty, "A", fontsize=14, weight="bold", va="top")
    fig.text(0.42 / width, ty - 0.02 / H, title_a or "UpSet plot of candidate genes", fontsize=10.5, va="top",
             weight="bold")

    # B: branch or lineage of the fixed differences
    def bars_b(ax, parts, total):
        left = np.zeros(n)
        for vals, color, tcol in parts:
            pct = np.where(total > 0, 100 * vals / np.where(total > 0, total, 1), 0)
            ax.barh(range(n), pct, left=left, color=color, height=0.68, edgecolor="white", linewidth=0.7, zorder=2)
            for i, p in enumerate(pct):
                if p >= 9:
                    ax.text(left[i] + p / 2, i, f"{p:.0f}%", ha="center", va="center", color=tcol, fontsize=7.8,
                            zorder=3)
            left += pct
        for i in range(n):
            if i and i % 2 == 0:
                ax.axhspan(i - 0.5, i + 0.5, color=_BAND, zorder=0, lw=0)
            ax.text(103, i, f"{int(total[i]):,}", ha="left", va="center", fontsize=9,
                    weight="bold" if i == 0 else "normal")
        ax.text(103, -0.62, "Dn + Ds", ha="left", va="bottom", fontsize=8, color=_SOFT)
        ax.plot([0, 100], [0.5, 0.5], color=_INK, lw=0.8)
        ax.set_xlim(0, 100); ax.set_ylim(*ylim)
        ax.set_xticks([0, 25, 50, 75, 100], ["0", "25", "50", "75", "100%"], fontsize=8)
        ax.tick_params(left=False, labelleft=False)
        for s in ("top", "right", "left"):
            ax.spines[s].set_visible(False)
        ax.set_xlabel(f"share of the fixed differences counted by the {t} 2sp", fontsize=8.5, labelpad=4)

    xb = 4.05
    if paired:
        ax_b = fig.add_axes(box(xb, y0, 5.9, hm))
        parts = [(t1.decomp_focal_N.to_numpy(), SP_COLORS[0][0], "white"),
                 (t1.decomp_focal_S.to_numpy(), SP_COLORS[0][1], _INK),
                 (t2.decomp_focal_N.to_numpy(), SP_COLORS[1][0], "white"),
                 (t2.decomp_focal_S.to_numpy(), SP_COLORS[1][1], _INK),
                 (t1.decomp_unpol.to_numpy(), _GREY, _INK)]
        bars_b(ax_b, parts, t1.n_differences.to_numpy())
        title = "Lineage where the fixed differences occurred"
        sub = (f"Whole bar: divergence of the {t} 2sp, the same in the two species.\n"
               f"Each coloured part: divergence of the {t} 3sp of one species (blue: {species_label(sp1)}; "
               f"orange: {species_label(sp2)}).")
        handles = [plt.Rectangle((0, 0), 1, 1, color=c) for c in
                   (SP_COLORS[0][0], SP_COLORS[0][1], SP_COLORS[1][0], SP_COLORS[1][1], _GREY)]
        labels = [f"{species_label(sp1)} lineage, non-synonymous", f"{species_label(sp1)} lineage, synonymous",
                  f"{species_label(sp2)} lineage, non-synonymous", f"{species_label(sp2)} lineage, synonymous",
                  "unpolarizable (3 bases)"]
    else:
        for k, (tk, sp) in enumerate(((t1, sp1), (t2, sp2))):
            ax_b = fig.add_axes(box(xb + k * 4.3, y0, 3.55, hm))
            parts = [(tk[c].to_numpy(), col, "white" if c.endswith("_N") or c.endswith("unpol") else _INK)
                     for c, _, col in DECOMP_PARTS]
            bars_b(ax_b, parts, tk.n_differences.to_numpy())
            ax_b.set_title(f"{species_label(sp)} (focal species)", fontsize=9, style="italic", pad=18,
                           color=SP_COLORS[k][0])
        title = "Branch where the fixed differences occurred"
        sub = (f"Whole bar: divergence of the {t} 2sp of the focal species; "
               f"blue part: divergence of its {t} 3sp.")
        handles = [plt.Rectangle((0, 0), 1, 1, color=c) for _, _, c in DECOMP_PARTS]
        labels = [lab for _, lab, _ in DECOMP_PARTS]
    title = title_b or title
    # without subtitles, the title of B moves down (less in unpaired mode: species titles above the bars)
    yb = (y0 + hm + 1.2 - (0 if subtitles else (0.45 if paired else 0.2))) / H
    fig.text((xb - 0.25) / width, yb, "B", fontsize=14, weight="bold", va="top")
    fig.text((xb + 0.07) / width, yb - 0.02 / H, title, fontsize=10.5, va="top", weight="bold")
    if subtitles:
        fig.text((xb + 0.07) / width, (y0 + hm + 0.82) / H, sub, fontsize=8, va="top", color=_SOFT,
                 linespacing=1.45)
    order = [0, 1, 2, 3, 4] if paired else list(range(len(handles)))
    fig.legend([handles[i] for i in order], [labels[i] for i in order], loc="lower left",
               bbox_to_anchor=((xb - 0.1) / width, 0.0), ncol=3, frameon=False, fontsize=7.8, handlelength=1.3,
               columnspacing=1.2)
    return fig


def make_all(res, orthologs=None, labels=None, paired=()):
    """orthologs: list of dict(file, columns); labels: {species key: display name} in configuration order;
    paired: pairs of species run in paired mode (each other's paired_with)."""
    res = Path(res)
    out = res / "figures"
    g = _genes(res)
    LABELS.clear()
    LABELS.update(labels or {})
    ORDER[:] = list(labels) if labels else sorted(g["species"].unique())
    sm = pd.read_csv(res / "summary.tsv", sep="\t")
    tests = [t for t in TEST_LABELS if f"DoS_{t}" in g.columns]
    branch_decomposition(res, out)
    dos_distributions(g, out, tests)
    candidates(sm, out)
    alpha_ni_tg(sm, out)
    volcano(g, out, tests)
    alpha_by_frequency(res, sm, out)
    if (sm.test == "MKT_BS").any():
        ratios(sm, out)
    for orth in orthologs or []:
        upset(g, out, res, orth, paired)
    print(f"Figures written to {out}")
