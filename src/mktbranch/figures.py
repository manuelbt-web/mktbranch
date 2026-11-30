"""Figures (matplotlib only), written as PDF and PNG in <results>/figures/.

Figures: branch decomposition, DoS distributions, candidates, Dn/Ds and Pn/Ps, alpha_TG and NI_TG
with CI, volcano plots (-log10 NI vs -log10 p, as in MKado), alpha by polymorphism-frequency class
(in the spirit of MKado's asymptotic plot), UpSet plots between two species (ortholog table).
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
    out.mkdir(exist_ok=True)
    for ext in ("pdf", "png"):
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


def upset_plot(ind, title):
    """Minimal UpSet plot (matplotlib only). ind: DataFrame of boolean set memberships."""
    sets = list(ind.columns)
    combos = ind.value_counts().reset_index(name="n").sort_values("n", ascending=False)
    combos = combos[combos[sets].any(axis=1)].reset_index(drop=True)
    sizes = ind.sum()
    fig = plt.figure(figsize=(max(7, 1.2 + 0.55 * len(combos)), 5.5))
    gs = fig.add_gridspec(2, 2, width_ratios=[1, 3.5], height_ratios=[2.2, 1], wspace=0.02, hspace=0.04)
    ax_bar, ax_dot, ax_size = fig.add_subplot(gs[0, 1]), fig.add_subplot(gs[1, 1]), fig.add_subplot(gs[1, 0])
    x = range(len(combos))
    bars = ax_bar.bar(x, combos["n"], color="#333333", width=0.6)
    ax_bar.bar_label(bars, fontsize=8)
    ax_bar.set_ylabel("Intersection size")
    ax_bar.set_xticks([])
    ax_bar.set_xlim(-0.6, len(combos) - 0.4)
    for s in ("top", "right"):
        ax_bar.spines[s].set_visible(False)
    for i, row in combos.iterrows():
        on = [j for j, s in enumerate(sets) if row[s]]
        ax_dot.scatter([i] * len(sets), range(len(sets)), s=60, color="#dddddd", zorder=1)
        ax_dot.scatter([i] * len(on), on, s=60, color="#333333", zorder=2)
        if len(on) > 1:
            ax_dot.plot([i, i], [min(on), max(on)], color="#333333", lw=2, zorder=2)
    ax_dot.set_yticks(range(len(sets)), sets, fontsize=8)
    ax_dot.yaxis.tick_right()
    ax_dot.set_xticks([])
    ax_dot.set_xlim(-0.6, len(combos) - 0.4)
    ax_dot.set_ylim(-0.6, len(sets) - 0.4)
    ax_dot.invert_yaxis()
    for s in ax_dot.spines.values():
        s.set_visible(False)
    ax_size.barh(range(len(sets)), sizes.values, color="#777777", height=0.5)
    ax_size.set_ylim(-0.6, len(sets) - 0.4)
    ax_size.invert_yaxis()
    ax_size.invert_xaxis()
    ax_size.set_yticks([])
    ax_size.set_xlabel("Set size")
    for i, v in enumerate(sizes.values):
        ax_size.text(v, i, f"{v} ", ha="right", va="center", fontsize=8)
    for s in ("top", "left"):
        ax_size.spines[s].set_visible(False)
    fig.suptitle(title, x=0.01, ha="left", fontsize=10)
    return fig


def upset(g, out, res, orth):
    """orth: dict(file=path, columns={species_key_1: column, species_key_2: column})."""
    (sp1, c1), (sp2, c2) = list(orth["columns"].items())[:2]
    f = str(orth["file"])
    table = pd.read_csv(f, sep="," if f.endswith(".csv") else "\t", dtype=str)
    pairs = table[[c1, c2]].dropna().rename(columns={c1: "g1", c2: "g2"})
    for t in ("MKT", "impMKT"):
        for pset, plab in (("BH", "BH-adjusted p < 0.05"), ("raw", "raw p < 0.05")):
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
            names = {"c2sp_1": f"{species_label(sp1)} {t}, two-species", "cBS_1": f"{species_label(sp1)} {t}, branch-specific",
                     "c2sp_2": f"{species_label(sp2)} {t}, two-species", "cBS_2": f"{species_label(sp2)} {t}, branch-specific"}
            fig = upset_plot(d[list(names)].rename(columns=names).astype(bool),
                             f"{t}: candidate genes shared between {species_label(sp1)} and {species_label(sp2)} ({plab})\n"
                             f"{len(d)} ortholog pairs tested by both tests in both species (union of candidates)")
            name = f"upset_{sp1}_{sp2}_{t}_{pset}"
            _save(fig, out, name)
            d.to_csv(res / f"{name}_pairs.tsv", sep="\t", index=False)
            branch_by_upset(g, out, res, d_all, d, (sp1, sp2), t, plab, name)


def branch_by_upset(g, out, res, d_all, d, sps, t, plab, name):
    """Branch decomposition of the two-species divergence for each UpSet intersection, per species.
    Reference row: all ortholog pairs tested by both tests in both species."""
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
    keys = list(short)
    combos = d[keys].value_counts().reset_index(name="n").sort_values("n", ascending=False)
    groups = [("All tested ortholog pairs (reference)", d_all)]
    for _, c in combos.iterrows():
        sel = d[(d[keys] == c[keys].to_numpy()).all(axis=1)]
        groups.append(("Candidate in: " + " + ".join(short[k] for k in keys if c[k]), sel))
    rows = []
    for lab, sel in groups:
        for k, sp in ((1, sp1), (2, sp2)):
            v = {c: sel[f"{c}_{k}"].sum() for c in cols}
            rows.append(dict(group=lab, n_pairs=len(sel), species=sp, n_differences=sum(v.values()), **v))
    tab = pd.DataFrame(rows)
    tab.to_csv(res / f"{name}_branch_decomposition.tsv", sep="\t", index=False)

    n = len(groups)
    fig = plt.figure(figsize=(13, 1.6 + 0.42 * n))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.3, 4, 4], wspace=0.16)
    ax_dot = fig.add_subplot(gs[0])
    axes = [fig.add_subplot(gs[1], sharey=ax_dot), fig.add_subplot(gs[2], sharey=ax_dot)]
    # dot matrix (same reading as the UpSet plot): filled dot = candidate in that set
    for i, (lab, sel) in enumerate(groups):
        if i == 0:
            ax_dot.text(1.5, 0, "all tested pairs", ha="center", va="center", fontsize=8, fontstyle="italic")
        else:
            c = combos.iloc[i - 1]
            on = [j for j, k in enumerate(keys) if c[k]]
            ax_dot.scatter(range(len(keys)), [i] * len(keys), s=40, color="#dddddd", zorder=1)
            ax_dot.scatter(on, [i] * len(on), s=40, color="#333333", zorder=2)
            if len(on) > 1:
                ax_dot.plot([min(on), max(on)], [i, i], color="#333333", lw=1.5, zorder=2)
        ax_dot.text(-0.7, i, f"{len(sel)}", ha="right", va="center", fontsize=8)
    ax_dot.text(-0.7, -1.0, "pairs", ha="right", va="center", fontsize=8, fontweight="bold")
    ax_dot.set_xticks(range(len(keys)), [short[k] for k in keys], rotation=35, ha="right",
                      rotation_mode="anchor", fontsize=8)
    ax_dot.set_xlim(-0.5, len(keys) - 0.5)
    ax_dot.set_ylim(n - 0.5, -0.5)
    ax_dot.tick_params(left=False, labelleft=False, bottom=False)
    for s in ax_dot.spines.values():
        s.set_visible(False)
    for ax, sp in zip(axes, sps):
        sub = tab[tab.species == sp].reset_index(drop=True)
        left = np.zeros(len(sub))
        for col, lab, color in DECOMP_PARTS:
            pct = np.where(sub.n_differences > 0, 100 * sub[col] / sub.n_differences.replace(0, np.nan), 0)
            ax.barh(range(len(sub)), pct, left=left, color=color, label=lab, height=0.65)
            for i, p in enumerate(pct):
                if p >= 8:
                    ax.text(left[i] + p / 2, i, f"{p:.0f} %", ha="center", va="center", color="white", fontsize=7)
            left += np.nan_to_num(pct)
        for i, n in enumerate(sub.n_differences):
            ax.text(101, i, f"{int(n):,}".replace(",", " "), va="center", fontsize=7, clip_on=False)
        ax.axhline(0.5, color="black", lw=0.8)
        ax.set_xlim(0, 100)
        ax.tick_params(left=False, labelleft=False)
        ax.set_title(f"{species_label(sp)}: two-species differences", fontstyle="italic", fontsize=10, pad=8)
        ax.set_xlabel("% of the fixed differences counted by the two-species test\n"
                      "(number at right: Dn + Ds of the two-species test, summed over the group)", fontsize=8)
    ax_dot.axhline(0.5, color="black", lw=0.8)
    h, lab = axes[0].get_legend_handles_labels()
    _legend_below(fig, h, lab, ncol=3)
    fig.suptitle(f"{t} candidates ({plab}): on which branch did the two-species differences occur?\n"
                 "Rows = UpSet intersections (filled dots: sets where the ortholog pair is a candidate); "
                 "first row = all tested pairs", x=0.01, y=0.99 + 0.6 / n, ha="left", fontsize=10)
    _save(fig, out, f"{name}_branch_decomposition")


def make_all(res, orthologs=None, labels=None):
    """orthologs: list of dict(file, columns); labels: {species key: display name} in configuration order."""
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
        upset(g, out, res, orth)
    print(f"Figures written to {out}")
