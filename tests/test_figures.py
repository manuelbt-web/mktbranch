"""UpSet figure with the branch (or lineage) of the fixed differences: layout in paired and unpaired mode."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402

from mktbranch.figures import UPSET_KEYS, draw_upset  # noqa: E402


def _tab(mirror=True):
    """Two groups (all pairs, pairs candidate in the two-species test of both species), two species."""
    rows = []
    for g, npairs, mem in (("All tested ortholog pairs (reference)", 10, (0, 0, 0, 0)),
                           ("Candidate in: a 2-species + b 2-species", 2, (1, 0, 1, 0))):
        a = dict(decomp_focal_N=5, decomp_focal_S=10, decomp_out1_N=3, decomp_out1_S=6, decomp_unpol=1)
        b = dict(decomp_focal_N=3, decomp_focal_S=6, decomp_out1_N=5, decomp_out1_S=10, decomp_unpol=1)
        if not mirror:
            b["decomp_out1_S"] = 20
        for sp, v in (("a", a), ("b", b)):
            rows.append(dict(group=g, n_pairs=npairs, species=sp, n_differences=sum(v.values()), **v,
                             **{k: bool(m) for k, m in zip(UPSET_KEYS, mem)}))
    return pd.DataFrame(rows)


def test_paired_one_bar_per_row():
    fig = draw_upset(_tab(), ("a", "b"), paired=True)
    assert len(fig.axes) == 3                     # matrix, candidates per test, one lineage panel
    plt.close(fig)


def test_unpaired_one_panel_per_species():
    fig = draw_upset(_tab(), ("a", "b"), paired=False)
    assert len(fig.axes) == 4                     # matrix, candidates per test, one panel per species
    plt.close(fig)


def test_paired_but_not_mirrored_falls_back():
    fig = draw_upset(_tab(mirror=False), ("a", "b"), paired=True)
    assert len(fig.axes) == 4
    plt.close(fig)


def test_upset_alone_and_set_sizes():
    fig = draw_upset(_tab(), ("a", "b"), decomposition=False)
    assert len(fig.axes) == 2
    heights = [p.get_height() for p in fig.axes[1].patches]
    assert heights == [2, 0, 2, 0]                # candidates per test, from the rows of the matrix
    plt.close(fig)


def test_custom_titles_without_subtitles():
    fig = draw_upset(_tab(), ("a", "b"), paired=True, title_a="Title A", title_b="Title B", subtitles=False)
    texts = [t.get_text() for t in fig.texts]
    assert "Title A" in texts and "Title B" in texts
    assert not any(t.startswith("Whole bar") for t in texts)
    assert fig.axes[2].get_xlabel() == "share of the fixed differences counted by the impMKT 2sp"
    plt.close(fig)
