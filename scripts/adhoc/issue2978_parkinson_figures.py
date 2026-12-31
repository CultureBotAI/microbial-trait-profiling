"""Draw the disease-test and Parkinson's disease profile figures (#2978, 2026-12-31).

Called by issue2978_paper_figures.py, which reads the archived 548-study tables, checks
their SHA-256 and passes them here by file stem. Each function returns one finished figure;
nothing is read or written in this module. Draw inside drawing_style(STYLE).
"""

from __future__ import annotations

import math

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import Normalize
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

TAXON = "pd_condition_taxon_trait_network_condition_taxon_tests"
TRAIT = "pd_condition_taxon_trait_network_condition_trait_tests"
SELECTION = "pd_ecological_reporter_combined_condition_selection"
SUMMARY = "pd_ecological_reporter_combined_condition_trait_summary"
ANNOTATION = "pd_ecological_reporter_combined_taxon_panel"
PD = "Parkinson's disease"
TRAITS = [
    "moderately halophilic",
    "facultative (aerobe or anaerobe)",
    "arsenate reduction",
    "coccus shaped",
    "sphere shaped",
    "cellulose catabolic process",
]
LABELS = [
    "Moderately halophilic",
    "Facultative (aerobe or anaerobe)",
    "Arsenate reduction",
    "Coccus shaped",
    "Sphere shaped",
    "Cellulose breakdown",
]
COMPOSITE = "ecological-reporter composite"
THREE = "three-trait increased-side composite"
INK, GREY, PALE = "#202933", "#495863", "#dce1e4"
BLUE, ORANGE = "#21618b", "#bc500e"
STYLE = {
    "font.family": "DejaVu Sans",
    "font.size": 8,
    "pdf.fonttype": 42,
    "axes.linewidth": 0.65,
    "axes.labelcolor": INK,
    "axes.edgecolor": GREY,
    "text.color": INK,
    "xtick.color": GREY,
    "ytick.color": GREY,
    "xtick.labelsize": 7.5,
    "ytick.labelsize": 7.5,
    "xtick.major.size": 2.5,
    "ytick.major.size": 2.5,
    "axes.spines.right": False,
    "axes.spines.top": False,
}


def require(condition: object, message: str) -> None:
    """Stop when a table no longer holds what the fixed layout of a figure shows."""
    if not bool(condition):
        raise ValueError(message)


def box(fig, x, top, width, height):
    w, h = fig.get_size_inches()
    return fig.add_axes([x / w, 1 - (top + height) / h, width / w, height / h])


def label(fig, x, down, text, **kwargs):
    w, h = fig.get_size_inches()
    return fig.text(x / w, 1 - down / h, text, va=kwargs.pop("va", "center"), **kwargs)


def heading(fig, x, down, letter, title):
    label(fig, x, down, letter, fontsize=11, weight="bold")
    label(fig, x + 0.24, down, title, fontsize=9.5, weight="bold")


def rule(fig, x0, x1, down):
    w, h = fig.get_size_inches()
    fig.add_artist(
        Line2D(
            [x0 / w, x1 / w],
            [1 - down / h] * 2,
            transform=fig.transFigure,
            color=PALE,
            linewidth=0.65,
        )
    )


def tier(q):
    return np.select([q.le(0.05), q.le(0.20)], ["significant", "exploratory"], default="other")


def landscape(ax, frame, effect, support, ranks, xlim, ticks, xlabel):
    rank_groups = {"genus": "o", "species": "^"} if ranks else {None: "o"}
    for threshold, (face, edge, alpha, width) in {
        "other": ("#83949f", "white", 0.65, 0.25),
        "exploratory": ("white", ORANGE, 1, 1.1),
        "significant": (BLUE, INK, 1, 0.6),
    }.items():
        for rank, shape in rank_groups.items():
            rows = frame[frame.tier.eq(threshold)]
            if rank is not None:
                rows = rows[rows.taxonomic_rank.eq(rank)]
            sizes = 0.6 * np.clip(18 + 1.6 * rows[support], 20, 90)
            ax.scatter(
                rows[effect],
                -np.log10(rows.q_value),
                s=sizes,
                marker=shape,
                facecolor=face,
                edgecolor=edge,
                alpha=alpha,
                linewidth=width,
                zorder=3,
            )
    ax.axvline(0, color="#9ea9af", lw=0.55)
    for cutoff, color, pattern in [(0.05, GREY, (4, 2)), (0.20, ORANGE, (1.5, 2))]:
        ax.axhline(-math.log10(cutoff), color=color, lw=0.7, ls=(0, pattern))
    ax.set(xlim=xlim, ylim=(-0.095, 1.94), xticks=ticks, yticks=[0, 0.5, 1, 1.5], xlabel=xlabel)
    ax.set_axisbelow(True)
    ax.grid(axis="y", lw=0.4, color=PALE)
    require(
        sum(len(collection.get_offsets()) for collection in ax.collections) == len(frame),
        "a test landscape did not draw every row",
    )


def disease_tests(tables: dict[str, pd.DataFrame]) -> Figure:
    """Volcano-style panels of single genera and six traits, and the six Parkinson contrasts."""
    raw = tables[TAXON]
    taxa = raw.loc[raw.passes_min_taxon_studies & raw.q_value.notna()].copy()
    traits = tables[TRAIT].copy()
    for tests, expected in [(taxa, 148), (traits, 204)]:
        require(
            len(tests) == expected and tests.q_value.notna().all(),
            "unexpected number of tests or missing q values",
        )
        require(
            tests.bh_family_size.eq(expected).all(), "unexpected Benjamini-Hochberg family size"
        )
        tests["tier"] = tier(tests.q_value)
    require(traits.condition.nunique() == 34, "expected 34 stool diseases")
    require(
        traits.groupby("condition").trait.nunique().eq(6).all(), "expected six traits per disease"
    )
    require(
        taxa.taxonomic_rank.value_counts().to_dict() == {"genus": 133, "species": 15},
        "expected 133 genera and 15 species",
    )
    require(
        np.allclose(
            taxa.directional_difference_fraction,
            (taxa.increased_only_studies - taxa.decreased_only_studies) / taxa.paired_study_count,
        ),
        "taxon effect differs from the reported study counts",
    )
    priority = taxa.loc[taxa.q_value.le(0.20)].sort_values(["q_value", "taxon_name"])
    require(
        list(priority.taxon_name)
        == [
            "Roseburia",
            "Faecalibacterium",
            "Bifidobacterium",
            "Blautia",
        ],
        "expected four genera at q <= 0.20 in this order",
    )
    require(
        priority.condition.eq(PD).all() and priority.taxonomic_rank.eq("genus").all(),
        "the four genera must be Parkinson's disease genera",
    )
    require(
        (priority.q_value <= 0.05).sum() == 1 and traits.q_value.gt(0.20).all(),
        "expected one genus at q <= 0.05 and no trait at q <= 0.20",
    )
    pd_rows = traits.loc[traits.condition.eq(PD)].set_index("trait").loc[TRAITS]
    require(pd_rows.paired_study_count.eq(36).all(), "expected 36 paired Parkinson studies")

    fig = plt.figure(figsize=(6.5, 5.45), facecolor="white")
    heading(fig, 0.08, 0.16, "A", "Disease\u2013taxon tests")
    heading(fig, 3.42, 0.16, "B", "Disease\u2013trait tests")
    label(fig, 0.32, 0.40, "148 eligible pairs · exact McNemar", fontsize=8)
    label(fig, 3.66, 0.40, "204 pairs · Wilcoxon signed-rank", fontsize=8)
    a = box(fig, 0.55, 0.60, 2.52, 1.45)
    b = box(fig, 3.89, 0.60, 2.46, 1.45)
    landscape(
        a,
        taxa,
        "directional_difference_fraction",
        "reported_study_count",
        True,
        (-0.84, 0.84),
        [-0.8, -0.4, 0, 0.4, 0.8],
        "Study fraction (increased \u2212 decreased)",
    )
    landscape(
        b,
        traits,
        "mean_contrast",
        "paired_study_count",
        False,
        (-1.98, 1.98),
        [-1.5, -0.75, 0, 0.75, 1.5],
        "Mean Δz (increased \u2212 decreased)",
    )
    for ax in [a, b]:
        ax.set_ylabel("\u2212log₁₀(global BH q)", labelpad=3)
    for cutoff in [0.05, 0.20]:
        b.text(
            1.93,
            -math.log10(cutoff) + 0.035,
            f"q = {cutoff:.2f}",
            ha="right",
            fontsize=7.5,
            color=GREY if cutoff == 0.05 else ORANGE,
        )

    for i, row in enumerate(priority.itertuples(), 1):
        a.annotate(
            str(i),
            (row.directional_difference_fraction, -np.log10(row.q_value)),
            xytext=((5, 3) if i != 4 else (-8, -1)),
            textcoords="offset points",
            color=INK,
            fontsize=7.5,
            weight="bold",
            zorder=5,
        )
    label(fig, 0.13, 2.61, "Circle: genus   Triangle: species", fontsize=7.5)
    label(fig, 0.13, 2.79, "Area scales with reporting studies.", fontsize=7.5)
    label(fig, 3.45, 2.61, "Area scales with paired studies.", fontsize=7.5)
    label(fig, 3.45, 2.79, "No disease\u2013trait pair had q ≤ 0.20.", fontsize=7.5)
    rule(fig, 0.10, 6.4, 2.94)
    label(
        fig, 0.13, 3.10, "Parkinson\u2019s disease genera in panel A", fontsize=8.2, weight="bold"
    )
    locations = [(0.13, 3.33), (3.45, 3.33), (0.13, 3.55), (3.45, 3.55)]
    for i, (row, (x, down)) in enumerate(zip(priority.itertuples(), locations, strict=True), 1):
        label(fig, x, down, str(i), color=BLUE if i == 1 else ORANGE, weight="bold")
        label(fig, x + 0.19, down, row.taxon_name, style="italic")
        label(fig, x + 1.39, down, f"q = {row.q_value:.3g}")
    rule(fig, 0.10, 6.40, 3.71)
    heading(fig, 0.08, 3.91, "C", "Paired trait contrasts in Parkinson\u2019s disease")
    c = box(fig, 2.27, 4.23, 1.61, 0.92)
    c.axvline(0, color=GREY, lw=0.7)
    for i, effect in enumerate(pd_rows.mean_contrast):
        c.plot([0, effect], [i, i], color="#96a8b1", lw=1.4)
        c.scatter(effect, i, s=20, color=GREY, zorder=3)
    c.set(ylim=(5.5, -0.5), xlim=(-0.8, 0.8), xticks=[-0.6, 0, 0.6], yticks=[])
    c.spines[["left", "top", "right"]].set_visible(False)
    for x, title in [(4.14, "Mean Δz"), (4.99, "Nominal p"), (5.68, "BH q"), (6.22, "n")]:
        label(fig, x, 4.16, title, ha="center", weight="bold", fontsize=7.7)
    for i, (_, row) in enumerate(pd_rows.iterrows()):
        down = 4.23 + (i + 0.5) * 0.92 / 6
        label(fig, 0.13, down, LABELS[i], fontsize=7.8)
        for x, value in [
            (4.14, f"{row.mean_contrast:+.2f}"),
            (4.99, f"{row.p_value:.3g}"),
            (5.68, f"{row.q_value:.3g}"),
            (6.22, str(row.paired_study_count)),
        ]:
            label(fig, x, down, value.replace("-", "\u2212"), ha="center", fontsize=7.8)
    return fig


CODES = {
    "Parkinson's disease": "PD",
    "Colorectal cancer": "CRC",
    "Irritable bowel syndrome": "IBS",
    "Ulcerative colitis": "UC",
    "Atopic eczema": "AE",
    "Breast cancer": "BC",
    "COVID-19": "C19",
    "Chronic kidney disease": "CKD",
    "Gastric cancer": "GC",
    "Gestational diabetes": "GD",
    "HIV infection": "HIV",
    "Polycystic ovary syndrome": "PCOS",
}
SHORT_TRAITS = [
    "Moderately\nhalophilic",
    "Facultative\n(aer./anaer.)",
    "Arsenate\nreduction",
    "Coccus\nshaped",
    "Sphere\nshaped",
    "Cellulose\nbreakdown",
]
# Point offsets in points, fixed to the pinned twelve-condition scatter.
OFFSETS = {
    "PD": (5, 2),
    "CRC": (-6, -3),
    "IBS": (4, 1),
    "UC": (4, 2),
    "AE": (5, 2),
    "BC": (-4, 2),
    "C19": (4, -7),
    "CKD": (4, 3),
    "GC": (4, 4),
    "GD": (4, 4),
    "HIV": (5, -2),
    "PCOS": (-5, 3),
}
CMAP = mpl.colormaps["RdBu_r"]


def matrix_axes(fig, x, top, width, height, rows, columns):
    ax = box(fig, x, top, width, height)
    ax.set(xlim=(-0.5, columns - 0.5), ylim=(rows - 0.5, -0.5), xticks=[], yticks=[])
    ax.set_axis_off()
    return ax


def colheads(fig, x, width, down, names):
    for j, name in enumerate(names):
        label(
            fig,
            x + (j + 0.5) * width / len(names),
            down,
            name,
            ha="center",
            multialignment="center",
            linespacing=1.01,
            fontsize=7.3,
        )


def gradient(fig, x, down, width, extent):
    ax = box(fig, x, down, width, 0.09)
    edges = np.linspace(-extent, extent, 81)
    # The gradient remains a vector mesh, including in the submitted PDF.
    ax.pcolormesh(
        edges,
        [0, 1],
        [(edges[:-1] + edges[1:]) / 2],
        cmap=CMAP,
        vmin=-extent,
        vmax=extent,
        edgecolors="face",
        linewidth=0.25,
        rasterized=False,
    )
    ax.set(xlim=(-extent, extent), ylim=(0, 1), yticks=[], xticks=[])
    ax.spines[:].set_visible(False)
    for frac, value in [(0, -extent), (0.5, 0), (1, extent)]:
        label(
            fig,
            x + frac * width,
            down + 0.17,
            f"{value:.1f}".replace("-", "\u2212"),
            ha="center",
            fontsize=7.5,
        )


def parkinson_profile(tables: dict[str, pd.DataFrame]) -> Figure:
    """Heatmap of 12 stool diseases, summary scatter and Parkinson genus annotations."""
    selection = tables[SELECTION]
    summary = tables[SUMMARY].set_index(["condition", "trait"])
    annotations = tables[ANNOTATION]
    conditions = selection.condition.tolist()
    require(
        len(conditions) == 12 and set(conditions) == set(CODES),
        "the 12 diseases differ from the fixed keys",
    )
    require(
        summary.index.is_unique and not annotations.duplicated(["taxon_id", "trait"]).any(),
        "duplicate rows in the summary or the genus panel",
    )
    heat_traits = [*TRAITS, COMPOSITE]

    def measure(col):
        return summary[col].unstack("trait").loc[conditions, heat_traits]

    effect, support = measure("study_weighted_mean_contrast"), measure("paired_study_count")
    borders = measure("ci_excludes_zero")
    require(not effect.isna().any().any(), "missing trait contrast")
    require(
        (borders == (measure("ci_low").gt(0) | measure("ci_high").lt(0))).all().all(),
        "interval flags differ from the interval limits",
    )
    require(
        support.nunique(axis=1).eq(1).all() and support.min().min() >= 3,
        "paired study counts differ between traits or fall below three",
    )
    require(
        support.loc[PD, TRAITS[0]] == 36 and support.loc["HIV infection", TRAITS[0]] == 13,
        "expected 36 Parkinson and 13 HIV studies",
    )
    require(
        np.array_equal(borders[TRAITS].sum(axis=1), selection.qualifying_significant_trait_count),
        "disease selection differs from the interval flags",
    )
    counts = support.iloc[:, 0]
    cell_x = -effect[TRAITS[-1]]
    three_y = summary.xs(THREE, level="trait").loc[conditions, "study_weighted_mean_contrast"]
    require(
        np.allclose(three_y, effect[TRAITS[:3]].mean(axis=1)),
        "three-trait composite differs from its traits",
    )
    require(
        np.allclose(effect[COMPOSITE], three_y + cell_x),
        "four-trait summary differs from its traits",
    )
    require(
        ((cell_x > 0) & (three_y > 0)).sum() == 10 and cell_x[PD] > 0 and three_y[PD] > 0,
        "expected 10 diseases, Parkinson included, in the upper right",
    )
    # Condition traits tabulated independently for the test figure must agree in these 72 cells.
    tests = tables[TRAIT].pivot(index="condition", columns="trait", values="mean_contrast")
    require(
        np.allclose(effect[TRAITS], tests.loc[conditions, TRAITS]),
        "contrasts differ between the two source tables",
    )
    require(
        len(annotations) == 66 and annotations.taxonomic_rank.eq("genus").all(),
        "expected 66 genus-by-trait cells",
    )
    require(
        annotations.groupby("taxon_id").trait.nunique().eq(6).all(), "expected six traits per genus"
    )
    reported = annotations[annotations.trait_annotated]
    absent = annotations[~annotations.trait_annotated]
    require(
        len(reported) == 25 and len(absent) == 41, "expected 25 annotated and 41 unannotated cells"
    )
    require(
        absent[["direction_log2_ratio", "total_studies"]].isna().all().all(),
        "an unannotated cell carries a reporting direction",
    )
    require(
        np.array_equal(
            reported.total_studies, reported.increased_studies + reported.decreased_studies
        ),
        "total studies differ from increased plus decreased",
    )
    require(
        np.allclose(
            reported.direction_log2_ratio,
            np.log2((reported.increased_studies + 0.5) / (reported.decreased_studies + 0.5)),
        ),
        "log2 ratio differs from the study counts",
    )
    for field in [
        "increased_studies",
        "decreased_studies",
        "total_studies",
        "direction_log2_ratio",
    ]:
        require(
            reported.groupby("taxon_id")[field].nunique().eq(1).all(),
            "reporting counts differ between cells of one genus",
        )

    fig = plt.figure(figsize=(6.5, 7.95), facecolor="white")
    heading(fig, 0.08, 0.15, "A", "Paired trait contrasts across 12 stool diseases")
    label(
        fig,
        0.11,
        0.40,
        "Cells show mean Δz. Dark borders mark descriptive 95% intervals excluding zero.",
        fontsize=7.9,
    )
    heat_left, heat_width, heat_top, heat_height = 2.25, 4.17, 0.87, 1.74
    heat = matrix_axes(fig, heat_left, heat_top, heat_width, heat_height, 12, 7)
    label(fig, 0.11, 0.72, "Key", weight="bold", fontsize=7.5)
    label(fig, 0.59, 0.72, "Disease", weight="bold", fontsize=7.5)
    label(fig, 2.10, 0.72, "n", ha="center", weight="bold", fontsize=7.5)
    colheads(fig, heat_left, heat_width, 0.69, [*SHORT_TRAITS, "Four-trait\nsummary"])
    limit = float(effect.abs().to_numpy().max())
    norm = Normalize(-limit, limit)
    for i, condition in enumerate(conditions):
        y = heat_top + (i + 0.5) * heat_height / len(conditions)
        label(
            fig,
            0.11,
            y,
            CODES[condition],
            fontsize=7.4,
            weight="bold",
            color=ORANGE if condition == PD else GREY,
        )
        label(fig, 0.59, y, condition.replace("'", "\u2019"), fontsize=7.4)
        label(fig, 2.10, y, str(counts[condition]), fontsize=7.5, ha="center")
        for j, trait in enumerate(heat_traits):
            value = effect.at[condition, trait]
            color = CMAP(norm(value))
            heat.add_patch(
                Rectangle(
                    (j - 0.5, i - 0.5), 1, 1, facecolor=color, edgecolor="white", linewidth=0.6
                )
            )
            if borders.at[condition, trait]:
                heat.add_patch(
                    Rectangle(
                        (j - 0.466, i - 0.415),
                        0.932,
                        0.83,
                        fill=False,
                        edgecolor=INK,
                        linewidth=0.85,
                    )
                )
            # Select cell text by contrast with that exact background.
            rgb = np.array(color[:3])
            linear = np.where(rgb <= 0.04045, rgb / 12.92, ((rgb + 0.055) / 1.055) ** 2.4)
            lum = np.dot(linear, [0.2126, 0.7152, 0.0722])
            heat.text(
                j,
                i,
                f"{value:+.2f}".replace("-", "\u2212"),
                ha="center",
                va="center",
                fontsize=7.4,
                color="white" if lum < 0.18 else "black",
            )
    pd_i = conditions.index(PD)
    heat.add_patch(
        Rectangle(
            (-0.509, pd_i - 0.53),
            7.018,
            1.06,
            fill=False,
            edgecolor=ORANGE,
            linewidth=1.3,
            clip_on=False,
        )
    )
    label(
        fig,
        0.11,
        2.78,
        "Four-trait summary = mean of traits 1\u20133 minus cellulose Δz.",
        fontsize=7.6,
    )
    gradient(fig, 5.14, 2.69, 1.09, limit)

    heading(fig, 0.08, 3.15, "B", "Cellulose depletion and the three-trait composite")
    scatter = box(fig, 0.60, 3.41, 4.05, 1.28)
    scatter.axhline(0, color=GREY, lw=0.75)
    scatter.axvline(0, color=GREY, lw=0.75)
    scatter.set(
        xlim=(-0.61, 1.82),
        ylim=(-0.46, 1.12),
        xticks=[-0.5, 0, 0.5, 1, 1.5],
        yticks=[-0.25, 0, 0.25, 0.5, 0.75, 1],
        xlabel="Cellulose depletion (\u2212Δz)",
        ylabel="Three-trait mean Δz",
    )
    scatter.grid(color=PALE, lw=0.45)
    scatter.set_axisbelow(True)

    def size(n):
        return np.clip(24 + 2.2 * n, 30, 135) * 0.56

    for condition in conditions:
        code = CODES[condition]
        x, y = cell_x[condition], three_y[condition]
        scatter.scatter(
            x,
            y,
            s=size(counts[condition]),
            color=ORANGE if condition == PD else "#9cabb3",
            edgecolor=INK if condition == PD else "white",
            linewidth=0.65,
            zorder=3,
        )
        dx, dy = OFFSETS[code]
        scatter.annotate(
            code,
            (x, y),
            xytext=(dx, dy),
            textcoords="offset points",
            fontsize=7.3,
            color=ORANGE if condition == PD else INK,
            ha="left" if dx >= 0 else "right",
            va="bottom" if dy >= 0 else "top",
            weight="bold" if condition == PD else "normal",
        )
    label(fig, 4.92, 3.54, "Point area", weight="bold")
    label(fig, 4.92, 3.74, "Paired studies", fontsize=7.6)
    key = box(fig, 4.92, 3.90, 1.15, 0.35)
    key.set(xlim=(-0.45, 2.45), ylim=(-0.5, 0.5))
    key.set_axis_off()
    for j, n in enumerate([3, 12, 36]):
        key.scatter(j, 0, s=size(n), color="#9cabb3", linewidth=0.5, edgecolor=GREY)
        label(fig, 4.92 + (j + 0.45) / 2.9 * 1.15, 4.32, str(n), ha="center", fontsize=7.5)

    heading(
        fig,
        0.08,
        5.23,
        "C",
        "Trait annotations and reporting direction in Parkinson\u2019s disease",
    )
    label(
        fig,
        0.11,
        5.49,
        "Circle = KG-Microbe annotation. Area scales with total reports. \u00d7 = unannotated.",
        fontsize=7.8,
    )
    taxa = annotations.taxon_id.drop_duplicates().tolist()
    require(len(taxa) == 11, "expected 11 genera")
    taxa_left, taxa_width, taxa_top, taxa_height = 2.45, 3.97, 6.03, 1.54
    grid = matrix_axes(fig, taxa_left, taxa_top, taxa_width, taxa_height, 11, 6)
    colheads(fig, taxa_left, taxa_width, 5.82, SHORT_TRAITS)
    label(fig, 0.11, 5.83, "Genus", weight="bold", fontsize=7.5)
    for x, title in [(1.33, "Inc."), (1.73, "Dec."), (2.18, "log₂\nratio")]:
        label(fig, x, 5.82, title, ha="center", fontsize=7.5, weight="bold", linespacing=1.02)
    for j in range(7):
        grid.axvline(j - 0.5, color=PALE, lw=0.45, zorder=0)
    for i in range(12):
        grid.axhline(i - 0.5, color=PALE, lw=0.45, zorder=0)
    extent = reported.direction_log2_ratio.abs().max()
    for i, taxon in enumerate(taxa):
        rows = annotations.loc[annotations.taxon_id.eq(taxon)].set_index("trait").loc[TRAITS]
        row = rows[rows.trait_annotated].iloc[0]
        y = taxa_top + (i + 0.5) * taxa_height / len(taxa)
        label(fig, 0.11, y, row.taxon_name, fontstyle="italic", fontsize=7.5)
        for x, n in [
            (1.33, int(row.increased_studies)),
            (1.73, int(row.decreased_studies)),
            (2.18, f"{row.direction_log2_ratio:+.2f}".replace("-", "\u2212")),
        ]:
            label(fig, x, y, str(n), ha="center", fontsize=7.5)
        for j, cell in enumerate(rows.itertuples()):
            if cell.trait_annotated:
                grid.scatter(
                    j,
                    i,
                    s=0.46 * np.clip(22 + 6.5 * cell.total_studies, 28, 140),
                    facecolor=CMAP((cell.direction_log2_ratio + extent) / (2 * extent)),
                    edgecolor=INK,
                    linewidth=0.32,
                    zorder=3,
                )
            else:
                grid.scatter(j, i, marker="x", s=12, color="#77858e", linewidth=0.55)
    label(
        fig,
        0.11,
        7.77,
        "Color = log₂[(increased studies + 0.5) / (decreased studies + 0.5)].",
        fontsize=7.6,
    )
    gradient(fig, 5.14, 7.64, 1.09, extent)
    return fig
