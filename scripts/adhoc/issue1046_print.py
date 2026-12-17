"""Prepare separate journal copies of Figures 3, 5 and S5 (#1046, 2026-12-16).

Read the five pinned archived tables. Write one vector PDF, one 600 dpi PNG
and a receipt to a fresh directory for the requested figure (#2941-2944).
"""

from __future__ import annotations

import argparse
import hashlib
import io
import json
from pathlib import Path

import issue1046_generate_manuscript_ncasm_figures as panels
import issue1046_generate_slide36_figure as recurrence
import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from issue1047_cohort_enrichment_ledger import verified_bytes
from matplotlib.figure import Figure
from matplotlib.text import Annotation

# SHA-256 of each archived TSV as stored, including its original line endings.
TABLES = {
    "slide36_3221_taxa_study_recurrence.tsv": (
        # pragma: allowlist nextline secret
        "0144ef8c6c70e86e403d0487c5e13b2547c349dff599e63b3d5d20cccfc61361"
    ),
    "slide36_rank_singleton_summary.tsv": (
        # pragma: allowlist nextline secret
        "55b060576fc081b35a4807bedf91c62721b9e02b5d89cd4d69e32f852ef1d3c5"
    ),
    "slide40_342_union_traits_summary.tsv": (
        # pragma: allowlist nextline secret
        "79c5ce5ebe40c533f219d77deff850fe78c13d9ff1f3b9414ad553ffda11f525"
    ),
    "stool_6groups_9traits_548.tsv": (
        # pragma: allowlist nextline secret
        "7305ad8d5c17455e1fa0107da704e3884ff399d601c86dc00fb9321f88afc831"
    ),
    "stool_7diseases_9traits_548.tsv": (
        # pragma: allowlist nextline secret
        "8200a2573effaa3e3219cca01344aa765a861eacfa3b3104be2649c4dfce01a4"
    ),
}


def read_table(name: str, sources: dict[str, str]) -> pd.DataFrame:
    digest = TABLES[name]
    raw = verified_bytes(panels.DEFAULT_ARCHIVE_DIR / name, digest)
    sources[name] = digest
    return pd.read_csv(io.BytesIO(raw), sep="\t")


def cell_ink(rgb: tuple[float, ...]) -> str:
    """Select whichever of black and white has higher contrast on a solid tile."""
    channels = np.round(np.array(rgb[:3]) * 255) / 255
    linear = np.where(channels <= 0.04045, channels / 12.92, ((channels + 0.055) / 1.055) ** 2.4)
    luminance = float(linear @ np.array([0.2126, 0.7152, 0.0722]))
    return "black" if (luminance + 0.05) ** 2 >= 0.0525 else "white"


def stool_panels(sources: dict[str, str]) -> Figure:
    fig = plt.figure(figsize=(7.2, 6.45))
    norm = mpl.colors.TwoSlopeNorm(0.0, -1.1, 1.1)
    traits = panels.PINNED_9_TRAITS
    labels = [panels.SHORT_TRAIT_NAMES[t] for t in traits]
    labels[0] = "Facultative\n(aerobe/\nanaerobe)"
    labels[5] = "Aceto-\ngenesis"
    specifications = (
        ("7diseases", "condition", 7, 0.569, "A   Seven stool conditions with ≥17 comparisons"),
        (
            "6groups",
            "condition_group",
            6,
            0.159,
            "B   Six largest clinical groups by stool study count",
        ),
    )
    for slug, column, rows, bottom, title in specifications:
        data = read_table(f"stool_{slug}_9traits_548.tsv", sources)
        values, pvals, names, badges = panels.extract_heatmap_arrays(
            data, column, "study_mean_delta_z", "study_wilcoxon_p"
        )
        if values.shape != (rows, 9) or len(data) != values.size or not np.isfinite(values).all():
            raise ValueError(f"Incomplete archived stool panel {slug}")
        height = 0.041 * rows
        ax = fig.add_axes((0.286, bottom, 0.631, height))
        fig.text(0.018, bottom + height + 0.083, title, size=9, weight="bold", color=panels.INK)
        ax.pcolormesh(values, cmap=panels.DIV_CMAP, norm=norm, edgecolors="white", linewidth=0.8)
        ax.invert_yaxis()
        ax.axvline(4, color=panels.INK, linewidth=0.65)
        ax.set_xticks(np.arange(9) + 0.5, labels, fontsize=6.1)
        names = [label.replace(" (", "\n(") for label in names]
        ax.set_yticks(np.arange(rows) + 0.5, names, fontsize=6.25)
        ax.tick_params(length=0, pad=4)
        ax.xaxis.tick_top()
        ax.spines[:].set_visible(False)
        ax.text(9.58, -0.19, "Pattern\nmatch", ha="center", va="bottom", size=6.15, weight="bold")
        for i, badge in enumerate(badges):
            ax.text(9.58, i + 0.5, badge, ha="center", va="center", fontsize=6.7, weight="bold")
        for (i, j), value in np.ndenumerate(values):
            significant = pvals[i, j] <= 0.05
            label = f"{value:+.2f}".replace("-", "\u2212") + ("*" if significant else "")
            ax.text(
                j + 0.5,
                i + 0.5,
                label,
                ha="center",
                va="center",
                size=6.7,
                weight="bold" if significant else "normal",
                color=cell_ink(panels.DIV_CMAP(norm(value))),
            )
    # Shared scale. The numbers show exact rounded shifts even beyond the end colors.
    scale = fig.add_axes((0.29, 0.095, 0.624, 0.018))
    bar = fig.colorbar(
        mpl.cm.ScalarMappable(norm, panels.DIV_CMAP),
        cax=scale,
        orientation="horizontal",
        extend="both",
        ticks=[-1, -0.5, 0, 0.5, 1],
    )
    bar.solids.set_rasterized(False)
    bar.solids.set_edgecolor("face")
    bar.ax.tick_params(labelsize=6.5, length=2)
    fig.text(
        0.018,
        0.052,
        "Equal-weight study mean Δz (increased minus decreased). Colors saturate at ±1.1.",
        size=7,
    )
    fig.text(
        0.018,
        0.022,
        "* Nominal study Wilcoxon p ≤ 0.05. Pattern match counts shifts with the expected sign.",
        size=7,
    )
    return fig


def draw(name: str, sources: dict[str, str]) -> Figure:
    if name == "5":
        return stool_panels(sources)
    if name == "3":
        table = read_table("slide40_342_union_traits_summary.tsv", sources)
        fig, ax = plt.subplots(figsize=(7.2, 4.95))
        fig.subplots_adjust(left=0.098, right=0.924, top=0.91, bottom=0.12)
        panels.draw_slide40_scatter(ax, table, journal=True)
        ax.set_title(
            "Study means and direction of paired shifts across 314 traits",
            loc="left",
            weight="bold",
            pad=9,
            color=panels.INK,
        )
        return fig
    if name != "S5":
        raise ValueError(name)
    taxa = read_table("slide36_3221_taxa_study_recurrence.tsv", sources)
    ranks = read_table("slide36_rank_singleton_summary.tsv", sources)
    fig = recurrence.recurrence_figure(taxa, ranks, 344)
    for line in fig.legends[0].get_lines():
        line.set_markeredgewidth(max(0.7, line.get_markeredgewidth()))
    for layer in fig.axes[0].collections:
        layer.set_linewidth(np.maximum(0.7, layer.get_linewidths()))
    for annotation in fig.axes[0].texts:
        if isinstance(annotation, Annotation):
            annotation.set_fontsize(7.75)
            annotation.set_bbox({"facecolor": "white", "edgecolor": "none", "pad": 0.5})
    return fig


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("figure", choices=["3", "5", "S5"])
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    sources: dict[str, str] = {}
    outputs = {}
    with mpl.rc_context(recurrence.STYLE if args.figure == "S5" else panels.STYLE):
        fig = draw(args.figure, sources)
        args.output.mkdir(parents=True, exist_ok=False)
        for ext in ("pdf", "png"):
            target = args.output / f"Figure_{args.figure}.{ext}"
            fig.savefig(
                target,
                dpi=600,
                bbox_inches="tight" if args.figure == "S5" else None,
                metadata={"Creator": "MTP journal figures", "CreationDate": None}
                if ext == "pdf"
                else None,
            )
            outputs[target.name] = hashlib.sha256(target.read_bytes()).hexdigest()
        plt.close(fig)
    receipt = {
        "figure": args.figure,
        "studies": 548,
        "scope": "historical 344 traits" if args.figure == "S5" else "342 traits after union",
        "archive": str(panels.DEFAULT_ARCHIVE_DIR.relative_to(panels.REPO_ROOT)),
        # Public Git commit that introduced the five tables (#2947).
        # pragma: allowlist nextline secret
        "archive_commit": "f86fed645b3db2fe03b4030d22807f2cd5252e59",
        "primary_core": None if args.figure == "S5" else "run-45e0c71a8fe14187b887a50644283250",
        "sources_sha256": sources,
        "outputs_sha256": outputs,
        "producers_sha256": {
            path.name: hashlib.sha256(path.read_bytes()).hexdigest()
            for path in (Path(__file__), Path(panels.__file__), Path(recurrence.__file__))
        },
    }
    (args.output / "receipt.json").write_text(
        json.dumps(receipt, indent=2) + "\n", encoding="utf-8"
    )


if __name__ == "__main__":
    main()
