"""Draw four figures of the 548-study paper from archived tables (#2978, 2026-12-31).

Figures, by name:
  trait-calls        which of the 342 traits each of the three analyses calls (two diagrams)
  shift-counts       marked paired shifts (|delta z| >= 1) per trait and per comparison
  disease-tests      single genera and six traits tested in stool diseases
  parkinson-profile  six traits in 12 stool diseases, and Parkinson's disease genera
Inputs:  trait-visualization/archive/paper-figures-548/ and the trait table of #3006, all
         checked by SHA-256 before use.
Outputs: NAME.pdf, NAME.png and receipt.json in a fresh directory.
The count tables of shift-counts come from the paired-shift matrix of the accepted run:
  issue2978_paper_figures.py count-shifts composition_pair_delta_z.tsv FRESH_DIRECTORY
"""

from __future__ import annotations

import argparse
import hashlib
import io
import json
from collections.abc import Callable, Iterator
from contextlib import contextmanager
from importlib.metadata import version
from pathlib import Path

import issue2978_parkinson_figures as parkinson
import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from git import InvalidGitRepositoryError, Repo
from issue1047_cohort_enrichment_ledger import verified_bytes
from matplotlib.axes import Axes
from matplotlib.figure import Figure
from matplotlib.patches import Ellipse
from matplotlib.ticker import NullFormatter, StrMethodFormatter

from mtp.enrichment_stats import benjamini_hochberg

REPO_ROOT = Path(__file__).resolve().parents[2]
ARCHIVE = REPO_ROOT / "trait-visualization/archive/paper-figures-548"
TRAIT_TABLE = (
    REPO_ROOT / "trait-visualization/trait-profile-investigation/manuscript-draft-figures-548"
    "/tables/fig8_trait_shift_vs_ora_342_traits.tsv"
)
PER_TRAIT, PER_COMPARISON = "marked_shifts_per_trait", "marked_shifts_per_comparison"
CALLS = "fig8_trait_shift_vs_ora_342_traits"

# SHA-256 of each input as stored.
TABLES = {
    "fig8_trait_shift_vs_ora_342_traits": (
        # pragma: allowlist nextline secret
        "e93272d3efc1c1956ab7218e6b3152aad9f66c43ce7a634ae5f280014514a30c"
    ),
    "marked_shifts_per_comparison": (
        # pragma: allowlist nextline secret
        "da9afb59989cd7608f605f07f98f3c561368a5b32c91e9265201b545b951c50c"
    ),
    "marked_shifts_per_trait": (
        # pragma: allowlist nextline secret
        "78f11c71b48103b30c7408421686a945596c653d1af27058bd43c0f8938513a4"
    ),
    "pd_condition_taxon_trait_network_condition_taxon_tests": (
        # pragma: allowlist nextline secret
        "4f668fd2ee673a7a5292b97ef5e8433ce7a48447b62619c0ce375f2d13f132df"
    ),
    "pd_condition_taxon_trait_network_condition_trait_tests": (
        # pragma: allowlist nextline secret
        "4b6833a9d60e2fd9a5441bea50ef09b6a54075b6e7fe24dd8b2102823fbd36af"
    ),
    "pd_ecological_reporter_combined_condition_selection": (
        # pragma: allowlist nextline secret
        "5e70b7d214fff4d0f85988614223aeeb8d9e54b56afe83f771fa07ea6b02e4e6"
    ),
    "pd_ecological_reporter_combined_condition_trait_summary": (
        # pragma: allowlist nextline secret
        "ad2cccb1c997b0810f864f9175eca02165e8daaaef82760dfbb91355189bedca"
    ),
    "pd_ecological_reporter_combined_taxon_panel": (
        # pragma: allowlist nextline secret
        "6bd6bb9b470e7cc9c3258b9a25698b0d88ce388402d2841cf594b898c9fb44d3"
    ),
}
# composition_pair_delta_z.tsv of the three-test table built at commit 559ab0b8.
# pragma: allowlist nextline secret
PAIR_MATRIX_SHA256 = "630ae812042f9654854ceca93a732161c34213ec0e3783d611ee0024dacb3de9"

MARKED = 1.0  # A shift is marked when |delta z| is at least this.
Q_CUTOFF = 0.05
RED, BLUE, GREY, INK = "#B2182B", "#2166AC", "#8C8C8C", "#1A1A1A"
STYLE = {
    "font.family": "DejaVu Sans",
    "font.size": 7.5,
    "axes.linewidth": 0.6,
    "pdf.fonttype": 42,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "xtick.major.width": 0.6,
    "ytick.major.width": 0.6,
}
# Display names of the nine traits that pass the paired composition contrast.
NAMES = {
    "METPO:2000103|GO:0030245": "cellulose breakdown",
    "METPO:2000103|GO:0045493": "xylan breakdown",
    "METPO:1000845": "acetogenesis",
    "METPO:1000447": "high temperature optimum",
    "METPO:1000474": "low pH delta",
    "METPO:2000103|GO:0046274": "lignin breakdown",
    "METPO:2000103|pathways:arsenate_reduction": "arsenate reduction",
    "METPO:1000608": "facultative (aerobe/anaerobe)",
    "METPO:1000602": "aerobic growth",
}


def read_table(stem: str) -> pd.DataFrame:
    path = TRAIT_TABLE if stem == CALLS else ARCHIVE / f"{stem}.tsv"
    return pd.read_csv(io.BytesIO(verified_bytes(path, TABLES[stem])), sep="\t")


def called_traits(table: pd.DataFrame) -> dict[str, set[str]]:
    """Traits called by the paired contrast, ORA and the sign test, at BY and at BH."""
    t = table.set_index("trait")
    sign_bh = pd.Series(benjamini_hochberg(t.noel_p.tolist()), index=t.index)
    calls = {
        "contrast": t.study_t_q_by.le(Q_CUTOFF),
        "ora": t.ora_total_lists.ge(1),
        "sign": t.noel_q_by.le(Q_CUTOFF),
        "contrast_bh": t.study_t_q_bh.le(Q_CUTOFF),
        "sign_bh": sign_bh.le(Q_CUTOFF),
    }
    found = {name: set(t.index[mask]) for name, mask in calls.items()}
    # The nested ellipses are only correct while these inclusions hold.
    if not found["sign"] <= found["contrast"] <= found["ora"]:
        raise ValueError("the primary calls are no longer nested")
    if not found["contrast_bh"] | found["sign_bh"] <= found["ora"]:
        raise ValueError("a BH call lies outside the ORA calls")
    if found["contrast"] != set(NAMES):
        raise ValueError("the traits passing the paired contrast differ from the named nine")
    return found


def panel(fig: Figure, left: float, width: float) -> Axes:
    ax = fig.add_axes((left, 0, width, 1))
    ax.set(xlim=(0, 10), ylim=(0, 10))
    ax.axis("off")
    return ax


def trait_calls(tables: dict[str, pd.DataFrame]) -> Figure:
    table = tables[CALLS].set_index("trait")
    found = called_traits(tables[CALLS])
    contrast, ora, sign = found["contrast"], found["ora"], found["sign"]
    contrast_bh, sign_bh = found["contrast_bh"], found["sign_bh"]
    shift = table.study_mean_delta_z
    dashed = (0, (3, 2))

    fig = plt.figure(figsize=(6.5, 3.5))
    ax = panel(fig, 0, 0.635)
    ax.text(0.15, 9.65, "A", fontsize=10, fontweight="bold", va="top")
    title = "Primary thresholds (A and C: BY q ≤ 0.05)"
    ax.text(0.75, 9.62, title, fontsize=8.5, va="top", color=INK)
    ax.add_patch(Ellipse((5, 4.75), 9.6, 8.3, fc="#EFEFEF", ec=GREY, lw=0.8))
    ax.text(
        5,
        7.72,
        f"ORA (Analysis B): {len(ora)} traits\nenriched in at least one list",
        ha="center",
        fontsize=7.5,
        color=INK,
        linespacing=1.25,
    )
    only = f"{len(ora - contrast)} called by ORA only"
    ax.text(5, 1.15, only, ha="center", fontsize=7.5, color=INK)
    ax.add_patch(Ellipse((5, 4.6), 8.3, 5.6, fc="white", ec=INK, lw=0.9))
    label = f"Paired contrast (Analysis A): {len(contrast)} traits"
    ax.text(5, 6.6, label, ha="center", fontsize=7.5, color=INK)
    ax.add_patch(Ellipse((5, 5.45), 6.9, 1.5, fc="#FFF6D6", ec=INK, lw=0.9, ls=dashed))
    label = f"Sign test (Analysis C): {len(sign)} traits"
    ax.text(5, 5.72, label, ha="center", fontsize=6.6, color=INK)
    by_shift = shift[list(contrast)].sort_values()
    weaker = list(by_shift[by_shift < 0].index)
    stronger = list(by_shift[by_shift > 0].index[::-1])
    for column, x, color, mark in ((weaker, 3.2, BLUE, "▼ "), (stronger, 6.75, RED, "▲ ")):
        # The sign-test trait stands first, inside the dashed ellipse.
        column.sort(key=lambda trait: trait not in sign)
        for k, trait in enumerate(column):
            y = 5.15 if trait in sign else 4.25 - 0.5 * (k - 1)
            text = mark + NAMES[trait]
            ax.text(x, y, text, ha="center", va="center", fontsize=7, color=color)
    none = len(table) - len(contrast | ora | sign)
    footer = (
        f"{none} of {len(table)} traits are called by no analysis."
        "   ▼ weaker, ▲ stronger in disease"
    )
    ax.text(5, 0.25, footer, ha="center", fontsize=6.6, color=INK)

    bx = panel(fig, 0.645, 0.355)
    bx.text(0.1, 9.65, "B", fontsize=10, fontweight="bold", va="top")
    bx.text(1.2, 9.62, "A and C at BH q ≤ 0.05", fontsize=8.5, va="top", color=INK)
    bx.add_patch(Ellipse((5, 4.75), 9.7, 8.3, fc="#EFEFEF", ec=GREY, lw=0.8))
    bx.text(5, 8.1, f"ORA: {len(ora)}", ha="center", fontsize=7.5, color=INK)
    bx.add_patch(Ellipse((3.75, 4.9), 4.3, 3.6, fc="white", ec=INK, lw=0.9, alpha=0.95))
    bx.add_patch(Ellipse((6.1, 4.9), 5.4, 4.6, fc="#FFF6D6", ec=INK, lw=0.9, ls=dashed, alpha=0.6))
    bx.text(2.55, 6.95, f"Paired contrast: {len(contrast_bh)}", ha="center", fontsize=7, color=INK)
    bx.text(7.1, 7.45, f"Sign test: {len(sign_bh)}", ha="center", fontsize=7, color=INK)
    for x, group in (
        (2.35, contrast_bh - sign_bh),
        (4.55, contrast_bh & sign_bh),
        (7.2, sign_bh - contrast_bh),
    ):
        bx.text(x, 4.9, str(len(group)), ha="center", va="center", fontsize=10, color=INK)
    only = f"{len(ora - contrast_bh - sign_bh)} ORA only"
    bx.text(5, 1.3, only, ha="center", fontsize=7.5, color=INK)
    none = len(table) - len(contrast_bh | ora | sign_bh)
    footer = f"{none} of {len(table)} called by none"
    bx.text(5, 0.25, footer, ha="center", fontsize=6.6, color=INK)
    return fig


def count_shifts(pairs: pd.DataFrame) -> dict[str, pd.DataFrame]:
    """Count marked shifts in the comparison-by-trait matrix, by column and by row."""
    up, down = pairs.ge(MARKED), pairs.le(-MARKED)
    per_trait = pd.DataFrame({"up": up.sum(), "down": down.sum()}).rename_axis("trait")
    per_comparison = pd.DataFrame({"up": up.sum(axis=1), "down": down.sum(axis=1)})
    return {PER_TRAIT: per_trait, PER_COMPARISON: per_comparison.rename_axis("experiment_id")}


def bins(largest: int, width: int) -> tuple[np.ndarray, list[str]]:
    """Bins 1 to width, width + 1 to 2 * width, and so on, up to the one with the maximum."""
    edges = np.arange(1, largest + width + 1, width)
    return edges, [f"{a}\u2013{a + width - 1}" for a in edges[:-1]]


def paired_bars(ax: Axes, up: pd.Series, down: pd.Series, labels: list[str]) -> None:
    x = np.arange(len(labels))
    ax.bar(x - 0.2, up, 0.4, color=RED, label="higher in disease-increased taxa (Δz ≥ +1)")
    ax.bar(x + 0.2, down, 0.4, color=BLUE, label="lower (Δz ≤ \u22121)")
    ax.set_xticks(x)
    ax.set_xticklabels(labels, rotation=45, ha="right", fontsize=6.6)
    ax.set_yscale("log")
    # Whole numbers at powers of ten: exponents would be too small in print, and newer
    # matplotlib releases also label minor log ticks.
    ax.yaxis.set_major_formatter(StrMethodFormatter("{x:,.0f}"))
    ax.yaxis.set_minor_formatter(NullFormatter())


def shift_counts(tables: dict[str, pd.DataFrame]) -> Figure:
    per_trait = tables[PER_TRAIT].set_index("trait")
    per_comparison = tables[PER_COMPARISON].set_index("experiment_id")
    if per_trait.sum().tolist() != per_comparison.sum().tolist():
        raise ValueError("the two count tables disagree on the number of marked shifts")

    fig, axes = plt.subplots(
        2,
        1,
        figsize=(6.5, 5.0),
        gridspec_kw={"left": 0.1, "right": 0.99, "top": 0.945, "bottom": 0.16, "hspace": 0.72},
    )
    marked = per_trait.up + per_trait.down
    active = per_trait[marked > 0]
    edges, labels = bins(int(marked.max()), 20)
    group = pd.cut(marked[marked > 0], bins=edges, right=False, labels=labels)
    summed = active.groupby(group, observed=False)[["up", "down"]].sum()
    paired_bars(axes[0], summed.up, summed.down, labels)
    axes[0].set_ylabel("Marked shifts (log scale)")
    axes[0].set_xlabel("Comparisons with a marked shift, per trait")
    axes[0].legend(frameon=False, fontsize=6.8, loc="upper left")

    edges, labels = bins(int(per_comparison.max().max()), 10)
    columns = [
        pd.cut(counts[counts > 0], bins=edges, right=False, labels=labels)
        .value_counts()
        .reindex(labels)
        for counts in (per_comparison.up, per_comparison.down)
    ]
    paired_bars(axes[1], columns[0], columns[1], labels)
    axes[1].set_ylabel("Comparisons (log scale)")
    axes[1].set_xlabel("Traits with a marked shift, per comparison")

    shifted = int(per_comparison.sum(axis=1).gt(0).sum())
    # The panels are C and D of a figure whose A and B are drawn elsewhere.
    titles = (
        f"C   Trait shift frequency: {int(marked.sum()):,} marked shifts across "
        f"{len(active)} traits",
        f"D   Comparison shift depth: {shifted} of {len(per_comparison)} comparisons have "
        "at least one marked shift",
    )
    for ax, title in zip(axes, titles, strict=True):
        ax.set_title(title, loc="left", fontsize=8.5, fontweight="bold")
    return fig


Draw = Callable[[dict[str, pd.DataFrame]], Figure]
# Each figure: drawing function, style, input tables and PNG resolution.
FIGURES: dict[str, tuple[Draw, dict[str, object], tuple[str, ...], int]] = {
    "trait-calls": (trait_calls, STYLE, (CALLS,), 300),
    "shift-counts": (shift_counts, STYLE, (PER_TRAIT, PER_COMPARISON), 300),
    "disease-tests": (
        parkinson.disease_tests,
        parkinson.STYLE,
        (parkinson.TAXON, parkinson.TRAIT),
        600,
    ),
    "parkinson-profile": (
        parkinson.parkinson_profile,
        parkinson.STYLE,
        (parkinson.SELECTION, parkinson.SUMMARY, parkinson.ANNOTATION, parkinson.TRAIT),
        600,
    ),
}


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


@contextmanager
def drawing_style(style: dict[str, object]) -> Iterator[None]:
    """Matplotlib defaults plus the given style, whatever the caller or a matplotlibrc set."""
    with mpl.rc_context():
        mpl.rcdefaults()
        mpl.rcParams.update(style)
        yield


def repository_state() -> dict[str, object]:
    """Commit and state of the checkout; unknown in an unpacked release archive."""
    try:
        repo = Repo(REPO_ROOT)
    except InvalidGitRepositoryError:
        return {"commit": None, "tracked_files_modified": None}
    return {"commit": repo.head.commit.hexsha, "tracked_files_modified": repo.is_dirty()}


def render(names: list[str], output: Path) -> None:
    output.mkdir(parents=True)
    used: set[str] = set()
    for name in names:
        draw, style, stems, dpi = FIGURES[name]
        with drawing_style(style):
            fig = draw({stem: read_table(stem) for stem in stems})
            undated = {"CreationDate": None, "ModDate": None}
            fig.savefig(output / f"{name}.pdf", metadata=undated)
            fig.savefig(output / f"{name}.png", dpi=dpi, facecolor="white")
            plt.close(fig)
        used.update(stems)
        print(f"wrote {output / name}.pdf and .png")
    receipt = {
        **repository_state(),
        "versions": {p: version(p) for p in ("matplotlib", "numpy", "pandas", "pillow")},
        "input_sha256": {stem: TABLES[stem] for stem in sorted(used)},
        "output_sha256": {path.name: sha256(path) for path in sorted(output.iterdir())},
    }
    (output / "receipt.json").write_text(json.dumps(receipt, indent=2) + "\n")


def main() -> None:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    commands = parser.add_subparsers(dest="command", required=True)
    draw = commands.add_parser("draw", help="draw figures from the archived tables")
    draw.add_argument("output", type=Path, help="fresh output directory")
    draw.add_argument("figures", nargs="*", default="all", choices=[*FIGURES, "all"])
    count = commands.add_parser("count-shifts", help="rebuild the two marked-shift tables")
    count.add_argument("pairs", type=Path, help="composition_pair_delta_z.tsv of the run")
    count.add_argument("output", type=Path, help="fresh output directory")
    args = parser.parse_args()
    if args.output.exists():
        parser.error(f"{args.output} exists; choose a fresh directory")
    if args.command == "draw":
        render(list(FIGURES) if "all" in args.figures else args.figures, args.output)
        return
    raw = verified_bytes(args.pairs, PAIR_MATRIX_SHA256)
    pairs = pd.read_csv(io.BytesIO(raw), sep="\t", index_col="experiment_id")
    tables = count_shifts(pairs.drop(columns="study_id"))
    args.output.mkdir(parents=True)
    for stem, table in tables.items():
        table.to_csv(args.output / f"{stem}.tsv", sep="\t", lineterminator="\n")
        print(f"wrote {args.output / stem}.tsv")


if __name__ == "__main__":
    main()
