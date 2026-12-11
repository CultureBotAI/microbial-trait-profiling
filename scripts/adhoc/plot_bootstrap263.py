"""Plot the two nominal-set retention curves for MTP #263, 2026-12-09.

Inputs are the full-cell NPZ and ranked-trait TSV from the bootstrap summary.
Outputs are stability.pdf and stability.png, both at 7.2 inches wide.
"""

import argparse
import csv
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt

METHODS = {
    "assertion": ("Historical assertion", "#16486B", "-", "o"),
    "taxon": ("Production taxon", "#B15C22", (0, (3.2, 2.1)), "s"),
}


def _retention_counts_with_studies(root: Path):
    summary = (root / "summary").resolve(strict=True)
    full = summary / "full-summary"
    if not full.is_dir():  # Older exports stored the two real directories side by side.
        full = root / "full-summary"
    with np.load(full / "profile_trait_q.npz", allow_pickle=False) as data:
        methods = data["method"].tolist()
        reps = int(data["replicates"].item())
        study_count = len(np.unique(data["profile"][:, 0]))
        traits = data["trait"].tolist()
        nominal = data["nominal_call"]
        called = data["called_replicates"]
        if set(methods) != set(METHODS) or len(methods) != len(METHODS) or reps < 1:
            raise ValueError("Unexpected methods or number of replicates")
        if nominal.dtype.kind != "b" or nominal.shape != called.shape:
            raise ValueError("Cell calls and bootstrap counts must have matching shapes")
        calls = {method: called[i][nominal[i]] for i, method in enumerate(methods)}
        hit_counts = {
            (method, trait): n
            for method, totals in zip(methods, nominal.sum(axis=1), strict=True)
            for trait, n in zip(traits, totals, strict=True)
        }

    ranked = {method: [] for method in methods}
    seen = set()
    with (summary / "trait_ranks.tsv").open(newline="", encoding="utf-8") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            key = row["method"], row["trait"]
            if key in seen or int(row["replicates"]) != reps:
                raise ValueError("Repeated ranked-trait record or mismatched replicate count")
            if int(row["nominal_profile_hits"]) != hit_counts.get(key):
                raise ValueError("Nominal hit counts differ between the two source summaries")
            seen.add(key)
            if row["nominal_rank"] and int(row["nominal_rank"]) > 0:
                ranked[row["method"]].append(int(row["ranked_replicates"]))
    if seen != {(method, trait) for method in methods for trait in traits}:
        raise ValueError("Methods or trait vocabulary differ between the two summaries")
    return reps, calls, ranked, study_count


def retention_counts(root: Path):
    """Return replicate count and retention counts for calls and ranked traits."""
    reps, calls, ranked, _ = _retention_counts_with_studies(root)
    return reps, calls, ranked


def survival(counts, reps: int):
    """Percentage of original items retained in at least k replicates, for k=0,...,B.

    >>> survival([0, 0, 1, 2], 2).tolist()
    [100.0, 50.0, 25.0]
    """
    counts = np.asarray(counts)
    if counts.size == 0 or counts.dtype.kind not in "iu":
        raise ValueError("Each nominal set needs integer replicate counts and at least one item")
    if np.any((counts < 0) | (counts > reps)):
        raise ValueError("Retention count outside the run's replicate range")
    bins = np.bincount(counts.astype(np.int64), minlength=reps + 1)
    return 100 * bins[::-1].cumsum()[::-1] / counts.size


def plot(root: Path, destination: Path, show_studies: bool = False) -> None:
    reps, cells, ranked, study_count = _retention_counts_with_studies(root)
    cutoffs = 100 * np.arange(reps + 1) / reps
    style = {"pdf.fonttype": 42, "font.family": "DejaVu Sans", "font.size": 8.5}
    with matplotlib.rc_context(style):
        fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.6), sharey=True)
        fig.subplots_adjust(left=0.10, right=0.982, bottom=0.255, top=0.73, wspace=0.16)
        for axis, title, groups in zip(
            axes, ("A   Profile-trait calls", "B   Ranked traits"), (cells, ranked), strict=True
        ):
            axis.set_title(title, loc="left", fontsize=11, fontweight="bold", pad=18)
            axis.text(
                0,
                1.035,
                f"{len(groups['assertion']):,} assertion  ·  {len(groups['taxon']):,} taxon",
                transform=axis.transAxes,
                fontsize=8,
                color="#3E4446",
            )
            for method, (name, color, line, marker) in METHODS.items():
                if method == "assertion" and study_count == 548:
                    name = "Annotation counts"
                curve = survival(groups[method], reps)
                axis.step(
                    cutoffs,
                    curve,
                    where="pre",
                    color=color,
                    linestyle=line,
                    linewidth=1.6,
                    label=name,
                    zorder=3,
                )
                # At 100%, the closed endpoint includes every always-retained item.
                axis.plot(100, curve[-1], marker=marker, color=color, markersize=3.6, zorder=4)
            axis.set(xlim=(-1, 102), ylim=(-2, 103), xticks=[0, 25, 50, 75, 100])
            axis.set_yticks([0, 25, 50, 75, 100])
            axis.tick_params(length=2.5, width=0.6, color="#52585A", labelsize=8)
            axis.spines[["top", "right"]].set_visible(False)
            for spine in (axis.spines["bottom"], axis.spines["left"]):
                spine.set_linewidth(0.6)
                spine.set_color("#52585A")
            axis.grid(axis="y", color="#D5D9DA", linewidth=0.55)
            axis.set_axisbelow(True)
        axes[0].set_ylabel("Original set retained (%)", labelpad=4)
        fig.text(
            0.54,
            0.132,
            "Minimum percentage of bootstrap replicates retaining the item",
            ha="center",
            fontsize=9,
        )
        sample_label = f"{reps:,} taxon resample{'s' if reps != 1 else ''}"
        if show_studies:
            sample_label = f"{study_count:,} studies · {sample_label}"
        fig.text(0.10, 0.938, sample_label, fontsize=9)
        handles, labels = axes[0].get_legend_handles_labels()
        fig.legend(
            handles,
            labels,
            loc="center right",
            bbox_to_anchor=(0.982, 0.951),
            frameon=False,
            ncols=2,
            borderaxespad=0,
            columnspacing=1.6,
            handlelength=2.4,
            fontsize=8.5,
        )
        fig.text(
            0.10,
            0.042,
            "Calls require q ≤ 0.001 and fold ≥ 1.5. "
            "Ranked traits require at least two called profiles.",
            fontsize=7.5,
        )
        destination.mkdir(parents=True, exist_ok=True)
        fig.savefig(destination / "stability.pdf", metadata={"CreationDate": None, "ModDate": None})
        fig.savefig(destination / "stability.png", dpi=360)
        plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output_root", type=Path)
    parser.add_argument("figure_dir", type=Path)
    parser.add_argument("--show-studies", action="store_true", help="Label the cohort size")
    args = parser.parse_args()
    plot(args.output_root, args.figure_dir, args.show_studies)
