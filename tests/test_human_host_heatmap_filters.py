import csv
import importlib.util
import sys
from pathlib import Path
from types import ModuleType
from typing import Any
from unittest.mock import patch

import pandas as pd
import pytest

DUMP_FIELDS = [
    "BSDB ID",
    "Abundance in Group 1",
    "Condition",
    "Host species",
    "Sequencing type",
    "NCBI Taxonomy IDs",
    "MetaPhlAn taxon names",
]
TAXA_FIELDS = [
    "study_id",
    "experiment_id",
    "signature_id",
    "direction",
    "taxon_id",
    "taxon_name",
    "taxonomic_rank",
]
PARKINSONS = "Parkinson's disease"
SCLEROSIS = "Multiple sclerosis"
METAPHLAN_NAMES = {
    "562": "s__Escherichia coli",
    "573": "s__Klebsiella pneumoniae",
    "817": "s__Bacteroides fragilis",
    "841": "g__Roseburia",
    "572511": "g__Blautia",
}


def load_script_module(script_name: str) -> ModuleType:
    module_path = Path(__file__).resolve().parents[1] / "scripts" / script_name
    spec = importlib.util.spec_from_file_location(script_name.removesuffix(".py"), module_path)
    assert spec is not None
    assert spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def dump_row(
    bsdb_id: str, direction: str, condition: str, host: str, sequencing: str, *taxa: str
) -> tuple[str, ...]:
    """One full_dump.csv signature row, naming each NCBI taxon from METAPHLAN_NAMES."""
    names = ",".join(METAPHLAN_NAMES[taxon] for taxon in taxa)
    return bsdb_id, direction, condition, host, sequencing, ";".join(taxa), names


def write_full_dump(path: Path, rows: list[tuple[str, ...]]) -> Path:
    """Write a commented full_dump.csv whose rows follow DUMP_FIELDS."""
    with path.open("w", encoding="utf-8", newline="") as handle:
        handle.write("# BugSigDB export\n")
        writer = csv.writer(handle)
        writer.writerow(DUMP_FIELDS)
        writer.writerows(rows)
    return path


def write_taxa_table(path: Path, rows: list[tuple[str, str, str, str, str, str, str]]) -> Path:
    """Write a bugsigdb_taxa.tsv from (study, experiment, signature, direction, taxon, name,
    rank) rows, expanding the short IDs into the table's ID formats."""
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(TAXA_FIELDS)
        for study, experiment, signature, direction, taxon, name, rank in rows:
            writer.writerow(
                [
                    f"bsdb:{study}",
                    f"bsdb:{study}-{experiment}",
                    f"bsdb:{study}-{experiment}-{signature}",
                    direction,
                    f"NCBITaxon:{taxon}",
                    name,
                    rank,
                ]
            )
    return path


def write_subset_run(tmp_path: Path) -> tuple[Path, Path]:
    """Write a dump of eight studies and the taxa table of a subset that keeps three.

    The subset keeps the Parkinson's disease experiments of study1 and study2, with
    study1 reversed onto the disease-vs-comparison basis, and the multiple sclerosis
    experiment of study7. Study3's Parkinson's disease experiment and all four obesity
    studies stay outside it; obesity has the most studies in the dump. One study7
    signature is neither increased nor decreased.
    """
    human = "Homo sapiens"
    dump = write_full_dump(
        tmp_path / "full_dump.csv",
        [
            dump_row("bsdb:study1/1/1", "increased", PARKINSONS, human, "16S", "562", "841"),
            dump_row("bsdb:study1/1/2", "decreased", PARKINSONS, human, "16S", "817"),
            dump_row("bsdb:study2/1/1", "increased", PARKINSONS, human, "WMS", "562"),
            dump_row("bsdb:study2/1/2", "decreased", PARKINSONS, human, "WMS", "572511"),
            dump_row("bsdb:study3/1/1", "increased", PARKINSONS, human, "16S", "562", "841"),
            dump_row("bsdb:study3/1/2", "decreased", PARKINSONS, human, "16S", "817"),
            *(
                dump_row(f"bsdb:study{n}/1/1", "increased", "Obesity", human, "16S", "841")
                for n in (4, 5, 6, 8)
            ),
            dump_row("bsdb:study7/1/1", "increased", SCLEROSIS, human, "16S", "841"),
            dump_row("bsdb:study7/1/2", "decreased", SCLEROSIS, human, "16S", "817"),
            dump_row("bsdb:study7/1/3", "unchanged", SCLEROSIS, human, "16S", "562"),
        ],
    )
    taxa = write_taxa_table(
        tmp_path / "bugsigdb_taxa.tsv",
        [
            ("study1", "1", "1", "decreased", "562", "Escherichia coli", "species"),
            ("study1", "1", "1", "decreased", "841", "Roseburia", "genus"),
            ("study1", "1", "2", "increased", "817", "Bacteroides fragilis", "species"),
            ("study2", "1", "1", "increased", "562", "Escherichia coli", "species"),
            ("study2", "1", "2", "decreased", "572511", "Blautia", "genus"),
            ("study7", "1", "1", "increased", "841", "Roseburia", "genus"),
            ("study7", "1", "2", "decreased", "817", "Bacteroides fragilis", "species"),
            ("study7", "1", "3", "unchanged", "562", "Escherichia coli", "species"),
        ],
    )
    return dump, taxa


@pytest.fixture
def mixed_hiv_files(tmp_path: Path) -> tuple[Path, Path]:
    dump = write_full_dump(
        tmp_path / "full_dump.csv",
        [
            dump_row(f"bsdb:31078141/1/{i}", side, "HIV infection", "Homo sapiens", "16S")
            for i, side in [(1, "decreased"), (2, "increased")]
        ],
    )
    taxa = write_taxa_table(
        tmp_path / "taxa.tsv",
        [
            ("31078141", "1", "1", "decreased", "189330", "Dorea", "genus"),
            ("31078141", "1", "2", "increased", "29465", "Veillonella", "genus"),
        ],
    )
    return dump, taxa


@pytest.mark.parametrize("direction_column", ["direction", "inc_dec", "direction_label"])
def test_condition_genus_prevalence_uses_the_supported_hiv_signature(
    mixed_hiv_files: tuple[Path, Path], direction_column: str
) -> None:
    module = load_script_module("create_condition_taxon_heatmap.py")
    dump, taxa = mixed_hiv_files
    if direction_column != "direction":
        rows = pd.read_csv(taxa, sep="\t").drop(columns="signature_id")
        rows = rows.rename(columns={"direction": direction_column})
        if direction_column == "inc_dec":
            rows[direction_column] = rows[direction_column].map(
                {"decreased": "dec", "increased": "inc"}
            )
        rows.to_csv(taxa, sep="\t", index=False)
    matrix, studies = module.build_condition_genus_matrix(taxa, dump, 10, 10)

    assert studies.to_dict() == {"HIV infection": 1}
    assert matrix.loc["HIV infection"].to_dict() == {"Veillonella": 1.0}


@pytest.mark.parametrize(
    ("direction_column", "keep_direction", "error"),
    [
        ("inc_dec", True, "Conflicting signature directions"),
        ("direction_label", True, "Conflicting signature directions"),
        ("direction_label", False, "Recorded direction differs from the audited direct signature"),
    ],
)
def test_condition_genus_prevalence_rejects_conflicting_signature_directions(
    mixed_hiv_files: tuple[Path, Path], direction_column: str, keep_direction: bool, error: str
) -> None:
    module = load_script_module("create_condition_taxon_heatmap.py")
    dump, taxa = mixed_hiv_files
    rows = pd.read_csv(taxa, sep="\t")
    rows[direction_column] = "decreased"
    if not keep_direction:
        rows = rows.drop(columns="direction")
    rows.to_csv(taxa, sep="\t", index=False)
    with pytest.raises(ValueError, match=error):
        module.build_condition_genus_matrix(taxa, dump, 10, 10)


def write_tied_run(tmp_path: Path) -> tuple[Path, Path]:
    """Write a run whose condition and genus cuts both fall inside a tie.

    Conditions 01-04 have three studies each and conditions 05-20 two. Every study
    reports Genus 00, and each study of conditions 01-04 reports two genera of its own,
    Genus 01-24, so those genera tie at one study. numpy's unstable quicksort sorts
    arrays of up to 16 values by insertion, which keeps ties in order; the 20
    conditions and 25 genera are past that.
    """
    human = "Homo sapiens"
    own_genera = iter(range(1, 25))
    dump_rows: list[tuple[str, ...]] = []
    taxa_rows: list[tuple[str, str, str, str, str, str, str]] = []
    study = 0
    for condition in range(1, 21):
        for _ in range(3 if condition <= 4 else 2):
            study += 1
            label = f"Condition {condition:02d}"
            dump_rows.append(dump_row(f"bsdb:study{study}/1/1", "increased", label, human, "16S"))
            genera = [0, *(next(own_genera) for _ in range(2 if condition <= 4 else 0))]
            taxa_rows.extend(
                (f"study{study}", "1", "1", "increased", f"{9000 + n}", f"Genus {n:02d}", "genus")
                for n in genera
            )
    dump = write_full_dump(tmp_path / "full_dump.csv", dump_rows)
    return dump, write_taxa_table(tmp_path / "bugsigdb_taxa.tsv", taxa_rows)


def write_all_host_run(tmp_path: Path) -> tuple[Path, Path]:
    """Write a dump and the all-host taxa table that an all-paired run exports with it."""
    dump = write_full_dump(
        tmp_path / "full_dump.csv",
        [
            dump_row("bsdb:study1/1/1", "increased", "Obesity", "Homo sapiens", "WMS", "562"),
            dump_row("bsdb:study2/1/1", "increased", "Obesity", "Mus musculus", "16S", "573"),
            dump_row("bsdb:study3/1/1", "increased", "Obesity", "Homo sapiens", "PCR", "817"),
        ],
    )
    # An older export left a placeholder name and a guessed rank on study1's taxon
    taxa = write_taxa_table(
        tmp_path / "bugsigdb_taxa.tsv",
        [
            ("study1", "1", "1", "increased", "562", "taxon_562", "genus"),
            ("study2", "1", "1", "increased", "573", "Klebsiella pneumoniae", "species"),
            ("study3", "1", "1", "increased", "817", "Bacteroides fragilis", "species"),
        ],
    )
    return dump, taxa


def test_taxa_guild_raw_records_keep_only_human_16s_and_shotgun_hosts(tmp_path: Path) -> None:
    """A human PCR experiment is outside the corpus too (#742).

    An all-paired run's taxa table holds every host, so the dump's corpus rule is what
    keeps the figure on human 16S and shotgun signatures; the dump's names and ranks
    replace the table's.
    """
    module = load_script_module("create_taxa_guild_heatmap.py")
    full_dump_path, taxa_path = write_all_host_run(tmp_path)

    records = module.load_bugsigdb_taxa_records(taxa_path, full_dump_path)

    assert records["study_id"].tolist() == ["bsdb:study1"]
    assert records["experiment_id"].tolist() == ["bsdb:study1-1"]
    assert records["taxon_id"].tolist() == ["NCBITaxon:562"]
    assert records["taxon_name"].tolist() == ["Escherichia coli"]
    assert records["taxonomic_rank"].tolist() == ["species"]


def test_taxa_guild_counts_only_the_subset_profiles_in_their_own_direction(
    tmp_path: Path,
) -> None:
    """A subset run summarizes its own signatures, in its own direction basis (#768).

    Study3 and the obesity studies are in the dump but not in the subset; any of their
    profiles would raise a study, profile or direction count below, and so would
    study7's unchanged signature.
    """
    module = load_script_module("create_taxa_guild_heatmap.py")
    full_dump_path, taxa_path = write_subset_run(tmp_path)

    records = module.load_bugsigdb_taxa_records(taxa_path, full_dump_path)
    summary, rank, studies, profiles = module.load_bugsigdb_taxa_summary(
        taxa_path, "species", [], full_dump_path
    )

    assert sorted(set(records["study_id"])) == ["bsdb:study1", "bsdb:study2", "bsdb:study7"]
    assert (rank, studies, profiles) == ("species", 3, 6)
    counts = ["bugsigdb_study_count", "bugsigdb_profile_count", "increased", "decreased"]
    # Study1's reversed experiment counts E. coli as decreased and B. fragilis as increased
    assert summary.loc["NCBITaxon:562", counts].tolist() == [2, 2, 1, 1]
    assert summary.loc["NCBITaxon:817", counts].tolist() == [2, 2, 1, 1]
    assert summary.loc["NCBITaxon:562", "taxon_name"] == "Escherichia coli"


def write_guild_run(tmp_path: Path) -> list[str]:
    """Write the taxa-guild script's inputs for the subset run and return its arguments.

    The subset's two species, E. coli and B. fragilis, each carry two of three traits;
    the selection thresholds are lowered so that both taxa and all three traits are drawn.
    """
    full_dump_path, taxa_path = write_subset_run(tmp_path)
    traits = ["trait:a", "trait:b", "trait:c"]
    pd.DataFrame(
        {
            "taxon_id": ["NCBITaxon:562", "NCBITaxon:817"],
            "taxon_name": ["Escherichia coli", "Bacteroides fragilis"],
            "taxonomic_rank": ["species", "species"],
            "trait:a": [1, 0],
            "trait:b": [0, 1],
            "trait:c": [1, 1],
        }
    ).to_csv(tmp_path / "taxa_trait_matrix.tsv", sep="\t", index=False)
    pd.DataFrame(
        {
            "column_id": traits,
            "column_label": traits,
            "object_name": ["Trait A", "Trait B", "Trait C"],
            "object_category": ["biolink:Metabolism", "biolink:Shape", "biolink:Shape"],
        }
    ).to_csv(tmp_path / "taxa_trait_matrix_columns.tsv", sep="\t", index=False)
    pd.DataFrame({trait: [1, 1] for trait in traits}).to_csv(
        tmp_path / "study_trait_profiles_wide.tsv", sep="\t", index=False
    )
    options: dict[str, Path | str] = {
        "--bugsigdb-taxa-input": taxa_path,
        "--full-dump-input": full_dump_path,
        "--taxa-trait-matrix-input": tmp_path / "taxa_trait_matrix.tsv",
        "--taxa-trait-columns-input": tmp_path / "taxa_trait_matrix_columns.tsv",
        "--study-trait-profiles-input": tmp_path / "study_trait_profiles_wide.tsv",
        "--output": tmp_path / "heatmap.png",
        "--matrix-output": tmp_path / "matrix.tsv",
        "--taxa-metadata-output": tmp_path / "taxa_metadata.tsv",
        "--trait-metadata-output": tmp_path / "trait_metadata.tsv",
        "--rank": "species",
        "--min-profiles": "1",
        "--min-traits": "1",
        "--min-taxa-support": "1",
        "--min-profile-support": "1",
    }
    arguments = [str(part) for option in options.items() for part in option]
    return ["create_taxa_guild_heatmap.py", *arguments]


def legend_titles(figure: Any) -> set[str]:
    """The titles of a drawn figure's legends."""
    legends = [axis.get_legend() for axis in figure.axes if axis.get_legend()]
    return {legend.get_title().get_text() for legend in legends}


DIRECTION_LEGENDS = [
    ("group_1_vs_group_0", "BugSigDB direction\n(Group 1 vs Group 0)"),
    ("disease_vs_comparison", "BugSigDB direction\n(disease vs comparison)"),
]


@pytest.mark.parametrize(("direction_basis", "legend_title"), DIRECTION_LEGENDS)
def test_taxa_guild_legend_names_the_run_direction_basis(
    tmp_path: Path, direction_basis: str, legend_title: str
) -> None:
    """The row colours follow the run's direction basis, and the legend names it (#795),
    left of the row dendrogram, whose root line crossed the two-line title (#896).

    A contrast-population subset flips its reversed experiments, so its increased and
    decreased are not the curated Group 1 direction that an all-paired run keeps.
    """
    from matplotlib.collections import LineCollection

    module = load_script_module("create_taxa_guild_heatmap.py")
    taxa = ["NCBITaxon:562", "NCBITaxon:817", "NCBITaxon:841"]
    traits = ["Trait A", "Trait B", "Trait C"]
    display = pd.DataFrame(
        [[1, 0, 1], [0, 1, 1], [1, 1, 0]],
        index=[f"Taxon {taxon} ({taxon})" for taxon in taxa],
        columns=traits,
    )
    taxa_metadata = pd.DataFrame(
        {"dominant_direction": ["increased", "decreased", "mixed"]}, index=taxa
    )
    trait_metadata = pd.DataFrame(
        {"display_label": traits, "display_category": ["Metabolism", "Metabolism", "Shape"]}
    )

    with (
        patch.object(module.plt.Figure, "savefig", autospec=True) as savefig,
        patch.object(module.plt, "close"),
    ):
        module.save_heatmap(
            display,
            taxa_metadata,
            trait_metadata,
            tmp_path / "heatmap.png",
            "species",
            "species",
            3,
            6,
            direction_basis,
        )
    figure = savefig.call_args.args[0]
    try:
        assert legend_titles(figure) == {legend_title, "Trait category"}
        # Seaborn puts the root line at the same place whatever the data
        figure.canvas.draw()
        dendrogram = next(
            axis
            for axis in figure.axes
            if axis.get_legend() and axis.get_legend().get_title().get_text() == legend_title
        )
        legend = dendrogram.get_legend().get_window_extent(figure.canvas.get_renderer())
        lines_x = [
            dendrogram.transData.transform(segment)[:, 0].min()
            for lines in dendrogram.collections
            if isinstance(lines, LineCollection)
            for segment in lines.get_segments()
        ]
        assert lines_x
        assert legend.x1 < min(lines_x)
    finally:
        module.plt.close(figure)


@pytest.mark.parametrize(("direction_basis", "legend_title"), DIRECTION_LEGENDS)
def test_taxa_guild_main_names_the_direction_basis_it_is_given(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, direction_basis: str, legend_title: str
) -> None:
    """main() hands --direction-basis to the legend, end to end from the inputs (#840)."""
    module = load_script_module("create_taxa_guild_heatmap.py")
    arguments = write_guild_run(tmp_path)
    monkeypatch.setattr(sys, "argv", [*arguments, "--direction-basis", direction_basis])

    with (
        patch.object(module.plt.Figure, "savefig", autospec=True) as savefig,
        patch.object(module.plt, "close"),
    ):
        module.main()
    figure = savefig.call_args.args[0]
    try:
        assert legend_titles(figure) == {legend_title, "Trait category"}
    finally:
        module.plt.close(figure)
    assert (tmp_path / "matrix.tsv").exists()


def test_taxa_guild_main_draws_display_labels_and_records_raw_labels(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The heatmap draws the merged facultative name; written tables keep the KG name (#2576)."""
    module = load_script_module("create_taxa_guild_heatmap.py")
    arguments = write_guild_run(tmp_path)
    for name in ("taxa_trait_matrix.tsv", "study_trait_profiles_wide.tsv"):
        path = tmp_path / name
        path.write_text(
            path.read_text(encoding="utf-8").replace("trait:a", "METPO:1000608"), encoding="utf-8"
        )
    pd.DataFrame(
        {
            "column_id": ["METPO:1000608", "trait:b", "trait:c"],
            "column_label": ["facultatively aerobic METPO:1000608", "trait:b", "trait:c"],
            "object_name": ["facultatively aerobic", "Trait B", "Trait C"],
            "object_category": ["biolink:PhenotypicQuality", "biolink:Shape", "biolink:Shape"],
            "trait_member_ids_json": [
                '["METPO:1000605","METPO:1000608","METPO:1000612"]',
                '["trait:b"]',
                '["trait:c"]',
            ],
        }
    ).to_csv(tmp_path / "taxa_trait_matrix_columns.tsv", sep="\t", index=False)
    monkeypatch.setattr(sys, "argv", [*arguments, "--direction-basis", "group_1_vs_group_0"])

    with (
        patch.object(module.plt.Figure, "savefig", autospec=True) as savefig,
        patch.object(module.plt, "close"),
    ):
        module.main()
    figure = savefig.call_args.args[0]
    try:
        figure.canvas.draw()
        ticks = {label.get_text() for axis in figure.axes for label in axis.get_xticklabels()}
    finally:
        module.plt.close(figure)
    assert "facultative (aerobe or anaerobe)\nMETPO:1000608" in ticks
    assert not any("facultatively aerobic" in tick for tick in ticks)
    recorded = (tmp_path / "matrix.tsv").read_text(encoding="utf-8")
    recorded += (tmp_path / "trait_metadata.tsv").read_text(encoding="utf-8")
    assert "facultatively aerobic" in recorded
    assert "facultative (aerobe or anaerobe)" not in recorded


def test_taxa_guild_main_requires_the_direction_basis(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    """A run that leaves out --direction-basis stops, so a hand run on a subset's taxa
    table cannot label its directions Group 1 vs Group 0 by default (#840)."""
    module = load_script_module("create_taxa_guild_heatmap.py")
    monkeypatch.setattr(sys, "argv", write_guild_run(tmp_path))

    with pytest.raises(SystemExit):
        module.main()
    assert "the following arguments are required: --direction-basis" in capsys.readouterr().err
    assert not (tmp_path / "matrix.tsv").exists()


def test_taxa_guild_reports_disjoint_row_losses_and_name_fallback(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    module = load_script_module("create_taxa_guild_heatmap.py")
    full_dump, _ = write_all_host_run(tmp_path)
    taxa = write_taxa_table(
        tmp_path / "audited.tsv",
        [
            ("study1", "1", "1", "decreased", "562", "old name", "genus"),
            ("study1", "1", "1", "increased", "841", "Roseburia", "genus"),
            ("study1", "1", "1", "unchanged", "562", "old name", "genus"),
            ("study2", "1", "1", "increased", "573", "Klebsiella pneumoniae", "species"),
            ("study3", "1", "1", "unchanged", "817", "Bacteroides fragilis", "species"),
        ],
    )
    records = module.load_bugsigdb_taxa_records(taxa, full_dump)
    audit = capsys.readouterr().out
    assert "input=5 retained=2 dropped_outside_corpus=2 dropped_invalid_direction=1" in audit
    assert "dropped_missing_from_dump=0" in audit
    assert "name_rank_fallback=1" in audit
    assert records.attrs.get("audit_summary") == {
        "input": 5,
        "retained": 2,
        "dropped_outside_corpus": 2,
        "dropped_invalid_direction": 1,
        "dropped_missing_from_dump": 0,
        "name_rank_fallback": 1,
    }
    assert records["direction"].tolist() == ["decreased", "increased"]
    assert records["taxon_name"].tolist() == ["Escherichia coli", "Roseburia"]
    assert records["taxonomic_rank"].tolist() == ["species", "genus"]


def test_taxa_guild_reports_zero_fallback_and_nonzero_filter_loss(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    module = load_script_module("create_taxa_guild_heatmap.py")
    full_dump, taxa = write_all_host_run(tmp_path)
    records = module.load_bugsigdb_taxa_records(taxa, full_dump)
    audit = capsys.readouterr().out
    assert "input=3 retained=1 dropped_outside_corpus=2 dropped_invalid_direction=0" in audit
    assert "dropped_missing_from_dump=0" in audit
    assert "name_rank_fallback=0" in audit
    assert records.attrs.get("audit_summary") == {
        "input": 3,
        "retained": 1,
        "dropped_outside_corpus": 2,
        "dropped_invalid_direction": 0,
        "dropped_missing_from_dump": 0,
        "name_rank_fallback": 0,
    }


def test_taxa_guild_separates_and_rejects_dump_absent_signatures(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    """Dump-absent signatures are counted separately and fail closed (#903)."""
    module = load_script_module("create_taxa_guild_heatmap.py")
    full_dump, _ = write_all_host_run(tmp_path)
    taxa = write_taxa_table(
        tmp_path / "dump_absent.tsv",
        [
            ("study1", "1", "1", "decreased", "562", "old name", "genus"),
            ("study1", "1", "1", "increased", "841", "Roseburia", "genus"),
            ("study1", "1", "1", "unchanged", "562", "old name", "genus"),
            ("study2", "1", "1", "increased", "573", "Klebsiella pneumoniae", "species"),
            ("study99", "1", "1", "increased", "817", "Bacteroides fragilis", "species"),
        ],
    )
    with pytest.raises(ValueError, match=r"missing from .*bsdb:study99-1-1"):
        module.load_bugsigdb_taxa_records(taxa, full_dump)
    audit = capsys.readouterr().out
    assert (
        "BugSigDB taxon-row audit: input=5 retained=2 "
        "dropped_outside_corpus=1 dropped_invalid_direction=1 "
        "dropped_missing_from_dump=1 name_rank_fallback=1"
    ) in audit


def test_taxa_guild_subset_mode_fails_when_rows_are_dropped_outside_corpus(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    """A disease_vs_comparison subset run fails if any row falls outside the corpus (#903)."""
    module = load_script_module("create_taxa_guild_heatmap.py")
    arguments = write_guild_run(tmp_path)
    full_dump_path = tmp_path / "full_dump.csv"
    taxa_path = tmp_path / "bugsigdb_taxa.tsv"
    mouse_row = dump_row("bsdb:study9/1/1", "increased", PARKINSONS, "Mus musculus", "16S", "562")
    with full_dump_path.open("a", encoding="utf-8") as handle:
        handle.write(",".join(mouse_row) + "\n")
    with taxa_path.open("a", encoding="utf-8") as handle:
        handle.write(
            "bsdb:study9\tbsdb:study9-1\tbsdb:study9-1-1\tincreased\t"
            "NCBITaxon:562\tEscherichia coli\tspecies\n"
        )

    raw_records = module.load_bugsigdb_taxa_records(
        taxa_path, full_dump_path, direction_basis="group_1_vs_group_0"
    )
    raw_audit = capsys.readouterr().out
    expected_drop_fragment = (
        "dropped_outside_corpus=1 dropped_invalid_direction=1 dropped_missing_from_dump=0"
    )
    assert expected_drop_fragment in raw_audit
    assert len(raw_records) == 7

    expected_subset_err = (
        r"direction_basis='disease_vs_comparison' dropped 1 row\(s\) "
        r"outside the Homo sapiens 16S or WMS corpus.*bsdb:study9-1-1"
    )
    with pytest.raises(ValueError, match=expected_subset_err):
        module.load_bugsigdb_taxa_records(
            taxa_path, full_dump_path, direction_basis="disease_vs_comparison"
        )
    subset_audit = capsys.readouterr().out
    assert expected_drop_fragment in subset_audit

    with pytest.raises(ValueError, match=expected_subset_err):
        module.load_bugsigdb_taxa_summary(
            taxa_path, "species", [], full_dump_path, direction_basis="disease_vs_comparison"
        )
    capsys.readouterr()

    monkeypatch.setattr(sys, "argv", [*arguments, "--direction-basis", "disease_vs_comparison"])
    with pytest.raises(ValueError, match=expected_subset_err):
        module.main()
    assert not (tmp_path / "matrix.tsv").exists()


def test_taxa_guild_rejects_unknown_direction_basis(tmp_path: Path) -> None:
    """Unknown direction_basis values fail closed in load_bugsigdb_taxa_records (#903)."""
    module = load_script_module("create_taxa_guild_heatmap.py")
    full_dump_path, taxa_path = write_subset_run(tmp_path)
    with pytest.raises(ValueError, match="Unknown direction_basis"):
        module.load_bugsigdb_taxa_records(taxa_path, full_dump_path, direction_basis="invalid")


def test_taxa_guild_fails_without_the_full_dump(tmp_path: Path) -> None:
    """Without the dump no corpus rule applies, so nothing falls back to every host (#747)."""
    module = load_script_module("create_taxa_guild_heatmap.py")
    _, taxa_path = write_all_host_run(tmp_path)

    with pytest.raises(FileNotFoundError, match="is missing; it decides which signatures"):
        module.load_bugsigdb_taxa_records(taxa_path, tmp_path / "missing_full_dump.csv")


def test_taxa_guild_fails_when_no_table_row_is_a_corpus_signature(tmp_path: Path) -> None:
    """A taxa table with no row in the dump's corpus signatures fails, not plots nothing."""
    module = load_script_module("create_taxa_guild_heatmap.py")
    full_dump_path, _ = write_all_host_run(tmp_path)
    mouse_only = write_taxa_table(
        tmp_path / "mouse_taxa.tsv",
        [("study2", "1", "1", "increased", "573", "Klebsiella pneumoniae", "species")],
    )

    with pytest.raises(ValueError, match="has no increased or decreased taxon rows in the"):
        module.load_bugsigdb_taxa_records(mouse_only, full_dump_path)


def test_condition_taxon_fails_when_no_table_experiment_has_a_dump_condition(
    tmp_path: Path,
) -> None:
    """A taxa table whose experiments the dump does not label fails, not plots nothing."""
    module = load_script_module("create_condition_taxon_heatmap.py")
    full_dump_path, _ = write_subset_run(tmp_path)
    unlabelled = write_taxa_table(
        tmp_path / "unlabelled_taxa.tsv",
        [("study9", "1", "1", "increased", "841", "Roseburia", "genus")],
    )

    with pytest.raises(ValueError, match="condition labels for the experiments in"):
        module.build_condition_genus_matrix(unlabelled, full_dump_path, 2, 10)


def test_condition_taxon_cuts_break_ties_by_name(tmp_path: Path) -> None:
    """Both top-N cuts rank by study count, then by name, so a tie lands the same way (#794).

    Sixteen conditions tie at two studies across the condition cut, and 24 genera tie at
    one study across the genus cut.
    """
    module = load_script_module("create_condition_taxon_heatmap.py")
    full_dump_path, taxa_path = write_tied_run(tmp_path)

    matrix, study_counts = module.build_condition_genus_matrix(
        taxa_path, full_dump_path, top_conditions=6, top_taxa=6
    )

    assert study_counts.to_dict() == {
        **{f"Condition {n:02d}": 3 for n in range(1, 5)},
        "Condition 05": 2,
        "Condition 06": 2,
    }
    assert list(matrix.index) == [f"Condition {n:02d}" for n in range(1, 7)]
    assert sorted(matrix.columns) == [f"Genus {n:02d}" for n in range(6)]


def test_condition_taxon_conditions_and_denominators_come_from_the_subset(
    tmp_path: Path,
) -> None:
    """Condition ranking and study denominators count the subset's experiments only (#768).

    In the dump, obesity has four studies and Parkinson's disease three; the subset holds
    two Parkinson's disease studies and one multiple sclerosis study.
    """
    module = load_script_module("create_condition_taxon_heatmap.py")
    full_dump_path, taxa_path = write_subset_run(tmp_path)

    matrix, study_counts = module.build_condition_genus_matrix(
        taxa_path, full_dump_path, top_conditions=2, top_taxa=10
    )

    assert study_counts.to_dict() == {PARKINSONS: 2, SCLEROSIS: 1}
    assert sorted(matrix.columns) == ["Blautia", "Roseburia"]
    assert matrix.loc[PARKINSONS, ["Roseburia", "Blautia"]].tolist() == [0.5, 0.5]
    assert matrix.loc[SCLEROSIS, ["Roseburia", "Blautia"]].tolist() == [1.0, 0.0]


def test_condition_taxon_pairs_keep_human_16s_and_shotgun_experiments(tmp_path: Path) -> None:
    """ITS and untyped human experiments are outside the corpus (#742)."""
    module = load_script_module("create_condition_taxon_heatmap.py")
    full_dump_path = tmp_path / "full_dump.csv"
    full_dump_path.write_text(
        "\n".join(
            [
                "# comment",
                "BSDB ID,Condition,Host species,Sequencing type",
                "bsdb:study1/1/1,Colorectal cancer,Homo sapiens,16S",
                "bsdb:study1/2/1,Colorectal cancer,Mus musculus,16S",
                "bsdb:study2/1/1,Obesity,Homo sapiens,WMS",
                "bsdb:study2/2/1,Obesity,Homo sapiens,ITS / ITS2",
                "bsdb:study3/1/1,Obesity,Homo sapiens,NA",
            ]
        ),
        encoding="utf-8",
    )

    pairs = module.load_study_condition_pairs(full_dump_path)

    assert pairs.to_dict("records") == [
        {
            "study_id": "bsdb:study1",
            "experiment_id": "bsdb:study1-1",
            "condition": "Colorectal cancer",
        },
        {
            "study_id": "bsdb:study2",
            "experiment_id": "bsdb:study2-1",
            "condition": "Obesity",
        },
    ]


def test_clustered_heatmap_matrix_keeps_human_16s_and_shotgun_experiments(
    tmp_path: Path,
) -> None:
    """A human 18S experiment is outside the corpus (#742)."""
    module = load_script_module("create_clustered_heatmap.py")
    full_dump_path = tmp_path / "full_dump.csv"
    full_dump_path.write_text(
        "\n".join(
            [
                "# comment",
                "BSDB ID,Host species,Sequencing type",
                "bsdb:study1/1/1,Homo sapiens,16S",
                "bsdb:study1/2/1,Mus musculus,16S",
                "bsdb:study1/3/1,Homo sapiens,18S",
            ]
        ),
        encoding="utf-8",
    )
    taxa_path = tmp_path / "taxa.tsv"
    taxa_path.write_text(
        "\n".join(
            [
                "study_id\texperiment_id\tdirection\ttaxon_name\ttaxonomic_rank",
                "bsdb:study1\tbsdb:study1-1\tincreased\tEscherichia\tgenus",
                "bsdb:study1\tbsdb:study1-2\tincreased\tKlebsiella\tgenus",
                "bsdb:study1\tbsdb:study1-3\tincreased\tCandida\tgenus",
            ]
        ),
        encoding="utf-8",
    )

    matrix, inc_dec = module.build_binary_matrix(
        taxa_path,
        top_taxa=10,
        max_profiles=10,
        full_dump_path=full_dump_path,
    )

    assert list(matrix.index) == ["bsdb:study1|bsdb:study1-1|inc"]
    assert list(matrix.columns) == ["Escherichia"]
    assert inc_dec.to_dict() == {"bsdb:study1|bsdb:study1-1|inc": "inc"}


def test_an_export_without_sequencing_types_fails_instead_of_dropping_the_filters(
    tmp_path: Path,
) -> None:
    """With no corpus row, both heatmaps fail rather than keep every host (#753)."""
    full_dump_path = tmp_path / "full_dump.csv"
    full_dump_path.write_text(
        "\n".join(
            [
                "BSDB ID,Abundance in Group 1,Host species,NCBI Taxonomy IDs,MetaPhlAn taxon names",
                "bsdb:study1/1/1,increased,Homo sapiens,562,s__Escherichia coli",
                "bsdb:study1/2/1,increased,Mus musculus,573,s__Klebsiella pneumoniae",
            ]
        ),
        encoding="utf-8",
    )
    taxa_path = tmp_path / "taxa.tsv"
    taxa_path.write_text(
        "study_id\texperiment_id\tdirection\ttaxon_name\ttaxonomic_rank\n"
        "bsdb:study1\tbsdb:study1-2\tincreased\tKlebsiella\tgenus\n",
        encoding="utf-8",
    )
    clustered = load_script_module("create_clustered_heatmap.py")
    with pytest.raises(ValueError, match="no Homo sapiens 16S or WMS rows"):
        clustered.build_binary_matrix(
            taxa_path, top_taxa=10, max_profiles=10, full_dump_path=full_dump_path
        )
    guild_taxa_path = write_taxa_table(
        tmp_path / "bugsigdb_taxa.tsv",
        [
            ("study1", "1", "1", "increased", "562", "Escherichia coli", "species"),
            ("study1", "2", "1", "increased", "573", "Klebsiella pneumoniae", "species"),
        ],
    )
    guild = load_script_module("create_taxa_guild_heatmap.py")
    with pytest.raises(ValueError, match="no Homo sapiens 16S or WMS taxon rows"):
        guild.load_bugsigdb_taxa_records(guild_taxa_path, full_dump_path)


@pytest.mark.parametrize("missing", [None, "absent.csv"])
def test_genus_heatmap_requires_dump_instead_of_falling_back_to_all_hosts(
    tmp_path: Path,
    missing: str | None,
) -> None:
    module = load_script_module("create_clustered_heatmap.py")
    path = None if missing is None else tmp_path / missing
    with pytest.raises((ValueError, FileNotFoundError), match=r"full_dump|absent\.csv"):
        module.load_human_experiment_ids(path)


def test_genus_missing_dump_fails_before_replacing_existing_outputs(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    import sys

    module = load_script_module("create_clustered_heatmap.py")
    taxa = write_taxa_table(
        tmp_path / "taxa.tsv",
        [
            ("study1", "1", "1", "increased", "841", "Roseburia", "genus"),
            ("study2", "1", "1", "increased", "572511", "Blautia", "genus"),
        ],
    )
    matrix = tmp_path / "existing.tsv"
    figure = tmp_path / "existing.png"
    matrix.write_text("existing matrix\n", encoding="utf-8")
    figure.write_bytes(b"existing figure\n")
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "create_clustered_heatmap.py",
            "--input",
            str(taxa),
            "--full-dump-input",
            str(tmp_path / "absent.csv"),
            "--output",
            str(figure),
            "--matrix-output",
            str(matrix),
        ],
    )
    with pytest.raises(FileNotFoundError, match=r"absent\.csv"):
        module.main()
    assert matrix.read_text(encoding="utf-8") == "existing matrix\n"
    assert figure.read_bytes() == b"existing figure\n"
