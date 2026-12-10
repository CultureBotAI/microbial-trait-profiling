"""The figure provenance YAML is written from the run's tables and checked against them (#2594)."""

from __future__ import annotations

import csv
import importlib.util
import json
import sys
from datetime import UTC, datetime, timedelta
from pathlib import Path
from types import ModuleType
from typing import Any

import pytest
import yaml
from git import Actor, Repo
from linkml.validator import validate

from mtp import figure_provenance as fp
from mtp.paths import file_sha256

REPO = Path(__file__).resolve().parents[1]
T1, T2, T3 = "METPO:1000608", "METPO:2000103|GO:0030245", "METPO:1000603"
# The 17 October file's commit, 402ef5c2, padded to a full id
OCTOBER_COMMIT = "402ef5c2" + "0" * 32


def _tsv(root: Path, rel: str, rows: list[dict[str, Any]], comments: tuple[str, ...] = ()) -> None:
    path = root / rel
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        handle.writelines(f"# {line}\n" for line in comments)
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def _stats(stratum: str, q: tuple[str, str, str]) -> list[dict[str, Any]]:
    return [
        {
            "trait": trait,
            "trait_label": f"label {trait}",
            "stratum": stratum,
            "pair_count": 3,
            "profile_count": 6,
            "study_count": 2,
            "study_mean_increased_minus_decreased": mean,
            "study_ci95_lower": -0.1,
            "study_ci95_upper": 0.4,
            "study_t_statistic": 2.5,
            "study_p_value": 0.001,
            "study_q_value": q_value,
            "study_test_status": "tested",
            "correction_method": "BH",
            "correction_family_size": sum(value != "NA" for value in q),
            "mean_increased_minus_decreased": 0.1,
            "t_statistic": 1.5,
            "p_value": 0.01,
            "q_value": 0.02,
        }
        for trait, mean, q_value in zip((T1, T2, T3), (0.2, -0.3, 0.1), q, strict=True)
    ]


def _screen_row(trait: str, slug: str, up: int, down: int, bh: str) -> dict[str, Any]:
    return {
        "trait": trait,
        "term_id": trait,
        "trait_label": f"label {trait}",
        "in_table1": "true" if slug else "false",
        "table1_slug": slug,
        "studies_up": up,
        "studies_down": down,
        "studies_tied": 1,
        "studies_scored": up + down,
        "share_up": up / (up + down),
        "ci_low": 0.1,
        "ci_high": 0.9,
        "binomial_p": 0.001,
        "bh_q_nominal": bh,
        "by_q_nominal": bh,
        "by_q_effective": bh,
        "test_status": "tested",
        "family_id": "trait-direction-screen-v1",
        "family_size_nominal": 3,
        "family_size_effective": 2,
    }


def _ora(trait: str, rank: int, direction: str) -> dict[str, Any]:
    return {
        "rank": rank,
        "trait": trait,
        "net_direction": direction,
        "inc_hits": 3 if direction == "inc" else 1,
        "dec_hits": 1 if direction == "inc" else 3,
        "best_qvalue": 1e-5,
        "hit_rows": 4,
        "mean_fold": 2.5,
        "n_profiles_tested": 4,
        "best_pvalue": 1e-7,
    }


def make_run(root: Path) -> str:
    """A tiny input root holding every table the YAML reads, committed; returns the commit."""
    (root / "data/raw").mkdir(parents=True)
    (root / fp.DOWNLOAD_PROVENANCE).write_text(
        json.dumps(
            {
                "bugsigdb_release": {
                    "version": "v1.3.1",
                    "doi": "10.5281/zenodo.19740674",
                    "bugsigdb_snapshot": "2026-04-24_00:41_UTC",
                }
            }
        )
    )
    (root / "data/kg-microbe").mkdir(parents=True)
    (root / fp.KG_PROVENANCE).write_text(
        json.dumps(
            {
                "release": "20260120",
                "files": {
                    "merged-kg_nodes.tsv": {"md5": "n" * 32},
                    "merged-kg_edges.tsv": {"md5": "e" * 32},
                },
            }
        )
    )
    # Two studies; experiment e3 has only its increased profile
    metadata = [
        {
            "study_id": study,
            "experiment_id": experiment,
            "inc_dec": side,
            "host_species": "Homo sapiens",
        }
        for study, experiment, side in (
            ("s1", "e1", "inc"),
            ("s1", "e1", "dec"),
            ("s1", "e2", "inc"),
            ("s1", "e2", "dec"),
            ("s2", "e3", "inc"),
        )
    ]
    _tsv(root, fp.METADATA, metadata)
    wide = [
        {
            "study_id": m["study_id"],
            "experiment_id": m["experiment_id"],
            "inc_dec": m["inc_dec"],
            T1: 1,
        }
        for m in metadata
    ]
    _tsv(root, fp.WIDE, wide)
    _tsv(root, fp.ORA_WIDE, wide)
    _tsv(
        root,
        fp.TRAIT_MATRIX,
        [{"taxon_id": "NCBITaxon:1", "taxon_name": "a", "taxonomic_rank": "species", T1: 1, T2: 0}],
    )
    _tsv(
        root,
        fp.TRAIT_COLUMNS,
        [{"column_id": column} for column in (T1, T2, T3, "mediadive.medium:1")],
    )
    _tsv(root, fp.POOLED, _stats("pooled", ("0.01", "0.04", "0.2")))
    _tsv(root, fp.FECES, _stats("Feces", ("0.2", "0.01", "NA")))
    contrast = {
        "view_key": "grouped_direction_contrast",
        "condition": "Obesity",
        "body_site_group": "Feces",
        "condition_body_site_pair": "Obesity | Feces",
        "trait_id": T1,
        "trait_label": "label",
        "study_count": 4,
        "increased_profile_count": 5,
        "decreased_profile_count": 6,
        "increased_minus_decreased_positive_fraction": 0.3,
        "fisher_p_value": 0.001,
        "fisher_q_value": 0.01,
        "selected_after_bh": "True",
    }
    _tsv(
        root,
        fp.CONTRASTS,
        [
            contrast,
            {**contrast, "trait_id": T2, "fisher_q_value": 0.6, "selected_after_bh": "False"},
            {
                **contrast,
                "view_key": "individual_conditions_direction_contrast",
                "selected_after_bh": "False",
            },
        ],
    )
    pd_row = {
        "condition": "Parkinson's disease",
        "trait_id": T1,
        "trait": "label",
        "paired_study_count": 5,
        "mean_contrast": 0.4,
        "positive_study_count": 4,
        "negative_study_count": 1,
        "zero_study_count": 0,
        "direction": "increased",
        "p_value": 0.03,
        "q_value": 0.3,
        "bh_family_size": 6,
        "selected_after_bh": "False",
    }
    _tsv(root, fp.PD_TESTS, [pd_row, {**pd_row, "condition": "Obesity"}])
    header = ("Total-Tests-Performed: 120", "Total-Testable-Profiles: 4")
    _tsv(root, fp.ORA_RANKED, [_ora(T1, 1, "inc"), _ora(T3, 2, "dec")], header)
    _tsv(root, fp.DEPLETION_RANKED, [_ora(T2, 1, "mixed")], header)
    _tsv(
        root,
        fp.TABLE1_SHIFT,
        [
            {
                "trait": "facultatively_aerobic",
                "trait_label": "facultative (METPO:1000608)",
                "studies_up": 6,
                "studies_down": 2,
                "studies_tied": 1,
                "studies_scored": 8,
                "share_up": 0.75,
                "ci_low": 0.4,
                "ci_high": 0.9,
                "binomial_p": 0.1,
                "bh_q": 0.2,
                "family_id": "table1_six_fractions",
                "family_size": 6,
                "correction_method": "Benjamini-Hochberg",
            }
        ],
    )
    _tsv(
        root,
        fp.SCREEN,
        [
            _screen_row(T1, "facultatively_aerobic", 6, 2, "0.01"),
            _screen_row(T2, "cellulose_catabolic_process", 2, 6, "0.04"),
            _screen_row(T3, "", 5, 3, "0.3"),
        ],
    )
    _tsv(
        root,
        fp.LOG_RATIOS,
        [
            {
                "numerator": "facultatively_aerobic",
                "reference": "cellulose_catabolic_process",
                "studies_eligible": 2,
                "eligible_experiments": 3,
                "studies_scored": 2,
                "studies_up": 2,
                "studies_down": 0,
                "studies_tied": 0,
                "mean_log2_ratio_change": 0.7,
                "share_ratio_up": 1.0,
                "share_ci_low": 0.3,
                "share_ci_high": 1.0,
                "sign_p": 0.5,
                "by_q": 1.0,
                "correction_method": "Benjamini-Yekutieli",
                "family_size": 15,
            }
        ],
    )
    for artifact in fp.ARTIFACTS:
        if not (root / artifact.path).exists():
            _tsv(root, artifact.path, [{"column": "value"}, {"column": "other"}])
    repo = Repo.init(root)
    repo.index.add([fp.METADATA])
    when = "2026-11-01T00:00:00"
    author = Actor("fixture", "fixture@example.invalid")
    commit = repo.index.commit(
        "fixture", author=author, committer=author, author_date=when, commit_date=when
    )
    return commit.hexsha


@pytest.fixture
def run(tmp_path: Path) -> tuple[Path, str, Path]:
    root = tmp_path / "input-root"
    root.mkdir()
    commit = make_run(root)
    return root, commit, root / fp.PROVENANCE_RELPATH


def _write(root: Path, commit: str, output: Path) -> dict[str, Any]:
    assert fp.write_provenance(root, output, commit) == []
    return fp.load(output)


def test_writes_every_section_from_the_tables(run: tuple[Path, str, Path]) -> None:
    root, commit, output = run
    doc = _write(root, commit, output)
    assert doc["git_commit"] == commit
    assert doc["dataset_id"] == f"mtp_figure_provenance_{commit[:12]}"
    assert datetime.fromisoformat(doc["generated_at"]) > datetime(2026, 11, 1, tzinfo=UTC)
    # The file sits under the input root, so its paths are rooted there
    assert doc["path_basis"] == {"kind": "root-relative-v1", "root": "../../../.."}
    corpus = doc["corpus_provenance"]
    assert corpus["human_profile_rows_all"] == 5
    assert corpus["human_paired_studies"] == 1
    assert corpus["human_paired_experiments"] == 2
    assert corpus["human_paired_profiles"] == 4
    assert corpus["retained_biological_traits"] == 3
    assert corpus["mediadive_columns_excluded"] == 1
    assert corpus["wide_matrix_sha256"] == file_sha256(root / fp.WIDE)
    artifacts = {a["file_path"]: a for a in doc["data_artifacts"]}
    assert set(artifacts) == {a.path for a in fp.ARTIFACTS}
    assert artifacts[fp.POOLED]["row_count"] == 3
    # Comment lines are not rows
    assert artifacts[fp.ORA_RANKED]["row_count"] == 2
    assert artifacts[fp.ORA_RANKED]["sha256"] == file_sha256(root / fp.ORA_RANKED)
    text = output.read_text(encoding="utf-8")
    assert str(root) not in text


def test_statistical_results_take_family_sizes_from_the_data(
    run: tuple[Path, str, Path],
) -> None:
    root, commit, output = run
    results = _write(root, commit, output)["statistical_results"]
    families: dict[str, list[dict[str, Any]]] = {}
    for result in results:
        families.setdefault(result["family_id"], []).append(result)
    sizes = {family: {r["family_size"] for r in rows} for family, rows in families.items()}
    assert sizes == {
        "arm1_pooled_study_ttest": {3},
        "arm1_feces_study_ttest": {2},
        "arm1_grouped_direction_contrast": {2},
        "arm1_fecal_condition_x_trait_wilcoxon": {6},
        "arm2_global_profile_x_trait_enrichment": {120},
        "arm2_global_profile_x_trait_depletion": {120},
        "table1_six_fractions": {6},
        "trait-direction-screen-v1": {3},
        "arm3_table1_pairwise_log_ratios": {15},
    }
    # The declared selections: q <= 0.05, BH-selected contrasts, Parkinson's rows, all ORA
    assert [r["trait_curie"] for r in families["arm1_pooled_study_ttest"]] == [T1, T2]
    assert [r["direction"] for r in families["arm1_pooled_study_ttest"]] == [
        "increased",
        "decreased",
    ]
    assert [r["condition_label"] for r in families["arm1_fecal_condition_x_trait_wilcoxon"]] == [
        "Parkinson's disease"
    ]
    assert len(families["arm2_global_profile_x_trait_enrichment"]) == 2
    assert families["arm2_global_profile_x_trait_depletion"][0]["direction"] == "bidirectional"
    # Table 1 slugs become the screen's trait ids
    assert families["table1_six_fractions"][0]["trait_curie"] == T1
    (ratio,) = families["arm3_table1_pairwise_log_ratios"]
    assert (ratio["trait_curie"], ratio["reference_trait_curie"]) == (T1, T2)
    assert all(r["figures_reading_source_table"] == [] for r in results)
    # One label per trait id, the screen's; each table's own label is kept beside it (#2622)
    labels: dict[str, set[str]] = {}
    for result in results:
        labels.setdefault(result["trait_curie"], set()).add(result["trait_label"])
    assert labels == {T1: {f"label {T1}"}, T2: {f"label {T2}"}, T3: {f"label {T3}"}}
    assert ratio["trait_label"] == f"label {T1}"
    assert ratio["source_trait_label"] == "facultatively_aerobic"
    assert ratio["reference_trait_label"] == f"label {T2}"
    assert ratio["source_reference_trait_label"] == "cellulose_catabolic_process"
    assert "source_trait_label" not in families["arm2_global_profile_x_trait_enrichment"][0]


def test_three_arm_rows_cover_every_screened_trait(run: tuple[Path, str, Path]) -> None:
    root, commit, output = run
    rows = {
        r["trait_curie"]: r for r in _write(root, commit, output)["three_arm_trait_comparisons"]
    }
    assert set(rows) == {T1, T2, T3}
    assert rows[T1]["three_arm_status_summary"] == "table1"
    assert rows[T1]["concordant_across_all_three_arms"] is True
    assert rows[T1]["arm3_table1_family_bh_q"] == 0.2
    # Not in Table 1 and Arm 1 q 0.2: Plate VII does not draw it
    assert rows[T3]["three_arm_status_summary"] == "not_selected"
    assert rows[T3]["arm2_net_ora_direction"] == "decreased"


def test_git_branch_comes_from_git(run: tuple[Path, str, Path]) -> None:
    root, commit, output = run
    repo = Repo(root)
    assert _write(root, commit, output)["git_branch"] == repo.active_branch.name
    repo.git.checkout(commit, detach=True)
    repo.git.branch("-m", repo.heads[0].name, "work")
    assert fp.branch_of(root, commit) == "work"
    repo.git.branch("main", commit)
    assert fp.branch_of(root, commit) == "main"
    repo.git.branch("-D", "main", "work")
    assert fp.branch_of(root, commit) == "detached"


def test_arm1_family_size_must_match_its_column(run: tuple[Path, str, Path]) -> None:
    root, _, _ = run
    rows = _stats("pooled", ("0.01", "0.04", "0.2"))
    rows[0]["correction_family_size"] = 9
    _tsv(root, fp.POOLED, rows)
    with pytest.raises(ValueError, match="correction_family_size"):
        fp.statistical_results(root)


def test_written_yaml_matches_the_committed_schema(run: tuple[Path, str, Path]) -> None:
    root, commit, output = run
    doc = _write(root, commit, output)
    report = validate(doc, str(fp.SCHEMA_PATH), "FigureProvenanceDataset")
    assert [result.message for result in report.results] == []


def test_verifier_accepts_a_fresh_file_and_refuses_a_stale_one(
    run: tuple[Path, str, Path],
) -> None:
    root, commit, output = run
    doc = _write(root, commit, output)
    when = fp.commit_time(root, commit)

    def problems(document: dict[str, Any]) -> list[str]:
        return fp.verify_provenance(document, output, root, commit, when)

    assert problems(doc) == []
    # Figure links are the deck's, so they do not count
    doc["statistical_results"][0]["figures_reading_source_table"] = ["fig_slide_004"]
    assert any("figures_reading_source_table" in p for p in problems(doc))
    doc["statistical_results"][0]["figures_reading_source_table"] = []
    assert problems(doc) == []
    twice = [*doc["statistical_results"], doc["statistical_results"][0]]
    assert any("result_id repeated" in p for p in problems({**doc, "statistical_results": twice}))
    assert any("title" in p for p in problems({**doc, "title": "Another"}))
    assert any("git_branch" in p for p in problems({**doc, "git_branch": "elsewhere"}))
    assert any("git_commit" in p for p in problems({**doc, "git_commit": "402ef5c2" * 5}))
    early = (when - timedelta(days=1)).isoformat()
    assert any("predates commit" in p for p in problems({**doc, "generated_at": early}))
    assert any("not an ISO-8601" in p for p in problems({**doc, "generated_at": "2026-10-17"}))
    corpus = {**doc["corpus_provenance"], "human_paired_studies": 959}
    assert any("human_paired_studies" in p for p in problems({**doc, "corpus_provenance": corpus}))
    changed = [dict(r) for r in doc["statistical_results"]]
    changed[0]["q_value"] = 2.1e-6
    assert any(
        f"{changed[0]['result_id']}: q_value differ" in p
        for p in problems({**doc, "statistical_results": changed})
    )
    fewer = doc["three_arm_trait_comparisons"][:-1]
    assert any("1 missing" in p for p in problems({**doc, "three_arm_trait_comparisons": fewer}))


def test_verifier_refuses_a_file_once_a_table_changes(run: tuple[Path, str, Path]) -> None:
    root, commit, output = run
    doc = _write(root, commit, output)
    with (root / fp.ORA_RESULTS).open("a", encoding="utf-8") as handle:
        handle.write("third\n")
    found = fp.verify_provenance(doc, output, root, commit, fp.commit_time(root, commit))
    assert any("artifact" in p and "sha256" in p and "row_count" in p for p in found)


def test_october_shaped_file_is_refused(run: tuple[Path, str, Path]) -> None:
    """The 17 October file's top level, as the deck loaded it until #2594."""
    root, commit, output = run
    october = {
        "dataset_id": "mtp_v6_three_arm_figure_provenance_2026_10_17",
        "git_commit": OCTOBER_COMMIT,
        "generated_at": "2026-10-17T02:10:00-07:00",
        "corpus_provenance": {"human_paired_studies": 959},
        "data_artifacts": [],
        "three_arm_trait_comparisons": [],
        "statistical_results": [],
    }
    found = fp.verify_provenance(october, output, root, commit, fp.commit_time(root, commit))
    for expected in ("git_commit", "dataset_id", "predates commit", "path_basis", "human_paired"):
        assert any(expected in p for p in found), expected


def test_cli_writes_refuses_to_overwrite_and_verifies(
    run: tuple[Path, str, Path], capsys: pytest.CaptureFixture[str]
) -> None:
    root, commit, _ = run
    args = ["--input-root", str(root), "--commit", commit]
    assert fp.main(["write", *args]) == 0
    with pytest.raises(FileExistsError):
        fp.main(["write", *args])
    assert fp.main(["write", *args, "--overwrite"]) == 0
    assert fp.main(["verify", *args]) == 0
    (root / fp.SCREEN).write_text("trait\tterm_id\n", encoding="utf-8")
    assert fp.main(["verify", *args]) == 1
    assert "disagrees with disk" in capsys.readouterr().err


def _deck() -> ModuleType:
    spec = importlib.util.spec_from_file_location("deck_2594", REPO / "scripts/build_slide_deck.py")
    assert spec
    assert spec.loader
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def test_deck_reads_the_generated_file_and_refuses_a_stale_one(
    run: tuple[Path, str, Path], monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    root, commit, output = run
    deck = _deck()
    assert deck.DECK_DIR / "provenance" / deck.PROVENANCE_NAME == fp.PROVENANCE_RELPATH
    monkeypatch.setattr(deck, "COMMIT", commit)
    monkeypatch.setattr(deck, "REPO_ROOT", root)
    _write(root, commit, output)
    doc = yaml.safe_load(output.read_text(encoding="utf-8"))
    # An earlier build's output, with its figure records and consistent links
    doc["figures"] = [
        {"figure_id": "fig_slide_099", "input_data_files": [fp.TABLE1_SHIFT]},
    ]
    table1 = [r for r in doc["statistical_results"] if r["source_data_file"] == fp.TABLE1_SHIFT]
    for result in table1:
        result["figures_reading_source_table"] = ["fig_slide_099"]
    doc["figures"][0]["input_table_result_ids"] = [r["result_id"] for r in table1]
    output.write_text(yaml.safe_dump(doc), encoding="utf-8")
    loaded = deck.generated_provenance(output, root)
    # An earlier build's figure records and links are dropped
    assert "figures" not in loaded
    assert all(r["figures_reading_source_table"] == [] for r in loaded["statistical_results"])
    # Figures link the results of the tables they read and take their arm
    loaded["figures"] = [
        {
            "figure_id": "fig_slide_004",
            "analytical_arm": "cross_arm_synthesis",
            "input_data_files": [fp.SCREEN],
        },
        {
            "figure_id": "fig_slide_005",
            "analytical_arm": "cross_arm_synthesis",
            "input_data_files": [],
        },
    ]
    deck.link_figures(loaded)
    screen = [r for r in loaded["statistical_results"] if r["source_data_file"] == fp.SCREEN]
    assert screen
    # Every result of a table the figure reads, whichever rows it shows (#2620)
    assert all(r["figures_reading_source_table"] == ["fig_slide_004"] for r in screen)
    assert loaded["figures"][0]["input_table_result_ids"] == [r["result_id"] for r in screen]
    assert fp.link_problems(loaded) == []
    loaded["figures"][1]["input_table_result_ids"] = [screen[0]["result_id"]]
    assert fp.link_problems(loaded) == ["figures fig_slide_005: input_table_result_ids"]
    loaded["figures"][1]["input_table_result_ids"] = []
    assert loaded["figures"][0]["analytical_arm"] == "arm3_sign_and_logratio"
    assert loaded["figures"][1]["analytical_arm"] == "cross_arm_synthesis"
    # The deck's copy, written outside the input root, needs the root supplied
    elsewhere = tmp_path / "deck" / "provenance" / deck.PROVENANCE_NAME
    deck.write_figure_provenance(loaded, elsewhere, root)
    written = yaml.safe_load(elsewhere.read_text(encoding="utf-8"))
    assert written["path_basis"] == {"kind": "supplied-root-v1"}
    assert written["figures"][0]["figure_id"] == "fig_slide_004"
    # A stale file stops the build
    doc["git_commit"] = OCTOBER_COMMIT
    output.write_text(yaml.safe_dump(doc), encoding="utf-8")
    with pytest.raises(SystemExit, match="git_commit"):
        deck.generated_provenance(output, root)
    output.unlink()
    with pytest.raises(FileNotFoundError, match="just figure-provenance"):
        deck.generated_provenance(output, root)


def test_deck_prints_the_commit_the_recipe_records(capsys: pytest.CaptureFixture[str]) -> None:
    deck = _deck()
    assert deck.main(["--print-commit"]) == 0
    assert capsys.readouterr().out.strip() == deck.COMMIT


def test_the_table1_map_records_link_no_statistical_result(
    run: tuple[Path, str, Path], monkeypatch: pytest.MonkeyPatch
) -> None:
    """Main's Table 1 maps draw descriptive mean shares and no test, so under the generated
    provenance their records link no result: none of the tables they read is a result's
    source table (#2616, #2633)."""
    root, commit, output = run
    deck = _deck()
    monkeypatch.setattr(deck, "COMMIT", commit)
    monkeypatch.setattr(deck, "REPO_ROOT", root)
    _write(root, commit, output)
    loaded = deck.generated_provenance(output, root)
    sources = {r["source_data_file"] for r in loaded["statistical_results"]}
    assert not sources & set(deck.table1_map_quoted_tables())
    loaded["figures"] = [
        {
            "figure_id": f"fig_slide_{n:03d}",
            "analytical_arm": "cross_arm_synthesis",
            "figure_file_path": figure,
            "input_data_files": deck.table1_map_quoted_tables(),
        }
        for n, figure in enumerate(deck.TABLE1_MAP_FIGURES, start=24)
    ]
    # The direction-shift map reads the sign-test table, so it does link results
    loaded["figures"].append(
        {
            "figure_id": "fig_slide_021",
            "analytical_arm": "cross_arm_synthesis",
            "figure_file_path": "data/derived/table1_traits/table1_traits_direction_shift.png",
            "input_data_files": [fp.TABLE1_SHIFT],
        }
    )
    deck.link_figures(loaded)
    maps = [f for f in loaded["figures"] if f["figure_file_path"] in deck.TABLE1_MAP_FIGURES]
    assert len(maps) == 5
    assert all(f["input_table_result_ids"] == [] for f in maps)
    assert loaded["figures"][-1]["input_table_result_ids"]
    assert fp.link_problems(loaded) == []
