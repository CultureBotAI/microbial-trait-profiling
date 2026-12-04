"""The HIV condition aliases and the contrast audit that condition strata read (#2605)."""

from __future__ import annotations

import pandas as pd
import pytest

from mtp.cellulose_decr.analysis import CONDITION_SYNONYMS, CONDITIONS
from mtp.condition_harmonization import (
    GROUPS_HIV_VS_CONTROL_ONLY,
    HIV_VS_CONTROL,
    SCOPES,
    condition_strata,
    group_strata,
    read_aliases,
    read_audit,
    with_contrast_scope,
)
from mtp.guild_maps import build_figure_matrix
from mtp.paths import REPO_ROOT
from mtp.trait_guilds import Profile

METADATA = REPO_ROOT / "trait-visualization/study_trait_profile_study_metadata.tsv"


def audited(scope: str, condition: str) -> pd.Series:
    audit = read_audit().reset_index()
    return audit[(audit["scope"] == scope) & (audit["condition"] == condition)].iloc[0]


def frame(*rows: pd.Series | dict[str, str]) -> pd.DataFrame:
    columns = ["experiment_id", "condition", "group_0_name", "group_1_name"]
    return pd.DataFrame([dict(row) for row in rows])[columns].reset_index(drop=True)


OTHER = {
    "experiment_id": "bsdb:1-1",
    "condition": "Asthma",
    "group_0_name": "Asthma on drug A",
    "group_1_name": "Asthma on drug B",
}


def test_aliases_match_the_cellulose_analysis() -> None:
    """cellulose_decr keeps its own list (#561); the two must name the same labels."""
    hiv = CONDITIONS["HIV"]
    assert read_aliases() == {hiv: hiv} | dict.fromkeys(CONDITION_SYNONYMS["HIV"], hiv)


def test_audit_covers_the_committed_corpus_and_gives_reasons() -> None:
    metadata = pd.read_csv(METADATA, sep="\t", index_col=0)
    audit = read_audit()
    aliased = metadata[metadata["condition"].isin(read_aliases())]
    assert set(aliased["experiment_id"]) <= set(audit.index)
    scoped = with_contrast_scope(metadata)
    changed = scoped["harmonized_condition"] != metadata["condition"]
    assert set(scoped.loc[changed, "condition"]) == set(read_aliases()) - {"HIV infection"}
    assert set(scoped.loc[changed, "harmonized_condition"]) == {"HIV infection"}
    assert (scoped["contrast_scope"] != "").equals(metadata["condition"].isin(read_aliases()))
    assert audit["scope"].value_counts().to_dict() == dict(zip(SCOPES, (45, 18, 7), strict=True))
    assert (audit[["description", "reason"]].map(len) > 0).all(axis=None)


def test_biomarker_associations_are_not_hiv_vs_control() -> None:
    """Their groups are named HIV-infected and HIV-uninfected, but their signatures are taxa linked
    to inflammation markers within each group, as the BugSigDB description says (#2656)."""
    audit = read_audit().loc[["bsdb:38045684-3", "bsdb:38045684-4"]]
    assert audit["description"].str.endswith("after stratification by HIV infection status.").all()
    assert set(audit["scope"]) == {"neither"}


def test_condition_strata_merge_labels_and_drop_other_hiv_contrasts() -> None:
    virus = audited(HIV_VS_CONTROL, "Human immunodeficiency virus")
    infection = audited(HIV_VS_CONTROL, "HIV infection")
    within = audited("within_hiv", "HIV-1 infection")
    neither = audited("neither", "HIV infection")
    rows = frame(virus, infection, within, neither, OTHER)
    before = rows.copy()

    strata = condition_strata(rows)
    assert strata["condition"].tolist() == ["HIV infection", "HIV infection", "Asthma"]
    assert strata["experiment_id"].tolist() == [
        virus["experiment_id"],
        infection["experiment_id"],
        "bsdb:1-1",
    ]
    assert list(strata.columns) == list(rows.columns)
    assert condition_strata(rows, all_contrasts=True)["condition"].tolist() == [
        *["HIV infection"] * 4,
        "Asthma",
    ]
    pd.testing.assert_frame_equal(rows, before)


def test_condition_groups_keep_every_hiv_comparison() -> None:
    rows = frame(audited("within_hiv", "HIV infection"), OTHER)
    assert group_strata(rows, hiv_vs_control_only=False) is rows
    assert group_strata(rows, hiv_vs_control_only=True)["condition"].tolist() == ["Asthma"]


def test_grouped_sensitivity_table_matches_the_grouped_screen() -> None:
    folder = REPO_ROOT / "trait-visualization/trait-profile-investigation/six-shared-traits"
    sensitivity = pd.read_csv(folder / "six_shared_trait_grouped_hiv_sensitivity.tsv", sep="\t")
    screen = pd.read_csv(
        folder / "six_shared_trait_condition_body_site_direction_contrasts.tsv", sep="\t"
    )
    key = ["view_key", "condition", "body_site_group", "trait_id"]
    both = sensitivity.merge(screen, on=key, validate="one_to_one")
    used = "hiv_vs_control" if GROUPS_HIV_VS_CONTROL_ONLY else "all_contrasts"
    grouped = screen[screen["view_key"] == "grouped_direction_contrast"]
    assert both[f"selected_after_bh_{used}"].sum() == grouped["selected_after_bh"].sum() > 0
    assert both[f"fisher_q_value_{used}"].to_numpy() == pytest.approx(
        both["fisher_q_value"].to_numpy(), rel=1e-4
    )
    moved = both.set_index(["condition", "trait_label_x"]).loc["Infectious disease"]
    assert moved["selected_after_bh_all_contrasts"].all()
    assert not moved["selected_after_bh_hiv_vs_control"].any()


def test_condition_maps_draw_one_hiv_row() -> None:
    profiles = [
        Profile(
            study_id=row["study_id"],
            experiment_id=row["experiment_id"],
            inc_dec=direction,
            condition=row["condition"],
            body_site="Feces",
            guild_counts={"aerobe": 1, "anaerobe": 1},
            total=4,
        )
        for row in (
            audited(HIV_VS_CONTROL, "Human immunodeficiency virus"),
            audited(HIV_VS_CONTROL, "HIV infection"),
            audited("within_hiv", "HIV-1 infection"),
        )
        for direction in ("inc", "dec")
    ]
    matrix = build_figure_matrix(profiles, min_studies=1, include_other_conditions=False)
    assert matrix.conditions == ["HIV infection"]


def test_new_columns_leave_the_recorded_label() -> None:
    virus = audited(HIV_VS_CONTROL, "Human immunodeficiency virus")
    scoped = with_contrast_scope(frame(virus, OTHER))
    assert scoped["condition"].tolist() == ["Human immunodeficiency virus", "Asthma"]
    assert scoped["harmonized_condition"].tolist() == ["HIV infection", "Asthma"]
    assert scoped["contrast_scope"].tolist() == [HIV_VS_CONTROL, ""]


def test_stops_on_an_experiment_the_audit_does_not_cover() -> None:
    rows = frame(OTHER | {"condition": "HIV infection"})
    with pytest.raises(ValueError, match=r"does not cover 1 experiments.* add its row"):
        condition_strata(rows)


@pytest.mark.parametrize("column", ["condition", "group_1_name"])
def test_stops_when_the_record_changed_after_the_audit(column: str) -> None:
    row = dict(audited(HIV_VS_CONTROL, "Human immunodeficiency virus"))
    changed = row | {column: "HIV infection"}
    with pytest.raises(ValueError, match=f"{column} differs"):
        condition_strata(frame(changed))
