"""The HIV condition aliases and the contrast audit that condition strata read (#2605)."""

from __future__ import annotations

import pandas as pd
import pytest

from mtp.cellulose_decr.analysis import CONDITION_SYNONYMS, CONDITIONS
from mtp.condition_harmonization import (
    AUDIT_PATH,
    HIV_VS_CONTROL,
    SCOPES,
    condition_strata,
    read_aliases,
    read_audit,
    with_contrast_scope,
)
from mtp.paths import REPO_ROOT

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
    assert with_contrast_scope(metadata)["condition"].equals(metadata["condition"])
    assert audit["scope"].value_counts().to_dict() == dict(zip(SCOPES, (47, 18, 5), strict=True))
    assert (audit["reason"].str.len() > 0).all()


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


def test_new_columns_leave_the_recorded_label() -> None:
    virus = audited(HIV_VS_CONTROL, "Human immunodeficiency virus")
    scoped = with_contrast_scope(frame(virus, OTHER))
    assert scoped["condition"].tolist() == ["Human immunodeficiency virus", "Asthma"]
    assert scoped["harmonized_condition"].tolist() == ["HIV infection", "Asthma"]
    assert scoped["contrast_scope"].tolist() == [HIV_VS_CONTROL, ""]


def test_stops_on_an_experiment_the_audit_does_not_cover() -> None:
    rows = frame(OTHER | {"condition": "HIV infection"})
    with pytest.raises(ValueError, match=f"{AUDIT_PATH.name} does not cover 1 experiments"):
        condition_strata(rows)


@pytest.mark.parametrize("column", ["condition", "group_1_name"])
def test_stops_when_the_record_changed_after_the_audit(column: str) -> None:
    row = dict(audited(HIV_VS_CONTROL, "Human immunodeficiency virus"))
    changed = row | {column: "HIV infection"}
    with pytest.raises(ValueError, match=f"{column} differs"):
        condition_strata(frame(changed))
