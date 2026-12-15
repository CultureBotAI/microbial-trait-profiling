"""The #2713 and #2869 anatomy corrections reach the grouped condition-by-body-site maps."""

import importlib
import sys
from pathlib import Path

import pandas as pd
import pytest

from mtp.anatomical_15site_cooccurrence import REGION_OVERRIDES

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "scripts"))

all_maps = importlib.import_module("create_all_bugsigdb_condition_body_site_maps")
guild_maps = importlib.import_module("create_condition_body_site_guild_maps")
oxygen_switches = importlib.import_module("investigate_taxa_oxygen_switches")

EXPECTED_PAIRED = {
    "bsdb:39469457-5": "Stomach / esophagus",
    "bsdb:33565055-1": "Skin",
    "bsdb:33565055-3": "Skin",
    "bsdb:33565055-4": "Skin",
    "bsdb:33879972-2": "Lower GI tract",
    "bsdb:40013792-1": "Lower GI tract",
}
EXPECTED_UNPAIRED = {
    "bsdb:33565055-2": "Skin",
    "bsdb:33879972-1": "Lower GI tract",
}
EXPECTED_ALL = EXPECTED_PAIRED | EXPECTED_UNPAIRED


def _corrected_profiles() -> pd.DataFrame:
    paired_rows = [
        {
            "study_id": study,
            "experiment_id": experiment,
            "inc_dec": direction,
            "condition": "Acne",
            "body_site": site,
            "body_site_group": "Other",
            "host_species": "Homo sapiens",
            "title": "",
            "direction_label": direction,
        }
        for (study, experiment), (site, _region) in REGION_OVERRIDES.items()
        for direction in ("inc", "dec")
    ]
    unpaired_rows = [
        {
            "study_id": "bsdb:33565055",
            "experiment_id": "bsdb:33565055-2",
            "inc_dec": "dec",
            "condition": "Acne",
            "body_site": "Cheek,Forehead",
            "body_site_group": "Other",
            "host_species": "Homo sapiens",
            "title": "",
            "direction_label": "decreased",
        },
        {
            "study_id": "bsdb:33879972",
            "experiment_id": "bsdb:33879972-1",
            "inc_dec": "inc",
            "condition": "Chronic constipation",
            "body_site": "Mucus",
            "body_site_group": "Other",
            "host_species": "Homo sapiens",
            "title": "",
            "direction_label": "increased",
        },
    ]
    return pd.DataFrame([*paired_rows, *unpaired_rows])


def test_all_eight_verified_experiments_take_their_verified_group() -> None:
    profiles = _corrected_profiles()
    assert set(profiles["experiment_id"]) == set(EXPECTED_ALL)
    labels = guild_maps.v3_body_site_display_labels(profiles, guild_maps.FACULTATIVE_CONFIG)
    assert dict(zip(profiles["experiment_id"], (x for x, _ in labels), strict=True)) == EXPECTED_ALL
    assert all("#2713" in rule for _, rule in labels)


def test_the_all_bugsigdb_maps_audit_the_correction() -> None:
    source, _, rollups = all_maps.add_v3_display_rollups(_corrected_profiles())
    assert (
        dict(zip(source["experiment_id"], source["body_site_display"], strict=True)) == EXPECTED_ALL
    )
    assert rollups["body_site_rollup_rule"].str.contains("#2713").all()


def test_the_oxygen_switch_metadata_is_corrected(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    path = tmp_path / "metadata.tsv"
    _corrected_profiles().to_csv(path, sep="\t")
    monkeypatch.setattr(oxygen_switches, "PROFILE_METADATA_PATH", path)
    metadata = oxygen_switches.load_profile_metadata()
    assert (
        dict(zip(metadata["experiment_id"], metadata["body_site_display"], strict=True))
        == EXPECTED_ALL
    )


@pytest.mark.parametrize("site", sorted({site for site, _ in REGION_OVERRIDES.values()}))
def test_the_same_label_in_another_study_is_not_corrected(site: str) -> None:
    other = pd.DataFrame(
        [
            {
                "study_id": "bsdb:1",
                "experiment_id": "bsdb:1-1",
                "body_site": site,
                "body_site_group": "Other",
            }
        ],
    )
    config = guild_maps.FACULTATIVE_CONFIG
    assert guild_maps.v3_body_site_display_labels(other, config) == [
        guild_maps.v3_body_site_display_label(site, "Other", config)
    ]


@pytest.mark.parametrize(
    ("study_id", "experiment_id", "site"),
    [
        ("bsdb:33565055", "bsdb:33565055-99", "Cheek,Forehead"),
        ("bsdb:33879972", "bsdb:33879972-99", "Mucus"),
        ("bsdb:39469457", "bsdb:39469457-99", "Mucosa of pyloric antrum"),
        ("bsdb:40013792", "bsdb:40013792-99", "Mucosa"),
    ],
)
def test_unverified_experiment_in_same_study_is_not_labelled_source_verified(
    study_id: str, experiment_id: str, site: str
) -> None:
    unverified = pd.DataFrame(
        [
            {
                "study_id": study_id,
                "experiment_id": experiment_id,
                "body_site": site,
                "body_site_group": "Other",
            }
        ]
    )
    config = guild_maps.FACULTATIVE_CONFIG
    labels = guild_maps.v3_body_site_display_labels(unverified, config)
    assert labels == [guild_maps.v3_body_site_display_label(site, "Other", config)]
    assert all("#2713" not in rule for _, rule in labels)


def test_changed_source_label_for_verified_experiment_raises() -> None:
    changed = pd.DataFrame(
        [
            {
                "study_id": "bsdb:33879972",
                "experiment_id": "bsdb:33879972-1",
                "body_site": "Feces",
                "body_site_group": "Feces",
            }
        ]
    )
    with pytest.raises(ValueError, match="Source body site changed for bsdb:33879972-1"):
        guild_maps.v3_body_site_display_labels(changed, guild_maps.FACULTATIVE_CONFIG)


def test_every_verified_experiment_is_recorded_in_methods_evidence_table() -> None:
    methods_doc = (REPO_ROOT / "methods" / "anatomical_15site_cooccurrence_and_supp.md").read_text(
        encoding="utf-8"
    )
    assert set(guild_maps.VERIFIED_BODY_SITES) == {
        ("bsdb:39469457", "bsdb:39469457-5"),
        ("bsdb:33565055", "bsdb:33565055-1"),
        ("bsdb:33565055", "bsdb:33565055-2"),
        ("bsdb:33565055", "bsdb:33565055-3"),
        ("bsdb:33565055", "bsdb:33565055-4"),
        ("bsdb:33879972", "bsdb:33879972-1"),
        ("bsdb:33879972", "bsdb:33879972-2"),
        ("bsdb:40013792", "bsdb:40013792-1"),
    }
    for explicit_id in (
        "39469457-5",
        "33565055-1",
        "33565055-2",
        "33879972-1",
        "33879972-2",
        "40013792-1",
    ):
        assert explicit_id in methods_doc
    assert "33565055-1, -3, -4" in methods_doc
