"""The #2713 anatomy corrections reach the grouped condition-by-body-site maps."""

import importlib
import sys
from pathlib import Path

import pandas as pd
import pytest

from mtp.anatomical_15site_cooccurrence import REGION_OVERRIDES

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

all_maps = importlib.import_module("create_all_bugsigdb_condition_body_site_maps")
guild_maps = importlib.import_module("create_condition_body_site_guild_maps")
oxygen_switches = importlib.import_module("investigate_taxa_oxygen_switches")

EXPECTED = {
    "bsdb:39469457-5": "Stomach / esophagus",
    "bsdb:33565055-1": "Skin",
    "bsdb:33565055-3": "Skin",
    "bsdb:33565055-4": "Skin",
    "bsdb:33879972-2": "Lower GI tract",
    "bsdb:40013792-1": "Lower GI tract",
}


def _corrected_profiles() -> pd.DataFrame:
    return pd.DataFrame(
        [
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
    )


def test_all_six_experiments_take_their_verified_group() -> None:
    profiles = _corrected_profiles()
    assert set(profiles["experiment_id"]) == set(EXPECTED)
    labels = guild_maps.v3_body_site_display_labels(profiles, guild_maps.FACULTATIVE_CONFIG)
    assert dict(zip(profiles["experiment_id"], (x for x, _ in labels), strict=True)) == EXPECTED
    assert all("#2713" in rule for _, rule in labels)


def test_the_all_bugsigdb_maps_audit_the_correction() -> None:
    source, _, rollups = all_maps.add_v3_display_rollups(_corrected_profiles())
    assert dict(zip(source["experiment_id"], source["body_site_display"], strict=True)) == EXPECTED
    assert rollups["body_site_rollup_rule"].str.contains("#2713").all()


def test_the_oxygen_switch_metadata_is_corrected(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    path = tmp_path / "metadata.tsv"
    _corrected_profiles().to_csv(path, sep="\t")
    monkeypatch.setattr(oxygen_switches, "PROFILE_METADATA_PATH", path)
    metadata = oxygen_switches.load_profile_metadata()
    assert (
        dict(zip(metadata["experiment_id"], metadata["body_site_display"], strict=True)) == EXPECTED
    )


@pytest.mark.parametrize("site", sorted({site for site, _ in REGION_OVERRIDES.values()}))
def test_the_same_label_in_another_study_is_not_corrected(site: str) -> None:
    other = pd.DataFrame(
        [{"study_id": "bsdb:1", "body_site": site, "body_site_group": "Other"}],
    )
    config = guild_maps.FACULTATIVE_CONFIG
    assert guild_maps.v3_body_site_display_labels(other, config) == [
        guild_maps.v3_body_site_display_label(site, "Other", config)
    ]
