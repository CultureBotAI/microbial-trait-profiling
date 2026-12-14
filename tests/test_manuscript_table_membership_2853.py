"""A correctly valued duplicate or mislabeled trait must not pass Table 1 review (#2853)."""

import importlib
from copy import deepcopy
from pathlib import Path

import pytest

from mtp.quoted_results import OraCalls


@pytest.mark.parametrize("change", ["q ≤ 0.05", "q < 0.001", "fold enrichment ≥ 1.1"])
def test_table1_thresholds_in_caption(monkeypatch: pytest.MonkeyPatch, change: str) -> None:
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "scripts/adhoc"))
    checker = importlib.import_module("issue1047_check_manuscript_tables")
    calls = OraCalls(tests=639540, calls=37324, p_threshold="0.001", fold="1.5")
    caption = (
        "Convergent traits pass both the paired test and ORA "
        "(BH q ≤ 0.001 and fold enrichment ≥ 1.5 in at least one list)."
    )
    checker.check_ora_caption(caption, calls)
    original = "fold enrichment ≥ 1.5" if change.startswith("fold") else "q ≤ 0.001"
    with pytest.raises(ValueError, match="Table 1 caption ORA rule"):
        checker.check_ora_caption(caption.replace(original, change), calls)


@pytest.mark.parametrize("mutation", ["duplicate", "rename", "move"])
def test_valid_numbers_do_not_mask_membership_errors(
    monkeypatch: pytest.MonkeyPatch, mutation: str
) -> None:
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "scripts/adhoc"))
    checker = importlib.import_module("issue1047_check_manuscript_tables")
    names = {"discovery": "first trait", "METPO:1000668": "coccus shaped", "ora": "third trait"}
    source = [
        {
            "trait": key,
            "trait_label": name,
            "study_t_q_by": "0.01" if key == "discovery" else "0.5",
            "study_t_q_bh": "0.5" if key == "ora" else "0.01",
            "study_mean_delta_z": "1",
            "noel_studies_up": "3",
            "noel_studies_down": "2",
            "noel_q_by_nominal": "0.5",
            "ora_enriched_inc": "1",
            "ora_enriched_dec": "0",
        }
        for key, name in names.items()
    ]
    observed = [["header"]]
    for heading, r in zip(
        ("Convergent", "Other reference traits", "ORA-only"), source, strict=True
    ):
        observed.append([heading])
        observed.append(
            [r["trait"], r["trait_label"], "1", "2", "1/0", f"1 ({r['study_t_q_by']})", "3/2 (0.5)"]
        )
    ora = [{"trait": key, "fold": "2"} for key in names]
    ranked = [{"trait": key} for key in names]
    checker.check_main(observed, source, ora, ranked)
    invalid = deepcopy(observed)
    if mutation == "duplicate":
        invalid.append(invalid[-1])
    elif mutation == "rename":
        invalid[-1][1] = "wrong label"
    else:
        invalid[2], invalid[4] = invalid[4], invalid[2]
    with pytest.raises(ValueError, match="Table 1"):
        checker.check_main(invalid, source, ora, ranked)
