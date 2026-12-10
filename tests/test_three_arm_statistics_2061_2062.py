"""Keep historical table citations and study-family attribution scoped (#2061/#2062)."""

from pathlib import Path

DOC = Path(__file__).resolve().parents[1] / "methods/three_arm_statistics.md"
TABLE_LINK = (
    "[`table1_trait_condition_body_site_maps.md`](table1_trait_condition_body_site_maps.md)"
)


def directional_cell(label: str) -> str:
    rows = [line for line in DOC.read_text().splitlines() if line.startswith(f"| {label} |")]
    assert len(rows) == 1
    return rows[0].split("|")[-2].strip()


def test_typical_n_table_citation() -> None:
    cell = directional_cell("Typical n per test")
    assert f"across the 317 `off`-scope candidates ({TABLE_LINK})" in cell
    assert "trait_direction_screen.md" not in cell
    assert "table1_direction_concordance.md" not in cell
    assert "not identified ([Vintage](#vintage)). 606 to 898 for the six of Table 1" in cell
    assert "932 total" in cell
    assert "519a095b" in cell
    assert "ties excluded" in cell


def test_limitations_table_referent() -> None:
    cell = directional_cell("Main limitations")
    assert f"across the 317 `off`-scope candidates in that table ({TABLE_LINK};" in cell
    assert "that historical screen" not in cell
    assert "trait_direction_screen.md" not in cell
    assert "table1_direction_concordance.md" not in cell
    assert "[Vintage](#vintage)" in cell


def test_study_family_helper_and_correction() -> None:
    text = DOC.read_text()
    start = text.index("Jed's transformed experiment-level mean")
    paragraph = " ".join(text[start:].split("\n\n", 1)[0].split())
    assert (
        "`mt-core-native-study-t` via `study_contrasts` in "
        "[`src/mtp/native_composition.py`](../src/mtp/native_composition.py), "
        "corrected in [`scripts/create_trait_profile_infographic.py`]"
        "(../scripts/create_trait_profile_infographic.py)"
    ) in paragraph
    assert "[#133]" in paragraph


def test_zero_total_exclusion_counts_name_their_matrix() -> None:
    """#2581: the 55-pair / 922-study exclusion is the pre-rerun `off` corpus's; the
    final rerun's `phenotype` matrix gives 43 pairs and 923 studies."""
    text = " ".join(DOC.read_text().split())
    assert "On the committed corpus the exclusion removes 55" not in text
    assert (
        "On that corpus the exclusion removed 55 of 2,257 experiment pairs and left 922 of "
        "932 studies. On the final rerun's `phenotype` matrix (`dd20b920…`) it removes 43 "
        "of the same 2,257 pairs and leaves 923 of 932 studies"
    ) in text
    assert "606 to 909 of 923 studies in the final rerun's shift table" in directional_cell(
        "Typical n per test"
    )


def test_taxon_influence_summary_scopes_its_pair_counts_to_its_run() -> None:
    """#2581: the 190-v2 summary's 2,202 / 922 counts are that run's, not the final rerun's."""
    results = DOC.parent / "table1_taxon_influence_results.md"
    text = " ".join(results.read_text().split())
    assert (
        "In this `190-v2` run, on the `off`-scope matrix it read, shared fractions retain "
        "2,202 pairs from 922 studies."
    ) in text
    assert (
        "removes 43 pairs and leaves 2,214 pairs from 923 studies, and this summary has not "
        "been rerun on it"
    ) in text
