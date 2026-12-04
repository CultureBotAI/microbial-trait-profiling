"""Condition names and contrast scopes for analyses that group by condition (#2605).

BugSigDB records people living with HIV under "HIV infection", "Human immunodeficiency
virus" and "HIV-1 infection", and these labels also hold comparisons that are not HIV
against no HIV, such as CD4 counts below and above 200. ``methods/condition_aliases.tsv``
lists the labels that name one condition and ``methods/hiv_contrast_audit.tsv`` what each
of their experiments compares. :func:`with_contrast_scope` adds both as new columns;
:func:`condition_strata` gives the rows a condition-keyed analysis groups. The recorded
BugSigDB labels and IDs are never edited, and pooled analyses keep every row.

Only HIV is restricted this way: every other condition keeps all its contrasts. See
``methods/condition_harmonization.md``.
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd

from mtp.paths import REPO_ROOT

ALIASES_PATH = REPO_ROOT / "methods" / "condition_aliases.tsv"
AUDIT_PATH = REPO_ROOT / "methods" / "hiv_contrast_audit.tsv"

HIV_VS_CONTROL = "hiv_vs_control"
WITHIN_HIV = "within_hiv"
NEITHER = "neither"  # groups alike in HIV status, or signatures that do not compare the groups
SCOPES = (HIV_VS_CONTROL, WITHIN_HIV, NEITHER)

HARMONIZED_CONDITION = "harmonized_condition"
CONTRAST_SCOPE = "contrast_scope"
GROUP_NAMES = ("group_0_name", "group_1_name")

#: What generated reports say beside results that compare HIV with other conditions.
HIV_STRATUM_NOTE = (
    "`HIV infection` holds only the HIV-vs-control experiments, recorded as HIV infection or "
    "Human immunodeficiency virus; every other condition holds all its contrasts (#2605)."
)

#: The same in a few words, for slides and figures.
HIV_SHORT_NOTE = "HIV: HIV-vs-control contrasts only; others: all."

#: Whether condition groups ("Infectious disease") hold only the HIV-vs-control experiments of
#: HIV infection. The owner kept every HIV comparison in them (2026-12-04, #2605). To make the
#: other choice, change this line and regenerate; the slides, generated READMEs and tests follow
#: it. Two documents that describe the choice are written by hand: "Condition groups" in
#: methods/condition_harmonization.md and six-shared-traits-interpretations.md.
GROUPS_HIV_VS_CONTROL_ONLY = False

#: How generated reports complete "Grouped conditions ..." under that choice.
GROUP_HIV_RULE = (
    "hold only the HIV-vs-control experiments of HIV infection too"
    if GROUPS_HIV_VS_CONTROL_ONLY
    else "keep every HIV comparison"
)


def read_aliases(path: Path = ALIASES_PATH) -> dict[str, str]:
    """The harmonized condition of every aliased BugSigDB label, the canonical one included."""
    table = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    if table["condition"].duplicated().any():
        msg = f"{path} lists a condition label twice"
        raise ValueError(msg)
    return dict(zip(table["condition"], table[HARMONIZED_CONDITION], strict=True))


def read_audit(path: Path = AUDIT_PATH) -> pd.DataFrame:
    """The audit of every aliased experiment, indexed by experiment ID."""
    table = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    unknown = sorted(set(table["scope"]).difference(SCOPES))
    if unknown or table["experiment_id"].duplicated().any():
        msg = f"{path} repeats an experiment or has an unknown scope {unknown}"
        raise ValueError(msg)
    return table.set_index("experiment_id")


def _one_line(names: pd.Series) -> pd.Series:
    return names.fillna("").astype(str).str.split().str.join(" ")


def with_contrast_scope(
    frame: pd.DataFrame,
    aliases: dict[str, str] | None = None,
    audit: pd.DataFrame | None = None,
) -> pd.DataFrame:
    """A copy with the columns ``harmonized_condition`` and ``contrast_scope``.

    The frame needs ``experiment_id`` and ``condition``. A label that is not aliased keeps
    its own name and has an empty scope. Stops on an aliased experiment the audit does not
    cover, or whose recorded condition (or group names, when the frame has them) differs
    from what the audit read: the scope would describe another comparison.
    """
    aliases = read_aliases() if aliases is None else aliases
    audit = read_audit() if audit is None else audit
    result = frame.copy()
    aliased = frame["condition"].isin(aliases)
    rows = frame[aliased]
    missing = sorted(set(rows["experiment_id"]).difference(audit.index))
    if missing:
        msg = (
            f"{AUDIT_PATH.name} does not cover {len(missing)} experiments: {missing[:5]}. Read "
            "what each compares and add its row, with the recorded names, a scope "
            f"({', '.join(SCOPES)}) and the reason, to {AUDIT_PATH}; "
            "methods/condition_harmonization.md gives the rules"
        )
        raise ValueError(msg)
    read = audit.loc[rows["experiment_id"]]
    for column in ("condition", *(c for c in GROUP_NAMES if c in frame.columns)):
        changed = _one_line(rows[column]).to_numpy() != _one_line(read[column]).to_numpy()
        if changed.any():
            ids = sorted(set(rows.loc[changed, "experiment_id"]))
            msg = (
                f"{column} differs from {AUDIT_PATH.name} in {len(ids)} experiments: {ids[:5]}. "
                f"Read them again and update their rows in {AUDIT_PATH}"
            )
            raise ValueError(msg)
    result[HARMONIZED_CONDITION] = frame["condition"].replace(aliases)
    result[CONTRAST_SCOPE] = ""
    result.loc[aliased, CONTRAST_SCOPE] = read["scope"].to_numpy()
    return result


def condition_strata(frame: pd.DataFrame, *, all_contrasts: bool = False) -> pd.DataFrame:
    """The rows that belong to a condition stratum, with ``condition`` harmonized.

    Rows of experiments that compare people with HIV among themselves, or that do not compare
    people with and without HIV, are left out and belong to no stratum. ``all_contrasts`` keeps
    them under the harmonized name, which is the sensitivity result. Use the frame itself, not
    this one, for anything pooled over conditions.
    """
    scoped = with_contrast_scope(frame)
    if not all_contrasts:
        scoped = scoped[scoped[CONTRAST_SCOPE].isin(("", HIV_VS_CONTROL))].copy()
    scoped["condition"] = scoped[HARMONIZED_CONDITION]
    return scoped.drop(columns=[HARMONIZED_CONDITION, CONTRAST_SCOPE])


def group_strata(
    frame: pd.DataFrame, *, hiv_vs_control_only: bool = GROUPS_HIV_VS_CONTROL_ONLY
) -> pd.DataFrame:
    """The rows that condition groups such as "Infectious disease" summarize."""
    return condition_strata(frame) if hiv_vs_control_only else frame
