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
from typing import Literal

import pandas as pd

from mtp.paths import REPO_ROOT

METHODS_DIR = REPO_ROOT / "methods"
ALIASES_PATH = METHODS_DIR / "condition_aliases.tsv"
AUDIT_PATH = METHODS_DIR / "hiv_contrast_audit.tsv"

HIV_VS_CONTROL = "hiv_vs_control"
WITHIN_HIV = "within_hiv"
NEITHER = "neither"  # groups alike in HIV status, or signatures that do not compare the groups
MULTICLASS_UNVERIFIED = "multiclass_unverified"
MIXED_SUPPORT = "mixed_support"
SCOPES = (HIV_VS_CONTROL, WITHIN_HIV, NEITHER, MULTICLASS_UNVERIFIED, MIXED_SUPPORT)
StratumUnit = Literal["auto", "paired", "experiment"]
SIGNATURE_DIRECTION_COLUMNS = ("inc_dec", "direction", "direction_label")
_DIRECTIONS = {"inc": "inc", "increased": "inc", "dec": "dec", "decreased": "dec"}

HARMONIZED_CONDITION = "harmonized_condition"
CONTRAST_SCOPE = "contrast_scope"
GROUP_NAMES = ("group_0_name", "group_1_name")

#: What generated reports say beside results that compare HIV with other conditions.
HIV_STRATUM_NOTE = (
    "The `HIV infection` row includes source-supported HIV-versus-control signatures recorded "
    "under HIV infection or Human immunodeficiency virus. Paired analyses require qualifying "
    "signatures in both directions. Other individual conditions retain all their contrasts "
    "(#2605, #2675)."
)

#: The same in a few words, for slides and figures.
HIV_SHORT_NOTE = "HIV: HIV-vs-control contrasts only; others: all."

#: Whether condition groups ("Infectious disease") hold only the direct HIV-vs-control signatures of
#: HIV infection. The owner kept every HIV comparison in them (2026-12-04, #2605). To make the
#: other choice, change this line and regenerate; the slides, generated READMEs and tests follow
#: it. Two documents that describe the choice are written by hand: "Condition groups" in
#: methods/condition_harmonization.md and six-shared-traits-interpretations.md.
GROUPS_HIV_VS_CONTROL_ONLY = False

#: How generated reports complete "Grouped conditions ..." under that choice.
GROUP_HIV_RULE = (
    "also restrict HIV infection to its source-supported HIV-versus-control signatures"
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
    mixed = table["scope"] == MIXED_SUPPORT
    for column in ("direct_direction", "direct_signature_id"):
        if column not in table:
            table[column] = ""  # Older audits have no partially supported experiments.
    if (
        not table.loc[mixed, "direct_direction"].isin(("inc", "dec")).all()
        or table.loc[mixed, "direct_signature_id"].eq("").any()
        or table.loc[~mixed, "direct_direction"].ne("").any()
        or table.loc[~mixed, "direct_signature_id"].ne("").any()
    ):
        msg = f"{path}: mixed_support requires a direct direction and signature ID only on its rows"
        raise ValueError(msg)
    for experiment, signature in table.loc[mixed, ["experiment_id", "direct_signature_id"]].values:
        parent, _, number = signature.rpartition("-")
        if parent != experiment or not number.isdecimal():
            msg = f"{path}: {signature} does not identify a signature of {experiment}"
            raise ValueError(msg)
    return table.set_index("experiment_id")


def _one_line(names: pd.Series) -> pd.Series:
    return names.fillna("").astype(str).str.split().str.join(" ")


def with_contrast_scope(
    frame: pd.DataFrame,
    aliases: dict[str, str] | None = None,
    audit: pd.DataFrame | None = None,
    *,
    methods_dir: Path = METHODS_DIR,
) -> pd.DataFrame:
    """A copy with the columns ``harmonized_condition`` and ``contrast_scope``.

    The frame needs ``experiment_id`` and ``condition``. A label that is not aliased keeps
    its own name and has an empty scope. Stops on an aliased experiment the audit does not
    cover, or whose recorded condition (or group names, when the frame has them) differs
    from what the audit read: the scope would describe another comparison.
    """
    audit_path = methods_dir / AUDIT_PATH.name
    aliases = read_aliases(methods_dir / ALIASES_PATH.name) if aliases is None else aliases
    audit = read_audit(audit_path) if audit is None else audit
    result = frame.copy()
    aliased = frame["condition"].isin(aliases)
    rows = frame[aliased]
    missing = sorted(set(rows["experiment_id"]).difference(audit.index))
    if missing:
        msg = (
            f"{audit_path.name} does not cover {len(missing)} experiments: {missing[:5]}. Read "
            "what each compares and add its row, with the recorded names, a scope "
            f"({', '.join(SCOPES)}) and the reason, to {audit_path}; "
            "methods/condition_harmonization.md gives the rules"
        )
        raise ValueError(msg)
    read = audit.loc[rows["experiment_id"]]
    for column in ("condition", *(c for c in GROUP_NAMES if c in frame.columns)):
        changed = _one_line(rows[column]).to_numpy() != _one_line(read[column]).to_numpy()
        if changed.any():
            ids = sorted(set(rows.loc[changed, "experiment_id"]))
            msg = (
                f"{column} differs from {audit_path.name} in {len(ids)} experiments: {ids[:5]}. "
                f"Read them again and update their rows in {audit_path}"
            )
            raise ValueError(msg)
    result[HARMONIZED_CONDITION] = frame["condition"].replace(aliases)
    result[CONTRAST_SCOPE] = ""
    result.loc[aliased, CONTRAST_SCOPE] = read["scope"].to_numpy()
    return result


def _direct_signature_rows(rows: pd.DataFrame, audit: pd.DataFrame) -> pd.Series:
    """Check direction and, when present, signature ID for mixed-support experiments."""
    supported = rows["experiment_id"].map(audit["direct_direction"])
    observed = pd.Series("", index=rows.index, dtype=str)
    unknown = pd.Series(False, index=rows.index)
    for column in SIGNATURE_DIRECTION_COLUMNS:
        if column in rows.columns:
            raw = rows[column].fillna("").astype(str).str.strip().str.lower()
            direction = raw.map(_DIRECTIONS).fillna("")
            unknown |= raw.ne("") & direction.eq("")
            conflict = observed.ne("") & direction.ne("") & observed.ne(direction)
            if conflict.any():
                eid = rows.loc[conflict, "experiment_id"].iloc[0]
                msg = f"Conflicting signature directions for {eid}"
                raise ValueError(msg)
            observed = observed.where(observed.ne(""), direction)
    eligible = observed.eq(supported)
    if "signature_id" in rows:
        expected = rows["experiment_id"].map(audit["direct_signature_id"])
        matches = rows["signature_id"].eq(expected)
        if (matches & observed.ne("") & ~eligible).any():
            msg = "Recorded direction differs from the audited direct signature"
            raise ValueError(msg)
        # A raw signature identifier encodes an exact side even in tables without direction.
        eligible = matches & (eligible | observed.eq(""))
    return eligible & ~unknown


def condition_strata(
    frame: pd.DataFrame,
    *,
    all_contrasts: bool = False,
    unit: StratumUnit = "auto",
    methods_dir: Path = METHODS_DIR,
) -> pd.DataFrame:
    """The rows that belong to a condition stratum, with ``condition`` harmonized.

    For mixed-support experiments, directional inputs retain only the audited side.
    The audited raw signature ID also identifies the supported side when direction is absent.
    Paired statistics and rows with neither a direction nor an ID exclude the mixed experiment.
    Use ``unit="experiment"`` to count an experiment with one supported side in metadata.
    ``all_contrasts`` includes every original record for the sensitivity analysis.
    Each paired analysis still determines which eligible experiments have both sides observed.
    """
    if unit not in ("auto", "paired", "experiment"):
        msg = f"Unknown unit for condition strata: {unit!r}"
        raise ValueError(msg)
    audit = read_audit(methods_dir / AUDIT_PATH.name)
    scoped = with_contrast_scope(frame, audit=audit, methods_dir=methods_dir)
    if not all_contrasts:
        keep = scoped[CONTRAST_SCOPE].isin(("", HIV_VS_CONTROL))
        mixed = scoped[CONTRAST_SCOPE] == MIXED_SUPPORT
        if mixed.any() and unit != "paired":
            has_signature_fields = bool(
                {"signature_id", *SIGNATURE_DIRECTION_COLUMNS}.intersection(frame)
            )
            if unit == "experiment" and not has_signature_fields:
                keep |= mixed
            else:
                keep.loc[mixed] = _direct_signature_rows(scoped.loc[mixed], audit).to_numpy()
        scoped = scoped.loc[keep].copy()
    scoped["condition"] = scoped[HARMONIZED_CONDITION]
    return scoped.drop(columns=[HARMONIZED_CONDITION, CONTRAST_SCOPE])


def group_strata(
    frame: pd.DataFrame,
    *,
    hiv_vs_control_only: bool = GROUPS_HIV_VS_CONTROL_ONLY,
    unit: StratumUnit = "auto",
    methods_dir: Path = METHODS_DIR,
) -> pd.DataFrame:
    """The rows that condition groups such as "Infectious disease" summarize."""
    return (
        condition_strata(frame, unit=unit, methods_dir=methods_dir)
        if hiv_vs_control_only
        else frame
    )


def condition_taxon_profiles(
    signature_rows: pd.DataFrame, *, all_contrasts: bool = False
) -> pd.DataFrame:
    """Count a taxon once per profile after selecting the eligible source signatures."""
    eligible = condition_strata(signature_rows, all_contrasts=all_contrasts)
    return eligible.drop_duplicates(["profile_id", "taxon_id"])
