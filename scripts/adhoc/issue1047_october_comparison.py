"""Reconcile October talk claims with the primary manuscript release (#1047, 2026-12-11).

Read the sibling mtp-paper-rerun, mtp-data and mtp-runs archives under --release-parent,
plus the manuscript checkout under --manuscript and the selection-scan bundle under --bundle.
Write the comparison TSV to stdout.
"""

import argparse
import csv
import gzip
import hashlib
import json
import re
import sys
from collections import Counter
from decimal import Decimal
from pathlib import Path
from statistics import correlation

REPO = Path(__file__).resolve().parents[2]
SCAN = Path("bundle/m5_C2-final-559ab0b-assembled-20261123_tier12-phenotype_selection-scan")
COVERAGE = Path(
    "trait-visualization/trait-profile-investigation/taxa-coverage-tier1-2-subject-controls"
)

LEGACY = Path("mtp-paper-rerun/RECONCILIATION_F.tsv")
COMPARED = Path("mtp-data/ledger-F/a02/compare/compared.tsv")
QUAL = Path("mtp-data/ledger-F/a02/QUALIFICATION.json")
F_HASHES = {
    # pragma: allowlist nextline secret
    LEGACY: "b9463de719d1a4be972128471d71327d9d19b705eb99cd7e34dbf61660dbe53e",
    # pragma: allowlist nextline secret
    COMPARED: "f9818c9619d6a67274445de4afc74153afc92f82ae8397ed0a876487209d951e",
    # pragma: allowlist nextline secret
    QUAL: "23f5989a4aeac442799f3b786354aaa0567c2636fb899d133e0fee650f5c9014",
}
TIER = Path("mtp-runs/P-358485d/runs/tier12-phenotype")
DATA = Path("manuscript/data_tables/m5_final_run_20261204/tier12-phenotype")
UNION = {"METPO:1000608", "METPO:1000605", "METPO:1000612"}
POLICY = "See methods/trait_key_policy.md at 7f94134b403dfd4c77a940258958806b132a1ded."
UNION_NOTE = (
    "October used separate facultative markers; facultative_union_v1 combines METPO:1000605, "
    "METPO:1000608 and METPO:1000612 into METPO:1000608. " + POLICY
)
FAMILY = (
    "The post-union multiple-testing family contains 342 traits; the October family contained 344. "
    + POLICY
)
COLUMNS = (
    "claim_id",
    "october_location",
    "october_quantity",
    "october_target",
    "f_unit",
    "f_rebuilt_value",
    "f_status",
    "f_qualification",
    "current_status",
    "current_value",
    "current_source",
    "current_source_sha256",
    "current_field_or_filter",
    "interpretation",
)


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def read_table(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def unique_index(rows, key):
    result = {r[key]: r for r in rows}
    if len(result) != len(rows):
        raise ValueError(f"Duplicate {key}")
    return result


def comparison(value, target):
    target = re.sub(r"^[pr]\s*[=~]\s*", "", target).replace("\N{MINUS SIGN}", "-").replace(",", "")
    try:
        nominal = Decimal(target)
        equal = (
            Decimal(str(value)).quantize(Decimal(1).scaleb(nominal.as_tuple().exponent)) == nominal
        )
    except ArithmeticError:
        equal = str(value) == target
    return "matches_talk_precision" if equal else "differs_at_talk_precision"


def check_scan(parent, source, record):
    summary_path = SCAN / "selection_scan_summary.json"
    current = json.loads(
        source(
            summary_path,
            # pragma: allowlist nextline secret
            "e5bee45c27db29d68e3e6d58ee3840aa3daff7feb21d033fe04c0edc6ccb7afb",
        ).read_text()
    )
    fp = Path("mtp-runs/F-511c891/additive/tier12-phenotype/scan835/selection_scan_summary.json")
    # pragma: allowlist nextline secret
    if digest(parent / fp) != "65c492905c14a98d75c8100d4ddd8bcc085570d34ea76faac357ab7d6b970ee0":
        raise ValueError("Historical scan summary differs from qualified source")
    old = json.loads((parent / fp).read_text())
    if (
        current["rule"] != old["rule"]
        or {r["trait_id"] for r in current["traits"]} != {r["trait_id"] for r in old["traits"]}
        or any(
            current["core_run"][key] != old["core_run"][key]
            for key in ("contrast_population", "direction_basis")
        )
        or current["strain_rollup"]["scope"] != old["strain_rollup"]["scope"]
        or current["core_run"]["run_id"] != "run-45e0c71a8fe14187b887a50644283250"
    ):
        raise ValueError("Scan estimands differ")
    note = (
        "Phenotype rollup in both runs. V2 designated this scope primary after results; "
        "the selection rule, trait IDs, sampling unit, seed and 100,000 draws agree with F."
    )
    tp = SCAN / "selection_scan_triples.tsv.gz"
    # pragma: allowlist nextline secret
    actual = source(tp, "83176ae47f6d741558530c3077f8f330122612fc212fc26389cbb86ce7b0d3de")
    cell = "METPO:2000103|GO:0030245"
    leader = frozenset(("Parkinson's disease", "HIV infection", "Colorectal cancer"))
    alternate = frozenset(("Parkinson's disease", "Obesity", "Colorectal cancer"))
    selected = {}
    best = []
    min_p = Decimal("Infinity")
    with gzip.open(actual, "rt", newline="") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            if row["test_status"] != "tested" or not row["u6_p_mean_distance"]:
                continue
            trio = frozenset(row[k] for k in ("condition_a", "condition_b", "condition_c"))
            if row["trait_id"] == cell and trio in (leader, alternate):
                if trio in selected:
                    raise ValueError("Multiple cellulose scan rows for the same condition triple")
                selected[trio] = row
            p = Decimal(row["u6_p_mean_distance"])
            if p < min_p:
                best = []
                min_p = p
            if p == min_p:
                best.append((row["trait_id"], trio))
    for key, trio, field in (
        ("P3-18", leader, "rank_mean_distance"),
        ("P3-19", leader, "u6_p_mean_distance"),
        ("P3-20", alternate, "rank_mean_distance"),
        ("P3-21", alternate, "u6_p_mean_distance"),
        ("X-15", leader, "three_way_core"),
        ("X-16", leader, "u6_expected_core"),
        ("X-17", leader, "rank_core"),
        ("X-18", leader, "u6_p_core"),
    ):
        value = selected[trio][field]
        state = comparison(value, "12") if key == "X-15" else None
        record(
            key,
            value,
            tp,
            "trait=" + cell + "; " + " + ".join(sorted(trio)) + "; " + field,
            note,
            state,
        )
    rendered = " / ".join(
        t + "; " + " + ".join(sorted(trio))
        for t, trio in sorted(best, key=lambda r: (r[0], sorted(r[1])))
    )
    old_winner = (cell, frozenset(("Chronic kidney disease", "Gastric cancer", "HIV infection")))
    record(
        "P3-22",
        rendered,
        tp,
        "all tested trait-triple rows; minimum u6_p_mean_distance including ties",
        note,
        "matches_talk_precision" if best == [old_winner] else "differs_at_talk_precision",
    )
    record(
        "P3-23", str(min_p), tp, "all tested trait-triple rows; minimum u6_p_mean_distance", note
    )
    for key, field in (
        ("X-19", "study_disjoint_triples"),
        ("X-20", "eligible_conditions"),
        ("X-21", "triples"),
    ):
        record(key, current["counts"][field], summary_path, "counts." + field, note)


def build(parent, manuscript, bundle):
    for path, sha in F_HASHES.items():
        if digest(parent / path) != sha:
            raise ValueError(f"Historical source digest mismatch: {path}")
    historical = unique_index(read_table(parent / LEGACY), "row_id")
    extracted = unique_index(read_table(parent / COMPARED), "claim_id")
    qualification = json.loads((parent / QUAL).read_text())
    counts = Counter(r["comparison_status"] for r in extracted.values())
    if (
        len(historical) != 188
        or historical.keys() != extracted.keys()
        or qualification["status"] != "passed"
        or counts != qualification["required_counts"]
        or F_HASHES[COMPARED] != qualification["artifacts"]["compare/compared.tsv"]["sha256"]
    ):
        raise ValueError("October sources or qualification report disagree")

    files = {}

    def source(path, expected=None):
        roots = {"manuscript": manuscript, "bundle": bundle}
        namespace = path.parts[0]
        if namespace in roots:
            actual = roots[namespace].joinpath(*path.parts[1:])
        else:
            actual = (parent if namespace.startswith("mtp-") else REPO) / path
        sha = digest(actual)
        if expected and sha != expected:
            raise ValueError(f"Current source digest mismatch: {path}")
        files[path] = sha
        return actual

    three = DATA / "three-test"
    manifest = json.loads((manuscript / Path(*three.parts[1:]) / "three_test_run.json").read_text())
    if (
        # pragma: allowlist nextline secret
        manifest["code_commit"] != "559ab0b8d094c544f6b56cb50e1142c38fd00d48"
        or manifest["core_run_id"] != "run-45e0c71a8fe14187b887a50644283250"
    ):
        raise ValueError("Unexpected three-test producer or primary core")
    tr = three / "per_trait_evidence.tsv"
    traits = unique_index(read_table(source(tr, manifest["outputs"][tr.name]["sha256"])), "trait")
    if set(traits) & UNION != {"METPO:1000608"}:
        raise ValueError("Unexpected facultative feature identifiers")
    arm = TIER / "arms/noel"
    arm_manifest = json.loads((parent / arm / "arm_run.json").read_text())
    hashes = {r["path"]: r["sha256"] for r in arm_manifest["outputs"]}
    hashes.update(
        {"inputs/" + Path(r["path"]).name: r["sha256"] for r in arm_manifest["prepared_inputs"]}
    )

    def arm_source(name):
        path = arm / name
        return path, read_table(source(path, hashes[name]))

    columns, catalogue = arm_source("inputs/taxa_trait_matrix_columns.tsv")
    [union] = [r for r in catalogue if r["column_id"] == "METPO:1000608"]
    if set(json.loads(union["trait_member_ids_json"])) != UNION:
        raise ValueError("Union membership unsupported")
    exp_path, experiments = arm_source("inputs/experiments.tsv")
    ekeys = {(r["study_id"], r["experiment_id"]) for r in experiments}
    if len(ekeys) != len(experiments):
        raise ValueError("Duplicate experiments")
    measured = {}

    def record(key, value, path, field, note="", status=None):
        if key in measured:
            raise ValueError(f"Duplicate mapping {key}")
        talk = historical[key]["talk_value"]
        measured[key] = (
            status or comparison(value, talk),
            str(value),
            str(path),
            files[path],
            field,
            note,
        )

    n = len(traits)
    for k, field in (
        ("R-06", "composition_input_profiles"),
        ("R-07", "composition_pairs"),
        ("R-08", "composition_studies"),
    ):
        values = {r[field] for r in traits.values()}
        if len(values) != 1:
            raise ValueError(f"Nonconstant cohort denominator {field}")
        record(k, values.pop(), tr, field, "All traits share the primary cohort denominator.")
    for k in ("P1-01", "R-09", "X-25"):
        record(k, n, tr, "count distinct trait", FAMILY)
    media = {
        r["column_id"]
        for r in catalogue
        if r["object_category"] == "METPO:1004005" or "mediadive" in r["column_id"].lower()
    }
    if set(traits) != {r["column_id"] for r in catalogue} - media:
        raise ValueError("Matrix catalog and three-test feature family disagree")
    record("X-23", len(catalogue), columns, "all column_id records", UNION_NOTE)
    record("X-24", len(media), columns, "object_category=METPO:1004005 or mediadive in column_id")
    classes = [
        sum("|" not in t for t in traits),
        sum(t.startswith("METPO:2000006|") for t in traits),
        sum(t.startswith("METPO:2000103|pathways:") for t in traits),
        sum(t.startswith("METPO:2000103|GO:") for t in traits),
    ]
    if sum(classes) != n:
        raise ValueError("Unclassified retained key")
    record(
        "X-26",
        ", ".join(map(str, classes)),
        columns,
        "retained IDs, in order: METPO alone, carbon source, pathway, GO",
        FAMILY,
        "matches_talk_precision" if classes == [162, 102, 68, 12] else "differs_at_talk_precision",
    )
    record(
        "P3-31",
        "three source markers merged into one trait",
        columns,
        "column_id=METPO:1000608; trait_member_ids_json",
        UNION_NOTE + " The current matrix cannot recover the separate parent-marker overlap.",
        "changed_estimand",
    )
    delta = three / "composition_study_delta_z.tsv"
    study = read_table(source(delta, manifest["outputs"][delta.name]["sha256"]))
    support = Counter(t for r in study for t in traits if float(r[t]) != 0)
    record(
        "P1-02",
        f"{sum(i >= 50 for i in support.values())} of {n}",
        delta,
        "count traits with nonzero study mean in at least 50 study rows; zero tolerance=0",
        FAMILY,
    )
    pair_file = three / "composition_pair_delta_z.tsv"
    pair_rows = read_table(source(pair_file, manifest["outputs"][pair_file.name]["sha256"]))
    if ekeys != {(r["study_id"], r["experiment_id"]) for r in pair_rows}:
        raise ValueError("Pair table disagrees with selected experiment IDs")
    record(
        "P3-02",
        f"{len(traits)} traits across {len(pair_rows)} comparisons",
        pair_file,
        "all trait columns; distinct selected study/experiment rows",
        FAMILY,
        "changed_feature_family",
    )

    for key, row in historical.items():
        match = re.search(r"(?:^|; )trait = ([^; ]+)", row["filter_row_key"])
        if not match or key not in {f"P1-{i:02}" for i in range(3, 25)} | {
            f"S-{i:02}" for i in range(1, 13)
        } | {"I-03", "I-04", "I-05", "X-01", "X-02"}:
            continue
        old = match[1]
        changed = old in UNION
        trait = "METPO:1000608" if changed else old
        entry = traits[trait]
        fields = {
            "mean_increased_minus_decreased": ["experiment_mean_delta_z"],
            "experiment_mean_delta_z": ["experiment_mean_delta_z"],
            "studies_up:studies_down": ["noel_studies_up", "noel_studies_down"],
            "studies_down:studies_up": ["noel_studies_down", "noel_studies_up"],
            "by_q_nominal": ["noel_q_by_nominal"],
            "study_t_q_by": ["study_t_q_by"],
            "binomial_p": ["noel_p_value"],
        }[row["column"]]
        note = UNION_NOTE if changed else ""
        if "q_" in fields[0]:
            note = (note + " " + FAMILY).strip()
        if fields == ["experiment_mean_delta_z"] and key.startswith("P1"):
            note = (
                note
                + " Experiment-weighted scalar; current ascending/descending rank "
                + f"{entry['experiment_mean_delta_z_rank_ascending']}/"
                + f"{entry['experiment_mean_delta_z_rank_descending']} of {n}."
            ).strip()
        record(
            key,
            ":".join(entry[f] for f in fields),
            tr,
            f"trait={trait}; " + ":".join(fields),
            note,
            "changed_estimand" if changed else None,
        )

    ranked = sorted(
        traits.values(), key=lambda r: int(r["experiment_mean_delta_z_rank_descending"])
    )
    record(
        "P1-13",
        "up "
        + ", ".join(r["trait"] for r in ranked[:5])
        + " / down "
        + ", ".join(r["trait"] for r in ranked[:-6:-1]),
        tr,
        "top/bottom five by experiment_mean_delta_z",
        UNION_NOTE,
        "changed_estimand",
    )
    current_top = ranked[:5] + ranked[-5:]
    by_calls = []
    for r in current_top:
        tests = []
        if float(r["study_t_q_by"]) <= 0.05:
            tests.append("study mean")
        if float(r["noel_q_by_nominal"]) <= 0.05:
            tests.append("study vote")
        by_calls.append(r["trait"] + ": " + (" and ".join(tests) or "neither"))
    record(
        "X-03",
        "; ".join(by_calls),
        tr,
        "five highest and five lowest experiment_mean_delta_z; study_t_q_by and "
        "noel_q_by_nominal <= 0.05",
        UNION_NOTE + " The top five also changed membership.",
        "changed_estimand",
    )
    active = [
        r
        for r in traits.values()
        if int(r["noel_studies_scored"]) >= 50
        and r["noel_share_up"]
        and r["experiment_mean_delta_z"]
    ]
    pearson = correlation(
        [float(r["experiment_mean_delta_z"]) for r in active],
        [float(r["noel_share_up"]) for r in active],
    )
    record(
        "X-31",
        pearson,
        tr,
        "Pearson experiment_mean_delta_z versus noel_share_up, noel_studies_scored >= 50",
        f"Current Figure S4A contains {len(active)} traits versus 316 on slide 40. " + FAMILY,
        "changed_feature_family",
    )
    for key, field in (("I-01", "study_t_q_by"), ("I-02", "study_t_q_by,noel_q_by_nominal")):
        significant = sum(
            all(float(r[f]) <= 0.05 for f in field.split(","))
            for r in traits.values()
            if all(r[f] for f in field.split(","))
        )
        record(key, f"{significant} of {n}", tr, field + " <= 0.05", FAMILY)
    for key, t, direction in (
        ("X-29", "METPO:2000103|GO:0030245", "down"),
        ("X-30", "METPO:1000608", "up"),
    ):
        r = traits[t]
        record(
            key,
            f"{r['noel_studies_' + direction]} of {r['noel_studies_scored']}",
            tr,
            f"trait={t}; noel_studies_{direction} of noel_studies_scored",
            UNION_NOTE if key == "X-30" else "",
            "changed_estimand" if key == "X-30" else None,
        )
    ip, influence = arm_source("table1_taxon_influence/pooled_fraction_effects.tsv")
    trait = "METPO:2000103|pathways:arsenate_reduction"
    [scenario] = [
        r
        for r in influence
        if r["scenario"] == "exclude_genus_NCBITaxon:561"
        and r["scope"] == "pooled"
        and r["representation"] == "shared_fraction"
        and r["trait_key"] == trait
    ]
    sel = f"exclude_genus_NCBITaxon:561; pooled; shared_fraction; trait_key={trait}; "
    for k, prefix in (("P1-25", "before"), ("P1-26", "after")):
        record(
            k,
            scenario[prefix + "_positive"] + ":" + scenario[prefix + "_negative"],
            ip,
            sel + prefix + "_positive:" + prefix + "_negative",
        )
    for k, f in (("X-04", "before_effect"), ("X-05", "after_effect")):
        record(k, Decimal(scenario[f]) * 100, ip, sel + f + " * 100", "Percentage-point change.")
    record("I-06", scenario["after_p"], ip, sel + "after_p")
    qp = DATA / "quadrant_summary.tsv"
    qs = unique_index(
        # pragma: allowlist nextline secret
        read_table(source(qp, "02b015fa85fadcb3f5bb5475b7a5dbf9620db46e168a21b78a482c4f62adbcd1")),
        "population",
    )
    for key, group, fields in (
        ("P3-03", "all", ("fa_up_oa_down", "fa_down_oa_up")),
        ("P3-04", "all", ("sign_test_p",)),
        ("P3-05", "stool", ("fa_up_oa_down", "fa_down_oa_up")),
        ("P3-06", "all", ("pearson_r",)),
        ("X-32", "stool", ("sign_test_p",)),
    ):
        r = qs[group]
        if (r["fa_trait"], r["oa_trait"], r["sign_threshold"]) != (
            "METPO:1000608",
            "METPO:1000607",
            "0.0",
        ):
            raise ValueError("Unexpected quadrant definition")
        record(
            key,
            " vs ".join(r[f] for f in fields),
            qp,
            f"population={group}; " + ",".join(fields),
            UNION_NOTE + " Current comparison uses the declared exact-zero quadrant rule.",
            "changed_estimand",
        )
    stool = [r for r in experiments if r["body_site"] == "Feces"]
    record("P3-07", len(stool), exp_path, "body_site=Feces; count experiment rows")
    shifts = DATA / "stool_disease_shifts.tsv"
    cells = read_table(
        # pragma: allowlist nextline secret
        source(shifts, "d4a36a93f60ae930ddeed94fcf15a30debf51a9f6fa54b80f04d56877e758fc3")
    )
    conditions = {r["condition"] for r in cells}
    displayed = {r["trait"] for r in cells}
    if (
        len(conditions) * len(displayed) != len(cells)
        or len({(r["condition"], r["trait"]) for r in cells}) != len(cells)
        or any(
            (r["body_site"], r["test_unit"], r["p_adjustment"])
            != ("Feces", "comparison", "none_nominal")
            for r in cells
        )
    ):
        raise ValueError("Unexpected stool condition/trait grid or test unit")
    record(
        "P3-15",
        f"{len(cells)} cells ({len(conditions)} diseases x {len(displayed)} traits)",
        shifts,
        "condition,trait; mean_delta_z and comparison-level nominal wilcoxon_p",
        UNION_NOTE + " Grid size is verified; adjusted trait definitions change the cells.",
        "changed_estimand",
    )
    for i, condition in enumerate(
        (
            "Parkinson's disease",
            "Obesity",
            "Colorectal cancer",
            "Irritable bowel syndrome",
            "Gestational diabetes",
            "Schizophrenia",
            "Polycystic ovary syndrome",
        ),
        8,
    ):
        record(
            f"P3-{i:02}",
            sum(r["condition"] == condition for r in stool),
            exp_path,
            "body_site=Feces; condition=" + condition + "; count experiment rows",
        )
    x22 = ["Parkinson's disease", "Obesity", "Colorectal cancer", "Gastric cancer"]
    counts_by_condition = [
        len({r["study_id"] for r in stool if r["condition"] == cond}) for cond in x22
    ]
    record(
        "X-22",
        ", ".join(map(str, counts_by_condition)),
        exp_path,
        "body_site=Feces; distinct study_id for " + " / ".join(x22),
        "Current values listed in talk order.",
        "matches_talk_precision"
        if counts_by_condition == [36, 25, 24, 3]
        else "differs_at_talk_precision",
    )

    screen = arm / "trait_direction_screen/trait_screen_family.tsv"
    screen_rows = read_table(source(screen, hashes[str(screen.relative_to(arm))]))
    for key, quantity in (("P3-27", "studies"), ("P3-37", "family_size_effective")):
        matched = [
            r
            for r in screen_rows
            if r["quantity"] == quantity
            and (quantity != "family_size_effective" or r["basis"] == "study_contrasts")
        ]
        if len(matched) == 1:
            record(
                key,
                matched[0]["value"],
                screen,
                "quantity=" + quantity + "; basis=" + matched[0]["basis"],
                FAMILY if key == "P3-37" else "",
                comparison(
                    matched[0]["value"], historical[key]["talk_value"].replace("m_eff = ", "")
                ),
            )
    wide = arm / "inputs/taxa_trait_matrix.tsv"
    with source(wide, hashes["inputs/taxa_trait_matrix.tsv"]).open() as raw:
        reader = csv.DictReader(raw, delimiter="\t")
        taxa = both = either = 0
        for row in reader:
            taxa += 1
            cellulose = int(row["METPO:2000103|GO:0030245"]) > 0
            xylan = int(row["METPO:2000103|GO:0045493"]) > 0
            both += cellulose and xylan
            either += cellulose or xylan
    record("X-27", taxa, wide, "count background taxon rows")
    overlap = Decimal(100 * both) / either
    record(
        "P3-32",
        f"{both} of {either} ({overlap:.6f}%)",
        wide,
        "both / either positive; GO:0030245 and GO:0045493 under METPO:2000103",
        "Percent denominator is taxa positive for at least one of the two traits.",
        comparison(overlap, historical["P3-32"]["talk_value"].rstrip("%")),
    )
    select = (
        TIER
        / "core"
        / manifest["core_run_id"]
        / ("steps/select_contrasts/provenance/contrast_selection.json")
    )
    original = json.loads(
        source(
            select,
            # pragma: allowlist nextline secret
            "22e458b5601b8d27c4d07d5cbe0bd671818927b1d87c0a0373fc08c1372339df",
        ).read_text()
    )
    for key, field in (("R-21", "experiments"), ("R-22", "studies"), ("X-28", "studies")):
        record(
            key,
            original["counts"]["source"][field],
            select,
            "counts.source." + field,
            "Upstream BugSigDB export before manuscript cohort selection.",
        )
    check_scan(parent, source, record)
    coverage = COVERAGE / "taxa_kgmicrobe_coverage_details.tsv"
    details = unique_index(
        read_table(
            # pragma: allowlist nextline secret
            source(coverage, "77d3353417ed23ba4dddbe39f30f827541f6a68a57a497ff7c88a5f3c7871171")
        ),
        "taxon_id",
    )
    # Profile counts deduplicate repeated within-direction occurrences. Confirm independently
    # on the archived, selected profile/taxon rows before using the per-taxon totals.
    mentions_path, occurrences = arm_source("inputs/bugsigdb_taxa.tsv")
    distinct = {
        (r["study_id"], r["experiment_id"], r["direction"], r["taxon_id"]) for r in occurrences
    }
    by_taxon = Counter(key[-1] for key in distinct)
    if by_taxon != {tax: int(row["profile_count"]) for tax, row in details.items()}:
        raise ValueError("Figure S5 profile/taxon counts differ from the selected archive")
    labeled = sum(int(r["core_trait_count"]) > 0 for r in details.values())
    species = [r for r in details.values() if r["taxonomic_rank"] == "species"]
    genera = [r for r in details.values() if r["taxonomic_rank"] == "genus"]
    record(
        "P3-33",
        f"{labeled} of {len(details)}",
        coverage,
        "unique taxon_id; core_trait_count > 0 versus all",
        "Counts positive non-MediaDive features in the current catalog. " + FAMILY,
    )
    record(
        "P3-34",
        f"{sum(int(r['core_trait_count']) == 0 for r in species)} of {len(species)}",
        coverage,
        "taxonomic_rank=species; core_trait_count=0 over all species",
        "Non-MediaDive trait counts on the selected population.",
    )

    def profile_total(rows):
        return sum(int(r["profile_count"]) for r in rows)

    numerator = profile_total([r for r in genera if int(r["core_trait_count"]) > 0])
    record(
        "P3-35",
        f"{numerator} of {profile_total(genera)}",
        coverage,
        "taxonomic_rank=genus; sum profile_count for core_trait_count>0 / all genera",
        "Distinct directional profile/taxon mentions, verified against archived records.",
    )
    record(
        "P3-36",
        sum(by_taxon.values()),
        mentions_path,
        "count distinct study_id,experiment_id,direction,taxon_id",
        f"Repeated within-direction occurrences collapse. Input has {len(occurrences)} raw rows.",
    )
    header_talk = {
        "not_yet_reproducible": "not reproducible",
        "differs": "differs",
        "reproduced": "reproduced",
    }
    results = []
    for key, h in historical.items():
        f = extracted[key]
        if (
            header_talk[h["label_class"]] != f["comparison_status"]
            or h["talk_value"] != f["talk_value"]
        ):
            raise ValueError(f"Manual and machine historical sources disagree: {key}")
        if key in measured:
            current = measured[key]
        else:
            if h["f_unit"] == "unstated":
                reason = "The October material does not identify a population for this claim."
            elif key in {"P3-24", "P3-25", "P3-26", *(f"X-{i:02}" for i in range(6, 15))}:
                reason = (
                    "October pooled or matched all-site leaveouts cannot be reconciled to "
                    "the stool-only contributions or fixed-reference shifts in Figures 6 and 7."
                )
            elif key in {"P3-28", "P3-29", "P3-30", "X-34"}:
                reason = "The PC1 density adjustment is outside the current manuscript results."
            elif key == "P3-38":
                reason = "Pairwise study Jaccard and the manuscript's triple-scan statistic differ."
            elif h["f_unit"] == "tier12-phenotype":
                reason = (
                    "This presentation-specific analysis has no current comparison in this table."
                )
            else:
                reason = "The October unit is outside the 548-study primary phenotype comparison."
            current = ("unassessed", "", "", "", "", reason)
        historical_note = f["reason"]
        if f["comparison_status"] == "differs":
            historical_note = "Historical draft interpretation: " + h["label"]
        if current[0] == "differs_at_talk_precision" and not current[-1]:
            current = (*current[:-1], "The measured value changed; its cause was not isolated.")
        if current[0] == "matches_talk_precision" and not current[-1]:
            current = (*current[:-1], "Matches at the reported precision.")
        results.append(
            (
                key,
                h["talk_source"],
                h["talk_unit_scope"],
                h["talk_value"],
                h["f_unit"],
                h["rebuilt_value"],
                f["comparison_status"],
                historical_note,
                *current,
            )
        )
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--release-parent", required=True, type=Path)
    parser.add_argument("--manuscript", required=True, type=Path)
    parser.add_argument("--bundle", required=True, type=Path)
    a = parser.parse_args()
    result = build(a.release_parent, a.manuscript, a.bundle)
    writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    writer.writerow(COLUMNS)
    writer.writerows(result)
