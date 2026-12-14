"""Build cohort, enrichment, Table S-4 and bootstrap manuscript claim rows, #1047, 2026-12-11.

Inputs are the P-358485d results archive and tracked S-4 and bootstrap tables.
Writes a UTF-8 TSV to stdout. Run with --runs-root pointing at the parent of P-358485d.
"""

import argparse
import csv
import hashlib
import io
import json
import sys
from collections import Counter
from dataclasses import dataclass
from pathlib import Path

import pandas as pd
from bootstrap2773_inputs import ARM_SHA256, CORE_ID, PROTOCOL, SELECTION_SHA256, load_inputs
from git import Blob, Repo

from mtp.composition_denominators import profile_trait_z_scores

REPO = Path(__file__).resolve().parents[2]
TIER = Path("P-358485d/runs/tier12-phenotype")
S4 = Path("trait-visualization/trait-profile-investigation/anatomical-15site-cooccurrence")
BOOT = Path("methods/manuscript-taxon-bootstrap")
PRIMARY = "548-study primary phenotype tier 1/2 subject controls"
SENS = "547-study sensitivity excluding bsdb:40013792-1"
# pragma: allowlist nextline secret
P = "358485dd62b804254babe4a9b6d27f0b371205df"
# pragma: allowlist nextline secret
S4_PIN = "a7e09688eac323a3523b26b21b0738bc2e72d140"
# pragma: allowlist nextline secret
BOOT_PIN = "d98884af6fc6c8298b62b30c546eccbd433c0cee"
# pragma: allowlist nextline secret
SUMMARY_PIN = "6963101dbfc23f8c66830722853ea20899d5ec4e"
HEADER = (
    "claim_id",
    "location",
    "value",
    "unit",
    "population",
    "run_id",
    "producer_commit",
    "source_path",
    "sha256",
    "field",
    "selection",
    "verification",
)


@dataclass
class Source:
    path: Path
    run: str
    commit: str
    population: str
    digest: str
    data: bytes


def verified_bytes(path, expected):
    """Parse only the same bytes that matched the external receipt."""
    data = path.read_bytes()
    if hashlib.sha256(data).hexdigest() != expected:
        raise ValueError(f"SHA-256 differs from the pinned receipt: {path}")
    return data


def tracked_bytes(root, commit, path):
    with Repo(root) as repository:
        item = repository.commit(commit).tree / path.as_posix()
        if not isinstance(item, Blob):
            raise ValueError(f"Expected a tracked evidence file: {path}")
        return item.data_stream.read()


def tracked_digest(root, commit, path):
    return hashlib.sha256(tracked_bytes(root, commit, path)).hexdigest()


def bind(root, path, run, commit, expected, population=PRIMARY):
    return Source(path, run, commit, population, expected, verified_bytes(root / path, expected))


def figure_one_sites(archive, wide, add):
    """Reconstruct the eight Figure 1 site labels from matched, direction-specific profiles."""
    jed = TIER / "arms/jed"
    # Release receipt for Jed's P arm, recorded in tier12-phenotype/verified.json.
    # pragma: allowlist nextline secret
    receipt = "8dc94c5a8981613a6d821edd89523e87ff8afdc6a2eecf2decf4ececa2d73eba"
    manifest = json.loads(verified_bytes(archive / jed / "arm_run.json", receipt))
    if (manifest["core_run_id"], manifest["git_commit"]) != (CORE_ID, P):
        raise ValueError("Unexpected Figure 1 metadata producer or cohort")
    metadata_name = "profile_heatmap/profile_metadata.tsv"
    [entry] = [r for r in manifest["outputs"] if r["path"] == metadata_name]
    metadata = bind(archive, jed / metadata_name, manifest["id"], P, entry["sha256"])
    keys = ["study_id", "experiment_id", "inc_dec"]
    counts = pd.read_csv(io.BytesIO(wide.data), sep="\t", index_col=keys)
    site = pd.read_csv(io.BytesIO(metadata.data), sep="\t", usecols=[*keys, "body_site"])
    site = site.set_index(keys)["body_site"]
    if (
        not counts.index.is_unique
        or not site.index.is_unique
        or len(site) != len(counts)
        or not counts.index.isin(site.index).all()
    ):
        raise ValueError("Figure 1 metadata and counts cover different directional profiles")
    site = site.reindex(counts.index)
    oxygen_traits = ["METPO:1000603", "METPO:1000607"]
    score = profile_trait_z_scores(counts, oxygen_traits).mean(axis=1)
    dec = counts.index.get_level_values("inc_dec") == "dec"
    location = "Figure 1; Results site-specific anaerobe scores"
    for slug, label in (
        ("stool", "Feces"),
        ("saliva", "Saliva"),
        ("nasopharynx", "Nasopharynx"),
        ("oral-cavity", "Oral cavity"),
        ("throat", "Throat"),
        ("subgingival-plaque", "Subgingival dental plaque"),
        ("cervix", "Uterine cervix"),
        ("vagina", "Vagina"),
    ):
        member = site == label
        selected = score[member & dec]
        if selected.empty or selected.isna().any() or 2 * len(selected) != member.sum():
            raise ValueError(f"Incomplete paired Figure 1 lists at {label}")
        prefix = "figure1." + slug
        add(
            prefix + ".lists",
            location,
            int(member.sum()),
            "directional lists",
            metadata,
            "body_site,study_id,experiment_id,inc_dec",
            f"Exact body_site={label}; both directions",
            "Counted distinct profile keys; confirmed equal counts in both directions",
        )
        add(
            prefix + ".decreased-score",
            location,
            f"{selected.mean():+.2f}",
            "mean z-score",
            wide,
            "METPO:1000603,METPO:1000607",
            f"Use {prefix}.lists metadata; exact body_site={label}; inc_dec=dec",
            "Average both trait z-scores per profile, then average decreased lists at the site. "
            "Z-score log1p(1000 x non-MediaDive trait share) for each trait across all primary "
            "lists using population SD; zero-total profiles retain zero shares.",
        )


def collect(archive):
    rows = []

    def add(key, location, value, unit, source, field, selection, verification):
        rows.append(
            (
                key,
                location,
                value,
                unit,
                source.population,
                source.run,
                source.commit,
                source.path.as_posix(),
                source.digest,
                field,
                selection,
                verification,
            )
        )

    arm = TIER / "arms/ilyas"
    incidence, annotation, profiles, traits = load_inputs(archive / arm)
    manifest = json.loads(verified_bytes(archive / arm / "arm_run.json", ARM_SHA256))
    arm_id = manifest["id"]
    if manifest["git_commit"] != P:
        raise ValueError("Unexpected arm producer")
    digests = {row["path"]: row["sha256"] for row in manifest["outputs"]}
    digests.update(
        {"inputs/" + Path(row["path"]).name: row["sha256"] for row in manifest["prepared_inputs"]}
    )

    def arm_file(name, population=PRIMARY):
        return bind(archive, arm / name, arm_id, P, expected=digests[name], population=population)

    sel_path = TIER / "core" / CORE_ID / "steps/select_contrasts/provenance/contrast_selection.json"
    source = bind(archive, sel_path, CORE_ID, P, SELECTION_SHA256)
    selected = json.loads(source.data)
    pairs = {(r["study_id"], r["experiment_id"]) for r in selected["selected_experiments"]}
    counts = selected["counts"]["selected"]
    studies = len({study for study, _ in pairs})
    if (studies, len(pairs)) != (counts["studies"], counts["experiments"]):
        raise ValueError("Selected ID and summary counts disagree")
    add(
        "cohort.studies",
        "Abstract; Results cohort; Methods cohort; Figures 2B/4A/4B/S2",
        studies,
        "studies",
        source,
        "counts.selected.studies",
        "Distinct selected study_id",
        "Recounted from selected_experiments",
    )
    add(
        "cohort.pairs",
        "Abstract; Results cohort; Methods cohort",
        len(pairs),
        "paired experiments",
        source,
        "counts.selected.experiments",
        "Distinct selected study_id and experiment_id",
        "Recounted from selected_experiments",
    )
    tiers = Counter(r["control_tier"] for r in selected["experiments"] if r["selected"])
    if sum(tiers.values()) != len(pairs):
        raise ValueError("Selected tier counts disagree with pair count")
    for key, tier in (
        ("tier1", "tier_1_healthy_normal"),
        ("tier2", "tier_2_condition_negative_screened"),
    ):
        add(
            "cohort." + key,
            "Methods cohort selection",
            tiers[tier],
            "paired experiments",
            source,
            "experiments[].control_tier",
            f"selected=true and control_tier={tier}",
            "Counted selected records",
        )
    add(
        "cohort.reversed",
        "Methods direction harmonization",
        selected["counts"]["reversed_experiments"],
        "paired experiments",
        source,
        "counts.reversed_experiments",
        "Selected cohort",
        "Read selection summary",
    )
    reduced = {(s, e) for s, e in pairs if e != "bsdb:40013792-1"}
    ssource = Source(sel_path, CORE_ID, P, SENS, source.digest, source.data)
    for key, value, unit in (
        ("studies", len({s for s, e in reduced}), "studies"),
        ("pairs", len(reduced), "paired experiments"),
        ("lists", len(reduced) * 2, "directional lists"),
    ):
        add(
            "s4.sensitivity." + key,
            "Table S-4 within-patient sensitivity",
            value,
            unit,
            ssource,
            "selected_experiments[].study_id,experiment_id",
            "Drop only bsdb:40013792-1; two directions per pair",
            "Recounted selected IDs",
        )

    matrix = arm_file("inputs/taxa_trait_matrix.tsv", "all-host BugSigDB reference taxon universe")
    wide = arm_file("inputs/study_trait_profiles_wide.tsv")
    figure_one_sites(archive, wide, add)
    feature_totals = annotation.sum(axis=1)
    add(
        "cohort.background_taxa",
        "Methods enrichment; Results annotation coverage",
        annotation.shape[0],
        "background taxa",
        matrix,
        "matrix rows",
        "All reported taxa including unannotated taxa",
        "Verified release input matrix",
    )
    add(
        "cohort.unannotated_taxa",
        "Results annotation coverage",
        int((feature_totals == 0).sum()),
        "background taxa",
        matrix,
        "row sum of retained trait columns",
        "Sum equals zero across all retained traits",
        "Recounted matrix rows",
    )
    add(
        "cohort.traits",
        "Results enrichment; Methods trait universe; Figures 2B/4A/4B",
        len(traits),
        "tested traits",
        wide,
        "trait columns",
        "All retained phenotype columns after three profile key columns",
        "Verified release profile matrix",
    )
    add(
        "cohort.lists",
        "Abstract; Methods enrichment; Results enrichment; Figure 2B",
        len(profiles),
        "directional lists",
        wide,
        "study_id,experiment_id,inc_dec",
        "Count direction-specific rows for both directions of selected pairs",
        "Verified release profile keys",
    )
    empty = {key[:2] for key, n in zip(profiles, incidence @ feature_totals, strict=True) if n == 0}
    if {k[:2] for k in profiles} != pairs:
        raise ValueError("Profile pairs disagree with selection")
    usable = pairs - empty
    for key, value, unit, selection in (
        (
            "empty_pairs",
            len(empty),
            "paired experiments",
            "At least one direction has zero total retained trait annotations",
        ),
        (
            "eligible_pairs",
            len(usable),
            "paired experiments",
            "Both directions have positive total retained trait annotations",
        ),
        (
            "eligible_studies",
            len({s for s, e in usable}),
            "studies",
            "Distinct study_id with at least one eligible pair",
        ),
    ):
        add(
            "direction." + key,
            "Methods raw-fraction direction test (Analysis C)",
            value,
            unit,
            wide,
            "row sum of retained trait columns grouped by study_id,experiment_id",
            selection,
            "Reconstructed profile totals from bound taxon incidence and annotation matrices",
        )

    ora = arm_file("trait_enrichment_results.tsv")
    with io.StringIO(ora.data.decode("utf-8")) as stream:
        meta = {}
        while (line := stream.readline()).startswith("#"):
            k, v = line[1:].split(":", 1)
            meta[k.strip()] = v.strip()
        reader = csv.DictReader(stream, fieldnames=line.strip().split("\t"), delimiter="\t")
        hits = Counter()
        active_lists = set()
        directions = Counter()
        for r in reader:
            if float(r["fdr_q"]) > float(meta["P-Threshold"]) or float(r["fold"]) < float(
                meta["Min-Fold"]
            ):
                raise ValueError("A reported discovery fails the declared cutoffs")
            hits[r["trait"]] += 1
            active_lists.add((r["study_id"], r["experiment_id"], r["inc_dec"]))
            directions[r["inc_dec"]] += 1
    nominal_path = BOOT / "nominal-check.json"
    nominal = json.loads(
        verified_bytes(REPO / nominal_path, tracked_digest(REPO, BOOT_PIN, nominal_path))
    )["taxon"]
    verified = {
        "calls": sum(hits.values()),
        "profiles_with_calls": len(active_lists),
        "traits_with_calls": len(hits),
        "ranked_traits": sum(n >= 2 for n in hits.values()),
        "verified_q_values": len(profiles) * len(traits),
    }
    if any(nominal[k] != v for k, v in verified.items()) or verified["calls"] != int(
        meta["Significant-Hits"]
    ):
        raise ValueError("Nominal bootstrap and original enrichment counts disagree")
    for key, field, unit, selection in (
        ("q_threshold", "P-Threshold", "BH q", "Upper tail; global Benjamini-Hochberg correction"),
        ("min_fold", "Min-Fold", "fold enrichment", "Observed / expected count"),
        (
            "tests",
            "Total-Tests-Performed",
            "trait-list tests",
            "Full global test family across both directions",
        ),
    ):
        add(
            "ora." + key,
            "Methods enrichment; Results enrichment",
            meta[field],
            unit,
            ora,
            "header: " + field,
            selection,
            "Read release header; checked cutoffs on all discovery rows",
        )
    for key, value, unit, field, sel in (
        ("calls", verified["calls"], "trait-list calls", "all rows", "Count discovery rows"),
        (
            "active_traits",
            verified["traits_with_calls"],
            "traits",
            "trait",
            "Distinct traits with at least one discovery",
        ),
        (
            "active_lists",
            verified["profiles_with_calls"],
            "directional lists",
            "study_id,experiment_id,inc_dec",
            "Distinct lists with at least one discovery",
        ),
        (
            "ranked_traits",
            verified["ranked_traits"],
            "traits",
            "trait",
            "At least two called lists per ranked trait",
        ),
        (
            "increased_calls",
            directions["inc"],
            "trait-list calls",
            "inc_dec",
            "Disease-oriented inc rows",
        ),
        (
            "decreased_calls",
            directions["dec"],
            "trait-list calls",
            "inc_dec",
            "Disease-oriented dec rows",
        ),
        (
            "most_called",
            max(hits.values()),
            "directional lists",
            "trait",
            "Maximum discovery count for one trait",
        ),
    ):
        add(
            "ora." + key,
            "Results enrichment; Figures 2B/4A/4B",
            value,
            unit,
            ora,
            field,
            sel,
            "Recounted archived upper-tail discoveries at global BH q <= 0.001 and fold >= 1.5",
        )

    for prefix, subdir, pop in (
        ("primary", "", PRIMARY),
        ("sensitivity", "without-within-patient", SENS),
    ):
        path = S4 / subdir / "Table_S_anatomy_15site_three_arm.tsv"
        source = bind(REPO, path, CORE_ID, S4_PIN, tracked_digest(REPO, S4_PIN, path), pop)
        with io.StringIO(source.data.decode("utf-8")) as stream:
            table = list(csv.DictReader(stream, delimiter="\t"))
        loc = "Table S-4 " + prefix + " cohort; Results anatomical concordance"
        for key, val, unit, field, sel in (
            (
                "rows",
                len(table),
                "site-trait rows",
                "anatomical_region,direction_rank",
                "All table rows",
            ),
            (
                "sites",
                len({r["anatomical_region"] for r in table}),
                "anatomical regions",
                "anatomical_region",
                "Distinct regions",
            ),
            (
                "all_arms",
                sum(r["concordance"] == "★ (3/3)" for r in table),
                "site-trait rows",
                "concordance",
                "Exactly ★ (3/3)",
            ),
        ):
            add(
                "s4." + prefix + "." + key,
                loc,
                val,
                unit,
                source,
                field,
                sel,
                "Recounted the checked-in Table S-4",
            )
        if prefix == "primary":
            for site, key in (("Saliva", "saliva"), ("Feces (stool)", "stool")):
                for field in ("comparisons", "studies"):
                    values = {r[field] for r in table if r["anatomical_region"] == site}
                    if len(values) != 1:
                        raise ValueError(f"Ambiguous Table S-4 {field} for {site}")
                    add(
                        "s4." + key + "." + field,
                        loc,
                        values.pop(),
                        field,
                        source,
                        field,
                        "anatomical_region=" + site,
                        "Verified all trait rows for this site give the same denominator",
                    )

    path = BOOT / "summary.json"
    source = bind(REPO, path, PROTOCOL, SUMMARY_PIN, tracked_digest(REPO, SUMMARY_PIN, path))
    summary = json.loads(source.data)
    if summary["protocol"] != PROTOCOL:
        raise ValueError("Unexpected bootstrap protocol")
    for key, unit in (("replicates", "bootstrap replicates"), ("seed", "random seed")):
        add(
            "bootstrap." + key,
            "Methods taxon bootstrap",
            summary[key],
            unit,
            source,
            key,
            "548-study phenotype bootstrap",
            "Read checked-in bootstrap summary",
        )
    group = summary["cohort_results"]["taxon"]["groups"]["convergent"]
    path = BOOT / "feature_activity.tsv"
    source = bind(REPO, path, PROTOCOL, BOOT_PIN, tracked_digest(REPO, BOOT_PIN, path))
    with io.StringIO(source.data.decode("utf-8")) as stream:
        features = [
            r
            for r in csv.DictReader(stream, delimiter="\t")
            if r["method"] == "taxon" and r["convergent_in_manuscript"] == "1"
        ]
    if group["n_features"] != len(features) or any(
        int(r["replicates"]) != summary["replicates"] for r in features
    ):
        raise ValueError("Bootstrap feature table and summary disagree")
    bs_loc = "Results convergent set; Methods taxon bootstrap; Table 1"
    selected_features = "method=taxon and convergent_in_manuscript=1"
    add(
        "bootstrap.convergent_features",
        bs_loc,
        len(features),
        "traits",
        source,
        "trait",
        selected_features,
        "Counted feature rows",
    )
    add(
        "bootstrap.always_active",
        bs_loc,
        sum(r["replicates_with_any_call"] == r["replicates"] for r in features),
        "traits",
        source,
        "replicates_with_any_call,replicates",
        selected_features + "; equal replicate counts",
        "Recounted feature activity",
    )
    [lignin] = [r for r in features if r["trait"] == "METPO:2000103|GO:0046274"]
    add(
        "bootstrap.lignin_active",
        bs_loc,
        int(lignin["replicates_with_any_call"]),
        "bootstrap replicates",
        source,
        "replicates_with_any_call",
        selected_features + "; trait=METPO:2000103|GO:0046274",
        "Read matching feature row",
    )
    if len({r[0] for r in rows}) != len(rows):
        raise ValueError("Duplicate claim IDs")
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--runs-root", required=True, type=Path)
    args = parser.parse_args()
    rows = collect(args.runs_root)
    writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    writer.writerow(HEADER)
    writer.writerows(rows)
