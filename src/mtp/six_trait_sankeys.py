"""Six-trait ORA Sankeys: condition -> body-site group, one coloured lane per Table 1 trait (#2471).

Ported from closed PR #315's scripts/generate_six_trait_sankey.py (head d500113f), which drew the
September six-trait Sankeys the deck showed. The design is PR #315's (Ilyas): the body-site
display groups, the stacked Bezier ribbons, the trait colours, and the support thresholds
(at least 2 profiles from at least 1 study per link, the 25 conditions with the most
support). What changed:

* Labels. Trait names come from the column metadata through ``display_trait_label``, so
  METPO:1000608 is "facultative (aerobe or anaerobe)", as on the plates and the oxygen-group
  Sankeys, not "facultatively aerobic".
* Input. The complete ranked ORA table, checked as the oxygen-group Sankeys check it; a link
  counts a profile only when its ORA call is significant (``is_significant``). PR #315 read
  the same calls from ``trait_enrichment_results.tsv``.
* Wording. PR #315's text spoke of "positive-z profiles" and a "z <= 0 background"; the
  ribbons are ORA-enriched profiles and the grey margin was only an outline, so both are
  described as what they are. The width legend is drawn at the widths the ribbons use.
* Shade. PR #315 shaded each ribbon by the mean z-equivalent of its ORA p-values,
  sqrt(2 ln 1/p), capped at 3.5, on a 0-2.9 colour bar. Every significant call has p below
  5e-5, so every ribbon saturated and the bars encoded nothing; ribbons are now drawn in their
  trait's colour, with a plain colour key (#2527). The z-equivalent stays in the link tables.
* Ties. PR #315 cut at 25 conditions with an unstable sort; here conditions tied with the
  25th are all kept, and the figure and provenance say how many were drawn (#2528).
* Dropped from PR #315: its command-line options (direction, thresholds, condition cap), its
  fallback to full_dump.csv when experiments.tsv is missing, the background-universe ("M")
  footer line, and the trunk wording of its legend. Rows PR #315 dropped silently (no
  experiment metadata, blank body site) now stop the run, as in the oxygen-group Sankeys.
* Provenance: code commit, input paths and SHA-256s, thresholds, labels, counts and output
  hashes, written last; outputs are drawn in a staging folder and moved in when the run ends.

The figures describe profile-level ORA calls on curated taxon signatures, not organism
abundance or physiology.
"""

from __future__ import annotations

import argparse
import importlib.metadata
import json
import shutil
import sys
import tempfile
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from mtp.guild_sankeys import (
    COLUMN_METADATA_NAME,
    EXPERIMENTS_NAME,
    OxygenGroup,
    check_complete,
    load_ora,
    read_header,
    read_term_names,
    sha256,
)
from mtp.paths import DERIVED_DATA_DIR
from mtp.trait_guilds import column_term_id
from mtp.trait_key_policy import display_trait_label, read_recorded_member_ids

DEFAULT_OUTPUT_DIR = DERIVED_DATA_DIR / "six_trait_sankeys"
PROVENANCE_NAME = "six_trait_sankeys_provenance.json"
OUTPUT_PREFIX = "six_trait_sankey_"
DIRECTION_WORDS = {"inc": "increased", "dec": "decreased"}

# PR #315's six traits and colours, in its order
TRAITS: tuple[tuple[str, str], ...] = (
    ("METPO:1000608", "#1f77b4"),
    ("METPO:2000103|GO:0030245", "#d95f02"),
    ("METPO:1000668", "#2ca02c"),
    ("METPO:1000683", "#e377c2"),
    ("METPO:2000103|pathways:arsenate_reduction", "#e6ab02"),
    ("METPO:1000623", "#9467bd"),
)
MIN_PROFILES = 2
MIN_STUDIES = 1
MAX_CONDITIONS = 25
Z_CAP = 3.5

# PR #315's body-site display groups, matched on the longest key contained in the site
BODY_SITE_MAP = {
    "feces": "Feces",
    "stool": "Feces",
    "saliva": "Oral cavity /\ndental",
    "oral cavity": "Oral cavity /\ndental",
    "tongue": "Oral cavity /\ndental",
    "dental plaque": "Oral cavity /\ndental",
    "supragingival plaque": "Oral cavity /\ndental",
    "subgingival": "Oral cavity /\ndental",
    "oropharynx": "Oral cavity /\ndental",
    "pharynx": "Oral cavity /\ndental",
    "gingival sulcus": "Oral cavity /\ndental",
    "vagina": "Vaginal /\nreproductive",
    "cervix": "Vaginal /\nreproductive",
    "cervicovaginal": "Vaginal /\nreproductive",
    "endometrium": "Vaginal /\nreproductive",
    "semen": "Vaginal /\nreproductive",
    "penis": "Vaginal /\nreproductive",
    "nasal cavity": "Upper airway /\nnasal",
    "nasopharynx": "Upper airway /\nnasal",
    "throat": "Upper airway /\nnasal",
    "nose": "Upper airway /\nnasal",
    "upper respiratory tract": "Upper airway /\nnasal",
    "colon": "Lower GI tract",
    "duodenum": "Lower GI tract",
    "ileum": "Lower GI tract",
    "rectum": "Lower GI tract",
    "intestine": "Lower GI tract",
    "cecum": "Lower GI tract",
    "small intestine": "Lower GI tract",
    "stomach": "Stomach /\nesophagus",
    "mucosa of body of stomach": "Stomach /\nesophagus",
    "gastric mucosa": "Stomach /\nesophagus",
    "esophagus": "Stomach /\nesophagus",
    "eye": "Ocular / eye",
    "conjunctiva": "Ocular / eye",
    "tear film": "Ocular / eye",
    "ocular surface": "Ocular / eye",
    "meconium": "Birth-associated\nsamples",
    "placenta": "Birth-associated\nsamples",
    "amniotic fluid": "Birth-associated\nsamples",
    "breast milk": "Birth-associated\nsamples",
    "cord blood": "Birth-associated\nsamples",
    "lung": "Lower airway /\nlung",
    "bronchus": "Lower airway /\nlung",
    "lower respiratory tract": "Lower airway /\nlung",
    "sputum": "Lower airway /\nlung",
    "skin": "Skin",
    "scalp": "Skin",
    "forehead": "Skin",
    "colonic mucosa": "Intestinal / GI\nmucosa",
    "duodenal mucosa": "Intestinal / GI\nmucosa",
    "intestinal mucosa": "Intestinal / GI\nmucosa",
}


def display_site(raw_site: str) -> str:
    """PR #315's grouping: the group of the longest key the site contains, else the site."""
    lower = raw_site.strip().lower()
    for key in sorted(BODY_SITE_MAP, key=len, reverse=True):
        if key in lower:
            return BODY_SITE_MAP[key]
    return raw_site.strip()


@dataclass(frozen=True)
class Trait:
    column: str
    label: str
    color: str


def six_traits(
    member_ids_by_trait: Mapping[str, Sequence[str] | str], term_names: Mapping[str, str]
) -> tuple[Trait, ...]:
    """The six traits with the labels the tables and plates use."""
    found = []
    for column, color in TRAITS:
        term = column_term_id(column)
        name = term_names.get(term, term)
        # PR #315 showed "arsenate_reduction" as "arsenate reduction"
        label = display_trait_label(term, name, member_ids_by_trait.get(term)).replace("_", " ")
        found.append(Trait(column=column, label=label, color=color))
    return tuple(found)


def z_equivalent(p_values: pd.Series) -> pd.Series:
    """sqrt(2 ln(1/p)), capped: PR #315's z-equivalent of an ORA p-value, kept in the link
    tables as mean_z; it no longer shades the ribbons (#2527)."""
    clamped = p_values.astype(float).clip(lower=1e-15, upper=1.0)
    z = np.sqrt(np.clip(2 * np.log(1.0 / clamped.to_numpy()), 0.0, None))
    return pd.Series(z, index=p_values.index).clip(0.0, Z_CAP)


def significant_calls(
    enrichment: Path, experiments: Path, traits: Sequence[Trait]
) -> tuple[pd.DataFrame, dict[str, int]]:
    """Significant ORA calls for the six traits, with condition, display site and z-equivalent.

    The table is checked as the oxygen-group Sankeys check it: complete upper-tail export,
    every profile joined to a human experiment with a condition and body site, every trait
    tested on every profile.
    """
    header = read_header(enrichment)
    ora = load_ora(enrichment, experiments)
    check_complete(ora, header, [OxygenGroup(t.column, t.label, (t.column,)) for t in traits])
    calls = pd.read_csv(
        enrichment,
        sep="\t",
        comment="#",
        usecols=["profile_id", "trait", "p_value", "is_significant"],
        dtype=str,
        keep_default_na=False,
    )
    calls = calls[
        (calls["is_significant"] == "True") & calls["trait"].isin([t.column for t in traits])
    ]
    calls = calls.merge(ora.profiles, on="profile_id", how="left", validate="many_to_one")
    calls["display_site"] = calls["body_site"].map(display_site)
    calls["z"] = z_equivalent(calls["p_value"])
    counts = {**ora.counts, "six_trait_calls": len(calls)}
    return calls.reset_index(drop=True), counts


def link_table(
    calls: pd.DataFrame, direction: str, max_conditions: int | None = MAX_CONDITIONS
) -> pd.DataFrame:
    """One row per (condition, display site, trait) link with enough support, for the
    max_conditions conditions with the most supported profiles (PR #315's rule), keeping any
    condition tied with the last one kept (#2528)."""
    side = calls[calls["inc_dec"] == direction]
    links = (
        side.groupby(["condition", "display_site", "trait"])
        .agg(
            n_profiles=("profile_id", "nunique"),
            n_studies=("study_id", "nunique"),
            mean_z=("z", "mean"),
        )
        .reset_index()
    )
    links = links[(links["n_profiles"] >= MIN_PROFILES) & (links["n_studies"] >= MIN_STUDIES)]
    totals = links.groupby("condition")["n_profiles"].sum()
    order = sorted(totals.index, key=lambda c: (-int(totals[c]), c))
    if max_conditions is not None and len(order) > max_conditions:
        # Conditions tied with the last one kept are kept too (#2528)
        floor = int(totals[order[max_conditions - 1]])
        order = [c for c in order if int(totals[c]) >= floor]
    links = links[links["condition"].isin(order)].copy()
    rank = {c: i for i, c in enumerate(order)}
    links["_r"] = links["condition"].map(rank)
    return (
        links.sort_values(["_r", "display_site", "trait"]).drop(columns="_r").reset_index(drop=True)
    )


def ribbon_width(n_profiles: float) -> float:
    """PR #315's ribbon width for a link of n profiles, in plot units."""
    return float(np.clip(0.04 + 0.035 * np.sqrt(n_profiles), 0.05, 0.55))


def draw(
    links: pd.DataFrame,
    traits: Sequence[Trait],
    direction: str,
    thresholds: Mapping[str, str],
    drawn_note: str,
    png: Path,
    svg: Path,
) -> None:
    """PR #315's figure: conditions left, body-site groups right, stacked trait ribbons."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.patches as patches
    import matplotlib.pyplot as plt
    from matplotlib.path import Path as MplPath

    word = DIRECTION_WORDS[direction]
    fig, ax = plt.subplots(figsize=(24.0, 24.0), dpi=200)
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 100)
    ax.axis("off")
    ax.text(
        3.0,
        96.5,
        f"Six shared traits, individual conditions: {word} profile Sankey",
        fontsize=22,
        fontweight="bold",
        color="#111111",
        va="top",
    )
    subtitle = "\n".join(
        [
            f"Coloured curves are {word} profiles ORA-enriched for the trait (BH q ≤ "
            f"{thresholds['q']}, fold ≥ {thresholds['fold']}); one colour per trait.",
            "Width grows with the number of such profiles; colour = trait.",
            "Within each condition and body-site stack, curves are ordered thick to thin.",
            "Node key: links = trait-specific links drawn, traits = distinct traits, "
            "n = enriched-profile memberships summed over the links drawn.",
            drawn_note,
        ]
    )
    ax.text(3.0, 94.0, subtitle, fontsize=10.5, color="#333333", va="top", linespacing=1.4)
    if links.empty:
        ax.text(50, 50, "No condition → body-site link passes support.", ha="center", fontsize=16)
        fig.savefig(png, dpi=250, bbox_inches="tight")
        fig.savefig(svg, bbox_inches="tight")
        plt.close(fig)
        return

    ax.text(22.0, 86.0, "Individual conditions", fontsize=14, fontweight="bold", ha="center")
    ax.text(66.0, 86.0, "Body-site display groups", fontsize=14, fontweight="bold", ha="center")
    conditions = list(dict.fromkeys(links["condition"]))
    site_totals = links.groupby("display_site")["n_profiles"].sum()
    sites = sorted(site_totals.index, key=lambda s: (-int(site_totals[s]), s))
    top, bottom = 82.0, 10.0
    cond_y = {
        c: top - (i + 0.5) * (top - bottom) / len(conditions) for i, c in enumerate(conditions)
    }
    site_y = {s: top - (i + 0.5) * (top - bottom) / len(sites) for i, s in enumerate(sites)}
    x_cond, x_site, node_w = 32.0, 60.0, 1.4
    links = links.copy()
    links["width"] = links["n_profiles"].map(ribbon_width)
    links["_id"] = range(len(links))
    links["c_idx"] = links["condition"].map({c: i for i, c in enumerate(conditions)})
    links["s_idx"] = links["display_site"].map({s: i for i, s in enumerate(sites)})
    cond_w = links.groupby("condition")["width"].sum()
    site_w = links.groupby("display_site")["width"].sum()

    def stack(
        order: pd.DataFrame, key: str, centre: Mapping[str, float], total: pd.Series
    ) -> dict[int, tuple[float, float]]:
        cursor = {name: centre[name] + float(total[name]) / 2 for name in centre}
        bounds = {}
        for record in order.to_dict("records"):
            upper = cursor[record[key]]
            cursor[record[key]] = upper - float(record["width"])
            bounds[int(record["_id"])] = (upper - float(record["width"]), upper)
        return bounds

    at_cond = stack(
        links.sort_values(["c_idx", "s_idx", "n_profiles"], ascending=[True, True, False]),
        "condition",
        cond_y,
        cond_w,
    )
    at_site = stack(
        links.sort_values(["s_idx", "c_idx", "n_profiles"], ascending=[True, True, False]),
        "display_site",
        site_y,
        site_w,
    )
    colors = {t.column: t.color for t in traits}

    def node(x: float, y: float, height: float) -> None:
        ax.add_patch(
            patches.FancyBboxPatch(
                (x - node_w / 2, y - height / 2),
                node_w,
                height,
                boxstyle=patches.BoxStyle.Round(pad=0.1, rounding_size=0.3),
                facecolor="#f4f4f4",
                edgecolor="#555555",
                linewidth=1.2,
                zorder=10,
            )
        )

    for kind, names, centre, widths, x, ha in (
        ("condition", conditions, cond_y, cond_w, x_cond, "right"),
        ("display_site", sites, site_y, site_w, x_site, "left"),
    ):
        for name in names:
            part = links[links[kind] == name]
            node(x, centre[name], max(float(widths[name]), 0.6))
            text = (
                f"{name.replace(chr(10), ' ')}\nlinks={len(part)}, "
                f"traits={part['trait'].nunique()}, n={int(part['n_profiles'].sum())}"
            )
            ax.text(
                x - 1.8 if ha == "right" else x + 1.8,
                centre[name],
                text,
                ha=ha,
                va="center",
                fontsize=9.5,
            )

    def ribbon(x0: float, lo0: float, hi0: float, x1: float, lo1: float, hi1: float) -> Any:
        dx = (x1 - x0) * 0.5
        verts = [
            (x0, lo0),
            (x0 + dx, lo0),
            (x1 - dx, lo1),
            (x1, lo1),
            (x1, hi1),
            (x1 - dx, hi1),
            (x0 + dx, hi0),
            (x0, hi0),
            (x0, lo0),
        ]
        codes = [
            MplPath.MOVETO,
            MplPath.CURVE4,
            MplPath.CURVE4,
            MplPath.CURVE4,
            MplPath.LINETO,
            MplPath.CURVE4,
            MplPath.CURVE4,
            MplPath.CURVE4,
            MplPath.CLOSEPOLY,
        ]
        return MplPath(verts, codes)

    for record in links.to_dict("records"):
        lo0, hi0 = at_cond[int(record["_id"])]
        lo1, hi1 = at_site[int(record["_id"])]
        shade = colors[record["trait"]]
        ax.add_patch(
            patches.PathPatch(
                ribbon(x_cond + node_w / 2, lo0, hi0, x_site - node_w / 2, lo1, hi1),
                facecolor=shade,
                edgecolor="none",
                alpha=0.85,
                zorder=4,
            )
        )

    # A plain colour key: every significant call saturated PR #315's shade scale (#2527)
    ax.text(83.0, 91.0, "Traits", fontsize=14, fontweight="bold")
    for i, trait in enumerate(traits):
        y = 87.0 - i * 3.2
        ax.add_patch(patches.Rectangle((83.0, y), 2.4, 1.6, facecolor=trait.color, alpha=0.85))
        ax.text(86.0, y + 0.8, trait.label, fontsize=11.0, fontweight="bold", va="center")

    # Width legend at the widths the ribbons use
    ax.text(
        50.0,
        5.5,
        "Ribbon width: enriched profiles per link",
        fontsize=11.0,
        fontweight="bold",
        ha="center",
    )
    x_leg = 32.0
    for n in (2, 10, 50):
        width = ribbon_width(n)
        ax.add_patch(patches.Rectangle((x_leg, 3.5 - width / 2), 3.0, width, facecolor="#555555"))
        ax.text(x_leg + 3.5, 3.5, f"n={n}", va="center", fontsize=9.0)
        x_leg += 9.5
    footer = (
        f"Links need ≥ {MIN_PROFILES} enriched profiles from ≥ {MIN_STUDIES} study; the "
        f"{MAX_CONDITIONS} conditions with the most supported profiles are drawn, with any tied "
        "with the last. Node counts are "
        "profile-trait memberships, not deduplicated profiles.\nProfile-level ORA on curated "
        "taxon signatures: how often a signature's reported taxa carry the annotation relative to "
        "the background, not organism abundance, pathway activity or disease causation."
    )
    ax.text(3.0, 0.8, footer, fontsize=8.5, color="#555555", va="bottom", linespacing=1.3)
    fig.savefig(png, dpi=250, bbox_inches="tight")
    fig.savefig(svg, bbox_inches="tight")
    plt.close(fig)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--enrichment", type=Path, required=True)
    parser.add_argument("--experiments", type=Path)
    parser.add_argument("--column-metadata", type=Path)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    parser.add_argument("--overwrite", action="store_true")
    parser.add_argument("--code-commit", default="")
    return parser


def _own(path: Path) -> bool:
    return path.is_file() and (
        path.name == PROVENANCE_NAME
        or (path.name.startswith(OUTPUT_PREFIX) and path.suffix in {".png", ".svg", ".tsv"})
    )


def main(argv: Sequence[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    enrichment: Path = args.enrichment
    experiments: Path = args.experiments or enrichment.with_name(EXPERIMENTS_NAME)
    column_metadata: Path = args.column_metadata or enrichment.with_name(COLUMN_METADATA_NAME)
    output_dir: Path = args.output_dir
    present = (
        [p for p in output_dir.iterdir() if p.name != ".DS_Store"] if output_dir.exists() else []
    )
    foreign = [p.name for p in present if not _own(p)]
    if foreign or (present and not args.overwrite):
        print(
            f"{output_dir} holds {sorted(p.name for p in present)}; pass --overwrite "
            "(only this module's files may be there)",
            file=sys.stderr,
        )
        return 2

    thresholds = {
        k: read_header(enrichment)[v] for k, v in (("q", "Stat-Threshold"), ("fold", "Min-Fold"))
    }
    traits = six_traits(read_recorded_member_ids(column_metadata), read_term_names(column_metadata))
    calls, counts = significant_calls(enrichment, experiments, traits)
    figures: dict[str, Any] = {}
    tables = {}
    for direction in DIRECTION_WORDS:
        drawn = link_table(calls, direction)
        passing = link_table(calls, direction, max_conditions=None)
        stem = f"{OUTPUT_PREFIX}{DIRECTION_WORDS[direction]}"
        tables[direction] = (stem, drawn)
        figures[stem] = {
            "links_passing": len(passing),
            "conditions_passing": int(passing["condition"].nunique()),
            "links": len(drawn),
            "conditions": int(drawn["condition"].nunique()),
            "display_sites": int(drawn["display_site"].nunique()),
            "memberships": int(drawn["n_profiles"].sum()),
            "fecal_memberships": int(
                drawn.loc[drawn["display_site"] == "Feces", "n_profiles"].sum()
            ),
            "by_trait": {
                t.column: int(drawn.loc[drawn["trait"] == t.column, "n_profiles"].sum())
                for t in traits
            },
        }
    output_dir.parent.mkdir(parents=True, exist_ok=True)
    staging = Path(
        tempfile.mkdtemp(prefix=f".{output_dir.name}.", suffix=".partial", dir=output_dir.parent)
    )
    try:
        written = []
        for direction, (stem, drawn) in tables.items():
            figure = figures[stem]
            note = (
                f"Drawn: {figure['links']} of {figure['links_passing']} links that pass support "
                f"({figure['conditions']} of {figure['conditions_passing']} conditions)."
            )
            drawn.to_csv(staging / f"{stem}_links.tsv", sep="\t", index=False)
            draw(
                drawn,
                traits,
                direction,
                thresholds,
                note,
                staging / f"{stem}.png",
                staging / f"{stem}.svg",
            )
            written += [
                staging / f"{stem}_links.tsv",
                staging / f"{stem}.png",
                staging / f"{stem}.svg",
            ]
        provenance = {
            "code_commit": args.code_commit,
            "script_sha256": sha256(Path(__file__).resolve()),
            "inputs": {
                name: {"path": str(path.resolve()), "sha256": sha256(path)}
                for name, path in (
                    ("enrichment", enrichment),
                    ("experiments", experiments),
                    ("column_metadata", column_metadata),
                )
            },
            "ora_thresholds": thresholds,
            "support": {
                "min_profiles": MIN_PROFILES,
                "min_studies": MIN_STUDIES,
                "max_conditions": MAX_CONDITIONS,
            },
            "traits": [{"column": t.column, "label": t.label, "color": t.color} for t in traits],
            "counts": {"input": counts, "figures": figures},
            "outputs": {p.name: sha256(p) for p in written},
            "versions": {
                name: importlib.metadata.version(name) for name in ("matplotlib", "numpy", "pandas")
            },
        }
        (staging / PROVENANCE_NAME).write_text(
            json.dumps(provenance, indent=1) + "\n", encoding="utf-8"
        )
        output_dir.mkdir(parents=True, exist_ok=True)
        (output_dir / PROVENANCE_NAME).unlink(missing_ok=True)
        names = {p.name for p in staging.iterdir()}
        for path in sorted(staging.iterdir(), key=lambda p: p.name == PROVENANCE_NAME):
            if path.name != PROVENANCE_NAME:
                path.replace(output_dir / path.name)
        for path in output_dir.iterdir():
            if _own(path) and path.name not in names:
                path.unlink()
        (staging / PROVENANCE_NAME).replace(output_dir / PROVENANCE_NAME)
    finally:
        shutil.rmtree(staging, ignore_errors=True)
    for path in written:
        print(f"Wrote {output_dir / path.name}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
