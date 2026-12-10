"""Replay MTP #2687 with the release ORA profiles, experiments and column metadata.

Write one production PNG, its underlying Plotly figure, a vector PDF, and the
HIV evidence behind its quantities into the supplied output folder. 2026-12-05.
"""

import argparse
from pathlib import Path
from unittest.mock import patch

import pandas as pd
import plotly.graph_objects as go
from scipy.stats import binomtest

from mtp import deck_visualizations as dv


def record_evidence(profiles: Path, experiments: Path, output: Path, figure: str) -> None:
    traits = list(dv.TABLE_1_TRAITS)
    scores, metadata = dv.load_profile_data(profiles, experiments, traits)
    hiv = metadata.loc[metadata["condition"].eq("HIV infection")]
    keys = ["study_id", "experiment_id"]
    hiv = hiv[[*keys, "body_site"]].drop_duplicates()
    available = scores.merge(hiv, on=keys, how="inner")
    available[[*keys, "body_site", "inc_dec"]].sort_values([*keys, "inc_dec"]).to_csv(
        output / "hiv_profiles.tsv", sep="\t", index=False
    )
    if figure == "3":
        trait = next(
            lead["trait_id"]
            for lead in dv.EXPLORATORY_LEADS
            if lead["condition"] == "HIV infection"
        )
        fecal = available.loc[available["body_site"].eq("Feces")]
        means = fecal.groupby(["study_id", "inc_dec"])[trait].mean().unstack(fill_value=0)
        means = means.reindex(columns=["inc", "dec"], fill_value=0)
        means["shift"] = means["inc"] - means["dec"]
        means.to_csv(output / "hiv_fecal_study_mean_shifts.tsv", sep="\t")
        return
    rows = []
    for site, part in available.groupby("body_site"):
        by_direction = part.groupby(["study_id", "inc_dec"])[traits].sum()
        inc = by_direction.xs("inc", level="inc_dec") if "inc" in part.inc_dec.values else None
        dec = by_direction.xs("dec", level="inc_dec") if "dec" in part.inc_dec.values else None
        studies = sorted(part.study_id.unique())
        for trait in traits:
            increased = inc[trait].reindex(studies, fill_value=0) if inc is not None else 0
            decreased = dec[trait].reindex(studies, fill_value=0) if dec is not None else 0
            shifts = increased - decreased
            positive = int((shifts > 0).sum())
            negative = int((shifts < 0).sum())
            tested = positive + negative
            rows.append(
                {
                    "body_site": site,
                    "trait": trait,
                    "n_studies": len(studies),
                    "inc_wins": positive,
                    "dec_wins": negative,
                    "net_delta": (positive - negative) / len(studies),
                    "binom_p": binomtest(positive, tested).pvalue if tested else None,
                }
            )
    pd.DataFrame(rows).to_csv(output / "hiv_study_sum_sign_tests.tsv", sep="\t", index=False)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("figure", choices=["1", "3"])
    parser.add_argument("derived", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    output = args.output
    output.mkdir(parents=True, exist_ok=True)
    profiles = args.derived / "study_trait_profiles_ora_wide.tsv"
    experiments = args.derived / "experiments.tsv"
    if args.figure == "1":
        render = dv.generate_figure1_condition_anatomy_ora_heatmap
        filename = "figure1_condition_anatomy_ora_heatmap.png"
    else:
        render = dv.generate_figure3_lead_findings_ora_evidence
        filename = "figure3_lead_findings_ora_evidence.png"
    original_write_image = go.Figure.write_image

    def capture(figure, destination, **kwargs):
        original_write_image(figure, destination, **kwargs)
        figure.write_json(output / Path(filename).with_suffix(".json"))
        original_write_image(figure, output / Path(filename).with_suffix(".pdf"), **kwargs)

    with patch.object(go.Figure, "write_image", capture):
        render(profiles, experiments, output / filename)
    record_evidence(profiles, experiments, output, args.figure)


if __name__ == "__main__":
    main()
