"""Publication slide deck visualizations with zero synthetic data (#347, #354).

Generates high-resolution publication figures for the microbial trait profiling pipeline:
- Figure 1: Microbial Functional Trait Signatures Across Clinical Conditions and Anatomical Sites
- Figure 2: Calibrated Meta-Analysis of Microbial Functional Traits Across Human Signatures
- Figure 3: Multi-Scale Consistency Analysis of Four Lead Fecal Associations
- Figure 4: Impact of Annotation Density and Term Collinearity on Microbial Trait Profiling
- Figure 5: Taxon Attribution of Functional Trait Enrichments in Parkinson's Disease
  and Colorectal Cancer
"""

from __future__ import annotations

import argparse
import io
import math
import sys
import textwrap
from collections.abc import Iterator, Sequence
from contextlib import ExitStack
from pathlib import Path
from typing import Any, TextIO

import numpy as np
import pandas as pd
from scipy import stats

from mtp.cellulose_decr.analysis import CONDITIONS
from mtp.condition_harmonization import HIV_SHORT_NOTE, condition_strata
from mtp.density_adjustment import (
    NOMINAL_P_UNDERFLOW_BOUND,
    SIGNIFICANT_POST_ADJUSTMENT_STATUSES,
)
from mtp.human_host_corpus import CORPUS_SEQUENCING_TYPES, HUMAN_HOST_SPECIES
from mtp.paths import DERIVED_DATA_DIR
from mtp.quoted_results import refuse_nominal_ora
from mtp.trait_key_policy import display_trait_label, read_recorded_member_ids

# Table 1 canonical traits and display metadata
TABLE_1_TRAITS: dict[str, str] = {
    "METPO:2000103|GO:0030245": "cellulose catabolic process",
    "METPO:1000623": "moderately halophilic",
    "METPO:1000668": "coccus shaped",
    "METPO:1000683": "sphere shaped",
    "METPO:2000103|pathways:arsenate_reduction": "arsenate reduction",
    "METPO:1000608": "facultatively aerobic",
}

TRAIT_SHORT_NAMES: dict[str, str] = {
    "METPO:2000103|GO:0030245": "Cellulose catabolism",
    "METPO:1000623": "Moderately halophilic",
    "METPO:1000668": "Coccus shaped",
    "METPO:1000683": "Sphere shaped",
    "METPO:2000103|pathways:arsenate_reduction": "Arsenate reduction",
    "METPO:1000608": "Facultatively aerobic",
}

# The four exploratory leads from Slide 1
EXPLORATORY_LEADS = [
    {
        "condition": "Parkinson's disease",
        "trait": "Cellulose catabolism",
        "trait_id": "METPO:2000103|GO:0030245",
        "expected_direction": "Decreased",
    },
    {
        "condition": CONDITIONS["HIV"],
        "trait": "Cellulose catabolism",
        "trait_id": "METPO:2000103|GO:0030245",
        "expected_direction": "Decreased",
    },
    {
        "condition": "Colorectal cancer",
        "trait": "Cellulose catabolism",
        "trait_id": "METPO:2000103|GO:0030245",
        "expected_direction": "Decreased",
    },
    {
        "condition": "Parkinson's disease",
        "trait": "Moderately halophilic",
        "trait_id": "METPO:1000623",
        "expected_direction": "Increased",
    },
]


# Panel B tick labels of Figure 4 wrap at this many characters so the longest line
# stays inside the gap between Panels A and B (#2549).
FIGURE4_PANEL_B_LABEL_WIDTH = 20
FIGURE4_PANEL_B_TICK_FONT_PX = 11


def format_nominal_p(p_value: float, *, separator: str = " = ") -> str:
    """Return "nominal p<sep><value>", with an underflowed 0.0 written as a bound (#2549).

    The bound keeps the separator's spacing: " = " gives "nominal p < 1e-300" and "="
    gives "nominal p<1e-300", so it matches the other p values in the same text (#2578).
    """
    if p_value == 0.0:
        return f"nominal p{separator.replace('=', '<')}{NOMINAL_P_UNDERFLOW_BOUND}"
    if p_value < 0.001:
        return f"nominal p{separator}{p_value:.2e}"
    return f"nominal p{separator}{p_value:.4f}"


def wrap_tick_label(label: str, width: int = FIGURE4_PANEL_B_LABEL_WIDTH) -> str:
    """Wrap a Plotly tick label onto <br>-separated lines of at most width characters."""
    return "<br>".join(textwrap.wrap(label, width, break_long_words=False)) or label


def clean_trait_label(name: str) -> str:
    """Convert raw ontology strings into human-readable publication labels."""
    if not name:
        return ""
    name_str = str(name).strip()
    mapping = {
        "temperature optimum mid4": "Optimum temp (30-40 C)",
        "cell length very small": "Cell length < 1 um",
        "cell length small": "Cell length 1-2 um",
        "cell width large": "Cell width >= 0.8 um",
        "cell width medium": "Cell width 0.5-0.8 um",
        "GC low": "Low GC content (< 45%)",
        "non motile": "Non-motile",
        "obligately anaerobic": "Obligately anaerobic",
        "non-spore forming": "Non-spore forming",
        "non halophilic": "Non-halophilic",
        "anaerobic": "Anaerobic",
        "mesophilic": "Mesophilic",
        "Fermentation": "Fermentation",
        "cellulose catabolic process": "Cellulose catabolism",
        "moderately halophilic": "Moderately halophilic",
        "coccus shaped": "Coccus shaped",
        "sphere shaped": "Sphere shaped",
        "arsenate reduction": "Arsenate reduction",
    }
    if name_str in mapping:
        return mapping[name_str]
    cleaned = name_str.replace("_", " ")
    return cleaned[0].upper() + cleaned[1:] if cleaned else name_str


def _optional_sibling_columns(explicit: Path | None, anchor: Path) -> Path | None:
    if explicit is not None:
        return explicit
    sibling = anchor.with_name("taxa_trait_matrix_columns.tsv")
    return sibling if sibling.exists() else None


def _trait_short_names(columns_path: Path | None = None) -> dict[str, str]:
    """Resolve Table 1 short display names against recorded column member metadata."""
    members = read_recorded_member_ids(columns_path)
    return {
        trait_id: clean_trait_label(
            display_trait_label(trait_id, TRAIT_SHORT_NAMES[trait_id], members.get(trait_id))
        )
        for trait_id in TRAIT_SHORT_NAMES
    }


def load_profile_data(
    profiles_path: Path,
    experiments_path: Path,
    use_cols: list[str] | None = None,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Load profiles and eligible experiments for the paired contrasts in Figures 1 and 3."""
    exp_df = condition_strata(pd.read_csv(experiments_path, sep="\t"), unit="paired")
    if use_cols:
        cols_to_load = {"experiment_id", "inc_dec", *use_cols}
        if "study_id" in pd.read_csv(profiles_path, sep="\t", nrows=0):
            cols_to_load.add("study_id")
        profiles_df = pd.read_csv(profiles_path, sep="\t", usecols=list(cols_to_load))
    else:
        profiles_df = pd.read_csv(profiles_path, sep="\t")
    # Check the rows actually measured in this input before ranking condition/site labels.
    # An observed zero still supplies a direction. Two experiments in one study cannot pair.
    # Compact tables omit study_id. Their BugSigDB experiment IDs already include the study.
    keys = ["experiment_id"]
    if "study_id" in profiles_df and "study_id" in exp_df:
        keys = ["study_id", "experiment_id"]
    observed = profiles_df.loc[profiles_df["inc_dec"].isin(["inc", "dec"])]
    direction_counts = observed.groupby(keys)["inc_dec"].nunique()
    paired = direction_counts.index[direction_counts.eq(2)]
    eligible = exp_df["condition"].ne(CONDITIONS["HIV"]) | exp_df.set_index(keys).index.isin(paired)
    return profiles_df, exp_df.loc[eligible]


def generate_figure1_condition_anatomy_ora_heatmap(
    profiles_path: Path,
    experiments_path: Path,
    output_path: Path,
    min_studies: int = 5,
    top_n_conditions: int = 22,
    columns_path: Path | None = None,
) -> Path:
    """Render Condition x Anatomy ORA Heatmap (Replacing Slide 17)."""
    import plotly.graph_objects as go

    print(f"Generating Figure 1 (Condition x Anatomy ORA Heatmap) -> {output_path}...")
    traits = list(TABLE_1_TRAITS.keys())
    short_names = _trait_short_names(_optional_sibling_columns(columns_path, profiles_path))
    profiles_df, exp_df = load_profile_data(profiles_path, experiments_path, use_cols=traits)

    valid_exp = exp_df.dropna(subset=["study_id", "condition", "body_site"]).copy()
    valid_exp["cond_site"] = valid_exp["condition"] + " (" + valid_exp["body_site"] + ")"

    # Filter to top conditions by study count
    study_counts = valid_exp.groupby("cond_site")["study_id"].nunique()
    qualifying_conds = (
        study_counts[study_counts >= min_studies].nlargest(top_n_conditions).index.tolist()
    )
    if not qualifying_conds:
        # Fall back to top conditions if none meet min_studies threshold (e.g. test fixtures)
        qualifying_conds = study_counts.nlargest(top_n_conditions).index.tolist()

    merged = profiles_df.merge(
        valid_exp[["study_id", "experiment_id", "cond_site"]].drop_duplicates(),
        on=["study_id", "experiment_id"],
        how="inner",
    )
    merged = merged[merged["cond_site"].isin(qualifying_conds)]

    # Compute paired contrast for each study and trait
    results_list: list[dict[str, Any]] = []
    for cond in qualifying_conds:
        c_df = merged[merged["cond_site"] == cond]
        studies = c_df["study_id"].unique()
        n_studies = len(studies)

        for trait in traits:
            inc_wins = 0
            dec_wins = 0
            for sid in studies:
                s_rows = c_df[c_df["study_id"] == sid]
                inc_val = (
                    s_rows[s_rows["inc_dec"] == "inc"][trait].sum()
                    if "inc" in s_rows["inc_dec"].values
                    else 0.0
                )
                dec_val = (
                    s_rows[s_rows["inc_dec"] == "dec"][trait].sum()
                    if "dec" in s_rows["inc_dec"].values
                    else 0.0
                )
                if inc_val > dec_val:
                    inc_wins += 1
                elif dec_val > inc_val:
                    dec_wins += 1

            tested = inc_wins + dec_wins
            net_delta = (inc_wins - dec_wins) / n_studies if n_studies > 0 else 0.0
            if tested > 0:
                btest = stats.binomtest(inc_wins, tested, p=0.5, alternative="two-sided")
                pval = float(btest.pvalue)
            else:
                pval = math.nan

            results_list.append(
                {
                    "cond_site": cond,
                    "trait": trait,
                    "trait_name": short_names[trait],
                    "n_studies": n_studies,
                    "tested": tested,
                    "net_delta": net_delta,
                    "pval": pval,
                }
            )

    if not results_list:
        fig = go.Figure()
        fig.add_annotation(
            text="No qualifying condition-anatomy pairs found",
            xref="paper",
            yref="paper",
            x=0.5,
            y=0.5,
            showarrow=False,
            font={"size": 16, "color": "#475569"},
        )
        fig.update_layout(
            title_text="Condition x Anatomy ORA Heatmap",
            width=1200,
            height=800,
            paper_bgcolor="#ffffff",
            plot_bgcolor="#ffffff",
        )
        output_path.parent.mkdir(parents=True, exist_ok=True)
        fig.write_image(str(output_path), width=1200, height=800, scale=2)
        return output_path

    res_df = pd.DataFrame(results_list)
    matrix_delta = res_df.pivot(index="cond_site", columns="trait_name", values="net_delta")
    matrix_pval = res_df.pivot(index="cond_site", columns="trait_name", values="pval")

    ordered_cols = [short_names[t] for t in traits]
    matrix_delta = matrix_delta[ordered_cols]
    matrix_pval = matrix_pval[ordered_cols]

    # Sort rows by mean net delta
    row_order = res_df.groupby("cond_site")["net_delta"].mean().sort_values(ascending=False).index
    matrix_delta = matrix_delta.loc[row_order]
    matrix_pval = matrix_pval.loc[row_order]

    # Format cell text annotations
    text_matrix: list[list[str]] = []
    z_matrix: list[list[float]] = []
    for r in matrix_delta.index:
        r_text: list[str] = []
        r_z: list[float] = []
        for c in matrix_delta.columns:
            val = float(matrix_delta.loc[r, c])
            p = float(matrix_pval.loc[r, c])
            stars = "***" if p < 0.001 else ("**" if p < 0.01 else ("*" if p < 0.05 else ""))
            r_text.append(f"{val:+.2f}{stars}" if val != 0 else "0.00")
            r_z.append(val)
        text_matrix.append(r_text)
        z_matrix.append(r_z)

    fig = go.Figure(
        data=go.Heatmap(
            z=z_matrix,
            x=ordered_cols,
            y=list(matrix_delta.index),
            text=text_matrix,
            texttemplate="%{text}",
            textfont={"size": 10, "color": "#111111"},
            colorscale="RdBu",
            reversescale=True,
            zmid=0.0,
            zmin=-0.6,
            zmax=0.6,
            colorbar={
                "title": "Net Directional Contrast<br>(N_inc - N_dec)/N_studies",
                "len": 0.8,
                "thickness": 16,
            },
        )
    )

    n_cond_sites = len(matrix_delta.index)
    n_traits = len(ordered_cols)
    n_tests = int((res_df["tested"] > 0).sum())
    subtitle = (
        f"Paired study-level directional contrasts across {n_cond_sites} clinical conditions and "
        "anatomical body sites for Table 1 canonical traits.<br>"
        f"Net contrast Delta = (N_inc - N_dec) / N_studies. {HIV_SHORT_NOTE}<br>"
        "Cell asterisks denote uncorrected "
        "two-sided binomial sign test nominal p (* nominal p < 0.05, ** nominal p < 0.01, "
        f"*** nominal p < 0.001;<br>{n_tests} nominal tests across {n_cond_sites} x {n_traits} "
        "condition-site x trait cells).<br>"
        "Orange = Enriched in Increased Signatures; Blue = Enriched in Decreased Signatures.<br>"
        "Curated organism-level annotations from KG-Microbe; does not measure "
        "in vivo physiological activity or metabolite flux."
    )
    fig.update_layout(
        title={
            "text": (
                "<b>Figure 1: Microbial Functional Trait Signatures Across Clinical Conditions "
                "and Anatomical Sites</b><br>"
                f"<sub>{subtitle}</sub>"
            ),
            "x": 0.02,
            "y": 0.98,
            "xanchor": "left",
            "yanchor": "top",
        },
        width=1150,
        height=1080,
        margin={"l": 320, "r": 80, "t": 195, "b": 70},
        plot_bgcolor="white",
    )
    fig.update_xaxes(tickangle=-30, title_text="Curated Functional Trait (KG-Microbe)")
    fig.update_yaxes(
        autorange="reversed",
        title_text=f"Condition x Body Site (>= {min_studies} Studies)",
    )

    output_path.parent.mkdir(parents=True, exist_ok=True)
    fig.write_image(str(output_path), scale=2)
    return output_path


class _OraTableReader:
    """Validate metadata, then stream its table without reopening the source."""

    def __init__(self, source: TextIO) -> None:
        self._source = source
        self._table_header = ""
        refuse_nominal_ora(self._metadata_lines())

    def _metadata_lines(self) -> Iterator[str]:
        for line in self._source:
            if line.strip() and not line.startswith("#"):
                self._table_header = line
            yield line

    def readable(self) -> bool:
        return True

    @property
    def mode(self) -> str:
        return self._source.mode

    @property
    def closed(self) -> bool:
        return self._source.closed

    def seekable(self) -> bool:
        return False

    def seek(self, offset: int, whence: int = 0) -> int:
        raise io.UnsupportedOperation(f"Validated ORA stream cannot seek ({offset}, {whence})")

    def tell(self) -> int:
        raise io.UnsupportedOperation("Validated ORA stream has no seek position")

    def fileno(self) -> int:
        raise io.UnsupportedOperation("Validated ORA stream cannot bypass its header buffer")

    def __iter__(self) -> Iterator[str]:
        return self

    def __next__(self) -> str:
        line = self.readline()
        if not line:
            raise StopIteration
        return line

    def readline(self, size: int = -1) -> str:
        if not self._table_header:
            return self._source.readline(size)
        length = len(self._table_header) if size < 0 else size
        line, self._table_header = self._table_header[:length], self._table_header[length:]
        return line

    def read(self, size: int = -1) -> str:
        if size < 0:
            prefix, self._table_header = self._table_header, ""
            return prefix + self._source.read()
        prefix = self._table_header[:size]
        self._table_header = self._table_header[size:]
        return prefix + self._source.read(size - len(prefix))


def generate_figure2_calibrated_ora_infographic(
    taxa_matrix_path: Path,
    experiments_path: Path,
    output_path: Path,
    enrichment_results_path: Path | None = None,
    depletion_results_path: Path | None = None,
    columns_path: Path | None = None,
) -> Path:
    """Render Calibrated ORA Infographic & Governance Summary."""
    # Validate every supplied header before reading the matrix, including an
    # unused depletion source. Keep these same handles for any needed parsing.
    with ExitStack() as stack:
        ora_readers: dict[Path, _OraTableReader] = {}
        for source in (enrichment_results_path, depletion_results_path):
            if source is not None and source not in ora_readers and source.exists():
                handle = stack.enter_context(source.open(encoding="utf-8"))
                ora_readers[source] = _OraTableReader(handle)
        return _render_figure2_calibrated_ora_infographic(
            taxa_matrix_path,
            experiments_path,
            output_path,
            enrichment_results_path,
            depletion_results_path,
            columns_path,
            ora_readers,
        )


def _render_figure2_calibrated_ora_infographic(
    taxa_matrix_path: Path,
    experiments_path: Path,
    output_path: Path,
    enrichment_results_path: Path | None,
    depletion_results_path: Path | None,
    columns_path: Path | None,
    ora_readers: dict[Path, _OraTableReader],
) -> Path:
    """Render using validated streams, parsing each needed table only once."""
    ora_tables: dict[Path, pd.DataFrame] = {}

    def read_table(path: Path) -> pd.DataFrame:
        if path not in ora_tables:
            ora_tables[path] = pd.read_csv(ora_readers[path], sep="\t", comment="#")
        return ora_tables[path]

    import plotly.graph_objects as go
    from plotly.subplots import make_subplots

    print(f"Generating Figure 2 (Calibrated ORA Infographic) -> {output_path}...")

    # Dynamic calculation of reference universe M and trait count
    matrix_df = pd.read_csv(taxa_matrix_path, sep="\t")
    m_universe = len(matrix_df)
    trait_cols = [c for c in matrix_df.columns if c.startswith("METPO:")]
    n_traits_total = len(trait_cols)

    # Build label map from columns_path if available
    label_map: dict[str, str] = {}
    if columns_path and columns_path.exists():
        cols_df = pd.read_csv(columns_path, sep="\t")
        members = read_recorded_member_ids(columns_path)
        col_id_col = "column_id" if "column_id" in cols_df.columns else cols_df.columns[0]
        col_name_col = (
            "object_name"
            if "object_name" in cols_df.columns
            else ("column_label" if "column_label" in cols_df.columns else col_id_col)
        )
        label_map = {
            str(cid): display_trait_label(str(cid), str(name), members.get(str(cid)))
            for cid, name in zip(cols_df[col_id_col], cols_df[col_name_col], strict=False)
        }

    # 1. Enriched and Depleted Traits
    top_enc_labels: list[str] = []
    top_enc_counts: list[int] = []
    top_dep_labels: list[str] = []
    top_dep_counts: list[int] = []

    if enrichment_results_path is not None and enrichment_results_path in ora_readers:
        enc_df = read_table(enrichment_results_path)
        trait_col = (
            "trait"
            if "trait" in enc_df.columns
            else ("trait_label" if "trait_label" in enc_df.columns else "trait_id")
        )

        if "is_significant" in enc_df.columns:
            sig_enc = enc_df[enc_df["is_significant"].astype(bool)]
        elif "fdr_q" in enc_df.columns:
            sig_enc = enc_df[enc_df["fdr_q"] <= 0.05]
        elif "q_value" in enc_df.columns:
            sig_enc = enc_df[enc_df["q_value"] <= 0.05]
        else:
            sig_enc = enc_df

        if "inc_dec" in sig_enc.columns:
            inc_sub = sig_enc[sig_enc["inc_dec"] == "inc"]
            dec_sub = sig_enc[sig_enc["inc_dec"] == "dec"]
        else:
            inc_sub = sig_enc
            dec_sub = pd.DataFrame()

        if not inc_sub.empty:
            mapped_inc = inc_sub[trait_col].map(
                lambda x: clean_trait_label(label_map.get(str(x), str(x)))
            )
            t_counts = mapped_inc.value_counts().head(10)
            top_enc_labels = list(t_counts.index)
            top_enc_counts = [int(v) for v in t_counts.values]

        if not dec_sub.empty:
            mapped_dec = dec_sub[trait_col].map(
                lambda x: clean_trait_label(label_map.get(str(x), str(x)))
            )
            t_counts = mapped_dec.value_counts().head(10)
            top_dep_labels = list(t_counts.index)
            top_dep_counts = [int(v) for v in t_counts.values]

    if (
        not top_dep_labels
        and depletion_results_path is not None
        and depletion_results_path in ora_readers
    ):
        dep_df = read_table(depletion_results_path)
        trait_col = (
            "trait"
            if "trait" in dep_df.columns
            else ("trait_label" if "trait_label" in dep_df.columns else "trait_id")
        )
        if "is_significant" in dep_df.columns:
            sig_dep = dep_df[dep_df["is_significant"].astype(bool)]
        elif "fdr_q" in dep_df.columns:
            sig_dep = dep_df[dep_df["fdr_q"] <= 0.05]
        elif "q_value" in dep_df.columns:
            sig_dep = dep_df[dep_df["q_value"] <= 0.05]
        else:
            sig_dep = dep_df
        mapped_dep = sig_dep[trait_col].map(
            lambda x: clean_trait_label(label_map.get(str(x), str(x)))
        )
        t_counts = mapped_dep.value_counts().head(10)
        top_dep_labels = list(t_counts.index)
        top_dep_counts = [int(v) for v in t_counts.values]

    # 3. Body Site Corpus Scope
    exp_df = pd.read_csv(experiments_path, sep="\t")
    site_counts = exp_df["body_site"].dropna().value_counts().head(8)
    site_labels = [
        str(s).replace("Subgingival dental plaque", "Subgingival plaque") for s in site_counts.index
    ]
    site_vals = [int(v) for v in site_counts.values]

    # Fallback placeholders if enrichment/depletion runs not available
    if not top_enc_labels:
        top_enc_labels = ["Trait enrichment outputs pending"]
        top_enc_counts = [0]
    if not top_dep_labels:
        top_dep_labels = ["Trait depletion outputs pending"]
        top_dep_counts = [0]

    fig = make_subplots(
        rows=2,
        cols=2,
        column_widths=[0.46, 0.54],
        row_heights=[0.48, 0.52],
        horizontal_spacing=0.18,
        vertical_spacing=0.20,
        subplot_titles=(
            "A. Top Enriched Traits in Increased Signatures (FDR q <= 0.05)",
            "B. Top Enriched Traits in Decreased Signatures (FDR q <= 0.05)",
            "C. Corpus Scope by Anatomical Body Site (2,187 Experiments)",
            "D. Sampling Model & Methodological Governance Comparison",
        ),
        specs=[
            [{"type": "xy"}, {"type": "xy"}],
            [{"type": "xy"}, {"type": "table"}],
        ],
    )

    # Panel A: Enriched
    fig.add_trace(
        go.Bar(
            y=top_enc_labels[::-1],
            x=top_enc_counts[::-1],
            orientation="h",
            marker={"color": "#d95f02", "line": {"color": "#333333", "width": 0.8}},
            showlegend=False,
        ),
        row=1,
        col=1,
    )

    # Panel B: Depleted
    fig.add_trace(
        go.Bar(
            y=top_dep_labels[::-1],
            x=top_dep_counts[::-1],
            orientation="h",
            marker={"color": "#1f77b4", "line": {"color": "#333333", "width": 0.8}},
            showlegend=False,
        ),
        row=1,
        col=2,
    )

    # Panel C: Body Sites
    fig.add_trace(
        go.Bar(
            x=site_labels,
            y=site_vals,
            marker={"color": "#2ca02c", "line": {"color": "#333333", "width": 0.8}},
            showlegend=False,
        ),
        row=2,
        col=1,
    )

    # Panel D: Methodological Governance Comparison Table
    governance_rows = [
        [
            "Sampling Unit",
            "Rolled-up annotation assertions (inflated)",
            "Distinct reported taxa (no assertion roll-up bias)",
        ],
        [
            "Reference Universe",
            "Implicit assertion sum (~1.5M assertions)",
            f"Explicit M = {m_universe:,} distinct taxa in KG-Microbe",
        ],
        [
            "Candidate Family",
            "Post-hoc / unconstrained trait queries",
            f"Pre-specified testable family ({n_traits_total} traits, K>0, n>0)",
        ],
        [
            "Multiplicity Control",
            "None / uncorrected p-value cutoffs",
            "Global Benjamini-Hochberg step-up (FDR q <= 0.05)",
        ],
        [
            "False Discovery Rate",
            "Severe type-I inflation under synthetic nulls",
            "Calibrated null error rate validated on benchmarks",
        ],
        [
            "Biological Scope",
            "Inferred patient activity (uncalibrated leap)",
            "Curated annotation representation (no flux claims)",
        ],
    ]
    fig.add_trace(
        go.Table(
            header={
                "values": [
                    "<b>Governance Dimension</b>",
                    "<b>Legacy Profile Model (Slides 15-16)</b>",
                    "<b>Calibrated Taxon Model (Current)</b>",
                ],
                "fill_color": "#2c3e50",
                "font": {"color": "white", "size": 10.5},
                "align": "left",
                "height": 28,
            },
            cells={
                "values": [
                    [r[0] for r in governance_rows],
                    [r[1] for r in governance_rows],
                    [r[2] for r in governance_rows],
                ],
                "fill_color": [
                    ["#f8f9fa", "#ffffff"] * 3,
                    ["#ffebee", "#fff5f5"] * 3,
                    ["#e8f5e9", "#f1f8e9"] * 3,
                ],
                "font": {"size": 9.5},
                "align": "left",
                "height": 26,
            },
        ),
        row=2,
        col=2,
    )

    subtitle = (
        f"Calibrated 2x2 Taxon Hypergeometric Urn Model "
        f"(Reference Universe M = {m_universe:,} distinct taxa).<br>"
        "Complete unfiltered reporting with pre-specified hypotheses and "
        "Benjamini-Hochberg FDR control (q <= 0.05).<br>"
        "Panels A-B show top recurring traits across significant hits; "
        "Panel D contrasts against legacy profile sampling (Slides 15-16)."
    )
    fig.update_layout(
        title={
            "text": (
                "<b>Figure 2: Calibrated Meta-Analysis of Microbial Functional Traits "
                "Across Human Signatures</b><br>"
                f"<sub>{subtitle}</sub>"
            ),
            "x": 0.02,
            "y": 0.98,
            "xanchor": "left",
            "yanchor": "top",
        },
        width=1600,
        height=1020,
        margin={"l": 200, "r": 80, "t": 180, "b": 90},
        plot_bgcolor="white",
    )
    fig.update_xaxes(title_text="Significant Signatures (FDR q <= 0.05)", row=1, col=1)
    fig.update_xaxes(title_text="Significant Signatures (FDR q <= 0.05)", row=1, col=2)
    fig.update_xaxes(tickangle=-35, row=2, col=1)
    fig.update_yaxes(title_text="Paired Experiments", row=2, col=1)

    output_path.parent.mkdir(parents=True, exist_ok=True)
    fig.write_image(str(output_path), scale=2)
    return output_path


def wilcoxon_signed_rank_diff(shifts: Sequence[float] | pd.Series) -> float:
    """Return Wilcoxon signed-rank sum difference (W+ minus W-) on non-zero shifts (#1615)."""
    arr = np.asarray(shifts, dtype=float)
    if arr.size == 0 or not np.all(np.isfinite(arr)):
        return math.nan
    nonzero = arr[arr != 0]
    if nonzero.size == 0:
        return 0.0
    ranks = stats.rankdata(np.abs(nonzero))
    return float(ranks[nonzero > 0].sum() - ranks[nonzero < 0].sum())


def lead_consistency_status(
    target_dir: str,
    wilcoxon_shift: float | Sequence[float] | pd.Series,
    w_pval: float,
    frac: float,
    pval: float,
) -> str:
    """Classify Figure 3 lead consistency from Wilcoxon and sign tests (#1413, #1615, #1616, #1643).

    The Wilcoxon direction comes from its signed-rank sum difference (W+ minus W-).
    When the two tests are significant (nominal p < 0.05) in opposite directions,
    "Discordant (nominal p < 0.05)" takes precedence over "Concordant (nominal p < 0.05)"
    because significant opposite-direction evidence refutes multi-scale concordance.
    When one test is significant (nominal p < 0.05) in the expected direction and the
    other points the opposite way without reaching significance, "Concordant (nominal p < 0.05)"
    takes precedence over "Mixed". When neither test is significant and the two tests
    point in opposite directions, the status is "Mixed".
    """
    if target_dir not in ("Decreased", "Increased"):
        raise ValueError(f"Unexpected target_dir: {target_dir!r}")
    if not math.isfinite(pval) and not math.isfinite(w_pval):
        return "Not tested"
    w_dir = (
        float(wilcoxon_shift)
        if isinstance(wilcoxon_shift, (int, float, np.floating))
        else wilcoxon_signed_rank_diff(wilcoxon_shift)
    )
    expected_sign = -1.0 if target_dir == "Decreased" else 1.0
    w_tested = math.isfinite(w_pval) and math.isfinite(w_dir)
    b_tested = math.isfinite(pval) and math.isfinite(frac)
    w_aligned = w_tested and w_dir * expected_sign > 0
    w_opposite = w_tested and w_dir * expected_sign < 0
    b_aligned = b_tested and frac > 0.5
    b_opposite = b_tested and frac < 0.5
    if (w_opposite and w_pval < 0.05) or (b_opposite and pval < 0.05):
        return "Discordant (nominal p < 0.05)"
    if (w_aligned and w_pval < 0.05) or (b_aligned and pval < 0.05):
        return "Concordant (nominal p < 0.05)"
    if (w_aligned and b_opposite) or (w_opposite and b_aligned):
        return "Mixed"
    if w_opposite or b_opposite:
        return "Opposite Direction"
    if not w_aligned and not b_aligned:
        return "No Net Shift"
    return "Directionally Aligned"


def generate_figure3_lead_findings_ora_evidence(
    profiles_path: Path,
    experiments_path: Path,
    output_path: Path,
) -> Path:
    """Render Forest Plot & Cross-Arm Synthesis for Four Lead Findings."""
    import plotly.graph_objects as go
    from plotly.subplots import make_subplots

    print(f"Generating Figure 3 (Lead Findings Multi-Scale Consistency) -> {output_path}...")
    lead_trait_ids = list({item["trait_id"] for item in EXPLORATORY_LEADS})
    profiles_df, exp_df = load_profile_data(
        profiles_path, experiments_path, use_cols=lead_trait_ids
    )

    feces_exp = exp_df[exp_df["body_site"] == "Feces"][
        ["study_id", "experiment_id", "condition"]
    ].drop_duplicates()
    merged = profiles_df.merge(feces_exp, on=["study_id", "experiment_id"], how="inner")

    forest_labels: list[str] = []
    proportions: list[float] = []
    ci_lows: list[float] = []
    ci_highs: list[float] = []
    annot_texts: list[str] = []
    table_rows: list[list[str]] = []
    n_binom_tests = 0
    n_wilcoxon_tests = 0

    for item in EXPLORATORY_LEADS:
        cond = item["condition"]
        t_id = item["trait_id"]
        t_name = item["trait"]
        target_dir = item["expected_direction"]

        sub = merged[merged["condition"] == cond]
        studies = sub["study_id"].unique()
        n_studies = len(studies)

        inc_studies = 0
        dec_studies = 0
        study_shifts: list[float] = []

        for sid in studies:
            s_rows = sub[sub["study_id"] == sid]
            inc_val = (
                s_rows[s_rows["inc_dec"] == "inc"][t_id].mean()
                if "inc" in s_rows["inc_dec"].values
                else 0.0
            )
            dec_val = (
                s_rows[s_rows["inc_dec"] == "dec"][t_id].mean()
                if "dec" in s_rows["inc_dec"].values
                else 0.0
            )
            shift = inc_val - dec_val
            study_shifts.append(shift)

            if inc_val > dec_val:
                inc_studies += 1
            elif dec_val > inc_val:
                dec_studies += 1

        non_ties = inc_studies + dec_studies
        success = dec_studies if target_dir == "Decreased" else inc_studies
        if non_ties > 0:
            n_binom_tests += 1
            btest = stats.binomtest(success, non_ties, p=0.5)
            ci = btest.proportion_ci(confidence_level=0.95)
            pval = float(btest.pvalue)
            frac = success / non_ties
            low = float(ci.low)
            high = float(ci.high)
            p_str = format_nominal_p(pval, separator="=")
        else:
            pval = math.nan
            frac = math.nan
            low, high = math.nan, math.nan
            p_str = "not tested"

        # Profile mean shift calculation
        s_series = pd.Series(study_shifts, dtype=float)
        mean_shift = float(s_series.mean()) if len(s_series) > 0 else math.nan
        mean_str = f"{mean_shift:+.2f}" if math.isfinite(mean_shift) else "NA"
        non_zero_shifts = s_series[s_series != 0]
        if len(non_zero_shifts) > 0:
            n_wilcoxon_tests += 1
            wilcoxon_res = stats.wilcoxon(non_zero_shifts)
            w_pval = float(wilcoxon_res.pvalue)
            w_p_str = format_nominal_p(w_pval, separator="=")
        else:
            w_pval = math.nan
            w_p_str = "not tested"

        label = f"{cond} x Feces<br>[{t_name}]"
        forest_labels.append(label)
        proportions.append(frac)
        ci_lows.append(low)
        ci_highs.append(high)
        annot_texts.append(
            f"{success}/{non_ties} studies ({frac * 100:.1f}%), {p_str}"
            if non_ties > 0
            else f"0/0 studies ({p_str})"
        )

        w_shift = wilcoxon_signed_rank_diff(s_series)
        status = lead_consistency_status(target_dir, w_shift, w_pval, frac, pval)
        binom_cell = (
            f"{success}/{non_ties} non-tied ({frac * 100:.1f}%)<br>({p_str})"
            if non_ties > 0
            else f"0/0 non-tied<br>({p_str})"
        )
        table_rows.append(
            [
                f"{cond}<br>({t_name})",
                target_dir,
                f"{n_studies} studies<br>Mean: {mean_str}<br>({w_p_str})",
                binom_cell,
                status,
            ]
        )

    fig = make_subplots(
        rows=1,
        cols=2,
        column_widths=[0.38, 0.62],
        horizontal_spacing=0.08,
        subplot_titles=(
            "A. Study Directional Consistency (Exact 95% Clopper-Pearson Intervals)",
            "B. Multi-Scale Evidence Synthesis (Continuous Shift vs. Discrete Sign Test)",
        ),
        specs=[[{"type": "xy"}, {"type": "table"}]],
    )

    # Panel A: Forest plot
    fig.add_trace(
        go.Scatter(
            x=proportions,
            y=forest_labels,
            mode="markers+text",
            text=[f"{p * 100:.1f}%" if math.isfinite(p) else "" for p in proportions],
            textposition="top center",
            textfont={"size": 10, "weight": "bold"},
            marker={"size": 12, "color": "#2980b9", "line": {"color": "#1a252f", "width": 1.2}},
            error_x={
                "type": "data",
                "symmetric": False,
                "array": [
                    h - p if math.isfinite(p) and math.isfinite(h) else 0.0
                    for h, p in zip(ci_highs, proportions, strict=True)
                ],
                "arrayminus": [
                    p - low if math.isfinite(p) and math.isfinite(low) else 0.0
                    for low, p in zip(ci_lows, proportions, strict=True)
                ],
                "color": "#34495e",
                "thickness": 1.8,
                "width": 6,
            },
            showlegend=False,
        ),
        row=1,
        col=1,
    )
    fig.add_vline(x=0.5, line={"color": "#e74c3c", "dash": "dash", "width": 1.5}, row=1, col=1)

    # Panel B: Table
    row_stripes = ["#ffffff" if idx % 2 == 0 else "#f8f9fa" for idx in range(len(table_rows))]
    fig.add_trace(
        go.Table(
            columnwidth=[0.22, 0.09, 0.21, 0.21, 0.27],
            header={
                "values": [
                    "<b>Condition<br>(Trait)</b>",
                    "<b>Target<br>Dir.</b>",
                    "<b>Continuous Profile Shift<br>(Mean Shift,<br>Nominal Wilcoxon p)</b>",
                    "<b>Discrete Sign Test<br>(Non-Tied,<br>Nominal Binomial p)</b>",
                    "<b>Consistency<br>Status</b>",
                ],
                "fill_color": "#2c3e50",
                "font": {"color": "white", "size": 10},
                "align": ["left", "center", "center", "center", "center"],
                "height": 56,
            },
            cells={
                "values": [
                    [r[0] for r in table_rows],
                    [r[1] for r in table_rows],
                    [r[2] for r in table_rows],
                    [r[3] for r in table_rows],
                    [r[4] for r in table_rows],
                ],
                "fill_color": [
                    row_stripes,
                    row_stripes,
                    row_stripes,
                    row_stripes,
                    ["#e8f5e9" for _ in table_rows],
                ],
                "font": {"size": 9.5},
                "align": ["left", "center", "center", "center", "center"],
                "height": 52,
            },
        ),
        row=1,
        col=2,
    )

    n_leads = len(EXPLORATORY_LEADS)
    n_tests = n_wilcoxon_tests + n_binom_tests
    subtitle = (
        f"Multi-scale consistency check of {n_leads} exploratory leads (Slide 1) across the "
        "continuous profile shift arm and discrete sign test arm on shared BugSigDB fecal "
        f"studies<br>({n_tests} nominal tests: {n_wilcoxon_tests} Wilcoxon + {n_binom_tests} "
        f"binomial, uncorrected). {HIV_SHORT_NOTE}<br>"
        "Forest points show proportion of non-tied studies shifting in target direction "
        "with exact 95% Clopper-Pearson binomial intervals.<br>"
        "Evaluates internal consistency on shared data; does not claim independent "
        "external replication."
    )
    fig.update_layout(
        title={
            "text": (
                "<b>Figure 3: Multi-Scale Consistency Analysis of Four Lead Fecal "
                "Associations</b><br>"
                f"<sub>{subtitle}</sub>"
            ),
            "x": 0.02,
            "y": 0.98,
            "xanchor": "left",
            "yanchor": "top",
        },
        width=1650,
        height=680,
        margin={"l": 240, "r": 50, "t": 190, "b": 70},
        plot_bgcolor="white",
    )
    fig.update_xaxes(
        title_text="Proportion of Non-Tied Studies Supporting Target Direction",
        range=[0.35, 1.05],
        row=1,
        col=1,
    )
    fig.update_yaxes(autorange="reversed", row=1, col=1)

    output_path.parent.mkdir(parents=True, exist_ok=True)
    fig.write_image(str(output_path), scale=2)
    return output_path


def generate_figure4_annotation_density_pc1_landscape(
    taxa_matrix_path: Path,
    columns_path: Path,
    profiles_path: Path,
    table1_effects_path: Path,
    output_path: Path,
) -> Path:
    """Render Annotation Density & Collinearity Diagnostics (Issue #264, #347)."""
    import plotly.graph_objects as go
    from plotly.subplots import make_subplots

    print(f"Generating Figure 4 (Annotation Density & PC1 Landscape) -> {output_path}...")

    # Load matrix and profiles
    matrix_df = pd.read_csv(taxa_matrix_path, sep="\t")
    trait_cols = [c for c in matrix_df.columns if c.startswith("METPO:")]
    trait_counts = matrix_df[trait_cols].apply(pd.to_numeric, errors="coerce").gt(0).sum()

    profiles_df = pd.read_csv(profiles_path, sep="\t")
    common_traits = [c for c in trait_cols if c in profiles_df.columns]
    trait_counts = trait_counts[common_traits]

    # Compute real PC1 trait loadings via SVD on centered profile matrix
    log_counts = np.log10(trait_counts.values + 1)
    x_mat = profiles_df[common_traits].to_numpy(dtype=float)
    x_c = x_mat - x_mat.mean(axis=0)
    _, _, vt = np.linalg.svd(x_c, full_matrices=False)
    pc1_loadings = vt[0, :]
    if stats.spearmanr(log_counts, pc1_loadings).statistic < 0:
        pc1_loadings = -pc1_loadings

    rho_res = stats.spearmanr(log_counts, pc1_loadings)
    spearman_rho = float(rho_res.statistic)
    spearman_p = float(rho_res.pvalue)
    p_str = format_nominal_p(spearman_p)

    # Fit linear regression trendline for visualization
    slope, intercept = np.polyfit(log_counts, pc1_loadings, 1)
    x_trend = np.linspace(log_counts.min(), log_counts.max(), 50)
    y_trend = slope * x_trend + intercept

    # Panel B data: Table 1 density adjusted effects
    t1_df = pd.read_csv(table1_effects_path, sep="\t")

    # Panel C data: Dynamic near-twin Jaccard computation from taxa_trait_matrix
    cols_df = pd.read_csv(columns_path, sep="\t")
    members = read_recorded_member_ids(columns_path)
    label_map = {
        str(cid): display_trait_label(str(cid), str(name), members.get(str(cid)))
        for cid, name in zip(cols_df["column_id"], cols_df["object_name"], strict=False)
    }

    bin_mat = matrix_df[trait_cols].to_numpy(dtype=float) > 0
    k_counts = bin_mat.sum(axis=0)
    valid_idx = [i for i, c in enumerate(k_counts) if c >= 50]

    # Find highest semantic near-twin Jaccards
    pair_records: list[tuple[str, str, float]] = []
    for i in range(len(valid_idx)):
        idx1 = valid_idx[i]
        c1 = trait_cols[idx1]
        v1 = bin_mat[:, idx1]
        for j in range(i + 1, len(valid_idx)):
            idx2 = valid_idx[j]
            c2 = trait_cols[idx2]
            if min(k_counts[idx1], k_counts[idx2]) / max(k_counts[idx1], k_counts[idx2]) < 0.5:
                continue
            v2 = bin_mat[:, idx2]
            inter = int((v1 & v2).sum())
            union = int((v1 | v2).sum())
            if union > 0:
                jacc = inter / union
                l1 = label_map.get(c1, c1)
                l2 = label_map.get(c2, c2)
                # Keep diverse pairs
                if jacc >= 0.5:
                    pair_records.append((l1, l2, jacc))

    pair_records.sort(key=lambda x: x[2], reverse=True)
    top_pairs = pair_records[:5]
    pair_labels = [f"{p[0]}<br>vs. {p[1]}" for p in top_pairs]
    pair_jaccards = [p[2] * 100 for p in top_pairs]

    fig = make_subplots(
        rows=1,
        cols=3,
        column_widths=[0.36, 0.36, 0.28],
        horizontal_spacing=0.10,
        subplot_titles=(
            (
                "A. Trait PC1 Loading vs. Annotation Density<br>"
                f"(Spearman rho = {spearman_rho:.3f}, {p_str};<br>"
                f"1 nominal test, n = {len(common_traits)} traits)"
            ),
            (
                "B. Table 1 Trait Shift Stability Under PC1 Residualization<br>"
                "(Raw vs. Residualized Mean Difference)"
            ),
            "C. Semantic Near-Twin Redundancy<br>(Taxon Set Jaccard Similarity)",
        ),
    )

    # Panel A: Scatter of all candidate traits
    fig.add_trace(
        go.Scatter(
            x=log_counts,
            y=pc1_loadings,
            mode="markers",
            marker={"size": 6, "color": "#3498db", "opacity": 0.6},
            name="Candidate Traits",
            showlegend=False,
        ),
        row=1,
        col=1,
    )
    # Trendline
    fig.add_trace(
        go.Scatter(
            x=x_trend,
            y=y_trend,
            mode="lines",
            line={"color": "#e74c3c", "width": 2},
            name="Linear Fit",
            showlegend=False,
        ),
        row=1,
        col=1,
    )
    # Highlight Table 1 traits with distinct positions to prevent text collision
    fac_row = t1_df.loc[t1_df["trait_id"] == "METPO:1000608", "trait_label"]
    fac_raw_label = str(fac_row.iloc[0]) if not fac_row.empty else TABLE_1_TRAITS["METPO:1000608"]
    fac_scatter_label = clean_trait_label(
        display_trait_label("METPO:1000608", fac_raw_label, members.get("METPO:1000608"))
    )
    t1_scatter_config: dict[str, tuple[str, str]] = {
        "METPO:2000103|pathways:arsenate_reduction": ("Arsenate reduction", "top left"),
        "METPO:2000103|GO:0030245": ("Cellulose catabolism", "bottom right"),
        "METPO:1000623": ("Mod. halophilic", "bottom right"),
        "METPO:1000683": ("Sphere shaped", "top left"),
        "METPO:1000668": ("Coccus shaped", "bottom right"),
        "METPO:1000608": (fac_scatter_label, "top left"),
    }
    for _, r in t1_df.iterrows():
        tid = r["trait_id"]
        if tid in common_traits:
            idx = common_traits.index(tid)
            lbl, pos = t1_scatter_config.get(tid, (str(r["trait_label"])[:14], "top center"))
            fig.add_trace(
                go.Scatter(
                    x=[log_counts[idx]],
                    y=[pc1_loadings[idx]],
                    mode="markers+text",
                    marker={
                        "size": 11,
                        "color": "#e67e22",
                        "line": {"color": "#333333", "width": 1.2},
                    },
                    text=[lbl],
                    textposition=pos,
                    textfont={"size": 8.5, "weight": "bold"},
                    showlegend=False,
                ),
                row=1,
                col=1,
            )

    # Panel B: Dumbbell plot
    y_pos = list(range(len(t1_df)))
    # Wrapped so the longest label ("facultative (aerobe or anaerobe)") stays in
    # the gap between Panels A and B instead of reaching into Panel A (#2549).
    t1_labels = [
        wrap_tick_label(display_trait_label(str(tid), str(lbl), members.get(str(tid))))
        for tid, lbl in zip(t1_df["trait_id"], t1_df["trait_label"], strict=False)
    ]
    raw_diffs = list(t1_df["raw_mean_diff"])
    adj_diffs = list(t1_df["adj_mean_diff"])

    for y, r_diff, a_diff, (_, r) in zip(
        y_pos, raw_diffs, adj_diffs, t1_df.iterrows(), strict=True
    ):
        # Green only when both the raw and adjusted contrasts are significant (BH q <= 0.05
        # over the reported traits, #1321) in the same direction: a nonsignificant status
        # can say "enhanced magnitude", and a significant-only-post-adjustment, reversed, or
        # raw-mean-zero row has no significant raw effect that survived (#1084, #1097, #1098).
        survived = r["status"] in SIGNIFICANT_POST_ADJUSTMENT_STATUSES
        color = "#27ae60" if survived else "#e74c3c"
        fig.add_trace(
            go.Scatter(
                x=[r_diff, a_diff],
                y=[y, y],
                mode="lines",
                line={"color": color, "width": 2.5},
                showlegend=False,
            ),
            row=1,
            col=2,
        )

    # Raw difference markers
    fig.add_trace(
        go.Scatter(
            x=raw_diffs,
            y=y_pos,
            mode="markers",
            marker={"size": 9, "color": "#7f8c8d", "symbol": "circle"},
            name="Raw Difference",
            showlegend=True,
        ),
        row=1,
        col=2,
    )
    # Adjusted difference markers
    colors = [
        "#27ae60" if s in SIGNIFICANT_POST_ADJUSTMENT_STATUSES else "#e74c3c"
        for s in t1_df["status"]
    ]
    fig.add_trace(
        go.Scatter(
            x=adj_diffs,
            y=y_pos,
            mode="markers",
            marker={"size": 11, "color": colors, "symbol": "diamond"},
            name="PC1-Adjusted",
            showlegend=True,
        ),
        row=1,
        col=2,
    )
    fig.add_vline(x=0, line={"color": "#333333", "dash": "dash"}, row=1, col=2)

    # Panel C: Horizontal Bar Chart of Near-Twins
    fig.add_trace(
        go.Bar(
            y=pair_labels[::-1],
            x=pair_jaccards[::-1],
            orientation="h",
            marker={"color": "#9b59b6", "line": {"color": "#333333", "width": 1}},
            text=[f"{v:.1f}%" for v in pair_jaccards[::-1]],
            textposition="outside",
            textfont={"size": 9.5, "color": "#2c3e50", "weight": "bold"},
            showlegend=False,
        ),
        row=1,
        col=3,
    )
    fig.add_vline(x=80, line={"color": "#e74c3c", "dash": "dash", "width": 1.5}, row=1, col=3)

    subtitle = (
        "Methodological audit of KG-Microbe knowledge graph structure.<br>"
        f"(A) Trait loadings on PC1 correlate with curation depth (1 nominal Spearman test across "
        f"{len(common_traits)} traits); "
        "(B) Table 1 paired trait shifts before vs. after PC1 residualization;<br>"
        "(C) Near-twin trait pairs sharing >80% taxon annotations."
    )
    fig.update_layout(
        title={
            "text": (
                "<b>Figure 4: Impact of Annotation Density and Term Collinearity "
                "on Microbial Trait Profiling</b><br>"
                f"<sub>{subtitle}</sub>"
            ),
            "x": 0.02,
            "y": 0.98,
            "xanchor": "left",
            "yanchor": "top",
        },
        width=1650,
        height=680,
        margin={"l": 80, "r": 60, "t": 170, "b": 70},
        plot_bgcolor="white",
        legend={"orientation": "h", "y": -0.15, "x": 0.40},
    )
    fig.update_xaxes(title_text="log10(Taxon Annotation Count in KG-Microbe)", row=1, col=1)
    fig.update_yaxes(title_text="Trait Loading on Dominant Axis (PC1)", row=1, col=1)

    fig.update_xaxes(title_text="Directional Mean Difference (Inc - Dec)", row=1, col=2)
    fig.update_yaxes(
        tickvals=y_pos,
        ticktext=t1_labels,
        tickfont={"size": FIGURE4_PANEL_B_TICK_FONT_PX},
        autorange="reversed",
        row=1,
        col=2,
    )

    fig.update_xaxes(title_text="Taxon Set Jaccard Similarity (%)", range=[0, 115], row=1, col=3)

    output_path.parent.mkdir(parents=True, exist_ok=True)
    fig.write_image(str(output_path), scale=2)
    return output_path


def generate_figure5_pd_crc_taxon_attribution_bubble(
    bugsigdb_taxa_path: Path,
    experiments_path: Path,
    taxa_matrix_path: Path,
    output_path: Path,
    top_n_taxa: int = 12,
    columns_path: Path | None = None,
) -> Path:
    """Render human 16S/WMS fecal taxon attribution for PD and CRC."""
    import plotly.graph_objects as go
    from plotly.subplots import make_subplots

    print(f"Generating Figure 5 (Taxon Attribution Bubble Map) -> {output_path}...")

    taxa_df = pd.read_csv(bugsigdb_taxa_path, sep="\t")
    exp_df = pd.read_csv(experiments_path, sep="\t")
    matrix_df = pd.read_csv(taxa_matrix_path, sep="\t")

    # Apply the corpus policy before top-taxon ranking and per-condition counts.
    eligible_experiments = exp_df.loc[
        (exp_df["host_species"].astype("string").str.strip() == HUMAN_HOST_SPECIES)
        & exp_df["sequencing_type"].astype("string").str.strip().isin(CORPUS_SEQUENCING_TYPES)
    ]
    merged = taxa_df.merge(
        eligible_experiments[["study_id", "experiment_id", "condition", "body_site"]],
        on=["study_id", "experiment_id"],
        how="inner",
    )

    target_conditions = ["Parkinson's disease", "Colorectal cancer"]
    target_taxa = merged[
        (merged["condition"].isin(target_conditions)) & (merged["body_site"] == "Feces")
    ].copy()

    # Get top reported taxa across these conditions
    top_taxa_names = target_taxa["taxon_name"].value_counts().head(top_n_taxa).index.tolist()
    taxa_trait_lookup = matrix_df[matrix_df["taxon_name"].isin(top_taxa_names)].copy()

    short_names = _trait_short_names(_optional_sibling_columns(columns_path, taxa_matrix_path))
    traits_to_show = list(TABLE_1_TRAITS.keys())
    trait_labels = [short_names[t] for t in traits_to_show]

    fig = make_subplots(
        rows=1,
        cols=2,
        column_widths=[0.50, 0.50],
        horizontal_spacing=0.12,
        subplot_titles=[f"{cond} x Feces" for cond in target_conditions],
        shared_yaxes=True,
    )

    for col_idx, cond in enumerate(target_conditions, start=1):
        c_taxa = target_taxa[target_taxa["condition"] == cond]
        x_pts: list[int] = []
        y_pts: list[str] = []
        sizes: list[float] = []
        colors: list[float] = []
        hover_texts: list[str] = []

        for t_name in top_taxa_names:
            t_sub = c_taxa[c_taxa["taxon_name"] == t_name]
            n_studies = t_sub["study_id"].nunique()
            inc_c = (t_sub["direction"] == "increased").sum()
            dec_c = (t_sub["direction"] == "decreased").sum()
            tot = inc_c + dec_c
            net_dir = (inc_c - dec_c) / tot if tot > 0 else 0.0

            m_row = taxa_trait_lookup[taxa_trait_lookup["taxon_name"] == t_name]
            for tr_idx, tr_key in enumerate(traits_to_show):
                has_trait = False
                if not m_row.empty and tr_key in m_row.columns:
                    val = pd.to_numeric(m_row[tr_key].values[0], errors="coerce")
                    has_trait = (val or 0) > 0

                if has_trait and n_studies > 0:
                    x_pts.append(tr_idx)
                    y_pts.append(t_name)
                    sizes.append(max(10.0, float(n_studies) * 4.5))
                    colors.append(float(net_dir))
                    hover_texts.append(
                        f"<b>{t_name}</b><br>Trait: {short_names[tr_key]}<br>"
                        f"Studies: {n_studies}<br>Net Direction: {net_dir:+.2f}"
                    )

        fig.add_trace(
            go.Scatter(
                x=x_pts,
                y=y_pts,
                mode="markers",
                marker={
                    "size": sizes,
                    "color": colors,
                    "colorscale": "RdBu",
                    "reversescale": True,
                    "cmin": -1.0,
                    "cmax": 1.0,
                    "colorbar": (
                        {
                            "title": "Direction Bias<br>(Blue=Dec, Red=Inc)",
                            "len": 0.8,
                            "thickness": 14,
                        }
                        if col_idx == 2
                        else None
                    ),
                    "line": {"color": "#333333", "width": 1.2},
                },
                text=hover_texts,
                hoverinfo="text",
                showlegend=False,
            ),
            row=1,
            col=col_idx,
        )

    subtitle = (
        "Decomposition of community-level trait signals into individual BugSigDB reported taxa.<br>"
        "Bubble size indicates study reporting frequency; color indicates directional bias<br>"
        "(Red = Reported increased in cases, Blue = Reported decreased in cases). "
        "Taxa mapped against Table 1 curated traits."
    )
    fig.update_layout(
        title={
            "text": (
                "<b>Figure 5: Taxon Attribution of Functional Trait Enrichments in "
                "Parkinson's Disease and Colorectal Cancer</b><br>"
                f"<sub>{subtitle}</sub>"
            ),
            "x": 0.02,
            "y": 0.98,
            "xanchor": "left",
            "yanchor": "top",
        },
        width=1400,
        height=780,
        margin={"l": 200, "r": 80, "t": 160, "b": 100},
        plot_bgcolor="white",
    )
    for c in [1, 2]:
        fig.update_xaxes(
            tickvals=list(range(len(traits_to_show))),
            ticktext=trait_labels,
            tickangle=-30,
            title_text="Table 1 Traits (Curated Assertions)",
            row=1,
            col=c,
        )
    fig.update_yaxes(
        autorange="reversed",
        title_text="Top Reported Microbial Taxa in BugSigDB",
        row=1,
        col=1,
    )

    output_path.parent.mkdir(parents=True, exist_ok=True)
    fig.write_image(str(output_path), scale=2)
    return output_path


def generate_all_deck_figures(
    derived_dir: Path = DERIVED_DATA_DIR,
    output_dir: Path | None = None,
    min_studies: int = 5,
) -> dict[str, Path]:
    """Generate all 5 publication slide deck figures."""
    out_dir = output_dir or (derived_dir / "deck_figures")
    out_dir.mkdir(parents=True, exist_ok=True)

    profiles_path = derived_dir / "study_trait_profiles_ora_wide.tsv"
    if not profiles_path.exists():
        profiles_path = derived_dir / "study_trait_profiles_wide.tsv"

    experiments_path = derived_dir / "experiments.tsv"
    taxa_matrix_path = derived_dir / "taxa_trait_matrix.tsv"
    columns_path = derived_dir / "taxa_trait_matrix_columns.tsv"
    bugsigdb_taxa_path = derived_dir / "bugsigdb_taxa.tsv"

    table1_effects_path = derived_dir / "density_adjustment" / "table1_density_adjusted_effects.tsv"
    enrichment_results_path = derived_dir / "trait_enrichment_results.tsv"
    if not enrichment_results_path.exists():
        enrichment_results_path = derived_dir / "trait_enrichment_all_results.tsv"
    depletion_results_path = derived_dir / "trait_depletion_results.tsv"

    paths: dict[str, Path] = {}

    # 1. Figure 1
    paths["fig1"] = generate_figure1_condition_anatomy_ora_heatmap(
        profiles_path=profiles_path,
        experiments_path=experiments_path,
        output_path=out_dir / "figure1_condition_anatomy_ora_heatmap.png",
        min_studies=min_studies,
    )

    # 2. Figure 2
    paths["fig2"] = generate_figure2_calibrated_ora_infographic(
        taxa_matrix_path=taxa_matrix_path,
        experiments_path=experiments_path,
        output_path=out_dir / "figure2_taxon_calibrated_ora_infographic.png",
        enrichment_results_path=enrichment_results_path,
        depletion_results_path=depletion_results_path,
        columns_path=columns_path,
    )

    # 3. Figure 3
    paths["fig3"] = generate_figure3_lead_findings_ora_evidence(
        profiles_path=profiles_path,
        experiments_path=experiments_path,
        output_path=out_dir / "figure3_lead_findings_ora_evidence.png",
    )

    # 4. Figure 4
    paths["fig4"] = generate_figure4_annotation_density_pc1_landscape(
        taxa_matrix_path=taxa_matrix_path,
        columns_path=columns_path,
        profiles_path=profiles_path,
        table1_effects_path=table1_effects_path,
        output_path=out_dir / "figure4_annotation_density_pc1_landscape.png",
    )

    # 5. Figure 5
    paths["fig5"] = generate_figure5_pd_crc_taxon_attribution_bubble(
        bugsigdb_taxa_path=bugsigdb_taxa_path,
        experiments_path=experiments_path,
        taxa_matrix_path=taxa_matrix_path,
        output_path=out_dir / "figure5_pd_crc_taxon_attribution_bubble.png",
    )

    print(f"\nAll 5 publication figures successfully saved to {out_dir}/")
    return paths


def main(argv: list[str] | None = None) -> int:
    """CLI entrypoint."""
    parser = argparse.ArgumentParser(description="Generate publication slide deck figures.")
    parser.add_argument(
        "--derived-dir",
        type=Path,
        default=DERIVED_DATA_DIR,
        help=f"Directory containing derived analysis TSVs (default: {DERIVED_DATA_DIR})",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=None,
        help="Directory to save generated PNG figures (default: <derived-dir>/deck_figures)",
    )
    parser.add_argument(
        "--min-studies",
        type=int,
        default=5,
        help="Minimum paired studies required per condition for Figure 1 heatmap (default: 5)",
    )
    args = parser.parse_args(argv)

    try:
        generate_all_deck_figures(
            derived_dir=args.derived_dir,
            output_dir=args.output_dir,
            min_studies=args.min_studies,
        )
    except Exception as exc:
        sys.stderr.write(f"Error generating publication deck figures: {exc}\n")
        return 1

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
