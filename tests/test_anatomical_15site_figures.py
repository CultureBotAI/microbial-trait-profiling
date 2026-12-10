"""Exercise cohort captions, legend calibration, leader routing, and bundle isolation."""

from __future__ import annotations

import math
from pathlib import Path
from unittest.mock import Mock

import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np
import pytest

from mtp import anatomical_15site_cooccurrence as site


def _cohort_summaries(*, exclude_within_patient: bool) -> list[site.RegionSummary]:
    targets = dict(site.REGION_TARGETS)
    if exclude_within_patient:
        targets["Intestinal & colorectal mucosa"] = (68, 17, 9)
    symbols = ("half", "white", "black")
    summaries: list[site.RegionSummary] = []
    for idx, (region, system) in enumerate(site.REGION_ORDER):
        profiles, studies, condition_labels = targets[region]
        summaries.append(
            site.RegionSummary(
                region=region,
                system=system,
                comparisons=profiles // 2,
                profiles=profiles,
                studies=studies,
                diseases=condition_labels,
                oxygen_symbol=symbols[idx % len(symbols)],
                fac_mean_dz=0.0,
                ana_mean_dz=0.0,
                inc_top=(),
                dec_top=(),
            )
        )
    return summaries


def _point_to_segment_distance(
    px: float, py: float, x1: float, y1: float, x2: float, y2: float
) -> float:
    dx = x2 - x1
    dy = y2 - y1
    seg_len_sq = dx * dx + dy * dy
    if seg_len_sq == 0.0:
        return math.hypot(px - x1, py - y1)
    proj = max(0.0, min(1.0, ((px - x1) * dx + (py - y1) * dy) / seg_len_sq))
    return math.hypot(px - (x1 + proj * dx), py - (y1 + proj * dy))


def test_caption_keeps_unique_studies_separate_from_regional_totals() -> None:
    summaries = [
        site.RegionSummary("A", "Skin", 2, 4, 2, 1, "half", 0.0, 0.0, (), ()),
        site.RegionSummary("B", "Skin", 3, 6, 3, 2, "half", 0.0, 0.0, (), ()),
    ]
    assert site._cohort_caption(summaries, (4, 5, 2)) == (
        "4 studies · 5 paired comparisons · 10 profiles · 2 condition labels"
    )
    with pytest.raises(ValueError, match="pair counts disagree"):
        site._cohort_caption(summaries, (4, 6, 2))


@pytest.mark.parametrize("exclude", [False, True])
def test_cli_routes_figures_and_table_to_same_cohort(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, exclude: bool
) -> None:
    compute, oxygen, heatmap, table = (Mock() for _ in range(4))
    monkeypatch.setattr(site, "compute_15site_summaries", compute)
    monkeypatch.setattr(site, "render_main_oxygen_figure", oxygen)
    monkeypatch.setattr(site, "render_cooccurrence_heatmap", heatmap)
    monkeypatch.setattr(site, "export_supp_table_tsv", table)
    args = ["--repo-root", str(tmp_path), "--output-dir", str(tmp_path)]
    if exclude:
        args.append("--exclude-within-patient")
    assert site.main(args) == 0
    compute.assert_called_once_with(
        tmp_path, ora_profiles_path=None, taxa_matrix_path=None, exclude_within_patient=exclude
    )
    out = tmp_path / "without-within-patient" if exclude else tmp_path
    for figure in (oxygen, heatmap):
        figure.assert_called_once_with(
            compute.return_value, out, cohort_totals=site.COHORT_TOTALS[exclude]
        )
    table.assert_called_once_with(compute.return_value, out)


@pytest.mark.parametrize("exclude", [False, True])
def test_main_figure_legend_matches_map_radii_and_strokes(exclude: bool) -> None:
    summaries = _cohort_summaries(exclude_within_patient=exclude)
    fig = site._build_main_oxygen_figure(summaries, cohort_totals=site.COHORT_TOTALS[exclude])
    try:
        ax = fig.axes[0]
        width_in, height_in = fig.get_size_inches()
        x0, x1 = ax.get_xlim()
        y0, y1 = ax.get_ylim()
        assert abs(x1 - x0) / float(width_in) == pytest.approx(abs(y1 - y0) / float(height_in))

        circles = {
            patch.get_gid(): patch
            for patch in ax.patches
            if isinstance(patch, mpatches.Circle) and patch.get_gid() is not None
        }
        markers = [circles[f"anatomy-marker-{i}"] for i in range(len(summaries))]
        size_legend = [circles[f"legend-size-{i}"] for i in range(3)]
        border_legend = [circles[f"legend-border-{i}"] for i in range(3)]

        for patch in [*markers, *size_legend, *border_legend]:
            assert patch.get_data_transform() == ax.transData

        profs = sorted(s.profiles for s in summaries)
        expected_profs = (profs[0], profs[-2], profs[-1])
        by_prof = {s.profiles: markers[i] for i, s in enumerate(summaries)}
        for legend_circle, count in zip(size_legend, expected_profs, strict=True):
            expected_r = site.map_bubble_radius(count, profs[-1])
            map_circle = by_prof[count]
            assert legend_circle.get_radius() == pytest.approx(expected_r)
            assert legend_circle.get_radius() == pytest.approx(map_circle.get_radius())
            leg_px = legend_circle.get_transform().transform([[1.0, 0.0], [-1.0, 0.0]])
            map_px = map_circle.get_transform().transform([[1.0, 0.0], [-1.0, 0.0]])
            assert math.hypot(*(leg_px[0] - leg_px[1])) == pytest.approx(
                math.hypot(*(map_px[0] - map_px[1]))
            )

        conds = sorted(s.diseases for s in summaries)
        expected_conds = (conds[0], conds[-2], conds[-1])
        by_cond = {s.diseases: markers[i] for i, s in enumerate(summaries)}
        for legend_circle, count in zip(border_legend, expected_conds, strict=True):
            expected_lw = site.map_border_width(count, conds[-1])
            assert legend_circle.get_linewidth() == pytest.approx(expected_lw)
            assert legend_circle.get_linewidth() == pytest.approx(by_cond[count].get_linewidth())

        fig.canvas.draw()
        fig_box = fig.bbox
        legend_texts = [
            text
            for text in ax.texts
            if (gid := text.get_gid()) is not None and gid.startswith("legend-")
        ]
        assert len(legend_texts) == 9
        legend_boxes = [
            *(patch.get_window_extent() for patch in [*size_legend, *border_legend]),
            *(text.get_window_extent() for text in legend_texts),
        ]
        for box in legend_boxes:
            assert box.x0 >= fig_box.x0
            assert box.y0 >= fig_box.y0
            assert box.x1 <= fig_box.x1
            assert box.y1 <= fig_box.y1
        for i, box_i in enumerate(legend_boxes):
            for box_j in legend_boxes[i + 1 :]:
                assert not box_i.overlaps(box_j)
    finally:
        plt.close(fig)


@pytest.mark.parametrize("exclude", [False, True])
def test_main_figure_leaders_clear_neighboring_markers(exclude: bool) -> None:
    summaries = _cohort_summaries(exclude_within_patient=exclude)
    fig = site._build_main_oxygen_figure(summaries, cohort_totals=site.COHORT_TOTALS[exclude])
    try:
        ax = fig.axes[0]
        width_in, _ = fig.get_size_inches()
        x0, x1 = ax.get_xlim()
        pt_to_data = abs(x1 - x0) / (float(width_in) * 72.0)

        markers = {
            patch.get_gid(): patch
            for patch in ax.patches
            if isinstance(patch, mpatches.Circle) and patch.get_gid() is not None
        }
        leaders = {line.get_gid(): line for line in ax.lines if line.get_gid() is not None}

        for i in range(len(summaries)):
            m_i = markers[f"anatomy-marker-{i}"]
            c_i = np.asarray(m_i.get_center(), dtype=float)
            cx_i, cy_i = float(c_i[0]), float(c_i[1])
            r_out_i = float(m_i.get_radius()) + 0.5 * float(m_i.get_linewidth()) * pt_to_data
            for j in range(i + 1, len(summaries)):
                m_j = markers[f"anatomy-marker-{j}"]
                c_j = np.asarray(m_j.get_center(), dtype=float)
                cx_j, cy_j = float(c_j[0]), float(c_j[1])
                r_out_j = float(m_j.get_radius()) + 0.5 * float(m_j.get_linewidth()) * pt_to_data
                assert math.hypot(cx_i - cx_j, cy_i - cy_j) > r_out_i + r_out_j + 1.5

        for i in range(len(summaries)):
            leader = leaders[f"anatomy-leader-{i}"]
            xy = np.asarray(leader.get_xydata(), dtype=float)
            xs = [float(v) for v in xy[:, 0]]
            ys = [float(v) for v in xy[:, 1]]
            m_self = markers[f"anatomy-marker-{i}"]
            c_self = np.asarray(m_self.get_center(), dtype=float)
            assert (xs[0], ys[0]) == pytest.approx((float(c_self[0]), float(c_self[1])))
            leader_half_lw = 0.5 * float(leader.get_linewidth()) * pt_to_data

            for j in range(len(summaries)):
                if i == j:
                    continue
                m_other = markers[f"anatomy-marker-{j}"]
                c_other = np.asarray(m_other.get_center(), dtype=float)
                cx_j, cy_j = float(c_other[0]), float(c_other[1])
                min_dist = min(
                    _point_to_segment_distance(cx_j, cy_j, xs[k], ys[k], xs[k + 1], ys[k + 1])
                    for k in range(len(xs) - 1)
                )
                marker_outer = (
                    float(m_other.get_radius()) + 0.5 * float(m_other.get_linewidth()) * pt_to_data
                )
                assert min_dist > marker_outer + leader_half_lw + 3.5, (
                    f"Leader {i} ({summaries[i].region}) passes too close to "
                    f"marker {j} ({summaries[j].region}): dist={min_dist:.2f}, "
                    f"outer={marker_outer:.2f}"
                )
    finally:
        plt.close(fig)


def test_main_figure_and_methods_label_recorded_condition_units() -> None:
    summaries = _cohort_summaries(exclude_within_patient=False)
    fig = site._build_main_oxygen_figure(summaries, cohort_totals=site.COHORT_TOTALS[False])
    try:
        texts = [text.get_text() for text in fig.axes[0].texts]
    finally:
        plt.close(fig)

    assert "Border = # condition labels:" in texts
    assert any("211 condition labels" in t for t in texts)
    assert not any("diseases" in t.lower() for t in texts)

    methods_path = (
        Path(__file__).resolve().parents[1]
        / "methods"
        / "anatomical_15site_cooccurrence_and_supp.md"
    )
    methods_doc = methods_path.read_text(encoding="utf-8")
    assert "recorded condition labels" in methods_doc
    assert "unique disease conditions" not in methods_doc
