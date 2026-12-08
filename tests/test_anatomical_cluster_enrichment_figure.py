"""Check the nominal and multiplicity-adjusted encodings in the enrichment figure."""

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import TwoSlopeNorm

from mtp.anatomical_cluster_enrichment import _draw_enrichment_dotplot


def test_dotplot_marks_cmh_even_when_primary_score_is_near_zero() -> None:
    # The three rows cover the independent CMH marker, an MWU-only ring, and
    # a BH ring with both primary and sensitivity tests passing.
    data = pd.DataFrame(
        {
            "condition": ["Example"] * 3,
            "cluster_id": ["C1", "C2", "C3"],
            "n_studies": [10] * 3,
            "rank_biserial_r": [0.02, 0.42, 0.50],
            "mwu_p": [0.6, 0.04, 0.001],
            "bh_q": [0.8, 0.09, 0.01],
            "cmh_anatomy_p": [0.04, 0.9, 0.03],
        }
    )
    fig, ax = plt.subplots()
    try:
        _draw_enrichment_dotplot(
            ax,
            data,
            "condition",
            ["Example"],
            ["C1", "C2", "C3"],
            TwoSlopeNorm(vmin=-1, vcenter=0, vmax=1),
            show_cmh_marker=True,
        )
        effects = [mark for mark in ax.collections if mark.get_zorder() == 2]
        diamonds = [mark for mark in ax.collections if mark.get_zorder() == 3]
        diamond_x = [float(np.asarray(mark.get_offsets())[0, 0]) for mark in diamonds]
        assert diamond_x == [0.0, 2.0]
        widths = [float(np.asarray(mark.get_linewidth())[0]) for mark in effects]
        assert widths[0] == 0 < widths[1] < widths[2]
    finally:
        plt.close(fig)
