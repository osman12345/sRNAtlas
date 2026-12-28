"""isomiR statistics: known answers and false-positive control."""

import numpy as np
import pandas as pd
import pytest

from srnatlas.core import isomirs
from srnatlas.core.stats import bh_adjust, compare_proportions

META = pd.DataFrame({"condition": ["a"] * 4 + ["b"] * 4}, index=[f"s{i}" for i in range(8)])


def simulate(rng, n, share_a, share_b, overdispersion=100, depth=(200, 5000)):
    """Two-form miRNAs with replicate variation and very uneven depth."""
    total = rng.integers(*depth, size=(n, 8))
    share = np.array([share_a] * 4 + [share_b] * 4)
    p = rng.beta(share * overdispersion, (1 - share) * overdispersion, size=(n, 8))
    k = rng.binomial(total, p)
    rows = {}
    for i in range(n):
        rows[(f"miR-{i}", "canonical", "A")] = total[i] - k[i]
        rows[(f"miR-{i}", "iso_3p:+1", "B")] = k[i]
    table = pd.DataFrame(rows, index=META.index).T
    table.index.names = isomirs.ISOMIR_KEYS
    return table


def test_no_difference_gives_uniform_p_values():
    result = isomirs.differential_isomir_usage(
        simulate(np.random.default_rng(1), 1000, 0.3, 0.3), META, "condition", "a", "b")
    canonical = result[result.variant == "canonical"]
    assert len(canonical) == 1000
    assert (canonical.pvalue < 0.05).mean() < 0.08
    assert (result.fdr < 0.05).sum() <= 4


def test_real_shift_is_found_with_direction():
    result = isomirs.differential_isomir_usage(
        simulate(np.random.default_rng(2), 100, 0.2, 0.5), META, "condition", "a", "b")
    extended = result[result.variant == "iso_3p:+1"]
    assert (extended.fdr < 0.05).mean() > 0.95
    assert extended.usage_change.mean() == pytest.approx(0.3, abs=0.03)


def test_results_are_reproducible():
    table = simulate(np.random.default_rng(3), 50, 0.3, 0.3)
    runs = [isomirs.differential_isomir_usage(table, META, "condition", "a", "b") for _ in range(2)]
    pd.testing.assert_frame_equal(*runs)


def test_groups_need_replicates():
    table = simulate(np.random.default_rng(4), 2, 0.3, 0.3)
    with pytest.raises(ValueError, match="at least 2 replicates"):
        isomirs.differential_isomir_usage(table[["s0", "s4", "s5"]], META, "condition", "a", "b")


def test_arm_switch_detected_and_stable_mirna_is_not():
    counts = pd.DataFrame(
        [[900, 800, 950, 870, 100, 120, 90, 110], [100, 90, 110, 95, 900, 950, 870, 930],
         [500, 900, 510, 490, 500, 480, 950, 500], [100, 180, 105, 99, 100, 95, 190, 101]],
        index=["miR-1-5p", "miR-1-3p", "miR-2-5p", "miR-2-3p"], columns=META.index)
    result = isomirs.analyze_arm_switching(counts, META, "condition", "a", "b").set_index("pre_mirna")
    assert result.loc["miR-1", "switched"] and result.loc["miR-1", "fdr"] < 0.001
    assert not result.loc["miR-2", "switched"] and result.loc["miR-2", "fdr"] > 0.05


def test_arm_pairs():
    pairs = isomirs.detect_arm_pairs(
        ["ath-miR156a-5p/ath-miR156b-5p", "ath-miR156a-3p", "hsa-miR-1-5p", "hsa-miR-2-3p", "ath-miR166c"])
    assert pairs == {"ath-miR156a": {"5p": "ath-miR156a-5p/ath-miR156b-5p", "3p": "ath-miR156a-3p"}}


def test_bh_adjust_keeps_zero_and_nan():
    np.testing.assert_allclose(bh_adjust([0.0, 0.01, np.nan, 0.5]), [0, 0.015, np.nan, 0.5])


def test_single_replicate_has_no_p_value():
    assert np.isnan(compare_proportions([5], [10], [1, 2], [10, 10])[2])
