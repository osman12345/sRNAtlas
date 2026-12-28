"""Statistical helpers."""

from typing import Sequence, Tuple

import numpy as np
from scipy import stats


def bh_adjust(pvalues: Sequence[float]) -> np.ndarray:
    """Benjamini-Hochberg adjusted p-values; NaN stays NaN and is not counted."""
    p = np.asarray(pvalues, dtype=float)
    out = np.full(p.shape, np.nan)
    ok = ~np.isnan(p)
    if ok.any():
        out[ok] = stats.false_discovery_control(p[ok], method="bh")
    return out


def compare_proportions(
    k1: Sequence[float], n1: Sequence[float], k2: Sequence[float], n2: Sequence[float]
) -> Tuple[float, float, float]:
    """Compare a proportion between two groups of replicate samples.

    ``k`` counts of interest out of ``n`` in each sample. Quasi-binomial F test:
    the binomial deviance between groups is scaled by the variation observed
    between replicates (never below binomial noise), so sequencing depth alone
    cannot create significance.

    Returns ``(proportion1, proportion2, p_value)``. The p-value is NaN when a
    group has fewer than two samples with ``n > 0``.
    """
    groups = []
    for k, n in ((k1, n1), (k2, n2)):
        k, n = np.asarray(k, float), np.asarray(n, float)
        groups.append((k[n > 0], n[n > 0]))
    props = [k.sum() / n.sum() if n.size else np.nan for k, n in groups]
    if min(n.size for _, n in groups) < 2:
        return props[0], props[1], np.nan

    def loglik(k, n, p):
        with np.errstate(divide="ignore", invalid="ignore"):
            return np.sum(np.where(k > 0, k * np.log(p), 0)
                          + np.where(n - k > 0, (n - k) * np.log(1 - p), 0))

    pooled = sum(k.sum() for k, _ in groups) / sum(n.sum() for _, n in groups)
    if pooled in (0, 1):
        return props[0], props[1], 1.0
    deviance = 2 * sum(loglik(k, n, p) - loglik(k, n, pooled) for (k, n), p in zip(groups, props))

    pearson = sum(
        np.sum((k - n * p) ** 2 / (n * p * (1 - p)))
        for (k, n), p in zip(groups, props) if 0 < p < 1
    )
    df = sum(n.size for _, n in groups) - 2
    dispersion = max(1.0, pearson / df)
    return props[0], props[1], float(stats.f.sf(max(deviance, 0) / dispersion, 1, df))
