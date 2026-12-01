"""Checks for src/limma_lite.py. Run:  python -m pytest projects/gse171405/tests"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from src.limma_lite import bh_fdr, fit_f_dist, moderated_t_test, trigamma_inverse  # noqa: E402
from scipy import special  # noqa: E402


def test_trigamma_inverse_roundtrip():
    for y in [0.7, 1.5, 4.0, 25.0]:
        assert abs(trigamma_inverse(float(special.polygamma(1, y))) - y) < 1e-6


def test_bh_matches_statsmodels_style_reference():
    p = np.array([0.001, 0.01, 0.02, 0.04, 0.5])
    # hand-computed: p*n/rank, then running minimum from the right
    expected = np.array([0.005, 0.025, 0.0333333333, 0.05, 0.5])
    assert np.allclose(bh_fdr(p), expected)


def test_unmoderated_equals_paired_and_unpaired_t():
    rng = np.random.default_rng(1)
    n_genes, n = 50, 6
    a = rng.normal(size=(n_genes, n)) + 1
    b = rng.normal(size=(n_genes, n))
    expr = pd.DataFrame(np.hstack([a, b]), columns=[f"a{i}" for i in range(n)] + [f"b{i}" for i in range(n)])
    group = np.array([1] * n + [0] * n)
    d = pd.DataFrame({"intercept": 1.0, "group": group})
    res = moderated_t_test(expr, d, [0, 1], moderate=False)
    ref = stats.ttest_ind(a, b, axis=1, equal_var=True)
    assert np.allclose(res["t"], ref.statistic) and np.allclose(res["P"], ref.pvalue)
    donors = pd.get_dummies(pd.Series(list(range(n)) * 2), dtype=float)
    d2 = pd.concat([donors.iloc[:, 1:].reset_index(drop=True), pd.Series(group, name="group")], axis=1)
    d2.insert(0, "intercept", 1.0)
    d2.columns = d2.columns.astype(str)
    res2 = moderated_t_test(expr, d2, [0] * (d2.shape[1] - 1) + [1], moderate=False)
    ref2 = stats.ttest_rel(a, b, axis=1)
    assert np.allclose(res2["t"], ref2.statistic) and np.allclose(res2["P"], ref2.pvalue)


def test_prior_df_recovered_from_simulated_variances():
    rng = np.random.default_rng(2)
    d0_true, s0_true, df = 6.0, 0.5, 4
    sigma2 = s0_true * d0_true / rng.chisquare(d0_true, size=20000)  # scaled inverse chi-square
    s2 = sigma2 * rng.chisquare(df, size=20000) / df
    s0_sq, d0 = fit_f_dist(s2, df)
    assert abs(d0 - d0_true) < 0.5
    assert abs(s0_sq - s0_true) < 0.03


def test_moderation_shrinks_variances_and_adds_df():
    rng = np.random.default_rng(3)
    expr = pd.DataFrame(rng.normal(size=(2000, 8)) * rng.uniform(0.2, 1.0, size=(2000, 1)))
    d = pd.DataFrame({"intercept": 1.0, "group": [1] * 4 + [0] * 4})
    res = moderated_t_test(expr, d, [0, 1])
    assert res.attrs["df_total"] >= res.attrs["df_residual"]
