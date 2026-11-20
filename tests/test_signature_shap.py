"""Tests for explain_signature / plot_shap: the SHAP values are exact and add up to the predictions."""

from itertools import combinations
from math import factorial

import numpy as np
import pandas as pd
import plotly.graph_objects as go
import pytest
from sklearn.ensemble import RandomForestClassifier, RandomForestRegressor
from sklearn.linear_model import LogisticRegression

from signatomics.signature import explain_signature, find_signature, plot_shap
from signatomics.signature.explain import _forest_shap, _leaf_values, _linear_shap, _tree_shap

from test_signature import _table


# ---------------------------------------------------------------- exact against brute force
def _cond_expectation(tree, lv, x, S):
    """E[f(x) | x_S] the way the tree defines it: follow x on features in S, else average by cover."""
    def go_(node):
        if tree.children_left[node] == -1:
            return lv[node]
        f, l, r = tree.feature[node], tree.children_left[node], tree.children_right[node]
        if f in S:
            return go_(l if x[f] <= tree.threshold[node] else r)
        c = tree.weighted_n_node_samples
        return (c[l] * go_(l) + c[r] * go_(r)) / c[node]
    return go_(0)


def _brute_shapley(tree, lv, x, m):
    phi = np.zeros(m)
    for i in range(m):
        others = [j for j in range(m) if j != i]
        for size in range(m):
            for S in combinations(others, size):
                w = factorial(size) * factorial(m - size - 1) / factorial(m)
                phi[i] += w * (_cond_expectation(tree, lv, x, set(S) | {i}) - _cond_expectation(tree, lv, x, set(S)))
    return phi


@pytest.mark.parametrize("kind", ["classifier", "regressor"])
def test_tree_shap_equals_exact_shapley_values(kind):
    rng = np.random.default_rng(1)
    X = rng.normal(size=(80, 5))
    if kind == "classifier":
        y = (X[:, 0] + X[:, 1] * X[:, 2] + rng.normal(0, 0.5, 80) > 0).astype(int)
        est = RandomForestClassifier(5, max_depth=5, random_state=0).fit(X, y)
        task = "binary"
    else:
        y = X[:, 0] * 2 + np.sin(X[:, 3]) + rng.normal(0, 0.3, 80)
        est = RandomForestRegressor(5, max_depth=5, random_state=0).fit(X, y)
        task = "continuous"
    for t in est.estimators_:
        lv = _leaf_values(t.tree_, task, 1)
        for x in X[:4]:
            fast = _tree_shap(t.tree_, lv, x, 5)
            assert np.allclose(fast, _brute_shapley(t.tree_, lv, x, 5), atol=1e-10)


def test_forest_values_add_up_to_the_prediction():
    rng = np.random.default_rng(2)
    X = rng.normal(size=(100, 6))
    y = (X[:, 0] - X[:, 2] > 0).astype(int)
    est = RandomForestClassifier(50, min_samples_leaf=3, class_weight="balanced", random_state=0).fit(X, y)
    vals, base = _forest_shap(est, X[:10], "binary", 1)
    assert np.allclose(vals.sum(axis=1) + base, est.predict_proba(X[:10])[:, 1], atol=1e-9)


def test_linear_values_add_up_to_the_log_odds():
    rng = np.random.default_rng(3)
    X = rng.normal(size=(100, 4))
    y = (X[:, 0] > 0).astype(int)
    est = LogisticRegression().fit(X, y)
    vals, base = _linear_shap(est, X, X[:10], "binary", 1)
    assert np.allclose(vals.sum(axis=1) + base, est.decision_function(X[:10]))


# ---------------------------------------------------------------- the function
FAST = dict(n_splits=4, n_repeats=2, verbose=False)


def test_explain_signature_ranks_the_built_in_signal_first():
    r = find_signature(_table(), "outcome", positive="case", models=("regression",), **FAST)
    s = explain_signature(r, verbose=False)
    top = list(s.importance.query("in_signature")["feature"].head(3))
    assert set(top) == {"P0", "P1", "P2"}
    assert s.values.shape == s.data.shape and len(s.values) == 120
    # people with a high level of a protein that is higher in cases get positive values
    for p in ("P0", "P1", "P2"):
        assert np.corrcoef(s.data[p], s.values[p])[0, 1] > 0.8
    assert s.scale == "log-odds of case"
    assert "SHAP values: outcome = case, logistic regression" in str(s)


def test_random_forest_and_covariates():
    r = find_signature(_table(n=80, p=12), "outcome", positive="case", covariates=["age"],
                       models=("regression", "random_forest"), **FAST)
    s = explain_signature(r, model="random_forest", verbose=False)
    assert "age" in s.values.columns
    assert s.importance.set_index("feature").loc["age", "kind"] == "covariate"
    assert s.scale == "probability of case"
    assert 0 < s.base_value < 1


def test_continuous_and_multiclass():
    r = find_signature(_table(kind="continuous"), "outcome", models=("regression",), **FAST)
    s = explain_signature(r, verbose=False)
    assert {"P0", "P1", "P2"} <= set(s.importance["feature"].head(4))
    r = find_signature(_table(kind="multiclass"), "outcome", models=("regression",), **FAST)
    s = explain_signature(r, target="b", verbose=False)
    assert s.importance["feature"].iloc[0] == "P1"
    with pytest.raises(ValueError, match="target must be one of"):
        explain_signature(r, target="z", verbose=False)


def test_a_model_that_did_not_run_is_refused():
    r = find_signature(_table(), "outcome", positive="case", models=("regression",), **FAST)
    with pytest.raises(ValueError, match="did not run the model 'random_forest'"):
        explain_signature(r, model="random_forest", verbose=False)


def test_plot_shap():
    r = find_signature(_table(), "outcome", positive="case", models=("regression",), **FAST)
    fig = plot_shap(explain_signature(r, verbose=False))
    assert isinstance(fig, go.Figure)
    labels = list(fig.layout.yaxis.ticktext)
    assert labels[-1] in {"P0", "P1", "P2"}            # the most important protein at the top
    assert len(fig.data[0].x) == 120 * len(labels)
