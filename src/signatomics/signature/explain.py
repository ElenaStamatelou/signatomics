"""explain_signature: SHAP values for a signature, on the people each fold left out.

The details are in the function docstrings.
Why and how: https://signatomics.elenastamatelou.com/learn/find-signature/
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
import pandas as pd

from ..stats._common import _n
from .._report import format_report, table_lines
from ._engine import model_key, model_label, run_cv
from .find import SignatureResult


@dataclass
class ShapResult:
    """Result of [`explain_signature`][signatomics.signature.explain_signature]. It prints as the report.

    Attributes
    ----------
    values : DataFrame
        One row per person, one column per protein (then covariates): the SHAP value.
    data : DataFrame
        The same shape: the person's NPX value (or covariate value).
    importance : DataFrame
        One row per protein or covariate: ``mean_abs_shap``, ``chosen`` (share of folds), ``kind``,
        ``in_signature``; sorted by ``mean_abs_shap``.
    base_value : float
        The average prediction, on the same scale.
    scale : str
        The scale of the values, e.g. ``"log-odds of case"``.
    reference : str or None
        The other class of a binary outcome (e.g. ``"control"``); negative values push towards it.
    """

    title: str = "SHAP values"
    lines: list = field(default_factory=list)
    values: pd.DataFrame | None = None
    data: pd.DataFrame | None = None
    importance: pd.DataFrame | None = None
    base_value: float = 0.0
    scale: str = ""
    model: str = ""
    task: str = ""
    outcome: str = ""
    target: object = None
    reference: object = None

    def __str__(self) -> str:
        return format_report(self.title, self.lines)

    def __repr__(self) -> str:       # notebooks show the same text as print()
        return str(self)


# ------------------------------------------------------------------ TreeSHAP for one tree
class _PathElement:
    __slots__ = ("feature", "zero", "one", "weight")

    def __init__(self, feature, zero, one, weight):
        self.feature, self.zero, self.one, self.weight = feature, zero, one, weight


def _extend(path, zero, one, feature):
    path = [_PathElement(e.feature, e.zero, e.one, e.weight) for e in path]
    depth = len(path)
    path.append(_PathElement(feature, zero, one, 1.0 if depth == 0 else 0.0))
    for i in range(depth - 1, -1, -1):
        path[i + 1].weight += one * path[i].weight * (i + 1) / (depth + 1)
        path[i].weight = zero * path[i].weight * (depth - i) / (depth + 1)
    return path


def _unwind(path, index):
    depth = len(path) - 1
    one, zero = path[index].one, path[index].zero
    path = [_PathElement(e.feature, e.zero, e.one, e.weight) for e in path]
    nxt = path[depth].weight
    for i in range(depth - 1, -1, -1):
        if one != 0:
            tmp = path[i].weight
            path[i].weight = nxt * (depth + 1) / ((i + 1) * one)
            nxt = tmp - path[i].weight * zero * (depth - i) / (depth + 1)
        else:
            path[i].weight = path[i].weight * (depth + 1) / (zero * (depth - i))
    for i in range(index, depth):
        path[i].feature, path[i].zero, path[i].one = path[i + 1].feature, path[i + 1].zero, path[i + 1].one
    return path[:depth]


def _unwound_sum(path, index):
    depth = len(path) - 1
    one, zero = path[index].one, path[index].zero
    nxt = path[depth].weight
    total = 0.0
    for i in range(depth - 1, -1, -1):
        if one != 0:
            tmp = nxt * (depth + 1) / ((i + 1) * one)
            total += tmp
            nxt = path[i].weight - tmp * zero * (depth - i) / (depth + 1)
        else:
            total += (path[i].weight / zero) / ((depth - i) / (depth + 1))
    return total


def _tree_shap(tree, leaf_value: np.ndarray, x: np.ndarray, n_features: int) -> np.ndarray:
    """SHAP values of one sklearn tree for one person (path-dependent TreeSHAP)."""
    left, right = tree.children_left, tree.children_right
    feat, thr, cover = tree.feature, tree.threshold, tree.weighted_n_node_samples
    phi = np.zeros(n_features)

    def recurse(node, path, zero, one, feature):
        path = _extend(path, zero, one, feature)
        if left[node] == -1:
            for i in range(1, len(path)):
                w = _unwound_sum(path, i)
                e = path[i]
                phi[e.feature] += w * (e.one - e.zero) * leaf_value[node]
            return
        hot, cold = (left[node], right[node]) if x[feat[node]] <= thr[node] else (right[node], left[node])
        in_zero = in_one = 1.0
        k = next((i for i in range(1, len(path)) if path[i].feature == feat[node]), None)
        if k is not None:
            in_zero, in_one = path[k].zero, path[k].one
            path = _unwind(path, k)
        recurse(hot, path, cover[hot] / cover[node] * in_zero, in_one, feat[node])
        recurse(cold, path, cover[cold] / cover[node] * in_zero, 0.0, feat[node])

    recurse(0, [], 1.0, 1.0, -1)
    return phi


def _leaf_values(tree, task: str, k: int) -> np.ndarray:
    v = tree.value[:, 0, :]
    if task == "continuous":
        return v[:, 0].astype(float)
    return (v / v.sum(axis=1, keepdims=True))[:, k]


def _forest_shap(est, X: np.ndarray, task: str, k: int) -> tuple[np.ndarray, float]:
    """Mean TreeSHAP over the trees of a random forest, and the forest's average prediction."""
    out = np.zeros(X.shape)
    base = 0.0
    for t in est.estimators_:
        tree = t.tree_
        lv = _leaf_values(tree, task, k)
        base += lv[0]                                 # node 0 holds the training mean of the tree
        for r in range(X.shape[0]):
            out[r] += _tree_shap(tree, lv, X[r], X.shape[1])
    n = len(est.estimators_)
    return out / n, base / n


def _linear_shap(est, Xtr: np.ndarray, Xte: np.ndarray, task: str, k: int) -> tuple[np.ndarray, float]:
    coef = np.atleast_2d(est.coef_)
    intercept = np.atleast_1d(est.intercept_)
    row = 0 if coef.shape[0] == 1 else k
    w, b = coef[row], intercept[row]
    mean = Xtr.mean(axis=0)
    return (Xte - mean) * w, float(b + mean @ w)


# ------------------------------------------------------------------ the function
def explain_signature(result: SignatureResult, *, model: str = "regression", target=None,
                      verbose: bool = True) -> ShapResult:
    """SHAP values: how much each protein moved each person's prediction.

    The folds of ``find_signature`` are rerun. In every fold the model is fitted on the training
    people and explained on the people left out, so every value describes a prediction for a person
    the model had not seen. Each person is left out once per repeat; the values are the mean over
    the repeats. A protein that a fold did not choose counts as 0 in that fold. The values of one
    person add up to their prediction minus the average prediction (``base_value``).

    - regression: exact SHAP values of the linear model (coefficient times the standardised value minus its
      training mean), on
      the log-odds scale (binary, multiclass) or in the outcome's unit (a number);
    - random forest: TreeSHAP (path-dependent; Lundberg et al. 2020), on the probability scale (binary, multiclass) or in
      the outcome's unit. It takes longer: about 20 seconds on the example (regression: 5).

    Read more in [Learn: Find a signature](https://signatomics.elenastamatelou.com/learn/find-signature/).

    Parameters
    ----------
    result : SignatureResult
        The result of ``find_signature``.
    model : str
        ``"regression"`` or ``"random_forest"``: one of the models ``find_signature`` ran.
    target : str, optional
        Multiclass only: the class to explain. Default: the last class.
    verbose : bool
        Print the report.

    Returns
    -------
    ShapResult
        The SHAP values and the tables behind them.

    Raises
    ------
    ValueError
        A model that ``find_signature`` did not run, or a ``target`` that is not a class.

    See Also
    --------
    - [`plot_shap`][signatomics.signature.plot_shap] : draw the result
    - [`find_signature`][signatomics.signature.find_signature] : the result to explain

    Examples
    --------
    ```python
    from signatomics.signature import explain_signature, plot_shap
    shap = explain_signature(result)
    plot_shap(shap)
    ```
    """
    i = result._inputs
    if not i:
        raise ValueError("This result has no data attached; run find_signature first.")
    model = model_key(model)
    if model not in i["models"]:
        raise ValueError(f"find_signature did not run the model '{model}'; run it with models=[..., '{model}'].")
    task, classes = i["task"], i["classes"]
    if task == "multiclass":
        target = classes[-1] if target is None else target
        if target not in classes:
            raise ValueError(f"target must be one of {list(classes)}.")
        k = list(classes).index(target)
    else:
        if target is not None:
            raise ValueError("target is only for a multiclass outcome.")
        k = 1
        target = classes[-1] if task == "binary" else None

    P, C = i["P"], i["C"]
    folds = run_cv(P, C, i["y"], task, models=(model,), n_splits=i["n_splits"], n_repeats=i["n_repeats"],
                   seed=i["seed"], classes=classes if task == "multiclass" else None, keep_models=True)
    covs = [] if C is None else list(C.columns)
    chosen = pd.Series([p for f in folds for p in f.selected], dtype=object).value_counts()
    proteins = [p for p in P.columns if p in chosen.index]
    features = proteins + covs
    n = len(P)
    total = np.zeros((len(P), len(features)))
    counts = np.zeros(n)
    bases = []
    for f in folds:
        counts[f.test_index] += 1
        if model not in f.fitted:                      # nothing chosen and no covariates: all values 0
            continue
        est, Xtr, Xte, names = f.fitted[model]
        kk = k
        if task == "multiclass":
            if k not in est.classes_:                  # the class was missing from this training part
                continue
            kk = list(est.classes_).index(k)
        if model == "regression":
            vals, base = _linear_shap(est, Xtr, Xte, task, kk)
        else:
            vals, base = _forest_shap(est, Xte, task, kk)
        bases.append(base)
        cols = [features.index(c) for c in names]
        total[np.ix_(f.test_index, cols)] += vals
    values = pd.DataFrame(total / np.maximum(counts, 1)[:, None], index=P.index, columns=features)

    data = pd.concat([P[proteins], C[covs]] if covs else [P[proteins]], axis=1)
    n_folds = len(folds)
    imp = pd.DataFrame({"feature": features,
                        "mean_abs_shap": values.abs().mean().to_numpy(),
                        "chosen": [chosen.get(p, 0) / n_folds for p in proteins] + [1.0] * len(covs),
                        "kind": ["protein"] * len(proteins) + ["covariate"] * len(covs)})
    imp["in_signature"] = imp["feature"].isin(result.signature)
    imp = imp.sort_values("mean_abs_shap", ascending=False).reset_index(drop=True)

    if task == "continuous":
        scale = f"{result.outcome} (its own unit)"
    elif model == "regression":
        scale = f"log-odds of {target}"
    else:
        scale = f"probability of {target}"
    res = ShapResult(values=values, data=data, importance=imp, base_value=float(np.mean(bases)) if bases else 0.0,
                     scale=scale, model=model, task=task, outcome=result.outcome, target=target,
                     reference=classes[0] if task == "binary" else None)
    label = model_label(model, task)
    what = f"{result.outcome} = {target}" if target is not None else result.outcome
    res.title = f"SHAP values: {what}, {label}"
    reps = i["n_repeats"]
    lines = [f"people: {n}, each explained in the {_n(reps, 'fold')} that left them out",
             f"scale: {scale}; positive values push towards {target if target is not None else 'a higher value'}",
             f"features: {_n(int(imp['in_signature'].sum()), 'signature protein')}"
             + (f" + {_n(len(covs), 'covariate')}" if covs else "")
             + f"; {_n(len(proteins), 'protein')} chosen in at least one fold"]
    shown = imp[imp["in_signature"] | (imp["kind"] == "covariate")].head(10)
    lines.append("importance: mean |SHAP|, share of folds that chose it")
    lines += table_lines([[str(r["feature"]) + (" (covariate)" if r["kind"] == "covariate" else ""),
                           f"{r['mean_abs_shap']:.3f}", f"{r['chosen']:.0%}"] for _, r in shown.iterrows()])
    res.lines = lines
    if verbose:
        print(res)
    return res
