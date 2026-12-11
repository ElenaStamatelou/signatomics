"""Charts for the signature functions, in the same style as every signatomics chart."""

from __future__ import annotations

import numpy as np
import pandas as pd
import plotly.graph_objects as go
from sklearn.metrics import roc_curve

from ..olink.plots import AXIS, DOWN, FAINT, INK, INK_2, MUTED, SERIES, UP, _rgba, _style
from ._engine import model_label
from .checks import CheckResult
from .explain import ShapResult
from .find import SignatureResult

_MODEL_COLOR = {"regression": SERIES[0], "random_forest": SERIES[1]}


# middle of the SHAP colour scale: a grey that stays visible on white and on the dark theme
# (not in charts.js DARK swaps, so it is not darkened there)
SHAP_MID = "#a3a5b0"


def plot_signature_performance(result: SignatureResult) -> go.Figure:
    """How well the signature predicts.

    Binary: the ROC curve of each model (line: the mean over the repeats; band: their range).
    Continuous: predicted against observed.

    Read more in [Learn: Find a signature](https://signatomics.elenastamatelou.com/learn/find-signature/).

    Parameters
    ----------
    result : SignatureResult
        The result of ``find_signature``.

    Returns
    -------
    plotly.graph_objects.Figure
        The chart.

    Raises
    ------
    ValueError
        An outcome with more than two classes: read ``result.performance`` instead.

    See Also
    --------
    - [`find_signature`][signatomics.signature.find_signature] : the result to draw

    Examples
    --------
    ```python
    from signatomics.signature import plot_signature_performance
    plot_signature_performance(result)
    ```
    """
    pr = result.predictions
    fig = go.Figure()
    if result.task == "binary":
        pos = result.classes[-1]
        grid = np.linspace(0, 1, 101)
        fig.add_shape(type="line", x0=0, y0=0, x1=1, y1=1, line=dict(color=AXIS, width=1, dash="dash"))
        labels = []
        for model, part in pr.groupby("model", sort=False):
            colour = _MODEL_COLOR.get(model, MUTED)
            label = model_label(model, result.task)
            curves = []
            for _, g in part.groupby("repeat"):
                fpr, tpr, _ = roc_curve((g["observed"] == pos).astype(int), g["predicted"])
                curves.append(np.interp(grid, fpr, tpr))
            curves = np.array(curves)
            curves[:, 0] = 0.0
            fig.add_scatter(x=np.r_[grid, grid[::-1]], y=np.r_[curves.max(axis=0), curves.min(axis=0)[::-1]],
                            fill="toself", fillcolor=_rgba(colour, 0.13), line=dict(width=0),
                            showlegend=False, hoverinfo="skip")
            fig.add_scatter(x=grid, y=curves.mean(axis=0), mode="lines", line=dict(color=colour, width=2.4),
                            name=label, showlegend=False,
                            hovertemplate=f"{label}<br>1 − specificity %{{x:.2f}}<br>sensitivity %{{y:.2f}}<extra></extra>")
            perf = result.performance
            auc = perf[(perf["model"] == model) & (perf["metric"] == "auc")]["mean"]
            labels.append((label, float(auc.iloc[0]) if len(auc) else np.nan, colour))
        for i, (label, auc, colour) in enumerate(labels):        # written on the chart, bottom right
            fig.add_annotation(x=0.98, y=0.06 + 0.08 * (len(labels) - 1 - i), xanchor="right", showarrow=False,
                               text=f"<span style='color:{colour}'>━━</span>  {label} · AUC {auc:.2f}",
                               font=dict(size=12, color=INK))
        fig.update_xaxes(title="1 − specificity", range=[0, 1], dtick=0.25, constrain="domain")
        fig.update_yaxes(title="sensitivity", range=[0, 1.01], dtick=0.25, scaleanchor="x", scaleratio=1)
        sub = ["line = the mean over the repeats, band = their range", "dashed = no information"]
        title = f"ROC curve for {result.classes[-1]}"
        fig.update_layout(height=560, width=560, margin=dict(l=70, r=30, b=60))
    elif result.task == "continuous":
        for model, part in pr[pr["repeat"] == 0].groupby("model", sort=False):
            fig.add_scatter(x=part["observed"], y=part["predicted"], mode="markers",
                            name=model_label(model, result.task),
                            marker=dict(size=7, color=_MODEL_COLOR.get(model, MUTED), opacity=0.7))
        lo, hi = float(pr["observed"].min()), float(pr["observed"].max())
        fig.add_scatter(x=[lo, hi], y=[lo, hi], mode="lines", line=dict(color=AXIS, width=1, dash="dash"),
                        name="perfect", hoverinfo="skip")
        fig.update_xaxes(title=f"observed {result.outcome}")
        fig.update_yaxes(title=f"predicted {result.outcome}")
        rho = result.performance.query("metric == 'spearman'")
        sub = [f"{model_label(r['model'], result.task)} Spearman r {r['mean']:.2f}" for _, r in rho.iterrows()
               if "covariates only" not in r["model"]]
        title = f"Predicted against observed {result.outcome}"
        fig.update_layout(height=470, width=620, margin=dict(l=70, r=30, b=60))
    else:
        raise ValueError("This chart is for a binary or a continuous outcome. For several classes read "
                         "result.performance and result.predictions.")
    return _style(fig, title, sub)


def plot_selection_frequency(result: SignatureResult, *, top: int = 15) -> go.Figure:
    """How often each protein was chosen over the folds; signature proteins are coloured.

    Read more in [Learn: Find a signature](https://signatomics.elenastamatelou.com/learn/find-signature/).

    Parameters
    ----------
    result : SignatureResult
        The result of ``find_signature``.
    top : int
        The number of proteins shown.

    Returns
    -------
    plotly.graph_objects.Figure
        The chart.

    Raises
    ------
    ValueError
        No protein was chosen in any fold.

    See Also
    --------
    - [`find_signature`][signatomics.signature.find_signature] : the result to draw

    Examples
    --------
    ```python
    from signatomics.signature import plot_selection_frequency
    plot_selection_frequency(result)
    ```
    """
    p = result.proteins.head(top).iloc[::-1]
    if p.empty:
        raise ValueError("No protein was chosen in any fold.")
    cut = (result._inputs or {}).get("min_frequency", 0.5)
    n_folds = len(result.folds[["repeat", "fold"]].drop_duplicates()) if result.folds is not None else None
    colours = [UP if v else FAINT for v in p["in_signature"]]
    fig = go.Figure()
    for (_, r), colour in zip(p.iterrows(), colours):                       # the stems
        fig.add_shape(type="line", x0=0, x1=r["frequency"], y0=r["protein"], y1=r["protein"],
                      line=dict(color=colour, width=2), layer="below")
    fig.add_scatter(x=p["frequency"], y=p["protein"], mode="markers", showlegend=False,
                    marker=dict(size=10, color=colours),
                    hovertemplate="<b>%{y}</b><br>chosen in %{x:.0%} of the folds<extra></extra>")
    fig.add_vline(x=cut, line=dict(color=INK_2, width=1, dash="dot"),
                  annotation_text=f"signature: chosen in ≥ {cut:.0%}", annotation_position="top right",
                  annotation_font=dict(size=11, color=INK_2))
    fig.update_xaxes(title=f"share of the {n_folds} folds that chose the protein" if n_folds else
                     "share of the folds that chose the protein", range=[0, 1.04], tickformat=".0%", dtick=0.25)
    fig.update_layout(height=30 * len(p) + 200, width=620, margin=dict(l=90, r=30, b=60))
    fig = _style(fig, "How stable the signature is",
                 [f"{len(result.signature)} proteins in the signature", "hover a dot for its share"])
    fig.update_yaxes(showgrid=False, ticks="", tickfont=dict(size=12, color=INK))
    return fig


def plot_curve(check: CheckResult) -> go.Figure:
    """The result of ``learning_curve`` or ``selection_curve``, with its 95% interval.

    Read more in [Learn: Check the signature](https://signatomics.elenastamatelou.com/learn/check-signature/).

    Parameters
    ----------
    check : CheckResult
        The result of ``learning_curve`` or ``selection_curve``.

    Returns
    -------
    plotly.graph_objects.Figure
        The chart.

    Raises
    ------
    ValueError
        ``check`` is not the result of ``learning_curve`` or ``selection_curve``.

    See Also
    --------
    - [`learning_curve`][signatomics.signature.learning_curve] : a result to draw
    - [`selection_curve`][signatomics.signature.selection_curve] : a result to draw

    Examples
    --------
    ```python
    from signatomics.signature import learning_curve, plot_curve
    plot_curve(learning_curve(result))
    ```
    """
    t = check.table.reset_index(drop=True)
    if "fraction" in t.columns:
        x, xt, title = t["n_train"], "people in the training part of each fold", "Learning curve"
    elif "proteins" in t.columns:
        x, xt, title = t["proteins"], "proteins in the signature", "Selection curve"
    else:
        raise ValueError("plot_curve draws the result of learning_curve or selection_curve.")
    name = "AUC" if check.metric == "auc" else "Spearman r"
    fig = go.Figure()
    fig.add_scatter(x=list(x) + list(x)[::-1], y=list(t["ci_high"]) + list(t["ci_low"])[::-1], mode="lines", fill="toself",
                    fillcolor=_rgba(UP, 0.12), line=dict(width=0), hoverinfo="skip", showlegend=False)
    fig.add_scatter(x=x, y=t["mean"], mode="lines+markers", name=name, showlegend=False,
                    line=dict(color=UP, width=2.4), marker=dict(size=8, color=UP),
                    hovertemplate=f"%{{x}}<br>{name} %{{y:.2f}}<extra></extra>")
    best = int(t["mean"].idxmax())
    fig.add_annotation(x=x.iloc[best], y=t["mean"].iloc[best], text=f"highest: {t['mean'].iloc[best]:.2f}",
                       showarrow=True, arrowhead=0, arrowwidth=0.8, arrowcolor=INK_2, ax=0, ay=-26,
                       font=dict(size=12, color=INK))
    fig.update_xaxes(title=xt)
    fig.update_yaxes(title=name)
    fig.update_layout(height=430, width=620, margin=dict(l=70, r=30, b=60))
    return _style(fig, title, ["band = 95% interval", "every point repeats the whole nested cross-validation"])


def plot_contributions(check: CheckResult) -> go.Figure:
    """The result of ``protein_contributions``: each protein alone, and the panel without it.

    Read more in [Learn: Check the signature](https://signatomics.elenastamatelou.com/learn/check-signature/).

    Parameters
    ----------
    check : CheckResult
        The result of ``protein_contributions``.

    Returns
    -------
    plotly.graph_objects.Figure
        The chart.

    Raises
    ------
    ValueError
        ``check`` is not the result of ``protein_contributions``.

    See Also
    --------
    - [`protein_contributions`][signatomics.signature.protein_contributions] : the result to draw

    Examples
    --------
    ```python
    from signatomics.signature import plot_contributions, protein_contributions
    plot_contributions(protein_contributions(result))
    ```
    """
    t = check.table
    if "alone" not in t.columns:
        raise ValueError("plot_contributions draws the result of protein_contributions.")
    t = t.iloc[::-1]
    name = "AUC" if check.metric == "auc" else "Spearman r"
    fig = go.Figure()
    for _, r in t.iterrows():                                  # a thin line joins each protein's two dots
        if np.isfinite(r["without"]):
            fig.add_shape(type="line", x0=r["alone"], x1=r["without"], y0=r["protein"], y1=r["protein"],
                          line=dict(color=FAINT, width=2), layer="below")
    fig.add_scatter(x=t["alone"], y=t["protein"], mode="markers", name="protein alone",
                    marker=dict(size=11, color=SERIES[1]),
                    hovertemplate=f"<b>%{{y}}</b><br>alone: {name} %{{x:.2f}}<extra></extra>")
    fig.add_scatter(x=t["without"], y=t["protein"], mode="markers", name="panel without the protein",
                    marker=dict(size=11, color=SERIES[0]),
                    hovertemplate=f"<b>%{{y}}</b><br>without it: {name} %{{x:.2f}}<extra></extra>")
    if hasattr(check, "full"):
        fig.add_vline(x=check.full, line=dict(color=INK_2, width=1, dash="dot"),
                      annotation_text="full panel", annotation_position="top",
                      annotation_font=dict(size=11, color=INK_2))
    fig.update_xaxes(title=name)
    fig.update_layout(height=max(320, 30 * len(t) + 200), width=620, margin=dict(l=90, r=30, b=60))
    fig = _style(fig, "What each protein adds", ["dotted = the full panel"])
    fig.update_yaxes(showgrid=False, ticks="", tickfont=dict(size=12, color=INK))
    return fig


def _swarm(x: np.ndarray, width: float = 0.38, bins: int = 60) -> np.ndarray:
    """Vertical offsets that spread dots with similar x values (a beeswarm)."""
    off = np.zeros(len(x))
    if len(x) == 0 or np.ptp(x) == 0:
        return off
    b = np.floor((x - x.min()) / np.ptp(x) * (bins - 1)).astype(int)
    crowd = max(np.bincount(b).max(), 1)
    step = min(0.07, 2 * width / crowd)
    for k in np.unique(b):
        idx = np.flatnonzero(b == k)
        for j, r in enumerate(idx):
            off[r] = ((j + 1) // 2) * step * (1 if j % 2 else -1)
    return off


def plot_shap(shap: ShapResult, *, max_display: int = 12, only_signature: bool = True) -> go.Figure:
    """The result of ``explain_signature``: one row per protein, one dot per person (a beeswarm).

    Right of the line pushes the prediction towards the positive class (or a higher value); the
    colour is the protein level, from low to high.

    Read more in [Learn: Find a signature](https://signatomics.elenastamatelou.com/learn/find-signature/).

    Parameters
    ----------
    shap : ShapResult
        The result of ``explain_signature``.
    max_display : int
        The number of rows shown.
    only_signature : bool
        Show only the signature proteins. ``False`` adds every protein chosen in at least one fold.

    Returns
    -------
    plotly.graph_objects.Figure
        The chart.

    Raises
    ------
    ValueError
        The signature is empty.

    See Also
    --------
    - [`explain_signature`][signatomics.signature.explain_signature] : the result to draw

    Examples
    --------
    ```python
    from signatomics.signature import explain_signature, plot_shap
    plot_shap(explain_signature(result))
    ```
    """
    imp = shap.importance
    if only_signature:
        imp = imp[imp["in_signature"] | (imp["kind"] == "covariate")]
    imp = imp.head(max_display)
    if imp.empty:
        raise ValueError("No protein to show: the signature is empty.")
    feats = list(imp["feature"])[::-1]                   # bottom to top
    xs, ys, cs, texts = [], [], [], []
    for row, f in enumerate(feats):
        v = shap.values[f].to_numpy()
        d = shap.data[f].to_numpy(dtype=float)
        ok = ~np.isnan(d)
        rank = np.full(len(d), 0.5)
        if ok.sum() > 1:
            rank[ok] = (pd.Series(d[ok]).rank().to_numpy() - 1) / (ok.sum() - 1)
        xs.append(v)
        ys.append(row + _swarm(v))
        cs.append(rank)
        texts += [f"{s}<br>{f}: {dv:.2f}<br>SHAP {sv:+.3f}" for s, dv, sv in zip(shap.values.index, d, v)]
    labels = [f + (" (covariate)" if k == "covariate" else "") for f, k in
              zip(feats, imp.set_index("feature").loc[feats, "kind"])]
    fig = go.Figure(go.Scatter(
        x=np.concatenate(xs), y=np.concatenate(ys), mode="markers", text=texts,
        hovertemplate="%{text}<extra></extra>", showlegend=False,
        marker=dict(size=6, color=np.concatenate(cs), colorscale=[[0, UP], [0.5, SHAP_MID], [1, DOWN]],
                    cmin=0, cmax=1, opacity=0.85, line=dict(width=0),
                    colorbar=dict(title=dict(text="protein level", side="right", font=dict(size=12, color=INK)),
                                  tickvals=[0, 1], ticktext=["low", "high"], thickness=10, len=0.5,
                                  outlinewidth=0, tickfont=dict(size=12, color=INK_2), x=1.02))))
    fig.add_vline(x=0, line=dict(color=AXIS, width=1))
    height = 200 + 38 * len(feats)
    fig.update_layout(height=height, width=760, margin=dict(b=100))
    fig.update_yaxes(tickvals=list(range(len(feats))), ticktext=labels, range=[-0.6, len(feats) - 0.4],
                     showgrid=False)
    toward = shap.target if shap.target is not None else "a higher value"
    fig.update_xaxes(title=f"SHAP value ({shap.scale})")
    # the two ends of the x-axis in words, on a row under the axis title (never on top of it)
    if shap.reference is not None:
        left = shap.reference
    elif shap.task == "multiclass":
        left = "other classes"
    else:
        left, toward = "a lower value", "a higher value"
    for x, anchor, text in ((0, "left", f"← {left}"), (1, "right", f"{toward} →")):
        fig.add_annotation(xref="paper", yref="paper", x=x, y=0, xanchor=anchor, yanchor="top", yshift=-58,
                           text=text, showarrow=False, font=dict(size=12, color=INK_2))
    return _style(fig, "Which proteins drive the prediction",
                  [f"each dot = one person, explained by folds that left them out",
                   f"right = towards {toward}", "colour = protein level"])
