"""Charts for the statistics results, in the same style as every signatomics chart."""

from __future__ import annotations

import numpy as np
import plotly.graph_objects as go
from plotly.subplots import make_subplots

from ..olink.plots import AXIS, DOWN, FAINT, INK, INK_2, SURFACE, UP, _style
from ._common import StatsResult

_AXIS_TITLE = {"difference": "difference in NPX (log2 fold change)",
               "slope": "slope (NPX per group step)", "r": "correlation (r)"}


def _effect(t):
    return next((c for c in ("difference", "slope", "r") if c in t.columns), None)


def _volcano_panel(fig, t, effect, alpha, labels, row=None, col=None):
    """One volcano: grey for the rest, navy = higher, crimson = lower, the strongest named.

    Returns the number of proteins that pass the FDR."""
    at = dict(row=row, col=col) if row else {}
    t = t.dropna(subset=[effect, "p"]).copy()
    t["_y"] = -np.log10(t["p"].clip(lower=1e-300))
    hit = t["fdr"] < alpha
    hover = (f"<b>%{{customdata[0]}}</b><br>{effect} %{{x:+.2f}} "
             "(%{customdata[1]:+.2f} to %{customdata[2]:+.2f})"
             "<br>p %{customdata[3]:.2g}<br>FDR %{customdata[4]:.2g}<extra></extra>")
    groups = ((~hit, f"FDR {alpha:g} or more", FAINT, 6, 0),
              (hit & (t[effect] > 0), f"higher (FDR below {alpha:g})", UP, 10, 1.2),
              (hit & (t[effect] < 0), f"lower (FDR below {alpha:g})", DOWN, 10, 1.2))
    for mask, name, colour, size, edge in groups:
        part = t[mask]
        if part.empty:
            continue
        fig.add_scatter(
            x=part[effect], y=part["_y"], mode="markers", name=name, showlegend=False,
            marker=dict(size=size, color=colour, line=dict(color=SURFACE, width=edge)),
            customdata=np.column_stack([part["protein"].astype(str), part["ci_low"], part["ci_high"],
                                        part["p"], part["fdr"]]),
            hovertemplate=hover, **at)
    # the zero line and the FDR line: at the p-value of the weakest protein that passed
    fig.add_vline(x=0, line=dict(color=AXIS, width=1), **at)
    if hit.any():
        fig.add_hline(y=t.loc[hit, "_y"].min(), line=dict(color=INK_2, width=1, dash="dot"),
                      annotation_text=f"on or above: FDR < {alpha:g}", annotation_position="top left",
                      annotation_font=dict(size=11, color=INK_2), **at)
    # the strongest findings named, with a short leader line pointing to the middle
    for i, (_, r) in enumerate(t[hit].sort_values("p").head(labels).iterrows()):
        right = r[effect] > 0
        fig.add_annotation(x=r[effect], y=r["_y"], text=str(r["protein"]), showarrow=True, arrowhead=0,
                           arrowwidth=0.8, arrowcolor=INK_2, ax=-44 if right else 44, ay=-12 + 10 * (i % 3),
                           font=dict(size=12, color=INK), **at)
    return int(hit.sum()), float(np.nanmax(np.abs(t[effect]))) if len(t) else 1.0


def _symmetric(lim):
    lim = lim * 1.12 if lim > 0 else 1.0
    return [-lim, lim]


def plot_volcano(result: StatsResult, *, alpha: float = 0.05, labels: int = 10) -> go.Figure:
    """Every protein of a result at once: the effect (x) against how certain it is (y, -log10 p).

    For two groups x is the difference (log2 fold change), for a trend the slope, for a correlation
    r. Proteins with an FDR below ``alpha`` are coloured (navy higher, crimson lower), and the
    strongest ``labels`` of them are named. The dotted line lies at the weakest protein with an FDR
    below ``alpha``: every protein on or above it passed.

    Read more in [Learn: Compare groups](https://signatomics.elenastamatelou.com/learn/compare-groups/).

    Parameters
    ----------
    result : StatsResult
        From ``compare_groups`` (two groups, or ``ordered=True``) or ``correlate``.
    alpha : float
        The FDR cutoff.
    labels : int
        The number of proteins named.

    Returns
    -------
    plotly.graph_objects.Figure
        The chart.

    Raises
    ------
    ValueError
        The result has no table, or no effect per protein (three or more unordered groups).

    See Also
    --------
    - [`compare_groups`][signatomics.stats.compare_groups] : a result to draw
    - [`correlate`][signatomics.stats.correlate] : a result to draw
    - [`plot_volcano_pair`][signatomics.stats.plot_volcano_pair] : two results side by side

    Examples
    --------
    ```python
    from signatomics.stats import compare_groups, plot_volcano
    plot_volcano(compare_groups(table, "group", reference="control"))
    ```
    """
    t = result.table
    if t is None or t.empty:
        raise ValueError("The result has no table to plot.")
    effect = _effect(t)
    if effect is None:
        raise ValueError("A volcano plot needs an effect per protein: compare two groups, test a "
                         "trend (ordered=True), or correlate.")
    fig = go.Figure()
    n_hit, lim = _volcano_panel(fig, t, effect, alpha, labels)
    fig.update_xaxes(title=_AXIS_TITLE[effect], range=_symmetric(lim))
    fig.update_yaxes(title="−log10 p", rangemode="tozero")
    fig.update_layout(height=480, width=720, margin=dict(l=70, r=30, b=60))
    return _style(fig, f"Volcano plot of the {result.title[0].lower() + result.title[1:]}",
                  [f"{len(t)} proteins", f"{n_hit} with FDR below {alpha:g}",
                   "navy = higher, crimson = lower" if n_hit else "", "hover a dot for its numbers"])


def plot_volcano_pair(unadjusted: StatsResult, adjusted: StatsResult, *, alpha: float = 0.05,
                      labels: int = 6) -> go.Figure:
    """Two volcano plots side by side on the same axes: unadjusted (left) and adjusted (right).

    Both results come from ``compare_groups`` on the same groups, the second with
    ``covariates=[...]``. A protein that keeps its place in the right-hand plot does not owe its
    difference to the covariates. Colours and the dotted line as in
    [`plot_volcano`][signatomics.stats.plot_volcano].

    Read more in [Learn: Compare groups](https://signatomics.elenastamatelou.com/learn/compare-groups/).

    Parameters
    ----------
    unadjusted : StatsResult
        The result without covariates.
    adjusted : StatsResult
        The same comparison with ``covariates``.
    alpha : float
        The FDR cutoff.
    labels : int
        The number of proteins named in each panel.

    Returns
    -------
    plotly.graph_objects.Figure
        The chart.

    Raises
    ------
    ValueError
        A result has no table; no effect per protein; or the two results answer different
        questions.

    See Also
    --------
    - [`plot_volcano`][signatomics.stats.plot_volcano] : one result

    Examples
    --------
    ```python
    from signatomics.stats import plot_volcano_pair
    plot_volcano_pair(result, adjusted)
    ```
    """
    tables = []
    for res in (unadjusted, adjusted):
        if res.table is None or res.table.empty:
            raise ValueError("A result has no table to plot.")
        tables.append(res.table)
    effects = [_effect(t) for t in tables]
    if None in effects:
        raise ValueError("A volcano plot needs an effect per protein: compare two groups or "
                         "test a trend (ordered=True).")
    if effects[0] != effects[1]:
        raise ValueError("Both results must answer the same question (the same groups and test).")
    effect = effects[0]
    fig = make_subplots(rows=1, cols=2, shared_yaxes=True, horizontal_spacing=0.05,
                        subplot_titles=("Unadjusted", "Adjusted"))
    n_hit, lims = [], []
    for col, t in enumerate(tables, start=1):
        n, lim = _volcano_panel(fig, t, effect, alpha, labels, row=1, col=col)
        n_hit.append(n)
        lims.append(lim)
        fig.update_xaxes(title=_AXIS_TITLE[effect], row=1, col=col)
    fig.update_xaxes(range=_symmetric(max(lims)))
    fig.update_yaxes(title="−log10 p", rangemode="tozero", row=1, col=1)
    fig.update_layout(height=480, width=980, margin=dict(l=70, r=30, b=60))
    fig.for_each_annotation(lambda a: a.update(font=dict(size=13, color=INK))
                            if a.text in ("Unadjusted", "Adjusted") else None)
    return _style(fig, "Volcano plots before and after adjustment",
                  [f"FDR below {alpha:g}: {n_hit[0]} unadjusted, {n_hit[1]} adjusted",
                   "navy = higher, crimson = lower", "hover a dot for its numbers"])
