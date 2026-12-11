"""One panel per protein, the groups side by side: box plots, violins or split violins."""

from __future__ import annotations

import numpy as np
import pandas as pd
import plotly.graph_objects as go
from plotly.subplots import make_subplots

from ..olink.plots import SERIES, SURFACE, _rgba, _style
from ..stats._common import _fmt_p

KINDS = ("split", "violin", "box")


def _chosen(proteins, alpha: float, top: int):
    """Proteins as a list; from a compare_groups result (FDR < alpha) or a signature; FDR per protein."""
    fdr = {}
    table = getattr(proteins, "table", None)
    if isinstance(table, pd.DataFrame) and {"protein", "fdr"} <= set(table.columns):
        t = table.dropna(subset=["fdr"]).sort_values("p")
        fdr = dict(zip(t["protein"], t["fdr"]))
        names = t.loc[t["fdr"] < alpha, "protein"].tolist()[:top]
        if not names:
            raise ValueError(f"No protein with an FDR below {alpha:g}; pass proteins=[...] to choose.")
        return names, fdr
    signature = getattr(proteins, "signature", None)
    if signature is not None and not isinstance(proteins, (list, tuple, pd.Index)):
        return list(signature)[:top], fdr
    if isinstance(proteins, str):
        return [proteins], fdr
    return list(proteins), fdr


def plot_proteins(table: pd.DataFrame, group: str, proteins, *, kind: str = "split",
                  reference=None, points: bool = True, per_row: int = 4, alpha: float = 0.05,
                  top: int = 12, show_ids: bool = False) -> go.Figure:
    """A few proteins per group, one panel per protein: split violins, violins or box plots.

    Each group keeps the colour it has in every other chart. Every panel has its own NPX scale.

    Read more in [Learn: Compare groups](https://signatomics.elenastamatelou.com/learn/compare-groups/).

    Parameters
    ----------
    table : DataFrame
        The analysis table from ``to_wide``, or any table with ``proteins`` given.
    group : str
        The group column, e.g. ``"group"``.
    proteins : list of str, or a result
        Protein columns; a ``compare_groups`` result (its proteins with an FDR below ``alpha``, at
        most ``top``, with the FDR in each title); or a ``find_signature`` result (its signature).
    kind : str
        ``"split"``: one violin per protein, each half a group (two groups only). ``"violin"``: a
        whole violin per group, with a box for the median and quartiles. ``"box"``: box plots,
        whiskers to 1.5 times the box.
    reference : str, optional
        The group drawn first: the left half of a split violin.
    points : bool
        Show every sample as a dot.
    per_row : int
        Panels per row.
    alpha : float
        With a ``compare_groups`` result: the FDR cutoff for the proteins shown.
    top : int
        With a ``compare_groups`` result: the largest number of proteins shown.
    show_ids : bool
        Show sample IDs in the hover text.

    Returns
    -------
    plotly.graph_objects.Figure
        The chart.

    Raises
    ------
    KeyError
        ``group`` or a protein is not a column of the table.
    ValueError
        An unknown ``kind``; a split violin without exactly 2 groups; more groups than colours; or a ``reference`` that is not a value of ``group``.

    See Also
    --------
    - [`compare_groups`][signatomics.stats.compare_groups] : the test behind the chart
    - [`plot_pca`][signatomics.eda.plot_pca] : all proteins at once

    Examples
    --------
    ```python
    from signatomics.eda import plot_proteins
    plot_proteins(table, "group", result, reference="control")
    plot_proteins(table, "group", ["IL-17C", "OSM", "IL6"], kind="box")
    ```
    """
    if kind not in KINDS:
        raise ValueError(f"kind must be one of {', '.join(map(repr, KINDS))}")
    if group not in table.columns:
        raise KeyError(f"'{group}' is not a column of the table.")
    names, fdr = _chosen(proteins, alpha, top)
    missing = [p for p in names if p not in table.columns]
    if missing:
        raise KeyError(f"Not columns of the table: {', '.join(map(str, missing))}")
    df = table[table[group].notna()]
    levels = sorted(df[group].unique(), key=str)
    palette = {lv: SERIES[i % len(SERIES)] for i, lv in enumerate(levels)}   # as in every chart
    if reference is not None:
        if reference not in levels:
            raise ValueError(f"reference '{reference}' is not a value of '{group}'.")
        levels = [reference] + [lv for lv in levels if lv != reference]
    if kind == "split" and len(levels) != 2:
        raise ValueError(f"A split violin needs exactly 2 groups; '{group}' has {len(levels)}. "
                         "Use kind='violin' or kind='box'.")
    if len(levels) > len(SERIES):
        raise ValueError(f"'{group}' has {len(levels)} values; at most {len(SERIES)} colours.")

    cols = min(per_row, len(names))
    rows = int(np.ceil(len(names) / cols))
    titles = [f"<b>{p}</b>" + (f"<br><span style='font-size:11px'>FDR {_fmt_p(fdr[p])}</span>"
                                if p in fdr else "") for p in names]
    fig = make_subplots(rows=rows, cols=cols, subplot_titles=titles,
                        horizontal_spacing=0.25 / cols, vertical_spacing=0.3 / rows)
    ids = df.index.astype(str)
    for i, p in enumerate(names):
        r, c = i // cols + 1, i % cols + 1
        for gi, lv in enumerate(levels):
            m = (df[group] == lv).to_numpy()
            y = pd.to_numeric(df.loc[m, p], errors="coerce")
            colour = palette[lv]
            common = dict(y=y, name=str(lv), legendgroup=str(lv), showlegend=(i == 0),
                          customdata=ids[m] if show_ids else None,
                          hovertemplate=(f"{lv}<br>{p}: %{{y:.2f}}"
                                         + ("<br>sample: %{customdata}" if show_ids else "")
                                         + "<extra></extra>"),
                          marker=dict(color=colour, size=5, opacity=0.6),
                          line=dict(color=colour, width=1.5), fillcolor=_rgba(colour, 0.25))
            if kind == "box":
                fig.add_trace(go.Box(x=[str(lv)] * m.sum(), boxpoints="all" if points else "outliers",
                                     jitter=0.35, pointpos=0, width=0.5, **common), row=r, col=c)
            elif kind == "violin":
                fig.add_trace(go.Violin(x=[str(lv)] * m.sum(), points="all" if points else False,
                                        jitter=0.25, pointpos=0, width=0.8, spanmode="hard",
                                        box=dict(visible=True, width=0.15, fillcolor=SURFACE,
                                                 line=dict(color=colour, width=1)),
                                        meanline=dict(visible=False), **common), row=r, col=c)
            else:
                side = "negative" if gi == 0 else "positive"
                # light fill so the dots show through; box = median (thick line) and quartiles
                split = {**common, "fillcolor": _rgba(colour, 0.08),
                         "marker": dict(color=colour, size=5, opacity=0.75)}
                fig.add_trace(go.Violin(x=[p] * m.sum(), side=side, points="all" if points else False,
                                        pointpos=-0.45 if gi == 0 else 0.45, jitter=0.12, width=0.9,
                                        spanmode="hard", scalegroup=p,
                                        box=dict(visible=True, width=0.3, fillcolor="rgba(0,0,0,0)",
                                                 line=dict(color=colour, width=2.5)),
                                        meanline=dict(visible=False),
                                        **split), row=r, col=c)
        fig.update_yaxes(title="NPX" if c == 1 else None, row=r, col=c)
        fig.update_xaxes(showticklabels=(kind != "split"), row=r, col=c)
    if kind in ("violin", "split"):
        fig.update_layout(violinmode="overlay" if kind == "split" else "group", violingap=0.1)
    fig.update_annotations(font=dict(size=13), yshift=4)
    fig.update_layout(height=300 * rows + 150, width=max(420, 230 * cols + 100),
                      margin=dict(l=70, r=30, b=50))
    how = {"split": "one half per group; box = median and quartiles", "violin": "violin = the spread of the values; box = median and quartiles",
           "box": "box = median and quartiles; whiskers to 1.5 x the box"}[kind]
    n = ", ".join(f"{lv} {int((df[group] == lv).sum())}" for lv in levels)
    return _style(fig, f"NPX per {group}", [how, n, "dots = samples" if points else ""],
                  legend_title=group)
