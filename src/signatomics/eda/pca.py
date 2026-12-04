"""Principal component analysis (PCA) of the analysis table."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd
import plotly.graph_objects as go

from ..olink.plots import AXIS, FAINT, INK_2, SERIES, SURFACE, _style
from ..stats._common import _proteins

_CONTINUOUS = [[0, "#dfe6f5"], [0.5, "#7d93c9"], [1, "#2b4a9b"]]


@dataclass
class PCAResult:
    """Result of [`pca`][signatomics.eda.pca]: the numbers behind ``plot_pca``.

    Attributes
    ----------
    scores : DataFrame
        One row per sample, one column per component (``PC1``, ``PC2``, ...).
    loadings : DataFrame
        One row per protein, one column per component: its weight.
    explained : Series
        The share of the variation per component (0-1).
    proteins : list
        The proteins used.
    left_out : dict
        Proteins left out, with the reason.
    """

    scores: pd.DataFrame
    loadings: pd.DataFrame
    explained: pd.Series
    proteins: list
    left_out: dict

    def __repr__(self) -> str:
        shares = ", ".join(f"{k} {v:.0%}" for k, v in self.explained.head(3).items())
        return (f"PCA: {len(self.scores)} samples, {len(self.proteins)} proteins; "
                f"share of the variation: {shares}")


def pca(table: pd.DataFrame, *, proteins=None, n_components: int = 5, scale: bool = True,
        max_missing: float = 0.5) -> PCAResult:
    """A principal component analysis of all proteins: the numbers behind ``plot_pca``.

    A missing value is filled with the protein's median; proteins missing in more than
    ``max_missing`` of the samples, or with the same value everywhere, are left out. The sign of a
    component is set so that its heaviest protein weighs positive, so the same data always gives
    the same result.

    Read more in [Learn: Data exploration](https://signatomics.elenastamatelou.com/learn/explore/).

    Parameters
    ----------
    table : DataFrame
        The analysis table from ``to_wide``, or any table with ``proteins`` given.
    proteins : list of str, optional
        The protein columns. Default: from ``to_wide``.
    n_components : int
        The number of components.
    scale : bool
        Divide every protein by its standard deviation, so every protein counts the same. ``False``:
        proteins with a large spread weigh more.
    max_missing : float
        The largest share (0-1) of missing values a protein may have.

    Returns
    -------
    PCAResult
        The scores, loadings and explained variation.

    Raises
    ------
    ValueError
        Fewer than 3 samples or 2 proteins.

    See Also
    --------
    - [`plot_pca`][signatomics.eda.plot_pca] : draw the result

    Examples
    --------
    ```python
    from signatomics.eda import pca
    res = pca(table)
    res.explained
    ```
    """
    cols = _proteins(table, proteins, exclude=[])
    x = table[cols].apply(pd.to_numeric, errors="coerce")
    left_out = {}
    for c in x.columns[x.isna().mean() > max_missing]:
        left_out[c] = f"missing in more than {max_missing:.0%} of the samples"
    x = x.drop(columns=list(left_out))
    x = x.fillna(x.median())
    sd = x.std(ddof=1)
    for c in sd.index[~(sd > 0)]:
        left_out[c] = "the same value in every sample"
    x = x.loc[:, sd > 0]
    if x.shape[0] < 3 or x.shape[1] < 2:
        raise ValueError("A PCA needs at least 3 samples and 2 proteins.")
    z = x - x.mean()
    if scale:
        z = z / x.std(ddof=1)
    u, s, vt = np.linalg.svd(z.to_numpy(), full_matrices=False)
    k = min(n_components, len(s))
    # sign convention: the protein with the largest weight in a component weighs positive
    signs = np.sign(vt[np.arange(k), np.abs(vt[:k]).argmax(axis=1)])
    names = [f"PC{i + 1}" for i in range(k)]
    scores = pd.DataFrame(u[:, :k] * s[:k] * signs, index=table.index, columns=names)
    loadings = pd.DataFrame(vt[:k].T * signs, index=x.columns, columns=names)
    explained = pd.Series((s ** 2 / (s ** 2).sum())[:k], index=names)
    return PCAResult(scores, loadings, explained, list(x.columns), left_out)


def plot_pca(table: pd.DataFrame, color: str | None = None, *, components=(1, 2), proteins=None,
             scale: bool = True, loadings: int = 0, show_ids: bool = False) -> go.Figure:
    """A principal component analysis of all proteins: every sample as a dot on two components.

    The axis titles give the share of the variation each component holds. Missing values and
    left-out proteins are handled as in [`pca`][signatomics.eda.pca]; the subtitle counts them.

    Read more in [Learn: Data exploration](https://signatomics.elenastamatelou.com/learn/explore/).

    Parameters
    ----------
    table : DataFrame
        The analysis table from ``to_wide``, or any table with ``proteins`` given.
    color : str, optional
        A column to colour by, e.g. ``"group"`` or ``"age"``. Text, or numbers with at most 8 values:
        one colour per value; other numbers: a colour scale. Samples without a value are hollow grey
        dots.
    components : tuple of int
        The two components to draw, e.g. ``(1, 3)``.
    proteins : list of str, optional
        The protein columns. Default: from ``to_wide``.
    scale : bool
        Divide every protein by its standard deviation, so every protein counts the same.
    loadings : int
        Draw this many proteins with the largest weight on the two components as arrows (a biplot).
        An arrow points where samples with a high level of that protein lie.
    show_ids : bool
        Show sample IDs in the hover text.

    Returns
    -------
    plotly.graph_objects.Figure
        The chart.

    Raises
    ------
    KeyError
        ``color`` is not a column of the table.
    ValueError
        ``color`` has more values than there are colours.

    See Also
    --------
    - [`pca`][signatomics.eda.pca] : the numbers behind the chart
    - [`plot_proteins`][signatomics.eda.plot_proteins] : the levels of single proteins

    Examples
    --------
    ```python
    from signatomics.eda import plot_pca
    plot_pca(table, "sex", loadings=4)
    ```
    """
    a, b = components
    res = pca(table, proteins=proteins, n_components=max(a, b), scale=scale)
    pa, pb = f"PC{a}", f"PC{b}"
    pts = res.scores[[pa, pb]]
    ids = pts.index.astype(str)
    fig = go.Figure()

    def hover(extra=""):
        return (f"{pa} %{{x:.1f}}, {pb} %{{y:.1f}}" + extra
                + ("<br>sample: %{customdata}" if show_ids else "") + "<extra></extra>")

    legend_title = None
    if color is None:
        fig.add_scatter(x=pts[pa], y=pts[pb], mode="markers", name="samples", showlegend=False,
                        marker=dict(size=9, color=SERIES[0], opacity=0.8, line=dict(color=SURFACE, width=1)),
                        customdata=ids if show_ids else None, hovertemplate=hover())
    else:
        if color not in table.columns:
            raise KeyError(f"'{color}' is not a column of the table.")
        values = table[color]
        numeric = pd.api.types.is_numeric_dtype(values) and values.nunique() > 8
        if numeric:
            ok = values.notna()
            fig.add_scatter(x=pts.loc[ok, pa], y=pts.loc[ok, pb], mode="markers", name=color,
                            showlegend=False,
                            marker=dict(size=9, color=values[ok], colorscale=_CONTINUOUS,
                                        line=dict(color=AXIS, width=0.6),
                                        colorbar=dict(title=dict(text=color, side="right"),
                                                      thickness=12, len=0.6, outlinewidth=0)),
                            customdata=ids[ok.to_numpy()] if show_ids else None,
                            hovertemplate=hover(f"<br>{color}: %{{marker.color:.3g}}"))
        else:
            legend_title = color
            levels = sorted(values.dropna().unique(), key=str)
            if len(levels) > len(SERIES):
                raise ValueError(f"'{color}' has {len(levels)} values; at most {len(SERIES)} colours.")
            for i, lv in enumerate(levels):
                m = (values == lv).to_numpy()
                fig.add_scatter(x=pts.loc[m, pa], y=pts.loc[m, pb], mode="markers", name=str(lv),
                                marker=dict(size=9, color=SERIES[i], opacity=0.85,
                                            line=dict(color=SURFACE, width=1)),
                                customdata=ids[m] if show_ids else None,
                                hovertemplate=hover(f"<br>{color}: {lv}"))
        missing = values.isna().to_numpy()
        if missing.any():
            fig.add_scatter(x=pts.loc[missing, pa], y=pts.loc[missing, pb], mode="markers",
                            name="no information",
                            marker=dict(size=8, color="rgba(0,0,0,0)", line=dict(color=INK_2, width=1)),
                            customdata=ids[missing] if show_ids else None,
                            hovertemplate=hover("<br>no information"))

    if loadings:
        lo = res.loadings[[pa, pb]]
        top = np.hypot(lo[pa], lo[pb]).sort_values(ascending=False).index[:loadings]
        reach = 0.9 * np.abs(pts).max().min() / np.hypot(lo.loc[top, pa], lo.loc[top, pb]).max()
        # labels at the arrow tips, moved up or down (in pixels) where they would overlap
        span_x = float(np.ptp(pts[pa])) or 1.0
        span_y = float(np.ptp(pts[pb])) or 1.0
        placed = []                                   # (x pixel, y pixel) of the labels so far
        tips = sorted(((lo.loc[p, pa] * reach, lo.loc[p, pb] * reach, p) for p in top),
                      key=lambda t: -t[1])
        pix = [(x1 / span_x * 580, y1 / span_y * 400) for x1, y1, _ in tips]
        for (x1, y1, p), (px, py) in zip(tips, pix):
            fig.add_annotation(x=x1, y=y1, ax=0, ay=0, xref="x", yref="y", axref="x", ayref="y",
                               showarrow=True, arrowhead=2, arrowsize=1, arrowwidth=1.2,
                               arrowcolor=INK_2, text="")
            # arrows close together: their labels line up beside the outermost tip, clear of the arrows
            near = [qx for qx, qy in pix if abs(qx - px) < 70 and abs(qy - py) < 70]
            xshift = (max(near) - px + 6) if x1 >= 0 else (min(near) - px - 6)
            shift = 0
            while any(abs(px + xshift - qx) < 70 and abs(py + shift - qy) < 14 for qx, qy in placed):
                shift -= 14 if y1 >= 0 else -14
            placed.append((px + xshift, py + shift))
            fig.add_annotation(x=x1, y=y1, text=str(p), showarrow=False, yshift=shift, xshift=xshift,
                               font=dict(size=11, color=INK_2),
                               xanchor="left" if x1 >= 0 else "right", yanchor="bottom" if y1 >= 0 else "top")

    fig.add_hline(y=0, line=dict(color=FAINT, width=1))
    fig.add_vline(x=0, line=dict(color=FAINT, width=1))
    fig.update_xaxes(title=f"{pa} ({res.explained[pa]:.0%} of the variation)", zeroline=False)
    fig.update_yaxes(title=f"{pb} ({res.explained[pb]:.0%})", zeroline=False)
    fig.update_layout(height=560, width=680, margin=dict(l=70, r=30, b=60))
    subtitle = [f"{len(pts)} samples, {len(res.proteins)} proteins",
                "each protein scaled to the same spread" if scale else "proteins not scaled",
                f"arrows: the {loadings} proteins with the largest weight" if loadings else ""]
    if res.left_out:
        subtitle.append(f"{len(res.left_out)} proteins left out (see pca(...).left_out)")
    return _style(fig, "Principal component analysis (PCA)" + (f" by {color}" if color else ""),
                  subtitle, legend_title=legend_title)
