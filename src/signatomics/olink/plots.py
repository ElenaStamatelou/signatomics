"""Quality charts for Olink data (Plotly).

Built on the standard long table from ``read_npx``: detection limits (LOD, also per plate) are
already inside, so no separate LOD tables have to be merged by hand. Every function returns a
Plotly figure — interactive in a notebook, ``fig.write_image("x.png")`` for a static file.

Colours: a colour-blind-checked palette in a fixed order (never cycled); identity is never
carried by colour alone (legends, hollow vs filled markers, labels). Sample IDs appear in hover
text only with ``show_ids=True``.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import plotly.graph_objects as go
from plotly.subplots import make_subplots

from .qc import (_below_lod_by_group, _control_masks, _protein_col, _sample_qc_table, _value_col,
                 qc_report)

# The signatomics style (Elena chose it on 19 Nov 2026): the website's colours and font.
# Categorical palette in a fixed order (never cycled), colour-blind-checked; in scatter and strip
# charts only the first three are used together, and those stay distinguishable for every pair.
SERIES = ["#2b4a9b", "#b4610d", "#1b8a6b", "#b0344f", "#7a5aa6", "#5b8fd9", "#d18a2f", "#6b6b73"]
UP, DOWN = "#2b4a9b", "#b0344f"          # higher / lower (a finding); also the main and the alert colour
FAINT = "#c9c9d1"                         # everything that is not a finding
CRITICAL = "#b0344f"
INK, INK_2, MUTED = "#1d1d1f", "#6b6b73", "#9a9aa3"
GRID, AXIS, SURFACE = "#ececf1", "#b9bbc2", "#ffffff"
FONT = "'Public Sans', system-ui, -apple-system, 'Segoe UI', sans-serif"   # the website's font first


def _rgba(hex_colour: str, alpha: float) -> str:
    h = hex_colour.lstrip("#")
    return f"rgba({int(h[0:2], 16)},{int(h[2:4], 16)},{int(h[4:6], 16)},{alpha})"


def _style(fig: go.Figure, title: str, subtitle=None, legend_title: str | None = None) -> go.Figure:
    """The one style of every chart.

    title: what is shown, in plain words (Olink's terms: protein, bridge samples, LOD).
    subtitle: how to read it; a list of short parts, joined with " · ".
    The legend sits above the plot, under the subtitle, in every chart. Light gridlines, no frame:
    only a baseline under the plot. The website removes the title and keeps the rest.
    """
    if isinstance(subtitle, (list, tuple)):
        subtitle = " · ".join(s for s in subtitle if s)
    text = title + (f"<br><sup style='color:{INK_2}'>{subtitle}</sup>" if subtitle else "")
    height = fig.layout.height or 450
    # title, subtitle and legend at fixed pixels from the top: the same in every chart
    fig.update_layout(
        title=dict(text=text, x=0.01, xanchor="left", yref="container", y=1 - 16 / height,
                   yanchor="top", font=dict(size=17, color=INK)),
        font=dict(family=FONT, size=13, color=INK_2),
        plot_bgcolor=SURFACE, paper_bgcolor=SURFACE,
        hoverlabel=dict(bgcolor="white", bordercolor=FAINT, font=dict(family=FONT, color=INK)),
        legend=dict(orientation="h", yref="container", y=1 - 72 / height, yanchor="top",
                    xanchor="left", x=0, font=dict(size=12, color=INK_2),
                    title=dict(text=f"{legend_title}: " if legend_title else "", font=dict(size=12, color=INK))),
        margin=dict(t=140),
    )
    axis = dict(gridcolor=GRID, zeroline=False, ticks="outside", ticklen=4, tickcolor=GRID,
                tickfont=dict(size=12, color=INK_2), title_font=dict(size=13, color=INK), automargin=True)
    fig.update_xaxes(showline=True, linecolor=AXIS, **axis)
    fig.update_yaxes(showline=False, **axis)
    return fig


def _samples_only(npx: pd.DataFrame) -> pd.DataFrame:
    ctrl_samples, ctrl_assays = _control_masks(npx)
    return npx[~(ctrl_samples | ctrl_assays)]


def _group_colors(values, max_groups: int = 3) -> dict:
    values = [v for v in pd.unique(pd.Series(values).dropna())]
    if len(values) > max_groups:
        raise ValueError(
            f"{len(values)} groups found; colours stay distinguishable for at most {max_groups} "
            f"groups in this chart. Combine groups or plot a subset.")
    return {v: SERIES[i] for i, v in enumerate(sorted(values, key=str))}


# ------------------------------------------------------------------------------------------
# 1. Share below the detection limit, per protein
# ------------------------------------------------------------------------------------------

def plot_below_lod(npx: pd.DataFrame, *, group: str | None = None, samples=None, on=None,
                   max_below_lod: float | None = None, only_with_below: bool = True) -> go.Figure:
    """Horizontal bars: the share of measurements below the detection limit (LOD), per protein.

    Read more in [Learn: Quality control](https://signatomics.elenastamatelou.com/learn/quality-control/).

    Parameters
    ----------
    npx : DataFrame
        Table with a ``LOD`` column.
    group : str, optional
        One bar per group (at most 3). Proteins are sorted by the difference between groups, so a
        protein detectable in one group and not in another is at the top.
    samples : path or DataFrame, optional
        Your sample information, when ``group`` is a column there (as in ``qc_report``).
    on : str, optional
        With ``samples``: the column that holds the same IDs as ``SampleID``.
    max_below_lod : float, optional
        Draws a threshold line. Proteins above it are crimson: these are the ones
        ``apply_qc(max_below_lod=...)`` would remove.
    only_with_below : bool
        Show only proteins with at least one value below the LOD.

    Returns
    -------
    plotly.graph_objects.Figure
        The chart.

    Raises
    ------
    ValueError
        No ``LOD`` column, or more than 3 groups.

    See Also
    --------
    - [`qc_report`][signatomics.olink.qc_report] : the numbers behind the chart

    Examples
    --------
    ```python
    so.plot_below_lod(data, group="group", samples=so.example_sample_file(), on="sample_id")
    ```
    """
    if group is not None:
        from .qc import _with_groups
        return _plot_below_lod_by_group(_with_groups(npx, samples, on), group, only_with_below)
    rep = qc_report(npx, verbose=False)
    if rep.proteins is None:
        raise ValueError("No LOD column: the share below the detection limit cannot be computed.")
    p = rep.proteins.copy()
    label = "Assay" if "Assay" in p.columns else _protein_col(npx)
    p["pct"] = p["below_lod"] * 100
    never = int((p["pct"] == 0).sum())
    if only_with_below:
        p = p[p["pct"] > 0]
    p = p.sort_values("pct")

    fig = go.Figure()
    if max_below_lod is None:
        fig.add_bar(x=p["pct"], y=p[label].astype(str), orientation="h", name="proteins",
                    showlegend=False, marker=dict(color=UP, line=dict(width=0)),
                    text=[f"{v:.0f}%" for v in p["pct"]], textposition="outside", cliponaxis=False,
                    textfont=dict(size=11, color=INK_2),
                    hovertemplate="<b>%{y}</b><br>%{x:.1f}% below LOD<extra></extra>")
    else:
        removed = p["pct"] > max_below_lod * 100
        for flag, name, colour in [(False, f"kept (≤ {max_below_lod:.0%} below LOD)", FAINT),
                                   (True, f"removed by apply_qc (> {max_below_lod:.0%})", DOWN)]:
            sub = p[removed == flag]
            fig.add_bar(x=sub["pct"], y=sub[label].astype(str), orientation="h", name=name,
                        marker=dict(color=colour, line=dict(width=0)),
                        text=[f"{v:.0f}%" for v in sub["pct"]], textposition="outside", cliponaxis=False,
                        textfont=dict(size=11, color=INK_2),
                        hovertemplate="<b>%{y}</b><br>%{x:.1f}% below LOD<extra></extra>")
        fig.add_vline(x=max_below_lod * 100, line=dict(dash="dot", color=INK_2, width=1),
                      annotation_text=f"apply_qc limit: {max_below_lod:.0%}", annotation_position="top",
                      annotation_font=dict(size=11, color=INK_2))
    subtitle = [f"{len(p)} proteins shown",
                f"the other {never} are never below the LOD" if only_with_below and never else ""]
    fig.update_layout(barmode="overlay", height=max(340, 22 * len(p) + 190), width=780,
                      margin=dict(l=120, r=40, b=60), bargap=0.45,
                      yaxis=dict(categoryorder="array", categoryarray=p[label].astype(str).tolist()))
    fig.update_xaxes(title="measurements below the LOD (%)", range=[0, 108])
    fig = _style(fig, "Measurements below the detection limit (LOD) per protein", subtitle)
    fig.update_yaxes(showgrid=False, ticks="", tickfont=dict(size=12, color=INK))
    return fig


def _plot_below_lod_by_group(npx: pd.DataFrame, group: str, only_with_below: bool) -> go.Figure:
    t = _below_lod_by_group(npx, group)
    groups = [c for c in t.columns if c != "difference"]
    colors = _group_colors(groups)
    if only_with_below:
        t = t[t[groups].max(axis=1) > 0]
    t = t.sort_values("difference")                      # largest difference at the top
    fig = go.Figure()
    for g in sorted(groups, key=str):
        fig.add_bar(x=t[g] * 100, y=t.index.astype(str), orientation="h", name=str(g),
                    marker=dict(color=colors[g], line=dict(width=0)),
                    customdata=t["difference"] * 100,
                    hovertemplate=f"<b>%{{y}}</b><br>{g}: %{{x:.0f}}% below LOD"
                                  "<br>difference between groups: %{customdata:.0f} points<extra></extra>")
    fig.update_layout(barmode="group", height=max(380, 30 * len(t) + 190), width=800,
                      margin=dict(l=120, r=30, b=60), bargap=0.35, bargroupgap=0.08)
    fig.update_xaxes(title="measurements below the LOD (%)", range=[0, 102])
    fig = _style(fig, f"Measurements below the detection limit (LOD) per protein and {group}",
                 ["largest difference between groups at the top"], legend_title=group)
    fig.update_yaxes(showgrid=False, ticks="", tickfont=dict(size=12, color=INK))
    return fig


# ------------------------------------------------------------------------------------------
# 2. NPX per protein, by group, with the detection limit
# ------------------------------------------------------------------------------------------

def plot_npx_strip(npx: pd.DataFrame, *, group: str | None = None, samples=None, on=None,
                   proteins=None, per_row: int = 48, order: str = "median", show_ids: bool = False,
                   max_proteins: int = 96, max_below_lod: float | None = 0.75) -> go.Figure:
    """Every measurement as a dot, per protein, with groups side by side and the LOD as a short crimson line.

    The dots of a protein lie on one vertical line, half transparent, so the chart stays narrow for
    many proteins. Values below the LOD are drawn hollow. Long protein lists are split into rows of
    ``per_row``.

    Read more in [Learn: Quality control](https://signatomics.elenastamatelou.com/learn/quality-control/).

    Parameters
    ----------
    npx : DataFrame
        Table from ``read_npx``, with a ``LOD`` column.
    group : str, optional
        Colour by this column of your sample information (at most 3 groups).
    samples : path or DataFrame, optional
        Your sample information, when ``group`` is a column there (as in ``qc_report``).
    on : str, optional
        With ``samples``: the column that holds the same IDs as ``SampleID``.
    proteins : list of str, optional
        Protein names to show. Default: all proteins; above ``max_proteins`` proteins, the 48 with
        the most values below the LOD (the subtitle says so).
    per_row : int
        Proteins per row.
    order : str
        ``"median"`` (highest median NPX first), ``"name"`` (alphabetical) or ``"below_lod"``
        (most values below the LOD first).
    show_ids : bool
        Show sample IDs in the hover text.
    max_proteins : int
        Above this many proteins, a selection is shown unless ``proteins`` is given.
    max_below_lod : float, optional
        Proteins below the LOD in more than this share of the measurements get a light crimson band
        and a crimson name. ``None`` turns this off. Every protein's share is in the hover text of
        its LOD line.

    Returns
    -------
    plotly.graph_objects.Figure
        The chart.

    Raises
    ------
    ValueError
        No protein left to plot, or more than 3 groups.

    See Also
    --------
    - [`qc_report`][signatomics.olink.qc_report] : the numbers behind the chart

    Examples
    --------
    ```python
    so.plot_npx_strip(plate1, group="group", samples=so.example_sample_file(), on="sample_id")
    ```
    """
    from .qc import _with_groups
    df = _samples_only(_with_groups(npx, samples, on))
    value = _value_col(df)
    label = "Assay" if "Assay" in df.columns else _protein_col(df)
    if proteins is not None:
        df = df[df[label].isin(proteins)]
    has_lod = "LOD" in df.columns
    df = df.assign(_below=(df[value] < df["LOD"]) if has_lod else False)
    note = ""
    n_all = df[label].nunique()
    if proteins is None and n_all > max_proteins:
        share = df.groupby(label)["_below"].mean() if has_lod else df.groupby(label)[value].median()
        keep = share.sort_values(ascending=not has_lod).index[:48]
        df = df[df[label].isin(keep)]
        note = (f"48 of {n_all} proteins: " + ("the most values below the LOD" if has_lod
                                               else "the lowest medians")
                + "; choose others with proteins=[...]")
    if order == "below_lod" and has_lod:
        names = df.groupby(label)["_below"].mean().sort_values(ascending=False).index.tolist()
    elif order == "median":
        names = df.groupby(label)[value].median().sort_values(ascending=False).index.astype(str).tolist()
    else:
        names = sorted(df[label].dropna().unique(), key=str)
    if not names:
        raise ValueError("No proteins to plot.")

    share_below = df.groupby(label)["_below"].mean() if has_lod else pd.Series(dtype=float)
    flagged = (set(share_below[share_below > max_below_lod].index.astype(str))
               if has_lod and max_below_lod is not None else set())
    groups = [None] if group is None else sorted(df[group].dropna().unique(), key=str)
    colors = {None: SERIES[0]} if group is None else _group_colors(df[group])
    width = 0.8 / len(groups)
    n_rows = int(np.ceil(len(names) / per_row))
    size = int(np.ceil(len(names) / n_rows))            # spread proteins evenly over the rows
    rows = [names[i:i + size] for i in range(0, len(names), size)]

    fig = make_subplots(rows=len(rows), cols=1, vertical_spacing=0.16 / max(len(rows), 1))
    for r, chunk in enumerate(rows, start=1):
        pos = {p: i for i, p in enumerate(chunk)}
        sub = df[df[label].isin(chunk)]
        for gi, g in enumerate(groups):
            gsub = sub if g is None else sub[sub[group] == g]
            offset = (gi - (len(groups) - 1) / 2) * width
            x = gsub[label].map(pos) + offset                    # stacked on one line
            for below in (False, True):
                part = gsub[gsub["_below"] == below]
                if part.empty:
                    continue
                xs = x[part.index]
                name = ("all samples" if g is None else str(g)) + (" (below LOD)" if below else "")
                # hover data: the protein name only (and the sample ID with show_ids), to keep it small
                first = "%{customdata[0]}" if show_ids else "%{customdata}"
                hover = (f"<b>{first}</b><br>{value}: %{{y:.2f}}"
                         + ("" if g is None else f"<br>{group}: {g}")
                         + ("<br>below LOD" if below else "")
                         + ("<br>sample: %{customdata[1]}" if show_ids else "") + "<extra></extra>")
                custom = (np.column_stack([part[label].astype(str), part["SampleID"].astype(str)])
                          if show_ids else part[label].astype(str).to_numpy())
                fig.add_scatter(
                    x=xs, y=part[value], mode="markers", name=name, legendgroup=name,
                    showlegend=(r == 1), customdata=custom, hovertemplate=hover,
                    marker=dict(size=5, color=colors[g] if not below else "rgba(0,0,0,0)",
                                line=dict(color=colors[g], width=1), opacity=0.4),
                    row=r, col=1)
        if has_lod:
            for p in chunk:
                if str(p) in flagged:
                    fig.add_vrect(x0=pos[p] - 0.45, x1=pos[p] + 0.45, fillcolor=_rgba(CRITICAL, 0.08),
                                  line_width=0, layer="below", row=r, col=1)
            lod = sub.groupby(label)["LOD"].agg(["median", "min", "max"]).reindex(chunk)
            pct = (share_below.reindex(chunk) * 100).to_numpy()
            fig.add_scatter(
                x=[pos[p] for p in chunk], y=lod["median"], mode="markers",
                name="detection limit (LOD)", legendgroup="lod", showlegend=(r == 1),
                marker=dict(symbol="line-ew", size=8, color=CRITICAL,          # a short dash
                            line=dict(color=CRITICAL, width=3)),
                customdata=np.column_stack([chunk, lod["min"], lod["max"], pct]),
                hovertemplate="<b>%{customdata[0]}</b><br>LOD %{y:.2f}"
                              "<br>(per plate %{customdata[1]:.2f} – %{customdata[2]:.2f})"
                              "<br>%{customdata[3]:.0f}% of the values below the LOD<extra></extra>",
                row=r, col=1)
        ticks = [f"<span style='color:{CRITICAL}'>{p}</span>" if str(p) in flagged else str(p) for p in chunk]
        fig.update_xaxes(tickvals=list(range(len(chunk))), ticktext=ticks, tickangle=-60,
                         range=[-0.6, len(chunk) - 0.4], row=r, col=1, showgrid=False)
        fig.update_yaxes(title=value, row=r, col=1)

    subtitle = (["crimson line = detection limit (LOD)", "hollow dots = below the LOD"] if has_lod
                else ["no LOD in the data"]) + ([note] if note else [])
    if flagged:
        subtitle.append(f"shaded = below the LOD in more than {max_below_lod:.0%} of the values")
    step = 14 + 8 * len(groups)                                    # pixels per protein
    fig.update_layout(height=380 * len(rows) + 90, width=max(700, step * min(per_row, len(names)) + 160),
                      margin=dict(l=70, r=30, t=120, b=90))
    return _style(fig, f"{value} per protein" + (f" and {group}" if group else ""), subtitle,
                  legend_title=group)


# ------------------------------------------------------------------------------------------
# 3. Groups per plate
# ------------------------------------------------------------------------------------------

def plot_group_by_plate(npx: pd.DataFrame, group: str, *, samples=None, on=None) -> go.Figure:
    """Stacked bars: how many samples of each group were measured on each plate.

    The numbers are [`qc_report(...).group_by_plate`][signatomics.olink.QCReport].

    Read more in [Learn: Quality control](https://signatomics.elenastamatelou.com/learn/quality-control/).

    Parameters
    ----------
    npx : DataFrame
        Table from ``read_npx``.
    group : str
        A column of your sample information.
    samples : path or DataFrame, optional
        Your sample information, when ``group`` is a column there (as in ``qc_report``).
    on : str, optional
        With ``samples``: the column that holds the same IDs as ``SampleID``.

    Returns
    -------
    plotly.graph_objects.Figure
        The chart.

    See Also
    --------
    - [`qc_report`][signatomics.olink.qc_report] : the numbers behind the chart

    Examples
    --------
    ```python
    so.plot_group_by_plate(data, "group", samples=so.example_sample_file(), on="sample_id")
    ```
    """
    table = qc_report(npx, group=group, samples=samples, on=on, verbose=False).group_by_plate
    plates = list(table.columns)
    if len(plates) > len(SERIES):
        raise ValueError(f"{len(plates)} plates: too many to colour distinctly.")
    fig = go.Figure()
    for i, plate in enumerate(plates):
        counts = table[plate]
        fig.add_bar(x=[str(g) for g in table.index], y=counts, name=str(plate),
                    marker=dict(color=SERIES[i], line=dict(color=SURFACE, width=2)),
                    text=[str(c) if c else "" for c in counts], textposition="inside",
                    insidetextfont=dict(color="white"),
                    hovertemplate=f"<b>%{{x}}</b><br>{plate}: %{{y}}<extra></extra>")
    fig.update_layout(barmode="stack", height=480, width=760, margin=dict(l=70, r=30, b=60))
    fig.update_yaxes(title="number of samples")
    fig.update_xaxes(title=group)
    return _style(fig, f"Samples per plate and {group}", legend_title="measured on")


# ------------------------------------------------------------------------------------------
# 4. Per-sample check: median vs spread
# ------------------------------------------------------------------------------------------

def plot_sample_qc(npx: pd.DataFrame, *, sd: float = 3.0, show_ids: bool = False) -> go.Figure:
    """Each measurement as a dot: its median (x) against its spread (IQR, y) over all proteins.

    The shaded area covers ``sd`` standard deviations around the mean; outliers get a crimson ring.
    Colour and marker shape show the plate. There is one panel per Olink panel (up to 4). The numbers
    are [`qc_report(...).samples`][signatomics.olink.QCReport].

    Read more in [Learn: Quality control](https://signatomics.elenastamatelou.com/learn/quality-control/).

    Parameters
    ----------
    npx : DataFrame
        Table from ``read_npx``.
    sd : float
        Number of standard deviations from the mean beyond which a measurement is an outlier.
    show_ids : bool
        Show sample IDs in the hover text.

    Returns
    -------
    plotly.graph_objects.Figure
        The chart.

    See Also
    --------
    - [`qc_report`][signatomics.olink.qc_report] : the numbers behind the chart

    Examples
    --------
    ```python
    so.plot_sample_qc(plate1)
    ```
    """
    t = _sample_qc_table(npx, sd=sd)
    panels = sorted(t["Panel"].dropna().unique(), key=str) if "Panel" in t.columns else [None]
    panels = panels[:4]
    plates = sorted(t["PlateID"].dropna().unique(), key=str) if "PlateID" in t.columns else [None]
    if len(plates) > len(SERIES):
        raise ValueError(f"{len(plates)} plates: too many to colour distinctly.")
    symbols = ["circle"] * len(SERIES)                  # dots for every plate: colour and legend tell them apart
    several = len(panels) > 1
    fig = make_subplots(rows=1, cols=len(panels), horizontal_spacing=0.08,
                        subplot_titles=[str(p) for p in panels] if several else None)
    for c, panel in enumerate(panels, start=1):
        tp = t if panel is None else t[t["Panel"] == panel]
        for i, plate in enumerate(plates):
            part = tp if plate is None else tp[tp["PlateID"] == plate]
            if part.empty:
                continue
            custom = part["SampleID"].astype(str) if show_ids else pd.Series([""] * len(part))
            fig.add_scatter(
                x=part["median"], y=part["iqr"], mode="markers",
                name=str(plate) if plate is not None else "measurements",
                legendgroup=str(plate), showlegend=(c == 1),
                marker=dict(size=8, color=SERIES[i], symbol=symbols[i],
                            line=dict(color=SURFACE, width=1), opacity=0.85),
                customdata=custom,
                hovertemplate=("median %{x:.2f}<br>IQR %{y:.2f}"
                               + ("<br>sample: %{customdata}" if show_ids else "") + "<extra></extra>"),
                row=1, col=c)
        first = tp.iloc[0]
        # the normal zone: within sd standard deviations of the others, in median and in spread
        fig.add_shape(type="rect", x0=first["median_low"], x1=first["median_high"],
                      y0=first["iqr_low"], y1=first["iqr_high"], layer="below",
                      fillcolor=_rgba(UP, 0.06), line=dict(color=_rgba(UP, 0.25), width=1), row=1, col=c)
        fig.add_annotation(x=first["median_low"], y=first["iqr_high"], text=f"within {sd:g} SD",
                           xanchor="left", yanchor="top", showarrow=False, xshift=4, yshift=-2,
                           font=dict(size=11, color=INK_2), row=1, col=c)
        out = tp[tp["outlier"]]
        if len(out):
            fig.add_scatter(x=out["median"], y=out["iqr"], mode="markers",
                            name=f"outlier (> {sd:g} SD)", legendgroup="outlier", showlegend=(c == 1),
                            marker=dict(size=16, color="rgba(0,0,0,0)", line=dict(color=CRITICAL, width=2)),
                            hoverinfo="skip", row=1, col=c)
            for _, o in out.iterrows():
                fig.add_annotation(x=o["median"], y=o["iqr"], text=str(o["SampleID"]) if show_ids else "outlier",
                                   showarrow=True, arrowhead=0, arrowwidth=0.8, arrowcolor=CRITICAL,
                                   ax=34, ay=-22, font=dict(size=12, color=CRITICAL), row=1, col=c)
        fig.update_xaxes(title="median NPX over all proteins", row=1, col=c)
        fig.update_yaxes(title="spread (IQR) of NPX over all proteins" if c == 1 else None, row=1, col=c)
    n_out = int(t["outlier"].sum())
    fig.update_layout(height=600, width=max(680, 480 * len(panels)), margin=dict(l=70, r=30, b=60))
    return _style(fig, "Median and spread of NPX per sample",
                  [str(panels[0]) if (not several and panels[0] is not None) else "",
                   f"{n_out} outlier{'s' if n_out != 1 else ''} beyond {sd:g} SD",
                   f"shaded = within {sd:g} SD of the others"],
                  legend_title="plate")


# ------------------------------------------------------------------------------------------
# 5. Bridging: plate shift per protein, PCA before/after, bridging-sample scatter
# ------------------------------------------------------------------------------------------

def _plate_style(plates) -> dict:
    symbols = ["circle"] * len(SERIES)                  # dots for every plate: colour and legend tell them apart
    if len(plates) > len(SERIES):
        raise ValueError(f"{len(plates)} plates: too many to colour distinctly.")
    return {p: (SERIES[i], symbols[i]) for i, p in enumerate(plates)}


def plot_bridge_shift(npx: pd.DataFrame, *, batch: str = "PlateID", reference=None,
                      bridges=None, exclude_warnings: bool = True,
                      exclude_below_lod: bool = False, show_ids: bool = False) -> go.Figure:
    """For each protein, how much higher the other plate reads than the reference, for the same samples.

    Grey dots are single bridge samples; the coloured marker is the median, which is the shift
    ``bridge_plates`` removes; the bar covers the middle 50%. Before bridging the markers sit away
    from 0; after bridging they sit on 0.

    Read more in [Learn: Bridging](https://signatomics.elenastamatelou.com/learn/bridging/).

    Parameters
    ----------
    npx : DataFrame
        All plates in one table. At most 3 plates besides the reference.
    batch : str
        The column that tells the plates apart, as in [`bridge_check`][signatomics.olink.bridge_check].
    reference : str, optional
        The plate that stays as it is. Default: the plate with the most samples.
    bridges : list, optional
        The sample IDs to use as bridges, as in [`bridge_check`][signatomics.olink.bridge_check].
    exclude_warnings : bool
        Use only bridge samples with QC status PASS.
    exclude_below_lod : bool
        Use only pairs where both values are above the LOD.
    show_ids : bool
        Show sample IDs in the hover text.

    Returns
    -------
    plotly.graph_objects.Figure
        The chart.

    Raises
    ------
    ValueError
        No bridge samples, or more than 3 other plates.

    See Also
    --------
    - [`bridge_check`][signatomics.olink.bridge_check] : the numbers behind the chart

    Examples
    --------
    ```python
    so.plot_bridge_shift(clean)
    ```
    """
    from .bridge import _bridge_differences

    d = _bridge_differences(npx, batch=batch, reference=reference, bridges=bridges,
                           exclude_warnings=exclude_warnings, exclude_below_lod=exclude_below_lod)
    if d.empty:
        raise ValueError("No bridge samples found (no sample on the reference and another plate).")
    ref = d.attrs["reference"]
    label = "Assay" if "Assay" in d.columns else _protein_col(d)
    plates = list(pd.unique(d["plate"]))
    if len(plates) > 3:
        raise ValueError(f"{len(plates)} plates besides the reference; plot at most 3 at a time "
                         f"(pass a subset of the data).")
    stats = (d.groupby(["plate", label])["difference"]
             .agg(median="median", q1=lambda s: s.quantile(0.25), q3=lambda s: s.quantile(0.75),
                  n="size").reset_index())
    order = stats.groupby(label)["median"].median().sort_values().index.astype(str).tolist()
    style = _plate_style([ref] + plates)
    offsets = {p: (i - (len(plates) - 1) / 2) * 0.28 for i, p in enumerate(plates)}
    pos = {p: i for i, p in enumerate(order)}
    rng = np.random.default_rng(0)

    fig = go.Figure()
    fig.add_vline(x=0, line=dict(color=AXIS, width=1.5))
    for p in plates:
        dp = d[d["plate"] == p]
        y = dp[label].astype(str).map(pos) + offsets[p] + rng.uniform(-0.12, 0.12, len(dp))
        custom = np.column_stack([dp[label].astype(str),
                                  dp["sample"].astype(str) if show_ids else [""] * len(dp)])
        fig.add_scatter(
            x=dp["difference"], y=y, mode="markers", name="one bridge sample",
            legendgroup="dots", showlegend=(p == plates[0]),
            marker=dict(size=4, color=FAINT, opacity=0.8), customdata=custom,
            hovertemplate="<b>%{customdata[0]}</b><br>difference %{x:+.2f} NPX"
                          + ("<br>sample: %{customdata[1]}" if show_ids else "") + "<extra></extra>")
    for p in plates:
        sp = stats[stats["plate"] == p]
        y = sp[label].astype(str).map(pos) + offsets[p]
        colour, symbol = style[p]
        fig.add_scatter(
            x=sp["median"], y=y, mode="markers", name=f"{p}: median (bar = middle 50%)",
            marker=dict(size=9, color=colour, symbol=symbol, line=dict(color=SURFACE, width=2)),
            error_x=dict(type="data", symmetric=False, array=sp["q3"] - sp["median"],
                         arrayminus=sp["median"] - sp["q1"], color=colour, thickness=2, width=0),
            customdata=np.column_stack([sp[label].astype(str), sp["q1"], sp["q3"], sp["n"]]),
            hovertemplate="<b>%{customdata[0]}</b><br>shift (median) %{x:+.2f} NPX"
                          "<br>middle 50%: %{customdata[1]:+.2f} to %{customdata[2]:+.2f}"
                          "<br>bridge samples: %{customdata[3]}<extra></extra>")
    med = stats.groupby("plate")["median"].median()
    subtitle = (["bridge samples: other plate minus reference"]
                + [f"median {round(med[p], 2) + 0.0:+.2f} NPX" for p in plates] + ["0 = lined up"])
    fig.update_layout(height=max(400, 17 * len(order) + 210), width=820,
                      margin=dict(l=120, r=30, b=60))
    fig.update_yaxes(tickvals=list(range(len(order))), ticktext=order,
                     range=[-0.8, len(order) - 0.2], showgrid=False)
    fig.update_xaxes(title=f"difference from the reference, {ref} (NPX)")
    return _style(fig, "Plate shift per protein", subtitle)


def _pca_scores(x: pd.DataFrame) -> tuple[np.ndarray, np.ndarray]:
    """First two principal components of a samples x proteins table (median-imputed, scaled)."""
    x = x.loc[:, x.notna().mean() >= 0.5]
    x = x.fillna(x.median())
    sd = x.std(ddof=0).replace(0, np.nan)
    z = ((x - x.mean()) / sd).dropna(axis=1).to_numpy()
    u, s, _ = np.linalg.svd(z, full_matrices=False)
    explained = s ** 2 / (s ** 2).sum()
    return u[:, :2] * s[:2], explained[:2]


def _pca_project(tables: list) -> tuple[list, np.ndarray]:
    """PCA fitted on the first samples x proteins table (median-imputed, scaled); every table is
    placed on those same two components, with the first table's centre, scale and imputation."""
    first = tables[0]
    cols = first.columns[first.notna().mean() >= 0.5]
    med = first[cols].median()
    x = first[cols].fillna(med)
    mu, sd = x.mean(), x.std(ddof=0).replace(0, np.nan)
    keep = sd.notna().to_numpy()
    z = ((x - mu) / sd).loc[:, keep].to_numpy()
    _, s, vt = np.linalg.svd(z, full_matrices=False)
    explained = (s ** 2 / (s ** 2).sum())[:2]
    out = []
    for tab in tables:
        y = tab.reindex(columns=cols).fillna(med)
        zy = ((y - mu) / sd).loc[:, keep].to_numpy()
        out.append(pd.DataFrame(zy @ vt[:2].T, index=tab.index, columns=["pc1", "pc2"]))
    return out, explained


def _outline(xy: np.ndarray, coverage_chi2: float = 5.991):
    """Outline holding about 95% of the points: an ellipse from a robust centre and spread
    (minimum covariance determinant), so one odd sample does not stretch it. None below 6 points."""
    if len(xy) < 6:
        return None
    from sklearn.covariance import MinCovDet
    mcd = MinCovDet(random_state=0).fit(xy)
    vals, vecs = np.linalg.eigh(mcd.covariance_)
    t = np.linspace(0, 2 * np.pi, 100)
    pts = vecs @ (np.stack([np.cos(t), np.sin(t)]) * np.sqrt(np.clip(vals, 0, None)[:, None] * coverage_chi2))
    return pts[0] + mcd.location_[0], pts[1] + mcd.location_[1]


def plot_bridge_pca(before: pd.DataFrame, after: pd.DataFrame | None = None, *,
                    batch: str = "PlateID", samples: str = "bridges",
                    exclude_warnings: bool = True, show_ids: bool = False) -> go.Figure:
    """A PCA of the bridge samples, coloured by plate, before and (optionally) after bridging.

    Each bridge sample appears once per plate, and a thin line joins its measurements. This is the
    independent check of bridging: the shift was fitted per protein, and the PCA looks at all
    proteins together. The subtitle gives the median distance between a sample's measurements,
    before and after. Proteins with more than half of their values missing are left out; other
    missing values are filled with the protein's median, and proteins are scaled.

    Read more in [Learn: Bridging](https://signatomics.elenastamatelou.com/learn/bridging/).

    Parameters
    ----------
    before : DataFrame
        The table before bridging.
    after : DataFrame, optional
        The same table after ``bridge_plates``. Adds a second panel.
    batch : str
        The column that tells the plates apart.
    samples : str
        ``"bridges"`` (only samples on more than one plate) or ``"all"``.
    exclude_warnings : bool
        Use only bridge samples with QC status PASS.
    show_ids : bool
        Show sample IDs in the hover text.

    Returns
    -------
    plotly.graph_objects.Figure
        The chart.

    Raises
    ------
    ValueError
        Fewer than 3 measurements, or an unknown ``samples`` value.

    See Also
    --------
    - [`bridge_plates`][signatomics.olink.bridge_plates] : make the bridged table

    Examples
    --------
    ```python
    so.plot_bridge_pca(clean, bridged)
    ```
    """
    from .bridge import _sample_key
    from .qc import _is_warning

    if samples not in ("bridges", "all"):
        raise ValueError("samples must be 'bridges' or 'all'")
    tables = [("before bridging", before)] + ([("after bridging", after)] if after is not None else [])
    fig = make_subplots(rows=1, cols=len(tables), horizontal_spacing=0.1,
                        subplot_titles=[t for t, _ in tables])
    notes = []
    wides = []
    for title, data in tables:
        df = _samples_only(data)
        if exclude_warnings and "QC_Warning" in df.columns:
            df = df[~_is_warning(df["QC_Warning"])]
        df = df.assign(_sample=_sample_key(df)).dropna(subset=["_sample", batch])
        protein = _protein_col(df)
        wide = df.pivot_table(index=["_sample", batch], columns=protein, values="NPX", aggfunc="mean")
        n_plates = wide.reset_index().groupby("_sample")[batch].transform("nunique").to_numpy()
        if samples == "bridges":
            wide = wide[n_plates > 1]
        if len(wide) < 3:
            raise ValueError("Fewer than 3 measurements to plot; are there bridge samples?")
        wides.append(wide)
    # one PCA, fitted before bridging; the after panel is placed on the same axes and scale,
    # so shorter lines mean the measurements of a sample came together
    projected, explained = _pca_project(wides)
    panels = []                              # per panel: the points and each plate's 95% outline
    for wide, sc in zip(wides, projected):
        pts = wide.index.to_frame(index=False).assign(pc1=sc['pc1'].to_numpy(), pc2=sc['pc2'].to_numpy())
        rings = {p: _outline(pts.loc[pts[batch] == p, ["pc1", "pc2"]].to_numpy())
                 for p in pts[batch].unique()}
        panels.append((pts, rings))
    # shared axes that hold every point and every outline
    span = pd.concat(projected + [pd.DataFrame({'pc1': r[0], 'pc2': r[1]})
                                  for _, rings in panels for r in rings.values() if r is not None])
    pad = 0.06 * (span.max() - span.min())
    ranges = {k: [span[k].min() - pad[k], span[k].max() + pad[k]] for k in ('pc1', 'pc2')}
    for c, ((title, _), (pts, rings)) in enumerate(zip(tables, panels), start=1):
        plates = sorted(pts[batch].unique(), key=str)
        style = _plate_style(plates)
        on_several = pts.groupby("_sample")[batch].transform("nunique") > 1
        xs, ys = [], []                      # lines between the measurements of the same sample
        for _, g in pts[on_several].groupby("_sample"):
            for i in range(1, len(g)):
                xs += [g["pc1"].iloc[0], g["pc1"].iloc[i], None]
                ys += [g["pc2"].iloc[0], g["pc2"].iloc[i], None]
        if xs:
            fig.add_scatter(x=xs, y=ys, mode="lines", name="same sample", legendgroup="pairs",
                            showlegend=(c == 1), line=dict(color=AXIS, width=1.2),
                            hoverinfo="skip", row=1, col=c)
        for p in plates:
            pp = pts[pts[batch] == p]
            colour, symbol = style[p]
            ring = rings[p]
            if ring is not None:
                fig.add_scatter(x=ring[0], y=ring[1], mode="lines", name=f"{p}: 95% of samples",
                                legendgroup=str(p), showlegend=False, hoverinfo="skip",
                                line=dict(color=colour, width=2), row=1, col=c)
            fig.add_scatter(
                x=pp["pc1"], y=pp["pc2"], mode="markers", name=str(p), legendgroup=str(p),
                showlegend=(c == 1),
                marker=dict(size=9, color=colour, symbol=symbol, line=dict(color=SURFACE, width=1.5)),
                customdata=pp["_sample"].astype(str) if show_ids else None,
                hovertemplate=(f"{p}<br>PC1 %{{x:.1f}}, PC2 %{{y:.1f}}"
                               + ("<br>sample: %{customdata}" if show_ids else "") + "<extra></extra>"),
                row=1, col=c)
        fig.update_xaxes(title=f"PC1 ({explained[0]:.0%} of variation before bridging)", range=ranges["pc1"], row=1, col=c)
        fig.update_yaxes(title=f"PC2 ({explained[1]:.0%})", range=ranges["pc2"], row=1, col=c)
        paired = pts[on_several].groupby("_sample")[["pc1", "pc2"]].agg(lambda s: s.max() - s.min())
        if len(paired):
            notes.append(f"{title}: a sample's two measurements lie "
                         f"{np.hypot(paired['pc1'], paired['pc2']).median():.1f} apart (median)")
    fig.update_layout(height=560, width=520 * len(tables) + 60, margin=dict(l=70, r=30, b=60))
    return _style(fig, "PCA of the bridge samples, before and after bridging",
                  notes, legend_title="plate")


def plot_bridge_scatter(npx: pd.DataFrame, proteins, *, batch: str = "PlateID", reference=None,
                        exclude_warnings: bool = True, show_ids: bool = False,
                        cols: int = 3) -> go.Figure:
    """Bridge samples: NPX on the reference plate (x) against the other plate (y), one panel per protein.

    On the dashed diagonal both plates agree; dotted lines mark each plate's LOD.

    Read more in [Learn: Bridging](https://signatomics.elenastamatelou.com/learn/bridging/).

    Parameters
    ----------
    npx : DataFrame
        All plates in one table.
    proteins : list of str
        1 to 12 protein names (``Assay``).
    batch : str
        The column that tells the plates apart, as in [`bridge_check`][signatomics.olink.bridge_check].
    reference : str, optional
        The plate that stays as it is. Default: the plate with the most samples.
    exclude_warnings : bool
        Use only bridge samples with QC status PASS.
    show_ids : bool
        Show sample IDs in the hover text.
    cols : int
        Panels per row.

    Returns
    -------
    plotly.graph_objects.Figure
        The chart.

    Raises
    ------
    ValueError
        0 or more than 12 proteins, or a protein without bridge pairs.

    See Also
    --------
    - [`bridge_check`][signatomics.olink.bridge_check] : the numbers behind the chart

    Examples
    --------
    ```python
    so.plot_bridge_scatter(clean, ["IL6", "CCL4", "HGF"])
    ```
    """
    from .bridge import _bridge_differences

    proteins = [proteins] if isinstance(proteins, str) else list(proteins)
    if not 1 <= len(proteins) <= 12:
        raise ValueError("Give 1 to 12 proteins.")
    d = _bridge_differences(npx, batch=batch, reference=reference, exclude_warnings=exclude_warnings)
    ref = d.attrs["reference"]
    label = "Assay" if "Assay" in d.columns else _protein_col(d)
    missing = [p for p in proteins if p not in set(d[label])]
    if missing:
        raise ValueError(f"Not found among the bridging-sample proteins: {', '.join(missing)}")
    plates = list(pd.unique(d["plate"]))
    style = _plate_style([ref] + plates)
    lod = npx.groupby([batch, label])["LOD"].median() if "LOD" in npx.columns else None
    ncol = min(cols, len(proteins))
    rows = int(np.ceil(len(proteins) / ncol))
    fig = make_subplots(rows=rows, cols=ncol, subplot_titles=proteins,
                        horizontal_spacing=0.08, vertical_spacing=0.25 / rows)
    for k, prot in enumerate(proteins):
        r, c = k // ncol + 1, k % ncol + 1
        dp = d[d[label] == prot]
        values = dp[["NPX_reference", "NPX_plate"]].to_numpy()
        lo, hi = float(np.nanmin(values)) - 0.3, float(np.nanmax(values)) + 0.3
        fig.add_scatter(x=[lo, hi], y=[lo, hi], mode="lines", name="same value (y = x)",
                        legendgroup="id", showlegend=(k == 0),
                        line=dict(color=AXIS, width=1, dash="dash"), hoverinfo="skip", row=r, col=c)
        for p in plates:
            pp = dp[dp["plate"] == p]
            colour, symbol = style[p]
            fig.add_scatter(
                x=pp["NPX_reference"], y=pp["NPX_plate"], mode="markers", name=f"{p} vs reference",
                legendgroup=str(p), showlegend=(k == 0),
                marker=dict(size=8, color=colour, symbol=symbol, line=dict(color=SURFACE, width=1.5)),
                customdata=pp["sample"].astype(str) if show_ids else None,
                hovertemplate=("reference %{x:.2f}<br>other plate %{y:.2f}"
                               + ("<br>sample: %{customdata}" if show_ids else "") + "<extra></extra>"),
                row=r, col=c)
            if lod is not None and (p, prot) in lod.index:
                fig.add_hline(y=lod[(p, prot)], line=dict(color=colour, width=1, dash="dot"),
                              row=r, col=c)
        if lod is not None and (ref, prot) in lod.index:
            fig.add_vline(x=lod[(ref, prot)], line=dict(color=style[ref][0], width=1, dash="dot"),
                          row=r, col=c)
        fig.update_xaxes(range=[lo, hi], title="reference" if r == rows else None, row=r, col=c)
        fig.update_yaxes(range=[lo, hi], title="other plate" if c == 1 else None, row=r, col=c)
    fig.update_layout(height=330 * rows + 230, width=330 * ncol + 120, margin=dict(l=70, r=30, b=60))
    return _style(fig, "NPX of the bridge samples on two plates, per protein",
                  [f"x = reference ({ref})", "dotted = LOD per plate",
                   "on the dashed line both plates agree"])


def plot_bridge_bland_altman(npx: pd.DataFrame, proteins=None, *, after: pd.DataFrame | None = None,
                             batch: str = "PlateID", reference=None, exclude_warnings: bool = True,
                             show_ids: bool = False, cols: int = 3) -> go.Figure:
    """Bland-Altman plots of the bridge samples, one panel per protein, before and after bridging.

    Each point is one bridge sample: the mean of its two measurements (x) against their
    difference, other plate minus reference (y). The solid line is the median difference: the
    plate shift that bridging removes. The dotted lines are robust limits of agreement, median
    +/- 1.96 robust SD (1.4826 times the median absolute deviation), so one broken tube does not
    widen them.

    With the bridged table as well, each protein gets a second panel below the first, on the same
    y-axis: after bridging the median lies on 0, and the dotted lines keep their width. Bridging
    removes the shift between the plates; the spread of the bridge samples around it stays.

    Read more in [Learn: Bridging](https://signatomics.elenastamatelou.com/learn/bridging/).

    Parameters
    ----------
    npx : DataFrame
        All plates in one table, before bridging.
    proteins : list of str or DataFrame, optional
        1 to 12 proteins, one panel each. Default: three proteins chosen from the data: the
        largest shift up, about none (among well-measured proteins), the largest shift down.
        A table here is read as ``after``, so ``plot_bridge_bland_altman(clean, bridged)`` works.
    after : DataFrame, optional
        The same data after ``bridge_plates``: adds an "after bridging" panel below each protein.
    batch : str
        The column that tells the plates apart, as in [`bridge_check`][signatomics.olink.bridge_check].
    reference : str, optional
        The plate that stays as it is. Default: the plate with the most samples.
    exclude_warnings : bool
        Use only bridge samples with QC status PASS.
    show_ids : bool
        Show sample IDs in the hover text.
    cols : int
        Panels per row.

    Returns
    -------
    plotly.graph_objects.Figure
        The chart.

    Raises
    ------
    ValueError
        More than 12 proteins, or proteins without bridge samples.

    See Also
    --------
    - [`bridge_check`][signatomics.olink.bridge_check] : the numbers behind the chart

    Examples
    --------
    ```python
    so.plot_bridge_bland_altman(clean)                  # before bridging
    so.plot_bridge_bland_altman(clean, bridged)         # before and after
    ```
    """
    from .bridge import _bridge_differences

    if isinstance(proteins, pd.DataFrame):
        after, proteins = proteins, None
    d = _bridge_differences(npx, batch=batch, reference=reference, exclude_warnings=exclude_warnings)
    ref = d.attrs["reference"]
    label = "Assay" if "Assay" in d.columns else _protein_col(d)
    if proteins is None:
        shift = d.groupby(label)["difference"].median().dropna().sort_values()
        # "about no shift" among well-measured proteins (low ones are mostly noise)
        level = d.groupby(label)[["NPX_reference", "NPX_plate"]].median().mean(axis=1)
        steady = shift[level.reindex(shift.index) >= level.quantile(0.25)]
        proteins = list(dict.fromkeys([shift.index[-1], steady.abs().idxmin(), shift.index[0]]))
    proteins = [proteins] if isinstance(proteins, str) else list(proteins)
    if not 1 <= len(proteins) <= 12:
        raise ValueError("Give 1 to 12 proteins.")
    missing = [p for p in proteins if p not in set(d[label])]
    if missing:
        raise ValueError(f"Not found among the bridging-sample proteins: {', '.join(missing)}")
    stages = [("before bridging", d)]
    if after is not None:
        stages.append(("after bridging", _bridge_differences(after, batch=batch, reference=ref,
                                                            exclude_warnings=exclude_warnings)))
    stages = [(s, x.assign(mean=(x["NPX_reference"] + x["NPX_plate"]) / 2)) for s, x in stages]
    plates = list(pd.unique(d["plate"]))
    style = _plate_style([ref] + plates)
    ncol = min(cols, len(proteins))
    nstage = len(stages)
    rows = int(np.ceil(len(proteins) / ncol)) * nstage
    titles = [""] * (rows * ncol)
    for k, name in enumerate(proteins):
        for i, (stage, _) in enumerate(stages):
            r = (k // ncol) * nstage + i
            titles[r * ncol + k % ncol] = f"{name}, {stage}" if nstage > 1 else name
    fig = make_subplots(rows=rows, cols=ncol, subplot_titles=titles,
                        horizontal_spacing=0.08, vertical_spacing=0.25 / rows)
    panels = []                         # (row, col, data, y-range shared by a protein's panels)
    for k, name in enumerate(proteins):
        parts = [x[x[label] == name].dropna(subset=["difference"]) for _, x in stages]
        values = pd.concat([x["difference"] for x in parts])
        lo, hi = float(values.min()), float(values.max())
        pad = 0.15 * max(hi - lo, 0.5)
        for i, dp in enumerate(parts):
            panels.append(((k // ncol) * nstage + i + 1, k % ncol + 1, dp,
                           [min(lo, 0) - pad, max(hi, 0) + pad] if nstage > 1 else None))
    for k, (r, c, dp, yrange) in enumerate(panels):
        fig.add_hline(y=0, line=dict(color=AXIS, width=1), row=r, col=c)
        for p in plates:
            pp = dp[dp["plate"] == p]
            if pp.empty:
                continue
            colour, symbol = style[p]
            fig.add_scatter(
                x=pp["mean"], y=pp["difference"], mode="markers", name=f"{p} minus reference",
                legendgroup=str(p), showlegend=(k == 0),
                customdata=pp["sample"].astype(str) if show_ids else None,
                marker=dict(size=8, color=colour, symbol=symbol, line=dict(color=SURFACE, width=1)),
                hovertemplate=("mean %{x:.2f}<br>difference %{y:+.2f}"
                               + ("<br>sample: %{customdata}" if show_ids else "")
                               + "<extra></extra>"),
                row=r, col=c)
            bias = pp["difference"].median()
            spread = 1.96 * 1.4826 * (pp["difference"] - bias).abs().median()
            fig.add_hline(y=bias, line=dict(color=colour, width=2), row=r, col=c,
                          annotation_text=f"median {round(bias, 2) + 0.0:+.2f}",   # + 0.0: no "-0.00"
                          annotation_position="top right", annotation_font=dict(size=11, color=colour))
            for limit, where in ((bias + spread, "top left"), (bias - spread, "bottom left")):
                fig.add_hline(y=limit, line=dict(color=colour, width=1, dash="dot"), row=r, col=c,
                              annotation_text=f"{round(limit, 2) + 0.0:+.2f}", annotation_position=where,
                              annotation_font=dict(size=10, color=colour))
        fig.update_xaxes(title="mean of the two plates (NPX)" if r == rows else None, row=r, col=c)
        fig.update_yaxes(title="difference (NPX)" if c == 1 else None, range=yrange, row=r, col=c)
    fig.update_layout(height=(330 if nstage == 1 else 290) * rows + 230, width=330 * ncol + 120,
                      margin=dict(l=70, r=40, b=60))
    return _style(fig, "Bland-Altman plot of the bridge samples, per protein",
                  [f"difference = other plate minus reference ({ref})", "solid = median difference",
                   "dotted = median ± 1.96 robust SD"])
