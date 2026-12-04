"""Tests for the quality charts: they build, show what they should, and hide IDs by default."""

import numpy as np
import pandas as pd
import plotly.graph_objects as go
import pytest

from signatomics.olink import (plot_below_lod, plot_group_by_plate, plot_npx_strip,
                               plot_sample_qc, qc_report)


@pytest.fixture
def npx():
    rng = np.random.default_rng(1)
    rows = []
    for k in range(40):
        sid, plate = f"S{k:02d}", "plate1" if k < 20 else "plate2"
        group = ["no", "pre", "t2d"][k % 3] if plate == "plate2" else ["no", "t2d"][k % 2]
        for p, (mean, lod) in {"P1": (5, 0.0), "P2": (3, 0.5), "LOW": (0, 1.0)}.items():
            rows.append(dict(SampleID=sid, Index=k, Assay=p, OlinkID=f"OID_{p}", PlateID=plate,
                             Panel="Panel A", LOD=lod, NPX=mean + rng.normal(0, 0.5), group=group))
    df = pd.DataFrame(rows)
    df.loc[df["SampleID"] == "S07", "NPX"] += 6          # one clearly abnormal sample
    return df


def test_below_lod_chart_marks_nothing_by_default(npx):
    fig = plot_below_lod(npx)
    assert isinstance(fig, go.Figure)
    assert not any("removed" in (t.name or "") for t in fig.data)


def test_below_lod_chart_with_threshold(npx):
    fig = plot_below_lod(npx, max_below_lod=0.5)
    removed = [t for t in fig.data if "removed" in t.name][0]
    assert "LOW" in list(removed.y)                         # mostly below LOD -> red bar


def test_below_lod_chart_per_group(npx):
    fig = plot_below_lod(npx, group="group")
    assert {t.name for t in fig.data} == {"no", "pre", "t2d"}


def test_strip_chart_marks_below_lod_hollow_and_hides_ids(npx):
    fig = plot_npx_strip(npx, group="group")
    names = [t.name for t in fig.data]
    assert any("(below LOD)" in n for n in names)
    assert "detection limit (LOD)" in names
    hollow = [t for t in fig.data if t.name and "(below LOD)" in t.name][0]
    assert hollow.marker.color == "rgba(0,0,0,0)"
    assert not any("sample:" in (t.hovertemplate or "") for t in fig.data)


def test_strip_chart_can_show_ids(npx):
    fig = plot_npx_strip(npx, group="group", show_ids=True)
    assert any("sample:" in (t.hovertemplate or "") for t in fig.data)


def test_strip_chart_refuses_too_many_groups(npx):
    npx = npx.assign(group=npx["SampleID"])
    with pytest.raises(ValueError, match="groups"):
        plot_npx_strip(npx, group="group")


def test_group_by_plate_chart(npx):
    fig = plot_group_by_plate(npx, "group")
    assert {t.name for t in fig.data} == {"plate1", "plate2"}


def test_sample_qc_finds_the_abnormal_sample():
    # realistic size: 60 samples x 20 proteins; one sample shifted on every protein
    rng = np.random.default_rng(2)
    rows = [dict(SampleID=f"S{k:02d}", Index=k, Assay=f"P{j}", PlateID="plate1",
                 NPX=j * 0.5 + rng.normal(0, 0.4) + (4 if k == 7 else 0))
            for k in range(60) for j in range(20)]
    df = pd.DataFrame(rows)
    rep = qc_report(df, outlier_sd=3, verbose=False)
    table = rep.samples
    assert table.loc[table["outlier"], "SampleID"].tolist() == ["S07"]
    assert "[!]   outliers (>3 SD)  1/60 samples: S07" in str(rep)
    fig = plot_sample_qc(df, sd=3)
    assert any(t.name and "outlier" in t.name for t in fig.data)


def test_bland_altman_shows_the_plate_shift_and_its_removal():
    import plotly.graph_objects as go

    from signatomics.olink import apply_qc, bridge_plates, example_npx_file, plot_bridge_bland_altman, read_npx
    clean = apply_qc(read_npx([example_npx_file(plate=1), example_npx_file(plate=2)]), verbose=False)
    before = plot_bridge_bland_altman(clean)                     # three proteins, chosen from the data
    after = plot_bridge_bland_altman(bridge_plates(clean, verbose=False), ["IL6"])
    assert isinstance(before, go.Figure) and len(before.data) == 3

    def medians(fig):
        return [float(a.text.split()[1]) for a in fig.layout.annotations if a.text.startswith("median")]
    up, none, down = medians(before)
    assert up > 0.5 and abs(none) < 0.2 and down < -0.5
    assert abs(medians(after)[0]) < 0.05

    # before and after in one chart: the same proteins, one row each, a shared y-axis per protein
    bridged = bridge_plates(clean, verbose=False)
    pair = plot_bridge_bland_altman(clean, bridged)
    assert len(pair.data) == 6
    titles = [a.text for a in pair.layout.annotations if "bridging" in a.text]
    assert len(titles) == 6 and titles[0].endswith("before bridging")
    m = medians(pair)
    assert m[0::2] == [up, none, down] and all(abs(x) < 0.05 for x in m[1::2])   # before, after, ...
    assert pair.layout.yaxis.range == pair.layout.yaxis4.range        # protein 1, before and after
    assert plot_bridge_bland_altman(clean, after=bridged).to_json() == pair.to_json()


def test_every_chart_follows_the_one_style():
    """All charts: interactive Plotly figures, a plain title, a subtitle in parts (" · "), the
    legend above the plot, and Olink's words (protein, bridge samples)."""
    import plotly.graph_objects as go

    import signatomics.olink as so
    s = dict(samples=so.example_sample_file(), on="sample_id")
    one = so.read_npx(so.example_npx_file(plate=1), verbose=False)
    both = so.apply_qc(so.read_npx([so.example_npx_file(plate=1), so.example_npx_file(plate=2)]), verbose=False)
    charts = [so.plot_below_lod(one), so.plot_below_lod(one, group="group", **s),
              so.plot_npx_strip(one), so.plot_group_by_plate(so.read_npx([so.example_npx_file(plate=1), so.example_npx_file(plate=2)]), "group", **s),
              so.plot_sample_qc(both), so.plot_bridge_shift(both), so.plot_bridge_scatter(both, ["IL6"]),
              so.plot_bridge_pca(both, so.bridge_plates(both, verbose=False)),
              so.plot_bridge_bland_altman(both)]
    for fig in charts:
        assert isinstance(fig, go.Figure)
        title, _, subtitle = fig.layout.title.text.partition("<br>")
        assert ":" not in title and "—" not in fig.layout.title.text and " - " not in subtitle
        names = " ".join(str(t.name) for t in fig.data) + fig.layout.title.text
        assert "bridging sample" not in names and "assay" not in title.lower()
        assert fig.layout.legend.yref == "container"


def test_npx_strip_marks_proteins_mostly_below_the_lod():
    import signatomics.olink as so
    data = so.read_npx(so.example_npx_file(plate=1), verbose=False)
    fig = so.plot_npx_strip(data)
    report = so.qc_report(data, verbose=False)
    prot = report.proteins
    mostly_below = set(prot.loc[prot["below_lod"] > 0.75, "Assay"].astype(str))
    ticks = [t for ax in ("xaxis", "xaxis2") if fig.layout[ax] and fig.layout[ax].ticktext
             for t in fig.layout[ax].ticktext]
    marked = {t.split(">")[1].split("<")[0] for t in ticks if t.startswith("<span")}
    assert marked == mostly_below                                # the crimson names: > 75% below the LOD
    assert len(fig.layout.shapes) == len(marked)                 # one band per flagged protein
    assert "shaded = below the LOD in more than 75%" in fig.layout.title.text
    off = so.plot_npx_strip(data, max_below_lod=None)
    assert not off.layout.shapes
