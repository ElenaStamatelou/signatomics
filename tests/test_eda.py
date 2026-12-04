"""Tests for signatomics.eda: pca, plot_pca, plot_proteins."""

import numpy as np
import pandas as pd
import plotly.graph_objects as go
import pytest

from signatomics.eda import pca, plot_pca, plot_proteins
from signatomics.stats import compare_groups


@pytest.fixture
def table():
    rng = np.random.default_rng(1)
    n = 40
    group = np.repeat(["case", "control"], n // 2)
    latent = rng.normal(size=n)
    data = {f"P{i}": latent * (i % 3) + rng.normal(scale=0.5, size=n) for i in range(10)}
    data["P0"] = data["P0"] + (group == "case") * 2.0             # P0 differs between the groups
    t = pd.DataFrame(data, index=[f"S{i}" for i in range(n)])
    t.insert(0, "group", group)
    t.insert(1, "age", rng.integers(30, 80, size=n))
    t.attrs["proteins"] = [f"P{i}" for i in range(10)]
    return t


def test_pca_matches_numpy(table):
    res = pca(table)
    x = table[table.attrs["proteins"]]
    z = ((x - x.mean()) / x.std(ddof=1)).to_numpy()
    s = np.linalg.svd(z, compute_uv=False)
    assert np.allclose(res.explained.to_numpy(), (s ** 2 / (s ** 2).sum())[:5])
    # scores = z @ loadings, components uncorrelated
    assert np.allclose(res.scores.to_numpy(), z @ res.loadings.to_numpy())
    assert abs(np.corrcoef(res.scores["PC1"], res.scores["PC2"])[0, 1]) < 1e-8
    assert res.explained.is_monotonic_decreasing


def test_pca_leaves_out_and_fills(table):
    t = table.copy()
    t["P1"] = 1.0                                   # constant
    t.loc[t.index[:30], "P2"] = np.nan              # mostly missing
    t.loc[t.index[0], "P3"] = np.nan                # one missing: filled with the median
    res = pca(t)
    assert set(res.left_out) == {"P1", "P2"}
    assert "P3" in res.proteins and res.scores.notna().all().all()


def test_plot_pca_colours(table):
    fig = plot_pca(table, "group", loadings=3)
    assert isinstance(fig, go.Figure)
    assert {t.name for t in fig.data} == {"case", "control"}
    assert "PC1" in fig.layout.xaxis.title.text
    assert sum(a.showarrow is True for a in fig.layout.annotations) == 3
    cont = plot_pca(table, "age")                    # numbers: a colour scale
    assert cont.data[0].marker.colorbar is not None
    with pytest.raises(KeyError):
        plot_pca(table, "nope")


@pytest.mark.parametrize("kind", ["split", "violin", "box"])
def test_plot_proteins_kinds(table, kind):
    fig = plot_proteins(table, "group", ["P0", "P1", "P2"], kind=kind, reference="control")
    assert len(fig.data) == 3 * 2
    assert fig.data[0].name == "control"            # the reference first
    if kind == "split":
        assert {fig.data[0].side, fig.data[1].side} == {"negative", "positive"}


def test_plot_proteins_from_results(table):
    res = compare_groups(table, "group", reference="control", verbose=False)
    fig = plot_proteins(table, "group", res)
    titles = [a.text for a in fig.layout.annotations]
    assert any("P0" in t and "FDR" in t for t in titles)


def test_plot_proteins_errors(table):
    t = table.copy()
    t["three"] = np.resize(["a", "b", "c"], len(t))
    with pytest.raises(ValueError, match="exactly 2 groups"):
        plot_proteins(t, "three", ["P0"])
    assert len(plot_proteins(t, "three", ["P0"], kind="box").data) == 3
    with pytest.raises(ValueError):
        plot_proteins(table, "group", ["P0"], kind="bar")
    with pytest.raises(KeyError):
        plot_proteins(table, "group", ["nope"])
