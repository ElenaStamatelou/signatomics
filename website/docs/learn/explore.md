---
title: "Explore Olink data in Python: PCA of all proteins (EDA)"
description: "Exploratory data analysis (EDA) of Olink data with plot_pca: a principal component analysis of all proteins, coloured by group, age or sex, with the proteins that weigh most as arrows, to see outlier samples and group differences before any test."
hide:
  - toc
---

<p class="eyebrow">Preprocessing</p>

# Data exploration

<p class="lede sg-sub">A PCA puts all proteins together into a few directions. It tests and changes nothing.</p>

<div class="sg-lead" role="group" aria-label="plot_pca: from the analysis table to a PCA chart">
<div class="lead-side"><p class="io-k">In</p><p class="io-v">Analysis table</p><p class="io-s">and a column to colour by, such as group</p></div>
<div class="lead-fn"><span class="io-codes"><code><a href="../../functions/explore/#plot_pca">plot_pca</a></code></span><span class="io-arrow" aria-hidden="true">&rarr;</span></div>
<div class="lead-side"><p class="io-k">Out</p><p class="io-v">PCA chart</p><p class="io-s">every sample a dot; alike samples lie close together</p></div>
<div class="lead-ex">
--8<-- "explore.html"
</div>
<p class="io-meta"><strong>You need:</strong> the <a href="../analysis-table/">analysis table</a> · <strong>Time:</strong> 5 min</p>
</div>

## 1. Run it

```python
from signatomics.eda import plot_pca

plot_pca(table, "group")
```

The second argument colours the dots: `"group"`, `"age"` or any column of your sample
information. Without sample information, [`plot_pca(so.to_wide(clean))`](../functions/explore.md#plot_pca) draws the same chart in
one colour.

## 2. Read the result

<figure class="sg-chart" markdown>
<p class="sg-chart-key">P07 and P33 read low on every protein.</p>
<div class="sg-plot" data-src="../../assets/figures/example_pca.json"><img src="../../assets/figures/example_pca.svg" alt="PCA of the example samples coloured by group: two dots to the left of the others" loading="lazy"></div>
<figcaption markdown>Each dot is one sample.</figcaption>
</figure>

<dl class="sg-terms" aria-label="Terms">
<dt>PC1, PC2</dt><dd>the two directions in which the samples differ most; the share in the axis title is how much of all the variation each one holds.</dd>
</dl>

??? "Dots far away, groups apart or overlapping"

    A dot far from all others is a sample that differs on many proteins, like the outliers in
    [Quality control](quality-control.md). Groups apart: many proteins differ together. Groups
    overlap: the difference, if any, lies in a few proteins; [Compare groups](compare-groups.md)
    finds it.

## 3. Which proteins drive the components

To look at the other samples, leave the two outliers out of the chart (the table stays as it is)
and add the 5 proteins that weigh most as arrows:


```python
plot_pca(table.drop(index=["P07", "P33"]), "group", loadings=5)
```


<figure class="sg-chart" markdown>
<p class="sg-chart-key">Cases and controls overlap.</p>
<div class="sg-plot" data-src="../../assets/figures/example_pca_view.json"><img src="../../assets/figures/example_pca_view.svg" alt="PCA without P07 and P33: cases and controls overlap; five arrows for the proteins that weigh most" loading="lazy"></div>
<figcaption markdown>An arrow points where samples with a high level of that protein lie; a longer arrow weighs more.</figcaption>
</figure>

??? "How it works"

    1. Each protein is centred on its mean and divided by its standard deviation, so every
       protein counts the same, whatever its spread (`scale=False` turns this off).
    2. A missing value is filled with the protein's median. Proteins missing in more than half
       of the samples, or with the same value everywhere, are left out.
    3. The principal components come from a singular value decomposition of this table: PC1 is
       the direction with the largest spread of the samples, PC2 the largest of what is left,
       at a right angle to PC1. The arrows are the proteins' weights (loadings) on the two
       components, stretched to fit the chart.

Colour by a number, other components, the numbers behind the chart ([`pca`](../functions/explore.md#pca)): see
[`pca` and `plot_pca` in Functions](../functions/explore.md).

**Functions on this page:** [`plot_pca`](../functions/explore.md#plot_pca)

??? "Other charts"

    <figure class="sg-chart" markdown>
    <div class="sg-plot" data-src="../../assets/figures/example_pca_loadings.json"><img src="../../assets/figures/example_pca_loadings.svg" alt="PCA of the synthetic data coloured by sex, with the four proteins with the largest weight as arrows" loading="lazy"></div>
    <figcaption markdown>`plot_pca(table, "sex", loadings=4)` on the synthetic data. An arrow points where samples with a high level of that protein lie.</figcaption>
    </figure>

<ol class="sg-route" aria-label="Preprocessing route"><li class="done"><span class="dot"></span><a href="../data-import/">Data import</a></li><li class="done"><span class="dot"></span><a href="../quality-control/">Quality control</a></li><li class="done opt"><span class="dot"></span><a href="../bridging/">Bridging</a></li><li class="done"><span class="dot"></span><a href="../sample-metadata/">Sample information</a></li><li class="done"><span class="dot"></span><a href="../analysis-table/">Analysis table</a></li><li class="here" aria-current="step"><span class="dot"></span>Data exploration</li></ol>

<div class="sg-lessonnav"><a href="../analysis-table/">&larr; Analysis table</a><a href="../compare-groups/">Compare groups: which proteins differ &rarr;</a></div>
