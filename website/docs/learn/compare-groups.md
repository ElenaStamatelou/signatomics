---
title: "Compare groups in Olink data with Python"
description: "Test every protein between groups with compare_groups: Welch's t-test by default, effect sizes with 95% intervals, an FDR over all proteins, and adjustment for age, sex or other covariates; plot_volcano shows them all at once."
hide:
  - toc
---

<p class="eyebrow">Statistical analysis</p>

# Compare groups

<p class="lede sg-sub">Tests every protein between groups and shows which ones differ.</p>

<div class="sg-lead io-stat" role="group" aria-label="compare_groups: from the analysis table and a group column to a results table and a volcano plot">
<div class="lead-side"><p class="io-k">In</p><p class="io-v">Analysis table + a group column</p><p class="io-s">such as case / control</p></div>
<div class="lead-fn"><span class="io-codes"><code><a href="../../functions/stats/#compare_groups">compare_groups</a></code></span><span class="io-arrow" aria-hidden="true">&rarr;</span></div>
<div class="lead-side"><p class="io-k">Out</p><p class="io-v">Results table + volcano plot</p><p class="io-s">one row per protein: difference, p, FDR</p></div>
<div class="lead-ex">
--8<-- "compare-groups.html"
</div>
<p class="io-meta"><strong>You need:</strong> the <a href="../analysis-table/">analysis table</a> · <strong>Time:</strong> 5 min</p>
</div>

## 1. Run it

```python
from signatomics.stats import compare_groups, plot_volcano

result = compare_groups(table, "group", reference="control")
plot_volcano(result)
```

`reference` is the group the others are compared with.

## 2. Read the result

<div class="sg-example" markdown>
<p class="tag">Output</p>

```text
--8<-- "outputs/compare_groups.txt"
```

</div>


<figure class="sg-chart" markdown>
<p class="sg-chart-key">Three proteins differ: IL-17C, OSM and IL6, all higher in cases.</p>
<div class="sg-plot" data-src="../../assets/figures/example_volcano.json"><img src="../../assets/figures/example_volcano.svg" alt="Volcano plot: the difference of every protein against how certain it is; three proteins above the dotted FDR line on the right" loading="lazy"></div>
<figcaption markdown>Each dot is one protein: its difference (right = higher in cases) against how certain it is (higher = more certain). On or above the dotted line the FDR is below 0.05; hover a dot for its numbers.</figcaption>
</figure>

<dl class="sg-terms" aria-label="Terms">
<dt>difference</dt><dd>mean NPX of cases minus mean NPX of controls; NPX is on a log2 scale, so +1 means twice as much.</dd>
<dt>FDR</dt><dd>the p-value corrected for testing 92 proteins at once; below 0.05 counts as a finding.</dd>
<dt>result.table</dt><dd>every protein, with its difference, 95% interval, p-value and FDR.</dd>
</dl>

??? "Why most other dots lean right"

    Two controls, P07 and P33, read low on every protein. They are the outliers found in
    [Quality control](quality-control.md) and [Bridging](bridging.md), and the lessons keep them.
    They pull the control mean down, so 63% of the proteins look higher in cases. Without them it
    is 54%, and the same three proteins stand out:
    [`so.apply_qc(data, drop_samples=["P07", "P33"])`](../functions/quality.md#apply_qc).

## 3. Look at the proteins


```python
from signatomics.eda import plot_proteins

plot_proteins(table, "group", result, reference="control")
```


<figure class="sg-chart" markdown>
<p class="sg-chart-key">The groups overlap, but in all three proteins the cases sit higher.</p>
<div class="sg-plot" data-src="../../assets/figures/example_proteins_split.json"><img src="../../assets/figures/example_proteins_split.svg" alt="Split violins for IL-17C, OSM and IL6: the left half controls, the right half cases, higher in cases" loading="lazy"></div>
<figcaption markdown>The proteins with an FDR below 0.05: controls left, cases right; box = median and quartiles; dots = samples.</figcaption>
</figure>

Box plots: [`plot_proteins`](../functions/explore.md#plot_proteins).

## 4. Adjust for age and sex

```python
from signatomics.stats import plot_volcano_pair

adjusted = compare_groups(table, "group", reference="control", covariates=["age", "sex"])
plot_volcano_pair(result, adjusted)
```

<figure class="sg-chart" markdown>
<p class="sg-chart-key">Adjusted for age and sex, the same three proteins stand out.</p>
<div class="sg-plot" data-src="../../assets/figures/example_volcano_pair.json"><img src="../../assets/figures/example_volcano_pair.svg" alt="Two volcano plots side by side: unadjusted and adjusted for age and sex" loading="lazy"></div>
<figcaption markdown>Unadjusted (left) and adjusted for age and sex (right). On or above the dotted line: FDR below 0.05.</figcaption>
</figure>

Every protein gets the same model, `NPX ~ group + age + sex`. Choose the covariates first. On real data adjusting can change the conclusion: see the
[PAD000040 example](../examples/pad000040.md#sex).

??? "Why one test for every protein"

    Choosing a test per protein after a normality test makes the choice follow the sample size
    more than the data, and mixes different tests in one FDR. Welch's tests allow each group its
    own spread, which keeps the error rate right when groups differ in size and spread.

Three or more groups, a rank-based test or a trend: see [`compare_groups`](../functions/stats.md#compare_groups).

**Functions on this page:** [`compare_groups`](../functions/stats.md#compare_groups) · [`plot_volcano`](../functions/stats.md#plot_volcano) · [`plot_proteins`](../functions/explore.md#plot_proteins) · [`plot_volcano_pair`](../functions/stats.md#plot_volcano_pair)

??? "Other charts"

    <figure class="sg-chart" markdown>
    <div class="sg-plot" data-src="../../assets/figures/example_proteins_violin.json"><img src="../../assets/figures/example_proteins_violin.svg" alt="Violins of IL-17C, OSM and IL6 per group" loading="lazy"></div>
    <figcaption markdown>`plot_proteins(table, "group", ["IL-17C", "OSM", "IL6"], kind="violin", reference="control")`</figcaption>
    </figure>

    <figure class="sg-chart" markdown>
    <div class="sg-plot" data-src="../../assets/figures/example_proteins_box.json"><img src="../../assets/figures/example_proteins_box.svg" alt="Box plots of IL-17C, OSM and IL6 per group" loading="lazy"></div>
    <figcaption markdown>`plot_proteins(table, "group", result, kind="box", reference="control")`</figcaption>
    </figure>

<ol class="sg-route" aria-label="Statistical analysis route"><li class="here" aria-current="step"><span class="dot"></span>Compare groups</li><li><span class="dot"></span><a href="../correlate/">Correlate</a></li></ol>

<div class="sg-lessonnav"><a href="../explore/">&larr; Data exploration</a><a href="../correlate/">Correlate: proteins and a number &rarr;</a></div>
