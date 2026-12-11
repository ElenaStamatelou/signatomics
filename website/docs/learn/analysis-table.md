---
title: "The analysis table: Olink data with one row per sample in Python"
description: "to_wide turns the long NPX table into the analysis table: one row per sample, one column per protein, your sample information in front. Every statistics and machine learning function uses it."
hide:
  - toc
---

<p class="eyebrow">Preprocessing</p>

# Analysis table

<p class="lede sg-sub">Every statistics and machine learning function uses this table.</p>

<div class="sg-lead" role="group" aria-label="to_wide turns the long table, one row per sample and protein, into the analysis table: one row per sample, one column per protein">
<div class="lead-side">
<p class="io-k">In</p><p class="io-v">Long table</p><p class="io-s">one row per sample and protein</p>
<table class="lead-tab">
<thead><tr><th>SampleID</th><th>Assay</th><th>NPX</th><th>group</th></tr></thead>
<tbody>
<tr><td class="a">P01</td><td>IL8</td><td class="a">4.3</td><td>control</td></tr>
<tr><td class="a">P01</td><td>IL6</td><td class="a">3.1</td><td>control</td></tr>
<tr><td>P02</td><td>IL8</td><td>6.8</td><td>case</td></tr>
<tr><td>P02</td><td>IL6</td><td>4.9</td><td>case</td></tr>
</tbody></table>
</div>
<div class="lead-fn"><code><a href="../../functions/analysis-table/#to_wide">to_wide</a></code><span class="io-arrow" aria-hidden="true">&rarr;</span></div>
<div class="lead-side">
<p class="io-k">Out</p><p class="io-v">Analysis table</p><p class="io-s">one row per sample, one column per protein</p>
<table class="lead-tab">
<thead><tr><th>sample</th><th>group</th><th>IL8</th><th>IL6</th></tr></thead>
<tbody>
<tr><td class="a">P01</td><td>control</td><td class="a">4.3</td><td class="a">3.1</td></tr>
<tr><td>P02</td><td>case</td><td>6.8</td><td>4.9</td></tr>
</tbody></table>
</div>
<p class="lead-note">Highlighted: sample P01. Its two rows become one row. Values are synthetic.</p>
<p class="io-meta"><strong>You need:</strong> a cleaned table with sample information (<a href="../sample-metadata/">Sample information</a>) · <strong>Time:</strong> 2 min</p>
</div>

## 1. Run it

```python
table = so.to_wide(data)
table.head()
```

## 2. Read the result

<div class="sg-example" markdown>
<p class="tag">Output</p>

```text
--8<-- "outputs/to_wide.txt"
```

</div>

```text
--8<-- "outputs/analysis_table_head.txt"
```

<dl class="sg-terms" aria-label="Terms">
<dt>result</dt><dd>one row per sample, so every sample counts once in the statistics; Olink's control samples are left out.</dd>
<dt>averaged</dt><dd>samples measured on both plates (the bridge samples); their two bridged values are averaged.</dd>
</dl>

The table of values below the LOD, and every option: see [`to_wide`](../functions/analysis-table.md#to_wide).

**Functions on this page:** [`to_wide`](../functions/analysis-table.md#to_wide)

<ol class="sg-route" aria-label="Preprocessing route"><li class="done"><span class="dot"></span><a href="../data-import/">Data import</a></li><li class="done"><span class="dot"></span><a href="../quality-control/">Quality control</a></li><li class="done opt"><span class="dot"></span><a href="../bridging/">Bridging</a></li><li class="done"><span class="dot"></span><a href="../sample-metadata/">Sample information</a></li><li class="here" aria-current="step"><span class="dot"></span>Analysis table</li><li><span class="dot"></span><a href="../explore/">Data exploration</a></li></ol>

<div class="sg-lessonnav"><a href="../sample-metadata/">&larr; Sample information</a><a href="../explore/">Data exploration: PCA &rarr;</a></div>
