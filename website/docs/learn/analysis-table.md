---
title: "The analysis table: Olink data with one row per sample in Python"
description: "to_wide turns the long NPX table into the analysis table: one row per sample, one column per protein, your sample information in front. Every statistics and machine learning function uses it."
hide:
  - toc
---

<p class="eyebrow">Preprocessing · step 5</p>

# Analysis table

<ol class="sg-route" aria-label="Preprocessing route"><li class="done"><span class="dot"></span><a href="../data-import/">Data import</a></li><li class="done"><span class="dot"></span><a href="../quality-control/">Quality control</a></li><li class="done opt"><span class="dot"></span><a href="../bridging/">Bridging</a></li><li class="done"><span class="dot"></span><a href="../sample-metadata/">Sample information</a></li><li class="here" aria-current="step"><span class="dot"></span>Analysis table</li><li><span class="dot"></span><a href="../explore/">Data exploration</a></li></ol>

<div class="sg-io" role="group" aria-label="to_wide: from the long table to the analysis table">
<div class="io-card">
--8<-- "io/long-table.svg"
<div><p class="io-k">In</p><p class="io-v">Long table</p><p class="io-s">one row per sample and protein</p></div></div>
<div class="io-fn"><span class="io-codes"><code><a href="../../functions/analysis-table/#to_wide">to_wide</a></code></span><span class="io-arrow" aria-hidden="true">&rarr;</span></div>
<div class="io-card">
--8<-- "io/wide-table.svg"
<div><p class="io-k">Out</p><p class="io-v">Analysis table</p><p class="io-s">one row per sample, one column per protein; sample information in front (shaded)</p></div></div>
<p class="io-meta"><strong>You need:</strong> a cleaned table with sample information (<a href="../sample-metadata/">Sample information</a>) · <strong>Time:</strong> 2 min</p>
</div>

Every statistics and machine learning function uses this table.

--8<-- "analysis-table.html"

## 1. Run it

```python
table = so.to_wide(data)
table.head()
```

## 2. What you get

<div class="sg-example" markdown>
<p class="tag">Output</p>

```text
--8<-- "outputs/to_wide.txt"
```

</div>

```text
--8<-- "outputs/analysis_table_head.txt"
```

## 3. How to read it

- **result**: 59 samples, each one row, so every sample counts once in the statistics.
- **averaged**: the 12 bridge samples were measured on both plates; their two bridged values are
  averaged.
- Olink's control samples are left out.

The table of values below the LOD, and every option: see [`to_wide`](../functions/analysis-table.md#to_wide).

**Functions on this page:** [`to_wide`](../functions/analysis-table.md#to_wide)

<div class="sg-lessonnav"><a href="../sample-metadata/">&larr; Sample information</a><a href="../explore/">Data exploration: PCA &rarr;</a></div>
