---
title: "Correlate Olink proteins with a continuous variable in Python"
description: "Correlate every protein with a continuous variable (age, BMI, a lab value) with correlate: Spearman by default, with 95% intervals and an FDR over all proteins."
hide:
  - toc
---

<p class="eyebrow">Statistical analysis</p>

# Correlate

<p class="lede sg-sub">Shows which proteins rise or fall with a number.</p>

<div class="sg-lead io-stat" role="group" aria-label="correlate: from the analysis table and a number column to a results table and a volcano plot">
<div class="lead-side"><p class="io-k">In</p><p class="io-v">Analysis table + a number column</p><p class="io-s">such as age, BMI or a lab value</p></div>
<div class="lead-fn"><span class="io-codes"><code><a href="../../functions/stats/#correlate">correlate</a></code></span><span class="io-arrow" aria-hidden="true">&rarr;</span></div>
<div class="lead-side"><p class="io-k">Out</p><p class="io-v">Results table + volcano plot</p><p class="io-s">one row per protein: correlation, p, FDR</p></div>
<div class="lead-ex">
--8<-- "correlate.html"
</div>
<p class="io-meta"><strong>You need:</strong> the <a href="../analysis-table/">analysis table</a> · <strong>Time:</strong> 3 min</p>
</div>

## 1. Run it

```python
from signatomics.stats import correlate, plot_volcano

result = correlate(table, "age")
plot_volcano(result)
```

## 2. Read the result

<div class="sg-example" markdown>
<p class="tag">Output</p>

```text
--8<-- "outputs/correlate.txt"
```

</div>


<figure class="sg-chart" markdown>
<p class="sg-chart-key">No protein correlates with age: in the synthetic data, age plays no role.</p>
<div class="sg-plot" data-src="../../assets/figures/example_volcano_age.json"><img src="../../assets/figures/example_volcano_age.svg" alt="Volcano plot of the correlation with age: no protein passes the FDR" loading="lazy"></div>
<figcaption markdown>Each dot is one protein: its correlation with age against how certain it is.</figcaption>
</figure>

<dl class="sg-terms" aria-label="Terms">
<dt>r</dt><dd>the Spearman correlation, from -1 (falls with age) to +1 (rises with age).</dd>
<dt>FDR</dt><dd>the p-value corrected for testing 92 proteins at once, as in <a href="../compare-groups/#2-read-the-result">Compare groups</a>.</dd>
<dt>result.table</dt><dd>every protein, with its r, 95% interval, p-value and FDR.</dd>
</dl>

Pearson instead of Spearman, samples without a value, and the columns of `result.table`: see all
options of [`correlate`](../functions/stats.md#correlate).

**Functions on this page:** [`correlate`](../functions/stats.md#correlate) · [`plot_volcano`](../functions/stats.md#plot_volcano)

<ol class="sg-route" aria-label="Statistical analysis route"><li class="done"><span class="dot"></span><a href="../compare-groups/">Compare groups</a></li><li class="here" aria-current="step"><span class="dot"></span>Correlate</li></ol>

<div class="sg-lessonnav"><a href="../compare-groups/">&larr; Compare groups</a><a href="../find-signature/">Find a signature: predict the outcome &rarr;</a></div>
