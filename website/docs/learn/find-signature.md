---
title: "Find a biomarker signature in Olink data with Python"
description: "find_signature chooses a small set of proteins that predicts an outcome, with nested cross-validation for an honest estimate of how well it predicts new people; explain_signature shows with SHAP values what drives each prediction."
hide:
  - toc
---

<p class="eyebrow">Machine learning</p>

# Find a signature

<p class="lede sg-sub">Finds the few proteins that together predict an outcome, tested on people the model has not seen.</p>

<div class="sg-lead io-ml" role="group" aria-label="find_signature: from the analysis table and an outcome to a signature and its performance">
<div class="lead-side"><p class="io-k">In</p><p class="io-v">Analysis table + an outcome</p><p class="io-s">such as case / control</p></div>
<div class="lead-fn"><span class="io-codes"><code><a href="../../functions/signature/#find_signature">find_signature</a></code></span><span class="io-arrow" aria-hidden="true">&rarr;</span></div>
<div class="lead-side"><p class="io-k">Out</p><p class="io-v">Signature + performance + SHAP</p><p class="io-s">the proteins that predict the outcome; AUC; what drives each prediction</p></div>
<div class="lead-ex">
--8<-- "find-signature.html"
</div>
<p class="io-meta"><strong>You need:</strong> the <a href="../analysis-table/">analysis table</a> · <strong>Time:</strong> 10 min</p>
</div>

## 1. Run it

```python
from signatomics.signature import (find_signature, plot_signature_performance,
                                   plot_selection_frequency)

result = find_signature(table, "group", positive="case")
plot_signature_performance(result)
plot_selection_frequency(result)
```

`table` is the [analysis table](analysis-table.md). `positive` is the group to predict.

## 2. Read the result

<div class="sg-example" markdown>
<p class="tag">Output</p>

```text
--8<-- "outputs/find_signature.txt"
```

</div>

<figure class="sg-chart" markdown>
<p class="sg-chart-key">The signature: IL-17C, OSM, IL6 and TWEAK.</p>
<div class="sg-plot" data-src="../../assets/figures/example_selection_frequency.json"><img src="../../assets/figures/example_selection_frequency.svg" alt="How often each protein was chosen across the 25 folds; IL-17C, OSM, IL6 and TWEAK in the signature" loading="lazy"></div>
<figcaption markdown>Which proteins were chosen, and how often over the 25 folds.</figcaption>
</figure>

<dl class="sg-terms" aria-label="Terms">
<dt>AUC</dt><dd>how often a random case is ranked above a random control: 0.98 means 98 times in 100; 0.5 is a coin toss, 1 is perfect.</dd>
<dt>signature</dt><dd>the proteins chosen in at least half of the folds.</dd>
</dl>

??? "Why IL-17C, OSM and IL6 are chosen in every fold"

    They are the three proteins the [example data](example-data.md) make clearly higher in
    cases.

## 3. Explain the signature (SHAP)


```python
from signatomics.signature import explain_signature, plot_shap

shap = explain_signature(result)
plot_shap(shap)
```

<div class="sg-example" markdown>
<p class="tag">Output</p>

```text
--8<-- "outputs/explain_signature.txt"
```

</div>


<figure class="sg-chart" markdown>
<p class="sg-chart-key">High IL-17C (red dots) pushes a person towards case.</p>
<div class="sg-plot" data-src="../../assets/figures/example_shap.json"><img src="../../assets/figures/example_shap.svg" alt="SHAP beeswarm: IL-17C, OSM, IL6 and TWEAK, one dot per person; high levels push towards case" loading="lazy"></div>
<figcaption markdown>Each dot is one person. Colour: protein level, blue low, red high.</figcaption>
</figure>

- **SHAP value**: how much one protein moved one person's prediction, for people the model had
  not seen.
- **IL-17C at the top** moves the predictions most: a high level (red, right) pushes towards case.
  TWEAK, close to the line, adds little.

Adjust for age and sex, predict three or more groups or a number, or predict new people: see all
options of [`find_signature`](../functions/signature.md#find_signature).

**Functions on this page:** [`find_signature`](../functions/signature.md#find_signature) · [`plot_signature_performance`](../functions/signature.md#plot_signature_performance) · [`plot_selection_frequency`](../functions/signature.md#plot_selection_frequency) · [`explain_signature`](../functions/signature.md#explain_signature) · [`plot_shap`](../functions/signature.md#plot_shap)

??? "Other charts"

    <figure class="sg-chart" markdown>
    <div class="sg-plot" data-src="../../assets/figures/example_signature_performance.json"><img src="../../assets/figures/example_signature_performance.svg" alt="ROC curves of logistic regression and random forest, both close to the top-left corner" loading="lazy"></div>
    <figcaption markdown>The ROC curve of each model: closer to the top-left corner is better. Line: mean over 5 repeats; band: range.</figcaption>
    </figure>

<ol class="sg-route" aria-label="Machine learning route"><li class="here" aria-current="step"><span class="dot"></span>Find a signature</li><li><span class="dot"></span><a href="../check-signature/">Check the signature</a></li></ol>

<div class="sg-lessonnav"><a href="../correlate/">&larr; Correlate</a><a href="../check-signature/">Check the signature: what each protein adds &rarr;</a></div>
