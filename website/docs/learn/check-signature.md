---
title: "Check a biomarker signature: protein contributions, learning and selection curves"
description: "Check a signature from Olink data: what each protein adds (protein_contributions), whether more people would help (learning_curve), and how many proteins are enough (selection_curve)."
hide:
  - toc
---

<p class="eyebrow">Machine learning · step 2</p>

# Check the signature

<ol class="sg-route" aria-label="Machine learning route"><li class="done"><span class="dot"></span><a href="../find-signature/">Find a signature</a></li><li class="here" aria-current="step"><span class="dot"></span>Check the signature</li></ol>

<div class="sg-io io-ml" role="group" aria-label="protein_contributions, learning_curve and selection_curve: three checks on a signature">
<div class="io-card">
--8<-- "io/signature.svg"
<div><p class="io-k">In</p><p class="io-v">A signature</p><p class="io-s">from Find a signature</p></div></div>
<div class="io-fn"><span class="io-many">3 functions</span><span class="io-arrow" aria-hidden="true">&rarr;</span></div>
<div class="io-card">
--8<-- "io/curves.svg"
<div><p class="io-k">Out</p><p class="io-v">Three checks</p><p class="io-s">what each protein adds; whether more people or more proteins would help</p></div></div>
<p class="io-meta"><strong>Functions:</strong> <code>protein_contributions</code>, <code><a href="../../functions/signature/#learning_curve">learning_curve</a></code>, <code><a href="../../functions/signature/#selection_curve">selection_curve</a></code> · <strong>You need:</strong> the result of <a href="../find-signature/">Find a signature</a> · <strong>Time:</strong> 10 min</p>
</div>

Three checks: what each protein adds, whether more people would help, and how many proteins are
enough.

--8<-- "check-signature.html"

## 1. Run it

```python
from signatomics.signature import (protein_contributions, learning_curve, selection_curve,
                                   plot_contributions, plot_curve)

plot_contributions(protein_contributions(result))
plot_curve(learning_curve(result))
plot_curve(selection_curve(result))
```

Each check reruns the folds of [`find_signature`](../functions/signature.md#find_signature): one to two minutes on the example.

## 2. What you get

<div class="sg-example" markdown>
<p class="tag">Output</p>

```text
--8<-- "outputs/protein_contributions.txt"
```

```text
--8<-- "outputs/learning_curve.txt"
```

```text
--8<-- "outputs/selection_curve.txt"
```

</div>

<figure class="sg-chart" markdown>
<div class="sg-plot" data-src="../../assets/figures/example_contributions.json"><img src="../../assets/figures/example_contributions.svg" alt="Each protein's AUC alone and the panel's AUC without it" loading="lazy"></div>
<figcaption markdown>What each protein adds: its AUC alone (ochre) and the panel's AUC without it (navy). Dotted line: the full panel.</figcaption>
</figure>

<figure class="sg-chart" markdown>
<div class="sg-plot" data-src="../../assets/figures/example_learning_curve.json"><img src="../../assets/figures/example_learning_curve.svg" alt="Learning curve: the AUC rises with the number of training people, then levels off" loading="lazy"></div>
<figcaption markdown>Learning curve: the AUC against the number of training people, with its 95% interval.</figcaption>
</figure>

<figure class="sg-chart" markdown>
<div class="sg-plot" data-src="../../assets/figures/example_selection_curve.json"><img src="../../assets/figures/example_selection_curve.svg" alt="Selection curve: the AUC peaks at three proteins" loading="lazy"></div>
<figcaption markdown>Selection curve: the AUC against the number of proteins kept, with its 95% interval.</figcaption>
</figure>

## 3. How to read it

- **What each protein adds**: IL-17C is the strongest alone, and the panel misses it most.
- **Would more people help?** The learning curve is flat at the right (the last step in the output):
  more people would add little.
- **How many proteins are enough?** The selection curve peaks at 3 proteins.
- **Together**: IL-17C, OSM and IL6 carry the signature.

The table behind each check and every option: see [`protein_contributions`, [`learning_curve`](../functions/signature.md#learning_curve) and
`selection_curve`](../functions/signature.md).

**Functions on this page:** [`plot_contributions`](../functions/signature.md#plot_contributions) · [`protein_contributions`](../functions/signature.md#protein_contributions) · [`plot_curve`](../functions/signature.md#plot_curve) · [`learning_curve`](../functions/signature.md#learning_curve) · [`selection_curve`](../functions/signature.md#selection_curve)

<div class="sg-lessonnav"><a href="../find-signature/">&larr; Find a signature</a><a href="../../examples/">Case studies: real Olink data &rarr;</a></div>
