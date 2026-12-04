---
title: "Bridge Olink plates in Python: bridge_check and bridge_plates"
description: "Put Olink plates on one scale with bridge samples: bridge_check shows the plate shift per protein, bridge_plates adjusts each protein by the median difference of its bridge samples."
hide:
  - toc
---

<p class="eyebrow">Preprocessing · step 3 (multiple plates)</p>

# Bridging

<ol class="sg-route" aria-label="Preprocessing route"><li class="done"><span class="dot"></span><a href="../data-import/">Data import</a></li><li class="done"><span class="dot"></span><a href="../quality-control/">Quality control</a></li><li class="here opt" aria-current="step"><span class="dot"></span>Bridging</li><li><span class="dot"></span><a href="../sample-metadata/">Sample information</a></li><li><span class="dot"></span><a href="../analysis-table/">Analysis table</a></li><li><span class="dot"></span><a href="../explore/">Data exploration</a></li></ol>

<div class="sg-io" role="group" aria-label="bridge_plates: from plates that read differently to plates on one scale">
<div class="io-card">
--8<-- "io/plates-two.svg"
<div><p class="io-k">In</p><p class="io-v">Several plates</p><p class="io-s">each reads slightly differently</p></div></div>
<div class="io-fn"><span class="io-codes"><code><a href="../../functions/bridging/#bridge_plates">bridge_plates</a></code></span><span class="io-arrow" aria-hidden="true">&rarr;</span></div>
<div class="io-card">
--8<-- "io/plates-one.svg"
<div><p class="io-k">Out</p><p class="io-v">One scale</p><p class="io-s">every protein adjusted by its plate shift</p></div></div>
<p class="io-meta"><strong>You need:</strong> a cleaned table with more than one plate (one plate: skip to <a href="../sample-metadata/">Sample information</a>) · <strong>Time:</strong> 5 min</p>
</div>

The **bridge samples**, measured on more than one plate, show how much each plate shifts.

--8<-- "bridging.html"

## 1. Run it

The example comes with a second plate. Read both, clean them, check and bridge:

```python
data = so.read_npx([so.example_npx_file(plate=1), so.example_npx_file(plate=2)])
clean = so.apply_qc(data)
so.bridge_check(clean)
combined = so.bridge_plates(clean)
```

## 2. What you get

<div class="sg-example" markdown>
<p class="tag">Output of bridge_check</p>

```text
--8<-- "outputs/bridge_check.txt"
```

</div>

<div class="sg-example" markdown>
<p class="tag">Output of bridge_plates</p>

```text
--8<-- "outputs/bridge_plates.txt"
```

</div>

<figure class="sg-chart sg-wide" markdown>
<div class="sg-plot" data-src="../../assets/figures/example_bridge_bland_altman.json"><img src="../../assets/figures/example_bridge_bland_altman.svg" alt="Bland-Altman plots of the bridge samples for three proteins, before bridging (top) and after (bottom): the medians move to 0, the spread stays" loading="lazy"></div>
<figcaption markdown>[`so.plot_bridge_bland_altman(clean, combined)`](../functions/bridging.md#plot_bridge_bland_altman). Top: before bridging; bottom: after. Each dot is one bridge sample: Plate 2 minus Plate 1 against the mean of the two. Solid line: the median difference, the plate shift, which bridging brings to 0. Dotted lines: median ± 1.96 robust SD; their width stays the same.</figcaption>
</figure>

<figure class="sg-chart sg-wide" markdown>
<div class="sg-plot" data-src="../../assets/figures/example_bridge_pca.json"><img src="../../assets/figures/example_bridge_pca.svg" alt="PCA of the bridge samples before and after bridging, coloured by plate" loading="lazy"></div>
<figcaption markdown>[`so.plot_bridge_pca(clean, combined)`](../functions/bridging.md#plot_bridge_pca). Each line joins one bridge sample's two measurements. Before bridging they lie apart; after bridging the plates overlap.</figcaption>
</figure>

## 3. How to read it

- **Plate 2**: reads higher than Plate 1 by 0.51 NPX (median), by a different amount for each
  protein.
- **Bland-Altman**: one column per protein. Before bridging, the solid line away from 0 is that
  protein's plate shift; after bridging it lies on 0. The dotted lines show how closely the bridge
  samples agree; bridging moves them with the shift and leaves their width, because it corrects
  the plate and not the noise of single measurements. The chart shows
  three proteins: the largest shift up, about no shift, and the largest shift down. Choose your own with
  `proteins=[...]`.
- **shift differently**: P33 moves unlike the other bridge samples. It stays: each protein's
  adjustment is a median over all bridge samples, and with or without P33 the adjustments differ
  by 0.04 NPX (median over the proteins).
- **adjusted**: each protein gets its own adjustment factor. It cancels the median difference of
  its bridge samples (plate minus reference).
- **originals**: the values before bridging stay in the columns `NPX_unbridged` and
  `LOD_unbridged`.

Choose the reference plate or the bridge samples, bridge projects, save the adjustment factors:
see all options of [`bridge_check` and `bridge_plates`](../functions/bridging.md).

**Functions on this page:** [`read_npx`](../functions/reading.md#read_npx) · [`example_npx_file`](../functions/example-data.md#example_npx_file) · [`apply_qc`](../functions/quality.md#apply_qc) · [`bridge_check`](../functions/bridging.md#bridge_check) · [`bridge_plates`](../functions/bridging.md#bridge_plates)

??? "Other charts"

    <figure class="sg-chart" markdown>
    <div class="sg-plot" data-src="../../assets/figures/example_bridge_shift.json"><img src="../../assets/figures/example_bridge_shift.svg" alt="Per protein: the bridge-sample differences between plate 2 and the reference, with their median and middle 50%" loading="lazy"></div>
    <figcaption markdown>[`plot_bridge_shift(clean)`](../functions/bridging.md#plot_bridge_shift) before bridging. Each dot: a bridge sample's difference from the reference plate; 0 = lined up.</figcaption>
    </figure>

    <figure class="sg-chart" markdown>
    <div class="sg-plot" data-src="../../assets/figures/example_bridge_scatter.json"><img src="../../assets/figures/example_bridge_scatter.svg" alt="Three panels: bridge samples, NPX on the reference plate against plate 2, for IL6, CCL4 and HGF" loading="lazy"></div>
    <figcaption markdown>[`plot_bridge_scatter(clean, ["IL6", "CCL4", "HGF"])`](../functions/bridging.md#plot_bridge_scatter). On the dashed line both plates agree; dotted lines: the LOD per plate.</figcaption>
    </figure>

<div class="sg-lessonnav"><a href="../quality-control/">&larr; Quality control</a><a href="../sample-metadata/">Sample information: add your clinical data &rarr;</a></div>
