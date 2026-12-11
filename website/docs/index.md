---
title: "signatomics: biomarker signatures from Olink proteomics in Python"
description: "signatomics: open-source Python tools for Olink (PEA) proteomics. Find the proteins that predict your outcome with nested cross-validation, see what drives each prediction with SHAP, with every step from the NPX file reported."
hide:
  - navigation
  - toc
---

<div class="sg-hero" markdown>
<div class="sg-hero-text" markdown>

<p class="eyebrow">For wet-lab researchers and bioinformaticians with Olink data</p>

From an NPX file to a signature, you normally build the whole pipeline yourself: quality control, bridging, cross-validation, explanations.
{ .sg-problem }

# signatomics is that pipeline, in a few lines of Python { .sg-title }

Know which proteins predict your outcome and why, with charts ready for your paper. No R needed.
{ .lede }

<p class="sg-actions"><a class="sg-button" href="start/">Start now</a><a class="sg-more" href="learn/find-signature/">How the signature works &rarr;</a></p>

</div>

<figure class="sg-chart sg-hero-chart" markdown>
<p class="sg-chart-key">High IL-17C (red dots) pushes a person towards case.</p>
<div class="sg-plot" data-src="assets/figures/example_shap.json"><img src="assets/figures/example_shap.svg" alt="SHAP beeswarm on the synthetic example data: IL-17C, OSM, IL6, TWEAK and HGF drive the prediction of case; one dot per person" loading="eager"></div>
<figcaption markdown>Based on [synthetic data](learn/example-data.md).</figcaption>
</figure>

</div>

## What you can do

<div class="sg-cards">
<a class="sg-card card-ml" href="learn/find-signature/">
--8<-- "io/signature.svg"
<span class="sg-card-k">Machine learning</span>
<span class="sg-card-t">A protein signature</span>
<span class="sg-card-s">Regression or random forest with nested cross-validation, explained with SHAP.</span>
<span class="sg-card-b">Find the proteins that predict your outcome.</span>
<span class="sg-card-f"><code>find_signature</code> <code>explain_signature</code></span>
</a>
<a class="sg-card card-stat" href="learn/compare-groups/">
--8<-- "io/results-volcano.svg"
<span class="sg-card-k">Statistical analysis</span>
<span class="sg-card-t">Group comparison and correlation</span>
<span class="sg-card-s">Adjusted for covariates, corrected for multiple testing (FDR), with a volcano plot.</span>
<span class="sg-card-b">Know which proteins differ, in a table and a chart for your paper.</span>
<span class="sg-card-f"><code>compare_groups</code> <code>correlate</code></span>
</a>
<a class="sg-card card-pre" href="learn/data-import/">
--8<-- "io/report-clean.svg"
<span class="sg-card-k">Preprocessing</span>
<span class="sg-card-t">Clean, bridged data</span>
<span class="sg-card-s">Every Olink export (Target, Explore, Reveal), with every step reported.</span>
<span class="sg-card-b">Trust your data: nothing is removed silently.</span>
<span class="sg-card-f"><code>read_npx</code> <code>apply_qc</code> <code>bridge_plates</code></span>
</a>
</div>

## From NPX file to this chart

```python
import signatomics.olink as so
from signatomics.signature import find_signature, explain_signature, plot_shap

data   = so.read_npx([so.example_npx_file(plate=1), so.example_npx_file(plate=2)])
clean  = so.apply_qc(data)
data   = so.add_sample_info(so.bridge_plates(clean), so.example_sample_file(), on="sample_id")
result = find_signature(so.to_wide(data), "group", positive="case")
plot_shap(explain_signature(result))
```

<p class="sg-made">Made by <a href="https://elenastamatelou.com">Elena Stamatelou</a>, bioinformatician. Free and open source (MIT licence). Questions or ideas? <a href="https://elenastamatelou.com">Get in touch</a>.</p>
