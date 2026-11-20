---
title: "signatomics: biomarker signatures from Olink proteomics in Python"
description: "signatomics: open-source Python tools for Olink (PEA) proteomics. Find the proteins that predict your outcome with nested cross-validation, see what drives each prediction with SHAP, with every step from the NPX file reported."
hide:
  - navigation
  - toc
---

<div class="sg-hero" markdown>
<div class="sg-hero-text" markdown>

<p class="eyebrow">Python tools for Olink (PEA) proteomics</p>

# Find the proteins that predict your outcome { .sg-title }

From your NPX file to a biomarker signature, explained with SHAP, in charts ready for your paper.
{ .lede }

For wet-lab researchers and bioinformaticians.
{ .sg-for }

<p class="sg-actions"><a class="sg-button" href="start/">Your first analysis</a><a class="sg-more" href="learn/find-signature/">How the signature works &rarr;</a></p>

</div>

<figure class="sg-chart sg-hero-chart" markdown>
<div class="sg-plot" data-src="assets/figures/example_shap.json"><img src="assets/figures/example_shap.svg" alt="SHAP beeswarm on the synthetic example data: IL-17C, OSM, IL6 and TWEAK drive the prediction of case; one dot per person" loading="eager"></div>
<figcaption markdown>Synthetic [example data](learn/example-data.md) that comes with signatomics: what predicts case. One dot per person.</figcaption>
</figure>

</div>

## From NPX file to this chart

```python
import signatomics.olink as so
from signatomics.signature import find_signature, explain_signature, plot_shap

clean  = so.apply_qc(so.example_data(), drop_samples={"P07": "Plate 1", "P33": "Plate 2"})
data   = so.add_sample_info(so.bridge_plates(clean), so.example_samples(), on="sample_id")
result = find_signature(so.to_wide(data), "group", positive="case")
plot_shap(explain_signature(result))
```

## What you can do

<div class="sg-cards">
<a class="sg-card card-ml" href="learn/find-signature/">
--8<-- "io/signature.svg"
<span class="sg-card-k">Machine learning</span>
<span class="sg-card-t">A protein signature</span>
<span class="sg-card-s">The few proteins that predict your outcome, explained.</span>
<span class="sg-card-f"><code>find_signature</code> <code>explain_signature</code></span>
</a>
<a class="sg-card card-stat" href="learn/compare-groups/">
--8<-- "io/results-volcano.svg"
<span class="sg-card-k">Statistical analysis</span>
<span class="sg-card-t">Which proteins differ</span>
<span class="sg-card-s">Compare groups and correlate, adjusted for covariates.</span>
<span class="sg-card-f"><code>compare_groups</code> <code>correlate</code></span>
</a>
<a class="sg-card card-pre" href="learn/data-import/">
--8<-- "io/report-clean.svg"
<span class="sg-card-k">Preprocessing</span>
<span class="sg-card-t">Clean, bridged data</span>
<span class="sg-card-s">Read, check and bridge NPX data.</span>
<span class="sg-card-f"><code>read_npx</code> <code>apply_qc</code> <code>bridge_plates</code></span>
</a>
</div>

<ul class="sg-why" aria-label="Why signatomics">
<li><svg class="sg-why-icon" aria-hidden="true" fill="currentColor" xmlns="http://www.w3.org/2000/svg" viewBox="0 0 24 24"><path d="M19 3h-4.18C14.4 1.84 13.3 1 12 1s-2.4.84-2.82 2H5a2 2 0 0 0-2 2v14a2 2 0 0 0 2 2h14a2 2 0 0 0 2-2V5a2 2 0 0 0-2-2m-7 0a1 1 0 0 1 1 1 1 1 0 0 1-1 1 1 1 0 0 1-1-1 1 1 0 0 1 1-1M7 7h10V5h2v14H5V5h2zm.5 6.5L9 12l2 2 4.5-4.5L17 11l-6 6z"/></svg> <span><strong>Every step reported</strong> nothing removed silently</span></li>
<li><svg class="sg-why-icon" aria-hidden="true" fill="currentColor" xmlns="http://www.w3.org/2000/svg" viewBox="0 0 24 24"><path d="M14 2H6a2 2 0 0 0-2 2v16a2 2 0 0 0 2 2h12a2 2 0 0 0 2-2V8zm4 18H6V4h7v5h5zm-8-7H7v-2h3zm4 0h-3v-2h3zm-4 3H7v-2h3zm4 0h-3v-2h3zm-4 3H7v-2h3zm4 0h-3v-2h3z"/></svg> <span><strong>Every Olink export</strong> Target, Explore, Reveal</span></li>
<li><svg class="sg-why-icon" aria-hidden="true" fill="currentColor" xmlns="http://www.w3.org/2000/svg" viewBox="0 0 24 24"><path d="M2 2h2v18h18v2H2zm7 8a3 3 0 0 1 3 3 3 3 0 0 1-3 3 3 3 0 0 1-3-3 3 3 0 0 1 3-3m4-8a3 3 0 0 1 3 3 3 3 0 0 1-3 3 3 3 0 0 1-3-3 3 3 0 0 1 3-3m5 10a3 3 0 0 1 3 3 3 3 0 0 1-3 3 3 3 0 0 1-3-3 3 3 0 0 1 3-3"/></svg> <span><strong>Publication-ready charts</strong> one style, interactive</span></li>
<li><svg class="sg-why-icon" aria-hidden="true" fill="currentColor" xmlns="http://www.w3.org/2000/svg" viewBox="0 0 24 24"><path d="M15.41 22h-.19a.46.46 0 0 1-.26-.27l-2.22-5.8c-.09-.24.03-.51.26-.61.71-.26 1.28-.82 1.58-1.49.64-1.43 0-3.1-1.43-3.74s-3.1 0-3.74 1.41c-.3.71-.32 1.5-.05 2.19.3.74.89 1.31 1.64 1.59.24.09.37.36.28.61L9 21.69c-.04.12-.13.22-.25.27-.12.04-.25.04-.36 0C3.24 19.97.67 14.18 2.66 9.03s7.78-7.72 12.93-5.73c2.47.96 4.46 2.85 5.54 5.27a9.9 9.9 0 0 1 .2 7.65c-1.01 2.66-3.1 4.78-5.75 5.78zM12 3.59c-4.97-.13-9.1 3.8-9.23 8.77a9.01 9.01 0 0 0 5.55 8.54l1.89-4.9c-1.83-1-2.52-3.28-1.53-5.11a3.784 3.784 0 0 1 5.11-1.53 3.775 3.775 0 0 1 0 6.64l1.89 4.93a9.11 9.11 0 0 0 4.76-5c1.84-4.62-.4-9.85-5.02-11.7A9.1 9.1 0 0 0 12 3.59"/></svg> <span><strong>Free and open source</strong> MIT licence</span></li>
</ul>
