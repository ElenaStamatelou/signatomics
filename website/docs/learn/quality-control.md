---
title: "Quality control of Olink data in Python: qc_report and apply_qc"
description: "qc_report shows what is wrong with your Olink data (QC status, proteins below the LOD, outlier samples); apply_qc removes the control samples, FAIL samples and the samples you choose."
hide:
  - toc
---

<p class="eyebrow">Preprocessing · step 2</p>

# Quality control

<ol class="sg-route" aria-label="Preprocessing route"><li class="done"><span class="dot"></span><a href="../data-import/">Data import</a></li><li class="done here"><span class="dot"></span>Quality control</li><li class="done opt"><span class="dot"></span><a href="../bridging/">Bridging</a></li><li class="done"><span class="dot"></span><a href="../sample-metadata/">Sample information</a></li><li class="done"><span class="dot"></span><a href="../analysis-table/">Analysis table</a></li></ol>

<div class="sg-io" role="group" aria-label="qc_report and apply_qc: from the long table to a quality report and a cleaned table">
<div class="io-card">
--8<-- "io/long-table.svg"
<div><p class="io-k">In</p><p class="io-v">Long table</p><p class="io-s">from Data import</p></div></div>
<div class="io-fn"><span class="io-codes"><code>qc_report</code><code>apply_qc</code></span><span class="io-arrow" aria-hidden="true">&rarr;</span></div>
<div class="io-card">
--8<-- "io/report-clean.svg"
<div><p class="io-k">Out</p><p class="io-v">Report + cleaned table</p><p class="io-s">without control samples, FAIL samples and the samples you choose</p></div></div>
<p class="io-meta"><strong>You need:</strong> the table from <a href="../data-import/">Data import</a> · <strong>Time:</strong> 5 min</p>
</div>

`qc_report` lists the problems and changes nothing. `apply_qc` returns the cleaned copy.

## 1. Run it

```python
data = so.read_npx(so.example_file())
so.qc_report(data)
so.plot_sample_qc(data)
```

## 2. What you get

<div class="sg-example" markdown>
<p class="tag">Output</p>

```text
--8<-- "outputs/qc_report_plate1.txt"
```

</div>

<figure class="sg-chart" markdown>
<div class="sg-plot" data-src="../../assets/figures/example_sample_qc.json"><img src="../../assets/figures/example_sample_qc.svg" alt="Each sample's median against its spread over all proteins; one outlier, P07, far to the left" loading="lazy"></div>
<figcaption markdown>Each dot is one sample: its median NPX against its spread. Shaded area: within 3 SD of the others. P07, far to the left, reads low on every protein.</figcaption>
</figure>

## 3. How to read it

- **[ok] [!] [x]**: fine, look at this, failed.
- **The title**: the samples of the study. Olink's 8 control samples check the run itself and are
  left out.
- **QC status**: Olink's quality flag per sample. PASS: passed. WARN: one of Olink's internal
  controls lies outside its range. FAIL: failed Olink's quality control.
- **below LOD (>75%)**: proteins below the detection limit in more than 75% of the samples. They
  mostly measure background noise.
- **outliers (>3 SD)**: samples whose median or spread over all proteins lies more than 3 standard
  deviations from the others, whatever their QC status. Here P07.

## 4. Clean

```python
clean = so.apply_qc(data, drop_samples=["P07"])
```

<div class="sg-example" markdown>
<p class="tag">Output</p>

```text
--8<-- "outputs/apply_qc_plate1_drop_p07.txt"
```

</div>

`apply_qc` removes the control samples and the FAIL samples.
`drop_samples` removes what you decided: here the outlier P07. WARN samples stay.

<figure class="sg-chart" markdown>
<div class="sg-plot" data-src="../../assets/figures/example_volcano_outliers.json"><img src="../../assets/figures/example_volcano_outliers.svg" alt="Volcano plot with the two broken samples still in: almost every protein leans to the right" loading="lazy"></div>
<figcaption markdown>The [group comparison](compare-groups.md) with P07 and P33 still in: almost every protein looks higher in cases.</figcaption>
</figure>

??? "How it works"

    --8<-- "quality-control.html"

Keep the FAIL samples, remove WARN samples or proteins below the LOD, reports without sample IDs,
and the other charts: see all options of [`qc_report` and `apply_qc`](../functions/quality.md).

<div class="sg-lessonnav"><a href="../data-import/">&larr; Data import</a><a href="../bridging/">Bridging: several plates &rarr;</a></div>
