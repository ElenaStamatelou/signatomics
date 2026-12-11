---
title: "Quality control of Olink data in Python: qc_report and apply_qc"
description: "qc_report shows what is wrong with your Olink data (QC status, proteins below the LOD, outlier samples); apply_qc removes the control samples and FAIL samples, and the samples or proteins you choose."
hide:
  - toc
---

<p class="eyebrow">Preprocessing</p>

# Quality control

<p class="lede sg-sub"><code>qc_report</code> lists problems and changes nothing; <code>apply_qc</code> returns a cleaned copy.</p>

<div class="sg-lead" role="group" aria-label="qc_report and apply_qc: from the long table to a quality report and a cleaned table">
<div class="lead-side"><p class="io-k">In</p><p class="io-v">Long table</p><p class="io-s">from Data import</p></div>
<div class="lead-fn"><span class="io-codes"><code><a href="../../functions/quality/#qc_report">qc_report</a></code><code>apply_qc</code></span><span class="io-arrow" aria-hidden="true">&rarr;</span></div>
<div class="lead-side"><p class="io-k">Out</p><p class="io-v">Report + cleaned table</p><p class="io-s">without control samples and FAIL samples</p></div>
<div class="lead-ex">
--8<-- "quality-control.html"
</div>
<p class="io-meta"><strong>You need:</strong> the table from <a href="../data-import/">Data import</a> · <strong>Time:</strong> 5 min</p>
</div>

## 1. Run it

```python
data = so.read_npx(so.example_npx_file(plate=1))
so.qc_report(data)
so.plot_sample_qc(data)
so.plot_npx_strip(data, group="group", samples=so.example_sample_file(), on="sample_id")
```

## 2. Read the result

<div class="sg-example" markdown>
<p class="tag">Output</p>

```text
--8<-- "outputs/qc_report_plate1.txt"
```

</div>


<figure class="sg-chart" markdown>
<p class="sg-chart-key">P07 reads low on every protein.</p>
<div class="sg-plot" data-src="../../assets/figures/example_sample_qc.json"><img src="../../assets/figures/example_sample_qc.svg" alt="Each sample's median against its spread over all proteins; one outlier, P07, far to the left" loading="lazy"></div>
<figcaption markdown>Each dot is one sample: its median NPX against its spread. Shaded area: within 3 SD of the others.</figcaption>
</figure>

<dl class="sg-terms" aria-label="Terms">
<dt>[ok] [!] [x]</dt><dd>fine, look at this, failed.</dd>
<dt>the title</dt><dd>the study samples; Olink's 8 control samples are left out.</dd>
<dt>QC status</dt><dd>Olink's flag per sample. WARN: an internal control lies outside its range. FAIL: failed Olink's quality control.</dd>
<dt>below LOD (&gt;75%)</dt><dd>proteins below the detection limit in more than 75% of the samples; they mostly measure background noise.</dd>
<dt>outliers (&gt;3 SD)</dt><dd>samples whose median or spread over all proteins lies more than 3 standard deviations from the others, whatever their QC status.</dd>
</dl>

??? "Groups at different heights in the strip"

    In the strip chart (under Other charts), groups at different heights may differ; [Compare
    groups](compare-groups.md) tests it.

## 3. Clean

```python
clean = so.apply_qc(data)
```

<div class="sg-example" markdown>
<p class="tag">Output</p>

```text
--8<-- "outputs/apply_qc_plate1.txt"
```

</div>

`apply_qc` removes the control samples and the FAIL samples (here P20). WARN samples and the
outlier P07 stay; the box "Why outliers and proteins below the LOD stay" explains why. The lessons keep P07.

To remove samples or proteins yourself, for a reason such as a known lab problem:

```python
clean = so.apply_qc(data, drop_samples=["P07"], drop_proteins=["IL2"])
```

??? "With groups: two more checks"

    `qc_report(data, group="group", samples=so.example_sample_file(), on="sample_id")` adds two lines
    to the report.

    - **Group missing from a plate**: a group never measured on a plate that holds at least 5
      samples. Plate differences could then look like group differences.
    - **LOD by group**: proteins below the LOD far more often in one group than in another (by 30
      percentage points or more).

    Why a group missing from a plate matters:

    --8<-- "group-plate.html"

??? "Why outliers and proteins below the LOD stay"

    An outlier points to a technical problem (dilution, haemolysis, a pipetting error), or to real
    biology. If you decide to remove one, use `apply_qc(drop_samples=[...])`, so that the removal
    is reported.

    Proteins below the LOD in more than 75% of the samples are reported and kept. A protein below
    the LOD in one group and above it in another can be a biomarker, and proteins without
    information drop out of the analysis anyway. To remove them, set
    [`max_below_lod`](../functions/quality.md#apply_qc) after looking at the LOD by group.

Keeping FAIL samples or removing WARN samples: see [`qc_report` and `apply_qc`](../functions/quality.md).

**Functions on this page:** [`read_npx`](../functions/reading.md#read_npx) · [`example_npx_file`](../functions/example-data.md#example_npx_file) · [`qc_report`](../functions/quality.md#qc_report) · [`plot_sample_qc`](../functions/quality.md#plot_sample_qc) · [`plot_npx_strip`](../functions/quality.md#plot_npx_strip) · [`example_sample_file`](../functions/example-data.md#example_sample_file) · [`apply_qc`](../functions/quality.md#apply_qc)

??? "Other charts"

    <figure class="sg-chart" markdown>
    <div class="sg-plot" data-src="../../assets/figures/example_npx_strip_groups.json"><img src="../../assets/figures/example_npx_strip_groups.svg" alt="Every NPX value per protein as a dot, cases and controls side by side, with the detection limit as a short red dash" loading="lazy"></div>
    <figcaption markdown>Cases and controls side by side. Red dash: the detection limit; hollow dots: below it; shaded: below it in more than 75% of the values.</figcaption>
    </figure>

    <figure class="sg-chart" markdown>
    <div class="sg-plot" data-src="../../assets/figures/example_below_lod_by_group.json"><img src="../../assets/figures/example_below_lod_by_group.svg" alt="Grouped horizontal bars: share below the detection limit per protein for each group" loading="lazy"></div>
    <figcaption markdown>[`plot_below_lod(data, group="group", samples=so.example_sample_file(), on="sample_id")`](../functions/quality.md#plot_below_lod). The proteins at the top are detectable in one group much more often than in the other.</figcaption>
    </figure>

    <figure class="sg-chart" markdown>
    <div class="sg-plot" data-src="../../assets/figures/example_group_by_plate.json"><img src="../../assets/figures/example_group_by_plate.svg" alt="Stacked bars: how many samples of each group were measured on plate 1, plate 2 or both" loading="lazy"></div>
    <figcaption markdown>[`plot_group_by_plate(data, "group", samples=so.example_sample_file(), on="sample_id")`](../functions/quality.md#plot_group_by_plate): both groups are measured on both plates.</figcaption>
    </figure>

<ol class="sg-route" aria-label="Preprocessing route"><li class="done"><span class="dot"></span><a href="../data-import/">Data import</a></li><li class="here" aria-current="step"><span class="dot"></span>Quality control</li><li class="opt"><span class="dot"></span><a href="../bridging/">Bridging</a></li><li><span class="dot"></span><a href="../sample-metadata/">Sample information</a></li><li><span class="dot"></span><a href="../analysis-table/">Analysis table</a></li><li><span class="dot"></span><a href="../explore/">Data exploration</a></li></ol>

<div class="sg-lessonnav"><a href="../data-import/">&larr; Data import</a><a href="../bridging/">Bridging: several plates &rarr;</a></div>
