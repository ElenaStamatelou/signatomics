---
title: "Start: your first Olink analysis in Python"
description: "Install signatomics, read an NPX file, check its quality, add your sample information, compare groups with a volcano plot and find a biomarker signature explained with SHAP, on synthetic NPX data."
hide:
  - navigation
  - toc
---

<p class="eyebrow">Start</p>

# Your first analysis

From an NPX file to a volcano plot and a biomarker signature, in seven steps, on synthetic data
that comes with signatomics: you get exactly the output shown here.
{ .lede }

## 1. Install

```bash
pip install signatomics
```

<p class="small">Needs Python 3.10 or newer.</p>

## 2. Read your NPX file

```python
import signatomics.olink as so

data = so.read_npx(so.example_npx_file(plate=1))      # your own file: so.read_npx("my_npx_file.csv")
```

<div class="sg-example" markdown>
<p class="tag">Output</p>

```text
--8<-- "outputs/read_plate1.txt"
```

</div>

[Data import](learn/data-import.md) explains the file formats.

## 3. Take a first look

```python
so.plot_npx_strip(data)
```

<figure class="sg-chart sg-wide" markdown>
<div class="sg-plot" data-src="../assets/figures/example_npx_strip.json"><img src="../assets/figures/example_npx_strip.svg" alt="Every NPX value per protein as a dot, with the detection limit as a short red line" loading="lazy"></div>
<figcaption markdown>Each dot is one sample. Red line: the detection limit (LOD); hollow dots lie below it. Shaded: more than 75% below.</figcaption>
</figure>

Below the LOD, the signal cannot be told apart from background noise.

## 4. Check the quality

<div class="sg-side" markdown>
<div class="sg-side-text" markdown>

```python
so.qc_report(data)
so.plot_sample_qc(data)
clean = so.apply_qc(data)
```

<div class="sg-example" markdown>
<p class="tag">Output of qc_report</p>

```text
--8<-- "outputs/qc_report_plate1.txt"
```

</div>

</div>

<figure class="sg-chart" markdown>
<div class="sg-plot" data-src="../assets/figures/example_sample_qc.json"><img src="../assets/figures/example_sample_qc.svg" alt="Each sample's median against its spread over all proteins; one outlier, P07, far to the left" loading="lazy"></div>
<figcaption markdown>Each dot is one sample. Shaded area: within 3 SD of the others. P07 reads low on every protein.</figcaption>
</figure>
</div>

`apply_qc` removes the control samples and P20, whose measurement failed. The outlier P07 stays:
remove an outlier only for a reason, such as a known lab problem ([Quality control](learn/quality-control.md)).

## 5. Add your sample information

Your sample information is a table of your own: one row per sample, with its group, age, sex or
anything else you know about it.

```python
samples = so.example_sample_file()            # your own file: "my_sample_information.xlsx"
data = so.add_sample_info(clean, samples, on="sample_id")
```

<div class="sg-example" markdown>
<p class="tag">Output</p>

```text
--8<-- "outputs/start_add_sample_info.txt"
```

</div>

`on` names the column with the sample IDs. Every sample found its row; P20 was removed in step 4, and P41 to P60 are on plate 2, which this tour does not read.

## 6. Compare groups

<div class="sg-side" markdown>
<div class="sg-side-text" markdown>

```python
from signatomics.stats import compare_groups, plot_volcano

table = so.to_wide(data)                   # one row per sample, one column per protein
result = compare_groups(table, "group", reference="control")
plot_volcano(result)
```

<div class="sg-example" markdown>
<p class="tag">Output</p>

```text
--8<-- "outputs/start_compare_groups.txt"
```

</div>

</div>

<figure class="sg-chart" markdown>
<div class="sg-plot" data-src="../assets/figures/start_volcano.json"><img src="../assets/figures/start_volcano.svg" alt="Volcano plot of cases against controls on one plate: two proteins above the dotted FDR line on the right" loading="lazy"></div>
<figcaption markdown>Each dot is one protein: its difference (right = higher in cases) against how certain it is. On or above the dotted line the FDR is below 0.05.</figcaption>
</figure>
</div>

IL-17C and OSM are higher in cases. Most other proteins lean a little to the right: P07, a control,
reads low on every protein. [Compare groups](learn/compare-groups.md) explains more.

## 7. Find a signature, explained with SHAP

<div class="sg-side" markdown>
<div class="sg-side-text" markdown>

```python
from signatomics.signature import find_signature, explain_signature, plot_shap

result = find_signature(table, "group", positive="case")
plot_shap(explain_signature(result))
```

<div class="sg-example" markdown>
<p class="tag">Output</p>

```text
--8<-- "outputs/start_find_signature.txt"
```

</div>

</div>

<figure class="sg-chart" markdown>
<p class="sg-chart-key">High IL-17C (red dots) pushes a person towards case.</p>
<div class="sg-plot" data-src="../assets/figures/start_shap.json"><img src="../assets/figures/start_shap.svg" alt="SHAP beeswarm: IL-17C and OSM, one dot per person; high levels push towards case" loading="lazy"></div>
<figcaption markdown>Each dot is one person. Colour: protein level, blue low, red high.</figcaption>
</figure>
</div>

Two proteins tell cases from controls in people the model has not seen (AUC 0.96).
[Find a signature](learn/find-signature.md) explains more.

## Next

- **[Learn](learn/index.md):** each step in detail, plus bridging, correlation and signature checks.
- **[Functions](functions/index.md):** every function with all its options.
- **[Case studies](examples/index.md):** the same steps on a real Olink study.
