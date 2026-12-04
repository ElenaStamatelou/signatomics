---
title: "Add sample information (clinical data) to Olink NPX data in Python"
description: "add_sample_info merges your sample information (group, age, sex, clinical data) with the NPX data on the sample IDs, and lists every sample without a match."
hide:
  - toc
---

<p class="eyebrow">Preprocessing · step 4</p>

# Sample information

<ol class="sg-route" aria-label="Preprocessing route"><li class="done"><span class="dot"></span><a href="../data-import/">Data import</a></li><li class="done"><span class="dot"></span><a href="../quality-control/">Quality control</a></li><li class="done opt"><span class="dot"></span><a href="../bridging/">Bridging</a></li><li class="here" aria-current="step"><span class="dot"></span>Sample information</li><li><span class="dot"></span><a href="../analysis-table/">Analysis table</a></li><li><span class="dot"></span><a href="../explore/">Data exploration</a></li></ol>

<div class="sg-io" role="group" aria-label="add_sample_info: from the long table and your sample information to one table">
<div class="io-card">
--8<-- "io/long-plus-info.svg"
<div><p class="io-k">In</p><p class="io-v">Long table + your sample information</p><p class="io-s">one row per sample: group, age, sex, clinical data</p></div></div>
<div class="io-fn"><span class="io-codes"><code><a href="../../functions/samples/#add_sample_info">add_sample_info</a></code></span><span class="io-arrow" aria-hidden="true">&rarr;</span></div>
<div class="io-card">
--8<-- "io/long-info.svg"
<div><p class="io-k">Out</p><p class="io-v">Long table with sample information</p><p class="io-s">your columns added to every measurement (shaded)</p></div></div>
<p class="io-meta"><strong>You need:</strong> the cleaned table, and your own table (Excel or CSV) with one row per sample · <strong>Time:</strong> 3 min</p>
</div>

**Sample information** is what you know about each sample: group, age, sex and other clinical data.

--8<-- "sample-metadata.html"

## 1. Run it

```python
samples = so.example_sample_file()          # your own: "my_sample_information.xlsx" or a .csv file
data = so.add_sample_info(combined, samples, on="sample_id")
```

`combined` is the cleaned and bridged data from the previous step. `on` names the column of your
table with the sample IDs.

## 2. What you get

<div class="sg-example" markdown>
<p class="tag">Output</p>

```text
--8<-- "outputs/add_sample_info_combined.txt"
```

</div>

## 3. How to read it

- **matched**: every sample in the NPX data found its row in your table. Every column of your
  table is added.
- **not in NPX data**: P20 is in your table only: quality control removed it (FAIL).
- IDs match even when written a little differently: spaces, underscores, hyphens and capitals are
  ignored, so `"308 BIS"` matches `"308_bis"`.
- A sample without a row in your table stays in the data, and the report lists it.

Every option and what the report lists: see [`add_sample_info`](../functions/samples.md#add_sample_info).

**Functions on this page:** [`example_sample_file`](../functions/example-data.md#example_sample_file) · [`add_sample_info`](../functions/samples.md#add_sample_info)

<div class="sg-lessonnav"><a href="../bridging/">&larr; Bridging</a><a href="../analysis-table/">Analysis table: ready for statistics &rarr;</a></div>
