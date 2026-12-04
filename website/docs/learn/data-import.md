---
title: "Read an Olink NPX file in Python"
description: "read_npx reads the NPX file that Olink's software exports (.csv, .txt, .xlsx, .parquet), in long or wide format, and always returns one standard long table."
hide:
  - toc
---

<p class="eyebrow">Preprocessing · step 1</p>

# Data import

<ol class="sg-route" aria-label="Preprocessing route"><li class="here" aria-current="step"><span class="dot"></span>Data import</li><li><span class="dot"></span><a href="../quality-control/">Quality control</a></li><li class="opt"><span class="dot"></span><a href="../bridging/">Bridging</a></li><li><span class="dot"></span><a href="../sample-metadata/">Sample information</a></li><li><span class="dot"></span><a href="../analysis-table/">Analysis table</a></li><li><span class="dot"></span><a href="../explore/">Data exploration</a></li></ol>

<div class="sg-io" role="group" aria-label="read_npx: from an NPX file to the long table">
<div class="io-card">
--8<-- "io/npx-file.svg"
<div><p class="io-k">In</p><p class="io-v">NPX file</p><p class="io-s">.csv, .txt, .xlsx or .parquet; long or wide</p></div></div>
<div class="io-fn"><span class="io-codes"><code><a href="../../functions/reading/#read_npx">read_npx</a></code></span><span class="io-arrow" aria-hidden="true">&rarr;</span></div>
<div class="io-card">
--8<-- "io/long-table.svg"
<div><p class="io-k">Out</p><p class="io-v">Long table</p><p class="io-s">one row per sample and protein</p></div></div>
<p class="io-meta"><strong>You need:</strong> the NPX file exported by Olink's software, or the <a href="../example-data/">example data</a> · <strong>Time:</strong> 2 min</p>
</div>

Long and wide exports both give the same standard table.

--8<-- "standard-table.html"

## 1. Run it

```python
import signatomics.olink as so

data = so.read_npx(so.example_npx_file(plate=1))      # your own file: so.read_npx("my_npx_file.csv")
```

[`so.example_npx_file(plate=1)`](../functions/example-data.md#example_npx_file) is a synthetic NPX file that comes with signatomics: one Target 96 plate with
40 samples and 8 control samples.

??? "Which files were tested"

    Public NPX files from the [PRIDE affinity proteomics archive](https://www.ebi.ac.uk/pride/archive/affinity-proteomics):
    Target 48, Target 96, Explore 384, Explore 3072, Explore HT and Reveal. Long .csv files (commas or
    semicolons, decimal points or commas), .xlsx and .parquet, and older wide files from NPX Manager.

## 2. What you get

<div class="sg-example" markdown>
<p class="tag">Output</p>

```text
--8<-- "outputs/read_plate1.txt"
```

</div>

## 3. How to read it

- **layout**: the file was already in long format, so it was read as it is. A wide file (one row
  per sample) is turned into long format.
- **control samples**: Olink's own control samples, recognised from `SampleType`.
- **result**: 48 samples and controls × 92 proteins = 4416 rows.
- When the file needs fixing (other column names, "No Data" cells, percentages), the report lists
  each change.

Other column names, several plates, and the NPX files [`read_npx`](../functions/reading.md#read_npx) was tested on: see all options of
[`read_npx`](../functions/reading.md#read_npx).

**Functions on this page:** [`read_npx`](../functions/reading.md#read_npx) · [`example_npx_file`](../functions/example-data.md#example_npx_file)

<div class="sg-lessonnav"><span></span><a href="../quality-control/">Quality control: what to remove &rarr;</a></div>
