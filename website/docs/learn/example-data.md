---
title: "Example Olink data to download and try: synthetic NPX files"
description: "Synthetic Olink Target 96 data to practise with: two NPX files, sample information and a ready analysis table. Built into signatomics and free to download."
hide:
  - toc
---

<p class="eyebrow">Learn</p>

# Example data

A small, synthetic Olink study to practise on: built into signatomics, and here as files you can
download. Every lesson uses it, so you get the same results.
{ .lede }

The values are synthetic: no person, no study. They look like an Olink Target 96 study of
60 people (30 cases, 30 controls), with 92 proteins named after the Target 96 Inflammation panel,
measured on two plates. People P29 to P40 are on both plates: the bridge samples.

--8<-- "example-data.html"

??? "Download the files: NPX files, sample information, analysis table"

    | File | What it holds |
    |---|---|
    | [signatomics_example_plate1.csv](../assets/data/signatomics_example_plate1.csv) | NPX file of Plate 1: P01 to P40 and 8 controls, one row per sample and protein |
    | [signatomics_example_plate2.csv](../assets/data/signatomics_example_plate2.csv) | NPX file of Plate 2: P29 to P60 and 8 controls |
    | [signatomics_example_samples.xlsx](../assets/data/signatomics_example_samples.xlsx) | sample information: `sample_id`, `group` (case / control), `age`, `sex` |
    | [signatomics_example_analysis_table.xlsx](../assets/data/signatomics_example_analysis_table.xlsx) | the analysis table, ready for statistics: one row per sample, one column per protein, after quality control and bridging |

    The NPX files have the columns of an Olink NPX file, so you can also try them in other software.
    The analysis table is the quickest start if you want to practise statistics or machine learning
    in any tool.

## In Python

The same data comes with the package:

```python
import signatomics.olink as so

data = so.read_npx([so.example_npx_file(plate=1), so.example_npx_file(plate=2)])
data = so.add_sample_info(data, so.example_sample_file(), on="sample_id")
```

## What is built in

The data has problems on purpose, so the checks have something to find:

- Plate 1: P05 with QC status WARN, P20 with FAIL, and P07 1.5 NPX low on every protein (an outlier);
- Plate 2: P41 with QC status WARN, and P33 1.5 NPX low on every protein (a broken bridge sample);
- Plate 2 reads higher than Plate 1, by a different amount per protein;
- ten proteins mostly below the LOD, and a few around it. On plate 1 the quality report counts 11: the ten, and one protein around the LOD;
- IL-17C detectable mostly in cases;
- higher in cases: IL6, OSM and IL-17C clearly, HGF and CXCL10 a little.

The lessons find each of these. The analysis table to download has P20 (FAIL) removed, as
[Quality control](quality-control.md) does by default; P07 and P33 stay.

The example data is free to use for any purpose, in teaching, courses or other software
(CC0 public domain dedication): no permission or citation needed.

**Functions on this page:** [`example_npx_file`](../functions/example-data.md#example_npx_file) · [`example_sample_file`](../functions/example-data.md#example_sample_file) · [`read_npx`](../functions/reading.md#read_npx) · [`add_sample_info`](../functions/samples.md#add_sample_info)

<div class="sg-lessonnav"><a href="../">&larr; Learn</a><a href="../data-import/">Data import &rarr;</a></div>
