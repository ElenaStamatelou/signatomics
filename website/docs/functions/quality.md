---
title: "Olink quality control in Python: QC report, LOD, outliers"
description: "Quality control for Olink NPX data in Python: QC status, detection limit (LOD), duplicate sample IDs, outliers, with every removal reported, plus Plotly charts."
---

<!-- Written by the code: the text under each function is its docstring (src/signatomics/).
     Change the docstring, not this page. Outputs and charts: make_outputs.py / make_figures.py. -->

# Quality control

Check the quality of your NPX data, then remove what should not go into the analysis. Why and how: [Learn: Quality control](../learn/quality-control.md).
{ .lede }

[](){#qc_report}
::: signatomics.olink.qc_report

[](){#qcreport}
::: signatomics.olink.QCReport
    options:
      heading_level: 2
      show_signature: false
      separate_signature: false

[](){#apply_qc}
::: signatomics.olink.apply_qc

## Charts

Each chart returns a Plotly figure; [Functions](index.md) shows how to save it.

[](){#plot_below_lod}
::: signatomics.olink.plot_below_lod
    options:
      heading_level: 3

[](){#plot_npx_strip}
::: signatomics.olink.plot_npx_strip
    options:
      heading_level: 3

[](){#plot_group_by_plate}
::: signatomics.olink.plot_group_by_plate
    options:
      heading_level: 3

[](){#plot_sample_qc}
::: signatomics.olink.plot_sample_qc
    options:
      heading_level: 3

