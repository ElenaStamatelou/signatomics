---
title: "to_wide: the analysis table for Olink data"
description: "to_wide turns preprocessed Olink NPX data into the analysis table: one row per sample, one column per protein, sample information first."
---

<!-- Written by the code: the text under each function is its docstring (src/signatomics/).
     Change the docstring, not this page. Outputs and charts: make_outputs.py / make_figures.py. -->

# Analysis table

The last step of preprocessing: one row per sample, one column per protein, ready for statistics and machine learning. Why and how: [Learn: Analysis table](../learn/analysis-table.md).
{ .lede }

[](){#to_wide}
::: signatomics.olink.to_wide
