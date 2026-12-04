---
title: "Statistics for Olink data in Python: compare groups, correlate, FDR"
description: "signatomics.stats: compare_groups (Welch, Mann-Whitney, trend tests) and correlate (Spearman, Pearson) on every protein, with effect sizes, 95% intervals and an FDR; plot_volcano, plot_volcano_pair."
---

<!-- Written by the code: the text under each function is its docstring (src/signatomics/).
     Change the docstring, not this page. Outputs and charts: make_outputs.py / make_figures.py. -->

# Compare groups and correlate

Test every protein of the analysis table, with one method chosen up front, effect sizes with 95% intervals, and an FDR over all tested proteins. Why and how: [Learn: Compare groups](../learn/compare-groups.md), [Correlate](../learn/correlate.md).
{ .lede }

```python
from signatomics.stats import (compare_groups, correlate,
                               plot_volcano, plot_volcano_pair)
```

[](){#compare_groups}
::: signatomics.stats.compare_groups

[](){#correlate}
::: signatomics.stats.correlate

[](){#statsresult}
::: signatomics.stats.StatsResult
    options:
      heading_level: 2
      show_signature: false
      separate_signature: false

[](){#plot_volcano}
::: signatomics.stats.plot_volcano

[](){#plot_volcano_pair}
::: signatomics.stats.plot_volcano_pair

[](){#fdr_bh}
::: signatomics.stats.fdr_bh

[](){#holm}
::: signatomics.stats.holm
