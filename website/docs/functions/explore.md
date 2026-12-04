---
title: "Exploratory data analysis (EDA) of Olink data in Python: PCA, box and violin plots"
description: "signatomics.eda: plot_pca and pca (principal component analysis of all proteins, coloured by any sample information column) and plot_proteins (box plots, violins and split violins per group)."
---

<!-- Written by the code: the text under each function is its docstring (src/signatomics/).
     Change the docstring, not this page. Outputs and charts: make_outputs.py / make_figures.py. -->

# Data exploration

Look at the analysis table before and after testing. Nothing is tested here; the charts show the data. Why and how: [Learn: Data exploration](../learn/explore.md).
{ .lede }

```python
from signatomics.eda import plot_pca, pca, plot_proteins
```

[](){#plot_pca}
::: signatomics.eda.plot_pca

[](){#pca}
::: signatomics.eda.pca

[](){#pcaresult}
::: signatomics.eda.PCAResult
    options:
      heading_level: 2
      show_signature: false
      separate_signature: false

[](){#plot_proteins}
::: signatomics.eda.plot_proteins
