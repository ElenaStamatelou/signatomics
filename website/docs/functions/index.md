---
title: "Functions: every signatomics function for Olink data"
description: "Every signatomics function for Olink data: reading NPX files, quality control, plate bridging, sample information, the analysis table, exploration (PCA, violin plots), statistics and biomarker signatures."
hide:
  - toc
---

<p class="eyebrow">Functions</p>

# Functions

Every function with all its arguments, its output and its errors: look things up while you
work. To learn what each step does and what its output means, see [Learn](../learn/index.md).
{ .lede }

```python
import signatomics.olink as so      # preprocessing: so.<function>
from signatomics.eda import ... # exploration
from signatomics.stats import ...   # statistics
from signatomics.signature import ...   # machine learning
```

| Step | Look (your data stays as it is) | Act (returns a new table) | Charts |
|---|---|---|---|
| [Data import](reading.md) | | [`read_npx`](reading.md#read_npx) | |
| [Quality control](quality.md) | [`qc_report`](quality.md#qc_report) | [`apply_qc`](quality.md#apply_qc) | [`plot_npx_strip`](quality.md#plot_npx_strip), [`plot_sample_qc`](quality.md#plot_sample_qc), [`plot_below_lod`](quality.md#plot_below_lod), [`plot_group_by_plate`](quality.md#plot_group_by_plate) |
| [Bridging](bridging.md) | [`bridge_check`](bridging.md#bridge_check) | [`bridge_plates`](bridging.md#bridge_plates) | [`plot_bridge_shift`](bridging.md#plot_bridge_shift), [`plot_bridge_bland_altman`](bridging.md#plot_bridge_bland_altman), [`plot_bridge_scatter`](bridging.md#plot_bridge_scatter), [`plot_bridge_pca`](bridging.md#plot_bridge_pca) |
| [Sample information](samples.md) | | [`add_sample_info`](samples.md#add_sample_info) | |
| [Analysis table](analysis-table.md) | | [`to_wide`](analysis-table.md#to_wide) | |
| [Data exploration](explore.md) | [`pca`](explore.md#pca) | | [`plot_pca`](explore.md#plot_pca), [`plot_proteins`](explore.md#plot_proteins) |
| [Compare groups and correlate](stats.md) | | [`compare_groups`](stats.md#compare_groups), [`correlate`](stats.md#correlate) | [`plot_volcano`](stats.md#plot_volcano), [`plot_volcano_pair`](stats.md#plot_volcano_pair) |
| [Find and check a signature](signature.md) | [`protein_contributions`](signature.md#protein_contributions), [`learning_curve`](signature.md#learning_curve), [`selection_curve`](signature.md#selection_curve), [`explain_signature`](signature.md#explain_signature) | [`find_signature`](signature.md#find_signature) | [`plot_signature_performance`](signature.md#charts), [`plot_selection_frequency`](signature.md#charts), [`plot_contributions`](signature.md#charts), [`plot_curve`](signature.md#charts), [`plot_shap`](signature.md#charts) |
| [Example data](example-data.md) | | [`example_npx_file`](example-data.md#example_npx_file), [`example_sample_file`](example-data.md#example_sample_file) | |
