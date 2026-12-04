---
title: "Bridging Olink plates in Python"
description: "Bridge Olink plates and projects in Python: per-protein plate shifts from bridge samples, LOD shifted along, independent checks and Plotly charts."
---

<!-- Written by the code: the text under each function is its docstring (src/signatomics/).
     Change the docstring, not this page. Outputs and charts: make_outputs.py / make_figures.py. -->

# Bridging

Put plates, or whole projects, on one scale with bridge samples: the same tube measured on both plates. Skip this step when all samples are on one plate. Why and how: [Learn: Bridging](../learn/bridging.md).
{ .lede }

[](){#bridge_check}
::: signatomics.olink.bridge_check

[](){#bridgecheck}
::: signatomics.olink.BridgeCheck
    options:
      heading_level: 2
      show_signature: false
      separate_signature: false

[](){#bridge_plates}
::: signatomics.olink.bridge_plates

## Charts

Each chart returns a Plotly figure; [Functions](index.md) shows how to save it.

[](){#plot_bridge_shift}
::: signatomics.olink.plot_bridge_shift
    options:
      heading_level: 3

[](){#plot_bridge_bland_altman}
::: signatomics.olink.plot_bridge_bland_altman
    options:
      heading_level: 3

[](){#plot_bridge_scatter}
::: signatomics.olink.plot_bridge_scatter
    options:
      heading_level: 3

[](){#plot_bridge_pca}
::: signatomics.olink.plot_bridge_pca
    options:
      heading_level: 3

