---
title: "Biomarker signatures from Olink data in Python: find_signature"
description: "signatomics.signature: find_signature (nested cross-validation for a binary, multiclass or continuous outcome), SHAP values with explain_signature, protein_contributions, learning_curve, selection_curve and their charts."
---

<!-- Written by the code: the text under each function is its docstring (src/signatomics/).
     Change the docstring, not this page. Outputs and charts: make_outputs.py / make_figures.py. -->

# Find and check a signature

Find a small set of proteins that predicts an outcome, with an honest estimate of how well it predicts people the model has not seen. Then explain it with SHAP values, and check it. Why and how: [Learn: Find a signature](../learn/find-signature.md) and [Learn: Check the signature](../learn/check-signature.md).
{ .lede }

```python
from signatomics.signature import (
    find_signature, explain_signature, protein_contributions,
    learning_curve, selection_curve, plot_signature_performance,
    plot_selection_frequency, plot_shap, plot_contributions, plot_curve)
```

[](){#find_signature}
::: signatomics.signature.find_signature

[](){#signatureresult}
::: signatomics.signature.SignatureResult
    options:
      show_signature: false
      separate_signature: false
      members: [predict]

[](){#explain_signature}
::: signatomics.signature.explain_signature

[](){#shapresult}
::: signatomics.signature.ShapResult
    options:
      heading_level: 2
      show_signature: false
      separate_signature: false

[](){#protein_contributions}
::: signatomics.signature.protein_contributions

[](){#learning_curve}
::: signatomics.signature.learning_curve

[](){#selection_curve}
::: signatomics.signature.selection_curve

[](){#checkresult}
::: signatomics.signature.CheckResult
    options:
      heading_level: 2
      show_signature: false
      separate_signature: false

## Charts { #charts }

[](){#plot_signature_performance}
::: signatomics.signature.plot_signature_performance
    options:
      heading_level: 3

[](){#plot_selection_frequency}
::: signatomics.signature.plot_selection_frequency
    options:
      heading_level: 3

[](){#plot_shap}
::: signatomics.signature.plot_shap
    options:
      heading_level: 3

[](){#plot_contributions}
::: signatomics.signature.plot_contributions
    options:
      heading_level: 3

[](){#plot_curve}
::: signatomics.signature.plot_curve
    options:
      heading_level: 3
