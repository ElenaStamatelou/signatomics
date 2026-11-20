# Changelog

All notable changes to signatomics. Versions follow [semantic versioning](https://semver.org/):
before 1.0, a minor version (0.x) may change how existing functions behave.

## 0.2.0 (not released yet)

### New
- **SHAP values for a signature:** `explain_signature(result)` explains every prediction of
  `find_signature`: how much each protein moved each person's prediction. The values come from the
  people each fold left out, so they describe people the model had not seen. Exact for the
  regression model; TreeSHAP for the random forest. No extra package needed.
- **`plot_shap`**: the SHAP summary (beeswarm), one row per protein, one dot per person, coloured by
  protein level.
- **`plot_npx_strip(max_below_lod=0.75)`**: proteins below the detection limit in more than 75% of
  the values get a light crimson band and a crimson name; every protein's share below the LOD is in
  the hover text. `max_below_lod=None` turns it off.

### Changed
- **Model names:** `models=("regression", "random_forest")` in `find_signature` and the checks. The
  report says "logistic regression", "ridge regression" or "random forest". The old names
  `"linear"` and `"forest"` still work and give a `FutureWarning`.
- **Every printed report has a new, shorter layout.** The title carries the counts; one result per
  line; thresholds as a tag in the label; counts out of a total as `1/40`; reports that check
  something mark each line `[ok]`, `[!]` or `[x]`:

  ```
  Quality report: 40 samples, 92 proteins, 1 plate
    [x]   QC status         38 PASS, 1 WARN (P05), 1 FAIL (P20)
    [!]   below LOD (>75%)  11/92 proteins
    [!]   outliers (>3 SD)  1/40 samples: P07
  ```

  Code that reads the text of `.lines` (or `df.attrs["sample_report"]`, `["qc_applied"]`, ...)
  will see different wording. The tables behind the reports are unchanged.
- **`qc_report`:** the counts moved from the `checked:` line into the title (`.summary`); the
  control samples that were left out are in `.left_out`.
- **"Sample information"** is the name for your table with group, age, sex and other clinical data,
  in every report, docstring and page ("sample metadata" before).
- **"Protein"** replaces "assay" in every report and chart text (Olink's `Assay` column keeps its name).
- **`plot_npx_strip`:** proteins are sorted by median NPX by default (`order="median"`); the LOD is a
  short crimson dash.
- **Charts:** one style for every chart (palette, light grid, direct labels); the volcano plot, ROC
  curve, selection frequency, sample QC and bridging charts were redrawn.

### Website
- New home page: machine learning first, with a SHAP chart of the synthetic example data.
- "Your first analysis" (Start) goes from the NPX file to a volcano plot and a signature with SHAP;
  outliers are checked and kept.
- Every lesson opens with an in/out strip: what goes in, the function, what comes out.
- Charts recolour in dark mode.

### Tests
- The tests run on Python 3.10, 3.11, 3.12 and 3.13, on every push and again before a release.

## 0.1.0 (2026-11-16)

First release: reading NPX files, quality control, bridging, sample information, the analysis
table, group comparisons and correlations, and the biomarker signature with nested cross-validation.
