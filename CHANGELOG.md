# Changelog

All notable changes to signatomics. Versions follow [semantic versioning](https://semver.org/):
before 1.0, a minor version (0.x) may change how existing functions behave.

## Unreleased

### Changed
- **`plot_proteins(kind="split")`**: each half now shows a box with the median and quartiles
  instead of a mean line, and the fill is much lighter, so every dot stays visible.

## 0.2.0 (2026-12-04)

### New
- **SHAP values for a signature:** `explain_signature(result)` explains every prediction of
  `find_signature`: how much each protein moved each person's prediction. The values come from the
  people each fold left out, so they describe people the model had not seen. Exact for the
  regression model; TreeSHAP for the random forest. No extra package needed.
- **`plot_shap`**: the SHAP summary (beeswarm), one row per protein, one dot per person, coloured by
  protein level.
- **Exploratory data analysis (`signatomics.eda`)**, a new module:
  - `plot_pca` and `pca`: a principal component analysis of all proteins, coloured by any column
    of the sample information (groups or a colour scale), optionally with the heaviest proteins
    as arrows.
  - `plot_proteins`: one panel per protein, the groups side by side, as split violins (two
    groups, one half each), violins or box plots. Takes a list of proteins, a `compare_groups`
    result (its FDR hits, with the FDR in each title) or a `find_signature` result.
- **`read_npx` reads a list of files**, for example one per plate, into one table:
  `read_npx(["plate1.csv", "plate2.csv"])`. The report lists each file.
- **`plot_npx_strip(max_below_lod=0.75)`**: proteins below the detection limit in more than 75% of
  the values get a light crimson band and a crimson name; every protein's share below the LOD is in
  the hover text. `max_below_lod=None` turns it off.

### Changed
- **Example data in two files, like a real study:** `example_npx_file(plate=1)` /
  `example_npx_file(plate=2)` give the NPX file of each plate, and `example_sample_file()` gives the
  sample information file. They replace `example_file`, `example_data` and `example_samples`:
  `read_npx([example_npx_file(plate=1), example_npx_file(plate=2)])` gives the old `example_data()`.
- **Example data**: the two built-in outliers, P07 and P33, now read 1.5 NPX low on every protein
  (was 5), so they no longer squeeze the other samples in charts. `qc_report` flags P07;
  `bridge_check` flags P33 as a bridge sample that shifts differently.
- **`plot_bridge_bland_altman`**: takes the bridged table as well, `plot_bridge_bland_altman(clean,
  bridged)`: one panel per protein before bridging and one below it after, on the same y-axis.
- **`plot_bridge_pca`**: both panels now use the PCA fitted before bridging and the same axes, so
  the lines between a sample's two measurements visibly shrink after bridging. Each plate gets an
  outline holding 95% of its samples (robust to one odd sample).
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
  short crimson dash, the same length for any number of groups.
- **`apply_qc(drop_proteins=[...])`:** remove proteins you chose, by name or OlinkID.
- **Charts:** one style for every chart (palette, light grid, direct labels); the volcano plot, ROC
  curve, selection frequency, sample QC and bridging charts were redrawn.

### Fixed
- **Lasso with scikit-learn older than 1.8** (always the case on Python 3.10): `find_signature`
  with the regression model for a two-group or multi-group outcome kept every protein, because the
  L1 penalty was not applied. It now selects proteins with every scikit-learn version. Rerun
  signatures made with 0.1.0 on such a setup.

### Website
- New home page: machine learning first, with a SHAP chart of the synthetic example data.
- "Your first analysis" (Start) goes from the NPX file to a volcano plot and a signature with SHAP;
  outliers are checked and kept.
- New lesson "Data exploration" (PCA), the last preprocessing step. Compare groups shows the
  proteins as split violins; Quality control shows every value per protein by group.
- The lessons keep the outliers P07 and P33: they are looked at, not removed. Removing samples or
  proteins is shown as an option.
- Every lesson opens with an in/out strip: what goes in, the function, what comes out.
- The PAD000040 example now opens with what the study shows, keeps every sample (249 too), adds
  data exploration (strip and PCA) and violins of the proteins found; side notes in closed boxes.
- Charts recolour in dark mode.

### Tests
- The tests run on Python 3.10, 3.11, 3.12 and 3.13, on every push and again before a release.

## 0.1.0 (2026-11-16)

First release: reading NPX files, quality control, bridging, sample information, the analysis
table, group comparisons and correlations, and the biomarker signature with nested cross-validation.
