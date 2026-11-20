---
title: "Add sample information to Olink data (add_sample_info)"
description: "Sample information (demographics, clinical data, lab values) to Olink NPX data in Python and get a report of every sample ID without a match."
---

# Sample information

Sample information (demographics, clinical data, lab values, …) to the NPX data, and see exactly
which IDs have no match.
{ .lede }

--8<-- "sample-metadata.html"

## `add_sample_info`

Add the columns of your sample information to the NPX data, and report every ID without a match.

```python
add_sample_info(npx, samples, *, on, npx_on="SampleID",
                verbose=True) -> pandas.DataFrame
```

**Inputs**

| Argument | Type | Default | Meaning |
|---|---|---|---|
| `npx` | DataFrame | — | table from [`read_npx`](reading.md#read_npx) |
| `samples` | DataFrame, or path to a `.csv` / `.xlsx` file | — | your sample information, one row per sample |
| `on` | str | — | the column in your sample information holding the same IDs as the NPX data (e.g. `"FIF ID"`) |
| `npx_on` | str | `"SampleID"` | the ID column in the protein data |
| `verbose` | bool | `True` | print the matching report |

**Output.** The protein table with:

- every column of your sample information added. NPX rows without a match are **kept**, with empty
  sample information;
- a column `sample` with the tidy ID used for matching: spaces at the ends removed, capitals,
  and spaces, underscores and hyphens treated the same, so `"308 BIS"`, `"308_bis"` and
  `"308-BIS"` all become `"308_BIS"`. Leading zeros are kept (`"058"` stays `"058"`).
  `apply_qc` and the bridging functions match IDs the same way;
- the ending `_samplelist` on sample-list columns whose name already exists in the protein data
  (e.g. `PlateID_samplelist`).

The matching report is stored in `df.attrs["sample_report"]`. It lists:

- how many samples matched, and how many only after tidying the IDs;
- how many control samples (from `SampleType`) have no sample information;
- which other IDs are only in the protein data (marked WARNING);
- which IDs are only in your sample information.

**Errors**

- `KeyError`: `on` is missing from your sample information, or `npx_on` from the NPX data.
- `ValueError`: your sample information have the same ID twice (after tidying). Each sample may appear once.

**Example**

```python
data = so.add_sample_info(plates, "2025.05.08_sample_manifest.xlsx", on="FIF ID")
```

```text
--8<-- "outputs/pad_add_sample_info_plates.txt"
```
