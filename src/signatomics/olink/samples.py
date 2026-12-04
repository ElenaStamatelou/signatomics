"""Attach sample information (clinical data, groups) to Olink data — and report what did not match.

Silently losing samples while matching IDs is one of the most common hidden errors in omics
analyses, so the matching always reports: what matched, what matched only after tidying the IDs,
and what did not match on either side.
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd

from .qc import _control_masks
from .reader import _tidy_sample_ids
from .._report import format_report


def _read_sample_list(samples) -> pd.DataFrame:
    if isinstance(samples, pd.DataFrame):
        return samples.copy()
    path = Path(samples)
    if path.suffix.lower() in (".xlsx", ".xls"):
        return pd.read_excel(path, dtype={0: str})
    return pd.read_csv(path, sep=None, engine="python", encoding="utf-8-sig")


def _examples(ids, n=10) -> str:
    ids = sorted(map(str, ids))
    return ", ".join(ids[:n]) + (f", ... ({len(ids)} in total)" if len(ids) > n else "")


def add_sample_info(npx: pd.DataFrame, samples, *, on: str, npx_on: str = "SampleID",
                    verbose: bool = True) -> pd.DataFrame:
    """Add the columns of your sample information to the NPX data, and report every ID without a match.

    Sample information is your table with one row per sample: group, age, sex, clinical data, lab
    values. IDs are tidied on both sides before matching: spaces at the ends are removed, and
    capitals, spaces, underscores and hyphens are treated the same, so ``"308 BIS"``, ``"308_bis"``
    and ``"308-BIS"`` all become ``"308_BIS"``. Leading zeros are kept (``"058"`` stays ``"058"``).
    ``apply_qc`` and the bridging functions match IDs the same way.

    Read more in [Learn: Sample information](https://signatomics.elenastamatelou.com/learn/sample-metadata/).

    Parameters
    ----------
    npx : DataFrame
        Table from [`read_npx`][signatomics.olink.read_npx].
    samples : DataFrame or path
        Your sample information (a table, or a ``.csv`` / ``.xlsx`` file), one row per sample.
    on : str
        The column in your sample information that holds the same IDs as the NPX data, e.g.
        ``"FIF ID"``.
    npx_on : str
        The ID column in the NPX data.
    verbose : bool
        Print the matching report.

    Returns
    -------
    DataFrame
        The NPX table with every column of your sample information added, and a column ``sample``
        with the tidy ID. NPX rows without a match are kept, with empty sample information. A column
        whose name is already in the NPX data gets the ending ``_samplelist`` (e.g.
        ``PlateID_samplelist``). The matching report is in ``df.attrs["sample_report"]``: how many
        samples matched (and how many only after tidying), control samples without sample
        information, IDs only in the NPX data (marked WARNING), and IDs only in your sample
        information.

    Raises
    ------
    KeyError
        ``on`` is not a column of your sample information, or ``npx_on`` not a column of ``npx``.
    ValueError
        Your sample information holds the same ID twice (after tidying).

    See Also
    --------
    - [`example_sample_file`][signatomics.olink.example_sample_file] : the sample information of the example
    - [`to_wide`][signatomics.olink.to_wide] : the analysis table, the next step

    Examples
    --------
    ```python
    plates = so.read_npx([so.example_npx_file(plate=1), so.example_npx_file(plate=2)])                 # both synthetic plates
    data = so.add_sample_info(plates, so.example_sample_file(), on="sample_id")
    ```
    """
    info = _read_sample_list(samples)
    info.columns = [str(c).strip() for c in info.columns]
    if on not in info.columns:
        raise KeyError(f"Column '{on}' not found in the sample list. Columns: {', '.join(info.columns)}")
    if npx_on not in npx.columns:
        raise KeyError(f"Column '{npx_on}' not found in the protein data.")

    report = []
    info = info[info[on].notna()].copy()
    info["sample"] = _tidy_sample_ids(info[on].astype(str).str.replace(r"\.0$", "", regex=True))
    duplicated = info.loc[info["sample"].duplicated(keep=False), "sample"].unique()
    if len(duplicated):
        raise ValueError(
            f"The sample list has IDs that occur more than once (after tidying): "
            f"{_examples(duplicated)}. Each sample may appear only once — please fix the list."
        )

    df = npx.copy()
    df["sample"] = _tidy_sample_ids(df[npx_on])

    ctrl = _control_masks(df)[0] if npx_on == "SampleID" else pd.Series(False, index=df.index)
    controls = set(df.loc[ctrl, "sample"]) - set(info["sample"])
    protein_ids, list_ids = set(df["sample"]) - controls, set(info["sample"])
    raw_protein = set(df.loc[~df["sample"].isin(controls), npx_on].astype(str).str.strip())
    raw_list = set(info[on].astype(str).str.strip().str.replace(r"\.0$", "", regex=True))
    matched = protein_ids & list_ids
    exact = raw_protein & raw_list

    report.append(f"matched on: {npx_on} (NPX data) = {on} (your sample information)")
    report.append(f"{'[ok]' if matched == protein_ids else '[!]'} matched: {len(matched)}/{len(protein_ids)} sample IDs"
                  + (f" ({len(matched) - len(exact)} only after tidying the IDs, e.g. \"308 BIS\" = \"308_BIS\")"
                     if len(matched) > len(exact) else ""))
    if controls:
        report.append(f"control samples: {len(controls)} (no sample information)")
    if protein_ids - list_ids:
        report.append(f"[!] no information: {_examples(protein_ids - list_ids)} (kept)")
    if list_ids - protein_ids:
        report.append(f"not in NPX data: {_examples(list_ids - protein_ids)}")

    extra = [c for c in info.columns if c not in ("sample",)]
    clashes = [c for c in extra if c in df.columns]
    info = info.rename(columns={c: f"{c}_samplelist" for c in clashes})
    if clashes:
        report.append("renamed (in both tables): " + ", ".join(f"{c} -> {c}_samplelist" for c in clashes))

    out = df.merge(info, on="sample", how="left", validate="many_to_one")
    out.attrs = dict(npx.attrs)
    out.attrs["sample_report"] = report
    if verbose:
        print(format_report("Sample information added", report))
    return out
