"""Quality control for Olink data: ``qc_report`` checks the data, ``apply_qc`` cleans it.

Every choice that removes data is a visible argument with a sensible default, and everything
that is removed is reported. Nothing is removed silently.

Control samples (negative, plate and sample controls) and control assays (incubation,
extension, detection, amplification controls) are reported separately and left out of all other
counts: they are part of the lab process, not of the study.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import pandas as pd
from .._report import format_report, table_lines

PASS_WORDS = {"PASS", "PASSED", "OK"}
FAIL_WORDS = {"FAIL", "FAILED"}


def _value_col(df: pd.DataFrame) -> str:
    for col in ("NPX", "Quantified_value", "Ct"):
        if col in df.columns:
            return col
    raise KeyError("No value column (NPX, Quantified_value or Ct) found.")


def _protein_col(df: pd.DataFrame) -> str:
    return "OlinkID" if "OlinkID" in df.columns else "Assay"


def _measurement_keys(df: pd.DataFrame) -> list[str]:
    """One measurement = one sample in one well of one plate (per panel for multi-panel data)."""
    return [c for c in ("SampleID", "Index", "WellID", "Panel", "PlateID") if c in df.columns]


def _count_text(n_meas: int, n_ids: int, n_panels: int) -> str:
    """'40 samples', '111 samples on 4 panels' (Explore: one measurement per sample and panel)."""
    if n_meas == n_ids:
        return f"{n_ids} samples"
    if n_panels > 1 and n_meas == n_ids * n_panels:
        return f"{n_ids} samples on {n_panels} panels"
    return f"{n_meas} measurements of {n_ids} samples" + (f" on {n_panels} panels" if n_panels > 1 else "")


def _measure_col(df: pd.DataFrame) -> str | None:
    """Column that tells two measurements of the same sample on the same plate apart."""
    return next((c for c in ("Index", "WellID") if c in df.columns), None)


def _is_warning(qc: pd.Series) -> pd.Series:
    """True for every QC status other than PASS (WARN or FAIL): not used as a bridge sample."""
    return qc.notna() & ~qc.astype(str).str.strip().str.upper().isin(PASS_WORDS)


def _qc_status(qc: pd.Series) -> pd.Series:
    """Olink's QC status per value: PASS, WARN or FAIL (older Target 96 'Warning' counts as WARN)."""
    up = qc.astype("string").str.strip().str.upper()
    status = pd.Series("WARN", index=qc.index, dtype="string")
    status[up.isin(PASS_WORDS)] = "PASS"
    status[up.isin(FAIL_WORDS)] = "FAIL"
    return status.where(qc.notna())


# sample IDs that look like Olink controls, for files without a SampleType column
CONTROL_ID = r"(?i)ctrl|control|\bneg\b|negative|\bipc\b|blank"


def _control_masks(df: pd.DataFrame) -> tuple[pd.Series, pd.Series]:
    """Rows of control samples, and rows of control assays."""
    no = pd.Series(False, index=df.index)
    from .reader import _is_control_type
    samples = _is_control_type(df["SampleType"]) if "SampleType" in df.columns else no
    proteins = (df["AssayType"].astype("string").str.lower().ne("assay") & df["AssayType"].notna()
              if "AssayType" in df.columns else no)
    return samples.fillna(False).astype(bool), proteins.fillna(False).astype(bool)


def _ids(values, show_ids: bool, n: int = 15) -> str:
    values = [str(v) for v in pd.unique(pd.Series(values).dropna())]
    if not show_ids:
        return f"{len(values)} (IDs hidden)"
    more = f", ... ({len(values)} in total)" if len(values) > n else ""
    return ", ".join(values[:n]) + more


def _measurement_table(df: pd.DataFrame) -> pd.DataFrame:
    value, keys = _value_col(df), _measurement_keys(df)
    agg = {"values": (value, "size"), "missing": (value, lambda s: int(s.isna().sum()))}
    if "QC_Warning" in df.columns:
        agg["qc_warning"] = ("QC_Warning", "first")
    m = df.groupby(keys, dropna=False).agg(**agg).reset_index()
    m["empty"] = m["missing"] == m["values"]
    status = _qc_status(m["qc_warning"]) if "qc_warning" in m else pd.Series(pd.NA, index=m.index)
    m["warning"] = (status == "WARN").fillna(False).astype(bool)
    m["fail"] = (status == "FAIL").fillna(False).astype(bool)
    per_plate = [c for c in ("SampleID", "Panel", "PlateID") if c in m.columns]
    measure = _measure_col(m)
    m["repeat"] = (m.groupby(per_plate, dropna=False)[measure].transform("nunique") > 1
                   if measure else False)
    m["bridging"] = (m.groupby("SampleID")["PlateID"].transform("nunique") > 1
                     if "PlateID" in m else False)
    return m


def _below_lod_by_group(npx: pd.DataFrame, group: str) -> pd.DataFrame:
    """Share (0-1) of measurements below the detection limit, per protein and per group.

    Returns one row per protein, one column per group, plus ``difference`` (largest minus
    smallest share). A large difference means the protein is detectable in one group but not in
    another - that can itself be a biological signal, so such proteins should not be removed
    just because they are often below LOD overall. Shown as ``qc_report(...,
    group=...).below_lod_by_group``.
    """
    ctrl_samples, ctrl_assays = _control_masks(npx)
    df = npx[~(ctrl_samples | ctrl_assays)]
    value, protein = _value_col(df), _protein_col(df)
    if "LOD" not in df.columns:
        raise ValueError("No LOD column.")
    if group not in df.columns:
        raise KeyError(f"Group column '{group}' not found (did you run add_sample_info?).")
    below = (df[value] < df["LOD"]).where(df[value].notna() & df["LOD"].notna())
    label = "Assay" if "Assay" in df.columns else protein
    t = (df.assign(_below=below).dropna(subset=[group])
         .groupby([label, group])["_below"].mean().unstack(group))
    t["difference"] = t.max(axis=1) - t.min(axis=1)
    return t.sort_values("difference", ascending=False)


def _sample_qc_table(npx: pd.DataFrame, *, sd: float = 3.0) -> pd.DataFrame:
    """Per measurement: median and IQR of its values over all proteins, and outlier flags.

    A measurement is an outlier when its median or its IQR is more than ``sd`` standard
    deviations from the mean of all measurements (per panel). Outliers point to technical
    problems (dilution, haemolysis, pipetting) rather than biology. Shown as
    ``qc_report(...).samples`` and drawn by ``plot_sample_qc``.
    """
    ctrl_samples, ctrl_assays = _control_masks(npx)
    df = npx[~(ctrl_samples | ctrl_assays)]
    value = _value_col(df)
    keys = _measurement_keys(df)
    t = (df.groupby(keys, dropna=False)[value]
         .agg(median="median", iqr=lambda s: s.quantile(0.75) - s.quantile(0.25))
         .reset_index())
    by = ["Panel"] if "Panel" in t.columns else []
    for col in ("median", "iqr"):
        stats = t.groupby(by)[col] if by else t[col]
        mean = stats.transform("mean") if by else stats.mean()
        std = stats.transform("std") if by else stats.std()
        t[f"{col}_low"], t[f"{col}_high"] = mean - sd * std, mean + sd * std
    t["outlier"] = ((t["median"] < t["median_low"]) | (t["median"] > t["median_high"]) |
                    (t["iqr"] < t["iqr_low"]) | (t["iqr"] > t["iqr_high"]))
    return t


@dataclass
class QCReport:
    """Result of [`qc_report`][signatomics.olink.qc_report]: the report lines plus the tables behind them.

    It prints as the report, in a terminal and in a notebook.

    Attributes
    ----------
    lines : list of str
        The report lines.
    summary : str
        The counts in the title, e.g. ``"40 samples, 92 proteins, 1 plate"``.
    left_out : list
        Control samples and control assays that were not checked.
    measurements : DataFrame
        One row per measurement: the ID columns, ``values``, ``missing``, ``qc_warning``, and the
        True/False flags ``empty``, ``warning``, ``repeat`` and ``bridging``.
    plates : DataFrame
        One row per plate: ``measurements``, ``warnings``, ``empty``.
    proteins : DataFrame
        One row per protein: ``below_lod`` (share 0-1) and ``missing`` (share empty).
    samples : DataFrame
        One row per measurement: ``median`` and ``iqr`` of its values over all proteins, the limits
        ``median_low``, ``median_high``, ``iqr_low``, ``iqr_high``, and ``outlier`` (True/False).
        The table behind [`plot_sample_qc`][signatomics.olink.plot_sample_qc].
    group_by_plate : DataFrame or None
        With ``group``: the number of samples of each group per plate (column
        ``both/several plates`` for bridge samples).
    below_lod_by_group : DataFrame or None
        With ``group``: one row per protein (index ``Assay``), one column per group with the share
        below the LOD (0-1), and ``difference`` (largest minus smallest share), sorted by
        ``difference``.
    """

    lines: list[str] = field(default_factory=list)
    summary: str = ""                           # the counts in the title: "40 samples, 92 proteins, 1 plate"
    left_out: list = field(default_factory=list)  # control samples / assays not checked
    measurements: pd.DataFrame | None = None    # one row per sample measurement (no controls)
    plates: pd.DataFrame | None = None          # one row per plate
    proteins: pd.DataFrame | None = None        # one row per protein (no control assays)
    samples: pd.DataFrame | None = None         # per measurement: median, IQR, outlier flag
    group_by_plate: pd.DataFrame | None = None  # counts of each group on each plate
    below_lod_by_group: pd.DataFrame | None = None  # share below LOD per protein and group

    def __str__(self) -> str:
        return format_report("Quality report" + (f": {self.summary}" if self.summary else ""), self.lines)

    def __repr__(self) -> str:       # notebooks show the same text as print()
        return str(self)


def _with_groups(npx: pd.DataFrame, samples, on) -> pd.DataFrame:
    """The data with your sample information looked up (for group checks); the input is not changed."""
    if samples is None:
        return npx
    if on is None:
        raise ValueError("Give on=..., the column in your sample information that holds the sample IDs.")
    from .samples import add_sample_info
    return add_sample_info(npx, samples, on=on, verbose=False)


def qc_report(npx: pd.DataFrame, *, group: str | None = None, samples=None, on: str | None = None,
              max_below_lod: float = 0.75, outlier_sd: float = 3.0, show_ids: bool = True,
              verbose: bool = True) -> QCReport:
    """Look at data quality. Your data stays as it is.

    A measurement is one sample on one plate (and one panel): a sample measured on two plates is
    two measurements, and the report counts measurements.

    It checks:

    - control samples and control assays (from ``SampleType`` and ``AssayType``; in files without
      ``SampleType``, sample IDs that look like controls, such as ``NEG CTRL``, get a warning);
    - rows without a sample ID;
    - QC status per measurement: PASS, WARN or FAIL (older Target 96 exports: Pass / Warning);
    - measurements without any value;
    - samples measured twice on the same plate, and bridge samples (one sample on several plates);
    - proteins below the LOD in more than ``max_below_lod`` of the measurements;
    - outliers: measurements whose median or spread over all proteins lies more than
      ``outlier_sd`` standard deviations from the others.

    With ``group``, it also checks whether a group has no sample on a plate that holds at least 5
    samples, and which proteins are below the LOD 30 percentage points more often in one group
    than in another. Measurements without sample information are left out of the group counts.

    Read more in [Learn: Quality control](https://signatomics.elenastamatelou.com/learn/quality-control/).

    Parameters
    ----------
    npx : DataFrame
        Table from [`read_npx`][signatomics.olink.read_npx], optionally with
        [`add_sample_info`][signatomics.olink.add_sample_info].
    group : str, optional
        A column of your sample information, e.g. ``"diabetes"``. Adds the two group checks.
    samples : path or DataFrame, optional
        Your sample information, when ``group`` is a column there. It is only looked up: ``npx``
        stays as it is.
    on : str, optional
        With ``samples``: the column that holds the same IDs as ``SampleID``.
    max_below_lod : float
        Share (0-1). Proteins below the LOD in more than this share of the measurements are
        reported. They stay in the data.
    outlier_sd : float
        A measurement whose median or IQR over all proteins lies more than this many standard
        deviations from the mean (per panel) is reported as an outlier.
    show_ids : bool
        List sample IDs in the report. ``False`` gives counts only.
    verbose : bool
        Print the report.

    Returns
    -------
    QCReport
        The report lines and the tables behind them.

    Raises
    ------
    KeyError
        ``group`` is not a column of ``npx``: give ``samples`` and ``on``.
    ValueError
        ``samples`` without ``on``.

    See Also
    --------
    - [`apply_qc`][signatomics.olink.apply_qc] : remove what the report found
    - [`plot_sample_qc`][signatomics.olink.plot_sample_qc] : the outlier chart
    - [`plot_npx_strip`][signatomics.olink.plot_npx_strip] : NPX and LOD per protein

    Examples
    --------
    ```python
    data = so.read_npx([so.example_npx_file(plate=1), so.example_npx_file(plate=2)])                   # both synthetic plates
    rep = so.qc_report(data, group="group", samples=so.example_sample_file(), on="sample_id")
    rep.group_by_plate                         # the table behind the group-and-plate check
    rep.samples[rep.samples["outlier"]]        # the outlier measurements
    ```
    """
    npx = _with_groups(npx, samples, on)
    value, protein = _value_col(npx), _protein_col(npx)
    rep = QCReport()

    ctrl_samples, ctrl_assays = _control_masks(npx)
    left_out = []
    if ctrl_samples.any():
        ctrl = npx[ctrl_samples]
        n_meas = ctrl.groupby(_measurement_keys(ctrl), dropna=False).ngroups
        left_out.append(f"{n_meas} control sample{'s' if n_meas != 1 else ''}")
    if ctrl_assays.any():
        n_assays = npx.loc[ctrl_assays, protein].nunique()
        left_out.append(f"{n_assays} control assay{'s' if n_assays != 1 else ''}")
    df = npx[~(ctrl_samples | ctrl_assays)]
    if "SampleType" not in npx.columns:
        looks = df.loc[df["SampleID"].astype("string").str.contains(CONTROL_ID, na=False), "SampleID"]
        if len(looks):
            rep.lines.append(
                f"WARNING sample IDs that look like controls (the file has no SampleType column to "
                f"confirm): {_ids(looks, show_ids)} - check them; apply_qc(drop_samples=[...]) "
                f"removes them")

    no_id = df["SampleID"].isna()
    if no_id.any():
        rep.lines.append(f"WARNING {int(no_id.sum())} rows without a sample ID")

    m = _measurement_table(df)
    rep.measurements = m
    n_ids = df["SampleID"].nunique()
    n_panels = df["Panel"].nunique() if "Panel" in df.columns else 1
    samples = _count_text(len(m), n_ids, n_panels)
    n_prot = df[protein].nunique()
    rep.summary = (f"{samples}, {n_prot} protein{'s' if n_prot != 1 else ''}"
                   + (f", {df['PlateID'].nunique()} plate{'s' if df['PlateID'].nunique() != 1 else ''}"
                      if "PlateID" in df else ""))
    rep.left_out = left_out
    if "qc_warning" in m:
        n_warn, n_fail = int(m["warning"].sum()), int(m["fail"].sum())
        mark = "[x]" if n_fail else "[!]" if n_warn else "[ok]"
        parts = [f"{len(m) - n_warn - n_fail} PASS"]
        long_lists = []
        for word, rows in (("WARN", m["warning"]), ("FAIL", m["fail"])):
            n = int(rows.sum())
            if not n:
                continue
            ids = m.loc[rows, "SampleID"]
            if show_ids and ids.nunique() <= 5:
                parts.append(f"{n} {word} ({_ids(ids, show_ids)})")
            else:
                parts.append(f"{n} {word}")
                if show_ids:
                    long_lists.append([word, _ids(ids, show_ids)])
        rep.lines.append(f"{mark} QC status: " + ", ".join(parts)
                         + (" (per sample and panel)" if n_panels > 1 else ""))
        rep.lines += table_lines(long_lists)
    else:
        rep.lines.append("[!] QC status: not checked (no QC status column)")
    if m["empty"].any():
        rep.lines.append(f"[!] empty (no NPX value): {_ids(m.loc[m['empty'], 'SampleID'], show_ids)}")
    if m["repeat"].any():
        rep.lines.append(f"[!] measured twice: on the same plate (duplicate sample IDs): "
                         f"{_ids(m.loc[m['repeat'], 'SampleID'], show_ids)}")
    if m["bridging"].any():
        rep.lines.append(f"bridge samples: {m.loc[m['bridging'], 'SampleID'].nunique()} (on >1 plate)")
    if _measure_col(df) is None:
        rep.lines.append("measured twice: not checked (no Index or WellID column)")

    if "PlateID" in m:
        rep.plates = (m.groupby("PlateID")
                      .agg(measurements=("SampleID", "size"), warn=("warning", "sum"), fail=("fail", "sum"),
                           empty=("empty", "sum"))
                      .reset_index())

    if "LOD" in df.columns:
        below = (df[value] < df["LOD"]).where(df[value].notna() & df["LOD"].notna())
        p = (df.assign(_below=below)
             .groupby(protein)
             .agg(below_lod=("_below", "mean"), missing=(value, lambda s: s.isna().mean()))
             .reset_index()
             .sort_values("below_lod", ascending=False))
        if "Assay" in df.columns and protein != "Assay":
            p = p.merge(df[[protein, "Assay"]].drop_duplicates(protein), on=protein, how="left")
        rep.proteins = p
        mostly = p[p["below_lod"] > max_below_lod]
        rep.lines.append(f"{'[!]' if len(mostly) else '[ok]'} below LOD (>{max_below_lod:.0%}): "
                         f"{len(mostly)}/{len(p)} proteins")
    else:
        rep.lines.append("[!] below LOD: not checked (no LOD column)")

    s = _sample_qc_table(df, sd=outlier_sd)
    rep.samples = s
    odd = s[s["outlier"]]
    unit = ("sample-panel measurements" if n_panels > 1
            else "samples" if len(m) == n_ids else "measurements")
    rep.lines.append(f"{'[!]' if len(odd) else '[ok]'} outliers (>{outlier_sd:g} SD): {len(odd)}/{len(s)} {unit}"
                     + (f": {_ids(odd['SampleID'], show_ids)}" if show_ids and len(odd) else ""))

    if group:
        if group not in df.columns:
            raise KeyError(f"Group column '{group}' not found (did you run add_sample_info?).")
        if "PlateID" not in df.columns:
            rep.lines.append("[!] groups by plate: not checked (no PlateID column)")
        elif df["PlateID"].nunique() > 1:
            per_sample = df.drop_duplicates(["SampleID", "PlateID"])
            plates_of = per_sample.groupby("SampleID")["PlateID"].agg(
                lambda s: "both/several plates" if s.nunique() > 1 else s.iloc[0])
            # samples without sample information (no match in the sample list) are not a group
            groups = df.drop_duplicates("SampleID").set_index("SampleID")[group].dropna()
            table = pd.crosstab(groups, plates_of.reindex(groups.index), dropna=False)
            rep.group_by_plate = table
            single = [c for c in table.columns if c != "both/several plates"]
            missing = [(g, pl) for g in table.index for pl in single
                       if table.loc[g, pl] == 0 and table[pl].sum() >= 5]
            if missing:
                rep.lines.append(
                    "[!] group and plate: " +
                    "; ".join(f"'{g}' missing from {pl}" for g, pl in missing))
            else:
                rep.lines.append(f"[ok] groups by plate: every '{group}' group on every plate")
        if "LOD" in df.columns:
            by_group = _below_lod_by_group(df, group)
            rep.below_lod_by_group = by_group
            big = by_group[by_group["difference"] >= 0.30]
            if len(big):
                rep.lines.append(
                    f"[!] LOD by group (>=30 pts): {', '.join(map(str, big.index[:10]))}"
                    + (f" ... ({len(big)} in total)" if len(big) > 10 else ""))

    if verbose:
        print(rep)
    return rep


def apply_qc(npx: pd.DataFrame, *, drop_controls: bool = True, drop_fail: bool = True,
             drop_warnings: bool = False,
             drop_empty: bool = True, max_below_lod: float | None = None,
             repeats: str = "prefer_pass_then_last", drop_samples=None, drop_proteins=None,
             show_ids: bool = True, verbose: bool = True) -> pd.DataFrame:
    """Remove low-quality data. Every choice is an argument, and every removal is reported.

    The steps run in this order: controls, your samples, empty measurements, FAIL, WARN (if asked),
    samples measured twice on one plate, proteins. Bridge samples are never removed as
    duplicates: the same sample on different plates is what bridging needs.

    Read more in [Learn: Quality control](https://signatomics.elenastamatelou.com/learn/quality-control/).

    Parameters
    ----------
    npx : DataFrame
        Table from [`read_npx`][signatomics.olink.read_npx] or
        [`add_sample_info`][signatomics.olink.add_sample_info].
    drop_controls : bool
        Remove control samples (``SampleType`` other than SAMPLE: negative, plate and sample
        controls) and control assays (``AssayType`` other than protein).
    drop_fail : bool
        Remove measurements with QC status FAIL.
    drop_warnings : bool
        Also remove measurements with QC status WARN. By default they are kept, and counted in
        [`qc_report`][signatomics.olink.qc_report].
    drop_empty : bool
        Remove measurements without any value.
    max_below_lod : float, optional
        Share (0-1). Remove proteins below the LOD in more than this share of the measurements.
        ``None`` keeps all proteins.
    repeats : str
        For a sample measured more than once on the same plate. ``"prefer_pass_then_last"``
        keeps a passed measurement, and of those the last one (usually the rerun). Other
        options: ``"first"``, ``"last"``, ``"keep_all"``.
    drop_samples : list or dict, optional
        Samples you decided to remove, e.g. an outlier from ``qc_report``. A list removes every
        measurement of those samples; a dict ``{sample ID: PlateID}`` removes only the
        measurement on that plate. IDs are compared after tidying, as in ``add_sample_info``
        (``"308 BIS"`` equals ``"308_bis"``).
    drop_proteins : list, optional
        Proteins you decided to remove, by name (``Assay``) or ``OlinkID``, e.g.
        ``["IL2", "OID00474"]``. A name that is not found is reported.
    show_ids : bool
        List sample IDs in the report.
    verbose : bool
        Print the report.

    Returns
    -------
    DataFrame
        The cleaned table, with the same columns. The list of removals is in
        ``df.attrs["qc_applied"]``.

    Raises
    ------
    ValueError
        An unknown ``repeats`` rule.

    See Also
    --------
    - [`qc_report`][signatomics.olink.qc_report] : look before you remove
    - [`bridge_check`][signatomics.olink.bridge_check] : the next step when there are several plates

    Examples
    --------
    ```python
    clean = so.apply_qc(data)
    clean = so.apply_qc(data, drop_warnings=True)    # sensitivity check: without WARN measurements
    clean = so.apply_qc(data, drop_samples=["P07"])  # remove an outlier you checked
    ```
    """
    value, protein = _value_col(npx), _protein_col(npx)
    keys = _measurement_keys(npx)
    df, done = npx.copy(), []

    def drop_measurements(mask_df: pd.DataFrame, why: str):
        nonlocal df
        if mask_df.empty:
            return
        marked = df[keys].merge(mask_df[keys].drop_duplicates().assign(_drop=True),
                                on=keys, how="left")
        df = df[~marked["_drop"].notna().to_numpy()]
        n = len(mask_df)
        done.append(f"removed {n} measurement{'s' if n != 1 else ''} ({why}): {_ids(mask_df['SampleID'], show_ids)}")

    if drop_controls:
        ctrl_samples, ctrl_assays = _control_masks(df)
        if ctrl_samples.any():
            ctrl = df[ctrl_samples].drop_duplicates(keys)
            kinds = ctrl["SampleType"].value_counts()
            done.append(f"removed {len(ctrl)} control samples: "
                        + ", ".join(f"{n} {k}" for k, n in kinds.items()))
        if ctrl_assays.any():
            done.append(f"removed {df.loc[ctrl_assays, protein].nunique()} internal control assays: "
                        + ", ".join(sorted(df.loc[ctrl_assays, "AssayType"].astype(str).unique())))
        df = df[~(ctrl_samples | ctrl_assays)]

    if drop_samples is not None:
        from .reader import _tidy_sample_ids
        tidy = _tidy_sample_ids(df["SampleID"])
        if isinstance(drop_samples, dict):
            wanted = {(t, str(p)) for t, p in zip(_tidy_sample_ids(pd.Series(list(drop_samples), dtype="string")),
                                                  drop_samples.values())}
            plates = df["PlateID"].astype(str) if "PlateID" in df.columns else pd.Series("", index=df.index)
            hit = pd.Series([(t, p) in wanted for t, p in zip(tidy, plates)], index=df.index)
        else:
            hit = tidy.isin(set(_tidy_sample_ids(pd.Series(list(drop_samples), dtype="string"))))
        hit = hit.fillna(False).astype(bool)
        if hit.any():
            drop_measurements(df[hit].drop_duplicates(keys), "your choice, drop_samples")
        else:
            done.append("drop_samples: none of the given samples was found")

    if drop_empty:
        m = _measurement_table(df)
        drop_measurements(m[m["empty"]], "no NPX value at all")
    if drop_fail and "QC_Warning" in df.columns:
        m = _measurement_table(df)
        drop_measurements(m[m["fail"]], "QC status FAIL")
    if drop_warnings and "QC_Warning" in df.columns:
        m = _measurement_table(df)
        drop_measurements(m[m["warning"]], "QC status WARN")

    measure = _measure_col(df)
    if repeats != "keep_all" and measure:
        m = _measurement_table(df)
        rep = m[m["repeat"]].copy()
        if not rep.empty:
            per_plate = [c for c in ("SampleID", "Panel", "PlateID") if c in rep.columns]
            if repeats == "prefer_pass_then_last":
                rep["_not_pass"] = rep["warning"] | rep["fail"]
                rep = rep.sort_values(per_plate + ["_not_pass", measure],
                                      ascending=[True] * len(per_plate) + [False, True])
                keep = rep.groupby(per_plate).tail(1)
            elif repeats in ("first", "last"):
                rep = rep.sort_values(per_plate + [measure])
                keep = rep.groupby(per_plate).head(1) if repeats == "first" else rep.groupby(per_plate).tail(1)
            else:
                raise ValueError("repeats must be 'prefer_pass_then_last', 'first', 'last' or 'keep_all'")
            drop = rep.merge(keep[keys].assign(_k=True), on=keys, how="left")
            why = ("measured twice on the same plate; kept the one that passed QC, then the last"
                   if repeats == "prefer_pass_then_last" else f"measured twice on the same plate; rule '{repeats}'")
            drop_measurements(drop[drop["_k"].isna()], why)

    if max_below_lod is not None and "LOD" in df.columns:
        below = (df[value] < df["LOD"]).where(df[value].notna() & df["LOD"].notna())
        share = df.assign(_b=below).groupby(protein)["_b"].mean()
        gone = share[share > max_below_lod].index
        if len(gone):
            names = df.loc[df[protein].isin(gone), "Assay" if "Assay" in df else protein].unique()
            df = df[~df[protein].isin(gone)]
            done.append(f"removed {len(gone)} protein{'s' if len(gone) != 1 else ''} below the LOD in more than "
                        f"{max_below_lod:.0%} of measurements: {', '.join(map(str, names))}")

    if drop_proteins is not None:
        wanted = {str(x) for x in ([drop_proteins] if isinstance(drop_proteins, str) else drop_proteins)}
        cols = [c for c in ("Assay", "OlinkID", protein) if c in df.columns]
        hit = pd.Series(False, index=df.index)
        for c in cols:
            hit |= df[c].astype(str).isin(wanted)
        found = {str(x) for c in cols for x in df.loc[hit, c].astype(str).unique()} & wanted
        label = "Assay" if "Assay" in df.columns else protein
        names = sorted(df.loc[hit, label].astype(str).unique())
        if names:
            df = df[~hit]
            done.append(f"removed {len(names)} protein{'s' if len(names) != 1 else ''} "
                        f"(your choice, drop_proteins): {', '.join(names)}")
        missing = sorted(wanted - found)
        if missing:
            done.append(f"[!] drop_proteins: not found: {', '.join(missing)}")

    kept = df.groupby(keys, dropna=False).ngroups
    n_ids = df["SampleID"].nunique()
    kept_txt = _count_text(kept, n_ids, df["Panel"].nunique() if "Panel" in df.columns else 1)
    done.append(f"kept: {kept_txt}, {df[protein].nunique()} proteins")
    df = df.reset_index(drop=True)
    df.attrs = dict(npx.attrs)
    df.attrs["qc_applied"] = done
    if verbose:
        print(format_report("Quality control applied",
                            [("removed: " + line[8:]) if line.startswith("removed ") else line
                             for line in done]))
    return df
