"""Read Olink NPX exports into one standard table.

No AI and no internet: the reader knows the vocabulary of Olink exports (column names and
their variants between products and software versions) and applies fixed rules. The same file
therefore always gives the same table, and every change it makes is written to a reading report.

Two layouts are recognised automatically:

- **long** (current exports): one row per sample and protein;
- **wide** (older exports, e.g. NPX Manager): a header block (Panel / Protein / Uniprot ID /
  OlinkID), one row per sample with all proteins side by side, plate and QC-warning columns per
  panel, and a bottom block (LOD, Missing Data freq., Normalization, Plate LOD, ...).
  It is converted to the long layout, so everything after reading works the same.
"""

from __future__ import annotations

import csv
from pathlib import Path

import pandas as pd
from .._report import format_report

# ---------------------------------------------------------------------------------------------
# Vocabulary
# ---------------------------------------------------------------------------------------------

# Standard column name -> names seen in Olink exports (compared ignoring case, spaces and "_").
COLUMN_VARIANTS = {
    "SampleID": ["SampleID", "Sample_ID", "Sample ID"],
    "SampleType": ["SampleType", "Sample_Type"],
    "AssayType": ["AssayType", "Assay_Type"],
    "Index": ["Index"],
    "OlinkID": ["OlinkID", "Olink_ID", "OID"],
    "UniProt": ["UniProt", "Uniprot_ID", "UniProtID"],
    "Assay": ["Assay", "Assay_Name"],
    "Panel": ["Panel"],
    "Panel_Version": ["Panel_Version", "Panel_Lot_Nr"],
    "PlateID": ["PlateID", "Plate_ID", "Plate ID"],
    "WellID": ["WellID", "Well_ID", "SampleWell"],
    "QC_Warning": ["QC_Warning", "SampleQC", "Sample_QC", "QC Warning"],
    "Assay_Warning": ["Assay_Warning", "AssayQC", "Assay_QC", "Assay warning"],
    "LOD": ["LOD", "LODNPX", "LOD_NPX", "PlateLOD", "Plate_LOD"],
    "MaxLOD": ["MaxLOD", "Max_LOD"],
    "NPX": ["NPX"],
    "MissingFreq": ["MissingFreq", "Missing_Freq"],
    "Normalization": ["Normalization"],
}

REQUIRED_ONE_OF = ["Assay", "OlinkID"]  # at least one protein identifier

# Olink's sample types: SAMPLE, and controls such as NEGATIVE_CONTROL, PLATE_CONTROL,
# SAMPLE_CONTROL, CALIBRATOR (older: "Negative Control", "IPC", ...)
CONTROL_TYPE = r"(?i)control|calibrator|negative|\bipc\b|blank"


def _is_control_type(values: pd.Series) -> pd.Series:
    """True for Olink control sample types; False for SAMPLE and for empty values."""
    text = values.astype("string").str.strip()
    return text.str.contains(CONTROL_TYPE, na=False).astype(bool)


def _is_olink_sample_type(values: pd.Series) -> bool:
    """Whether a column holds Olink's sample types (SAMPLE and controls), e.g. versus groups."""
    text = values.dropna().astype("string").str.strip()
    return len(text) > 0 and bool((text.str.upper().eq("SAMPLE") | _is_control_type(text)).all())

NUMERIC = ["NPX", "Ct", "Quantified_value", "LOD", "PlateLOD", "MaxLOD", "MissingFreq",
           "LLOQ", "ULOQ", "Lowest_quantifiable_level", "Adj_factor", "Index",
           "QC Deviation Inc Ctrl", "QC Deviation Det Ctrl"]

# Words that mean "no value" (compared in capitals).
MISSING_WORDS = {"", "NA", "N/A", "#N/A", "NAN", "NONE", "NULL", "NO DATA", "-", "."}

# "True"/"False" in the languages spreadsheet programs write them in.
TRUE_WORDS = {"true", "vero", "wahr", "vrai", "verdadero", "verdadeiro", "waar", "sant", "sand", "prawda"}
FALSE_WORDS = {"false", "falso", "falsch", "faux", "onwaar", "falskt", "falsk", "fałsz", "falsz"}

# --- wide layout ---
WIDE_TOP = {"panel": "Panel", "assay": "Assay", "uniprotid": "UniProt", "olinkid": "OlinkID",
            "unit": "Unit"}
WIDE_DATA_TYPES = {"npxdata": "NPX", "ctdata": "Ct", "quantifieddata": "Quantified_value"}
# bottom-row label -> (standard column, one row per plate?)
WIDE_BOTTOM = {
    "lod": ("LOD", False),
    "maxlod": ("MaxLOD", False),
    "missingdatafreq": ("MissingFreq", False),
    "normalization": ("Normalization", False),
    "lloq": ("LLOQ", False),
    "uloq": ("ULOQ", False),
    "platelod": ("PlateLOD", True),
    "assaywarning": ("Assay_Warning", True),
    "lowestquantifiablelevel": ("Lowest_quantifiable_level", True),
}
WIDE_INTERNAL_CONTROLS = {"incctrl", "incctrl1", "incctrl2", "detctrl", "extctrl"}


def _key(name) -> str:
    return str(name).strip().lower().replace("_", "").replace(" ", "")


def _wkey(value) -> str:
    """Key for labels in wide files ('Missing Data freq.' -> 'missingdatafreq')."""
    if pd.isna(value):
        return ""
    return _key(value).replace(".", "").replace("-", "")


# ---------------------------------------------------------------------------------------------
# Reading the file
# ---------------------------------------------------------------------------------------------

def _detect_separator(path: Path) -> str:
    with open(path, encoding="utf-8-sig", errors="replace") as f:
        sample = f.read(50_000)
    lines = [line for line in sample.splitlines() if line.strip()][:20]
    # The separator that appears most often in the first lines (robust for wide files, whose
    # first rows are mostly empty cells).
    counts = {sep: sum(line.count(sep) for line in lines) for sep in [",", ";", "\t", "|"]}
    best = max(counts, key=counts.get)
    if counts[best] == 0:
        try:
            return csv.Sniffer().sniff(sample, delimiters=",;\t|").delimiter
        except csv.Error:
            return ","
    return best


def _read_grid(path: Path, sep: str | None, report: list[str]) -> pd.DataFrame | None:
    """Read a text or Excel file as a grid of text cells, without assuming a header row."""
    suffix = path.suffix.lower()
    if suffix in (".xlsx", ".xls"):
        report.append(f"file type: {suffix}")
        return pd.read_excel(path, header=None, dtype=str)
    sep = sep or _detect_separator(path)
    report.append(f"file type: {suffix or 'text'}")
    for encoding in ("utf-8-sig", "latin-1"):
        try:
            return pd.read_csv(path, sep=sep, header=None, dtype=str, encoding=encoding,
                               keep_default_na=True, skip_blank_lines=False)
        except UnicodeDecodeError:
            continue
    raise ValueError(f"Could not read {path.name}: unknown text encoding.")


def _is_wide(grid: pd.DataFrame) -> bool:
    first = set(grid.iloc[:25, 0].map(_wkey))
    return {"assay", "olinkid"} <= first


def _grid_to_long_table(grid: pd.DataFrame) -> pd.DataFrame:
    header = [str(c).strip() if pd.notna(c) else f"unnamed_{i}" for i, c in enumerate(grid.iloc[0])]
    df = grid.iloc[1:].reset_index(drop=True)
    df.columns = header
    return df.dropna(how="all")


# ---------------------------------------------------------------------------------------------
# Wide layout -> long layout
# ---------------------------------------------------------------------------------------------

def _wide_to_long(grid: pd.DataFrame, report: list[str]) -> pd.DataFrame:
    grid = grid.reset_index(drop=True)
    labels = grid.iloc[:, 0].map(_wkey)

    top_rows = {}
    for i in range(min(25, len(grid))):
        if labels[i] in WIDE_TOP and WIDE_TOP[labels[i]] not in top_rows:
            top_rows[WIDE_TOP[labels[i]]] = i
    last_top = max(top_rows.values())

    data_type = "NPX"
    for i in range(min(top_rows.values())):
        if labels[i] in WIDE_DATA_TYPES:
            data_type = WIDE_DATA_TYPES[labels[i]]
    value_col = data_type

    # rows below the header block: samples first, then the bottom block
    below = range(last_top + 1, len(grid))
    bottom_rows = [i for i in below if labels[i] in WIDE_BOTTOM]
    first_bottom = min(bottom_rows) if bottom_rows else len(grid)
    sample_rows = [i for i in below if i < first_bottom and labels[i] != ""]

    def top(name, j):
        row = top_rows.get(name)
        if row is None:
            return pd.NA
        value = grid.iat[row, j]
        return str(value).strip() if pd.notna(value) else pd.NA

    # classify the columns
    assay_cols, plate_col, qc_col, dev_cols = [], {}, {}, {}
    n_controls = 0
    for j in range(1, grid.shape[1]):
        label = top("Assay", j)
        if pd.isna(label):
            continue
        key, panel = _wkey(label), top("Panel", j)
        if key == "plateid":
            plate_col[panel] = j
        elif key == "qcwarning":
            qc_col[panel] = j
        elif key == "qcdeviationfrommedian":
            dev_cols[(panel, f"QC Deviation {top('UniProt', j)}")] = j
        elif key in WIDE_INTERNAL_CONTROLS:
            n_controls += 1
        else:
            assay_cols.append(j)

    def panel_column(columns, panel):
        if panel in columns:
            return columns[panel]
        return next(iter(columns.values())) if len(columns) == 1 else None

    samples = grid.iloc[sample_rows].reset_index(drop=True)
    sample_ids = samples[0].astype("string").str.strip()
    index = pd.Series(range(1, len(samples) + 1))

    parts = []
    for j in assay_cols:
        panel = top("Panel", j)
        part = pd.DataFrame({
            "SampleID": sample_ids,
            "Index": index,
            "OlinkID": top("OlinkID", j),
            "UniProt": top("UniProt", j),
            "Assay": top("Assay", j),
            "Panel": panel,
            value_col: samples[j].values,
            "_col": j,
        })
        if "Unit" in top_rows:
            part["Unit"] = top("Unit", j)
        pc, qc = panel_column(plate_col, panel), panel_column(qc_col, panel)
        if pc is not None:
            part["PlateID"] = samples[pc].astype("string").str.strip().values
        if qc is not None:
            part["QC_Warning"] = samples[qc].astype("string").str.strip().values
        for (dev_panel, name), dj in dev_cols.items():
            if dev_panel == panel:
                part[name] = samples[dj].values
        parts.append(part)
    long = pd.concat(parts, ignore_index=True)

    # bottom block: per protein, or per protein and plate
    used, skipped = [], []
    by_std: dict[str, list[int]] = {}
    for i in bottom_rows:
        by_std.setdefault(WIDE_BOTTOM[labels[i]][0], []).append(i)
    for std, rows in by_std.items():
        plate_specific = WIDE_BOTTOM[_wkey(grid.iat[rows[0], 0])][1] or len(rows) > 1
        if not plate_specific:
            values = {j: grid.iat[rows[0], j] for j in assay_cols}
            long[std] = long["_col"].map(values)
            used.append(str(grid.iat[rows[0], 0]).strip())
            continue
        if "PlateID" not in long.columns:
            skipped.append(f"{std} (no plate column)")
            continue
        mapping, unlinked = {}, set()
        for j in assay_cols:
            panel = top("Panel", j)
            pc = panel_column(plate_col, panel)
            if pc is None:
                unlinked.add(panel)
                continue
            plates_in_order = list(dict.fromkeys(samples[pc].dropna().astype(str).str.strip()))
            row_plates = [grid.iat[r, pc] for r in rows]
            if all(pd.notna(p) for p in row_plates):
                pairs = zip(rows, [str(p).strip() for p in row_plates])   # plate written in the row
            elif len(plates_in_order) <= len(rows) and all(
                    pd.isna(grid.iat[r, j]) for r in rows[len(plates_in_order):]):
                pairs = zip(rows, plates_in_order)        # rows in the order the plates appear;
            else:                                         # extra rows (other panels) are empty
                unlinked.add(panel)
                continue
            for r, plate in pairs:
                mapping[(j, plate)] = grid.iat[r, j]
        if not mapping:
            skipped.append(f"{std} ({len(rows)} rows, could not link them to the plates)")
            continue
        long[std] = [mapping.get((j, p)) for j, p in zip(long["_col"], long["PlateID"])]
        used.append(f"{grid.iat[rows[0], 0]} (per plate)")
        if unlinked:
            skipped.append(f"{std} for panel(s) {', '.join(sorted(map(str, unlinked)))} "
                           f"(could not link the rows to the plates)")

    long = long.drop(columns="_col")
    long = long[long[value_col].notna() | long["SampleID"].notna()]

    panels = sorted(long["Panel"].dropna().unique())
    report.append(
        f"layout: wide format (older Olink export, one row per sample), turned into long format: "
        f"{len(samples)} samples x {len(assay_cols)} proteins; values: {data_type}"
        + (f"; panels: {', '.join(panels)}" if panels else "")
    )
    if n_controls:
        report.append(f"wide format: {n_controls} internal control assay columns left out")
    if used:
        report.append("wide format: summary rows at the bottom used: " + ", ".join(used))
    if skipped:
        report.append("wide format: summary rows at the bottom skipped: " + ", ".join(skipped))
    if data_type != "NPX":
        report.append(f"note: values are {data_type} (the steps expect NPX); they are in column '{value_col}'")
    return long


# ---------------------------------------------------------------------------------------------
# Cleaning (same for both layouts)
# ---------------------------------------------------------------------------------------------

def _standardise_columns(df: pd.DataFrame, column_map: dict | None, report: list[str]) -> pd.DataFrame:
    df = df.rename(columns=lambda c: str(c).strip())
    if column_map:
        # a column that already has the new name is kept aside, e.g. SampleID -> SampleID_in_file
        clash = {new: f"{new}_in_file" for new in column_map.values()
                 if new in df.columns and new not in column_map}
        df = df.rename(columns=clash).rename(columns=column_map)
        report.append(f"columns renamed by you: {column_map}"
                      + (f" (the file's own {', '.join(clash)} kept as {', '.join(clash.values())})"
                         if clash else ""))
    lookup = {_key(v): std for std, variants in COLUMN_VARIANTS.items() for v in variants}
    renames = {}
    kept = []
    for col in df.columns:
        std = lookup.get(_key(col))
        if std == "SampleType" and not _is_olink_sample_type(df[col]):
            kept.append(col)
            continue
        if std and std != col and std not in df.columns and std not in renames.values():
            renames[col] = std
    if renames:
        df = df.rename(columns=renames)
        report.append("columns renamed to the names signatomics uses: "
                      + ", ".join(f"{a} -> {b}" for a, b in renames.items()))
    for col in kept:
        values = ", ".join(map(str, pd.unique(df[col].dropna())[:5]))
        report.append(f"{col} kept as it is: its values ({values}) are groups, so it is read as "
                      f"sample information; controls are then recognised by their sample IDs")
    return df


def _value_column(df: pd.DataFrame) -> str:
    for col in ("NPX", "Quantified_value", "Ct"):
        if col in df.columns:
            return col
    return "NPX"


# words that hint at a column's role, for the suggestion when a needed column is missing
HINTS = {
    "SampleID": ("sample", "patient", "subject", "participant", "donor", "id"),
    "Assay": ("assay", "protein", "target", "analyte", "gene", "marker"),
    "NPX": ("npx", "value", "expression", "level", "log2"),
    "LOD": ("lod", "detection", "limit"),
    "PlateID": ("plate",),
    "QC_Warning": ("qc", "warning", "flag"),
}

# optional columns and what they are needed for (listed in the report when missing)
OPTIONAL = {
    "LOD": "the below-LOD checks",
    "PlateID": "bridging and the plate checks",
    "QC_Warning": "the QC status",
}


def _guess(df: pd.DataFrame, needed: list[str]) -> dict:
    """For each needed column, the file column whose name hints at it (first match)."""
    free = [c for c in df.columns if _key(c) not in {_key(s) for s in ("SampleID", "Assay", "OlinkID", "NPX")}]
    guesses = {}
    for std in needed:
        for col in free:
            if col not in guesses and any(h in str(col).lower() for h in HINTS[std]):
                guesses[col] = std
                break
    return guesses


def _check_required(df: pd.DataFrame, path: Path) -> None:
    value = _value_column(df)
    needed = [c for c in ("SampleID",) if c not in df.columns]
    if not any(c in df.columns for c in REQUIRED_ONE_OF):
        needed.append("Assay")
    if value not in df.columns:
        needed.append("NPX")
    if needed:
        names = {"SampleID": "SampleID (the sample ID)", "Assay": "Assay or OlinkID (the protein)",
                 "NPX": "NPX (the value)"}
        guesses = _guess(df, needed)
        hint = (f"  Did you mean: read_npx(\"{path.name}\", column_map={guesses})"
                if guesses else
                f"  Tell the reader which column is which, e.g. "
                f"read_npx(\"{path.name}\", column_map={{'Patient': 'SampleID'}})")
        raise ValueError(
            f"{path.name}: the columns signatomics needs are missing.\n"
            f"  Needed: {', '.join(names[c] for c in needed)}\n"
            f"  Your file has: {', '.join(map(str, df.columns))}\n"
            f"{hint}"
        )


def _to_number(s: pd.Series) -> tuple[pd.Series, list[str]]:
    """Text to numbers: handles decimal commas ("0,5"), percentages ("100%") and "No Data"."""
    notes = []
    text = s.astype("string").str.strip()
    damaged = text.str.fullmatch(r"-?\d{1,3}(\.\d{3}){2,}", na=False)
    if damaged.any():
        notes.append(f"WARNING damaged by a thousands separator (e.g. '{text[damaged].iloc[0]}'): "
                     f"{int(damaged.sum())} cells read as missing values, and the rest of the "
                     f"column is unreliable too; export the file again from Olink's software")
        s = s.mask(damaged)
    text = s.astype("string").str.strip()
    if text.str.contains(",", regex=False).any() and not text.str.contains(".", regex=False).any():
        text = text.str.replace(",", ".", regex=False)
        notes.append("decimal commas")
    is_pct = text.str.endswith("%", na=False)
    if is_pct.any():
        notes.append("percentages (\"12%\") read as fractions (0.12)")
    values = pd.to_numeric(text.str.rstrip("%"), errors="coerce").astype("float64")
    values = values.where(~is_pct.fillna(False).astype(bool), values / 100)
    marked_missing = text.str.upper().isin(MISSING_WORDS).fillna(False)
    if marked_missing.any():
        words = sorted(set(text[marked_missing]) - {""})
        if words:
            n = int(marked_missing.sum())
            notes.append(f"{n} cell{'s' if n != 1 else ''} said {'/'.join(words)}, read as missing values")
    bad = (s.notna() & values.isna() & ~marked_missing).fillna(False)
    if bad.any():
        n = int(bad.sum())
        notes.append(f"{n} cell{'s' if n != 1 else ''} could not be read as numbers, read as missing values")
    return values, notes


def _convert_types(df: pd.DataFrame, report: list[str]) -> pd.DataFrame:
    df["SampleID"] = df["SampleID"].astype("string").str.strip()
    for col in NUMERIC:
        if col in df.columns and not pd.api.types.is_numeric_dtype(df[col]):
            df[col], notes = _to_number(df[col])
            if notes:
                label = "MissingFreq (missing frequency)" if col == "MissingFreq" else col
                report.append(f"{label}: " + "; ".join(notes))
    if "NPX" in df.columns and pd.api.types.is_numeric_dtype(df["NPX"]) and df["NPX"].notna().any():
        high = df["NPX"].quantile(0.99)
        if high > 40:
            report.append(f"NPX: WARNING values up to {high:.0f} (99th percentile), while NPX usually "
                          f"lies between about -5 and 20: check how the numbers are written in the file")
    if "Index" in df.columns and pd.api.types.is_float_dtype(df["Index"]):
        whole = df["Index"].dropna()
        if (whole == whole.round()).all():
            df["Index"] = df["Index"].astype("Int64")
    for col in df.columns:
        if col in NUMERIC or col == "SampleID" or pd.api.types.is_numeric_dtype(df[col]):
            continue
        values = df[col].dropna().astype(str).str.strip().str.lower()
        if values.empty or not set(values) <= TRUE_WORDS | FALSE_WORDS:
            continue
        words = sorted(set(df[col].dropna().astype(str).str.strip()))
        df[col] = df[col].astype(str).str.strip().str.lower().map(
            lambda v: True if v in TRUE_WORDS else (False if v in FALSE_WORDS else pd.NA)
        ).astype("boolean")
        if set(words) - {"True", "False", "TRUE", "FALSE", "true", "false"}:
            report.append(f"{col}: {'/'.join(words)} read as True/False")
    return df


def _tidy_sample_ids(ids: pd.Series) -> pd.Series:
    """Make sample IDs comparable between files (used wherever sample IDs are matched).

    Removes spaces at the ends, uses capitals, and treats spaces, underscores and hyphens the
    same: ``"308 BIS"``, ``"308_bis"`` and ``"308-BIS"`` all become ``"308_BIS"``.
    Leading zeros are kept (``"058"`` stays ``"058"``).
    """
    return (
        ids.astype("string")
        .str.strip()
        .str.upper()
        .str.replace(r"[\s_\-]+", "_", regex=True)
    )


# ---------------------------------------------------------------------------------------------
# Public functions
# ---------------------------------------------------------------------------------------------

def read_npx(path, *, sep: str | None = None, column_map: dict | None = None,
             verbose: bool = True) -> pd.DataFrame:
    """Read an NPX file into the standard table, in long format.

    It reads ``.csv``, ``.txt`` and ``.tsv`` files, ``.xlsx`` and ``.xls`` files, and ``.parquet``
    files. It handles the current long layout and older wide exports in the NPX Manager style, where
    proteins sit side by side with a header block (Panel, Assay, Uniprot ID, OlinkID) and a bottom
    block (LOD, Missing Data freq., Plate LOD, ...). Wide files are converted to the long layout.
    The reader uses fixed rules, with no AI and no internet, so the same file always gives the same
    table.

    What it handles for you:

    - column names in their different spellings become standard names (``PlateLOD`` and ``LODNPX``
      become ``LOD``, ``SampleQC`` becomes ``QC_Warning``, ``Sample_ID`` becomes ``SampleID``, ...);
    - sample IDs are read as text (``058`` stays ``058``);
    - numbers written as text: decimal commas (``0,5``), percentages (``100%`` becomes 1.0), and
      "No Data", "NA", "-", ... become empty;
    - true/false in other languages (``VERO``/``FALSO``, ``WAHR``/``FALSCH``, ``WAAR``/``ONWAAR``,
      ...) become True/False;
    - text files in UTF-8 or Latin-1; separators comma, semicolon, tab or ``|``;
    - control samples and control assays are counted in the report; ``apply_qc`` removes them.

    Read more in [Learn: Data import](https://signatomics.elenastamatelou.com/learn/data-import/).

    Parameters
    ----------
    path : str, Path or list
        The file to read, or a list of files (for example one per plate). Several files are
        read one by one and stacked into one table; the report lists each file.
    sep : str, optional
        Column separator of a text file. Detected when ``None``.
    column_map : dict, optional
        Your own renames for unusual files, e.g. ``{"Patient": "SampleID"}``.
    verbose : bool
        Print the reading report.

    Returns
    -------
    DataFrame
        The standard table (below). The reading report is in ``df.attrs["read_report"]`` (a list
        of lines).

    Raises
    ------
    FileNotFoundError
        A file does not exist.
    ValueError
        An empty list was given, or a needed column (sample ID, protein, value) is missing. The message lists the file's
        columns and suggests a ``column_map`` to copy.

    See Also
    --------
    - [`example_npx_file`][signatomics.olink.example_npx_file] : the synthetic example files
    - [`qc_report`][signatomics.olink.qc_report] : check the quality next

    Notes
    -----
    **Warnings in the reading report.** The report warns, without stopping, about:

    - numbers damaged by a spreadsheet's thousands separator (e.g. ``1.205.603``), and NPX
      values far outside the usual range;
    - a ``SampleID`` column that seems to hold something else (each ID has only a few of the
      proteins), with the columns that may hold the sample IDs. ``column_map={"SampleName":
      "SampleID"}`` then keeps the file's own column as ``SampleID_in_file``;
    - a ``Sample_Type`` column holding groups (such as ``AD``, ``HC``): it is kept as sample
      information;
    - ``LOD`` or ``MissingFreq`` columns that are empty: they are left out;
    - missing optional columns (``LOD``, ``PlateID``, ``QC_Warning``), with what each is needed
      for.

    **The standard table.** Every function reads and returns this table: one row per sample and
    protein.

    | Column | What it holds | Always there? |
    |---|---|---|
    | ``SampleID`` | the sample ID as text, as in the file (spaces at the ends removed) | yes |
    | ``NPX`` | the value (log2 scale); older exports may hold ``Ct`` or ``Quantified_value`` | yes (one of the three) |
    | ``Assay`` and/or ``OlinkID`` | the protein: name (``IL8``) and/or Olink's ID (``OID00471``) | at least one |
    | ``UniProt`` | UniProt ID of the protein | if in the file |
    | ``Panel``, ``Panel_Version`` | the Olink panel | if in the file |
    | ``PlateID`` | the plate the sample was measured on | if in the file |
    | ``Index``, ``WellID`` | position of the measurement; tells repeats of a sample apart | if in the file |
    | ``QC_Warning`` | QC status per measurement (``PASS`` / ``WARN`` / ``FAIL``) | if in the file |
    | ``Assay_Warning`` | protein quality flag | if in the file |
    | ``LOD``, ``MaxLOD`` | limit of detection (per protein, often per plate), in NPX | if in the file |
    | ``MissingFreq`` | share of samples below the LOD, 0-1 | if in the file |
    | ``SampleType``, ``AssayType`` | marks control samples and control assays | if in the file |
    | any other column | kept unchanged | |

    Later steps add ``sample`` and your sample information (``add_sample_info``), and
    ``NPX_unbridged``, ``LOD_unbridged`` and ``Bridge_adjustment`` (``bridge_plates``).

    Examples
    --------
    ```python
    npx = so.read_npx(so.example_npx_file(plate=1))     # the synthetic example, plate 1

    # several plates: give a list of files
    npx = so.read_npx([so.example_npx_file(plate=1), so.example_npx_file(plate=2)])
    ```
    """
    files = list(path) if isinstance(path, (list, tuple)) else [path]
    if not files:
        raise ValueError("read_npx got an empty list: give one file or a list of files.")
    parts, report = [], []
    for one in files:
        df, lines = _read_one_file(Path(one), sep, column_map)
        if len(files) > 1:
            report.append(f"file: {Path(one).name}")
            report.extend("  " + line for line in lines)
        else:
            report.extend(lines)
        parts.append(df)
    df = pd.concat(parts, ignore_index=True) if len(parts) > 1 else parts[0]
    name = Path(files[0]).name if len(files) == 1 else f"{len(files)} files"

    prot = "Assay" if "Assay" in df.columns else "OlinkID"
    typical, total = df.groupby("SampleID")[prot].nunique().median(), df[prot].nunique()
    if typical < 0.5 * total:
        other = {c: df[c].nunique() for c in df.columns
                 if "sample" in str(c).lower() and c not in ("SampleID", "SampleType")}
        report.append(
            f"WARNING a typical sample ID has only {typical:g} of the {total} proteins: SampleID may hold "
            f"something else" + (". Columns that may hold the sample IDs: "
                                 + ", ".join(f"{c} ({n} values)" for c, n in other.items())
                                 + f"; for example read_npx(..., column_map={{'{next(iter(other))}': 'SampleID'}})"
                                 if other else ""))
    runs = df.drop_duplicates([c for c in ("SampleID", "Index", "PlateID") if c in df.columns])
    protein_col = "Assay" if "Assay" in df.columns else "OlinkID"
    n_ids, n_assays, n_runs = df["SampleID"].nunique(), df[protein_col].nunique(), len(runs)
    n_plates = df["PlateID"].nunique() if "PlateID" in df.columns else None
    plates = f", on {n_plates} plates" if n_plates and n_plates > 1 else ""
    def n(k, word):
        return f"{k} {word}" + ("" if k == 1 else "s")
    shape = (f"{n(n_runs, 'sample')} x {n(n_assays, 'protein')}" if n_runs == n_ids
             else f"{n(n_runs, 'measurement')} x {n(n_assays, 'protein')} ({n_ids} samples, some measured twice)")
    if "SampleType" in df.columns and n_runs == n_ids:
        n_ctrl = runs.loc[_is_control_type(runs["SampleType"]), "SampleID"].nunique()
        if n_ctrl:
            shape = f"({n(n_ids - n_ctrl, 'sample')} + {n(n_ctrl, 'control')}) x {n(n_assays, 'protein')}"
    report.append(f"result: {n(len(df), 'row')} = {shape}{plates}"
                  if len(df) == n_runs * n_assays
                  else f"result: {n(len(df), 'row')}: {shape}{plates}")

    df = df.reset_index(drop=True)
    df.attrs["read_report"] = report
    if verbose:
        print(format_report(f"Data import: {name}", report))
    return df


def _read_one_file(path: Path, sep, column_map):
    """Read one NPX file: the standard table and the lines of its reading report."""
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(f"File not found: {path}")
    report: list[str] = []

    if path.suffix.lower() == ".parquet":
        report.append("file type: .parquet")
        df = pd.read_parquet(path)
    else:
        grid = _read_grid(path, sep, report)
        if _is_wide(grid):
            df = _wide_to_long(grid, report)
        else:
            report.append("layout: long format (one row per sample and protein)")
            df = _grid_to_long_table(grid)

    df = _standardise_columns(df, column_map, report)
    _check_required(df, path)
    df = _convert_types(df, report)
    empty = [c for c in ("LOD", "MissingFreq") if c in df.columns and df[c].isna().all()]
    if empty:
        df = df.drop(columns=empty)
        report.append(f"left out, because empty in the file: {', '.join(empty)}")
    absent = [c for c in OPTIONAL if c not in df.columns]
    if absent:
        report.append("optional columns missing from the file: "
                      + "; ".join(f"{c} (for {OPTIONAL[c]})" for c in absent))
        guesses = _guess(df, absent)
        if guesses:
            report.append(f"  if your file has them under another name: read_npx(..., column_map={guesses})")

    for col in ("QC_Warning", "Assay_Warning"):
        if col in df.columns and df[col].dtype != bool:
            df[col] = df[col].mask(df[col].astype("string").str.strip().str.upper().isin(MISSING_WORDS))
    if "SampleType" in df.columns:
        is_ctrl = _is_control_type(df["SampleType"])
        keys = [c for c in ("SampleID", "Index", "WellID", "Panel", "PlateID") if c in df.columns]
        n_ctrl = df[is_ctrl].groupby(keys, dropna=False).ngroups
        if n_ctrl:
            report.append(f"control samples: {n_ctrl} (marked in SampleType)")
    if "AssayType" in df.columns:
        n_ctrl = df.loc[df["AssayType"].astype("string").str.lower() != "assay", "OlinkID"].nunique()
        if n_ctrl:
            report.append(f"internal control assays: {n_ctrl} (marked in AssayType)")

    return df, report
