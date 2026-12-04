"""Helpers shared by the statistics functions: which columns are proteins, FDR, Holm, numbers."""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
import pandas as pd

from .._report import format_report, table_lines


def _proteins(table: pd.DataFrame, proteins, exclude: list[str]) -> list[str]:
    """The protein columns: given, or from ``to_wide`` (``table.attrs["proteins"]``)."""
    if proteins is None:
        proteins = table.attrs.get("proteins")
        if proteins is None:
            raise ValueError("Which columns are proteins? Make the table with to_wide, or pass "
                             "proteins=[...] (a list of column names).")
    proteins = [p for p in proteins if p not in exclude]
    missing = [p for p in proteins if p not in table.columns]
    if missing:
        raise KeyError(f"Protein columns not in the table: {', '.join(map(str, missing[:10]))}")
    if not proteins:
        raise ValueError("No protein columns to test.")
    return proteins


def fdr_bh(p) -> np.ndarray:
    """Benjamini-Hochberg adjusted p-values (the FDR).

    Missing p-values stay missing and do not count in the family.

    Read more in [Learn: Compare groups](https://signatomics.elenastamatelou.com/learn/compare-groups/).

    Parameters
    ----------
    p : array-like
        The p-values.

    Returns
    -------
    numpy.ndarray
        The adjusted p-values, in the same order.

    See Also
    --------
    - [`holm`][signatomics.stats.holm] : a stricter correction

    Examples
    --------
    ```python
    from signatomics.stats import fdr_bh
    fdr_bh([0.01, 0.04, 0.03, 0.20])
    ```
    """
    p = np.asarray(p, dtype=float)
    out = np.full(p.shape, np.nan)
    ok = ~np.isnan(p)
    m = int(ok.sum())
    if m == 0:
        return out
    pv = p[ok]
    order = np.argsort(pv)
    ranked = pv[order] * m / np.arange(1, m + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    adj = np.empty(m)
    adj[order] = np.minimum(ranked, 1.0)
    out[ok] = adj
    return out


def holm(p) -> np.ndarray:
    """Holm adjusted p-values.

    Missing p-values stay missing and do not count in the family.

    Read more in [Learn: Compare groups](https://signatomics.elenastamatelou.com/learn/compare-groups/).

    Parameters
    ----------
    p : array-like
        The p-values.

    Returns
    -------
    numpy.ndarray
        The adjusted p-values, in the same order.

    See Also
    --------
    - [`fdr_bh`][signatomics.stats.fdr_bh] : the correction the statistics functions use

    Examples
    --------
    ```python
    from signatomics.stats import holm
    holm([0.01, 0.04, 0.03, 0.20])
    ```
    """
    p = np.asarray(p, dtype=float)
    out = np.full(p.shape, np.nan)
    ok = ~np.isnan(p)
    m = int(ok.sum())
    if m == 0:
        return out
    pv = p[ok]
    order = np.argsort(pv)
    stepped = np.maximum.accumulate(pv[order] * (m - np.arange(m)))
    adj = np.empty(m)
    adj[order] = np.minimum(stepped, 1.0)
    out[ok] = adj
    return out


def _fmt_p(p: float) -> str:
    if pd.isna(p):
        return "-"
    return f"{p:.2g}" if p >= 0.001 else f"{p:.1e}"


def _n(count: int, word: str) -> str:
    return f"{count} {word}{'s' if count != 1 else ''}"


@dataclass
class StatsResult:
    """Result of [`compare_groups`][signatomics.stats.compare_groups] and [`correlate`][signatomics.stats.correlate].

    It prints as the report.

    Attributes
    ----------
    title : str
        What was tested.
    lines : list of str
        The report lines.
    table : DataFrame
        One row per protein, sorted by p. The columns are listed under each function.
    pairwise : DataFrame or None
        With three or more groups: every pair of groups, Holm-adjusted within each protein.
    not_tested : DataFrame
        Proteins left out, with the reason. They stay out of the FDR.
    """

    title: str = ""
    lines: list[str] = field(default_factory=list)
    table: pd.DataFrame | None = None       # one row per protein
    pairwise: pd.DataFrame | None = None    # 3+ groups: one row per protein and pair of groups
    not_tested: pd.DataFrame | None = None  # proteins left out, with the reason

    def __str__(self) -> str:
        return format_report(self.title, self.lines)

    def __repr__(self) -> str:       # notebooks show the same text as print()
        return str(self)


def result_lines(out: pd.DataFrame, alpha: float, skipped: list, effect=None) -> list[str]:
    """The report lines on what was tested and found, the findings as a small table.

    ``effect``: a function giving the effect cell of a result row, e.g. ``+0.92 NPX``.
    """
    lines = [f"tested: {_n(len(out), 'protein')}"
             + (f"; not tested: {len(skipped)}, in .not_tested" if skipped else "")]
    sig = out[out["fdr"] < alpha]
    if sig.empty:
        lines.append(f"FDR < {alpha}: 0/{len(out)} proteins (lowest FDR {_fmt_p(out['fdr'].min())})")
        return lines
    lines.append(f"FDR < {alpha}: {len(sig)}/{len(out)} proteins")
    rows = [[str(r["protein"])] + ([effect(r)] if effect else []) + [f"FDR {_fmt_p(r['fdr'])}"]
            for _, r in sig.head(8).iterrows()]
    lines += table_lines(rows)
    if len(sig) > 8:
        lines.append(f"  ... {len(sig)} in total, in .table")
    return lines
