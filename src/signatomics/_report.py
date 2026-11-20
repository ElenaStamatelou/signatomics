"""One printed style for every report: a title, then short lines of ``label  value``.

Rules of the style (Elena, 2026-11-20):

- the title says what was done, and may carry the key counts:
  ``Quality report: 40 samples, 92 proteins, 1 plate``; plain ASCII only (Windows
  consoles cannot print every character);
- one fact per line: a short label, then the value, lined up; no colons in the printed text;
- a threshold sits in the label as a short tag: ``below LOD (>75%)``, ``outliers (>3 SD)``;
- counts out of a total are written ``1/40``, never "1 of 40";
- reports that check something start each line with a status mark: ``[ok]``, ``[!]`` (look at
  this) or ``[x]`` (failed); ``WARNING ...`` lines become ``[!]`` lines;
- a list of results goes underneath its line, indented, as a small aligned table.

Code writes lines as ``"label: value"`` (optionally starting with a mark, e.g. ``"[!] outliers
(>3 SD): 1/40 samples: P07"``); ``format_report`` turns them into the printed layout.
"""

from __future__ import annotations

import re

_MAX_LABEL = 24          # longer "labels" are sentences: they are not lined up
MARKS = ("[ok]", "[!]", "[x]")
_OF = re.compile(r"\b(\d+) of (\d+)\b")


def _split_mark(line: str) -> tuple[str, str]:
    """('[!]', rest) for a line that starts with a mark or with WARNING; ('', line) otherwise."""
    stripped = line.lstrip()
    for mark in MARKS:
        if stripped.startswith(mark + " "):
            return mark, stripped[len(mark) + 1:]
    if stripped.startswith("WARNING"):
        rest = stripped[len("WARNING"):].lstrip(": ")
        return "[!]", rest
    return "", stripped


def _label(text: str) -> str | None:
    if ": " not in text:
        return None
    label = text.split(": ", 1)[0]
    return label if len(label) <= _MAX_LABEL else None


def fraction(text: str) -> str:
    """'1 of 40 samples' -> '1/40 samples' (counts out of a total)."""
    return _OF.sub(r"\1/\2", text)


def format_report(title: str, lines: list[str]) -> str:
    """The report as printed text."""
    top = [_split_mark(l) for l in lines if not l.startswith(" ")]
    marked = any(m for m, _ in top)
    width = max((len(lab) for _, t in top if (lab := _label(t))), default=0)
    sub_parts = [_split_mark(l) for l in lines if l.startswith(" ")]
    sub_marked = any(m for m, _ in sub_parts)
    sub_width = max((len(lab) for _, s in sub_parts if (lab := _label(s))), default=0)
    out = [fraction(title)]
    for line in lines:
        mark, text = _split_mark(line)
        text = fraction(text)
        lab = _label(text)
        body = f"{lab:<{width if not line.startswith(' ') else sub_width}}  {text.split(': ', 1)[1]}" if lab else text
        if line.startswith(" "):
            indent = "  " + " " * 6 if marked else "    "
            out.append(indent + (f"{mark or '':<5} " if sub_marked else "") + body)
        elif marked:
            out.append(f"  {mark or '':<5} {body}")
        else:
            out.append("  " + body)
    return "\n".join(out)


def table_lines(rows: list[list[str]]) -> list[str]:
    """Rows of cells as sub-lines of a report, every column lined up (text left, numbers right)."""
    if not rows:
        return []
    widths = [max(len(r[i]) for r in rows) for i in range(len(rows[0]))]

    def cell(text: str, i: int) -> str:
        numeric = text[:1] in "+-0123456789"
        return text.rjust(widths[i]) if numeric and i else text.ljust(widths[i])

    return ["  " + "   ".join(cell(c, i) for i, c in enumerate(r)).rstrip() for r in rows]
