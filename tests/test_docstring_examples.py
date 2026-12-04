"""Every Examples block in a public docstring runs (the reference is code, so it is tested).

The examples follow the Learn pages: they reuse the names of the synthetic example
(``data``, ``plate1``, ``clean``, ``bridged``, ``table``, ``result``). Each block runs in a fresh
copy of a namespace that holds those names, built once per package.
"""

from __future__ import annotations

import inspect
import re

import pandas as pd
import pytest

import signatomics.eda as eda
import signatomics.olink as so
import signatomics.signature as sig
import signatomics.stats as st

BLOCK = re.compile(r"Examples\n\s*-{3,}\n\s*```python\n(.*?)\n\s*```", re.S)


def _blocks(module):
    out = []
    for name in getattr(module, "__all__", dir(module)):
        obj = getattr(module, name)
        objs = [obj] + ([m for _, m in inspect.getmembers(obj, inspect.isfunction)
                         if not m.__name__.startswith("_")] if inspect.isclass(obj) else [])
        for o in objs:
            doc = inspect.getdoc(o) or ""
            for code in BLOCK.findall(doc):
                out.append(pytest.param(module.__name__, code, id=f"{module.__name__}.{o.__qualname__}"))
    return out


_CACHE: dict[str, dict] = {}


def _q(fn, *args, **kwargs):
    """Call quietly when the function has a report."""
    if "verbose" in inspect.signature(fn).parameters:
        kwargs["verbose"] = False
    return fn(*args, **kwargs)


def _namespace(package: str) -> dict:
    if package in _CACHE:
        return _CACHE[package]
    ns = {"so": so, "pd": pd}
    data = _q(so.read_npx, [so.example_npx_file(plate=1), so.example_npx_file(plate=2)])
    clean = _q(so.apply_qc, data)
    bridged = _q(so.bridge_plates, clean)
    table = _q(so.to_wide, _q(so.add_sample_info, bridged, so.example_sample_file(), on="sample_id"))
    ns.update(data=data, clean=clean, bridged=bridged, table=table,
              plate1=_q(so.read_npx, so.example_npx_file(plate=1)))
    if package in ("signatomics.stats", "signatomics.eda"):
        ns["result"] = _q(st.compare_groups, table, "group", reference="control")
        ns["adjusted"] = _q(st.compare_groups, table, "group", reference="control",
                            covariates=["age", "sex"])
    if package == "signatomics.signature":
        ns["result"] = _q(sig.find_signature, table, "group", positive="case")
    _CACHE[package] = ns
    return ns


CASES = [c for m in (so, eda, st, sig) for c in _blocks(m)]


@pytest.mark.parametrize("package, code", CASES)
def test_docstring_example_runs(package, code):
    ns = dict(_namespace(package))
    exec(compile(code, "<docstring example>", "exec"), ns)


def test_examples_were_found():
    assert len(CASES) >= 35
