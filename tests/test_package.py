"""The simplest possible test: can Python find and load the package?"""

import signatomics
import signatomics.olink


def test_package_has_a_version():
    """The version in the package matches pyproject.toml (and CITATION.cff), so a release
    cannot go out with two different version numbers."""
    import re
    from pathlib import Path
    root = Path(__file__).resolve().parents[1]
    pyproject = re.search(r'^version = "([^"]+)"', (root / "pyproject.toml").read_text(encoding="utf-8"), re.M)
    citation = re.search(r"^version: (\S+)", (root / "CITATION.cff").read_text(encoding="utf-8"), re.M)
    assert re.fullmatch(r"\d+\.\d+\.\d+", signatomics.__version__)
    if pyproject:                      # the source tree (not an installed copy without it)
        assert signatomics.__version__ == pyproject.group(1)
    if citation:
        assert signatomics.__version__ == citation.group(1)


def test_olink_public_functions_one_per_step():
    """The public list is deliberately short: helpers live as tables inside the reports."""
    assert set(signatomics.olink.__all__) == {
        "read_npx", "add_sample_info",
        "qc_report", "apply_qc",
        "plot_below_lod", "plot_npx_strip", "plot_group_by_plate", "plot_sample_qc",
        "bridge_check", "bridge_plates",
        "plot_bridge_shift", "plot_bridge_bland_altman", "plot_bridge_scatter", "plot_bridge_pca",
        "to_wide",
        "example_file", "example_data", "example_samples",
        "QCReport", "BridgeCheck",
    }
    for name in signatomics.olink.__all__:
        assert hasattr(signatomics.olink, name)
