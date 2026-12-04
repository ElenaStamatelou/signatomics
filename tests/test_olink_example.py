"""Tests for the made-up example data."""

import pandas as pd
import pytest

from signatomics.olink import (add_sample_info, apply_qc, example_npx_file, example_sample_file,
                               qc_report, read_npx)
from signatomics.olink.example import _npx_table, _samples_table


def _both():
    return read_npx([example_npx_file(plate=1), example_npx_file(plate=2)], verbose=False)


def test_example_files_match_the_generator():
    """The files in the package are what the generator makes (rebuild them if this fails)."""
    pd.testing.assert_frame_equal(_both(), _npx_table(), check_dtype=False, check_like=True)
    pd.testing.assert_frame_equal(pd.read_csv(example_sample_file()), _samples_table(), check_dtype=False)


def test_example_data_is_complete():
    a = _both()
    people = a[a["SampleType"] == "SAMPLE"]
    assert people["SampleID"].nunique() == 60 and a["Assay"].nunique() == 92
    assert set(a["PlateID"]) == {"Plate 1", "Plate 2"}
    assert (a[a["SampleType"] != "SAMPLE"].groupby("PlateID")["SampleID"].nunique() == 8).all()


def test_example_data_has_what_the_checks_should_find():
    rep = qc_report(_both(), verbose=False)
    m = rep.measurements
    assert m["warning"].sum() == 2 and m["fail"].sum() == 1
    assert not m["repeat"].any()
    assert m.loc[m["bridging"], "SampleID"].nunique() == 12
    assert sorted(rep.samples.loc[rep.samples["outlier"], "SampleID"]) == ["P07"]
    assert (rep.proteins["below_lod"] > 0.75).sum() >= 8


def test_example_npx_files_are_the_two_plates():
    one = read_npx(example_npx_file(plate=1), verbose=False)
    two = read_npx(example_npx_file(plate=2), verbose=False)
    assert set(one["PlateID"]) == {"Plate 1"} and set(two["PlateID"]) == {"Plate 2"}
    assert one.attrs["read_report"][-1] == "result: 4416 rows = (40 samples + 8 controls) x 92 proteins"
    with pytest.raises(ValueError):
        example_npx_file(plate=3)


def test_read_npx_reads_a_list_of_files_into_one_table():
    one = read_npx(example_npx_file(plate=1), verbose=False)
    two = read_npx(example_npx_file(plate=2), verbose=False)
    both = _both()
    pd.testing.assert_frame_equal(both, pd.concat([one, two], ignore_index=True))
    report = both.attrs["read_report"]
    assert report[0] == "file: example_plate1.csv" and "on 2 plates" in report[-1]
    with pytest.raises(ValueError):
        read_npx([])


def test_example_sample_file_matches_every_sample():
    data = add_sample_info(apply_qc(_both(), verbose=False), example_sample_file(),
                           on="sample_id", verbose=False)
    assert data["group"].notna().all()
    assert set(data["group"]) == {"case", "control"}


def test_group_checks_look_up_the_sample_data_without_adding_it():
    data = _both()
    rep = qc_report(data, group="group", samples=example_sample_file(), on="sample_id", verbose=False)
    assert rep.below_lod_by_group is not None and rep.group_by_plate is not None
    assert "group" not in data.columns
