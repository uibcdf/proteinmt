"""Contracts a consumer can exercise from an installed package."""

import importlib
import inspect
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace
from typing import get_args, get_type_hints

import pytest

import proteinmt as pmt


def test_public_names_are_resolvable_and_owned_by_the_package():
    reference = (Path(__file__).resolve().parents[1] / "docs/api.md").read_text(
        encoding="utf-8"
    )
    assert set(pmt.__all__) == {
        "characterization",
        "design",
        "family",
        "function",
        "biophysics",
        "variant",
    }
    for name in pmt.__all__:
        area = importlib.import_module(f"proteinmt.{name}")
        assert area is getattr(pmt, name)
        assert len(set(area.__all__)) == len(area.__all__)
        for operation in area.__all__:
            assert not operation.startswith("_")
            assert getattr(area, operation).__module__.startswith("proteinmt.")
            function = getattr(area, operation)
            if inspect.isfunction(function):
                assert f"`pmt.{name}.{operation}`" in reference
                assert inspect.getdoc(function)
                result = get_type_hints(function)["return"]
                if "return_recorda" in inspect.signature(function).parameters:
                    native, recorded = get_args(result)
                    assert recorded == tuple[native, object]
                    result = native
                for report in get_args(result) or (result,):
                    assert report.__name__ in area.__all__
                    assert getattr(area, report.__name__) is report
                    assert callable(report._repr_pretty_)


def test_import_and_family_profile_need_no_optional_provider(tmp_path):
    # Start a fresh reader with only the path to the tested package added.
    script = """
import sys
from typing import get_type_hints
sys.path.insert(0, sys.argv[1])
import proteinmt as pmt
for area in pmt.__all__:
    namespace = getattr(pmt, area)
    for name in namespace.__all__:
        get_type_hints(getattr(namespace, name))
profile = pmt.family.get_conservation_profile(
    [pmt.family.AlignedRow("ref", "A-X")], reference="ref"
)
assert profile.reference_frequencies == (1.0, None, None)
assert not {"devguide", "molsysmt", "pyunitwizard", "mdtraj", "Bio", "praxis", "peptidemt","networkx"}.intersection(sys.modules)
"""
    subprocess.run(
        [
            sys.executable,
            "-I",
            "-S",
            "-B",
            "-c",
            script,
            str(Path(pmt.__file__).parent.parent),
        ],
        cwd=tmp_path,
        timeout=15,
        check=True,
    )


def test_annotations_identify_the_public_frame_and_observation_types():
    c = pmt.characterization
    assert get_type_hints(c.RegionSeries)["frames"] == tuple[c.RegionReport, ...]
    assert (
        get_type_hints(c.EnvironmentSeries)["frames"] == tuple[c.EnvironmentReport, ...]
    )
    assert get_type_hints(c.RegionObservation)["region"] == c.Region | None
    assert (
        get_type_hints(c.EnvironmentObservation)["row"] == c.ResidueEnvironment | None
    )
    assert get_type_hints(c.RegionReport.for_group)["return"] is c.RegionObservation
    assert (
        get_type_hints(c.EnvironmentReport.for_group)["return"] is c.ResidueEnvironment
    )
    assert (
        get_type_hints(c.EnvironmentComparison.for_group)["return"] is c.ResidueChange
    )
    for report in (c.EnvironmentSeries, c.EnvironmentReport):
        assert get_type_hints(report.region_for_group)["return"] is c.RegionEnvironment
    b = pmt.biophysics
    assert get_type_hints(b.FoldingReview.region_for_group)["return"] is b.FoldingRegion
    assert get_type_hints(b.FoldingRegion.coverage.fget)["return"] is b.FoldingCoverage
    for method in (
        b.FoldingReview.regions_for_structure,
        b.FoldingReview.regions_for_record,
    ):
        assert get_type_hints(method)["return"] == tuple[b.FoldingRegion, ...]
    assert get_type_hints(b.FoldingRegion)["environment"] is c.RegionEnvironment


def show(report):
    chunks = []
    report._repr_pretty_(SimpleNamespace(text=chunks.append), False)
    return "".join(chunks)


def test_notebook_text_keeps_missing_values_and_frame_counts_without_expanding_rows():
    profile = pmt.family.get_conservation_profile(
        [pmt.family.AlignedRow("ref", "AC" * 100)], reference="ref", count_by="sample"
    )
    text = show(profile)
    assert "columns=None" in text and "issues=1" in text
    assert "ACAC" not in text and len(profile.occurrence_columns) == 200

    c = pmt.characterization
    position = c.RequestedPosition(1, None, "unassigned")
    frame = c.RegionReport(2, ("C", "NA"), (), (position,), 0, "protein")
    series = c.RegionSeries((frame, frame))
    assert "unresolved=1" in show(frame)
    assert "frames=2, distinct_structures=1" in show(series)
    assert "requested=1, observed=0" in show(series.for_group(1))
    assert frame.for_group(1).issue == "unassigned"


def test_notebook_form_summaries_distinguish_missing_readings_from_zero_change():
    v = pmt.variant
    left = v.ProteinForm("first", "AC" * 200, "control", "intact", "apo")
    right = v.ProteinForm("second", "AS" + "AC" * 199, "control", "intact", "apo")
    readout = v.Readout("test", "folded_fraction", "same", "fraction")
    reading = v.Reading("a", "first", readout, 0.5, None)
    contrast = v.review_contrast(
        left, right, readout=readout, reference_reading=reading, alternate_reading=None
    )
    change = pmt.biophysics.review_folded_fraction(
        left,
        right,
        readout=readout,
        reference_reading=reading,
        alternate_reading=v.Reading("b", "second", readout, 0.5, None),
    )
    for result in (contrast.forms, contrast.alternate, contrast, change):
        assert "ACAC" not in show(result) and "ACAC" in repr(result)
    assert "differences=('sequence',)" in show(contrast.forms)
    assert "value=None" in show(contrast.alternate)
    assert "difference=None" in show(contrast)
    assert "alternate_issues=('missing_reading',)" in show(contrast)
    assert "agreement=None" in show(contrast)
    assert "reference_position=1" in show(change) and "delta=0.0" in show(change)


def test_notebook_energy_retains_the_bound_and_distinguishes_form_and_site():
    pytest.importorskip("pyunitwizard")
    v = pmt.variant
    row = pmt.biophysics.review_folding_ddg(
        v.ProteinForm("first", "AC", "control", "intact", "apo"),
        v.ProteinForm("second", "AC", "control", "intact", "holo"),
        source="control",
        kind="measurement",
        states="F, U",
        conditions="test",
        process="unfolding",
        order="alternate_minus_reference",
        value="-1 kcal/mol",
        relation="<",
    )
    text = show(row)
    assert "ProteinForm(" not in text and "kind='measurement'" in text
    assert "form_relation='>'" in text and f"form_value={row.form_value!r}" in text
    assert "relation=None, value=None" in text and "different_chemical_state" in text
    assert "uncertainty=None" in text and row.reported_relation == "<"


def test_empty_environment_series_has_no_implicit_structure():
    series = pmt.characterization.EnvironmentSeries((), None)
    with pytest.raises(ValueError, match="no structures"):
        series.region_for_group(0)
    with pytest.raises(ValueError, match="outside the requested series"):
        series.region_for_group(0, structure_index=0)


@pytest.mark.parametrize("same_system", [True, False])
@pytest.mark.parametrize("axis", ["structure_index", "reference_structure_index"])
def test_comparisons_reject_invalid_frames_before_loading_either_system(
    same_system, axis
):
    query = object()
    reference = query if same_system else object()
    c = pmt.characterization
    for invalid in (True, 1.0, [0]):
        with pytest.raises(TypeError, match="integer structure index"):
            c.compare_structural_regions(query, reference, **{axis: invalid})
        with pytest.raises(TypeError, match="integer structure index"):
            c.compare_residue_environments(
                query,
                reference,
                selection=[0],
                contact_threshold="4 angstroms",
                **{axis: invalid},
            )


@pytest.mark.parametrize(
    "operation",
    [
        pmt.characterization.get_structural_regions,
        pmt.characterization.get_residue_environment,
    ],
)
def test_reject_conflicting_frames_before_loading_a_system(operation):
    with pytest.raises(ValueError, match="either"):
        operation(None, structure_index=0, structure_indices=[0])
    with pytest.raises(TypeError, match="integer"):
        operation(None, structure_index=True)
    with pytest.raises(ValueError, match="molecule_type"):
        operation(None, molecule_type="water")


@pytest.mark.parametrize("broken", [False, True])
@pytest.mark.parametrize("provider", ["molsysmt", "networkx"])
def test_missing_provider_and_failed_import_are_distinct(tmp_path, broken, provider):
    if broken:
        (tmp_path / f"{provider}.py").write_text(
            'raise ImportError("missing internal dependency")\n', encoding="utf-8"
        )
    script = """
import sys
sys.path[:0] = sys.argv[1:3]
import proteinmt as pmt
broken = sys.argv[3] == "True"
provider = sys.argv[4]
if not broken:
    sys.modules[provider] = None
try:
    if provider == "networkx":
        pmt.family.review_family_partition({"A": ["F"]}, source="example")
    else:
        pmt.characterization.get_structural_regions(None)
except ImportError as exc:
    if broken:
        assert str(exc) == "missing internal dependency", exc
    else:
        channel = "conda-forge" if provider == "networkx" else "uibcdf"
        assert provider in str(exc) and channel in str(exc), exc
else:
    raise AssertionError("provider failure was suppressed")
"""
    subprocess.run(
        [
            sys.executable,
            "-P",
            "-B",
            "-c",
            script,
            str(tmp_path),
            str(Path(pmt.__file__).parent.parent),
            str(broken),
            provider,
        ],
        cwd=tmp_path,
        timeout=30,
        check=True,
    )
