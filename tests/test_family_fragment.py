"""A fragment needs an exact declared interval before loading a molecular backend."""

import pytest

import proteinmt as pmt


def test_family_counts_on_the_complete_axis_do_not_require_structure_or_selection():
    row = pmt.family.AlignedRow
    profile = pmt.family.get_conservation_profile(
        [row("r", "-C-X"), row("q", "AD-E")], reference="r"
    )
    env = pmt.family.FamilyEnvironment(
        profile,
        pmt.characterization.EnvironmentSeries((), None),
        (),
        (),
        (),
        "ACXD",
        family_start=1,
    )
    for i in (0, 3):
        outside = env.conservation_at(i)
        assert outside.issues == ("outside_family_interval",)
        assert outside.family_position is outside.column_index is outside.column is None
        assert outside.reference_frequency is None
    first = env.conservation_at(1)
    assert isinstance(first, pmt.family.FamilyPosition)
    assert (first.reference_position, first.family_position, first.column_index) == (
        1,
        0,
        1,
    )
    assert first.column is profile.columns[1] and first.reference_symbol == "C"
    assert first.reference_frequency == profile.reference_frequencies[1] == 0.5
    last = env.conservation_at(2)
    assert last.issues == ("unresolved_reference",)
    assert last.column is profile.columns[3] and last.column.observed == 1
    assert last.reference_frequency is None
    for bad in (-1, 4):
        with pytest.raises(ValueError, match="outside"):
            env.conservation_at(bad)
    for bad in (True, "1", 1.0):
        with pytest.raises(TypeError, match="integer"):
            env.conservation_at(bad)


def _family(letters="C-D"):
    return pmt.family.get_conservation_profile(
        [pmt.family.AlignedRow("fragment", letters)], reference="fragment"
    )


@pytest.mark.parametrize(
    "start, error",
    [
        (True, TypeError),
        (1.0, TypeError),
        ("1", TypeError),
        (-1, ValueError),
        (0, ValueError),
        (2, ValueError),
        (4, ValueError),
        (None, ValueError),
    ],
)
def test_reject_invalid_or_implicit_interval_before_molecular_work(start, error):
    family = _family()
    reference = pmt.variant.ProteinForm("whole", "ACDE", None, None, None)
    with pytest.raises(error, match="family"):
        pmt.family.project_family_environment(
            None, family, reference_sequence=reference.sequence, family_start=start
        )
    with pytest.raises(error, match="family"):
        pmt.biophysics.assess_folding_evidence(
            None, reference, family=family, family_start=start
        )


def test_explicit_interval_requires_both_axes_and_at_least_one_letter():
    project = pmt.family.project_family_environment
    with pytest.raises(ValueError, match="requires a family"):
        project(None, None, reference_sequence="ACDE", family_start=1)
    with pytest.raises(ValueError, match="complete reference_sequence"):
        project(None, _family(), family_start=0)
    with pytest.raises(ValueError, match="ungapped uppercase"):
        project(None, _family(), reference_sequence="AC-D", family_start=1)
    with pytest.raises(ValueError, match="match the interval"):
        project(None, _family("---"), reference_sequence="ACDE", family_start=1)
    # A difference outside the display selection still invalidates the interval.
    with pytest.raises(ValueError, match="match the interval"):
        project(
            None,
            _family("C-E"),
            reference_sequence="ACDE",
            family_start=1,
            selection=[1],
        )
