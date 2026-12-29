"""A fragment needs an exact declared interval before loading a molecular backend."""

import pytest

import proteinmt as pmt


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
