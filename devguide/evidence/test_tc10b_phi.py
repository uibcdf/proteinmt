"""Published folding Φ, including a zero, on the matching TC10b sequence."""

from dataclasses import replace

import pytest

import proteinmt as pmt
from devguide.evidence.tc10b_phi import (
    REFERENCE,
    STRUCTURE,
    load_2jof,
    tc10b_observations,
)


def test_reported_contrasts_retain_limits_on_attribution():
    r16k, p19a = tc10b_observations()
    # Source text accompanying Figure 4, doi:10.1002/anie.201104085.
    for row, number, original, replacement, value, error in (
        (r16k, 16, "R", "K", 0.1, "±0.15"),
        (p19a, 19, "P", "A", 0.0, "±0.1"),
    ):
        assert row.reference_position == number - 1
        assert row.reference.sequence[number - 1] == original
        assert row.alternate.sequence[number - 1] == replacement
        assert row.kind == "measurement" and row.value == value
        assert row.uncertainty == error and "25 °C" in row.conditions
        assert "two-state" in row.kinetic_model
        assert row.issues == ("unknown_processing", "unknown_chemical_state")
    assert "1.6 ± 0.3" in r16k.source_details and "1.9 ± 0.4" in r16k.source_details
    missing = replace(p19a, value=None)
    assert "missing_value" in missing.issues and "missing_value" not in p19a.issues


def test_reported_phi_follows_2jof_without_counting_models_as_measurements():
    msm = pytest.importorskip("molsysmt")
    pytest.importorskip("mdtraj")
    pytest.importorskip("Bio")
    models = load_2jof()
    assert msm.convert(models, to_form="string:amino_acids_1") == "DAYAQWLKDGGPSSGRPPPS"
    rows = tc10b_observations()
    report = pmt.biophysics.assess_folding_evidence(
        models,
        REFERENCE,
        structure_form=STRUCTURE,
        phi=rows,
        molecule_type="peptide",
        selection=[18, 15, 18, 19],
        structure_indices=[0, 1, 0],
    )
    assert report.phi == rows
    assert report.structure_comparison.unresolved == ("processing", "chemical_state")
    for g, name, label, row in ((15, "ARG", "16", rows[0]), (18, "PRO", "19", rows[1])):
        point = report.for_group(g)
        assert point.phi == (row,) and point.reference_position == g
        assert point.measured_phi == point.predicted_phi == ()
        (placement,) = point.placements
        assert (placement.site.group_name, placement.site.group_id) == (name, label)
    assert report.for_group(19).phi == ()
    assert report.for_group(18).phi[0].value == 0.0
    assert (
        18 in report.region_for_group(18, structure_index=0).coverage.individual_groups
    )
    assert replace(report, phi=rows[:1]).for_group(18).phi == ()
