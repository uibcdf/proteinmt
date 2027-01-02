"""Cross-check the alignment, deposited groups and published probe assignments."""

from collections import Counter
from dataclasses import replace

import pytest

import proteinmt as pmt
from devguide.evidence.apomyoglobin import (
    APO_FORM,
    OXY_FORM,
    load_1mbo,
    pulse_observations,
)
from devguide.evidence.myoglobin_family import (
    FAMILY_START,
    PANEL,
    REFERENCE,
    myoglobin_profile,
)


@pytest.fixture(scope="module")
def system():
    pytest.importorskip("molsysmt")
    pytest.importorskip("Bio")
    pytest.importorskip("mdtraj")
    return load_1mbo()


@pytest.fixture(scope="module")
def review(system):
    return pmt.biophysics.assess_folding_evidence(
        system,
        APO_FORM,
        structure_form=OXY_FORM,
        family=myoglobin_profile(),
        family_start=FAMILY_START,
        protection=pulse_observations(),
        selection=[142, 9, 65, 24, 25, 141, 65],
    )


def test_assay_series_keeps_whole_specimen_and_structural_scope_separate(review):
    b = pmt.biophysics
    exposure = b.review_exposure(review.environment)
    row = b.PropertyReading(
        source="illustrative missing assay",
        form=APO_FORM,
        assay=None,
        endpoint="transition_temperature",
        definition=None,
        conditions=b.AssayConditions(),
        value=None,
    )
    series = b.review_property_series(
        APO_FORM, [row], exposure=exposure, structure_form=OXY_FORM
    )
    assert series.exposure is exposure
    assert series.structure_comparison == review.structure_comparison
    assert series.structure_comparison.differences == ("chemical_state",)
    assert series.structure_comparison.unresolved == ("processing",)
    assert len(series.rows) == 1 and len(exposure.region_for_group(65).rows) == 18
    assert series.rows[0].reading is row and series.rows[0].value is None
    report = b.characterize_protein(
        review.environment, form=APO_FORM, folding=review, properties=series
    )
    assert report.exposure is exposure and report.properties is series
    point = report.for_group(65).position
    assert point.folding == review.for_position(65)
    assert point.conservation.reference_frequency == 22 / 124
    assert len(report.region_for_group(65).family_positions) == 18
    assert report.for_position(66).folding.protection == ()
    with pytest.raises(ValueError, match="different exposure"):
        b.characterize_protein(
            review.environment,
            form=APO_FORM,
            properties=series,
            exposure=b.review_exposure(review.environment),
        )
    with pytest.raises(ValueError, match="inconsistent structural"):
        b.characterize_protein(
            review.environment,
            form=APO_FORM,
            folding=review,
            properties=b.review_property_series(
                APO_FORM, [], exposure=exposure, structure_form=APO_FORM
            ),
        )
    with pytest.raises(ValueError, match="together"):
        b.review_property_series(APO_FORM, [], exposure=exposure)
    with pytest.raises(ValueError, match="sequence"):
        b.review_property_series(
            APO_FORM,
            [],
            exposure=exposure,
            structure_form=replace(OXY_FORM, sequence="A" * 153),
        )
    with pytest.raises(TypeError, match="projection"):
        b.review_property_series(
            APO_FORM,
            [],
            exposure=b.review_exposure(review.environment.series),
            structure_form=OXY_FORM,
        )


def test_regional_evidence_on_the_full_chain(system):
    rows = pulse_observations()
    report = pmt.biophysics.assess_folding_evidence(
        system,
        APO_FORM,
        structure_form=OXY_FORM,
        protection=rows,
        family=myoglobin_profile(),
        family_start=FAMILY_START,
    )
    regions = report.regions_for_structure(0)
    assert len(regions) == 17
    assert sum(view.region.assignment == "H" for view in regions) == 8
    assert sum(len(view.sites) for view in regions) == 153
    assert sum(bool(view.protection) for view in regions) == 3
    for row, first, last, covered, observed in zip(
        rows, (3, 124, 58), (34, 148, 75), (10, 18, 18), (9, 142, 65), strict=True
    ):
        (view,) = report.regions_for_record(row, structure_index=0)
        assert view.region.groups == tuple(range(first, last + 1))
        assert view.groups_for(row) == (observed,)
        assert sum(site.column is not None for site in view.sites) == covered
        assert view.protection[0] is row
        coverage = view.coverage
        assert coverage.extent == last - first + 1
        assert (
            coverage.selected_groups == coverage.identical_groups == view.region.groups
        )
        assert len(coverage.counted_groups) == len(coverage.family_groups) == covered
        assert coverage.individual_groups == (observed,)
        assert coverage.interval_groups == ()
    (helix,) = report.regions_for_record(rows[2], structure_index=0)
    assert helix.sites[65 - 58].column_index == 276
    assert helix.sites[65 - 58].reference_frequency == 22 / 124


def test_excluding_val66_changes_coverage_without_changing_the_helix(system):
    panel = myoglobin_profile()
    rows = pulse_observations()
    groups = tuple(g for g in range(58, 76) if g != 65)
    report = pmt.biophysics.assess_folding_evidence(
        system,
        APO_FORM,
        structure_form=OXY_FORM,
        family=panel,
        family_start=FAMILY_START,
        protection=rows,
        selection=groups,
    )
    (view,) = report.regions_for_structure(0)
    assert view.region.groups == tuple(range(58, 76))
    assert view.coverage.extent == 18
    assert view.coverage.selected_groups == view.coverage.identical_groups == groups
    assert view.coverage.family_groups == view.coverage.counted_groups == groups
    assert view.coverage.individual_groups == view.coverage.interval_groups == ()
    assert report.for_position(65).protection[0] is rows[2]
    assert report.for_position(65).conservation.column is panel.columns[276]
    assert report.regions_for_record(rows[2], structure_index=0) == ()


def test_raw_stockholm_reference_and_counts():
    pytest.importorskip("Bio")
    lines = PANEL.read_text(encoding="ascii").splitlines()
    rows = [line.split() for line in lines if line.startswith("MYG_")]
    assert len(rows) == len({name for name, _ in rows}) == 125
    source = dict(rows)[REFERENCE]
    assert len(source) == 698
    letters = "".join(symbol.upper() for symbol in source if symbol.isalpha())
    assert letters == APO_FORM.sequence[25:142] == OXY_FORM.sequence[25:142]
    # P02185 residue 67 is PDB label 66, and residue 41 in the aligned interval.
    assert sum(c.isalpha() for c in source[:276]) == 40
    assert source[276].upper() == "V"
    counts = Counter(seq[276].upper() for _, seq in rows)
    assert counts.pop("B") == 1
    family = myoglobin_profile()
    assert family.reference_row.sample_id == "P02185.2"
    assert len(set(r.sample_id for r in family.rows)) == 125
    assert family.columns[276].counts == counts
    assert counts["V"] == 22 and counts.total() == 124


def test_boundaries_exclude_flanks_without_losing_measurements(review):
    env = review.environment
    assert env.reference_sequence == APO_FORM.sequence
    assert env.family_start == 25
    for group, local, column in [
        (24, None, None),
        (25, 0, 60),
        (65, 40, 276),
        (141, 116, 642),
        (142, None, None),
    ]:
        site = env.for_group(group)
        assert site.reference_position == group
        assert (site.family_position, site.column_index) == (local, column)
        assert site.status == "identical"
        if local is None:
            assert site.column is site.reference_frequency is None
        else:
            assert site.column is env.family.columns[column]
            assert site.column.reference_position == local
    assert env.for_group(65).reference_frequency == pytest.approx(22 / 124)
    assert env.for_structure(0)[-1] is env.for_structure(0)[2]
    assert len(review.protection) == 3
    assert review.structure_comparison.differences == ("chemical_state",)
    for group, label, result in [(9, "V10", "S"), (65, "V66", "W"), (142, "A143", "M")]:
        (row,) = review.for_group(group).protection
        assert (row.exchange.source_label, row.result) == (label, result)
        region = review.region_for_group(group)
        assert region.region.assignment == "H"
        assert region.groups_for(row) == (group,)
        assert region.anchor_site is env.for_group(group)
    assert review.for_group(141).protection == ()
    assert env.for_group(9).column_index is None


def test_protection_and_partial_family_coverage_survive_selection(review):
    point = review.for_group(65)
    support = point.conservation
    assert point.protection[0].exchange.source_label == "V66"
    assert support.profile is review.environment.family
    assert support.issues == ()
    assert (
        support.reference_position,
        support.family_position,
        support.column_index,
    ) == (65, 40, 276)
    assert support.column is point.placements[0].site.column
    assert support.reference_frequency == 22 / 124
    for index in (9, 142):
        uncovered = review.for_position(index)
        assert uncovered.protection and uncovered.conservation.issues == (
            "outside_family_interval",
        )
    unselected = review.for_position(66)
    assert unselected.placements[0].site is None
    assert unselected.conservation.family_position == 41
    assert (
        unselected.conservation.column
        is support.profile.columns[support.profile.reference_columns[41]]
    )


def test_comparisons_use_family_positions_and_the_full_molecular_map(review):
    env = review.environment
    comparison = pmt.family.compare_conservation_profiles(
        env.family, env.family, min_observed=1, min_coverage=0.8
    )
    assert comparison.for_group(env, 65) is comparison.for_position(40)
    assert comparison.for_group(env, 141).status == "incomparable"
    assert comparison.for_group(env, 142) is None
    assert comparison.for_group(env, 9) is None
    assert all(
        site.family_position is not None
        for site in env.ranked_residues(min_observed=1, min_coverage=0)
    )


def test_explicit_repeat_and_missing_sample_counts(system):
    # Choose a later occurrence of a repeated letter explicitly.
    position = APO_FORM.sequence.index("V", 10)
    family = pmt.family.get_conservation_profile(
        [pmt.family.AlignedRow("short", "-V")], reference="short", count_by="sample"
    )
    env = pmt.family.project_family_environment(
        system,
        family,
        reference_sequence=APO_FORM.sequence,
        family_start=position,
        selection=[9, position],
    )
    assert env.for_group(9).family_position is None
    selected = env.for_group(position)
    assert (selected.family_position, selected.column_index) == (0, 1)
    assert selected.column is selected.reference_frequency is None
    missing = env.conservation_at(position)
    assert missing.issues == ("sample_counts_unavailable",)
    assert missing.column_index == 1 and missing.column is None
    assert missing.reference_frequency is None
    assert env.conservation_at(9).issues == ("outside_family_interval",)
    assert env.family.issues[0].reason == "missing_sample_id"
    review = pmt.biophysics.FoldingReview(APO_FORM, env, (), ())
    coverage = review.region_for_group(position).coverage
    assert coverage.family_groups == (position,)
    assert coverage.counted_groups is None
