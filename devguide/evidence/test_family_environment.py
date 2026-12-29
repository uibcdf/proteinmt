"""Control original family columns, copies and independent evidence axes."""

from dataclasses import replace

import pytest

from devguide.evidence.family_environment_example import illustrative_inputs
from devguide.evidence.region_example import load_1tcd, load_partial_181l
from devguide.evidence.series_example import load_pdb_models
from proteinmt.biophysics import review_folded_fraction, review_folding_ddg
from proteinmt.family import (
    AlignedRow,
    compare_conservation_profiles,
    get_conservation_profile,
    project_family_environment,
    review_family_sampling,
)


@pytest.fixture(scope="module")
def msm():
    owner = pytest.importorskip("molsysmt")
    pytest.importorskip("mdtraj")
    pytest.importorskip("Bio")
    return owner


@pytest.fixture(scope="module")
def models(msm):
    return load_pdb_models(get_missing_bonds=True)


def _family(reference):
    return get_conservation_profile([AlignedRow("r", reference)], reference="r")


def _place(models, family, selection=(4,), **kwargs):
    return project_family_environment(
        models, family, selection=selection, molecule_type="peptide", **kwargs
    )


def test_family_votes_and_folding_observations_are_independent_of_frames(msm, models):
    original = msm.copy(models)
    sequence = msm.convert(models, to_form="string:amino_acids_1")
    family, change = illustrative_inputs(sequence)
    standalone = get_conservation_profile(
        family.rows, reference="reference", count_by="sample"
    )
    result = _place(
        models,
        family,
        [4, 1, 4, 15],
        structure_indices=[2, 1, 2],
        contact_threshold="4 angstroms",
        folding=[change],
    )
    assert result.family is family and result.family.columns == standalone.columns
    assert result.series.structure_ids == ("3", "2", "3")
    assert [row.group_index for row in result.rows] == [4, 1, 15]
    site, first, repeated, last = result.for_structure(2)
    assert site is repeated is result.for_group(4)
    assert (site.group_name, site.group_id, site.reference_symbol) == ("GLN", "5", "Q")
    assert (site.reference_position, site.column_index) == (4, 5)
    assert site.column is family.columns[5]
    assert site.column.counts == {"A": 2, "Q": 1}
    assert family.occurrence_columns[5].counts == {"A": 3, "Q": 1}
    assert (
        site.reference_frequency == 1 / 3
        and site.column.most_frequent_fraction == 2 / 3
    )
    assert site.environment.requested == 2
    assert site.environment.for_neighbor(15).structure_ids == ("2",)
    assert site.folding == (change,) and change.crosses_below(0.5)
    assert first.folding == last.folding == ()
    assert result.ranked_residues(min_observed=2, min_coverage=0.6) == (
        first,
        last,
        site,
    )
    assert result.ranked_residues(min_observed=3, min_coverage=1) == (first, site)
    assert msm.compare(models, original)
    assert msm.compare(models, original, coordinates=True, box=True)


def test_retain_each_comparison_without_pooling_or_guessing_a_position(msm, models):
    sequence = msm.convert(models, to_form="string:amino_acids_1")
    family, change = illustrative_inputs(sequence)
    contrast = change.contrast

    def incomplete(alternate):
        return review_folded_fraction(
            contrast.forms.reference,
            alternate,
            readout=contrast.reference.readout,
            reference_reading=contrast.reference.reading,
            alternate_reading=None,
        )

    missing = incomplete(contrast.forms.alternate)
    unknown = incomplete(replace(contrast.forms.alternate, sequence=None))
    observations = (change, missing, unknown)
    result = _place(models, family, [4, 5], folding=observations)
    assert result.folding == observations
    assert result.for_group(4).folding == (change, missing)
    assert missing.delta is None and "alternate_missing_reading" in missing.issues
    assert unknown.reference_position is None
    assert result.for_group(5).folding == ()


def test_energy_reports_have_their_own_endpoint_and_reference(msm, models):
    sequence = msm.convert(models, to_form="string:amino_acids_1")
    family, change = illustrative_inputs(sequence)
    energy = review_folding_ddg(
        change.forms.reference,
        change.forms.alternate,
        source="synthetic.1",
        kind="prediction",
        states="F,U",
        conditions="setting A",
        process="unfolding",
        order="alternate_minus_reference",
        value="-3 kJ/mol",
    )
    result = _place(models, family, [4, 5], folding=[change], folding_ddg=[energy])
    assert result.for_group(4).folding == (change,)
    assert result.for_group(4).folding_ddg == result.folding_ddg == (energy,)
    assert result.for_group(5).folding_ddg == ()
    assert msm.pyunitwizard.get_value(energy.value, to_unit="kJ/mol") == 3
    with pytest.raises(TypeError, match="FoldingDDG"):
        _place(models, family, folding_ddg=[change])
    with pytest.raises(ValueError, match="folding reference"):
        _place(models, _family("AAA"), folding_ddg=[energy])


def test_sampling_uses_existing_placement_and_leaves_readings_unchanged(msm, models):
    sequence = msm.convert(models, to_form="string:amino_acids_1")
    family, change = illustrative_inputs(sequence)
    environment = _place(models, family, [4, 4, 15], folding=[change])
    result = review_family_sampling(
        family,
        strata={"s0": "first", "s1": "other", "s2": "other"},
        min_observed=2,
        min_coverage=0.7,
    )
    site = result.for_group(environment, 4)
    assert site is result.for_position(4)
    assert site.after.column is environment.for_group(4).column
    assert site.after.most_frequent == ("A", "Q")
    assert site.after.reference_frequency == 0.5
    assert environment.for_group(4).folding == (change,)
    assert result.for_group(environment, 15).status == "incomparable"
    unrelated = _family(sequence)
    other = compare_conservation_profiles(
        unrelated, unrelated, min_observed=1, min_coverage=0
    )
    with pytest.raises(ValueError, match="one of the compared"):
        other.for_group(environment, 4)


def test_projection_joins_two_complete_chains_before_clipping_the_view(msm):
    system, copies = load_1tcd()
    sequence = msm.convert(
        system, to_form="string:amino_acids_1", group_indices=copies[1]
    )
    family = _family(sequence[:2] + "-" + sequence[2:])
    result = project_family_environment(system, family, selection=[254, 5, 254, 248])
    assert (
        tuple(p.positions.selected_reference_indices for p in result.placements)
        == copies
    )
    first, second = result.placements
    assert first.positions.pair_status[0] == "gap"
    assert second.positions.reference_indices[0] == 248
    b, a, repeated, start = result.for_structure(0)
    assert repeated is b
    assert a.column is b.column is family.columns[7]
    assert a.column.requested == 1 and a.reference_position == b.reference_position == 6
    assert (a.molecule_index, b.molecule_index) == (0, 1)
    comparison = compare_conservation_profiles(
        family, family, min_observed=1, min_coverage=1
    )
    assert comparison.for_group(result, 254) is comparison.for_group(result, 5)
    assert start.column is family.columns[0]
    assert family.columns[2].reference_position is None
    single = project_family_environment(system, family, selection=[5])
    assert single.placements == (first,)
    assert single.for_group(5).column is a.column
    with pytest.raises(ValueError, match="outside"):
        single.for_group(254)


@pytest.mark.parametrize(
    "symbol,expected", [("A", "substitution"), ("X", "unresolved_reference")]
)
def test_no_family_values_for_a_different_or_unresolved_symbol(
    msm, models, symbol, expected
):
    sequence = msm.convert(models, to_form="string:amino_acids_1")
    family = _family(sequence[:4] + symbol + sequence[5:])
    result = _place(models, family, [4, 5])
    excluded, neighbor = result.rows
    assert excluded.status == expected and excluded.reference_position == 4
    assert excluded.reference_frequency is excluded.column is None
    support = result.conservation_at(4)
    assert support.column is family.columns[4]
    if expected == "substitution":
        assert support.reference_frequency == 1
    else:
        assert support.reference_frequency is None
        assert support.issues == ("unresolved_reference",)
    comparison = compare_conservation_profiles(
        family, family, min_observed=1, min_coverage=1
    )
    assert comparison.for_group(result, 4) is None
    assert excluded.environment.sasa is not None
    assert neighbor.status == "identical" and neighbor.reference_frequency == 1
    assert result.ranked_residues(min_observed=1, min_coverage=1) == (neighbor,)


def test_alignment_gaps_and_unavailable_counts_keep_their_separate_reasons(msm, models):
    repeat = _place(models, _family("AAA"))
    assert repeat.placements[0].positions.pair_status == ("ambiguous",) * 3
    assert repeat.rows[0].status == "unpaired_group" and repeat.rows[0].column is None
    empty = _place(models, _family("---"))
    assert empty.rows[0].status == "empty_reference"
    sequence = msm.convert(models, to_form="string:amino_acids_1")
    conflict = get_conservation_profile(
        [AlignedRow("r", sequence)], reference="r", count_by="sample"
    )
    result = _place(models, conflict)
    assert result.rows[0].status == "identical" and result.rows[0].column is None
    assert result.ranked_residues(min_observed=1, min_coverage=0) is None
    assert result.family.occurrence_columns[4].observed == 1
    assert result.family.issues[0].reason == "missing_sample_id"


def test_no_placement_keeps_the_full_table(msm, models):
    sequence = msm.convert(models, to_form="string:amino_acids_1")
    family = _family(sequence)
    limited = _place(models, family, max_alignment_cells=1)
    assert limited.placements[0].positions.status == "unevaluated"
    assert limited.rows[0].status == "alignment_cell_budget"
    partial = project_family_environment(load_partial_181l(), family, selection=[4])
    assert partial.rows[0].status == "unassessed_molecular_chain"
    for result in (limited, partial):
        assert result.family.columns is family.columns
        assert result.rows[0].environment.sasa is not None
        assert result.rows[0].column is None
    assert _place(models, family, []).rows == ()
    with pytest.raises(ValueError, match="structure indices"):
        _place(models, family, structure_indices=None)


def test_rejects_unrelated_folding_reference_or_mixed_states(msm, models):
    sequence = msm.convert(models, to_form="string:amino_acids_1")
    family, change = illustrative_inputs(sequence)
    with pytest.raises(ValueError, match="folding reference"):
        _place(models, _family("AAA"), folding=[change])
    short = msm.extract(models, structure_indices=[0, 1])
    short.chemical_states.append_state()
    msm.set(short, structure_chemical_state_index=[0, 1])
    with pytest.raises(ValueError, match="one chemical state"):
        _place(short, family, structure_indices=[0, 1])
    other = _place(short, family, structure_indices=[1])
    assert other.rows[0].status == "non_reference_state"
