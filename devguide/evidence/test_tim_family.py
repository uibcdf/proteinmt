"""Check Pfam source columns against the independent 1TCD deposit labels."""

import json
from collections import Counter
from fractions import Fraction
from pathlib import Path

import pytest

from devguide.evidence.region_example import load_1tcd, verified_source
from devguide.evidence.tim_family import REFERENCE, example_strata, gap_view, panel_rows
from proteinmt.family import (
    get_conservation_profile,
    project_family_environment,
    review_family_sampling,
)


@pytest.fixture(scope="module")
def profile():
    pytest.importorskip("Bio")
    return get_conservation_profile(
        panel_rows(), reference=REFERENCE, count_by="sample"
    )


@pytest.fixture(scope="module")
def system():
    pytest.importorskip("molsysmt")
    pytest.importorskip("mdtraj")
    return load_1tcd()[0]


def test_stockholm_columns_survive_subsetting_and_normalization(profile):
    assert not profile.issues
    assert len({row.sample_id for row in profile.rows}) == len(profile.rows) == 8
    assert profile.reference_row.sample_id == "P52270.1"
    assert len(profile.columns) == 1423
    assert len(profile.reference_sequence) == 244
    assert sum(c.gap_count == 8 for c in profile.columns) == 1174
    assert sum(c.unresolved_count for c in profile.columns) == 0
    assert profile.reference_columns[:3] == (86, 87, 88)
    assert profile.reference_columns[-1] == 1334
    assert [
        c.index for c in profile.columns if c.reference_position is None and c.observed
    ] == [85, 173, 192, 319, 1333]
    assert profile.columns[85].observed == 7
    assert profile.reference_frequencies[85] is None
    sparse, common = profile.columns[86], profile.columns[88]
    assert (sparse.counts, sparse.gap_count, sparse.coverage) == ({"P": 1}, 7, 1 / 8)
    assert sparse.most_frequent_fraction == 1
    assert common.counts == {"A": 1, "V": 7}
    assert common.most_frequent_fraction == 7 / 8
    assert profile.reference_frequencies[88] == 1 / 8


def test_both_complete_maps_agree_with_deposited_labels(system, profile):
    import molsysmt as msm

    source = verified_source(
        "TcTIM",
        "1tcd.pdb",
        "6a67597ad4d07d36fad72c7059a80b2297dc1218291b06261cae1f072e3c204d",
    )
    lines = {line.rstrip() for line in Path(source).read_text().splitlines()}
    assert "REMARK 465     SER A     3" in lines
    original = msm.copy(system)
    result = project_family_environment(system, profile, selection=[254, 5, 248, 5])
    assert len(result.placements) == 2
    for placement, chain in zip(result.placements, ("A", "B"), strict=True):
        assert (
            f"DBREF  1TCD {chain}    3   251  UNP    P52270   TPIS_TRYCR       3    251"
            in lines
        )
        assert placement.issue is None
        pairs = placement.positions
        assert pairs.query_indices == tuple(range(244))
        assert pairs.pair_status == ("identical",) * 244
        chains, labels = msm.get(
            system,
            element="group",
            selection=list(pairs.reference_indices),
            chain_id=True,
            group_id=True,
        )
        assert list(chains) == [chain] * 244
        assert list(labels) == [str(i) for i in range(7, 251)]
    b, a, outside, again = result.for_structure(0)
    assert a is again
    assert (a.group_index, b.group_index, outside.group_index) == (5, 254, 248)
    assert a.column is b.column is profile.columns[88]
    assert a.environment is not b.environment
    assert outside.group_id == "3" and outside.status == "unpaired_group"
    assert outside.column is outside.reference_frequency is None
    assert msm.compare(system, original)
    assert msm.compare(system, original, coordinates=True, box=True)


@pytest.mark.parametrize(
    "group, end, region, area",
    [(5, 247, (4, 5, 6, 7, 8), 0.00503178), (254, 496, (253, 254, 255, 256, 257), 0.0)],
)
def test_selecting_one_copy_preserves_the_panel(
    system, profile, group, end, region, area
):
    from molsysmt import pyunitwizard as puw

    standalone = get_conservation_profile(
        panel_rows(), reference=REFERENCE, count_by="sample"
    )
    result = project_family_environment(system, profile, selection=[group, end])
    assert len(result.placements) == 1
    assert result.family.columns == standalone.columns
    assert result.for_group(group).column == standalone.columns[88]
    residue = result.series.for_structure(0).for_group(group)
    assert residue.region.groups == region
    assert puw.get_value(residue.sasa, to_unit="nm**2") == pytest.approx(area, abs=1e-6)
    last = result.for_group(end)
    assert last.group_id == "251" and last.status == "unpaired_group"
    assert last.column is None


def test_sampling_changes_weights_only(profile):
    comparison = review_family_sampling(
        profile, strata=example_strata(profile.rows), min_observed=2, min_coverage=0.75
    )
    assert comparison.before is comparison.after is profile
    assert comparison.sampling.n_strata == 7
    assert Counter(p.status for p in comparison.positions) == {
        "incomparable": 5,
        "unchanged": 77,
        "changed": 162,
    }
    sparse = comparison.for_position(0)
    assert (
        sparse.before.issues
        == sparse.after.issues
        == (
            "insufficient_observations",
            "insufficient_coverage",
        )
    )
    assert sparse.delta_reference_frequency is None
    common = comparison.for_position(2)
    assert common.before.reference_frequency == Fraction(1, 8)
    assert common.after.reference_frequency == Fraction(1, 7)
    assert comparison.changed_occurrences(2) == ()


def test_viewer_preserves_zero_and_excludes_unpaired_groups(system, profile):
    msv = pytest.importorskip("molsysviewer")
    import molsysmt as msm

    atom_groups = msm.get(
        system, element="group", selection=[3, 5, 252, 254], atom_index=True
    )
    expected = {
        str(atom): color
        for atoms, color in zip(
            atom_groups, (0x15385C, 0xDAE7F3, 0x15385C, 0xDAE7F3), strict=True
        )
        for atom in atoms
    }
    assert len(expected) == 24
    reverse = get_conservation_profile(
        reversed(profile.rows), reference=REFERENCE, count_by="sample"
    )
    assert reverse.columns == profile.columns
    selection = [254, 5, 252, 3, 248, 5]
    for panel, order in ((profile, selection), (reverse, selection[::-1])):
        result = project_family_environment(system, panel, selection=order)
        view = gap_view(system, result)
        state = json.loads(json.dumps(view.export_state()))
        (region,) = state["regions"]
        assert region["color_layer"] == expected
        restored = msv.new_view(system)
        restored.import_state(state)
        assert restored.export_state()["regions"][0]["color_layer"] == expected
