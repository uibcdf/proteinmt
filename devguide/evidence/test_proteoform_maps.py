"""Check proteoform sequence axes through the MolSysMT alignment provider."""

from dataclasses import replace

import pytest

import proteinmt as pmt

v = pmt.variant


@pytest.fixture(scope="module", autouse=True)
def provider():
    pytest.importorskip("molsysmt")
    pytest.importorskip("Bio")


def compare(a, b, **options):
    ref = v.ProteinForm("r", a, "panel", "intact", "one")
    return v.compare_proteoforms(
        ref, replace(ref, form_id="alt", sequence=b), **options
    )


@pytest.mark.parametrize(
    "a,b,i,j",
    [
        ("ACDE", "ACE", 2, 3),
        ("ACDE", "CDE", 0, 1),
        ("ACDE", "AC", 2, 4),
    ],
)
def test_terminal_and_internal_gaps_use_both_complete_sequences(a, b, i, j):
    deleted, inserted = compare(a, b), compare(b, a)
    assert deleted.issues == inserted.issues == ()
    assert deleted.reference_to_alternate == inserted.alternate_to_reference
    assert deleted.alternate_to_reference == inserted.reference_to_alternate
    assert deleted.changes == (
        v.SequenceChange("deletion", (i, j), (i, i), a[i:j], ""),
    )
    assert inserted.changes == (
        v.SequenceChange("insertion", (i, i), (i, j), "", a[i:j]),
    )
    assert inserted.reference_to_alternate.reference_indices == tuple(
        k for k in range(len(a)) if not i <= k < j
    )


def test_partial_repeat_keeps_the_independently_located_difference():
    result = compare("ACCDE", "ACDF")
    assert result.issues == ("ambiguous_correspondence",)
    assert result.reference_to_alternate.pair_status[1:3] == ("ambiguous",) * 2
    assert result.alternate_to_reference.pair_status[1] == "ambiguous"
    assert result.changes == (
        v.SequenceChange("substitution", (4, 5), (3, 4), "E", "F"),
    )
    assert compare("AAA", "AA").changes == ()


def test_unsupported_letters_and_cell_limit_cannot_be_read_as_agreement():
    unresolved = compare("ACXE", "ACTF")
    assert unresolved.issues == ("unresolved_sequence",)
    assert unresolved.changes == (
        v.SequenceChange("substitution", (3, 4), (3, 4), "E", "F"),
    )
    small = compare("ACDE", "ACE", max_alignment_cells=19)
    assert small.max_alignment_cells == 19
    assert small.issues == ("alignment_cell_budget",)
    assert (
        small.reference_to_alternate.status
        == small.alternate_to_reference.status
        == "unevaluated"
    )
    assert small.changes == ()
    assert compare("ACDE", "ACE", max_alignment_cells=20).issues == ()


def test_matching_letters_and_changed_chemistry_do_not_invent_a_modified_site():
    ref = v.ProteinForm("r", "ACDE", "panel", "intact", "one")
    result = v.compare_proteoforms(ref, replace(ref, form_id="b", chemical_state="two"))
    assert result.forms.differences == ("chemical_state",)
    assert result.changes == result.issues == ()
    assert result.reference_to_alternate.exact_positions == (0, 1, 2, 3)
