"""Input and report invariants that do not need a molecular provider."""

from dataclasses import replace

import pytest

import proteinmt as pmt

v = pmt.variant
REF = v.ProteinForm("r", "ACDE", "panel", "intact", "one")
ALT = replace(REF, form_id="a", sequence="ACE")


def test_validate_forms_and_budget_before_loading_a_molecular_tool(monkeypatch):
    from proteinmt import _providers

    def unexpected():
        pytest.fail("unexpected MolSysMT request")

    monkeypatch.setattr(_providers, "molecular_tools", unexpected)
    with pytest.raises(TypeError, match="ProteinForm"):
        v.compare_proteoforms(REF, "ACE")
    with pytest.raises(ValueError, match="distinct"):
        v.compare_proteoforms(REF, REF)
    for letters in ("acde", "A-DE", "A CE"):
        with pytest.raises(ValueError, match="ungapped"):
            v.compare_proteoforms(
                replace(REF, sequence=None), replace(ALT, sequence=letters)
            )
    for budget in (True, 1.1, "2"):
        with pytest.raises(TypeError, match="integer"):
            v.compare_proteoforms(REF, ALT, max_alignment_cells=budget)
    with pytest.raises(ValueError, match="positive"):
        v.compare_proteoforms(REF, ALT, max_alignment_cells=0)
    unknown = replace(ALT, sequence=None, processing="different", chemical_state=None)
    result = v.compare_proteoforms(REF, unknown)
    assert result.forms == v.compare_forms(REF, unknown)
    assert result.forms.differences == ("processing",)
    assert result.forms.unresolved == ("sequence", "chemical_state")
    assert result.issues == ("unknown_sequence",)
    assert result.reference_to_alternate is result.alternate_to_reference is None
    assert result.changes == ()


def test_corrupted_position_axes_letters_and_inverse_pairs_are_rejected():
    a, b = (0, 1, 2, 3), (0, 1, 2)
    header = ("molsysmt.invariant_sequence_pairs@1", "control", "evaluated", "done")
    make = pmt.characterization.PositionEvidence
    forward = make(
        *header, a, b, (0, 1, None, 2), ("identical", "identical", "gap", "identical")
    )
    reverse = make(*header, b, a, (0, 1, 3), ("identical",) * 3)
    valid = v.ProteoformComparison(v.compare_forms(REF, ALT), forward, reverse, 20)
    assert valid.changes == (v.SequenceChange("deletion", (2, 3), (2, 2), "D", ""),)
    with pytest.raises(ValueError, match="axis"):
        replace(valid, reference_to_alternate=replace(forward, query_indices=a[::-1]))
    with pytest.raises(ValueError, match="correspondence"):
        replace(
            valid,
            alternate_to_reference=replace(reverse, pair_status=("substitution",) * 3),
        )
    with pytest.raises(ValueError, match="reciprocal"):
        replace(
            valid,
            alternate_to_reference=replace(
                reverse,
                reference_indices=(0, 1, None),
                pair_status=("identical", "identical", "ambiguous"),
            ),
        )
    with pytest.raises(ValueError, match="two complete"):
        replace(valid, reference_to_alternate=None)
    with pytest.raises(ValueError, match="evaluation status"):
        replace(valid, alternate_to_reference=replace(reverse, method="other"))


def test_unexpected_free_end_policy_cannot_turn_a_terminal_difference_into_a_gap(
    monkeypatch,
):
    from types import SimpleNamespace

    from proteinmt import _providers

    def unexpected_policy(*args, **options):
        assert options["end_gap_policy"] == "penalized"
        return {
            "status": "evaluated",
            "scoring": {
                "mode": "global",
                "scoring_profile": "default",
                "end_gap_policy": "free",
            },
        }

    topology = SimpleNamespace(get_invariant_sequence_pairs=unexpected_policy)
    monkeypatch.setattr(
        _providers, "molecular_tools", lambda: SimpleNamespace(topology=topology)
    )
    with pytest.raises(ValueError, match="alignment policy"):
        v.compare_proteoforms(REF, ALT)
