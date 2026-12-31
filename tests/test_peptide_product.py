"""Validate product requests before optionally consulting MolSysMT."""

from dataclasses import replace

import pytest

import proteinmt as pmt

d, v = pmt.design, pmt.variant
REF = d.PeptideReference("f" * 64, "sample", "run", "input-0", "signal", 0)
ITEM = d.PeptidePlacement("requested", "first", (0, 1))
PRODUCT = v.ProteinForm("product", "ACAC", None, None, None)
READOUT = v.Readout("plate", "observed", "A", "index")
OWNER = {
    "assessment_sha256": REF.assessment_sha256,
    "snapshot_id": "sample",
    "runs": {"run": {"outputs": [{"key": "signal"}]}},
    "candidates": [
        {
            "token": "input-0",
            "runs": {
                "run": {
                    "outputs": [{"output_key": "signal", "row_index": 0, "value": 1}],
                    "field_status": {},
                    "view": None,
                }
            },
        }
    ],
}


def review(**kwargs):
    fields = dict(
        product=PRODUCT,
        placements=[ITEM],
        assessment=OWNER,
        peptide=REF,
        readout=READOUT,
    )
    return d.review_peptide_product(**(fields | kwargs))


def test_unplaced_peptide_does_not_supply_or_prevent_a_product_reading(monkeypatch):
    from proteinmt import _providers

    monkeypatch.setattr(
        _providers, "molecular_tools", lambda: pytest.fail("no sequence")
    )
    missing = review()
    assert missing.placement_issue == "missing_evaluated_sequence"
    assert missing.for_occurrence("requested") is None
    assert missing.whole.value is None
    reported = v.Reading("reported", "product", READOUT, 0, None)
    assert review(reading=reported).whole.value == 0
    wrong = review(reading=replace(reported, form_id=REF.token))
    assert wrong.whole.issues == ("different_form",) and wrong.whole.value is None
    assert wrong.peptide.resolve(OWNER)["output"]["value"] == 1


@pytest.mark.parametrize("selection", [(), (-1,), (True,), (0, 0), (1, 0), (0.0,)])
def test_zero_based_selection(selection):
    with pytest.raises(ValueError):
        replace(ITEM, selection=selection)


def test_reference_and_occurrence_failure_modes():
    for items in ([], [ITEM, ITEM], [replace(ITEM, selection=(4,))]):
        with pytest.raises(ValueError):
            review(placements=items)
    for items in ({ITEM}, [object()], "all"):
        with pytest.raises(TypeError):
            review(placements=items)
    with pytest.raises(ValueError, match="digest"):
        review(peptide=replace(REF, assessment_sha256="a" * 64))
    with pytest.raises(ValueError, match="incomplete PeptideMT"):
        review(assessment={})
    with pytest.raises(TypeError, match="PeptideMT"):
        review(assessment=b"raw bytes")
    with pytest.raises(TypeError, match="PeptideReference"):
        review(peptide=object())
    with pytest.raises(ValueError, match="token"):
        review(assessment={**OWNER, "candidates": OWNER["candidates"] * 2})
    with pytest.raises(TypeError, match="return_recorda"):
        review(return_recorda=0)
