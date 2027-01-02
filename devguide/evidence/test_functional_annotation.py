"""Scope controls using illustrative claims, the 5IP4 inputs and a repeated sequence."""

from dataclasses import replace

import pytest

import proteinmt as pmt
from devguide.evidence.dcx_domains import dcx_intervals, load_5ip4

fn = pmt.function


@pytest.fixture(scope="module", autouse=True)
def providers():
    pytest.importorskip("molsysmt")
    pytest.importorskip("Bio")


@pytest.fixture(scope="module")
def copies():
    pytest.importorskip("mdtraj")
    system, construct, (d, e) = load_5ip4()
    # Both selected groups precede the illustrative intervals.
    projection = pmt.family.project_family_environment(
        system,
        None,
        reference_sequence=construct.sequence,
        selection=[e[0], d[0], e[0]],
    )
    return construct, projection


def _review(source, subject, interval=None, **limits):
    question = fn.FunctionalHypothesis(
        source, "exercise:role", "exercise.1", "context.1", interval
    )
    record = fn.FunctionalEvidence(
        "example.1", question, "illustration", "input.1", "supports"
    )
    return fn.assess_functional_annotation(subject, question, [record], **limits)


@pytest.mark.parametrize(
    "interval, length, positions, groups_d, groups_e",
    [
        (None, 365, range(91), range(219, 299), range(299, 383)),
        ((250, 262), 12, range(81, 91), range(296, 299), range(376, 383)),
        ((250, 257), 7, range(81, 88), range(296, 299), range(376, 383)),
        ((0, 4), 4, (), (), ()),
    ],
)
def test_representation_and_scope_on_two_copies(
    copies, interval, length, positions, groups_d, groups_e
):
    subject, projection = copies
    source, _, _ = dcx_intervals()
    report = _review(source, subject, interval)
    assert report.source_status == "supported" and report.subject_status is None
    assert report.form_comparison.differences == ("sequence",)
    assert report.mapping.status == "agreed"
    assert report.interval_coverage == len(positions) / length
    assert report.covered_positions == tuple(positions)
    assert len(report.rows) == 1
    for chain_index, groups, stop in ((2, groups_d, 84), (3, groups_e, 88)):
        copy = report.for_chain(projection, chain_index)
        assert copy.assessment is report
        assert copy.interval_length == length and copy.subject_count == len(positions)
        assert copy.represented_groups == tuple(groups)
        assert copy.represented_count == len(groups)
        assert copy.gap_positions == tuple(i for i in positions if i < 4 or i >= stop)


def test_invalid_reference_and_unavailable_maps(copies):
    subject, projection = copies
    source, _, _ = dcx_intervals()
    report = _review(source, subject, (250, 262), max_alignment_cells=1)
    assert report.mapping.status == "unevaluated"
    assert report.mapping.stop_reason == "alignment_cell_budget"
    assert report.source_status == "supported" and report.interval_coverage is None
    copy = report.for_chain(projection, 2)
    assert copy.subject_count is copy.represented_count is None
    original = _review(source, source)
    with pytest.raises(ValueError, match="sequence"):
        original.for_chain(projection, 2)
    other = pmt.family.get_conservation_profile(
        [pmt.family.AlignedRow("other", subject.sequence)], reference="other"
    )
    with pytest.raises(ValueError, match="occurrence"):
        report.for_chain(replace(projection, family=other), 2)
    declared = _review(subject, subject, (81, 91))
    assert declared.mapping is None
    assert declared.for_chain(projection, 2).represented_count == 3
    missing = replace(
        projection,
        placements=tuple(
            replace(p, positions=None, issue="unknown_continuity")
            for p in projection.placements
        ),
    )
    copy = declared.for_chain(missing, 2)
    assert copy.subject_count == 10 and copy.represented_count is None
    assert copy.assessment.subject_status == "supported"
    protein = pmt.biophysics.characterize_protein(projection, form=subject)
    distinct = replace(declared.rows[0].evidence, evidence_id="example.2")
    declared = fn.assess_functional_annotation(subject, declared.hypothesis, [distinct])
    context = fn.review_functional_context(protein, [report, declared])
    unknown = context.for_claim(report.hypothesis)
    assert (
        unknown.positions is unknown.domain_overlap is unknown.for_structure(0) is None
    )
    assert unknown.for_chain(2).represented_count is None
    assert context.for_claim(declared.hypothesis).for_structure(0).rows == ()
    assert context.for_position(82).claims == (declared,)


def test_context_record_keeps_source_balance_and_unavailable_coverage(copies, tmp_path):
    rec = pytest.importorskip("recorda")
    if not hasattr(rec, "call"):
        pytest.skip("requires recorda.call")
    subject, projection = copies
    source, _, _ = dcx_intervals()
    protein = pmt.biophysics.characterize_protein(projection, form=subject)
    claim = fn.FunctionalHypothesis(source, "example", "v1", "A", (250, 262))
    record = fn.FunctionalEvidence("source.1", claim, "exercise", "input", "supports")
    path = tmp_path / "context.jsonl"
    with rec.session("context", path=path):
        assessment, view = fn.assess_functional_annotation(
            subject, claim, [record], max_alignment_cells=1, return_recorda=True
        )
        context, journal = fn.review_functional_context(
            protein, [assessment], return_recorda=True
        )
    for operation in (view, journal):
        assert rec.inspect_operation(path, operation.operation_id) == operation
        assert source.sequence not in operation.to_json()
    data = view.operations[0]["outputs"]["annotation"]
    assert data["mapping"] == "unevaluated" and data["covered"] is None
    assert data["source_status"] == "supported" and data["subject_status"] is None
    details = journal.operations[0]["outputs"]["context"]
    assert details["unresolved_maps"] == 1 and details["originals"] == len(
        context.evidence_ids
    )
    assert details["copies"] == 2 and details["covered"] == 0
    failed = tmp_path / "failed.jsonl"
    with rec.session("invalid", path=failed):
        with pytest.raises(ValueError, match="duplicate"):
            fn.review_functional_context(protein, [assessment, assessment])
    (op,) = rec.inspect(failed).operations
    assert rec.inspect_operation(failed, op["id"]).status == "failed"


def test_identical_sequence_cannot_substitute_for_declared_form_identity():
    source = pmt.variant.ProteinForm("a", "ACDE", "ref", "precursor", None)
    other = replace(source, form_id="b", processing="unspecified")
    report = _review(source, other)
    assert report.interval_coverage == 1 and report.subject_status is None
    assert report.form_comparison.differences == ("processing",)
    assert report.form_comparison.unresolved == ("chemical_state",)


def test_alignment_conflict_is_independent_of_evidence_direction():
    source = pmt.variant.ProteinForm("short", "ACDE", None, None, None)
    subject = replace(source, form_id="repeat", sequence="ACDEGGACDE")
    report = _review(source, subject)
    assert report.source_status == "supported" and report.subject_status is None
    assert report.mapping.status == "conflicting"
    assert {w.subject_positions for w in report.mapping.witnesses} == {
        (0, 1, 2, 3),
        (6, 7, 8, 9),
    }
    assert report.covered_positions is report.interval_coverage is None
    limited = _review(source, subject, max_alignments=1)
    assert limited.mapping.status == "unevaluated"
    assert len(limited.mapping.witnesses) == 1
    assert limited.interval_coverage is None
