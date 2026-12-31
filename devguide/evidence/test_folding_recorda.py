"""Exercise the optional recording boundary on the pinned myoglobin case."""

import subprocess
import sys

import pytest

from devguide.evidence.apomyoglobin import (
    APO_FORM,
    OXY_FORM,
    load_1mbo,
    pulse_observations,
)
from proteinmt.biophysics import FoldingReview, assess_folding_evidence
from proteinmt.biophysics import _folding_review as folding


@pytest.mark.parametrize("flag", [0, 1, "yes", None])
def test_reject_invalid_record_request_before_molecular_work(flag):
    with pytest.raises(TypeError, match="return_recorda"):
        assess_folding_evidence(None, None, return_recorda=flag)


def test_missing_provider_keeps_the_ordinary_validation():
    # Isolate the negative dependency lookup from the positive provider checks.
    script = """
import sys
sys.modules["recorda"] = None
from devguide.evidence.apomyoglobin import APO_FORM, assess_folding_evidence
try:
    assess_folding_evidence(None, APO_FORM, family_start=0)
except ValueError as error:
    assert "family" in str(error)
else:
    raise AssertionError("expected native validation")
try:
    assess_folding_evidence(None, APO_FORM, family_start=0, return_recorda=True)
except ImportError as error:
    assert "recorda" in str(error) and "uibcdf" in str(error)
else:
    raise AssertionError("expected missing provider")
"""
    subprocess.run([sys.executable, "-B", "-c", script], check=True, timeout=15)


@pytest.fixture(scope="module")
def case():
    pytest.importorskip("recorda")
    pytest.importorskip("molsysmt")
    pytest.importorskip("mdtraj")
    pytest.importorskip("Bio")
    return dict(
        molecular_system=load_1mbo(),
        reference=APO_FORM,
        structure_form=OXY_FORM,
        protection=pulse_observations(),
        selection=[9, 65, 142],
    )


def test_session_and_private_record(case, tmp_path, monkeypatch):
    import recorda

    monkeypatch.setenv("RECORDA_JOURNAL_DIR", str(tmp_path))
    original = folding.project_family_environment
    calls = []

    def once(*args, **kwargs):
        calls.append(1)
        return original(*args, **kwargs)

    monkeypatch.setattr(folding, "project_family_environment", once)
    native = assess_folding_evidence(**case)
    assert not list(tmp_path.iterdir())
    path = tmp_path / "session.jsonl"
    with recorda.session("review", path=path):
        with recorda.call("before"):
            pass
        with recorda.call("outer", return_recorda=True) as outer:
            plain = assess_folding_evidence(**case, return_recorda=False)
            review, view = assess_folding_evidence(**case, return_recorda=True)
        with recorda.call("after"):
            pass
    other, private = assess_folding_evidence(**case, return_recorda=True)
    assert len(calls) == 4
    for result in (plain, review, other):
        assert isinstance(result, FoldingReview)
        assert result.reference is native.reference
        assert result.protection == native.protection
        assert result.environment.placements == native.environment.placements
        assert result.exchange_for_group(9) == native.exchange_for_group(9)
    assert private.journal_path != path
    assert (
        recorda.inspect_operation(private.journal_path, private.operation_id) == private
    )
    assert recorda.inspect_operation(path, view.operation_id) == view
    assert view.session_id == outer.record.session_id
    parent = view.operations[0]
    assert parent in outer.record.operations
    assert parent["parent_id"] == outer.record.operation_id
    assert parent["inputs"]["reference"] == APO_FORM.form_id
    assert parent["outputs"]["placement"]["exchange_placements"] == {"missing_atom": 3}
    assert parent["outputs"]["evidence"]["form_differences"] == ["chemical_state"]
    assert [parent["inputs"][f"protection_source_{i}"] for i in range(3)] == [
        p.source for p in native.protection
    ]
    assert APO_FORM.sequence not in view.to_json()
    children = {op["name"]: op for op in view.operations[1:]}
    assert not {"before", "after", "outer"}.intersection(children)
    mapping = children["molsysmt.topology.get_invariant_sequence_pairs"]
    assert mapping["parent_id"] == view.operation_id
    assert mapping in outer.record.operations


def test_policy_and_large_selection(case, tmp_path):
    import recorda

    for name, policy in (
        ("hidden", recorda.CapturePolicy(inputs=False, outputs=False)),
        ("counts", recorda.CapturePolicy(inputs=False)),
        ("excluded", recorda.CapturePolicy(profiles=("unrelated",))),
        ("full", recorda.CapturePolicy()),
    ):
        path = tmp_path / f"{name}.jsonl"
        with recorda.session(name, path=path, capture_policy=policy):
            result, view = assess_folding_evidence(
                **(case | {"selection": None}), return_recorda=True
            )
        assert len(result.environment.rows) == 153
        if name == "excluded":
            assert view.status == "excluded_by_policy"
            assert view.operation_id is None and not view.operations
        elif name == "hidden":
            assert view.operation_id
            assert all(not op["inputs"] and not op["outputs"] for op in view.operations)
        elif name == "counts":
            assert view.operations[0]["outputs"]["evidence"]["protection"] == 3
            assert all(row.source not in view.to_json() for row in result.protection)
        else:
            placement = view.operations[0]["outputs"]["placement"]
            assert placement["groups"] == 153 and placement["group_indices"] is None


def test_failure_keeps_the_original_exception(case, monkeypatch, tmp_path):
    import recorda

    error = ValueError("unavailable correspondence")

    def fail(*args, **kwargs):
        raise error

    monkeypatch.setattr(folding, "project_family_environment", fail)
    path = tmp_path / "failed.jsonl"
    with recorda.session("failure", path=path):
        with pytest.raises(ValueError) as caught:
            assess_folding_evidence(**case, return_recorda=True)
    assert caught.value is error
    (op,) = recorda.inspect(path).operations
    assert recorda.inspect_operation(path, op["id"]).status == "failed"
    assert not op["outputs"]
