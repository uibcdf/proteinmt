"""Persistence checks for the closed set of local study results."""

import hashlib
import json
import subprocess
import sys
from dataclasses import replace
from pathlib import Path

import pytest

from devguide.evidence import snapshot
from devguide.evidence.evidence_index import ResultId, StudyResult, index_evidence
from devguide.evidence.form_example import ALTERNATE, BASELINE, REFERENCE, SIGNAL
from devguide.evidence.index_example import example_index
from devguide.evidence.reagent_example import (
    COPIES,
    PEPTIDE,
    REAGENT,
    SNAPSHOT,
    WHOLE,
    reopen_peptide,
    review_form_positions,
    review_reagent,
)
from devguide.evidence.revision_review import example_revision, review_map_revision
from devguide.evidence.snapshot import load_evidence, save_evidence
from devguide.evidence.study import sample
from proteinmt.family import AlignedRow, get_conservation_profile
from proteinmt.variant import compare_forms, review_observation


@pytest.fixture(scope="module")
def mixed():
    revision, payload = example_revision()
    records = {p["occurrence"]: p for p in sample()["predictions"]}
    profile = get_conservation_profile(
        [AlignedRow("r1", "AC-", "s"), AlignedRow("r2", "A--", "s")],
        reference="r1",
        count_by="sample",
    )
    reagent = review_reagent(
        REAGENT,
        COPIES,
        saved=SNAPSHOT.read_bytes(),
        peptide=PEPTIDE,
        readout=SIGNAL,
        reading=replace(WHOLE, value=0),
    )
    results = {
        "family": profile,
        "forms": compare_forms(REFERENCE, ALTERNATE),
        "reading": review_observation(REFERENCE, SIGNAL, BASELINE),
        "positions": review_form_positions(REFERENCE, ALTERNATE),
        "reagent": reagent,
        "map": review_map_revision(records, revision=revision, map_bytes=payload),
    }
    entries = [StudyResult(ResultId("study", key), v) for key, v in results.items()]
    return index_evidence([*entries, *reversed(example_index().results.values())])


def test_restores_native_results_links_and_order(mixed, tmp_path):
    path = tmp_path / "results.json"
    digest = save_evidence(mixed, path)
    assert hashlib.sha256(path.read_bytes()).hexdigest() == digest
    restored = load_evidence(path, expected_sha256=digest)
    assert restored == mixed
    assert tuple(restored.results) == tuple(mixed.results)
    assert tuple(restored.sources) == tuple(mixed.sources)
    assert [u.occurrence for u in restored.uses_of(PEPTIDE)] == ["copy-1", "copy-2"]
    isolated = reopen_peptide(SNAPSHOT.read_bytes(), restored.sources[PEPTIDE])
    assert isolated["output"]["value"] == 0
    family = restored.results[ResultId("study", "family")].result
    assert family.columns is None and family.issues[0].reason == "conflicting_rows"
    assert family.reference_frequencies is None
    assert family.occurrence_reference_frequencies == (1, 1, None)
    assert (
        restored.results[ResultId("study", "forms")].result.sequence_only_issues == ()
    )
    # The new views are computed from the fields already present in version 1.
    assert b"reference_frequencies" not in path.read_bytes()
    assert b"sequence_only_issues" not in path.read_bytes()
    with pytest.raises(TypeError):
        family.occurrence_columns[0].counts["A"] = 9
    second = tmp_path / "again.json"
    assert save_evidence(restored, second) == digest
    assert second.read_bytes() == path.read_bytes()


def test_relocated_read_needs_only_snapshot_and_standard_library(mixed, tmp_path):
    directory = tmp_path / "original"
    directory.mkdir()
    digest = save_evidence(mixed, directory / "results.json")
    moved = directory.rename(tmp_path / "moved")
    script = """
import sys
sys.path.insert(0, sys.argv[1])
from devguide.evidence.offline_guard import BlockModels, deny_network
sys.meta_path.insert(0, BlockModels())
sys.addaudithook(deny_network)
from devguide.evidence.evidence_index import ResultId
from devguide.evidence.impact_review import review_source_change
from devguide.evidence.snapshot import load_evidence

def limit_files(event, args):
    if event == 'open' and args[0] != 'results.json':
        raise AssertionError(args[0])

sys.addaudithook(limit_files)
index = load_evidence('results.json', expected_sha256=sys.argv[2])
assert len(index.results) == 8
assert index.results[ResultId("study", "reagent")].result.whole.value == 0
assert index.results[ResultId("study", "map")].result.needs_review == ("example-1", "C1")
assert index.results[ResultId("before", "P-X")].result.difference is None
assert index.results[ResultId("after", "P-X")].result.agreement is False
for key in index.sources:
    report = review_source_change(index, key, reason="Check the saved inputs")
    assert {f.result_id for f in report.findings} == set(index.results)
    assert {u for f in report.needs_review for u in f.triggers} == set(index.uses_of(key))
assert not {"molsysmt", "peptidemt", "praxis", "recorda"}.intersection(sys.modules)
"""
    root = str(Path(__file__).resolve().parents[2])
    subprocess.run(
        [sys.executable, "-B", "-E", "-S", "-c", script, root, digest],
        check=True,
        cwd=moved,
        timeout=10,
    )


def test_example_reopens_both_reviews_without_providers():
    output = subprocess.check_output(
        [sys.executable, "-B", "-E", "-S", "-m", "devguide.evidence.snapshot_example"],
        cwd=Path(__file__).resolve().parents[2],
        text=True,
        timeout=10,
    )
    assert output.splitlines() == [
        "Verified snapshot SHA-256 b6d0d549b80bde6324d699aa258f712985542658abea11ce60c5ecafb3eb3aa1",
        "before observed difference unknown",
        "after observed difference +2",
        "Reviews using record-X ['after']",
    ]


def test_missing_evidence_survives_without_looking_up_originals(tmp_path):
    missing = replace(PEPTIDE, token="input-1", row_index=None)
    result = review_reagent(
        replace(REAGENT, sequence=None),
        COPIES,
        saved=SNAPSHOT.read_bytes(),
        peptide=missing,
        readout=SIGNAL,
    )
    entries = [
        StudyResult(ResultId("a", "peptide"), result),
        StudyResult(ResultId("b", "missing"), review_map_revision({})),
        StudyResult(
            ResultId("c", "forms"),
            review_form_positions(REFERENCE, replace(ALTERNATE, sequence=None)),
        ),
    ]
    index = index_evidence(entries)
    path = tmp_path / "missing.json"
    digest = save_evidence(index, path)
    restored = load_evidence(path, expected_sha256=digest)
    assert restored == index
    assert missing in restored.sources and PEPTIDE not in restored.sources
    assert not restored.sources_for(entries[1].identity)


def _reject_bytes(path, raw, reason):
    # Exercise the parser even when a producer supplies a matching digest.
    path.write_bytes(raw)
    with pytest.raises(ValueError, match=reason):
        load_evidence(path, expected_sha256=hashlib.sha256(raw).hexdigest())


@pytest.mark.parametrize(
    "key,fields,bad,reason",
    [
        ("family", ("occurrence_columns", 0, "counts", "A"), 3, "inconsistent study"),
        ("family", ("count_by",), "row", "invalid value"),
        ("forms", ("differences",), [], "inconsistent study"),
        ("reading", ("reading", "value"), True, "invalid value"),
        ("reading", ("reading", "available_on"), "20260101", "invalid value"),
        ("positions", ("positions", "reference_indices", 0), 9, "outside"),
        ("positions", ("positions", "reference_indices", 1), 0, "uncertain pair"),
        ("positions", ("positions", "query_indices"), [0], "lengths"),
        ("positions", ("positions", "query_indices"), [0, 0, 1, 2], "axis"),
        ("positions", ("positions", "status"), "unsupported", "position status"),
        ("positions", ("positions", "schema"), "unknown", "invalid value"),
        ("reagent", ("peptide", "assessment_sha256"), "bad", "digest"),
        ("reagent", ("peptide", "row_index"), False, "invalid value"),
        ("reagent", ("placements", 1, 0, "occurrence"), "copy-1", "distinct"),
        ("reagent", ("placements", 0, 1), None, "placement evidence"),
        ("map", ("study_sha256",), "f" * 64, "changed study"),
        ("map", ("target",), "example-1", "review target"),
        ("map", ("findings", 0, "status"), "unchanged", "map finding"),
        ("map", ("findings", 0, "prediction", "occurrence"), "other", "does not match"),
        ("map", ("findings", 1, "prediction", "reported_score"), "0", "pinned study"),
        ("map", ("revision", "parent_sha256"), "0" * 64, "different parent"),
    ],
)
def test_rejects_inconsistent_result_even_with_matching_digest(
    mixed, tmp_path, key, fields, bad, reason
):
    path = tmp_path / "modified.json"
    save_evidence(mixed, path)
    entries = json.loads(path.read_bytes())
    data = {e["identity"]["occurrence_id"]: e["result"] for e in entries["results"]}
    node = data[key]
    for field in fields[:-1]:
        node = node[field]
    node[fields[-1]] = bad
    _reject_bytes(path, json.dumps(entries).encode(), reason)


@pytest.mark.parametrize(
    "change,reason",
    [
        (lambda doc: doc.update(schema="proteinmt.evidence-study@2"), "schema"),
        (lambda doc: doc.update(sources=[]), "unexpected"),
        (lambda doc: doc["results"][0].update(kind="os.system"), "unknown result kind"),
        (lambda doc: doc["results"][0].pop("source_scope"), "missing"),
        (lambda doc: doc["results"][0]["result"].update(path="../x"), "unexpected"),
        (
            lambda doc: doc["results"][1]["result"].update(difference=0),
            "inconsistent study",
        ),
        (lambda doc: doc["results"].pop(0), "missing result"),
        (lambda doc: doc["results"].append(doc["results"][1]), "duplicate result"),
        (
            lambda doc: doc["results"][0].update(revises=doc["results"][1]["identity"]),
            "cyclic",
        ),
        (
            lambda doc: doc["results"][0]["result"]["reference"]["reading"].update(
                available_on=None
            ),
            "conflicting evidence",
        ),
    ],
)
def test_rejects_changed_structure_and_links(tmp_path, change, reason):
    path = tmp_path / "reviews.json"
    save_evidence(example_index(), path)
    doc = json.loads(path.read_bytes())
    change(doc)
    _reject_bytes(path, json.dumps(doc).encode(), reason)


def test_rejects_ambiguous_json_and_nonfinite_numbers(tmp_path):
    path = tmp_path / "reviews.json"
    save_evidence(example_index(), path)
    raw = path.read_bytes()
    key = b'"value": 10'
    assert key in raw
    _reject_bytes(path, raw.replace(key, b'"value": 0, "value": 10'), "duplicate JSON")
    _reject_bytes(path, raw.replace(key, b'"value": NaN'), "nonfinite")
    _reject_bytes(path, raw.replace(key, b'"value": 1e999'), "invalid value")
    # The interpreter's recursion limit can stop parsing before schema validation.
    _reject_bytes(path, b"[" * 5000 + b"]" * 5000, "nesting|object fields")


def test_integrity_and_file_boundaries(tmp_path, monkeypatch):
    path = tmp_path / "snapshot.json"
    digest = save_evidence(example_index(), path)
    raw = path.read_bytes()
    with pytest.raises(FileExistsError):
        save_evidence(index_evidence([]), path)
    assert list(tmp_path.iterdir()) == [path] and path.read_bytes() == raw
    alias = tmp_path / "alias"
    alias.symlink_to(path)
    for other in (alias, tmp_path, tmp_path / "missing"):
        with pytest.raises(ValueError, match="regular file"):
            load_evidence(other, expected_sha256=digest)
    with pytest.raises(ValueError, match="expected_sha256"):
        load_evidence(path, expected_sha256="not a digest")
    path.write_bytes(raw + b" ")
    with pytest.raises(ValueError, match="SHA-256 mismatch"):
        load_evidence(path, expected_sha256=digest)
    monkeypatch.setattr(snapshot, "MAX_BYTES", len(raw) - 1)
    with pytest.raises(ValueError, match="size limit"):
        load_evidence(path, expected_sha256=digest)
    with pytest.raises(ValueError, match="size limit"):
        save_evidence(example_index(), tmp_path / "blocked")
    assert not (tmp_path / "blocked").exists()


def test_failure_never_publishes_an_incomplete_file(tmp_path, monkeypatch):
    path = tmp_path / "new.json"
    index = example_index()
    with pytest.raises(ValueError, match="inconsistent evidence index"):
        save_evidence(replace(index, uses=()), path)

    def fail_publish(source, target):
        assert Path(source).read_bytes().endswith(b"\n")
        assert target == path and not path.exists()
        raise OSError("publication failed")

    monkeypatch.setattr(snapshot.os, "link", fail_publish)
    with pytest.raises(OSError, match="publication failed"):
        save_evidence(index, path)
    assert not list(tmp_path.iterdir())
