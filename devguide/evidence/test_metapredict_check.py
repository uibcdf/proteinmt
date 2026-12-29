"""Offline regression checks for the fixed 5IP4 provider experiment."""

import hashlib
import subprocess
import sys
from pathlib import Path

import pytest

from devguide.evidence import metapredict_check as study
from devguide.evidence.dcx_domains import dcx_intervals


def test_record_and_requested_absence_are_distinct():
    script = """
import sys
sys.modules["metapredict"] = None
from devguide.evidence import metapredict_check as study
from devguide.evidence.offline_guard import BlockModels, deny_network

sys.meta_path.insert(0, BlockModels())
sys.addaudithook(deny_network)
study.main()
try:
    study.verify_installed()
except ImportError as exc:
    assert "metapredict==3.1.1" in str(exc) and "conda install" not in str(exc)
else:
    raise AssertionError("missing engine must stop the installed check")
assert not {"torch", "molsysmt"}.intersection(sys.modules)
"""
    run = subprocess.run(
        [sys.executable, "-B", "-c", script],
        cwd=Path(study.__file__).resolve().parents[2],
        capture_output=True,
        text=True,
        timeout=30,
        check=True,
    )
    assert "no model executed" in run.stdout
    assert study.OUTPUT_SHA256 in run.stdout


def test_refuse_wrong_distribution_and_shadowed_package(tmp_path, monkeypatch):
    name = "fixture_provider"
    installed = tmp_path / "installed"
    info = installed / "fixture_provider-1.0.dist-info"
    info.mkdir(parents=True)
    (info / "METADATA").write_text(
        "Metadata-Version: 2.1\nName: fixture-provider\nVersion: 1.0\n"
    )
    (installed / name).mkdir()
    (installed / name / "__init__.py").write_text("raise AssertionError('imported')")
    monkeypatch.syspath_prepend(str(installed))
    assert study._installed_root(name, "1.0") == installed / name
    with pytest.raises(RuntimeError, match="expected fixture_provider"):
        study._installed_root(name, "2.0")
    (tmp_path / "fixture_provider.py").write_text("raise AssertionError('shadow')")
    monkeypatch.syspath_prepend(str(tmp_path))
    with pytest.raises(RuntimeError, match="does not match"):
        study._installed_root(name, "1.0")


def test_missing_truncated_and_corrupt_weights(tmp_path, monkeypatch):
    path = tmp_path / study.CHECKPOINT
    with pytest.raises(FileNotFoundError):
        study._check_weights(path)
    path.write_bytes(b"x")
    with pytest.raises(ValueError, match="checkpoint"):
        study._check_weights(path)
    fixture = bytes(787781)
    monkeypatch.setattr(study, "WEIGHTS_SHA256", hashlib.sha256(fixture).hexdigest())
    path.write_bytes(fixture)
    study._check_weights(path)
    path.write_bytes(fixture[:-1] + b"x")
    with pytest.raises(ValueError, match="checkpoint"):
        study._check_weights(path)


def test_fixed_input_and_worker_failure(monkeypatch):
    sequence = dcx_intervals()[0].sequence[169:260]
    study._check_input(sequence)
    with pytest.raises(ValueError, match="complete"):
        study._run(sequence[4:84])
    with pytest.raises(ValueError, match="complete"):
        study._run(sequence[::-1])

    def timeout(command, *, env, input, timeout, check, **kwargs):
        assert command[0] == sys.executable and check
        assert input == sequence and env["CUDA_VISIBLE_DEVICES"] == ""
        assert env["TORCH_FORCE_WEIGHTS_ONLY_LOAD"] == "1"
        assert timeout == 90
        raise subprocess.TimeoutExpired(command, timeout)

    monkeypatch.setattr(subprocess, "run", timeout)
    with pytest.raises(subprocess.TimeoutExpired):
        study._run(sequence)


def test_sequence_change_withholds_even_the_matching_scores():
    control = study._review("ACDUEF", "ACDCEF", [0.0] * 6)
    assert control.mismatch_positions == (3,)
    assert control.values is control.coverage is None
    assert control.profile.values[0] == 0.0


@pytest.mark.parametrize("invalid", [None, -0.01, 1.01, float("nan")])
def test_complete_score_vector_is_required(invalid):
    with pytest.raises(ValueError):
        study._review("AC", "AC", [1.0, invalid])


def test_changed_profile_and_missing_mismatch_fail_before_placement():
    sequence = dcx_intervals()[0].sequence[169:260]
    record = {
        "values": [0.0] * 91,
        "control": ("ACDUEF", "ACDCEF", [0.0] * 6),
    }
    with pytest.raises(ValueError, match="different CPU profile"):
        study._check_result(sequence, sequence, record, None)
    record["control"] = ("ACDUEF", "ACDUEF", [0.0] * 6)
    with pytest.raises(RuntimeError, match="FASTA mismatch"):
        study._check_result(sequence, sequence, record, None)
