"""Regression controls for the closed, aggregate-only CAID3 comparison."""

import hashlib
import sys
from zipfile import ZipFile

import pytest

from devguide.evidence import caid_disorder as study

REFERENCE = ">q\nACDE\n10-1\n"
# The two zero scores have different submitted states. Masked D scores highest.
TIED = ">q\n1 A 0 1\n2 C 0 0\n3 D 1 1\n4 E 0.9 0\n"
PERFECT = ">q\n1 A 1 1\n2 C 0 0\n3 D 0 0\n4 E 1 1\n"
SINGLE = ">s\n1 G 0 0\n"
FIRST, SECOND = study.METHODS


def test_tied_ranks_mask_and_supplied_states():
    result = study.compare(REFERENCE, TIED, PERFECT)
    assert result["reference"] == {
        "targets": 1,
        "positions": 4,
        "masked": 1,
        "positives": 2,
        "negatives": 1,
    }
    assert result["constant_auc"] == 0.5
    first = result["methods"][FIRST]
    assert first["pooled_auc"] == first["mean_target_auc"] == 0.75
    assert (first["true_positives"], first["false_negatives"]) == (1, 1)
    assert (first["true_negatives"], first["false_positives"]) == (1, 0)
    assert result["paired_target_auc"]["mean_difference"] == -0.25
    assert result["paired_target_auc"]["standard_error"] is None


def test_join_by_id_single_class_and_distinct_support():
    ref = REFERENCE + ">s\nG\n1\n>t\nUC\n10\n"
    other = ">t\n1 U 1 1\n2 C 0 0\n"
    result = study.compare(ref, TIED + SINGLE, other + SINGLE + PERFECT)
    assert result == study.compare(ref, SINGLE + TIED, PERFECT + other + SINGLE)
    first, second = result["methods"].values()
    assert first["absent_targets"] == 1
    assert first["usable_labelled_positions"] == 4
    assert second["usable_labelled_positions"] == 6
    assert result["shared"]["targets"] == 2
    assert result["shared"]["two_class_targets"] == 1
    assert first["pooled_auc"] == pytest.approx(2 / 3)
    assert first["mean_target_auc"] == 0.75
    # A letter difference anywhere withholds every score, even at matching sites.
    altered = study.compare(
        ref, TIED + SINGLE + other.replace("U", "C"), SINGLE + PERFECT
    )
    assert altered["shared"] == result["shared"]
    assert altered["methods"][FIRST]["incompatible_targets"] == 1
    assert altered["methods"][FIRST]["absent_targets"] == 0
    assert altered["methods"][SECOND]["absent_targets"] == 1


def test_target_weighting_and_paired_standard_error():
    ref = REFERENCE + ">p\nAC\n10\n"
    good = ">p\n1 A 1 1\n2 C 0 0\n"
    bad = ">p\n1 A 0 0\n2 C 1 1\n"
    result = study.compare(ref, PERFECT + bad, TIED + good)
    assert result["methods"][FIRST]["mean_target_auc"] == 0.5
    paired = result["paired_target_auc"]
    assert paired["higher"] == {FIRST: 1, SECOND: 1}
    assert paired["equal"] == 0
    assert paired["mean_difference"] == -0.375
    assert paired["standard_error"] == 0.625


@pytest.mark.parametrize("label", ["1", "0", "-"])
def test_one_class_or_all_masked_has_no_auc(label):
    result = study.compare(f">s\nG\n{label}\n", SINGLE, SINGLE)
    assert result["constant_auc"] is None
    assert result["methods"][FIRST]["pooled_auc"] is None
    assert result["methods"][SECOND]["mean_target_auc"] is None
    assert result["paired_target_auc"]["mean_difference"] is None


def test_masked_mismatch_can_remove_all_shared_targets():
    result = study.compare(REFERENCE, TIED.replace("3 D", "3 F"), PERFECT)
    assert result["shared"]["targets"] == 0
    assert result["methods"][FIRST]["incompatible_targets"] == 1
    assert result["methods"][SECOND]["pooled_auc"] is None
    assert result["methods"][SECOND]["usable_labelled_positions"] == 3


@pytest.mark.parametrize(
    "reference, submission",
    [
        (REFERENCE * 2, TIED),
        (REFERENCE.replace("10-1", "10?1"), TIED),
        (REFERENCE.replace("10-1", "10-"), TIED),
        (REFERENCE, TIED * 2),
        (REFERENCE, TIED.replace(">q", ">r")),
        (REFERENCE, TIED.replace("2 C", "1 C")),
        (REFERENCE, TIED.replace("1 A", "0 A")),
        (REFERENCE, TIED.replace("2 C", "2 CC")),
        (REFERENCE, TIED.replace("0.9", "nan")),
        (REFERENCE, TIED.replace("0.9", "1.01")),
        (REFERENCE, TIED.replace("0.9 0", "0.9 -")),
        (REFERENCE, TIED.replace("0.9 0", "0.9")),
        (REFERENCE, TIED.replace("4 E 0.9 0\n", "")),
    ],
)
def test_refuse_ambiguous_or_incomplete_rows(reference, submission):
    with pytest.raises(ValueError):
        study.compare(reference, submission, PERFECT)


def test_local_archive_and_command(tmp_path, monkeypatch, capsys):
    reference = tmp_path / "ref"
    archive = tmp_path / "predictions.zip"
    reference.write_text(REFERENCE, encoding="ascii")
    with ZipFile(archive, "w") as bundle:
        for method, text in zip(study.METHODS, (TIED, PERFECT), strict=True):
            bundle.writestr(f"predictions/merged/{method}.caid", text)
        bundle.writestr("unused.caid", "unrelated task")
    with pytest.raises(ValueError, match="different ref"):
        study.replay(reference, archive)
    digest = hashlib.sha256(reference.read_bytes()).hexdigest()
    monkeypatch.setattr(study, "REFERENCE_SHA256", digest)
    with pytest.raises(ValueError, match="different predictions"):
        study.replay(reference, archive)
    digest = hashlib.sha256(archive.read_bytes()).hexdigest()
    monkeypatch.setattr(study, "ARCHIVE_SHA256", digest)
    result = study.replay(reference, archive)
    assert result["methods"][FIRST]["pooled_auc"] == 0.75
    monkeypatch.setattr(sys, "argv", ["caid_disorder"])
    study.main()
    assert "no replay" in capsys.readouterr().out
    monkeypatch.setattr(
        sys, "argv", ["caid_disorder", "--inputs", str(reference), str(archive)]
    )
    with pytest.raises(ValueError, match="differs from the saved"):
        study.main()
    monkeypatch.setattr(study, "saved_results", lambda: result)
    study.main()
    assert "Verified local CAID3 replay" in capsys.readouterr().out


def test_saved_comparison_matches_independent_counts():
    result = study.saved_results()
    assert result["reference_sha256"] == study.REFERENCE_SHA256
    assert result["archive_sha256"] == study.ARCHIVE_SHA256
    assert result["reference"]["positions"] == 160422
    assert result["shared"]["two_class_targets"] == 232
    for name, auc, within, tp, fp, tn, fn in [
        (FIRST, 0.9288034347968, 0.8803686337933, 24326, 3062, 64690, 7040),
        (SECOND, 0.8990382478843, 0.8122009289384, 25885, 12650, 55102, 5481),
    ]:
        method = result["methods"][name]
        assert method["pooled_auc"] == pytest.approx(auc, abs=1e-12)
        assert method["mean_target_auc"] == pytest.approx(within, abs=1e-12)
        assert (method["true_positives"], method["false_positives"]) == (tp, fp)
        assert (method["true_negatives"], method["false_negatives"]) == (tn, fn)
        assert tp + fn == result["shared"]["positives"]
        assert tn + fp == result["shared"]["negatives"]
