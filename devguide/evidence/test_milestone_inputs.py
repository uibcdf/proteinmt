"""Independent controls on reported values, masks and archived coverage."""

from decimal import Decimal
from pathlib import Path

import pytest

from devguide.evidence import disorder_panel, phi_exposure, s669_sources
from devguide.evidence.region_example import verified_path


def test_second_alignment_retains_every_seed_domain_and_original_letters():
    pytest.importorskip("Bio")
    seed = verified_path(
        phi_exposure.ROOT / "PF00041.29-seed.sto",
        "b6d5566f79109b23688b5a780552b05ca8acb6eb46c19ee286951d30a6019cd8",
    )
    lines = Path(seed).read_text(encoding="ascii").splitlines()
    sequences = {
        line.split()[0]: line.split()[1].replace(".", "").replace("-", "").upper()
        for line in lines
        if line and line[0] not in "#/"
    }
    profile = phi_exposure.fn_sampling().before
    assert len(sequences) == 96
    assert len(profile.reference_sequence) == 86
    assert {
        row.occurrence_id: row.aligned.replace("-", "")
        for row in profile.rows
        if row.occurrence_id != profile.reference
    } == sequences
    assert all(
        profile.reference_sequence[int(row["label"][1:]) - 3] == row["label"][0]
        for row in phi_exposure.fn_rows()
    )
    result = phi_exposure.fn_observations(phi_exposure.fn_sampling())
    assert len(result) == 17
    assert phi_exposure.paired_counts(result)["before"] == (37, 6, 20, 11, 0)
    assert "S12" not in result
    assert result["L10"][0] == (Decimal("0.02"), Decimal("0.04"))
    assert result["Y36"][0] == (Decimal("-0.02"), Decimal("0.16"))
    assert result["S81"][0] == (Decimal("-0.08"), Decimal("-0.04"))


def test_disorder_panel_keeps_masked_positions_and_omits_unsupported_inputs():
    targets = {"tested": ("ACD", "1-0"), "masked": ("AC", "1-"), "other": ("AU", "1-")}
    eligible = disorder_panel.eligible_targets(targets)
    assert set(eligible) == {"tested", "masked"}
    result = disorder_panel.rank_summary(eligible, {"tested": (0.3, 0.9, 0.3)})
    assert result["pooled_auc"] == result["mean_target_auc"] == 0.5
    assert result["labelled_positions"] == 2 and result["targets"] == 1
    with pytest.raises(ValueError, match="incomplete"):
        disorder_panel.rank_summary(eligible, {"tested": (0.1, 0.8)})
    with pytest.raises(ValueError, match="score vector"):
        disorder_panel.rank_summary(eligible, {"tested": (0.1, None, 0.8)})
    with pytest.raises(ValueError, match="unsupported V3"):
        disorder_panel.installed_summary(targets)


def test_source_comparison_keeps_zero_distinct_from_missing():
    first = dict(
        Protein="2abcA",
        PDB_Mut="L1A",
        Experimental_DDG_dir="1.2",
        DDGun_dir="0",
        DDGun3D_dir="",
    )
    second = dict(first, Protein="2ABCA", DDG_checked_dir="1.2000000000000001")
    result = s669_sources.compare([first], [second])
    assert result["changed_labels"] == 1
    assert result["direct"]["DDGun"] == (1, Decimal("1.2"), Decimal("1.2"))
    assert result["direct"]["DDGun3D"] == (0, 0, None)
    with pytest.raises(ValueError, match="different direct"):
        s669_sources.compare([first], [dict(second, DDGun_dir="")])
    with pytest.raises(ValueError, match="duplicate"):
        s669_sources.compare([first, first], [second])
