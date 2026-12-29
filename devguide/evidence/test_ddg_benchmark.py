"""Check denominators, sign and pairing independently of either downloaded file."""

import hashlib
import json
import sys
from dataclasses import replace

import pytest

from devguide.evidence import ddg_benchmark as study

SEQ, STRUCT = study.METHODS
CASE = {
    "DOI": "source",
    "TEMP": "298",
    "pH": "7",
    "Protein": "0001A",
    "PDB_wild": "0001",
    "PDB_Mut": "A12B",
    "Mut_PDB": "B12A",
    "DDG_checked_dir": "-0.5",
    "DDG_checked_inv": "0.5",
    "DDGun_dir": "0",
    "DDGun_inv": "-0.25",
    "DDGun3D_dir": "-0.5",
    "DDGun3D_inv": "0.5",
}
EDIT = {"PDB": "0001", "MUT_D": "AA12B", "ddG_D": "0.75"}


def test_join_by_entry_chain_and_deposited_position_changes_only_the_label():
    second = CASE | {"Protein": "0001B", "DDGun_dir": ""}
    cases = study._original([CASE, second])
    old, new = study._retained(cases, [EDIT | {"MUT_D": "AB12B"}, EDIT])
    assert old[0].direct == (None, 0.5)
    assert old[1].direct == (0, 0.5)
    assert all(row.observed == 0.5 for row in old)
    assert [replace(row, observed=-0.75) for row in old] == new
    with pytest.raises(ValueError, match="duplicate original"):
        study._original([CASE, CASE])
    for labels in ([EDIT, EDIT], [EDIT | {"MUT_D": "AB13B"}]):
        with pytest.raises(ValueError, match="revised key"):
            study._retained(cases, labels)


@pytest.mark.parametrize(
    "change,reason",
    [
        ({"PDB_wild": "0002"}, "position"),
        ({"PDB_Mut": "BAD"}, "position"),
        ({"Mut_PDB": "A12B"}, "inverse"),
        ({"DDG_checked_inv": "-0.5"}, "inverse"),
        ({"DDGun3D_dir": "nan"}, "nonfinite"),
        ({"DDG_checked_dir": "inf"}, "nonfinite"),
    ],
)
def test_invalid_records_are_not_omissions(change, reason):
    with pytest.raises(ValueError, match=reason):
        study._original([CASE | change])


def test_unpaired_inverse_zero_and_half_boundary():
    (row,) = study._original([CASE]).values()
    unpaired = replace(row, direct=(None, 0.5), observed=2)
    data = study._summary([row, unpaired])
    assert data["available"][STRUCT]["count"] == 2
    assert data["common"][STRUCT]["count"] == 1
    assert data["common"][SEQ] == {
        "count": 1,
        "unit": "kcal/mol",
        "mae": 0.5,
        "signed_bias": -0.5,
        "zero_mae": 0.5,
    }
    assert data["reversal"][SEQ] == {
        "pairs": 1,
        "inverse_only": 1,
        "unit": "kcal/mol",
        "mean_absolute_sum": 0.25,
        "mean_half_sum": 0.125,
    }
    assert data["at_most_half_kcal_mol"][STRUCT]["mae"] == 0
    assert data["above_half_kcal_mol"][STRUCT]["mae"] is None
    paired = data["paired_mae_3d_minus_sequence"]
    assert paired["by_row"] == paired["by_entry"] == -0.5
    assert paired["by_row_interval_95"] is None
    none = study._summary([unpaired])
    assert none["paired_mae_3d_minus_sequence"]["by_row"] is None
    assert none["reversal"][SEQ]["mean_absolute_sum"] is None


def test_entry_resampling_preserves_pairing_and_differs_from_row_weighting():
    a = study._Row("A", 0, (1, 0), (None, None))
    b = study._Row("B", 0, (0, 2), (None, None))
    contrast = study._paired({"A": [a, a], "B": [b]})
    assert contrast["by_row"] == 0
    assert contrast["by_entry"] == 0.5
    assert contrast["by_row_interval_95"] == [-1, 2]


def test_entry_ranks_pair_ties_constants_and_short_groups():
    rows = [study._Row("A", i, (int(i > 0), -i), (None, None)) for i in range(3)]
    groups = {"A": rows, "B": rows[:2], "C": [replace(row, observed=1) for row in rows]}
    if sys.version_info < (3, 12):
        with pytest.raises(RuntimeError, match="Python 3.12"):
            study._ranks(groups)
        return
    result = study._ranks(groups)
    assert result == {
        "fewer_than_three": 1,
        "constant": 1,
        "usable": 1,
        "median_spearman": {SEQ: 0.866025, STRUCT: -1.0},
    }


def test_exact_inputs_and_replay_are_distinct_from_reading_saved_results(
    tmp_path, monkeypatch, capsys
):
    files = []
    for name, record in (("ORIGINAL", CASE), ("REVISION", EDIT)):
        path = tmp_path / name
        path.write_text(
            ",".join(record) + "\n" + ",".join(record.values()) + "\n",
            encoding="utf-8-sig" if name == "REVISION" else "utf-8",
        )
        files.append(path)
    monkeypatch.setattr(sys, "argv", ["ddg_benchmark"])
    study.main()
    assert "no replay" in capsys.readouterr().out
    for name, path in zip(("ORIGINAL", "REVISION"), files, strict=True):
        with pytest.raises(ValueError, match="different " + name):
            study.replay(*files)
        monkeypatch.setattr(study, name, hashlib.sha256(path.read_bytes()).hexdigest())
    with pytest.raises(ValueError, match="different study inputs"):
        study.saved_results()
    replayed = study.replay(*files)
    assert replayed["changed"] == replayed["opposite_sign"] == 1
    monkeypatch.setattr(sys, "argv", ["ddg_benchmark", "--inputs", *map(str, files)])
    monkeypatch.setattr(study, "saved_results", lambda: {})
    with pytest.raises(ValueError, match="differs from"):
        study.main()
    monkeypatch.setattr(study, "saved_results", lambda: replayed)
    study.main()
    assert "Verified both archives" in capsys.readouterr().out


def test_saved_aggregate_requires_the_original_physical_unit(tmp_path, monkeypatch):
    data = study.saved_results()
    data["revised"]["common"][STRUCT]["unit"] = "kJ/mol"
    path = tmp_path / "ddg_benchmark.json"
    path.write_text(json.dumps(data), encoding="utf-8")
    monkeypatch.setattr(study, "__file__", str(path.with_suffix(".py")))
    with pytest.raises(ValueError, match="different energy unit"):
        study.saved_results()


def test_independent_archive_totals_and_estimates():
    result = study.saved_results()
    assert (result["changed"], result["opposite_sign"]) == (57, 12)
    for key, requested, n_seq, n_struct, n, mae_seq, mae_struct in (
        ("original", 669, 642, 667, 640, 1.265256, 1.132225),
        ("retained", 461, 434, 461, 434, 0.983323, 0.838147),
        ("revised", 461, 434, 461, 434, 0.961233, 0.821495),
    ):
        panel = result[key]
        assert panel["requested"] == requested
        for method, count, mae in [
            (SEQ, n_seq, mae_seq),
            (STRUCT, n_struct, mae_struct),
        ]:
            assert panel["available"][method]["count"] == count
            assert panel["common"][method]["count"] == n
            assert panel["common"][method]["mae"] == mae
            assert (
                panel["at_most_half_kcal_mol"][method]["count"]
                + panel["above_half_kcal_mol"][method]["count"]
                == n
            )
    revised = result["revised"]
    assert revised["largest_five_rows"] == 242
    assert revised["missing_original_context_rows"] == 2
    assert revised["multiple_original_contexts_entries"] == 6
    assert result["original"]["reversal"][STRUCT]["inverse_only"] == 2
    assert revised["paired_mae_3d_minus_sequence"]["by_row_interval_95"] == [
        -0.188144,
        -0.096586,
    ]
    assert revised["within_entry"]["median_spearman"] == {
        SEQ: 0.494357,
        STRUCT: 0.502157,
    }
    assert result["retained"]["reversal"] == revised["reversal"]
