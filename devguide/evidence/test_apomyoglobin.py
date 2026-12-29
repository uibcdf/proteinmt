"""Check discrete refolding observations against the published panel and PDB axes."""

from dataclasses import replace

import pytest

from devguide.evidence.apomyoglobin import (
    APO_FORM,
    OXY_FORM,
    PDB_PATH,
    PDB_SHA256,
    load_1mbo,
    pulse_observations,
)
from devguide.evidence.region_example import verified_path
from proteinmt.biophysics import assess_folding_evidence


@pytest.fixture(scope="module")
def msm():
    owner = pytest.importorskip("molsysmt")
    pytest.importorskip("mdtraj")
    pytest.importorskip("Bio")
    return owner


@pytest.fixture(scope="module")
def system(msm):
    return load_1mbo()


@pytest.fixture(scope="module")
def report(system):
    return assess_folding_evidence(
        system,
        APO_FORM,
        structure_form=OXY_FORM,
        selection=[142, 9, 65, 9, 10],
        protection=pulse_observations(),
    )


def test_pinned_input_before_conversion(tmp_path):
    assert verified_path(PDB_PATH, PDB_SHA256) == str(PDB_PATH)
    other = tmp_path / PDB_PATH.name
    other.write_bytes(PDB_PATH.read_bytes()[:-1])
    with pytest.raises(ValueError, match="different"):
        verified_path(other, PDB_SHA256)


def test_source_panels_recover_their_own_residue_without_inventing_a_proton(
    msm, system, report
):
    # Figure 1A/B/C and 1MBO chain A. N serials are independent landmarks.
    expected = (
        ("A", "V10", "S", 9, "VAL", "10", "75"),
        ("B", "A143", "M", 142, "ALA", "143", "1141"),
        ("C", "V66", "W", 65, "VAL", "66", "533"),
    )
    assert len(report.protection) == 3
    for panel, label, category, group, residue, number, serial in expected:
        point = report.for_group(group)
        (row,) = point.protection
        assert row.source == f"doi:10.1073/pnas.0804033105 Fig. 1{panel}"
        assert row.reference is APO_FORM and row.phase == "early"
        region = report.region_for_group(group)
        assert region.structure_comparison is report.structure_comparison
        assert region.structure_comparison.differences == ("chemical_state",)
        assert region.groups_for(row) == (group,)
        assert row.result == category and row.exchange.source_label == label
        assert row.time_window is row.uncertainty is None
        assert row.resolution == "atom" and row.exchange.atom_name == "H"
        assert point.phi == point.folding == point.folding_ddg == ()
        (copy,) = point.placements
        assert (copy.site.group_name, copy.site.group_id) == (residue, number)
        assert msm.get(
            system,
            element="atom",
            selection=f"group_index=={group} and atom_name=='N'",
            chain_id=True,
            atom_id=True,
        ) == [["A"], [serial]]
        (match,) = report.exchange_for_group(group)
        assert match.observation is row
        assert match.status == "missing_atom" and match.atom_index is None
    assert report.for_group(10).protection == ()
    assert report.exchange_for_group(10) == ()
    assert [p.exchange.curve_comparison for p in report.protection] == [
        "coincident fits",
        "coincident fits",
        "lower high-pH plateau at the earlier delay",
    ]


def test_structural_form_remains_distinct_from_experimental_form(msm, system, report):
    comparison = report.structure_comparison
    assert comparison.reference == APO_FORM and comparison.alternate == OXY_FORM
    assert comparison.differences == ("chemical_state",)
    assert comparison.unresolved == ("processing",)
    assert report.for_group(9).structure_comparison is comparison
    assert msm.get(system, element="group", selection=[154, 155], group_name=True) == [
        "HEM",
        "OXY",
    ]
    # A different declaration outside the displayed selection is still a mismatch.
    wrong = replace(OXY_FORM, sequence=OXY_FORM.sequence[:-1] + "A")
    with pytest.raises(ValueError, match="structural form sequence"):
        assess_folding_evidence(system, APO_FORM, structure_form=wrong, selection=[9])


def test_query_delays_keeps_whole_profiles_and_ignores_pulse_width(msm, report):
    puw = msm.pyunitwizard
    with puw.context(default_form="pint", standard_units=["nm", "kcal/mol", "ps"]):
        policy = puw.configure.get_standard_units()
        for time in ("400 us", "0.4 ms", "0.006 s", "6 ms"):
            profiles = report.pulse_profiles_at(time)
            assert len(profiles) == 3
            for row, original in zip(profiles, report.protection, strict=True):
                assert row is original
                values = [
                    puw.get_value(t, to_unit="ms") for t in row.exchange.refolding_times
                ]
                assert values == pytest.approx([0.4, 6])
                assert puw.get_value(
                    row.exchange.pulse_duration, to_unit="ms"
                ) == pytest.approx(3.6)
        for time in ("0 ms", "1 ms", "3.6 ms", "7 ms"):
            assert report.pulse_profiles_at(time) == ()
        assert puw.configure.get_standard_units() == policy
    subset = replace(report, protection=report.protection[1:])
    assert len(subset.pulse_profiles_at("6 ms")) == 2
    assert subset.for_group(9).protection == ()


def test_only_individually_sampled_profiles_match_a_delay(report):
    row = report.protection[0]
    change = replace(row.exchange, refolding_times=("1 ms", "6 ms"))
    other = replace(row, exchange=change, source="timing control")
    interval = replace(
        row, exchange=None, time_window=("0.1 ms", "10 ms"), source="interval"
    )
    mixed = replace(report, protection=(row, other, interval))
    assert mixed.pulse_profiles_at("400 us") == (row,)
    assert mixed.pulse_profiles_at("1 ms") == (other,)
    assert mixed.pulse_profiles_at("6 ms") == (row, other)


def test_profile_is_neither_a_continuous_window_nor_a_native_measurement():
    pytest.importorskip("pyunitwizard")
    from smonitor.integrations import CatalogException

    row = pulse_observations()[0]
    probe = row.exchange
    with pytest.raises(ValueError, match="early"):
        replace(row, phase="native")
    with pytest.raises(ValueError, match="continuous"):
        replace(row, time_window=("0.4 ms", "6 ms"))
    with pytest.raises(ValueError, match="symbol"):
        replace(row, first=10, last=10)
    for times in ((), ("6 ms", "1 ms"), ("400 us", "0.4 ms"), ("-1 ms", "0 ms")):
        with pytest.raises(ValueError):
            replace(probe, refolding_times=times)
    with pytest.raises(ValueError, match="at least two"):
        replace(probe, refolding_times=("6 ms",))
    with pytest.raises(ValueError, match="positive"):
        replace(probe, pulse_duration="0 ms")
    for invalid in (3.6, "3.6 nm"):
        with pytest.raises(CatalogException):
            replace(probe, pulse_duration=invalid)
        with pytest.raises(CatalogException):
            replace(probe, refolding_times=(invalid, "6 ms"))
