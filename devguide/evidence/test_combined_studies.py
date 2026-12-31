"""Check local controls for the integrated cases. No network or fitting."""

import os
from dataclasses import replace
from decimal import Decimal
from pathlib import Path
from zipfile import ZipFile

import pytest

import proteinmt as pmt
from devguide.evidence import (
    early_archive,
    family_archives,
    fluorescence,
    model_context,
    review_packet,
    s669_sources,
    tim_table,
    ww_series,
)


def test_reader_packet_omits_answers_and_rejects_modified_copies(tmp_path):
    pytest.importorskip("molsysmt")
    packet = tmp_path / "review.zip"
    assert review_packet.prepare(packet) == tuple(review_packet.PINS)
    with pytest.raises(FileExistsError):
        review_packet.prepare(packet)
    with ZipFile(packet) as bundle:
        content = {name: bundle.read(name) for name in bundle.namelist()}
    assert len(content) == 6
    for variant in (
        {**content, "answers.txt": b""},
        {k: v for k, v in content.items() if k != "1tcd.pdb"},
        {**content, "independent_review.md": b"edited"},
        {**content, "SHA256SUMS": b"another manifest"},
    ):
        changed = tmp_path / "changed.zip"
        with ZipFile(changed, "w") as output:
            for name, data in variant.items():
                output.writestr(name, data)
        with pytest.raises(ValueError):
            review_packet.verify(changed)


def test_temperature_rounding_is_compatibility_only():
    ref = tim_table.Record("first", "reported", Decimal("59.1"))
    row = tim_table.Record("second", "reported", Decimal("67.2"), Decimal("8.2"))
    assert tim_table.check_differences([ref, row]) == {"second": Decimal("-0.1")}
    assert tim_table.compatible_range(ref, row) == (Decimal("8.15"), Decimal("8.20"))
    assert (
        tim_table.compatible_range(ref, replace(row, difference=Decimal("8.3"))) is None
    )
    assert (
        tim_table.compatible_range(
            ref, replace(row, midpoint=Decimal("67.20"), difference=Decimal("8.20"))
        )
        is None
    )
    with pytest.raises(ValueError):
        tim_table.compatible_range(ref, replace(row, difference=None))


def test_archive_statistics_preserve_zero_and_unlabelled_rows():
    cases = [
        {"DDG_checked_dir": x, "test_dir": y, "inv": z}
        for x, y, z in [
            ("0", "0", "1"),
            ("1", "2", "1"),
            ("2", "4", ""),
            ("0", "", "0"),
        ]
    ]
    assert s669_sources._metrics(cases, "test", ["test_dir", "inv"]) == (
        2,
        1.0,
        0.7071,
        0.5,
    )
    targets = {"a": ("AC", "01"), "b": ("AD", "1-"), "c": ("DE", "10")}
    scores = {"a": [0, 1], "b": [1, 0], "c": [0, 1]}
    groups = (("a", "b"),)
    assert family_archives._disorder_metrics(targets, scores, {"a", "b"}, groups) == {
        "eligible_two_class": 2,
        "eligible_mean_auc": 0.5,
        "assigned_two_class": 1,
        "scored_groups": 1,
        "assigned_mean_auc": 1,
        "group_mean_auc": 1,
    }
    with pytest.raises(ValueError, match="coverage"):
        family_archives._disorder_metrics(targets, {"a": [0, 1]}, {"a", "b"}, groups)


def test_early_archive_scale_is_stricter_than_arbitrary_saved_scores(tmp_path):
    path = tmp_path / "scores.csv"
    path.write_text(
        'ID,True_label,Length,Prediction_score,Sequence\nA,[01],2,"[0.1,1.4]",AC\n'
    )
    with pytest.raises(ValueError, match="deposited scores"):
        early_archive._read(path, "archive", {"A": "AC"})


@pytest.fixture(scope="module")
def loaded():
    for package in ("molsysmt", "mdtraj", "Bio", "pyunitwizard"):
        pytest.importorskip(package)
    return ww_series.report()


def test_overlapping_peptide_sequences_have_distinct_specs_and_no_run():
    pytest.importorskip("peptidemt")
    reopened, receipt = ww_series.peptide_inputs()
    assert not receipt["runs"] and receipt["assessment_sha256"] == ww_series.ASSESSMENT
    assert len({row.token for row in reopened.inputs}) == 3
    assert len({row.proposal.chemistry["reported"] for row in reopened.inputs}) == 3
    assert len({row.proposal.sequence for row in reopened.inputs}) == 1


def test_whole_form_energy_and_localized_feature_are_separate(loaded):
    missing, measured = ww_series.comparisons()
    b = pmt.biophysics
    unavailable = b.review_proteoform_ddg(missing, loaded)
    assert unavailable.entries[0].form_issues == ("missing_value",)
    assert not unavailable.feature_contexts
    assert not b.review_proteoform_ddg(measured, loaded.folding_ddg).feature_contexts
    assert not b.review_proteoform_ddg(
        measured, loaded, conditions="other"
    ).feature_contexts
    result = b.review_proteoform_ddg(measured, loaded)
    assert result.form_measurements == (loaded.folding_ddg[1],)
    assert not result.substitution_measurements and result.substitution_context is None
    (feature,) = result.feature_contexts
    (site,) = feature.selected_sites
    (point,) = feature.positions
    assert (site.group_index, site.column_index, point.reference_position) == (
        26,
        34,
        24,
    )
    assert point.conservation.reference_frequency == 37 / 405
    assert loaded.for_position(20).conservation.reference_frequency == 272 / 405
    assert loaded.for_position(28).conservation.column is None
    assert loaded.for_position(28).placements[0].status == "substitution"


def test_localization_alternatives_and_an_unevaluated_map_stay_visible(loaded):
    v = pmt.variant
    ref, _, alt = ww_series.FORMS
    event = v.ProteoformFeature(
        alt, "table", "modification", "example", ((24, 25), (27, 29)), 0.5
    )
    initial = replace(event, form=ref, intervals=((24, 25),))
    unknown = replace(event, intervals=())

    def contexts(limit):
        pair = v.compare_proteoforms(
            ref, alt, features=[event, initial, unknown], max_alignment_cells=limit
        )
        return pmt.biophysics.review_proteoform_ddg(pair, loaded).feature_contexts

    one, two, on_ref, absent = contexts(None)
    assert one.placement.issues == two.placement.issues == ("alternative_localization",)
    assert one.selected_sites == on_ref.selected_sites
    assert not two.selected_sites
    assert [p.reference_position for p in two.positions] == [27, 28]
    assert absent.placement.issues == ("unlocalized",) and not absent.positions
    one, two, on_ref, _ = contexts(1)
    assert one.positions == (None,) and two.positions == (None, None)
    assert on_ref.positions[0].reference_position == 24


def test_local_deposit_axes_and_rejection(tmp_path):
    root = os.getenv("PROTEINMT_AF_CAPTURE")
    if not root:
        pytest.skip("supply the optional three-file AF-P52270-F1 capture")
    import pyunitwizard as puw
    from modelmt.exceptions import EvidenceError

    data = model_context.read_deposit(root)
    assert data.result_id == model_context.RESULT_ID and data.entry_scores == (
        97.31,
        97.32,
    )
    assert data.axes == ("aligned_on", "predicted_position")
    a, b, c = (
        data.model.for_group(8),
        data.crystal.for_group(5),
        data.crystal.for_group(254),
    )
    assert all(
        (site.reference_position, site.column_index) == (8, 88) for site in (a, b, c)
    )
    assert b.chain_index != c.chain_index
    assert (
        puw.get_value(data.pae(aligned_on=0, predicted_position=8), to_unit="angstrom")
        == 23
    )
    assert (
        puw.get_value(data.pae(aligned_on=8, predicted_position=0), to_unit="angstrom")
        == 7
    )
    with pytest.raises(ValueError, match="outside"):
        data.pae(aligned_on=254, predicted_position=8)
    for suffix in (
        "model_v6.cif",
        "predicted_aligned_error_v6.json",
        "prediction-api.json",
    ):
        path = Path(root) / ("AF-P52270-F1-" + suffix)
        (tmp_path / path.name).write_bytes(path.read_bytes())
    with (tmp_path / "AF-P52270-F1-predicted_aligned_error_v6.json").open(
        "ab"
    ) as stream:
        stream.write(b" ")
    with pytest.raises(EvidenceError):
        model_context.read_deposit(tmp_path)


def test_pinned_source_replays():
    root = os.getenv("PROTEINMT_VALIDATION_DATA")
    if not root:
        pytest.skip("supply the optional archived benchmark files")
    path = Path(root)
    early = early_archive.replay(path)
    assert (early["proteins"], early["positions"], early["early_labels"]) == (
        30,
        3398,
        482,
    )
    assert (
        early["efoldmine_mean_auc"] == 0.804932
        and early["lmefold_mean_auc"] == 0.830830
    )
    assert early["omit_one_mean_difference_range"] == (0.020986, 0.031551)
    result = s669_sources.source_sensitivity(path / "Data_s669_with_predictions.csv")
    assert (
        result["DDGun"]["direct"]
        == result["DDGun"]["reversible"]
        == (642, 0.4044, 1.7484, 1.2665)
    )
    assert result["DDGun"]["both_methods"] == (640, 0.4051, 1.7485, 1.2653)
    assert result["DDGun"]["all_methods"] == (615, 0.4018, 1.7354, 1.2529)
    assert result["DDGun3D"]["direct"] == (667, 0.4324, 1.5971, 1.1091)
    rows = tim_table.read_table(path / "tim.xml")
    assert tim_table.check_differences(rows) == {"algoTIM": Decimal("-0.1")}
    assert all(
        tim_table.compatible_range(rows[0], row)
        for row in rows[1:]
        if row.status == "reported"
    )


def test_historical_peptide_ion_and_fluorescence_reading(tmp_path):
    root = os.getenv("PROTEINMT_VALIDATION_DATA")
    if not root:
        pytest.skip("supply the optional ENA AY678269.1 record")
    import recorda

    d = pmt.design
    product, reading = fluorescence.product_record(Path(root) / "AY678269.embl")
    assessment, peptide = fluorescence.peptide_record(product)
    ion = peptide.resolve(assessment)
    assert ion["output"]["value"] == 2225.01 and not ion["output"]["issues"]
    assert len(ion["view"]["sequence"]) == 18
    a, b = fluorescence.PLACEMENTS
    options = dict(
        product=product,
        readout=fluorescence.READOUT,
        assessment=assessment,
        peptide=peptide,
    )
    path = tmp_path / "product.jsonl"
    with recorda.session("product", path=path):
        result, view = d.review_peptide_product(
            placements=iter([a, b]), reading=reading, return_recorda=True, **options
        )
    assert recorda.inspect_operation(path, view.operation_id) == view
    parent = view.operations[0]
    assert parent["inputs"]["assessment_sha256"] == fluorescence.ASSESSMENT
    assert parent["outputs"]["product"]["exact_matches"] == 2
    assert parent["outputs"]["product"]["evaluated_length"] == 18
    assert parent["inputs"]["occurrences_omitted"]
    children = [
        op
        for op in view.operations
        if op["name"] == "molsysmt.topology.get_invariant_sequence_pairs"
    ]
    assert len(children) == 2 and all(
        op["parent_id"] == view.operation_id for op in children
    )
    assert ion["view"]["sequence"] not in view.to_json()
    assert result.whole.value == 0.69
    assert [m.exact_positions for _, m in result.placements] == [
        a.selection,
        b.selection,
    ]
    swapped = d.review_peptide_product(
        placements=(replace(b, label=a.label), replace(a, label=b.label)), **options
    )
    assert swapped.whole.issues == ("missing_reading",) and swapped.whole.value is None
    assert swapped.peptide is result.peptide
    for item in (a, b):
        assert swapped.for_occurrence(item.occurrence) == result.for_occurrence(
            item.occurrence
        )
    unplaced = d.review_peptide_product(
        placements=[replace(a, selection=None)], reading=reading, **options
    )
    assert unplaced.for_occurrence(a.occurrence).pair_status == ("ambiguous",) * 18
    assert unplaced.whole == result.whole
    with pytest.raises(KeyError):
        unplaced.for_occurrence(b.occurrence)
    candidate = d.DesignCandidate("historical", product, None)
    for number, lower in enumerate((0.65, 0.70)):
        rule = d.DesignRequirement(
            "optical", "at_least", fluorescence.READOUT, threshold=lower
        )
        brief = d.DesignBrief(
            f"exercise-{number}", "Read a central value", None, (rule,)
        )
        for point, expected in (
            (result, ("satisfied", "violated")[number]),
            (swapped, "unevaluated"),
        ):
            outcome = d.assess_design(
                candidate, brief=brief, evidence={"optical": point.whole}
            )
            assert outcome.for_requirement("optical").status == expected
