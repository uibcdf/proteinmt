"""Controls for scalar property comparisons in an installed client."""

from dataclasses import replace
from math import sqrt

import pytest

import proteinmt as pmt

bio = pmt.biophysics
REF = pmt.variant.ProteinForm("r.1", "ACD", "study", "intact", "state")
ALT = replace(REF, form_id="a.1", sequence="ACDE")
CONDITIONS = bio.AssayConditions(
    temperature="298.15 K",
    ph=7,
    buffer="buffer A",
    ionic_strength="100 mM",
    concentration="0.002 mol/L",
    cofactors="not_applicable",
    observation_time="1 min",
)
FIRST = bio.PropertyReading(
    source="study.r",
    form=REF,
    assay="protocol.1",
    endpoint="molar_energy",
    definition="state B minus state A",
    conditions=CONDITIONS,
    value="10 kJ/mol",
    uncertainty="300 J/mol",
    uncertainty_definition="standard_uncertainty",
)
SECOND = replace(
    FIRST, source="study.a", form=ALT, value="12000 J/mol", uncertainty="0.4 kJ/mol"
)


@pytest.fixture(scope="module")
def puw():
    import pyunitwizard

    return pyunitwizard


def _compare(first=FIRST, second=SECOND, **options):
    return bio.compare_properties(
        REF, ALT, reference_reading=first, alternate_reading=second, **options
    )


def test_equivalent_conditions_and_units_respect_application_policy(puw):
    with puw.context(default_form="pint", standard_units=["kcal/mol", "nm", "ps"]):
        policy = puw.configure.get_standard_units()
        conditions = replace(
            CONDITIONS,
            temperature=puw.quantity(25, "degC"),
            concentration="2 mM",
            ionic_strength="0.1 mol/L",
            observation_time="60 s",
        )
        measured = replace(SECOND, conditions=conditions)
        report = _compare(second=measured, correlation=0)
        assert report.forms.reference is REF and report.forms.alternate is ALT
        assert (
            report.reference_reading is FIRST and report.alternate_reading is measured
        )
        assert measured.value == "12000 J/mol" and FIRST.uncertainty == "300 J/mol"
        assert report.order == "alternate_minus_reference" and report.relation == "="
        assert report.issues == report.uncertainty_issues == ()
        assert puw.check(report.difference, unit="kJ/mol", shape=())
        assert puw.get_value(report.difference, to_unit="kJ/mol") == 2
        assert puw.get_value(report.uncertainty, to_unit="kJ/mol") == pytest.approx(0.5)
        assert puw.configure.get_standard_units() == policy


# Expected rows are reference relations, columns are alternate relations.
@pytest.mark.parametrize(
    "reference, expected",
    [
        ("=", ("=", "<", "<=", ">", ">=")),
        ("<", (">", None, None, ">", ">")),
        ("<=", (">=", None, None, ">", ">=")),
        (">", ("<", "<", "<", None, None)),
        (">=", ("<=", "<", "<=", None, None)),
    ],
)
def test_all_limits_in_both_orders(puw, reference, expected):
    inverse = {"=": "=", "<": ">", ">": "<", "<=": ">=", ">=": "<="}
    for alternate, relation in zip(("=", "<", "<=", ">", ">="), expected, strict=True):
        a, b = replace(FIRST, relation=reference), replace(SECOND, relation=alternate)
        normal = _compare(a, b, correlation=0)
        reverse = _compare(a, b, order="reference_minus_alternate", correlation=0)
        assert normal.reference_reading.relation == reference
        assert reverse.alternate_reading.relation == alternate
        if relation is None:
            assert normal.issues == reverse.issues == ("unbounded_difference",)
            assert (
                normal.difference
                is reverse.difference
                is normal.relation
                is reverse.relation
                is None
            )
            continue
        assert (normal.relation, reverse.relation) == (relation, inverse[relation])
        assert puw.get_value(normal.difference, to_unit="kJ/mol") == 2
        assert puw.get_value(reverse.difference, to_unit="kJ/mol") == -2
        if relation != "=":
            assert normal.uncertainty is reverse.uncertainty is None
            assert normal.uncertainty_issues == ("bounded_difference",)


@pytest.mark.parametrize(
    "key, other",
    [
        ("temperature", "298.16 K"),
        ("ph", 7.1),
        ("buffer", "buffer B"),
        ("ionic_strength", "0.2 M"),
        ("concentration", "3 mM"),
        ("cofactors", "mixture A"),
        ("observation_time", "61 s"),
    ],
)
def test_name_the_exact_condition_and_distinguish_unknown(key, other):
    changed = replace(CONDITIONS, **{key: other})
    incompatible = _compare(second=replace(SECOND, conditions=changed))
    assert incompatible.issues == ("different_" + key,)
    assert incompatible.difference is incompatible.relation is None
    missing = replace(CONDITIONS, **{key: None})
    unresolved = _compare(
        replace(FIRST, conditions=missing), replace(SECOND, conditions=missing)
    )
    assert unresolved.issues == ("reference_unknown_" + key, "alternate_unknown_" + key)
    assert unresolved.difference is None


def test_form_scope_and_measurement_metadata_are_independent():
    # A matching identifier cannot hide a different molecular preparation.
    wrong = replace(REF, processing="other")
    for first, second, issue in (
        (None, SECOND, "reference_missing_reading"),
        (FIRST, None, "alternate_missing_reading"),
        (
            replace(FIRST, value=None, uncertainty=None),
            SECOND,
            "reference_missing_value",
        ),
        (replace(FIRST, form=wrong), SECOND, "reference_different_form"),
        (FIRST, replace(SECOND, form=REF), "alternate_different_form"),
        (FIRST, replace(SECOND, assay=None), "alternate_unknown_assay"),
        (FIRST, replace(SECOND, assay="protocol.2"), "different_assay"),
        (
            FIRST,
            replace(SECOND, definition="state A minus state B"),
            "different_definition",
        ),
        (replace(FIRST, definition=None), SECOND, "reference_unknown_definition"),
        (FIRST, replace(SECOND, source=FIRST.source), "repeated_source"),
    ):
        report = _compare(first, second)
        assert report.issues == (issue,)
        assert report.difference is report.relation is report.uncertainty is None
        assert report.reference_reading is first and report.alternate_reading is second
    second = replace(
        SECOND, endpoint="molar_solubility", value="1 mM", uncertainty=None
    )
    assert _compare(second=second).issues == ("different_endpoint",)
    changed = replace(CONDITIONS, ph=None, temperature="310 K")
    assert _compare(second=replace(SECOND, conditions=changed)).issues == (
        "alternate_unknown_ph",
        "different_temperature",
    )


@pytest.mark.parametrize(
    "r, expected",
    [(0, 0.5), (1, 0.1), (-1, 0.7), (0.5, sqrt(0.13))],
)
def test_only_declared_standard_uncertainties_can_be_combined(puw, r, expected):
    normal = _compare(correlation=r)
    reverse = _compare(order="reference_minus_alternate", correlation=r)
    for report in (normal, reverse):
        assert report.correlation == r and report.uncertainty_issues == ()
        assert puw.get_value(report.uncertainty, to_unit="kJ/mol") == pytest.approx(
            expected
        )


def test_missing_correlation_or_unspecified_errors_preserve_the_point(puw):
    unknown = _compare()
    assert unknown.uncertainty is None and unknown.uncertainty_issues == (
        "unknown_correlation",
    )
    report = _compare(
        replace(FIRST, uncertainty_definition="interval width"),
        replace(SECOND, uncertainty=None),
        correlation=0,
    )
    assert (
        report.issues == () and puw.get_value(report.difference, to_unit="kJ/mol") == 2
    )
    assert report.uncertainty is None
    assert report.uncertainty_issues == (
        "reference_not_standard_uncertainty",
        "alternate_missing_uncertainty",
    )


def test_transition_temperature_and_zero_solubility_use_distinct_scales(puw):
    a = replace(
        FIRST,
        endpoint="transition_temperature",
        definition="midpoint",
        conditions=replace(CONDITIONS, temperature="not_applicable"),
        value=puw.quantity(25, "degC"),
        uncertainty="0.5 K",
    )
    b = replace(a, source="other", form=ALT, value="300.15 K")
    delta = _compare(a, b, correlation=1)
    assert puw.get_value(delta.difference, to_unit="K") == pytest.approx(2)
    assert puw.get_value(delta.uncertainty, to_unit="K") == 0
    with pytest.raises(ValueError, match="temperature intervals"):
        _compare(a, replace(b, uncertainty=puw.quantity(1, "degC")))
    with pytest.raises(ValueError, match="absolute temperatures"):
        _compare(a, replace(b, value=puw.quantity(1, "delta_degC")))
    a = replace(
        FIRST,
        endpoint="molar_solubility",
        definition="dissolved fraction in mol/L",
        value="0 mol/L",
        uncertainty=None,
    )
    b = replace(a, source="other", form=ALT, value="0 mM")
    zero = _compare(a, b)
    assert zero.relation == "=" and puw.get_value(zero.difference, to_unit="mol/L") == 0
    assert puw.get_value(
        _compare(a, replace(b, value="2 mM")).difference, to_unit="mol/L"
    ) == pytest.approx(0.002)


def test_require_dimensions_finite_scalars_and_valid_conditions(puw):
    from smonitor.integrations import CatalogException

    for value in (10, "1 K", "1 kJ"):
        with pytest.raises(CatalogException):
            _compare(second=replace(SECOND, value=value))
    for value in (puw.quantity([1], "kJ/mol"), puw.quantity(float("nan"), "kJ/mol")):
        with pytest.raises(ValueError, match="finite scalar"):
            _compare(second=replace(SECOND, value=value))
    for field, value in (
        ("ionic_strength", 2),
        ("observation_time", "1 mM"),
        ("concentration", "1 g/L"),
    ):
        with pytest.raises(CatalogException):
            _compare(
                second=replace(SECOND, conditions=replace(CONDITIONS, **{field: value}))
            )
    for field, value in (
        ("temperature", "-1 K"),
        ("concentration", "-1 mM"),
        ("observation_time", "-1 s"),
    ):
        with pytest.raises(ValueError, match=field):
            _compare(
                second=replace(SECOND, conditions=replace(CONDITIONS, **{field: value}))
            )
    with pytest.raises(ValueError, match="nonnegative"):
        _compare(second=replace(SECOND, uncertainty="-0.1 kJ/mol"))
    with pytest.raises(ValueError, match="nonfinite"):
        _compare(
            replace(FIRST, value=puw.quantity(-1e308, "kJ/mol")),
            replace(SECOND, value=puw.quantity(1e308, "kJ/mol")),
        )


def test_reject_invalid_records_and_request():
    for invalid in (float("nan"), 1.1, -1.1, False):
        with pytest.raises(ValueError, match="correlation"):
            _compare(correlation=invalid)
    with pytest.raises(ValueError, match="order"):
        _compare(order="reverse")
    with pytest.raises(TypeError, match="PropertyReading"):
        _compare(first=1)
    with pytest.raises(TypeError, match="AssayConditions"):
        replace(FIRST, conditions="unknown")
    with pytest.raises(TypeError, match="ProteinForm"):
        replace(FIRST, form="r.1")
    for invalid in (False, float("nan"), "7.0"):
        with pytest.raises(ValueError, match="ph"):
            replace(CONDITIONS, ph=invalid)
    for options in (
        {"endpoint": "other"},
        {"relation": "~"},
        {"value": None},
        {"source": " "},
        {"assay": ""},
    ):
        with pytest.raises(ValueError):
            replace(FIRST, **options)


def _series():
    reference = bio.review_property_series(REF, (FIRST, replace(FIRST, source="spare")))
    alternate = bio.review_property_series(
        ALT,
        (
            SECOND,
            replace(SECOND, source="bound", relation=">=", uncertainty=None),
            replace(SECOND, source="missing", value=None, uncertainty=None),
            replace(
                SECOND,
                source="unmatched",
                conditions=replace(CONDITIONS, temperature="310 K"),
            ),
            replace(
                SECOND, source="unspecified", conditions=replace(CONDITIONS, ph=None)
            ),
        ),
    )
    return reference, alternate


def test_property_inventory_preserves_originals_limits_and_missing_conditions(puw):
    first, second = _series()
    assert first.for_source("study.r").reading is FIRST
    assert puw.get_value(second.for_source("study.a").value, to_unit="kJ/mol") == 12
    assert puw.get_value(first.rows[0].conditions.observation_time, to_unit="s") == 60
    assert second.counts == {"point": 3, "limit": 1, "missing": 1}
    assert second.for_source("missing").relation is None
    assert second.for_source("missing").issues == ("missing_value",)
    assert second.for_source("bound").relation == ">="
    assert second.for_source("bound").uncertainty_issues == ("missing_uncertainty",)
    assert second.for_source("unspecified").issues == ("unknown_ph",)
    assert first.compatible_sources("study.r", second) == ("study.a", "bound")
    assert second.compatible_sources("unspecified", first) == ()
    assert first.for_endpoint("molar_solubility") == ()
    assert second.for_endpoint("molar_energy") == second.rows
    assert bio.review_property_series(REF, [SECOND]).rows[0].issues == (
        "different_form",
    )
    assert bio.review_property_series(REF, []).counts == {}


def test_mixed_endpoint_inventory_handles_absolute_temperatures_and_molar_zero(puw):
    temperature = replace(
        FIRST,
        source="transition",
        endpoint="transition_temperature",
        definition="midpoint",
        value=puw.quantity(25, "degC"),
        uncertainty="1 K",
    )
    soluble = replace(
        FIRST,
        source="soluble",
        endpoint="molar_solubility",
        definition="equilibrium",
        value="0 mM",
        uncertainty="0.1 mM",
        uncertainty_definition=None,
    )
    with puw.context(
        default_form="pint", standard_units=["kcal/mol", "angstrom", "ps"]
    ):
        policy = puw.configure.get_standard_units()
        report = bio.review_property_series(REF, iter([temperature, soluble, FIRST]))
        assert puw.configure.get_standard_units() == policy
        assert puw.get_value(report.rows[0].value, to_unit="K") == pytest.approx(298.15)
        assert puw.get_value(report.rows[1].value, to_unit="mol/L") == 0
        assert puw.get_value(
            report.rows[1].uncertainty, to_unit="mol/L"
        ) == pytest.approx(0.0001)
        assert report.rows[1].uncertainty_issues == ("unknown_uncertainty_definition",)
        assert report.for_endpoint("molar_energy")[0].reading is FIRST
    with pytest.raises(ValueError):
        bio.review_property_series(
            REF, [replace(temperature, uncertainty=puw.quantity(1, "degC"))]
        )
    with pytest.raises(ValueError):
        bio.review_property_series(REF, [replace(soluble, value="-1 mM")])


def test_property_pairing_is_explicit_and_discloses_reuse_and_unpaired_sources(puw):
    left, right = _series()
    pairs = [
        bio.PropertyPair("study.r", name, 0)
        for name in ("study.a", "bound", "missing", "unmatched")
    ]
    result = bio.compare_property_series(left, right, pairs=iter(pairs))
    assert result.counts == {"point": 1, "limit": 1, "withheld": 2}
    assert result.unpaired_reference == ("spare",)
    assert result.unpaired_alternate == ("unspecified",)
    assert result.reused_reference == ("study.r",) and not result.reused_alternate
    assert result.for_pair("spare", "bound") is None
    assert result.for_pair("study.r", "study.a") == _compare(correlation=0)
    assert puw.get_value(result.rows[0].uncertainty, to_unit="kJ/mol") == pytest.approx(
        0.5
    )
    assert result.rows[1].relation == ">=" and result.rows[1].uncertainty is None
    assert result.rows[2].issues == ("alternate_missing_value",)
    assert result.rows[3].issues == ("different_temperature",)
    other = bio.compare_property_series(
        left, right, pairs=pairs, order="reference_minus_alternate"
    )
    assert other.rows[1].relation == "<="
    assert puw.get_value(other.rows[1].difference, to_unit="kJ/mol") == -2
    assert bio.compare_property_series(left, right, pairs=[]).unpaired_reference == (
        "study.r",
        "spare",
    )


def test_series_rejects_unknown_ids_duplicates_and_invalid_correlations():
    left, right = _series()
    with pytest.raises(ValueError, match="distinct"):
        bio.review_property_series(REF, [FIRST, FIRST])
    with pytest.raises(TypeError):
        bio.review_property_series(REF, {"one": FIRST})
    with pytest.raises(ValueError):
        left.for_endpoint("other")
    with pytest.raises(TypeError):
        bio.compare_property_series(left, right, pairs=[("study.r", "bound")])
    for pairs in [
        [bio.PropertyPair("study.r", "other")],
        [bio.PropertyPair("study.r", "bound", True)],
        [bio.PropertyPair("study.r", "bound")] * 2,
    ]:
        with pytest.raises(ValueError):
            bio.compare_property_series(left, right, pairs=pairs)
    with pytest.raises(ValueError):
        bio.compare_property_series(left, left, pairs=[])


def test_recorded_pairs_reopen_individually_and_follow_capture_policy(tmp_path):
    rec = pytest.importorskip("recorda")
    if not hasattr(rec, "call"):
        pytest.skip("requires recorda.call")
    _, right = _series()
    path = tmp_path / "properties.jsonl"
    pairs = [
        bio.PropertyPair("study.r", "study.a", 0),
        bio.PropertyPair("study.r", "missing"),
    ]
    with rec.session("series", path=path):
        left, review = bio.review_property_series(
            REF, iter([FIRST]), return_recorda=True
        )
        result, view = bio.compare_property_series(
            left, right, pairs=pairs, return_recorda=True
        )
    assert rec.inspect_operation(path, review.operation_id) == review
    assert review.operations[0]["inputs"]["sources_omitted"] is True
    assert rec.inspect_operation(path, view.operation_id) == view
    root, point, missing = view.operations
    assert root["outputs"]["comparisons"]["counts"] == result.counts
    assert point["outputs"]["comparison"]["uncertainty_propagated"] is True
    assert missing["outputs"]["comparison"]["issues"] == ["alternate_missing_value"]
    assert point["inputs"]["reference_source"] == FIRST.source
    assert REF.sequence not in view.to_json()
    with rec.session(
        "hidden",
        path=tmp_path / "private.jsonl",
        capture_policy=rec.CapturePolicy(inputs=False),
    ):
        _, hidden = bio.compare_property_series(
            left, right, pairs=pairs, return_recorda=True
        )
    assert (
        FIRST.source not in hidden.to_json() and SECOND.source not in hidden.to_json()
    )
    failure = tmp_path / "error.jsonl"
    with rec.session("error", path=failure):
        with pytest.raises(ValueError):
            bio.compare_property_series(
                left, right, pairs=[*pairs, bio.PropertyPair("study.r", "no")]
            )
    (op,) = rec.inspect(failure).operations
    assert rec.inspect_operation(failure, op["id"]).status == "failed"
