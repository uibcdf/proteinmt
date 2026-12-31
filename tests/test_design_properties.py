"""Review physical limits and attempt histories independently of proposal methods."""

from dataclasses import replace

import pytest

import proteinmt as pmt

d, b = pmt.design, pmt.biophysics
parent = pmt.variant.ProteinForm("P", "AC", "study", "intact", "state")
form = replace(parent, form_id="C", sequence="AS")
candidate = d.DesignCandidate("c1", form, parent)
conditions = b.AssayConditions(
    temperature="298 K",
    ph=7,
    buffer="A",
    ionic_strength="100 mM",
    concentration="1 mM",
    cofactors="not_applicable",
    observation_time="1 min",
)
rule = d.PropertyRequirement(
    requirement_id="change",
    criterion="at_least",
    endpoint="molar_energy",
    assay="measurement",
    definition="state B minus state A",
    conditions=conditions,
    threshold="2000 J/mol",
)
brief = d.DesignBrief("brief", "Compare two measurements", parent, (rule,))


def measured(**options):
    first = b.PropertyReading(
        source="one",
        form=parent,
        endpoint=rule.endpoint,
        assay=rule.assay,
        definition=rule.definition,
        conditions=conditions,
        value="1 kJ/mol",
    )
    second = replace(first, source="two", form=form, value="3 kJ/mol", **options)
    return b.compare_properties(
        parent,
        form,
        reference_reading=first,
        alternate_reading=second,
    )


@pytest.mark.parametrize(
    "criterion,relation,expected",
    [
        ("at_least", "=", "satisfied"),
        ("at_least", ">=", "satisfied"),
        ("at_least", "<", "violated"),
        ("at_least", "<=", "unevaluated"),
        ("at_most", "=", "satisfied"),
        ("at_most", ">", "violated"),
        ("at_most", ">=", "unevaluated"),
        ("at_most", "<=", "satisfied"),
    ],
)
def test_limits_preserve_equality_and_inconclusive_bounds(
    criterion, relation, expected
):
    pytest.importorskip("pyunitwizard")
    question = replace(brief, requirements=(replace(rule, criterion=criterion),))
    record = measured(relation=relation)
    outcome = d.assess_design(candidate, brief=question, evidence={"change": record})
    check = outcome.for_requirement("change").checks[0]
    assert check.evidence is record and check.status == expected
    if expected == "unevaluated":
        assert check.issues == ("inconclusive_bound",)


def test_recheck_properties_and_retain_incompatible_context():
    pytest.importorskip("pyunitwizard")
    record = measured()
    other = replace(rule, conditions=replace(conditions, ph=6))
    outcome = d.assess_design(
        candidate,
        brief=replace(brief, requirements=(other,)),
        evidence={"change": record},
    )
    assert outcome.requirements[0].checks[0].issues == ("different_ph",)
    with pytest.raises(ValueError, match="inconsistent property comparison"):
        d.assess_design(
            candidate, brief=brief, evidence={"change": replace(record, relation="<")}
        )
    with pytest.raises(ValueError, match="units"):
        replace(rule, threshold=2)


def test_attempts_retain_all_outcomes_and_do_not_change_the_brief():
    first = d.DesignAttempt(
        attempt_id="a",
        brief_id="brief",
        plan_id="p1",
        outcome="failed",
        source="log-a",
        reason="interrupted input",
    )
    second = replace(
        first,
        attempt_id="b",
        plan_id="p2",
        outcome="candidate",
        candidate_id="c1",
        source="log-b",
        reason=None,
    )
    result = d.assess_design(candidate, brief=brief, attempts=[first, second])
    assert result.brief is brief and result.attempts == (first, second)
    assert result.requirements[0].status == "unevaluated"
    with pytest.raises(ValueError, match="different brief"):
        d.assess_design(
            candidate, brief=brief, attempts=[replace(second, brief_id="x")]
        )
    with pytest.raises(ValueError, match="duplicate"):
        d.assess_design(candidate, brief=brief, attempts=[first, first])
    with pytest.raises(ValueError, match="candidate ID"):
        replace(first, candidate_id="c1")


def test_temperature_difference_uses_kelvin_and_keeps_unknown_conditions():
    puw = pytest.importorskip("pyunitwizard")
    limit = replace(rule, endpoint="transition_temperature", threshold="2 K")
    first = b.PropertyReading(
        source="one",
        form=parent,
        endpoint=limit.endpoint,
        assay=limit.assay,
        definition=limit.definition,
        conditions=conditions,
        value=puw.quantity(25, "degC"),
    )
    second = replace(first, source="two", form=form, value="300.15 K")
    comparison = b.compare_properties(
        parent,
        form,
        reference_reading=first,
        alternate_reading=second,
    )
    question = replace(brief, requirements=(limit,))
    result = d.assess_design(candidate, brief=question, evidence={"change": comparison})
    assert result.requirements[0].status == "satisfied"
    with pytest.raises(ValueError, match="temperature difference"):
        wrong = replace(limit, threshold=puw.quantity(2, "degC"))
        d.assess_design(
            candidate,
            brief=replace(brief, requirements=(wrong,)),
            evidence={"change": comparison},
        )
    unknown = replace(limit, conditions=replace(conditions, ph=None))
    result = d.assess_design(
        candidate,
        brief=replace(brief, requirements=(unknown,)),
        evidence={"change": comparison},
    )
    assert result.requirements[0].checks[0].issues == ("requirement_unknown_ph",)
