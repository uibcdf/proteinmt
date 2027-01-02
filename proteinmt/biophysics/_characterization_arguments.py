"""Check that supplied evidence belongs to the same reference and projection."""

from collections.abc import Mapping, Set

from argdigest import arg_digest

from proteinmt._sequence import _check_reference
from proteinmt.biophysics._exposure import ExposureReview
from proteinmt.biophysics._folding_review import FoldingReview
from proteinmt.biophysics._property_series import PropertySeries
from proteinmt.family import ConservationComparison, DepositReview, DomainArchitecture
from proteinmt.family._evidence_arguments import _environment
from proteinmt.family._family_environment import _check_projection_sequence


def _domains(value, context):
    if isinstance(value, (str, bytes, Mapping, Set)):
        raise TypeError("expected ordered domain architectures")
    reports = tuple(value)
    if any(not isinstance(r, DomainArchitecture) for r in reports):
        raise TypeError("expected DomainArchitecture records")
    ids = [a.match.match_id for report in reports for a in report.assessments]
    if len(set(ids)) != len(ids):
        raise ValueError("duplicate domain match ID")
    return reports


@arg_digest.map(
    argument_digestion=False,
    environment={"kind": "proteinmt", "rules": [_environment]},
    domains={"kind": "proteinmt", "rules": [_domains]},
)
def characterization_request(
    environment, form, domains, comparison, exposure, deposit, folding, properties
):
    _check_reference(form)
    _check_projection_sequence(form.sequence, environment)
    if len(environment.series.chemical_state_indices) > 1:
        raise ValueError("expected a projection of one chemical state")
    if any(report.subject != form for report in domains):
        raise ValueError("domain subject differs from the reference form")
    if comparison is not None:
        if not isinstance(comparison, ConservationComparison):
            raise TypeError("expected a ConservationComparison")
        if environment.family is None or (
            environment.family is not comparison.before
            and environment.family is not comparison.after
        ):
            raise ValueError("comparison requires the projected family profile")
    for report, kind in ((deposit, DepositReview), (folding, FoldingReview)):
        if report is not None:
            if not isinstance(report, kind):
                raise TypeError(f"expected {kind.__name__}")
            if report.environment is not environment:
                raise ValueError("expected the same molecular projection")
    if folding is not None and folding.reference != form:
        raise ValueError("folding reference differs from the reference form")
    if properties is not None:
        if not isinstance(properties, PropertySeries):
            raise TypeError("expected a PropertySeries")
        if properties.form != form:
            raise ValueError("property series differs from the reference form")
        if properties.exposure is not None:
            if exposure is None:
                exposure = properties.exposure
            elif properties.exposure is not exposure:
                raise ValueError("property series uses a different exposure review")
        if folding is not None and properties.structure_form is not None:
            structural = folding.structure_comparison
            if (
                structural is not None
                and properties.structure_form != structural.alternate
            ):
                raise ValueError("inconsistent structural forms")
    if exposure is not None:
        if not isinstance(exposure, ExposureReview):
            raise TypeError("expected an ExposureReview")
        if exposure.projection is not environment:
            raise ValueError("exposure requires the same molecular projection")
    return domains, exposure
