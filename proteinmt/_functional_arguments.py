"""Validate a joint review before associating any claim with a position."""

from collections.abc import Mapping, Set

from argdigest import arg_digest

from proteinmt._sequence import _check_form_ids
from proteinmt.biophysics import (
    ProfileComparison,
    ProfileProjection,
    ProteinCharacterization,
)
from proteinmt.family._intervals import _check_projection
from proteinmt.function import FunctionalAssessment
from proteinmt.variant import _require_text


def _protein(value, context):
    if not isinstance(value, ProteinCharacterization):
        raise TypeError("expected a ProteinCharacterization")
    return value


def _assessments(value, context):
    if isinstance(value, (str, bytes, Mapping, Set)):
        raise TypeError("expected ordered functional assessments")
    results = tuple(value)
    if not all(isinstance(item, FunctionalAssessment) for item in results):
        raise TypeError("expected FunctionalAssessment records")
    if len({a.hypothesis for a in results}) != len(results):
        raise ValueError("duplicate functional hypothesis")
    return results


@arg_digest.map(
    argument_digestion=False,
    protein={"kind": "proteinmt", "rules": [_protein]},
    assessments={"kind": "proteinmt", "rules": [_assessments]},
)
def context_request(protein, assessments, profiles):
    observations = {}
    forms = [protein.form]
    if assessments:
        _check_projection(protein.form, protein.environment)
    for assessment in assessments:
        if assessment.subject != protein.form:
            raise ValueError("functional subject differs from the characterized form")
        forms.append(assessment.hypothesis.source)
        for row in assessment.rows:
            evidence = row.evidence
            forms.append(evidence.hypothesis.source)
            if observations.setdefault(evidence.evidence_id, evidence) != evidence:
                raise ValueError("inconsistent original evidence ID")
    _check_form_ids(forms)
    if profiles is None:
        return assessments, {}
    if not isinstance(profiles, Mapping):
        raise TypeError("expected a mapping of profile IDs to projections")
    for name, projection in profiles.items():
        _require_text("profile ID", name)
        if not isinstance(projection, ProfileProjection):
            raise TypeError("expected a ProfileProjection")
        if projection.environment is not protein.environment:
            raise ValueError("profile requires the same molecular projection")
        if (
            isinstance(projection.source, ProfileComparison)
            and projection.source.reference.reference != protein.form
        ):
            raise ValueError("labelled profile uses a different reference form")
    return assessments, dict(profiles)
