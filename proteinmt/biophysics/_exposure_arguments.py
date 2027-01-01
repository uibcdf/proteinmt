"""Validate the source of exposure readings and their reference scale."""

from collections.abc import Mapping

from argdigest import arg_digest

from proteinmt._measurements import _scalar_quantity
from proteinmt._providers import quantities
from proteinmt.characterization import EnvironmentReport, EnvironmentSeries
from proteinmt.family import CoordinateReview, FamilyEnvironment
from proteinmt.family._evidence_arguments import _environment
from proteinmt.variant import _require_text


def _source(value, context):
    if isinstance(value, FamilyEnvironment):
        return _environment(value, context)
    if not isinstance(value, (EnvironmentReport, EnvironmentSeries, CoordinateReview)):
        raise TypeError("expected an environment or coordinate review")
    return value


def _areas(value, context):
    if value is None:
        return {}
    if not isinstance(value, Mapping) or not value:
        raise TypeError("expected a nonempty mapping of group names to areas")
    puw = quantities()
    checked = {}
    for name, area in value.items():
        _require_text("group name", name)
        checked[name] = _scalar_quantity(area, "nm**2", "reference area")
        if puw.get_value(checked[name], to_unit="nm**2") <= 0:
            raise ValueError("reference areas must be positive")
    return checked


@arg_digest.map(
    argument_digestion=False,
    environment={"kind": "proteinmt", "rules": [_source]},
    reference_areas={"kind": "proteinmt", "rules": [_areas]},
)
def exposure_request(environment, reference_areas, source, observed_only):
    if type(observed_only) is not bool:
        raise TypeError("observed_only must be a bool")
    if observed_only and not isinstance(environment, CoordinateReview):
        raise ValueError("observed_only requires a CoordinateReview")
    if reference_areas:
        _require_text("reference area source", source)
    elif source is not None:
        raise ValueError("source requires reference areas")
    return reference_areas


def _review(value, context):
    from proteinmt.biophysics._exposure import ExposureReview

    if not isinstance(value, ExposureReview):
        raise TypeError("expected an ExposureReview")
    return value


@arg_digest.map(
    argument_digestion=False,
    review={"kind": "proteinmt", "rules": [_review]},
)
def exposure_pair(
    review,
    structure_index,
    reference_structure_index,
    chain_index,
    reference_chain_index,
):
    if (chain_index is None) != (reference_chain_index is None):
        raise ValueError("specify both chain indices or neither")
    cross_copy = chain_index != reference_chain_index
    if cross_copy and review.projection is None:
        raise ValueError("a comparison across copies needs a molecular projection")
    query = review.for_structure(structure_index)
    reference = review.for_structure(reference_structure_index)
    if query.chemical_state_index != reference.chemical_state_index:
        raise ValueError("select two structures in the same chemical state")
    if chain_index is not None:
        query = query.for_chain(chain_index)
        reference = reference.for_chain(reference_chain_index)
    return query, reference, cross_copy
