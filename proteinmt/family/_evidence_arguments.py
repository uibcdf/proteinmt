"""Validate the existing chain and reference axes before reviewing evidence."""

from collections.abc import Mapping, Set
from numbers import Integral

from argdigest import arg_digest

from proteinmt.family._coordinates import CoordinateRecord, CoordinateReview
from proteinmt.family._family_environment import FamilyEnvironment, _check_chain_axis
from proteinmt.variant import _require_text


def _environment(value, context):
    if not isinstance(value, FamilyEnvironment):
        raise TypeError("expected a FamilyEnvironment")
    seen = set()
    for p in value.placements:
        index = p.chain.chain_index
        if (
            isinstance(index, bool)
            or not isinstance(index, Integral)
            or index < 0
            or index in seen
        ):
            raise ValueError("expected a unique loaded chain index for each copy")
        seen.add(index)
        _check_chain_axis(p, value.reference_sequence)
    return value


@arg_digest.map(
    argument_digestion=False,
    environment={"kind": "proteinmt", "rules": [_environment]},
)
def deposit_request(environment, declaration, source, reference_start):
    _require_text("source", source)
    if reference_start is not None:
        if isinstance(reference_start, bool) or not isinstance(
            reference_start, Integral
        ):
            raise TypeError("reference_start must be an integer")
        if not 0 <= reference_start < len(environment.reference_sequence):
            raise ValueError("reference_start outside the reference sequence")
    if (
        not isinstance(declaration, Mapping)
        or declaration.get("schema") != "molsysmt.deposited_sequence@1"
    ):
        raise ValueError("expected MolSysMT deposited_sequence@1")
    chains = declaration.get("chains")
    if not isinstance(chains, Mapping) or declaration.get("status") != (
        "available" if chains else "unavailable"
    ):
        raise ValueError("inconsistent deposited chain inventory")
    labels = [p.chain_id for p in environment.placements if p.chain_id is not None]
    if len(set(labels)) != len(labels):
        raise ValueError("repeated loaded chain ID cannot select one declaration")
    return chains


def _records(value, context):
    if isinstance(value, (str, bytes, Mapping, Set)):
        raise TypeError("expected ordered CoordinateRecord inputs")
    records = tuple(value)
    if any(not isinstance(r, CoordinateRecord) for r in records):
        raise TypeError("expected CoordinateRecord inputs")
    return records


@arg_digest.map(
    argument_digestion=False,
    environment={"kind": "proteinmt", "rules": [_environment]},
    records={"kind": "proteinmt", "rules": [_records]},
)
def coordinate_request(environment, system_id, records):
    _require_text("system_id", system_id)
    return records


def _review(value, context):
    if not isinstance(value, CoordinateReview):
        raise TypeError("expected CoordinateReview")
    return value


@arg_digest.map(
    argument_digestion=False,
    before={"kind": "proteinmt", "rules": [_review]},
    after={"kind": "proteinmt", "rules": [_review]},
)
def correction_request(before, after):
    if (
        before.environment is not after.environment
        or before.system_id != after.system_id
    ):
        raise ValueError("corrections require the same projection and system revision")
