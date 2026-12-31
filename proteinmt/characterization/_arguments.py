"""Shared frame selection for region and residue reports."""

from numbers import Integral

from argdigest import arg_digest

from proteinmt.characterization._environment_series import EnvironmentSeries
from proteinmt.characterization._reports import EnvironmentReport


def _environment(value, context):
    if isinstance(value, EnvironmentReport):
        return EnvironmentSeries((value,), value.contact_threshold)
    if not isinstance(value, EnvironmentSeries):
        raise TypeError("expected an EnvironmentReport or EnvironmentSeries")
    return value


@arg_digest.map(
    argument_digestion=False,
    environment={"kind": "proteinmt", "rules": [_environment]},
)
def summary_request(environment):
    return environment


def _molecule_type(value, context):
    if value not in ("protein", "peptide"):
        raise ValueError("molecule_type must be 'protein' or 'peptide'")
    return value


def _index(value, context):
    if value is None:
        return None
    if isinstance(value, bool) or not isinstance(value, Integral):
        raise TypeError("supply one integer structure index")
    return int(value)


@arg_digest.map(
    argument_digestion=False,
    molecule_type={"kind": "proteinmt", "rules": [_molecule_type]},
    structure_index={"kind": "proteinmt", "rules": [_index]},
)
def frame_request(molecule_type, structure_index, structure_indices):
    """Preserve a series request even when it contains only one structure."""
    if structure_indices is not None:
        if structure_index is not None:
            raise ValueError("supply either structure_index or structure_indices")
        return None, structure_indices
    return 0 if structure_index is None else structure_index, None


def comparison_frames(molecule_type, structure_index, reference_structure_index):
    """Apply single-frame rules before combining requests on a shared system."""
    query, _ = frame_request(molecule_type, structure_index, None)
    reference, _ = frame_request(molecule_type, reference_structure_index, None)
    return query, reference
