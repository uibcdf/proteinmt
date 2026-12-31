"""Trace a ModelMT deposit and a crystal to the same TIM alignment column."""

from dataclasses import dataclass
from hashlib import sha256
from pathlib import Path

import proteinmt as pmt
from devguide.evidence.region_example import load_1tcd, verified_path
from devguide.evidence.tim_family import REFERENCE, panel_rows

SEQUENCE_DIGEST = "2e5af1eb3fc46a4ac6e87af773efae26439c3bd03d196bb2e997f50f31d9b7ce"
RESULT_ID = "modelmt.alphafold-db@1:sha256:f1ee95c1252609c1f2323b0ca59c2cd7366d22887ecaa4ce3b595a4a7a33bd87"


@dataclass(frozen=True)
class ModelContext:
    result_id: str
    entry_scores: tuple[float, float]
    axes: tuple[str, str]
    model: pmt.family.FamilyEnvironment
    crystal: pmt.family.FamilyEnvironment
    _errors: object

    def pae(self, *, aligned_on, predicted_position):
        """Use group indices of the selected model, never those of the crystal."""
        pair = tuple(self.model.for_group(i) for i in (aligned_on, predicted_position))
        if any(site.status != "identical" for site in pair):
            return None
        row, column = (site.reference_position for site in pair)
        return self._errors[row, column]


def read_deposit(root):
    """Reopen the original files offline and use the existing molecular providers."""
    import modelmt.experimental as mmt
    import molsysmt as msm
    import pyunitwizard as puw

    root = Path(root)
    deposit = mmt.open_alphafold_deposit(root)
    if deposit.result_id != RESULT_ID:
        raise ValueError("different ModelMT deposit")
    cif = "AF-P52270-F1-model_v6.cif"
    digest = deposit.to_dict()["sha256"][cif]
    system = msm.convert(verified_path(root / cif, digest))
    verified_path(root / cif, digest)
    groups = msm.select(system, element="group", selection="group_type=='amino acid'")
    sequence = msm.convert(system, to_form="string:amino_acids_1", group_indices=groups)
    if (
        deposit.entry_id != "AF-P52270-F1"
        or deposit.revision != 6
        or (deposit.sequence_start, deposit.sequence_end) != (1, len(sequence))
        or sha256(sequence.encode("ascii")).hexdigest() != SEQUENCE_DIGEST
        or deposit.pae_axes != ("aligned_on", "predicted_position")
    ):
        raise ValueError("unexpected deposited reference or axis")
    errors = deposit.get_pae()
    if not puw.check(errors, unit="angstrom", shape=(len(sequence), len(sequence))):
        raise ValueError("unexpected PAE dimensions")
    family = pmt.family.get_conservation_profile(panel_rows(), reference=REFERENCE)
    crystal, _ = load_1tcd()

    def project(loaded, selection):
        return pmt.family.project_family_environment(
            loaded,
            family,
            reference_sequence=sequence,
            family_start=6,
            selection=selection,
        )

    model_map = project(system, [0, 4, 8, 250])
    crystal_map = project(crystal, [0, 5, 249, 254])
    return ModelContext(
        deposit.result_id,
        (deposit.entry_plddt, deposit.modelcif_plddt),
        deposit.pae_axes,
        model_map,
        crystal_map,
        errors,
    )
