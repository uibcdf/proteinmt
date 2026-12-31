"""Independent numbering and coordinate witnesses on the two original 1TCD copies."""

from pathlib import Path

import proteinmt as pmt
from devguide.evidence.region_example import verified_source
from devguide.evidence.tim_family import REFERENCE, panel_rows

PDB = "6a67597ad4d07d36fad72c7059a80b2297dc1218291b06261cae1f072e3c204d"
BCIF = "6f15f9412a97e38ffb01e0aec8ffa6016ac5d1ddf50042e0129583caf65be125"
SYSTEM_ID = f"1TCD PDB sha256 {PDB} / frame 0 / inferred bonds"


def original():
    """Load the coordinate document and read the independent BinaryCIF declaration."""
    import molsysmt as msm

    coordinate_path = verified_source("TcTIM", "1tcd.pdb", PDB)
    declaration = msm.topology.get_deposited_sequence(
        verified_source("TcTIM", "1tcd.bcif.gz", BCIF)
    )
    # Use SEQRES from the PDB to set the construct axis independently of the scheme.
    pdb = msm.topology.get_deposited_sequence(coordinate_path)
    if pdb["chains"]["A"] != pdb["chains"]["B"]:
        raise ValueError("unexpected SEQRES declarations")
    names = "".join(row["name"].title() for row in pdb["chains"]["A"])
    sequence = msm.convert("amino_acids_3:" + names, to_form="string:amino_acids_1")
    system = msm.convert(
        coordinate_path,
        to_form="molsysmt.MolSys",
        structure_indices=[0],
        get_missing_bonds=True,
    )
    profile = pmt.family.get_conservation_profile(
        panel_rows(), reference=REFERENCE, count_by="sample"
    )
    return system, sequence, profile, declaration


def project(system, sequence, profile, selection):
    """The family row starts at residue 7, four positions into the declared construct."""
    return pmt.family.project_family_environment(
        system,
        profile,
        reference_sequence=sequence,
        family_start=4,
        selection=selection,
    )


def witnesses():
    """Five fixed author records independent of the alignment under review."""
    path = verified_source("TcTIM", "1tcd.pdb", PDB)
    lines = Path(path).read_text(encoding="ascii").splitlines()
    result = []
    for chain, i, g, line in (
        (0, 0, None, "REMARK 465     SER A     3"),
        (0, 1, 0, "ATOM      2  CA  LYS A   4"),
        (0, 6, 5, "ATOM     42  CA  ALA A   9"),
        (1, 0, 248, "ATOM   1909  CA  SER B   3"),
        (1, 6, 254, "ATOM   1955  CA  ALA B   9"),
    ):
        if sum(s.startswith(line + " ") for s in lines) != 1:
            raise ValueError("missing or repeated 1TCD witness")
        result.append(
            pmt.family.CoordinateRecord(
                system_id=SYSTEM_ID,
                source="1TCD PDB " + line,
                structure_index=0,
                chain_index=chain,
                reference_position=i,
                group_index=g,
                origin="unavailable" if g is None else "observed",
            )
        )
    return tuple(result)
