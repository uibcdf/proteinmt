"""Review two domain annotations on the deposited and represented parts of 5IP4."""

import json
from hashlib import sha256
from importlib.resources import files
from pathlib import Path

from devguide.evidence.region_example import verified_path
from proteinmt.family import (
    DomainMatch,
    assess_domain_architecture,
    project_family_environment,
)
from proteinmt.variant import ProteinForm

UNIPROT_DIGEST = "b433176950c45f509cb10813dc0d9a45c478992beaf82c0bd480ea465d5fcbda"
PFAM_DIGEST = "f75612c4ddf1e401ca5ba6c990220299efe54018537e1223e8d5cd2f5ef06f2f"
PDB_DIGEST = "21d3a0e37d097b2dbacf6cf7d9ca0f8e6d2ce9c5896a829a92c15b672349f0b1"


def _excerpt(name, digest):
    path = verified_path(Path(__file__).with_name(name), digest)
    return json.loads(Path(path).read_text(encoding="utf-8"))


def dcx_intervals():
    """Keep the original match sets separate on the same UniProt sequence."""
    entry = _excerpt("dcx_uniprot.json", UNIPROT_DIGEST)
    pfam = _excerpt("dcx_pfam.json", PFAM_DIGEST)
    sequence = entry["sequence"]
    if (
        pfam["accession"] != entry["accession"]
        or pfam["length"] != len(sequence)
        or pfam["sequence_sha256"] != sha256(sequence.encode("ascii")).hexdigest()
    ):
        raise ValueError("different reference sequences for the two DCX annotations")
    full = ProteinForm(
        f"{entry['accession']}.{entry['sequence_version']}", sequence, None, None, None
    )
    (rule,) = entry["domain_evidence"]
    uniprot = []
    for domain in entry["domains"]:
        interval = domain["location"]["sequence"]
        uniprot.append(
            DomainMatch(
                domain["description"],
                f"{rule['source']}:{rule['id']} / UniProt {entry['entry_version']}",
                full,
                interval["start"] - 1,
                interval["end"],
            )
        )
    family = pfam["family_id"]
    signatures = []
    for i, location in enumerate(pfam["entry_protein_locations"], start=1):
        (interval,) = location["fragments"]
        signatures.append(
            DomainMatch(
                f"{family} match {i}",
                f"{family} / InterPro {pfam['interpro_version']}",
                full,
                interval["start"] - 1,
                interval["end"],
            )
        )
    return full, tuple(uniprot), tuple(signatures)


def load_5ip4():
    """Load the local crystal structure and the common SEQRES declaration of D and E."""
    import molsysmt as msm

    path = verified_path(files("molsysmt.data.pdb").joinpath("5ip4.pdb"), PDB_DIGEST)
    chains = msm.topology.get_deposited_sequence(path)["chains"]
    if chains["D"] != chains["E"]:
        raise ValueError("different deposited sequences for 5IP4 D and E")
    names = "".join(row["name"].title() for row in chains["D"])
    sequence = msm.convert("amino_acids_3:" + names, to_form="string:amino_acids_1")
    construct = ProteinForm("5IP4.D/E.SEQRES", sequence, None, None, None)
    system = msm.convert(
        path, to_form="molsysmt.MolSys", structure_indices=[0], get_missing_bonds=True
    )
    copies = tuple(
        tuple(
            msm.select(
                system,
                element="group",
                selection=f"molecule_type=='protein' and chain_id=='{chain}'",
            )
        )
        for chain in ("D", "E")
    )
    return system, construct, copies


def main():
    full, uniprot, pfam = dcx_intervals()
    system, construct, (d, e) = load_5ip4()
    projection = project_family_environment(
        system, None, reference_sequence=construct.sequence, selection=[d[0], e[0]]
    )
    print("5IP4  source", full.form_id, "deposited length", len(construct.sequence))
    print(
        "Match   Source interval   Subject identities   Represented D   Represented E"
    )
    for matches in (uniprot, pfam):
        report = assess_domain_architecture(construct, matches)
        left = report.for_chain(projection, projection.for_group(d[0]).chain_index)
        right = report.for_chain(projection, projection.for_group(e[0]).chain_index)
        for a, b in zip(left, right, strict=True):
            print(
                a.assessment.match.match_id,
                a.interval_length,
                a.subject_count,
                a.represented_count,
                b.represented_count,
            )


if __name__ == "__main__":
    main()
