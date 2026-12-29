"""Review two loaded proteins and compare the two copies of 1TCD."""

from hashlib import sha256
from pathlib import Path

from proteinmt.characterization import (
    PositionEvidence,
    compare_assignments,
    get_structural_regions,
)

DIGEST = "93117e88e3820099800e8fa3ed74b7916d0c15c923f29d2d7867bae49eef03d4"
DIGEST_181L = "20f84618ad0a08532eda48de1dec796984dcb552f1466004ef6b6193e3d3e4aa"


def verified_path(source, digest):
    """Check a local study input before passing its path to MolSysMT."""
    source = Path(source)
    if sha256(source.read_bytes()).hexdigest() != digest:
        raise ValueError(f"different {source.name} fixture")
    return str(source)


def verified_source(system, filename, digest):
    """Check the exact input used by a checkout control."""
    import molsysmt as msm

    return verified_path(msm.systems[system][filename], digest)


def load_fixture(system, filename, digest, **options):
    import molsysmt as msm

    return msm.convert(verified_source(system, filename, digest), **options)


def load_181l():
    return load_fixture(
        "T4 lysozyme L99A", "181l.h5msm", DIGEST_181L, structure_indices=[0]
    )


def load_capped_model():
    return load_fixture(
        "T4 lysozyme L99A",
        "t4_lysozyme_L99A.h5msm",
        "aa27b48aaa3a7e8e9db797232db574193473e461765ad24a573fbaf2c4553c2a",
        structure_indices=[0],
    )


def load_partial_181l():
    return load_fixture(
        "T4 lysozyme L99A",
        "181l.pdb",
        "77018feaaa65bb22dea47c784e8c059b0ccc09cd6dc7442b79cce83f3170985f",
        structure_indices=[0],
        get_missing_bonds=False,
    )


def load_1tcd():
    """Keep the original copy axes for the explicit-path control."""
    import molsysmt as msm

    molsys = load_fixture("TcTIM", "1tcd.h5msm", DIGEST, structure_indices=[0])
    copies = tuple(
        tuple(msm.select(molsys, element="group", selection=f"molecule_index=={i}"))
        for i in (0, 1)
    )
    return molsys, copies


def _show(name, report):
    print(name, "frame", report.structure_index, report.scheme)
    print("Backbone evidence", report.backbone.method)
    for chain in report.backbone.unassessed:
        print("Unassessed chain", chain.chain_index, chain.reason)
    print("Requested groups", [p.group_index for p in report.requested_positions])
    for region in report.regions:
        print(
            f"Copy {region.molecule_index}  chain {region.chain_index}  "
            f"{region.assignment} {region.groups}  selected {region.overlap}"
        )
        for side, end in (("Left", region.left), ("Right", region.right)):
            detail = f"  {end.group_index}" if end.group_index is not None else ""
            if end.assignment is not None:
                detail += f" {end.assignment}"
            print(f"  {side}  {end.reason}{detail}")


def main():
    import molsysmt as msm

    single = get_structural_regions(load_181l(), selection=[9, 4, 9, 0, 161])
    _show("181L", single)

    molsys, copies = load_1tcd()
    report = get_structural_regions(molsys, selection=[7, 5, 7, 1, 254, 256])
    _show("1TCD", report)
    if tuple(path.groups for path in report.backbone.paths) != copies:
        raise ValueError("expected both complete 1TCD copy axes")
    mapping = msm.topology.get_invariant_sequence_pairs(
        molsys, molsys, selection=copies[0], reference_selection=copies[1]
    )
    comparison = compare_assignments(report, PositionEvidence.from_report(mapping))
    print("Full copy correspondence", comparison.positions.status)
    if comparison.positions.status != "evaluated":
        print("Assignment comparison unavailable", comparison.positions.stop_reason)
        return
    print("Matching assignments", len(comparison.matching))
    print("Different assignments", len(comparison.differing))
    print("Pairs missing an assignment", len(comparison.unassigned))
    print("Unpaired groups in copy 0", comparison.unpaired_query)
    print("Unpaired groups in copy 1", comparison.unpaired_reference)


if __name__ == "__main__":
    main()
