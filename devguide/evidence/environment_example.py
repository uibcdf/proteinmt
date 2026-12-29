"""Compare exposure and spatial neighbors along a helix and in two models."""

from devguide.evidence.region_example import load_181l, load_partial_181l
from devguide.evidence.series_example import load_pdb_models
from proteinmt.characterization import (
    compare_residue_environments,
    get_residue_environment,
)


def _area(row):
    from molsysmt import pyunitwizard as puw

    if row.sasa is None:
        return row.sasa_issue
    return f"{puw.get_value(row.sasa, to_unit='nm**2'):.4f} nm²"


def _show_neighbors(row):
    if row.neighbors is None:
        print("  Neighborhood unavailable", row.contact_issue)
        return
    print("  Neighbors of group", row.group_index)
    by_relation = {}
    for neighbor in row.neighbors:
        by_relation.setdefault(neighbor.relation, []).append(neighbor.group_index)
    for relation, groups in by_relation.items():
        print("   ", relation, groups)


def main():
    from molsysmt import pyunitwizard as puw

    cutoff = "4 angstroms"
    system = load_181l()
    result = get_residue_environment(
        system, selection=[9, 4, 9, 301], contact_threshold=cutoff
    )
    print(
        "Cartesian contacts at or below",
        result.contact_threshold,
        "using all supplied atoms",
    )
    print(
        "181L",
        result.context.n_atoms,
        "atoms including",
        result.context.n_waters,
        "waters",
    )
    print("Requested groups", [row.group_index for row in result.rows])
    (helix,) = result.profiles
    print("Group  Residue  Assignment  SASA on supplied atoms")
    for row in helix:
        marker = "*" if row.group_index in row.region.overlap else " "
        print(
            f"{marker} {row.group_index:3d}  {row.group_name} {row.group_id}"
            f"       {row.assignment}       {_area(row)}"
        )
    print("* requested in this region")
    _show_neighbors(result.rows[0])
    _show_neighbors(result.rows[1])
    water = result.rows[-1]
    print("Water", water.group_index, _area(water))

    limited = get_residue_environment(
        load_partial_181l(), selection=[4], contact_threshold=cutoff
    )
    (row,) = limited.rows
    print("181L PDB group 4", row.assignment, _area(row), row.region_issue)
    _show_neighbors(row)

    models = load_pdb_models(get_missing_bonds=True)
    comparison = compare_residue_environments(
        models,
        models,
        selection=[4],
        structure_index=2,
        reference_structure_index=1,
        molecule_type="peptide",
        contact_threshold=cutoff,
        with_distances=True,
    )
    (change,) = comparison.rows
    for frame, row in (
        (comparison.regions.reference, change.reference),
        (comparison.regions.query, change.query),
    ):
        print(
            "1L2Y model",
            frame.structure_id,
            "group",
            row.group_index,
            row.assignment,
            row.region.groups,
            _area(row),
        )
        _show_neighbors(row)
    print("Model 3 compared with model 2", change.counts)
    delta = puw.get_value(change.delta_sasa, to_unit="nm**2")
    print(f"Change in accessible area {delta:+.4f} nm²")
    for contact in change.contacts:
        if contact.status in ("gained", "lost"):
            before = puw.get_value(contact.reference_distance, to_unit="nm")
            after = puw.get_value(contact.query_distance, to_unit="nm")
            print(
                contact.status,
                "contact with group",
                contact.query_group_index,
                f"({before:.4f} to {after:.4f} nm)",
            )


if __name__ == "__main__":
    main()
