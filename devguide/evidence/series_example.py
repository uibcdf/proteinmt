"""Inspect regions, recurrent contacts and exposure in two miniproteins."""

from devguide.evidence.region_example import load_fixture
from proteinmt.characterization import get_residue_environment, get_structural_regions

_SOURCES = {
    "Trp-Cage": (
        "1l2y.h5msm",
        "6e122c3200031b365c31805c19e3a3e08e8e17452ee2e58ebd6912970408e896",
    ),
    "chicken villin HP35": (
        "traj_chicken_villin_HP35_solvated.h5",
        "701372a9749186302717c0c85027e6177bebdeb43a09620f43b930f692898959",
    ),
}


def load_example(name):
    return load_fixture(name, *_SOURCES[name])


def load_pdb_models(*, get_missing_bonds):
    return load_fixture(
        "Trp-Cage",
        "1l2y.pdb",
        "5d1bbb545a312dfff1ae1e64b6d8addecb2f561ddc4011aeb5bee9d1dfcd4438",
        get_missing_bonds=get_missing_bonds,
    )


def main():
    from molsysmt import pyunitwizard as puw

    for name, groups in (("Trp-Cage", [4, 1]), ("chicken villin HP35", [7, 4])):
        series = get_residue_environment(
            load_example(name),
            selection=groups,
            structure_indices="all",
            molecule_type="peptide",
            contact_threshold="4 angstroms",
        )
        print(name, "  structures", len(series.frames))
        for group in groups:
            environment = series.for_group(group)
            profile = environment.regions
            print(
                f"Group {group}  supported {profile.observed}/{profile.requested}"
                f"  classes {profile.counts}  bounded {profile.bounded}"
            )
            for extent in profile.extents:
                print(
                    f"  {extent.assignment}  groups {extent.groups}  "
                    f"{len(extent.structure_indices)}/{profile.bounded}"
                )
            mean = puw.get_value(environment.sasa.mean, to_unit="nm**2")
            std = puw.get_value(environment.sasa.std, to_unit="nm**2")
            print(f"  SASA mean {mean:.5f} nm²  standard deviation {std:.5f} nm²")
            print(
                "  Neighbors within 4 Å in all",
                len(environment.contact_structure_indices),
                "structures",
                environment.conserved_neighbors,
            )
            print("  Distinct neighborhoods", len(environment.neighborhoods))
            for contact in environment.contacts:
                if contact.fraction < 1:
                    print(
                        f"  Neighbor {contact.group_index}  "
                        f"{len(contact.structure_indices)}/{contact.evaluated}  "
                        f"structure indices {contact.structure_indices}"
                    )

    models = get_structural_regions(
        load_pdb_models(get_missing_bonds=True),
        selection=[4],
        structure_indices=[2, 0, 2],
        molecule_type="peptide",
    )
    print("1L2Y PDB indices", models.structure_indices, "IDs", models.structure_ids)
    for extent in models.for_group(4).extents:
        print("  Model IDs", extent.structure_ids, "groups", extent.groups)


if __name__ == "__main__":
    main()
