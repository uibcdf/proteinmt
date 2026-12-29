"""Trace illustrative family columns and folded fractions on two loaded models."""

from dataclasses import replace

from devguide.evidence.series_example import load_pdb_models
from proteinmt.biophysics import review_folded_fraction
from proteinmt.family import (
    AlignedRow,
    get_conservation_profile,
    project_family_environment,
)
from proteinmt.variant import ProteinForm, Reading, Readout


def illustrative_inputs(sequence):
    """Construct a counting control. The panel and readings are synthetic."""
    # Insert a column before position 2. A reference position can then
    # differ from both its alignment column and its deposited residue ID.
    aligned = sequence[:2] + "-" + sequence[2:]
    other = aligned[:5] + "A" + aligned[6:]
    sparse = other[:16] + "-" + other[17:]
    family = get_conservation_profile(
        (
            AlignedRow("reference", aligned, "s0"),
            AlignedRow("second", other, "s1"),
            AlignedRow("third", sparse, "s2"),
            AlignedRow("repeat", other, "s1"),
        ),
        reference="reference",
        count_by="sample",
    )
    reference = ProteinForm("demo.1", sequence, "demo", "intact", "state A")
    alternate = replace(reference, form_id="demo.2", sequence=other.replace("-", ""))
    endpoint = Readout("synthetic", "folded_fraction", "setting A", "fraction")
    change = review_folded_fraction(
        reference,
        alternate,
        readout=endpoint,
        reference_reading=Reading("demo-r", reference.form_id, endpoint, 0.9, None),
        alternate_reading=Reading("demo-a", alternate.form_id, endpoint, 0.3, None),
    )
    return family, change


def main():
    import molsysmt as msm

    models = load_pdb_models(get_missing_bonds=True)
    sequence = msm.convert(models, to_form="string:amino_acids_1")
    family, change = illustrative_inputs(sequence)
    result = project_family_environment(
        models,
        family,
        selection=[4, 1, 15],
        structure_indices=[1, 2],
        molecule_type="peptide",
        contact_threshold="4 angstroms",
        folding=[change],
    )
    print("Trp-Cage coordinates with a synthetic alignment and synthetic readings")
    print("Ordered by reference frequency with at least 2 samples and 60% coverage")
    print(
        "Group  Residue  Column  Observed  Reference frequency  Mode fraction  Mean SASA"
    )
    for site in result.ranked_residues(min_observed=2, min_coverage=0.6):
        col = site.column
        area = msm.pyunitwizard.get_value(site.environment.sasa.mean, to_unit="nm**2")
        print(
            f"{site.group_index:5d}  {site.group_name} {site.group_id:<4} {col.index:6d}  "
            f"{col.observed}/{col.requested}       {site.reference_frequency:19.3f}  "
            f"{col.most_frequent_fraction:13.3f}  {area:.4f} nm²"
        )
    complete = result.ranked_residues(min_observed=3, min_coverage=1)
    print("Groups with all three samples observed", [s.group_index for s in complete])
    site = result.for_group(4)
    print(f"Group {site.group_index} ({site.group_name} {site.group_id})")
    print("Neighbors in both models", site.environment.conserved_neighbors)
    print(
        "Contact with group 15 in model IDs",
        site.environment.for_neighbor(15).structure_ids,
    )
    (reading,) = site.folding
    print("Synthetic change in folded fraction", f"{reading.delta:+.2f}")
    print("Crossed below the illustrative 0.5 floor", reading.crosses_below(0.5))


if __name__ == "__main__":
    main()
