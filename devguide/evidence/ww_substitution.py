"""Trace the experimental contrast for unglycosylated WW forms 5 and 5-F."""

import proteinmt as pmt
from devguide.evidence.pin_ww import STRUCTURE, load_2kcf

# Price et al. (2011), Table 1, with the full constructs in Table F of
# US8906681B2. Label 17 is absent from both sequences.
REFERENCE = pmt.variant.ProteinForm(
    "Price-2011:5",
    "KLPPGWEKRMSANGRVYYFNHITNASQFERPSG",
    "Pin WW, five-residue loop 1",
    "synthetic residues 6–39 excluding 17, C-terminal acid",
    "unglycosylated",
)
ALTERNATE = pmt.variant.ProteinForm(
    "Price-2011:5-F",
    "KLPPGWEKRMFANGRVYYFNHITNASQFERPSG",
    REFERENCE.background,
    REFERENCE.processing,
    REFERENCE.chemical_state,
)


def reported_ddg() -> pmt.biophysics.FoldingDDG:
    """Read the fitted C_F coefficient at the Table 2 baseline for group 5."""
    return pmt.biophysics.review_folding_ddg(
        REFERENCE,
        ALTERNATE,
        source="doi:10.1073/pnas.1105880108 Eq. 1, Table 2, C_F, type I beta-bulge",
        kind="measurement",
        states="folded and unfolded WW ensembles, variable-temperature CD fit",
        conditions="65 °C, 10 µM WW, 20 mM sodium phosphate, pH 7",
        process="folding",
        order="alternate_minus_reference",
        value="0.36 kcal/mol",
        uncertainty="0.06 kcal/mol",
        uncertainty_definition="standard error of the fitted coefficient",
    )


def main():
    import pyunitwizard as puw

    record = reported_ddg()
    review = pmt.biophysics.assess_folding_evidence(
        load_2kcf(),
        REFERENCE,
        structure_form=STRUCTURE,
        molecule_type="peptide",
        selection=[12, 13, 16, 30],
        structure_indices=[0, 1],
        folding_ddg=[record],
    )
    point = review.for_position(record.reference_position)
    (measurement,) = point.measured_ddg
    (copy,) = point.placements
    value = puw.get_value(measurement.value, to_unit="kJ/mol")
    error = puw.get_value(measurement.uncertainty, to_unit="kJ/mol")
    print("Price et al. (2011) | 5-F minus 5 |", measurement.conditions)
    print("Reported", measurement.reported_value, "±", measurement.reported_uncertainty)
    print(f"Folding ΔΔG {measurement.relation} {value:+.2f} ± {error:.2f} kJ/mol (SE)")
    print("Study label 16 | reference position", point.reference_position)
    print(
        "2KCF group",
        copy.group_index,
        copy.status,
        copy.site.group_name,
        copy.site.group_id,
    )
    print("Assignments in two models", dict(copy.site.environment.regions.counts))
    print("Energy records across the ensemble", len(review.folding_ddg))


if __name__ == "__main__":
    main()
