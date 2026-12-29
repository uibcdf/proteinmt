"""Read a measured contrast between two forms of Pin WW with the same letters."""

from pathlib import Path

import proteinmt as pmt
from devguide.evidence.region_example import verified_path

PDB_PATH = Path(__file__).with_name("2kcf.pdb.gz")
PDB_SHA256 = "6cc5f68bf5094648e73e42083bdf22cdd8a8bf4be2c3528eb4b720d1e7b47bbe"

# Price et al., supporting Table S1. The residue labels run from 6 to 39.
SEQUENCE = "KLPPGWEKRMSRSSGRVYYFNHITNASQFERPSG"
REFERENCE = pmt.variant.ProteinForm(
    "Price-2010:Pin-WW",
    SEQUENCE,
    "Pin WW, Table S1",
    "synthetic 6–39, free amino and carboxyl termini",
    "unglycosylated",
)
ALTERNATE = pmt.variant.ProteinForm(
    "Price-2010:30g",
    SEQUENCE,
    REFERENCE.background,
    REFERENCE.processing,
    "one N-linked GlcNAc on Asn30",
)
STRUCTURE = pmt.variant.ProteinForm(
    "PDB:2KCF:A",
    "GSKLPPGWEKRMSRSSGRVYYFNHITNASQWERPSG",
    "Pin1 WW, 2KCF chain A",
    "GS expression tag before 6–39",
    "apo, no glycan modeled",
)
CONDITIONS = "55 °C, 20 mM sodium phosphate, pH 7, variable-temperature CD, Fig. S42"
STATES = "folded and unfolded ensembles in the two-state CD fit"


def load_2kcf():
    """Load the archived NMR ensemble through MolSysMT."""
    import molsysmt as msm

    return msm.convert(verified_path(PDB_PATH, PDB_SHA256), get_missing_bonds=True)


def reported_ddg() -> pmt.biophysics.FoldingDDG:
    """Read the measured difference in Table 2, preserving its printed precision."""
    return pmt.biophysics.review_folding_ddg(
        REFERENCE,
        ALTERNATE,
        source="doi:10.1021/ja106896t Table 2, Pin WW and 30g, measured",
        kind="measurement",
        states=STATES,
        conditions=CONDITIONS,
        process="folding",
        order="alternate_minus_reference",
        value="-0.12 kcal/mol",
        uncertainty="0.07 kcal/mol",
        uncertainty_definition="standard error",
    )


def main():
    import pyunitwizard as puw

    record = reported_ddg()
    report = pmt.biophysics.assess_folding_evidence(
        load_2kcf(),
        REFERENCE,
        structure_form=STRUCTURE,
        molecule_type="peptide",
        selection=[26, 30],
        structure_indices=[0, 1],
        folding_ddg=[record],
    )
    print("Price et al. (2010) | 30g minus Pin WW |", record.conditions)
    print("Reported", record.reported_value, "±", record.reported_uncertainty)
    change = puw.get_value(record.form_value, to_unit="kJ/mol")
    error = puw.get_value(record.uncertainty, to_unit="kJ/mol")
    print(f"Whole forms {record.form_relation} {change:.2f} ± {error:.2f} kJ/mol (SE)")
    print("Single-substitution limits", record.issues)
    for site in report.environment.rows:
        print(
            "2KCF group", site.group_index, site.group_name, site.group_id, site.status
        )
    print("Energy records across the ensemble", len(report.folding_ddg))


if __name__ == "__main__":
    main()
