"""Trace two published folding Φ measurements to TC10b in PDB 2JOF."""

from pathlib import Path

from devguide.evidence.region_example import verified_path
from proteinmt.biophysics import PhiObservation, assess_folding_evidence
from proteinmt.variant import ProteinForm

PDB_PATH = Path(__file__).with_name("2jof.pdb.gz")
PDB_SHA256 = "2c0e07c5da1139888ca4d2ea4b5bd6fdf5f2be457dee05cb6e998fbde6de57ad"
SEQUENCE = "DAYAQWLKDGGPSSGRPPPS"
REFERENCE = ProteinForm("Culik-2011:TC10b", SEQUENCE, "TC10b", None, None)
STRUCTURE = ProteinForm("PDB:2JOF:A", SEQUENCE, "TC10b", None, None)


def load_2jof():
    """Load the deposited NMR models without remote retrieval."""
    import molsysmt as msm

    return msm.convert(verified_path(PDB_PATH, PDB_SHA256), get_missing_bonds=True)


def tc10b_observations() -> tuple[PhiObservation, ...]:
    """Culik et al. (2011), folding-rate analysis accompanying Figure 4.

    Keep the printed uncertainties and reciprocal times verbatim as data.
    The source discusses isotope labeling separately. The sequence alone
    cannot establish matching chemistry in all preparations.
    """
    entries = (
        (
            "R16K",
            "DAYAQWLKDGGPSSGKPPPS",
            0.10,
            "±0.15",
            "Fig. 4 and Fig. S4. Reported folding rates for TC10b and R16K "
            "are (1.6 ± 0.3 μs)^−1 and (1.9 ± 0.4 μs)^−1, respectively.",
        ),
        (
            "P19A",
            "DAYAQWLKDGGPSSGRPPAS",
            0.0,
            "±0.1",
            "Fig. S5. The authors describe the reported Φ as approximately zero.",
        ),
    )
    return tuple(
        PhiObservation(
            source=f"doi:10.1002/anie.201104085 TC10b {label}",
            reference=REFERENCE,
            alternate=ProteinForm(f"Culik-2011:{label}", sequence, "TC10b", None, None),
            kind="measurement",
            assay="IR temperature-jump relaxation and CD thermal unfolding",
            conditions="25 °C, 50 mM phosphate in D2O, pH* 7",
            kinetic_model="two-state analysis of cage folding",
            definition="reported folding Φ for the indicated TC10b comparison",
            value=value,
            uncertainty=uncertainty,
            source_details=details,
        )
        for label, sequence, value, uncertainty, details in entries
    )


def main():
    report = assess_folding_evidence(
        load_2jof(),
        REFERENCE,
        structure_form=STRUCTURE,
        molecule_type="peptide",
        selection=[15, 18, 19],
        structure_indices=[0, 1],
        phi=tc10b_observations(),
    )
    print("TC10b | Culik et al. (2011) | PDB 2JOF | 25 °C")
    for site in report.environment.rows:
        print(f"Group {site.group_index}  {site.group_name} {site.group_id}")
        point = report.for_group(site.group_index)
        if point is None:
            print("  Unresolved correspondence", site.status)
        elif not point.phi:
            print("  No Φ in this excerpt")
        else:
            for row in point.phi:
                print(" ", row.alternate.form_id, "Φ", row.value, row.uncertainty)
                print("  Limits on attribution", ", ".join(row.issues))


if __name__ == "__main__":
    main()
