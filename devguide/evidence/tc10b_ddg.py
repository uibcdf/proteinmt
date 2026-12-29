"""Trace the equilibrium estimate reported for TC10b by Barua et al. (2008)."""

import proteinmt as pmt
from devguide.evidence.tc10b_phi import SEQUENCE, STRUCTURE, load_2jof

# The study and the deposited structure have separate identities, as does
# the kinetic study. The sequence is shared across the reference records.
REFERENCE = pmt.variant.ProteinForm("Barua-2008:TC10b", SEQUENCE, "TC10b", None, None)
ALTERNATE = pmt.variant.ProteinForm(
    "Barua-2008:TC10b-S14A", "DAYAQWLKDGGPSAGRPPPS", "TC10b", None, None
)


def reported_ddg() -> pmt.biophysics.FoldingDDG:
    """Read the 280 K value and its printed ± term from the discussion."""
    return pmt.biophysics.review_folding_ddg(
        REFERENCE,
        ALTERNATE,
        source="doi:10.1093/protein/gzm082 Discussion, TC10b S14A, 280 K",
        kind="measurement",
        states="folded Trp-cage and unfolded ensemble, cage-based estimate",
        conditions="280 K, aqueous, pH 7",
        process="folding",
        order="alternate_minus_reference",
        value="8.4 kJ/mol",
        uncertainty="0.4 kJ/mol",
        uncertainty_definition=None,
    )


def main():
    report = pmt.biophysics.assess_folding_evidence(
        load_2jof(),
        REFERENCE,
        structure_form=STRUCTURE,
        molecule_type="peptide",
        selection=[13, 14],
        structure_indices=[0, 1],
        folding_ddg=[reported_ddg()],
    )
    print("TC10b | Barua et al. (2008) | PDB 2JOF | 280 K")
    for site in report.environment.rows:
        print(f"Group {site.group_index}  {site.group_name} {site.group_id}")
        if site.status != "identical":
            print("  Unresolved correspondence", site.status)
        elif not site.folding_ddg:
            print("  No ΔΔG in this excerpt")
        for record in site.folding_ddg:
            print(
                "  Reported ΔΔG",
                record.reported_value,
                "±",
                record.reported_uncertainty,
            )
            print("  Limits on attribution", ", ".join(record.issues))


if __name__ == "__main__":
    main()
