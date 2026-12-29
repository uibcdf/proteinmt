"""Trace selected native exchange measurements from Neidigh et al. on 1L2Y."""

from devguide.evidence.series_example import load_pdb_models
from proteinmt.biophysics import (
    ExchangeMeasurement,
    Protection,
    assess_folding_evidence,
)
from proteinmt.variant import ProteinForm


def tc5b_observations() -> tuple[Protection, ...]:
    """Individual PF exponents from doi:10.1038/nsb798, p. 426.

    Table 1 numbers this construct from 20 to 39. BMRB 5292 supplies
    the construct sequence and atom labels. The multi-site summary has
    no per-proton uncertainty and is excluded from these individual rows.
    """
    import pyunitwizard as puw

    form = ProteinForm("TC5b", "NLYIQWLKDGGPSSGRPPPS", "TC5b", None, None)
    # The two labels are specific to the paper and its deposit.
    assignments = {
        "Trp25 Hε1": (25, "W", "HE1"),
        "Leu26 HN": (26, "L", "H"),
    }
    data = (
        ("Trp25 Hε1", "pH* 3.63", 1.10, None),
        ("Trp25 Hε1", "pH* 6.03", 1.83, None),
        ("Trp25 Hε1", "pH* 6.03, 30% TFE", 2.84, puw.quantity(8, "h")),
        ("Leu26 HN", "pH* 6.03, 30% TFE", 3.15, puw.quantity(30, "h")),
    )
    rows = []
    for label, condition, log_pf, half_life in data:
        number, letter, atom = assignments[label]
        position = number - 20
        rows.append(
            Protection(
                source=f"doi:10.1038/nsb798 p.426 TC5b {label} {condition}",
                reference=form,
                first=position,
                last=position,
                phase="native",
                assay="1D NMR hydrogen exchange",
                conditions=f"D2O, {condition}, 7–9 °C",
                time_window=None,
                result="protected",
                exchange=ExchangeMeasurement(
                    source_label=label,
                    reference_symbol=letter,
                    atom_name=atom,
                    log10_pf=log_pf,
                    half_life=half_life,
                ),
            )
        )
    return tuple(rows)


def main():
    import pyunitwizard as puw

    rows = tc5b_observations()
    report = assess_folding_evidence(
        load_pdb_models(get_missing_bonds=True),
        rows[0].reference,
        molecule_type="peptide",
        selection=[5, 6, 10],
        structure_indices=[0, 2],
        protection=rows,
    )
    print("TC5b native exchange | Neidigh et al. (2002), p. 426 | PDB 1L2Y")
    print(
        "NMR models",
        report.environment.series.structure_ids,
        "source rows",
        len(report.protection),
    )
    for site in report.environment.rows:
        placements = report.exchange_for_group(site.group_index)
        print("Group", site.group_index, site.group_name, site.group_id)
        if placements is None:
            print("  Unresolved correspondence")
            continue
        if not placements:
            print("  No individual record in this excerpt")
        for match in placements:
            row = match.observation
            probe = row.exchange
            time = "unreported"
            if probe.half_life is not None:
                time = f"{puw.get_value(probe.half_life, to_unit='h'):g} h"
            print(
                f"  {probe.source_label}  {probe.atom_name}  {match.status} "
                f"{match.atom_index}  {row.conditions}  log10(PF) {probe.log10_pf:.2f}"
                f"  exchange half-life {time}"
            )


if __name__ == "__main__":
    main()
