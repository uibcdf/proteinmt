"""Locate three published apomyoglobin pulse profiles on a holo reference."""

from pathlib import Path

from devguide.evidence.region_example import verified_path
from proteinmt.biophysics import Protection, PulseProfile, assess_folding_evidence
from proteinmt.variant import ProteinForm

PDB_PATH = Path(__file__).with_name("1mbo.pdb.gz")
PDB_SHA256 = "e058640a0719939e13560416a5d47a3dac5b88b76ac69e5bade4ce7d3192b58f"
# PDB 1MBO chain A, equivalent to UniProt P02185 residues 2–154.
# This is a numbering reference. Experimental terminal processing is unspecified.
SEQUENCE = (
    "VLSEGEWQLVLHVWAKVEADVAGHGQDILIRLFKSHPETLEKFDRFKHLKTEAEMKASED"
    "LKKHGVTVLTALGAILKKKGHHEAELKPLAQSHATKHKIPIKYLEFISEAIIHVLHSRHP"
    "GDFGADAQGAMNKALELFRKDIAAKYKELGYQG"
)
APO_FORM = ProteinForm(
    "Uzawa-2008:apoMb", SEQUENCE, "sperm whale myoglobin", None, "apo"
)
OXY_FORM = ProteinForm(
    "PDB:1MBO:A", SEQUENCE, "sperm whale myoglobin", None, "heme and oxygen bound"
)


def load_1mbo():
    """Load the unmodified RCSB archive file with its heme and oxygen."""
    import molsysmt as msm

    return msm.convert(verified_path(PDB_PATH, PDB_SHA256), get_missing_bonds=True)


def pulse_observations() -> tuple[Protection, ...]:
    """One qualitative profile per panel of Uzawa et al. (2008), Figure 1."""
    import pyunitwizard as puw

    delays = (puw.quantity(0.4, "ms"), puw.quantity(6, "ms"))
    duration = puw.quantity(3.6, "ms")
    panels = (
        ("A", "V10", "S", "coincident fits"),
        ("B", "A143", "M", "coincident fits"),
        ("C", "V66", "W", "lower high-pH plateau at the earlier delay"),
    )
    rows = []
    for panel, label, category, comparison in panels:
        position = int(label[1:]) - 1
        rows.append(
            Protection(
                source=f"doi:10.1073/pnas.0804033105 Fig. 1{panel}",
                reference=APO_FORM,
                first=position,
                last=position,
                phase="early",
                assay="pulsed H/D exchange, amide proton occupancy by NMR",
                conditions="refolding at pH* 5.8, labeling pulse pH* 7.0–10.7",
                time_window=None,
                result=category,
                exchange=PulseProfile(
                    source_label=label,
                    reference_symbol=label[0],
                    atom_name="H",
                    refolding_times=delays,
                    pulse_duration=duration,
                    curve_comparison=comparison,
                ),
            )
        )
    return tuple(rows)


def main():
    import pyunitwizard as puw

    report = assess_folding_evidence(
        load_1mbo(),
        APO_FORM,
        structure_form=OXY_FORM,
        selection=[9, 65, 142],
        protection=pulse_observations(),
    )
    print("Apomyoglobin refolding | Uzawa et al. (2008), Figure 1")
    print("1MBO provides residue positions only. It contains heme and oxygen.")
    profile = report.protection[0].exchange
    delays = [puw.get_value(t, to_unit="ms") for t in profile.refolding_times]
    duration = puw.get_value(profile.pulse_duration, to_unit="ms")
    print(
        f"Refolding delays {delays[0]:g} and {delays[1]:g} ms | Pulse {duration:g} ms"
    )
    categories = {"S": "strong", "M": "moderate", "W": "weak"}
    for site in report.environment.rows:
        (match,) = report.exchange_for_group(site.group_index)
        row = match.observation
        print(
            f"Group {site.group_index:3d}  {row.exchange.source_label:4s}  "
            f"{categories[row.result]:8s}  {row.exchange.curve_comparison}  "
            f"backbone H {match.status}"
        )
    print("Profiles sampled at 1 ms", len(report.pulse_profiles_at("1 ms")))


if __name__ == "__main__":
    main()
