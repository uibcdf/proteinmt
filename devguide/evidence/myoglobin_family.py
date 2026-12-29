"""Compare a deposited oxy structure, apo measurements and a partial Pfam row."""

from pathlib import Path

from devguide.evidence.apomyoglobin import (
    APO_FORM,
    OXY_FORM,
    load_1mbo,
    pulse_observations,
)
from devguide.evidence.tim_family import read_panel
from proteinmt.biophysics import assess_folding_evidence
from proteinmt.family import get_conservation_profile

PANEL = Path(__file__).with_name("PF00042.29-myoglobin.sto")
DIGEST = "669d28b067fa8200c3fba6804090179017654fd6097e1d04618f80998341a794"
REFERENCE = "MYG_PHYMC/27-143"
# The Pfam row starts at P02185 residue 27. Position zero in 1MBO is residue 2.
FAMILY_START = 27 - 2


def myoglobin_profile():
    """Count each versioned accession once on the original PF00042.29 columns."""
    return get_conservation_profile(
        read_panel(PANEL, DIGEST), reference=REFERENCE, count_by="sample"
    )


def main():
    review = assess_folding_evidence(
        load_1mbo(),
        APO_FORM,
        structure_form=OXY_FORM,
        family=myoglobin_profile(),
        family_start=FAMILY_START,
        protection=pulse_observations(),
        selection=[9, 65, 142],
    )
    print("Apo pulse class | 1MBO group and region | Pfam column and reference count")
    for site in review.environment.rows:
        group = site.group_index
        (measurement,) = review.for_group(group).protection
        region = review.region_for_group(group).region
        support = "outside the aligned interval"
        if site.column is not None:
            count = site.column.counts.get(site.reference_symbol, 0)
            support = f"{site.column_index}  {count}/{site.column.observed}"
        print(
            measurement.exchange.source_label,
            measurement.result,
            "|",
            group,
            region.assignment,
            "|",
            support,
        )


if __name__ == "__main__":
    main()
