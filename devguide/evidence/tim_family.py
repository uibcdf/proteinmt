"""Inspect eight rows from the Pfam TIM alignment on both copies of 1TCD."""

from collections import Counter
from pathlib import Path

from devguide.evidence.region_example import load_1tcd, verified_path
from proteinmt.family import (
    AlignedRow,
    get_conservation_profile,
    project_family_environment,
    review_family_sampling,
)

PANEL = Path(__file__).with_name("PF00121.26-panel.sto")
DIGEST = "d0a29059ea3fe7f58fb53ddc4c22633d0d8a908d471116c82a2160f5bd2b479c"
REFERENCE = "TPIS_TRYCR/7-250"


def panel_rows():
    """The eight rows on the original Pfam column axis."""
    return read_panel(PANEL, DIGEST)


def read_panel(path, digest):
    """Keep Pfam occurrence IDs and use the versioned accessions as sample IDs."""
    from Bio import AlignIO

    alignment = AlignIO.read(verified_path(path, digest), "stockholm")
    # AlignIO converts Stockholm dots to gaps. Count insertion letters too.
    return tuple(
        AlignedRow(record.id, str(record.seq).upper(), record.annotations["accession"])
        for record in alignment
    )


def example_strata(rows):
    """Give the human and mouse rows one shared vote in a sensitivity check."""
    return {
        row.sample_id: "pair"
        if row.sample_id in {"P60174.4", "P17751.5"}
        else row.sample_id
        for row in rows
    }


def gap_view(system, projection):
    """Optional MolSysViewer exercise on the same complete 1TCD system."""
    import molsysviewer as msv

    gaps = {
        site.group_index: site.column.gap_count / site.column.requested
        for site in projection.rows
        if site.column is not None
    }
    view = msv.new_view(system)
    if gaps:
        # MolSysViewer consumes one scalar per distinct group in index order.
        groups = sorted(gaps)
        region = view.regions.add(selection=f"group_index in {groups}", tag="gaps")
        region.set_color_by_values(
            [gaps[group] for group in groups],
            element="group",
            value_range=[0.0, 1.0],
            palette=[0xDAE7F3, 0x15385C],
        )
    return view


def main():
    system, _ = load_1tcd()
    rows = panel_rows()
    profile = get_conservation_profile(rows, reference=REFERENCE, count_by="sample")
    comparison = review_family_sampling(
        profile, strata=example_strata(rows), min_observed=2, min_coverage=0.75
    )
    result = project_family_environment(
        system, profile, selection=[254, 5, 252, 3, 248, 5]
    )
    print("1TCD · Pfam PF00121.26 excerpt · equal samples → equal strata")
    print("Minimum 2 observations and 75% coverage")
    print("Reference positions", dict(Counter(p.status for p in comparison.positions)))
    frame = result.series.for_structure(0)
    for site in result.rows:
        group = site.group_index
        residue = frame.for_group(group)
        print(
            f"Group {group}  chain index {site.chain_index}  label {site.group_id}"
            f"  region {residue.region.groups}  SASA {residue.sasa}"
        )
        pair = comparison.for_group(result, group)
        if pair is None:
            print("  No family value", site.status)
            continue
        column = site.column
        print(
            f"  Position {site.reference_position}  column {column.index}"
            f"  observed {column.observed}/{column.requested}  counts {dict(column.counts)}"
        )
        if pair.status == "incomparable":
            print("  Withheld", pair.before.issues, pair.after.issues)
        else:
            print(
                f"  Reference frequency {pair.before.reference_frequency} → "
                f"{pair.after.reference_frequency}  {pair.status}"
            )


if __name__ == "__main__":
    main()
