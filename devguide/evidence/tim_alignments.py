"""Inspect a reported Pfam interval and compare multiple and pairwise alignments."""

from collections import Counter
from dataclasses import replace
from pathlib import Path

from devguide.evidence.region_example import load_1tcd
from devguide.evidence.tim_family import REFERENCE, panel_rows, read_panel
from proteinmt.family import (
    DomainMatch,
    assess_domain_architecture,
    compare_conservation_profiles,
    get_conservation_profile,
    project_family_environment,
)
from proteinmt.variant import ProteinForm


def revised_rows():
    """The same eight rows on the archived FAMSA column axis."""
    return read_panel(
        Path(__file__).with_name("tim-famsa.sto"),
        "6af116531a37bbdc221d0cbd4e7639c7038360ebc01e87a14f8e42ee373ec55c",
    )


def tim_inputs():
    """Use the represented sequence of copy B as the subject of the review."""
    import molsysmt as msm

    system, copies = load_1tcd()
    sequence = msm.convert(
        system, to_form="string:amino_acids_1", group_indices=copies[1]
    )
    subject = ProteinForm("1TCD.B", sequence, None, None, None)
    profile = get_conservation_profile(
        panel_rows(), reference=REFERENCE, count_by="sample"
    )
    source = ProteinForm(REFERENCE, profile.reference_sequence, None, None, None)
    match = DomainMatch("P52270.1/7-250", "PF00121.26", source, 0, 244)
    return system, subject, match


def pair_reviews():
    """Keep each pair fixed. Compare its Pfam columns with every BLOSUM62 optimum."""
    import molsysmt as msm

    rows = panel_rows()
    reference = next(row for row in rows if row.occurrence_id == REFERENCE)
    for row in rows:
        if row is reference:
            continue
        before = get_conservation_profile(
            [reference, row], reference=REFERENCE, count_by="sample"
        )
        query = "amino_acids_1:" + before.reference_sequence
        other = "amino_acids_1:" + row.aligned.replace("-", "")
        region = msm.topology.assess_sequence_alignment_region(
            query, "all", other, scoring_profile="BLOSUM62", max_alignments=4
        )
        count = region["optimal_alignment_count"]
        if count is None or not 1 <= count <= 4 or region["status"] == "unevaluated":
            raise ValueError("cannot exhaust the TIM pair within the study budget")
        # Two conflict witnesses need not exhaust the optima.
        for index in range(count):
            left, right = msm.topology.get_sequence_alignment(
                query,
                reference_molecular_system=other,
                scoring_profile="BLOSUM62",
                alignment_index=index,
            )
            after = get_conservation_profile(
                [replace(reference, aligned=left), replace(row, aligned=right)],
                reference=REFERENCE,
                count_by="sample",
            )
            comparison = compare_conservation_profiles(
                before, after, min_observed=2, min_coverage=1
            )
            yield row.occurrence_id, index, comparison


def main():
    system, subject, match = tim_inputs()
    domains = assess_domain_architecture(subject, [match])
    projection = project_family_environment(
        system, None, reference_sequence=subject.sequence, selection=[5, 254, 248]
    )
    print("Pfam on the represented sequence of 1TCD B")
    for assessment in domains.assessments:
        print(
            match.match_id,
            assessment.scope,
            assessment.interval_coverage,
            domains.coverage,
        )
    for site in projection.rows:
        hits = domains.for_group(projection, site.group_index)
        print(
            "Group",
            site.group_index,
            "position",
            site.reference_position,
            "matches",
            None if hits is None else [a.match.match_id for a in hits],
        )

    before, after = (
        get_conservation_profile(rows, reference=REFERENCE, count_by="sample")
        for rows in (panel_rows(), revised_rows())
    )
    print("Eight samples, Pfam versus FAMSA")
    for minimum, coverage in ((2, 0.75), (8, 1.0)):
        comparison = compare_conservation_profiles(
            before, after, min_observed=minimum, min_coverage=coverage
        )
        counts = Counter(p.status for p in comparison.positions)
        print("Minimum observed", minimum, "minimum coverage", coverage, dict(counts))

    print("Two-row Pfam excerpt versus each optimal MolSysMT alignment")
    print(
        "Companion  Optimum  Unchanged  Changed  Incomparable  Same counts, different position"
    )
    for name, index, review in pair_reviews():
        counts = Counter(p.status for p in review.positions)
        moved = [
            p.reference_position
            for p in review.positions
            if p.status == "unchanged"
            and review.changed_occurrences(p.reference_position)
        ]
        print(
            name,
            index,
            counts["unchanged"],
            counts["changed"],
            counts["incomparable"],
            moved,
        )


if __name__ == "__main__":
    main()
