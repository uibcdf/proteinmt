"""Exercise two copy maps with synthetic measurements and a small panel."""

from dataclasses import replace

from proteinmt.biophysics import (
    PhiObservation,
    Protection,
    assess_folding_evidence,
    review_folding_ddg,
)
from proteinmt.family import (
    AlignedRow,
    get_conservation_profile,
    review_family_sampling,
)
from proteinmt.variant import ProteinForm


def load_copies():
    """The second copy has just one A for the repeat at positions 6 and 7."""
    import molsysmt as msm

    first = msm.build.build_peptide("AlaGlySerGlyValLeuAlaAlaGlySer")
    second = msm.build.build_peptide("AlaGlySerGlyValLeuAlaGlySer")
    return msm.merge(
        [first, msm.structure.translate(second, translation="[0, 10, 0] nm")]
    )


def illustrative_inputs():
    reference = ProteinForm("ref", "AGSGVLAAGS", "demo", "intact", "state A")
    protection = Protection(
        source="demo.interval",
        reference=reference,
        first=4,
        last=6,
        phase="early",
        assay="demo exchange",
        conditions="A",
        time_window=("1 ms", "3 ms"),
        result="protected",
    )
    phi = PhiObservation(
        source="demo.phi",
        reference=reference,
        alternate=replace(reference, form_id="form-B", sequence="AGSGVSAAGS"),
        kind="measurement",
        assay="demo kinetics",
        conditions="A",
        kinetic_model="two-state",
        definition="folding barrier shift / folding free energy shift",
        value=0.45,
        uncertainty="standard error 0.08",
    )
    energy = review_folding_ddg(
        reference,
        replace(reference, form_id="form-C", sequence="AGSGVTAAGS"),
        source="demo.energy",
        kind="measurement",
        states="F,U",
        conditions="A",
        process="unfolding",
        order="alternate_minus_reference",
        value="-2 kJ/mol",
        uncertainty="0.3 kJ/mol",
        uncertainty_definition="standard error",
    )
    return reference, protection, phi, energy


def illustrative_sampling():
    family = get_conservation_profile(
        (
            AlignedRow("reference", "AG-SGVLAAGS", "s0"),
            AlignedRow("second", "AG-SGVLAAGS", "s1"),
            AlignedRow("third", "AGASGVSAAGS", "s2"),
            AlignedRow("fourth", "AG-SGVSAAGS", "s3"),
            AlignedRow("fifth", "AG-SGVSAAGS", "s4"),
        ),
        reference="reference",
        count_by="sample",
    )
    return review_family_sampling(
        family,
        strata={"s0": "a", "s1": "b", "s2": "c", "s3": "c", "s4": "c"},
        min_observed=2,
        min_coverage=1,
    )


def main():
    reference, protection, phi, energy = illustrative_inputs()
    sampling = illustrative_sampling()
    report = assess_folding_evidence(
        load_copies(),
        reference,
        molecule_type="peptide",
        selection=[5, 15, 6, 16],
        family=sampling.before,
        protection=[protection],
        phi=[phi],
        folding_ddg=[energy],
    )
    print("Synthetic evidence on two copies (zero-based reference positions)")
    for position in (5, 6):
        point = report.for_position(position)
        print(
            "Position", position, [(p.group_index, p.status) for p in point.placements]
        )
    for row in report.protection:
        print(
            row.source,
            row.phase,
            row.resolution,
            (row.first, row.last),
            row.time_window,
        )
    point = report.for_group(5)
    for row in point.measured_phi:
        print(row.source, row.alternate.form_id, "Φ", row.value, row.uncertainty)
    for row in point.folding_ddg:
        print(row.source, row.forms.alternate.form_id, "folding ΔΔG", row.value)
    change = sampling.for_group(report.environment, 5)
    print("Most frequent by sample", change.before.most_frequent)
    print("Most frequent by stratum", change.after.most_frequent)
    without_phi = replace(report, phi=())
    print("Measured Φ after withdrawal", len(without_phi.for_group(5).measured_phi))


if __name__ == "__main__":
    main()
