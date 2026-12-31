"""Compare three historical Pin WW specimens with a common sequence."""

from dataclasses import replace

import proteinmt as pmt
from devguide.evidence import pin_ww as ww
from devguide.evidence.ww_phi import ww_sampling

PAPER = "doi:10.1021/ja106896t"
FORM_26 = replace(
    ww.ALTERNATE,
    form_id="Price-2010:26g",
    chemical_state="one N-linked GlcNAc on Asn26",
)
FORMS = (ww.REFERENCE, FORM_26, ww.ALTERNATE)
ASSESSMENT = "4c77107a3a830d84447e2f87ed747f1fe53f954ce1bdab600173511d12c08c14"


def family_prefix():
    """Stop before the first natural W versus experimental F in PIN1_HUMAN."""
    family = ww_sampling().before
    if family.reference_sequence[:28] != ww.SEQUENCE[:28] or (
        family.reference_sequence[28],
        ww.SEQUENCE[28],
    ) != ("W", "F"):
        raise ValueError("unexpected family reference")
    stop = family.reference_columns[28]
    return pmt.family.get_conservation_profile(
        [replace(row, aligned=row.aligned[:stop]) for row in family.rows],
        reference=family.reference,
        count_by=family.count_by,
    )


def comparisons():
    for label, figure, form in ((26, 41, FORM_26), (30, 42, ww.ALTERNATE)):
        position = label - 6
        if form.sequence[position] != "N":
            raise ValueError("unexpected source letter")
        feature = pmt.variant.ProteoformFeature(
            form,
            f"{PAPER} Table S1 and Figure S{figure}",
            "modification",
            form.chemical_state,
            ((position, position + 1),),
        )
        yield pmt.variant.compare_proteoforms(ww.REFERENCE, form, features=[feature])


def report():
    """Load the same two frames once with both labelled Table 2 occurrences."""
    missing = pmt.biophysics.review_folding_ddg(
        ww.REFERENCE,
        FORM_26,
        source=f"{PAPER} Table 2, 26g, note c",
        kind="measurement",
        states=ww.STATES,
        conditions=ww.CONDITIONS.replace("S42", "S41"),
        process="folding",
        order="alternate_minus_reference",
        value=None,
    )
    return pmt.biophysics.assess_folding_evidence(
        ww.load_2kcf(),
        ww.REFERENCE,
        structure_form=ww.STRUCTURE,
        molecule_type="peptide",
        selection=[22, 26, 30],
        structure_indices=[0, 1],
        family=family_prefix(),
        family_start=0,
        folding_ddg=(missing, ww.reported_ddg()),
    )


def peptide_inputs():
    """Use PeptideMT's native specimen records. This is a readback without a run."""
    import peptidemt as pm

    records = pm.prepare_sequences(
        pm.SequenceRecord(
            sequence=form.sequence,
            header=form.form_id,
            source=PAPER + " Table S1",
            chemistry={"reported": form.chemical_state},
            context={"processing": form.processing},
        )
        for form in FORMS
    )
    saved = pm.AssessmentSet("Price-2010-WW-forms", records)
    recovered = pm.AssessmentSet.from_json(saved.to_json())
    if recovered.to_json() != saved.to_json():
        raise ValueError("PeptideMT changed the specimen records")
    review = pm.review_assessments(recovered)
    if review["assessment_sha256"] != ASSESSMENT or review["runs"]:
        raise ValueError("different PeptideMT assessment")
    for index, (item, form) in enumerate(zip(recovered.inputs, FORMS, strict=True)):
        proposal = item.proposal
        if (
            item.occurrence != index
            or proposal.header != form.form_id
            or proposal.sequence != form.sequence
            or proposal.chemistry["reported"] != form.chemical_state
            or proposal.context["processing"] != form.processing
        ):
            raise ValueError("different peptide specimen")
    return recovered, review
