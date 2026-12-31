"""Reopen independent peptide and whole-product observations on tdTomato."""

from hashlib import sha256

import proteinmt as pmt
from devguide.evidence.region_example import verified_path

ENA_SHA256 = "d99f0bd5daa7e4540b9ccc6d63962bf27cc9e62e5afdbe270ed62f966645f56c"
PROTEIN_SHA256 = "45771f01f0df49a3560b5163f9fb86b178e87133179d5f55d79218440de84c84"
PEPTIDE_SHA256 = "aa4f188b993ac37011b2b42db96b8df427cc1e5a24f99c1433d34f1af9f8364c"
ASSESSMENT = "ed3ca004278c6591233837bd85f7ecbf24067ef923843aa985bda291ea26b5ca"
MS_SOURCE = "doi:10.1007/s13361-012-0503-y MALDI row, charge +1"
QY_SOURCE = "doi:10.1038/nbt1037 Table 1, tdTomato"
READOUT = pmt.variant.Readout(
    "Shaner et al. Table 1",
    "fluorescence quantum yield",
    "purified tdTomato, reported conditions",
    "fraction",
)
PLACEMENTS = (
    pmt.design.PeptidePlacement("first-repeat", "first", tuple(range(199, 217))),
    pmt.design.PeptidePlacement("second-repeat", "second", tuple(range(441, 459))),
)


def product_record(path):
    """Use the original protein annotation without translating or inferring tags."""
    from Bio import SeqIO

    entry = SeqIO.read(verified_path(path, ENA_SHA256), "embl")
    (cds,) = (f for f in entry.features if f.type == "CDS")
    (sequence,) = cds.qualifiers["translation"]
    if (
        entry.id != "AY678269.1"
        or cds.qualifiers["protein_id"] != ["AAV52169.1"]
        or sha256(sequence.encode("ascii")).hexdigest() != PROTEIN_SHA256
    ):
        raise ValueError("different tdTomato reference")
    product = pmt.variant.ProteinForm(
        "Shaner:tdTomato", sequence, "AY678269.1 / AAV52169.1", None, None
    )
    return product, pmt.variant.Reading(QY_SOURCE, product.form_id, READOUT, 0.69, None)


def peptide_record(product):
    """Transcribe the one published MALDI row through PeptideMT. No scoring."""
    import peptidemt as pm

    # Verify against the peptide letters in the article, independently of the repeat.
    segment = product.sequence[199:217]
    if sha256(segment.encode("ascii")).hexdigest() != PEPTIDE_SHA256:
        raise ValueError("peptide disagrees with the published ion assignment")
    inputs = pm.prepare_sequences(
        [pm.SequenceRecord(sequence=segment, source=MS_SOURCE)]
    )
    token = inputs[0].token
    profile = pm.AssessmentProfile(
        "reported-ion",
        (pm.OutputDefinition("mz", "Exp m/z", "reported ion m/z at z=1"),),
        sequence_field="Sequence",
    )
    run = pm.AssessmentRun(
        "maldi",
        profile.profile_id,
        (pm.ProviderRow(token, {"Exp m/z": 2225.01, "Sequence": segment, "z": 1}),),
        pm.Provenance("Chughtai et al.", MS_SOURCE, "imported"),
        views={token: {"sequence": segment}},
    )
    saved = pm.AssessmentSet(
        "tdTomato-reported-ion", inputs, (profile,), (run,)
    ).to_json()
    review = pm.review_assessments(pm.AssessmentSet.from_json(saved))
    if review["assessment_sha256"] != ASSESSMENT:
        raise ValueError("different PeptideMT snapshot")
    reference = pmt.design.PeptideReference(
        review["assessment_sha256"], review["snapshot_id"], run.run_id, token, "mz", 0
    )
    return review, reference
