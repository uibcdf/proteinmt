# Variants, constructs and proteoforms

**Scope.** Describe the difference between a supplied reference
and a specified form before interpreting any predicted effect. Preserve
the biological question when the coordinate model lacks part of the protein.

Use the [existing source comparisons](integration_with_molsyssuite.md#existing-routes-to-check-before-implementing)
for a published mutation report, site overlap or curated catalytic
comparison. ProteinMT contributes when the scientist needs to interpret
a contrast on the supplied forms or make a new prediction for a defined
endpoint. Delegate association to BindingMT and allosteric modulation
to AlloMT, including changes between variants.

## Reference layers

| Layer | Example of a difference | Required evidence |
| --- | --- | --- |
| Database reference and isoform | Alternate transcript or version | Source, exact sequence, version and reported relationship |
| Experimental construct | Tag, truncation or engineered substitution | Deposited sequence, explicit construct description and uncertainty |
| Processed form | Removed segment or mature boundary | Processing event and the correspondence to precursor positions |
| Proteoform | Same sequence with a different modification pattern | Modification identity, localization evidence, alternatives and occupancy when applicable |
| Structural occurrence | Multiple chains or an unobserved interval | Original MolSysMT axes, structure and state, position map and coverage |
| Model input | Removed unsupported symbols or missing context | Exact effective input, transformations and unassessed positions |

A sequence digest alone cannot distinguish chemical forms. Sabueso supplies
source assertions. MolSysMT owns coordinates, edits, correspondence and
chemical assignments. ProteinMT should reference those facts without
maintaining a second topology or silently assigning a modification.

**Structural contrast.** The [two-form control](protein_characterization.md#compare-two-loaded-forms)
compares secondary structure on two loaded systems. A free end and
a capped end can coexist with identical mapped runs. A shifted boundary
can affect two runs when only one paired assignment changes. Keep this
description separate from the evidence for a functional effect.

## Compare complete sequences

**V1 control · 29 December 2026.** [Lesson 19](../docs/cookbook/19_proteoforms.md)
uses `pmt.variant.compare_proteoforms` on two versioned `ProteinForm`
records. MolSysMT evaluates `topology.get_invariant_sequence_pairs`
in both directions. Penalized ends retain terminal changes on complete
sequences. Use declared forms for this question. A structure may cover
only a fragment of one form.

ProteinMT checks reciprocal assignments and describes substitutions
and one-sided gaps with spans on both forms. In `ACCDE` versus `ACDF`
the two copies of C obscure the gap, while the final substitution
remains located. [Provider tests](evidence/test_proteoform_maps.py)
also check reversal, ambiguous symbols and the cell limit. The
[declaration tests](../tests/test_proteoforms.py) preserve unknowns
without loading a molecular provider. A changed chemical state supplies
no modification position by itself.

### Reported sites on either form

**31 December 2026.** [Lesson 37](../docs/cookbook/37_feature_sites.md)
traces a processing interval, two alternative sites for a single
modification and an unlocalized isoform report. `ProteoformFeature` binds
the original source, label and alternatives to an exact `ProteinForm`.
One record per independent event preserves occupancy at the event level.
Each `FeaturePlacement` follows the reciprocal map in the appropriate
direction. A gap in an aligned sequence, missing coordinates, a missing
source site and an unevaluated map have different meanings.

This is a comparison of supplied evidence. Source retrieval remains in
Sabueso. The operation cannot verify an isoform relationship, identify a
chemical modification, transfer occupancy, or reconcile a contradiction
between an assertion and the declared form. Verify the exact sequence,
sample and experimental localization before inferring an event.

## Observed and predicted effects

A sequence difference, a measured effect and a predicted effect can all
refer to the same variant. Give the scientist three separate answers.

| Question | Evidence and result | Limit |
| --- | --- | --- |
| What is different? (V1) | Report the affected forms, mapped positions, processing and chemical context using Sabueso and MolSysMT references. | A sequence change alone establishes no functional effect. |
| What effect was observed? (V3) | Interpret supplied parent and variant observations under a named readout. Retain the original measurements, paired uncertainty where available, direction, context and exclusions. | A missing comparator leaves the difference unknown. Conflicting reports keep their individual scope. |
| What does a method predict? (V2) | For an explicit question, return the estimate, method revision, applicability, uncertainty and unassessed cases. An archived estimate keeps its original date and inputs. | A score may have no physical units. A model estimate cannot fill an empty measurement field. |

**Folding measurements · 29 December 2026.** [Lesson 21](../docs/cookbook/21_proteoform_ddg.md)
connects V1 with V3 for a reported equilibrium ΔΔG. The
[biophysics review](biophysical_properties.md#review-several-measurements-against-one-comparison)
keeps the uncertainty with each ordered pair. The TC10b control shows
why a fully mapped sequence difference may still leave the measured
form comparison unresolved.

**Series of matched readings · 31 December 2026.** [Lesson 38](../docs/cookbook/38_variant_effects.md)
uses `pmt.variant.assess_variant_effects` with the whole question in one
`Readout`. One explicit pair per occurrence avoids guessing which control
goes with a replicate. Rows retain both source readings, the archived
direction, reported paired uncertainty and the reason when a comparison
is unavailable. A supplied complete `ProteoformComparison` can locate a
single substitution. Its scope is the four declared form fields and the
reciprocal sequence maps. Review all independent site evidence separately.
This operation accepts dimensionless observations. Use the separate
physical operations for quantities and censored energies.

**Illustrative review.** A parent and a variant have matched readings
of 10 and 12 on a declared scale. The observed difference is +2 under
the alternate-minus-reference convention. An earlier estimate predicted
a decrease. Show the disagreement and both sources. Without an uncertainty
estimate the magnitude alone cannot settle its significance. If the
variant reading belongs to a different assay, keep both measurements
and withdraw the paired difference for that question.

Run the [offline comparison](evidence/form_review.md) to inspect how
the result changes when a reading arrives, the assay differs or the
forecast was recorded too late. The [controls](evidence/test_form_review.py)
also compare two forms with the same letters and different processing.
Inspect `forms.sequence_only_issues` before using any readings. An empty
tuple means that sequence is the only difference across the four
declared fields. The number of changes and their causes remain separate
questions.

**Attribution.** State which forms the difference describes. When the
construct background or processing also differs, a matched readout may
still describe the two complete forms. Attributing the difference to one
mutation requires evidence isolating that change. If the question asks
for that attribution, identify the other differences and leave the
mutation-specific effect unresolved. The [enzyme review](protein_design.md#reviewing-an-enzyme-brief)
illustrates the same problem for a region.

For a combined variant, preserve the combination as one subject. Evidence
about each individual change does not measure their joint effect. Retain
the time at which a measurement became available. A result used to choose
or train a method cannot also serve as independent confirmation of that
method on the same example.

Sabueso retains published statements and source retrieval. ProteinMT can
interpret a supplied measurement even when the protein has no accession.
Partner-specific effects go to BindingMT. Effects on a peptide product
go to PeptideMT. Praxis owns comparisons of methods across a study.

## Edit semantics

Keep user notation and the position convention alongside a normalized
edit set on the original sequence axis. Represent replacements and deletions
as half-open spans and insertions at an explicit boundary. Confirm expected
letters before interpretation. Never apply offsets from earlier edits to
later reference positions without an explicit coordinate conversion.

A symbolic example has reference positions 0, 1, 2, 3. If position 1 is
absent in the supplied alternate, the original-to-alternate map is
`[0, null, 1, 2]` and the inverse is `[0, 2, 3]`. A request concerning
reference position 2 must resolve to alternate position 1. Missing
coordinates at position 1 in a structure alone would leave the sequence
axis intact. When repeated letters admit several maps, carry the alternatives
and restrict any certified comparison to the supported region.

A combined variant remains a distinct occurrence. Preserve phase or
co-occurrence if the source establishes it. An unknown combination cannot
be reconstructed from a bag of observed changes. Do not infer additivity
from separate estimates. Evaluate any interaction claim against its named
reference model with a matched endpoint and independent evidence.

## Output and acceptance

Retain each request, normalized identity, origin, effect definition, result
or reason, and references to evidence. Repeating one variant under two assay
conditions yields two observations. Keep a rejected reference mismatch
visible even in an otherwise valid batch. Distinguish unsupported chemistry,
uncertain localization, changed protein identity, unobserved structure and
missing measurement.

Test an isoform with shifted numbering, a construct deletion, an unmapped
position, two forms with identical letters, a mixed supported and unsupported
batch, and input reordering. The [assay example](evidence/README.md) covers
only measurement context. Clinical interpretation lies outside this remit.
