# Variants, constructs and proteoforms

**Proposed scope.** Describe the difference between a supplied reference
and a specified form before interpreting any predicted effect. Preserve
the biological question when the coordinate model lacks part of the protein.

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
