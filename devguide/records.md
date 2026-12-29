# Scientific results and data contracts

**Proposed semantics.** Preserve the facts a scientist needs to interpret
a result in memory and after any supported export. Use the parts relevant
to the operation. For the first [family profile](public_api_design.md#one-calculation-two-views),
counting rules, original rows, columns and placements are sufficient.
A model checkpoint applies only to a method that uses one. Field names
and serialization remain open. The compact [observations](evidence/observations.json)
are study fixtures.

The [conceptual model](conceptual_data_model.md) describes entity
relationships and an example correction. The following rules govern
the fields retained in each result.

For the current in-memory subset, see [how to combine results](evidence/evidence_index.md#combine-results).
It distinguishes a source record, a use of that record and the outcome
of the review. Separate uses never establish independent confirmation.

## Identity has several layers

| Object | Preserve | Why it matters |
| --- | --- | --- |
| Subject | Supplied bytes or authorized reference, exact sequence digest, length, alphabet, optional accession and version, construct and occurrence ID | One identifier may span multiple constructs. Equal sequences need not be the same sample. |
| Model input | Effective sequence and digest, normalization log, token and source position maps, chain selections, coverage, optional structure, state and alignment evidence | The model may see only part of what the user supplied. |
| Operation | Task and endpoint revision, provider and engine versions, model identifier, checkpoint and preprocessing hashes, settings, attempt and parent references | Two invocations with identical settings remain two events. Unknown weights limit reproduction. |
| Observation | Result ID, occurrence, named target or position, basis, native value, measurement definition, units, direction and uncertainty | A score requires a declared interpretation. A value of zero can be valid. |
| Evidence | Source or generated artifact reference, relevant slice, format, length and digest, confidentiality and availability | A digest can validate available bytes. It cannot restore missing bytes. |
| Interpretation | Question, reviewed subset, rules, limitations, alternatives and revision links | Reanalysis can change a conclusion while preserving the original evidence. |

For portable exports, use versioned records and immutable references.
Specify the digest algorithm,
byte encoding, array shape, dtype, endianness, units and ordered axes wherever
they affect identity. A source file digest and a normalized sequence digest
answer different questions. The study uses SHA-256 over the exact ASCII
sequence, and separately over the original file bytes.

### Positions, copies and coverage

Use zero-based positions into the supplied sequence. Keep file IDs, author
labels, insertion codes and one-based external conventions in separate
fields. An interval must declare its convention. Prefer half-open intervals
for internal slices. A sequence position can be unmapped, ambiguous or
mapped independently to several copies. Require an occurrence for each
structural mapping and preserve the exact group and atom indices in the
owner's axes. Coordinates use explicit units. Record structure and
chemical-state indices where applicable.

For a region, preserve the complete input context, scheme, frame,
copy, ordered positions and evidence for each boundary. Separately
identify the requested subset in its original order, including repeats.
The end of that subset cannot establish the end of the region.

For a family profile, keep the alignment column, reference position,
molecular correspondence and coordinate origin as separate facts.
A repeated sample affects the count according to the requested rule.
A second molecular copy affects only the placements. Preserve counts
and denominators even for a column with no molecular correspondence.
Label [coverage, most frequent fraction and reference frequency](protein_families_and_evolution.md#what-does-a-color-mean)
with their counting unit. Record the chosen reference and exclusions.

Distinguish requested positions, available source positions, positions
submitted to the model and positions with reported values. A full sequence
and a complete structure map say nothing about undocumented model coverage.
Carry masks for padding, special tokens, exclusions and missing positions.
Store an explicit alignment for indels. Repeated letters cannot prove
correspondence. A matrix requires a map for each axis and a declared direction.

### Variant and design identities

- A variant contains a reference digest, edits on the original axis, the
  expected reference symbols and the resulting sequence digest. Verify
  the reference before applying any edits. Reject overlapping edits unless
  the declared representation resolves them uniquely.
- Preserve caller order and multiplicity. An equivalent normalized change
  can provide a grouping key. It cannot replace the input occurrence.
- Use separate references for the [scientific problem, computational
  plan and execution](protein_design.md#anatomy-of-a-brief). Changing the
  method or budget alone leaves the problem unchanged. Preserve the
  actual outcome of each execution, including a failed attempt.
- A proposal records its candidate ID separately from any known attempt,
  output index, provider rank and later reranking. A supplied candidate
  may lack a known generation history. Retain parent and target identities,
  a map of retained positions, insertions and deletions, protected positions
  and constraint checks. A parentless design declares its origin explicitly.
- Deduplication for computation is permissible only with a reversible map to
  all occurrences. Shared ancestry and common generative evidence matter when
  counting independent observations.
- A corrected structure, reassigned label or new endpoint convention creates
  a revision. Link it to the prior result, name the change and identify the
  dependent observations that require reconsideration.

## Values and comparisons

A function term needs a vocabulary and revision, label scope, native score
definition, thresholds where used, and whether the reported set is complete.
Store any transformation separately. An ontology ancestor inferred by a
postprocessor must remain distinguishable from a directly scored term.

A property needs a named endpoint, conditions, quantity or scale, uncertainty
definition and domain. For a difference, record reference and alternate,
the order of subtraction and what an increase means. For an experiment,
retain source, assay, score set, protocol, readout, transformation, replicate,
detection limits and missingness when available. A task name in a filename
is insufficient.

| Question | Necessary evidence | Example limitation |
| --- | --- | --- |
| Are two results about the same term? | Exact subject scope and mapped term under known vocabulary conventions | Shared printed label permits a textual comparison only if the ontology release is missing. |
| Can two scores be ordered numerically as evidence? | Same endpoint, compatible scale, domain, direction, conditioning and calibration | Two different models can emit numbers in [0, 1] with unrelated meanings. |
| Can measurements be pooled? | Compatible construct, assay, readout, units, conditions, independence and a stated statistical method | Activity and expression on one sequence answer different questions. |
| Can a structure-conditioned result be reused? | Same effective structural evidence, inputs, ordered mapping and method, or a documented equivalence | Equal shape and equal residue letters survive a swap of repeated residues. |
| Can a design be declared successful? | All required checks, qualified evidence and an explicit study rule | A missing independent assessment leaves the requirement unresolved. |

Return the answer for **the question asked**. Preserve reasons such as
different endpoint, unknown calibration, conflicting map or missing reference.
Passing an identity check never authorizes pooling by itself.

## Outcome dimensions

Keep execution, scientific coverage, integrity and interpretation independent.

| Dimension | Illustrative values | Meaning |
| --- | --- | --- |
| Attempt | completed, unavailable, failed, cancelled, budget exhausted | Whether the operation ran and how it stopped |
| Evidence integrity | verified, incomplete, changed, unsupported schema | Whether a reader could verify the declared evidence |
| Coverage | evaluated, partial, unevaluated | Whether the requested scientific domain was assessed |
| Comparison | comparable for the stated purpose, incompatible, indeterminate | Which conclusion the evidence permits |
| Constraint | satisfied, violated, unevaluated, conflicting, inapplicable | Per requirement with supporting observations or a reason |

An earlier prediction disagreeing with a measurement remains a visible
disagreement. A requirement defined by the measurement alone can still
be settled. If two eligible measurements support opposite conclusions
and the brief provides no resolution rule, preserve both and report the
conflict. A requirement excluded by the scope of the brief is inapplicable.
An applicable requirement without evidence stays unevaluated.

For each bounded search, retain counts for requested, attempted, emitted,
valid, duplicate, rejected and unevaluated entries, with the denominator
for each count. Distinguish exact totals from lower bounds. Truncating
witnesses must not change aggregates. Preserve all dispositions if no
proposal survives. In JSON use finite numbers and explicit missing reasons.
A censored measurement retains a bound and direction.

## Readback and revision example

An early report has a sequence score and a structure-conditioned score.
A curator later corrects the structural position map. Keep both old scores,
mark the structural evidence as affected and link the correction. Retain
the sequence result if all its own inputs still verify. A new prediction
requires a separate authorized execution. A project revising its conclusion
retains both decisions with the supporting occurrence IDs. The provider
must enable this history without owning the project database.
