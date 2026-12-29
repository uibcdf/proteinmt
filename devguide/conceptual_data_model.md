# Conceptual data model

**Proposed semantics for review.** These roles describe scientific answers.
Reuse the owner's public types and keep the primary result small.

## Molecular context and family views

A [region result](protein_characterization.md) needs the identity of the
protein copy, frame, assignment and ordered group path, the supported
extent with evidence at each end, and a separate ordered list of requested
positions. Repeating a request for the same group preserves both uses.
A region can exist without an alignment or a design project.

A [family result](protein_families_and_evolution.md) adds three relationships.

| Relationship | Meaning |
| --- | --- |
| Family row to sample | A repeated occurrence contributes according to the declared counting rule. Molecular copies never add rows. |
| Alignment column to ungapped reference | A gap has no reference position. An unresolved reference letter still occupies one. |
| Reference position to selected molecular copies | A supported pair points to the original group in one copy. Each copy has independent placement and coordinate evidence. |

The [profile](public_api_design.md#one-calculation-two-views) preserves
the first two relationships without any molecular system. A designer
can supply a brief before any of them exist. Neither case requires a
parallel topology or project log.

## Entities and relationships

| Role | Identity and relation | Authority |
| --- | --- | --- |
| Protein subject | One occurrence of a sequence, construct or molecular form in a study | Caller, with a reference to the exact molecular context |
| Sequence reference | Versioned source plus exact letters or verified local artifact and digest | Provider of the sequence, optionally Sabueso |
| Protein family | One membership revision and one or more row occurrences, with an optional designated reference | Membership source or explicit ProteinMT interpretation |
| Molecular placement | One correspondence between a reference position and an original group or an explicit reason for missing placement | MolSysMT for correspondence, ProteinMT for the associated scientific value |
| Protein annotation | One source or derived assertion about a subject or region | Original source for retrieved assertions, scientific provider for derived ones |
| Protein representation | One effective input, layer, mapping and array reference | Producing method |
| Variant | A reference, a set of edits and the verified alternative or its failure | Source or caller for the request, MolSysMT for applied molecular edits |
| Prediction | One task and attempt with one or more named outcomes, potentially partial | Predicting provider |
| Experimental observation | Measurement and assay identity with conditions and origin | Experimental source, preserved through its owner |
| Scientific problem | A brief revision with named requirements, subjects, constraints and evidence criteria | Requesting study |
| Computational plan | One choice of methods, settings and resource limits for a problem revision | Caller or protocol owner |
| Execution | An actual attempt under a plan, with effective inputs, status, deviations and outputs | Executing provider, with optional Recorda capture |
| Design candidate | One emitted or supplied identity with zero or more parent references and an explicit origin | Producer or depositor |
| Assessment | Method, subject, evidence links, per-question determination and limitations | Assessing provider, separately from project selection |

One [design problem](protein_design.md#anatomy-of-a-brief) can have several
plans. One plan can have several executions or remain unexecuted. A
candidate from another study may have no known plan. Assess it on its
own identity and applicable requirements.

A subject may have many predictions. A family may contain two occurrences
of the same sequence. A prediction may depend on several sources, and
the same source may support several predictions. A candidate can have
several independent assessments. An attempt can end without producing
a candidate. Missing predictions must be representable without a synthetic
molecular object.

## Identity invariants

1. Use a stable key within the run and a globally resolvable pair of run
   and occurrence IDs upon export. Keep labels, provider ranks, row order
   and output indices separate. Renaming a display label never joins rows.
2. Link each observation to a subject and the effective input used by
   the method. If a serialized identifier is repeated inside a payload,
   require agreement. Reject duplicates before constructing dictionaries.
3. Reference source bytes and the interpreted subject separately. Two
   FASTA files can encode the same sequence with different headers. Two
   proteoforms can share the same letters. Record an ordered axis digest
   independently of the content digest.
4. Bind each measurement to an endpoint, unit or named scale, conditions,
   direction, original value and missingness. A transformed value is an
   additional observation with a declared mapping.
5. A revision has a new identity and a directed link to earlier evidence.
   Reject unresolved or cyclic revision links inside a self-contained
   package. Keep explicitly external references distinguishable from
   missing internal records.

## Example dependency graph

```text
sequence S ──┬── input I1 ── prediction P1 ──┐
             └── input I2 ── prediction P2 ──┤── comparison C1
structure T ────────┤                       │
position map M ─────┘                       │
assay metadata A ───────────────────────────┘
```

Replacing M changes the structural evidence for P2. C1 needs review
because it used P2. P1 remains inspectable with its original inputs.
A new result using a corrected map is P3, never an in-place replacement
of P2. If the issue concerns only a display label, preserve the earlier
label and record a metadata correction separately.

## Optional export for a scientific consumer

The [offline index](evidence/evidence_index.md) and [snapshot](evidence/snapshot.md)
exercise the checkout studies. Their scope stops at these examples.
Revisit the following proposal when an operation needs portable artifacts.

Consider a local manifest with a versioned schema identifier, run identity,
subject table, evidence table, occurrences and typed dependency references.
Store small finite values inline. Store arrays, structures and large tables
by relative reference with byte length, media type, content hash and the
metadata needed to interpret each axis. For every map declare source,
destination, direction, coordinate origin, nullable entries and whether a
one-to-one relation is required. Keep units explicit.

A verifier needs a trusted comparison point for changes to the manifest
itself, such as a digest retained by the consumer. Internal consistency
alone cannot establish authenticity. Distinguish an unverified origin
from a verified artifact. Check structural references before computing
scientific comparisons. Avoid path traversal, implicit URL resolution,
executable deserialization and unrestricted memory allocation.

A reader should preserve original evidence on disk and create a new
manifest for a migration. Retain the old and new schema versions,
transformation record and losses. Reject unknown required semantics.
The [study fixture](evidence/observations.json) predates this proposal.
The [record semantics](records.md) define axes, coverage and outcome
dimensions. No production format has been frozen.
