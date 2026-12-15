# Protein design and assessment

**Proposed remit.** Represent the scientific request, its candidate
identities and the evidence for each requirement. The first development
case is reviewing an existing proposal. This preserves the distinction
between generating an output and independently assessing it.

## Problem classes

| Brief | Identity anchors | What requires a separate check |
| --- | --- | --- |
| Sequence proposal on a supplied backbone | Backbone digest, covered positions and allowed changes | Parent correspondence, coverage and structural evidence |
| Redesign of a supplied protein | Parent occurrence, reference form and authorized scope | All changes, retained features and parent control |
| New protein without a parent | Explicit parentless origin and brief revision | Distinct identity, evidence scope and unmet requirements |
| Constrained proposal | Independently named constraints and their definitions | Each requirement, including exclusions and conflicts |
| Protein proposal with a named partner | Immutable partner occurrence, role and intended context | BindingMT assessment of specified participants and evidence independence |
| Review of an existing candidate | Candidate version and applicable brief | Independent reassessment without invoking generation |

A peptide, including a binder without another functional requirement,
belongs to PeptideMT. A supplied complex whose partner identities are
already fixed belongs to BindingMT. MolSysMT retains structural modeling
for supplied sequences and application of explicitly requested edits.
A joint provider may emit coordinates alongside a new protein proposal.
Preserve that common generation event across the handoff.

## Anatomy of a brief

1. State the scientific purpose, owner, permitted use and scope. Mark the
   reference as supplied or explicitly absent. Preserve the original
   parent and every target independently.
2. Give each requirement a stable identifier, subject, reference axis,
   allowed change, evidence needed and assessment method. Distinguish
   mandatory constraints, preferences and descriptive observations.
3. Declare who is authorized to interpret conflicting objectives and which
   checks require independent evidence. Record resource limits and the
   reporting policy for failed, repeated and incomplete proposals.
4. Validate consistency before execution. Unknown mapping, mutually
   exclusive requirements and unavailable evidence require distinct
   outcomes. Revising a brief creates a new identity.

## Candidate ledger

Use separate keys for request, attempt, emitted candidate, sequence
identity, structure and assessment. Preserve provider order, stable
candidate ID, output index and any later ranking. An emitted candidate
may be retained with invalid evidence. A failed attempt need not emit a
candidate. Deduplicated calculations must map back to all occurrences.
Do not count repeats as independent proposals.

Illustrative review of already supplied records with no generation step:

| Requirement | Parent | Candidate X | Candidate Y |
| --- | --- | --- | --- |
| Unchanged protected positions | reference | satisfied | violated at one mapped position |
| Required independent assessment | available | unevaluated | available |
| Input identity verified | satisfied | satisfied | satisfied |

Candidate X still lacks evidence. Candidate Y has a documented violation
even if other observations are favorable. Retain both. Praxis and the
project own the decision to proceed. A design assessment may be updated
without changing candidate identity. A changed sequence creates a new
candidate linked to its parent.

## Scientific controls

Preserve original and independent observations, shared model ancestry,
uncertainty, missing requirements and reasons. Report constraint coverage,
identity diversity, unsuccessful attempts and budget consumption alongside
any reported successes. Keep generator confidence separate from independent
validation. A zero-result batch can mean no proposal, a failed execution,
invalid output or no candidate meeting a study rule. These require separate
denominators.

Review privacy, permitted use, applicable institutional oversight and
provider terms before proposing a live capability. Begin with non-executing
evidence review. See [benchmark D1](scientific_benchmarks.md#d1-candidate-review)
and the [engine integration policy](engine_integration_policy.md).
