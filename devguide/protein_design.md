# Protein design and assessment

**Scientific aim.** Help scientists design proteins and enzymes for an
intended use, redesign a region of a supplied protein and compare
alternatives against a biological or technological purpose. A scientist
can start with a brief, a parent, a structural reference or proposals
from another laboratory. The first design review uses
[an enzyme with a history](scientific_vision.md#first-design-review).

Review the brief during [phase 0](implementation_plan.md#first-reviews).
Check whether early results can address a requirement about a candidate
as well as about an existing protein. Include a brief with no parent.
Assessing a supplied proposal, proposing a new identity and evaluating
a complete product have separate acceptance checks.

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
already fixed belongs to BindingMT for association questions. MolSysMT
retains molecular editing, correspondence and local reconstruction.
[ModelMT](integration_with_molsyssuite.md#working-with-modelmt) is the
proposed partner for structural hypotheses and model assessment.

## Regional redesign

**Design question (D4).** A team has an existing enzyme and wants a
different property while retaining the functions that make the parent
useful. Its brief permits changes only within a named region. The desired
effect may concern the whole protein. Keep the region open to change,
the scope of each observation and the intended product distinct.

Review three claims separately for every proposal.

| Claim | What the reviewer should see | Example of an unresolved case |
| --- | --- | --- |
| The proposal respected the permitted scope | Exact parent form and occurrence, region definition, actual differences and mapping evidence | Two copies fit the same region label. |
| The intended property changed | The requested endpoint, reference, conditions, prediction and any independent observation | A forecast exists but the corresponding measurement is absent. |
| Required properties were preserved | Each retained requirement and its own evidence on the proposed form | Only the parent was assessed. |

An out-of-scope change remains visible even if a reported property is
favorable. A later correction to the region map reopens the scope check.
It leaves measurements linked to independently identified samples intact.
Review the same questions for a supplied proposal before considering a
generation provider.

## Collaboration with PeptideMT

**Product question (D5).** A laboratory is comparing [three formats for
one purpose](scientific_vision.md#one-purpose-three-molecular-formats).
It has evidence about a free peptide and is considering a protein reagent
containing the same segment. What can each team reuse? Begin with the
molecular form and the requested scientific result. Chain length alone
cannot settle ownership.

| Product or question | Lead | What the other team can reuse |
| --- | --- | --- |
| A free or released peptide, including a peptide binder | PeptideMT | ProteinMT can link the peptide assessment to the stated parent and processing record. |
| A protein carrying one or more copies of a peptide segment | ProteinMT | PeptideMT can refer to the exact parent revision, positions and context when assessing a separately specified peptide. |
| A precursor and its mature products | ProteinMT for the precursor and protein forms, PeptideMT for peptide products | Both retain source evidence for processing and the occurrence map. An unknown processing event remains unresolved. |
| A peptide associated with a specified protein | BindingMT for association | Both design teams can cite one result with the same participant identities and roles. |
| A folded protein proposed as the product | ProteinMT | Peptide evidence can remain linked as context. Assessments of the complete protein use the complete identity. |

**First joint review.** Give the reviewer an archived PeptideMT
assessment, a protein with two occurrences of the same segment and an
independent observation on the complete product. Follow the
[saved assessment reference](integration_with_molsyssuite.md#peptide-assessments)
to the original peptide. Exchange the labels of the two occurrences and
repeat. Require two distinguishable placements and one original peptide
assessment. If one placement is ambiguous, preserve the other. If the
whole-product observation is removed, the whole-product claim must become
unassessed even though the isolated peptide result remains available.

The converse review starts from the protein and asks for evidence about
a separately identified peptide product. PeptideMT can use the approved
source reference and the MolSysMT map without inheriting a protein score.
Neither library needs to import the other to read its own saved results.

## Anatomy of a brief

Follow the conceptual separation reviewed in
[PeptideMT D09](https://git.uibcdf.org/MolI/peptidemt/src/commit/f2a0d160b8c7d7b42e03df7ce2535a23f46eab28/devguide/architecture_alternatives.md#L46).
A reviewer should be able to answer three questions independently.
These are roles in the design process. They impose no shared Python
classes, file formats or dependency on PeptideMT.

| Question | Record | What changes its identity? |
| --- | --- | --- |
| What would count as meeting the purpose? | **Scientific problem** or brief. Intended use, subjects and forms, parent or explicit parentless origin, fixed scope, desired and retained properties, mandatory requirements, preferences and necessary independent evidence. | A changed requirement, reference, product form or definition of success revises the problem. |
| How will this question be addressed? | **Computational plan.** Problem reference, chosen methods, supported subjects, resource budget, settings, execution limits and handling of unavailable methods. | A different method, setting or computational budget requires a revised plan. The question can stay fixed. |
| What actually happened? | **Execution and results.** Plan reference, effective inputs and settings, provider revisions, attempts, omissions, failures, identities and results with their original evidence. | A new attempt receives its own identity even when the plan is unchanged. |

Define the required scientific observation in the problem. Bind the
specific implementation in the plan. A missing method can make a plan
infeasible. Preserve the requirement and explain the limitation. A change
in what the property means requires a new problem, even if the software
stays the same.

Give each requirement an identifier, subject, reference axis where
applicable, conditions, acceptance criterion and evidence needed. Identify
who may resolve a conflict. Distinguish a contradictory problem from an
unavailable assessment or a failed attempt. Use the [requirement states](records.md#outcome-dimensions)
to retain disagreements and unsupported claims.

### Reviewing a change

Keep the [enzyme question](#reviewing-an-enzyme-brief) fixed and compare
the following changes one at a time.

| Change | What a scientist should recover |
| --- | --- |
| A second reviewer has a different computational budget | Two plans for the same problem. A budget exhausted before an assessment leaves that requirement unevaluated. |
| A colleague repeats the same plan | Two executions. Shared observations still count once. |
| A withheld reading arrives for the same form | A new assessment that cites the reading. The problem, candidate and original forecast survive. |
| The study changes a required property | A new problem revision. Existing observations remain usable where their scope permits. |
| A scientist brings only a candidate and a brief | An assessment of the available evidence. Leave the unknown generation history explicit. |

ProteinMT defines the protein question and returns scientific results.
Praxis can define a reusable protocol and compare methods. Recorda can
capture execution facts. Nextia or the project owner records study
decisions. An independent assessment of a supplied candidate requires
no reconstruction of a generator or a fictitious run.

## Candidate ledger

Use separate keys for request, attempt, emitted candidate, sequence
identity, structure and assessment. Preserve provider order, stable
candidate ID, output index and any later ranking. An emitted candidate
may be retained with invalid evidence. A failed attempt need not emit a
candidate. Deduplicated calculations must map back to all occurrences.
Do not count repeats as independent proposals.

A new design assessment can refer to an unchanged candidate.
A changed sequence creates a new candidate linked to its parent.

## Reviewing an enzyme brief

**Illustrative records for discussion.** Use the [matched readings](variants_and_proteoforms.md#observed-and-predicted-effects)
and two supplied proposals. The brief asks whether changes stay within
the named region, whether the observed reading exceeds the parent's on
the same scale and whether a second property is retained. Each question
needs its own evidence. The comparison is descriptive. No uncertainty
estimate or biological performance threshold is supplied.

| Record | Parent | Candidate X | Candidate Y |
| --- | --- | --- | --- |
| Verified form | P | X | Y |
| Scope of changes relative to P | Reference | Within the region | Changes inside and one outside the region |
| Archived forecast relative to P | Reference | Decrease | Unavailable |
| Matched reading in the first review | 10 | Withheld | 13 |
| Independent check of the retained property | Reference | Missing | Satisfied |

**First review.** Y differs from P by +3 but violates the permitted
scope. The comparison covers the entire form Y. It cannot isolate the
contribution of the named region. X has a forecast and two open measurement
questions. Neither proposal has support for every requirement.

**Second review.** Reveal a matched reading of 12 for X. The observed
difference is +2, opposite to the forecast. Retention remains unknown.
If the new reading instead describes a different assay with no established
equivalence, keep the reading and withhold the contrast. Y is unchanged
in both cases.

**Check the conclusion.** Give X an independent record confirming the
retained property under the brief. All three descriptive requirements
now have support for X. The disagreement with the forecast remains. A
review that always withholds judgment would miss this positive control.
Praxis defines the study method. The project decides what to advance.

### Executed review of the supplied proposals

**29 December 2026.** [Lesson 20](../docs/cookbook/20_design_review.md)
and the [scope tests](evidence/test_design_scope.py) reproduce the
illustrative records above using `pmt.design.assess_design`. The parent
interval is `[1, 2)` on a zero-based sequence axis. X has one deletion
inside it. For Y the comparison also finds a change at `[3, 4)`.
Widening the interval to `[1, 4)` in a new brief changes Y's scope
assessment and preserves its two measurement results.

The retention control uses a separate binary reading with a lower
limit of one. The [core tests](../tests/test_design.py) also cover an
absolute requirement without a parent, contrary observations, missing
evidence and a requirement excluded with a reason. The two teaching
proposals exercise the logic of the review. A historical enzyme study
and independent evidence of utility remain pending.

### Historical measurements and a product review

**31 December 2026.** [Lesson 30](../docs/cookbook/30_enzyme_review.md)
uses the published yeast TIM measurements under a retrospective
brief. [Physical difference limits](../docs/api.md#physical-differences-and-attempt-history)
retain the actual observation, order and conditions. A revision to
the brief remains distinct from a new attempt. The [tests](../tests/test_design_properties.py)
exercise unsuccessful attempts, source identity and one-sided limits.

[Lesson 31](../docs/cookbook/31_peptide_product.md) reopens the
PeptideMT snapshot and checks the whole product with `assess_design`.
The [evidence record](evidence/milestones.md#product-and-component)
describes the limits of this synthetic control.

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
