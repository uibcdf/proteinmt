# Scientific charter and component decision

**Recommendation · 15 December 2026.** Create one project, ProteinMT.
Propose it to MolSysSuite as a primary, active, incubating scientific
component with a future Python package. A private planning repository lets
the scope be reviewed before a package is generated. Only the central
[registry](https://git.uibcdf.org/MolI/MolSysSuite/src/branch/main/suite.toml)
can confer membership.

The [expanded remit](scientific_scope.md) includes interpretation of
supplied family evidence without a predictor. The [capability map](scientific_capabilities.md)
ties each proposed area to a first check.

## What the scientist can ask

1. **What might this protein do?** Start with an exact sequence from a
   collaborator, a defined construct or a structure with a checked map.
   Ask for evidence about a function, local role or property. Retain the
   task definition and model limitations even if the result is empty.
2. **Which evidence supports that statement?** Compare a sequence result
   with a structure-conditioned one. Inspect the actual input positions,
   sources, model revisions and coverage. Explain which statements survive
   a corrected structure or a changed construct.
3. **What changes under a supplied variant?** Establish a reference and
   endpoint. Keep sequence compatibility, folding stability, expression
   and measured activity distinct. A comparison can be indeterminate.
4. **What protein identities could satisfy a stated design brief?**
   Represent a parent when one exists, the allowed changes, fixed features,
   proposals and unmet constraints. New identities may be assessed later
   by several independent specialists. Preserve unsuccessful proposals
   and the original parent.
5. **What can be inferred from a protein family?** Compare supplied
   aligned regions, distinguish conserved positions from poor coverage
   and identify evidence sensitive to the choice of reference.

A single sequence without a database accession is a valid subject. One
accession can describe several construct choices. Identical sequences can
belong to different occurrences, conditions or studies. The common product
is an inspectable scientific result that can be read after the model and
its environment have disappeared.

## Evidence for an independent domain

**Observed.** In the [offline study](evidence/README.md) a Praxis consumer
reopened two published function predictions for 1S3P in reverse input order.
The function label and displayed identifier alone would have merged them.
A second use compared catalogue entries for the same sequence. The meanings
of their endpoints differed. The problem persists even with perfect
sequence correspondence. Both uses are meaningful without a design step.

The consumer is a study using real public Praxis classes. Its local rules
are experimental. No adoption by a production Praxis protocol, user demand
estimate or prediction accuracy follows from these controls.

| Option | Supplied-protein inference | General protein proposals | Cost and conclusion |
| --- | --- | --- | --- |
| Existing components only | Retrieval, molecular structure and analysis are available. A consumer still has to interpret the model's task, evidence and measurement context. | No common owner for independent protein proposals was identified in the review. | Lowest setup cost. Prefer this if these semantics prove specific to one project. |
| ProteinDesignMT | Would require another owner or broaden the stated remit. | Clear design remit. | Too narrow for both observed uses. |
| DesignMT across molecule classes | Would still leave inference on existing proteins unassigned. | Could share operations if constraints and failure semantics coincide across classes. | Current overlap is largely execution and records. Keep these in existing tools. |
| **ProteinMT** | Owns standalone inference and explicit scientific comparison limits. | Can reuse the same evidence for proposals without requiring a partner or design step. | One new review and validation burden. Preferred for the independent protein questions. |
| ProteinMT plus DesignMT | Covers inference. | Adds another boundary for proposals. | Defer until two molecular domains need the same independently testable design operation. |

The [original comparison](https://git.uibcdf.org/MolI/molsysmt/src/commit/24c21895b39a86292441ef82caf1cbd0524093d4/devguide/scientific_models/ownership.md#three-ways-to-organise-design)
also considered existing components and peptide design. A separate AI runtime
repository would need independent justification. Sharing a checkpoint
format, GPU or model family is insufficient.

## Competencies and limits

- Own the meaning and validation of protein-level predictions, residue-level
  predictions and protein-specific model representations that a caller
  can use independently.
- Preserve sequence context, evidence route, model applicability, missing
  information and the conditions of comparisons. Permit disagreement.
- Describe protein variation and candidate ancestry independently of how
  a molecular structure is generated, fitted or relaxed.
- Eventually support protein redesign, new protein proposals and protein
  binders. Treat partner-specific measurements as delegated evidence.
- Allow several methods to answer the same question. Document their units,
  training overlap, known limits and unsupported cases without silently
  averaging their outputs.

ProteinMT must leave source curation, molecular storage, experimental
truth, study policy, resource scheduling and project decisions with their
[respective owners](boundaries.md). A high model score cannot establish
a measured function, a viable candidate or a clinical interpretation.

## When to change this recommendation

Reconsider independent implementation if two real consumers can obtain
the same checked results entirely through existing public tools, if only
source lookup is requested, or if the scientific validation work has no
owner. Review shared design infrastructure when a second specialist can
demonstrate the same scientific contract and negative controls. Keep a
provider provisional if its training scope or inputs cannot be audited.
These conditions apply independently to membership, specific engines
and the maturity of each operation.
