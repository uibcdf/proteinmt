# Scientific charter and component decision

## Proposed definition

ProteinMT is an incubating scientific component of MolSysSuite dedicated
to the computational characterization, interpretation, prediction and
design of proteins. It studies how sequence, structure, evolution and
molecular context relate to protein properties and function.

Its purpose is to help scientists understand existing proteins, investigate
the consequences of protein variation, and design and assess new proteins
for biological, biotechnological and pharmaceutical applications.

A scientist can start with a MolSysMT system, an exact local sequence,
an aligned family, several protein forms or a design problem with no
parent. See the [scientific scope](scientific_scope.md) and
[capability map](scientific_capabilities.md).

## Component decision

**Recommendation · 15 December 2026.** Create one project, ProteinMT.
Propose it to MolSysSuite as a primary, active, incubating scientific
component with a future Python package. A private planning repository lets
the scope be reviewed before a package is generated. Only the central
[registry](https://git.uibcdf.org/MolI/MolSysSuite/src/branch/main/suite.toml)
can confer membership.

**Scope refinement · 27 December 2026.** Evaluate direct characterization,
family analysis and interpretation of differences between forms in
parallel. Give each a question that stands on its own. Keep design
requirements independent of the computational plan used to test them.
The [roadmap](roadmap.md) describes the admission and scientific decisions.

**Registration and package · 28 December 2026.** [MolSysSuite](https://git.uibcdf.org/MolI/MolSysSuite/src/commit/20166aa343637df56fb214ebada4d941edb8f626/suite.toml)
registered ProteinMT as an active, incubating primary scientific
component. The [Python API](../docs/api.md) covers characterization,
family profiles, forms and folding evidence. Registration does not
qualify a scientific method.

## What the scientist can ask

1. **How is this protein organized?** Start with one selected protein.
   Locate a region in its molecular context, inspect the evidence for
   its boundaries and explain any interruption in coverage. No family
   alignment or database entry is needed.
2. **Where does this protein fit in its family?** Explain a pattern in a
   supplied alignment, locate it on a selected molecular copy and show
   which apparent differences arise from sampling or missing coordinates.
3. **What might this protein do and how might it behave?** Characterize
   a protein, domain or region under explicit conditions. Include the case
   of a new sequence with no structure, accession or known relatives.
4. **What changes between these forms?** Identify the difference, assess
   comparable observations and distinguish them from a prediction for an
   unmeasured variant. State when attribution remains unresolved.
5. **Which protein could serve this purpose?** Evaluate supplied candidates,
   redesign a region or propose new identities from a brief. Keep parentless
   design possible. Test the requirements for the complete product separately
   from those for each of its components.

The defining contribution is a protein-specific calculation, interpretation
or proposal a scientist can use directly. Reuse MolSysMT for molecular
operations and Sabueso for existing knowledge, including local curated
reports. Preserve enough information to inspect each scientific result.
Retrieval, general records management and project history have
[other owners](boundaries.md).

## Evidence for an independent domain

**Observed.** The [local 1TCD control](protein_characterization.md#run-the-molecular-control)
uses existing MolSysMT tools to compare assignments on two copies.
It establishes a baseline for deciding whether a region-level answer
adds enough scientific value to expose a ProteinMT operation.

In the [family example](evidence/family_profile.md), counting
a repeated observation twice changes a tie to a majority. Counting by
documented sample restores the tie. The small molecular example connects
columns to groups with MolSysMT. The [two-copy family case](reference_use_cases.md#one-family-two-molecular-copies)
remains a proposal for a scientist's system.

In the [offline study](evidence/README.md) a Praxis consumer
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

- Interpret the organization of protein regions, family statistics and
  domain support. Define and validate predictions for proteins and
  individual residues, along with independently useful representations.
- Preserve sequence context, evidence route, model applicability, missing
  information and the conditions of comparisons. Permit disagreement.
- Describe protein variation and candidate ancestry independently of how
  a molecular structure is generated, fitted or relaxed.
- Support independent assessment of supplied designs, regional redesign
  and proposals for new proteins, including protein binders. Delegate
  partner-specific assessments to BindingMT.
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
