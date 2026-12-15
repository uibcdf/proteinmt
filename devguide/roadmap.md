# Development plan

The aim is a protein specialist useful both as a standalone scientific tool
and as a provider to other components. The order below favors a narrow,
auditable first use. Milestones describe evidence, not release dates.

The [implementation plan](implementation_plan.md) defines delivery units
and the [reference cases](reference_use_cases.md) connect them to users.

## 0 · Scope and project identity

**Observed.** The [scope review](charter.md) and [offline study](evidence/README.md)
support a documentation-first project. The study covers interpretation,
position identity and measurement context. It does not establish that a
new predictor is accurate or in demand.

**Pending.** Review the charter and handoffs with the owners in
[MolSysSuite #145](https://git.uibcdf.org/MolI/MolSysSuite/issues/145).
Track local work in [ProteinMT #1](https://git.uibcdf.org/MolI/proteinmt/issues/1).
Register an accepted member, guide relationship and pending reviews before
generating the official starter from published policy and admission commits.
Preserve the project history. Confirm the installed identity and the local
reporting, ecosystem, compatibility and distribution controls separately.
No model installation is required for this milestone.

## 1 · Independent offline reader

**User story.** An investigator receives two prediction outputs and an
updated structural map. They must be able to explain which previous
observations still apply without rerunning inference.

- Agree with a consumer on one real source format and one task. Freeze
  provenance, missing facts and limitations. Avoid a generic plugin system.
- Deliver local read, evidence verification and a scoped comparison.
  Distinguish source records from generated predictions.
- Ask an independent consumer to reopen reordered observations, two
  identical labels, repeated proteins and an incomplete result. Exercise
  the map swap, changed source, unsupported schema and missing artifact.
- Confirm the installed reader runs offline without the engine and that
  optional Recorda capture remains inspectable. Publish an executable
  tutorial and the failure cases.

**Exit.** A user can identify both occurrences, their evidence and all
blocked conclusions. No model runtime is needed for that result.

## 2 · Family interpretation and one qualified inference task

First review a supplied alignment with the [family projection control](protein_families_and_evolution.md).
The descriptive calculation can be assessed independently of provider
availability. It does not require a database search.

Select a function or position task with a real consumer, a tractable local
provider, independently checkable labels and an appropriate baseline.
Document the alternative of retrieving existing predictions from Sabueso.
Review rights, supported environments, checkpoint availability and resource
cost before running a method.

**Exit.** A bounded local experiment, reproducible score definition, honest
coverage and a [qualification record](validation.md#qualification-record)
exist. The saved result reopens on a separate machine or clean environment.
A negative result can close a provider evaluation.

## 3 · Properties and supplied variants

Start with one endpoint and matched references. Extend to a second
measurement context on the same protein. Test incompatible assays, sign
and unit conventions, unsupported combinations, missing reference positions
and abstention. Compare a baseline with the candidate and report
uncertainty by protein. Assess whether a reusable representation has a
genuine independent consumer.

**Exit.** A user can explain the meaning of a difference, identify its
reference and limitations, and locate cases where comparison was refused.
The result cannot silently become an affinity or clinical claim.

## 4 · General protein proposals

Begin with a supplied parent or mapped backbone and a reviewable brief.
Verify explicit constraints, ancestry, copies, unassessed requirements,
budget and failures independently of generation. Separate proposal from
evaluation so archived candidates can be assessed again. Extend to
parentless designs only when their distinct evidence can be verified.

**Exit.** Independent controls show that disallowed changes are visible,
unassessed requirements survive and generated scores remain distinguishable
from external evidence. A consumer can inspect a failed search as readily
as a successful one.

## 5 · Cross-component studies

Support a protein proposal with optional partner context, then delegate
association assessment to BindingMT. Demonstrate a second workflow with
no partner and one peptide request routed to PeptideMT. Preserve common
evidence so confidence is not counted twice. Assess the need for ensemble,
membrane or allosteric context with the relevant specialists. Praxis
owns the study protocol and the project owns selection.

**Exit.** Each provider can explain its result independently. An absent
optional specialist leaves a visible gap. Review the dependency graph
and scientific ownership again before creating any shared design component.

## Deferred decisions

No engine, code license, distribution channel, package version or support
matrix is selected by this plan. A universal design language, model server,
agent interface, persistent knowledge service and project scheduler have no
demonstrated need inside ProteinMT. Document the independent use that
would change any of those decisions before expanding scope.
