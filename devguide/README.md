# ProteinMT developer guide

Read the first two documents to decide whether a request belongs here.
The next four define the proposed behavior. The final two describe the
development sequence and the evidence available today.

| Guide | Decision it supports |
| --- | --- |
| [Scientific charter and decision](charter.md) | Why a protein specialist, which problems to accept and what could reverse the decision |
| [Responsibilities and handoffs](boundaries.md) | Which component owns a result, including mixed protein, peptide and complex requests |
| [Public operations](operations.md) | Proposed inputs, outputs, examples, errors and capabilities |
| [Evidence and data contracts](records.md) | Identity, positions, variant references, assay context, uncertainty, comparability and offline replay |
| [Architecture and providers](architecture.md) | Dependency direction, optional engines, local execution, privacy, resource use and Recorda |
| [Scientific validation](validation.md) | Controls, independent references, metrics and claim limits for each task |
| [Roadmap](roadmap.md) | First deliverables, deferred features and conditions for advancing |
| [Reproduction and observations](evidence/README.md) | The executed 1S3P and assay controls using MolSysMT and Praxis |

## How to read this guide

**Observed** means that the specified control was run at the cited revisions.
**Proposed** means that an interface or responsibility is open to review.
**Qualified** would require independent scientific evidence in a stated
domain. No ProteinMT method currently has that status.

The [central review](https://git.uibcdf.org/MolI/MolSysSuite/issues/145)
owns suite scope. [ProteinMT #1](https://git.uibcdf.org/MolI/proteinmt/issues/1)
owns local receiving. See the [reporting protocol](reporting_protocol.md)
and [contributor instructions](../AGENTS.md).

The upstream [scientific model census](https://git.uibcdf.org/MolI/molsysmt/src/commit/24c21895b39a86292441ef82caf1cbd0524093d4/devguide/scientific_models/README.md)
documents the source review. Keep implementation status in the owning
component. A provider's presence in a survey establishes no installation
or license grant.
