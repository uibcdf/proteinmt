# ProteinMT

**Protein inference and design for MolI**

A scientist has two predictions for one protein. Both point to the same
function. One used a sequence, the other used a structure as well. Which
prediction depends on the structure? Would replacing it invalidate both?
Could the same experiment test the two claims?

ProteinMT is a proposed scientific component of MolSysSuite for questions
like these. Its remit extends from interpreting a supplied protein to
proposing new protein identities. Each result should explain what was
predicted, for which molecule, from which evidence and with what limitations.

**Current status — project definition and offline evidence.** This repository
contains the scientific charter, proposed contracts, a development plan and
a reproducible study. It has no installable library, validated predictors,
weights, stable API or release. Membership and technical adoption are pending
central review.

- Start with the [developer guide](devguide/README.md).
- Inspect the [two published predictions and the assay control](devguide/evidence/README.md).
- Review the [proposed functions](devguide/operations.md) and [delivery plan](devguide/roadmap.md).
- Track [scope evaluation](https://git.uibcdf.org/MolI/MolSysSuite/issues/145)
  and [local receiving](https://git.uibcdf.org/MolI/proteinmt/issues/1).

The intended audience includes scientists working directly with supplied
sequences or structures, methods developers and maintainers of consuming
software. Calling a scientific operation should never require an agent.
