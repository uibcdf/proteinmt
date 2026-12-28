# ProteinMT

[![MolSysSuite: Scientific Component](https://img.shields.io/badge/MolSysSuite-scientific%20component-0b7285?labelColor=24292f)](https://github.com/uibcdf/molsyssuite/blob/main/devguide/repository_badges.md#scientific-component)

**Protein characterization, inference and design for MolI**

A scientist has two predictions for one protein. Both point to the same
function. One used a sequence, the other used a structure as well. Which
prediction depends on the structure? Would replacing it invalidate both?
Could the same experiment test the two claims?

ProteinMT is an incubating scientific component of MolSysSuite for questions
like these. Its proposed scope includes family and evolutionary analysis,
functional annotation, biophysical properties, variants and proteoforms,
learned representations and protein design. Each result should explain what was
predicted, for which molecule, from which evidence and with what limitations.

**Current status — project definition and offline evidence.** This repository
contains the scientific charter, proposed contracts, a development plan and
a reproducible study. It has no installable library, validated predictors,
weights, stable API or release. MolSysSuite [approved membership](https://git.uibcdf.org/MolI/MolSysSuite/src/commit/934d3b2ef2c6f9b91b2a41e992d417c671a1f390/devguide/rollouts/component_admissions_20261227.md#proteinmt).
The [reporting tools](devguide/reporting_protocol.md#local-reports) are available for local work.

- Start with the [developer guide](devguide/README.md) and
  [scientific capabilities](devguide/scientific_capabilities.md).
- Explore [reference cases](devguide/reference_use_cases.md) or
  [provider assessments](devguide/engine_inventory.md).
- Inspect the [two published predictions and the assay control](devguide/evidence/README.md).
- Review the [proposed functions](devguide/operations.md) and [implementation plan](devguide/implementation_plan.md).
- Track [scope evaluation](https://git.uibcdf.org/MolI/MolSysSuite/issues/145)
  and [local receiving](https://git.uibcdf.org/MolI/proteinmt/issues/1).

The intended audience includes scientists working directly with supplied
sequences or structures, methods developers and maintainers of consuming
software. Calling a scientific operation should never require an agent.
