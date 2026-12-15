# ProteinMT developer guide

**Current state.** Private project definition, proposed contracts and an
executed offline study. The first intended product is an independently
readable scientific result. No package, qualified predictor, weight
distribution or public API exists yet.

| Start here if you want to… | First reading | Next step |
| --- | --- | --- |
| Decide whether a request belongs here | [Scientific scope](scientific_scope.md) | [Responsibilities](boundaries.md) |
| Evaluate an existing protein | [Capability map](scientific_capabilities.md) | Choose a scientific area below |
| Develop a first operation | [Implementation plan](implementation_plan.md) | [Interface design](public_api_design.md) |
| Inspect what actually ran | [Reproduction](evidence/README.md) | [Controls](evidence/test_replay.py) |
| Assess a provider | [Inventory](engine_inventory.md) | [Integration review](engine_integration_policy.md) |
| Review scientific claims | [Validation](validation.md) | [Benchmarks](scientific_benchmarks.md) |

## Scientific areas

| Guide | Main question |
| --- | --- |
| [Families and evolution](protein_families_and_evolution.md) | How does the family sample, alignment or domain choice affect interpretation? |
| [Functional annotation](functional_annotation.md) | Which function, location or regional role has evidence and of what kind? |
| [Biophysical properties](biophysical_properties.md) | Which observables can be compared under which conditions? |
| [Variants and proteoforms](variants_and_proteoforms.md) | What changed in the sequence, construct, processed form or structural observation? |
| [Representations](protein_representations.md) | Which positions and contexts contributed to a vector or matrix? |
| [Design](protein_design.md) | Which identity was proposed and which requirements have independent support? |

## Engineering and coordination

- The [charter](charter.md) records the alternatives considered. Review
  [component exchanges](integration_with_molsyssuite.md) before adding
  a feature or a dependency.
- The [conceptual data model](conceptual_data_model.md) describes
  identities and relationships. [Records](records.md) defines the
  semantics of axes, evidence, status and comparisons.
- [Operations](operations.md) collects candidate functions.
  [Architecture](architecture.md) covers execution, privacy, optional
  engines, attribution and Recorda.
- [Reference use cases](reference_use_cases.md) connect scientific work
  to the [roadmap](roadmap.md) and its acceptance questions.
- Follow the [reporting protocol](reporting_protocol.md) and
  [contributor instructions](../AGENTS.md). The
  [central review](https://git.uibcdf.org/MolI/MolSysSuite/issues/145)
  owns suite scope. [ProteinMT #1](https://git.uibcdf.org/MolI/proteinmt/issues/1)
  owns local receiving.

## Evidence labels

**Observed** means that the specified control ran at the cited revisions.
**Proposed** means that an interface or responsibility is open to review.
**Qualified** requires independent scientific evidence in a stated domain.
No ProteinMT method currently has that status.

The upstream [scientific model census](https://git.uibcdf.org/MolI/molsysmt/src/commit/24c21895b39a86292441ef82caf1cbd0524093d4/devguide/scientific_models/README.md)
documents the original source review. The [local inventory](engine_inventory.md)
records the ProteinMT assessment. Source availability alone establishes
neither installation nor permission to redistribute.
