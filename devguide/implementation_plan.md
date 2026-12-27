# Implementation plan for contributors

The [roadmap](roadmap.md) sets priorities. This plan breaks each phase
into reviewable deliveries. Issue IDs belong to owning repositories.
The labels below are planning references only. Before opening an
implementation queue entry, follow the [reporting protocol](reporting_protocol.md).

## Current work · phase 0

| Work | Owner and exit condition |
| --- | --- |
| Scope | [MolSysSuite #145](https://git.uibcdf.org/MolI/MolSysSuite/issues/145) records the independent use cases and ownership boundaries. |
| Project receiving | [ProteinMT #1](https://git.uibcdf.org/MolI/proteinmt/issues/1) retains evidence, review state and unresolved requirements. |
| Repository census | [MolI-git PR #54](https://git.uibcdf.org/MolI/MolI-git/pulls/54) records the private project. Verify current scope and role topics against the registry. |
| Foundation | [MolSysSuite #149](https://git.uibcdf.org/MolI/MolSysSuite/issues/149) registered ProteinMT. The common guide and [reporting tools](reporting_protocol.md#local-reports) are in place. Review the license, first manifest, optional tools and environments with the package owner. |

Review the first root manifest with MolSysSuite on arrival or by 31 January
2027. Do not create an importable placeholder, install a provider or imply
admission through a version number.

## Phase 1 · deliver a real evidence reader

**First decision.** Agree with a consumer on one versioned saved export,
a supported function claim and an independently retained reference.
If only printed examples exist, continue the study without claiming
provider format support.

| Unit of work | Depends on | Deliverable and proof |
| --- | --- | --- |
| 1A · Input agreement | Named consumer and source | Record schema, version, source rights, sample, units, occurrence semantics and explicit unsupported fields. |
| 1B · Identity | 1A | Bind source and effective inputs, IDs, dependency references and original axes. Reject swapped payloads, duplicate IDs and conflicting maps before rendering. |
| 1C · Persistence | 1B and admitted foundation | Implement one writer and reader for the reviewed manifest. Reopen from a relocated directory without model imports, network or external lookup. Reject modified and unsafe references. |
| 1D · Comparison | 1C | Describe evidence routes, incompatible endpoints and unavailable context. Return a reason for every blocked interpretation. |
| 1E · Correction | 1C and 1D | Revisit one changed structure map. Preserve the old result and independently unaffected observations. |
| 1F · Receiving | 1B–1E | Run installed tests and documentation examples with capture off and on. Have a consumer reopen artifacts in a fresh process, record exact revisions and verify limitations. |

Keep the file reader independent of Praxis. Its role in the current
demonstration is that of a consumer. Verify that ordinary imports stay
light and no model is fetched. A usable reader is a legitimate release
candidate for review even when a live provider remains unavailable.

## Phases 2 and 3 · first scientific capability

- **2A · Supplied family.** Review F1 with a real user. Implement only
  the agreed descriptive statistics and mappings after checking existing
  public tools. Require exact agreement on the [reference example](protein_families_and_evolution.md#first-worked-example)
  and an independent projection onto an original molecular axis.
- **2B · Inference.** Choose one A1 or A2 endpoint using applicability,
  independent data, cost and the [provider review](engine_integration_policy.md).
  Compare a transparent baseline, evaluate coverage and publish the
  limitations. If no provider qualifies, preserve the negative decision.
- **2C · Representation.** Implement R1 only if an independent consumer
  needs it. Test unknown input symbols, truncation and mixed lengths.
- **3A · Context.** Choose one B1/V2 endpoint. Complete the reference,
  state, units, uncertainty and sign controls before comparing methods.
- **3B · Generalization.** Extend to a second assay, family or representation
  only after recording the failure modes and independent validation of the
  first. Reassess ambiguous maps and domain exclusions.

## Phases 4 and 5 · candidate evidence and integration

Start with D1 and a supplied candidate ledger. Review constraints and
dispositions independently. D2 depends on a separately reviewed provider
and resource policy. D3 adds explicit partner evidence and consumer
receiving. Keep target-free and peptide routing controls. Review the
[handoffs](integration_with_molsyssuite.md) before proposing any new
shared capability.

## Done for each delivery

Record the scientific question, owner, input and output contracts, failure
cases, applicable dependencies, validation population, exact revisions
and limitations. Add user-facing examples and reproducible positive and
negative tests. Check installation, artifact identity, scientific attribution
and the Recorda boundary. Name environmental gaps and what would change
the assessment. Preserve the artifact reference needed for independent
review and remove disposable caches after the last run.
