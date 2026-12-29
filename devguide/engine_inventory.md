# Engine and resource inventory

**Desk review · 15 December 2026.** A candidate can be a method, evidence
source, framework or benchmark. These categories confer different
responsibilities. No model was installed, run or qualified by this review.
The [offline study](evidence/README.md) used published DeepFRI examples and
ProteinGym metadata. The [integration policy](engine_integration_policy.md)
defines what a runtime evaluation must add.

## Current priority · 27 December 2026

The [roadmap](roadmap.md#what-to-do-first) supersedes the order in the
original survey. Review [structural regions](protein_characterization.md),
family statistics and differences between supplied forms independently.
No predictive model or export format is required. For the
first new prediction review, consider a [single-sequence position profile](scientific_benchmarks.md#single-sequence-profile)
once the endpoint, independent reference, consumer and rights are clear.
The historical entries below record candidate uses at the time of review.
Use the [capability map](scientific_capabilities.md) for current tasks.

The [folding and stability review](folding_and_stability.md) adds
candidate evidence from K-Pro and Start2Fold, early protection from
EFoldMine, and [alternative approaches to ΔΔG](folding_and_stability.md#methods-worth-comparing).
This is a literature comparison. No new provider or dataset was acquired.

## Disorder prediction follow-up · 28 December 2026

The [CAID3 comparison](evidence/caid_disorder.md) uses archived
Metapredict-v3 and AIUPred outputs. The exact sequence check found
a U/C difference affecting one entire profile. After the [initial review](evidence/caid_disorder.md#local-provider-decision),
the [installed CPU check](evidence/metapredict_check.md) reproduced
one profile from two sources of the same 5IP4 construct and verified
the direct and FASTA behavior for U. Independent evaluation of this
build remains open. The package has no dependency on either method.

## Original first cycle · 15 December 2026

1. Prioritize a verified local read of an agreed function prediction
   export. Keep the printed 1S3P example as a limited control.
2. Exercise the [alignment example](protein_families_and_evolution.md)
   before selecting a family search provider. Use already supplied
   alignments and document what a search would add.
3. Compare the feasibility of one position task with a simple baseline.
   Review metapredict and an alternative with the same endpoint. Consider
   a compact representation only if it serves a defined consumer.
4. Keep structure generation for supplied sequences in MolSysMT. Defer
   design execution, remote services and shared frameworks until the
   proposal and evidence contracts are independently reviewed.

**Subsequent scope review.** Item 4 records the original proposal.
[ModelMT is now under review](integration_with_molsyssuite.md#working-with-modelmt)
for structure generation and assessment. The current MolSysMT reader
retains its existing scope. No provider transfer is assumed.

## Repository survey

Each project link identifies the official source reviewed. The license
column transcribes GitHub's `license.spdx_id` repository metadata. The
date is the UTC day of `pushed_at`, which may concern any branch.
Only repositories marked archived reported that flag. Activity alone
cannot establish maintenance quality. `NOASSERTION` leaves license
identification unresolved. These fields describe repository metadata.
They grant no permissions for software, weights, training data, reference
databases, outputs or redistribution. Review the actual terms of the
selected revisions independently.

| Source | Role and proposed use | Code metadata | Latest observed push | First decision or missing evidence |
| --- | --- | --- | --- | --- |
| [HMMER](https://github.com/EddyRivasLab/hmmer) | F2 · Profile matches | NOASSERTION | 2026-12-15 | Local executable and reference profiles. Preserve model release, interval, search scope and score definition. Verify fragment handling. |
| [InterProScan 6](https://github.com/ebi-pf-team/interproscan6) | F2/A1 · Signature and domain evidence | Apache-2.0 | 2026-12-15 | Review local runtime, member databases and terms separately. Check overlapping domains and label provenance. Sabueso retains source lookup. |
| [MMseqs2](https://github.com/soedinglab/MMseqs2) | F1 · Similarity and clustering evidence | MIT | 2026-12-15 | Evaluate a supplied hit table first. Keep database identity, coverage and redundancy policy. Delegate acquisition. |
| [Foldseek](https://github.com/steineggerlab/foldseek) | F2 · Structural search evidence | GPL-3.0 | 2026-12-07 | Require compatible structure and index identity and domain spans. Separate structural matches from evolutionary claims. |
| [DeepFRI](https://github.com/flatironinstitute/DeepFRI) | E1 · Function score readback | BSD-3-Clause | 2023-03-24 | Published examples used. The printed evidence is incomplete. Select a native export with known axes before attempting a general reader. |
| [ProteInfer](https://github.com/google-research/proteinfer) | A1 · Sequence function baseline | Apache-2.0 | 2026-03-11 | Check label release, saved model format, framework and local availability. Contrast source labels with model predictions. |
| [DeepGO-SE](https://github.com/bio-ontology-research-group/deepgo2) | A1 · Ontology-aware prediction | BSD-3-Clause | 2026-10-27 | Fix ontology revision, learned versus derived terms and checkpoint. Evaluate changing the graph while keeping the source evidence. |
| [ESM-2 and ESM-1v](https://github.com/Biohub/esm-archive) | R1/V2 · Historical reference | MIT | 2024-02-07 · archived | Separate embedding and variant-score definitions. Verify weights, runtime and truncation. Keep archival status visible. |
| [ProtTrans / ProtT5](https://github.com/agemagician/ProtTrans) | R1 · Alternate representation | MIT | 2025-05-22 | Check token normalization, header collisions, attention masks and memory before choosing a checkpoint. |
| [ESMC](https://github.com/Biohub/esm) | R2 · Representation alternative | NOASSERTION | 2026-12-04 | Distinguish locally available models from services. Check access conditions, weights and device support per release. |
| [metapredict](https://github.com/idptools/metapredict) | A2 · Local disorder predictions | MIT | 2026-11-25 | Potential first local feasibility check. Require a fixed model, reference labels, interpretable position scores and coverage. |
| [VESPA](https://github.com/Rostlab/VESPA) | V2 · Supplied variant interpretation | AGPL-3.0 | 2024-03-04 | Preserve language-model dependencies and reference alphabet. Compare per-position conservation and change-specific outputs separately. |
| [AlphaMissense](https://github.com/google-deepmind/alphamissense) | V2 · Retrieved predictions | Apache-2.0 | 2024-03-13 · archived | Prefer existing Sabueso records. Preserve version, reference and unsupported variants. No runtime or clinical use proposed. |
| [ThermoMPNN](https://github.com/Kuhlman-Lab/ThermoMPNN) | B2 · Folding stability changes | MIT | 2026-09-09 | Validate structural mapping, state convention, units, evaluation overlap and signed reference before comparing. |
| [ProteinMPNN](https://github.com/dauparas/ProteinMPNN) | D1 · Review a sequence proposal | MIT | 2024-08-14 | Begin with previously saved output. Require exact parent, mapping, constraints and independent checks of retained positions. |
| [LigandMPNN](https://github.com/dauparas/LigandMPNN) | D1 · Context-dependent proposals | MIT | 2025-02-06 | Preserve context identity and atom coverage. Separate partner evidence and independent evaluation. |
| [RFdiffusion](https://github.com/RosettaCommons/RFdiffusion) | D2 · Structural proposals | NOASSERTION | 2026-10-28 | Deferred. Require a documented independent use, model asset review and an identity ledger before any adapter decision. |
| [RFD4-Proteina](https://github.com/RosettaCommons/RFD4-Proteina) | D2 · Joint proposals | BSD-3-Clause | 2026-12-13 | Deferred. Review target hardware, release-specific dependencies, output identity and common generation evidence. |
| [BoltzGen](https://github.com/HannesStark/boltzgen) | D3 · Joint model evidence | MIT | 2026-12-13 | Deferred. Require a clear protein task, account for shared confidence and route specified partner assessment to BindingMT. |
| [AtomWorks](https://github.com/RosettaCommons/atomworks) | Infrastructure · Data representation | BSD-3-Clause | 2026-12-08 | Study as an adapter only where a provider requires it. Verify map and structure preservation against MolSysMT. |
| [Chaperone](https://github.com/RosettaCommons/chaperone) | Infrastructure · Interoperation | MIT | 2026-11-18 | Compare orchestration requirements with Praxis and site tools. No dependency without an unmet integration need. |
| [Foundry](https://github.com/RosettaCommons/foundry) | Infrastructure · Model distribution | NOASSERTION | 2026-12-15 | Review individual submodels, environments, licenses, cache handling and network defaults independently. |
| [ProteinGym](https://github.com/OATML-Markslab/ProteinGym) | V2 · Assay catalogue and evaluation | MIT | 2026-03-25 | Pinned metadata used. Verify data release, applicable terms, reference, split and score convention for every future benchmark. |
| [Proteina-Complexa](https://github.com/NVIDIA-BioNeMo/Proteina-Complexa) | D3 · Contextual proposals | NOASSERTION | 2026-11-11 | Deferred. Preserve participant attribution. Distinguish family, implementation, checkpoint and task from similarly named tools. |

## Resources that need a different review

| Source | Role | Before adoption |
| --- | --- | --- |
| [NetSurfP 3.0](https://services.healthtech.dtu.dk/services/NetSurfP-3.0/) | Local properties including secondary structure and accessibility | Select a specific output, class scheme and reference. Confirm local distribution and terms separately from web access. |
| [DeepLoc 2.1](https://services.healthtech.dtu.dk/services/DeepLoc-2.1/) | Localization | Verify label definitions, organism scope, permitted use and local availability. No implicit service request. |
| [Proteína](https://research.nvidia.com/labs/genair/proteina/) | Backbone proposal research reference | Keep the method distinct from RFD4-Proteina and Proteina-Complexa. Defer implementation pending an independent use. |
| [MaveDB](https://www.mavedb.org/docs/mavedb/getting-started/key-concepts.html) | Experimental score sets | Coordinate access through Sabueso. Preserve assay, reference and score-set identity. Review per-dataset terms. |
| [CAFA](https://biofunctionprediction.org/cafa/) | Function assessment framework | Select an edition, data cutoff, target eligibility, ontology, metric and independent split with Praxis. |

These five entries have no repository activity or license classification
in this review. A service description or paper cannot establish a local
installation route.

## Local feasibility snapshot

**Observed · Linux, MolI_dev@3.14, Python 3.14.10, 15 December 2026.**
In this environment, `shutil.which` did not find `hmmsearch`,
`interproscan.sh`, `mmseqs` or `foldseek`. Python
`importlib.util.find_spec` resolved `numpy`, `scipy`, `molsysmt` and
`praxis`. It did not resolve `torch`, `tensorflow`, `esm`,
`transformers`, `metapredict`, `deepfrier`, `atomworks`, `chaperone`,
`foundry`, `boltzgen` or `rfdiffusion`. These checks concern only those
names on this interpreter and executable path. A differently packaged
installation could expose other names. Neither compatibility nor
incompatibility follows from discovery. The replay uses a pinned export
of Praxis instead of relying on whichever checkout is currently active.

| Candidate group | Resource and compatibility question | Disposition |
| --- | --- | --- |
| HMMER, MMseqs2, Foldseek and InterProScan | Executables, native dependency versions, index storage, scratch and reference-data terms | Work with supplied results first. No database installation requested. |
| Sequence and position predictors | Framework, tokenizer, weights, input-length envelope, resident memory and precision | Select one compatible task and baseline before measuring cost. |
| Structure-conditioned predictors | Molecular preprocessing, missing atoms and effective sequence, framework ABI, host and device memory | Check ordered maps independently before any inference assessment. |
| Design models and frameworks | Accelerator generation, checkpoint rights, hidden downloads, intermediate artifacts and failed attempts | Deferred. No GPU allocation or external request is part of this study. |
| Web services and data sources | Terms, data jurisdiction, access policy, version stability and local alternatives | Prefer pinned local evidence. An online form does not authorize transmission. |

Peak memory, supported device, CPU time, numerical reproducibility and
asset availability remain unmeasured for every live model in this survey.
A local adapter decision needs the per-revision review above.

## How to update this inventory

For each GitHub link use the corresponding public
[repository metadata](https://docs.github.com/en/rest/repos/repos#get-a-repository)
at `GET /repos/{owner}/{repo}`. Record the review date, canonical name,
license field, archived state and latest push. Preserve an unavailable
response as unknown. A rolling page cannot reproduce a past service state.
Before qualifying an adapter, record the immutable code and asset revisions
and the complete [review record](engine_integration_policy.md#provider-review-record).
For earlier pinned inspections see the
[protein survey](https://git.uibcdf.org/MolI/molsysmt/src/commit/24c21895b39a86292441ef82caf1cbd0524093d4/devguide/scientific_models/protein.md),
[design review](https://git.uibcdf.org/MolI/molsysmt/src/commit/24c21895b39a86292441ef82caf1cbd0524093d4/devguide/scientific_models/design.md)
and [framework review](https://git.uibcdf.org/MolI/molsysmt/src/commit/24c21895b39a86292441ef82caf1cbd0524093d4/devguide/scientific_models/architecture_review.md).
