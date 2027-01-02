# Implementation plan

For the current source revision, external inputs and next validation
turn, start with the [development checkpoint](checkpoint.md).

Use the [roadmap](roadmap.md) for priorities and the
[capability map](scientific_capabilities.md) for the identifiers below.
Each delivery needs a scientific question, a responsible owner, a useful
answer and a test that can disprove it. The phase numbers and identifiers
are planning references. Follow the [reporting protocol](reporting_protocol.md)
for independently closable work.

## Ten milestones for functional context

**1 January 2027 · experimental API.** The A1 and A2 review now
connects supplied functional assessments to a characterized protein.
Use `function.review_functional_context` when several questions share
positions or original records. The operation takes completed assessments
and optional saved profile projections. [API](../docs/api.md#inspect-multiple-functional-claims) · [Controls](evidence/functional_context.md)

| Milestone | Implemented answer | Control |
| --- | --- | --- |
| 1. A1, identity | Require the declared subject, unique hypotheses and consistent original record IDs. | [Identity checks](evidence/test_profile_placement.py) |
| 2. A1, source evidence | Trace one record through its included and excluded uses in different contexts. | [Two contexts](../docs/cookbook/65_claim_coverage.md) |
| 3. A2, placement | Recover the covered positions and distinguish an empty interval from an unresolved search. | [Budget limit](evidence/test_functional_annotation.py) |
| 4. M1, copies | Inspect complete chain representation separately from the selection in each frame. | [5IP4](../docs/cookbook/65_claim_coverage.md) |
| 5. A2, overlap | Recover multiple original hypotheses at one position and preserve each evidence balance. | [Shared positions](evidence/test_profile_placement.py) |
| 6. F2, domains | Find the exact intersection with each supported domain and inspect its selected groups. | [UniProt and Pfam](../docs/cookbook/65_claim_coverage.md) |
| 7. B1, score coverage | Count saved scores on the mapped claim, a complete copy and a selection. | [Five scores](../docs/cookbook/66_claim_profiles.md) |
| 8. C1, regional context | Distinguish the complete run from the selected overlap, retaining unpaired groups. | [Structural support](evidence/test_structural_profiles.py) |
| 9. M1, model coverage | Trace the label and score intersection under a moving selection. | [Trp-Cage](../docs/cookbook/67_claim_frames.md) |
| 10. Provenance | Reopen a single annotation and the integrated review with bounded capture, filtering and a rejected request. | [Recorda checks](evidence/test_functional_annotation.py) |

The next independent evaluation needs original observations with known
effective inputs, vocabulary releases and assay contexts. Keep the
prediction benchmark, reader review, installed checks and central
inventory decision open. [Benchmark](scientific_benchmarks.md#a1-and-a2-annotation)

## Ten milestones for integrated protein characterization

**1 January 2027 · experimental API.** Start with one loaded molecular
projection. Use `biophysics.characterize_protein` to connect the
structural, family and experimental reviews. The previous studies
provided the individual measurements and correspondences. The new
controls check which evidence can travel between those views.
[API](../docs/api.md#characterize-a-protein) · [Evidence](evidence/protein_context.md)

| Milestone | Implemented answer | Control |
| --- | --- | --- |
| 1. M1, reference identity | Require a complete reference and consistent molecular reports, with explicit experimental and structural forms. | [Form and projection checks](evidence/test_myoglobin_family.py) |
| 2. M1, reference traversal | Inspect any reference position or interval, including gaps and unselected sites. | [1TCD](../docs/cookbook/61_protein_context.md) |
| 3. C1, frame and chain | Recover selected groups once per structure and inspect one chain in isolation. | [Moving selection](../docs/cookbook/63_moving_context.md) |
| 4. M1, reverse lookup | Find every selected copy of a position in one frame. Preserve unresolved groups locally. | [Substitution and missing correspondence](evidence/test_structural_profiles.py) |
| 5. F1 and F3, conservation | Follow a fragment offset to the original column and a sampling comparison. Count each position once across copies. | [Eight samples and seven strata](../docs/cookbook/61_protein_context.md) |
| 6. F2, overlapping domains | Retain separate match identities and distinguish empty coverage from an unfinished search. | [Two annotations](../docs/cookbook/62_domain_context.md) |
| 7. F2 and M1, representation | Compare each domain's source interval, supported reference, complete chain and selected overlap. | [5IP4](evidence/test_dcx_domains.py) |
| 8. C1 and B1, regional context | Inspect complete runs with local exposure, coordinate evidence and family coverage outside the selection. | [1TCD](evidence/test_coordinate_history.py) |
| 9. B1, experimental resolution | Retain an original interval across multiple copies and keep individual measurements at their positions. | [Two copies](evidence/test_folding_review.py) |
| 10. B1 and B2, whole-form context | Link a property inventory once to the reference and retain the experimental form comparison. | [Myoglobin](../docs/cookbook/64_assay_context.md) |

**Open checks.** The independent reader still needs to compare the
workflow with direct use of the underlying tools. Keep the original
reader exercise separate from the worked answers. The documented
reconstruction, biological boundaries, independent assays and installed
validation remain open. The recording inventory needs a central review.
[First-pass exercise](../docs/cookbook/45_reader_packet.md) · [Recording](architecture.md#integrated-characterization-records)

## Ten milestones for biophysical characterization

**31 December 2026 · source implementation.** After the [structural
checks](#ten-milestones-for-structural-evidence), two decisions still
required work outside the public API. The [WW exercise](evidence/phi_exposure.md)
normalized areas in its study code. The [property example](../docs/cookbook/12_properties.md)
covered a single pair. The [new study](evidence/biophysical_review.md)
brings both decisions into the experimental API and checks the link
between a measured specimen and an existing molecular projection.

| Milestone | Implemented answer | Acceptance example |
| --- | --- | --- |
| 1. B1 and C1, area coverage | Count each selected amino acid once and retain the original measurement and its eligibility. | [Zero, incomplete atoms and omitted water](../tests/test_structure_summary.py) |
| 2. B1, reference scale | Normalize with positive unit-bearing areas from a named source. Retain unsupported names and values above one. | [Two entries and a complete run](../docs/cookbook/56_protein_exposure.md) |
| 3. C1, regional exposure | Inspect selected, chain and complete run totals. Withhold a total if any area is missing. | [181L](../docs/cookbook/56_protein_exposure.md) |
| 4. C1 and B1, multiple models | Preserve contributing structures, missed selections and separate chemical states in a residue's exposure range. | [Trp-Cage](../docs/cookbook/57_model_exposure.md) and [20 WW models](../docs/cookbook/27_relative_exposure.md) |
| 5. M1, coordinate evidence | Restrict eligibility to explicit observations on the correct frame and copy when requested. | [1TCD source records and a conflict](evidence/test_coordinate_history.py) |
| 6. B1, paired exposure | Compare areas and ratios on their own common support. Recover unpaired residues and reverse the sign on reversal. | [Two copies and a gap](../docs/cookbook/58_copy_exposure.md) |
| 7. B1, whole-form inventory | Inspect original and normalized quantities, uncertainty, point values, limits and missing observations by source and endpoint. | [Three endpoints](../tests/test_properties.py) |
| 8. B2, compatibility | Identify matching assay definitions and conditions with unit conversion. Keep replicate identity open. | [Different pH and equivalent times](../docs/cookbook/59_property_series.md) |
| 9. B2, paired tables | Evaluate explicit pairs through the existing physical comparison. Preserve repeated controls, omissions and reasons for withholding a result. | [Signed bounds and correlated errors](../tests/test_properties.py) |
| 10. M1 and B1, specimen identity | Relate a whole-protein inventory to a structural review with matching declared sequences. Retain differences in chemical state and unknown processing. | [Oxy, apo and cyanide-bound myoglobin](../docs/cookbook/60_property_context.md) |

**Next evidence.** Seek a separately sourced assay table with documented
replicate identities, matched forms and measurement errors. Obtain
independent reference areas for a declared atom inventory before
interpreting numerical accuracy. Keep the [original reader exercise](../docs/cookbook/45_reader_packet.md),
documented reconstruction, biological boundaries and prior experimental
questions open. Recheck the [recording decisions](architecture.md#biophysical-review-records)
and the complete installed package in a coordinated turn. The local
API controls do not qualify a prediction method.

## Ten milestones for structural evidence

**31 December 2026 · experimental API.** The next open question after
[position evidence](#ten-follow-up-milestones-for-position-evidence)
was which residues and coordinates actually support a statement about
a loaded protein. The [phase 1 checks](#phase-1--molecular-integration-and-characterization)
and the [M1 benchmark](scientific_benchmarks.md#m1-molecular-correspondence)
provide the acceptance criteria. The following implementations have
[source controls](evidence/structural_evidence.md). Each can be exercised
without a database query, viewer or predictor.

| Milestone | Implemented answer | Control |
| --- | --- | --- |
| 1. C1, composition | Count distinct selected amino acids by frame and chain. Retain input order, duplicates and excluded groups for inspection. | [A water and a repeated residue](../docs/cookbook/51_structure_summary.md) |
| 2. C1, region limits | Distinguish a run clipped by the selection from one whose physical extent is uncertain. | [Open end](../tests/test_structure_summary.py) |
| 3. C1, measurement coverage | Compare raw assignments with supported counts and inspect reasons for missing areas, atoms and contacts. | [Two 181L inputs](../docs/cookbook/51_structure_summary.md) |
| 4. C1, model differences | Distinguish changes in assignment, extent and selection within a chemical state. | [Two Trp-Cage models](../docs/cookbook/52_frame_changes.md) |
| 5. M1 and F1, declared construct | Match a MolSysMT sequence declaration to an existing copy and a whole reference or explicit interval. Retain its family placement. | [1TCD and a fragment](evidence/test_coordinate_history.py) |
| 6. M1, numbering | Trace label, PDB and author numbers, including insertions and missing or repeated labels. | [1TCD and 5IP4](../docs/cookbook/53_deposit_numbers.md) |
| 7. M1, coordinate origin | Validate supplied records against the exact revision, frame, chain, reference position and group. Keep unknown and conflicting evidence explicit. | [Five original records](evidence/coordinate_history.py) |
| 8. M1 and C1, regional coverage | Inspect a complete interval, one region and its selected overlap. List unpaired groups separately. | [Moving and unresolved groups](evidence/test_structural_profiles.py) |
| 9. E2, corrections | Identify changed sources, withdrawals and changed origins with a fixed projection. | [Explicitly hypothetical reconstruction](../docs/cookbook/54_coordinate_history.md) |
| 10. M1 and B1, protection intervals | Follow an original measurement through each copy without extending the experiment to neighboring residues. | [Val66](../docs/cookbook/55_protection_context.md) and [two copies](evidence/test_folding_review.py) |

**What remains open.** Seek a separately documented reconstruction and
an independent construct boundary. Have the reader finish the [original
exercise](../docs/cookbook/45_reader_packet.md) before seeing the worked
examples. For the package review, repeat the eight additions since the
last [installation test](evidence/installed_review.md) from an installed
build, then reconcile the [operation inventory](architecture.md#structural-evidence-records)
and dependency graph with MolSysSuite. Earlier assay, method and component
reviews keep their own [evidence requirements](#current-decisions-on-the-ten-milestones).

## Ten follow-up milestones for position evidence

**31 December 2026 · source implementation.** These controls address
the outstanding questions about molecular context, sampling and the
effect of revised labels. Start with a protein in MolSysMT or with
supplied score vectors. The [study](evidence/profile_support.md)
records the inputs, measured results and limitations. The preceding
[qualification decisions](#current-decisions-on-the-ten-milestones)
remain in force.

| Milestone | Implemented answer | Control |
| --- | --- | --- |
| 1. B1, position and interval | Inspect a saved score, its label, individual eligibility and common support on the original sequence. | [Zero, unknown and omitted](../docs/cookbook/46_label_revision.md) |
| 2. E2, corrections | Recompute against a label revision while fixing all score vectors, direction and specimen. | [Two withdrawals and one lost pair](../docs/cookbook/46_label_revision.md) |
| 3. M1, molecular projection | Join a profile or comparison to an existing MolSysMT correspondence. Withhold placements on a mismatch or uncertain pair. | [Axis checks](evidence/test_profile_placement.py) |
| 4. M1 and F1, copy coverage | Compare a complete copy, selected residues and distinct source positions across copies. | [Two 5IP4 copies](../docs/cookbook/47_profile_copies.md) |
| 5. C1, regional support | Follow the full region and its selected overlap in every distinct requested frame. | [Moving selection in Trp-Cage](../docs/cookbook/48_profile_frames.md) |
| 6. F3, overlap | Check declared family membership and literal sequence repeats across an explicit partition. | [Indirect links and absent annotations](../docs/cookbook/49_family_panel.md) |
| 7. B1, paired panels | Compare two method revisions on shared labels within each protein. Preserve excluded cases. | [Common direction, scope and methods](../tests/test_profile_support.py) |
| 8. F3, sensitivity | Separate missing annotations from equal family weighting and measure the effect of each omission. | [Fixed scores and fixed blocks](../docs/cookbook/49_family_panel.md) |
| 9. B1 and F3, archive controls | Reproduce CAID3 and Benchmark30 summaries through the public API and inspect the S461 crosswalk. | [Original archives](../docs/cookbook/50_archive_context.md) |
| 10. M1 and B1, specimen limits | Trace one archived comparison onto loaded myoglobin, retaining the experimental form and Pfam interval. | [Equal lengths with different letters](evidence/test_structural_profiles.py) |

**Next decisions.** Ask an independent reader to complete the original
[first-pass packet](../docs/cookbook/45_reader_packet.md) before reading
the lessons. Review the score placement exercise separately afterwards.
For a separate replication, request the actual development inventory and
an independently timed assay. Reopen the new calls from an installed
build in a coordinated turn and reconcile the [manifest](optional_engine_review.md#family-partition-provider)
and [Recorda inventory](architecture.md#position-evidence-records) with
MolSysSuite. The historical ΔΔG discrepancy, S461 family roster, TIM
conditions and independent product and model reviews still need their
respective source evidence or owner decisions.

## Current decisions on the ten milestones

**31 December 2026.** Use the [study inputs and controls](evidence/combined_studies.md)
and [lessons 40–45](../docs/cookbook/README.md#benchmark-register).
The dated observations below preserve previous dependency and evidence states.

| Milestone | Delivery | Remaining decision |
| --- | --- | --- |
| 1. Disorder | [Common positions](../docs/cookbook/40_common_positions.md) and a [separate installed comparison](../docs/cookbook/28_disorder_panel.md) with a fixed checkpoint and family counts | Withhold a public predictor pending exact development membership, independent families and reuse review. |
| 2. Installation and provenance | [Seven operation boundaries](architecture.md#comparison-and-design-records) and [Linux results](evidence/installed_review.md) for source, wheel and installed Recorda | MolSysSuite owns the central graph and Recorda inventory. Distribution and other environments remain separate. |
| 3. Independent reader | [Verified blank packet](../docs/cookbook/45_reader_packet.md) for 1TCD, Pfam and 1MBO | A different researcher must record a first pass and resolve differences with the sources. |
| 4. Integrated measurements | [Three specimens](../docs/cookbook/42_ww_specimens.md), family counts and two 2KCF frames | Seek an independent reading of the site assignment and assay conditions. |
| 5. ΔΔG methods | [Coverage and error API](../docs/cookbook/41_paired_errors.md) and [four S669 checks](evidence/combined_studies.md#s669-metrics) | Keep the DDGun discrepancy open. Obtain the original S461 family roster before a holdout claim. |
| 6. Variant forecasts | [Audit by revision](../docs/cookbook/38_variant_effects.md), including chronology and exclusions | No method has qualified for `predict_variant_effects`. A forecast audit compares supplied records only. |
| 7. Folding evidence | [Original labels](../docs/cookbook/34_early_archive.md) and leave-one-protein-out sensitivity of the summary | Obtain independent timed early-folding labels. Preserve native protection and kinetic Φ as separate endpoints. |
| 8. Historical design | [TIM rounding intervals](../docs/cookbook/36_enzyme_table.md) and recorded criteria for supplied proposals | Seek raw midpoints, full experimental forms and missing conditions. |
| 9. ModelMT | [Original deposit and crystal](../docs/cookbook/43_model_axes.md) with verified directional confidence | Repeat on an independent deposit before generalizing the reader. |
| 10. PeptideMT | [Whole-product API and tdTomato](../docs/cookbook/44_fluorescence.md) with one ion and an independent product reading | Review specimen identity limits with both owners and retain the three-format exercise. |

Prioritize independent evidence and the central registry review
before expanding the method catalogue. A new archive replay cannot
resolve missing experimental metadata or establish a training split.

## Phase 0 · Identity, architecture and admission

| Work | Owner and exit condition |
| --- | --- |
| Scope | [MolSysSuite #145](https://git.uibcdf.org/MolI/MolSysSuite/issues/145) records independent uses and responsibilities. |
| Admission | [MolSysSuite #149](https://git.uibcdf.org/MolI/MolSysSuite/issues/149) registered ProteinMT in [20166aa](https://git.uibcdf.org/MolI/MolSysSuite/src/commit/20166aa343637df56fb214ebada4d941edb8f626/suite.toml). [MolI #110](https://git.uibcdf.org/MolI/MolI/issues/110) tracks the responsibility map under delegated governance. |
| Project receiving | [ProteinMT #1](https://git.uibcdf.org/MolI/proteinmt/issues/1) retains evidence, review state and unresolved requirements. |
| Repository census | [MolI-git PR #54](https://git.uibcdf.org/MolI/MolI-git/pulls/54) records the project. Check current scope and role topics against the registry. |
| Foundation | The official starter, reporting tools and first local manifest are present. Review the [direct dependencies](optional_engine_review.md), licensing, guide relationships and tested environments with the owners. |

**Local implementation · 28 December 2026.** The [experimental package](../docs/api.md)
owns scientific calculations. The [course register](../docs/cookbook/README.md#benchmark-register)
connects executed studies to lessons. On receipt of the first manifest,
coordinate the central dependency graph and retire the missing-manifest
exception by 31 January 2027. Keep public distribution and independent
qualification open.

**API review · 28 December 2026.** The [public API audit](public_api_design.md#public-api-audit)
records group lookup, scalar frame handling, notebook display, type
inspection and coverage of the original 15 functions. The
[domain review](public_api_design.md#domain-intervals-and-source-positions),
[functional review](public_api_design.md#functional-claims),
[single-sequence review](public_api_design.md#single-sequence-profiles)
and [measurement comparison](public_api_design.md#comparing-measured-properties)
bring the total to 19. Keep the first independent
review focused on a protein loaded in MolSysMT. Ask the reader to find
a residue, its full region, a missing assignment and the source frames
behind a contact before introducing family or folding evidence.

**Notebook follow-up · 29 December 2026.** The [notebook review](notebook_review.md)
exercised the 22 public functions available at the time across six namespaces. The next
interface decision needs a reader's account of where they lost track
of a group, sample, sequence position or observation. Start with
the molecular questions above, then try the [myoglobin case](evidence/myoglobin_contrasts.md#before-reading-the-results).

## Work that can proceed in parallel

Each line has its own dependency. A missing resource blocks only work
that needs it. For a new case, supply a reproducible lesson, sources,
expected answer, negative control and limitations. Test the lesson
against the public operation. Keep fixture readers and independent
review prompts outside the runtime package.

| Work | Needed to start | First item to review | What can wait |
| --- | --- | --- | --- |
| Foundations and integration | A local molecular example and owner APIs | M1 context, selection and correspondence checks | A predictor or family database |
| Direct characterization | One protein and coordinate assignments | C1 boundaries, coverage and a clipped selection | A second copy or family |
| Families and evolution | Aligned rows and one reference | F1 counts and reference frequency | Molecular placement requires M1. F2 and F3 have separate reviews. |
| [Folding and stability](#folding-and-stability-on-a-loaded-protein) | A loaded protein and a supplied kinetic or protection record | Map the measured residue or interval and recover the form, conditions and coverage | A family, paired ΔΔG and a new predictor can each be added independently. |
| Variants and proteoforms | Two supplied forms | V1 identity and processing differences | V3 needs a matched endpoint and readings. V2 needs its own method review. |
| Prediction | An agreed question and a consumer | Eligibility, baseline and independent reference for one position task | Execution requires the provider review. R1 and R2 need a separate use. |
| Design | A scientific brief | D1 and D4 assessment of supplied proposals, including incomplete evidence | D2 needs an independent assessment and its own method review. |
| Biotechnology | A product question and the relevant component records | D5 for a peptide in a protein reagent, D3 for specified partners | A new generator or any unrelated specialist |

## First reviews

**Checkout controls · 27 December 2026.** Three reviews now have
executable starting points. Use the baseline and the additional
interpretation separately. Keep the examples and expected answers out
of the initial independent assessment.

| Control | Reproduce | Decision still open |
| --- | --- | --- |
| C1 and M1 | [Stored and incomplete connectivity in 181L](protein_characterization.md#start-from-a-loaded-protein) and [copy agreement in 1TCD](protein_characterization.md#inspect-a-region-in-context) | Can a reviewer explain why identical assignments can support different conclusions about a region? Does the interpretation prevent a selection or boundary error? |
| F1 | [Reference frequencies](evidence/family_profile.md#what-was-checked) under both counting rules and [residue profiles](evidence/family_profile.md#family-and-structure-controls) | Can a scientist explain the effect of sampling in a permitted family alignment? |
| V1 and V3 | [Declared differences and matched readings](evidence/form_review.md#compare-two-readings-with-an-archived-forecast) with an additional processing change | Can a reviewer distinguish a whole-form contrast from an effect attributed to one change? |

For each case, ask an independent scientist to write an answer key
before seeing the proposed result. Include a positive conclusion, one
unsupported interpretation and the missing fact that would resolve it.
Compare the steps and errors using the existing tools and the proposed
answer. Apply the [utility criteria](validation.md#does-the-operation-help-a-scientist)
independently and retain the decision with
[ProteinMT #1](https://git.uibcdf.org/MolI/proteinmt/issues/1).

1. **One protein.** Compare the [two 181L inputs](protein_characterization.md#start-from-a-loaded-protein)
   and the separate capped model. Distinguish stored chemical ends from
   biological ends. Repeat with the [two 1TCD copies](protein_characterization.md#inspect-a-region-in-context).
   Inspect [residue accessibility](protein_characterization.md#inspect-residue-accessibility)
   first by changing the output selection and then by extracting the
   protein. Explain which change alters the occluding atoms.
   [Compare neighbors and exposure](protein_characterization.md#compare-residue-environments)
   in two Trp-Cage models with the same helix. Reverse the comparison
   and change the cutoff independently. Repeat the 181L
   contact query with incomplete evidence for chain continuity.
   Compare [two loaded forms](protein_characterization.md#compare-two-loaded-forms)
   using their own indices. Ask which regions have changed boundaries
   despite agreement at every position in the original region.
   Across [multiple structures](protein_characterization.md#compare-regions-across-structures),
   ask how often the complete region recurs and which frames support
   the answer. [Follow the residue environment](protein_characterization.md#follow-a-residue-environment-across-structures)
   through the same series. Separate a recurring neighbor from a
   recurring set of neighbors and from shared region membership.
   Decide whether C1 removes a recurring error beyond what
   MolSysMT already provides.
2. **A family.** Use the [five-column control](protein_families_and_evolution.md#what-does-a-color-mean).
   Hold the panel fixed while changing the reference. Then change the
   counting rule. [Inspect the positions on a loaded system](protein_families_and_evolution.md#inspect-conserved-residues-on-a-loaded-protein).
   Repeat with the [Pfam TIM excerpt](evidence/tim_family.md) on
   [two copies](reference_use_cases.md#one-family-two-molecular-copies).
   Ask a reviewer to recover the column from the deposited label on
   each copy and explain why changing the weights changes the result.
3. **Different forms.** Review [two forms](variants_and_proteoforms.md#observed-and-predicted-effects)
   without measurements first. Add matched readings, then change one assay
   condition. Recover the supported contrast and state the limit on
   attribution. No predictive provider is needed.

**Parallel design and method reviews.** Bring these examples to the
same discussions where applicable. Keep the problem, proposed plan
and actual observations distinct.

| Bring | Ask the reviewer to explain | Decision this informs |
| --- | --- | --- |
| A new sequence with no accession or relatives and a supplied position profile | Which positions were assessed and which have no estimate? | The minimum standalone input and coverage contract for phases 3 and 5 |
| A [historical enzyme brief](scientific_vision.md#first-design-review), parent, two proposals and one withheld observation | Which difference is observed, predicted or confounded? Which requirement changes after disclosure? | The reference, endpoint and requirement links for phases 4 and 6 |
| A brief without a parent and an independently supplied candidate | Which requirements make sense without a reference? | Absolute assessments in phase 6 and a distinct parentless task in phase 7 |
| One saved PeptideMT assessment, two placements and a whole-reagent measurement | What remains supported when the whole-product measurement is withdrawn? | The [exchange with PeptideMT](integration_with_molsyssuite.md#peptide-assessments) for phase 8 |

The [form and reagent examples](evidence/form_review.md) cover selected
questions with synthetic readings. A real case and independent scientist
review remain open.

## Folding and stability on a loaded protein

**Checkout control · 27 December 2026.** The [residue and interval
report](folding_and_stability.md#trace-an-experiment-on-two-copies)
connects the first three steps below in Python. The [two-copy controls](evidence/test_folding_review.py)
use synthetic observations and a separate structural check on 1TCD.
The supplied measurements exercise interpretation only.

**Published control · 28 December 2026.** The [TC5b example](folding_and_stability.md#inspect-native-exchange-in-tc5b)
links individual native exchange measurements to the named protons in
1L2Y. The [assignment checks](scientific_benchmarks.md#tc5b-exchange-assignments)
compare the source labels with BMRB assignments and PDB serials. These
checks address correspondence and scope within one study.

**Regional interpretation · 28 December 2026.** The [single-frame
view](folding_and_stability.md#regional-scope-of-an-observation) connects
C1 and M1 to the supplied observations on one copy. The [controls](scientific_benchmarks.md#regional-evidence-on-one-copy)
cover repeated frames, changing selection and partial intervals. For
independent review, ask the reader to report the regional extent and the
groups supported by each source before opening the worked solution.

**Early protection · 28 December 2026.** The [apomyoglobin control](folding_and_stability.md#inspect-early-protection-in-apomyoglobin)
places three published amide profiles at two discrete refolding delays.
The [checks](scientific_benchmarks.md#apomyoglobin-pulse-profiles)
retain the difference between the assayed apo form and the oxygenated
structure. No rate was extracted from the reported classes.

**Family coverage on the same protein · 28 December 2026.** In
[lesson 15](../docs/cookbook/15_myoglobin.md), the three measurements
remain on the complete sequence. The supplied Pfam interval covers one
of them. The [executed checks](scientific_benchmarks.md#a-family-interval-and-three-apo-measurements)
keep the two flanking observations visible and repeat the count after
changing the sampling rule. Independent review of the correspondence
and interpretation remains open.

**Barrier evidence · 28 December 2026.** The [TC10b case](folding_and_stability.md#inspect-reported-phi-in-tc10b)
retains the reported Φ values, uncertainty and unresolved form metadata.

**Equilibrium evidence · 28 December 2026.** The [second TC10b study](scientific_benchmarks.md#tc10b-equilibrium-energy)
places a reported ΔΔG and its uncertainty on 2JOF. Unresolved preparation
details limit attribution. The [bound control](../docs/cookbook/04_forms.md)
checks normalization with complete synthetic declarations. A next
experimental comparison needs independently documented form identities
and an explicit uncertainty definition.

**Equilibrium follow-up · 29 December 2026.** The [Pin WW control](scientific_benchmarks.md#pin-ww-and-a-change-in-chemical-state)
uses a reported difference between two chemically distinct forms with
identical letters. Supporting Table S1 documents both constructs.
[Lesson 16](../docs/cookbook/16_pin_ww.md) checks the sign, printed
precision, standard error and structural correspondence. It records
the discrepancy between the general methods and the pair-specific
solution label. This comparison left one question open. Can we trace
an experimental result for a single replacement with matching
chemical state and fully specified uncertainty?

**Single substitution · 29 December 2026.** The
[experimental control](scientific_benchmarks.md#one-reported-substitution-in-ww)
uses the fitted contrast and standard error reported for
nonglycosylated 5-F minus 5.
[Lesson 17](../docs/cookbook/17_ww_substitution.md) checks the sign
against the two folding energies, maps the study label to 2KCF and
distinguishes the two model assignments from the one experiment.
This establishes a worked example for step 3. The next method review
needs separate saved predictions and a documented independent test set.

**Archived estimates · 29 December 2026.** [Lesson 18](../docs/cookbook/18_ddg_benchmark.md)
and the [retrospective comparison](evidence/ddg_benchmark.md) exercise
step 4 on saved DDGun and DDGun3D values. On S461 the two methods
share 434 observations. Separate the change in sample from the change
in labels. Neither table qualifies a predictor. The next review needs
an independent family panel with a verifiable development inventory
and matched forms and assays. Resolve the direct DDGun error discrepancy
before treating the archived table as a reproduction of the paper.

**Regional coverage · 30 December 2026.** The [regional methods](../docs/api.md#inspect-all-regions-or-follow-a-source-record)
on `FoldingReview` support both starting points. A reader can enumerate
the structural regions of a selected frame or trace an original record
to each intersecting region. [Lesson 24](../docs/cookbook/24_folding_regions.md)
checks complete chain coverage, repeated models and partial intervals.
For the independent review, ask the reader to identify which amides
were observed, which residues have family columns and which conclusions
change when the selection excludes one measured group.

**Coverage by resolution · 30 December 2026.** The [coverage property](../docs/api.md#coverage-of-a-folding-region)
distinguishes full extent, selected groups, identical correspondence,
family coverage and reported experimental positions. [Lesson 25](../docs/cookbook/25_regional_coverage.md)
tests exclusion of the measured residue and unavailable sample counts.
For a kinetic comparison, require the original assay population and
uncertainty at each measured position. Compare sampling and exposure
before interpreting any association with conservation.

**Kinetic evidence and family sampling · 30 December 2026.** The
[Pin1 WW study](evidence/ww_phi.md) distinguishes tested sites,
reported results and positions retained by the authors. The
[lesson](../docs/cookbook/26_phi_conservation.md) compares 25
eligible positions and repeats the analysis on the 20 represented
in the consensus. Use the [second-reader questions](evidence/ww_phi.md#before-reading-the-results)
to verify the exclusions, exposure axis and family denominator.
For a further study, require independent evidence for the assayed
forms, a declared sampling rule and a control for residue size.

**Exposure follow-up · 31 December 2026.** [Lesson 27](../docs/cookbook/27_relative_exposure.md)
uses relative area on Pin1 WW and published percentages on CAfn2.
The [source review](evidence/phi_exposure.md) records the difference
between the two exposure conventions and the conditional CAfn2 numbering.
An independent reader still needs to verify the source interpretation.

**Group inspection · 31 December 2026.** [Lesson 39](../docs/cookbook/39_folding_group.md)
uses `FoldingReview.inspect_group` to inspect a selected residue and
its region on the original frame. Individual early and native records,
overlapping intervals, family observations, Φ and ΔΔG remain distinct.
Three groups share one helix and one observed position. One experimental
form carries the Pfam excerpt and protection. A second carries a conditional
thermal comparison. Verify the construct assignment independently before
claiming sample equivalence. No essentiality score has been qualified.

**Next independent review.** Give a scientist the sources and questions
for [TC5b](evidence/tc5b_review.md), [apomyoglobin](evidence/apomyoglobin_review.md),
[the two TC10b studies](evidence/tc10b_review.md),
[Pin WW](evidence/pin_ww.md#before-opening-the-results) or
[the WW substitution](evidence/ww_substitution.md#questions-for-independent-review)
first. Compare the recorded answer and position map with the checkout
report. Ask which [folding question](folding_and_stability.md#what-would-a-folding-hotspot-mean)
each experiment can answer.
Keep each source observation available when several records cover the
same position. A single score would hide disagreements between endpoints.

### Proposed sequence of work

1. **Reuse the existing context (M1, C1, F1, F3).** Show original group
   indices, region, exposure and recurring contacts. Where a family is
   supplied, show the alignment column, reference frequency, consensus,
   sample counts and exclusions. Repeat under a second sampling rule or
   alignment and identify which conclusions change. The [checkout controls](evidence/family_profile.md#sampling-and-energy-controls)
   use synthetic panels. The [1TCD lesson](../docs/cookbook/07_tim_family.md)
   adds a real alignment excerpt with an independent check of residue
   labels. Review with a scientist's own curated panel remains open.
2. **Trace the experimental evidence (B1).** Follow the early and native
   exchange controls with a reported Φ for a specified substitution.
   Preserve the actual time points or window, resolution, assay,
   construct, conditions and uncertainty. Keep early
   protection, native protection and transition-state evidence distinct.
   For Φ retain the perturbation, kinetic model and underlying quantities
   when supplied. Link each covered residue to the original interval
   and report the measurement once at its actual resolution.
3. **Review a single substitution (B2, V1, V3).** Link the exact forms and
   show the original and normalized [folding ΔΔG](folding_and_stability.md#free-energy-of-a-single-substitution).
   Use folding free energy of the alternate minus that of the reference.
   Retain units, bounds and uncertainty. Check state definitions and
   conditions before comparing studies. Keep folded fraction, folding
   rates, ΔTm and binding ΔΔG on separate records. Withhold attribution
   when other differences between the forms remain unresolved.
4. **Evaluate predictions independently (B1, V2).** Start with saved
   predictions. Use the [method reviews below](#method-reviews) and the
   [qualification record](validation.md#qualification-record) to decide
   whether each method merits integration for its stated domain. The
   [initial decision](evidence/ddg_benchmark.md#qualification-decision)
   leaves both methods under review.
5. **Revisit a supplied proposal (D1, D4, D5).** Link the evidence to the
   folding or stability requirement in the brief. A later assay can revise
   that assessment while preserving the original prediction. Check whether
   the assay concerns the complete product, an isolated domain or a
   peptide component. For a parentless proposal an absolute property
   question can still be meaningful. A ΔΔG requires a specified comparison.

**Acceptance for the independent review.** A reviewer can follow a
selected group back to the original experiment, recover its measured
proton, interval or substitution and explain one unsupported conclusion.
Repeat with two copies, an ambiguous position and a withdrawn observation.
Use the [worked acceptance case](scientific_benchmarks.md#folding-evidence-on-a-loaded-protein)
as a separate regression control. Record the independent answer key
before showing the reviewer the checkout result.
This review can succeed before a predictor is available.

### Method reviews

| Question | Candidates for review | Decision evidence |
| --- | --- | --- |
| Where does early protection appear? | EFoldMine and compatible exchange observations such as those catalogued by Start2Fold | Check measurement resolution, training overlap, assessed coverage and precision and recall on independent proteins. |
| Which positions have evidence for participation in the folding barrier? | Kinetic records and Φ values such as those in K-Pro, contact-network hypotheses and transition-path analyses | Compare against independently measured perturbations under a compatible kinetic model. Check uncertainty, assay selection bias and what exposure and contact count alone explain. |
| How much does folding free energy change for a specified substitution? | First compare saved DDGun and structure-based estimates. Review FoldX, Rosetta, RaSP, ThermoMPNN, SPURS and alchemical estimates as distinct alternatives. | Use compatible independent observations and a zero-change baseline. Report signed bias, absolute error, within-protein ranking, reversal consistency and coverage. Check for shared training labels, homologs and reverse pairs. |

The [source review](folding_and_stability.md#proposed-first-reviews)
describes data limitations and dependencies. No provider has been selected.
Use the [component responsibilities](folding_and_stability.md#responsibility-within-molsyssuite)
throughout. ProteinMT interprets evidence for a protein form. MolSysMT
owns reusable molecular operations, Sabueso owns retrieval and
PyUnitWizard supplies unit conversion. Keep ensemble analysis with
LandscapeMT and binding energetics with BindingMT.

## Phase 1 · Molecular integration and characterization

**M1.** Accept a native MolSysMT system and use the
[context and selection contract](public_api_design.md#context-and-selection).
Reuse the [public molecular operations](integration_with_molsyssuite.md#first-exchange-with-a-molecular-system).
Check each of the following where relevant.

| From | To | Check |
| --- | --- | --- |
| Selected positions | Complete context and requested output groups | Select groups in reverse order, repeat one and omit a middle group. Require the same underlying assignments and distinct copies. |
| Loaded structure index | [Stored ID and associated chemical state](protein_characterization.md#trace-the-contributing-structures) | Request structures out of order and repeat one. Preserve missing and duplicate labels without reweighting a region. |
| Reference position | MolSysMT correspondence per copy | Retain identical, substituted, ambiguous, gap and unresolved outcomes. A budget limit gives no certified pairs. |
| Assigned group | Coordinate evidence in this system | Distinguish observed, reconstructed, unavailable and unknown origin using independent records. |
| Family reference, when supplied | Original alignment columns | Row order preserves each reference position. Insertions remain in the table. |

**C1.** Review the [region answer](protein_characterization.md#expected-answer-for-review)
on a single protein. Ask which end is supported, clipped or unknown. Check
two disjoint selections in the same region. Repeat with an unassigned
position, a chain boundary and a second copy. The [loaded-system controls](protein_characterization.md#additional-controls-on-loaded-systems)
cover automatic chain assessment. Use the [MolSysMT segment result](protein_characterization.md#receiving-molsysmt-segments)
as the baseline for assessing the value of the protein-level comparison,
residue environment and recurrence counts. A separately documented construct
is still needed to assess biological boundaries. Decide whether to expose
the proposed operation or retain the MolSysMT example.

**Acceptance.** Run [M1](scientific_benchmarks.md#m1-molecular-correspondence)
and [C1](scientific_benchmarks.md#c1-structural-regions) separately.
Preserve the original system and distinguish a malformed selection from
a valid request with insufficient evidence. Require no viewer, Sabueso,
Praxis, prediction provider or family alignment for the direct review.

## Phase 2 · Family analysis and molecular projection

| Work | Depends on | Delivery and acceptance |
| --- | --- | --- |
| F1 descriptive profile | Supplied rows and reference | Reuse the [tested calculation](evidence/family_profile.md). Keep all columns, counts, missingness, ties and row identities. Reproduce the [duplicate control](reference_use_cases.md#can-a-repeated-observation-change-the-apparent-consensus) in both counting modes. Check coverage, most frequent fraction and reference frequency separately. |
| F1 on a system | F1 and M1 | Join the result to each selected copy. Require identical statistics with and without a system. Preserve the table on an unevaluable map. Recover a displayed group, its source column and contributors. Leave unsupported placements explicit. |
| Optional MolSysViewer example | A verified projection | Supply only eligible groups in receiving order. Recheck after reordering. Test a real zero and an unknown separately. Record Python state and browser checks separately. |
| F2 domains | A fragment and a repeated region | Preserve alternative placements and distinguish regional support from whole-protein membership. |
| F3 robustness | Comparable panels or alignments | [Change sampling](protein_families_and_evolution.md#check-sensitivity-to-sampling) and [alignment](protein_families_and_evolution.md#compare-panels-or-alignment-revisions) separately. Recover changed, unchanged and incomparable reference positions. Require ancestry evidence for an evolutionary conclusion. |

**Current evidence · 28 December 2026.** The [synthetic controls](evidence/family_profile.md#family-and-structure-controls)
are now paired with [eight rows of the full Pfam TIM alignment](evidence/tim_family.md).
Both 1TCD copies recovered the expected 244 labels. Changing weights
preserved the source rows. The optional viewer check recovered a true
zero and omitted an unknown after reordering and restoring Python state.

**Domain and alignment follow-up · 28 December 2026.** The
[F2 and F3 study](evidence/tim_alignments.md) retains conflicting
placements of a repeated fragment, reads back overlapping intervals
and checks the reported Pfam span on the represented sequence of B.
The same eight samples now have two archived multiple alignments.
The [course](../docs/cookbook/08_domains.md) also follows a change of
source position that leaves the letter counts unchanged.

**Partial construct · 28 December 2026.** The [5IP4 study](evidence/dcx_domains.md)
compares both annotated repeats of human doublecortin with the deposited
construct and two chain maps. [Lesson 9](../docs/cookbook/09_doublecortin.md)
changes only the interval source. The second Pfam interval fits in the
construct. The UniProt interval extends three positions past its end.
The reported coordinate omissions explain additional losses on D and E.

**Next review.** Have an independent reviewer [work from the inputs](evidence/tim_family.md#before-reading-the-results)
and repeat the exercise on their own curated family. Check why complete
agreement can fail a coverage requirement and why the most common amino
acid can differ from the reference. Use the [doublecortin questions](evidence/dcx_domains.md#before-opening-the-lesson)
to check whether a reader can separate annotation boundaries, construct
limits and represented groups. The two annotations leave physical
boundary validation open. Browser inspection remains a separate review.

**Family delivery review.** A scientist should be able to run the F1
example in an installed environment from local inputs and explain the
[expected table](scientific_benchmarks.md#f1-family-projection).
Treat F2, F3 and graphical interaction as separate reviews. A new
inference provider is unnecessary for this delivery.

## Phase 3 · Functional and biophysical characterization

**First A1 and A2 control · 28 December 2026.** The [experimental API](../docs/api.md#function)
reviews a supplied claim on a source form, another construct and its
loaded copies. [Lesson 10](../docs/cookbook/10_function.md) uses illustrative
records and the real 5IP4 inputs. It separates explicit contradiction,
an untested claim, uncertainty and incomplete coverage. The [local checks](optional_engine_review.md#functional-scope-follow-up)
cover the installed package and the molecular exercise. Inference and
independent validation remain open.

**Single-sequence control · 28 December 2026.** The [profile review](../docs/api.md#single-sequence-profiles)
retains the original axis, effective input, mask, scale and supplied
uncertainties. [Lesson 11](../docs/cookbook/11_position_profile.md)
checks a repeated letter without a structure, then follows an illustrative
profile on the two 5IP4 copies. Both examples use supplied values.
The [local checks](optional_engine_review.md#single-sequence-profile-follow-up)
include the standalone lesson with molecular and model imports blocked.

**Two measured properties · 28 December 2026.** The [comparison](../docs/api.md#compare-two-measurements)
checks the forms, assay, endpoint definition and named experimental
conditions. [Lesson 12](../docs/cookbook/12_properties.md) uses synthetic
measurements to distinguish a point, a limit and an unavailable difference.
The [B2 controls](scientific_benchmarks.md#b2-property-and-variant-comparisons)
also check the effect of a declared error correlation. The [local checks](optional_engine_review.md#property-comparison-follow-up)
cover the installed client and a separate run with the minimum declared
versions of the three support libraries.

- **A1 and A2.** Give a second reader the [scope questions](functional_annotation.md#review-a-supplied-claim).
  Repeat with independently supplied records whose exact effective
  inputs, vocabulary releases and contexts are known. Use Sabueso for
  existing annotations and their published support.
- **B1 and B2.** Give a second reader the [signed example](biophysical_properties.md#worked-comparison)
  and an incompatible measurement. Repeat with independently supplied
  readings and the original protocol. Check which conditions apply,
  how the states were defined and whether error correlation is known.
  For [folded fractions](biophysical_properties.md#review-observed-folding-changes),
  review observed changes separately from conservation and from prospective
  stability estimates. Require evidence for the specific endpoint.
- **Single sequence.** Ask a second reader to repeat the [sequence control](scientific_benchmarks.md#single-sequence-profile).
  Review an independently supplied method output with a documented
  position map and score definition. Assess a method for new predictions
  separately under phase 5.
- **Folding evidence.** Use the [joint review](#folding-and-stability-on-a-loaded-protein)
  to test how incomplete assay coverage limits a claim about a folding
  nucleus. Check that the report still works without a family alignment.

## Phase 4 · Variants and proteoforms

**V1 and V3 · 31 December 2026.** [Lesson 37](../docs/cookbook/37_feature_sites.md)
places supplied isoform, processing and modification reports on both
sequence axes. Alternative source sites and ambiguous sequence mapping
are independently visible. [Lesson 38](../docs/cookbook/38_variant_effects.md)
uses `variant.assess_variant_effects` for an ordered series on one
dimensionless readout. Explicit pairs preserve repeated forms, paired
uncertainty, missing measurements, conditions and prior forecasts.
A precomputed map can supply single-substitution context. The synthetic
cases test interpretation. The next independent case needs documented
sample identities, alternative localization evidence, assay definitions
and paired uncertainties. V2 prediction remains a separate review.

**Implemented subset · 29 December 2026.** The [V1 comparison](variants_and_proteoforms.md#compare-complete-sequences)
now covers two complete declared sequences. [Lesson 19](../docs/cookbook/19_proteoforms.md)
separates localized changes, unknown correspondence and chemical
differences. This first comparison left the independent site evidence
for the subsequent V1 delivery.

**V1** requires two specified forms. Establish reference, processing,
chemical state and correspondence using the owning tools. Exercise a
reference mismatch and a coordinate gap. **V3** requires comparable
observations under the phase 3 measurement definition. Recover the
[matched contrast](variants_and_proteoforms.md#observed-and-predicted-effects),
its limitations and an earlier forecast if available. Change the assay,
withhold the comparator and introduce a second form difference separately.
Verify which comparison survives and when attribution must remain open.

**Folding stability.** [Check the reported difference](biophysical_properties.md#review-a-reported-folding-energy-change)
for state direction, form order, units and censoring. Then check
comparability of independently supplied observations, including conditions,
state definitions and uncertainty. The two-reading controls use synthetic
measurements. Independent study-level validation remains open.

**B2, V1 and V3 · 29 December 2026.** [Lesson 21](../docs/cookbook/21_proteoform_ddg.md)
connects the complete form comparison to supplied folding measurements
and their uncertainty definitions. [Two WW pairs](scientific_benchmarks.md#two-ww-pairs-and-one-structure)
exercise the distinction between a measured pair and a mapped site.
The current operation requires exact study labels when selecting by
conditions or states. It leaves cross-study equivalence and statistical
combination of separate reports open.

**Family and molecular context · 29 December 2026.** [Lesson 22](../docs/cookbook/22_folding_context.md)
links the supplied measurements to the original family columns and
existing molecular placements. The [joint controls](scientific_benchmarks.md#family-and-structure-at-a-measured-position)
distinguish a failed sequence comparison, an unavailable molecular map
and partial family coverage. Independent review with a measured ΔΔG
series, a corresponding curated family and an identified structural
form from the same case remains open.

**Two studies on one structure · 29 December 2026.** [Lesson 23](../docs/cookbook/23_myoglobin_contrasts.md)
combines two published thermal contrasts, early protection, a curated
alignment excerpt and 1MBO. The [source review](evidence/myoglobin_contrasts.md)
records a conditional assignment for the recombinant samples. The next
scientific check needs independently documented sample sequences and
processing, row-specific uncertainty and a family reference that can
be placed on the experimental form. Keep the present case as a control
for missing information and different chemical states.

## Phase 5 · Prediction and representation

| Review separately | Evidence needed to proceed | Independent check |
| --- | --- | --- |
| Position profile, then other A1, A2 or B1 tasks | Consumer, precise endpoint, lawful local provider, explicit limits and suitable reference data | Compare a baseline, missing coverage and an independent set. Distinguish the sequence prediction from the coordinate measurement. |
| V2 variant prediction | V1 context and an independently defined endpoint | Compare with V3 after reserving observations from the prediction step. Check applicability, direction, uncertainty and unsupported cases. |
| B1 folding profiles and V2 folding ΔΔG | [Separate method reviews](#method-reviews) and supplied estimates | Assess each endpoint against its own independent observations. Compare a sequence and a structure method for ΔΔG using the [review design](folding_and_stability.md#proposed-first-reviews). |
| R1 and R2 representations | Independent consumer and a defined use for the array | Recover [token coverage](protein_representations.md#worked-position-control), then test additional value on held-out families. |

Follow the [provider review](engine_integration_policy.md) and record a
[qualification decision](validation.md#qualification-record) per method.
A well-documented negative result concludes a review. A saved method
output alone cannot qualify its execution or scientific performance.

**Disorder · 28 December 2026.** [Lesson 13](../docs/cookbook/13_disorder.md)
compares [archived submissions](evidence/caid_disorder.md) on a common
reference. [Lesson 14](../docs/cookbook/14_installed_disorder.md) checks
the [local CPU build](evidence/metapredict_check.md), the V3 checkpoint,
two readings of 5IP4 and the U/C case. Execution is reproducible on
this construct. The public API still handles supplied profiles only.

Next, evaluate the installed revision on an independent labelled panel.
Document potential training overlap and group related sequences before
evaluating generalization. Reuse the paired coverage and ranking rules
from the archival study, with explicit counts for unsupported inputs.
Resolve model and output terms before provider adoption. Require an
explicit source for the complete sequence if a selected molecular copy
lacks coordinates. Recheck identity after any preprocessing.

**Provider and archive follow-up · 31 December 2026.** The [CAID3 panel](../docs/cookbook/28_disorder_panel.md)
reproduces archived results and checks the direct input alphabet.
The installed run needs the [verified local environment](evidence/metapredict_check.md#environment)
and a coordinated build. The [S669 comparison](../docs/cookbook/29_stability_sources.md)
now includes the original deposit. The DDGun discrepancy persists.
The [source review](evidence/milestones.md#stability-archives) explains
why the published S461 family count leaves the family split open.

## Phase 6 · Assess supplied designs

**Implemented subset · 29 December 2026.** [Lesson 20](../docs/cookbook/20_design_review.md)
checks the three questions below using supplied records. The [D1 tests](../tests/test_design.py)
also cover a parentless brief, explicit exclusions and conflicts.
The [scope review](evidence/test_design_scope.py) changes a permitted
interval while holding measurements fixed. Review of independent
historical records, plan and attempt accounting, and requirements with
physical units remain open.

**Historical follow-up · 31 December 2026.** [Lesson 30](../docs/cookbook/30_enzyme_review.md)
uses the yeast TIM measurements with a retrospective brief. The
[design API](../docs/api.md#design) now accepts physical difference
limits and attempt records. The [source review](evidence/milestones.md#enzyme-records)
identifies the missing sequence and condition evidence.

Apply the [three design questions](protein_design.md#anatomy-of-a-brief)
to a fixed problem and two different computational plans. Check that a
budget change alone leaves the problem intact, actual attempts retain
their own outcomes and a new requirement revises the problem.

Use [D1](scientific_benchmarks.md#d1-candidate-review) on a supplied brief
and proposals with and without a parent. Recover ancestry when applicable,
requirements, independent evidence, missing checks and any conflicts.
Use [D4](protein_design.md#regional-redesign) to verify the permitted
region, intended effect and retained properties independently. Revise a
map and inspect only the affected assertions in this result. Repeat
without access to any generator.

## Phase 7 · Design and redesign

Review D2 and D4 by task. Distinguish proposals on a supplied backbone,
redesign of an existing protein or region and design without a parent.
Each requires the corresponding phase 6 assessment and a separate method
review. Check identity, origin, duplicates, failed or interrupted work and
the case with no usable proposal. Require [independent evidence of utility](scientific_benchmarks.md#evidence-of-design-utility)
before claiming success for any task.

## Phase 8 · Complete products and collaboration

- **D5.** Repeat the [three-format review](scientific_vision.md#one-purpose-three-molecular-formats)
  with PeptideMT. Link a single isolated assessment to two placements.
  Withdraw the product measurement, then change the brief. Check which
  conclusions concern each component and the complete product.
- **D3.** Review the [proposed ModelMT exchange](integration_with_molsyssuite.md#working-with-modelmt)
  and BindingMT assessments for specified partners independently. Account
  for shared evidence. Verify a product with no specified partner.
  Test a second product class before generalizing a requirement.

**Product follow-up · 31 December 2026.** [Lesson 31](../docs/cookbook/31_peptide_product.md)
uses the saved PeptideMT assessment with two placements, a withdrawn
reading and a revised whole-product threshold. A real product case
and independent owner review remain open.

These exchanges can be checked with supplied records independently of
phase 7. Verify one public handoff at a time with its owner.

## Evidence required for the next decisions

**31 December 2026 · revision `448ab9c`.** The [installed review](evidence/installed_review.md)
completed the Linux wheel, Recorda and CPU checks requested below.
All 740 source tests passed. The separate installed selections passed
199 package checks and 41 integration checks. The [CAID3 comparison](evidence/installed_review.md#fixed-disorder-controls)
covers 318 inputs. The [tdTomato example](evidence/combined_studies.md#tdtomato)
and [P52270 deposit](evidence/combined_studies.md#model-and-crystal)
now supply the original product and structural controls. Follow the
[current decisions](#current-decisions-on-the-ten-milestones) for the
remaining owner and scientific reviews.

**31 December 2026.** The [source review](evidence/follow_up.md)
and [lessons 32–36](../docs/cookbook/README.md#benchmark-register)
provide the following gates.

- Compare an independent reader's first pass on structure, family
  sampling and folding with the archived sources. Resolve disagreements
  before treating the examples as usability evidence.
- Qualify the installed package in the coordinated Linux turn and
  reconcile membership with MolSysSuite. The [folding](architecture.md#folding-review-record)
  and [variant records](architecture.md#variant-review-records) have source
  evidence. Repeat the checks against the installed provider.
- Review shared annotations and obtain development inventories before
  any family holdout. Run the fixed local V3 control and the eligible
  panel separately. Preserve checkpoint identity and missing labels.
- Require independent early labels with time and assay metadata for
  the next folding comparison. Keep the native protection study separate.
- Reconcile the TIM discrepancy against primary readings and verify
  complete forms and conditions before accepting a physical requirement.
- Require an identified complete product and its own measurement for
  the peptide exercise. For structural candidates, verify the actual
  maps and confidence axes. Claim association only for specified partners.

## Done for each delivery

- State the scientific question, scope, consumer, existing tools and
  added result. Record exact inputs and revisions, axes, units, uncertainty,
  applicable domain, exclusions and one positive and one negative control.
- Check the [support libraries](architecture.md#recorda-and-supporting-tools)
  where applicable. Exercise installed examples, argument diagnostics,
  optional dependencies, offline behavior, attribution and Recorda
  capture. Preserve the scientific answer when optional services are absent.
- Apply E1 and E2 to the results actually used. Reuse the
  [revision](evidence/README.md#review-a-map-revision),
  [index](evidence/evidence_index.md), [snapshot](evidence/snapshot.md)
  and [correction](evidence/impact_review.md) controls when relevant.
  Keep a new general reader, project dependency graph or evidence service
  outside the delivery. Require a concrete scientific use for a new format.
- Provide a runnable example, an independent review and the remaining
  limitations. Keep executed controls, scientific qualification and
  release decisions separate. Report each outcome to its owner.
