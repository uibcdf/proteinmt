# ProteinMT developer guide

**1 January 2027.** Resume from the [development checkpoint](checkpoint.md)
for the current API, tested revisions, shared inputs and next validation
steps. The [course](../docs/cookbook/README.md) connects the 67 lessons
to their controls. The dated reviews below retain their original scope.

Read the [proposed definition](charter.md#proposed-definition) and
[scientific vision](scientific_vision.md). Start from a protein in
MolSysMT, a local sequence, a supplied family, distinct forms or a
scientific problem without a parent. The [parallel work plan](implementation_plan.md#work-that-can-proceed-in-parallel)
shows which reviews can begin independently.

**28 December 2026.** MolSysSuite [registered ProteinMT](reporting_protocol.md#local-reports)
as an incubating primary scientific component. The locally installable
[Python package](../docs/api.md) then exposed five experimental namespaces.
The [API audit](public_api_design.md#public-api-audit) records the current
decisions, fixed inconsistencies and checks.
Use the [course and benchmark register](../docs/cookbook/README.md)
for reproducible examples. Independent utility, prediction accuracy,
distribution and platform reviews remain open.

**29 December 2026.** [Compare two proteoforms](../docs/api.md#compare-two-proteoforms)
on both sequence axes. The sixth public namespace,
[`design`](../docs/api.md#design), reviews a supplied proposal requirement
by requirement. Lessons 19 and 20 cover the implemented cases.

## Where to start

| Goal | Read | Check |
| --- | --- | --- |
| Understand what belongs here | [Charter](charter.md) and [scope](scientific_scope.md) | [Boundaries with Sabueso, MolSysMT and specialists](boundaries.md) |
| Prepare the first scientific reviews | [Roadmap](roadmap.md#what-to-do-first) and [action plan](implementation_plan.md#first-reviews) | [Independent utility review](validation.md#does-the-operation-help-a-scientist) |
| Examine a loaded protein | [Inspect one protein](protein_characterization.md#start-from-a-loaded-protein) or [two copies](protein_characterization.md#inspect-a-region-in-context) | [Selection and context](public_api_design.md#context-and-selection) |
| Inspect a residue in a helix | [Read areas and atom coverage](protein_characterization.md#inspect-residue-accessibility) | [Selection, extraction and missing coordinates](protein_characterization.md#accessibility-controls) |
| Identify neighbors beyond the helix | [Inspect spatial neighbors](protein_characterization.md#inspect-spatial-neighbors) | [Contacts across copies and models](protein_characterization.md#contact-controls) |
| Follow contacts and exposure between structures | [Compare residue environments](protein_characterization.md#compare-residue-environments) | [Distance thresholds, atom inventories and unpaired residues](protein_characterization.md#residue-environment-controls) |
| Follow a region across models or frames | [Compare class and extent](protein_characterization.md#compare-regions-across-structures) | [Trp-Cage and villin HP35 controls](protein_characterization.md#checks-across-structures) |
| Measure variation in a residue's surroundings | [Follow exposure and recurring contacts](protein_characterization.md#follow-a-residue-environment-across-structures) | [Contact frequencies and contributing structures](protein_characterization.md#residue-environment-series-controls) |
| Identify the contributing structures | [Trace stored IDs and indices](protein_characterization.md#trace-the-contributing-structures) | [Repeated selections and missing labels](evidence/test_region_series.py) |
| Compare regions in two loaded forms | [Follow a region between chains](protein_characterization.md#compare-two-loaded-forms) | [Different group axes and incomplete correspondence](protein_characterization.md#controls-comparing-two-loaded-forms) |
| Compare two protein forms | [Differences and effects](variants_and_proteoforms.md#observed-and-predicted-effects) | [Matching measurements](evidence/form_review.md) |
| Locate a difference between complete forms | [Both sequence axes](../docs/cookbook/19_proteoforms.md) | [Reciprocal maps and terminal gaps](evidence/test_proteoform_maps.py) |
| Analyze a supplied alignment now | [Run the family profile](evidence/family_profile.md) | [Inspect a small molecular projection](evidence/family_profile.md#inspect-coverage-on-a-structure) |
| Compare conservation, exposure and folding evidence | [Order residues on a loaded protein](protein_families_and_evolution.md#inspect-conserved-residues-on-a-loaded-protein) | [Review matched folded fractions](biophysical_properties.md#review-observed-folding-changes) |
| Check whether a family alignment covers a measured residue | [Map a myoglobin fragment](../docs/cookbook/15_myoglobin.md) | [Verify the interval and reproduce the counts](evidence/myoglobin_family.md) |
| Follow an interval or substitution across copies | [Trace an experiment on two copies](folding_and_stability.md#trace-an-experiment-on-two-copies) | [Inspect the coverage checks](evidence/test_folding_review.py) |
| Locate observations in a region of a loaded protein | [Read a regional profile](protein_characterization.md#read-a-regional-profile) and [inspect the observations](folding_and_stability.md#regional-scope-of-an-observation) | [Model, copy and selection controls](scientific_benchmarks.md#regional-evidence-on-one-copy) |
| Find regions with folding observations across a chain | [Inspect 1MBO and trace a record](../docs/cookbook/24_folding_regions.md) | [Coverage and repeated placements](scientific_benchmarks.md#folding-observations-across-regions) |
| Inspect experimental coverage within one region | [Compare selections at Val66](../docs/cookbook/25_regional_coverage.md) | [Resolution and missing counts](scientific_benchmarks.md#coverage-by-experimental-resolution) |
| Check a published NMR observation on a structure | [Independent review questions](evidence/tc5b_review.md) | [Worked TC5b example](folding_and_stability.md#inspect-native-exchange-in-tc5b) |
| Separate early protection from native exchange | [Independent review questions](evidence/apomyoglobin_review.md) | [Apomyoglobin refolding](folding_and_stability.md#inspect-early-protection-in-apomyoglobin) and [timing checks](scientific_benchmarks.md#apomyoglobin-pulse-profiles) |
| Trace a reported Φ on its reference form | [Independent review questions](evidence/tc10b_review.md) | [TC10b interpretation](folding_and_stability.md#inspect-reported-phi-in-tc10b) and [2JOF controls](scientific_benchmarks.md#tc10b-barrier-evidence) |
| Compare reported folding Φ with family conservation | [Read the source population](evidence/ww_phi.md#source-population) | [TC10b and Pin1 WW](../docs/cookbook/26_phi_conservation.md) and [exposure controls](scientific_benchmarks.md#folding-phi-and-conservation-in-pin1-ww) |
| Check the five follow-up studies | [Relative exposure](evidence/phi_exposure.md) and [source records](evidence/milestones.md) | [Lessons 27–31](../docs/cookbook/README.md#benchmark-register) |
| Verify the next decisions | [Independent review sheet](evidence/independent_review.md) and [source evidence](evidence/follow_up.md) | [Lessons 32–36](../docs/cookbook/README.md#benchmark-register) |
| Interpret an equilibrium estimate on the same structure | [Independent review questions](evidence/tc10b_review.md#equilibrium-review) | [TC10b energy](folding_and_stability.md#inspect-an-equilibrium-estimate-in-tc10b) and [study identity controls](scientific_benchmarks.md#tc10b-equilibrium-energy) |
| Interpret a measured ΔΔG without a sequence change | [Check the Pin WW constructs and conditions](evidence/pin_ww.md#before-opening-the-results) | [Whole-form energy and residue placement](../docs/cookbook/16_pin_ww.md) |
| Trace a single-substitution ΔΔG to a selected group | [Read the two experimental tables](evidence/ww_substitution.md#questions-for-independent-review) | [WW forms 5 and 5-F on two models](../docs/cookbook/17_ww_substitution.md) |
| Find measurements for a pair of proteoforms | [Select the experimental pair](../docs/cookbook/21_proteoform_ddg.md) | [Two WW pairs and one structure](scientific_benchmarks.md#two-ww-pairs-and-one-structure) |
| Check a measurement against a family and loaded copies | [Follow one position](../docs/cookbook/22_folding_context.md) | [Separate the three denominators](scientific_benchmarks.md#family-and-structure-at-a-measured-position) |
| Trace a residue shared by two experimental studies | [Inspect myoglobin Val66](../docs/cookbook/23_myoglobin_contrasts.md) | [Check sample identity and numbering](evidence/myoglobin_contrasts.md) |
| Assess a saved folding ΔΔG | [Review questions](evidence/ddg_benchmark.md#questions-before-opening-the-results) | [A matched pair and two label releases](../docs/cookbook/18_ddg_benchmark.md) |
| Check whether a consensus depends on sampling | [Balance declared sampling strata](protein_families_and_evolution.md#check-sensitivity-to-sampling) | [Compare alignments on the original reference](protein_families_and_evolution.md#compare-panels-or-alignment-revisions) |
| Plan the folding and stability work | [Roadmap](roadmap.md#folding-and-stability) and [implementation steps](implementation_plan.md#folding-and-stability-on-a-loaded-protein) | [Acceptance case on two copies](scientific_benchmarks.md#folding-evidence-on-a-loaded-protein) |
| Assess evidence for a folding nucleus or stability change | [Literature and candidate methods](folding_and_stability.md) | [Normalize a reported ΔΔG and its bound](biophysical_properties.md#review-a-reported-folding-energy-change) |
| Find implemented and proposed functions | [Public API](../docs/api.md), [essential operations](operations.md) and [notebook examples](public_api_design.md) | [Capability map](scientific_capabilities.md) and [benchmarks](scientific_benchmarks.md) |
| Review the 29 December notebook interface | [Original 22 functions](notebook_review.md) | [Reproduce the display checks](notebook_review.md#reproduce-the-function-sample) |
| Check a functional claim on a fragment | [Evidence and scope](functional_annotation.md#review-a-supplied-claim) | [Two copies of 5IP4](../docs/cookbook/10_function.md) |
| Compare measured properties | [Worked comparison](biophysical_properties.md#worked-comparison) | [Units, conditions and reporting limits](../docs/cookbook/12_properties.md) |
| Analyze a protein without relatives | [Property profile](biophysical_properties.md#a-useful-result-for-a-single-protein) | [Single-sequence lesson](../docs/cookbook/11_position_profile.md) and [profile controls](scientific_benchmarks.md#single-sequence-profile) |
| Compare archived disorder predictions | [CAID3 coverage and results](evidence/caid_disorder.md) | [Lesson 13](../docs/cookbook/13_disorder.md) and [regression checks](evidence/test_caid_disorder.py) |
| Verify the local disorder provider on 5IP4 | [CPU experiment and limits](evidence/metapredict_check.md) | [Lesson 14](../docs/cookbook/14_installed_disorder.md) and [failure controls](evidence/test_metapredict_check.py) |
| Review design requirements | [Supplied proposals](../docs/cookbook/20_design_review.md) and [parentless design](protein_design.md#problem-classes) | [Revised scope](evidence/test_design_scope.py) and [three product formats](scientific_vision.md#one-purpose-three-molecular-formats) |
| Evaluate a scientific method | [Provider inventory](engine_inventory.md) and [integration review](engine_integration_policy.md) | [Validation](validation.md) and [qualification](validation.md#qualification-record) |

## Scientific areas

| Guide | Main question |
| --- | --- |
| [Characterization](protein_characterization.md) | Which region contains a selected position and what evidence supports its boundaries? |
| [Families and evolution](protein_families_and_evolution.md) | How does the family sample, alignment or domain choice affect interpretation? |
| [Functional annotation](functional_annotation.md) | Which function, location or regional role has evidence and of what kind? |
| [Biophysical properties](biophysical_properties.md) | Which observables can be compared under which conditions? |
| [Variants and proteoforms](variants_and_proteoforms.md) | What changed in the protein, which effects were measured and which are predictions? |
| [Representations](protein_representations.md) | Which positions and contexts contributed to a vector or matrix? |
| [Design](protein_design.md#anatomy-of-a-brief) | What protein or regional redesign could serve a purpose, and which requirements have independent support? |

## Engineering and coordination

- The [charter](charter.md) records the alternatives considered. Review
  [component exchanges](integration_with_molsyssuite.md) before adding
  a feature or a dependency.
- The [conceptual data model](conceptual_data_model.md) describes
  identities and relationships. [Records](records.md) defines the
  semantics of axes, evidence, status and comparisons.
- [Architecture](architecture.md) covers execution, privacy, optional
  engines, attribution and Recorda.
- The [package and dependency review](optional_engine_review.md)
  covers the first manifest and the installed and checkout checks.
- [Reference use cases](reference_use_cases.md) connect scientific work
  to the [roadmap](roadmap.md) and its acceptance questions.
- Follow the [reporting protocol](reporting_protocol.md) and
  [contributor instructions](../AGENTS.md). The
  [central review](https://git.uibcdf.org/MolI/MolSysSuite/issues/145)
  owns suite scope. [ProteinMT #1](https://git.uibcdf.org/MolI/proteinmt/issues/1)
  owns local receiving.

## Supporting checkout studies

These studies exercise limited questions about identity, scientific
interpretation and readback. They remain available as controls for
scientific results. No project database or generic evidence service is
required to use a protein operation.

| Exercise | Reproduce | Inspect |
| --- | --- | --- |
| A repeated family observation | [Alignment example](evidence/family_profile.md) | [Profile tests](evidence/test_family_profile.py) |
| One Pfam interval on both copies of 1TCD | [Inputs and review questions](evidence/tim_family.md) and [lesson 7](../docs/cookbook/07_tim_family.md) | [Deposit, sampling and viewer checks](evidence/test_tim_family.py) |
| Domain intervals and alternate alignments | [Review questions and inputs](evidence/tim_alignments.md) and [lesson 8](../docs/cookbook/08_domains.md) | [Domain checks](evidence/test_domain_architecture.py) and [alignment checks](evidence/test_tim_alignments.py) |
| Two human doublecortin repeats on a partial construct | [Numbering and input records](evidence/dcx_domains.md) and [lesson 9](../docs/cookbook/09_doublecortin.md) | [Chain coverage checks](evidence/test_dcx_domains.py) |
| Two forms and an earlier forecast | [Matched readings](evidence/form_review.md#compare-two-readings-with-an-archived-forecast) | [Form tests](evidence/test_form_review.py) |
| Isolated peptide and protein context | [PeptideMT example](evidence/form_review.md#locate-positions-and-reopen-peptide-evidence) | [PeptideMT collaboration](protein_design.md#collaboration-with-peptidemt) |
| Published predictions and a changed map | [Original study](evidence/README.md) and [map revision](evidence/README.md#review-a-map-revision) | [Replay tests](evidence/test_replay.py) and [revision tests](evidence/test_revision_review.py) |
| Repeated use of a source | [Evidence index](evidence/evidence_index.md) | [Identity tests](evidence/test_evidence_index.py) |
| Relocated records | [Local snapshot](evidence/snapshot.md) | [Readback tests](evidence/test_snapshot.py) |
| A corrected measurement | [Impact review](evidence/impact_review.md) | [Scope tests](evidence/test_impact_review.py) |

## Evidence labels

**Observed** means that the specified control ran at the cited revisions.
**Proposed** means that an interface or responsibility is open to review.
**Qualified** requires independent scientific evidence in a stated domain.
No ProteinMT method currently has that status.

The upstream [scientific model census](https://git.uibcdf.org/MolI/molsysmt/src/commit/24c21895b39a86292441ef82caf1cbd0524093d4/devguide/scientific_models/README.md)
documents the original source review. The [local inventory](engine_inventory.md)
records the ProteinMT assessment. Source availability alone establishes
neither installation nor permission to redistribute.
