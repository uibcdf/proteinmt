# Scientific roadmap

**Proposed priorities · 27 December 2026.** The [definition](charter.md#proposed-definition)
connects protein characterization, interpretation, prediction and design.
A useful result answers a protein question directly in Python. The
[implementation plan](implementation_plan.md) gives the work and checks.
The [capability map](scientific_capabilities.md) connects the nine phases
to the [seven proposed scientific areas](operations.md).

## Which functional questions reach this position?

**1 January 2027.** Review the original claim and evidence on their own
form. Follow the corresponding interval into the characterized protein
and check which positions overlap a domain or have a saved score.
Compare the original record count with the number of times it appears
across questions. [Plan](implementation_plan.md#ten-milestones-for-functional-context) · [Cases](evidence/functional_context.md)

## Which observations belong to the same protein position?

**1 January 2027.** The integrated review connects a loaded group to its
reference, family column, overlapping domains and experimental evidence.
The reader can move from a reference position back to its selected
copies in a particular structure. Check the time and errors involved
in recovering those relationships in a separate reader exercise.
[Implementation plan](implementation_plan.md#ten-milestones-for-integrated-protein-characterization) · [Controls](evidence/protein_context.md)

## Which exposure and measurement comparisons are supported?

**31 December 2026.** The [biophysical milestones](implementation_plan.md#ten-milestones-for-biophysical-characterization)
extend the existing molecular review to a region, changes between
models and comparisons between copies. The [source study](evidence/biophysical_review.md)
also follows physical quantities across whole-protein assay tables.
Next compare the reported coverage and exclusions with an independent
review of the specimens and measurement conditions.

## What supports a statement about this structure?

**31 December 2026.** The [structural milestones](implementation_plan.md#ten-milestones-for-structural-evidence)
start with a loaded system. Inspect the [selected residues and model
differences](../docs/cookbook/51_structure_summary.md) before introducing
a sequence. For an existing molecular correspondence, check the
[deposit and coordinate history](evidence/structural_evidence.md).
Keep experimental scope separate when locating [one amide probe](../docs/cookbook/55_protection_context.md).
The next scientific review needs a documented reconstruction, a verified
biological boundary and a first pass by an independent reader.

## Which positions support a comparison?

**31 December 2026.** The [ten follow-up milestones](implementation_plan.md#ten-follow-up-milestones-for-position-evidence)
connect the molecular and family reviews. The [5IP4 lesson](../docs/cookbook/47_profile_copies.md)
starts with a loaded protein. The [archive lesson](../docs/cookbook/50_archive_context.md)
starts with published scores and follows one case back to a loaded
structure. Keep the [independent review](evidence/follow_up.md#independent-reading)
and checkpoint-linked development inventories open.

## What to do first

**28 December 2026.** [Registration](reporting_protocol.md#local-reports)
is complete. The [experimental API](../docs/api.md) and [worked lessons](../docs/cookbook/README.md)
support three independent scientific reviews. The [first manifest](optional_engine_review.md)
still needs central reconciliation.
Measure what a researcher can establish with today's tools and where
ProteinMT would remove an error or repeated manual step. The
[acceptance questions](implementation_plan.md#first-reviews) apply
before any public interface is fixed.

| What the researcher has | First useful answer | What can run now |
| --- | --- | --- |
| One protein in MolSysMT | Which regions intersect the selection, and how certain are their boundaries? | [Automatic chain assessment, regions and copy agreement](protein_characterization.md#additional-controls-on-loaded-systems) in 181L and 1TCD |
| A family alignment, optionally with a structure | How frequent is this protein's residue relative to the family consensus, and where can the result be placed? | [Counts and reference choice](protein_families_and_evolution.md#what-does-a-color-mean) and [residue environments](protein_families_and_evolution.md#inspect-conserved-residues-on-a-loaded-protein) |
| Two forms, with measurements when available | Which differences affect interpretation? Which effects were observed and which remain unresolved? | [Illustrative form and measurement comparisons](evidence/form_review.md) |

**First package review.** Prioritize one direct characterization
question on a loaded protein (C1) and a standalone profile (F1). Share
the molecular correspondence checks (M1) where needed. Each can advance
on its own evidence. If the C1 review favors direct MolSysMT use, keep
the example and deliver F1 independently. The [TIM study](evidence/tim_family.md)
now uses an excerpt of a Pfam alignment on two copies of 1TCD. Its
independent review can proceed alongside the single-protein review.

## Folding and stability

Make two questions central to ProteinMT. **Which positions have evidence
for a role in folding? How does a specified substitution change folding
free energy?** A scientist should be able to start from a protein in
MolSysMT, select a residue or region and inspect the evidence for each
answer in the same view.

The [two-copy control](folding_and_stability.md#trace-an-experiment-on-two-copies)
connects the three starting points above. It accepts supplied protection,
Φ and energy records independently. A family alignment is optional.
The [published TC5b control](folding_and_stability.md#inspect-native-exchange-in-tc5b)
follows the measured protons into a loaded NMR structure.
The [apomyoglobin example](folding_and_stability.md#inspect-early-protection-in-apomyoglobin)
keeps refolding times separate from the labeling pulse and the
experimental form distinct from the crystal used for mapping.
[Lesson 15](../docs/cookbook/15_myoglobin.md) adds a family interval
to the same crystal and checks which observations have a column. The
[TC10b comparison](folding_and_stability.md#inspect-reported-phi-in-tc10b)
connects published folding Φ values to the matching sequence. The
[next review](implementation_plan.md#folding-and-stability-on-a-loaded-protein)
compares those results with a scientist's independent answer.

| Stage | What the scientist should be able to establish |
| --- | --- |
| Phases 1–2 | Where the position lies in each copy, which contacts recur, how exposed it is and whether the most conserved positions change with sampling or alignment. |
| Phase 3 | Which residues or intervals have evidence of early protection, native protection or participation in the folding barrier. Show where the evidence is insufficient to identify a folding nucleus. |
| Phase 4 | What a particular substitution changed in a measured form, including the direction, uncertainty and conditions of a folding ΔΔG. |
| Phase 5 | What a qualified method can estimate for an unmeasured case and where it must abstain. Evaluate folding sites and ΔΔG as separate prediction tasks. |
| Phases 6–8 | Which folding or stability requirements of a supplied design have independent support in the actual product form. |

The [literature review](folding_and_stability.md) records the candidate
methods. The [checkout controls](evidence/family_profile.md#sampling-and-energy-controls)
cover sampling, correspondence and interpretation of supplied values.
Identifying folding nuclei and predicting ΔΔG remain scientific goals.

## Parallel work

The phases below describe outcomes. Use this table to decide what can
start and the [implementation plan](implementation_plan.md#work-that-can-proceed-in-parallel)
to identify the next dependency. The first package is locally installable.
The scientific reviews use existing public tools and supplied material.

| Work | Start | Phases | Next decision |
| --- | --- | --- | --- |
| Foundations and molecular integration | Now | 0, 1 and every delivery | Confirm ownership, public operations and context semantics. |
| Direct characterization | Now | 1, 3 | Decide whether the region interpretation warrants an operation. |
| Families and evolution | Now | 2 | Test the existing placement and sampling controls on an independently curated family. |
| Folding and stability | Published early and native exchange and Φ examples available | 1–5 | Review interpretation independently. Trace a published folding ΔΔG to its exact forms and sign convention. |
| Variants and proteoforms | Early | 3, 4 | Establish form identity before interpreting a measured contrast. |
| Predictive methods | Review feasibility early | 3, 5 | Qualify each endpoint separately. Require an independent use for representations. |
| Protein design and assessment | Define the scientific problem now | 0, 6, 7 | Assess supplied proposals independently of generation. |
| Biotechnology with other components | Review use cases now | 0, 8 | Check evidence for the complete product and its individual parts. |

Review [an enzyme with a history](scientific_vision.md#first-design-review),
a parentless problem and a [reagent containing a peptide](protein_design.md#collaboration-with-peptidemt)
from the outset. Keep the [scientific problem](protein_design.md#anatomy-of-a-brief)
stable while reviewing different computational plans.

## 0 · Identity, architecture and admission

Agree on the [charter](charter.md), [responsibilities](boundaries.md),
direct Python use and dependencies. Keep the membership decision with
[MolSysSuite](https://git.uibcdf.org/MolI/MolSysSuite/issues/149) and
the platform map with [MolI](https://git.uibcdf.org/MolI/MolI/issues/110).

**Exit.** The owners have settled scope and registration. After admission,
the project has received the official foundation with its existing history
and studies intact. Each proposed first delivery names an expected answer,
a counterexample and an independent reviewer.

## 1 · Molecular context and direct characterization

Use a native MolSysMT system and its original axes. On a single copy
ask what structural region contains a selected position. Report the
supported extent and which ends are clipped or unresolved. For another
copy, distinguish changed assignment from missing correspondence.
Across [models or trajectory frames](protein_characterization.md#compare-regions-across-structures),
distinguish persistence of a class from recurrence of an entire region.
Use MolSysMT for selections, backbone order, chemical ends, assignments
and molecular correspondence.

**Exit.** A reviewer can inspect a subset without changing the
underlying calculation, explain an ambiguous placement and distinguish
observed, reconstructed and unavailable coordinates. Check C1 utility
against the [existing baseline](protein_characterization.md#run-the-molecular-control).
A decision to retain an example alone is a valid outcome. M1 remains
available as an integration check for other operations.

## 2 · Families, domains and conservation on structures

Deliver the complete alignment profile with an optional projection onto
the selected protein. Starting from a displayed value, recover the original
column, contributors, exclusions and counting rule. Compare the reference
frequency with the column majority and coverage. Then review domain
placement and sensitivity to sampling, alignment and ancestry.
The [sampling example](protein_families_and_evolution.md#check-sensitivity-to-sampling)
isolates the choice of weights on a synthetic panel.
The [1TCD lesson](../docs/cookbook/07_tim_family.md) repeats this check
with eight Pfam rows and independently checks both copies against the
deposited labels. The [next lesson](../docs/cookbook/08_domains.md)
checks repeated intervals and compares two alignments of the same
samples. [Doublecortin](../docs/cookbook/09_doublecortin.md) separates
the limits of a domain annotation, a construct and its represented
groups. Review with a scientist's curated panel remains open.

**Exit.** A researcher explains a changed consensus from the table, gets
the same family statistics with either copy selected and identifies a
column with no molecular assignment. Optional MolSysViewer display agrees
with the table. A descriptive frequency alone supports no claim of
evolutionary constraint or function.

## 3 · Functional and biophysical characterization

Ask what a region or complete form may do and how to interpret a property
under stated conditions. Use supplied observations and method outputs.
Test a [new sequence without relatives](reference_use_cases.md#a-protein-without-a-database-entry)
with a position profile. Review a functional hypothesis separately from
a reported annotation and a sequence estimate separately from a structural
measurement.

The [folding review](folding_and_stability.md) separates evidence
for early structure and a folding nucleus from the change in equilibrium
stability. Resolve the measured endpoint here before reviewing a variant
contrast in phase 4 or evaluating a prediction in phase 5.

**Exit.** A user can distinguish a covered position from an unassessed one,
an untested claim from a negative finding and two incompatible property
definitions. A saved profile can exercise interpretation. A new prediction
requires the method review in phase 5.

## 4 · Variants, proteoforms and observed effects

Compare explicitly supplied forms and interpret a matched measurement
on each. Keep sequence, processing and chemical state visible. Separate
the observed contrast from attribution to a change. Preserve earlier
forecasts for comparison.

**Exit.** A reviewer recovers a measured difference with its reference and
uncertainty, refuses an incompatible comparison and identifies a confounder
that prevents attribution. Revisit the enzyme brief with those findings.

## 5 · Predictions of properties and variant effects

Review one independent prediction task at a time. Prioritize a position
profile for a single sequence, then a specified property or variant
effect with a real consumer. Assess functional prediction and reusable
representations on their own evidence. Follow the
[provider policy](engine_integration_policy.md).

**Exit per method.** A [qualification record](validation.md#qualification-record)
documents the applicable domain, independent comparison, coverage, uncertainty
and limits. A negative review closes the evaluation without enabling that
method. Other scientific work can continue.

## 6 · Independent assessment of supplied designs

Evaluate candidates provided by a scientist, including a regional redesign
and a candidate with no parent. Compare each requirement against independent
observations and scoped predictions. Accept incomplete evidence without
invoking a generator.

**Exit.** A reviewer recovers the original brief and the [status of each
requirement](records.md#outcome-dimensions). Changing a computational
plan alone preserves the question. Shared evidence remains identifiable.
A later result can change that assessment without changing the candidate.

## 7 · Protein design and redesign

Review proposals for new proteins and enzymes, redesign of an existing
protein or region, and design from a brief without an existing identity.
Keep identity proposals distinct from structural hypotheses for a supplied
identity, as in the [ModelMT proposal](integration_with_molsyssuite.md#working-with-modelmt).

**Exit per design task.** The phase 6 review works independently of the
proposal method. Ancestry, uncertainty, unsuccessful attempts and unmet
requirements are inspectable. Evidence for design utility is appropriate
to the declared task. A generator's score alone cannot establish success.

## 8 · Biotechnology across components

Compare product formats for a reagent, biologic or industrial application.
Link isolated peptide, precursor, processed product and assembly where
relevant. Ask specialists about specified partners, structural models,
membrane context or dynamics when the question requires it.

**Exit.** A scientist can identify which results describe the complete
product, which concern a component and what is still unknown. Include
a case with no partner. A second product class tests whether a conclusion
generalizes. Praxis owns study methodology and the project owns selection.

## Continuing work

Check identity, provenance, diagnostics, attribution, persistence where
needed and scientific validity **within each delivery**. Keep the
[offline studies](evidence/README.md) as controls. Pause expansion of
generic readers, indexes, snapshots and revision tracking. Reconsider a
specific exchange when a scientific operation and an independent consumer
demonstrate the missing capability. No engine, public API, license,
distribution channel, release or support matrix is selected here.
