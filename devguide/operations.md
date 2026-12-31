# Essential functions plan

**Scope and implementation.** Start with the question a scientist asks in a
notebook. The answer may be a table, a profile with positions, an
assessment or a set of protein proposals. The [public Python API](../docs/api.md)
lists the implemented experimental operations. Other names below are
proposals. See the [course](../docs/cookbook/README.md) for runnable examples.

| Area | What the scientist wants to know | First result to review |
| --- | --- | --- |
| [`characterization`](#protein-characterization) | How is the selected protein organized? | Regions in context, including uncertain boundaries and coverage by copy |
| [`family`](#families-and-evolution) | What does this protein share with its relatives, and where? | Conservation and coverage on each selected copy |
| [`function`](#functional-annotation) | What might this form or region do? | Functional hypotheses with scope and support |
| [`biophysics`](#biophysical-properties) | How might this protein behave under the conditions of interest? | A defined property or a position profile |
| [`variant`](#variants-and-proteoforms) | What differs between forms, and what effect is measured or predicted? | Separate answers for identity, observation and prediction |
| [`representation`](#representations) | What protein context does a computational representation encode? | An array with position coverage and a meaningful comparison |
| [`design`](#protein-proposals-and-design) | Which existing or new protein could meet this brief? | Assessment by requirement, followed by proposal and redesign |

## Choosing a public operation

1. Identify the [owner](boundaries.md) and try the existing public tools.
   Keep a new operation here when it adds a protein-specific calculation,
   interpretation or proposal. A missing generic primitive belongs with
   its owner.
2. Require a named consumer and a check that distinguishes a useful
   answer from a misleading one. Prefer one result with several views
   when they share a question. Keep a separate operation when the
   necessary inputs, result axes or grounds for abstaining differ.
3. Use a native molecular system and selection when the question concerns
   a molecular copy. Accept an exact sequence, supplied alignment or
   parentless brief independently when that is the actual subject.
   See [input conventions and examples](public_api_design.md).
4. Offer `engine` only to select a method for the same scientific task.
   Review [providers](engine_integration_policy.md) and
   [validation](validation.md) independently for each endpoint.

Review three independent questions first. Start with a selected protein
(C1), a supplied family (F1), or two defined forms (V1 and V3). Use M1
for the molecular correspondence each needs. The [action plan](implementation_plan.md)
gives dependencies and [checks](scientific_benchmarks.md) for each
[capability](scientific_capabilities.md).

## Protein characterization

**C1.** A scientist selects a few positions in a protein. Which structural
regions contain them and where does the evidence for each region end?

| Candidate | Inputs | Answer and limiting case |
| --- | --- | --- |
| `characterization.get_structural_regions` | A native molecular system, output selection and structure indices | The region in context, requested overlap, flanking evidence and uncertain boundaries per copy and frame. Clipping a view creates no new terminus. |
| `characterization.get_residue_environment` | [One loaded structure](protein_characterization.md#inspect-residue-accessibility) or a [series](protein_characterization.md#follow-a-residue-environment-across-structures), optional selection and contact threshold | Inspect solvent accessibility and [neighboring groups](protein_characterization.md#inspect-spatial-neighbors). Follow exposure variation, individual contacts and exact neighborhoods with their contributing structures. |
| `characterization.compare_structural_regions` | [Two loaded forms](protein_characterization.md#compare-two-loaded-forms), one linear chain and structure per side | Which query regions retain their class and full extent? A correspondence gap can leave the answer unresolved even when all paired labels agree. |
| `characterization.compare_residue_environments` | [Two structures or copies](protein_characterization.md#compare-residue-environments), query residues and a contact threshold | Which contacts persist, appear or disappear relative to the reference? Compare accessibility and optional pair distances while preserving gaps and atom coverage. |

Start with [one protein in context](public_api_design.md#one-protein-in-context).
Test a second copy to distinguish an assignment change from a coverage gap.
Use MolSysMT directly for coordinates, individual assignments, selection,
[backbone order and chemical ends](protein_characterization.md#start-from-a-loaded-protein)
and sequence correspondence. Use Sabueso for published annotations. The
[working baseline](protein_characterization.md#run-the-molecular-control)
shows what those molecular operations already provide. Compare it with
the [region study](protein_characterization.md#inspect-a-region-in-context)
on exactly the same system. Keep C1 as a
worked example if the additional interpretation fails its utility review.
Domain membership belongs to F2. Functional predictions require separate
evidence.

Across [models or trajectory frames](protein_characterization.md#compare-regions-across-structures),
follow a group within each chemical state. Report which structures
support the same class and which also support the same full region.
LandscapeMT owns conformational populations and kinetics.

## Families and evolution

**First family operation.** `family.get_conservation_profile` describes
agreement in a supplied alignment. Use `family.project_family_environment`
to place the same profile on one or more copies of a loaded protein.
See [one calculation, two views](public_api_design.md#one-calculation-two-views).

**Working checkout control (F1).** Try the [checkout implementation](evidence/family_profile.md)
of `get_conservation_profile(alignment, *, reference, count_by="occurrence")` using the
[three-row alignment](protein_families_and_evolution.md#first-worked-example).
The caller supplies aligned rows with occurrence IDs and designates one
occurrence as the reference. With equal row weights, report the observed
count over all rows and the frequency of the most common symbol among
observations. Gaps and unresolved symbols contribute only to the coverage
denominator. Return one row per original column, including columns absent
from the reference.
For `count_by="sample"` require supplied sample IDs on the rows. Collapse
only repetitions with the same sample ID and identical aligned observations
for counting. Keep every occurrence in the result. Flag missing IDs or
conflicting rows for one sample instead of silently choosing a row.

| What the user inspects | Expected observation |
| --- | --- |
| Agreement and coverage | All observed symbols agree in columns 0 and 3. Coverage is 3/3 in column 0 and 2/3 in column 3. |
| Ties and missing values | Column 1 retains C and S at equal frequency. Column 4 has coverage 0/3 and an undefined fraction. |
| Reference projection | Reference positions 0, 1 and 2 point to columns 0, 1 and 3. Column 2 has observations but no reference position. |
| Reordered or repeated rows | Reordering preserves the reference. An added copy with its own ID counts in the denominator under equal weighting. |

Review the full table before projecting any values onto a structure.
Label coverage, the most frequent fraction and the [frequency of the
reference symbol](protein_families_and_evolution.md#what-does-a-color-mean)
separately. The checkout exposes the last quantity through
`profile.reference_frequencies` on the full column axis.
Use [`ranked_columns` or `ranked_residues`](protein_families_and_evolution.md#inspect-conserved-residues-on-a-loaded-protein)
with explicit observation and coverage limits. The projected residues
also carry structural profiles and optional [folding observations](biophysical_properties.md#review-observed-folding-changes).
Neither changes the frequency order.
MolSysMT supplies the molecular correspondence. Preserve ambiguity and
missing positions in the values and mask offered to MolSysViewer.
The fraction describes the supplied sample. An evolutionary interpretation
needs a separate [review of sampling and ancestry](protein_families_and_evolution.md#family-research-plan) (F3).

**Supplied matches (F2).** Use [`assess_domain_architecture`](../docs/api.md#supplied-domain-intervals)
with a named form and source intervals. Review agreement, order,
overlapping positions, coverage and alternative maps. The [repeat
exercise](../docs/cookbook/08_domains.md) distinguishes one disputed
placement from two separately reported matches.

**Working comparisons (F3).** [Check sensitivity to sampling](protein_families_and_evolution.md#check-sensitivity-to-sampling)
with `review_family_sampling`. [Compare supplied panels or alignments](protein_families_and_evolution.md#compare-panels-or-alignment-revisions)
with `compare_conservation_profiles`. Keep the raw counts and source
positions, including when the frequencies agree.

**Available on the complete reference.** Use
[`environment.conservation_at(i)`](../docs/api.md#conservation-at-a-reference-position)
for an original sequence position, including one outside the molecular
selection. [Lesson 22](../docs/cookbook/22_folding_context.md) follows
the same counts from a measured position to its copies.

**Proposed membership assessment.** A future `assess_family_membership`
needs an explicit family definition and independent evidence supporting
the decision rule. A supplied fragment alone leaves whole-protein
membership open.

Start with the full distribution in the profile. A separate
`get_sequence_profile` needs independent demand. Sabueso retains source
retrieval and MolSysMT retains sequence correspondence. See the
[family plan](protein_families_and_evolution.md) for F2 and F3.

## Functional annotation

| Scientific question | Candidate and inputs | Result and limiting case |
| --- | --- | --- |
| What evidence concerns this claim, and how much of its scope is represented? | [`function.assess_functional_annotation`](../docs/api.md#function) with a form, one hypothesis and supplied records | Check the evidence on its source. Inspect sequence coverage on a fragment and represented groups on each molecular copy. |
| What functions might the protein have? | `predict_function` with a sequence or selected protein, vocabulary and method | Tested terms, scores and coverage. A term outside the vocabulary remains untested. |
| Where might this form act? | `predict_localization` with a form, relevant organism context and method | Possible compartments and uncertainty. Precursor and processed form can differ. |
| Which regions may contribute to a particular function? | `predict_functional_regions` with a subject, label definition and method | Position or interval hypotheses with coverage. Preserve overlaps and unassessed termini. |

Use Sabueso directly for reported roles, annotation support or a known
prediction. Use [A1 and A2](scientific_benchmarks.md#a1-and-a2-annotation)
for inference and the [annotation policy](functional_annotation.md)
for unknown labels. Calling the same source twice adds no support.

## Biophysical properties

Use the [literature review](folding_and_stability.md) to distinguish
early protection, the folding barrier and equilibrium stability. The
checkout [links supplied records to molecular copies](folding_and_stability.md#trace-an-experiment-on-two-copies)
and [reviews an existing ΔΔG](biophysical_properties.md#review-a-reported-folding-energy-change).
Prediction operations below remain proposals.

| Scientific question | Candidate and inputs | Result and limiting case |
| --- | --- | --- |
| Which original positions have a supplied estimate? | [`biophysics.review_position_profile`](../docs/api.md#single-sequence-profiles) with an exact sequence and a dimensionless `PositionProfile` | Input and score coverage, a row for each original position and optional molecular placements. A mismatch in the effective input blocks use of the saved scores on this sequence. |
| Can I subtract these two measurements? | [`biophysics.compare_properties`](../docs/api.md#compare-two-measurements) with two declared forms and individual measured readings | A signed difference or limit under compatible conditions. Check `issues` for each mismatch and `uncertainty_issues` for limitations on error propagation. |
| What does a sequence suggest about disorder? | `predict_disorder` with one sequence or selected protein and a method | Position profile, mask and uncertainty where available. Missing coordinates alone establish no disorder. |
| What local structure does the sequence suggest? | `predict_secondary_structure` with a sequence, class definition and method | Classes or probabilities by original position. Compare a coordinate assignment separately. |
| What stability is being estimated? | `predict_stability` with a form, states, conditions and method | A named observable with units and sign convention. Refuse an unspecified reference state. |
| What evidence supports a role in folding? | `assess_folding_evidence` with a form, selection and supplied kinetic or protection records | Keep time, resolution, kinetic model and Φ uncertainty. A native contact or sequence frequency alone cannot identify a folding nucleus. |
| Which regions contain the observed positions? | [Regional methods](../docs/api.md#inspect-all-regions-or-follow-a-source-record) on a `FoldingReview` with a loaded structure index | Inspect the selected overlap, family columns and source records in every region. Follow one record through multiple copies and retain its resolution. |
| How soluble is this form under stated conditions? | `predict_solubility` with a form, measurement definition, conditions and method | Estimate on the declared scale. A soluble fraction and a concentration have distinct meanings. |
| What aggregation tendency is estimated? | `predict_aggregation_propensity` with a form, scale, conditions and method | Scoped estimate. A propensity index cannot establish a measured rate. |

Prioritize the [single-sequence case](scientific_benchmarks.md#single-sequence-profile)
for an independent method review. Use [B1 and B2](biophysical_properties.md)
for the property definition. MolSysMT supplies coordinate assignments and
existing physicochemical descriptors. LandscapeMT owns ensemble populations.

## Variants and proteoforms

| Scientific question | Candidate and inputs | Result and limiting case |
| --- | --- | --- |
| What actually differs (V1)? | `compare_proteoforms` with a reference, alternative forms, processing and chemical context | Differences that affect applicability of protein results. A coordinate gap alone establishes no deletion. |
| What effect was observed (V3)? | `assess_variant_effects` with reference, variants, supplied observations, endpoint and conditions | Matched contrasts, uncertainty and limits on attribution. Withhold the comparator and the contrast becomes unknown. |
| What effect is predicted (V2)? | `predict_variant_effects` with reference, variants, endpoint, conditions and method | Estimates with coverage and reasons to abstain. A reference mismatch must identify the affected occurrence. |

**Available for V1.** [Compare two declared forms](../docs/api.md#compare-two-proteoforms)
and inspect changes supported on both sequence axes. Supply source
assertions for isoforms, processing and modifications on their original
forms. Check each alternative interval and the correspondence separately.

**Available for V3.** [Inspect a series of paired readings](../docs/api.md#review-a-series-of-variants)
with `variant.assess_variant_effects` for one named dimensionless readout.
Preserve replicates, missing comparators and archived forecasts.
[Review measured folding ΔΔG by pair](../docs/api.md#folding-measurements-for-a-proteoform-pair)
with `biophysics.review_proteoform_ddg`. Follow an individual source,
its uncertainty and the limits on assigning it to a substitution.

For a folding ΔΔG, use the V2 or V3 question with an explicit
[state and subtraction convention](folding_and_stability.md#free-energy-of-a-single-substitution).
Keep binding energy, folding kinetics and thermal shifts separate.

Use [existing reports and comparisons](integration_with_molsyssuite.md#existing-routes-to-check-before-implementing)
directly when Sabueso already answers the question. MolSysMT applies
edits. BindingMT and AlloMT retain partner-specific and allosteric
interpretation respectively. Keep [observations and forecasts](variants_and_proteoforms.md#observed-and-predicted-effects)
independent and retain repeated requests. A combined variant is one
occurrence. Additivity requires separate evidence.

## Representations

| Scientific question | Candidate and inputs | Result and limiting case |
| --- | --- | --- |
| Which positions contributed to this representation (R1)? | `get_representation` with a subject, method, layer and pooling | Array, token map and mask. Recover [3/5 versus 5/5 positions](protein_representations.md#worked-position-control) after pooling. |
| Can these representations be compared? | `compare_representations` with two arrays, effective inputs and a specified comparison | Compatible axes, exclusions and limits. Equal dimensions alone cannot establish compatibility. |

Expose a representation only when a caller needs the array independently.
Praxis owns the evaluation protocol. For R2, assess the additional
scientific value on held-out families before making a claim of transfer.

## Protein proposals and design

| Scientific question | Candidate and inputs | Result and independent check |
| --- | --- | --- |
| Does this proposal meet the brief (D1)? | `assess_design` with a supplied candidate, brief and evidence | A finding per requirement. Distinguish a violation from an untested property without invoking generation. |
| Which identities could fit a supplied structural reference (D2)? | `propose_sequences` with a referenced backbone and brief | Proposed protein identities and their relationship to the reference. Review structural support independently. |
| Could an existing protein or region serve a revised purpose (D4)? | `redesign_protein` with an exact parent, scope and brief | Proposals with ancestry. Check scope, intended effect and retained properties separately. |
| What new protein or enzyme could serve this purpose (D2)? | `design_protein` with a brief, including the case without any parent | Candidate identities, unmet requirements and unsuccessful attempts. Test an absolute requirement independently of parent comparisons. |

**Available for D1.** [Review one supplied candidate](../docs/api.md#design)
against a parent interval, an observed direction or an absolute
dimensionless limit. [Lesson 20](../docs/cookbook/20_design_review.md)
checks two existing proposals independently.

For every design task, distinguish the [scientific problem, computational
plan and execution](protein_design.md#anatomy-of-a-brief). [Assessment](protein_design.md#candidate-ledger)
stands alone. Proposals
need a separately reviewed method and bounded resource use. For a
[regional redesign](protein_design.md#regional-redesign), a correct region
does not by itself establish an effect. A proposed ModelMT exchange
concerns structures of supplied identities. BindingMT assesses specified
partners (D3). PeptideMT owns peptide design and functional evaluation.
Use [the complete product case](protein_design.md#collaboration-with-peptidemt)
to test D5 with `assess_design` before adding a product-specific operation.

## Shared checks

Attach units, coverage, provenance, diagnostics and limitations to the
scientific results that need them. Use the [existing studies](evidence/README.md)
to test identity and [verification scope](public_api_design.md#verification-scope).
A general reader, evidence index and change tracker are outside the
proposed scientific interface.
