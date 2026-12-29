# Scientific validation and claim limits

**Proposed review framework.** A test can prove faithful transport of a
score while saying nothing about its predictive validity. Report the
strongest claim the evidence actually supports. Evaluate a specific
operation, endpoint, provider revision and domain.

Use the [benchmark specifications](scientific_benchmarks.md) to turn
these questions into controls for individual scientific areas.

## Five distinct questions

| Question | Minimum evidence | Consequence of missing evidence |
| --- | --- | --- |
| Did the calculation preserve the subject, axes and meaning? | Versioned fixtures, source checks, ordered maps and round trips with negative controls | No trustworthy comparison |
| Did the implementation execute the declared method? | Independent reference or provider reproduction with the same input, settings and revision | Record the route as unverified |
| Does the result generalize? | Independent data, explicit split, applicable baseline, uncertainty and leakage assessment | No predictive performance claim |
| Is the result useful for a specific study? | A stated decision rule and comparison with and without the evidence | Project suitability remains open |
| Can another group inspect or repeat it? | Portable manifest, documented restrictions and verified environments or named missing prerequisites | State whether inspection, replay or recomputation is possible |

ProteinMT owns its task definitions, implementation checks, domain evidence
and limitations. The provider supplies method details. Praxis can define and
compare study methods. Independent reviewers check the intended claim. A
project owns the final decision. The [suite validation proposal](https://git.uibcdf.org/MolI/MolSysSuite/issues/144)
coordinates common expectations.

## Does the operation help a scientist?

**Proposed usability check.** Give the same question and authorized input
records to an independent researcher. Compare what they can establish
with the existing public tools and with the proposed ProteinMT result.
Start with a worked table during design. Repeat with a saved result in a
clean process when an implementation exists.

| Question | Evidence of useful work | Error to detect |
| --- | --- | --- |
| Where does the [selected region](protein_characterization.md#expected-answer-for-review) end? | The reviewer recovers the full extent and the requested overlap, and identifies an unknown boundary. | Treating the end of a selection as a terminus or joining two regions across missing evidence. |
| Which [molecular copy](reference_use_cases.md#one-family-two-molecular-copies) supports this placement? | The reviewer locates the source column and group on each copy and explains a missing assignment. | Counting copies as additional family members or treating reconstruction as observation. |
| What can be inferred for a [single sequence](reference_use_cases.md#a-protein-without-a-database-entry)? | The reviewer recovers measured or predicted coverage with no external lookup. | Calling a missing coordinate evidence of disorder or filling an absent score with zero. |
| Which [design question](protein_design.md#reviewing-a-change) changed? | The reviewer separates a new requirement, an alternative plan and an actual rerun. | Reporting an unexecuted plan as a failed candidate or revising the scientific question for a budget change. |
| What changed in the [enzyme review](scientific_vision.md#first-design-review)? | The reviewer separates a prediction from a later observation, identifies a disagreement and recovers the original brief. | Rewriting the prior forecast or inferring preservation from the absence of a measurement. |
| What do we know about the [whole reagent](protein_design.md#collaboration-with-peptidemt)? | The reviewer finds both placements, one isolated peptide assessment and the independent observation that supports the product claim. | Counting the peptide twice or transferring its score to the whole protein. |
| Which claims apply to the [assayed protein](reference_use_cases.md#which-claims-apply-to-the-assayed-protein)? | The reviewer identifies a supported comparison, a scope mismatch and the missing fact in an unresolved case. | Accepting a shared accession as proof of identical constructs, or rejecting every comparison. |
| Why did the [apparent consensus change](reference_use_cases.md#can-a-repeated-observation-change-the-apparent-consensus)? | The reviewer recovers the contributing rows, counts and sampling rule from the result. | Treating a repeated observation as independent support or silently merging identical sequences. |

Before showing the proposed result, write down the supported conclusion,
the claim that must be withheld and the extra fact that would resolve it.
Keep the answer key separate from the review material. If the same person
tries both approaches, use comparable cases in opposite orders across
reviewers to reduce the advantage of having seen the answer.

Record correct and incorrect conclusions, unresolved questions, manual
matches between records, time spent and any scripts the reviewer needed.
Ask a colleague to reproduce one finding from the saved references alone.
Report disagreements and the exact inputs. If the existing tools already
answer the question with the same checks and effort, prefer an example
using them. A reduction in effort cannot compensate for a lost distinction.
Advance a proposal when it resolves a documented error or recurring manual
step while preserving correct answers and justified refusals. Revise it
if it creates a new false conclusion. Record an inconclusive review when
the cases cannot distinguish the alternatives. Assess [design outcomes](scientific_benchmarks.md#evidence-of-design-utility)
and predictive performance separately.

## Minimum benchmark design

1. Define the population, exclusion reasons, endpoint, units, prediction
   time, expected direction and permitted conclusions before scoring.
   Document the source release and what labels mean. Unknown labels need
   their own handling.
2. Split by the unit that will be novel in use. Keep exact duplicates,
   variants of one reference, close homologues, shared folds or common
   experimental series together where appropriate. Record the rule and
   overlap statistics. Use temporal separation for prospective claims.
3. Disclose known training data and potential leakage from templates,
   databases, alignments and labels. Unknown training overlap remains a
   limitation. Keep development, calibration and final evaluation separate.
4. Compare a simple transparent baseline and the strongest relevant
   available alternative on the same eligible inputs. Include a route
   without structural evidence when claiming structural benefit.
5. Record requested, eligible, processed and evaluated counts, missingness,
   failures, resource cost and exclusions. Report conditional performance
   beside coverage. Compare on the common subset and describe what each
   method omitted.
6. Report variation across independent units. Use uncertainty intervals
   that respect families, subjects and paired predictions. One hundred
   variants of one protein do not establish transfer to a hundred proteins.
7. Preserve all outcomes and reviewer decisions. Specify the failure
   condition and threshold with its justification in the study protocol.
   Version a changed protocol and retain the prior conclusion.

## Evidence by task

| Task | Validation target | Metric candidates and essential controls |
| --- | --- | --- |
| Structural regions | Independently reviewed boundaries and continuity on a particular copy | Compare the supported extent and requested overlap. Keep unknown ends and distinct chains separate. |
| Molecular projection | Independently established correspondence by copy | Exact agreement on supported pairs, explicit exclusions and unchanged source axes. Test an ambiguous placement and a reconstructed position. |
| Descriptive conservation | Independently counted columns and eligible observations | Exact counts, fractions, coverage and ties, including repeated samples. Compare projections with unchanged family statistics. |
| Function annotation | Terms under a frozen vocabulary and evidence policy | Per-term and per-protein precision and recall, precision–recall area, hierarchy-aware errors and calibration if probabilities are claimed. Test rare terms, unknown positives and ontology revisions. |
| Local labels | Experimentally or independently assigned positions | Coverage by position, per-class confusion and per-protein summaries. Include missing segments and repeated chains. Avoid position-wise leakage across splits. |
| Scalar property | Defined measurement in matching conditions | Absolute error, signed bias and uncertainty coverage in the stated units. Include a simple reference predictor and separate out-of-domain inputs. |
| Variant effects | Specified reference, assay and endpoint | Within-assay rank agreement, signed error for compatible quantitative units, and sensitivity to reference choice. Report protein-level variation. Never aggregate raw incompatible assay values. |
| Representation | Downstream utility on a named task | Locked evaluation protocol, simple sequence baseline, held-out families, compute cost and truncation. Dimension alone has no biological meaning. |
| Design | Faithfulness of proposals and independent assessments | Constraint compliance per attempt, distinct identities, coverage, parent controls, diversity and independent evidence. Retain unsuccessful attempts and distinguish experimental outcomes from model proxies. |

The selection of a metric depends on the claim. A ranking can be useful
without providing calibrated probabilities. An association score cannot
validate a functional label. Reusing a generator as its own evaluator is
a self-consistency check. Record shared training data and dependencies
that prevent independence.

## Negative controls for the first interfaces

| Perturbation | Required observation |
| --- | --- |
| Select a second molecular copy or reverse the selection order | Recover both sets of original indices. Family counts and coverage stay unchanged. |
| Remove the structure or close the viewer | The alignment result remains available with no fabricated molecular assignments. |
| Reorder the saved cases or repeat a displayed label | Lookup by occurrence succeeds and neither result disappears. Reusing an occurrence key fails. |
| Swap two equal residues on an input axis | A sequence digest still matches. The ordered map fails. Check the underlying structure or matrix when available. |
| Substitute a different structure with the same sequence | Only claims depending on that evidence require review. |
| Change a measurement definition, orientation or reference | Deny the affected comparison and identify the differing evidence. |
| Remove evidence or report an unscored position | Preserve unknown status. A zero remains measurable. |
| Interrupt a batch or truncate the displayed witnesses | Retain all dispositions and correct denominators. Resume must not double count. |
| Block provider imports and network access | The local profile and supplied evidence remain usable. A method needing an unavailable provider reports the missing prerequisite. |
| Disable capture or omit an optional attribution provider | Scientific outputs remain equivalent under the documented policy. |

The [1TCD baseline](protein_characterization.md#run-the-molecular-control),
[dated study](evidence/README.md), [family controls](evidence/family_profile.md)
and [form examples](evidence/form_review.md) exercise subsets of these
checks. The full molecular case and independent reviews remain open.

## Qualification record

Publish a compact record with the operation and schema revision, provider
and model digests, supported population, intended use, data and split
identity, protocol, baseline, coverage, numerical results and uncertainty,
known failures, resources, reviewer, date and links to reproducible evidence.
List untested claims. Reassess when weights, preprocessing, reference
release, endpoint, eligibility rules, implementation or intended use change.
A corrected comparison should identify which prior conclusions depended
on it.
