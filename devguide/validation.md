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
| Did the reader preserve the original meaning? | Versioned fixtures, source checks, ordered maps and round trips with negative controls | No trustworthy comparison |
| Did the implementation execute the declared method? | Independent reference or provider reproduction with the same input, settings and revision | Record the route as unverified |
| Does the result generalize? | Independent data, explicit split, applicable baseline, uncertainty and leakage assessment | No predictive performance claim |
| Is the result useful for a specific study? | A stated decision rule and comparison with and without the evidence | Project suitability remains open |
| Can another group inspect or repeat it? | Portable manifest, documented restrictions and verified environments or named missing prerequisites | State whether inspection, replay or recomputation is possible |

ProteinMT owns its task definitions, implementation checks, domain evidence
and limitations. The provider supplies method details. Praxis can define and
compare study methods. Independent reviewers check the intended claim. A
project owns the final decision. The [suite validation proposal](https://git.uibcdf.org/MolI/MolSysSuite/issues/144)
coordinates common expectations.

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
| Reorder the saved cases or repeat a displayed label | Lookup by occurrence succeeds and neither result disappears. Reusing an occurrence key fails. |
| Swap two equal residues on an input axis | A sequence digest still matches. The ordered map fails. Check the underlying structure or matrix when available. |
| Substitute a different structure with the same sequence | Only claims depending on that evidence require review. |
| Change a measurement definition, orientation or reference | Deny the affected comparison and identify the differing evidence. |
| Remove evidence or report an unscored position | Preserve unknown status. A zero remains measurable. |
| Interrupt a batch or truncate the displayed witnesses | Retain all dispositions and correct denominators. Resume must not double count. |
| Block provider imports and network access | Reading saved evidence still works. New computation reports missing prerequisites. |
| Disable capture or omit an optional attribution provider | Scientific outputs remain equivalent under the documented policy. |

Only the subset described in the [dated study](evidence/README.md) has
been exercised. The table defines future obligations.

## Qualification record

Publish a compact record with the operation and schema revision, provider
and model digests, supported population, intended use, data and split
identity, protocol, baseline, coverage, numerical results and uncertainty,
known failures, resources, reviewer, date and links to reproducible evidence.
List untested claims. Reassess when weights, preprocessing, reference
release, endpoint, eligibility rules, implementation or intended use change.
A corrected comparison should identify which prior conclusions depended
on it.
