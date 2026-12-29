# Comparing archived disorder predictions on identical proteins

**28 December 2026 · A2 and B1 · ProteinMT · retrospective comparison.**
[Lesson 13](../../docs/cookbook/13_disorder.md) uses the public
[profile review](../../docs/api.md#single-sequence-profiles). The
[study reader](caid_disorder.py) and [aggregates](caid_disorder.json)
are checkout examples. The [review policy](../engine_integration_policy.md)
applies separately to execution.

**Decision.** Retain metapredict as the first candidate for a local
feasibility check. Among these two submissions it ranks positions
better on average, with a clear trade-off in the deposited binary
calls. Leave `predict_disorder` proposed. This comparison establishes
neither the identity of a current model with the submitted one nor
performance on an unseen family. No live predictor ran.

## Question and reference

Can a researcher with an exact sequence use a saved score to rank its
residues by evidence for intrinsic disorder? Compare two submissions to
the same [CAID3](https://caid.idpcentral.org/challenge/results)
Disorder-PDB task. Use a constant score as the simplest ranking baseline.
Specify the task before interpreting coverage. A score for binding,
a secondary structure assignment and coordinate availability on a
MolSysMT copy answer different questions.

In the [CAID3 definition](https://doi.org/10.1002/prot.70045),
`1` denotes DisProt disorder evidence. The negative class `0` is restricted
to residues observed in PDB structures outside the positives. Exclude
`-` from both classes. A negative is specific to this reference and
does not establish persistent order across environments. The 319 distinct
sequences span 13 to 3,088 residues. The study used the full reference
without fitting a cutoff, selecting a split or changing a label.

## Inputs

These are the public files linked from the third round. The first two rows
pin the local inputs. The next two identify uncompressed members under
`predictions/merged/`. The comparator is `AIUPred.caid` with deposited
binary states. `AIUPred-2-disorder.caid` is a different submission.

| Source | Bytes | SHA-256 |
| --- | ---: | --- |
| [disorder_pdb.fasta](https://caid.idpcentral.org/assets/sections/challenge/static/references/3/disorder_pdb.fasta) | 324,353 | `b65848395557c751a818dc38049c89d95534c05fbe6f14651e9f5bfd2bb60469` |
| [predictions.zip](https://caid.idpcentral.org/assets/sections/challenge/static/predictions/3/predictions.zip) | 76,480,806 | `188868f53646d8395ef46d8d5e022c400e4234b21d38cfcf3ee91d719f19d84a` |
| `Metapredict-v3.caid` | 2,234,757 | `02eedfacc6de7062a20cc1db4afc6b25bead86c5777f46a1737fe09e68d3e56a` |
| `AIUPred.caid` | 2,232,826 | `4688a5e16602198a94860017ec3853f823d318a6c3b682f94ece3649272b2de6` |

Acquire the two files separately under the source terms. This checkout
contains aggregate results and synthetic controls. It distributes no
CAID sequences, prediction files, provider code or model weights.

## Coverage before performance

Match unique identifiers, then compare the entire sequence reported
in each prediction file with the reference using `review_position_profile`.
The reported letters are the only available proxy for effective input.
An exact match cannot rule out unreported internal preprocessing.
CAID positions start at one. The first row maps
to ProteinMT position zero. These specific files require one contiguous
row per letter with a finite score in [0, 1] and a binary state. Reject
truncated, duplicated or unexpected records. Keep a missing target in the
coverage denominator. Withhold a whole profile on any letter disagreement,
including one under a reference mask. Compare both methods on the
intersection of compatible targets, using only their labelled positions.

| Population | Targets | Positions | Masked | Positive | Negative |
| --- | ---: | ---: | ---: | ---: | ---: |
| Reference | 319 | 160,422 | 61,183 | 31,401 | 67,838 |
| Usable for both | 318 | 160,277 | 61,159 | 31,366 | 67,752 |

Metapredict-v3 reports 319 targets. On `DP03745` the reference has U
at one-based position 48 and the deposited file has C. AIUPred reports
318 targets and omits that same identifier. We lose 35 positives,
86 negatives and 24 masked residues once. Both methods cover **99,118
of 99,239 labelled positions** (99.88%). Restricting either denominator
to submitted rows would hide the failure.

The [upstream FAQ](https://metapredict.readthedocs.io/en/latest/faq.html)
describes different behavior for nonstandard letters in direct sequence
and FASTA calls. A FASTA reader can convert U to C while the sequence
call rejects U. This is a plausible explanation for the difference.
The archive alone cannot establish which layer changed the letter or
why AIUPred omitted the record.

## Ranking and binary calls

For ROC AUC, compare each positive with each negative and give half
credit for a tied deposited score. Pooling includes pairs from different
proteins. Within a protein, require both classes, then weight each
qualifying target equally. The remaining 86 have only positive labels
and still contribute to pooled AUC and the binary counts. The constant
score gives 0.5 wherever AUC is defined. Use binary states exactly as
submitted, independently of the score ranking.

| Submission | Pooled AUC | Mean AUC on 232 targets | True positives | False positives | True negatives | False negatives |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Metapredict-v3 | 0.928803 | 0.880369 | 24,326 | 3,062 | 64,690 | 7,040 |
| AIUPred | 0.899038 | 0.812201 | 25,885 | 12,650 | 55,102 | 5,481 |

Metapredict-v3 has higher AUC within 152 proteins, AIUPred within 66
and the two tie on 14. The paired mean difference in that order is
+0.068168. The descriptive standard error is 0.012898, computed from
the sample standard deviation of the 232 paired differences divided by
the square root of 232. Related sequences can violate independence.
This estimate gives no family-level uncertainty or significance test.

At the deposited decisions, sensitivity is 77.6% versus 82.5% and
specificity is 95.5% versus 81.3%. Higher AUC alone cannot determine
which errors matter more. This local comparison uses its own exact
sequence and paired coverage rules. It makes no claim to reproduce
the official leaderboard or to calibrate scores as probabilities.

## Reproduction and limits

Run the [two commands in lesson 13](../../docs/cookbook/13_disorder.md#reproduce-the-study).
The default prints the aggregate. The `--inputs` route verifies both
SHA-256 digests and compares the newly computed result with the saved
one. The reader uses the deposited precision, Python floats and integer
pair counts. Final statistics are rounded to 12 decimal places for
comparison. There is no random sampling, network access or automatic
recovery from an input change.

The original control ran on Linux x86-64, Python 3.14.10, with ArgDigest
`0.17.1+10.g39e10ff` and DepDigest `0.15.2+7.g60179c1`. A single process
read the two local files in 1.83 seconds including checks and comparison
after imports. Peak process RSS was 101,224 KiB. The reader opened
only the selected members in memory and wrote no extracted files.
A [guard](offline_guard.py) blocked Python socket use and model imports.
These are observations for archival replay. Inference time, memory and
device support remain unknown.

For an independent numerical control, a separate reader reconstructed
sequences by joining the second column, intersected identifiers with
literal full-sequence matches and removed masked labels. Scikit-learn
1.9.1 `roc_auc_score` on concatenated rows and on each two-class target
agreed within 10⁻¹². Its `confusion_matrix` matched all eight counts
exactly. The check used the same source data and adds no independent
biological sample. It introduces no dependency for the reader.

The [regression tests](test_caid_disorder.py) include a tiny archive,
altered hashes, changed letters under a mask, ties, missing records and
single-class cases. They can run without either downloaded file.

```bash
python -m pytest --receptor=llm devguide/evidence/test_caid_disorder.py
```

## Local provider decision

**Follow-up · 28 December 2026.** After the archival comparison,
the [installed CPU check](metapredict_check.md) established the local
V3 asset identity and exact repetition on one construct. It leaves
the original CAID3 checkpoint identity unresolved. The observations
below describe the earlier environment.

**metapredict · feasibility pending.** The [upstream distribution](https://pypi.org/project/metapredict/3.1.1/)
and import are named `metapredict`. On the review date,
[release metadata](https://pypi.org/pypi/metapredict/3.1.1/json) listed
Python ≥3.9 and a macOS arm64 wheel for CPython 3.11. The listed source
distribution `metapredict-3.1.1.tar.gz` has 18,457,470 bytes and
SHA-256 `537198f53ab5ed3a3c2fb43a038f5bf217bfa3d0d2c348fbef53f803887f350f`.
These are publisher metadata. There was no matching Linux wheel on
that release page. The active Python lacked metapredict, Torch,
protfasta and getSequence. No installation, source build, checkpoint
retrieval, environment change or sequence submission took place.

The package declares MIT. We have not established the terms for each
model asset, reuse of outputs, or redistribution of the reference and
submissions. AIUPred serves only as an archived comparator. Neither
submission establishes the underlying code revision, checkpoint digest,
preprocessing settings or training overlap necessary for local
qualification. Version V3 in the challenge names a network submission.
The package version 3.1.1 cannot establish that identity.

**Before an adapter.** The ProteinMT maintainers should verify provider
and data permissions, identify a compatible build and the actual model
assets, and document how missing assets, caches and telemetry behave
offline. Check identical effective input for a sequence and a selected
MolSysMT copy, including U and a coordinate gap. Record precision, device,
resources and repeatability separately from this replay. Require a
separate family-aware evaluation with documented training overlap before
generalizing. Reopen on changes to preprocessing, checkpoint, reference,
coverage rule or intended use. See the [phase 5 plan](../implementation_plan.md#phase-5--prediction-and-representation).
