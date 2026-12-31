# 28. Which proteins can be evaluated with the direct V3 input?

[Course index](README.md) · [CAID3 archive](../../devguide/evidence/caid_disorder.md) · [Provider check](../../devguide/evidence/metapredict_check.md)

Use the [reference and predictions from lesson 13](13_disorder.md)
and the [provider check from lesson 14](14_installed_disorder.md).
The archived submission and the local V3 checkpoint have distinct
identities. Start with the input alphabet and the reference mask.

```python
from devguide.evidence import caid_disorder, disorder_panel

archived = caid_disorder.saved_results()
assert archived["reference"]["targets"] == 319
assert archived["shared"]["targets"] == 318
assert archived["shared"]["two_class_targets"] == 232
assert archived["shared"]["positives"] + archived["shared"]["negatives"] == 99118
assert "U" not in disorder_panel.V3_INPUT
for method, values in archived["methods"].items():
    print(method, values["pooled_auc"], values["mean_target_auc"])
```

The reference includes 319 proteins. DP03745 contains a U. Its archived
V3 sequence disagrees with the reference and AIUPred lacks this entry.
The direct input rule gives the same 318 eligible targets as the shared
archive. A masked residue still occupies a sequence position.

```python
targets = {"a": ("ACD", "1-0"), "b": ("AC", "11"), "c": ("AU", "1-")}
eligible = disorder_panel.eligible_targets(targets)
assert set(eligible) == {"a", "b"}
scores = {"a": (0.6, 0.2, 0.3), "b": (0.1, 0.2)}
result = disorder_panel.rank_summary(eligible, scores)
assert result["labelled_positions"] == 4 and result["two_class_targets"] == 1
assert result["mean_target_auc"] == 1 and result["pooled_auc"] == round(1 / 3, 12)
```

These invented scores illustrate the difference between pooling all
positions and averaging discrimination within proteins. Only one
protein has both classes. The positive-only protein changes the
pooled statistic.

## Reproduce the reference check

Use the two [pinned CAID3 files](../../devguide/evidence/caid_disorder.md#inputs)
in a fresh Python process. The following command checks both digests,
the archived results and the eligible population.

```bash
python -B -c 'from devguide.evidence.disorder_panel import replay; print(replay("disorder_pdb.fasta", "predictions.zip"))'
```

For a prepared environment, run the [fixed CPU control](14_installed_disorder.md)
first. The explicit call below verifies the installed distribution,
checkpoint and output shape. It uses the direct entry point and blocks
network access in the worker.

```bash
python -B -c 'from devguide.evidence.disorder_panel import replay; print(replay("disorder_pdb.fasta", "predictions.zip", installed=True))'
```

The first checkout lacked the provider. The [coordinated replay](../../devguide/evidence/installed_review.md#fixed-disorder-controls)
ran the installed method on 318 eligible inputs. Check 99,118 labelled
positions and 232 proteins with both classes. The installed mean AUROC
per protein rounds to 0.880390, compared with 0.880369 for the archived
V3 submission. The largest score difference over all 160,277 positions
is 0.000576579. Keep the two sources separate.

Give each of the 181 scored groups equal weight and the installed mean
becomes 0.880015. Which proteins were outside the group analysis?
[Lesson 33](33_family_archives.md) accounts for missing annotations.
Training overlap still requires a separate inventory. The
[provider review](../../devguide/evidence/metapredict_check.md#disposition)
retains the qualification decision.
