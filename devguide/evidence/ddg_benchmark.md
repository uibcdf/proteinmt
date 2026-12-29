# What can archived folding ΔΔG predictions tell us?

**29 December 2026 · B2 and V2.** This is a retrospective comparison of
published values. The [ProteinMT method review](../implementation_plan.md#method-reviews)
names DDGun and a structural alternative. DDGun3D is a useful paired
control because the two methods share evolutionary information.
Neither a provider run nor an independent review by a second scientist
is implied.

## Questions before opening the results

1. Which field identifies the chain? Can an index in the sequence
   replace a position in the coordinate file? Which column in S461
   should supply the observations?
2. Does a smaller error on S461 necessarily reflect a better method?
   How could you isolate the effects of inclusion and label revision?
3. What happens to the denominator if an inverse calculation succeeds
   and the forward calculation is absent? How many measurements does
   the pair contain?
4. Which assumptions would be needed to transfer the observed difference
   to a new family, an individual construct or a specified solution?

## Comparison protocol

Set before calculating the paired errors, after reading the published
results and inspecting the archive keys, missing fields and label changes.
This is an exploratory reanalysis. It is neither blinded nor preregistered.

- Freeze the two direct prediction columns in the [Pancotti et al. study](https://doi.org/10.1093/bib/bbab555).
  Compare them to the original labels, then to the original labels on
  only the retained rows, then to the revised labels on those same rows.
  Use the [Hernández et al. revision](https://doi.org/10.1093/bioinformatics/btad011)
  for the primary descriptive comparison. No re-fitting or tuning.
- Use the common direct rows for each paired comparison. Also report
  the available rows for each method against its own zero-change
  baseline. Empty predictions have no numerical value. Count constructed
  inverse labels only as sign checks. On available forward and reverse
  predictions report the mean absolute sum and the mean half-sum.
- Use kcal/mol throughout this archive comparison. Negate unfolding
  differences to report folding, alternate minus reference. The signed
  error is predicted minus observed. Report mean absolute error (MAE),
  mean signed error, and MAE for zero change. Repeat on either side of
  an absolute observed difference of 0.5 kcal/mol, including the boundary
  in the smaller bin. The cut describes the data and has no decision use.
- Compare paired absolute errors with DDGun3D minus DDGun as the fixed
  order. Report the mean across rows and the mean giving each PDB entry
  equal weight. For the former, resample entire PDB entries with
  replacement, keeping the two methods together. Use 5,000 replicates,
  seed 20261229 and the central 95% percentile interval. This describes
  sensitivity to entry sampling. Entries can be related.
- For within-entry ranks require at least three paired observations and
  variation in both methods and the observations. Report the median
  of the per-entry Spearman correlations with average ranks for ties.
  Count uninformative entries. An archive entry can span several assays.
- Withhold provider qualification if the exact method revision,
  applicability to the stated conditions or independence of the test
  proteins from development data cannot be established. A difference
  from zero in a resampling interval cannot settle those questions.

## Archive identity

The [2024 reanalysis](https://www.nature.com/articles/s42256-024-00887-7)
describes merging these two tables. We read each CSV separately from
the authors' public archived repository at `2309b37cda268e319c7237a42b563972c40332a7`.
The SHA-256 and byte length of each file match the Git LFS pointers in
[the successor archive](https://github.com/skalyaanamoorthy/PSLMs/tree/700e1599105fb6157215aefc8ac5681b76769caa/data/external_datasets).
The [archive notes](https://github.com/skalyaanamoorthy/thermostability-transfer/blob/2309b37cda268e319c7237a42b563972c40332a7/README.md#L136)
describe a structure adjustment to one entry. Throughout this report
“original” means the S669 CSV in that archive. Identity to an untouched
publisher supplement has not been established.

| Local input | Bytes | SHA-256 |
| --- | ---: | --- |
| [Data_s669_with_predictions.csv](https://github.com/skalyaanamoorthy/thermostability-transfer/blob/2309b37cda268e319c7237a42b563972c40332a7/data/Data_s669_with_predictions.csv) | 318,618 | `def876c7515278aa05ba29b33edaad10417aa91cfdcab68d1bebfb09f2cd2eee` |
| [S461.csv](https://github.com/skalyaanamoorthy/thermostability-transfer/blob/2309b37cda268e319c7237a42b563972c40332a7/data/S461.csv) | 48,101 | `050ccca2631a848ed427d7ba5304d921a29142b50bd06970ebede51d2c44f456` |

S669 combines `PDB_wild` and a chain into `Protein`. Join its `PDB_Mut`
to `MUT_D` by inserting that chain before the deposited residue number
and matching the PDB entry. The sequence index `Mut_seq` has a different
origin. The lookup is one-to-one for all 461 revised records. The
inverse label and reversed letters agree for all 669 originals.
The [DDGun definition](https://folding.biofold.org/ddgun/method.html)
and [S461 convention](https://doi.org/10.1093/bioinformatics/btad011)
use positive unfolding differences for greater stability.

Use `DDG_checked_dir` for both original panels and `ddG_D` only for the
revised panel. Never substitute S461's `DDGunD` for either of the two
saved prediction columns. Across the 461 common keys, 57 printed
values differ, including 12 changes between strictly opposite signs.
These are numerical differences between archives. Their causes cannot
be inferred from a join. The signed S461 column as archived contains
386 negative, 73 positive and 2 zero values before normalization.
This distribution disagrees with the class proportions described in
the S461 paper. Retain the numbers and their explicit convention.

## Results on direct rows

Every error below is in kcal/mol. Each line uses the intersection of
available estimates. The zero column assumes no change. The last
column gives the paired mean absolute error difference and its
entry-resampled interval.

| Label source and rows | Requested | Paired | PDB entries paired | Zero | DDGun | DDGun3D | Difference [95%] |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Original S669 | 669 | 640 | 93 | 1.462 | 1.265 | 1.132 | −0.133 [−0.172, −0.091] |
| Original, retained keys | 461 | 434 | 47 | 1.351 | 0.983 | 0.838 | −0.145 [−0.199, −0.098] |
| Revised S461 | 461 | 434 | 47 | 1.344 | 0.961 | 0.821 | −0.140 [−0.188, −0.097] |

Dropping rows accounts for about 0.282 and 0.294 kcal/mol of the
changes in the two MAEs. Revising observations on fixed rows accounts
for another 0.022 and 0.017. The saved methods did not change.
For the revised paired rows the signed errors average +0.156 and
−0.209 kcal/mol, respectively, on the folding scale.

**Coverage.** On all available original direct rows the sequence
estimate covers 642/669 with MAE 1.266455. The structure-assisted
estimate covers 667/669 with MAE 1.109087. Two rows have only the
inverse structure-assisted estimate. For the revised reference the
corresponding counts are 434/461 and 461/461 with MAEs 0.961233 and
0.806217. Comparing the latter two errors directly changes the sample.

**Check against the paper.** Table 1 of [Pancotti et al.](https://academic.oup.com/bib/article/23/2/bbab555/6502552)
reports direct MAEs of 1.25 and 1.11. Only the second matches the
available-row calculation at printed precision. A second calculation
with a different join and statistics libraries reproduces our numbers.
The first discrepancy remains unresolved. Neither impute missing rows
nor adjust the selected observations to force agreement.

**Uncertainty and rank.** Five PDB entries supply 242 of 434 revised
pairs. Giving each entry equal weight changes the mean paired difference
to −0.144 kcal/mol. Only 25 of 47 entries have enough data for the
paired rank calculation. The median correlations are 0.494 and 0.502.
As a follow-up check, six paired entries contain multiple original
DOI, temperature or pH combinations. Two rows lack at least one field.
Those original fields describe provenance. The conditions for corrected
measurements remain unverified. Treat the ranks as descriptive within
entries. The archive cannot establish within-assay performance.

**Magnitude.** On the 128 shared revised rows with absolute measured
change at most 0.5 kcal/mol, MAEs are 0.253 for zero change, 0.802 for
DDGun and 0.481 for DDGun3D. On the other 306 they are 1.801, 1.028
and 0.964. The grouping uses the observed answer, so it cannot select
a method for a new case.

**Reversal.** On the 434 and 461 available pairs, mean absolute sums
are 0.150 and 0.204 kcal/mol. The mean half-sums are +0.069 and +0.064.
The latter use the sign-reversed folding convention relative to the
paper. Neither statistic measures direct error against an experiment.
A predictor returning zero everywhere would have perfect cancellation.

## Qualification decision

**Retain the archive comparison. Leave both providers unqualified.**
The paired error difference describes the named tables, including
cases where the methods disagree with the experimental direction.
The evidence does not identify the performance of current executables,
establish a causal benefit of structure or quantify the error on a new
protein. The two methods share information. S461 is a revision of S669,
so the three lines of the table do not establish replication.

The [development paper](https://doi.org/10.1186/s12859-019-2923-1)
describes DDGun as untrained. Its [evaluation sets](https://folding.biofold.org/ddgun/method.html)
include S2648 and VariBench. Pancotti et al. report screening S669 at
less than 25% sequence identity to these two sets. That screen is
useful but incomplete evidence of independence. The archives do not
establish exclusion of all development proteins, related structures,
reverse pairs and evolutionary inputs. There was no independent
family split in this replay. The S461 study reports 44 families.
The CSV gives PDB entries without a verified family assignment.
The interval therefore has no family-level coverage guarantee.

For a new assessment require exact program and database revisions,
a documented development inventory and an independently reserved
family panel. Match complete forms, assay, state definitions,
temperature, solution, uncertainty and sign. Preserve coverage
failures and resolve the original DDGun discrepancy with row-level
inclusion evidence. Reassess if the inputs, protocol, endpoint or
intended population change. No predictor was installed, run or selected.
Independent scientific review remains open.

## Reproduction

The [reader](ddg_benchmark.py) and [aggregate record](ddg_benchmark.json)
belong to the checkout. They do not ship individual predictions or
measurement rows. [Lesson 18](../../docs/cookbook/18_ddg_benchmark.md)
uses the saved aggregate record. For recalculation, use the two local
files above without changing the line endings or byte order mark.
The [standard library rank calculation](https://docs.python.org/3.12/library/statistics.html#statistics.correlation)
requires Python 3.12 or later. No network or provider is used by the
reader. The first command prints a summary. The second verifies both
inputs, recalculates the results and requires exact equality with the
saved record after rounding to six decimal places.

```bash
python -m devguide.evidence.ddg_benchmark
python -m devguide.evidence.ddg_benchmark --inputs Data_s669_with_predictions.csv S461.csv
python -m pytest --receptor=llm tests/test_folding_forms.py devguide/evidence/test_ddg_benchmark.py
```

The replay matched in isolated processes on Linux with Python 3.12.12
and 3.14.10. As a separate arithmetic check, pandas 3.1.1 split the
S461 key into the two S669 fields and required a one-to-one merge.
NumPy percentile calculations on resampled group totals and SciPy
1.18.1 Spearman correlations confirmed the estimates on all three
panels at the saved precision. The second calculation used the same
input files and observations. It provides no independent biological
replication. The package and the standard replay require none of these
three libraries for this comparison.
