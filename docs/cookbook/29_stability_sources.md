# 29. Can the published DDGun error be reproduced?

[Course index](README.md) · [Archive controls](../../devguide/evidence/ddg_benchmark.md)

The [S669 paper](https://doi.org/10.1093/bib/bbab555) gives a direct
mean absolute error of 1.25 kcal/mol for DDGun and 1.11 for DDGun3D.
Check the original [Zenodo deposit](https://zenodo.org/records/7568094)
against the copy used in [lesson 18](18_ddg_benchmark.md).

```python
from devguide.evidence import ddg_benchmark

results = ddg_benchmark.saved_results()
original = results["original"]["available"]
assert original["DDGun"]["count"] == 642
assert original["DDGun3D"]["count"] == 667
assert round(original["DDGun"]["mae"], 2) == 1.27
assert round(original["DDGun3D"]["mae"], 2) == 1.11
```

The two methods cover different rows. For a paired comparison, use
the same records for both methods and the zero-change baseline.

```python
for panel in ("original", "revised"):
    paired = results[panel]["common"]
    seq, structure = paired["DDGun"], paired["DDGun3D"]
    assert seq["count"] == structure["count"]
    assert seq["zero_mae"] == structure["zero_mae"]
    print(panel, seq["count"], seq["mae"], structure["mae"], seq["zero_mae"])
assert results["original"]["common"]["DDGun"]["count"] == 640
assert results["revised"]["common"]["DDGun"]["count"] == 434
```

On the revised paired sample the absolute errors are 0.961 and 0.821
kcal/mol. The zero-change error is 1.344 kcal/mol. S461 revises the
original population and measurements.

## Check the original deposit

With only the [pinned CSV](../../devguide/evidence/ddg_benchmark.md#archive-identity),
check how the direct metrics change under four coverage definitions.
Read the count, Pearson correlation, RMSE and MAE in that order.

```bash
python -B -c 'from devguide.evidence.s669_sources import source_sensitivity; print(source_sensitivity("Data_s669_with_predictions.csv"))'
```

The 615 complete rows give an MAE that rounds to 1.25. The other
two metrics still differ. Compare the [four checks](../../devguide/evidence/combined_studies.md#s669-metrics)
and [review individual exclusions](41_paired_errors.md).

Place `S669.zip` and the [pinned CSV](../../devguide/evidence/ddg_benchmark.md#archive-identity)
in the working directory. Read the original direct columns and
compare them by chain and deposited position.

```bash
python -B -c 'from devguide.evidence.s669_sources import replay; print(replay("S669.zip", "Data_s669_with_predictions.csv"))'
```

Both archives contain the same 669 keys, predictions and omissions.
The maximum difference in the experimental values is 4 × 10⁻¹⁶
kcal/mol. The original direct errors sum to 813.064 over 642 values
and 739.761 over 667 values. The first discrepancy remains open.
The published S461 supplement supplies PDB entries and observations.
A verified family split and a development inventory are still needed
before claiming performance on an independent family.
