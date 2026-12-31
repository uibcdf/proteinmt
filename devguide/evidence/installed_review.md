# Linux installation and CAID3 replay

**31 December 2026 · [ProteinMT #1](https://git.uibcdf.org/MolI/proteinmt/issues/1).**
The tested local commit was `448ab9ce451decc1ac1459e4c4ec1095aa21abb1`.
The source checkout and locally installed wheel passed the checks below.
The validation concerns one Linux environment. Distribution, independent
scientific qualification and the central registry are separate decisions.

## What ran

Use the [operator-authorized turn](https://git.uibcdf.org/MolI/MolI-Infraestructura/issues/1)
and [Ixtlilton procedure](https://git.uibcdf.org/MolI/MolI-Infraestructura/src/branch/main/operations/ixtlilton-local-ci.md)
for these workloads on the shared host. The serial services ran between
12:58 and 13:05 CDMX. Each had four logical CPUs' worth of CPU time,
one native thread per library, 10/12 GiB memory limits, no swap, up
to 128 tasks and no visible GPU. All eight exited with code 0. The
user manager and control groups were checked before release.

| Service | Observation | Elapsed | Peak memory reported by systemd |
| --- | --- | ---: | ---: |
| prep | Installed Recorda under a private prefix | 5.216 s | 260.2M |
| source | 740 passed, two warnings, all 45 lessons included | 238.990 s | 660.9M |
| wheel | 199 passed with installed ProteinMT | 7.490 s | 98.2M |
| reopen | 41 installed integration checks passed | 22.147 s | 532.8M |
| axes | Two installed 187L checks passed, both warnings reproduced | 7.253 s | 237.4M |
| engine | Built and installed the pinned CPU provider privately | 37.824 s | 1.3G |
| control | Both 5IP4 sources reproduced the stored digest | 11.872 s | 426.6M |
| panel | 318 complete canonical inputs, 99,118 labelled positions | 11.412 s | 696.1M |

The test selections overlap. No tests skipped in these runs.
Both `StructuralAttributeOffAxisWarning` messages came from
[the 187L TRR and XTC checks](test_region_series.py).
MolSysMT drops structural attributes available only on an item
outside the trajectory axis. The requested indices (2, 0, 2) still
returned the expected structure IDs (20, 0, 20). The tests use no
backbone evidence. Neither warning was suppressed.

## Environment and artifacts

Linux x86-64, CPython 3.14.10, pip 26.2.2, setuptools 84.2.1,
versioningit 3.3.0, pytest 9.2.0, pytest-receptor 1.2.2 and Ruff 0.16.5.
The [study dependencies](follow_up.md#validation-scope) included
ArgDigest `0.17.1+35.g6401c8d`, DepDigest `0.16.0+2.g00703b0`,
SMonitor `0.27.0+46.g6f402c2` and PyUnitWizard `0.29.8+1.g0185077`.
Use the following sources with their package directories on the
import path. These dependencies were supplied locally.

| Provider | Source revision |
| --- | --- |
| MolSysMT | `250d8f8296865224a1d1b1e53c5eabb2b782bc01` |
| Praxis | `34f6c23ef485d294a06fc2aaba0aa5e8609cad85` |
| ModelMT | `756d0cb08d33a3b550be9ddc610906971b3739b0` |
| Sabueso | `c9b40abf86628f7960737bc3fce085057751261d` |
| PeptideMT including its example and review sheet | `78d23bf627933ef0badee616319d4023610c42e4` |
| Recorda, built from a source archive | `90017534c0d4019111f143f5b25c0301a901bb5a` |

The verified MolSysMT native extension had SHA-256
`b28804316ade486876b974a310fe9b0466c3cddc826225888bd255934a24cfbe`.
It was copied into the pinned MolSysMT source tree in scratch.
The following hashes identify the artifacts used in this run.
They make no promise of byte-identical future builds.

| Wheel | SHA-256 |
| --- | --- |
| `proteinmt-0.1.0+24.g448ab9c-py3-none-any.whl` | `a9b2625baf8fdfc5a2de793a800ccd62dd17335e2534aee6d3af92cf4cdfc031` |
| `recorda-0.3.3-py3-none-any.whl` | `6c795b2b6bfa051de640324d6468283ef54280a426e2055ea6c2ce97923958d3` |
| `metapredict-3.1.1-cp314-cp314-linux_x86_64.whl` | `56ad56ea6eda9ed9b5594e4e8d4ef6925d5d47e5c8c69fa7ab1a4acdfb9b8236` |

All 43 packaged Python files matched their tested source bytes.
The other five files contained the license and distribution metadata.
There are no weights, study inputs or credentials in the wheel.

## Reproduce the installed checks

Use a clean clone of the tested revision for `SRC`, the Recorda
archive for `REC_SRC` and fresh absolute directories under `WORK`.
`PROVIDERS` contains the import paths for the remaining pinned dependencies.
Set both [data directories](combined_studies.md#reproduction).
The commands below summarize the separate bounded service invocations.
Use the same interpreter and fresh private journal and cache locations.

```bash
set -eu
export RECORDA_JOURNAL_DIR="$WORK/journal"
export PYTHONDONTWRITEBYTECODE=1
cd "$WORK"
python -B -m pip wheel --no-index --no-cache-dir --no-deps --no-build-isolation -w dist-rec "$REC_SRC"
python -B -m pip install --no-index --no-cache-dir --no-deps --target recorda dist-rec/*.whl
export PYTHONPATH="$WORK/recorda:$PROVIDERS"
(cd "$SRC" && PYTHONPATH="$SRC:$PYTHONPATH" python -B -P -m pytest --receptor=llm -p no:cacheprovider)
python -B -m pip wheel --no-index --no-cache-dir --no-deps --no-build-isolation -w dist "$SRC"
python -B -m pip install --no-index --no-cache-dir --no-deps --target installed dist/*.whl
export PYTHONPATH="$WORK/installed:$PYTHONPATH"
python -B -P -c 'import proteinmt, recorda, pytest_receptor; print(proteinmt.__file__, recorda.__file__, pytest_receptor.__file__)'
python -B -P -m pytest --receptor=llm -p no:cacheprovider "$SRC/tests"
export PYTHONPATH="$WORK/installed:$SRC:$WORK/recorda:$PROVIDERS"
python -B -P -m pytest --receptor=llm -p no:cacheprovider \
    "$SRC/devguide/evidence/test_folding_recorda.py" "$SRC/devguide/evidence/test_variant_context.py" \
    "$SRC/devguide/evidence/test_combined_studies.py" "$SRC/devguide/evidence/test_reagent_example.py"
python -B -P -m pytest --receptor=llm -p no:cacheprovider \
    "$SRC/devguide/evidence/test_region_series.py::test_187l_trajectory_ids_without_backbone_evidence"
```

ProteinMT and Recorda resolved inside their respective private install
directories for the installed runs. The extra checkout path on the last
two commands supplies the evidence modules and fixtures. The wheel and
source suites together exercise the [seven Recorda boundaries](../architecture.md#comparison-and-design-records).
The product operation had two MolSysMT children in the same journal.
Reopening the parent recovered the same operation and both children.
The [suite handoff](follow_up.md#suite-inventory) still requires the
owner's integration of the graph and inventory.

## Fixed disorder controls

Use the [ten pinned inputs](metapredict_check.md#environment) in a
separate private prefix. This build used GCC 15.2.0. The engine prefix
supplied setuptools 81.0.0 and versioningit 2.3.0. Run the two commands
in [lessons 14](../../docs/cookbook/14_installed_disorder.md#reproduce-the-provider-check)
and [28](../../docs/cookbook/28_disorder_panel.md#reproduce-the-reference-check)
in separate fresh processes from the checkout. Use the original
[CAID3 files](caid_disorder.md#inputs) and the CPU-only settings,
including `TORCH_FORCE_WEIGHTS_ONLY_LOAD=1`.

Both 91-position float32 results for 5IP4 reproduced SHA-256
`0bfbdb530950cf950b97ff7f729db42da7b0ae8e6cd267ad67243555a5b5209f`.
The two workers each blocked an IPv6 capability probe and `fc-list`.
The actual V3 checkpoint matched SHA-256
`3209c42d91a77dc5828618c7835ebc5dd912f56d43d0111d3c3c36138d9739a8`.

The direct alphabet excludes DP03745 from 319 targets. Among the
remaining 160,277 positions, 61,159 were masked, 31,366 were positive
and 67,752 were negative. Use 232 two-class targets for the target
mean and 222 assigned two-class targets in 181 scored groups for the
group mean. There are 29 eligible targets without a group.

| Method | Pooled AUROC | Target mean | Assigned target mean | Group mean |
| --- | ---: | ---: | ---: | ---: |
| Installed V3 3.1.1 CPU | 0.928799 | 0.880390 | 0.881865 | 0.880015 |
| Archived Metapredict-v3 | 0.928803 | 0.880369 | 0.881845 | 0.879959 |
| Archived AIUPred | 0.899038 | 0.812201 | 0.812907 | 0.810624 |

Across all 160,277 eligible positions including masked positions,
the installed and archived V3 scores had mean absolute difference
0.000250703 and maximum 0.000576579. These differences preclude a
claim of numerical identity. Their cause remains unresolved. No
classification threshold was refitted. Checkpoint identity of the
archived submission, [training overlap](combined_studies.md#labelled-scores)
and reuse conditions remain open. The execution check passes for this
environment. Scientific qualification of a new predictor remains open.
