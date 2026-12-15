# Can a consumer distinguish evidence for the same protein?

**Observed on 15 December 2026 · Linux · Python 3.14.10.** This is a
software and interpretation study. It uses public examples and assay
metadata. No model ran, no weights were requested and no sequence was
submitted to a service. The study has no accuracy or clinical claim.

## What happened

The [DeepFRI examples](https://github.com/flatironinstitute/DeepFRI/blob/3bd6c7eae67894ccedbe1117e33b3abe544bca71/README.md)
report two scores for the term GO:0005509 on the same protein. Keying the
results by the displayed identifier and term would retain only one.

| Study occurrence | Displayed ID | Evidence | Printed value |
| --- | --- | --- | --- |
| example-1 | query_prot | Sequence with structural contacts | 0.99824 |
| example-2 | query_prot | Sequence only | 0.99769 |

The occurrence IDs are local. The original paper or software example does
not establish the exact weights or the positions actually seen by that
run. These fields remain unknown. The structural route links the reviewed
PDB, input archive and position map. The PDB is corroborating evidence.
Only the archive is named by the published contact command. These scores
alone do not say which result is better.

**Molecular control.** MolSysMT recovered 829 atoms and 109 group positions
from 1S3P A. The FASTA, coordinate-derived sequence and archive agreed.
The maximum absolute Cα distance discrepancy against the archive was below
3.35 × 10⁻⁶ Å. Exchanging positions 0 and 6 on both axes kept the sequence
and dimensions but changed 428 matrix entries beyond 10⁻⁵ Å, counting both
directions. These tolerances apply to this fixture only. The map check in
this repository detects the exchanged indices. It complements the independent
matrix check in MolSysMT.

**Measurement control.** The [ProteinGym catalogue](https://github.com/OATML-Markslab/ProteinGym/blob/144fe22b07dfaeec2b366f2346203a9838a55b4c/reference_files/DMS_substitutions.csv)
had 217 assay IDs, 186 UniProt identifiers and 187 distinct target sequences.
Of 24 sequences with multiple assays, 14 spanned multiple coarse endpoint
classes. Two entries for the same sequence illustrate why reading a name
alone is unsafe.

| Catalogue ID | Source field `coarse_selection_type` |
| --- | --- |
| `CP2C9_HUMAN_Amorosi_2021_abundance` | Expression |
| `CP2C9_HUMAN_Amorosi_2021_activity` | Binding |

These are source classifications, not independently verified assay
interpretations. No measured values are included. A missing value remains
distinct from the synthetic zero in the test.

## What the consumer did

[Praxis at 34f6c23](https://git.uibcdf.org/MolI/praxis/src/commit/34f6c23ef485d294a06fc2aaba0aa5e8609cad85/src/praxis/__init__.py)
supplied the public `BenchmarkCase`, `Document` and `render` contracts.
The study wrote the four cases in reverse order, started another Python
process, restored them by occurrence, formed a report, reopened its
serialized form and checked the source data, limitations and rendered
scores. The child checked that the named model runtimes were absent from
its imported modules. The study supplies the comparison rule. Praxis
supplies the transport and rendering. This exercise is independent of a
ProteinMT package and of adoption by a production workflow.

| Control in [test_replay.py](test_replay.py) | Observation |
| --- | --- |
| Independent reader | Both scores, references and the incompatible endpoints survived the process boundary. |
| Same label and term | Distinct occurrences survived. A duplicated occurrence ID failed. |
| Structural axis | The original ordered map matched and the exchanged map failed. |
| Comparison limits | Different endpoint, different assay, unknown endpoint, missing value and numeric zero gave distinguishable outcomes. |
| Limits follow evidence | Supplying synthetic coverage removed only the coverage warning. |

The [original five controls](https://git.uibcdf.org/MolI/proteinmt/src/commit/f7e6748a7575c3b16148972ea1afc32319c06159/devguide/evidence/test_replay.py)
passed. A subsequent review found that this initial exchange accepted a
payload moved under another occurrence. Altering the sequence, structure
or ordered map digest changed the stored inputs without changing the
rendered report. The original stand-alone map check did not protect the
reader itself.

## Follow-up controls · 15 December 2026

The current study checks the four transmitted cases against the separately
pinned [observation fixture](observations.json) **before rendering**.
Each external ID must match its internal occurrence or assay. The reader
checks exact membership, scenario, field names, types and values. It
preserves the five source digests and fixture digest alongside the cases
in the returned document. Arbitrary input order still works.

The expanded suite has **15 passing cases**. Ten new cases cover six
altered prediction fields, two exchanged payloads, an incomplete exchange
and ambiguous JSON, and a fresh-process failure that produces no report.
The [child-process guard](offline_guard.py) actively rejects imports of
Torch, TensorFlow, DeepFRI and DeepFRIer, and blocks Python socket creation,
address resolution and network operations through an audit hook.
It checks the guards before importing Praxis. These are Python-level
controls, with no claim of isolation for arbitrary native code.

This is a closed example. Verification depends on a trusted, independently
pinned fixture. The reader does not recompute the five file digests from
original bytes on every invocation. Use the separate input check below
for that question. A production manifest reader, general dependency
analysis and scientific prediction remain proposed work.

## Repeat the offline reader

Use Python with the Praxis development dependencies, pytest and
pytest-receptor available. From the ProteinMT checkout with a sibling
Praxis clone containing the commit, run the following Python.

```python
import io
import os
from pathlib import Path
import subprocess
import sys
import tarfile
import tempfile

commit = "34f6c23ef485d294a06fc2aaba0aa5e8609cad85"
archive = subprocess.check_output(
    ["git", "-C", "../praxis", "archive", commit, "src/praxis"]
)
with tempfile.TemporaryDirectory() as work:
    with tarfile.open(fileobj=io.BytesIO(archive)) as source:
        source.extractall(work, filter="data")
    env = dict(
        os.environ, PYTHONPATH=str(Path(work) / "src"), PYTHONDONTWRITEBYTECODE="1"
    )
    check = (
        "import os, pathlib, praxis; "
        "assert pathlib.Path(praxis.__file__).resolve().is_relative_to("
        "pathlib.Path(os.environ['PYTHONPATH']).resolve())"
    )
    subprocess.run([sys.executable, "-c", check], env=env, check=True)
    subprocess.run(
        [
            sys.executable,
            "-m",
            "pytest",
            "--receptor=llm",
            "-p",
            "no:cacheprovider",
            "--basetemp=" + str(Path(work) / "cases"),
            "devguide/evidence/test_replay.py",
        ],
        env=env,
        check=True,
    )
```

The bundled [observations](observations.json) suffice for this control.
Their SHA-256 is
`d6714db12f64df62dd6cb4b7b8558f4ce7ca37d83b5d900143e97a9c204161ac`.
The fixture contains no original sequences or matrices. It cannot by
itself establish that the source data were read correctly.

## Independently verify the inputs

Use the five source files and the offline data checks in the
[fixed MolSysMT survey](https://git.uibcdf.org/MolI/molsysmt/src/commit/24c21895b39a86292441ef82caf1cbd0524093d4/devguide/scientific_models/protein.md#one-sequence-under-several-measurements).
That recipe supplies their paths and full SHA-256 values, checks all
sequence and matrix relationships, parses Options 1 and 2 and counts
the catalogue. The same recipe was executed for this review. Use local
copies of the pinned files. No predictor installation is required.

To compare the resulting variables directly, append this check to that
recipe and set `OBSERVATIONS` to the absolute path of the fixture.

```python
fixture = json.loads(Path(os.environ["OBSERVATIONS"]).read_text())
assert fixture["source_files"] == digests


def sequence_hash(value):
    return hashlib.sha256(value.encode("ascii")).hexdigest()


def map_hash(indices):
    pairs = [[i, int(g)] for i, g in enumerate(indices)]
    return sequence_hash(json.dumps(pairs, separators=(",", ":")))


for row, (label, term, route, score) in zip(
    fixture["predictions"], records, strict=True
):
    assert (row["subject"], row["term"], row["route"], row["reported_score"]) == (
        label,
        term,
        route,
        score,
    )
    assert row["sequence_sha256"] == sequence_hash(sequence)
    assert row["input_length"] == len(sequence)
    if route == "contacts":
        assert row["ordered_map_sha256"] == map_hash(groups)
assert fixture["swapped_map_sha256"] == map_hash(order)
assays = {row["DMS_id"]: row for row in rows}
for row in fixture["assays"]:
    original = assays[row["assay"]]
    assert row["sequence_sha256"] == sequence_hash(original["target_seq"])
    assert row["endpoint"] == original["coarse_selection_type"]
```

The original observations are preserved as read. A future revision should
link the changed evidence and rerun the negative controls.
