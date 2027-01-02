# Can a consumer distinguish evidence for the same protein?

**Package follow-up · 28 December 2026.** Find the scientific operations
in the [public Python package](../../docs/api.md), with runnable examples
in the [course register](../../docs/cookbook/README.md#benchmark-register).
This directory retains the source controls, local data, experiments
with other tools and regression checks. The dated observations below
describe the original checkout studies.

The [combined studies](combined_studies.md) use the published Pin WW
forms, model and crystal copies of TIM, two tdTomato experiments and
archived method comparisons. Follow the [reader exercise](../../docs/cookbook/45_reader_packet.md)
to prepare a separate first pass.

The [Linux installation study](installed_review.md) records the
complete suite, local wheel, Recorda and fixed controls with the
installed disorder provider.

The [development checkpoint](../checkpoint.md#shared-inputs-on-ixtlilton)
lists the optional external inputs, their checksums and the directory
variables for the next run.

The functional context study checks shared evidence, claim intervals,
domain overlap and profile coverage in lessons 65–67. [Study](functional_context.md)

The integrated protein review links molecular groups to one reference
position, overlapping domain annotations and measurements in lessons
61–64. [Study and controls](protein_context.md)

The [biophysical review](biophysical_review.md) covers lessons 56–60
and the replay of lesson 27. It checks when area comparisons and
assay contrasts have comparable inputs, counts and units.

The [structural evidence study](structural_evidence.md) connects
lessons 51–55 to chain summaries, deposited numbering, coordinate
records and coverage of a protection measurement on a loaded protein.

The [position evidence study](profile_support.md) evaluates the public
API on the original CAID3 and Benchmark30 records and checks the
sequence maps on 5IP4, Trp-Cage and 1MBO. It also records the family
weighting and label correction controls for lessons 46–50.

The [CAID3 study](caid_disorder.md) separately compares two archived
disorder submissions and records an input mismatch. [Lesson 13](../../docs/cookbook/13_disorder.md)
shows how to inspect the saved counts or recompute them with local files.
The [installed CPU study](metapredict_check.md) checks a different
question in [lesson 14](../../docs/cookbook/14_installed_disorder.md).
It compares the complete letters supplied through two independent
sources and the local score vectors on 5IP4.

The [folding error study](ddg_benchmark.md) revisits two archived
prediction columns on S669 and its revision S461. [Lesson 18](../../docs/cookbook/18_ddg_benchmark.md)
compares a synthetic pair through the public API, then inspects saved
aggregates on identical rows. The optional recalculation takes two
local files.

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

## Review a map revision

**26 December 2026 · Linux · Python 3.14.10.** Which results would
need another look if the position map changed? Run the [example](revision_review.py)
from the checkout with only the Python standard library.

```bash
python -m devguide.evidence.revision_review
```

The study calls the comparison of the two evidence routes for the printed
term `GO:0005509` **C1**. The example treats the swap of positions 0 and 6
as a hypothetical new revision. It makes no claim that the swapped map
is correct.

| Target | Original score | Effect of the swap |
| --- | --- | --- |
| `example-1`, structural contacts | 0.99824 | Review the structural evidence because its ordered map changed. |
| `example-2`, sequence only | 0.99769 | The checked record has no dependency on this map. |
| `C1`, comparison | — | Review the comparison because it uses `example-1`. |

To see why scope matters, check the structural prediction alone and then
check both records together. The original [Praxis exchange](test_replay.py)
also exercises the second call with `report.source["cases"]` after readback.

```python
from devguide.evidence.revision_review import example_revision, review_map_revision
from devguide.evidence.study import sample

records = {row["occurrence"]: row for row in sample()["predictions"]}
revision, payload = example_revision()
single = review_map_revision(
    records, target="example-1", revision=revision, map_bytes=payload
)
assert single.needs_review == ("example-1",)

both = review_map_revision(records, target="C1", revision=revision, map_bytes=payload)
assert both.needs_review == ("example-1", "C1")
assert not both.unresolved

del records["example-2"]
partial = review_map_revision(records, revision=revision, map_bytes=payload)
assert partial.needs_review == ("example-1", "C1")
assert partial.unresolved == ("example-2", "C1")
assert partial.findings[1].reported_score is None
```

The [shared check](study.py) verifies each available record in scope
against the pinned fixture. An altered row fails even with a declared
revision. The map uses the zero-based ordered pairs and ASCII JSON
encoding in the [input check](#independently-verify-the-inputs).
Supply the original bytes or explicitly name a revision, its parent
digest and its own digest. A byte mismatch fails. Missing bytes leave
the structural check unresolved. A new name with the same bytes leaves
the mapping unchanged.

The [revision tests](test_revision_review.py) also relocate the study
files, run without site packages under the Python guards and reject a
changed fixture before printing any results. Run the checks separately
from the Praxis exercise with pytest and Pytest Receptor.

```bash
python -m pytest --receptor=llm devguide/evidence/test_revision_review.py
```

This check concerns one map and two archived observations. It cannot
reconstruct the model inputs, establish correspondence, infer which
score is more accurate or discover downstream uses outside the supplied
scope. MolSysMT owns molecular correspondence. A general export format
and independent validation remain open.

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
