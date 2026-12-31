# Package and optional provider review

**28 December 2026 · Local integration.** The
[registration](reporting_protocol.md#local-reports) allows an incubating
Python component. The [public interface](../docs/api.md) is experimental.
No model, remote service, executable adapter, automatic download or
prediction runtime is selected.

## Structural evidence on an existing projection

**31 December 2026.** The [structural review](evidence/structural_evidence.md)
adds no dependency. The optional `structure` provider supplies group
and chain identifiers, the correspondence, document reader and amino
acid conversion. The declaration review consumes a
`molsysmt.deposited_sequence@1` report. The pinned source documents
`topology.get_deposited_sequence` as unreleased. Verify the operation
and schema on the target installation before relying on the document
examples. The minimum version in the manifest alone cannot establish
support for them. No local file reader or residue dictionary is needed
in ProteinMT. The new [Recorda profiles](architecture.md#structural-evidence-records)
have source evidence only.

## Foundation

The official generator ran in an empty directory from MolSysSuite
`36bc187046eaaad1d3496d884163c2c156a83369` with published
`policy-v1.6.0` (`698fbdfd4b0a53b6b7cc49815e1102cd9c117749`)
and [admission 20166aa](https://git.uibcdf.org/MolI/MolSysSuite/src/commit/20166aa343637df56fb214ebada4d941edb8f626/suite.toml).
The synchronized guide matched. Local integration incorporated the
reporting files from [ProteinMT PR 2](https://git.uibcdf.org/MolI/proteinmt/pulls/2)
at `3ffb779dcc21c379947aafec270c94490086dfdf`. Its remote merge remains
with the owners. The starter's MIT notice is preserved. Check project
and third-party notices before a release. The study data stay outside
the wheel.

## First manifest for central review

[ProteinMT #1](https://git.uibcdf.org/MolI/proteinmt/issues/1) owns
receiving. The local [manifest](../pyproject.toml) has SHA-256
`b6352c4dd08b87e71346e9a2cb2c68f1943ca43ffac03f791802c0db6a5e4a01`.
The [MolSysSuite registry](https://git.uibcdf.org/MolI/MolSysSuite/issues/149)
still has a missing-manifest exception expiring on 31 January 2027.
The local manifest audit identifies the following relationships for
the owners to record when an immutable component revision is available.

| Scope | Suite dependencies | Use |
| --- | --- | --- |
| Runtime | `argdigest>=0.17.1`, `depdigest>=0.12.0` | Argument pipelines with explicit call handling and dependency diagnostics with disabled installation routes. |
| Optional `quantities` | `pyunitwizard>=0.29.5` | Explicit time, molar energy, temperature and molar concentration conversions with application unit policy preserved. |
| Optional `structure` | `molsysmt>=0.25.0`, `pyunitwizard>=0.29.5` | Loaded systems, structural context, per-copy correspondence and quantities. Also install MDTraj and Biopython for the owner methods. |
| Test | `pytest-receptor==1.2.2`, `pyunitwizard>=0.29.5` | Test reporting and the installed energy lesson. |

From a current MolSysSuite checkout with ProteinMT as a sibling, repeat
the read-only checks. Remove the exception and regenerate the central
dependency graph in its owner repository after reviewing the first
published manifest. The local package check and graph review have
separate outcomes.

```bash
python -B devtools/scripts/check_repository.py ../proteinmt --repository uibcdf/proteinmt
python -B devtools/scripts/dependency_graph.py --workspace .. --manifest-member proteinmt
```

## Family partition provider

**31 December 2026.** The updated manifest has SHA-256
`23ff5fe64e5f521ea6e837fc2b24f31f545a07290f2349039dd1e944646d7f9e`.
The `family` extra adds `networkx>=3` for the new family partition
operation. This moves the [existing graph calculation](evidence/family_archives.py)
behind the [public inventory review](../docs/api.md#check-a-family-partition).
NetworkX owns connected components. ProteinMT decides which annotations
link proteins and which records contribute to a comparison. No new
suite dependency or model route is required. The test extra and both
maintained Conda environments include NetworkX for executable lessons.

The [source checks](evidence/profile_support.md#run-the-controls)
used NetworkX 3.7. The minimum version, a clean environment solve and
installation of the new package remain untested. [Import tests](../tests/test_public_api.py)
verify that importing ProteinMT and computing a conservation profile
need no NetworkX. DepDigest reports an absent provider with a conda-forge
route and preserves failures inside a present module. Review again if
the graph semantics or provider changes.

## Provider boundaries

- The [frame request](../proteinmt/characterization/_arguments.py) uses
  ArgDigest's explicit pipelines for the single-frame index and protein
  class. Comparisons apply the same scalar rules independently on both
  sides before using a shared-system shortcut. MolSysMT resolves
  selections and series indices. Dataclasses
  enforce the scientific consistency of already supplied records.
- [DepDigest](../proteinmt/_depdigest.py) checks selected Python routes
  lazily, with `uibcdf` Conda hints and no PyPI hint for suite packages.
  Import failures inside a present provider propagate. DepDigest uses
  SMonitor for missing-library events. The [public checks](../tests/test_public_api.py)
  exercise both conditions. A broader native diagnostic catalogue,
  Recorda capture and optional Ackredit sessions remain unimplemented.
- MolSysMT owns chemistry, selection, order, alignment, structural
  assignments, group contacts, distances and exposure. The
  [segment controls](protein_characterization.md#additional-controls-on-loaded-systems)
  and [distance controls](protein_characterization.md#grouped-distance-controls)
  identify the provider revisions and the earlier routes. The 0.25.0
  tag exposes the underlying comparison and coverage primitives.
  The newer segment and grouped-distance reports require a later
  source. The [tested revision](evidence/family_profile.md#family-and-structure-controls)
  is the reproducibility reference. The full version range and public
  installation route are unqualified.
- PyUnitWizard checks dimensions and scalar quantities when a record
  requires units. [Energy controls](evidence/test_folding_evidence.py)
  exercise bounds and non-default unit policy. No time, distance or
  energy is inferred from a bare number.
- The profile and form checks need no molecular or model import. Praxis
  and PeptideMT appear only in [checkout exercises](../docs/cookbook/06_evidence.md).
  Sabueso retains retrieval. No direct runtime dependency on these
  tools is introduced.
- [Supplied domain intervals](../docs/api.md#supplied-domain-intervals)
  and [functional hypotheses](../docs/api.md#function)
  use [ArgDigest](../proteinmt/_interval_arguments.py) to check
  form and occurrence identities before resolving MolSysMT through
  DepDigest. MolSysMT owns the regional search, alignment budgets,
  scoring and conflict witnesses. Source-position lookup reads the
  supplied family table alone. These results carry dimensionless
  counts and fractions. The [FAMSA comparison](evidence/tim_alignments.md#two-multiple-alignments)
  reads an archived Stockholm fixture with the existing study reader.
  The temporary preparation environment adds no engine or installer
  route to ProteinMT.
- [Chain coverage](../docs/api.md#domain-coverage-on-a-chain) reads an
  existing domain or functional review and the complete MolSysMT position evidence
  in a family projection. It checks the reference and the original chain
  index using the result lookup conventions. The [5IP4 study](evidence/dcx_domains.md#inputs-and-reuse)
  used Sabueso during acquisition and stores the resulting input excerpt.
  The installed client needs no Sabueso import, new unit conversion or
  network operation to read these results.
- The [notebook summaries](../proteinmt/_display.py) use the IPython
  text protocol without importing IPython. Display and group lookups
  read existing records. They neither execute a new scientific method
  nor open a citation or recording session. The [API audit](public_api_design.md#public-api-audit)
  leaves native SMonitor diagnostics, optional Ackredit attribution
  for executed methods and Recorda capture as separate integration work.
- [Regional lookups](../docs/api.md#find-the-observations-in-a-region)
  reuse MolSysMT-derived frame reports and existing source objects.
  Their indices address stored tuples using the same integer checks as
  `for_group`. The existing calculation boundary handles ArgDigest,
  DepDigest and dimensional validation. Reading these views activates
  no provider, converts no units and creates no new scientific result
  attribution or recording session. The mapping and coverage status
  travel with each result.

## Local verification

The core [test environment](../devtools/conda-envs/test_env.yaml)
covers the [installed checks](../tests/test_public_api.py) and the
[standalone lessons](../tests/test_cookbook.py). The separate
[checkout lessons](evidence/test_checkout_lessons.py) include molecular
work and local fixtures. For a full reproduction use the
[development environment](../devtools/conda-envs/development_env.yaml),
the pinned [Praxis export](evidence/README.md#repeat-the-offline-reader)
and the recorded [PeptideMT inputs](evidence/form_review.md#reproduction).
Run from the checkout with its scientific providers available.

```bash
python -m pytest --receptor=llm tests devguide/evidence
python devtools/devguide_index.py --check
ruff check .
ruff format --check .
```

The local working tree is based on `0b56c8602e88171e16e6b5d0641393984a907cf4`.
On Linux with Python 3.14.10 the source and wheel built locally. The
wheel was installed without dependency changes in a temporary directory.
All 11 installed core checks passed against the locally built wheel
using tests from the source archive. A reader outside the checkout
ran 13 Python cells across the six lessons with the
[offline guard](evidence/offline_guard.py) active and the molecular
source pinned. All 17 README study commands ran offline. The complete
suite passed 349 tests with Pytest Receptor 1.2.2. The existing 187L
controls emitted two MolSysMT warnings. The shared
environment's `pip check` reports unrelated OpenFF toolkit requirements
for openff-forcefields, openff-interchange, openff-nagl and
openff-nagl-models.

The live checker passed against both the current registry and published
`policy-v1.6.0` with the admission SHA. The central manifest audit remains
open. The frozen checker limitation with private origins is tracked in
[MolSysSuite #135](https://git.uibcdf.org/MolI/MolSysSuite/issues/135).
Hosted workflows, clean dependency resolution, all supported Python
minors, provider floors, distribution and independent scientific
qualification remain pending.

### Public API audit follow-up

**28 December 2026 · Same base revision and manifest.** After the
[interface corrections](public_api_design.md#public-api-audit) and
[equilibrium study](scientific_benchmarks.md#tc10b-equilibrium-energy),
the complete Linux Python 3.14.10 run passed **359 tests** with Pytest
Receptor 1.2.2. The same two MolSysMT warnings remained. The environment
still lacks the four OpenFF dependencies listed above.

The source archive and wheel were rebuilt in temporary storage. The
wheel installed without dependency changes and passed 18 core tests
from the source archive. A separate client without a local `proteinmt`
tree passed 27 checks covering those tests, the course and both TC10b
studies. The counts overlap. With the [offline guard](evidence/offline_guard.py)
enabled, the installed package ran 16 Python cells across six lessons
and all 18 study entry points in a shared process. The client inspected
report text with IPython. The scientific inputs and study scripts were
supplied separately from the wheel.

Source imports with site packages disabled resolved the type hints
of 74 exported objects and 68 public methods or properties on Python
3.12.12 and 3.14.10. The Python 3.12 check covered introspection and
selected documentation examples only.

### Regional lookup follow-up

**28 December 2026 · Same environment and pinned inputs.** The complete
suite passed **366 tests** with the two previous MolSysMT warnings.
The temporary wheel installation passed 19 core tests from its source
archive. A separate client without a package source directory passed
55 checks including those core tests, the course, TC5b, apomyoglobin
and the joint folding review. These counts overlap.

With the offline guard enabled, the installed client ran the 19 cells
of all six lessons and the 18 study entry points. It also exercised
IPython's text display for the new results. Import and type inspection
with site packages disabled resolved 15 functions, 61 record types
and 79 public methods or properties on Python 3.12.12 and 3.14.10.
See the [regional controls](scientific_benchmarks.md#regional-evidence-on-one-copy)
for the specific claims tested.

### Pfam and 1TCD follow-up

**28 December 2026 · Same molecular environment.** The complete suite
passed 373 tests with the two previous MolSysMT warnings. The temporary
wheel passed 19 core checks from the source archive. A separate client
without the package source passed 31 checks covering those core tests,
the course and [six checks on the Pfam excerpt](evidence/test_tim_family.py).
These counts overlap.

With [network and model imports blocked](evidence/offline_guard.py),
the client ran 23 Python cells across seven lessons, all 19 study entry
points and the [optional viewer cell](evidence/tim_family.md#optional-viewer-check).
The checkout supplied the alignment and examples separately from the
wheel. The viewer exercise covered Python state and JSON readback.
The package and its dependency declarations were unchanged.

### Domain and alignment follow-up

**28 December 2026.** The [domain and alignment controls](evidence/tim_alignments.md)
used the same pinned molecular environment. The complete suite passed
396 checks with the two previous MolSysMT warnings. Separately, 14
sequence and alignment checks passed against the [0.25.0 source](https://git.uibcdf.org/MolI/molsysmt/src/commit/a1643f633df698094d1283d4069e87c6deb0a9e7/molsysmt/topology/assess_sequence_alignment_region.py#L85)
and the local native extension. That narrower run excluded the loaded
1TCD projection, which uses newer structural operations.

The temporary wheel passed 26 core tests from the source archive.
A separate client without package source passed 54 checks including
those core tests, the course and the TIM studies. With the offline guard
enabled, it executed 28 cells across eight lessons, the optional viewer
cell and 20 study entry points. PyFAMSA and scoring-matrices were absent
from the client imports. Python 3.12.12 and 3.14.10 resolved the type
annotations of 16 public functions, 65 records and 88 public methods or
properties with site packages disabled. The full scientific suite ran
on Python 3.14.10 only.

### Doublecortin follow-up

**28 December 2026.** In the same pinned molecular environment the
complete suite passed 403 checks with the two previous MolSysMT warnings.
The wheel passed 27 core tests from its source archive. The separate
client passed 61 checks including those core tests, the course and
the [5IP4 controls](evidence/test_dcx_domains.py). These counts overlap.

With the [offline guard](evidence/offline_guard.py) active, the installed
client ran 32 cells across nine lessons, the optional viewer cell and
all 21 study entry points. Sabueso was absent from client imports after
lesson 9. Python 3.12.12 and 3.14.10 resolved the annotations of 16 public
functions, 66 records and 94 public methods or properties with site
packages disabled. Only Python 3.14.10 ran the molecular checks.

### Functional scope follow-up

**28 December 2026.** The [functional review](functional_annotation.md#review-a-supplied-claim)
adds no dependency, retrieval operation or inference engine. On the
declared source, the review reads local records. Between forms it uses
the same MolSysMT regional alignment and chain evidence as the domain
review. Reported scores and reporting limits remain source text. There
is no new physical quantity or diagnostic channel.

In the pinned Linux environment described above, Python 3.14.10 and
Pytest Receptor 1.2.2 passed 426 checks with two MolSysMT
`StructuralAttributeOffAxisWarning` warnings. The temporary wheel built
from the source archive passed all 42 core checks from that archive.
After installation, a separate client without package source passed 75
checks covering the core, the course, domains, 5IP4 and functional
scope. These counts overlap. With the [offline guard](evidence/offline_guard.py)
active the client ran all 37 Python cells across ten lessons without
importing Sabueso or the guarded models. Python 3.12.12 and 3.14.10
resolved the annotations of 17 functions, 72 records and 105 public
methods or properties from the wheel with site packages disabled.
Only Python 3.14.10 ran molecular checks. Independent assessment of
scientific utility remains open.

### Single sequence profile follow-up

**28 December 2026.** The [profile controls](scientific_benchmarks.md#single-sequence-profile)
use the existing [ArgDigest boundary](../proteinmt/biophysics/_profile_arguments.py)
for an exact sequence and a saved input map. The record checks the
shape, score scale inputs and supplied uncertainty magnitudes. The
method name is descriptive. It selects no engine. Molecular inspection
reuses the [same copy lookup](../proteinmt/biophysics/_positions.py)
as the folding review. No new dependency, physical unit conversion,
diagnostic channel or attribution service is involved.

The complete suite passed 453 checks in the pinned Linux environment
with Python 3.14.10 and Pytest Receptor 1.2.2. MolSysMT emitted the
same two `StructuralAttributeOffAxisWarning` warnings during conversion.
The temporary wheel passed 64 core checks from its source archive.
A separate client without package source passed 117 checks including
the core, course, folding, domain, functional and position profile
controls. The counts overlap. The [offline guard](evidence/offline_guard.py)
covered all 42 Python cells across eleven lessons. The first three
cells of [lesson 11](../docs/cookbook/11_position_profile.md) also ran
with MolSysMT, MDTraj, Biopython, Sabueso and metapredict imports
blocked. Python 3.12.12 and 3.14.10 resolved the annotations of 18
functions, 75 records and 112 public methods or properties from the
wheel with site packages disabled.

### Property comparison follow-up

**28 December 2026.** The [two-measurement comparison](../docs/api.md#compare-two-measurements)
uses [ArgDigest](../proteinmt/biophysics/_property_arguments.py) for
the request and the existing DepDigest route for PyUnitWizard. The
[scalar checks](../proteinmt/_measurements.py) require explicit units,
expected dimensions, finite values and scalar shape. The energy and
time reviews share these checks. The calculation returns fixed-unit
quantities and retains the original observations in memory. There is
no new serialization route, optional engine or dependency.

The [installed controls](../tests/test_properties.py) exercise a
non-default unit policy and verify that it survives the comparison.
For a Celsius measurement use `puw.quantity(25, "degC")`. The local
Pint parser rejected the plain text `"25 degC"` as an ambiguous offset
operation. The explicit quantity converted to 298.15 K. The comparison
requires kelvin for temperature uncertainty magnitudes.

The complete suite passed 476 checks on Linux with Python 3.14.10,
Pytest Receptor 1.2.2 and the pinned molecular environment. MolSysMT
emitted the two previously observed `StructuralAttributeOffAxisWarning`
warnings during conversion.

The temporary ProteinMT wheel passed 87 core checks from the source
archive. A separate client without package source passed 169 checks,
including those core checks, the course, the molecular studies from
the previous run and the earlier energy controls. With the offline
guard active, the client ran 47 Python cells across twelve lessons.
Python 3.12.12 and 3.14.10 resolved the annotations of 19 functions,
78 records and 112 methods or properties without site packages.

In a separate Python 3.14.10 check, temporary wheels built from the
local source tags for PyUnitWizard 0.29.5 (`1783fab`), ArgDigest 0.17.1
(`c9c9ee6`) and DepDigest 0.12.0 (`0da46d9`) supplied the three
declared minima together. Import paths and versions were verified.
All 116 checks in `tests` and `devguide/evidence/test_folding_evidence.py`
passed. These runs overlap and leave distribution qualification open.

### Archived disorder predictions

**28 December 2026.** The [CAID3 study](evidence/caid_disorder.md)
checks the existing position profile API against two published
submissions. The [provider decision](evidence/caid_disorder.md#local-provider-decision)
keeps metapredict under review. No model dependency, acquisition
route or prediction operation was added. MolSysMT remains responsible
for molecular access. The comparison uses submitted files and an
independent reference from the challenge.

On Linux and Python 3.14.10 with Pytest Receptor 1.2.2 and the same
pinned molecular and Praxis sources, 499 checks passed. MolSysMT
again emitted two `StructuralAttributeOffAxisWarning` warnings during
conversion. The temporary wheel passed 87 core checks from the source
archive and 192 checks in a separate client, including those core checks.
The client ran 52 Python cells across 13 lessons and reproduced the full
CAID3 aggregate with the [offline guard](evidence/offline_guard.py)
active. The guard now also blocks metapredict imports. The isolated
annotation counts on Python 3.12.12 and 3.14.10 are unchanged.

In a separate process [lesson 13](../docs/cookbook/13_disorder.md)
and the full replay also succeeded with imports of MolSysMT, Sabueso,
PyUnitWizard, AIUPred and scikit-learn blocked. The downloaded CAID3
files are external to the course and wheel. Replay validates archived
results only. Training overlap and a live local runtime remain unverified.

### Installed disorder control

**28 December 2026.** The [follow-up CPU run](evidence/metapredict_check.md)
verified a local build of metapredict 3.1.1 on one construct. The
[checkout command](evidence/metapredict_check.py) checks availability
using DepDigest and its SMonitor diagnostic. PyPI is the source route.
The check declares no Conda route. It verifies installed versions,
import locations, the V3 checkpoint and the actual score bytes.
Missing or corrupt assets and a shadowed provider stopped execution
before inference. No engine or installer was added to ProteinMT.

On Linux with CPython 3.14.10, Pytest Receptor 1.2.2 and the pinned
molecular and Praxis inputs, **510 checks passed**. The two existing
MolSysMT `StructuralAttributeOffAxisWarning` warnings recurred during
conversion. The temporary wheel passed 87 core checks from the source
archive and 203 checks in a separate client including those core checks.
The client ran all 56 Python cells in 14 lessons with model imports and
Python networking blocked. The separate `--installed` control reproduced
the same 91 scores in both workers using that wheel. The provider,
checkpoint and build dependencies were removed with the temporary
directories. The wheel contains no provider code or weights.

[Lesson 14](../docs/cookbook/14_installed_disorder.md) distinguishes
the deposited sequence from represented groups and the FASTA input
from the actual parsed letters. Independent accuracy, model and output
terms, support for other environments and a public execution route
remain open.

### Family fragment on a full protein

**28 December 2026.** The [myoglobin control](evidence/myoglobin_family.md)
adds a contiguous family interval to the supplied full sequence. A
lazy [ArgDigest pipeline](../proteinmt/family/_projection_arguments.py)
checks `family_start` before any molecular work. MolSysMT still owns
the correspondence with molecular groups and the structural calculations.
The example reads a local alignment. No retrieval service or runtime
dependency was added.

Forcing DepDigest 0.12.0 into a molecular environment prevented
`molsysmt.form` from importing `DeclaredRegistry`. Both MolSysMT 0.25.0
and the tested revision `5a481668ffbcc8449a484d61b3b6359f0b124f5a`
declare `depdigest>=0.15.1`. The forced combination violated that
constraint. The [development environment](../devtools/conda-envs/development_env.yaml)
now states the joint minimum. The core manifest and test environment
retain the original minimum.

With local builds of ArgDigest 0.17.1 (`c9c9ee6`), PyUnitWizard 0.29.5
(`1783fab`) and DepDigest 0.12.0 (`0da46d9`), 96 core tests passed.
Using DepDigest 0.15.1 (`13cc737`) with MolSysMT, the core and both
myoglobin studies passed 106 tests in total.

On CPython 3.14.10 with Pytest Receptor 1.2.2, the complete checkout
passed 524 tests. Two existing MolSysMT `StructuralAttributeOffAxisWarning`
warnings recurred during conversion. A temporary wheel built from the
source archive passed 96 core tests and 233 tests including the core in
a separate client. All 62 Python cells in 15 lessons ran against the
installed package with Python networking blocked. Neither Sabueso nor
the model providers were imported. Annotation checks on Python 3.12.12
and 3.14.10 covered 19 functions, 78 records and 112 methods or properties.

### Whole-form folding energy

**29 December 2026.** The [Pin WW case](evidence/pin_ww.md) exercises
the existing `review_folding_ddg` arguments. The two scopes share one
PyUnitWizard conversion of each supplied quantity. The new result
fields and point comparison introduce no new physical unit, scientific
provider or runtime dependency. MolSysMT loads the local NMR deposit
and supplies the group correspondence. The comparison uses no source
retrieval in the package or lesson.

On Linux with CPython 3.14.10, Pytest Receptor 1.2.2, MolSysMT
`5a481668ffbcc8449a484d61b3b6359f0b124f5a` and Praxis
`34f6c23ef485d294a06fc2aaba0aa5e8609cad85`, the checkout passed
547 tests. The two existing MolSysMT `StructuralAttributeOffAxisWarning`
warnings recurred during conversion. [MolSysMT #818](https://git.uibcdf.org/MolI/molsysmt/issues/818)
covers a separate PDB input checked during the study.

### Energy records at one position

**29 December 2026.** The [WW substitution](evidence/ww_substitution.md)
uses the same environment and 2KCF input as the preceding control.
The two new properties of `FoldingPosition` filter existing records.
They import no model or additional provider. The checkout uses
Biopython for the monoisotopic sequence mass and PyUnitWizard with
Pint for the proton mass. Both are confined to the transcription check
in the lesson and tests. No new dependency was introduced.

The checkout passed 554 tests. The two existing MolSysMT
`StructuralAttributeOffAxisWarning` warnings recurred during conversion.

### A measurement and a saved prediction

**29 December 2026.** The public [comparison](../docs/api.md#compare-a-saved-prediction-with-a-measurement)
accepts one already reviewed `FoldingDDG` argument. The type check
matches the existing comparison methods. It adds no argument conversion.
PyUnitWizard reads and returns explicit kJ/mol quantities through the
existing optional boundary. Source records retain their own uncertainty
definitions. No provider, executable, remote lookup or installation
route was added.

The [archive study](evidence/ddg_benchmark.md) compares published
columns. Its two exact inputs, original units, direction, omissions,
limits of independence and unresolved discrepancy are recorded there.
The checkout reader uses the standard library and rejects a different
input digest. Reopening the study for provider integration requires
separate checks of attribution, terms, revisions and numerical behavior.

Using the preceding scientific pins with CPython 3.14.10 and Pytest
Receptor 1.2.2, 120 selected checks passed. They covered the public
API, folding forms, properties, cookbook registration and core examples,
the folding evidence, TC10b, both WW studies, the archive comparison
and lessons 17 and 18. On Python 3.12.12 and 3.14.10 both aggregate
replays matched, and type inspection without site packages covered
19 public functions, 79 records and 118 methods or properties.
The full suite and a package build await a coordinated Ixtlilton turn.

### Complete forms and review of a supplied design

**29 December 2026.** [The comparison](../docs/api.md#compare-two-proteoforms)
uses the existing DepDigest boundary for MolSysMT and its public
`topology.get_invariant_sequence_pairs` in both directions. The
default scoring profile with penalized ends applies to complete
sequences. The reports must agree on the method, status, stopping
reason and cell limit. The returned axes and paired letters must
match the supplied forms. ArgDigest checks the arguments before
provider access. Missing sequences require no molecular calculation.

[The review](../docs/api.md#design) consumes supplied results and
preserves the original checks. It reuses the existing form identity,
interval and readout checks. No new runtime dependency or external
service is involved.

On CPython 3.14.10 with Pytest Receptor 1.2.2, 129 selected tests
passed. These covered imports, public contracts, complete forms,
candidate reviews, family intervals, functional claims, folding forms,
the form study, the WW substitution study, core cookbook examples,
course registration and lessons 19 and 20. Scientific inputs used
MolSysMT `5a481668ffbcc8449a484d61b3b6359f0b124f5a` with the previously
recorded native extension and Praxis `34f6c23ef485d294a06fc2aaba0aa5e8609cad85`.
On CPython 3.12.12 and 3.14.10, isolated type inspection without site
packages covered 21 functions, 87 records and 119 public methods or
properties. A complete suite run and package build still require a
coordinated Ixtlilton turn.

### Folding measurements by proteoform pair

**29 December 2026.** [The pair review](../docs/api.md#folding-measurements-for-a-proteoform-pair)
consumes `ProteoformComparison` and `FoldingDDG` records. ArgDigest
checks the input types and optional labels. MolSysMT owns the original
maps. PyUnitWizard handles units when the original measurement is
reviewed. [Core checks](../tests/test_proteoform_ddg.py) block both
provider calls during the joint review and preserve limits, zeros and
uncertainties under a non-default unit policy. No new provider, unit
conversion or interchange format was added.

With the preceding scientific pins, CPython 3.14.10 and Pytest Receptor
1.2.2, 138 selected tests passed. They covered public imports and API
contracts, proteoform maps, folding records and molecular reviews, the
two WW studies, TC10b, archived energy comparisons, core cookbook
examples, course registration and lessons 16, 17, 19 and 21. Isolated
type inspection on CPython 3.12.12 and 3.14.10 covered 22 functions,
89 records and 122 public methods or properties. The full suite and
package build remain pending a coordinated Ixtlilton turn.

### Family evidence and structural copies for a measured position

**29 December 2026.** The [position lookup](../docs/api.md#conservation-at-a-reference-position)
uses the original profile, family interval and column counts. A loaded
`FoldingReview` can now supply the records and copy maps for the
[pair review](../docs/api.md#structural-and-family-context-for-a-measurement).
ArgDigest checks that the complete reference forms agree. The
[core control](../tests/test_proteoform_ddg.py) blocks new calls to
the molecular and quantity providers while inspecting the stored
results. The extension adds no runtime dependency or external service.

Using the preceding scientific pins, CPython 3.14.10 and Pytest Receptor
1.2.2, 157 selected tests passed. They covered public contracts, family
profiles, fragments, sampling, projection, folding evidence, the
proteoform review, myoglobin, both WW studies, core cookbook examples,
course registration and lessons 5, 15, 21 and 22. Isolated type checks
on CPython 3.12.12 and 3.14.10 resolved 22 functions, 91 records and
128 public methods or properties. The full suite and package build
still await a coordinated Ixtlilton turn.

### Two myoglobin studies and notebook inspection

**29 December 2026.** [Lesson 23](../docs/cookbook/23_myoglobin_contrasts.md)
reuses the verified structure and alignment. MolSysMT supplies molecular
context and sequence correspondence. PyUnitWizard converts the two
reported quantities. The [input fixture](evidence/myoglobin_contrasts.py)
keeps the construct assumption local to the study. The [notebook review](notebook_review.md)
uses IPython 9.18.1 as an external reader. The package retains its existing
dependencies and ordinary Python representations.

With the preceding pins on CPython 3.14.10 and Pytest Receptor 1.2.2,
253 selected tests passed, including all 23 lessons, public contracts,
forms, family evidence, folding, design interpretation and the myoglobin
and WW controls. The IPython sample reproduced 78 direct calls with
networking and model imports blocked. Isolated type checks on CPython
3.12.12 and 3.14.10 resolved 22 functions, 91 records and 128 public
methods or properties. The complete suite and package build remain
pending a coordinated Ixtlilton turn under
[ProteinMT #1](https://git.uibcdf.org/MolI/proteinmt/issues/1).

### Regional folding evidence

**30 December 2026.** The [regional methods](../docs/api.md#inspect-all-regions-or-follow-a-source-record)
read the existing molecular report. The [TC5b interval control](evidence/test_tc5b_exchange.py)
blocks MolSysMT selection, conversion and attribute retrieval after loading.
The [myoglobin control](evidence/test_myoglobin_family.py) checks every
region on the full chain.

The local MolSysMT extension had changed since lesson 23. This run used
the archived sources at `250d8f8296865224a1d1b1e53c5eabb2b782bc01`
and the local `_rust.abi3.so` with SHA-256
`b28804316ade486876b974a310fe9b0466c3cddc826225888bd255934a24cfbe`.
Praxis used `34f6c23ef485d294a06fc2aaba0aa5e8609cad85` and PyUnitWizard
`0.29.8+1.g0185077`. The extension was checked by digest.

On CPython 3.14.10 with Pytest Receptor 1.2.2, 88 selected tests passed.
They covered public imports and contracts, family coverage, folding
evidence, protection, Φ, proteoform measurements, the course register,
core examples and lessons 5, 15, 22, 23 and 24. Isolated type checks
on CPython 3.12.12 and 3.14.10 resolved 22 functions, 91 records and
130 public methods or properties. The complete suite and package build
await a coordinated Ixtlilton turn.

### Regional coverage and functional scope

**30 December 2026.** The [coverage property](../docs/api.md#coverage-of-a-folding-region)
uses the existing family profile, selected sites and source records.
The [functional scope review](public_api_design.md#functional-claims)
checked the Sabueso source interfaces locally and exercised the ProteinMT
controls on two copies of the doublecortin fragment.

With the preceding scientific inputs, CPython 3.14.10 and Pytest Receptor
1.2.2, 134 selected tests passed. They covered public contracts, imports,
family fragments and environments, functional claims, folding records,
proteoforms, course registration, core examples and lessons 5, 10, 15,
22, 23, 24 and 25. Isolated type checks on CPython 3.12.12 and 3.14.10
resolved 22 functions, 92 records and 131 public methods or properties.
The full suite and package build await a coordinated Ixtlilton turn.

### WW kinetic evidence and family sampling

**30 December 2026.** [Lesson 26](../docs/cookbook/26_phi_conservation.md)
uses the same MolSysMT, Praxis and PyUnitWizard inputs as the regional
coverage study. The [WW preparation record](evidence/ww_phi.md#family-inputs)
documents the one-time alignment with the same two verified wheels as
the TIM study. The checkout reads the resulting Stockholm file with
Biopython 1.88. The core package uses its existing public operations.

On CPython 3.14.10 with Pytest Receptor 1.2.2, 154 selected tests passed.
They covered the public API, imports, family analysis, folding evidence,
TC10b and WW controls, the course register, core examples and lessons
5, 7, 16, 17, 22, 25 and 26. The complete suite and package build
remain pending a coordinated Ixtlilton turn.

### Five follow-up studies

**31 December 2026.** The [source reviews](evidence/milestones.md)
and [relative exposure controls](evidence/phi_exposure.md) use the
preceding scientific pins with PeptideMT
`78d23bf627933ef0badee616319d4023610c42e4`. The local alignment used
the same verified temporary wheels as the WW study. The optional
installed V3 panel stopped at the missing distribution.

With CPython 3.14.10 and Pytest Receptor 1.2.2, 178 selected tests
passed. These include public contracts, design requirements, property
comparisons, folding evidence, the PeptideMT handoff, the archived
studies and lessons 27–31. Isolated type inspection on CPython 3.12.12
and 3.14.10 resolved 22 functions, 94 records and 131 public methods
or properties. The complete suite and package build await a coordinated
Ixtlilton turn.
