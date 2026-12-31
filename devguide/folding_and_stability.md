# Folding nuclei and stability changes

**Literature review · 27 December 2026.** This is a targeted review for
[ProteinMT's receiving study](https://git.uibcdf.org/MolI/proteinmt/issues/1).
It defines questions for B1, B2, V2 and V3. The [family projection](protein_families_and_evolution.md#inspect-conserved-residues-on-a-loaded-protein)
and [folded-fraction check](biophysical_properties.md#review-observed-folding-changes)
run locally. The checkout also [normalizes reported energy differences](biophysical_properties.md#review-a-reported-folding-energy-change).
The [joint review](#trace-an-experiment-on-two-copies) runs with
synthetic evidence, [native exchange data](#inspect-native-exchange-in-tc5b),
[early protection profiles](#inspect-early-protection-in-apomyoglobin)
and [reported Φ values](#inspect-reported-phi-in-tc10b).
The [implementation plan](implementation_plan.md#folding-and-stability-on-a-loaded-protein)
separates the independent review from predictor qualification. Both remain open.

## What would a folding hotspot mean?

Start from a selected residue on a loaded protein. A scientist might be
asking any of four questions. Each needs its own evidence and coverage.

| Question | Evidence at the position | What remains unresolved |
| --- | --- | --- |
| Does structure appear early here? | Time-resolved protection during refolding, or a prediction trained on early protection | Whether that event limits the folding rate |
| Does this interaction contribute to the folding barrier? | Kinetic and equilibrium perturbations, including Φ values, under a specified mechanism | Whether all contacts of the residue form at the same time |
| Is the folded state locally protected? | Exchange protection in the native ensemble, with its measurement conditions and resolution | When the site acquired protection |
| Does this position affect equilibrium stability? | Folding free-energy differences for specified reference and alternate forms | Effects of other substitutions and the kinetic pathway |

Keep these observations alongside conservation, exposure and contacts.
Reserve a label such as *essential for folding* for an explicitly defined
outcome with adequate perturbation coverage and uncertainty. A single
substitution constrains that comparison. A contact in all native models
only establishes recurrence in those models.

## Trace an experiment on two copies

**Checkout control · 27 December 2026.** Run this [example](evidence/folding_example.py)
from the repository root with the [study environment](evidence/family_profile.md#sampling-and-energy-controls).
MolSysMT constructs two short synthetic peptide chains. The second chain
has a single A where the reference has two consecutive A residues. Either
one could correspond to that A. Only the first copy resolves position 6.

```python
from dataclasses import replace

from devguide.evidence.folding_example import (
    illustrative_inputs,
    illustrative_sampling,
    load_copies,
)
from proteinmt.biophysics import assess_folding_evidence

reference, protection, phi, energy = illustrative_inputs()
sampling = illustrative_sampling()
report = assess_folding_evidence(
    load_copies(),
    reference,
    selection=[5, 15, 6, 16],
    molecule_type="peptide",
    family=sampling.before,
    protection=[protection],
    phi=[phi],
    folding_ddg=[energy],
    contact_threshold="4 angstroms",
)
point = report.for_group(15)
assert point.reference_position == 5
assert [p.group_index for p in point.placements] == [5, 15]
assert point.measured_phi[0].alternate.form_id == "form-B"
assert point.folding_ddg[0].forms.alternate.form_id == "form-C"
assert len(report.protection) == 1
next_point = report.for_position(6)
assert point.protection[0] is next_point.protection[0] is protection
assert next_point.placements[1].status == "ambiguous"
assert next_point.placements[1].group_index is None
assert report.for_group(16) is None

site = report.environment.for_group(15)
assert site.column_index == 6 and site.column.observed == 5
change = sampling.for_group(report.environment, 15)
assert (change.before.most_frequent, change.after.most_frequent) == (("S",), ("L",))
withdrawn = replace(report, phi=())
assert withdrawn.for_group(15).measured_phi == ()
assert withdrawn.for_group(15).folding_ddg == (energy,)
```

**Read the result from either direction.** The [review](../proteinmt/biophysics/_folding_review.py)
uses zero-based positions in the supplied ungapped reference. The
selection contains original MolSysMT group indices. Each group is a
residue here. `for_position` retains each copy that intersects the
selection. A known `group_index` with `site=None` means the group lies
outside the selection. A missing index requires checking `status`.
`for_group` returns the shared reference evidence only for an identical
pair. Inspect `report.environment.for_group(16)` for the unmapped group's
own structure. Use `site.environment` for regions, exposure and contacts.

**Follow the measured pair · 29 December 2026.** Continue with the same
`report` and `energy`. [Lesson 22](../docs/cookbook/22_folding_context.md)
also checks the result with a partial alignment and with no family.

```python
import proteinmt as pmt

pair = pmt.variant.compare_proteoforms(reference, energy.forms.alternate)
measured = pmt.biophysics.review_proteoform_ddg(pair, report)
context = measured.substitution_context
assert context.conservation.column is point.conservation.column
assert [s.group_index for s in context.selected_sites] == [5, 15]
assert measured.substitution_measurements == (energy,)
```

Each site retains its original structural environment. Use the
measurement tuple on `measured` for the pair. The source position
also carries a Φ observation for a different alternate.

**One structure, two experiments.** [Lesson 23](../docs/cookbook/23_myoglobin_contrasts.md)
uses separate reviews for early apo protection and thermal measurements
of ligand-bound myoglobin. Group 65 provides the common structural
landmark. The [source notes](evidence/myoglobin_contrasts.md) explain
which reference positions require an assumption about processing.

**Count at the source.** Supply a unique source row ID within each
endpoint. Keep the same reference form ID, sequence, background,
processing and chemical state on every record. Keep each alternate ID
consistent across endpoints. A sequence match locates a position and
leaves construct equivalence for the scientist to check.

| Source | What the review preserves |
| --- | --- |
| `report.protection` | Each original inclusive interval, early or native phase, assay, conditions, elapsed time window with units, result and uncertainty. Positions 4–6 link to one observation. A missing result stays unknown. |
| `report.phi` | The stated definition, substitution, kinetic model, conditions, raw Φ and uncertainty. Use `source_details` for source text including underlying rates, energy changes and fit details. The review never derives or clips Φ. |
| `point.measured_phi` and `point.predicted_phi` | The first requires a resolved measurement and kinetic context. Saved predictions require a method revision and applicability. Incomplete reports keep their `issues`. A multiple substitution stays on the source table. |
| `point.measured_ddg` and `point.predicted_ddg` | Single-substitution measurements and saved predictions with a normalized value and relation. Inspect `point.folding_ddg` for records with incomplete context. |
| `report.environment.folding_ddg` and `report.environment.folding` | [Reported energy changes](biophysical_properties.md#review-a-reported-folding-energy-change) and [folded fractions](biophysical_properties.md#review-observed-folding-changes) retain separate forms, scales and limitations. |

For a loaded protein, pass the system as the first argument, use
`molecule_type="protein"` (the default) and supply the exact reference
form. Omit `family` when there is no alignment. This leaves the
frequencies unavailable. The [controls](evidence/test_folding_review.py)
also inspect two copies of 1TCD with coordinates alone. They produce no
assay records. The next example uses a named experimental construct.

## Regional scope of an observation

**Local implementation · 28 December 2026.** Use
`review.region_for_group(i, structure_index=j)` to ask which supplied
records intersect the selected part of one region in one frame. When
the review contains just one distinct loaded index, `structure_index`
can be omitted. The [source exercise](../docs/cookbook/05_folding.md#locate-measurements-within-a-region)
uses the original observations, frame reports and per-copy map.

1. Choose the supported stretch through the requested anchor. Look at
   `environment.rows` for each residue's exposure and neighbors under
   that frame's conditions. Use `environment.anchor` for the requested
   residue and `anchor_site` for its reference correspondence.
2. Follow `region.overlap` in path order. A moving selection may include
   a residue in a different frame. Only selected identical pairs in
   the current frame place records here. A mapping failure remains in
   `sites`. A whole region can lack eligible positions.
3. Intersect each source interval or individual position independently.
   Use `groups_for(record)` with the original record to see the selected
   groups involved. A partial interval retains its source boundaries
   and resolution. Original conditions, form IDs and missing results
   remain inspectable even when two endpoints concern the same site.

In the [two-copy exercise](../docs/cookbook/05_folding.md#test-whether-two-records-concern-the-same-change),
one interval maps to groups 4, 5 and 6 on the first copy. Its selected
matches on the second copy are groups 14 and 15. Starting from group 16
recovers the second region even though `for_group(16)` cannot identify
a reference position. No observation is assigned to that group.
Read [the benchmark](scientific_benchmarks.md#regional-evidence-on-one-copy)
for the negative controls and the separate question of missing topology.

### Which regions have experimental coverage?

**30 December 2026.** Start with `review.regions_for_structure(0)`
to see every region that intersects the selection. Use
`review.regions_for_record(record, structure_index=0)` to trace an
observation across the same structure. The [public methods](../docs/api.md#inspect-all-regions-or-follow-a-source-record)
reuse the stored correspondence and environment. For each hit, read
`groups_for(record)`, the original resolution and any limitations on
the experimental comparison.

In [lesson 24](../docs/cookbook/24_folding_regions.md), the apo
experiment covers one amide in the helix through Val66. Its 18 selected
residues all have family columns. Use each site's actual column to
recover the sample denominator. Count the amide once, even when the
same region recurs in another model. A claim about a folding nucleus
requires a defined kinetic question and appropriate experimental
coverage. See the [evidence review](#evidence-for-a-folding-nucleus).

## Inspect native exchange in TC5b

**Published example · 28 December 2026.** Which hydrogen in a loaded
Trp-cage model corresponds to a protection factor in the paper? For an
independent assessment, start with the [review questions](evidence/tc5b_review.md)
before reading the worked answer.

[Neidigh, Fesinmeyer and Andersen](https://doi.org/10.1038/nsb798)
report native hydrogen exchange in TC5b. The [original paper, Table 1
and p. 426](https://dasher.wustl.edu/chem430/labs/lab-07/nsb-9-425-02.pdf#page=2)
uses residues 20–39 for this construct. The [BMRB 5292 sequence](https://bmrb.io/data_library/summary/index.php?bmrbId=5292)
and [PDB 1L2Y chain A](https://www.rcsb.org/structure/1L2Y) use 1–20.
The [assignment lists](https://bmrb.io/ftp/pub/bmrb/entry_directories/bmr5292/bmr5292_3.str)
distinguish the backbone and indole protons of the same tryptophan.
We use BMRB to check the assignment. The exchange values come from
the paper. These sources describe the same study.

| Paper label | BMRB assignment ID | 1L2Y chain A | Group index | Atom index | PDB serial |
| --- | --- | --- | --- | --- | --- |
| Trp25 Hε1 | 49 | TRP 6 HE1 | 5 | 111 | 112 |
| Leu26 HN | 54 | LEU 7 H | 6 | 124 | 125 |
| Trp25 backbone NH (control) | 44 | TRP 6 H | 5 | 106 | 107 |

Indices apply to the [pinned 1L2Y file](https://git.uibcdf.org/MolI/molsysmt/src/commit/5a481668ffbcc8449a484d61b3b6359f0b124f5a/molsysmt/data/pdb/1l2y.pdb#L282).
The [local example](evidence/tc5b_exchange.py) supplies four individually
reported values and the corresponding atom labels. It retains the
base-ten exponent of the dimensionless protection factor PF. The paper
defines PF as the reference coil exchange rate divided by the observed
rate. The [exchange methods on p. 430](https://dasher.wustl.edu/chem430/labs/lab-07/nsb-9-425-02.pdf#page=6)
report D₂O buffer and a temperature range of 7–9 °C.
We take the initial Trp25 value in the titration to refer to the
preceding pH* 3.63 condition. We retain the paper's pH* labels.

| Source probe | pH* | Added TFE | log₁₀(PF) | Reported exchange half-life |
| --- | --- | --- | --- | --- |
| Trp25 Hε1 | 3.63 | None | 1.10 | Unreported here |
| Trp25 Hε1 | 6.03 | None | 1.83 | Unreported here |
| Trp25 Hε1 | 6.03 | 30% | 2.84 | 8 h |
| Leu26 HN | 6.03 | 30% | 3.15 | 30 h |

```python
from proteinmt.biophysics import assess_folding_evidence
from devguide.evidence.series_example import load_pdb_models
from devguide.evidence.tc5b_exchange import tc5b_observations

rows = tc5b_observations()
report = assess_folding_evidence(
    load_pdb_models(get_missing_bonds=True),
    rows[0].reference,
    molecule_type="peptide",
    selection=[5, 6, 10],
    structure_indices=[0, 2],
    protection=rows,
)
trp = report.exchange_for_group(5)
assert [p.observation.exchange.log10_pf for p in trp] == [1.10, 1.83, 2.84]
assert {p.atom_index for p in trp} == {111}
(leu,) = report.exchange_for_group(6)
assert leu.atom_index == 124 and leu.observation.exchange.atom_name == "H"
assert report.exchange_for_group(10) == ()
assert len(report.protection) == 4
```

`exchange_for_group` links each record to a unique hydrogen of the
supplied name on an identical residue. MolSysMT supplies atom names,
types and indices. A missing or repeated name leaves `atom_index=None`
with `missing_atom` or `ambiguous_atom`. An unresolved residue returns
`None`. An empty tuple means there is no individual record for the
residue in this excerpt. The complete reference evidence remains
available through `for_position`.

**Limits.** The paper also reports a combined summary for several
protons at pH* 3.63. Its spread cannot supply the uncertainty of any
one row. Trp6 backbone H and Gly11 are absent from this four-row
excerpt despite appearing in the wider study. The 1L2Y models supply
structural context. Their [PDB experiment metadata](https://git.uibcdf.org/MolI/molsysmt/src/commit/5a481668ffbcc8449a484d61b3b6359f0b124f5a/molsysmt/data/pdb/1l2y.pdb#L45)
give pH 7 and 282 K. Matching a position does not establish identical
solution conditions. Exchange half-lives describe loss of the NMR
signal. The time of first protection during refolding, a barrier Φ,
a mutation ΔΔG and essentiality all remain undetermined by these rows.
See the [assignment controls](scientific_benchmarks.md#tc5b-exchange-assignments)
for the verified scope.

## Inspect early protection in apomyoglobin

**Published example · 28 December 2026.** Which backbone amides show
protection early in refolding? [Uzawa et al. (2008), Figure 1](https://pubmed.ncbi.nlm.nih.gov/18779573/#figures)
show three profiles of amide proton occupancy in sperm whale apomyoglobin.
They varied the labeling pulse strength at **two refolding delays**,
0.4 and 6 ms. The **pulse duration** was 3.6 ms in both cases.
The [paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC2544544/) reports
refolding at pH* 5.8 and a pulse series spanning pH* 7.0–10.7.

The [example](evidence/apomyoglobin.py) keeps one qualitative record per
panel. The authors' S, M and W labels classify the profiles. The table
uses their description of the fitted curves. No data points were
digitized and no fit, rate or protection factor was calculated here.

| Panel | Amide | Class | Comparison between the two delays | 1MBO group index |
| --- | --- | --- | --- | --- |
| 1A | V10 | S, strong | The fitted curves overlap. | 9 |
| 1B | A143 | M, moderate | The fitted curves overlap. | 142 |
| 1C | V66 | W, weak | The earlier curve has a lower high-pH plateau. | 65 |

**Reading the time axis.** V10 shows strong protection by the first
sample. The experiment leaves the exact onset unresolved. A143 and
V10 differ in protection despite similar agreement between the two fits
at each site. A difference between curves and the degree of protection
answer separate questions. These three examples cannot establish which
residues are essential for folding or determine a barrier Φ or ΔΔG.

```python
from devguide.evidence.apomyoglobin import (
    APO_FORM,
    OXY_FORM,
    load_1mbo,
    pulse_observations,
)
from proteinmt.biophysics import assess_folding_evidence

report = assess_folding_evidence(
    load_1mbo(),
    APO_FORM,
    structure_form=OXY_FORM,
    protection=pulse_observations(),
    selection=[9, 65, 142],
)
assert len(report.pulse_profiles_at("400 us")) == 3
assert report.pulse_profiles_at("6 ms") == report.protection
assert report.pulse_profiles_at("1 ms") == ()
assert report.pulse_profiles_at("3.6 ms") == ()
point = report.for_group(65)
assert point.protection[0].exchange.source_label == "V66"
assert point.structure_comparison.differences == ("chemical_state",)
assert report.exchange_for_group(65)[0].status == "missing_atom"
```

`pulse_profiles_at` returns complete source profiles that include the
requested delay. It searches the source table independently of the
molecular selection. Each profile retains `refolding_times` and
`pulse_duration` with units. There is no continuous observation window
between the delays. A missing delay yields an empty tuple. The result
does not imply absence of protection.

**Reading the structural axis.** The experiment used heme-free
apomyoglobin. [1MBO](https://www.rcsb.org/structure/1MBO) is an
oxygenated, heme-bound crystal structure. We use its [chain A sequence](https://www.rcsb.org/fasta/entry/1MBO/display)
as the 153-position numbering reference. [UniProt P02185](https://rest.uniprot.org/uniprotkb/P02185.txt)
maps the same chain to residues 2–154 of the precursor. The mature
sequence provides a position map. Full experimental terminal processing
remains unspecified in this example.

Pass a distinct `structure_form` to keep declared differences visible
in `structure_comparison`. MolSysMT supplies the sequence for each
assessed copy. The caller supplies the chemical states. The backbone
nitrogens locate the residues in 1MBO, but the amide hydrogens are
absent. Structural observations apply to the crystal. They cannot
describe the coordinates of the refolding intermediate. See the
[input and timing checks](scientific_benchmarks.md#apomyoglobin-pulse-profiles).

## Inspect reported phi in TC10b

**Published example · 28 December 2026.** [Culik et al. (2011)](https://pmc.ncbi.nlm.nih.gov/articles/PMC3331591/)
reported Φ for TC10b at 25 °C using a two-state analysis of cage
folding, temperature-jump relaxation and circular dichroism. The
[course example](../docs/cookbook/05_folding.md#read-a-reported-phi)
uses the paragraph accompanying Figure 4. The authors give the
parent and R16K rates as reciprocal times. The
[input records](evidence/tc10b_phi.py) preserve those values and the
reported uncertainty strings. The excerpt does not assign a statistical
meaning to each ± term here. ProteinMT reads the reported Φ directly.

| Perturbation | Reported Φ | Position in the supplied reference | 2JOF label |
| --- | --- | --- | --- |
| R16K | 0.10 ± 0.15 | 15 | A, ARG 16 |
| P19A | approximately 0.0 ± 0.1 | 18 | A, PRO 19 |

Both estimates are close to zero at the quoted precision. Under the
authors' model these perturbations show little change in the folding
barrier relative to the equilibrium change. Neither identifies a
fraction of formed contacts or a residue that can safely be changed.
The comparison between [TC5b and TC10b](https://pmc.ncbi.nlm.nih.gov/articles/PMC3166533/)
involves several sequence differences. It has no single-position entry
in this exercise.

The sequence of [2JOF](https://www.rcsb.org/structure/2JOF) places the
two observations. The paper discusses isotopic labeling. A sequence
match alone leaves processing and chemical state unresolved for
each preparation. Inspect `point.phi` and each record's `issues`.
The stricter `point.measured_phi` view therefore remains empty.
See the [benchmark](scientific_benchmarks.md#tc10b-barrier-evidence)
and the [independent questions](evidence/tc10b_review.md).

## Inspect an equilibrium estimate in TC10b

**Published example · 28 December 2026.** [Barua et al. (2008)](https://pmc.ncbi.nlm.nih.gov/articles/PMC3166533/)
report a folding ΔΔG of **+8.4 ± 0.4 kJ/mol** for S14A of TC10b at
280 K. Use the discussion of Ser14 for the quoted uncertainty. The
study identifies the TC10b background for S14A and a different TC9b
background for the two threonine comparisons. Figure 6 distinguishes
the cage and helix measurements.

The [source record](evidence/tc10b_ddg.py) preserves the authors'
equilibrium estimate in aqueous solution at pH 7. In Table III the
reference unfolding free energy minus that of the alternate has the
same sign as folding of the alternate minus the reference. Its footnotes
distinguish 300 K estimates from the 280 K values based on cage melting.
The uncertainty of the temperature calibration has different units.
Keep the ±0.4 kJ/mol alongside the reported energy and leave its
statistical definition unspecified. No energy is recomputed from a
melting point or structure.

In the [lesson](../docs/cookbook/05_folding.md#trace-a-reported-equilibrium-energy)
the original residue is Ser14, zero-based position 13. MolSysMT places
it at group 13 on 2JOF. The kinetic and equilibrium records have distinct
study references. We left processing and chemical state unspecified for
the equilibrium pair because the excerpt alone does not establish both
preparations in full. The [review](scientific_benchmarks.md#tc10b-equilibrium-energy)
can locate the observation but withholds a normalized site comparison.
The [synthetic bound](../docs/cookbook/04_forms.md) exercises a fully
specified comparison separately.

## Evidence for a folding nucleus

**Transition state.** [Fersht and colleagues](https://pubmed.ncbi.nlm.nih.gov/1569556/)
relate kinetic and equilibrium perturbations. For the folding direction,
Φ compares the shift in the barrier measured from the unfolded state
with the shift in equilibrium folding free energy. Record the definition,
direction, specific substitution, kinetic model, conditions, uncertainty
and original source. Keep the underlying rates and energy changes if
available. Different substitutions at one site can probe different
interactions. [Fersht and Sato](https://pmc.ncbi.nlm.nih.gov/articles/PMC419542/)
explain why a fractional Φ need not equal a fraction of contacts formed.

If the denominator cannot be distinguished from zero, report the
uncertainty and withhold a derived ratio. Retain reported values outside
[0, 1] and the source interpretation. Do not clip them. Errors from a
shared fit can be correlated, and estimates depend on the fitting
assumptions. See the [precision study](https://pmc.ncbi.nlm.nih.gov/articles/PMC2249776/)
and [analysis of nonclassical values](https://pmc.ncbi.nlm.nih.gov/articles/PMC1177393/).
[K-Pro](https://pubmed.ncbi.nlm.nih.gov/37625584/)
is a candidate reference for two-state monomers. Its scope matters for
multidomain proteins, intermediates and coupled binding.

**Early protection.** [Start2Fold](https://pubmed.ncbi.nlm.nih.gov/26582925/)
organizes hydrogen exchange evidence. Preserve the experiment type,
time window, folding conditions and measured interval. A peptide-level
measurement cannot justify a separate label for every residue in it.
[EFoldMine](https://www.nature.com/articles/s41598-017-08366-3) predicts
early folding from sequence and used HDX data on 30 proteins for training.
Those examples cannot serve as an independent test of this predictor.
Evaluate it against early protection, separately from Φ.

**Structural and dynamical hypotheses.** [Residue contact networks](https://pubmed.ncbi.nlm.nih.gov/18175318/)
offer a static hypothesis that can be compared with a baseline using
only exposure and contact count. [Transition-path analysis](https://doi.org/10.1073/pnas.1520864113)
relates contacts during folding transitions to kinetic perturbations.
For this second route require evidence that the trajectories contain
transitions, a state definition and sampling uncertainty. The bundled
native models used in the [residue study](protein_characterization.md#follow-a-residue-environment-across-structures)
do not supply that evidence.

**Conservation.** One [study of nine proteins](https://doi.org/10.1006/jmbi.2001.4602)
found preferential conservation at nucleus positions in eight cases.
A [broader comparison](https://pubmed.ncbi.nlm.nih.gov/11851333/) identified
bias in the positions chosen for kinetic measurement. A [different
conservation statistic](https://doi.org/10.1016/j.bbrc.2006.10.157)
also challenged the general association. [Compare the sampling rules](protein_families_and_evolution.md#check-sensitivity-to-sampling),
match controls for burial and report which positions were actually
assayed. An unmeasured position supplies no negative label.

### Folding Φ and conservation in Pin1 WW

**30 December 2026.** [Lesson 26](../docs/cookbook/26_phi_conservation.md)
checks which TC10b records have a reported value and then examines
the single-site series in [Dave et al.](https://doi.org/10.1016/j.jmb.2016.02.008)
at 55 °C. The [study record](evidence/ww_phi.md) preserves the
denominator, source discrepancies, alignment preparation and two
exposure rules. The [benchmark](scientific_benchmarks.md#folding-phi-and-conservation-in-pin1-ww)
shows how the balance changes when the analysis is restricted to
the positions represented in the authors' consensus.

The family frequencies refer to one local alignment of WW domains.
The exposure comparison uses absolute solvent-accessible area on the
native structural reference. The result depends on the selection of
positions. A claim about a folding nucleus would require an independent
kinetic assessment and evidence for its applicability to the assayed form.

## A folding energy change without a substitution

**Executed · 29 December 2026.** In the [Pin WW study](evidence/pin_ww.md)
one N-linked sugar distinguishes two forms with the same sequence.
The reported folding difference is available through `form_value`.
`FoldingReview.folding_ddg` keeps the measurement once. A group lookup
cannot turn the label of a chemical modification into a substitution.
The [lesson](../docs/cookbook/16_pin_ww.md) traces the original group
on two models of 2KCF and checks the reported error separately from
rounding of the printed values.

## Free energy of a single substitution

**Executed · 29 December 2026.** [WW forms 5 and 5-F](evidence/ww_substitution.md)
have one changed letter with matching processing and chemical state.
The [worked comparison](../docs/cookbook/17_ww_substitution.md) uses
the fitted contrast and its own standard error. The experimental site
has an identical pair on 2KCF, while two neighbors have ambiguous
assignments. An NMR model changes the structural context available
to a reader without adding a measurement.

The proposed reporting convention fixes both signs. F and U denote
the folded and unfolded ensembles for the stated construct and
conditions. Use a common temperature and a defined solution state.

```text
ΔG_fold(form) = G_F(form) − G_U(form)
ΔΔG_fold = ΔG_fold(alternate) − ΔG_fold(reference)
```

Under this convention, a positive value means less favorable folding
for the alternate. Switching to unfolding reverses the sign. Switching
reference and alternate also reverses it. Applying both reversals cancels.
For example, folding free energies of −20 and −17 kJ/mol give +3 kJ/mol.
A report of −3 kJ/mol for the unfolding difference agrees under the same
conditions. Keep the original values, units and convention. Withhold
normalization if any of these definitions is missing.

The [thermodynamic analysis of temperature shifts](https://pmc.ncbi.nlm.nih.gov/articles/PMC4796876/)
shows the assumptions needed to relate ΔTm to ΔΔG at a fixed temperature.
Keep ΔTm, folded fraction, expression, activity, binding affinity and
sequence likelihood on their original scales. PyUnitWizard handles
physical unit conversion. Choosing physical states and signs is part
of the ProteinMT interpretation.

### Methods worth comparing

| Route | What to inspect | Main control |
| --- | --- | --- |
| [DDGun](https://doi.org/10.1186/s12859-019-2923-1) | Sequence-based estimate and the distinct structure-assisted variant | Retain sequence context, evolutionary inputs and coverage. Compare with a conservation-only baseline on the same positions. |
| [FoldX](https://pubmed.ncbi.nlm.nih.gov/15980494/) and [Rosetta](https://pmc.ncbi.nlm.nih.gov/articles/PMC3760476/) | Empirical energy and structural sampling protocols | Record input structure, omitted partners, atom completion and protocol variation. [Rosetta energy units](https://docs.rosettacommons.org/docs/latest/application_documentation/analysis/ddg-monomer) require protocol-specific calibration before quantitative comparison with experimental energy. |
| [RaSP](https://elifesciences.org/articles/82593) | Learned representation trained against Rosetta estimates | Agreement with its training target is insufficient as independent experimental evidence. |
| [ThermoMPNN](https://pubmed.ncbi.nlm.nih.gov/38285937/) and [SPURS](https://www.nature.com/articles/s41467-025-67609-4) | Transfer from structural or sequence models to stability data | Audit training overlap with the experimental panel, including related proteins. Retain checkpoint, supported positions and source scale. |
| [Alchemical free energies](https://doi.org/10.1002/anie.201510054) | Relative free energies for both states of a thermodynamic cycle | Require state definitions, sampling diagnostics and uncertainty for both legs. The [unfolded-state approximation](https://pmc.ncbi.nlm.nih.gov/articles/PMC2872215/) can affect the interpretation. |

The [2026 study of explicit unfolded states](https://www.nature.com/articles/s41467-026-68637-4)
also addresses absolute folding stability. Assess an absolute ΔG and a
paired ΔΔG separately. Agreement on one endpoint does not validate the
other. The table describes scientific alternatives. Software availability,
licensing and numerical accuracy for this project remain open.

## Proposed first reviews

1. **Read existing evidence on a structure.** Link a supplied experiment
   to its exact form, original sequence positions and each supported copy.
   Show the measured interval, number of comparisons, missingness and
   conflicting observations alongside the [structural profile](protein_families_and_evolution.md#inspect-conserved-residues-on-a-loaded-protein).
   Keep kinetic, protection and equilibrium rows separate. A second
   molecular copy adds a placement only.
2. **Check comparability before ranking methods.** Use signed synthetic
   controls for reversal, unit conversion, zero, censoring and a condition
   mismatch. Compare one saved sequence prediction and one saved
   structure-based prediction with compatible independent observations.
   No engine is required for this review.
3. **Evaluate each target independently.** For early protection evaluate
   precision and recall only on positions covered by the matching assay.
   For Φ report errors and uncertainty by protein and perturbation.
   For ΔΔG report absolute error in a common energy unit, signed bias,
   within-protein ranks and the fraction left unassessed. Compare on the
   shared subset and report each method's full coverage as well.

The [S669 comparison](https://pubmed.ncbi.nlm.nih.gov/35021190/) found
compression toward zero. Include a zero-change baseline, stratify by
magnitude and test [reversal consistency](https://pubmed.ncbi.nlm.nih.gov/29722803/).
Two opposite predictions can still both be wrong. Separate a reverse
value constructed by negation from an independent measurement.

**First archive comparison · 29 December 2026.** The [S669 and S461
replay](evidence/ddg_benchmark.md) keeps predictions fixed while changing
the sample and the observations in separate steps. Compare the same
434 paired rows in [lesson 18](../docs/cookbook/18_ddg_benchmark.md).
The aggregate result does not establish independence for a new family.
For two fully specified reports use [the prediction comparison](../docs/api.md#compare-a-saved-prediction-with-a-measurement).

[Tsuboyama and colleagues](https://www.nature.com/articles/s41586-023-06328-6)
reported a large collection from domains 40–72 residues long. Retain
assay limits, inference assumptions and construct boundaries. Check
overlap with model development data, including homologs and reverse
pairs, before treating a case as independent. Report uncertainty across
proteins or families. Extrapolation to larger or multi-state systems
needs a separate test.

## Responsibility within MolSysSuite

ProteinMT should own the question, evidence comparison, protein-specific
estimator assessment and interpretation on the selected form. Keep
retrieval with Sabueso and correspondence, atom selections and reusable
molecular calculations with MolSysMT. Refer structural model assessment
to ModelMT under its proposed scope, elastic network work to ElastNetMT
and ensemble and transition analysis to LandscapeMT. BindingMT owns
partner-specific binding ΔΔG. A reusable simulation capability needs an
owner review before integration. See the [division of work](boundaries.md)
and [provider review](engine_integration_policy.md). This study introduces
no new backend, remote submission or package dependency.
