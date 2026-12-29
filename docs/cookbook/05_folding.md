# 5. Match a folding question to its experiment

[Course index](README.md) · [Next lesson](06_evidence.md)

**Question.** What was measured at this position? A protection
measurement, a barrier Φ and a folding ΔΔG answer different questions.
Run this lesson in the checkout. The `devguide.evidence` imports provide
the study inputs and local files. Each analysis calls the public package.
For your own protein, pass a loaded MolSysMT system and your own records.

## Locate a specific proton

[Neidigh et al.](https://doi.org/10.1038/nsb798) used numbering that
starts at 20 for TC5b. The source label Trp25 therefore refers to
sequence position 5 on a zero-based axis. Check which hydrogen was
observed in the [1L2Y structure](https://www.rcsb.org/structure/1L2Y).

```python
import proteinmt as pmt
from devguide.evidence.series_example import load_pdb_models
from devguide.evidence.tc5b_exchange import tc5b_observations

rows = tc5b_observations()
native = pmt.biophysics.assess_folding_evidence(
    load_pdb_models(get_missing_bonds=True),
    rows[0].reference,
    molecule_type="peptide",
    protection=rows,
    selection=[6, 5, 5, 10],
    structure_indices=[2, 0, 2],
    contact_threshold="4 angstroms",
)
trp = native.exchange_for_group(5)
assert {entry.atom_index for entry in trp} == {111}
assert {entry.observation.exchange.atom_name for entry in trp} == {"HE1"}
assert len(native.protection) == 4
print(
    [
        (entry.observation.conditions, entry.observation.exchange.log10_pf)
        for entry in trp
    ]
)
```

Three conditions describe one indole proton. The other observation
concerns the Leu26 backbone. Two NMR models still give four source
observations. The native exchange measurements leave the order of
folding events open.

## Locate measurements within a region

Which observations fall in the helix that contains Trp6? Inspect
one loaded model at a time. Group 5 is the selected residue in both.

```python
first = native.region_for_group(5, structure_index=0)
third = native.region_for_group(5, structure_index=2)
assert first.region.groups == tuple(range(1, 8))
assert third.region.groups == tuple(range(2, 8))
assert third.region.overlap == (5, 6)
assert third.reference_positions == (5, 6)
assert third.anchor_site.environment.requested == 2
assert third.environment.structure_id == "3"
assert third.environment.anchor.sasa is not None
assert len(third.environment.anchor.neighbors) == 14
assert first.protection == third.protection == rows
assert [third.groups_for(p) for p in third.protection] == [(5,), (5,), (5,), (6,)]
print([(r.group_index, r.sasa) for r in third.environment.rows])
other = native.region_for_group(10, structure_index=2)
assert other.region.assignment == third.region.assignment
assert other.protection == () and other.issue is None
```

The helix changes extent. The four measurements retain their identities
and conditions. Inspect `third.environment.anchor` for Trp6 in model 3
and `third.anchor_site.environment` for its profile across distinct models.
The second helix also carries label `H`. Its selected residue has no
entry in this excerpt.

**Try it.** Repeat the first cell with `selection=[5]`. Group 6 remains
in the helix. Only the three records for group 5 appear in the regional
view. All four remain in `native.protection`.

**Check the input.** Load the same file with `get_missing_bonds=False`
and inspect `third.issue` and `third.environment.anchor.molecule_type`
after repeating the lookup. On the tested MolSysMT revision the
tryptophan has no assigned molecule type. The group falls outside
the peptide paths and its area is unavailable. The
[181L control](01_regions.md#test-what-the-bonds-establish) shows a
different outcome when a protein is identified but continuity is unclear.

## Separate the pulse from the refolding time

[Uzawa et al., Figure 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC2544544/)
measured apomyoglobin. The [1MBO crystal](https://www.rcsb.org/structure/1MBO)
contains heme and oxygen. Supply both forms so the distinction stays
visible when inspecting a residue.

```python
from devguide.evidence.apomyoglobin import (
    APO_FORM,
    OXY_FORM,
    load_1mbo,
    pulse_observations,
)

early = pmt.biophysics.assess_folding_evidence(
    load_1mbo(),
    APO_FORM,
    structure_form=OXY_FORM,
    selection=[9, 65, 142],
    protection=pulse_observations(),
)
assert len(early.pulse_profiles_at("400 us")) == 3
assert len(early.pulse_profiles_at("6 ms")) == 3
assert early.pulse_profiles_at("3.6 ms") == ()
v66 = early.for_group(65)
assert v66.structure_comparison.differences == ("chemical_state",)
assert v66.protection[0].exchange.source_label == "V66"
assert early.exchange_for_group(65)[0].status == "missing_atom"
segment = early.region_for_group(65)
assert segment.structure_comparison is v66.structure_comparison
assert segment.groups_for(v66.protection[0]) == (65,)
```

The pulse lasted 3.6 ms. Refolding was sampled at 0.4 and 6 ms.
The residue can be located even though the deposited coordinates
omit its amide hydrogen. The source record survives both limitations.

## Read a reported phi

[Culik et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC3331591/)
report folding Φ for two individual substitutions in **TC10b**.
Use [2JOF](https://www.rcsb.org/structure/2JOF), whose chain matches
that sequence. The earlier TC5b example has a different background.

```python
from devguide.evidence.tc10b_phi import (
    REFERENCE,
    STRUCTURE,
    load_2jof,
    tc10b_observations,
)

barrier = pmt.biophysics.assess_folding_evidence(
    load_2jof(),
    REFERENCE,
    structure_form=STRUCTURE,
    molecule_type="peptide",
    selection=[15, 18, 19],
    structure_indices=[0, 1],
    phi=tc10b_observations(),
)
arg = barrier.for_group(15)
pro = barrier.for_group(18)
assert (arg.phi[0].value, arg.phi[0].uncertainty) == (0.1, "±0.15")
assert (pro.phi[0].value, pro.phi[0].uncertainty) == (0.0, "±0.1")
assert barrier.for_group(19).phi == ()
assert pro.measured_phi == ()
print(pro.phi[0].source, pro.phi[0].kinetic_model, pro.phi[0].issues)
```

`phi` retains both reported measurements at their respective positions.
`measured_phi` filters to fully specified comparisons. Here the source
excerpt leaves processing and chemical state unresolved across the
preparations. The experiment reports a near-zero value for P19A.
Ser20 has no entry in the excerpt. Neither observation establishes
whether a residue is essential. Read [the interpretation and limitations](../../devguide/folding_and_stability.md#inspect-reported-phi-in-tc10b)
before combining studies.

## Trace a reported equilibrium energy

[Barua et al. (2008)](https://pmc.ncbi.nlm.nih.gov/articles/PMC3166533/)
give a TC10b folding ΔΔG of **+8.4 ± 0.4 kJ/mol at 280 K** in the
discussion of S14A. The sign describes folding of the alternate minus
the reference. Use the same deposited chain with this study's own
reference. The printed uncertainty has no assumed statistical meaning.

```python
from devguide.evidence import tc10b_ddg

energy = tc10b_ddg.reported_ddg()
equilibrium = pmt.biophysics.assess_folding_evidence(
    load_2jof(),
    tc10b_ddg.REFERENCE,
    structure_form=STRUCTURE,
    molecule_type="peptide",
    selection=[13, 14, 13],
    structure_indices=[0, 1],
    folding_ddg=[energy],
)
assert equilibrium.reference.sequence == barrier.reference.sequence
assert equilibrium.reference.form_id != barrier.reference.form_id
ser = equilibrium.for_group(13)
assert ser.placements[0].site.group_id == "14"
assert ser.folding_ddg == (energy,) and ser.phi == ()
assert equilibrium.for_group(14).folding_ddg == ()
assert (energy.reported_value, energy.reported_uncertainty) == (
    "8.4 kJ/mol",
    "0.4 kJ/mol",
)
assert energy.uncertainty_definition is None
assert energy.value is None
print(energy.source, energy.conditions, energy.issues)
```

Two models and a repeated selection still yield one source record.
The excerpt leaves processing and chemical state unresolved for
the pair. ProteinMT retains the reported energy and withholds the
normalized comparison. Compare the [synthetic bound](04_forms.md#interpret-an-inequality-in-a-reported-δδg)
with complete form declarations. The [study notes](../../devguide/folding_and_stability.md#inspect-an-equilibrium-estimate-in-tc10b)
explain which uncertainty belongs to this value.

```bash
python -m devguide.evidence.tc10b_ddg
```

## Test whether two records concern the same change

**Exercise with synthetic data.** A single interval covers reference
positions 4 through 6. How much of it can we place on each copy?

```python
from devguide.evidence.folding_example import illustrative_inputs, load_copies

reference, interval, phi, ddg = illustrative_inputs()
copies = pmt.biophysics.assess_folding_evidence(
    load_copies(),
    reference,
    molecule_type="peptide",
    selection=[5, 15, 5, 16, 6, 4, 14],
    protection=[interval],
    phi=[phi],
    folding_ddg=[ddg],
)
left = copies.region_for_group(5)
right = copies.region_for_group(16)
assert left.protection == right.protection == (interval,)
assert left.groups_for(interval) == (4, 5, 6)
assert right.groups_for(interval) == (14, 15)
assert right.anchor_site.status == "unpaired_group" and copies.for_group(16) is None
assert right.groups_for(phi) == right.groups_for(ddg) == (15,)
assert phi.alternate.form_id != ddg.forms.alternate.form_id
```

The region around group 16 has a partial overlap. Group 16 itself
lacks an unambiguous partner. The original interval stays intact and
cannot supply three independent residue measurements. The two other
records map to the same position but concern different forms.
The [worked solution](../../devguide/folding_and_stability.md#trace-an-experiment-on-two-copies)
also shows how to add a family profile without duplicating measurements.

```bash
python -m devguide.evidence.tc5b_exchange
python -m devguide.evidence.apomyoglobin
python -m devguide.evidence.tc10b_phi
python -m devguide.evidence.folding_example
```
